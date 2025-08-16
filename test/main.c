#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include <math.h>
#include <time.h>

#include <liquid/liquid.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    unsigned int N;            // total samples per channel
    float fs;                  // sample rate (Hz) of the baseband stream
    float fc;                  // carrier (RF) frequency (Hz) for AoA geometry
    float f0;                  // simulated baseband tone (Hz)
    float baseline_m;          // sensor spacing (m)
    float theta_deg;           // true AoA for simulation (degrees)
    int   delay_samples;       // integer delay to add on channel 2 (samples)
    float snr_db;              // SNR of each channel (dB); set big for "clean"
    unsigned int window;       // window length for phase estimation
    unsigned int hop;          // hop size between windows
    int   verbose;
} cfg_t;

static void cfg_defaults(cfg_t *c) {
    c->N             = 32768;
    c->fs            = 1.0e6f;
    c->fc            = 915e6f;
    c->f0            = 50e3f;       // arbitrary baseband tone
    c->baseline_m    = 0.50f;
    c->theta_deg     = 20.0f;
    c->delay_samples = 0;
    c->snr_db        = 30.0f;
    c->window        = 1024;
    c->hop           = 512;
    c->verbose       = 1;
}

static float clampf(float x, float lo, float hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

// Box-Muller Gaussian
static float randn(void) {
    float u1 = (rand() + 1.0f)/(RAND_MAX + 2.0f);
    float u2 = (rand() + 1.0f)/(RAND_MAX + 2.0f);
    return sqrtf(-2.0f*logf(u1)) * cosf(2.0f*M_PI*u2);
}

static void parse_args(cfg_t *c, int argc, char **argv) {
    for (int i=1; i<argc; i++) {
        if (!strcmp(argv[i],"--N") && i+1<argc)                c->N = (unsigned int)atol(argv[++i]);
        else if (!strcmp(argv[i],"--fs") && i+1<argc)          c->fs = strtof(argv[++i],NULL);
        else if (!strcmp(argv[i],"--fc") && i+1<argc)          c->fc = strtof(argv[++i],NULL);
        else if (!strcmp(argv[i],"--f0") && i+1<argc)          c->f0 = strtof(argv[++i],NULL);
        else if (!strcmp(argv[i],"--baseline") && i+1<argc)    c->baseline_m = strtof(argv[++i],NULL);
        else if (!strcmp(argv[i],"--theta_deg") && i+1<argc)   c->theta_deg = strtof(argv[++i],NULL);
        else if (!strcmp(argv[i],"--delay") && i+1<argc)       c->delay_samples = atoi(argv[++i]);
        else if (!strcmp(argv[i],"--snr_db") && i+1<argc)      c->snr_db = strtof(argv[++i],NULL);
        else if (!strcmp(argv[i],"--window") && i+1<argc)      c->window = (unsigned int)atol(argv[++i]);
        else if (!strcmp(argv[i],"--hop") && i+1<argc)         c->hop = (unsigned int)atol(argv[++i]);
        else if (!strcmp(argv[i],"--quiet"))                   c->verbose = 0;
        else if (!strcmp(argv[i],"--help")) {
            printf("Usage: %s [options]\n", argv[0]);
            printf("  --N <samples>           total samples per channel (default 32768)\n");
            printf("  --fs <Hz>               baseband sample rate (default 1e6)\n");
            printf("  --fc <Hz>               RF carrier for AoA geometry (default 915e6)\n");
            printf("  --f0 <Hz>               simulated baseband tone (default 50e3)\n");
            printf("  --baseline <m>          sensor spacing meters (default 0.5)\n");
            printf("  --theta_deg <deg>       simulated AoA in degrees (default 20)\n");
            printf("  --delay <samples>       extra integer delay on chan 2 (default 0)\n");
            printf("  --snr_db <dB>           per-channel SNR (default 30)\n");
            printf("  --window <N>            window length for Δφ (default 1024)\n");
            printf("  --hop <N>               hop size between windows (default 512)\n");
            printf("  --quiet                 reduce prints\n");
            exit(0);
        }
    }
}

int main(int argc, char **argv) {
    cfg_t C; cfg_defaults(&C);
    parse_args(&C, argc, argv);
    srand((unsigned)time(NULL));

    if (C.window == 0 || C.window > C.N) C.window = C.N;
    if (C.hop == 0) C.hop = C.window;

    // --- SIMULATE TWO BASEBAND CHANNELS USING Liquid-DSP NCO ---
    // True geometric phase offset from AoA (Δφ = 2π fc d sinθ / c)
    const float c_mps = 299792458.0f;
    float theta_rad   = C.theta_deg * (float)M_PI / 180.0f;
    float dphi_true   = 2.0f*(float)M_PI * C.fc * C.baseline_m * sinf(theta_rad) / c_mps;

    if (C.verbose) {
        printf("# Simulating two channels:\n");
        printf("#   N=%u fs=%.1f Hz, fc=%.3f MHz, tone f0=%.1f kHz\n", C.N, C.fs, C.fc/1e6f, C.f0/1e3f);
        printf("#   baseline=%.3f m, theta=%.2f deg → true Δφ=%.4f rad\n", C.baseline_m, C.theta_deg, dphi_true);
        if (C.delay_samples) printf("#   extra integer delay on ch2: %d samples\n", C.delay_samples);
        printf("#   SNR=%.1f dB, window=%u, hop=%u\n", C.snr_db, C.window, C.hop);
    }

    liquid_float_complex *x = (liquid_float_complex*)malloc(C.N * sizeof(*x));
    liquid_float_complex *y = (liquid_float_complex*)malloc(C.N * sizeof(*y));
    if (!x || !y) { fprintf(stderr, "alloc failed\n"); return 1; }

    // NCO to produce baseband tone f0 (radians/sample)
    nco_crcf osc = nco_crcf_create(LIQUID_NCO);
    float w0 = 2.0f*(float)M_PI * (C.f0 / C.fs);
    nco_crcf_set_frequency(osc, w0);

    // Delay line for channel 2
    wdelaycf dly = wdelaycf_create((unsigned int)(C.delay_samples < 0 ? 0 : C.delay_samples));

    // Noise scaling for target SNR (signal power ~1)
    float snr_lin = powf(10.0f, C.snr_db/10.0f);
    float nvar    = 1.0f / snr_lin;    // per-complex-sample variance (approx)
    float nsig    = sqrtf(nvar/2.0f);  // stddev per I/Q

    // Generate samples
    liquid_float_complex phasor;
    nco_crcf_set_phase(osc, 0.0f); // ch1 reference phase
    for (unsigned int i=0; i<C.N; i++) {
        // baseband tone
        nco_crcf_cexpf(osc, &phasor);        // phasor = e^{j φ}, then internal phase += w0
        liquid_float_complex s = phasor;

        // ch1: s + noise
        x[i] = s + (nsig*randn()) + _Complex_I*(nsig*randn());

        // ch2: s with geometric phase offset, optional integer delay, + noise
        liquid_float_complex s2 = s * cexpf(_Complex_I * dphi_true);
        wdelaycf_push(dly, s2);
        wdelaycf_read(dly, &s2);
        y[i] = s2 + (nsig*randn()) + _Complex_I*(nsig*randn());
    }

    // Clean up gen primitives
    nco_crcf_destroy(osc);
    wdelaycf_destroy(dly);

    // --- SLIDING-WINDOW PHASE DIFFERENCE + AoA ESTIMATION ---
    unsigned int nwin = (C.N < C.window) ? 0u : (1u + (C.N - C.window)/C.hop);

    double theta_sum = 0.0, theta_wsum = 0.0;
    if (C.verbose) {
        printf("# %8s  %12s  %12s  %12s  %12s\n", "win_idx", "phase(rad)", "AoA(deg)", "mag_rxy", "rho(0..1)");
    }

    for (unsigned int w=0; w<nwin; w++) {
        unsigned int start = w * C.hop;

        // Compute rxy = sum_{k=start}^{start+window-1} x[k] * conj(y[k])
        liquid_float_complex rxy = 0.0f + _Complex_I*0.0f;
        double ex = 0.0, ey = 0.0;
        for (unsigned int k=0; k<C.window; k++) {
            liquid_float_complex xi = x[start+k];
            liquid_float_complex yi = y[start+k];
            rxy += xi * conjf(yi);
            ex  += (double)(crealf(xi)*crealf(xi) + cimagf(xi)*cimagf(xi));
            ey  += (double)(crealf(yi)*crealf(yi) + cimagf(yi)*cimagf(yi));
        }

        float phase = cargf(rxy);              // average phase difference over window
        float mag   = cabsf(rxy);
        double rho  = mag / sqrt(ex*ey + 1e-20); // 0..1: quick coherence-like metric

        // Geometry: θ = asin( c * Δφ / (2π fc d) )
        double arg  = (double)c_mps * (double)phase / (2.0*M_PI * (double)C.fc * (double)C.baseline_m);
        arg = clampf((float)arg, -1.0f, 1.0f);
        double theta_est = asin(arg) * 180.0 / M_PI;

        if (C.verbose) {
            printf("  %8u  %12.6f  %12.6f  %12.6f  %12.6f\n",
                   w, phase, theta_est, mag, rho);
        }

        // Weight by |rxy| (stronger blocks count more)
        theta_sum  += theta_est * mag;
        theta_wsum += mag;
    }

    if (theta_wsum > 0) {
        double theta_avg = theta_sum / theta_wsum;
        printf("\nEstimated AoA (weighted over %u windows): %.3f deg\n", nwin, theta_avg);
        printf("True AoA: %.3f deg; Baseline=%.3f m; fc=%.3f MHz\n",
               C.theta_deg, C.baseline_m, C.fc/1e6);
    } else {
        fprintf(stderr, "Not enough samples/windows to estimate AoA.\n");
    }

    free(x);
    free(y);
    return 0;
}




// lukejeon@Lukes-MacBook-Air MINI_PUCK_PI % ./build.sh

// lukejeon@Lukes-MacBook-Air MINI_PUCK_PI % ./aoa_demo --N 32768 --fs 1e6 --fc 915e6 --baseline 0.5 --theta_deg 20 --snr_db 30 --window 1024 --hop 512