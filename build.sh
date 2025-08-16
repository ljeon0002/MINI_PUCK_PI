#!/usr/bin/env bash
set -euo pipefail

# --- paths ---
ROOT="$(cd "$(dirname "$0")" && pwd)"
SRC="${1:-$ROOT/test/main.c}"   # your main.c is in test/
OUT="${OUT:-$ROOT/aoa_demo}"

# --- compile flags ---
CFLAGS="-std=c11 -O2 -Wno-deprecated-declarations"

# --- prefer locally built Liquid-DSP if present ---
LIQDIR="$ROOT/liquid-dsp-1.7.0"
LIQFLAGS=""

if [[ -d "$LIQDIR" ]]; then
  if [[ -f "$LIQDIR/build/libliquid.a" || -f "$LIQDIR/build/libliquid.dylib" ]]; then
    LIQFLAGS="-I$LIQDIR/include -L$LIQDIR/build -lliquid -lm"
  elif [[ -f "$LIQDIR/libliquid.a" || -f "$LIQDIR/libliquid.dylib" ]]; then
    LIQFLAGS="-I$LIQDIR/include -L$LIQDIR -lliquid -lm"
  fi
fi

# --- else try pkg-config, else Homebrew prefix ---
if [[ -z "$LIQFLAGS" ]]; then
  if command -v pkg-config >/dev/null 2>&1 && pkg-config --exists liquid-dsp; then
    LIQFLAGS="$(pkg-config --cflags --libs liquid-dsp)"
  else
    if command -v brew >/dev/null 2>&1; then
      BREW_PREFIX="$(brew --prefix)"
    else
      [[ "$(uname -m)" == "arm64" ]] && BREW_PREFIX="/opt/homebrew" || BREW_PREFIX="/usr/local"
    fi
    LIQFLAGS="-I${BREW_PREFIX}/include -L${BREW_PREFIX}/lib -lliquid -lm"
  fi
fi

echo "[build] cc $CFLAGS $SRC -o $OUT $LIQFLAGS"
cc $CFLAGS "$SRC" -o "$OUT" $LIQFLAGS

echo "[done] Run: $OUT --N 32768 --fs 1e6 --fc 915e6 --baseline 0.5 --theta_deg 20 --snr_db 30 --window 1024 --hop 512"
