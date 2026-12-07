#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

echo "[1/3] Checking SHA-256 CHECKSUMS..."
sha256sum -c --strict CHECKSUMS >/dev/null
echo "[OK] CHECKSUMS verified ($(wc -l < CHECKSUMS) tracked files)."

echo "[2/3] Compiling strict-UBSan C11 binaries..."
CC_BIN="${CC:-}"
if [[ -z "$CC_BIN" ]]; then
  for cand in gcc cc clang; do
    if command -v "$cand" >/dev/null 2>&1; then
      CC_BIN="$cand"
      break
    fi
  done
fi
if [[ -z "$CC_BIN" ]]; then
  echo "ERROR: C11 compiler (gcc/cc/clang) required." >&2
  exit 1
fi

TMP_BIN="$(mktemp -d)"
trap 'rm -rf "$TMP_BIN"' EXIT

CFLAGS=(-std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG -fsanitize=undefined -fno-sanitize-recover=all -pthread)
CFLAGS_PEDANTIC=(-std=c11 -pedantic-errors -O3 -Wall -Wextra -Werror -DNDEBUG -fsanitize=undefined -fno-sanitize-recover=all -pthread)
"$CC_BIN" "${CFLAGS[@]}" src/tcount_wave3_verify.c -o "$TMP_BIN/tcount_wave3_verify"
"$CC_BIN" "${CFLAGS[@]}" src/tcount_wave3_lns.c    -o "$TMP_BIN/tcount_wave3_lns"
"$CC_BIN" "${CFLAGS[@]}" src/tcount_exhaust.c      -o "$TMP_BIN/tcount_exhaust"
"$CC_BIN" "${CFLAGS[@]}" src/verify_gf2m_tensor.c  -o "$TMP_BIN/verify_gf2m_tensor"
"$CC_BIN" "${CFLAGS_PEDANTIC[@]}" src/tcount_wave4_verify.c -o "$TMP_BIN/tcount_wave4_verify"
"$CC_BIN" "${CFLAGS_PEDANTIC[@]}" src/tcount_wave4_opt.c    -o "$TMP_BIN/tcount_wave4_opt"
echo "[OK] Compiled all 6 strict-UBSan C11 binaries."

echo "[3/3] Running zero-float standalone Python verifier (python3 -I -O)..."
TCOUNT_C_VERIFY="$TMP_BIN/tcount_wave3_verify" \
TCOUNT_C_WAVE4_VERIFY="$TMP_BIN/tcount_wave4_verify" \
TCOUNT_C_EXHAUST="$TMP_BIN/tcount_exhaust" \
TCOUNT_C_GF2M="$TMP_BIN/verify_gf2m_tensor" \
python3 -I -O src/verify.py
