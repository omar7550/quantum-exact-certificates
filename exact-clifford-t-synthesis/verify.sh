#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

echo "[1/4] Checking SHA-256 CHECKSUMS.sha256..."
sha256sum -c --strict CHECKSUMS.sha256 >/dev/null
echo "[OK] CHECKSUMS.sha256 verified ($(wc -l < CHECKSUMS.sha256) tracked files)."

echo "[2/4] Compiling strict-UBSan C11 binaries..."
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
"$CC_BIN" -std=c11 -pedantic-errors -O3 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all \
  src/clifford_t_atq_verify.c -o "$TMP_BIN/clifford_t_atq_verify"
echo "[OK] Compiled all 7 strict-UBSan C11 binaries."

echo "[3/4] Running zero-float standalone Wave 3 + Wave 4 verifier (python3 -I -O)..."
TCOUNT_C_VERIFY="$TMP_BIN/tcount_wave3_verify" \
TCOUNT_C_WAVE4_VERIFY="$TMP_BIN/tcount_wave4_verify" \
TCOUNT_C_EXHAUST="$TMP_BIN/tcount_exhaust" \
TCOUNT_C_GF2M="$TMP_BIN/verify_gf2m_tensor" \
python3 -I -O src/verify.py

echo "[4/4] Running zero-float ATQ & Feynman frontier dual-engine verifier (python3 -I -O)..."
TCOUNT_ATQ_C_VERIFY="$TMP_BIN/clifford_t_atq_verify" \
python3 -I -O src/verify_atq_frontier.py "$@"
