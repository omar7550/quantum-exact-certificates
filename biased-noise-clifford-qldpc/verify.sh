#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

export PYTHONDONTWRITEBYTECODE=1
PY="${PYTHON:-$(command -v python3.12 || command -v python3)}"

if command -v uv >/dev/null 2>&1; then
  RUN_PY=(uv run --python 3.12 python -O -W error)
  RUN_PYTEST=(uv run --python 3.12 --with pytest pytest -v -W error)
else
  RUN_PY=("$PY" -O -W error)
  RUN_PYTEST=("$PY" -m pytest -v -W error)
fi

echo "==> [1/4] Verifying SHA-256 checksums"
sha256sum -c --strict CHECKSUMS.sha256

echo "==> [2/4] Exact GF(2)/Clifford algebra, Pure-Pauli Dimension Conservation, Griesmer bounds & 168-run exactB check (python -O)"
"${RUN_PY[@]}" scripts/biased_noise_qldpc_certify.py verify

echo "==> [3/4] Deterministic live render & PDF-only publication artifact check (python -O)"
"${RUN_PY[@]}" scripts/render_biased_noise_qldpc_note.py --check

echo "==> [4/4] Full 17-test verification suite (C11+UBSan brute-force fuzzing, tamper, source-pinning & AST controls)"
"${RUN_PYTEST[@]}" tests/test_biased_noise_qldpc.py

echo "==> ALL 4/4 CHECKS PASSED"
