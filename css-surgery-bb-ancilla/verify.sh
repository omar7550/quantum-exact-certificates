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

echo "==> [2/4] Exact GF(2) CSS surgery axioms, raw-byte inputs & 60-witness verification (python -O)"
"${RUN_PY[@]}" scripts/css_surgery_certify.py verify

echo "==> [3/4] Deterministic live render & PDF-only publication artifact check (python -O)"
"${RUN_PY[@]}" scripts/render_css_surgery_note.py --check

echo "==> [4/4] Full 11-test verification suite (C11+UBSan differential fuzzing, tamper & staging controls)"
"${RUN_PYTEST[@]}" tests/test_css_surgery_bb.py

echo "==> ALL 4/4 CHECKS PASSED"
