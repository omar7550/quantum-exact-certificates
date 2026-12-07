#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"

echo "[1/3] Checking Definition 1 conditions, ranks, and exact Z-distance by complete enumeration (two methods)..."
python3 scripts/qudit_triorth_certify.py --check

echo "[2/3] Checking pinned source quotes and comparison table consistency..."
python3 - << 'PY'
import json
from pathlib import Path

data = Path("data/qudit_triorthogonal")
comp = json.loads((data / "comparison.json").read_text())
allowed = set(comp["status_vocabulary"])
assert {e["status"] for e in comp["entries"]} <= allowed
p7 = sorted(e["length"] for e in comp["entries"] if e["p"] == 7 and isinstance(e["length"], int))
assert p7[0] == 15 and p7[1] == 16, p7
src = json.loads((data / "sources.json").read_text())["sources"]
assert src["arXiv:2610.29457v1"]["eprint_sha256"] == "58b2b60f8490f1d291d0bfd61f77182e2cd774fe728f37ebbb5d8a3d8cab0868"
assert src["zenodo:10.5281/zenodo.24684549"]["version"] == "4.0"
print("[OK] Comparison table and pinned source records verified.")
PY

if python3 -c "import pytest" >/dev/null 2>&1; then
  echo "[3/3] Running pytest suite..."
  python3 -m pytest -q tests/
else
  echo "[3/3] pytest not installed in active python3; core zero-dependency verification above already passed."
fi
