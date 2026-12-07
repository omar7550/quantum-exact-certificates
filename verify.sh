#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"

echo "[1/7] Verifying SHA-256 checksums..."
sha256sum -c CHECKSUMS.sha256 --quiet
echo "[OK] All checksums verified."

echo "[2/7] Re-verifying Phase 1 Conjecture 6.3 (3-state trine bound beta_Q = 3*sqrt(3)/2 - 2)..."
python3 scripts/generate_weiner_trine_cert.py --check

echo "[3/7] Re-verifying Phase 1 four-state facets (gamma_2, gamma_3, gamma_4)..."
python3 scripts/generate_weiner_4state_certs.py --check

echo "[4/7] Re-verifying Phase 2 (gamma_4 closure < 3.22e-7, exact gamma_{3,qubit}, and gamma_5 Level-1)..."
python3 scripts/generate_weiner_phase2_certs.py --check
python3 scripts/render_weiner_phase2_note.py --check

echo "[5/7] Re-verifying Phase 3 (exact gamma_{4,qubit}, 6.03x gamma_5 collapse, complete 5-state census & hierarchies)..."
python3 scripts/generate_weiner_phase3_certs.py --check
python3 scripts/render_weiner_phase3_note.py --check

echo "[6/7] Verifying AST zero-float & zero-solver purity of all exact verification modules..."
python3 - << 'PY'
import ast
from pathlib import Path

forbidden = {"numpy", "scipy", "cvxpy", "clarabel", "scs", "math", "cmath", "mpmath", "sympy"}
for name in [
    "oracles.py",
    "npa_certificates.py",
    "weiner_four_state.py",
    "weiner_phase2.py",
    "weiner_phase3.py",
]:
    path = Path("src/qc_lab") / name
    tree = ast.parse(path.read_text(), filename=str(path))
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AssertionError(f"float literal in {name}:{node.lineno}")
        if isinstance(node, ast.Name) and node.id == "float":
            raise AssertionError(f"float reference in {name}:{node.lineno}")
        if isinstance(node, ast.Import):
            for a in node.names:
                assert a.name.split(".")[0] not in forbidden, f"forbidden import {a.name} in {name}"
        if isinstance(node, ast.ImportFrom) and node.module:
            assert node.module.split(".")[0] not in forbidden, f"forbidden import {node.module} in {name}"
print("[OK] Zero floating-point literals, zero float references, and zero solver/numeric imports across all 5 verifiers.")
PY

if python3 -c "import pytest, numpy" >/dev/null 2>&1; then
  echo "[7/7] Running full pytest suite with warnings as errors..."
  python3 -m pytest -v -W error tests/
else
  echo "[7/7] pytest/numpy not installed in active python3; all pure-stdlib exact verifications above passed."
fi
