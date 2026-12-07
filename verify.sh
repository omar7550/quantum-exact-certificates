#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"

TMPDIR_VER="$(mktemp -d)"
TMP_VER_JSON="$PWD/.verify_tmp_verification.json"
trap 'rm -rf "$TMPDIR_VER" "$TMP_VER_JSON"' EXIT

echo "[1/7] Re-verifying all exact cyclotomic strategies, classical grids, and all 37 rational NPA sum-of-squares certificates (19 level-1+AB, 12 block level-2/2+AAB, 6 m=2; several minutes on one core)..."
python3 scripts/coloring_game_verify.py --out "$TMP_VER_JSON"
python3 - "$TMP_VER_JSON" << 'PY'
import json, sys
from pathlib import Path

got_path = Path(sys.argv[1])
ref = json.loads(Path("data/coloring_game/verification.json").read_text())
got = json.loads(got_path.read_text())
assert ref == got, "Mismatch in verification.json"
assert got["all_ok"] is True
n_c = len(got["certificates"])
n_b = len(got["block_certificates"])
n_m2 = len(got["m2_certificates"])
print(f"[OK] All {n_c + n_b + n_m2} certificates ({n_c} level-1+AB, {n_b} block, {n_m2} m=2), "
      f"{len(got['pairs'])} (n,m) strategy/classical checks, "
      f"{len(got['hadamard_input_strategies'])} Hadamard-row checks, and "
      f"{len(got['exact_strategies'])} trine-dumping checks match committed verification.json.")
PY

echo "[2/7] Re-verifying exact m = 2 sum-of-squares identities (n = 3..12) and level-1 crossing certificates (n = 3..8)..."
cp data/coloring_game/m2_certificates.json "$TMPDIR_VER/m2_certificates.ref.json"
for f in data/coloring_game/certificates/m2cert_*.json; do
  cp "$f" "$TMPDIR_VER/$(basename "$f").ref"
done
python3 scripts/coloring_game_m2.py
python3 - "$TMPDIR_VER" << 'PY'
import json, sys
from pathlib import Path

tmp = Path(sys.argv[1])
ref = json.loads((tmp / "m2_certificates.ref.json").read_text())
got = json.loads(Path("data/coloring_game/m2_certificates.json").read_text())
assert ref == got, "Mismatch in m2_certificates.json"
assert got["all_ok"] is True
for ref_p in sorted(tmp.glob("m2cert_*.json.ref")):
    name = ref_p.name[:-4]
    cur_p = Path("data/coloring_game/certificates") / name
    assert json.loads(ref_p.read_text()) == json.loads(cur_p.read_text()), f"Mismatch in {name}"
print(f"[OK] m = 2 verification matches committed files ({len(got['identity_checks'])} identities, {len(got['certificates_at_crossing'])} certificates).")
PY

echo "[3/7] Re-assembling results.json from verified certificates and strategies..."
cp data/coloring_game/results.json "$TMPDIR_VER/results.ref.json"
python3 scripts/coloring_game_results.py > /dev/null
python3 - "$TMPDIR_VER" << 'PY'
import json, sys
from pathlib import Path

tmp = Path(sys.argv[1])
ref = json.loads((tmp / "results.ref.json").read_text())
got = json.loads(Path("data/coloring_game/results.json").read_text())
assert ref == got, "Mismatch in results.json"
print("[OK] Rebuilt results.json matches committed data/coloring_game/results.json.")
PY

echo "[4/7] Checking generated note docs/coloring_game_quantum_value_note.md against committed data..."
python3 scripts/coloring_game_write_note.py --check
echo "[OK] Note matches committed data exactly."

echo "[5/7] Re-verifying Phase 4 universal all-n m=3 symbolic SOS theorem and (6,3)/(6,4)/(6,5) bundles (826 Gram blocks)..."
python3 scripts/coloring_game_phase4_certify.py --verify-only
python3 scripts/render_coloring_game_phase4_note.py --check
echo "[OK] Phase 4 exact verification and note check passed."

echo "[6/7] Re-verifying Phase 5 universal symbolic SOS theorems (m=4 and all-(n,m)), 19 exact strategies, and 4 zero-remainder bundles..."
python3 scripts/coloring_game_phase5_certify.py --verify-only
python3 scripts/render_coloring_game_phase5_note.py --check
echo "[OK] Phase 5 exact verification and note check passed."

if python3 -c "import pytest" >/dev/null 2>&1; then
  echo "[7/7] Running algebra, mutation, consistency, trine-dumping, m=2, Phase 4, Phase 5, and hygiene tests..."
  python3 -m pytest -q tests/ -k "not test_certificate_exact and not test_block_certificate_exact"
else
  echo "[7/7] pytest not installed in active python3; core exact verification above already passed."
fi
