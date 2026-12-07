#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

echo "[1/6] Checking SHA-256 CHECKSUMS.sha256..."
sha256sum -c --strict CHECKSUMS.sha256 >/dev/null
echo "[OK] CHECKSUMS.sha256 verified ($(wc -l < CHECKSUMS.sha256) files)."

echo "[2/6] Verifying Phase 1 exact rational LDL^T certificates & degree-1 swap SOS (python3 -I -B -O)..."
python3 -I -B -O scripts/generate_qmaxcut_swap_l2_certs.py --check

echo "[3/6] Verifying Phase 1 deterministic note render & strict LF/JSON checks (python3 -I -B -O)..."
python3 -I -B -O scripts/render_qmaxcut_swap_l2_note.py --check

echo "[4/6] Verifying Phase 1 13-graph monotone family inclusions & 8 boundary/29-edge spectral bounds over Q..."
python3 -I -B -O - <<'PY'
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path("src").resolve()))
from qc_lab.qmaxcut_swap_l2 import (
    load_json_strict,
    normalize_edges,
    parse_fraction,
    verify_hamiltonian_upper_bound,
)

certs = load_json_strict(Path("data/qmaxcut_swap_l2/certificates.json"))
census = load_json_strict(Path("data/qmaxcut_swap_l2/census_summary.json"))
fam = census["n9_lambda_max_48_monotone_family"]
all_k9 = {(i, j) for i in range(9) for j in range(i + 1, 9)}
certs_by_id = {c["id"]: c for c in certs["flagship_non_complete"]}

for row in fam["provably_non_exact_non_complete_13"]:
    comp_e = {(min(int(u), int(v)), max(int(u), int(v))) for u, v in row["complement_edges"]}
    g_edges = all_k9 - comp_e
    if len(g_edges) != int(row["num_edges"]):
        raise SystemExit(f"edge count mismatch on {row['complement']}")
    sub = certs_by_id[row["certified_subgraph_id"]]
    if not set(normalize_edges(9, sub["edges"])).issubset(g_edges):
        raise SystemExit(f"subgraph inclusion failed on {row['complement']}")
    if row["proved_l2_lower_bound"] != sub["l_cert"] or parse_fraction(row["proved_l2_lower_bound"]) <= Fraction(48):
        raise SystemExit(f"lower bound check failed on {row['complement']}")

for row in fam["boundary_complements_5_spectral_verified"]:
    comp_e = {(min(int(u), int(v)), max(int(u), int(v))) for u, v in row["complement_edges"]}
    g_edges = sorted(all_k9 - comp_e)
    u = parse_fraction(row["exact_lambda_max"])
    ok_u, msg_u, _ = verify_hamiltonian_upper_bound(9, g_edges, u)
    if not ok_u:
        raise SystemExit(f"boundary spectral check failed on {row['complement']}: {msg_u}")

for row in fam["subgraphs_29_edge_of_k9_minus_2k3"]:
    comp_e = {(min(int(u), int(v)), max(int(u), int(v))) for u, v in row["complement_edges"]}
    g_edges = sorted(all_k9 - comp_e)
    u = parse_fraction(row["lambda_max_upper_bound"])
    ok_u, msg_u, _ = verify_hamiltonian_upper_bound(9, g_edges, u)
    if not ok_u:
        raise SystemExit(f"29-edge spectral check failed on {row['complement']}: {msg_u}")

print("[OK] Verified all 13 monotone family inclusions and all 8 exact boundary/29-edge spectral bounds over Q.")
PY

echo "[5/6] Verifying Phase 2 complete exact n=9 classification, 4 exact rational degree-2 swap-SOS proofs & 10 deletion classes (python3 -I -B -O)..."
python3 -I -B -O scripts/generate_qmaxcut_swap_l2_phase2.py --replay

echo "[6/6] Verifying Phase 2 deterministic note render (python3 -I -B -O)..."
python3 -I -B -O scripts/render_qmaxcut_swap_l2_phase2_note.py --check

echo "[ALL PASS] Complete Phase 1 & Phase 2 zero-float standalone verification passed."
