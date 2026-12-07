#!/usr/bin/env python3
"""Deterministic, solver-free, pure-stdlib checker & replay verifier for QMC Swap-Level-2 Phase 2.

Uses ONLY pure Python stdlib and `qc_lab.qmaxcut_swap_l2_phase2` / `qc_lab.qmaxcut_swap_l2`
(100% zero-float exact rational LDL^T + direct symbolic permutation expansion in Q[S_9]).

With `--check` or `--replay`, verifies:
  1. All Phase 2 JSON artifacts in `data/qmaxcut_swap_l2_phase2/` pass strict zero-float,
     no-symlink, LF-only, no-duplicate-key, no-NaN/Inf parsing and canonical formatting.
  2. Exact swap + 3-qubit antisymmetrizer algebra relations on W_4 (n = 9) and exact degree-1
     edge-deletion identity (I - s_e)^2 = 2(I - s_e) directly in Z[S_9].
  3. Exact combinatorial proof of the 4-element minimal forbidden complement antichain
     F_min = {K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2} (including 3P_3 redundancy and coverage of
     every 1-edge deletion of the 3 generators {K_9 - 2K_3, K_9 - (K_3 + 2K_2), K_9 - 4K_2}).
  4. Full zero-float exact rational verification (exact pivoted LDL^T + exact Gershgorin +
     direct symbolic Q[S_9] permutation composition + Aut(G)-Reynolds match on W_4) for all
     four minimal forbidden complements in `sos_certificates.json`, with exact portfolio ID
     completeness.
  5. Exact consistency of `classification_summary.json` (including exact rational spectral
     verification over Q on all 10 non-isomorphic 1-edge deletions of the 3 generators) and
     `prior_art_pin.json`.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "qmaxcut_swap_l2_phase2"
SOS_PATH = DATA_DIR / "sos_certificates.json"
SUMMARY_PATH = DATA_DIR / "classification_summary.json"
PRIOR_ART_PATH = DATA_DIR / "prior_art_pin.json"


def canonical_compact_json(data: dict) -> bytes:
    return (json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8")


def canonical_pretty_json(data: dict) -> bytes:
    return (json.dumps(data, indent=2, allow_nan=False) + "\n").encode("utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Verify/replay QMC Swap-Level-2 Phase 2 exact rational SOS certificates."
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="Verify committed JSON artifacts match canonical serialization and pass full zero-float replay.",
    )
    parser.add_argument(
        "--replay",
        action="store_true",
        help="Alias for --check: full zero-float replay with exact portfolio ID completeness.",
    )
    args = parser.parse_args()
    check_mode = bool(args.check or args.replay)

    sys.path.insert(0, str(ROOT / "src"))
    from qc_lab.qmaxcut_swap_l2 import (
        normalize_edges,
        parse_fraction,
        verify_hamiltonian_upper_bound,
        verify_swap_algebra_relations,
    )
    from qc_lab.qmaxcut_swap_l2_phase2 import (
        EXPECTED_MINIMAL_FORBIDDEN_IDS,
        K3_BRIDGE_K3_COMPLEMENT,
        enumerate_generator_one_edge_deletion_classes,
        graphs_isomorphic,
        has_subgraph_embedding,
        load_json_strict_phase2,
        verify_hamiltonian_exact_nullity,
        verify_phase2_sos_bundle,
    )

    for req_path in (SOS_PATH, SUMMARY_PATH, PRIOR_ART_PATH):
        if not req_path.exists():
            print(f"ERROR: missing Phase 2 artifact {req_path}", file=sys.stderr)
            return 1

    try:
        sos_data = load_json_strict_phase2(SOS_PATH)
        summary_data = load_json_strict_phase2(SUMMARY_PATH)
        prior_art_data = load_json_strict_phase2(PRIOR_ART_PATH)
    except (ValueError, OSError) as exc:
        print(f"ERROR: strict JSON load failed: {exc}", file=sys.stderr)
        return 1

    # Check or canonicalize formatting
    for path, data, fmt_fn in (
        (SOS_PATH, sos_data, canonical_compact_json),
        (SUMMARY_PATH, summary_data, canonical_pretty_json),
        (PRIOR_ART_PATH, prior_art_data, canonical_pretty_json),
    ):
        raw_bytes = path.read_bytes()
        canon_bytes = fmt_fn(data)
        if check_mode:
            if raw_bytes != canon_bytes:
                print(f"ERROR: {path} is not canonically formatted", file=sys.stderr)
                return 1
        else:
            if raw_bytes != canon_bytes:
                path.write_bytes(canon_bytes)

    # 1. Verify swap + 3-qubit antisymmetrizer relations on W_4 (n = 9)
    ok_alg, msg_alg = verify_swap_algebra_relations(9)
    if not ok_alg:
        print(f"ERROR: swap algebra check failed: {msg_alg}", file=sys.stderr)
        return 1

    # 2. Full zero-float SOS bundle + combinatorial + anti-monotonicity replay
    report = verify_phase2_sos_bundle(SOS_PATH)
    if not report["ok"]:
        print(f"ERROR: Phase 2 SOS bundle verification failed:\n{json.dumps(report, indent=2)}", file=sys.stderr)
        return 1

    # 3. Verify exact portfolio completeness and consistency of classification_summary.json
    fmin_list = summary_data.get("minimal_forbidden_complements_4")
    if not isinstance(fmin_list, list) or len(fmin_list) != len(EXPECTED_MINIMAL_FORBIDDEN_IDS):
        print("ERROR: classification_summary.json minimal_forbidden_complements_4 count mismatch", file=sys.stderr)
        return 1
    summary_ids = [str(e.get("sos_certificate_id", "")) for e in fmin_list if isinstance(e, dict)]
    if set(summary_ids) != set(EXPECTED_MINIMAL_FORBIDDEN_IDS):
        print(f"ERROR: summary SOS IDs {summary_ids} != expected {list(EXPECTED_MINIMAL_FORBIDDEN_IDS)}", file=sys.stderr)
        return 1

    # Verify every 1-edge deletion entry in classification_summary.json bijectively over Q
    all_k9_edges = {(i, j) for i in range(9) for j in range(i + 1, 9)}
    fmin_by_name = {
        str(e["complement_name"]): normalize_edges(9, e["complement_edges"])
        for e in sos_data["minimal_forbidden_complements_4"]
    }
    expected_del_classes = enumerate_generator_one_edge_deletion_classes()
    if len(expected_del_classes) != 10:
        print(f"ERROR: independent enumeration found {len(expected_del_classes)} deletion classes, expected 10", file=sys.stderr)
        return 1
    deletions = summary_data.get("generator_one_edge_deletions_10")
    if not isinstance(deletions, list) or len(deletions) != 10:
        print("ERROR: expected exactly 10 non-isomorphic 1-edge deletions in classification_summary.json", file=sys.stderr)
        return 1
    matched_class_indices: set[int] = set()
    seen_del_ids: set[str] = set()
    bridge_matched = False
    for row in deletions:
        row_id = str(row.get("id", ""))
        if not row_id or row_id in seen_del_ids:
            print(f"ERROR: missing or duplicate deletion row id {row_id!r}", file=sys.stderr)
            return 1
        seen_del_ids.add(row_id)
        comp_e = normalize_edges(9, row["complement_edges"])
        g_edges = sorted(all_k9_edges - set(comp_e))
        if len(g_edges) != int(row["num_edges"]):
            print(f"ERROR: edge count mismatch on {row_id}", file=sys.stderr)
            return 1
        cls_matches = [
            idx_c for idx_c, cls in enumerate(expected_del_classes)
            if graphs_isomorphic(9, cls["complement_edges"], comp_e)
        ]
        if len(cls_matches) != 1 or cls_matches[0] in matched_class_indices:
            print(f"ERROR: deletion row {row_id} fails bijective isomorphism match to the 10 generator 1-edge deletions", file=sys.stderr)
            return 1
        matched_class_indices.add(cls_matches[0])
        cov_name = str(row["covered_by_fmin"])
        if cov_name not in fmin_by_name:
            print(f"ERROR: unknown F_min cover {cov_name!r} on {row_id}", file=sys.stderr)
            return 1
        if has_subgraph_embedding(9, comp_e, 9, fmin_by_name[cov_name]) is None:
            print(f"ERROR: {cov_name} does not embed into complement of {row_id}", file=sys.stderr)
            return 1
        u_bound = parse_fraction(row["lambda_max_upper_bound"])
        ok_u, msg_u, _ = verify_hamiltonian_upper_bound(9, g_edges, u_bound)
        if not ok_u:
            print(f"ERROR: upper bound failed on {row_id}: {msg_u}", file=sys.stderr)
            return 1
        is_bridge = graphs_isomorphic(9, comp_e, K3_BRIDGE_K3_COMPLEMENT)
        if row["lambda_max_is_exact_48"]:
            if is_bridge or u_bound != Fraction(48):
                print(f"ERROR: expected non-bridge class with u_bound == 48 on {row_id}", file=sys.stderr)
                return 1
            nullity = verify_hamiltonian_exact_nullity(9, g_edges, Fraction(48))
            if nullity < 1:
                print(f"ERROR: {row_id} has dim ker(48I - H) == 0 (does not attain lambda_max = 48)", file=sys.stderr)
                return 1
        else:
            if not is_bridge or u_bound != Fraction(236, 5):
                print(f"ERROR: exceptional <48 class {row_id} must be K3-bridge-K3 with exact bound 236/5", file=sys.stderr)
                return 1
            nullity = verify_hamiltonian_exact_nullity(9, g_edges, Fraction(236, 5))
            if nullity != 0:
                print(f"ERROR: expected strict inequality lambda_max < 236/5 on {row_id}", file=sys.stderr)
                return 1
            bridge_matched = True
    if len(matched_class_indices) != 10 or not bridge_matched:
        print("ERROR: deletion rows do not cover all 10 generator 1-edge deletion classes", file=sys.stderr)
        return 1

    # Verify prior_art_pin required credits and substantive metadata fields (not just IDs)
    credits_by_id = {
        str(e.get("id", "")): e
        for e in prior_art_data.get("credited_prior_art", [])
        if isinstance(e, dict)
    }
    required_credit_specs = {
        "bene_watts_2024_quantum_1352": ("doi", "10.22331/q-2024-05-22-1352", "2024-05-22"),
        "he_2026_zenodo_24699474": ("doi", "10.5281/zenodo.24699474", "2026-12-01"),
        "omar_2026_q21_qmaxcut_swap_l2_sparse": ("repo", "omar7550/qmaxcut-swap-level2-sparse", "2026-12-04"),
    }
    for req_id, (ref_key, ref_val, pub_date) in required_credit_specs.items():
        entry = credits_by_id.get(req_id)
        if not isinstance(entry, dict):
            print(f"ERROR: missing required prior-art credit {req_id!r}", file=sys.stderr)
            return 1
        if (
            not isinstance(entry.get("authors"), list)
            or not entry["authors"]
            or not all(isinstance(a, str) and a.strip() for a in entry["authors"])
            or not isinstance(entry.get("title"), str)
            or not entry["title"].strip()
            or not isinstance(entry.get("scope"), str)
            or not entry["scope"].strip()
            or entry.get(ref_key) != ref_val
            or entry.get("published") != pub_date
        ):
            print(f"ERROR: incomplete or mismatched prior-art metadata for {req_id!r}", file=sys.stderr)
            return 1

    print(
        "OK: verified Phase 2 complete exact classification at n=9 (lambda_max=48), "
        "exact 4-element F_min antichain, exact Z[S_9] anti-monotonicity, all 4 exact rational "
        "degree-2 swap-SOS certificates (100% zero-float), and all 10 generator 1-edge deletions."
    )
    for r in report["minimal_forbidden_complements_4"]:
        print(
            f"  {r['id']:22s} | |E|={r['num_edges']:2d} | u={r['u_cert']} | "
            f"blocks={r['num_blocks']:2d} (facial_dim={r['total_facial_dim']}) | "
            f"orbits={r['num_pair_orbits']:3d} | S9_supp=({r['sn_support_main']},{r['sn_support_delta']})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
