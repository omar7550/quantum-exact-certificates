"""Dual-prover exact certification pipeline for Wave 10 Track 16:
Low-Ancilla Distance-Preserving CSS Code Surgery Gadgets for IBM Gross [[144,12,12]]
and Bivariate Bicycle (BB) qLDPC Codes.

Subcommands:
  build                                              write prior_art_pin.json & canonical inputs
  certify --exactb-source FILE [--engine1-threads 2] compile Engine 1 + pinned exactB.c from verified source,
                                                     run Engine 1 + single-threaded exactB + live WORD validation
  verify                                             fail-closed offline artifact & witness verification
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

import css_surgery_lib as lib  # noqa: E402

C_ENGINE1_SOURCE = ROOT / "scripts" / "certify_css_surgery_exact.c"
LIB_SOURCE = ROOT / "scripts" / "css_surgery_lib.py"
CERTIFY_SOURCE = ROOT / "scripts" / "css_surgery_certify.py"
DATA_DIR = ROOT / "data" / "css_surgery_bb"
INPUTS_DIR = DATA_DIR / "inputs"
OUT_PRIOR_ART = DATA_DIR / "prior_art_pin.json"
OUT_FRONTIER = DATA_DIR / "css_surgery_certified_frontier.json"
OUT_EXACTB = DATA_DIR / "crosscheck_exactB.json"


# ==================== Canonical Published Polynomials & Logicals ====================

_GROSS_F = [[0, 0], [1, 0], [2, 0], [3, 0], [6, 0], [7, 0], [8, 0], [9, 0], [1, 3], [5, 3], [7, 3], [11, 3]]
_GROSS_G = [[1, 0], [2, 1], [0, 2], [1, 2], [2, 3], [0, 4]]
_GROSS_H = [[0, 0], [0, 1], [1, 1], [0, 2], [0, 3], [1, 3]]
_GROSS_CROSS_R = [[2, 3], [2, 5], [3, 0], [3, 3], [3, 4], [3, 5]]
_GROSS_CROSS_S = [[1, 3], [1, 5], [2, 0], [2, 4], [3, 2], [3, 4]]


def build_base_specs() -> list[dict[str, Any]]:
    """Canonical specification of the 5 published IBM Bivariate Bicycle base codes."""
    return [
        {
            "code_id": "bb_72_12_6",
            "role": "base_bb",
            "ell": 6,
            "m": 6,
            "A_terms": [[3, 0], [0, 1], [0, 2]],
            "B_terms": [[0, 3], [1, 0], [2, 0]],
            "expected_n": 72,
            "expected_k": 12,
            "expected_d": 6,
            "maxw": 8,
            "published_ref": "Bravyi et al., Nature 627, 778-782 (2024), arXiv:2308.07915 Table 1 [[72,12,6]]",
        },
        {
            "code_id": "bb_90_8_10",
            "role": "base_bb",
            "ell": 15,
            "m": 3,
            "A_terms": [[9, 0], [0, 1], [0, 2]],
            "B_terms": [[0, 0], [2, 0], [7, 0]],
            "expected_n": 90,
            "expected_k": 8,
            "expected_d": 10,
            "maxw": 12,
            "published_ref": "Bravyi et al., Nature 627, 778-782 (2024), arXiv:2308.07915 Table 1 [[90,8,10]]",
        },
        {
            "code_id": "bb_108_8_10",
            "role": "base_bb",
            "ell": 9,
            "m": 6,
            "A_terms": [[3, 0], [0, 1], [0, 2]],
            "B_terms": [[0, 3], [1, 0], [2, 0]],
            "expected_n": 108,
            "expected_k": 8,
            "expected_d": 10,
            "maxw": 12,
            "published_ref": "Bravyi et al., Nature 627, 778-782 (2024), arXiv:2308.07915 Table 1 [[108,8,10]]",
        },
        {
            "code_id": "bb_98_6_12",
            "role": "base_bb",
            "ell": 7,
            "m": 7,
            "A_terms": [[3, 0], [0, 3], [0, 4]],
            "B_terms": [[0, 6], [2, 0], [5, 0]],
            "expected_n": 98,
            "expected_k": 6,
            "expected_d": 12,
            "maxw": 14,
            "published_ref": "Swaroop, Jochym-O'Connor, & Yoder, arXiv:2410.03628 BB_1 [[98,6,12]]",
        },
        {
            "code_id": "bb_144_12_12",
            "role": "base_bb",
            "ell": 12,
            "m": 6,
            "A_terms": [[3, 0], [0, 1], [0, 2]],
            "B_terms": [[0, 3], [1, 0], [2, 0]],
            "expected_n": 144,
            "expected_k": 12,
            "expected_d": 12,
            "maxw": 14,
            "published_ref": "Bravyi et al., Nature 627, 778-782 (2024), arXiv:2308.07915 Table 1 Gross [[144,12,12]]",
        },
    ]


def build_surgery_specs() -> list[dict[str, Any]]:
    """Canonical specification of all 10 minimum-ancilla Super-Vertex Quotient Gauging gadgets."""
    gross_z_unprimed = lib.poly_to_indices(12, 6, lib.poly_transpose(12, 6, _GROSS_F), 1)
    gross_z_primed = sorted(
        lib.poly_to_indices(12, 6, lib.poly_transpose(12, 6, _GROSS_H), 0)
        + lib.poly_to_indices(12, 6, lib.poly_transpose(12, 6, _GROSS_G), 1)
    )
    gross_z_cross = sorted(
        lib.poly_to_indices(12, 6, _GROSS_CROSS_R, 0)
        + lib.poly_to_indices(12, 6, _GROSS_CROSS_S, 1)
    )
    # Exact ZX-dual of gross_z_primed and its [4,4,4] super-vertex partition -> X(g, h)
    bravyi_primed_z_part = [[0, 4, 71, 138], [3, 74, 76, 135], [5, 69, 137, 142]]
    gross_x_primed = sorted(lib.bb_zx_dual_qubit(q, 12, 6) for q in gross_z_primed)
    bravyi_primed_x_part = sorted(
        sorted(lib.bb_zx_dual_qubit(q, 12, 6) for q in grp) for grp in bravyi_primed_z_part
    )

    # Cross-block joint two-logical Z_unprimed * shift_(0,2)(Z_primed) (weight 20)
    hs_02 = [[i % 12, (j + 2) % 6] for i, j in lib.poly_transpose(12, 6, _GROSS_H)]
    gs_02 = [[i % 12, (j + 2) % 6] for i, j in lib.poly_transpose(12, 6, _GROSS_G)]
    gross_z_primed_s02 = sorted(
        lib.poly_to_indices(12, 6, hs_02, 0) + lib.poly_to_indices(12, 6, gs_02, 1)
    )
    gross_joint_zuzp = sorted(set(gross_z_unprimed) ^ set(gross_z_primed_s02))

    return [
        {
            "code_id": "bb_72_12_6_Z_nanc0",
            "role": "surgery_gadget",
            "base_code_id": "bb_72_12_6",
            "logical_type": "Z",
            "target_logical_name": "Z_min_w6",
            "measurement_class": "single_logical",
            "target_logical": [0, 3, 4, 5, 19, 23],
            "super_vertices": [[0, 3, 4, 5, 19, 23]],
            "explicit_cycles": False,
            "maxw": 8,
            "benchmark_ref_id": "baseline_1vert_bb72",
            "benchmark_n_anc": 9,
            "benchmark_total_anc": 15,
            "note": "Provably globally optimal n_anc=0 (direct weight-6 check append; 1 added check, 0 ancilla data qubits, 0 cycles, w=(6,6), deg=7); beats 1-vertex gauging comparator (9 data / 15 total).",
        },
        {
            "code_id": "bb_90_8_10_Z_nanc3",
            "role": "surgery_gadget",
            "base_code_id": "bb_90_8_10",
            "logical_type": "Z",
            "target_logical_name": "Z_min_w10",
            "measurement_class": "single_logical",
            "target_logical": [0, 1, 2, 18, 19, 38, 50, 56, 65, 80],
            "super_vertices": [[0, 1, 38, 80], [2, 19, 50], [18, 56, 65]],
            "explicit_cycles": False,
            "maxw": 12,
            "benchmark_ref_id": "baseline_1vert_bb90",
            "benchmark_n_anc": 15,
            "benchmark_total_anc": 25,
            "note": "Certified upper bound n_anc=3 (optimality open vs analytic LB >=1); w=(7,6), deg=7. Pinned BB90 support has 13 weight-2 overlaps and 1 weight-4 overlap, so baseline_1vert_bb90 (15/25) is a nominal 3w/2 counting comparator.",
        },
        {
            "code_id": "bb_108_8_10_Z_nanc1",
            "role": "surgery_gadget",
            "base_code_id": "bb_108_8_10",
            "logical_type": "Z",
            "target_logical_name": "Z_min_w10",
            "measurement_class": "single_logical",
            "target_logical": [0, 5, 14, 21, 30, 38, 56, 79, 94, 101],
            "super_vertices": [[0, 5, 21, 38, 56], [14, 30, 79, 94, 101]],
            "explicit_cycles": False,
            "maxw": 12,
            "benchmark_ref_id": "baseline_1vert_bb108",
            "benchmark_n_anc": 15,
            "benchmark_total_anc": 27,
            "note": "Provably globally optimal n_anc=1 (n_anc=0 impossible for w_Z'<10); 0 cycles; w=(7,6), deg=7; 15x data / 9x total reduction.",
        },
        {
            "code_id": "bb_98_6_12_swaroop_Z3_nanc3",
            "role": "surgery_gadget",
            "base_code_id": "bb_98_6_12",
            "logical_type": "Z",
            "target_logical_name": "Swaroop_Z3_w12",
            "measurement_class": "single_logical",
            "target_logical": [10, 17, 35, 39, 42, 43, 53, 55, 61, 70, 84, 89],
            "super_vertices": [[10, 17, 61, 89], [35, 42, 53, 70], [39, 43, 55, 84]],
            "explicit_cycles": False,
            "maxw": 14,
            "benchmark_ref_id": "swaroop_2024_bb98_Z3",
            "benchmark_n_anc": 17,
            "benchmark_total_anc": 35,
            "note": "Exact same Swaroop et al. (2410.03628) logical Z_3; cuts n_anc 17->3 and total ancillae 35->6 at identical w=(7,6), deg=7.",
        },
        {
            "code_id": "gross_144_wy_unprimed_Z_nanc3",
            "role": "surgery_gadget",
            "base_code_id": "bb_144_12_12",
            "logical_type": "Z",
            "target_logical_name": "Z(0, f^T) [primed Z, ZX-dual of X(f,0)]",
            "measurement_class": "single_logical",
            "target_logical": gross_z_unprimed,
            "super_vertices": [[72, 90, 105, 126], [81, 102, 132, 141], [96, 108, 117, 138]],
            "explicit_cycles": False,
            "maxw": 14,
            "benchmark_ref_id": "williamson_yoder_2024_gross_unprimed",
            "benchmark_n_anc": 22,
            "benchmark_total_anc": 41,
            "note": "Gross primed Z logical Z(0,f^T) (exact ZX-dual of Williamson-Yoder unprimed X(f,0): 2410.02213 n_anc=22, tot=41; Cowtan SSIP r=3: 2407.09423 n_anc=78, tot=150); cuts to n_anc=3, tot=6, w=(7,6), deg=7.",
        },
        {
            "code_id": "gross_144_bravyi_primed_Z_nanc3",
            "role": "surgery_gadget",
            "base_code_id": "bb_144_12_12",
            "logical_type": "Z",
            "target_logical_name": "Z(h^T, g^T) [unprimed Z]",
            "measurement_class": "single_logical",
            "target_logical": gross_z_primed,
            "super_vertices": bravyi_primed_z_part,
            "explicit_cycles": False,
            "maxw": 14,
            "benchmark_ref_id": "cowtan_2024_ssip_gross_primed",
            "benchmark_n_anc": 18,
            "benchmark_total_anc": 30,
            "note": "Exact Bravyi et al. unprimed Gross logical Z(h^T,g^T) (Cowtan SSIP r=1: n_anc=18, tot=30; Tour de Gross single: n_anc=18, tot=33; Bravyi naive: 1380); cuts to n_anc=3, tot=6, w=(7,6), deg=7, ancilla degrees [6,6,6].",
        },
        {
            "code_id": "gross_144_bravyi_primed_Z_nanc3_explicit_cycle",
            "role": "surgery_gadget",
            "base_code_id": "bb_144_12_12",
            "logical_type": "Z",
            "target_logical_name": "Z(h^T, g^T) [unprimed Z, explicit cycle]",
            "measurement_class": "single_logical_explicit_cycle",
            "target_logical": gross_z_primed,
            "super_vertices": bravyi_primed_z_part,
            "explicit_cycles": True,
            "maxw": 14,
            "benchmark_ref_id": "tour_de_gross_2025_single",
            "benchmark_n_anc": 18,
            "benchmark_total_anc": 33,
            "note": "Same Gross unprimed Z logical with explicit local weight-3 cycle X-check [144,145,146] (spans the K_3 cycle with a measured local row rather than global deformed-check dependencies; circuit-level FT requires schedule/detector analysis); n_anc=3, tot=7, w=(7,6), deg=7.",
        },
        {
            "code_id": "gross_144_cross_Z_nanc3",
            "role": "surgery_gadget",
            "base_code_id": "bb_144_12_12",
            "logical_type": "Z",
            "target_logical_name": "Z(r, s) [CHRY24]",
            "measurement_class": "single_logical",
            "target_logical": gross_z_cross,
            "super_vertices": [[15, 17, 84, 94], [18, 22, 81, 88], [21, 23, 83, 92]],
            "explicit_cycles": False,
            "maxw": 14,
            "benchmark_ref_id": "tour_de_gross_2025_single",
            "benchmark_n_anc": 18,
            "benchmark_total_anc": 33,
            "note": "Exact Cross et al. (2407.18393) Gross logical Z(r,s); cuts n_anc 18->3 and total ancillae 33->6 vs IBM Tour de Gross (2506.03094) at w=(7,6), deg=7.",
        },
        {
            "code_id": "gross_144_bravyi_primed_X_nanc3",
            "role": "surgery_gadget",
            "base_code_id": "bb_144_12_12",
            "logical_type": "X",
            "target_logical_name": "X(g, h) [primed X]",
            "measurement_class": "single_logical_X",
            "target_logical": gross_x_primed,
            "super_vertices": bravyi_primed_x_part,
            "explicit_cycles": False,
            "maxw": 14,
            "benchmark_ref_id": "tour_de_gross_2025_single",
            "benchmark_n_anc": 18,
            "benchmark_total_anc": 33,
            "note": "Exact ZX-dual X-logical surgery gadget on Gross X(g,h); n_anc=3, m_anc_x=3, m_anc_z=0, tot=6, w=(6,7), deg=7.",
        },
        {
            "code_id": "gross_144_joint_ZuZp_nanc10",
            "role": "surgery_gadget",
            "base_code_id": "bb_144_12_12",
            "logical_type": "Z",
            "target_logical_name": "Z(0,f^T) * shift_(0,2)(Z(h^T,g^T)) [intra-code w20]",
            "measurement_class": "intra_code_joint_two_logical",
            "target_logical": gross_joint_zuzp,
            "super_vertices": [
                [0, 102, 108],
                [1, 76, 117],
                [2, 71, 126, 137],
                [5, 105, 132],
                [67, 96, 133],
                [81, 90, 140, 141],
            ],
            "explicit_cycles": False,
            "maxw": 14,
            "benchmark_ref_id": "tour_de_gross_2025_joint",
            "benchmark_n_anc": 47,
            "benchmark_total_anc": 90,
            "note": "Dedicated single-operation intra-code joint measurement within one 144-qubit Gross block (weight 20, split 6/14 across L/R polynomial halves; certified upper bound n_anc=10, tot=16, w=(7,7), deg=7; 3.00x below single-op 1-vertex floor 30 data). Scope-labeled comparator: Tour de Gross App. A.3 in-module combined 15-Pauli LPU uses 47 data / 90 total (different weight-24 Z_1 Z_7 support).",
        },
    ]


def build_prior_art_pin() -> dict[str, Any]:
    """Pin all exact published IBM BB CSS surgery benchmarks (zero floats)."""
    return {
        "schema": "qc-lab/css-surgery-bb-prior-art-pin/v1",
        "track": "Wave 10 Track 16 (qc-css-surgery-bb-ancilla-frontier)",
        "sources": [
            {
                "ref_id": "bravyi_2024_nature",
                "arxiv": "2308.07915",
                "citation": "Bravyi, Cross, Gambetta, Maslov, Rall, & Yoder, Nature 627, 778-782 (2024)",
                "role": "IBM Bivariate Bicycle base codes [[72,12,6]], [[90,8,10]], [[108,8,10]], [[144,12,12]], and naive CKBB surgery estimate (Sec. 9.4: 690 per ancilla system, 1380 for two systems).",
            },
            {
                "ref_id": "cowtan_2024_ssip",
                "arxiv": "2407.09423",
                "citation": "Cowtan, SSIP: automated surgery with quantum LDPC codes (2024)",
                "role": "Homological CSS surgery benchmarks on Gross [[144,12,12]] (single-qubit and same-block internal merges; distance upper-bounded via QDistRnd only).",
            },
            {
                "ref_id": "cross_2024_qldpc_surgery",
                "arxiv": "2407.18393",
                "citation": "Cross, He, Rall, & Yoder, Improved QLDPC Surgery: Logical Measurements and Bridging Codes (2024)",
                "role": "Mono-layer gauge-fixed surgery and 103-qubit combined ancilla system for 8 logical Pauli measurements on Gross [[144,12,12]] (CPLEX ILP).",
            },
            {
                "ref_id": "williamson_yoder_2024_gauging",
                "arxiv": "2410.02213",
                "citation": "Williamson & Yoder, Low-overhead fault-tolerant quantum computation by gauging logical operators, Nature Physics (2024)",
                "role": "Single-vertex gauging measurement on Gross [[144,12,12]] (n_anc=22 data, 41 total, w=(6,7), deg=7) and Two-Gross [[288,12,18]] (n_anc=34, 65 total) (CPLEX ILP).",
            },
            {
                "ref_id": "ide_2024_homological",
                "arxiv": "2410.02753",
                "citation": "Ide, Gowda, Nadkarni, & Dauphinais, Fault-tolerant logical measurements via homological measurement (2024)",
                "role": "Edge-expanded homological measurement framework establishing linear-in-weight ancilla scaling and Cheeger expansion sufficient conditions (benchmarked on LP/HGP codes).",
            },
            {
                "ref_id": "swaroop_2024_adapters",
                "arxiv": "2410.03628",
                "citation": "Swaroop, Jochym-O'Connor, & Yoder, Universal adapters between quantum LDPC codes (2024)",
                "role": "Auxiliary-graph gauging measurements on BB_1 [[98,6,12]] (Z_1 weight-14: n_anc=23, tot=47; Z_3 weight-12: n_anc=17, tot=35; w=(7,6), deg=7; CPLEX ILP).",
            },
            {
                "ref_id": "yoder_2025_tour_de_gross",
                "arxiv": "2506.03094",
                "citation": "Yoder, Schoute, Rall, Pritchett, Gambetta, Cross, Carroll, & Beverland, Tour de gross: A modular quantum computer based on bivariate bicycle codes (2025)",
                "role": "State-of-the-art published Gross [[144,12,12]] gauging LPU: n_anc=18 data (33 total for G_r, 35 total for G_l) per individual logical; 47 data / 90 total for combined in-module 15-Pauli LPU on selected logical pair incl. weight-24 Z_1 Z_7 (App. A.3, w<=7, deg<=7, CPLEX ILP).",
            },
        ],
        "benchmarks": [
            {
                "benchmark_id": "bravyi_2024_gross_naive_ckbb",
                "source_ref": "bravyi_2024_nature",
                "base_code": "[[144,12,12]]",
                "operation": "single ancilla system (30*(2d-1) at d=12; combined two-system total is 1380)",
                "logical_weight": 12,
                "n_anc_data": None,
                "m_anc_checks": None,
                "total_ancilla": 690,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "analytic_23_layer_CKBB",
            },
            {
                "benchmark_id": "cowtan_2024_ssip_gross_unprimed",
                "source_ref": "cowtan_2024_ssip",
                "base_code": "[[144,12,12]]",
                "operation": "single_logical unprimed X or primed Z (depth r=3)",
                "logical_weight": 12,
                "n_anc_data": 78,
                "m_anc_checks": 72,
                "total_ancilla": 150,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "probabilistic_QDistRnd_only",
            },
            {
                "benchmark_id": "cowtan_2024_ssip_gross_primed",
                "source_ref": "cowtan_2024_ssip",
                "base_code": "[[144,12,12]]",
                "operation": "single_logical primed X or unprimed Z (depth r=1)",
                "logical_weight": 12,
                "n_anc_data": 18,
                "m_anc_checks": 12,
                "total_ancilla": 30,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "probabilistic_QDistRnd_only",
            },
            {
                "benchmark_id": "cowtan_2024_ssip_gross_internal_r1",
                "source_ref": "cowtan_2024_ssip",
                "base_code": "[[144,12,12]]",
                "operation": "same-block internal joint merge (3 disjoint Z pairs only, depth r=1)",
                "logical_weight": 24,
                "n_anc_data": 18,
                "m_anc_checks": None,
                "total_ancilla": None,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "probabilistic_QDistRnd_only",
            },
            {
                "benchmark_id": "cowtan_2024_ssip_gross_internal_r2",
                "source_ref": "cowtan_2024_ssip",
                "base_code": "[[144,12,12]]",
                "operation": "same-block internal joint merge (depth r=2)",
                "logical_weight": 24,
                "n_anc_data": 48,
                "m_anc_checks": None,
                "total_ancilla": None,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "probabilistic_QDistRnd_only",
            },
            {
                "benchmark_id": "cross_2024_gross_lpu8",
                "source_ref": "cross_2024_qldpc_surgery",
                "base_code": "[[144,12,12]]",
                "operation": "combined 8-measurement mono-layer LPU (X,Z,X',Z',Y,Y',XX',ZZ')",
                "logical_weight": 12,
                "n_anc_data": None,
                "m_anc_checks": None,
                "total_ancilla": 103,
                "w_max": 8,
                "deg_max": 8,
                "distance_provenance": "single_prover_CPLEX_ILP",
            },
            {
                "benchmark_id": "williamson_yoder_2024_gross_unprimed",
                "source_ref": "williamson_yoder_2024_gauging",
                "base_code": "[[144,12,12]]",
                "operation": "single_logical X(alpha*f, 0) [unprimed gauging, 18+4 edges]",
                "logical_weight": 12,
                "n_anc_data": 22,
                "m_anc_checks": 19,
                "total_ancilla": 41,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "single_prover_CPLEX_ILP",
            },
            {
                "benchmark_id": "swaroop_2024_bb98_Z1",
                "source_ref": "swaroop_2024_adapters",
                "base_code": "[[98,6,12]]",
                "operation": "single_logical Z_1 (weight 14)",
                "logical_weight": 14,
                "n_anc_data": 23,
                "m_anc_checks": 24,
                "total_ancilla": 47,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "single_prover_CPLEX_ILP",
            },
            {
                "benchmark_id": "swaroop_2024_bb98_Z3",
                "source_ref": "swaroop_2024_adapters",
                "base_code": "[[98,6,12]]",
                "operation": "single_logical Z_3 (weight 12)",
                "logical_weight": 12,
                "n_anc_data": 17,
                "m_anc_checks": 18,
                "total_ancilla": 35,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "single_prover_CPLEX_ILP",
            },
            {
                "benchmark_id": "tour_de_gross_2025_single",
                "source_ref": "yoder_2025_tour_de_gross",
                "base_code": "[[144,12,12]]",
                "operation": "single_logical G_r (X_7 or Z_1; 18 edges, 12 vertices, 3 cycles)",
                "logical_weight": 12,
                "n_anc_data": 18,
                "m_anc_checks": 15,
                "total_ancilla": 33,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "single_prover_CPLEX_ILP",
            },
            {
                "benchmark_id": "tour_de_gross_2025_single_gl",
                "source_ref": "yoder_2025_tour_de_gross",
                "base_code": "[[144,12,12]]",
                "operation": "single_logical G_l (X_1 or Z_7; 18 edges, 12 vertices, 5 cycles)",
                "logical_weight": 12,
                "n_anc_data": 18,
                "m_anc_checks": 17,
                "total_ancilla": 35,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "single_prover_CPLEX_ILP",
            },
            {
                "benchmark_id": "tour_de_gross_2025_joint",
                "source_ref": "yoder_2025_tour_de_gross",
                "base_code": "[[144,12,12]]",
                "operation": "combined in-module 15-Pauli LPU on pair incl. wt-24 Z_1 Z_7 (App. A.3, 18+18+11 edges)",
                "logical_weight": 24,
                "n_anc_data": 47,
                "m_anc_checks": 43,
                "total_ancilla": 90,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "single_prover_CPLEX_ILP",
            },
            {
                "benchmark_id": "baseline_1vert_bb72",
                "source_ref": "williamson_yoder_2024_gauging",
                "base_code": "[[72,12,6]]",
                "operation": "1-vertex graph-like gauging floor (3*w/2 edges, w=6, distinct wt-2 overlaps)",
                "logical_weight": 6,
                "n_anc_data": 9,
                "m_anc_checks": 6,
                "total_ancilla": 15,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "analytic_1vert_floor_verified",
            },
            {
                "benchmark_id": "baseline_1vert_bb90",
                "source_ref": "williamson_yoder_2024_gauging",
                "base_code": "[[90,8,10]]",
                "operation": "nominal 3*w/2 counting comparator (w=10; pinned support has 1 wt-4 overlap)",
                "logical_weight": 10,
                "n_anc_data": 15,
                "m_anc_checks": 10,
                "total_ancilla": 25,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "nominal_3w_over_2_counting_comparator",
            },
            {
                "benchmark_id": "baseline_1vert_bb108",
                "source_ref": "williamson_yoder_2024_gauging",
                "base_code": "[[108,8,10]]",
                "operation": "1-vertex graph-like gauging floor (3*w/2 edges, w=10, distinct wt-2 overlaps)",
                "logical_weight": 10,
                "n_anc_data": 15,
                "m_anc_checks": 12,
                "total_ancilla": 27,
                "w_max": 7,
                "deg_max": 7,
                "distance_provenance": "analytic_1vert_floor_verified",
            },
        ],
    }


def instantiate_all_codes() -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]]]:
    """Build all 5 base BB codes and all 10 merged surgery codes from canonical specs."""
    base_specs = build_base_specs()
    surgery_specs = build_surgery_specs()

    base_codes: dict[str, dict[str, Any]] = {}
    all_items: list[dict[str, Any]] = []

    for bspec in base_specs:
        code = lib.build_bb_code(bspec["ell"], bspec["m"], bspec["A_terms"], bspec["B_terms"])
        if code["n"] != bspec["expected_n"] or code["k"] != bspec["expected_k"]:
            raise ValueError(
                f"{bspec['code_id']}: base (n,k)=({code['n']},{code['k']}) != "
                f"expected ({bspec['expected_n']},{bspec['expected_k']})"
            )
        base_codes[bspec["code_id"]] = code
        all_items.append({"spec": bspec, "code": code, "axioms": None})

    for sspec in surgery_specs:
        base_code = base_codes[sspec["base_code_id"]]
        merged = lib.build_supervertex_surgery_code(
            base_code,
            sspec["logical_type"],
            sspec["target_logical"],
            sspec["super_vertices"],
            explicit_cycles=bool(sspec["explicit_cycles"]),
        )
        axioms = lib.verify_css_surgery_axioms(
            base_code,
            merged,
            sspec["logical_type"],
            sspec["target_logical"],
            label=sspec["code_id"],
        )
        all_items.append({"spec": sspec, "code": merged, "axioms": axioms})

    return base_codes, all_items


def cmd_build() -> None:
    prior = build_prior_art_pin()
    lib.write_strict_json(OUT_PRIOR_ART, prior)

    _, all_items = instantiate_all_codes()
    INPUTS_DIR.mkdir(parents=True, exist_ok=True)
    for item in all_items:
        cid = item["spec"]["code_id"]
        txt = lib.format_certifier_input(item["code"])
        lib.write_atomic_ascii(INPUTS_DIR / f"{cid}.txt", txt)
    print(f"Built {OUT_PRIOR_ART.relative_to(ROOT)} and {len(all_items)} canonical input files.")


def _compile_engine1_from_source(c_source: Path, out_bin: Path) -> None:
    """Compile Engine 1 directly from verified C11 source with strict warnings and runtime UB checks."""
    cmd = [
        "cc",
        "-std=c11",
        "-pedantic-errors",
        "-O3",
        "-Wall",
        "-Wextra",
        "-Werror",
        "-DNDEBUG",
        "-fsanitize=undefined",
        "-fno-sanitize-recover=all",
        "-pthread",
        "-o",
        str(out_bin),
        str(c_source),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Engine 1 compilation failed: rc={proc.returncode} stderr={proc.stderr!r}")


def _compile_exactb_from_source(exactb_source: Path, out_bin: Path) -> None:
    """Compile SHA-256-verified exactB.c directly from source with runtime UB checks."""
    cmd = [
        "cc",
        "-O3",
        "-fsanitize=undefined",
        "-fno-sanitize-recover=all",
        "-pthread",
        "-o",
        str(out_bin),
        str(exactb_source),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"exactB compilation failed: rc={proc.returncode} stderr={proc.stderr!r}")


def _run_engine1(
    engine1_bin: Path,
    input_path: Path,
    maxw: int,
    threads: int,
    sym_mode: int,
    c_sha: str,
) -> dict[str, Any]:
    cmd = [
        str(engine1_bin),
        "--input",
        str(input_path),
        "--maxw",
        str(maxw),
        "--threads",
        str(threads),
        "--sym-mode",
        str(sym_mode),
        "--side",
        "both",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Engine 1 failed on {input_path.name}: rc={proc.returncode} stderr={proc.stderr!r}")
    out = lib.loads_strict_json(proc.stdout)
    out["c_source_sha256"] = c_sha
    return out


def _run_exactb_for_code(
    exactb_bin: Path,
    code_id: str,
    code: dict[str, Any],
    exact_d_z: int,
    exact_d_x: int,
    tdir: Path,
) -> list[dict[str, Any]]:
    """Run compiled pinned exactB single-threaded (--threads 1) and validate live WORD supports."""
    fx = tdir / f"{code_id}.hx"
    fz = tdir / f"{code_id}.hz"
    fg = tdir / f"{code_id}.gens"
    fx.write_text(
        f"{code['n']} {len(code['hx'])}\n" + "".join(" ".join(str(q) for q in r) + "\n" for r in code["hx"]),
        encoding="ascii",
    )
    fz.write_text(
        f"{code['n']} {len(code['hz'])}\n" + "".join(" ".join(str(q) for q in r) + "\n" for r in code["hz"]),
        encoding="ascii",
    )
    has_gens = len(code["gens"]) > 0
    if has_gens:
        fg.write_text(
            "".join(" ".join(str(v) for v in g) + "\n" for g in code["gens"]),
            encoding="ascii",
        )
        modes = [("translations", ["--group", str(fg)])]
    else:
        modes = [("no_symmetry", [])]

    runs: list[dict[str, Any]] = []
    for side, d_val, parity in (("Z", exact_d_z, code["parity_Z"]), ("X", exact_d_x, code["parity_X"])):
        for mode_name, extra in modes:
            for w_val, expect in ((d_val - 1, "none"), (d_val, "yes")):
                cmd = [
                    str(exactb_bin),
                    str(fx),
                    str(fz),
                    "--side",
                    side,
                    "--W",
                    str(w_val),
                    "--threads",
                    "1",
                ] + extra
                proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
                if proc.returncode != 0:
                    raise RuntimeError(
                        f"exactB failed on {code_id} ({side}, W={w_val}): rc={proc.returncode} stderr={proc.stderr!r}"
                    )
                if proc.stderr.strip():
                    raise RuntimeError(f"exactB emitted unexpected stderr on {code_id} ({side}, W={w_val}): {proc.stderr!r}")
                out_lines = proc.stdout.splitlines()
                for ln in out_lines:
                    upper = ln.upper()
                    if "INCOMPLETE" in upper or "NODE-LIMIT" in upper or "WARNING" in upper or "ERROR" in upper:
                        raise RuntimeError(f"exactB reported diagnostic on {code_id} ({side}, W={w_val}): {ln!r}")
                res_raw = next((ln for ln in out_lines if ln.startswith("RESULT ")), "")
                concl = next((ln for ln in out_lines if ln.startswith("CONCLUSION:")), "")
                word_lines = [ln for ln in out_lines if ln.startswith("WORD ")]
                res_clean = re.sub(r" (wall|cpu|setup)=[0-9.]+", "", res_raw)
                m = re.search(r"found=(\w+)", res_clean)
                found = m.group(1) if m else "?"
                if expect == "yes":
                    if len(word_lines) != 1:
                        raise RuntimeError(
                            f"exactB positive run on {code_id} ({side}, W={w_val}) missing single WORD line"
                        )
                    word: list[int] | None = lib.parse_exactb_word_line(
                        word_lines[0], w_val, f"{code_id}:exactB:{side}"
                    )
                else:
                    if word_lines:
                        raise RuntimeError(
                            f"exactB negative run on {code_id} ({side}, W={w_val}) emitted unexpected WORD line"
                        )
                    word = None
                ok = proc.returncode == 0 and found == expect
                run_obj = {
                    "code_id": code_id,
                    "side": side,
                    "mode": mode_name,
                    "W": w_val,
                    "expected": expect,
                    "found": found,
                    "word": word,
                    "conclusion": concl,
                    "result": res_clean,
                    "agrees": ok,
                }
                lib.validate_exactb_run(
                    run_obj,
                    code=code,
                    code_id=code_id,
                    side=side,
                    expected_mode=mode_name,
                    expected_w=w_val,
                    expected=expect,
                    parity=parity,
                )
                runs.append(run_obj)
    return runs


def cmd_certify(exactb_source: Path, engine1_threads: int) -> None:
    if not lib.is_strict_int(engine1_threads) or engine1_threads < 1 or engine1_threads > 16:
        raise ValueError(f"invalid engine1_threads: {engine1_threads!r}")

    lib.reject_symlink_path(exactb_source)
    lib.reject_symlink_path(C_ENGINE1_SOURCE)
    xb_bytes = exactb_source.read_bytes()
    xb_sha = lib.sha256_bytes(xb_bytes)
    if xb_sha != lib.EXACTB_EXPECTED_SHA256:
        raise ValueError(f"exactB.c SHA-256 mismatch: {xb_sha} != {lib.EXACTB_EXPECTED_SHA256}")

    c_bytes = C_ENGINE1_SOURCE.read_bytes()
    c_sha = lib.sha256_bytes(c_bytes)

    cmd_build()

    lib_sha = lib.sha256_bytes(LIB_SOURCE.read_bytes())
    certify_sha = lib.sha256_bytes(CERTIFY_SOURCE.read_bytes())
    prior_sha = lib.sha256_bytes(OUT_PRIOR_ART.read_bytes())

    _, all_items = instantiate_all_codes()
    base_d_map: dict[str, tuple[int, int]] = {}
    entries: list[dict[str, Any]] = []
    exactb_runs: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="css_surg_cert_") as tmp:
        tdir = Path(tmp)
        staged_c = tdir / "certify_css_surgery_exact.c"
        staged_xb = tdir / "exactB.c"
        staged_c.write_bytes(c_bytes)
        staged_xb.write_bytes(xb_bytes)
        engine1_bin = tdir / "certify_css_surgery_exact"
        exactb_bin = tdir / "exactB_verified"
        _compile_engine1_from_source(staged_c, engine1_bin)
        _compile_exactb_from_source(staged_xb, exactb_bin)

        for item in all_items:
            spec = item["spec"]
            code = item["code"]
            axioms = item["axioms"]
            cid = spec["code_id"]
            inp_path = INPUTS_DIR / f"{cid}.txt"
            inp_sha = lib.sha256_bytes(inp_path.read_bytes())

            sym_mode = 1 if len(code["gens"]) > 0 else 0
            e1_raw = _run_engine1(engine1_bin, inp_path, spec["maxw"], engine1_threads, sym_mode, c_sha)
            e1_val = lib.validate_engine1_result(
                e1_raw,
                code,
                inp_sha,
                c_sha,
                cid,
                expected_maxw=spec["maxw"],
                expected_sym_mode=sym_mode,
            )
            dz = e1_val["exact_d_Z"]
            dx = e1_val["exact_d_X"]

            if spec["role"] == "base_bb":
                if dz != spec["expected_d"] or dx != spec["expected_d"]:
                    raise ValueError(f"{cid}: base distance ({dx},{dz}) != expected {spec['expected_d']}")
                base_d_map[cid] = (dx, dz)
            else:
                b_dx, b_dz = base_d_map[spec["base_code_id"]]
                if dx < b_dx or dz < b_dz:
                    raise ValueError(
                        f"{cid}: distance NOT preserved! merged ({dx},{dz}) < base ({b_dx},{b_dz})"
                    )

            xb_for_code = _run_exactb_for_code(exactb_bin, cid, code, dz, dx, tdir)
            exactb_runs.extend(xb_for_code)

            entry: dict[str, Any] = {
                "code_id": cid,
                "role": spec["role"],
                "input_relpath": str(inp_path.relative_to(ROOT)),
                "input_sha256": inp_sha,
                "n": code["n"],
                "mx": code["mx"],
                "mz": code["mz"],
                "rank_x": code["rank_x"],
                "rank_z": code["rank_z"],
                "k": code["k"],
                "w_x": code["w_x"],
                "w_z": code["w_z"],
                "deg_max": code["deg_max"],
                "connected": code["connected"],
                "parity_Z": code["parity_Z"],
                "parity_X": code["parity_X"],
                "exact_d_X": dx,
                "exact_d_Z": dz,
                "exact_d": min(dx, dz),
                "engine1": e1_raw,
            }
            if spec["role"] == "base_bb":
                entry["base_spec"] = {
                    "ell": spec["ell"],
                    "m": spec["m"],
                    "A_terms": spec["A_terms"],
                    "B_terms": spec["B_terms"],
                    "published_ref": spec["published_ref"],
                }
            else:
                b_dx, b_dz = base_d_map[spec["base_code_id"]]
                smeta = code["surgery_meta"]
                w_same = code["w_z"] if spec["logical_type"] == "Z" else code["w_x"]
                d_same = b_dz if spec["logical_type"] == "Z" else b_dx
                lb_info = lib.verify_weight_limited_ancilla_lower_bound(d_same, w_same)
                entry["surgery"] = {
                    "base_code_id": spec["base_code_id"],
                    "logical_type": spec["logical_type"],
                    "target_logical_name": spec["target_logical_name"],
                    "measurement_class": spec["measurement_class"],
                    "target_logical": smeta["target_logical"],
                    "target_logical_weight": smeta["target_logical_weight"],
                    "super_vertices": smeta["super_vertices"],
                    "edges": smeta["edges"],
                    "n_anc": smeta["n_anc"],
                    "m_anc_x": smeta["m_anc_x"],
                    "m_anc_z": smeta["m_anc_z"],
                    "total_ancilla": smeta["total_ancilla"],
                    "deformed_opposite_checks": smeta["deformed_opposite_checks"],
                    "cycle_space_dim": smeta["cycle_space_dim"],
                    "redundant_cycles_eliminated": smeta["redundant_cycles_eliminated"],
                    "explicit_cycles": smeta["explicit_cycles"],
                    "ancilla_qubit_degrees": smeta["ancilla_qubit_degrees"],
                    "base_d_X": b_dx,
                    "base_d_Z": b_dz,
                    "distance_preserved": (dx >= b_dx and dz >= b_dz),
                    "analytic_n_anc_lower_bound": lb_info["proven_n_anc_lower_bound"],
                    "benchmark_ref_id": spec["benchmark_ref_id"],
                    "benchmark_n_anc": spec["benchmark_n_anc"],
                    "benchmark_total_anc": spec["benchmark_total_anc"],
                    "axioms": axioms,
                    "note": spec["note"],
                }

            entries.append(entry)
            print(
                f"CERTIFIED {cid:46s} [[{code['n']:3d},{code['k']:2d},({dx:2d},{dz:2d})]] "
                f"w=({code['w_x']},{code['w_z']}) deg={code['deg_max']} exactB=4/4 OK",
                flush=True,
            )

    frontier_doc: dict[str, Any] = {
        "schema": "qc-lab/css-surgery-bb-certified-frontier/v1",
        "track": "Wave 10 Track 16 (qc-css-surgery-bb-ancilla-frontier)",
        "sources": {
            "prior_art_pin_relpath": str(OUT_PRIOR_ART.relative_to(ROOT)),
            "prior_art_pin_sha256": prior_sha,
            "engine1_c_relpath": str(C_ENGINE1_SOURCE.relative_to(ROOT)),
            "engine1_c_sha256": c_sha,
            "lib_py_relpath": str(LIB_SOURCE.relative_to(ROOT)),
            "lib_py_sha256": lib_sha,
            "certify_py_relpath": str(CERTIFY_SOURCE.relative_to(ROOT)),
            "certify_py_sha256": certify_sha,
        },
        "summary": {
            "base_bb_codes_count": sum(1 for e in entries if e["role"] == "base_bb"),
            "surgery_gadgets_count": sum(1 for e in entries if e["role"] == "surgery_gadget"),
            "all_distances_preserved": all(
                e["surgery"]["distance_preserved"] for e in entries if e["role"] == "surgery_gadget"
            ),
            "gross_single_logical_min_n_anc": min(
                e["surgery"]["n_anc"]
                for e in entries
                if e["role"] == "surgery_gadget"
                and e["surgery"]["base_code_id"] == "bb_144_12_12"
                and e["surgery"]["measurement_class"] in ("single_logical", "single_logical_X")
            ),
            "gross_single_logical_min_total_anc": min(
                e["surgery"]["total_ancilla"]
                for e in entries
                if e["role"] == "surgery_gadget"
                and e["surgery"]["base_code_id"] == "bb_144_12_12"
                and e["surgery"]["measurement_class"] in ("single_logical", "single_logical_X")
            ),
            "gross_intra_code_joint_min_n_anc": min(
                e["surgery"]["n_anc"]
                for e in entries
                if e["role"] == "surgery_gadget"
                and e["surgery"]["base_code_id"] == "bb_144_12_12"
                and e["surgery"]["measurement_class"] == "intra_code_joint_two_logical"
            ),
        },
        "entries": entries,
    }
    lib.write_strict_json(OUT_FRONTIER, frontier_doc)

    frontier_sha = lib.sha256_bytes(OUT_FRONTIER.read_bytes())
    exactb_doc: dict[str, Any] = {
        "schema": "qc-lab/css-surgery-bb-exactB-crosscheck/v1",
        "program": {
            "repository": lib.EXACTB_REPO,
            "commit": lib.EXACTB_COMMIT,
            "file": "two-block-and-amplified-codes/src/exactB.c",
            "sha256": xb_sha,
            "license": "MIT",
        },
        "frontier_relpath": str(OUT_FRONTIER.relative_to(ROOT)),
        "frontier_sha256": frontier_sha,
        "total_runs": len(exactb_runs),
        "all_agree": all(r["agrees"] for r in exactb_runs),
        "runs": exactb_runs,
    }
    lib.write_strict_json(OUT_EXACTB, exactb_doc)
    print(f"Wrote {OUT_FRONTIER.relative_to(ROOT)} and {OUT_EXACTB.relative_to(ROOT)} ({len(exactb_runs)} exactB runs).")


def verify_all(base_dir: Path | None = None) -> dict[str, Any]:
    """Fail-closed end-to-end verification of all Track 16 artifacts from scratch."""
    root = ROOT if base_dir is None else base_dir
    c_src = root / "scripts" / "certify_css_surgery_exact.c"
    lib_src = root / "scripts" / "css_surgery_lib.py"
    cert_src = root / "scripts" / "css_surgery_certify.py"
    data_dir = root / "data" / "css_surgery_bb"
    prior_path = data_dir / "prior_art_pin.json"
    frontier_path = data_dir / "css_surgery_certified_frontier.json"
    exactb_path = data_dir / "crosscheck_exactB.json"

    for p in (c_src, lib_src, cert_src, prior_path, frontier_path, exactb_path):
        lib.reject_symlink_path(p)
        if not p.is_file():
            raise ValueError(f"required file missing: {p}")

    prior = lib.read_strict_json(prior_path)
    frontier = lib.read_strict_json(frontier_path)
    exactb = lib.read_strict_json(exactb_path)

    if prior.get("schema") != "qc-lab/css-surgery-bb-prior-art-pin/v1":
        raise ValueError("unexpected prior_art_pin schema")
    if frontier.get("schema") != "qc-lab/css-surgery-bb-certified-frontier/v1":
        raise ValueError("unexpected frontier schema")
    if exactb.get("schema") != "qc-lab/css-surgery-bb-exactB-crosscheck/v1":
        raise ValueError("unexpected exactB crosscheck schema")

    if not lib.strict_json_equal(prior, build_prior_art_pin()):
        raise ValueError("prior_art_pin.json does not match canonical build_prior_art_pin()")

    expected_frontier_keys = {"schema", "track", "sources", "summary", "entries"}
    if not isinstance(frontier, dict) or set(frontier.keys()) != expected_frontier_keys:
        raise ValueError("frontier top-level key set mismatch")
    if frontier.get("track") != "Wave 10 Track 16 (qc-css-surgery-bb-ancilla-frontier)":
        raise ValueError("unexpected frontier track")

    expected_exactb_keys = {
        "schema",
        "program",
        "frontier_relpath",
        "frontier_sha256",
        "total_runs",
        "all_agree",
        "runs",
    }
    if not isinstance(exactb, dict) or set(exactb.keys()) != expected_exactb_keys:
        raise ValueError("crosscheck_exactB top-level key set mismatch")

    # Verify all source relpaths and SHA-256 bindings
    c_sha = lib.sha256_bytes(c_src.read_bytes())
    lib_sha = lib.sha256_bytes(lib_src.read_bytes())
    cert_sha = lib.sha256_bytes(cert_src.read_bytes())
    prior_sha = lib.sha256_bytes(prior_path.read_bytes())
    frontier_sha = lib.sha256_bytes(frontier_path.read_bytes())

    expected_sources = {
        "prior_art_pin_relpath": "data/css_surgery_bb/prior_art_pin.json",
        "prior_art_pin_sha256": prior_sha,
        "engine1_c_relpath": "scripts/certify_css_surgery_exact.c",
        "engine1_c_sha256": c_sha,
        "lib_py_relpath": "scripts/css_surgery_lib.py",
        "lib_py_sha256": lib_sha,
        "certify_py_relpath": "scripts/css_surgery_certify.py",
        "certify_py_sha256": cert_sha,
    }
    srcs = frontier.get("sources")
    if not lib.strict_json_equal(srcs, expected_sources):
        raise ValueError("frontier.sources relpath or SHA-256 mismatch")

    expected_prog = {
        "repository": lib.EXACTB_REPO,
        "commit": lib.EXACTB_COMMIT,
        "file": "two-block-and-amplified-codes/src/exactB.c",
        "sha256": lib.EXACTB_EXPECTED_SHA256,
        "license": "MIT",
    }
    prog = exactb.get("program")
    if not lib.strict_json_equal(prog, expected_prog):
        raise ValueError("exactB pinned program provenance mismatch")
    if exactb.get("frontier_relpath") != "data/css_surgery_bb/css_surgery_certified_frontier.json":
        raise ValueError("crosscheck_exactB frontier_relpath mismatch")
    if exactb.get("frontier_sha256") != frontier_sha:
        raise ValueError("crosscheck_exactB frontier_sha256 mismatch")
    if exactb.get("all_agree") is not True:
        raise ValueError("crosscheck_exactB all_agree is not True")

    # Index benchmarks from prior_art_pin.json
    bench_by_id: dict[str, dict[str, Any]] = {}
    for b in prior.get("benchmarks", []):
        if not isinstance(b, dict) or not isinstance(b.get("benchmark_id"), str):
            raise ValueError("malformed benchmark entry in prior_art_pin.json")
        bench_by_id[b["benchmark_id"]] = b

    # Rebuild all codes from canonical specs and verify every frontier entry against live GF(2)
    base_codes, expected_items = instantiate_all_codes()
    expected_by_id = {it["spec"]["code_id"]: it for it in expected_items}

    entries = frontier.get("entries")
    if not isinstance(entries, list) or len(entries) != len(expected_items):
        raise ValueError(f"frontier entries count mismatch: {len(entries) if isinstance(entries, list) else -1}")

    entry_by_id: dict[str, dict[str, Any]] = {}
    base_entries: list[dict[str, Any]] = []
    surgery_entries: list[dict[str, Any]] = []
    base_d_map: dict[str, tuple[int, int]] = {}

    for e in entries:
        if not isinstance(e, dict) or not isinstance(e.get("code_id"), str):
            raise ValueError("malformed frontier entry")
        cid = e["code_id"]
        if cid in entry_by_id or cid not in expected_by_id:
            raise ValueError(f"unexpected or duplicate code_id in frontier: {cid!r}")
        entry_by_id[cid] = e

        item = expected_by_id[cid]
        spec = item["spec"]
        code = item["code"]

        if e.get("role") != spec["role"]:
            raise ValueError(f"{cid}: role mismatch")

        expected_rel = f"data/css_surgery_bb/inputs/{cid}.txt"
        inp_rel = e.get("input_relpath")
        if inp_rel != expected_rel:
            raise ValueError(f"{cid}: input_relpath {inp_rel!r} != expected {expected_rel!r}")
        inp_path = root / inp_rel
        lib.reject_symlink_path(inp_path)
        expected_bytes = lib.format_certifier_input(code).encode("ascii")
        actual_bytes = inp_path.read_bytes()
        if actual_bytes != expected_bytes:
            raise ValueError(f"{cid}: canonical input file raw bytes mismatch")
        inp_sha = lib.sha256_bytes(actual_bytes)
        if e.get("input_sha256") != inp_sha:
            raise ValueError(f"{cid}: input_sha256 mismatch")

        for field in ("n", "mx", "mz", "rank_x", "rank_z", "k", "w_x", "w_z", "deg_max"):
            val = e.get(field)
            if not lib.is_strict_int(val) or val != code[field]:
                raise ValueError(f"{cid}: field {field}={val!r} != {code[field]!r}")
        for bfield in ("connected", "parity_Z", "parity_X"):
            if e.get(bfield) is not code[bfield]:
                raise ValueError(f"{cid}: bool field {bfield} mismatch")

        expected_sym = 1 if len(code["gens"]) > 0 else 0
        e1_val = lib.validate_engine1_result(
            e.get("engine1"),
            code,
            inp_sha,
            c_sha,
            cid,
            expected_maxw=spec["maxw"],
            expected_sym_mode=expected_sym,
        )
        dx = e.get("exact_d_X")
        dz = e.get("exact_d_Z")
        dmin = e.get("exact_d")
        if (
            not lib.is_strict_int(dx)
            or not lib.is_strict_int(dz)
            or not lib.is_strict_int(dmin)
            or dx != e1_val["exact_d_X"]
            or dz != e1_val["exact_d_Z"]
            or dmin != min(dx, dz)
        ):
            raise ValueError(f"{cid}: exact_d fields inconsistent with Engine 1")

        common_entry_keys = {
            "code_id",
            "role",
            "input_relpath",
            "input_sha256",
            "n",
            "mx",
            "mz",
            "rank_x",
            "rank_z",
            "k",
            "w_x",
            "w_z",
            "deg_max",
            "connected",
            "parity_Z",
            "parity_X",
            "exact_d_X",
            "exact_d_Z",
            "exact_d",
            "engine1",
        }
        if spec["role"] == "base_bb":
            if set(e.keys()) != (common_entry_keys | {"base_spec"}):
                raise ValueError(f"{cid}: base entry key set mismatch")
            expected_base_spec = {
                "ell": spec["ell"],
                "m": spec["m"],
                "A_terms": spec["A_terms"],
                "B_terms": spec["B_terms"],
                "published_ref": spec["published_ref"],
            }
            if not lib.strict_json_equal(e.get("base_spec"), expected_base_spec):
                raise ValueError(f"{cid}: base_spec mismatch")
            if dx != spec["expected_d"] or dz != spec["expected_d"]:
                raise ValueError(f"{cid}: base distance mismatch")
            base_d_map[cid] = (dx, dz)
            base_entries.append(e)
        else:
            if set(e.keys()) != (common_entry_keys | {"surgery"}):
                raise ValueError(f"{cid}: surgery entry key set mismatch")
            s = e.get("surgery")
            if not isinstance(s, dict):
                raise ValueError(f"{cid}: missing surgery block")
            if s.get("base_code_id") != spec["base_code_id"]:
                raise ValueError(f"{cid}: base_code_id mismatch")
            if s.get("logical_type") != spec["logical_type"]:
                raise ValueError(f"{cid}: logical_type mismatch")
            if not lib.strict_json_equal(s.get("target_logical"), code["surgery_meta"]["target_logical"]):
                raise ValueError(f"{cid}: target_logical mismatch")
            if not lib.strict_json_equal(s.get("super_vertices"), code["surgery_meta"]["super_vertices"]):
                raise ValueError(f"{cid}: super_vertices mismatch")

            # Live from-scratch axiom re-verification
            live_ax = lib.verify_css_surgery_axioms(
                base_codes[spec["base_code_id"]],
                code,
                spec["logical_type"],
                s["target_logical"],
                label=cid,
            )

            b_dx, b_dz = base_d_map[spec["base_code_id"]]
            if dx < b_dx or dz < b_dz or s.get("distance_preserved") is not True:
                raise ValueError(f"{cid}: distance preservation failed")

            b_ref_id = s.get("benchmark_ref_id")
            if b_ref_id not in bench_by_id:
                raise ValueError(f"{cid}: unknown benchmark_ref_id {b_ref_id!r}")
            b_rec = bench_by_id[b_ref_id]
            if (
                not lib.is_strict_int(b_rec["n_anc_data"])
                or not lib.is_strict_int(b_rec["total_ancilla"])
                or b_rec["n_anc_data"] != spec["benchmark_n_anc"]
                or b_rec["total_ancilla"] != spec["benchmark_total_anc"]
            ):
                raise ValueError(f"{cid}: benchmark numbers do not match prior_art_pin.json")
            if live_ax["n_anc"] >= spec["benchmark_n_anc"] or live_ax["total_ancilla"] >= spec["benchmark_total_anc"]:
                raise ValueError(f"{cid}: gadget does not strictly beat pinned benchmark")

            # Verify analytic lower bound & EVERY surgery field via recursive strict_json_equal
            w_same = code["w_z"] if spec["logical_type"] == "Z" else code["w_x"]
            d_same = b_dz if spec["logical_type"] == "Z" else b_dx
            lb_info = lib.verify_weight_limited_ancilla_lower_bound(d_same, w_same)
            smeta = code["surgery_meta"]
            expected_surgery = {
                "base_code_id": spec["base_code_id"],
                "logical_type": spec["logical_type"],
                "target_logical_name": spec["target_logical_name"],
                "measurement_class": spec["measurement_class"],
                "target_logical": smeta["target_logical"],
                "target_logical_weight": smeta["target_logical_weight"],
                "super_vertices": smeta["super_vertices"],
                "edges": smeta["edges"],
                "n_anc": smeta["n_anc"],
                "m_anc_x": smeta["m_anc_x"],
                "m_anc_z": smeta["m_anc_z"],
                "total_ancilla": smeta["total_ancilla"],
                "deformed_opposite_checks": smeta["deformed_opposite_checks"],
                "cycle_space_dim": smeta["cycle_space_dim"],
                "redundant_cycles_eliminated": smeta["redundant_cycles_eliminated"],
                "explicit_cycles": smeta["explicit_cycles"],
                "ancilla_qubit_degrees": smeta["ancilla_qubit_degrees"],
                "base_d_X": b_dx,
                "base_d_Z": b_dz,
                "distance_preserved": True,
                "analytic_n_anc_lower_bound": lb_info["proven_n_anc_lower_bound"],
                "benchmark_ref_id": spec["benchmark_ref_id"],
                "benchmark_n_anc": spec["benchmark_n_anc"],
                "benchmark_total_anc": spec["benchmark_total_anc"],
                "axioms": live_ax,
                "note": spec["note"],
            }
            if not lib.strict_json_equal(s, expected_surgery):
                raise ValueError(f"{cid}: surgery metadata or axioms mismatch live exact verification")

            surgery_entries.append(e)

    # Verify no stray input files exist beyond the 15 canonical inputs
    actual_input_names = sorted(p.name for p in (data_dir / "inputs").iterdir() if p.is_file())
    expected_input_names = sorted(f"{cid}.txt" for cid in expected_by_id)
    if actual_input_names != expected_input_names:
        raise ValueError(f"canonical inputs directory mismatch: {actual_input_names!r} != {expected_input_names!r}")

    expected_summary = {
        "base_bb_codes_count": len(base_entries),
        "surgery_gadgets_count": len(surgery_entries),
        "all_distances_preserved": all(e["surgery"]["distance_preserved"] for e in surgery_entries),
        "gross_single_logical_min_n_anc": min(
            e["surgery"]["n_anc"]
            for e in surgery_entries
            if e["surgery"]["base_code_id"] == "bb_144_12_12"
            and e["surgery"]["measurement_class"] in ("single_logical", "single_logical_X")
        ),
        "gross_single_logical_min_total_anc": min(
            e["surgery"]["total_ancilla"]
            for e in surgery_entries
            if e["surgery"]["base_code_id"] == "bb_144_12_12"
            and e["surgery"]["measurement_class"] in ("single_logical", "single_logical_X")
        ),
        "gross_intra_code_joint_min_n_anc": min(
            e["surgery"]["n_anc"]
            for e in surgery_entries
            if e["surgery"]["base_code_id"] == "bb_144_12_12"
            and e["surgery"]["measurement_class"] == "intra_code_joint_two_logical"
        ),
    }
    if not lib.strict_json_equal(frontier.get("summary"), expected_summary):
        raise ValueError("frontier.summary mismatch")

    # Verify EVERY exactB run (4 runs per code = 60 runs total, zero extras, zero missing)
    runs = exactb.get("runs")
    if not isinstance(runs, list):
        raise ValueError("exactB runs must be a list")
    total_runs_val = exactb.get("total_runs")
    if not lib.is_strict_int(total_runs_val) or total_runs_val != len(runs):
        raise ValueError("exactB total_runs mismatch")
    if len(runs) != 4 * len(entries):
        raise ValueError(f"exactB run count mismatch: {len(runs)} != {4 * len(entries)}")

    seen_keys: set[tuple[str, str, str, int, str]] = set()
    for r in runs:
        cid = r.get("code_id")
        if cid not in entry_by_id:
            raise ValueError(f"exactB run for unknown code_id: {cid!r}")
        e = entry_by_id[cid]
        code = expected_by_id[cid]["code"]
        side = r.get("side")
        if side not in ("Z", "X"):
            raise ValueError(f"{cid}: invalid exactB side {side!r}")
        d_val = e["exact_d_Z"] if side == "Z" else e["exact_d_X"]
        parity = code["parity_Z"] if side == "Z" else code["parity_X"]
        exp_mode = "translations" if len(code["gens"]) > 0 else "no_symmetry"
        w_val = r.get("W")
        if not lib.is_strict_int(w_val):
            raise ValueError(f"{cid}: exactB W is not strict int: {w_val!r}")
        if w_val == d_val - 1:
            expect = "none"
        elif w_val == d_val:
            expect = "yes"
        else:
            raise ValueError(f"{cid}: unexpected exactB W={w_val} for d_{side}={d_val}")
        lib.validate_exactb_run(
            r,
            code=code,
            code_id=cid,
            side=side,
            expected_mode=exp_mode,
            expected_w=w_val,
            expected=expect,
            parity=parity,
        )
        key = (cid, side, exp_mode, w_val, expect)
        if key in seen_keys:
            raise ValueError(f"duplicate exactB run: {key!r}")
        seen_keys.add(key)

    return {
        "prior": prior,
        "frontier": frontier,
        "exactb": exactb,
        "base_entries": base_entries,
        "surgery_entries": surgery_entries,
        "frontier_sha256": frontier_sha,
        "exactb_sha256": lib.sha256_bytes(exactb_path.read_bytes()),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build", help="Write prior_art_pin.json and canonical certifier input files.")
    p_cert = sub.add_parser(
        "certify",
        help="Compile Engine 1 + SHA-256-verified exactB.c from source and run full dual-prover live certification.",
    )
    p_cert.add_argument("--exactb-source", type=Path, required=True)
    p_cert.add_argument("--engine1-threads", type=int, default=2)
    sub.add_parser("verify", help="Fail-closed offline verification of all artifacts, GF(2) axioms, and 60 witnesses.")

    args = ap.parse_args(argv)
    if args.cmd == "build":
        cmd_build()
        return 0
    if args.cmd == "certify":
        cmd_certify(args.exactb_source, args.engine1_threads)
        return 0
    if args.cmd == "verify":
        res = verify_all()
        print(
            f"VERIFIED OK (offline artifact + GF(2) + 60-witness check): "
            f"{len(res['base_entries'])} base BB codes + "
            f"{len(res['surgery_entries'])} low-ancilla CSS surgery gadgets "
            f"({res['exactb']['total_runs']}/{res['exactb']['total_runs']} single-thread exactB transcripts + 30 WORD witnesses agree). "
            f"For full live source-compiled replay run: scripts/css_surgery_certify.py certify --exactb-source <exactB.c>"
        )
        return 0
    raise ValueError(f"unknown subcommand: {args.cmd!r}")


if __name__ == "__main__":
    sys.exit(main())
