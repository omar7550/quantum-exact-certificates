"""Build, dual-prover certify, and fail-closed verify the BB / 2BGA Fold-Transversal Clifford frontier.

Zero floating-point arithmetic, zero ``assert`` statements, strict JSON I/O, and
end-to-end exact verification of:
  - Step 0 prior-art pin (data/bb_fold_clifford/prior_art_pin.json)
  - Canonical Engine 1 inputs (data/bb_fold_clifford/inputs/*.txt)
  - Dual-prover exact distance certification across BOTH Z and X sectors:
      * Engine 1: hardened ISO C11 + UBSan prover (scripts/certify_bb_fold_clifford_exact.c)
      * Engine 2: pinned unmodified exactB.c (TimoKellerMath/quantum-error-correction)
  - Exact GF(2) symplectic + exact Z4-phase Pauli-frame-corrected fold-transversal
    Clifford classification (H, universal CZ_{tau_0 t} cosets, fixed-point S/CZ,
    affine CSS automorphisms, dual S_X check, and exact Schreier-Sims |G_log|).

Usage:
  uv run --python 3.12 python scripts/bb_fold_clifford_certify.py build
  uv run --python 3.12 python scripts/bb_fold_clifford_certify.py certify \
      --engine1 /var/tmp/.../certify_bb_fold_clifford_exact \
      --exactb /var/tmp/.../exactB \
      --exactb-source /var/tmp/.../exactB.c \
      --threads 2
  uv run --python 3.12 python scripts/bb_fold_clifford_certify.py verify
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts import bb_fold_clifford_lib as lib

DATA_DIR = ROOT / "data" / "bb_fold_clifford"
INPUTS_DIR = DATA_DIR / "inputs"
PRIOR_ART_PATH = DATA_DIR / "prior_art_pin.json"
OUT_FRONTIER = DATA_DIR / "bb_fold_clifford_certified_frontier.json"
OUT_EXACTB = DATA_DIR / "crosscheck_exactB.json"
C_ENGINE1_SOURCE = ROOT / "scripts" / "certify_bb_fold_clifford_exact.c"
LIB_SOURCE = ROOT / "scripts" / "bb_fold_clifford_lib.py"
CERTIFY_SOURCE = ROOT / "scripts" / "bb_fold_clifford_certify.py"

FRONTIER_SCHEMA = "qc-lab/bb-fold-clifford-frontier/v1"
EXACTB_SCHEMA = "qc-lab/bb-fold-clifford-exactB-crosscheck/v1"
PRIOR_ART_SCHEMA = "qc-lab/bb-fold-clifford-prior-art/v1"


def build_prior_art_pin() -> dict[str, Any]:
    """Primary arXiv LaTeX-verified prior-art ledger for BB/2BGA fold-transversal Clifford codes."""
    return {
        "schema": PRIOR_ART_SCHEMA,
        "track": "qc-bb-fold-transversal-clifford-frontier",
        "sources": [
            {
                "id": "bravyi_nature_2024",
                "arxiv": "2308.07915v2",
                "title": "High-threshold and low-overhead fault-tolerant quantum memory",
                "authors": [
                    "Sergey Bravyi",
                    "Andrew W. Cross",
                    "Jay M. Gambetta",
                    "Dmitri Maslov",
                    "Patrick Rall",
                    "Theodore J. Yoder",
                ],
                "venue": "Nature 627, 778-782 (2024)",
                "published_date": "2023-08-15",
                "updated_date": "2024-02-21",
                "verified_from": "arXiv e-print arXiv_v2.tex Table 1 & Table 3",
                "table3_codes": [
                    {
                        "name": "IBM_72",
                        "n": 72,
                        "k": 12,
                        "d": 6,
                        "d_exact": True,
                        "ell": 6,
                        "m": 6,
                        "A": "x^3 + y + y^2",
                        "B": "y^3 + x + x^2",
                        "weight": 6,
                        "symmetric_swap": True,
                        "certified_in_track": True,
                    },
                    {
                        "name": "IBM_90",
                        "n": 90,
                        "k": 8,
                        "d": 10,
                        "d_exact": True,
                        "ell": 15,
                        "m": 3,
                        "A": "x^9 + y + y^2",
                        "B": "1 + x^2 + x^7",
                        "weight": 6,
                        "symmetric_swap": False,
                        "certified_in_track": True,
                    },
                    {
                        "name": "IBM_108",
                        "n": 108,
                        "k": 8,
                        "d": 10,
                        "d_exact": True,
                        "ell": 9,
                        "m": 6,
                        "A": "x^3 + y + y^2",
                        "B": "y^3 + x + x^2",
                        "weight": 6,
                        "symmetric_swap": False,
                        "certified_in_track": True,
                    },
                    {
                        "name": "IBM_144_Gross",
                        "n": 144,
                        "k": 12,
                        "d": 12,
                        "d_exact": True,
                        "ell": 12,
                        "m": 6,
                        "A": "x^3 + y + y^2",
                        "B": "y^3 + x + x^2",
                        "weight": 6,
                        "symmetric_swap": False,
                        "certified_in_track": True,
                    },
                    {
                        "name": "IBM_288",
                        "n": 288,
                        "k": 12,
                        "d": 18,
                        "d_exact": True,
                        "ell": 12,
                        "m": 12,
                        "A": "x^3 + y^2 + y^7",
                        "B": "y^3 + x + x^2",
                        "weight": 6,
                        "symmetric_swap": False,
                        "certified_in_track": False,
                        "ceiling_note": "Above our n <= 210 dual-prover exact-distance certification window.",
                    },
                    {
                        "name": "IBM_360",
                        "n": 360,
                        "k": 12,
                        "d_ub": 24,
                        "d_exact": False,
                        "ell": 30,
                        "m": 6,
                        "A": "x^9 + y + y^2",
                        "B": "y^3 + x^25 + x^26",
                        "weight": 6,
                        "symmetric_swap": False,
                        "certified_in_track": False,
                    },
                    {
                        "name": "IBM_756",
                        "n": 756,
                        "k": 16,
                        "d_ub": 34,
                        "d_exact": False,
                        "ell": 21,
                        "m": 18,
                        "A": "x^3 + y^10 + y^17",
                        "B": "y^5 + x^3 + x^19",
                        "weight": 6,
                        "symmetric_swap": False,
                        "certified_in_track": False,
                    },
                ],
            },
            {
                "id": "breuckmann_burton_2024",
                "arxiv": "2202.06647v3",
                "title": "Fold-Transversal Clifford Gates for Quantum Codes",
                "authors": ["Nikolas P. Breuckmann", "Simon Burton"],
                "venue": "Quantum 8, 1372 (2024)",
                "published_date": "2022-02-14",
                "updated_date": "2024-06-10",
                "verified_from": "arXiv e-print main.tex Theorem 6 & Theorem thm:S_type_gate",
                "key_theorems": {
                    "hadamard_theorem": "Given a ZX-duality tau for a CSS code, H_tau = H^(x n) P_tau is a logical Clifford gate.",
                    "phase_theorem": "Theorem thm:S_type_gate requires tau^2 = id, even |Fix(tau)|, (a) even |supp(x) cap Fix(tau)| for every X-check x, and (b) even number of 2-element orbits in every X-check x to obtain zero-Pauli-frame S_tau.",
                    "pauli_frame_generalization": "When a depth-1 single-qubit Pauli Z(u) frame correction is permitted, condition (a) alone is necessary and sufficient for EVERY CSS code, because commutativity H_X H_Z^T = 0 forces the sign vector c(x) into im(H_X) automatically. In particular, every fixed-point-free ZX-duality involution tau_0 * t on EVERY BB/2BGA code (even non-symmetric) yields an exact full-rank depth-1 logical CZ gate Z(u_t) U_CZ(tau_0 * t).",
                },
            },
            {
                "id": "eberhardt_steffan_2024",
                "arxiv": "2407.03973v1",
                "title": "Logical Operators and Fold-Transversal Gates of Bivariate Bicycle Codes",
                "authors": ["Jens Niklas Eberhardt", "Vincent Steffan"],
                "venue": "arXiv:2407.03973v1 (2024)",
                "published_date": "2024-07-04",
                "updated_date": "2024-07-04",
                "verified_from": "arXiv e-print tableofcodes.tex, examples.tex, bbcodes.tex, groupalgebracodesandgates.tex",
                "table1_codes": [
                    {
                        "name": "IBM_90",
                        "ell": 3,
                        "m": 15,
                        "c": "1 + y + y^5",
                        "d_poly": "y^3 + x + x^2",
                        "n": 90,
                        "k": 8,
                        "d": 10,
                        "weight": 6,
                        "pure": True,
                        "principal": True,
                        "symmetric": False,
                    },
                    {
                        "name": "IBM_144",
                        "ell": 6,
                        "m": 12,
                        "c": "x^3 + y + y^2",
                        "d_poly": "y^3 + x + x^2",
                        "n": 144,
                        "k": 12,
                        "d": 12,
                        "weight": 6,
                        "pure": False,
                        "principal": False,
                        "symmetric": False,
                    },
                    {
                        "name": "ES_108_K16",
                        "ell": 6,
                        "m": 9,
                        "c": "1 + y + y^2",
                        "d_poly": "y^3 + x^2 + x^4",
                        "n": 108,
                        "k": 16,
                        "d": 6,
                        "weight": 6,
                        "pure": True,
                        "principal": True,
                        "symmetric": False,
                        "tanner_connected": False,
                    },
                    {
                        "name": "ES_128_W8",
                        "ell": 8,
                        "m": 8,
                        "c": "x^2 + y + y^3 + y^4",
                        "d_poly": "y^2 + x + x^3 + x^4",
                        "n": 128,
                        "k": 14,
                        "d": 12,
                        "weight": 8,
                        "pure": False,
                        "principal": False,
                        "symmetric": True,
                        "tanner_connected": True,
                    },
                    {
                        "name": "ES_162_K4",
                        "ell": 9,
                        "m": 9,
                        "c": "1 + x + y",
                        "d_poly": "x^3 + y + y^2",
                        "n": 162,
                        "k": 4,
                        "d": 16,
                        "weight": 6,
                        "pure": True,
                        "principal": True,
                        "symmetric": False,
                        "tanner_connected": True,
                    },
                    {
                        "name": "ES_162_K12",
                        "ell": 9,
                        "m": 9,
                        "c": "1 + x + y^6",
                        "d_poly": "y^3 + x^2 + x^3",
                        "n": 162,
                        "k": 12,
                        "d": 8,
                        "weight": 6,
                        "pure": True,
                        "principal": True,
                        "symmetric": False,
                        "tanner_connected": False,
                    },
                    {
                        "name": "ES_162_K24",
                        "ell": 9,
                        "m": 9,
                        "c": "1 + y + y^2",
                        "d_poly": "y^3 + x^3 + x^6",
                        "n": 162,
                        "k": 24,
                        "d": 6,
                        "weight": 6,
                        "pure": True,
                        "principal": True,
                        "symmetric": False,
                        "tanner_connected": False,
                    },
                    {
                        "name": "ES_270_K8",
                        "ell": 9,
                        "m": 15,
                        "c": "x^3 + y + y^2",
                        "d_poly": "y^3 + x + x^2",
                        "n": 270,
                        "k": 8,
                        "d": 18,
                        "weight": 6,
                        "pure": True,
                        "principal": True,
                        "symmetric": False,
                    },
                    {
                        "name": "ES_98",
                        "ell": 7,
                        "m": 7,
                        "c": "x + y^3 + y^4",
                        "d_poly": "y + x^3 + x^4",
                        "n": 98,
                        "k": 6,
                        "d": 12,
                        "weight": 6,
                        "pure": True,
                        "principal": True,
                        "symmetric": True,
                        "tanner_connected": True,
                        "reported_group": "C_2 x Sp_2(F_8)",
                        "reported_order": 1008,
                        "verified_order": 1008,
                        "note": "Figure captions in v1 have a typo [[98,8,12]]; Table 1, abstract, Section 6.1, and exact GF(2) rank confirm [[98,6,12]] and exact order 1008.",
                    },
                    {
                        "name": "ES_162",
                        "ell": 9,
                        "m": 9,
                        "c": "x^3 + y + y^2",
                        "d_poly": "y^3 + x + x^2",
                        "n": 162,
                        "k": 8,
                        "d": 12,
                        "weight": 6,
                        "pure": True,
                        "principal": True,
                        "symmetric": True,
                        "tanner_connected": True,
                        "reported_group": "Sp_2(F_4) x (Sp_2(F_4) rtimes C_2)",
                        "reported_order": 7200,
                        "verified_group": "(S_3 x S_3) x Sp_2(F_4)",
                        "verified_order": 2160,
                        "exact_correction_note": (
                            "Direct BFS and exact Schreier-Sims in both H_X=[A|B] and ES Eq.(3) conventions prove "
                            "|<Swap_x, Swap_y, Swap_omega, H_{tau_0}, CZ_{tau_0 omega}>| = 2160 (NOT 7200), isomorphic "
                            "to A_5 x (S_3 x S_3) ~= Sp_2(F_4) x (S_3 x S_3), with element order distribution "
                            "{1:1, 2:255, 3:188, 5:24, 6:852, 10:360, 15:192, 30:288}. On the two 8D invariant subspaces "
                            "spanning the 16D symplectic space, ker(T_x + T_y) (diagonal x=y) has restricted image "
                            "order 120 (containing the A_5 factor of order 60 plus a commuting involution from the "
                            "order-36 factor), while ker(T_x + T_y^{-1}) (x=y^{-1}) has restricted image order 36 "
                            "(S_3 x S_3, faithful image of the centralizer of the order-60 projection kernel); thus the "
                            "abstract direct factors do not coincide with the two restricted images."
                        ),
                    },
                ],
            },
            {
                "id": "sayginel_automorphisms_2025",
                "arxiv": "2409.18175v3",
                "title": "Fault-Tolerant Logical Clifford Gates from Code Automorphisms",
                "authors": [
                    "Hasan Sayginel",
                    "Stergios Koutsioumpas",
                    "Mark Webster",
                    "Abhishek Rajput",
                    "Dan E Browne",
                ],
                "venue": "arXiv:2409.18175v3 (updated 2025-05-09)",
                "published_date": "2024-09-26",
                "updated_date": "2025-05-09",
                "verified_from": "arXiv e-print main.tex Table tab:bb_codes",
                "table_bb_codes": [
                    {"name": "IBM_72", "aut_G": 864, "aut_IBM": 72, "lambda": 864, "lambda_IBM": 72},
                    {"name": "IBM_90", "aut_G": 360, "aut_IBM": 90, "lambda": 72, "lambda_IBM": None},
                    {"name": "IBM_108", "aut_G": 216, "aut_IBM": 108, "lambda": 36, "lambda_IBM": None},
                    {"name": "IBM_144", "aut_G": 288, "aut_IBM": 144, "lambda": 144, "lambda_IBM": 72},
                    {"name": "IBM_288", "aut_G": 1728, "aut_IBM": 288, "lambda": 432, "lambda_IBM": None},
                    {"name": "IBM_360", "aut_G": 720, "aut_IBM": 360, "lambda": 144, "lambda_IBM": None},
                ],
                "note": "Our affine CSS automorphism + H_{tau_0} engine reproduces |Lambda| = 864, 72, 36, 144 exactly on all four certified IBM BB codes without any external graph-isomorphism solver.",
            },
            {
                "id": "swaroop_adapters_2025",
                "arxiv": "2410.03628v4",
                "title": "Universal adapters between quantum LDPC codes",
                "authors": ["Esha Swaroop", "Tomas Jochym-O'Connor", "Theodore J. Yoder"],
                "venue": "PRX Quantum / arXiv:2410.03628v4 (updated 2025-12-11)",
                "published_date": "2024-10-04",
                "updated_date": "2025-12-11",
                "verified_from": "arXiv e-print prxQ_arxiv_1col.tex Eq. (BB_1)",
                "bb1_code": {
                    "name": "Swaroop_BB1",
                    "n": 98,
                    "k": 6,
                    "d": 12,
                    "ell": 7,
                    "m": 7,
                    "A": "x^3 + y^3 + y^4",
                    "B": "y^6 + x^2 + x^5",
                    "exact_isomorphism_to_ES_98": "Group automorphism (i, j) -> (3i, 6j) mod 7 maps ES_98 (x + y^3 + y^4, y + x^3 + x^4) identically onto Swaroop BB_1 (x^3 + y^3 + y^4, y^6 + x^2 + x^5).",
                },
            },
            {
                "id": "quintavalle_partitioning_2023",
                "arxiv": "2204.10812v3",
                "title": "Partitioning qubits in hypergraph product codes to implement logical gates",
                "authors": ["Armanda O. Quintavalle", "Paul Webster", "Michael Vasmer"],
                "venue": "Quantum 7, 1153 (2023)",
                "published_date": "2022-04-22",
                "updated_date": "2023-10-17",
            },
            {
                "id": "davenport_gb_aut_2026",
                "arxiv": "2606.05044v1",
                "title": "Generalized Bicycle Codes as Cyclic Submodules and their Automorphism Structure",
                "authors": ["AJ Davenport", "John Blue", "Isaac Chuang"],
                "venue": "arXiv:2606.05044v1 (2026)",
                "published_date": "2026-06-03",
                "updated_date": "2026-06-03",
            },
            {
                "id": "matsuura_full_clifford_2026",
                "arxiv": "2609.37699v1",
                "title": "Constant-rate quantum codes with low-weight stabilizers and full logical Clifford actions via transversal and fold-transversal gates",
                "authors": ["Takaya Matsuura", "Yohji Chin", "Shohei Kiryu", "Kosuke Fukui"],
                "venue": "arXiv:2609.37699v1 (2026)",
                "published_date": "2026-09-29",
                "updated_date": "2026-09-29",
            },
        ],
    }


def build_code_specs() -> list[dict[str, Any]]:
    """Exact specifications of all 8 published connected baselines and 9 new frontier codes."""
    return [
        # ---- 8 Published Connected Baselines ----
        {
            "code_id": "IBM_72",
            "role": "baseline",
            "published_ref": "Bravyi et al. Nature 2024 (arXiv:2308.07915v2 Table 3); Sayginel et al. (arXiv:2409.18175v3 Table 6)",
            "ell": 6,
            "m": 6,
            "A": [[3, 0], [0, 1], [0, 2]],
            "B": [[0, 3], [1, 0], [2, 0]],
            "symmetry_kind": "swap",
            "expected_d": 6,
            "maxw": 6,
            "sym0_check": True,
        },
        {
            "code_id": "IBM_90",
            "role": "baseline",
            "published_ref": "Bravyi et al. Nature 2024 (arXiv:2308.07915v2 Table 3); Sayginel et al. (arXiv:2409.18175v3 Table 6)",
            "ell": 15,
            "m": 3,
            "A": [[9, 0], [0, 1], [0, 2]],
            "B": [[0, 0], [2, 0], [7, 0]],
            "symmetry_kind": "none",
            "expected_d": 10,
            "maxw": 10,
            "sym0_check": False,
        },
        {
            "code_id": "ES_98",
            "role": "baseline",
            "published_ref": "Eberhardt & Steffan (arXiv:2407.03973v1 Table 1 & Sec. 6.1); isomorphic to Swaroop et al. BB_1 (arXiv:2410.03628v4)",
            "ell": 7,
            "m": 7,
            "A": [[1, 0], [0, 3], [0, 4]],
            "B": [[0, 1], [3, 0], [4, 0]],
            "symmetry_kind": "swap",
            "expected_d": 12,
            "maxw": 12,
            "sym0_check": False,
        },
        {
            "code_id": "IBM_108",
            "role": "baseline",
            "published_ref": "Bravyi et al. Nature 2024 (arXiv:2308.07915v2 Table 3); Sayginel et al. (arXiv:2409.18175v3 Table 6)",
            "ell": 9,
            "m": 6,
            "A": [[3, 0], [0, 1], [0, 2]],
            "B": [[0, 3], [1, 0], [2, 0]],
            "symmetry_kind": "none",
            "expected_d": 10,
            "maxw": 10,
            "sym0_check": False,
        },
        {
            "code_id": "ES_128_W8",
            "role": "baseline",
            "published_ref": "Eberhardt & Steffan (arXiv:2407.03973v1 Table 1, weight-8 symmetric)",
            "ell": 8,
            "m": 8,
            "A": [[2, 0], [0, 1], [0, 3], [0, 4]],
            "B": [[0, 2], [1, 0], [3, 0], [4, 0]],
            "symmetry_kind": "swap",
            "expected_d": 12,
            "maxw": 12,
            "sym0_check": False,
        },
        {
            "code_id": "IBM_144",
            "role": "baseline",
            "published_ref": "Bravyi et al. Nature 2024 Gross code (arXiv:2308.07915v2 Table 3); Sayginel et al. (arXiv:2409.18175v3 Table 6)",
            "ell": 12,
            "m": 6,
            "A": [[3, 0], [0, 1], [0, 2]],
            "B": [[0, 3], [1, 0], [2, 0]],
            "symmetry_kind": "none",
            "expected_d": 12,
            "maxw": 12,
            "sym0_check": False,
        },
        {
            "code_id": "ES_162",
            "role": "baseline",
            "published_ref": "Eberhardt & Steffan (arXiv:2407.03973v1 Table 1 & Sec. 6.2; exact |G_ES|=2160 correcting reported 7200)",
            "ell": 9,
            "m": 9,
            "A": [[3, 0], [0, 1], [0, 2]],
            "B": [[0, 3], [1, 0], [2, 0]],
            "symmetry_kind": "swap",
            "expected_d": 12,
            "maxw": 12,
            "sym0_check": False,
        },
        {
            "code_id": "ES_162_K4",
            "role": "baseline",
            "published_ref": "Eberhardt & Steffan (arXiv:2407.03973v1 Table 1, weight-6 non-symmetric d=16)",
            "ell": 9,
            "m": 9,
            "A": [[0, 0], [1, 0], [0, 1]],
            "B": [[3, 0], [0, 1], [0, 2]],
            "symmetry_kind": "none",
            "expected_d": 16,
            "maxw": 16,
            "sym0_check": False,
        },
        # ---- 9 New Mutually Non-Dominated Genuine-S+CZ Frontier Codes ----
        # 4 Weight-6 Rectangular Reflection-Symmetric (B(x,y) = A(x^{-1}, y))
        {
            "code_id": "NEW_W6_90_K8_D8",
            "role": "new_frontier",
            "published_ref": "New rectangular reflection-symmetric (refl_x) weight-6 BB code; beats IBM_72 in d and unlocks 1.087e12 genuine-S+CZ Clifford group at n=90",
            "ell": 15,
            "m": 3,
            "A": [[0, 0], [1, 1], [5, 2]],
            "B": [[0, 0], [14, 1], [10, 2]],
            "symmetry_kind": "refl_x",
            "expected_d": 8,
            "maxw": 8,
            "sym0_check": False,
        },
        {
            "code_id": "NEW_W6_126_K8_D10",
            "role": "new_frontier",
            "published_ref": "New rectangular reflection-symmetric (refl_x) weight-6 BB code; genuine-S+CZ d=10, k=8 at n=126 < ES_162",
            "ell": 21,
            "m": 3,
            "A": [[0, 0], [2, 1], [10, 2]],
            "B": [[0, 0], [19, 1], [11, 2]],
            "symmetry_kind": "refl_x",
            "expected_d": 10,
            "maxw": 10,
            "sym0_check": False,
        },
        {
            "code_id": "NEW_W6_210_K10_D16",
            "role": "new_frontier",
            "published_ref": "New rectangular reflection-symmetric (refl_x) weight-6 BB crown code; d=16, kd^2/n=12.190 > IBM Gross (12.000), genuine-S+CZ |G|=185,794,560",
            "ell": 15,
            "m": 7,
            "A": [[0, 0], [10, 2], [14, 3]],
            "B": [[0, 0], [5, 2], [1, 3]],
            "symmetry_kind": "refl_x",
            "expected_d": 16,
            "maxw": 16,
            "sym0_check": False,
        },
        {
            "code_id": "NEW_W6_210_K6_D18",
            "role": "new_frontier",
            "published_ref": "New rectangular reflection-symmetric (refl_x) weight-6 BB code reaching exact d=18 with genuine-S+CZ at n=210 (27% smaller than IBM [[288,12,18]])",
            "ell": 15,
            "m": 7,
            "A": [[0, 0], [3, 5], [14, 1]],
            "B": [[0, 0], [12, 5], [1, 1]],
            "symmetry_kind": "refl_x",
            "expected_d": 18,
            "maxw": 18,
            "sym0_check": False,
        },
        # 5 Weight-8 Square Symmetric (B(x,y) = A(y,x))
        {
            "code_id": "NEW_W8_72_K14_D8",
            "role": "new_frontier",
            "published_ref": "New square-symmetric weight-8 BB code; strictly beats IBM_72 in k (14>12), d (8>6), and kd^2/n (12.444>6.000) with genuine-S+CZ |G|=67,947,724,800",
            "ell": 6,
            "m": 6,
            "A": [[0, 0], [0, 5], [1, 1], [5, 1]],
            "B": [[0, 0], [5, 0], [1, 1], [1, 5]],
            "symmetry_kind": "swap",
            "expected_d": 8,
            "maxw": 8,
            "sym0_check": True,
        },
        {
            "code_id": "NEW_W8_98_K8_D12",
            "role": "new_frontier",
            "published_ref": "New square-symmetric weight-8 BB code; beats ES_98 in k (8>6), kd^2/n (11.755>8.816), and |G| (12.39M vs 258k) at equal n=98, d=12",
            "ell": 7,
            "m": 7,
            "A": [[0, 0], [4, 5], [1, 3], [1, 2]],
            "B": [[0, 0], [5, 4], [3, 1], [2, 1]],
            "symmetry_kind": "swap",
            "expected_d": 12,
            "maxw": 12,
            "sym0_check": False,
        },
        {
            "code_id": "NEW_W8_128_K10_D14",
            "role": "new_frontier",
            "published_ref": "New square-symmetric weight-8 BB code; beats ES_128_W8 in exact d (14>12) at equal n=128 with genuine-S+CZ |G|=50,331,648",
            "ell": 8,
            "m": 8,
            "A": [[0, 0], [0, 3], [2, 4], [7, 2]],
            "B": [[0, 0], [3, 0], [4, 2], [2, 7]],
            "symmetry_kind": "swap",
            "expected_d": 14,
            "maxw": 14,
            "sym0_check": False,
        },
        {
            "code_id": "NEW_W8_162_K10_D16",
            "role": "new_frontier",
            "published_ref": "New square-symmetric weight-8 BB crown code; d=16, kd^2/n=15.802 > ES_128_W8 (15.750) with genuine-S+CZ |G|=66,355,200",
            "ell": 9,
            "m": 9,
            "A": [[0, 0], [6, 7], [1, 2], [2, 5]],
            "B": [[0, 0], [7, 6], [2, 1], [5, 2]],
            "symmetry_kind": "swap",
            "expected_d": 16,
            "maxw": 16,
            "sym0_check": False,
        },
        {
            "code_id": "NEW_W8_200_K12_D16",
            "role": "new_frontier",
            "published_ref": "New square-symmetric weight-8 BB code; k=12, d=16, kd^2/n=15.360 with genuine-S+CZ |G|=802,160,640",
            "ell": 10,
            "m": 10,
            "A": [[0, 0], [5, 7], [9, 6], [7, 0]],
            "B": [[0, 0], [7, 5], [6, 9], [0, 7]],
            "symmetry_kind": "swap",
            "expected_d": 16,
            "maxw": 16,
            "sym0_check": False,
        },
    ]


def cmd_build() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    INPUTS_DIR.mkdir(parents=True, exist_ok=True)
    lib.write_strict_json_atomic(PRIOR_ART_PATH, build_prior_art_pin())
    for spec in build_code_specs():
        code = lib.build_bb_code(spec["ell"], spec["m"], spec["A"], spec["B"])
        inp_text = lib.format_engine1_input(code)
        lib.write_text_atomic(INPUTS_DIR / f"{spec['code_id']}.txt", inp_text)
    print(f"Built {PRIOR_ART_PATH.relative_to(ROOT)} and {len(build_code_specs())} canonical Engine 1 inputs.")


def _run_engine1(
    engine1_bin: str,
    input_path: Path,
    maxw: int,
    threads: int,
    sym_mode: int,
    c_sha: str,
) -> dict[str, Any]:
    cmd = [
        "nice",
        "-n",
        "15",
        engine1_bin,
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
    out = subprocess.run(cmd, capture_output=True, text=True, check=True)
    doc = lib.loads_strict_json(out.stdout.strip())
    if not isinstance(doc, dict):
        raise ValueError("Engine 1 output is not a JSON object")
    doc["c_source_sha256"] = c_sha
    return doc


def _compile_engine1_from_source(c_source: Path, out_bin: Path) -> None:
    """Compile Engine 1 directly from staged verified C11 source with strict warnings & runtime UB checks."""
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
    """Compile staged SHA-256-verified exactB.c directly from source with runtime UB checks."""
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


def _run_exactb_single(
    exactb_bin: str,
    hx_path: Path,
    hz_path: Path,
    gens_path: Path,
    code: dict[str, Any],
    code_id: str,
    side: str,
    w: int,
    expected: str,
    parity: bool,
) -> dict[str, Any]:
    """Run compiled pinned exactB single-threaded (--threads 1) and validate live WORD supports."""
    cmd = [
        "nice",
        "-n",
        "15",
        exactb_bin,
        str(hx_path),
        str(hz_path),
        "--side",
        side,
        "--W",
        str(w),
        "--threads",
        "1",
        "--group",
        str(gens_path),
    ]
    env = dict(os.environ, OMP_NUM_THREADS="1")
    out = subprocess.run(cmd, capture_output=True, text=True, env=env, check=False)
    if out.returncode != 0:
        raise RuntimeError(f"exactB failed on {code_id} ({side}, W={w}): rc={out.returncode} stderr={out.stderr!r}")
    if out.stderr.strip():
        raise RuntimeError(f"exactB emitted unexpected stderr on {code_id} ({side}, W={w}): {out.stderr!r}")
    out_lines = out.stdout.splitlines()
    for ln in out_lines:
        upper = ln.upper()
        if "INCOMPLETE" in upper or "NODE-LIMIT" in upper or "WARNING" in upper or "ERROR" in upper:
            raise RuntimeError(f"exactB reported diagnostic on {code_id} ({side}, W={w}): {ln!r}")
    res_line = next((ln for ln in out_lines if ln.startswith("RESULT ")), "")
    concl = next((ln for ln in out_lines if ln.startswith("CONCLUSION:")), "")
    word_lines = [ln for ln in out_lines if ln.startswith("WORD ")]
    m = re.search(r"found=(\w+)", res_line)
    found = m.group(1) if m else "?"
    cleaned_res = re.sub(r" (wall|cpu|setup)=[0-9.]+", "", res_line)
    if expected == "yes":
        if len(word_lines) != 1:
            raise RuntimeError(f"exactB positive run on {code_id} ({side}, W={w}) missing single WORD line")
        word: list[int] | None = lib.parse_exactb_word_line(word_lines[0], w, f"{code_id}:exactB:{side}")
    else:
        if word_lines:
            raise RuntimeError(f"exactB negative run on {code_id} ({side}, W={w}) emitted unexpected WORD line")
        word = None
    rec: dict[str, Any] = {
        "code_id": code_id,
        "side": side,
        "mode": "translations",
        "W": w,
        "expected": expected,
        "found": found,
        "word": word,
        "conclusion": concl,
        "result": cleaned_res,
        "agrees": found == expected,
    }
    lib.validate_exactb_run(
        rec, code=code, code_id=code_id, side=side, expected_w=w, expected=expected, parity=parity
    )
    return rec


def _dominates_wnkd(a: dict[str, Any], b: dict[str, Any]) -> bool:
    """Return True iff code a strictly dominates code b on (w, n, k, d)."""
    return (
        a["w_x"] <= b["w_x"]
        and a["n"] <= b["n"]
        and a["k"] >= b["k"]
        and a["exact_d"] >= b["exact_d"]
        and (
            a["w_x"] < b["w_x"]
            or a["n"] < b["n"]
            or a["k"] > b["k"]
            or a["exact_d"] > b["exact_d"]
        )
    )


def _compute_summary(entries: list[dict[str, Any]]) -> dict[str, Any]:
    baselines = [e for e in entries if e["role"] == "baseline"]
    new_codes = [e for e in entries if e["role"] == "new_frontier"]
    new_w6 = [e for e in new_codes if e["w_x"] == 6]
    new_w8 = [e for e in new_codes if e["w_x"] == 8]

    mutually_nondominated = True
    for i, a in enumerate(new_codes):
        for j, b in enumerate(new_codes):
            if i != j and _dominates_wnkd(a, b):
                mutually_nondominated = False

    genuine_s_baselines = [e for e in baselines if e["clifford"]["has_genuine_non_alternating_s"]]
    nondominated_vs_genuine_s_baselines = True
    for nc in new_codes:
        for base in genuine_s_baselines:
            if _dominates_wnkd(base, nc):
                nondominated_vs_genuine_s_baselines = False

    best_w6 = max(new_w6, key=lambda e: (e["k"] * e["exact_d"] * e["exact_d"] * 1000 // e["n"], e["exact_d"]))
    best_w8 = max(new_w8, key=lambda e: (e["k"] * e["exact_d"] * e["exact_d"] * 1000 // e["n"], e["exact_d"]))
    max_order_entry = max(entries, key=lambda e: e["clifford"]["order_affine_full"])

    return {
        "total_codes": len(entries),
        "baseline_count": len(baselines),
        "new_frontier_count": len(new_codes),
        "new_w6_count": len(new_w6),
        "new_w8_count": len(new_w8),
        "all_connected": all(e["connected"] for e in entries),
        "all_new_have_genuine_s": all(e["clifford"]["has_genuine_non_alternating_s"] for e in new_codes),
        "all_codes_have_full_rank_cz": all(
            e["clifford"]["max_diagonal_rank"] == e["k"] for e in entries
        ),
        "all_codes_non_css_clifford": all(
            e["clifford"]["generates_non_css_clifford"] for e in entries
        ),
        "new_frontier_mutually_nondominated_wnkd": mutually_nondominated,
        "new_frontier_nondominated_vs_published_genuine_s_baselines": nondominated_vs_genuine_s_baselines,
        "exactb_total_runs": 4 * len(entries),
        "best_new_w6_code_id": best_w6["code_id"],
        "best_new_w6_kd2_over_n": best_w6["kd2_over_n_str"],
        "best_new_w8_code_id": best_w8["code_id"],
        "best_new_w8_kd2_over_n": best_w8["kd2_over_n_str"],
        "max_exact_clifford_order_code_id": max_order_entry["code_id"],
        "max_exact_clifford_order": max_order_entry["clifford"]["order_affine_full"],
        "es_162_reported_order": 7200,
        "es_162_verified_order": next(
            e["clifford"]["order_es_symmetric"] for e in baselines if e["code_id"] == "ES_162"
        ),
        "ibm_144_gross_trans_h_order": next(
            e["clifford"]["order_trans_h"] for e in baselines if e["code_id"] == "IBM_144"
        ),
        "ibm_144_gross_full_fold_order": next(
            e["clifford"]["order_affine_full"] for e in baselines if e["code_id"] == "IBM_144"
        ),
    }


def cmd_certify(exactb_src: Path, engine1_threads: int) -> None:
    if not lib.is_strict_int(engine1_threads) or not 1 <= engine1_threads <= 16:
        raise ValueError(f"invalid engine1_threads: {engine1_threads!r}")

    lib.reject_symlink_path(exactb_src)
    lib.reject_symlink_path(C_ENGINE1_SOURCE)
    xb_bytes = exactb_src.read_bytes()
    exactb_sha = lib.sha256_bytes(xb_bytes)
    if exactb_sha != lib.EXACTB_EXPECTED_SHA256:
        raise ValueError(f"exactB.c SHA-256 mismatch: {exactb_sha} != {lib.EXACTB_EXPECTED_SHA256}")

    c_bytes = C_ENGINE1_SOURCE.read_bytes()
    c_sha = lib.sha256_bytes(c_bytes)

    cmd_build()

    lib_sha = lib.sha256_bytes(LIB_SOURCE.read_bytes())
    cert_sha = lib.sha256_bytes(CERTIFY_SOURCE.read_bytes())
    prior_sha = lib.sha256_bytes(PRIOR_ART_PATH.read_bytes())

    specs = build_code_specs()
    entries: list[dict[str, Any]] = []
    exactb_runs: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="bbfc_cert_") as tmp_dir:
        tdir = Path(tmp_dir)
        staged_c = tdir / "certify_bb_fold_clifford_exact.c"
        staged_xb = tdir / "exactB.c"
        staged_c.write_bytes(c_bytes)
        staged_xb.write_bytes(xb_bytes)
        engine1_bin = tdir / "certify_bb_fold_clifford_exact"
        exactb_bin = tdir / "exactB_verified"
        _compile_engine1_from_source(staged_c, engine1_bin)
        _compile_exactb_from_source(staged_xb, exactb_bin)

        for spec in specs:
            cid = str(spec["code_id"])
            code = lib.build_bb_code(spec["ell"], spec["m"], spec["A"], spec["B"])
            inp_path = INPUTS_DIR / f"{cid}.txt"
            inp_sha = lib.sha256_bytes(inp_path.read_bytes())
            maxw = int(spec["maxw"])

            # Engine 1: sym_mode=1 (plus sym_mode=0 cross-check when flagged)
            raw_runs: list[dict[str, Any]] = []
            r_main = _run_engine1(str(engine1_bin), inp_path, maxw, engine1_threads, 1, c_sha)
            v_main = lib.validate_engine1_run(
                r_main, code=code, input_sha256=inp_sha, c_sha256=c_sha, label=cid, expected_maxw=maxw
            )
            raw_runs.append(v_main["run"])
            if spec.get("sym0_check"):
                r_s0 = _run_engine1(str(engine1_bin), inp_path, maxw, 1, 0, c_sha)
                v_s0 = lib.validate_engine1_run(
                    r_s0, code=code, input_sha256=inp_sha, c_sha256=c_sha, label=f"{cid}:sym0", expected_maxw=maxw
                )
                if (v_s0["exact_d_Z"], v_s0["exact_d_X"]) != (
                    v_main["exact_d_Z"],
                    v_main["exact_d_X"],
                ):
                    raise ValueError(f"{cid}: sym_mode=0 and sym_mode=1 disagree")
                raw_runs.append(v_s0["run"])

            dz = v_main["exact_d_Z"]
            dx = v_main["exact_d_X"]
            if dz != dx:
                raise ValueError(f"{cid}: BB code exact distances disagree across sides: d_Z={dz} != d_X={dx}")
            d = dz
            if d != int(spec["expected_d"]):
                raise ValueError(f"{cid}: certified d={d} != expected {spec['expected_d']}")

            n = code["n"]
            k = code["k"]

            # Engine 2: pinned unmodified single-threaded exactB.c across BOTH Z and X at W=d-1 (none) and W=d (yes)
            hx_p = tdir / "c.hx"
            hz_p = tdir / "c.hz"
            gens_p = tdir / "c.gens"
            hx_p.write_text(
                f"{n} {len(code['hx'])}\n" + "".join(" ".join(map(str, r)) + "\n" for r in code["hx"]),
                encoding="ascii",
            )
            hz_p.write_text(
                f"{n} {len(code['hz'])}\n" + "".join(" ".join(map(str, r)) + "\n" for r in code["hz"]),
                encoding="ascii",
            )
            gens_p.write_text(
                "".join(" ".join(map(str, g)) + "\n" for g in code["gens"]),
                encoding="ascii",
            )
            parity_z = lib.all_ones_in_rowspace(code["hx_masks"], n)
            parity_x = lib.all_ones_in_rowspace(code["hz_masks"], n)
            for side, d_side, parity in (("Z", dz, parity_z), ("X", dx, parity_x)):
                for w_chk, exp_tok in ((d_side - 1, "none"), (d_side, "yes")):
                    xb_rec = _run_exactb_single(
                        str(exactb_bin), hx_p, hz_p, gens_p, code, cid, side, w_chk, exp_tok, parity
                    )
                    exactb_runs.append(xb_rec)

            # Exact GF(2) symplectic + Z4-phase fold-transversal Clifford classification
            clifford = lib.analyze_bb_fold_clifford(code, symmetry_kind=spec["symmetry_kind"])

            entry: dict[str, Any] = {
                "code_id": cid,
                "role": spec["role"],
                "published_ref": spec["published_ref"],
                "ell": code["ell"],
                "m": code["m"],
                "A": code["A"],
                "B": code["B"],
                "A_str": code["A_str"],
                "B_str": code["B_str"],
                "n": n,
                "k": k,
                "rank_x": code["rank_x"],
                "rank_z": code["rank_z"],
                "w_x": code["w_x"],
                "w_z": code["w_z"],
                "deg_max": code["deg_max"],
                "connected": code["connected"],
                "exact_d_Z": dz,
                "exact_d_X": dx,
                "exact_d": d,
                "kd2_over_n_str": lib.fmt_fraction_dec(k * d * d, n, 3),
                "rate_str": lib.fmt_fraction_dec(k, n, 4),
                "input_relpath": str(inp_path.relative_to(ROOT)),
                "input_sha256": inp_sha,
                "engine1_runs": raw_runs,
                "clifford": clifford,
            }
            entries.append(entry)
            print(
                f"CERTIFIED {cid:19s} w={code['w_x']} [[{n:3d},{k:2d},{d:2d}]] "
                f"kd2/n={entry['kd2_over_n_str']} diag={clifford['max_diag_weight']:2d} "
                f"|G_aff|={clifford['order_affine_full']} exactB=4/4",
                flush=True,
            )

    summary = _compute_summary(entries)
    frontier_doc: dict[str, Any] = {
        "schema": FRONTIER_SCHEMA,
        "track": "qc-bb-fold-transversal-clifford-frontier",
        "sources": {
            "engine1_c_relpath": str(C_ENGINE1_SOURCE.relative_to(ROOT)),
            "engine1_c_sha256": c_sha,
            "lib_py_relpath": str(LIB_SOURCE.relative_to(ROOT)),
            "lib_py_sha256": lib_sha,
            "certify_py_relpath": str(CERTIFY_SOURCE.relative_to(ROOT)),
            "certify_py_sha256": cert_sha,
            "prior_art_relpath": str(PRIOR_ART_PATH.relative_to(ROOT)),
            "prior_art_sha256": prior_sha,
        },
        "summary": summary,
        "codes": entries,
    }
    lib.write_strict_json_atomic(OUT_FRONTIER, frontier_doc)
    frontier_sha = lib.sha256_bytes(OUT_FRONTIER.read_bytes())

    exactb_doc: dict[str, Any] = {
        "schema": EXACTB_SCHEMA,
        "program": {
            "repository": lib.EXACTB_REPO,
            "commit": lib.EXACTB_COMMIT,
            "file": lib.EXACTB_FILE,
            "sha256": lib.EXACTB_EXPECTED_SHA256,
            "license": lib.EXACTB_LICENSE,
        },
        "frontier_relpath": str(OUT_FRONTIER.relative_to(ROOT)),
        "frontier_sha256": frontier_sha,
        "run_count": len(exactb_runs),
        "all_agree": all(r["agrees"] is True for r in exactb_runs),
        "runs": exactb_runs,
    }
    lib.write_strict_json_atomic(OUT_EXACTB, exactb_doc)
    print(
        f"Wrote {OUT_FRONTIER.relative_to(ROOT)} and {OUT_EXACTB.relative_to(ROOT)} "
        f"({len(exactb_runs)} exactB runs, all_agree={exactb_doc['all_agree']})."
    )


def verify_all(base_dir: Path | None = None) -> dict[str, Any]:
    """Complete fail-closed exact verification of all committed JSONs, inputs, witnesses, Clifford groups, and exactB runs."""
    root = base_dir if base_dir is not None else ROOT
    ddir = root / "data" / "bb_fold_clifford"
    prior_path = ddir / "prior_art_pin.json"
    frontier_path = ddir / "bb_fold_clifford_certified_frontier.json"
    xb_path = ddir / "crosscheck_exactB.json"

    prior = lib.load_strict_json(prior_path)
    frontier = lib.load_strict_json(frontier_path)
    xb = lib.load_strict_json(xb_path)

    # 1. Exact prior_art_pin check (type-strict recursive equality!)
    expected_prior = build_prior_art_pin()
    if not lib.strict_json_equal(prior, expected_prior):
        raise ValueError("prior_art_pin.json does not match build_prior_art_pin() exactly")

    # 2. Exact top-level schema & key set checks
    if not isinstance(frontier, dict) or set(frontier.keys()) != {
        "schema",
        "track",
        "sources",
        "summary",
        "codes",
    }:
        raise ValueError("bb_fold_clifford_certified_frontier.json top-level keys mismatch")
    if frontier["schema"] != FRONTIER_SCHEMA:
        raise ValueError(f"unexpected frontier schema: {frontier['schema']!r}")
    if frontier["track"] != "qc-bb-fold-transversal-clifford-frontier":
        raise ValueError(f"unexpected frontier track: {frontier['track']!r}")

    if not isinstance(xb, dict) or set(xb.keys()) != {
        "schema",
        "program",
        "frontier_relpath",
        "frontier_sha256",
        "run_count",
        "all_agree",
        "runs",
    }:
        raise ValueError("crosscheck_exactB.json top-level keys mismatch")
    if xb["schema"] != EXACTB_SCHEMA:
        raise ValueError(f"unexpected exactB schema: {xb['schema']!r}")

    # 3. Verify ALL sources relpaths & SHA-256 digests
    srcs = frontier["sources"]
    exp_src_keys = {
        "engine1_c_relpath",
        "engine1_c_sha256",
        "lib_py_relpath",
        "lib_py_sha256",
        "certify_py_relpath",
        "certify_py_sha256",
        "prior_art_relpath",
        "prior_art_sha256",
    }
    if not isinstance(srcs, dict) or set(srcs.keys()) != exp_src_keys:
        raise ValueError("frontier.sources keys mismatch")

    c_src_path = root / "scripts" / "certify_bb_fold_clifford_exact.c"
    lib_src_path = root / "scripts" / "bb_fold_clifford_lib.py"
    cert_src_path = root / "scripts" / "bb_fold_clifford_certify.py"
    for rp_k, sha_k, exp_rp, fpath in (
        ("engine1_c_relpath", "engine1_c_sha256", "scripts/certify_bb_fold_clifford_exact.c", c_src_path),
        ("lib_py_relpath", "lib_py_sha256", "scripts/bb_fold_clifford_lib.py", lib_src_path),
        ("certify_py_relpath", "certify_py_sha256", "scripts/bb_fold_clifford_certify.py", cert_src_path),
        ("prior_art_relpath", "prior_art_sha256", "data/bb_fold_clifford/prior_art_pin.json", prior_path),
    ):
        lib.reject_symlink_path(fpath)
        if srcs[rp_k] != exp_rp:
            raise ValueError(f"frontier.sources.{rp_k} mismatch: {srcs[rp_k]!r} != {exp_rp!r}")
        actual_sha = lib.sha256_bytes(fpath.read_bytes())
        if srcs[sha_k] != actual_sha:
            raise ValueError(f"frontier.sources.{sha_k} SHA-256 mismatch")

    c_sha = srcs["engine1_c_sha256"]

    # 4. Verify ALL exactB provenance fields & frontier SHA binding
    prog = xb["program"]
    exp_prog = {
        "repository": lib.EXACTB_REPO,
        "commit": lib.EXACTB_COMMIT,
        "file": lib.EXACTB_FILE,
        "sha256": lib.EXACTB_EXPECTED_SHA256,
        "license": lib.EXACTB_LICENSE,
    }
    if not lib.strict_json_equal(prog, exp_prog):
        raise ValueError("exactB.program provenance mismatch")
    if xb["frontier_relpath"] != "data/bb_fold_clifford/bb_fold_clifford_certified_frontier.json":
        raise ValueError("crosscheck_exactB frontier_relpath mismatch")
    actual_frontier_sha = lib.sha256_bytes(frontier_path.read_bytes())
    if xb["frontier_sha256"] != actual_frontier_sha:
        raise ValueError("crosscheck_exactB frontier_sha256 mismatch")
    if xb["all_agree"] is not True:
        raise ValueError("crosscheck_exactB all_agree is not True")
    runs_list = xb["runs"]
    if not isinstance(runs_list, list) or not lib.is_strict_int(xb["run_count"]) or xb["run_count"] != len(runs_list):
        raise ValueError("crosscheck_exactB run_count mismatch")

    xb_by_key: dict[tuple[str, str, int], dict[str, Any]] = {}
    for run in runs_list:
        if not isinstance(run, dict):
            raise ValueError("malformed exactB run entry")
        cid_r = run.get("code_id")
        side_r = run.get("side")
        w_r = run.get("W")
        if not isinstance(cid_r, str) or side_r not in ("Z", "X") or not lib.is_strict_int(w_r):
            raise ValueError(f"malformed exactB run key fields: {run!r}")
        key = (cid_r, side_r, w_r)
        if key in xb_by_key:
            raise ValueError(f"duplicate exactB run key: {key!r}")
        xb_by_key[key] = run

    # 5. Verify EVERY code entry against canonical specs, raw GF(2), Engine 1, exactB, and exact Clifford engine
    specs = build_code_specs()
    entries = frontier["codes"]
    if not isinstance(entries, list) or len(entries) != len(specs):
        raise ValueError(f"codes list length mismatch: {len(entries) if isinstance(entries, list) else -1} != {len(specs)}")

    exp_entry_keys = {
        "code_id",
        "role",
        "published_ref",
        "ell",
        "m",
        "A",
        "B",
        "A_str",
        "B_str",
        "n",
        "k",
        "rank_x",
        "rank_z",
        "w_x",
        "w_z",
        "deg_max",
        "connected",
        "exact_d_Z",
        "exact_d_X",
        "exact_d",
        "kd2_over_n_str",
        "rate_str",
        "input_relpath",
        "input_sha256",
        "engine1_runs",
        "clifford",
    }

    for spec, entry in zip(specs, entries):
        if not isinstance(entry, dict) or set(entry.keys()) != exp_entry_keys:
            raise ValueError(f"{spec['code_id']}: entry keys mismatch")
        cid = spec["code_id"]
        if entry["code_id"] != cid or entry["role"] != spec["role"] or entry["published_ref"] != spec["published_ref"]:
            raise ValueError(f"{cid}: metadata mismatch against canonical spec")

        code = lib.build_bb_code(spec["ell"], spec["m"], spec["A"], spec["B"])
        for fk, fv in (
            ("ell", code["ell"]),
            ("m", code["m"]),
            ("A", code["A"]),
            ("B", code["B"]),
            ("A_str", code["A_str"]),
            ("B_str", code["B_str"]),
            ("n", code["n"]),
            ("k", code["k"]),
            ("rank_x", code["rank_x"]),
            ("rank_z", code["rank_z"]),
            ("w_x", code["w_x"]),
            ("w_z", code["w_z"]),
            ("deg_max", code["deg_max"]),
            ("connected", code["connected"]),
        ):
            if not lib.strict_json_equal(entry[fk], fv):
                raise ValueError(f"{cid}: code field {fk} mismatch")

        # Verify canonical input file bytes & SHA-256
        exp_inp_rel = f"data/bb_fold_clifford/inputs/{cid}.txt"
        if entry["input_relpath"] != exp_inp_rel:
            raise ValueError(f"{cid}: input_relpath mismatch")
        inp_path = root / exp_inp_rel
        lib.reject_symlink_path(inp_path)
        inp_raw = inp_path.read_bytes()
        if inp_raw != lib.format_engine1_input(code).encode("ascii"):
            raise ValueError(f"{cid}: canonical input file raw bytes mismatch")
        inp_sha = lib.sha256_bytes(inp_raw)
        if entry["input_sha256"] != inp_sha:
            raise ValueError(f"{cid}: input_sha256 mismatch")

        # Validate Engine 1 runs
        e1_runs = entry["engine1_runs"]
        if not isinstance(e1_runs, list) or len(e1_runs) == 0:
            raise ValueError(f"{cid}: engine1_runs empty")
        if spec.get("sym0_check") and len(e1_runs) < 2:
            raise ValueError(f"{cid}: missing sym_mode=0 cross-check run")
        seen_sym_modes: set[int] = set()
        dz_ref: int | None = None
        dx_ref: int | None = None
        for r_idx, r_obj in enumerate(e1_runs):
            vr = lib.validate_engine1_run(
                r_obj,
                code=code,
                input_sha256=inp_sha,
                c_sha256=c_sha,
                label=f"{cid}[{r_idx}]",
                expected_maxw=spec["maxw"],
            )
            sm = vr["run"]["sym_mode"]
            seen_sym_modes.add(sm)
            if dz_ref is None:
                dz_ref, dx_ref = vr["exact_d_Z"], vr["exact_d_X"]
            elif (vr["exact_d_Z"], vr["exact_d_X"]) != (dz_ref, dx_ref):
                raise ValueError(f"{cid}: Engine 1 runs disagree across sym modes")
        if 1 not in seen_sym_modes:
            raise ValueError(f"{cid}: missing sym_mode=1 Engine 1 run")
        if spec.get("sym0_check") and 0 not in seen_sym_modes:
            raise ValueError(f"{cid}: missing sym_mode=0 Engine 1 run")

        if dz_ref is None or dx_ref is None or dz_ref != dx_ref:
            raise ValueError(f"{cid}: d_Z != d_X")
        d = dz_ref
        for dk, dv in (("exact_d_Z", dz_ref), ("exact_d_X", dx_ref), ("exact_d", d)):
            if not lib.is_strict_int(entry[dk]) or entry[dk] != dv:
                raise ValueError(f"{cid}: {dk} mismatch")
        if d != spec["expected_d"]:
            raise ValueError(f"{cid}: certified d={d} != spec expected_d={spec['expected_d']}")
        if entry["kd2_over_n_str"] != lib.fmt_fraction_dec(code["k"] * d * d, code["n"], 3):
            raise ValueError(f"{cid}: kd2_over_n_str mismatch")
        if entry["rate_str"] != lib.fmt_fraction_dec(code["k"], code["n"], 4):
            raise ValueError(f"{cid}: rate_str mismatch")

        # Validate Engine 2 (pinned exactB.c) across BOTH Z and X at W=d-1 (none) and W=d (yes)
        parity_z = lib.all_ones_in_rowspace(code["hx_masks"], code["n"])
        parity_x = lib.all_ones_in_rowspace(code["hz_masks"], code["n"])
        for side, d_side, parity in (("Z", dz_ref, parity_z), ("X", dx_ref, parity_x)):
            for w_chk, exp_tok in ((d_side - 1, "none"), (d_side, "yes")):
                key = (cid, side, w_chk)
                if key not in xb_by_key:
                    raise ValueError(f"{cid}: missing exactB run for {key!r}")
                lib.validate_exactb_run(
                    xb_by_key[key],
                    code=code,
                    code_id=cid,
                    side=side,
                    expected_w=w_chk,
                    expected=exp_tok,
                    parity=parity,
                )

        # Recompute and strictly verify the ENTIRE exact Clifford classification from scratch!
        recomputed_cliff = lib.analyze_bb_fold_clifford(code, symmetry_kind=spec["symmetry_kind"])
        if not lib.strict_json_equal(entry["clifford"], recomputed_cliff):
            raise ValueError(f"{cid}: clifford classification does not match fresh exact recomputation")

    # Verify no stray files exist in canonical inputs directory
    actual_input_names = sorted(p.name for p in (ddir / "inputs").iterdir() if p.is_file())
    expected_input_names = sorted(f"{sp['code_id']}.txt" for sp in specs)
    if actual_input_names != expected_input_names:
        raise ValueError(f"canonical inputs directory mismatch: {actual_input_names!r} != {expected_input_names!r}")

    if len(xb_by_key) != 4 * len(entries):
        raise ValueError(f"exactB run count mismatch: {len(xb_by_key)} != {4 * len(entries)}")

    # 6. Verify summary via strict_json_equal
    expected_summary = _compute_summary(entries)
    if not lib.strict_json_equal(frontier["summary"], expected_summary):
        raise ValueError("frontier.summary does not match exact recomputed summary")
    if expected_summary["new_frontier_mutually_nondominated_wnkd"] is not True:
        raise ValueError("new frontier codes are not mutually non-dominated on (w, n, k, d)")
    if expected_summary["new_frontier_nondominated_vs_published_genuine_s_baselines"] is not True:
        raise ValueError("a new frontier code is dominated by a published genuine-S+CZ baseline")

    return {"prior_art": prior, "frontier": frontier, "exactb": xb}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="BB/2BGA Fold-Transversal Clifford frontier certifier")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build", help="Generate prior_art_pin.json and canonical Engine 1 inputs")
    p_cert = sub.add_parser(
        "certify",
        help="Stage & compile Engine 1 + SHA-256-verified exactB.c from source and run full dual-prover live certification",
    )
    p_cert.add_argument("--exactb-source", type=Path, required=True, help="Path to pinned exactB.c source")
    p_cert.add_argument("--engine1-threads", type=int, default=2, help="Engine 1 worker threads (default 2)")
    sub.add_parser("verify", help="Fail-closed offline verification of artifacts, GF(2)/Z4 Clifford groups, and 68 witnesses")

    args = parser.parse_args(argv)
    if args.cmd == "build":
        cmd_build()
    elif args.cmd == "certify":
        cmd_certify(args.exactb_source, args.engine1_threads)
    elif args.cmd == "verify":
        res = verify_all()
        s = res["frontier"]["summary"]
        print(
            f"VERIFIED OK (offline artifact + GF(2)/Z4 Clifford + 68-witness check): "
            f"{s['total_codes']} BB codes ({s['baseline_count']} baselines + "
            f"{s['new_frontier_count']} mutually non-dominated new genuine-S+CZ frontier codes), "
            f"{s['exactb_total_runs']} single-thread exactB runs + 34 WORD witnesses agree. "
            f"For full live source-compiled replay run: scripts/bb_fold_clifford_certify.py certify --exactb-source <exactB.c>"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
