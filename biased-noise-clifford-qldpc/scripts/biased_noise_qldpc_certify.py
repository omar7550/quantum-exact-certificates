"""Build, dual-prover exact-certify, and fail-closed verify the Biased-Noise
Clifford-Deformed Low-Weight (w <= 6) Bivariate Bicycle & qLDPC Frontier.

Zero floating-point arithmetic, zero true division (/), zero ``assert`` statements,
strict JSON I/O, source-staged C11 compilation (zero TOCTOU), and end-to-end exact
verification across 31 code instances (11 published baselines, 10 IBM BB Clifford
deformations, and 10 new compact w = 5, 6 frontier codes):
  - Live arXiv-verified Step 0 prior-art pin (data/biased_noise_qldpc/prior_art_pin.json)
  - Canonical Engine 1 input files (data/biased_noise_qldpc/inputs/*.txt)
  - Exact Pure-Pauli Dimension Conservation Law (k_Z = k_X = k_Y = k) and classical
    Griesmer ceiling check whenever S_pure_P = {0}
  - 100% dual-prover exact certification of ALL FOUR distances (d_Pauli, d_Z^bias,
    d_X^bias, d_Y^bias) on every code:
      * Unbiased CSS codes (28 codes): Engine 1 (--mode css, ISO C11+UBSan) +
        Engine 2 (pinned unmodified single-threaded exactB.c + UBSan, live WORD)
      * Unbiased non-CSS XZZX torus codes (3 codes): Engine 1 (--mode pauli,
        ISO C11+UBSan MITM) + Engine 2 (independent Python exact Pauli MITM)
      * Biased pure-Pauli sectors with dim(ker A_P) > 16: Engine 1 (--mode css,
        ISO C11+UBSan) + Engine 2 (pinned unmodified single-threaded exactB.c + UBSan)
      * Biased pure-Pauli sectors with dim(ker A_P) <= 16: Engine 1 (--mode enum,
        ISO C11+UBSan exhaustive 2^dim_ker quotient) + Engine 2 (independent Python
        reverse-pivot exhaustive quotient enumerator, plus bonus exactB.c runs on
        compact non-empty-stabilizer sectors).

Usage:
  uv run --python 3.12 python scripts/biased_noise_qldpc_certify.py build
  uv run --python 3.12 python scripts/biased_noise_qldpc_certify.py certify \\
      --exactb-source /path/to/exactB.c --engine1-threads 2
  uv run --python 3.12 python scripts/biased_noise_qldpc_certify.py verify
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

from scripts import biased_noise_qldpc_lib as lib

DATA_DIR = ROOT.joinpath("data", "biased_noise_qldpc")
INPUTS_DIR = DATA_DIR.joinpath("inputs")
PRIOR_ART_PATH = DATA_DIR.joinpath("prior_art_pin.json")
OUT_FRONTIER = DATA_DIR.joinpath("biased_noise_qldpc_certified_frontier.json")
OUT_EXACTB = DATA_DIR.joinpath("crosscheck_exactB.json")
C_ENGINE1_SOURCE = ROOT.joinpath("scripts", "certify_biased_noise_qldpc_exact.c")
LIB_SOURCE = ROOT.joinpath("scripts", "biased_noise_qldpc_lib.py")
CERTIFY_SOURCE = ROOT.joinpath("scripts", "biased_noise_qldpc_certify.py")

FRONTIER_SCHEMA = "qc-lab/biased-noise-clifford-qldpc-frontier/v1"
EXACTB_SCHEMA = "qc-lab/biased-noise-clifford-qldpc-exactB-crosscheck/v1"
PRIOR_ART_SCHEMA = "qc-lab/biased-noise-clifford-qldpc-prior-art/v1"

ALLOWED_ROLES = ("baseline", "ibm_hr_audit", "ibm_pure_h", "ibm_s3_frontier", "new_frontier")


# ==================== Step 0 Live arXiv-Verified Prior-Art Pin ====================


def build_prior_art_pin() -> dict[str, Any]:
    """Live arXiv API and primary LaTeX-verified prior-art pin for biased-noise Clifford-deformed qLDPC codes."""
    return {
        "schema": PRIOR_ART_SCHEMA,
        "track": "qc-biased-noise-clifford-deformed-qldpc-frontier",
        "sources": [
            {
                "id": "bonilla_ataides_natcommun_2021",
                "arxiv": "2009.07851v3",
                "title": "The XZZX Surface Code",
                "authors": [
                    "J. Pablo Bonilla Ataides",
                    "David K. Tuckett",
                    "Stephen D. Bartlett",
                    "Steven T. Flammia",
                    "Benjamin J. Brown",
                ],
                "venue": "Nature Communications 12, 2172 (2021)",
                "published_date": "2020-09-16",
                "updated_date": "2021-04-19",
                "verified_from": "arXiv API metadata & primary LaTeX XZZX.tex (Section 'Overheads' & Fig. 1)",
                "baseline_codes": [
                    {
                        "name": "XZZX_Torus_3x4",
                        "n": 12,
                        "k": 1,
                        "d_pauli": 3,
                        "d_Z_bias": 12,
                        "w_stab": 4,
                        "certified_in_track": True,
                    },
                    {
                        "name": "XZZX_Torus_5x5",
                        "n": 25,
                        "k": 1,
                        "d_pauli": 5,
                        "d_Z_bias": 5,
                        "w_stab": 4,
                        "certified_in_track": True,
                    },
                    {
                        "name": "XZZX_Torus_5x6",
                        "n": 30,
                        "k": 1,
                        "d_pauli": 5,
                        "d_Z_bias": 30,
                        "w_stab": 4,
                        "certified_in_track": True,
                    },
                ],
            },
            {
                "id": "dua_prxq_2024",
                "arxiv": "2201.07802v3",
                "title": "Clifford-deformed Surface Codes",
                "authors": [
                    "Arpit Dua",
                    "Aleksander Kubica",
                    "Liang Jiang",
                    "Steven T. Flammia",
                    "Michael J. Gullans",
                ],
                "venue": "PRX Quantum 5, 020305 (2024)",
                "published_date": "2022-01-19",
                "updated_date": "2024-02-28",
                "verified_from": "arXiv API metadata (Clifford-deformed XZZX, XY, domain-wall, and random surface codes)",
                "baseline_codes": [],
            },
            {
                "id": "roffe_quantum_2023",
                "arxiv": "2202.01702v3",
                "title": "Bias-tailored quantum LDPC codes",
                "authors": [
                    "Joschka Roffe",
                    "Lawrence Z. Cohen",
                    "Armanda O. Quintavalle",
                    "Daryus Chandra",
                    "Earl T. Campbell",
                ],
                "venue": "Quantum 7, 1005 (2023)",
                "published_date": "2022-02-03",
                "updated_date": "2023-05-05",
                "verified_from": "arXiv API metadata & primary LaTeX main.tex (Sec. 4.4 Eq. 29 & Figs. 6-7, Sec. 4.5 Eqs. 31-33, Sec. 4.6 Example 4.1 Eqs. 34-35 & Eq. 23, Sec. 5.3, App. B)",
                "baseline_codes": [
                    {
                        "name": "Roffe_Twisted_XZZX_12",
                        "n": 12,
                        "k": 2,
                        "d_pauli": 3,
                        "d_Z_bias": 6,
                        "w_stab": 4,
                        "certified_in_track": True,
                        "note": "Twisted (3,2) XZZX toric code from Sec. 4.4 Eq. 29 & Figs. 6-7 / Sec. 4.5 Eqs. 31-33; matched up to transversal Hadamard (swapping the paper's pure-X d_X=6 into our strong-Z d_Z=6) and row reordering.",
                    },
                    {
                        "name": "Roffe_Twisted_XZZX_30",
                        "n": 30,
                        "k": 2,
                        "d_pauli": 4,
                        "d_Z_bias": 15,
                        "w_stab": 4,
                        "certified_in_track": True,
                        "note": "Track instantiation of Sec. 4.5 Eq. 32 at (n_1,n_2)=(5,3) up to transversal Hadamard (swapping the paper's pure-X d_X=15 into our strong-Z d_Z=15) and row reordering; dual-prover replay establishes exact d_Pauli=4.",
                    },
                    {
                        "name": "Roffe_BTLP_416",
                        "n": 416,
                        "k": 18,
                        "d_pauli_ub": 20,
                        "d_X_bias": 26,
                        "w_stab": 8,
                        "certified_in_track": False,
                        "note": "Reference w=8 bias-tailored lifted product (Sec. 4.6 Example 4.1 Eqs. 34-35, protograph Eq. 23, L=13; d_X=26 also discussed in Sec. 5.3; v_inf=18*26/416=1.125).",
                    },
                    {
                        "name": "Roffe_BTLP_882",
                        "n": 882,
                        "k": 24,
                        "d_pauli_ub": 24,
                        "w_stab": 6,
                        "certified_in_track": False,
                        "note": "Reference w=6 bias-tailored lifted product (Appendix B, L=63; above our compact n <= 144 exact window).",
                    },
                ],
            },
            {
                "id": "tiurev_prxq_2023",
                "arxiv": "2208.02191v5",
                "title": "Correcting non-independent and non-identically distributed errors with surface codes",
                "authors": [
                    "Konstantin Tiurev",
                    "Peter-Jan H. S. Derks",
                    "Joschka Roffe",
                    "Jens Eisert",
                    "Jan-Michael Reiner",
                ],
                "venue": "PRX Quantum 4, 040319 (2023)",
                "published_date": "2022-08-03",
                "updated_date": "2023-09-19",
                "verified_from": "arXiv API metadata (surface-code Clifford deformation under non-i.i.d. biased noise)",
                "baseline_codes": [],
            },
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
                "verified_from": "arXiv API metadata & Nature Table 1 w=6 Bivariate Bicycle CSS codes",
                "baseline_codes": [
                    {
                        "name": "IBM_72_CSS",
                        "n": 72,
                        "k": 12,
                        "d_pauli": 6,
                        "d_Z_bias": 6,
                        "w_stab": 6,
                        "certified_in_track": True,
                    },
                    {
                        "name": "IBM_90_CSS",
                        "n": 90,
                        "k": 8,
                        "d_pauli": 10,
                        "d_Z_bias": 10,
                        "w_stab": 6,
                        "certified_in_track": True,
                    },
                    {
                        "name": "IBM_108_CSS",
                        "n": 108,
                        "k": 8,
                        "d_pauli": 10,
                        "d_Z_bias": 10,
                        "w_stab": 6,
                        "certified_in_track": True,
                    },
                    {
                        "name": "IBM_144_Gross_CSS",
                        "n": 144,
                        "k": 12,
                        "d_pauli": 12,
                        "d_Z_bias": 12,
                        "w_stab": 6,
                        "certified_in_track": True,
                    },
                ],
            },
            {
                "id": "leroux_iverson_romanesco_2025",
                "arxiv": "2506.00130v1",
                "title": "Romanesco codes: Bias-tailored qLDPC codes from fractal codes",
                "authors": ["Catherine Leroux", "Joseph K. Iverson"],
                "venue": "arXiv preprint (2025)",
                "published_date": "2025-05-30",
                "updated_date": "2025-05-30",
                "verified_from": "arXiv API metadata & primary LaTeX main.tex (Sec. III.A Eq. 1 & Table I rectangular torus families)",
                "baseline_codes": [
                    {
                        "name": "Romanesco_W6_36",
                        "n": 36,
                        "k": 4,
                        "d_pauli": 4,
                        "d_Z_bias": 12,
                        "w_stab": 6,
                        "certified_in_track": True,
                    },
                    {
                        "name": "Romanesco_W6_108",
                        "n": 108,
                        "k": 4,
                        "d_pauli": 8,
                        "d_Z_bias": 36,
                        "w_stab": 6,
                        "certified_in_track": True,
                    },
                    {
                        "name": "Romanesco_W8_144_Ref",
                        "n": 144,
                        "k": 16,
                        "d_pauli": 4,
                        "d_Z_bias": 24,
                        "w_stab": 8,
                        "certified_in_track": False,
                        "note": "Smallest admissible instance of the highest v_inf=8/3=2.667 Table I row (w=8, H % 12 = 0, H >= 12, L % 6 = 0, L >= 6, L % 12 != 0; at (H,L)=(12,6): N=2HL=144, D_{1,2/3}=4, d_c=N/6=24); our w=5 and w=6 S3-lifted codes exceed v_inf=2.667 at strictly lower stabilizer weight.",
                    },
                ],
            },
            {
                "id": "wu_brun_lidar_2025",
                "arxiv": "2507.02239v1",
                "title": "Bias-tailored single-shot quantum LDPC codes",
                "authors": ["Shixin Wu", "Todd A. Brun", "Daniel A. Lidar"],
                "venue": "arXiv preprint (2025)",
                "published_date": "2025-07-03",
                "updated_date": "2025-07-03",
                "verified_from": "arXiv API metadata (Hadamard-deformed 3D/4D single-shot qLDPC codes)",
                "baseline_codes": [],
            },
            {
                "id": "yun_nemec_baker_2026",
                "arxiv": "2608.17870v1",
                "title": "Computationally Efficient Optimization of Per-Qubit Clifford Deformation for Non-uniform Biased Noise",
                "authors": ["Won Joon Yun", "Andrew Nemec", "Jonathan M. Baker"],
                "venue": "arXiv preprint (2026)",
                "published_date": "2026-08-18",
                "updated_date": "2026-08-18",
                "verified_from": "arXiv API metadata & primary LaTeX tab-1..tab-6 (surrogate-CEM heuristic LER optimization on surface, color, and BB72 codes without exact biased-distance proofs)",
                "baseline_codes": [],
            },
        ],
    }


# ==================== Canonical 31-Code Specification Catalog ====================


_IBM_72_A = [[3, 0], [0, 1], [0, 2]]
_IBM_72_B = [[0, 3], [1, 0], [2, 0]]
_IBM_90_A = [[9, 0], [0, 1], [0, 2]]
_IBM_90_B = [[0, 0], [2, 0], [7, 0]]


def get_code_specs() -> list[dict[str, Any]]:
    return [
        # --- Published Baselines (11 codes) ---
        {
            "code_id": "XZZX_Torus_3x4",
            "role": "baseline",
            "source_ref": "bonilla_ataides_natcommun_2021 (Sec. Overheads, coprime 3x4 periodic XZZX)",
            "construction": "xzzx_torus",
            "group_label": "Z_3 x Z_4",
            "deformation_label": "XZZX periodic (Wen plaquette)",
            "lx": 3,
            "ly": 4,
            "expected_d_pauli": 3,
            "expected_d_Z": 12,
            "expected_d_X": 12,
            "expected_d_Y": 3,
        },
        {
            "code_id": "XZZX_Torus_5x5",
            "role": "baseline",
            "source_ref": "bonilla_ataides_natcommun_2021 (Sec. Overheads, square 5x5 periodic XZZX)",
            "construction": "xzzx_torus",
            "group_label": "Z_5 x Z_5",
            "deformation_label": "XZZX periodic (Wen plaquette)",
            "lx": 5,
            "ly": 5,
            "expected_d_pauli": 5,
            "expected_d_Z": 5,
            "expected_d_X": 5,
            "expected_d_Y": 5,
        },
        {
            "code_id": "XZZX_Torus_5x6",
            "role": "baseline",
            "source_ref": "bonilla_ataides_natcommun_2021 (Sec. Overheads, coprime 5x6 periodic XZZX)",
            "construction": "xzzx_torus",
            "group_label": "Z_5 x Z_6",
            "deformation_label": "XZZX periodic (Wen plaquette)",
            "lx": 5,
            "ly": 6,
            "expected_d_pauli": 5,
            "expected_d_Z": 30,
            "expected_d_X": 30,
            "expected_d_Y": 5,
        },
        {
            "code_id": "Roffe_Twisted_XZZX_12",
            "role": "baseline",
            "source_ref": "roffe_quantum_2023 (Sec. 4.4 Eq. 29 Figs. 6-7 & Sec. 4.5 Eqs. 31-33, twisted 3x2 XZZX toric, H-swapped to Z-axis)",
            "construction": "bb_clifford",
            "group_label": "Z_6",
            "deformation_label": "Block H_L (per 1x1)",
            "l": 6,
            "m": 1,
            "A_terms": [[0, 0], [2, 0]],
            "B_terms": [[0, 0], [5, 0]],
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["H"],
            "tile_R": ["I"],
            "css_maxw": 4,
            "sym0_check": True,
            "expected_d_pauli": 3,
            "expected_d_Z": 6,
            "expected_d_X": 3,
            "expected_d_Y": 4,
        },
        {
            "code_id": "Roffe_Twisted_XZZX_30",
            "role": "baseline",
            "source_ref": "roffe_quantum_2023 (Sec. 4.5 Eq. 32 track instantiation at (5,3), H-swapped to Z-axis)",
            "construction": "bb_clifford",
            "group_label": "Z_15",
            "deformation_label": "Block H_L (per 1x1)",
            "l": 15,
            "m": 1,
            "A_terms": [[0, 0], [3, 0]],
            "B_terms": [[0, 0], [14, 0]],
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["H"],
            "tile_R": ["I"],
            "css_maxw": 5,
            "sym0_check": True,
            "expected_d_pauli": 4,
            "expected_d_Z": 15,
            "expected_d_X": 5,
            "expected_d_Y": 15,
        },
        {
            "code_id": "Romanesco_W6_36",
            "role": "baseline",
            "source_ref": "leroux_iverson_romanesco_2025 (Table I row 1, H=3 L=6 self-dual w=6 BB + H_R)",
            "construction": "bb_clifford",
            "group_label": "Z_3 x Z_6",
            "deformation_label": "Block H_R (per 1x1)",
            "l": 3,
            "m": 6,
            "A_terms": [[0, 0], [1, 0], [0, 1]],
            "B_terms": [[0, 0], [2, 0], [0, 5]],
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["H"],
            "css_maxw": 5,
            "sym0_check": True,
            "expected_d_pauli": 4,
            "expected_d_Z": 12,
            "expected_d_X": 12,
            "expected_d_Y": 4,
        },
        {
            "code_id": "Romanesco_W6_108",
            "role": "baseline",
            "source_ref": "leroux_iverson_romanesco_2025 (Table I row 1, H=6 L=9 self-dual w=6 BB + H_R)",
            "construction": "bb_clifford",
            "group_label": "Z_6 x Z_9",
            "deformation_label": "Block H_R (per 1x1)",
            "l": 6,
            "m": 9,
            "A_terms": [[0, 0], [1, 0], [0, 1]],
            "B_terms": [[0, 0], [5, 0], [0, 8]],
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["H"],
            "css_maxw": 9,
            "sym0_check": False,
            "expected_d_pauli": 8,
            "expected_d_Z": 36,
            "expected_d_X": 36,
            "expected_d_Y": 8,
        },
        {
            "code_id": "IBM_72_CSS",
            "role": "baseline",
            "source_ref": "bravyi_nature_2024 (Table 1, undeformed CSS [[72,12,6]])",
            "construction": "bb_clifford",
            "group_label": "Z_6 x Z_6",
            "deformation_label": "Undeformed CSS (I)",
            "l": 6,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["I"],
            "css_maxw": 7,
            "sym0_check": True,
            "expected_d_pauli": 6,
            "expected_d_Z": 6,
            "expected_d_X": 6,
            "expected_d_Y": 6,
        },
        {
            "code_id": "IBM_90_CSS",
            "role": "baseline",
            "source_ref": "bravyi_nature_2024 (Table 1, undeformed CSS [[90,8,10]])",
            "construction": "bb_clifford",
            "group_label": "Z_15 x Z_3",
            "deformation_label": "Undeformed CSS (I)",
            "l": 15,
            "m": 3,
            "A_terms": _IBM_90_A,
            "B_terms": _IBM_90_B,
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["I"],
            "css_maxw": 10,
            "sym0_check": False,
            "expected_d_pauli": 10,
            "expected_d_Z": 10,
            "expected_d_X": 10,
            "expected_d_Y": 20,
        },
        {
            "code_id": "IBM_108_CSS",
            "role": "baseline",
            "source_ref": "bravyi_nature_2024 (Table 1, undeformed CSS [[108,8,10]])",
            "construction": "bb_clifford",
            "group_label": "Z_9 x Z_6",
            "deformation_label": "Undeformed CSS (I)",
            "l": 9,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["I"],
            "css_maxw": 10,
            "sym0_check": False,
            "expected_d_pauli": 10,
            "expected_d_Z": 10,
            "expected_d_X": 10,
            "expected_d_Y": 18,
        },
        {
            "code_id": "IBM_144_Gross_CSS",
            "role": "baseline",
            "source_ref": "bravyi_nature_2024 (Table 1, undeformed IBM Gross [[144,12,12]])",
            "construction": "bb_clifford",
            "group_label": "Z_12 x Z_6",
            "deformation_label": "Undeformed CSS (I)",
            "l": 12,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["I"],
            "css_maxw": 12,
            "sym0_check": False,
            "expected_d_pauli": 12,
            "expected_d_Z": 12,
            "expected_d_X": 12,
            "expected_d_Y": 12,
        },
        # --- IBM BB Block-H_R Audits (4 codes) ---
        {
            "code_id": "IBM_72_HR",
            "role": "ibm_hr_audit",
            "source_ref": "Block-H_R audit of IBM_72 (Roffe/Romanesco uniform right-block Hadamard: zero gain)",
            "construction": "bb_clifford",
            "group_label": "Z_6 x Z_6",
            "deformation_label": "Block H_R (per 1x1)",
            "l": 6,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["H"],
            "css_maxw": 7,
            "sym0_check": False,
            "expected_d_pauli": 6,
            "expected_d_Z": 6,
            "expected_d_X": 6,
            "expected_d_Y": 6,
        },
        {
            "code_id": "IBM_90_HR",
            "role": "ibm_hr_audit",
            "source_ref": "Block-H_R audit of IBM_90 (Roffe/Romanesco uniform right-block Hadamard: zero gain)",
            "construction": "bb_clifford",
            "group_label": "Z_15 x Z_3",
            "deformation_label": "Block H_R (per 1x1)",
            "l": 15,
            "m": 3,
            "A_terms": _IBM_90_A,
            "B_terms": _IBM_90_B,
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["H"],
            "css_maxw": 10,
            "sym0_check": False,
            "expected_d_pauli": 10,
            "expected_d_Z": 10,
            "expected_d_X": 10,
            "expected_d_Y": 20,
        },
        {
            "code_id": "IBM_108_HR",
            "role": "ibm_hr_audit",
            "source_ref": "Block-H_R audit of IBM_108 (Roffe/Romanesco uniform right-block Hadamard: 1.20x only)",
            "construction": "bb_clifford",
            "group_label": "Z_9 x Z_6",
            "deformation_label": "Block H_R (per 1x1)",
            "l": 9,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["H"],
            "css_maxw": 10,
            "sym0_check": False,
            "expected_d_pauli": 10,
            "expected_d_Z": 12,
            "expected_d_X": 12,
            "expected_d_Y": 18,
        },
        {
            "code_id": "IBM_144_Gross_HR",
            "role": "ibm_hr_audit",
            "source_ref": "Block-H_R audit of IBM Gross (Roffe/Romanesco uniform right-block Hadamard: zero gain)",
            "construction": "bb_clifford",
            "group_label": "Z_12 x Z_6",
            "deformation_label": "Block H_R (per 1x1)",
            "l": 12,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 1,
            "period_y": 1,
            "tile_L": ["I"],
            "tile_R": ["H"],
            "css_maxw": 12,
            "sym0_check": False,
            "expected_d_pauli": 12,
            "expected_d_Z": 12,
            "expected_d_X": 12,
            "expected_d_Y": 12,
        },
        # --- IBM BB Pure-Hadamard 1x2 Sublattice Deformations (2 codes, ZERO S gates!) ---
        {
            "code_id": "IBM_72_H_1x2",
            "role": "ibm_pure_h",
            "source_ref": "New pure-Hadamard y-alternating (1x2) deformation of IBM_72 (2.67x both Z and X)",
            "construction": "bb_clifford",
            "group_label": "Z_6 x Z_6",
            "deformation_label": "Pure-H y-alt (per 1x2)",
            "l": 6,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 1,
            "period_y": 2,
            "tile_L": ["I", "H"],
            "tile_R": ["H", "I"],
            "css_maxw": 7,
            "sym0_check": False,
            "expected_d_pauli": 6,
            "expected_d_Z": 16,
            "expected_d_X": 16,
            "expected_d_Y": 6,
        },
        {
            "code_id": "IBM_144_Gross_H_1x2",
            "role": "ibm_pure_h",
            "source_ref": "New pure-Hadamard y-alternating (1x2) deformation of IBM Gross (2.67x both Z and X)",
            "construction": "bb_clifford",
            "group_label": "Z_12 x Z_6",
            "deformation_label": "Pure-H y-alt (per 1x2)",
            "l": 12,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 1,
            "period_y": 2,
            "tile_L": ["I", "H"],
            "tile_R": ["H", "I"],
            "css_maxw": 12,
            "sym0_check": False,
            "expected_d_pauli": 12,
            "expected_d_Z": 32,
            "expected_d_X": 32,
            "expected_d_Y": 12,
        },
        # --- IBM BB Flagship 2-Stage S3-Coset-Lifted Periodic Deformations (4 codes) ---
        {
            "code_id": "IBM_72_S3_6x1",
            "role": "ibm_s3_frontier",
            "source_ref": "New 2-stage S3-coset-lifted periodic (6x1) deformation of IBM_72 (4.00x Z, v_inf=4.000)",
            "construction": "bb_clifford",
            "group_label": "Z_6 x Z_6",
            "deformation_label": "S3-lift (per 6x1)",
            "l": 6,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 6,
            "period_y": 1,
            "tile_L": ["HS", "HSH", "H", "HSH", "H", "HSH"],
            "tile_R": ["S", "S", "HS", "HSH", "I", "I"],
            "css_maxw": 7,
            "sym0_check": False,
            "expected_d_pauli": 6,
            "expected_d_Z": 24,
            "expected_d_X": 14,
            "expected_d_Y": 16,
        },
        {
            "code_id": "IBM_90_S3_5x3",
            "role": "ibm_s3_frontier",
            "source_ref": "New 2-stage S3-coset-lifted periodic (5x3) deformation of IBM_90 (2.80x/2.60x/2.60x)",
            "construction": "bb_clifford",
            "group_label": "Z_15 x Z_3",
            "deformation_label": "S3-lift (per 5x3)",
            "l": 15,
            "m": 3,
            "A_terms": _IBM_90_A,
            "B_terms": _IBM_90_B,
            "period_x": 5,
            "period_y": 3,
            "tile_L": ["I", "I", "H", "HS", "SH", "I", "S", "HSH", "HSH", "I", "I", "H", "SH", "S", "HSH"],
            "tile_R": ["H", "S", "H", "HS", "S", "HSH", "HSH", "HSH", "S", "SH", "H", "H", "HSH", "HS", "S"],
            "css_maxw": 10,
            "sym0_check": False,
            "expected_d_pauli": 10,
            "expected_d_Z": 28,
            "expected_d_X": 26,
            "expected_d_Y": 26,
        },
        {
            "code_id": "IBM_108_S3_1x6",
            "role": "ibm_s3_frontier",
            "source_ref": "New 2-stage S3-coset-lifted periodic (1x6) deformation of IBM_108 (3.60x Z, 3.00x Y)",
            "construction": "bb_clifford",
            "group_label": "Z_9 x Z_6",
            "deformation_label": "S3-lift (per 1x6)",
            "l": 9,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 1,
            "period_y": 6,
            "tile_L": ["HSH", "H", "I", "H", "I", "HS"],
            "tile_R": ["S", "HSH", "H", "SH", "HS", "HSH"],
            "css_maxw": 10,
            "sym0_check": False,
            "expected_d_pauli": 10,
            "expected_d_Z": 36,
            "expected_d_X": 24,
            "expected_d_Y": 30,
        },
        {
            "code_id": "IBM_144_Gross_S3_4x3",
            "role": "ibm_s3_frontier",
            "source_ref": "Flagship 2-stage S3-coset-lifted periodic (4x3) IBM Gross: (56, 52, 48), v_inf=4.667",
            "construction": "bb_clifford",
            "group_label": "Z_12 x Z_6",
            "deformation_label": "S3-lift (per 4x3)",
            "l": 12,
            "m": 6,
            "A_terms": _IBM_72_A,
            "B_terms": _IBM_72_B,
            "period_x": 4,
            "period_y": 3,
            "tile_L": ["S", "H", "SH", "HSH", "SH", "HSH", "HS", "HS", "HS", "SH", "HSH", "S"],
            "tile_R": ["HSH", "HS", "H", "SH", "HS", "HS", "I", "HSH", "H", "HS", "S", "I"],
            "css_maxw": 12,
            "sym0_check": False,
            "expected_d_pauli": 12,
            "expected_d_Z": 56,
            "expected_d_X": 52,
            "expected_d_Y": 48,
        },
        # --- New Compact w = 5 Bias-Tailored BB Frontier (5 codes) ---
        {
            "code_id": "BT_W5_36_K4_D5",
            "role": "new_frontier",
            "source_ref": "New compact w=5 BB code over Z_18 with S3-lift (per 6x1), d_Z=n/2=18",
            "construction": "bb_clifford",
            "group_label": "Z_18",
            "deformation_label": "S3-lift (per 6x1)",
            "l": 18,
            "m": 1,
            "A_terms": [[0, 0], [15, 0]],
            "B_terms": [[0, 0], [5, 0], [16, 0]],
            "period_x": 6,
            "period_y": 1,
            "tile_L": ["H", "SH", "HS", "HSH", "H", "SH"],
            "tile_R": ["HSH", "HS", "I", "S", "I", "HS"],
            "css_maxw": 6,
            "sym0_check": True,
            "expected_d_pauli": 5,
            "expected_d_Z": 18,
            "expected_d_X": 12,
            "expected_d_Y": 15,
        },
        {
            "code_id": "BT_W5_48_K4_D7",
            "role": "new_frontier",
            "source_ref": "New compact w=5 BB code over Z_24 with S3-lift (per 6x1), d_Z=n/2=24",
            "construction": "bb_clifford",
            "group_label": "Z_24",
            "deformation_label": "S3-lift (per 6x1)",
            "l": 24,
            "m": 1,
            "A_terms": [[0, 0], [15, 0]],
            "B_terms": [[0, 0], [19, 0], [8, 0]],
            "period_x": 6,
            "period_y": 1,
            "tile_L": ["HS", "HSH", "S", "SH", "S", "SH"],
            "tile_R": ["S", "HS", "HSH", "H", "HSH", "S"],
            "css_maxw": 8,
            "sym0_check": True,
            "expected_d_pauli": 7,
            "expected_d_Z": 24,
            "expected_d_X": 20,
            "expected_d_Y": 16,
        },
        {
            "code_id": "BT_W5_72_K4_D8",
            "role": "new_frontier",
            "source_ref": "New compact w=5 BB code over Z_36 with S3-lift (per 6x1), d_Z=n/2=36",
            "construction": "bb_clifford",
            "group_label": "Z_36",
            "deformation_label": "S3-lift (per 6x1)",
            "l": 36,
            "m": 1,
            "A_terms": [[0, 0], [21, 0]],
            "B_terms": [[0, 0], [26, 0], [19, 0]],
            "period_x": 6,
            "period_y": 1,
            "tile_L": ["H", "H", "HSH", "S", "HSH", "HS"],
            "tile_R": ["I", "H", "HSH", "HS", "I", "SH"],
            "css_maxw": 9,
            "sym0_check": False,
            "expected_d_pauli": 8,
            "expected_d_Z": 36,
            "expected_d_X": 24,
            "expected_d_Y": 24,
        },
        {
            "code_id": "BT_W5_84_K6_D6",
            "role": "new_frontier",
            "source_ref": "New w=5 BB code over Z_42 with S3-lift (per 6x1): (40,38,36), 6.67x, v_inf=2.857",
            "construction": "bb_clifford",
            "group_label": "Z_42",
            "deformation_label": "S3-lift (per 6x1)",
            "l": 42,
            "m": 1,
            "A_terms": [[0, 0], [35, 0]],
            "B_terms": [[0, 0], [33, 0], [1, 0]],
            "period_x": 6,
            "period_y": 1,
            "tile_L": ["HSH", "S", "SH", "HS", "HS", "SH"],
            "tile_R": ["S", "HSH", "H", "HS", "I", "HSH"],
            "css_maxw": 7,
            "sym0_check": True,
            "expected_d_pauli": 6,
            "expected_d_Z": 40,
            "expected_d_X": 38,
            "expected_d_Y": 36,
        },
        {
            "code_id": "BT_W5_96_K4_D10",
            "role": "new_frontier",
            "source_ref": "New w=5 BB code over Z_48 with S3-lift (per 6x1): d_Pauli=10, d_Z=n/2=48",
            "construction": "bb_clifford",
            "group_label": "Z_48",
            "deformation_label": "S3-lift (per 6x1)",
            "l": 48,
            "m": 1,
            "A_terms": [[0, 0], [33, 0]],
            "B_terms": [[0, 0], [44, 0], [1, 0]],
            "period_x": 6,
            "period_y": 1,
            "tile_L": ["HSH", "H", "HSH", "H", "HSH", "HS"],
            "tile_R": ["S", "HSH", "HS", "I", "S", "I"],
            "css_maxw": 10,
            "sym0_check": False,
            "expected_d_pauli": 10,
            "expected_d_Z": 48,
            "expected_d_X": 32,
            "expected_d_Y": 40,
        },
        # --- New Compact w = 6 Bias-Tailored BB Frontier (5 codes) ---
        {
            "code_id": "BT_W6_48_K8_D4",
            "role": "new_frontier",
            "source_ref": "New ultra-compact w=6 BB code over Z_6 x Z_4 with S3-lift (per 3x2), v_inf=2.667",
            "construction": "bb_clifford",
            "group_label": "Z_6 x Z_4",
            "deformation_label": "S3-lift (per 3x2)",
            "l": 6,
            "m": 4,
            "A_terms": [[0, 0], [5, 0], [4, 1]],
            "B_terms": [[0, 0], [1, 2], [5, 3]],
            "period_x": 3,
            "period_y": 2,
            "tile_L": ["HS", "HS", "HSH", "H", "HS", "HS"],
            "tile_R": ["I", "SH", "SH", "I", "S", "HSH"],
            "css_maxw": 5,
            "sym0_check": True,
            "expected_d_pauli": 4,
            "expected_d_Z": 16,
            "expected_d_X": 12,
            "expected_d_Y": 12,
        },
        {
            "code_id": "BT_W6_60_K8_D6",
            "role": "new_frontier",
            "source_ref": "New compact w=6 BB code over Z_30 with S3-lift (per 6x1): (24,22,24), v_inf=3.200",
            "construction": "bb_clifford",
            "group_label": "Z_30",
            "deformation_label": "S3-lift (per 6x1)",
            "l": 30,
            "m": 1,
            "A_terms": [[0, 0], [2, 0], [23, 0]],
            "B_terms": [[0, 0], [11, 0], [27, 0]],
            "period_x": 6,
            "period_y": 1,
            "tile_L": ["S", "HS", "I", "H", "S", "H"],
            "tile_R": ["HS", "I", "SH", "HSH", "HSH", "SH"],
            "css_maxw": 7,
            "sym0_check": True,
            "expected_d_pauli": 6,
            "expected_d_Z": 24,
            "expected_d_X": 22,
            "expected_d_Y": 24,
        },
        {
            "code_id": "BT_W6_84_K10_D6",
            "role": "new_frontier",
            "source_ref": "New compact w=6 BB code over Z_42 with S3-lift (per 6x1): (33,28,28), v_inf=3.929",
            "construction": "bb_clifford",
            "group_label": "Z_42",
            "deformation_label": "S3-lift (per 6x1)",
            "l": 42,
            "m": 1,
            "A_terms": [[0, 0], [31, 0], [8, 0]],
            "B_terms": [[0, 0], [5, 0], [4, 0]],
            "period_x": 6,
            "period_y": 1,
            "tile_L": ["H", "HS", "I", "SH", "SH", "I"],
            "tile_R": ["SH", "I", "HS", "HS", "HSH", "I"],
            "css_maxw": 7,
            "sym0_check": True,
            "expected_d_pauli": 6,
            "expected_d_Z": 33,
            "expected_d_X": 28,
            "expected_d_Y": 28,
        },
        {
            "code_id": "BT_W6_96_K8_D8",
            "role": "new_frontier",
            "source_ref": "New compact w=6 BB code over Z_8 x Z_6 with S3-lift (per 4x3): (36,32,32), 4.50x",
            "construction": "bb_clifford",
            "group_label": "Z_8 x Z_6",
            "deformation_label": "S3-lift (per 4x3)",
            "l": 8,
            "m": 6,
            "A_terms": [[0, 0], [5, 2], [3, 1]],
            "B_terms": [[0, 0], [2, 4], [2, 2]],
            "period_x": 4,
            "period_y": 3,
            "tile_L": ["HS", "H", "HSH", "HSH", "SH", "I", "I", "S", "HS", "S", "I", "SH"],
            "tile_R": ["HS", "HS", "H", "I", "S", "HSH", "S", "H", "HSH", "HS", "SH", "I"],
            "css_maxw": 9,
            "sym0_check": False,
            "expected_d_pauli": 8,
            "expected_d_Z": 36,
            "expected_d_X": 32,
            "expected_d_Y": 32,
        },
        {
            "code_id": "BT_W6_120_K8_D12",
            "role": "new_frontier",
            "source_ref": "Crown compact w=6 BB code over Z_60 with 4-site S3-lift (per 4x1): d=12, (56,32,32), 94.9% Griesmer",
            "construction": "bb_clifford",
            "group_label": "Z_60",
            "deformation_label": "S3-lift (per 4x1)",
            "l": 60,
            "m": 1,
            "A_terms": [[0, 0], [16, 0], [57, 0]],
            "B_terms": [[0, 0], [7, 0], [43, 0]],
            "period_x": 4,
            "period_y": 1,
            "tile_L": ["SH", "HS", "I", "H"],
            "tile_R": ["I", "HS", "S", "HS"],
            "css_maxw": 12,
            "sym0_check": False,
            "expected_d_pauli": 12,
            "expected_d_Z": 56,
            "expected_d_X": 32,
            "expected_d_Y": 32,
        },
    ]


# ==================== Compilation & Prover Runners (Source-Staged, Zero TOCTOU) ====================


def _compile_engine1_from_source(c_source: Path, out_bin: Path) -> None:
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


def _run_engine1_css(
    engine1_bin: str,
    inp_path: Path,
    maxw: int,
    threads: int,
    sym_mode: int,
    side: str,
    c_sha: str,
) -> dict[str, Any]:
    cmd = [
        engine1_bin,
        "--mode",
        "css",
        "--input",
        str(inp_path),
        "--maxw",
        str(maxw),
        "--threads",
        str(threads),
        "--sym-mode",
        str(sym_mode),
        "--side",
        side,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0 or proc.stderr.strip():
        raise RuntimeError(f"Engine 1 css failed on {inp_path.name}: rc={proc.returncode} stderr={proc.stderr!r}")
    obj = lib.loads_strict_json(proc.stdout)
    if not isinstance(obj, dict):
        raise RuntimeError(f"Engine 1 css output not JSON object on {inp_path.name}")
    obj["c_source_sha256"] = c_sha
    return obj


def _run_engine1_enum(engine1_bin: str, inp_path: Path, c_sha: str) -> dict[str, Any]:
    cmd = [engine1_bin, "--mode", "enum", "--input", str(inp_path)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0 or proc.stderr.strip():
        raise RuntimeError(f"Engine 1 enum failed on {inp_path.name}: rc={proc.returncode} stderr={proc.stderr!r}")
    obj = lib.loads_strict_json(proc.stdout)
    if not isinstance(obj, dict):
        raise RuntimeError(f"Engine 1 enum output not JSON object on {inp_path.name}")
    obj["c_source_sha256"] = c_sha
    return obj


def _run_engine1_pauli(engine1_bin: str, inp_path: Path, maxw: int, c_sha: str) -> dict[str, Any]:
    cmd = [engine1_bin, "--mode", "pauli", "--input", str(inp_path), "--maxw", str(maxw)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0 or proc.stderr.strip():
        raise RuntimeError(f"Engine 1 pauli failed on {inp_path.name}: rc={proc.returncode} stderr={proc.stderr!r}")
    obj = lib.loads_strict_json(proc.stdout)
    if not isinstance(obj, dict):
        raise RuntimeError(f"Engine 1 pauli output not JSON object on {inp_path.name}")
    obj["c_source_sha256"] = c_sha
    return obj


def _write_exactb_files(tdir: Path, css_view: dict[str, Any], prefix: str) -> tuple[Path, Path, Path | None]:
    n = css_view["n"]
    hx_p = tdir.joinpath(f"{prefix}.hx")
    hz_p = tdir.joinpath(f"{prefix}.hz")
    hx_p.write_text(
        f"{n} {len(css_view['hx'])}\n" + "".join(" ".join(map(str, r)) + "\n" for r in css_view["hx"]),
        encoding="ascii",
    )
    hz_p.write_text(
        f"{n} {len(css_view['hz'])}\n" + "".join(" ".join(map(str, r)) + "\n" for r in css_view["hz"]),
        encoding="ascii",
    )
    if len(css_view["gens"]) > 0:
        gens_p: Path | None = tdir.joinpath(f"{prefix}.gens")
        gens_p.write_text("".join(" ".join(map(str, g)) + "\n" for g in css_view["gens"]), encoding="ascii")
    else:
        gens_p = None
    return hx_p, hz_p, gens_p


def _run_exactb_single(
    exactb_bin: str,
    hx_path: Path,
    hz_path: Path,
    gens_path: Path | None,
    css_view: dict[str, Any],
    code_id: str,
    target: str,
    side: str,
    w: int,
    expected: str,
    parity: bool,
) -> dict[str, Any]:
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
    ]
    if gens_path is not None:
        cmd.extend(["--group", str(gens_path)])
    env = dict(os.environ, OMP_NUM_THREADS="1")
    out = subprocess.run(cmd, capture_output=True, text=True, env=env, check=False)
    if out.returncode != 0 or out.stderr.strip():
        raise RuntimeError(f"exactB failed on {code_id}:{target} ({side}, W={w}): rc={out.returncode} stderr={out.stderr!r}")
    out_lines = out.stdout.splitlines()
    for ln in out_lines:
        up = ln.upper()
        if "INCOMPLETE" in up or "NODE-LIMIT" in up or "WARNING" in up or "ERROR" in up:
            raise RuntimeError(f"exactB diagnostic on {code_id}:{target} ({side}, W={w}): {ln!r}")
    res_line = next((ln for ln in out_lines if ln.startswith("RESULT ")), "")
    concl = next((ln for ln in out_lines if ln.startswith("CONCLUSION:")), "")
    word_lines = [ln for ln in out_lines if ln.startswith("WORD ")]
    m = re.search(r"found=(\w+)", res_line)
    found = m.group(1) if m else "?"
    cleaned_res = re.sub(r" (wall|cpu|setup)=[0-9.]+", "", res_line)
    if expected == "yes":
        if len(word_lines) != 1:
            raise RuntimeError(f"exactB positive run on {code_id}:{target} ({side}, W={w}) missing single WORD line")
        word: list[int] | None = lib.parse_exactb_word_line(word_lines[0], w, f"{code_id}:{target}:exactB:{side}")
    else:
        if word_lines:
            raise RuntimeError(f"exactB negative run on {code_id}:{target} ({side}, W={w}) emitted unexpected WORD line")
        word = None
    mode = "translations" if gens_path is not None else "no_group"
    rec: dict[str, Any] = {
        "code_id": code_id,
        "target": target,
        "side": side,
        "mode": mode,
        "W": w,
        "expected": expected,
        "found": found,
        "word": word,
        "conclusion": concl,
        "result": cleaned_res,
        "agrees": found == expected,
    }
    lib.validate_exactb_run(
        rec,
        css_view=css_view,
        code_id=code_id,
        target=target,
        side=side,
        expected_w=w,
        expected=expected,
        parity=parity,
    )
    return rec


# ==================== Pareto Dominance & Summary Computation ====================


def _dominates_5tuple(a: dict[str, Any], b: dict[str, Any]) -> bool:
    """True iff code a strictly dominates code b on (w_stab, n, k, d_Pauli, d_Z_bias)."""
    return (
        a["w_stab"] <= b["w_stab"]
        and a["n"] <= b["n"]
        and a["k"] >= b["k"]
        and a["exact_d_pauli"] >= b["exact_d_pauli"]
        and a["exact_d_Z_bias"] >= b["exact_d_Z_bias"]
        and (
            a["w_stab"] < b["w_stab"]
            or a["n"] < b["n"]
            or a["k"] > b["k"]
            or a["exact_d_pauli"] > b["exact_d_pauli"]
            or a["exact_d_Z_bias"] > b["exact_d_Z_bias"]
        )
    )


def _compute_summary(entries: list[dict[str, Any]], total_exactb_runs: int) -> dict[str, Any]:
    baselines = [e for e in entries if e["role"] == "baseline"]
    hr_audits = [e for e in entries if e["role"] == "ibm_hr_audit"]
    pure_h = [e for e in entries if e["role"] == "ibm_pure_h"]
    ibm_s3 = [e for e in entries if e["role"] == "ibm_s3_frontier"]
    new_codes = [e for e in entries if e["role"] == "new_frontier"]
    s3_frontier = ibm_s3 + new_codes

    s3_mutually_nondom = True
    for i, a in enumerate(s3_frontier):
        for j, b in enumerate(s3_frontier):
            if i != j and _dominates_5tuple(a, b):
                s3_mutually_nondom = False

    s3_nondom_vs_baselines = True
    for nc in s3_frontier:
        for bl in baselines + hr_audits:
            if _dominates_5tuple(bl, nc):
                s3_nondom_vs_baselines = False

    new_w5 = [e for e in new_codes if e["w_stab"] == 5]
    new_w6 = [e for e in new_codes if e["w_stab"] == 6]
    all_connected = all(e["tanner_connected"] is True for e in entries)
    all_dim_conserved = all(e["pure_pauli_dim_conserved"] is True for e in entries)

    # Best v_inf^Z = k * d_Z_bias / n across all entries (exact integer cross-multiply comparison)
    best_vinf = max(s3_frontier, key=lambda e: (e["k"] * e["exact_d_Z_bias"] * 1000000) // e["n"])
    # Highest bias amplification ratio d_Z_bias / d_Pauli
    best_amp = max(s3_frontier, key=lambda e: (e["exact_d_Z_bias"] * 1000000) // e["exact_d_pauli"])

    return {
        "total_codes": len(entries),
        "baseline_count": len(baselines),
        "ibm_hr_audit_count": len(hr_audits),
        "ibm_pure_h_count": len(pure_h),
        "ibm_s3_frontier_count": len(ibm_s3),
        "new_frontier_count": len(new_codes),
        "new_w5_count": len(new_w5),
        "new_w6_count": len(new_w6),
        "s3_frontier_total_count": len(s3_frontier),
        "all_tanner_connected": all_connected,
        "all_pure_pauli_dim_conserved": all_dim_conserved,
        "s3_frontier_mutually_nondominated_5tuple": s3_mutually_nondom,
        "s3_frontier_nondominated_vs_baselines_5tuple": s3_nondom_vs_baselines,
        "best_v_inf_Z_code_id": best_vinf["code_id"],
        "best_v_inf_Z_str": lib.format_ratio_3dp(best_vinf["k"] * best_vinf["exact_d_Z_bias"], best_vinf["n"]),
        "best_bias_amplification_code_id": best_amp["code_id"],
        "best_bias_amplification_str": lib.format_ratio_2dp(best_amp["exact_d_Z_bias"], best_amp["exact_d_pauli"]),
        "exactb_total_runs": total_exactb_runs,
    }


# ==================== Canonical Input Generation (build) ====================


def _sector_uses_enum(sector: dict[str, Any]) -> bool:
    return sector["dim_ker"] <= 16


def _sector_bonus_exactb(sector: dict[str, Any], d_val: int) -> bool:
    """Compact non-empty-stabilizer sectors (check weight >= 3) that also run exactB.c as a 3rd independent check."""
    return (
        sector["rank_stab"] > 0
        and d_val <= 12
        and sector["n"] <= 108
        and len(sector["hx"]) > 0
        and min(len(r) for r in sector["hx"]) >= 3
    )


def _expected_inputs_for_code(spec: dict[str, Any], code: dict[str, Any]) -> dict[str, str]:
    """Return mapping of canonical relative input path -> exact ASCII text for one code."""
    cid = spec["code_id"]
    out: dict[str, str] = {}
    if code["construction"] == "xzzx_torus":
        out[f"data/biased_noise_qldpc/inputs/{cid}_pauli.txt"] = lib.format_pauli_input(code)
    else:
        css_base = code["css_base"]
        if css_base is None:
            raise ValueError(f"{cid}: missing css_base")
        out[f"data/biased_noise_qldpc/inputs/{cid}_css.txt"] = lib.format_css_input(css_base)
    for axis in ("Z", "X", "Y"):
        sec = code["sectors"][axis]
        if _sector_uses_enum(sec):
            out[f"data/biased_noise_qldpc/inputs/{cid}_pure_{axis}_enum.txt"] = lib.format_enum_input(sec)
        else:
            out[f"data/biased_noise_qldpc/inputs/{cid}_pure_{axis}_css.txt"] = lib.format_css_input(sec)
    return out


def cmd_build() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    INPUTS_DIR.mkdir(parents=True, exist_ok=True)
    prior_art = build_prior_art_pin()
    lib.write_strict_json_atomic(PRIOR_ART_PATH, prior_art)

    expected_paths: set[Path] = set()
    total_files = 0
    for spec in get_code_specs():
        code = lib.build_code_from_spec(spec)
        files = _expected_inputs_for_code(spec, code)
        for rel, content in files.items():
            p = ROOT.joinpath(rel)
            lib.write_text_atomic(p, content)
            expected_paths.add(p)
            total_files += 1

    # Remove any stale files in INPUTS_DIR
    for existing in sorted(INPUTS_DIR.glob("*.txt")):
        if existing not in expected_paths:
            existing.unlink()
    print(f"Built prior_art_pin.json and {total_files} canonical Engine 1 input files in {INPUTS_DIR}")


# ==================== Dual-Prover Exact Certification (certify) ====================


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
    if c_sha != lib.ENGINE1_EXPECTED_SHA256:
        raise ValueError(f"Engine 1 SHA-256 mismatch: {c_sha} != {lib.ENGINE1_EXPECTED_SHA256}")

    # Rebuild canonical inputs and prior-art pin deterministically first
    cmd_build()
    prior_art_sha = lib.sha256_bytes(PRIOR_ART_PATH.read_bytes())

    entries: list[dict[str, Any]] = []
    exactb_runs: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="biased_qldpc_cert_") as td:
        tdir = Path(td)
        staged_e1 = tdir.joinpath("certify_biased_noise_qldpc_exact.c")
        staged_xb = tdir.joinpath("exactB.c")
        staged_e1.write_bytes(c_bytes)
        staged_xb.write_bytes(xb_bytes)
        engine1_bin = tdir.joinpath("engine1_verified")
        exactb_bin = tdir.joinpath("exactB_verified")
        _compile_engine1_from_source(staged_e1, engine1_bin)
        _compile_exactb_from_source(staged_xb, exactb_bin)

        for spec in get_code_specs():
            cid = spec["code_id"]
            code = lib.build_code_from_spec(spec)
            exp_dp = int(spec["expected_d_pauli"])

            # 1. Unbiased full Pauli distance dual-prover certification
            if code["construction"] == "xzzx_torus":
                pauli_rel = f"data/biased_noise_qldpc/inputs/{cid}_pauli.txt"
                pauli_path = ROOT.joinpath(pauli_rel)
                pauli_sha = lib.sha256_bytes(pauli_path.read_bytes())
                e1_neg = _run_engine1_pauli(str(engine1_bin), pauli_path, exp_dp - 1, c_sha)
                lib.validate_engine1_pauli_run(
                    e1_neg,
                    code=code,
                    input_sha256=pauli_sha,
                    c_sha256=c_sha,
                    expected_maxw=exp_dp - 1,
                    expected_found=False,
                    expected_d=exp_dp,
                    label=f"{cid}:pauli:neg",
                )
                e1_pos = _run_engine1_pauli(str(engine1_bin), pauli_path, exp_dp, c_sha)
                lib.validate_engine1_pauli_run(
                    e1_pos,
                    code=code,
                    input_sha256=pauli_sha,
                    c_sha256=c_sha,
                    expected_maxw=exp_dp,
                    expected_found=True,
                    expected_d=exp_dp,
                    label=f"{cid}:pauli:pos",
                )
                py_neg = lib.exact_pauli_mitm_independent_py(code["sx_masks"], code["sz_masks"], code["n"], exp_dp - 1)
                py_pos = lib.exact_pauli_mitm_independent_py(code["sx_masks"], code["sz_masks"], code["n"], exp_dp)
                if py_neg["found"] is not False or py_pos["found"] is not True or py_pos["exact_d_pauli"] != exp_dp:
                    raise ValueError(f"{cid}: independent Python Pauli MITM disagreed with Engine 1")
                unbiased_cert: dict[str, Any] = {
                    "method": "pauli_mitm_dual",
                    "input_file": pauli_rel,
                    "input_sha256": pauli_sha,
                    "engine1_runs": [e1_neg, e1_pos],
                    "engine2_py_runs": [py_neg, py_pos],
                    "exact_d_pauli": exp_dp,
                    "exact_d_X_css": None,
                    "exact_d_Z_css": None,
                }
            else:
                css_base = code["css_base"]
                if css_base is None:
                    raise ValueError(f"{cid}: missing css_base")
                css_rel = f"data/biased_noise_qldpc/inputs/{cid}_css.txt"
                css_path = ROOT.joinpath(css_rel)
                css_sha = lib.sha256_bytes(css_path.read_bytes())
                c_maxw = int(spec["css_maxw"])
                r_main = _run_engine1_css(str(engine1_bin), css_path, c_maxw, engine1_threads, 1, "both", c_sha)
                v_main = lib.validate_engine1_css_run(
                    r_main,
                    css_view=css_base,
                    input_sha256=css_sha,
                    c_sha256=c_sha,
                    label=f"{cid}:css:sym1",
                    sides=("Z", "X"),
                    expected_maxw=c_maxw,
                )
                e1_css_runs = [v_main["run"]]
                if spec.get("sym0_check"):
                    r_s0 = _run_engine1_css(str(engine1_bin), css_path, c_maxw, 1, 0, "both", c_sha)
                    v_s0 = lib.validate_engine1_css_run(
                        r_s0,
                        css_view=css_base,
                        input_sha256=css_sha,
                        c_sha256=c_sha,
                        label=f"{cid}:css:sym0",
                        sides=("Z", "X"),
                        expected_maxw=c_maxw,
                    )
                    if not lib.strict_json_equal(v_s0["exact_d"], v_main["exact_d"]):
                        raise ValueError(f"{cid}: css sym_mode=0 and sym_mode=1 disagreed")
                    e1_css_runs.append(v_s0["run"])
                dz_css = v_main["exact_d"]["Z"]
                dx_css = v_main["exact_d"]["X"]
                if min(dz_css, dx_css) != exp_dp:
                    raise ValueError(f"{cid}: certified CSS min(d_Z, d_X)=min({dz_css},{dx_css}) != {exp_dp}")
                hx_p, hz_p, gens_p = _write_exactb_files(tdir, css_base, f"{cid}_css")
                par_z = lib.all_ones_in_rowspace(css_base["hx_masks"], css_base["n"])
                par_x = lib.all_ones_in_rowspace(css_base["hz_masks"], css_base["n"])
                for side, d_side, parity in (("Z", dz_css, par_z), ("X", dx_css, par_x)):
                    for w_chk, exp_tok in ((d_side - 1, "none"), (d_side, "yes")):
                        exactb_runs.append(
                            _run_exactb_single(
                                str(exactb_bin), hx_p, hz_p, gens_p, css_base, cid, "unbiased_css", side, w_chk, exp_tok, parity
                            )
                        )
                unbiased_cert = {
                    "method": "css_exactb_dual",
                    "input_file": css_rel,
                    "input_sha256": css_sha,
                    "engine1_runs": e1_css_runs,
                    "engine2_py_runs": [],
                    "exact_d_pauli": exp_dp,
                    "exact_d_X_css": dx_css,
                    "exact_d_Z_css": dz_css,
                }

            # 2. Pure-Z, Pure-X, Pure-Y Biased-Noise Dual-Prover Certification
            biased_certs: dict[str, Any] = {}
            for axis in ("Z", "X", "Y"):
                sec = code["sectors"][axis]
                exp_da = int(spec[f"expected_d_{axis}"])
                if _sector_uses_enum(sec):
                    inp_rel = f"data/biased_noise_qldpc/inputs/{cid}_pure_{axis}_enum.txt"
                    inp_path = ROOT.joinpath(inp_rel)
                    inp_sha = lib.sha256_bytes(inp_path.read_bytes())
                    e1_en = _run_engine1_enum(str(engine1_bin), inp_path, c_sha)
                    lib.validate_engine1_enum_run(
                        e1_en, sector=sec, input_sha256=inp_sha, c_sha256=c_sha, label=f"{cid}:pure_{axis}:enum"
                    )
                    py_en = lib.exact_enum_independent_py(sec["hx_masks"], sec["hz_masks"], sec["n"])
                    if (
                        e1_en["min_weight"] != py_en["min_weight"]
                        or e1_en["min_weight_count"] != py_en["min_weight_count"]
                        or e1_en["nontrivial_checked"] != py_en["nontrivial_checked"]
                        or e1_en["min_weight"] != exp_da
                    ):
                        raise ValueError(
                            f"{cid}:pure_{axis} enum mismatch: e1={e1_en['min_weight']}, "
                            f"py={py_en['min_weight']}, expected={exp_da}"
                        )
                    bonus_xb = _sector_bonus_exactb(sec, exp_da)
                    if bonus_xb:
                        shx_p, shz_p, sgens_p = _write_exactb_files(tdir, sec, f"{cid}_pure_{axis}")
                        spar = lib.all_ones_in_rowspace(sec["hx_masks"], sec["n"])
                        for w_chk, exp_tok in ((exp_da - 1, "none"), (exp_da, "yes")):
                            exactb_runs.append(
                                _run_exactb_single(
                                    str(exactb_bin),
                                    shx_p,
                                    shz_p,
                                    sgens_p,
                                    sec,
                                    cid,
                                    f"pure_{axis}",
                                    "Z",
                                    w_chk,
                                    exp_tok,
                                    spar,
                                )
                            )
                    biased_certs[axis] = {
                        "axis": axis,
                        "method": "enum_dual_plus_exactb" if bonus_xb else "enum_dual",
                        "rank_check": sec["rank_check"],
                        "rank_stab": sec["rank_stab"],
                        "dim_ker": sec["dim_ker"],
                        "k_eff": sec["k_eff"],
                        "zero_pure_stabilizers": sec["rank_stab"] == 0,
                        "exact_d": exp_da,
                        "input_file": inp_rel,
                        "input_sha256": inp_sha,
                        "engine1_run": e1_en,
                        "engine2_py_run": py_en,
                    }
                else:
                    inp_rel = f"data/biased_noise_qldpc/inputs/{cid}_pure_{axis}_css.txt"
                    inp_path = ROOT.joinpath(inp_rel)
                    inp_sha = lib.sha256_bytes(inp_path.read_bytes())
                    e1_c = _run_engine1_css(str(engine1_bin), inp_path, exp_da, engine1_threads, 1, "Z", c_sha)
                    v_c = lib.validate_engine1_css_run(
                        e1_c,
                        css_view=sec,
                        input_sha256=inp_sha,
                        c_sha256=c_sha,
                        label=f"{cid}:pure_{axis}:css",
                        sides=("Z",),
                        expected_maxw=exp_da,
                    )
                    if v_c["exact_d"]["Z"] != exp_da:
                        raise ValueError(f"{cid}:pure_{axis} css d={v_c['exact_d']['Z']} != expected {exp_da}")
                    shx_p, shz_p, sgens_p = _write_exactb_files(tdir, sec, f"{cid}_pure_{axis}")
                    spar = lib.all_ones_in_rowspace(sec["hx_masks"], sec["n"])
                    for w_chk, exp_tok in ((exp_da - 1, "none"), (exp_da, "yes")):
                        exactb_runs.append(
                            _run_exactb_single(
                                str(exactb_bin),
                                shx_p,
                                shz_p,
                                sgens_p,
                                sec,
                                cid,
                                f"pure_{axis}",
                                "Z",
                                w_chk,
                                exp_tok,
                                spar,
                            )
                        )
                    biased_certs[axis] = {
                        "axis": axis,
                        "method": "css_exactb_dual",
                        "rank_check": sec["rank_check"],
                        "rank_stab": sec["rank_stab"],
                        "dim_ker": sec["dim_ker"],
                        "k_eff": sec["k_eff"],
                        "zero_pure_stabilizers": sec["rank_stab"] == 0,
                        "exact_d": exp_da,
                        "input_file": inp_rel,
                        "input_sha256": inp_sha,
                        "engine1_run": v_c["run"],
                        "engine2_py_run": None,
                    }

            dz_b = biased_certs["Z"]["exact_d"]
            dx_b = biased_certs["X"]["exact_d"]
            dy_b = biased_certs["Y"]["exact_d"]

            # Verify Griesmer bound when S_pure_P == {0} and Singleton bound always
            for axis, da in (("Z", dz_b), ("X", dx_b), ("Y", dy_b)):
                if da > code["singleton_pure_pauli_ub"]:
                    raise ValueError(f"{cid}:{axis} violated universal Singleton bound")
                if biased_certs[axis]["zero_pure_stabilizers"] and da > code["griesmer_classical_ub"]:
                    raise ValueError(f"{cid}:{axis} violated classical Griesmer bound")

            spec_clean: dict[str, Any] = {
                "construction": spec["construction"],
                "group_label": spec["group_label"],
                "deformation_label": spec["deformation_label"],
            }
            if spec["construction"] == "xzzx_torus":
                spec_clean["lx"] = int(spec["lx"])
                spec_clean["ly"] = int(spec["ly"])
            else:
                spec_clean["l"] = int(spec["l"])
                spec_clean["m"] = int(spec["m"])
                spec_clean["A_terms"] = spec["A_terms"]
                spec_clean["B_terms"] = spec["B_terms"]
                spec_clean["period_x"] = int(spec["period_x"])
                spec_clean["period_y"] = int(spec["period_y"])
                spec_clean["tile_L"] = spec["tile_L"]
                spec_clean["tile_R"] = spec["tile_R"]

            entry: dict[str, Any] = {
                "code_id": cid,
                "role": spec["role"],
                "source_ref": spec["source_ref"],
                "spec": spec_clean,
                "n": code["n"],
                "k": code["k"],
                "m_stabs": code["m_stabs"],
                "rank_s": code["rank_s"],
                "w_stab": code["w_stab"],
                "w_min": code["w_min"],
                "max_q_deg": code["max_q_deg"],
                "min_q_deg": code["min_q_deg"],
                "tanner_connected": code["tanner_connected"],
                "pure_pauli_dim_conserved": True,
                "singleton_pure_pauli_ub": code["singleton_pure_pauli_ub"],
                "griesmer_classical_ub": code["griesmer_classical_ub"],
                "exact_d_pauli": exp_dp,
                "exact_d_Z_bias": dz_b,
                "exact_d_X_bias": dx_b,
                "exact_d_Y_bias": dy_b,
                "kd2_over_n_str": lib.format_ratio_3dp(code["k"] * exp_dp * exp_dp, code["n"]),
                "v_inf_Z_str": lib.format_ratio_3dp(code["k"] * dz_b, code["n"]),
                "v_inf_X_str": lib.format_ratio_3dp(code["k"] * dx_b, code["n"]),
                "v_inf_Y_str": lib.format_ratio_3dp(code["k"] * dy_b, code["n"]),
                "bias_amp_Z_str": lib.format_ratio_2dp(dz_b, exp_dp),
                "griesmer_pct_Z_str": (
                    lib.format_pct_1dp(dz_b, code["griesmer_classical_ub"])
                    if biased_certs["Z"]["zero_pure_stabilizers"]
                    else "n/a"
                ),
                "unbiased_cert": unbiased_cert,
                "biased_certs": biased_certs,
            }
            entries.append(entry)
            print(
                f"Certified {cid:22s} [{spec['role']:15s}] w={code['w_stab']} "
                f"[[{code['n']:3d},{code['k']:2d},{exp_dp:2d}]] "
                f"(dZ,dX,dY)=({dz_b:2d},{dx_b:2d},{dy_b:2d}) v_inf^Z={entry['v_inf_Z_str']}"
            )

    summary = _compute_summary(entries, len(exactb_runs))
    frontier_obj = {
        "schema": FRONTIER_SCHEMA,
        "track": "qc-biased-noise-clifford-deformed-qldpc-frontier",
        "prior_art_pin_sha256": prior_art_sha,
        "prover_provenance": {
            "engine1_name": lib.ENGINE1_NAME,
            "engine1_source": "scripts/certify_biased_noise_qldpc_exact.c",
            "engine1_source_sha256": c_sha,
            "exactb_repo": lib.EXACTB_REPO,
            "exactb_commit": lib.EXACTB_COMMIT,
            "exactb_file": lib.EXACTB_FILE,
            "exactb_license": lib.EXACTB_LICENSE,
            "exactb_source_sha256": exactb_sha,
            "exactb_threads": 1,
        },
        "summary": summary,
        "codes": entries,
    }
    exactb_obj = {
        "schema": EXACTB_SCHEMA,
        "track": "qc-biased-noise-clifford-deformed-qldpc-frontier",
        "exactb_repo": lib.EXACTB_REPO,
        "exactb_commit": lib.EXACTB_COMMIT,
        "exactb_file": lib.EXACTB_FILE,
        "exactb_license": lib.EXACTB_LICENSE,
        "exactb_source_sha256": exactb_sha,
        "exactb_threads": 1,
        "total_runs": len(exactb_runs),
        "all_agree": all(r["agrees"] is True for r in exactb_runs),
        "runs": exactb_runs,
    }
    lib.write_strict_json_atomic(OUT_FRONTIER, frontier_obj)
    lib.write_strict_json_atomic(OUT_EXACTB, exactb_obj)
    print(
        f"Certification complete: {summary['total_codes']} codes "
        f"({summary['baseline_count']} baselines + {summary['ibm_hr_audit_count']} IBM H_R audits + "
        f"{summary['ibm_pure_h_count']} IBM pure-H + {summary['ibm_s3_frontier_count']} IBM S3 + "
        f"{summary['new_frontier_count']} new w=5,6), {summary['exactb_total_runs']} single-thread UBSan exactB runs agree 100%."
    )


# ==================== Complete Recursive Schema & Fail-Closed Verifier ====================


def _verify_prior_art_pin_schema(prior_art: Any) -> None:
    lib.check_exact_keys(prior_art, {"schema", "track", "sources"}, "prior_art_pin")
    if not lib.strict_json_equal(prior_art["schema"], PRIOR_ART_SCHEMA):
        raise ValueError("prior_art_pin: schema mismatch")
    if not lib.strict_json_equal(prior_art["track"], "qc-biased-noise-clifford-deformed-qldpc-frontier"):
        raise ValueError("prior_art_pin: track mismatch")
    sources = prior_art["sources"]
    if not isinstance(sources, list) or len(sources) < 1:
        raise ValueError("prior_art_pin: sources must be non-empty list")
    expected_pin = build_prior_art_pin()
    if not lib.strict_json_equal(prior_art, expected_pin):
        raise ValueError("prior_art_pin.json does not match exact canonical arXiv-verified prior-art pin")
    seen_ids: set[str] = set()
    for idx, src in enumerate(sources):
        lbl = f"prior_art_pin.sources[{idx}]"
        lib.check_exact_keys(
            src,
            {"id", "arxiv", "title", "authors", "venue", "published_date", "updated_date", "verified_from", "baseline_codes"},
            lbl,
        )
        for sf in ("id", "arxiv", "title", "venue", "published_date", "updated_date", "verified_from"):
            if not isinstance(src[sf], str) or not src[sf]:
                raise ValueError(f"{lbl}.{sf}: must be non-empty string")
        if src["id"] in seen_ids:
            raise ValueError(f"{lbl}: duplicate source id {src['id']!r}")
        seen_ids.add(src["id"])
        if not isinstance(src["authors"], list) or len(src["authors"]) < 1 or not all(
            isinstance(a, str) and bool(a) for a in src["authors"]
        ):
            raise ValueError(f"{lbl}.authors: must be non-empty list of strings")
        bcodes = src["baseline_codes"]
        if not isinstance(bcodes, list):
            raise ValueError(f"{lbl}.baseline_codes: must be list")
        for bi, bc in enumerate(bcodes):
            bl = f"{lbl}.baseline_codes[{bi}]"
            if not isinstance(bc, dict):
                raise ValueError(f"{bl}: expected object")
            allowed_bc_keys = {"name", "n", "k", "d_pauli", "d_pauli_ub", "d_Z_bias", "d_X_bias", "w_stab", "certified_in_track", "note"}
            if not set(bc.keys()).issubset(allowed_bc_keys) or not {"name", "n", "k", "w_stab", "certified_in_track"}.issubset(set(bc.keys())):
                raise ValueError(f"{bl}: invalid baseline_code keys {sorted(bc.keys())}")
            if not isinstance(bc["name"], str) or not bc["name"]:
                raise ValueError(f"{bl}.name: invalid")
            if not isinstance(bc["certified_in_track"], bool):
                raise ValueError(f"{bl}.certified_in_track: must be bool")
            for intf in ("n", "k", "w_stab", "d_pauli", "d_pauli_ub", "d_Z_bias", "d_X_bias"):
                if intf in bc and (not lib.is_strict_int(bc[intf]) or bc[intf] < 1):
                    raise ValueError(f"{bl}.{intf}: must be positive int")
            if "note" in bc and (not isinstance(bc["note"], str) or not bc["note"]):
                raise ValueError(f"{bl}.note: must be non-empty string")


def verify_bundle(data_dir: Path | None = None, c_source_path: Path | None = None) -> dict[str, Any]:
    """Fail-closed offline verification of the entire Biased-Noise Clifford-Deformed qLDPC certification bundle."""
    ddir = data_dir if data_dir is not None else DATA_DIR
    c_src = c_source_path if c_source_path is not None else C_ENGINE1_SOURCE
    prior_path = ddir.joinpath("prior_art_pin.json")
    frontier_path = ddir.joinpath("biased_noise_qldpc_certified_frontier.json")
    exactb_path = ddir.joinpath("crosscheck_exactB.json")
    inputs_dir = ddir.joinpath("inputs")

    # 1. Verify pinned Engine 1 C11 source SHA-256 BEFORE anything else
    lib.reject_symlink_path(c_src)
    c_sha = lib.sha256_bytes(c_src.read_bytes())
    if c_sha != lib.ENGINE1_EXPECTED_SHA256:
        raise ValueError(f"Engine 1 SHA-256 mismatch: {c_sha} != {lib.ENGINE1_EXPECTED_SHA256}")

    # 2. Strict JSON load + complete recursive schema verification on prior_art_pin.json
    prior_art = lib.read_strict_json(prior_path)
    _verify_prior_art_pin_schema(prior_art)
    prior_sha = lib.sha256_bytes(prior_path.read_bytes())

    # 3. Strict JSON load + top-level schema verification on frontier and crosscheck_exactB
    frontier = lib.read_strict_json(frontier_path)
    exactb_doc = lib.read_strict_json(exactb_path)

    lib.check_exact_keys(
        frontier,
        {"schema", "track", "prior_art_pin_sha256", "prover_provenance", "summary", "codes"},
        "frontier",
    )
    if not lib.strict_json_equal(frontier["schema"], FRONTIER_SCHEMA):
        raise ValueError("frontier: schema mismatch")
    if not lib.strict_json_equal(frontier["track"], "qc-biased-noise-clifford-deformed-qldpc-frontier"):
        raise ValueError("frontier: track mismatch")
    if not lib.strict_json_equal(frontier["prior_art_pin_sha256"], prior_sha):
        raise ValueError("frontier: prior_art_pin_sha256 mismatch")

    exp_prov = {
        "engine1_name": lib.ENGINE1_NAME,
        "engine1_source": "scripts/certify_biased_noise_qldpc_exact.c",
        "engine1_source_sha256": lib.ENGINE1_EXPECTED_SHA256,
        "exactb_repo": lib.EXACTB_REPO,
        "exactb_commit": lib.EXACTB_COMMIT,
        "exactb_file": lib.EXACTB_FILE,
        "exactb_license": lib.EXACTB_LICENSE,
        "exactb_source_sha256": lib.EXACTB_EXPECTED_SHA256,
        "exactb_threads": 1,
    }
    if not lib.strict_json_equal(frontier["prover_provenance"], exp_prov):
        raise ValueError("frontier: prover_provenance mismatch")

    lib.check_exact_keys(
        exactb_doc,
        {
            "schema",
            "track",
            "exactb_repo",
            "exactb_commit",
            "exactb_file",
            "exactb_license",
            "exactb_source_sha256",
            "exactb_threads",
            "total_runs",
            "all_agree",
            "runs",
        },
        "crosscheck_exactB",
    )
    for fld, exp_v in (
        ("schema", EXACTB_SCHEMA),
        ("track", "qc-biased-noise-clifford-deformed-qldpc-frontier"),
        ("exactb_repo", lib.EXACTB_REPO),
        ("exactb_commit", lib.EXACTB_COMMIT),
        ("exactb_file", lib.EXACTB_FILE),
        ("exactb_license", lib.EXACTB_LICENSE),
        ("exactb_source_sha256", lib.EXACTB_EXPECTED_SHA256),
        ("exactb_threads", 1),
        ("all_agree", True),
    ):
        if not lib.strict_json_equal(exactb_doc[fld], exp_v):
            raise ValueError(f"crosscheck_exactB.{fld}: mismatch")
    xb_runs = exactb_doc["runs"]
    if not isinstance(xb_runs, list) or not lib.strict_json_equal(exactb_doc["total_runs"], len(xb_runs)):
        raise ValueError("crosscheck_exactB: runs/total_runs mismatch")

    # Index exactB runs by (code_id, target, side, W) ensuring uniqueness
    xb_by_key: dict[tuple[str, str, str, int], dict[str, Any]] = {}
    for ri, r in enumerate(xb_runs):
        if not isinstance(r, dict):
            raise ValueError(f"crosscheck_exactB.runs[{ri}]: not object")
        for kf in ("code_id", "target", "side"):
            if not isinstance(r.get(kf), str):
                raise ValueError(f"crosscheck_exactB.runs[{ri}].{kf}: not string")
        if not lib.is_strict_int(r.get("W")):
            raise ValueError(f"crosscheck_exactB.runs[{ri}].W: not strict int")
        key = (r["code_id"], r["target"], r["side"], r["W"])
        if key in xb_by_key:
            raise ValueError(f"crosscheck_exactB: duplicate run key {key}")
        xb_by_key[key] = r

    # 4. Verify every code entry from scratch against canonical specs, raw .txt inputs, and live replays
    specs = get_code_specs()
    entries = frontier["codes"]
    if not isinstance(entries, list) or len(entries) != len(specs):
        raise ValueError(f"frontier.codes count mismatch ({len(entries) if isinstance(entries, list) else -1} != {len(specs)})")

    expected_xb_keys: set[tuple[str, str, str, int]] = set()
    expected_input_names: set[str] = set()

    entry_req_keys = {
        "code_id",
        "role",
        "source_ref",
        "spec",
        "n",
        "k",
        "m_stabs",
        "rank_s",
        "w_stab",
        "w_min",
        "max_q_deg",
        "min_q_deg",
        "tanner_connected",
        "pure_pauli_dim_conserved",
        "singleton_pure_pauli_ub",
        "griesmer_classical_ub",
        "exact_d_pauli",
        "exact_d_Z_bias",
        "exact_d_X_bias",
        "exact_d_Y_bias",
        "kd2_over_n_str",
        "v_inf_Z_str",
        "v_inf_X_str",
        "v_inf_Y_str",
        "bias_amp_Z_str",
        "griesmer_pct_Z_str",
        "unbiased_cert",
        "biased_certs",
    }

    for spec, entry in zip(specs, entries):
        cid = spec["code_id"]
        lib.check_exact_keys(entry, entry_req_keys, f"code:{cid}")
        if not lib.strict_json_equal(entry["code_id"], cid):
            raise ValueError(f"code order/id mismatch: {entry['code_id']!r} != {cid!r}")
        if entry["role"] not in ALLOWED_ROLES or not lib.strict_json_equal(entry["role"], spec["role"]):
            raise ValueError(f"{cid}: role mismatch")
        if not lib.strict_json_equal(entry["source_ref"], spec["source_ref"]):
            raise ValueError(f"{cid}: source_ref mismatch")

        # Verify spec exact match
        exp_spec: dict[str, Any] = {
            "construction": spec["construction"],
            "group_label": spec["group_label"],
            "deformation_label": spec["deformation_label"],
        }
        if spec["construction"] == "xzzx_torus":
            exp_spec["lx"] = int(spec["lx"])
            exp_spec["ly"] = int(spec["ly"])
        else:
            exp_spec["l"] = int(spec["l"])
            exp_spec["m"] = int(spec["m"])
            exp_spec["A_terms"] = spec["A_terms"]
            exp_spec["B_terms"] = spec["B_terms"]
            exp_spec["period_x"] = int(spec["period_x"])
            exp_spec["period_y"] = int(spec["period_y"])
            exp_spec["tile_L"] = spec["tile_L"]
            exp_spec["tile_R"] = spec["tile_R"]
        if not lib.strict_json_equal(entry["spec"], exp_spec):
            raise ValueError(f"{cid}: spec mismatch")

        # Reconstruct code & all 3 pure-Pauli sectors from scratch over GF(2)
        code = lib.build_code_from_spec(spec)
        exp_inputs = _expected_inputs_for_code(spec, code)
        input_shas: dict[str, str] = {}
        for rel, exp_txt in exp_inputs.items():
            fname = Path(rel).name
            expected_input_names.add(fname)
            fp = inputs_dir.joinpath(fname)
            lib.reject_symlink_path(fp)
            raw = fp.read_bytes()
            if raw != exp_txt.encode("ascii"):
                raise ValueError(f"{cid}: raw input bytes mismatch on {fname}")
            input_shas[rel] = lib.sha256_bytes(raw)

        for fld, exp_v in (
            ("n", code["n"]),
            ("k", code["k"]),
            ("m_stabs", code["m_stabs"]),
            ("rank_s", code["rank_s"]),
            ("w_stab", code["w_stab"]),
            ("w_min", code["w_min"]),
            ("max_q_deg", code["max_q_deg"]),
            ("min_q_deg", code["min_q_deg"]),
            ("tanner_connected", code["tanner_connected"]),
            ("pure_pauli_dim_conserved", True),
            ("singleton_pure_pauli_ub", code["singleton_pure_pauli_ub"]),
            ("griesmer_classical_ub", code["griesmer_classical_ub"]),
        ):
            if not lib.strict_json_equal(entry[fld], exp_v):
                raise ValueError(f"{cid}: field {fld} mismatch")

        # Verify unbiased full Pauli distance certification
        uc = entry["unbiased_cert"]
        lib.check_exact_keys(
            uc,
            {"method", "input_file", "input_sha256", "engine1_runs", "engine2_py_runs", "exact_d_pauli", "exact_d_X_css", "exact_d_Z_css"},
            f"{cid}:unbiased_cert",
        )
        exp_dp = int(spec["expected_d_pauli"])
        if not lib.strict_json_equal(entry["exact_d_pauli"], exp_dp) or not lib.strict_json_equal(uc["exact_d_pauli"], exp_dp):
            raise ValueError(f"{cid}: exact_d_pauli mismatch")

        if code["construction"] == "xzzx_torus":
            pauli_rel = f"data/biased_noise_qldpc/inputs/{cid}_pauli.txt"
            if (
                not lib.strict_json_equal(uc["method"], "pauli_mitm_dual")
                or not lib.strict_json_equal(uc["input_file"], pauli_rel)
                or not lib.strict_json_equal(uc["input_sha256"], input_shas[pauli_rel])
                or uc["exact_d_X_css"] is not None
                or uc["exact_d_Z_css"] is not None
            ):
                raise ValueError(f"{cid}: unbiased pauli_mitm_dual metadata mismatch")
            e1_runs = uc["engine1_runs"]
            py_runs = uc["engine2_py_runs"]
            if not isinstance(e1_runs, list) or len(e1_runs) != 2 or not isinstance(py_runs, list) or len(py_runs) != 2:
                raise ValueError(f"{cid}: pauli_mitm_dual requires 2 engine1 runs and 2 engine2_py runs")
            lib.validate_engine1_pauli_run(
                e1_runs[0],
                code=code,
                input_sha256=input_shas[pauli_rel],
                c_sha256=c_sha,
                expected_maxw=exp_dp - 1,
                expected_found=False,
                expected_d=exp_dp,
                label=f"{cid}:pauli:neg",
            )
            lib.validate_engine1_pauli_run(
                e1_runs[1],
                code=code,
                input_sha256=input_shas[pauli_rel],
                c_sha256=c_sha,
                expected_maxw=exp_dp,
                expected_found=True,
                expected_d=exp_dp,
                label=f"{cid}:pauli:pos",
            )
            # Live exact replay of independent Python MITM prover!
            live_neg = lib.exact_pauli_mitm_independent_py(code["sx_masks"], code["sz_masks"], code["n"], exp_dp - 1)
            live_pos = lib.exact_pauli_mitm_independent_py(code["sx_masks"], code["sz_masks"], code["n"], exp_dp)
            if not lib.strict_json_equal(py_runs[0], live_neg) or not lib.strict_json_equal(py_runs[1], live_pos):
                raise ValueError(f"{cid}: engine2_py_runs failed live exact Pauli MITM replay")
        else:
            css_base = code["css_base"]
            if css_base is None:
                raise ValueError(f"{cid}: missing css_base")
            css_rel = f"data/biased_noise_qldpc/inputs/{cid}_css.txt"
            if (
                not lib.strict_json_equal(uc["method"], "css_exactb_dual")
                or not lib.strict_json_equal(uc["input_file"], css_rel)
                or not lib.strict_json_equal(uc["input_sha256"], input_shas[css_rel])
                or not lib.strict_json_equal(uc["engine2_py_runs"], [])
            ):
                raise ValueError(f"{cid}: unbiased css_exactb_dual metadata mismatch")
            e1_runs = uc["engine1_runs"]
            exp_e1_cnt = 2 if spec.get("sym0_check") else 1
            if not isinstance(e1_runs, list) or len(e1_runs) != exp_e1_cnt:
                raise ValueError(f"{cid}: unexpected unbiased engine1_runs count")
            c_maxw = int(spec["css_maxw"])
            v0 = lib.validate_engine1_css_run(
                e1_runs[0],
                css_view=css_base,
                input_sha256=input_shas[css_rel],
                c_sha256=c_sha,
                label=f"{cid}:css:sym1",
                sides=("Z", "X"),
                expected_maxw=c_maxw,
            )
            if not lib.strict_json_equal(e1_runs[0]["sym_mode"], 1):
                raise ValueError(f"{cid}: primary css run must have sym_mode=1")
            if spec.get("sym0_check"):
                v1 = lib.validate_engine1_css_run(
                    e1_runs[1],
                    css_view=css_base,
                    input_sha256=input_shas[css_rel],
                    c_sha256=c_sha,
                    label=f"{cid}:css:sym0",
                    sides=("Z", "X"),
                    expected_maxw=c_maxw,
                )
                if not lib.strict_json_equal(e1_runs[1]["sym_mode"], 0):
                    raise ValueError(f"{cid}: secondary css run must have sym_mode=0")
                if not lib.strict_json_equal(v1["exact_d"], v0["exact_d"]):
                    raise ValueError(f"{cid}: sym_mode=0 vs sym_mode=1 disagreement")
            dz_css = v0["exact_d"]["Z"]
            dx_css = v0["exact_d"]["X"]
            if (
                not lib.strict_json_equal(uc["exact_d_Z_css"], dz_css)
                or not lib.strict_json_equal(uc["exact_d_X_css"], dx_css)
                or min(dz_css, dx_css) != exp_dp
            ):
                raise ValueError(f"{cid}: CSS distance mismatch")
            par_z = lib.all_ones_in_rowspace(css_base["hx_masks"], css_base["n"])
            par_x = lib.all_ones_in_rowspace(css_base["hz_masks"], css_base["n"])
            for side, d_side, parity in (("Z", dz_css, par_z), ("X", dx_css, par_x)):
                for w_chk, exp_tok in ((d_side - 1, "none"), (d_side, "yes")):
                    key = (cid, "unbiased_css", side, w_chk)
                    if key not in xb_by_key:
                        raise ValueError(f"{cid}: missing exactB run {key}")
                    expected_xb_keys.add(key)
                    lib.validate_exactb_run(
                        xb_by_key[key],
                        css_view=css_base,
                        code_id=cid,
                        target="unbiased_css",
                        side=side,
                        expected_w=w_chk,
                        expected=exp_tok,
                        parity=parity,
                    )

        # Verify ALL 3 pure-Pauli biased-noise sectors (Z, X, Y)
        bcs = entry["biased_certs"]
        lib.check_exact_keys(bcs, {"Z", "X", "Y"}, f"{cid}:biased_certs")
        bc_req = {
            "axis",
            "method",
            "rank_check",
            "rank_stab",
            "dim_ker",
            "k_eff",
            "zero_pure_stabilizers",
            "exact_d",
            "input_file",
            "input_sha256",
            "engine1_run",
            "engine2_py_run",
        }
        for axis in ("Z", "X", "Y"):
            bc = bcs[axis]
            sec = code["sectors"][axis]
            exp_da = int(spec[f"expected_d_{axis}"])
            lib.check_exact_keys(bc, bc_req, f"{cid}:biased_certs:{axis}")
            if not lib.strict_json_equal(entry[f"exact_d_{axis}_bias"], exp_da):
                raise ValueError(f"{cid}: exact_d_{axis}_bias mismatch")
            for fld, exp_v in (
                ("axis", axis),
                ("rank_check", sec["rank_check"]),
                ("rank_stab", sec["rank_stab"]),
                ("dim_ker", sec["dim_ker"]),
                ("k_eff", sec["k_eff"]),
                ("zero_pure_stabilizers", sec["rank_stab"] == 0),
                ("exact_d", exp_da),
            ):
                if not lib.strict_json_equal(bc[fld], exp_v):
                    raise ValueError(f"{cid}:biased_certs:{axis}.{fld} mismatch")

            if _sector_uses_enum(sec):
                inp_rel = f"data/biased_noise_qldpc/inputs/{cid}_pure_{axis}_enum.txt"
                bonus_xb = _sector_bonus_exactb(sec, exp_da)
                exp_method = "enum_dual_plus_exactb" if bonus_xb else "enum_dual"
                if (
                    not lib.strict_json_equal(bc["method"], exp_method)
                    or not lib.strict_json_equal(bc["input_file"], inp_rel)
                    or not lib.strict_json_equal(bc["input_sha256"], input_shas[inp_rel])
                ):
                    raise ValueError(f"{cid}:pure_{axis} enum metadata mismatch")
                lib.validate_engine1_enum_run(
                    bc["engine1_run"],
                    sector=sec,
                    input_sha256=input_shas[inp_rel],
                    c_sha256=c_sha,
                    label=f"{cid}:pure_{axis}:enum",
                )
                # Live exact replay of independent Python reverse-pivot quotient enumerator!
                live_py = lib.exact_enum_independent_py(sec["hx_masks"], sec["hz_masks"], sec["n"])
                if not lib.strict_json_equal(bc["engine2_py_run"], live_py):
                    raise ValueError(f"{cid}:pure_{axis} engine2_py_run failed live exact enum replay")
                if (
                    not lib.strict_json_equal(bc["engine1_run"]["min_weight"], live_py["min_weight"])
                    or not lib.strict_json_equal(bc["engine1_run"]["min_weight_count"], live_py["min_weight_count"])
                    or not lib.strict_json_equal(bc["engine1_run"]["min_weight"], exp_da)
                ):
                    raise ValueError(f"{cid}:pure_{axis} Engine 1 vs Engine 2 enum disagreement")
                if bonus_xb:
                    spar = lib.all_ones_in_rowspace(sec["hx_masks"], sec["n"])
                    for w_chk, exp_tok in ((exp_da - 1, "none"), (exp_da, "yes")):
                        key = (cid, f"pure_{axis}", "Z", w_chk)
                        if key not in xb_by_key:
                            raise ValueError(f"{cid}: missing bonus exactB run {key}")
                        expected_xb_keys.add(key)
                        lib.validate_exactb_run(
                            xb_by_key[key],
                            css_view=sec,
                            code_id=cid,
                            target=f"pure_{axis}",
                            side="Z",
                            expected_w=w_chk,
                            expected=exp_tok,
                            parity=spar,
                        )
            else:
                inp_rel = f"data/biased_noise_qldpc/inputs/{cid}_pure_{axis}_css.txt"
                if (
                    not lib.strict_json_equal(bc["method"], "css_exactb_dual")
                    or not lib.strict_json_equal(bc["input_file"], inp_rel)
                    or not lib.strict_json_equal(bc["input_sha256"], input_shas[inp_rel])
                    or bc["engine2_py_run"] is not None
                ):
                    raise ValueError(f"{cid}:pure_{axis} css metadata mismatch")
                vc = lib.validate_engine1_css_run(
                    bc["engine1_run"],
                    css_view=sec,
                    input_sha256=input_shas[inp_rel],
                    c_sha256=c_sha,
                    label=f"{cid}:pure_{axis}:css",
                    sides=("Z",),
                    expected_maxw=exp_da,
                )
                if not lib.strict_json_equal(vc["exact_d"]["Z"], exp_da):
                    raise ValueError(f"{cid}:pure_{axis} Engine 1 css distance mismatch")
                spar = lib.all_ones_in_rowspace(sec["hx_masks"], sec["n"])
                for w_chk, exp_tok in ((exp_da - 1, "none"), (exp_da, "yes")):
                    key = (cid, f"pure_{axis}", "Z", w_chk)
                    if key not in xb_by_key:
                        raise ValueError(f"{cid}: missing exactB run {key}")
                    expected_xb_keys.add(key)
                    lib.validate_exactb_run(
                        xb_by_key[key],
                        css_view=sec,
                        code_id=cid,
                        target=f"pure_{axis}",
                        side="Z",
                        expected_w=w_chk,
                        expected=exp_tok,
                        parity=spar,
                    )

        # Verify all derived rational ratio strings using exact integer arithmetic
        dz_b = entry["exact_d_Z_bias"]
        dx_b = entry["exact_d_X_bias"]
        dy_b = entry["exact_d_Y_bias"]
        exp_ratios = {
            "kd2_over_n_str": lib.format_ratio_3dp(code["k"] * exp_dp * exp_dp, code["n"]),
            "v_inf_Z_str": lib.format_ratio_3dp(code["k"] * dz_b, code["n"]),
            "v_inf_X_str": lib.format_ratio_3dp(code["k"] * dx_b, code["n"]),
            "v_inf_Y_str": lib.format_ratio_3dp(code["k"] * dy_b, code["n"]),
            "bias_amp_Z_str": lib.format_ratio_2dp(dz_b, exp_dp),
            "griesmer_pct_Z_str": (
                lib.format_pct_1dp(dz_b, code["griesmer_classical_ub"])
                if bcs["Z"]["zero_pure_stabilizers"]
                else "n/a"
            ),
        }
        for rf, rv in exp_ratios.items():
            if not lib.strict_json_equal(entry[rf], rv):
                raise ValueError(f"{cid}: ratio {rf} mismatch ({entry[rf]!r} != {rv!r})")

    # 5. Ensure zero extra or missing exactB runs and zero extra input files
    if set(xb_by_key.keys()) != expected_xb_keys:
        raise ValueError(
            f"crosscheck_exactB run-set mismatch: extra={len(set(xb_by_key.keys()) - expected_xb_keys)}, "
            f"missing={len(expected_xb_keys - set(xb_by_key.keys()))}"
        )
    actual_inputs = {p.name for p in inputs_dir.glob("*.txt")}
    if actual_inputs != expected_input_names:
        raise ValueError("inputs/ directory contains unexpected or missing .txt files")

    # 6. Exact summary verification via strict_json_equal
    exp_summary = _compute_summary(entries, len(xb_runs))
    if not lib.strict_json_equal(frontier["summary"], exp_summary):
        raise ValueError("frontier.summary mismatch against recomputed exact summary")

    return frontier


def main() -> int:
    parser = argparse.ArgumentParser(description="Biased-Noise Clifford-Deformed qLDPC Frontier Certifier & Verifier")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build", help="Generate prior_art_pin.json and canonical Engine 1 inputs")
    p_cert = sub.add_parser("certify", help="Run full dual-prover exact certification")
    p_cert.add_argument("--exactb-source", type=Path, required=True, help="Path to unmodified pinned exactB.c")
    p_cert.add_argument("--engine1-threads", type=int, default=2, help="Thread count for Engine 1 CSS runs")
    p_ver = sub.add_parser("verify", help="Run fail-closed offline verification")
    p_ver.add_argument("--data-dir", type=Path, default=None, help="Optional bundle data directory override")
    p_ver.add_argument("--c-source", type=Path, default=None, help="Optional Engine 1 C source override")
    args = parser.parse_args()

    if args.cmd == "build":
        cmd_build()
        return 0
    if args.cmd == "certify":
        cmd_certify(args.exactb_source, args.engine1_threads)
        return 0
    if args.cmd == "verify":
        frontier = verify_bundle(data_dir=args.data_dir, c_source_path=args.c_source)
        s = frontier["summary"]
        print(
            f"VERIFIED OK: {s['total_codes']} codes "
            f"({s['baseline_count']} baselines, {s['ibm_hr_audit_count']} IBM H_R audits, "
            f"{s['ibm_pure_h_count']} IBM pure-H, {s['ibm_s3_frontier_count']} IBM S3, "
            f"{s['new_frontier_count']} new w=5,6), "
            f"s3_nondom={s['s3_frontier_mutually_nondominated_5tuple']}, "
            f"exactB={s['exactb_total_runs']}/{s['exactb_total_runs']} agree."
        )
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
