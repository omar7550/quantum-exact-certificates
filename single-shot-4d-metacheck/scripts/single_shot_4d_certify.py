"""Build, dual-prover certify, and fail-closed verify the Single-Shot 4D Quadcycle &
5-Term Abelian Chain-Complex CSS qLDPC Frontier.

Zero floating-point arithmetic, zero ``assert`` statements, strict JSON I/O,
source-staged compilation (zero TOCTOU), and end-to-end exact verification of:
  - Step 0 live arXiv-verified prior-art pin (data/single_shot_4d_metacheck/prior_art_pin.json)
  - Canonical Engine 1 inputs (data/single_shot_4d_metacheck/inputs/*.txt)
  - Dual-prover exact homological distance certification across BOTH data (d_Z, d_X)
    AND metachecks (d_MX^hom, d_MZ^hom) whenever beta_1 > 0 or beta_3 > 0:
      * Engine 1: hardened ISO C11 + UBSan prover (scripts/certify_single_shot_4d_exact.c)
      * Engine 2: pinned unmodified single-threaded exactB.c + UBSan
  - Exact metacheck-exactness rank proofs (rank(M_X)+rank(H_X)=|C_1|, rank(M_Z)+rank(H_Z)=|C_3|)
    for beta_1 = beta_3 = 0 codes (Surface4D_33 and SS4D_Exact_231_K7_D7)
  - Exact irreducible low-weight syndrome-confinement profiles (w = 1, 2, 3)
  - Exact fold-transversal ZX-duality U_H(tau_0) and depth-1 Z4-phase logical CZ gates
  - Exact 4D Lee-sphere minimum-n proof for connected w_stab = 6 codes with d_M^hom >= 5.

Usage:
  uv run --python 3.12 python scripts/single_shot_4d_certify.py build
  uv run --python 3.12 python scripts/single_shot_4d_certify.py certify \\
      --exactb-source /path/to/exactB.c --engine1-threads 2
  uv run --python 3.12 python scripts/single_shot_4d_certify.py verify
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

from scripts import single_shot_4d_lib as lib

DATA_DIR = ROOT / "data" / "single_shot_4d_metacheck"
INPUTS_DIR = DATA_DIR / "inputs"
PRIOR_ART_PATH = DATA_DIR / "prior_art_pin.json"
OUT_FRONTIER = DATA_DIR / "single_shot_4d_certified_frontier.json"
OUT_EXACTB = DATA_DIR / "crosscheck_exactB.json"
C_ENGINE1_SOURCE = ROOT / "scripts" / "certify_single_shot_4d_exact.c"
LIB_SOURCE = ROOT / "scripts" / "single_shot_4d_lib.py"
CERTIFY_SOURCE = ROOT / "scripts" / "single_shot_4d_certify.py"

FRONTIER_SCHEMA = "qc-lab/single-shot-4d-metacheck-frontier/v1"
EXACTB_SCHEMA = "qc-lab/single-shot-4d-exactB-crosscheck/v1"
PRIOR_ART_SCHEMA = "qc-lab/single-shot-4d-prior-art/v1"

META_EXACT_TOKEN = "exact_no_nontrivial_syndrome_cycles"
META_NONE_TOKEN = "none_one_sided"


def build_prior_art_pin() -> dict[str, Any]:
    """Live arXiv API and primary LaTeX-verified prior-art pin for 4D single-shot metacheck qLDPC codes."""
    return {
        "schema": PRIOR_ART_SCHEMA,
        "track": "qc-single-shot-4d-metacheck-frontier",
        "sources": [
            {
                "id": "dennis_jmp_2002",
                "arxiv": "quant-ph/0110143v1",
                "title": "Topological quantum memory",
                "authors": ["Eric Dennis", "Alexei Kitaev", "Andrew Landahl", "John Preskill"],
                "venue": "J. Math. Phys. 43, 4452-4505 (2002)",
                "published_date": "2001-10-24",
                "updated_date": "2001-10-24",
                "verified_from": "arXiv API metadata & classical 3D/4D Toric cellular chain complexes",
                "baseline_codes": [
                    {
                        "name": "Toric4D_L2",
                        "n": 96,
                        "k": 6,
                        "d_X": 4,
                        "d_Z": 4,
                        "w_stab": 6,
                        "w_meta": 8,
                        "d_MX_hom": 2,
                        "d_MZ_hom": 2,
                        "certified_in_track": True,
                    },
                    {
                        "name": "Toric4D_L3",
                        "n": 486,
                        "k": 6,
                        "d_X": 9,
                        "d_Z": 9,
                        "w_stab": 6,
                        "w_meta": 8,
                        "d_MX_hom": 3,
                        "d_MZ_hom": 3,
                        "certified_in_track": False,
                        "note": "Reference comparison above our n <= 288 compact certification window.",
                    },
                    {
                        "name": "Toric3D_L3",
                        "n": 81,
                        "k": 3,
                        "d_X": 9,
                        "d_Z": 3,
                        "w_X": 6,
                        "w_Z": 4,
                        "w_MZ": 6,
                        "d_MZ_hom": 3,
                        "one_sided": True,
                        "certified_in_track": True,
                    },
                ],
            },
            {
                "id": "campbell_qst_2019",
                "arxiv": "1805.09271v6",
                "title": "A theory of single-shot error correction for adversarial noise",
                "authors": ["Earl T. Campbell"],
                "venue": "Quantum Science and Technology 4, 025006 (2019)",
                "published_date": "2018-05-23",
                "updated_date": "2019-01-30",
                "verified_from": "arXiv API metadata",
            },
            {
                "id": "quintavalle_prxq_2021",
                "arxiv": "2009.11790v2",
                "title": "Single-shot error correction of three-dimensional homological product codes",
                "authors": ["Armanda O. Quintavalle", "Michael Vasmer", "Joschka Roffe", "Earl T. Campbell"],
                "venue": "PRX Quantum 2, 020340 (2021)",
                "published_date": "2020-09-24",
                "updated_date": "2020-12-16",
                "verified_from": "arXiv API metadata",
            },
            {
                "id": "higgott_breuckmann_prxq_2023",
                "arxiv": "2206.03122v2",
                "title": "Improved single-shot decoding of higher dimensional hypergraph product codes",
                "authors": ["Oscar Higgott", "Nikolas P. Breuckmann"],
                "venue": "PRX Quantum 4, 020332 (2023)",
                "published_date": "2022-06-07",
                "updated_date": "2023-06-27",
                "verified_from": "arXiv API metadata & e-print main.tex",
            },
            {
                "id": "gu_cmp_2024",
                "arxiv": "2306.12470v2",
                "title": "Single-shot decoding of good quantum LDPC codes",
                "authors": [
                    "Shouzhen Gu",
                    "Eugene Tang",
                    "Libor Caha",
                    "Shin Ho Choe",
                    "Zhiyang He",
                    "Aleksander Kubica",
                ],
                "venue": "Commun. Math. Phys. 405, 85 (2024)",
                "published_date": "2023-06-21",
                "updated_date": "2024-04-11",
                "verified_from": "arXiv API metadata",
            },
            {
                "id": "lin_pryadko_2023",
                "arxiv": "2306.16400v1",
                "title": "Quantum two-block group algebra codes",
                "authors": ["Hsiang-Ku Lin", "Leonid P. Pryadko"],
                "venue": "arXiv:2306.16400v1 (2023)",
                "published_date": "2023-06-28",
                "updated_date": "2023-06-28",
                "verified_from": "arXiv API metadata (2BGA precursor to AMC codes arXiv:2506.16910v3)",
            },
            {
                "id": "scruby_hillmann_roffe_2026",
                "arxiv": "2406.14445v2",
                "title": "High-threshold, low-overhead and single-shot decodable fault-tolerant quantum memory",
                "authors": ["Thomas R. Scruby", "Timo Hillmann", "Joschka Roffe"],
                "venue": "PRX Quantum 7, 020310 (2026)",
                "published_date": "2024-06-20",
                "updated_date": "2026-04-20",
                "verified_from": "arXiv API metadata & e-print source",
            },
            {
                "id": "berthusen_pra_2024",
                "arxiv": "2408.08865v2",
                "title": "Experiments with the 4D Surface Code on a QCCD Quantum Computer",
                "authors": [
                    "Noah Berthusen",
                    "Joan Dreiling",
                    "Cameron Foltz",
                    "John P. Gaebler",
                    "Thomas M. Gatterman",
                    "Dan Gresh",
                    "Nathan Hewitt",
                    "Michael Mills",
                    "Steven A. Moses",
                    "Brian Neyenhuis",
                    "Peter Siegfried",
                    "David Hayes",
                ],
                "venue": "Phys. Rev. A 110, 062413 (2024)",
                "published_date": "2024-08-16",
                "updated_date": "2024-12-09",
                "verified_from": "arXiv API metadata & exact 4D hypergraph product [[33, 1, (4, 4)]]",
                "baseline_codes": [
                    {
                        "name": "Surface4D_33",
                        "n": 33,
                        "k": 1,
                        "d_X": 4,
                        "d_Z": 4,
                        "w_stab": 5,
                        "w_meta": 6,
                        "betti": [0, 0, 1, 0, 0],
                        "metacheck_exact": True,
                        "certified_in_track": True,
                    }
                ],
            },
            {
                "id": "lin_lim_kovalev_pryadko_2025",
                "arxiv": "2506.16910v3",
                "title": "Abelian multi-cycle codes for single-shot error correction",
                "authors": ["Hsiang-Ku Lin", "Pak Kau Lim", "Alexey A. Kovalev", "Leonid P. Pryadko"],
                "venue": "arXiv:2506.16910v3 (2025/2026)",
                "published_date": "2025-06-20",
                "updated_date": "2026-03-16",
                "verified_from": "arXiv e-print amc-028.tex Table 1 (tab:toric-2222)",
                "table1_codes": [
                    {"name": "AMC2_42", "ell": 7, "n": 42, "k": 6, "d": 4, "w_stab": 6, "certified_in_track": False},
                    {"name": "AMC2_66", "ell": 11, "n": 66, "k": 6, "d": 6, "w_stab": 6, "certified_in_track": False},
                    {"name": "AMC2_84", "ell": 14, "n": 84, "k": 6, "d": 7, "w_stab": 6, "certified_in_track": False},
                    {"name": "AMC2_96", "ell": 16, "n": 96, "k": 6, "d": 8, "w_stab": 6, "certified_in_track": False},
                    {
                        "name": "AMC2_108",
                        "ell": 18,
                        "n": 108,
                        "k": 6,
                        "d": 9,
                        "w_stab": 6,
                        "d_M_hom_certified": 4,
                        "certified_in_track": True,
                    },
                    {"name": "AMC2_150", "ell": 25, "n": 150, "k": 6, "d": 10, "w_stab": 6, "certified_in_track": False},
                    {"name": "AMC2_168", "ell": 28, "n": 168, "k": 6, "d": 11, "w_stab": 6, "certified_in_track": False},
                    {
                        "name": "AMC2_180",
                        "ell": 30,
                        "n": 180,
                        "k": 6,
                        "d": 12,
                        "w_stab": 6,
                        "d_M_hom_certified": 4,
                        "certified_in_track": True,
                    },
                ],
                "limitation_note": "All cyclic AMC_2 Table 1 codes use 4 binomials (w=6), hence k=6 rigidly and d_M^hom <= 4 for all ell <= 30.",
            },
            {
                "id": "jacob_mclauchlan_browne_2025",
                "arxiv": "2508.08191v3",
                "title": "Single-Shot Decoding and Fault-tolerant Gates with Trivariate Tricycle Codes",
                "authors": ["Abraham Jacob", "Campbell McLauchlan", "Dan E. Browne"],
                "venue": "arXiv:2508.08191v3 (2025/2026)",
                "published_date": "2025-08-11",
                "updated_date": "2026-10-02",
                "verified_from": "arXiv API metadata & e-print main.tex (3D one-sided metachecks)",
            },
            {
                "id": "campbell_devon_2025",
                "arxiv": "2509.06316v1",
                "title": "Single-Shot Decoding of Biased-Tailored Quantum LDPC Codes",
                "authors": ["Devon Campbell"],
                "venue": "IEEE QCE 2025 / arXiv:2509.06316v1",
                "published_date": "2025-09-08",
                "updated_date": "2025-09-08",
                "verified_from": "arXiv API metadata",
            },
            {
                "id": "mian_gwilliam_krastanov_2026",
                "arxiv": "2601.18879v3",
                "title": "Multivariate Multicycle Codes for Complete Single-Shot Decoding",
                "authors": ["Feroz Ahmed Mian", "Owen Gwilliam", "Stefan Krastanov"],
                "venue": "arXiv:2601.18879v3 (2026)",
                "published_date": "2026-01-26",
                "updated_date": "2026-11-14",
                "verified_from": "arXiv e-print main.tex Tables 1, 2, 3, 4, 5",
                "table_audit": [
                    {
                        "name": "MM_w6_96_12_4",
                        "n": 96,
                        "k": 12,
                        "d": 4,
                        "w_stab": 6,
                        "tanner_connected": False,
                        "audit_finding": "Disconnected: 2 disjoint copies of [[48, 6, 4]] (4-binomial rigidity forces k=6 on connected components).",
                    },
                    {
                        "name": "MM_w6_144_6_8",
                        "n": 144,
                        "k": 6,
                        "d": 8,
                        "w_stab": 6,
                        "tanner_connected": True,
                        "d_M_hom_verified": 3,
                        "audit_finding": "Connected; dominated by AMC2_96 ([[96, 6, 8]], d_M=4).",
                    },
                    {
                        "name": "MM_w6_288_12_8",
                        "n": 288,
                        "k": 12,
                        "d": 8,
                        "w_stab": 6,
                        "tanner_connected": False,
                        "audit_finding": "Disconnected: 2 disjoint copies of [[144, 6, 8]].",
                    },
                    {
                        "name": "MM_w9_144",
                        "n": 144,
                        "k": 12,
                        "d": 12,
                        "w_stab": 9,
                        "w_meta": 12,
                        "tanner_connected": True,
                        "d_M_hom_certified": 4,
                        "certified_in_track": True,
                    },
                ],
                "gap_note": "Mian-Gwilliam-Krastanov jumps directly from w=6 to w=9 and w=12, leaving w=7 and w=8 completely unexplored.",
            },
            {
                "id": "menon_quadcycle_2026",
                "arxiv": "2610.10731v1",
                "title": "Single-shot magic state factories for quantum LDPC codes",
                "authors": [
                    "Varun Menon",
                    "Rohan Mehta",
                    "Andi Gu",
                    "Andrei C. Diaconu",
                    "Daniel Bochen Tan",
                    "Xiao Xiao",
                    "Michael J. Gullans",
                    "Qian Xu",
                    "Hengyun Zhou",
                    "Mikhail D. Lukin",
                    "J. Pablo Bonilla Ataides",
                ],
                "venue": "arXiv:2610.10731v1 (2026)",
                "published_date": "2026-10-07",
                "updated_date": "2026-10-07",
                "verified_from": "arXiv e-print main.tex Table 2 (tab:codes) and Supplement Sections II (p. 19) & III (Figs. S1-S2)",
                "table2_quadcycle_codes": [
                    {
                        "name": "Quadcycle_54",
                        "dims": [3, 3],
                        "n": 54,
                        "k": 6,
                        "d": 6,
                        "d_exact_in_paper": True,
                        "w_stab": 6,
                        "w_meta": 8,
                        "d_M_hom_certified": 3,
                        "certified_in_track": True,
                    },
                    {
                        "name": "Quadcycle_72",
                        "dims": [3, 4],
                        "n": 72,
                        "k": 6,
                        "d": 8,
                        "d_exact_in_paper": True,
                        "w_stab": 8,
                        "w_meta": 10,
                        "d_M_hom_certified": 4,
                        "certified_in_track": True,
                    },
                    {
                        "name": "Quadcycle_162",
                        "dims": [3, 9],
                        "n": 162,
                        "k": 6,
                        "d": 14,
                        "d_exact_in_paper": False,
                        "w_stab": 8,
                        "w_meta": 10,
                        "d_M_hom_certified": 5,
                        "certified_in_track": True,
                        "note": "Dual-prover exact certification of d=14 and d_M^hom=5 (upgrading the Stern/Monte Carlo estimate reported in Table II for n>72).",
                    },
                    {
                        "name": "Quadcycle_228",
                        "dims": [2, 19],
                        "n": 228,
                        "k": 6,
                        "d_ub_in_paper": 17,
                        "d_exact_in_paper": False,
                        "w_stab": 8,
                        "w_meta": 10,
                        "certified_in_track": False,
                    },
                ],
                "gap_note": (
                    "Table II's five displayed escape-code examples have k=6 and do not certify homological metacheck distances; "
                    "Supplement Section II (p. 19) and Supplement Section III Fig. S1 also document larger-block k>6 quadcycle examples ([[300, 12, 18]] over "
                    "Z_2 x Z_25 and [[456, 24, 16]] over Z_4 x Z_19, both outside our n<=288 compact window), and Supplement "
                    "Section III Fig. S2 plots Stern upper-bound search codes in the weight-7 (3,2,2,2) factor-weight profile "
                    "without publishing explicit polynomials."
                ),
            },
        ],
    }


def build_code_specs() -> list[dict[str, Any]]:
    """Canonical specification of all 9 published baselines and 12 mutually non-dominated new 4D frontier codes."""
    return [
        # ==================== 9 Published Single-Shot Baselines ====================
        {
            "code_id": "Toric3D_L3",
            "role": "baseline",
            "published_ref": "Dennis et al. JMP 2002 (quant-ph/0110143v1): 3D Toric L=3 (one-sided Z-metachecks)",
            "construction": "toric_3d",
            "dims": [3, 3, 3],
            "polys": [
                [[0, 0, 0], [1, 0, 0]],
                [[0, 0, 0], [0, 1, 0]],
                [[0, 0, 0], [0, 0, 1]],
            ],
            "expected_d_Z": 3,
            "expected_d_X": 9,
            "expected_d_MX_hom": META_NONE_TOKEN,
            "expected_d_MZ_hom": 3,
            "maxw": 11,
            "meta_maxw": 6,
            "sym0_check": True,
        },
        {
            "code_id": "Surface4D_33",
            "role": "baseline",
            "published_ref": "Berthusen et al. PRA 2024 (arXiv:2408.08865v2): 4D Surface [[33,1,4]] (metacheck-exact)",
            "construction": "lifted_product_4d_exact",
            "dims": [1],
            "polys": [[[0]], [[0]], [[0]], [[0]]],
            "expected_d_Z": 4,
            "expected_d_X": 4,
            "expected_d_MX_hom": META_EXACT_TOKEN,
            "expected_d_MZ_hom": META_EXACT_TOKEN,
            "maxw": 8,
            "meta_maxw": 0,
            "sym0_check": True,
        },
        {
            "code_id": "Toric4D_L2",
            "role": "baseline",
            "published_ref": "Dennis et al. JMP 2002 (quant-ph/0110143v1): 4D Toric L=2 [[96,6,4]]",
            "construction": "koszul_4d",
            "dims": [2, 2, 2, 2],
            "polys": [
                [[0, 0, 0, 0], [1, 0, 0, 0]],
                [[0, 0, 0, 0], [0, 1, 0, 0]],
                [[0, 0, 0, 0], [0, 0, 1, 0]],
                [[0, 0, 0, 0], [0, 0, 0, 1]],
            ],
            "expected_d_Z": 4,
            "expected_d_X": 4,
            "expected_d_MX_hom": 2,
            "expected_d_MZ_hom": 2,
            "maxw": 8,
            "meta_maxw": 6,
            "sym0_check": True,
        },
        {
            "code_id": "Quadcycle_54",
            "role": "baseline",
            "published_ref": "Menon et al. 2026 (arXiv:2610.10731v1 Table 2): Quadcycle [[54,6,6]] (w=6)",
            "construction": "koszul_4d",
            "dims": [3, 3],
            "polys": [
                [[0, 0], [1, 0]],
                [[0, 0], [0, 1]],
                [[1, 0], [0, 1]],
                [[0, 0], [1, 1]],
            ],
            "expected_d_Z": 6,
            "expected_d_X": 6,
            "expected_d_MX_hom": 3,
            "expected_d_MZ_hom": 3,
            "maxw": 8,
            "meta_maxw": 6,
            "sym0_check": True,
        },
        {
            "code_id": "AMC2_108",
            "role": "baseline",
            "published_ref": "Lin-Lim-Kovalev-Pryadko 2025/2026 (arXiv:2506.16910v3 Table 1): AMC_2 [[108,6,9]] (w=6)",
            "construction": "koszul_4d",
            "dims": [18],
            "polys": [
                [[0], [1]],
                [[0], [3]],
                [[0], [5]],
                [[0], [7]],
            ],
            "expected_d_Z": 9,
            "expected_d_X": 9,
            "expected_d_MX_hom": 4,
            "expected_d_MZ_hom": 4,
            "maxw": 11,
            "meta_maxw": 6,
            "sym0_check": False,
        },
        {
            "code_id": "AMC2_180",
            "role": "baseline",
            "published_ref": "Lin-Lim-Kovalev-Pryadko 2025/2026 (arXiv:2506.16910v3 Table 1): AMC_2 [[180,6,12]] (w=6)",
            "construction": "koszul_4d",
            "dims": [30],
            "polys": [
                [[0], [2]],
                [[0], [5]],
                [[0], [8]],
                [[0], [9]],
            ],
            "expected_d_Z": 12,
            "expected_d_X": 12,
            "expected_d_MX_hom": 4,
            "expected_d_MZ_hom": 4,
            "maxw": 14,
            "meta_maxw": 6,
            "sym0_check": False,
        },
        {
            "code_id": "Quadcycle_72",
            "role": "baseline",
            "published_ref": "Menon et al. 2026 (arXiv:2610.10731v1 Table 2): Quadcycle [[72,6,8]] (w=8)",
            "construction": "koszul_4d",
            "dims": [3, 4],
            "polys": [
                [[0, 0], [1, 1]],
                [[0, 0], [0, 1]],
                [[1, 0], [0, 1]],
                [[0, 0], [1, 0], [2, 0], [0, 2]],
            ],
            "expected_d_Z": 8,
            "expected_d_X": 8,
            "expected_d_MX_hom": 4,
            "expected_d_MZ_hom": 4,
            "maxw": 10,
            "meta_maxw": 6,
            "sym0_check": True,
        },
        {
            "code_id": "Quadcycle_162",
            "role": "baseline",
            "published_ref": "Menon et al. 2026 (arXiv:2610.10731v1 Table 2): Quadcycle [[162,6,14]] (first exact cert)",
            "construction": "koszul_4d",
            "dims": [3, 9],
            "polys": [
                [[0, 0], [0, 1]],
                [[1, 0], [0, 2]],
                [[2, 0], [0, 2]],
                [[0, 0], [1, 0], [0, 3], [0, 6]],
            ],
            "expected_d_Z": 14,
            "expected_d_X": 14,
            "expected_d_MX_hom": 5,
            "expected_d_MZ_hom": 5,
            "maxw": 16,
            "meta_maxw": 7,
            "sym0_check": False,
        },
        {
            "code_id": "MM_w9_144",
            "role": "baseline",
            "published_ref": "Mian-Gwilliam-Krastanov 2026 (arXiv:2601.18879v3 Table 3): MM [[144,12,12]] (w=9, w_m=12)",
            "construction": "koszul_4d",
            "dims": [3, 2, 2, 2],
            "polys": [
                [[2, 1, 1, 0], [1, 0, 0, 0], [0, 1, 1, 1]],
                [[2, 1, 0, 0], [1, 1, 1, 0], [0, 0, 0, 1]],
                [[2, 1, 0, 1], [1, 1, 0, 0], [0, 1, 1, 1]],
                [[2, 0, 1, 1], [1, 1, 1, 0], [0, 1, 1, 1]],
            ],
            "expected_d_Z": 12,
            "expected_d_X": 12,
            "expected_d_MX_hom": 4,
            "expected_d_MZ_hom": 4,
            "maxw": 14,
            "meta_maxw": 6,
            "sym0_check": False,
        },
        # ==================== 12 Mutually Non-Dominated New Frontier Codes ====================
        {
            "code_id": "SS4D_W6_270_K6_D15",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Provably min-n w=6 4D Koszul code with d_M^hom=5 across all abelian groups",
            "construction": "koszul_4d",
            "dims": [3, 15],
            "polys": [
                [[0, 0], [0, 1]],
                [[0, 0], [0, 4]],
                [[0, 0], [1, 2]],
                [[0, 0], [1, 8]],
            ],
            "expected_d_Z": 15,
            "expected_d_X": 15,
            "expected_d_MX_hom": 5,
            "expected_d_MZ_hom": 5,
            "maxw": 17,
            "meta_maxw": 7,
            "sym0_check": False,
        },
        {
            "code_id": "SS4D_W7_126_K12_D6",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Compact connected w=7 (avg 6.75, w_m=9) k=12 4D Koszul code",
            "construction": "koszul_4d",
            "dims": [21],
            "polys": [
                [[0], [18]],
                [[0], [12]],
                [[0], [15]],
                [[0], [19], [8]],
            ],
            "expected_d_Z": 6,
            "expected_d_X": 6,
            "expected_d_MX_hom": 3,
            "expected_d_MZ_hom": 3,
            "maxw": 8,
            "meta_maxw": 6,
            "sym0_check": True,
        },
        {
            "code_id": "SS4D_W7_216_K12_D8",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Connected w=7 (avg 6.75, w_m=9) k=12, d=8, d_M=4 4D Koszul code",
            "construction": "koszul_4d",
            "dims": [36],
            "polys": [
                [[0], [15]],
                [[0], [33]],
                [[0], [27]],
                [[0], [28], [23]],
            ],
            "expected_d_Z": 8,
            "expected_d_X": 8,
            "expected_d_MX_hom": 4,
            "expected_d_MZ_hom": 4,
            "maxw": 10,
            "meta_maxw": 6,
            "sym0_check": False,
        },
        {
            "code_id": "SS4D_W7_252_K12_D9",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Connected w=7 (avg 6.75, w_m=9) k=12, d=9, d_M=4 4D Koszul code",
            "construction": "koszul_4d",
            "dims": [42],
            "polys": [
                [[0], [9]],
                [[0], [3]],
                [[0], [15]],
                [[0], [19], [32]],
            ],
            "expected_d_Z": 9,
            "expected_d_X": 9,
            "expected_d_MX_hom": 4,
            "expected_d_MZ_hom": 4,
            "maxw": 11,
            "meta_maxw": 6,
            "sym0_check": False,
        },
        {
            "code_id": "SS4D_W8_84_K6_D9",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Ultra-compact w=8 (avg 7.50, w_m=10) k=6, d=9, d_M=4 4D Koszul code",
            "construction": "koszul_4d",
            "dims": [14],
            "polys": [
                [[0], [1]],
                [[0], [11]],
                [[0], [5]],
                [[0], [4], [13], [12]],
            ],
            "expected_d_Z": 9,
            "expected_d_X": 9,
            "expected_d_MX_hom": 4,
            "expected_d_MZ_hom": 4,
            "maxw": 11,
            "meta_maxw": 6,
            "sym0_check": True,
        },
        {
            "code_id": "SS4D_W8_84_K12_D6",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Ultra-compact w=8 (avg 7.50, w_m=10) k=12, d=6, d_M=3 beating 4D Toric on n,k,d,d_M",
            "construction": "koszul_4d",
            "dims": [14],
            "polys": [
                [[0], [4]],
                [[0], [8]],
                [[0], [2]],
                [[0], [6], [5], [9]],
            ],
            "expected_d_Z": 6,
            "expected_d_X": 6,
            "expected_d_MX_hom": 3,
            "expected_d_MZ_hom": 3,
            "maxw": 8,
            "meta_maxw": 6,
            "sym0_check": True,
        },
        {
            "code_id": "SS4D_W8_144_K12_D8",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Connected w=8 (avg 7.50, w_m=10) k=12, d=8, d_M=4 beating MM_w9_144_12_8",
            "construction": "koszul_4d",
            "dims": [24],
            "polys": [
                [[0], [3]],
                [[0], [15]],
                [[0], [16], [20]],
                [[0], [10], [2]],
            ],
            "expected_d_Z": 8,
            "expected_d_X": 8,
            "expected_d_MX_hom": 4,
            "expected_d_MZ_hom": 4,
            "maxw": 10,
            "meta_maxw": 6,
            "sym0_check": False,
        },
        {
            "code_id": "SS4D_W8_192_K24_D6",
            "role": "new_frontier",
            "published_ref": "New (Track 19): High-rate connected w=8 (avg 7.50, w_m=10) k=24, d=6, d_M=3 4D Koszul code",
            "construction": "koszul_4d",
            "dims": [32],
            "polys": [
                [[0], [28]],
                [[0], [24]],
                [[0], [20]],
                [[0], [24], [17], [13]],
            ],
            "expected_d_Z": 6,
            "expected_d_X": 6,
            "expected_d_MX_hom": 3,
            "expected_d_MZ_hom": 3,
            "maxw": 8,
            "meta_maxw": 6,
            "sym0_check": False,
        },
        {
            "code_id": "SS4D_W8_216_K12_D12",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Connected w=8 (avg 7.50, w_m=10) k=12, d=12, d_M=4 beating MM_w9_216_12_12",
            "construction": "koszul_4d",
            "dims": [3, 12],
            "polys": [
                [[0, 0], [0, 5]],
                [[0, 0], [0, 11]],
                [[0, 0], [1, 1], [2, 2]],
                [[0, 0], [1, 10], [2, 9]],
            ],
            "expected_d_Z": 12,
            "expected_d_X": 12,
            "expected_d_MX_hom": 4,
            "expected_d_MZ_hom": 4,
            "maxw": 14,
            "meta_maxw": 6,
            "sym0_check": False,
        },
        {
            "code_id": "SS4D_W8_252_K12_D14",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Connected w=8 (avg 7.50, w_m=10) k=12, d=14, d_M=5 (kd^2/n=9.333)",
            "construction": "koszul_4d",
            "dims": [42],
            "polys": [
                [[0], [30]],
                [[0], [3]],
                [[0], [37], [11]],
                [[0], [10], [17]],
            ],
            "expected_d_Z": 14,
            "expected_d_X": 14,
            "expected_d_MX_hom": 5,
            "expected_d_MZ_hom": 5,
            "maxw": 16,
            "meta_maxw": 7,
            "sym0_check": False,
        },
        {
            "code_id": "SS4D_W8_288_K12_D16",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Crown-jewel w=8 (avg 7.50, w_m=10) k=12, d=16, d_M=5 (kd^2/n=10.667)",
            "construction": "koszul_4d",
            "dims": [3, 16],
            "polys": [
                [[0, 0], [0, 14]],
                [[0, 0], [0, 5]],
                [[0, 0], [1, 12], [2, 1]],
                [[0, 0], [1, 2], [2, 10]],
            ],
            "expected_d_Z": 16,
            "expected_d_X": 16,
            "expected_d_MX_hom": 5,
            "expected_d_MZ_hom": 5,
            "maxw": 18,
            "meta_maxw": 7,
            "sym0_check": False,
        },
        {
            "code_id": "SS4D_Exact_231_K7_D7",
            "role": "new_frontier",
            "published_ref": "New (Track 19): Metacheck-exact (beta_1=beta_3=0) 4D lifted product [[231,7,7]] over Z_7",
            "construction": "lifted_product_4d_exact",
            "dims": [7],
            "polys": [
                [[0], [1]],
                [[0], [2]],
                [[0], [3]],
                [[0], [4]],
            ],
            "expected_d_Z": 7,
            "expected_d_X": 7,
            "expected_d_MX_hom": META_EXACT_TOKEN,
            "expected_d_MZ_hom": META_EXACT_TOKEN,
            "maxw": 9,
            "meta_maxw": 0,
            "sym0_check": False,
        },
    ]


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


def _run_engine1(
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
    if proc.returncode != 0:
        raise RuntimeError(f"Engine 1 failed on {inp_path.name}: rc={proc.returncode} stderr={proc.stderr!r}")
    if proc.stderr.strip():
        raise RuntimeError(f"Engine 1 emitted unexpected stderr on {inp_path.name}: {proc.stderr!r}")
    obj = lib.loads_strict_json(proc.stdout)
    if not isinstance(obj, dict):
        raise RuntimeError(f"Engine 1 output not JSON object on {inp_path.name}")
    obj["c_source_sha256"] = c_sha
    return obj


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
    """Run compiled pinned exactB single-threaded (--threads 1) with UBSan and validate live WORD supports."""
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
    if out.returncode != 0:
        raise RuntimeError(f"exactB failed on {code_id}:{target} ({side}, W={w}): rc={out.returncode} stderr={out.stderr!r}")
    if out.stderr.strip():
        raise RuntimeError(f"exactB emitted unexpected stderr on {code_id}:{target} ({side}, W={w}): {out.stderr!r}")
    out_lines = out.stdout.splitlines()
    for ln in out_lines:
        upper = ln.upper()
        if "INCOMPLETE" in upper or "NODE-LIMIT" in upper or "WARNING" in upper or "ERROR" in upper:
            raise RuntimeError(f"exactB reported diagnostic on {code_id}:{target} ({side}, W={w}): {ln!r}")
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


def _meta_strength_rank(entry: dict[str, Any]) -> int:
    """Strict total order on two-sided metacheck protection: one-sided = 0, finite d_M = d_M, metacheck-exact = 10^9."""
    if not entry["two_sided_metachecks"]:
        return 0
    if entry["metacheck_exact"]:
        return 10**9
    dmx = entry["exact_d_MX_hom"]
    dmz = entry["exact_d_MZ_hom"]
    if not lib.is_strict_int(dmx) or not lib.is_strict_int(dmz):
        raise ValueError(f"{entry['code_id']}: expected integer metacheck distances")
    return min(dmx, dmz)


def _dominates_5tuple(a: dict[str, Any], b: dict[str, Any]) -> bool:
    """Return True iff code a strictly dominates code b on (w_stab, n, k, d, d_M_eff)."""
    ma = _meta_strength_rank(a)
    mb = _meta_strength_rank(b)
    return (
        a["w_stab"] <= b["w_stab"]
        and a["n"] <= b["n"]
        and a["k"] >= b["k"]
        and a["exact_d"] >= b["exact_d"]
        and ma >= mb
        and (
            a["w_stab"] < b["w_stab"]
            or a["n"] < b["n"]
            or a["k"] > b["k"]
            or a["exact_d"] > b["exact_d"]
            or ma > mb
        )
    )


def _dominates_4tuple(a: dict[str, Any], b: dict[str, Any]) -> bool:
    """Return True iff code a strictly dominates code b on (w_stab, n, k, d)."""
    return (
        a["w_stab"] <= b["w_stab"]
        and a["n"] <= b["n"]
        and a["k"] >= b["k"]
        and a["exact_d"] >= b["exact_d"]
        and (
            a["w_stab"] < b["w_stab"]
            or a["n"] < b["n"]
            or a["k"] > b["k"]
            or a["exact_d"] > b["exact_d"]
        )
    )


def _compute_summary(entries: list[dict[str, Any]], total_exactb_runs: int) -> dict[str, Any]:
    baselines = [e for e in entries if e["role"] == "baseline"]
    new_codes = [e for e in entries if e["role"] == "new_frontier"]
    new_koszul = [e for e in new_codes if e["construction"] == "koszul_4d"]
    new_exact = [e for e in new_codes if e["metacheck_exact"]]
    new_w6 = [e for e in new_codes if e["w_stab"] == 6]
    new_w7 = [e for e in new_codes if e["w_stab"] == 7]
    new_w8 = [e for e in new_codes if e["w_stab"] == 8]

    mutually_nondom_5 = True
    for i, a in enumerate(new_codes):
        for j, b in enumerate(new_codes):
            if i != j and _dominates_5tuple(a, b):
                mutually_nondom_5 = False

    koszul_mutually_nondom_4 = True
    for i, a in enumerate(new_koszul):
        for j, b in enumerate(new_koszul):
            if i != j and _dominates_4tuple(a, b):
                koszul_mutually_nondom_4 = False

    nondom_vs_baselines_5 = True
    for nc in new_codes:
        for base in baselines:
            if _dominates_5tuple(base, nc):
                nondom_vs_baselines_5 = False

    best_kd2 = max(new_codes, key=lambda e: (e["k"] * e["exact_d"] * e["exact_d"] * 1000 // e["n"], e["exact_d"]))
    max_k_entry = max(new_codes, key=lambda e: (e["k"], e["exact_d"]))
    max_d_entry = max(new_codes, key=lambda e: (e["exact_d"], e["k"]))

    return {
        "total_codes": len(entries),
        "baseline_count": len(baselines),
        "new_frontier_count": len(new_codes),
        "new_koszul_count": len(new_koszul),
        "new_metacheck_exact_count": len(new_exact),
        "new_w6_count": len(new_w6),
        "new_w7_count": len(new_w7),
        "new_w8_count": len(new_w8),
        "all_connected": all(e["connected"] for e in entries),
        "all_new_two_sided_metachecks": all(e["two_sided_metachecks"] for e in new_codes),
        "all_new_koszul_have_depth1_fold_h_and_cz": all(
            e["fold_duality"]["has_depth1_fold_hadamard"] and e["fold_duality"]["has_depth1_fold_cz"]
            for e in new_koszul
        ),
        "new_frontier_mutually_nondominated_5tuple": mutually_nondom_5,
        "new_koszul_mutually_nondominated_4tuple": koszul_mutually_nondom_4,
        "new_frontier_nondominated_vs_published_baselines": nondom_vs_baselines_5,
        "exactb_total_runs": total_exactb_runs,
        "best_new_kd2_code_id": best_kd2["code_id"],
        "best_new_kd2_over_n": best_kd2["kd2_over_n_str"],
        "max_new_k_code_id": max_k_entry["code_id"],
        "max_new_k": max_k_entry["k"],
        "max_new_d_code_id": max_d_entry["code_id"],
        "max_new_d": max_d_entry["exact_d"],
        "min_w6_dM5_code_id": "SS4D_W6_270_K6_D15",
        "min_w6_dM5_n": 270,
    }


def _expected_input_filenames(specs: list[dict[str, Any]]) -> list[str]:
    names: list[str] = []
    for spec in specs:
        cid = spec["code_id"]
        names.append(f"{cid}_data.txt")
        if lib.is_strict_int(spec["expected_d_MX_hom"]):
            names.append(f"{cid}_meta_X.txt")
        if lib.is_strict_int(spec["expected_d_MZ_hom"]):
            names.append(f"{cid}_meta_Z.txt")
    return sorted(names)


def cmd_build() -> None:
    """Generate prior_art_pin.json and canonical Engine 1 inputs for data and metacheck complexes."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    INPUTS_DIR.mkdir(parents=True, exist_ok=True)

    prior = build_prior_art_pin()
    lib.write_strict_json_atomic(PRIOR_ART_PATH, prior)

    specs = build_code_specs()
    expected_files: set[str] = set()
    for spec in specs:
        cid = spec["code_id"]
        code = lib.build_code_from_spec(spec)
        if not code["connected"]:
            raise ValueError(f"{cid}: expected connected code")

        data_name = f"{cid}_data.txt"
        expected_files.add(data_name)
        lib.write_text_atomic(INPUTS_DIR / data_name, lib.format_engine1_input(code))

        if code["meta_x_css"] is not None:
            mx_name = f"{cid}_meta_X.txt"
            expected_files.add(mx_name)
            lib.write_text_atomic(INPUTS_DIR / mx_name, lib.format_engine1_input(code["meta_x_css"]))

        if code["meta_z_css"] is not None:
            mz_name = f"{cid}_meta_Z.txt"
            expected_files.add(mz_name)
            lib.write_text_atomic(INPUTS_DIR / mz_name, lib.format_engine1_input(code["meta_z_css"]))

    # Remove any stale input files
    for p in INPUTS_DIR.iterdir():
        if p.is_file() and p.name not in expected_files:
            p.unlink()


def _write_exactb_files(tdir: Path, css_view: dict[str, Any], prefix: str) -> tuple[Path, Path, Path | None]:
    n = css_view["n"]
    hx_p = tdir / f"{prefix}.hx"
    hz_p = tdir / f"{prefix}.hz"
    hx_p.write_text(
        f"{n} {len(css_view['hx'])}\n" + "".join(" ".join(map(str, r)) + "\n" for r in css_view["hx"]),
        encoding="ascii",
    )
    hz_p.write_text(
        f"{n} {len(css_view['hz'])}\n" + "".join(" ".join(map(str, r)) + "\n" for r in css_view["hz"]),
        encoding="ascii",
    )
    if len(css_view["gens"]) > 0:
        gens_p: Path | None = tdir / f"{prefix}.gens"
        gens_p.write_text(
            "".join(" ".join(map(str, g)) + "\n" for g in css_view["gens"]),
            encoding="ascii",
        )
    else:
        gens_p = None
    return hx_p, hz_p, gens_p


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

    cmd_build()

    lib_sha = lib.sha256_bytes(LIB_SOURCE.read_bytes())
    cert_sha = lib.sha256_bytes(CERTIFY_SOURCE.read_bytes())
    prior_sha = lib.sha256_bytes(PRIOR_ART_PATH.read_bytes())

    lee_proof = lib.verify_lee_sphere_w6_minimum_n()

    specs = build_code_specs()
    entries: list[dict[str, Any]] = []
    exactb_runs: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="ss4d_cert_") as tmp_dir:
        tdir = Path(tmp_dir)
        staged_c = tdir / "certify_single_shot_4d_exact.c"
        staged_xb = tdir / "exactB.c"
        staged_c.write_bytes(c_bytes)
        staged_xb.write_bytes(xb_bytes)
        engine1_bin = tdir / "certify_single_shot_4d_exact"
        exactb_bin = tdir / "exactB_verified"
        _compile_engine1_from_source(staged_c, engine1_bin)
        _compile_exactb_from_source(staged_xb, exactb_bin)

        for spec in specs:
            cid = str(spec["code_id"])
            code = lib.build_code_from_spec(spec)
            data_inp_rel = f"data/single_shot_4d_metacheck/inputs/{cid}_data.txt"
            data_inp_path = ROOT / data_inp_rel
            data_inp_sha = lib.sha256_bytes(data_inp_path.read_bytes())
            maxw = int(spec["maxw"])

            # 1. Engine 1 data certification (sym_mode=1, plus sym_mode=0 cross-check if enabled)
            e1_data_runs: list[dict[str, Any]] = []
            r_main = _run_engine1(str(engine1_bin), data_inp_path, maxw, engine1_threads, 1, "both", c_sha)
            v_main = lib.validate_engine1_run(
                r_main,
                css_view=code,
                input_sha256=data_inp_sha,
                c_sha256=c_sha,
                label=f"{cid}:data:sym1",
                sides=("Z", "X"),
                expected_maxw=maxw,
            )
            e1_data_runs.append(v_main["run"])
            if spec.get("sym0_check"):
                r_s0 = _run_engine1(str(engine1_bin), data_inp_path, maxw, 1, 0, "both", c_sha)
                v_s0 = lib.validate_engine1_run(
                    r_s0,
                    css_view=code,
                    input_sha256=data_inp_sha,
                    c_sha256=c_sha,
                    label=f"{cid}:data:sym0",
                    sides=("Z", "X"),
                    expected_maxw=maxw,
                )
                if not lib.strict_json_equal(v_s0["exact_d"], v_main["exact_d"]):
                    raise ValueError(f"{cid}: data sym_mode=0 and sym_mode=1 disagree")
                e1_data_runs.append(v_s0["run"])

            dz = v_main["exact_d"]["Z"]
            dx = v_main["exact_d"]["X"]
            if dz != int(spec["expected_d_Z"]) or dx != int(spec["expected_d_X"]):
                raise ValueError(
                    f"{cid}: certified (d_Z, d_X)=({dz}, {dx}) != expected ({spec['expected_d_Z']}, {spec['expected_d_X']})"
                )
            d_min = min(dz, dx)

            # 2. Engine 2 (pinned exactB.c single-thread UBSan) on data BOTH Z and X at W=d-1 (none) and W=d (yes)
            hx_p, hz_p, gens_p = _write_exactb_files(tdir, code, f"{cid}_data")
            parity_z = lib.all_ones_in_rowspace(code["hx_masks"], code["n"])
            parity_x = lib.all_ones_in_rowspace(code["hz_masks"], code["n"])
            for side, d_side, parity in (("Z", dz, parity_z), ("X", dx, parity_x)):
                for w_chk, exp_tok in ((d_side - 1, "none"), (d_side, "yes")):
                    xb_rec = _run_exactb_single(
                        str(exactb_bin), hx_p, hz_p, gens_p, code, cid, "data", side, w_chk, exp_tok, parity
                    )
                    exactb_runs.append(xb_rec)

            # 3. Homological Metacheck Dual-Prover Certification (X-metachecks & Z-metachecks)
            meta_x_inp_rel: str | None = None
            meta_x_inp_sha: str | None = None
            e1_meta_x_runs: list[dict[str, Any]] = []
            if code["meta_x_css"] is not None:
                m_css = code["meta_x_css"]
                meta_x_inp_rel = f"data/single_shot_4d_metacheck/inputs/{cid}_meta_X.txt"
                meta_x_inp_path = ROOT / meta_x_inp_rel
                meta_x_inp_sha = lib.sha256_bytes(meta_x_inp_path.read_bytes())
                m_maxw = int(spec["meta_maxw"])
                rm = _run_engine1(str(engine1_bin), meta_x_inp_path, m_maxw, engine1_threads, 1, "Z", c_sha)
                vm = lib.validate_engine1_run(
                    rm,
                    css_view=m_css,
                    input_sha256=meta_x_inp_sha,
                    c_sha256=c_sha,
                    label=f"{cid}:meta_X:sym1",
                    sides=("Z",),
                    expected_maxw=m_maxw,
                )
                e1_meta_x_runs.append(vm["run"])
                if spec.get("sym0_check"):
                    rm0 = _run_engine1(str(engine1_bin), meta_x_inp_path, m_maxw, 1, 0, "Z", c_sha)
                    vm0 = lib.validate_engine1_run(
                        rm0,
                        css_view=m_css,
                        input_sha256=meta_x_inp_sha,
                        c_sha256=c_sha,
                        label=f"{cid}:meta_X:sym0",
                        sides=("Z",),
                        expected_maxw=m_maxw,
                    )
                    if not lib.strict_json_equal(vm0["exact_d"], vm["exact_d"]):
                        raise ValueError(f"{cid}: meta_X sym_mode=0 and sym_mode=1 disagree")
                    e1_meta_x_runs.append(vm0["run"])
                d_mx_val: int | str = vm["exact_d"]["Z"]
                if not lib.strict_json_equal(d_mx_val, spec["expected_d_MX_hom"]):
                    raise ValueError(f"{cid}: certified d_MX_hom={d_mx_val} != expected {spec['expected_d_MX_hom']}")
                mhx_p, mhz_p, mgens_p = _write_exactb_files(tdir, m_css, f"{cid}_meta_X")
                m_par = lib.all_ones_in_rowspace(m_css["hx_masks"], m_css["n"])
                for w_chk, exp_tok in ((int(d_mx_val) - 1, "none"), (int(d_mx_val), "yes")):
                    exactb_runs.append(
                        _run_exactb_single(
                            str(exactb_bin), mhx_p, mhz_p, mgens_p, m_css, cid, "meta_X", "Z", w_chk, exp_tok, m_par
                        )
                    )
            elif code["mx"] is None:
                d_mx_val = META_NONE_TOKEN
            else:
                d_mx_val = META_EXACT_TOKEN

            meta_z_inp_rel: str | None = None
            meta_z_inp_sha: str | None = None
            e1_meta_z_runs: list[dict[str, Any]] = []
            if code["meta_z_css"] is not None:
                m_css = code["meta_z_css"]
                meta_z_inp_rel = f"data/single_shot_4d_metacheck/inputs/{cid}_meta_Z.txt"
                meta_z_inp_path = ROOT / meta_z_inp_rel
                meta_z_inp_sha = lib.sha256_bytes(meta_z_inp_path.read_bytes())
                m_maxw = int(spec["meta_maxw"])
                rm = _run_engine1(str(engine1_bin), meta_z_inp_path, m_maxw, engine1_threads, 1, "Z", c_sha)
                vm = lib.validate_engine1_run(
                    rm,
                    css_view=m_css,
                    input_sha256=meta_z_inp_sha,
                    c_sha256=c_sha,
                    label=f"{cid}:meta_Z:sym1",
                    sides=("Z",),
                    expected_maxw=m_maxw,
                )
                e1_meta_z_runs.append(vm["run"])
                if spec.get("sym0_check"):
                    rm0 = _run_engine1(str(engine1_bin), meta_z_inp_path, m_maxw, 1, 0, "Z", c_sha)
                    vm0 = lib.validate_engine1_run(
                        rm0,
                        css_view=m_css,
                        input_sha256=meta_z_inp_sha,
                        c_sha256=c_sha,
                        label=f"{cid}:meta_Z:sym0",
                        sides=("Z",),
                        expected_maxw=m_maxw,
                    )
                    if not lib.strict_json_equal(vm0["exact_d"], vm["exact_d"]):
                        raise ValueError(f"{cid}: meta_Z sym_mode=0 and sym_mode=1 disagree")
                    e1_meta_z_runs.append(vm0["run"])
                d_mz_val: int | str = vm["exact_d"]["Z"]
                if not lib.strict_json_equal(d_mz_val, spec["expected_d_MZ_hom"]):
                    raise ValueError(f"{cid}: certified d_MZ_hom={d_mz_val} != expected {spec['expected_d_MZ_hom']}")
                mhx_p, mhz_p, mgens_p = _write_exactb_files(tdir, m_css, f"{cid}_meta_Z")
                m_par = lib.all_ones_in_rowspace(m_css["hx_masks"], m_css["n"])
                for w_chk, exp_tok in ((int(d_mz_val) - 1, "none"), (int(d_mz_val), "yes")):
                    exactb_runs.append(
                        _run_exactb_single(
                            str(exactb_bin), mhx_p, mhz_p, mgens_p, m_css, cid, "meta_Z", "Z", w_chk, exp_tok, m_par
                        )
                    )
            elif code["mz"] is None:
                d_mz_val = META_NONE_TOKEN
            else:
                d_mz_val = META_EXACT_TOKEN

            # 4. Exact low-weight syndrome confinement profile (w=1..min(3, d-1)) and fold-transversal duality
            confinement = lib.compute_exact_confinement(code, max_w=3, d_z=dz, d_x=dx)
            fold_duality = lib.verify_fold_transversal_duality(code)

            n = code["n"]
            k = code["k"]
            entry: dict[str, Any] = {
                "code_id": cid,
                "role": spec["role"],
                "published_ref": spec["published_ref"],
                "construction": code["construction"],
                "dims": code["dims"],
                "group_str": code["group_str"],
                "polys": code["polys"],
                "poly_strs": code["poly_strs"],
                "poly_weights": code["poly_weights"],
                "c_dims": code["c_dims"],
                "n": n,
                "k": k,
                "m_x": code["m_x"],
                "m_z": code["m_z"],
                "m_mx": code["m_mx"],
                "m_mz": code["m_mz"],
                "rank_x": code["rank_x"],
                "rank_z": code["rank_z"],
                "rank_mx": code["rank_mx"],
                "rank_mz": code["rank_mz"],
                "betti": code["betti"],
                "two_sided_metachecks": code["two_sided_metachecks"],
                "metacheck_exact": code["metacheck_exact"],
                "w_x": code["w_x"],
                "w_x_min": code["w_x_min"],
                "w_z": code["w_z"],
                "w_z_min": code["w_z_min"],
                "w_stab": code["w_stab"],
                "w_stab_avg_str": code["w_stab_avg_str"],
                "w_mx": code["w_mx"],
                "w_mz": code["w_mz"],
                "w_meta": code["w_meta"],
                "deg_x_min": code["deg_x_min"],
                "deg_x_max": code["deg_x_max"],
                "deg_z_min": code["deg_z_min"],
                "deg_z_max": code["deg_z_max"],
                "deg_chk_in_mx_max": code["deg_chk_in_mx_max"],
                "deg_chk_in_mz_max": code["deg_chk_in_mz_max"],
                "connected": code["connected"],
                "exact_d_Z": dz,
                "exact_d_X": dx,
                "exact_d": d_min,
                "exact_d_MX_hom": d_mx_val,
                "exact_d_MZ_hom": d_mz_val,
                "kd2_over_n_str": lib.fmt_fraction_dec(k * d_min * d_min, n, 3),
                "rate_str": lib.fmt_fraction_dec(k, n, 4),
                "confinement": confinement,
                "fold_duality": fold_duality,
                "data_input_relpath": data_inp_rel,
                "data_input_sha256": data_inp_sha,
                "meta_x_input_relpath": meta_x_inp_rel,
                "meta_x_input_sha256": meta_x_inp_sha,
                "meta_z_input_relpath": meta_z_inp_rel,
                "meta_z_input_sha256": meta_z_inp_sha,
                "engine1_data_runs": e1_data_runs,
                "engine1_meta_x_runs": e1_meta_x_runs,
                "engine1_meta_z_runs": e1_meta_z_runs,
            }
            entries.append(entry)

    summary = _compute_summary(entries, len(exactb_runs))
    frontier_obj: dict[str, Any] = {
        "schema": FRONTIER_SCHEMA,
        "track": "qc-single-shot-4d-metacheck-frontier",
        "sources": {
            "c_engine1_source": "scripts/certify_single_shot_4d_exact.c",
            "c_engine1_sha256": c_sha,
            "lib_source": "scripts/single_shot_4d_lib.py",
            "lib_sha256": lib_sha,
            "certify_source": "scripts/single_shot_4d_certify.py",
            "certify_sha256": cert_sha,
            "prior_art_pin": "data/single_shot_4d_metacheck/prior_art_pin.json",
            "prior_art_pin_sha256": prior_sha,
            "exactb_repo": lib.EXACTB_REPO,
            "exactb_commit": lib.EXACTB_COMMIT,
            "exactb_file": lib.EXACTB_FILE,
            "exactb_license": lib.EXACTB_LICENSE,
            "exactb_sha256": exactb_sha,
        },
        "lee_sphere_w6_theorem": lee_proof,
        "summary": summary,
        "codes": entries,
    }
    lib.write_strict_json_atomic(OUT_FRONTIER, frontier_obj)
    frontier_sha = lib.sha256_bytes(OUT_FRONTIER.read_bytes())

    exactb_obj: dict[str, Any] = {
        "schema": EXACTB_SCHEMA,
        "track": "qc-single-shot-4d-metacheck-frontier",
        "frontier_relpath": "data/single_shot_4d_metacheck/single_shot_4d_certified_frontier.json",
        "frontier_sha256": frontier_sha,
        "exactb_repo": lib.EXACTB_REPO,
        "exactb_commit": lib.EXACTB_COMMIT,
        "exactb_file": lib.EXACTB_FILE,
        "exactb_license": lib.EXACTB_LICENSE,
        "exactb_sha256": exactb_sha,
        "runs": exactb_runs,
    }
    lib.write_strict_json_atomic(OUT_EXACTB, exactb_obj)

    # Immediately self-verify offline
    verify_all()
    print(
        f"CERTIFIED OK (live source-compiled dual-prover run): "
        f"{summary['total_codes']} codes ({summary['baseline_count']} published baselines + "
        f"{summary['new_frontier_count']} mutually non-dominated new 4D single-shot frontier codes), "
        f"{summary['exactb_total_runs']} single-thread UBSan exactB runs agree 100%."
    )


def verify_all(base_dir: Path | None = None) -> dict[str, Any]:
    """Fail-closed offline verification of all artifacts, chain complexes, witnesses, confinement, and theorems."""
    root = ROOT if base_dir is None else base_dir
    ddir = root / "data" / "single_shot_4d_metacheck"
    prior_path = ddir / "prior_art_pin.json"
    frontier_path = ddir / "single_shot_4d_certified_frontier.json"
    exactb_path = ddir / "crosscheck_exactB.json"
    c_path = root / "scripts" / "certify_single_shot_4d_exact.c"
    lib_path = root / "scripts" / "single_shot_4d_lib.py"
    cert_path = root / "scripts" / "single_shot_4d_certify.py"

    for p in (prior_path, frontier_path, exactb_path, c_path, lib_path, cert_path):
        lib.reject_symlink_path(p)

    # 1. Verify prior-art pin matches canonical ledger
    prior = lib.load_strict_json(prior_path)
    expected_prior = build_prior_art_pin()
    if not lib.strict_json_equal(prior, expected_prior):
        raise ValueError("prior_art_pin.json does not match canonical prior-art pin")
    prior_sha = lib.sha256_bytes(prior_path.read_bytes())

    # 2. Verify main certified frontier JSON structure and source SHA-256 pins
    frontier = lib.load_strict_json(frontier_path)
    if not isinstance(frontier, dict) or set(frontier.keys()) != {
        "schema",
        "track",
        "sources",
        "lee_sphere_w6_theorem",
        "summary",
        "codes",
    }:
        raise ValueError("frontier JSON root keys mismatch")
    if not lib.strict_json_equal(frontier["schema"], FRONTIER_SCHEMA):
        raise ValueError("frontier schema mismatch")
    if not lib.strict_json_equal(frontier["track"], "qc-single-shot-4d-metacheck-frontier"):
        raise ValueError("frontier track mismatch")

    c_sha = lib.sha256_bytes(c_path.read_bytes())
    if c_sha != lib.ENGINE1_EXPECTED_SHA256:
        raise ValueError(f"Engine 1 SHA-256 mismatch: {c_sha} != {lib.ENGINE1_EXPECTED_SHA256}")
    lib_sha = lib.sha256_bytes(lib_path.read_bytes())
    cert_sha = lib.sha256_bytes(cert_path.read_bytes())
    exp_sources = {
        "c_engine1_source": "scripts/certify_single_shot_4d_exact.c",
        "c_engine1_sha256": c_sha,
        "lib_source": "scripts/single_shot_4d_lib.py",
        "lib_sha256": lib_sha,
        "certify_source": "scripts/single_shot_4d_certify.py",
        "certify_sha256": cert_sha,
        "prior_art_pin": "data/single_shot_4d_metacheck/prior_art_pin.json",
        "prior_art_pin_sha256": prior_sha,
        "exactb_repo": lib.EXACTB_REPO,
        "exactb_commit": lib.EXACTB_COMMIT,
        "exactb_file": lib.EXACTB_FILE,
        "exactb_license": lib.EXACTB_LICENSE,
        "exactb_sha256": lib.EXACTB_EXPECTED_SHA256,
    }
    if not lib.strict_json_equal(frontier["sources"], exp_sources):
        raise ValueError("frontier.sources SHA-256/metadata mismatch")

    # 3. Recompute & verify exhaustive 4D Lee-sphere w=6 minimum-n theorem from scratch
    recomputed_lee = lib.verify_lee_sphere_w6_minimum_n()
    if not lib.strict_json_equal(frontier["lee_sphere_w6_theorem"], recomputed_lee):
        raise ValueError("lee_sphere_w6_theorem does not match fresh exact recomputation")

    # 4. Load & validate crosscheck_exactB.json header and frontier SHA-256 link
    frontier_sha = lib.sha256_bytes(frontier_path.read_bytes())
    xb = lib.load_strict_json(exactb_path)
    exp_xb_keys = {
        "schema",
        "track",
        "frontier_relpath",
        "frontier_sha256",
        "exactb_repo",
        "exactb_commit",
        "exactb_file",
        "exactb_license",
        "exactb_sha256",
        "runs",
    }
    if not isinstance(xb, dict) or set(xb.keys()) != exp_xb_keys:
        raise ValueError("crosscheck_exactB.json root keys mismatch")
    for k_xb, v_xb in (
        ("schema", EXACTB_SCHEMA),
        ("track", "qc-single-shot-4d-metacheck-frontier"),
        ("frontier_relpath", "data/single_shot_4d_metacheck/single_shot_4d_certified_frontier.json"),
        ("frontier_sha256", frontier_sha),
        ("exactb_repo", lib.EXACTB_REPO),
        ("exactb_commit", lib.EXACTB_COMMIT),
        ("exactb_file", lib.EXACTB_FILE),
        ("exactb_license", lib.EXACTB_LICENSE),
        ("exactb_sha256", lib.EXACTB_EXPECTED_SHA256),
    ):
        if not lib.strict_json_equal(xb[k_xb], v_xb):
            raise ValueError(f"crosscheck_exactB.json {k_xb} mismatch")

    xb_runs = xb["runs"]
    if not isinstance(xb_runs, list):
        raise ValueError("crosscheck_exactB.json runs must be list")
    xb_by_key: dict[tuple[str, str, str, int], dict[str, Any]] = {}
    for rec in xb_runs:
        if not isinstance(rec, dict):
            raise ValueError("exactB run entry must be dict")
        key = (rec.get("code_id"), rec.get("target"), rec.get("side"), rec.get("W"))
        if not (
            isinstance(key[0], str)
            and isinstance(key[1], str)
            and isinstance(key[2], str)
            and lib.is_strict_int(key[3])
        ):
            raise ValueError(f"malformed exactB run key: {key!r}")
        k_typed = (key[0], key[1], key[2], int(key[3]))
        if k_typed in xb_by_key:
            raise ValueError(f"duplicate exactB run key: {k_typed!r}")
        xb_by_key[k_typed] = rec

    # 5. Verify EVERY code entry against canonical specs, raw GF(2) chain complexes, Engine 1, exactB, confinement & duality
    specs = build_code_specs()
    entries = frontier["codes"]
    if not isinstance(entries, list) or len(entries) != len(specs):
        raise ValueError("codes list length mismatch")

    exp_entry_keys = {
        "code_id",
        "role",
        "published_ref",
        "construction",
        "dims",
        "group_str",
        "polys",
        "poly_strs",
        "poly_weights",
        "c_dims",
        "n",
        "k",
        "m_x",
        "m_z",
        "m_mx",
        "m_mz",
        "rank_x",
        "rank_z",
        "rank_mx",
        "rank_mz",
        "betti",
        "two_sided_metachecks",
        "metacheck_exact",
        "w_x",
        "w_x_min",
        "w_z",
        "w_z_min",
        "w_stab",
        "w_stab_avg_str",
        "w_mx",
        "w_mz",
        "w_meta",
        "deg_x_min",
        "deg_x_max",
        "deg_z_min",
        "deg_z_max",
        "deg_chk_in_mx_max",
        "deg_chk_in_mz_max",
        "connected",
        "exact_d_Z",
        "exact_d_X",
        "exact_d",
        "exact_d_MX_hom",
        "exact_d_MZ_hom",
        "kd2_over_n_str",
        "rate_str",
        "confinement",
        "fold_duality",
        "data_input_relpath",
        "data_input_sha256",
        "meta_x_input_relpath",
        "meta_x_input_sha256",
        "meta_z_input_relpath",
        "meta_z_input_sha256",
        "engine1_data_runs",
        "engine1_meta_x_runs",
        "engine1_meta_z_runs",
    }

    expected_xb_count = 0
    for spec, entry in zip(specs, entries):
        cid = spec["code_id"]
        if not isinstance(entry, dict) or set(entry.keys()) != exp_entry_keys:
            raise ValueError(f"{cid}: entry keys mismatch")
        if (
            not lib.strict_json_equal(entry["code_id"], cid)
            or not lib.strict_json_equal(entry["role"], spec["role"])
            or not lib.strict_json_equal(entry["published_ref"], spec["published_ref"])
        ):
            raise ValueError(f"{cid}: metadata mismatch against canonical spec")

        code = lib.build_code_from_spec(spec)
        for fk in (
            "construction",
            "dims",
            "group_str",
            "polys",
            "poly_strs",
            "poly_weights",
            "c_dims",
            "n",
            "k",
            "m_x",
            "m_z",
            "m_mx",
            "m_mz",
            "rank_x",
            "rank_z",
            "rank_mx",
            "rank_mz",
            "betti",
            "two_sided_metachecks",
            "metacheck_exact",
            "w_x",
            "w_x_min",
            "w_z",
            "w_z_min",
            "w_stab",
            "w_stab_avg_str",
            "w_mx",
            "w_mz",
            "w_meta",
            "deg_x_min",
            "deg_x_max",
            "deg_z_min",
            "deg_z_max",
            "deg_chk_in_mx_max",
            "deg_chk_in_mz_max",
            "connected",
        ):
            if not lib.strict_json_equal(entry[fk], code[fk]):
                raise ValueError(f"{cid}: chain-complex field {fk} mismatch")

        # Verify canonical data input raw bytes & SHA-256
        exp_data_rel = f"data/single_shot_4d_metacheck/inputs/{cid}_data.txt"
        if not lib.strict_json_equal(entry["data_input_relpath"], exp_data_rel):
            raise ValueError(f"{cid}: data_input_relpath mismatch")
        data_inp_path = root / exp_data_rel
        lib.reject_symlink_path(data_inp_path)
        data_raw = data_inp_path.read_bytes()
        if data_raw != lib.format_engine1_input(code).encode("ascii"):
            raise ValueError(f"{cid}: canonical data input raw bytes mismatch")
        data_sha = lib.sha256_bytes(data_raw)
        if not lib.strict_json_equal(entry["data_input_sha256"], data_sha):
            raise ValueError(f"{cid}: data_input_sha256 mismatch")

        # Validate Engine 1 data runs
        e1_data = entry["engine1_data_runs"]
        if not isinstance(e1_data, list) or len(e1_data) == 0:
            raise ValueError(f"{cid}: engine1_data_runs empty")
        want_data_runs = 2 if spec.get("sym0_check") else 1
        if len(e1_data) != want_data_runs:
            raise ValueError(f"{cid}: engine1_data_runs count {len(e1_data)} != {want_data_runs}")
        seen_sm: set[int] = set()
        dz_ref: int | None = None
        dx_ref: int | None = None
        for idx_r, r_obj in enumerate(e1_data):
            vr = lib.validate_engine1_run(
                r_obj,
                css_view=code,
                input_sha256=data_sha,
                c_sha256=c_sha,
                label=f"{cid}:data[{idx_r}]",
                sides=("Z", "X"),
                expected_maxw=spec["maxw"],
            )
            seen_sm.add(vr["run"]["sym_mode"])
            if dz_ref is None:
                dz_ref, dx_ref = vr["exact_d"]["Z"], vr["exact_d"]["X"]
            elif (vr["exact_d"]["Z"], vr["exact_d"]["X"]) != (dz_ref, dx_ref):
                raise ValueError(f"{cid}: Engine 1 data runs disagree across sym modes")
        if 1 not in seen_sm or (spec.get("sym0_check") and 0 not in seen_sm):
            raise ValueError(f"{cid}: missing required data sym_mode runs")
        if dz_ref is None or dx_ref is None:
            raise ValueError(f"{cid}: missing data distances")
        d_min = min(dz_ref, dx_ref)
        for dk, dv in (("exact_d_Z", dz_ref), ("exact_d_X", dx_ref), ("exact_d", d_min)):
            if not lib.strict_json_equal(entry[dk], dv):
                raise ValueError(f"{cid}: {dk} mismatch")
        if dz_ref != spec["expected_d_Z"] or dx_ref != spec["expected_d_X"]:
            raise ValueError(f"{cid}: data distances mismatch spec")
        if not lib.strict_json_equal(entry["kd2_over_n_str"], lib.fmt_fraction_dec(code["k"] * d_min * d_min, code["n"], 3)):
            raise ValueError(f"{cid}: kd2_over_n_str mismatch")
        if not lib.strict_json_equal(entry["rate_str"], lib.fmt_fraction_dec(code["k"], code["n"], 4)):
            raise ValueError(f"{cid}: rate_str mismatch")

        # Validate exactB data runs
        parity_z = lib.all_ones_in_rowspace(code["hx_masks"], code["n"])
        parity_x = lib.all_ones_in_rowspace(code["hz_masks"], code["n"])
        for side, d_side, parity in (("Z", dz_ref, parity_z), ("X", dx_ref, parity_x)):
            for w_chk, exp_tok in ((d_side - 1, "none"), (d_side, "yes")):
                key = (cid, "data", side, w_chk)
                if key not in xb_by_key:
                    raise ValueError(f"{cid}: missing exactB data run {key!r}")
                lib.validate_exactb_run(
                    xb_by_key[key],
                    css_view=code,
                    code_id=cid,
                    target="data",
                    side=side,
                    expected_w=w_chk,
                    expected=exp_tok,
                    parity=parity,
                )
                expected_xb_count += 1

        # Validate X-metacheck & Z-metacheck proofs
        for m_side, m_key, m_inp_rel_k, m_inp_sha_k, m_runs_k, m_d_k, m_exp_k, raw_m in (
            ("X", "meta_x_css", "meta_x_input_relpath", "meta_x_input_sha256", "engine1_meta_x_runs", "exact_d_MX_hom", "expected_d_MX_hom", code["mx"]),
            ("Z", "meta_z_css", "meta_z_input_relpath", "meta_z_input_sha256", "engine1_meta_z_runs", "exact_d_MZ_hom", "expected_d_MZ_hom", code["mz"]),
        ):
            m_css = code[m_key]
            target_lbl = f"meta_{m_side}"
            if m_css is not None:
                exp_m_rel = f"data/single_shot_4d_metacheck/inputs/{cid}_{target_lbl}.txt"
                if not lib.strict_json_equal(entry[m_inp_rel_k], exp_m_rel):
                    raise ValueError(f"{cid}: {m_inp_rel_k} mismatch")
                m_path = root / exp_m_rel
                lib.reject_symlink_path(m_path)
                m_raw = m_path.read_bytes()
                if m_raw != lib.format_engine1_input(m_css).encode("ascii"):
                    raise ValueError(f"{cid}: {target_lbl} canonical input raw bytes mismatch")
                m_sha = lib.sha256_bytes(m_raw)
                if not lib.strict_json_equal(entry[m_inp_sha_k], m_sha):
                    raise ValueError(f"{cid}: {m_inp_sha_k} mismatch")

                e1_m = entry[m_runs_k]
                want_m_runs = 2 if spec.get("sym0_check") else 1
                if not isinstance(e1_m, list) or len(e1_m) != want_m_runs:
                    raise ValueError(f"{cid}: {m_runs_k} count mismatch")
                seen_msm: set[int] = set()
                dm_ref: int | None = None
                for idx_r, r_obj in enumerate(e1_m):
                    vm = lib.validate_engine1_run(
                        r_obj,
                        css_view=m_css,
                        input_sha256=m_sha,
                        c_sha256=c_sha,
                        label=f"{cid}:{target_lbl}[{idx_r}]",
                        sides=("Z",),
                        expected_maxw=spec["meta_maxw"],
                    )
                    seen_msm.add(vm["run"]["sym_mode"])
                    if dm_ref is None:
                        dm_ref = vm["exact_d"]["Z"]
                    elif vm["exact_d"]["Z"] != dm_ref:
                        raise ValueError(f"{cid}: {target_lbl} Engine 1 runs disagree across sym modes")
                if 1 not in seen_msm or (spec.get("sym0_check") and 0 not in seen_msm):
                    raise ValueError(f"{cid}: missing required {target_lbl} sym_mode runs")
                if dm_ref is None or not lib.strict_json_equal(entry[m_d_k], dm_ref):
                    raise ValueError(f"{cid}: {m_d_k} mismatch")
                if not lib.strict_json_equal(dm_ref, spec[m_exp_k]):
                    raise ValueError(f"{cid}: {m_d_k} != spec {spec[m_exp_k]}")

                m_par = lib.all_ones_in_rowspace(m_css["hx_masks"], m_css["n"])
                for w_chk, exp_tok in ((dm_ref - 1, "none"), (dm_ref, "yes")):
                    key = (cid, target_lbl, "Z", w_chk)
                    if key not in xb_by_key:
                        raise ValueError(f"{cid}: missing exactB {target_lbl} run {key!r}")
                    lib.validate_exactb_run(
                        xb_by_key[key],
                        css_view=m_css,
                        code_id=cid,
                        target=target_lbl,
                        side="Z",
                        expected_w=w_chk,
                        expected=exp_tok,
                        parity=m_par,
                    )
                    expected_xb_count += 1
            else:
                want_tok = META_NONE_TOKEN if raw_m is None else META_EXACT_TOKEN
                if (
                    entry[m_inp_rel_k] is not None
                    or entry[m_inp_sha_k] is not None
                    or not lib.strict_json_equal(entry[m_runs_k], [])
                    or not lib.strict_json_equal(entry[m_d_k], want_tok)
                    or not lib.strict_json_equal(spec[m_exp_k], want_tok)
                ):
                    raise ValueError(f"{cid}: {target_lbl} exact/none metadata mismatch")

        # Recompute exact confinement profile & fold-transversal duality from scratch
        recomp_conf = lib.compute_exact_confinement(code, max_w=3, d_z=dz_ref, d_x=dx_ref)
        if not lib.strict_json_equal(entry["confinement"], recomp_conf):
            raise ValueError(f"{cid}: confinement profile does not match fresh exact recomputation")
        recomp_fold = lib.verify_fold_transversal_duality(code)
        if not lib.strict_json_equal(entry["fold_duality"], recomp_fold):
            raise ValueError(f"{cid}: fold_duality does not match fresh exact recomputation")

    # Verify exact canonical inputs directory contents (zero stray files)
    actual_inputs = sorted(p.name for p in (ddir / "inputs").iterdir() if p.is_file())
    expected_inputs = _expected_input_filenames(specs)
    if actual_inputs != expected_inputs:
        raise ValueError(f"canonical inputs directory mismatch: {actual_inputs!r} != {expected_inputs!r}")

    if len(xb_by_key) != expected_xb_count:
        raise ValueError(f"exactB run count mismatch: {len(xb_by_key)} != {expected_xb_count}")

    # 6. Verify summary via strict_json_equal and enforce non-dominance gates
    expected_summary = _compute_summary(entries, expected_xb_count)
    if not lib.strict_json_equal(frontier["summary"], expected_summary):
        raise ValueError("frontier.summary does not match exact recomputed summary")
    if expected_summary["all_connected"] is not True:
        raise ValueError("not all codes are Tanner-connected")
    if expected_summary["new_frontier_mutually_nondominated_5tuple"] is not True:
        raise ValueError("new frontier codes are not mutually non-dominated on (w_stab, n, k, d, d_M)")
    if expected_summary["new_koszul_mutually_nondominated_4tuple"] is not True:
        raise ValueError("new Koszul frontier codes are not mutually non-dominated on (w_stab, n, k, d)")
    if expected_summary["new_frontier_nondominated_vs_published_baselines"] is not True:
        raise ValueError("a new frontier code is dominated by a published baseline")

    return {"prior_art": prior, "frontier": frontier, "exactb": xb}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Single-Shot 4D Quadcycle & Metacheck Frontier Certifier")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build", help="Generate prior_art_pin.json and canonical Engine 1 inputs")
    p_cert = sub.add_parser(
        "certify",
        help="Stage & compile Engine 1 + SHA-256-verified exactB.c from source and run full dual-prover live certification",
    )
    p_cert.add_argument("--exactb-source", type=Path, required=True, help="Path to pinned exactB.c source")
    p_cert.add_argument("--engine1-threads", type=int, default=2, help="Engine 1 worker threads (default 2)")
    sub.add_parser("verify", help="Fail-closed offline verification of all artifacts, chain complexes, witnesses, and proofs")

    args = parser.parse_args(argv)
    if args.cmd == "build":
        cmd_build()
    elif args.cmd == "certify":
        cmd_certify(args.exactb_source, args.engine1_threads)
    elif args.cmd == "verify":
        res = verify_all()
        s = res["frontier"]["summary"]
        print(
            f"VERIFIED OK (offline artifact + chain-complex + confinement + fold-duality + {s['exactb_total_runs']}-run exactB check): "
            f"{s['total_codes']} codes ({s['baseline_count']} published baselines + "
            f"{s['new_frontier_count']} mutually non-dominated new 4D single-shot frontier codes). "
            f"For full live source-compiled replay run: scripts/single_shot_4d_certify.py certify --exactb-source <exactB.c>"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
