"""Build, dual-prover exact-certify, and fail-closed verify the Weight-3 Gauge CSS Subsystem qLDPC frontier.

Zero floating-point arithmetic, zero ``assert`` statements, strict JSON I/O,
complete recursive exact schema enforcement across ALL JSON artifacts
(``prior_art_pin.json``, ``frontier.json``, ``crosscheck_exactB.json``),
source-staged compilation of both Engine 1 and pinned third-party ``exactB.c``
(zero TOCTOU, zero untrusted binary CLI flags), and from-scratch exact GF(2)
verification of all four distances (d_X^dressed, d_Z^dressed, d_X^bare, d_Z^bare)
across all 8 published subsystem baselines and all 12 new mutually non-dominated
Weight-3 Subsystem Lifted Product (W3SLP) frontier codes.

Usage:
  uv run --python 3.12 python scripts/weight3_subsystem_certify.py build
  uv run --python 3.12 python scripts/weight3_subsystem_certify.py certify \
      --exactb-source /path/to/exactB.c --threads 2
  uv run --python 3.12 python -O -W error scripts/weight3_subsystem_certify.py verify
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

from scripts import weight3_subsystem_lib as lib

DATA_DIR = ROOT / "data" / "weight3_subsystem_qldpc"
INPUTS_DIR = DATA_DIR / "inputs"
PRIOR_ART_PATH = DATA_DIR / "prior_art_pin.json"
OUT_FRONTIER = DATA_DIR / "frontier.json"
OUT_EXACTB = DATA_DIR / "crosscheck_exactB.json"
C_ENGINE1_SOURCE = ROOT / "scripts" / "certify_weight3_subsystem_exact.c"
LIB_SOURCE = ROOT / "scripts" / "weight3_subsystem_lib.py"
CERTIFY_SOURCE = ROOT / "scripts" / "weight3_subsystem_certify.py"

FRONTIER_SCHEMA_ID = "qc-lab/weight3-subsystem-qldpc-frontier/v1"
EXACTB_SCHEMA_ID = "qc-lab/weight3-subsystem-qldpc-exactB-crosscheck/v1"
PRIOR_ART_SCHEMA_ID = "qc-lab/weight3-subsystem-qldpc-prior-art/v1"

_EXACTB_RAW_RESULT_RE = re.compile(
    r"^RESULT side=([ZX]) W=(\d+) searched=(\d+) found=(none|yes) "
    r"nodes=(\d+) generated=(\d+) leaves=(\d+) "
    r"wall=\S+ cpu=\S+ setup=\S+ threads=(\d+)\Z"
)

# ==================== Complete Recursive Exact JSON Schemas ====================

_PRIOR_PAPER_SCHEMA: dict[str, Any] = {
    "id": lib.S_NONEMPTY_STR,
    "arxiv": lib.S_NONEMPTY_STR,
    "title": lib.S_NONEMPTY_STR,
    "authors": ("nonempty_list", lib.S_NONEMPTY_STR),
    "venue": lib.S_NONEMPTY_STR,
    "published_date": lib.S_NONEMPTY_STR,
    "updated_date": lib.S_NONEMPTY_STR,
    "verified_from": lib.S_NONEMPTY_STR,
    "relevance": lib.S_NONEMPTY_STR,
}

_PRIOR_PUBLISHED_CODE_SCHEMA: dict[str, Any] = {
    "name": lib.S_NONEMPTY_STR,
    "source_id": lib.S_NONEMPTY_STR,
    "family": lib.S_NONEMPTY_STR,
    "n": lib.S_POS_INT,
    "k": lib.S_POS_INT,
    "g": lib.S_OPT_INT,
    "d_dressed": lib.S_POS_INT,
    "w_g": lib.S_POS_INT,
    "w_s_max": lib.S_OPT_INT,
    "kd2_over_n_str": lib.S_NONEMPTY_STR,
    "certified_in_track": lib.S_BOOL,
    "note": lib.S_NONEMPTY_STR,
}

PRIOR_ART_SCHEMA: dict[str, Any] = {
    "schema": lib.S_NONEMPTY_STR,
    "track": lib.S_NONEMPTY_STR,
    "verified_on": lib.S_NONEMPTY_STR,
    "papers": ("nonempty_list", _PRIOR_PAPER_SCHEMA),
    "published_reference_codes": ("nonempty_list", _PRIOR_PUBLISHED_CODE_SCHEMA),
}

_ENGINE1_LEVEL_SCHEMA: dict[str, Any] = {
    "w": lib.S_POS_INT,
    "tasks": lib.S_NONNEG_INT,
    "tasks_done": lib.S_NONNEG_INT,
    "nodes": lib.S_NONNEG_INT,
    "found": lib.S_BOOL,
    "elapsed_ms": lib.S_NONNEG_INT,
}

_ENGINE1_SECTOR_SCHEMA: dict[str, Any] = {
    "side": ("enum", {"Z", "X"}),
    "exact_d": lib.S_POS_INT,
    "proven_lb": lib.S_POS_INT,
    "complete": lib.S_BOOL,
    "total_nodes": lib.S_POS_INT,
    "elapsed_ms": lib.S_NONNEG_INT,
    "witness": ("nonempty_list", lib.S_NONNEG_INT),
    "levels": ("nonempty_list", _ENGINE1_LEVEL_SCHEMA),
}

_ENGINE1_INSTANCE_SCHEMA: dict[str, Any] = {
    "engine": lib.S_NONEMPTY_STR,
    "n": lib.S_POS_INT,
    "mx": lib.S_POS_INT,
    "mz": lib.S_POS_INT,
    "rank_x": lib.S_POS_INT,
    "rank_z": lib.S_POS_INT,
    "k": lib.S_POS_INT,
    "max_rw_x": lib.S_POS_INT,
    "max_rw_z": lib.S_POS_INT,
    "automorphism_gens": lib.S_NONNEG_INT,
    "automorphism_orbits": lib.S_POS_INT,
    "sym_mode": lib.S_NONNEG_INT,
    "threads": lib.S_POS_INT,
    "split_depth": lib.S_NONNEG_INT,
    "maxw": lib.S_POS_INT,
    "input_sha256": lib.S_SHA256,
    "sector_Z": _ENGINE1_SECTOR_SCHEMA,
    "sector_X": _ENGINE1_SECTOR_SCHEMA,
}

_CODE_ENTRY_SCHEMA: dict[str, Any] = {
    "code_id": lib.S_NONEMPTY_STR,
    "role": ("enum", {"baseline", "new_frontier"}),
    "family": ("enum", {"bacon_shor", "bravyi_planar_ssc", "bravyi_stc", "shp_simplex7", "hb_hyp64_pgl25", "w3slp"}),
    "label": lib.S_NONEMPTY_STR,
    "source_ref": lib.S_NONEMPTY_STR,
    "n": lib.S_POS_INT,
    "k": lib.S_POS_INT,
    "g": lib.S_POS_INT,
    "d_x_dressed": lib.S_POS_INT,
    "d_z_dressed": lib.S_POS_INT,
    "d_dressed": lib.S_POS_INT,
    "d_x_bare": lib.S_POS_INT,
    "d_z_bare": lib.S_POS_INT,
    "d_bare": lib.S_POS_INT,
    "kd2_num": lib.S_POS_INT,
    "kd2_over_n_str": lib.S_NONEMPTY_STR,
    "rank_gx": lib.S_POS_INT,
    "rank_gz": lib.S_POS_INT,
    "rank_sx": lib.S_POS_INT,
    "rank_sz": lib.S_POS_INT,
    "num_gx_rows": lib.S_POS_INT,
    "num_gz_rows": lib.S_POS_INT,
    "num_sx_rows": lib.S_POS_INT,
    "num_sz_rows": lib.S_POS_INT,
    "w_gx": lib.S_POS_INT,
    "w_gz": lib.S_POS_INT,
    "w_g": lib.S_POS_INT,
    "deg_gx_max": lib.S_POS_INT,
    "deg_gz_max": lib.S_POS_INT,
    "deg_g_max": lib.S_POS_INT,
    "w_sx_min": lib.S_POS_INT,
    "w_sx_max": lib.S_POS_INT,
    "w_sz_min": lib.S_POS_INT,
    "w_sz_max": lib.S_POS_INT,
    "w_s_max": lib.S_POS_INT,
    "tanner_connected": lib.S_BOOL,
    "aut_gens_count": lib.S_NONNEG_INT,
    "aut_orbits": lib.S_POS_INT,
    "has_fold_hadamard": lib.S_BOOL,
    "xfix_input_rel": lib.S_NONEMPTY_STR,
    "xfix_input_sha256": lib.S_SHA256,
    "zfix_input_rel": lib.S_NONEMPTY_STR,
    "zfix_input_sha256": lib.S_SHA256,
    "engine1_xfix": _ENGINE1_INSTANCE_SCHEMA,
    "engine1_zfix": _ENGINE1_INSTANCE_SCHEMA,
}

FRONTIER_SCHEMA: dict[str, Any] = {
    "schema": lib.S_NONEMPTY_STR,
    "track": lib.S_NONEMPTY_STR,
    "prior_art_sha256": lib.S_SHA256,
    "engine1_source_sha256": lib.S_SHA256,
    "lib_source_sha256": lib.S_SHA256,
    "certify_source_sha256": lib.S_SHA256,
    "summary": {
        "total_codes": lib.S_POS_INT,
        "baseline_count": lib.S_POS_INT,
        "new_frontier_count": lib.S_POS_INT,
        "new_frontier_fold_hadamard_count": lib.S_NONNEG_INT,
        "max_new_w_g": lib.S_POS_INT,
        "min_new_n": lib.S_POS_INT,
        "max_new_n": lib.S_POS_INT,
        "max_new_k": lib.S_POS_INT,
        "max_new_d_dressed": lib.S_POS_INT,
        "max_new_d_bare": lib.S_POS_INT,
        "best_new_kd2_over_n_code": lib.S_NONEMPTY_STR,
        "best_new_kd2_over_n_str": lib.S_NONEMPTY_STR,
        "engine1_total_sectors": lib.S_POS_INT,
        "exactb_total_runs": lib.S_POS_INT,
    },
    "codes": ("nonempty_list", _CODE_ENTRY_SCHEMA),
}

_EXACTB_RUN_SCHEMA: dict[str, Any] = {
    "side": ("enum", {"Z", "X"}),
    "W": lib.S_POS_INT,
    "searched": lib.S_POS_INT,
    "found": ("enum", {"none", "yes"}),
    "nodes": lib.S_NONNEG_INT,
    "generated": lib.S_NONNEG_INT,
    "leaves": lib.S_NONNEG_INT,
    "threads": lib.S_POS_INT,
    "result_line": lib.S_NONEMPTY_STR,
    "conclusion": lib.S_NONEMPTY_STR,
    "word_line": lib.S_OPT_STR,
    "witness": ("optional", ("nonempty_list", lib.S_NONNEG_INT)),
}

_EXACTB_CODE_SCHEMA: dict[str, Any] = {
    "code_id": lib.S_NONEMPTY_STR,
    "n": lib.S_POS_INT,
    "k": lib.S_POS_INT,
    "g": lib.S_POS_INT,
    "xfix_input_sha256": lib.S_SHA256,
    "zfix_input_sha256": lib.S_SHA256,
    "d_x_dressed": lib.S_POS_INT,
    "d_z_dressed": lib.S_POS_INT,
    "d_x_bare": lib.S_POS_INT,
    "d_z_bare": lib.S_POS_INT,
    "d_x_dressed_lb": _EXACTB_RUN_SCHEMA,
    "d_x_dressed_ub": _EXACTB_RUN_SCHEMA,
    "d_z_dressed_lb": _EXACTB_RUN_SCHEMA,
    "d_z_dressed_ub": _EXACTB_RUN_SCHEMA,
    "d_x_bare_lb": _EXACTB_RUN_SCHEMA,
    "d_x_bare_ub": _EXACTB_RUN_SCHEMA,
    "d_z_bare_lb": _EXACTB_RUN_SCHEMA,
    "d_z_bare_ub": _EXACTB_RUN_SCHEMA,
}

EXACTB_SCHEMA: dict[str, Any] = {
    "schema": lib.S_NONEMPTY_STR,
    "track": lib.S_NONEMPTY_STR,
    "frontier_sha256": lib.S_SHA256,
    "exactb_pin": {
        "repo": lib.S_NONEMPTY_STR,
        "commit": lib.S_HEX40,
        "file": lib.S_NONEMPTY_STR,
        "license": lib.S_NONEMPTY_STR,
        "source_sha256": lib.S_SHA256,
        "compile_flags": ("nonempty_list", lib.S_NONEMPTY_STR),
        "threads": lib.S_POS_INT,
    },
    "total_runs": lib.S_POS_INT,
    "codes": ("nonempty_list", _EXACTB_CODE_SCHEMA),
}


# ==================== Step 0 Prior-Art Pin (Live arXiv API Verified) ====================


def build_prior_art_pin() -> dict[str, Any]:
    """Primary arXiv API + LaTeX-verified prior-art ledger for weight-3 subsystem qLDPC codes."""
    return {
        "schema": PRIOR_ART_SCHEMA_ID,
        "track": "qc-weight3-subsystem-qldpc-frontier",
        "verified_on": "2026-12-08",
        "papers": [
            {
                "id": "bacon_2006",
                "arxiv": "quant-ph/0506023v4",
                "title": "Operator Quantum Error Correcting Subsystems for Self-Correcting Quantum Memories",
                "authors": ["Dave Bacon"],
                "venue": "Phys. Rev. A 73, 012340 (2006)",
                "published_date": "2005-06-02",
                "updated_date": "2005-07-04",
                "verified_from": "arXiv export API live query (2026-12-08)",
                "relevance": "Introduces 2D Bacon-Shor subsystem codes [[L^2, 1, (L-1)^2, L]] with weight-2 gauge checks and weight-2L stabilizers.",
            },
            {
                "id": "bacon_casaccino_2006",
                "arxiv": "quant-ph/0610088v2",
                "title": "Quantum Error Correcting Subsystem Codes From Two Classical Linear Codes",
                "authors": ["Dave Bacon", "Andrea Casaccino"],
                "venue": "arXiv:quant-ph/0610088v2 (2006)",
                "published_date": "2006-10-11",
                "updated_date": "2006-10-17",
                "verified_from": "arXiv export API live query (2026-12-08)",
                "relevance": "Introduces the subsystem product of two classical codes (later termed Subsystem Hypergraph Product, SHP).",
            },
            {
                "id": "bravyi_2011",
                "arxiv": "1008.1029v1",
                "title": "Subsystem codes with spatially local generators",
                "authors": ["Sergey Bravyi"],
                "venue": "Phys. Rev. A 83, 012320 (2011)",
                "published_date": "2010-08-05",
                "updated_date": "2010-08-05",
                "verified_from": "arXiv export API live query (2026-12-08)",
                "relevance": "Establishes 2D local subsystem code tradeoff bounds (kd <= O(n)) and Bravyi-Bacon-Shor subsystem codes.",
            },
            {
                "id": "bravyi_et_al_2013",
                "arxiv": "1207.1443v2",
                "title": "Subsystem surface codes with three-qubit check operators",
                "authors": [
                    "Sergey Bravyi",
                    "Guillaume Duclos-Cianci",
                    "David Poulin",
                    "Martin Suchara",
                ],
                "venue": "Quant. Inf. Comp. Vol. 13, No. 11&12, pp0963-0985 (2013)",
                "published_date": "2012-07-05",
                "updated_date": "2013-12-17",
                "verified_from": "arXiv export API + primary LaTeX source newcode-v4.tex Sections 2 & 4",
                "relevance": "Introduces the weight-3 Subsystem Toric Code [[3L^2, 2, L^2, L]] and Planar Subsystem Surface Code [[3L^2-2L, 1, (L-1)^2, L]] with w_G=3 and w_S=6.",
            },
            {
                "id": "bombin_2015",
                "arxiv": "1311.0879v6",
                "title": "Gauge Color Codes: Optimal Transversal Gates and Gauge Fixing in Topological Stabilizer Codes",
                "authors": ["H. Bombin"],
                "venue": "New J. Phys. 17 (2015) 083002",
                "published_date": "2013-11-04",
                "updated_date": "2015-08-06",
                "verified_from": "arXiv export API live query (2026-12-08)",
                "relevance": "3D Gauge Color Code using 4- and 6-qubit gauge measurements (w_G <= 6, Sections III-IV; contrasted against our strict w_G <= 3 requirement).",
            },
            {
                "id": "li_compass_2019",
                "arxiv": "1809.01193v2",
                "title": "2-D Compass Codes",
                "authors": ["Muyuan Li", "Daniel Miller", "Michael Newman", "Yukai Wu", "Kenneth R. Brown"],
                "venue": "Phys. Rev. X 9, 021041 (2019)",
                "published_date": "2018-09-04",
                "updated_date": "2018-11-19",
                "verified_from": "arXiv export API live query (2026-12-08)",
                "relevance": "Interpolates between Bacon-Shor and rotated surface codes via gauge fixing on 2D square lattices.",
            },
            {
                "id": "li_yoder_2020",
                "arxiv": "2002.06257v1",
                "title": "A Numerical Study of Bravyi-Bacon-Shor and Subsystem Hypergraph Product Codes",
                "authors": ["Muyuan Li", "Theodore J. Yoder"],
                "venue": "arXiv:2002.06257v1 (2020)",
                "published_date": "2020-02-14",
                "updated_date": "2020-02-14",
                "verified_from": "arXiv export API + primary LaTeX source main.tex",
                "relevance": "Analyzes Bravyi-Bacon-Shor [[21, 4, 3]] (w_G=2) and SHP [[49, 16, 3]] (w_G=4 from [7,4,3] Hamming); shows SHP stabilizer weights scale with distance.",
            },
            {
                "id": "higgott_breuckmann_2021",
                "arxiv": "2010.09626v2",
                "title": "Subsystem codes with high thresholds by gauge fixing and reduced qubit overhead",
                "authors": ["Oscar Higgott", "Nikolas P. Breuckmann"],
                "venue": "Phys. Rev. X 11, 031039 (2021)",
                "published_date": "2020-10-19",
                "updated_date": "2021-10-15",
                "verified_from": "arXiv export API + primary LaTeX source topological_subsystem.tex Tables 1-6",
                "relevance": "Constructs finite-rate weight-3 subsystem hyperbolic/semi-hyperbolic codes including [[384, 66, 4]] and [[8064, 338, 10]], and introduces gauge-fixing schedules.",
            },
            {
                "id": "kubica_vasmer_2022",
                "arxiv": "2106.02621v1",
                "title": "Single-shot quantum error correction with the three-dimensional subsystem toric code",
                "authors": ["Aleksander Kubica", "Michael Vasmer"],
                "venue": "Nature Communications 13, 6272 (2022)",
                "published_date": "2021-06-04",
                "updated_date": "2021-06-04",
                "verified_from": "arXiv export API live query (2026-12-08)",
                "relevance": "3D Subsystem Toric Code with weight-3 checks achieving single-shot QEC at zero asymptotic rate (n = Theta(L^3)).",
            },
            {
                "id": "novak_rengaswamy_2024",
                "arxiv": "2404.18302v1",
                "title": "GNarsil: Splitting Stabilizers into Gauges",
                "authors": ["Oskar Novak", "Narayanan Rengaswamy"],
                "venue": "arXiv:2404.18302v1 (2024)",
                "published_date": "2024-04-28",
                "updated_date": "2024-04-28",
                "verified_from": "arXiv export API live query (2026-12-08)",
                "relevance": "Introduces Subsystem Lifted Product (SLP) codes (Sec. III.C Eq. (16) & Sec. III.D, including Sec. III.D.1 Eq. (21)'s three-monomial-per-row circulant base), a [[775, 124, 20]] Tanner SLP code (weight-5 gauges with an exception noted in the abstract; stabilizer weights 120, 310, 465), and a [[9, 1, 2, 2]] weight-3 rotated surface subsystem code.",
            },
            {
                "id": "wang_liu_li_2026",
                "arxiv": "2601.15446v1",
                "title": "Check-weight-constrained quantum codes: Bounds and examples",
                "authors": ["Lily Wang", "Andy Zeyi Liu", "Ray Li", "Aleksander Kubica", "Shouzhen Gu"],
                "venue": "arXiv:2601.15446v1 (2026)",
                "published_date": "2026-01-21",
                "updated_date": "2026-01-21",
                "verified_from": "arXiv export API + primary LaTeX source paper.tex",
                "relevance": "Studies check-weight-constrained stabilizer qLDPC codes (weight 6-16 Quantum Tanner examples); contrasts stabilizer check-weight bottlenecks against weight-3 subsystem gauges.",
            },
            {
                "id": "liang_chen_2026",
                "arxiv": "2605.04151v1",
                "title": "Topological subsystem bivariate bicycle codes with four-qubit check operators",
                "authors": ["Zijian Liang", "Yu-An Chen"],
                "venue": "arXiv:2605.04151v1 (2026)",
                "published_date": "2026-05-05",
                "updated_date": "2026-05-05",
                "verified_from": "arXiv export API + primary LaTeX source main.tex Tables 1 & 2",
                "relevance": "Constructs 3-block weight-4 Subsystem Bivariate Bicycle (SBB) codes up to [[108, 12, 6]] and [[126, 14, 6]] (kd^2/n <= 4.00, w_G=4, w_S=12); our weight-3 W3SLP frontier surpasses their kd^2/n at strictly lower w_G=3.",
            },
        ],
        "published_reference_codes": [
            {
                "name": "BaconShor_L4",
                "source_id": "bacon_2006",
                "family": "bacon_shor",
                "n": 16,
                "k": 1,
                "g": 9,
                "d_dressed": 4,
                "w_g": 2,
                "w_s_max": 8,
                "kd2_over_n_str": "1.000",
                "certified_in_track": True,
                "note": "Exact-certified baseline BS_L4.",
            },
            {
                "name": "BaconShor_L5",
                "source_id": "bacon_2006",
                "family": "bacon_shor",
                "n": 25,
                "k": 1,
                "g": 16,
                "d_dressed": 5,
                "w_g": 2,
                "w_s_max": 10,
                "kd2_over_n_str": "1.000",
                "certified_in_track": True,
                "note": "Exact-certified baseline BS_L5.",
            },
            {
                "name": "Bravyi_SSC_L3",
                "source_id": "bravyi_et_al_2013",
                "family": "bravyi_planar_ssc",
                "n": 21,
                "k": 1,
                "g": 4,
                "d_dressed": 3,
                "w_g": 3,
                "w_s_max": 6,
                "kd2_over_n_str": "0.429",
                "certified_in_track": True,
                "note": "Exact-certified planar subsystem surface code [[3L^2-2L, 1, (L-1)^2, L]] at L=3.",
            },
            {
                "name": "Bravyi_SSC_L5",
                "source_id": "bravyi_et_al_2013",
                "family": "bravyi_planar_ssc",
                "n": 65,
                "k": 1,
                "g": 16,
                "d_dressed": 5,
                "w_g": 3,
                "w_s_max": 6,
                "kd2_over_n_str": "0.385",
                "certified_in_track": True,
                "note": "Exact-certified planar subsystem surface code at L=5.",
            },
            {
                "name": "Bravyi_STC_L3",
                "source_id": "bravyi_et_al_2013",
                "family": "bravyi_stc",
                "n": 27,
                "k": 2,
                "g": 9,
                "d_dressed": 3,
                "w_g": 3,
                "w_s_max": 6,
                "kd2_over_n_str": "0.667",
                "certified_in_track": True,
                "note": "Exact-certified subsystem toric code [[3L^2, 2, L^2, L]] at L=3.",
            },
            {
                "name": "Bravyi_STC_L5",
                "source_id": "bravyi_et_al_2013",
                "family": "bravyi_stc",
                "n": 75,
                "k": 2,
                "g": 25,
                "d_dressed": 5,
                "w_g": 3,
                "w_s_max": 6,
                "kd2_over_n_str": "0.667",
                "certified_in_track": True,
                "note": "Exact-certified subsystem toric code at L=5.",
            },
            {
                "name": "SHP_Simplex7",
                "source_id": "bacon_casaccino_2006",
                "family": "shp_simplex7",
                "n": 49,
                "k": 9,
                "g": 16,
                "d_dressed": 4,
                "w_g": 3,
                "w_s_max": 12,
                "kd2_over_n_str": "2.939",
                "certified_in_track": True,
                "note": "Track-instantiated weight-3 SHP baseline from Bacon-Casaccino Sec. IV / Li-Yoder Sec. III using dual [7,3,4] simplex factors (distinct from Li-Yoder Sec. III.C's [7,4,3] Hamming [[49,16,3]]).",
            },
            {
                "name": "HB_Hyp64_PGL25",
                "source_id": "higgott_breuckmann_2021",
                "family": "hb_hyp64_pgl25",
                "n": 90,
                "k": 12,
                "g": 40,
                "d_dressed": 3,
                "w_g": 3,
                "w_s_max": 9,
                "kd2_over_n_str": "1.200",
                "certified_in_track": True,
                "note": "Track-instantiated compact {6,4} PGL(2,5) coset quotient baseline from Higgott-Breuckmann Sec. IV / Appendices B-D (distinct from the paper's published [[384,66,4]] and [[8064,338,10]]).",
            },
            {
                "name": "HB_Hyp84_384",
                "source_id": "higgott_breuckmann_2021",
                "family": "subsystem_hyperbolic",
                "n": 384,
                "k": 66,
                "g": None,
                "d_dressed": 4,
                "w_g": 3,
                "w_s_max": 12,
                "kd2_over_n_str": "2.750",
                "certified_in_track": False,
                "note": "Published {8,4} weight-3 subsystem hyperbolic code (arXiv:2010.09626v2; above n<=250 exact window).",
            },
            {
                "name": "HB_SemiHyp84_8064",
                "source_id": "higgott_breuckmann_2021",
                "family": "subsystem_semi_hyperbolic",
                "n": 8064,
                "k": 338,
                "g": None,
                "d_dressed": 10,
                "w_g": 3,
                "w_s_max": 12,
                "kd2_over_n_str": "4.191",
                "certified_in_track": False,
                "note": "Published l=2 {8,4} weight-3 subsystem semi-hyperbolic code (arXiv:2010.09626v2; n=8064).",
            },
            {
                "name": "LC_SBB_75",
                "source_id": "liang_chen_2026",
                "family": "subsystem_bb_w4",
                "n": 75,
                "k": 10,
                "g": None,
                "d_dressed": 5,
                "w_g": 4,
                "w_s_max": 12,
                "kd2_over_n_str": "3.333",
                "certified_in_track": False,
                "note": "Published weight-4 SBB comparator (arXiv:2605.04151v1 Table 1; w_G=4 > 3).",
            },
            {
                "name": "LC_SBB_108",
                "source_id": "liang_chen_2026",
                "family": "subsystem_bb_w4",
                "n": 108,
                "k": 12,
                "g": None,
                "d_dressed": 6,
                "w_g": 4,
                "w_s_max": 12,
                "kd2_over_n_str": "4.000",
                "certified_in_track": False,
                "note": "Published weight-4 SBB comparator (arXiv:2605.04151v1 Table 1; w_G=4 > 3).",
            },
            {
                "name": "LC_SBB_126",
                "source_id": "liang_chen_2026",
                "family": "subsystem_bb_w4",
                "n": 126,
                "k": 14,
                "g": None,
                "d_dressed": 6,
                "w_g": 4,
                "w_s_max": 12,
                "kd2_over_n_str": "4.000",
                "certified_in_track": False,
                "note": "Published weight-4 SBB comparator (arXiv:2605.04151v1 Table 1; w_G=4 > 3).",
            },
            {
                "name": "NR_Tanner_SLP_775",
                "source_id": "novak_rengaswamy_2024",
                "family": "subsystem_lifted_product_w5",
                "n": 775,
                "k": 124,
                "g": None,
                "d_dressed": 20,
                "w_g": 5,
                "w_s_max": None,
                "kd2_over_n_str": "64.000",
                "certified_in_track": False,
                "note": "Published weight-5 Tanner SLP comparator (arXiv:2404.18302v1; w_G=5 > 3 and n=775).",
            },
        ],
    }


# ==================== Source-Staged Compilation (ZERO TOCTOU) ====================

ENGINE1_COMPILE_FLAGS = [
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
]

EXACTB_COMPILE_FLAGS = [
    "-O3",
    "-fsanitize=undefined",
    "-fno-sanitize-recover=all",
    "-pthread",
]


def stage_and_compile_engines(
    stage_dir: Path,
    exactb_source_path: Path,
) -> tuple[Path, Path, str, str]:
    """Read both C sources ONCE, verify SHA-256, stage into private temp dir, and compile staged copies."""
    lib.reject_symlink_path(C_ENGINE1_SOURCE)
    lib.reject_symlink_path(exactb_source_path)

    e1_bytes = C_ENGINE1_SOURCE.read_bytes()
    e1_sha = lib.sha256_bytes(e1_bytes)
    if e1_sha != lib.ENGINE1_EXPECTED_SHA256:
        raise ValueError(f"Engine 1 SHA-256 mismatch: {e1_sha} != {lib.ENGINE1_EXPECTED_SHA256}")
    xb_bytes = exactb_source_path.read_bytes()
    xb_sha = lib.sha256_bytes(xb_bytes)
    if xb_sha != lib.EXACTB_EXPECTED_SHA256:
        raise ValueError(f"exactB.c SHA-256 mismatch: {xb_sha} != {lib.EXACTB_EXPECTED_SHA256}")

    staged_e1 = stage_dir / "certify_weight3_subsystem_exact.c"
    staged_xb = stage_dir / "exactB.c"
    staged_e1.write_bytes(e1_bytes)
    staged_xb.write_bytes(xb_bytes)

    bin_e1 = stage_dir / "engine1"
    bin_xb = stage_dir / "exactB"

    p1 = subprocess.run(
        ["gcc", *ENGINE1_COMPILE_FLAGS, "-o", str(bin_e1), str(staged_e1)],
        capture_output=True,
        text=True,
    )
    if p1.returncode != 0:
        raise RuntimeError(f"Engine 1 compilation failed: rc={p1.returncode} stderr={p1.stderr!r}")

    p2 = subprocess.run(
        ["gcc", *EXACTB_COMPILE_FLAGS, "-o", str(bin_xb), str(staged_xb)],
        capture_output=True,
        text=True,
    )
    if p2.returncode != 0:
        raise RuntimeError(f"exactB compilation failed: rc={p2.returncode} stderr={p2.stderr!r}")

    return bin_e1, bin_xb, e1_sha, xb_sha


def run_engine1_on_input(bin_e1: Path, input_path: Path, maxw: int, threads: int) -> dict[str, Any]:
    cmd = [
        str(bin_e1),
        "--input",
        str(input_path),
        "--maxw",
        str(maxw),
        "--threads",
        str(threads),
        "--split-depth",
        "4",
        "--sym-mode",
        "1",
        "--side",
        "both",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Engine 1 failed on {input_path.name}: rc={proc.returncode} stderr={proc.stderr!r}")
    out = lib.loads_strict_json(proc.stdout.strip())
    if not isinstance(out, dict):
        raise RuntimeError(f"Engine 1 output is not a JSON object for {input_path.name}")
    return out


def run_exactb_single(
    bin_xb: Path,
    hx_path: Path,
    hz_path: Path,
    group_path: Path | None,
    side: str,
    w_target: int,
    expected_found: str,
    label: str,
) -> dict[str, Any]:
    cmd = [
        str(bin_xb),
        str(hx_path),
        str(hz_path),
        "--side",
        side,
        "--W",
        str(w_target),
        "--threads",
        "1",
    ]
    if group_path is not None:
        cmd.extend(["--group", str(group_path)])
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"{label}: exactB failed rc={proc.returncode} stderr={proc.stderr!r}")

    res_raw: str | None = None
    word_line: str | None = None
    concl_line: str | None = None
    for line in proc.stdout.splitlines():
        if line.startswith("RESULT "):
            if res_raw is not None:
                raise RuntimeError(f"{label}: duplicate RESULT line in exactB output")
            res_raw = line
        elif line.startswith("WORD "):
            if word_line is not None:
                raise RuntimeError(f"{label}: duplicate WORD line in exactB output")
            word_line = line
        elif line.startswith("CONCLUSION: "):
            if concl_line is not None:
                raise RuntimeError(f"{label}: duplicate CONCLUSION line in exactB output")
            concl_line = line
    if res_raw is None:
        raise RuntimeError(f"{label}: missing RESULT line in exactB output")
    if concl_line is None:
        raise RuntimeError(f"{label}: missing CONCLUSION line in exactB output")

    m = _EXACTB_RAW_RESULT_RE.match(res_raw)
    if m is None:
        raise RuntimeError(f"{label}: unexpected exactB RESULT format: {res_raw!r}")
    got_side = m.group(1)
    got_w = int(m.group(2))
    got_searched = int(m.group(3))
    got_found = m.group(4)
    got_nodes = int(m.group(5))
    got_gen = int(m.group(6))
    got_leaves = int(m.group(7))
    got_threads = int(m.group(8))
    if got_found != expected_found:
        raise RuntimeError(f"{label}: exactB found={got_found!r} != expected {expected_found!r}")

    canonical_result = (
        f"RESULT side={got_side} W={got_w} searched={got_searched} found={got_found} "
        f"nodes={got_nodes} generated={got_gen} leaves={got_leaves} threads={got_threads}"
    )
    witness: list[int] | None = None
    if expected_found == "yes":
        if word_line is None:
            raise RuntimeError(f"{label}: exactB found=yes without WORD line")
        witness = lib.parse_exactb_word_line(word_line, w_target, label)
    else:
        if word_line is not None:
            raise RuntimeError(f"{label}: exactB found=none with unexpected WORD line")

    return {
        "side": got_side,
        "W": got_w,
        "searched": got_searched,
        "found": got_found,
        "nodes": got_nodes,
        "generated": got_gen,
        "leaves": got_leaves,
        "threads": got_threads,
        "result_line": canonical_result,
        "conclusion": concl_line,
        "word_line": word_line,
        "witness": witness,
    }


# ==================== Build, Certify & Fail-Closed Verify ====================


def cmd_build() -> None:
    """Write Step 0 prior_art_pin.json and canonical Engine 1 inputs (*.txt) for all 20 codes."""
    prior = build_prior_art_pin()
    lib.validate_schema(prior, PRIOR_ART_SCHEMA, "prior_art_pin")
    lib.write_strict_json_atomic(PRIOR_ART_PATH, prior)

    INPUTS_DIR.mkdir(parents=True, exist_ok=True)
    catalog = lib.get_code_catalog()
    for spec in catalog:
        cid = spec["code_id"]
        built = lib.build_code_from_spec(spec)
        info = lib.analyze_subsystem_code(
            built["gx"],
            built["gz"],
            built["sx"],
            built["sz"],
            built["n"],
            built["aut_gens"],
            built["hadamard_tau"],
        )
        if not info["tanner_connected"]:
            raise RuntimeError(f"{cid}: Tanner graph is disconnected")
        xfix_txt = lib.format_engine1_input(built["gx"], built["sz"], built["n"], built["aut_gens"])
        zfix_txt = lib.format_engine1_input(built["sx"], built["gz"], built["n"], built["aut_gens"])
        lib.write_text_atomic(INPUTS_DIR / f"{cid}_xfix.txt", xfix_txt)
        lib.write_text_atomic(INPUTS_DIR / f"{cid}_zfix.txt", zfix_txt)
    print(f"Built prior_art_pin.json and {2 * len(catalog)} canonical CSS input files in {INPUTS_DIR}.")


def cmd_certify(exactb_source: Path, threads: int, only_ids: list[str] | None) -> None:
    """Source-stage compile Engine 1 & exactB.c and run full dual-prover exact certification."""
    if not lib.is_strict_int(threads) or threads < 1 or threads > 64:
        raise ValueError(f"threads must be in 1..64, got {threads!r}")
    cmd_build()

    prior_sha = lib.sha256_bytes(PRIOR_ART_PATH.read_bytes())
    lib_sha = lib.sha256_bytes(LIB_SOURCE.read_bytes())
    cert_sha = lib.sha256_bytes(CERTIFY_SOURCE.read_bytes())

    catalog = lib.get_code_catalog()
    if only_ids:
        wanted = set(only_ids)
        known = {c["code_id"] for c in catalog}
        unknown = sorted(wanted - known)
        if unknown:
            raise ValueError(f"unknown --only code_id(s): {unknown}")
        selected = [c for c in catalog if c["code_id"] in wanted]
    else:
        selected = catalog

    frontier_codes: list[dict[str, Any]] = []
    exactb_codes: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="w3sub_stage_") as td_str:
        td = Path(td_str)
        bin_e1, bin_xb, e1_sha, xb_sha = stage_and_compile_engines(td, exactb_source)

        for spec in selected:
            cid = spec["code_id"]
            built = lib.build_code_from_spec(spec)
            info = lib.analyze_subsystem_code(
                built["gx"],
                built["gz"],
                built["sx"],
                built["sz"],
                built["n"],
                built["aut_gens"],
                built["hadamard_tau"],
            )
            n = info["n"]
            k = info["k"]
            g = info["g"]

            xfix_path = INPUTS_DIR / f"{cid}_xfix.txt"
            zfix_path = INPUTS_DIR / f"{cid}_zfix.txt"
            xfix_sha = lib.sha256_bytes(xfix_path.read_bytes())
            zfix_sha = lib.sha256_bytes(zfix_path.read_bytes())

            # Engine 1 on X-gauge-fixed (G_X, S_Z) -> sector_X = d_X^dressed, sector_Z = d_Z^bare
            # Engine 1 on Z-gauge-fixed (S_X, G_Z) -> sector_Z = d_Z^dressed, sector_X = d_X^bare
            maxw_cap = 20
            e1_xfix = run_engine1_on_input(bin_e1, xfix_path, maxw_cap, threads)
            e1_zfix = run_engine1_on_input(bin_e1, zfix_path, maxw_cap, threads)

            d_x_dr = e1_xfix["sector_X"]["exact_d"]
            d_z_br = e1_xfix["sector_Z"]["exact_d"]
            d_z_dr = e1_zfix["sector_Z"]["exact_d"]
            d_x_br = e1_zfix["sector_X"]["exact_d"]

            lib.validate_engine1_sector(e1_xfix["sector_X"], "X", d_x_dr, built["gx"], built["sz"], n, f"{cid}.e1.d_x_dr")
            lib.validate_engine1_sector(e1_xfix["sector_Z"], "Z", d_z_br, built["sz"], built["gx"], n, f"{cid}.e1.d_z_br")
            lib.validate_engine1_sector(e1_zfix["sector_Z"], "Z", d_z_dr, built["gz"], built["sx"], n, f"{cid}.e1.d_z_dr")
            lib.validate_engine1_sector(e1_zfix["sector_X"], "X", d_x_br, built["sx"], built["gz"], n, f"{cid}.e1.d_x_br")

            if d_x_dr > d_x_br or d_z_dr > d_z_br:
                raise RuntimeError(f"{cid}: dressed distance exceeded bare distance")
            if info["has_fold_hadamard"] and (d_x_dr != d_z_dr or d_x_br != d_z_br):
                raise RuntimeError(f"{cid}: fold-transversal Hadamard code has asymmetric distances")

            # Engine 2 (pinned unmodified single-threaded exactB.c with UBSan) across ALL 4 distances!
            gx_p = td / f"{cid}_gx.txt"
            gz_p = td / f"{cid}_gz.txt"
            sx_p = td / f"{cid}_sx.txt"
            sz_p = td / f"{cid}_sz.txt"
            gx_p.write_text(lib.format_exactb_matrix(built["gx"], n), encoding="utf-8", newline="\n")
            gz_p.write_text(lib.format_exactb_matrix(built["gz"], n), encoding="utf-8", newline="\n")
            sx_p.write_text(lib.format_exactb_matrix(built["sx"], n), encoding="utf-8", newline="\n")
            sz_p.write_text(lib.format_exactb_matrix(built["sz"], n), encoding="utf-8", newline="\n")
            grp_p: Path | None = None
            if built["aut_gens"]:
                grp_p = td / f"{cid}_grp.txt"
                grp_p.write_text(lib.format_exactb_group(built["aut_gens"]), encoding="utf-8", newline="\n")

            xb_dx_dr_lb = run_exactb_single(bin_xb, gx_p, sz_p, grp_p, "X", d_x_dr - 1, "none", f"{cid}.xb.dx_dr.lb")
            xb_dx_dr_ub = run_exactb_single(bin_xb, gx_p, sz_p, grp_p, "X", d_x_dr, "yes", f"{cid}.xb.dx_dr.ub")
            xb_dz_dr_lb = run_exactb_single(bin_xb, sx_p, gz_p, grp_p, "Z", d_z_dr - 1, "none", f"{cid}.xb.dz_dr.lb")
            xb_dz_dr_ub = run_exactb_single(bin_xb, sx_p, gz_p, grp_p, "Z", d_z_dr, "yes", f"{cid}.xb.dz_dr.ub")
            xb_dx_br_lb = run_exactb_single(bin_xb, sx_p, gz_p, grp_p, "X", d_x_br - 1, "none", f"{cid}.xb.dx_br.lb")
            xb_dx_br_ub = run_exactb_single(bin_xb, sx_p, gz_p, grp_p, "X", d_x_br, "yes", f"{cid}.xb.dx_br.ub")
            xb_dz_br_lb = run_exactb_single(bin_xb, gx_p, sz_p, grp_p, "Z", d_z_br - 1, "none", f"{cid}.xb.dz_br.lb")
            xb_dz_br_ub = run_exactb_single(bin_xb, gx_p, sz_p, grp_p, "Z", d_z_br, "yes", f"{cid}.xb.dz_br.ub")

            # Immediately verify all 8 exactB records from scratch
            lib.validate_exactb_run(xb_dx_dr_lb, "X", d_x_dr - 1, "none", built["gx"], built["sz"], n, f"{cid}.xb.dx_dr.lb")
            lib.validate_exactb_run(xb_dx_dr_ub, "X", d_x_dr, "yes", built["gx"], built["sz"], n, f"{cid}.xb.dx_dr.ub")
            lib.validate_exactb_run(xb_dz_dr_lb, "Z", d_z_dr - 1, "none", built["gz"], built["sx"], n, f"{cid}.xb.dz_dr.lb")
            lib.validate_exactb_run(xb_dz_dr_ub, "Z", d_z_dr, "yes", built["gz"], built["sx"], n, f"{cid}.xb.dz_dr.ub")
            lib.validate_exactb_run(xb_dx_br_lb, "X", d_x_br - 1, "none", built["sx"], built["gz"], n, f"{cid}.xb.dx_br.lb")
            lib.validate_exactb_run(xb_dx_br_ub, "X", d_x_br, "yes", built["sx"], built["gz"], n, f"{cid}.xb.dx_br.ub")
            lib.validate_exactb_run(xb_dz_br_lb, "Z", d_z_br - 1, "none", built["sz"], built["gx"], n, f"{cid}.xb.dz_br.lb")
            lib.validate_exactb_run(xb_dz_br_ub, "Z", d_z_br, "yes", built["sz"], built["gx"], n, f"{cid}.xb.dz_br.ub")

            d_dressed = min(d_x_dr, d_z_dr)
            d_bare = min(d_x_br, d_z_br)
            kd2_num = k * d_dressed * d_dressed
            kd2_str = lib.fmt_fraction_dec(kd2_num, n, 3)

            frontier_codes.append(
                {
                    "code_id": cid,
                    "role": spec["role"],
                    "family": spec["family"],
                    "label": spec["label"],
                    "source_ref": spec["source_ref"],
                    "n": n,
                    "k": k,
                    "g": g,
                    "d_x_dressed": d_x_dr,
                    "d_z_dressed": d_z_dr,
                    "d_dressed": d_dressed,
                    "d_x_bare": d_x_br,
                    "d_z_bare": d_z_br,
                    "d_bare": d_bare,
                    "kd2_num": kd2_num,
                    "kd2_over_n_str": kd2_str,
                    "rank_gx": info["rank_gx"],
                    "rank_gz": info["rank_gz"],
                    "rank_sx": info["rank_sx"],
                    "rank_sz": info["rank_sz"],
                    "num_gx_rows": info["num_gx_rows"],
                    "num_gz_rows": info["num_gz_rows"],
                    "num_sx_rows": info["num_sx_rows"],
                    "num_sz_rows": info["num_sz_rows"],
                    "w_gx": info["w_gx"],
                    "w_gz": info["w_gz"],
                    "w_g": info["w_g"],
                    "deg_gx_max": info["deg_gx_max"],
                    "deg_gz_max": info["deg_gz_max"],
                    "deg_g_max": info["deg_g_max"],
                    "w_sx_min": info["w_sx_min"],
                    "w_sx_max": info["w_sx_max"],
                    "w_sz_min": info["w_sz_min"],
                    "w_sz_max": info["w_sz_max"],
                    "w_s_max": info["w_s_max"],
                    "tanner_connected": info["tanner_connected"],
                    "aut_gens_count": info["aut_gens_count"],
                    "aut_orbits": info["aut_orbits"],
                    "has_fold_hadamard": info["has_fold_hadamard"],
                    "xfix_input_rel": f"data/weight3_subsystem_qldpc/inputs/{cid}_xfix.txt",
                    "xfix_input_sha256": xfix_sha,
                    "zfix_input_rel": f"data/weight3_subsystem_qldpc/inputs/{cid}_zfix.txt",
                    "zfix_input_sha256": zfix_sha,
                    "engine1_xfix": e1_xfix,
                    "engine1_zfix": e1_zfix,
                }
            )
            exactb_codes.append(
                {
                    "code_id": cid,
                    "n": n,
                    "k": k,
                    "g": g,
                    "xfix_input_sha256": xfix_sha,
                    "zfix_input_sha256": zfix_sha,
                    "d_x_dressed": d_x_dr,
                    "d_z_dressed": d_z_dr,
                    "d_x_bare": d_x_br,
                    "d_z_bare": d_z_br,
                    "d_x_dressed_lb": xb_dx_dr_lb,
                    "d_x_dressed_ub": xb_dx_dr_ub,
                    "d_z_dressed_lb": xb_dz_dr_lb,
                    "d_z_dressed_ub": xb_dz_dr_ub,
                    "d_x_bare_lb": xb_dx_br_lb,
                    "d_x_bare_ub": xb_dx_br_ub,
                    "d_z_bare_lb": xb_dz_br_lb,
                    "d_z_bare_ub": xb_dz_br_ub,
                }
            )
            print(
                f"CERTIFIED {cid:16s} [[{n:3d}, {k:2d}, g={g:3d}]] wG={info['w_g']} wS<={info['w_s_max']:2d} "
                f"dr=({d_x_dr},{d_z_dr}) br=({d_x_br},{d_z_br}) kd2/n={kd2_str} foldH={info['has_fold_hadamard']}"
            )

    if only_ids:
        print(f"--only subset replay succeeded for {len(selected)} code(s); bundle files not overwritten.")
        return

    new_entries = [c for c in frontier_codes if c["role"] == "new_frontier"]
    base_entries = [c for c in frontier_codes if c["role"] == "baseline"]
    lib.check_pareto_non_dominated(new_entries)

    # Exact rational comparison for best kd^2/n (zero floats!)
    best_code = new_entries[0]
    for cand in new_entries[1:]:
        if cand["kd2_num"] * best_code["n"] > best_code["kd2_num"] * cand["n"]:
            best_code = cand

    frontier_obj: dict[str, Any] = {
        "schema": FRONTIER_SCHEMA_ID,
        "track": "qc-weight3-subsystem-qldpc-frontier",
        "prior_art_sha256": prior_sha,
        "engine1_source_sha256": e1_sha,
        "lib_source_sha256": lib_sha,
        "certify_source_sha256": cert_sha,
        "summary": {
            "total_codes": len(frontier_codes),
            "baseline_count": len(base_entries),
            "new_frontier_count": len(new_entries),
            "new_frontier_fold_hadamard_count": sum(1 for c in new_entries if c["has_fold_hadamard"]),
            "max_new_w_g": max(c["w_g"] for c in new_entries),
            "min_new_n": min(c["n"] for c in new_entries),
            "max_new_n": max(c["n"] for c in new_entries),
            "max_new_k": max(c["k"] for c in new_entries),
            "max_new_d_dressed": max(c["d_dressed"] for c in new_entries),
            "max_new_d_bare": max(c["d_bare"] for c in new_entries),
            "best_new_kd2_over_n_code": best_code["code_id"],
            "best_new_kd2_over_n_str": best_code["kd2_over_n_str"],
            "engine1_total_sectors": 4 * len(frontier_codes),
            "exactb_total_runs": 8 * len(frontier_codes),
        },
        "codes": frontier_codes,
    }
    lib.write_strict_json_atomic(OUT_FRONTIER, frontier_obj)
    frontier_sha = lib.sha256_bytes(OUT_FRONTIER.read_bytes())

    exactb_obj: dict[str, Any] = {
        "schema": EXACTB_SCHEMA_ID,
        "track": "qc-weight3-subsystem-qldpc-frontier",
        "frontier_sha256": frontier_sha,
        "exactb_pin": {
            "repo": lib.EXACTB_REPO,
            "commit": lib.EXACTB_COMMIT,
            "file": lib.EXACTB_FILE,
            "license": lib.EXACTB_LICENSE,
            "source_sha256": xb_sha,
            "compile_flags": list(EXACTB_COMPILE_FLAGS),
            "threads": 1,
        },
        "total_runs": 8 * len(exactb_codes),
        "codes": exactb_codes,
    }
    lib.write_strict_json_atomic(OUT_EXACTB, exactb_obj)
    verify_all()
    print(f"Dual-prover certification & fail-closed verification PASSED for all {len(frontier_codes)} codes.")


def verify_all(data_dir: Path | None = None) -> dict[str, Any]:
    """Fail-closed end-to-end exact verification of prior_art_pin, inputs, frontier, and crosscheck_exactB."""
    d_dir = data_dir if data_dir is not None else DATA_DIR
    inputs_dir = d_dir / "inputs"
    prior_path = d_dir / "prior_art_pin.json"
    frontier_path = d_dir / "frontier.json"
    exactb_path = d_dir / "crosscheck_exactB.json"

    prior = lib.load_strict_json(prior_path)
    frontier = lib.load_strict_json(frontier_path)
    exactb = lib.load_strict_json(exactb_path)

    # 1. Complete recursive exact schema enforcement on ALL THREE JSON artifacts
    lib.validate_schema(prior, PRIOR_ART_SCHEMA, "prior_art_pin")
    lib.validate_schema(frontier, FRONTIER_SCHEMA, "frontier")
    lib.validate_schema(exactb, EXACTB_SCHEMA, "crosscheck_exactB")

    # 2. Exact prior_art_pin content & schema pinning
    expected_prior = build_prior_art_pin()
    if not lib.strict_json_equal(prior, expected_prior):
        raise ValueError("prior_art_pin.json does not match canonical verified prior-art ledger")
    paper_ids = {p["id"] for p in prior["papers"]}
    if len(paper_ids) != len(prior["papers"]):
        raise ValueError("duplicate paper id in prior_art_pin.json")
    for ref in prior["published_reference_codes"]:
        if ref["source_id"] not in paper_ids:
            raise ValueError(f"published_reference_codes entry {ref['name']} references unknown source_id {ref['source_id']!r}")
        expected_ratio = lib.fmt_fraction_dec(ref["k"] * ref["d_dressed"] * ref["d_dressed"], ref["n"], 3)
        if ref["kd2_over_n_str"] != expected_ratio:
            raise ValueError(f"published_reference_codes {ref['name']}: kd2_over_n_str mismatch")

    # 3. Exact top-level schema IDs & cryptographic bindings
    if frontier["schema"] != FRONTIER_SCHEMA_ID or frontier["track"] != "qc-weight3-subsystem-qldpc-frontier":
        raise ValueError("frontier.json schema/track mismatch")
    if exactb["schema"] != EXACTB_SCHEMA_ID or exactb["track"] != "qc-weight3-subsystem-qldpc-frontier":
        raise ValueError("crosscheck_exactB.json schema/track mismatch")

    prior_sha = lib.sha256_bytes(prior_path.read_bytes())
    frontier_sha = lib.sha256_bytes(frontier_path.read_bytes())
    e1_sha = lib.sha256_bytes(C_ENGINE1_SOURCE.read_bytes())
    if e1_sha != lib.ENGINE1_EXPECTED_SHA256:
        raise ValueError(f"Engine 1 SHA-256 mismatch: {e1_sha} != {lib.ENGINE1_EXPECTED_SHA256}")
    lib_sha = lib.sha256_bytes(LIB_SOURCE.read_bytes())
    cert_sha = lib.sha256_bytes(CERTIFY_SOURCE.read_bytes())

    if frontier["prior_art_sha256"] != prior_sha:
        raise ValueError("frontier.prior_art_sha256 mismatch")
    if frontier["engine1_source_sha256"] != e1_sha:
        raise ValueError("frontier.engine1_source_sha256 mismatch")
    if frontier["lib_source_sha256"] != lib_sha:
        raise ValueError("frontier.lib_source_sha256 mismatch")
    if frontier["certify_source_sha256"] != cert_sha:
        raise ValueError("frontier.certify_source_sha256 mismatch")
    if exactb["frontier_sha256"] != frontier_sha:
        raise ValueError("crosscheck_exactB.frontier_sha256 mismatch")

    pin = exactb["exactb_pin"]
    if pin["repo"] != lib.EXACTB_REPO or pin["commit"] != lib.EXACTB_COMMIT or pin["file"] != lib.EXACTB_FILE:
        raise ValueError("exactb_pin provenance mismatch")
    if pin["license"] != lib.EXACTB_LICENSE or pin["source_sha256"] != lib.EXACTB_EXPECTED_SHA256:
        raise ValueError("exactb_pin license/SHA-256 mismatch")
    if not lib.strict_json_equal(pin["compile_flags"], EXACTB_COMPILE_FLAGS) or pin["threads"] != 1:
        raise ValueError("exactb_pin compile_flags/threads mismatch")

    # 4. Exact catalog ordering & per-code from-scratch GF(2) + raw-byte .txt + dual-prover verification
    catalog = lib.get_code_catalog()
    f_codes = frontier["codes"]
    xb_codes = exactb["codes"]
    if len(f_codes) != len(catalog) or len(xb_codes) != len(catalog):
        raise ValueError(f"code count mismatch: frontier={len(f_codes)}, exactb={len(xb_codes)}, catalog={len(catalog)}")

    for spec, fc, xbc in zip(catalog, f_codes, xb_codes):
        cid = spec["code_id"]
        if fc["code_id"] != cid or xbc["code_id"] != cid:
            raise ValueError(f"code_id order mismatch: expected {cid!r}, got ({fc['code_id']!r}, {xbc['code_id']!r})")
        if fc["role"] != spec["role"] or fc["family"] != spec["family"]:
            raise ValueError(f"{cid}: role/family mismatch")
        if fc["label"] != spec["label"] or fc["source_ref"] != spec["source_ref"]:
            raise ValueError(f"{cid}: label/source_ref mismatch")

        built = lib.build_code_from_spec(spec)
        info = lib.analyze_subsystem_code(
            built["gx"],
            built["gz"],
            built["sx"],
            built["sz"],
            built["n"],
            built["aut_gens"],
            built["hadamard_tau"],
        )
        n = info["n"]
        k = info["k"]
        g = info["g"]
        if not info["tanner_connected"]:
            raise ValueError(f"{cid}: Tanner graph is not connected")
        if spec["role"] == "new_frontier" and info["w_g"] != 3:
            raise ValueError(f"{cid}: new frontier code must have exact w_G=3, got {info['w_g']}")

        for key in (
            "n",
            "k",
            "g",
            "rank_gx",
            "rank_gz",
            "rank_sx",
            "rank_sz",
            "num_gx_rows",
            "num_gz_rows",
            "num_sx_rows",
            "num_sz_rows",
            "w_gx",
            "w_gz",
            "w_g",
            "deg_gx_max",
            "deg_gz_max",
            "deg_g_max",
            "w_sx_min",
            "w_sx_max",
            "w_sz_min",
            "w_sz_max",
            "w_s_max",
            "tanner_connected",
            "aut_gens_count",
            "aut_orbits",
            "has_fold_hadamard",
        ):
            if not lib.strict_json_equal(fc[key], info[key]):
                raise ValueError(f"{cid}: field {key} mismatch ({fc[key]!r} != {info[key]!r})")

        # Raw-byte verification of committed canonical .txt inputs
        expected_xfix_rel = f"data/weight3_subsystem_qldpc/inputs/{cid}_xfix.txt"
        expected_zfix_rel = f"data/weight3_subsystem_qldpc/inputs/{cid}_zfix.txt"
        if fc["xfix_input_rel"] != expected_xfix_rel or fc["zfix_input_rel"] != expected_zfix_rel:
            raise ValueError(f"{cid}: input_rel path mismatch")
        xfix_path = inputs_dir / f"{cid}_xfix.txt"
        zfix_path = inputs_dir / f"{cid}_zfix.txt"
        lib.reject_symlink_path(xfix_path)
        lib.reject_symlink_path(zfix_path)
        xfix_raw = xfix_path.read_bytes()
        zfix_raw = zfix_path.read_bytes()
        expected_xfix_raw = lib.format_engine1_input(built["gx"], built["sz"], n, built["aut_gens"]).encode("utf-8")
        expected_zfix_raw = lib.format_engine1_input(built["sx"], built["gz"], n, built["aut_gens"]).encode("utf-8")
        if xfix_raw != expected_xfix_raw:
            raise ValueError(f"{cid}: raw bytes of {xfix_path.name} differ from canonical generator")
        if zfix_raw != expected_zfix_raw:
            raise ValueError(f"{cid}: raw bytes of {zfix_path.name} differ from canonical generator")
        xfix_sha = lib.sha256_bytes(xfix_raw)
        zfix_sha = lib.sha256_bytes(zfix_raw)
        if fc["xfix_input_sha256"] != xfix_sha or xbc["xfix_input_sha256"] != xfix_sha:
            raise ValueError(f"{cid}: xfix_input_sha256 mismatch")
        if fc["zfix_input_sha256"] != zfix_sha or xbc["zfix_input_sha256"] != zfix_sha:
            raise ValueError(f"{cid}: zfix_input_sha256 mismatch")

        # Validate all 4 exact distances and relations
        d_x_dr = fc["d_x_dressed"]
        d_z_dr = fc["d_z_dressed"]
        d_x_br = fc["d_x_bare"]
        d_z_br = fc["d_z_bare"]
        if d_x_dr > d_x_br or d_z_dr > d_z_br:
            raise ValueError(f"{cid}: dressed distance exceeds bare distance")
        if info["has_fold_hadamard"] and (d_x_dr != d_z_dr or d_x_br != d_z_br):
            raise ValueError(f"{cid}: fold-transversal Hadamard code has unequal X/Z distances")
        if fc["d_dressed"] != min(d_x_dr, d_z_dr) or fc["d_bare"] != min(d_x_br, d_z_br):
            raise ValueError(f"{cid}: d_dressed/d_bare summary mismatch")
        want_kd2_num = k * fc["d_dressed"] * fc["d_dressed"]
        want_kd2_str = lib.fmt_fraction_dec(want_kd2_num, n, 3)
        if fc["kd2_num"] != want_kd2_num or fc["kd2_over_n_str"] != want_kd2_str:
            raise ValueError(f"{cid}: kd2_num/kd2_over_n_str mismatch")

        if xbc["n"] != n or xbc["k"] != k or xbc["g"] != g:
            raise ValueError(f"{cid}: exactB n/k/g mismatch")
        if (
            xbc["d_x_dressed"] != d_x_dr
            or xbc["d_z_dressed"] != d_z_dr
            or xbc["d_x_bare"] != d_x_br
            or xbc["d_z_bare"] != d_z_br
        ):
            raise ValueError(f"{cid}: exactB distances disagree with frontier")

        # Validate Engine 1 headers & all 4 sectors
        e1_xf = fc["engine1_xfix"]
        e1_zf = fc["engine1_zfix"]
        for tag, e1, exp_sha, exp_mx, exp_mz, exp_rx, exp_rz, exp_rwx, exp_rwz in (
            ("xfix", e1_xf, xfix_sha, info["num_gx_rows"], info["num_sz_rows"], info["rank_gx"], info["rank_sz"], info["w_gx"], info["w_sz_max"]),
            ("zfix", e1_zf, zfix_sha, info["num_sx_rows"], info["num_gz_rows"], info["rank_sx"], info["rank_gz"], info["w_sx_max"], info["w_gz"]),
        ):
            if e1["engine"] != "certify_weight3_subsystem_exact":
                raise ValueError(f"{cid}.{tag}: unexpected engine name {e1['engine']!r}")
            if e1["input_sha256"] != exp_sha:
                raise ValueError(f"{cid}.{tag}: Engine 1 input_sha256 mismatch")
            if e1["n"] != n or e1["mx"] != exp_mx or e1["mz"] != exp_mz:
                raise ValueError(f"{cid}.{tag}: Engine 1 n/mx/mz mismatch")
            if e1["rank_x"] != exp_rx or e1["rank_z"] != exp_rz or e1["k"] != k:
                raise ValueError(f"{cid}.{tag}: Engine 1 ranks/k mismatch")
            if e1["max_rw_x"] != exp_rwx or e1["max_rw_z"] != exp_rwz:
                raise ValueError(f"{cid}.{tag}: Engine 1 max_rw mismatch")
            if e1["automorphism_gens"] != info["aut_gens_count"] or e1["automorphism_orbits"] != info["aut_orbits"]:
                raise ValueError(f"{cid}.{tag}: Engine 1 automorphism metadata mismatch")
            if e1["sym_mode"] != 1:
                raise ValueError(f"{cid}.{tag}: Engine 1 sym_mode must be 1, got {e1['sym_mode']!r}")
            if e1["split_depth"] != 4 or e1["maxw"] != 20:
                raise ValueError(f"{cid}.{tag}: Engine 1 split_depth/maxw mismatch ({e1['split_depth']}, {e1['maxw']})")

        lib.validate_engine1_sector(e1_xf["sector_X"], "X", d_x_dr, built["gx"], built["sz"], n, f"{cid}.e1.d_x_dr")
        lib.validate_engine1_sector(e1_xf["sector_Z"], "Z", d_z_br, built["sz"], built["gx"], n, f"{cid}.e1.d_z_br")
        lib.validate_engine1_sector(e1_zf["sector_Z"], "Z", d_z_dr, built["gz"], built["sx"], n, f"{cid}.e1.d_z_dr")
        lib.validate_engine1_sector(e1_zf["sector_X"], "X", d_x_br, built["sx"], built["gz"], n, f"{cid}.e1.d_x_br")

        # Validate all 8 single-threaded pinned exactB.c runs + WORD witnesses
        lib.validate_exactb_run(xbc["d_x_dressed_lb"], "X", d_x_dr - 1, "none", built["gx"], built["sz"], n, f"{cid}.xb.dx_dr.lb")
        lib.validate_exactb_run(xbc["d_x_dressed_ub"], "X", d_x_dr, "yes", built["gx"], built["sz"], n, f"{cid}.xb.dx_dr.ub")
        lib.validate_exactb_run(xbc["d_z_dressed_lb"], "Z", d_z_dr - 1, "none", built["gz"], built["sx"], n, f"{cid}.xb.dz_dr.lb")
        lib.validate_exactb_run(xbc["d_z_dressed_ub"], "Z", d_z_dr, "yes", built["gz"], built["sx"], n, f"{cid}.xb.dz_dr.ub")
        lib.validate_exactb_run(xbc["d_x_bare_lb"], "X", d_x_br - 1, "none", built["sx"], built["gz"], n, f"{cid}.xb.dx_br.lb")
        lib.validate_exactb_run(xbc["d_x_bare_ub"], "X", d_x_br, "yes", built["sx"], built["gz"], n, f"{cid}.xb.dx_br.ub")
        lib.validate_exactb_run(xbc["d_z_bare_lb"], "Z", d_z_br - 1, "none", built["sz"], built["gx"], n, f"{cid}.xb.dz_br.lb")
        lib.validate_exactb_run(xbc["d_z_bare_ub"], "Z", d_z_br, "yes", built["sz"], built["gx"], n, f"{cid}.xb.dz_br.ub")

    # 5. Verify Pareto non-dominance and exact summary counters
    new_entries = [c for c in f_codes if c["role"] == "new_frontier"]
    base_entries = [c for c in f_codes if c["role"] == "baseline"]
    lib.check_pareto_non_dominated(new_entries)

    best_code = new_entries[0]
    for cand in new_entries[1:]:
        if cand["kd2_num"] * best_code["n"] > best_code["kd2_num"] * cand["n"]:
            best_code = cand

    expected_summary = {
        "total_codes": len(f_codes),
        "baseline_count": len(base_entries),
        "new_frontier_count": len(new_entries),
        "new_frontier_fold_hadamard_count": sum(1 for c in new_entries if c["has_fold_hadamard"]),
        "max_new_w_g": max(c["w_g"] for c in new_entries),
        "min_new_n": min(c["n"] for c in new_entries),
        "max_new_n": max(c["n"] for c in new_entries),
        "max_new_k": max(c["k"] for c in new_entries),
        "max_new_d_dressed": max(c["d_dressed"] for c in new_entries),
        "max_new_d_bare": max(c["d_bare"] for c in new_entries),
        "best_new_kd2_over_n_code": best_code["code_id"],
        "best_new_kd2_over_n_str": best_code["kd2_over_n_str"],
        "engine1_total_sectors": 4 * len(f_codes),
        "exactb_total_runs": 8 * len(f_codes),
    }
    if not lib.strict_json_equal(frontier["summary"], expected_summary):
        raise ValueError(f"frontier summary mismatch: {frontier['summary']!r} != {expected_summary!r}")
    if exactb["total_runs"] != 8 * len(xb_codes):
        raise ValueError(f"crosscheck_exactB total_runs mismatch: {exactb['total_runs']} != {8 * len(xb_codes)}")

    # Ensure no extraneous .txt files exist in inputs_dir
    expected_txt_names = {f"{c['code_id']}_xfix.txt" for c in catalog} | {f"{c['code_id']}_zfix.txt" for c in catalog}
    actual_txt_names = {p.name for p in inputs_dir.iterdir() if p.is_file()}
    if actual_txt_names != expected_txt_names:
        raise ValueError(f"inputs directory mismatch: extra={sorted(actual_txt_names - expected_txt_names)}")

    return {
        "prior": prior,
        "frontier": frontier,
        "exactb": exactb,
        "prior_sha256": prior_sha,
        "frontier_sha256": frontier_sha,
        "exactb_sha256": lib.sha256_bytes(exactb_path.read_bytes()),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build, dual-prover certify, and fail-closed verify the Weight-3 Gauge CSS Subsystem qLDPC frontier."
    )
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build", help="Write prior_art_pin.json and canonical CSS inputs (*.txt)")
    p_cert = sub.add_parser("certify", help="Source-stage compile Engine 1 & pinned exactB.c and run full certification")
    p_cert.add_argument("--exactb-source", type=Path, required=True, help="Path to SHA-256-verified exactB.c source")
    p_cert.add_argument("--threads", type=int, default=2, help="Threads for Engine 1 (exactB is always single-threaded)")
    p_cert.add_argument("--only", nargs="+", default=None, help="Optional subset of code_ids for live replay check")
    p_ver = sub.add_parser("verify", help="Fail-closed verification of all JSON artifacts and raw CSS inputs")
    p_ver.add_argument("--data-dir", type=Path, default=None, help="Optional data directory override for testing")
    args = parser.parse_args(argv)

    if args.cmd == "build":
        cmd_build()
    elif args.cmd == "certify":
        cmd_certify(args.exactb_source, args.threads, args.only)
    elif args.cmd == "verify":
        res = verify_all(args.data_dir)
        s = res["frontier"]["summary"]
        print(
            f"VERIFIED OK: {s['total_codes']} codes ({s['baseline_count']} baselines + "
            f"{s['new_frontier_count']} new frontier), {s['engine1_total_sectors']} Engine 1 sectors, "
            f"{s['exactb_total_runs']} single-threaded exactB.c runs."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
