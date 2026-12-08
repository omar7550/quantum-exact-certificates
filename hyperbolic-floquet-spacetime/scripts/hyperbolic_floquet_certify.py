"""Build, dual-prover certify, and fail-closed verify the Hyperbolic Floquet Spacetime Frontier.

Subcommands:
  build                                              build prior_art_pin.json and all 76 exact inputs
  certify --exactb-source FILE [--engine1-threads 2] stage & compile Engine 1, Spacetime C11, and pinned
                                                     exactB.c from verified source bytes with UBSan,
                                                     certify all 7 baselines + 12 new frontier records
  verify                                             fail-closed replay of every algebraic axiom,
                                                     Engine 1 + single-threaded exactB + Spacetime C11
                                                     transcript, WORD witness, circuit simulation,
                                                     and Pareto dominance invariant

Zero floating-point arithmetic, zero ``assert`` statements, strict JSON parsing,
strict recursive type-aware equality (``strict_json_equal``), and source-staged
UBSan compilation (zero TOCTOU, zero untrusted binary flags).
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

import hyperbolic_floquet_lib as lib  # noqa: E402

DATA_DIR = ROOT / "data" / "hyperbolic_floquet"
INPUTS_DIR = DATA_DIR / "inputs"
OUT_PRIOR_ART = DATA_DIR / "prior_art_pin.json"
OUT_FRONTIER = DATA_DIR / "hyperbolic_floquet_certified_frontier.json"
OUT_EXACTB = DATA_DIR / "crosscheck_exactB.json"

C_ENGINE1_SOURCE = ROOT / "scripts" / "certify_hyperbolic_floquet_exact.c"
C_SPACETIME_SOURCE = ROOT / "scripts" / "certify_hyperbolic_floquet_spacetime.c"
LIB_SOURCE = ROOT / "scripts" / "hyperbolic_floquet_lib.py"
CERTIFY_SOURCE = ROOT / "scripts" / "hyperbolic_floquet_certify.py"


# ==================== Verbatim arXiv-API-Verified Prior Art ====================


def build_prior_art_pin() -> dict[str, Any]:
    """Build exact prior-art pin verified verbatim against arXiv API and primary LaTeX sources."""
    return {
        "schema": "qc-lab/hyperbolic-floquet-prior-art-pin/v1",
        "arxiv_api_verified_date": "2026-12-08",
        "references": [
            {
                "arxiv_id": "2309.10033v4",
                "title": "Fault-tolerant hyperbolic Floquet quantum error correcting codes",
                "authors": [
                    "Ali Fahimniya",
                    "Hossein Dehghani",
                    "Kishor Bharti",
                    "Sheryl Mathew",
                    "Alicia J. Kollar",
                    "Alexey V. Gorshkov",
                    "Michael J. Gullans",
                ],
                "published": "2023-09-18T18:00:02Z",
                "updated": "2025-08-25T17:42:42Z",
                "journal_ref": "Quantum 9, 1849 (2025)",
                "upstream_repo": lib.FAHIMNIYA_UPSTREAM_REPO,
                "schedule_studied": "3-round Hastings-Haah XX/YY/ZZ weight-2 schedule on {8,3} Conder symmetric cubic lattices",
                "distance_metric_reported": "instantaneous logical minimum weight d_ISG (even integers); phenomenological decoding simulated numerically without exact spacetime fault-distance certification",
                "table_1_published": [
                    {"code": "H16", "unit_cells": 1, "genus": 2, "n": 16, "k": 4, "d_reported": 2},
                    {"code": "H64", "unit_cells": 4, "genus": 5, "n": 64, "k": 10, "d_reported": 4},
                    {"code": "H144", "unit_cells": 9, "genus": 10, "n": 144, "k": 20, "d_reported": 6},
                    {"code": "H400", "unit_cells": 25, "genus": 26, "n": 400, "k": 52, "d_reported": 8},
                    {"code": "H2160", "unit_cells": 135, "genus": 136, "n": 2160, "k": 272, "d_reported": 10},
                ],
                "upstream_lattice_sha256": {
                    name: dict(rec["upstream_files_sha256"])
                    for name, rec in lib.FAHIMNIYA_LATTICES.items()
                },
            },
            {
                "arxiv_id": "2308.03750v2",
                "title": "Constructions and performance of hyperbolic and semi-hyperbolic Floquet codes",
                "authors": ["Oscar Higgott", "Nikolas P. Breuckmann"],
                "published": "2023-08-07T17:54:45Z",
                "updated": "2024-11-22T18:55:45Z",
                "journal_ref": "PRX Quantum 5 (4), 040327, 2024",
                "schedule_studied": "3-round Hastings-Haah weight-2 schedule on Wythoff 8.8.8, 4.10.10, 4.8.10 and fine-grained semi-hyperbolic tilings",
                "distance_metric_reported": "embedded 2D homological distance d_emb on restricted lattices T*_c, plus 16-round Stim shortest_graphlike_error circuit distances d_e (EM3) and d_s (SD6) where tractable",
                "table_1_888_small_published": [
                    {"n": 16, "k": 4, "d_emb": 2, "d_e": 2, "d_s": 2},
                    {"n": 32, "k": 6, "d_emb": 2, "d_e": 2, "d_s": 3},
                    {"n": 64, "k": 10, "d_emb": 2, "d_e": 2, "d_s": 4},
                    {"n": 256, "k": 34, "d_emb": 4, "d_e": 4, "d_s": 4},
                    {"n": 336, "k": 44, "d_emb": 4, "d_e": 4, "d_s": 6},
                ],
                "table_1_41010_small_published": [
                    {"n": 120, "k": 8, "d_emb": 3, "d_e": 3, "d_s": 4},
                    {"n": 160, "k": 10, "d_emb": 4, "d_e": 4, "d_s": 4},
                    {"n": 320, "k": 18, "d_emb": 5, "d_e": 4, "d_s": 6},
                    {"n": 600, "k": 32, "d_emb": 6, "d_e": 6, "d_s": 6},
                ],
                "table_1_4810_small_published": [
                    {"n": 240, "k": 8, "d_emb": 4, "d_e": 4, "d_s": 6},
                    {"n": 640, "k": 18, "d_emb": 6, "d_e": 6, "d_s": 8},
                ],
                "table_2_bolza_semihyperbolic_small_published": [
                    {"l": 1, "n": 16, "k": 4, "d_emb": 2, "d_s": 2},
                    {"l": 2, "n": 64, "k": 4, "d_emb": 3, "d_s": 4},
                    {"l": 3, "n": 144, "k": 4, "d_emb": 4, "d_s": 6},
                    {"l": 4, "n": 256, "k": 4, "d_emb": 6, "d_s": 8},
                ],
            },
            {
                "arxiv_id": "2107.02194v2",
                "title": "Dynamically Generated Logical Qubits",
                "authors": ["Matthew B. Hastings", "Jeongwan Haah"],
                "published": "2021-07-05T18:00:15Z",
                "updated": "2021-10-12T16:21:22Z",
                "journal_ref": "Quantum 5, 564 (2021)",
                "schedule_studied": "Original 3-round weight-2 XX/YY/ZZ honeycomb {6,3} Floquet code",
            },
            {
                "arxiv_id": "2210.02468v4",
                "title": "Floquet codes without parent subsystem codes",
                "authors": ["Margarita Davydova", "Nathanan Tantivasadakarn", "Shankar Balasubramanian"],
                "published": "2022-10-05T18:00:02Z",
                "updated": "2023-10-25T01:28:47Z",
                "journal_ref": "PRX Quantum 4, 020341 (2023)",
                "schedule_studied": "6-round CSS weight-2 XX/ZZ Floquet schedule (rX -> gZ -> bX -> rZ -> gX -> bZ) with pure CSS ISG at every round",
            },
            {
                "arxiv_id": "2212.00042v2",
                "title": "Anyon condensation and the color code",
                "authors": [
                    "Markus S. Kesselring",
                    "Julio C. Magdalena de la Fuente",
                    "Felix Thomsen",
                    "Jens Eisert",
                    "Stephen D. Bartlett",
                    "Benjamin J. Brown",
                ],
                "published": "2022-11-30T19:00:02Z",
                "updated": "2024-03-13T11:03:11Z",
                "journal_ref": "PRX Quantum 5, 010342 (2024)",
                "schedule_studied": "CSS Floquet color code / anyon-condensation 6-round weight-2 measurement framework",
            },
            {
                "arxiv_id": "2501.14029v3",
                "title": "Distributed quantum error correction based on hyperbolic Floquet codes",
                "authors": [
                    "Evan Sutcliffe",
                    "Bhargavi Jonnadula",
                    "Claire Le Gall",
                    "Alexandra E. Moylett",
                    "Coral M. Westoby",
                ],
                "published": "2025-01-23T19:00:07Z",
                "journal_ref": "2025 IEEE International Conference on Quantum Computing and Engineering (QCE), Albuquerque, NM, USA, 2025, pp. 649-657",
                "schedule_studied": "Distributed hyperbolic Floquet codes on existing {8,3} instances",
            },
            {
                "arxiv_id": "2509.24110v1",
                "title": "Hyperbolic Floquet code with graph-edge syndromes",
                "authors": ["Hideyuki Ozawa", "Isamu Kudo", "Yuki Takeuchi", "Tsuyoshi Yoshida"],
                "published": "2025-09-28T23:03:17Z",
                "journal_ref": "",
                "schedule_studied": "6-round CSS XZ schedule (HCF) on Fahimniya et al. H16/H64/H144/H400 with MWPM graph-edge syndromes; no exact phenomenological spacetime fault-distance certification",
            },
            {
                "arxiv_id": "2603.29811v1",
                "title": "Floquet Codes from Derived Semi-Regular Hyperbolic Tessellations on Orientable and Non-Orientable Surfaces",
                "authors": [
                    "Douglas F. Copatti",
                    "Giuliano G. La Guardia",
                    "Waldir S. Soares",
                    "Edson D. Carvalho",
                    "Eduardo B. Silva",
                ],
                "published": "2026-03-31T14:39:35Z",
                "journal_ref": "",
                "schedule_studied": "Analytic hyperbolic-area/systole ceiling estimates on derived tessellations (no explicit finite quotient graphs; overestimates genus-2 {8,3} as d=3 vs exact Bolza H16 d_ISG=2)",
            },
        ],
    }


# ==================== Deterministic Code Specifications (7 Baselines + 12 Frontier Records) ====================


def get_code_specs() -> list[dict[str, Any]]:
    """Return the exact deterministic specifications for all 7 baselines + 12 new frontier records."""
    return [
        # ---------- 7 Published Baselines ----------
        {
            "code_id": "base_fahimniya_H16",
            "role": "baseline",
            "family": "Regular {8,3} (Bolza surface)",
            "group_label": "Fahimniya H16 (Conder C16)",
            "published_ref": "Fahimniya et al. arXiv:2309.10033 Table 1 ([[16,4,2]]); Higgott-Breuckmann arXiv:2308.03750 Table 1 (8.8.8 n=16, d=2)",
            "group_spec": {"kind": "fahimniya_verbatim", "lattice_name": "H16"},
            "maxw": 6,
            "st_cap": 6,
        },
        {
            "code_id": "base_fahimniya_H64",
            "role": "baseline",
            "family": "Regular {8,3}",
            "group_label": "Fahimniya H64 (Conder C64)",
            "published_ref": "Fahimniya et al. arXiv:2309.10033 Table 1 ([[64,10,4]]); Ozawa et al. arXiv:2509.24110",
            "group_spec": {"kind": "fahimniya_verbatim", "lattice_name": "H64"},
            "maxw": 6,
            "st_cap": 6,
        },
        {
            "code_id": "base_fahimniya_H144",
            "role": "baseline",
            "family": "Regular {8,3}",
            "group_label": "Fahimniya H144 (Conder C144)",
            "published_ref": "Fahimniya et al. arXiv:2309.10033 Table 1 ([[144,20,6]]); Ozawa et al. arXiv:2509.24110",
            "group_spec": {"kind": "fahimniya_verbatim", "lattice_name": "H144"},
            "maxw": 10,
            "st_cap": 8,
        },
        {
            "code_id": "base_fahimniya_H400",
            "role": "baseline",
            "family": "Regular {8,3}",
            "group_label": "Fahimniya H400 (Conder C400)",
            "published_ref": "Fahimniya et al. arXiv:2309.10033 Table 1 ([[400,52,8]]); Ozawa et al. arXiv:2509.24110",
            "group_spec": {"kind": "fahimniya_verbatim", "lattice_name": "H400"},
            "maxw": 10,
            "st_cap": 8,
        },
        {
            "code_id": "base_hb_4_10_10_n120",
            "role": "baseline",
            "family": "Semi-regular 4.10.10",
            "group_label": "Cayley A_5",
            "published_ref": "Higgott & Breuckmann arXiv:2308.03750 Table 1 (4.10.10 n=120, k=8, d_emb=3, d_e=3, d_s=4)",
            "group_spec": {
                "kind": "An",
                "deg": 5,
                "a_elem": [0, 2, 1, 4, 3],
                "b_elem": [1, 3, 4, 2, 0],
            },
            "maxw": 14,
            "st_cap": 6,
        },
        {
            "code_id": "base_hb_4_10_10_n160",
            "role": "baseline",
            "family": "Semi-regular 4.10.10",
            "group_label": "Cayley F_2^4 rtimes C_5",
            "published_ref": "Higgott & Breuckmann arXiv:2308.03750 Table 1 (4.10.10 n=160, k=10, d_emb=4, d_e=4, d_s=4)",
            "group_spec": {
                "kind": "mat_semidirect",
                "mod_m": 2,
                "dim": 4,
                "mat_gens": [[[0, 0, 0, 1], [1, 0, 0, 1], [0, 1, 0, 1], [0, 0, 1, 1]]],
                "a_elem": [[0, 0, 0, 0], [[0, 0, 0, 1], [1, 0, 0, 1], [0, 1, 0, 1], [0, 0, 1, 1]]],
                "b_elem": [[0, 0, 0, 1], [[0, 0, 0, 1], [1, 0, 0, 1], [0, 1, 0, 1], [0, 0, 1, 1]]],
            },
            "maxw": 10,
            "st_cap": 6,
        },
        {
            "code_id": "base_hb_4_8_10_n240",
            "role": "baseline",
            "family": "Semi-regular 4.8.10",
            "group_label": "Cayley S_5",
            "published_ref": "Higgott & Breuckmann arXiv:2308.03750 Table 1 (4.8.10 n=240, k=8, d_emb=4, d_e=4, d_s=6)",
            "group_spec": {
                "kind": "Sn",
                "deg": 5,
                "a_elem": [0, 1, 2, 4, 3],
                "b_elem": [1, 2, 3, 0, 4],
            },
            "maxw": 14,
            "st_cap": 8,
        },
        # ---------- 12 Mutually Non-Dominated New Cayley Quotient Frontier Records ----------
        {
            "code_id": "rec_S4_n48_k6_688",
            "role": "new_record",
            "family": "Mixed-hyperbolic 6.8.8",
            "group_label": "Cayley S_4",
            "group_spec": {
                "kind": "Sn",
                "deg": 4,
                "a_elem": [0, 2, 3, 1],
                "b_elem": [1, 3, 0, 2],
            },
            "maxw": 6,
            "st_cap": 6,
        },
        {
            "code_id": "rec_Z4sq_C3_n96_k6_668",
            "role": "new_record",
            "family": "Eisenstein mixed-hyperbolic 6.6.8",
            "group_label": "Cayley Z_4^2 rtimes C_3 (Eisenstein q=4)",
            "group_spec": {
                "kind": "mat_semidirect",
                "mod_m": 4,
                "dim": 2,
                "mat_gens": [[[0, 3], [1, 3]]],
                "a_elem": [[0, 0], [[0, 3], [1, 3]]],
                "b_elem": [[0, 1], [[0, 3], [1, 3]]],
            },
            "maxw": 8,
            "st_cap": 8,
        },
        {
            "code_id": "rec_S4xC2_n96_k18_8812",
            "role": "new_record",
            "family": "Mixed-hyperbolic 8.8.12",
            "group_label": "Cayley S_4 x C_2",
            "group_spec": {
                "kind": "Sn_x_Cr",
                "deg": 4,
                "r": 2,
                "a_elem": [[0, 2, 3, 1], 1],
                "b_elem": [[1, 3, 0, 2], 0],
            },
            "maxw": 6,
            "st_cap": 6,
        },
        {
            "code_id": "rec_AGL11_n110_k24_101010",
            "role": "new_record",
            "family": "Regular {10,3} (10.10.10)",
            "group_label": "Cayley AGL(1,11)_5 = Z_11 rtimes Z_5",
            "group_spec": {
                "kind": "AGL1_prime",
                "p": 11,
                "sub_ord": 5,
                "a_elem": [0, 1],
                "b_elem": [1, 2],
            },
            "maxw": 8,
            "st_cap": 6,
        },
        {
            "code_id": "rec_Z4sq_C4_n128_k18_888",
            "role": "new_record",
            "family": "Regular {8,3} (8.8.8)",
            "group_label": "Cayley Z_4^2 rtimes C_4",
            "group_spec": {
                "kind": "mat_semidirect",
                "mod_m": 4,
                "dim": 2,
                "mat_gens": [[[0, 1], [1, 2]]],
                "a_elem": [[0, 0], [[0, 1], [1, 2]]],
                "b_elem": [[0, 1], [[0, 1], [1, 2]]],
            },
            "maxw": 10,
            "st_cap": 6,
        },
        {
            "code_id": "rec_F3sq_D4_n144_k32_81212",
            "role": "new_record",
            "family": "Mixed-hyperbolic 8.12.12",
            "group_label": "Cayley F_3^2 rtimes D_4",
            "group_spec": {
                "kind": "mat_semidirect",
                "mod_m": 3,
                "dim": 2,
                "mat_gens": [[[0, 2], [1, 0]], [[1, 0], [0, 2]]],
                "a_elem": [[0, 0], [[0, 1], [2, 0]]],
                "b_elem": [[0, 1], [[0, 2], [2, 0]]],
            },
            "maxw": 6,
            "st_cap": 6,
        },
        {
            "code_id": "rec_Z5sq_C3_n150_k12_6610",
            "role": "new_record",
            "family": "Eisenstein mixed-hyperbolic 6.6.10",
            "group_label": "Cayley Z_5^2 rtimes C_3 (Eisenstein q=5)",
            "group_spec": {
                "kind": "mat_semidirect",
                "mod_m": 5,
                "dim": 2,
                "mat_gens": [[[0, 4], [1, 4]]],
                "a_elem": [[0, 0], [[0, 4], [1, 4]]],
                "b_elem": [[0, 1], [[0, 4], [1, 4]]],
            },
            "maxw": 8,
            "st_cap": 8,
        },
        {
            "code_id": "rec_Z5sq_C4_n200_k32_8810",
            "role": "new_record",
            "family": "Mixed-hyperbolic 8.8.10",
            "group_label": "Cayley Z_5^2 rtimes C_4",
            "group_spec": {
                "kind": "mat_semidirect",
                "mod_m": 5,
                "dim": 2,
                "mat_gens": [[[0, 1], [2, 1]]],
                "a_elem": [[0, 0], [[0, 1], [2, 1]]],
                "b_elem": [[0, 1], [[0, 1], [2, 1]]],
            },
            "maxw": 10,
            "st_cap": 8,
        },
        {
            "code_id": "rec_F3cb_C4_n216_k20_688",
            "role": "new_record",
            "family": "Mixed-hyperbolic 6.8.8",
            "group_label": "Cayley F_3^3 rtimes C_4",
            "group_spec": {
                "kind": "mat_semidirect",
                "mod_m": 3,
                "dim": 3,
                "mat_gens": [[[0, 2, 0], [1, 0, 0], [0, 0, 2]]],
                "a_elem": [[0, 0, 0], [[0, 1, 0], [2, 0, 0], [0, 0, 2]]],
                "b_elem": [[0, 1, 1], [[0, 1, 0], [2, 0, 0], [0, 0, 2]]],
            },
            "maxw": 10,
            "st_cap": 8,
        },
        {
            "code_id": "rec_S5_n240_k22_688",
            "role": "new_record",
            "family": "Mixed-hyperbolic 6.8.8",
            "group_label": "Cayley S_5",
            "group_spec": {
                "kind": "Sn",
                "deg": 5,
                "a_elem": [0, 1, 3, 4, 2],
                "b_elem": [1, 2, 3, 0, 4],
            },
            "maxw": 10,
            "st_cap": 8,
        },
        {
            "code_id": "rec_SL25_n240_k34_61010",
            "role": "new_record",
            "family": "Mixed-hyperbolic 6.10.10",
            "group_label": "Cayley SL(2,5)",
            "group_spec": {
                "kind": "SL2",
                "q": 5,
                "a_elem": [0, 1, 4, 2],
                "b_elem": [0, 1, 4, 4],
            },
            "maxw": 12,
            "st_cap": 8,
        },
        {
            "code_id": "rec_SL25_n240_k62_101020",
            "role": "new_record",
            "family": "Mixed-hyperbolic 10.10.20",
            "group_label": "Cayley SL(2,5)",
            "group_spec": {
                "kind": "SL2",
                "q": 5,
                "a_elem": [0, 1, 4, 2],
                "b_elem": [0, 1, 4, 3],
            },
            "maxw": 8,
            "st_cap": 6,
        },
    ]


def instantiate_all_codes(*, verify_symplectic: bool = True) -> list[dict[str, Any]]:
    items: list[dict[str, Any]] = []
    for spec in get_code_specs():
        cid = spec["code_id"]
        alpha, beta = lib.build_cayley_hypermap_ab(spec["group_spec"])
        lat = lib.instantiate_hyperbolic_floquet_code(
            cid, alpha, beta, verify_symplectic_evolution=verify_symplectic
        )
        dem = lib.build_spacetime_dem(lat)
        items.append({"spec": spec, "lat": lat, "dem": dem})
    return items


# ==================== Compilation & Prover Execution ====================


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


def _compile_spacetime_from_source(c_source: Path, out_bin: Path) -> None:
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
        "-o",
        str(out_bin),
        str(c_source),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Spacetime C11 compilation failed: rc={proc.returncode} stderr={proc.stderr!r}")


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
    if proc.stderr.strip():
        raise RuntimeError(f"Engine 1 emitted unexpected stderr on {input_path.name}: {proc.stderr!r}")
    out = lib.loads_strict_json(proc.stdout)
    out["c_source_sha256"] = c_sha
    return out


def _run_spacetime_c(
    st_bin: Path,
    input_path: Path,
    cap: int,
    c_sha: str,
) -> dict[str, Any]:
    cmd = [str(st_bin), "--input", str(input_path), "--cap", str(cap)]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"Spacetime C11 failed on {input_path.name}: rc={proc.returncode} stderr={proc.stderr!r}")
    if proc.stderr.strip():
        raise RuntimeError(f"Spacetime C11 emitted unexpected stderr on {input_path.name}: {proc.stderr!r}")
    out = lib.loads_strict_json(proc.stdout)
    out["c_source_sha256"] = c_sha
    return out


def _run_exactb_for_snapshot(
    exactb_bin: Path,
    code_id: str,
    color: str,
    snap: dict[str, Any],
    exact_d_z: int,
    exact_d_x: int,
    tdir: Path,
) -> list[dict[str, Any]]:
    """Run compiled pinned exactB single-threaded (--threads 1) and validate live WORD supports."""
    stem = f"{code_id}_{color}"
    fx = tdir / f"{stem}.hx"
    fz = tdir / f"{stem}.hz"
    fg = tdir / f"{stem}.gens"
    fx.write_text(
        f"{snap['n']} {len(snap['hx'])}\n" + "".join(" ".join(str(q) for q in r) + "\n" for r in snap["hx"]),
        encoding="ascii",
    )
    fz.write_text(
        f"{snap['n']} {len(snap['hz'])}\n" + "".join(" ".join(str(q) for q in r) + "\n" for r in snap["hz"]),
        encoding="ascii",
    )
    has_gens = len(snap["gens"]) > 0
    if has_gens:
        fg.write_text(
            "".join(" ".join(str(v) for v in g) + "\n" for g in snap["gens"]),
            encoding="ascii",
        )
        mode_name = "translations"
        extra = ["--group", str(fg)]
    else:
        mode_name = "no_symmetry"
        extra = []

    runs: list[dict[str, Any]] = []
    for side, d_val, parity in (("Z", exact_d_z, snap["parity_Z"]), ("X", exact_d_x, snap["parity_X"])):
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
                    f"exactB failed on {code_id}:{color} ({side}, W={w_val}): rc={proc.returncode} stderr={proc.stderr!r}"
                )
            if proc.stderr.strip():
                raise RuntimeError(
                    f"exactB emitted unexpected stderr on {code_id}:{color} ({side}, W={w_val}): {proc.stderr!r}"
                )
            out_lines = proc.stdout.splitlines()
            for ln in out_lines:
                upper = ln.upper()
                if "INCOMPLETE" in upper or "NODE-LIMIT" in upper or "WARNING" in upper or "ERROR" in upper:
                    raise RuntimeError(f"exactB diagnostic on {code_id}:{color} ({side}, W={w_val}): {ln!r}")
            res_raw = next((ln for ln in out_lines if ln.startswith("RESULT ")), "")
            concl = next((ln for ln in out_lines if ln.startswith("CONCLUSION:")), "")
            word_lines = [ln for ln in out_lines if ln.startswith("WORD ")]
            res_clean = re.sub(r" (wall|cpu|setup)=[0-9.]+", "", res_raw)
            m = re.search(r"found=(\w+)", res_clean)
            found = m.group(1) if m else "?"
            if expect == "yes":
                if len(word_lines) != 1:
                    raise RuntimeError(f"exactB positive run on {code_id}:{color} ({side}, W={w_val}) missing single WORD")
                word: list[int] | None = lib.parse_exactb_word_line(
                    word_lines[0], w_val, f"{code_id}:{color}:exactB:{side}"
                )
            else:
                if word_lines:
                    raise RuntimeError(f"exactB negative run on {code_id}:{color} ({side}, W={w_val}) emitted WORD")
                word = None
            ok = proc.returncode == 0 and found == expect
            run_obj = {
                "code_id": code_id,
                "color": color,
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
                snap=snap,
                code_id=code_id,
                color=color,
                side=side,
                expected_mode=mode_name,
                expected_w=w_val,
                expected=expect,
                parity=parity,
            )
            runs.append(run_obj)
    return runs


# ==================== Pareto Dominance & Summary Computation ====================


def _pareto_dominates(a: dict[str, Any], b: dict[str, Any]) -> bool:
    """True iff code a dominates code b on (min n, max k, max d_ISG, max d_spacetime, max d_emb)."""
    return (
        a["n"] <= b["n"]
        and a["k"] >= b["k"]
        and a["d_ISG"] >= b["d_ISG"]
        and a["d_spacetime"] >= b["d_spacetime"]
        and a["d_emb"] >= b["d_emb"]
        and (
            a["n"] < b["n"]
            or a["k"] > b["k"]
            or a["d_ISG"] > b["d_ISG"]
            or a["d_spacetime"] > b["d_spacetime"]
            or a["d_emb"] > b["d_emb"]
        )
    )


def compute_summary(entries: list[dict[str, Any]]) -> dict[str, Any]:
    baselines = [e for e in entries if e["role"] == "baseline"]
    records = [e for e in entries if e["role"] == "new_record"]

    # Check mutual Pareto non-dominance among all new records, and no baseline dominates any new record
    for i, a in enumerate(records):
        for j, b in enumerate(records):
            if i != j and _pareto_dominates(a, b):
                raise ValueError(f"new record {a['code_id']} dominates new record {b['code_id']}")
        for base in baselines:
            if _pareto_dominates(base, a):
                raise ValueError(f"baseline {base['code_id']} dominates new record {a['code_id']}")

    hb_dominated_ids = sorted(
        b["code_id"]
        for b in baselines
        if b["code_id"].startswith("base_hb_") and any(_pareto_dominates(r, b) for r in records)
    )
    spacetime_drop_baselines = sorted(
        b["code_id"] for b in baselines if b["d_spacetime"] < b["d_ISG"]
    )
    zero_drop_d6_records = sorted(
        r["code_id"] for r in records if r["d_ISG"] >= 6 and r["d_spacetime"] == r["d_ISG"]
    )
    best_eff_rec = max(
        records,
        key=lambda r: (
            r["k"] * r["d_spacetime"] * r["d_spacetime"] * 10000 // r["n"],
            r["k"],
            -r["n"],
        ),
    )
    return {
        "total_codes": len(entries),
        "baseline_count": len(baselines),
        "new_record_count": len(records),
        "total_css_isg_snapshots_certified": 3 * len(entries),
        "total_exactb_runs": 12 * len(entries),
        "total_exactb_word_witnesses": 6 * len(entries),
        "total_spacetime_dems_certified": len(entries),
        "new_records_mutually_nondominated": True,
        "no_baseline_dominates_new_record": True,
        "hb_baselines_strictly_dominated_by_new_records": hb_dominated_ids,
        "baselines_with_certified_spacetime_drop": spacetime_drop_baselines,
        "new_records_zero_drop_d6": zero_drop_d6_records,
        "smallest_n_d_st_6_code_id": min(
            (r for r in records if r["d_spacetime"] >= 6), key=lambda r: r["n"]
        )["code_id"],
        "highest_k_dst2_over_n_record_id": best_eff_rec["code_id"],
        "highest_k_dst2_over_n": lib.rational_dict(
            best_eff_rec["k"] * best_eff_rec["d_spacetime"] * best_eff_rec["d_spacetime"],
            best_eff_rec["n"],
        ),
    }


# ==================== Subcommands: build, certify, verify ====================


def cmd_build() -> None:
    prior = build_prior_art_pin()
    lib.write_strict_json(OUT_PRIOR_ART, prior)
    items = instantiate_all_codes(verify_symplectic=True)
    INPUTS_DIR.mkdir(parents=True, exist_ok=True)
    expected_files: set[str] = set()
    for item in items:
        cid = item["spec"]["code_id"]
        lat = item["lat"]
        dem = item["dem"]
        for col in lib.COLORS:
            fname = f"{cid}_{col}.txt"
            expected_files.add(fname)
            lib.write_atomic_ascii(INPUTS_DIR / fname, lib.format_css_certifier_input(lat["isg_snapshots"][col]))
        st_name = f"{cid}_st.txt"
        expected_files.add(st_name)
        lib.write_atomic_ascii(INPUTS_DIR / st_name, lib.format_spacetime_input(dem))
    for p in INPUTS_DIR.iterdir():
        if p.name not in expected_files:
            p.unlink()
    print(f"Built {OUT_PRIOR_ART.relative_to(ROOT)} and {len(expected_files)} input files in {INPUTS_DIR.relative_to(ROOT)}.")


def cmd_certify(exactb_source: Path, engine1_threads: int) -> None:
    if not lib.is_strict_int(engine1_threads) or engine1_threads < 1 or engine1_threads > 16:
        raise ValueError(f"invalid engine1_threads: {engine1_threads!r}")

    # Source-staged read-once compilation (ZERO TOCTOU!)
    lib.reject_symlink_path(exactb_source)
    lib.reject_symlink_path(C_ENGINE1_SOURCE)
    lib.reject_symlink_path(C_SPACETIME_SOURCE)
    xb_bytes = exactb_source.read_bytes()
    xb_sha = lib.sha256_bytes(xb_bytes)
    if xb_sha != lib.EXACTB_EXPECTED_SHA256:
        raise ValueError(f"exactB.c SHA-256 mismatch: {xb_sha} != {lib.EXACTB_EXPECTED_SHA256}")

    c_e1_bytes = C_ENGINE1_SOURCE.read_bytes()
    c_e1_sha = lib.sha256_bytes(c_e1_bytes)
    if c_e1_sha != lib.ENGINE1_EXPECTED_SHA256:
        raise ValueError(f"Engine 1 C source SHA-256 mismatch: {c_e1_sha} != {lib.ENGINE1_EXPECTED_SHA256}")
    c_st_bytes = C_SPACETIME_SOURCE.read_bytes()
    c_st_sha = lib.sha256_bytes(c_st_bytes)
    if c_st_sha != lib.SPACETIME_EXPECTED_SHA256:
        raise ValueError(f"Spacetime C source SHA-256 mismatch: {c_st_sha} != {lib.SPACETIME_EXPECTED_SHA256}")

    cmd_build()

    lib_sha = lib.sha256_bytes(LIB_SOURCE.read_bytes())
    certify_sha = lib.sha256_bytes(CERTIFY_SOURCE.read_bytes())
    prior_sha = lib.sha256_bytes(OUT_PRIOR_ART.read_bytes())

    items = instantiate_all_codes(verify_symplectic=True)
    entries: list[dict[str, Any]] = []
    exactb_runs: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="hf_cert_") as tmp:
        tdir = Path(tmp)
        staged_e1 = tdir / "certify_hyperbolic_floquet_exact.c"
        staged_st = tdir / "certify_hyperbolic_floquet_spacetime.c"
        staged_xb = tdir / "exactB.c"
        staged_e1.write_bytes(c_e1_bytes)
        staged_st.write_bytes(c_st_bytes)
        staged_xb.write_bytes(xb_bytes)

        e1_bin = tdir / "certify_hyperbolic_floquet_exact"
        st_bin = tdir / "certify_hyperbolic_floquet_spacetime"
        xb_bin = tdir / "exactB_verified"
        _compile_engine1_from_source(staged_e1, e1_bin)
        _compile_spacetime_from_source(staged_st, st_bin)
        _compile_exactb_from_source(staged_xb, xb_bin)

        for item in items:
            spec = item["spec"]
            lat = item["lat"]
            dem = item["dem"]
            cid = spec["code_id"]

            color_certs: dict[str, dict[str, Any]] = {}
            d_isg = 10**9
            d_emb = 10**9

            for col in lib.COLORS:
                snap = lat["isg_snapshots"][col]
                inp_path = INPUTS_DIR / f"{cid}_{col}.txt"
                inp_sha = lib.sha256_bytes(inp_path.read_bytes())
                sym_mode = 1 if len(snap["gens"]) > 0 else 0
                e1_raw = _run_engine1(e1_bin, inp_path, spec["maxw"], engine1_threads, sym_mode, c_e1_sha)
                e1_val = lib.validate_engine1_result(
                    e1_raw,
                    snap,
                    inp_sha,
                    c_e1_sha,
                    f"{cid}:{col}",
                    expected_maxw=spec["maxw"],
                    expected_sym_mode=sym_mode,
                )
                dx = e1_val["exact_d_X"]
                dz = e1_val["exact_d_Z"]
                if (dz & 1) != 0:
                    raise ValueError(f"{cid}:{col}: exact d_Z={dz} must be even (2 qubits per {col}-edge)")
                dz_emb = dz // 2
                dx_emb = dx
                d_isg = min(d_isg, dx, dz)
                d_emb = min(d_emb, dx_emb, dz_emb)

                xb_runs_col = _run_exactb_for_snapshot(xb_bin, cid, col, snap, dz, dx, tdir)
                exactb_runs.extend(xb_runs_col)

                color_certs[col] = {
                    "input_relpath": str(inp_path.relative_to(ROOT)),
                    "input_sha256": inp_sha,
                    "mx": snap["mx"],
                    "mz": snap["mz"],
                    "rank_x": snap["rank_x"],
                    "rank_z": snap["rank_z"],
                    "w_x": snap["w_x"],
                    "w_z": snap["w_z"],
                    "parity_Z": snap["parity_Z"],
                    "parity_X": snap["parity_X"],
                    "exact_d_X": dx,
                    "exact_d_Z": dz,
                    "embedded_d_X": dx_emb,
                    "embedded_d_Z": dz_emb,
                    "engine1": e1_raw,
                }

            # Spacetime dual-prover certification (C11 UBSan + Independent Python BFS + Circuit Simulation!)
            st_inp_path = INPUTS_DIR / f"{cid}_st.txt"
            st_inp_sha = lib.sha256_bytes(st_inp_path.read_bytes())
            st_c_raw = _run_spacetime_c(st_bin, st_inp_path, spec["st_cap"], c_st_sha)
            st_c_val = lib.validate_spacetime_c_result(
                st_c_raw, dem, st_inp_sha, c_st_sha, f"{cid}:st", spec["st_cap"]
            )
            st_py = lib.exact_spacetime_bfs_python(dem, spec["st_cap"])
            if st_py["exact_d_spacetime"] != st_c_val["exact_d_spacetime"]:
                raise ValueError(
                    f"{cid}: spacetime dual-prover disagreement C11={st_c_val['exact_d_spacetime']} != Py={st_py['exact_d_spacetime']}"
                )
            d_st = st_c_val["exact_d_spacetime"]
            if d_st > d_isg:
                raise ValueError(f"{cid}: impossible d_spacetime={d_st} > d_ISG={d_isg}")

            # Verify BOTH C11 and Python spacetime witnesses via Pauli-frame + projective stabilizer circuit simulation!
            run_proj = lat["n"] <= 240
            circ_check_c = lib.verify_spacetime_witness_by_circuit_simulation(
                lat, dem, st_c_val["witness_fault_instances"], d_st, run_full_stabilizer_sim=run_proj
            )
            if not lib.strict_json_equal(st_c_val["logical_flip_mask_hex"], circ_check_c["logical_flip_mask_hex"]):
                raise ValueError(
                    f"{cid}: spacetime C11 mask {st_c_val['logical_flip_mask_hex']!r} != "
                    f"circuit simulation mask {circ_check_c['logical_flip_mask_hex']!r}"
                )
            if not lib.strict_json_equal(st_c_val["states_visited"], st_py["states_visited"]):
                raise ValueError(
                    f"{cid}: spacetime C11 states_visited={st_c_val['states_visited']} != "
                    f"Python BFS states_visited={st_py['states_visited']}"
                )
            _ = lib.verify_spacetime_witness_by_circuit_simulation(
                lat, dem, st_py["witness_fault_instances"], d_st, run_full_stabilizer_sim=False
            )

            entry: dict[str, Any] = {
                "code_id": cid,
                "role": spec["role"],
                "family": spec["family"],
                "group_label": spec["group_label"],
                "group_spec": spec["group_spec"],
                "tiling_label": lat["tiling_label"],
                "n": lat["n"],
                "m": lat["m"],
                "num_edges": lat["num_edges"],
                "num_faces": lat["num_faces"],
                "face_counts": lat["face_counts"],
                "face_profile": lat["face_profile"],
                "chi": lat["chi"],
                "genus": lat["genus"],
                "k": lat["k"],
                "aut_order": lat["aut_order"],
                "aut_gens_count": len(lat["gens"]),
                "aut_orbits": lat["orbits"],
                "symplectic_6round_verified": lat["symplectic_6round_verified"],
                "d_ISG": d_isg,
                "d_spacetime": d_st,
                "d_emb": d_emb,
                "spacetime_drop": d_isg - d_st,
                "rate_k_over_n": lib.rational_dict(lat["k"], lat["n"]),
                "eff_k_d_isg2_over_n": lib.rational_dict(lat["k"] * d_isg * d_isg, lat["n"]),
                "eff_k_d_st2_over_n": lib.rational_dict(lat["k"] * d_st * d_st, lat["n"]),
                "maxw": spec["maxw"],
                "st_cap": spec["st_cap"],
                "isg_by_color": color_certs,
                "spacetime": {
                    "input_relpath": str(st_inp_path.relative_to(ROOT)),
                    "input_sha256": st_inp_sha,
                    "num_faces": dem["num_faces"],
                    "num_faults_per_period": len(dem["faults"]),
                    "exact_d_spacetime": d_st,
                    "python_bfs_agrees": True,
                    "spacetime_c11": st_c_raw,
                    "circuit_simulation_check": circ_check_c,
                },
            }
            if "published_ref" in spec:
                entry["published_ref"] = spec["published_ref"]
            entries.append(entry)
            print(
                f"  CERTIFIED {cid:28s}: [[{lat['n']:3d}, {lat['k']:2d}]] "
                f"d_ISG={d_isg} d_st={d_st} d_emb={d_emb} "
                f"kd_st^2/n={entry['eff_k_d_st2_over_n']['decimal_2']} exactB=12/12 OK",
                flush=True,
            )

    summary = compute_summary(entries)
    frontier = {
        "schema": "qc-lab/hyperbolic-floquet-spacetime-frontier/v1",
        "schedule": lib.EXPECTED_SCHEDULE,
        "noise_model": lib.EXPECTED_NOISE_MODEL,
        "sources": {
            "library_relpath": str(LIB_SOURCE.relative_to(ROOT)),
            "library_sha256": lib_sha,
            "certify_relpath": str(CERTIFY_SOURCE.relative_to(ROOT)),
            "certify_sha256": certify_sha,
            "engine1_c_relpath": str(C_ENGINE1_SOURCE.relative_to(ROOT)),
            "engine1_c_sha256": c_e1_sha,
            "spacetime_c_relpath": str(C_SPACETIME_SOURCE.relative_to(ROOT)),
            "spacetime_c_sha256": c_st_sha,
            "prior_art_pin_relpath": str(OUT_PRIOR_ART.relative_to(ROOT)),
            "prior_art_pin_sha256": prior_sha,
        },
        "summary": summary,
        "codes": entries,
    }
    lib.write_strict_json(OUT_FRONTIER, frontier)
    frontier_sha = lib.sha256_bytes(OUT_FRONTIER.read_bytes())

    exactb_doc = {
        "schema": "qc-lab/hyperbolic-floquet-exactB-crosscheck/v1",
        "program": {
            "repository": lib.EXACTB_REPO,
            "commit": lib.EXACTB_COMMIT,
            "file": "two-block-and-amplified-codes/src/exactB.c",
            "sha256": lib.EXACTB_EXPECTED_SHA256,
            "license": "MIT",
        },
        "frontier_relpath": str(OUT_FRONTIER.relative_to(ROOT)),
        "frontier_sha256": frontier_sha,
        "total_runs": len(exactb_runs),
        "all_agree": all(r["agrees"] is True for r in exactb_runs),
        "runs": exactb_runs,
    }
    lib.write_strict_json(OUT_EXACTB, exactb_doc)
    print(
        f"Wrote {OUT_FRONTIER.relative_to(ROOT)} and {OUT_EXACTB.relative_to(ROOT)} "
        f"({len(exactb_runs)} single-threaded exactB runs, {summary['total_exactb_word_witnesses']} WORD witnesses)."
    )


def verify_all(data_dir: Path | None = None, *, run_projective_sim: bool = True) -> dict[str, Any]:
    """Fail-closed end-to-end verification of all committed artifacts and algebraic proofs."""
    ddir = DATA_DIR if data_dir is None else data_dir
    prior_path = ddir / "prior_art_pin.json"
    frontier_path = ddir / "hyperbolic_floquet_certified_frontier.json"
    exactb_path = ddir / "crosscheck_exactB.json"
    inputs_dir = ddir / "inputs"

    prior = lib.read_strict_json(prior_path)
    frontier = lib.read_strict_json(frontier_path)
    exactb = lib.read_strict_json(exactb_path)

    # 1. Prior-art exact equality
    expected_prior = build_prior_art_pin()
    if not lib.strict_json_equal(prior, expected_prior):
        raise ValueError("prior_art_pin.json does not match build_prior_art_pin()")

    # 2. Top-level schema & exact key sets
    if not lib.strict_json_equal(frontier.get("schema"), "qc-lab/hyperbolic-floquet-spacetime-frontier/v1"):
        raise ValueError("unexpected frontier schema")
    if set(frontier.keys()) != {"schema", "schedule", "noise_model", "sources", "summary", "codes"}:
        raise ValueError(f"frontier top-level key set mismatch: {sorted(frontier.keys())!r}")
    if not lib.strict_json_equal(frontier.get("schedule"), lib.EXPECTED_SCHEDULE):
        raise ValueError("frontier schedule metadata mismatch")
    if not lib.strict_json_equal(frontier.get("noise_model"), lib.EXPECTED_NOISE_MODEL):
        raise ValueError("frontier noise_model metadata mismatch")
    if not lib.strict_json_equal(exactb.get("schema"), "qc-lab/hyperbolic-floquet-exactB-crosscheck/v1"):
        raise ValueError("unexpected exactB crosscheck schema")
    if set(exactb.keys()) != {"schema", "program", "frontier_relpath", "frontier_sha256", "total_runs", "all_agree", "runs"}:
        raise ValueError(f"crosscheck_exactB top-level key set mismatch: {sorted(exactb.keys())!r}")

    # 3. Source SHA-256 provenance
    lib_sha = lib.sha256_bytes(LIB_SOURCE.read_bytes())
    certify_sha = lib.sha256_bytes(CERTIFY_SOURCE.read_bytes())
    c_e1_sha = lib.sha256_bytes(C_ENGINE1_SOURCE.read_bytes())
    if c_e1_sha != lib.ENGINE1_EXPECTED_SHA256:
        raise ValueError(f"Engine 1 C source SHA-256 mismatch: {c_e1_sha} != {lib.ENGINE1_EXPECTED_SHA256}")
    c_st_sha = lib.sha256_bytes(C_SPACETIME_SOURCE.read_bytes())
    if c_st_sha != lib.SPACETIME_EXPECTED_SHA256:
        raise ValueError(f"Spacetime C source SHA-256 mismatch: {c_st_sha} != {lib.SPACETIME_EXPECTED_SHA256}")
    prior_sha = lib.sha256_bytes(prior_path.read_bytes())
    frontier_sha = lib.sha256_bytes(frontier_path.read_bytes())

    expected_sources = {
        "library_relpath": str(LIB_SOURCE.relative_to(ROOT)),
        "library_sha256": lib_sha,
        "certify_relpath": str(CERTIFY_SOURCE.relative_to(ROOT)),
        "certify_sha256": certify_sha,
        "engine1_c_relpath": str(C_ENGINE1_SOURCE.relative_to(ROOT)),
        "engine1_c_sha256": c_e1_sha,
        "spacetime_c_relpath": str(C_SPACETIME_SOURCE.relative_to(ROOT)),
        "spacetime_c_sha256": c_st_sha,
        "prior_art_pin_relpath": str(OUT_PRIOR_ART.relative_to(ROOT)),
        "prior_art_pin_sha256": prior_sha,
    }
    if not lib.strict_json_equal(frontier.get("sources"), expected_sources):
        raise ValueError("frontier sources SHA-256 provenance mismatch")

    expected_program = {
        "repository": lib.EXACTB_REPO,
        "commit": lib.EXACTB_COMMIT,
        "file": "two-block-and-amplified-codes/src/exactB.c",
        "sha256": lib.EXACTB_EXPECTED_SHA256,
        "license": "MIT",
    }
    if not lib.strict_json_equal(exactb.get("program"), expected_program):
        raise ValueError("exactB pinned program provenance mismatch")
    if not lib.strict_json_equal(exactb.get("frontier_relpath"), str(OUT_FRONTIER.relative_to(ROOT))):
        raise ValueError("crosscheck_exactB frontier_relpath mismatch")
    if not lib.strict_json_equal(exactb.get("frontier_sha256"), frontier_sha):
        raise ValueError("crosscheck_exactB frontier_sha256 mismatch")
    if exactb.get("all_agree") is not True:
        raise ValueError("crosscheck_exactB all_agree is not True")

    # 4. Re-instantiate all 19 codes from scratch and verify exact 1-to-1 match with frontier
    items = instantiate_all_codes(verify_symplectic=True)
    entries = frontier.get("codes")
    if not isinstance(entries, list) or len(entries) != len(items):
        raise ValueError(f"frontier codes count mismatch: {len(entries) if isinstance(entries, list) else type(entries)}")

    expected_input_files: set[str] = set()
    by_id: dict[str, tuple[dict[str, Any], dict[str, Any]]] = {}

    for item, entry in zip(items, entries):
        spec = item["spec"]
        lat = item["lat"]
        dem = item["dem"]
        cid = spec["code_id"]
        if not isinstance(entry, dict):
            raise ValueError(f"{cid}: entry must be a dict")
        expected_entry_keys = {
            "code_id", "role", "family", "group_label", "group_spec", "tiling_label",
            "n", "m", "num_edges", "num_faces", "face_counts", "face_profile",
            "chi", "genus", "k", "aut_order", "aut_gens_count", "aut_orbits",
            "symplectic_6round_verified", "d_ISG", "d_spacetime", "d_emb", "spacetime_drop",
            "rate_k_over_n", "eff_k_d_isg2_over_n", "eff_k_d_st2_over_n",
            "maxw", "st_cap", "isg_by_color", "spacetime",
        }
        if "published_ref" in spec:
            expected_entry_keys.add("published_ref")
        if set(entry.keys()) != expected_entry_keys:
            raise ValueError(f"{cid}: entry key set mismatch: {sorted(entry.keys())!r}")

        for fld, exp_val in (
            ("code_id", cid),
            ("role", spec["role"]),
            ("family", spec["family"]),
            ("group_label", spec["group_label"]),
            ("group_spec", spec["group_spec"]),
            ("tiling_label", lat["tiling_label"]),
            ("n", lat["n"]),
            ("m", lat["m"]),
            ("num_edges", lat["num_edges"]),
            ("num_faces", lat["num_faces"]),
            ("face_counts", lat["face_counts"]),
            ("face_profile", lat["face_profile"]),
            ("chi", lat["chi"]),
            ("genus", lat["genus"]),
            ("k", lat["k"]),
            ("aut_order", lat["aut_order"]),
            ("aut_gens_count", len(lat["gens"])),
            ("aut_orbits", lat["orbits"]),
            ("symplectic_6round_verified", True),
            ("maxw", spec["maxw"]),
            ("st_cap", spec["st_cap"]),
        ):
            if not lib.strict_json_equal(entry.get(fld), exp_val):
                raise ValueError(f"{cid}: field {fld} mismatch")
        if "published_ref" in spec and not lib.strict_json_equal(entry.get("published_ref"), spec["published_ref"]):
            raise ValueError(f"{cid}: published_ref mismatch")

        # Validate all 3 color ISG CSS snapshots + Engine 1 transcripts + input file hashes
        isg_map = entry.get("isg_by_color")
        if not isinstance(isg_map, dict) or set(isg_map.keys()) != set(lib.COLORS):
            raise ValueError(f"{cid}: isg_by_color keys mismatch")

        d_isg = 10**9
        d_emb = 10**9
        for col in lib.COLORS:
            snap = lat["isg_snapshots"][col]
            cc = isg_map[col]
            expected_cc_keys = {
                "input_relpath", "input_sha256", "mx", "mz", "rank_x", "rank_z",
                "w_x", "w_z", "parity_Z", "parity_X", "exact_d_X", "exact_d_Z",
                "embedded_d_X", "embedded_d_Z", "engine1",
            }
            if not isinstance(cc, dict) or set(cc.keys()) != expected_cc_keys:
                raise ValueError(f"{cid}:{col}: isg_by_color entry malformed")
            fname = f"{cid}_{col}.txt"
            expected_input_files.add(fname)
            inp_path = inputs_dir / fname
            raw_txt = lib.read_strict_ascii(inp_path)
            want_txt = lib.format_css_certifier_input(snap)
            if raw_txt != want_txt:
                raise ValueError(f"{cid}:{col}: input file {fname} content mismatch")
            inp_sha = lib.sha256_bytes(inp_path.read_bytes())
            if not lib.strict_json_equal(cc.get("input_relpath"), f"data/hyperbolic_floquet/inputs/{fname}"):
                raise ValueError(f"{cid}:{col}: input_relpath mismatch")
            if not lib.strict_json_equal(cc.get("input_sha256"), inp_sha):
                raise ValueError(f"{cid}:{col}: input_sha256 mismatch")

            sym_mode = 1 if len(snap["gens"]) > 0 else 0
            e1_val = lib.validate_engine1_result(
                cc["engine1"],
                snap,
                inp_sha,
                c_e1_sha,
                f"{cid}:{col}",
                expected_maxw=spec["maxw"],
                expected_sym_mode=sym_mode,
            )
            dx = e1_val["exact_d_X"]
            dz = e1_val["exact_d_Z"]
            if (dz & 1) != 0:
                raise ValueError(f"{cid}:{col}: odd d_Z={dz}")
            for fld, exp_val in (
                ("mx", snap["mx"]),
                ("mz", snap["mz"]),
                ("rank_x", snap["rank_x"]),
                ("rank_z", snap["rank_z"]),
                ("w_x", snap["w_x"]),
                ("w_z", snap["w_z"]),
                ("parity_Z", snap["parity_Z"]),
                ("parity_X", snap["parity_X"]),
                ("exact_d_X", dx),
                ("exact_d_Z", dz),
                ("embedded_d_X", dx),
                ("embedded_d_Z", dz // 2),
            ):
                if not lib.strict_json_equal(cc.get(fld), exp_val):
                    raise ValueError(f"{cid}:{col}: field {fld} mismatch")
            d_isg = min(d_isg, dx, dz)
            d_emb = min(d_emb, dx, dz // 2)

        # Validate spacetime DEM input + Spacetime C11 transcript + Independent Python BFS + Circuit Simulation!
        st_block = entry.get("spacetime")
        expected_st_keys = {
            "input_relpath", "input_sha256", "num_faces", "num_faults_per_period",
            "exact_d_spacetime", "python_bfs_agrees", "spacetime_c11", "circuit_simulation_check",
        }
        if not isinstance(st_block, dict) or set(st_block.keys()) != expected_st_keys:
            raise ValueError(f"{cid}: spacetime block malformed")
        st_fname = f"{cid}_st.txt"
        expected_input_files.add(st_fname)
        st_inp_path = inputs_dir / st_fname
        st_raw_txt = lib.read_strict_ascii(st_inp_path)
        st_want_txt = lib.format_spacetime_input(dem)
        if st_raw_txt != st_want_txt:
            raise ValueError(f"{cid}: spacetime input {st_fname} content mismatch")
        st_inp_sha = lib.sha256_bytes(st_inp_path.read_bytes())
        if not lib.strict_json_equal(st_block.get("input_relpath"), f"data/hyperbolic_floquet/inputs/{st_fname}"):
            raise ValueError(f"{cid}: spacetime input_relpath mismatch")
        if not lib.strict_json_equal(st_block.get("input_sha256"), st_inp_sha):
            raise ValueError(f"{cid}: spacetime input_sha256 mismatch")

        st_c_val = lib.validate_spacetime_c_result(
            st_block["spacetime_c11"], dem, st_inp_sha, c_st_sha, f"{cid}:st", spec["st_cap"]
        )
        st_py = lib.exact_spacetime_bfs_python(dem, spec["st_cap"])
        d_st = st_c_val["exact_d_spacetime"]
        if st_py["exact_d_spacetime"] != d_st:
            raise ValueError(f"{cid}: spacetime C11={d_st} != Python BFS={st_py['exact_d_spacetime']}")
        if not lib.strict_json_equal(st_c_val["states_visited"], st_py["states_visited"]):
            raise ValueError(
                f"{cid}: spacetime C11 states_visited={st_c_val['states_visited']} != "
                f"Python BFS states_visited={st_py['states_visited']}"
            )

        do_proj = run_projective_sim and lat["n"] <= 240
        circ_chk = lib.verify_spacetime_witness_by_circuit_simulation(
            lat, dem, st_c_val["witness_fault_instances"], d_st, run_full_stabilizer_sim=do_proj
        )
        if not lib.strict_json_equal(st_c_val["logical_flip_mask_hex"], circ_chk["logical_flip_mask_hex"]):
            raise ValueError(
                f"{cid}: spacetime C11 logical_flip_mask_hex={st_c_val['logical_flip_mask_hex']!r} != "
                f"circuit simulation mask={circ_chk['logical_flip_mask_hex']!r}"
            )
        for fld, exp_val in (
            ("num_faces", dem["num_faces"]),
            ("num_faults_per_period", len(dem["faults"])),
            ("exact_d_spacetime", d_st),
            ("python_bfs_agrees", True),
        ):
            if not lib.strict_json_equal(st_block.get(fld), exp_val):
                raise ValueError(f"{cid}: spacetime.{fld} mismatch")
        if do_proj:
            if not lib.strict_json_equal(st_block.get("circuit_simulation_check"), circ_chk):
                raise ValueError(f"{cid}: spacetime circuit_simulation_check mismatch")
        else:
            stored_chk = st_block.get("circuit_simulation_check")
            if not isinstance(stored_chk, dict):
                raise ValueError(f"{cid}: spacetime circuit_simulation_check must be dict")
            proj_flag = stored_chk.get("projective_circuit_verified")
            expected_proj_flag = lat["n"] <= 240
            if not isinstance(proj_flag, bool) or proj_flag is not expected_proj_flag:
                raise ValueError(
                    f"{cid}: invalid projective_circuit_verified={proj_flag!r} "
                    f"(expected strict bool {expected_proj_flag!r})"
                )
            want_chk = dict(circ_chk)
            want_chk["projective_circuit_verified"] = expected_proj_flag
            if not lib.strict_json_equal(stored_chk, want_chk):
                raise ValueError(f"{cid}: spacetime circuit_simulation_check mismatch")

        # Validate top-level distances and rational efficiencies
        for fld, exp_val in (
            ("d_ISG", d_isg),
            ("d_spacetime", d_st),
            ("d_emb", d_emb),
            ("spacetime_drop", d_isg - d_st),
            ("rate_k_over_n", lib.rational_dict(lat["k"], lat["n"])),
            ("eff_k_d_isg2_over_n", lib.rational_dict(lat["k"] * d_isg * d_isg, lat["n"])),
            ("eff_k_d_st2_over_n", lib.rational_dict(lat["k"] * d_st * d_st, lat["n"])),
        ):
            if not lib.strict_json_equal(entry.get(fld), exp_val):
                raise ValueError(f"{cid}: top-level field {fld} mismatch")

        by_id[cid] = (lat, entry)

    # 5. Stray file check in inputs/
    lib.reject_symlink_path(inputs_dir)
    actual_input_files = {p.name for p in inputs_dir.iterdir()}
    if actual_input_files != expected_input_files:
        raise ValueError(
            f"inputs/ directory mismatch: extra={sorted(actual_input_files - expected_input_files)!r}, "
            f"missing={sorted(expected_input_files - actual_input_files)!r}"
        )

    # 6. Summary & Pareto dominance check
    expected_summary = compute_summary(entries)
    if not lib.strict_json_equal(frontier.get("summary"), expected_summary):
        raise ValueError("frontier summary mismatch")

    # 7. Verify ALL 228 single-threaded exactB runs + 114 WORD witnesses (zero extras, zero missing!)
    runs = exactb.get("runs")
    if not isinstance(runs, list):
        raise ValueError("exactB runs must be a list")
    if not lib.strict_json_equal(exactb.get("total_runs"), len(runs)):
        raise ValueError("exactB total_runs mismatch")
    if len(runs) != 12 * len(entries):
        raise ValueError(f"exactB run count mismatch: {len(runs)} != {12 * len(entries)}")

    seen_keys: set[tuple[str, str, str, int]] = set()
    for run in runs:
        if not isinstance(run, dict):
            raise ValueError("exactB run must be a dict")
        cid = run.get("code_id")
        col = run.get("color")
        side = run.get("side")
        w_val = run.get("W")
        if cid not in by_id or col not in lib.COLORS or side not in ("Z", "X") or not lib.is_strict_int(w_val):
            raise ValueError(f"malformed exactB run key: {(cid, col, side, w_val)!r}")
        lat, entry = by_id[cid]
        snap = lat["isg_snapshots"][col]
        cc = entry["isg_by_color"][col]
        d_val = cc["exact_d_Z"] if side == "Z" else cc["exact_d_X"]
        if w_val == d_val - 1:
            expect = "none"
        elif w_val == d_val:
            expect = "yes"
        else:
            raise ValueError(f"{cid}:{col}: unexpected exactB W={w_val} for d_{side}={d_val}")
        key = (cid, col, side, w_val)
        if key in seen_keys:
            raise ValueError(f"duplicate exactB run: {key!r}")
        seen_keys.add(key)
        expected_mode = "translations" if len(snap["gens"]) > 0 else "no_symmetry"
        parity = snap["parity_Z"] if side == "Z" else snap["parity_X"]
        lib.validate_exactb_run(
            run,
            snap=snap,
            code_id=cid,
            color=col,
            side=side,
            expected_mode=expected_mode,
            expected_w=w_val,
            expected=expect,
            parity=parity,
        )

    expected_keys = {
        (entry["code_id"], col, side, w_val)
        for entry in entries
        for col in lib.COLORS
        for side, d_val in (
            ("Z", entry["isg_by_color"][col]["exact_d_Z"]),
            ("X", entry["isg_by_color"][col]["exact_d_X"]),
        )
        for w_val in (d_val - 1, d_val)
    }
    if seen_keys != expected_keys:
        raise ValueError("exactB run key coverage incomplete")

    baselines = [e for e in entries if e["role"] == "baseline"]
    records = [e for e in entries if e["role"] == "new_record"]
    return {
        "prior": prior,
        "frontier": frontier,
        "exactb": exactb,
        "baselines": baselines,
        "records": records,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Hyperbolic Floquet spacetime frontier dual-prover certifier.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build", help="Generate prior_art_pin.json and all exact CSS + spacetime input files.")
    p_cert = sub.add_parser(
        "certify",
        help="Stage & compile Engine 1, Spacetime C11, and SHA-256-verified exactB.c from source and run full certification.",
    )
    p_cert.add_argument("--exactb-source", type=Path, required=True, help="Path to pinned unmodified exactB.c")
    p_cert.add_argument("--engine1-threads", type=int, default=2, help="Threads for Engine 1 (exactB is always 1)")
    p_ver = sub.add_parser("verify", help="Fail-closed verification of all committed JSONs, inputs, witnesses, and circuits.")
    p_ver.add_argument("--data-dir", type=Path, default=None, help="Optional alternate data directory for mutation testing")
    p_ver.add_argument("--skip-projective-sim", action="store_true", help="Skip slow projective stabilizer sim (keep Pauli-frame + DEM)")

    args = ap.parse_args(argv)
    if args.cmd == "build":
        cmd_build()
    elif args.cmd == "certify":
        cmd_certify(args.exactb_source, args.engine1_threads)
    elif args.cmd == "verify":
        res = verify_all(data_dir=args.data_dir, run_projective_sim=not args.skip_projective_sim)
        s = res["frontier"]["summary"]
        print(
            f"VERIFIED OK: {s['baseline_count']} baselines + {s['new_record_count']} mutually non-dominated new records "
            f"({s['total_css_isg_snapshots_certified']} CSS ISG snapshots, "
            f"{s['total_exactb_runs']}/{s['total_exactb_runs']} single-thread exactB runs + "
            f"{s['total_exactb_word_witnesses']} WORD witnesses, "
            f"{s['total_spacetime_dems_certified']} dual-prover spacetime DEMs + circuit simulations)."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
