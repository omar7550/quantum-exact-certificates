"""Dual-prover exact certification pipeline for Wave 10 Track 15:
Trivariate Tricycle (TT) CSS qLDPC Frontier with Constant-Depth Transversal CCZ.

Subcommands:
  build                                              write prior_art_pin.json & canonical inputs
  certify --engine1 BIN --exactb BIN --exactb-source FILE [--threads 2]
                                                     run Engine 1 + Engine 2 + exact CCZ verification
  verify                                             fail-closed end-to-end verification of all artifacts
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
sys.path.insert(0, str(ROOT / "scripts"))

import tt_ccz_lib as lib  # noqa: E402

C_ENGINE1_SOURCE = ROOT / "scripts" / "certify_tt_ccz_exact.c"
DATA_DIR = ROOT / "data" / "trivariate_tricycle_ccz"
INPUTS_DIR = DATA_DIR / "inputs"
OUT_PRIOR_ART = DATA_DIR / "prior_art_pin.json"
OUT_FRONTIER = DATA_DIR / "tt_ccz_certified_frontier.json"
OUT_EXACTB = DATA_DIR / "crosscheck_exactB.json"


def _ig(idx: int, dims: tuple[int, int, int]) -> tuple[int, int, int]:
    return lib.idx_g(idx, dims)


def _stcp4(dims: tuple[int, int, int], s: tuple[int, int, int], t: tuple[int, int, int]) -> tuple[list[list[int]], list[list[int]]]:
    a_in = [[0, 0, 0], list(s)]
    ts = lib.g_add(t, s, dims)
    a_out = [list(t), list(ts)]
    return a_in, a_out


def _stcp2(b: tuple[int, int, int]) -> tuple[list[list[int]], list[list[int]]]:
    return [[0, 0, 0]], [list(b)]


def _poly_union(p_in: list[list[int]], p_out: list[list[int]], p_free: list[list[int]] | None = None) -> list[list[int]]:
    terms = list(p_in) + list(p_out) + (list(p_free) if p_free else [])
    return sorted(terms)


def _make_stcp_spec(
    *,
    code_id: str,
    role: str,
    family: str,
    dims: tuple[int, int, int],
    a_in: list[list[int]],
    a_out: list[list[int]],
    b_in: list[list[int]],
    b_out: list[list[int]],
    c_in: list[list[int]],
    c_out: list[list[int]],
    ccz_method: str,
    maxw: int,
    sym0_check: bool = False,
    published_ref: str | None = None,
    published_note: str | None = None,
) -> dict[str, Any]:
    spec: dict[str, Any] = {
        "code_id": code_id,
        "role": role,
        "family": family,
        "dims": list(dims),
        "A": _poly_union(a_in, a_out),
        "B": _poly_union(b_in, b_out),
        "C": _poly_union(c_in, c_out),
        "ccz_spec": {
            "method": ccz_method,
            "A_in": a_in,
            "A_out": a_out,
            "B_in": b_in,
            "B_out": b_out,
            "C_in": c_in,
            "C_out": c_out,
        },
        "maxw": maxw,
        "sym0_check": sym0_check,
    }
    if published_ref is not None:
        spec["published_ref"] = published_ref
    if published_note is not None:
        spec["published_note"] = published_note
    return spec


def build_code_specs() -> list[dict[str, Any]]:
    """Canonical specification of all published baselines and new mutually non-dominated frontier codes."""
    specs: list[dict[str, Any]] = []

    # ---- Published Baselines: arXiv:2508.08191v3 (Jacob, McLauchlan, & Browne) ----
    specs.append({
        "code_id": "jacob_t1_72_6_12_6",
        "role": "baseline",
        "family": "3-3-3",
        "dims": [4, 3, 2],
        "A": [[0, 0, 0], [0, 1, 0], [1, 2, 0]],
        "B": [[0, 0, 0], [0, 1, 1], [2, 2, 0]],
        "C": [[0, 0, 0], [1, 2, 1], [2, 1, 0]],
        "ccz_spec": None,
        "maxw": 14,
        "sym0_check": True,
        "published_ref": "arXiv:2508.08191v3 Table I [[72,6,(12,6)]]",
        "published_note": "Weight-(3,3,3) single-shot TT benchmark (no cup-product CCZ claimed).",
    })
    specs.append(_make_stcp_spec(
        code_id="jacob_t2_21_3_6_3",
        role="baseline",
        family="2-2-2",
        dims=(7, 1, 1),
        a_in=[[0, 0, 0]], a_out=[[1, 0, 0]],
        b_in=[[0, 0, 0]], b_out=[[5, 0, 0]],
        c_in=[[0, 0, 0]], c_out=[[4, 0, 0]],
        ccz_method="jacob_cup",
        maxw=8,
        sym0_check=True,
        published_ref="arXiv:2508.08191v3 Table III [[21,3,(6,3)]]",
    ))
    specs.append(_make_stcp_spec(
        code_id="jacob_t2_36_3_8_4",
        role="baseline",
        family="2-2-2",
        dims=(12, 1, 1),
        a_in=[[0, 0, 0]], a_out=[[3, 0, 0]],
        b_in=[[0, 0, 0]], b_out=[[11, 0, 0]],
        c_in=[[0, 0, 0]], c_out=[[7, 0, 0]],
        ccz_method="jacob_cup",
        maxw=10,
        sym0_check=True,
        published_ref="arXiv:2508.08191v3 Table III [[36,3,(8,4)]]",
    ))
    specs.append(_make_stcp_spec(
        code_id="jacob_t2_81_3_15_5",
        role="baseline",
        family="2-2-2",
        dims=(9, 3, 1),
        a_in=[[0, 0, 0]], a_out=[[1, 0, 0]],
        b_in=[[0, 0, 0]], b_out=[[8, 1, 0]],
        c_in=[[0, 0, 0]], c_out=[[5, 2, 0]],
        ccz_method="jacob_cup",
        maxw=18,
        sym0_check=False,
        published_ref="arXiv:2508.08191v3 Table III [[81,3,(15,5)]]",
    ))
    specs.append(_make_stcp_spec(
        code_id="jacob_t2_114_3_19_6",
        role="baseline",
        family="2-2-2",
        dims=(38, 1, 1),
        a_in=[[0, 0, 0]], a_out=[[1, 0, 0]],
        b_in=[[0, 0, 0]], b_out=[[31, 0, 0]],
        c_in=[[0, 0, 0]], c_out=[[27, 0, 0]],
        ccz_method="jacob_cup",
        maxw=22,
        sym0_check=False,
        published_ref="arXiv:2508.08191v3 Table III [[114,3,(19,6)]]",
    ))
    specs.append(_make_stcp_spec(
        code_id="jacob_t2_210_3_28_7",
        role="baseline",
        family="2-2-2",
        dims=(70, 1, 1),
        a_in=[[0, 0, 0]], a_out=[[1, 0, 0]],
        b_in=[[0, 0, 0]], b_out=[[16, 0, 0]],
        c_in=[[0, 0, 0]], c_out=[[25, 0, 0]],
        ccz_method="jacob_cup",
        maxw=30,
        sym0_check=False,
        published_ref="arXiv:2508.08191v3 Table III [[210,3,(<=28,7)]]",
        published_note="Paper reported upper bound d_X <= 28 only; exact dual-prover certifies d_X = 28, d_Z = 7.",
    ))
    j_a_in = [[0, 0, 0], [0, 1, 0], [0, 0, 1], [0, 1, 1]]
    j_a_out = [[1, 0, 0], [1, 1, 0], [1, 2, 0], [1, 3, 0]]
    j_b_in = [[0, 0, 0], [1, 0, 0], [2, 2, 0], [3, 2, 0]]
    j_b_out = [[0, 1, 0], [1, 1, 0], [2, 1, 0], [3, 1, 0]]
    specs.append(_make_stcp_spec(
        code_id="jacob_t3_96_12_8_4",
        role="baseline",
        family="8-2-2",
        dims=(4, 4, 2),
        a_in=j_a_in, a_out=j_a_out,
        b_in=[[0, 0, 0]], b_out=[[1, 0, 0]],
        c_in=[[0, 0, 0]], c_out=[[1, 2, 1]],
        ccz_method="jacob_cup",
        maxw=10,
        sym0_check=True,
        published_ref="arXiv:2508.08191v3 Table IV [[96,12,(8,4)]]",
    ))
    specs.append(_make_stcp_spec(
        code_id="jacob_t3_96_24_4_4",
        role="baseline",
        family="8-8-2",
        dims=(4, 4, 2),
        a_in=j_a_in, a_out=j_a_out,
        b_in=j_b_in, b_out=j_b_out,
        c_in=[[0, 0, 0]], c_out=[[0, 1, 0]],
        ccz_method="jacob_cup",
        maxw=6,
        sym0_check=True,
        published_ref="arXiv:2508.08191v3 Table IV [[96,24,(4,4)]]",
    ))

    # ---- Published Baselines: arXiv:2508.10714v2 (Menon et al., PRX 16, 021014, 2026) ----
    specs.append(_make_stcp_spec(
        code_id="menon_t1_48_6_8_4",
        role="baseline",
        family="4-2-2",
        dims=(2, 2, 4),
        a_in=[[0, 1, 0], [1, 0, 1]], a_out=[[0, 0, 1], [1, 1, 2]],
        b_in=[[0, 1, 2]], b_out=[[0, 1, 3]],
        c_in=[[0, 1, 0]], c_out=[[1, 1, 1]],
        ccz_method="stcp",
        maxw=10,
        sym0_check=True,
        published_ref="arXiv:2508.10714v2 Table I/II [[48,6,(8,4)]]",
    ))
    specs.append(_make_stcp_spec(
        code_id="menon_t1_108_12_6_4",
        role="baseline",
        family="4-4-2",
        dims=(3, 3, 4),
        a_in=[[0, 0, 1], [1, 0, 3]], a_out=[[1, 1, 2], [2, 1, 0]],
        b_in=[[0, 2, 0], [1, 2, 2]], b_out=[[0, 2, 3], [1, 2, 1]],
        c_in=[[0, 0, 1]], c_out=[[1, 1, 3]],
        ccz_method="stcp",
        maxw=8,
        sym0_check=True,
        published_ref="arXiv:2508.10714v2 Table I/II [[108,12,(6 or 11,4)]]",
        published_note="Table I printed D_X=11 while Table II printed D_X=6; exact dual-prover certifies d_X = 6, d_Z = 4.",
    ))
    specs.append(_make_stcp_spec(
        code_id="menon_t1_180_12_15_6",
        role="baseline",
        family="4-4-2",
        dims=(3, 4, 5),
        a_in=[[0, 1, 3], [2, 3, 1]], a_out=[[0, 3, 0], [2, 1, 3]],
        b_in=[[1, 1, 4], [1, 2, 2]], b_out=[[2, 1, 1], [2, 2, 4]],
        c_in=[[0, 0, 4]], c_out=[[2, 0, 1]],
        ccz_method="stcp",
        maxw=18,
        sym0_check=False,
        published_ref="arXiv:2508.10714v2 Table I/II [[180,12,(15,6)]]",
    ))

    # ---- 8 Mutually Non-Dominated New TT CCZ Frontier Records ----
    d1 = (24, 1, 1)
    a1_in, a1_out = _stcp4(d1, _ig(17, d1), _ig(9, d1))
    b1_in, b1_out = _stcp4(d1, _ig(17, d1), _ig(3, d1))
    c1_in, c1_out = _stcp2(_ig(18, d1))
    specs.append(_make_stcp_spec(
        code_id="tt_72_12_7_4",
        role="record",
        family="4-4-2",
        dims=d1,
        a_in=a1_in, a_out=a1_out, b_in=b1_in, b_out=b1_out, c_in=c1_in, c_out=c1_out,
        ccz_method="stcp",
        maxw=10,
        sym0_check=True,
    ))

    d2 = (28, 1, 1)
    a2_in, a2_out = _stcp4(d2, (3, 0, 0), (12, 0, 0))
    b2_in, b2_out = _stcp4(d2, (27, 0, 0), (6, 0, 0))
    c2_in, c2_out = _stcp2((20, 0, 0))
    specs.append(_make_stcp_spec(
        code_id="tt_84_9_7_5",
        role="record",
        family="4-4-2",
        dims=d2,
        a_in=a2_in, a_out=a2_out, b_in=b2_in, b_out=b2_out, c_in=c2_in, c_out=c2_out,
        ccz_method="stcp",
        maxw=10,
        sym0_check=True,
    ))

    d3 = (4, 4, 3)
    a3_in, a3_out = _stcp4(d3, _ig(28, d3), _ig(41, d3))
    b3_in, b3_out = _stcp4(d3, _ig(11, d3), _ig(16, d3))
    c3_in, c3_out = _stcp2(_ig(25, d3))
    specs.append(_make_stcp_spec(
        code_id="tt_144_12_12_6",
        role="record",
        family="4-4-2",
        dims=d3,
        a_in=a3_in, a_out=a3_out, b_in=b3_in, b_out=b3_out, c_in=c3_in, c_out=c3_out,
        ccz_method="stcp",
        maxw=14,
        sym0_check=False,
    ))

    d4 = (6, 3, 3)
    a4_in, a4_out = _stcp4(d4, _ig(9, d4), _ig(51, d4))
    b4_in, b4_out = _stcp4(d4, _ig(53, d4), _ig(16, d4))
    c4_in, c4_out = _stcp4(d4, _ig(28, d4), _ig(35, d4))
    specs.append(_make_stcp_spec(
        code_id="tt_162_24_12_6",
        role="record",
        family="4-4-4",
        dims=d4,
        a_in=a4_in, a_out=a4_out, b_in=b4_in, b_out=b4_out, c_in=c4_in, c_out=c4_out,
        ccz_method="stcp",
        maxw=14,
        sym0_check=False,
    ))

    d5 = (3, 4, 5)
    a5_in, a5_out = _stcp4(d5, _ig(37, d5), _ig(9, d5))
    b5_in, b5_out = _stcp4(d5, _ig(22, d5), _ig(6, d5))
    c5_in, c5_out = _stcp2(_ig(14, d5))
    specs.append(_make_stcp_spec(
        code_id="tt_180_12_16_7",
        role="record",
        family="4-4-2",
        dims=d5,
        a_in=a5_in, a_out=a5_out, b_in=b5_in, b_out=b5_out, c_in=c5_in, c_out=c5_out,
        ccz_method="stcp",
        maxw=18,
        sym0_check=False,
    ))

    d6 = (4, 4, 5)
    a6_in, a6_out = _stcp4(d6, _ig(32, d6), _ig(58, d6))
    b6_in, b6_out = _stcp4(d6, _ig(22, d6), _ig(8, d6))
    c6_in, c6_out = _stcp4(d6, _ig(72, d6), _ig(49, d6))
    specs.append(_make_stcp_spec(
        code_id="tt_240_18_16_8",
        role="record",
        family="4-4-4",
        dims=d6,
        a_in=a6_in, a_out=a6_out, b_in=b6_in, b_out=b6_out, c_in=c6_in, c_out=c6_out,
        ccz_method="stcp",
        maxw=18,
        sym0_check=False,
    ))

    d7 = (3, 5, 6)
    a7_in, a7_out = _stcp4(d7, _ig(40, d7), _ig(59, d7))
    b7_in, b7_out = _stcp4(d7, _ig(23, d7), _ig(9, d7))
    c7_in, c7_out = _stcp2(_ig(50, d7))
    specs.append(_make_stcp_spec(
        code_id="tt_270_12_18_8",
        role="record",
        family="4-4-2",
        dims=d7,
        a_in=a7_in, a_out=a7_out, b_in=b7_in, b_out=b7_out, c_in=c7_in, c_out=c7_out,
        ccz_method="stcp",
        maxw=20,
        sym0_check=False,
    ))

    d8 = (92, 1, 1)
    a8_in, a8_out = _stcp2((1, 0, 0))
    b8_in, b8_out = _stcp2((35, 0, 0))
    c8_in, c8_out = _stcp2((41, 0, 0))
    specs.append(_make_stcp_spec(
        code_id="tt_276_3_34_8",
        role="record",
        family="2-2-2",
        dims=d8,
        a_in=a8_in, a_out=a8_out, b_in=b8_in, b_out=b8_out, c_in=c8_in, c_out=c8_out,
        ccz_method="jacob_cup",
        maxw=36,
        sym0_check=False,
    ))

    return specs


def build_prior_art_pin() -> dict[str, Any]:
    """Build exact zero-float prior-art pin covering arXiv:2508.08191v3, arXiv:2508.10714v2, 3DTC, and related work."""
    def _row(
        code_id: str,
        source: str,
        table: str,
        family: str,
        dims: list[int],
        n: int,
        k: int,
        dx: int,
        dx_exact: bool,
        dz: int,
        dz_exact: bool,
        wx: int,
        wz: int,
        has_ccz: bool,
        ccz_deg: int | None,
        polys: dict[str, str],
        note: str = "",
    ) -> dict[str, Any]:
        d = min(dx, dz)
        return {
            "id": code_id,
            "source": source,
            "table": table,
            "family": family,
            "dims": dims,
            "n": n,
            "k": k,
            "d_X": dx,
            "d_X_reported_exact": dx_exact,
            "d_Z": dz,
            "d_Z_reported_exact": dz_exact,
            "d": d,
            "w_X": wx,
            "w_Z": wz,
            "has_ccz": has_ccz,
            "ccz_reported_depth_or_degree": ccz_deg,
            "kd2_over_n": [k * d * d, n],
            "k_dx_dz_over_n": [k * dx * dz, n],
            "polynomials": polys,
            "note": note,
        }

    jacob_t1 = [
        _row("jacob_t1_72_6_12_6", "arXiv:2508.08191v3", "Table I", "3-3-3", [4, 3, 2], 72, 6, 12, True, 6, True, 9, 6, False, None,
             {"A": "1 + y + xy^2", "B": "1 + yz + x^2y^2", "C": "1 + xy^2z + x^2y"}),
        _row("jacob_t1_180_12_20_8", "arXiv:2508.08191v3", "Table I", "3-3-3", [5, 4, 3], 180, 12, 20, False, 8, True, 9, 6, False, None,
             {"A": "1 + x^2y^3z + x^4y", "B": "1 + x^3 + x^4z^2", "C": "1 + x^3y^3 + x^4yz^2"},
             "Paper reports d_X <= 20 upper bound."),
        _row("jacob_t1_432_12_36_12", "arXiv:2508.08191v3", "Table I", "3-3-3", [6, 6, 4], 432, 12, 36, False, 12, True, 9, 6, False, None,
             {"A": "1 + xyz^3 + x^3y^4z^2", "B": "1 + x^3yz^2 + x^3y^2z^3", "C": "1 + x^4y^3z^3 + x^5z^2"},
             "Paper reports d_X <= 36 upper bound."),
    ]
    jacob_t2 = [
        _row("jacob_t2_21_3_6_3", "arXiv:2508.08191v3", "Table III", "2-2-2", [7, 1, 1], 21, 3, 6, True, 3, True, 6, 4, True, 2,
             {"A": "1 + x", "B": "1 + x^5", "C": "1 + x^4"}),
        _row("jacob_t2_36_3_8_3", "arXiv:2508.08191v3", "Table III", "2-2-2", [3, 2, 2], 36, 3, 8, True, 3, True, 6, 4, True, 2,
             {"A": "1 + xyz", "B": "1 + x^2z", "C": "1 + x^2y"}),
        _row("jacob_t2_36_3_8_4", "arXiv:2508.08191v3", "Table III", "2-2-2", [12, 1, 1], 36, 3, 8, True, 4, True, 6, 4, True, 2,
             {"A": "1 + x^3", "B": "1 + x^11", "C": "1 + x^7"}),
        _row("jacob_t2_48_3_8_4", "arXiv:2508.08191v3", "Table III", "2-2-2", [4, 2, 2], 48, 3, 8, True, 4, True, 6, 4, True, 2,
             {"A": "1 + x", "B": "1 + xz", "C": "1 + xy"}),
        _row("jacob_t2_54_3_9_4", "arXiv:2508.08191v3", "Table III", "2-2-2", [3, 3, 2], 54, 3, 9, True, 4, True, 6, 4, True, 2,
             {"A": "1 + yz", "B": "1 + xz", "C": "1 + xyz"}),
        _row("jacob_t2_60_3_12_4", "arXiv:2508.08191v3", "Table III", "2-2-2", [5, 2, 2], 60, 3, 12, True, 4, True, 6, 4, True, 2,
             {"A": "1 + xz", "B": "1 + xy", "C": "1 + xyz"}),
        _row("jacob_t2_81_3_15_5", "arXiv:2508.08191v3", "Table III", "2-2-2", [9, 3, 1], 81, 3, 15, True, 5, True, 6, 4, True, 2,
             {"A": "1 + x", "B": "1 + x^8y", "C": "1 + x^5y^2"}),
        _row("jacob_t2_90_3_15_5", "arXiv:2508.08191v3", "Table III", "2-2-2", [5, 3, 2], 90, 3, 15, True, 5, True, 6, 4, True, 2,
             {"A": "1 + x", "B": "1 + xy", "C": "1 + x^2y^2z"}),
        _row("jacob_t2_114_3_19_6", "arXiv:2508.08191v3", "Table III", "2-2-2", [38, 1, 1], 114, 3, 19, True, 6, True, 6, 4, True, 2,
             {"A": "1 + x", "B": "1 + x^31", "C": "1 + x^27"}),
        _row("jacob_t2_210_3_28_7", "arXiv:2508.08191v3", "Table III", "2-2-2", [70, 1, 1], 210, 3, 28, False, 7, True, 6, 4, True, 2,
             {"A": "1 + x", "B": "1 + x^16", "C": "1 + x^25"},
             "Paper reports d_X <= 28 upper bound; certified exact d_X = 28 in this work."),
    ]
    jacob_t3 = [
        _row("jacob_t3_36_3_6_4", "arXiv:2508.08191v3", "Table IV", "10-2-2", [12, 1, 1], 36, 3, 6, True, 4, True, 14, 12, True, None,
             {"A": "<x^3> + x<x^3> + x^2(1+x^3)", "B": "1 + x", "C": "1 + x^5"}),
        _row("jacob_t3_60_12_5_3", "arXiv:2508.08191v3", "Table IV", "12-2-2", [20, 1, 1], 60, 12, 5, True, 3, True, 16, 14, True, None,
             {"A": "<x^5> + x<x^5> + x^3(1+x^15) + x^14(1+x^5)", "B": "1 + x^8", "C": "1 + x^16"}),
        _row("jacob_t3_96_24_4_4", "arXiv:2508.08191v3", "Table IV", "8-8-2", [4, 4, 2], 96, 24, 4, True, 4, True, 18, 16, True, 512,
             {"A": "(1+z)(1+y) + x<y>", "B": "(1+x)(1+x^2y^2) + y<x>", "C": "1 + y"}),
        _row("jacob_t3_96_12_8_4", "arXiv:2508.08191v3", "Table IV", "8-2-2", [4, 4, 2], 96, 12, 8, True, 4, True, 12, 10, True, 32,
             {"A": "(1+z)(1+y) + x<y>", "B": "1 + x", "C": "1 + xy^2z"}),
        _row("jacob_t3_144_24_6_3", "arXiv:2508.08191v3", "Table IV", "8-2-2", [4, 4, 3], 144, 24, 6, True, 3, True, 12, 10, True, 32,
             {"A": "(1+y)(1+x^2) + z<y>", "B": "1 + z", "C": "1 + x^2y^2z"}),
        _row("jacob_t3_192_3_8_8", "arXiv:2508.08191v3", "Table IV", "18-2-2", [8, 8, 1], 192, 3, 8, True, 8, True, 22, 20, True, None,
             {"A": "<y> + x<y> + x^2(1+y)", "B": "1 + y", "C": "1 + x"}),
        _row("jacob_t3_432_72_6_3", "arXiv:2508.08191v3", "Table IV", "8-2-2", [4, 4, 9], 432, 72, 6, True, 3, True, 12, 10, True, 32,
             {"A": "(1+y)(1+x^2) + z^3<y>", "B": "1 + z^3", "C": "1 + x^2y^2z^6"},
             "3 disconnected copies of [[144,24,(6,3)]] (z appears only as z^3)."),
    ]
    menon_t1 = [
        _row("menon_t1_48_6_8_4", "arXiv:2508.10714v2", "Table I/II", "4-2-2", [2, 2, 4], 48, 6, 8, True, 4, True, 8, 6, True, 8,
             {"A": "y + z + xz + xyz^2", "B": "yz^2 + yz^3", "C": "y + xyz"}),
        _row("menon_t1_84_6_12_5", "arXiv:2508.10714v2", "Table I/II", "4-2-2", [2, 2, 7], 84, 6, 12, True, 5, True, 8, 6, True, 8,
             {"A": "y + z + xz + xyz^2", "B": "z^3 + xz^4", "C": "y + yz^4"}),
        _row("menon_t1_108_6_12_6", "arXiv:2508.10714v2", "Table I/II", "4-2-2", [3, 3, 4], 108, 6, 12, True, 6, True, 8, 6, True, 8,
             {"A": "x + z^2 + yz + x^2yz^3", "B": "y^2z + x^2yz^3", "C": "x^2 + x^2yz^2"}),
        _row("menon_t1_240_6_22_8", "arXiv:2508.10714v2", "Table I/II", "4-2-2", [4, 4, 5], 240, 6, 22, False, 8, True, 8, 6, True, 8,
             {"A": "xy^2z^3 + xy^3z^4 + x^2y^2z + x^2y^3z^2", "B": "y^3 + x^2yz^2", "C": "xz^4 + x^3y^3z"},
             "Paper reports d_X <= 22 upper bound; d_Z via Monte-Carlo/MIP."),
        _row("menon_t1_480_6_36_10", "arXiv:2508.10714v2", "Table I/II", "4-2-2", [4, 5, 8], 480, 6, 36, False, 10, True, 8, 6, True, 8,
             {"A": "x^2z^7 + x^3y^2 + y^4z^4 + xy^3z^3", "B": "z^6 + x^2y^2z^2", "C": "x^2 + x^3y^4z"}),
        _row("menon_t1_108_12_6_4", "arXiv:2508.10714v2", "Table I/II", "4-4-2", [3, 3, 4], 108, 12, 6, True, 4, True, 10, 8, True, 16,
             {"A": "z + xz^3 + xyz^2 + x^2y", "B": "y^2 + y^2z^3 + xy^2z + xy^2z^2", "C": "z + xyz^3"},
             "Table I lists D_X=11 while Table II lists D_X=6; certified exact d_X = 6, d_Z = 4 in this work."),
        _row("menon_t1_180_12_15_6", "arXiv:2508.10714v2", "Table I/II", "4-4-2", [3, 4, 5], 180, 12, 15, True, 6, True, 10, 8, True, 32,
             {"A": "yz^3 + y^3 + x^2yz^3 + x^2y^3z", "B": "xyz^4 + xy^2z^2 + x^2yz + x^2y^2z^4", "C": "z^4 + x^2z"}),
        _row("menon_t1_108_15_12_6", "arXiv:2508.10714v2", "Table I/II", "4-4-4", [3, 3, 4], 108, 15, 12, True, 6, True, 12, 8, True, 96,
             {"A": "y + y^2z + xyz^3 + x^2y^2z^2", "B": "z^2 + xy + xy^2z + x^2z^3", "C": "yz^3 + y^2z + x^2 + x^2y^2z^2"},
             "NLR CCZ circuit."),
        _row("menon_t1_270_24_15_8", "arXiv:2508.10714v2", "Table I/II", "4-4-4", [3, 5, 6], 270, 24, 15, True, 8, True, 12, 8, True, 96,
             {"A": "z^4 + y^3 + xy^2 + x^2yz^4", "B": "y^3 + y^3z + xy^4 + x^2y^2z", "C": "yz^4 + y^2z + xy^2z + xy^3z^4"},
             "NLR CCZ circuit; distances estimated with biased Monte Carlo in paper."),
        _row("menon_t1_324_12_32_12", "arXiv:2508.10714v2", "Table I/II", "4-4-4", [3, 4, 9], 324, 12, 32, False, 12, False, 12, 8, True, 128,
             {"A": "y^2z + xyz + x^2z^6 + x^2y^3z^5", "B": "z^4 + z^5 + xyz^7 + x^2y^3z^2", "C": "yz^7 + xz^7 + xy^3 + x^2y^2"}),
        _row("menon_t1_480_15_48_14", "arXiv:2508.10714v2", "Table I/II", "4-4-4", [4, 5, 8], 480, 15, 48, False, 14, False, 12, 8, True, 128,
             {"A": "x^2z^5 + x^2yz^4 + x^3y^3z^4 + x^3y^4z^3", "B": "x^2z^3 + x^2y^4z^6 + x^3z^5 + x^3yz^2", "C": "yz^5 + xz^4 + x^2y^4z^4 + x^3y^2z^5"}),
    ]
    toric_3d = [
        _row(f"3dtc_L{L}", "Vasmer-Browne PRA 2019", "3DTC [[3L^3,3,(L^2,L)]]", "2-2-2", [L, L, L], 3 * L * L * L, 3, L * L, True, L, True, 6, 4, True, 2,
             {"A": "1 + x", "B": "1 + y", "C": "1 + z"})
        for L in range(3, 9)
    ]

    return {
        "schema": "qc-lab/trivariate-tricycle-ccz-prior-art-pin/v1",
        "references": [
            {
                "arxiv_id": "2508.08191v3",
                "title": "Single-Shot Decoding and Fault-tolerant Gates with Trivariate Tricycle Codes",
                "authors": ["Abraham Jacob", "Campbell McLauchlan", "Dan E. Browne"],
                "published_date": "2025-08-11",
                "updated_date": "2026-10-02",
                "role": "Primary Trivariate Tricycle (TT) CSS qLDPC and cup-product CCZ baseline.",
            },
            {
                "arxiv_id": "2508.10714v2",
                "journal_ref": "Phys. Rev. X 16, 021014 (2026)",
                "title": "Magic tricycles: Efficient magic state generation with finite block-length quantum LDPC codes",
                "authors": ["Varun Menon", "J. Pablo Bonilla-Ataides", "Rohan Mehta", "Andi Gu", "Daniel Bochen Tan", "Mikhail D. Lukin"],
                "published_date": "2025-08-14",
                "role": "Concurrent/follow-up tricycle CCZ benchmark introducing Symmetric Triple Cup-Product (STCP) and Numerical Leibniz Rule (NLR).",
            },
            {
                "arxiv_id": "1801.04255",
                "journal_ref": "Phys. Rev. A 100, 012312 (2019)",
                "title": "Three-dimensional surface codes: Transversal gates and fault-tolerant architectures",
                "authors": ["Michael Vasmer", "Dan E. Browne"],
                "role": "3D Toric Code [[3L^3, 3, (L^2, L)]] constant-depth CCZ baseline.",
            },
            {
                "arxiv_id": "2406.19151v4",
                "title": "Multivariate Bicycle Codes",
                "authors": ["Lukas Voss", "Sim Jian Xian", "Tobias Haug", "Kishor Bharti"],
                "role": "2-block length-2 multivariate/trivariate bicycle codes (no Z-metachecks, no 3D cup-product CCZ).",
            },
            {
                "arxiv_id": "2603.17703v1",
                "title": "Independent Trivariate Bicycle Codes",
                "authors": ["Aygul Azatovna Galimova"],
                "role": "2-block length-2 trivariate bicycle codes (e.g., [[140,6,14]]; no Z-metachecks, no 3D cup-product CCZ).",
            },
            {
                "arxiv_id": "2410.16250",
                "title": "Cups and Gates I: Cohomology invariants and logical quantum operations",
                "authors": ["Nikolas P. Breuckmann", "Margarita Davydova", "Jens Niklas Eberhardt", "Nathanan Tantivasadakarn"],
                "role": "Cohomological cup-product transversal non-Clifford formalism.",
            },
            {
                "arxiv_id": "2306.16400",
                "title": "Quantum Two-Block Group Algebra Codes",
                "authors": ["Hsiang-Ku Lin", "Min-Hsiu Hsieh"],
                "role": "Group-algebra CSS code framework and transversal non-Clifford generalizations.",
            },
        ],
        "jacob_2508_08191_table1": jacob_t1,
        "jacob_2508_08191_table3_ccz": jacob_t2,
        "jacob_2508_08191_table4_ccz": jacob_t3,
        "menon_2508_10714_table1_ccz": menon_t1,
        "toric_3d_baselines": toric_3d,
    }


def _evaluate_ccz_for_spec(code: dict[str, Any], spec: dict[str, Any]) -> dict[str, Any] | None:
    ccz_spec = spec.get("ccz_spec")
    if ccz_spec is None:
        return None
    dims = tuple(int(x) for x in spec["dims"])
    q_in = [
        lib.normalize_terms(ccz_spec["A_in"], dims),
        lib.normalize_terms(ccz_spec["B_in"], dims),
        lib.normalize_terms(ccz_spec["C_in"], dims),
    ]
    q_out = [
        lib.normalize_terms(ccz_spec["A_out"], dims),
        lib.normalize_terms(ccz_spec["B_out"], dims),
        lib.normalize_terms(ccz_spec["C_out"], dims),
    ]
    shifts = lib.build_ccz_shift_triples(dims, q_in, q_out, str(ccz_spec["method"]))
    gates, layers = lib.schedule_ccz_layers(dims, shifts)
    res = lib.verify_ccz_exact(code, gates, layers, check_all_stabilizers=True)
    res["method"] = str(ccz_spec["method"])
    res["shift_triple_count"] = len(shifts)
    return res


def _dominates_nkdd(a: dict[str, Any], b: dict[str, Any]) -> bool:
    """Return True iff code `a` strictly dominates `b` in (n, k, d_X, d_Z): smaller/equal n, larger/equal k, d_X, d_Z, at least one strict."""
    le_n = a["n"] <= b["n"]
    ge_k = a["k"] >= b["k"]
    ge_dx = a["exact_d_X"] >= b["exact_d_X"]
    ge_dz = a["exact_d_Z"] >= b["exact_d_Z"]
    if not (le_n and ge_k and ge_dx and ge_dz):
        return False
    return (a["n"] < b["n"]) or (a["k"] > b["k"]) or (a["exact_d_X"] > b["exact_d_X"]) or (a["exact_d_Z"] > b["exact_d_Z"])


def check_frontier_nondominance(records: list[dict[str, Any]]) -> None:
    for i, a in enumerate(records):
        for j, b in enumerate(records):
            if i == j:
                continue
            if _dominates_nkdd(a, b):
                raise ValueError(f"frontier record {a['code_id']} dominates {b['code_id']} in (n, k, d_X, d_Z)")


def cmd_build() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    INPUTS_DIR.mkdir(parents=True, exist_ok=True)
    pin = build_prior_art_pin()
    lib.write_strict_json_atomic(OUT_PRIOR_ART, pin)

    specs = build_code_specs()
    for spec in specs:
        dims = tuple(int(x) for x in spec["dims"])
        code = lib.build_tt_chain_complex(dims, spec["A"], spec["B"], spec["C"])
        if not code["tanner_connected"]:
            raise ValueError(f"{spec['code_id']}: Tanner graph is disconnected")
        if code["rank_m"] <= 0:
            raise ValueError(f"{spec['code_id']}: rank(M_Z) must be positive")
        inp_text = lib.format_prover_input(code["n"], code["hx"], code["hz"], code["gens"])
        lib.write_text_atomic(INPUTS_DIR / f"{spec['code_id']}.txt", inp_text)
        print(
            f"BUILT {spec['code_id']:24s} [[{code['n']:3d},{code['k']:2d}]] "
            f"w=({code['w_x']:2d},{code['w_z']:2d}) rk_M={code['rank_m']:2d}",
            flush=True,
        )


def _run_engine1(binary: str, inp_path: Path, maxw: int, threads: int, sym_mode: int, c_sha: str) -> dict[str, Any]:
    cmd = [
        "nice", "-n", "15", binary,
        "--input", str(inp_path),
        "--maxw", str(maxw),
        "--threads", str(threads),
        "--split-depth", "4",
        "--sym-mode", str(sym_mode),
        "--side", "both",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    raw = lib.loads_strict_json(proc.stdout)
    raw["c_source_sha256"] = c_sha
    return raw


def _run_exactb_single(
    exactb_bin: str,
    hx_path: Path,
    hz_path: Path,
    gens_path: Path,
    code_id: str,
    side: str,
    w: int,
    expected: str,
    parity: bool,
    threads: int,
) -> dict[str, Any]:
    cmd = [
        "nice", "-n", "15", exactb_bin,
        str(hx_path), str(hz_path),
        "--side", side, "--W", str(w),
        "--threads", str(threads),
        "--group", str(gens_path),
    ]
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    out = subprocess.run(cmd, capture_output=True, text=True, env=env, check=True)
    res_line = next((ln for ln in out.stdout.splitlines() if ln.startswith("RESULT")), "")
    concl = next((ln for ln in out.stdout.splitlines() if ln.startswith("CONCLUSION")), "")
    m = re.search(r"found=(\w+)", res_line)
    found = m.group(1) if m else "?"
    cleaned_res = re.sub(r" (wall|cpu|setup)=[0-9.]+", "", res_line)
    rec: dict[str, Any] = {
        "code_id": code_id,
        "side": side,
        "mode": "translations",
        "W": w,
        "expected": expected,
        "found": found,
        "conclusion": concl,
        "result": cleaned_res,
        "agrees": True,
    }
    lib.validate_exactb_run(rec, code_id=code_id, side=side, expected_w=w, expected=expected, parity=parity)
    return rec


def cmd_certify(engine1_bin: str, exactb_bin: str, exactb_src: str, threads: int) -> None:
    cmd_build()
    c_sha = lib.sha256_bytes(C_ENGINE1_SOURCE.read_bytes())
    exactb_sha = lib.sha256_bytes(Path(exactb_src).read_bytes())
    if exactb_sha != lib.EXACTB_EXPECTED_SHA256:
        raise ValueError(f"exactB.c SHA-256 mismatch: {exactb_sha} != {lib.EXACTB_EXPECTED_SHA256}")

    specs = build_code_specs()
    entries: list[dict[str, Any]] = []
    exactb_runs: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="tt_xb_", dir="/var/tmp") as tmp_dir:
        tdir = Path(tmp_dir)
        for spec in specs:
            cid = str(spec["code_id"])
            dims = tuple(int(x) for x in spec["dims"])
            code = lib.build_tt_chain_complex(dims, spec["A"], spec["B"], spec["C"])
            inp_path = INPUTS_DIR / f"{cid}.txt"
            inp_sha = lib.sha256_bytes(inp_path.read_bytes())
            maxw = int(spec["maxw"])

            # Engine 1: sym_mode=1 with requested threads (and sym_mode=0 + threads=1 when flagged)
            raw_runs: list[dict[str, Any]] = []
            r_main = _run_engine1(engine1_bin, inp_path, maxw, threads, 1, c_sha)
            v_main = lib.validate_engine1_run(r_main, code=code, input_sha256=inp_sha, c_sha256=c_sha, label=cid)
            raw_runs.append(v_main)
            if spec.get("sym0_check"):
                r_s0 = _run_engine1(engine1_bin, inp_path, maxw, 1, 0, c_sha)
                v_s0 = lib.validate_engine1_run(r_s0, code=code, input_sha256=inp_sha, c_sha256=c_sha, label=f"{cid}:sym0")
                if (v_s0["exact_d_Z"], v_s0["exact_d_X"]) != (v_main["exact_d_Z"], v_main["exact_d_X"]):
                    raise ValueError(f"{cid}: sym_mode=0 and sym_mode=1 disagree!")
                raw_runs.append(v_s0)

            dz = int(v_main["exact_d_Z"])
            dx = int(v_main["exact_d_X"])
            d = min(dz, dx)
            n = int(code["n"])
            k = int(code["k"])

            # Engine 2: pinned unmodified exactB.c on BOTH Z and X at W = d-1 (none) and W = d (yes)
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
                        exactb_bin, hx_p, hz_p, gens_p, cid, side, w_chk, exp_tok, parity, 1
                    )
                    exactb_runs.append(xb_rec)

            # Exact CCZ circuit, schedule, code-space preservation, and logical tensor verification
            ccz_cert = _evaluate_ccz_for_spec(code, spec)

            # 3D Toric Code footprint comparison for equal d_Z and equal logical qubits k (ceil(k/3) copies of 3DTC)
            tc_copies = (k + 2) // 3
            tc_n_equiv = tc_copies * 3 * dz * dz * dz

            entry: dict[str, Any] = {
                "code_id": cid,
                "role": spec["role"],
                "family": spec["family"],
                "dims": list(dims),
                "group_order": code["group_order"],
                "polynomials": {
                    "A": spec["A"],
                    "B": spec["B"],
                    "C": spec["C"],
                    "A_str": lib.format_poly(lib.normalize_terms(spec["A"], dims)),
                    "B_str": lib.format_poly(lib.normalize_terms(spec["B"], dims)),
                    "C_str": lib.format_poly(lib.normalize_terms(spec["C"], dims)),
                },
                "ccz_spec": spec["ccz_spec"],
                "n": n,
                "k": k,
                "rank_x": code["rank_x"],
                "rank_z": code["rank_z"],
                "rank_m": code["rank_m"],
                "w_x": code["w_x"],
                "w_z": code["w_z"],
                "w_m": code["w_m"],
                "z_check_weights": code["z_check_weights"],
                "tanner_connected": code["tanner_connected"],
                "exact_d_Z": dz,
                "exact_d_X": dx,
                "exact_d": d,
                "kd2_over_n": [k * d * d, n],
                "k_dx_dz_over_n": [k * dx * dz, n],
                "rate": [k, n],
                "toric_3d_equiv_n": tc_n_equiv,
                "toric_3d_savings_ratio": [tc_n_equiv, n],
                "input_relpath": f"data/trivariate_tricycle_ccz/inputs/{cid}.txt",
                "input_sha256": inp_sha,
                "ccz_verification": ccz_cert,
                "engine1_runs": [
                    {
                        "sym_mode": r["sym_mode"],
                        "threads": r["threads"],
                        "split_depth": r["split_depth"],
                        "maxw": r["maxw"],
                        "sector_Z": r["sector_Z"],
                        "sector_X": r["sector_X"],
                    }
                    for r in raw_runs
                ],
            }
            if "published_ref" in spec:
                entry["published_ref"] = spec["published_ref"]
            if "published_note" in spec:
                entry["published_note"] = spec["published_note"]
            entries.append(entry)
            ccz_tag = (
                f"D={ccz_cert['circuit_depth']} K_CCZ={ccz_cert['decoupled_logical_ccz_count']}"
                if ccz_cert is not None
                else "no-CCZ"
            )
            print(
                f"CERTIFIED {cid:22s} [[{n:3d},{k:2d},({dx:2d},{dz:2d})]] "
                f"w=({code['w_x']:2d},{code['w_z']:2d}) rkM={code['rank_m']:2d} {ccz_tag} "
                f"kd2/n={lib.fmt_fraction_dec(k*d*d, n)} exactB=4/4",
                flush=True,
            )

    records = [e for e in entries if e["role"] == "record"]
    baselines = [e for e in entries if e["role"] == "baseline"]
    check_frontier_nondominance(records)

    frontier_doc: dict[str, Any] = {
        "schema": "qc-lab/trivariate-tricycle-ccz-certified-frontier/v1",
        "statement": (
            "Dual-prover exact-certified Trivariate Tricycle (TT) CSS qLDPC baselines "
            "(arXiv:2508.08191v3 and arXiv:2508.10714v2) and 8 mutually non-dominated new "
            "TT frontier codes with exact Z-metachecks and verified constant-depth transversal CCZ circuits."
        ),
        "source_sha256": {
            "scripts/certify_tt_ccz_exact.c": c_sha,
            "scripts/tt_ccz_lib.py": lib.sha256_bytes((ROOT / "scripts" / "tt_ccz_lib.py").read_bytes()),
            "scripts/tt_ccz_certify.py": lib.sha256_bytes(Path(__file__).read_bytes()),
            "data/trivariate_tricycle_ccz/prior_art_pin.json": lib.sha256_bytes(OUT_PRIOR_ART.read_bytes()),
        },
        "baseline_count": len(baselines),
        "record_count": len(records),
        "records_mutually_nondominated_nkdd": True,
        "entries": entries,
    }
    lib.write_strict_json_atomic(OUT_FRONTIER, frontier_doc)

    exactb_doc: dict[str, Any] = {
        "schema": "qc-lab/trivariate-tricycle-ccz-exactB-crosscheck/v1",
        "program": {
            "repository": lib.EXACTB_REPO,
            "commit": lib.EXACTB_COMMIT,
            "file": "two-block-and-amplified-codes/src/exactB.c",
            "sha256": exactb_sha,
            "license": "MIT",
        },
        "certificate_sha256": lib.sha256_bytes(OUT_FRONTIER.read_bytes()),
        "run_count": len(exactb_runs),
        "all_agree": all(r["agrees"] is True for r in exactb_runs),
        "runs": exactb_runs,
    }
    lib.write_strict_json_atomic(OUT_EXACTB, exactb_doc)
    print(
        f"WROTE {OUT_FRONTIER.relative_to(ROOT)} ({len(baselines)} baselines, {len(records)} records) "
        f"and {OUT_EXACTB.relative_to(ROOT)} ({len(exactb_runs)} exactB runs, all_agree={exactb_doc['all_agree']})",
        flush=True,
    )


def verify_all(*, data_dir: Path | None = None) -> dict[str, Any]:
    """Fail-closed end-to-end exact verification of all committed JSONs, inputs, witnesses, CCZ circuits, and exactB runs."""
    ddir = data_dir if data_dir is not None else DATA_DIR
    pin_path = ddir / "prior_art_pin.json"
    cert_path = ddir / "tt_ccz_certified_frontier.json"
    xb_path = ddir / "crosscheck_exactB.json"

    pin = lib.load_strict_json(pin_path)
    cert = lib.load_strict_json(cert_path)
    xb = lib.load_strict_json(xb_path)

    if pin.get("schema") != "qc-lab/trivariate-tricycle-ccz-prior-art-pin/v1":
        raise ValueError("unexpected prior_art_pin schema")
    if cert.get("schema") != "qc-lab/trivariate-tricycle-ccz-certified-frontier/v1":
        raise ValueError("unexpected certified frontier schema")
    if xb.get("schema") != "qc-lab/trivariate-tricycle-ccz-exactB-crosscheck/v1":
        raise ValueError("unexpected exactB crosscheck schema")

    # Verify pinned source SHA-256 hashes
    c_sha = lib.sha256_bytes(C_ENGINE1_SOURCE.read_bytes())
    src_hashes = cert.get("source_sha256")
    if not isinstance(src_hashes, dict):
        raise ValueError("missing source_sha256")
    if src_hashes.get("scripts/certify_tt_ccz_exact.c") != c_sha:
        raise ValueError("certify_tt_ccz_exact.c SHA-256 mismatch")
    if src_hashes.get("scripts/tt_ccz_lib.py") != lib.sha256_bytes((C_ENGINE1_SOURCE.parent / "tt_ccz_lib.py").read_bytes()):
        raise ValueError("tt_ccz_lib.py SHA-256 mismatch")
    if src_hashes.get("scripts/tt_ccz_certify.py") != lib.sha256_bytes((C_ENGINE1_SOURCE.parent / "tt_ccz_certify.py").read_bytes()):
        raise ValueError("tt_ccz_certify.py SHA-256 mismatch")
    if src_hashes.get("data/trivariate_tricycle_ccz/prior_art_pin.json") != lib.sha256_bytes(pin_path.read_bytes()):
        raise ValueError("prior_art_pin.json SHA-256 mismatch")

    prog = xb.get("program")
    if (
        not isinstance(prog, dict)
        or prog.get("repository") != lib.EXACTB_REPO
        or prog.get("commit") != lib.EXACTB_COMMIT
        or prog.get("sha256") != lib.EXACTB_EXPECTED_SHA256
    ):
        raise ValueError("exactB.c pinned provenance (repository/commit/sha256) mismatch")
    if xb.get("certificate_sha256") != lib.sha256_bytes(cert_path.read_bytes()):
        raise ValueError("crosscheck_exactB certificate_sha256 mismatch")
    if xb.get("all_agree") is not True:
        raise ValueError("crosscheck_exactB all_agree is not True")
    runs_raw = xb.get("runs")
    if not isinstance(runs_raw, list) or not lib.is_strict_int(xb.get("run_count")) or xb["run_count"] != len(runs_raw):
        raise ValueError("crosscheck_exactB run_count mismatch against runs list")

    xb_by_key: dict[tuple[str, str, int], dict[str, Any]] = {}
    for run in xb.get("runs", []):
        if not isinstance(run, dict):
            raise ValueError("malformed exactB run entry")
        w_raw = run.get("W")
        if not isinstance(run.get("code_id"), str) or not isinstance(run.get("side"), str) or not lib.is_strict_int(w_raw):
            raise ValueError(f"malformed exactB run key fields: {run!r}")
        key = (run["code_id"], run["side"], w_raw)
        if key in xb_by_key:
            raise ValueError(f"duplicate exactB run key: {key!r}")
        xb_by_key[key] = run

    entries = cert.get("entries")
    if not isinstance(entries, list) or not entries:
        raise ValueError("entries must be a non-empty list")

    spec_by_id = {s["code_id"]: s for s in build_code_specs()}
    records: list[dict[str, Any]] = []
    baselines: list[dict[str, Any]] = []
    for entry in entries:
        cid = str(entry["code_id"])
        if cid not in spec_by_id:
            raise ValueError(f"unexpected code_id in certificate: {cid!r}")
        expected_spec = spec_by_id[cid]
        if entry.get("published_ref") != expected_spec.get("published_ref"):
            raise ValueError(f"{cid}: published_ref mismatch against canonical spec")
        if entry.get("published_note") != expected_spec.get("published_note"):
            raise ValueError(f"{cid}: published_note mismatch against canonical spec")
        dims = lib.validate_dims(entry["dims"])
        polys = entry["polynomials"]
        code = lib.build_tt_chain_complex(dims, polys["A"], polys["B"], polys["C"])
        if not code["tanner_connected"]:
            raise ValueError(f"{cid}: Tanner graph is disconnected")
        if code["rank_m"] <= 0:
            raise ValueError(f"{cid}: rank_m <= 0")
        for fld, key in (
            ("n", "n"), ("k", "k"), ("rank_x", "rank_x"), ("rank_z", "rank_z"), ("rank_m", "rank_m"),
            ("w_x", "w_x"), ("w_z", "w_z"), ("w_m", "w_m"), ("group_order", "group_order"),
        ):
            if not lib.is_strict_int(entry.get(fld)) or entry[fld] != code[key]:
                raise ValueError(f"{cid}: {fld} mismatch ({entry.get(fld)!r} != {code[key]!r})")

        inp_rel = str(entry["input_relpath"])
        inp_path = ddir / "inputs" / Path(inp_rel).name
        rebuilt_inp = lib.format_prover_input(code["n"], code["hx"], code["hz"], code["gens"]).encode("ascii")
        if inp_path.read_bytes() != rebuilt_inp:
            raise ValueError(f"{cid}: committed input file differs from rebuilt chain complex")
        inp_sha = lib.sha256_bytes(rebuilt_inp)
        if entry.get("input_sha256") != inp_sha:
            raise ValueError(f"{cid}: input_sha256 mismatch")

        # Validate Engine 1 runs & witnesses
        e1_runs = entry.get("engine1_runs")
        if not isinstance(e1_runs, list) or not e1_runs:
            raise ValueError(f"{cid}: missing engine1_runs")
        dz = entry.get("exact_d_Z")
        dx = entry.get("exact_d_X")
        ex_d = entry.get("exact_d")
        if not (lib.is_strict_int(dz) and lib.is_strict_int(dx) and lib.is_strict_int(ex_d)):
            raise ValueError(f"{cid}: non-integer exact_d fields")
        d = min(dz, dx)
        if ex_d != d:
            raise ValueError(f"{cid}: invalid exact_d value ({ex_d!r} != {d})")
        kd2 = entry.get("kd2_over_n")
        if not lib.strict_json_equal(kd2, [code["k"] * d * d, code["n"]]):
            raise ValueError(f"{cid}: kd2_over_n mismatch")
        kdxdz = entry.get("k_dx_dz_over_n")
        if not lib.strict_json_equal(kdxdz, [code["k"] * dx * dz, code["n"]]):
            raise ValueError(f"{cid}: k_dx_dz_over_n mismatch")
        if not lib.strict_json_equal(entry.get("rate"), [code["k"], code["n"]]):
            raise ValueError(f"{cid}: rate mismatch")
        tc_n_equiv = ((code["k"] + 2) // 3) * 3 * dz * dz * dz
        if not lib.strict_json_equal(entry.get("toric_3d_equiv_n"), tc_n_equiv):
            raise ValueError(f"{cid}: toric_3d_equiv_n mismatch")
        if not lib.strict_json_equal(entry.get("toric_3d_savings_ratio"), [tc_n_equiv, code["n"]]):
            raise ValueError(f"{cid}: toric_3d_savings_ratio mismatch")

        for r_idx, raw_r in enumerate(e1_runs):
            full_r = {
                "engine": "certify_tt_ccz_exact",
                "n": code["n"],
                "mx": len(code["hx"]),
                "mz": len(code["hz"]),
                "rank_x": code["rank_x"],
                "rank_z": code["rank_z"],
                "k": code["k"],
                "max_rw_x": code["w_x"],
                "max_rw_z": code["w_z"],
                "automorphism_gens": len(code["gens"]),
                "automorphism_orbits": 3,
                "input_sha256": inp_sha,
                "c_source_sha256": c_sha,
                **raw_r,
            }
            v = lib.validate_engine1_run(full_r, code=code, input_sha256=inp_sha, c_sha256=c_sha, label=f"{cid}:r{r_idx}")
            if v["exact_d_Z"] != dz or v["exact_d_X"] != dx:
                raise ValueError(f"{cid}: Engine 1 run distance mismatch")

        # Validate Engine 2 (exactB) runs for BOTH sides at W=d-1 (none) and W=d (yes)
        parity_z = lib.all_ones_in_rowspace(code["hx_masks"], code["n"])
        parity_x = lib.all_ones_in_rowspace(code["hz_masks"], code["n"])
        for side, d_side, parity in (("Z", dz, parity_z), ("X", dx, parity_x)):
            for w_chk, exp_tok in ((d_side - 1, "none"), (d_side, "yes")):
                key = (cid, side, w_chk)
                if key not in xb_by_key:
                    raise ValueError(f"{cid}: missing exactB run for {key!r}")
                lib.validate_exactb_run(
                    xb_by_key[key], code_id=cid, side=side, expected_w=w_chk, expected=exp_tok, parity=parity
                )

        # Re-verify exact CCZ circuit, schedule, code-space preservation, and logical CCZ tensor!
        ccz_rebuilt = _evaluate_ccz_for_spec(code, {"dims": list(dims), "ccz_spec": entry.get("ccz_spec")})
        if not lib.strict_json_equal(entry.get("ccz_verification"), ccz_rebuilt):
            raise ValueError(f"{cid}: live CCZ verification does not match committed certificate")
        if entry["role"] == "record":
            if ccz_rebuilt is None or ccz_rebuilt["logical_tensor_nonzero_triples"] <= 0:
                raise ValueError(f"{cid}: frontier record must have verified non-trivial CCZ circuit")
            records.append(entry)
        elif entry["role"] == "baseline":
            baselines.append(entry)
        else:
            raise ValueError(f"{cid}: unknown role {entry['role']!r}")

    if len(xb_by_key) != 4 * len(entries) or xb["run_count"] != 4 * len(entries):
        raise ValueError(f"exactB run count mismatch: {len(xb_by_key)} != {4 * len(entries)}")
    if (
        not lib.is_strict_int(cert.get("baseline_count"))
        or not lib.is_strict_int(cert.get("record_count"))
        or cert["baseline_count"] != len(baselines)
        or cert["record_count"] != len(records)
    ):
        raise ValueError("baseline_count or record_count mismatch")
    if cert.get("records_mutually_nondominated_nkdd") is not True:
        raise ValueError("records_mutually_nondominated_nkdd must be True")
    check_frontier_nondominance(records)

    return {
        "prior_art": pin,
        "frontier": cert,
        "exactb": xb,
        "baselines": baselines,
        "records": records,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build")
    pc = sub.add_parser("certify")
    pc.add_argument("--engine1", required=True)
    pc.add_argument("--exactb", required=True)
    pc.add_argument("--exactb-source", required=True)
    pc.add_argument("--threads", type=int, default=2)
    sub.add_parser("verify")
    args = ap.parse_args(argv)
    if args.cmd == "build":
        cmd_build()
    elif args.cmd == "certify":
        cmd_certify(args.engine1, args.exactb, args.exactb_source, args.threads)
    elif args.cmd == "verify":
        res = verify_all()
        print(
            f"VERIFIED OK: {len(res['baselines'])} baselines + {len(res['records'])} mutually non-dominated records, "
            f"{len(res['exactb']['runs'])} exactB runs, 100% dual-prover + exact CCZ agreement."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
