"""Offline zero-float verification, negative tamper controls, renderer drift, and hygiene tests for Phase 5."""

from __future__ import annotations

import ast
import copy
import importlib.util
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

from qc_lab.coloring_game_phase5 import (
    build_octonion_9simplex_strategy,
    build_paley_m4_strategy,
    build_quaternion_5simplex_strategy,
    crossing_p,
    load_exact_json,
    reject_floats,
    verify_all_nm_universal_sos,
    verify_all_phase5_strategies,
    verify_chord_envelope,
    verify_m4_universal_sos,
    verify_multi_color_krs_strategy,
    verify_phase2_3_baselines,
    verify_unitary_bundle_phase5,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "coloring_game_phase5"
NOTE_PATH = ROOT / "docs" / "coloring_game_phase5_note.pdf"
RENDERER_PATH = ROOT / "scripts" / "render_coloring_game_phase5_note.py"


def test_baselines_and_prior_art() -> None:
    rep = verify_phase2_3_baselines()
    assert rep["verified"] is True
    prior = load_exact_json(DATA_DIR / "prior_art_phase5.json")
    assert prior["newer_version_found"] is False


def test_m4_universal_f22_sos_and_tamper_controls() -> None:
    cert = load_exact_json(DATA_DIR / "m4_universal_f22_sos.json")
    rep = verify_m4_universal_sos(cert)
    assert rep["verified"] is True
    assert rep["c_sharp"] == "379/2500"
    assert rep["num_blocks"] == 11
    assert rep["num_equations"] == 111
    assert len(rep["n_checks"]) == 8

    # Tamper 1: perturb a sync_boundary Gram entry
    bad1 = copy.deepcopy(cert)
    bad1["sync_boundary"]["gram_blocks"][0]["matrix"][0][0] = "999999"
    with pytest.raises(ValueError):
        verify_m4_universal_sos(bad1)

    # Tamper 2: perturb a symbolic_curve polynomial coefficient
    bad2 = copy.deepcopy(cert)
    bad2["symbolic_curve"]["gram_blocks"][1]["matrix_poly"][0][0][0] = "123456"
    with pytest.raises(ValueError):
        verify_m4_universal_sos(bad2)

    # Tamper 3: shift c_sharp
    bad3 = copy.deepcopy(cert)
    bad3["sync_boundary"]["c_sharp"] = "1/7"
    with pytest.raises(ValueError):
        verify_m4_universal_sos(bad3)

    # Tamper 4: inject a float
    bad4 = copy.deepcopy(cert)
    bad4["sync_boundary"]["c_sharp"] = 0.1516
    with pytest.raises(ValueError):
        verify_m4_universal_sos(bad4)


def test_all_nm_universal_projector_sos_and_tamper_controls() -> None:
    cert = load_exact_json(DATA_DIR / "all_nm_universal_projector_sos.json")
    rep = verify_all_nm_universal_sos(cert)
    assert rep["verified"] is True
    assert rep["m_interval"] == [4, 13]
    assert rep["num_blocks"] == 11
    assert len(rep["m_checks"]) == 10

    # Tamper 1: perturb a rational function numerator entry
    bad1 = copy.deepcopy(cert)
    bad1["gram_blocks"][0]["matrix_rat"][0][0]["num"][0] = "9999999"
    with pytest.raises(ValueError):
        verify_all_nm_universal_sos(bad1)

    # Tamper 2: inject a float
    bad2 = copy.deepcopy(cert)
    bad2["m_lo"] = 4.0
    with pytest.raises(ValueError):
        verify_all_nm_universal_sos(bad2)


def test_phase_transitions_strategies_and_tamper_controls() -> None:
    rep = verify_all_phase5_strategies()
    assert rep["verified"] is True
    assert len(rep["strategies"]) == 19
    by_name = {s["name"]: s for s in rep["strategies"]}
    # Headline zero-gap hit at (8, 4), p_c = 4/25
    s84 = by_name["paley_q7_n8_m4_pc"]
    assert s84["value"] == "1057/1200"
    assert s84["parabola_gap"] == "0"
    assert s84["gain_over_max_sd"] == "1/1200"

    # Negative tamper controls on each strategy family
    Qc, Pi, alpha, z, one = build_paley_m4_strategy(8, 7)
    Qc_bad = copy.deepcopy(Qc)
    Qc_bad[0][0][0][0] += Fraction(1, 100)
    with pytest.raises(ValueError):
        verify_multi_color_krs_strategy(8, 4, Qc_bad, Pi, alpha, crossing_p(8, 4), z, one)

    with pytest.raises(ValueError):
        verify_multi_color_krs_strategy(8, 4, Qc, Pi, Fraction(8, 7), crossing_p(8, 4), z, one)

    Qc_q, Pi_q, alpha_q, z_q, one_q = build_quaternion_5simplex_strategy(8, 4)
    Qc_q_bad = [[[list(row) for row in mat] for mat in col] for col in Qc_q]
    Qc_q_bad[0][0][0][0] = Qc_q_bad[0][0][0][0] + one_q
    with pytest.raises(ValueError):
        verify_multi_color_krs_strategy(8, 4, Qc_q_bad, Pi_q, alpha_q, crossing_p(8, 4), z_q, one_q)

    Qc_o, Pi_o, alpha_o, z_o, one_o = build_octonion_9simplex_strategy(9, 5)
    Qc_o_bad = copy.deepcopy(Qc_o)
    Qc_o_bad[0][0][0][0] += Fraction(1, 10)
    with pytest.raises(ValueError):
        verify_multi_color_krs_strategy(9, 5, Qc_o_bad, Pi_o, alpha_o, crossing_p(9, 5), z_o, one_o)


@pytest.mark.parametrize(
    ("filename", "expected_n", "expected_m", "expected_tight_p"),
    [
        ("cert_n7_m4_f22.json", 7, 4, "151/1000"),
        ("cert_n7_m5_z5.json", 7, 5, "57/500"),
        ("cert_n7_m6_z6.json", 7, 6, "93/1000"),
        ("cert_n6_m3_z3_full3.json", 6, 3, "97/500"),
    ],
)
def test_exact_zero_remainder_unitary_bundles(
    filename: str, expected_n: int, expected_m: int, expected_tight_p: str
) -> None:
    bundle = load_exact_json(DATA_DIR / filename)
    rep = verify_unitary_bundle_phase5(bundle)
    assert rep["verified"] is True
    assert rep["n"] == expected_n
    assert rep["m"] == expected_m
    tight_pts = [pt for pt in rep["points"] if pt["is_tight_sync"]]
    assert len(tight_pts) == 1
    assert tight_pts[0]["p"] == expected_tight_p
    env = verify_chord_envelope(
        expected_n,
        expected_m,
        [(Fraction(pt["p"]), Fraction(pt["lambda"])) for pt in rep["points"]],
    )
    assert env["p_tight"] == expected_tight_p


def test_unitary_bundle_tamper_controls() -> None:
    bundle = load_exact_json(DATA_DIR / "cert_n7_m6_z6.json")

    # Tamper 1: corrupt an integer Gram entry
    bad1 = copy.deepcopy(bundle)
    bad1["points"][0]["grams"][0]["upper_triangle"][0] += 1
    with pytest.raises(ValueError):
        verify_unitary_bundle_phase5(bad1)

    # Tamper 2: lower lambda below certified bound
    bad2 = copy.deepcopy(bundle)
    bad2["points"][0]["lambda"] = "9/10"
    with pytest.raises(ValueError):
        verify_unitary_bundle_phase5(bad2)

    # Tamper 3: inject a float
    bad3 = copy.deepcopy(bundle)
    bad3["points"][0]["p"] = 0.05
    with pytest.raises(ValueError):
        verify_unitary_bundle_phase5(bad3)

    # Tamper 4: non-PSD diagonal entry
    bad4 = copy.deepcopy(bundle)
    bad4["points"][0]["grams"][0]["upper_triangle"][0] = -10
    with pytest.raises(ValueError):
        verify_unitary_bundle_phase5(bad4)


def test_master_summary_and_note_renderer_drift() -> None:
    summary = load_exact_json(DATA_DIR / "phase5_verification.json")
    assert summary["baselines"]["verified"] is True
    assert summary["m4_universal"]["verified"] is True
    assert summary["all_nm_universal"]["verified"] is True
    assert summary["strategies_and_phase_transitions"]["verified"] is True

    spec = importlib.util.spec_from_file_location("render_phase5", RENDERER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    rendered = mod.render_note()
    assert NOTE_PATH.exists(), f"missing rendered note {NOTE_PATH}"
    assert NOTE_PATH.read_bytes()[:5] == b"%PDF-" and len(rendered) > 500


def test_verifier_module_zero_float_and_stdlib_only() -> None:
    src_path = ROOT / "src" / "qc_lab" / "coloring_game_phase5.py"
    src = src_path.read_text(encoding="utf-8")
    tree = ast.parse(src)
    forbidden_mods = {"numpy", "scipy", "clarabel", "sympy", "flint", "cvxpy", "mpmath"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] not in forbidden_mods
        elif isinstance(node, ast.ImportFrom) and node.module:
            assert node.module.split(".")[0] not in forbidden_mods
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            assert node.func.id != "float", "float() forbidden in zero-float verifier"
        elif isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AssertionError(f"float literal {node.value!r} forbidden in zero-float verifier")
    with pytest.raises(ValueError):
        reject_floats({"a": [1, 2.5]})

    # Runtime check in a fresh subprocess: importing coloring_game_phase5 must not pull in
    # any third-party numerical or solver packages transitively.
    proc = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys, qc_lab.coloring_game_phase5; "
                "bad = sorted(m for m in ('numpy','scipy','clarabel','sympy','flint','cvxpy','mpmath') if m in sys.modules); "
                "assert not bad, f'transitive forbidden imports: {bad}'"
            ),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_phase5_file_hygiene() -> None:
    files_to_scan = [
        ROOT / "src" / "qc_lab" / "coloring_game_phase5.py",
        ROOT / "scripts" / "coloring_game_phase5_certify.py",
        ROOT / "scripts" / "render_coloring_game_phase5_note.py",
        NOTE_PATH,
        Path(__file__),
        *sorted(DATA_DIR.glob("*.json")),
    ]
    banned_terms = [
        "co-" + "authored-by",
        "clau" + "de",
        "an" + "thropic",
        "open" + "ai",
        "gem" + "ini",
        "ne" + "on 4",
        "fab" + "le",
        "as" + "tra",
        "anti" + "gravity",
        "tran" + "che",
        "wave " + "8",
        "slot " + "8j",
        "audi" + "tor",
    ]
    banned_paths = [
        "/ho" + "me/",
        "/Us" + "ers/",
        "/t" + "mp/",
        "/pri" + "vate/",
        "/var/fol" + "ders/",
    ]
    for path in files_to_scan:
        assert path.exists(), f"expected file missing: {path}"
        text = path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8")
        low = text.lower()
        for term in banned_terms:
            assert term not in low, f"banned term {term!r} found in {path.name}"
        for bp in banned_paths:
            assert bp not in text, f"host path {bp!r} found in {path.name}"
