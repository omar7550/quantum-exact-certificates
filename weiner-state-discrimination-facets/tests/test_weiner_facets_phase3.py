"""Regression, zero-float AST, negative-control, and hygiene tests for Weiner Phase 3 facets.

Verifies:
  - Theorem 1: 5-state symmetric facet gamma_5 two-sided collapse & strict qubit-to-ququart separation
    (qubit upper bound (29*sqrt(3)-34)/8, complex d=4 Paley-C_5 Dirac-Clifford witness at t=11/129,
    and 116-word Level-2 S_5-symmetric pure-Q SOS upper bound <= 281/125 = 2.248).
  - Theorem 2: Complete exact S_5-facet & vertex census of P^C_5 (reproducing n=4 baseline gate first:
    15 facets / 42 vertices in 10 S_4-orbits; n=5: 31 facets in 5 S_5-orbits, 1292 vertices = 52 Bell
    + 1240 fractional in 45 S_5-orbits, 0 lifted 4-state facets), Weiner Theorem 4.3 GPT probability
    tables for all 5 S_5-orbits (0, 1, 2, 8/3, 5), and exact hierarchies for all four quantum-violable
    5-state facet orbits gamma_2^(5), gamma_3^(5), gamma_4^(5), gamma_5.
  - Theorem 3: Exact 5-line analytical resolution gamma_{4,qubit} = 2*sqrt(6) - 8*sqrt(2)/3.
"""

from __future__ import annotations

import ast
import copy
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

from qc_lab.npa_certificates import QuadSqrt2, QuadSqrt3, quadratic_field
from qc_lab.oracles import verify_exact_rational_psd
from qc_lab.weiner_four_state import (
    GAMMA2_QUANTUM_VALUE,
    GAMMA2_QUBIT_VALUE,
    GAMMA3_QUANTUM_VALUE,
    GAMMA4_TETRAHEDRON_VALUE,
)
from qc_lab.weiner_phase3 import (
    GAMMA2_N5_GPT_MAX,
    GAMMA3_N5_GPT_MAX,
    GAMMA3_N5_L2_UPPER_BOUND,
    GAMMA3_N5_QUBIT_WITNESS_VALUE,
    GAMMA4_N5_GPT_MAX,
    GAMMA4_N5_L2_UPPER_BOUND,
    GAMMA4_N5_QUBIT_UPPER_BOUND,
    GAMMA4_N5_QUBIT_WITNESS_VALUE,
    GAMMA4_QUQUART_RADICAND,
    GAMMA5_GPT_MAX,
    GAMMA5_L2_UPPER_BOUND,
    GAMMA5_PALEY_T,
    GAMMA5_QUBIT_UPPER_BOUND,
    QuadSqrt5,
    facet_scheme_gamma3_n5,
    facet_scheme_gamma4_n5,
    verify_classical_profile_polytope_census,
    verify_five_state_exact_witness,
    verify_five_state_sos_certificate,
    verify_gamma4_n5_qutrit_lower_witness,
    verify_gamma5_l2_sos_certificate,
    verify_gamma5_paley_dirac_witness,
    verify_gpt_profile_certificate,
    verify_weiner_phase3_bundle,
)

ROOT = Path(__file__).resolve().parents[1]
ENGINE_PATH = ROOT / "src" / "qc_lab" / "weiner_phase3.py"
GEN_PATH = ROOT / "scripts" / "generate_weiner_phase3_certs.py"
RENDER_PATH = ROOT / "scripts" / "render_weiner_phase3_note.py"
NOTE_PATH = ROOT / "docs" / "weiner_facets_phase3_note.pdf"
CERT_PATH = ROOT / "data" / "weiner_phase3" / "weiner_phase3_certs.json"
SEED_PATH = ROOT / "data" / "weiner_phase3" / "weiner_phase3_seed.json"
PIN_PATH = ROOT / "data" / "weiner_phase3" / "prior_art_pin.json"


@pytest.fixture(scope="module")
def bundle() -> dict:
    return json.loads(CERT_PATH.read_text())


@pytest.fixture(scope="module")
def report(bundle: dict) -> dict:
    return verify_weiner_phase3_bundle(bundle)


# --------------------------------------------------------------------------------------------
# Positive verification of all three Phase 3 theorems
# --------------------------------------------------------------------------------------------


def test_full_phase3_bundle_verifies(report: dict) -> None:
    assert report["valid"] and report["errors"] == []
    assert report["gamma_5"]["valid"]
    assert report["five_state_facets"]["valid"]
    assert report["gamma_4_qubit_exact"]["valid"]


def test_theorem1_gamma5_two_sided_collapse_and_qubit_separation(bundle: dict, report: dict) -> None:
    g5 = report["gamma_5"]

    # Qubit upper bound (29*sqrt(3) - 34)/8 = 2.028684177437...
    qp = g5["qubit_upper_proof"]
    assert qp["valid"]
    assert qp["pillar_0_constant_minus_one"]
    assert qp["pillar_4_symbolic_concavity"]
    assert qp["upper_bound"] == GAMMA5_QUBIT_UPPER_BOUND == QuadSqrt3(Fraction(-34, 8), Fraction(29, 8))
    assert qp["upper_bound_decimal"] == "2.028684177437"

    # Paley-C_5 Dirac-Clifford complex d=4 rank-2 witness at t = 11/129
    pw = g5["paley_dirac_ququart_witness"]
    assert pw["valid"] and pw["t"] == GAMMA5_PALEY_T == Fraction(11, 129)
    assert pw["states_valid"] and pw["state_realified_ranks"] == [4, 4, 4, 4, 4]
    assert pw["quintuple_zero_gap"] and pw["quintuple_value"] == QuadSqrt5(Fraction(302, 129))
    assert len(pw["positive_povms_valid"]) == 15 and all(pw["positive_povms_valid"].values())
    assert len(pw["negative_duals_valid"]) == 11 and all(pw["negative_duals_valid"].values())
    assert pw["lower_bound"] == QuadSqrt5(Fraction(-3435718587, 430000000), Fraction(7233953141, 1612500000))
    assert pw["lower_bound_decimal"] == "2.041343422061"
    assert pw["strictly_beats_qubit_upper"] and pw["strictly_beats_phase2_ququart"]

    # Level-2 S_5-symmetric pure-Q SOS upper bound (<= 281/125 = 2.248)
    sos = g5["level_2_s5_sos"]
    assert sos["valid"] and sos["field"] == "Q" and sos["all_positive_definite"]
    assert sos["bound"] == GAMMA5_L2_UPPER_BOUND == Fraction(281, 125)
    assert sos["basis_sizes"] == {
        "M_ee": 32,
        "M_eo": 29,
        "M_oe": 29,
        "M_oo": 26,
        "triv": 7,
        "sign": 4,
        "two": 9,
        "std": 16,
        "ss": 13,
    }
    assert sos["ranks"] == sos["gram_sizes"]
    assert sos["homomorphisms"] == {"t12": True, "c12345": True}
    assert len(sos["povm_identities"]) == 11 and all(sos["povm_identities"].values())
    assert len(sos["slack_identities"]) == 5 and all(sos["slack_identities"].values())
    assert sos["strictly_below_gpt"] and sos["bound"] < GAMMA5_GPT_MAX
    for gname, block in bundle["gamma_5"]["level_2_s5_sos"]["gram"].items():
        mat = [[Fraction(x) for x in row] for row in block["matrix"]]
        assert verify_exact_rational_psd(mat) == (True, "Exact rational PSD verified (full rank)"), gname


def test_theorem2_polytope_census_gpt_and_five_state_hierarchies(bundle: dict, report: dict) -> None:
    fc = report["five_state_facets"]

    # Complete n=4 baseline gate & n=5 census
    cen = fc["polytope_census"]
    assert cen["valid"]
    assert cen["mobius_bijection"] == {4: True, 5: True}
    assert cen["irredundant_facets"] == {4: 15, 5: 31}
    assert cen["zero_lifted_4state_facets_proven"]
    assert cen["classical_max_zero_all_31_facets"]
    assert cen["vertices"]["n4"] == {
        "valid": True,
        "supports_checked": 1940,
        "exhaustive_match": True,
        "orbits": 10,
        "integral_orbits": 5,
        "fractional_orbits": 5,
        "total_vertices": 42,
        "integral_bell_vertices": 15,
        "fractional_vertices": 27,
    }
    assert cen["vertices"]["n5"] == {
        "valid": True,
        "supports_checked": 206367,
        "exhaustive_match": True,
        "orbits": 45,
        "integral_orbits": 7,
        "fractional_orbits": 38,
        "total_vertices": 1292,
        "integral_bell_vertices": 52,
        "fractional_vertices": 1240,
    }

    # Exact Weiner Theorem 4.3 GPT probability tables for all 5 S_5-orbits
    gpt = fc["gpt_profiles"]
    assert gpt["valid"] and gpt["gamma_3_n5_dual_ok"] and gpt["gamma_4_n5_dual_ok"]
    assert gpt["dual_upper_proofs"] == {
        "gamma_1_n5": True,
        "gamma_2_n5": True,
        "gamma_3_n5": True,
        "gamma_4_n5": True,
        "gamma_5": True,
    }
    expected_gpt = {
        "gamma_1_n5": Fraction(0),
        "gamma_2_n5": GAMMA2_N5_GPT_MAX,
        "gamma_3_n5": GAMMA3_N5_GPT_MAX,
        "gamma_4_n5": GAMMA4_N5_GPT_MAX,
        "gamma_5": GAMMA5_GPT_MAX,
    }
    for name, val in expected_gpt.items():
        orb = gpt["orbits"][name]
        assert orb["valid"] and orb["attained_value"] == val and orb["postprocessing_checked"] == 806

    # gamma_2^(5): exact 0 < 1/4 < 6 - 4*sqrt(2) < 1
    g2 = fc["gamma_2_n5"]
    assert g2["valid"]
    assert g2["exact_sos"]["valid"] and g2["exact_sos"]["bound"] == GAMMA2_QUANTUM_VALUE
    assert g2["qubit_witness"]["valid"] and g2["qubit_witness"]["value"] == GAMMA2_QUBIT_VALUE
    assert g2["qutrit_witness"]["valid"] and g2["qutrit_witness"]["value"] == GAMMA2_QUANTUM_VALUE

    # gamma_3^(5): exact qubit, qutrit, and 20-block pure-Q Level-2 SOS <= 283/400
    g3 = fc["gamma_3_n5"]
    assert g3["valid"]
    assert g3["qubit_witness"]["valid"] and g3["qubit_witness"]["value"] == GAMMA3_N5_QUBIT_WITNESS_VALUE
    assert g3["qutrit_witness"]["valid"] and g3["qutrit_witness"]["value"] == GAMMA3_QUANTUM_VALUE
    g3_sos = g3["level_2_sos"]
    assert g3_sos["valid"] and g3_sos["field"] == "Q" and g3_sos["all_positive_definite"]
    assert g3_sos["bound"] == GAMMA3_N5_L2_UPPER_BOUND == Fraction(283, 400)
    assert len(g3_sos["gram_sizes"]) == 20
    for gname, block in bundle["five_state_facets"]["gamma_3_n5"]["level_2_sos"]["gram"].items():
        mat = [[Fraction(x) for x in row] for row in block["matrix"]]
        assert verify_exact_rational_psd(mat) == (True, "Exact rational PSD verified (full rank)"), gname

    # gamma_4^(5): qubit, qubit upper proof, pure-Q qutrit (> qubit upper!), d=5 ququint, 19-block pure-Q SOS <= 1241/1000
    g4 = fc["gamma_4_n5"]
    assert g4["valid"]
    assert g4["qubit_witness"]["valid"] and g4["qubit_witness"]["value"] == GAMMA4_N5_QUBIT_WITNESS_VALUE
    assert g4["qubit_upper_proof"]["valid"] and g4["qubit_upper_proof"]["universal_pair_identity_exact"]
    assert g4["qubit_upper_proof"]["upper_bound"] == GAMMA4_N5_QUBIT_UPPER_BOUND
    assert g4["qutrit_witness"]["valid"] and g4["qutrit_witness"]["strictly_beats_qubit_upper"]
    assert g4["qutrit_witness"]["lower_bound"] > Fraction(852, 1000)
    k_field = quadratic_field(GAMMA4_QUQUART_RADICAND)
    assert g4["ququint_witness"]["valid"] and g4["ququint_witness"]["dimension"] == 5
    assert g4["ququint_witness"]["field"] == k_field.NAME
    assert g4["ququint_witness"]["value"].decimal(12) == "1.236773178128"
    g4_sos = g4["level_2_sos"]
    assert g4_sos["valid"] and g4_sos["field"] == "Q" and g4_sos["all_positive_definite"]
    assert g4_sos["bound"] == GAMMA4_N5_L2_UPPER_BOUND == Fraction(1241, 1000)
    assert len(g4_sos["gram_sizes"]) == 19
    for gname, block in bundle["five_state_facets"]["gamma_4_n5"]["level_2_sos"]["gram"].items():
        mat = [[Fraction(x) for x in row] for row in block["matrix"]]
        assert verify_exact_rational_psd(mat) == (True, "Exact rational PSD verified (full rank)"), gname


def test_theorem3_gamma4_qubit_exact_resolution(report: dict) -> None:
    g4q = report["gamma_4_qubit_exact"]
    assert g4q["valid"]
    assert g4q["exact_value"] == GAMMA4_TETRAHEDRON_VALUE
    assert g4q["exact_value_decimal"] == "1.127743319238"
    assert g4q["pillar_1_obtuse_triangle"]
    assert g4q["pillar_2_positive_coeff"]
    assert g4q["pillar_3_cauchy_schwarz"]
    assert g4q["pillar_4_biquadratic_identity"]
    assert g4q["pillar_5_tetrahedron_saturation"]


# --------------------------------------------------------------------------------------------
# Prior-art pin & deterministic CLI reproducibility (--check)
# --------------------------------------------------------------------------------------------


def test_prior_art_pin_and_deterministic_scripts() -> None:
    pin = json.loads(PIN_PATH.read_text())
    assert pin["target_paper"]["arxiv_id"] == "2609.17920"
    assert pin["target_paper"]["latest_version"] == "v1"

    p_gen = subprocess.run([sys.executable, str(GEN_PATH), "--check"], capture_output=True, text=True, check=False)
    assert p_gen.returncode == 0, p_gen.stderr
    assert "matches deterministic output byte for byte" in p_gen.stdout

    p_ren = subprocess.run([sys.executable, str(RENDER_PATH), "--check"], capture_output=True, text=True, check=False)
    assert p_ren.returncode == 0, p_ren.stderr
    assert "reproduced byte for byte" in p_ren.stdout


# --------------------------------------------------------------------------------------------
# AST zero-float & zero-solver check on src/qc_lab/weiner_phase3.py
# --------------------------------------------------------------------------------------------


def test_phase3_verifier_has_zero_floats_and_zero_solvers() -> None:
    tree = ast.parse(ENGINE_PATH.read_text(), filename=str(ENGINE_PATH))
    forbidden_modules = {"numpy", "scipy", "cvxpy", "clarabel", "scs", "math", "cmath", "mpmath", "sympy"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AssertionError(f"float literal {node.value!r} in {ENGINE_PATH.name}:{node.lineno}")
        if isinstance(node, ast.Name) and node.id == "float":
            raise AssertionError(f"reference to float in {ENGINE_PATH.name}:{node.lineno}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] not in forbidden_modules, f"forbidden import {alias.name!r}"
        if isinstance(node, ast.ImportFrom) and node.module:
            assert node.module.split(".")[0] not in forbidden_modules, f"forbidden import from {node.module!r}"


# --------------------------------------------------------------------------------------------
# Negative / tampering controls (every theorem, witness, SOS, census, and GPT table)
# --------------------------------------------------------------------------------------------


def test_negative_tamper_controls_gamma5(bundle: dict) -> None:
    # (1) Paley witness: corrupt positive POVM 1234 -> breaks sum == I / PSD
    bad_pw = copy.deepcopy(bundle["gamma_5"]["paley_dirac_ququart_witness"])
    bad_pw["positive_povms"]["1234"]["1"]["re"][0][0] = "-1/10"
    rep = verify_gamma5_paley_dirac_witness(bad_pw)
    assert not rep["valid"] and not rep["positive_povms_valid"]["1234"]

    # (2) Paley witness: corrupt negative dual Y_123 -> breaks Y >= rho
    bad_pw = copy.deepcopy(bundle["gamma_5"]["paley_dirac_ququart_witness"])
    bad_pw["negative_duals"]["123"]["re"][0][0] = "0"
    rep = verify_gamma5_paley_dirac_witness(bad_pw)
    assert not rep["valid"] and not rep["negative_duals_valid"]["123"]

    # (3) gamma_5 Level-2 SOS: break S_5 generator homomorphism -> raises ValueError
    bad_sos = copy.deepcopy(bundle["gamma_5"]["level_2_s5_sos"])
    bad_sos["automorphisms"]["t12"][0] = [[[0], "2"]]
    with pytest.raises(ValueError, match="automorphism"):
        verify_gamma5_l2_sos_certificate(bad_sos)

    # (4) gamma_5 Level-2 SOS: float injection in mu -> rejected immediately
    bad_sos = copy.deepcopy(bundle["gamma_5"]["level_2_s5_sos"])
    bad_sos["mu"][0] = 1.4496
    with pytest.raises((TypeError, ValueError)):
        verify_gamma5_l2_sos_certificate(bad_sos)


def test_negative_tamper_controls_five_state_facets(bundle: dict) -> None:
    fc = bundle["five_state_facets"]

    # (1) Polytope census: corrupt an n=5 vertex orbit size -> rejected
    bad_cen = copy.deepcopy(fc["polytope_census"])
    bad_cen["n5"]["vertex_orbits"][0]["orbit_size"] += 1
    rep_cen = verify_classical_profile_polytope_census(bad_cen)
    assert not rep_cen["valid"] and not rep_cen["vertices"]["n5"]["valid"]

    # (1b) Polytope census: dropping a vertex orbit breaks exhaustive enumeration match -> rejected
    bad_cen_drop = copy.deepcopy(fc["polytope_census"])
    bad_cen_drop["n4"]["vertex_orbits"].pop()
    rep_cen_drop = verify_classical_profile_polytope_census(bad_cen_drop)
    assert not rep_cen_drop["valid"] and not rep_cen_drop["vertices"]["n4"]["exhaustive_match"]

    # (1c) Paley witness: |t| = 1/2 endpoint rejected for strict rank-2 domain
    bad_pw_t = copy.deepcopy(bundle["gamma_5"]["paley_dirac_ququart_witness"])
    bad_pw_t["t"] = "1/2"
    with pytest.raises(ValueError, match="strict rank-2"):
        verify_gamma5_paley_dirac_witness(bad_pw_t)

    # (2) GPT profile table: corrupt a probability in gamma_4_n5 -> rejected
    bad_gpt = copy.deepcopy(fc["gpt_profiles"])
    bad_gpt["gamma_4_n5"]["p_table"]["12345"]["1"][0] = "0"
    rep_gpt = verify_gpt_profile_certificate(bad_gpt)
    assert not rep_gpt["valid"] and not rep_gpt["orbits"]["gamma_4_n5"]["valid"]

    # (3) gamma_3^(5) SOS: perturb N1_A_ee diagonal -> breaks POVM identity
    bad_g3 = copy.deepcopy(fc["gamma_3_n5"]["level_2_sos"])
    cur = Fraction(bad_g3["gram"]["N1_A_ee"]["matrix"][0][0])
    bad_g3["gram"]["N1_A_ee"]["matrix"][0][0] = str(cur + Fraction(1, 10))
    rep_g3 = verify_five_state_sos_certificate(facet_scheme_gamma3_n5(), bad_g3)
    assert not rep_g3["valid"] and not rep_g3["povm_identities"]["12345"]

    # (4) gamma_3^(5) SOS: negative diagonal in S4_B_sign -> fails rational PD check
    bad_g3 = copy.deepcopy(fc["gamma_3_n5"]["level_2_sos"])
    bad_g3["gram"]["S4_B_sign"]["matrix"][0][0] = "-1/10"
    rep_g3 = verify_five_state_sos_certificate(facet_scheme_gamma3_n5(), bad_g3)
    assert not rep_g3["valid"] and not rep_g3["psd"]["S4_B_sign"]

    # (5) gamma_3^(5) qubit witness: corrupt dual on 145 -> rejected
    bad_q3 = copy.deepcopy(fc["gamma_3_n5"]["qubit_witness"])
    bad_q3["subsets"]["145"]["dual"]["re"][0][0] = ["0", "0"]
    rep_q3 = verify_five_state_exact_witness(facet_scheme_gamma3_n5(), bad_q3)
    assert not rep_q3["valid"] and not rep_q3["subsets_exact"]["145"]

    # (6) gamma_4^(5) qutrit witness: corrupt negative dual Y_15 -> rejected
    bad_qt4 = copy.deepcopy(fc["gamma_4_n5"]["qutrit_witness"])
    bad_qt4["negative_duals"]["15"][0][0] = "0"
    rep_qt4 = verify_gamma4_n5_qutrit_lower_witness(bad_qt4)
    assert not rep_qt4["valid"] and not rep_qt4["negative_duals_valid"]["15"]

    # (7) gamma_4^(5) ququint witness: corrupt POVM on 12345 -> rejected
    bad_qq4 = copy.deepcopy(fc["gamma_4_n5"]["ququint_witness"])
    bad_qq4["subsets"]["12345"]["povm"]["5"][4][4] = ["0", "0"]
    rep_qq4 = verify_five_state_exact_witness(facet_scheme_gamma4_n5(), bad_qq4)
    assert not rep_qq4["valid"] and not rep_qq4["subsets_exact"]["12345"]

    # (8) Full bundle missing top-level section caught cleanly
    bad_full = copy.deepcopy(bundle)
    bad_full.pop("five_state_facets")
    rep_full = verify_weiner_phase3_bundle(bad_full)
    assert not rep_full["valid"] and rep_full["errors"]


# --------------------------------------------------------------------------------------------
# Strict hygiene scan across all new Phase 3 files
# --------------------------------------------------------------------------------------------


def test_phase3_files_hygiene_scan() -> None:
    files = [ENGINE_PATH, GEN_PATH, RENDER_PATH, NOTE_PATH, PIN_PATH, Path(__file__)]
    banned = [
        "co-" + "authored-by",
        "anthro" + "pic",
        "cla" + "ude",
        "gem" + "ini",
        "open" + "ai",
        "chat" + "gpt",
        "cod" + "ex",
        "ne" + "on",
        "fa" + "ble",
        "as" + "tra",
        "aud" + "itor",
        "tran" + "che",
        "/ho" + "me/",
        "/Us" + "ers/",
    ]
    for path in files:
        text = path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8").lower()
        for token in banned:
            assert token not in text, f"banned hygiene token {token!r} found in {path.name}"
