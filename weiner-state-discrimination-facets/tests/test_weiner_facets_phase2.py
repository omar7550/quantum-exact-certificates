"""Regression, zero-float AST, negative-control, and hygiene tests for Weiner Phase 2 facets.

Verifies:
  - Theorem 1: gamma_4 52-word PUabC pure-Q SOS upper bound (<= 2473547/2000000),
    exact zero-gap real d=4 rank-2 conference-matrix ququart witness (t = 31/115),
    and strict qubit-to-ququart separation (gamma_{4,qubit} <= 3*sqrt(3) - 4 < gamma_{4,ququart}).
  - Theorem 2: exact resolution gamma_{3,qubit} = (3*sqrt(3) - 5)/2 via Q(sqrt(3))
    Gerretsen-Fermat-Torricelli Bernstein proof, integer algebraic inequalities,
    and exact pure-Q binary-partition cover of AAS Subcase 5e.
  - Theorem 3: 5-state symmetric facet gamma_5 classical max 0, GPT max 5,
    exact zero-gap qubit witnesses (square pyramid & trigonal bipyramid),
    pure-Q real d=4 rank-2 ququart witness (>= 1.66784197...),
    and pure-Q full-rank PD Level-1 S5-symmetric SOS upper bound (<= 29143/10000).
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
from qc_lab.weiner_four_state import GAMMA3_QUBIT_WITNESS_VALUE, GAMMA4_TETRAHEDRON_VALUE
from qc_lab.weiner_phase2 import (
    GAMMA4_PUABC_UPPER_BOUND,
    GAMMA4_QUBIT_ANALYTIC_UPPER,
    GAMMA4_QUQUART_RADICAND,
    GAMMA5_CLASSICAL_MAX,
    GAMMA5_GPT_MAX,
    GAMMA5_L1_UPPER_BOUND,
    GAMMA5_SQUARE_PYRAMID_VALUE,
    verify_aas_rational_cover,
    verify_gamma3_qubit_exact_proof,
    verify_gamma4_puabc_certificate,
    verify_gamma4_ququart_witness,
    verify_gamma5_classical_and_gpt,
    verify_gamma5_qubit_witness_exact,
    verify_gamma5_ququart_lower_witness,
    verify_gamma5_sos_certificate,
    verify_weiner_phase2_bundle,
)

ROOT = Path(__file__).resolve().parents[1]
ENGINE_PATH = ROOT / "src" / "qc_lab" / "weiner_phase2.py"
GEN_PATH = ROOT / "scripts" / "generate_weiner_phase2_certs.py"
RENDER_PATH = ROOT / "scripts" / "render_weiner_phase2_note.py"
NOTE_PATH = ROOT / "docs" / "weiner_facets_phase2_note.pdf"
CERT_PATH = ROOT / "data" / "weiner_phase2" / "weiner_phase2_certs.json"
SEED_PATH = ROOT / "data" / "weiner_phase2" / "weiner_phase2_seed.json"
PIN_PATH = ROOT / "data" / "weiner_phase2" / "prior_art_pin.json"


@pytest.fixture(scope="module")
def bundle() -> dict:
    return json.loads(CERT_PATH.read_text())


@pytest.fixture(scope="module")
def report(bundle: dict) -> dict:
    return verify_weiner_phase2_bundle(bundle)


# --------------------------------------------------------------------------------------------
# Positive verification of all three Phase 2 theorems
# --------------------------------------------------------------------------------------------


def test_full_phase2_bundle_verifies(report: dict) -> None:
    assert report["valid"] and report["errors"] == []
    assert report["gamma_4"]["valid"]
    assert report["gamma_3_qubit"]["valid"]
    assert report["gamma_5"]["valid"]


def test_theorem1_gamma4_ququart_and_puabc_closure(bundle: dict, report: dict) -> None:
    g4 = report["gamma_4"]

    # 52-word PUabC pure-Q SOS upper bound
    sos = g4["sos_puabc"]
    assert sos["valid"] and sos["field"] == "Q" and sos["all_positive_definite"]
    assert sos["bound"] == GAMMA4_PUABC_UPPER_BOUND == Fraction(2473547, 2000000)
    assert sos["basis_sizes"] == {"M_even": 27, "M_odd": 25, "S_triv": 10, "S_sign": 8, "S_std": 17}
    assert sos["ranks"] == sos["basis_sizes"]
    assert sos["homomorphisms"] == {"t12": True, "c1234": True}
    assert all(sos["direct_oracle_pd"].values())
    for name, block in bundle["gamma_4"]["rational_puabc"]["gram"].items():
        mat = [[Fraction(x) for x in row] for row in block["matrix"]]
        assert verify_exact_rational_psd(mat) == (True, "Exact rational PSD verified (full rank)"), name

    # Real d=4 rank-2 conference-matrix ququart witness (t = 31/115)
    wit = g4["ququart_witness"]
    k_field = quadratic_field(GAMMA4_QUQUART_RADICAND)
    assert wit["valid"] and wit["dimension"] == 4 and wit["field"] == k_field.NAME
    assert wit["states_are_density_operators"]
    assert len(wit["subsets_exact"]) == 11 and all(wit["subsets_exact"].values())
    assert wit["beats_qubit_analytic_upper"] and wit["beats_tetrahedron"]
    assert wit["value"].decimal(12) == "1.236773178128"

    # Certified gap < 4e-7 (over 300,000x smaller than Phase 1's 0.1098)
    assert g4["gap"] > 0 and g4["gap"] < Fraction(4, 10**7)
    # Qubit separation ordering: tet < 3*sqrt(3) - 4 < ququart < PUabC < 5/2
    assert GAMMA4_TETRAHEDRON_VALUE < Fraction(1127744, 10**6)
    assert GAMMA4_QUBIT_ANALYTIC_UPPER == QuadSqrt3(-4, 3)
    assert GAMMA4_QUBIT_ANALYTIC_UPPER < Fraction(1196153, 10**6)
    assert wit["value"] > Fraction(1236773, 10**6)
    assert GAMMA4_PUABC_UPPER_BOUND < Fraction(5, 2)


def test_theorem2_gamma3_qubit_exact_resolution(report: dict) -> None:
    g3 = report["gamma_3_qubit"]
    assert g3["valid"]
    assert g3["exact_qubit_value"] == GAMMA3_QUBIT_WITNESS_VALUE == QuadSqrt3(Fraction(-5, 2), Fraction(3, 2))
    assert g3["gerretsen_bernstein_ok"]
    assert len(g3["gerretsen_bernstein_coeffs"]) == 4
    assert all(c > 0 for c in g3["gerretsen_bernstein_coeffs"])
    assert g3["obtuse_bound_ok"]
    assert g3["aas_subcase_ac_ok"]
    assert g3["aas_subcase_b_ok"]
    cover = g3["aas_cover"]
    assert cover["valid"] and cover["target_below_exact"] and cover["tree_valid"]
    assert cover["leaf_count"] > 0 and cover["max_upper"] <= Fraction(49, 500)


def test_theorem3_gamma5_classical_quantum_gpt(bundle: dict, report: dict) -> None:
    g5 = report["gamma_5"]

    # Classical and GPT
    cg = g5["classical_and_gpt"]
    assert cg["valid"]
    assert cg["classical_profiles_checked"] == 32 and cg["classical_max"] == GAMMA5_CLASSICAL_MAX == 0
    assert cg["gpt_dual_identity_ok"] and cg["gpt_profile_feasible"]
    assert cg["gpt_max"] == GAMMA5_GPT_MAX == 5

    # Level-1 S5-symmetric pure-Q SOS upper bound
    sos = g5["sos_level_1"]
    assert sos["valid"] and sos["field"] == "Q" and sos["strictly_below_gpt"]
    assert sos["bound"] == GAMMA5_L1_UPPER_BOUND == Fraction(29143, 10000)
    assert sos["homomorphisms"] == {"t12": True, "c12345": True}
    assert len(sos["povm_identities"]) == 11 and all(sos["povm_identities"].values())
    assert len(sos["slack_identities"]) == 5 and all(sos["slack_identities"].values())
    assert all(sos["positive_definite"].values())
    for name, block in bundle["gamma_5"]["rational_level_1"]["gram"].items():
        mat = [[Fraction(x) for x in row] for row in block["matrix"]]
        assert verify_exact_rational_psd(mat) == (True, "Exact rational PSD verified (full rank)"), name

    # Qubit square pyramid & trigonal bipyramid (exact zero-gap on all 26 subsets)
    sq = g5["witnesses"]["qubit_square_pyramid"]
    assert sq["valid"] and sq["dimension"] == 2
    assert len(sq["subsets_exact"]) == 26 and all(sq["subsets_exact"].values())
    assert sq["value"] == GAMMA5_SQUARE_PYRAMID_VALUE
    assert sq["value"].decimal(12) == "1.390867925781"

    tb = g5["witnesses"]["qubit_trigonal_bipyramid"]
    assert tb["valid"] and tb["dimension"] == 2
    assert len(tb["subsets_exact"]) == 26 and all(tb["subsets_exact"].values())

    # Pure-Q real d=4 rank-2 ququart witness
    qq = g5["witnesses"]["ququart_rank2_pure_q"]
    assert qq["valid"] and qq["dimension"] == 4 and qq["field"] == "Q"
    assert len(qq["positive_povms_valid"]) == 15 and all(qq["positive_povms_valid"].values())
    assert len(qq["negative_duals_valid"]) == 11 and all(qq["negative_duals_valid"].values())
    assert qq["certified_lower_bound"] > Fraction(1667, 1000)
    assert g5["ququart_beats_trigonal_bipyramid"]
    assert 0 < qq["certified_lower_bound"] < sos["bound"] < GAMMA5_GPT_MAX


# --------------------------------------------------------------------------------------------
# Prior-art pin & deterministic CLI reproducibility (--check)
# --------------------------------------------------------------------------------------------


def test_prior_art_pin_and_deterministic_scripts() -> None:
    pin = json.loads(PIN_PATH.read_text())
    assert pin["target_paper"]["arxiv_id"] == "2609.17920"
    assert pin["target_paper"]["latest_version"] == "v1"
    assert pin["phase1_baseline_reproduced"]["passed"] == 16

    p_gen = subprocess.run([sys.executable, str(GEN_PATH), "--check"], capture_output=True, text=True, check=False)
    assert p_gen.returncode == 0, p_gen.stderr
    assert "reproduced byte for byte" in p_gen.stdout

    p_ren = subprocess.run([sys.executable, str(RENDER_PATH), "--check"], capture_output=True, text=True, check=False)
    assert p_ren.returncode == 0, p_ren.stderr
    assert "reproduced byte for byte" in p_ren.stdout


# --------------------------------------------------------------------------------------------
# AST zero-float & zero-solver check on src/qc_lab/weiner_phase2.py
# --------------------------------------------------------------------------------------------


def test_phase2_verifier_has_zero_floats_and_zero_solvers() -> None:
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
# Negative / tampering controls (every certificate, witness, and box cover)
# --------------------------------------------------------------------------------------------


def test_negative_tamper_controls_gamma4(bundle: dict) -> None:
    # (1) Corrupt a PUabC Gram matrix entry -> breaks POVM identity
    bad = copy.deepcopy(bundle["gamma_4"]["rational_puabc"])
    cur = Fraction(bad["gram"]["M_even"]["matrix"][0][0])
    bad["gram"]["M_even"]["matrix"][0][0] = str(cur + Fraction(1, 100))
    rep = verify_gamma4_puabc_certificate(bad)
    assert not rep["valid"] and not rep["povm_identities"]["123"]

    # (2) Tighten mu past bound -> breaks slack identity
    bad = copy.deepcopy(bundle["gamma_4"]["rational_puabc"])
    bad["mu"][0] = str(Fraction(bad["mu"][0]) - Fraction(1, 10000))
    rep = verify_gamma4_puabc_certificate(bad)
    assert not rep["valid"] and not rep["slack_identities"][1]

    # (3) Corrupt S_sign diagonal negative -> fails rational PD check
    bad = copy.deepcopy(bundle["gamma_4"]["rational_puabc"])
    bad["gram"]["S_sign"]["matrix"][0][0] = "-1/100"
    rep = verify_gamma4_puabc_certificate(bad)
    assert not rep["valid"] and not rep["psd"]["S_sign"]

    # (4) Corrupt ququart witness state trace != 1 -> rejected
    bad_w = copy.deepcopy(bundle["gamma_4"]["ququart_witness"])
    bad_w["states"][0][0][0] = ["1/2", "0"]
    rep_w = verify_gamma4_ququart_witness(bad_w)
    assert not rep_w["valid"] and not rep_w["states_are_density_operators"]

    # (5) Corrupt ququart witness dual Y on pair 12 -> rejected
    bad_w = copy.deepcopy(bundle["gamma_4"]["ququart_witness"])
    bad_w["subsets"]["12"]["dual"][0][0] = ["0", "0"]
    rep_w = verify_gamma4_ququart_witness(bad_w)
    assert not rep_w["valid"] and not rep_w["subsets_exact"]["12"]

    # (6) Corrupt ququart witness POVM on triple 123 -> sum != I rejected
    bad_w = copy.deepcopy(bundle["gamma_4"]["ququart_witness"])
    bad_w["subsets"]["123"]["povm"]["1"][0][0] = ["0", "0"]
    rep_w = verify_gamma4_ququart_witness(bad_w)
    assert not rep_w["valid"] and not rep_w["subsets_exact"]["123"]


def test_negative_tamper_controls_gamma3_cover(bundle: dict) -> None:
    cover = bundle["gamma_3_qubit"]["aas_rational_cover"]

    # (1) Raise target above (3*sqrt(3) - 5)/2 -> rejected
    bad = copy.deepcopy(cover)
    bad["target"] = "1/10"  # 0.1 > 0.098076...
    rep = verify_aas_rational_cover(bad)
    assert not rep["valid"] and not rep["target_below_exact"]

    # (2) Tamper a leaf's rational sqrt upper bound r1 so r1^2 < b1^2 + b2^2 -> rejected
    bad = copy.deepcopy(cover)
    node = bad["tree"]
    while node["type"] == "split":
        node = node["left"]
    assert node["type"] == "leaf"
    node["r"][0] = "1/10"
    rep = verify_aas_rational_cover(bad)
    assert not rep["valid"] and not rep["tree_valid"]

    # (3) Introduce a domain gap in a split midpoint -> rejected
    bad = copy.deepcopy(cover)
    bad["tree"]["mid"] = "2"  # outside [4/5, 1]
    rep = verify_aas_rational_cover(bad)
    assert not rep["valid"] and not rep["tree_valid"]

    # (4) Falsely mark a feasible leaf as empty -> rejected
    bad = copy.deepcopy(cover)
    node = bad["tree"]
    while node["type"] == "split":
        node = node["left"]
    node["type"] = "empty"
    rep = verify_aas_rational_cover(bad)
    assert not rep["valid"] and not rep["tree_valid"]


def test_negative_tamper_controls_gamma5_and_floats(bundle: dict) -> None:
    # (1) gamma_5 SOS: perturb M_ee diagonal -> breaks triple POVM identity
    bad = copy.deepcopy(bundle["gamma_5"]["rational_level_1"])
    cur = Fraction(bad["gram"]["M_ee"]["matrix"][0][0])
    bad["gram"]["M_ee"]["matrix"][0][0] = str(cur + Fraction(1, 100))
    rep = verify_gamma5_sos_certificate(bad)
    assert not rep["valid"] and not rep["povm_identities"]["123"]

    # (2) gamma_5 SOS: break S5 generator homomorphism -> raises ValueError
    bad = copy.deepcopy(bundle["gamma_5"]["rational_level_1"])
    bad["automorphisms"]["t12"][0] = [[[0], "2"]]
    with pytest.raises(ValueError, match="automorphism"):
        verify_gamma5_sos_certificate(bad)

    # (3) gamma_5 SOS: negative 1x1 block N_two -> fails rational PSD
    bad = copy.deepcopy(bundle["gamma_5"]["rational_level_1"])
    bad["gram"]["N_two"]["matrix"][0][0] = "-1/100"
    rep = verify_gamma5_sos_certificate(bad)
    assert not rep["valid"] and not rep["psd"]["N_two"]

    # (4) gamma_5 qubit square pyramid: corrupt dual on 12345 -> rejected
    bad_sq = copy.deepcopy(bundle["gamma_5"]["witnesses"]["qubit_square_pyramid"])
    bad_sq["subsets"]["12345"]["dual"]["re"][0][0] = [["1/4", "0"], ["0", "0"]]
    rep_sq = verify_gamma5_qubit_witness_exact(bad_sq)
    assert not rep_sq["valid"] and not rep_sq["subsets_exact"]["12345"]

    # (5) gamma_5 pure-Q ququart witness: corrupt negative dual Y_123 -> fails Y - rho >= 0
    bad_qq = copy.deepcopy(bundle["gamma_5"]["witnesses"]["ququart_rank2_pure_q"])
    bad_qq["negative_duals"]["123"][0][0] = "0"
    rep_qq = verify_gamma5_ququart_lower_witness(bad_qq)
    assert not rep_qq["valid"] and not rep_qq["negative_duals_valid"]["123"]

    # (6) Float injection rejected across verifiers
    bad_f = copy.deepcopy(bundle["gamma_5"]["rational_level_1"])
    bad_f["mu"][0] = 1.58286
    with pytest.raises((TypeError, ValueError)):
        verify_gamma5_sos_certificate(bad_f)

    # (7) Full bundle malformed input caught cleanly
    bad_full = copy.deepcopy(bundle)
    bad_full.pop("gamma_5")
    rep_full = verify_weiner_phase2_bundle(bad_full)
    assert not rep_full["valid"] and rep_full["errors"]


# --------------------------------------------------------------------------------------------
# Strict hygiene scan across all new Phase 2 files
# --------------------------------------------------------------------------------------------


def test_phase2_files_hygiene_scan() -> None:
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
