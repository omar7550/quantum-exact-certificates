"""Regression and negative-control tests for Weiner's four-state classical profile facets.

Covers exact sum-of-squares certificates, pure-Q positive-definite certificates, and exact
primal/dual state-discrimination witnesses for gamma_2, gamma_3, and gamma_4
(arXiv:2609.17920v1, Sections 3 and 7).

All proof tests use exact arithmetic only (`Fraction`, `QuadSqrt2`, `QuadSqrt3`, `QuadSqrt2Sqrt3`,
`qc_lab.oracles.verify_exact_rational_psd`, and `qc_lab.npa_certificates.exact_ldl`).
"""

from __future__ import annotations

import ast
import copy
import importlib.util
import json
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from qc_lab.npa_certificates import (
    SQRT2,
    SQRT3,
    TRINE_BOUND,
    QuadSqrt2,
    QuadSqrt2Sqrt3,
    QuadSqrt3,
    exact_ldl,
    poly_add,
    poly_adjoint,
    quadratic_field,
    verify_exact_field_psd,
)
from qc_lab.oracles import verify_exact_rational_psd
from qc_lab.weiner_four_state import (
    GAMMA2_QUANTUM_VALUE,
    GAMMA2_QUBIT_VALUE,
    GAMMA2_WORDS,
    GAMMA3_QUANTUM_VALUE,
    GAMMA3_QUBIT_WITNESS_VALUE,
    GAMMA4_TETRAHEDRON_VALUE,
    STATES,
    ProjectorAlgebra,
    facet_scheme,
    gamma2_closed_form,
    gamma2_rational_family,
    gram_form,
    interior_certificate,
    squares_gram,
    term_key,
    unit_gram,
    verify_discrimination_witness,
    verify_facet_certificate,
    verify_weiner_four_state_certificate,
)

ROOT = Path(__file__).resolve().parents[1]
CERT_PATH = ROOT / "data" / "npa" / "weiner_4state_facets_exact.json"
SEED_PATH = ROOT / "data" / "npa" / "weiner_4state_seed.json"
GEN_PATH = ROOT / "scripts" / "generate_weiner_4state_certs.py"
ENGINE_PATH = ROOT / "src" / "qc_lab" / "weiner_four_state.py"
NPA_PATH = ROOT / "src" / "qc_lab" / "npa_certificates.py"


@pytest.fixture(scope="module")
def cert() -> dict:
    return json.loads(CERT_PATH.read_text())


@pytest.fixture(scope="module")
def report(cert: dict) -> dict:
    return verify_weiner_four_state_certificate(cert)


# --------------------------------------------------------------------------------------------
# Quadratic fields Q(sqrt(2)), Q(sqrt(3)), Q(sqrt(2), sqrt(3)) and exact LDL^T
# --------------------------------------------------------------------------------------------


def test_quadratic_fields_exact_arithmetic_and_sign() -> None:
    q2, q3, q23 = QuadSqrt2, QuadSqrt3, QuadSqrt2Sqrt3
    assert SQRT2 * SQRT2 == 2 and SQRT3 * SQRT3 == 3
    assert (q2(1, 1) * q2(1, -1)) == -1 and q2(1, 1).inverse() == q2(-1, 1)
    assert GAMMA2_QUANTUM_VALUE == q2(2, -1) * q2(2, -1) == q2(6, -4)
    assert GAMMA2_QUANTUM_VALUE.decimal(15) == "0.343145750507619"

    # Tiny positive element (sqrt(2) - 1)^80 < 1e-30: exact sign cannot be fooled by float cancellation.
    tiny = q2(1)
    for _ in range(80):
        tiny = tiny * q2(-1, 1)
    assert tiny.sign() == 1 and (-tiny).sign() == -1
    assert tiny > 0 and tiny < Fraction(1, 10**30)
    assert tiny.norm() == 1

    # Tower Q(sqrt(2), sqrt(3))
    r2 = q23(SQRT2, q2(0))
    r3 = q23(q2(0), q2(1))
    r6 = r2 * r3
    assert r2 * r2 == 2 and r3 * r3 == 3 and r6 * r6 == 6
    assert GAMMA4_TETRAHEDRON_VALUE == 2 * r6 - Fraction(8, 3) * r2
    assert GAMMA4_TETRAHEDRON_VALUE.decimal(12) == "1.127743319238"
    assert GAMMA4_TETRAHEDRON_VALUE > Fraction(1127743, 10**6)
    assert GAMMA4_TETRAHEDRON_VALUE < Fraction(1127744, 10**6)

    # Exact sign in tower on (sqrt(3) - sqrt(2))^20
    t_tower = q23(1)
    step = r3 - r2
    for _ in range(20):
        t_tower = t_tower * step
    assert t_tower.sign() == 1 and (-t_tower).sign() == -1
    assert t_tower > 0 and t_tower < Fraction(1, 10**9)

    # JSON decoding for tower including base-field pair and mixed pair
    assert q23.from_json(["1/2", "-1/3"]) == q23(q2(Fraction(1, 2), Fraction(-1, 3)), q2(0))
    assert q23.from_json(["1", ["0", "1"]]) == q23(q2(1), q2(0, 1))
    assert q23.from_json(GAMMA4_TETRAHEDRON_VALUE.to_json()) == GAMMA4_TETRAHEDRON_VALUE

    # Dynamic quadratic_field cache and invalid radicand checks
    assert quadratic_field(2) is QuadSqrt2
    assert quadratic_field(3) is QuadSqrt3
    assert quadratic_field(3, QuadSqrt2) is QuadSqrt2Sqrt3
    q5 = quadratic_field(5)
    assert q5(0, 1) * q5(0, 1) == 5
    with pytest.raises(ValueError):
        quadratic_field(4)
    with pytest.raises(ValueError):
        quadratic_field(8, QuadSqrt2)  # sqrt(8) = 2*sqrt(2) already in Q(sqrt(2))

    # Float rejection
    for bad in (0.5, 1.0):
        with pytest.raises(TypeError):
            q2(bad)
        with pytest.raises(TypeError):
            q23(bad)
        with pytest.raises(TypeError):
            q2(1) + bad
        with pytest.raises(TypeError):
            q23(1) * bad


def test_exact_ldl_over_sqrt2_and_tower() -> None:
    assert verify_exact_field_psd([[1, SQRT2], [SQRT2, 2]], QuadSqrt2) == (
        True,
        "Exact Q(sqrt(2)) PSD verified (semidefinite rank-deficient)",
    )
    assert exact_ldl([[1, SQRT2], [SQRT2, 2]], QuadSqrt2)["rank"] == 1
    assert verify_exact_field_psd([[1, SQRT2], [SQRT2, QuadSqrt2(2) + QuadSqrt2(-1, 1)]], QuadSqrt2)[0]
    assert not verify_exact_field_psd([[1, SQRT2], [SQRT2, QuadSqrt2(2) - QuadSqrt2(-1, 1)]], QuadSqrt2)[0]

    r2 = QuadSqrt2Sqrt3(SQRT2, QuadSqrt2(0))
    r3 = QuadSqrt2Sqrt3(QuadSqrt2(0), QuadSqrt2(1))
    r6 = r2 * r3
    assert verify_exact_field_psd([[2, r6], [r6, 3]], QuadSqrt2Sqrt3)[0]
    assert exact_ldl([[2, r6], [r6, 3]], QuadSqrt2Sqrt3)["rank"] == 1
    assert not verify_exact_field_psd([[2, r6], [r6, QuadSqrt2Sqrt3(3) - Fraction(1, 10**12)]], QuadSqrt2Sqrt3)[0]


# --------------------------------------------------------------------------------------------
# Free product ProjectorAlgebra: orthogonality and strict noncommutativity
# --------------------------------------------------------------------------------------------


def test_projector_algebra_orthogonality_and_noncommutativity() -> None:
    alg = facet_scheme("gamma_2").algebra
    p1, p2, p3, q = (alg.letter(name) for name in ("P1", "P2", "P3", "Q"))
    p4 = alg.last_outcome("P1")

    # Within measurement {P1, P2, P3, P4}: idempotent and mutually orthogonal
    assert alg.is_projective_measurement([p1, p2, p3, p4])
    assert alg.mul((0,), (0,)) == (0,)
    assert alg.mul((0,), (1,)) is None
    assert alg.poly_mul(p1, p2) == {}
    assert alg.poly_mul(p1, p4) == {}

    # Across measurements: strictly noncommutative, word != adjoint
    qp1 = alg.poly_mul(q, p1)
    p1q = alg.poly_mul(p1, q)
    assert qp1 == {(3, 0): 1} and p1q == {(0, 3): 1}
    assert qp1 != p1q
    assert poly_adjoint(qp1) == p1q

    # gram_form preserves word order and never merges w with w^*
    assert gram_form(alg, [[0, 1], [0, 0]], [q, p1]) == {(3, 0): 1}
    assert gram_form(alg, [[0, 0], [1, 0]], [q, p1]) == {(0, 3): 1}
    assert gram_form(alg, [[0, 1], [1, 0]], [q, p1]) == {(3, 0): 1, (0, 3): 1}
    # Hermitian square (Q*P1)^* (Q*P1) = P1*Q*P1 != Q*P1*Q
    assert alg.square(qp1) == {(0, 3, 0): 1}
    assert alg.square(p1q) == {(3, 0, 3): 1}
    assert alg.square(qp1) != alg.square(p1q)

    # is_homomorphism checks idempotence, self-adjointness, and intra-measurement orthogonality
    assert alg.is_homomorphism([p2, p1, p3, q])
    assert not alg.is_homomorphism([p1, p1, p3, q])  # P1 * P1 != 0 violates P1 P2 = 0
    assert not alg.is_homomorphism([qp1, p2, p3, q])  # Q*P1 is not self-adjoint
    assert not alg.is_homomorphism([poly_add(p1, p1), p2, p3, q])  # 2*P1 is not idempotent

    # unit_gram is strictly PD over Q and expands to 1
    ug = unit_gram(alg, GAMMA2_WORDS)
    assert verify_exact_rational_psd(ug) == (True, "Exact rational PSD verified (full rank)")
    assert alg.gram_polynomial(ug, GAMMA2_WORDS) == {(): 1}


# --------------------------------------------------------------------------------------------
# Complete verification of all certificates and witnesses in data/npa/weiner_4state_facets_exact.json
# --------------------------------------------------------------------------------------------


def test_full_certificate_file_verifies(report: dict) -> None:
    assert report["valid"] and report["errors"] == []
    assert report["gamma_2"]["valid"] and report["gamma_2"]["quantum_value"] == GAMMA2_QUANTUM_VALUE
    assert report["gamma_3"]["valid"] and report["gamma_3"]["quantum_value"] == GAMMA3_QUANTUM_VALUE
    assert report["gamma_4"]["valid"] and report["gamma_4"]["bracket_is_consistent"]


def test_gamma2_exact_and_rational_certificates(cert: dict, report: dict) -> None:
    g2 = report["gamma_2"]

    # Exact Q(sqrt(2)) certificate
    ex = g2["exact"]
    assert ex["valid"] and ex["field"] == "Q(sqrt(2))"
    assert ex["bound"] == GAMMA2_QUANTUM_VALUE == QuadSqrt2(6, -4)
    assert ex["bound_is_exact_value"]
    assert ex["basis_sizes"] == {"v": 7}
    assert ex["ranks"] == {
        "M134:1": 1, "M134:3": 2, "M134:4": 2,
        "M234:2": 1, "M234:3": 2, "M234:4": 2,
        "S:1": 1, "S:2": 1, "S:3": 1, "S:4": 1,
    }
    assert ex["squares_valid"] and ex["square_counts"] == ex["ranks"]
    assert all(ex["psd"].values()) and all(ex["povm_identities"].values()) and all(ex["slack_identities"].values())

    # Independent check of closed-form 1-parameter family for several rational c <= sqrt(2) - 1
    scheme = facet_scheme("gamma_2")
    for c in (Fraction(1, 3), Fraction(2, 5), Fraction(408, 985), QuadSqrt2(-1, 1)):
        fam = gamma2_rational_family(c)
        assert all(w >= 0 for sqs in fam["squares"].values() for w, _ in sqs)
        polys = {k: scheme.algebra.sos_polynomial(sqs) for k, sqs in fam["squares"].items()}
        assert poly_add(poly_add(polys["M134:1"], polys["M134:3"]), polys["M134:4"]) == {(): 1}
        assert poly_add(poly_add(polys["M234:2"], polys["M234:3"]), polys["M234:4"]) == {(): 1}
        for i, mu_i in zip(STATES, fam["mu"], strict=True):
            rhs = poly_add({(): mu_i} if mu_i != 0 else {}, scheme.objective[i], -1)
            for h in scheme.negative:
                if i in h:
                    rhs = poly_add(rhs, polys[term_key(h, i)])
            assert polys[term_key("S", i)] == rhs
        assert sum(fam["mu"]) == (1 - c) * (1 - c)

    # Closed form at c = sqrt(2) - 1 reproduces the exact JSON Gram matrices entry by entry
    form = gamma2_closed_form()
    for key in scheme.term_keys():
        expected_gram = squares_gram(form["squares"][key], GAMMA2_WORDS)
        json_gram = [[QuadSqrt2.from_json(x) for x in row] for row in cert["gamma_2"]["exact"]["gram"][key]["matrix"]]
        assert json_gram == expected_gram

    # Pure-Q certificate: directly verify every Gram block with verify_exact_rational_psd
    rat = g2["rational"]
    assert rat["valid"] and rat["field"] == "Q" and rat["all_positive_definite"]
    assert isinstance(rat["bound"], Fraction)
    assert rat["excess_within_limit"] and 0 < rat["excess"] < Fraction(1, 10**12)
    assert all(r == 7 for r in rat["ranks"].values())
    for name, block in cert["gamma_2"]["rational"]["gram"].items():
        mat = [[Fraction(x) for x in row] for row in block["matrix"]]
        assert verify_exact_rational_psd(mat) == (True, "Exact rational PSD verified (full rank)"), name


def test_gamma3_exact_and_rational_certificates(cert: dict, report: dict) -> None:
    g3 = report["gamma_3"]

    # Exact Q(sqrt(3)) certificate
    ex = g3["exact"]
    assert ex["valid"] and ex["field"] == "Q(sqrt(3))"
    assert ex["bound"] == GAMMA3_QUANTUM_VALUE == TRINE_BOUND == QuadSqrt3(-2, Fraction(3, 2))
    assert ex["bound_is_exact_value"]
    assert ex["basis_sizes"] == {"v": 13}
    assert ex["ranks"] == {"N1": 10, "N4": 9, "R1": 12, "R1p": 11, "S1": 11, "S4": 12}
    assert ex["homomorphisms"] == {"rot": True}
    assert all(ex["psd"].values()) and all(ex["povm_identities"].values()) and all(ex["slack_identities"].values())
    assert ex["mu"] == {1: QuadSqrt3(Fraction(-2, 3), Fraction(1, 2)), 2: QuadSqrt3(Fraction(-2, 3), Fraction(1, 2)),
                        3: QuadSqrt3(Fraction(-2, 3), Fraction(1, 2)), 4: QuadSqrt3(-1)}

    # Pure-Q certificate: directly verify every Gram block with verify_exact_rational_psd
    rat = g3["rational"]
    assert rat["valid"] and rat["field"] == "Q" and rat["all_positive_definite"]
    assert isinstance(rat["bound"], Fraction)
    assert rat["excess_within_limit"] and 0 < rat["excess"] < Fraction(1, 10**11)
    assert all(r == 13 for r in rat["ranks"].values())
    for name, block in cert["gamma_3"]["rational"]["gram"].items():
        mat = [[Fraction(x) for x in row] for row in block["matrix"]]
        assert verify_exact_rational_psd(mat) == (True, "Exact rational PSD verified (full rank)"), name


def test_gamma4_level1_and_level2_rational_certificates(cert: dict, report: dict) -> None:
    g4 = report["gamma_4"]

    l1 = g4["rational_level_1"]
    assert l1["valid"] and l1["field"] == "Q" and l1["all_positive_definite"]
    assert l1["bound"] == Fraction(361, 250)
    assert l1["basis_sizes"] == {"M_even": 6, "M_odd": 4, "S_triv": 3, "S_sign": 1, "S_std": 3}
    assert l1["ranks"] == l1["basis_sizes"]
    assert l1["homomorphisms"] == {"t12": True, "c1234": True}

    l2 = g4["rational_level_2"]
    assert l2["valid"] and l2["field"] == "Q" and l2["all_positive_definite"]
    assert l2["bound"] == Fraction(99, 80)
    assert l2["basis_sizes"] == {"M_even": 23, "M_odd": 23, "S_triv": 8, "S_sign": 8, "S_std": 15}
    assert l2["ranks"] == l2["basis_sizes"]
    assert l2["homomorphisms"] == {"t12": True, "c1234": True}

    # Direct oracle check via qc_lab.oracles.verify_exact_rational_psd on all 10 rational blocks (L1 + L2)
    for level in ("rational_level_1", "rational_level_2"):
        for name, block in cert["gamma_4"][level]["gram"].items():
            mat = [[Fraction(x) for x in row] for row in block["matrix"]]
            assert verify_exact_rational_psd(mat) == (True, "Exact rational PSD verified (full rank)"), f"{level}:{name}"

    # Bracket ordering: tetrahedron < L2 < L1 < GPT(5/2)
    lower, upper = g4["bracket"]
    assert lower == GAMMA4_TETRAHEDRON_VALUE
    assert upper == Fraction(99, 80)
    assert lower < upper < l1["bound"] < Fraction(5, 2)


# --------------------------------------------------------------------------------------------
# Exact primal & dual state-discrimination witnesses
# --------------------------------------------------------------------------------------------


def test_all_exact_witnesses(report: dict) -> None:
    # gamma_2: mixed qutrit attains 6 - 4*sqrt(2); qubit attains 1/4
    g2_qutrit = report["gamma_2"]["witnesses"]["qutrit"]
    assert g2_qutrit["valid"] and g2_qutrit["dimension"] == 3 and not g2_qutrit["complex"]
    assert g2_qutrit["value"] == GAMMA2_QUANTUM_VALUE
    assert g2_qutrit["profile"] == {
        "1234": QuadSqrt2(1, 1),
        "134": QuadSqrt2(-1, 2),
        "234": QuadSqrt2(-1, 2),
        "34": QuadSqrt2(3, -1),
    }

    g2_qubit = report["gamma_2"]["witnesses"]["qubit"]
    assert g2_qubit["valid"] and g2_qubit["dimension"] == 2 and not g2_qubit["complex"]
    assert g2_qubit["value"] == GAMMA2_QUBIT_VALUE == Fraction(1, 4)
    assert g2_qubit["profile"] == {"1234": Fraction(2), "134": Fraction(13, 8), "234": Fraction(13, 8), "34": Fraction(3, 2)}

    # gamma_3: trine + |2> attains 3*sqrt(3)/2 - 2; qubit trine + I/2 attains (3*sqrt(3) - 5)/2
    g3_qutrit = report["gamma_3"]["witnesses"]["qutrit"]
    assert g3_qutrit["valid"] and g3_qutrit["dimension"] == 3 and not g3_qutrit["complex"]
    assert g3_qutrit["value"] == GAMMA3_QUANTUM_VALUE
    assert g3_qutrit["profile"] == {
        "1234": QuadSqrt3(3),
        "124": QuadSqrt3(2, Fraction(1, 2)),
        "134": QuadSqrt3(2, Fraction(1, 2)),
        "234": QuadSqrt3(2, Fraction(1, 2)),
        "14": QuadSqrt3(2),
        "24": QuadSqrt3(2),
        "34": QuadSqrt3(2),
    }

    g3_qubit = report["gamma_3"]["witnesses"]["qubit"]
    assert g3_qubit["valid"] and g3_qubit["dimension"] == 2 and not g3_qubit["complex"]
    assert g3_qubit["value"] == GAMMA3_QUBIT_WITNESS_VALUE == QuadSqrt3(Fraction(-5, 2), Fraction(3, 2))
    assert g3_qubit["profile"] == {
        "1234": QuadSqrt3(2),
        "124": QuadSqrt3(1, Fraction(1, 2)),
        "134": QuadSqrt3(1, Fraction(1, 2)),
        "234": QuadSqrt3(1, Fraction(1, 2)),
        "14": QuadSqrt3(Fraction(3, 2)),
        "24": QuadSqrt3(Fraction(3, 2)),
        "34": QuadSqrt3(Fraction(3, 2)),
    }

    # gamma_4: regular qubit tetrahedron attains 2*sqrt(6) - 8*sqrt(2)/3
    g4_tet = report["gamma_4"]["witnesses"]["tetrahedron"]
    assert g4_tet["valid"] and g4_tet["dimension"] == 2 and g4_tet["complex"]
    assert g4_tet["value"] == GAMMA4_TETRAHEDRON_VALUE
    assert g4_tet["profile"]["1234"] == 2
    for triple in ("123", "124", "134", "234"):
        assert g4_tet["profile"][triple] == QuadSqrt2Sqrt3(QuadSqrt2(1, Fraction(2, 3)), QuadSqrt2(0))
    for pair in ("12", "13", "14", "23", "24", "34"):
        assert g4_tet["profile"][pair] == QuadSqrt2Sqrt3(QuadSqrt2(1), QuadSqrt2(0, Fraction(1, 3)))


def test_gamma2_qutrit_complementary_slackness(cert: dict) -> None:
    """Evaluate the exact gamma_2 SOS certificate on the qutrit optimal projectors: every slack kills its state."""
    scheme = facet_scheme("gamma_2")
    alg = scheme.algebra
    w = cert["gamma_2"]["witnesses"]["qutrit"]
    q = QuadSqrt2
    states = {i: [[q.from_json(x) for x in row] for row in w["states"][i - 1]] for i in STATES}
    # Optimal projective measurements for {1,2,3,4} and {3,4}:
    p1 = [[q.from_json(x) for x in row] for row in w["subsets"]["1234"]["povm"]["1"]]
    p2 = [[q.from_json(x) for x in row] for row in w["subsets"]["1234"]["povm"]["2"]]
    p3 = [[q.from_json(x) for x in row] for row in w["subsets"]["1234"]["povm"]["3"]]
    q_proj = [[q.from_json(x) for x in row] for row in w["subsets"]["34"]["povm"]["3"]]
    mats = [p1, p2, p3, q_proj]
    assert alg.is_representation(mats)

    form = gamma2_closed_form()
    zero3 = [[q(0)] * 3 for _ in range(3)]
    for i in STATES:
        sigma_poly = alg.sos_polynomial(form["squares"][term_key("S", i)])
        sigma_op = alg.evaluate(sigma_poly, mats)
        # sigma_i * rho_i == 0 (complementary slackness)
        prod = [
            [sum((sigma_op[r][k] * states[i][k][c] for k in range(3)), q(0)) for c in range(3)]
            for r in range(3)
        ]
        assert prod == zero3
    # The certificate's POVMs for {1,3,4} and {2,3,4} are PSD, sum to I, and achieve D(134) = D(234) = 2*sqrt(2) - 1!
    eye3 = [[q(1 if r == c else 0) for c in range(3)] for r in range(3)]
    for h in ((1, 3, 4), (2, 3, 4)):
        total = [[q(0)] * 3 for _ in range(3)]
        score = q(0)
        for i in h:
            tau_poly = alg.sos_polynomial(form["squares"][term_key(h, i)])
            tau_op = alg.evaluate(tau_poly, mats)
            assert verify_exact_field_psd(tau_op, q)[0]
            total = [[total[r][c] + tau_op[r][c] for c in range(3)] for r in range(3)]
            for r in range(3):
                for k in range(3):
                    score = score + states[i][r][k] * tau_op[k][r]
        assert total == eye3
        assert score == QuadSqrt2(-1, 2)


# --------------------------------------------------------------------------------------------
# AST hygiene: zero floats and zero solver imports in exact verifier modules
# --------------------------------------------------------------------------------------------


@pytest.mark.parametrize("path", [ENGINE_PATH, NPA_PATH])
def test_exact_modules_have_no_floats_or_solvers(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbidden_modules = {"numpy", "scipy", "cvxpy", "clarabel", "scs", "math", "cmath", "mpmath", "sympy"}
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise AssertionError(f"float literal {node.value!r} found in {path.name}:{node.lineno}")
        if isinstance(node, ast.Name) and node.id == "float":
            raise AssertionError(f"reference to float found in {path.name}:{node.lineno}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                assert top not in forbidden_modules, f"forbidden import {alias.name!r} in {path.name}"
        if isinstance(node, ast.ImportFrom) and node.module:
            top = node.module.split(".")[0]
            assert top not in forbidden_modules, f"forbidden import from {node.module!r} in {path.name}"


# --------------------------------------------------------------------------------------------
# Generator byte-for-byte reproducibility (--check)
# --------------------------------------------------------------------------------------------


def test_generator_reproduces_committed_file_byte_for_byte(cert: dict) -> None:
    spec = importlib.util.spec_from_file_location("generate_weiner_4state_certs", GEN_PATH)
    assert spec is not None and spec.loader is not None
    gen = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gen)

    built = gen.build(json.loads(SEED_PATH.read_text()))
    assert built == cert
    assert gen.dumps(built) + "\n" == CERT_PATH.read_text()

    proc = subprocess.run([sys.executable, str(GEN_PATH), "--check"], capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stderr
    assert "reproduced byte for byte" in proc.stdout


# --------------------------------------------------------------------------------------------
# Negative / tampering controls
# --------------------------------------------------------------------------------------------


def _q_null_direction(scale: object, letter_idx: int) -> list[tuple[int, int, object]]:
    """Symmetric N on basis [1, letter, ...] with v^* N v = 0 because letter^2 = letter."""
    half = scale * Fraction(1, 2)
    return [(letter_idx, letter_idx, scale), (0, letter_idx, -half), (letter_idx, 0, -half)]


def test_tampered_gamma2_is_rejected(cert: dict) -> None:
    scheme = facet_scheme("gamma_2")

    # (1) Perturb a Gram entry symmetrically -> breaks POVM identity
    bad = copy.deepcopy(cert["gamma_2"]["exact"])
    val = QuadSqrt2.from_json(bad["gram"]["M134:3"]["matrix"][0][4])
    bad["gram"]["M134:3"]["matrix"][0][4] = (val + 1).to_json()
    bad["gram"]["M134:3"]["matrix"][4][0] = (val + 1).to_json()
    rep = verify_facet_certificate(scheme, bad)
    assert not rep["valid"] and not rep["povm_identities"]["134"]

    # (2) Identity-preserving null-direction perturbation -> preserves identities, breaks exact PSD over Q(sqrt(2))
    bad = copy.deepcopy(cert["gamma_2"]["exact"])
    for i, j, delta in _q_null_direction(QuadSqrt2(-1), 1):  # basis[0]=1, basis[1]=P1
        cur = QuadSqrt2.from_json(bad["gram"]["S:1"]["matrix"][i][j])
        bad["gram"]["S:1"]["matrix"][i][j] = (cur + delta).to_json()
    rep = verify_facet_certificate(scheme, bad)
    assert all(rep["povm_identities"].values()) and all(rep["slack_identities"].values())
    assert not rep["psd"]["S:1"] and not rep["valid"]

    # (3) Tighten mu past bound -> breaks slack identity
    bad = copy.deepcopy(cert["gamma_2"]["exact"])
    mu0 = QuadSqrt2.from_json(bad["mu"][0])
    bad["mu"][0] = (mu0 - Fraction(1, 10**20)).to_json()
    rep = verify_facet_certificate(scheme, bad)
    assert not rep["slack_identities"][1] and rep["bound"] < GAMMA2_QUANTUM_VALUE and not rep["valid"]

    # (4) Asymmetric Gram matrix rejected
    bad = copy.deepcopy(cert["gamma_2"]["exact"])
    cur = QuadSqrt2.from_json(bad["gram"]["M134:1"]["matrix"][0][1])
    bad["gram"]["M134:1"]["matrix"][0][1] = (cur + 1).to_json()
    rep = verify_facet_certificate(scheme, bad)
    assert not rep["psd"]["M134:1"] and "not symmetric" in rep["psd_messages"]["M134:1"] and not rep["valid"]

    # (5) Negative square weight rejected
    bad = copy.deepcopy(cert["gamma_2"]["exact"])
    w0 = QuadSqrt2.from_json(bad["squares"]["S:3"][0]["weight"])
    bad["squares"]["S:3"][0]["weight"] = (-w0).to_json()
    rep = verify_facet_certificate(scheme, bad)
    assert not rep["squares_valid"] and not rep["valid"]

    # (6) Noncommutative word order w vs w^*: replacing basis word Q*P1=(3,0) by P1*Q=(0,3) breaks POVM identities!
    bad = copy.deepcopy(cert["gamma_2"]["exact"])
    assert bad["bases"]["v"][5] == [3, 0]
    bad["bases"]["v"][5] = [0, 3]
    rep = verify_facet_certificate(scheme, bad)
    assert not rep["povm_identities"]["134"] and not rep["povm_identities"]["234"] and not rep["valid"]

    # (7) Pure-Q certificate: identity-preserving negative shift fails verify_exact_rational_psd
    bad = copy.deepcopy(cert["gamma_2"]["rational"])
    for i, j, delta in _q_null_direction(Fraction(-10), 1):
        cur = Fraction(bad["gram"]["S:2"]["matrix"][i][j])
        bad["gram"]["S:2"]["matrix"][i][j] = str(cur + delta)
    rep = verify_facet_certificate(scheme, bad)
    assert all(rep["povm_identities"].values()) and all(rep["slack_identities"].values())
    assert not rep["psd"]["S:2"] and not rep["valid"]

    # (8) Full-file check: raising pure-Q bound past 1e-10 excess limit is rejected even if PSD & identities hold
    bad_full = copy.deepcopy(cert)
    bump = Fraction(1, 10**9)
    bad_full["gamma_2"]["rational"]["mu"][0] = str(Fraction(bad_full["gamma_2"]["rational"]["mu"][0]) + bump)
    bad_full["gamma_2"]["rational"]["gram"]["S:1"]["matrix"][0][0] = str(
        Fraction(bad_full["gamma_2"]["rational"]["gram"]["S:1"]["matrix"][0][0]) + bump
    )
    rep_full = verify_weiner_four_state_certificate(bad_full)
    assert not rep_full["valid"] and rep_full["gamma_3"]["valid"] and rep_full["gamma_4"]["valid"]
    rep_g2 = rep_full["gamma_2"]["rational"]
    assert all(rep_g2["psd"].values()) and all(rep_g2["slack_identities"].values())
    assert not rep_g2["excess_within_limit"] and not rep_g2["valid"]


def test_tampered_gamma3_and_gamma4_are_rejected(cert: dict) -> None:
    s3 = facet_scheme("gamma_3")
    s4 = facet_scheme("gamma_4")

    # gamma_3: break rotation homomorphism
    bad = copy.deepcopy(cert["gamma_3"]["exact"])
    bad["automorphisms"]["rot"][0] = [[[0], ["2", "0"]]]
    with pytest.raises(ValueError, match="automorphism"):
        verify_facet_certificate(s3, bad)

    # gamma_3: tighten mu_4
    bad = copy.deepcopy(cert["gamma_3"]["exact"])
    bad["mu"][3] = ["-1000000000001/1000000000000", "0"]
    rep = verify_facet_certificate(s3, bad)
    assert not rep["slack_identities"][4] and rep["bound"] < GAMMA3_QUANTUM_VALUE and not rep["valid"]

    # gamma_3: noncommutative basis word reversal breaks identity (basis[7] = (0, 2) = A1*B1 -> (2, 0) = B1*A1)
    bad = copy.deepcopy(cert["gamma_3"]["exact"])
    assert bad["bases"]["v"][7] == [0, 2]
    assert [2, 0] in bad["bases"]["v"]
    bad["bases"]["v"][7] = [2, 0]
    rep = verify_facet_certificate(s3, bad)
    assert not rep["povm_identities"]["1234"] and not rep["valid"]

    # gamma_3 pure-Q: null-direction shift breaks rational PSD while preserving identities
    bad = copy.deepcopy(cert["gamma_3"]["rational"])
    for i, j, delta in _q_null_direction(Fraction(-10), 1):
        cur = Fraction(bad["gram"]["S4"]["matrix"][i][j])
        bad["gram"]["S4"]["matrix"][i][j] = str(cur + delta)
    rep = verify_facet_certificate(s3, bad)
    assert all(rep["povm_identities"].values()) and all(rep["slack_identities"].values())
    assert not rep["psd"]["S4"] and not rep["valid"]

    # gamma_4 L1: tighten mu past bound
    bad = copy.deepcopy(cert["gamma_4"]["rational_level_1"])
    bad["mu"][0] = str(Fraction(bad["mu"][0]) - Fraction(1, 1000))
    rep = verify_facet_certificate(s4, bad)
    assert not rep["slack_identities"][1] and not rep["valid"]

    # gamma_4 L1: break S_sign 1x1 block positivity (must stay PD)
    bad = copy.deepcopy(cert["gamma_4"]["rational_level_1"])
    bad["gram"]["S_sign"]["matrix"][0][0] = "-1/100"
    rep = verify_facet_certificate(s4, bad)
    assert not rep["psd"]["S_sign"] and not rep["valid"]

    # gamma_4 L1: unused Gram block is rejected
    bad = copy.deepcopy(cert["gamma_4"]["rational_level_1"])
    bad["gram"]["extra"] = {"basis": "S_sign", "matrix": [["1"]]}
    rep = verify_facet_certificate(s4, bad)
    assert rep["unused_gram"] == ["extra"] and not rep["valid"]

    # gamma_4 L2: perturb one diagonal entry of M_even -> breaks POVM identity
    bad = copy.deepcopy(cert["gamma_4"]["rational_level_2"])
    cur = Fraction(bad["gram"]["M_even"]["matrix"][0][0])
    bad["gram"]["M_even"]["matrix"][0][0] = str(cur + Fraction(1, 100))
    rep = verify_facet_certificate(s4, bad)
    assert not rep["povm_identities"]["123"] and not rep["valid"]


def test_tampered_witnesses_and_malformed_inputs_are_rejected(cert: dict) -> None:
    # Tampered density operator (trace != 1)
    bad = copy.deepcopy(cert["gamma_2"]["witnesses"]["qubit"])
    bad["states"][0][0][0] = "1/2"
    rep = verify_discrimination_witness(facet_scheme("gamma_2"), bad)
    assert not rep["states_are_density_operators"] and not rep["valid"]

    # Tampered dual Y (no longer dominates states)
    bad = copy.deepcopy(cert["gamma_3"]["witnesses"]["qutrit"])
    bad["subsets"]["1234"]["dual"][0][0] = ["1/2", "0"]
    rep = verify_discrimination_witness(facet_scheme("gamma_3"), bad)
    assert not rep["subsets_exact"]["1234"] and not rep["valid"]

    # Tampered complex tetrahedron witness (break skew-symmetry of imaginary part)
    bad = copy.deepcopy(cert["gamma_4"]["witnesses"]["tetrahedron"])
    bad["states"][0]["im"][0][1] = [["0", "0"], ["0", "0"]]
    with pytest.raises(ValueError, match="hermitian"):
        verify_discrimination_witness(facet_scheme("gamma_4"), bad)

    # Float injection and unreduced words rejected by verify_facet_certificate
    for facet_name, cert_key, mutate in (
        ("gamma_2", "exact", lambda c: c["mu"].__setitem__(0, [0.1715, 0])),
        ("gamma_4", "rational_level_1", lambda c: c["mu"].__setitem__(0, 1.361)),
        ("gamma_2", "exact", lambda c: c["bases"]["v"].__setitem__(0, [0, 0])),  # unreduced P1*P1
        ("gamma_2", "exact", lambda c: c["bases"]["v"].__setitem__(0, [0, 1])),  # unreduced P1*P2
    ):
        bad = copy.deepcopy(cert[facet_name][cert_key])
        mutate(bad)
        with pytest.raises((TypeError, ValueError)):
            verify_facet_certificate(facet_scheme(facet_name), bad)

    # Full-file malformed input caught cleanly without unhandled exception
    bad_full = copy.deepcopy(cert)
    bad_full.pop("gamma_4")
    rep_full = verify_weiner_four_state_certificate(bad_full)
    assert not rep_full["valid"] and rep_full["errors"]


# --------------------------------------------------------------------------------------------
# Numerical sanity checks (floating point; not part of the exact proof)
# --------------------------------------------------------------------------------------------


def _smallest_enclosing_ball_radius(pts: np.ndarray) -> float:
    """Exact combinatorial smallest-enclosing-ball radius of <= 4 points in R^3."""
    import itertools

    n = len(pts)
    best = float("inf")
    for k in range(1, min(n, 4) + 1):
        for idx in itertools.combinations(range(n), k):
            q = pts[list(idx)]
            if k == 1:
                c = q[0]
            else:
                a = q[1:] - q[0]
                g = a @ a.T
                rhs = 0.5 * np.einsum("ij,ij->i", a, a)
                try:
                    coeffs = np.linalg.solve(g, rhs)
                except np.linalg.LinAlgError:
                    continue
                c = q[0] + coeffs @ a
            r = float(np.max(np.linalg.norm(pts - c, axis=1)))
            if r < best:
                best = r
    return best


def test_numeric_qubit_gamma2_bound_and_operator_sos() -> None:
    """Sanity check: random qubit quadruples satisfy gamma_2 <= 1/4 and random projectors satisfy gamma_2 SOS."""
    rng = np.random.default_rng(20261129)
    for _ in range(50):
        pts = rng.normal(size=(4, 3))
        norms = np.linalg.norm(pts, axis=1, keepdims=True)
        radii = rng.uniform(0.0, 1.0, size=(4, 1)) ** (1.0 / 3.0)
        pts = pts / norms * radii
        r1234 = _smallest_enclosing_ball_radius(pts)
        r34 = _smallest_enclosing_ball_radius(pts[[2, 3]])
        r134 = _smallest_enclosing_ball_radius(pts[[0, 2, 3]])
        r234 = _smallest_enclosing_ball_radius(pts[[1, 2, 3]])
        assert r1234 + r34 - r134 - r234 <= 0.25 + 1e-11

    # Random projective measurements in dim 3, 4: evaluate gamma_2 closed-form SOS
    c = float(np.sqrt(2.0) - 1.0)
    mu = (1.0 - c) ** 2 / 2.0
    for dim in (3, 4):
        for _ in range(10):
            u_mat, _ = np.linalg.qr(rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim)))
            # Partition basis into 4 mutually orthogonal projectors
            assign = rng.integers(0, 4, size=dim)
            ps = []
            for k in range(4):
                cols = u_mat[:, assign == k]
                ps.append(cols @ cols.conj().T)
            v_mat, _ = np.linalg.qr(rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim)))
            rk = int(rng.integers(0, dim + 1))
            q = v_mat[:, :rk] @ v_mat[:, :rk].conj().T
            eye = np.eye(dim, dtype=complex)
            z = ps[0] - ps[1]
            x_a, x_b = eye - c * z, eye + c * z
            tau134 = [2 * c * ps[0], 0.5 * (ps[2] + x_a @ q @ x_a), 0.5 * (ps[3] + x_a @ (eye - q) @ x_a)]
            tau234 = [2 * c * ps[1], 0.5 * (ps[2] + x_b @ q @ x_b), 0.5 * (ps[3] + x_b @ (eye - q) @ x_b)]
            assert np.allclose(sum(tau134), eye, atol=1e-12)
            assert np.allclose(sum(tau234), eye, atol=1e-12)
            for op in tau134 + tau234:
                assert np.linalg.eigvalsh((op + op.conj().T) / 2)[0] > -1e-12
            sigmas = [
                mu * eye - ps[0] + tau134[0],
                mu * eye - ps[1] + tau234[0],
                -(ps[2] + q) + tau134[1] + tau234[1],
                -(ps[3] + (eye - q)) + tau134[2] + tau234[2],
            ]
            for s in sigmas:
                assert np.linalg.eigvalsh((s + s.conj().T) / 2)[0] > -1e-12
