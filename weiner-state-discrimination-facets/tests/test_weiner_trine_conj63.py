"""Regression tests for the exact proof of Weiner's trine bound (arXiv:2609.17920v1, Conjecture 6.3).

Everything up to the section "Numerical sanity checks" is exact: `Fraction`, `QuadSqrt3` and integer
comparisons only.  The last section evaluates the certificate with numpy on random states and
projectors; it is a sanity check, not part of the proof.
"""

from __future__ import annotations

import copy
import importlib.util
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from qc_lab.npa_certificates import (
    SQRT3,
    TRINE_BOUND,
    WEINER_WORDS,
    QuadSqrt3,
    adjoint,
    build_weiner_trine_certificate_a,
    evaluate_polynomial,
    exact_ldl_quad_sqrt3,
    gram_from_sos_factors,
    gram_polynomial,
    mul,
    poly_add,
    poly_adjoint,
    poly_mul,
    polynomial_coefficients,
    reduced_words,
    relabel,
    sos_factors_from_gram,
    sos_polynomial,
    substitute,
    symmetric_letters_in_helstrom_letters,
    verify_exact_quad_sqrt3_psd,
    verify_weiner_trine_exact_certificate,
    weiner_objective,
    weiner_trine_closed_form,
)
from qc_lab.oracles import verify_exact_rational_psd

CERT_PATH = Path(__file__).resolve().parents[1] / "data" / "npa" / "weiner_trine_conj63_exact.json"
Q = QuadSqrt3
MU = Q(Fraction(-2, 3), Fraction(1, 2))
ROTATION = (1, 2, 0)


@pytest.fixture(scope="module")
def cert() -> dict:
    return json.loads(CERT_PATH.read_text())


@pytest.fixture(scope="module")
def report(cert: dict) -> dict:
    return verify_weiner_trine_exact_certificate(cert)


def q_matrix(raw: list) -> list[list[QuadSqrt3]]:
    return [[Q.from_json(x) for x in row] for row in raw]


def expand_gram(gram: list[list[object]], words: list[tuple[int, ...]]) -> dict:
    """v^* G v expanded with a multiplication rule written independently of `qc_lab.npa_certificates`."""
    out: dict = {}
    for i, wi in enumerate(words):
        left = tuple(reversed(wi))
        for j, wj in enumerate(words):
            if gram[i][j] == 0:
                continue
            word = left + wj[1:] if left and wj and left[-1] == wj[0] else left + wj
            out[word] = out.get(word, 0) + gram[i][j]
    return {w: c for w, c in out.items() if c != 0}


def combine(*terms: tuple[object, dict]) -> dict:
    out: dict = {}
    for scale, poly in terms:
        for w, c in poly.items():
            out[w] = out.get(w, 0) + scale * c
    return {w: c for w, c in out.items() if c != 0}


# --------------------------------------------------------------------------------------------
# QuadSqrt3
# --------------------------------------------------------------------------------------------


def test_quad_sqrt3_field_arithmetic() -> None:
    x, y = Q(1, 1), Q(1, -1)
    assert x * y == -2 and x + y == 2 and x - y == Q(0, 2)
    assert SQRT3 * SQRT3 == 3
    assert x.conjugate() == y and x.norm() == -2
    assert x.inverse() == Q(Fraction(-1, 2), Fraction(1, 2)) and x * x.inverse() == 1
    assert (Q(5, -3) / Q(2, 7)) * Q(2, 7) == Q(5, -3)
    assert 1 / SQRT3 == Q(0, Fraction(1, 3)) and 2 - SQRT3 == Q(2, -1) and Fraction(1, 2) * SQRT3 == Q(0, Fraction(1, 2))
    assert Q("3/4", "-5/6") == Q(Fraction(3, 4), Fraction(-5, 6))
    assert Q(3) == 3 and Q(3) == Fraction(3) and hash(Q(3)) == hash(3) and Q(0, 1) != 0
    assert Q.from_json(["1/2", "-1/3"]) == Q(Fraction(1, 2), Fraction(-1, 3)) and Q.from_json("7/3") == Fraction(7, 3)
    assert Q(Fraction(1, 2), Fraction(-1, 3)).to_json() == ["1/2", "-1/3"]
    assert Q(2, 3).specialize(Fraction(7, 4)) == Fraction(29, 4)
    with pytest.raises(ZeroDivisionError):
        Q(0).inverse()
    with pytest.raises(AttributeError):
        Q(1).a = Fraction(2)


def test_quad_sqrt3_rejects_floats() -> None:
    with pytest.raises(TypeError):
        Q(0.5)
    with pytest.raises(TypeError):
        Q(1, 1.5)
    with pytest.raises(TypeError):
        Q(1) + 0.5
    with pytest.raises(TypeError):
        Q(1) * 1.5
    with pytest.raises(TypeError):
        _ = Q(1) < 1.5
    with pytest.raises(TypeError):
        _ = Q(1) < "2"
    assert Q(1) != "1" and Q(1) != 1.0
    with pytest.raises(ValueError):
        Q("0.5")
    with pytest.raises(ValueError):
        Q.from_json(["1", "2", "3"])
    with pytest.raises(TypeError):
        Q.from_json([0.5, 0])


def test_quad_sqrt3_exact_sign_edge_cases() -> None:
    assert Q(0).sign() == 0 and Q(5).sign() == 1 and Q(-5).sign() == -1
    assert Q(0, 2).sign() == 1 and Q(0, -2).sign() == -1 and Q(1, 1).sign() == 1 and Q(-1, -1).sign() == -1
    # Convergents p/q of sqrt(3) approach it from alternating sides: sign(p - q*sqrt(3)) = sign(p^2 - 3 q^2).
    for p, q in [(1, 1), (2, 1), (5, 3), (7, 4), (19, 11), (26, 15), (71, 41), (97, 56), (265, 153), (362, 209)]:
        expected = 1 if p * p > 3 * q * q else -1
        assert Q(p, -q).sign() == expected and Q(-p, q).sign() == -expected
        assert (Q(Fraction(p, q)) > SQRT3) == (expected > 0) and (Q(Fraction(p, q)) < SQRT3) == (expected < 0)
    # (2 - sqrt(3))^n is positive but below 1e-45 for n = 80; its coordinates have 46 digits, so a
    # floating-point evaluation of a - b*sqrt(3) could not decide the sign.
    tiny = Q(1)
    for _ in range(80):
        tiny = tiny * Q(2, -1)
    assert tiny.a > 10**45 and tiny.b < -(10**45)
    assert tiny.sign() == 1 and (-tiny).sign() == -1 and tiny > 0 and -tiny < 0
    assert tiny * Q(1, 0) < Fraction(1, 10**45) and tiny.conjugate() > 10**45
    assert tiny.norm() == 1
    # Ordering against rationals and among field elements.
    assert Q(7, -4) > 0 and Q(7, -4) < Fraction(1, 10) and Q(-7, 4) < 0
    assert sorted([Q(2), SQRT3, Q(1), Q(0, -1), Q(7, -4)]) == [Q(0, -1), Q(7, -4), Q(1), SQRT3, Q(2)]
    assert Q(1, 1) >= Q(1, 1) and Q(1, 1) <= Q(1, 1) and not Q(1, 1) > Q(1, 1) and not Q(1, 1) < Q(1, 1)
    assert Fraction(17, 10) < SQRT3 < Fraction(7, 4) and 1 < SQRT3 < 2


def test_quad_sqrt3_enclosure_and_decimal() -> None:
    lo, hi = TRINE_BOUND.enclosure(64)
    assert Q(lo) <= TRINE_BOUND <= Q(hi) and hi - lo == Fraction(3, 2) / 2**64
    assert TRINE_BOUND.decimal(16) == "0.5980762113533159"
    assert Q(-2).decimal(3) == "-2.000" and Q(0, -1).decimal(5) == "-1.73205" and Q(7, -4).decimal(4) == "0.0717"
    assert Q(Fraction(1, 3)).decimal(0) == "0" and Q(-7, 4).decimal(4) == "-0.0717"


# --------------------------------------------------------------------------------------------
# Exact LDL^T over Q(sqrt(3))
# --------------------------------------------------------------------------------------------


def test_quad_sqrt3_ldl_accepts_and_rejects() -> None:
    r = SQRT3
    assert verify_exact_quad_sqrt3_psd([[1, r], [r, 3]]) == (True, "Exact Q(sqrt(3)) PSD verified (semidefinite rank-deficient)")
    assert verify_exact_quad_sqrt3_psd([[1, r], [r, Q(3) + Q(7, -4)]]) == (True, "Exact Q(sqrt(3)) PSD verified (full rank)")
    # det = 3 - (7 - 4 sqrt(3)) - 3 < 0 by 0.07.
    ok, msg = verify_exact_quad_sqrt3_psd([[1, r], [r, Q(3) - Q(7, -4)]])
    assert not ok and "Negative pivot" in msg
    assert not verify_exact_quad_sqrt3_psd([[Q(-7, 4), 0], [0, 1]])[0]
    assert verify_exact_quad_sqrt3_psd([[Q(7, -4), 0], [0, 1]])[0]
    assert verify_exact_quad_sqrt3_psd([[0, 0], [0, 0]]) == (True, "Exact Q(sqrt(3)) PSD verified (semidefinite rank-deficient)")
    ok, msg = verify_exact_quad_sqrt3_psd([[0, 1], [1, 0]])
    assert not ok and "Zero diagonal" in msg
    ok, msg = verify_exact_quad_sqrt3_psd([[1, 2], [3, 9]])
    assert not ok and "not symmetric" in msg
    assert not verify_exact_quad_sqrt3_psd([[1, 2, 3], [2, 5, 6]])[0] and not verify_exact_quad_sqrt3_psd([])[0]
    # A matrix that is PSD only because sqrt(3) is what it is: [[2, 3], [3, 3 sqrt(3)]] has det 6 sqrt(3) - 9 > 0,
    # while its Galois conjugate [[2, 3], [3, -3 sqrt(3)]] is indefinite.
    assert verify_exact_quad_sqrt3_psd([[2, 3], [3, Q(0, 3)]])[0]
    assert not verify_exact_quad_sqrt3_psd([[2, 3], [3, Q(0, -3)]])[0]


def test_quad_sqrt3_ldl_reconstructs_and_reports_rank() -> None:
    vectors = [[Q(1), Q(0, 1), Q(2, -1), Q(0)], [Q(0), Q(1, 1), Q(-1), Q(3)], [Q(2), Q(0), Q(0, -2), Q(1, 1)]]
    weights = [Q(7, -4), Q(1), Q(0, 1)]
    gram = gram_from_sos_factors(list(zip(weights, vectors, strict=True)), 4)
    result = exact_ldl_quad_sqrt3(gram)
    assert result["psd"] and result["rank"] == 3 and all(d > 0 for d in result["pivots"])
    rebuilt = gram_from_sos_factors(list(zip(result["pivots"], result["vectors"], strict=True)), 4)
    assert rebuilt == gram
    # One more square in general position makes it positive definite.
    full = gram_from_sos_factors(list(zip(weights + [Q(1)], vectors + [[Q(1), Q(1), Q(1), Q(1)]], strict=True)), 4)
    assert exact_ldl_quad_sqrt3(full)["rank"] == 4
    with pytest.raises(ValueError):
        sos_factors_from_gram([[1, 2], [2, 1]])


def test_quad_sqrt3_ldl_agrees_with_rational_oracle() -> None:
    matrices = [
        [[2, -1, 0], [-1, 2, -1], [0, -1, 2]],
        [[1, 1, 1], [1, 1, 1], [1, 1, 1]],
        [[1, 2], [2, 1]],
        [[Fraction(1, 3), Fraction(1, 2)], [Fraction(1, 2), Fraction(3, 4)]],
        [[0, 0], [0, -1]],
    ]
    for m in matrices:
        assert verify_exact_quad_sqrt3_psd(m)[0] == verify_exact_rational_psd(m)[0]


# --------------------------------------------------------------------------------------------
# Free *-algebra of projectors
# --------------------------------------------------------------------------------------------


def test_free_projector_words() -> None:
    assert mul((0, 1), (1, 0)) == (0, 1, 0) and mul((0,), (0,)) == (0,) and mul((), (2, 1)) == (2, 1)
    assert mul((0, 1), (0, 1)) == (0, 1, 0, 1) and mul((2,), (2, 1, 2)) == (2, 1, 2)
    assert adjoint((0, 1, 2)) == (2, 1, 0)
    assert WEINER_WORDS == [(), (0,), (1,), (2,), (0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]
    assert [len(reduced_words(3, k)) for k in range(5)] == [1, 4, 10, 22, 46]
    for u, v, w in itertools.product(reduced_words(3, 2), repeat=3):
        assert mul(mul(u, v), w) == mul(u, mul(v, w))


def test_free_projector_polynomials_keep_words_and_adjoints_apart() -> None:
    one = Fraction(1)
    q1, q2 = {(0,): one}, {(1,): one}
    assert poly_mul(q1, q1) == q1
    assert poly_mul(q1, q2) == {(0, 1): 1} != poly_mul(q2, q1)
    assert poly_adjoint(poly_mul(q1, q2)) == poly_mul(q2, q1)
    complement = poly_add({(): one}, q1, -1)
    assert poly_mul(complement, complement) == complement and poly_mul(q1, complement) == {}
    reflection = poly_add(poly_add({}, q1, 2), {(): one}, -1)
    assert poly_mul(reflection, reflection) == {(): 1}
    commutator = poly_add(poly_mul(q1, q2), poly_mul(q2, q1), -1)
    assert commutator == {(0, 1): 1, (1, 0): -1} and poly_add(commutator, poly_adjoint(commutator)) == {}
    # A non-symmetric coefficient matrix produces Q1 Q2 without Q2 Q1.
    assert gram_polynomial([[0, 1], [0, 0]], [(0,), (1,)]) == {(0, 1): 1}
    assert gram_polynomial([[0, 1], [1, 0]], [(0,), (1,)]) == {(0, 1): 1, (1, 0): 1}
    assert gram_polynomial([[1, -1], [-1, 2]], [(), (0,)]) == {(): 1}  # 1 = Q^2 + (1 - Q)^2
    for gram in ([[1, 2], [2, 5]], [[0, 1], [0, 0]]):
        assert gram_polynomial(gram, [(0, 1), (2,)]) == expand_gram(gram, [(0, 1), (2,)])


def test_substitution_is_a_star_homomorphism() -> None:
    one = Fraction(1)
    swap = [{(): one, (2,): -one}, {(): one, (1,): -one}, {(): one, (0,): -one}]
    p = {(0, 1): Fraction(2), (2,): Fraction(-1), (1, 0, 2): Fraction(1, 3)}
    assert substitute(substitute(p, swap), swap) == p
    q = {(0, 2): one, (): Fraction(5)}
    assert substitute(poly_mul(p, q), swap) == poly_mul(substitute(p, swap), substitute(q, swap))
    assert substitute(poly_adjoint(p), swap) == poly_adjoint(substitute(p, swap))
    objective = weiner_objective("symmetric")
    assert substitute(objective[0], swap) == objective[0] and substitute(objective[1], swap) == objective[2]
    with pytest.raises(ValueError):
        substitute(p, [{(0,): Fraction(2)}, {(1,): one}, {(2,): one}])
    # The two conventions describe the same operators up to the trace-zero shift.
    images = symmetric_letters_in_helstrom_letters()
    helstrom = weiner_objective("helstrom")
    shifts = [1, 0, -1]
    for i in range(3):
        shifted = poly_add(substitute(objective[i], images), {(): one}, shifts[i])
        assert shifted == helstrom[i]
    assert sum(shifts) == 0


# --------------------------------------------------------------------------------------------
# Certificate A: zero slack over Q(sqrt(3))
# --------------------------------------------------------------------------------------------


def test_certificate_file_verifies(report: dict) -> None:
    assert report["valid"] and report["errors"] == [] and report["basis_size"] == 10
    assert report["quantum_value"] == TRINE_BOUND


def test_certificate_a_report(report: dict) -> None:
    a = report["certificate_A"]
    assert a["valid"] and a["symmetric"] and a["psd"] == [True] * 6
    assert a["ranks"] == [4] * 6
    assert a["partition_identity"] and a["sigma_identities"] == [True] * 3
    assert a["bound"] == TRINE_BOUND and a["bound_is_trine_value"] and a["beats_published_bound"]
    assert a["s3_covariant"]
    assert a["sos_factors"]["valid"] and a["sos_factors"]["counts"] == {"tau_1": 4, "sigma_1": 5}


def test_certificate_a_independent_recheck(cert: dict) -> None:
    """Zero-slack equality, re-derived here from the JSON without the module's verifier."""
    a = cert["certificate_A"]
    words = [tuple(w) for w in cert["words"]]
    assert words == WEINER_WORDS
    mus = [Q.from_json(x) for x in a["mu"]]
    t_mats = [q_matrix(m) for m in a["T"]]
    s_mats = [q_matrix(m) for m in a["S"]]
    assert len(mus) == len(t_mats) == len(s_mats) == 3
    for m in t_mats + s_mats:
        assert len(m) == 10 and all(len(row) == 10 for row in m)
        assert all(m[i][j] == m[j][i] for i in range(10) for j in range(10))
        assert verify_exact_quad_sqrt3_psd(m) == (True, "Exact Q(sqrt(3)) PSD verified (semidefinite rank-deficient)")
    # Entries genuinely live in Q(sqrt(3)): some are irrational.
    assert any(not x.is_rational() for m in t_mats + s_mats for row in m for x in row)

    taus = [expand_gram(m, words) for m in t_mats]
    sigmas = [expand_gram(m, words) for m in s_mats]
    assert all(max(len(w) for w in p) == 4 for p in taus + sigmas)
    assert combine((1, taus[0]), (1, taus[1]), (1, taus[2])) == {(): 1}
    objective = [{(0,): 1, (2,): -1}, {(1,): 1, (0,): -1}, {(2,): 1, (1,): -1}]
    for i in range(3):
        assert sigmas[i] == combine((mus[i], {(): 1}), (-1, objective[i]), (1, taus[i]))
    assert mus == [MU] * 3
    total = mus[0] + mus[1] + mus[2]
    assert total == TRINE_BOUND and (total.a, total.b) == (Fraction(-2), Fraction(3, 2))
    assert Q.from_json(a["bound"]) == total
    # Self-adjointness of the polynomials (a consequence of the symmetry of the Gram matrices).
    for p in taus + sigmas:
        assert {tuple(reversed(w)): c for w, c in p.items()} == p


def test_certificate_a_closed_form_squares(cert: dict) -> None:
    form = weiner_trine_closed_form()
    assert form["mu"] == MU
    words = WEINER_WORDS
    polys = {}
    for name, count in (("tau_1", 4), ("sigma_1", 5)):
        squares = form[name]
        assert len(squares) == count and all(sq["weight"] > 0 for sq in squares)
        total: dict = {}
        for sq in squares:
            assert max(len(w) for w in sq["polynomial"]) <= 2
            total = poly_add(total, poly_mul(poly_adjoint(sq["polynomial"]), sq["polynomial"]), sq["weight"])
        polys[name] = total
        # The JSON lists exactly these squares, coefficient by coefficient.
        listed = cert["certificate_A"]["sos_factors"][name]
        assert [f["name"] for f in listed] == [sq["name"] for sq in squares]
        for f, sq in zip(listed, squares, strict=True):
            assert Q.from_json(f["weight"]) == sq["weight"]
            assert [Q.from_json(x) for x in f["coefficients"]] == polynomial_coefficients(sq["polynomial"], words)
    tau_1, sigma_1 = polys["tau_1"], polys["sigma_1"]
    tau_2 = relabel(tau_1, ROTATION)
    tau_3 = relabel(tau_2, ROTATION)
    assert poly_add(poly_add(tau_1, tau_2), tau_3) == {(): 1}
    assert sigma_1 == poly_add(poly_add({(): MU}, weiner_objective()[0], -1), tau_1)
    # The Gram matrices in the file are those of the squares, and the file is what the builder produces.
    a = cert["certificate_A"]
    assert expand_gram(q_matrix(a["T"][0]), words) == tau_1 and expand_gram(q_matrix(a["S"][0]), words) == sigma_1
    assert expand_gram(q_matrix(a["T"][1]), words) == tau_2 and expand_gram(q_matrix(a["T"][2]), words) == tau_3
    assert build_weiner_trine_certificate_a() == a


def _reflection_reduce(word: tuple[int, ...]) -> tuple[int, ...]:
    """Normal form of a word in reflections: equal neighbours cancel (U_k U_k = 1), repeatedly."""
    out: list[int] = []
    for x in word:
        if out and out[-1] == x:
            out.pop()
        else:
            out.append(x)
    return tuple(out)


def _times(p: dict, q: dict) -> dict:
    out: dict = {}
    for u, x in p.items():
        for v, y in q.items():
            w = _reflection_reduce(u + v)
            out[w] = out.get(w, 0) + x * y
    return {w: c for w, c in out.items() if c != 0}


def _star(p: dict) -> dict:
    return {tuple(reversed(w)): c for w, c in p.items()}


def _square(p: dict) -> dict:
    return _times(_star(p), p)


def _rotate(p: dict) -> dict:
    return {tuple(ROTATION[x] for x in w): c for w, c in p.items()}


def _reflection_family(m: object) -> dict:
    """The certificate of the proof note, Section 7, for a parameter m, in reflection words (m = 3: Section 4)."""
    r = SQRT3
    m = Q.coerce(m)
    one = {(): Q(1)}
    u1, u2, u3 = {(0,): Q(1)}, {(1,): Q(1)}, {(2,): Q(1)}
    d, e = combine((1, u1), (-1, u3)), combine((1, u1), (1, u3))
    w = combine((1, e), (1, u2))
    x_plus, x_minus = combine((r, one), (1, d)), combine((r, one), (-1, d))
    m_plus_d = combine((m, one), (1, d))
    f = combine((1, one), (1, _times(e, u2)))
    v = combine((1, u2), (-1, e))
    u2_x_minus = _times(u2, x_minus)
    a = combine((1, _times(m_plus_d, x_plus)), (1, f))
    b = combine((1, _times(m_plus_d, x_minus)), (-1, f))
    c = combine((m + r, w), (-1, _times(u2, x_plus)), (-1, _times(x_minus, v)))
    c_prime = combine((m - 3 * r, w), (1, u2_x_minus), (1, _times(x_plus, v)))
    delta = (9 - 4 * r) / 108
    weights = {
        "a_m": Fraction(1, 18) - delta / (4 * m) * (m * m + 2 * r * m + 6),
        "b_m": (48 - 18 * r - (9 - 4 * r) * m) / 1296,
        "e_m": (r - 1) / 18 - delta / (12 * m) * (m * m - 2 * r * m + 36),
        "f_m": (3 * r - 2) / 36 - delta / (4 * m) * (m * m - 2 * r * m + 6),
        "g_m": r * delta / (2 * m),
        "even": delta / (4 * m),
        "odd": delta / (12 * m),
    }
    cross = combine((1, _times(w, u2_x_minus)), (1, _times(_star(u2_x_minus), w)))
    tau_1 = combine(
        (weights["a_m"], _square(x_plus)),
        (weights["b_m"], _square(w)),
        (weights["even"], _square(a)),
        (weights["odd"], _square(c)),
    )
    sigma_1 = combine(
        (weights["e_m"], _square(w)),
        (weights["f_m"], _square(x_minus)),
        (weights["g_m"], cross),
        (weights["even"], _square(b)),
        (weights["odd"], _square(c_prime)),
    )
    return {
        "one": one, "d": d, "e": e, "w": w, "u2": u2, "x_plus": x_plus, "x_minus": x_minus, "f": f, "m_plus_d": m_plus_d,
        "a": a, "b": b, "c": c, "c_prime": c_prime, "weights": weights, "cross": cross, "tau_1": tau_1, "sigma_1": sigma_1,
    }  # fmt: skip


def test_closed_form_in_reflection_variables() -> None:
    """The half-page identity, retyped in the reflections U_k (U_k^2 = 1) with a separate algebra.

    tau_1   = [(3+2r) X+^2 + (7-2r) W^2]/432 + (9-4r) [3 A*A + C*C]/3888
    sigma_1 = [(44r-69) W^2 + (68r-85) X-^2 + (6r-8) (W + U2 X-)*(W + U2 X-)]/432 + (9-4r) [3 B*B + C'*C']/3888
    with  sum of the three rotations of tau_1 = 1  and  sigma_1 = mu - (U1 - U3)/2 + tau_1.
    """
    r = SQRT3
    g = _reflection_family(3)
    one, d, e, w, u2 = g["one"], g["d"], g["e"], g["w"], g["u2"]
    x_plus, x_minus, a, b, c, c_prime = g["x_plus"], g["x_minus"], g["a"], g["b"], g["c"], g["c_prime"]

    assert _times(d, e) == combine((-1, _times(e, d)))  # D and E anticommute
    assert combine((1, _square(d)), (1, _square(e))) == {(): 4}  # D^2 + E^2 = 4
    assert _times(x_plus, x_minus) == combine((3, one), (-1, _square(d))) == combine((1, _square(e)), (-1, one))
    assert _square(_times(u2, x_minus)) == _square(x_minus)

    tau_1 = combine(
        ((3 + 2 * r) / 432, _square(x_plus)),
        ((7 - 2 * r) / 432, _square(w)),
        ((9 - 4 * r) / 1296, _square(a)),
        ((9 - 4 * r) / 3888, _square(c)),
    )
    sigma_1 = combine(
        ((44 * r - 69) / 432, _square(w)),
        ((68 * r - 85) / 432, _square(x_minus)),
        ((6 * r - 8) / 432, _square(combine((1, w), (1, _times(u2, x_minus))))),
        ((9 - 4 * r) / 1296, _square(b)),
        ((9 - 4 * r) / 3888, _square(c_prime)),
    )
    for weight in (3 + 2 * r, 7 - 2 * r, 9 - 4 * r, 44 * r - 69, 68 * r - 85, 6 * r - 8):
        assert weight > 0
    # (I1) and (I2)
    assert combine((1, tau_1), (1, _rotate(tau_1)), (1, _rotate(_rotate(tau_1)))) == {(): 1}
    assert sigma_1 == combine((MU, one), (Fraction(-1, 2), d), (1, tau_1))
    # The m = 3 member of the family is this certificate.
    assert g["tau_1"] == tau_1 and g["sigma_1"] == sigma_1

    # Fraction-free forms (I1') and (I2') of the proof note.
    core = combine((3, _square(a)), (1, _square(c)))
    assert combine((1, core), (1, _rotate(core)), (1, _rotate(_rotate(core)))) == combine((18 * (45 + 18 * r), one), (-18, _square(w)))
    lhs = combine((3, _square(a)), (-3, _square(b)), (1, _square(c)), (-1, _square(c_prime)))
    assert lhs == combine((180 * r, d), (72 * r, _square(d)), (36 * (r - 1), _square(w)), (6 * r, g["cross"]))
    # Identities quoted as aids for a hand check.
    d_k = [d, _rotate(d), _rotate(_rotate(d))]
    assert combine(*[(1, x) for x in d_k]) == {}
    assert combine(*[(1, _square(x)) for x in d_k]) == combine((9, one), (-1, _square(w)))
    three_plus_d, f = g["m_plus_d"], g["f"]
    assert combine((1, _square(a)), (-1, _square(b))) == combine(
        (4 * r, _times(d, _square(three_plus_d))), (2 * r, _times(three_plus_d, f)), (2 * r, _times(_star(f), three_plus_d))
    )

    # Same polynomials as the module's closed form after U_k = 2 Q_k - 1.
    def to_projectors(p: dict) -> dict:
        out: dict = {}
        for word, coefficient in p.items():
            term = {(): Q(1)}
            for x in word:
                term = poly_mul(term, {(x,): Q(2), (): Q(-1)})
            out = poly_add(out, term, coefficient)
        return out

    form = weiner_trine_closed_form()
    for name, poly in (("tau_1", tau_1), ("sigma_1", sigma_1)):
        assert to_projectors(poly) == sos_polynomial(
            [(sq["weight"], polynomial_coefficients(sq["polynomial"], WEINER_WORDS)) for sq in form[name]], WEINER_WORDS
        )


def test_one_parameter_family_of_certificates() -> None:
    """Proof note, Section 7: the identities hold for every m, positivity on an interval containing [3/2, 7]."""
    r = SQRT3

    def positive(g: dict) -> bool:
        wts = g["weights"]
        block = [[wts["e_m"], wts["g_m"]], [wts["g_m"], wts["f_m"]]]
        return wts["a_m"] >= 0 and wts["b_m"] >= 0 and wts["even"] > 0 and verify_exact_quad_sqrt3_psd(block)[0]

    # m * (identity) is a polynomial of degree <= 2 in m, so three values would suffice.
    for m in (Fraction(3, 2), 2, Fraction(5, 2), 3, 7, 2 * r, Fraction(1), Fraction(15, 2), -1):
        g = _reflection_family(m)
        tau_1, sigma_1 = g["tau_1"], g["sigma_1"]
        assert combine((1, tau_1), (1, _rotate(tau_1)), (1, _rotate(_rotate(tau_1)))) == {(): 1}
        assert sigma_1 == combine((MU, g["one"]), (Fraction(-1, 2), g["d"]), (1, tau_1))
    # The set of admissible m is convex; both ends of [3/2, 7] are admissible, while 1 and 15/2 are not.
    assert all(positive(_reflection_family(m)) for m in (Fraction(3, 2), 2, 3, 2 * r, 7))
    assert not positive(_reflection_family(1)) and not positive(_reflection_family(Fraction(15, 2)))
    assert _reflection_family(1)["weights"]["a_m"] > 0  # at m = 1 it is the sigma block that fails
    assert _reflection_family(Fraction(15, 2))["weights"]["a_m"] < 0
    # m = 3 reproduces the weights of Section 4.
    wts = _reflection_family(3)["weights"]
    assert wts["a_m"] == (3 + 2 * r) / 432 and wts["b_m"] == (7 - 2 * r) / 432
    assert wts["e_m"] == (50 * r - 77) / 432 and wts["f_m"] == (74 * r - 93) / 432 and wts["g_m"] == (6 * r - 8) / 432
    assert wts["even"] == (9 - 4 * r) / 1296 and wts["odd"] == (9 - 4 * r) / 3888
    # e_m W^2 + f_m X-^2 + g_m (cross) = (e_m - g_m) W^2 + (f_m - g_m) X-^2 + g_m (W + U2 X-)^*(W + U2 X-)
    assert wts["e_m"] - wts["g_m"] == (44 * r - 69) / 432 and wts["f_m"] - wts["g_m"] == (68 * r - 85) / 432


def test_certificate_a_rank_four_decompositions(cert: dict) -> None:
    a = cert["certificate_A"]
    for key, count in (("T", 4), ("S", 4)):
        gram = q_matrix(a[key][0])
        factors = sos_factors_from_gram(gram)
        assert len(factors) == count and all(weight > 0 for weight, _ in factors)
        assert sos_polynomial(factors, WEINER_WORDS) == expand_gram(gram, WEINER_WORDS)
        assert gram_from_sos_factors(factors, 10) == gram


def test_trine_attains_the_bound_exactly(cert: dict, report: dict) -> None:
    w = report["trine_witness"]
    assert w["valid"] and w["states_are_density_matrices"] and w["projectors_are_projectors"] and w["dual_feasible"]
    assert w["value"] == TRINE_BOUND and w["value"].decimal(12) == "0.598076211353"

    states = [q_matrix(m) for m in cert["trine_witness"]["states"]]
    projectors = [q_matrix(m) for m in cert["trine_witness"]["projectors"]]
    a = cert["certificate_A"]
    taus = [gram_polynomial(q_matrix(m), WEINER_WORDS) for m in a["T"]]
    sigmas = [gram_polynomial(q_matrix(m), WEINER_WORDS) for m in a["S"]]

    def matmul(x: list, y: list) -> list:
        return [[x[i][0] * y[0][j] + x[i][1] * y[1][j] for j in range(2)] for i in range(2)]

    success = Q(0)
    for rho, tau, sigma, c in zip(states, taus, sigmas, weiner_objective(), strict=True):
        assert matmul(rho, rho) == rho  # pure
        tau_op = evaluate_polynomial(tau, projectors)
        sigma_op = evaluate_polynomial(sigma, projectors)
        # Complementary slackness: the certificate's POVM is the optimal one, (2/3) rho_i, and sigma_i kills rho_i.
        assert tau_op == [[x * Fraction(2, 3) for x in row] for row in rho]
        assert matmul(sigma_op, rho) == [[0, 0], [0, 0]]
        c_op = evaluate_polynomial(c, projectors)
        overlap = matmul(rho, c_op)
        assert overlap[0][0] + overlap[1][1] == SQRT3 / 2  # each pair contributes sqrt(3)/2 to T
        gained = matmul(rho, tau_op)
        success = success + gained[0][0] + gained[1][1]
    assert success == 2  # S = 2 for the trine, so beta = 3*sqrt(3)/2 - 2
    assert SQRT3 * Fraction(3, 2) - success == TRINE_BOUND


def test_certificate_a_in_one_dimensional_representations(cert: dict) -> None:
    a = cert["certificate_A"]
    taus = [gram_polynomial(q_matrix(m), WEINER_WORDS) for m in a["T"]]
    sigmas = [gram_polynomial(q_matrix(m), WEINER_WORDS) for m in a["S"]]
    for bits in itertools.product((0, 1), repeat=3):
        point = [[[Q(bit)]] for bit in bits]
        tau_values = [evaluate_polynomial(p, point)[0][0] for p in taus]
        sigma_values = [evaluate_polynomial(p, point)[0][0] for p in sigmas]
        assert tau_values[0] + tau_values[1] + tau_values[2] == 1
        assert all(v >= 0 for v in tau_values + sigma_values)
        for i, c in enumerate(weiner_objective()):
            assert sigma_values[i] == MU - evaluate_polynomial(c, point)[0][0] + tau_values[i]


# --------------------------------------------------------------------------------------------
# Certificate B: rational numbers only
# --------------------------------------------------------------------------------------------


def test_certificate_b_report(report: dict) -> None:
    b = report["certificate_B"]
    assert b["valid"] and b["symmetric"] and b["psd"] == [True] * 6
    assert set(b["psd_messages"]) == {"Exact rational PSD verified (full rank)"}
    assert b["partition_identity"] and b["sigma_identities"] == [True] * 3
    assert b["excess_within_limit"] and b["beats_published_bound"]
    assert isinstance(b["bound"], Fraction)


def test_certificate_b_independent_recheck(cert: dict) -> None:
    b = cert["certificate_B"]
    words = [tuple(w) for w in cert["words"]]

    def rational(text: object) -> Fraction:
        assert isinstance(text, str) and set(text) <= set("-0123456789/")
        return Fraction(text)

    mus = [rational(x) for x in b["mu"]]
    t_mats = [[[rational(x) for x in row] for row in m] for m in b["T"]]
    s_mats = [[[rational(x) for x in row] for row in m] for m in b["S"]]
    assert len(mus) == len(t_mats) == len(s_mats) == 3
    for m in t_mats + s_mats:
        assert len(m) == 10 and all(len(row) == 10 for row in m)
        assert verify_exact_rational_psd(m) == (True, "Exact rational PSD verified (full rank)")

    taus = [expand_gram(m, words) for m in t_mats]
    sigmas = [expand_gram(m, words) for m in s_mats]
    assert combine((1, taus[0]), (1, taus[1]), (1, taus[2])) == {(): 1}
    # Letters (P12, P13, P23): T = Tr rho_1 (P12 + P13) + Tr rho_2 (P23 - P12) - Tr rho_3 (P13 + P23).
    objective = [{(0,): 1, (1,): 1}, {(2,): 1, (0,): -1}, {(1,): -1, (2,): -1}]
    for i in range(3):
        assert sigmas[i] == combine((mus[i], {(): 1}), (-1, objective[i]), (1, taus[i]))

    bound = mus[0] + mus[1] + mus[2]
    assert bound == rational(b["bound"])
    # bound >= 3 sqrt(3)/2 - 2  <=>  (2 (bound + 2) / 3)^2 >= 3, and the excess is at most 1e-10.
    assert (2 * (bound + 2) / 3) ** 2 > 3
    assert (2 * (bound - Fraction(1, 10**10) + 2) / 3) ** 2 < 3
    assert (2 * (bound - Fraction(1, 10**11) + 2) / 3) ** 2 < 3  # in fact below 1e-11
    # Strictly below the published bound (3 sqrt(15) - 9)/4 = 0.6547..., and below 2/3.
    assert 4 * bound + 9 > 0 and (4 * bound + 9) ** 2 < 135
    assert bound < Fraction(2, 3) and Fraction(654737, 10**6) - bound > Fraction(56, 1000)
    assert b["bound_decimal"].startswith("0.59807621135") and b["excess_over_trine_value_decimal"].startswith("0.0000000000024")


def test_generator_reproduces_the_certificate_file(cert: dict) -> None:
    script = CERT_PATH.parents[2] / "scripts" / "generate_weiner_trine_cert.py"
    spec = importlib.util.spec_from_file_location("generate_weiner_trine_cert", script)
    assert spec is not None and spec.loader is not None
    generator = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(generator)
    built = generator.build()
    assert built == cert
    assert generator.dumps(built) + "\n" == CERT_PATH.read_text()
    # The rational stand-in for sqrt(3) is a continued-fraction convergent: p^2 - 3 q^2 is 1 or -2.
    root = Fraction(cert["certificate_B"]["sqrt3_stand_in"])
    assert root == generator.sqrt3_convergent(10**15) and root.denominator >= 10**15
    assert root.numerator**2 - 3 * root.denominator**2 in (1, -2)
    # The interior certificate mixed into B is positive definite and proves only beta <= 3.
    t_int, s_int, mu_int = generator.interior_certificate()
    assert mu_int == 1
    assert all(verify_exact_rational_psd(m) == (True, "Exact rational PSD verified (full rank)") for m in t_int + s_int)
    assert combine(*[(1, expand_gram(m, WEINER_WORDS)) for m in t_int]) == {(): 1}
    for i, c in enumerate(weiner_objective()):
        assert expand_gram(s_int[i], WEINER_WORDS) == combine((mu_int, {(): 1}), (-1, c), (1, expand_gram(t_int[i], WEINER_WORDS)))


# --------------------------------------------------------------------------------------------
# Negative controls
# --------------------------------------------------------------------------------------------


def _null_direction(scale: Fraction) -> list[tuple[int, int, Fraction]]:
    """Entries of a symmetric N with v^* N v = 0: N[Q1,Q1] = s, N[1,Q1] = N[Q1,1] = -s/2 (Q1^2 = Q1)."""
    return [(1, 1, scale), (0, 1, -scale / 2), (1, 0, -scale / 2)]


def test_tampered_certificate_a_is_rejected(cert: dict) -> None:
    # (1) Flip the sign of one symmetric pair of entries: an identity breaks.
    bad = copy.deepcopy(cert)
    entry = Q.from_json(bad["certificate_A"]["T"][0][2][5])
    assert entry != 0
    bad["certificate_A"]["T"][0][2][5] = bad["certificate_A"]["T"][0][5][2] = (-entry).to_json()
    rep = verify_weiner_trine_exact_certificate(bad)
    assert not rep["valid"] and not rep["certificate_A"]["partition_identity"]
    assert rep["certificate_B"]["valid"] and rep["trine_witness"]["valid"]

    # (2) Move along a direction that leaves every identity intact: positivity breaks instead.
    bad = copy.deepcopy(cert)
    for i, j, delta in _null_direction(Fraction(-1)):
        value = Q.from_json(bad["certificate_A"]["S"][1][i][j]) + delta
        bad["certificate_A"]["S"][1][i][j] = value.to_json()
    rep = verify_weiner_trine_exact_certificate(bad)["certificate_A"]
    assert rep["partition_identity"] and rep["sigma_identities"] == [True] * 3 and rep["symmetric"]
    assert rep["psd"] == [True, True, True, True, False, True] and not rep["valid"]

    # (3) An arbitrarily small move along the same direction, in either sense, is still caught:
    #     the direction is not tangent to the face of the PSD cone containing S_2.
    tiny = Q(1)
    for _ in range(40):
        tiny = tiny * Q(2, -1)
    for sign in (1, -1):
        bad = copy.deepcopy(cert)
        for i, j, delta in _null_direction(Fraction(sign)):
            value = Q.from_json(bad["certificate_A"]["S"][1][i][j]) + tiny * delta
            bad["certificate_A"]["S"][1][i][j] = value.to_json()
        rep = verify_weiner_trine_exact_certificate(bad)["certificate_A"]
        assert rep["sigma_identities"] == [True] * 3 and not rep["psd"][4] and not rep["valid"]

    # (4) Claim a smaller mu: the sigma identity breaks and the bound is no longer the trine value.
    bad = copy.deepcopy(cert)
    bad["certificate_A"]["mu"][0] = (MU - Fraction(1, 10**30)).to_json()
    rep = verify_weiner_trine_exact_certificate(bad)["certificate_A"]
    assert rep["sigma_identities"] == [False, True, True] and not rep["bound_is_trine_value"] and not rep["valid"]

    # (5) Asymmetric Gram matrix.
    bad = copy.deepcopy(cert)
    bad["certificate_A"]["T"][2][0][3] = (Q.from_json(bad["certificate_A"]["T"][2][0][3]) + 1).to_json()
    rep = verify_weiner_trine_exact_certificate(bad)["certificate_A"]
    assert not rep["symmetric"] and not rep["valid"]

    # (6) A negative weight or an altered coefficient in the list of squares.
    bad = copy.deepcopy(cert)
    weight = Q.from_json(bad["certificate_A"]["sos_factors"]["tau_1"][1]["weight"])
    bad["certificate_A"]["sos_factors"]["tau_1"][1]["weight"] = (-weight).to_json()
    rep = verify_weiner_trine_exact_certificate(bad)["certificate_A"]
    assert not rep["sos_factors"]["weights_positive"] and not rep["sos_factors"]["valid"] and not rep["valid"]
    bad = copy.deepcopy(cert)
    bad["certificate_A"]["sos_factors"]["sigma_1"][3]["coefficients"][4] = ["1", "0"]
    rep = verify_weiner_trine_exact_certificate(bad)["certificate_A"]
    assert not rep["sos_factors"]["sigma_identity"] and not rep["sos_factors"]["match_gram_matrices"] and not rep["valid"]


def test_tampered_certificate_b_is_rejected(cert: dict) -> None:
    # (1) Claim a bound below the trine value: an identity breaks.
    bad = copy.deepcopy(cert)
    bad["certificate_B"]["mu"][2] = str(Fraction(bad["certificate_B"]["mu"][2]) - Fraction(1, 10**11))
    rep = verify_weiner_trine_exact_certificate(bad)
    assert not rep["valid"] and rep["certificate_B"]["sigma_identities"] == [True, True, False]
    assert rep["certificate_A"]["valid"]

    # (2) Identity-preserving move: the rational oracle rejects the matrix.
    bad = copy.deepcopy(cert)
    for i, j, delta in _null_direction(Fraction(-1)):
        bad["certificate_B"]["T"][0][i][j] = str(Fraction(bad["certificate_B"]["T"][0][i][j]) + delta)
    rep = verify_weiner_trine_exact_certificate(bad)["certificate_B"]
    assert rep["partition_identity"] and rep["sigma_identities"] == [True] * 3
    assert rep["psd"] == [False, True, True, True, True, True] and not rep["valid"]

    # (3) A valid but weaker certificate (mu_1 and the constant term of sigma_1 raised by 1e-9) fails the 1e-10 test.
    bad = copy.deepcopy(cert)
    bad["certificate_B"]["mu"][0] = str(Fraction(bad["certificate_B"]["mu"][0]) + Fraction(1, 10**9))
    bad["certificate_B"]["S"][0][0][0] = str(Fraction(bad["certificate_B"]["S"][0][0][0]) + Fraction(1, 10**9))
    rep = verify_weiner_trine_exact_certificate(bad)["certificate_B"]
    assert rep["psd"] == [True] * 6 and rep["sigma_identities"] == [True] * 3 and rep["beats_published_bound"]
    assert not rep["excess_within_limit"] and not rep["valid"]

    # (4) Flip the sign of an entry.
    bad = copy.deepcopy(cert)
    entry = Fraction(bad["certificate_B"]["S"][2][1][4])
    assert entry != 0
    bad["certificate_B"]["S"][2][1][4] = bad["certificate_B"]["S"][2][4][1] = str(-entry)
    rep = verify_weiner_trine_exact_certificate(bad)["certificate_B"]
    assert rep["sigma_identities"] == [True, True, False] and not rep["valid"]


def test_tampered_witness_and_malformed_input_are_rejected(cert: dict) -> None:
    bad = copy.deepcopy(cert)
    bad["trine_witness"]["projectors"][0][0][0] = ["1", "0"]
    rep = verify_weiner_trine_exact_certificate(bad)
    assert not rep["valid"] and not rep["trine_witness"]["projectors_are_projectors"]

    bad = copy.deepcopy(cert)
    bad["trine_witness"]["dual_Y"] = [[["1/2", "0"], ["0", "0"]], [["0", "0"], ["1/2", "0"]]]
    rep = verify_weiner_trine_exact_certificate(bad)["trine_witness"]
    assert not rep["dual_feasible"] and not rep["valid"]

    bad = copy.deepcopy(cert)
    bad["trine_witness"]["states"][1][0][0] = ["1/2", "0"]
    rep = verify_weiner_trine_exact_certificate(bad)["trine_witness"]
    assert not rep["states_are_density_matrices"] and not rep["valid"]

    # A different valid qubit triple (three copies of one state) gives a smaller value, not the trine value.
    bad = copy.deepcopy(cert)
    bad["trine_witness"]["states"] = [bad["trine_witness"]["states"][0]] * 3
    rep = verify_weiner_trine_exact_certificate(bad)["trine_witness"]
    assert rep["states_are_density_matrices"] and rep["dual_feasible"] and rep["value"] == -2 and not rep["valid"]

    for mutate in (
        lambda c: c["certificate_A"]["mu"].__setitem__(0, [0.1993, 0]),
        lambda c: c["certificate_B"]["mu"].__setitem__(0, 1.2),
        lambda c: c["certificate_A"].pop("sos_factors"),
        lambda c: c["certificate_B"]["T"].pop(),
        lambda c: c["certificate_A"]["S"][0].pop(),
        lambda c: c.pop("trine_witness"),
    ):
        bad = copy.deepcopy(cert)
        mutate(bad)
        rep = verify_weiner_trine_exact_certificate(bad)
        assert not rep["valid"] and rep["errors"]

    for words in ([[0, 0]] + cert["words"][1:], cert["words"][:-1] + [cert["words"][0]], [[3]], "words", []):
        bad = copy.deepcopy(cert)
        bad["words"] = words
        rep = verify_weiner_trine_exact_certificate(bad)
        assert not rep["valid"] and rep["errors"]
    assert not verify_weiner_trine_exact_certificate({})["valid"]

    # A smaller Gram basis cannot carry the certificate.
    bad = copy.deepcopy(cert)
    bad["words"] = cert["words"][:9]
    assert not verify_weiner_trine_exact_certificate(bad)["valid"]


# --------------------------------------------------------------------------------------------
# Numerical sanity checks (floating point; not part of the proof)
# --------------------------------------------------------------------------------------------

BETA_TRINE = 1.5 * math.sqrt(3.0) - 2.0


def _random_state(rng: np.random.Generator, dim: int, rank: int) -> np.ndarray:
    g = rng.normal(size=(dim, rank)) + 1j * rng.normal(size=(dim, rank))
    rho = g @ g.conj().T
    return rho / np.trace(rho).real


def _trace_distance_sum(states: list[np.ndarray]) -> float:
    return sum(0.5 * np.abs(np.linalg.eigvalsh(states[i] - states[j])).sum() for i in range(3) for j in range(i + 1, 3))


def _success_bounds(states: list[np.ndarray], iterations: int = 1500) -> tuple[float, float]:
    """Lower and upper bounds on S = max_POVM sum_i Tr(rho_i M_i) for full-rank states.

    Lower: the POVM reached by the iteration M_i <- L^(-1/2) rho_i M_i rho_i L^(-1/2), L = sum_j rho_j M_j rho_j
    (Jezek, Rehacek, Fiurasek, Phys. Rev. A 65, 060301 (2002)).  Upper: Tr(Y) for Y = sym(sum_i rho_i M_i)
    shifted by a multiple of the identity until Y >= rho_i for all i (weak duality).
    """
    dim = states[0].shape[0]
    povm = [np.eye(dim, dtype=complex) / 3 for _ in states]
    for _ in range(iterations):
        lagrange = sum(rho @ m @ rho for rho, m in zip(states, povm, strict=True))
        vals, vecs = np.linalg.eigh(lagrange)
        inv_sqrt = (vecs / np.sqrt(vals)) @ vecs.conj().T
        povm = [inv_sqrt @ rho @ m @ rho @ inv_sqrt for rho, m in zip(states, povm, strict=True)]
    assert np.allclose(sum(povm), np.eye(dim), atol=1e-9)
    lower = sum(np.trace(rho @ m).real for rho, m in zip(states, povm, strict=True))
    y = sum(rho @ m for rho, m in zip(states, povm, strict=True))
    y = (y + y.conj().T) / 2
    shift = max(0.0, max(np.linalg.eigvalsh(rho - y)[-1] for rho in states))
    return lower, np.trace(y).real + dim * shift


def _helstrom_letters(states: list[np.ndarray]) -> list[np.ndarray]:
    """Q1 = P12, Q2 = P23, Q3 = 1 - P13 with P_ij the projector onto the positive part of rho_i - rho_j."""

    def positive_projector(x: np.ndarray) -> np.ndarray:
        vals, vecs = np.linalg.eigh(x)
        keep = vecs[:, vals > 0]
        return keep @ keep.conj().T

    dim = states[0].shape[0]
    return [
        positive_projector(states[0] - states[1]),
        positive_projector(states[1] - states[2]),
        np.eye(dim) - positive_projector(states[0] - states[2]),
    ]


def _evaluate_grams(grams: list[np.ndarray], letters: list[np.ndarray]) -> list[np.ndarray]:
    dim = letters[0].shape[0]
    ops = []
    for word in WEINER_WORDS:
        op = np.eye(dim, dtype=complex)
        for x in word:
            op = op @ letters[x]
        ops.append(op)
    stack = np.array(ops)
    return [np.einsum("ab,aji,bjk->ik", g, stack.conj(), stack) for g in grams]


@pytest.fixture(scope="module")
def float_grams(cert: dict) -> dict[str, list[np.ndarray]]:
    def to_float(raw: list) -> np.ndarray:
        return np.array([[float(Fraction(x[0])) + float(Fraction(x[1])) * math.sqrt(3.0) for x in row] for row in raw])

    a = cert["certificate_A"]
    return {"T": [to_float(m) for m in a["T"]], "S": [to_float(m) for m in a["S"]]}


def _trine_states(dim: int = 2) -> list[np.ndarray]:
    out = []
    for k in range(3):
        angle = 2 * math.pi * k / 3 / 2  # Bloch angle 0, 120, 240 degrees = half that in Hilbert space
        psi = np.zeros(dim, dtype=complex)
        psi[0], psi[1] = math.cos(angle), math.sin(angle)
        out.append(np.outer(psi, psi.conj()))
    return out


def test_numeric_beta_on_random_mixed_triples(float_grams: dict) -> None:
    rng = np.random.default_rng(20261129)
    largest = -math.inf
    for dim in (2, 3, 4):
        for _ in range(6):
            states = [_random_state(rng, dim, dim) for _ in range(3)]
            total = _trace_distance_sum(states)
            lower, upper = _success_bounds(states)
            assert lower <= upper + 1e-10 and upper - lower < 1e-6
            beta = total - lower  # within 1e-6 above the true value
            largest = max(largest, beta)
            assert beta <= BETA_TRINE + 1e-6

            # The certificate, evaluated at the Helstrom projectors of these states.
            letters = _helstrom_letters(states)
            taus = _evaluate_grams(float_grams["T"], letters)
            sigmas = _evaluate_grams(float_grams["S"], letters)
            assert np.allclose(sum(taus), np.eye(dim), atol=1e-10)
            assert all(np.linalg.eigvalsh((m + m.conj().T) / 2)[0] > -1e-10 for m in taus + sigmas)
            gained = sum(np.trace(rho @ tau).real for rho, tau in zip(states, taus, strict=True))
            slack = sum(np.trace(rho @ sigma).real for rho, sigma in zip(states, sigmas, strict=True))
            assert gained <= upper + 1e-9  # the certificate's POVM cannot beat the optimum
            assert abs(total - (BETA_TRINE + gained - slack)) < 1e-9  # T = sum mu + sum Tr(rho tau) - sum Tr(rho sigma)
            assert slack >= -1e-10 and total - gained <= BETA_TRINE + 1e-9
    assert largest < BETA_TRINE

    # Unnormalised positive operators (prior-weighted states): T - S <= mu * (sum of traces).
    for dim in (2, 3):
        for _ in range(3):
            weights = rng.uniform(0.2, 2.0, size=3)
            states = [w * _random_state(rng, dim, dim) for w in weights]
            total = _trace_distance_sum(states)
            lower, upper = _success_bounds(states)
            assert upper - lower < 1e-6
            assert total - lower <= (BETA_TRINE / 3) * weights.sum() + 1e-6
            letters = _helstrom_letters(states)
            taus = _evaluate_grams(float_grams["T"], letters)
            gained = sum(np.trace(rho @ tau).real for rho, tau in zip(states, taus, strict=True))
            assert total - gained <= (BETA_TRINE / 3) * weights.sum() + 1e-9


def test_numeric_beta_near_the_trine(float_grams: dict) -> None:
    rng = np.random.default_rng(63)
    # The trine itself, in dimension 2.
    states = _trine_states()
    total = _trace_distance_sum(states)
    lower, upper = _success_bounds(states, iterations=50)
    assert abs(total - 1.5 * math.sqrt(3.0)) < 1e-12 and abs(lower - 2) < 1e-9 and abs(upper - 2) < 1e-9
    assert abs((total - lower) - BETA_TRINE) < 1e-9
    letters = _helstrom_letters(states)
    taus = _evaluate_grams(float_grams["T"], letters)
    for rho, tau in zip(states, taus, strict=True):
        assert np.allclose(tau, 2 * rho / 3, atol=1e-10)
    # Noisy trines embedded in dimensions 2, 3, 4 stay below the bound.
    for dim in (2, 3, 4):
        for noise in (1e-3, 1e-2, 1e-1):
            base = _trine_states(dim)
            states = []
            for rho in base:
                mixed = (1 - noise) * rho + noise * _random_state(rng, dim, dim)
                states.append(mixed / np.trace(mixed).real)
            total = _trace_distance_sum(states)
            letters = _helstrom_letters(states)
            taus = _evaluate_grams(float_grams["T"], letters)
            sigmas = _evaluate_grams(float_grams["S"], letters)
            assert np.allclose(sum(taus), np.eye(dim), atol=1e-10)
            assert all(np.linalg.eigvalsh((m + m.conj().T) / 2)[0] > -1e-10 for m in taus + sigmas)
            gained = sum(np.trace(rho @ tau).real for rho, tau in zip(states, taus, strict=True))
            # beta = T - S <= T - (success of the certificate's POVM) <= trine value
            assert total - gained <= BETA_TRINE + 1e-9
            assert total - gained >= BETA_TRINE - 3.0 * noise - 1e-9


def test_numeric_operator_inequalities_on_random_projectors(float_grams: dict) -> None:
    """tau_i >= 0, sum_i tau_i = 1 and sigma_i >= 0 for arbitrary projectors, not only Helstrom ones."""
    rng = np.random.default_rng(3)
    objective = [(0, 2), (1, 0), (2, 1)]
    for dim in (2, 3, 4, 5):
        for _ in range(8):
            letters = []
            for _k in range(3):
                rank = int(rng.integers(0, dim + 1))
                g = rng.normal(size=(dim, rank)) + 1j * rng.normal(size=(dim, rank))
                basis = np.linalg.qr(g)[0] if rank else np.zeros((dim, 0))
                letters.append(basis @ basis.conj().T)
            taus = _evaluate_grams(float_grams["T"], letters)
            sigmas = _evaluate_grams(float_grams["S"], letters)
            assert np.allclose(sum(taus), np.eye(dim), atol=1e-10)
            assert all(np.linalg.eigvalsh((m + m.conj().T) / 2)[0] > -1e-10 for m in taus + sigmas)
            for i, (plus, minus) in enumerate(objective):
                expected = (BETA_TRINE / 3) * np.eye(dim) - (letters[plus] - letters[minus]) + taus[i]
                assert np.allclose(sigmas[i], expected, atol=1e-10)
                # Operator form of the theorem: c_i - tau_i <= mu.
                gap = letters[plus] - letters[minus] - taus[i]
                assert np.linalg.eigvalsh((gap + gap.conj().T) / 2)[-1] <= BETA_TRINE / 3 + 1e-10
