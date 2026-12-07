#!/usr/bin/env python3
"""Generate data/npa/weiner_4state_facets_exact.json: exact certificates for Weiner's four-state facets.

Targets (arXiv:2609.17920v1, Sections 3 and 7): the three classical facets of the four-state profile
polytope that quantum states can violate,

    gamma_2 = D(1234) + D(34) - D(134) - D(234),
    gamma_3 = D(124) + D(134) + D(234) - D(1234) - D(14) - D(24) - D(34) + 1,
    gamma_4 = D(1234) - sum_{|H|=3} D(H) + sum_{|H|=2} D(H) - 4.

See `qc_lab.weiner_four_state` for the proof scheme and the verifier.  The file holds, per facet:

gamma_2  ``exact``     the closed form `gamma2_closed_form` over Q(sqrt(2)): gamma_2 <= 6 - 4*sqrt(2);
         ``rational``  the same formulas at a rational c < sqrt(2) - 1 (a continued-fraction
                       convergent), mixed with weight 1e-13 with a positive definite certificate of a
                       trivial bound, so that every block is positive definite over Q;
         witnesses     mixed qutrit states with gamma_2 = 6 - 4*sqrt(2); qubit states with 1/4.
gamma_3  ``exact``     six Gram matrices over Q(sqrt(3)) on 13 words (seed data) and their images
                       under the cyclic relabelling of the states 1, 2, 3: gamma_3 <= 3*sqrt(3)/2 - 2;
         ``rational``  sqrt(3) replaced by a convergent, mixed with weight 1e-12 as above;
         witnesses     trine plus an orthogonal state; trine plus the maximally mixed qubit state.
gamma_4  ``rational_level_1`` / ``rational_level_2``  positive definite rational blocks (seed data) in
                       bases adapted to the symmetric group S4, built here;
         witness       the regular qubit tetrahedron.

Seed data (data/npa/weiner_4state_seed.json): the numerical entries of the gamma_3 matrices and of
the gamma_4 blocks.  They were found once with a floating-point interior-point solver followed by
exact rational linear algebra; neither is needed here.  This script only reads those numbers,
builds everything else with exact arithmetic, and checks the result with the verifier.

Usage:  uv run python scripts/generate_weiner_4state_certs.py [--check]
        --check regenerates in memory and fails if the committed file differs.
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

from qc_lab.npa_certificates import QuadSqrt2, QuadSqrt2Sqrt3, QuadSqrt3, poly_add, poly_scale
from qc_lab.weiner_four_state import (
    GAMMA2_QUANTUM_VALUE,
    GAMMA2_WORDS,
    GAMMA3_QUANTUM_VALUE,
    GAMMA3_QUBIT_WITNESS_VALUE,
    GAMMA4_TETRAHEDRON_VALUE,
    STATES,
    encode_number,
    encode_polynomial,
    facet_scheme,
    gamma2_closed_form,
    gamma2_rational_family,
    interior_certificate,
    squares_gram,
    term_key,
    verify_weiner_four_state_certificate,
)

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "data" / "npa" / "weiner_4state_facets_exact.json"
SEED = ROOT / "data" / "npa" / "weiner_4state_seed.json"

GAMMA2_INTERIOR_WEIGHT = Fraction(1, 10**13)
GAMMA3_INTERIOR_WEIGHT = Fraction(1, 10**12)
MIN_SQRT2_DENOMINATOR = 10**7
MIN_SQRT3_DENOMINATOR = 10**15
ONE = Fraction(1)
HALF = Fraction(1, 2)


# --------------------------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------------------------


def convergent(partial_quotients, min_denominator: int, below: bool | None = None, radicand: int = 0) -> Fraction:
    """First continued-fraction convergent p/q with q >= min_denominator (and, if asked, p/q < sqrt(radicand))."""
    p_prev, q_prev, p, q = 1, 0, next(partial_quotients), 1
    while q < min_denominator or (below is not None and (p * p < radicand * q * q) != below):
        a = next(partial_quotients)
        p_prev, q_prev, p, q = p, q, a * p + p_prev, a * q + q_prev
    return Fraction(p, q)


def sqrt2_quotients():
    yield 1
    while True:
        yield 2


def sqrt3_quotients():
    yield 1
    while True:
        yield 1
        yield 2


def encode_matrix(m: list[list[object]]) -> list[list[object]]:
    return [[encode_number(x) for x in row] for row in m]


def mix(a: list[list[object]], b: list[list[object]], weight: Fraction) -> list[list[object]]:
    """(1 - weight) * a + weight * b."""
    return [[(1 - weight) * x + weight * y for x, y in zip(ra, rb, strict=True)] for ra, rb in zip(a, b, strict=True)]


def words_basis(words: list[tuple[int, ...]]) -> list[list[int]]:
    return [list(w) for w in words]


# --------------------------------------------------------------------------------------------
# gamma_2
# --------------------------------------------------------------------------------------------


def gamma2_exact() -> dict:
    form = gamma2_closed_form()
    keys = facet_scheme("gamma_2").term_keys()
    return {
        "field": QuadSqrt2.NAME,
        "mu": [encode_number(x) for x in form["mu"]],
        "bound": encode_number(GAMMA2_QUANTUM_VALUE),
        "bound_decimal": GAMMA2_QUANTUM_VALUE.decimal(30),
        "bases": {"v": words_basis(GAMMA2_WORDS)},
        "gram": {key: {"basis": "v", "matrix": encode_matrix(squares_gram(form["squares"][key], GAMMA2_WORDS))} for key in keys},
        "terms": {key: [{"gram": key}] for key in keys},
        "squares": {
            key: [{"weight": encode_number(w), "element": encode_polynomial(e)} for w, e in form["squares"][key]] for key in keys
        },
    }


def gamma2_rational() -> dict:
    scheme = facet_scheme("gamma_2")
    root = convergent(sqrt2_quotients(), MIN_SQRT2_DENOMINATOR, below=True, radicand=2)
    c = root - 1
    family = gamma2_rational_family(c)
    interior = interior_certificate(scheme, GAMMA2_WORDS)
    eps = GAMMA2_INTERIOR_WEIGHT
    keys = scheme.term_keys()
    mus = [(1 - eps) * family["mu"][k] + eps * interior["mu"][i] for k, i in enumerate(STATES)]
    bound = sum(mus, Fraction(scheme.constant))
    excess = QuadSqrt2(bound) - GAMMA2_QUANTUM_VALUE
    assert 0 < excess <= Fraction(1, 10**12)
    return {
        "field": "Q",
        "parameter_c": str(c),
        "sqrt2_stand_in": str(root),
        "interior_weight": str(eps),
        "mu": [str(x) for x in mus],
        "bound": str(bound),
        "bound_decimal": QuadSqrt2(bound).decimal(30),
        "excess_over_exact_value_decimal": excess.decimal(30),
        "bases": {"v": words_basis(GAMMA2_WORDS)},
        "gram": {
            key: {"basis": "v", "matrix": encode_matrix(mix(squares_gram(family["squares"][key], GAMMA2_WORDS), interior["gram"][key], eps))}
            for key in keys
        },
        "terms": {key: [{"gram": key}] for key in keys},
    }


def real_operator(m: list[list[object]]) -> list[list[object]]:
    return encode_matrix(m)


def gamma2_qutrit_witness() -> dict:
    """rho_1 = |0><0|, rho_2 = |1><1|, rho_{3,4} = p |+-><+-| + (1 - p) |2><2| with p = 2 - sqrt(2)."""
    q = QuadSqrt2
    zero, one, r = q(0), q(1), q(0, 1)
    p = 2 - r
    c = r - 1  # sqrt(2) - 1 = 1 - p

    def diag(*entries: object) -> list[list[object]]:
        return [[entries[i] if i == j else zero for j in range(3)] for i in range(3)]

    def block(a: object, b: object, d: object, tail: object) -> list[list[object]]:
        return [[a, b, zero], [b, d, zero], [zero, zero, tail]]

    rho = {
        1: diag(one, zero, zero),
        2: diag(zero, one, zero),
        3: block(p / 2, p / 2, p / 2, 1 - p),
        4: block(p / 2, -p / 2, p / 2, 1 - p),
    }
    half = q(HALF)
    cc = c * c
    subsets = {
        "1234": {
            "povm": {1: diag(one, zero, zero), 2: diag(zero, one, zero), 3: diag(zero, zero, one), 4: diag(zero, zero, zero)},
            "dual": diag(one, one, 1 - p),
        },
        "34": {
            "povm": {3: block(half, half, half, one), 4: block(half, -half, half, zero)},
            "dual": diag(p, p, 1 - p),
        },
        "134": {
            "povm": {1: diag(2 * c, zero, zero), 3: block(cc / 2, c / 2, half, half), 4: block(cc / 2, -c / 2, half, half)},
            "dual": diag(one, c, c),
        },
        "234": {
            "povm": {2: diag(zero, 2 * c, zero), 3: block(half, c / 2, cc / 2, half), 4: block(half, -c / 2, cc / 2, half)},
            "dual": diag(c, one, c),
        },
    }
    return {
        "description": "rho_1 = |0><0|, rho_2 = |1><1|, rho_3 = p |+><+| + (1 - p) |2><2|, rho_4 = p |-><-| + (1 - p) |2><2| "
        "with p = 2 - sqrt(2) and |+-> = (|0> +- |1>)/sqrt(2).",
        "field": q.NAME,
        "dimension": 3,
        "states": [real_operator(rho[i]) for i in STATES],
        "subsets": {
            label: {"povm": {str(i): real_operator(m) for i, m in entry["povm"].items()}, "dual": real_operator(entry["dual"])}
            for label, entry in subsets.items()
        },
        "value": encode_number(GAMMA2_QUANTUM_VALUE),
    }


# --------------------------------------------------------------------------------------------
# Qubit witnesses from Bloch vectors
# --------------------------------------------------------------------------------------------


def qubit_operator(t: object, v: list[object]) -> object:
    """(t*1 + v.sigma)/2 with v = (x, y, z); real symmetric when y = 0, else {"re": ..., "im": ...}."""
    x, y, z = v
    re = [[(t + z) / 2, x / 2], [x / 2, (t - z) / 2]]
    if y == 0:
        return encode_matrix(re)
    zero = y - y
    return {"re": encode_matrix(re), "im": encode_matrix([[zero, -y / 2], [y / 2, zero]])}


def qubit_witness(field: type, bloch: dict[int, list[object]], balls: dict[str, tuple[list[object], object, dict[int, object]]], force_complex: bool) -> dict:
    """Witness data for qubit states with Bloch vectors ``bloch``.

    ``balls[H] = (b, R, weights)``: the ball of centre b and radius R contains the Bloch vectors of
    H, and b = sum_i weights[i] * r_i over states at distance exactly R (weights sum to 1).  Then
    Y = ((1 + R) + b.sigma)/2 dominates every rho_i, the operators M_i = weights[i] * (1 + m_i.sigma)
    with m_i = (r_i - b)/R form a measurement, and both give D(H) = 1 + R.
    """
    zero, one = field(0), field(1)

    def op(t: object, v: list[object]) -> object:
        out = qubit_operator(t, v)
        if force_complex and not isinstance(out, dict):
            return {"re": out, "im": encode_matrix([[zero, zero], [zero, zero]])}
        return out

    subsets = {}
    for label, (centre, radius, weights) in balls.items():
        povm = {}
        for ch in label:
            i = int(ch)
            w = field.coerce(weights.get(i, 0))
            m = [(bloch[i][k] - centre[k]) / radius for k in range(3)]
            povm[ch] = op(2 * w * one, [2 * w * x for x in m])
        subsets[label] = {"povm": povm, "dual": op(one + radius, centre)}
    return {"field": field.NAME, "dimension": 2, "states": [op(one, bloch[i]) for i in STATES], "subsets": subsets}


def gamma2_qubit_witness() -> dict:
    """Bloch vectors (0,0,1), (0,0,-1), (1/2,0,0), (-1/2,0,0): the example of the paper with a = 1/2, in a real plane."""
    f = Fraction
    bloch = {1: [f(0), f(0), f(1)], 2: [f(0), f(0), f(-1)], 3: [HALF, f(0), f(0)], 4: [-HALF, f(0), f(0)]}
    origin = [f(0), f(0), f(0)]
    balls = {
        "1234": (origin, f(1), {1: HALF, 2: HALF}),
        "34": (origin, HALF, {3: HALF, 4: HALF}),
        "134": ([f(0), f(0), f(3, 8)], f(5, 8), {1: f(3, 8), 3: f(5, 16), 4: f(5, 16)}),
        "234": ([f(0), f(0), f(-3, 8)], f(5, 8), {2: f(3, 8), 3: f(5, 16), 4: f(5, 16)}),
    }

    class Rational:
        NAME = "Q"

        def __new__(cls, value: object) -> Fraction:
            return Fraction(value)

        @staticmethod
        def coerce(value: object) -> Fraction:
            return Fraction(value)

    out = qubit_witness(Rational, bloch, balls, force_complex=False)
    out["description"] = "Qubit states with Bloch vectors (x, y, z) = (0,0,1), (0,0,-1), (1/2,0,0), (-1/2,0,0)."
    out["value"] = "1/4"
    return out


def trine_bloch() -> dict[int, list[QuadSqrt3]]:
    q = QuadSqrt3
    r = q(0, 1)
    return {1: [q(0), q(0), q(1)], 2: [r / 2, q(0), q(-HALF)], 3: [-r / 2, q(0), q(-HALF)]}


def gamma3_qubit_witness() -> dict:
    """The qubit trine (Bloch angles 0, 120, 240 degrees in the x-z plane) and the maximally mixed state."""
    q = QuadSqrt3
    r = q(0, 1)
    bloch = trine_bloch()
    bloch[4] = [q(0), q(0), q(0)]
    origin = [q(0), q(0), q(0)]
    third = Fraction(1, 3)
    balls = {"1234": (origin, q(1), {1: third, 2: third, 3: third})}
    for i, j in ((1, 2), (1, 3), (2, 3)):
        midpoint = [(bloch[i][k] + bloch[j][k]) / 2 for k in range(3)]
        balls[f"{i}{j}4"] = (midpoint, r / 2, {i: HALF, j: HALF})
    for i in (1, 2, 3):
        balls[f"{i}4"] = ([x / 2 for x in bloch[i]], q(HALF), {i: HALF, 4: HALF})
    out = qubit_witness(q, bloch, balls, force_complex=False)
    out["description"] = "Qubit trine with Bloch angles 0, 120, 240 degrees in the x-z plane; the fourth state is the maximally mixed state."
    out["value"] = encode_number(GAMMA3_QUBIT_WITNESS_VALUE)
    return out


def gamma4_tetrahedron_witness() -> dict:
    """Pure qubit states with Bloch vectors (1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1), each divided by sqrt(3)."""
    k, k2 = QuadSqrt2Sqrt3, QuadSqrt2
    inv_root3 = k(k2(0), k2(Fraction(1, 3)))  # 1/sqrt(3)
    signs = {1: (1, 1, 1), 2: (1, -1, -1), 3: (-1, 1, -1), 4: (-1, -1, 1)}
    bloch = {i: [inv_root3 * s for s in signs[i]] for i in STATES}
    origin = [k(0), k(0), k(0)]
    quarter, third = Fraction(1, 4), Fraction(1, 3)
    balls = {"1234": (origin, k(1), {i: quarter for i in STATES})}
    pair_radius = k(k2(0), k2(0, Fraction(1, 3)))  # sqrt(6)/3
    triple_radius = k(k2(0, Fraction(2, 3)))  # 2*sqrt(2)/3
    for a in STATES:
        for b in STATES:
            if a < b:
                balls[f"{a}{b}"] = ([(bloch[a][n] + bloch[b][n]) / 2 for n in range(3)], pair_radius, {a: HALF, b: HALF})
    for missing in STATES:
        triple = [i for i in STATES if i != missing]
        centre = [(bloch[triple[0]][n] + bloch[triple[1]][n] + bloch[triple[2]][n]) / 3 for n in range(3)]
        balls["".join(str(i) for i in triple)] = (centre, triple_radius, {i: third for i in triple})
    out = qubit_witness(k, bloch, balls, force_complex=True)
    out["description"] = "Regular tetrahedron: pure qubit states with Bloch vectors (1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1), each divided by sqrt(3)."
    out["value"] = encode_number(GAMMA4_TETRAHEDRON_VALUE)
    return out


# --------------------------------------------------------------------------------------------
# gamma_3
# --------------------------------------------------------------------------------------------

#: The cyclic relabelling 1 -> 2 -> 3 -> 1 of the states: A1 -> C2, A2 -> C3, B1 -> A2, B3 -> A1, C2 -> B3, C3 -> B1.
GAMMA3_ROTATION = [4, 5, 1, 0, 3, 2]
GAMMA3_REPRESENTATIVES = {"N1": ((1, 2, 3, 4), 1), "N4": ((1, 2, 3, 4), 4), "R1": ((1, 4), 1), "R1p": ((1, 4), 4), "S1": ("S", 1), "S4": ("S", 4)}


def gamma3_words() -> list[tuple[int, ...]]:
    """1, the six letters, and the six products of the two projectors that announce the same state."""
    alg = facet_scheme("gamma_3").algebra
    same_state = {1: ("A1", "B1"), 2: ("A2", "C2"), 3: ("B3", "C3")}
    products = []
    for x, y in same_state.values():
        products += [(alg.index[x], alg.index[y]), (alg.index[y], alg.index[x])]
    return alg.words(1) + sorted(products)


def gamma3_terms() -> dict:
    terms = {}
    for power, shift in enumerate((0, 1, 2)):
        chain = ["rot"] * power

        def summand(name: str, chain: list[str] = chain) -> list[dict]:
            return [{"gram": name, "map": list(chain)}] if chain else [{"gram": name}]

        state = shift + 1  # the image of state 1 under the rotation applied `power` times
        terms[term_key((1, 2, 3, 4), state)] = summand("N1")
        terms[term_key((state, 4), state)] = summand("R1")
        terms[term_key((state, 4), 4)] = summand("R1p")
        terms[term_key("S", state)] = summand("S1")
    terms[term_key((1, 2, 3, 4), 4)] = [{"gram": "N4"}]
    terms[term_key("S", 4)] = [{"gram": "S4"}]
    return terms


def gamma3_frame() -> dict:
    return {
        "bases": {"v": words_basis(gamma3_words())},
        "automorphisms": {"rot": [encode_polynomial({(GAMMA3_ROTATION[x],): ONE}) for x in range(6)]},
        "terms": gamma3_terms(),
    }


def gamma3_exact(seed: dict) -> dict:
    mu = QuadSqrt3(Fraction(-2, 3), HALF)
    return {
        "field": QuadSqrt3.NAME,
        "mu": [mu.to_json()] * 3 + [QuadSqrt3(-1).to_json()],
        "bound": encode_number(GAMMA3_QUANTUM_VALUE),
        "bound_decimal": GAMMA3_QUANTUM_VALUE.decimal(30),
        "gram": {name: {"basis": "v", "matrix": seed[name]} for name in GAMMA3_REPRESENTATIVES},
        **gamma3_frame(),
    }


def gamma3_rational(exact: dict) -> dict:
    scheme = facet_scheme("gamma_3")
    words = gamma3_words()
    root = convergent(sqrt3_quotients(), MIN_SQRT3_DENOMINATOR)
    eps = GAMMA3_INTERIOR_WEIGHT
    interior = interior_certificate(scheme, words)
    grams = {}
    for name, (h, i) in GAMMA3_REPRESENTATIVES.items():
        specialised = [[QuadSqrt3.from_json(x).specialize(root) for x in row] for row in exact["gram"][name]["matrix"]]
        grams[name] = {"basis": "v", "matrix": encode_matrix(mix(specialised, interior["gram"][term_key(h, i)], eps))}
    mus = [(1 - eps) * QuadSqrt3.from_json(x).specialize(root) + eps * interior["mu"][i] for x, i in zip(exact["mu"], STATES, strict=True)]
    bound = sum(mus, Fraction(scheme.constant))
    excess = QuadSqrt3(bound) - GAMMA3_QUANTUM_VALUE
    assert 0 < excess <= Fraction(1, 10**10)
    return {
        "field": "Q",
        "sqrt3_stand_in": str(root),
        "interior_weight": str(eps),
        "mu": [str(x) for x in mus],
        "bound": str(bound),
        "bound_decimal": QuadSqrt3(bound).decimal(30),
        "excess_over_exact_value_decimal": excess.decimal(30),
        "gram": grams,
        **gamma3_frame(),
    }


def gamma3_qutrit_witness() -> dict:
    """The trine in span{|0>, |1>} and rho_4 = |2><2|."""
    q = QuadSqrt3
    r = q(0, 1)
    zero, one = q(0), q(1)
    bloch = trine_bloch()

    def embed(t: object, v: list[object], tail: object) -> list[list[object]]:
        x, _, z = v
        return [[(t + z) / 2, x / 2, zero], [x / 2, (t - z) / 2, zero], [zero, zero, tail]]

    origin = [zero, zero, zero]
    rho = {i: embed(one, bloch[i], zero) for i in (1, 2, 3)}
    rho[4] = embed(zero, origin, one)
    subsets = {
        "1234": {
            "povm": {**{i: embed(q(Fraction(2, 3)), [x * Fraction(2, 3) for x in bloch[i]], zero) for i in (1, 2, 3)}, 4: rho[4]},
            "dual": embed(q(2), origin, one),
        }
    }
    for i, j in ((1, 2), (1, 3), (2, 3)):
        direction = [(bloch[i][k] - bloch[j][k]) / r for k in range(3)]  # unit vector, |r_i - r_j| = sqrt(3)
        mean = [(bloch[i][k] + bloch[j][k]) / 2 for k in range(3)]
        subsets[f"{i}{j}4"] = {
            "povm": {i: embed(one, direction, zero), j: embed(one, [-x for x in direction], zero), 4: rho[4]},
            "dual": embed(one + r / 2, mean, one),
        }
    for i in (1, 2, 3):
        subsets[f"{i}4"] = {"povm": {i: embed(q(2), origin, zero), 4: rho[4]}, "dual": embed(one, bloch[i], one)}
    return {
        "description": "rho_1, rho_2, rho_3: the trine in span{|0>, |1>} (Bloch angles 0, 120, 240 degrees in the x-z plane); rho_4 = |2><2|.",
        "field": q.NAME,
        "dimension": 3,
        "states": [real_operator(rho[i]) for i in STATES],
        "subsets": {
            label: {"povm": {str(i): real_operator(m) for i, m in entry["povm"].items()}, "dual": real_operator(entry["dual"])}
            for label, entry in subsets.items()
        },
        "value": encode_number(GAMMA3_QUANTUM_VALUE),
    }


# --------------------------------------------------------------------------------------------
# gamma_4: bases adapted to S4
# --------------------------------------------------------------------------------------------

PAIRS = [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
#: Generators of S4 as maps i -> image.
GAMMA4_GENERATORS = {"t12": {1: 2, 2: 1, 3: 3, 4: 4}, "c1234": {1: 2, 2: 3, 3: 4, 4: 1}}


class Gamma4Frame:
    """Bases, automorphisms and terms of a gamma_4 certificate on an S4-invariant set of polynomials.

    Elements: P_1, ..., P_4 (P_4 = 1 - P_1 - P_2 - P_3), the reflections U_ij = 2 Q_ij - 1 (U_ji = -U_ij)
    and products, selected by ``types``:
      "P" the four P_i;  "U" the six U_ij (i < j);
      "b" U_jk P_i with i outside {j, k};  "C" U_e U_f for edges e, f that share one vertex.
    S4 permutes these elements up to sign.  tau^{123}_1 is invariant under the transposition (2 3)
    and splits into an even and an odd block; sigma_1 is invariant under the permutations of
    {2, 3, 4} and splits into a trivial block, a sign block, and the three images under the cyclic
    group of one block on vectors of the two-dimensional representation fixed by (2 3).
    """

    def __init__(self, types: str) -> None:
        self.scheme = facet_scheme("gamma_4")
        alg = self.alg = self.scheme.algebra
        self.p = {i: alg.letter(f"P{i}") for i in (1, 2, 3)}
        self.p[4] = alg.last_outcome("P1")
        self.u = {}
        for i, j in PAIRS:
            self.u[(i, j)] = poly_add(poly_scale(alg.letter(f"Q{i}{j}"), 2), {(): ONE}, -1)
            self.u[(j, i)] = poly_scale(self.u[(i, j)], -1)
        self.elements = self._elements(types)
        self.size = len(self.elements)
        self.chains = self._chains()
        positive = {tuple(sorted(p.items())): k for k, p in enumerate(self.elements)}
        negative = {tuple(sorted(poly_scale(p, -1).items())): k for k, p in enumerate(self.elements)}
        self.action = {}
        for g in self.chains:
            images = self.images(dict(zip(STATES, g, strict=True)))
            row = []
            for p in self.elements:
                key = tuple(sorted(alg.substitute(p, images).items()))
                row.append((positive[key], 1) if key in positive else (negative[key], -1))
            self.action[g] = row
        self._blocks()

    def _elements(self, types: str) -> list[dict]:
        alg, out = self.alg, []
        if "P" in types:
            out += [self.p[i] for i in STATES]
        if "U" in types:
            out += [self.u[e] for e in PAIRS]
        if "b" in types:
            out += [alg.poly_mul(self.u[e], self.p[i]) for i in STATES for e in PAIRS if i not in e]
        if "C" in types:
            out += [alg.poly_mul(self.u[e], self.u[f]) for e in PAIRS for f in PAIRS if len(set(e) & set(f)) == 1]
        return out

    def images(self, perm: dict[int, int]) -> list[dict]:
        """Letter images of the automorphism induced by a permutation of the states."""
        alg = self.alg
        out = [self.p[perm[1]], self.p[perm[2]], self.p[perm[3]]]
        for i, j in PAIRS:
            a, b = perm[i], perm[j]
            out.append(alg.letter(f"Q{a}{b}") if a < b else alg.last_outcome(f"Q{b}{a}"))
        return out

    @staticmethod
    def _chains() -> dict[tuple[int, ...], tuple[str, ...]]:
        """Every permutation g (as the tuple of images of 1..4) as a word in the generators, applied in order."""
        identity = (1, 2, 3, 4)
        chains = {identity: ()}
        frontier = [identity]
        while frontier:
            following = []
            for g in frontier:
                for name, gen in GAMMA4_GENERATORS.items():
                    h = tuple(gen[g[i - 1]] for i in STATES)
                    if h not in chains:
                        chains[h] = chains[g] + (name,)
                        following.append(h)
            frontier = following
        return chains

    def _apply(self, g: tuple[int, ...], vec: dict[int, Fraction]) -> dict[int, Fraction]:
        out: dict[int, Fraction] = {}
        for k, c in vec.items():
            image, sign = self.action[g][k]
            out[image] = out.get(image, 0) + sign * c
        return {k: c for k, c in out.items() if c != 0}

    @staticmethod
    def _add(u: dict, v: dict, scale: int = 1) -> dict:
        out = dict(u)
        for k, c in v.items():
            out[k] = out.get(k, 0) + scale * c
        return {k: c for k, c in out.items() if c != 0}

    @staticmethod
    def _independent(vectors: list[dict]) -> list[dict]:
        """Greedy maximal linearly independent sublist (exact elimination)."""
        rows: list[tuple[int, dict]] = []
        chosen = []
        for vec in vectors:
            v = dict(vec)
            for pivot, row in rows:
                if pivot in v:
                    c = v[pivot] / row[pivot]
                    for k, x in row.items():
                        v[k] = v.get(k, 0) - c * x
                        if v[k] == 0:
                            del v[k]
            if v:
                rows.append((min(v), v))
                chosen.append(vec)
        return chosen

    @staticmethod
    def _primitive(vec: dict) -> dict:
        """The integer multiple with coprime entries and positive leading entry."""
        den = 1
        for c in vec.values():
            den = lcm(den, Fraction(c).denominator)
        ints = {k: int(Fraction(c) * den) for k, c in vec.items()}
        common = 0
        for c in ints.values():
            common = gcd(common, abs(c))
        sign = 1 if ints[min(ints)] > 0 else -1
        return {k: Fraction(sign * c // common) for k, c in ints.items()}

    def _polynomial(self, vec: dict) -> dict:
        out: dict = {}
        for k, c in self._primitive(vec).items():
            out = poly_add(out, self.elements[k], c)
        return out

    def _blocks(self) -> None:
        units = [{k: ONE} for k in range(self.size)]
        swap23, rot, rot2 = (1, 3, 2, 4), (1, 3, 4, 2), (1, 4, 2, 3)
        stabiliser = [g for g in self.chains if g[0] == 1]

        def parity(g: tuple[int, ...]) -> int:
            return -1 if sum(1 for a in range(4) for b in range(a + 1, 4) if g[a] > g[b]) % 2 else 1

        even = [self._add(u, self._apply(swap23, u)) for u in units]
        odd = [self._add(u, self._apply(swap23, u), -1) for u in units]
        trivial, sign, standard = [], [], []
        for u in units:
            total_t: dict = {}
            total_s: dict = {}
            for g in stabiliser:
                image = self._apply(g, u)
                total_t = self._add(total_t, image)
                total_s = self._add(total_s, image, parity(g))
            trivial.append(total_t)
            sign.append(total_s)
            w = self._add(u, self._apply(swap23, u))
            standard.append(self._add(self._add(self._add(w, w), self._apply(rot, w), -1), self._apply(rot2, w), -1))
        families = {"M_even": even, "M_odd": odd, "S_triv": trivial, "S_sign": sign, "S_std": standard}
        self.bases = {}
        for name, vectors in families.items():
            chosen = self._independent([v for v in vectors if v])
            if chosen:
                self.bases[name] = [self._polynomial(v) for v in chosen]
        sizes = {name: len(b) for name, b in self.bases.items()}
        assert sizes.get("M_even", 0) + sizes.get("M_odd", 0) == self.size
        assert sizes.get("S_triv", 0) + sizes.get("S_sign", 0) + 2 * sizes.get("S_std", 0) == self.size
        m_blocks = [(name, ()) for name in ("M_even", "M_odd") if name in self.bases]
        s_blocks = [(name, ()) for name in ("S_triv", "S_sign") if name in self.bases]
        if "S_std" in self.bases:
            s_blocks += [("S_std", ()), ("S_std", self.chains[rot]), ("S_std", self.chains[rot2])]
        self.terms: dict[str, list[dict]] = {}
        for g, chain in self.chains.items():
            triple = tuple(sorted(g[x - 1] for x in (1, 2, 3)))
            for key, blocks in ((term_key(triple, g[0]), m_blocks), (term_key("S", g[0]), s_blocks)):
                if key not in self.terms:
                    self.terms[key] = [
                        {"gram": name, "map": list(first + chain)} if first + chain else {"gram": name} for name, first in blocks
                    ]

    def frame(self) -> dict:
        def encode_basis_element(p: dict) -> list:
            if len(p) == 1:
                ((w, c),) = p.items()
                if c == 1:
                    return list(w)
            return encode_polynomial(p)

        return {
            "bases": {name: [encode_basis_element(p) for p in basis] for name, basis in self.bases.items()},
            "automorphisms": {name: [encode_polynomial(p) for p in self.images(gen)] for name, gen in GAMMA4_GENERATORS.items()},
            "terms": {key: self.terms[key] for key in self.scheme.term_keys()},
        }


def gamma4_rational(seed: dict) -> dict:
    frame = Gamma4Frame(seed["types"])
    bound = Fraction(seed["bound"])
    mu = (bound + 4) / 4
    data = frame.frame()
    return {
        "field": "Q",
        "element_types": seed["types"],
        "basis_size": frame.size,
        "mu": [str(mu)] * 4,
        "bound": str(bound),
        "bound_decimal": QuadSqrt2(bound).decimal(12),
        "bases": data["bases"],
        "gram": {name: {"basis": name, "matrix": seed["blocks"][name]} for name in data["bases"]},
        "automorphisms": data["automorphisms"],
        "terms": data["terms"],
    }


# --------------------------------------------------------------------------------------------
# The file
# --------------------------------------------------------------------------------------------


def describe(name: str) -> dict:
    scheme = facet_scheme(name)
    return {
        "functional": scheme.formula,
        "letters": list(scheme.algebra.letters),
        "measurements": [list(m) for m in scheme.algebra.measurements],
        "positive_sets": ["".join(str(i) for i in h) for h in scheme.positive],
        "negative_sets": ["".join(str(i) for i in h) for h in scheme.negative],
        "constant": scheme.constant,
    }


def build(seed: dict) -> dict:
    g3_exact = gamma3_exact(seed["gamma_3_exact"])
    return {
        "title": "Exact sum-of-squares certificates for the four-state classical facets of the discrimination-profile polytope",
        "source": "arXiv:2609.17920v1, Sections 3 and 7",
        "statement": "For four quantum states in any dimension: gamma_2 <= 6 - 4*sqrt(2) and gamma_3 <= 3*sqrt(3)/2 - 2, both attained "
        "by qutrit states; 2*sqrt(6) - 8*sqrt(2)/3 <= sup gamma_4 <= 99/80.",
        "scheme": "Phi = sum_{H in Pos} D(H) - sum_{H in Neg} D(H) + const. Letters are the projectors of one projective measurement per "
        "positive set and A_i is the sum of those announcing state i. If tau^H_i (H in Neg, i in H) and sigma_i are sums of "
        "hermitian squares with sum_{i in H} tau^H_i = 1 and sigma_i = mu_i - A_i + sum_{H ni i} tau^H_i, then Phi <= const + sum_i mu_i.",
        "encoding": "A word is a list of letter indices (positions in 'letters'). A polynomial is a list of [word, coefficient] pairs. "
        "A rational is a string 'p/q'. An element a + b*sqrt(d) of Q(sqrt(d)) is the pair [a, b]; an element of Q(sqrt(2), sqrt(3)) "
        "is the pair [a, b] of elements of Q(sqrt(2)), meaning a + b*sqrt(3). A basis element is a word or a polynomial. "
        "A term is the sum of its summands; a summand is u^* G u for the block G on its basis u, followed by the listed automorphisms "
        "(letter -> polynomial) in order. Witness operators are real symmetric matrices, or {'re': A, 'im': B} for A + iB.",
        "gamma_2": {
            **describe("gamma_2"),
            "exact": gamma2_exact(),
            "rational": gamma2_rational(),
            "witnesses": {"qutrit": gamma2_qutrit_witness(), "qubit": gamma2_qubit_witness()},
        },
        "gamma_3": {
            **describe("gamma_3"),
            "exact": g3_exact,
            "rational": gamma3_rational(g3_exact),
            "witnesses": {"qutrit": gamma3_qutrit_witness(), "qubit": gamma3_qubit_witness()},
        },
        "gamma_4": {
            **describe("gamma_4"),
            "rational_level_1": gamma4_rational(seed["gamma_4_level_1"]),
            "rational_level_2": gamma4_rational(seed["gamma_4_level_2"]),
            "witnesses": {"tetrahedron": gamma4_tetrahedron_witness()},
        },
    }


def _flat(obj: object) -> bool:
    return not isinstance(obj, (dict, list)) or (isinstance(obj, list) and all(not isinstance(x, (dict, list)) for x in obj))


def _row(obj: object) -> bool:
    """A list of numbers: rational strings, or (nested) coordinate lists without dicts."""
    if not isinstance(obj, list):
        return False
    return all(isinstance(x, (str, int)) or (isinstance(x, list) and len(x) <= 2 and _row(x)) for x in obj)


def dumps(obj: object, level: int = 0) -> str:
    """JSON with one matrix row, word list or polynomial term per line, so the file stays reviewable."""
    pad, inner = "  " * level, "  " * (level + 1)
    if isinstance(obj, dict):
        body = ",\n".join(f"{inner}{json.dumps(k)}: {dumps(v, level + 1)}" for k, v in obj.items())
        return "{\n" + body + "\n" + pad + "}"
    if isinstance(obj, list) and obj and not _flat(obj) and not _row(obj) and not all(_flat(x) for x in obj):
        return "[\n" + ",\n".join(inner + dumps(x, level + 1) for x in obj) + "\n" + pad + "]"
    return json.dumps(obj)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="fail if the committed file is not reproduced")
    args = parser.parse_args()

    cert = build(json.loads(SEED.read_text()))
    report = verify_weiner_four_state_certificate(cert)
    if not report["valid"]:
        print("certificate does NOT verify:", report["errors"], file=sys.stderr)
        for name in ("gamma_2", "gamma_3", "gamma_4"):
            print(name, {k: (v.get("valid") if isinstance(v, dict) else v) for k, v in report[name].items()}, file=sys.stderr)
        return 1
    text = dumps(cert) + "\n"
    if json.loads(text) != json.loads(json.dumps(cert)):
        print("serialisation round trip failed", file=sys.stderr)
        return 1
    if args.check:
        if not OUTPUT.exists() or OUTPUT.read_text() != text:
            print(f"{OUTPUT} is not reproduced by this script", file=sys.stderr)
            return 1
        print(f"{OUTPUT.name} reproduced byte for byte")
    else:
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        OUTPUT.write_text(text)
        print(f"wrote {OUTPUT} ({len(text)} bytes)")

    g2, g3, g4 = report["gamma_2"], report["gamma_3"], report["gamma_4"]
    print(f"gamma_2: exact bound {g2['exact']['bound']} = {g2['exact']['bound'].decimal(15)}, ranks {sorted(g2['exact']['ranks'].values())}; "
          f"rational excess {g2['rational']['excess'].decimal(18)}; witnesses {[str(w['value']) for w in g2['witnesses'].values()]}")
    print(f"gamma_3: exact bound {g3['exact']['bound']} = {g3['exact']['bound'].decimal(15)}, ranks {g3['exact']['ranks']}; "
          f"rational excess {g3['rational']['excess'].decimal(18)}; witnesses {[str(w['value']) for w in g3['witnesses'].values()]}")
    lower, upper = g4["bracket"]
    print(f"gamma_4: bounds {[str(b) for b in g4['bounds'].values()]}, block sizes {g4['rational_level_2']['basis_sizes']}; "
          f"tetrahedron {lower} = {lower.decimal(12)}; bracket [{lower.decimal(9)}, {upper}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
