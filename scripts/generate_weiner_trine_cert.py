#!/usr/bin/env python3
"""Generate data/npa/weiner_trine_conj63_exact.json: exact certificates for Weiner's trine bound.

Target (arXiv:2609.17920v1, Conjecture 6.3): for every triple of density operators,
beta = T - S <= 3*sqrt(3)/2 - 2.  See `qc_lab.npa_certificates` for the proof scheme.

The file holds three parts, all produced here with exact arithmetic and no solver:

A. Zero-slack certificate over Q(sqrt(3)) in the letters (Q1, Q2, Q3) = (P12, P23, 1 - P13),
   assembled from the closed form `qc_lab.npa_certificates.weiner_trine_closed_form`.
B. A certificate over Q alone in the letters (P12, P13, P23) with the unshifted objective.
   Every entry a + b*sqrt(3) of A is a linear form in sqrt(3), and the certificate identities are
   linear with rational coefficients, so they survive replacing sqrt(3) by any rational number;
   a continued-fraction convergent is used.  That costs positivity on the kernels of the Gram
   matrices, which is restored by mixing in, with weight 1e-12, an explicit positive definite
   certificate of the trivial bound beta <= 3.  The result is rewritten in the Helstrom letters.
C. The qubit trine, with projectors and a dual operator, as an exact lower-bound witness.

Usage:  uv run python scripts/generate_weiner_trine_cert.py [--check]
        --check regenerates in memory and fails if the committed file differs.
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

from qc_lab.npa_certificates import (
    SQRT3,
    TRINE_BOUND,
    WEINER_LETTERS,
    WEINER_WORDS,
    QuadSqrt3,
    build_weiner_trine_certificate_a,
    gram_polynomial,
    polynomial_coefficients,
    substitute,
    symmetric_letters_in_helstrom_letters,
    verify_weiner_trine_exact_certificate,
)

OUTPUT = Path(__file__).resolve().parents[1] / "data" / "npa" / "weiner_trine_conj63_exact.json"
SIZE = len(WEINER_WORDS)
INDEX = {w: i for i, w in enumerate(WEINER_WORDS)}
INTERIOR_WEIGHT = Fraction(1, 10**12)
MIN_CONVERGENT_DENOMINATOR = 10**15


def sqrt3_convergent(min_denominator: int) -> Fraction:
    """First convergent p/q of sqrt(3) = [1; 1, 2, 1, 2, ...] with q >= min_denominator."""
    p_prev, q_prev, p, q = 1, 0, 1, 1
    k = 1
    while q < min_denominator:
        a = 1 if k % 2 else 2
        p_prev, q_prev, p, q = p, q, a * p + p_prev, a * q + q_prev
        k += 1
    assert abs(p * p - 3 * q * q) <= 2, "not a convergent of sqrt(3)"
    return Fraction(p, q)


def unit(word: tuple[int, ...]) -> list[Fraction]:
    vec = [Fraction(0)] * SIZE
    vec[INDEX[word]] = Fraction(1)
    return vec


def sub(u: list[Fraction], v: list[Fraction]) -> list[Fraction]:
    return [x - y for x, y in zip(u, v, strict=True)]


def outer_sum(vectors: list[list[Fraction]], scale: Fraction = Fraction(1)) -> list[list[Fraction]]:
    gram = [[Fraction(0)] * SIZE for _ in range(SIZE)]
    for vec in vectors:
        for i in range(SIZE):
            if vec[i]:
                for j in range(SIZE):
                    gram[i][j] += scale * vec[i] * vec[j]
    return gram


def combine(terms: list[tuple[Fraction, list[list[Fraction]]]]) -> list[list[Fraction]]:
    return [[sum((c * m[i][j] for c, m in terms), Fraction(0)) for j in range(SIZE)] for i in range(SIZE)]


def interior_certificate() -> tuple[list[list[list[Fraction]]], list[list[list[Fraction]]], Fraction]:
    """A positive definite certificate of beta <= 3 in the letters (Q1, Q2, Q3).

    M is a positive definite Gram matrix of the constant polynomial 1, the average of the ten
    decompositions   1 = 1*1,   1 = Q_k^2 + (1 - Q_k)^2,
                     1 = (1 - Q_i)^2 + (Q_j Q_i)^*(Q_j Q_i) + (Q_i - Q_j Q_i)^*(Q_i - Q_j Q_i).
    tau_i = 1/3 has Gram matrix M/3, and with mu_i = 1,
    sigma_i = 1 - c_i + 1/3 = 1/3 + (1 - Q_i)^2 + Q_{i-1}^2  (indices mod 3).
    """
    one = unit(())
    vectors = [one]
    for k in range(3):
        vectors += [unit((k,)), sub(one, unit((k,)))]
    for i in range(3):
        for j in range(3):
            if i != j:
                vectors += [sub(one, unit((i,))), unit((j, i)), sub(unit((i,)), unit((j, i)))]
    m = outer_sum(vectors, Fraction(1, 10))
    assert gram_polynomial(m, WEINER_WORDS) == {(): 1}
    third = [[x / 3 for x in row] for row in m]
    t_mats = [third, third, third]
    s_mats = []
    for i in range(3):
        extra = outer_sum([sub(one, unit((i,))), unit(((i - 1) % 3,))])
        s_mats.append(combine([(Fraction(1), third), (Fraction(1), extra)]))
    return t_mats, s_mats, Fraction(1)


def helstrom_change_of_basis() -> list[list[Fraction]]:
    """R with v_Q = R v_P: row a holds word a in (Q1, Q2, Q3) expanded in words of (P12, P13, P23)."""
    images = symmetric_letters_in_helstrom_letters()
    rows = []
    for word in WEINER_WORDS:
        expanded = substitute({word: Fraction(1)}, images)
        rows.append([Fraction(x) if not isinstance(x, QuadSqrt3) else x.a for x in polynomial_coefficients(expanded, WEINER_WORDS)])
    return rows


def congruence(gram: list[list[Fraction]], r: list[list[Fraction]]) -> list[list[Fraction]]:
    """R^T G R."""
    gr = [[sum((gram[i][k] * r[k][j] for k in range(SIZE)), Fraction(0)) for j in range(SIZE)] for i in range(SIZE)]
    return [[sum((r[k][i] * gr[k][j] for k in range(SIZE)), Fraction(0)) for j in range(SIZE)] for i in range(SIZE)]


def build_certificate_b(cert_a: dict) -> dict:
    root = sqrt3_convergent(MIN_CONVERGENT_DENOMINATOR)
    eps = INTERIOR_WEIGHT

    def specialise(matrix: list) -> list[list[Fraction]]:
        return [[QuadSqrt3.from_json(x).specialize(root) for x in row] for row in matrix]

    t_int, s_int, mu_int = interior_certificate()
    r = helstrom_change_of_basis()
    t_mats, s_mats = [], []
    for i in range(3):
        t_mix = combine([(1 - eps, specialise(cert_a["T"][i])), (eps, t_int[i])])
        s_mix = combine([(1 - eps, specialise(cert_a["S"][i])), (eps, s_int[i])])
        t_mats.append(congruence(t_mix, r))
        s_mats.append(congruence(s_mix, r))
    mu_sym = [(1 - eps) * QuadSqrt3.from_json(x).specialize(root) + eps * mu_int for x in cert_a["mu"]]
    # c_1 = (Q1 - Q3) + 1 and c_3 = (Q3 - Q2) - 1 in the Helstrom letters.
    mus = [mu_sym[0] + 1, mu_sym[1], mu_sym[2] - 1]
    bound = sum(mus, Fraction(0))
    excess = QuadSqrt3(bound) - TRINE_BOUND
    assert Fraction(0) <= excess <= Fraction(1, 10**10)

    def encode(m: list[list[Fraction]]) -> list[list[str]]:
        return [[str(x) for x in row] for row in m]

    return {
        "letters": WEINER_LETTERS["helstrom"],
        "objective": ["P12 + P13", "P23 - P12", "-P13 - P23"],
        "sqrt3_stand_in": str(root),
        "interior_weight": str(eps),
        "mu": [str(x) for x in mus],
        "bound": str(bound),
        "bound_decimal": QuadSqrt3(bound).decimal(30),
        "excess_over_trine_value_decimal": excess.decimal(30),
        "T": [encode(m) for m in t_mats],
        "S": [encode(m) for m in s_mats],
    }


def build_trine_witness() -> dict:
    """Qubit trine: Bloch angles 0, 120, 240 degrees for the states and -30, 90, 210 for Q1, Q2, Q3."""
    half, quarter = Fraction(1, 2), Fraction(1, 4)

    def real_qubit(cos: QuadSqrt3, sin: QuadSqrt3) -> list[list[list[str]]]:
        m = [[(cos + 1) / 2, sin / 2], [sin / 2, (1 - cos) / 2]]
        return [[x.to_json() for x in row] for row in m]

    r = SQRT3
    states = [real_qubit(QuadSqrt3(1), QuadSqrt3(0)), real_qubit(QuadSqrt3(-half), r * half), real_qubit(QuadSqrt3(-half), -r * half)]
    projectors = [real_qubit(r * half, QuadSqrt3(-half)), real_qubit(QuadSqrt3(0), QuadSqrt3(1)), real_qubit(-r * half, QuadSqrt3(-half))]
    assert states[1][0][0] == [str(quarter), "0"]
    identity = [[QuadSqrt3(1).to_json(), QuadSqrt3(0).to_json()], [QuadSqrt3(0).to_json(), QuadSqrt3(1).to_json()]]
    return {
        "description": "rho_k = |psi_k><psi_k| with Bloch angles 0, 120, 240 degrees in the real plane; "
        "Q1, Q2, Q3 are rank-one projectors at angles -30, 90, 210 degrees; Y = identity dominates every rho_k.",
        "states": states,
        "projectors": projectors,
        "dual_Y": identity,
        "value": TRINE_BOUND.to_json(),
    }


def build() -> dict:
    cert_a = build_weiner_trine_certificate_a()
    return {
        "title": "Exact sum-of-squares certificates for Weiner's trine bound",
        "source": "arXiv:2609.17920v1, Conjecture 6.3",
        "statement": "For every triple of density operators, beta = T - S <= 3*sqrt(3)/2 - 2, where "
        "T = sum_{i<j} (1/2)||rho_i - rho_j||_1 and S = max over POVMs of sum_i Tr(rho_i M_i).",
        "scheme": "tau_i = v^* T_i v and sigma_i = v^* S_i v with v the column of the basis words, "
        "T_i and S_i positive semidefinite, tau_1 + tau_2 + tau_3 = 1 and sigma_i = mu_i - c_i + tau_i "
        "in the free *-algebra of three projectors; then beta <= mu_1 + mu_2 + mu_3.",
        "encoding": "Words are lists of letter indices 0, 1, 2. Rationals are strings 'p/q'. "
        "An element a + b*sqrt(3) of Q(sqrt(3)) is the pair [a, b].",
        "words": [list(w) for w in WEINER_WORDS],
        "certificate_A": cert_a,
        "certificate_B": build_certificate_b(cert_a),
        "trine_witness": build_trine_witness(),
    }


def _flat(obj: object) -> bool:
    return not isinstance(obj, (dict, list)) or (isinstance(obj, list) and all(not isinstance(x, (dict, list)) for x in obj))


def dumps(obj: object, level: int = 0) -> str:
    """JSON with one matrix row per line, so the file stays reviewable."""
    pad, inner = "  " * level, "  " * (level + 1)
    if isinstance(obj, dict):
        body = ",\n".join(f"{inner}{json.dumps(k)}: {dumps(v, level + 1)}" for k, v in obj.items())
        return "{\n" + body + "\n" + pad + "}"
    if isinstance(obj, list) and not all(_flat(x) for x in obj):
        return "[\n" + ",\n".join(inner + dumps(x, level + 1) for x in obj) + "\n" + pad + "]"
    return json.dumps(obj)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="fail if the committed file is not reproduced")
    args = parser.parse_args()

    cert = build()
    report = verify_weiner_trine_exact_certificate(cert)
    if not report["valid"]:
        print("certificate does NOT verify:", report, file=sys.stderr)
        return 1
    text = dumps(cert) + "\n"
    if json.loads(text) != cert:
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

    a, b, w = report["certificate_A"], report["certificate_B"], report["trine_witness"]
    print(f"A: bound = {a['bound']} = {a['bound'].decimal(16)}..., ranks T,S = {a['ranks']}, "
          f"squares = {a['sos_factors']['counts']}, S3 covariant = {a['s3_covariant']}")
    print(f"B: bound = {QuadSqrt3(b['bound']).decimal(22)}..., excess = {b['excess'].decimal(22)}, "
          f"oracle = {sorted(set(b['psd_messages']))}")
    print(f"witness: beta >= {w['value']} ; quantum value = {report['quantum_value']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
