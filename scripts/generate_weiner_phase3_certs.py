#!/usr/bin/env python3
"""Generate data/weiner_phase3/weiner_phase3_certs.json deterministically without any solver or float.

Reads exact rational seed data from data/weiner_phase3/weiner_phase3_seed.json, constructs:
  - Theorem 1 (gamma_5):
      * 116-word PU+C+UPin_ao Level-2 S_5-symmetric pure-Q SOS certificate (<= 281/125 = 2.248),
      * exact Q(sqrt(5))[i] Paley-C_5 Dirac-Clifford rank-2 complex d=4 ququart witness at t = 11/129
        (>= 2.041343422061..., strictly exceeding gamma_{5,qubit} <= (29*sqrt(3)-34)/8 = 2.028684...);
  - Theorem 2 (Complete 5-state classical profile polytope census & facet hierarchies):
      * exact vertex & facet census for n=4 (baseline gate: 15 facets, 42 vertices in 10 S_4-orbits)
        and n=5 (31 facets in 5 S_5-orbits, 1292 vertices in 45 S_5-orbits, 0 lifted 4-state facets),
      * exact Weiner Theorem 4.3 rational GPT probability tables for all 5 S_5-orbits (0, 1, 2, 8/3, 5),
      * exact zero-gap qubit & qutrit witnesses for gamma_2^(5),
      * exact zero-gap qubit & qutrit witnesses + 47-word (S_3 x S_2)-symmetric pure-Q Level-2 SOS
        certificate (<= 283/400 = 0.7075) for gamma_3^(5),
      * exact zero-gap qubit witness, pure-Q qutrit lower witness (> (3*sqrt(3))/2 - 2), exact zero-gap
        real d=5 ququint witness, and 89-word S_4-symmetric pure-Q Level-2 SOS certificate
        (<= 1241/1000 = 1.241) for gamma_4^(5);
  - Theorem 3 (gamma_{4,qubit}): exact 5-line analytical proof verified directly by the engine.

Runs `verify_weiner_phase3_bundle` on the generated bundle before writing or checking.
Usage:  uv run --python 3.12 python scripts/generate_weiner_phase3_certs.py [--check]
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

from qc_lab.npa_certificates import (
    QuadSqrt2,
    QuadSqrt2Sqrt3,
    QuadSqrt3,
    poly_add,
    quadratic_field,
)
from qc_lab.weiner_four_state import (
    GAMMA2_QUANTUM_VALUE,
    GAMMA3_QUANTUM_VALUE,
    encode_number,
    encode_polynomial,
    term_key,
)
from qc_lab.weiner_phase3 import (
    GAMMA3_N5_L2_UPPER_BOUND,
    GAMMA3_N5_QUBIT_WITNESS_VALUE,
    GAMMA4_N5_L2_UPPER_BOUND,
    GAMMA4_N5_QUBIT_WITNESS_VALUE,
    GAMMA4_QUQUART_RADICAND,
    GAMMA4_QUQUART_T,
    GAMMA5_L2_UPPER_BOUND,
    GAMMA5_PALEY_T,
    PAIRS5,
    STATES5,
    QuadSqrt5,
    build_paley_dirac_states,
    facet_scheme_gamma3_n5,
    facet_scheme_gamma4_n5,
    facet_scheme_gamma5,
    verify_weiner_phase3_bundle,
)

ROOT = Path(__file__).resolve().parents[1]
SEED_PATH = ROOT / "data" / "weiner_phase3" / "weiner_phase3_seed.json"
OUT_PATH = ROOT / "data" / "weiner_phase3" / "weiner_phase3_certs.json"

ONE = Fraction(1)
HALF = Fraction(1, 2)


# --------------------------------------------------------------------------------------------
# Pure-Q polynomial, permutation, and matrix encoding helpers
# --------------------------------------------------------------------------------------------


def encode_matrix(mat: list[list[object]]) -> list[list[object]]:
    return [[encode_number(x) for x in row] for row in mat]


def encode_hermitian(re: list[list[object]], im: list[list[object]]) -> dict[str, list[list[object]]]:
    return {"re": encode_matrix(re), "im": encode_matrix(im)}


def encode_basis_element(p: dict) -> list:
    if len(p) == 1:
        ((w, c),) = p.items()
        if c == 1:
            return list(w)
    return encode_polynomial(p)


def primitive_poly(p: dict) -> dict:
    den = 1
    for c in p.values():
        den = lcm(den, Fraction(c).denominator)
    ints = {w: int(Fraction(c) * den) for w, c in p.items()}
    common = 0
    for c in ints.values():
        common = gcd(common, abs(c))
    first = min(ints, key=lambda w: (len(w), w))
    sgn = 1 if ints[first] > 0 else -1
    return {w: Fraction(sgn * c // common) for w, c in ints.items()}


def independent_polys_exact(polys: list[dict]) -> list[dict]:
    rows: list[tuple[tuple[int, ...], dict]] = []
    chosen: list[dict] = []
    for p in polys:
        if not p:
            continue
        v = {w: Fraction(c) for w, c in p.items() if c != 0}
        for piv, row in rows:
            if piv in v:
                c = v[piv] / row[piv]
                for w, x in row.items():
                    nv = v.get(w, Fraction(0)) - c * x
                    if nv == 0:
                        v.pop(w, None)
                    else:
                        v[w] = nv
        if v:
            piv = min(v, key=lambda w: (len(w), w))
            rows.append((piv, v))
            chosen.append(primitive_poly(p))
    return chosen


def perm_sign(p: tuple[int, ...]) -> int:
    inv = sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))
    return -1 if inv % 2 else 1


def perm_compose(p: tuple[int, ...], q: tuple[int, ...]) -> tuple[int, ...]:
    """Composition (p o q)(i) = p(q(i)), 1-indexed tuples."""
    return tuple(p[q[i] - 1] for i in range(len(p)))


def build_group_chains(generators: dict[str, tuple[int, ...]]) -> dict[tuple[int, ...], tuple[str, ...]]:
    """BFS shortest generator words so applying chain=(a1,...,ak) in order equals perm g."""
    ident = (1, 2, 3, 4, 5)
    chains: dict[tuple[int, ...], tuple[str, ...]] = {ident: ()}
    frontier = [ident]
    while frontier:
        nxt = []
        for g in frontier:
            for name, gen in generators.items():
                h = perm_compose(gen, g)
                if h not in chains:
                    chains[h] = chains[g] + (name,)
                    nxt.append(h)
        frontier = nxt
    return chains


def build_aut(alg, pos: dict[tuple[int, ...], dict[int, dict]], perm: tuple[int, ...]) -> list[dict]:
    pm = {i + 1: perm[i] for i in range(5)}
    imgs: dict[int, dict] = {}
    for h, effs in pos.items():
        hp = tuple(sorted(pm[x] for x in h))
        for i, p in effs.items():
            if len(p) == 1:
                ((w, c),) = p.items()
                if len(w) == 1 and c == 1:
                    imgs[w[0]] = pos[hp][pm[i]]
    return [imgs[idx] for idx in range(len(alg.letters))]


def apply_group_proj(alg, basis_polys: list[dict], auts: dict[tuple[int, ...], list[dict]], weights: list[tuple[tuple[int, ...], Fraction]]) -> list[dict]:
    projected: list[dict] = []
    for p in basis_polys:
        tot: dict = {}
        for g, w in weights:
            tot = poly_add(tot, alg.substitute(p, auts[g]), w)
        if tot:
            projected.append(tot)
    return independent_polys_exact(projected)


def compose_weights(w1: list[tuple[tuple[int, ...], Fraction]], w2: list[tuple[tuple[int, ...], Fraction]]) -> list[tuple[tuple[int, ...], Fraction]]:
    out: dict[tuple[int, ...], Fraction] = {}
    for g1, c1 in w1:
        for g2, c2 in w2:
            gh = perm_compose(g1, g2)
            out[gh] = out.get(gh, Fraction(0)) + c1 * c2
    return [(g, c) for g, c in out.items() if c != 0]


def s4_chars_on_subset(p: tuple[int, ...], elems: tuple[int, ...]) -> dict[str, int]:
    seen: set[int] = set()
    lens: list[int] = []
    for x in elems:
        if x not in seen:
            c, cur = 0, x
            while cur not in seen:
                seen.add(cur)
                cur = p[cur - 1]
                c += 1
            lens.append(c)
    ct = tuple(sorted(lens))
    sgn = perm_sign(p)
    fixed = sum(1 for x in elems if p[x - 1] == x)
    return {
        "triv": 1,
        "sign": sgn,
        "two": {(1, 1, 1, 1): 2, (1, 1, 2): 0, (2, 2): 2, (1, 3): -1, (4,): 0}[ct],
        "std": fixed - 1,
        "ss": sgn * (fixed - 1),
    }


def make_summand(gname: str, chain: tuple[str, ...]) -> dict[str, object]:
    return {"gram": gname, "map": list(chain)} if chain else {"gram": gname}


# --------------------------------------------------------------------------------------------
# Theorem 1: gamma_5 Level-2 S_5-symmetric SOS + Paley-C_5 Dirac-Clifford ququart witness
# --------------------------------------------------------------------------------------------


def build_gamma5_l2_sos(seed_g5: dict) -> dict:
    scheme = facet_scheme_gamma5()
    alg = scheme.algebra
    pos = scheme.positive

    u_ops: dict[tuple[int, int], dict] = {}
    for i, j in PAIRS5:
        u = poly_add({(): Fraction(-1)}, pos[(i, j)][i], 2)
        u_ops[(i, j)] = u
        u_ops[(j, i)] = {w: -c for w, c in u.items()}
    p_ops = {(k, i): pos[tuple(x for x in STATES5 if x != k)][i] for k in STATES5 for i in STATES5 if i != k}

    raw: list[dict] = [{(): ONE}]
    raw += [p_ops[(k, i)] for k in STATES5 for i in STATES5 if i != k]
    raw += [u_ops[(i, j)] for i, j in PAIRS5]
    raw += [alg.poly_mul(u_ops[(i, j)], u_ops[(i, k)]) for i in STATES5 for j in STATES5 for k in STATES5 if j != i and k != i and j != k]
    for i, j in PAIRS5:
        for k in STATES5:
            if k not in (i, j):
                m1, m2 = [x for x in STATES5 if x not in (i, j, k)]
                diff_p = poly_add(p_ops[(k, m1)], p_ops[(k, m2)], -1)
                raw.append(alg.poly_mul(u_ops[(i, j)], diff_p))
    basis_all = independent_polys_exact(raw)
    assert len(basis_all) == 116

    s4_2345 = [(1,) + p for p in itertools.permutations((2, 3, 4, 5))]
    auts = {g: build_aut(alg, pos, g) for g in s4_2345}
    e = (1, 2, 3, 4, 5)
    s23 = (1, 3, 2, 4, 5)
    s45 = (1, 2, 3, 5, 4)
    s2345 = (1, 3, 2, 5, 4)

    bases: dict[str, list[dict]] = {
        "M_ee": apply_group_proj(alg, basis_all, auts, [(e, Fraction(1, 4)), (s23, Fraction(1, 4)), (s45, Fraction(1, 4)), (s2345, Fraction(1, 4))]),
        "M_eo": apply_group_proj(alg, basis_all, auts, [(e, Fraction(1, 4)), (s23, Fraction(1, 4)), (s45, Fraction(-1, 4)), (s2345, Fraction(-1, 4))]),
        "M_oe": apply_group_proj(alg, basis_all, auts, [(e, Fraction(1, 4)), (s23, Fraction(-1, 4)), (s45, Fraction(1, 4)), (s2345, Fraction(-1, 4))]),
        "M_oo": apply_group_proj(alg, basis_all, auts, [(e, Fraction(1, 4)), (s23, Fraction(-1, 4)), (s45, Fraction(-1, 4)), (s2345, Fraction(1, 4))]),
    }
    s3_345 = [g for g in s4_2345 if g[1] == 2]
    w_s3t = [(g, Fraction(1, 6)) for g in s3_345]
    w_s3s = [(g, Fraction(perm_sign(g), 6)) for g in s3_345]
    w_23p = [(e, HALF), (s23, HALF)]
    p_iso = {
        ir: [(g, Fraction(dim_ir * s4_chars_on_subset(g, (2, 3, 4, 5))[ir], 24)) for g in s4_2345 if s4_chars_on_subset(g, (2, 3, 4, 5))[ir] != 0]
        for ir, dim_ir in (("triv", 1), ("sign", 1), ("two", 2), ("std", 3), ("ss", 3))
    }
    bases["triv"] = apply_group_proj(alg, basis_all, auts, p_iso["triv"])
    bases["sign"] = apply_group_proj(alg, basis_all, auts, p_iso["sign"])
    bases["two"] = apply_group_proj(alg, basis_all, auts, compose_weights(w_23p, p_iso["two"]))
    bases["std"] = apply_group_proj(alg, basis_all, auts, compose_weights(w_s3t, p_iso["std"]))
    bases["ss"] = apply_group_proj(alg, basis_all, auts, compose_weights(w_s3s, p_iso["ss"]))

    s5_gens = {"t12": (2, 1, 3, 4, 5), "c12345": (2, 3, 4, 5, 1)}
    chains = build_group_chains(s5_gens)
    assert len(chains) == 120

    cosets_s = {
        "triv": [e],
        "sign": [e],
        "two": [e, (1, 3, 4, 2, 5), (1, 4, 2, 3, 5)],
        "std": [e, (1, 3, 2, 4, 5), (1, 4, 3, 2, 5), (1, 5, 3, 4, 2)],
        "ss": [e, (1, 3, 2, 4, 5), (1, 4, 3, 2, 5), (1, 5, 3, 4, 2)],
    }

    gram_basis = {
        **{b: b for b in ("M_ee", "M_eo", "M_oe", "M_oo")},
        **{f"N_{b}": b for b in ("triv", "sign", "two", "std", "ss")},
        **{f"S_{b}": b for b in ("triv", "sign", "two", "std", "ss")},
    }
    gram = {gname: {"basis": bname, "matrix": seed_g5["gram"][gname]} for gname, bname in gram_basis.items()}

    terms: dict[str, list[dict[str, object]]] = {}
    for g in sorted(chains, key=lambda x: (len(chains[x]), x)):
        i = g[0]
        for prefix, tkey in (("N", term_key(STATES5, i)), ("S", term_key("S", i))):
            if tkey not in terms:
                terms[tkey] = [
                    make_summand(f"{prefix}_{b}", chains[perm_compose(g, bc)])
                    for b in ("triv", "sign", "two", "std", "ss")
                    for bc in cosets_s[b]
                ]
        triple = tuple(sorted((g[0], g[1], g[2])))
        mkey = term_key(triple, i)
        if mkey not in terms:
            terms[mkey] = [make_summand(b, chains[g]) for b in ("M_ee", "M_eo", "M_oe", "M_oo")]

    bound = Fraction(seed_g5["bound"])
    mu = Fraction(seed_g5["mu"])
    assert bound == GAMMA5_L2_UPPER_BOUND
    assert 5 * mu - 5 == bound
    return {
        "field": "Q",
        "basis_tag": seed_g5["basis_tag"],
        "basis_size": 116,
        "mu": [str(mu)] * 5,
        "bound": str(bound),
        "bound_decimal": QuadSqrt2(bound).decimal(12),
        "bases": {name: [encode_basis_element(p) for p in basis] for name, basis in bases.items()},
        "gram": gram,
        "automorphisms": {name: [encode_polynomial(p) for p in build_aut(alg, pos, gen)] for name, gen in s5_gens.items()},
        "terms": {key: terms[key] for key in scheme.term_keys()},
    }


def build_gamma5_paley_witness(seed_paley: dict) -> dict:
    t = Fraction(seed_paley["t"])
    assert t == GAMMA5_PALEY_T
    states, _ = build_paley_dirac_states(t)
    lb = QuadSqrt5(Fraction(seed_paley["lb_a"]), Fraction(seed_paley["lb_b"]))
    return {
        "description": (
            "Complex d=4 rank-2 Paley-C_5 Dirac-Clifford ensemble rho_j(t) = (1/2) P_j + t Q_j "
            "over Q(sqrt(5))[i] at t = 11/129, with exact zero-gap primal=dual=302/129 on the quintuple, "
            "15 pure-Q[i] positive POVMs, and 11 pure-Q[i] negative YKL duals."
        ),
        "t": str(t),
        "field": QuadSqrt5.NAME,
        "dimension": 4,
        "states": [encode_hermitian(re, im) for re, im in states],
        "positive_povms": seed_paley["positive_povms"],
        "negative_duals": seed_paley["negative_duals"],
        "lower_bound": encode_number(lb),
        "lower_bound_decimal": lb.decimal(12),
    }


# --------------------------------------------------------------------------------------------
# Theorem 2: 5-state witnesses & Level-2 SOS certificates for gamma_2^(5), gamma_3^(5), gamma_4^(5)
# --------------------------------------------------------------------------------------------


def qubit_operator(t: object, v: list[object]) -> object:
    """(t*I + v.sigma)/2 with v = (x, y, z); real symmetric when y == 0, else {'re', 'im'}."""
    x, y, z = v
    re = [[(t + z) / 2, x / 2], [x / 2, (t - z) / 2]]
    if y == 0:
        return encode_matrix(re)
    zero = y - y
    return {"re": encode_matrix(re), "im": encode_matrix([[zero, -y / 2], [y / 2, zero]])}


def build_five_state_qubit_witness(
    field_name: str,
    coerce,
    zero,
    one,
    bloch: dict[int, list[object]],
    balls: dict[str, tuple[list[object], object, dict[int, object]]],
    force_complex: bool = False,
) -> dict:
    def op(t: object, v: list[object]) -> object:
        out = qubit_operator(t, v)
        if force_complex and not isinstance(out, dict):
            return {"re": out, "im": encode_matrix([[zero, zero], [zero, zero]])}
        return out

    subsets: dict[str, dict] = {}
    for label, (centre, radius, weights) in balls.items():
        povm = {}
        for ch in label:
            i = int(ch)
            w = coerce(weights.get(i, 0))
            m = [(bloch[i][k] - centre[k]) / radius for k in range(3)]
            povm[ch] = op(2 * w * one, [2 * w * x for x in m])
        subsets[label] = {"povm": povm, "dual": op(one + radius, centre)}
    return {
        "field": field_name,
        "dimension": 2,
        "states": [op(one, bloch[i]) for i in STATES5],
        "subsets": subsets,
    }


def build_gamma2_n5_qubit_witness() -> dict:
    f = Fraction
    bloch = {
        1: [f(0), f(0), f(1)],
        2: [f(0), f(0), f(-1)],
        3: [HALF, f(0), f(0)],
        4: [-HALF, f(0), f(0)],
        5: [-HALF, f(0), f(0)],
    }
    origin = [f(0), f(0), f(0)]
    balls = {
        "12345": (origin, f(1), {1: HALF, 2: HALF}),
        "345": (origin, HALF, {3: HALF, 4: HALF}),
        "1345": ([f(0), f(0), f(3, 8)], f(5, 8), {1: f(3, 8), 3: f(5, 16), 4: f(5, 16)}),
        "2345": ([f(0), f(0), f(-3, 8)], f(5, 8), {2: f(3, 8), 3: f(5, 16), 4: f(5, 16)}),
    }
    out = build_five_state_qubit_witness("Q", Fraction, f(0), f(1), bloch, balls, force_complex=False)
    out["description"] = "5-state qubit witness attaining exact gamma_{2,qubit}^(5) = 1/4 (cloning state 4 to state 5)."
    out["value"] = "1/4"
    return out


def build_gamma2_n5_qutrit_witness() -> dict:
    q = QuadSqrt2
    zero, one, r = q(0), q(1), q(0, 1)
    p = 2 - r
    c = r - 1
    half = q(HALF)
    cc = c * c

    def diag(*entries: object) -> list[list[object]]:
        return [[entries[i] if i == j else zero for j in range(3)] for i in range(3)]

    def blk(a: object, b: object, d: object, tail: object) -> list[list[object]]:
        return [[a, b, zero], [b, d, zero], [zero, zero, tail]]

    z3 = diag(zero, zero, zero)
    rho = {
        1: diag(one, zero, zero),
        2: diag(zero, one, zero),
        3: blk(p / 2, p / 2, p / 2, 1 - p),
        4: blk(p / 2, -p / 2, p / 2, 1 - p),
        5: blk(p / 2, -p / 2, p / 2, 1 - p),
    }
    subsets = {
        "12345": {
            "povm": {1: diag(one, zero, zero), 2: diag(zero, one, zero), 3: diag(zero, zero, one), 4: z3, 5: z3},
            "dual": diag(one, one, 1 - p),
        },
        "345": {
            "povm": {3: blk(half, half, half, one), 4: blk(half, -half, half, zero), 5: z3},
            "dual": diag(p, p, 1 - p),
        },
        "1345": {
            "povm": {1: diag(2 * c, zero, zero), 3: blk(cc / 2, c / 2, half, half), 4: blk(cc / 2, -c / 2, half, half), 5: z3},
            "dual": diag(one, c, c),
        },
        "2345": {
            "povm": {2: diag(zero, 2 * c, zero), 3: blk(half, c / 2, cc / 2, half), 4: blk(half, -c / 2, cc / 2, half), 5: z3},
            "dual": diag(c, one, c),
        },
    }
    return {
        "description": "5-state qutrit witness attaining exact gamma_{2,Q}^(5) = 6 - 4*sqrt(2) (cloning state 4 to state 5).",
        "field": q.NAME,
        "dimension": 3,
        "states": [encode_matrix(rho[i]) for i in STATES5],
        "subsets": {
            label: {"povm": {str(i): encode_matrix(m) for i, m in entry["povm"].items()}, "dual": encode_matrix(entry["dual"])}
            for label, entry in subsets.items()
        },
        "value": encode_number(GAMMA2_QUANTUM_VALUE),
    }


def build_gamma3_n5_qubit_witness() -> dict:
    """Equatorial trine in x-z plane + axial mixed pair (0, +-1/3, 0): attains (9*sqrt(3) - 14)/6."""
    q = QuadSqrt3
    zero, one, r = q(0), q(1), q(0, 1)
    third = Fraction(1, 3)
    bloch = {
        1: [zero, zero, one],
        2: [r / 2, zero, q(-HALF)],
        3: [-r / 2, zero, q(-HALF)],
        4: [zero, q(third), zero],
        5: [zero, q(-third), zero],
    }
    origin = [zero, zero, zero]
    balls: dict[str, tuple[list[object], object, dict[int, object]]] = {
        "12345": (origin, one, {1: third, 2: third, 3: third}),
        "45": (origin, q(third), {4: HALF, 5: HALF}),
    }
    for i, j in ((1, 2), (1, 3), (2, 3)):
        mid = [(bloch[i][k] + bloch[j][k]) / 2 for k in range(3)]
        balls[f"{i}{j}45"] = (mid, r / 2, {i: HALF, j: HALF})
    for i in (1, 2, 3):
        centre = [x * Fraction(4, 9) for x in bloch[i]]
        balls[f"{i}45"] = (centre, q(Fraction(5, 9)), {i: Fraction(4, 9), 4: Fraction(5, 18), 5: Fraction(5, 18)})
    out = build_five_state_qubit_witness(q.NAME, q.coerce, zero, one, bloch, balls, force_complex=True)
    out["description"] = (
        "5-state qubit witness (equatorial trine + axial mixed pair at radius 1/3) attaining "
        "exact zero-gap gamma_3^(5) = (9*sqrt(3) - 14)/6 = 0.264743..., beating gamma_{3,qubit} by +1/6."
    )
    out["value"] = encode_number(GAMMA3_N5_QUBIT_WITNESS_VALUE)
    out["value_decimal"] = GAMMA3_N5_QUBIT_WITNESS_VALUE.decimal(12)
    return out


def build_gamma3_n5_qutrit_witness() -> dict:
    """Qubit trine in span{|0>,|1>} plus rho_4 = rho_5 = |2><2|: attains (3*sqrt(3))/2 - 2."""
    q = QuadSqrt3
    zero, one, r = q(0), q(1), q(0, 1)
    trine = {
        1: [zero, zero, one],
        2: [r / 2, zero, q(-HALF)],
        3: [-r / 2, zero, q(-HALF)],
    }

    def embed2(t: QuadSqrt3, v: list[QuadSqrt3], tail: QuadSqrt3) -> list[list[QuadSqrt3]]:
        x, _, z = v
        return [
            [(t + z) / 2, x / 2, zero],
            [x / 2, (t - z) / 2, zero],
            [zero, zero, tail],
        ]

    z3 = embed2(zero, [zero, zero, zero], zero)
    e22 = embed2(zero, [zero, zero, zero], one)
    i3 = embed2(q(2), [zero, zero, zero], one)

    rho = {i: embed2(one, trine[i], zero) for i in (1, 2, 3)}
    rho[4] = e22
    rho[5] = e22

    subsets: dict[str, dict] = {
        "12345": {
            "povm": {
                1: embed2(q(Fraction(2, 3)), [x * Fraction(2, 3) for x in trine[1]], zero),
                2: embed2(q(Fraction(2, 3)), [x * Fraction(2, 3) for x in trine[2]], zero),
                3: embed2(q(Fraction(2, 3)), [x * Fraction(2, 3) for x in trine[3]], zero),
                4: e22,
                5: z3,
            },
            "dual": i3,
        },
        "45": {
            "povm": {4: i3, 5: z3},
            "dual": e22,
        },
    }
    for i, j in ((1, 2), (1, 3), (2, 3)):
        mid = [(trine[i][k] + trine[j][k]) / 2 for k in range(3)]
        rad = r / 2
        mi = [(trine[i][k] - mid[k]) / rad for k in range(3)]
        mj = [(trine[j][k] - mid[k]) / rad for k in range(3)]
        subsets[f"{i}{j}45"] = {
            "povm": {i: embed2(one, mi, zero), j: embed2(one, mj, zero), 4: e22, 5: z3},
            "dual": embed2(one + rad, mid, one),
        }
    for i in (1, 2, 3):
        opp = [-x for x in trine[i]]
        subsets[f"{i}45"] = {
            "povm": {i: embed2(one, trine[i], zero), 4: embed2(one, opp, one), 5: z3},
            "dual": embed2(one, trine[i], one),
        }

    return {
        "description": "5-state real d=3 qutrit witness (trine in span{|0>,|1>} + rho_4 = rho_5 = |2><2|) attaining (3*sqrt(3))/2 - 2.",
        "field": q.NAME,
        "dimension": 3,
        "states": [encode_matrix(rho[i]) for i in STATES5],
        "subsets": {
            label: {"povm": {str(i): encode_matrix(m) for i, m in entry["povm"].items()}, "dual": encode_matrix(entry["dual"])}
            for label, entry in subsets.items()
        },
        "value": encode_number(GAMMA3_QUANTUM_VALUE),
        "value_decimal": GAMMA3_QUANTUM_VALUE.decimal(12),
    }


def build_gamma3_n5_l2_sos(seed_g3: dict) -> dict:
    scheme = facet_scheme_gamma3_n5()
    alg = scheme.algebra
    pos = scheme.positive
    pos_sets = [(1, 2, 4, 5), (1, 3, 4, 5), (2, 3, 4, 5), (4, 5)]

    b1 = [{w: ONE} for w in alg.words(1)]
    u45 = poly_add({(): Fraction(-1)}, pos[(4, 5)][4], 2)
    raw = list(b1)
    for k1, h1 in zip((3, 2, 1), pos_sets[:3]):
        for k2, h2 in zip((3, 2, 1), pos_sets[:3]):
            if k1 == k2:
                continue
            for i in set(h1) & set(h2):
                raw.append(alg.poly_mul(pos[h1][i], pos[h2][i]))
    for k1, h1 in zip((3, 2, 1), pos_sets[:3]):
        for i in h1:
            raw.append(alg.poly_mul(u45, pos[h1][i]))
            raw.append(alg.poly_mul(pos[h1][i], u45))
    basis_all = independent_polys_exact(raw)
    assert len(basis_all) == 47

    group = [(p123[0], p123[1], p123[2], p45[0], p45[1]) for p123 in itertools.permutations((1, 2, 3)) for p45 in ((4, 5), (5, 4))]
    auts = {g: build_aut(alg, pos, g) for g in group}
    e = (1, 2, 3, 4, 5)
    s23 = (1, 3, 2, 4, 5)
    s45 = (1, 2, 3, 5, 4)
    s2345 = (1, 3, 2, 5, 4)
    c123 = (2, 3, 1, 4, 5)
    c132 = (3, 1, 2, 4, 5)

    bases: dict[str, list[dict]] = {
        "A_ee": apply_group_proj(alg, basis_all, auts, [(e, Fraction(1, 4)), (s23, Fraction(1, 4)), (s45, Fraction(1, 4)), (s2345, Fraction(1, 4))]),
        "A_eo": apply_group_proj(alg, basis_all, auts, [(e, Fraction(1, 4)), (s23, Fraction(1, 4)), (s45, Fraction(-1, 4)), (s2345, Fraction(-1, 4))]),
        "A_oe": apply_group_proj(alg, basis_all, auts, [(e, Fraction(1, 4)), (s23, Fraction(-1, 4)), (s45, Fraction(1, 4)), (s2345, Fraction(-1, 4))]),
        "A_oo": apply_group_proj(alg, basis_all, auts, [(e, Fraction(1, 4)), (s23, Fraction(-1, 4)), (s45, Fraction(-1, 4)), (s2345, Fraction(1, 4))]),
    }
    s3 = [g for g in group if g[3] == 4 and g[4] == 5]

    def chi_std(g: tuple[int, ...]) -> int:
        if g == e:
            return 2
        return 0 if sum(g[i] == i + 1 for i in range(3)) == 1 else -1

    w_std_dict: dict[tuple[int, ...], Fraction] = {}
    for g in s3:
        c = Fraction(chi_std(g), 6)
        if c == 0:
            continue
        for h in (e, s23):
            gh = perm_compose(h, g)
            w_std_dict[gh] = w_std_dict.get(gh, Fraction(0)) + c
    bases["B_triv"] = apply_group_proj(alg, basis_all, auts, [(g, Fraction(1, 6)) for g in s3])
    bases["B_sign"] = apply_group_proj(alg, basis_all, auts, [(g, Fraction(perm_sign(g), 6)) for g in s3])
    bases["B_std"] = apply_group_proj(alg, basis_all, auts, [(g, c) for g, c in w_std_dict.items() if c != 0])
    bases["C_e"] = apply_group_proj(alg, basis_all, auts, [(e, HALF), (s23, HALF)])
    bases["C_o"] = apply_group_proj(alg, basis_all, auts, [(e, HALF), (s23, -HALF)])

    gens = {"t12": (2, 1, 3, 4, 5), "c123": (2, 3, 1, 4, 5), "t45": (1, 2, 3, 5, 4)}
    chains = build_group_chains(gens)
    assert len(chains) == 12

    cosets_b = {"B_triv": [e], "B_sign": [e], "B_std": [e, c123, c132]}
    gram_basis = {
        **{f"{p}_{b}": b for p in ("N1", "R1", "S1") for b in ("A_ee", "A_eo", "A_oe", "A_oo")},
        **{f"{p}_{b}": b for p in ("N4", "S4") for b in ("B_triv", "B_sign", "B_std")},
        **{f"R4_{b}": b for b in ("C_e", "C_o")},
    }
    gram = {gname: {"basis": bname, "matrix": seed_g3["gram"][gname]} for gname, bname in gram_basis.items()}

    terms: dict[str, list[dict[str, object]]] = {}
    g_a = {1: e, 2: (2, 1, 3, 4, 5), 3: (3, 2, 1, 4, 5)}
    g_b = {4: e, 5: s45}
    for a in (1, 2, 3):
        ga = g_a[a]
        terms[term_key(STATES5, a)] = [make_summand(f"N1_{b}", chains[ga]) for b in ("A_ee", "A_eo", "A_oe", "A_oo")]
        terms[term_key((a, 4, 5), a)] = [make_summand(f"R1_{b}", chains[ga]) for b in ("A_ee", "A_eo", "A_oe", "A_oo")]
        terms[term_key("S", a)] = [make_summand(f"S1_{b}", chains[ga]) for b in ("A_ee", "A_eo", "A_oe", "A_oo")]
        for b_idx in (4, 5):
            gab = perm_compose(g_b[b_idx], ga)
            terms[term_key((a, 4, 5), b_idx)] = [make_summand(f"R4_{bn}", chains[gab]) for bn in ("C_e", "C_o")]
    for b_idx in (4, 5):
        gb = g_b[b_idx]
        terms[term_key(STATES5, b_idx)] = [
            make_summand(f"N4_{bn}", chains[perm_compose(gb, bc)])
            for bn in ("B_triv", "B_sign", "B_std")
            for bc in cosets_b[bn]
        ]
        terms[term_key("S", b_idx)] = [
            make_summand(f"S4_{bn}", chains[perm_compose(gb, bc)])
            for bn in ("B_triv", "B_sign", "B_std")
            for bc in cosets_b[bn]
        ]

    mu1 = Fraction(seed_g3["mu1"])
    mu4 = Fraction(seed_g3["mu4"])
    bound = Fraction(seed_g3["bound"])
    assert bound == GAMMA3_N5_L2_UPPER_BOUND and 3 * mu1 + 2 * mu4 == bound
    return {
        "field": "Q",
        "basis_size": 47,
        "mu": [str(mu1), str(mu1), str(mu1), str(mu4), str(mu4)],
        "bound": str(bound),
        "bound_decimal": QuadSqrt2(bound).decimal(12),
        "bases": {name: [encode_basis_element(p) for p in basis] for name, basis in bases.items()},
        "gram": gram,
        "automorphisms": {name: [encode_polynomial(p) for p in build_aut(alg, pos, gen)] for name, gen in gens.items()},
        "terms": {key: terms[key] for key in scheme.term_keys()},
    }


def build_gamma4_n5_qubit_witness() -> dict:
    """Regular tetrahedron on S^2 + maximally mixed 5th state: attains 2*sqrt(6) - 8*sqrt(2)/3 - 1."""
    k = QuadSqrt2Sqrt3
    zero, one = k(0), k(1)
    inv_s3 = k(QuadSqrt2(0), QuadSqrt2(Fraction(1, 3)))  # 1/sqrt(3)
    s2 = k(QuadSqrt2(0, 1))
    s6 = k(QuadSqrt2(0), QuadSqrt2(0, 1))
    bloch = {
        1: [inv_s3, inv_s3, inv_s3],
        2: [inv_s3, -inv_s3, -inv_s3],
        3: [-inv_s3, inv_s3, -inv_s3],
        4: [-inv_s3, -inv_s3, inv_s3],
        5: [zero, zero, zero],
    }
    origin = [zero, zero, zero]
    balls: dict[str, tuple[list[object], object, dict[int, object]]] = {
        "12345": (origin, one, {1: Fraction(1, 4), 2: Fraction(1, 4), 3: Fraction(1, 4), 4: Fraction(1, 4)}),
    }
    for m in (1, 2, 3, 4):
        triple = tuple(x for x in (1, 2, 3, 4) if x != m)
        centre = [-x * Fraction(1, 3) for x in bloch[m]]
        balls[f"{triple[0]}{triple[1]}{triple[2]}5"] = (
            centre,
            s2 * Fraction(2, 3),
            {triple[0]: Fraction(1, 3), triple[1]: Fraction(1, 3), triple[2]: Fraction(1, 3)},
        )
    for i, j in itertools.combinations((1, 2, 3, 4), 2):
        mid = [(bloch[i][c] + bloch[j][c]) / 2 for c in range(3)]
        balls[f"{i}{j}5"] = (mid, s6 * Fraction(1, 3), {i: HALF, j: HALF})
    for i in (1, 2, 3, 4):
        mid = [bloch[i][c] / 2 for c in range(3)]
        balls[f"{i}5"] = (mid, k(HALF), {i: HALF, 5: HALF})

    out = build_five_state_qubit_witness(k.NAME, k.coerce, zero, one, bloch, balls, force_complex=True)
    out["description"] = (
        "5-state qubit witness (regular tetrahedron + maximally mixed 5th state) attaining "
        "exact zero-gap gamma_4^(5) = 2*sqrt(6) - 8*sqrt(2)/3 - 1 = 0.127743...."
    )
    out["value"] = encode_number(GAMMA4_N5_QUBIT_WITNESS_VALUE)
    out["value_decimal"] = GAMMA4_N5_QUBIT_WITNESS_VALUE.decimal(12)
    return out


def build_gamma4_n5_qutrit_witness(seed_qutrit: dict) -> dict:
    lb = Fraction(seed_qutrit["lb"])
    return {
        "description": (
            "Pure-Q real d=3 qutrit lower-bound witness for gamma_4^(5) strictly beating "
            "the analytic qubit ceiling (3*sqrt(3))/2 - 2 = 0.598076...."
        ),
        "field": "Q",
        "dimension": 3,
        "states": seed_qutrit["states"],
        "positive_povms": seed_qutrit["positive_povms"],
        "negative_duals": seed_qutrit["negative_duals"],
        "lower_bound": str(lb),
        "lower_bound_decimal": QuadSqrt2(lb).decimal(12),
    }


def build_gamma4_n5_ququint_witness() -> dict:
    """Embed Phase 2's d=4 rank-2 conference-matrix witness (t = 31/115) in d=5 with rho_5 = |4><4|."""
    t = GAMMA4_QUQUART_T
    u = (1 - t * t) / (1 + t * t)
    v = 2 * t / (1 + t * t)
    p = u * (2 * v + 1) / (u + v + 4 * u * v)
    b = (2 * u + 1) * (2 * v + 1) / (3 * (u + v + 4 * u * v))
    a, c = b * u, b * v
    rad2 = 1 - Fraction(4, 3) * p * (1 - p)
    d_rad = GAMMA4_QUQUART_RADICAND
    s_sq = (rad2.numerator * rad2.denominator) // d_rad
    x = 1 << ((s_sq.bit_length() + 1) // 2)
    while True:
        y = (x + s_sq // x) // 2
        if y >= x:
            s_part = x
            break
        x = y
    assert s_part * s_part * d_rad == rad2.numerator * rad2.denominator
    k_field = quadratic_field(d_rad)
    r_elem = k_field(0, Fraction(s_part, rad2.denominator))
    assert r_elem * r_elem == rad2

    z0, one = k_field(0), k_field(1)

    def embed4(mat4: list[list[object]], tail: object) -> list[list[object]]:
        return [list(row) + [z0] for row in mat4] + [[z0, z0, z0, z0, tail]]

    e55 = embed4([[z0] * 4 for _ in range(4)], one)
    i4_0 = embed4([[one if r == col else z0 for col in range(4)] for r in range(4)], z0)
    k_int = [[0, 1, 1, 1], [-1, 0, 1, -1], [-1, -1, 0, 1], [-1, 1, -1, 0]]

    def outer_q(vec: list[int]) -> list[list[Fraction]]:
        return [[Fraction(vec[i] * vec[j]) for j in range(4)] for i in range(4)]

    rhos4 = []
    for i in range(4):
        ei = [1 if k == i else 0 for k in range(4)]
        vi = [k_int[k][i] for k in range(4)]
        e_mat = outer_q(ei)
        v_mat = [[Fraction(vi[r] * vi[col], 3) for col in range(4)] for r in range(4)]
        rhos4.append([[k_field(p * e_mat[r][col] + (1 - p) * v_mat[r][col]) for col in range(4)] for r in range(4)])

    rhos5 = [embed4(r4, z0) for r4 in rhos4] + [e55]
    subsets: dict[str, dict] = {}

    # 12345
    subsets["12345"] = {
        "povm": {
            **{
                str(i + 1): encode_matrix(embed4([[one if r == i and col == i else z0 for col in range(4)] for r in range(4)], z0))
                for i in range(4)
            },
            "5": encode_matrix(e55),
        },
        "dual": encode_matrix(embed4([[k_field(p) if r == col else z0 for col in range(4)] for r in range(4)], one)),
    }

    # 4 quadruples ijk5
    for m in range(4):
        em = [1 if k == m else 0 for k in range(4)]
        vm = [k_int[k][m] for k in range(4)]
        e_m = outer_q(em)
        v_m = [[Fraction(vm[r] * vm[col], 3) for col in range(4)] for r in range(4)]
        y4 = [
            [
                k_field(a * v_m[r][col] + b * ((1 if r == col else 0) - e_m[r][col] - v_m[r][col]) + c * e_m[r][col])
                for col in range(4)
            ]
            for r in range(4)
        ]
        y_inv = [
            [
                (1 / a) * v_m[r][col] + (1 / b) * ((1 if r == col else 0) - e_m[r][col] - v_m[r][col]) + (1 / c) * e_m[r][col]
                for col in range(4)
            ]
            for r in range(4)
        ]
        triple = [i for i in range(4) if i != m]
        label = "".join(str(i + 1) for i in triple) + "5"
        povm = {"5": encode_matrix(e55)}
        for i in triple:
            phi = [y_inv[r][i] for r in range(4)]
            vi = [k_int[k][i] for k in range(4)]
            psi = [sum(y_inv[r][k] * vi[k] for k in range(4)) for r in range(4)]
            mi4 = [[k_field(a * a * phi[r] * phi[col] + (c * c / 3) * psi[r] * psi[col]) for col in range(4)] for r in range(4)]
            povm[str(i + 1)] = encode_matrix(embed4(mi4, z0))
        subsets[label] = {"povm": povm, "dual": encode_matrix(embed4(y4, one))}

    # 6 triples ij5
    lam_p = (k_field(2 * p - 1) + r_elem) / 2
    lam_m = (k_field(2 * p - 1) - r_elem) / 2
    for i, j in itertools.combinations(range(4), 2):
        def blk(ie: int, iv: int):
            e_v = [Fraction(1 if k == ie else 0) for k in range(4)]
            vs = [Fraction(k_int[k][iv]) for k in range(4)]
            sg = Fraction(k_int[ie][iv])
            e_m = [[e_v[r] * e_v[col] for col in range(4)] for r in range(4)]
            v_m = [[vs[r] * vs[col] / 3 for col in range(4)] for r in range(4)]
            ev_m = [[(e_v[r] * vs[col] + vs[r] * e_v[col]) * sg / 3 for col in range(4)] for r in range(4)]
            pi = [[Fraction(3, 2) * (e_m[r][col] + v_m[r][col] - ev_m[r][col]) for col in range(4)] for r in range(4)]
            a_m = [[p * e_m[r][col] - (1 - p) * v_m[r][col] for col in range(4)] for r in range(4)]
            pp = [[(k_field(a_m[r][col]) - lam_m * pi[r][col]) / r_elem for col in range(4)] for r in range(4)]
            ab = [[(k_field(2 * p - 1) * a_m[r][col] - 2 * lam_p * lam_m * pi[r][col]) / r_elem for col in range(4)] for r in range(4)]
            return pp, ab, pi

        pp1, ab1, pi1 = blk(i, j)
        pp2, ab2, pi2 = blk(j, i)
        mi4 = [[pp1[r][col] + k_field(pi2[r][col]) - pp2[r][col] for col in range(4)] for r in range(4)]
        mj4 = [[k_field(pi1[r][col]) - pp1[r][col] + pp2[r][col] for col in range(4)] for r in range(4)]
        y4 = [[(rhos4[i][r][col] + rhos4[j][r][col] + ab1[r][col] + ab2[r][col]) / 2 for col in range(4)] for r in range(4)]
        subsets[f"{i + 1}{j + 1}5"] = {
            "povm": {
                str(i + 1): encode_matrix(embed4(mi4, z0)),
                str(j + 1): encode_matrix(embed4(mj4, z0)),
                "5": encode_matrix(e55),
            },
            "dual": encode_matrix(embed4(y4, one)),
        }

    # 4 pairs i5
    for i in range(4):
        subsets[f"{i + 1}5"] = {
            "povm": {str(i + 1): encode_matrix(i4_0), "5": encode_matrix(e55)},
            "dual": encode_matrix(embed4(rhos4[i], one)),
        }

    val = k_field(4 * p - 4 * b * (2 + u + v) + 6 - 4) + 6 * r_elem
    return {
        "description": (
            "Real d=5 ququint witness embedding the d=4 rank-2 conference-matrix ensemble (t = 31/115) "
            "plus orthogonal state rho_5 = |4><4|, attaining exact zero-gap gamma_4^(5) = 1.236773178128991...."
        ),
        "field": k_field.NAME,
        "dimension": 5,
        "states": [encode_matrix(r) for r in rhos5],
        "subsets": subsets,
        "value": encode_number(val),
        "value_decimal": val.decimal(18),
    }


def build_gamma4_n5_l2_sos(seed_g4: dict) -> dict:
    scheme = facet_scheme_gamma4_n5()
    alg = scheme.algebra
    pos = scheme.positive
    pairs4 = list(itertools.combinations((1, 2, 3, 4), 2))

    raw = [{w: ONE} for w in alg.words(1)]
    for i, j in pairs4:
        for a in (i, j):
            ta = alg.letter(f"T{i}{j}_{a}")
            for k in (1, 2, 3, 4):
                raw.append(alg.poly_mul(ta, alg.letter(f"P_{k}")))
    for i in (1, 2, 3, 4):
        others = [x for x in (1, 2, 3, 4) if x != i]
        for j in others:
            for k in others:
                if j != k:
                    e1 = (min(i, j), max(i, j))
                    e2 = (min(i, k), max(i, k))
                    raw.append(alg.poly_mul(alg.letter(f"T{e1[0]}{e1[1]}_{i}"), alg.letter(f"T{e2[0]}{e2[1]}_{i}")))
    basis_all = independent_polys_exact(raw)
    assert len(basis_all) == 89

    group = [(p[0], p[1], p[2], p[3], 5) for p in itertools.permutations((1, 2, 3, 4))]
    auts = {g: build_aut(alg, pos, g) for g in group}
    e = (1, 2, 3, 4, 5)
    s23 = (1, 3, 2, 4, 5)
    s12 = (2, 1, 3, 4, 5)

    bases: dict[str, list[dict]] = {
        "D_e": apply_group_proj(alg, basis_all, auts, [(e, HALF), (s23, HALF)]),
        "D_o": apply_group_proj(alg, basis_all, auts, [(e, HALF), (s23, -HALF)]),
    }
    s3_234 = [g for g in group if g[0] == 1]

    def chi_std3(g: tuple[int, ...]) -> int:
        if g == e:
            return 2
        return 0 if sum(g[i] == i + 1 for i in range(1, 4)) == 1 else -1

    w_std3: dict[tuple[int, ...], Fraction] = {}
    for g in s3_234:
        c = Fraction(chi_std3(g), 6)
        if c == 0:
            continue
        for h in (e, s23):
            gh = perm_compose(h, g)
            w_std3[gh] = w_std3.get(gh, Fraction(0)) + c
    bases["E_triv"] = apply_group_proj(alg, basis_all, auts, [(g, Fraction(1, 6)) for g in s3_234])
    bases["E_sign"] = apply_group_proj(alg, basis_all, auts, [(g, Fraction(perm_sign(g), 6)) for g in s3_234])
    bases["E_std"] = apply_group_proj(alg, basis_all, auts, [(g, c) for g, c in w_std3.items() if c != 0])

    p_iso = {
        ir: [(g, Fraction(dim_ir * s4_chars_on_subset(g, (1, 2, 3, 4))[ir], 24)) for g in group if s4_chars_on_subset(g, (1, 2, 3, 4))[ir] != 0]
        for ir, dim_ir in (("triv", 1), ("sign", 1), ("two", 2), ("std", 3), ("ss", 3))
    }
    w_s3t = [(g, Fraction(1, 6)) for g in s3_234]
    w_s3s = [(g, Fraction(perm_sign(g), 6)) for g in s3_234]
    w_12p = [(e, HALF), (s12, HALF)]
    bases["F_triv"] = apply_group_proj(alg, basis_all, auts, p_iso["triv"])
    bases["F_sign"] = apply_group_proj(alg, basis_all, auts, p_iso["sign"])
    bases["F_two"] = apply_group_proj(alg, basis_all, auts, compose_weights(w_12p, p_iso["two"]))
    bases["F_std"] = apply_group_proj(alg, basis_all, auts, compose_weights(w_s3t, p_iso["std"]))
    bases["F_ss"] = apply_group_proj(alg, basis_all, auts, compose_weights(w_s3s, p_iso["ss"]))

    gens = {"t12": (2, 1, 3, 4, 5), "c1234": (2, 3, 4, 1, 5)}
    chains = build_group_chains(gens)
    assert len(chains) == 24

    c234 = (1, 3, 4, 2, 5)
    c243 = (1, 4, 2, 3, 5)
    cosets_e = {"E_triv": [e], "E_sign": [e], "E_std": [e, c234, c243]}
    cosets_f = {
        "F_triv": [e],
        "F_sign": [e],
        "F_two": [e, (2, 3, 1, 4, 5), (3, 1, 2, 4, 5)],
        "F_std": [e, (2, 1, 3, 4, 5), (3, 2, 1, 4, 5), (4, 2, 3, 1, 5)],
        "F_ss": [e, (2, 1, 3, 4, 5), (3, 2, 1, 4, 5), (4, 2, 3, 1, 5)],
    }

    gram_basis = {
        **{f"Q1_{b}": b for b in ("D_e", "D_o")},
        **{f"{p}_{b}": b for p in ("Q5", "P1", "P5", "S1") for b in ("E_triv", "E_sign", "E_std")},
        **{f"S5_{b}": b for b in ("F_triv", "F_sign", "F_two", "F_std", "F_ss")},
    }
    gram = {gname: {"basis": bname, "matrix": seed_g4["gram"][gname]} for gname, bname in gram_basis.items()}

    terms: dict[str, list[dict[str, object]]] = {}
    for g in sorted(chains, key=lambda x: (len(chains[x]), x)):
        quad_q1 = tuple(sorted((g[0], g[1], g[2]))) + (5,)
        k_q1 = term_key(quad_q1, g[0])
        if k_q1 not in terms:
            terms[k_q1] = [make_summand(f"Q1_{b}", chains[g]) for b in ("D_e", "D_o")]

        quad_q5 = tuple(sorted((g[1], g[2], g[3]))) + (5,)
        k_q5 = term_key(quad_q5, 5)
        if k_q5 not in terms:
            terms[k_q5] = [
                make_summand(f"Q5_{b}", chains[perm_compose(g, bc)])
                for b in ("E_triv", "E_sign", "E_std")
                for bc in cosets_e[b]
            ]

        i = g[0]
        for pref, tkey in (("P1", term_key((i, 5), i)), ("P5", term_key((i, 5), 5)), ("S1", term_key("S", i))):
            if tkey not in terms:
                terms[tkey] = [
                    make_summand(f"{pref}_{b}", chains[perm_compose(g, bc)])
                    for b in ("E_triv", "E_sign", "E_std")
                    for bc in cosets_e[b]
                ]
    terms[term_key("S", 5)] = [
        make_summand(f"S5_{b}", chains[bc])
        for b in ("F_triv", "F_sign", "F_two", "F_std", "F_ss")
        for bc in cosets_f[b]
    ]

    mu1 = Fraction(seed_g4["mu1"])
    mu5 = Fraction(seed_g4["mu5"])
    bound = Fraction(seed_g4["bound"])
    assert bound == GAMMA4_N5_L2_UPPER_BOUND and 4 * mu1 + mu5 + 1 == bound
    return {
        "field": "Q",
        "basis_size": 89,
        "mu": [str(mu1), str(mu1), str(mu1), str(mu1), str(mu5)],
        "bound": str(bound),
        "bound_decimal": QuadSqrt2(bound).decimal(12),
        "bases": {name: [encode_basis_element(p) for p in basis] for name, basis in bases.items()},
        "gram": gram,
        "automorphisms": {name: [encode_polynomial(p) for p in build_aut(alg, pos, gen)] for name, gen in gens.items()},
        "terms": {key: terms[key] for key in scheme.term_keys()},
    }


def generate() -> dict:
    seed = json.loads(SEED_PATH.read_text())
    return {
        "paper": "M. Weiner, Classical, quantum, and general probabilistic state-discrimination profiles, arXiv:2609.17920v1",
        "phase": 3,
        "gamma_5": {
            "level_2_s5_sos": build_gamma5_l2_sos(seed["gamma_5_l2"]),
            "paley_dirac_ququart_witness": build_gamma5_paley_witness(seed["gamma_5_paley_witness"]),
        },
        "five_state_facets": {
            "polytope_census": seed["polytope_census"],
            "gpt_profiles": seed["gpt_profiles"],
            "gamma_2_n5": {
                "qubit_witness": build_gamma2_n5_qubit_witness(),
                "qutrit_witness": build_gamma2_n5_qutrit_witness(),
            },
            "gamma_3_n5": {
                "qubit_witness": build_gamma3_n5_qubit_witness(),
                "qutrit_witness": build_gamma3_n5_qutrit_witness(),
                "level_2_sos": build_gamma3_n5_l2_sos(seed["gamma_3_n5_l2"]),
            },
            "gamma_4_n5": {
                "qubit_witness": build_gamma4_n5_qubit_witness(),
                "qutrit_witness": build_gamma4_n5_qutrit_witness(seed["gamma_4_n5_qutrit"]),
                "ququint_witness": build_gamma4_n5_ququint_witness(),
                "level_2_sos": build_gamma4_n5_l2_sos(seed["gamma_4_n5_l2"]),
            },
        },
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify committed certs file matches regenerated output byte for byte.")
    args = parser.parse_args(argv)

    bundle = generate()
    report = verify_weiner_phase3_bundle(bundle)
    if not report["valid"]:
        print("Phase 3 verification FAILED:", json.dumps(report["errors"], indent=2), file=sys.stderr)
        return 1

    rendered = json.dumps(bundle, indent=2) + "\n"
    if args.check:
        if not OUT_PATH.exists():
            print(f"Missing certificate file: {OUT_PATH}", file=sys.stderr)
            return 1
        existing = OUT_PATH.read_text()
        if existing != rendered:
            print(f"Certificate file {OUT_PATH} does not match deterministic generator output.", file=sys.stderr)
            return 1
        print(f"OK: {OUT_PATH} verified and matches deterministic output byte for byte.")
        return 0

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(rendered)
    print(f"Wrote and verified {OUT_PATH} ({len(rendered)} bytes).")
    print(f"  gamma_5:   Paley ququart >= {report['gamma_5']['paley_dirac_ququart_witness']['lower_bound_decimal']}, "
          f"L2 SOS <= {report['gamma_5']['level_2_s5_sos']['bound']} (all PD)")
    print(f"  gamma_3^5: qubit = {report['five_state_facets']['gamma_3_n5']['qubit_witness']['value'].decimal(12)}, "
          f"qutrit = {report['five_state_facets']['gamma_3_n5']['qutrit_witness']['value'].decimal(12)}, "
          f"L2 SOS <= {report['five_state_facets']['gamma_3_n5']['level_2_sos']['bound']}")
    print(f"  gamma_4^5: qubit = {report['five_state_facets']['gamma_4_n5']['qubit_witness']['value'].decimal(12)}, "
          f"qutrit >= {report['five_state_facets']['gamma_4_n5']['qutrit_witness']['lower_bound_decimal']}, "
          f"ququint = {report['five_state_facets']['gamma_4_n5']['ququint_witness']['value'].decimal(12)}, "
          f"L2 SOS <= {report['five_state_facets']['gamma_4_n5']['level_2_sos']['bound']}")
    print(f"  gamma_4_qubit exact: {report['gamma_4_qubit_exact']['exact_value_decimal']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
