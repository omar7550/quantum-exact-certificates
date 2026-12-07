#!/usr/bin/env python3
"""Generate data/weiner_phase2/weiner_phase2_certs.json deterministically without any solver or float.

Reads exact rational seed blocks from data/weiner_phase2/weiner_phase2_seed.json, constructs:
  - gamma_4: 52-word PUabC S4-symmetric pure-Q SOS certificate (<= 2473547/2000000 = 1.2367735)
             and exact zero-gap real d=4 rank-2 conference-matrix ququart witness at t = 31/115;
  - gamma_3_qubit: exact pure-Q binary-partition cover of AAS Subcase 5e;
  - gamma_5: 26-word Level-1 S5-symmetric pure-Q SOS certificate (<= 29143/10000 = 2.9143),
             exact zero-gap qubit witnesses (square pyramid & trigonal bipyramid),
             and pure-Q real d=4 rank-2 ququart lower-bound witness (>= 1.66784197...).

Runs `verify_weiner_phase2_bundle` on the generated data before writing or checking.
Usage:  uv run --python 3.12 python scripts/generate_weiner_phase2_certs.py [--check]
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
    poly_scale,
    quadratic_field,
)
from qc_lab.weiner_four_state import (
    STATES,
    encode_number,
    encode_polynomial,
    facet_scheme,
    term_key,
)
from qc_lab.weiner_phase2 import (
    GAMMA4_PUABC_UPPER_BOUND,
    GAMMA4_QUQUART_RADICAND,
    GAMMA4_QUQUART_T,
    GAMMA5_L1_UPPER_BOUND,
    GAMMA5_SQUARE_PYRAMID_VALUE,
    PAIRS5,
    STATES5,
    QuadSqrt3Sqrt5,
    build_aas_rational_cover,
    facet_scheme_gamma5,
    verify_weiner_phase2_bundle,
)

ROOT = Path(__file__).resolve().parents[1]
SEED_PATH = ROOT / "data" / "weiner_phase2" / "weiner_phase2_seed.json"
OUT_PATH = ROOT / "data" / "weiner_phase2" / "weiner_phase2_certs.json"

ONE = Fraction(1)
HALF = Fraction(1, 2)
PAIRS4 = [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
S4_GENERATORS = {"t12": {1: 2, 2: 1, 3: 3, 4: 4}, "c1234": {1: 2, 2: 3, 3: 4, 4: 1}}
S5_GENERATORS = {"t12": {1: 2, 2: 1, 3: 3, 4: 4, 5: 5}, "c12345": {1: 2, 2: 3, 3: 4, 4: 5, 5: 1}}


def encode_matrix(m: list[list[object]]) -> list[list[object]]:
    return [[encode_number(x) for x in row] for row in m]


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


def independent_polys(polys: list[dict]) -> list[dict]:
    rows: list[tuple[tuple[int, ...], dict]] = []
    chosen: list[dict] = []
    for p in polys:
        if not p:
            continue
        v = dict(p)
        for piv, row in rows:
            if piv in v:
                c = v[piv] / row[piv]
                for w, x in row.items():
                    v[w] = v.get(w, Fraction(0)) - c * x
                    if v[w] == 0:
                        del v[w]
        if v:
            piv = min(v, key=lambda w: (len(w), w))
            rows.append((piv, v))
            chosen.append(primitive_poly(p))
    return chosen


def build_group_chains(states: tuple[int, ...], generators: dict[str, dict[int, int]]) -> dict[tuple[int, ...], tuple[str, ...]]:
    ident = tuple(states)
    chains: dict[tuple[int, ...], tuple[str, ...]] = {ident: ()}
    frontier = [ident]
    while frontier:
        nxt = []
        for g in frontier:
            for name, gen in generators.items():
                h = tuple(gen[g[i - 1]] for i in states)
                if h not in chains:
                    chains[h] = chains[g] + (name,)
                    nxt.append(h)
        frontier = nxt
    return chains


# --------------------------------------------------------------------------------------------
# gamma_4: 52-word PUabC S4-symmetric SOS certificate + exact conference-matrix ququart witness
# --------------------------------------------------------------------------------------------


def build_gamma4_puabc(seed_g4: dict) -> dict:
    scheme = facet_scheme("gamma_4")
    alg = scheme.algebra
    one = {(): ONE}
    p_ops = {i: alg.letter(f"P{i}") for i in (1, 2, 3)}
    p_ops[4] = alg.last_outcome("P1")
    u_ops = {}
    for i, j in PAIRS4:
        u_ops[(i, j)] = poly_add(poly_scale(alg.letter(f"Q{i}{j}"), 2), one, -1)
        u_ops[(j, i)] = poly_scale(u_ops[(i, j)], -1)

    elems = (
        [p_ops[i] for i in STATES]
        + [u_ops[e] for e in PAIRS4]
        + [alg.poly_mul(u_ops[e], p_ops[i]) for i in STATES for e in PAIRS4 if i in e]
        + [alg.poly_mul(u_ops[e], p_ops[i]) for i in STATES for e in PAIRS4 if i not in e]
        + [alg.poly_mul(u_ops[e], u_ops[f]) for e in PAIRS4 for f in PAIRS4 if len(set(e) & set(f)) == 1]
    )
    chains = build_group_chains(STATES, S4_GENERATORS)

    def images(perm: dict[int, int]) -> list[dict]:
        out = [p_ops[perm[1]], p_ops[perm[2]], p_ops[perm[3]]]
        for i, j in PAIRS4:
            a, b = perm[i], perm[j]
            out.append(alg.letter(f"Q{a}{b}") if a < b else alg.last_outcome(f"Q{b}{a}"))
        return out

    pos_map = {tuple(sorted(p.items())): k for k, p in enumerate(elems)}
    neg_map = {tuple(sorted(poly_scale(p, -1).items())): k for k, p in enumerate(elems)}
    action = {}
    for g in chains:
        imgs = images(dict(zip(STATES, g, strict=True)))
        row = []
        for p in elems:
            sub = alg.substitute(p, imgs)
            key = tuple(sorted(sub.items()))
            row.append((pos_map[key], 1) if key in pos_map else (neg_map[key], -1))
        action[g] = row

    def apply_vec(g: tuple[int, ...], vec: dict[int, Fraction]) -> dict[int, Fraction]:
        out: dict[int, Fraction] = {}
        for k, c in vec.items():
            img, sgn = action[g][k]
            out[img] = out.get(img, Fraction(0)) + sgn * c
        return {k: c for k, c in out.items() if c != 0}

    def add_vec(u: dict[int, Fraction], v: dict[int, Fraction], scale: int = 1) -> dict[int, Fraction]:
        out = dict(u)
        for k, c in v.items():
            out[k] = out.get(k, Fraction(0)) + scale * c
        return {k: c for k, c in out.items() if c != 0}

    def to_poly(vec: dict[int, Fraction]) -> dict:
        out: dict = {}
        for k, c in vec.items():
            out = poly_add(out, elems[k], c)
        return out

    units = [{k: ONE} for k in range(len(elems))]
    swap23, rot, rot2 = (1, 3, 2, 4), (1, 3, 4, 2), (1, 4, 2, 3)
    stab1 = [g for g in chains if g[0] == 1]

    def parity(g: tuple[int, ...]) -> int:
        return -1 if sum(1 for a in range(4) for b in range(a + 1, 4) if g[a] > g[b]) % 2 else 1

    even = [to_poly(add_vec(u, apply_vec(swap23, u))) for u in units]
    odd = [to_poly(add_vec(u, apply_vec(swap23, u), -1)) for u in units]
    triv, sign_v, std = [], [], []
    for u in units:
        tt: dict[int, Fraction] = {}
        ts: dict[int, Fraction] = {}
        for g in stab1:
            im = apply_vec(g, u)
            tt = add_vec(tt, im)
            ts = add_vec(ts, im, parity(g))
        triv.append(to_poly(tt))
        sign_v.append(to_poly(ts))
        w = add_vec(u, apply_vec(swap23, u))
        std.append(to_poly(add_vec(add_vec(add_vec(w, w), apply_vec(rot, w), -1), apply_vec(rot2, w), -1)))

    bases = {
        "M_even": independent_polys(even),
        "M_odd": independent_polys(odd),
        "S_triv": independent_polys(triv),
        "S_sign": independent_polys(sign_v),
        "S_std": independent_polys(std),
    }

    m_blocks = [("M_even", ()), ("M_odd", ())]
    s_blocks = [("S_triv", ()), ("S_sign", ()), ("S_std", ()), ("S_std", chains[rot]), ("S_std", chains[rot2])]
    terms: dict[str, list[dict]] = {}
    for g, chain in chains.items():
        triple = tuple(sorted(g[x - 1] for x in (1, 2, 3)))
        for key, blks in ((term_key(triple, g[0]), m_blocks), (term_key("S", g[0]), s_blocks)):
            if key not in terms:
                terms[key] = [
                    {"gram": name, "map": list(first + chain)} if first + chain else {"gram": name}
                    for name, first in blks
                ]

    bound = Fraction(seed_g4["bound"])
    assert bound == GAMMA4_PUABC_UPPER_BOUND
    mu = (bound + 4) / 4
    return {
        "field": "Q",
        "element_types": "PUabC",
        "basis_size": 52,
        "mu": [str(mu)] * 4,
        "bound": str(bound),
        "bound_decimal": QuadSqrt2(bound).decimal(12),
        "bases": {name: [encode_basis_element(p) for p in basis] for name, basis in bases.items()},
        "gram": {name: {"basis": name, "matrix": seed_g4["blocks"][name]} for name in bases},
        "automorphisms": {name: [encode_polynomial(p) for p in images(gen)] for name, gen in S4_GENERATORS.items()},
        "terms": {key: terms[key] for key in scheme.term_keys()},
    }


def build_gamma4_ququart_witness() -> dict:
    """Real d=4 rank-2 conference-matrix witness at t = 31/115 with exact zero-gap primal=dual on all 11 subsets."""
    t = GAMMA4_QUQUART_T
    u = (1 - t * t) / (1 + t * t)
    v = 2 * t / (1 + t * t)
    p = u * (2 * v + 1) / (u + v + 4 * u * v)
    b = (2 * u + 1) * (2 * v + 1) / (3 * (u + v + 4 * u * v))
    a, c = b * u, b * v
    rad2 = 1 - Fraction(4, 3) * p * (1 - p)
    d_rad = GAMMA4_QUQUART_RADICAND
    s_sq = (rad2.numerator * rad2.denominator) // d_rad
    # Exact integer square root via Newton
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

    k_int = [[0, 1, 1, 1], [-1, 0, 1, -1], [-1, -1, 0, 1], [-1, 1, -1, 0]]

    def outer_q(vec: list[int]) -> list[list[Fraction]]:
        return [[Fraction(vec[i] * vec[j]) for j in range(4)] for i in range(4)]

    rhos = []
    for i in range(4):
        ei = [1 if k == i else 0 for k in range(4)]
        vi = [k_int[k][i] for k in range(4)]
        e_mat = outer_q(ei)
        v_mat = [[Fraction(vi[r] * vi[col], 3) for col in range(4)] for r in range(4)]
        rhos.append([[k_field(p * e_mat[r][col] + (1 - p) * v_mat[r][col]) for col in range(4)] for r in range(4)])

    subsets: dict[str, dict] = {}
    # Quadruple 1234
    subsets["1234"] = {
        "povm": {
            str(i + 1): encode_matrix([[k_field(1 if r == i and col == i else 0) for col in range(4)] for r in range(4)])
            for i in range(4)
        },
        "dual": encode_matrix([[k_field(p if r == col else 0) for col in range(4)] for r in range(4)]),
    }

    # 4 triples
    for m in range(4):
        em = [1 if k == m else 0 for k in range(4)]
        vm = [k_int[k][m] for k in range(4)]
        e_m = outer_q(em)
        v_m = [[Fraction(vm[r] * vm[col], 3) for col in range(4)] for r in range(4)]
        y_mat = [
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
        label = "".join(str(i + 1) for i in triple)
        povm = {}
        for i in triple:
            phi = [y_inv[r][i] for r in range(4)]
            vi = [k_int[k][i] for k in range(4)]
            psi = [sum(y_inv[r][k] * vi[k] for k in range(4)) for r in range(4)]
            mi = [[k_field(a * a * phi[r] * phi[col] + (c * c / 3) * psi[r] * psi[col]) for col in range(4)] for r in range(4)]
            povm[str(i + 1)] = encode_matrix(mi)
        subsets[label] = {"povm": povm, "dual": encode_matrix(y_mat)}

    # 6 pairs
    lam_p = (k_field(2 * p - 1) + r_elem) / 2
    lam_m = (k_field(2 * p - 1) - r_elem) / 2
    for i, j in itertools.combinations(range(4), 2):
        def blk(ie: int, iv: int):
            e = [Fraction(1 if k == ie else 0) for k in range(4)]
            vs = [Fraction(k_int[k][iv]) for k in range(4)]
            sg = Fraction(k_int[ie][iv])
            e_m = [[e[r] * e[col] for col in range(4)] for r in range(4)]
            v_m = [[vs[r] * vs[col] / 3 for col in range(4)] for r in range(4)]
            ev_m = [[(e[r] * vs[col] + vs[r] * e[col]) * sg / 3 for col in range(4)] for r in range(4)]
            pi = [[Fraction(3, 2) * (e_m[r][col] + v_m[r][col] - ev_m[r][col]) for col in range(4)] for r in range(4)]
            a_m = [[p * e_m[r][col] - (1 - p) * v_m[r][col] for col in range(4)] for r in range(4)]
            pp = [[(k_field(a_m[r][col]) - lam_m * pi[r][col]) / r_elem for col in range(4)] for r in range(4)]
            ab = [[(k_field(2 * p - 1) * a_m[r][col] - 2 * lam_p * lam_m * pi[r][col]) / r_elem for col in range(4)] for r in range(4)]
            return pp, ab, pi

        pp1, ab1, pi1 = blk(i, j)
        pp2, ab2, pi2 = blk(j, i)
        mi = [[pp1[r][col] + k_field(pi2[r][col]) - pp2[r][col] for col in range(4)] for r in range(4)]
        mj = [[k_field(pi1[r][col]) - pp1[r][col] + pp2[r][col] for col in range(4)] for r in range(4)]
        y_pair = [[(rhos[i][r][col] + rhos[j][r][col] + ab1[r][col] + ab2[r][col]) / 2 for col in range(4)] for r in range(4)]
        label = f"{i + 1}{j + 1}"
        subsets[label] = {
            "povm": {str(i + 1): encode_matrix(mi), str(j + 1): encode_matrix(mj)},
            "dual": encode_matrix(y_pair),
        }

    val = k_field(4 * p - 4 * b * (2 + u + v) + 6 - 4) + 6 * r_elem
    return {
        "description": "Real d=4 rank-2 conference-matrix ensemble rho_i = p |e_i><e_i| + (1-p) |v_i><v_i| at t = 31/115 (p = 87215436/156223141).",
        "parameter_t": str(t),
        "parameter_p": str(p),
        "field": k_field.NAME,
        "dimension": 4,
        "states": [encode_matrix(r) for r in rhos],
        "subsets": subsets,
        "value": encode_number(val),
        "value_decimal": val.decimal(18),
    }


# --------------------------------------------------------------------------------------------
# gamma_5: Level-1 S5-symmetric SOS certificate + exact qubit & ququart witnesses
# --------------------------------------------------------------------------------------------


def build_gamma5_level1(seed_g5: dict) -> dict:
    scheme = facet_scheme_gamma5()
    alg = scheme.algebra
    one = {(): ONE}
    p_ops = {}
    for k in STATES5:
        h = tuple(x for x in STATES5 if x != k)
        for i in h[:3]:
            p_ops[(k, i)] = alg.letter(f"P{k}_{i}")
        p_ops[(k, h[3])] = alg.last_outcome(f"P{k}_{h[0]}")
    u_ops = {}
    for i, j in PAIRS5:
        u_ops[(i, j)] = poly_add(poly_scale(alg.letter(f"Q{i}{j}"), 2), one, -1)
        u_ops[(j, i)] = poly_scale(u_ops[(i, j)], -1)

    elems = [p_ops[(k, i)] for k in STATES5 for i in STATES5 if i != k] + [u_ops[e] for e in PAIRS5]

    def images(perm_tuple: tuple[int, ...]) -> list[dict]:
        pm = {i: perm_tuple[i - 1] for i in STATES5}
        out = []
        for k in STATES5:
            h = tuple(x for x in STATES5 if x != k)
            gk = pm[k]
            for i in h[:3]:
                out.append(p_ops[(gk, pm[i])])
        for i, j in PAIRS5:
            a, b = pm[i], pm[j]
            out.append(alg.letter(f"Q{a}{b}") if a < b else alg.last_outcome(f"Q{b}{a}"))
        return out

    img_cache: dict[tuple[int, ...], list[dict]] = {}

    def sub_p(p: dict, g: tuple[int, ...]) -> dict:
        if g not in img_cache:
            img_cache[g] = images(g)
        return alg.substitute(p, img_cache[g])

    def apply_comb(p: dict, pairs: list[tuple[tuple[int, ...], Fraction]]) -> dict:
        out: dict = {}
        for g, c in pairs:
            out = poly_add(out, sub_p(p, g), c)
        return out

    def parity5(g: tuple[int, ...]) -> int:
        return -1 if sum(1 for a in range(5) for b in range(a + 1, 5) if g[a] > g[b]) % 2 else 1

    s23, s45 = (1, 3, 2, 4, 5), (1, 2, 3, 5, 4)
    m_bases = {}
    for name, c23, c45 in (("M_ee", 1, 1), ("M_eo", 1, -1), ("M_oe", -1, 1), ("M_oo", -1, -1)):
        combos = [((1, 2, 3, 4, 5), ONE), (s23, Fraction(c23)), (s45, Fraction(c45)), ((1, 3, 2, 5, 4), Fraction(c23 * c45))]
        m_bases[name] = independent_polys([apply_comb(e, combos) for e in elems])

    s4_2345 = [(1,) + perm for perm in itertools.permutations((2, 3, 4, 5))]
    v4 = [(1, 2, 3, 4, 5), (1, 3, 2, 5, 4), (1, 4, 5, 2, 3), (1, 5, 4, 3, 2)]
    s3_345 = [(1, 2) + perm for perm in itertools.permutations((3, 4, 5))]
    triv_terms = [(g, Fraction(1, 24)) for g in s4_2345]
    sign_terms = [(g, Fraction(parity5(g), 24)) for g in s4_2345]
    rot234, rot243 = (1, 3, 4, 2, 5), (1, 4, 2, 3, 5)
    two_polys, std_polys, ss_polys = [], [], []
    for e in elems:
        v = apply_comb(e, [(g, Fraction(1, 4)) for g in v4])
        w = poly_add(v, sub_p(v, s23))
        two_polys.append(poly_add(poly_add(poly_scale(w, 2), sub_p(w, rot234), -1), sub_p(w, rot243), -1))
        std_polys.append(poly_add(apply_comb(e, [(g, Fraction(1, 6)) for g in s3_345]), apply_comb(e, triv_terms), -1))
        ss_polys.append(
            poly_add(apply_comb(e, [(g, Fraction(parity5(g), 6)) for g in s3_345]), apply_comb(e, sign_terms), -1)
        )

    s4_bases = {
        "triv": independent_polys([apply_comb(e, triv_terms) for e in elems]),
        "two": independent_polys(two_polys),
        "std": independent_polys(std_polys),
        "ss": independent_polys(ss_polys),
    }

    all_bases: dict[str, list[dict]] = {**m_bases, **s4_bases}
    chains = build_group_chains(STATES5, S5_GENERATORS)
    cosets_2d = [(1, 2, 3, 4, 5), (1, 3, 4, 2, 5), (1, 4, 2, 3, 5)]
    cosets_3d = [(1, 2, 3, 4, 5), (1, 3, 2, 4, 5), (1, 4, 3, 2, 5), (1, 5, 3, 4, 2)]

    def compose(g: tuple[int, ...], h: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(h[g[i - 1] - 1] for i in STATES5)

    def make_s4_summands(prefix: str, outer_g: tuple[int, ...]) -> list[dict]:
        out = []
        for k, reps in (("triv", [(1, 2, 3, 4, 5)]), ("two", cosets_2d), ("std", cosets_3d), ("ss", cosets_3d)):
            for r_g in reps:
                g_tot = compose(r_g, outer_g)
                ch = list(chains[g_tot])
                out.append({"gram": f"{prefix}_{k}", "map": ch} if ch else {"gram": f"{prefix}_{k}"})
        return out

    terms: dict[str, list[dict]] = {}
    for g, chain in chains.items():
        # Quintuple term tau^{[5]}_{g(1)} and slack S_{g(1)}
        i_img = g[0]
        k5 = term_key(STATES5, i_img)
        if k5 not in terms:
            terms[k5] = make_s4_summands("N", g)
        ks = term_key("S", i_img)
        if ks not in terms:
            terms[ks] = make_s4_summands("S", g)
        # Triple term tau^{g(1,2,3)}_{g(1)}
        triple = tuple(sorted((g[0], g[1], g[2])))
        k3 = term_key(triple, i_img)
        if k3 not in terms:
            ch = list(chain)
            terms[k3] = [{"gram": mname, "map": ch} if ch else {"gram": mname} for mname in ("M_ee", "M_eo", "M_oe", "M_oo")]

    gram = {}
    for mname in ("M_ee", "M_eo", "M_oe", "M_oo"):
        gram[mname] = {"basis": mname, "matrix": seed_g5["blocks"][mname]}
    for pref in ("N", "S"):
        for k in ("triv", "two", "std", "ss"):
            gname = f"{pref}_{k}"
            gram[gname] = {"basis": k, "matrix": seed_g5["blocks"][gname]}

    bound = Fraction(seed_g5["bound"])
    assert bound == GAMMA5_L1_UPPER_BOUND
    mu = (bound + 5) / 5
    return {
        "field": "Q",
        "basis_size": 26,
        "mu": [str(mu)] * 5,
        "bound": str(bound),
        "bound_decimal": QuadSqrt2(bound).decimal(10),
        "bases": {name: [encode_basis_element(p) for p in basis] for name, basis in all_bases.items()},
        "gram": gram,
        "automorphisms": {
            name: [encode_polynomial(p) for p in images(tuple(gen[i] for i in STATES5))]
            for name, gen in S5_GENERATORS.items()
        },
        "terms": {key: terms[key] for key in scheme.term_keys()},
    }


def qubit_op(t: object, v: list[object], force_complex: bool) -> object:
    x, y, z = v
    re = [[(t + z) / 2, x / 2], [x / 2, (t - z) / 2]]
    if y == 0 and not force_complex:
        return encode_matrix(re)
    zero = y - y
    return {"re": encode_matrix(re), "im": encode_matrix([[zero, -y / 2], [y / 2, zero]])}


def build_gamma5_qubit_square_pyramid() -> dict:
    """Qubit square pyramid (z=0): (0,0,1), (1,0,0), (-1,0,0), (0,1,0), (0,-1,0) in Q(sqrt(2), sqrt(3))."""
    k, k2 = QuadSqrt2Sqrt3, QuadSqrt2
    z0, one = k(0), k(1)
    r2 = k(k2(0, 1), k2(0))
    r6 = k(k2(0), k2(0, 1))
    bloch = {
        1: [z0, z0, one],
        2: [one, z0, z0],
        3: [-one, z0, z0],
        4: [z0, one, z0],
        5: [z0, -one, z0],
    }
    origin = [z0, z0, z0]
    balls: dict[str, tuple[list[object], object, dict[int, object]]] = {}
    # Quintuple: radius 1 via antipodal pair (2, 3)
    balls["12345"] = (origin, one, {2: HALF, 3: HALF})
    # Quadruples: every quadruple contains either {2,3} or {4,5} (radius 1)!
    for comb in itertools.combinations(STATES5, 4):
        lbl = "".join(str(i) for i in comb)
        if 2 in comb and 3 in comb:
            balls[lbl] = (origin, one, {2: HALF, 3: HALF})
        else:
            balls[lbl] = (origin, one, {4: HALF, 5: HALF})
    # Triples: 6 contain an antipodal pair (radius 1); 4 are faces (1, i, j) with i in {2,3}, j in {4,5}
    third = Fraction(1, 3)
    for comb in itertools.combinations(STATES5, 3):
        lbl = "".join(str(i) for i in comb)
        if 2 in comb and 3 in comb:
            balls[lbl] = (origin, one, {2: HALF, 3: HALF})
        elif 4 in comb and 5 in comb:
            balls[lbl] = (origin, one, {4: HALF, 5: HALF})
        else:
            centre = [(bloch[comb[0]][c] + bloch[comb[1]][c] + bloch[comb[2]][c]) / 3 for c in range(3)]
            balls[lbl] = (centre, r6 / 3, {i: third for i in comb})
    # Pairs: (2,3) and (4,5) have R=1; other 8 have R=sqrt(2)/2
    for a, b in PAIRS5:
        lbl = f"{a}{b}"
        mid = [(bloch[a][c] + bloch[b][c]) / 2 for c in range(3)]
        rad = one if (a, b) in ((2, 3), (4, 5)) else r2 / 2
        balls[lbl] = (mid, rad, {a: HALF, b: HALF})

    subsets = {}
    for lbl, (centre, rad, weights) in balls.items():
        povm = {}
        for ch in lbl:
            i = int(ch)
            w = k.coerce(weights.get(i, 0))
            m = [(bloch[i][c] - centre[c]) / rad for c in range(3)]
            povm[ch] = qubit_op(2 * w * one, [2 * w * x for x in m], force_complex=True)
        subsets[lbl] = {"povm": povm, "dual": qubit_op(one + rad, centre, force_complex=True)}

    return {
        "description": "Qubit square pyramid: Bloch vectors (0,0,1), (+-1,0,0), (0,+-1,0); exact gamma_5 = 4*sqrt(2) - 4*sqrt(6)/3 - 1.",
        "field": k.NAME,
        "dimension": 2,
        "states": [qubit_op(one, bloch[i], force_complex=True) for i in STATES5],
        "subsets": subsets,
        "value": encode_number(GAMMA5_SQUARE_PYRAMID_VALUE),
        "value_decimal": GAMMA5_SQUARE_PYRAMID_VALUE.decimal(15),
    }


def build_gamma5_qubit_trigonal_bipyramid() -> dict:
    """Qubit trigonal bipyramid: N=(0,0,1), S=(0,0,-1), equatorial trine in Q(sqrt(3));
    exact gamma_5 = 3*sqrt(2) + 3*sqrt(3)/2 - 12*sqrt(5)/5 = 1.474153752473...
    Verified per subset over exact quadratic fields Q(sqrt(3)), Q(sqrt(2),sqrt(3)), Q(sqrt(3),sqrt(5)).
    """
    q3 = QuadSqrt3
    q23, q2 = QuadSqrt2Sqrt3, QuadSqrt2
    q35 = QuadSqrt3Sqrt5
    z3, o3, r3 = q3(0), q3(1), q3(0, 1)
    bloch_q3 = {
        1: [z3, z3, o3],
        2: [z3, z3, -o3],
        3: [o3, z3, z3],
        4: [q3(-HALF), r3 / 2, z3],
        5: [q3(-HALF), -r3 / 2, z3],
    }

    def lift_vec(vec: list[QuadSqrt3], field: type) -> list[object]:
        if field is q3:
            return vec
        if field is q23:
            return [q23(q2(v.a), q2(v.b)) for v in vec]
        if field is q35:
            return [q35(v, q3(0)) for v in vec]
        raise ValueError(field)

    subsets: dict[str, dict] = {}
    third = Fraction(1, 3)

    def add_ball(lbl: str, field: type, centre: list[object], rad: object, weights: dict[int, object]) -> None:
        one_f = field(1)
        povm = {}
        for ch in lbl:
            i = int(ch)
            b_i = lift_vec(bloch_q3[i], field)
            w = field.coerce(weights.get(i, 0))
            m = [(b_i[c] - centre[c]) / rad for c in range(3)]
            povm[ch] = qubit_op(2 * w * one_f, [2 * w * x for x in m], force_complex=True)
        subsets[lbl] = {"field": field.NAME, "povm": povm, "dual": qubit_op(one_f + rad, centre, force_complex=True)}

    orig3 = [z3, z3, z3]
    # 12345: radius 1 via (1, 2)
    add_ball("12345", q3, orig3, o3, {1: HALF, 2: HALF})
    # Quadruples: 3 contain (1,2), 2 contain (3,4,5) — all radius 1 in Q(sqrt(3))!
    for comb in itertools.combinations(STATES5, 4):
        lbl = "".join(str(i) for i in comb)
        if 1 in comb and 2 in comb:
            add_ball(lbl, q3, orig3, o3, {1: HALF, 2: HALF})
        else:
            add_ball(lbl, q3, orig3, o3, {3: third, 4: third, 5: third})
    # Triples:
    # - 345: radius 1 in Q(sqrt(3))
    # - 12i (3 of them): radius 1 via (1,2) in Q(sqrt(3))
    # - 1ij and 2ij (6 of them, i<j in {3,4,5}): acute isosceles with legs sqrt(2), base sqrt(3)!
    #   Circumradius R = 2*sqrt(5)/5 in Q(sqrt(3), sqrt(5))!
    #   Let pole = +-e_z (s_z = +1 for 1, -1 for 2), base midpoint m_ij = (r_i + r_j)/2 (note ||m_ij|| = 1/2!).
    #   Centre lies in span{e_z, m_ij}: c = alpha * pole + beta * (2*m_ij) (2*m_ij is unit vector!).
    #   Distances squared:
    #     to pole: (1 - alpha)^2 + beta^2 = R^2 = 4/5
    #     to r_i:  alpha^2 + (beta - 1/2)^2 + 3/4 = R^2 = 4/5  =>  alpha^2 + beta^2 - beta + 1 = 4/5
    #   Subtracting: 2*alpha - beta = 0 => beta = 2*alpha!
    #   Then 5*alpha^2 - 2*alpha + 1/5 = 0 => (5*alpha - 1)^2 = 0 => alpha = 1/5, beta = 2/5!!
    #   WAIT: CHECK! c = (1/5)*pole + (4/5)*m_ij = (1/5)*pole + (2/5)*r_i + (2/5)*r_j !!
    #   WEIGHTS ARE EXACTLY {pole: 1/5, i: 2/5, j: 2/5} (SUM = 1!!), AND R = 2*sqrt(5)/5!!
    r5_35 = q35(q3(0), q3(1))
    for comb in itertools.combinations(STATES5, 3):
        lbl = "".join(str(i) for i in comb)
        if comb == (3, 4, 5):
            add_ball(lbl, q3, orig3, o3, {3: third, 4: third, 5: third})
        elif 1 in comb and 2 in comb:
            add_ball(lbl, q3, orig3, o3, {1: HALF, 2: HALF})
        else:
            pole = comb[0]  # 1 or 2
            a, b = comb[1], comb[2]
            bp = lift_vec(bloch_q3[pole], q35)
            ba = lift_vec(bloch_q3[a], q35)
            bb = lift_vec(bloch_q3[b], q35)
            centre = [Fraction(1, 5) * bp[c] + Fraction(2, 5) * ba[c] + Fraction(2, 5) * bb[c] for c in range(3)]
            add_ball(lbl, q35, centre, Fraction(2, 5) * r5_35, {pole: Fraction(1, 5), a: Fraction(2, 5), b: Fraction(2, 5)})
    # Pairs:
    # - (1,2): R=1 in Q(sqrt(3))
    # - (3,4),(3,5),(4,5): R=sqrt(3)/2 in Q(sqrt(3))
    # - (1,i),(2,i) for i in {3,4,5}: R=sqrt(2)/2 in Q(sqrt(2), sqrt(3))
    r2_23 = q23(q2(0, 1), q2(0))
    for a, b in PAIRS5:
        lbl = f"{a}{b}"
        if (a, b) == (1, 2):
            add_ball(lbl, q3, orig3, o3, {1: HALF, 2: HALF})
        elif a >= 3:
            mid = [(bloch_q3[a][c] + bloch_q3[b][c]) / 2 for c in range(3)]
            add_ball(lbl, q3, mid, r3 / 2, {a: HALF, b: HALF})
        else:
            ba = lift_vec(bloch_q3[a], q23)
            bb = lift_vec(bloch_q3[b], q23)
            mid = [(ba[c] + bb[c]) / 2 for c in range(3)]
            add_ball(lbl, q23, mid, r2_23 / 2, {a: HALF, b: HALF})

    return {
        "description": "Qubit trigonal bipyramid: poles (0,0,+-1) plus equatorial trine; exact gamma_5 = 3*sqrt(2) + 3*sqrt(3)/2 - 12*sqrt(5)/5.",
        "field": q3.NAME,
        "dimension": 2,
        "states": [qubit_op(o3, bloch_q3[i], force_complex=True) for i in STATES5],
        "subsets": subsets,
        "exact_symbolic_value": "3*sqrt(2) + (3/2)*sqrt(3) - (12/5)*sqrt(5)",
    }


def build_gamma5_ququart_witness(seed_qq: dict) -> dict:
    return {
        "description": "Pure-Q real d=4 rank-2 mixed ququart witness certifying gamma_{5,ququart} >= 5802492144246746001843575339844623/3479041925447934314188415640000000 = 1.66784197...",
        "field": "Q",
        "dimension": 4,
        "states": seed_qq["states"],
        "positive_povms": seed_qq["positive_povms"],
        "negative_duals": seed_qq["negative_duals"],
        "certified_lower_bound": seed_qq["certified_lower_bound"],
    }


def build(seed: dict) -> dict:
    return {
        "title": "Phase 2 exact zero-float certificates and witnesses for Weiner state-discrimination profile facets",
        "source": "arXiv:2609.17920v1",
        "gamma_4": {
            "functional": "D(1234) - sum_{|H|=3} D(H) + sum_{|H|=2} D(H) - 4",
            "rational_puabc": build_gamma4_puabc(seed["gamma_4_puabc"]),
            "ququart_witness": build_gamma4_ququart_witness(),
        },
        "gamma_3_qubit": {
            "functional": "D(124) + D(134) + D(234) - D(1234) - D(14) - D(24) - D(34) + 1",
            "exact_value": "(3*sqrt(3) - 5)/2",
            "aas_rational_cover": build_aas_rational_cover(),
        },
        "gamma_5": {
            "functional": "-D(12345) + sum_{|H|=4} D(H) - sum_{|H|=3} D(H) + sum_{|H|=2} D(H) - 5",
            "classical_max": "0",
            "gpt_max": "5",
            "rational_level_1": build_gamma5_level1(seed["gamma_5_level_1"]),
            "witnesses": {
                "qubit_square_pyramid": build_gamma5_qubit_square_pyramid(),
                "qubit_trigonal_bipyramid": build_gamma5_qubit_trigonal_bipyramid(),
                "ququart_rank2_pure_q": build_gamma5_ququart_witness(seed["gamma_5_ququart_witness"]),
            },
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="fail if the committed certificate file differs")
    args = parser.parse_args()

    seed = json.loads(SEED_PATH.read_text())
    bundle = build(seed)
    report = verify_weiner_phase2_bundle(bundle)
    if not report["valid"]:
        print("Phase 2 bundle FAILED verification:", report["errors"], file=sys.stderr)
        for sec in ("gamma_4", "gamma_3_qubit", "gamma_5"):
            if sec in report:
                print(f"  {sec}: valid={report[sec].get('valid')}", file=sys.stderr)
        return 1

    text = json.dumps(bundle, indent=2) + "\n"
    if args.check:
        if not OUT_PATH.exists() or OUT_PATH.read_text() != text:
            print(f"{OUT_PATH} is not reproduced byte for byte", file=sys.stderr)
            return 1
        print(f"{OUT_PATH.name} reproduced byte for byte")
    else:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        OUT_PATH.write_text(text)
        print(f"wrote {OUT_PATH} ({len(text)} bytes)")

    g4 = report["gamma_4"]
    g3 = report["gamma_3_qubit"]
    g5 = report["gamma_5"]
    print(
        f"gamma_4: ququart={g4['ququart_witness']['value'].decimal(15)}, "
        f"PUabC={g4['sos_puabc']['bound']} ({QuadSqrt2(g4['sos_puabc']['bound']).decimal(10)}), "
        f"gap={g4['gap'].decimal(12)}"
    )
    print(
        f"gamma_3_qubit: exact=(3*sqrt(3)-5)/2={g3['exact_qubit_value'].decimal(15)}, "
        f"AAS cover leaves={g3['aas_cover']['leaf_count']}, max_upper={g3['aas_cover']['max_upper']}"
    )
    print(
        f"gamma_5: C={g5['classical_and_gpt']['classical_max']}, "
        f"sq_pyr={g5['witnesses']['qubit_square_pyramid']['value'].decimal(12)}, "
        f"ququart>={QuadSqrt2(g5['witnesses']['ququart_rank2_pure_q']['certified_lower_bound']).decimal(12)}, "
        f"L1<={g5['sos_level_1']['bound']}, GPT={g5['classical_and_gpt']['gpt_max']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
