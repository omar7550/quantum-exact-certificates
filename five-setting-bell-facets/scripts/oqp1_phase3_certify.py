"""Exact re-verification of the phase-3 claims from committed data (no floating point, no solver).

B1 (classes 5 and 3): data/oqp1_exact/class5_tower_strategy.json is a strategy with entries in
K2 = Q(sqrt 6)(sqrt(4 - sqrt 6)); its projectors are checked exactly and its value of F5 is computed
in K2 and compared with (6 - 4 sqrt 6)/15.  data/oqp1_exact/class5_qsqrt6_certificate.json is a
sum-of-squares certificate over K1 = Q(sqrt 6) in the letters A^1_1, A^1_2, C = A^2_0, B_y; the
identity of normal forms is checked over K1 and G is PSD by exact LDL^T over K1 (signs by
qc_lab.numfield_tower, rational comparisons only).  Both fields are rebuilt from their committed
definitions, with the non-square certificates of the constructor (norms to Q not rational squares).
Class 3 then has the same minimum by the post-processing identities of data/oqp1_exact/exact_results.json.
The symmetry-reduced rational certificates of data/oqp1_exact/symmetric_certificates/ (B2, B3) are
verified here as well (identity over Q in their letters and exact LDL^T over Q).

Writes data/oqp1_exact/phase3_results.json (or to --out-dir).
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.numfield_tower import Elem, QuadField  # noqa: E402
from qc_lab.oqp1_exact import real_strategy_behaviour  # noqa: E402
from qc_lab.oqp1_facets import functional_from_row  # noqa: E402
from qc_lab.oqp1_phase3 import polynomial_with_letters, verify_gram_certificate_field  # noqa: E402

DATA = ROOT / "data" / "oqp1_exact"


def build_fields(defn):
    K1 = QuadField(Fraction(defn["K1"]["D"]), name="Q(sqrt 6)")
    d2 = defn["K2"]["D_over_K1"]
    K2 = QuadField(K1(Fraction(d2[0]), Fraction(d2[1])), base=K1, name="K2")
    return K1, K2


def parse_expr(d):
    out = {}
    for k, v in d.items():
        key = () if k == "1" else tuple(int(t) for t in k.split(","))
        out[key] = Fraction(v)
    return out


def verify_class5(strategy_path=DATA / "class5_tower_strategy.json", cert_path=DATA / "class5_qsqrt6_certificate.json"):
    s = json.loads(Path(strategy_path).read_text())
    K1, K2 = build_fields(s["field_definition"])
    Z, O = K2.zero(), K2.one()
    psi = [Elem.from_json(K2, v) for v in s["psi"]]
    alice = [[[[Elem.from_json(K2, e) for e in row] for row in P] for P in meas] for meas in s["alice"]]
    bob = [[[[Elem.from_json(K2, e) for e in row] for row in P] for P in meas] for meas in s["bob"]]
    p, checks = real_strategy_behaviour(psi, alice, bob, Z, O)
    table = json.loads((ROOT / "data" / "oqp1_facets" / "table2_facets.json").read_text())
    row = next(r for r in table["classes"] if r["class"] == 5)
    F = functional_from_row(row["g_tex"], row["ells_tex"])
    p5 = [list(p[x]) + [[[p[x][0][a][0] + p[x][0][a][1], Z] for a in range(3)] for _ in range(2)] for x in range(2)]
    val = F.value(p5)
    target = Elem.from_json(K1, s["target_over_K1"])
    c = json.loads(Path(cert_path).read_text())
    lam = Elem.from_json(K1, c["lam"])
    expr = [[parse_expr(d) for d in row_] for row_ in c["alice_expressions"]]
    # the letter expressions must be the operator identities of the realisation (A^1_0 = 1 - A^1_1 - A^1_2,
    # A^2_0 = C) and F must not use Alice's second setting other than through outcome 0
    expr_ok = expr[0][0] == {(): 1, (0, 1): -1, (0, 2): -1} and expr[0][1] == {(0, 1): 1} and expr[0][2] == {(0, 2): 1}
    expr_ok &= expr[1][0] == {(1, 0): 1}
    unused_ok = all(F.alpha[1][a] == 0 for a in (1, 2)) and all(F.gamma[1][a][y] == 0 for a in (1, 2) for y in range(5))
    poly = polynomial_with_letters(F, expr)
    basis = [(tuple(tuple(l) for l in w[0]), tuple(w[1])) for w in c["basis"]]
    n = len(basis)
    G = [[K1.zero()] * n for _ in range(n)]
    for i, r_ in enumerate(c["gram_upper"]):
        for jj, e in enumerate(r_):
            G[i][i + jj] = Elem.from_json(K1, e)
            G[i + jj][i] = G[i][i + jj]
    ok, msg = verify_gram_certificate_field(poly, basis, G, lam)
    eq = json.loads((DATA / "exact_results.json").read_text())["p3_equality"]["equal_quantum_minima_classes_3_5"]
    res = {
        "class": 5,
        "strategy_field": "Q(sqrt 6)(sqrt(4 - sqrt 6))",
        "certificate_field": "Q(sqrt 6)",
        "strategy_dims": checks["dims"],
        "strategy_projective_and_complete": checks["projective_and_complete"],
        "strategy_value": val.to_json(),
        "strategy_value_equals_target": val == K2.embed(target),
        "target": target.to_json(),
        "target_text": "(6 - 4*sqrt(6))/15",
        "certificate_level": c["level"],
        "certificate_gram_size": n,
        "certificate_message": msg,
        "certificate_verified": ok,
        "letter_expressions_valid": bool(expr_ok and unused_ok),
        "lam_equals_target": lam == target,
        "proved_min_class5": bool(checks["projective_and_complete"] and val == K2.embed(target) and ok and lam == target and expr_ok and unused_ok),
        "class3_equal_by_postprocessing": bool(eq),
    }
    res["proved_min_class3"] = bool(res["proved_min_class5"] and eq)
    return res


def elimination_valid(expr) -> bool:
    """Each Alice setting x: one outcome e with A^x_e = 1 - sum_{c != e} A^x_c, the others letters (x, c)."""
    for x in range(2):
        elim = [a for a in range(3) if () in expr[x][a]]
        if len(elim) != 1:
            return False
        e = elim[0]
        if expr[x][e] != {(): 1, **{(x, c): -1 for c in range(3) if c != e}}:
            return False
        if any(expr[x][c] != {(x, c): 1} for c in range(3) if c != e):
            return False
    return True


def psd_by_symmetry_blocks(basis, G, generators):
    """Exact PSD test of G through the congruence W = U^T G U with the symmetry-adapted basis U.

    Checks, all exactly: G is invariant under the two generators (permutations of the basis words);
    U (integer entries) is square with U^T U diagonal and positive, hence invertible; W vanishes outside
    its four diagonal blocks; every diagonal block is PSD (exact LDL^T over Q).  By Sylvester's law of
    inertia G is then PSD.
    """
    from qc_lab.oracles import verify_exact_rational_psd

    gens = []
    for g in generators:
        lm = {tuple(a): tuple(b) for a, b in g["alice_letters"]}
        bm = {int(a): int(b) for a, b in g["bob_settings"]}
        gens.append((lm, bm))

    def act(gen, w):
        lm, bm = gen
        return (tuple(lm.get(l, l) for l in w[0]), tuple(bm.get(y, y) for y in w[1]))

    n = len(basis)
    index = {w: i for i, w in enumerate(basis)}
    for gen in gens:
        perm = [index.get(act(gen, w)) for w in basis]
        if any(q is None for q in perm):
            return False, "basis not invariant under a generator"
        for i in range(n):
            for j in range(n):
                if G[perm[i]][perm[j]] != G[i][j]:
                    return False, "Gram matrix not invariant under a generator"
    group = [lambda w: w, lambda w: act(gens[0], w), lambda w: act(gens[1], w), lambda w: act(gens[0], act(gens[1], w))]
    chars = [(1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]
    seen, cols = set(), {c: [] for c in range(4)}
    for w in basis:
        if w in seen:
            continue
        orbit = [group[g](w) for g in range(4)]
        seen.update(orbit)
        for c, chi in enumerate(chars):
            v = {}
            for g in range(4):
                v[index[orbit[g]]] = v.get(index[orbit[g]], 0) + chi[g]
            v = {i: x for i, x in v.items() if x}
            if v:
                cols[c].append(v)
    allcols = [v for c in range(4) for v in cols[c]]
    if len(allcols) != n:
        return False, "symmetry-adapted vectors do not form a square basis"
    for a in range(n):
        for b2 in range(a, n):
            dot = sum(x * allcols[b2].get(i, 0) for i, x in allcols[a].items())
            if (a == b2 and dot <= 0) or (a != b2 and dot != 0):
                return False, "U^T U is not diagonal and positive"
    offsets, start = [], 0
    for c in range(4):
        offsets.append((start, start + len(cols[c])))
        start += len(cols[c])

    def wentry(a, b2):
        tot = Fraction(0)
        for i, x in allcols[a].items():
            row = G[i]
            for j, y in allcols[b2].items():
                if row[j]:
                    tot += x * y * row[j]
        return tot

    blocks = []
    for c, (lo, hi) in enumerate(offsets):
        for a in range(lo, hi):
            for b2 in range(n):
                if not (lo <= b2 < hi) and wentry(a, b2) != 0:
                    return False, "W has a nonzero entry outside the diagonal blocks"
        blocks.append([[wentry(a, b2) for b2 in range(lo, hi)] for a in range(lo, hi)])
    for c, B in enumerate(blocks):
        if not B:
            continue
        okb, msgb = verify_exact_rational_psd(B)
        if not okb:
            return False, f"block {c} not PSD: {msgb}"
    return True, "PSD by congruence with the symmetry-adapted basis: G invariant, U invertible, W block diagonal, blocks of sizes " + ", ".join(str(len(B)) for B in blocks) + " PSD by exact LDL^T over Q"


def verify_rational_symmetric(path):
    """Rational certificate in custom letters: identity over Q and exact LDL^T (qc_lab.oracles)."""
    from qc_lab.oqp1_facets import gram_identity_residuals
    from qc_lab.oracles import verify_exact_rational_psd

    c = json.loads(Path(path).read_text())
    k = c["class"]
    table = json.loads((ROOT / "data" / "oqp1_facets" / "table2_facets.json").read_text())
    row = next(r for r in table["classes"] if r["class"] == k)
    F = functional_from_row(row["g_tex"], row["ells_tex"])
    expr = [[parse_expr(d) for d in row_] for row_ in c["alice_expressions"]]
    poly = polynomial_with_letters(F, expr)
    basis = [(tuple(tuple(l) for l in w[0]), tuple(w[1])) for w in c["basis"]]
    n = len(basis)
    G = [[Fraction(0)] * n for _ in range(n)]
    for i, r_ in enumerate(c["gram_upper"]):
        for jj, e in enumerate(r_):
            G[i][i + jj] = Fraction(e)
            G[i + jj][i] = G[i][i + jj]
    lam = Fraction(c["lam"])
    res = gram_identity_residuals(poly, basis, G, lam)
    if res:
        ok, msg = False, f"identity fails on {len(res)} words"
    elif c.get("symmetry_generators"):
        ok, msg = psd_by_symmetry_blocks(basis, G, c["symmetry_generators"])
    else:
        ok, msg = verify_exact_rational_psd(G)
    t1 = json.loads((ROOT / "data" / "oqp1_facets" / "t1_results.json").read_text())
    ach = Fraction(next(r for r in t1["classes"] if r["class"] == k)["achievable"]["value"])
    return {
        "class": k,
        "file": Path(path).name,
        "level": c["level"],
        "gram_size": n,
        "symmetry_block_sizes": c.get("symmetry_block_sizes"),
        "letter_expressions_valid": elimination_valid(expr),
        "lam": f"{lam.numerator}/{lam.denominator}",
        "verified": bool(ok and elimination_valid(expr)),
        "message": msg,
        "achievable_value_t1": f"{ach.numerator}/{ach.denominator}",
        "gap": f"{(ach - lam).numerator}/{(ach - lam).denominator}",
    }


def main() -> None:
    args = sys.argv[1:]
    out_dir = Path(args[args.index("--out-dir") + 1]) if "--out-dir" in args else DATA
    res = {"b1_class5": verify_class5()}
    print(json.dumps(res["b1_class5"]), flush=True)
    res["rational_symmetric"] = []
    rd = DATA / "symmetric_certificates"
    for path in sorted(rd.glob("class*_symmetric.json")) if rd.exists() else []:
        r = verify_rational_symmetric(path)
        res["rational_symmetric"].append(r)
        print(json.dumps({k: v for k, v in r.items() if k != "message"}), flush=True)
    (out_dir / "phase3_results.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
