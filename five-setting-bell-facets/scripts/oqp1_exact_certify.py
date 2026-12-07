"""Exact re-verification of the phase-2 claims from committed data (no floating point, no solver).

P1/P2: for each class k in data/oqp1_exact/strategy_class{k}.json and certificate_class{k}.json
  * the strategy (entries in Q(sqrt 2)) consists of orthogonal projectors summing to the identity and
    its value of F equals the target lam exactly in Q(sqrt 2)  => min F <= lam;
  * the certificate F - lam = sum G_uv u^dagger v holds as an identity of normal forms over Q(sqrt 2)
    and G is PSD by exact LDL^T over Q(sqrt 2) (signs decided by rational comparisons) => F >= lam
    for every commuting-operator behaviour.  Together: the quantum minimum of F equals lam.
P3: classes 3 and 5.  Two local post-processing maps T and T' (data/oqp1_exact/postprocessing_3_5.json)
  satisfy F5(T(p)) = F3(p) and F3(T'(p)) = F5(p) for every nonsignalling behaviour p; this is checked
  exactly on all 3^2 * 2^5 deterministic strategies (both sides are affine on the nonsignalling
  space, which the deterministic strategies affinely span).  Post-processing maps quantum behaviours
  to quantum behaviours, so the two quantum minima are equal.
P4 and the tightened intervals: rational certificates in data/oqp1_exact/rational_certificates/ are
  checked with the phase-1 verifier (exact LDL^T over Q).

Writes data/oqp1_exact/exact_results.json (or to --out-dir).
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.oqp1_exact import postprocess, real_strategy_behaviour, verify_gram_certificate_qs2  # noqa: E402
from qc_lab.oqp1_facets import (  # noqa: E402
    deterministic_behaviour,
    deterministic_strategies,
    functional_from_row,
    is_nonsignalling,
    verify_gram_certificate,
)
from qc_lab.qsqrt2 import QS2, parse_qs2, qs2_str  # noqa: E402

DATA = ROOT / "data" / "oqp1_exact"
ZERO, ONE = QS2.of(0), QS2.of(1)


def functionals():
    table = json.loads((ROOT / "data" / "oqp1_facets" / "table2_facets.json").read_text())
    return {r["class"]: (functional_from_row(r["g_tex"], r["ells_tex"]), r["m"]) for r in table["classes"]}


def value_qs2(F, p):
    """F on a behaviour with entries in Q(sqrt 2) (unused Bob settings may be absent)."""
    tot = QS2.of(F.const)
    for x in range(2):
        for a in range(3):
            if F.alpha[x][a]:
                tot = tot + QS2.of(F.alpha[x][a]) * (p[x][0][a][0] + p[x][0][a][1])
    for y in range(5):
        if F.beta[y]:
            tot = tot + QS2.of(F.beta[y]) * (p[0][y][0][1] + p[0][y][1][1] + p[0][y][2][1])
        for x in range(2):
            for a in range(3):
                if F.gamma[x][a][y]:
                    tot = tot + QS2.of(F.gamma[x][a][y]) * p[x][y][a][1]
    return tot


def p1_p2(fns):
    out = []
    for path in sorted(DATA.glob("strategy_class*.json"), key=lambda q: int(q.stem.replace("strategy_class", ""))):
        k = int(path.stem.replace("strategy_class", ""))
        F, m = fns[k]
        s = json.loads(path.read_text())
        psi = [parse_qs2(v) for v in s["psi"]]
        alice = [[[[parse_qs2(e) for e in row] for row in P] for P in meas] for meas in s["alice"]]
        bob = [[[[parse_qs2(e) for e in row] for row in P] for P in meas] for meas in s["bob"]]
        p, checks = real_strategy_behaviour(psi, alice, bob, ZERO, ONE)
        if len(bob) < max(y + 1 for y in range(5) if F.ell(y) is not None):
            raise SystemExit("strategy misses a Bob setting that F uses")
        val = value_qs2(F, p)
        target = parse_qs2(s["target"])
        c = json.loads((DATA / f"certificate_class{k}.json").read_text())
        basis = [(tuple(tuple(l) for l in w[0]), tuple(w[1])) for w in c["basis"]]
        n = len(basis)
        G = [[ZERO] * n for _ in range(n)]
        for i, row in enumerate(c["gram_upper"]):
            for jj, e in enumerate(row):
                G[i][i + jj] = parse_qs2(e)
                G[i + jj][i] = G[i][i + jj]
        lam = parse_qs2(c["lam"])
        ok, msg = verify_gram_certificate_qs2(F, basis, G, lam)
        out.append(
            {
                "class": k,
                "field": "Q(sqrt 2)",
                "strategy_dims": checks["dims"],
                "strategy_projective_and_complete": checks["projective_and_complete"],
                "strategy_value": qs2_str(val),
                "strategy_value_equals_target": val == target,
                "certificate_level": c["level"],
                "certificate_gram_size": n,
                "certificate_lam": qs2_str(lam),
                "certificate_verified": ok,
                "certificate_message": msg,
                "target": qs2_str(target),
                "lam_equals_target": lam == target,
                "proved_min_equals_target": bool(
                    checks["projective_and_complete"] and val == target and ok and lam == target
                ),
            }
        )
        print(json.dumps(out[-1]), flush=True)
    return out


def p3_equality(fns):
    d = json.loads((DATA / "postprocessing_3_5.json").read_text())
    F3, _ = fns[3]
    F5, _ = fns[5]

    def maps(spec):
        alice = [list(spec["alice"][x]) for x in range(2)]
        bob = [list(spec["bob"][y]) for y in range(5)]
        return alice, bob

    res = {}
    for name, (Fsrc, Fdst) in {"T": (F3, F5), "T_prime": (F5, F3)}.items():
        am, bm = maps(d[name])
        good = True
        count = 0
        for alpha, beta in deterministic_strategies(5):
            p = deterministic_behaviour(alpha, beta)
            q = postprocess(p, am, bm)
            good &= is_nonsignalling(q)
            good &= Fdst.value(q) == Fsrc.value(p)
            count += 1
        res[name] = {"identity_on_all_deterministic_strategies": bool(good), "n_checked": count}
    res["equal_quantum_minima_classes_3_5"] = all(v["identity_on_all_deterministic_strategies"] for v in res.values())
    print(json.dumps(res), flush=True)
    return res


def rational_certs(fns):
    out = []
    rd = DATA / "rational_certificates"
    if not rd.exists():
        return out
    for path in sorted(rd.glob("class*.json")):
        c = json.loads(path.read_text())
        k = c["class"]
        F, _ = fns[k]
        basis = [(tuple(tuple(l) for l in w[0]), tuple(w[1])) for w in c["basis"]]
        n = len(basis)
        G = [[Fraction(0)] * n for _ in range(n)]
        for i, row in enumerate(c["gram_upper"]):
            for jj, e in enumerate(row):
                G[i][i + jj] = Fraction(e)
                G[i + jj][i] = G[i][i + jj]
        lam = Fraction(c["lam"])
        ok, msg = verify_gram_certificate(F, basis, G, lam)
        rec = {"class": k, "file": path.name, "level": c["level"], "gram_size": n, "lam": f"{lam.numerator}/{lam.denominator}", "verified": ok}
        out.append(rec)
        print(json.dumps(rec), flush=True)
    return out


def main() -> None:
    args = sys.argv[1:]
    out_dir = DATA
    if "--out-dir" in args:
        out_dir = Path(args[args.index("--out-dir") + 1])
    fns = functionals()
    result = {"p1_p2": p1_p2(fns), "p3_equality": p3_equality(fns), "rational_certificates": rational_certs(fns)}
    (out_dir / "exact_results.json").write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
