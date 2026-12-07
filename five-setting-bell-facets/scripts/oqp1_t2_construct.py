"""T2: a quantum behaviour of (2,5,3,2) that is nonlocal although each restriction to four of Bob's
settings is local.

Construction.  Let F >= 0 be a facet with all five Bob settings indispensable (class 10 of Table 2,
arXiv:2611.37893v1) and let p0 be the uniform mixture of its saturating deterministic strategies
(a point of the relative interior of the facet).  Let q be an exact quantum behaviour with F(q) < 0
(committed strategy).  For 0 < t < 1 the mixture p_t = (1 - t) p0 + t q is a quantum behaviour and
F(p_t) = t F(q) < 0.  For t small enough every restriction of p_t to four settings stays local; this
script picks t with linear programming and writes, for each of the five restrictions, an explicit
convex decomposition into deterministic strategies with exact rational weights.

Floating point (scipy HiGHS) is used only to choose t and to find the decompositions; the
decompositions are rounded, repaired exactly on a basis of 25 strategies, and checked exactly by
scripts/oqp1_certify.py.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.oqp1_facets import (  # noqa: E402
    behaviour_coordinates,
    behaviour_from_strategy,
    deterministic_behaviour,
    deterministic_strategies,
    functional_from_row,
    restrict_behaviour,
)

DATA = ROOT / "data" / "oqp1_facets"
SUBSETS = [tuple(s for s in range(5) if s != drop) for drop in range(4, -1, -1)]


def exact_solve(M, b):
    n = len(M)
    aug = [list(M[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if aug[r][c] != 0)
        aug[c], aug[p] = aug[p], aug[c]
        pv = aug[c][c]
        aug[c] = [e / pv for e in aug[c]]
        for r in range(n):
            if r != c and aug[r][c] != 0:
                f = aug[r][c]
                aug[r] = [e - f * g for e, g in zip(aug[r], aug[c])]
    return [aug[i][n] for i in range(n)]


def main() -> None:
    k = 10
    table = json.loads((DATA / "table2_facets.json").read_text())
    row = next(r for r in table["classes"] if r["class"] == k)
    F = functional_from_row(row["g_tex"], row["ells_tex"])
    strat = json.loads((DATA / "strategies" / f"class{k}.json").read_text())["strategy"]
    psi = [Fraction(v) for v in strat["psi"]]
    alice = [[[[Fraction(e) for e in r] for r in P] for P in meas] for meas in strat["alice"]]
    bob = [[[[Fraction(e) for e in r] for r in P] for P in meas] for meas in strat["bob"]]
    q, _ = behaviour_from_strategy(psi, alice, bob)
    sat = [(a, b) for a, b in deterministic_strategies(5) if F.det_value(a, b) == 0]
    w0 = Fraction(1, len(sat))
    p0 = [[[[Fraction(0)] * 2 for _ in range(3)] for _ in range(5)] for _ in range(2)]
    for a, b in sat:
        db = deterministic_behaviour(a, b)
        for x in range(2):
            for y in range(5):
                for aa in range(3):
                    for bb in range(2):
                        p0[x][y][aa][bb] += w0 * db[x][y][aa][bb]
    det4 = deterministic_strategies(4)
    Dcols = [behaviour_coordinates(deterministic_behaviour(a, b)) for a, b in det4]
    D = np.array([[1.0] + [float(v) for v in c] for c in Dcols]).T  # 25 x 144

    # t_max for each restriction: max t s.t. c(p0_S) + t (c(q_S) - c(p0_S)) = D mu, mu >= 0
    tmax = []
    for S in SUBSETS:
        c0 = np.array([1.0] + [float(v) for v in behaviour_coordinates(restrict_behaviour(p0, S))])
        cq = np.array([1.0] + [float(v) for v in behaviour_coordinates(restrict_behaviour(q, S))])
        A_eq = np.hstack([D, -(cq - c0)[:, None]])
        cost = np.zeros(D.shape[1] + 1)
        cost[-1] = -1.0
        res = linprog(cost, A_eq=A_eq, b_eq=c0, bounds=[(0, None)] * D.shape[1] + [(0, 1)], method="highs")
        tmax.append(float(res.x[-1]))
    t_star = min(tmax)
    # Exact t: a simple rational at about half of t_star.
    den = 10**6
    t = Fraction(int(t_star / 2 * den), den)
    pt = [[[[(1 - t) * p0[x][y][a][b] + t * q[x][y][a][b] for b in range(2)] for a in range(3)] for y in range(5)] for x in range(2)]
    restrictions = []
    for S in SUBSETS:
        cS = [Fraction(1)] + behaviour_coordinates(restrict_behaviour(pt, S))
        cf = np.array([float(v) for v in cS])
        # maximise the smallest weight
        nV = D.shape[1]
        A_eq = np.hstack([D, np.zeros((D.shape[0], 1))])
        A_ub = np.hstack([-np.eye(nV), np.ones((nV, 1))])  # eta - mu_i <= 0
        cost = np.zeros(nV + 1)
        cost[-1] = -1.0
        res = linprog(cost, A_ub=A_ub, b_ub=np.zeros(nV), A_eq=A_eq, b_eq=cf, bounds=[(0, None)] * nV + [(0, 1)], method="highs")
        mu = res.x[:nV]
        eta = res.x[-1]
        muq = [Fraction(round(m * 2**40), 2**40) for m in mu]
        # exact repair on 25 columns with the largest weights that are linearly independent
        order = np.argsort(-mu)
        basis_cols = []
        Mrank = np.zeros((25, 0))
        for idx in order:
            cand = np.hstack([Mrank, D[:, [idx]]])
            if np.linalg.matrix_rank(cand) > Mrank.shape[1]:
                Mrank = cand
                basis_cols.append(int(idx))
            if len(basis_cols) == 25:
                break
        Dq = [[Fraction(1)] + list(map(Fraction, c)) for c in Dcols]
        resid = list(cS)
        for j, m in enumerate(muq):
            if m:
                for r in range(25):
                    resid[r] -= m * Dq[j][r]
        MB = [[Dq[j][r] for j in basis_cols] for r in range(25)]
        delta = exact_solve(MB, resid)
        for j, dl in zip(basis_cols, delta):
            muq[j] += dl
        assert all(m >= 0 for m in muq), "repair produced a negative weight"
        decomposition = [[list(a), list(b), f"{m.numerator}/{m.denominator}"] for (a, b), m in zip(det4, muq) if m != 0]
        restrictions.append({"settings": list(S), "lp_min_weight_float": float(eta), "decomposition": decomposition})
        print(S, "eta", eta, "terms", len(decomposition), flush=True)
    out = {
        "description": "p_t = (1 - t) p0 + t q for the class-10 facet of Table 2 of arXiv:2611.37893v1; p0 = uniform mixture of the saturating deterministic strategies listed below; q = behaviour of the committed exact quantum strategy.",
        "facet_class": k,
        "quantum_strategy_file": f"strategies/class{k}.json",
        "local_part": {"weight_each": f"{w0.numerator}/{w0.denominator}", "strategies": [[list(a), list(b)] for a, b in sat]},
        "t": f"{t.numerator}/{t.denominator}",
        "t_max_float_per_restriction": tmax,
        "restrictions": restrictions,
    }
    (DATA / "t2_construction.json").write_text(json.dumps(out) + "\n")
    print("t =", t, "t_star", t_star)


if __name__ == "__main__":
    main()
