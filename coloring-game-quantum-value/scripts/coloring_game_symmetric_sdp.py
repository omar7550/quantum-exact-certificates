"""Symmetry-reduced NPA dual for the K_n colouring game (search tool; floating point allowed here).

Run through the search environment, e.g.
    uv run --no-project --python 3.12 --with numpy --with scipy --with cvxpy --with clarabel \
        python scripts/coloring_game_symmetric_sdp.py 4 3 1+AB 1/20 1/10

Parametrisation.  Let U be the redundant NPA basis (all m colours as letters), on which
G = S_n x S_m x Z_2 acts by permutations, and C = npa_basis(n, m, level) the canonical basis, which is
a subset of U.  T (|C| x |U|) expands each redundant word in C.  For an orbit O of unordered pairs
{u, v} in U x U, M_O = T E_O T^T with E_O the 0/1 indicator of O.  Every invariant Gram matrix in the
canonical basis is G(g) = sum_O g_O M_O, and its SOS polynomial is sum_O g_O Pol_O with
Pol_O = sum_{(u,v) in O} expand(u^dagger v).  The dual SDP is
    min lam  s.t.  sum_O g_O Pol_O = lam - W,  G(g) >= 0.
"""

from __future__ import annotations

import sys
import time
from fractions import Fraction
from pathlib import Path

import os

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOLVER = os.environ.get("COLORING_SDP_SOLVER", "CLARABEL")  # CLARABEL (interior point) or SCS (first order)
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.coloring_game import (  # noqa: E402
    ONE,
    dagger,
    expand,
    game_polynomial,
    group_elements,
    mono_mul,
    npa_basis,
)


def redundant_basis(n: int, m: int, level: str):
    """Redundant words as (alice letters, bob letters) tuples, all colours allowed."""
    A1 = [((x, a),) for x in range(n) for a in range(m)]
    A2 = [((x, a), (x2, a2)) for x in range(n) for a in range(m) for x2 in range(n) if x2 != x for a2 in range(m)]
    U = [((), ())]
    U += [(w, ()) for w in A1] + [((), w) for w in A1]
    if level in ("1+AB", "2", "1+AB+AAB"):
        U += [(u, v) for u in A1 for v in A1]
    if level == "2":
        U += [(w, ()) for w in A2] + [((), w) for w in A2]
    if level == "1+AB+AAB":
        U += [(u, v) for u in A2 for v in A1] + [(u, v) for u in A1 for v in A2]
    return U


def act_word(g, w):
    sigma, tau, s = g
    al = tuple((sigma[x], tau[a]) for x, a in w[0])
    bl = tuple((sigma[y], tau[b]) for y, b in w[1])
    return (bl, al) if s else (al, bl)


def red_product(u, v):
    """u^dagger v for redundant words: returns redundant (alice letters, bob letters) or None."""
    from qc_lab.coloring_game import concat_reduce

    a = concat_reduce(tuple(reversed(u[0])), v[0])
    if a is None:
        return None
    b = concat_reduce(tuple(reversed(u[1])), v[1])
    if b is None:
        return None
    return (a, b)


class SymmetricNPA:
    def __init__(self, n: int, m: int, level: str, log=print):
        t0 = time.time()
        self.n, self.m, self.level = n, m, level
        self.U = redundant_basis(n, m, level)
        self.C = npa_basis(n, m, level)
        self.cidx = {c: i for i, c in enumerate(self.C)}
        uidx = {u: i for i, u in enumerate(self.U)}
        G = list(group_elements(n, m))
        # orbits of unordered pairs
        self.orbit_of = {}
        self.orbits = []
        nU = len(self.U)
        perm = [[uidx[act_word(g, u)] for u in self.U] for g in G]
        for i in range(nU):
            for j in range(i, nU):
                if (i, j) in self.orbit_of:
                    continue
                k = len(self.orbits)
                mem = set()
                for pg in perm:
                    a, b = pg[i], pg[j]
                    if a > b:
                        a, b = b, a
                    mem.add((a, b))
                for pr in mem:
                    self.orbit_of[pr] = k
                self.orbits.append(sorted(mem))
        # expansion matrix T
        self.T = np.zeros((len(self.C), nU))
        self.T_exact = []
        for j, u in enumerate(self.U):
            col = expand(u[0], u[1], m)
            self.T_exact.append(col)
            for mono, c in col.items():
                self.T[self.cidx[mono], j] = float(c)
        # polynomials of the orbits
        self.monos = {}
        cols = []
        for O in self.orbits:
            pol = {}
            for a, b in O:
                pairs = [(a, b)] if a == b else [(a, b), (b, a)]
                for i, j in pairs:
                    w = red_product(self.U[i], self.U[j])
                    if w is None:
                        continue
                    for mono, c in expand(w[0], w[1], m).items():
                        pol[mono] = pol.get(mono, 0) + c
            pol = {k: v for k, v in pol.items() if v != 0}
            cols.append(pol)
            for mono in pol:
                if mono not in self.monos:
                    self.monos[mono] = len(self.monos)
        self.pols = cols
        self.Q = np.zeros((len(self.monos), len(self.orbits)))
        for k, pol in enumerate(cols):
            for mono, c in pol.items():
                self.Q[self.monos[mono], k] = float(c)
        # matrices M_O = T E_O T^T
        self.M = []
        for O in self.orbits:
            E = np.zeros((nU, nU))
            for a, b in O:
                E[a, b] = 1.0
                E[b, a] = 1.0
            self.M.append(self.T @ E @ self.T.T)
        log(f"[sym] n={n} m={m} level={level}: |U|={nU} |C|={len(self.C)} |G|={len(G)} orbits={len(self.orbits)} monomials={len(self.monos)} ({time.time()-t0:.1f}s)")

    def target(self, p):
        W = game_polynomial(self.n, self.m, Fraction(p))
        b = np.zeros(len(self.monos))
        for mono, c in W.items():
            if mono not in self.monos:
                raise ValueError(f"monomial {mono} of W not reachable")
            b[self.monos[mono]] -= float(c)
        return b

    def reduced_system(self):
        """Orthonormal row compression of [Q | -e_one] so that equality constraints are independent."""
        e1 = np.zeros((len(self.monos), 1))
        e1[self.monos[ONE], 0] = -1.0
        A = np.hstack([self.Q, e1])
        Uq, s, _ = np.linalg.svd(A, full_matrices=False)
        r = int((s > 1e-9 * s[0]).sum())
        return Uq[:, :r], A

    def solve(self, p, lam_fixed=None, kernel=None, margin=False):
        import cvxpy as cp

        R, A = self.reduced_system()
        b = self.target(p)
        sc = np.array([max(1.0, np.abs(M).max()) for M in self.M])  # column scaling for the solver
        Ms = [M / c for M, c in zip(self.M, sc)]
        Ag = A[:, :-1] / sc
        nC = len(self.C)
        iu, ju = np.triu_indices(nC)
        lin = ju * nC + iu  # column-major index of (i, j), i <= j
        Mstack = np.array([M[iu, ju] for M in Ms]).T  # (#upper entries) x (#orbits)

        def gram_eq(Gm, h):
            return cp.vec(Gm, order="F")[lin] == Mstack @ h

        if not margin:
            h = cp.Variable(len(self.orbits))
            lam = cp.Variable()
            Gm = cp.Variable((len(self.C), len(self.C)), symmetric=True)
            cons = [R.T @ (Ag @ h + A[:, -1] * lam) == R.T @ b, gram_eq(Gm, h)]
            if lam_fixed is not None:
                cons.append(lam == float(lam_fixed))
            cons.append(Gm >> 0)
            prob = cp.Problem(cp.Minimize(lam), cons)
            if SOLVER == "SCS":
                prob.solve(solver="SCS", eps_abs=1e-8, eps_rel=1e-8, max_iters=60000)
            else:
                prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=500)
            out = {"status": prob.status, "lam": float(lam.value), "g": np.array(h.value) / sc}
            out["G"] = sum(out["g"][k] * self.M[k] for k in range(len(self.orbits)))
            return out
        # margin mode: lam fixed; maximise the smallest eigenvalue of G(g)
        if kernel is None:
            g = cp.Variable(len(self.orbits))
            t = cp.Variable()
            Gm = cp.Variable((len(self.C), len(self.C)), symmetric=True)
            cons = [R.T @ (Ag @ g) == R.T @ (b - A[:, -1] * float(lam_fixed)), gram_eq(Gm, g), Gm - t * np.eye(len(self.C)) >> 0, t <= 1]
            prob = cp.Problem(cp.Maximize(t), cons)
            if SOLVER == "SCS":
                prob.solve(solver="SCS", eps_abs=1e-8, eps_rel=1e-8, max_iters=60000)
            else:
                prob.solve(solver="CLARABEL", tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, max_iter=500)
            out = {"status": prob.status, "lam": float(lam_fixed), "g": np.array(g.value) / sc, "t": float(t.value)}
            out["G"] = sum(out["g"][k] * self.M[k] for k in range(len(self.orbits)))
            return out
        nO = len(self.orbits)
        rows = [R.T @ A[:, :-1]]
        rhs = [R.T @ (b - A[:, -1] * float(lam_fixed))]
        if kernel is not None:
            for kvec in kernel:
                rows.append(np.array([self.M[k] @ kvec for k in range(nO)]).T)
                rhs.append(np.zeros(len(self.C)))
        E = np.vstack(rows)
        f = np.concatenate(rhs)
        gp, *_ = np.linalg.lstsq(E, f, rcond=None)
        resid = np.linalg.norm(E @ gp - f)
        U_, s_, Vt = np.linalg.svd(E)
        r = int((s_ > 1e-9 * s_[0]).sum())
        Nb = Vt[r:].T
        if kernel is not None and len(kernel):
            Kmat = np.array(kernel).T
            qk, _ = np.linalg.qr(Kmat)
            rk = np.linalg.matrix_rank(Kmat)
            P = np.eye(len(self.C)) - qk[:, :rk] @ qk[:, :rk].T
            w, V = np.linalg.eigh(P)
            Z = V[:, w > 0.5]
        else:
            Z = np.eye(len(self.C))
        Mz = [(Z.T @ M @ Z + (Z.T @ M @ Z).T) / 2 for M in self.M]
        H0 = sum(gp[k] * Mz[k] for k in range(nO))
        Hb = [sum(Nb[k, j] * Mz[k] for k in range(nO)) for j in range(Nb.shape[1])]
        z = cp.Variable(Nb.shape[1])
        t = cp.Variable()
        nz_ = Z.shape[1]
        H = cp.Variable((nz_, nz_), symmetric=True)
        iz, jz = np.triu_indices(nz_)
        linz = jz * nz_ + iz
        Hstack = np.array([Hj[iz, jz] for Hj in Hb]).T if Hb else np.zeros((len(iz), 0))
        cons = [cp.vec(H, order="F")[linz] == H0[iz, jz] + Hstack @ z, H - t * np.eye(nz_) >> 0, t <= 1]
        prob = cp.Problem(cp.Maximize(t), cons)
        if SOLVER == "SCS":
            prob.solve(solver="SCS", eps_abs=1e-8, eps_rel=1e-8, max_iters=60000)
        else:
            prob.solve(solver="CLARABEL", tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, max_iter=500)
        g = gp + Nb @ np.array(z.value)
        out = {"status": prob.status, "lam": float(lam_fixed), "g": g, "t": float(t.value), "resid": float(resid), "free": Nb.shape[1], "rank_eq": r}
        out["G"] = sum(g[k] * self.M[k] for k in range(nO))
        return out


def main():
    n, m, level = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    S = SymmetricNPA(n, m, level)
    q = Fraction(n - m, m * (n - 1))
    for s in sys.argv[4:]:
        p = Fraction(s)
        t = time.time()
        res = S.solve(p)
        lam = res["lam"]
        sync = p + (1 - p) * (1 - q)
        dump = 1 - p + p * (m - 2) / n
        ev = np.linalg.eigvalsh(res["G"])
        print(
            f"p={p} ({float(p):.6f}) {res['status']} npa={lam:.10f} sync={float(sync):.10f} dump={float(dump):.10f} "
            f"npa-max={lam - max(float(sync), float(dump)):.3e} (1-npa)/p={(1 - lam) / float(p):.8f} "
            f"rank~{int((ev > 1e-7).sum())}/{len(ev)} mineig={ev.min():.2e} ({time.time() - t:.1f}s)",
            flush=True,
        )


if __name__ == "__main__":
    main()
