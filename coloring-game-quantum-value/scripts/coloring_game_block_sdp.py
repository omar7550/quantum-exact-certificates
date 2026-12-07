"""Block-diagonal symmetric NPA dual for the K_n colouring game (search tool; floating point allowed here).

    uv run --no-project --python 3.12 --with numpy --with scipy --with clarabel \
        python scripts/coloring_game_block_sdp.py --n 4 --m 3 --level 2 --p 4/31

The certificate SDP  min lam  s.t.  sum_O g_O Pol_O = lam - W_p,  W_rho^T E(g) W_rho >= 0 for every
irreducible representation rho of S_n x S_m x Z_2 (see ``qc_lab.coloring_game_blocks``), solved with
Clarabel (interior point) directly.  Every solve is reported with Clarabel's primal and dual residuals,
the residual of the identity recomputed here, the smallest block eigenvalue and the sanity margin
lam - max(sync line, dump line), which a valid upper bound never makes negative.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.coloring_game import ONE, game_polynomial, synchronous_quantum_value  # noqa: E402
from qc_lab.coloring_game_blocks import LevelStructure  # noqa: E402

SQ2 = math.sqrt(2.0)


def svec_index(k: int):
    """(rows, cols, scale) of Clarabel's PSDTriangleCone ordering: upper triangle, column-major."""
    r, c, s = [], [], []
    for j in range(k):
        for i in range(j + 1):
            r.append(i)
            c.append(j)
            s.append(1.0 if i == j else SQ2)
    return np.array(r), np.array(c), np.array(s)


class BlockSDP:
    def __init__(self, n: int, m: int, level: str, log=print, deterministic_blocks: bool = True, select_orbits: bool | None = None):
        """deterministic_blocks: block bases from canonical columns (reproducible, used by certificates).
        select_orbits: keep only a set of orbit parameters whose blocks span the space of invariant forms
        on Z (the SOS polynomial depends only on the blocks); default when there are more than 1000 orbits."""
        from qc_lab.coloring_game_blocks import block_W, block_coefficients_for, choose_block_columns

        t0 = time.time()
        self.n, self.m, self.level = n, m, level
        self.S = LevelStructure(n, m, level, log=log)
        S = self.S
        if deterministic_blocks:
            chosen = choose_block_columns(S)
            S._blocks = [{"irrep": b["irrep"], "dim": b["dim"], "W": block_W(S, b["irrep"], b["cols"]), "cols": b["cols"]} for b in chosen]
            S._bcoef = [block_coefficients_for(S, b["W"]) for b in S._blocks]
            log(f"[blocks] deterministic: {len(chosen)} blocks, sum dim*size = {sum(b['dim'] * len(b['cols']) for b in chosen)} (|C| = {len(S.C)}) ({time.time() - t0:.1f}s)")
        self.blocks = S.block_bases()
        coef_all = S.block_coefficients()
        if select_orbits is None:
            select_orbits = S.n_orbits > 1000
        self.selected = bool(select_orbits)
        if select_orbits:
            from scipy.linalg import qr

            cols = []
            for C in coef_all:
                k = C.shape[1]
                iu, ju = np.triu_indices(k)
                cols.append(C[:, iu, ju].astype(float))
            F = np.hstack(cols).T  # D x n_orbits
            sv = np.linalg.svd(F, compute_uv=False)
            rk = int((sv > 1e-9 * sv[0]).sum())
            _, piv = qr(F, pivoting=True, mode="r")
            self.orbits = sorted(int(o) for o in piv[:rk])
            log(f"[orbits] selected {len(self.orbits)} of {S.n_orbits} orbit parameters (block space dimension {F.shape[0]}, rank {rk}) ({time.time() - t0:.1f}s)")
        else:
            self.orbits = list(range(S.n_orbits))
        self.nO = len(self.orbits)
        self.coef = [C[self.orbits] for C in coef_all]
        pols = S.orbit_polynomials(self.orbits)
        monos = {}
        for pol in pols:
            for k in pol:
                if k not in monos:
                    monos[k] = len(monos)
        if ONE not in monos:
            monos[ONE] = len(monos)
        self.monos = monos
        rows, cols_, vals = [], [], []
        for o, pol in enumerate(pols):
            for k, v in pol.items():
                rows.append(monos[k])
                cols_.append(o)
                vals.append(float(v))
        self.Q = sp.csr_matrix((vals, (rows, cols_)), shape=(len(monos), self.nO))
        # orthonormalised block bases for the numerics (congruent blocks)
        self.coef_num = []
        self.Qw = []
        for b, C in zip(self.blocks, self.coef):
            W = b["W"].astype(float)
            Qw, Rw = np.linalg.qr(W)
            self.Qw.append(Qw)
            Rinv = np.linalg.inv(Rw)
            # Qw = W Rinv, so Qw^T E Qw = Rinv^T (W^T E W) Rinv
            Cn = np.einsum("ji,ojk,kl->oil", Rinv, C.astype(float), Rinv)
            self.coef_num.append((Cn + np.transpose(Cn, (0, 2, 1))) / 2)
        e1 = sp.csr_matrix(([-1.0], ([monos[ONE]], [0])), shape=(len(monos), 1))
        A = sp.hstack([self.Q, e1]).tocsr()
        # independent rows of the identity (actual monomial rows, so that exact equations can be read off):
        # the rank comes from a Gaussian sketch of the row space; rows are then drawn at random until a subset
        # reaches that rank, and a pivoted QR keeps an independent subset
        from scipy.linalg import qr as _qr

        nzr = np.unique(A.nonzero()[0])
        rng = np.random.default_rng(12345)
        if len(nzr) <= 20000:
            cand = nzr
            full_rank = None
        else:
            Om = rng.standard_normal((min(len(nzr), self.nO + 60), len(nzr)))
            Sk = np.asarray(A[nzr].T @ Om.T).T  # (sketch rows) x (variables)
            sv = np.linalg.svd(Sk, compute_uv=False)
            full_rank = int((sv > 1e-10 * sv[0]).sum())
            take = min(len(nzr), max(4 * full_rank, 2000))
            one_row = monos[ONE]  # the only row containing lam: always a candidate
            while True:
                cand = np.unique(np.concatenate([rng.choice(nzr, size=take, replace=False), [one_row]]))
                svc = np.linalg.svd(A[cand].toarray(), compute_uv=False)
                if int((svc > 1e-10 * svc[0]).sum()) >= full_rank or take == len(nzr):
                    break
                take = min(len(nzr), 2 * take)
            log(f"[sdp] identity: {len(nzr)} monomial rows, sketched rank {full_rank}, {take} rows sampled ({time.time() - t0:.1f}s)")
        Ad = A[cand].toarray()
        _, Rr, pr = _qr(Ad.T, pivoting=True, mode="economic")
        diag = np.abs(np.diag(Rr))
        r = int((diag > 1e-10 * diag[0]).sum())
        self.id_rows = np.asarray(cand)[np.sort(pr[:r])]
        self.Aid = A[self.id_rows].toarray()
        self.eq_rank = r
        log(f"[sdp] monomials={len(monos)} identity rank={r} blocks={len(self.blocks)} variables={self.nO} ({time.time() - t0:.1f}s)")

    def full_params(self, g):
        """Orbit-parameter vector of length n_orbits from the selected-orbit variables."""
        out = np.zeros(self.S.n_orbits)
        out[self.orbits] = g
        return out

    def target(self, p) -> np.ndarray:
        W = game_polynomial(self.n, self.m, Fraction(p))
        b = np.zeros(len(self.monos))
        for mono, c in W.items():
            b[self.monos[mono]] -= float(c)
        return b

    SETTINGS_TRIES = ({}, {"equilibrate_enable": False}, {"static_regularization_constant": 1e-7})

    def _solve_blockvars(self, p, tol=1e-10, max_iter=300, settings=None, **kw):
        """min lam with the svec coordinates of the blocks as variables (used when the orbit variables were
        selected so that g -> blocks is a bijection: g = F^{-1} x)."""
        import clarabel

        if not hasattr(self, "_Finv"):
            rows, sizes = [], []
            for Cn in self.coef_num:
                k = Cn.shape[1]
                ri, ci, sc = svec_index(k)
                rows.append((Cn[:, ri, ci] * sc).T)
                sizes.append(k)
            F = np.vstack(rows)
            self._Finv = np.linalg.inv(F)
            self._sizes = sizes
        nO = self.nO
        b = self.target(p)[self.id_rows]
        Aeq = np.hstack([self.Aid[:, :nO] @ self._Finv, self.Aid[:, nO:nO + 1]])
        rs = np.maximum(np.abs(Aeq).max(axis=1), np.abs(b))
        rs[rs == 0] = 1.0
        Aeq, beq = Aeq / rs[:, None], b / rs
        nx = self._Finv.shape[0]
        A = sp.vstack([sp.csc_matrix(Aeq), sp.hstack([-sp.identity(nx), sp.csc_matrix((nx, 1))])]).tocsc()
        bb = np.concatenate([beq, np.zeros(nx)])
        cones = [clarabel.ZeroConeT(Aeq.shape[0])] + [clarabel.PSDTriangleConeT(k) for k in self._sizes]
        q = np.zeros(nx + 1)
        q[-1] = 1.0
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = tol
        st.max_iter = max_iter
        st.max_threads = 1
        for k, v in (settings or {}).items():
            setattr(st, k, v)
        t0 = time.time()
        sol = clarabel.DefaultSolver(sp.csc_matrix((nx + 1, nx + 1)), q, A, bb, cones, st).solve()
        x = np.array(sol.x)
        g = self._Finv @ x[:-1]
        lam = float(x[-1])
        out = {"status": str(sol.status), "lam": lam, "g": g, "iterations": int(sol.iterations), "r_prim": float(sol.r_prim),
               "r_dual": float(sol.r_dual), "obj_primal": float(sol.obj_val), "obj_dual": float(sol.obj_val_dual),
               "seconds": round(time.time() - t0, 2), "z": np.array(sol.z), "formulation": "block variables"}
        rhs = self.target(p)
        rhs[self.monos[ONE]] += lam
        out["identity_residual_inf"] = float(np.abs(self.Q @ g - rhs).max())
        mins = [float(np.linalg.eigvalsh(np.einsum("o,oij->ij", g, Cn)).min()) for Cn in self.coef_num]
        out["min_block_eig"] = min(mins)
        out["block_min_eigs"] = mins
        sync = float(synchronous_quantum_value(self.n, self.m, Fraction(p)))
        dump = float(1 - Fraction(p) + Fraction(p) * Fraction(self.m - 2, self.n))
        out["sync"], out["dump"] = sync, dump
        out["margin_over_max_lower"] = lam - max(sync, dump)
        return out

    def solve(self, p, **kw):
        """Solve with Clarabel's defaults; if the status is not Solved or the sanity margin is negative
        beyond 1e-8, retry without equilibration and then with a larger static regularisation (the
        problems are degenerate at points where the known strategies are optimal).  All tries are kept."""
        tries = []
        for extra in self.SETTINGS_TRIES:
            if self.selected and not kw:
                r = self._solve_blockvars(p, settings=extra)
            else:
                r = self._solve(p, settings=extra, **kw)
            r["settings"] = extra
            tries.append({k: r[k] for k in ("status", "lam", "r_prim", "r_dual", "settings")})
            ok = r["status"] == "Solved" and (kw.get("maximize_margin") or r["margin_over_max_lower"] > -1e-8)
            if ok:
                break
        r["tries"] = tries
        return r

    def _solve(self, p, lam_fixed=None, kernel_rows=None, maximize_margin=False, tol=1e-10, max_iter=300, settings=None, complements=None,
               extra_eq=None):
        """min lam (or, with lam fixed and maximize_margin, max t with blocks - t I >= 0).

        kernel_rows: optional list of (block index, vector) pairs; adds W_rho^T E(g) v = 0 equations
        (vectors in orthonormalised block coordinates)."""
        import clarabel

        nO = self.nO
        b = self.target(p)
        # variables: g (nO), lam, [t]
        nv = nO + 1 + (1 if maximize_margin else 0)
        A_blocks, b_blocks, cones = [], [], []
        # identity: R^T (Q g + e1 lam) = R^T b
        Aeq = self.Aid
        if lam_fixed is not None:
            rowfix = np.zeros((1, nO + 1))
            rowfix[0, nO] = 1.0
            Aeq = np.vstack([Aeq, rowfix])
            beq = np.concatenate([b[self.id_rows], [float(lam_fixed)]])
        else:
            beq = b[self.id_rows]
        if kernel_rows:
            extra = []
            for bi, v in kernel_rows:
                Cn = self.coef_num[bi]  # (nO, k, k)
                M = np.einsum("oij,j->io", Cn, v)  # k x nO
                extra.append(np.hstack([M, np.zeros((M.shape[0], 1))]))
            K = np.vstack(extra)
            # orthonormal row compression of the kernel equations
            uk, sk, vk = np.linalg.svd(K, full_matrices=False)
            rk = int((sk > 1e-9 * sk[0]).sum()) if len(sk) else 0
            Aeq = np.vstack([Aeq, vk[:rk] * 1.0])
            beq = np.concatenate([beq, np.zeros(rk)])
        if extra_eq is not None:
            # replace the identity rows by the given independent rows on (g, lam) (plus lam fixed)
            Ax, bx = extra_eq
            sc = np.maximum(np.abs(Ax).max(axis=1), 1e-300)
            Ax, bx = Ax / sc[:, None], bx / sc
            if lam_fixed is not None:
                rowfix = np.zeros((1, nO + 1))
                rowfix[0, nO] = 1.0
                Aeq = np.vstack([Ax, rowfix])
                beq = np.concatenate([bx, [float(lam_fixed)]])
            else:
                Aeq, beq = Ax, bx
        if maximize_margin:
            Aeq = np.hstack([Aeq, np.zeros((Aeq.shape[0], 1))])
        # row scaling of the equalities (a positive multiple of an equation is the same equation)
        rs = np.maximum(np.abs(Aeq).max(axis=1), np.abs(beq))
        rs[rs == 0] = 1.0
        Aeq, beq = Aeq / rs[:, None], beq / rs
        A_blocks.append(sp.csc_matrix(Aeq))
        b_blocks.append(beq)
        cones.append(clarabel.ZeroConeT(Aeq.shape[0]))
        for bi, Cn in enumerate(self.coef_num):
            if complements is not None:
                Zc = complements[bi]
                if Zc.shape[1] == 0:
                    continue
                Cn = np.einsum("ji,ojk,kl->oil", Zc, Cn, Zc)
            k = Cn.shape[1]
            ri, ci, sc = svec_index(k)
            # s = svec(B(g) - t I) = -A x  ->  A = -[svec(C_O)]_O  (and +svec(I) for t)
            Ab = np.zeros((len(ri), nv))
            Ab[:, :nO] = -(Cn[:, ri, ci] * sc).T
            if maximize_margin:
                Ab[:, nO + 1] = np.where(ri == ci, 1.0, 0.0)
            A_blocks.append(sp.csc_matrix(Ab))
            b_blocks.append(np.zeros(len(ri)))
            cones.append(clarabel.PSDTriangleConeT(k))
        if maximize_margin:
            # t <= 1
            Ab = np.zeros((1, nv))
            Ab[0, nO + 1] = 1.0
            A_blocks.append(sp.csc_matrix(Ab))
            b_blocks.append(np.array([1.0]))
            cones.append(clarabel.NonnegativeConeT(1))
        A = sp.vstack(A_blocks).tocsc()
        bb = np.concatenate(b_blocks)
        q = np.zeros(nv)
        if maximize_margin:
            q[nO + 1] = -1.0
        else:
            q[nO] = 1.0
        # column scaling of the orbit variables: h = colsc * g
        colsc = np.ones(nv)
        cmax = np.asarray(abs(A).max(axis=0).todense()).ravel()
        colsc[:nO] = np.where(cmax[:nO] > 0, cmax[:nO], 1.0)
        A = (A @ sp.diags(1.0 / colsc)).tocsc()
        q = q / colsc
        P = sp.csc_matrix((nv, nv))
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.tol_gap_abs = tol
        st.tol_gap_rel = tol
        st.tol_feas = tol
        st.max_iter = max_iter
        st.max_threads = 1  # the lab machine allows a few threads in total; Clarabel's default uses all cores
        for k, v in (settings or {}).items():
            setattr(st, k, v)
        t0 = time.time()
        solver = clarabel.DefaultSolver(P, q, A, bb, cones, st)
        sol = solver.solve()
        x = np.array(sol.x) / colsc
        g = x[:nO]
        lam = x[nO]
        out = {
            "status": str(sol.status),
            "lam": float(lam),
            "g": g,
            "iterations": int(sol.iterations),
            "r_prim": float(sol.r_prim),
            "r_dual": float(sol.r_dual),
            "obj_primal": float(sol.obj_val),
            "obj_dual": float(sol.obj_val_dual),
            "seconds": round(time.time() - t0, 2),
            "z": np.array(sol.z),
        }
        if maximize_margin:
            out["t"] = float(x[nO + 1])
        # recomputed residuals and block eigenvalues
        rhs = self.target(p)
        rhs[self.monos[ONE]] += lam
        res_id = self.Q @ g - rhs
        out["identity_residual_inf"] = float(np.abs(res_id).max())
        mins = []
        for Cn in self.coef_num:
            B = np.einsum("o,oij->ij", g, Cn)
            mins.append(float(np.linalg.eigvalsh(B).min()))
        out["min_block_eig"] = min(mins)
        out["block_min_eigs"] = mins
        sync = float(synchronous_quantum_value(self.n, self.m, Fraction(p)))
        dump = float(1 - Fraction(p) + Fraction(p) * Fraction(self.m - 2, self.n))
        out["sync"], out["dump"] = sync, dump
        out["margin_over_max_lower"] = float(lam) - max(sync, dump)
        return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--level", default="2")
    ap.add_argument("--p", nargs="+", required=True)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    B = BlockSDP(args.n, args.m, args.level)
    recs = []
    for s in args.p:
        r = B.solve(Fraction(s))
        r.pop("g")
        r.pop("z")
        r["p"] = s
        recs.append(r)
        print(json.dumps({k: v for k, v in r.items() if k != "block_min_eigs"}), flush=True)
    if args.out:
        Path(args.out).write_text(json.dumps(recs, indent=1) + "\n")


if __name__ == "__main__":
    main()
