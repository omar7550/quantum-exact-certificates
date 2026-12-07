"""Fast seesaw lower bounds (floating point, evidence only) for the K_n colouring game.

Same alternation as ``coloring_game_seesaw.py`` (state = top eigenvector of the Bell operator; each
party's POVMs optimal against the other side), with each POVM step solved by Clarabel directly on the
real embedding [[X, -Y], [Y, X]] of a Hermitian POVM element X + iY.  POVM strategies are
finite-dimensional quantum strategies (Naimark), so every value is a numerical lower bound on the
tensor-product value.  Optional --pvm rounds the final POVMs to PVMs (eigenprojections of the largest
element) and re-optimises the state.

    uv run --no-project --python 3.12 --with numpy --with scipy --with clarabel \\
        python scripts/coloring_game_seesaw_fast.py --n 4 --m 3 --dims 4 5 6 --restarts 20 --p 4/31 \\
        --out seesaw_example.json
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

from qc_lab.coloring_game import fourier_strategy, synchronous_quantum_value  # noqa: E402


def game(n, m, p):
    C = np.zeros((n, n, m, m))
    for x in range(n):
        for y in range(n):
            for a in range(m):
                for b in range(m):
                    C[x, y, a, b] = (p / n) * (a == b) if x == y else (1 - p) / (n * (n - 1)) * (a != b)
    return C


class POVMStep:
    """max sum_a Re tr(M_a A_a) over POVMs {A_a} on C^d (Clarabel, real embedding)."""

    def __init__(self, d: int, m: int):
        import clarabel

        self.clarabel = clarabel
        self.d, self.m = d, m
        self.xi = {}
        k = 0
        for i in range(d):
            for j in range(i, d):
                self.xi[(i, j)] = k
                k += 1
        self.yi = {}
        for i in range(d):
            for j in range(i + 1, d):
                self.yi[(i, j)] = k
                k += 1
        self.npar = k  # = d^2
        D = 2 * d
        # svec of the real embedding as a linear map of the parameters of one element
        rows, cols, vals = [], [], []
        r = 0
        for jj in range(D):
            for ii in range(jj + 1):
                s = 1.0 if ii == jj else math.sqrt(2.0)
                bi, i = divmod(ii, d)
                bj, j = divmod(jj, d)
                if bi == bj:  # X block
                    a, b = min(i, j), max(i, j)
                    rows.append(r)
                    cols.append(self.xi[(a, b)])
                    vals.append(s)
                elif i != j:  # off-diagonal block: entry (i, d + j) = -Y_ij, entry (d + i, j) = Y_ij
                    sign = -1.0 if bi == 0 else 1.0
                    if i < j:
                        rows.append(r)
                        cols.append(self.yi[(i, j)])
                        vals.append(sign * s)
                    else:
                        rows.append(r)
                        cols.append(self.yi[(j, i)])
                        vals.append(-sign * s)
                r += 1
        L = sp.csc_matrix((vals, (rows, cols)), shape=(r, self.npar))
        self.nsvec = r
        blocks = []
        for a in range(m):
            row = [None] * m
            row[a] = -L
            for b in range(m):
                if row[b] is None:
                    row[b] = sp.csc_matrix((r, self.npar))
            blocks.append(row)
        Acone = sp.bmat(blocks, format="csc")
        # equalities: sum_a X_a = I, sum_a Y_a = 0
        Aeq = sp.hstack([sp.identity(self.npar, format="csc")] * m, format="csc")
        beq = np.zeros(self.npar)
        for i in range(d):
            beq[self.xi[(i, i)]] = 1.0
        self.A = sp.vstack([Aeq, Acone], format="csc")
        self.b = np.concatenate([beq, np.zeros(m * r)])
        self.cones = [clarabel.ZeroConeT(self.npar)] + [clarabel.PSDTriangleConeT(D) for _ in range(m)]
        self.P = sp.csc_matrix((m * self.npar, m * self.npar))
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-10
        st.max_threads = 1
        self.settings = st

    def objective(self, Ms):
        q = np.zeros(self.m * self.npar)
        for a, M in enumerate(Ms):
            P, Q = M.real, M.imag
            off = a * self.npar
            for (i, j), k in self.xi.items():
                q[off + k] = -(P[i, i] if i == j else 2 * P[i, j])
            for (i, j), k in self.yi.items():
                q[off + k] = -2 * Q[i, j]
        return q

    def solve(self, Ms):
        q = self.objective([(M + M.conj().T) / 2 for M in Ms])
        solver = self.clarabel.DefaultSolver(self.P, q, self.A, self.b, self.cones, self.settings)
        sol = solver.solve()
        self.last_status = str(sol.status)
        x = np.array(sol.x)
        out = []
        for a in range(self.m):
            off = a * self.npar
            X = np.zeros((self.d, self.d))
            Y = np.zeros((self.d, self.d))
            for (i, j), k in self.xi.items():
                X[i, j] = X[j, i] = x[off + k]
            for (i, j), k in self.yi.items():
                Y[i, j] = x[off + k]
                Y[j, i] = -x[off + k]
            out.append(X + 1j * Y)
        return out


def bell(C, A, B):
    n, _, m, _ = C.shape
    d = A[0][0].shape[0]
    W = np.zeros((d * d, d * d), complex)
    for x in range(n):
        for y in range(n):
            for a in range(m):
                for b in range(m):
                    if C[x, y, a, b]:
                        W += C[x, y, a, b] * np.kron(A[x][a], B[y][b])
    return (W + W.conj().T) / 2


def value(C, psi, A, B):
    return float(np.real(psi.conj() @ bell(C, A, B) @ psi))


def rand_pvm(d, m, rng):
    X = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Q, _ = np.linalg.qr(X)
    lab = rng.integers(0, m, size=d)
    return [Q[:, lab == a] @ Q[:, lab == a].conj().T for a in range(m)]


def trine_init(n, m, d, rng, noise=0.05):
    """(5,4) only: the exact trine-dumping strategy (k = 11/14) of qc_lab.coloring_game_strategies, embedded in C^d
    (extra dimensions get colour 0 for Alice and 3 for Bob) and rotated by a random unitary of size `noise`."""
    from qc_lab.coloring_game_strategies import ellipse_point, trine_dump_strategy_5_4

    if (n, m) != (5, 4) or d < 3:
        raise ValueError("trine initialisation needs (n, m) = (5, 4) and d >= 3")
    _, A, B = trine_dump_strategy_5_4(*ellipse_point(Fraction(11, 14)))

    def emb(pvm, extra):
        out = [np.zeros((d, d), complex) for _ in range(m)]
        for a in range(m):
            out[a][:3, :3] = np.array([[complex(v) for v in row] for row in pvm[a]])
        for k in range(3, d):
            out[extra][k, k] = 1
        H = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        w, V = np.linalg.eigh((H + H.conj().T) * noise)
        U = V @ np.diag(np.exp(1j * w)) @ V.conj().T
        return [U @ P @ U.conj().T for P in out]

    return [emb(A[x], 0) for x in range(n)], [emb(B[y], 3) for y in range(n)]


def init_strategy(n, m, d, rng, init, noise=0.3):
    if init == "trine":
        return trine_init(n, m, d, rng)
    if init == "random" or (init in ("fourier", "mixed") and d < m):
        return [rand_pvm(d, m, rng) for _ in range(n)], [rand_pvm(d, m, rng) for _ in range(n)]
    _, A, B = fourier_strategy(n, m)
    start = m if init in ("fourier", "mixed") else 0

    def emb(pvm, x, side):
        out = [np.zeros((d, d), complex) for _ in range(m)]
        if start:
            for a in range(m):
                out[a][:m, :m] = np.array([[complex(v) for v in row] for row in pvm[a]])
        if init == "fourier":
            c = rng.integers(0, m)
        else:
            c = x if x < m - 2 else (m - 2 if side == 0 else m - 1)
        for k in range(start, d):
            out[c][k, k] = 1
        H = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        w, V = np.linalg.eigh((H + H.conj().T) * noise)
        U = V @ np.diag(np.exp(1j * w)) @ V.conj().T
        return [U @ P @ U.conj().T for P in out]

    return [emb(A[x], x, 0) for x in range(n)], [emb(B[y], y, 1) for y in range(n)]


def make_povm(Ps):
    """Nearest valid POVM: PSD parts, then S^{-1/2} A_a S^{-1/2} with S = sum_a A_a (S > 0 is checked)."""
    out = []
    for P in Ps:
        H = (P + P.conj().T) / 2
        w, V = np.linalg.eigh(H)
        out.append((V * np.clip(w, 0, None)) @ V.conj().T)
    S = sum(out)
    w, V = np.linalg.eigh((S + S.conj().T) / 2)
    if w.min() <= 1e-12:
        raise ValueError("POVM repair failed: singular sum")
    R = (V * w ** -0.5) @ V.conj().T
    return [R @ A @ R for A in out]


def povm_defect(Ps):
    d = Ps[0].shape[0]
    S = sum(Ps)
    herm = max(np.abs(P - P.conj().T).max() for P in Ps)
    neg = max(-np.linalg.eigvalsh((P + P.conj().T) / 2).min() for P in Ps)
    return max(herm, neg, np.abs(S - np.eye(d)).max())


def validated_value(C, A, B):
    """Value of the strategy after replacing every measurement by its nearest valid POVM, with the optimal
    state for those measurements (top eigenvector), and the largest defect before the repair."""
    defect = max(povm_defect(P) for P in A + B)
    A2 = [make_povm(P) for P in A]
    B2 = [make_povm(P) for P in B]
    w, V = np.linalg.eigh(bell(C, A2, B2))
    return float(w[-1]), V[:, -1], A2, B2, float(defect)


def seesaw(C, d, rng, init, step, iters=400, tol=1e-11):
    n, _, m, _ = C.shape
    A, B = init_strategy(n, m, d, rng, init)
    last = -1.0
    for it in range(iters):
        w, V = np.linalg.eigh(bell(C, A, B))
        psi = V[:, -1]
        Psi = psi.reshape(d, d)
        for x in range(n):
            Ms = []
            for a in range(m):
                Bt = sum(C[x, y, a, b] * B[y][b] for y in range(n) for b in range(m))
                Ms.append(Psi @ Bt.T @ Psi.conj().T)
            A[x] = step.solve(Ms)
        for y in range(n):
            Ms = []
            for b in range(m):
                At = sum(C[x, y, a, b] * A[x][a] for x in range(n) for a in range(m))
                Ms.append((Psi.conj().T @ At @ Psi).T)
            B[y] = step.solve(Ms)
        val = value(C, psi, A, B)
        if abs(val - last) < tol:
            break
        last = val
    v, psi, A, B, defect = validated_value(C, A, B)
    seesaw.last_defect = defect
    return v, psi, A, B, it + 1


def describe(n, m, psi, A, B):
    """Schmidt coefficients (squared, sorted) and (xi, mu') of a strategy (floating point)."""
    d = A[0][0].shape[0]
    sv = np.linalg.svd(psi.reshape(d, d), compute_uv=False) ** 2
    xi = mu = 0.0
    for x in range(n):
        for y in range(n):
            for a in range(m):
                val = float(np.real(psi.conj() @ np.kron(A[x][a], B[y][a]) @ psi))
                if x == y:
                    xi += val
                else:
                    mu += val
    return {"best_schmidt_sq": [round(float(v), 10) for v in sv], "best_schmidt_rank": int((sv > 1e-8).sum()), "best_xi": xi, "best_mu_off": mu}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--dims", type=int, nargs="+", required=True)
    ap.add_argument("--restarts", type=int, default=10)
    ap.add_argument("--inits", nargs="+", default=["random", "fourier", "mixed", "dump"])
    ap.add_argument("--p", nargs="+", required=True)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--out", required=True)
    ap.add_argument("--save-best", default=None, help="npz file for the best strategy found (state, POVMs)")
    args = ap.parse_args()
    n, m = args.n, args.m
    rng = np.random.default_rng(args.seed)
    path = Path(args.out)
    rec = json.loads(path.read_text()) if path.exists() else {
        "n": n, "m": m, "method": "seesaw over POVMs, Clarabel per-input SDPs on the real embedding; final measurements repaired to valid POVMs and the value recomputed", "seed": args.seed, "runs": []}
    best_overall = None
    for d in args.dims:
        step = POVMStep(d, m)
        for s in args.p:
            p = Fraction(s)
            C = game(n, m, float(p))
            sync = float(synchronous_quantum_value(n, m, p))
            dump = float(1 - p + p * Fraction(m - 2, n))
            for init in args.inits:
                t = time.time()
                vals, defects, best_run = [], [], None
                for _ in range(args.restarts):
                    v, psi, A, B, its = seesaw(C, d, rng, init, step)
                    vals.append(v)
                    defects.append(seesaw.last_defect)
                    if best_run is None or v > best_run[0]:
                        best_run = (v, psi, A, B)
                    if best_overall is None or v - max(sync, dump) > best_overall[0]:
                        best_overall = (v - max(sync, dump), d, s, psi, A, B)
                r = {"d": d, "p": str(p), "init": init, "restarts": args.restarts, "best": max(vals), "sync_value": sync,
                     "dump_value": dump, "best_minus_max_lower": max(vals) - max(sync, dump),
                     "largest_povm_defect_before_repair": max(defects), "seconds": round(time.time() - t, 1)}
                r.update(describe(n, m, *best_run[1:]))
                rec["runs"].append(r)
                path.write_text(json.dumps(rec, indent=1) + "\n")
                print(json.dumps(r), flush=True)
    if args.save_best and best_overall is not None:
        gap, d, s, psi, A, B = best_overall
        np.savez(args.save_best, gap=gap, d=d, p=s, psi=psi, A=np.array(A), B=np.array(B))


if __name__ == "__main__":
    main()
