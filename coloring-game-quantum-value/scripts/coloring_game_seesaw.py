"""Seesaw lower bounds (floating point, evidence only) for the K_n colouring game.

Alternates: state = top eigenvector of the Bell operator; Alice's and Bob's POVMs = optimal for the
other side (one small SDP per input).  POVM strategies are finite-dimensional quantum strategies
(Naimark), so every value found is a numerical lower bound on the tensor-product value.

    uv run --no-project --python 3.12 --with numpy --with scipy --with cvxpy --with clarabel \\
        python scripts/coloring_game_seesaw.py --n 4 --m 3 --dims 2 3 4 --restarts 8 --p 1/20 4/31 \\
        --out data/coloring_game/seesaw_n4_m3.json
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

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
    def __init__(self, d, m):
        import cvxpy as cp

        self.M = [cp.Parameter((d, d), hermitian=True) for _ in range(m)]
        self.A = [cp.Variable((d, d), hermitian=True) for _ in range(m)]
        cons = [a >> 0 for a in self.A] + [sum(self.A) == np.eye(d)]
        self.prob = cp.Problem(cp.Maximize(cp.real(sum(cp.trace(self.A[a] @ self.M[a]) for a in range(m)))), cons)

    def solve(self, Ms):
        for par, val in zip(self.M, Ms):
            par.value = (val + val.conj().T) / 2
        self.prob.solve(solver="CLARABEL")
        return [(a.value + a.value.conj().T) / 2 for a in self.A]


def rand_pvm(d, m, rng):
    X = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    Q, _ = np.linalg.qr(X)
    lab = rng.integers(0, m, size=d)
    return [Q[:, lab == a] @ Q[:, lab == a].conj().T for a in range(m)]


def fourier_init(n, m, d, rng, noise=0.3):
    _, A, B = fourier_strategy(n, m)

    def emb(pvm):
        out = [np.zeros((d, d), complex) for _ in range(m)]
        for a in range(m):
            out[a][:m, :m] = np.array([[complex(v) for v in row] for row in pvm[a]])
        extra = rng.integers(0, m)
        for k in range(m, d):
            out[extra][k, k] = 1
        H = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        w, V = np.linalg.eigh((H + H.conj().T) * noise)
        U = V @ np.diag(np.exp(1j * w)) @ V.conj().T
        return [U @ P @ U.conj().T for P in out]

    return [emb(p) for p in A], [emb(p) for p in B]


def mixed_init(n, m, d, rng, noise=0.3, fourier_block=True):
    """Section 4.1 PVMs on the first m dimensions (if fourier_block) and the deterministic dumping
    strategy of Section 4.5 on the others, rotated by a random unitary of size `noise`."""
    _, A, B = fourier_strategy(n, m)
    start = m if (fourier_block and d > m) else 0

    def emb(pvm, x, side):
        out = [np.zeros((d, d), complex) for _ in range(m)]
        if start:
            for a in range(m):
                out[a][:m, :m] = np.array([[complex(v) for v in row] for row in pvm[a]])
        c = x if x < m - 2 else (m - 2 if side == 0 else m - 1)
        for k in range(start, d):
            out[c][k, k] = 1
        H = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        w, V = np.linalg.eigh((H + H.conj().T) * noise)
        U = V @ np.diag(np.exp(1j * w)) @ V.conj().T
        return [U @ P @ U.conj().T for P in out]

    return [emb(A[x], x, 0) for x in range(n)], [emb(B[y], y, 1) for y in range(n)]


def bell_value(C, psi, A, B):
    n, _, m, _ = C.shape
    tot = 0.0
    for x in range(n):
        for y in range(n):
            for a in range(m):
                for b in range(m):
                    if C[x, y, a, b]:
                        tot += C[x, y, a, b] * np.real(psi.conj() @ np.kron(A[x][a], B[y][b]) @ psi)
    return tot


def run(C, d, rng, init, sA, sB, iters=300, tol=1e-12):
    n, _, m, _ = C.shape
    if init == "fourier" and d >= m:
        A, B = fourier_init(n, m, d, rng)
    elif init == "mixed" and d > m:
        A, B = mixed_init(n, m, d, rng)
    elif init == "dump":
        A, B = mixed_init(n, m, d, rng, fourier_block=False)
    else:
        A = [rand_pvm(d, m, rng) for _ in range(n)]
        B = [rand_pvm(d, m, rng) for _ in range(n)]
    last = -1.0
    for _ in range(iters):
        W = sum(C[x, y, a, b] * np.kron(A[x][a], B[y][b]) for x in range(n) for y in range(n) for a in range(m) for b in range(m) if C[x, y, a, b])
        _, V = np.linalg.eigh((W + W.conj().T) / 2)
        psi = V[:, -1]
        rho = np.outer(psi, psi.conj()).reshape(d, d, d, d)
        for x in range(n):
            A[x] = sA.solve([np.einsum("ijkl,lj->ik", rho, sum(C[x, y, a, b] * B[y][b] for y in range(n) for b in range(m))) for a in range(m)])
        for y in range(n):
            B[y] = sB.solve([np.einsum("ijkl,ki->jl", rho, sum(C[x, y, a, b] * A[x][a] for x in range(n) for a in range(m))) for b in range(m)])
        val = bell_value(C, psi, A, B)
        if abs(val - last) < tol:
            break
        last = val
    return val


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--dims", type=int, nargs="+", required=True)
    ap.add_argument("--restarts", type=int, default=8)
    ap.add_argument("--inits", nargs="+", default=["random", "fourier"])
    ap.add_argument("--p", nargs="+", required=True)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    n, m = args.n, args.m
    rng = np.random.default_rng(args.seed)
    path = Path(args.out)
    rec = json.loads(path.read_text()) if path.exists() else {"n": n, "m": m, "method": "seesaw over POVMs, CLARABEL per-input SDPs", "seed": args.seed, "runs": []}
    for d in args.dims:
        sA, sB = POVMStep(d, m), POVMStep(d, m)
        for s in args.p:
            p = Fraction(s)
            C = game(n, m, float(p))
            for init in args.inits:
                t = time.time()
                vals = [run(C, d, rng, init, sA, sB) for _ in range(args.restarts)]
                sync = float(synchronous_quantum_value(n, m, p))
                dump = float(1 - p + p * Fraction(m - 2, n))
                r = {"d": d, "p": str(p), "init": init, "restarts": args.restarts, "best": max(vals), "sync_value": sync, "dump_value": dump, "best_minus_max_lower": max(vals) - max(sync, dump), "seconds": round(time.time() - t, 1)}
                rec["runs"].append(r)
                path.write_text(json.dumps(rec, indent=1) + "\n")
                print(json.dumps(r), flush=True)


if __name__ == "__main__":
    main()
