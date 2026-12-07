"""Exact tight or strict block certificates for the K_n colouring game at NPA levels beyond 1+AB (search tool).

    uv run --no-project --python 3.12 --with numpy --with scipy --with clarabel \\
        python scripts/coloring_game_certify_blocks.py --n 4 --m 3 --level 2 --p 3/25 --lam dump --tight dump \\
        --out cert_example.json

--lam: a rational, or 'sync' / 'dump' for the exact value of the Section 4.1 strategy / of the dumping
strategy at p.  --tight: comma-separated strategy families whose moment vectors the Gram matrix must
annihilate ('sync': the Section 4.1 strategy with its images under S_n x S_m x Z_2 and its Galois
conjugates; 'dump': the deterministic dumping strategy of Section 4.5 with its images; 'hadamard4':
the one-parameter family of 4 x 4 complex Hadamard matrices).

Steps (floating point only to *find* the certificate; ``qc_lab.coloring_game_blocks.verify_block_certificate``
checks the written file exactly):
  1. invariant Gram matrices E(g) = sum_O g_O E_O on the redundant words, blocks W_rho^T E W_rho;
  2. exact linear equations on g: the identity lam - W_p = sum_O g_O Pol_O and, for a tight bound,
     T E(g) T^T v = 0 for the exact moment rows v of the optimal strategies;
  3. numerically: maximise t such that every block restricted to the complement of the kernel is >= t I;
  4. round into the exact affine solution space (rational orbit parameters) and verify exactly.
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

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from coloring_game_block_sdp import BlockSDP  # noqa: E402
from coloring_game_certify import exact_rref_solve, exact_vector, kernel_basis  # noqa: E402

from qc_lab.coloring_game import affine_value, game_polynomial, synchronous_quantum_value  # noqa: E402
from qc_lab.coloring_game_blocks import (  # noqa: E402
    apply_idempotent,
    identity_difference,
    verify_block_certificate,
)


def frac(x: float, den: int) -> Fraction:
    return Fraction(round(x * den), den)


def kernel_equation_rows(B: BlockSDP, kq_list, int_scale=True):
    """Numerical matrix of the equations T E(g) T^T v = 0 (rows: (kernel vector, canonical index)), and a
    function computing a selected row exactly."""
    S = B.S
    nU, nO = len(S.U), S.n_orbits
    TT = S.TT  # |U| x |C| integer
    of = S.orbit_full
    rows_f = []
    zs = []
    for kq in kq_list:
        L = 1
        for v in kq:
            L = L * v.denominator // math.gcd(L, v.denominator)
        vi = np.array([int(v * L) for v in kq], dtype=np.int64)
        z = TT @ vi  # exact integers on U
        zs.append(z)
        X = np.zeros((nU, nO))
        for u in range(nU):
            X[u] = np.bincount(of[u], weights=z.astype(float), minlength=nO)
        rows_f.append((TT.T.astype(float) @ X)[:, B.orbits])  # |C| x (selected orbits)
    A = np.vstack(rows_f) if rows_f else np.zeros((0, B.nO))

    def exact_row(r):
        kk, i = divmod(r, len(S.C))
        z = zs[kk]
        us = np.nonzero(TT[:, i])[0]
        acc = [0] * nO
        for u in us:
            t = int(TT[u, i])
            ou = of[u]
            for w in np.nonzero(z)[0]:
                acc[int(ou[w])] += t * int(z[w])
        return [Fraction(acc[o]) for o in B.orbits]

    return A, exact_row


def block_kernel_complements(B: BlockSDP, kernel_canon: np.ndarray):
    """For each block: orthonormal basis (in the orthonormalised block coordinates Qw) of the complement
    of the kernel part e_rho K, K = span of T^T v over the kernel rows v."""
    S = B.S
    out, kdims = [], []
    if kernel_canon is None or len(kernel_canon) == 0:
        for Qw in B.Qw:
            out.append(np.eye(Qw.shape[1]))
            kdims.append(0)
        return out, kdims
    Z = (S.TT.astype(float) @ kernel_canon.T)  # |U| x r
    # e_rho needs integer input: scale columns to integers where possible; use float path instead
    for b, Qw in zip(B.blocks, B.Qw):
        X = apply_idempotent_float(S, b["irrep"], Z)
        Y = Qw.T @ X
        if Y.size and np.abs(Y).max() > 1e-12:
            u, s_, vt = np.linalg.svd(Y, full_matrices=True)
            r = int((s_ > 1e-8 * max(1.0, s_[0])).sum())
        else:
            u, r = np.eye(Qw.shape[1]), 0
        out.append(u[:, r:])
        kdims.append(r)
    return out, kdims


def apply_idempotent_float(S, irrep, Z):
    from qc_lab.coloring_game_blocks import apply_group_sum, perm_sign, young_groups

    (lam, mu, s) = irrep
    n, m = S.n, S.m
    idn, idm = tuple(range(n)), tuple(range(m))

    def gs(terms, X):
        out = np.zeros_like(X)
        for g, c in terms:
            out[S.WP.perm(g)] += c * X
        return out

    X = gs([((idn, idm, 0), 1), ((idn, idm, 1), -1 if s else 1)], Z)
    R, C = young_groups(mu)
    X = gs([((idn, c, 0), perm_sign(c)) for c in C], X)
    X = gs([((idn, r, 0), 1) for r in R], X)
    R, C = young_groups(lam)
    X = gs([((c, idm, 0), perm_sign(c)) for c in C], X)
    X = gs([((r, idm, 0), 1) for r in R], X)
    return X


def margin_on_affine_space(B: BlockSDP, x0f, Nf, comps, tol=1e-10):
    """max t s.t. Zc^T B(x0 + Nq w) Zc >= t I for every block (Nq orthonormal basis of span Nf), t <= 1."""
    import clarabel
    import scipy.sparse as sp

    from coloring_game_block_sdp import svec_index

    if Nf.shape[1]:
        Nq, Rn = np.linalg.qr(Nf)
        keep = np.abs(np.diag(Rn)) > 1e-12 * np.abs(np.diag(Rn)).max()
        Nq = Nq[:, keep]
    else:
        Nq = Nf
    nz = Nq.shape[1]
    nv = nz + 1
    A_blocks, b_blocks, cones = [], [], []
    for Cn, Zc in zip(B.coef_num, comps):
        if Zc.shape[1] == 0:
            continue
        Cz = np.einsum("ji,ojk,kl->oil", Zc, Cn, Zc)
        B0 = np.einsum("o,oij->ij", x0f, Cz)
        Bz = np.einsum("oj,oik->jik", Nq, Cz)
        k = Cz.shape[1]
        ri, ci, sc = svec_index(k)
        # s = svec(B0 + sum_j w_j Bz_j - t I) = b - A x
        Ab = np.zeros((len(ri), nv))
        Ab[:, :nz] = -(Bz[:, ri, ci] * sc).T
        Ab[:, nz] = np.where(ri == ci, 1.0, 0.0)
        A_blocks.append(sp.csc_matrix(Ab))
        b_blocks.append(B0[ri, ci] * sc)
        cones.append(clarabel.PSDTriangleConeT(k))
    Ab = np.zeros((1, nv))
    Ab[0, nz] = 1.0
    A_blocks.append(sp.csc_matrix(Ab))
    b_blocks.append(np.array([1.0]))
    cones.append(clarabel.NonnegativeConeT(1))
    A = sp.vstack(A_blocks).tocsc()
    b = np.concatenate(b_blocks)
    q = np.zeros(nv)
    q[nz] = -1.0
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = tol
    st.max_iter = 400
    st.max_threads = 1
    sol = clarabel.DefaultSolver(sp.csc_matrix((nv, nv)), q, A, b, cones, st).solve()
    x = np.array(sol.x)
    g = x0f + Nq @ x[:nz]
    return {"status": str(sol.status), "t": float(x[nz]), "g": g, "r_prim": float(sol.r_prim), "r_dual": float(sol.r_dual)}


_SDP_CACHE: dict = {}


def block_sdp(n, m, level, log=print) -> BlockSDP:
    if (n, m, level) not in _SDP_CACHE:
        _SDP_CACHE[(n, m, level)] = BlockSDP(n, m, level, log=log, deterministic_blocks=True)
    return _SDP_CACHE[(n, m, level)]


def certify(n, m, level, p, lam, tight, log=print, den=2**30):
    t0 = time.time()
    B = block_sdp(n, m, level, log=log)
    S = B.S
    nO = B.nO
    p, lam = Fraction(p), Fraction(lam)
    kq_list = []
    kernel_canon = None
    if tight:
        Kb, rank = kernel_basis(S, tight, log)
        kq_list = [exact_vector(Kb[i]) for i in range(rank)]
        kernel_canon = np.array([[float(a) for a in kq] for kq in kq_list])
    # exact equation system
    pols = S.orbit_polynomials(B.orbits)
    target = {k: -v for k, v in game_polynomial(n, m, p).items()}
    from qc_lab.coloring_game import ONE

    target[ONE] = target.get(ONE, 0) + lam
    mono_all = list(B.monos.keys())
    mono_list = [mono_all[i] for i in B.id_rows]  # independent identity rows (the column of lam is not needed here)
    Aid = B.Q[B.id_rows].toarray()
    bid = np.array([float(target.get(mono, 0)) for mono in mono_list])
    Aker, exact_ker_row = kernel_equation_rows(B, kq_list)
    A = np.vstack([Aid, Aker])
    bf = np.concatenate([bid, np.zeros(Aker.shape[0])])
    from scipy.linalg import qr

    sv = np.linalg.svd(A, compute_uv=False)
    rank = int((sv > 1e-9 * sv[0]).sum())
    _, _, piv = qr(A.T, pivoting=True, mode="economic")
    sel = sorted(int(r) for r in piv[:rank])
    log(f"[exact] {A.shape[0]} equations in {nO} orbit parameters, rank {rank} ({time.time() - t0:.1f}s)")
    rows, rhs = [], []
    nmon = len(mono_list)
    for r in sel:
        if r < nmon:
            mono = mono_list[r]
            rows.append([Fraction(pols[k].get(mono, 0)) for k in range(nO)])
            rhs.append(Fraction(target.get(mono, 0)))
        else:
            rows.append(exact_ker_row(r - nmon))
            rhs.append(Fraction(0))
    x0, N = exact_rref_solve(rows, rhs, nO)
    x0f = np.array([float(v) for v in x0])
    if np.abs(A @ x0f - bf).max() > 1e-7 * max(1.0, np.abs(bf).max()):
        raise ValueError("particular solution violates unselected equations (numerically)")
    log(f"[exact] affine solution space of dimension {len(N)} ({time.time() - t0:.1f}s)")
    # numerical margin problem on the kernel complement
    comps, kdims = block_kernel_complements(B, kernel_canon)
    log(f"[kernel] block kernel dimensions {kdims}; total {sum(b['dim'] * k for b, k in zip(B.blocks, kdims))}")
    Nf = np.array([[float(v) for v in col] for col in N]).T if N else np.zeros((nO, 0))
    res = margin_on_affine_space(B, x0f, Nf, comps)
    log(f"[sdp] margin t = {res['t']:.3e} status {res['status']} r_prim {res['r_prim']:.1e} r_dual {res['r_dual']:.1e} ({time.time() - t0:.1f}s)")
    if not (res["t"] > 1e-9):
        return None, res
    g_num = res["g"]
    if N:
        z, *_ = np.linalg.lstsq(Nf, g_num - x0f, rcond=None)
        zq = [frac(v, den) for v in z]
    else:
        zq = []
    gsel = [x0[k] + sum((zq[j] * N[j][k] for j in range(len(N))), Fraction(0)) for k in range(nO)]
    gq = [Fraction(0)] * S.n_orbits
    for k, o in enumerate(B.orbits):
        gq[o] = gsel[k]
    # sanity: identity exactly
    diff = identity_difference(S, p, lam, gq)
    if diff:
        raise ValueError("rounded parameters violate the identity")
    cert = {
        "game": "K_n colouring game, arXiv:2611.19002v1",
        "format": "block certificate (orbit parameters on pairs of redundant words; blocks of S_n x S_m x Z_2)",
        "n": n,
        "m": m,
        "p": str(p),
        "lam": str(lam),
        "level": level,
        "kind": "tight" if tight else "strict",
        "tight_strategies": tight or [],
        "orbit_parameters": [str(v) for v in gq],
        "blocks": [{"irrep": str(b["irrep"]), "dim": b["dim"], "cols": b["cols"]} for b in B.blocks],
        "solver_margin": res["t"],
        "kernel_rank": len(kq_list),
    }
    t1 = time.time()
    ver = verify_block_certificate(cert)
    log(f"[verify] {ver['ok']} {ver['message']} ({time.time() - t1:.1f}s)")
    if not ver["ok"]:
        return None, res
    return cert, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--level", default="2")
    ap.add_argument("--p", required=True, nargs="+")
    ap.add_argument("--lam", required=True)
    ap.add_argument("--tight", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--den-bits", type=int, default=30, help="orbit parameters are rounded to multiples of 2^-bits in the null-space coordinates")
    args = ap.parse_args()
    for ps in args.p:
        p = Fraction(ps)
        if args.lam == "sync":
            lam = synchronous_quantum_value(args.n, args.m, p)
        elif args.lam == "dump":
            lam = affine_value(args.n, args.m, args.m - 2, 0, p)
        elif args.lam == "auto":
            # strict bound: numerical optimum plus eps (default 1e-6), rounded up to a multiple of 1e-7
            import os

            lam_star = block_sdp(args.n, args.m, args.level).solve(p)["lam"]
            eps = float(os.environ.get("COLORING_STRICT_EPS", "1e-6"))
            lam = Fraction(math.ceil((lam_star + eps) * 10**7), 10**7)
            print(f"[auto] p = {p}: numerical bound {lam_star:.10f}; certifying lam = {lam}")
        else:
            lam = Fraction(args.lam)
        tight = [t for t in args.tight.split(",") if t]
        cert, res = certify(args.n, args.m, args.level, p, lam, tight, den=2**args.den_bits)
        if cert is None:
            print(f"certificate not found at p = {p}")
            continue
        if args.out == "-":  # print the certificate instead of writing a file
            print(json.dumps(cert), flush=True)
            continue
        out = Path(args.out.replace("{p}", f"{p.numerator}_{p.denominator}"))
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(cert) + "\n")
        print(f"wrote {out}", flush=True)


if __name__ == "__main__":
    main()
