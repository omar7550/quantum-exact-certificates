"""Exact tight block certificates at large NPA levels (search tool; floating point and FLINT allowed here).

    uv run --no-project --python 3.12 --with numpy --with scipy --with clarabel --with python-flint \\
        python scripts/coloring_game_certify_large.py --n 4 --m 3 --level 2+AAB --p 4/31 --lam sync --tight sync,dump \\
        --out cert_example.json

Same certificate format and the same exact verifier (``qc_lab.coloring_game_blocks.verify_block_certificate``)
as ``coloring_game_certify_blocks.py``.  Differences, for levels with thousands of orbit parameters:
  * only a set of orbit parameters whose blocks span the space of invariant forms on Z is used
    (``BlockSDP`` with ``select_orbits``); the others are 0 in the certificate;
  * the kernel equations are imposed block by block: for every irreducible block rho the matrix
    W_rho^T E(g) W_rho must annihilate the exact coordinates c (W_rho c = e_rho T^T v) of the kernel
    vectors v of the optimal strategies;
  * the exact affine solution space of the identity rows and the kernel equations is computed with FLINT
    (rational row reduction);
  * the margin on the kernel complement is maximised inside that space, the result rounded to rationals and
    the written file verified exactly.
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
from coloring_game_certify import exact_vector, kernel_basis  # noqa: E402
from coloring_game_certify_blocks import block_kernel_complements, margin_on_affine_space  # noqa: E402

from qc_lab.coloring_game import ONE, affine_value, game_polynomial, synchronous_quantum_value  # noqa: E402
from qc_lab.coloring_game_blocks import apply_idempotent, identity_difference, verify_block_certificate  # noqa: E402


def fq(x) -> Fraction:
    return Fraction(int(x.p), int(x.q))


def exact_affine_space(rows, rhs, ncols, log):
    """x0, N (lists of Fractions) with {x : rows x = rhs} = x0 + span(N), using FLINT's rational rref."""
    import flint

    t0 = time.time()
    R = len(rows)
    flat = []
    for r, b in zip(rows, rhs):
        L = Fraction(b).denominator
        for v in r:
            L = L * Fraction(v).denominator // math.gcd(L, Fraction(v).denominator)
        flat.extend(int(Fraction(v) * L) for v in r)
        flat.append(int(Fraction(b) * L))
    M = flint.fmpq_mat(R, ncols + 1, flat)
    E, rank = M.rref()
    log(f"[flint] rref of {R} x {ncols + 1}: rank {rank} ({time.time() - t0:.1f}s)")
    piv = []
    for i in range(rank):
        j = next(j for j in range(ncols + 1) if E[i, j] != 0)
        if j == ncols:
            raise ValueError("inconsistent exact system")
        piv.append(j)
    pivset = set(piv)
    free = [j for j in range(ncols) if j not in pivset]
    x0 = [Fraction(0)] * ncols
    for i, j in enumerate(piv):
        x0[j] = fq(E[i, ncols])
    N = []
    for f in free:
        v = [Fraction(0)] * ncols
        v[f] = Fraction(1)
        for i, j in enumerate(piv):
            e = E[i, f]
            if e != 0:
                v[j] = -fq(e)
        N.append(v)
    return x0, N


def certify(n, m, level, p, lam, tight, log=print, den_bits=30, extra_rows=200, extra_kernel=None):
    import flint

    t0 = time.time()
    B = BlockSDP(n, m, level, log=log, deterministic_blocks=True, select_orbits=True)
    S = B.S
    nO, orbs = B.nO, B.orbits
    p, lam = Fraction(p), Fraction(lam)
    # ---------------------------------------------------------------- identity rows (exact)
    target = {k: -v for k, v in game_polynomial(n, m, p).items()}
    target[ONE] = target.get(ONE, 0) + lam
    mono_all = list(B.monos.keys())
    rng = np.random.default_rng(7)
    rows_id = list(B.id_rows)
    others = np.setdiff1d(np.unique(B.Q.nonzero()[0]), rows_id)
    rows_id += list(rng.choice(others, size=min(extra_rows, len(others)), replace=False))
    pols = S.orbit_polynomials(orbs)
    rows, rhs = [], []
    for r in rows_id:
        mono = mono_all[r]
        rows.append([Fraction(pols[k].get(mono, 0)) for k in range(nO)])
        rhs.append(Fraction(target.get(mono, 0)))
    log(f"[exact] {len(rows)} identity rows ({len(B.id_rows)} independent numerically, {len(rows) - len(B.id_rows)} extra) ({time.time() - t0:.1f}s)")
    # ---------------------------------------------------------------- kernel equations block by block
    Kb, rank = kernel_basis(S, tight, log)
    kq = [exact_vector(Kb[i]) for i in range(rank)]
    kernel_canon = np.array([[float(a) for a in v] for v in kq])
    Z = []
    for v in kq:
        L = 1
        for a in v:
            L = L * a.denominator // math.gcd(L, a.denominator)
        Z.append(S.TT @ np.array([int(a * L) for a in v], dtype=np.int64))
    Zmat = np.stack(Z, axis=1)
    from scipy.linalg import qr

    nker = 0
    for b, C in zip(B.blocks, B.coef):
        W = b["W"].astype(np.int64)
        k = W.shape[1]
        X = apply_idempotent(S.WP, b["irrep"], Zmat)
        Xf = X.astype(float)
        if not np.any(Xf):
            continue
        sv = np.linalg.svd(Xf, compute_uv=False)
        d = int((sv > 1e-9 * sv[0]).sum())
        _, _, pc = qr(Xf, pivoting=True, mode="economic")
        _, _, pr = qr(W.astype(float).T, pivoting=True, mode="economic")
        rsel = sorted(int(i) for i in pr[:k])
        Wsq = flint.fmpq_mat(k, k, [int(W[i, j]) for i in rsel for j in range(k)])
        Wfull = flint.fmpz_mat(W.shape[0], k, [int(v) for v in W.ravel()])
        Cobj = C.astype(object)
        for j in sorted(int(c) for c in pc[:d]):
            rhs_v = flint.fmpq_mat(k, 1, [int(X[i, j]) for i in rsel])
            c = Wsq.solve(rhs_v)
            cden = 1
            for i in range(k):
                cden = cden * int(c[i, 0].q) // math.gcd(cden, int(c[i, 0].q))
            cnum = [int(c[i, 0] * cden) for i in range(k)]
            # exact check W c = X[:, j] on every row
            Wc = Wfull * flint.fmpz_mat(k, 1, cnum)
            if any(int(Wc[i, 0]) != cden * int(X[i, j]) for i in range(W.shape[0])):
                raise ValueError("kernel vector not in the span of the block basis")
            cn = np.array(cnum, dtype=object)
            for i in range(k):
                row = Cobj[:, i, :].dot(cn)
                rows.append([Fraction(int(v)) for v in row])
                rhs.append(Fraction(0))
                nker += 1
    # extra kernel directions given in W-coordinates of a block (optimal directions of the relaxation found numerically
    # and identified as rational vectors; imposing them only restricts the search, the verifier checks the result)
    extra_kernel = extra_kernel or {}
    for b, C in zip(B.blocks, B.coef):
        for cvec in extra_kernel.get(str(b["irrep"]), []):
            cfr = [Fraction(v) for v in cvec]
            cden = 1
            for v in cfr:
                cden = cden * v.denominator // math.gcd(cden, v.denominator)
            cn = np.array([int(v * cden) for v in cfr], dtype=object)
            Cobj = C.astype(object)
            for i in range(C.shape[1]):
                rows.append([Fraction(int(v)) for v in Cobj[:, i, :].dot(cn)])
                rhs.append(Fraction(0))
                nker += 1
    log(f"[exact] {nker} kernel equations from {rank} kernel vectors and {sum(len(v) for v in extra_kernel.values())} extra directions ({time.time() - t0:.1f}s)")
    x0, N = exact_affine_space(rows, rhs, nO, log)
    log(f"[exact] affine solution space of dimension {len(N)} ({time.time() - t0:.1f}s)")
    comps, kdims = block_kernel_complements(B, kernel_canon)
    for bi, b in enumerate(B.blocks):
        extra = extra_kernel.get(str(b["irrep"]), [])
        if not extra:
            continue
        W = b["W"].astype(float)
        _, Rw = np.linalg.qr(W)
        Zc = comps[bi]
        K0 = np.eye(Zc.shape[0]) - Zc @ Zc.T  # projector on the known kernel part (orthonormal coordinates)
        Q = [Rw @ np.array([float(Fraction(v)) for v in cvec]) for cvec in extra]
        Kspan = np.hstack([np.linalg.svd(K0)[0][:, : kdims[bi]]] + [q[:, None] for q in Q]) if kdims[bi] else np.stack(Q, axis=1)
        u, s_, _ = np.linalg.svd(Kspan, full_matrices=True)
        r = int((s_ > 1e-9 * s_[0]).sum())
        comps[bi] = u[:, r:]
        kdims[bi] = r
    log(f"[kernel] block kernel dimensions {kdims}")
    x0f = np.array([float(v) for v in x0])
    Nf = np.array([[float(v) for v in col] for col in N]).T if N else np.zeros((nO, 0))
    res = margin_on_affine_space(B, x0f, Nf, comps)
    log(f"[sdp] margin t = {res['t']:.3e} status {res['status']} r_prim {res['r_prim']:.1e} r_dual {res['r_dual']:.1e} ({time.time() - t0:.1f}s)")
    if not (res["t"] > 1e-9):
        return None, res
    den = 2**den_bits
    if N:
        z, *_ = np.linalg.lstsq(Nf, res["g"] - x0f, rcond=None)
        zq = [Fraction(round(v * den), den) for v in z]
    else:
        zq = []
    gsel = list(x0)
    for zj, col in zip(zq, N):
        if zj:
            for kk, v in enumerate(col):
                if v:
                    gsel[kk] += zj * v
    gq = [Fraction(0)] * S.n_orbits
    for kk, o in enumerate(orbs):
        gq[o] = gsel[kk]
    if identity_difference(S, p, lam, gq):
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
        "kernel_rank": rank,
        "extra_kernel_directions": extra_kernel,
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
    ap.add_argument("--level", default="2+AAB")
    ap.add_argument("--p", required=True)
    ap.add_argument("--lam", required=True)
    ap.add_argument("--tight", default="sync,dump")
    ap.add_argument("--den-bits", type=int, default=30)
    ap.add_argument("--extra-kernel", default=None, help="JSON file {irrep: [vector in W-coordinates, ...]}")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    p = Fraction(args.p)
    lam = {"sync": synchronous_quantum_value(args.n, args.m, p), "dump": affine_value(args.n, args.m, args.m - 2, 0, p)}.get(args.lam)
    lam = Fraction(args.lam) if lam is None else lam
    tight = [t for t in args.tight.split(",") if t]
    extra = {k: (v if isinstance(v[0], list) else [v]) for k, v in json.loads(Path(args.extra_kernel).read_text()).items()} if args.extra_kernel else None
    cert, res = certify(args.n, args.m, args.level, p, lam, tight, den_bits=args.den_bits, extra_kernel=extra)
    if cert is None:
        raise SystemExit("certificate not found")
    Path(args.out).write_text(json.dumps(cert) + "\n")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
