"""Generate exact symmetry-reduced SOS certificates for the K_n colouring game (search tool).

    uv run --no-project --python 3.12 --with numpy --with scipy --with cvxpy --with clarabel \
        python scripts/coloring_game_certify.py --n 4 --m 3 --level 1+AB --p 1/2 --lam 17/18 --tight sync \
        --out data/coloring_game/certificates/cert_n4_m3_p1_2.json

Steps (floating point only to *find* the certificate; the written file is checked exactly by
``qc_lab.coloring_game.verify_certificate_file``):
  1. invariant Gram matrices G(g) = sum_O g_O M_O (orbits O of pairs of redundant words, see
     scripts/coloring_game_symmetric_sdp.py);
  2. for a tight bound (lam equal to the value of known strategies) the Gram matrix must annihilate the
     moment vectors of every optimal strategy; ``--tight sync`` uses the Section 4.1 strategy, its
     images under S_n x S_m x Z_2 and its Galois conjugates, ``--tight dump`` the dumping strategies,
     ``--tight sync,dump`` both;
  3. maximise the smallest eigenvalue of G(g) on the complement of that kernel subject to the exact
     identity lam - W = SOS;
  4. round to the exact affine solution space (rational orbit parameters), expand, verify exactly.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from coloring_game_symmetric_sdp import SymmetricNPA, act_word  # noqa: E402

from qc_lab.coloring_game import (  # noqa: E402
    ONE,
    Cyc,
    expand,
    fourier_strategy,
    game_polynomial,
    group_elements,
    ldl_psd,
    verify_certificate,
)


MARGIN_TIGHT = os.environ.get("COLORING_TIGHT_MARGIN", "0") == "1"


def frac(x: float, den: int) -> Fraction:
    return Fraction(round(x * den), den)


def rho_matrix(S: SymmetricNPA, g):
    """Integer matrix of g on the canonical basis: column j = expansion of g(u_j)."""
    R = np.zeros((len(S.C), len(S.C)))
    for j, u in enumerate(S.C):
        w = act_word(g, u)
        for mono, c in expand(w[0], w[1], S.m).items():
            R[S.cidx[mono], j] = float(c)
    return R


def generator_matrices(S: SymmetricNPA):
    """Generators of S_n x S_m x Z_2: a transposition and an n-cycle of inputs, the same for colours, the swap."""
    n, m = S.n, S.m
    idn, idm = tuple(range(n)), tuple(range(m))
    gens = [((1, 0) + idn[2:], idm, 0), (idn[1:] + (0,), idm, 0), (idn, (1, 0) + idm[2:], 0), (idn, idm[1:] + (0,), 0), (idn, idm, 1)]
    return [rho_matrix(S, g) for g in gens]


def moment_rows_exact(S: SymmetricNPA, psi, alice, bob):
    """Rows of V (V[:, j] = u_j psi) in rational coordinates of Q(zeta_N): list of integer-scaled rows."""
    dA, dB = len(alice[0][0]), len(bob[0][0])

    def apply(word_a, word_b):
        # (prod A letters (x) prod B letters) psi, psi as dA x dB matrix M -> A M B^T
        M = [[psi[i * dB + j] for j in range(dB)] for i in range(dA)]
        for x, a in reversed(word_a):
            P = alice[x][a]
            M = [[sum((P[i][k] * M[k][j] for k in range(dA)), psi[0] * 0) for j in range(dB)] for i in range(dA)]
        for y, b in reversed(word_b):
            P = bob[y][b]
            M = [[sum((M[i][k] * P[j][k] for k in range(dB)), psi[0] * 0) for j in range(dB)] for i in range(dA)]
        return [M[i][j] for i in range(dA) for j in range(dB)]

    cols = [apply(u[0], u[1]) for u in S.C]
    deg = len(cols[0][0].c)
    rows = []
    for k in range(dA * dB):
        for t in range(deg):
            rows.append([float(cols[j][k].c[t]) for j in range(len(S.C))])
    return np.array(rows)


def dump_strategy_rows(S: SymmetricNPA):
    """Moment rows of the classical dumping strategy (Section 4.5): Alice x < m-2 -> x else m-2,
    Bob y < m-2 -> y else m-1 (deterministic, product state)."""
    n, m = S.n, S.m
    fa = [x if x < m - 2 else m - 2 for x in range(n)]
    fb = [y if y < m - 2 else m - 1 for y in range(n)]
    row = []
    for u in S.C:
        val = 1.0
        for x, a in u[0]:
            val *= 1.0 if fa[x] == a else 0.0
        for y, b in u[1]:
            val *= 1.0 if fb[y] == b else 0.0
        row.append(val)
    return np.array([row])


from qc_lab.coloring_game_strategies import HADAMARD_POINTS, hadamard_input_strategies  # noqa: E402


def kernel_basis(S: SymmetricNPA, which: list[str], log):
    """Span of the moment rows of the given optimal strategies, closed under the group (generator closure)."""
    blocks = []
    if "sync" in which:
        psi, A, B = fourier_strategy(S.n, S.m)
        blocks.append(moment_rows_exact(S, psi, A, B))
    if "hadamard4" in which:
        # every 4 x 4 complex Hadamard matrix gives an optimal synchronous strategy; sample the family at
        # unit-modulus points of Q(i) (moment rows are Laurent polynomials of degree <= 4 in e)
        from qc_lab.coloring_game import hadamard_family_4, hadamard_strategy

        N = S.n * S.m // math.gcd(S.n, S.m)
        N = N * 4 // math.gcd(N, 4)
        i = Cyc.zeta(N, N // 4)
        pts = [(1, 0, 1), (0, 1, 1), (-1, 0, 1), (0, -1, 1), (3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13), (8, 15, 17), (15, 8, 17)]
        for a_, b_, c_ in pts:
            e = Cyc.of(N, Fraction(a_, c_)) + i * Fraction(b_, c_)
            psi, A, B = hadamard_strategy(S.n, S.m, hadamard_family_4(e), N)
            blocks.append(moment_rows_exact(S, psi, A, B))
    if "hadamard_inputs" in which:
        # n = 4: the phases omega_n^{kx} of the Section 4.1 strategy replaced by m rows of a 4 x 4 complex Hadamard
        # matrix H(e) of the one-parameter family (e = 1: the Section 4.1 strategy); every such strategy is
        # synchronous and optimal (the value needs only orthogonal unimodular rows), sampled at unit-modulus e in Q(i)
        for psi, A, B in hadamard_input_strategies(S.n, S.m):
            blocks.append(moment_rows_exact(S, psi, A, B))
    if "dump" in which:
        blocks.append(dump_strategy_rows(S))
    gens = generator_matrices(S)
    from scipy.linalg import qr

    def orth(M):
        if M.shape[0] == 0:
            return M
        u, s_, vt = np.linalg.svd(M, full_matrices=False)
        r = int((s_ > 1e-8 * s_[0]).sum())
        return vt[:r]

    span = orth(np.vstack(blocks))
    while True:
        new = orth(np.vstack([span] + [span @ R for R in gens]))
        if new.shape[0] == span.shape[0]:
            break
        span = new
    rank = span.shape[0]
    # integer-valued generators spanning the same space: orbit images of the exact rows under the generators
    pool = [np.vstack(blocks)]
    cur = np.vstack(blocks)
    for _ in range(12):
        cur = np.vstack([cur @ R for R in gens])
        _, _, piv = qr(cur.T, pivoting=True, mode="economic")
        cur = cur[piv[: min(len(piv), 4 * rank)]]
        pool.append(cur)
        P = np.vstack(pool)
        _, _, piv = qr(P.T, pivoting=True, mode="economic")
        sv = np.linalg.svd(P[piv[:rank]], compute_uv=False)
        if (sv > 1e-8 * sv[0]).sum() == rank:
            basis = P[piv[:rank]]
            log(f"[kernel] {which}: rank {rank} (generator closure)")
            return basis, rank
    raise RuntimeError("kernel basis not found")


def exact_vector(row: np.ndarray) -> list[Fraction]:
    out = [Fraction(float(v)).limit_denominator(10**6) for v in row]
    if max(abs(float(a) - v) for a, v in zip(out, row)) > 1e-9:
        raise ValueError("kernel row is not rational with small denominators")
    return out


def exact_rref_solve(rows: list[list[Fraction]], rhs: list[Fraction], ncols: int):
    """Affine solution space {x : rows x = rhs}: returns (x0, N) with columns of N spanning the kernel."""
    M = [r[:] + [b] for r, b in zip(rows, rhs)]
    piv_cols = []
    r = 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        pv = M[r][c]
        M[r] = [v / pv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv_cols.append(c)
        r += 1
        if r == len(M):
            break
    for i in range(r, len(M)):
        if M[i][ncols] != 0:
            raise ValueError("inconsistent exact system")
    free = [c for c in range(ncols) if c not in piv_cols]
    x0 = [Fraction(0)] * ncols
    for i, c in enumerate(piv_cols):
        x0[c] = M[i][ncols]
    N = []
    for f in free:
        v = [Fraction(0)] * ncols
        v[f] = Fraction(1)
        for i, c in enumerate(piv_cols):
            v[c] = -M[i][f]
        N.append(v)
    return x0, N


def certify(n, m, level, p, lam, tight, log=print, den=2**30):
    t0 = time.time()
    S = SymmetricNPA(n, m, level, log=log)
    nO = len(S.orbits)
    p, lam = Fraction(p), Fraction(lam)
    kernel = []
    if tight:
        Kb, rank = kernel_basis(S, tight, log)
        kernel = [Kb[i] for i in range(rank)]
    # --- numerical SDP
    if tight and MARGIN_TIGHT:
        res = S.solve(p, lam_fixed=lam, kernel=kernel, margin=True)
        log(f"[sdp] margin on the kernel complement t={res['t']:.3e} status={res['status']} ({time.time()-t0:.1f}s)")
        if res["t"] <= 1e-9:
            return None, res
    elif tight:
        # interior-point solution lies in the relative interior of the optimal face
        res = S.solve(p)
        ev = np.linalg.eigvalsh(res["G"])
        gap = ev[len(kernel)]
        res["t"] = float(gap)
        log(f"[sdp] status={res['status']} lam*={res['lam']:.10f} target={float(lam):.10f} smallest eigenvalue off the kernel {gap:.3e} ({time.time()-t0:.1f}s)")
        if res["lam"] > float(lam) + 1e-7:
            log("[sdp] target below the numerical bound: no certificate")
            return None, res
    else:
        res = S.solve(p, lam_fixed=lam, margin=True)
        log(f"[sdp] status={res['status']} strict margin t={res['t']:.3e} at lam={float(lam):.10f} ({time.time()-t0:.1f}s)")
        if res["t"] <= 1e-9:
            return None, res
    g_num = res["g"]
    # --- exact equations in orbit parameters (rows selected numerically, then solved exactly)
    Wp = game_polynomial(n, m, p)
    target = {ONE: lam}
    for k, v in Wp.items():
        target[k] = target.get(k, 0) - v
    mono_list = [None] * len(S.monos)
    for mono, idx in S.monos.items():
        mono_list[idx] = mono
    blocks = [S.Q]
    rhs_f = [np.array([float(target.get(mono, 0)) for mono in mono_list])]
    kq_list = []
    if kernel:
        for kv in kernel:
            kq = exact_vector(kv)
            kq_list.append(kq)
            kf = np.array([float(a) for a in kq])
            blocks.append(np.array([S.M[k] @ kf for k in range(nO)]).T)
            rhs_f.append(np.zeros(len(S.C)))
    A = np.vstack(blocks)
    bf = np.concatenate(rhs_f)
    from scipy.linalg import qr

    _, _, piv = qr(A.T, pivoting=True, mode="economic")
    sv = np.linalg.svd(A, compute_uv=False)
    rank = int((sv > 1e-9 * sv[0]).sum())
    sel = sorted(piv[:rank])
    log(f"[exact] {A.shape[0]} equations in {nO} orbit parameters, rank {rank}")
    Mint = [np.rint(M).astype(np.int64) for M in S.M]
    nmon, nC = len(mono_list), len(S.C)
    rows, rhs = [], []
    for r in sel:
        if r < nmon:
            mono = mono_list[r]
            rows.append([Fraction(S.pols[k].get(mono, 0)) for k in range(nO)])
            rhs.append(Fraction(target.get(mono, 0)))
        else:
            kk, i = divmod(r - nmon, nC)
            kq = kq_list[kk]
            rows.append([sum((int(Mint[k][i, j]) * kq[j] for j in np.nonzero(Mint[k][i])[0]), Fraction(0)) for k in range(nO)])
            rhs.append(Fraction(0))
    x0, N = exact_rref_solve(rows, rhs, nO)
    x0f = np.array([float(v) for v in x0])
    if np.abs(A @ x0f - bf).max() > 1e-8:
        raise ValueError("particular solution violates unselected equations (numerically)")
    log(f"[exact] affine solution space of dimension {len(N)}")
    if N:
        Nf = np.array([[float(v) for v in col] for col in N]).T
        z, *_ = np.linalg.lstsq(Nf, g_num - np.array([float(v) for v in x0]), rcond=None)
        zq = [frac(v, den) for v in z]
    else:
        zq = []
    gq = [x0[k] + sum((zq[j] * N[j][k] for j in range(len(N))), Fraction(0)) for k in range(nO)]
    # expand exactly
    Mint = [np.rint(M).astype(np.int64) for M in S.M]
    nC = len(S.C)
    G = [[Fraction(0)] * nC for _ in range(nC)]
    for k in range(nO):
        if gq[k] == 0:
            continue
        Mk = Mint[k]
        nzi, nzj = np.nonzero(Mk)
        for i, j in zip(nzi, nzj):
            G[i][j] += gq[k] * int(Mk[i, j])
    ok, msg = verify_certificate(n, m, p, lam, S.C, G)
    log(f"[verify] {ok} {msg} ({time.time()-t0:.1f}s)")
    if not ok:
        return None, res
    cert = {
        "game": "K_n colouring game, arXiv:2611.19002v1",
        "n": n,
        "m": m,
        "p": str(p),
        "lam": str(lam),
        "level": level,
        "kind": "tight" if tight else "strict",
        "tight_strategies": tight or [],
        "basis": [[list(map(list, u[0])), list(map(list, u[1]))] for u in S.C],
        "orbits_redundant_pairs": len(S.orbits),
        "orbit_parameters": [str(v) for v in gq],
        "gram_upper": [[str(G[i][j]) for j in range(i, nC)] for i in range(nC)],
        "solver_margin": res["t"],
    }
    return cert, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--level", default="1+AB")
    ap.add_argument("--p", required=True)
    ap.add_argument("--lam", required=True)
    ap.add_argument("--tight", default="")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    tight = [t for t in args.tight.split(",") if t]
    if args.lam == "auto":
        # strict bound: numerical NPA optimum plus eps (default 1e-6), rounded up to a multiple of 1e-7
        S0 = SymmetricNPA(args.n, args.m, args.level)
        lam_star = S0.solve(Fraction(args.p))["lam"]
        eps = float(os.environ.get("COLORING_STRICT_EPS", "1e-6"))
        lam = Fraction(math.ceil((lam_star + eps) * 10**7), 10**7)
        print(f"[auto] numerical bound {lam_star:.10f}; certifying lam = {lam}")
    else:
        lam = Fraction(args.lam)
    cert, res = certify(args.n, args.m, args.level, Fraction(args.p), lam, tight)
    if cert is None:
        raise SystemExit("certificate not found")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(cert) + "\n")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
