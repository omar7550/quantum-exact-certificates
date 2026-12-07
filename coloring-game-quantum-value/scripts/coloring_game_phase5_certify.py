"""Generate and zero-float-verify all Phase 5 exact certificates for the K_n colouring game.

Outputs (all in data/coloring_game_phase5/):
  1. prior_art_phase5.json                 - dated arXiv prior-art pin (already created; preserved/validated)
  2. m4_universal_f22_sos.json             - Universal All-n m = 4 F_2^2 exact symbolic SOS certificate
                                             (constant sharp sync boundary c_4 = 379/2500 + symbolic Q[c][n] curve)
  3. all_nm_universal_projector_sos.json   - Universal All-(n, m) Q(m)[n] S_n x S_m projector SOS certificate
                                             across all n >= m and all m in {4, ..., 13}
  4. cert_n7_m4_f22.json                   - Exact zero-remainder integer-LDL^T F_2^2 paired bundle for (7, 4)
  5. cert_n7_m5_z5.json                    - Exact zero-remainder integer-LDL^T Z_5 matched bundle for (7, 5)
  6. cert_n7_m6_z6.json                    - Exact zero-remainder integer-LDL^T Z_6 level-2 bundle for (7, 6)
  7. cert_n6_m3_z3_full3.json              - Exact zero-remainder integer-LDL^T Z_3 full-3 bonus cert for (6, 3) at 6/31
  8. phase5_verification.json              - Master zero-float verification summary

Floating-point SDP (Clarabel) is used ONLY for discovery; every committed certificate is
rounded/solved to exact integers, Fractions, or Q(t) rational polynomials and immediately
replayed through the pure-Python zero-float verifiers in qc_lab.coloring_game_phase5.
"""

from __future__ import annotations

import argparse
import json
import math
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from qc_lab.coloring_game import ldl_psd, ldl_psd_integer, synchronous_quantum_value, threshold_p
from qc_lab.coloring_game_phase5 import (
    build_exact_rcr_tables,
    build_universal_all_nm_blocks,
    build_universal_m4_f22_blocks,
    crossing_p,
    f22_moment_key,
    f22_mul_side,
    f22_proj_word,
    f22_sector,
    load_exact_json,
    partitions,
    reject_floats,
    verify_all_nm_universal_sos,
    verify_all_phase5_strategies,
    verify_chord_envelope,
    verify_m4_universal_sos,
    verify_phase2_3_baselines,
    verify_unitary_bundle_phase5,
    zm_charge,
    zm_dag_side,
    zm_moment_key,
    zm_mul_side,
    zm_proj_word,
)

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "data" / "coloring_game_phase5"
ID_WORD = ((), ())


def _qq_to_frac(elem) -> Fraction:
    return Fraction(int(elem.numerator), int(elem.denominator))


def _write_exact_json(path: Path, data: dict) -> None:
    reject_floats(data, str(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


# ==============================================================================================
# 1A. Universal All-n m = 4 F_2^2 Exact Symbolic SOS Certificate
# ==============================================================================================


def build_m4_universal_cert() -> dict:
    t0 = time.time()
    spec = build_universal_m4_f22_blocks()
    blocks = spec["blocks"]
    all_monos = spec["all_monos"]
    mono_idx = spec["mono_idx"]
    rep_id, sz_id = spec["rep_id"], spec["sz_id"]
    rep_diag, sz_diag = spec["rep_diag"], spec["sz_diag"]
    rep_off, sz_off = spec["rep_off"], spec["sz_off"]
    var_map = spec["var_map"]
    n_g = len(spec["var_list"])

    sync_kern = {0: [1, 3, 0, 0], 8: [1, 1, 0, 0]}

    A_rows = [[0] * n_g for _ in range(len(all_monos))]
    for b_idx, (_, sz, Ms) in enumerate(blocks):
        for i in range(sz):
            for j in range(i, sz):
                col = var_map[(b_idx, i, j)]
                if i == j:
                    for k, poly in Ms[i][i].items():
                        for deg, cf in enumerate(poly):
                            if cf:
                                A_rows[mono_idx[(k, deg)]][col] += cf
                else:
                    for k, poly in Ms[i][j].items():
                        for deg, cf in enumerate(poly):
                            if cf:
                                A_rows[mono_idx[(k, deg)]][col] += cf
                    for k, poly in Ms[j][i].items():
                        for deg, cf in enumerate(poly):
                            if cf:
                                A_rows[mono_idx[(k, deg)]][col] += cf

    kern_rows = []
    for b_idx, vec in sync_kern.items():
        sz = blocks[b_idx][1]
        for i in range(sz):
            row = [0] * n_g
            for j in range(sz):
                if vec[j] == 0:
                    continue
                a, b = (i, j) if i <= j else (j, i)
                row[var_map[(b_idx, a, b)]] += vec[j]
            if any(row):
                kern_rows.append(row)

    def solve_sync_interior(c_val: float) -> np.ndarray:
        Q_blks, sub_offs, cones = [], [1], []
        for b_idx, (_, sz, _) in enumerate(blocks):
            if b_idx in sync_kern:
                v = np.array(sync_kern[b_idx], dtype=float)
                v /= np.linalg.norm(v)
                U, _, _ = la.svd(v[:, None], full_matrices=True)
                Q = U[:, 1:]
            else:
                Q = np.eye(sz)
            Q_blks.append(Q)
            r = Q.shape[1]
            cones.append(clarabel.PSDTriangleConeT(r))
            sub_offs.append(sub_offs[-1] + r * (r + 1) // 2)
        n_sub = sub_offs[-1]
        rt2 = math.sqrt(2.0)
        M_map = np.zeros((n_g, n_sub - 1))
        for b_idx, (_, sz, _) in enumerate(blocks):
            Q = Q_blks[b_idx]
            r = Q.shape[1]
            off = sub_offs[b_idx] - 1
            idx = 0
            for jj in range(r):
                for ii in range(jj + 1):
                    G_e = (
                        np.outer(Q[:, ii], Q[:, ii])
                        if ii == jj
                        else (np.outer(Q[:, ii], Q[:, jj]) + np.outer(Q[:, jj], Q[:, ii])) / rt2
                    )
                    for i in range(sz):
                        for j in range(i, sz):
                            M_map[var_map[(b_idx, i, j)], off + idx] = G_e[i, j]
                    idx += 1
        A_num = np.array(A_rows, dtype=float) @ M_map
        b_num = np.zeros(len(A_rows))
        b_num[mono_idx[(rep_id, 4)]] = 6.0 * c_val * sz_id
        b_num[mono_idx[(rep_diag, 3)]] = -2.0 * c_val * sz_diag
        b_num[mono_idx[(rep_diag, 2)]] = float(sz_diag)
        b_num[mono_idx[(rep_off, 2)]] = float(sz_off)
        rn = np.linalg.norm(A_num, axis=1)
        nz = np.where(rn > 1e-12)[0]
        _, R, piv = la.qr((A_num[nz] / rn[nz, None]).T, pivoting=True, mode="economic")
        dR = np.abs(np.diag(R))
        rk = int(np.sum(dR > 1e-10 * dR[0]))
        keep = nz[piv[:rk]]
        Ar = A_num[keep]
        rs = np.linalg.norm(Ar, axis=1)
        A_top = ssp.hstack([ssp.csc_matrix((rk, 1)), ssp.csc_matrix(Ar / rs[:, None])], format="csc")
        diag_ind = np.zeros(n_sub - 1)
        for b_idx, Q in enumerate(Q_blks):
            r = Q.shape[1]
            off = sub_offs[b_idx] - 1
            idx = 0
            for jj in range(r):
                for ii in range(jj + 1):
                    if ii == jj:
                        diag_ind[off + idx] = 1.0
                    idx += 1
        A_bot = ssp.hstack([ssp.csc_matrix(diag_ind[:, None]), -ssp.eye(n_sub - 1, format="csc")], format="csc")
        A = ssp.vstack([A_top, A_bot], format="csc")
        b = np.concatenate([b_num[keep] / rs, np.zeros(n_sub - 1)])
        P = ssp.diags([0.0] + [1e-4] * (n_sub - 1), format="csc")
        q = np.zeros(n_sub)
        q[0] = -1.0
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.max_threads = 2
        sol = clarabel.DefaultSolver(P, q, A, b, [clarabel.ZeroConeT(rk)] + cones, st).solve()
        if str(sol.status) not in ("Solved", "AlmostSolved") or sol.x[0] <= 0:
            raise ArithmeticError(f"m4 sync interior failed at c={c_val}: {sol.status}, t={sol.x[0]}")
        return M_map @ np.array(sol.x[1:])

    def round_sync_point(c_frac: Fraction) -> list[Fraction]:
        gf = solve_sync_interior(float(c_frac))
        dom = sp.QQ
        all_r = A_rows + kern_rows
        b_s = [Fraction(0)] * len(all_r)
        b_s[mono_idx[(rep_id, 4)]] = 6 * c_frac * sz_id
        b_s[mono_idx[(rep_diag, 3)]] = -2 * c_frac * sz_diag
        b_s[mono_idx[(rep_diag, 2)]] = Fraction(sz_diag)
        b_s[mono_idx[(rep_off, 2)]] = Fraction(sz_off)
        dm = DomainMatrix(
            [[dom(v) for v in row] + [dom(bv.numerator, bv.denominator)] for row, bv in zip(all_r, b_s)],
            (len(all_r), n_g + 1),
            dom,
        )
        rref_s, pivs_s = dm.rref()
        free_s = [col for col in range(n_g) if col not in set(pivs_s)]
        for D_com in (1000, 10000, 100000, 1000000):
            cand = [Fraction(0)] * n_g
            for fc in free_s:
                cand[fc] = Fraction(round(float(gf[fc]) * D_com), D_com)
            for ri, pc in enumerate(pivs_s):
                v = _qq_to_frac(rref_s[ri, n_g].element)
                for fc in free_s:
                    cf = rref_s[ri, fc].element
                    if cf:
                        v -= _qq_to_frac(cf) * cand[fc]
                cand[pc] = v
            ok_all = True
            for b_idx, (_, sz, _) in enumerate(blocks):
                G = [[cand[var_map[(b_idx, min(i, j), max(i, j))]] for j in range(sz)] for i in range(sz)]
                ok, _, _ = ldl_psd(G, zero=Fraction(0))
                if not ok:
                    ok_all = False
                    break
            if ok_all:
                return cand
        raise ArithmeticError(f"failed to round m4 sync point at c={c_frac}")

    # Part 1: Sharp constant sync boundary at c_sharp = 379/2500
    c_sharp = Fraction(379, 2500)
    gr_sharp = round_sync_point(c_sharp)
    print(f"[m4] exact sync_boundary at c_sharp={c_sharp} ready ({time.time() - t0:.2f}s)", flush=True)

    # Part 2: Exact symbolic Q[c][n] upper curve on [3/50, 19/125]
    c_lo = Fraction(3, 50)
    c_hi = Fraction(19, 125)
    gr_hi = round_sync_point(c_hi)
    c_sym = sp.Symbol("c")
    c_hi_sp = sp.Rational(c_hi.numerator, c_hi.denominator)
    alpha_expr = 6 * c_hi_sp + (c_sym - c_hi_sp) + 15 * (c_sym - c_hi_sp) ** 2
    apoly = sp.Poly(sp.expand(alpha_expr), c_sym)
    a0, a1, a2 = [Fraction(int(apoly.nth(k).p), int(apoly.nth(k).q)) for k in (0, 1, 2)]

    dom = sp.QQ
    rhs0 = [Fraction(0)] * len(A_rows)
    rhs1 = [Fraction(0)] * len(A_rows)
    rhs2 = [Fraction(0)] * len(A_rows)
    rhs0[mono_idx[(rep_id, 4)]] = a0 * sz_id
    rhs1[mono_idx[(rep_id, 4)]] = a1 * sz_id
    rhs2[mono_idx[(rep_id, 4)]] = a2 * sz_id
    rhs1[mono_idx[(rep_diag, 3)]] = Fraction(-2 * sz_diag)
    rhs0[mono_idx[(rep_diag, 2)]] = Fraction(sz_diag)
    rhs0[mono_idx[(rep_off, 2)]] = Fraction(sz_off)
    dm_c = DomainMatrix(
        [
            [dom(v) for v in row]
            + [
                dom(rhs0[i].numerator, rhs0[i].denominator),
                dom(rhs1[i].numerator, rhs1[i].denominator),
                dom(rhs2[i].numerator, rhs2[i].denominator),
            ]
            for i, row in enumerate(A_rows)
        ],
        (len(A_rows), n_g + 3),
        dom,
    )
    rref_c, pivs_c = dm_c.rref()
    free_c = [col for col in range(n_g) if col not in set(pivs_c)]
    n_free = len(free_c)

    M_free = np.zeros((n_g, n_free))
    for j, fc in enumerate(free_c):
        M_free[fc, j] = 1.0
    for ri, pc in enumerate(pivs_c):
        for j, fc in enumerate(free_c):
            cf = rref_c[ri, fc].element
            if cf:
                M_free[pc, j] = -float(_qq_to_frac(cf))

    def eval_g_part(cv: float) -> np.ndarray:
        g = np.zeros(n_g)
        for fc in free_c:
            g[fc] = float(gr_hi[fc])
        for ri, pc in enumerate(pivs_c):
            p0 = float(_qq_to_frac(rref_c[ri, n_g].element))
            p1 = float(_qq_to_frac(rref_c[ri, n_g + 1].element))
            p2 = float(_qq_to_frac(rref_c[ri, n_g + 2].element))
            v = p0 + p1 * cv + p2 * cv * cv
            for fc in free_c:
                cf = rref_c[ri, fc].element
                if cf:
                    v -= float(_qq_to_frac(cf)) * float(gr_hi[fc])
            g[pc] = v
        return g

    nodes = np.concatenate([np.linspace(float(c_lo), float(c_hi) - 0.002, 14), [float(c_hi) - 0.0005, float(c_hi) - 0.0001]])
    n_opt = 1 + 2 * n_free
    rt2 = math.sqrt(2.0)
    rows, cols, vals, b_list, cones = [], [], [], [], []
    row_cur = 0
    for cv in nodes:
        dc = cv - float(c_hi)
        w_sl_base = float(c_hi) - cv
        gp = eval_g_part(cv)
        for b_idx, (_, sz, _) in enumerate(blocks):
            cones.append(clarabel.PSDTriangleConeT(sz))
            pos = 0
            for j in range(sz):
                for i in range(j + 1):
                    vi = var_map[(b_idx, i, j)]
                    mult = rt2 if i != j else 1.0
                    if i == j:
                        rows.append(row_cur + pos)
                        cols.append(0)
                        vals.append(w_sl_base if b_idx in (0, 8) else 0.02)
                    for fidx in range(n_free):
                        mval = M_free[vi, fidx]
                        if abs(mval) > 1e-14:
                            rows.append(row_cur + pos)
                            cols.append(1 + fidx)
                            vals.append(-mval * dc * mult)
                            rows.append(row_cur + pos)
                            cols.append(1 + n_free + fidx)
                            vals.append(-mval * dc * dc * mult)
                    b_list.append(gp[vi] * mult)
                    pos += 1
            row_cur += sz * (sz + 1) // 2

    A_sdp = ssp.csc_matrix((vals, (rows, cols)), shape=(row_cur, n_opt))
    P_sdp = ssp.diags([0.0] + [1e-6] * (2 * n_free), format="csc")
    q_sdp = np.zeros(n_opt)
    q_sdp[0] = -1.0
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_threads = 2
    sol = clarabel.DefaultSolver(P_sdp, q_sdp, A_sdp, np.array(b_list), cones, st).solve()
    d1_f = np.array(sol.x[1 : 1 + n_free])
    d2_f = np.array(sol.x[1 + n_free :])

    for D_p in (10000, 100000, 1000000):
        free_polys = {}
        for j, fc in enumerate(free_c):
            d1 = Fraction(round(float(d1_f[j]) * D_p), D_p)
            d2 = Fraction(round(float(d2_f[j]) * D_p), D_p)
            free_polys[fc] = (gr_hi[fc] - d1 * c_hi + d2 * c_hi * c_hi, d1 - 2 * d2 * c_hi, d2)
        g_polys = [None] * n_g
        for fc, p in free_polys.items():
            g_polys[fc] = p
        for ri, pc in enumerate(pivs_c):
            p0 = _qq_to_frac(rref_c[ri, n_g].element)
            p1 = _qq_to_frac(rref_c[ri, n_g + 1].element)
            p2 = _qq_to_frac(rref_c[ri, n_g + 2].element)
            for fc in free_c:
                cf = rref_c[ri, fc].element
                if cf:
                    qcf = _qq_to_frac(cf)
                    f0, f1, f2 = free_polys[fc]
                    p0 -= qcf * f0
                    p1 -= qcf * f1
                    p2 -= qcf * f2
            g_polys[pc] = (p0, p1, p2)

        cert = {
            "theorem": "Universal All-n m = 4 F_2^2 Exact Symbolic SOS Theorem",
            "sync_boundary": {
                "c_sharp": str(c_sharp),
                "gram_blocks": [
                    {
                        "name": b_name,
                        "size": sz,
                        "matrix": [
                            [str(gr_sharp[var_map[(b_idx, min(i, j), max(i, j))]]) for j in range(sz)]
                            for i in range(sz)
                        ],
                    }
                    for b_idx, (b_name, sz, _) in enumerate(blocks)
                ],
            },
            "symbolic_curve": {
                "c_lo": str(c_lo),
                "c_hi": str(c_hi),
                "alpha_coeffs": [str(a0), str(a1), str(a2)],
                "gram_blocks": [
                    {
                        "name": b_name,
                        "size": sz,
                        "matrix_poly": [
                            [
                                [str(x) for x in g_polys[var_map[(b_idx, min(i, j), max(i, j))]]]
                                for j in range(sz)
                            ]
                            for i in range(sz)
                        ],
                    }
                    for b_idx, (b_name, sz, _) in enumerate(blocks)
                ],
            },
        }
        try:
            rep = verify_m4_universal_sos(cert)
            _write_exact_json(OUT_DIR / "m4_universal_f22_sos.json", cert)
            print(
                f"[m4] VERIFIED & WROTE m4_universal_f22_sos.json (D_p={D_p}, {time.time() - t0:.2f}s)",
                flush=True,
            )
            return rep
        except ValueError as exc:
            print(f"  [m4] D_p={D_p} retry: {exc}", flush=True)
    raise ArithmeticError("failed to synthesize m4 universal symbolic SOS")


# ==============================================================================================
# 1B. Universal All-(n, m) Exact Symbolic Q(m)[n] S_n x S_m Projector SOS Certificate
# ==============================================================================================


def build_all_nm_universal_cert() -> dict:
    t0 = time.time()
    spec = build_universal_all_nm_blocks()
    blocks = spec["blocks"]
    all_monos = spec["all_monos"]
    midx = spec["midx"]
    k_id, k_diag, k_off = spec["k_id"], spec["k_diag"], spec["k_off"]
    var_list = spec["var_list"]
    var_map = spec["var_map"]
    n_g = len(var_list)

    m_sym = sp.Symbol("m")
    F_qm = sp.QQ.frac_field(m_sym)

    def pm_to_sym(pm):
        return sum(cf * m_sym**d for d, cf in enumerate(pm))

    def pm_eval_f(pm, mv: float) -> float:
        r = 0.0
        for v in reversed(pm):
            r = r * mv + float(v)
        return r

    A_sym = [[F_qm.zero for _ in range(n_g)] for _ in range(len(all_monos))]
    for bi, (_, sz, Ms) in enumerate(blocks):
        for i in range(sz):
            for j in range(i, sz):
                col = var_map[(bi, i, j)]
                if i == j:
                    for k, pnm in Ms[i][i].items():
                        for dn, pm in pnm.items():
                            A_sym[midx[(k, dn)]][col] += F_qm.from_sympy(pm_to_sym(pm))
                else:
                    for k, pnm in Ms[i][j].items():
                        for dn, pm in pnm.items():
                            A_sym[midx[(k, dn)]][col] += F_qm.from_sympy(pm_to_sym(pm))
                    for k, pnm in Ms[j][i].items():
                        for dn, pm in pnm.items():
                            A_sym[midx[(k, dn)]][col] += F_qm.from_sympy(pm_to_sym(pm))

    kern_defs = [
        (0, [sp.Integer(1), m_sym * (m_sym - 1), sp.Integer(0), sp.Integer(0)]),
        (5, [sp.Integer(1), m_sym - 2, sp.Integer(0), sp.Integer(0)]),
    ]
    kern_sym = []
    for bi, wv in kern_defs:
        sz = blocks[bi][1]
        for i in range(sz):
            row = [F_qm.zero] * n_g
            for j in range(sz):
                if wv[j] == 0:
                    continue
                a, b = (i, j) if i <= j else (j, i)
                row[var_map[(bi, a, b)]] += F_qm.from_sympy(wv[j])
            if any(v != F_qm.zero for v in row):
                kern_sym.append(row)

    b_sym = [F_qm.zero] * (len(all_monos) + len(kern_sym))
    b_sym[midx[(k_id, 4)]] = F_qm.from_sympy(2 * m_sym * (m_sym - 1) * (m_sym + 13))
    b_sym[midx[(k_diag, 3)]] = F_qm.from_sympy(-2 * (m_sym + 13))
    b_sym[midx[(k_diag, 2)]] = F_qm.from_sympy(26 * m_sym)
    b_sym[midx[(k_off, 2)]] = F_qm.from_sympy(26 * m_sym)

    dm = DomainMatrix(
        [row + [bv] for row, bv in zip(A_sym + kern_sym, b_sym)],
        (len(all_monos) + len(kern_sym), n_g + 1),
        F_qm,
    )
    rref_dm, pivs = dm.rref()
    free_cols = [c for c in range(n_g) if c not in set(pivs)]
    n_f = len(free_cols)

    piv_rhs = [sp.lambdify(m_sym, F_qm.to_sympy(rref_dm[ri, n_g].element)) for ri in range(len(pivs))]
    piv_mat = [
        [sp.lambdify(m_sym, -F_qm.to_sympy(rref_dm[ri, fc].element)) for fc in free_cols]
        for ri in range(len(pivs))
    ]

    def eval_sys(mv: float):
        gb = np.zeros(n_g)
        Mf = np.zeros((n_g, n_f))
        for j, fc in enumerate(free_cols):
            Mf[fc, j] = 1.0
        for ri, pc in enumerate(pivs):
            gb[pc] = float(piv_rhs[ri](mv))
            for j in range(n_f):
                Mf[pc, j] = float(piv_mat[ri][j](mv))
        return gb, Mf

    def get_T_mats(mv: float):
        Ts = []
        for bi, (_, sz, Ms) in enumerate(blocks):
            dsc = [
                math.sqrt(
                    math.sqrt(
                        sum(
                            (pm_eval_f(pm, mv) * (mv ** (len(k[0]) + len(k[1]) - 2))) ** 2
                            for k, pnm in Ms[i][i].items()
                            for _, pm in pnm.items()
                        )
                    )
                )
                for i in range(sz)
            ]
            D = np.diag([d / (mv**1.5) for d in dsc])
            if bi == 0:
                w = np.array([1.0, mv * (mv - 1.0), 0.0, 0.0]) / np.array(dsc)
                w /= np.linalg.norm(w)
                U, _, _ = la.svd(w[:, None], full_matrices=True)
                Qb = U[:, 1:]
            elif bi == 5:
                w = np.array([1.0, mv - 2.0, 0.0, 0.0]) / np.array(dsc)
                w /= np.linalg.norm(w)
                U, _, _ = la.svd(w[:, None], full_matrices=True)
                Qb = U[:, 1:]
            else:
                Qb = np.eye(sz)
            Ts.append(D @ Qb)
        return Ts

    def block_op_m_deg(bi: int, i: int) -> int:
        _, _, Ms = blocks[bi]

        def dval(mv: float) -> float:
            return math.sqrt(
                math.sqrt(
                    sum(
                        (pm_eval_f(pm, mv) * (mv ** (len(k[0]) + len(k[1]) - 2))) ** 2
                        for k, pnm in Ms[i][i].items()
                        for _, pm in pnm.items()
                    )
                )
            )

        return round(math.log(dval(20.0) / dval(10.0), 2.0))

    free_base_pow = [
        3 - block_op_m_deg(var_list[fc][0], var_list[fc][1]) - block_op_m_deg(var_list[fc][0], var_list[fc][2])
        for fc in free_cols
    ]

    deg_inv = 3
    n_basis = deg_inv + 1
    ks = np.arange(14)
    nodes = 8.5 - 4.5 * np.cos(np.pi * ks / 13.0)
    n_opt = 1 + n_f * n_basis
    rt2 = math.sqrt(2.0)
    rows, cols, vals, b_list, cones = [], [], [], [], []
    row_cur = 0
    for mv in nodes:
        gb, Mf = eval_sys(float(mv))
        Ts = get_T_mats(float(mv))
        for bi, (_, sz, _) in enumerate(blocks):
            T = Ts[bi]
            r = T.shape[1]
            cones.append(clarabel.PSDTriangleConeT(r))
            Gb = np.array([[gb[var_map[(bi, min(i, j), max(i, j))]] for j in range(sz)] for i in range(sz)])
            Hb = T.T @ Gb @ T
            Hcs = [
                T.T
                @ np.array([[Mf[var_map[(bi, min(i, j), max(i, j))], fi] for j in range(sz)] for i in range(sz)])
                @ T
                for fi in range(n_f)
            ]
            pos = 0
            for jj in range(r):
                for ii in range(jj + 1):
                    mult = rt2 if ii != jj else 1.0
                    if ii == jj:
                        rows.append(row_cur + pos)
                        cols.append(0)
                        vals.append(1.0)
                    for fi in range(n_f):
                        v = Hcs[fi][ii, jj]
                        if abs(v) > 1e-14:
                            ep = free_base_pow[fi]
                            for bk in range(n_basis):
                                rows.append(row_cur + pos)
                                cols.append(1 + fi * n_basis + bk)
                                vals.append(-v * (float(mv) ** (ep - bk)) * mult)
                    b_list.append(Hb[ii, jj] * mult)
                    pos += 1
            row_cur += r * (r + 1) // 2

    A_sdp = ssp.csc_matrix((vals, (rows, cols)), shape=(row_cur, n_opt))
    P_sdp = ssp.diags([0.0] + [1e-5] * (n_f * n_basis), format="csc")
    q_sdp = np.zeros(n_opt)
    q_sdp[0] = -1.0
    st = clarabel.DefaultSettings()
    st.verbose = False
    st.max_threads = 2
    sol = clarabel.DefaultSolver(P_sdp, q_sdp, A_sdp, np.array(b_list), cones, st).solve()
    cf_f = np.array(sol.x[1:]).reshape((n_f, n_basis))

    def sympy_to_rat_dict(expr) -> dict:
        num, den = sp.fraction(sp.together(sp.cancel(expr)))
        pn = sp.Poly(num, m_sym).all_coeffs()[::-1] if num != 0 else []
        pd = sp.Poly(den, m_sym).all_coeffs()[::-1]
        return {
            "num": [str(Fraction(int(c.p), int(c.q))) for c in pn],
            "den": [str(Fraction(int(c.p), int(c.q))) for c in pd],
        }

    for D_com in (100000, 1000000):
        free_exprs = {}
        for fi, fc in enumerate(free_cols):
            ep = free_base_pow[fi]
            ex = sp.Integer(0)
            for bk in range(n_basis):
                c_q = sp.Rational(round(float(cf_f[fi, bk]) * D_com), D_com)
                if c_q:
                    ex += c_q * (m_sym ** (ep - bk))
            free_exprs[fc] = sp.cancel(ex)
        g_exprs = [None] * n_g
        for fc, ex in free_exprs.items():
            g_exprs[fc] = ex
        for ri, pc in enumerate(pivs):
            val = F_qm.to_sympy(rref_dm[ri, n_g].element)
            for fc in free_cols:
                cf = F_qm.to_sympy(rref_dm[ri, fc].element)
                if cf != 0:
                    val -= cf * free_exprs[fc]
            g_exprs[pc] = sp.cancel(val)

        g_dicts = [sympy_to_rat_dict(ex) for ex in g_exprs]
        cert = {
            "theorem": "Universal All-(n, m) Exact Symbolic Q(m)[n] S_n x S_m Projector SOS Theorem",
            "c_univ_formula": "(m + 13) / (26 * m)",
            "m_lo": "4",
            "m_hi": "13",
            "gram_blocks": [
                {
                    "name": b_name,
                    "size": sz,
                    "matrix_rat": [
                        [g_dicts[var_map[(bi, min(i, j), max(i, j))]] for j in range(sz)] for i in range(sz)
                    ],
                }
                for bi, (b_name, sz, _) in enumerate(blocks)
            ],
        }
        try:
            rep = verify_all_nm_universal_sos(cert)
            _write_exact_json(OUT_DIR / "all_nm_universal_projector_sos.json", cert)
            print(
                f"[all_nm] VERIFIED & WROTE all_nm_universal_projector_sos.json (D_com={D_com}, {time.time() - t0:.2f}s)",
                flush=True,
            )
            return rep
        except ValueError as exc:
            print(f"  [all_nm] D_com={D_com} retry: {exc}", flush=True)
    raise ArithmeticError("failed to synthesize all-(n, m) universal symbolic SOS")


# ==============================================================================================
# 3. Exact Zero-Remainder Integer-LDL^T Unitary Character-Basis Bundles (R C R + flint)
# ==============================================================================================


class Phase5UnitarySDP:
    """Fast exact R C R unitary character-basis SDP + exact zero-remainder flint rounder."""

    def __init__(self, group: str, n: int, level: str):
        self.group = group
        self.n = n
        self.m = {"f22": 4, "z3": 3, "z5": 5, "z6": 6}[group]
        self.level = level
        self.units = tuple(u for u in range(1, self.m) if math.gcd(u, self.m) == 1) if group != "f22" else ()
        t0 = time.time()
        self.all_words, self.max_v = self._build_words()
        self.by_sec: dict[int, list] = defaultdict(list)
        for w in self.all_words:
            sec = f22_sector(w) if group == "f22" else zm_charge(self.m, w)
            self.by_sec[sec].append(w)
        rel_parts = [lam for lam in partitions(n) if n - lam[0] <= self.max_v]
        self.sn_tables = {lam: build_exact_rcr_tables(n, lam, self.max_v) for lam in rel_parts}
        self.layout, self.polys, self.keys = self._build_blocks(rel_parts)
        self.key_list = [k for k, _ in sorted(self.keys.items(), key=lambda kv: kv[1])]
        print(
            f"[{group}] ({n},{self.m}) level={level}: {len(self.layout)} blocks, "
            f"max_k={max(len(b['raw_words']) for b in self.layout)}, orbs={len(self.keys)} ({time.time() - t0:.2f}s)",
            flush=True,
        )

    def _build_words(self):
        n, m, group, level = self.n, self.m, self.group, self.level
        if group == "f22":
            letters = [4 * x + r for x in range(n) for r in (1, 2, 3)]
            l1 = [(ell,) for ell in letters]
            l2 = [(a, b) for a in letters for b in letters if a // 4 != b // 4]
            all_w = [ID_WORD] + [(w, ()) for w in l1] + [((), w) for w in l1] + [(u, v) for u in l1 for v in l1]
            all_w += [(w, ()) for w in l2] + [((), w) for w in l2]
            max_v = 2
            if level == "paired":
                for u in l2:
                    xs = {u[0] // 4, u[1] // 4}
                    for v in l1:
                        if v[0] // 4 in xs:
                            all_w.append((u, v))
                            all_w.append((v, u))
            return list(dict.fromkeys(all_w)), max_v

        letters = [(x, e) for x in range(n) for e in range(1, m)]
        l1 = [(ell,) for ell in letters]
        l2 = [(u, v) for u in letters for v in letters if u[0] != v[0]]
        all_w = [ID_WORD] + [(w, ()) for w in l1] + [((), w) for w in l1] + [(u, v) for u in l1 for v in l1]
        all_w += [(w, ()) for w in l2] + [((), w) for w in l2]
        max_v = 2
        if level == "matched":
            for u in l2:
                x, a = u[0]
                y, b = u[1]
                for z in (x, y):
                    c0 = (-a - b) % m
                    if c0 != 0:
                        all_w.append((u, ((z, c0),)))
                        all_w.append((((z, c0),), u))
                    if a == b:
                        all_w.append((u, ((z, a),)))
                        all_w.append((((z, a),), u))
        elif level == "z3_full3":
            max_v = 3
            for u in l2:
                for v in l1:
                    all_w.append((u, v))
                    all_w.append((v, u))
            for u in l2:
                x, _ = u[0]
                for c in (1, 2):
                    all_w.append((u + ((x, c),), ()))
                    all_w.append(((), u + ((x, c),)))
        return list(dict.fromkeys(all_w)), max_v

    def _sectors(self):
        if self.group == "f22":
            return [(0, ["triv", "sign", "std"]), (1, [1, -1])]
        if self.group == "z3":
            return [(0, [1, -1]), (1, [0])]
        if self.group == "z5":
            return [(0, [0, 1, 2]), (1, [0])]
        if self.group == "z6":
            return [(0, [1, -1]), (3, [1, -1]), (1, [0]), (2, [0])]
        raise ValueError(self.group)

    def _project(self, label, w):
        if self.group == "f22":
            return f22_proj_word(label, w, self.sn_tables)
        return zm_proj_word(self.m, label, w, self.sn_tables)

    def _entry(self, u, v):
        if self.group == "f22":
            return f22_moment_key(f22_mul_side(u[0][::-1], v[0]), f22_mul_side(u[1][::-1], v[1]))
        return zm_moment_key(
            self.m,
            zm_mul_side(self.m, zm_dag_side(self.m, u[0]), v[0]),
            zm_mul_side(self.m, zm_dag_side(self.m, u[1]), v[1]),
            self.units,
        )

    def game_poly(self, p: Fraction) -> dict:
        g: dict = defaultdict(Fraction)
        g[ID_WORD] = (1 - p) * Fraction(self.m - 1, self.m) + p * Fraction(1, self.m)
        if self.group == "f22":
            g[f22_moment_key((1,), (1,))] += p * Fraction(3, 4)
            g[f22_moment_key((1,), (5,))] -= (1 - p) * Fraction(3, 4)
        else:
            for e in range(1, self.m):
                g[zm_moment_key(self.m, ((0, e),), ((0, self.m - e),), self.units)] += p * Fraction(1, self.m)
                g[zm_moment_key(self.m, ((0, e),), ((1, self.m - e),), self.units)] -= (1 - p) * Fraction(1, self.m)
        return dict(g)

    def _build_blocks(self, rel_parts):
        layout, all_polys = [], []
        keys = {ID_WORD: 0}
        mk_cache: dict = {}
        for sec, c_irreps in self._sectors():
            wlist = self.by_sec[sec]
            for lam in rel_parts:
                for ci in c_irreps:
                    for sw in (1, -1):
                        label = (sec, lam, ci, sw)
                        basis_w, basis_cols, piv_word, piv_vecs = [], [], [], []
                        for w in wlist:
                            col = self._project(label, w)
                            if not col:
                                continue
                            v = {k: float(val) for k, val in col.items()}
                            for pw, pv in zip(piv_word, piv_vecs):
                                if pw in v:
                                    fac = v[pw] / pv[pw]
                                    for k2, val2 in pv.items():
                                        nv = v.get(k2, 0.0) - fac * val2
                                        if abs(nv) < 1e-10:
                                            v.pop(k2, None)
                                        else:
                                            v[k2] = nv
                            if v:
                                pw = max(v, key=lambda k2: abs(v[k2]))
                                piv_word.append(pw)
                                piv_vecs.append(v)
                                basis_w.append(w)
                                basis_cols.append(col)
                        if not basis_w:
                            continue
                        k = len(basis_w)
                        blk_polys = []
                        words_dag = [
                            (w[0][::-1], w[1][::-1])
                            if self.group == "f22"
                            else (zm_dag_side(self.m, w[0]), zm_dag_side(self.m, w[1]))
                            for w in basis_w
                        ]
                        for j in range(k):
                            col = basis_cols[j]
                            for i in range(j + 1):
                                uad, ubd = words_dag[i]
                                pol: Counter = Counter()
                                for v, cv in col.items():
                                    if self.group == "f22":
                                        pa = f22_mul_side(uad, v[0])
                                        pb = f22_mul_side(ubd, v[1])
                                        ek = mk_cache.get((pa, pb))
                                        if ek is None:
                                            ek = f22_moment_key(pa, pb)
                                            mk_cache[(pa, pb)] = ek
                                    else:
                                        pa = zm_mul_side(self.m, uad, v[0])
                                        pb = zm_mul_side(self.m, ubd, v[1])
                                        ek = mk_cache.get((pa, pb))
                                        if ek is None:
                                            ek = zm_moment_key(self.m, pa, pb, self.units)
                                            mk_cache[(pa, pb)] = ek
                                    pol[ek] += cv
                                pol_nz = {ek: cv for ek, cv in pol.items() if cv}
                                for ek in pol_nz:
                                    if ek not in keys:
                                        keys[ek] = len(keys)
                                blk_polys.append(pol_nz)
                        layout.append(
                            {
                                "sec": sec,
                                "lam": list(lam),
                                "c_irrep": ci,
                                "sw": sw,
                                "raw_label": label,
                                "raw_words": basis_w,
                                "proj_cols": basis_cols,
                            }
                        )
                        all_polys.append(blk_polys)
        return layout, all_polys, keys

    def public_blocks(self) -> list[dict]:
        out = []
        for b in self.layout:
            if self.group == "f22":
                bw = [[list(w[0]), list(w[1])] for w in b["raw_words"]]
            else:
                bw = [[[list(p) for p in w[0]], [list(p) for p in w[1]]] for w in b["raw_words"]]
            out.append(
                {
                    "sec": b["sec"],
                    "lam": b["lam"],
                    "c_irrep": b["c_irrep"],
                    "sw": b["sw"],
                    "basis_words": bw,
                }
            )
        return out

    def solve_primal_val(self, p: Fraction) -> float:
        n_y = len(self.keys)
        rows, cols, vals = [0], [self.keys[ID_WORD]], [1.0]
        b_list = [1.0]
        cones = [clarabel.ZeroConeT(1)]
        rt2 = math.sqrt(2.0)
        row_cur = 1
        for b, blk_polys in zip(self.layout, self.polys):
            k = len(b["raw_words"])
            dim = k * (k + 1) // 2
            mx = max(abs(cv) for pol in blk_polys for cv in pol.values())
            sc = float(mx) if mx > 0 else 1.0
            cones.append(clarabel.PSDTriangleConeT(k))
            pos = 0
            for j in range(k):
                for i in range(j + 1):
                    mult = rt2 if i != j else 1.0
                    for ek, cv in blk_polys[pos].items():
                        rows.append(row_cur + pos)
                        cols.append(self.keys[ek])
                        vals.append(-float(cv) * mult / sc)
                    pos += 1
            b_list.extend([0.0] * dim)
            row_cur += dim
        A = ssp.csc_matrix((vals, (rows, cols)), shape=(row_cur, n_y))
        gp = self.game_poly(p)
        q = np.zeros(n_y)
        for ek, cv in gp.items():
            q[self.keys[ek]] = -float(cv)
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.max_threads = 2
        st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-10
        sol = clarabel.DefaultSolver(ssp.csc_matrix((n_y, n_y)), q, A, np.array(b_list), cones, st).solve()
        if str(sol.status) not in ("Solved", "AlmostSolved"):
            raise ArithmeticError(f"primal SDP failed at p={p}: {sol.status}")
        return float(-sol.obj_val)

    def _sync_faces(self) -> list[np.ndarray]:
        """Compute exact integer basis matrices K for the synchronous-vanishing face on each block."""
        n, m, group = self.n, self.m, self.group
        basis = list(self.all_words)
        idx = {w: i for i, w in enumerate(basis)}
        entries, row_indices, col_indices = [], [], []
        rel_cnt = 0

        def add_rel(terms):
            nonlocal rel_cnt
            if all(w in idx for w, _ in terms):
                for w, coef in terms:
                    row_indices.append(idx[w])
                    col_indices.append(rel_cnt)
                    entries.append(coef)
                rel_cnt += 1

        if group == "f22":
            def append_f22(word, side, letter):
                ext = f22_mul_side(word[side], (letter,))
                return (word[0], ext) if side else (ext, word[1])

            letters = [4 * x + r for x in range(n) for r in (1, 2, 3)]
            l1 = [(ell,) for ell in letters]
            l2 = [(a, b) for a in letters for b in letters if a // 4 != b // 4]
            all_seeds = [ID_WORD] + [(w, ()) for w in l1] + [((), w) for w in l1] + [(u, v) for u in l1 for v in l1]
            if self.level != "2":
                all_seeds += [(w, ()) for w in l2] + [((), w) for w in l2]
            for i, w in enumerate(basis):
                for letter in range(1, 4 * n):
                    if letter % 4:
                        other = append_f22(append_f22(w, 0, letter), 1, letter)
                        if idx.get(other, -1) > i:
                            add_rel([(w, 1), (other, -1)])
            for w in all_seeds:
                for side in (0, 1):
                    for r in (1, 2, 3):
                        add_rel([(append_f22(w, side, 4 * x + r), 1) for x in range(n)])
        else:
            def append_zm(word, side, letter):
                ext = zm_mul_side(m, word[side], (letter,))
                return (word[0], ext) if side else (ext, word[1])

            letters = [(x, e) for x in range(n) for e in range(1, m)]
            l1 = [(ell,) for ell in letters]
            l2 = [(u, v) for u in letters for v in letters if u[0] != v[0]]
            all_seeds = [ID_WORD] + [(w, ()) for w in l1] + [((), w) for w in l1]
            if self.level != "2":
                all_seeds += [(u, v) for u in l1 for v in l1] + [(w, ()) for w in l2] + [((), w) for w in l2]
            for i, w in enumerate(basis):
                for x in range(n):
                    for e in range(1, m):
                        other = append_zm(append_zm(w, 0, (x, e)), 1, (x, m - e))
                        if idx.get(other, -1) > i:
                            add_rel([(w, 1), (other, -1)])
            for w in all_seeds:
                for side in (0, 1):
                    for e in range(1, m):
                        add_rel([(append_zm(w, side, (x, e)), 1) for x in range(n)])

        V = ssp.csc_matrix((entries, (row_indices, col_indices)), shape=(len(basis), rel_cnt))
        faces = []
        for b in self.layout:
            w_list = b["raw_words"]
            k = len(w_list)
            ids = [idx[t] for t in w_list]
            pc = np.zeros((len(basis), k), dtype=np.int64)
            for j, col in enumerate(b["proj_cols"]):
                for u, c in col.items():
                    pc[idx[u], j] = c
            rhs = (V.T @ pc).T
            _, R, cols = la.qr(rhs, mode="economic", pivoting=True)
            rank = int(np.count_nonzero(np.abs(R.diagonal()) > 1e-8))
            if rank == 0:
                faces.append(np.empty((k, 0), dtype=np.int64))
                continue
            P = flint.fmpz_mat(k, k, pc[ids].ravel().tolist())
            D = P.solve(flint.fmpz_mat(k, rank, rhs[:, cols[:rank]].ravel().tolist()))
            H, _ = D.transpose().rref()
            out = []
            for i in range(rank):
                vs = [Fraction(int(H[i, j].p), int(H[i, j].q)) for j in range(k)]
                den = math.lcm(*(v.denominator for v in vs))
                out.append([int(v * den) for v in vs])
            faces.append(np.array(out, dtype=np.int64).T)
        return faces

    def solve_exact_zero_remainder(self, p: Fraction, lam: Fraction, use_sync_face: bool) -> dict:
        """Solve whitened dual margin SDP and round via flint to EXACT ZERO REMAINDER integer PSD Gram blocks."""
        t0 = time.time()
        faces = self._sync_faces() if use_sync_face else [np.eye(len(b["raw_words"]), dtype=np.int64) for b in self.layout]

        matrices, sizes = [], []
        keys = self.key_list
        key_idx = self.keys
        for b, polys, K in zip(self.layout, self.polys, faces):
            k = len(b["raw_words"])
            r = K.shape[1]
            if r == 0:
                continue
            local = sorted({w for pol in polys for w in pol})
            lids = {w: i for i, w in enumerate(local)}
            # Use exact Python object arithmetic if int64 could overflow
            M_obj = np.zeros((len(local), k, k), dtype=object)
            for j in range(k):
                for i in range(j + 1):
                    for w, a in polys[j * (j + 1) // 2 + i].items():
                        M_obj[lids[w], i, j] = M_obj[lids[w], j, i] = int(a)
            K_obj = K.astype(object)
            reduced = np.einsum("ai,xab,bj->xij", K_obj, M_obj, K_obj) if use_sync_face else M_obj
            T = np.zeros((len(keys), r * (r + 1) // 2), dtype=object)
            kidx = [key_idx[w] for w in local]
            for j in range(r):
                for i in range(j + 1):
                    mult = 1 if i == j else 2
                    col_pos = j * (j + 1) // 2 + i
                    for li, ki in enumerate(kidx):
                        v = mult * int(reduced[li, i, j])
                        if v:
                            T[ki, col_pos] = v
            matrices.append(T)
            sizes.append(r)

        A_eq_obj = np.hstack(matrices)
        A_eq_flt = A_eq_obj.astype(float)

        scale = np.maximum(np.abs(A_eq_flt).max(axis=0), 1.0)
        As = A_eq_flt / scale
        row_scale = np.maximum(np.abs(As).max(axis=1), 1e-20)
        As /= row_scale[:, None]
        _, R, pr = la.qr(As.T, mode="economic", pivoting=True)
        rank = int(np.count_nonzero(np.abs(R.diagonal()) > np.abs(R[0, 0]) * 1e-10))
        rows = pr[:rank]
        cols = la.qr(As[rows], mode="economic", pivoting=True)[2][:rank]

        target = {w: -v for w, v in self.game_poly(p).items()}
        target[ID_WORD] = target.get(ID_WORD, Fraction(0)) + lam
        b_rat = [target.get(w, Fraction(0)) for w in keys]
        b_flt = np.array([float(v) for v in b_rat])

        # Whitened dual margin maximization
        mats, traces, trans = [], 0, []
        pos = 0
        for k in sizes:
            nn = k * (k + 1) // 2
            ui, uj = np.tril_indices(k)
            sc = np.where(ui == uj, 1.0, math.sqrt(2.0))
            X = np.zeros((len(rows), k, k))
            coeffs = A_eq_flt[rows, pos : pos + nn] / np.where(ui == uj, 1.0, 2.0)
            X[:, ui, uj] = X[:, uj, ui] = coeffs
            eye = np.zeros((k, k))
            eye[ui, uj] = eye[uj, ui] = A_eq_flt[0, pos : pos + nn] / np.where(ui == uj, 1.0, 2.0)
            # Ensure eye is strictly PD for Cholesky whitening
            ev_e, Q_e = la.eigh(eye)
            ev_e = np.maximum(ev_e, max(float(ev_e.max()) * 1e-12, 1e-12))
            D = (Q_e * (1.0 / np.sqrt(ev_e))) @ Q_e.T
            X = D @ X @ D.T
            traces = traces + np.trace(X, axis1=1, axis2=2)
            V = (X[:, ui, uj] * sc).T
            V[np.abs(V) < 1e-12] = 0.0
            mats.append(ssp.csc_matrix(-V))
            trans.append(D)
            pos += nn

        M_mat = ssp.vstack([ssp.csc_matrix(traces[None]), *mats], format="csc")
        nr = len(rows)
        rs = 1.0 / np.maximum(np.asarray(np.abs(M_mat).max(axis=0).toarray()).ravel(), 1e-12)
        M_mat = (M_mat @ ssp.diags(rs)).tocsc()
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.max_threads = 2
        st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-10
        so = clarabel.DefaultSolver(
            ssp.csc_matrix((nr, nr)),
            b_flt[rows] * rs,
            M_mat,
            np.r_[1.0, np.zeros(pos)],
            [clarabel.ZeroConeT(1), *(clarabel.PSDTriangleConeT(k) for k in sizes)],
            st,
        ).solve()
        margin = float(-so.z[0])
        print(
            f"  [{'sync' if use_sync_face else 'interior'}] ({self.n},{self.m}) {self.group} p={p} lam={float(lam):.8f}: "
            f"status={so.status}, margin={margin:.3e}, rank={rank}/{A_eq_flt.shape[0]} ({time.time() - t0:.2f}s)",
            flush=True,
        )
        if str(so.status) not in ("Solved", "AlmostSolved") or margin <= 0:
            raise ArithmeticError(f"positive margin not found at p={p}, lam={lam}: {so.status}, margin={margin}")

        g_out = []
        pos = 1
        for D in trans:
            k = len(D)
            ui, uj = np.tril_indices(k)
            nn = len(ui)
            Z = np.zeros((k, k))
            Z[ui, uj] = Z[uj, ui] = np.array(so.z[pos : pos + nn]) / np.where(ui == uj, 1.0, math.sqrt(2.0))
            G = D.T @ (Z - so.z[0] * np.eye(k)) @ D
            g_out.extend(G[ui, uj])
            pos += nn
        g_arr = np.array(g_out)

        # Exact rational zero-remainder projection via flint fmpz_mat.solve
        S_entries = [int(A_eq_obj[int(r_i), int(c_i)]) for r_i in rows for c_i in cols]
        S = flint.fmpz_mat(rank, rank, S_entries)
        den = math.lcm(1 << 44, *(v.denominator for v in b_rat))
        X_int = [round(float(v) * den) for v in g_arr]
        rhs_int = [
            int(b_rat[int(r_i)] * den) - sum(int(a) * v for a, v in zip(A_eq_obj[int(r_i)], X_int) if a)
            for r_i in rows
        ]
        D_sol = S.solve(flint.fmpz_mat(rank, 1, rhs_int))
        exact = [Fraction(v, den) for v in X_int]
        for i, c_i in enumerate(cols):
            v = D_sol[i, 0]
            exact[int(c_i)] += Fraction(int(v.p), int(v.q) * den)

        grams = []
        pos = 0
        for K in faces:
            k, r = K.shape
            if r == 0:
                grams.append({"upper_triangle": [0] * (k * (k + 1) // 2), "denominator": 1})
                continue
            H = np.zeros((r, r), dtype=object)
            for j in range(r):
                for i in range(j + 1):
                    H[i, j] = H[j, i] = exact[pos]
                    pos += 1
            G = (K.astype(object) @ H @ K.T.astype(object)) if use_sync_face else H
            coeffs = [Fraction(G[i, j]) for j in range(k) for i in range(j + 1)]
            gden = math.lcm(*(v.denominator for v in coeffs)) if coeffs else 1
            upper = [int(v * gden) for v in coeffs]
            # Immediate exact integer LDL^T sanity check
            G_int = [[0] * k for _ in range(k)]
            p2 = 0
            for j in range(k):
                for i in range(j + 1):
                    G_int[i][j] = G_int[j][i] = upper[p2]
                    p2 += 1
            ok, msg, _ = ldl_psd_integer(G_int)
            if not ok:
                raise ArithmeticError(f"rounded Gram block failed integer LDL^T: {msg}")
            grams.append({"upper_triangle": upper, "denominator": gden})

        return {"p": str(p), "lambda": str(lam), "grams": grams}


def _round_up_fraction(val: float, eps: Fraction, den: int = 1000000) -> Fraction:
    base = Fraction(math.ceil(val * den), den)
    return base + eps


def build_bundle(group: str, n: int, level: str, out_name: str, interior_ps: list[Fraction], tight_p: Fraction | None) -> dict:
    sdp = Phase5UnitarySDP(group, n, level)
    points = []
    for p in interior_ps:
        val = sdp.solve_primal_val(p)
        lam = _round_up_fraction(val, Fraction(1, 20000))
        points.append(sdp.solve_exact_zero_remainder(p, lam, use_sync_face=False))
    if tight_p is not None:
        sv = synchronous_quantum_value(n, sdp.m, tight_p)
        points.append(sdp.solve_exact_zero_remainder(tight_p, sv, use_sync_face=True))

    bundle = {
        "n": n,
        "m": sdp.m,
        "group": group,
        "level": level,
        "max_v": sdp.max_v,
        "blocks": sdp.public_blocks(),
        "points": points,
    }
    rep = verify_unitary_bundle_phase5(bundle)
    _write_exact_json(OUT_DIR / out_name, bundle)
    print(f"VERIFIED & WROTE {out_name}: {len(points)} exact zero-remainder points", flush=True)
    return rep


def write_master_summary() -> dict:
    baselines = verify_phase2_3_baselines()
    m4_rep = verify_m4_universal_sos(load_exact_json(OUT_DIR / "m4_universal_f22_sos.json"))
    nm_rep = verify_all_nm_universal_sos(load_exact_json(OUT_DIR / "all_nm_universal_projector_sos.json"))
    strat_rep = verify_all_phase5_strategies()
    b74 = verify_unitary_bundle_phase5(load_exact_json(OUT_DIR / "cert_n7_m4_f22.json"))
    b75 = verify_unitary_bundle_phase5(load_exact_json(OUT_DIR / "cert_n7_m5_z5.json"))
    b76 = verify_unitary_bundle_phase5(load_exact_json(OUT_DIR / "cert_n7_m6_z6.json"))
    b63 = verify_unitary_bundle_phase5(load_exact_json(OUT_DIR / "cert_n6_m3_z3_full3.json"))
    prior_art = load_exact_json(OUT_DIR / "prior_art_phase5.json")

    chords = {
        "7_4": verify_chord_envelope(7, 4, [(Fraction(pt["p"]), Fraction(pt["lambda"])) for pt in b74["points"]]),
        "7_5": verify_chord_envelope(7, 5, [(Fraction(pt["p"]), Fraction(pt["lambda"])) for pt in b75["points"]]),
        "7_6": verify_chord_envelope(7, 6, [(Fraction(pt["p"]), Fraction(pt["lambda"])) for pt in b76["points"]]),
    }

    target_paper = prior_art["target_paper"]
    target_arxiv_id = (
        target_paper[0]["id"].rsplit("/", 1)[-1]
        if isinstance(target_paper, list)
        else target_paper["arxiv_id"]
    )
    summary = {
        "prior_art_checked_utc": prior_art["checked_utc"],
        "target_arxiv_id": target_arxiv_id,
        "baselines": baselines,
        "m4_universal": m4_rep,
        "all_nm_universal": nm_rep,
        "strategies_and_phase_transitions": strat_rep,
        "frontier_bundles": {
            "7_4": b74,
            "7_5": b75,
            "7_6": b76,
            "6_3_bonus": b63,
        },
        "chord_envelopes": chords,
    }
    _write_exact_json(OUT_DIR / "phase5_verification.json", summary)
    print("VERIFIED & WROTE phase5_verification.json", flush=True)
    return summary


def verify_committed_only() -> None:
    """Read-only exact verification of all committed Phase 5 certificates without writing files."""
    base = verify_phase2_3_baselines()
    if not base.get("verified"):
        raise RuntimeError("Baseline verification failed")
    m4_rep = verify_m4_universal_sos(load_exact_json(OUT_DIR / "m4_universal_f22_sos.json"))
    if not m4_rep.get("verified"):
        raise RuntimeError("m=4 universal SOS verification failed")
    nm_rep = verify_all_nm_universal_sos(load_exact_json(OUT_DIR / "all_nm_universal_projector_sos.json"))
    if not nm_rep.get("verified"):
        raise RuntimeError("all-(n, m) universal SOS verification failed")
    st_rep = verify_all_phase5_strategies()
    if not st_rep.get("verified"):
        raise RuntimeError("Phase 5 strategy verification failed")
    for fname in ("cert_n7_m4_f22.json", "cert_n7_m5_z5.json", "cert_n7_m6_z6.json", "cert_n6_m3_z3_full3.json"):
        brep = verify_unitary_bundle_phase5(load_exact_json(OUT_DIR / fname))
        if not brep.get("verified"):
            raise RuntimeError(f"Unitary bundle verification failed for {fname}")
    summary = load_exact_json(OUT_DIR / "phase5_verification.json")
    if not (
        summary["baselines"]["verified"]
        and summary["m4_universal"]["verified"]
        and summary["all_nm_universal"]["verified"]
        and summary["strategies_and_phase_transitions"]["verified"]
    ):
        raise RuntimeError("phase5_verification.json check failed")
    print("OK: all committed Phase 5 certificates verified read-only (0 files written).")


def _load_discovery_deps() -> None:
    """Lazy-import floating-point SDP / CAS discovery dependencies (unused in --verify-only mode)."""
    global clarabel, flint, np, la, ssp, sp, DomainMatrix
    import clarabel as _clarabel
    import flint as _flint
    import numpy as _np
    import scipy.linalg as _la
    import scipy.sparse as _ssp
    import sympy as _sp
    from sympy.polys.matrices import DomainMatrix as _DomainMatrix

    clarabel = _clarabel
    flint = _flint
    np = _np
    la = _la
    ssp = _ssp
    sp = _sp
    DomainMatrix = _DomainMatrix


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--verify-only",
        "--check",
        action="store_true",
        dest="verify_only",
        help="Verify committed Phase 5 certificates read-only without modifying any files.",
    )
    parser.add_argument(
        "--only",
        choices=["all", "m4", "all_nm", "n7_m4", "n7_m5", "n7_m6", "n6_m3", "summary"],
        default="all",
    )
    args = parser.parse_args()

    if args.verify_only:
        verify_committed_only()
        return

    _load_discovery_deps()

    if args.only in ("all", "m4"):
        build_m4_universal_cert()
    if args.only in ("all", "all_nm"):
        build_all_nm_universal_cert()
    if args.only in ("all", "n7_m4"):
        build_bundle(
            group="f22",
            n=7,
            level="paired",
            out_name="cert_n7_m4_f22.json",
            interior_ps=[Fraction(1, 10), crossing_p(7, 4)],
            tight_p=Fraction(151, 1000),
        )
    if args.only in ("all", "n7_m5"):
        build_bundle(
            group="z5",
            n=7,
            level="matched",
            out_name="cert_n7_m5_z5.json",
            interior_ps=[Fraction(1, 12), crossing_p(7, 5)],
            tight_p=Fraction(57, 500),
        )
    if args.only in ("all", "n7_m6"):
        build_bundle(
            group="z6",
            n=7,
            level="2",
            out_name="cert_n7_m6_z6.json",
            interior_ps=[Fraction(1, 20), crossing_p(7, 6)],
            tight_p=Fraction(93, 1000),
        )
    if args.only in ("all", "n6_m3"):
        build_bundle(
            group="z3",
            n=6,
            level="z3_full3",
            out_name="cert_n6_m3_z3_full3.json",
            interior_ps=[crossing_p(6, 3)],
            tight_p=Fraction(97, 500),
        )
    if args.only in ("all", "summary"):
        write_master_summary()


if __name__ == "__main__":
    main()
