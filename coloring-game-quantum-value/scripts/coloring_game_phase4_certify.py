"""Generate and verify all Phase 4 exact certificates for the K_n colouring game.

Outputs (all in data/coloring_game_phase4/):
  1. prior_art_phase4.json       - prior-art metadata referencing committed baseline snapshots for arXiv:2611.19002v1
  2. m3_universal_sos.json       - all-n m = 3 universal symbolic Z_3 SOS certificate
                                   over Q(sqrt(6))[n] and Q(c)[n]
  3. cert_n6_m3_z3_l3.json       - exact integer-LDL^T Z_3 level 3 bundle for (6, 3)
  4. cert_n6_m4_f22.json         - exact integer-LDL^T F_2^2 full cubic bundle for (6, 4)
  5. cert_n6_m5_z5.json          - exact integer-LDL^T Z_5 level 2 bundle for (6, 5)
  6. phase4_verification.json    - master zero-float verification summary

Read-only verification (`--verify-only` / `--check`) uses only pure-Python stdlib arithmetic
from `qc_lab.coloring_game_phase4` (no solver packages required). Full certificate regeneration
additionally requires optional discovery packages (`clarabel`, `python-flint`, `numpy`, `scipy`,
`sympy`), which are lazy-imported only outside `--verify-only` mode.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import time
from collections import Counter
from fractions import Fraction
from functools import cache
from pathlib import Path

from qc_lab.coloring_game import (
    affine_value,
    ldl_psd_integer,
    synchronous_quantum_value,
)
from qc_lab.coloring_game_phase4 import (
    ID_WORD,
    UNIVERSAL_M3_SPEC,
    _f22_entry,
    _f22_game,
    _f22_moment_key,
    _f22_mul_side,
    _f22_project,
    _f22_sector,
    _poly_n_add,
    _sym_terms,
    _z3_charge,
    _z3_entry,
    _z3_flip_side,
    _z3_game,
    _z3_moment_key,
    _z3_mul_side,
    _z3_project,
    _z5_charge,
    _z5_entry,
    _z5_game,
    _z5_moment_key,
    _z5_mul_side,
    _z5_project,
    _z5_scale_side,
    build_universal_m3_blocks,
    hook_dimension,
    m3_c_from_p,
    m3_crossing_p,
    m3_p_from_c,
    m3_parabola_value,
    m3_sync_threshold_quadfield,
    partitions,
    perm_sign,
    verify_all_m3_strategies,
    verify_chord_envelope,
    verify_embedded_trine_6_5,
    verify_m3_rational_instantiation,
    verify_m3_universal_sos,
    verify_unitary_bundle,
    young_groups,
)
from qc_lab.numfield_tower import QuadField

C_SYM = None
clarabel = None
flint = None
np = None
la = None
ssp = None
sp = None
DomainMatrix = None
verify_block_certificate = None


def _load_discovery_deps() -> None:
    """Lazy-import optional discovery dependencies (not used in --verify-only mode)."""
    global C_SYM, clarabel, flint, np, la, ssp, sp, DomainMatrix, verify_block_certificate
    import clarabel as _clarabel
    import flint as _flint
    import numpy as _np
    import scipy.linalg as _la
    import scipy.sparse as _ssp
    import sympy as _sp
    from sympy.polys.matrices import DomainMatrix as _DomainMatrix
    from qc_lab.coloring_game_blocks import verify_block_certificate as _vbc

    clarabel = _clarabel
    flint = _flint
    np = _np
    la = _la
    ssp = _ssp
    sp = _sp
    DomainMatrix = _DomainMatrix
    C_SYM = sp.Symbol("c", real=True)
    verify_block_certificate = _vbc

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "data" / "coloring_game_phase4"


def _write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n")


# ----------------------------------------------------------------------------------------------
# 1. Prior-art pin
# ----------------------------------------------------------------------------------------------


def write_prior_art() -> dict:
    payload = {
        "checked_utc": "2026-12-02",
        "pinned_baseline_snapshots": [
            "data/coloring_game/prior_art.json",
            "data/coloring_game/phase3_prior_art.json",
        ],
        "target_paper": {
            "arxiv_id": "2611.19002v1",
            "title": "Quantum Coloring Games on Complete Graphs",
            "authors": ["Bolduc", "Jennings"],
            "submitted_date": "2026-11-13",
            "newer_version_found": False,
        },
        "newer_followups_found": [],
        "scope_note": (
            "Prior-art metadata rests on the repository's committed archived snapshots "
            "(data/coloring_game/prior_art.json and data/coloring_game/phase3_prior_art.json, "
            "checked 2026-12-02 across arXiv, INSPIRE, OpenAlex, Zenodo, and GitHub)."
        ),
        "external_theorem_cited": {
            "authors": ["Stanislav Kruglyak", "V. Rabanovich", "Yurii Samoilenko"],
            "year": 2002,
            "title": "On sums of projections",
            "journal": "Functional Analysis and Its Applications",
            "volume": 36,
            "pages": "182-195",
            "role": (
                "Published-by-others classification of the projection-sum spectrum Sigma_n "
                "used only to lift our proved universal SOS bound and explicit finite-d constructions "
                "to density of optimal rational points on [Lambda_n, n - Lambda_n] for all n >= 7."
            ),
        },
    }
    _write_json(OUT_DIR / "prior_art_phase4.json", payload)
    print("wrote prior_art_phase4.json", flush=True)
    return payload


# ----------------------------------------------------------------------------------------------
# 2. Universal all-n m = 3 symbolic Z_3 SOS certificate
# ----------------------------------------------------------------------------------------------


def _compute_m3_kernel_vectors():
    """Derive exact KRS (5 blocks) and Sync (2 blocks) kernel vectors symbolically in Q(c)."""
    c = C_SYM
    w = sp.Rational(-1, 2) + sp.I * sp.sqrt(3) / 2
    p0 = sp.Symbol("p0")

    def eval_single(e, is_alice):
        if is_alice:
            return (1 + (w - 1) * p0) if e == 1 else (1 + (w**2 - 1) * p0)
        return (w**2 + (w - w**2) * p0) if e == 1 else (w + (w**2 - w) * p0)

    def eval_sum(e, is_alice):
        if is_alice:
            return ((1 - c) + w * c) if e == 1 else ((1 - c) + w**2 * c)
        return (w**2 * (1 - c) + w * c) if e == 1 else (w * (1 - c) + w**2 * c)

    def reduce_p0(expr):
        poly = sp.Poly(sp.expand(expr), p0)
        c0 = poly.nth(0)
        c1 = sum(poly.nth(k) for k in range(1, poly.degree() + 1)) if poly.degree() >= 1 else sp.Integer(0)
        return sp.simplify(c0), sp.simplify(c1)

    c0_triv_seeds = [
        (0, [(1, (), ())]),
        (1, [(1, ((0, 1),), ((0, 2),))]),
        (2, [(1, ((0, 1),), ((1, 2),))]),
        (2, [(1, ((0, 1), (1, 2)), ())]),
    ]
    c0_std_seeds = [
        (0, [(1, ((0, 1),), ((0, 2),))]),
        (1, [(1, ((0, 1),), ((1, 2),))]),
        (1, [(1, ((0, 1), (1, 2)), ())]),
        (1, [(1, ((1, 2), (0, 1)), ())]),
    ]
    c1_triv_seeds = [
        (1, [(1, ((0, 1),), ())]),
        (1, [(1, ((0, 2),), ((0, 2),))]),
        (2, [(1, ((0, 2),), ((1, 2),))]),
        (2, [(1, ((0, 2), (1, 2)), ())]),
    ]
    c1_std_seeds = [
        (0, [(1, ((0, 1),), ())]),
        (0, [(1, ((0, 2),), ((0, 2),))]),
        (1, [(1, ((0, 2),), ((1, 2),))]),
        (1, [(1, ((0, 2), (1, 2)), ())]),
        (1, [(1, ((1, 2), (0, 2)), ())]),
    ]

    krs_vecs, sync_vecs = [], []
    for bidx, (_name, kind, is_c1, fs, sw, keep_idxs) in enumerate(UNIVERSAL_M3_SPEC):
        if not is_c1:
            seeds = c0_triv_seeds if kind == "triv" else c0_std_seeds
            ops_full = [(ev, t) for ev, sd in seeds if (t := _sym_terms(sd, flip_s=fs, swap_s=sw))]
        else:
            seeds = c1_triv_seeds if kind == "triv" else c1_std_seeds
            ops_full = [(ev, t) for ev, sd in seeds if (t := _sym_terms(sd, swap_s=sw))]
        ops = [ops_full[i] for i in keep_idxs]
        v_krs, v_sync = [], []
        for ev, terms in ops:
            tot = sp.Integer(0)
            tot_s = sp.Integer(0)
            for coef, a, b in terms:
                va = sp.Integer(1)
                for x, e in a:
                    va *= (
                        eval_single(e, True)
                        if (kind == "std" and x == 0) or (kind == "triv" and ev == 1)
                        else eval_sum(e, True)
                    )
                vb = sp.Integer(1)
                for x, e in b:
                    vb *= (
                        eval_single(e, False)
                        if (kind == "std" and x == 0) or (kind == "triv" and ev == 1)
                        else eval_sum(e, False)
                    )
                tot += coef * va * vb
                if (kind == "triv" and ev == 2) or (kind == "std" and ev >= 1):
                    continue
                e_sum = (sum(e for _, e in a) + sum(e for _, e in b)) % 3
                if kind == "triv":
                    tot_s += coef if e_sum == 0 else 0
                else:
                    tot_s += coef if e_sum == 1 else 0
            c0_, c1_ = reduce_p0(tot)
            v_krs.append(sp.simplify(c0_ + c * c1_) if kind == "triv" else c1_)
            v_sync.append(sp.simplify(tot_s))
        nz = next((v for v in v_krs if v != 0), None)
        if nz is not None:
            v_norm = [sp.cancel(sp.simplify(v / nz)) for v in v_krs]
            # Clear denominators in c
            lcm_den = sp.Integer(1)
            for v in v_norm:
                _, den = sp.fraction(sp.together(v))
                lcm_den = sp.lcm(lcm_den, den)
            krs_vecs.append((bidx, [sp.expand(v * lcm_den) for v in v_norm]))
        nzs = next((v for v in v_sync if v != 0), None)
        if nzs is not None:
            vs_norm = [sp.cancel(sp.simplify(v / nzs)) for v in v_sync]
            lcm_den = sp.Integer(1)
            for v in vs_norm:
                _, den = sp.fraction(sp.together(v))
                lcm_den = sp.lcm(lcm_den, den)
            sync_vecs.append((bidx, [sp.expand(v * lcm_den) for v in vs_norm]))
    return krs_vecs, sync_vecs


def _quad_solve_exact(K: QuadField, rows_A, rhs_b):
    """Exact Gaussian elimination over QuadField(D) for an overdetermined full-column-rank system."""
    m = len(rows_A)
    n = len(rows_A[0])
    M = [list(rows_A[i]) + [rhs_b[i]] for i in range(m)]
    piv_rows = []
    r = 0
    for col in range(n):
        piv = next((i for i in range(r, m) if M[i][col] != K.zero()), None)
        if piv is None:
            raise ArithmeticError(f"singular column {col}")
        M[r], M[piv] = M[piv], M[r]
        inv = K.one() / M[r][col]
        M[r] = [v * inv for v in M[r]]
        for i in range(m):
            if i != r and M[i][col] != K.zero():
                f = M[i][col]
                M[i] = [M[i][j] - f * M[r][j] for j in range(n + 1)]
        piv_rows.append(r)
        r += 1
    for i in range(r, m):
        if M[i][n] != K.zero():
            raise ArithmeticError(f"inconsistent row {i}: {M[i][n]}")
    return [M[i][n] for i in range(n)]


def _poly_coeffs_str(poly_expr) -> list[str]:
    p = sp.Poly(sp.expand(poly_expr), C_SYM)
    if p.is_zero:
        return ["0"]
    out = []
    for cf in p.all_coeffs()[::-1]:
        q = Fraction(int(cf.p), int(cf.q))
        out.append(str(q))
    return out


def build_m3_universal_sos() -> tuple[dict, dict, list[dict]]:
    t0 = time.time()
    blocks, key_list = build_universal_m3_blocks()
    krs_vecs, sync_vecs = _compute_m3_kernel_vectors()

    # Map each symmetric entry (bidx, i, j) (i <= j) to variable index 0..46
    var_map = {}
    nv = 0
    for bidx, (_name, kk, _pows, _Ms) in enumerate(blocks):
        for j in range(kk):
            for i in range(j + 1):
                var_map[(bidx, i, j)] = nv
                nv += 1
    assert nv == 47, nv

    # Collect polynomial-in-n equation rows across all 215 S_n-word orbits
    k_id = ((), ())
    k_d1 = (((0, 1),), ((0, 2),))
    k_d2 = (((0, 2),), ((0, 1),))
    k_o1 = (((0, 1),), ((1, 2),))
    k_o2 = (((0, 2),), ((1, 1),))

    def target_c_deg(sk, deg):
        if sk == k_id and deg == 4:
            return 3 * C_SYM**2 - 2 * C_SYM + 1
        if sk in (k_d1, k_d2):
            if deg == 2:
                return sp.Integer(1)
            if deg == 3:
                return -2 * C_SYM
        if sk in (k_o1, k_o2) and deg == 2:
            return sp.Integer(1)
        return sp.Integer(0)

    eq_rows_c = []
    eq_rhs_c = []
    for sk in key_list:
        by_deg: dict[int, list] = {}
        for bidx, (_name, kk, _pows, Ms_sc) in enumerate(blocks):
            for j in range(kk):
                for i in range(j + 1):
                    p_ij = (
                        Ms_sc[i][i].get(sk, ())
                        if i == j
                        else _poly_n_add(Ms_sc[i][j].get(sk, ()), Ms_sc[j][i].get(sk, ()))
                    )
                    if not p_ij:
                        continue
                    vidx = var_map[(bidx, i, j)]
                    for deg, cf in enumerate(p_ij):
                        if cf != 0:
                            if deg not in by_deg:
                                by_deg[deg] = [sp.Integer(0)] * nv
                            by_deg[deg][vidx] += sp.Integer(cf)
        for deg in sorted(by_deg):
            eq_rows_c.append(by_deg[deg])
            eq_rhs_c.append(target_c_deg(sk, deg))

    # Add 5 KRS kernel equations (G_b v_krs = 0)
    krs_rows_c = []
    for bidx, v_krs in krs_vecs:
        kk = blocks[bidx][1]
        for row_i in range(kk):
            row = [sp.Integer(0)] * nv
            for col_j in range(kk):
                a, b = (row_i, col_j) if row_i <= col_j else (col_j, row_i)
                row[var_map[(bidx, a, b)]] += v_krs[col_j]
            krs_rows_c.append(row)

    # Add 2 Sync kernel equations (G_b v_sync = 0) for c = c_*
    sync_rows_c = []
    for bidx, v_sync in sync_vecs:
        kk = blocks[bidx][1]
        for row_i in range(kk):
            row = [sp.Integer(0)] * nv
            for col_j in range(kk):
                a, b = (row_i, col_j) if row_i <= col_j else (col_j, row_i)
                row[var_map[(bidx, a, b)]] += v_sync[col_j]
            sync_rows_c.append(row)

    # 1) Solve uniquely at c_* = 1 - sqrt(6)/3 over QuadField(6)
    K = QuadField(6)
    c_star = K.one() - K.gen() * Fraction(1, 3)

    def eval_c_in_K(expr):
        p = sp.Poly(sp.expand(expr), C_SYM)
        res = K.zero()
        pw = K.one()
        for cf in p.all_coeffs()[::-1]:
            q = Fraction(int(cf.p), int(cf.q))
            res = res + pw * q
            pw = pw * c_star
        return res

    rows_K = [[eval_c_in_K(e) for e in row] for row in (eq_rows_c + krs_rows_c + sync_rows_c)]
    rhs_K = [eval_c_in_K(b) for b in (eq_rhs_c + [sp.Integer(0)] * (len(krs_rows_c) + len(sync_rows_c)))]
    sol_K = _quad_solve_exact(K, rows_K, rhs_K)
    print(f"[m3-univ] unique QuadField(6) solution at c_* solved in {time.time() - t0:.2f}s", flush=True)

    # 2) Solve 5-parameter KRS-tight family over QQ(c) via DomainMatrix.rref()
    dom = sp.QQ[C_SYM].get_field()
    all_rows_poly = eq_rows_c + krs_rows_c
    all_rhs_poly = eq_rhs_c + [sp.Integer(0)] * len(krs_rows_c)
    aug_rows = [
        [dom.from_sympy(v) for v in row] + [dom.from_sympy(b)]
        for row, b in zip(all_rows_poly, all_rhs_poly, strict=True)
    ]
    dm = DomainMatrix(aug_rows, (len(aug_rows), nv + 1), dom)
    rref_dm, pivots = dm.rref()
    free_cols = [j for j in range(nv) if j not in pivots]
    assert len(pivots) == 42 and len(free_cols) == 5, (len(pivots), free_cols)

    # Express each free variable z_j(c) = L_j(c) + (3c^2 - 6c + 1) * q_j where L_j(c_*) = sol_K[free_cols[j]]
    # Since c_* = 1 - sqrt(6)/3 -> sqrt(6) = 3*(1 - c_*), so a + b*sqrt(6) = (a + 3b) - 3b*c_*!
    q_rats = [Fraction(39, 100), Fraction(-7, 100), Fraction(0), Fraction(0), Fraction(0)]
    q_poly = 3 * C_SYM**2 - 6 * C_SYM + 1
    free_exprs = {}
    for idx_f, col in enumerate(free_cols):
        val = sol_K[col]
        a_q, b_q = val.a, val.b
        L_c = sp.Rational(a_q.numerator, a_q.denominator) + 3 * sp.Rational(b_q.numerator, b_q.denominator) * (
            1 - C_SYM
        )
        qr = sp.Rational(q_rats[idx_f].numerator, q_rats[idx_f].denominator)
        free_exprs[col] = sp.expand(L_c + q_poly * qr)

    sol_c = [None] * nv
    for col, expr in free_exprs.items():
        sol_c[col] = expr
    for row_idx, pcol in enumerate(pivots):
        val = dom.to_sympy(rref_dm[row_idx, nv].element)
        for fcol in free_cols:
            coeff = dom.to_sympy(rref_dm[row_idx, fcol].element)
            if coeff != 0:
                val -= coeff * free_exprs[fcol]
        sol_c[pcol] = sp.cancel(val)
    print(f"[m3-univ] exact QQ(c) 8-block family solved in {time.time() - t0:.2f}s", flush=True)

    # Pack JSON certificate
    blocks_c_star_json = []
    blocks_poly_c_json = []
    for bidx, (name, kk, _pows, _Ms) in enumerate(blocks):
        mat_star = [[None] * kk for _ in range(kk)]
        mat_poly = [[None] * kk for _ in range(kk)]
        for i in range(kk):
            for j in range(kk):
                a, b = (i, j) if i <= j else (j, i)
                vidx = var_map[(bidx, a, b)]
                vk = sol_K[vidx]
                mat_star[i][j] = [str(vk.a), str(vk.b)]
                num, den = sp.fraction(sp.together(sol_c[vidx]))
                mat_poly[i][j] = {"num": _poly_coeffs_str(num), "den": _poly_coeffs_str(den)}
        blocks_c_star_json.append({"name": name, "size": kk, "matrix": mat_star})
        blocks_poly_c_json.append({"name": name, "size": kk, "matrix": mat_poly})

    cert = {
        "theorem": "Universal all-n m = 3 Z_3 operator sum-of-squares certificate",
        "inequality": (
            "(3 c^2 - 2 c + 1) n^2 - 2 c n sum_x (U_x V_x^* + U_x^* V_x) + (S_U S_V^* + S_U^* S_V) >= 0 "
            "for all n >= 1 and all c in [7/50, 1 - sqrt(6)/3]"
        ),
        "c_star": "1 - sqrt(6)/3",
        "c_lo": "7/50",
        "c_sturm_hi": "23/125",
        "c_sample_mid": "1/6",
        "free_cols": free_cols,
        "q_params": [str(q) for q in q_rats],
        "blocks_c_star": blocks_c_star_json,
        "blocks_poly_c": blocks_poly_c_json,
    }
    _write_json(OUT_DIR / "m3_universal_sos.json", cert)

    # Immediately verify through zero-float verifier!
    chk = verify_m3_universal_sos(cert)
    print(f"[m3-univ] verify_m3_universal_sos OK: orbits={chk['word_orbits_checked']}, ranks_c*={chk['ranks_c_star']}, ranks_c={chk['ranks_symbolic_c']}", flush=True)

    # Instantiate concrete pure-Fraction LDL^T certificates across n = 6, 7, 8, 9, 10, 12, 20
    insts = []
    for n in (6, 7, 8, 9, 10, 12, 20):
        # 1) At crossing p_c(n, 3)
        pc = m3_crossing_p(n)
        c_pc = m3_c_from_p(n, pc)
        insts.append(verify_m3_rational_instantiation(n, c_pc, cert))
        # 2) At c = 1/6 (interior rational parabola point)
        insts.append(verify_m3_rational_instantiation(n, Fraction(1, 6), cert))
        # 3) Near c_* at c = 9/50 = 0.18
        insts.append(verify_m3_rational_instantiation(n, Fraction(9, 50), cert))
    # Plus exact tangent points for (7, 3) and (8, 3) strategies
    for n, alpha in ((7, Fraction(5, 4)), (7, Fraction(14, 11)), (7, Fraction(23, 18)), (8, Fraction(10, 7)), (8, Fraction(16, 11))):
        insts.append(verify_m3_rational_instantiation(n, alpha / n, cert))
    print(f"[m3-univ] verified {len(insts)} concrete Fraction LDL^T instantiations ({time.time() - t0:.2f}s)", flush=True)
    return cert, chk, insts


# ----------------------------------------------------------------------------------------------
# 3. General unitary character-basis SDP builder + strict & tight-face exact integer rounding
# ----------------------------------------------------------------------------------------------


def _cycle_type(g):
    seen, sizes = set(), []
    for i in range(len(g)):
        if i not in seen:
            k, j = 0, i
            while j not in seen:
                seen.add(j)
                j = g[j]
                k += 1
            sizes.append(k)
    return tuple(sorted(sizes))


def _compose(p, q):
    return tuple(p[i] for i in q)


@cache
def _char_coeffs(lam: tuple[int, ...]):
    row, col = young_groups(lam)
    cnt = Counter()
    for r, c in itertools.product(row, col):
        cnt[_cycle_type(_compose(r, c))] += perm_sign(c)
    return cnt


class UnitaryCharacterSDP:
    """Symmetry-reduced unitary character-basis SDP for Z_3, F_2^2, or Z_5."""

    def __init__(self, algebra: str, n: int, level: str):
        self.algebra = algebra
        self.n = n
        self.m = {"z3": 3, "f22": 4, "z5": 5}[algebra]
        self.level = level
        t0 = time.time()
        self.w0, self.w1 = self._build_words()
        self.layout, self.polys, self.keys = self._build_blocks()
        self.key_list = [k for k, _ in sorted(self.keys.items(), key=lambda kv: kv[1])]
        print(
            f"[{algebra}] ({n},{self.m}) level={level}: {len(self.layout)} blocks, "
            f"max_k={max(len(b['words']) for b in self.layout)}, vars={len(self.keys)} ({time.time() - t0:.2f}s)",
            flush=True,
        )

    def _build_words(self):
        n = self.n
        if self.algebra == "z3":
            letters = [(x, e) for x in range(n) for e in (1, 2)]
            l1 = [(ell,) for ell in letters]
            l2 = [(u, v) for u in letters for v in letters if u[0] != v[0]]
            all_w = [ID_WORD] + [(w, ()) for w in l1] + [((), w) for w in l1] + [(u, v) for u in l1 for v in l1]
            all_w += [(w, ()) for w in l2] + [((), w) for w in l2]
            if self.level in ("2+AAB", "3"):
                all_w += [(u, v) for u in l2 for v in l1] + [(u, v) for u in l1 for v in l2]
            if self.level == "3":
                l3 = [(u, v, w) for u, v in l2 for w in letters if v[0] != w[0]]
                all_w += [(w, ()) for w in l3] + [((), w) for w in l3]
            elif self.level == "2+paired":
                for u in l2:
                    xs = {u[0][0], u[1][0]}
                    for v in l1:
                        if v[0][0] in xs:
                            all_w.append((u, v))
                            all_w.append((v, u))
            return [w for w in all_w if _z3_charge(w) == 0], [w for w in all_w if _z3_charge(w) == 1]

        if self.algebra == "f22":
            letters = [4 * x + r for x in range(n) for r in (1, 2, 3)]
            l1 = [(ell,) for ell in letters]
            l2 = [(a, b) for a in letters for b in letters if a // 4 != b // 4]
            all_w = [ID_WORD] + [(w, ()) for w in l1] + [((), w) for w in l1] + [(u, v) for u in l1 for v in l1]
            all_w += [(w, ()) for w in l2] + [((), w) for w in l2]
            if self.level == "full":
                all_w += [(u, v) for u in l2 for v in l1] + [(u, v) for u in l1 for v in l2]
            elif self.level == "paired":
                for u in l2:
                    xs = {u[0] // 4, u[1] // 4}
                    for v in l1:
                        if v[0] // 4 in xs:
                            all_w.append((u, v))
                            all_w.append((v, u))
            return [w for w in all_w if _f22_sector(w) == 0], [w for w in all_w if _f22_sector(w) == 1]

        if self.algebra == "z5":
            letters = [(x, e) for x in range(n) for e in (1, 2, 3, 4)]
            l1 = [(ell,) for ell in letters]
            l2 = [(u, v) for u in letters for v in letters if u[0] != v[0]]
            all_w = [ID_WORD] + [(w, ()) for w in l1] + [((), w) for w in l1] + [(u, v) for u in l1 for v in l1]
            all_w += [(w, ()) for w in l2] + [((), w) for w in l2]
            return [w for w in all_w if _z5_charge(w) == 0], [w for w in all_w if _z5_charge(w) == 1]

        raise ValueError(self.algebra)

    def _project(self, label, w):
        if self.algebra == "z3":
            return _z3_project(label, w)
        if self.algebra == "f22":
            return _f22_project(self.n, label, w)
        return _z5_project(label, w)

    def _entry(self, u, v):
        if self.algebra == "z3":
            return _z3_entry(u, v)
        if self.algebra == "f22":
            return _f22_entry(u, v)
        return _z5_entry(u, v)

    def game(self, p: Fraction):
        if self.algebra == "z3":
            return _z3_game(p)
        if self.algebra == "f22":
            return _f22_game(p)
        return _z5_game(p)

    def _multiplicities(self):
        n = self.n
        fact_n = math.factorial(n)
        max_deg = 2 if self.level == "2" else 3
        lams = [lam for lam in partitions(n) if n - lam[0] <= max_deg]
        conj_reps = {}
        for p in itertools.permutations(range(n)):
            ct = _cycle_type(p)
            if ct not in conj_reps:
                conj_reps[ct] = p

        mults = {}
        if self.algebra == "z3":
            traces = {}
            for sec, wlist in ((0, self.w0), (1, self.w1)):
                for ct, p in conj_reps.items():
                    for refl in ((0, 1) if sec == 0 else (0,)):
                        d_cnt = s_cnt = 0
                        for w in wlist:
                            pw = (tuple((p[x], e) for x, e in w[0]), tuple((p[y], e) for y, e in w[1]))
                            if refl:
                                pw = (_z3_flip_side(pw[0]), _z3_flip_side(pw[1]))
                            if pw == w:
                                d_cnt += 1
                            if (pw[1], pw[0]) == w:
                                s_cnt += 1
                        traces[(sec, ct, refl)] = (d_cnt, s_cnt)
            for sec in (0, 1):
                for lam in lams:
                    dim = hook_dimension(lam)
                    cc = _char_coeffs(lam)
                    for refl_s in ((1, -1) if sec == 0 else (0,)):
                        for swap_s in (1, -1):
                            tot = 0
                            for ct, coeff in cc.items():
                                d0, s0 = traces[(sec, ct, 0)]
                                val = d0 + swap_s * s0
                                if sec == 0:
                                    d1, s1 = traces[(sec, ct, 1)]
                                    val += refl_s * (d1 + swap_s * s1)
                                tot += coeff * val
                            rk = Fraction(tot * dim, (4 if sec == 0 else 2) * fact_n)
                            assert rk.denominator == 1 and rk >= 0
                            if rk > 0:
                                mults[(sec, lam, refl_s, swap_s)] = int(rk)
            assert sum((1 if s == 0 else 2) * hook_dimension(lam) * r for (s, lam, _, _), r in mults.items()) == len(
                self.w0
            ) + 2 * len(self.w1)
            return mults

        if self.algebra == "f22":
            traces = {}
            for sec, wlist in ((0, self.w0), (1, self.w1)):
                c_reps = {}
                for t in itertools.permutations(range(3 - sec)):
                    c_reps.setdefault(_cycle_type(t), t)
                for ct_p, p in conj_reps.items():
                    for ct_t, t in c_reps.items():
                        q = (0, *(i + 1 for i in t)) if sec == 0 else (0, 1, *(i + 2 for i in t))
                        mp = tuple(4 * p[x] + q[r] for x in range(n) for r in range(4))
                        d_cnt = s_cnt = 0
                        for w in wlist:
                            a = tuple(mp[i] for i in w[0])
                            b = tuple(mp[i] for i in w[1])
                            if (a, b) == w:
                                d_cnt += 1
                            if (b, a) == w:
                                s_cnt += 1
                        traces[(sec, ct_p, ct_t)] = (d_cnt, s_cnt)
            for sec in (0, 1):
                fact_c = math.factorial(3 - sec)
                for lam in lams:
                    cc_l = _char_coeffs(lam)
                    for mu in partitions(3 - sec):
                        cc_m = _char_coeffs(mu)
                        dim = hook_dimension(lam) * hook_dimension(mu)
                        for sign in (1, -1):
                            tot = 0
                            for ct_p, cp in cc_l.items():
                                for ct_t, ct in cc_m.items():
                                    d0, s0 = traces[(sec, ct_p, ct_t)]
                                    tot += cp * ct * (d0 + sign * s0)
                            rk = Fraction(tot * dim, 2 * fact_n * fact_c)
                            assert rk.denominator == 1 and rk >= 0
                            if rk > 0:
                                mults[(sec, lam, mu, sign)] = int(rk)
            assert sum(
                (1 if s == 0 else 3) * hook_dimension(lam) * hook_dimension(mu) * r
                for (s, lam, mu, _), r in mults.items()
            ) == len(self.w0) + 3 * len(self.w1)
            return mults

        if self.algebra == "z5":
            traces = {}
            for sec, wlist in ((0, self.w0), (1, self.w1)):
                for ct, p in conj_reps.items():
                    for u in ((1, 2, 3, 4) if sec == 0 else (1,)):
                        d_cnt = s_cnt = 0
                        for w in wlist:
                            pw0 = _z5_scale_side(tuple((p[x], e) for x, e in w[0]), u)
                            pw1 = _z5_scale_side(tuple((p[y], e) for y, e in w[1]), u)
                            if (pw0, pw1) == w:
                                d_cnt += 1
                            if (pw1, pw0) == w:
                                s_cnt += 1
                        traces[(sec, ct, u)] = (d_cnt, s_cnt)
            c_specs_0 = [
                (0, 1, ((1, 1), (2, 1), (3, 1), (4, 1))),
                (1, 1, ((1, 1), (2, -1), (3, -1), (4, 1))),
                (2, 2, ((1, 1), (4, -1))),
            ]
            for sec in (0, 1):
                for lam in lams:
                    dim = hook_dimension(lam)
                    cc = _char_coeffs(lam)
                    specs = c_specs_0 if sec == 0 else [(0, 1, ((1, 1),))]
                    for c_irrep, c_dim, c_terms in specs:
                        for swap_s in (1, -1):
                            tot = 0
                            for ct, cp in cc.items():
                                for u, cu in c_terms:
                                    d0, s0 = traces[(sec, ct, u)]
                                    tot += cp * cu * (d0 + swap_s * s0)
                            denom = (8 if sec == 0 else 2) * fact_n
                            rk = Fraction(tot * dim * c_dim, denom)
                            # Note: for c_irrep == 2 (2D real irrep), projector is (1 - g^2)/2 so multiplicity is tot*dim/(4*n!)
                            if sec == 0 and c_irrep == 2:
                                rk = Fraction(tot * dim, 4 * fact_n)
                            assert rk.denominator == 1 and rk >= 0, (sec, lam, c_irrep, swap_s, rk)
                            if rk > 0:
                                mults[(sec, lam, c_irrep, swap_s)] = int(rk)
            # Check total coverage: sec 0 (c_irrep 0,1,2 partition w0), sec 1 (4 equivalent sectors)
            cov = sum(
                (1 if s == 0 else 4) * hook_dimension(lam) * r
                for (s, lam, _ci, _), r in mults.items()
            )
            assert cov == len(self.w0) + 4 * len(self.w1), (cov, len(self.w0) + 4 * len(self.w1))
            return mults

        raise ValueError(self.algebra)

    def _build_blocks(self):
        mults = self._multiplicities()
        layout = []
        all_polys = []
        keys = {ID_WORD: 0}
        rng = np.random.default_rng(42)
        for label, m_rho in mults.items():
            sec = label[0]
            wlist = self.w0 if sec == 0 else self.w1
            widx = {w: i for i, w in enumerate(wlist)}
            order = np.arange(len(wlist))
            rng.shuffle(order)
            basis_words, proj_vecs, Q_orth = [], [], []
            for idx in order:
                if len(basis_words) == m_rho:
                    break
                w = wlist[int(idx)]
                col = self._project(label, w)
                if not col:
                    continue
                v = np.zeros(len(wlist))
                for k, c in col.items():
                    v[widx[k]] = float(c)
                vn = v.copy()
                for qv in Q_orth:
                    vn -= np.dot(qv, vn) * qv
                nrm = np.linalg.norm(vn)
                if nrm > 1e-7 * np.linalg.norm(v):
                    Q_orth.append(vn / nrm)
                    basis_words.append(w)
                    proj_vecs.append(col)
            if len(basis_words) != m_rho:
                raise ArithmeticError(f"found {len(basis_words)}/{m_rho} basis words for {label}")
            polys = []
            for j in range(m_rho):
                col_j = proj_vecs[j]
                for i in range(j + 1):
                    ui = basis_words[i]
                    pol = Counter()
                    for t, c in col_j.items():
                        ek = self._entry(ui, t)
                        if ek not in keys:
                            keys[ek] = len(keys)
                        pol[ek] += c
                    polys.append({wk: cv for wk, cv in pol.items() if cv})
            # Convert label tuples to JSON-friendly lists
            if self.algebra == "f22":
                json_lbl = [label[0], list(label[1]), list(label[2]), label[3]]
                json_words = [[list(w[0]), list(w[1])] for w in basis_words]
            else:
                json_lbl = [label[0], list(label[1]), label[2], label[3]]
                json_words = [[[list(p) for p in w[0]], [list(p) for p in w[1]]] for w in basis_words]
            layout.append({"label": json_lbl, "words": json_words, "_raw_label": label, "_raw_words": basis_words})
            all_polys.append(polys)
        return layout, all_polys, keys

    def public_layout(self):
        return [{"label": b["label"], "words": b["words"]} for b in self.layout]

    def _build_primal_matrices(self):
        nv = len(self.keys)
        SQ2 = math.sqrt(2.0)
        A_blocks = [ssp.csc_matrix(([1.0], ([0], [0])), shape=(1, nv))]
        b_blocks = [np.array([1.0])]
        cones = [clarabel.ZeroConeT(1)]
        scales = []
        for b, polys in zip(self.layout, self.polys, strict=True):
            k = len(b["words"])
            scale = float(max(max(abs(v) for v in pol.values()) for pol in polys if pol))
            scales.append(scale)
            rows, cols_, vals = [], [], []
            r = 0
            for j in range(k):
                for i in range(j + 1):
                    fac = (-1.0 if i == j else -SQ2) / scale
                    for wk, c in polys[r].items():
                        rows.append(r)
                        cols_.append(self.keys[wk])
                        vals.append(fac * float(c))
                    r += 1
            A_blocks.append(ssp.csc_matrix((vals, (rows, cols_)), shape=(r, nv)))
            b_blocks.append(np.zeros(r))
            cones.append(clarabel.PSDTriangleConeT(k))
        return ssp.vstack(A_blocks).tocsc(), np.concatenate(b_blocks), cones, scales

    def solve_strict_point(self, p: Fraction, A, bb, cones, scales, den_pow: int = 38) -> dict:
        nv = len(self.keys)
        gp = self.game(p)
        q = np.zeros(nv)
        for wk, val in gp.items():
            if wk != ID_WORD:
                q[self.keys[wk]] = -float(val)
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-11
        st.max_threads = 1
        sol = clarabel.DefaultSolver(ssp.csc_matrix((nv, nv)), q, A, bb, cones, st).solve()
        if str(sol.status) not in ("Solved", "AlmostSolved"):
            raise ArithmeticError(f"Clarabel failed at p={p}: {sol.status}")

        SQ2 = math.sqrt(2.0)
        den = 1 << den_pow
        grams = []
        pos = 1
        res_acc: Counter = Counter(gp)
        for b, polys, scale in zip(self.layout, self.polys, scales, strict=True):
            k = len(b["words"])
            nn = k * (k + 1) // 2
            Z = np.zeros((k, k))
            r = 0
            for j in range(k):
                for i in range(j + 1):
                    v = float(sol.z[pos + r]) / (1.0 if i == j else SQ2)
                    Z[i, j] = Z[j, i] = v / scale
                    r += 1
            pos += nn
            eigvals, eigvecs = la.eigh(Z)
            min_e = max(float(eigvals.max()) * 1e-13, 1e-13)
            eigvals = np.maximum(eigvals, min_e)
            G_psd = (eigvecs * eigvals) @ eigvecs.T
            G_int = np.rint(G_psd * den).astype(object)
            # Ensure exact symmetry and exact integer LDL^T PSD
            mat = [[int(G_int[i, j]) if i <= j else int(G_int[j, i]) for j in range(k)] for i in range(k)]
            ok, _msg, _rk = ldl_psd_integer(mat)
            bump = 1
            while not ok:
                for i in range(k):
                    mat[i][i] += bump
                ok, _msg, _rk = ldl_psd_integer(mat)
                bump *= 4
            upper = [mat[i][j] for j in range(k) for i in range(j + 1)]
            grams.append({"upper_triangle": upper, "denominator": den})
            for j in range(k):
                for i in range(j + 1):
                    idx_u = j * (j + 1) // 2 + i
                    mult = (1 if i == j else 2) * upper[idx_u]
                    if mult:
                        for wk, coef in polys[idx_u].items():
                            res_acc[wk] += Fraction(mult * coef, den)

        const = res_acc.pop(ID_WORD, Fraction(0))
        corr = sum((abs(v) for v in res_acc.values()), Fraction(0))
        lam = const + corr
        print(
            f"  strict ({self.n},{self.m}) {self.algebra} p={p}: lam={float(lam):.10f} "
            f"(corr={float(corr):.2e}, status={sol.status})",
            flush=True,
        )
        return {"p": str(p), "lam": str(lam), "grams": grams}

    # --- Synchronous-face exact zero-remainder rounding via flint ---

    def _sync_kernels(self):
        n = self.n
        basis = self.w0 + self.w1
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

        if self.algebra == "f22":
            def append_f22(word, side, letter):
                ext = _f22_mul_side(word[side][::-1], (letter,))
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
                for side, r in itertools.product((0, 1), (1, 2, 3)):
                    add_rel([(append_f22(w, side, 4 * x + r), 1) for x in range(n)])
        elif self.algebra == "z3":
            def append_z3(word, side, letter):
                ext = _z3_mul_side(word[side], (letter,))
                return (word[0], ext) if side else (ext, word[1])

            letters = [(x, e) for x in range(n) for e in (1, 2)]
            l1 = [(ell,) for ell in letters]
            l2 = [(u, v) for u in letters for v in letters if u[0] != v[0]]
            all_seeds = [ID_WORD] + [(w, ()) for w in l1] + [((), w) for w in l1] + [(u, v) for u in l1 for v in l1]
            if self.level != "2":
                all_seeds += [(w, ()) for w in l2] + [((), w) for w in l2]
            for i, w in enumerate(basis):
                for x in range(n):
                    for e in (1, 2):
                        other = append_z3(append_z3(w, 0, (x, e)), 1, (x, 3 - e))
                        if idx.get(other, -1) > i:
                            add_rel([(w, 1), (other, -1)])
            for w in all_seeds:
                for side, e in itertools.product((0, 1), (1, 2)):
                    add_rel([(append_z3(w, side, (x, e)), 1) for x in range(n)])
        elif self.algebra == "z5":
            def append_z5(word, side, letter):
                ext = _z5_mul_side(word[side], (letter,))
                return (word[0], ext) if side else (ext, word[1])

            letters = [(x, e) for x in range(n) for e in (1, 2, 3, 4)]
            l1 = [(ell,) for ell in letters]
            all_seeds = [ID_WORD] + [(w, ()) for w in l1] + [((), w) for w in l1]
            for i, w in enumerate(basis):
                for x in range(n):
                    for e in (1, 2, 3, 4):
                        other = append_z5(append_z5(w, 0, (x, e)), 1, (x, 5 - e))
                        if idx.get(other, -1) > i:
                            add_rel([(w, 1), (other, -1)])
            for w in all_seeds:
                for side, e in itertools.product((0, 1), (1, 2, 3, 4)):
                    add_rel([(append_z5(w, side, (x, e)), 1) for x in range(n)])

        V = ssp.csc_matrix((entries, (row_indices, col_indices)), shape=(len(basis), rel_cnt))
        faces = []
        for b in self.layout:
            label = b["_raw_label"]
            w_list = b["_raw_words"]
            k = len(w_list)
            ids = [idx[t] for t in w_list]
            pc = np.zeros((len(basis), k), dtype=np.int64)
            for j, t in enumerate(w_list):
                for u, c in self._project(label, t).items():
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

    def solve_tight_sync_point(self, p: Fraction) -> dict:
        t0 = time.time()
        faces = self._sync_kernels()
        matrices, sizes = [], []
        keys = self.key_list
        key_idx = self.keys
        for b, polys, K in zip(self.layout, self.polys, faces, strict=True):
            k = len(b["words"])
            r = K.shape[1]
            if r == 0:
                continue
            local = sorted({w for pol in polys for w in pol})
            lids = {w: i for i, w in enumerate(local)}
            M = np.zeros((len(local), k, k), dtype=np.int64)
            for j in range(k):
                for i in range(j + 1):
                    for w, a in polys[j * (j + 1) // 2 + i].items():
                        M[lids[w], i, j] = M[lids[w], j, i] = a
            bound = int(np.abs(M).max()) * int(np.abs(K).max()) ** 2 * k * k * 2
            if bound >= 2**62:
                raise ArithmeticError("int64 overflow risk in face reduction")
            reduced = K.T @ M @ K
            T = np.zeros((len(keys), r * (r + 1) // 2), dtype=np.int64)
            kidx = np.array([key_idx[w] for w in local])
            for j in range(r):
                for i in range(j + 1):
                    T[kidx, j * (j + 1) // 2 + i] = (1 if i == j else 2) * reduced[:, i, j]
            matrices.append(T)
            sizes.append(r)

        A_eq = np.hstack(matrices)
        # Pivot system
        scale = np.maximum(np.abs(A_eq).max(axis=0), 1)
        As = A_eq / scale
        row_scale = np.maximum(np.abs(As).max(axis=1), 1e-20)
        As /= row_scale[:, None]
        _, R, pr = la.qr(As.T, mode="economic", pivoting=True)
        rank = int(np.count_nonzero(np.abs(R.diagonal()) > np.abs(R[0, 0]) * 1e-10))
        rows = pr[:rank]
        cols = la.qr(As[rows], mode="economic", pivoting=True)[2][:rank]
        print(f"  tight face ({self.n},{self.m}) {self.algebra} p={p}: A={A_eq.shape}, rank={rank}, blocks={len(sizes)}", flush=True)

        target = {w: -v for w, v in self.game(p).items()}
        lam = synchronous_quantum_value(self.n, self.m, p)
        target[ID_WORD] += lam
        b_rat = [target.get(w, Fraction(0)) for w in keys]
        b_flt = np.array([float(v) for v in b_rat])

        # Dual margin maximization (whitened by identity Gram)
        mats, traces, trans = [], 0, []
        pos = 0
        for k in sizes:
            nn = k * (k + 1) // 2
            ui, uj = np.tril_indices(k)
            sc = np.where(ui == uj, 1.0, math.sqrt(2.0))
            X = np.zeros((len(rows), k, k))
            coeffs = A_eq[rows, pos : pos + nn] / np.where(ui == uj, 1, 2)
            X[:, ui, uj] = X[:, uj, ui] = coeffs
            eye = np.zeros((k, k))
            eye[ui, uj] = eye[uj, ui] = A_eq[0, pos : pos + nn] / np.where(ui == uj, 1, 2)
            D = np.linalg.inv(np.linalg.cholesky(eye))
            X = D @ X @ D.T
            traces = traces + np.trace(X, axis1=1, axis2=2)
            V = (X[:, ui, uj] * sc).T
            V[np.abs(V) < 1e-12] = 0
            mats.append(ssp.csc_matrix(-V))
            trans.append(D)
            pos += nn

        M_mat = ssp.vstack([ssp.csc_matrix(traces[None]), *mats], format="csc")
        nr = len(rows)
        rs = 1.0 / np.maximum(np.asarray(np.abs(M_mat).max(axis=0).toarray()).ravel(), 1e-12)
        M_mat = (M_mat @ ssp.diags(rs)).tocsc()
        st = clarabel.DefaultSettings()
        st.verbose = False
        st.max_threads = 1
        st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-10
        so = clarabel.DefaultSolver(
            ssp.csc_matrix((nr, nr)),
            b_flt[rows] * rs,
            M_mat,
            np.r_[1.0, np.zeros(pos)],
            [clarabel.ZeroConeT(1), *(clarabel.PSDTriangleConeT(k) for k in sizes)],
            st,
        ).solve()
        print(
            f"  dual margin: {so.status}, margin={-so.z[0]:.3e}, it={so.iterations}, rp={so.r_prim:.1e}, rd={so.r_dual:.1e}",
            flush=True,
        )
        if str(so.status) not in ("Solved", "AlmostSolved") or -so.z[0] <= 0:
            raise ArithmeticError(f"positive margin not found at p={p} ({so.status}, margin={-so.z[0]})")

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

        # Exact rational rounding via flint fmpz_mat.solve
        S = flint.fmpz_mat(rank, rank, A_eq[np.ix_(rows, cols)].ravel().tolist())
        den = math.lcm(1 << 44, *(v.denominator for v in b_rat))
        X_int = [round(v * den) for v in g_arr]
        rhs_int = [int(b_rat[i] * den) - sum(int(a) * v for a, v in zip(A_eq[i], X_int)) for i in rows]
        D_sol = S.solve(flint.fmpz_mat(rank, 1, rhs_int))
        exact = [Fraction(v, den) for v in X_int]
        for i, j in enumerate(cols):
            v = D_sol[i, 0]
            exact[j] += Fraction(int(v.p), int(v.q) * den)

        grams = []
        pos = 0
        for K in faces:
            k, r = K.shape
            H = np.zeros((r, r), dtype=object)
            for j in range(r):
                for i in range(j + 1):
                    H[i, j] = H[j, i] = exact[pos]
                    pos += 1
            G = K.astype(object) @ H @ K.T.astype(object) if r > 0 else np.zeros((k, k), dtype=object)
            coeffs = [Fraction(G[i, j]) for j in range(k) for i in range(j + 1)]
            gden = math.lcm(*(v.denominator for v in coeffs)) if coeffs else 1
            grams.append({"upper_triangle": [int(v * gden) for v in coeffs], "denominator": gden})
        point = {"p": str(p), "lam": str(lam), "grams": grams}
        print(f"  tight point built in {time.time() - t0:.2f}s", flush=True)
        return point


def build_bundle_z5_6_5():
    sdp = UnitaryCharacterSDP("z5", 6, "2")
    A, bb, cones, scales = sdp._build_primal_matrices()
    strict_ps = [
        Fraction(1, 25),
        Fraction(1, 17),
        Fraction(2, 27),
        Fraction(2, 25),
        Fraction(9, 100),
        Fraction(19, 200),
    ]
    pts = [sdp.solve_strict_point(p, A, bb, cones, scales, den_pow=38) for p in strict_ps]
    pts.append(sdp.solve_tight_sync_point(Fraction(1, 10)))
    bundle = {"algebra": "z5", "n": 6, "m": 5, "level": "2", "blocks": sdp.public_layout(), "points": pts}
    _write_json(OUT_DIR / "cert_n6_m5_z5.json", bundle)
    chk = verify_unitary_bundle(bundle)
    assert chk[-1]["tight_zero_remainder"], chk[-1]
    print(f"[z5] verified (6,5) bundle ({len(chk)} pts, tight at p=1/10)", flush=True)
    return chk


def build_bundle_f22_6_4(level: str = "paired", tight_p: Fraction = Fraction(133, 1000)):
    sdp = UnitaryCharacterSDP("f22", 6, level)
    A, bb, cones, scales = sdp._build_primal_matrices()
    strict_ps = [
        Fraction(1, 20),
        Fraction(1, 10),
        Fraction(3, 23),
        Fraction(131, 1000),
        Fraction(33, 250),
    ]
    if tight_p == Fraction(33, 250):
        strict_ps = strict_ps[:-1]
    pts = [sdp.solve_strict_point(p, A, bb, cones, scales, den_pow=38) for p in strict_ps]
    pts.append(sdp.solve_tight_sync_point(tight_p))
    bundle = {"algebra": "f22", "n": 6, "m": 4, "level": level, "blocks": sdp.public_layout(), "points": pts}
    _write_json(OUT_DIR / "cert_n6_m4_f22.json", bundle)
    chk = verify_unitary_bundle(bundle)
    assert chk[-1]["tight_zero_remainder"], chk[-1]
    print(f"[f22] verified (6,4) {level} bundle ({len(chk)} pts, tight at p={tight_p})", flush=True)
    return chk


def build_bundle_z3_6_3(level: str = "3", try_tight_p: Fraction = Fraction(121, 625)):
    sdp = UnitaryCharacterSDP("z3", 6, level)
    A, bb, cones, scales = sdp._build_primal_matrices()
    strict_ps = [
        Fraction(1, 10),
        Fraction(3, 20),
        Fraction(19, 100),
        Fraction(193, 1000),
        Fraction(6, 31),
    ]
    pts = [sdp.solve_strict_point(p, A, bb, cones, scales, den_pow=40) for p in strict_ps]
    try:
        pts.append(sdp.solve_tight_sync_point(try_tight_p))
    except Exception as exc:
        print(f"  [z3] tight sync attempt at {try_tight_p} fell back to strict ({exc})", flush=True)
        pts.append(sdp.solve_strict_point(try_tight_p, A, bb, cones, scales, den_pow=40))
    bundle = {"algebra": "z3", "n": 6, "m": 3, "level": level, "blocks": sdp.public_layout(), "points": pts}
    _write_json(OUT_DIR / "cert_n6_m3_z3_l3.json", bundle)
    chk = verify_unitary_bundle(bundle)
    print(f"[z3] verified (6,3) {level} bundle ({len(chk)} pts, last tight={chk[-1]['tight_zero_remainder']})", flush=True)
    return chk


# ----------------------------------------------------------------------------------------------
# 4. Master verification summary
# ----------------------------------------------------------------------------------------------


def write_master_summary():
    t0 = time.time()
    # Baseline reproductions (Phase 2 exact certificates for (4,3) and (5,3))
    b43 = verify_block_certificate(
        json.loads((ROOT / "data" / "coloring_game" / "certificates" / "blockcert_n4_m3_p4_31_level2AAB_tight.json").read_text())
    )
    b53 = verify_block_certificate(
        json.loads((ROOT / "data" / "coloring_game" / "certificates" / "blockcert_n5_m3_p5_29_level2_tight.json").read_text())
    )

    univ_cert = json.loads((OUT_DIR / "m3_universal_sos.json").read_text())
    univ_chk = verify_m3_universal_sos(univ_cert)
    insts = []
    for n in (6, 7, 8, 9, 10, 12, 20):
        pc = m3_crossing_p(n)
        insts.append(verify_m3_rational_instantiation(n, m3_c_from_p(n, pc), univ_cert))
        insts.append(verify_m3_rational_instantiation(n, Fraction(1, 6), univ_cert))
        insts.append(verify_m3_rational_instantiation(n, Fraction(9, 50), univ_cert))
    for n, alpha in (
        (7, Fraction(5, 4)),
        (7, Fraction(14, 11)),
        (7, Fraction(23, 18)),
        (8, Fraction(10, 7)),
        (8, Fraction(16, 11)),
    ):
        insts.append(verify_m3_rational_instantiation(n, alpha / n, univ_cert))

    m3_strats = verify_all_m3_strategies()
    trine_6_5 = verify_embedded_trine_6_5()

    chk_6_3 = verify_unitary_bundle(json.loads((OUT_DIR / "cert_n6_m3_z3_l3.json").read_text()))
    chk_6_4 = verify_unitary_bundle(json.loads((OUT_DIR / "cert_n6_m4_f22.json").read_text()))
    chk_6_5 = verify_unitary_bundle(json.loads((OUT_DIR / "cert_n6_m5_z5.json").read_text()))

    # Certified two-sided chord envelopes
    env_6_3 = verify_chord_envelope(6, 3, [(Fraction(r["p"]), Fraction(r["lam"])) for r in chk_6_3])
    env_6_4 = verify_chord_envelope(6, 4, [(Fraction(r["p"]), Fraction(r["lam"])) for r in chk_6_4])
    # For (6, 5), include several exact rational samples of the embedded trine-dumping family as lower lines!
    # For rational t = b/a, norm = 2 + t^2, xi = (7/2 + 3 t + (9/2) t^2)/(2 + t^2), mu' = (3/4 - 3 t + 3 t^2)/(2 + t^2)
    extra_6_5 = []
    for t_num in range(4, 15):
        t = Fraction(t_num, 10)
        nrm = 2 + t * t
        xi_t = (Fraction(7, 2) + 3 * t + Fraction(9, 2) * t * t) / nrm
        mu_t = (Fraction(3, 4) - 3 * t + 3 * t * t) / nrm
        extra_6_5.append((xi_t, mu_t))
    env_6_5 = verify_chord_envelope(
        6, 5, [(Fraction(r["p"]), Fraction(r["lam"])) for r in chk_6_5], extra_lower_lines=extra_6_5
    )

    # Record exact p_*(n, 3) thresholds in Q(sqrt(6)) for n = 6, 7, 8, 9, 10, 12, 20
    m3_thresholds = []
    for n in (6, 7, 8, 9, 10, 12, 20):
        ps = m3_sync_threshold_quadfield(n)
        pc = m3_crossing_p(n)
        bj_thresh = Fraction(2 * n - 3, 5 * n - 6)
        m3_thresholds.append(
            {
                "n": n,
                "p_c": str(pc),
                "sync_at_pc": str(synchronous_quantum_value(n, 3, pc)),
                "parabola_at_pc": str(m3_parabola_value(n, pc)),
                "p_star_quad6": [str(ps.a), str(ps.b)],
                "p_7_50": str(m3_p_from_c(n, Fraction(7, 50))),
                "bj_thm_4_4_6": str(bj_thresh),
            }
        )

    summary = {
        "baselines_reproduced": {
            "n4_m3_crossing": b43,
            "n5_m3_crossing": b53,
        },
        "m3_universal_sos": univ_chk,
        "m3_thresholds": m3_thresholds,
        "m3_concrete_instantiations": insts,
        "m3_strategies": m3_strats,
        "embedded_trine_6_5": trine_6_5,
        "bundles": {
            "n6_m3_z3_l3": chk_6_3,
            "n6_m4_f22": chk_6_4,
            "n6_m5_z5": chk_6_5,
        },
        "chord_envelopes": {
            "n6_m3": env_6_3,
            "n6_m4": env_6_4,
            "n6_m5": env_6_5,
        },
        "verified_seconds": round(time.time() - t0, 2),
    }
    _write_json(OUT_DIR / "phase4_verification.json", summary)
    print(f"[summary] wrote phase4_verification.json in {time.time() - t0:.2f}s", flush=True)
    return summary


def verify_committed_only() -> None:
    """Read-only pure-stdlib zero-float verification of all committed Phase 4 certificates."""
    univ_cert = json.loads((OUT_DIR / "m3_universal_sos.json").read_text())
    univ_chk = verify_m3_universal_sos(univ_cert)
    if not univ_chk.get("ok"):
        raise RuntimeError("m3_universal_sos.json verification failed")
    ver = json.loads((OUT_DIR / "phase4_verification.json").read_text())
    for rec in ver["m3_concrete_instantiations"]:
        n = int(rec["n"])
        c = Fraction(rec["c"])
        if not verify_m3_rational_instantiation(n, c, univ_cert).get("ok"):
            raise RuntimeError(f"m3 rational instantiation failed at n={n}, c={c}")
    verify_all_m3_strategies()
    trine = verify_embedded_trine_6_5()
    if not trine.get("ok"):
        raise RuntimeError("embedded trine verification failed")
    for bkey, fname in (("n6_m3_z3_l3", "cert_n6_m3_z3_l3.json"), ("n6_m4_f22", "cert_n6_m4_f22.json"), ("n6_m5_z5", "cert_n6_m5_z5.json")):
        chk = verify_unitary_bundle(json.loads((OUT_DIR / fname).read_text()))
        if chk != ver["bundles"][bkey]:
            raise RuntimeError(f"bundle {fname} did not match phase4_verification.json")
    print("OK: all committed Phase 4 certificates verified read-only (0 files written).")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--verify-only",
        "--check",
        action="store_true",
        dest="verify_only",
        help="Verify committed Phase 4 certificates read-only without importing solver packages or writing files.",
    )
    ap.add_argument(
        "--only",
        choices=("all", "prior", "universal", "z5", "f22", "z3", "summary"),
        default="all",
    )
    ap.add_argument("--f22-level", choices=("paired", "full"), default="full")
    ap.add_argument("--f22-tight-p", type=Fraction, default=Fraction(33, 250))
    ap.add_argument("--z3-level", choices=("2+AAB", "3"), default="3")
    ap.add_argument("--z3-tight-p", type=Fraction, default=Fraction(121, 625))
    args = ap.parse_args()

    if args.verify_only:
        verify_committed_only()
        return

    _load_discovery_deps()

    if args.only in ("all", "prior"):
        write_prior_art()
    if args.only in ("all", "universal"):
        build_m3_universal_sos()
    if args.only in ("all", "z5"):
        build_bundle_z5_6_5()
    if args.only in ("all", "f22"):
        build_bundle_f22_6_4(level=args.f22_level, tight_p=args.f22_tight_p)
    if args.only in ("all", "z3"):
        build_bundle_z3_6_3(level=args.z3_level, try_tight_p=args.z3_tight_p)
    if args.only in ("all", "summary"):
        write_master_summary()


if __name__ == "__main__":
    main()
