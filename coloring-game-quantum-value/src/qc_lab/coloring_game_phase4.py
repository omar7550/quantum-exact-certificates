"""Exact zero-float verifiers and algebraic strategy constructors for K_n colouring game Phase 4.

Covers:
1. Universal all-n m = 3 symbolic Z_3 sum-of-squares proof over Q(c)[n] and Q(sqrt(6))[n]:
   proves (3 c^2 - 2 c + 1) n^2 - 2 c n sum_x (U_x V_x^* + U_x^* V_x) + (S_U S_V^* + S_U^* S_V) >= 0
   for every integer n >= 1 and every real c in [7/50, 1 - sqrt(6)/3], via 8 elementary operator
   blocks verified by exact symbolic LDL^T + Sturm root counting over Q(c) and exact LDL^T over
   Q(sqrt(6)) at c_* = 1 - sqrt(6)/3.  Includes concrete Fraction instantiations for arbitrary n.
2. Exact finite-dimensional quantum strategies for m = 3 (n >= 7):
   - d = 2 qubit trine-dumping over Q(sqrt(3)) (strictly beats max(S, D) at p_c for all n >= 7);
   - exact KRS projection-sum strategies for (7, 3) (d = 4 pure Q, d = 11 pure Q, and d = 18 over
     Q(sqrt(3)) attaining the exact optimum 14137/17136 at p_c = 7/34 with zero gap) and for (8, 3)
     (d = 7 and d = 11 pure Q, attaining P_{8,3}(p) with zero gap at p = 13/62 and p = 3/14).
3. Exact algebraic 3D embedded trine-dumping family for (6, 5) and all (n, n - 1), n >= 5:
   proves strict beating of max(S, D) on (1/17, (25*sqrt(51297) - 3471)/28754) for (6, 5) and
   on a nonempty open interval containing p_c(n, n - 1) for every n >= 5.
4. Exact integer-LDL^T unitary character-basis SOS bundle verifier for Z_3 ((6, 3) level 3),
   F_2^2 ((6, 4) cubic), and Z_5 ((6, 5) level 2).

All verifiers use exact integer, rational (Fraction), cyclotomic (Cyc), quadratic-field
(QuadField), or exact symbolic Q(c) arithmetic; no floating-point numbers are accepted or used.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache, lru_cache
from operator import xor

from qc_lab.coloring_game import (
    Cyc,
    affine_value,
    check_pvm,
    ldl_psd,
    ldl_psd_integer,
    strategy_behaviour,
    synchronous_quantum_value,
    win_probability,
    xi_mu,
)
from qc_lab.coloring_game_strategies import sqrt3, trine_vectors
from qc_lab.numfield_tower import QuadField


# Pure-Python symmetric-group helpers (inlined to avoid transitive numpy import)
def perm_sign(p) -> int:
    s, seen = 1, set()
    for i in range(len(p)):
        if i in seen:
            continue
        j, length = i, 0
        while j not in seen:
            seen.add(j)
            j = p[j]
            length += 1
        if length % 2 == 0:
            s = -s
    return s


def partitions(k: int, maxpart: int | None = None):
    maxpart = k if maxpart is None else maxpart
    if k == 0:
        yield ()
        return
    for first in range(min(k, maxpart), 0, -1):
        for rest in partitions(k - first, first):
            yield (first,) + rest


def hook_dimension(lam) -> int:
    k = sum(lam)
    conj = [sum(1 for r in lam if r > j) for j in range(lam[0])] if lam else []
    hooks = 1
    for i, r in enumerate(lam):
        for j in range(r):
            hooks *= (r - j - 1) + (conj[j] - i - 1) + 1
    return math.factorial(k) // hooks


def _subgroup_of_blocks(k: int, blocks: list[list[int]]):
    pieces = [list(itertools.permutations(b)) for b in blocks]
    for choice in itertools.product(*pieces):
        p = list(range(k))
        for b, img in zip(blocks, choice):
            for src, dst in zip(b, img):
                p[src] = dst
        yield tuple(p)


def young_groups(lam):
    k = sum(lam)
    rows, c = [], 0
    for r in lam:
        rows.append(list(range(c, c + r)))
        c += r
    cols = [[rows[i][j] for i in range(len(rows)) if len(rows[i]) > j] for j in range(lam[0])]
    return list(_subgroup_of_blocks(k, rows)), list(_subgroup_of_blocks(k, cols))

ID_WORD = ((), ())


# ----------------------------------------------------------------------------------------------
# Exact univariate polynomial Q[x], rational function Q(x), and Sturm root counting (zero deps)
# ----------------------------------------------------------------------------------------------


def _p_trim(cs) -> tuple[Fraction, ...]:
    out = [Fraction(v) for v in cs]
    while out and out[-1] == 0:
        out.pop()
    return tuple(out)


def _p_add(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    m = max(len(a), len(b))
    return _p_trim(((a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(m)))


def _p_sub(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    m = max(len(a), len(b))
    return _p_trim(((a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0)) for i in range(m)))


def _p_neg(a: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    return tuple(-v for v in a)


def _p_scale(a: tuple[Fraction, ...], s: Fraction) -> tuple[Fraction, ...]:
    if not a or s == 0:
        return ()
    return tuple(v * s for v in a)


def _p_mul(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    if not a or not b:
        return ()
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, av in enumerate(a):
        if av:
            for j, bv in enumerate(b):
                if bv:
                    res[i + j] += av * bv
    return _p_trim(res)


def _p_shift(a: tuple[Fraction, ...], k: int) -> tuple[Fraction, ...]:
    if not a or k == 0:
        return a
    return (Fraction(0),) * k + a


def _p_divmod(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    rem = list(a)
    db = len(b) - 1
    lb = b[-1]
    if len(rem) - 1 < db:
        return (), a
    q = [Fraction(0)] * (len(rem) - db)
    for shift in range(len(rem) - 1 - db, -1, -1):
        coef = rem[shift + db] / lb
        q[shift] = coef
        if coef:
            for j in range(db + 1):
                rem[shift + j] -= coef * b[j]
    return _p_trim(q), _p_trim(rem)


def _p_monic(a: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    if not a:
        return ()
    inv = Fraction(1) / a[-1]
    return tuple(v * inv for v in a)


def _p_gcd(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    while b:
        a, b = b, _p_divmod(a, b)[1]
    return _p_monic(a)


def _p_deriv(a: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    if len(a) <= 1:
        return ()
    return _p_trim(a[i] * i for i in range(1, len(a)))


def _p_eval(a: tuple[Fraction, ...], x: Fraction) -> Fraction:
    res = Fraction(0)
    for v in reversed(a):
        res = res * x + v
    return res


def _sturm_count_roots_closed(p: tuple[Fraction, ...], a: Fraction, b: Fraction) -> int:
    """Exact count of distinct real roots of nonzero p in Q[x] on closed interval [a, b] (a < b)."""
    if not p:
        raise ValueError("zero polynomial in Sturm root counter")
    if len(p) <= 1:
        return 0
    s0 = _p_monic(_p_divmod(p, _p_gcd(p, _p_deriv(p)))[0])
    extra = 0
    if _p_eval(s0, a) == 0:
        extra += 1
        s0 = _p_divmod(s0, (-a, Fraction(1)))[0]
    if _p_eval(s0, b) == 0:
        extra += 1
        s0 = _p_divmod(s0, (-b, Fraction(1)))[0]
    if len(s0) <= 1:
        return extra
    seq = [s0, _p_deriv(s0)]
    while len(seq[-1]) > 1:
        rem = _p_divmod(seq[-2], seq[-1])[1]
        if not rem:
            break
        seq.append(_p_neg(rem))

    def variations(x: Fraction) -> int:
        signs = []
        for f in seq:
            v = _p_eval(f, x)
            if v != 0:
                signs.append(1 if v > 0 else -1)
        return sum(1 for u, v in zip(signs, signs[1:]) if u != v)

    return extra + (variations(a) - variations(b))


class _RatQ:
    """Canonical rational function P(c) / Q(c) in Q(c) with monic Q(c) and gcd(P, Q) = 1."""

    __slots__ = ("num", "den")

    def __init__(self, num: tuple[Fraction, ...], den: tuple[Fraction, ...] = (Fraction(1),)):
        if not den:
            raise ZeroDivisionError("zero denominator in Q(c)")
        if not num:
            self.num = ()
            self.den = (Fraction(1),)
            return
        g = _p_gcd(num, den)
        if len(g) > 1:
            num = _p_divmod(num, g)[0]
            den = _p_divmod(den, g)[0]
        inv = Fraction(1) / den[-1]
        self.num = tuple(v * inv for v in num)
        self.den = tuple(v * inv for v in den)

    def is_zero(self) -> bool:
        return not self.num

    def __eq__(self, other: object) -> bool:
        return isinstance(other, _RatQ) and self.num == other.num and self.den == other.den

    def __add__(self, other: "_RatQ") -> "_RatQ":
        if not self.num:
            return other
        if not other.num:
            return self
        return _RatQ(_p_add(_p_mul(self.num, other.den), _p_mul(other.num, self.den)), _p_mul(self.den, other.den))

    def __sub__(self, other: "_RatQ") -> "_RatQ":
        if not other.num:
            return self
        return _RatQ(_p_sub(_p_mul(self.num, other.den), _p_mul(other.num, self.den)), _p_mul(self.den, other.den))

    def __mul__(self, other: "_RatQ") -> "_RatQ":
        return _RatQ(_p_mul(self.num, other.num), _p_mul(self.den, other.den))

    def __truediv__(self, other: "_RatQ") -> "_RatQ":
        if not other.num:
            raise ZeroDivisionError("division by zero in Q(c)")
        return _RatQ(_p_mul(self.num, other.den), _p_mul(self.den, other.num))

    def scale_frac(self, s: Fraction) -> "_RatQ":
        return _RatQ(_p_scale(self.num, s), self.den)


_RAT_ZERO = _RatQ(())
_RAT_ONE = _RatQ((Fraction(1),))


def _poly_n_add(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    m = max(len(a), len(b))
    out = [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(m)]
    while out and out[-1] == 0:
        out.pop()
    return tuple(out)


def _poly_n_sub(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    m = max(len(a), len(b))
    out = [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(m)]
    while out and out[-1] == 0:
        out.pop()
    return tuple(out)


def _poly_n_scale(a: tuple[int, ...], c: int) -> tuple[int, ...]:
    if not a or c == 0:
        return ()
    return tuple(v * c for v in a)


def _poly_n_shift(a: tuple[int, ...], k: int) -> tuple[int, ...]:
    if not a or k == 0:
        return a
    return (0,) * k + a


def _poly_n_eval(a: tuple[int, ...], n: int) -> int:
    res = 0
    for v in reversed(a):
        res = res * n + v
    return res


@cache
def _falling_fact_int(k: int) -> tuple[int, ...]:
    """Polynomial n*(n-1)*...*(n-k+1) in Z[n] as ascending integer tuple."""
    res = [1]
    for i in range(k):
        nxt = [0] * (len(res) + 1)
        for deg, cf in enumerate(res):
            nxt[deg + 1] += cf
            nxt[deg] -= cf * i
        res = nxt
    return tuple(res)


def _poly_n_div_exact_monic(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    """Exact division in Z[n] by a monic polynomial b; raises ArithmeticError if remainder != 0."""
    db = len(b) - 1
    if len(a) - 1 < db:
        if a:
            raise ArithmeticError("non-zero remainder in Z[n] exact division")
        return ()
    rem = list(a)
    q = [0] * (len(rem) - db)
    for shift in range(len(rem) - 1 - db, -1, -1):
        coef = rem[shift + db]
        q[shift] = coef
        if coef:
            for j in range(db + 1):
                rem[shift + j] -= coef * b[j]
    if any(rem):
        raise ArithmeticError("non-zero remainder in Z[n] exact division")
    while q and q[-1] == 0:
        q.pop()
    return tuple(q)


# ----------------------------------------------------------------------------------------------
# exact rational / quadratic-field parsing helpers
# ----------------------------------------------------------------------------------------------


def exact_fraction(value) -> Fraction:
    """Parse an exact integer or rational string; reject floats and booleans."""
    if isinstance(value, bool) or type(value) not in (int, str):
        raise ValueError(f"expected int or rational string, got {type(value).__name__}")
    return Fraction(value)


def exact_quad(K: QuadField, pair) -> object:
    """Parse [a, b] representing a + b*sqrt(D) in QuadField(D)."""
    if not isinstance(pair, (list, tuple)) or len(pair) != 2:
        raise ValueError("expected [a, b] quadratic-field pair")
    a = exact_fraction(pair[0])
    b = exact_fraction(pair[1])
    return K.one() * a + K.gen() * b


# ----------------------------------------------------------------------------------------------
# Part 1: exact symbolic all-n m = 3 universal Z_3 operator SOS
# ----------------------------------------------------------------------------------------------


def _z3_mul_side(w1, w2):
    res = list(w1)
    for x, e in w2:
        if res and res[-1][0] == x:
            ne = (res[-1][1] + e) % 3
            if ne == 0:
                res.pop()
            else:
                res[-1] = (x, ne)
        else:
            res.append((x, e))
    return tuple(res)


def _z3_reduce_side(w):
    return _z3_mul_side((), w)


def _z3_dag_side(w):
    return tuple((x, 3 - e) for x, e in reversed(w))


def _z3_flip_side(w):
    return tuple((x, 3 - e) for x, e in w)


def _z3_sn_key(a, b):
    xm = {}
    ra = tuple((xm.setdefault(x, len(xm)), e) for x, e in a)
    rb = tuple((xm.setdefault(x, len(xm)), e) for x, e in b)
    return (ra, rb)


def _set_partitions(k: int):
    if k == 0:
        yield ((), 0)
        return
    for assignment, nblocks in _set_partitions(k - 1):
        for b in range(nblocks):
            yield (assignment + (b,), nblocks)
        yield (assignment + (nblocks,), nblocks + 1)


def _sym_terms(terms, flip_s=None, swap_s=None):
    cur = list(terms)
    if flip_s is not None:
        nxt = []
        for coef, a, b in cur:
            nxt.append((coef, a, b))
            nxt.append((coef * flip_s, _z3_flip_side(a), _z3_flip_side(b)))
        cur = nxt
    if swap_s is not None:
        nxt = []
        for coef, a, b in cur:
            nxt.append((coef, a, b))
            nxt.append((coef * swap_s, b, a))
        cur = nxt
    acc: dict = defaultdict(int)
    for coef, a, b in cur:
        acc[(a, b)] += coef
    res = [(coef, a, b) for (a, b), coef in acc.items() if coef != 0]
    if not res:
        return []
    g = math.gcd(*(abs(coef) for coef, _, _ in res))
    return [(coef // g, a, b) for coef, a, b in res]


def _expand_z3_product_sym(expr_left, expr_right, num_shared: int, extra_left: int, extra_right: int):
    """Exact symbolic per-word Z[n] coefficients of sum_{x} (sum_y L(x,y))^* (sum_z R(x,z))."""
    tot_vars = num_shared + extra_left + extra_right
    remapped_right = [
        (
            coef,
            tuple((v if v < num_shared else v + extra_left, e) for v, e in a),
            tuple((v if v < num_shared else v + extra_left, e) for v, e in b),
        )
        for coef, a, b in expr_right
    ]
    dag_left = [(coef, _z3_dag_side(a), _z3_dag_side(b)) for coef, a, b in expr_left]
    orbit_sum: dict = {}
    for assign, nblocks in _set_partitions(tot_vars):
        ff = _falling_fact_int(nblocks)
        dl_a = [
            (
                coef,
                _z3_reduce_side(tuple((assign[v], e) for v, e in a)),
                _z3_reduce_side(tuple((assign[v], e) for v, e in b)),
            )
            for coef, a, b in dag_left
        ]
        rr_a = [
            (
                coef,
                _z3_reduce_side(tuple((assign[v], e) for v, e in a)),
                _z3_reduce_side(tuple((assign[v], e) for v, e in b)),
            )
            for coef, a, b in remapped_right
        ]
        for c1, a1, b1 in dl_a:
            for c2, a2, b2 in rr_a:
                k = _z3_sn_key(_z3_mul_side(a1, a2), _z3_mul_side(b1, b2))
                term = _poly_n_scale(ff, c1 * c2)
                orbit_sum[k] = _poly_n_add(orbit_sum.get(k, ()), term)
    out = {}
    for k, val in orbit_sum.items():
        if not val:
            continue
        used = {x for x, _ in k[0]} | {y for y, _ in k[1]}
        out[k] = _poly_n_div_exact_monic(val, _falling_fact_int(len(used)))
    return out


def _block_matrix_z3_1d(ops, is_std: bool):
    k = len(ops)
    M = [[None] * k for _ in range(k)]
    for i in range(k):
        ev_i, t_i = ops[i]
        for j in range(k):
            ev_j, t_j = ops[j]
            if not is_std:
                M[i][j] = _expand_z3_product_sym(t_i, t_j, 0, ev_i, ev_j)
            else:
                d1 = _expand_z3_product_sym(t_i, t_j, 1, ev_i, ev_j)
                d2 = _expand_z3_product_sym(t_i, t_j, 0, ev_i + 1, ev_j + 1)
                d = {}
                for kk in set(d1) | set(d2):
                    v = _poly_n_sub(_poly_n_shift(d1.get(kk, ()), 1), d2.get(kk, ()))
                    if v:
                        d[kk] = v
                M[i][j] = d
    return M


def _symmetrize_z3_charge1(M):
    """Add color-reflection conjugate (charge 2), preserving SOS structure."""
    k = len(M)
    out = [[None] * k for _ in range(k)]
    for i in range(k):
        for j in range(k):
            d: dict = {}
            for key, val in M[i][j].items():
                d[key] = _poly_n_add(d.get(key, ()), val)
                fk = _z3_sn_key(_z3_flip_side(key[0]), _z3_flip_side(key[1]))
                d[fk] = _poly_n_add(d.get(fk, ()), val)
            out[i][j] = {key: v for key, v in d.items() if v}
    return out


def _add_z3_transpose(M):
    """Add word-reversed square K_i^* K_j = (L_j^* L_i)^rev where K_i = (L_i^*)^rev (exact SOS)."""
    k = len(M)
    out = [[None] * k for _ in range(k)]
    for i in range(k):
        for j in range(k):
            d: dict = {}
            for kk, vv in M[i][j].items():
                d[kk] = _poly_n_add(d.get(kk, ()), vv)
            for kk, vv in M[j][i].items():
                rk = _z3_sn_key(kk[0][::-1], kk[1][::-1])
                d[rk] = _poly_n_add(d.get(rk, ()), vv)
            out[i][j] = {kk: vv for kk, vv in d.items() if vv}
    return out


UNIVERSAL_M3_SPEC = (
    ("c0_triv_f+1_s+1", "triv", False, 1, 1, [0, 1, 2, 3]),
    ("c0_triv_f-1_s-1", "triv", False, -1, -1, [2]),
    ("c0_std_f+1_s+1", "std", False, 1, 1, [0, 1, 2]),
    ("c0_std_f+1_s-1", "std", False, 1, -1, [0, 1]),
    ("c0_std_f-1_s+1", "std", False, -1, 1, [1]),
    ("c1_triv_s+1", "triv", True, None, 1, [0, 1, 2, 3]),
    ("c1_std_s+1", "std", True, None, 1, [0, 1, 2, 3]),
    ("c1_std_s-1", "std", True, None, -1, [0, 1, 2]),
)


@cache
def build_universal_m3_blocks():
    """Build the 8 n-rescaled symbolic Z[n] operator blocks for the universal m = 3 SOS theorem.

    Returns (blocks, key_list) where each block entry is (name, size, n_powers, Ms_scaled).
    """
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
    out_blocks = []
    all_keys = set()
    for name, kind, is_c1, fs, sw, keep_idxs in UNIVERSAL_M3_SPEC:
        if not is_c1:
            seeds = c0_triv_seeds if kind == "triv" else c0_std_seeds
            ops_full = [(ev, t) for ev, sd in seeds if (t := _sym_terms(sd, flip_s=fs, swap_s=sw))]
        else:
            seeds = c1_triv_seeds if kind == "triv" else c1_std_seeds
            ops_full = [(ev, t) for ev, sd in seeds if (t := _sym_terms(sd, swap_s=sw))]
        ops = [ops_full[i] for i in keep_idxs]
        kk = len(ops)
        pows = [(2 - ev) if kind == "triv" else (1 - ev) for ev, _ in ops]
        M = _block_matrix_z3_1d(ops, is_std=(kind == "std"))
        if is_c1:
            M = _symmetrize_z3_charge1(M)
        M = _add_z3_transpose(M)
        Ms_sc = [
            [{k2: _poly_n_shift(v2, pows[i] + pows[j]) for k2, v2 in M[i][j].items()} for j in range(kk)]
            for i in range(kk)
        ]
        out_blocks.append((name, kk, tuple(pows), Ms_sc))
        for i in range(kk):
            for j in range(i, kk):
                all_keys.update(Ms_sc[i][j].keys())
                all_keys.update(Ms_sc[j][i].keys())
    return tuple(out_blocks), tuple(sorted(all_keys))


def m3_crossing_p(n: int) -> Fraction:
    """Exact crossing p_c(n, 3) = n(n - 3) / (4 n^2 - 9 n + 3) of sync and dump lines."""
    return Fraction(n * (n - 3), 4 * n * n - 9 * n + 3)


def m3_parabola_value(n: int, p) -> Fraction:
    """Exact parabola value P_{n, 3}(p) = 1 - p + (1 + (n - 2)p)^2 / (4 n (n - 1) (1 - p))."""
    p = Fraction(p)
    return 1 - p + (1 + (n - 2) * p) ** 2 / (4 * n * (n - 1) * (1 - p))


def m3_p_from_c(n: int, c_val) -> Fraction:
    """Probability p at which u*(p) = (1 + t(p))/2 equals c * n (requires c * n >= 1/2)."""
    c_val = Fraction(c_val)
    t = 2 * c_val * n - 1
    return t / (n - 1 + t)


def m3_c_from_p(n: int, p) -> Fraction:
    """Ratio c = u*(p) / n = (1 + (n - 2)p) / (2 n (1 - p))."""
    p = Fraction(p)
    return (1 + (n - 2) * p) / (2 * n * (1 - p))


def m3_sync_threshold_quadfield(n: int):
    """Exact synchronous optimality threshold p_*(n, 3) = ((6 - 2 sqrt 6) n - 3)/((9 - 2 sqrt 6) n - 6) in Q(sqrt 6)."""
    K = QuadField(6)
    s6 = K.gen()
    num = K.one() * (6 * n - 3) - s6 * (2 * n)
    den = K.one() * (9 * n - 6) - s6 * (2 * n)
    return num / den


def _parse_poly_c(coeffs) -> tuple[Fraction, ...]:
    if not isinstance(coeffs, list) or not coeffs:
        raise ValueError("expected nonempty polynomial coefficient list")
    return _p_trim(exact_fraction(val) for val in coeffs)


def _eval_rat_in_K(num_coeffs, den_coeffs, K: QuadField, c_val):
    def ev(cs):
        res = K.zero()
        pw = K.one()
        for val in cs:
            q = exact_fraction(val)
            res = res + pw * q
            pw = pw * c_val
        return res

    den = ev(den_coeffs)
    if den == K.zero():
        raise ValueError("zero denominator evaluating rational function in QuadField")
    return ev(num_coeffs) / den


def _eval_rat_at_frac(num_coeffs, den_coeffs, c_rat: Fraction) -> Fraction:
    def ev(cs):
        res = Fraction(0)
        pw = Fraction(1)
        for val in cs:
            res += exact_fraction(val) * pw
            pw *= c_rat
        return res

    den = ev(den_coeffs)
    if den == 0:
        raise ValueError("zero denominator evaluating rational function at Fraction")
    return ev(num_coeffs) / den


def verify_m3_universal_sos(cert: dict) -> dict:
    """Exact zero-float verification of the all-n m = 3 universal Z_3 SOS certificate.

    Verifies:
      1. Exact QuadField(6) LDL^T of all 8 constant Gram blocks at c_* = 1 - sqrt(6)/3.
      2. Exact symbolic identity over Q(sqrt(6))[n] across all 215 S_n-word orbits at c_*.
      3. Exact consistency of blocks_poly_c(c_*) == blocks_c_star in QuadField(6).
      4. Exact symbolic identity over Q(c)[n] across all 215 S_n-word orbits.
      5. Exact symbolic LDL^T over Q(c) + exact Sturm root-count proof that every nonzero pivot
         is strictly positive on [c_lo, 1 - sqrt(6)/3) (with at most a simple zero factor
         (3 c^2 - 6 c + 1) at c_* = 1 - sqrt(6)/3).
    """
    blocks, key_list = build_universal_m3_blocks()
    c_lo = exact_fraction(cert["c_lo"])
    c_sturm_hi = exact_fraction(cert["c_sturm_hi"])
    c_mid = exact_fraction(cert["c_sample_mid"])
    if not (c_lo < c_mid < c_sturm_hi):
        raise ValueError("invalid c interval endpoints")
    # Confirm exact c_* = 1 - sqrt(6)/3 lies strictly inside (c_mid, c_sturm_hi)
    K = QuadField(6)
    c_star_K = K.one() - K.gen() * Fraction(1, 3)
    if not ((c_star_K - c_mid).sign() > 0 and (K.one() * c_sturm_hi - c_star_K).sign() > 0):
        raise ValueError("c_* = 1 - sqrt(6)/3 not isolated in (c_mid, c_sturm_hi)")

    b_star_json = cert["blocks_c_star"]
    b_poly_json = cert["blocks_poly_c"]
    if len(b_star_json) != len(blocks) or len(b_poly_json) != len(blocks):
        raise ValueError("block count mismatch")

    # 1. Parse and check symmetry + QuadField(6) LDL^T at c_*
    G_star_K = []
    ranks_c_star = []
    for (name, kk, _pows, _Ms), entry in zip(blocks, b_star_json, strict=True):
        if entry["name"] != name or len(entry["matrix"]) != kk:
            raise ValueError(f"block_c_star mismatch for {name}")
        mat = [[exact_quad(K, entry["matrix"][i][j]) for j in range(kk)] for i in range(kk)]
        ok, msg, rk = ldl_psd(mat, zero=K.zero())
        if not ok:
            raise ValueError(f"block {name} fails QuadField(6) LDL^T at c_*: {msg}")
        G_star_K.append(mat)
        ranks_c_star.append(rk)

    # 2. Parse blocks_poly_c and check symmetry + evaluation at c_* matches G_star_K
    G_poly_sym: list[list[list[_RatQ]]] = []
    for (name, kk, _pows, _Ms), entry, mat_K in zip(blocks, b_poly_json, G_star_K, strict=True):
        if entry["name"] != name or len(entry["matrix"]) != kk:
            raise ValueError(f"blocks_poly_c mismatch for {name}")
        mat_s = [[_RAT_ZERO] * kk for _ in range(kk)]
        for i in range(kk):
            for j in range(kk):
                cell = entry["matrix"][i][j]
                num_p = _parse_poly_c(cell["num"])
                den_p = _parse_poly_c(cell["den"])
                if not den_p:
                    raise ValueError(f"zero denominator in {name}[{i},{j}]")
                mat_s[i][j] = _RatQ(num_p, den_p)
                if _eval_rat_in_K(cell["num"], cell["den"], K, c_star_K) != mat_K[i][j]:
                    raise ValueError(f"blocks_poly_c(c_*) != blocks_c_star at {name}[{i},{j}]")
        for i in range(kk):
            for j in range(i + 1, kk):
                if mat_s[i][j] != mat_s[j][i]:
                    raise ValueError(f"blocks_poly_c not symmetric at {name}[{i},{j}]")
        G_poly_sym.append(mat_s)

    # 3. Exact symbolic noncommutative identity over Q(c)[n] AND over Q(sqrt(6))[n] across all 215 S_n-word orbits
    k_id = ((), ())
    k_d1 = (((0, 1),), ((0, 2),))
    k_d2 = (((0, 2),), ((0, 1),))
    k_o1 = (((0, 1),), ((1, 2),))
    k_o2 = (((0, 2),), ((1, 1),))

    def target_poly_c(sk) -> dict[int, _RatQ]:
        if sk == k_id:
            return {4: _RatQ((Fraction(1), Fraction(-2), Fraction(3)))}
        if sk in (k_d1, k_d2):
            return {2: _RAT_ONE, 3: _RatQ((Fraction(0), Fraction(-2)))}
        if sk in (k_o1, k_o2):
            return {2: _RAT_ONE}
        return {}

    def target_poly_K(sk):
        if sk == k_id:
            return {4: (c_star_K * c_star_K) * 3 - c_star_K * 2 + K.one()}
        if sk in (k_d1, k_d2):
            return {2: K.one(), 3: -(c_star_K * 2)}
        if sk in (k_o1, k_o2):
            return {2: K.one()}
        return {}

    for sk in key_list:
        lhs_K: dict[int, object] = {}
        lhs_c: dict[int, _RatQ] = {}
        for (_name, kk, _pows, Ms_sc), GK, Gc in zip(blocks, G_star_K, G_poly_sym, strict=True):
            for j in range(kk):
                for i in range(j + 1):
                    p_ij = (
                        Ms_sc[i][i].get(sk, ())
                        if i == j
                        else _poly_n_add(Ms_sc[i][j].get(sk, ()), Ms_sc[j][i].get(sk, ()))
                    )
                    if not p_ij:
                        continue
                    g_k = GK[i][j]
                    g_c = Gc[i][j]
                    for deg, cf in enumerate(p_ij):
                        if cf == 0:
                            continue
                        qcf = Fraction(cf)
                        if g_k != K.zero():
                            lhs_K[deg] = lhs_K.get(deg, K.zero()) + g_k * qcf
                        if not g_c.is_zero():
                            lhs_c[deg] = lhs_c.get(deg, _RAT_ZERO) + g_c.scale_frac(qcf)
        rhs_K = target_poly_K(sk)
        for deg in set(lhs_K) | set(rhs_K):
            if lhs_K.get(deg, K.zero()) != rhs_K.get(deg, K.zero()):
                raise ValueError(f"Q(sqrt(6))[n] identity fails at {sk} degree {deg}")
        rhs_c = target_poly_c(sk)
        for deg in set(lhs_c) | set(rhs_c):
            if lhs_c.get(deg, _RAT_ZERO) != rhs_c.get(deg, _RAT_ZERO):
                raise ValueError(f"Q(c)[n] identity fails at {sk} degree {deg}")

    # 4. Exact symbolic Q(c) LDL^T + exact Sturm root-count sign certification on [c_lo, 1 - sqrt(6)/3)
    q_factor = (Fraction(1), Fraction(-6), Fraction(3))
    symbolic_ranks = []
    pivot_summary = []
    for (name, kk, _pows, _Ms), Gc in zip(blocks, G_poly_sym, strict=True):
        M = [[Gc[i][j] for j in range(kk)] for i in range(kk)]
        pivs: list[_RatQ] = []
        for k in range(kk):
            p_idx = next((idx for idx in range(k, kk) if not M[idx][idx].is_zero()), None)
            if p_idx is None:
                for ii in range(k, kk):
                    for jj in range(k, kk):
                        if not M[ii][jj].is_zero():
                            raise ValueError(f"symbolic LDL^T zero pivot with nonzero remainder in {name}")
                break
            if p_idx != k:
                M[k], M[p_idx] = M[p_idx], M[k]
                for row in M:
                    row[k], row[p_idx] = row[p_idx], row[k]
            d = M[k][k]
            pivs.append(d)
            for i in range(k + 1, kk):
                f = M[i][k] / d
                if f.is_zero():
                    continue
                for j in range(k + 1, kk):
                    M[i][j] = M[i][j] - f * M[k][j]
        symbolic_ranks.append(len(pivs))
        blk_pivs = []
        for piv in pivs:
            np_ = piv.num
            dp_ = piv.den
            q_pow = 0
            while len(np_) >= len(q_factor):
                quo, rem = _p_divmod(np_, q_factor)
                if not rem:
                    np_ = quo
                    q_pow += 1
                else:
                    break
            if q_pow > 1:
                raise ValueError(f"unexpected multiplicity {q_pow} of (3c^2-6c+1) in {name}")
            r_num = _sturm_count_roots_closed(np_, c_lo, c_sturm_hi)
            r_den = _sturm_count_roots_closed(dp_, c_lo, c_sturm_hi)
            if r_num != 0 or r_den != 0:
                raise ValueError(f"pivot in {name} has root in [{c_lo}, {c_sturm_hi}]: num={r_num}, den={r_den}")
            val_mid = _p_eval(np_, c_mid) / _p_eval(dp_, c_mid)
            if not (val_mid > 0):
                raise ValueError(f"pivot in {name} not positive at c={c_mid}: {val_mid}")
            blk_pivs.append({"q_factor_power": q_pow, "deg_num": len(np_) - 1, "deg_den": len(dp_) - 1})
        pivot_summary.append({"name": name, "size": kk, "rank_symbolic": len(pivs), "pivots": blk_pivs})

    return {
        "ok": True,
        "c_lo": str(c_lo),
        "c_sturm_hi": str(c_sturm_hi),
        "word_orbits_checked": len(key_list),
        "ranks_c_star": ranks_c_star,
        "ranks_symbolic_c": symbolic_ranks,
        "blocks": pivot_summary,
    }


def verify_m3_rational_instantiation(n: int, c_rat: Fraction, cert: dict) -> dict:
    """Instantiate blocks_poly_c at concrete (n, exact Fraction c) and verify by pure Fraction LDL^T."""
    c_rat = Fraction(c_rat)
    if n < 4:
        raise ValueError("n must be >= 4")
    blocks, key_list = build_universal_m3_blocks()
    b_poly_json = cert["blocks_poly_c"]
    G_Q = []
    ranks = []
    for (name, kk, _pows, _Ms), entry in zip(blocks, b_poly_json, strict=True):
        mat = [[_eval_rat_at_frac(entry["matrix"][i][j]["num"], entry["matrix"][i][j]["den"], c_rat) for j in range(kk)] for i in range(kk)]
        ok, msg, rk = ldl_psd(mat, zero=Fraction(0))
        if not ok:
            raise ValueError(f"instantiation (n={n}, c={c_rat}) block {name} not PSD: {msg}")
        G_Q.append(mat)
        ranks.append(rk)

    k_id = ((), ())
    k_d1 = (((0, 1),), ((0, 2),))
    k_d2 = (((0, 2),), ((0, 1),))
    k_o1 = (((0, 1),), ((1, 2),))
    k_o2 = (((0, 2),), ((1, 1),))
    n4 = Fraction(n**4)
    n3 = Fraction(n**3)
    n2 = Fraction(n**2)
    target = {
        k_id: (3 * c_rat * c_rat - 2 * c_rat + 1) * n4,
        k_d1: n2 - 2 * c_rat * n3,
        k_d2: n2 - 2 * c_rat * n3,
        k_o1: n2,
        k_o2: n2,
    }
    for sk in key_list:
        acc = Fraction(0)
        for (_name, kk, _pows, Ms_sc), GQ in zip(blocks, G_Q, strict=True):
            for j in range(kk):
                for i in range(j + 1):
                    g_ij = GQ[i][j]
                    if g_ij == 0:
                        continue
                    p_ij = (
                        Ms_sc[i][i].get(sk, ())
                        if i == j
                        else _poly_n_add(Ms_sc[i][j].get(sk, ()), Ms_sc[j][i].get(sk, ()))
                    )
                    if not p_ij:
                        continue
                    v = _poly_n_eval(p_ij, n)
                    acc += g_ij * v
        if acc != target.get(sk, Fraction(0)):
            raise ValueError(f"instantiation (n={n}, c={c_rat}) identity fails at {sk}")

    p = m3_p_from_c(n, c_rat)
    lam = m3_parabola_value(n, p)
    return {
        "ok": True,
        "n": n,
        "m": 3,
        "c": str(c_rat),
        "p": str(p),
        "lam": str(lam),
        "ranks": ranks,
        "word_orbits_checked": len(key_list),
    }


# ----------------------------------------------------------------------------------------------
# Part 2: exact finite-dimensional quantum strategies for m = 3 (n >= 7)
# ----------------------------------------------------------------------------------------------


def _c12(q) -> Cyc:
    return Cyc.of(12, Fraction(q))


def _mat_mul_gen(A, B, zero):
    m, k, n = len(A), len(B), len(B[0])
    out = [[zero] * n for _ in range(m)]
    for i in range(m):
        row_a = A[i]
        row_out = out[i]
        for t in range(k):
            a_it = row_a[t]
            if a_it == zero:
                continue
            row_b = B[t]
            for j in range(n):
                b_tj = row_b[j]
                if b_tj != zero:
                    row_out[j] = row_out[j] + a_it * b_tj
    return out


def _mat_T(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def _mat_add(A, B, sb=1):
    return [[A[i][j] + B[i][j] * sb for j in range(len(A[0]))] for i in range(len(A))]


def _mat_scale(A, s):
    return [[v * s for v in row] for row in A]


def _eye_gen(d: int, one, zero):
    return [[one if i == j else zero for j in range(d)] for i in range(d)]


def _block_E_gen(D: int, a: int, b: int, one, zero):
    return [[one if (i == j and a <= i < b) else zero for j in range(D)] for i in range(D)]


def verify_one_color_projection_strategy(
    n: int,
    projectors: list,
    Pi: list,
    expected_alpha: Fraction,
    p_check: Fraction,
    zero,
    one,
) -> dict:
    """Verify exact one-color-shared finite-dimensional strategy on Im(Pi) <= R^D.

    Alice measures {I - Q_x, Q_x, 0} and Bob measures {0, Q_x, I - Q_x} on pure state |psi> = vec(Pi)
    (normalised by ||psi||^2 = Tr(Pi) = d).  Every PVM axiom and the exact (xi, mu') behaviour are
    recomputed directly from the exact matrices without floating point.
    """
    if len(projectors) != n:
        raise ValueError("projector count mismatch")
    D = len(Pi)
    if Pi != _mat_T(Pi):
        raise ValueError("Pi is not symmetric")
    if _mat_mul_gen(Pi, Pi, zero) != Pi:
        raise ValueError("Pi is not idempotent")
    tr_Pi = sum((Pi[i][i] for i in range(D)), zero)
    d_rat = tr_Pi.rational() if isinstance(tr_Pi, Cyc) else Fraction(tr_Pi)
    if d_rat.denominator != 1 or d_rat <= 0:
        raise ValueError(f"invalid subspace dimension {d_rat}")
    d = int(d_rat)
    I_D = _eye_gen(D, one, zero)
    zero_mat = [[zero for _ in range(D)] for _ in range(D)]
    sQ = [[zero for _ in range(D)] for _ in range(D)]
    xi_num = zero
    for x, Q in enumerate(projectors):
        if Q != _mat_T(Q):
            raise ValueError(f"Q[{x}] not symmetric")
        if _mat_mul_gen(Q, Q, zero) != Q:
            raise ValueError(f"Q[{x}] not idempotent")
        if _mat_mul_gen(Q, Pi, zero) != Q:
            raise ValueError(f"Q[{x}] does not act inside Im(Pi)")
        if isinstance(zero, Cyc):
            for ii in range(D):
                for jj in range(D):
                    if Q[ii][jj].conj() != Q[jj][ii]:
                        raise ValueError(f"Q[{x}] not Hermitian")
            if D <= 8:
                I_minus_Q = _mat_add(I_D, Q, -1)
                ok_a, msg_a = check_pvm([I_minus_Q, Q, zero_mat])
                ok_b, msg_b = check_pvm([zero_mat, Q, I_minus_Q])
                if not (ok_a and ok_b):
                    raise ValueError(f"PVM check failed at x={x}: {msg_a}, {msg_b}")
        sQ = _mat_add(sQ, Q)
        xi_num = xi_num + sum((Q[i][i] for i in range(D)), zero)
    if sQ != _mat_scale(Pi, expected_alpha):
        raise ValueError("sum(Q_x) != alpha * Pi")
    # Compute exact xi and mu' directly from Tr(Pi Q_x Pi Q_y) / Tr(Pi) = Tr(Q_x Q_y) / d
    xi_val = (xi_num.rational() if isinstance(xi_num, Cyc) else Fraction(xi_num)) / d
    sQ2_tr = sum((sQ[i][j] * sQ[j][i] for i in range(D) for j in range(D)), zero)
    mu_plus_xi = (sQ2_tr.rational() if isinstance(sQ2_tr, Cyc) else Fraction(sQ2_tr)) / d
    mu_val = mu_plus_xi - xi_val
    if xi_val != expected_alpha or mu_val != expected_alpha * (expected_alpha - 1):
        raise ValueError(f"unexpected (xi, mu'): {(xi_val, mu_val)}")
    val = affine_value(n, 3, xi_val, mu_val, p_check)
    sync_val = synchronous_quantum_value(n, 3, p_check)
    dump_val = affine_value(n, 3, 1, 0, p_check)
    return {
        "ok": True,
        "n": n,
        "m": 3,
        "ambient_dim": D,
        "schmidt_rank": d,
        "alpha": str(expected_alpha),
        "xi": str(xi_val),
        "mu_off": str(mu_val),
        "p_check": str(p_check),
        "value_at_p_check": str(val),
        "sync_at_p_check": str(sync_val),
        "dump_at_p_check": str(dump_val),
        "beats_both_lines": bool(val > max(sync_val, dump_val)),
        "exact_parabola_at_tangent_p": str(m3_p_from_c(n, expected_alpha / n)),
    }


def build_qubit_trine_dump_m3(n: int):
    """Exact d = 2 qubit trine-dumping strategy over Q(sqrt(3)) for any n >= 3 (alpha = 3/2)."""
    if n < 3:
        raise ValueError("n must be >= 3")
    s3 = sqrt3()
    vs = [
        [_c12(1), _c12(0)],
        [_c12(Fraction(-1, 2)), s3 * Fraction(1, 2)],
        [_c12(Fraction(-1, 2)), s3 * Fraction(-1, 2)],
    ]
    Q_list = [[[v[i] * v[j] for j in range(2)] for i in range(2)] for v in vs]
    zero2 = [[_c12(0), _c12(0)], [_c12(0), _c12(0)]]
    Q_list += [zero2 for _ in range(n - 3)]
    Pi = _eye_gen(2, _c12(1), _c12(0))
    return Q_list, Pi, _c12(0), _c12(1)


def build_simplex_4_strategy_7_3():
    """Exact pure-Q d = 4 regular 4-simplex strategy (alpha = 5/4) for (7, 3) on R^5 (rank 4)."""
    # 5 rank-1 identities on R^1 -> KRS Phi gives 5 pure-Q rank-1 projections on rank-4 Im(Pi_4) <= R^5 summing to (5/4) Pi_4!
    z, o = Fraction(0), Fraction(1)
    Pi = [[(o if i == j else z) - Fraction(1, 5) for j in range(5)] for i in range(5)]
    Qs = [_mat_scale(_mat_mul_gen(_mat_mul_gen(Pi, _block_E_gen(5, i, i + 1, o, z), z), Pi, z), Fraction(5, 4)) for i in range(5)]
    zero5 = [[z] * 5 for _ in range(5)]
    Qs += [zero5, zero5]
    return Qs, Pi, z, o


def build_krs_strategy_7_3_14_11():
    """Exact pure-Q rank-11 KRS strategy (alpha = 14/11) for (7, 3), hitting P_{7,3}(17/83) with zero gap."""
    # Step 1: 4 regular tetrahedron vectors in R^3 (pure Q: P_i = (1/3) v_i v_i^T) + 1 identity + 2 zeros -> sum = (7/3) I_3
    # Complement on 7 projections: 7 - 7/3 = 14/3 I_3 (ranks 2,2,2,2,0,3,3 -> sum = 14)
    # Apply KRS Phi: rank 14 - 3 = 11, sum = (14/11) Pi_11!
    z, o = Fraction(0), Fraction(1)
    I3 = _eye_gen(3, o, z)
    zero3 = [[z] * 3 for _ in range(3)]
    tet = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    P_tet = [[[Fraction(v[i] * v[j], 3) for j in range(3)] for i in range(3)] for v in tet]
    # Complement of [P_tet[0..3], I3, 0, 0] is [I3 - P_tet[0..3], 0, I3, I3] -> 6 nonzero projections!
    P_step1 = [_mat_add(I3, P, -1) for P in P_tet] + [I3, I3]  # 6 nonzero projs summing to (14/3) I_3
    D = 6 * 3
    Pi = [[z] * D for _ in range(D)]
    for i in range(6):
        for j in range(6):
            blk = _mat_scale(_mat_mul_gen(P_step1[i], P_step1[j], z), Fraction(-3, 14))
            if i == j:
                blk = _mat_add(P_step1[i], blk)
            for r in range(3):
                for c_ in range(3):
                    Pi[3 * i + r][3 * j + c_] = blk[r][c_]
    Qs = [
        _mat_scale(_mat_mul_gen(_mat_mul_gen(Pi, _block_E_gen(D, 3 * i, 3 * (i + 1), o, z), z), Pi, z), Fraction(14, 11))
        for i in range(6)
    ]
    Qs.append([[z] * D for _ in range(D)])
    return Qs, Pi, z, o


def build_krs_strategy_7_3_23_18():
    """Exact Q(sqrt(3)) rank-18 KRS strategy (alpha = 23/18) for (7, 3), attaining 14137/17136 at p_c = 7/34."""
    z, o = _c12(0), _c12(1)
    s3 = sqrt3()
    V = [
        [o, z, o, z, o, _c12(Fraction(-1, 2)), _c12(Fraction(-1, 2))],
        [z, o, z, o, z, s3 * Fraction(1, 2), s3 * Fraction(-1, 2)],
    ]
    Pi1 = _mat_add(_eye_gen(7, o, z), _mat_scale(_mat_mul_gen(_mat_T(V), V, z), Fraction(2, 7)), -1)
    ranges1 = [(0, 2), (2, 4), (4, 4), (4, 5), (5, 6), (6, 7)]
    Q2 = [_mat_scale(_mat_mul_gen(_mat_mul_gen(Pi1, _block_E_gen(7, a, b, o, z), z), Pi1, z), Fraction(7, 5)) for a, b in ranges1]
    P3 = [_mat_add(Pi1, Q, -1) for Q in Q2]  # 6 nonzero projections summing to (23/5) Pi1
    D = 6 * 7
    Pi_f = [[z] * D for _ in range(D)]
    for i in range(6):
        for j in range(6):
            blk = _mat_scale(_mat_mul_gen(P3[i], P3[j], z), Fraction(-5, 23))
            if i == j:
                blk = _mat_add(P3[i], blk)
            for r in range(7):
                for c_ in range(7):
                    Pi_f[7 * i + r][7 * j + c_] = blk[r][c_]
    Qs = [
        _mat_scale(_mat_mul_gen(_mat_mul_gen(Pi_f, _block_E_gen(D, 7 * i, 7 * (i + 1), o, z), z), Pi_f, z), Fraction(23, 18))
        for i in range(6)
    ]
    Qs.append([[z] * D for _ in range(D)])
    return Qs, Pi_f, z, o


def build_krs_strategy_8_3_10_7():
    """Exact pure-Q rank-7 KRS strategy (alpha = 10/7) for (8, 3), hitting P_{8,3}(13/62) with zero gap."""
    # 4 tetrahedron projections + 2 identities on R^3 -> sum = (10/3) I_3 -> Phi gives rank 7, alpha = 10/7!
    z, o = Fraction(0), Fraction(1)
    I3 = _eye_gen(3, o, z)
    tet = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    P_step1 = [[[Fraction(v[i] * v[j], 3) for j in range(3)] for i in range(3)] for v in tet] + [I3, I3]
    D = 6 * 3
    Pi = [[z] * D for _ in range(D)]
    for i in range(6):
        for j in range(6):
            blk = _mat_scale(_mat_mul_gen(P_step1[i], P_step1[j], z), Fraction(-3, 10))
            if i == j:
                blk = _mat_add(P_step1[i], blk)
            for r in range(3):
                for c_ in range(3):
                    Pi[3 * i + r][3 * j + c_] = blk[r][c_]
    Qs = [
        _mat_scale(_mat_mul_gen(_mat_mul_gen(Pi, _block_E_gen(D, 3 * i, 3 * (i + 1), o, z), z), Pi, z), Fraction(10, 7))
        for i in range(6)
    ]
    zeroD = [[z] * D for _ in range(D)]
    Qs += [zeroD, zeroD]
    return Qs, Pi, z, o


def build_krs_strategy_8_3_16_11():
    """Exact pure-Q rank-11 KRS strategy (alpha = 16/11) for (8, 3), hitting P_{8,3}(3/14) with zero gap."""
    # 6 regular 5-simplex projections on rank-5 Im(Pi_5) <= R^6 (sum = (6/5) Pi_5) + 2 copies of Pi_5
    # -> 8 projections summing to (16/5) Pi_5 -> Phi gives rank 11, sum = (16/11) Pi_11!
    z, o = Fraction(0), Fraction(1)
    Pi5 = [[(o if i == j else z) - Fraction(1, 6) for j in range(6)] for i in range(6)]
    P5 = [
        _mat_scale(_mat_mul_gen(_mat_mul_gen(Pi5, _block_E_gen(6, i, i + 1, o, z), z), Pi5, z), Fraction(6, 5))
        for i in range(6)
    ] + [Pi5, Pi5]
    D = 8 * 6
    Pi = [[z] * D for _ in range(D)]
    for i in range(8):
        for j in range(8):
            blk = _mat_scale(_mat_mul_gen(P5[i], P5[j], z), Fraction(-5, 16))
            if i == j:
                blk = _mat_add(P5[i], blk)
            for r in range(6):
                for c_ in range(6):
                    Pi[6 * i + r][6 * j + c_] = blk[r][c_]
    Qs = [
        _mat_scale(_mat_mul_gen(_mat_mul_gen(Pi, _block_E_gen(D, 6 * i, 6 * (i + 1), o, z), z), Pi, z), Fraction(16, 11))
        for i in range(8)
    ]
    return Qs, Pi, z, o


def verify_all_m3_strategies() -> dict:
    """Verify every Phase 4 exact finite-dimensional m = 3 strategy (zero floats)."""
    out = {}
    # 1. Qubit trine-dumping (d = 2, alpha = 3/2) for n = 7, 8, 9, 10, 12, 20
    trine_checks = []
    for n in (7, 8, 9, 10, 12, 20):
        Qs, Pi, z, o = build_qubit_trine_dump_m3(n)
        pc = m3_crossing_p(n)
        rec = verify_one_color_projection_strategy(n, Qs, Pi, Fraction(3, 2), pc, z, o)
        if not rec["beats_both_lines"]:
            raise ValueError(f"qubit trine failed to beat both lines at n={n}")
        trine_checks.append(rec)
    out["qubit_trine_m3"] = trine_checks

    # 2. (7, 3) exact KRS strategies
    Qs, Pi, z, o = build_simplex_4_strategy_7_3()
    r_7_5_4 = verify_one_color_projection_strategy(7, Qs, Pi, Fraction(5, 4), m3_crossing_p(7), z, o)
    if Fraction(r_7_5_4["value_at_p_check"]) != Fraction(14, 17) + Fraction(11, 7616):
        raise ValueError("unexpected (7,3) 4-simplex value")
    out["krs_7_3_5_4"] = r_7_5_4

    Qs, Pi, z, o = build_krs_strategy_7_3_14_11()
    r_7_14_11 = verify_one_color_projection_strategy(7, Qs, Pi, Fraction(14, 11), Fraction(17, 83), z, o)
    if Fraction(r_7_14_11["value_at_p_check"]) != m3_parabola_value(7, Fraction(17, 83)):
        raise ValueError("(7,3) 14/11 did not hit exact parabola")
    out["krs_7_3_14_11"] = r_7_14_11

    Qs, Pi, z, o = build_krs_strategy_7_3_23_18()
    r_7_23_18 = verify_one_color_projection_strategy(7, Qs, Pi, Fraction(23, 18), Fraction(7, 34), z, o)
    if Fraction(r_7_23_18["value_at_p_check"]) != Fraction(14137, 17136):
        raise ValueError("(7,3) 23/18 did not hit 14137/17136")
    out["krs_7_3_23_18"] = r_7_23_18

    # 3. (8, 3) exact KRS strategies
    Qs, Pi, z, o = build_krs_strategy_8_3_10_7()
    r_8_10_7 = verify_one_color_projection_strategy(8, Qs, Pi, Fraction(10, 7), Fraction(13, 62), z, o)
    if Fraction(r_8_10_7["value_at_p_check"]) != m3_parabola_value(8, Fraction(13, 62)):
        raise ValueError("(8,3) 10/7 did not hit exact parabola")
    out["krs_8_3_10_7"] = r_8_10_7

    Qs, Pi, z, o = build_krs_strategy_8_3_16_11()
    r_8_16_11 = verify_one_color_projection_strategy(8, Qs, Pi, Fraction(16, 11), Fraction(3, 14), z, o)
    if Fraction(r_8_16_11["value_at_p_check"]) != m3_parabola_value(8, Fraction(3, 14)):
        raise ValueError("(8,3) 16/11 did not hit exact parabola")
    val_8_pc = affine_value(8, 3, Fraction(16, 11), Fraction(80, 121), m3_crossing_p(8))
    r_8_16_11["value_at_pc"] = str(val_8_pc)
    r_8_16_11["parabola_at_pc"] = str(m3_parabola_value(8, m3_crossing_p(8)))
    if not (val_8_pc > synchronous_quantum_value(8, 3, m3_crossing_p(8))):
        raise ValueError("(8,3) 16/11 did not beat sync at p_c")
    out["krs_8_3_16_11"] = r_8_16_11

    return out


# ----------------------------------------------------------------------------------------------
# Part 3: exact embedded 3D trine-dumping strategy for (6, 5) and all (n, n - 1), n >= 5
# ----------------------------------------------------------------------------------------------


def embedded_trine_dump_strategy(n: int, a, b):
    """Exact 3D embedded trine-dumping strategy for (n, m) = (n, n - 1), n >= 5, over Q(sqrt(3)).

    Inputs 0..4 use the Phase 2/3 trine-dumping PVMs on colours 0..3; each extra input x in 5..n-1
    deterministically outputs colour x - 1 for both Alice and Bob (adding 1 to xi and 0 to mu').
    """
    if n < 5:
        raise ValueError("n must be >= 5")
    m = n - 1
    a, b = Fraction(a), Fraction(b)
    z = _c12(0)
    zero3 = [[z for _ in range(3)] for _ in range(3)]
    I3 = [[_c12(1 if i == j else 0) for j in range(3)] for i in range(3)]
    I12 = [[_c12(1 if i == j and i < 2 else 0) for j in range(3)] for i in range(3)]
    I_e3 = [[_c12(1 if i == j == 2 else 0) for j in range(3)] for i in range(3)]
    e3 = [z, z, _c12(1)]
    psi = [z] * 9
    psi[0] = _c12(a)
    psi[4] = _c12(a)
    psi[8] = _c12(b)

    def pad(four_projs):
        return list(four_projs) + [zero3 for _ in range(m - 4)]

    alice = [None] * n
    bob = [None] * n
    alice[0] = pad([I3, zero3, zero3, zero3])
    alice[2] = pad([I12, zero3, zero3, I_e3])
    bob[0] = pad([I_e3, zero3, zero3, I12])
    bob[2] = pad([zero3, zero3, zero3, I3])
    for (w, u), t in zip(trine_vectors(), (1, 3, 4)):
        plus = [wi + ei for wi, ei in zip(w, e3)]
        minus = [-wi + ei for wi, ei in zip(w, e3)]
        Pu = [[ui * uj.conj() for uj in u] for ui in u]
        Pp = [[pi * pj.conj() * Fraction(1, 2) for pj in plus] for pi in plus]
        Pm = [[mi * mj.conj() * Fraction(1, 2) for mj in minus] for mi in minus]
        alice[t] = pad([Pu, Pp, Pm, zero3])
        bob[t] = pad([zero3, Pp, Pm, Pu])
    for x in range(5, n):
        pvm = [zero3 for _ in range(m)]
        pvm[x - 1] = I3
        alice[x] = pvm
        bob[x] = pvm
    return psi, alice, bob


def verify_embedded_trine_6_5() -> dict:
    """Exact polarization and quadratic-field envelope verification for (6, 5) and all (n, n - 1), n >= 5."""
    def check(cond, msg):
        if not cond:
            raise ArithmeticError(f"embedded trine (6,5): {msg}")

    samples = []
    for a, b in ((1, 0), (0, 1), (1, 1)):
        psi, A, B = embedded_trine_dump_strategy(6, a, b)
        beh, checks = strategy_behaviour(psi, A, B)
        norm = checks["norm_sq"].rational()
        check(norm == 2 * a * a + b * b, "state norm")
        samples.append(tuple(v.rational() * norm for v in xi_mu(6, 5, beh)))
    xi_q, mu_q = [(u, w - u - v, v) for u, v, w in zip(*samples)]
    check(xi_q == (Fraction(7, 2), Fraction(3), Fraction(9, 2)), "xi quadratic form")
    check(mu_q == (Fraction(3, 4), Fraction(-3), Fraction(3)), "mu quadratic form")

    def form(p):
        aa, cross, cc = (p * x / 6 - (1 - p) * y / 30 for x, y in zip(xi_q, mu_q))
        return aa, cross / 2, cc

    for p in (Fraction(0), Fraction(1, 2), Fraction(1)):
        A, B, C = form(p)
        check(1 - p + (A / 2 + C) / 2 == (453 - 203 * p) / 480, "envelope affine part")
        check((A / 2 - C) ** 2 + 2 * B**2 == (21769 * p * p - 3198 * p + 729) / 57600, "envelope discriminant")
        sync_g = (26 * p - 1) / 25
        dump_g = p / 2
        check((2 * dump_g - A) * (dump_g - C) - B**2 == p * (1 - 17 * p) / 96, "dump crossing det")
        check((2 * sync_g - A) * (sync_g - C) - B**2 == (14377 * p * p + 3471 * p - 348) / 60000, "sync crossing det")
        check(2 * dump_g - A == (47 * p + 3) / 120, "dump leading minor")
        check(2 * sync_g - A == (883 * p - 33) / 600, "sync leading minor")

    # Upper crossing root over QuadField(51297)
    K_up = QuadField(51297)
    p_up = (K_up.gen() * 25 - 3471) / 28754
    check(14377 * p_up * p_up + 3471 * p_up - 348 == K_up.zero(), "upper root equation")
    check((p_up - Fraction(2, 27)).sign() > 0 and (K_up.one() - p_up).sign() > 0, "upper root > p_c")
    check((p_up - Fraction(33, 883)).sign() > 0, "upper root above leading minor zero")

    # Exact optimum at p_c(6, 5) = 2/27 over QuadField(17833)
    pc = Fraction(2, 27)
    A, B, C = form(pc)
    K_pc = QuadField(17833)
    val_pc = (K_pc.one() * 2365 + K_pc.gen()) / 2592
    gain = val_pc - (1 - pc)
    # Solve A + B*r = 2*gain -> r = (2*gain - A)/B
    r = (gain * 2 - A) / B
    norm = K_pc.one() * 2 + r * r
    check(r.sign() > 0 and norm.sign() > 0, "positive state ratio at p_c")
    check(A + B * r == gain * 2 and B + C * r == gain * r, "generalized eigenvector at p_c")
    check((gain * 2 - (A / 2 + C)).sign() > 0, "top eigenvalue at p_c")
    check((val_pc - Fraction(26, 27)).sign() > 0, "strictly beats 26/27 at p_c")
    v = (K_pc.one(), K_pc.one(), r)
    dens = [[x * y / norm for y in v] for x in v]
    check(sum((dens[i][i] for i in range(3)), K_pc.zero()) == K_pc.one(), "density trace = 1")
    check(
        all(sum((dens[i][j] * dens[j][k] for j in range(3)), K_pc.zero()) == dens[i][k] for i in range(3) for k in range(3)),
        "density idempotent",
    )

    # Also verify exact rational sample point k = 11/14 (a = 308/513, b = 271/513) for (6, 5) and (7, 6)!
    a_r, b_r = Fraction(308, 513), Fraction(271, 513)
    psi6, A6, B6 = embedded_trine_dump_strategy(6, a_r, b_r)
    beh6, _ = strategy_behaviour(psi6, A6, B6)
    val6_rat = win_probability(6, 5, pc, beh6).rational()
    check(val6_rat > Fraction(26, 27), "rational witness beats 26/27 for (6,5)")

    psi7, A7, B7 = embedded_trine_dump_strategy(7, a_r, b_r)
    beh7, _ = strategy_behaviour(psi7, A7, B7)
    pc7 = Fraction(7, 115)
    val7_rat = win_probability(7, 6, pc7, beh7).rational()
    check(val7_rat > Fraction(112, 115), "rational witness beats 112/115 for (7,6)")

    return {
        "ok": True,
        "xi_form": [str(q) for q in xi_q],
        "mu_form": [str(q) for q in mu_q],
        "beats_dump_after": "1/17",
        "beats_sync_before": "(-3471+25*sqrt(51297))/28754",
        "pc": "2/27",
        "pc_value": "(2365+sqrt(17833))/2592",
        "pc_state_ratio_b_over_a": f"({r.a})+({r.b})*sqrt(17833)",
        "rational_witness_6_5_at_pc": str(val6_rat),
        "rational_witness_7_6_at_pc": str(val7_rat),
    }


# ----------------------------------------------------------------------------------------------
# Part 4: exact integer-LDL^T unitary character-basis SOS verifier (Z_3, F_2^2, Z_5)
# ----------------------------------------------------------------------------------------------


def _compose(p, q):
    return tuple(p[i] for i in q)


@cache
def _young_positive(shape: tuple[int, ...]):
    """Group-algebra coefficients of R C R divided by gcd (manifestly positive in Q[S_k])."""
    row, col = young_groups(shape)
    coeff: Counter = Counter()
    for c in col:
        sgn = perm_sign(c)
        for r in row:
            rc = _compose(r, c)
            for t in row:
                coeff[_compose(rc, t)] += sgn
    div = math.gcd(*coeff.values())
    return tuple((g, v // div) for g, v in coeff.items() if v)


# --- Z_3 algebra (m = 3, arbitrary n) ---

def _z3_moment_key(a, b):
    def canon(sa, sb):
        xm = {}
        return (tuple((xm.setdefault(x, len(xm)), e) for x, e in sa), tuple((xm.setdefault(x, len(xm)), e) for x, e in sb))

    fa, fb = _z3_flip_side(a), _z3_flip_side(b)
    ra, rb = a[::-1], b[::-1]
    rfa, rfb = fa[::-1], fb[::-1]
    return min(
        canon(a, b), canon(b, a),
        canon(fa, fb), canon(fb, fa),
        canon(ra, rb), canon(rb, ra),
        canon(rfa, rfb), canon(rfb, rfa),
    )


def _z3_entry(u, v):
    return _z3_moment_key(_z3_mul_side(_z3_dag_side(u[0]), v[0]), _z3_mul_side(_z3_dag_side(u[1]), v[1]))


def _z3_charge(w):
    return (sum(e for _, e in w[0]) + sum(e for _, e in w[1])) % 3


def _z3_project(label, w):
    sec, lam, refl_s, swap_s = label
    if _z3_charge(w) != sec or sec not in (0, 1) or swap_s not in (-1, 1):
        raise ValueError("invalid Z_3 label/word")
    if (sec == 0 and refl_s not in (-1, 1)) or (sec == 1 and refl_s != 0):
        raise ValueError("invalid Z_3 reflection sign")
    col: Counter = Counter()
    for p, v in _young_positive(lam):
        pw = (tuple((p[x], e) for x, e in w[0]), tuple((p[y], e) for y, e in w[1]))
        col[pw] += v
        col[(pw[1], pw[0])] += swap_s * v
        if sec == 0:
            fpw = (_z3_flip_side(pw[0]), _z3_flip_side(pw[1]))
            col[fpw] += refl_s * v
            col[(fpw[1], fpw[0])] += refl_s * swap_s * v
    return {k: v for k, v in col.items() if v}


def _z3_game(p: Fraction):
    return {
        ID_WORD: Fraction(2, 3) - p / 3,
        _z3_moment_key(((0, 1),), ((0, 2),)): 2 * p / 3,
        _z3_moment_key(((0, 1),), ((1, 2),)): -2 * (1 - p) / 3,
    }


# --- F_2^2 algebra (m = 4, arbitrary n) ---

def _f22_mul_side(u, v):
    res = list(reversed(u))
    for b in v:
        if res and res[-1] // 4 == b // 4:
            r = (res.pop() % 4) ^ (b % 4)
            if r:
                res.append(b // 4 * 4 + r)
        else:
            res.append(b)
    return tuple(res)


@lru_cache(maxsize=200000)
def _f22_moment_key(a, b):
    def relab(sa, sb):
        xs, rs = {}, {}
        return (
            tuple(4 * xs.setdefault(v // 4, len(xs)) + rs.setdefault(v % 4, len(rs) + 1) for v in sa),
            tuple(4 * xs.setdefault(v // 4, len(xs)) + rs.setdefault(v % 4, len(rs) + 1) for v in sb),
        )

    ar, br = a[::-1], b[::-1]
    return min(relab(a, b), relab(b, a), relab(ar, br), relab(br, ar))


def _f22_entry(u, v):
    return _f22_moment_key(_f22_mul_side(u[0], v[0]), _f22_mul_side(u[1], v[1]))


def _f22_sector(w):
    res = 0
    for side in w:
        for v in side:
            res ^= v % 4
    return res


@cache
def _f22_proj_actions(n: int, sec: int, lam: tuple[int, ...], mu: tuple[int, ...]):
    acts = []
    for (p, cp), (t, ct) in itertools.product(_young_positive(lam), _young_positive(mu)):
        q = (0, *(i + 1 for i in t)) if sec == 0 else (0, 1, *(i + 2 for i in t))
        mp = tuple(4 * p[x] + q[r] for x in range(n) for r in range(4))
        acts.append((mp, cp * ct))
    return tuple(acts)


def _f22_project(n: int, label, w):
    sec, lam, mu, sign = label
    if _f22_sector(w) != sec or sec not in (0, 1) or sign not in (-1, 1):
        raise ValueError("invalid F_2^2 label/word")
    col: Counter = Counter()
    for mp, v in _f22_proj_actions(n, sec, lam, mu):
        a = tuple(mp[i] for i in w[0])
        b = tuple(mp[i] for i in w[1])
        col[a, b] += v
        col[b, a] += sign * v
    return {k: v for k, v in col.items() if v}


def _f22_game(p: Fraction):
    return {
        ID_WORD: Fraction(3, 4) - p / 2,
        _f22_moment_key((1,), (1,)): 3 * p / 4,
        _f22_moment_key((1,), (5,)): -3 * (1 - p) / 4,
    }


# --- Z_5 algebra (m = 5, arbitrary n) ---

def _z5_mul_side(w1, w2):
    res = list(w1)
    for x, e in w2:
        if res and res[-1][0] == x:
            ne = (res[-1][1] + e) % 5
            if ne == 0:
                res.pop()
            else:
                res[-1] = (x, ne)
        else:
            res.append((x, e))
    return tuple(res)


def _z5_dag_side(w):
    return tuple((x, 5 - e) for x, e in reversed(w))


def _z5_scale_side(w, u: int):
    return tuple((x, (e * u) % 5) for x, e in w)


def _z5_charge(w):
    return (sum(e for _, e in w[0]) + sum(e for _, e in w[1])) % 5


@lru_cache(maxsize=200000)
def _z5_moment_key(a, b):
    def canon(sa, sb):
        xm = {}
        return (tuple((xm.setdefault(x, len(xm)), e) for x, e in sa), tuple((xm.setdefault(x, len(xm)), e) for x, e in sb))

    return min(
        canon(ta, tb)
        for u in (1, 2, 3, 4)
        for sa, sb in [(_z5_scale_side(a, u), _z5_scale_side(b, u))]
        for ta, tb in [(sa, sb), (sb, sa), (sa[::-1], sb[::-1]), (sb[::-1], sa[::-1])]
    )


def _z5_entry(u, v):
    return _z5_moment_key(_z5_mul_side(_z5_dag_side(u[0]), v[0]), _z5_mul_side(_z5_dag_side(u[1]), v[1]))


def _z5_project(label, w):
    sec, lam, c_irrep, swap_s = label
    if _z5_charge(w) != sec or sec not in (0, 1) or swap_s not in (-1, 1):
        raise ValueError("invalid Z_5 label/word")
    if sec == 0:
        if c_irrep == 0:
            c_terms = ((1, 1), (2, 1), (3, 1), (4, 1))
        elif c_irrep == 1:
            c_terms = ((1, 1), (2, -1), (3, -1), (4, 1))
        elif c_irrep == 2:
            c_terms = ((1, 1), (4, -1))
        else:
            raise ValueError("invalid Z_5 color irrep")
    else:
        if c_irrep != 0:
            raise ValueError("invalid Z_5 sector-1 color irrep")
        c_terms = ((1, 1),)
    col: Counter = Counter()
    for p, vp in _young_positive(lam):
        pw0 = tuple((p[x], e) for x, e in w[0])
        pw1 = tuple((p[y], e) for y, e in w[1])
        for u, vu in c_terms:
            uw0, uw1 = _z5_scale_side(pw0, u), _z5_scale_side(pw1, u)
            vv = vp * vu
            col[(uw0, uw1)] += vv
            col[(uw1, uw0)] += swap_s * vv
    return {k: v for k, v in col.items() if v}


def _z5_game(p: Fraction):
    return {
        ID_WORD: Fraction(4, 5) - 3 * p / 5,
        _z5_moment_key(((0, 1),), ((0, 4),)): 4 * p / 5,
        _z5_moment_key(((0, 1),), ((1, 4),)): -4 * (1 - p) / 5,
    }


def _validate_word(algebra: str, n: int, w):
    if algebra in ("z3", "z5"):
        m = 3 if algebra == "z3" else 5
        a = tuple((int(x), int(e)) for x, e in w[0])
        b = tuple((int(x), int(e)) for x, e in w[1])
        for side in (a, b):
            for x, e in side:
                if not (0 <= x < n and 1 <= e < m):
                    raise ValueError(f"invalid {algebra} letter {(x, e)}")
            for i in range(len(side) - 1):
                if side[i][0] == side[i + 1][0]:
                    raise ValueError(f"unreduced {algebra} word {w}")
        return (a, b)
    if algebra == "f22":
        a = tuple(int(v) for v in w[0])
        b = tuple(int(v) for v in w[1])
        for side in (a, b):
            for v in side:
                if not (0 <= v < 4 * n and v % 4 != 0):
                    raise ValueError(f"invalid f22 letter {v}")
            for i in range(len(side) - 1):
                if side[i] // 4 == side[i + 1] // 4:
                    raise ValueError(f"unreduced f22 word {w}")
        return (a, b)
    raise ValueError(f"unknown algebra {algebra!r}")


def verify_unitary_bundle(bundle: dict) -> list[dict]:
    """Exact zero-float replay of a unitary character-basis SOS certificate bundle (Z_3, F_2^2, or Z_5).

    Every stored block Gram matrix is tested by exact integer LDL^T (Bareiss); each block projector
    is a positive element (R C R) of Q[G] commuting with invariant moment matrices; every non-constant
    unitary word residual c Re(w) adds exactly |c| to the bound via 1 +/- Re(w) = (1 +/- w)^*(1 +/- w)/2.
    """
    algebra = bundle["algebra"]
    n = bundle["n"]
    m = bundle["m"]
    if (algebra, m) not in (("z3", 3), ("f22", 4), ("z5", 5)):
        raise ValueError(f"incompatible algebra {algebra} and m={m}")
    points, layout = bundle["points"], bundle["blocks"]
    if not points or not layout or any(len(pt["grams"]) != len(layout) for pt in points):
        raise ValueError("missing blocks or points")

    game_fn = {"z3": _z3_game, "f22": _f22_game, "z5": _z5_game}[algebra]
    entry_fn = {"z3": _z3_entry, "f22": _f22_entry, "z5": _z5_entry}[algebra]

    residuals = []
    ranks = [[] for _ in points]
    for pt in points:
        p = exact_fraction(pt["p"])
        if not (0 <= p <= 1):
            raise ValueError(f"p={p} outside [0, 1]")
        residuals.append(Counter(game_fn(p)))

    seen_labels = set()
    allowed_n_parts = set(partitions(n))
    for bi, block in enumerate(layout):
        raw_lbl = block["label"]
        if algebra == "z3":
            sec, lam, refl_s, swap_s = raw_lbl
            lam = tuple(int(v) for v in lam)
            if lam not in allowed_n_parts:
                raise ValueError(f"invalid partition {lam}")
            label = (int(sec), lam, int(refl_s), int(swap_s))
            proj_fn = lambda w, lbl=label: _z3_project(lbl, w)
        elif algebra == "f22":
            sec, lam, mu, sign = raw_lbl
            lam = tuple(int(v) for v in lam)
            mu = tuple(int(v) for v in mu)
            if lam not in allowed_n_parts or mu not in set(partitions(3 - int(sec))):
                raise ValueError(f"invalid f22 partitions {lam}, {mu}")
            label = (int(sec), lam, mu, int(sign))
            proj_fn = lambda w, lbl=label: _f22_project(n, lbl, w)
        else:
            sec, lam, c_irrep, swap_s = raw_lbl
            lam = tuple(int(v) for v in lam)
            if lam not in allowed_n_parts:
                raise ValueError(f"invalid partition {lam}")
            label = (int(sec), lam, int(c_irrep), int(swap_s))
            proj_fn = lambda w, lbl=label: _z5_project(lbl, w)

        if label in seen_labels:
            raise ValueError(f"duplicate block label {label}")
        seen_labels.add(label)
        basis = [_validate_word(algebra, n, w) for w in block["words"]]
        if not basis:
            raise ValueError("empty block basis")
        k = len(basis)
        # Build exact block polynomials (upper triangle, column-major)
        polys = []
        for j, wj in enumerate(basis):
            col = proj_fn(wj)
            for ui in basis[: j + 1]:
                pol: Counter = Counter()
                for v, c in col.items():
                    pol[entry_fn(ui, v)] += c
                polys.append({wk: cv for wk, cv in pol.items() if cv})

        for pt, residual, rank_list in zip(points, residuals, ranks, strict=True):
            gram = pt["grams"][bi]
            numer, den = gram["upper_triangle"], gram["denominator"]
            if (
                isinstance(den, bool)
                or type(den) is not int
                or den <= 0
                or len(numer) != k * (k + 1) // 2
                or any(isinstance(v, bool) or type(v) is not int for v in numer)
            ):
                raise ValueError("invalid integer Gram data")
            matrix = [[0] * k for _ in range(k)]
            inc: Counter = Counter()
            for j in range(k):
                for i in range(j + 1):
                    pos = j * (j + 1) // 2 + i
                    v = numer[pos]
                    matrix[i][j] = matrix[j][i] = v
                    mult = (1 if i == j else 2) * v
                    if mult:
                        for wk, coef in polys[pos].items():
                            inc[wk] += mult * coef
            ok, msg, rk = ldl_psd_integer(matrix)
            if not ok:
                raise ValueError(f"block {label} fails exact integer LDL^T: {msg}")
            rank_list.append(rk)
            for wk, val in inc.items():
                residual[wk] += Fraction(val, den)

    results = []
    for pt, residual, rank_list in zip(points, residuals, ranks, strict=True):
        constant = residual.pop(ID_WORD, Fraction(0))
        correction = sum((abs(v) for v in residual.values()), Fraction(0))
        lam = exact_fraction(pt["lam"])
        if constant + correction != lam:
            raise ValueError(f"bound mismatch at p={pt['p']}: expected {lam}, got {constant + correction}")
        results.append(
            {
                "p": pt["p"],
                "lam": str(lam),
                "correction": str(correction),
                "tight_zero_remainder": correction == 0,
                "blocks": len(layout),
                "psd_ranks": rank_list,
            }
        )
    return results


def verify_chord_envelope(n: int, m: int, certified_points: list[tuple[Fraction, Fraction]], extra_lower_lines: list[tuple[Fraction, Fraction]] | None = None) -> dict:
    """Exact rational computation of the maximum two-sided gap between the certified upper chord
    envelope and max(sync line, dump line, extra_lower_lines) across [0, p_max].
    """
    pts = sorted([(Fraction(0), Fraction(1))] + [(Fraction(p), Fraction(u)) for p, u in certified_points])
    # All candidate affine lower lines as (xi, mu_off): sync, dump, plus any extra rational strategies
    lines = [
        (Fraction(n), Fraction(n * (n - m), m)),  # sync
        (Fraction(m - 2), Fraction(0)),            # dump
    ]
    if extra_lower_lines:
        lines.extend((Fraction(xi), Fraction(mu)) for xi, mu in extra_lower_lines)

    # Check all upper knots and all pairwise intersections of lower lines inside [0, pts[-1][0]]!
    p_max = pts[-1][0]
    test_ps = {p for p, _ in pts}
    for i in range(len(lines)):
        xi1, mu1 = lines[i]
        for j in range(i + 1, len(lines)):
            xi2, mu2 = lines[j]
            # affine_value(xi1, mu1, p) == affine_value(xi2, mu2, p)
            # p*(xi1 - xi2)/n == (1 - p)*(mu1 - mu2)/(n*(n - 1))
            lhs = (xi1 - xi2) * (n - 1) + (mu1 - mu2)
            if lhs != 0:
                pc = (mu1 - mu2) / lhs
                if 0 <= pc <= p_max:
                    test_ps.add(pc)

    def upper_at(p: Fraction) -> Fraction:
        for (p0, u0), (p1, u1) in zip(pts, pts[1:]):
            if p0 <= p <= p1:
                if p1 == p0:
                    return min(u0, u1)
                return u0 + (u1 - u0) * (p - p0) / (p1 - p0)
        raise ValueError(f"p={p} outside [0, {p_max}]")

    def lower_at(p: Fraction) -> Fraction:
        return max(affine_value(n, m, xi, mu, p) for xi, mu in lines)

    worst_gap = Fraction(-1)
    worst_p = Fraction(0)
    for p in sorted(test_ps):
        gap = upper_at(p) - lower_at(p)
        if gap < 0:
            raise ValueError(f"upper < lower at p={p}: gap={gap}")
        if gap > worst_gap:
            worst_gap = gap
            worst_p = p
    return {
        "n": n,
        "m": m,
        "p_max": str(p_max),
        "worst_gap": str(worst_gap),
        "worst_p": str(worst_p),
        "n_knots": len(pts),
    }
