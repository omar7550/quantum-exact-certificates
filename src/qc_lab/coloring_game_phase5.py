"""Zero-float exact verification engine for Complete-Graph Colouring Game Phase 5.

Implements pure-Python (zero external dependencies, zero floating-point arithmetic)
verification of:
  1A. Universal All-n m = 4 F_2^2 Exact Symbolic SOS Theorem:
      - Exact rational constant synchronous-boundary certificate at c_4 = 379/2500
        giving p_sharp(n, 4) = (379n - 1250) / (1629n - 2500) < p_th(n, 4) for all n >= 5
        (and synchronous optimality for all n >= 4).
      - Exact symbolic Q[c][n] upper-curve certificate on c in [3/50, 19/125] certified
        via exact symbolic Q(c) LDL^T and exact Sturm root counting for all n >= 2.
  1B. Universal All-(n, m) Exact Symbolic Q(m)[n] S_n x S_m Projector SOS Theorem:
      - Exact symbolic Q(m)[n] certificate across all n >= m and all m in {4, ..., 13}
        at c_univ(m) = (m + 13) / (26 m), certified via exact symbolic Q(m) LDL^T and
        exact Sturm root counting, strictly slashing Bolduc-Jennings Thm 4.4.6 for every
        m in {4, ..., 12} and every n > m (and matching at m = 13).
  2.  Exact KRS Phase Transitions & Zero-Float Finite-d Quantum Strategies:
      - Exact phase-transition threshold n_KRS(m) = floor((2m + 1 + sqrt(8m + 1)) / 2) + 1.
      - Explicit zero-float strategy families: Paley skew-orthogonal simplex (m = 4, pure Q),
        Quaternion 5-simplex (m in {3, 4, 5, 6}, Q(sqrt(5))), and Octonion 9-simplex
        (m in {3, ..., 10}, pure Q), including the exact zero-gap hit at (8, 4), p_c = 4/25.
  3.  Exact Zero-Remainder Integer-LDL^T Unitary Character-Basis SOS Bundles for
      (7, 4) F_2^2, (7, 5) Z_5, (7, 6) Z_6, and bonus (6, 3) Z_3, using exact positive
      R C R factorized Young projectors and fraction-free Bareiss LDL^T.
"""

from __future__ import annotations

import itertools
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from qc_lab.coloring_game import (
    affine_value,
    ldl_psd,
    ldl_psd_integer,
    synchronous_quantum_value,
    threshold_p,
)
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

# ==============================================================================================
# Guardrails & exact parsing helpers
# ==============================================================================================


def reject_floats(obj, path: str = "root") -> None:
    """Recursively reject any float values in a certificate payload."""
    if isinstance(obj, float):
        raise ValueError(f"float value forbidden in exact certificate at {path}: {obj!r}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            reject_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            reject_floats(v, f"{path}[{i}]")


def parse_fraction(val) -> Fraction:
    """Parse an exact int/str/Fraction into a Fraction, rejecting floats and bools."""
    if isinstance(val, bool) or isinstance(val, float):
        raise ValueError(f"expected exact rational, got {type(val).__name__}: {val!r}")
    if isinstance(val, Fraction):
        return val
    if isinstance(val, (int, str)):
        return Fraction(val)
    raise ValueError(f"cannot parse exact rational from {type(val).__name__}: {val!r}")


def load_exact_json(path: str | Path) -> dict:
    """Load a JSON file and reject any floating-point numbers."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    reject_floats(data, str(path))
    return data


# ==============================================================================================
# Exact univariate Q[x] polynomials, Q(x) rational functions, and Sturm root counting
# ==============================================================================================


def qpoly_trim(cs) -> tuple[Fraction, ...]:
    out = [Fraction(v) for v in cs]
    while out and out[-1] == 0:
        out.pop()
    return tuple(out)


def qpoly_add(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    m = max(len(a), len(b))
    return qpoly_trim(
        (a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0))
        for i in range(m)
    )


def qpoly_sub(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    m = max(len(a), len(b))
    return qpoly_trim(
        (a[i] if i < len(a) else Fraction(0)) - (b[i] if i < len(b) else Fraction(0))
        for i in range(m)
    )


def qpoly_mul(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    if not a or not b:
        return ()
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, av in enumerate(a):
        if av:
            for j, bv in enumerate(b):
                if bv:
                    r[i + j] += av * bv
    return qpoly_trim(r)


def qpoly_divmod(
    a: tuple[Fraction, ...], b: tuple[Fraction, ...]
) -> tuple[tuple[Fraction, ...], tuple[Fraction, ...]]:
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    rem = list(a)
    db = len(b) - 1
    lb = b[-1]
    if len(rem) - 1 < db:
        return (), a
    q = [Fraction(0)] * (len(rem) - db)
    for sh in range(len(rem) - 1 - db, -1, -1):
        cf = rem[sh + db] / lb
        q[sh] = cf
        if cf:
            for j in range(db + 1):
                rem[sh + j] -= cf * b[j]
    return qpoly_trim(q), qpoly_trim(rem)


def qpoly_monic(a: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    if not a:
        return ()
    inv = Fraction(1) / a[-1]
    return tuple(v * inv for v in a)


def qpoly_gcd(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    while b:
        a, b = b, qpoly_divmod(a, b)[1]
    return qpoly_monic(a)


def qpoly_deriv(a: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
    if len(a) <= 1:
        return ()
    return qpoly_trim(a[i] * i for i in range(1, len(a)))


def qpoly_eval(a: tuple[Fraction, ...], x: Fraction) -> Fraction:
    r = Fraction(0)
    for v in reversed(a):
        r = r * x + v
    return r


def sturm_roots_closed(p: tuple[Fraction, ...], a: Fraction, b: Fraction) -> int:
    """Exact count of distinct real roots of polynomial p in the closed interval [a, b]."""
    if a > b:
        raise ValueError("invalid interval [a, b] with a > b")
    if not p:
        raise ValueError("zero polynomial has infinitely many roots")
    if len(p) <= 1:
        return 0
    s0 = qpoly_monic(qpoly_divmod(p, qpoly_gcd(p, qpoly_deriv(p)))[0])
    ex = 0
    if qpoly_eval(s0, a) == 0:
        ex += 1
        s0 = qpoly_divmod(s0, (-a, Fraction(1)))[0]
    if a != b and qpoly_eval(s0, b) == 0:
        ex += 1
        s0 = qpoly_divmod(s0, (-b, Fraction(1)))[0]
    if len(s0) <= 1 or a == b:
        return ex
    seq = [s0, qpoly_deriv(s0)]
    while len(seq[-1]) > 1:
        rem = qpoly_divmod(seq[-2], seq[-1])[1]
        if not rem:
            break
        seq.append(tuple(-v for v in rem))

    def variations(x: Fraction) -> int:
        signs = []
        for f in seq:
            v = qpoly_eval(f, x)
            if v > 0:
                signs.append(1)
            elif v < 0:
                signs.append(-1)
        return sum(1 for u, v in zip(signs, signs[1:]) if u != v)

    return ex + (variations(a) - variations(b))


class RatQ:
    """Exact element of the rational function field Q(t)."""

    __slots__ = ("num", "den")

    def __init__(self, num: tuple[Fraction, ...], den: tuple[Fraction, ...] = (Fraction(1),)):
        num = qpoly_trim(num)
        den = qpoly_trim(den)
        if not den:
            raise ZeroDivisionError("RatQ denominator is zero")
        if not num:
            self.num = ()
            self.den = (Fraction(1),)
            return
        g = qpoly_gcd(num, den)
        if len(g) > 1:
            num = qpoly_divmod(num, g)[0]
            den = qpoly_divmod(den, g)[0]
        inv = Fraction(1) / den[-1]
        self.num = tuple(v * inv for v in num)
        self.den = tuple(v * inv for v in den)

    @classmethod
    def zero(cls) -> RatQ:
        return cls(())

    @classmethod
    def from_poly(cls, p: tuple[Fraction, ...]) -> RatQ:
        return cls(p, (Fraction(1),))

    @classmethod
    def from_int_poly(cls, p: tuple[int, ...]) -> RatQ:
        return cls(tuple(Fraction(v) for v in p), (Fraction(1),))

    @classmethod
    def from_dict(cls, d: dict) -> RatQ:
        num = tuple(parse_fraction(v) for v in d["num"])
        den = tuple(parse_fraction(v) for v in d["den"])
        return cls(num, den)

    def is_zero(self) -> bool:
        return not self.num

    def eval(self, x: Fraction) -> Fraction:
        dv = qpoly_eval(self.den, x)
        if dv == 0:
            raise ZeroDivisionError(f"pole of RatQ at x={x}")
        return qpoly_eval(self.num, x) / dv

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, RatQ):
            return False
        return self.num == other.num and self.den == other.den

    def __add__(self, o: RatQ) -> RatQ:
        if self.is_zero():
            return o
        if o.is_zero():
            return self
        return RatQ(
            qpoly_add(qpoly_mul(self.num, o.den), qpoly_mul(o.num, self.den)),
            qpoly_mul(self.den, o.den),
        )

    def __sub__(self, o: RatQ) -> RatQ:
        if o.is_zero():
            return self
        return RatQ(
            qpoly_sub(qpoly_mul(self.num, o.den), qpoly_mul(o.num, self.den)),
            qpoly_mul(self.den, o.den),
        )

    def __mul__(self, o: RatQ) -> RatQ:
        if self.is_zero() or o.is_zero():
            return RatQ.zero()
        return RatQ(qpoly_mul(self.num, o.num), qpoly_mul(self.den, o.den))

    def __truediv__(self, o: RatQ) -> RatQ:
        if o.is_zero():
            raise ZeroDivisionError("RatQ division by zero")
        if self.is_zero():
            return RatQ.zero()
        return RatQ(qpoly_mul(self.num, o.den), qpoly_mul(self.den, o.num))


def ldl_symbolic_ratq(matrix: list[list[RatQ]]) -> tuple[bool, str, list[RatQ]]:
    """Exact symmetric pivoted LDL^T over Q(t).

    Returns (ok, msg, pivots). Fails if non-symmetric or if a zero diagonal block
    has a nonzero off-diagonal entry (indefinite).
    """
    n = len(matrix)
    work = [list(row) for row in matrix]
    for i in range(n):
        for j in range(i + 1, n):
            if work[i][j] != work[j][i]:
                return False, f"not symmetric at ({i},{j})", []
    pivots: list[RatQ] = []
    for k in range(n):
        p_idx = next((idx for idx in range(k, n) if not work[idx][idx].is_zero()), None)
        if p_idx is None:
            for i in range(k, n):
                for j in range(k, n):
                    if not work[i][j].is_zero():
                        return False, f"zero diagonal with nonzero entry ({i},{j}) at step {k}", pivots
            return True, f"rank {len(pivots)} of {n}", pivots
        if p_idx != k:
            work[k], work[p_idx] = work[p_idx], work[k]
            for row in work:
                row[k], row[p_idx] = row[p_idx], row[k]
        d = work[k][k]
        pivots.append(d)
        for i in range(k + 1, n):
            f = work[i][k] / d
            if f.is_zero():
                continue
            for j in range(k + 1, n):
                if not work[k][j].is_zero():
                    work[i][j] = work[i][j] - f * work[k][j]
    return True, f"rank {len(pivots)} of {n}", pivots


# ==============================================================================================
# Integer univariate Z[n] and bivariate Z[n, m] polynomial helpers
# ==============================================================================================


def zpoly_trim(cs) -> tuple[int, ...]:
    out = [int(v) for v in cs]
    while out and out[-1] == 0:
        out.pop()
    return tuple(out)


def zpoly_add(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    k = max(len(a), len(b))
    return zpoly_trim((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(k))


def zpoly_sub(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    k = max(len(a), len(b))
    return zpoly_trim((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(k))


def zpoly_neg(a: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(-v for v in a)


def zpoly_scale(a: tuple[int, ...], c: int) -> tuple[int, ...]:
    if not a or c == 0:
        return ()
    return tuple(v * c for v in a)


def zpoly_shift(a: tuple[int, ...], k: int) -> tuple[int, ...]:
    if not a or k == 0:
        return a
    return (0,) * k + a


def zpoly_mul(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    if not a or not b:
        return ()
    r = [0] * (len(a) + len(b) - 1)
    for i, av in enumerate(a):
        if av:
            for j, bv in enumerate(b):
                if bv:
                    r[i + j] += av * bv
    return zpoly_trim(r)


def falling_fact_z(k: int) -> tuple[int, ...]:
    res = [1]
    for i in range(k):
        nxt = [0] * (len(res) + 1)
        for d, cf in enumerate(res):
            nxt[d + 1] += cf
            nxt[d] -= cf * i
        res = nxt
    return tuple(res)


def zpoly_div_exact_monic(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    db = len(b) - 1
    if len(a) - 1 < db:
        if a:
            raise ArithmeticError(f"non-zero remainder {a}")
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
        raise ArithmeticError(f"non-zero remainder {rem}")
    return zpoly_trim(q)


def _set_partitions(k: int):
    if k == 0:
        yield ((), 0)
        return
    for ass, nb in _set_partitions(k - 1):
        for b in range(nb):
            yield (ass + (b,), nb)
        yield (ass + (nb,), nb + 1)


def pnm_add(a: dict[int, tuple[int, ...]], b: dict[int, tuple[int, ...]]) -> dict[int, tuple[int, ...]]:
    out = dict(a)
    for dn, pm in b.items():
        v = zpoly_add(out.get(dn, ()), pm)
        if v:
            out[dn] = v
        elif dn in out:
            del out[dn]
    return out


def pnm_sub(a: dict[int, tuple[int, ...]], b: dict[int, tuple[int, ...]]) -> dict[int, tuple[int, ...]]:
    out = dict(a)
    for dn, pm in b.items():
        v = zpoly_sub(out.get(dn, ()), pm)
        if v:
            out[dn] = v
        elif dn in out:
            del out[dn]
    return out


def pnm_mul_pm(a: dict[int, tuple[int, ...]], pm: tuple[int, ...]) -> dict[int, tuple[int, ...]]:
    if not a or not pm:
        return {}
    out = {}
    for dn, v in a.items():
        nv = zpoly_mul(v, pm)
        if nv:
            out[dn] = nv
    return out


def pnm_shift_n(a: dict[int, tuple[int, ...]], sh: int) -> dict[int, tuple[int, ...]]:
    return {dn + sh: pm for dn, pm in a.items()} if sh else dict(a)


def pnm_div_exact_monic_n(
    a: dict[int, tuple[int, ...]], b_n: tuple[int, ...]
) -> dict[int, tuple[int, ...]]:
    if not a:
        return {}
    max_dn = max(a)
    db = len(b_n) - 1
    if max_dn < db:
        raise ArithmeticError("non-zero rem")
    rem = dict(a)
    q: dict[int, tuple[int, ...]] = {}
    for sh in range(max_dn - db, -1, -1):
        coef = rem.get(sh + db, ())
        if coef:
            q[sh] = coef
            for j, bj in enumerate(b_n):
                if bj:
                    nv = zpoly_sub(rem.get(sh + j, ()), zpoly_scale(coef, bj))
                    if nv:
                        rem[sh + j] = nv
                    elif (sh + j) in rem:
                        del rem[sh + j]
    if rem:
        raise ArithmeticError(f"non-zero rem {rem}")
    return q


# ==============================================================================================
# Exact game values, curves, and phase-transition formulas
# ==============================================================================================


def dumping_value(n: int, m: int, p) -> Fraction:
    """Deterministic (m - 2)-color dumping bound D_{n, m}(p) = 1 - ((n - m + 2) / n) * p."""
    p = parse_fraction(p)
    return 1 - Fraction(n - m + 2, n) * p


def crossing_p(n: int, m: int) -> Fraction:
    """Unique p_c(n, m) where S_{n, m}(p) = D_{n, m}(p)."""
    return Fraction(n * (n - m), m * (n - 1) * (n - m + 2) + n * (n - m))


def parabola_value(n: int, m: int, p) -> Fraction:
    """Exact (m - 2)-color-shared KRS parabola envelope P_{n, m}(p)."""
    p = parse_fraction(p)
    u = (1 + (n - 2) * p) / (2 * (1 - p))
    return 1 - p + (1 - p) * (m - 2) * u * u / (n * (n - 1))


def parabola_tangency_p(n: int, alpha: Fraction) -> Fraction:
    """Unique p where an (m - 2)-color-shared KRS strategy with sum_x Q_x^a = alpha*Pi hits P_{n,m}(p) with zero gap."""
    alpha = parse_fraction(alpha)
    return (2 * alpha - 1) / (n - 2 + 2 * alpha)


def p_of_nc(n: int, c) -> Fraction:
    """Map c = (1 + (n - 2)p) / (2n(1 - p)) to p = (2cn - 1) / ((2c + 1)n - 2)."""
    c = parse_fraction(c)
    return (2 * c * n - 1) / ((2 * c + 1) * n - 2)


def c_of_np(n: int, p) -> Fraction:
    """Map p in [0, 1) to c = (1 + (n - 2)p) / (2n(1 - p))."""
    p = parse_fraction(p)
    return (1 + (n - 2) * p) / (2 * n * (1 - p))


def m4_sharp_threshold(n: int, c4: Fraction = Fraction(379, 2500)) -> Fraction:
    """Certified universal all-n m = 4 synchronous optimality threshold p_sharp(n, 4)."""
    return p_of_nc(n, c4)


def m4_curve_value(n: int, p, alpha_coeffs: tuple[Fraction, ...]) -> Fraction:
    """Certified universal all-n (n >= 2) m = 4 upper curve U_{n,4}(p) from alpha_4(c)."""
    if n < 2:
        raise ValueError(f"complete-graph colouring game requires n >= 2, got n={n}")
    p = parse_fraction(p)
    c = c_of_np(n, p)
    alpha = qpoly_eval(alpha_coeffs, c)
    return Fraction(3 - 2 * p, 4) + (1 - p) * n * alpha / (4 * (n - 1))


def all_nm_c_univ(m: int) -> Fraction:
    """Universal all-(n, m) symbolic threshold parameter c_univ(m) = (m + 13) / (26 m)."""
    return Fraction(m + 13, 26 * m)


def all_nm_threshold(n: int, m: int) -> Fraction:
    """Certified universal all-(n, m) synchronous optimality threshold p_univ(n, m)."""
    return p_of_nc(n, all_nm_c_univ(m))


def krs_critical_t(n: int, m: int) -> Fraction:
    """Dimensionless KRS ratio t_c(n, m) = (n - 1) p_c / (1 - p_c) = n(n - m) / (m(n - m + 2))."""
    return Fraction(n * (n - m), m * (n - m + 2))


def krs_phase_transition_n(m: int) -> int:
    """Smallest integer n > m where t_c(n, m) > n / (n - 1) (exact KRS failure of max(S, D)).

    Algebraically: t_c(n, m) > n / (n - 1)  <=>  n^2 - (2m + 1)n + m(m - 1) > 0
    <=>  n > (2m + 1 + sqrt(8m + 1)) / 2, computed exactly via integer square root.
    """
    if m < 3:
        raise ValueError("m must be >= 3")
    s = math.isqrt(8 * m + 1)
    # Exact floor((2m + 1 + sqrt(8m + 1)) / 2) + 1:
    # Since s = floor(sqrt(8m + 1)), floor((2m + 1 + sqrt(8m + 1))/2) = (2m + 1 + s) // 2.
    return (2 * m + 1 + s) // 2 + 1


# ==============================================================================================
# PART 1A: Universal All-n m = 4 F_2^2 Exact Symbolic SOS Theorem
# ==============================================================================================


def _f22_mul_side_sym(w1, w2):
    res = list(w1)
    for x, g in w2:
        if g == 0:
            continue
        if res and res[-1][0] == x:
            ng = res[-1][1] ^ g
            if ng == 0:
                res.pop()
            else:
                res[-1] = (x, ng)
        else:
            res.append((x, g))
    return tuple(res)


def _f22_sn_key(a, b):
    xm: dict[int, int] = {}
    return (
        tuple((xm.setdefault(x, len(xm)), g) for x, g in a),
        tuple((xm.setdefault(x, len(xm)), g) for x, g in b),
    )


def _f22_orbit_rep_and_size(k):
    a, b = k
    imgs = set()
    for s3 in itertools.permutations((1, 2, 3)):
        cmap = (0, s3[0], s3[1], s3[2])
        for sa, sb in ((a, b), (b, a)):
            for ra, rb in ((sa, sb), (sa[::-1], sb[::-1])):
                xm: dict[int, int] = {}
                ca = tuple((xm.setdefault(x, len(xm)), cmap[g]) for x, g in ra)
                cb = tuple((xm.setdefault(x, len(xm)), cmap[g]) for x, g in rb)
                imgs.add((ca, cb))
    return min(imgs), len(imgs)


def _expand_f22_prod(tL, tR, n_shared: int, n_extra_L: int, n_extra_R: int):
    tot_vars = n_shared + n_extra_L + n_extra_R
    dl = [(c, tuple(reversed(a)), tuple(reversed(b))) for c, a, b in tL]

    def remap_r(w):
        return tuple((v + n_extra_L if v >= n_shared else v, g) for v, g in w)

    rr = [(c, remap_r(a), remap_r(b)) for c, a, b in tR]
    orbit_sum: dict[tuple, tuple[int, ...]] = {}
    for assign, nblocks in _set_partitions(tot_vars):
        ff = falling_fact_z(nblocks)
        dl_a = [
            (
                c,
                _f22_mul_side_sym((), tuple((assign[v], g) for v, g in a)),
                _f22_mul_side_sym((), tuple((assign[v], g) for v, g in b)),
            )
            for c, a, b in dl
        ]
        rr_a = [
            (
                c,
                _f22_mul_side_sym((), tuple((assign[v], g) for v, g in a)),
                _f22_mul_side_sym((), tuple((assign[v], g) for v, g in b)),
            )
            for c, a, b in rr
        ]
        for c1, a1, b1 in dl_a:
            for c2, a2, b2 in rr_a:
                k = _f22_sn_key(_f22_mul_side_sym(a1, a2), _f22_mul_side_sym(b1, b2))
                orbit_sum[k] = zpoly_add(orbit_sum.get(k, ()), zpoly_scale(ff, c1 * c2))
    out = {}
    for k, val in orbit_sum.items():
        if not val:
            continue
        used_x = {x for x, _ in k[0]} | {y for y, _ in k[1]}
        out[k] = zpoly_div_exact_monic(val, falling_fact_z(len(used_x)))
    return out


def _sym_swap_terms(terms, sw: int):
    out: dict[tuple, int] = defaultdict(int)
    for c, a, b in terms:
        out[(a, b)] += c
        out[(b, a)] += sw * c
    return [(c, a, b) for (a, b), c in out.items() if c != 0]


def _sym_s3_triv(terms):
    out: dict[tuple, int] = defaultdict(int)
    for s3 in itertools.permutations((1, 2, 3)):
        cmap = (0, s3[0], s3[1], s3[2])
        for c, a, b in terms:
            out[(tuple((x, cmap[g]) for x, g in a), tuple((x, cmap[g]) for x, g in b))] += c
    vals = [abs(v) for v in out.values() if v]
    if not vals:
        return []
    g = math.gcd(*vals)
    return [(v // g, a, b) for (a, b), v in out.items() if v != 0]


def _sym_s3_std(terms):
    out: dict[tuple, int] = defaultdict(int)
    for s3 in itertools.permutations((1, 2, 3)):
        w = 2 if s3[0] == 1 else -1
        cmap = (0, s3[0], s3[1], s3[2])
        for c, a, b in terms:
            out[(tuple((x, cmap[g]) for x, g in a), tuple((x, cmap[g]) for x, g in b))] += c * w
    vals = [abs(v) for v in out.values() if v]
    if not vals:
        return []
    g = math.gcd(*vals)
    return [(v // g, a, b) for (a, b), v in out.items() if v != 0]


def _sym_z2_23(terms, s23: int):
    out: dict[tuple, int] = defaultdict(int)
    cmap = (0, 1, 3, 2)
    for c, a, b in terms:
        out[(a, b)] += c
        out[(tuple((x, cmap[g]) for x, g in a), tuple((x, cmap[g]) for x, g in b))] += s23 * c
    vals = [abs(v) for v in out.values() if v]
    if not vals:
        return []
    g = math.gcd(*vals)
    return [(v // g, a, b) for (a, b), v in out.items() if v != 0]


def _dedup_ops(ops):
    seen = set()
    out = []
    for ev, terms in ops:
        st = sorted((a, b, c) for c, a, b in terms)
        if not st:
            continue
        sgn = 1 if st[0][2] > 0 else -1
        key = (ev, tuple((a, b, sgn * c) for a, b, c in st))
        if key not in seen:
            seen.add(key)
            out.append((ev, terms))
    return out


def _build_f22_block_mat(ops, is_std: bool):
    k = len(ops)
    M = [[None] * k for _ in range(k)]
    for i in range(k):
        evi, ti = ops[i]
        for j in range(k):
            evj, tj = ops[j]
            if not is_std:
                M[i][j] = _expand_f22_prod(ti, tj, 0, evi, evj)
            else:
                d1 = _expand_f22_prod(ti, tj, 1, evi, evj)
                d2 = _expand_f22_prod(ti, tj, 0, evi + 1, evj + 1)
                d = {}
                for kk in set(d1) | set(d2):
                    v = zpoly_sub(zpoly_shift(d1.get(kk, ()), 1), d2.get(kk, ()))
                    if v:
                        d[kk] = v
                M[i][j] = d
    # Symmetrize over S_3 x swap x rev:
    out = [[None] * k for _ in range(k)]
    for i in range(k):
        for j in range(k):
            d: dict[tuple, tuple[int, ...]] = {}
            for kk, vv in M[i][j].items():
                rep, _ = _f22_orbit_rep_and_size(kk)
                d[rep] = zpoly_add(d.get(rep, ()), vv)
            for kk, vv in M[j][i].items():
                rep, _ = _f22_orbit_rep_and_size((kk[0][::-1], kk[1][::-1]))
                d[rep] = zpoly_add(d.get(rep, ()), vv)
            out[i][j] = {kk: vv for kk, vv in d.items() if vv}
    return out


M4_BLOCK_SPEC = [
    ("c0_triv_triv_s+1", "triv", 0, "triv", 1, [0, 1, 2, 3]),
    ("c0_triv_triv_s-1", "triv", 0, "triv", -1, [1]),
    ("c0_triv_std_s+1", "triv", 0, "std", 1, [1, 2]),
    ("c1_triv_z+1_s+1", "triv", 1, 1, 1, [0, 1, 2, 3]),
    ("c1_triv_z-1_s-1", "triv", 1, -1, -1, [1, 2]),
    ("c0_std_triv_s+1", "std", 0, "triv", 1, [0, 1, 2]),
    ("c0_std_triv_s-1", "std", 0, "triv", -1, [0, 1]),
    ("c0_std_std_s-1", "std", 0, "std", -1, [0, 1]),
    ("c1_std_z+1_s+1", "std", 1, 1, 1, [0, 1, 2, 3]),
    ("c1_std_z+1_s-1", "std", 1, 1, -1, [0, 1, 2]),
    ("c1_std_z-1_s+1", "std", 1, -1, 1, [0, 1]),
]

_M4_BLOCKS_CACHE = None


def build_universal_m4_f22_blocks() -> dict:
    """Build the 11 full-rank reduced all-n m = 4 F_2^2 symbolic Z[n] SOS blocks."""
    global _M4_BLOCKS_CACHE
    if _M4_BLOCKS_CACHE is not None:
        return _M4_BLOCKS_CACHE

    c0_triv = [
        (0, [(1, (), ())]),
        (1, [(1, ((0, 1),), ((0, 1),))]),
        (2, [(1, ((0, 1),), ((1, 1),))]),
        (2, [(1, ((0, 1), (1, 1)), ())]),
    ]
    c0_std = [
        (0, [(1, ((0, 1),), ((0, 1),))]),
        (1, [(1, ((0, 1),), ((1, 1),))]),
        (1, [(1, ((0, 1), (1, 1)), ())]),
        (1, [(1, ((1, 1), (0, 1)), ())]),
    ]
    c1_triv = [
        (1, [(1, ((0, 1),), ())]),
        (1, [(1, ((0, 2),), ((0, 3),))]),
        (2, [(1, ((0, 2),), ((1, 3),))]),
        (2, [(1, ((0, 2), (1, 3)), ())]),
    ]
    c1_std = [
        (0, [(1, ((0, 1),), ())]),
        (0, [(1, ((0, 2),), ((0, 3),))]),
        (1, [(1, ((0, 2),), ((1, 3),))]),
        (1, [(1, ((0, 2), (1, 3)), ())]),
        (1, [(1, ((1, 3), (0, 2)), ())]),
    ]

    blocks = []
    for name, kind, ch, ctype, sw, keep_idx in M4_BLOCK_SPEC:
        if ch == 0:
            seeds = c0_triv if kind == "triv" else c0_std
            s3_fn = _sym_s3_triv if ctype == "triv" else _sym_s3_std
            ops_full = _dedup_ops([(ev, t) for ev, sd in seeds if (t := s3_fn(_sym_swap_terms(sd, sw)))])
        else:
            seeds = c1_triv if kind == "triv" else c1_std
            ops_full = _dedup_ops([(ev, t) for ev, sd in seeds if (t := _sym_z2_23(_sym_swap_terms(sd, sw), ctype))])
        ops = [ops_full[i] for i in keep_idx]
        pows = [(2 - ev) if kind == "triv" else (1 - ev) for ev, _ in ops]
        M = _build_f22_block_mat(ops, kind == "std")
        Ms = [
            [{k2: zpoly_shift(v2, pows[i] + pows[j]) for k2, v2 in M[i][j].items()} for j in range(len(ops))]
            for i in range(len(ops))
        ]
        blocks.append((name, len(ops), Ms))

    all_monos = sorted(
        {
            (k, deg)
            for _, sz, Ms in blocks
            for i in range(sz)
            for j in range(sz)
            for k, poly in Ms[i][j].items()
            for deg, cf in enumerate(poly)
            if cf
        }
    )
    mono_idx = {m: idx for idx, m in enumerate(all_monos)}
    rep_id, sz_id = _f22_orbit_rep_and_size(_f22_sn_key((), ()))
    rep_diag, sz_diag = _f22_orbit_rep_and_size(_f22_sn_key(((0, 1),), ((0, 1),)))
    rep_off, sz_off = _f22_orbit_rep_and_size(_f22_sn_key(((0, 1),), ((1, 1),)))

    var_list = []
    var_map = {}
    for b_idx, (_, sz, _) in enumerate(blocks):
        for i in range(sz):
            for j in range(i, sz):
                var_map[(b_idx, i, j)] = len(var_list)
                var_list.append((b_idx, i, j))

    _M4_BLOCKS_CACHE = {
        "blocks": blocks,
        "all_monos": all_monos,
        "mono_idx": mono_idx,
        "rep_id": rep_id,
        "sz_id": sz_id,
        "rep_diag": rep_diag,
        "sz_diag": sz_diag,
        "rep_off": rep_off,
        "sz_off": sz_off,
        "var_list": var_list,
        "var_map": var_map,
    }
    return _M4_BLOCKS_CACHE


def verify_m4_universal_sos(cert: dict) -> dict:
    """Zero-float exact verification of the Universal All-n m = 4 F_2^2 SOS certificate.

    Verifies BOTH:
      (1) Exact rational sync-boundary certificate at c_sharp = 379/2500 across all n >= 1.
      (2) Exact symbolic Q[c][n] upper-curve certificate on c in [c_lo, c_curve_hi] via
          exact Q[c][n] identity, exact symbolic Q(c) LDL^T, and exact Sturm root counting.
      (3) Concrete pure-Fraction LDL^T instantiations across n in {5, 6, 7, 8, 9, 10, 12, 20}.
    """
    reject_floats(cert, "m4_universal_sos")
    spec = build_universal_m4_f22_blocks()
    blocks = spec["blocks"]
    mono_idx = spec["mono_idx"]
    n_eq = len(spec["all_monos"])
    rep_id, sz_id = spec["rep_id"], spec["sz_id"]
    rep_diag, sz_diag = spec["rep_diag"], spec["sz_diag"]
    rep_off, sz_off = spec["rep_off"], spec["sz_off"]

    # --- Part 1: Constant sync-boundary exact rational certificate at c_sharp ---
    sb = cert["sync_boundary"]
    c_sharp = parse_fraction(sb["c_sharp"])
    if c_sharp <= 0 or c_sharp >= Fraction(1, 4):
        raise ValueError(f"c_sharp={c_sharp} must lie in (0, 1/4)")
    sb_blocks = sb["gram_blocks"]
    if len(sb_blocks) != len(blocks):
        raise ValueError(f"expected {len(blocks)} sync_boundary blocks, got {len(sb_blocks)}")

    lhs_sb = [Fraction(0)] * n_eq
    sb_ranks = []
    for (b_name, sz, Ms), blk_json in zip(blocks, sb_blocks):
        if blk_json["name"] != b_name:
            raise ValueError(f"block name mismatch: expected {b_name}, got {blk_json['name']}")
        G = [[parse_fraction(v) for v in row] for row in blk_json["matrix"]]
        if len(G) != sz or any(len(row) != sz for row in G):
            raise ValueError(f"block {b_name} size mismatch")
        ok, msg, rk = ldl_psd(G, zero=Fraction(0))
        if not ok:
            raise ValueError(f"sync_boundary block {b_name} failed exact LDL^T: {msg}")
        sb_ranks.append(rk)
        for i in range(sz):
            for j in range(sz):
                gij = G[i][j]
                if gij == 0:
                    continue
                for k, poly in Ms[i][j].items():
                    for deg, cf in enumerate(poly):
                        if cf:
                            lhs_sb[mono_idx[(k, deg)]] += gij * cf

    rhs_sb = [Fraction(0)] * n_eq
    rhs_sb[mono_idx[(rep_id, 4)]] = 6 * c_sharp * sz_id
    rhs_sb[mono_idx[(rep_diag, 3)]] = -2 * c_sharp * sz_diag
    rhs_sb[mono_idx[(rep_diag, 2)]] = Fraction(sz_diag)
    rhs_sb[mono_idx[(rep_off, 2)]] = Fraction(sz_off)
    for idx in range(n_eq):
        if lhs_sb[idx] != rhs_sb[idx]:
            raise ValueError(
                f"sync_boundary polynomial mismatch at equation {idx} ({spec['all_monos'][idx]}): "
                f"lhs={lhs_sb[idx]} != rhs={rhs_sb[idx]}"
            )

    # --- Part 2: Exact symbolic Q[c][n] upper-curve certificate + Sturm root counting ---
    cv = cert["symbolic_curve"]
    c_lo = parse_fraction(cv["c_lo"])
    c_hi = parse_fraction(cv["c_hi"])
    if not (Fraction(0) < c_lo < c_hi < Fraction(1, 4)):
        raise ValueError(f"invalid symbolic curve interval [{c_lo}, {c_hi}]")
    alpha_coeffs = tuple(parse_fraction(v) for v in cv["alpha_coeffs"])
    if qpoly_eval(alpha_coeffs, c_hi) != 6 * c_hi:
        raise ValueError("alpha_4(c_hi) must equal 6 * c_hi at synchronous boundary")
    cv_blocks = cv["gram_blocks"]
    if len(cv_blocks) != len(blocks):
        raise ValueError(f"expected {len(blocks)} symbolic_curve blocks, got {len(cv_blocks)}")

    deg_c = max(len(alpha_coeffs), 3)
    lhs_cv = [[Fraction(0)] * deg_c for _ in range(n_eq)]
    sturm_summary = []
    lin_chi = (c_hi, Fraction(-1))  # (c_hi - c) >= 0 on [c_lo, c_hi]
    c_mid = (c_lo + c_hi) / 2
    parsed_cv_blocks = []

    for (b_name, sz, Ms), blk_json in zip(blocks, cv_blocks):
        if blk_json["name"] != b_name:
            raise ValueError(f"curve block name mismatch: expected {b_name}, got {blk_json['name']}")
        G_poly = [
            [qpoly_trim(parse_fraction(x) for x in cell) for cell in row]
            for row in blk_json["matrix_poly"]
        ]
        if len(G_poly) != sz or any(len(row) != sz for row in G_poly):
            raise ValueError(f"curve block {b_name} size mismatch")
        parsed_cv_blocks.append((b_name, sz, G_poly))
        # Accumulate Q[c][n] identity
        for i in range(sz):
            for j in range(sz):
                gp = G_poly[i][j]
                if not gp:
                    continue
                if len(gp) > deg_c:
                    raise ValueError(f"curve block {b_name} polynomial degree exceeds {deg_c - 1}")
                for k, poly in Ms[i][j].items():
                    for deg, cf in enumerate(poly):
                        if cf:
                            row_acc = lhs_cv[mono_idx[(k, deg)]]
                            for d_c, c_val in enumerate(gp):
                                if c_val:
                                    row_acc[d_c] += c_val * cf

        # Exact symbolic Q(c) LDL^T + exact Sturm root counting on [c_lo, c_hi]
        M_rat = [[RatQ.from_poly(G_poly[i][j]) for j in range(sz)] for i in range(sz)]
        ok, msg, pivots = ldl_symbolic_ratq(M_rat)
        if not ok:
            raise ValueError(f"symbolic Q(c) LDL^T failed in {b_name}: {msg}")
        piv_info = []
        for pidx, piv in enumerate(pivots):
            np_ = piv.num
            dp_ = piv.den
            lin_pow = 0
            while len(np_) >= 2:
                quo, rem = qpoly_divmod(np_, lin_chi)
                if not rem:
                    np_ = quo
                    lin_pow += 1
                else:
                    break
            if lin_pow > 1:
                raise ValueError(f"unexpected factor multiplicity (c_hi - c)^{lin_pow} in {b_name} pivot {pidx}")
            rn = sturm_roots_closed(np_, c_lo, c_hi)
            rd = sturm_roots_closed(dp_, c_lo, c_hi)
            if rn != 0 or rd != 0:
                raise ValueError(
                    f"Sturm root check failed in {b_name} pivot {pidx}: rn={rn}, rd={rd} on [{c_lo}, {c_hi}]"
                )
            val_mid = qpoly_eval(np_, c_mid) / qpoly_eval(dp_, c_mid)
            if not (val_mid > 0):
                raise ValueError(f"pivot {pidx} in {b_name} not positive at c_mid={c_mid}: {val_mid}")
            piv_info.append(
                {
                    "lin_factor_power": lin_pow,
                    "deg_num_reduced": len(np_) - 1,
                    "deg_den": len(dp_) - 1,
                }
            )
        sturm_summary.append({"block": b_name, "rank": len(pivots), "pivots": piv_info})

    # Verify exact Q[c][n] identity
    rhs_cv = [[Fraction(0)] * deg_c for _ in range(n_eq)]
    for d_c, ac in enumerate(alpha_coeffs):
        rhs_cv[mono_idx[(rep_id, 4)]][d_c] = ac * sz_id
    rhs_cv[mono_idx[(rep_diag, 3)]][1] = Fraction(-2 * sz_diag)
    rhs_cv[mono_idx[(rep_diag, 2)]][0] = Fraction(sz_diag)
    rhs_cv[mono_idx[(rep_off, 2)]][0] = Fraction(sz_off)
    for idx in range(n_eq):
        if lhs_cv[idx] != rhs_cv[idx]:
            raise ValueError(
                f"symbolic Q[c][n] identity mismatch at equation {idx} ({spec['all_monos'][idx]}): "
                f"lhs={lhs_cv[idx]} != rhs={rhs_cv[idx]}"
            )

    # --- Part 3: Concrete pure-Fraction LDL^T instantiations across n and c ---
    sample_cs = [c_lo, Fraction(1, 10), Fraction(1, 8), Fraction(7, 50), c_hi]
    for c_pt in sample_cs:
        for b_name, sz, G_poly in parsed_cv_blocks:
            G_eval = [[qpoly_eval(G_poly[i][j], c_pt) for j in range(sz)] for i in range(sz)]
            ok, msg, _ = ldl_psd(G_eval, zero=Fraction(0))
            if not ok:
                raise ValueError(f"concrete instantiation failed at c={c_pt} in {b_name}: {msg}")

    n_checks = []
    for n in (5, 6, 7, 8, 9, 10, 12, 20):
        p_sh = m4_sharp_threshold(n, c_sharp)
        p_bj = threshold_p(n, 4)
        if not (p_sh < p_bj):
            raise ValueError(f"m=4 threshold failed to beat Bolduc-Jennings at n={n}: {p_sh} >= {p_bj}")
        p_c = crossing_p(n, 4)
        c_at_pc = c_of_np(n, p_c)
        curve_at_pc = m4_curve_value(n, p_c, alpha_coeffs) if (c_lo <= c_at_pc <= c_hi) else None
        n_checks.append(
            {
                "n": n,
                "p_sharp": str(p_sh),
                "p_bj": str(p_bj),
                "reduction_ratio_exact": str(p_bj / p_sh),
                "p_c": str(p_c),
                "c_at_pc": str(c_at_pc),
                "curve_at_pc": str(curve_at_pc) if curve_at_pc is not None else None,
            }
        )

    return {
        "verified": True,
        "c_sharp": str(c_sharp),
        "sync_boundary_ranks": sb_ranks,
        "curve_interval": [str(c_lo), str(c_hi)],
        "alpha_coeffs": [str(v) for v in alpha_coeffs],
        "num_blocks": len(blocks),
        "num_equations": n_eq,
        "sturm_summary": sturm_summary,
        "n_checks": n_checks,
    }


# ==============================================================================================
# PART 1B: Universal All-(n, m) Exact Symbolic Q(m)[n] S_n x S_m Projector SOS Theorem
# ==============================================================================================

_PM_ONE = (1,)
_PM_M = (0, 1)
_PM_M_MINUS_1 = (-1, 1)
_PM_M_MINUS_2 = (-2, 1)


def _e_mul_letter_sym(word, x: int, c: int):
    if not word or word[-1][0] != x:
        return {word + ((x, c),): _PM_ONE}
    _, pc = word[-1]
    prefix = word[:-1]
    out: dict[tuple, tuple[int, ...]] = {}

    def add_w(w, pm):
        nv = zpoly_add(out.get(w, ()), pm)
        if nv:
            out[w] = nv
        elif w in out:
            del out[w]

    if pc == c:
        add_w(word, _PM_M_MINUS_2)
        add_w(prefix, _PM_M_MINUS_1)
    else:
        add_w(word, (-1,))
        for w2, pm2 in _e_mul_letter_sym(prefix, x, c).items():
            add_w(w2, zpoly_neg(pm2))
        add_w(prefix, (-1,))
    return out


def _e_mul_side_sym(w1, w2):
    cur = {w1: _PM_ONE}
    for x, c in w2:
        nxt: dict[tuple, tuple[int, ...]] = {}
        for w, pm in cur.items():
            for w_new, pm_new in _e_mul_letter_sym(w, x, c).items():
                nv = zpoly_add(nxt.get(w_new, ()), zpoly_mul(pm, pm_new))
                if nv:
                    nxt[w_new] = nv
                elif w_new in nxt:
                    del nxt[w_new]
        cur = nxt
    return cur


def _e_sn_sm_key(a, b):
    xm: dict[int, int] = {}
    cm: dict[int, int] = {}
    return (
        tuple((xm.setdefault(x, len(xm)), cm.setdefault(c, len(cm))) for x, c in a),
        tuple((xm.setdefault(x, len(xm)), cm.setdefault(c, len(cm))) for x, c in b),
    )


def _reduce_sm_summed_sym(a, b):
    cnt = Counter(c for _, c in a) + Counter(c for _, c in b)
    singles = [c for c, v in cnt.items() if v == 1]
    if not singles:
        cm: dict[int, int] = {}
        ca = tuple((x, cm.setdefault(c, len(cm))) for x, c in a)
        cb = tuple((x, cm.setdefault(c, len(cm))) for x, c in b)
        return {(ca, cb): _PM_ONE}
    sc = singles[0]
    others = [c for c in cnt if c != sc]
    if not others:
        return {}
    out: dict[tuple, tuple[int, ...]] = {}
    orig_other = set(others)
    for oc in others:
        na_raw = tuple((x, oc if c == sc else c) for x, c in a)
        nb_raw = tuple((x, oc if c == sc else c) for x, c in b)
        da = _e_mul_side_sym((), na_raw)
        db = _e_mul_side_sym((), nb_raw)
        for wa, pma in da.items():
            for wb, pmb in db.items():
                rem_c = {c for _, c in wa} | {c for _, c in wb}
                dropped = len(orig_other - rem_c)
                fac = _PM_ONE
                for step in range(dropped):
                    fac = zpoly_mul(fac, (-(len(rem_c) + step), 1))
                base_pm = zpoly_neg(zpoly_mul(zpoly_mul(pma, pmb), fac))
                sub = _reduce_sm_summed_sym(wa, wb)
                for k, spm in sub.items():
                    nv = zpoly_add(out.get(k, ()), zpoly_mul(base_pm, spm))
                    if nv:
                        out[k] = nv
                    elif k in out:
                        del out[k]
    return out


def _expand_e_prod_sym(tL, tR, sh_v: int, evL: int, evR: int, c_distinct_pairs, tot_c: int):
    tot_v = sh_v + evL + evR
    dl = [(coef, tuple(reversed(a)), tuple(reversed(b))) for coef, a, b in tL]

    def remap_rv(w):
        return tuple((v + evL if v >= sh_v else v, c) for v, c in w)

    rr = [(coef, remap_rv(a), remap_rv(b)) for coef, a, b in tR]
    c_parts = [
        (cass, nc)
        for cass, nc in _set_partitions(tot_c)
        if not any(cass[u] == cass[v] for u, v in c_distinct_pairs)
    ]
    v_parts = [(vass, falling_fact_z(nv)) for vass, nv in _set_partitions(tot_v)]
    orbit_sum: dict[tuple, dict[int, tuple[int, ...]]] = {}
    for vass, ff_n in v_parts:
        for cass, nc in c_parts:
            dl_a = []
            for coef, a, b in dl:
                da = _e_mul_side_sym((), tuple((vass[v], cass[c]) for v, c in a))
                db = _e_mul_side_sym((), tuple((vass[v], cass[c]) for v, c in b))
                for wa, pma in da.items():
                    for wb, pmb in db.items():
                        dl_a.append((zpoly_scale(zpoly_mul(pma, pmb), coef), wa, wb))
            if not dl_a:
                continue
            rr_a = []
            for coef, a, b in rr:
                da = _e_mul_side_sym((), tuple((vass[v], cass[c]) for v, c in a))
                db = _e_mul_side_sym((), tuple((vass[v], cass[c]) for v, c in b))
                for wa, pma in da.items():
                    for wb, pmb in db.items():
                        rr_a.append((zpoly_scale(zpoly_mul(pma, pmb), coef), wa, wb))
            if not rr_a:
                continue
            for pm1, a1, b1 in dl_a:
                for pm2, a2, b2 in rr_a:
                    pm12 = zpoly_mul(pm1, pm2)
                    da = _e_mul_side_sym(a1, a2)
                    db = _e_mul_side_sym(b1, b2)
                    for wa, pma in da.items():
                        for wb, pmb in db.items():
                            used_c = {c for _, c in wa} | {c for _, c in wb}
                            dropped = nc - len(used_c)
                            fac = _PM_ONE
                            for step in range(dropped):
                                fac = zpoly_mul(fac, (-(len(used_c) + step), 1))
                            pm_all = zpoly_mul(zpoly_mul(pm12, zpoly_mul(pma, pmb)), fac)
                            red = _reduce_sm_summed_sym(wa, wb)
                            for (ra, rb), r_pm in red.items():
                                k = _e_sn_sm_key(ra, rb)
                                tot_pm = zpoly_mul(pm_all, r_pm)
                                pnm_term = {dn: zpoly_scale(tot_pm, cf) for dn, cf in enumerate(ff_n) if cf}
                                orbit_sum[k] = pnm_add(orbit_sum.get(k, {}), pnm_term)
    out = {}
    for k, val in orbit_sum.items():
        if not val:
            continue
        used_v = {x for x, _ in k[0]} | {y for y, _ in k[1]}
        out[k] = pnm_div_exact_monic_n(val, falling_fact_z(len(used_v)))
    return out


def _sym_c01_terms(terms, s01: int):
    out: dict[tuple, int] = defaultdict(int)
    for c, a, b in terms:
        out[(a, b)] += c
    for c, a, b in terms:
        na = tuple((v, 1 - cc if cc in (0, 1) else cc) for v, cc in a)
        nb = tuple((v, 1 - cc if cc in (0, 1) else cc) for v, cc in b)
        out[(na, nb)] += s01 * c
    vals = [abs(v) for v in out.values() if v]
    if not vals:
        return []
    g = math.gcd(*vals)
    return [(v // g, a, b) for (a, b), v in out.items() if v != 0]


def _add_transpose_e_sym(M):
    k = len(M)
    out = [[None] * k for _ in range(k)]
    for i in range(k):
        for j in range(k):
            d: dict[tuple, dict[int, tuple[int, ...]]] = {}
            for kk, vv in M[i][j].items():
                d[kk] = pnm_add(d.get(kk, {}), vv)
            for kk, vv in M[j][i].items():
                rk = _e_sn_sm_key(kk[0][::-1], kk[1][::-1])
                d[rk] = pnm_add(d.get(rk, {}), vv)
            out[i][j] = {kk: vv for kk, vv in d.items() if vv}
    return out


ALL_NM_KEEP_SPEC = {
    "ctriv_vtriv_s+1": [0, 1, 2, 3],
    "ctriv_vtriv_s-1": [1],
    "ctriv_vstd_s+1": [0, 1, 2],
    "ctriv_vstd_s-1": [0, 1],
    "cstd_vtriv_s+1": [0, 1, 2, 3],
    "cstd_vstd_s+1": [0, 1, 2, 3],
    "cstd_vstd_s-1": [0, 1, 2],
    "c211_vtriv_s-1": [1, 2],
    "c211_vstd_s+1": [0, 1, 2],
    "c22_vtriv_s+1": [1, 2],
    "c22_vstd_s-1": [0, 1, 2],
}

_ALL_NM_BLOCKS_CACHE = None


def build_universal_all_nm_blocks() -> dict:
    """Build the 11 full-rank bivariate Z[n, m] S_n x S_m centered-projector SOS blocks."""
    global _ALL_NM_BLOCKS_CACHE
    if _ALL_NM_BLOCKS_CACHE is not None:
        return _ALL_NM_BLOCKS_CACHE

    def remap_c(terms, mp):
        return [(coef, tuple((v, mp[c]) for v, c in a), tuple((v, mp[c]) for v, c in b)) for coef, a, b in terms]

    def build_ctriv(ops, is_sv: bool):
        k = len(ops)
        M = [[None] * k for _ in range(k)]
        for i in range(k):
            evi, eci, ti = ops[i]
            for j in range(k):
                evj, ecj, tj = ops[j]
                tj_r = remap_c(tj, {0: eci}) if ecj else tj
                tot_c = eci + ecj
                if not is_sv:
                    M[i][j] = _expand_e_prod_sym(ti, tj_r, 0, evi, evj, [], tot_c)
                else:
                    d1 = _expand_e_prod_sym(ti, tj_r, 1, evi, evj, [], tot_c)
                    d2 = _expand_e_prod_sym(ti, tj_r, 0, evi + 1, evj + 1, [], tot_c)
                    d = {}
                    for kk in set(d1) | set(d2):
                        v = pnm_sub(pnm_shift_n(d1.get(kk, {}), 1), d2.get(kk, {}))
                        if v:
                            d[kk] = v
                    M[i][j] = d
        return _add_transpose_e_sym(M)

    def build_cstd(ops, is_sv: bool):
        k = len(ops)
        M = [[None] * k for _ in range(k)]
        for i in range(k):
            evi, ti = ops[i]
            for j in range(k):
                evj, tj = ops[j]
                tj_1 = remap_c(tj, {0: 1})

                def eval_v(sh_v: int, ev_add: int):
                    d1 = _expand_e_prod_sym(ti, tj, sh_v, evi + ev_add, evj + ev_add, [], 1)
                    d2 = _expand_e_prod_sym(ti, tj_1, sh_v, evi + ev_add, evj + ev_add, [], 2)
                    d = {}
                    for kk in set(d1) | set(d2):
                        v = pnm_sub(pnm_mul_pm(d1.get(kk, {}), _PM_M), d2.get(kk, {}))
                        if v:
                            d[kk] = v
                    return d

                if not is_sv:
                    M[i][j] = eval_v(0, 0)
                else:
                    d1 = eval_v(1, 0)
                    d2 = eval_v(0, 1)
                    d = {}
                    for kk in set(d1) | set(d2):
                        v = pnm_sub(pnm_shift_n(d1.get(kk, {}), 1), d2.get(kk, {}))
                        if v:
                            d[kk] = v
                    M[i][j] = d
        return _add_transpose_e_sym(M)

    def build_c2(ops, is_sv: bool, is_sym_c: bool):
        k = len(ops)
        M = [[None] * k for _ in range(k)]
        pm_c1 = zpoly_mul(_PM_M_MINUS_1, _PM_M_MINUS_2)
        pm_c2 = zpoly_scale(_PM_M_MINUS_1, -2)
        for i in range(k):
            evi, ti = ops[i]
            for j in range(k):
                evj, tj = ops[j]

                def eval_v(sh_v: int, ev_add: int):
                    d_ab = _expand_e_prod_sym(ti, tj, sh_v, evi + ev_add, evj + ev_add, [(0, 1)], 2)
                    d_a = _expand_e_prod_sym(
                        ti, remap_c(tj, {0: 0, 1: 2}), sh_v, evi + ev_add, evj + ev_add, [(0, 1), (0, 2)], 3
                    )
                    if is_sym_c:
                        d_s = _expand_e_prod_sym(
                            ti, remap_c(tj, {0: 2, 1: 3}), sh_v, evi + ev_add, evj + ev_add, [(0, 1), (2, 3)], 4
                        )
                        d = {}
                        for kk in set(d_ab) | set(d_a) | set(d_s):
                            v = pnm_add(
                                pnm_mul_pm(d_ab.get(kk, {}), pm_c1),
                                pnm_add(pnm_mul_pm(d_a.get(kk, {}), pm_c2), d_s.get(kk, {})),
                            )
                            if v:
                                d[kk] = v
                        return d
                    d = {}
                    for kk in set(d_ab) | set(d_a):
                        v = pnm_sub(pnm_mul_pm(d_ab.get(kk, {}), _PM_M), pnm_mul_pm(d_a.get(kk, {}), (2,)))
                        if v:
                            d[kk] = v
                    return d

                if not is_sv:
                    M[i][j] = eval_v(0, 0)
                else:
                    d1 = eval_v(1, 0)
                    d2 = eval_v(0, 1)
                    d = {}
                    for kk in set(d1) | set(d2):
                        v = pnm_sub(pnm_shift_n(d1.get(kk, {}), 1), d2.get(kk, {}))
                        if v:
                            d[kk] = v
                    M[i][j] = d
        return _add_transpose_e_sym(M)

    blocks_raw = []
    ct_vt = [
        (0, 0, [(1, (), ())]),
        (1, 1, [(1, ((0, 0),), ((0, 0),))]),
        (2, 1, [(1, ((0, 0),), ((1, 0),))]),
        (2, 1, [(1, ((0, 0), (1, 0)), ())]),
    ]
    ct_vs = [
        (0, 1, [(1, ((0, 0),), ((0, 0),))]),
        (1, 1, [(1, ((0, 0),), ((1, 0),))]),
        (1, 1, [(1, ((0, 0), (1, 0)), ())]),
        (1, 1, [(1, ((1, 0), (0, 0)), ())]),
    ]
    for vn, is_sv, sds in [("vtriv", False, ct_vt), ("vstd", True, ct_vs)]:
        for sw in (1, -1):
            ops = [(ev, ec, t) for ev, ec, sd in sds if (t := _sym_swap_terms(sd, sw))]
            if ops:
                pows = [(2 - ev) if not is_sv else (1 - ev) for ev, _, _ in ops]
                M = build_ctriv(ops, is_sv)
                Ms = [
                    [{k2: pnm_shift_n(v2, pows[i] + pows[j]) for k2, v2 in M[i][j].items()} for j in range(len(ops))]
                    for i in range(len(ops))
                ]
                blocks_raw.append((f"ctriv_{vn}_s{sw:+d}", len(ops), Ms))

    cs_vt = [
        (1, [(1, ((0, 0),), ())]),
        (1, [(1, ((0, 0),), ((0, 0),))]),
        (2, [(1, ((0, 0),), ((1, 0),))]),
        (2, [(1, ((0, 0), (1, 0)), ())]),
    ]
    cs_vs = [
        (0, [(1, ((0, 0),), ())]),
        (0, [(1, ((0, 0),), ((0, 0),))]),
        (1, [(1, ((0, 0),), ((1, 0),))]),
        (1, [(1, ((0, 0), (1, 0)), ())]),
        (1, [(1, ((1, 0), (0, 0)), ())]),
    ]
    for vn, is_sv, sds in [("vtriv", False, cs_vt), ("vstd", True, cs_vs)]:
        for sw in (1, -1):
            ops = [(ev, t) for ev, sd in sds if (t := _sym_swap_terms(sd, sw))]
            if ops:
                pows = [(2 - ev) if not is_sv else (1 - ev) for ev, _ in ops]
                M = build_cstd(ops, is_sv)
                Ms = [
                    [{k2: pnm_shift_n(v2, pows[i] + pows[j]) for k2, v2 in M[i][j].items()} for j in range(len(ops))]
                    for i in range(len(ops))
                ]
                blocks_raw.append((f"cstd_{vn}_s{sw:+d}", len(ops), Ms))

    c2_vt = [
        (1, [(1, ((0, 0),), ((0, 1),))]),
        (2, [(1, ((0, 0),), ((1, 1),))]),
        (2, [(1, ((0, 0), (1, 1)), ())]),
    ]
    c2_vs = [
        (0, [(1, ((0, 0),), ((0, 1),))]),
        (1, [(1, ((0, 0),), ((1, 1),))]),
        (1, [(1, ((1, 0),), ((0, 1),))]),
        (1, [(1, ((0, 0), (1, 1)), ())]),
        (1, [(1, ((1, 1), (0, 0)), ())]),
    ]
    for is_sc, s01, ctag in [(False, -1, "c211"), (True, 1, "c22")]:
        for vn, is_sv, sds in [("vtriv", False, c2_vt), ("vstd", True, c2_vs)]:
            for sw in (1, -1):
                ops = [(ev, t) for ev, sd in sds if (t := _sym_c01_terms(_sym_swap_terms(sd, sw), s01))]
                if ops:
                    pows = [(2 - ev) if not is_sv else (1 - ev) for ev, _ in ops]
                    M = build_c2(ops, is_sv, is_sc)
                    Ms = [
                        [{k2: pnm_shift_n(v2, pows[i] + pows[j]) for k2, v2 in M[i][j].items()} for j in range(len(ops))]
                        for i in range(len(ops))
                    ]
                    blocks_raw.append((f"{ctag}_{vn}_s{sw:+d}", len(ops), Ms))

    blocks = []
    for name, _, Ms in blocks_raw:
        if name not in ALL_NM_KEEP_SPEC:
            continue
        idxs = ALL_NM_KEEP_SPEC[name]
        blocks.append((name, len(idxs), [[Ms[i][j] for j in idxs] for i in idxs]))

    all_monos = sorted(
        {
            (k, dn)
            for _, sz, Ms in blocks
            for i in range(sz)
            for j in range(sz)
            for k, pnm in Ms[i][j].items()
            for dn in pnm
        }
    )
    midx = {x: i for i, x in enumerate(all_monos)}
    k_id = _e_sn_sm_key((), ())
    k_diag = _e_sn_sm_key(((0, 0),), ((0, 0),))
    k_off = _e_sn_sm_key(((0, 0),), ((1, 0),))

    var_list = []
    var_map = {}
    for bi, (_, sz, _) in enumerate(blocks):
        for i in range(sz):
            for j in range(i, sz):
                var_map[(bi, i, j)] = len(var_list)
                var_list.append((bi, i, j))

    _ALL_NM_BLOCKS_CACHE = {
        "blocks": blocks,
        "all_monos": all_monos,
        "midx": midx,
        "k_id": k_id,
        "k_diag": k_diag,
        "k_off": k_off,
        "var_list": var_list,
        "var_map": var_map,
    }
    return _ALL_NM_BLOCKS_CACHE


def verify_all_nm_universal_sos(cert: dict) -> dict:
    """Zero-float exact verification of the Universal All-(n, m) Q(m)[n] Projector SOS Theorem.

    Verifies:
      (1) Exact symbolic Q(m)[n] identity across all 215 (S_n x S_m orbit, deg_n) equations
          at c_univ(m) = (m + 13) / (26 m) (scaled by 26 m).
      (2) Exact symbolic Q(m) LDL^T + exact Sturm root counting on [m_lo, m_hi] = [4, 13]
          proving every block is PSD for ALL real m in [4, 13] (hence all integers m in {4..13}).
      (3) Concrete pure-Fraction LDL^T instantiations at every integer m in {4..13}, plus
          strict threshold slashing p_univ(n, m) < p_th(n, m) for all m in {4..12} and n > m.
    """
    reject_floats(cert, "all_nm_universal_sos")
    spec = build_universal_all_nm_blocks()
    blocks = spec["blocks"]
    midx = spec["midx"]
    n_eq = len(spec["all_monos"])
    k_id, k_diag, k_off = spec["k_id"], spec["k_diag"], spec["k_off"]

    m_lo = parse_fraction(cert["m_lo"])
    m_hi = parse_fraction(cert["m_hi"])
    if m_lo != Fraction(4) or m_hi != Fraction(13):
        raise ValueError(f"expected universal m-interval [4, 13], got [{m_lo}, {m_hi}]")
    m_mid = Fraction(7)

    gram_blocks = cert["gram_blocks"]
    if len(gram_blocks) != len(blocks):
        raise ValueError(f"expected {len(blocks)} blocks, got {len(gram_blocks)}")

    lhs = [RatQ.zero() for _ in range(n_eq)]
    parsed_blocks: list[tuple[str, int, list[list[RatQ]]]] = []
    sturm_summary = []

    for (b_name, sz, Ms), blk_json in zip(blocks, gram_blocks):
        if blk_json["name"] != b_name:
            raise ValueError(f"block name mismatch: expected {b_name}, got {blk_json['name']}")
        G = [[RatQ.from_dict(cell) for cell in row] for row in blk_json["matrix_rat"]]
        if len(G) != sz or any(len(row) != sz for row in G):
            raise ValueError(f"block {b_name} size mismatch")
        parsed_blocks.append((b_name, sz, G))

        # Accumulate exact Q(m)[n] identity
        for i in range(sz):
            for j in range(sz):
                gij = G[i][j]
                if gij.is_zero():
                    continue
                for k, pnm in Ms[i][j].items():
                    for dn, pm in pnm.items():
                        lhs[midx[(k, dn)]] = lhs[midx[(k, dn)]] + gij * RatQ.from_int_poly(pm)

        # Exact symbolic Q(m) LDL^T + exact Sturm root counting on [4, 13]
        ok, msg, pivots = ldl_symbolic_ratq(G)
        if not ok:
            raise ValueError(f"symbolic Q(m) LDL^T failed in {b_name}: {msg}")
        piv_info = []
        for pidx, piv in enumerate(pivots):
            rn = sturm_roots_closed(piv.num, m_lo, m_hi)
            rd = sturm_roots_closed(piv.den, m_lo, m_hi)
            if rn != 0 or rd != 0:
                raise ValueError(
                    f"Sturm root check failed in {b_name} pivot {pidx}: rn={rn}, rd={rd} on [{m_lo}, {m_hi}]"
                )
            val_mid = piv.eval(m_mid)
            if not (val_mid > 0):
                raise ValueError(f"pivot {pidx} in {b_name} not positive at m={m_mid}: {val_mid}")
            piv_info.append({"deg_num": len(piv.num) - 1, "deg_den": len(piv.den) - 1})
        sturm_summary.append({"block": b_name, "rank": len(pivots), "pivots": piv_info})

    # Exact RHS at c_univ(m) = (m + 13)/(26m) scaled by 26m:
    #   (k_id, 4):   2 m (m - 1)(m + 13) = -26 m + 24 m^2 + 2 m^3
    #   (k_diag, 3): -2 (m + 13) = -26 - 2 m
    #   (k_diag, 2): 26 m
    #   (k_off, 2):  26 m
    rhs = [RatQ.zero() for _ in range(n_eq)]
    rhs[midx[(k_id, 4)]] = RatQ.from_int_poly((0, -26, 24, 2))
    rhs[midx[(k_diag, 3)]] = RatQ.from_int_poly((-26, -2))
    rhs[midx[(k_diag, 2)]] = RatQ.from_int_poly((0, 26))
    rhs[midx[(k_off, 2)]] = RatQ.from_int_poly((0, 26))
    for idx in range(n_eq):
        if lhs[idx] != rhs[idx]:
            raise ValueError(
                f"universal Q(m)[n] identity mismatch at equation {idx} ({spec['all_monos'][idx]})"
            )

    # Concrete pure-Fraction LDL^T instantiations for every integer m in 4..13
    m_checks = []
    for m in range(4, 14):
        m_frac = Fraction(m)
        ranks_m = []
        for b_name, sz, G in parsed_blocks:
            G_eval = [[G[i][j].eval(m_frac) for j in range(sz)] for i in range(sz)]
            ok, msg, rk = ldl_psd(G_eval, zero=Fraction(0))
            if not ok:
                raise ValueError(f"concrete instantiation failed at m={m} in {b_name}: {msg}")
            ranks_m.append(rk)
        p_u_next = all_nm_threshold(m + 1, m)
        p_bj_next = threshold_p(m + 1, m)
        p_u_20 = all_nm_threshold(20, m)
        p_bj_20 = threshold_p(20, m)
        if m <= 12:
            if not (p_u_next < p_bj_next and p_u_20 < p_bj_20):
                raise ValueError(f"p_univ failed to strictly slash p_th at m={m}")
        else:
            if p_u_next != p_bj_next or p_u_20 != p_bj_20:
                raise ValueError("expected exact tie at m=13")
        m_checks.append(
            {
                "m": m,
                "c_univ": str(all_nm_c_univ(m)),
                "ranks": ranks_m,
                "p_univ_n_mplus1": str(p_u_next),
                "p_bj_n_mplus1": str(p_bj_next),
                "p_univ_n20": str(p_u_20),
                "p_bj_n20": str(p_bj_20),
            }
        )

    return {
        "verified": True,
        "m_interval": [4, 13],
        "num_blocks": len(blocks),
        "num_equations": n_eq,
        "sturm_summary": sturm_summary,
        "m_checks": m_checks,
    }


# ==============================================================================================
# PART 2: Exact KRS Phase Transitions & Zero-Float Finite-d Quantum Strategies
# ==============================================================================================


def _mat_mul(A, B, zero):
    r, k, c = len(A), len(B), len(B[0])
    out = [[zero] * c for _ in range(r)]
    for i in range(r):
        for t in range(k):
            a = A[i][t]
            if a == zero:
                continue
            for j in range(c):
                b = B[t][j]
                if b != zero:
                    out[i][j] = out[i][j] + a * b
    return out


def _mat_add(A, B, s=1):
    return [[A[i][j] + B[i][j] * s for j in range(len(A[0]))] for i in range(len(A))]


def _mat_T(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def _mat_tr(A, zero):
    return sum((A[i][i] for i in range(len(A))), zero)


def _outer(u, scale):
    return [[u[i] * u[j] * scale for j in range(len(u))] for i in range(len(u))]


def _to_fraction_scalar(v) -> Fraction:
    if isinstance(v, Fraction):
        return v
    if hasattr(v, "a") and hasattr(v, "b"):
        if v.b != 0:
            raise ValueError(f"expected rational trace, got irrational element {v}")
        return Fraction(v.a)
    return parse_fraction(v)


def verify_multi_color_krs_strategy(
    n: int,
    m: int,
    Q_colors: list,
    Pi: list,
    expected_alpha: Fraction,
    p_check: Fraction,
    zero,
    one,
) -> dict:
    """Zero-float exact verification of an (m - 2)-color-shared KRS strategy on Im(Pi) <= R^D.

    Alice measures {Q_x^0, ..., Q_x^{m-3}, Pi - sum_a Q_x^a, 0};
    Bob measures   {Q_x^0, ..., Q_x^{m-3}, 0, Pi - sum_a Q_x^a};
    on the maximally entangled state vec(Pi) / sqrt(d) where d = Tr(Pi).
    """
    k_sh = m - 2
    if len(Q_colors) != k_sh:
        raise ValueError(f"expected {k_sh} shared colors, got {len(Q_colors)}")
    D = len(Pi)
    if Pi != _mat_T(Pi) or _mat_mul(Pi, Pi, zero) != Pi:
        raise ValueError("support projector Pi is not a symmetric idempotent")
    d_frac = _to_fraction_scalar(_mat_tr(Pi, zero))
    if d_frac.denominator != 1 or d_frac.numerator <= 0:
        raise ValueError(f"invalid Hilbert space dimension d={d_frac}")
    d = d_frac.numerator

    for x in range(n):
        tot = [[zero] * D for _ in range(D)]
        for a in range(k_sh):
            Qa = Q_colors[a][x]
            if Qa != _mat_T(Qa):
                raise ValueError(f"Q[{a}][{x}] is not symmetric")
            if _mat_mul(Qa, Qa, zero) != Qa:
                raise ValueError(f"Q[{a}][{x}] is not idempotent")
            if _mat_mul(Qa, Pi, zero) != Qa:
                raise ValueError(f"Q[{a}][{x}] is not supported on Im(Pi)")
            for b in range(a + 1, k_sh):
                prod = _mat_mul(Qa, Q_colors[b][x], zero)
                if any(v != zero for row in prod for v in row):
                    raise ValueError(f"Q[{a}][{x}] and Q[{b}][{x}] are not orthogonal")
            tot = _mat_add(tot, Qa)
        R = _mat_add(Pi, tot, -1)
        if _mat_mul(R, R, zero) != R:
            raise ValueError(f"dump projector at x={x} is not idempotent")

    xi = zero
    ss = zero
    for a in range(k_sh):
        Sa = [[zero] * D for _ in range(D)]
        for x in range(n):
            Sa = _mat_add(Sa, Q_colors[a][x])
        target_Sa = [[Pi[i][j] * expected_alpha for j in range(D)] for i in range(D)]
        if Sa != target_Sa:
            raise ValueError(f"sum_x Q_x^{a} != {expected_alpha} * Pi")
        xi = xi + _mat_tr(Sa, zero)
        ss = ss + _mat_tr(_mat_mul(Sa, Sa, zero), zero)

    xi_q = _to_fraction_scalar(xi) / d
    ss_q = _to_fraction_scalar(ss) / d
    mu_q = ss_q - xi_q
    if xi_q != k_sh * expected_alpha or mu_q != k_sh * expected_alpha * (expected_alpha - 1):
        raise ValueError("computed (xi, mu') does not match expected KRS identity")

    p = parse_fraction(p_check)
    val = affine_value(n, m, xi_q, mu_q, p)
    para = parabola_value(n, m, p)
    sync = synchronous_quantum_value(n, m, p)
    dump = dumping_value(n, m, p)
    mx_sd = max(sync, dump)
    return {
        "n": n,
        "m": m,
        "d": d,
        "alpha": str(expected_alpha),
        "xi": str(xi_q),
        "mu_off": str(mu_q),
        "p": str(p),
        "value": str(val),
        "parabola": str(para),
        "max_sync_dump": str(mx_sd),
        "parabola_gap": str(para - val),
        "gain_over_max_sd": str(val - mx_sd),
        "beats_max_sd": val > mx_sd,
        "hits_parabola_exact": val == para,
    }


def build_paley_m4_strategy(n: int, q: int):
    """Paley skew-orthogonal simplex family (m = 4, PURE Q, d = q - 1, alpha = q / (q - 1)).

    Requires odd prime q = 3 (mod 4) and n >= q.
    """
    if q % 4 != 3 or n < q:
        raise ValueError(f"requires q = 3 (mod 4) and n >= q, got n={n}, q={q}")
    qr = {(a * a) % q for a in range(1, q)}
    C = [
        [Fraction(0 if i == j else (1 if (j - i) % q in qr else -1)) for j in range(q)]
        for i in range(q)
    ]
    Pi = [[Fraction(q - 1, q) if i == j else Fraction(-1, q) for j in range(q)] for i in range(q)]
    Q0, Q1 = [], []
    zero_mat = [[Fraction(0)] * q for _ in range(q)]
    for x in range(q):
        vx = [Fraction(q - 1, q) if i == x else Fraction(-1, q) for i in range(q)]
        cvx = [sum(C[i][j] * vx[j] for j in range(q)) for i in range(q)]
        Q0.append(_outer(vx, Fraction(q, q - 1)))
        Q1.append(_outer(cvx, Fraction(1, q - 1)))
    for _ in range(n - q):
        Q0.append(zero_mat)
        Q1.append(zero_mat)
    return [Q0, Q1], Pi, Fraction(q, q - 1), Fraction(0), Fraction(1)


def build_quaternion_5simplex_strategy(n: int, m: int):
    """Quaternion 5-simplex family (d = 4, Q(sqrt(5)), alpha = 5/4, simultaneous m in {3, 4, 5, 6})."""
    if not (3 <= m <= 6 and n >= 5):
        raise ValueError(f"requires 3 <= m <= 6 and n >= 5, got n={n}, m={m}")
    K = QuadField(5)
    s5 = K.gen()
    z = K.zero()
    one = K.one()
    f14 = one * Fraction(1, 4)
    f54 = s5 * Fraction(1, 4)
    vecs = [
        [z, z, z, one],
        [f54, f54, f54, -f14],
        [f54, -f54, -f54, -f14],
        [-f54, f54, -f54, -f14],
        [-f54, -f54, f54, -f14],
    ]
    J_mats = [
        [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
        [[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]],
        [[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]],
        [[0, 0, 0, -1], [0, 0, -1, 0], [0, 1, 0, 0], [1, 0, 0, 0]],
    ]
    Pi = [[one if i == j else z for j in range(4)] for i in range(4)]
    zmat = [[z] * 4 for _ in range(4)]
    Q_colors = []
    for a in range(m - 2):
        J = J_mats[a]
        Qa = []
        for x in range(5):
            u = [sum((vecs[x][j] * J[i][j] for j in range(4)), z) for i in range(4)]
            Qa.append(_outer(u, one))
        for _ in range(n - 5):
            Qa.append(zmat)
        Q_colors.append(Qa)
    return Q_colors, Pi, Fraction(5, 4), z, one


def build_octonion_9simplex_strategy(n: int, m: int):
    """Octonion 9-simplex family (d = 8, PURE Q, alpha = 9/8, simultaneous m in {3..10})."""
    if not (3 <= m <= 10 and n >= 9):
        raise ValueError(f"requires 3 <= m <= 10 and n >= 9, got n={n}, m={m}")
    H8 = [[1 if bin(i & j).count("1") % 2 == 0 else -1 for j in range(8)] for i in range(8)]
    vecs = [[Fraction(0)] * 7 + [Fraction(1)]]
    for k in range(8):
        vecs.append([Fraction(3 * H8[k][j], 8) for j in range(1, 8)] + [Fraction(-1, 8)])
    triples = [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)]
    mult = [[(0, 0)] * 8 for _ in range(8)]
    for i in range(8):
        mult[0][i] = (1, i)
        mult[i][0] = (1, i)
        if i > 0:
            mult[i][i] = (-1, 0)
    for a, b, c in triples:
        for x, y, z_i in [(a, b, c), (b, c, a), (c, a, b)]:
            mult[x][y] = (1, z_i)
            mult[y][x] = (-1, z_i)
    J_mats = []
    for a in range(8):
        M = [[0] * 8 for _ in range(8)]
        for b in range(8):
            sgn, r = mult[a][b]
            M[r][b] = sgn
        J_mats.append(M)
    Pi = [[Fraction(1 if i == j else 0) for j in range(8)] for i in range(8)]
    zmat = [[Fraction(0)] * 8 for _ in range(8)]
    Q_colors = []
    for a in range(m - 2):
        J = J_mats[a]
        Qa = []
        for x in range(9):
            u = [sum(vecs[x][j] * J[i][j] for j in range(8)) for i in range(8)]
            Qa.append(_outer(u, Fraction(1)))
        for _ in range(n - 9):
            Qa.append(zmat)
        Q_colors.append(Qa)
    return Q_colors, Pi, Fraction(9, 8), Fraction(0), Fraction(1)


def verify_all_phase5_strategies() -> dict:
    """Verify the exact KRS phase-transition table and all explicit zero-float finite-d strategies."""
    # Phase transition table for m = 3..12
    phase_table = []
    for m in range(3, 13):
        n_star = krs_phase_transition_n(m)
        tc_star = krs_critical_t(n_star, m)
        tc_prev = krs_critical_t(n_star - 1, m)
        if not (tc_star > Fraction(n_star, n_star - 1)):
            raise ValueError(f"n_KRS({m})={n_star} failed strict inequality")
        if tc_prev > Fraction(n_star - 1, n_star - 2):
            raise ValueError(f"n_KRS({m})={n_star} is not minimal")
        phase_table.append(
            {
                "m": m,
                "n_krs": n_star,
                "p_c_at_n_krs": str(crossing_p(n_star, m)),
                "t_c_at_n_krs": str(tc_star),
                "exact_tie_at_prev": tc_prev == Fraction(n_star - 1, n_star - 2),
                "prev_n": n_star - 1,
            }
        )

    strategies = []
    # 1. Paley m = 4 showcase (including exact zero-gap hit at (8, 4) p_c = 4/25!)
    for label, n, q, p_chk, expect_beat, expect_zero_gap in [
        ("paley_q7_n8_m4_pc", 8, 7, crossing_p(8, 4), True, True),
        ("paley_q7_n9_m4_pc", 9, 7, crossing_p(9, 4), True, False),
        ("paley_q3_n9_m4_pc", 9, 3, crossing_p(9, 4), True, False),
        ("paley_q3_n12_m4_ptan", 12, 3, parabola_tangency_p(12, Fraction(3, 2)), True, True),
        ("paley_q11_n11_m4_ptan", 11, 11, parabola_tangency_p(11, Fraction(11, 10)), True, True),
    ]:
        Qc, Pi, alpha, z, one = build_paley_m4_strategy(n, q)
        res = verify_multi_color_krs_strategy(n, 4, Qc, Pi, alpha, p_chk, z, one)
        if expect_beat and not res["beats_max_sd"]:
            raise ValueError(f"{label} expected to beat max(S, D)")
        if expect_zero_gap and not res["hits_parabola_exact"]:
            raise ValueError(f"{label} expected exact zero-gap parabola hit")
        res["name"] = label
        res["family"] = f"Paley skew-orthogonal (q={q}, pure Q)"
        strategies.append(res)

    # 2. Quaternion 5-simplex showcase (Q(sqrt(5)), simultaneous m = 3..6)
    for label, n, m, p_chk, expect_beat, expect_zero_gap in [
        ("quat5_n7_m3_pc", 7, 3, crossing_p(7, 3), True, False),
        ("quat5_n8_m4_pc", 8, 4, crossing_p(8, 4), True, False),
        ("quat5_n10_m4_ptan", 10, 4, parabola_tangency_p(10, Fraction(5, 4)), True, True),
        ("quat5_n10_m5_pc", 10, 5, crossing_p(10, 5), True, False),
        ("quat5_n12_m5_ptan", 12, 5, parabola_tangency_p(12, Fraction(5, 4)), True, True),
        ("quat5_n11_m6_pc", 11, 6, crossing_p(11, 6), True, False),
        ("quat5_n14_m6_ptan", 14, 6, parabola_tangency_p(14, Fraction(5, 4)), True, True),
    ]:
        Qc, Pi, alpha, z, one = build_quaternion_5simplex_strategy(n, m)
        res = verify_multi_color_krs_strategy(n, m, Qc, Pi, alpha, p_chk, z, one)
        if expect_beat and not res["beats_max_sd"]:
            raise ValueError(f"{label} expected to beat max(S, D)")
        if expect_zero_gap and not res["hits_parabola_exact"]:
            raise ValueError(f"{label} expected exact zero-gap parabola hit")
        res["name"] = label
        res["family"] = "Quaternion 5-simplex (d=4, Q(sqrt(5)))"
        strategies.append(res)

    # 3. Octonion 9-simplex showcase (pure Q, simultaneous m = 3..10)
    for label, n, m, p_chk, expect_beat, expect_zero_gap in [
        ("oct9_n9_m4_pc", 9, 4, crossing_p(9, 4), True, False),
        ("oct9_n9_m5_pc", 9, 5, crossing_p(9, 5), True, False),
        ("oct9_n12_m5_ptan", 12, 5, parabola_tangency_p(12, Fraction(9, 8)), True, True),
        ("oct9_n11_m6_pc", 11, 6, crossing_p(11, 6), True, False),
        ("oct9_n12_m7_pc", 12, 7, crossing_p(12, 7), True, False),
        ("oct9_n13_m8_pc", 13, 8, crossing_p(13, 8), True, False),
        ("oct9_n15_m7_ptan", 15, 7, parabola_tangency_p(15, Fraction(9, 8)), True, True),
    ]:
        Qc, Pi, alpha, z, one = build_octonion_9simplex_strategy(n, m)
        res = verify_multi_color_krs_strategy(n, m, Qc, Pi, alpha, p_chk, z, one)
        if expect_beat and not res["beats_max_sd"]:
            raise ValueError(f"{label} expected to beat max(S, D)")
        if expect_zero_gap and not res["hits_parabola_exact"]:
            raise ValueError(f"{label} expected exact zero-gap parabola hit")
        res["name"] = label
        res["family"] = "Octonion 9-simplex (d=8, pure Q)"
        strategies.append(res)

    return {
        "verified": True,
        "phase_transition_table": phase_table,
        "strategies": strategies,
    }


# ==============================================================================================
# PART 3: Exact Zero-Remainder Integer-LDL^T Unitary Character-Basis SOS Verifier
# ==============================================================================================

_RCR_CACHE: dict[tuple[int, tuple[int, ...], int], list] = {}


def build_exact_rcr_tables(n: int, lam: tuple[int, ...], max_v: int) -> list:
    """Exact coefficients of R C R (divided by positive gcd) on ordered k-tuples (k <= max_v).

    R = sum_{r in Row(lam)} r, C = sum_{c in Col(lam)} sgn(c) c.
    Since R C R = (C R)^*(C R) / |Col| is Hermitian PSD in C[S_n], it yields an exact
    positive-semidefinite symmetry-block projection without ever constructing |S_n| elements.
    """
    cache_key = (n, lam, max_v)
    if cache_key in _RCR_CACHE:
        return _RCR_CACHE[cache_key]

    _, col = young_groups(lam)
    row_blocks = []
    cur = 0
    for sz in lam:
        row_blocks.append(tuple(range(cur, cur + sz)))
        cur += sz
    block_of = [0] * n
    for bi, blk in enumerate(row_blocks):
        for v in blk:
            block_of[v] = bi
    row_size = math.prod(math.factorial(sz) for sz in lam)

    def r_orbit_and_weight(bxs):
        bcnt = Counter(bxs)
        denom = 1
        for bi, cnt in bcnt.items():
            sz = lam[bi]
            if cnt > sz:
                return [], 0
            for j in range(cnt):
                denom *= sz - j
        wt = row_size // denom
        choices_by_b = {bi: list(itertools.permutations(row_blocks[bi], cnt)) for bi, cnt in bcnt.items()}
        pos_map = []
        seen_b: Counter[int] = Counter()
        for bi in bxs:
            pos_map.append((bi, seen_b[bi]))
            seen_b[bi] += 1
        b_keys = list(choices_by_b.keys())
        imgs = []
        for prod in itertools.product(*(choices_by_b[bi] for bi in b_keys)):
            d_b = dict(zip(b_keys, prod))
            imgs.append(tuple(d_b[bi][idx] for bi, idx in pos_map))
        return imgs, wt

    tables: list = [None] * (max_v + 1)
    tables[0] = (row_size ** 2) * sum(perm_sign(c) for c in col)
    for k in range(1, max_v + 1):
        all_bxs = {tuple(block_of[x] for x in xs) for xs in itertools.permutations(range(n), k)}
        pat_orb = {bxs: r_orbit_and_weight(bxs) for bxs in all_bxs}
        pat_out = {}
        for bxs in all_bxs:
            ys_list, wt_in = pat_orb[bxs]
            if not ys_list:
                continue
            bout_acc: Counter[tuple] = Counter()
            for ys in ys_list:
                for c in col:
                    sc = perm_sign(c)
                    bout = tuple(block_of[c[y]] for y in ys)
                    bout_acc[bout] += sc
            img_acc: Counter[tuple] = Counter()
            for bout, mult in bout_acc.items():
                if not mult:
                    continue
                zs_list, wt_out = pat_orb[bout]
                w_tot = wt_in * mult * wt_out
                if not w_tot:
                    continue
                for zs in zs_list:
                    img_acc[zs] += w_tot
            pat_out[bxs] = {zs: w for zs, w in img_acc.items() if w}
        tk = {}
        for xs in itertools.permutations(range(n), k):
            d = pat_out.get(tuple(block_of[x] for x in xs))
            if d:
                tk[xs] = d
        tables[k] = tk

    g = abs(tables[0])
    for k in range(1, max_v + 1):
        for d in tables[k].values():
            for w in d.values():
                g = math.gcd(g, abs(w))
    if g > 1:
        tables[0] //= g
        for k in range(1, max_v + 1):
            tables[k] = {xs: {zs: w // g for zs, w in d.items()} for xs, d in tables[k].items()}
    _RCR_CACHE[cache_key] = tables
    return tables


# --- F_2^2 character-basis algebra (m = 4) ---


def f22_mul_side(w1: tuple[int, ...], w2: tuple[int, ...]) -> tuple[int, ...]:
    res = list(w1)
    for ell in w2:
        if res and (res[-1] // 4) == (ell // 4):
            ng = (res[-1] % 4) ^ (ell % 4)
            if ng == 0:
                res.pop()
            else:
                res[-1] = (res[-1] // 4) * 4 + ng
        else:
            res.append(ell)
    return tuple(res)


def f22_sector(w) -> int:
    x = 0
    for ell in w[0]:
        x ^= ell % 4
    for ell in w[1]:
        x ^= ell % 4
    return 0 if x == 0 else (1 if x == 1 else -1)


def f22_moment_key(a: tuple[int, ...], b: tuple[int, ...]):
    best = None
    for s3 in itertools.permutations((1, 2, 3)):
        cmap = (0, s3[0], s3[1], s3[2])
        for sa, sb in ((a, b), (b, a)):
            for ra, rb in ((sa, sb), (sa[::-1], sb[::-1])):
                xm: dict[int, int] = {}
                ca = tuple(xm.setdefault(ell // 4, len(xm)) * 4 + cmap[ell % 4] for ell in ra)
                cb = tuple(xm.setdefault(ell // 4, len(xm)) * 4 + cmap[ell % 4] for ell in rb)
                cand = (ca, cb)
                if best is None or cand < best:
                    best = cand
    return best


def f22_proj_word(label, w, sn_tables):
    """Apply exact positive (R C R) * P_color * P_swap projection to an F_2^2 word."""
    sec, lam, c_irrep, sw = label
    tabs = sn_tables[lam]
    if sec == 0:
        if c_irrep == "triv":
            c_maps = [((0, s[0], s[1], s[2]), 1) for s in itertools.permutations((1, 2, 3))]
        elif c_irrep == "sign":
            c_maps = [
                ((0, 1, 2, 3), 1),
                ((0, 1, 3, 2), -1),
                ((0, 2, 1, 3), -1),
                ((0, 2, 3, 1), 1),
                ((0, 3, 1, 2), 1),
                ((0, 3, 2, 1), -1),
            ]
        elif c_irrep == "std":
            c_maps = [
                ((0, s[0], s[1], s[2]), 2 if s[0] == 1 else -1) for s in itertools.permutations((1, 2, 3))
            ]
        else:
            raise ValueError(f"unknown F_2^2 c_irrep {c_irrep!r}")
    elif sec == 1:
        if c_irrep not in (1, -1):
            raise ValueError(f"unknown F_2^2 sector-1 c_irrep {c_irrep!r}")
        c_maps = [((0, 1, 2, 3), 1), ((0, 1, 3, 2), c_irrep)]
    else:
        raise ValueError(f"unknown F_2^2 sector {sec!r}")

    acc: Counter[tuple] = Counter()
    for ww, swc in ((w, 1), ((w[1], w[0]), sw)):
        xs: list[int] = []
        for ell in ww[0] + ww[1]:
            x = ell // 4
            if x not in xs:
                xs.append(x)
        k = len(xs)
        if k == 0:
            if not tabs[0]:
                continue
            sn_imgs = [((), tabs[0])]
        else:
            d_sn = tabs[k].get(tuple(xs))
            if not d_sn:
                continue
            sn_imgs = list(d_sn.items())
        a_vidx = tuple(xs.index(ell // 4) for ell in ww[0])
        a_g = tuple(ell % 4 for ell in ww[0])
        b_vidx = tuple(xs.index(ell // 4) for ell in ww[1])
        b_g = tuple(ell % 4 for ell in ww[1])
        for cmap, cc in c_maps:
            c_tot = swc * cc
            ag_m = tuple(cmap[g] for g in a_g)
            bg_m = tuple(cmap[g] for g in b_g)
            for img, swt in sn_imgs:
                na = tuple(img[vi] * 4 + g for vi, g in zip(a_vidx, ag_m))
                nb = tuple(img[vi] * 4 + g for vi, g in zip(b_vidx, bg_m))
                acc[(na, nb)] += c_tot * swt
    return {k: v for k, v in acc.items() if v != 0}


# --- Z_m character-basis algebra (m = 3, 5, 6) ---


def zm_mul_side(m: int, w1, w2):
    res = list(w1)
    for x, e in w2:
        if res and res[-1][0] == x:
            ne = (res[-1][1] + e) % m
            if ne == 0:
                res.pop()
            else:
                res[-1] = (x, ne)
        else:
            res.append((x, e))
    return tuple(res)


def zm_dag_side(m: int, w):
    return tuple((x, m - e) for x, e in reversed(w))


def zm_scale_side(m: int, w, mult: int):
    return tuple((x, (e * mult) % m) for x, e in w)


def zm_charge(m: int, w) -> int:
    return (sum(e for _, e in w[0]) + sum(e for _, e in w[1])) % m


def zm_moment_key(m: int, a, b, units):
    best = None
    for mult in units:
        ma = zm_scale_side(m, a, mult)
        mb = zm_scale_side(m, b, mult)
        for sa, sb in ((ma, mb), (mb, ma)):
            for ra, rb in ((sa, sb), (zm_dag_side(m, sa), zm_dag_side(m, sb))):
                xm: dict[int, int] = {}
                ca = tuple((xm.setdefault(x, len(xm)), e) for x, e in ra)
                cb = tuple((xm.setdefault(x, len(xm)), e) for x, e in rb)
                cand = (ca, cb)
                if best is None or cand < best:
                    best = cand
    return best


def zm_proj_word(m: int, label, w, sn_tables):
    """Apply exact positive (R C R) * P_color * P_swap projection to a Z_m word."""
    sec, lam, c_irrep, sw = label
    tabs = sn_tables[lam]
    if m == 3 and sec == 0:
        if c_irrep not in (1, -1):
            raise ValueError(f"invalid Z_3 c_irrep {c_irrep}")
        mults = [(1, 1), (2, c_irrep)]
    elif m == 5 and sec == 0:
        if c_irrep == 0:
            mults = [(1, 1), (2, 1), (4, 1), (3, 1)]
        elif c_irrep == 1:
            mults = [(1, 1), (2, -1), (4, 1), (3, -1)]
        elif c_irrep == 2:
            mults = [(1, 1), (4, -1)]
        else:
            raise ValueError(f"invalid Z_5 c_irrep {c_irrep}")
    elif m == 6 and sec in (0, 3):
        if c_irrep not in (1, -1):
            raise ValueError(f"invalid Z_6 c_irrep {c_irrep}")
        mults = [(1, 1), (5, c_irrep)]
    else:
        if c_irrep != 0:
            raise ValueError(f"invalid non-invariant sector c_irrep {c_irrep}")
        mults = [(1, 1)]

    acc: Counter[tuple] = Counter()
    for ww, swc in ((w, 1), ((w[1], w[0]), sw)):
        xs: list[int] = []
        for x, _ in ww[0] + ww[1]:
            if x not in xs:
                xs.append(x)
        k = len(xs)
        if k == 0:
            if not tabs[0]:
                continue
            sn_imgs = [((), tabs[0])]
        else:
            d_sn = tabs[k].get(tuple(xs))
            if not d_sn:
                continue
            sn_imgs = list(d_sn.items())
        a_vidx = tuple(xs.index(x) for x, _ in ww[0])
        b_vidx = tuple(xs.index(x) for x, _ in ww[1])
        for mult, mc in mults:
            c_tot = swc * mc
            a_e = tuple((e * mult) % m for _, e in ww[0])
            b_e = tuple((e * mult) % m for _, e in ww[1])
            for img, swt in sn_imgs:
                na = tuple((img[vi], e) for vi, e in zip(a_vidx, a_e))
                nb = tuple((img[vi], e) for vi, e in zip(b_vidx, b_e))
                acc[(na, nb)] += c_tot * swt
    return {k: v for k, v in acc.items() if v != 0}


def verify_unitary_bundle_phase5(bundle: dict) -> dict:
    """Zero-float exact verifier for a Phase 5 unitary character-basis SOS bundle.

    Checks EVERY point in `bundle["points"]`:
      1. Rejects any floats in payload.
      2. Reconstructs exact positive R C R Young projector tables for the blocks.
      3. Verifies every basis word is a valid reduced word in its declared charge sector.
      4. Verifies every integer Gram block passes exact fraction-free Bareiss `ldl_psd_integer`.
      5. Expands sum_b sum_{i,j} G^{(b)}_{ij} u_i^* (P_b u_j) / D with ZERO floats and checks
         EXACT ZERO REMAINDER against lambda * 1 - W_{n, m}(p) across EVERY moment orbit.
    """
    reject_floats(bundle, "unitary_bundle")
    n = int(bundle["n"])
    m = int(bundle["m"])
    group = bundle["group"]
    if group not in ("f22", "z3", "z5", "z6"):
        raise ValueError(f"unsupported unitary group {group!r}")
    if group == "f22" and m != 4:
        raise ValueError("f22 requires m == 4")
    if group.startswith("z") and m != int(group[1:]):
        raise ValueError(f"group {group} inconsistent with m={m}")

    layout_json = bundle["blocks"]
    used_lams = {tuple(b["lam"]) for b in layout_json}
    max_v = int(bundle["max_v"])
    sn_tables = {lam: build_exact_rcr_tables(n, lam, max_v) for lam in used_lams}
    units = tuple(u for u in range(1, m) if math.gcd(u, m) == 1) if group != "f22" else ()

    # Precompute exact orbit expansion table per block (independent of p!)
    blk_specs = []
    mk_cache: dict[tuple, tuple] = {}
    for blk in layout_json:
        sec = int(blk["sec"])
        lam = tuple(int(v) for v in blk["lam"])
        c_irrep = blk["c_irrep"]
        sw = int(blk["sw"])
        if sw not in (1, -1):
            raise ValueError(f"invalid swap parity {sw}")
        label = (sec, lam, c_irrep, sw)
        raw_words = blk["basis_words"]
        if group == "f22":
            words = [(tuple(int(e) for e in w[0]), tuple(int(e) for e in w[1])) for w in raw_words]
            for w in words:
                if f22_sector(w) != sec:
                    raise ValueError(f"word {w} has wrong F_2^2 sector (expected {sec})")
                for side in w:
                    for ell in side:
                        if not (0 <= ell < 4 * n) or (ell % 4) == 0:
                            raise ValueError(f"invalid F_2^2 letter {ell}")
        else:
            words = [
                (
                    tuple((int(x), int(e)) for x, e in w[0]),
                    tuple((int(x), int(e)) for x, e in w[1]),
                )
                for w in raw_words
            ]
            for w in words:
                if zm_charge(m, w) != sec:
                    raise ValueError(f"word {w} has wrong Z_{m} charge (expected {sec})")
                for side in w:
                    for x, e in side:
                        if not (0 <= x < n and 1 <= e < m):
                            raise ValueError(f"invalid Z_{m} letter {(x, e)}")

        k = len(words)
        proj_cols = [
            f22_proj_word(label, w, sn_tables) if group == "f22" else zm_proj_word(m, label, w, sn_tables)
            for w in words
        ]
        # Build exact upper-triangle entry polynomials P_{ij} for i <= j (indexed by j*(j+1)//2 + i).
        # Because P_label = (R C R) * P_color * P_swap is Hermitian PSD in C[G] and moment keys
        # are closed under dagger, (u_j^* P u_i) has the identical moment-orbit expansion as (u_i^* P u_j).
        upper_polys = []
        words_dag = [
            (w[0][::-1], w[1][::-1]) if group == "f22" else (zm_dag_side(m, w[0]), zm_dag_side(m, w[1]))
            for w in words
        ]
        for j in range(k):
            col = proj_cols[j]
            for i in range(j + 1):
                ui_a_dag, ui_b_dag = words_dag[i]
                pol: Counter[tuple] = Counter()
                for v, cv in col.items():
                    if group == "f22":
                        pa = f22_mul_side(ui_a_dag, v[0])
                        pb = f22_mul_side(ui_b_dag, v[1])
                        ek = mk_cache.get((pa, pb))
                        if ek is None:
                            ek = f22_moment_key(pa, pb)
                            mk_cache[(pa, pb)] = ek
                    else:
                        pa = zm_mul_side(m, ui_a_dag, v[0])
                        pb = zm_mul_side(m, ui_b_dag, v[1])
                        ek = mk_cache.get((pa, pb))
                        if ek is None:
                            ek = zm_moment_key(m, pa, pb, units)
                            mk_cache[(pa, pb)] = ek
                    pol[ek] += cv
                upper_polys.append({ek: cv for ek, cv in pol.items() if cv})
        blk_specs.append((k, upper_polys))

    # Build exact game operator coefficients in the moment-orbit basis
    id_key = ((), ())
    if group == "f22":
        diag_key = f22_moment_key((1,), (1,))
        off_key = f22_moment_key((1,), (5,))
    else:
        zm_diag_keys = [zm_moment_key(m, ((0, e),), ((0, m - e),), units) for e in range(1, m)]
        zm_off_keys = [zm_moment_key(m, ((0, e),), ((1, m - e),), units) for e in range(1, m)]

    point_reports = []
    for pt in bundle["points"]:
        p_frac = parse_fraction(pt["p"])
        lam_frac = parse_fraction(pt["lambda"])
        gram_list = pt["grams"]
        if len(gram_list) != len(blk_specs):
            raise ValueError(f"expected {len(blk_specs)} Gram blocks, got {len(gram_list)}")

        acc: dict[tuple, Fraction] = defaultdict(Fraction)
        total_rank = 0
        for b_idx, ((k, upper_polys), g_entry) in enumerate(zip(blk_specs, gram_list)):
            upper = g_entry["upper_triangle"]
            den = g_entry["denominator"]
            if isinstance(den, bool) or not isinstance(den, int) or den <= 0:
                raise ValueError(f"Gram block {b_idx} denominator must be a positive integer")
            if len(upper) != k * (k + 1) // 2:
                raise ValueError(f"Gram block {b_idx} upper_triangle length mismatch at p={p_frac}")
            G_int = [[0] * k for _ in range(k)]
            pos = 0
            for j in range(k):
                for i in range(j + 1):
                    val = upper[pos]
                    if isinstance(val, bool) or not isinstance(val, int):
                        raise ValueError(f"Gram block {b_idx} must contain exact integers")
                    G_int[i][j] = G_int[j][i] = val
                    pos += 1
            ok, msg, rk = ldl_psd_integer(G_int)
            if not ok:
                raise ValueError(f"Gram block {b_idx} at p={p_frac} failed exact integer LDL^T: {msg}")
            total_rank += rk
            blk_acc: Counter[tuple] = Counter()
            pos = 0
            for j in range(k):
                for i in range(j + 1):
                    mult = (1 if i == j else 2) * upper[pos]
                    if mult:
                        for ek, cv in upper_polys[pos].items():
                            blk_acc[ek] += mult * cv
                    pos += 1
            for ek, num in blk_acc.items():
                if num:
                    acc[ek] += Fraction(num, den)

        # Build exact target: lambda * 1 - W_{n, m}(p)
        target: dict[tuple, Fraction] = defaultdict(Fraction)
        target[id_key] += lam_frac - ((1 - p_frac) * Fraction(m - 1, m) + p_frac * Fraction(1, m))
        if group == "f22":
            target[diag_key] -= p_frac * Fraction(3, 4)
            target[off_key] += (1 - p_frac) * Fraction(3, 4)
        else:
            for dk in zm_diag_keys:
                target[dk] -= p_frac * Fraction(1, m)
            for ok_k in zm_off_keys:
                target[ok_k] += (1 - p_frac) * Fraction(1, m)

        all_keys = set(acc) | set(target)
        for ek in all_keys:
            lhs_val = acc.get(ek, Fraction(0))
            rhs_val = target.get(ek, Fraction(0))
            if lhs_val != rhs_val:
                raise ValueError(
                    f"ZERO-REMAINDER CHECK FAILED at (n={n}, m={m}, p={p_frac}) orbit {ek}: "
                    f"lhs={lhs_val} != rhs={rhs_val}"
                )

        sv = synchronous_quantum_value(n, m, p_frac)
        dv = dumping_value(n, m, p_frac)
        point_reports.append(
            {
                "p": str(p_frac),
                "lambda": str(lam_frac),
                "total_rank": total_rank,
                "synchronous_value": str(sv),
                "dumping_value": str(dv),
                "is_tight_sync": lam_frac == sv,
                "gap_above_max_sd": str(lam_frac - max(sv, dv)),
            }
        )

    return {
        "verified": True,
        "n": n,
        "m": m,
        "group": group,
        "level": bundle.get("level", ""),
        "num_blocks": len(blk_specs),
        "points": point_reports,
    }


def verify_chord_envelope(n: int, m: int, certified_points: list[tuple[Fraction, Fraction]]) -> dict:
    """Verify exact convexity chord upper bounds from certified (p, lambda) points.

    Since omega_qc(n, m; p) is convex in p and omega_qc(n, m; 1) = 1 = S_{n, m}(1),
    any certified point (p_tight, S_{n, m}(p_tight)) certifies omega_qc = S_{n, m} on [p_tight, 1].
    """
    pts = sorted((parse_fraction(p), parse_fraction(lam)) for p, lam in certified_points)
    if not pts:
        raise ValueError("certified_points cannot be empty")
    tight_sync_ps = [p for p, lam in pts if lam == synchronous_quantum_value(n, m, p)]
    p_tight = min(tight_sync_ps) if tight_sync_ps else None
    p_bj = threshold_p(n, m)
    return {
        "n": n,
        "m": m,
        "p_bj": str(p_bj),
        "p_tight": str(p_tight) if p_tight is not None else None,
        "reduction_ratio_exact": str(p_bj / p_tight) if p_tight is not None else None,
        "certified_sync_interval": [str(p_tight), "1"] if p_tight is not None else None,
    }


def verify_phase2_3_baselines() -> dict:
    """Exact baseline reproduction gate (Bolduc-Jennings Thms 4.3.2 & 4.4.6 + Phases 2-4 anchors)."""
    checks = {
        "bj_th_5_3": threshold_p(5, 3) == Fraction(7, 19),
        "bj_th_6_3": threshold_p(6, 3) == Fraction(3, 8),
        "bj_th_7_3": threshold_p(7, 3) == Fraction(11, 29),
        "bj_th_5_4": threshold_p(5, 4) == Fraction(3, 11),
        "bj_th_6_4": threshold_p(6, 4) == Fraction(2, 7),
        "bj_th_7_4": threshold_p(7, 4) == Fraction(5, 17),
        "bj_th_7_5": threshold_p(7, 5) == Fraction(3, 13),
        "bj_th_7_6": threshold_p(7, 6) == Fraction(2, 11),
        "phase2_5_3_pc": crossing_p(5, 3) == Fraction(5, 29)
        and synchronous_quantum_value(5, 3, Fraction(5, 29)) == Fraction(25, 29)
        and dumping_value(5, 3, Fraction(5, 29)) == Fraction(25, 29),
        "phase3_5_4_pc": crossing_p(5, 4) == Fraction(5, 53)
        and synchronous_quantum_value(5, 4, Fraction(5, 53)) == Fraction(50, 53)
        and dumping_value(5, 4, Fraction(5, 53)) == Fraction(50, 53),
        "phase4_6_3_pc": crossing_p(6, 3) == Fraction(6, 31)
        and synchronous_quantum_value(6, 3, Fraction(6, 31)) == Fraction(26, 31),
        "phase4_7_3_pc": crossing_p(7, 3) == Fraction(7, 34)
        and krs_phase_transition_n(3) == 7,
    }
    if not all(checks.values()):
        failed = [k for k, v in checks.items() if not v]
        raise ValueError(f"baseline checks failed: {failed}")
    return {"verified": True, "checks": checks}
