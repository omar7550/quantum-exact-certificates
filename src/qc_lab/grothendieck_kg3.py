"""Exact, zero-float certificate for upper bounds on the order-three Grothendieck constant K_G(3).

Background
----------
For a real matrix ``M`` let ``C(M) = max_{a, b in {+-1}} a^T M b`` and let ``Q_d(M)`` be the
maximum of ``sum_ij M_ij <x_i, y_j>`` over unit vectors of ``R^d``. Then
``K_G(3) = sup_M Q_3(M) / C(M)``; ``1 / K_G(3)`` is the critical visibility of two-qubit Werner
states under projective measurements (Acin, Gisin and Toner 2006).

Designolle, Iommazzo, Besancon, Knebel, Gelss and Pokutta (PRR 5, 043059, 2023; "DIB23")
published a finite local model: for the 406 rational Bloch vectors ``v_x`` of their polyhedron
``pol406`` (BellPolytopes.jl, recipe Su3Su3I), the correlation matrix ``w_D (<v_x, v_y>)`` is
local, with ``w_D = (173/250) / (1 + sqrt(upsilon))`` and ``upsilon`` an exact rational of their
supplement. With the exact squared inradius ``eta^2`` of ``P = conv(+-v_x)`` this gives
``K_G(3) <= 1 / (w_D eta^2) = 1.45463...``. Pokutta (lemmata 2611.00009, Nov 2026) averaged a
Haar-random rotation and obtained ``K_G(3) < 1.451263576`` from the same model, using only the
inradius of ``P``.

This module certifies the sharper bound obtained from the *actual* geometry of ``P``:

    K_G(3) <= ( 1/w_D + K_G * sigma_a * sigma_b ) / lambda,
    lambda  = c_b * alpha + c_a * beta - c_a * c_b,
    sigma_a^2 = E|v(z) - c_a z|^2,   sigma_b^2 = E(rho(z) - c_b)^2,

where ``z`` is uniform on the sphere, ``v(z)`` is a vertex of ``P`` maximizing ``<v, z>``,
``rho(z) = max{t : t z in P}``, ``alpha = E h_P(z)`` (mean support function), ``beta = E rho(z)``
(mean radial function), ``c_a, c_b`` are free positive scalars and ``K_G <= pi/(2 ln(1+sqrt 2))``
is Krivine's bound on the real Grothendieck constant. The proof is in
``docs/kg3_upper_bound_note.md``. A second, Krivine-free variant (Pokutta's three-dimensional
deviation estimate with the exact means) is also certified.

Everything below is exact: ``fractions.Fraction`` and integers, with outward-rounded dyadic
intervals (``DyadicInterval``) for the convergent series. There is no floating-point arithmetic
in any verification path. The mean values are exact integrals of rational functions over the
1620 facet cones and the 4860 normal-cone triangles of ``P``; they are bracketed by truncated
binomial series whose tails are bounded explicitly, and ``pi`` is bracketed by Machin's formula.
"""

from __future__ import annotations

import hashlib
import struct
from dataclasses import dataclass
from fractions import Fraction
from math import comb, factorial, gcd, isqrt
from typing import Iterable, Sequence

Vec = tuple[Fraction, Fraction, Fraction]

# Dyadic precision (bits) of the interval arithmetic used for the series.
PREC_BITS = 320

# Published comparison values (decimal strings, compared exactly as rationals).
POKUTTA_2611_UPPER = Fraction("1.451263576")
POKUTTA_2611_LOWER = Fraction("1.4397098471655953")
DIB23_V0 = Fraction(173, 250)


# --------------------------------------------------------------------------------------------
# Dyadic interval arithmetic (exact integers scaled by 2^-PREC_BITS, outward rounding)
# --------------------------------------------------------------------------------------------


def _floor_scaled(x: Fraction, bits: int = PREC_BITS) -> int:
    return (x.numerator << bits) // x.denominator


def _ceil_scaled(x: Fraction, bits: int = PREC_BITS) -> int:
    return -((-x.numerator << bits) // x.denominator)


class DyadicInterval:
    """Closed interval ``[lo, hi] * 2^-PREC_BITS`` with integer endpoints and outward rounding.

    Every operation returns an interval that contains all values of the exact operation on
    members of the operands, so a chain of operations encloses the exact result.
    """

    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int) -> None:
        if lo > hi:
            raise ValueError("empty dyadic interval")
        self.lo = lo
        self.hi = hi

    @classmethod
    def of(cls, x: Fraction | int) -> "DyadicInterval":
        q = Fraction(x)
        return cls(_floor_scaled(q), _ceil_scaled(q))

    @classmethod
    def zero(cls) -> "DyadicInterval":
        return cls(0, 0)

    def __add__(self, other: "DyadicInterval") -> "DyadicInterval":
        return DyadicInterval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "DyadicInterval") -> "DyadicInterval":
        return DyadicInterval(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "DyadicInterval":
        return DyadicInterval(-self.hi, -self.lo)

    def __mul__(self, other: "DyadicInterval") -> "DyadicInterval":
        products = (self.lo * other.lo, self.lo * other.hi, self.hi * other.lo, self.hi * other.hi)
        return DyadicInterval(min(products) >> PREC_BITS, -((-max(products)) >> PREC_BITS))

    def scale(self, q: Fraction | int) -> "DyadicInterval":
        """Multiply by an exact rational constant."""
        q = Fraction(q)
        a, b = self.lo * q.numerator, self.hi * q.numerator
        lo, hi = (a, b) if q >= 0 else (b, a)
        d = q.denominator
        return DyadicInterval(lo // d, -((-hi) // d))

    def lower(self) -> Fraction:
        return Fraction(self.lo, 1 << PREC_BITS)

    def upper(self) -> Fraction:
        return Fraction(self.hi, 1 << PREC_BITS)

    def contains(self, q: Fraction) -> bool:
        return self.lower() <= q <= self.upper()

    def __repr__(self) -> str:  # pragma: no cover - debugging aid
        return f"DyadicInterval({float(self.lower())!r}, {float(self.upper())!r})"


# --------------------------------------------------------------------------------------------
# Rigorous constants: square roots, pi, ln(1 + sqrt 2)
# --------------------------------------------------------------------------------------------


def sqrt_lower(x: Fraction, bits: int = PREC_BITS) -> Fraction:
    """Largest multiple ``s`` of ``2^-bits`` with ``s^2 <= x`` (x >= 0)."""
    if x < 0:
        raise ValueError("sqrt of a negative number")
    n = (x.numerator << (2 * bits)) // x.denominator
    return Fraction(isqrt(n), 1 << bits)


def sqrt_upper(x: Fraction, bits: int = PREC_BITS) -> Fraction:
    """A multiple ``s`` of ``2^-bits`` with ``s^2 >= x`` and ``s - sqrt(x) <= 2^-bits``."""
    if x < 0:
        raise ValueError("sqrt of a negative number")
    n = (x.numerator << (2 * bits)) // x.denominator
    r = isqrt(n)
    if r * r * x.denominator == x.numerator << (2 * bits):
        return Fraction(r, 1 << bits)
    return Fraction(r + 1, 1 << bits)


def _arctan_inverse_bounds(m: int, terms: int) -> tuple[Fraction, Fraction]:
    """Bracket arctan(1/m), m >= 2, by consecutive partial sums of the alternating series."""
    x = Fraction(1, m)
    partial = Fraction(0)
    sums = []
    for k in range(terms + 1):
        partial += (-1) ** k * x ** (2 * k + 1) / (2 * k + 1)
        sums.append(partial)
    a, b = sums[-2], sums[-1]
    return (min(a, b), max(a, b))


def pi_bounds(terms: int = 80) -> tuple[Fraction, Fraction]:
    """Rational bounds ``pi_lo < pi < pi_hi`` from Machin's formula pi = 16 atan(1/5) - 4 atan(1/239)."""
    a_lo, a_hi = _arctan_inverse_bounds(5, terms)
    b_lo, b_hi = _arctan_inverse_bounds(239, terms)
    return 16 * a_lo - 4 * b_hi, 16 * a_hi - 4 * b_lo


def ln_one_plus_sqrt2_lower(terms: int = 120) -> Fraction:
    """Lower bound on ln(1 + sqrt 2) = 2 atanh(sqrt(2) - 1) (positive series, truncated)."""
    t = sqrt_lower(Fraction(2)) - 1  # t <= sqrt(2) - 1, atanh increasing
    total = Fraction(0)
    for k in range(terms):
        total += t ** (2 * k + 1) / (2 * k + 1)
    return 2 * total


def krivine_upper() -> Fraction:
    """Rational upper bound on Krivine's constant pi / (2 ln(1 + sqrt 2)) >= K_G (Krivine 1979)."""
    _, pi_hi = pi_bounds()
    raw = pi_hi / (2 * ln_one_plus_sqrt2_lower())
    # Round up to 12 decimals for a readable certified constant.
    scale = 10**12
    return Fraction(-((-raw.numerator * scale) // raw.denominator), scale)


# --------------------------------------------------------------------------------------------
# Inputs: rational vertices, Julia serialization of the floating-point source, rationals
# --------------------------------------------------------------------------------------------


def parse_rational_vertices(text: str) -> list[Vec]:
    """Parse lines ``n/d n/d n/d`` into exact rational 3-vectors."""
    out: list[Vec] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split()
        if len(parts) != 3:
            raise ValueError(f"expected three rationals per line: {line[:80]!r}")
        vec = []
        for part in parts:
            num, _, den = part.partition("/")
            if not den:
                den = "1"
            if not (num.lstrip("-").isdigit() and den.isdigit()):
                raise ValueError(f"not a rational: {part[:80]!r}")
            vec.append(Fraction(int(num), int(den)))
        out.append((vec[0], vec[1], vec[2]))
    return out


def read_julia_float64_matrix(blob: bytes, rows: int, cols: int) -> list[list[Fraction]]:
    """Read the trailing ``rows x cols`` column-major little-endian float64 payload of a Julia
    ``serialize``d ``Matrix{Float64}`` (BellPolytopes.jl ``polyhedra/pol406.dat``).

    The binary doubles are converted to exact rationals (``Fraction(float)`` is exact), so no
    floating-point arithmetic is performed on them.
    """
    if blob[:3] != b"7JL":
        raise ValueError("not a Julia serialization stream")
    need = rows * cols * 8
    if len(blob) < need + 3:
        raise ValueError("payload too short")
    payload = blob[len(blob) - need :]
    flat = struct.unpack("<" + "d" * (rows * cols), payload)
    return [[Fraction(flat[c * rows + r]) for c in range(cols)] for r in range(rows)]


def parse_big_rational(pair: Sequence[str]) -> Fraction:
    """Exact rational from a [numerator, denominator] pair of decimal strings (any length)."""
    def integer(digits: str) -> int:
        if not digits.isascii() or not digits.isdigit():
            raise ValueError("expected unsigned decimal digits")
        value = 0
        for start in range(0, len(digits), 9):
            group = digits[start : start + 9]
            value = value * 10 ** len(group) + int(group)
        return value

    return Fraction(integer(pair[0]), integer(pair[1]))


def sha256_hex(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


# --------------------------------------------------------------------------------------------
# Exact vector helpers
# --------------------------------------------------------------------------------------------


def _sub(p: Vec, q: Vec) -> Vec:
    return (p[0] - q[0], p[1] - q[1], p[2] - q[2])


def _dot(p: Vec, q: Vec) -> Fraction:
    return p[0] * q[0] + p[1] * q[1] + p[2] * q[2]


def _cross(p: Vec, q: Vec) -> Vec:
    return (p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0])


def _scal(c: Fraction, p: Vec) -> Vec:
    return (c * p[0], c * p[1], c * p[2])


def _lcm(*values: int) -> int:
    out = 1
    for v in values:
        out = out * v // gcd(out, v)
    return out


def symmetric_points(vertices: Sequence[Vec]) -> list[Vec]:
    """The point set +-V in the BellPolytopes convention: rows 0..m-1 are V, rows m..2m-1 are -V."""
    return list(vertices) + [(-a, -b, -c) for (a, b, c) in vertices]


# --------------------------------------------------------------------------------------------
# Exact convex-hull certificate
# --------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class FacetData:
    index: tuple[int, int, int]
    normal: Vec  # a_F = (p2 - p1) x (p3 - p1), outward
    offset: Fraction  # beta_F = <a_F, p1> > 0


def verify_hull_facets(points: Sequence[Vec], facets: Sequence[Sequence[int]]) -> list[FacetData]:
    """Certify that ``facets`` is exactly the list of facets of ``conv(points)``.

    Checks, with integer arithmetic only:
      * every point is an exact unit vector and all points are distinct;
      * for each oriented triangle (i, j, k) the plane <a_F, x> = beta_F with
        a_F = (p_j - p_i) x (p_k - p_i) has beta_F > 0 and <a_F, p> < beta_F for every other point,
        so the triangle is a facet whose plane contains exactly three points;
      * the triangles are distinct and their number is 2n - 4.

    By Euler's relation a 3-polytope with n vertices has at most 2n - 4 facets, with equality
    exactly when all facets are triangles, so the list is complete (see the proof note).
    """
    n = len(points)
    for p in points:
        if _dot(p, p) != 1:
            raise ValueError("every point must be an exact unit vector")
    if len(set(points)) != n:
        raise ValueError("points must be distinct")
    if len(facets) != 2 * n - 4:
        raise ValueError(f"expected {2 * n - 4} facets, got {len(facets)}")
    if len({frozenset(f) for f in facets}) != len(facets):
        raise ValueError("facets must be distinct triangles")

    scaled = []
    for p in points:
        d = _lcm(p[0].denominator, p[1].denominator, p[2].denominator)
        scaled.append((p[0].numerator * (d // p[0].denominator), p[1].numerator * (d // p[1].denominator),
                       p[2].numerator * (d // p[2].denominator), d))

    out: list[FacetData] = []
    for f in facets:
        i, j, k = (int(t) for t in f)
        if len({i, j, k}) != 3 or not all(0 <= t < n for t in (i, j, k)):
            raise ValueError(f"bad facet indices {f}")
        p, q, r = points[i], points[j], points[k]
        a = _cross(_sub(q, p), _sub(r, p))
        beta = _dot(a, p)
        if beta <= 0:
            raise ValueError(f"facet {f} is not oriented outward around the origin")
        lcm_den = _lcm(a[0].denominator, a[1].denominator, a[2].denominator, beta.denominator)
        na = tuple(int(c * lcm_den) for c in a)
        nb = int(beta * lcm_den)
        for m, (x, y, z, d) in enumerate(scaled):
            s = na[0] * x + na[1] * y + na[2] * z - nb * d
            if m == i or m == j or m == k:
                if s != 0:
                    raise AssertionError("facet vertex off its plane")  # cannot happen
            elif s >= 0:
                raise ValueError(f"point {m} is not strictly inside facet plane {f}")
        out.append(FacetData((i, j, k), a, beta))
    return out


def exact_eta_squared(facets: Sequence[FacetData]) -> Fraction:
    """Exact squared inradius min_F beta_F^2 / |a_F|^2 of the certified polytope."""
    return min(fd.offset * fd.offset / _dot(fd.normal, fd.normal) for fd in facets)


def vertex_links(n: int, facets: Sequence[FacetData]) -> list[list[int]]:
    """For each vertex, the indices of incident facets in cyclic order (counterclockwise seen
    from outside). Raises unless every link is a single cycle (closed oriented 2-manifold)."""
    nxt: list[dict[int, tuple[int, int]]] = [dict() for _ in range(n)]
    for idx, fd in enumerate(facets):
        i, j, k = fd.index
        for v, a, b in ((i, j, k), (j, k, i), (k, i, j)):
            if a in nxt[v]:
                raise ValueError("edge used twice with the same orientation")
            nxt[v][a] = (b, idx)
    links: list[list[int]] = []
    for v in range(n):
        if not nxt[v]:
            raise ValueError(f"vertex {v} lies on no facet")
        start = next(iter(nxt[v]))
        order: list[int] = []
        cur = start
        while True:
            b, idx = nxt[v][cur]
            order.append(idx)
            cur = b
            if cur == start:
                break
            if len(order) > len(nxt[v]):
                raise ValueError("link is not a cycle")
        if len(order) != len(nxt[v]):
            raise ValueError(f"link of vertex {v} is not a single cycle")
        links.append(order)
    return links


# --------------------------------------------------------------------------------------------
# Series bounds for the mean radial function (facet cones)
# --------------------------------------------------------------------------------------------

# Coefficients of the binomial series used below.
#   (1 - y)^-1   = sum y^k                      (beta = E rho)
#   (1 - y)^-1/2 = sum C(2k,k)/4^k y^k          (E rho^2)
#   (1 - y)^-3/2 = sum (2k+1) C(2k,k)/4^k y^k   (solid angle, check)


def _c_half(k: int) -> Fraction:
    return Fraction(comb(2 * k, k), 4**k)


def _c_three_halves(k: int) -> Fraction:
    return (2 * k + 1) * _c_half(k)


def _simplex_y_moments(e12: DyadicInterval, e13: DyadicInterval, e23: DyadicInterval,
                       kmax: int) -> list[DyadicInterval]:
    """Enclosures of m_k = int_Delta y^k dlambda for y = 2(e12 l1 l2 + e13 l1 l3 + e23 l2 l3).

    Delta is the standard 2-simplex with Lebesgue measure of total mass 1/2, and
    int l1^a l2^b l3^c = a! b! c! / (a+b+c+2)!.
    """
    pw = {}
    for name, val in (("12", e12), ("13", e13), ("23", e23)):
        acc = DyadicInterval.of(1)
        pw[(name, 0)] = acc
        for t in range(1, kmax + 1):
            acc = acc * val
            pw[(name, t)] = acc
    moments = []
    for k in range(kmax + 1):
        total = DyadicInterval.zero()
        for i in range(k + 1):
            for j in range(k + 1 - i):
                l = k - i - j
                coef = Fraction(
                    2**k * factorial(k) * factorial(i + j) * factorial(i + l) * factorial(j + l),
                    factorial(i) * factorial(j) * factorial(l) * factorial(2 * k + 2),
                )
                total = total + (pw[("12", i)] * pw[("13", j)] * pw[("23", l)]).scale(coef)
        moments.append(total)
    return moments


@dataclass(frozen=True)
class FacetSums:
    """Enclosures of 4*pi*E[rho], 4*pi*E[rho^2] and the total solid angle 4*pi (facet cones)."""

    beta_4pi: DyadicInterval
    rho2_4pi: DyadicInterval
    omega: DyadicInterval
    kmax: int


def facet_cone_sums(points: Sequence[Vec], facets: Sequence[FacetData], kmax: int = 8) -> FacetSums:
    """Integrate rho, rho^2 and 1 over every facet cone with explicit series tail bounds.

    For the facet F with unit vertices p1, p2, p3 and plane <a_F, x> = beta_F,
        int_{cone F} rho^s dS = beta_F * int_Delta (1 - y)^{(s-3)/2} dlambda,
    with y = 1 - |sum l_k p_k|^2 in [0, 1 - d_F^2], d_F^2 = beta_F^2 / |a_F|^2.
    The positive series are truncated after k = kmax and the tails are bounded by
    (largest coefficient ratio) * m_{kmax+1} / (1 - r * y_max).
    """
    beta_sum = DyadicInterval.zero()
    rho2_sum = DyadicInterval.zero()
    omega_sum = DyadicInterval.zero()
    for fd in facets:
        p1, p2, p3 = (points[t] for t in fd.index)
        e12 = DyadicInterval.of(1 - _dot(p1, p2))
        e13 = DyadicInterval.of(1 - _dot(p1, p3))
        e23 = DyadicInterval.of(1 - _dot(p2, p3))
        norm2 = _dot(fd.normal, fd.normal)
        d2 = fd.offset * fd.offset / norm2  # squared plane distance, exact
        y_max = 1 - d2
        if not (0 < y_max < Fraction(1, 2)):
            raise ValueError("facet too far from the sphere for the series bounds")
        m = _simplex_y_moments(e12, e13, e23, kmax + 1)
        tail = m[kmax + 1]
        # (1-y)^-1: coefficients 1, tail <= y^{K+1}/(1-y)
        s_beta = DyadicInterval.zero()
        s_rho2 = DyadicInterval.zero()
        s_omega = DyadicInterval.zero()
        for k in range(kmax + 1):
            s_beta = s_beta + m[k]
            s_rho2 = s_rho2 + m[k].scale(_c_half(k))
            s_omega = s_omega + m[k].scale(_c_three_halves(k))
        t_beta = tail.scale(1 / (1 - y_max))
        t_rho2 = tail.scale(_c_half(kmax + 1) / (1 - y_max))
        t_omega = tail.scale(_c_three_halves(kmax + 1) / (1 - Fraction(3, 2) * y_max))
        s_beta = DyadicInterval(s_beta.lo, s_beta.hi + t_beta.hi)
        s_rho2 = DyadicInterval(s_rho2.lo, s_rho2.hi + t_rho2.hi)
        s_omega = DyadicInterval(s_omega.lo, s_omega.hi + t_omega.hi)
        beta_sum = beta_sum + s_beta.scale(fd.offset)
        rho2_sum = rho2_sum + s_rho2.scale(fd.offset)
        omega_sum = omega_sum + s_omega.scale(fd.offset)
    return FacetSums(beta_sum, rho2_sum, omega_sum, kmax)


# --------------------------------------------------------------------------------------------
# Series bounds for the mean support function (normal cones of the vertices)
# --------------------------------------------------------------------------------------------


def _simplex_x_moments(a: DyadicInterval, b: DyadicInterval, c: DyadicInterval,
                       kmax: int) -> list[DyadicInterval]:
    """Enclosures of I_k = int_Delta x^k dlambda for x = A l1^2 + 2 B l1 l2 + C l2^2."""
    pa, pb, pc = [DyadicInterval.of(1)], [DyadicInterval.of(1)], [DyadicInterval.of(1)]
    for _ in range(kmax):
        pa.append(pa[-1] * a)
        pb.append(pb[-1] * b)
        pc.append(pc[-1] * c)
    out = []
    for k in range(kmax + 1):
        total = DyadicInterval.zero()
        for i in range(k + 1):
            for j in range(k + 1 - i):
                l = k - i - j
                coef = Fraction(
                    factorial(k) * 2**j * factorial(2 * i + j) * factorial(j + 2 * l),
                    factorial(i) * factorial(j) * factorial(l) * factorial(2 * k + 2),
                )
                total = total + (pa[i] * pb[j] * pc[l]).scale(coef)
        out.append(total)
    return out


@dataclass(frozen=True)
class CellSums:
    """Enclosures of 4*pi*E[h_P] and of the total solid angle 4*pi (vertex normal cones)."""

    alpha_4pi: DyadicInterval
    omega: DyadicInterval
    triangles: int
    nmax: int


def normal_cone_sums(points: Sequence[Vec], facets: Sequence[FacetData],
                     links: Sequence[Sequence[int]], nmax: int = 9) -> CellSums:
    """Integrate h_P = <v, z> over the normal cone of every vertex v.

    The normal cone of v is spanned by the facet normals a_F (F containing v). Its gnomonic
    image on the plane <v, q> = 1 is the polygon with corners q_F = a_F / beta_F (the facet of
    the polar polytope dual to v), and int_{cone} <v, z> dS = int_polygon |q|^-4 dA. The polygon
    is fanned from v; on the fan triangle (v, q_1, q_2) one has |q|^2 = 1 + x with
    x = |l1 (q_1 - v) + l2 (q_2 - v)|^2 in [0, max(|q_1 - v|^2, |q_2 - v|^2)], and the
    alternating series of (1 + x)^-2 and (1 + x)^-3/2 are bracketed by consecutive partial sums.
    """
    if nmax % 2 == 0:
        raise ValueError("nmax must be odd (lower bracket ends on an odd partial sum)")
    alpha_sum = DyadicInterval.zero()
    omega_sum = DyadicInterval.zero()
    triangles = 0
    for v_idx, link in enumerate(links):
        v = points[v_idx]
        corners = []
        for f_idx in link:
            fd = facets[f_idx]
            if v_idx not in fd.index:
                raise ValueError("link facet does not contain its vertex")
            corners.append(_scal(1 / fd.offset, fd.normal))
        for t in range(len(corners)):
            q1, q2 = corners[t], corners[(t + 1) % len(corners)]
            u1, u2 = _sub(q1, v), _sub(q2, v)
            two_area = _dot(v, _cross(u1, u2))
            if two_area <= 0:
                raise ValueError("normal-cone fan triangle is not positively oriented")
            a_ex, b_ex, c_ex = _dot(u1, u1), _dot(u1, u2), _dot(u2, u2)
            if max(a_ex, c_ex) > Fraction(1, 2):
                raise ValueError("normal cone too wide for the series bounds")
            moments = _simplex_x_moments(DyadicInterval.of(a_ex), DyadicInterval.of(b_ex),
                                         DyadicInterval.of(c_ex), nmax)
            # partial sums S_n = sum_{k<=n} (-1)^k t_k I_k; S_odd <= integral <= S_even
            low_a = DyadicInterval.zero()
            low_o = DyadicInterval.zero()
            for k in range(nmax + 1):
                low_a = low_a + moments[k].scale((-1) ** k * (k + 1))
                low_o = low_o + moments[k].scale((-1) ** k * _c_three_halves(k))
            up_a = DyadicInterval.zero()
            up_o = DyadicInterval.zero()
            for k in range(nmax):
                up_a = up_a + moments[k].scale((-1) ** k * (k + 1))
                up_o = up_o + moments[k].scale((-1) ** k * _c_three_halves(k))
            if low_a.lo > up_a.hi or low_o.lo > up_o.hi:
                raise AssertionError("inconsistent alternating-series bracket")
            alpha_sum = alpha_sum + DyadicInterval(low_a.lo, up_a.hi).scale(two_area)
            omega_sum = omega_sum + DyadicInterval(low_o.lo, up_o.hi).scale(two_area)
            triangles += 1
    return CellSums(alpha_sum, omega_sum, triangles, nmax)


# --------------------------------------------------------------------------------------------
# Upper bounds on K_G(3)
# --------------------------------------------------------------------------------------------


def _round_down(q: Fraction, digits: int) -> Fraction:
    s = 10**digits
    return Fraction((q.numerator * s) // q.denominator, s)


def _round_up(q: Fraction, digits: int) -> Fraction:
    s = 10**digits
    return Fraction(-((-q.numerator * s) // q.denominator), s)


@dataclass(frozen=True)
class GeometryBounds:
    alpha_lo: Fraction  # E h_P >= alpha_lo
    beta_lo: Fraction  # E rho >= beta_lo
    rho2_hi: Fraction  # E rho^2 <= rho2_hi
    eta_lo: Fraction  # inradius >= eta_lo
    pi_lo: Fraction
    pi_hi: Fraction


def geometry_bounds(sums_f: FacetSums, sums_c: CellSums, eta2: Fraction) -> GeometryBounds:
    pi_lo, pi_hi = pi_bounds()
    four_lo, four_hi = 4 * pi_lo, 4 * pi_hi
    # Solid-angle checks: each decomposition must reproduce 4*pi (up to its rigorous bracket).
    for name, om in (("facet cones", sums_f.omega), ("normal cones", sums_c.omega)):
        if not (om.lower() <= four_hi and om.upper() >= four_lo):
            raise ValueError(f"solid angle of the {name} does not bracket 4*pi")
        if om.upper() - four_lo > Fraction(1, 10**15):
            raise ValueError(f"solid angle bracket of the {name} is too wide")
    return GeometryBounds(
        alpha_lo=sums_c.alpha_4pi.lower() / four_hi,
        beta_lo=sums_f.beta_4pi.lower() / four_hi,
        rho2_hi=sums_f.rho2_4pi.upper() / four_lo,
        eta_lo=sqrt_lower(eta2),
        pi_lo=pi_lo,
        pi_hi=pi_hi,
    )


def inverse_visibility_upper(upsilon: Fraction, v0: Fraction = DIB23_V0) -> Fraction:
    """Upper bound on 1/w_D = (1 + sqrt(upsilon)) / v0."""
    return (1 + sqrt_upper(upsilon)) / v0


@dataclass(frozen=True)
class UpperBound:
    value: Fraction  # certified: K_G(3) <= value
    lam: Fraction
    sigma_a2: Fraction
    sigma_b2: Fraction
    c_a: Fraction
    c_b: Fraction
    epsilon: Fraction
    krivine: Fraction | None
    winv: Fraction


def l2_rotation_bound(g: GeometryBounds, winv_hi: Fraction, epsilon: Fraction,
                      c_a: Fraction, c_b: Fraction, krivine_hi: Fraction) -> UpperBound:
    """K_G(3) <= (1/w + K * sigma_a sigma_b) / lambda for every model polytope whose 406 unit
    vertices lie within ``epsilon`` of the certified ones (Theorem 1 of the proof note).

    With a' the nearest-vertex map composed with the perturbation and b' = (1 - eps/eta) rho z,
    the scalars are c_a and (1 - eps/eta) c_b, so
        lambda    >= (1 - eps/eta) (c_b (alpha - eps) + c_a beta - c_a c_b),
        sigma_a^2 <= 1 - 2 c_a (alpha - eps) + c_a^2,
        sigma_b^2 <= E rho^2 - 2 c_b beta + c_b^2.
    """
    if not (0 < c_a <= 1 and 0 < c_b <= 1 and 0 <= epsilon < g.eta_lo):
        raise ValueError("invalid parameters")
    shrink = 1 - epsilon / g.eta_lo
    alpha_eff = g.alpha_lo - epsilon
    lam = shrink * (c_b * alpha_eff + c_a * g.beta_lo - c_a * c_b)
    if lam <= 0:
        raise ValueError("lambda must be positive")
    sigma_a2 = 1 - 2 * c_a * alpha_eff + c_a * c_a
    sigma_b2 = g.rho2_hi - 2 * c_b * g.beta_lo + c_b * c_b
    if sigma_a2 < 0 or sigma_b2 < 0:
        raise ValueError("inconsistent variance bounds")
    err = krivine_hi * sqrt_upper(sigma_a2) * sqrt_upper(sigma_b2)
    value = (winv_hi + err) / lam
    return UpperBound(value, lam, sigma_a2, sigma_b2, c_a, c_b, epsilon, krivine_hi, winv_hi)


def deviation_rotation_bound(g: GeometryBounds, winv_hi: Fraction, epsilon: Fraction,
                             c_a: Fraction, c_b: Fraction) -> UpperBound:
    """Krivine-free variant: Pokutta's pointwise three-dimensional deviation estimate with the
    exact means (Theorem 2 of the proof note): K_G(3) <= 1 / (w * lambda_3) with
        lambda_3 = (1 - eps/eta)(c_b (alpha - eps) + c_a beta - c_a c_b) - s * delta,
        s^2 >= 1 - 2 c_a (eta - eps) + c_a^2,  delta >= max(c_b' - (1 - eps/eta) eta, 1 - c_b'),
    where c_b' = (1 - eps/eta) c_b.
    """
    if not (0 < c_a <= 1 and 0 < c_b <= 1 and 0 <= epsilon < g.eta_lo):
        raise ValueError("invalid parameters")
    shrink = 1 - epsilon / g.eta_lo
    alpha_eff = g.alpha_lo - epsilon
    s2 = 1 - 2 * c_a * (g.eta_lo - epsilon) + c_a * c_a
    cb_eff = shrink * c_b
    delta = max(cb_eff - shrink * g.eta_lo, 1 - cb_eff)
    lam = shrink * (c_b * alpha_eff + c_a * g.beta_lo - c_a * c_b) - sqrt_upper(s2) * delta
    if lam <= 0:
        raise ValueError("lambda must be positive")
    value = winv_hi / lam
    return UpperBound(value, lam, s2, delta * delta, c_a, c_b, epsilon, None, winv_hi)


# --------------------------------------------------------------------------------------------
# Published baselines (exact replays)
# --------------------------------------------------------------------------------------------


def designolle2023_upper(eta2: Fraction, upsilon: Fraction) -> tuple[Fraction, Fraction]:
    """Bracket of 1/(eta^2 nu_2 v0) = (1 + sqrt(upsilon)) / (eta^2 v0) (DIB23 Eq. (7))."""
    lo = (1 + sqrt_lower(upsilon)) / (eta2 * DIB23_V0)
    hi = (1 + sqrt_upper(upsilon)) / (eta2 * DIB23_V0)
    return lo, hi


def pokutta2611_rotation_upper(eta2: Fraction, upsilon: Fraction) -> Fraction:
    """Exact replay of the rotation bound of lemmata 2611.00009 (verify.py): returns the rational
    1/(w lambda) for the published parameters; the paper certifies 1.4512635753 >= this value."""
    h = Fraction("0.9967561175483381")
    w = Fraction("0.6919401772871383")
    if not (0 < h <= 1 and h * h <= eta2 <= 1):
        raise ValueError("h is not below the inradius")
    if not (0 < w < DIB23_V0 and w * w * upsilon <= (DIB23_V0 - w) ** 2):
        raise ValueError("w is not below the finite-model visibility")
    a, b, delta = Fraction(19, 20), (1 + h) / 2, (1 - h) / 2
    r = h + h**3 * (1 - h) / 4
    s2 = 1 - 2 * a * h + a * a
    scale = 10**20
    s_upper = Fraction(1 + isqrt((scale**2 * s2.numerator) // s2.denominator), scale)
    if not s2 <= s_upper**2:
        raise AssertionError("square-root bound failed")
    lam = b * b + a * (r - b) - s_upper * delta
    return 1 / (w * lam)


# --------------------------------------------------------------------------------------------
# Certificate assembly and verification
# --------------------------------------------------------------------------------------------

# Provenance tolerance between the exact vertices and the BellPolytopes.jl float64 source.
SOURCE_TOLERANCE = Fraction(1, 10**8)


def _frac_str(q: Fraction) -> str:
    return f"{q.numerator}/{q.denominator}"


def _parse_frac(s: str) -> Fraction:
    num, _, den = s.partition("/")
    return Fraction(int(num), int(den or "1"))


def decimal_ceiling(q: Fraction, digits: int) -> str:
    """Smallest decimal with ``digits`` fractional digits that is >= q, as a string."""
    s = 10**digits
    n = -((-q.numerator * s) // q.denominator)
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // s}.{n % s:0{digits}d}"


def decimal_floor(q: Fraction, digits: int) -> str:
    s = 10**digits
    n = (q.numerator * s) // q.denominator
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // s}.{n % s:0{digits}d}"


@dataclass(frozen=True)
class CertificateParameters:
    epsilon: Fraction = Fraction(1, 10**6)
    facet_kmax: int = 8
    cell_nmax: int = 9
    c_a: Fraction | None = None  # default: alpha_lo rounded down to 9 digits
    c_b: Fraction | None = None  # default: beta_lo rounded down to 9 digits
    c_a_dev: Fraction = Fraction(961, 1000)
    c_b_dev: Fraction | None = None  # default: (1 + eta_lo)/2 rounded down to 12 digits


def compute_certificate(vertices_text: str, pol406_blob: bytes, rationals: dict,
                        facets: Sequence[Sequence[int]],
                        params: CertificateParameters = CertificateParameters()) -> dict:
    """Run every exact check and return the certificate body (all numbers as exact strings)."""
    vertices = parse_rational_vertices(vertices_text)
    if len(vertices) != 406:
        raise ValueError("expected the 406 DIB23 Bloch vectors")
    floats = read_julia_float64_matrix(pol406_blob, 406, 3)
    max_dev2 = Fraction(0)
    for v, f in zip(vertices, floats, strict=True):
        if _dot(v, v) != 1:
            raise ValueError("vertex is not an exact unit vector")
        d = (v[0] - f[0], v[1] - f[1], v[2] - f[2])
        max_dev2 = max(max_dev2, _dot(d, d))
    if max_dev2 > SOURCE_TOLERANCE**2:
        raise ValueError("rational vertices do not match the BellPolytopes.jl pol406.dat source")

    eta2_pub = parse_big_rational(rationals["eta_squared"])
    upsilon = parse_big_rational(rationals["upsilon"])
    v0 = parse_big_rational(rationals["v0"])
    if v0 != DIB23_V0:
        raise ValueError("v0 differs from the published 173/250")

    points = symmetric_points(vertices)
    fdata = verify_hull_facets(points, facets)
    eta2 = exact_eta_squared(fdata)
    if eta2 != eta2_pub:
        raise ValueError("exact squared inradius differs from the published DIB23 value")
    links = vertex_links(len(points), fdata)
    sums_f = facet_cone_sums(points, fdata, params.facet_kmax)
    sums_c = normal_cone_sums(points, fdata, links, params.cell_nmax)
    g = geometry_bounds(sums_f, sums_c, eta2)

    winv = inverse_visibility_upper(upsilon, v0)
    kriv = krivine_upper()
    c_a = params.c_a if params.c_a is not None else _round_down(g.alpha_lo, 9)
    c_b = params.c_b if params.c_b is not None else _round_down(g.beta_lo, 9)
    c_b_dev = params.c_b_dev if params.c_b_dev is not None else _round_down((1 + g.eta_lo) / 2, 12)
    l2 = l2_rotation_bound(g, winv, params.epsilon, c_a, c_b, kriv)
    l2_exact = l2_rotation_bound(g, winv, Fraction(0), c_a, c_b, kriv)
    dev = deviation_rotation_bound(g, winv, params.epsilon, params.c_a_dev, c_b_dev)
    dib_lo, dib_hi = designolle2023_upper(eta2_pub, upsilon)
    pok = pokutta2611_rotation_upper(eta2_pub, upsilon)

    def ub(u: UpperBound) -> dict:
        out = {
            "value": _frac_str(u.value),
            "decimal_upper": decimal_ceiling(u.value, 10),
            "lambda_lower": _frac_str(u.lam),
            "c_a": _frac_str(u.c_a),
            "c_b": _frac_str(u.c_b),
            "epsilon": _frac_str(u.epsilon),
            "inverse_visibility_upper": _frac_str(u.winv),
        }
        if u.krivine is not None:
            out["sigma_a_squared_upper"] = _frac_str(u.sigma_a2)
            out["sigma_b_squared_upper"] = _frac_str(u.sigma_b2)
            out["krivine_upper"] = _frac_str(u.krivine)
        else:
            out["s_squared_upper"] = _frac_str(u.sigma_a2)
            out["delta_squared_upper"] = _frac_str(u.sigma_b2)
        out["beats_pokutta_2611_upper"] = u.value < POKUTTA_2611_UPPER
        out["improvement_over_pokutta_2611"] = decimal_floor(POKUTTA_2611_UPPER - u.value, 10)
        return out

    def iv(x: DyadicInterval) -> list[str]:
        return [_frac_str(x.lower()), _frac_str(x.upper())]

    return {
        "provenance_checks": {
            "vertices": 406,
            "exact_unit_vectors": True,
            "max_distance_to_pol406_dat_squared": _frac_str(max_dev2),
            "max_distance_to_pol406_dat_decimal_upper": decimal_ceiling(sqrt_upper(max_dev2), 12),
            "source_tolerance": _frac_str(SOURCE_TOLERANCE),
            "eta_squared_equals_published_dib23_value": True,
        },
        "hull": {
            "points": len(points),
            "facets_certified": len(fdata),
            "edges": 3 * len(fdata) // 2,
            "vertex_degrees": sorted({len(link) for link in links}),
            "eta_squared": _frac_str(eta2),
            "eta_lower": _frac_str(g.eta_lo),
        },
        "series": {
            "prec_bits": PREC_BITS,
            "facet_kmax": params.facet_kmax,
            "cell_nmax": params.cell_nmax,
            "normal_cone_triangles": sums_c.triangles,
            "four_pi_times_E_rho": iv(sums_f.beta_4pi),
            "four_pi_times_E_rho_squared": iv(sums_f.rho2_4pi),
            "facet_cone_solid_angle": iv(sums_f.omega),
            "four_pi_times_E_h_P": iv(sums_c.alpha_4pi),
            "normal_cone_solid_angle": iv(sums_c.omega),
            "pi_bounds": [_frac_str(g.pi_lo), _frac_str(g.pi_hi)],
        },
        "means": {
            "alpha_lower": _frac_str(g.alpha_lo),
            "alpha_lower_decimal": decimal_floor(g.alpha_lo, 16),
            "beta_lower": _frac_str(g.beta_lo),
            "beta_lower_decimal": decimal_floor(g.beta_lo, 16),
            "E_rho_squared_upper": _frac_str(g.rho2_hi),
            "E_rho_squared_upper_decimal": decimal_ceiling(g.rho2_hi, 16),
        },
        "results": {
            "l2_krivine_robust": ub(l2),
            "l2_krivine_exact_vertices": ub(l2_exact),
            "deviation_krivine_free_robust": ub(dev),
        },
        "baselines": {
            "dib23_upper_bracket": [_frac_str(dib_lo), _frac_str(dib_hi)],
            "dib23_upper_decimal": decimal_floor(dib_lo, 16),
            "pokutta2611_rotation_replay": _frac_str(pok),
            "pokutta2611_rotation_replay_decimal": decimal_ceiling(pok, 16),
            "pokutta2611_claim_check": pok <= Fraction("1.4512635753") < POKUTTA_2611_UPPER,
        },
    }


def verify_certificate(cert: dict, vertices_text: str, pol406_blob: bytes, rationals: dict) -> dict:
    """Recompute the certificate from the raw inputs and require exact agreement."""
    params_json = cert["parameters"]
    params = CertificateParameters(
        epsilon=_parse_frac(params_json["epsilon"]),
        facet_kmax=int(params_json["facet_kmax"]),
        cell_nmax=int(params_json["cell_nmax"]),
        c_a=_parse_frac(params_json["c_a"]),
        c_b=_parse_frac(params_json["c_b"]),
        c_a_dev=_parse_frac(params_json["c_a_dev"]),
        c_b_dev=_parse_frac(params_json["c_b_dev"]),
    )
    if sha256_hex(vertices_text.encode("utf-8")) != cert["inputs"]["rational_vertices"]["sha256"]:
        raise ValueError("rational vertex file hash mismatch")
    if sha256_hex(pol406_blob) != cert["inputs"]["pol406_dat"]["sha256"]:
        raise ValueError("pol406.dat hash mismatch")
    body = compute_certificate(vertices_text, pol406_blob, rationals, cert["hull_facets"], params)
    for key in ("provenance_checks", "hull", "series", "means", "results", "baselines"):
        if body[key] != cert[key]:
            raise ValueError(f"certificate section {key!r} does not match the recomputation")
    claim = cert["claim"]
    l2 = _parse_frac(body["results"]["l2_krivine_robust"]["value"])
    dev = _parse_frac(body["results"]["deviation_krivine_free_robust"]["value"])
    if not (l2 < Fraction(claim["kg3_upper_l2_krivine"]) < POKUTTA_2611_UPPER):
        raise ValueError("claimed Krivine-variant bound is not certified")
    if not (dev < Fraction(claim["kg3_upper_krivine_free"]) < POKUTTA_2611_UPPER):
        raise ValueError("claimed Krivine-free bound is not certified")
    return body


__all__ = [
    "CertificateParameters",
    "CellSums",
    "compute_certificate",
    "decimal_ceiling",
    "decimal_floor",
    "verify_certificate",
    "DIB23_V0",
    "DyadicInterval",
    "FacetData",
    "FacetSums",
    "GeometryBounds",
    "POKUTTA_2611_LOWER",
    "POKUTTA_2611_UPPER",
    "UpperBound",
    "designolle2023_upper",
    "deviation_rotation_bound",
    "exact_eta_squared",
    "facet_cone_sums",
    "geometry_bounds",
    "inverse_visibility_upper",
    "krivine_upper",
    "l2_rotation_bound",
    "ln_one_plus_sqrt2_lower",
    "normal_cone_sums",
    "parse_big_rational",
    "parse_rational_vertices",
    "pi_bounds",
    "pokutta2611_rotation_upper",
    "read_julia_float64_matrix",
    "sha256_hex",
    "sqrt_lower",
    "sqrt_upper",
    "symmetric_points",
    "verify_hull_facets",
    "vertex_links",
]
