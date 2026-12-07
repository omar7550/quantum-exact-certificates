"""Ordered towers of real quadratic extensions with exact sign decisions, and an exact PSD test.

A field of the tower is K_0 = Q or K_{i+1} = K_i(sqrt(D_i)) with D_i in K_i positive in the real
embedding and not a square in K_i.  Elements of K_{i+1} are pairs (a, b) of K_i elements meaning
a + b sqrt(D_i); the real embedding takes every sqrt(D_i) positive.

Sign decisions are exact and recursive (no floating point):
    sign(a + b sqrt D) = sign(a)  if b = 0;   sign(b)  if a = 0;   the common sign if sign(a) = sign(b);
    otherwise sign(a) if a^2 - D b^2 > 0 and sign(b) if a^2 - D b^2 < 0,
where the sign of a^2 - D b^2 is decided in K_i by the same rule, down to rational comparisons in Q.
a^2 - D b^2 = 0 with b != 0 would make D = (a/b)^2 a square in K_i, which the constructor excludes:
D is certified a non-square by its norm to Q (if D = z^2 then N(D) = N(z)^2 is a rational square).

``psd_ldl`` is the pivoted LDL^T test of qc_lab.oracles.verify_exact_rational_psd over any field of
the tower: the largest remaining diagonal entry is the pivot (exact comparisons), a negative pivot
refutes, a zero pivot requires the whole remaining block to vanish exactly.
"""

from __future__ import annotations

from fractions import Fraction

__all__ = ["Elem", "QuadField", "is_rational_square", "psd_ldl", "sgn"]


def is_rational_square(q: Fraction) -> bool:
    q = Fraction(q)
    if q < 0:
        return False
    from math import isqrt

    n, d = q.numerator, q.denominator
    return isqrt(n) ** 2 == n and isqrt(d) ** 2 == d


def sgn(x) -> int:
    if isinstance(x, Elem):
        return x.sign()
    x = Fraction(x)
    return (x > 0) - (x < 0)


def _is_zero(x) -> bool:
    return x.is_zero() if isinstance(x, Elem) else Fraction(x) == 0


class QuadField:
    """K = base(sqrt(D)); base is None for Q."""

    def __init__(self, D, base: "QuadField | None" = None, name: str = ""):
        self.base = base
        self.D = base.embed(D) if base is not None else Fraction(D)
        self.name = name or (f"Q(sqrt({D}))" if base is None else f"{base.name}(sqrt(...))")
        if sgn(self.D) <= 0:
            raise ValueError("D must be positive in the real embedding")
        if is_rational_square(self.norm_to_Q(self.D, base)):
            raise ValueError("the norm of D to Q is a rational square: non-squareness not certified")

    @staticmethod
    def norm_to_Q(x, field: "QuadField | None") -> Fraction:
        """Norm of an element of `field` (None: Q) down to Q."""
        if field is None:
            return Fraction(x)
        n = x.a * x.a - field.D * x.b * x.b  # norm to the base of `field`
        return QuadField.norm_to_Q(n, field.base)

    # embedding of lower-field elements and rationals
    def embed(self, x) -> "Elem":
        if isinstance(x, Elem) and x.F is self:
            return x
        if self.base is None:
            return Elem(self, Fraction(x), Fraction(0))
        return Elem(self, self.base.embed(x), self.base.zero())

    def zero(self) -> "Elem":
        return self.embed(0)

    def one(self) -> "Elem":
        return self.embed(1)

    def gen(self) -> "Elem":
        """sqrt(D)."""
        z = Fraction(0) if self.base is None else self.base.zero()
        o = Fraction(1) if self.base is None else self.base.one()
        return Elem(self, z, o)

    def __call__(self, a, b=0) -> "Elem":
        if self.base is None:
            return Elem(self, Fraction(a), Fraction(b))
        return Elem(self, self.base.embed(a), self.base.embed(b))


class Elem:
    __slots__ = ("F", "a", "b")

    def __init__(self, F: QuadField, a, b):
        self.F, self.a, self.b = F, a, b

    def _co(self, o) -> "Elem":
        return self.F.embed(o)

    def __add__(self, o):
        o = self._co(o)
        return Elem(self.F, self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Elem(self.F, -self.a, -self.b)

    def __sub__(self, o):
        o = self._co(o)
        return Elem(self.F, self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        o = self._co(o)
        D = self.F.D
        return Elem(self.F, self.a * o.a + D * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def norm(self):
        """Norm to the base field: a^2 - D b^2."""
        return self.a * self.a - self.F.D * self.b * self.b

    def inverse(self) -> "Elem":
        n = self.norm()
        if _is_zero(n):
            raise ZeroDivisionError("inverse of zero")
        ninv = (1 / n) if not isinstance(n, Elem) else n.inverse()
        return Elem(self.F, self.a * ninv, -(self.b * ninv))

    def __truediv__(self, o):
        return self * self._co(o).inverse()

    def __rtruediv__(self, o):
        return self._co(o) * self.inverse()

    def is_zero(self) -> bool:
        return _is_zero(self.a) and _is_zero(self.b)

    def __eq__(self, o):
        if not isinstance(o, Elem):
            o = self.F.embed(o)
        elif o.F is not self.F:
            o = self.F.embed(o)
        return (self - o).is_zero()

    def __hash__(self):
        return hash((repr(self.a), repr(self.b)))

    def sign(self) -> int:
        sa, sb = sgn(self.a), sgn(self.b)
        if sb == 0:
            return sa
        if sa == 0:
            return sb
        if sa == sb:
            return sa
        s = sgn(self.a * self.a - self.F.D * self.b * self.b)
        if s == 0:
            raise ArithmeticError("a^2 = D b^2: D would be a square")
        return sa if s > 0 else sb

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __gt__(self, o):
        return (self - o).sign() > 0

    def __le__(self, o):
        return (self - o).sign() <= 0

    def __ge__(self, o):
        return (self - o).sign() >= 0

    def __float__(self):  # display only
        return float(self.a) + float(self.b) * float(self.F.D) ** 0.5

    def __repr__(self):
        return f"({self.a!r} + {self.b!r}*r)"

    def to_json(self):
        a = self.a.to_json() if isinstance(self.a, Elem) else f"{self.a.numerator}/{self.a.denominator}"
        b = self.b.to_json() if isinstance(self.b, Elem) else f"{self.b.numerator}/{self.b.denominator}"
        return [a, b]

    @staticmethod
    def from_json(F: QuadField, v) -> "Elem":
        if F.base is None:
            return Elem(F, Fraction(v[0]), Fraction(v[1]))
        return Elem(F, Elem.from_json(F.base, v[0]), Elem.from_json(F.base, v[1]))


def psd_ldl(matrix) -> tuple[bool, str]:
    """Exact PSD test (real embedding) of a symmetric matrix over a field of the tower."""
    n = len(matrix)
    if n == 0 or any(len(r) != n for r in matrix):
        return False, "matrix must be non-empty and square"
    w = [list(row) for row in matrix]
    for i in range(n):
        for j in range(i + 1, n):
            if not (w[i][j] - w[j][i]).is_zero():
                return False, f"not symmetric at ({i}, {j})"
    rank = 0
    for k in range(n):
        piv = k
        for idx in range(k + 1, n):
            if w[idx][idx] > w[piv][piv]:
                piv = idx
        d = w[piv][piv]
        s = d.sign()
        if s < 0:
            return False, f"negative pivot at step {k}"
        if s == 0:
            for i in range(k, n):
                for j in range(k, n):
                    if not w[i][j].is_zero():
                        return False, f"zero pivot with nonzero entry ({i}, {j}) at step {k}"
            return True, f"PSD verified exactly (rank {rank} of {n})"
        if piv != k:
            w[k], w[piv] = w[piv], w[k]
            for row in w:
                row[k], row[piv] = row[piv], row[k]
        dinv = d.inverse()
        col = [w[i][k] for i in range(k + 1, n)]
        for ii, i in enumerate(range(k + 1, n)):
            if col[ii].is_zero():
                continue
            f = col[ii] * dinv
            for jj, j in enumerate(range(k + 1, n)):
                if not col[jj].is_zero():
                    w[i][j] = w[i][j] - f * col[jj]
        rank += 1
    return True, f"PSD verified exactly (rank {rank} of {n})"
