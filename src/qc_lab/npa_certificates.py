"""Exact, solver-free sum-of-squares certificates in the free *-algebra of projectors.

This module machine-checks a proof of the trine bound conjectured by M. Weiner
(arXiv:2609.17920v1, Conjecture 6.3): for every triple of density operators,

    beta = T - S <= 3*sqrt(3)/2 - 2,

where T = sum_{i<j} (1/2)||rho_i - rho_j||_1 and S = max { sum_i Tr(rho_i M_i) : (M_i) a POVM }.

Reduction.  Let P_ij be the projector onto the positive part of rho_i - rho_j and put
Q_1 = P_12, Q_2 = P_23, Q_3 = 1 - P_13.  Because Tr(rho_1) = Tr(rho_3),

    T = sum_i Tr(rho_i c_i),   c_1 = Q_1 - Q_3,  c_2 = Q_2 - Q_1,  c_3 = Q_3 - Q_2.

Certificate.  Noncommutative polynomials tau_i, sigma_i in three free projectors
(Q_k^2 = Q_k = Q_k^*) and numbers mu_i such that

    tau_i and sigma_i are sums of hermitian squares,
    tau_1 + tau_2 + tau_3 = 1,
    sigma_i = mu_i - c_i + tau_i            (i = 1, 2, 3).

Evaluated at the actual projectors, (tau_i) is then a POVM, so sum_i Tr(rho_i tau_i) <= S, and
Tr(rho_i sigma_i) >= 0.  Hence T = sum_i [mu_i + Tr(rho_i tau_i) - Tr(rho_i sigma_i)] <= sum_i mu_i + S.
Nothing in the argument depends on the dimension.

The explicit certificate is `weiner_trine_closed_form`; `verify_weiner_trine_exact_certificate`
checks a saved certificate file.  The argument is written up in
docs/weiner_trine_conj63_proof_note.md.

Everything here is exact: `fractions.Fraction`, the real quadratic field Q(sqrt(3)) (`QuadSqrt3`),
and `qc_lab.oracles.verify_exact_rational_psd`.  No floating point and no solver are involved.
"""

from __future__ import annotations

from fractions import Fraction

from qc_lab.oracles import verify_exact_rational_psd

__all__ = [
    "QuadSqrt2",
    "QuadSqrt2Sqrt3",
    "QuadSqrt3",
    "QuadraticFieldElement",
    "SQRT2",
    "SQRT3",
    "TRINE_BOUND",
    "PUBLISHED_BOUND_SQUARE",
    "WEINER_LETTERS",
    "WEINER_WORDS",
    "adjoint",
    "build_weiner_trine_certificate_a",
    "evaluate_polynomial",
    "exact_ldl",
    "exact_ldl_quad_sqrt3",
    "gram_from_sos_factors",
    "gram_polynomial",
    "mul",
    "poly_add",
    "poly_adjoint",
    "poly_mul",
    "poly_scale",
    "polynomial_coefficients",
    "quadratic_field",
    "reduced_words",
    "relabel",
    "rotate_gram",
    "sos_factors_from_gram",
    "sos_polynomial",
    "substitute",
    "symmetric_letters_in_helstrom_letters",
    "verify_exact_field_psd",
    "verify_exact_quad_sqrt3_psd",
    "verify_weiner_trine_exact_certificate",
    "weiner_objective",
    "weiner_trine_closed_form",
]


# --------------------------------------------------------------------------------------------
# Exact arithmetic in real quadratic fields
# --------------------------------------------------------------------------------------------


def _exact_fraction(value: object) -> Fraction:
    """Convert an int, Fraction or decimal-free string such as "-7/12" to a Fraction; reject floats."""
    if isinstance(value, bool):
        raise TypeError("bool is not accepted as an exact number")
    if isinstance(value, Fraction):
        return value
    if isinstance(value, int):
        return Fraction(value)
    if isinstance(value, str):
        text = value.strip()
        if not text or any(ch not in "+-0123456789/" for ch in text):
            raise ValueError(f"not an exact rational literal: {value!r}")
        return Fraction(text)
    raise TypeError(f"exact rational expected, got {type(value).__name__}")


def _term(coefficient: Fraction) -> str:
    if coefficient == 1:
        return ""
    return f"{coefficient}*" if coefficient.denominator == 1 else f"({coefficient})*"


def _isqrt(n: int) -> int:
    """Floor of the square root of a non-negative integer (Newton iteration on integers)."""
    if n < 0:
        raise ValueError("square root of a negative integer")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def _trunc(value: Fraction) -> int:
    """Integer part of a Fraction, rounded toward zero."""
    q = abs(value.numerator) // value.denominator
    return q if value >= 0 else -q


def _is_rational_scalar(value: object) -> bool:
    return isinstance(value, (int, Fraction)) and not isinstance(value, bool)


def _is_perfect_square(n: int) -> bool:
    return n >= 0 and _isqrt(n) ** 2 == n


class QuadraticFieldElement:
    """Exact element a + b*sqrt(D) of a real quadratic extension K(sqrt(D)) of an ordered field K.

    A concrete field is a subclass that fixes two class attributes: the radicand ``D`` (an integer
    greater than 1) and ``BASE`` (``None`` for K = Q, or the class of a quadratic field over Q for
    a tower such as Q(sqrt(2))(sqrt(3))).  `QuadSqrt2`, `QuadSqrt3` and `QuadSqrt2Sqrt3` are defined
    below; `quadratic_field` builds others.  The coordinates a, b are `Fraction`s for K = Q and
    elements of ``BASE`` otherwise.  Elements are immutable and hashable.

    Ordering is decided exactly.  For coordinates of opposite sign, a + b*sqrt(D) has the sign of a
    iff a^2 > D*b^2, a comparison in K (an integer comparison after clearing denominators when
    K = Q).  Equality a^2 = D*b^2 forces a = b = 0 because sqrt(D) does not lie in K, which is checked
    when the class is created.
    """

    __slots__ = ("a", "b")
    D: int = 0
    BASE: type | None = None
    NAME: str = ""

    def __init_subclass__(cls, **kwargs: object) -> None:
        super().__init_subclass__(**kwargs)
        d, base = cls.D, cls.BASE
        if isinstance(d, bool) or not isinstance(d, int) or d < 2 or _is_perfect_square(d):
            raise ValueError("the radicand D must be an integer greater than 1 that is not a perfect square")
        if base is None:
            cls.NAME = f"Q(sqrt({d}))"
            return
        if not (isinstance(base, type) and issubclass(base, QuadraticFieldElement)) or base.BASE is not None:
            raise ValueError("BASE must be a quadratic field over Q")
        # sqrt(D) lies in Q(sqrt(e)) iff D or D*e is a rational square.
        if _is_perfect_square(d * base.D):
            raise ValueError(f"sqrt({d}) already lies in {base.NAME}")
        cls.NAME = f"Q(sqrt({base.D}), sqrt({d}))"

    def __init__(self, a: object = 0, b: object = 0) -> None:
        object.__setattr__(self, "a", self._base(a))
        object.__setattr__(self, "b", self._base(b))

    def __setattr__(self, name: str, value: object) -> None:
        raise AttributeError(f"{type(self).__name__} is immutable")

    # -- construction -------------------------------------------------------------------------
    @classmethod
    def _base(cls, value: object) -> object:
        """Coerce a coordinate into the base field."""
        return _exact_fraction(value) if cls.BASE is None else cls.BASE.coerce(value)

    @classmethod
    def _new(cls, a: object, b: object) -> QuadraticFieldElement:
        """Build an element from coordinates that already lie in the base field."""
        obj = object.__new__(cls)
        object.__setattr__(obj, "a", a)
        object.__setattr__(obj, "b", b)
        return obj

    @classmethod
    def _scalar(cls, other: object) -> object:
        """``other`` as an element of the base field, or None if it is not one."""
        if _is_rational_scalar(other):
            return other if cls.BASE is None else cls.BASE.coerce(other)
        if cls.BASE is not None and type(other) is cls.BASE:
            return other
        return None

    @classmethod
    def coerce(cls, value: object) -> QuadraticFieldElement:
        if type(value) is cls:
            return value
        return cls(cls._base(value))

    @classmethod
    def from_json(cls, value: object) -> QuadraticFieldElement:
        """Decode ``[a, b]`` (meaning a + b*sqrt(D)) or a bare element of the base field."""
        decode = _exact_fraction if cls.BASE is None else cls.BASE.from_json
        if (
            cls.BASE is not None
            and isinstance(value, (list, tuple))
            and len(value) == 2
            and not isinstance(value[0], (list, tuple))
            and not isinstance(value[1], (list, tuple))
        ):
            # A pair of rational literals is an element of the base field Q(sqrt(e)).
            return cls._new(cls.BASE.from_json(value), cls.BASE(0))
        if isinstance(value, (list, tuple)):
            if len(value) != 2:
                raise ValueError(f"a {cls.NAME} element is encoded as a pair [a, b]")
            return cls._new(decode(value[0]), decode(value[1]))
        return cls._new(decode(value), decode(0))

    def to_json(self) -> list:
        if self.BASE is None:
            return [str(self.a), str(self.b)]
        return [self.a.to_json(), self.b.to_json()]

    # -- exact sign and ordering --------------------------------------------------------------
    def sign(self) -> int:
        """Return -1, 0 or +1, the exact sign of a + b*sqrt(D)."""
        a, b = self.a, self.b
        if self.BASE is None:
            sign_a = (a > 0) - (a < 0)
            sign_b = (b > 0) - (b < 0)
        else:
            sign_a, sign_b = a.sign(), b.sign()
        if sign_b == 0:
            return sign_a
        if sign_a == 0 or sign_a == sign_b:
            return sign_b
        # Opposite signs: compare a^2 with D*b^2 in the base field.
        if self.BASE is None:
            lhs = (a.numerator * b.denominator) ** 2
            rhs = self.D * (b.numerator * a.denominator) ** 2
            gap = (lhs > rhs) - (lhs < rhs)
        else:
            gap = (a * a - self.D * (b * b)).sign()
        if gap == 0:  # pragma: no cover - impossible, sqrt(D) is not in the base field
            raise ArithmeticError("a^2 == D b^2 with a, b nonzero")
        return sign_a if gap > 0 else sign_b

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0

    def is_rational(self) -> bool:
        return self.b == 0 and (self.BASE is None or self.a.is_rational())

    def __bool__(self) -> bool:
        return not self.is_zero()

    def __eq__(self, other: object) -> bool:
        if type(other) is type(self):
            return self.a == other.a and self.b == other.b
        scalar = self._scalar(other)
        if scalar is None:
            return NotImplemented
        return self.b == 0 and self.a == scalar

    def __hash__(self) -> int:
        return hash(self.a) if self.b == 0 else hash((self.a, self.b))

    def _cmp(self, other: object) -> int | None:
        if type(other) is type(self) or self._scalar(other) is not None:
            return (self - other).sign()
        return None

    def __lt__(self, other: object) -> bool:
        c = self._cmp(other)
        return NotImplemented if c is None else c < 0

    def __le__(self, other: object) -> bool:
        c = self._cmp(other)
        return NotImplemented if c is None else c <= 0

    def __gt__(self, other: object) -> bool:
        c = self._cmp(other)
        return NotImplemented if c is None else c > 0

    def __ge__(self, other: object) -> bool:
        c = self._cmp(other)
        return NotImplemented if c is None else c >= 0

    # -- field operations ---------------------------------------------------------------------
    def __neg__(self) -> QuadraticFieldElement:
        return self._new(-self.a, -self.b)

    def __pos__(self) -> QuadraticFieldElement:
        return self

    def __add__(self, other: object) -> QuadraticFieldElement:
        if type(other) is type(self):
            return self._new(self.a + other.a, self.b + other.b)
        scalar = self._scalar(other)
        if scalar is None:
            return NotImplemented
        return self._new(self.a + scalar, self.b)

    __radd__ = __add__

    def __sub__(self, other: object) -> QuadraticFieldElement:
        if type(other) is type(self):
            return self._new(self.a - other.a, self.b - other.b)
        scalar = self._scalar(other)
        if scalar is None:
            return NotImplemented
        return self._new(self.a - scalar, self.b)

    def __rsub__(self, other: object) -> QuadraticFieldElement:
        scalar = self._scalar(other)
        if scalar is None:
            return NotImplemented
        return self._new(scalar - self.a, -self.b)

    def __mul__(self, other: object) -> QuadraticFieldElement:
        if type(other) is type(self):
            return self._new(self.a * other.a + self.D * (self.b * other.b), self.a * other.b + self.b * other.a)
        scalar = self._scalar(other)
        if scalar is None:
            return NotImplemented
        return self._new(self.a * scalar, self.b * scalar)

    __rmul__ = __mul__

    def conjugate(self) -> QuadraticFieldElement:
        """Image a - b*sqrt(D) under the nontrivial automorphism over the base field."""
        return self._new(self.a, -self.b)

    def norm(self) -> object:
        """Relative norm a^2 - D*b^2, an element of the base field (zero only for the zero element)."""
        return self.a * self.a - self.D * (self.b * self.b)

    def inverse(self) -> QuadraticFieldElement:
        n = self.norm()
        if n == 0:
            raise ZeroDivisionError(f"division by zero in {self.NAME}")
        return self._new(self.a / n, -self.b / n)

    def __truediv__(self, other: object) -> QuadraticFieldElement:
        if type(other) is type(self):
            return self * other.inverse()
        scalar = self._scalar(other)
        if scalar is None:
            return NotImplemented
        if scalar == 0:
            raise ZeroDivisionError(f"division by zero in {self.NAME}")
        return self._new(self.a / scalar, self.b / scalar)

    def __rtruediv__(self, other: object) -> QuadraticFieldElement:
        scalar = self._scalar(other)
        if scalar is None:
            return NotImplemented
        return self.inverse() * scalar

    # -- rational specialisation and enclosures -------------------------------------------------
    def specialize(self, root: Fraction) -> Fraction:
        """Value a + b*root of the underlying linear form at a rational stand-in for sqrt(D) (K = Q only)."""
        if self.BASE is not None:
            raise TypeError("specialize is defined for quadratic fields over Q only")
        return self.a + self.b * _exact_fraction(root)

    def enclosure(self, bits: int = 96) -> tuple[Fraction, Fraction]:
        """Rational interval [lo, hi] containing the element, float-free.

        For K = Q the width is |b| / 2**bits; for a tower it shrinks at the same rate.
        """
        if bits < 0:
            raise ValueError("bits must be non-negative")
        scale = 1 << bits
        floor_root = _isqrt(self.D * scale * scale)
        roots = (Fraction(floor_root, scale), Fraction(floor_root + 1, scale))
        if self.BASE is None:
            ends = (self.a + self.b * roots[0], self.a + self.b * roots[1])
            return min(ends), max(ends)
        a_lo, a_hi = self.a.enclosure(bits)
        products = [x * r for x in self.b.enclosure(bits) for r in roots]
        return a_lo + min(products), a_hi + max(products)

    def decimal(self, digits: int = 15) -> str:
        """Decimal string truncated toward zero to ``digits`` places, computed with integers only."""
        if digits < 0:
            raise ValueError("digits must be non-negative")
        scale = 10**digits
        bits = 8
        while True:
            lo, hi = self.enclosure(bits)
            lo_units = _trunc(lo * scale)
            if lo_units == _trunc(hi * scale):
                break
            bits *= 2
        negative = lo_units < 0 or (lo_units == 0 and self.sign() < 0)
        whole, frac = divmod(abs(lo_units), scale)
        text = f"{whole}.{frac:0{digits}d}" if digits else f"{whole}"
        return ("-" if negative else "") + text

    def __repr__(self) -> str:
        if self.BASE is None:
            return f"{type(self).__name__}({str(self.a)!r}, {str(self.b)!r})"
        return f"{type(self).__name__}({self.a!r}, {self.b!r})"

    def __str__(self) -> str:
        radical = f"sqrt({self.D})"
        if self.BASE is not None:
            if self.b == 0:
                return str(self.a)
            return f"({self.b})*{radical}" if self.a == 0 else f"({self.a}) + ({self.b})*{radical}"
        if self.b == 0:
            return str(self.a)
        root = f"{'-' if self.b < 0 else ''}{_term(abs(self.b))}{radical}"
        if self.a == 0:
            return root
        return f"{self.a} {'-' if self.b < 0 else '+'} {_term(abs(self.b))}{radical}"


class QuadSqrt2(QuadraticFieldElement):
    """Exact element a + b*sqrt(2) of the real quadratic field Q(sqrt(2)); a, b are `Fraction`s."""

    __slots__ = ()
    D = 2


class QuadSqrt3(QuadraticFieldElement):
    """Exact element a + b*sqrt(3) of the real quadratic field Q(sqrt(3)); a, b are `Fraction`s."""

    __slots__ = ()
    D = 3


class QuadSqrt2Sqrt3(QuadraticFieldElement):
    """Exact element a + b*sqrt(3) of Q(sqrt(2), sqrt(3)), with a, b in Q(sqrt(2)) (`QuadSqrt2`).

    In coordinates: (a0 + a1*sqrt(2)) + (b0 + b1*sqrt(2))*sqrt(3) = a0 + a1*sqrt(2) + b0*sqrt(3) + b1*sqrt(6).
    """

    __slots__ = ()
    D = 3
    BASE = QuadSqrt2


_FIELD_CACHE: dict[tuple[int, type | None], type] = {(2, None): QuadSqrt2, (3, None): QuadSqrt3, (3, QuadSqrt2): QuadSqrt2Sqrt3}


def quadratic_field(d: int, base: type | None = None) -> type:
    """The class of K(sqrt(d)) with K = Q (``base=None``) or K a quadratic field over Q.

    `quadratic_field(2)`, `quadratic_field(3)` and `quadratic_field(3, QuadSqrt2)` are the classes
    defined above; other fields are created on first use and cached.
    """
    key = (d, base)
    if key not in _FIELD_CACHE:
        name = f"QuadSqrt{d}" if base is None else f"{base.__name__}Sqrt{d}"
        _FIELD_CACHE[key] = type(name, (QuadraticFieldElement,), {"__slots__": (), "D": d, "BASE": base})
    return _FIELD_CACHE[key]


SQRT2 = QuadSqrt2(0, 1)
SQRT3 = QuadSqrt3(0, 1)
#: The trine value 3*sqrt(3)/2 - 2 of Weiner's functional.
TRINE_BOUND = QuadSqrt3(-2, Fraction(3, 2))
#: The best previously published dimension-independent upper bound is (3*sqrt(15) - 9)/4
#: (arXiv:2609.17920v1, Section 6.4); x < (3*sqrt(15) - 9)/4 iff 4x + 9 <= 0 or (4x + 9)^2 < 135.
PUBLISHED_BOUND_SQUARE = 135


# --------------------------------------------------------------------------------------------
# Exact LDL^T over a real quadratic field
# --------------------------------------------------------------------------------------------


def exact_ldl(matrix: list[list[object]], field: type) -> dict[str, object]:
    """Pivoted LDL^T of a symmetric matrix over a real quadratic field, with exact sign decisions.

    ``field`` is a `QuadraticFieldElement` subclass.  Returns a dict with keys
      ``psd``      True iff the matrix is positive semidefinite,
      ``message``  human-readable outcome,
      ``rank``     the exact rank when ``psd`` is True (else None),
      ``pivots``   the positive pivots d_r, in elimination order,
      ``vectors``  vectors l_r with  matrix = sum_r d_r * l_r l_r^T  when ``psd`` is True.
    Entries may be elements of ``field`` or of its base field, `Fraction`s or `int`s.
    """
    n = len(matrix)
    fail = {"psd": False, "rank": None, "pivots": [], "vectors": []}
    if n == 0 or any(len(row) != n for row in matrix):
        return {**fail, "message": "Matrix must be non-empty and square"}
    work = [[field.coerce(x) for x in row] for row in matrix]
    for i in range(n):
        for j in range(i + 1, n):
            if work[i][j] != work[j][i]:
                return {**fail, "message": f"Matrix is not symmetric at ({i}, {j})"}

    active = list(range(n))
    pivots: list[object] = []
    vectors: list[list[object]] = []
    zero = field(0)
    while active:
        piv = active[0]
        for idx in active[1:]:
            if work[idx][idx] > work[piv][piv]:
                piv = idx
        d = work[piv][piv]
        sign = d.sign()
        if sign < 0:
            return {**fail, "message": f"Negative pivot {d} at step {len(pivots)}"}
        if sign == 0:
            # The largest remaining diagonal entry vanishes: the remaining block must vanish too.
            for i in active:
                for j in active:
                    if not work[i][j].is_zero():
                        return {**fail, "message": f"Zero diagonal with nonzero off-diagonal ({i},{j})={work[i][j]}"}
            return {
                "psd": True,
                "message": f"Exact {field.NAME} PSD verified (semidefinite rank-deficient)",
                "rank": len(pivots),
                "pivots": pivots,
                "vectors": vectors,
            }
        column = [zero] * n
        for i in active:
            column[i] = work[i][piv] / d
        active.remove(piv)
        for i in active:
            if column[i].is_zero():
                continue
            scaled = column[i] * d
            for j in active:
                work[i][j] = work[i][j] - scaled * column[j]
        pivots.append(d)
        vectors.append(column)
    return {
        "psd": True,
        "message": f"Exact {field.NAME} PSD verified (full rank)",
        "rank": n,
        "pivots": pivots,
        "vectors": vectors,
    }


def verify_exact_field_psd(matrix: list[list[object]], field: type) -> tuple[bool, str]:
    """Certify positive semidefiniteness of a symmetric matrix over a real quadratic field.

    The counterpart of `qc_lab.oracles.verify_exact_rational_psd` for `QuadraticFieldElement`
    entries: every pivot sign is an exact comparison, so a True answer is a proof.
    """
    result = exact_ldl(matrix, field)
    return bool(result["psd"]), str(result["message"])


def exact_ldl_quad_sqrt3(matrix: list[list[object]]) -> dict[str, object]:
    """`exact_ldl` over Q(sqrt(3)); entries may be `QuadSqrt3`, `Fraction` or `int`."""
    return exact_ldl(matrix, QuadSqrt3)


def verify_exact_quad_sqrt3_psd(matrix: list[list[object]]) -> tuple[bool, str]:
    """`verify_exact_field_psd` over Q(sqrt(3))."""
    return verify_exact_field_psd(matrix, QuadSqrt3)


# --------------------------------------------------------------------------------------------
# The free *-algebra generated by projectors
# --------------------------------------------------------------------------------------------

Word = tuple[int, ...]
Polynomial = dict[Word, object]


def mul(u: Word, v: Word) -> Word:
    """Product of two reduced words in free projectors (Q_k Q_k = Q_k merges equal junction letters).

    Reduced words (no two equal adjacent letters) form a linear basis of the free *-algebra
    C<Q_1, ..., Q_n | Q_k^2 = Q_k = Q_k^*>, so two polynomials are equal in that algebra iff their
    coefficients agree word by word.  A word is never identified with its adjoint.
    """
    if u and v and u[-1] == v[0]:
        return u + v[1:]
    return u + v


def adjoint(w: Word) -> Word:
    """The adjoint of a word is the reversed word, since every letter is self-adjoint."""
    return w[::-1]


def is_reduced(w: Word) -> bool:
    return all(w[i] != w[i + 1] for i in range(len(w) - 1))


def reduced_words(n_letters: int, max_len: int) -> list[Word]:
    """All reduced words of length <= max_len, ordered by length and then lexicographically."""
    out: list[Word] = [()]
    layer: list[Word] = [()]
    for _ in range(max_len):
        layer = [w + (p,) for w in layer for p in range(n_letters) if not w or w[-1] != p]
        out += layer
    return out


def _clean(p: Polynomial) -> Polynomial:
    return {w: c for w, c in p.items() if c != 0}


def poly_add(p: Polynomial, q: Polynomial, scale: object = 1) -> Polynomial:
    """Return p + scale * q."""
    out = dict(p)
    for w, c in q.items():
        out[w] = out[w] + scale * c if w in out else scale * c
    return _clean(out)


def poly_scale(p: Polynomial, scale: object) -> Polynomial:
    return _clean({w: scale * c for w, c in p.items()})


def poly_mul(p: Polynomial, q: Polynomial) -> Polynomial:
    out: Polynomial = {}
    for u, x in p.items():
        for v, y in q.items():
            w = mul(u, v)
            out[w] = out[w] + x * y if w in out else x * y
    return _clean(out)


def poly_adjoint(p: Polynomial) -> Polynomial:
    """Adjoint of a polynomial with real coefficients."""
    return {adjoint(w): c for w, c in p.items()}


def gram_polynomial(gram: list[list[object]], basis: list[Word]) -> Polynomial:
    """Exact expansion of v^* G v = sum_{i,j} G_ij w_i^* w_j, with v the column of basis words."""
    out: Polynomial = {}
    for i, wi in enumerate(basis):
        left = adjoint(wi)
        row = gram[i]
        for j, wj in enumerate(basis):
            c = row[j]
            if c == 0:
                continue
            w = mul(left, wj)
            out[w] = out[w] + c if w in out else c
    return _clean(out)


def _vector_polynomial(coefficients: list[object], basis: list[Word]) -> Polynomial:
    out: Polynomial = {}
    for c, w in zip(coefficients, basis, strict=True):
        if c != 0:
            out[w] = out[w] + c if w in out else c
    return _clean(out)


def sos_polynomial(factors: list[tuple[object, list[object]]], basis: list[Word]) -> Polynomial:
    """Expand sum_r weight_r * A_r^* A_r, where A_r = sum_j coefficients_r[j] * basis[j].

    Each product A_r^* A_r is multiplied out in the free *-algebra; no Gram matrix is used.
    """
    out: Polynomial = {}
    for weight, coefficients in factors:
        a = _vector_polynomial(coefficients, basis)
        out = poly_add(out, poly_mul(poly_adjoint(a), a), weight)
    return out


def gram_from_sos_factors(factors: list[tuple[object, list[object]]], size: int) -> list[list[object]]:
    """The Gram matrix sum_r weight_r * a_r a_r^T of a weighted list of factors."""
    gram: list[list[object]] = [[QuadSqrt3(0)] * size for _ in range(size)]
    for weight, coefficients in factors:
        if len(coefficients) != size:
            raise ValueError("factor length does not match the basis")
        for i in range(size):
            if coefficients[i] == 0:
                continue
            wi = weight * coefficients[i]
            for j in range(size):
                if coefficients[j] != 0:
                    gram[i][j] = gram[i][j] + wi * coefficients[j]
    return gram


def sos_factors_from_gram(gram: list[list[object]]) -> list[tuple[QuadSqrt3, list[QuadSqrt3]]]:
    """Weighted factors (d_r, l_r) with gram = sum_r d_r l_r l_r^T and d_r > 0, from exact LDL^T.

    The number of factors is the exact rank.  Raises ValueError if the matrix is not PSD.
    """
    result = exact_ldl_quad_sqrt3(gram)
    if not result["psd"]:
        raise ValueError(f"not positive semidefinite: {result['message']}")
    return list(zip(result["pivots"], result["vectors"], strict=True))


def relabel(p: Polynomial, permutation: tuple[int, ...]) -> Polynomial:
    """Image of p under the *-automorphism Q_k -> Q_{permutation[k]}."""
    return {tuple(permutation[x] for x in w): c for w, c in p.items()}


def substitute(p: Polynomial, images: list[Polynomial]) -> Polynomial:
    """Image of p under the *-homomorphism Q_k -> images[k].

    Each image must itself be a self-adjoint idempotent of the algebra; this is checked.
    """
    for k, q in enumerate(images):
        if poly_mul(q, q) != q or poly_adjoint(q) != q:
            raise ValueError(f"image of letter {k} is not a projector")
    out: Polynomial = {}
    for w, c in p.items():
        term: Polynomial = {(): 1}
        for x in w:
            term = poly_mul(term, images[x])
        out = poly_add(out, term, c)
    return out


def evaluate_polynomial(p: Polynomial, matrices: list[list[list[object]]]) -> list[list[object]]:
    """Evaluate p at square matrices (one per letter) with exact entries; returns a square matrix."""
    dim = len(matrices[0])
    zero = QuadSqrt3(0)
    total = [[zero] * dim for _ in range(dim)]
    for w, c in p.items():
        term = [[QuadSqrt3(1 if i == j else 0) for j in range(dim)] for i in range(dim)]
        for x in w:
            term = _matmul(term, matrices[x])
        for i in range(dim):
            for j in range(dim):
                total[i][j] = total[i][j] + c * term[i][j]
    return total


def _matmul(a: list[list[object]], b: list[list[object]]) -> list[list[object]]:
    rows, inner, cols = len(a), len(b), len(b[0])
    out = []
    for i in range(rows):
        row = []
        for j in range(cols):
            acc = QuadSqrt3(0)
            for k in range(inner):
                acc = acc + a[i][k] * b[k][j]
            row.append(acc)
        out.append(row)
    return out


def _trace(a: list[list[object]]) -> object:
    acc = QuadSqrt3(0)
    for i in range(len(a)):
        acc = acc + a[i][i]
    return acc


# --------------------------------------------------------------------------------------------
# Weiner's trine conjecture
# --------------------------------------------------------------------------------------------

#: Gram basis of every certificate: the ten reduced words of length <= 2 in three letters.
WEINER_WORDS: list[Word] = reduced_words(3, 2)
#: Letters of the two conventions, in terms of the Helstrom projectors P_ij of the three pairs.
WEINER_LETTERS = {
    "symmetric": ["Q1 = P12", "Q2 = P23", "Q3 = 1 - P13"],
    "helstrom": ["P12", "P13", "P23"],
}
_ROTATION = (1, 2, 0)  # Q1 -> Q2 -> Q3 -> Q1
_EXCESS_LIMIT = Fraction(1, 10**10)


def weiner_objective(convention: str = "symmetric") -> list[Polynomial]:
    """Operators c_1, c_2, c_3 with T = sum_i Tr(rho_i c_i) at the Helstrom projectors.

    ``"helstrom"``: letters (P12, P13, P23) and c = (P12 + P13, P23 - P12, -P13 - P23); this is
    T = sum_{i<j} Tr(P_ij (rho_i - rho_j)) regrouped by state.
    ``"symmetric"``: letters (Q1, Q2, Q3) = (P12, P23, 1 - P13) and c = (Q1 - Q3, Q2 - Q1, Q3 - Q2);
    the two forms differ by Tr(rho_1) - Tr(rho_3) = 0.
    """
    one = Fraction(1)
    if convention == "symmetric":
        return [{(0,): one, (2,): -one}, {(1,): one, (0,): -one}, {(2,): one, (1,): -one}]
    if convention == "helstrom":
        return [{(0,): one, (1,): one}, {(2,): one, (0,): -one}, {(1,): -one, (2,): -one}]
    raise ValueError(f"unknown convention {convention!r}")


def symmetric_letters_in_helstrom_letters() -> list[Polynomial]:
    """Q1 = P12, Q2 = P23, Q3 = 1 - P13 as polynomials in the letters (P12, P13, P23)."""
    one = Fraction(1)
    return [{(0,): one}, {(2,): one}, {(): one, (1,): -one}]


def _reflection_swap_images() -> list[Polynomial]:
    """The *-automorphism Q1 -> 1 - Q3, Q2 -> 1 - Q2, Q3 -> 1 - Q1 (it fixes c_1 and swaps c_2, c_3)."""
    one = Fraction(1)
    return [{(): one, (2,): -one}, {(): one, (1,): -one}, {(): one, (0,): -one}]


def polynomial_coefficients(p: Polynomial, basis: list[Word]) -> list[object]:
    """Coefficient vector of p over ``basis``; raises ValueError if p uses a word outside it."""
    extra = [w for w in p if w not in set(basis)]
    if extra:
        raise ValueError(f"polynomial has words outside the basis: {extra[:3]}")
    return [p.get(w, QuadSqrt3(0)) for w in basis]


def weiner_trine_closed_form() -> dict[str, object]:
    """The explicit sums of hermitian squares behind certificate A.

    With the reflections U_k = 2 Q_k - 1 (so U_k^2 = 1) put

        D = U1 - U3,   E = U1 + U3,   W = U1 + U2 + U3,   X+ = sqrt(3) + D,   X- = sqrt(3) - D,
        A  = (3 + D) X+ + (1 + E U2),          B  = (3 + D) X- - (1 + E U2),
        C  = (3 + sqrt(3)) W - U2 X+ - X- (U2 - E),
        C' = (3 - 3 sqrt(3)) W + U2 X- + X+ (U2 - E).

    Then, with r = sqrt(3) and mu = r/2 - 2/3,

        tau_1   = [(3 + 2r) X+^2 + (7 - 2r) W^2] / 432 + (9 - 4r) [3 A*A + C*C] / 3888,
        sigma_1 = [(44r - 69) W^2 + (68r - 85) X-^2 + (6r - 8) (W + U2 X-)*(W + U2 X-)] / 432
                  + (9 - 4r) [3 B*B + C'*C'] / 3888

    satisfy  tau_1 + tau_2 + tau_3 = 1  and  sigma_1 = mu - (Q1 - Q3) + tau_1,  where tau_2, tau_3 are
    the images of tau_1 under Q1 -> Q2 -> Q3 -> Q1.  All nine weights are positive.

    X-^2 enters sigma_1 as the square (U2 X-)*(U2 X-) = X- U2 U2 X-; with that factor the three
    squares in W and U2 X- span two dimensions and the Gram matrix of sigma_1 has rank 4, like
    that of tau_1.

    Returns ``{"mu": mu, "tau_1": [...], "sigma_1": [...]}``; each square is a dict with keys
    ``name``, ``expression``, ``weight`` (a positive `QuadSqrt3`) and ``polynomial`` (the squared
    element, expanded exactly in the projector letters).
    """
    q = QuadSqrt3

    def reflection(k: int) -> Polynomial:
        return {(k,): q(2), (): q(-1)}

    u1, u2, u3 = reflection(0), reflection(1), reflection(2)
    d = poly_add(u1, u3, -1)
    e = poly_add(u1, u3)
    w = poly_add(e, u2)
    x_plus = poly_add({(): SQRT3}, d)
    x_minus = poly_add({(): SQRT3}, d, -1)
    three_plus_d = poly_add({(): q(3)}, d)
    one_plus_eu2 = poly_add({(): q(1)}, poly_mul(e, u2))
    u2_minus_e = poly_add(u2, e, -1)

    a = poly_add(poly_mul(three_plus_d, x_plus), one_plus_eu2)
    b = poly_add(poly_mul(three_plus_d, x_minus), one_plus_eu2, -1)
    c = poly_add(poly_add(poly_scale(w, q(3, 1)), poly_mul(u2, x_plus), -1), poly_mul(x_minus, u2_minus_e), -1)
    c_prime = poly_add(poly_add(poly_scale(w, q(3, -3)), poly_mul(u2, x_minus)), poly_mul(x_plus, u2_minus_e))
    u2_x_minus = poly_mul(u2, x_minus)
    w_plus_u2x = poly_add(w, u2_x_minus)

    def weight(rational: int, root: int, denominator: int) -> QuadSqrt3:
        return q(Fraction(rational, denominator), Fraction(root, denominator))

    def square(name: str, expression: str, wt: QuadSqrt3, polynomial: Polynomial) -> dict[str, object]:
        return {"name": name, "expression": expression, "weight": wt, "polynomial": polynomial}

    return {
        "mu": TRINE_BOUND / 3,
        "tau_1": [
            square("X+", "sqrt(3) + D", weight(3, 2, 432), x_plus),
            square("W", "U1 + U2 + U3", weight(7, -2, 432), w),
            square("A", "(3 + D)(sqrt(3) + D) + 1 + E*U2", weight(9, -4, 1296), a),
            square("C", "(3 + sqrt(3))*W - U2*(sqrt(3) + D) - (sqrt(3) - D)*(U2 - E)", weight(9, -4, 3888), c),
        ],
        "sigma_1": [
            square("W", "U1 + U2 + U3", weight(-69, 44, 432), w),
            square("U2*X-", "U2*(sqrt(3) - D)", weight(-85, 68, 432), u2_x_minus),
            square("W + U2*X-", "W + U2*(sqrt(3) - D)", weight(-8, 6, 432), w_plus_u2x),
            square("B", "(3 + D)(sqrt(3) - D) - (1 + E*U2)", weight(9, -4, 1296), b),
            square("C'", "(3 - 3*sqrt(3))*W + U2*(sqrt(3) - D) + (sqrt(3) + D)*(U2 - E)", weight(9, -4, 3888), c_prime),
        ],
    }


def rotate_gram(gram: list[list[object]], basis: list[Word], permutation: tuple[int, ...]) -> list[list[object]]:
    """Gram matrix of the image of v^* G v under the letter relabelling Q_k -> Q_{permutation[k]}."""
    index = {w: i for i, w in enumerate(basis)}
    image = [index[tuple(permutation[x] for x in w)] for w in basis]
    size = len(basis)
    out: list[list[object]] = [[None] * size for _ in range(size)]
    for i in range(size):
        for j in range(size):
            out[image[i]][image[j]] = gram[i][j]
    return out


def build_weiner_trine_certificate_a() -> dict[str, object]:
    """Certificate A (JSON-ready) assembled from `weiner_trine_closed_form`, with exact arithmetic."""
    form = weiner_trine_closed_form()
    words = WEINER_WORDS
    size = len(words)
    factors: dict[str, list[tuple[object, list[object]]]] = {}
    encoded: dict[str, list[dict[str, object]]] = {}
    for name in ("tau_1", "sigma_1"):
        factors[name] = []
        encoded[name] = []
        for sq in form[name]:
            coefficients = polynomial_coefficients(sq["polynomial"], words)
            factors[name].append((sq["weight"], coefficients))
            encoded[name].append(
                {
                    "name": sq["name"],
                    "expression": sq["expression"],
                    "weight": sq["weight"].to_json(),
                    "coefficients": [QuadSqrt3.coerce(x).to_json() for x in coefficients],
                }
            )
    t1 = gram_from_sos_factors(factors["tau_1"], size)
    s1 = gram_from_sos_factors(factors["sigma_1"], size)
    t_mats = [t1, rotate_gram(t1, words, _ROTATION)]
    t_mats.append(rotate_gram(t_mats[1], words, _ROTATION))
    s_mats = [s1, rotate_gram(s1, words, _ROTATION)]
    s_mats.append(rotate_gram(s_mats[1], words, _ROTATION))

    def encode(m: list[list[object]]) -> list[list[list[str]]]:
        return [[QuadSqrt3.coerce(x).to_json() for x in row] for row in m]

    return {
        "letters": WEINER_LETTERS["symmetric"],
        "objective": ["Q1 - Q3", "Q2 - Q1", "Q3 - Q2"],
        "mu": [form["mu"].to_json()] * 3,
        "bound": TRINE_BOUND.to_json(),
        "T": [encode(m) for m in t_mats],
        "S": [encode(m) for m in s_mats],
        "sos_factors": encoded,
    }


def _parse_words(raw: object) -> list[Word]:
    if not isinstance(raw, list) or not raw:
        raise ValueError("'words' must be a non-empty list")
    words: list[Word] = []
    for item in raw:
        w = tuple(item)
        if any(isinstance(x, bool) or not isinstance(x, int) or not 0 <= x < 3 for x in w):
            raise ValueError(f"word {item!r} is not a word in the letters 0, 1, 2")
        if not is_reduced(w):
            raise ValueError(f"word {item!r} is not reduced")
        words.append(w)
    if len(set(words)) != len(words):
        raise ValueError("basis words must be distinct")
    return words


def _parse_matrix(raw: object, size: int, parse) -> list[list[object]]:
    if not isinstance(raw, list) or len(raw) != size or any(not isinstance(r, list) or len(r) != size for r in raw):
        raise ValueError(f"expected a {size}x{size} matrix")
    return [[parse(x) for x in row] for row in raw]


def _parse_triple(raw: object, what: str) -> list:
    if not isinstance(raw, list) or len(raw) != 3:
        raise ValueError(f"'{what}' must list exactly three items")
    return raw


def _is_symmetric(m: list[list[object]]) -> bool:
    n = len(m)
    return all(m[i][j] == m[j][i] for i in range(n) for j in range(i + 1, n))


def _identity_checks(
    taus: list[Polynomial], sigmas: list[Polynomial], mus: list[object], objective: list[Polynomial]
) -> tuple[bool, list[bool]]:
    """tau_1 + tau_2 + tau_3 = 1 and sigma_i = mu_i - c_i + tau_i, as exact polynomial identities."""
    total: Polynomial = {}
    for tau in taus:
        total = poly_add(total, tau)
    partition = total == {(): 1}
    sigma_ok = []
    for i in range(3):
        rhs = poly_add(poly_add({(): mus[i]} if mus[i] != 0 else {}, objective[i], -1), taus[i])
        sigma_ok.append(sigmas[i] == rhs)
    return partition, sigma_ok


def _beats_published_bound(bound: object) -> bool:
    """Exact test of  bound < (3*sqrt(15) - 9)/4,  i.e.  4*bound + 9 < sqrt(135)."""
    shifted = QuadSqrt3.coerce(bound) * 4 + 9
    return shifted <= 0 or shifted * shifted < PUBLISHED_BOUND_SQUARE


def _check_certificate_a(cert: dict, words: list[Word]) -> dict[str, object]:
    size = len(words)
    report: dict[str, object] = {"valid": False}
    mus = [QuadSqrt3.from_json(x) for x in _parse_triple(cert["mu"], "mu")]
    t_mats = [_parse_matrix(m, size, QuadSqrt3.from_json) for m in _parse_triple(cert["T"], "T")]
    s_mats = [_parse_matrix(m, size, QuadSqrt3.from_json) for m in _parse_triple(cert["S"], "S")]

    report["symmetric"] = all(_is_symmetric(m) for m in t_mats + s_mats)
    decompositions = [exact_ldl_quad_sqrt3(m) for m in t_mats + s_mats]
    report["psd"] = [bool(d["psd"]) for d in decompositions]
    report["psd_messages"] = [str(d["message"]) for d in decompositions]
    report["ranks"] = [d["rank"] for d in decompositions]

    objective = weiner_objective("symmetric")
    taus = [gram_polynomial(m, words) for m in t_mats]
    sigmas = [gram_polynomial(m, words) for m in s_mats]
    partition, sigma_ok = _identity_checks(taus, sigmas, mus, objective)
    report["partition_identity"] = partition
    report["sigma_identities"] = sigma_ok

    bound = mus[0] + mus[1] + mus[2]
    report["bound"] = bound
    report["bound_is_trine_value"] = bound == TRINE_BOUND
    report["beats_published_bound"] = _beats_published_bound(bound)

    # Structure: S_3 covariance.  Not needed for validity; recorded because the proof note uses it.
    swap = _reflection_swap_images()
    report["s3_covariant"] = (
        mus[0] == mus[1] == mus[2]
        and all(relabel(taus[i], _ROTATION) == taus[(i + 1) % 3] for i in range(3))
        and all(relabel(sigmas[i], _ROTATION) == sigmas[(i + 1) % 3] for i in range(3))
        and substitute(taus[0], swap) == taus[0]
        and substitute(sigmas[0], swap) == sigmas[0]
    )

    # Explicit weighted squares for tau_1 and sigma_1, multiplied out independently of the Gram matrices.
    raw = cert["sos_factors"]
    parsed: dict[str, list[tuple[QuadSqrt3, list[QuadSqrt3]]]] = {}
    for name in ("tau_1", "sigma_1"):
        parsed[name] = [
            (QuadSqrt3.from_json(f["weight"]), [QuadSqrt3.from_json(x) for x in f["coefficients"]]) for f in raw[name]
        ]
        if not parsed[name] or any(len(coefficients) != size for _, coefficients in parsed[name]):
            raise ValueError("an SOS factor list is empty or does not match the basis")
    tau_1 = sos_polynomial(parsed["tau_1"], words)
    sigma_1 = sos_polynomial(parsed["sigma_1"], words)
    tau_2 = relabel(tau_1, _ROTATION)
    tau_3 = relabel(tau_2, _ROTATION)
    mu = TRINE_BOUND / 3
    factor_report: dict[str, object] = {
        "weights_positive": all(w > 0 for name in parsed for w, _ in parsed[name]),
        "partition_identity": poly_add(poly_add(tau_1, tau_2), tau_3) == {(): 1},
        "sigma_identity": sigma_1 == poly_add(poly_add({(): mu}, objective[0], -1), tau_1),
        "match_gram_matrices": gram_from_sos_factors(parsed["tau_1"], size) == t_mats[0]
        and gram_from_sos_factors(parsed["sigma_1"], size) == s_mats[0],
    }
    factor_report["valid"] = all(factor_report.values())
    factor_report["counts"] = {name: len(parsed[name]) for name in parsed}
    report["sos_factors"] = factor_report

    report["valid"] = bool(
        report["symmetric"]
        and all(report["psd"])
        and partition
        and all(sigma_ok)
        and report["bound_is_trine_value"]
        and factor_report["valid"]
    )
    return report


def _check_certificate_b(cert: dict, words: list[Word]) -> dict[str, object]:
    size = len(words)
    report: dict[str, object] = {"valid": False}
    mus = [_exact_fraction(x) for x in _parse_triple(cert["mu"], "mu")]
    t_mats = [_parse_matrix(m, size, _exact_fraction) for m in _parse_triple(cert["T"], "T")]
    s_mats = [_parse_matrix(m, size, _exact_fraction) for m in _parse_triple(cert["S"], "S")]

    report["symmetric"] = all(_is_symmetric(m) for m in t_mats + s_mats)
    oracle = [verify_exact_rational_psd(m) for m in t_mats + s_mats]
    report["psd"] = [ok for ok, _ in oracle]
    report["psd_messages"] = [msg for _, msg in oracle]

    taus = [gram_polynomial(m, words) for m in t_mats]
    sigmas = [gram_polynomial(m, words) for m in s_mats]
    partition, sigma_ok = _identity_checks(taus, sigmas, mus, weiner_objective("helstrom"))
    report["partition_identity"] = partition
    report["sigma_identities"] = sigma_ok

    bound = mus[0] + mus[1] + mus[2]
    excess = QuadSqrt3.coerce(bound) - TRINE_BOUND
    report["bound"] = bound
    report["excess"] = excess
    report["excess_within_limit"] = excess <= _EXCESS_LIMIT
    report["beats_published_bound"] = _beats_published_bound(bound)
    report["valid"] = bool(
        report["symmetric"]
        and all(report["psd"])
        and partition
        and all(sigma_ok)
        and report["excess_within_limit"]
        and report["beats_published_bound"]
    )
    return report


def _check_trine_witness(witness: dict) -> dict[str, object]:
    """Exact lower bound from explicit qubit states, projectors and a dual operator Y >= rho_i.

    For any projectors Q_k, Tr(P (rho_i - rho_j)) <= (1/2)||rho_i - rho_j||_1 gives
    T >= sum_i Tr(rho_i c_i), and S <= Tr(Y) whenever Y >= rho_i for all i.  Hence
    beta = T - S >= sum_i Tr(rho_i c_i) - Tr(Y) for the given states.
    """
    report: dict[str, object] = {"valid": False}
    states = [_parse_matrix(m, 2, QuadSqrt3.from_json) for m in _parse_triple(witness["states"], "states")]
    projectors = [_parse_matrix(m, 2, QuadSqrt3.from_json) for m in _parse_triple(witness["projectors"], "projectors")]
    dual = _parse_matrix(witness["dual_Y"], 2, QuadSqrt3.from_json)

    report["states_are_density_matrices"] = all(
        _is_symmetric(rho) and _trace(rho) == 1 and verify_exact_quad_sqrt3_psd(rho)[0] for rho in states
    )
    report["projectors_are_projectors"] = all(_is_symmetric(p) and _matmul(p, p) == p for p in projectors)
    report["dual_feasible"] = _is_symmetric(dual) and all(
        verify_exact_quad_sqrt3_psd([[dual[i][j] - rho[i][j] for j in range(2)] for i in range(2)])[0]
        for rho in states
    )
    value = -_trace(dual)
    for rho, c in zip(states, weiner_objective("symmetric"), strict=True):
        value = value + _trace(_matmul(rho, evaluate_polynomial(c, projectors)))
    report["value"] = value
    report["value_is_trine_value"] = value == TRINE_BOUND
    report["valid"] = bool(
        report["states_are_density_matrices"]
        and report["projectors_are_projectors"]
        and report["dual_feasible"]
        and report["value_is_trine_value"]
    )
    return report


def verify_weiner_trine_exact_certificate(cert: dict) -> dict[str, object]:
    """Verify a certificate file for Weiner's Conjecture 6.3; exact arithmetic only.

    ``cert["words"]`` is the common Gram basis v (reduced words in the letters 0, 1, 2).

    Certificate A (``certificate_A``), over Q(sqrt(3)), zero slack, letters (Q1, Q2, Q3):
      * the six Gram matrices T_i, S_i are symmetric and PSD (exact LDL^T over Q(sqrt(3)));
      * tau_1 + tau_2 + tau_3 = 1 and sigma_i = mu_i - c_i + tau_i hold word by word in the free
        *-algebra of three projectors, where tau_i = v^* T_i v and sigma_i = v^* S_i v;
      * mu_1 + mu_2 + mu_3 = 3*sqrt(3)/2 - 2 exactly;
      * the listed weighted squares for tau_1 and sigma_1 have positive weights, multiply out to
        polynomials satisfying the same identities, and reproduce T_1 and S_1 entry by entry.
    Certificate B (``certificate_B``), over Q only, letters (P12, P13, P23) and the unshifted
    objective, so it uses neither Q(sqrt(3)) nor the relabelling behind certificate A:
      * six Gram matrices certified PSD by `qc_lab.oracles.verify_exact_rational_psd`, the same
        identities, and a bound within 1e-10 of 3*sqrt(3)/2 - 2 (hence below (3*sqrt(15) - 9)/4).
    Trine witness (``trine_witness``): exact qubit data with beta >= 3*sqrt(3)/2 - 2, so the bound
    of certificate A is attained.

    Returns a report dict; ``report["valid"]`` is True iff all three parts verify.  Malformed input
    yields ``valid == False`` with the reason in ``report["errors"]`` instead of an exception.
    """
    report: dict[str, object] = {"valid": False, "errors": []}
    try:
        words = _parse_words(cert["words"])
    except (KeyError, TypeError, ValueError) as exc:
        report["errors"].append(f"words: {exc}")
        return report
    report["basis_size"] = len(words)
    checks = (
        ("certificate_A", lambda: _check_certificate_a(cert["certificate_A"], words)),
        ("certificate_B", lambda: _check_certificate_b(cert["certificate_B"], words)),
        ("trine_witness", lambda: _check_trine_witness(cert["trine_witness"])),
    )
    for name, check in checks:
        try:
            report[name] = check()
        except (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError) as exc:
            report[name] = {"valid": False}
            report["errors"].append(f"{name}: {type(exc).__name__}: {exc}")
    report["valid"] = all(report[name]["valid"] for name, _ in checks)
    if report["valid"]:
        # The upper bound (A) and the lower bound (witness) coincide: beta_Q = 3*sqrt(3)/2 - 2.
        report["quantum_value"] = TRINE_BOUND
    return report
