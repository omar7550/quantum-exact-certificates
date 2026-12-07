from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction


def gf2_rank(matrix: list[list[int]]) -> int:
    """Exact rank over GF(2) using bitmask Gaussian elimination."""
    if not matrix:
        return 0
    rows = []
    for r in matrix:
        mask = 0
        for idx, val in enumerate(r):
            if val & 1:
                mask |= 1 << idx
        if mask:
            rows.append(mask)
    basis: dict[int, int] = {}
    for row in rows:
        x = row
        while x:
            pivot = x.bit_length() - 1
            if pivot in basis:
                x ^= basis[pivot]
            else:
                basis[pivot] = x
                break
    return len(basis)


def verify_css_code_params(hx: list[list[int]], hz: list[list[int]]) -> dict[str, int | bool]:
    """Verify CSS orthogonality H_X * H_Z^T = 0 (mod 2) and exact [[n, k]] parameters.

    Note: distance d requires an exact ILP/SAT lower-bound proof; probabilistic
    estimators provide upper bounds only and are intentionally NOT computed here.
    """
    if not hx or not hz:
        raise ValueError("H_X and H_Z must be non-empty")
    n = len(hx[0])
    if any(len(r) != n for r in hx) or any(len(r) != n for r in hz):
        raise ValueError("All parity-check rows must have equal length n")

    commutes = True
    for rx in hx:
        for rz in hz:
            dot = sum((a & 1) & (b & 1) for a, b in zip(rx, rz, strict=True)) & 1
            if dot != 0:
                commutes = False
                break
        if not commutes:
            break

    rx_rank = gf2_rank(hx)
    rz_rank = gf2_rank(hz)
    k = n - rx_rank - rz_rank
    return {
        "valid_css": commutes and k >= 0,
        "commutes": commutes,
        "n": n,
        "rank_hx": rx_rank,
        "rank_hz": rz_rank,
        "k": k,
    }


def verify_stabilizer_code_params(h: list[list[int]]) -> dict[str, int | bool]:
    """Verify symplectic commutation H_X H_Z^T + H_Z H_X^T = 0 (mod 2) and exact [[n, k]] parameters.

    ``h`` is the binary check matrix H = [H_X | H_Z] of shape (m, 2n) of a general (not necessarily
    CSS) stabilizer code: row j is the Pauli operator with X part ``h[j][:n]`` and Z part
    ``h[j][n:]``, up to phase.  Entries are read mod 2.  k = n - rank(H) over GF(2); commuting rows
    span an isotropic space, so rank(H) <= n and k >= 0 whenever ``commutes`` holds.

    Note: as for CSS codes, the distance d needs an exact lower-bound proof and is NOT computed here
    (see ``qc_lab.distance_ilp``).
    """
    if len(h) == 0:
        raise ValueError("H must be non-empty")
    width = len(h[0])
    if any(len(r) != width for r in h):
        raise ValueError("All check rows must have equal length 2n")
    if width % 2:
        raise ValueError("Check rows must have even length 2n: H = [H_X | H_Z]")
    n = width // 2

    x_masks = []
    z_masks = []
    for r in h:
        x_mask = z_mask = 0
        for idx in range(n):
            if r[idx] & 1:
                x_mask |= 1 << idx
            if r[n + idx] & 1:
                z_mask |= 1 << idx
        x_masks.append(x_mask)
        z_masks.append(z_mask)
    # <h_i, h_j> = x_i.z_j + z_i.x_j (mod 2); it vanishes for i == j.
    commutes = all(
        ((x_masks[i] & z_masks[j]).bit_count() + (z_masks[i] & x_masks[j]).bit_count()) & 1 == 0
        for i in range(len(h))
        for j in range(i)
    )

    rank = gf2_rank([[val & 1 for val in r] for r in h])
    k = n - rank
    return {
        "valid_stabilizer": commutes and k >= 0,
        "commutes": commutes,
        "n": n,
        "rank": rank,
        "k": k,
    }


def css_stabilizer_matrix(hx: list[list[int]], hz: list[list[int]]) -> list[list[int]]:
    """The check matrix [[H_X, 0], [0, H_Z]] of shape (r_x + r_z, 2n) of the CSS code (H_X, H_Z).

    Its rows commute iff H_X H_Z^T = 0 (mod 2), and its rank is rank(H_X) + rank(H_Z).
    """
    if not hx or not hz:
        raise ValueError("H_X and H_Z must be non-empty")
    n = len(hx[0])
    if any(len(r) != n for r in hx) or any(len(r) != n for r in hz):
        raise ValueError("All parity-check rows must have equal length n")
    zero = [0] * n
    return [[val & 1 for val in r] + zero for r in hx] + [zero + [val & 1 for val in r] for r in hz]


def verify_exact_rational_psd(matrix: list[list[Fraction | int]]) -> tuple[bool, str]:
    """Certify positive semidefiniteness of a symmetric matrix over Q via exact LDL^T.

    Used to turn floating-point NPA / SDP dual outputs into Grade A machine-checked bounds.
    """
    n = len(matrix)
    if n == 0 or any(len(row) != n for row in matrix):
        return False, "Matrix must be non-empty and square"

    a = [[Fraction(x) for x in row] for row in matrix]
    for i in range(n):
        for j in range(i + 1, n):
            if a[i][j] != a[j][i]:
                return False, f"Matrix is not symmetric at ({i}, {j})"

    # Pivoted rational LDL^T (handles rank-deficient semidefinite matrices cleanly)
    work = [row[:] for row in a]
    for k in range(n):
        # Find largest diagonal pivot in remaining submatrix
        piv = max(range(k, n), key=lambda idx: work[idx][idx])
        if work[piv][piv] < 0:
            return False, f"Negative pivot {work[piv][piv]} at step {k}"
        if work[piv][piv] == 0:
            # Remaining block must be identically zero to be PSD
            for i in range(k, n):
                for j in range(k, n):
                    if work[i][j] != 0:
                        return False, f"Zero diagonal with nonzero off-diagonal ({i},{j})={work[i][j]}"
            return True, "Exact rational PSD verified (semidefinite rank-deficient)"

        if piv != k:
            work[k], work[piv] = work[piv], work[k]
            for row in work:
                row[k], row[piv] = row[piv], row[k]

        d_k = work[k][k]
        tail = [work[k][j] for j in range(k + 1, n)]
        for i_idx, i in enumerate(range(k + 1, n)):
            factor = tail[i_idx] / d_k
            work[i][k] = Fraction(0)
            work[k][i] = Fraction(0)
            for j_idx, j in enumerate(range(k + 1, n)):
                work[i][j] -= factor * tail[j_idx]

    return True, "Exact rational PSD verified (full rank)"


@dataclass(frozen=True)
class DyadicCyclotomic:
    """Exact element of Z[1/sqrt(2), i] = Z[zeta_8, 1/2], zero floating point.

    Represented as (a + b*w + c*w^2 + d*w^3) / 2^k where w = exp(i*pi/4), w^4 = -1.
    """

    a: int
    b: int
    c: int
    d: int
    k: int = 0

    def reduced(self) -> DyadicCyclotomic:
        a, b, c, d, k = self.a, self.b, self.c, self.d, self.k
        if a == 0 and b == 0 and c == 0 and d == 0:
            return DyadicCyclotomic(0, 0, 0, 0, 0)
        while k > 0 and (a & 1) == 0 and (b & 1) == 0 and (c & 1) == 0 and (d & 1) == 0:
            a >>= 1
            b >>= 1
            c >>= 1
            d >>= 1
            k -= 1
        return DyadicCyclotomic(a, b, c, d, k)

    def __add__(self, other: DyadicCyclotomic) -> DyadicCyclotomic:
        if self.k >= other.k:
            shift = self.k - other.k
            return DyadicCyclotomic(
                self.a + (other.a << shift),
                self.b + (other.b << shift),
                self.c + (other.c << shift),
                self.d + (other.d << shift),
                self.k,
            ).reduced()
        return other + self

    def __mul__(self, other: DyadicCyclotomic) -> DyadicCyclotomic:
        # w^4 = -1, w^5 = -w, w^6 = -w^2
        a = self.a * other.a - self.b * other.d - self.c * other.c - self.d * other.b
        b = self.a * other.b + self.b * other.a - self.c * other.d - self.d * other.c
        c = self.a * other.c + self.b * other.b + self.c * other.a - self.d * other.d
        d = self.a * other.d + self.b * other.c + self.c * other.b + self.d * other.a
        return DyadicCyclotomic(a, b, c, d, self.k + other.k).reduced()


ZERO = DyadicCyclotomic(0, 0, 0, 0, 0)
ONE = DyadicCyclotomic(1, 0, 0, 0, 0)
INV_SQRT2 = DyadicCyclotomic(0, 1, 0, -1, 1)  # (w - w^3) / 2 = sqrt(2)/2 = 1/sqrt(2)
OMEGA = DyadicCyclotomic(0, 1, 0, 0, 0)  # exp(i*pi/4) (T gate phase)
