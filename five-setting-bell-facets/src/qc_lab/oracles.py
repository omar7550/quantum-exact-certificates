"""Exact rational PSD oracle via pivoted LDL^T decomposition (zero floating point)."""

from __future__ import annotations

from fractions import Fraction


def verify_exact_rational_psd(matrix: list[list[Fraction | int]]) -> tuple[bool, str]:
    """Certify positive semidefiniteness of a symmetric matrix over Q via exact LDL^T."""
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
        piv = max(range(k, n), key=lambda idx: work[idx][idx])
        if work[piv][piv] < 0:
            return False, f"Negative pivot {work[piv][piv]} at step {k}"
        if work[piv][piv] == 0:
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
