"""Exact verifier for qudit triorthogonal codes over a prime field F_p.

Definitions follow S. Prakash and K. L. Ramya, "Short qudit triorthogonal codes from doubling",
arXiv:2610.29457v1, Section 2.2 (conventions of arXiv:2610.08012):

* ``H`` is an m x n matrix over F_p with independent rows; row 0 is the logical row ``y`` and rows
  1..m-1 span the stabilizer space ``A``.
* ``(H, c)`` with ``c`` in (F_p^x)^n is triorthogonal (Definition 1) if
  tau_c(h^a, h^b, h^e) = sum_l c_l h^a_l h^b_l h^e_l = 0 for every multiset {a, b, e} of rows other
  than {y, y, y}, and lambda = tau_c(y, y, y) != 0.
* The distance is the Z-distance d = min{wt(v) : v in A^perp minus H^perp}; the vectors of
  A^perp minus H^perp are the nontrivial Z-logicals.  ``A_d`` counts them as vectors.
* k = rank(H) - rank(A) is the number of logical qudits (1 for these codes).

Everything is plain Python integer arithmetic modulo p; there is no floating point anywhere.
Two independent distance routines are provided: one enumerates, for every support, the kernel
of the restricted stabilizer matrix; the other enumerates every vector of the given weight.
"""

from __future__ import annotations

import hashlib
import json
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from typing import Iterable, Sequence

Matrix = list[list[int]]


def is_prime(p: int) -> bool:
    if p < 2:
        return False
    i = 2
    while i * i <= p:
        if p % i == 0:
            return False
        i += 1
    return True


def reduce_matrix(M: Sequence[Sequence[int]], p: int) -> Matrix:
    return [[int(x) % p for x in row] for row in M]


def rank_mod_p(M: Sequence[Sequence[int]], p: int) -> int:
    """Rank over F_p by Gaussian elimination."""
    rows = reduce_matrix(M, p)
    if not rows:
        return 0
    ncols = len(rows[0])
    rank = 0
    for col in range(ncols):
        piv = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], p - 2, p)
        rows[rank] = [(x * inv) % p for x in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][col]:
                f = rows[i][col]
                rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[rank])]
        rank += 1
        if rank == len(rows):
            break
    return rank


def nullspace_mod_p(M: Sequence[Sequence[int]], ncols: int, p: int) -> Matrix:
    """Basis of {v in F_p^ncols : M v = 0}."""
    rows = reduce_matrix(M, p)
    pivots: list[int] = []
    rank = 0
    for col in range(ncols):
        piv = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], p - 2, p)
        rows[rank] = [(x * inv) % p for x in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][col]:
                f = rows[i][col]
                rows[i] = [(a - f * b) % p for a, b in zip(rows[i], rows[rank])]
        pivots.append(col)
        rank += 1
        if rank == len(rows):
            break
    free = [c for c in range(ncols) if c not in pivots]
    basis: Matrix = []
    for fcol in free:
        v = [0] * ncols
        v[fcol] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-rows[i][fcol]) % p
        basis.append(v)
    return basis


def tau(c: Sequence[int], a: Sequence[int], b: Sequence[int], e: Sequence[int], p: int) -> int:
    return sum(cl * al * bl * el for cl, al, bl, el in zip(c, a, b, e)) % p


def triorthogonality_report(H: Sequence[Sequence[int]], c: Sequence[int], p: int) -> dict:
    """Evaluate every condition of Definition 1 of arXiv:2610.29457v1.

    Conditions are grouped as single (a = b = e), pair (two distinct row indices) and triple
    (three distinct row indices).  The multiset {0, 0, 0} is the logical exponent lambda.
    """
    H = reduce_matrix(H, p)
    m = len(H)
    counts = {"single": 0, "pair": 0, "triple": 0}
    violations: list[list[int]] = []
    lam = None
    for a, b, e in combinations_with_replacement(range(m), 3):
        t = tau(c, H[a], H[b], H[e], p)
        kind = "single" if a == b == e else ("pair" if len({a, b, e}) == 2 else "triple")
        if (a, b, e) == (0, 0, 0):
            lam = t
            if t == 0:
                violations.append([a, b, e, t])
            continue
        counts[kind] += 1
        if t != 0:
            violations.append([a, b, e, t])
    return {
        "rows": m,
        "conditions_checked": counts,
        "conditions_total": sum(counts.values()),
        "lambda": lam,
        "violations": violations,
        "triorthogonal": not violations and lam not in (None, 0),
    }


def _kernel_vectors(basis: Matrix, p: int) -> Iterable[list[int]]:
    k = len(basis)
    w = len(basis[0]) if basis else 0
    for coeffs in product(range(p), repeat=k):
        if not any(coeffs):
            continue
        v = [0] * w
        for cf, b in zip(coeffs, basis):
            if cf:
                v = [(x + cf * y) % p for x, y in zip(v, b)]
        yield v


def z_logicals_of_weight(H: Sequence[Sequence[int]], p: int, w: int) -> tuple[int, list[int] | None]:
    """Count Z-logicals of weight exactly w (method 1: kernel of A restricted to each support).

    Returns (count, first witness found), the witness as a length-n vector.
    """
    H = reduce_matrix(H, p)
    y, A = H[0], H[1:]
    n = len(y)
    count = 0
    witness = None
    for J in combinations(range(n), w):
        sub = [[row[j] for j in J] for row in A]
        if A and rank_mod_p(sub, p) == w:
            continue
        basis = nullspace_mod_p(sub, w, p) if A else [[1 if i == j else 0 for i in range(w)] for j in range(w)]
        for v in _kernel_vectors(basis, p):
            if all(v) and sum(y[j] * x for j, x in zip(J, v)) % p:
                count += 1
                if witness is None:
                    witness = [0] * n
                    for j, x in zip(J, v):
                        witness[j] = x
    return count, witness


def z_logicals_of_weight_naive(H: Sequence[Sequence[int]], p: int, w: int) -> int:
    """Count Z-logicals of weight exactly w (method 2: every vector of weight w is tested)."""
    H = reduce_matrix(H, p)
    y, A = H[0], H[1:]
    n = len(y)
    cols = [tuple(row[l] for row in A) for l in range(n)]
    r = len(A)
    count = 0
    nonzero = range(1, p)
    for J in combinations(range(n), w):
        cj = [cols[j] for j in J]
        yj = [y[j] for j in J]
        for v in product(nonzero, repeat=w):
            ok = True
            for i in range(r):
                if sum(x * col[i] for x, col in zip(v, cj)) % p:
                    ok = False
                    break
            if ok and sum(x * yy for x, yy in zip(v, yj)) % p:
                count += 1
    return count


def is_z_logical(H: Sequence[Sequence[int]], p: int, v: Sequence[int]) -> bool:
    H = reduce_matrix(H, p)
    y, A = H[0], H[1:]
    if any(sum(a * x for a, x in zip(row, v)) % p for row in A):
        return False
    return sum(a * x for a, x in zip(y, v)) % p != 0


def z_distance(H: Sequence[Sequence[int]], p: int, wmax: int) -> dict:
    """Exact Z-distance by complete enumeration of all weights 1..d (stops at the first w with logicals)."""
    counts: dict[int, int] = {}
    for w in range(1, wmax + 1):
        cnt, wit = z_logicals_of_weight(H, p, w)
        counts[w] = cnt
        if cnt:
            return {"d": w, "A_d": cnt, "witness": wit, "counts_by_weight": counts}
    return {"d": None, "A_d": 0, "witness": None, "counts_by_weight": counts}


def certify_code(H: Sequence[Sequence[int]], c: Sequence[int], p: int, d_claim: int,
                 naive_crosscheck: bool = True) -> dict:
    """Full exact certificate of a claimed triorthogonal [[n,1,d_claim]]_p code."""
    if not is_prime(p) or p == 2:
        raise ValueError("p must be an odd prime")
    H = reduce_matrix(H, p)
    c = [int(x) % p for x in c]
    n = len(H[0])
    if any(len(row) != n for row in H) or len(c) != n:
        raise ValueError("shape mismatch")
    m = len(H)
    rank_H = rank_mod_p(H, p)
    rank_A = rank_mod_p(H[1:], p) if m > 1 else 0
    tri = triorthogonality_report(H, c, p)
    dist = z_distance(H, p, d_claim + 1)
    out = {
        "p": p,
        "n": n,
        "m_rows": m,
        "r_stabilizer_rows": m - 1,
        "coefficients_nonzero": all(c),
        "rank_H": rank_H,
        "rank_A": rank_A,
        "rows_independent": rank_H == m,
        "k": rank_H - rank_A,
        "triorthogonality": tri,
        "distance": dist,
    }
    ok = (out["coefficients_nonzero"] and out["rows_independent"] and out["k"] == 1
          and tri["triorthogonal"] and dist["d"] == d_claim)
    if ok and dist["witness"] is not None:
        ok = is_z_logical(H, p, dist["witness"]) and sum(1 for x in dist["witness"] if x) == d_claim
    if naive_crosscheck:
        naive = {w: z_logicals_of_weight_naive(H, p, w) for w in range(1, d_claim + 1)}
        out["naive_counts_by_weight"] = naive
        agree = all(naive[w] == dist["counts_by_weight"].get(w) for w in naive)
        out["naive_agrees"] = agree
        ok = ok and agree
    out["certified"] = bool(ok)
    return out


def unit_coefficient_cost(c: Sequence[int], p: int) -> int | None:
    """Cost of Appendix B of arXiv:2610.29457v1 for p = 7: a coefficient in the class +-k (k = 1, 2, 3)
    costs k qudits; minimised over a global rescaling of the coefficient vector (lambda changes with it).
    Returns None for p != 7."""
    if p != 7:
        return None
    cls = {1: 1, 6: 1, 2: 2, 5: 2, 3: 3, 4: 3}
    return min(sum(cls[(mu * x) % 7] for x in c) for mu in range(1, 7))


# ---------------------------------------------------------------------------------------------
# File formats
# ---------------------------------------------------------------------------------------------

def code_text(H: Sequence[Sequence[int]], c: Sequence[int], p: int, header: Sequence[str] = ()) -> str:
    """Canonical text file: comment lines, 'p <p>', 'c <coefficients>', '-' then rows (row 0 logical)."""
    lines = [f"# {h}" for h in header]
    lines.append(f"p {p}")
    lines.append("c " + " ".join(str(int(x) % p) for x in c))
    lines.append("H")
    for row in H:
        lines.append(" ".join(str(int(x) % p) for x in row))
    return "\n".join(lines) + "\n"


def parse_code_text(text: str) -> tuple[Matrix, list[int], int]:
    p = None
    c = None
    rows: Matrix = []
    in_rows = False
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        if s.startswith("p "):
            p = int(s.split()[1])
        elif s.startswith("c "):
            c = [int(x) for x in s.split()[1:]]
        elif s == "H":
            in_rows = True
        elif in_rows:
            rows.append([int(x) for x in s.split()])
    if p is None or c is None or not rows:
        raise ValueError("malformed code file")
    return rows, c, p


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_json(path: Path) -> dict:
    return json.loads(Path(path).read_text())
