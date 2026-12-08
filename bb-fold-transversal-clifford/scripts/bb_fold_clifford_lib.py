"""Exact GF(2) symplectic and Z4-phase fold-transversal Clifford library for BB / 2BGA CSS qLDPC codes.

Zero floating-point arithmetic, zero ``assert`` statements, strict JSON parsing
(rejecting duplicate keys, NaN/Infinity, floats, CR/NUL bytes, and symlinks), and
from-scratch exact verification of:
  1. Bivariate Bicycle (BB) / abelian 2BGA CSS codes H_X = [A | B], H_Z = [B^T | A^T],
     exact H_X H_Z^T = 0 mod 2, exact ranks, k, check weights, qubit degrees, Tanner
     graph connectivity, and canonical symplectic logical basis (L_X, L_Z) with
     L_X H_Z^T = 0, L_Z H_X^T = 0, and L_X L_Z^T = I_k mod 2.
  2. Exact affine CSS automorphism group Aut_aff(C) (translations T_x, T_y plus all
     block-preserving and block-swapping group automorphisms M in Aut(Z_ell x Z_m)
     up to monomial shifts), verified directly on raw (H_X, H_Z) rowspaces over GF(2)
     together with exact symplectic matrices M(pi) in Sp(2k, 2).
  3. Exact ZX-duality fold-transversal Hadamard gates U_H(tau) = H^(x n) P_tau
     and exact symplectic action M(U_H) in Sp(2k, 2).
  4. Exact Pauli-frame-corrected Z4-phase fold-transversal diagonal S/CZ gates
     Z(u) U_S(tau) for ANY ZX-duality involution tau (tau^2 = id, tau(row(H_X)) = row(H_Z)):
       - Direct exact Z4-phase Pauli conjugation on every generator of H_X and H_Z
         (tracking S -> +1 mod 4, S^dagger -> +3 mod 4 on fixed points, and
         CZ(a, b) X_a X_b CZ(a, b) = - X_a X_b Z_a Z_b -> +2 mod 4 on 2-cycles).
       - Explicit GF(2) Pauli frame solve H_X u^T = sign_vec mod 2 and from-scratch
         verification that Z(u) U_S(tau) maps every generator of H_X and H_Z to an
         exact +1-phase stabilizer in S.
       - Depth-1 physical disjointness verification (every physical qubit in at most
         one S/S^dagger or CZ gate).
       - Exact symmetric phase/CZ matrix B (B = B^T mod 2), exact GF(2) rank(B),
         and basis-invariant diagonal weight diag_weight(B) distinguishing pure
         alternating logical CZ (diag_weight == 0) from genuine non-alternating
         logical S + CZ (diag_weight > 0).
       - Dual S_X-type gate conjugation check H^(x n) (Z(u) U_S(tau)) H^(x n).
  5. Exact arbitrary-precision logical Clifford subgroup order |G_log| inside Sp(2k, 2)
     via deterministic Schreier-Sims over GF(2)^{2k} with invariant-subspace base
     selection.
  6. Fail-closed validators for Engine 1 (scripts/certify_bb_fold_clifford_exact.c)
     and Engine 2 (pinned unmodified third-party exactB.c).
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import tempfile
from pathlib import Path
from typing import Any

EXACTB_EXPECTED_SHA256 = "e793e5b34eb60098f9ff72d02f6608e4a7f5975fc8e4f02ada8b5213ad0ae1a1"
EXACTB_REPO = "https://github.com/TimoKellerMath/quantum-error-correction"
EXACTB_COMMIT = "2a15e549f6f49b58a0dbcfe34f32d3c05534be18"
EXACTB_FILE = "two-block-and-amplified-codes/src/exactB.c"
EXACTB_LICENSE = "MIT"

_EXACTB_RESULT_RE = re.compile(
    r"^RESULT side=([ZX]) W=(\d+) searched=(\d+) found=(none|yes) "
    r"nodes=(\d+) generated=(\d+) leaves=(\d+) threads=(\d+)\Z"
)
_EXACTB_WORD_RE = re.compile(
    r"^WORD weight=(\d+) syndrome=zero rowsp-test=nontrivial : ([0-9]+(?: [0-9]+)*)\Z"
)


def count_automorphism_orbits(n: int, gens: list[list[int]]) -> int:
    """Compute exact orbit count of 0..n-1 under permutation generators (matches Engine 1)."""
    if not is_strict_int(n) or n < 1:
        raise ValueError(f"invalid n: {n!r}")
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for g in gens:
        for q, img in enumerate(g):
            ra, rb = find(q), find(img)
            if ra != rb:
                parent[rb] = ra
    return len({find(q) for q in range(n)})


def parse_exactb_word_line(line: str, expected_w: int, label: str) -> list[int]:
    """Parse exactB WORD line strictly into sorted integer qubit indices."""
    m = _EXACTB_WORD_RE.match(line)
    if m is None:
        raise ValueError(f"{label}: exactB WORD line malformed: {line!r}")
    wt = int(m.group(1))
    coords = [int(tok) for tok in m.group(2).split(" ")]
    if wt != expected_w or len(coords) != expected_w:
        raise ValueError(f"{label}: exactB WORD weight mismatch ({wt}, len={len(coords)}, expected={expected_w})")
    return sorted(coords)


def is_strict_int(v: object) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def strict_json_equal(a: object, b: object) -> bool:
    """Type-strict recursive equality rejecting bool-vs-int coercion."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        if not isinstance(b, dict) or a.keys() != b.keys():
            return False
        return all(strict_json_equal(a[k], b[k]) for k in a)
    if isinstance(a, list):
        if not isinstance(b, list) or len(a) != len(b):
            return False
        return all(strict_json_equal(x, y) for x, y in zip(a, b))
    return a == b


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _strict_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite(tok: str) -> Any:
    raise ValueError(f"non-finite JSON constant forbidden: {tok!r}")


def _reject_float(tok: str) -> Any:
    raise ValueError(f"floating-point JSON token forbidden: {tok!r}")


def reject_symlink_path(path: Path) -> None:
    parts = path.parts
    if not parts:
        raise ValueError("empty path")
    cur = Path(parts[0])
    if cur.is_symlink():
        raise ValueError(f"refusing symlink path component: {cur}")
    for part in parts[1:]:
        cur = cur / part
        if cur.is_symlink():
            raise ValueError(f"refusing symlink path component: {cur}")


def loads_strict_json(text: str) -> Any:
    if "\r" in text or "\x00" in text:
        raise ValueError("CR or NUL byte forbidden in JSON")
    return json.loads(
        text,
        parse_constant=_reject_nonfinite,
        parse_float=_reject_float,
        object_pairs_hook=_strict_pairs,
    )


def load_strict_json(path: Path) -> Any:
    reject_symlink_path(path)
    raw = path.read_bytes()
    if b"\r" in raw or b"\x00" in raw:
        raise ValueError(f"CR or NUL byte forbidden in {path}")
    return loads_strict_json(raw.decode("utf-8"))


def write_strict_json_atomic(path: Path, obj: Any) -> None:
    reject_symlink_path(path)
    text = json.dumps(obj, indent=2, sort_keys=False) + "\n"
    loads_strict_json(text)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=".bbfc_tmp_", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp_name, path)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise


def write_text_atomic(path: Path, text: str) -> None:
    reject_symlink_path(path)
    if "\r" in text or "\x00" in text:
        raise ValueError("CR or NUL byte forbidden in output text")
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=".bbfc_tmp_", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp_name, path)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise


def fmt_fraction_dec(num: int, den: int, places: int = 3) -> str:
    """Exact decimal rounding (round-half-up) of num/den to `places` digits (zero floats)."""
    if not is_strict_int(num) or not is_strict_int(den) or den <= 0:
        raise ValueError("num and positive den must be strict ints")
    if not is_strict_int(places) or places < 0:
        raise ValueError("places must be a non-negative strict int")
    neg = num < 0
    a = -num if neg else num
    scale = 10**places
    scaled = (2 * a * scale + den) // (2 * den)
    if places == 0:
        return ("-" if neg and scaled > 0 else "") + str(scaled)
    ip, fp = divmod(scaled, scale)
    sign = "-" if neg and scaled > 0 else ""
    return f"{sign}{ip}.{fp:0{places}d}"


def format_poly_str(terms: list[list[int]] | list[tuple[int, int]]) -> str:
    """Format bivariate polynomial support as human-readable monomial sum over F_2[x,y]."""
    parts: list[str] = []
    for a, b in terms:
        if a == 0 and b == 0:
            parts.append("1")
        else:
            s = ""
            if a == 1:
                s += "x"
            elif a > 1:
                s += f"x^{a}"
            if b == 1:
                s += "y"
            elif b > 1:
                s += f"y^{b}"
            parts.append(s)
    return " + ".join(parts) if parts else "0"


# ==================== Exact GF(2) Linear Algebra ====================


def gf2_rref_pivots(rows: list[int]) -> dict[int, int]:
    """Return fully reduced echelon pivot map {pivot_bit: row_mask} over GF(2)."""
    pivots: dict[int, int] = {}
    for row in rows:
        x = row
        while x:
            p = x.bit_length() - 1
            if p in pivots:
                x ^= pivots[p]
            else:
                pivots[p] = x
                break
    for p in sorted(pivots.keys()):
        for q in sorted(pivots.keys()):
            if q > p and ((pivots[q] >> p) & 1):
                pivots[q] ^= pivots[p]
    return pivots


def gf2_rank(rows: list[int]) -> int:
    return len(gf2_rref_pivots(rows))


def gf2_in_rowspace(pivots: dict[int, int], vec: int) -> bool:
    x = vec
    while x:
        p = x.bit_length() - 1
        if p in pivots:
            x ^= pivots[p]
        else:
            return False
    return True


def gf2_rowspace_equal(piv_a: dict[int, int], piv_b: dict[int, int]) -> bool:
    return piv_a == piv_b


def all_ones_in_rowspace(rows: list[int], n: int) -> bool:
    pivots = gf2_rref_pivots(rows)
    return gf2_in_rowspace(pivots, (1 << n) - 1)


def gf2_nullspace(rows: list[int], n: int) -> list[int]:
    pivots = gf2_rref_pivots(rows)
    piv_set = set(pivots.keys())
    basis: list[int] = []
    for col in range(n):
        if col not in piv_set:
            vec = 1 << col
            for p, prow in pivots.items():
                if (prow >> col) & 1:
                    vec |= 1 << p
            basis.append(vec)
    return basis


def gf2_solve(rows: list[int], rhs: list[int], n: int) -> int | None:
    """Solve H u = rhs over GF(2) where rows is list of m bitmasks of width n."""
    m = len(rows)
    if len(rhs) != m:
        raise ValueError("rhs length mismatch")
    aug = [(rows[i] << 1) | (rhs[i] & 1) for i in range(m)]
    piv_cols: list[tuple[int, int]] = []
    r = 0
    for col in range(n - 1, -1, -1):
        bit = 1 << (col + 1)
        piv = -1
        for i in range(r, m):
            if aug[i] & bit:
                piv = i
                break
        if piv < 0:
            continue
        aug[r], aug[piv] = aug[piv], aug[r]
        for i in range(m):
            if i != r and (aug[i] & bit):
                aug[i] ^= aug[r]
        piv_cols.append((r, col))
        r += 1
    for i in range(r, m):
        if aug[i] & 1:
            return None
    u = 0
    for row_idx, col in piv_cols:
        if aug[row_idx] & 1:
            u |= 1 << col
    for i in range(m):
        if ((rows[i] & u).bit_count() & 1) != (rhs[i] & 1):
            raise RuntimeError("GF(2) linear solve verification failed")
    return u


def transpose_bitmasks(rows: list[int], n_cols: int) -> list[int]:
    out = [0] * n_cols
    for r, mask in enumerate(rows):
        x = mask
        while x:
            lsb = x & -x
            c = lsb.bit_length() - 1
            out[c] |= 1 << r
            x ^= lsb
    return out


def mask_to_indices(mask: int) -> list[int]:
    out: list[int] = []
    x = mask
    while x:
        lsb = x & -x
        out.append(lsb.bit_length() - 1)
        x ^= lsb
    return out


def indices_to_mask(indices: list[int]) -> int:
    mask = 0
    for q in indices:
        mask ^= 1 << q
    return mask


def permute_mask(mask: int, perm: list[int]) -> int:
    out = 0
    x = mask
    while x:
        lsb = x & -x
        q = lsb.bit_length() - 1
        out |= 1 << perm[q]
        x ^= lsb
    return out


def is_valid_permutation(perm: list[int], n: int) -> bool:
    if len(perm) != n:
        return False
    seen = [False] * n
    for x in perm:
        if not is_strict_int(x) or x < 0 or x >= n or seen[x]:
            return False
        seen[x] = True
    return True


def compose_perms(p1: list[int], p2: list[int]) -> list[int]:
    """Return composition q -> p1[p2[q]]."""
    return [p1[p2[q]] for q in range(len(p2))]


def invert_perm(perm: list[int]) -> list[int]:
    inv = [0] * len(perm)
    for i, j in enumerate(perm):
        inv[j] = i
    return inv


# ==================== Canonical BB / 2BGA CSS Code Builder ====================


def _poly_circulant_masks(ell: int, m: int, terms: list[tuple[int, int]]) -> list[int]:
    n_half = ell * m
    rows = [0] * n_half
    for i in range(ell):
        for j in range(m):
            r = i * m + j
            mask = 0
            for a, b in terms:
                c = ((i + a) % ell) * m + ((j + b) % m)
                mask ^= 1 << c
            rows[r] = mask
    return rows


def build_canonical_symplectic_basis(
    n: int, hx_masks: list[int], hz_masks: list[int]
) -> tuple[list[int], list[int]]:
    """Construct canonical logical (L_X, L_Z) satisfying L_X H_Z^T=0, L_Z H_X^T=0, L_X L_Z^T=I_k."""
    hx_piv = gf2_rref_pivots(hx_masks)
    hz_piv = gf2_rref_pivots(hz_masks)
    ker_hz = gf2_nullspace(hz_masks, n)
    ker_hx = gf2_nullspace(hx_masks, n)

    def quotient_basis(ker: list[int], stab_piv: dict[int, int]) -> list[int]:
        pivs = dict(stab_piv)
        out: list[int] = []
        for v in ker:
            x = v
            while x:
                p = x.bit_length() - 1
                if p in pivs:
                    x ^= pivs[p]
                else:
                    pivs[p] = x
                    out.append(v)
                    break
        return out

    lx = quotient_basis(ker_hz, hx_piv)
    lz = quotient_basis(ker_hx, hz_piv)
    k = len(lx)
    if len(lz) != k:
        raise ValueError(f"logical basis dimension mismatch: {k} != {len(lz)}")

    for i in range(k):
        piv = -1
        for j in range(i, k):
            if (lx[i] & lz[j]).bit_count() & 1:
                piv = j
                break
        if piv < 0:
            raise ValueError("symplectic Gram-Schmidt failed: degenerate pairing")
        lz[i], lz[piv] = lz[piv], lz[i]
        for j in range(k):
            if j != i and ((lx[i] & lz[j]).bit_count() & 1):
                lz[j] ^= lz[i]
        for j in range(i + 1, k):
            if (lx[j] & lz[i]).bit_count() & 1:
                lx[j] ^= lx[i]

    # Direct from-scratch verification
    for vx in lx:
        for rz in hz_masks:
            if (vx & rz).bit_count() & 1:
                raise ValueError("L_X fails commutation with H_Z")
    for vz in lz:
        for rx in hx_masks:
            if (vz & rx).bit_count() & 1:
                raise ValueError("L_Z fails commutation with H_X")
    for i in range(k):
        for j in range(k):
            exp = 1 if i == j else 0
            if ((lx[i] & lz[j]).bit_count() & 1) != exp:
                raise ValueError(f"symplectic pairing L_X L_Z^T != I_k at ({i}, {j})")
    return lx, lz


def _tanner_is_connected(n: int, hx_rows: list[list[int]], hz_rows: list[list[int]]) -> bool:
    if n == 0:
        return True
    q_to_checks: list[list[int]] = [[] for _ in range(n)]
    all_checks = hx_rows + hz_rows
    for ci, row in enumerate(all_checks):
        for q in row:
            q_to_checks[q].append(ci)
    seen_q = [False] * n
    seen_c = [False] * len(all_checks)
    queue_q = [0]
    seen_q[0] = True
    idx = 0
    while idx < len(queue_q):
        q = queue_q[idx]
        idx += 1
        for ci in q_to_checks[q]:
            if not seen_c[ci]:
                seen_c[ci] = True
                for q2 in all_checks[ci]:
                    if not seen_q[q2]:
                        seen_q[q2] = True
                        queue_q.append(q2)
    return len(queue_q) == n


def build_bb_code(
    ell: int, m: int, a_terms: list[list[int]] | list[tuple[int, int]], b_terms: list[list[int]] | list[tuple[int, int]]
) -> dict[str, Any]:
    """Construct and verify BB CSS code H_X = [A | B], H_Z = [B^T | A^T] over Z_ell x Z_m."""
    if not is_strict_int(ell) or not is_strict_int(m) or ell < 1 or m < 1:
        raise ValueError("ell and m must be positive strict ints")
    a_norm = [(int(a) % ell, int(b) % m) for a, b in a_terms]
    b_norm = [(int(a) % ell, int(b) % m) for a, b in b_terms]
    if len(set(a_norm)) != len(a_norm) or len(set(b_norm)) != len(b_norm):
        raise ValueError("duplicate monomials in A or B")

    n_half = ell * m
    n = 2 * n_half
    a_mat = _poly_circulant_masks(ell, m, a_norm)
    b_mat = _poly_circulant_masks(ell, m, b_norm)
    at_mat = transpose_bitmasks(a_mat, n_half)
    bt_mat = transpose_bitmasks(b_mat, n_half)

    hx_masks = [a_mat[r] | (b_mat[r] << n_half) for r in range(n_half)]
    hz_masks = [bt_mat[r] | (at_mat[r] << n_half) for r in range(n_half)]

    for rx in hx_masks:
        for rz in hz_masks:
            if (rx & rz).bit_count() & 1:
                raise ValueError("CSS orthogonality H_X H_Z^T = 0 mod 2 failed")

    hx_piv = gf2_rref_pivots(hx_masks)
    hz_piv = gf2_rref_pivots(hz_masks)
    rank_x = len(hx_piv)
    rank_z = len(hz_piv)
    k = n - rank_x - rank_z
    if k <= 0:
        raise ValueError(f"degenerate BB code with k={k}")

    hx_rows = [mask_to_indices(r) for r in hx_masks]
    hz_rows = [mask_to_indices(r) for r in hz_masks]
    w_x = max(len(r) for r in hx_rows)
    w_z = max(len(r) for r in hz_rows)
    deg = [0] * n
    for r in hx_rows:
        for q in r:
            deg[q] += 1
    for r in hz_rows:
        for q in r:
            deg[q] += 1
    deg_max = max(deg)
    connected = _tanner_is_connected(n, hx_rows, hz_rows)

    lx_masks, lz_masks = build_canonical_symplectic_basis(n, hx_masks, hz_masks)

    tx = [(((i + 1) % ell) * m + j) for i in range(ell) for j in range(m)]
    tx = tx + [n_half + q for q in tx]
    ty = [(i * m + ((j + 1) % m)) for i in range(ell) for j in range(m)]
    ty = ty + [n_half + q for q in ty]

    return {
        "ell": ell,
        "m": m,
        "n_half": n_half,
        "n": n,
        "A": [list(t) for t in a_norm],
        "B": [list(t) for t in b_norm],
        "A_str": format_poly_str(a_norm),
        "B_str": format_poly_str(b_norm),
        "hx_masks": hx_masks,
        "hz_masks": hz_masks,
        "hx_piv": hx_piv,
        "hz_piv": hz_piv,
        "hx": hx_rows,
        "hz": hz_rows,
        "rank_x": rank_x,
        "rank_z": rank_z,
        "k": k,
        "w_x": w_x,
        "w_z": w_z,
        "deg_max": deg_max,
        "connected": connected,
        "lx_masks": lx_masks,
        "lz_masks": lz_masks,
        "gens": [tx, ty],
    }


def format_engine1_input(code: dict[str, Any]) -> str:
    """Canonical ASCII input format for scripts/certify_bb_fold_clifford_exact.c."""
    lines = [
        f"{code['n']} {len(code['hx'])} {len(code['hz'])} {len(code['gens'])}",
    ]
    for row in code["hx"]:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for row in code["hz"]:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for g in code["gens"]:
        lines.append(" ".join(str(q) for q in g))
    return "\n".join(lines) + "\n"


# ==================== Exact Sp(2k, 2) Matrix Arithmetic ====================


def symp_coords(vx: int, vz: int, lx: list[int], lz: list[int]) -> int:
    """Coordinates of Pauli X(vx)Z(vz) in basis (X_0..X_{k-1}, Z_0..Z_{k-1})."""
    k = len(lx)
    row = 0
    for j in range(k):
        if (vx & lz[j]).bit_count() & 1:
            row |= 1 << j
        if (vz & lx[j]).bit_count() & 1:
            row |= 1 << (k + j)
    return row


def is_symplectic_matrix(mat: tuple[int, ...], k: int) -> bool:
    """Verify M Omega M^T = Omega mod 2 for 2k x 2k bitmask rows M."""
    m = 2 * k
    if len(mat) != m:
        return False
    low_mask = (1 << k) - 1
    for i in range(m):
        xi = mat[i] & low_mask
        zi = mat[i] >> k
        for j in range(m):
            xj = mat[j] & low_mask
            zj = mat[j] >> k
            val = ((xi & zj).bit_count() ^ (zi & xj).bit_count()) & 1
            exp = 1 if (i - j == k or j - i == k) else 0
            if val != exp:
                return False
    return True


def symp_mat_id(m: int) -> tuple[int, ...]:
    return tuple(1 << i for i in range(m))


def symp_mat_mul(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    out: list[int] = []
    for row in a:
        acc = 0
        x = row
        while x:
            lsb = x & -x
            acc ^= b[lsb.bit_length() - 1]
            x ^= lsb
        out.append(acc)
    return tuple(out)


def symp_mat_inv(a: tuple[int, ...], m: int) -> tuple[int, ...]:
    aug = [a[i] | ((1 << i) << m) for i in range(m)]
    for col in range(m):
        bit = 1 << col
        piv = -1
        for r in range(col, m):
            if aug[r] & bit:
                piv = r
                break
        if piv < 0:
            raise ValueError("singular GF(2) matrix in symp_mat_inv")
        aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(m):
            if r != col and (aug[r] & bit):
                aug[r] ^= aug[col]
    return tuple(aug[i] >> m for i in range(m))


def apply_vec_right(v: int, mat: tuple[int, ...]) -> int:
    acc = 0
    x = v
    while x:
        lsb = x & -x
        acc ^= mat[lsb.bit_length() - 1]
        x ^= lsb
    return acc


def symp_mat_order(mat: tuple[int, ...], m: int, max_order: int = 100000) -> int:
    ident = symp_mat_id(m)
    cur = mat
    order = 1
    while cur != ident:
        cur = symp_mat_mul(cur, mat)
        order += 1
        if order > max_order:
            raise ValueError("matrix order exceeded bound")
    return order


def matrix_from_css_perm(perm: list[int], lx: list[int], lz: list[int]) -> tuple[int, ...]:
    k = len(lx)
    rows = tuple(symp_coords(permute_mask(v, perm), 0, lx, lz) for v in lx) + tuple(
        symp_coords(0, permute_mask(v, perm), lx, lz) for v in lz
    )
    if not is_symplectic_matrix(rows, k):
        raise ValueError("CSS permutation produced non-symplectic logical matrix")
    return rows


def matrix_from_zx_hadamard(tau: list[int], lx: list[int], lz: list[int]) -> tuple[int, ...]:
    k = len(lx)
    rows = tuple(symp_coords(0, permute_mask(v, tau), lx, lz) for v in lx) + tuple(
        symp_coords(permute_mask(v, tau), 0, lx, lz) for v in lz
    )
    if not is_symplectic_matrix(rows, k):
        raise ValueError("ZX-duality Hadamard produced non-symplectic logical matrix")
    return rows


def matrix_from_fold_phase(tau: list[int], lx: list[int], lz: list[int]) -> tuple[int, ...]:
    k = len(lx)
    rows = tuple(symp_coords(v, permute_mask(v, tau), lx, lz) for v in lx) + tuple(
        symp_coords(0, v, lx, lz) for v in lz
    )
    if not is_symplectic_matrix(rows, k):
        raise ValueError("fold-transversal phase/CZ gate produced non-symplectic logical matrix")
    return rows


# ==================== Direct CSS / ZX-Duality / Z4-Phase Gate Verifiers ====================


def verify_css_automorphism(code: dict[str, Any], perm: list[int]) -> tuple[int, ...]:
    """Verify perm(row(H_X)) == row(H_X) and perm(row(H_Z)) == row(H_Z) directly on raw (H_X, H_Z)."""
    n = code["n"]
    if not is_valid_permutation(perm, n):
        raise ValueError("invalid permutation")
    hx_perm_piv = gf2_rref_pivots([permute_mask(r, perm) for r in code["hx_masks"]])
    hz_perm_piv = gf2_rref_pivots([permute_mask(r, perm) for r in code["hz_masks"]])
    if not gf2_rowspace_equal(hx_perm_piv, code["hx_piv"]):
        raise ValueError("permutation does not preserve row(H_X)")
    if not gf2_rowspace_equal(hz_perm_piv, code["hz_piv"]):
        raise ValueError("permutation does not preserve row(H_Z)")
    return matrix_from_css_perm(perm, code["lx_masks"], code["lz_masks"])


def verify_zx_duality_hadamard(code: dict[str, Any], tau: list[int]) -> tuple[int, ...]:
    """Verify tau(row(H_X)) == row(H_Z) and tau(row(H_Z)) == row(H_X) and return M(H_tau)."""
    n = code["n"]
    if not is_valid_permutation(tau, n):
        raise ValueError("invalid ZX-duality permutation")
    hx_tau_piv = gf2_rref_pivots([permute_mask(r, tau) for r in code["hx_masks"]])
    hz_tau_piv = gf2_rref_pivots([permute_mask(r, tau) for r in code["hz_masks"]])
    if not gf2_rowspace_equal(hx_tau_piv, code["hz_piv"]):
        raise ValueError("ZX-duality tau does not map row(H_X) to row(H_Z)")
    if not gf2_rowspace_equal(hz_tau_piv, code["hx_piv"]):
        raise ValueError("ZX-duality tau does not map row(H_Z) to row(H_X)")
    return matrix_from_zx_hadamard(tau, code["lx_masks"], code["lz_masks"])


def default_fixed_point_signs(tau: list[int], n_half: int) -> dict[int, int]:
    """Default S (+1) on L-block fixed points and S^dagger (-1) on R-block fixed points."""
    signs: dict[int, int] = {}
    for q, tq in enumerate(tau):
        if tq == q:
            signs[q] = 1 if q < n_half else -1
    return signs


def verify_fold_phase_gate(
    code: dict[str, Any],
    tau: list[int],
    s_signs: dict[int, int] | None = None,
) -> dict[str, Any]:
    """Verify exact Z4-phase Pauli-frame-corrected depth-1 fold-transversal S/CZ gate Z(u) U_S(tau).

    Checks from scratch:
      1. tau is a valid involution (tau^2 = id) mapping row(H_X) <-> row(H_Z).
      2. Physical depth-1 disjointness: every qubit appears in at most one S/S^dagger or CZ gate.
      3. Direct Z4-phase Pauli conjugation on every X-check and Z-check:
           U_S X(x) U_S^dagger = i^{p(x)} X(x) Z(tau(x))
         requires p(x) == 0 mod 2 (real +/-1 eigenvalue, never +/-i).
      4. Explicit Pauli Z(u) frame solve H_X u^T = sign_vec mod 2, followed by independent
         from-scratch re-verification that (Z(u) U_S) X(x) (Z(u) U_S)^dagger = +X(x) Z(tau(x))
         with exact phase 0 mod 4 and Z(tau(x)) in row(H_Z) for every x in H_X, and exact +1
         preservation of every z in H_Z.
      5. Dual S_X-type conjugation H^(x n) (Z(u) U_S) H^(x n) verified on H_X and H_Z
         (maps Z(z) -> +Z(z) X(tau(z)) with X(tau(z)) in row(H_X) and fixes X(x) -> +X(x)
         via exact dual Pauli frame X(u_dual)).
      6. Exact symplectic matrix M(U_S) = [[I_k, B], [0, I_k]], verifying M^T Omega M = Omega,
         B = B^T mod 2, rank(B), and basis-invariant diag_weight(B) (> 0 iff genuine S).
    """
    n = code["n"]
    k = code["k"]
    if not is_valid_permutation(tau, n):
        raise ValueError("invalid involution permutation")
    for q in range(n):
        if tau[tau[q]] != q:
            raise ValueError(f"tau is not an involution at qubit {q}")

    # Verify ZX-duality directly on raw rowspaces
    verify_zx_duality_hadamard(code, tau)

    # Extract disjoint fixed points and 2-cycles (certifies depth-1 physical circuit)
    fixed_points: list[int] = []
    cz_pairs: list[tuple[int, int]] = []
    used = [False] * n
    for q in range(n):
        tq = tau[q]
        if tq == q:
            if used[q]:
                raise ValueError("qubit reuse detected in fixed points")
            used[q] = True
            fixed_points.append(q)
        elif q < tq:
            if used[q] or used[tq]:
                raise ValueError("qubit reuse detected in CZ pairs")
            used[q] = True
            used[tq] = True
            cz_pairs.append((q, tq))
    if not all(used):
        raise ValueError("involution partition failed to cover all qubits")

    if s_signs is None:
        s_signs = default_fixed_point_signs(tau, code["n_half"])
    if set(s_signs.keys()) != set(fixed_points):
        raise ValueError("s_signs keys must match fixed points of tau exactly")
    for q, sgn in s_signs.items():
        if sgn not in (1, -1):
            raise ValueError(f"invalid S-gate sign at qubit {q}: {sgn!r}")

    # Exact Z4-phase conjugation on EVERY X-check rx in H_X:
    # For each fixed point q in rx: S X_q S^dagger = i X_q Z_q (+1 mod 4), S^dagger -> -i (+3 mod 4).
    # For each 2-cycle (a, b) with a < b:
    #   CZ(a, b) (X_a I_b) CZ = X_a Z_b (+0 mod 4)
    #   CZ(a, b) (I_a X_b) CZ = Z_a X_b (+0 mod 4)
    #   CZ(a, b) (X_a X_b) CZ = (X_a Z_b)(Z_a X_b) = - (X_a X_b)(Z_a Z_b) (+2 mod 4)
    sign_vec: list[int] = []
    for rx in code["hx_masks"]:
        p = 0
        x = rx
        while x:
            lsb = x & -x
            q = lsb.bit_length() - 1
            tq = tau[q]
            if tq == q:
                p = (p + (1 if s_signs[q] == 1 else 3)) & 3
            elif q < tq and ((rx >> tq) & 1):
                p = (p + 2) & 3
            x ^= lsb
        if (p & 1) != 0:
            raise ValueError(f"fold phase gate produces forbidden imaginary phase i^{p} on X-check")
        sign_vec.append(1 if p == 2 else 0)

    u_mask = gf2_solve(code["hx_masks"], sign_vec, n)
    if u_mask is None:
        raise ValueError("no Pauli Z(u) frame correction exists to restore +1 X-stabilizer phases")

    # Independent from-scratch re-verification of Z(u) U_S(tau) on EVERY generator of H_X and H_Z
    for rx in code["hx_masks"]:
        # Phase from U_S
        phase_mod4 = 0
        z_img = 0
        for q in fixed_points:
            if (rx >> q) & 1:
                z_img |= 1 << q
                phase_mod4 = (phase_mod4 + (1 if s_signs[q] == 1 else 3)) & 3
        for a, b in cz_pairs:
            in_a = (rx >> a) & 1
            in_b = (rx >> b) & 1
            if in_a:
                z_img |= 1 << b
            if in_b:
                z_img |= 1 << a
            if in_a and in_b:
                phase_mod4 = (phase_mod4 + 2) & 3
        # Phase from Z(u) conjugation: Z(u) X(rx) Z(u) = (-1)^{|u cap rx|} X(rx)
        if (u_mask & rx).bit_count() & 1:
            phase_mod4 = (phase_mod4 + 2) & 3
        if phase_mod4 != 0:
            raise ValueError(f"corrected Z(u) U_S(tau) failed +1 phase check: phase_mod4={phase_mod4}")
        if z_img != permute_mask(rx, tau):
            raise ValueError("conjugated Z-support does not equal tau(rx)")
        if not gf2_in_rowspace(code["hz_piv"], z_img):
            raise ValueError("conjugated Z-support tau(rx) not in row(H_Z)")

    # Dual S_X-type gate check: U_SX = H^{\otimes n} U_S(tau) H^{\otimes n} maps Z(rz) -> i^{p_z} Z(rz) X(tau(rz))
    dual_sign_vec: list[int] = []
    for rz in code["hz_masks"]:
        p = 0
        for q in fixed_points:
            if (rz >> q) & 1:
                # H (S X S^dagger) H = H (i X Z) H = +i Z X (+1 mod 4) if S, -i Z X (+3 mod 4) if S^dagger
                p = (p + (1 if s_signs[q] == 1 else 3)) & 3
        for a, b in cz_pairs:
            if ((rz >> a) & 1) and ((rz >> b) & 1):
                p = (p + 2) & 3
        if (p & 1) != 0:
            raise ValueError(f"dual S_X gate produces forbidden imaginary phase i^{p} on Z-check")
        dual_sign_vec.append(1 if p == 2 else 0)
    u_dual_mask = gf2_solve(code["hz_masks"], dual_sign_vec, n)
    if u_dual_mask is None:
        raise ValueError("no dual Pauli X(u_dual) frame correction exists for S_X-type gate")

    # Compute exact logical symplectic matrix M(U_S) = [[I_k, B], [0, I_k]]
    mat = matrix_from_fold_phase(tau, code["lx_masks"], code["lz_masks"])
    low_mask = (1 << k) - 1
    b_rows: list[int] = []
    for i in range(k):
        if (mat[i] & low_mask) != (1 << i):
            raise ValueError("upper-left block of M(U_S) is not I_k")
        b_rows.append(mat[i] >> k)
    for i in range(k):
        if mat[k + i] != (1 << (k + i)):
            raise ValueError("lower block of M(U_S) is not [0 | I_k]")
    for i in range(k):
        for j in range(k):
            if ((b_rows[i] >> j) & 1) != ((b_rows[j] >> i) & 1):
                raise ValueError("logical phase/CZ matrix B is not symmetric mod 2")

    b_rank = gf2_rank(b_rows)
    diag_bits = [(b_rows[i] >> i) & 1 for i in range(k)]
    diag_weight = sum(diag_bits)

    return {
        "matrix": mat,
        "b_rows": b_rows,
        "b_rank": b_rank,
        "diag_weight": diag_weight,
        "is_genuine_s": diag_weight > 0,
        "fixed_point_count": len(fixed_points),
        "cz_pair_count": len(cz_pairs),
        "raw_sign_flips": sum(sign_vec),
        "pauli_correction_weight": u_mask.bit_count(),
        "pauli_correction_qubits": mask_to_indices(u_mask),
        "dual_sx_pauli_weight": u_dual_mask.bit_count(),
    }


# ==================== Exact Affine CSS Automorphism Discovery ====================


def _shift_normalize(pts: list[tuple[int, int]], ell: int, m: int) -> tuple[tuple[int, int], ...]:
    return min(
        tuple(sorted((((x - ox) % ell), ((y - oy) % m)) for x, y in pts))
        for ox, oy in pts
    )


def _find_shift(src: list[tuple[int, int]], dst: list[tuple[int, int]], ell: int, m: int) -> tuple[int, int] | None:
    dst_set = set(dst)
    s0x, s0y = src[0]
    for dx, dy in dst:
        shx = (dx - s0x) % ell
        shy = (dy - s0y) % m
        if {((x + shx) % ell, (y + shy) % m) for x, y in src} == dst_set:
            return (shx, shy)
    return None


def _enum_group_automorphisms(ell: int, m: int) -> list[tuple[int, int, int, int]]:
    """Enumerate all invertible linear group automorphisms of Z_ell x Z_m."""
    g = math.gcd(ell, m)
    step_b = ell // g
    step_c = m // g
    n_half = ell * m
    auts: list[tuple[int, int, int, int]] = []
    # Quick exact check: phi(i, j) = (a*i + b*j mod ell, c*i + d*j mod m) is an automorphism
    # iff det = a*d - b*c is a unit? For Z_ell x Z_m with ell != m, verify bijection directly
    # after cheap gcd filter!
    b_vals = list(range(0, ell, step_b))
    c_vals = list(range(0, m, step_c))
    for a in range(ell):
        for b in b_vals:
            if math.gcd(math.gcd(a, b), ell) != 1:
                continue
            for c in c_vals:
                for d in range(m):
                    if math.gcd(math.gcd(c, d), m) != 1:
                        continue
                    if ell == m and math.gcd(a * d - b * c, ell) != 1:
                        continue
                    # Exact bijection check on Z_ell x Z_m
                    seen = [False] * n_half
                    ok = True
                    for i in range(ell):
                        ai = (a * i) % ell
                        ci = (c * i) % m
                        for j in range(m):
                            idx = ((ai + b * j) % ell) * m + ((ci + d * j) % m)
                            if seen[idx]:
                                ok = False
                                break
                            seen[idx] = True
                        if not ok:
                            break
                    if ok:
                        auts.append((a, b, c, d))
    return auts


def discover_affine_css_automorphisms(code: dict[str, Any]) -> dict[str, Any]:
    """Discover all affine CSS automorphisms (block-preserving and block-swapping) and verify each on raw (H_X, H_Z)."""
    ell = code["ell"]
    m = code["m"]
    n_half = code["n_half"]
    n = code["n"]
    a_pts = [tuple(t) for t in code["A"]]
    b_pts = [tuple(t) for t in code["B"]]

    a_norm = _shift_normalize(a_pts, ell, m)
    b_norm = _shift_normalize(b_pts, ell, m)

    preserving: list[dict[str, Any]] = []
    swapping: list[dict[str, Any]] = []

    for a, b, c, d in _enum_group_automorphisms(ell, m):
        ma = [((a * x + b * y) % ell, (c * x + d * y) % m) for x, y in a_pts]
        mb = [((a * x + b * y) % ell, (c * x + d * y) % m) for x, y in b_pts]
        ma_norm = _shift_normalize(ma, ell, m)
        mb_norm = _shift_normalize(mb, ell, m)

        # Block-preserving: L(g) -> L(Mg + sL), R(g) -> R(Mg + sR)
        # X-check h -> (Mh + sL + MA, Mh + sR + MB) == X-check Mh iff MA + sL = A and MB + sR = B
        if ma_norm == a_norm and mb_norm == b_norm:
            sh_l = _find_shift(ma, a_pts, ell, m)
            sh_r = _find_shift(mb, b_pts, ell, m)
            if sh_l is not None and sh_r is not None:
                perm = [0] * n
                for i in range(ell):
                    for j in range(m):
                        g = i * m + j
                        li = (a * i + b * j + sh_l[0]) % ell
                        lj = (c * i + d * j + sh_l[1]) % m
                        ri = (a * i + b * j + sh_r[0]) % ell
                        rj = (c * i + d * j + sh_r[1]) % m
                        perm[g] = li * m + lj
                        perm[n_half + g] = n_half + ri * m + rj
                mat = verify_css_automorphism(code, perm)
                preserving.append(
                    {
                        "M": [a, b, c, d],
                        "shift_L": [sh_l[0], sh_l[1]],
                        "shift_R": [sh_r[0], sh_r[1]],
                        "perm": perm,
                        "matrix": mat,
                    }
                )

        # Block-swapping: L(g) -> R(Mg + sL), R(g) -> L(Mg + sR)
        # X-check h -> L: Mh + sR + MB, R: Mh + sL + MA == X-check Mh iff MB + sR = A and MA + sL = B
        if ma_norm == b_norm and mb_norm == a_norm:
            sh_l = _find_shift(ma, b_pts, ell, m)
            sh_r = _find_shift(mb, a_pts, ell, m)
            if sh_l is not None and sh_r is not None:
                perm = [0] * n
                for i in range(ell):
                    for j in range(m):
                        g = i * m + j
                        li = (a * i + b * j + sh_l[0]) % ell
                        lj = (c * i + d * j + sh_l[1]) % m
                        ri = (a * i + b * j + sh_r[0]) % ell
                        rj = (c * i + d * j + sh_r[1]) % m
                        perm[g] = n_half + li * m + lj
                        perm[n_half + g] = ri * m + rj
                mat = verify_css_automorphism(code, perm)
                swapping.append(
                    {
                        "M": [a, b, c, d],
                        "shift_L": [sh_l[0], sh_l[1]],
                        "shift_R": [sh_r[0], sh_r[1]],
                        "perm": perm,
                        "matrix": mat,
                    }
                )

    return {"preserving": preserving, "swapping": swapping}


# ==================== Deterministic Exact Schreier-Sims over GF(2)^{2k} ====================


def _choose_smart_base(gens: list[tuple[int, ...]], m: int) -> list[int]:
    """Deterministic invariant-subspace base selection prioritizing smallest orbits."""
    cands: set[int] = {1 << i for i in range(m)}
    mats = list(gens[:8])
    for g in gens[:6]:
        g2 = symp_mat_mul(g, g)
        mats.append(g2)
    for mat in mats:
        diff = [mat[i] ^ (1 << i) for i in range(m)]
        diff_t = transpose_bitmasks(diff, m)
        for v in gf2_nullspace(diff_t, m):
            if v:
                cands.add(v)
        for v in diff:
            if v:
                cands.add(v)

    def orbit_cap(v: int, cap: int = 2000) -> int:
        seen = {v}
        q = [v]
        idx = 0
        while idx < len(q):
            cur = q[idx]
            idx += 1
            for g in gens:
                nxt = apply_vec_right(cur, g)
                if nxt not in seen:
                    seen.add(nxt)
                    q.append(nxt)
                    if len(seen) > cap:
                        return cap + 1
        return len(seen)

    scored = sorted((orbit_cap(v), v) for v in sorted(cands))
    basis: list[int] = []
    pivs: dict[int, int] = {}
    for _, v in scored:
        x = v
        while x:
            p = x.bit_length() - 1
            if p in pivs:
                x ^= pivs[p]
            else:
                pivs[p] = x
                basis.append(v)
                break
        if len(basis) == m:
            break
    if len(basis) != m:
        raise RuntimeError("failed to construct full basis of GF(2)^m")
    return basis


def schreier_sims_exact_order(
    gens: list[tuple[int, ...]], k: int, max_orbit: int = 50000
) -> tuple[int, list[int]]:
    """Compute exact integer subgroup order |<gens>| inside Sp(2k, 2) via deterministic Schreier-Sims."""
    m = 2 * k
    ident = symp_mat_id(m)
    # Deterministic sorted deduplication + symplectic verification of EVERY generator
    uniq: list[tuple[int, ...]] = []
    seen_g: set[tuple[int, ...]] = set()
    for g in gens:
        if not is_symplectic_matrix(g, k):
            raise ValueError("non-symplectic generator passed to schreier_sims_exact_order")
        if g != ident and g not in seen_g:
            seen_g.add(g)
            uniq.append(g)
    if not uniq:
        return 1, []

    base = _choose_smart_base(uniq, m)
    levels: list[dict[str, Any]] = [
        {"gens": [], "trans": {base[i]: ident}, "inv_trans": {base[i]: ident}}
        for i in range(m)
    ]

    def expand_level(r: int) -> None:
        lvl = levels[r]
        trans: dict[int, tuple[int, ...]] = lvl["trans"]
        inv_trans: dict[int, tuple[int, ...]] = lvl["inv_trans"]
        queue = list(trans.keys())
        idx = 0
        while idx < len(queue):
            pt = queue[idx]
            idx += 1
            t_pt = trans[pt]
            for h in lvl["gens"]:
                npt = apply_vec_right(pt, h)
                if npt not in trans:
                    nt = symp_mat_mul(t_pt, h)
                    trans[npt] = nt
                    inv_trans[npt] = symp_mat_inv(nt, m)
                    queue.append(npt)
                    if len(trans) > max_orbit:
                        raise RuntimeError(f"Schreier-Sims orbit exceeded cap {max_orbit}")

    def add_strong_gen(level: int, g: tuple[int, ...]) -> None:
        for r in range(level + 1):
            if g not in levels[r]["gens"]:
                levels[r]["gens"].append(g)
                expand_level(r)

    def sift(g: tuple[int, ...]) -> tuple[int, tuple[int, ...]]:
        cur = g
        for i in range(m):
            pt = apply_vec_right(base[i], cur)
            if pt not in levels[i]["trans"]:
                return i, cur
            cur = symp_mat_mul(cur, levels[i]["inv_trans"][pt])
        return m, cur

    for g in uniq:
        add_strong_gen(0, g)
    for g in uniq:
        j, rem = sift(g)
        if j < m:
            add_strong_gen(j, rem)

    tested: list[set[tuple[int, int]]] = [set() for _ in range(m)]
    i = m - 1
    while i >= 0:
        lvl = levels[i]
        restarted = False
        pts = list(lvl["trans"].keys())
        gs = list(lvl["gens"])
        for pt in pts:
            t_pt = lvl["trans"][pt]
            for gi, h in enumerate(gs):
                key = (pt, gi)
                if key in tested[i]:
                    continue
                tested[i].add(key)
                npt = apply_vec_right(pt, h)
                s_gen = symp_mat_mul(symp_mat_mul(t_pt, h), lvl["inv_trans"][npt])
                if s_gen != ident:
                    j, rem = sift(s_gen)
                    if j < m:
                        add_strong_gen(j, rem)
                        i = m - 1
                        restarted = True
                        break
            if restarted:
                break
        if not restarted:
            i -= 1

    order = 1
    orbits: list[int] = []
    for lvl in levels:
        sz = len(lvl["trans"])
        order *= sz
        if sz > 1:
            orbits.append(sz)
    return order, orbits


def bfs_exact_order(gens: list[tuple[int, ...]], k: int, cap: int = 100000) -> int:
    """Direct exact BFS subgroup enumeration for independent cross-check of Schreier-Sims."""
    m = 2 * k
    ident = symp_mat_id(m)
    seen: set[tuple[int, ...]] = {ident}
    q = [ident]
    idx = 0
    while idx < len(q):
        cur = q[idx]
        idx += 1
        for g in gens:
            nxt = symp_mat_mul(cur, g)
            if nxt not in seen:
                seen.add(nxt)
                q.append(nxt)
                if len(seen) > cap:
                    raise RuntimeError(f"BFS order exceeded cap {cap}")
    return len(seen)


# ==================== Complete BB Fold-Transversal Clifford Analyzer ====================


def make_bb_tau0_shift(ell: int, m: int, shift_a: int, shift_b: int) -> list[int]:
    """Canonical translated ZX-duality involution tau_{a,b}: L(i,j) <-> R(-i-a, -j-b)."""
    n_half = ell * m
    n = 2 * n_half
    tau = [0] * n
    for i in range(ell):
        for j in range(m):
            g = i * m + j
            mg = ((-i - shift_a) % ell) * m + ((-j - shift_b) % m)
            tau[g] = n_half + mg
            tau[n_half + g] = mg
    return tau


def make_bb_translation(ell: int, m: int, shift_a: int, shift_b: int) -> list[int]:
    n_half = ell * m
    perm = [(((i + shift_a) % ell) * m + ((j + shift_b) % m)) for i in range(ell) for j in range(m)]
    return perm + [n_half + q for q in perm]


def analyze_bb_fold_clifford(
    code: dict[str, Any],
    symmetry_kind: str = "none",
) -> dict[str, Any]:
    """Run complete exact GF(2) + Z4-phase fold-transversal Clifford classification on a BB code."""
    ell = code["ell"]
    m = code["m"]
    k = code["k"]
    n = code["n"]
    ident = symp_mat_id(2 * k)

    # 1. Translation CSS automorphisms
    tx = code["gens"][0]
    ty = code["gens"][1]
    mat_tx = verify_css_automorphism(code, tx)
    mat_ty = verify_css_automorphism(code, ty)

    # 2. Full affine CSS automorphism discovery
    aff = discover_affine_css_automorphisms(code)
    aut_mats = [mat_tx, mat_ty] + [entry["matrix"] for entry in aff["preserving"]] + [
        entry["matrix"] for entry in aff["swapping"]
    ]
    aut_perm_order, _ = schreier_sims_exact_order(aut_mats, k)

    # 3. Canonical ZX-duality Hadamard H_{tau_0}
    tau0 = make_bb_tau0_shift(ell, m, 0, 0)
    mat_h0 = verify_zx_duality_hadamard(code, tau0)

    # 4. Universal Pauli-frame-corrected depth-1 pure-CZ family across parity cosets G / 2G
    a_cosets = (0, 1) if (ell % 2 == 0) else (0,)
    b_cosets = (0, 1) if (m % 2 == 0) else (0,)
    cz_coset_records: list[dict[str, Any]] = []
    cz_coset_mats: list[tuple[int, ...]] = []
    for sa in a_cosets:
        for sb in b_cosets:
            tau_ab = make_bb_tau0_shift(ell, m, sa, sb)
            cert = verify_fold_phase_gate(code, tau_ab, s_signs={})
            cz_coset_mats.append(cert["matrix"])
            cz_coset_records.append(
                {
                    "shift": [sa, sb],
                    "b_rank": cert["b_rank"],
                    "diag_weight": cert["diag_weight"],
                    "is_genuine_s": cert["is_genuine_s"],
                    "fixed_point_count": cert["fixed_point_count"],
                    "cz_pair_count": cert["cz_pair_count"],
                    "raw_sign_flips": cert["raw_sign_flips"],
                    "pauli_correction_weight": cert["pauli_correction_weight"],
                    "dual_sx_pauli_weight": cert["dual_sx_pauli_weight"],
                }
            )

    # 5. Fixed-point ZX-duality involution S/CZ gates (from block-swapping affine automorphisms)
    # Check both canonical symmetry_kind ("swap" or "refl_x") and any discovered swapping involution!
    es_s_record: dict[str, Any] | None = None
    es_phi_mat: tuple[int, ...] | None = None
    es_s_mat: tuple[int, ...] | None = None
    extra_s_mats: list[tuple[int, ...]] = []
    fixed_point_s_records: list[dict[str, Any]] = []

    def try_fixed_point_tau(label: str, phi_perm: list[int], tau_inv: list[int]) -> dict[str, Any] | None:
        for q in range(n):
            if tau_inv[tau_inv[q]] != q:
                return None
        try:
            cert = verify_fold_phase_gate(code, tau_inv, s_signs=None)
        except ValueError:
            return None
        return {
            "label": label,
            "phi_matrix": verify_css_automorphism(code, phi_perm),
            "cert": cert,
        }

    # Explicit canonical symmetry_kind gate first (for exact Eberhardt-Steffan / refl_x comparison)
    if symmetry_kind == "swap":
        n_half = code["n_half"]
        phi_w = [0] * n
        for i in range(ell):
            for j in range(m):
                g = i * m + j
                wg = j * m + i
                phi_w[g] = n_half + wg
                phi_w[n_half + g] = wg
        tau_w = compose_perms(tau0, phi_w)
        res = try_fixed_point_tau("tau0_omega", phi_w, tau_w)
        if res is None:
            raise ValueError("canonical swap symmetry failed fold phase gate verification")
        es_phi_mat = res["phi_matrix"]
        es_s_mat = res["cert"]["matrix"]
        es_s_record = {
            "label": "tau0_omega",
            "b_rank": res["cert"]["b_rank"],
            "diag_weight": res["cert"]["diag_weight"],
            "is_genuine_s": res["cert"]["is_genuine_s"],
            "fixed_point_count": res["cert"]["fixed_point_count"],
            "cz_pair_count": res["cert"]["cz_pair_count"],
            "raw_sign_flips": res["cert"]["raw_sign_flips"],
            "pauli_correction_weight": res["cert"]["pauli_correction_weight"],
            "dual_sx_pauli_weight": res["cert"]["dual_sx_pauli_weight"],
        }
        fixed_point_s_records.append(es_s_record)
        extra_s_mats.append(es_s_mat)
    elif symmetry_kind == "refl_x":
        n_half = code["n_half"]
        phi_r = [0] * n
        for i in range(ell):
            for j in range(m):
                g = i * m + j
                rg = ((-i) % ell) * m + j
                phi_r[g] = n_half + rg
                phi_r[n_half + g] = rg
        tau_r = compose_perms(tau0, phi_r)
        res = try_fixed_point_tau("tau0_refl_x", phi_r, tau_r)
        if res is None:
            raise ValueError("canonical refl_x symmetry failed fold phase gate verification")
        es_phi_mat = res["phi_matrix"]
        es_s_mat = res["cert"]["matrix"]
        es_s_record = {
            "label": "tau0_refl_x",
            "b_rank": res["cert"]["b_rank"],
            "diag_weight": res["cert"]["diag_weight"],
            "is_genuine_s": res["cert"]["is_genuine_s"],
            "fixed_point_count": res["cert"]["fixed_point_count"],
            "cz_pair_count": res["cert"]["cz_pair_count"],
            "raw_sign_flips": res["cert"]["raw_sign_flips"],
            "pauli_correction_weight": res["cert"]["pauli_correction_weight"],
            "dual_sx_pauli_weight": res["cert"]["dual_sx_pauli_weight"],
        }
        fixed_point_s_records.append(es_s_record)
        extra_s_mats.append(es_s_mat)
    elif symmetry_kind != "none":
        raise ValueError(f"unknown symmetry_kind: {symmetry_kind!r}")

    # Also check ALL discovered block-swapping affine automorphisms composed with tau0 (for completeness)
    seen_s_mats: set[tuple[int, ...]] = set(extra_s_mats)
    for sw in aff["swapping"]:
        tau_sw = compose_perms(tau0, sw["perm"])
        res = try_fixed_point_tau(f"tau0_aff_{sw['M']}", sw["perm"], tau_sw)
        if res is not None and res["cert"]["matrix"] not in seen_s_mats:
            seen_s_mats.add(res["cert"]["matrix"])
            extra_s_mats.append(res["cert"]["matrix"])
            fixed_point_s_records.append(
                {
                    "label": res["label"],
                    "b_rank": res["cert"]["b_rank"],
                    "diag_weight": res["cert"]["diag_weight"],
                    "is_genuine_s": res["cert"]["is_genuine_s"],
                    "fixed_point_count": res["cert"]["fixed_point_count"],
                    "cz_pair_count": res["cert"]["cz_pair_count"],
                    "raw_sign_flips": res["cert"]["raw_sign_flips"],
                    "pauli_correction_weight": res["cert"]["pauli_correction_weight"],
                    "dual_sx_pauli_weight": res["cert"]["dual_sx_pauli_weight"],
                }
            )

    # 6. Compute exact logical Clifford subgroup orders across ALL tiers!
    order_trans_h, _ = schreier_sims_exact_order([mat_tx, mat_ty, mat_h0], k)
    order_css_aut_h, _ = schreier_sims_exact_order(aut_mats + [mat_h0], k)
    order_cz_cosets, _ = schreier_sims_exact_order([mat_tx, mat_ty, mat_h0] + cz_coset_mats, k)

    order_es_symmetric: int | None = None
    if es_phi_mat is not None and es_s_mat is not None:
        order_es_symmetric, _ = schreier_sims_exact_order(
            [mat_tx, mat_ty, es_phi_mat, mat_h0, es_s_mat], k
        )

    # Full canonical fold-transversal Clifford group:
    # <T_x, T_y, (canonical phi if present), H_{tau_0}, {CZ_{tau_0 t}}_{G/2G}, (canonical S/CZ if present)>
    canon_full_gens: list[tuple[int, ...]] = [mat_tx, mat_ty, mat_h0] + cz_coset_mats
    if es_phi_mat is not None and es_s_mat is not None:
        canon_full_gens.extend([es_phi_mat, es_s_mat])
    order_canonical_full, canonical_orbits = schreier_sims_exact_order(canon_full_gens, k)

    # Affine-augmented full group (adds all discovered affine automorphisms & any extra fixed-point S/CZ)
    aff_full_gens = aut_mats + [mat_h0] + cz_coset_mats + extra_s_mats
    order_affine_full, _ = schreier_sims_exact_order(aff_full_gens, k)

    has_nontrivial_perm_cnot = any(m_aut != ident for m_aut in aut_mats)
    has_nontrivial_hadamard = mat_h0 != ident
    has_nontrivial_phase_cz = any(rec["b_rank"] > 0 for rec in cz_coset_records) or any(
        rec["b_rank"] > 0 for rec in fixed_point_s_records
    )
    max_diag_weight = max(
        [rec["diag_weight"] for rec in cz_coset_records]
        + [rec["diag_weight"] for rec in fixed_point_s_records]
    )
    max_b_rank = max(
        [rec["b_rank"] for rec in cz_coset_records]
        + [rec["b_rank"] for rec in fixed_point_s_records]
    )
    has_genuine_s = max_diag_weight > 0
    generates_non_css_clifford = order_affine_full > order_css_aut_h

    return {
        "symmetry_kind": symmetry_kind,
        "affine_aut_preserving_count": len(aff["preserving"]),
        "affine_aut_swapping_count": len(aff["swapping"]),
        "logical_css_aut_order": aut_perm_order,
        "order_trans_h": order_trans_h,
        "order_css_aut_h": order_css_aut_h,
        "order_cz_cosets": order_cz_cosets,
        "order_es_symmetric": order_es_symmetric,
        "order_canonical_full": order_canonical_full,
        "order_affine_full": order_affine_full,
        "canonical_orbits": canonical_orbits,
        "cz_cosets": cz_coset_records,
        "canonical_s_gate": es_s_record,
        "fixed_point_s_gates_count": len(fixed_point_s_records),
        "has_nontrivial_perm_cnot": has_nontrivial_perm_cnot,
        "has_nontrivial_hadamard": has_nontrivial_hadamard,
        "has_nontrivial_phase_cz": has_nontrivial_phase_cz,
        "has_genuine_non_alternating_s": has_genuine_s,
        "generates_non_css_clifford": generates_non_css_clifford,
        "max_diagonal_rank": max_b_rank,
        "max_diag_weight": max_diag_weight,
    }


# ==================== Fail-Closed Engine 1 & Engine 2 Validators ====================


def verify_logical_witness(code: dict[str, Any], side: str, qubits: list[int]) -> None:
    """Verify from scratch that `qubits` is a non-trivial logical operator on `side` ('Z' or 'X')."""
    if not isinstance(qubits, list) or len(qubits) == 0:
        raise ValueError("witness must be a non-empty list of qubit indices")
    n = code["n"]
    seen: set[int] = set()
    for q in qubits:
        if not is_strict_int(q) or q < 0 or q >= n or q in seen:
            raise ValueError(f"invalid or duplicate witness qubit index: {q!r}")
        seen.add(q)
    mask = indices_to_mask(qubits)
    if side == "Z":
        for rx in code["hx_masks"]:
            if (mask & rx).bit_count() & 1:
                raise ValueError("Z-witness fails commutation with H_X")
        if gf2_in_rowspace(code["hz_piv"], mask):
            raise ValueError("Z-witness is a trivial stabilizer in row(H_Z)")
    elif side == "X":
        for rz in code["hz_masks"]:
            if (mask & rz).bit_count() & 1:
                raise ValueError("X-witness fails commutation with H_Z")
        if gf2_in_rowspace(code["hx_piv"], mask):
            raise ValueError("X-witness is a trivial stabilizer in row(H_X)")
    else:
        raise ValueError(f"invalid side: {side!r}")


def validate_engine1_run(
    run: dict[str, Any],
    code: dict[str, Any],
    input_sha256: str,
    c_sha256: str,
    label: str,
    *,
    expected_maxw: int | None = None,
) -> dict[str, Any]:
    """Fail-closed validation of Engine 1 JSON output (exact witnesses, levels, accounting, metadata)."""
    if not isinstance(run, dict):
        raise ValueError(f"{label}: engine1 run must be dict")
    expected_root_keys = {
        "engine",
        "n",
        "mx",
        "mz",
        "rank_x",
        "rank_z",
        "k",
        "max_rw_x",
        "max_rw_z",
        "automorphism_gens",
        "automorphism_orbits",
        "sym_mode",
        "threads",
        "split_depth",
        "maxw",
        "input_sha256",
        "c_source_sha256",
        "sector_Z",
        "sector_X",
    }
    if set(run.keys()) != expected_root_keys:
        raise ValueError(f"{label}: engine1 root keys mismatch: {sorted(run.keys())!r}")
    if run.get("engine") != "certify_bb_fold_clifford_exact":
        raise ValueError(f"{label}: unexpected engine1 name {run.get('engine')!r}")
    if run.get("c_source_sha256") != c_sha256:
        raise ValueError(f"{label}: engine1 c_source_sha256 mismatch")
    if run.get("input_sha256") != input_sha256:
        raise ValueError(f"{label}: engine1 input_sha256 mismatch")
    expected_orbits = count_automorphism_orbits(code["n"], code["gens"])
    for key, exp in (
        ("n", code["n"]),
        ("mx", len(code["hx"])),
        ("mz", len(code["hz"])),
        ("rank_x", code["rank_x"]),
        ("rank_z", code["rank_z"]),
        ("k", code["k"]),
        ("max_rw_x", code["w_x"]),
        ("max_rw_z", code["w_z"]),
        ("automorphism_gens", len(code["gens"])),
        ("automorphism_orbits", expected_orbits),
    ):
        val = run.get(key)
        if not is_strict_int(val) or val != exp:
            raise ValueError(f"{label}: engine1 {key}={val!r} != {exp}")
    for key in ("sym_mode", "threads", "split_depth", "maxw"):
        if not is_strict_int(run.get(key)):
            raise ValueError(f"{label}: engine1 {key} must be strict int")
    if run["sym_mode"] not in (0, 1):
        raise ValueError(f"{label}: engine1 sym_mode={run['sym_mode']!r} not in (0, 1)")
    if not 1 <= run["threads"] <= 16:
        raise ValueError(f"{label}: engine1 threads={run['threads']!r} out of range")
    if not 0 <= run["split_depth"] <= 10:
        raise ValueError(f"{label}: engine1 split_depth={run['split_depth']!r} out of range")
    if not 1 <= run["maxw"] <= 64:
        raise ValueError(f"{label}: engine1 maxw={run['maxw']!r} out of range")
    if expected_maxw is not None and not strict_json_equal(run["maxw"], expected_maxw):
        raise ValueError(f"{label}: engine1 maxw={run['maxw']} != expected {expected_maxw}")

    out_d: dict[str, int] = {}
    for side in ("Z", "X"):
        sec = run.get(f"sector_{side}")
        if not isinstance(sec, dict):
            raise ValueError(f"{label}: missing sector_{side}")
        if not strict_json_equal(sec.get("side"), side):
            raise ValueError(f"{label}: sector_{side} side mismatch")
        if sec.get("complete") is not True:
            raise ValueError(f"{label}: sector_{side} not complete")
        exact_d = sec.get("exact_d")
        proven_lb = sec.get("proven_lb")
        if not is_strict_int(exact_d) or not is_strict_int(proven_lb):
            raise ValueError(f"{label}: sector_{side} exact_d/proven_lb must be strict ints")
        if exact_d < 1 or exact_d != proven_lb or exact_d > run["maxw"]:
            raise ValueError(f"{label}: sector_{side} exact_d={exact_d} != proven_lb={proven_lb}")
        witness = sec.get("witness")
        if not isinstance(witness, list) or len(witness) != exact_d:
            raise ValueError(f"{label}: sector_{side} witness length mismatch")
        if witness != sorted(witness):
            raise ValueError(f"{label}: sector_{side} witness not sorted")
        verify_logical_witness(code, side, witness)

        levels = sec.get("levels")
        if not isinstance(levels, list) or len(levels) == 0:
            raise ValueError(f"{label}: sector_{side} levels missing")
        sector_keys = {"side", "exact_d", "proven_lb", "complete", "total_nodes", "elapsed_ms", "witness", "levels"}
        level_keys = {"w", "tasks", "tasks_done", "nodes", "found", "elapsed_ms"}
        if set(sec.keys()) != sector_keys:
            raise ValueError(f"{label}: sector_{side} keys mismatch")
        expected_ws = list(range(1, exact_d + 1))
        got_ws: list[int] = []
        total_nodes_check = 0
        for idx, lg in enumerate(levels):
            if not isinstance(lg, dict) or set(lg.keys()) != level_keys:
                raise ValueError(f"{label}: malformed level {idx}")
            for ik in ("w", "tasks", "tasks_done", "nodes", "elapsed_ms"):
                if not is_strict_int(lg.get(ik)) or lg[ik] < 0:
                    raise ValueError(f"{label}: level {idx} field {ik} invalid")
            if lg["nodes"] <= 0:
                raise ValueError(f"{label}: level {idx} nodes must be positive")
            if lg["tasks_done"] > lg["tasks"]:
                raise ValueError(f"{label}: level {idx} impossible tasks_done={lg['tasks_done']} > tasks={lg['tasks']}")
            if not isinstance(lg.get("found"), bool):
                raise ValueError(f"{label}: level {idx} found must be bool")
            got_ws.append(lg["w"])
            total_nodes_check += lg["nodes"]
            is_last = idx == len(levels) - 1
            if is_last:
                if not lg["found"]:
                    raise ValueError(f"{label}: final level must have found=True")
            else:
                if lg["found"]:
                    raise ValueError(f"{label}: non-final level must have found=False")
                if not strict_json_equal(lg["tasks_done"], lg["tasks"]):
                    raise ValueError(f"{label}: incomplete tasks on lower-bound level w={lg['w']}")
        if got_ws != expected_ws:
            raise ValueError(f"{label}: sector_{side} level weights {got_ws} != {expected_ws}")
        if not strict_json_equal(sec.get("total_nodes"), total_nodes_check):
            raise ValueError(f"{label}: sector_{side} total_nodes accounting mismatch")
        if not is_strict_int(sec.get("elapsed_ms")) or sec["elapsed_ms"] < 0:
            raise ValueError(f"{label}: sector_{side} elapsed_ms invalid")
        out_d[side] = exact_d

    return {
        "exact_d_Z": out_d["Z"],
        "exact_d_X": out_d["X"],
        "run": run,
    }


def validate_exactb_run(
    rec: dict[str, Any],
    code: dict[str, Any],
    code_id: str,
    side: str,
    expected_w: int,
    expected: str,
    parity: bool,
) -> None:
    """Fail-closed validation of a single-threaded pinned exactB.c run record + WORD witness."""
    if not isinstance(rec, dict):
        raise ValueError(f"{code_id}: exactB record must be dict")
    req_keys = {"code_id", "side", "mode", "W", "expected", "found", "word", "conclusion", "result", "agrees"}
    if set(rec.keys()) != req_keys:
        raise ValueError(f"{code_id}: exactB record keys mismatch: {sorted(rec.keys())}")
    if (
        not strict_json_equal(rec["code_id"], code_id)
        or not strict_json_equal(rec["side"], side)
        or not strict_json_equal(rec["mode"], "translations")
    ):
        raise ValueError(f"{code_id}: exactB record header mismatch")
    if not strict_json_equal(rec["W"], expected_w):
        raise ValueError(f"{code_id}: exactB W={rec['W']!r} != {expected_w}")
    if (
        not strict_json_equal(rec["expected"], expected)
        or not strict_json_equal(rec["found"], expected)
        or rec["agrees"] is not True
    ):
        raise ValueError(f"{code_id}: exactB expected/found/agrees mismatch")
    res_line = rec["result"]
    if not isinstance(res_line, str):
        raise ValueError(f"{code_id}: exactB result must be str")
    m = _EXACTB_RESULT_RE.match(res_line)
    if m is None:
        raise ValueError(f"{code_id}: exactB result line failed strict regex: {res_line!r}")
    r_side = m.group(1)
    r_w = int(m.group(2))
    r_searched = int(m.group(3))
    r_found = m.group(4)
    r_nodes = int(m.group(5))
    r_generated = int(m.group(6))
    r_leaves = int(m.group(7))
    r_threads = int(m.group(8))
    if r_side != side or r_w != expected_w or r_found != expected:
        raise ValueError(f"{code_id}: exactB result line fields disagree with record")
    if r_threads != 1:
        raise ValueError(f"{code_id}: exactB must run single-threaded (threads=1), got threads={r_threads}")
    if r_nodes < 1 or r_generated < 1:
        raise ValueError(f"{code_id}: exactB must report positive search work (nodes={r_nodes}, generated={r_generated})")
    concl = rec["conclusion"]
    if not isinstance(concl, str):
        raise ValueError(f"{code_id}: exactB conclusion must be str")
    if expected == "none":
        parity_skip = parity and ((expected_w & 1) == 1)
        want_searched = expected_w - 1 if parity_skip else expected_w
        if r_searched != want_searched:
            raise ValueError(f"{code_id}: exactB searched={r_searched} != expected {want_searched}")
        if r_leaves < 0:
            raise ValueError(f"{code_id}: exactB negative run has invalid leaves={r_leaves}")
        if rec["word"] is not None:
            raise ValueError(f"{code_id}: exactB negative run must have word=None")
        want_concl = (
            f"CONCLUSION: no nontrivial {side}-logical of weight <= {expected_w}, d_{side} >= {expected_w + 1}"
            + (" (parity)" if parity_skip else "")
        )
        if concl != want_concl:
            raise ValueError(f"{code_id}: exactB conclusion mismatch ({concl!r} != {want_concl!r})")
    else:
        if r_searched != expected_w:
            raise ValueError(f"{code_id}: exactB witness run searched={r_searched} != W={expected_w}")
        if r_leaves < 1:
            raise ValueError(f"{code_id}: exactB witness run has leaves={r_leaves} < 1")
        word = rec["word"]
        if not isinstance(word, list) or len(word) != expected_w or word != sorted(word):
            raise ValueError(f"{code_id}: exactB witness word malformed or unsorted")
        verify_logical_witness(code, side, word)
        want_concl = f"CONCLUSION: d_{side} <= {expected_w}"
        if concl != want_concl:
            raise ValueError(f"{code_id}: exactB conclusion mismatch ({concl!r} != {want_concl!r})")
