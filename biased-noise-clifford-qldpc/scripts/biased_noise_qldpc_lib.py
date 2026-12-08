"""Exact GF(2) symplectic/Clifford algebra, pure-Pauli reduction, Griesmer bound,
and fail-closed dual-prover validation library for Biased-Noise Clifford-Deformed qLDPC codes.

Zero floating-point arithmetic, zero true division (/), zero ``assert`` statements,
strict JSON I/O (rejecting duplicate keys, floats, NaN/Infinity, CR/NUL bytes, symlinks),
and exact from-scratch verification of:
  1. Periodic XZZX torus codes (Bonilla Ataides et al., Nat. Commun. 2021) and
     Clifford-deformed Bivariate Bicycle / twisted toric / Romanesco qLDPC codes
     over Z_l x Z_m with periodic (px, py) single-qubit Clifford tiles in
     {I, H, S, HS, SH, HSH}.
  2. Exact symplectic commutation S_X S_Z^T + S_Z S_X^T = 0 mod 2, exact rank/k,
     check weights, qubit degrees, and Tanner-graph connectivity.
  3. Exact Pure-Pauli Dimension Conservation Law (k_Z = k_X = k_Y = k for every
     stabilizer code and every local Clifford deformation) and exact binary CSS
     reduction (A_P, S_pure_P) for all three Pauli axes P in {Z, X, Y}.
  4. Exact classical Griesmer upper bound on d_P^bias whenever S_pure_P = {0}.
  5. Independent exact Python Engine 2 provers (reverse-pivot exhaustive quotient
     enumeration for dim(ker A_P) <= 20; exact meet-in-the-middle full Pauli prover
     for non-CSS XZZX torus baselines) plus fail-closed validators for Engine 1
     (scripts/certify_biased_noise_qldpc_exact.c) and Engine 2 (unmodified pinned
     single-threaded exactB.c + UBSan).
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import tempfile
from collections import deque
from pathlib import Path
from typing import Any

EXACTB_EXPECTED_SHA256 = "e793e5b34eb60098f9ff72d02f6608e4a7f5975fc8e4f02ada8b5213ad0ae1a1"
EXACTB_REPO = "https://github.com/TimoKellerMath/quantum-error-correction"
EXACTB_COMMIT = "2a15e549f6f49b58a0dbcfe34f32d3c05534be18"
EXACTB_FILE = "two-block-and-amplified-codes/src/exactB.c"
EXACTB_LICENSE = "MIT"

ENGINE1_NAME = "certify_biased_noise_qldpc_exact"
ENGINE1_EXPECTED_SHA256 = "143574afcc47ba2ee3e0032bdc9a2ed1570d64751c13e313114495bdc21bc662"

CLIFFORD_NAMES: tuple[str, ...] = ("I", "H", "HSH", "S", "HS", "SH")
CLIFFORD_TO_ID: dict[str, int] = {name: idx for idx, name in enumerate(CLIFFORD_NAMES)}

_EXACTB_RESULT_RE = re.compile(
    r"^RESULT side=([ZX]) W=([0-9]+) searched=([0-9]+) found=(none|yes) "
    r"nodes=([0-9]+) generated=([0-9]+) leaves=([0-9]+) threads=([0-9]+)\Z",
    re.ASCII,
)
_EXACTB_WORD_RE = re.compile(
    r"^WORD weight=([0-9]+) syndrome=zero rowsp-test=nontrivial : ([0-9]+(?: [0-9]+)*)\Z",
    re.ASCII,
)
_SHA256_RE = re.compile(r"^[0-9a-f]{64}\Z")


# ==================== Strict Primitives & JSON I/O ====================


def is_strict_int(v: object) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def is_sha256_hex(v: object) -> bool:
    return isinstance(v, str) and bool(_SHA256_RE.match(v))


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
        cur = cur.joinpath(part)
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


def read_strict_json(path: Path) -> Any:
    reject_symlink_path(path)
    raw = path.read_bytes()
    if b"\r" in raw or b"\x00" in raw:
        raise ValueError(f"CR or NUL byte forbidden in {path}")
    return loads_strict_json(raw.decode("utf-8"))


def write_strict_json_atomic(path: Path, obj: Any) -> None:
    reject_symlink_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    data = text.encode("utf-8")
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, path)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise


def write_text_atomic(path: Path, text: str) -> None:
    reject_symlink_path(path)
    if "\r" in text or "\x00" in text:
        raise ValueError("CR or NUL byte forbidden in text output")
    path.parent.mkdir(parents=True, exist_ok=True)
    data = text.encode("utf-8")
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, path)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise


def format_ratio_3dp(num: int, den: int) -> str:
    """Exact rounded-half-up decimal string with 3 decimal places using integer arithmetic only."""
    if not is_strict_int(num) or not is_strict_int(den) or den <= 0 or num < 0:
        raise ValueError(f"invalid ratio ({num}, {den})")
    scaled = (num * 2000 + den) // (2 * den)
    return f"{scaled // 1000}.{scaled % 1000:03d}"


def format_ratio_2dp(num: int, den: int) -> str:
    """Exact rounded-half-up decimal string with 2 decimal places using integer arithmetic only."""
    if not is_strict_int(num) or not is_strict_int(den) or den <= 0 or num < 0:
        raise ValueError(f"invalid ratio ({num}, {den})")
    scaled = (num * 200 + den) // (2 * den)
    return f"{scaled // 100}.{scaled % 100:02d}"


def format_pct_1dp(num: int, den: int) -> str:
    """Exact rounded-half-up percentage with 1 decimal place using integer arithmetic only."""
    if not is_strict_int(num) or not is_strict_int(den) or den <= 0 or num < 0:
        raise ValueError(f"invalid percentage ({num}, {den})")
    scaled = (num * 2000 + den) // (2 * den)
    return f"{scaled // 10}.{scaled % 10:01d}"


def check_exact_keys(obj: Any, required: set[str], label: str) -> dict[str, Any]:
    if not isinstance(obj, dict):
        raise ValueError(f"{label}: expected JSON object")
    got = set(obj.keys())
    if got != required:
        missing = sorted(required - got)
        extra = sorted(got - required)
        raise ValueError(f"{label}: key mismatch (missing={missing}, extra={extra})")
    return obj


# ==================== Exact GF(2) Linear Algebra ====================


def rows_to_masks(rows: list[list[int]], n: int) -> list[int]:
    out: list[int] = []
    for row in rows:
        m = 0
        for q in row:
            if not is_strict_int(q) or q < 0 or q >= n:
                raise ValueError(f"qubit index {q!r} out of range 0..{n - 1}")
            bit = 1 << q
            if m & bit:
                raise ValueError(f"duplicate qubit index {q} in row")
            m |= bit
        out.append(m)
    return out


def masks_to_rows(masks: list[int], n: int) -> list[list[int]]:
    out: list[list[int]] = []
    for m in masks:
        row: list[int] = []
        v = m
        while v:
            lsb = v & -v
            q = lsb.bit_length() - 1
            if q >= n:
                raise ValueError(f"mask bit {q} >= n={n}")
            row.append(q)
            v ^= lsb
        out.append(row)
    return out


def gf2_rref(masks: list[int], n: int, reverse_cols: bool = False) -> tuple[list[int], list[int]]:
    """Exact GF(2) RREF returning (reduced_nonzero_rows, pivot_columns)."""
    rows = [m for m in masks if m != 0]
    nr = len(rows)
    pivs: list[int] = []
    r = 0
    col_order = range(n - 1, -1, -1) if reverse_cols else range(n)
    for col in col_order:
        if r >= nr:
            break
        bit = 1 << col
        piv = -1
        for i in range(r, nr):
            if rows[i] & bit:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            rows[r], rows[piv] = rows[piv], rows[r]
        pr = rows[r]
        for i in range(nr):
            if i != r and (rows[i] & bit):
                rows[i] ^= pr
        pivs.append(col)
        r += 1
    return rows[:r], pivs


def gf2_rank(masks: list[int], n: int) -> int:
    _, pivs = gf2_rref(masks, n)
    return len(pivs)


def gf2_in_span(vec: int, rref_rows: list[int], pivs: list[int]) -> bool:
    v = vec
    for row, p in zip(rref_rows, pivs):
        if (v >> p) & 1:
            v ^= row
    return v == 0


def all_ones_in_rowspace(masks: list[int], n: int) -> bool:
    rref_rows, pivs = gf2_rref(masks, n)
    all_ones = (1 << n) - 1
    return gf2_in_span(all_ones, rref_rows, pivs)


def gf2_nullspace(masks: list[int], n: int, reverse_cols: bool = False) -> list[int]:
    """Return exact basis of ker(M) over F_2^n."""
    rref_rows, pivs = gf2_rref(masks, n, reverse_cols=reverse_cols)
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis: list[int] = []
    for f in free_cols:
        vec = 1 << f
        for row, p in zip(rref_rows, pivs):
            if (row >> f) & 1:
                vec |= 1 << p
        basis.append(vec)
    return basis


def transpose_masks(masks: list[int], n: int) -> list[int]:
    """Transpose m x n binary matrix (given as m bitmasks of width n) into n bitmasks of width m."""
    m = len(masks)
    cols = [0] * n
    for i, row in enumerate(masks):
        v = row
        bit_i = 1 << i
        while v:
            lsb = v & -v
            c = lsb.bit_length() - 1
            if c >= n:
                raise ValueError(f"transpose bit {c} >= n={n}")
            cols[c] |= bit_i
            v ^= lsb
    if m < 0:
        raise ValueError("negative row count")
    return cols


def griesmer_sum(d: int, k: int) -> int:
    """Exact Griesmer lower bound sum_{i=0}^{k-1} ceil(d / 2^i)."""
    if d <= 0 or k <= 0:
        raise ValueError(f"invalid Griesmer parameters d={d}, k={k}")
    total = 0
    cur = d
    for _ in range(k):
        total += cur
        cur = (cur + 1) // 2
    return total


def griesmer_upper_bound(n: int, k: int) -> int:
    """Maximum integer d such that Griesmer(d, k) <= n (exact classical bound when S_pure_P = {0})."""
    if n <= 0 or k <= 0 or k > n:
        raise ValueError(f"invalid (n, k)=({n}, {k})")
    best = 1
    for d in range(1, n - k + 2):
        if griesmer_sum(d, k) <= n:
            best = d
        else:
            break
    return best


# ==================== Stabilizer & Clifford Deformation Construction ====================


def check_tanner_connected(support_masks: list[int], n: int) -> bool:
    """Check whether the bipartite Tanner graph (qubits <-> stabilizer supports) is connected."""
    if n <= 0:
        return False
    q_to_c: list[list[int]] = [[] for _ in range(n)]
    c_to_q: list[list[int]] = []
    for ci, m in enumerate(support_masks):
        qs: list[int] = []
        v = m
        while v:
            lsb = v & -v
            q = lsb.bit_length() - 1
            qs.append(q)
            q_to_c[q].append(ci)
            v ^= lsb
        c_to_q.append(qs)
    vis_q = [False] * n
    vis_c = [False] * len(support_masks)
    dq: deque[int] = deque([0])
    vis_q[0] = True
    seen = 1
    while dq:
        q = dq.popleft()
        for ci in q_to_c[q]:
            if vis_c[ci]:
                continue
            vis_c[ci] = True
            for q2 in c_to_q[ci]:
                if not vis_q[q2]:
                    vis_q[q2] = True
                    seen += 1
                    dq.append(q2)
    return seen == n


def _bb_css_matrices(
    l_dim: int,
    m_dim: int,
    a_terms: list[list[int]],
    b_terms: list[list[int]],
) -> tuple[list[int], list[int], list[list[int]]]:
    n_half = l_dim * m_dim
    n = 2 * n_half
    hx: list[int] = []
    hz: list[int] = []
    for x in range(l_dim):
        for y in range(m_dim):
            mx = 0
            mz = 0
            for dx, dy in a_terms:
                qa = ((x + dx) % l_dim) * m_dim + ((y + dy) % m_dim)
                qat = ((x - dx) % l_dim) * m_dim + ((y - dy) % m_dim)
                mx ^= 1 << qa
                mz ^= 1 << (n_half + qat)
            for dx, dy in b_terms:
                qb = ((x + dx) % l_dim) * m_dim + ((y + dy) % m_dim)
                qbt = ((x - dx) % l_dim) * m_dim + ((y - dy) % m_dim)
                mx ^= 1 << (n_half + qb)
                mz ^= 1 << qbt
            hx.append(mx)
            hz.append(mz)
    gens: list[list[int]] = []
    if l_dim > 1:
        g_l = [((x + 1) % l_dim) * m_dim + y for x in range(l_dim) for y in range(m_dim)] + [
            n_half + ((x + 1) % l_dim) * m_dim + y for x in range(l_dim) for y in range(m_dim)
        ]
        gens.append(g_l)
    if m_dim > 1:
        g_m = [x * m_dim + ((y + 1) % m_dim) for x in range(l_dim) for y in range(m_dim)] + [
            n_half + x * m_dim + ((y + 1) % m_dim) for x in range(l_dim) for y in range(m_dim)
        ]
        gens.append(g_m)
    if len(hx) != n_half or len(hz) != n_half or n != 2 * n_half:
        raise ValueError("internal BB size error")
    return hx, hz, gens


def expand_periodic_clifford_tile(
    l_dim: int,
    m_dim: int,
    px: int,
    py: int,
    tile_l: list[str],
    tile_r: list[str],
) -> list[str]:
    if px <= 0 or py <= 0 or l_dim % px != 0 or m_dim % py != 0:
        raise ValueError(f"period ({px},{py}) does not divide ({l_dim},{m_dim})")
    p_len = px * py
    if len(tile_l) != p_len or len(tile_r) != p_len:
        raise ValueError(f"tile length mismatch: expected {p_len}")
    for tok in tile_l + tile_r:
        if tok not in CLIFFORD_TO_ID:
            raise ValueError(f"invalid Clifford gate name: {tok!r}")
    out_l: list[str] = []
    out_r: list[str] = []
    for x in range(l_dim):
        for y in range(m_dim):
            idx = (x % px) * py + (y % py)
            out_l.append(tile_l[idx])
            out_r.append(tile_r[idx])
    return out_l + out_r


def apply_local_clifford_to_css(
    hx_masks: list[int],
    hz_masks: list[int],
    n: int,
    clifford_per_qubit: list[str],
) -> tuple[list[int], list[int]]:
    """Apply per-qubit single-qubit Clifford deformation in {I, H, HSH, S, HS, SH} to CSS (H_X, H_Z).

    Symplectic action on (x, z) in F_2^2:
      I:   (x, z) -> (x, z)
      H:   (x, z) -> (z, x)
      HSH: (x, z) -> (x^z, z)
      S:   (x, z) -> (x, x^z)
      HS:  (x, z) -> (x^z, x)
      SH:  (x, z) -> (z, x^z)
    """
    if len(clifford_per_qubit) != n:
        raise ValueError(f"clifford_per_qubit length {len(clifford_per_qubit)} != n={n}")
    # Masks indicating which qubits contribute original x or z to deformed S_X and S_Z
    mx_from_x = 0
    mx_from_z = 0
    mz_from_x = 0
    mz_from_z = 0
    for q, name in enumerate(clifford_per_qubit):
        if name not in CLIFFORD_TO_ID:
            raise ValueError(f"unknown Clifford {name!r}")
        bit = 1 << q
        if name == "I":
            mx_from_x |= bit
            mz_from_z |= bit
        elif name == "H":
            mx_from_z |= bit
            mz_from_x |= bit
        elif name == "HSH":
            mx_from_x |= bit
            mx_from_z |= bit
            mz_from_z |= bit
        elif name == "S":
            mx_from_x |= bit
            mz_from_x |= bit
            mz_from_z |= bit
        elif name == "HS":
            mx_from_x |= bit
            mx_from_z |= bit
            mz_from_x |= bit
        elif name == "SH":
            mx_from_z |= bit
            mz_from_x |= bit
            mz_from_z |= bit

    sx_out: list[int] = []
    sz_out: list[int] = []
    for row_x in hx_masks:
        sx_out.append(row_x & mx_from_x)
        sz_out.append(row_x & mz_from_x)
    for row_z in hz_masks:
        sx_out.append(row_z & mx_from_z)
        sz_out.append(row_z & mz_from_z)
    return sx_out, sz_out


def build_xzzx_torus(lx: int, ly: int) -> tuple[int, list[int], list[int], list[list[int]]]:
    """Build periodic Lx x Ly Wen-plaquette XZZX code (Bonilla Ataides et al., Nat. Commun. 2021)."""
    if lx < 2 or ly < 2:
        raise ValueError("lx, ly must be >= 2")
    n = lx * ly
    sx: list[int] = []
    sz: list[int] = []
    for x in range(lx):
        for y in range(ly):
            q00 = x * ly + y
            q11 = ((x + 1) % lx) * ly + ((y + 1) % ly)
            q10 = ((x + 1) % lx) * ly + y
            q01 = x * ly + ((y + 1) % ly)
            sx.append((1 << q00) ^ (1 << q11))
            sz.append((1 << q10) ^ (1 << q01))
    gens = [
        [((x + 1) % lx) * ly + y for x in range(lx) for y in range(ly)],
        [x * ly + ((y + 1) % ly) for x in range(lx) for y in range(ly)],
    ]
    return n, sx, sz, gens


def verify_stabilizer_commutation(sx_masks: list[int], sz_masks: list[int]) -> None:
    m = len(sx_masks)
    if len(sz_masks) != m:
        raise ValueError("S_X and S_Z row count mismatch")
    for i in range(m):
        xi, zi = sx_masks[i], sz_masks[i]
        for j in range(i + 1, m):
            if (((xi & sz_masks[j]).bit_count() + (zi & sx_masks[j]).bit_count()) & 1) != 0:
                raise ValueError(f"stabilizer generators {i} and {j} anticommute")


def build_pure_pauli_sector(
    sx_masks: list[int],
    sz_masks: list[int],
    n: int,
    k_expected: int,
    axis: str,
    gens: list[list[int]],
) -> dict[str, Any]:
    """Construct exact binary CSS reduction (A_P, S_pure_P) for pure-P errors (P in {'Z','X','Y'}).

    Verifies the Pure-Pauli Dimension Conservation Law:
      dim(ker(A_P)) - dim(S_pure_P) == k_expected
    and exact orthogonality S_pure_P * A_P^T == 0 mod 2.
    """
    if axis == "Z":
        a_raw = list(sx_masks)
        b_raw = list(sz_masks)
    elif axis == "X":
        a_raw = list(sz_masks)
        b_raw = list(sx_masks)
    elif axis == "Y":
        a_raw = [x ^ z for x, z in zip(sx_masks, sz_masks)]
        b_raw = list(sx_masks)
    else:
        raise ValueError(f"invalid Pauli axis: {axis!r}")

    m = len(a_raw)
    # Nullspace of A^T: vectors v in F_2^m such that sum_{i in v} a_raw[i] == 0
    a_T = transpose_masks(a_raw, n)
    ker_at = gf2_nullspace(a_T, m)
    sp_raw: list[int] = []
    for v_mask in ker_at:
        acc = 0
        v = v_mask
        while v:
            lsb = v & -v
            idx = lsb.bit_length() - 1
            acc ^= b_raw[idx]
            v ^= lsb
        if acc != 0:
            sp_raw.append(acc)
    sp_rref, _ = gf2_rref(sp_raw, n)
    # Sparse nonzero rows of A_P (preserving sparsity for branch-and-bound)
    a_sparse_unique: list[int] = []
    seen_a: set[int] = set()
    for row in a_raw:
        if row != 0 and row not in seen_a:
            seen_a.add(row)
            a_sparse_unique.append(row)

    # Exact orthogonality verification
    for s_row in sp_rref:
        for a_row in a_sparse_unique:
            if (s_row & a_row).bit_count() & 1:
                raise ValueError(f"axis {axis}: S_pure_P not orthogonal to A_P")

    rank_a = gf2_rank(a_sparse_unique, n)
    rank_sp = len(sp_rref)
    dim_ker = n - rank_a
    k_axis = dim_ker - rank_sp
    if k_axis != k_expected:
        raise ValueError(
            f"Pure-Pauli Dimension Conservation violated on axis {axis}: "
            f"k_{axis}={k_axis} != k={k_expected}"
        )

    # Filter generators to those that preserve rowspace(A_P) and rowspace(S_pure_P)
    a_rref, a_pivs = gf2_rref(a_sparse_unique, n)
    _, sp_pivs = gf2_rref(sp_rref, n)
    valid_gens: list[list[int]] = []
    for g in gens:
        ok = True
        for row in a_sparse_unique:
            pm = _permute_mask(row, g)
            if not gf2_in_span(pm, a_rref, a_pivs):
                ok = False
                break
        if ok:
            for row in sp_rref:
                pm = _permute_mask(row, g)
                if not gf2_in_span(pm, sp_rref, sp_pivs):
                    ok = False
                    break
        if ok:
            valid_gens.append(g)

    return {
        "axis": axis,
        "n": n,
        "hx_masks": a_sparse_unique,
        "hz_masks": sp_rref,
        "hx": masks_to_rows(a_sparse_unique, n),
        "hz": masks_to_rows(sp_rref, n),
        "rank_check": rank_a,
        "rank_stab": rank_sp,
        "dim_ker": dim_ker,
        "k_eff": k_axis,
        "gens": valid_gens,
    }


def _permute_mask(mask: int, perm: list[int]) -> int:
    out = 0
    v = mask
    while v:
        lsb = v & -v
        q = lsb.bit_length() - 1
        out |= 1 << perm[q]
        v ^= lsb
    return out


def build_code_from_spec(spec: dict[str, Any]) -> dict[str, Any]:
    """Construct complete exact stabilizer code, CSS base (when CSS-deformed), and all 3 pure-Pauli sectors."""
    cid = spec["code_id"]
    family = spec["construction"]
    if family == "xzzx_torus":
        lx = int(spec["lx"])
        ly = int(spec["ly"])
        n, sx_masks, sz_masks, gens = build_xzzx_torus(lx, ly)
        css_base: dict[str, Any] | None = None
        clifford_per_qubit: list[str] | None = None
    elif family == "bb_clifford":
        l_dim = int(spec["l"])
        m_dim = int(spec["m"])
        a_terms = spec["A_terms"]
        b_terms = spec["B_terms"]
        n = 2 * l_dim * m_dim
        hx_css, hz_css, css_gens = _bb_css_matrices(l_dim, m_dim, a_terms, b_terms)
        # Verify base CSS commutation
        for rx in hx_css:
            for rz in hz_css:
                if (rx & rz).bit_count() & 1:
                    raise ValueError(f"{cid}: base CSS H_X and H_Z do not commute")
        rx_css = gf2_rank(hx_css, n)
        rz_css = gf2_rank(hz_css, n)
        k_css = n - rx_css - rz_css
        css_base = {
            "n": n,
            "hx_masks": hx_css,
            "hz_masks": hz_css,
            "hx": masks_to_rows(hx_css, n),
            "hz": masks_to_rows(hz_css, n),
            "rank_x": rx_css,
            "rank_z": rz_css,
            "k": k_css,
            "gens": css_gens,
        }
        px = int(spec["period_x"])
        py = int(spec["period_y"])
        clifford_per_qubit = expand_periodic_clifford_tile(
            l_dim, m_dim, px, py, spec["tile_L"], spec["tile_R"]
        )
        sx_masks, sz_masks = apply_local_clifford_to_css(hx_css, hz_css, n, clifford_per_qubit)
        # Translation subgroup preserving the periodic (px, py) tile: shifts by px in x, py in y
        gens = []
        n_half = l_dim * m_dim
        if l_dim > px:
            gens.append(
                [((x + px) % l_dim) * m_dim + y for x in range(l_dim) for y in range(m_dim)]
                + [n_half + ((x + px) % l_dim) * m_dim + y for x in range(l_dim) for y in range(m_dim)]
            )
        if m_dim > py:
            gens.append(
                [x * m_dim + ((y + py) % m_dim) for x in range(l_dim) for y in range(m_dim)]
                + [n_half + x * m_dim + ((y + py) % m_dim) for x in range(l_dim) for y in range(m_dim)]
            )
    else:
        raise ValueError(f"{cid}: unsupported construction {family!r}")

    verify_stabilizer_commutation(sx_masks, sz_masks)
    symp_rows = [sx | (sz << n) for sx, sz in zip(sx_masks, sz_masks)]
    rank_s = gf2_rank(symp_rows, 2 * n)
    k = n - rank_s
    if k <= 0:
        raise ValueError(f"{cid}: k={k} <= 0")
    if css_base is not None and not strict_json_equal(k, css_base["k"]):
        raise ValueError(f"{cid}: deformed k={k} != CSS k={css_base['k']}")

    supp_masks = [sx | sz for sx, sz in zip(sx_masks, sz_masks)]
    weights = [m.bit_count() for m in supp_masks]
    w_stab = max(weights)
    w_min = min(weights)
    q_degs = [0] * n
    for m in supp_masks:
        v = m
        while v:
            lsb = v & -v
            q_degs[lsb.bit_length() - 1] += 1
            v ^= lsb
    connected = check_tanner_connected(supp_masks, n)

    sectors: dict[str, dict[str, Any]] = {}
    for axis in ("Z", "X", "Y"):
        sectors[axis] = build_pure_pauli_sector(sx_masks, sz_masks, n, k, axis, gens)

    return {
        "code_id": cid,
        "construction": family,
        "n": n,
        "k": k,
        "m_stabs": len(sx_masks),
        "rank_s": rank_s,
        "w_stab": w_stab,
        "w_min": w_min,
        "w_sum": sum(weights),
        "max_q_deg": max(q_degs),
        "min_q_deg": min(q_degs),
        "tanner_connected": connected,
        "sx_masks": sx_masks,
        "sz_masks": sz_masks,
        "sx": masks_to_rows(sx_masks, n),
        "sz": masks_to_rows(sz_masks, n),
        "gens": gens,
        "css_base": css_base,
        "clifford_per_qubit": clifford_per_qubit,
        "sectors": sectors,
        "griesmer_classical_ub": griesmer_upper_bound(n, k),
        "singleton_pure_pauli_ub": n - k + 1,
    }


# ==================== Canonical Engine 1 Input Formatters ====================


def format_css_input(css_view: dict[str, Any]) -> str:
    n = css_view["n"]
    hx = css_view["hx"]
    hz = css_view["hz"]
    gens = css_view["gens"]
    lines = [f"{n} {len(hx)} {len(hz)} {len(gens)}"]
    for row in hx:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for row in hz:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for g in gens:
        lines.append(" ".join(str(q) for q in g))
    return "\n".join(lines) + "\n"


def format_enum_input(sector: dict[str, Any]) -> str:
    n = sector["n"]
    hx = sector["hx"]
    hz = sector["hz"]
    lines = [f"ENUM {n} {len(hx)} {len(hz)}"]
    for row in hx:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for row in hz:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    return "\n".join(lines) + "\n"


def format_pauli_input(code: dict[str, Any]) -> str:
    n = code["n"]
    sx = code["sx"]
    sz = code["sz"]
    lines = [f"PAULI {n} {len(sx)}"]
    for rx, rz in zip(sx, sz):
        sx_part = f"{len(rx)}" + ("" if not rx else " " + " ".join(str(q) for q in rx))
        sz_part = f"{len(rz)}" + ("" if not rz else " " + " ".join(str(q) for q in rz))
        lines.append(f"{sx_part} {sz_part}")
    return "\n".join(lines) + "\n"


# ==================== Independent Exact Python Engine 2 Provers ====================


def exact_enum_independent_py(
    check_masks: list[int],
    stab_masks: list[int],
    n: int,
) -> dict[str, Any]:
    """Independent exact Python quotient enumerator using REVERSED column-order RREF."""
    for s in stab_masks:
        for c in check_masks:
            if (s & c).bit_count() & 1:
                raise ValueError("independent enum: orthogonality violation")
    # Use reverse_cols=True so pivot basis is structurally distinct from Engine 1
    ker_basis = gf2_nullspace(check_masks, n, reverse_cols=True)
    dim_ker = len(ker_basis)
    if dim_ker < 1 or dim_ker > 20:
        raise ValueError(f"independent enum: dim_ker={dim_ker} out of range 1..20")
    stb_rref, stb_pivs = gf2_rref(stab_masks, n, reverse_cols=True)
    rank_stb = len(stb_rref)
    k_eff = dim_ker - rank_stb
    if k_eff <= 0:
        raise ValueError("independent enum: k_eff <= 0")

    aug_rows = list(stb_rref)
    aug_pivs = list(stb_pivs)
    l_basis: list[int] = []
    for vec in ker_basis:
        rem = vec
        for row, p in zip(aug_rows, aug_pivs):
            if (rem >> p) & 1:
                rem ^= row
        if rem != 0:
            l_basis.append(vec)
            msb = rem.bit_length() - 1
            aug_rows.append(rem)
            aug_pivs.append(msb)
    if len(l_basis) != k_eff:
        raise ValueError("independent enum: logical basis mismatch")

    sp_all = [0]
    for sr in stb_rref:
        sp_all.extend([x ^ sr for x in sp_all])

    min_w = n + 1
    min_cnt = 0
    best_vec = 0
    checked = 0
    cur = 0
    for g in range(1, 1 << k_eff):
        bit = (g & -g).bit_length() - 1
        cur ^= l_basis[bit]
        for sv in sp_all:
            v = cur ^ sv
            wt = v.bit_count()
            checked += 1
            if wt < min_w:
                min_w = wt
                min_cnt = 1
                best_vec = v
            elif wt == min_w:
                min_cnt += 1

    # From-scratch witness verification
    if best_vec == 0 or best_vec.bit_count() != min_w:
        raise ValueError("independent enum: witness weight failure")
    for c in check_masks:
        if (best_vec & c).bit_count() & 1:
            raise ValueError("independent enum: witness syndrome failure")
    if gf2_in_span(best_vec, stb_rref, stb_pivs):
        raise ValueError("independent enum: witness is trivial")

    witness = masks_to_rows([best_vec], n)[0]
    return {
        "prover": "exact_py_reverse_pivot_enum",
        "n": n,
        "dim_ker": dim_ker,
        "rank_stab": rank_stb,
        "k_eff": k_eff,
        "nontrivial_checked": checked,
        "min_weight": min_w,
        "min_weight_count": min_cnt,
        "witness": witness,
    }


def exact_pauli_mitm_independent_py(
    sx_masks: list[int],
    sz_masks: list[int],
    n: int,
    maxw: int,
) -> dict[str, Any]:
    """Independent exact Python meet-in-the-middle full Pauli prover (maxw <= 5, zero symmetry assumptions)."""
    if maxw < 1 or maxw > 5 or n < 1 or n > 60:
        raise ValueError(f"invalid pauli MITM params n={n}, maxw={maxw}")
    verify_stabilizer_commutation(sx_masks, sz_masks)
    m = len(sx_masks)
    symp_rows = [sx | (sz << n) for sx, sz in zip(sx_masks, sz_masks)]
    rref_s, pivs_s = gf2_rref(symp_rows, 2 * n, reverse_cols=True)
    rank_s = len(rref_s)
    k = n - rank_s

    syn_q: list[list[int]] = [[0, 0, 0, 0] for _ in range(n)]
    for q in range(n):
        sx_syn = 0
        sz_syn = 0
        qbit = 1 << q
        for i in range(m):
            if sz_masks[i] & qbit:
                sx_syn |= 1 << i
            if sx_masks[i] & qbit:
                sz_syn |= 1 << i
        syn_q[q][1] = sx_syn
        syn_q[q][2] = sz_syn
        syn_q[q][3] = sx_syn ^ sz_syn

    # Table of all weight 0..2 Paulis keyed by syndrome
    tab: dict[int, list[tuple[int, int, int, int]]] = {0: [(0, -1, 0, 0)]}
    for q1 in range(n):
        b1 = 1 << q1
        for p1 in (1, 2, 3):
            px1 = b1 if (p1 & 1) else 0
            pz1 = b1 if (p1 & 2) else 0
            s1 = syn_q[q1][p1]
            tab.setdefault(s1, []).append((1, q1, px1, pz1))
            if maxw >= 2:
                for q2 in range(q1 + 1, n):
                    b2 = 1 << q2
                    for p2 in (1, 2, 3):
                        px2 = px1 | (b2 if (p2 & 1) else 0)
                        pz2 = pz1 | (b2 if (p2 & 2) else 0)
                        s2 = s1 ^ syn_q[q2][p2]
                        tab.setdefault(s2, []).append((2, q2, px2, pz2))

    best_w = maxw + 1
    win_x = 0
    win_z = 0

    def _probe(syn_val: int, px_hi: int, pz_hi: int, wt_hi: int, min_q_hi: int) -> None:
        nonlocal best_w, win_x, win_z
        bucket = tab.get(syn_val)
        if not bucket:
            return
        for wt_lo, max_q_lo, px_lo, pz_lo in bucket:
            tot = wt_lo + wt_hi
            if tot < 1 or tot > maxw or tot >= best_w:
                continue
            if max_q_lo >= min_q_hi:
                continue
            cx = px_lo | px_hi
            cz = pz_lo | pz_hi
            if not gf2_in_span(cx | (cz << n), rref_s, pivs_s):
                best_w = tot
                win_x = cx
                win_z = cz

    # Weight 1..2
    _probe(0, 0, 0, 0, n)
    # Weight 3..5 via (w_lo <= 2) + (w_hi in 1..3) with max_q_lo < min_q_hi
    if maxw >= 3:
        for q1 in range(n):
            b1 = 1 << q1
            for p1 in (1, 2, 3):
                px1 = b1 if (p1 & 1) else 0
                pz1 = b1 if (p1 & 2) else 0
                s1 = syn_q[q1][p1]
                _probe(s1, px1, pz1, 1, q1)
                if maxw >= 4:
                    for q2 in range(q1 + 1, n):
                        b2 = 1 << q2
                        for p2 in (1, 2, 3):
                            px2 = px1 | (b2 if (p2 & 1) else 0)
                            pz2 = pz1 | (b2 if (p2 & 2) else 0)
                            s2 = s1 ^ syn_q[q2][p2]
                            _probe(s2, px2, pz2, 2, q1)
                            if maxw >= 5:
                                for q3 in range(q2 + 1, n):
                                    b3 = 1 << q3
                                    for p3 in (1, 2, 3):
                                        px3 = px2 | (b3 if (p3 & 1) else 0)
                                        pz3 = pz2 | (b3 if (p3 & 2) else 0)
                                        s3 = s2 ^ syn_q[q3][p3]
                                        _probe(s3, px3, pz3, 3, q1)

    checked_paulis = 0
    binom = 1
    p3 = 1
    for j in range(1, min(maxw, n) + 1):
        binom = (binom * (n - j + 1)) // j
        p3 *= 3
        checked_paulis += binom * p3

    found = best_w <= maxw
    if found:
        if (win_x | win_z).bit_count() != best_w:
            raise ValueError("independent pauli MITM: witness weight mismatch")
        for sx, sz in zip(sx_masks, sz_masks):
            if (((win_x & sz).bit_count() + (win_z & sx).bit_count()) & 1) != 0:
                raise ValueError("independent pauli MITM: witness does not commute")
        if gf2_in_span(win_x | (win_z << n), rref_s, pivs_s):
            raise ValueError("independent pauli MITM: witness is trivial")

    return {
        "prover": "exact_py_pauli_mitm",
        "n": n,
        "m": m,
        "rank_s": rank_s,
        "k": k,
        "maxw": maxw,
        "checked_paulis": checked_paulis,
        "found": found,
        "exact_d_pauli": best_w if found else -1,
        "proven_lb": best_w if found else (maxw + 1),
        "witness_X": masks_to_rows([win_x], n)[0] if found else [],
        "witness_Z": masks_to_rows([win_z], n)[0] if found else [],
    }


# ==================== Fail-Closed Witness & Prover Validators ====================


def verify_css_logical_witness(
    witness: list[int],
    check_masks: list[int],
    stab_masks: list[int],
    n: int,
    expected_w: int,
    label: str,
) -> None:
    if not isinstance(witness, list) or len(witness) != expected_w:
        raise ValueError(f"{label}: witness length mismatch (expected {expected_w})")
    prev = -1
    wmask = 0
    for q in witness:
        if not is_strict_int(q) or q < 0 or q >= n or q <= prev:
            raise ValueError(f"{label}: invalid or unsorted witness qubit {q!r}")
        prev = q
        wmask |= 1 << q
    for ci, cm in enumerate(check_masks):
        if (wmask & cm).bit_count() & 1:
            raise ValueError(f"{label}: witness violates check {ci}")
    rref_s, pivs_s = gf2_rref(stab_masks, n)
    if gf2_in_span(wmask, rref_s, pivs_s):
        raise ValueError(f"{label}: witness lies inside stabilizer rowspace")


def verify_pauli_logical_witness(
    wx: list[int],
    wz: list[int],
    sx_masks: list[int],
    sz_masks: list[int],
    n: int,
    expected_w: int,
    label: str,
) -> None:
    if not isinstance(wx, list) or not isinstance(wz, list):
        raise ValueError(f"{label}: witness_X/witness_Z must be lists")
    mx = 0
    prev = -1
    for q in wx:
        if not is_strict_int(q) or q < 0 or q >= n or q <= prev:
            raise ValueError(f"{label}: invalid witness_X qubit {q!r}")
        prev = q
        mx |= 1 << q
    mz = 0
    prev = -1
    for q in wz:
        if not is_strict_int(q) or q < 0 or q >= n or q <= prev:
            raise ValueError(f"{label}: invalid witness_Z qubit {q!r}")
        prev = q
        mz |= 1 << q
    if (mx | mz).bit_count() != expected_w:
        raise ValueError(f"{label}: Pauli witness weight != {expected_w}")
    for i, (sx, sz) in enumerate(zip(sx_masks, sz_masks)):
        if (((mx & sz).bit_count() + (mz & sx).bit_count()) & 1) != 0:
            raise ValueError(f"{label}: Pauli witness anticommutes with stabilizer {i}")
    symp_rows = [sx | (sz << n) for sx, sz in zip(sx_masks, sz_masks)]
    rref_s, pivs_s = gf2_rref(symp_rows, 2 * n)
    if gf2_in_span(mx | (mz << n), rref_s, pivs_s):
        raise ValueError(f"{label}: Pauli witness is trivial stabilizer")


def parse_exactb_word_line(line: str, expected_w: int, label: str) -> list[int]:
    m = _EXACTB_WORD_RE.match(line)
    if not m:
        raise ValueError(f"{label}: malformed exactB WORD line: {line!r}")
    wt = int(m.group(1))
    cols = [int(tok) for tok in m.group(2).split(" ")]
    if wt != expected_w or len(cols) != expected_w:
        raise ValueError(f"{label}: exactB WORD weight mismatch ({wt}, len={len(cols)}, expected={expected_w})")
    if cols != sorted(set(cols)):
        raise ValueError(f"{label}: exactB WORD columns not strictly sorted")
    return cols


def _verify_no_word_upto_w3(css_view: dict[str, Any], side: str, max_w: int, label: str) -> None:
    """Independent brute-force verification that no nontrivial CSS codeword of weight 1..max_w (max_w <= 3) exists."""
    n = css_view["n"]
    check_m = css_view["hx_masks"] if side == "Z" else css_view["hz_masks"]
    stab_m = css_view["hz_masks"] if side == "Z" else css_view["hx_masks"]
    rref_s, pivs_s = gf2_rref(stab_m, n)
    # Precompute per-qubit syndrome bitmask against check_m
    syn_q = [0] * n
    for ci, cm in enumerate(check_m):
        v = cm
        cbit = 1 << ci
        while v:
            lsb = v & -v
            syn_q[lsb.bit_length() - 1] |= cbit
            v ^= lsb
    for q1 in range(n):
        s1 = syn_q[q1]
        m1 = 1 << q1
        if s1 == 0 and not gf2_in_span(m1, rref_s, pivs_s):
            raise ValueError(f"{label}: found nontrivial weight-1 codeword at {q1}")
        if max_w >= 2:
            for q2 in range(q1 + 1, n):
                s2 = s1 ^ syn_q[q2]
                m2 = m1 | (1 << q2)
                if s2 == 0 and not gf2_in_span(m2, rref_s, pivs_s):
                    raise ValueError(f"{label}: found nontrivial weight-2 codeword at ({q1},{q2})")
                if max_w >= 3:
                    for q3 in range(q2 + 1, n):
                        if (s2 ^ syn_q[q3]) == 0 and not gf2_in_span(m2 | (1 << q3), rref_s, pivs_s):
                            raise ValueError(f"{label}: found nontrivial weight-3 codeword at ({q1},{q2},{q3})")


def validate_exactb_run(
    rec: dict[str, Any],
    *,
    css_view: dict[str, Any],
    code_id: str,
    target: str,
    side: str,
    expected_w: int,
    expected: str,
    parity: bool,
) -> None:
    req = {
        "code_id",
        "target",
        "side",
        "mode",
        "W",
        "expected",
        "found",
        "word",
        "conclusion",
        "result",
        "agrees",
    }
    label = f"{code_id}:{target}:exactB:{side}:W={expected_w}"
    check_exact_keys(rec, req, label)
    if (
        not strict_json_equal(rec["code_id"], code_id)
        or not strict_json_equal(rec["target"], target)
        or not strict_json_equal(rec["side"], side)
    ):
        raise ValueError(f"{label}: metadata mismatch")
    expected_mode = "translations" if len(css_view["gens"]) > 0 else "no_group"
    if not strict_json_equal(rec["mode"], expected_mode):
        raise ValueError(f"{label}: mode mismatch ({rec['mode']!r} != {expected_mode!r})")
    if not strict_json_equal(rec["W"], expected_w):
        raise ValueError(f"{label}: W mismatch")
    if (
        not strict_json_equal(rec["expected"], expected)
        or not strict_json_equal(rec["found"], expected)
        or rec["agrees"] is not True
    ):
        raise ValueError(f"{label}: expected/found/agrees mismatch")
    res_line = rec["result"]
    if not isinstance(res_line, str):
        raise ValueError(f"{label}: result must be string")
    m = _EXACTB_RESULT_RE.match(res_line)
    if not m:
        raise ValueError(f"{label}: malformed RESULT line: {res_line!r}")
    r_side, r_w_s, r_searched_s, r_found, r_nodes_s, r_gen_s, r_leaves_s, r_thr_s = m.groups()
    r_w = int(r_w_s)
    r_searched = int(r_searched_s)
    r_nodes = int(r_nodes_s)
    r_gen = int(r_gen_s)
    r_leaves = int(r_leaves_s)
    r_thr = int(r_thr_s)
    if r_side != side or r_w != expected_w or r_found != expected or r_thr != 1:
        raise ValueError(f"{label}: RESULT field mismatch ({res_line!r})")
    chk_rows = css_view["hx"] if side == "Z" else css_view["hz"]
    max_chk_w = max((len(row) for row in chk_rows), default=0)
    if r_gen > r_nodes * max_chk_w:
        raise ValueError(
            f"{label}: impossible generated={r_gen} > nodes*max_check_weight ({r_nodes}*{max_chk_w})"
        )
    concl = rec["conclusion"]
    if not isinstance(concl, str):
        raise ValueError(f"{label}: conclusion must be str")
    if expected == "none":
        parity_skip = parity and ((expected_w & 1) == 1)
        want_searched = (expected_w - 1) if parity_skip else expected_w
        if r_searched != want_searched:
            raise ValueError(f"{label}: searched={r_searched} != expected {want_searched}")
        allow_root_prune = (want_searched <= 2) or (want_searched == 3 and css_view["n"] <= 40)
        if not allow_root_prune:
            if r_nodes < 1 or r_gen < 1:
                raise ValueError(f"{label}: non-positive nodes/generated ({r_nodes}, {r_gen})")
        else:
            if r_nodes < 0 or r_gen < 0:
                raise ValueError(f"{label}: negative counters")
            _verify_no_word_upto_w3(css_view, side, want_searched, label)
        if r_leaves < 0 or r_leaves > r_nodes:
            raise ValueError(f"{label}: invalid leaves={r_leaves} for nodes={r_nodes}")
        if rec["word"] is not None:
            raise ValueError(f"{label}: negative exactB run must have word=None")
        want_concl = (
            f"CONCLUSION: no nontrivial {side}-logical of weight <= {expected_w}, d_{side} >= {expected_w + 1}"
            + (" (parity)" if parity_skip else "")
        )
        if concl != want_concl:
            raise ValueError(f"{label}: conclusion mismatch ({concl!r} != {want_concl!r})")
    else:
        if r_nodes < 1 or r_gen < 1:
            raise ValueError(f"{label}: positive exactB run requires positive nodes/generated")
        if r_searched != expected_w:
            raise ValueError(f"{label}: positive run searched={r_searched} != W={expected_w}")
        if r_leaves < 1 or r_leaves > r_nodes:
            raise ValueError(f"{label}: positive exactB run invalid leaves={r_leaves} for nodes={r_nodes}")
        if rec["word"] is None:
            raise ValueError(f"{label}: positive exactB run missing WORD support")
        check_m = css_view["hx_masks"] if side == "Z" else css_view["hz_masks"]
        stab_m = css_view["hz_masks"] if side == "Z" else css_view["hx_masks"]
        verify_css_logical_witness(rec["word"], check_m, stab_m, css_view["n"], expected_w, label)
        want_concl = f"CONCLUSION: d_{side} <= {expected_w}"
        if concl != want_concl:
            raise ValueError(f"{label}: conclusion mismatch ({concl!r} != {want_concl!r})")


def validate_engine1_css_run(
    run: dict[str, Any],
    *,
    css_view: dict[str, Any],
    input_sha256: str,
    c_sha256: str,
    label: str,
    sides: tuple[str, ...],
    expected_maxw: int,
) -> dict[str, Any]:
    req = {
        "engine",
        "mode",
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
    }
    for s in sides:
        req.add(f"sector_{s}")
    check_exact_keys(run, req, label)
    if not strict_json_equal(run["engine"], ENGINE1_NAME) or not strict_json_equal(run["mode"], "css"):
        raise ValueError(f"{label}: engine/mode mismatch")
    if not strict_json_equal(run["input_sha256"], input_sha256) or not strict_json_equal(run["c_source_sha256"], c_sha256):
        raise ValueError(f"{label}: sha256 mismatch")
    if not strict_json_equal(run["n"], css_view["n"]):
        raise ValueError(f"{label}: n mismatch")
    if not strict_json_equal(run["mx"], len(css_view["hx"])):
        raise ValueError(f"{label}: mx mismatch")
    if not strict_json_equal(run["mz"], len(css_view["hz"])):
        raise ValueError(f"{label}: mz mismatch")
    rx = gf2_rank(css_view["hx_masks"], css_view["n"])
    rz = gf2_rank(css_view["hz_masks"], css_view["n"])
    k_val = css_view["n"] - rx - rz
    if (
        not strict_json_equal(run["rank_x"], rx)
        or not strict_json_equal(run["rank_z"], rz)
        or not strict_json_equal(run["k"], k_val)
    ):
        raise ValueError(f"{label}: rank/k mismatch")
    if not is_strict_int(run["sym_mode"]) or run["sym_mode"] not in (0, 1):
        raise ValueError(f"{label}: invalid sym_mode")
    if not is_strict_int(run["threads"]) or run["threads"] < 1 or run["threads"] > 16:
        raise ValueError(f"{label}: invalid threads")
    if not is_strict_int(run["split_depth"]) or run["split_depth"] < 0 or run["split_depth"] > 10:
        raise ValueError(f"{label}: invalid split_depth")
    if not strict_json_equal(run["maxw"], expected_maxw):
        raise ValueError(f"{label}: maxw mismatch")
    if not strict_json_equal(run["max_rw_x"], max(len(r) for r in css_view["hx"])):
        raise ValueError(f"{label}: max_rw_x mismatch")
    if not strict_json_equal(run["max_rw_z"], max(len(r) for r in css_view["hz"])):
        raise ValueError(f"{label}: max_rw_z mismatch")
    if not strict_json_equal(run["automorphism_gens"], len(css_view["gens"])):
        raise ValueError(f"{label}: automorphism_gens mismatch")
    parent = list(range(css_view["n"]))
    for perm in css_view["gens"]:
        for i_q, j_q in enumerate(perm):
            ri = i_q
            while parent[ri] != ri:
                parent[ri] = parent[parent[ri]]
                ri = parent[ri]
            rj = j_q
            while parent[rj] != rj:
                parent[rj] = parent[parent[rj]]
                rj = parent[rj]
            if ri != rj:
                parent[ri] = rj
    roots = set()
    for i_q in range(css_view["n"]):
        ri = i_q
        while parent[ri] != ri:
            parent[ri] = parent[parent[ri]]
            ri = parent[ri]
        roots.add(ri)
    expected_orbits = len(roots)
    if not strict_json_equal(run["automorphism_orbits"], expected_orbits):
        raise ValueError(
            f"{label}: automorphism_orbits mismatch ({run['automorphism_orbits']!r} != {expected_orbits})"
        )

    exact_d: dict[str, int] = {}
    for s in sides:
        sec = run[f"sector_{s}"]
        check_m = css_view["hx_masks"] if s == "Z" else css_view["hz_masks"]
        stab_m = css_view["hz_masks"] if s == "Z" else css_view["hx_masks"]
        chk_rows = css_view["hx"] if s == "Z" else css_view["hz"]
        min_rw_chk = min((len(r) for r in chk_rows), default=0)
        parity_even = all_ones_in_rowspace(check_m, css_view["n"])
        s_req = {"side", "exact_d", "proven_lb", "complete", "total_nodes", "elapsed_ms", "witness", "levels"}
        check_exact_keys(sec, s_req, f"{label}:sector_{s}")
        if not strict_json_equal(sec["side"], s) or sec["complete"] is not True:
            raise ValueError(f"{label}:sector_{s}: incomplete or wrong side")
        ed = sec["exact_d"]
        lb = sec["proven_lb"]
        if not is_strict_int(ed) or not is_strict_int(lb) or ed < 1 or ed != lb or ed > expected_maxw:
            raise ValueError(f"{label}:sector_{s}: invalid exact_d={ed}, proven_lb={lb}")
        if not is_strict_int(sec["total_nodes"]) or sec["total_nodes"] < 1:
            raise ValueError(f"{label}:sector_{s}: invalid total_nodes")
        if not is_strict_int(sec["elapsed_ms"]) or sec["elapsed_ms"] < 0:
            raise ValueError(f"{label}:sector_{s}: invalid elapsed_ms")
        levels = sec["levels"]
        if not isinstance(levels, list) or not strict_json_equal(len(levels), ed):
            raise ValueError(f"{label}:sector_{s}: levels length mismatch (expected consecutive 1..{ed})")
        node_sum = 0
        for idx, lg in enumerate(levels):
            check_exact_keys(lg, {"w", "tasks", "tasks_done", "nodes", "found", "elapsed_ms"}, f"{label}:L{idx}")
            for fld in ("w", "tasks", "tasks_done", "nodes", "elapsed_ms"):
                if not is_strict_int(lg[fld]) or lg[fld] < 0:
                    raise ValueError(f"{label}:L{idx}: invalid {fld}")
            if not strict_json_equal(lg["w"], idx + 1):
                raise ValueError(f"{label}:L{idx}: non-consecutive level weight w={lg['w']!r} (expected {idx + 1})")
            if lg["tasks_done"] > lg["tasks"]:
                raise ValueError(f"{label}:L{idx}: tasks_done={lg['tasks_done']} > tasks={lg['tasks']}")
            if not isinstance(lg["found"], bool):
                raise ValueError(f"{label}:L{idx}: found must be bool")
            if strict_json_equal(lg["nodes"], 0):
                can_zero = (
                    (lg["found"] is False)
                    and strict_json_equal(lg["tasks"], 0)
                    and strict_json_equal(lg["tasks_done"], 0)
                    and (
                        (parity_even and ((lg["w"] & 1) == 1))
                        or (lg["w"] <= 2 and min_rw_chk <= 2)
                    )
                )
                if not can_zero:
                    raise ValueError(f"{label}:L{idx}: non-positive nodes={lg['nodes']}")
                if lg["w"] <= 2 and min_rw_chk <= 2:
                    _verify_no_word_upto_w3(css_view, s, lg["w"], f"{label}:L{idx}")
            if idx < len(levels) - 1:
                if lg["found"] is not False or not strict_json_equal(lg["tasks_done"], lg["tasks"]):
                    raise ValueError(f"{label}:L{idx}: intermediate level incomplete or unexpectedly found")
            else:
                if lg["found"] is not True or not strict_json_equal(lg["w"], ed):
                    raise ValueError(f"{label}:L{idx}: final level weight/found mismatch")
            node_sum += lg["nodes"]
        if not strict_json_equal(node_sum, sec["total_nodes"]):
            raise ValueError(f"{label}:sector_{s}: total_nodes != sum(level.nodes)")
        verify_css_logical_witness(sec["witness"], check_m, stab_m, css_view["n"], ed, f"{label}:sector_{s}")
        exact_d[s] = ed
    return {"run": run, "exact_d": exact_d}


def validate_engine1_enum_run(
    run: dict[str, Any],
    *,
    sector: dict[str, Any],
    input_sha256: str,
    c_sha256: str,
    label: str,
) -> dict[str, Any]:
    req = {
        "engine",
        "mode",
        "n",
        "m_check",
        "m_stab",
        "rank_check",
        "rank_stab",
        "dim_ker",
        "k_eff",
        "nontrivial_checked",
        "min_weight",
        "min_weight_count",
        "elapsed_ms",
        "input_sha256",
        "c_source_sha256",
        "witness",
    }
    check_exact_keys(run, req, label)
    if not strict_json_equal(run["engine"], ENGINE1_NAME) or not strict_json_equal(run["mode"], "enum"):
        raise ValueError(f"{label}: engine/mode mismatch")
    if not strict_json_equal(run["input_sha256"], input_sha256) or not strict_json_equal(run["c_source_sha256"], c_sha256):
        raise ValueError(f"{label}: sha256 mismatch")
    for k_name, exp_v in (
        ("n", sector["n"]),
        ("m_check", len(sector["hx"])),
        ("m_stab", len(sector["hz"])),
        ("rank_check", sector["rank_check"]),
        ("rank_stab", sector["rank_stab"]),
        ("dim_ker", sector["dim_ker"]),
        ("k_eff", sector["k_eff"]),
    ):
        if not strict_json_equal(run[k_name], exp_v):
            raise ValueError(f"{label}: {k_name} mismatch ({run[k_name]!r} != {exp_v})")
    exp_checked = ((1 << sector["k_eff"]) - 1) * (1 << sector["rank_stab"])
    if not strict_json_equal(run["nontrivial_checked"], exp_checked):
        raise ValueError(f"{label}: nontrivial_checked mismatch")
    mw = run["min_weight"]
    mc = run["min_weight_count"]
    if not is_strict_int(mw) or mw < 1 or mw > sector["n"]:
        raise ValueError(f"{label}: invalid min_weight")
    if not is_strict_int(mc) or mc < 1 or mc > exp_checked:
        raise ValueError(f"{label}: invalid min_weight_count")
    if not is_strict_int(run["elapsed_ms"]) or run["elapsed_ms"] < 0:
        raise ValueError(f"{label}: invalid elapsed_ms")
    verify_css_logical_witness(
        run["witness"], sector["hx_masks"], sector["hz_masks"], sector["n"], mw, label
    )
    return run


def validate_engine1_pauli_run(
    run: dict[str, Any],
    *,
    code: dict[str, Any],
    input_sha256: str,
    c_sha256: str,
    expected_maxw: int,
    expected_found: bool,
    expected_d: int,
    label: str,
) -> dict[str, Any]:
    req = {
        "engine",
        "mode",
        "n",
        "m",
        "rank_s",
        "k",
        "maxw",
        "checked_paulis",
        "found",
        "exact_d_pauli",
        "proven_lb",
        "elapsed_ms",
        "input_sha256",
        "c_source_sha256",
        "witness_X",
        "witness_Z",
    }
    check_exact_keys(run, req, label)
    if not strict_json_equal(run["engine"], ENGINE1_NAME) or not strict_json_equal(run["mode"], "pauli"):
        raise ValueError(f"{label}: engine/mode mismatch")
    if not strict_json_equal(run["input_sha256"], input_sha256) or not strict_json_equal(run["c_source_sha256"], c_sha256):
        raise ValueError(f"{label}: sha256 mismatch")
    for k_name, exp_v in (
        ("n", code["n"]),
        ("m", code["m_stabs"]),
        ("rank_s", code["rank_s"]),
        ("k", code["k"]),
        ("maxw", expected_maxw),
    ):
        if not strict_json_equal(run[k_name], exp_v):
            raise ValueError(f"{label}: {k_name} mismatch")
    exp_checked = 0
    binom = 1
    p3 = 1
    for j in range(1, min(expected_maxw, code["n"]) + 1):
        binom = (binom * (code["n"] - j + 1)) // j
        p3 *= 3
        exp_checked += binom * p3
    if not strict_json_equal(run["checked_paulis"], exp_checked):
        raise ValueError(f"{label}: checked_paulis mismatch")
    if not is_strict_int(run["elapsed_ms"]) or run["elapsed_ms"] < 0:
        raise ValueError(f"{label}: invalid elapsed_ms")
    if run["found"] is not expected_found:
        raise ValueError(f"{label}: found mismatch")
    if expected_found:
        if not strict_json_equal(run["exact_d_pauli"], expected_d):
            raise ValueError(f"{label}: exact_d_pauli mismatch")
        if not strict_json_equal(run["proven_lb"], expected_d):
            raise ValueError(f"{label}: proven_lb mismatch")
        verify_pauli_logical_witness(
            run["witness_X"], run["witness_Z"], code["sx_masks"], code["sz_masks"], code["n"], expected_d, label
        )
    else:
        if not strict_json_equal(run["exact_d_pauli"], -1):
            raise ValueError(f"{label}: negative run must have exact_d_pauli=-1")
        if not strict_json_equal(run["proven_lb"], expected_maxw + 1):
            raise ValueError(f"{label}: negative run proven_lb mismatch")
        if not strict_json_equal(run["witness_X"], []) or not strict_json_equal(run["witness_Z"], []):
            raise ValueError(f"{label}: negative run must have empty witnesses")
    return run
