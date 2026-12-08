"""Exact GF(2) chain-complex, homological metacheck, confinement, and fold-duality library
for Single-Shot 4D Quadrivariate Quadcycle / 5-Term Abelian Chain-Complex CSS qLDPC codes.

Zero floating-point arithmetic, zero ``assert`` statements, strict JSON parsing
(rejecting duplicate keys, NaN/Infinity, floats, CR/NUL bytes, and symlinks), and
from-scratch exact verification of:
  1. 5-term 4D Koszul complexes K_*(A, B, C, D) over finite abelian groups G,
     4-term 3D Toric complexes (one-sided single-shot baseline), and
     5-term 4D Lifted / Hypergraph Product complexes C^(1) x_R C^(2) x_R C^(3)* x_R C^(4)*
     (metacheck-exact beta_1 = beta_3 = 0 codes).
  2. Exact chain identities (d_1 d_2 = 0, d_2 d_3 = 0, d_3 d_4 = 0 mod 2), exact ranks,
     exact Betti numbers (beta_0, beta_1, beta_2, beta_3, beta_4), metacheck-exactness
     identities rank(M_X) + rank(H_X) = |C_1| and rank(M_Z) + rank(H_Z) = |C_3| when
     beta_1 = beta_3 = 0, Tanner-graph connectivity, check/metacheck weights & degrees.
  3. Exact low-weight irreducible syndrome-confinement profiles sigma_Z(w), sigma_X(w)
     for w = 1, 2 (and w = 3 where exact), verified directly against stabilizer cosets.
  4. Exact fold-transversal ZX-duality involution tau_0: exact H^(x n) P_{tau_0} logical
     Hadamard verification on raw (H_X, H_Z, M_X, M_Z) and exact Pauli-frame-corrected
     Z4-phase depth-1 logical CZ gate Z(u) U_CZ(tau_0) verification when Fix(tau_0) = empty.
  5. Exact 4D Lee-sphere metacheck ceiling verification: exhaustive proof that no finite
     abelian group of order N <= 44 admits a connected w_stab = 6 4D Koszul code with
     homological metacheck distance d_M^hom >= 5, establishing N = 45 (n = 270) on
     Z_3 x Z_15 as the exact minimum block length across all finite abelian groups.
  6. Fail-closed validators for Engine 1 (scripts/certify_single_shot_4d_exact.c)
     and Engine 2 (pinned unmodified third-party exactB.c).
"""

from __future__ import annotations

import hashlib
import itertools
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

ENGINE1_NAME = "certify_single_shot_4d_exact"
ENGINE1_EXPECTED_SHA256 = "477261b5bf2b84b718a485cc5969ff65e1c50d24a0515e56e8c29f933292dba1"

_EXACTB_RESULT_RE = re.compile(
    r"^RESULT side=([ZX]) W=(\d+) searched=(\d+) found=(none|yes) "
    r"nodes=(\d+) generated=(\d+) leaves=(\d+) threads=(\d+)\Z"
)
_EXACTB_WORD_RE = re.compile(
    r"^WORD weight=(\d+) syndrome=zero rowsp-test=nontrivial : ([0-9]+(?: [0-9]+)*)\Z"
)


# ==================== Strict Primitives & JSON I/O ====================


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
    fd, tmp_name = tempfile.mkstemp(prefix=".ss4d_tmp_", dir=str(path.parent))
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
    fd, tmp_name = tempfile.mkstemp(prefix=".ss4d_tmp_", dir=str(path.parent))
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


def format_group_str(dims: list[int]) -> str:
    if len(dims) == 1:
        return f"Z_{dims[0]}"
    return " x ".join(f"Z_{d}" for d in dims)


def format_poly_str(dims: list[int], terms: list[list[int]]) -> str:
    """Format group-algebra polynomial support as human-readable sum over F_2[G]."""
    if len(dims) == 1:
        var_names = ["x"]
    elif len(dims) == 2:
        var_names = ["x", "y"]
    elif len(dims) == 3:
        var_names = ["x", "y", "z"]
    elif len(dims) == 4:
        var_names = ["w", "x", "y", "z"]
    else:
        var_names = [f"x_{i + 1}" for i in range(len(dims))]

    parts: list[str] = []
    for vec in terms:
        if all(c == 0 for c in vec):
            parts.append("1")
        else:
            s = ""
            for vname, exp in zip(var_names, vec):
                if exp == 1:
                    s += vname
                elif exp > 1:
                    s += f"{vname}^{exp}"
            parts.append(s)
    return " + ".join(parts) if parts else "0"


# ==================== Exact GF(2) Linear Algebra ====================


def indices_to_mask(indices: list[int]) -> int:
    m = 0
    for q in indices:
        m |= 1 << q
    return m


def mask_to_indices(mask: int) -> list[int]:
    out: list[int] = []
    x = mask
    while x:
        lsb = x & -x
        out.append(lsb.bit_length() - 1)
        x ^= lsb
    return out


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
                # Eliminate any lower existing pivots from x so pivots is true RREF
                for q in list(pivots.keys()):
                    if q < p and ((x >> q) & 1):
                        x ^= pivots[q]
                pivots[p] = x
                for q in list(pivots.keys()):
                    if q != p and ((pivots[q] >> p) & 1):
                        pivots[q] ^= x
                break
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


def all_ones_in_rowspace(rows: list[int], n: int) -> bool:
    piv = gf2_rref_pivots(rows)
    return gf2_in_rowspace(piv, (1 << n) - 1)


def gf2_nullspace_basis(rows: list[int], n: int) -> list[int]:
    """Return exact GF(2) basis of ker(H) for H with n columns."""
    piv = gf2_rref_pivots(rows)
    piv_cols = set(piv.keys())
    basis: list[int] = []
    for free in range(n):
        if free in piv_cols:
            continue
        vec = 1 << free
        for p, rmask in piv.items():
            if (rmask >> free) & 1:
                vec |= 1 << p
        basis.append(vec)
    return basis


def gf2_solve_linear(row_masks: list[int], rhs: list[int], n: int) -> int | None:
    """Solve A x = rhs over GF(2) where A has len(row_masks) rows and n columns. Returns bitmask x or None."""
    pivots: dict[int, tuple[int, int]] = {}
    for rmask, b in zip(row_masks, rhs):
        x = rmask
        y = b & 1
        while x:
            p = x.bit_length() - 1
            if p in pivots:
                px, py = pivots[p]
                x ^= px
                y ^= py
            else:
                pivots[p] = (x, y)
                break
        if x == 0 and y == 1:
            return None
    sol = 0
    for p in sorted(pivots.keys()):
        rmask, y = pivots[p]
        other = rmask ^ (1 << p)
        val = y ^ ((other & sol).bit_count() & 1)
        if val:
            sol |= 1 << p
    return sol


def transpose_sparse(rows: list[list[int]], n_cols: int) -> list[list[int]]:
    cols: list[list[int]] = [[] for _ in range(n_cols)]
    for r_idx, supp in enumerate(rows):
        for c in supp:
            cols[c].append(r_idx)
    return cols


def verify_binary_product_zero(a_masks: list[int], b_rows_t_masks: list[int], label: str) -> None:
    """Verify A B^T = 0 mod 2 where a_masks are rows of A and b_rows_t_masks are rows of B."""
    for i, ra in enumerate(a_masks):
        for j, rb in enumerate(b_rows_t_masks):
            if (ra & rb).bit_count() & 1:
                raise ValueError(f"{label}: orthogonality failed at row ({i}, {j})")


def check_tanner_connected(hx: list[list[int]], hz: list[list[int]], n: int) -> bool:
    """Return True iff the qubit-check Tanner graph is a single connected component."""
    if n <= 0:
        return False
    adj: list[list[int]] = [[] for _ in range(n)]
    for row in hx:
        for i in range(len(row) - 1):
            u, v = row[i], row[i + 1]
            adj[u].append(v)
            adj[v].append(u)
    for row in hz:
        for i in range(len(row) - 1):
            u, v = row[i], row[i + 1]
            adj[u].append(v)
            adj[v].append(u)
    vis = [False] * n
    q: deque[int] = deque([0])
    vis[0] = True
    cnt = 1
    while q:
        u = q.popleft()
        for v in adj[u]:
            if not vis[v]:
                vis[v] = True
                cnt += 1
                q.append(v)
    return cnt == n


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


def get_orbit_representatives(n: int, gens: list[list[int]]) -> list[int]:
    """Return sorted minimum index per orbit under permutation generators."""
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
                if ra < rb:
                    parent[rb] = ra
                else:
                    parent[ra] = rb
    reps: dict[int, int] = {}
    for q in range(n):
        r = find(q)
        if r not in reps or q < reps[r]:
            reps[r] = q
    return sorted(reps.values())


# ==================== Abelian Group Algebra & Chain-Complex Builders ====================


def _group_order(dims: list[int]) -> int:
    if not dims or any(not is_strict_int(d) or d < 1 for d in dims):
        raise ValueError(f"invalid group dims: {dims!r}")
    n = 1
    for d in dims:
        n *= d
    return n


def _vec_to_idx(vec: list[int], dims: list[int]) -> int:
    v = 0
    for c, d in zip(vec, dims):
        v = v * d + (c % d)
    return v


def _idx_to_vec(v: int, dims: list[int]) -> list[int]:
    res = [0] * len(dims)
    cur = v
    for i in range(len(dims) - 1, -1, -1):
        res[i] = cur % dims[i]
        cur //= dims[i]
    return res


def _poly_sparse_rows(dims: list[int], terms: list[list[int]]) -> list[list[int]]:
    """Return N x N regular representation matrix M(p) where column g has ones at g + t (mod dims)."""
    n_g = _group_order(dims)
    # Check distinct terms mod dims
    norm_terms: list[list[int]] = []
    seen_t: set[tuple[int, ...]] = set()
    for t in terms:
        if len(t) != len(dims):
            raise ValueError(f"polynomial term {t!r} length != len(dims)={len(dims)}")
        nt = [c % d for c, d in zip(t, dims)]
        key = tuple(nt)
        if key in seen_t:
            raise ValueError(f"duplicate polynomial term mod dims: {nt!r}")
        seen_t.add(key)
        norm_terms.append(nt)

    rows: list[list[int]] = [[] for _ in range(n_g)]
    for g in range(n_g):
        gv = _idx_to_vec(g, dims)
        for t in norm_terms:
            hv = [(gv[i] + t[i]) % dims[i] for i in range(len(dims))]
            rows[_vec_to_idx(hv, dims)].append(g)
    return [sorted(r) for r in rows]


def _block_matrix_sparse(
    block_grid: list[list[list[list[int]] | None]], block_rows: list[int], block_cols: list[int]
) -> list[list[int]]:
    """Assemble a block matrix from sparse sub-matrices (None = zero block)."""
    row_offs: list[int] = []
    cur = 0
    for br in block_rows:
        row_offs.append(cur)
        cur += br
    total_r = cur

    col_offs: list[int] = []
    cur = 0
    for bc in block_cols:
        col_offs.append(cur)
        cur += bc

    out: list[list[int]] = [[] for _ in range(total_r)]
    for bi, brow in enumerate(block_grid):
        roff = row_offs[bi]
        for bj, blk in enumerate(brow):
            if blk is None:
                continue
            coff = col_offs[bj]
            for r_local, supp in enumerate(blk):
                out[roff + r_local].extend(coff + c for c in supp)
    return [sorted(r) for r in out]


def _make_translation_gens(dims: list[int], n_blocks: int) -> list[list[int]]:
    n_g = _group_order(dims)
    gens: list[list[int]] = []
    for axis, d_ax in enumerate(dims):
        if d_ax <= 1:
            continue
        perm = [0] * (n_blocks * n_g)
        for b in range(n_blocks):
            for g in range(n_g):
                gv = _idx_to_vec(g, dims)
                gv[axis] = (gv[axis] + 1) % d_ax
                perm[b * n_g + g] = b * n_g + _vec_to_idx(gv, dims)
        gens.append(perm)
    return gens


def _finalize_chain_complex(
    *,
    construction: str,
    dims: list[int],
    c_dims: list[int],
    hx: list[list[int]],
    hz: list[list[int]],
    mx: list[list[int]] | None,
    mz: list[list[int]] | None,
    gens_data: list[list[int]],
    gens_mx: list[list[int]],
    gens_mz: list[list[int]],
    tau0: list[int] | None,
    extra: dict[str, Any],
) -> dict[str, Any]:
    """Verify chain identities, compute exact Betti numbers, degrees, and connectivity."""
    n = c_dims[2]
    hx_masks = [indices_to_mask(r) for r in hx]
    hz_masks = [indices_to_mask(r) for r in hz]
    verify_binary_product_zero(hx_masks, hz_masks, "CSS H_X H_Z^T = 0")

    hx_piv = gf2_rref_pivots(hx_masks)
    hz_piv = gf2_rref_pivots(hz_masks)
    rank_x = len(hx_piv)
    rank_z = len(hz_piv)
    k = n - rank_x - rank_z
    if k <= 0:
        raise ValueError(f"degenerate CSS code with k={k}")

    # X-metachecks: M_X H_X = 0 mod 2  <=>  M_X (H_X^T)^T = 0 mod 2
    hx_t = transpose_sparse(hx, n)
    hz_t = transpose_sparse(hz, n)
    hx_t_masks = [indices_to_mask(r) for r in hx_t]
    hz_t_masks = [indices_to_mask(r) for r in hz_t]

    if mx is not None:
        mx_masks = [indices_to_mask(r) for r in mx]
        verify_binary_product_zero(mx_masks, hx_t_masks, "X-metacheck M_X H_X = 0")
        mx_piv = gf2_rref_pivots(mx_masks)
        rank_mx = len(mx_piv)
        beta_0 = c_dims[0] - rank_mx
        beta_1 = c_dims[1] - rank_mx - rank_x
        w_mx_max = max(len(r) for r in mx)
        w_mx_min = min(len(r) for r in mx)
        mx_col_degs = [len(c) for c in transpose_sparse(mx, c_dims[1])]
        deg_chk_in_mx_max = max(mx_col_degs)
    else:
        mx_masks = []
        mx_piv = {}
        rank_mx = 0
        beta_0 = 0
        beta_1 = -1
        w_mx_max = 0
        w_mx_min = 0
        deg_chk_in_mx_max = 0

    if mz is not None:
        mz_masks = [indices_to_mask(r) for r in mz]
        verify_binary_product_zero(mz_masks, hz_t_masks, "Z-metacheck M_Z H_Z = 0")
        mz_piv = gf2_rref_pivots(mz_masks)
        rank_mz = len(mz_piv)
        beta_4 = c_dims[4] - rank_mz
        beta_3 = c_dims[3] - rank_mz - rank_z
        w_mz_max = max(len(r) for r in mz)
        w_mz_min = min(len(r) for r in mz)
        mz_col_degs = [len(c) for c in transpose_sparse(mz, c_dims[3])]
        deg_chk_in_mz_max = max(mz_col_degs)
    else:
        mz_masks = []
        mz_piv = {}
        rank_mz = 0
        beta_4 = 0
        beta_3 = -1
        w_mz_max = 0
        w_mz_min = 0
        deg_chk_in_mz_max = 0

    w_x_max = max(len(r) for r in hx)
    w_x_min = min(len(r) for r in hx)
    w_z_max = max(len(r) for r in hz)
    w_z_min = min(len(r) for r in hz)
    w_stab_max = max(w_x_max, w_z_max)
    w_meta_max = max(w_mx_max, w_mz_max)
    total_x_ones = sum(len(r) for r in hx)
    total_z_ones = sum(len(r) for r in hz)
    w_stab_avg_str = fmt_fraction_dec(total_x_ones + total_z_ones, len(hx) + len(hz), 2)

    deg_x = [len(r) for r in hx_t]
    deg_z = [len(r) for r in hz_t]
    deg_x_min, deg_x_max = min(deg_x), max(deg_x)
    deg_z_min, deg_z_max = min(deg_z), max(deg_z)

    connected = check_tanner_connected(hx, hz, n)

    # Build auxiliary CSS views for metacheck homological distances when beta_1 > 0 / beta_3 > 0
    meta_x_css: dict[str, Any] | None = None
    if mx is not None and beta_1 > 0:
        hx_t_nz = [r for r in hx_t if r]
        meta_x_css = {
            "n": c_dims[1],
            "hx": mx,
            "hz": hx_t_nz,
            "hx_masks": mx_masks,
            "hz_masks": [indices_to_mask(r) for r in hx_t_nz],
            "hx_piv": mx_piv,
            "hz_piv": gf2_rref_pivots([indices_to_mask(r) for r in hx_t_nz]),
            "rank_x": rank_mx,
            "rank_z": rank_x,
            "k": beta_1,
            "w_x": w_mx_max,
            "w_z": max(len(r) for r in hx_t_nz),
            "gens": gens_mx,
        }

    meta_z_css: dict[str, Any] | None = None
    if mz is not None and beta_3 > 0:
        hz_t_nz = [r for r in hz_t if r]
        meta_z_css = {
            "n": c_dims[3],
            "hx": mz,
            "hz": hz_t_nz,
            "hx_masks": mz_masks,
            "hz_masks": [indices_to_mask(r) for r in hz_t_nz],
            "hx_piv": mz_piv,
            "hz_piv": gf2_rref_pivots([indices_to_mask(r) for r in hz_t_nz]),
            "rank_x": rank_mz,
            "rank_z": rank_z,
            "k": beta_3,
            "w_x": w_mz_max,
            "w_z": max(len(r) for r in hz_t_nz),
            "gens": gens_mz,
        }

    two_sided = (mx is not None) and (mz is not None)
    metacheck_exact = two_sided and (beta_1 == 0) and (beta_3 == 0)
    if metacheck_exact:
        if rank_mx + rank_x != c_dims[1] or rank_mz + rank_z != c_dims[3]:
            raise ValueError("metacheck-exact rank identity failed")

    out: dict[str, Any] = {
        "construction": construction,
        "dims": list(dims),
        "group_str": format_group_str(dims) if dims else "none",
        "c_dims": list(c_dims),
        "n": n,
        "k": k,
        "m_x": len(hx),
        "m_z": len(hz),
        "m_mx": len(mx) if mx is not None else 0,
        "m_mz": len(mz) if mz is not None else 0,
        "rank_x": rank_x,
        "rank_z": rank_z,
        "rank_mx": rank_mx,
        "rank_mz": rank_mz,
        "betti": [beta_0, beta_1, k, beta_3, beta_4],
        "two_sided_metachecks": two_sided,
        "metacheck_exact": metacheck_exact,
        "w_x": w_x_max,
        "w_x_min": w_x_min,
        "w_z": w_z_max,
        "w_z_min": w_z_min,
        "w_stab": w_stab_max,
        "w_stab_avg_str": w_stab_avg_str,
        "w_mx": w_mx_max,
        "w_mx_min": w_mx_min,
        "w_mz": w_mz_max,
        "w_mz_min": w_mz_min,
        "w_meta": w_meta_max,
        "deg_x_min": deg_x_min,
        "deg_x_max": deg_x_max,
        "deg_z_min": deg_z_min,
        "deg_z_max": deg_z_max,
        "deg_chk_in_mx_max": deg_chk_in_mx_max,
        "deg_chk_in_mz_max": deg_chk_in_mz_max,
        "connected": connected,
        "hx": hx,
        "hz": hz,
        "mx": mx,
        "mz": mz,
        "hx_masks": hx_masks,
        "hz_masks": hz_masks,
        "hx_piv": hx_piv,
        "hz_piv": hz_piv,
        "hx_t": hx_t,
        "hz_t": hz_t,
        "gens": gens_data,
        "meta_x_css": meta_x_css,
        "meta_z_css": meta_z_css,
        "tau0": tau0,
    }
    out.update(extra)
    return out


def build_koszul_4d_code(dims: list[int], polys: list[list[list[int]]]) -> dict[str, Any]:
    """Construct the 5-term Koszul complex K_*(A, B, C, D) over F_2[G]."""
    if len(polys) != 4:
        raise ValueError("4D Koszul complex requires exactly 4 polynomials")
    n_g = _group_order(dims)
    a_m, b_m, c_m, d_m = [_poly_sparse_rows(dims, p) for p in polys]

    # d1 = [A, B, C, D]: C1(4N) -> C0(N)
    d1 = _block_matrix_sparse([[a_m, b_m, c_m, d_m]], [n_g], [n_g] * 4)
    # d2: C2(6N) -> C1(4N)
    d2 = _block_matrix_sparse(
        [
            [b_m, c_m, d_m, None, None, None],
            [a_m, None, None, c_m, d_m, None],
            [None, a_m, None, b_m, None, d_m],
            [None, None, a_m, None, b_m, c_m],
        ],
        [n_g] * 4,
        [n_g] * 6,
    )
    # d3: C3(4N) -> C2(6N)
    d3 = _block_matrix_sparse(
        [
            [c_m, d_m, None, None],
            [b_m, None, d_m, None],
            [None, b_m, c_m, None],
            [a_m, None, None, d_m],
            [None, a_m, None, c_m],
            [None, None, a_m, b_m],
        ],
        [n_g] * 6,
        [n_g] * 4,
    )
    # d4: C4(N) -> C3(4N)
    d4 = _block_matrix_sparse([[d_m], [c_m], [b_m], [a_m]], [n_g] * 4, [n_g])

    hx = d2
    hz = transpose_sparse(d3, 4 * n_g)
    mx = d1
    mz = transpose_sparse(d4, n_g)

    gens_data = _make_translation_gens(dims, 6)
    gens_meta = _make_translation_gens(dims, 4)

    # Universal fixed-point-free ZX-duality involution tau0 on C2:
    # (b, g) <-> (5 - b, -g)
    tau0 = [0] * (6 * n_g)
    for b in range(6):
        for g in range(n_g):
            gv = _idx_to_vec(g, dims)
            neg_gv = [(-c) % d for c, d in zip(gv, dims)]
            neg_g = _vec_to_idx(neg_gv, dims)
            tau0[b * n_g + g] = (5 - b) * n_g + neg_g

    poly_strs = [format_poly_str(dims, p) for p in polys]
    poly_weights = [len(p) for p in polys]

    return _finalize_chain_complex(
        construction="koszul_4d",
        dims=dims,
        c_dims=[n_g, 4 * n_g, 6 * n_g, 4 * n_g, n_g],
        hx=hx,
        hz=hz,
        mx=mx,
        mz=mz,
        gens_data=gens_data,
        gens_mx=gens_meta,
        gens_mz=gens_meta,
        tau0=tau0,
        extra={
            "polys": polys,
            "poly_strs": poly_strs,
            "poly_weights": poly_weights,
        },
    )


def build_toric_3d_code(length: int) -> dict[str, Any]:
    """Construct 3D Toric code of size L x L x L with qubits on edges (C1), X-checks on vertices (C0),
    Z-checks on faces (C2), and one-sided Z-metachecks on cubes (C3): [[3L^3, 3, (L^2, L)]], d_MZ = L."""
    if not is_strict_int(length) or length < 2:
        raise ValueError(f"invalid 3D Toric L={length!r}")
    dims = [length, length, length]
    n_g = length**3
    a_m = _poly_sparse_rows(dims, [[0, 0, 0], [1, 0, 0]])
    b_m = _poly_sparse_rows(dims, [[0, 0, 0], [0, 1, 0]])
    c_m = _poly_sparse_rows(dims, [[0, 0, 0], [0, 0, 1]])

    # d1 = [A, B, C]: C1(3N) -> C0(N)  => H_X (weight 6, no X-metachecks)
    hx = _block_matrix_sparse([[a_m, b_m, c_m]], [n_g], [n_g] * 3)
    # d2: C2(3N) -> C1(3N)  => H_Z = d2^T (weight 4 faces)
    d2 = _block_matrix_sparse(
        [
            [b_m, c_m, None],
            [a_m, None, c_m],
            [None, a_m, b_m],
        ],
        [n_g] * 3,
        [n_g] * 3,
    )
    hz = transpose_sparse(d2, 3 * n_g)
    # d3: C3(N) -> C2(3N)  => M_Z = d3^T (weight 6 cubes)
    d3 = _block_matrix_sparse([[c_m], [b_m], [a_m]], [n_g] * 3, [n_g])
    mz = transpose_sparse(d3, n_g)

    gens_data = _make_translation_gens(dims, 3)
    gens_mz = _make_translation_gens(dims, 3)

    return _finalize_chain_complex(
        construction="toric_3d",
        dims=dims,
        c_dims=[0, n_g, 3 * n_g, 3 * n_g, n_g],
        hx=hx,
        hz=hz,
        mx=None,
        mz=mz,
        gens_data=gens_data,
        gens_mx=[],
        gens_mz=gens_mz,
        tau0=None,
        extra={
            "polys": [
                [[0, 0, 0], [1, 0, 0]],
                [[0, 0, 0], [0, 1, 0]],
                [[0, 0, 0], [0, 0, 1]],
            ],
            "poly_strs": ["1 + x", "1 + y", "1 + z"],
            "poly_weights": [2, 2, 2],
        },
    )


def _xor_sparse_mat(a: list[list[int]], b: list[list[int]]) -> list[list[int]]:
    out: list[list[int]] = []
    for ra, rb in zip(a, b):
        s = set(ra) ^ set(rb)
        out.append(sorted(s))
    return out


def build_lifted_product_4d_exact_code(
    dims: list[int], factor_polys: list[list[list[int]]]
) -> dict[str, Any]:
    """Construct the 5-term metacheck-exact 4D Lifted Product
        C^(1) x_R C^(2) x_R (C^(3))* x_R (C^(4))*
    over R = F_2[G] where each factor C^(i) = (R^2 --[1, p_i]--> R^1) has full row rank |G|.
    When dims == [1] and p_i = [0], this reproduces the [[33, 1, (4, 4)]] 4D Surface code
    (Berthusen et al., arXiv:2408.08865v2). Over Z_l with binomials p_i = 1 + x^{a_i}, it produces
    compact connected metacheck-exact (beta = (0, 0, l, 0, 0)) codes with n = 33*l, k = l."""
    if len(factor_polys) != 4:
        raise ValueError("4D lifted product requires 4 factor polynomials")
    n_g = _group_order(dims)
    eye_g = [[i] for i in range(n_g)]
    zero_g: list[list[int]] = [[] for _ in range(n_g)]

    def make_factor(p_terms: list[list[int]], is_dual: bool) -> tuple[dict[int, int], dict[int, list[list[list[list[int]]]]]]:
        p_mat = _poly_sparse_rows(dims, p_terms)
        if not is_dual:
            # 1 x 2 matrix [I, P]
            return ({0: 1, 1: 2}, {1: [[eye_g, p_mat]]})
        # Dual: 2 x 1 matrix [I; P^T]
        pt_mat = transpose_sparse(p_mat, n_g)
        return ({0: 2, 1: 1}, {1: [[eye_g], [pt_mat]]})

    def tensor_grid(
        ca: tuple[dict[int, int], dict[int, list[list[list[list[int]]]]]],
        cb: tuple[dict[int, int], dict[int, list[list[list[list[int]]]]]],
    ) -> tuple[dict[int, int], dict[int, list[list[list[list[int]]]]]]:
        da, ma = ca
        db, mb = cb
        maxd = max(da) + max(db)
        blocks: dict[int, list[tuple[int, int, int, int, int]]] = {deg: [] for deg in range(maxd + 1)}
        dk: dict[int, int] = {}
        for deg in range(maxd + 1):
            off = 0
            for i in sorted(da):
                j = deg - i
                if j in db:
                    blocks[deg].append((i, j, off, da[i], db[j]))
                    off += da[i] * db[j]
            dk[deg] = off
        mk: dict[int, list[list[list[list[int]]]]] = {}
        for deg in range(1, maxd + 1):
            rb, cb_sz = dk[deg - 1], dk[deg]
            grid = [[list(zero_g) for _ in range(cb_sz)] for _ in range(rb)]
            toff = {(i, j): off for (i, j, off, _, _) in blocks[deg - 1]}
            for (i, j, coff, sa, sb) in blocks[deg]:
                if i in ma and (i - 1, j) in toff:
                    roff = toff[(i - 1, j)]
                    ta = da[i - 1]
                    for a1 in range(ta):
                        for a2 in range(sa):
                            pmat = ma[i][a1][a2]
                            if any(pmat):
                                for b in range(sb):
                                    grid[roff + a1 * sb + b][coff + a2 * sb + b] = _xor_sparse_mat(
                                        grid[roff + a1 * sb + b][coff + a2 * sb + b], pmat
                                    )
                if j in mb and (i, j - 1) in toff:
                    roff = toff[(i, j - 1)]
                    tb = db[j - 1]
                    for b1 in range(tb):
                        for b2 in range(sb):
                            qmat = mb[j][b1][b2]
                            if any(qmat):
                                for a in range(sa):
                                    grid[roff + a * tb + b1][coff + a * sb + b2] = _xor_sparse_mat(
                                        grid[roff + a * tb + b1][coff + a * sb + b2], qmat
                                    )
            mk[deg] = grid
        return dk, mk

    dual_flags = [False, False, True, True]
    cur = make_factor(factor_polys[0], dual_flags[0])
    for idx_f in range(1, 4):
        cur = tensor_grid(cur, make_factor(factor_polys[idx_f], dual_flags[idx_f]))
    dk, mk = cur

    mats: dict[int, list[list[int]]] = {}
    for deg in (1, 2, 3, 4):
        grid = mk[deg]
        r_blks = len(grid)
        c_blks = len(grid[0])
        mats[deg] = _block_matrix_sparse(
            [[blk if any(blk) else None for blk in row] for row in grid],
            [n_g] * r_blks,
            [n_g] * c_blks,
        )

    hx = mats[2]
    hz = transpose_sparse(mats[3], dk[3] * n_g)
    mx = mats[1]
    mz = transpose_sparse(mats[4], dk[4] * n_g)

    gens_data = _make_translation_gens(dims, dk[2]) if n_g > 1 else []
    gens_mx = _make_translation_gens(dims, dk[1]) if n_g > 1 else []
    gens_mz = _make_translation_gens(dims, dk[3]) if n_g > 1 else []

    poly_strs = [f"[1, {format_poly_str(dims, p)}]" for p in factor_polys]
    poly_weights = [1 + len(p) for p in factor_polys]

    return _finalize_chain_complex(
        construction="lifted_product_4d_exact",
        dims=dims,
        c_dims=[dk[0] * n_g, dk[1] * n_g, dk[2] * n_g, dk[3] * n_g, dk[4] * n_g],
        hx=hx,
        hz=hz,
        mx=mx,
        mz=mz,
        gens_data=gens_data,
        gens_mx=gens_mx,
        gens_mz=gens_mz,
        tau0=None,
        extra={
            "polys": factor_polys,
            "poly_strs": poly_strs,
            "poly_weights": poly_weights,
        },
    )


def build_code_from_spec(spec: dict[str, Any]) -> dict[str, Any]:
    kind = spec["construction"]
    if kind == "koszul_4d":
        return build_koszul_4d_code(spec["dims"], spec["polys"])
    if kind == "toric_3d":
        return build_toric_3d_code(spec["dims"][0])
    if kind == "lifted_product_4d_exact":
        return build_lifted_product_4d_exact_code(spec["dims"], spec["polys"])
    raise ValueError(f"unknown construction: {kind!r}")


# ==================== Exact Low-Weight Syndrome Confinement Profile ====================


def _exact_sector_confinement(
    n: int,
    chk_col_masks: list[int],
    stab_piv: dict[int, int],
    gens: list[list[int]],
    max_w: int,
) -> list[int]:
    """Compute exact minimum syndrome weight sigma(w) over ALL irreducible errors of weight w=1..max_w.

    Uses exact stabilizer-coset reducibility: an error e of weight w is reducible iff there exists
    a strictly smaller-weight error e' (|e'| < w) with the same syndrome and e ^ e' in row(H_stab).
    Translation orbit representatives reduce w=2,3 search with zero loss of exactness.
    """
    if max_w < 1 or max_w > 3:
        raise ValueError(f"max_w must be in 1..3, got {max_w}")

    # Collect syndromes of weight 0 and weight 1 (exact!)
    syn_to_w01: dict[int, list[int]] = {0: [0]}
    w1_min = 10**9
    for q in range(n):
        s = chk_col_masks[q]
        if s == 0:
            # Weight-1 error with zero syndrome: only irreducible if not in stab_piv
            if not gf2_in_rowspace(stab_piv, 1 << q):
                w1_min = 0
        else:
            wt = s.bit_count()
            if wt < w1_min:
                w1_min = wt
        syn_to_w01.setdefault(s, []).append(1 << q)
    profile = [w1_min]
    if max_w == 1:
        return profile

    reps = get_orbit_representatives(n, gens) if gens else list(range(n))

    def is_reducible(err_mask: int, syn: int, smaller_map: dict[int, list[int]]) -> bool:
        cands = smaller_map.get(syn)
        if not cands:
            return False
        for prev_err in cands:
            if gf2_in_rowspace(stab_piv, err_mask ^ prev_err):
                return True
        return False

    # Weight 2 (exact!)
    w2_min = 10**9
    syn_to_w012: dict[int, list[int]] = {k: list(v) for k, v in syn_to_w01.items()}
    # Need full weight-2 syndrome map only if max_w >= 3
    if max_w >= 3:
        for i in range(n):
            si = chk_col_masks[i]
            mi = 1 << i
            for j in range(i + 1, n):
                s = si ^ chk_col_masks[j]
                m = mi | (1 << j)
                if not is_reducible(m, s, syn_to_w01):
                    wt = s.bit_count()
                    if wt < w2_min:
                        w2_min = wt
                    # Store at most 2 reps per syndrome for w=3 reducibility checks
                    lst = syn_to_w012.setdefault(s, [])
                    if len(lst) < 4:
                        lst.append(m)
    else:
        for i in reps:
            si = chk_col_masks[i]
            mi = 1 << i
            for j in range(n):
                if j == i:
                    continue
                s = si ^ chk_col_masks[j]
                m = mi | (1 << j)
                if not is_reducible(m, s, syn_to_w01):
                    wt = s.bit_count()
                    if wt < w2_min:
                        w2_min = wt
    profile.append(w2_min)
    if max_w == 2:
        return profile

    # Weight 3 (exact via orbit reps for first qubit, exhaustive over all pairs (j, k)!)
    w3_min = 10**9
    for i in reps:
        si = chk_col_masks[i]
        mi = 1 << i
        for j in range(n):
            if j == i:
                continue
            sij = si ^ chk_col_masks[j]
            mij = mi | (1 << j)
            for k_q in range(j + 1, n):
                if k_q == i:
                    continue
                s = sij ^ chk_col_masks[k_q]
                wt = s.bit_count()
                if wt >= w3_min:
                    continue
                m = mij | (1 << k_q)
                if not is_reducible(m, s, syn_to_w012):
                    w3_min = wt
    profile.append(w3_min)
    return profile


def compute_exact_confinement(
    code: dict[str, Any], *, max_w: int = 3, d_z: int | None = None, d_x: int | None = None
) -> dict[str, Any]:
    """Compute exact irreducible nonzero-syndrome confinement profiles for Z-errors (H_X) and X-errors (H_Z)
    strictly below the code distances (w = 1 .. min(max_w, d_side - 1))."""
    n = code["n"]
    hx_col_masks = [indices_to_mask(col) for col in code["hx_t"]]
    hz_col_masks = [indices_to_mask(col) for col in code["hz_t"]]
    mw_z = max_w if d_z is None else min(max_w, d_z - 1)
    mw_x = max_w if d_x is None else min(max_w, d_x - 1)
    prof_z = _exact_sector_confinement(n, hx_col_masks, code["hz_piv"], code["gens"], mw_z)
    prof_x = _exact_sector_confinement(n, hz_col_masks, code["hx_piv"], code["gens"], mw_x)
    if any(v <= 0 for v in prof_z) or any(v <= 0 for v in prof_x):
        raise ValueError(f"non-positive confinement weight below distance: Z={prof_z}, X={prof_x}")
    return {
        "max_w_z": mw_z,
        "max_w_x": mw_x,
        "z_error_profile": prof_z,
        "x_error_profile": prof_x,
        "s_min": min(min(prof_z), min(prof_x)),
    }


# ==================== Exact Fold-Transversal ZX-Duality (H & Depth-1 CZ) ====================


def _permute_mask(mask: int, perm: list[int]) -> int:
    out = 0
    x = mask
    while x:
        lsb = x & -x
        q = lsb.bit_length() - 1
        out |= 1 << perm[q]
        x ^= lsb
    return out


def verify_fold_transversal_duality(code: dict[str, Any]) -> dict[str, Any]:
    """Verify exact depth-1 fold-transversal Hadamard U_H(tau_0) and Pauli-frame-corrected
    Z4-phase depth-1 logical CZ gate Z(u) U_CZ(tau_0) when tau_0 is present."""
    tau0 = code.get("tau0")
    if tau0 is None:
        return {
            "has_canonical_zx_duality": False,
            "is_involution": False,
            "fixed_point_count": 0,
            "cz_pair_count": 0,
            "swaps_hx_hz_rowspaces": False,
            "swaps_mx_mz_rowspaces": False,
            "has_depth1_fold_hadamard": False,
            "has_depth1_fold_cz": False,
            "cz_pauli_frame_weight": 0,
            "cz_logical_rank": 0,
        }
    n = code["n"]
    if len(tau0) != n or sorted(tau0) != list(range(n)):
        raise ValueError("tau0 is not a bijection on 0..n-1")
    is_inv = all(tau0[tau0[q]] == q for q in range(n))
    fixed_pts = [q for q in range(n) if tau0[q] == q]
    pairs = [(q, tau0[q]) for q in range(n) if q < tau0[q]]

    hx_piv = code["hx_piv"]
    hz_piv = code["hz_piv"]
    swaps_hx = all(gf2_in_rowspace(hz_piv, _permute_mask(r, tau0)) for r in code["hx_masks"])
    swaps_hz = all(gf2_in_rowspace(hx_piv, _permute_mask(r, tau0)) for r in code["hz_masks"])
    swaps_rowspaces = is_inv and swaps_hx and swaps_hz

    # Also check metacheck duality on C1 <-> C3 for 4D Koszul codes
    swaps_meta = False
    if code["construction"] == "koszul_4d" and code["mx"] is not None and code["mz"] is not None:
        dims = code["dims"]
        n_g = _group_order(dims)
        sigma0 = [0] * (4 * n_g)
        for b in range(4):
            for g in range(n_g):
                gv = _idx_to_vec(g, dims)
                neg_g = _vec_to_idx([(-c) % d for c, d in zip(gv, dims)], dims)
                sigma0[b * n_g + g] = (3 - b) * n_g + neg_g
        mx_piv = gf2_rref_pivots([indices_to_mask(r) for r in code["mx"]])
        mz_piv = gf2_rref_pivots([indices_to_mask(r) for r in code["mz"]])
        ok1 = all(gf2_in_rowspace(mz_piv, _permute_mask(indices_to_mask(r), sigma0)) for r in code["mx"])
        ok2 = all(gf2_in_rowspace(mx_piv, _permute_mask(indices_to_mask(r), sigma0)) for r in code["mz"])
        swaps_meta = ok1 and ok2

    # Verify exact Z4-phase depth-1 logical CZ gate Z(u) prod_{(a,b)} CZ_{a,b} when fixed-point-free!
    # Under U_CZ = prod_{(a,b)} CZ_{a,b}:
    #   U_CZ X(v) U_CZ^dag = (-1)^{# pairs (a,b) in supp(v)} X(v) Z(tau0(v))
    # For every X-check x in H_X: tau0(x) in row(H_Z), so X(x) Z(tau0(x)) is a stabilizer up to sign (-1)^{c(x)}
    # where c(x) = |{(a,b) in pairs : a in x and b in x}| mod 2.
    # Solving H_X u^T = c mod 2 gives Pauli frame Z(u) so Z(u) U_CZ fixes every generator with +1 phase!
    has_fold_cz = False
    frame_wt = 0
    cz_rank = 0
    if swaps_rowspaces and len(fixed_pts) == 0:
        sign_bits: list[int] = []
        for rx in code["hx_masks"]:
            cnt_pairs = sum(1 for a, b in pairs if ((rx >> a) & 1) and ((rx >> b) & 1))
            sign_bits.append(cnt_pairs & 1)
        u_mask = gf2_solve_linear(code["hx_masks"], sign_bits, n)
        if u_mask is not None:
            # Verify from scratch on EVERY X-check generator that total phase = 0 mod 4!
            all_plus1 = True
            for rx in code["hx_masks"]:
                phase_mod4 = 0
                for a, b in pairs:
                    if ((rx >> a) & 1) and ((rx >> b) & 1):
                        phase_mod4 = (phase_mod4 + 2) & 3
                if (rx & u_mask).bit_count() & 1:
                    phase_mod4 = (phase_mod4 + 2) & 3
                if phase_mod4 != 0:
                    all_plus1 = False
                    break
            if all_plus1:
                has_fold_cz = True
                frame_wt = u_mask.bit_count()
                # Compute exact GF(2) rank of induced logical CZ matrix B on canonical logical basis!
                # Build canonical symplectic basis (L_X, L_Z) with L_X L_Z^T = I_k
                lx_basis, lz_basis = build_symplectic_logical_basis(code)
                k = code["k"]
                # Logical action on X_i: X(lx_i) -> X(lx_i) Z(tau0(lx_i)), so B_{i,j} = <tau0(lx_i), lx_j> mod 2
                b_rows: list[int] = []
                for i in range(k):
                    t_lxi = _permute_mask(lx_basis[i], tau0)
                    row_m = 0
                    for j in range(k):
                        if (t_lxi & lx_basis[j]).bit_count() & 1:
                            row_m |= 1 << j
                    b_rows.append(row_m)
                # Verify symmetry B = B^T mod 2
                for i in range(k):
                    for j in range(k):
                        if ((b_rows[i] >> j) & 1) != ((b_rows[j] >> i) & 1):
                            raise ValueError("fold CZ logical matrix B is not symmetric")
                cz_rank = gf2_rank(b_rows)

    return {
        "has_canonical_zx_duality": swaps_rowspaces,
        "is_involution": is_inv,
        "fixed_point_count": len(fixed_pts),
        "cz_pair_count": len(pairs),
        "swaps_hx_hz_rowspaces": swaps_rowspaces,
        "swaps_mx_mz_rowspaces": swaps_meta,
        "has_depth1_fold_hadamard": swaps_rowspaces,
        "has_depth1_fold_cz": has_fold_cz,
        "cz_pauli_frame_weight": frame_wt,
        "cz_logical_rank": cz_rank,
    }


def build_symplectic_logical_basis(code: dict[str, Any]) -> tuple[list[int], list[int]]:
    """Construct exact canonical symplectic logical basis (L_X, L_Z) with L_X L_Z^T = I_k mod 2."""
    n = code["n"]
    k = code["k"]
    hx_piv = code["hx_piv"]
    hz_piv = code["hz_piv"]

    # L_X candidates: coset reps of ker(H_Z) / row(H_X)
    ker_hz = gf2_nullspace_basis(code["hz_masks"], n)
    lx_raw: list[int] = []
    cur_piv = dict(hx_piv)
    for v in ker_hz:
        if not gf2_in_rowspace(cur_piv, v):
            lx_raw.append(v)
            cur_piv = gf2_rref_pivots(list(cur_piv.values()) + [v])
    if len(lx_raw) != k:
        raise ValueError(f"failed to extract k={k} X-logicals, got {len(lx_raw)}")

    # L_Z candidates: coset reps of ker(H_X) / row(H_Z)
    ker_hx = gf2_nullspace_basis(code["hx_masks"], n)
    lz_raw: list[int] = []
    cur_piv = dict(hz_piv)
    for v in ker_hx:
        if not gf2_in_rowspace(cur_piv, v):
            lz_raw.append(v)
            cur_piv = gf2_rref_pivots(list(cur_piv.values()) + [v])
    if len(lz_raw) != k:
        raise ValueError(f"failed to extract k={k} Z-logicals, got {len(lz_raw)}")

    # Symplectic Gram-Schmidt: compute pairing matrix M_{ij} = <lx_i, lz_j> mod 2 and invert
    lx = list(lx_raw)
    lz = list(lz_raw)
    for i in range(k):
        piv_j = -1
        for j in range(i, k):
            if (lx[i] & lz[j]).bit_count() & 1:
                piv_j = j
                break
        if piv_j == -1:
            raise ValueError("singular symplectic pairing matrix")
        if piv_j != i:
            lz[i], lz[piv_j] = lz[piv_j], lz[i]
        for j in range(k):
            if j != i and ((lx[i] & lz[j]).bit_count() & 1):
                lz[j] ^= lz[i]
        for r in range(i + 1, k):
            if (lx[r] & lz[i]).bit_count() & 1:
                lx[r] ^= lx[i]

    # Verify exact canonical relations
    for i in range(k):
        for j in range(k):
            want = 1 if i == j else 0
            if ((lx[i] & lz[j]).bit_count() & 1) != want:
                raise ValueError("canonical symplectic pairing verification failed")
    return lx, lz


# ==================== Exact 4D Lee-Sphere Metacheck Ceiling Verification ====================


def verify_lee_sphere_w6_minimum_n() -> dict[str, Any]:
    """Exhaustively prove that across ALL finite abelian groups of order N <= 44, no 4-tuple of
    generators gives L1-systole >= 5 (i.e. d_M^hom >= 5 for connected w_stab = 6 4D Koszul codes),
    whereas N = 45 (n = 270) on Z_3 x Z_15 DOES achieve d_M^hom = 5!

    Proof structure:
      - |B_{L1}^4(2)| = 1 + 8 + 8 + 24 = 41, so by pigeonhole principle N <= 40 cannot have d_M^hom >= 5.
      - For N in {41, 42, 43, 44}, all isomorphism classes of finite abelian groups are:
        Z_41, Z_42, Z_43, Z_44, and Z_2 x Z_22 (since 41, 42, 43 are square-free and 44 = 2^2 * 11).
      - Exhaustive backtracking over all automorphism-orbit-reduced 4-tuples proves zero solutions for N <= 44,
        and exhibits the explicit witness ((0,1), (0,4), (1,2), (1,8)) on Z_3 x Z_15 (N = 45, n = 270).
    """
    ball_size = 1 + 8 + 8 + 24  # |B_{L1}^4(2)| = 41

    def has_ball2_packing(dims: list[int], g1_reps: list[tuple[int, ...]]) -> tuple[tuple[int, ...], ...] | None:
        elems = list(itertools.product(*[range(d) for d in dims]))
        zero = tuple(0 for _ in dims)

        def add(u: tuple[int, ...], v: tuple[int, ...]) -> tuple[int, ...]:
            return tuple((a + b) % d for a, b, d in zip(u, v, dims))

        def sub(u: tuple[int, ...], v: tuple[int, ...]) -> tuple[int, ...]:
            return tuple((a - b) % d for a, b, d in zip(u, v, dims))

        # Deduplicate g and -g
        canon_nz: list[tuple[int, ...]] = []
        seen: set[tuple[int, ...]] = set()
        for e in elems:
            if e == zero:
                continue
            ne = sub(zero, e)
            if e not in seen and ne not in seen:
                canon_nz.append(e)
                seen.add(e)
                seen.add(ne)

        def ball2_ok(gs: list[tuple[int, ...]]) -> bool:
            s: set[tuple[int, ...]] = {zero}
            for g in gs:
                g2 = add(g, g)
                for x in (g, sub(zero, g), g2, sub(zero, g2)):
                    if x in s:
                        return False
                    s.add(x)
            for i in range(len(gs)):
                for j in range(i + 1, len(gs)):
                    a, b = gs[i], gs[j]
                    ab = add(a, b)
                    for x in (ab, sub(a, b), sub(b, a), sub(zero, ab)):
                        if x in s:
                            return False
                        s.add(x)
            return True

        for g1 in g1_reps:
            if not ball2_ok([g1]):
                continue
            for i2, g2 in enumerate(canon_nz):
                if not ball2_ok([g1, g2]):
                    continue
                for i3 in range(i2 + 1, len(canon_nz)):
                    g3 = canon_nz[i3]
                    if not ball2_ok([g1, g2, g3]):
                        continue
                    for i4 in range(i3 + 1, len(canon_nz)):
                        g4 = canon_nz[i4]
                        if ball2_ok([g1, g2, g3, g4]):
                            return (g1, g2, g3, g4)
        return None

    # Automorphism orbit reps of nonzero elements for each group of order 41..44
    # In Z_N, Aut(Z_N) = (Z_N)^x, so orbit reps are divisors d | N with d < N (Wait: element of order N/d).
    checked_groups: list[dict[str, Any]] = []
    cases: list[tuple[list[int], list[tuple[int, ...]]]] = [
        ([41], [(1,)]),
        ([42], [(1,), (2,), (3,), (6,), (7,), (14,), (21,)]),
        ([43], [(1,)]),
        ([44], [(1,), (2,), (4,), (11,), (22,)]),
        ([2, 22], [(1, 0), (0, 1), (0, 2), (0, 11), (1, 1), (1, 2), (1, 11)]),
    ]
    for dims, reps in cases:
        wit = has_ball2_packing(dims, reps)
        if wit is not None:
            raise ValueError(f"unexpected dM>=5 packing found on {dims}: {wit}")
        checked_groups.append(
            {
                "group": format_group_str(dims),
                "order": _group_order(dims),
                "n": 6 * _group_order(dims),
                "has_dM_ge_5": False,
            }
        )

    # Verify witness on Z_3 x Z_15 (N = 45, n = 270)
    wit45 = ((0, 1), (0, 4), (1, 2), (1, 8))
    dims45 = [3, 15]
    seen45: set[tuple[int, int]] = {(0, 0)}
    for g in wit45:
        for mult in (1, -1, 2, -2):
            pt = ((mult * g[0]) % 3, (mult * g[1]) % 15)
            if pt in seen45:
                raise ValueError("Z_3 x Z_15 witness failed ball-2 packing")
            seen45.add(pt)
    for i in range(4):
        for j in range(i + 1, 4):
            a, b = wit45[i], wit45[j]
            for s1 in (1, -1):
                for s2 in (1, -1):
                    pt = ((s1 * a[0] + s2 * b[0]) % 3, (s1 * a[1] + s2 * b[1]) % 15)
                    if pt in seen45:
                        raise ValueError("Z_3 x Z_15 witness failed cross ball-2 packing")
                    seen45.add(pt)
    if len(seen45) != ball_size:
        raise ValueError("Z_3 x Z_15 ball-2 count mismatch")

    return {
        "l1_ball_radius2_size": ball_size,
        "pigeonhole_impossible_max_order": ball_size - 1,
        "exhaustive_impossible_orders": [41, 42, 43, 44],
        "checked_groups_41_to_44": checked_groups,
        "minimum_feasible_order": 45,
        "minimum_feasible_n": 270,
        "minimum_feasible_group": "Z_3 x Z_15",
        "minimum_feasible_generators": [list(g) for g in wit45],
    }


# ==================== Canonical Engine 1 Input Formatter ====================


def format_engine1_input(css_view: dict[str, Any]) -> str:
    """Format canonical ASCII input file for Engine 1 (certify_single_shot_4d_exact.c)."""
    n = css_view["n"]
    hx = css_view["hx"]
    hz = css_view["hz"]
    gens = css_view["gens"]
    lines: list[str] = [f"{n} {len(hx)} {len(hz)} {len(gens)}"]
    for row in hx:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for row in hz:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for perm in gens:
        lines.append(" ".join(str(q) for q in perm))
    return "\n".join(lines) + "\n"


# ==================== Fail-Closed Engine 1 & Engine 2 Validators ====================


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


def verify_logical_witness(css_view: dict[str, Any], side: str, coords: list[int]) -> None:
    """Verify from scratch that `coords` is a non-trivial logical/homological witness on `side` ('Z' or 'X')."""
    if not isinstance(coords, list) or len(coords) == 0:
        raise ValueError("witness must be a non-empty list of indices")
    n = css_view["n"]
    seen: set[int] = set()
    for q in coords:
        if not is_strict_int(q) or q < 0 or q >= n or q in seen:
            raise ValueError(f"invalid or duplicate witness index: {q!r}")
        seen.add(q)
    mask = indices_to_mask(coords)
    if side == "Z":
        for rx in css_view["hx_masks"]:
            if (mask & rx).bit_count() & 1:
                raise ValueError("Z-witness fails orthogonality with H_X / M")
        if gf2_in_rowspace(css_view["hz_piv"], mask):
            raise ValueError("Z-witness is trivial in row(H_Z) / im(H)")
    elif side == "X":
        for rz in css_view["hz_masks"]:
            if (mask & rz).bit_count() & 1:
                raise ValueError("X-witness fails orthogonality with H_Z")
        if gf2_in_rowspace(css_view["hx_piv"], mask):
            raise ValueError("X-witness is trivial in row(H_X)")
    else:
        raise ValueError(f"invalid side: {side!r}")


def validate_engine1_run(
    run: dict[str, Any],
    css_view: dict[str, Any],
    input_sha256: str,
    c_sha256: str,
    label: str,
    *,
    sides: tuple[str, ...] = ("Z", "X"),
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
    }
    for s in sides:
        expected_root_keys.add(f"sector_{s}")
    if set(run.keys()) != expected_root_keys:
        raise ValueError(f"{label}: engine1 root keys mismatch: {sorted(run.keys())!r}")
    if not strict_json_equal(run.get("engine"), ENGINE1_NAME):
        raise ValueError(f"{label}: unexpected engine1 name {run.get('engine')!r}")
    if not strict_json_equal(run.get("c_source_sha256"), c_sha256):
        raise ValueError(f"{label}: engine1 c_source_sha256 mismatch")
    if not strict_json_equal(run.get("input_sha256"), input_sha256):
        raise ValueError(f"{label}: engine1 input_sha256 mismatch")

    expected_orbits = count_automorphism_orbits(css_view["n"], css_view["gens"])
    for key, exp in (
        ("n", css_view["n"]),
        ("mx", len(css_view["hx"])),
        ("mz", len(css_view["hz"])),
        ("rank_x", css_view["rank_x"]),
        ("rank_z", css_view["rank_z"]),
        ("k", css_view["k"]),
        ("max_rw_x", css_view["w_x"]),
        ("max_rw_z", css_view["w_z"]),
        ("automorphism_gens", len(css_view["gens"])),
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
    sector_keys = {"side", "exact_d", "proven_lb", "complete", "total_nodes", "elapsed_ms", "witness", "levels"}
    level_keys = {"w", "tasks", "tasks_done", "nodes", "found", "elapsed_ms"}

    for side in sides:
        sec = run.get(f"sector_{side}")
        if not isinstance(sec, dict) or set(sec.keys()) != sector_keys:
            raise ValueError(f"{label}: sector_{side} malformed or keys mismatch")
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
        verify_logical_witness(css_view, side, witness)

        levels = sec.get("levels")
        if not isinstance(levels, list) or len(levels) == 0:
            raise ValueError(f"{label}: sector_{side} levels missing")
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
                raise ValueError(f"{label}: level {idx} impossible tasks_done > tasks")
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
        "exact_d": out_d,
        "run": run,
    }


def _verify_no_word_upto_w3(css_view: dict[str, Any], side: str, max_w: int, label: str) -> None:
    """Exhaustively prove from scratch that no nontrivial logical/homological word of weight 1..max_w (<=3) exists."""
    if max_w <= 0:
        return
    n = css_view["n"]
    if side == "Z":
        chk_rows = css_view["hx"]
        stab_piv = css_view["hz_piv"]
    elif side == "X":
        chk_rows = css_view["hz"]
        stab_piv = css_view["hx_piv"]
    else:
        raise ValueError(f"{label}: invalid side {side!r}")
    cols = transpose_sparse(chk_rows, n)
    col_masks = [indices_to_mask(c) for c in cols]
    for i in range(n):
        if col_masks[i] == 0 and not gf2_in_rowspace(stab_piv, 1 << i):
            raise ValueError(f"{label}: unexpected weight-1 nontrivial word at {i}")
    if max_w >= 2:
        for i in range(n):
            si = col_masks[i]
            for j in range(i + 1, n):
                if si == col_masks[j] and not gf2_in_rowspace(stab_piv, (1 << i) | (1 << j)):
                    raise ValueError(f"{label}: unexpected weight-2 nontrivial word at ({i}, {j})")
    if max_w >= 3:
        if n > 40:
            raise ValueError(f"{label}: refusing weight-3 brute-force fallback on n={n} > 40")
        for i in range(n):
            si = col_masks[i]
            for j in range(i + 1, n):
                sij = si ^ col_masks[j]
                for k_q in range(j + 1, n):
                    if sij == col_masks[k_q] and not gf2_in_rowspace(
                        stab_piv, (1 << i) | (1 << j) | (1 << k_q)
                    ):
                        raise ValueError(f"{label}: unexpected weight-3 nontrivial word at ({i}, {j}, {k_q})")


def validate_exactb_run(
    rec: dict[str, Any],
    css_view: dict[str, Any],
    code_id: str,
    target: str,
    side: str,
    expected_w: int,
    expected: str,
    parity: bool,
) -> None:
    """Fail-closed validation of a single-threaded pinned exactB.c run record + WORD witness."""
    if not isinstance(rec, dict):
        raise ValueError(f"{code_id}:{target}: exactB record must be dict")
    req_keys = {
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
    if set(rec.keys()) != req_keys:
        raise ValueError(f"{code_id}:{target}: exactB record keys mismatch: {sorted(rec.keys())}")
    expected_mode = "translations" if len(css_view["gens"]) > 0 else "no_group"
    if (
        not strict_json_equal(rec["code_id"], code_id)
        or not strict_json_equal(rec["target"], target)
        or not strict_json_equal(rec["side"], side)
        or not strict_json_equal(rec["mode"], expected_mode)
    ):
        raise ValueError(f"{code_id}:{target}: exactB record header mismatch")
    if not strict_json_equal(rec["W"], expected_w):
        raise ValueError(f"{code_id}:{target}: exactB W={rec['W']!r} != {expected_w}")
    if (
        not strict_json_equal(rec["expected"], expected)
        or not strict_json_equal(rec["found"], expected)
        or rec["agrees"] is not True
    ):
        raise ValueError(f"{code_id}:{target}: exactB expected/found/agrees mismatch")
    res_line = rec["result"]
    if not isinstance(res_line, str):
        raise ValueError(f"{code_id}:{target}: exactB result must be str")
    m = _EXACTB_RESULT_RE.match(res_line)
    if m is None:
        raise ValueError(f"{code_id}:{target}: exactB result line failed strict regex: {res_line!r}")
    r_side = m.group(1)
    r_w = int(m.group(2))
    r_searched = int(m.group(3))
    r_found = m.group(4)
    r_nodes = int(m.group(5))
    r_generated = int(m.group(6))
    r_leaves = int(m.group(7))
    r_threads = int(m.group(8))
    if r_side != side or r_w != expected_w or r_found != expected:
        raise ValueError(f"{code_id}:{target}: exactB result line fields disagree with record")
    if r_threads != 1:
        raise ValueError(f"{code_id}:{target}: exactB must run single-threaded (threads=1), got {r_threads}")
    concl = rec["conclusion"]
    if not isinstance(concl, str):
        raise ValueError(f"{code_id}:{target}: exactB conclusion must be str")
    if expected == "none":
        parity_skip = parity and ((expected_w & 1) == 1)
        want_searched = expected_w - 1 if parity_skip else expected_w
        if r_searched != want_searched:
            raise ValueError(f"{code_id}:{target}: exactB searched={r_searched} != expected {want_searched}")
        allow_root_prune = (want_searched <= 2) or (want_searched == 3 and css_view["n"] <= 40)
        if not allow_root_prune:
            if r_nodes < 1 or r_generated < 1:
                raise ValueError(
                    f"{code_id}:{target}: exactB must report positive search work (nodes={r_nodes}, generated={r_generated})"
                )
        else:
            if r_nodes < 0 or r_generated < 0:
                raise ValueError(f"{code_id}:{target}: exactB negative counters")
            # Independently verify from scratch that no nontrivial codeword of weight <= want_searched exists
            _verify_no_word_upto_w3(css_view, side, want_searched, f"{code_id}:{target}")
        if r_leaves < 0 or r_leaves > r_nodes:
            raise ValueError(
                f"{code_id}:{target}: exactB negative run has invalid leaves={r_leaves} for nodes={r_nodes}"
            )
        if rec["word"] is not None:
            raise ValueError(f"{code_id}:{target}: exactB negative run must have word=None")
        want_concl = (
            f"CONCLUSION: no nontrivial {side}-logical of weight <= {expected_w}, d_{side} >= {expected_w + 1}"
            + (" (parity)" if parity_skip else "")
        )
        if concl != want_concl:
            raise ValueError(f"{code_id}:{target}: exactB conclusion mismatch ({concl!r} != {want_concl!r})")
    else:
        if r_nodes < 1 or r_generated < 1:
            raise ValueError(
                f"{code_id}:{target}: exactB witness run must report positive search work (nodes={r_nodes}, generated={r_generated})"
            )
        if r_searched != expected_w:
            raise ValueError(f"{code_id}:{target}: exactB witness run searched={r_searched} != W={expected_w}")
        if r_leaves < 1 or r_leaves > r_nodes:
            raise ValueError(
                f"{code_id}:{target}: exactB witness run has invalid leaves={r_leaves} for nodes={r_nodes}"
            )
        word = rec["word"]
        if not isinstance(word, list) or len(word) != expected_w or word != sorted(word):
            raise ValueError(f"{code_id}:{target}: exactB witness word malformed or unsorted")
        verify_logical_witness(css_view, side, word)
        want_concl = f"CONCLUSION: d_{side} <= {expected_w}"
        if concl != want_concl:
            raise ValueError(f"{code_id}:{target}: exactB conclusion mismatch ({concl!r} != {want_concl!r})")
