"""Exact GF(2) CSS subsystem code algebra and dual-prover validation library.

Zero floating-point arithmetic, zero ``assert`` statements, strict JSON parsing
(rejecting duplicate keys, NaN/Infinity, floats, CR/NUL bytes, and symlinks),
recursive exact schema validation, and from-scratch exact verification of:
  1. Weight-3 gauge CSS subsystem qLDPC codes specified by binary gauge matrices
     (G_X, G_Z) with w_G = max row weight <= 3 (zero weight-4+ physical checks):
       - Exact center (stabilizer) subspaces S_X = row(G_X) cap ker(G_Z) and
         S_Z = row(G_Z) cap ker(G_X), verified via S_X G_Z^T = 0, S_Z G_X^T = 0,
         and S_X S_Z^T = 0 mod 2.
       - Exact subsystem parameters [[n, k, g, (d_X^dressed, d_Z^dressed)]]:
           g = rank(G_X) - rank(S_X) = rank(G_Z) - rank(S_Z)
           k = n - rank(G_X) - rank(S_Z) = n - rank(G_Z) - rank(S_X)
             = n - rank(S_X) - rank(S_Z) - g.
       - Exact canonical X-gauge-fixed stabilizer code (G_X, S_Z) encoding
         [[n, k, (d_X^dressed, d_Z^bare)]] and Z-gauge-fixed stabilizer code
         (S_X, G_Z) encoding [[n, k, (d_X^bare, d_Z^dressed)]].
       - Exact Tanner graph connectivity, gauge weight w_G, qubit gauge degree
         deg_G, and sparse stabilizer basis weights (w_S_min, w_S_max).
  2. Exact depth-1 fold-transversal Hadamard duality U_H(tau) = H^(x n) P_tau
     (tau^2 = id, tau(row(G_X)) = row(G_Z), tau(row(S_X)) = row(S_Z)).
  3. Deterministic constructors for all 8 published subsystem baselines and all
     12 mutually non-dominated Weight-3 Subsystem Lifted Product (W3SLP)
     frontier codes (over abelian and non-abelian finite groups).
  4. Fail-closed validators for Engine 1 (scripts/certify_weight3_subsystem_exact.c)
     and Engine 2 (pinned unmodified single-threaded exactB.c).
"""

from __future__ import annotations

import hashlib
import itertools
import json
import os
import random
import re
import tempfile
from pathlib import Path
from typing import Any

EXACTB_EXPECTED_SHA256 = "e793e5b34eb60098f9ff72d02f6608e4a7f5975fc8e4f02ada8b5213ad0ae1a1"
EXACTB_REPO = "https://github.com/TimoKellerMath/quantum-error-correction"
EXACTB_COMMIT = "2a15e549f6f49b58a0dbcfe34f32d3c05534be18"
EXACTB_FILE = "two-block-and-amplified-codes/src/exactB.c"
EXACTB_LICENSE = "MIT"
ENGINE1_EXPECTED_SHA256 = "782514708f48d27d9f4d79889f5a134409f94c149ffbc78915669be64dc95d85"

_EXACTB_RESULT_RE = re.compile(
    r"^RESULT side=([ZX]) W=(\d+) searched=(\d+) found=(none|yes) "
    r"nodes=(\d+) generated=(\d+) leaves=(\d+) threads=(\d+)\Z"
)
_EXACTB_WORD_RE = re.compile(
    r"^WORD weight=(\d+) syndrome=zero rowsp-test=nontrivial : ([0-9]+(?: [0-9]+)*)\Z"
)
_HEX64_RE = re.compile(r"^[0-9a-f]{64}\Z")
_HEX40_RE = re.compile(r"^[0-9a-f]{40}\Z")


# ==================== Strict Type, Equality & JSON Primitives ====================


def is_strict_int(v: object) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def is_sha256_hex(v: object) -> bool:
    return isinstance(v, str) and _HEX64_RE.match(v) is not None


def is_hex40(v: object) -> bool:
    return isinstance(v, str) and _HEX40_RE.match(v) is not None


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
    fd, tmp_name = tempfile.mkstemp(prefix=".w3sub_tmp_", dir=str(path.parent))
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
    fd, tmp_name = tempfile.mkstemp(prefix=".w3sub_tmp_", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp_name, path)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise


def fmt_fraction_dec(num: int, den: int, places: int = 3) -> str:
    """Exact round-half-up decimal formatting of num/den using integer arithmetic only."""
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


# ==================== Recursive Strict Schema Validator ====================

S_STR = "str"
S_NONEMPTY_STR = "nonempty_str"
S_INT = "int"
S_NONNEG_INT = "nonneg_int"
S_POS_INT = "pos_int"
S_BOOL = "bool"
S_SHA256 = "sha256"
S_HEX40 = "hex40"
S_OPT_STR = "opt_str"
S_OPT_INT = "opt_int"


def validate_schema(val: Any, schema: Any, path: str = "$") -> None:
    """Enforce exact recursive key sets and strict scalar types (rejecting bool-for-int)."""
    if isinstance(schema, str):
        if schema == S_STR:
            if not isinstance(val, str):
                raise ValueError(f"{path}: expected str, got {type(val).__name__}")
        elif schema == S_NONEMPTY_STR:
            if not isinstance(val, str) or len(val) == 0:
                raise ValueError(f"{path}: expected non-empty str")
        elif schema == S_INT:
            if not is_strict_int(val):
                raise ValueError(f"{path}: expected strict int, got {type(val).__name__}")
        elif schema == S_NONNEG_INT:
            if not is_strict_int(val) or val < 0:
                raise ValueError(f"{path}: expected non-negative strict int, got {val!r}")
        elif schema == S_POS_INT:
            if not is_strict_int(val) or val < 1:
                raise ValueError(f"{path}: expected positive strict int, got {val!r}")
        elif schema == S_BOOL:
            if not isinstance(val, bool):
                raise ValueError(f"{path}: expected bool, got {type(val).__name__}")
        elif schema == S_SHA256:
            if not is_sha256_hex(val):
                raise ValueError(f"{path}: expected 64-char lowercase hex sha256, got {val!r}")
        elif schema == S_HEX40:
            if not is_hex40(val):
                raise ValueError(f"{path}: expected 40-char lowercase hex commit, got {val!r}")
        elif schema == S_OPT_STR:
            if val is not None and not isinstance(val, str):
                raise ValueError(f"{path}: expected str or None, got {type(val).__name__}")
        elif schema == S_OPT_INT:
            if val is not None and not is_strict_int(val):
                raise ValueError(f"{path}: expected strict int or None, got {type(val).__name__}")
        else:
            raise ValueError(f"unknown schema tag {schema!r} at {path}")
        return
    if isinstance(schema, dict):
        if not isinstance(val, dict):
            raise ValueError(f"{path}: expected object, got {type(val).__name__}")
        got_keys = set(val.keys())
        want_keys = set(schema.keys())
        if got_keys != want_keys:
            missing = sorted(want_keys - got_keys)
            extra = sorted(got_keys - want_keys)
            raise ValueError(f"{path}: key mismatch (missing={missing}, extra={extra})")
        for k, sub in schema.items():
            validate_schema(val[k], sub, f"{path}.{k}")
        return
    if isinstance(schema, tuple) and len(schema) == 2 and schema[0] == "list":
        if not isinstance(val, list):
            raise ValueError(f"{path}: expected list, got {type(val).__name__}")
        elem_schema = schema[1]
        for idx, item in enumerate(val):
            validate_schema(item, elem_schema, f"{path}[{idx}]")
        return
    if isinstance(schema, tuple) and len(schema) == 2 and schema[0] == "nonempty_list":
        if not isinstance(val, list) or len(val) == 0:
            raise ValueError(f"{path}: expected non-empty list")
        elem_schema = schema[1]
        for idx, item in enumerate(val):
            validate_schema(item, elem_schema, f"{path}[{idx}]")
        return
    if isinstance(schema, tuple) and len(schema) == 2 and schema[0] == "enum":
        if not isinstance(val, str) or val not in schema[1]:
            raise ValueError(f"{path}: expected one of {sorted(schema[1])}, got {val!r}")
        return
    if isinstance(schema, tuple) and len(schema) == 2 and schema[0] == "optional":
        if val is not None:
            validate_schema(val, schema[1], path)
        return
    raise ValueError(f"invalid schema specification at {path}: {schema!r}")


# ==================== Exact GF(2) Linear Algebra & Subsystem Code Algebra ====================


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


def gf2_rowspace_equal(rows_a: list[int], rows_b: list[int]) -> bool:
    return gf2_rref_pivots(rows_a) == gf2_rref_pivots(rows_b)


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


def gf2_intersect(rows_a: list[int], rows_b: list[int], n: int) -> list[int]:
    """Compute exact basis of row(A) cap row(B) = (ker(A) + ker(B))^perp over GF(2)."""
    ker_a = gf2_nullspace(rows_a, n)
    ker_b = gf2_nullspace(rows_b, n)
    return gf2_nullspace(ker_a + ker_b, n)


def gf2_orthogonal(rows_a: list[int], rows_b: list[int]) -> bool:
    for ra in rows_a:
        for rb in rows_b:
            if (ra & rb).bit_count() & 1:
                return False
    return True


def mask_to_support(mask: int, n: int) -> list[int]:
    return [q for q in range(n) if (mask >> q) & 1]


def support_to_mask(supp: list[int], n: int) -> int:
    mask = 0
    for q in supp:
        if not is_strict_int(q) or q < 0 or q >= n:
            raise ValueError(f"qubit index out of range: {q!r} (n={n})")
        bit = 1 << q
        if mask & bit:
            raise ValueError(f"duplicate qubit index {q} in support")
        mask |= bit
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


def verify_permutation(perm: list[int], n: int) -> None:
    if len(perm) != n:
        raise ValueError(f"permutation length {len(perm)} != {n}")
    seen = [False] * n
    for q in perm:
        if not is_strict_int(q) or q < 0 or q >= n:
            raise ValueError(f"permutation entry out of range: {q!r}")
        if seen[q]:
            raise ValueError(f"duplicate permutation target: {q}")
        seen[q] = True


def count_automorphism_orbits(n: int, gens: list[list[int]]) -> int:
    """Compute exact orbit count of 0..n-1 under permutation generators."""
    if not is_strict_int(n) or n < 1:
        raise ValueError(f"invalid n: {n!r}")
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for g in gens:
        verify_permutation(g, n)
        for q, img in enumerate(g):
            ra, rb = find(q), find(img)
            if ra != rb:
                parent[rb] = ra
    return len({find(q) for q in range(n)})


def verify_perm_preserves_rowspace(rows: list[int], perm: list[int], n: int) -> bool:
    verify_permutation(perm, n)
    piv = gf2_rref_pivots(rows)
    return all(gf2_in_rowspace(piv, permute_mask(r, perm)) for r in rows)


def verify_tanner_connected(gx: list[int], gz: list[int], n: int) -> bool:
    """Return True iff the bipartite Tanner graph of (G_X, G_Z) connects all n physical qubits."""
    if n < 1:
        return False
    adj: list[set[int]] = [set() for _ in range(n)]
    for row in gx + gz:
        supp = mask_to_support(row, n)
        for i in range(len(supp)):
            u = supp[i]
            for j in range(i + 1, len(supp)):
                v = supp[j]
                adj[u].add(v)
                adj[v].add(u)
    visited = [False] * n
    stack = [0]
    visited[0] = True
    count = 1
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if not visited[v]:
                visited[v] = True
                count += 1
                stack.append(v)
    return count == n


def verify_fold_hadamard_duality(
    gx: list[int], gz: list[int], sx: list[int], sz: list[int], tau: list[int], n: int
) -> bool:
    """Verify tau is an involution mapping row(G_X) <-> row(G_Z) and row(S_X) <-> row(S_Z)."""
    verify_permutation(tau, n)
    for q in range(n):
        if tau[tau[q]] != q:
            return False
    gx_img = [permute_mask(r, tau) for r in gx]
    gz_img = [permute_mask(r, tau) for r in gz]
    sx_img = [permute_mask(r, tau) for r in sx]
    sz_img = [permute_mask(r, tau) for r in sz]
    return (
        gf2_rowspace_equal(gx_img, gz)
        and gf2_rowspace_equal(gz_img, gx)
        and gf2_rowspace_equal(sx_img, sz)
        and gf2_rowspace_equal(sz_img, sx)
    )


def analyze_subsystem_code(
    gx: list[int],
    gz: list[int],
    sx_basis: list[int],
    sz_basis: list[int],
    n: int,
    aut_gens: list[list[int]],
    hadamard_tau: list[int] | None,
) -> dict[str, Any]:
    """From-scratch exact GF(2) verification of CSS subsystem parameters and invariants."""
    if not is_strict_int(n) or n < 1:
        raise ValueError(f"invalid n: {n!r}")
    if not gx or not gz:
        raise ValueError("G_X and G_Z must be non-empty")
    all_mask = (1 << n) - 1
    for r in gx + gz + sx_basis + sz_basis:
        if not is_strict_int(r) or r <= 0 or (r & ~all_mask) != 0:
            raise ValueError(f"invalid row bitmask: {r!r}")

    ker_gz = gf2_nullspace(gz, n)
    ker_gx = gf2_nullspace(gx, n)
    sx_exact = gf2_intersect(gx, ker_gz, n)
    sz_exact = gf2_intersect(gz, ker_gx, n)

    if not gf2_rowspace_equal(sx_basis, sx_exact):
        raise ValueError("provided S_X basis does not match exact center row(G_X) cap ker(G_Z)")
    if not gf2_rowspace_equal(sz_basis, sz_exact):
        raise ValueError("provided S_Z basis does not match exact center row(G_Z) cap ker(G_X)")
    if not gf2_orthogonal(sx_basis, gz):
        raise ValueError("S_X does not commute with G_Z")
    if not gf2_orthogonal(sz_basis, gx):
        raise ValueError("S_Z does not commute with G_X")
    if not gf2_orthogonal(sx_basis, sz_basis):
        raise ValueError("S_X does not commute with S_Z")

    rank_gx = gf2_rank(gx)
    rank_gz = gf2_rank(gz)
    rank_sx = gf2_rank(sx_basis)
    rank_sz = gf2_rank(sz_basis)
    g_x = rank_gx - rank_sx
    g_z = rank_gz - rank_sz
    if g_x != g_z:
        raise ValueError(f"symplectic gauge-qubit mismatch: {g_x} != {g_z}")
    k_x = n - rank_gx - rank_sz
    k_z = n - rank_gz - rank_sx
    k_s = n - rank_sx - rank_sz - g_x
    if not (k_x == k_z == k_s) or k_x < 1:
        raise ValueError(f"logical qubit inconsistency: ({k_x}, {k_z}, {k_s})")

    w_gx = max(r.bit_count() for r in gx)
    w_gz = max(r.bit_count() for r in gz)
    w_g = max(w_gx, w_gz)
    if w_g > 3:
        raise ValueError(f"gauge check weight exceeds 3: w_G={w_g}")

    deg_x = [0] * n
    deg_z = [0] * n
    for r in gx:
        for q in mask_to_support(r, n):
            deg_x[q] += 1
    for r in gz:
        for q in mask_to_support(r, n):
            deg_z[q] += 1
    deg_total = [deg_x[q] + deg_z[q] for q in range(n)]

    w_sx_vals = [r.bit_count() for r in sx_basis]
    w_sz_vals = [r.bit_count() for r in sz_basis]
    connected = verify_tanner_connected(gx, gz, n)

    for perm in aut_gens:
        if not verify_perm_preserves_rowspace(gx, perm, n):
            raise ValueError("automorphism does not preserve row(G_X)")
        if not verify_perm_preserves_rowspace(gz, perm, n):
            raise ValueError("automorphism does not preserve row(G_Z)")
        if not verify_perm_preserves_rowspace(sx_basis, perm, n):
            raise ValueError("automorphism does not preserve row(S_X)")
        if not verify_perm_preserves_rowspace(sz_basis, perm, n):
            raise ValueError("automorphism does not preserve row(S_Z)")

    has_fold_h = False
    if hadamard_tau is not None:
        if not verify_fold_hadamard_duality(gx, gz, sx_basis, sz_basis, hadamard_tau, n):
            raise ValueError("provided fold-transversal Hadamard tau failed exact rowspace duality check")
        has_fold_h = True

    return {
        "n": n,
        "k": k_x,
        "g": g_x,
        "rank_gx": rank_gx,
        "rank_gz": rank_gz,
        "rank_sx": rank_sx,
        "rank_sz": rank_sz,
        "num_gx_rows": len(gx),
        "num_gz_rows": len(gz),
        "num_sx_rows": len(sx_basis),
        "num_sz_rows": len(sz_basis),
        "w_gx": w_gx,
        "w_gz": w_gz,
        "w_g": w_g,
        "deg_gx_max": max(deg_x),
        "deg_gz_max": max(deg_z),
        "deg_g_max": max(deg_total),
        "w_sx_min": min(w_sx_vals),
        "w_sx_max": max(w_sx_vals),
        "w_sz_min": min(w_sz_vals),
        "w_sz_max": max(w_sz_vals),
        "w_s_max": max(max(w_sx_vals), max(w_sz_vals)),
        "tanner_connected": connected,
        "aut_gens_count": len(aut_gens),
        "aut_orbits": count_automorphism_orbits(n, aut_gens),
        "has_fold_hadamard": has_fold_h,
    }


def brute_force_css_distance(avoid_rows: list[int], check_rows: list[int], n: int) -> tuple[int, list[int]]:
    """Exhaustive exact CSS distance over ker(check_rows) \\ row(avoid_rows) for small codes."""
    ker = gf2_nullspace(check_rows, n)
    if len(ker) > 20:
        raise ValueError(f"ker dimension {len(ker)} too large for brute force")
    piv_avoid = gf2_rref_pivots(avoid_rows)
    best_w = n + 1
    best_v = 0
    for mask in range(1, 1 << len(ker)):
        v = 0
        m = mask
        idx = 0
        while m:
            if m & 1:
                v ^= ker[idx]
            m >>= 1
            idx += 1
        w = v.bit_count()
        if w < best_w and not gf2_in_rowspace(piv_avoid, v):
            best_w = w
            best_v = v
    if best_w > n:
        raise ValueError("no nontrivial logical operator found")
    return best_w, mask_to_support(best_v, n)


# ==================== Finite Group Tables ====================


def make_group_table(group_spec: dict[str, Any]) -> tuple[list[list[int]], list[int], bool]:
    """Build exact Cayley multiplication table, inverses, and abelian flag for a finite group."""
    kind = group_spec["kind"]
    if kind == "cyclic":
        ell = group_spec["order"]
        mul = [[(i + j) % ell for j in range(ell)] for i in range(ell)]
    elif kind == "abel2":
        a = group_spec["a"]
        b = group_spec["b"]
        g_ord = a * b
        mul = [[0] * g_ord for _ in range(g_ord)]
        for i in range(a):
            for j in range(b):
                for k in range(a):
                    for l_idx in range(b):
                        mul[i * b + j][k * b + l_idx] = ((i + k) % a) * b + ((j + l_idx) % b)
    elif kind == "dihedral":
        m = group_spec["m"]
        g_ord = 2 * m
        mul = [[0] * g_ord for _ in range(g_ord)]
        for b1 in range(2):
            for a1 in range(m):
                for b2 in range(2):
                    for a2 in range(m):
                        a3 = (a1 - a2) % m if b1 else (a1 + a2) % m
                        mul[b1 * m + a1][b2 * m + a2] = (b1 ^ b2) * m + a3
    elif kind == "Q8":
        mul = [
            [0, 1, 2, 3, 4, 5, 6, 7],
            [1, 0, 3, 2, 5, 4, 7, 6],
            [2, 3, 1, 0, 6, 7, 5, 4],
            [3, 2, 0, 1, 7, 6, 4, 5],
            [4, 5, 7, 6, 1, 0, 2, 3],
            [5, 4, 6, 7, 0, 1, 3, 2],
            [6, 7, 4, 5, 3, 2, 1, 0],
            [7, 6, 5, 4, 2, 3, 0, 1],
        ]
    elif kind == "A4":
        perms = [
            p
            for p in itertools.permutations(range(4))
            if sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4)) % 2 == 0
        ]
        idx_map = {p: i for i, p in enumerate(perms)}
        mul = [
            [idx_map[tuple(p1[p2[k]] for k in range(4))] for p2 in perms]
            for p1 in perms
        ]
    else:
        raise ValueError(f"unsupported group kind: {kind!r}")

    g_ord = len(mul)
    inv = [0] * g_ord
    for i in range(g_ord):
        found = -1
        for j in range(g_ord):
            if mul[i][j] == 0 and mul[j][i] == 0:
                found = j
                break
        if found < 0:
            raise ValueError(f"group table element {i} has no inverse")
        inv[i] = found
    is_abel = all(mul[i][j] == mul[j][i] for i in range(g_ord) for j in range(g_ord))
    return mul, inv, is_abel


def _deterministic_sparse_stabilizer_basis(
    h_other_rows: list[int],
    n_other: int,
    h_this_spec: list[list[list[int]]],
    c_a: int,
    c_b: int,
    mul_tab: list[list[int]],
    is_abel: bool,
    side: str,
    full_s: list[int],
    n: int,
) -> list[int]:
    """Deterministically extract a low-weight spanning basis of S_X or S_Z (zero floats)."""
    g_ord = len(mul_tab)
    target_rk = gf2_rank(full_s)
    rng = random.Random(20261208)
    s_pool: set[int] = set(full_s)

    if is_abel:
        ker = gf2_nullspace(h_other_rows, n_other)
        c_pool: set[int] = set(ker)
        cols = list(range(n_other))
        for _ in range(220):
            rng.shuffle(cols)
            mat = list(ker)
            r_idx = 0
            for c in cols:
                piv = -1
                for i in range(r_idx, len(mat)):
                    if (mat[i] >> c) & 1:
                        piv = i
                        break
                if piv < 0:
                    continue
                mat[r_idx], mat[piv] = mat[piv], mat[r_idx]
                pv = mat[r_idx]
                for i in range(len(mat)):
                    if i != r_idx and ((mat[i] >> c) & 1):
                        mat[i] ^= pv
                r_idx += 1
                if r_idx == len(mat):
                    break
            for v in mat:
                if v:
                    c_pool.add(v)
        cand_c = sorted(c_pool, key=lambda v: (v.bit_count(), v))
        for c_vec in cand_c[:120]:
            for row in h_this_spec:
                st = 0
                if side == "X":
                    for b in range(c_b):
                        for s in range(g_ord):
                            if (c_vec >> (b * g_ord + s)) & 1:
                                for col, e in row:
                                    st ^= 1 << ((b * c_a + col) * g_ord + mul_tab[e][s])
                else:
                    for a in range(c_a):
                        for s in range(g_ord):
                            if (c_vec >> (a * g_ord + s)) & 1:
                                for col, e in row:
                                    st ^= 1 << ((col * c_a + a) * g_ord + mul_tab[s][e])
                if st:
                    s_pool.add(st)

    s_cols = list(range(n))
    for _ in range(240):
        rng.shuffle(s_cols)
        mat = list(full_s)
        r_idx = 0
        for c in s_cols:
            piv = -1
            for i in range(r_idx, len(mat)):
                if (mat[i] >> c) & 1:
                    piv = i
                    break
            if piv < 0:
                continue
            mat[r_idx], mat[piv] = mat[piv], mat[r_idx]
            pv = mat[r_idx]
            for i in range(len(mat)):
                if i != r_idx and ((mat[i] >> c) & 1):
                    mat[i] ^= pv
            r_idx += 1
            if r_idx == len(mat):
                break
        for v in mat:
            if v:
                s_pool.add(v)

    piv_full = gf2_rref_pivots(full_s)
    valid = sorted(
        (v for v in s_pool if gf2_in_rowspace(piv_full, v)),
        key=lambda v: (v.bit_count(), v),
    )
    chosen: list[int] = []
    piv_sel: dict[int, int] = {}
    for v in valid:
        x = v
        while x:
            p = x.bit_length() - 1
            if p in piv_sel:
                x ^= piv_sel[p]
            else:
                piv_sel[p] = x
                chosen.append(v)
                break
        if len(chosen) == target_rk:
            break
    if len(chosen) != target_rk:
        raise RuntimeError(f"sparse stabilizer basis rank shortfall: {len(chosen)} != {target_rk}")
    return chosen


# ==================== Exact Code Family Constructors ====================


def build_bacon_shor(L: int) -> dict[str, Any]:
    n = L * L
    gx: list[int] = []
    gz: list[int] = []
    for r in range(L):
        for c in range(L - 1):
            gx.append((1 << (r * L + c)) | (1 << (r * L + c + 1)))
    for r in range(L - 1):
        for c in range(L):
            gz.append((1 << (r * L + c)) | (1 << ((r + 1) * L + c)))
    sx = [
        sum(1 << (r * L + c) for r in range(L)) ^ sum(1 << (r * L + c + 1) for r in range(L))
        for c in range(L - 1)
    ]
    sz = [
        sum(1 << (r * L + c) for c in range(L)) ^ sum(1 << ((r + 1) * L + c) for c in range(L))
        for r in range(L - 1)
    ]
    # Exact fold-transversal Hadamard: transpose (r, c) -> (c, r)
    tau = [c * L + r for r in range(L) for c in range(L)]
    # Exact row/col reflection automorphisms
    rev_r = [(L - 1 - r) * L + c for r in range(L) for c in range(L)]
    rev_c = [r * L + (L - 1 - c) for r in range(L) for c in range(L)]
    return {"n": n, "gx": gx, "gz": gz, "sx": sx, "sz": sz, "aut_gens": [rev_r, rev_c], "hadamard_tau": tau}


def build_bravyi_planar_ssc(L: int) -> dict[str, Any]:
    """Bravyi-Duclos-Cianci-Poulin-Suchara (arXiv:1207.1443v2) planar SSC [[3L^2-2L, 1, (L-1)^2, L]]."""
    p_cnt = L - 1
    nv = (p_cnt + 1) * (p_cnt + 1)
    nh = p_cnt * (p_cnt + 1)

    def iv(x: int, y: int) -> int:
        return x * (p_cnt + 1) + y

    def ih(x: int, y: int) -> int:
        return nv + x * (p_cnt + 1) + y

    def iev(x: int, y: int) -> int:
        return nv + nh + x * p_cnt + y

    n = nv + 2 * nh
    gx: list[int] = []
    gz: list[int] = []
    sx: list[int] = []
    sz: list[int] = []
    for x in range(p_cnt):
        for y in range(p_cnt):
            t1 = (1 << iv(x, y)) | (1 << ih(x, y)) | (1 << iev(x, y))
            t2 = (1 << iv(x + 1, y + 1)) | (1 << ih(x, y + 1)) | (1 << iev(x + 1, y))
            t3 = (1 << iv(x + 1, y)) | (1 << ih(x, y)) | (1 << iev(x + 1, y))
            t4 = (1 << iv(x, y + 1)) | (1 << ih(x, y + 1)) | (1 << iev(x, y))
            gx.extend([t1, t2])
            gz.extend([t3, t4])
            sx.append(t1 ^ t2)
            sz.append(t3 ^ t4)
    for x in range(p_cnt):
        b1 = (1 << iv(x + 1, 0)) | (1 << ih(x, 0))
        b2 = (1 << iv(x, p_cnt)) | (1 << ih(x, p_cnt))
        gx.extend([b1, b2])
        sx.extend([b1, b2])
    for y in range(p_cnt):
        b3 = (1 << iv(0, y)) | (1 << iev(0, y))
        b4 = (1 << iv(p_cnt, y + 1)) | (1 << iev(p_cnt, y))
        gz.extend([b3, b4])
        sz.extend([b3, b4])

    # Exact 180-degree rotation symmetry (x, y) -> (P-x, P-y)
    rot180 = [0] * n
    for x in range(p_cnt + 1):
        for y in range(p_cnt + 1):
            rot180[iv(x, y)] = iv(p_cnt - x, p_cnt - y)
    for x in range(p_cnt):
        for y in range(p_cnt + 1):
            rot180[ih(x, y)] = ih(p_cnt - 1 - x, p_cnt - y)
    for x in range(p_cnt + 1):
        for y in range(p_cnt):
            rot180[iev(x, y)] = iev(p_cnt - x, p_cnt - 1 - y)

    # Note: planar SSC ZX-duality is a 90-degree rotation (order 4), not an involution.
    return {"n": n, "gx": gx, "gz": gz, "sx": sx, "sz": sz, "aut_gens": [rot180], "hadamard_tau": None}


def build_bravyi_stc(L: int) -> dict[str, Any]:
    """Bravyi-Duclos-Cianci-Poulin-Suchara (arXiv:1207.1443v2) Subsystem Toric Code [[3L^2, 2, L^2, L]]."""
    def idx(blk: int, x: int, y: int) -> int:
        return blk * L * L + (x % L) * L + (y % L)

    n = 3 * L * L
    gx: list[int] = []
    gz: list[int] = []
    sx: list[int] = []
    sz: list[int] = []
    for x in range(L):
        for y in range(L):
            t1 = (1 << idx(0, x, y)) | (1 << idx(1, x, y)) | (1 << idx(2, x, y))
            t2 = (1 << idx(0, x + 1, y + 1)) | (1 << idx(1, x, y + 1)) | (1 << idx(2, x + 1, y))
            t3 = (1 << idx(0, x + 1, y)) | (1 << idx(1, x, y)) | (1 << idx(2, x + 1, y))
            t4 = (1 << idx(0, x, y + 1)) | (1 << idx(1, x, y + 1)) | (1 << idx(2, x, y))
            gx.extend([t1, t2])
            gz.extend([t3, t4])
            sx.append(t1 ^ t2)
            sz.append(t3 ^ t4)

    tx = [idx(blk, x + 1, y) for blk in range(3) for x in range(L) for y in range(L)]
    ty = [idx(blk, x, y + 1) for blk in range(3) for x in range(L) for y in range(L)]
    # Exact fold-transversal Hadamard: (V, H, Ev)@(x, y) -> (V(-y, -x), Ev(-y, -x-1), H(-y-1, -x))
    # Check directly: reflect x -> -x, y -> y?
    # SW(x,y)={V(x,y), H(x,y), Ev(x,y)} -> SE(-x-1,y)={V(-x,y), H(-x-1,y), Ev(-x,y)}!
    tau = [0] * n
    for x in range(L):
        for y in range(L):
            tau[idx(0, x, y)] = idx(0, -x, y)
            tau[idx(1, x, y)] = idx(1, -x - 1, y)
            tau[idx(2, x, y)] = idx(2, -x, y)

    return {"n": n, "gx": gx, "gz": gz, "sx": sx, "sz": sz, "aut_gens": [tx, ty], "hadamard_tau": tau}


def build_shp_simplex7() -> dict[str, Any]:
    """Weight-3 Subsystem Hypergraph Product of [7, 3, 4] simplex code with itself: [[49, 9, 16, 4]]."""
    h_cls = [sum(1 << ((i + s) % 7) for s in (0, 1, 3)) for i in range(7)]
    ker = gf2_nullspace(h_cls, 7)
    n = 49
    gx: list[int] = []
    gz: list[int] = []
    sx: list[int] = []
    sz: list[int] = []
    for a in range(7):
        for h in h_cls:
            m = 0
            for b in range(7):
                if (h >> b) & 1:
                    m |= 1 << (a * 7 + b)
            gx.append(m)
    for h in h_cls:
        for b in range(7):
            m = 0
            for a in range(7):
                if (h >> a) & 1:
                    m |= 1 << (a * 7 + b)
            gz.append(m)
    for c in ker:
        for h in h_cls:
            mx = 0
            mz = 0
            for a in range(7):
                if (c >> a) & 1:
                    for b in range(7):
                        if (h >> b) & 1:
                            mx |= 1 << (a * 7 + b)
            for a in range(7):
                if (h >> a) & 1:
                    for b in range(7):
                        if (c >> b) & 1:
                            mz |= 1 << (a * 7 + b)
            sx.append(mx)
            sz.append(mz)

    t1 = [((a + 1) % 7) * 7 + b for a in range(7) for b in range(7)]
    t2 = [a * 7 + ((b + 1) % 7) for a in range(7) for b in range(7)]
    tau = [b * 7 + a for a in range(7) for b in range(7)]
    return {"n": n, "gx": gx, "gz": gz, "sx": sx, "sz": sz, "aut_gens": [t1, t2], "hadamard_tau": tau}


def build_hb_hyp64_pgl25() -> dict[str, Any]:
    """Compact weight-3 {6, 4} Subsystem Hyperbolic code over PGL(2, 5): [[90, 12, 40, 3]], w_G=3, w_S=9."""
    p = 5
    mats: list[tuple[int, int, int, int]] = []
    idx_map: dict[tuple[int, int, int, int], int] = {}

    def canon(a: int, b: int, c: int, d: int) -> tuple[int, int, int, int]:
        a %= p
        b %= p
        c %= p
        d %= p
        for x in (a, b, c, d):
            if x != 0:
                inv_x = pow(x, p - 2, p)
                return ((a * inv_x) % p, (b * inv_x) % p, (c * inv_x) % p, (d * inv_x) % p)
        return (0, 0, 0, 0)

    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    if (a * d - b * c) % p != 0:
                        m = canon(a, b, c, d)
                        if m not in idx_map:
                            idx_map[m] = len(mats)
                            mats.append(m)
    id_i = idx_map[(1, 0, 0, 1)]
    mats[0], mats[id_i] = mats[id_i], mats[0]
    idx_map = {m: i for i, m in enumerate(mats)}
    n_elts = len(mats)
    mul = [
        [idx_map[canon(a1 * a2 + b1 * c2, a1 * b2 + b1 * d2, c1 * a2 + d1 * c2, c1 * b2 + d1 * d2)] for a2, b2, c2, d2 in mats]
        for a1, b1, c1, d1 in mats
    ]

    def order(g: int) -> int:
        cur = g
        k_ord = 1
        while cur != 0:
            cur = mul[cur][g]
            k_ord += 1
        return k_ord

    ords = [order(g) for g in range(n_elts)]
    gen_r = next(g for g in range(n_elts) if ords[g] == 6)
    chosen_s = -1
    col_map: list[int] = []
    for gen_s in range(n_elts):
        if ords[gen_s] != 4 or ords[mul[gen_r][gen_s]] != 2:
            continue
        seen = {0}
        st = [0]
        while st:
            u = st.pop()
            for gen in (gen_r, gen_s):
                v = mul[u][gen]
                if v not in seen:
                    seen.add(v)
                    st.append(v)
        if len(seen) != n_elts:
            continue
        col = [-1] * n_elts
        col[0] = 0
        q_bfs = [0]
        ok = True
        while q_bfs and ok:
            u = q_bfs.pop()
            for gen in (gen_r, gen_s):
                v = mul[u][gen]
                if col[v] == -1:
                    col[v] = col[u] ^ 1
                    q_bfs.append(v)
                elif col[v] != (col[u] ^ 1):
                    ok = False
                    break
        if ok:
            chosen_s = gen_s
            col_map = col
            break
    if chosen_s < 0:
        raise RuntimeError("failed to construct PGL(2,5) {6,4} regular map")

    rs_elt = mul[gen_r][chosen_s]

    def cosets(gen: int) -> tuple[list[int], int]:
        sn = [-1] * n_elts
        cid = 0
        for x in range(n_elts):
            if sn[x] != -1:
                continue
            cur = x
            while sn[cur] == -1:
                sn[cur] = cid
                cur = mul[cur][gen]
            cid += 1
        return sn, cid

    v_of, n_v = cosets(chosen_s)
    e_of, n_e = cosets(rs_elt)
    f_of, n_f = cosets(gen_r)
    n = n_v + n_e
    gx: list[int] = []
    gz: list[int] = []
    fx_acc = [0] * n_f
    fz_acc = [0] * n_f
    for g in range(n_elts):
        mask = (1 << v_of[g]) | (1 << (n_v + e_of[g])) | (1 << (n_v + e_of[mul[g][chosen_s]]))
        if col_map[g] == 0:
            gx.append(mask)
            fx_acc[f_of[g]] ^= mask
        else:
            gz.append(mask)
            fz_acc[f_of[g]] ^= mask

    # Left multiplication by even-color elements preserves X and Z gauges!
    even_gens = [mul[gen_r][gen_r], mul[chosen_s][chosen_s], mul[gen_r][chosen_s]]
    aut_gens: list[list[int]] = []
    for h_elt in even_gens:
        perm = [0] * n
        for g in range(n_elts):
            hg = mul[h_elt][g]
            perm[v_of[g]] = v_of[hg]
            perm[n_v + e_of[g]] = n_v + e_of[hg]
        aut_gens.append(perm)

    # Left multiplication by an odd-color involution swaps X <-> Z gauges (exact fold-transversal Hadamard!)
    odd_inv = next(
        (h_elt for h_elt in range(n_elts) if col_map[h_elt] == 1 and mul[h_elt][h_elt] == 0),
        -1,
    )
    tau: list[int] | None = None
    if odd_inv >= 0:
        tau_cand = [0] * n
        for g in range(n_elts):
            hg = mul[odd_inv][g]
            tau_cand[v_of[g]] = v_of[hg]
            tau_cand[n_v + e_of[g]] = n_v + e_of[hg]
        if verify_fold_hadamard_duality(gx, gz, fx_acc, fz_acc, tau_cand, n):
            tau = tau_cand

    return {"n": n, "gx": gx, "gz": gz, "sx": fx_acc, "sz": fz_acc, "aut_gens": aut_gens, "hadamard_tau": tau}


def build_w3slp(spec: dict[str, Any]) -> dict[str, Any]:
    """Construct a Weight-3 Group-Algebra Subsystem Lifted Product (W3SLP) code."""
    group_spec = spec["group"]
    mul_tab, inv_tab, is_abel = make_group_table(group_spec)
    g_ord = len(mul_tab)
    c_a = spec["c_a"]
    c_b = spec["c_b"]
    h_a: list[list[list[int]]] = spec["H_A"]
    h_b: list[list[list[int]]] = spec["H_B"]
    n = c_a * c_b * g_ord

    gx: list[int] = []
    gz: list[int] = []
    for b in range(c_b):
        for row in h_a:
            for s in range(g_ord):
                mask = 0
                for col, e in row:
                    mask ^= 1 << ((b * c_a + col) * g_ord + mul_tab[e][s])
                gx.append(mask)
    for row in h_b:
        for a in range(c_a):
            for s in range(g_ord):
                mask = 0
                for col, e in row:
                    mask ^= 1 << ((col * c_a + a) * g_ord + mul_tab[s][e])
                gz.append(mask)

    sx_full = gf2_intersect(gx, gf2_nullspace(gz, n), n)
    sz_full = gf2_intersect(gz, gf2_nullspace(gx, n), n)

    hb_rows: list[int] = []
    for row in h_b:
        for s in range(g_ord):
            m = 0
            for col, e in row:
                m ^= 1 << (col * g_ord + mul_tab[s][e])
            hb_rows.append(m)
    ha_rows: list[int] = []
    for row in h_a:
        for s in range(g_ord):
            m = 0
            for col, e in row:
                m ^= 1 << (col * g_ord + mul_tab[e][s])
            ha_rows.append(m)

    sx_sp = _deterministic_sparse_stabilizer_basis(hb_rows, c_b * g_ord, h_a, c_a, c_b, mul_tab, is_abel, "X", sx_full, n)
    sz_sp = _deterministic_sparse_stabilizer_basis(ha_rows, c_a * g_ord, h_b, c_a, c_b, mul_tab, is_abel, "Z", sz_full, n)

    # Center Z(G) acts freely by simultaneous CSS automorphisms of BOTH G_X and G_Z
    center = [ge for ge in range(1, g_ord) if all(mul_tab[ge][h] == mul_tab[h][ge] for h in range(g_ord))]
    aut_gens: list[list[int]] = []
    for ge in center[:6]:
        perm = [
            (b * c_a + a) * g_ord + mul_tab[ge][s]
            for b in range(c_b)
            for a in range(c_a)
            for s in range(g_ord)
        ]
        aut_gens.append(perm)

    # Check exact depth-1 fold-transversal Hadamard duality when c_a == c_b
    tau: list[int] | None = None
    if c_a == c_b:
        tau_id = [(a * c_a + b) * g_ord + s for b in range(c_b) for a in range(c_a) for s in range(g_ord)]
        tau_inv = [(a * c_a + b) * g_ord + inv_tab[s] for b in range(c_b) for a in range(c_a) for s in range(g_ord)]
        if verify_fold_hadamard_duality(gx, gz, sx_sp, sz_sp, tau_id, n):
            tau = tau_id
        elif verify_fold_hadamard_duality(gx, gz, sx_sp, sz_sp, tau_inv, n):
            tau = tau_inv

    return {"n": n, "gx": gx, "gz": gz, "sx": sx_sp, "sz": sz_sp, "aut_gens": aut_gens, "hadamard_tau": tau}


def build_code_from_spec(code_spec: dict[str, Any]) -> dict[str, Any]:
    family = code_spec["family"]
    params = code_spec["params"]
    if family == "bacon_shor":
        return build_bacon_shor(params["L"])
    if family == "bravyi_planar_ssc":
        return build_bravyi_planar_ssc(params["L"])
    if family == "bravyi_stc":
        return build_bravyi_stc(params["L"])
    if family == "shp_simplex7":
        return build_shp_simplex7()
    if family == "hb_hyp64_pgl25":
        return build_hb_hyp64_pgl25()
    if family == "w3slp":
        return build_w3slp(params)
    raise ValueError(f"unknown code family: {family!r}")


# ==================== Canonical Roster (8 Baselines + 12 New Frontier Codes) ====================


def get_code_catalog() -> list[dict[str, Any]]:
    """Return the exact deterministic catalog of 8 published baselines and 12 new W3SLP frontier codes."""
    return [
        # ---- 8 Published Subsystem Baselines ----
        {
            "code_id": "BS_L4",
            "role": "baseline",
            "family": "bacon_shor",
            "label": "Bacon-Shor L=4 (w_G=2)",
            "source_ref": "bacon_2006; bravyi_2011",
            "params": {"L": 4},
        },
        {
            "code_id": "BS_L5",
            "role": "baseline",
            "family": "bacon_shor",
            "label": "Bacon-Shor L=5 (w_G=2)",
            "source_ref": "bacon_2006; bravyi_2011",
            "params": {"L": 5},
        },
        {
            "code_id": "SSC_L3",
            "role": "baseline",
            "family": "bravyi_planar_ssc",
            "label": "Bravyi Planar Subsystem Surface L=3 (w_G=3)",
            "source_ref": "bravyi_et_al_2013",
            "params": {"L": 3},
        },
        {
            "code_id": "SSC_L5",
            "role": "baseline",
            "family": "bravyi_planar_ssc",
            "label": "Bravyi Planar Subsystem Surface L=5 (w_G=3)",
            "source_ref": "bravyi_et_al_2013",
            "params": {"L": 5},
        },
        {
            "code_id": "STC_L3",
            "role": "baseline",
            "family": "bravyi_stc",
            "label": "Bravyi Subsystem Toric L=3 (w_G=3)",
            "source_ref": "bravyi_et_al_2013",
            "params": {"L": 3},
        },
        {
            "code_id": "STC_L5",
            "role": "baseline",
            "family": "bravyi_stc",
            "label": "Bravyi Subsystem Toric L=5 (w_G=3)",
            "source_ref": "bravyi_et_al_2013",
            "params": {"L": 5},
        },
        {
            "code_id": "SHP_Simplex7",
            "role": "baseline",
            "family": "shp_simplex7",
            "label": "Weight-3 SHP [7,3,4]x[7,3,4] (w_G=3)",
            "source_ref": "bacon_casaccino_2006; li_yoder_2020",
            "params": {},
        },
        {
            "code_id": "HB_Hyp64_PGL25",
            "role": "baseline",
            "family": "hb_hyp64_pgl25",
            "label": "Higgott-Breuckmann {6,4} PGL(2,5) Hyperbolic (w_G=3)",
            "source_ref": "higgott_breuckmann_2021",
            "params": {},
        },
        # ---- 12 Mutually Non-Dominated New Weight-3 Gauge Subsystem qLDPC Frontier Codes ----
        {
            "code_id": "W3SLP_C5_45",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP C_5 2x3 [[45, 8, 17, 4]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "cyclic", "name": "C5", "order": 5},
                "r_a": 2,
                "c_a": 3,
                "r_b": 2,
                "c_b": 3,
                "H_A": [[[1, 3], [2, 0], [0, 4]], [[2, 3], [1, 2], [0, 1]]],
                "H_B": [[[0, 0], [2, 2], [1, 4]], [[0, 4], [2, 3], [1, 2]]],
            },
        },
        {
            "code_id": "W3SLP_D3_54",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP D_3 2x3 [[54, 10, 19, 4]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "dihedral", "name": "D3", "m": 3, "order": 6},
                "r_a": 2,
                "c_a": 3,
                "r_b": 2,
                "c_b": 3,
                "H_A": [[[1, 4], [0, 5], [2, 4]], [[2, 4], [1, 5], [0, 1]]],
                "H_B": [[[2, 4], [1, 3], [0, 1]], [[2, 4], [0, 0], [1, 4]]],
            },
        },
        {
            "code_id": "W3SLP_Q8_72",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP Q_8 2x3 [[72, 10, 28, 6]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "Q8", "name": "Q8", "order": 8},
                "r_a": 2,
                "c_a": 3,
                "r_b": 2,
                "c_b": 3,
                "H_A": [[[0, 2], [2, 0], [1, 5]], [[2, 5], [0, 1], [1, 4]]],
                "H_B": [[[0, 3], [2, 0], [1, 4]], [[2, 4], [0, 1], [1, 5]]],
            },
        },
        {
            "code_id": "W3SLP_C4xC3_108",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP C_4xC_3 2x3 [[108, 14, 44, 6]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "abel2", "name": "C4xC3", "a": 4, "b": 3, "order": 12},
                "r_a": 2,
                "c_a": 3,
                "r_b": 2,
                "c_b": 3,
                "H_A": [[[2, 0], [1, 8], [0, 2]], [[1, 4], [2, 9], [0, 1]]],
                "H_B": [[[2, 0], [1, 8], [0, 2]], [[1, 4], [2, 9], [0, 1]]],
            },
        },
        {
            "code_id": "W3SLP_C13_117",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP C_13 2x3 [[117, 16, 49, 6]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "cyclic", "name": "C13", "order": 13},
                "r_a": 2,
                "c_a": 3,
                "r_b": 2,
                "c_b": 3,
                "H_A": [[[0, 7], [1, 10], [2, 1]], [[2, 0], [1, 3], [0, 8]]],
                "H_B": [[[0, 1], [2, 11], [1, 6]], [[1, 4], [2, 5], [0, 9]]],
            },
        },
        {
            "code_id": "W3SLP_Q8_128",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP Q_8 3x4 [[128, 9, 69, 7]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "Q8", "name": "Q8", "order": 8},
                "r_a": 3,
                "c_a": 4,
                "r_b": 3,
                "c_b": 4,
                "H_A": [[[1, 6], [3, 1], [0, 3]], [[2, 3], [1, 1], [0, 7]], [[1, 6], [0, 6], [2, 6]]],
                "H_B": [[[1, 3], [2, 0], [3, 6]], [[0, 4], [3, 4], [1, 7]], [[3, 7], [0, 7], [2, 0]]],
            },
        },
        {
            "code_id": "W3SLP_C15_135",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP C_15 2x3 [[135, 18, 57, 6]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "cyclic", "name": "C15", "order": 15},
                "r_a": 2,
                "c_a": 3,
                "r_b": 2,
                "c_b": 3,
                "H_A": [[[2, 9], [1, 2], [0, 8]], [[0, 12], [1, 3], [2, 2]]],
                "H_B": [[[2, 1], [1, 10], [0, 5]], [[2, 4], [0, 6], [1, 10]]],
            },
        },
        {
            "code_id": "W3SLP_C10_160",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP C_10 3x4 [[160, 12, 84, 7]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "cyclic", "name": "C10", "order": 10},
                "r_a": 3,
                "c_a": 4,
                "r_b": 3,
                "c_b": 4,
                "H_A": [[[2, 9], [0, 2], [1, 9]], [[2, 0], [1, 3], [0, 2]], [[3, 1], [0, 2], [2, 8]]],
                "H_B": [[[2, 9], [0, 2], [1, 9]], [[2, 0], [1, 3], [0, 2]], [[3, 1], [0, 2], [2, 8]]],
            },
        },
        {
            "code_id": "W3SLP_C6xC3_162",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP C_6xC_3 2x3 [[162, 22, 67, 6]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "abel2", "name": "C6xC3", "a": 6, "b": 3, "order": 18},
                "r_a": 2,
                "c_a": 3,
                "r_b": 2,
                "c_b": 3,
                "H_A": [[[1, 17], [0, 13], [2, 1]], [[1, 14], [2, 13], [0, 3]]],
                "H_B": [[[0, 0], [1, 6], [2, 3]], [[1, 0], [2, 16], [0, 0]]],
            },
        },
        {
            "code_id": "W3SLP_C7_175",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP C_7 4x5 [[175, 13, 88, 8]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "cyclic", "name": "C7", "order": 7},
                "r_a": 4,
                "c_a": 5,
                "r_b": 4,
                "c_b": 5,
                "H_A": [
                    [[2, 3], [1, 1], [3, 6]],
                    [[0, 2], [3, 2], [4, 5]],
                    [[2, 1], [4, 5], [0, 5]],
                    [[0, 5], [1, 5], [2, 3]],
                ],
                "H_B": [
                    [[2, 3], [1, 1], [3, 6]],
                    [[0, 2], [3, 2], [4, 5]],
                    [[2, 1], [4, 5], [0, 5]],
                    [[0, 5], [1, 5], [2, 3]],
                ],
            },
        },
        {
            "code_id": "W3SLP_C21_189",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP C_21 2x3 [[189, 26, 77, 6]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "cyclic", "name": "C21", "order": 21},
                "r_a": 2,
                "c_a": 3,
                "r_b": 2,
                "c_b": 3,
                "H_A": [[[2, 7], [1, 1], [0, 9]], [[1, 18], [0, 17], [2, 18]]],
                "H_B": [[[2, 20], [0, 0], [1, 19]], [[2, 11], [1, 6], [0, 6]]],
            },
        },
        {
            "code_id": "W3SLP_C12_192",
            "role": "new_frontier",
            "family": "w3slp",
            "label": "W3SLP C_12 3x4 [[192, 16, 96, 8]]",
            "source_ref": "this_work",
            "params": {
                "group": {"kind": "cyclic", "name": "C12", "order": 12},
                "r_a": 3,
                "c_a": 4,
                "r_b": 3,
                "c_b": 4,
                "H_A": [[[2, 9], [0, 7], [3, 2]], [[0, 8], [1, 3], [2, 0]], [[2, 6], [3, 7], [1, 4]]],
                "H_B": [[[2, 9], [0, 7], [3, 2]], [[0, 8], [1, 3], [2, 0]], [[2, 6], [3, 7], [1, 4]]],
            },
        },
    ]


# ==================== Canonical Engine 1 Input Serialization ====================


def format_engine1_input(hx: list[int], hz: list[int], n: int, aut_gens: list[list[int]]) -> str:
    """Serialize a CSS instance (H_X, H_Z) + verified automorphisms into canonical Engine 1 text."""
    lines = [f"{n} {len(hx)} {len(hz)} {len(aut_gens)}"]
    for row in hx:
        supp = mask_to_support(row, n)
        lines.append(f"{len(supp)} " + " ".join(str(q) for q in supp))
    for row in hz:
        supp = mask_to_support(row, n)
        lines.append(f"{len(supp)} " + " ".join(str(q) for q in supp))
    for perm in aut_gens:
        lines.append(" ".join(str(q) for q in perm))
    return "\n".join(lines) + "\n"


def format_exactb_matrix(rows: list[int], n: int) -> str:
    lines = [f"{n} {len(rows)}"]
    for row in rows:
        supp = mask_to_support(row, n)
        lines.append(" ".join(str(q) for q in supp))
    return "\n".join(lines) + "\n"


def format_exactb_group(aut_gens: list[list[int]]) -> str:
    return "".join(" ".join(str(q) for q in perm) + "\n" for perm in aut_gens)


# ==================== Fail-Closed Engine 1 & Engine 2 Validators ====================


def verify_logical_witness(
    witness: list[int],
    expected_w: int,
    avoid_rows: list[int],
    check_rows: list[int],
    n: int,
    label: str,
) -> None:
    """Verify from scratch that witness has exact weight expected_w, commutes with check_rows, and is outside row(avoid_rows)."""
    if not isinstance(witness, list) or len(witness) != expected_w:
        raise ValueError(f"{label}: witness length mismatch ({len(witness) if isinstance(witness, list) else type(witness).__name__} != {expected_w})")
    if sorted(witness) != witness:
        raise ValueError(f"{label}: witness coordinates must be strictly sorted")
    mask = support_to_mask(witness, n)
    if mask.bit_count() != expected_w:
        raise ValueError(f"{label}: witness weight mismatch ({mask.bit_count()} != {expected_w})")
    for idx, chk in enumerate(check_rows):
        if (chk & mask).bit_count() & 1:
            raise ValueError(f"{label}: witness violates parity check row {idx}")
    piv_avoid = gf2_rref_pivots(avoid_rows)
    if gf2_in_rowspace(piv_avoid, mask):
        raise ValueError(f"{label}: witness is trivial (lies in avoided rowspace)")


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


def validate_engine1_sector(
    sec_obj: dict[str, Any],
    expected_side: str,
    expected_d: int,
    avoid_rows: list[int],
    check_rows: list[int],
    n: int,
    label: str,
) -> None:
    """Fail-closed validation of an Engine 1 sector result."""
    if not isinstance(sec_obj, dict):
        raise ValueError(f"{label}: sector object must be dict")
    if not strict_json_equal(sec_obj.get("side"), expected_side):
        raise ValueError(f"{label}: sector side mismatch ({sec_obj.get('side')!r} != {expected_side!r})")
    exact_d = sec_obj.get("exact_d")
    proven_lb = sec_obj.get("proven_lb")
    complete = sec_obj.get("complete")
    total_nodes = sec_obj.get("total_nodes")
    elapsed_ms = sec_obj.get("elapsed_ms")
    witness = sec_obj.get("witness")
    levels = sec_obj.get("levels")
    if not is_strict_int(exact_d) or exact_d != expected_d:
        raise ValueError(f"{label}: exact_d mismatch ({exact_d!r} != {expected_d})")
    if not is_strict_int(proven_lb) or proven_lb != expected_d:
        raise ValueError(f"{label}: proven_lb mismatch ({proven_lb!r} != {expected_d})")
    if complete is not True:
        raise ValueError(f"{label}: sector not marked complete")
    if not is_strict_int(total_nodes) or total_nodes < 1:
        raise ValueError(f"{label}: total_nodes must be positive int")
    if not is_strict_int(elapsed_ms) or elapsed_ms < 0:
        raise ValueError(f"{label}: elapsed_ms must be non-negative int")
    if not isinstance(levels, list) or len(levels) != expected_d:
        raise ValueError(f"{label}: levels length {len(levels) if isinstance(levels, list) else type(levels).__name__} != expected_d={expected_d}")

    sum_nodes = 0
    saw_found = False
    prev_w = 0
    for lv in levels:
        w = lv["w"]
        if not is_strict_int(w) or w != prev_w + 1 or w > expected_d:
            raise ValueError(f"{label}: non-consecutive or out-of-range level w={w!r} (expected {prev_w + 1})")
        prev_w = w
        tasks = lv["tasks"]
        tasks_done = lv["tasks_done"]
        nodes = lv["nodes"]
        found = lv["found"]
        if not is_strict_int(tasks) or not is_strict_int(tasks_done) or not is_strict_int(nodes):
            raise ValueError(f"{label}: level counters must be strict ints")
        if tasks < 0 or tasks_done < 0 or tasks_done > tasks or nodes < 0:
            raise ValueError(f"{label}: invalid level counters")
        sum_nodes += nodes
        if w < expected_d:
            if found is not False:
                raise ValueError(f"{label}: unexpected witness found at w={w} < {expected_d}")
            if tasks > 0 and tasks_done != tasks:
                raise ValueError(f"{label}: incomplete task accounting at w={w}")
        else:
            if found is not True:
                raise ValueError(f"{label}: expected witness found at w={expected_d}")
            saw_found = True
    if not saw_found or prev_w != expected_d:
        raise ValueError(f"{label}: levels did not terminate with found=True at w={expected_d}")
    if sum_nodes != total_nodes:
        raise ValueError(f"{label}: level node sum {sum_nodes} != total_nodes {total_nodes}")
    verify_logical_witness(witness, expected_d, avoid_rows, check_rows, n, label)


def all_ones_in_rowspace(rows: list[int], n: int) -> bool:
    pivots = gf2_rref_pivots(rows)
    return gf2_in_rowspace(pivots, (1 << n) - 1)


def validate_exactb_run(
    rec: dict[str, Any],
    expected_side: str,
    expected_w: int,
    expected_found: str,
    avoid_rows: list[int],
    check_rows: list[int],
    n: int,
    label: str,
) -> None:
    """Fail-closed validation of a single-threaded pinned exactB.c run + WORD witness."""
    if not isinstance(rec, dict):
        raise ValueError(f"{label}: exactB run record must be dict")
    if not strict_json_equal(rec.get("side"), expected_side):
        raise ValueError(f"{label}: exactB side mismatch ({rec.get('side')!r} != {expected_side!r})")
    if not strict_json_equal(rec.get("W"), expected_w):
        raise ValueError(f"{label}: exactB W mismatch ({rec.get('W')!r} != {expected_w})")
    parity = all_ones_in_rowspace(check_rows, n)
    parity_skip = expected_found == "none" and parity and ((expected_w & 1) == 1)
    want_searched = expected_w - 1 if parity_skip else expected_w
    if not strict_json_equal(rec.get("searched"), want_searched):
        raise ValueError(f"{label}: exactB searched mismatch ({rec.get('searched')!r} != {want_searched})")
    if not strict_json_equal(rec.get("found"), expected_found):
        raise ValueError(f"{label}: exactB found mismatch ({rec.get('found')!r} != {expected_found!r})")
    if not strict_json_equal(rec.get("threads"), 1):
        raise ValueError(f"{label}: exactB threads must be 1, got {rec.get('threads')!r}")
    nodes = rec.get("nodes")
    generated = rec.get("generated")
    leaves = rec.get("leaves")
    min_chk_w = min(r.bit_count() for r in check_rows)
    if min_chk_w >= 3 and (expected_found == "yes" or want_searched >= 4):
        if not is_strict_int(nodes) or nodes < 1:
            raise ValueError(f"{label}: exactB nodes must be positive int (got {nodes!r})")
        if not is_strict_int(generated) or generated < 1:
            raise ValueError(f"{label}: exactB generated must be positive int (got {generated!r})")
    else:
        min_nodes = 1 if expected_found == "yes" else 0
        if not is_strict_int(nodes) or nodes < min_nodes:
            raise ValueError(f"{label}: exactB nodes invalid ({nodes!r})")
        if not is_strict_int(generated) or generated < 0:
            raise ValueError(f"{label}: exactB generated invalid ({generated!r})")
    if not is_strict_int(leaves) or leaves < (1 if expected_found == "yes" else 0) or leaves > nodes:
        raise ValueError(f"{label}: exactB leaves invalid ({leaves!r} for nodes={nodes!r})")

    concl = rec.get("conclusion")
    if not isinstance(concl, str):
        raise ValueError(f"{label}: exactB conclusion must be str")
    if expected_found == "none":
        want_concl = (
            f"CONCLUSION: no nontrivial {expected_side}-logical of weight <= {expected_w}, "
            f"d_{expected_side} >= {expected_w + 1}"
            + (" (parity)" if parity_skip else "")
        )
    else:
        want_concl = f"CONCLUSION: d_{expected_side} <= {expected_w}"
    if concl != want_concl:
        raise ValueError(f"{label}: exactB conclusion mismatch ({concl!r} != {want_concl!r})")

    res_line = rec.get("result_line")
    if not isinstance(res_line, str):
        raise ValueError(f"{label}: result_line must be str")
    m = _EXACTB_RESULT_RE.match(res_line)
    if m is None:
        raise ValueError(f"{label}: result_line malformed: {res_line!r}")
    if m.group(1) != expected_side:
        raise ValueError(f"{label}: result_line side mismatch")
    if int(m.group(2)) != expected_w or int(m.group(3)) != want_searched:
        raise ValueError(f"{label}: result_line W/searched mismatch")
    if m.group(4) != expected_found:
        raise ValueError(f"{label}: result_line found mismatch")
    if int(m.group(5)) != nodes or int(m.group(6)) != generated or int(m.group(7)) != leaves or int(m.group(8)) != 1:
        raise ValueError(f"{label}: result_line counters mismatch record fields")

    word_line = rec.get("word_line")
    witness = rec.get("witness")
    if expected_found == "none":
        if word_line is not None or witness is not None:
            raise ValueError(f"{label}: unexpected word_line/witness when found=none")
    else:
        if not isinstance(word_line, str):
            raise ValueError(f"{label}: missing word_line when found=yes")
        parsed_coords = parse_exactb_word_line(word_line, expected_w, label)
        if not strict_json_equal(witness, parsed_coords):
            raise ValueError(f"{label}: exactB witness does not match parsed WORD line")
        verify_logical_witness(witness, expected_w, avoid_rows, check_rows, n, label)


def check_pareto_non_dominated(entries: list[dict[str, Any]]) -> None:
    """Verify every new frontier code is mutually non-dominated in (n, k, d_dressed)."""
    for i, a in enumerate(entries):
        na, ka, da = a["n"], a["k"], a["d_dressed"]
        for j, b in enumerate(entries):
            if i == j:
                continue
            nb, kb, db = b["n"], b["k"], b["d_dressed"]
            if nb <= na and kb >= ka and db >= da and (nb < na or kb > ka or db > da):
                raise ValueError(
                    f"frontier code {a['code_id']} [[{na},{ka},{da}]] is dominated by "
                    f"{b['code_id']} [[{nb},{kb},{db}]]"
                )
