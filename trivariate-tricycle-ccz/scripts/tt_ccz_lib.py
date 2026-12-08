"""Exact algebraic library for Trivariate Tricycle (TT) CSS qLDPC codes and constant-depth CCZ gates.

Zero floating-point arithmetic, zero ``assert`` statements, strict JSON parsing
(rejecting duplicate keys, NaN/Infinity, and floating-point literals), and
exact GF(2) verification of:
  1. Length-3 Koszul chain complex (H_X, H_Z, M_Z), CSS orthogonality H_X H_Z^T = 0,
     Z-metacheck identity M_Z H_Z = 0, exact ranks, k, check weights, and Tanner connectivity.
  2. Translation automorphism generators preserving H_X and H_Z.
  3. Constant-depth physical CCZ circuits across 3 code blocks from:
       - Jacob-McLauchlan-Browne cup product (arXiv:2508.08191v3, Eq. (E21)),
       - Symmetric Triple Cup Product (STCP, arXiv:2508.10714v2, Prop. 5 / Eq. (58),
         with code-space invariance from Props. 3-4 / Eqs. (52)-(54)), including
         our generalized Shift-Doubled STCP condition (a_in = f, a_out = u*f with
         empty free set for any polynomial f with supp(f) disjoint from supp(u*f)).
  4. Explicit constant-depth qubit-disjoint layer schedule (proving every qubit in
     every code block participates in at most one CCZ gate per layer).
  5. Exact code-space preservation on EVERY X-stabilizer generator in EVERY block
     (u^T M_s v = 0 mod 2 for all u, v in ker(H_Z)).
  6. Exact logical CCZ trilinear tensor T(a, b, c) mod 2, stabilizer-shift invariance,
     and explicit decoupled parallel logical CCZ triples (K_CCZ lower bound verified
     directly over GF(2)).
  7. Fail-closed validators for Engine 1 (scripts/certify_tt_ccz_exact.c) and
     Engine 2 (pinned third-party exactB.c).
"""

from __future__ import annotations

import hashlib
import itertools
import json
import os
import re
import tempfile
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
from typing import Any

EXACTB_EXPECTED_SHA256 = "e793e5b34eb60098f9ff72d02f6608e4a7f5975fc8e4f02ada8b5213ad0ae1a1"
EXACTB_REPO = "https://github.com/TimoKellerMath/quantum-error-correction"
EXACTB_COMMIT = "2a15e549f6f49b58a0dbcfe34f32d3c05534be18"

_EXACTB_RESULT_RE = re.compile(
    r"^RESULT side=([ZX]) W=(\d+) searched=(\d+) found=(none|yes) "
    r"nodes=(\d+) generated=(\d+) leaves=(\d+) threads=(\d+)$"
)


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
    # Validate round-trip strictness before writing
    loads_strict_json(text)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=".tt_tmp_", dir=str(path.parent))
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
    fd, tmp_name = tempfile.mkstemp(prefix=".tt_tmp_", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp_name, path)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise


def fmt_fraction_dec(num: int, den: int, places: int = 3) -> str:
    """Exact decimal rounding of Fraction(num, den) to `places` decimal digits (zero floats)."""
    if not is_strict_int(num) or not is_strict_int(den) or den <= 0:
        raise ValueError("num and positive den must be strict ints")
    neg = num < 0
    a = -num if neg else num
    scale = 10**places
    scaled_num = a * scale
    q, r = divmod(scaled_num, den)
    if 2 * r >= den:
        q += 1
    ip, fp = divmod(q, scale)
    sign = "-" if neg and (ip != 0 or fp != 0) else ""
    return f"{sign}{ip}.{fp:0{places}d}"


def fmt_fraction_exact(num: int, den: int) -> str:
    fr = Fraction(num, den)
    if fr.denominator == 1:
        return str(fr.numerator)
    return f"{fr.numerator}/{fr.denominator}"


# ==================== Group Algebra C_l x C_m x C_p ====================

def validate_dims(dims: list[int] | tuple[int, int, int]) -> tuple[int, int, int]:
    if len(dims) != 3 or not all(is_strict_int(d) and d >= 1 for d in dims):
        raise ValueError(f"invalid group dimensions: {dims!r}")
    return (int(dims[0]), int(dims[1]), int(dims[2]))


def g_idx(e: tuple[int, int, int], dims: tuple[int, int, int]) -> int:
    l, m, p = dims
    return (e[0] % l) * (m * p) + (e[1] % m) * p + (e[2] % p)


def idx_g(idx: int, dims: tuple[int, int, int]) -> tuple[int, int, int]:
    _, m, p = dims
    x = idx // (m * p)
    rem = idx % (m * p)
    return (x, rem // p, rem % p)


def g_add(e1: tuple[int, int, int], e2: tuple[int, int, int], dims: tuple[int, int, int]) -> tuple[int, int, int]:
    return ((e1[0] + e2[0]) % dims[0], (e1[1] + e2[1]) % dims[1], (e1[2] + e2[2]) % dims[2])


def g_neg(e: tuple[int, int, int], dims: tuple[int, int, int]) -> tuple[int, int, int]:
    return ((-e[0]) % dims[0], (-e[1]) % dims[1], (-e[2]) % dims[2])


def normalize_terms(raw_terms: list[list[int]] | list[tuple[int, int, int]], dims: tuple[int, int, int]) -> list[tuple[int, int, int]]:
    out: set[tuple[int, int, int]] = set()
    for t in raw_terms:
        if len(t) != 3 or not all(is_strict_int(v) for v in t):
            raise ValueError(f"invalid monomial tuple: {t!r}")
        e = (int(t[0]) % dims[0], int(t[1]) % dims[1], int(t[2]) % dims[2])
        if e in out:
            raise ValueError(f"duplicate monomial in polynomial: {e!r}")
        out.add(e)
    return sorted(out)


def format_poly(terms: list[tuple[int, int, int]]) -> str:
    if not terms:
        return "0"
    parts: list[str] = []
    for ix, iy, iz in sorted(terms):
        if ix == 0 and iy == 0 and iz == 0:
            parts.append("1")
            continue
        tok = ""
        if ix:
            tok += "x" if ix == 1 else f"x^{ix}"
        if iy:
            tok += "y" if iy == 1 else f"y^{iy}"
        if iz:
            tok += "z" if iz == 1 else f"z^{iz}"
        parts.append(tok)
    return " + ".join(parts)


def is_tanner_connected(
    dims: tuple[int, int, int],
    poly_a: list[tuple[int, int, int]],
    poly_b: list[tuple[int, int, int]],
    poly_c: list[tuple[int, int, int]],
) -> bool:
    order = dims[0] * dims[1] * dims[2]
    gens: set[tuple[int, int, int]] = set()
    for poly in (poly_a, poly_b, poly_c):
        if not poly:
            continue
        p0 = poly[0]
        for t in poly[1:]:
            gens.add(g_add(t, g_neg(p0, dims), dims))
    vis = {(0, 0, 0)}
    stack = [(0, 0, 0)]
    while stack:
        u = stack.pop()
        for g in gens:
            v = g_add(u, g, dims)
            if v not in vis:
                vis.add(v)
                stack.append(v)
    return len(vis) == order


# ==================== GF(2) Exact Bitmask Linear Algebra ====================

def gf2_basis(masks: list[int]) -> dict[int, int]:
    bas: dict[int, int] = {}
    for m in masks:
        v = m
        while v:
            p = v.bit_length() - 1
            if p in bas:
                v ^= bas[p]
            else:
                bas[p] = v
                break
    return bas


def gf2_in_span(v: int, bas: dict[int, int]) -> bool:
    x = v
    while x:
        p = x.bit_length() - 1
        if p in bas:
            x ^= bas[p]
        else:
            return False
    return True


def all_ones_in_rowspace(masks: list[int], n: int) -> bool:
    return gf2_in_span((1 << n) - 1, gf2_basis(masks))


def gf2_nullspace(masks: list[int], n: int) -> list[int]:
    pivots: dict[int, int] = {}
    for m in masks:
        v = m
        while v:
            p = v.bit_length() - 1
            if p in pivots:
                v ^= pivots[p]
            else:
                for q in sorted(pivots.keys(), reverse=True):
                    if (v >> q) & 1:
                        v ^= pivots[q]
                for q in list(pivots.keys()):
                    if (pivots[q] >> p) & 1:
                        pivots[q] ^= v
                pivots[p] = v
                break
    piv_cols = set(pivots.keys())
    ker: list[int] = []
    for fc in range(n):
        if fc not in piv_cols:
            vec = 1 << fc
            for pc, row in pivots.items():
                if (row >> fc) & 1:
                    vec |= 1 << pc
            ker.append(vec)
    return ker


# ==================== Length-3 Koszul Chain Complex Builder ====================

def build_tt_chain_complex(
    dims: tuple[int, int, int],
    poly_a: list[tuple[int, int, int]],
    poly_b: list[tuple[int, int, int]],
    poly_c: list[tuple[int, int, int]],
) -> dict[str, Any]:
    dims = validate_dims(dims)
    a = normalize_terms(poly_a, dims)
    b = normalize_terms(poly_b, dims)
    c = normalize_terms(poly_c, dims)
    if not a or not b or not c:
        raise ValueError("polynomials A, B, C must all be non-empty")

    g_ord = dims[0] * dims[1] * dims[2]
    n = 3 * g_ord

    hx: list[list[int]] = []
    for alpha in range(g_ord):
        ga = idx_g(alpha, dims)
        row = sorted(
            [g_idx(g_add(ga, t, dims), dims) for t in a]
            + [g_ord + g_idx(g_add(ga, t, dims), dims) for t in b]
            + [2 * g_ord + g_idx(g_add(ga, t, dims), dims) for t in c]
        )
        hx.append(row)

    hz: list[list[int]] = []
    # Za = [0 | C^T | B^T]
    for alpha in range(g_ord):
        ga = idx_g(alpha, dims)
        hz.append(sorted(
            [g_ord + g_idx(g_add(ga, g_neg(t, dims), dims), dims) for t in c]
            + [2 * g_ord + g_idx(g_add(ga, g_neg(t, dims), dims), dims) for t in b]
        ))
    # Zb = [C^T | 0 | A^T]
    for alpha in range(g_ord):
        ga = idx_g(alpha, dims)
        hz.append(sorted(
            [g_idx(g_add(ga, g_neg(t, dims), dims), dims) for t in c]
            + [2 * g_ord + g_idx(g_add(ga, g_neg(t, dims), dims), dims) for t in a]
        ))
    # Zc = [B^T | A^T | 0]
    for alpha in range(g_ord):
        ga = idx_g(alpha, dims)
        hz.append(sorted(
            [g_idx(g_add(ga, g_neg(t, dims), dims), dims) for t in b]
            + [g_ord + g_idx(g_add(ga, g_neg(t, dims), dims), dims) for t in a]
        ))

    # M_Z = [A^T | B^T | C^T] (g_ord x 3*g_ord), satisfying M_Z H_Z = 0 (mod 2)
    mz: list[list[int]] = []
    for alpha in range(g_ord):
        ga = idx_g(alpha, dims)
        mz.append(sorted(
            [g_idx(g_add(ga, g_neg(t, dims), dims), dims) for t in a]
            + [g_ord + g_idx(g_add(ga, g_neg(t, dims), dims), dims) for t in b]
            + [2 * g_ord + g_idx(g_add(ga, g_neg(t, dims), dims), dims) for t in c]
        ))

    hx_masks = [sum(1 << q for q in r) for r in hx]
    hz_masks = [sum(1 << q for q in r) for r in hz]
    mz_masks = [sum(1 << q for q in r) for r in mz]

    # Exact CSS orthogonality H_X H_Z^T = 0 (mod 2)
    for rx in hx_masks:
        for rz in hz_masks:
            if ((rx & rz).bit_count() & 1) != 0:
                raise ValueError("CSS orthogonality H_X H_Z^T = 0 failed")

    # Exact Z-metacheck identity M_Z H_Z = 0 (mod 2)
    for rm in mz:
        acc = 0
        for j in rm:
            acc ^= hz_masks[j]
        if acc != 0:
            raise ValueError("Z-metacheck identity M_Z H_Z = 0 failed")

    bx = gf2_basis(hx_masks)
    bz = gf2_basis(hz_masks)
    bm = gf2_basis(mz_masks)
    rank_x = len(bx)
    rank_z = len(bz)
    rank_m = len(bm)
    k = n - rank_x - rank_z
    if k <= 0:
        raise ValueError(f"TT code has non-positive k={k}")

    # Translation automorphism generators of G acting simultaneously on all 3 qubit blocks
    gens: list[list[int]] = []
    for axis, d in enumerate(dims):
        if d > 1:
            sh = [0, 0, 0]
            sh[axis] = 1
            shift = (sh[0], sh[1], sh[2])
            perm = [0] * n
            for blk in range(3):
                for alpha in range(g_ord):
                    perm[blk * g_ord + alpha] = blk * g_ord + g_idx(g_add(idx_g(alpha, dims), shift, dims), dims)
            gens.append(perm)

    # Verify automorphisms preserve row sets of H_X and H_Z
    hx_set = set(hx_masks)
    hz_set = set(hz_masks)
    for perm in gens:
        if len(set(perm)) != n:
            raise ValueError("automorphism generator is not a bijection")
        px = {sum(1 << perm[q] for q in r) for r in hx}
        pz = {sum(1 << perm[q] for q in r) for r in hz}
        if px != hx_set or pz != hz_set:
            raise ValueError("translation automorphism failed to preserve H_X or H_Z")

    return {
        "dims": list(dims),
        "group_order": g_ord,
        "n": n,
        "k": k,
        "rank_x": rank_x,
        "rank_z": rank_z,
        "rank_m": rank_m,
        "w_x": max(len(r) for r in hx),
        "w_z": max(len(r) for r in hz),
        "w_m": max(len(r) for r in mz),
        "z_check_weights": sorted({len(r) for r in hz}),
        "tanner_connected": is_tanner_connected(dims, a, b, c),
        "hx": hx,
        "hz": hz,
        "mz": mz,
        "hx_masks": hx_masks,
        "hz_masks": hz_masks,
        "mz_masks": mz_masks,
        "bx": bx,
        "bz": bz,
        "gens": gens,
    }


def format_prover_input(n: int, hx: list[list[int]], hz: list[list[int]], gens: list[list[int]]) -> str:
    lines = [f"{n} {len(hx)} {len(hz)} {len(gens)}"]
    for row in hx:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for row in hz:
        lines.append(f"{len(row)} " + " ".join(str(q) for q in row))
    for perm in gens:
        lines.append(" ".join(str(q) for q in perm))
    return "\n".join(lines) + "\n"


# ==================== Constant-Depth CCZ Construction & Exact Verification ====================

def _poly_prod_mod2(
    p1: list[tuple[int, int, int]],
    p2: list[tuple[int, int, int]],
    dims: tuple[int, int, int],
) -> list[tuple[int, int, int]]:
    acc: set[tuple[int, int, int]] = set()
    for t1 in p1:
        for t2 in p2:
            e = g_add(t1, t2, dims)
            if e in acc:
                acc.remove(e)
            else:
                acc.add(e)
    return sorted(acc)


def build_ccz_shift_triples(
    dims: tuple[int, int, int],
    q_in: list[list[tuple[int, int, int]]],
    q_out: list[list[tuple[int, int, int]]],
    method: str,
) -> list[tuple[int, int, int, tuple[int, int, int], tuple[int, int, int]]]:
    """Build translation-invariant CCZ shift triples (blk1, blk2, blk3, dq, dr) mod 2.

    Each triple generates |G| gates:
      CCZ(q(blk1, alpha), q(blk2, alpha + dq), q(blk3, alpha + dr)) for all alpha in G.
    """
    counts: dict[tuple[int, int, int, tuple[int, int, int], tuple[int, int, int]], int] = defaultdict(int)
    if method == "jacob_cup":
        # arXiv:2508.08191 Eq. (E21)-(E23)
        for q1, q2, q3 in itertools.permutations([0, 1, 2]):
            for t_2out in q_out[q2]:
                for t_1in in q_in[q1]:
                    d_beta = g_add(t_2out, g_neg(t_1in, dims), dims)
                    for t_1inp in q_in[q1]:
                        for t_2in in q_in[q2]:
                            for t_3out in q_out[q3]:
                                d_gamma = g_add(
                                    g_add(t_3out, g_neg(t_2in, dims), dims),
                                    g_add(t_1in, g_neg(t_1inp, dims), dims),
                                    dims,
                                )
                                d_gamma = g_add(d_gamma, d_beta, dims)
                                counts[(q1, q2, q3, d_beta, d_gamma)] ^= 1
    elif method in ("stcp", "shift_doubled_stcp"):
        # arXiv:2508.10714v2 Prop. 5 / Eq. (58) (invariance via Props. 3-4 / Eqs. (52)-(54)) + Shift-Doubled STCP condition
        for q1, q2, q3 in itertools.permutations([0, 1, 2]):
            sp_set = _poly_prod_mod2(q_out[q2], q_out[q3], dims)
            sq_set = _poly_prod_mod2(q_in[q1], q_out[q3], dims)
            sr_set = _poly_prod_mod2(q_in[q1], q_in[q2], dims)
            for sp in sp_set:
                for sq in sq_set:
                    dq = g_add(sp, g_neg(sq, dims), dims)
                    for sr in sr_set:
                        dr = g_add(sp, g_neg(sr, dims), dims)
                        counts[(q1, q2, q3, dq, dr)] ^= 1
    else:
        raise ValueError(f"unknown CCZ construction method: {method!r}")

    return sorted(triple for triple, parity in counts.items() if parity & 1)


def schedule_ccz_layers(
    dims: tuple[int, int, int],
    shift_triples: list[tuple[int, int, int, tuple[int, int, int], tuple[int, int, int]]],
) -> tuple[list[tuple[int, int, int]], list[list[int]]]:
    """Expand shift triples into physical CCZ gates and a constant-depth qubit-disjoint layer schedule.

    Each shift triple (q1, q2, q3, dq, dr) defines |G| qubit-disjoint gates touching
    block q1 of copy 1, block q2 of copy 2, and block q3 of copy 3.
    Grouping shift triples into cyclic triples {(0,1,2), (1,2,0), (2,0,1)} and
    {(0,2,1), (2,1,0), (1,0,2)} packs 3 disjoint block-permutations into ONE layer
    whenever available, achieving exact depth equal to the per-block degree!
    """
    g_ord = dims[0] * dims[1] * dims[2]
    by_perm: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    gates: list[tuple[int, int, int]] = []
    triple_gate_ranges: list[tuple[int, int]] = []

    for tidx, (q1, q2, q3, dq, dr) in enumerate(shift_triples):
        start = len(gates)
        for p_i in range(g_ord):
            gp = idx_g(p_i, dims)
            u = q1 * g_ord + p_i
            v = q2 * g_ord + g_idx(g_add(gp, dq, dims), dims)
            w = q3 * g_ord + g_idx(g_add(gp, dr, dims), dims)
            gates.append((u, v, w))
        triple_gate_ranges.append((start, len(gates)))
        by_perm[(q1, q2, q3)].append(tidx)

    # Pack shift-triples into qubit-disjoint parallel layers!
    # Two shift triples (q1,q2,q3,...) and (p1,p2,p3,...) are 100% qubit-disjoint iff q1!=p1, q2!=p2, q3!=p3.
    # First pair the two disjoint cyclic families:
    #   even: (0,1,2), (1,2,0), (2,0,1)
    #   odd:  (0,2,1), (2,1,0), (1,0,2)
    even_perms = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    odd_perms = [(0, 2, 1), (2, 1, 0), (1, 0, 2)]
    layers: list[list[int]] = []

    for family in (even_perms, odd_perms):
        max_len = max((len(by_perm[p]) for p in family), default=0)
        for slot in range(max_len):
            layer_gates: list[int] = []
            for p in family:
                if slot < len(by_perm[p]):
                    lo, hi = triple_gate_ranges[by_perm[p][slot]]
                    layer_gates.extend(range(lo, hi))
            if layer_gates:
                layers.append(layer_gates)

    return gates, layers


def verify_ccz_layer_schedule(n: int, gates: list[tuple[int, int, int]], layers: list[list[int]]) -> dict[str, int]:
    """Fail-closed check that `layers` partitions `gates` with EVERY qubit touched <= 1 time per layer."""
    if not gates or not layers:
        raise ValueError("CCZ gate list and layer schedule must be non-empty")
    seen_gates: set[int] = set()
    deg = [[0] * n for _ in range(3)]
    for li, layer in enumerate(layers):
        if not layer:
            raise ValueError(f"empty layer {li}")
        used0: set[int] = set()
        used1: set[int] = set()
        used2: set[int] = set()
        for gi in layer:
            if not is_strict_int(gi) or gi < 0 or gi >= len(gates):
                raise ValueError(f"invalid gate index {gi} in layer {li}")
            if gi in seen_gates:
                raise ValueError(f"duplicate gate index {gi} across layers")
            seen_gates.add(gi)
            u, v, w = gates[gi]
            if not (0 <= u < n and 0 <= v < n and 0 <= w < n):
                raise ValueError(f"qubit out of range in gate {(u, v, w)}")
            if u in used0 or v in used1 or w in used2:
                raise ValueError(f"qubit collision in layer {li} at gate {(u, v, w)}")
            used0.add(u)
            used1.add(v)
            used2.add(w)
            deg[0][u] += 1
            deg[1][v] += 1
            deg[2][w] += 1
    if len(seen_gates) != len(gates):
        raise ValueError(f"layer schedule covers {len(seen_gates)} != {len(gates)} gates")
    max_deg = max(max(d) for d in deg)
    return {
        "gate_count": len(gates),
        "circuit_depth": len(layers),
        "max_qubit_degree": max_deg,
    }


def _find_decoupled_ccz_triples(tensor: list[list[int]], k: int) -> list[list[int]]:
    """Find a greedy-plus-local-search set of mutually decoupled logical CCZ triples.

    A set S = [(a_t, b_t, c_t)]_{t=1..r} is mutually decoupled iff:
      1. All a_t are distinct, all b_t are distinct, all c_t are distinct.
      2. For every (t, s, u) in {0..r-1}^3:
           T[a_t][b_s] has bit c_u equal to 1 iff t == s == u!
    Initializing all non-participating logical qubits to |0> then implements
    EXACTLY r parallel, independent logical CCZ gates!
    """
    # Collect all (a, b, c) with T[a][b] bit c == 1
    ones: list[tuple[int, int, int]] = []
    for a in range(k):
        for b in range(k):
            mask = tensor[a][b]
            while mask:
                lb = mask & -mask
                c = lb.bit_length() - 1
                ones.append((a, b, c))
                mask ^= lb
    if not ones:
        return []

    def is_compatible(cur: list[tuple[int, int, int]], cand: tuple[int, int, int]) -> bool:
        ca, cb, cc = cand
        for ea, eb, ec in cur:
            if ca == ea or cb == eb or cc == ec:
                return False
        # Check all cross-triples involving cand with existing elements vanish mod 2
        for ea, eb, ec in cur:
            if ((tensor[ca][eb] >> ec) & 1) != 0:
                return False
            if ((tensor[ea][cb] >> ec) & 1) != 0:
                return False
            if ((tensor[ea][eb] >> cc) & 1) != 0:
                return False
            if ((tensor[ca][cb] >> ec) & 1) != 0:
                return False
            if ((tensor[ca][eb] >> cc) & 1) != 0:
                return False
            if ((tensor[ea][cb] >> cc) & 1) != 0:
                return False
            # Also check any triple combining two existing with cand
            for fa, fb, fc in cur:
                if fa == ea and fb == eb and fc == ec:
                    continue
                if ((tensor[ca][eb] >> fc) & 1) != 0:
                    return False
                if ((tensor[ea][cb] >> fc) & 1) != 0:
                    return False
                if ((tensor[ea][fb] >> cc) & 1) != 0:
                    return False
        return True

    # Deterministic degree-ordered greedy search from multiple starting triples
    # Sort triples by lowest interference degree first
    deg_a = [0] * k
    deg_b = [0] * k
    deg_c = [0] * k
    for a, b, c in ones:
        deg_a[a] += 1
        deg_b[b] += 1
        deg_c[c] += 1
    ordered = sorted(ones, key=lambda t: (deg_a[t[0]] + deg_b[t[1]] + deg_c[t[2]], t))

    best: list[tuple[int, int, int]] = []
    # Try starting from each of the first min(48, len(ordered)) lowest-degree triples
    limit = min(48, len(ordered))
    for start_idx in range(limit):
        cur = [ordered[start_idx]]
        for cand in ordered:
            if is_compatible(cur, cand):
                cur.append(cand)
        if len(cur) > len(best):
            best = cur
    return [[a, b, c] for a, b, c in best]


def verify_decoupled_triples(tensor: list[list[int]], k: int, triples: list[list[int]]) -> None:
    """Independently verify that `triples` are strictly decoupled parallel logical CCZ gates."""
    if not isinstance(triples, list) or not triples:
        raise ValueError("decoupled triples must be a non-empty list")
    as_set: set[int] = set()
    bs_set: set[int] = set()
    cs_set: set[int] = set()
    for t in triples:
        if not isinstance(t, list) or len(t) != 3 or not all(is_strict_int(x) and 0 <= x < k for x in t):
            raise ValueError(f"invalid triple {t!r}")
        if t[0] in as_set or t[1] in bs_set or t[2] in cs_set:
            raise ValueError(f"duplicate logical index in decoupled triples: {triples!r}")
        as_set.add(t[0])
        bs_set.add(t[1])
        cs_set.add(t[2])
    r = len(triples)
    for i in range(r):
        a = triples[i][0]
        for j in range(r):
            b = triples[j][1]
            for l in range(r):
                c = triples[l][2]
                val = (tensor[a][b] >> c) & 1
                want = 1 if (i == j and j == l) else 0
                if val != want:
                    raise ValueError(
                        f"decoupled triple violation at ({i},{j},{l}) -> ({a},{b},{c}): got {val}, want {want}"
                    )


def verify_ccz_exact(
    code: dict[str, Any],
    gates: list[tuple[int, int, int]],
    layers: list[list[int]],
    *,
    check_all_stabilizers: bool = True,
) -> dict[str, Any]:
    """100% exact GF(2) verification of code-space preservation, schedule, and logical CCZ tensor.

    Checks:
      1. Qubit-disjoint layer schedule covering `gates` with constant depth.
      2. Code-space preservation: for EVERY copy blk in {0,1,2} and EVERY X-stabilizer
         generator s in rows(H_X) (or verified row 0 + translation invariance if check_all_stabilizers=False;
         default True checks ALL |G| generators in ALL 3 copies!),
         u^T M_{blk, s} v = 0 (mod 2) for ALL u, v in basis(ker(H_Z)).
      3. Quotient logical X basis lx[0..k-1] of ker(H_Z)/row(H_X).
      4. Logical CCZ phase tensor T(a, b, c) mod 2 is NONZERO.
      5. Explicit stabilizer-shift invariance check: shifting lx[a] -> lx[a] ^ hx[0]
         leaves T(a, b, c) identically unchanged mod 2!
      6. Explicit decoupled parallel logical CCZ triples (K_CCZ_decoupled >= 1).
    """
    n = int(code["n"])
    k = int(code["k"])
    hx: list[list[int]] = code["hx"]
    hx_masks: list[int] = code["hx_masks"]
    hz_masks: list[int] = code["hz_masks"]
    bx: dict[int, int] = code["bx"]

    sched_stats = verify_ccz_layer_schedule(n, gates, layers)
    ker_hz = gf2_nullspace(hz_masks, n)
    if len(ker_hz) != n - int(code["rank_z"]):
        raise ValueError("ker(H_Z) dimension mismatch")

    # Pre-index gates by qubit for each copy so checking ALL X-stabilizers is super fast!
    inc_by_copy: list[list[list[tuple[int, int]]]] = [[[] for _ in range(n)] for _ in range(3)]
    for u, v, w in gates:
        inc_by_copy[0][u].append((v, w))
        inc_by_copy[1][v].append((u, w))
        inc_by_copy[2][w].append((u, v))

    # Precompute bitmasks of ker_hz vectors hitting each qubit
    n_ker = len(ker_hz)
    q_to_ker = [0] * n
    for idx_v, vec in enumerate(ker_hz):
        x = vec
        while x:
            lb = x & -x
            q_to_ker[lb.bit_length() - 1] |= 1 << idx_v
            x ^= lb

    rows_to_check = range(len(hx)) if check_all_stabilizers else range(1)
    generators_checked = 0
    for blk in range(3):
        inc = inc_by_copy[blk]
        for r_idx in rows_to_check:
            # Build M_s as row bitmasks (only for qubits appearing in M_s)
            row_m: dict[int, int] = {}
            for q in hx[r_idx]:
                for a, b in inc[q]:
                    row_m[a] = row_m.get(a, 0) ^ (1 << b)
            # Compute K * M_s * K^T (mod 2):
            # Equivalent to XOR over (a, b) with M_s[a, b] = 1 of outer product (q_to_ker[a], q_to_ker[b])!
            # Accumulate per ker-vector i in 0..n_ker-1: kmk[i] = XOR_{a in ker[i]} XOR_{b in row_m[a]} q_to_ker[b]
            # Even faster: for each a with non-zero row_m[a], compute target_ker = XOR_{b in row_m[a]} q_to_ker[b],
            # then XOR target_ker into kmk[i] for every i in q_to_ker[a]!
            kmk = [0] * n_ker
            for a, bmask in row_m.items():
                if not bmask:
                    continue
                ka = q_to_ker[a]
                if not ka:
                    continue
                tb = 0
                bm = bmask
                while bm:
                    lb = bm & -bm
                    tb ^= q_to_ker[lb.bit_length() - 1]
                    bm ^= lb
                if not tb:
                    continue
                x = ka
                while x:
                    lb = x & -x
                    kmk[lb.bit_length() - 1] ^= tb
                    x ^= lb
            if any(kmk):
                raise ValueError(f"CCZ circuit fails code-space preservation on copy {blk}, X-check {r_idx}")
            generators_checked += 1

    # Extract canonical quotient basis lx[0..k-1] for ker(H_Z) / row(H_X)
    lx: list[int] = []
    tmp_bas = dict(bx)
    for vec in ker_hz:
        w = vec
        while w:
            p = w.bit_length() - 1
            if p in tmp_bas:
                w ^= tmp_bas[p]
            else:
                tmp_bas[p] = w
                lx.append(vec)
                break
    if len(lx) != k:
        raise ValueError(f"logical X basis size mismatch: got {len(lx)}, expected {k}")

    def compute_tensor(basis_lx: list[int]) -> list[list[int]]:
        q_log = [0] * n
        for i in range(k):
            v = basis_lx[i]
            while v:
                lb = v & -v
                q_log[lb.bit_length() - 1] |= 1 << i
                v ^= lb
        tens = [[0] * k for _ in range(k)]
        for u, v, w in gates:
            ma = q_log[u]
            if not ma:
                continue
            mb = q_log[v]
            if not mb:
                continue
            mc = q_log[w]
            if not mc:
                continue
            aa = ma
            while aa:
                la = aa & -aa
                ia = la.bit_length() - 1
                aa ^= la
                bb = mb
                while bb:
                    lb = bb & -bb
                    tens[ia][lb.bit_length() - 1] ^= mc
                    bb ^= lb
        return tens

    tensor = compute_tensor(lx)
    nonzero_triples = sum(cell.bit_count() for row in tensor for cell in row)
    if nonzero_triples == 0:
        raise ValueError("CCZ circuit acts trivially (zero logical CCZ tensor)")

    # Explicit stabilizer-shift invariance check on every logical basis vector
    shifted_lx = [v ^ hx_masks[i % len(hx_masks)] for i, v in enumerate(lx)]
    tensor_shifted = compute_tensor(shifted_lx)
    if tensor_shifted != tensor:
        raise ValueError("logical CCZ tensor is NOT invariant under X-stabilizer shift")

    # Count participating logical qubits per copy
    active_c0 = sum(1 for a in range(k) if any(tensor[a][b] for b in range(k)))
    active_c1 = sum(1 for b in range(k) if any(tensor[a][b] for a in range(k)))
    active_c2_mask = 0
    for a in range(k):
        for b in range(k):
            active_c2_mask |= tensor[a][b]
    active_c2 = active_c2_mask.bit_count()

    decoupled = _find_decoupled_ccz_triples(tensor, k)
    verify_decoupled_triples(tensor, k, decoupled)

    return {
        "gate_count": sched_stats["gate_count"],
        "circuit_depth": sched_stats["circuit_depth"],
        "max_qubit_degree": sched_stats["max_qubit_degree"],
        "code_space_preserved": True,
        "x_generators_verified": generators_checked,
        "stabilizer_shift_invariant": True,
        "logical_tensor_nonzero_triples": nonzero_triples,
        "active_logical_qubits_per_copy": [active_c0, active_c1, active_c2],
        "decoupled_logical_ccz_count": len(decoupled),
        "decoupled_logical_ccz_triples": decoupled,
    }


# ==================== Dual-Prover Certificate Validators ====================

def validate_witness(
    wit: list[int],
    expected_w: int,
    n: int,
    chk_masks: list[int],
    own_basis: dict[int, int],
    label: str,
) -> None:
    if not isinstance(wit, list) or len(wit) != expected_w or len(set(wit)) != expected_w:
        raise ValueError(f"{label}: witness length/uniqueness mismatch")
    if not all(is_strict_int(q) and 0 <= q < n for q in wit):
        raise ValueError(f"{label}: witness qubit out of range")
    mask = sum(1 << q for q in wit)
    if any((mask & c).bit_count() & 1 for c in chk_masks):
        raise ValueError(f"{label}: witness fails opposite parity checks")
    if gf2_in_span(mask, own_basis):
        raise ValueError(f"{label}: witness lies inside own stabilizer rowspace")


def validate_engine1_run(
    raw: dict[str, Any],
    *,
    code: dict[str, Any],
    input_sha256: str,
    c_sha256: str,
    label: str,
) -> dict[str, Any]:
    if not isinstance(raw, dict):
        raise ValueError(f"{label}: Engine 1 run must be a dict")
    if raw.get("engine") != "certify_tt_ccz_exact":
        raise ValueError(f"{label}: unexpected Engine 1 name {raw.get('engine')!r}")
    expected_hdr = {
        "n": code["n"],
        "mx": len(code["hx"]),
        "mz": len(code["hz"]),
        "rank_x": code["rank_x"],
        "rank_z": code["rank_z"],
        "k": code["k"],
        "max_rw_x": code["w_x"],
        "max_rw_z": code["w_z"],
        "automorphism_gens": len(code["gens"]),
    }
    for key, want in expected_hdr.items():
        if not is_strict_int(raw.get(key)) or raw[key] != want:
            raise ValueError(f"{label}: Engine 1 {key} mismatch ({raw.get(key)!r} != {want!r})")
    if not is_strict_int(raw.get("automorphism_orbits")) or raw["automorphism_orbits"] < 1:
        raise ValueError(f"{label}: invalid automorphism_orbits")
    if raw.get("input_sha256") != input_sha256:
        raise ValueError(f"{label}: Engine 1 input_sha256 mismatch")
    if raw.get("c_source_sha256") != c_sha256:
        raise ValueError(f"{label}: Engine 1 c_source_sha256 mismatch")

    sym = raw.get("sym_mode")
    threads = raw.get("threads")
    split_depth = raw.get("split_depth")
    maxw = raw.get("maxw")
    if not is_strict_int(sym) or sym not in (0, 1):
        raise ValueError(f"{label}: invalid sym_mode {sym!r}")
    if not is_strict_int(threads) or not 1 <= threads <= 256:
        raise ValueError(f"{label}: invalid threads {threads!r}")
    if not is_strict_int(split_depth) or not 0 <= split_depth <= 10:
        raise ValueError(f"{label}: invalid split_depth {split_depth!r}")
    if not is_strict_int(maxw) or not 1 <= maxw <= 64:
        raise ValueError(f"{label}: invalid maxw {maxw!r}")

    sector_keys = {"side", "exact_d", "proven_lb", "complete", "total_nodes", "elapsed_ms", "witness", "levels"}
    level_keys = {"w", "tasks", "tasks_done", "nodes", "found", "elapsed_ms"}
    out_d: dict[str, int] = {}
    for side, chk_masks, own_basis in (("Z", code["hx_masks"], code["bz"]), ("X", code["hz_masks"], code["bx"])):
        sec = raw.get(f"sector_{side}")
        if not isinstance(sec, dict) or set(sec) != sector_keys:
            raise ValueError(f"{label}: sector_{side} malformed")
        if sec["side"] != side or sec["complete"] is not True:
            raise ValueError(f"{label}: sector_{side} incomplete")
        d, lb = sec["exact_d"], sec["proven_lb"]
        if not is_strict_int(d) or not is_strict_int(lb) or d <= 0 or d != lb or d > maxw:
            raise ValueError(f"{label}: sector_{side} invalid exact_d/proven_lb")
        if not is_strict_int(sec["elapsed_ms"]) or sec["elapsed_ms"] < 0:
            raise ValueError(f"{label}: sector_{side} invalid elapsed_ms")
        levels = sec["levels"]
        if not isinstance(levels, list) or len(levels) != d:
            raise ValueError(f"{label}: sector_{side} levels length mismatch")
        total = 0
        for idx, lv in enumerate(levels, start=1):
            if not isinstance(lv, dict) or set(lv) != level_keys or not is_strict_int(lv["w"]) or lv["w"] != idx:
                raise ValueError(f"{label}: sector_{side} malformed level {idx}")
            nodes, tasks, done, ms = lv["nodes"], lv["tasks"], lv["tasks_done"], lv["elapsed_ms"]
            if not all(is_strict_int(v) and v >= 0 for v in (nodes, tasks, done, ms)) or nodes <= 0:
                raise ValueError(f"{label}: sector_{side} invalid counters at w={idx}")
            total += nodes
            if idx < d:
                if lv["found"] is not False or done != tasks:
                    raise ValueError(f"{label}: sector_{side} incomplete or early hit at w={idx}")
            else:
                if lv["found"] is not True:
                    raise ValueError(f"{label}: sector_{side} missing witness at w=d")
        if not is_strict_int(sec["total_nodes"]) or sec["total_nodes"] != total:
            raise ValueError(f"{label}: sector_{side} total_nodes mismatch")
        validate_witness(sec["witness"], d, int(code["n"]), chk_masks, own_basis, f"{label}:{side}")
        out_d[side] = d

    return {
        "sym_mode": sym,
        "threads": threads,
        "split_depth": split_depth,
        "maxw": maxw,
        "exact_d_Z": out_d["Z"],
        "exact_d_X": out_d["X"],
        "sector_Z": raw["sector_Z"],
        "sector_X": raw["sector_X"],
    }


def validate_exactb_run(
    run: dict[str, Any],
    *,
    code_id: str,
    side: str,
    expected_w: int,
    expected: str,
    parity: bool,
) -> None:
    """Fail-closed validation for a single exactB cross-check run."""
    if not isinstance(run, dict):
        raise ValueError(f"{code_id}: exactB run must be a dict")
    if run.get("code_id") != code_id:
        raise ValueError(f"{code_id}: exactB code_id mismatch ({run.get('code_id')!r})")
    if run.get("side") != side or side not in ("Z", "X"):
        raise ValueError(f"{code_id}: exactB side mismatch ({run.get('side')!r} != {side!r})")
    if run.get("mode") != "translations":
        raise ValueError(f"{code_id}: exactB unexpected mode ({run.get('mode')!r})")
    w_val = run.get("W")
    if not is_strict_int(w_val) or w_val != expected_w or expected_w < 1:
        raise ValueError(f"{code_id}: exactB W mismatch ({w_val!r} != {expected_w!r})")
    if expected not in ("none", "yes"):
        raise ValueError(f"{code_id}: invalid expected token {expected!r}")
    if run.get("expected") != expected or run.get("found") != expected:
        raise ValueError(f"{code_id}: exactB expected/found mismatch")
    if run.get("agrees") is not True:
        raise ValueError(f"{code_id}: exactB agrees is not True")

    res_line = run.get("result")
    concl = run.get("conclusion")
    if not isinstance(res_line, str) or not isinstance(concl, str):
        raise ValueError(f"{code_id}: exactB result/conclusion must be strings")
    m = _EXACTB_RESULT_RE.match(res_line)
    if m is None:
        raise ValueError(f"{code_id}: exactB RESULT line malformed or incomplete: {res_line!r}")

    r_side = m.group(1)
    r_w = int(m.group(2))
    r_searched = int(m.group(3))
    r_found = m.group(4)
    r_nodes = int(m.group(5))
    r_generated = int(m.group(6))
    r_leaves = int(m.group(7))
    r_threads = int(m.group(8))

    if r_side != side or r_w != expected_w or r_found != expected:
        raise ValueError(f"{code_id}: exactB RESULT fields inconsistent: {res_line!r}")
    if r_nodes < 0 or r_generated < 0 or r_threads < 1:
        raise ValueError(f"{code_id}: exactB RESULT counters out of range: {res_line!r}")

    if expected == "none":
        parity_skip = parity and ((expected_w & 1) == 1)
        want_searched = expected_w - 1 if parity_skip else expected_w
        if r_searched != want_searched:
            raise ValueError(
                f"{code_id}: exactB searched={r_searched} != expected {want_searched} (W={expected_w}, parity={parity})"
            )
        if r_leaves != 0:
            raise ValueError(f"{code_id}: exactB negative run has leaves={r_leaves} != 0")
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
        want_concl = f"CONCLUSION: d_{side} <= {expected_w}"
        if concl != want_concl:
            raise ValueError(f"{code_id}: exactB conclusion mismatch ({concl!r} != {want_concl!r})")
