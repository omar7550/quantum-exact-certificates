"""Exact algebraic library for Hyperbolic Floquet Dynamical Measurement Codes (Weight-2 Measurements Only).

Zero floating-point arithmetic, zero ``assert`` statements, strict JSON parsing
(rejecting duplicate keys, NaN/Infinity, and floating-point literals), strict
integer type checks (rejecting ``bool`` as ``int`` everywhere), and exact GF(2)
verification of:
  1. Orientable 3-edge-colorable, 3-face-colorable trivalent hyperbolic lattices
     represented as connected bipartite cubic hypermaps ``(alpha, beta) in S_m^2``
     on ``n = 2m`` data qubits (with white vertices ``0..m-1`` and black vertices
     ``m..2m-1``; ``R``-edges ``(i, i+m)``, ``G``-edges ``(i, alpha[i]+m)``,
     ``B``-edges ``(i, beta[i]+m)``), guaranteeing:
       - simple 3-regular 3-edge-colored bipartite graph (orientable closed surface);
       - exact face decomposition ``F_R`` (GB-cycles), ``F_G`` (RB-cycles),
         ``F_B`` (RG-cycles) with all even face lengths;
       - exact Euler characteristic ``chi = F - n/2 = 2 - 2g`` and logical
         dimension ``k = 2g = 2 + n/2 - F``.
  2. Exact GF(2) symplectic projective-measurement evolution of the 6-round CSS
     weight-2 schedule (Davydova et al. arXiv:2210.02468; Kesselring et al.
     arXiv:2212.00042; Ozawa et al. arXiv:2509.24110):
       ``rX -> gZ -> bX -> rZ -> gX -> bZ``
     starting from the maximally mixed state ``S = empty`` over 18 rounds (3 full
     periods), verifying:
       - exact steady-state periodicity ``ISG(t + 6) == ISG(t)`` for ``t = 6..11``;
       - every steady-state ``ISG(t)`` is a pure CSS code ``(H_X^(t), H_Z^(t))``
         with ``rank(H_X^(t)) + rank(H_Z^(t)) = n - k``;
       - exact generator identity ``ISG(cX) = (E_c union F_c, F_{c1} union F_{c2})``
         and exact X/Z duality ``ISG(cZ) = (F_{c1} union F_{c2}, E_c union F_c)``.
  3. Exact bulk phenomenological spacetime detector-error model (DEM) for the
     6-round CSS schedule (single-qubit data Pauli errors between rounds and
     single weight-2 edge measurement errors, every mechanism having column
     weight exactly 2 on plaquette detectors), strictly periodic logical
     trajectories ``L_X(t + 6) == L_X(t)``, exact infinite-time 2-label BFS
     spacetime fault distance ``d_spacetime`` + minimum-weight witness, and
     independent from-scratch projective CSS quantum stabilizer circuit
     verification of every spacetime witness (0 detector flips across clean
     open-boundary cycles, >= 1 logical observable flip).
  4. Fail-closed validators for Engine 1 (``certify_hyperbolic_floquet_exact.c``),
     Engine 2 (pinned third-party single-threaded UBSan ``exactB.c`` with live
     ``WORD`` witness validation), and Spacetime C11 Engine
     (``certify_hyperbolic_floquet_spacetime.c``).
"""

from __future__ import annotations

import hashlib
import itertools
import json
import os
import re
import tempfile
from collections import deque
from fractions import Fraction
from pathlib import Path
from typing import Any

ENGINE1_EXPECTED_SHA256 = "1988432ccd918d0d9022eee312dcff5fda34712d82a152cf4b249403b4b7f837"
SPACETIME_EXPECTED_SHA256 = "bd09dc7e8703e3698b011a7871d857ea4826ec115542d77a2acbeb0ff311c511"
EXACTB_EXPECTED_SHA256 = "e793e5b34eb60098f9ff72d02f6608e4a7f5975fc8e4f02ada8b5213ad0ae1a1"
EXACTB_REPO = "https://github.com/TimoKellerMath/quantum-error-correction"
EXACTB_COMMIT = "2a15e549f6f49b58a0dbcfe34f32d3c05534be18"
EXPECTED_SCHEDULE = "6-round CSS weight-2 XX/ZZ (rX -> gZ -> bX -> rZ -> gX -> bZ)"
EXPECTED_NOISE_MODEL = (
    "Exact infinite-time bulk phenomenological noise (single-qubit Pauli data errors + "
    "single weight-2 check measurement errors; graphlike column-weight-2 detector matching graph; "
    "circuit-level CNOT hook-error schedules outside scope)"
)

_EXACTB_RESULT_RE = re.compile(
    r"^RESULT side=([ZX]) W=([0-9]+) searched=([0-9]+) found=(none|yes) "
    r"nodes=([0-9]+) generated=([0-9]+) leaves=([0-9]+) threads=([0-9]+)\Z",
    re.ASCII,
)
_EXACTB_WORD_RE = re.compile(
    r"^WORD weight=([0-9]+) syndrome=zero rowsp-test=nontrivial : ([0-9]+(?: [0-9]+)*)\Z",
    re.ASCII,
)

COLORS = ("R", "G", "B")


# ==================== Strict Exact Helpers ====================


def is_strict_int(v: object) -> bool:
    return isinstance(v, int) and not isinstance(v, bool)


def strict_json_equal(a: object, b: object) -> bool:
    """Recursive JSON equality enforcing exact Python types (rejects bool==int)."""
    if type(a) is not type(b):
        return False
    if isinstance(a, dict):
        if len(a) != len(b) or a.keys() != b.keys():
            return False
        return all(strict_json_equal(a[k], b[k]) for k in a)
    if isinstance(a, list):
        if len(a) != len(b):
            return False
        return all(strict_json_equal(x, y) for x, y in zip(a, b))
    return a == b


def require_strict_int(v: object, label: str) -> int:
    if not is_strict_int(v):
        raise ValueError(f"{label}: expected strict int, got {type(v).__name__} ({v!r})")
    return int(v)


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


def read_strict_json(path: Path) -> Any:
    reject_symlink_path(path)
    raw_bytes = path.read_bytes()
    try:
        text = raw_bytes.decode("ascii")
    except UnicodeDecodeError as exc:
        raise ValueError(f"non-ASCII byte in JSON {path}: {exc}") from exc
    return loads_strict_json(text)


def read_strict_ascii(path: Path) -> str:
    reject_symlink_path(path)
    raw_bytes = path.read_bytes()
    try:
        text = raw_bytes.decode("ascii")
    except UnicodeDecodeError as exc:
        raise ValueError(f"non-ASCII byte in {path}: {exc}") from exc
    if "\r" in text or "\x00" in text:
        raise ValueError(f"CR or NUL byte forbidden in {path}")
    return text


def write_strict_json(path: Path, obj: Any) -> None:
    reject_symlink_path(path)
    text = json.dumps(obj, indent=2, allow_nan=False) + "\n"
    loads_strict_json(text)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=".tmp_", suffix=".json", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="ascii") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise


def write_atomic_ascii(path: Path, text: str) -> None:
    reject_symlink_path(path)
    if "\r" in text or "\x00" in text:
        raise ValueError("CR or NUL byte forbidden in ASCII output")
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=".tmp_", suffix=".txt", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="ascii") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise


def format_rational_decimal(num: int, den: int, places: int = 2) -> str:
    """Exact half-up decimal formatting of rational num/den using integer arithmetic only."""
    n_i = require_strict_int(num, "num")
    d_i = require_strict_int(den, "den")
    p_i = require_strict_int(places, "places")
    if d_i <= 0 or p_i < 0:
        raise ValueError(f"invalid rational formatting args: {n_i}/{d_i}, places={p_i}")
    neg = n_i < 0
    if neg:
        n_i = -n_i
    scale = 10 ** p_i
    scaled = (n_i * scale * 2 + d_i) // (2 * d_i)
    whole, frac = divmod(scaled, scale)
    sign = "-" if neg and scaled != 0 else ""
    if p_i == 0:
        return f"{sign}{whole}"
    return f"{sign}{whole}.{frac:0{p_i}d}"


def rational_dict(num: int, den: int) -> dict[str, Any]:
    f = Fraction(require_strict_int(num, "num"), require_strict_int(den, "den"))
    return {
        "num": f.numerator,
        "den": f.denominator,
        "decimal_2": format_rational_decimal(f.numerator, f.denominator, 2),
    }


# ==================== Exact GF(2) Linear Algebra ====================


def gf2_rref(rows: list[int]) -> dict[int, int]:
    """Canonical reduced row echelon basis keyed by pivot bitmask (lsb)."""
    basis: dict[int, int] = {}
    for v in rows:
        x = v
        for piv, brow in basis.items():
            if x & piv:
                x ^= brow
        if x != 0:
            lsb = x & -x
            for piv in list(basis.keys()):
                if basis[piv] & lsb:
                    basis[piv] ^= x
            basis[lsb] = x
    return basis


def gf2_rref_sorted(rows: list[int]) -> list[int]:
    return sorted(gf2_rref(rows).values())


def gf2_in_span(vec: int, basis: dict[int, int]) -> bool:
    x = vec
    for piv, brow in basis.items():
        if x & piv:
            x ^= brow
    return x == 0


def gf2_nullspace(rows: list[int], ncols: int) -> list[int]:
    basis = gf2_rref(rows)
    piv_map: dict[int, int] = {p.bit_length() - 1: r for p, r in basis.items()}
    free_cols = [c for c in range(ncols) if c not in piv_map]
    out: list[int] = []
    for fc in free_cols:
        v = 1 << fc
        for pc, r in piv_map.items():
            if (r >> fc) & 1:
                v |= 1 << pc
        out.append(v)
    return out


def gf2_solve_combination(cols: list[int], target: int) -> int | None:
    """Find bitmask s over range(len(cols)) with XOR_{j in s} cols[j] == target."""
    m = len(cols)
    all_bits = target
    for c in cols:
        all_bits |= c
    aug: list[int] = []
    b = 0
    while all_bits >> b:
        if (all_bits >> b) & 1:
            row = 0
            for j, c in enumerate(cols):
                if (c >> b) & 1:
                    row |= 1 << j
            if (target >> b) & 1:
                row |= 1 << m
            aug.append(row)
        b += 1
    basis = gf2_rref(aug)
    if (1 << m) in basis:
        return None
    sol = 0
    for piv, r in basis.items():
        if (r >> m) & 1:
            sol |= piv
    chk = 0
    for j in range(m):
        if (sol >> j) & 1:
            chk ^= cols[j]
    if chk != target:
        raise ValueError("gf2_solve_combination internal verification failed")
    return sol


def gf2_project_measure_symplectic(s_ints: list[int], m_ints: list[int], n: int) -> list[int]:
    """Exact GF(2) projective stabilizer-group update for mutually commuting Pauli measurements.

    Each symplectic vector is encoded as ``x_mask | (z_mask << n)``.
    """
    mask = (1 << n) - 1
    cur = list(s_ints)
    for m_op in m_ints:
        mx = m_op & mask
        mz = m_op >> n
        anti: list[int] = []
        comm: list[int] = []
        for s_op in cur:
            sx = s_op & mask
            sz = s_op >> n
            if (((sx & mz).bit_count() ^ (sz & mx).bit_count()) & 1) != 0:
                anti.append(s_op)
            else:
                comm.append(s_op)
        if anti:
            piv = anti[0]
            for other in anti[1:]:
                comm.append(other ^ piv)
        comm.append(m_op)
        cur = comm
    return gf2_rref_sorted(cur)


# ==================== Finite Group & Verbatim Published Lattice Builders ====================

FAHIMNIYA_UPSTREAM_REPO = "https://github.com/fahimniya/HyperbolicFloquetQECC"

FAHIMNIYA_LATTICES: dict[str, dict[str, Any]] = {
    "H16": {
        "upstream_files_sha256": {
            "red_adj_mat.txt": "e5f8af5309adcac01b6b4c7cb2aa7e1a43386aa7ea56b18795e5cdb863cdb42b",
            "green_adj_mat.txt": "2eff2818b5d8e07d62d7985edd68358b9c72d9b04f90284612de9df1889472b5",
            "blue_adj_mat.txt": "e517aa64db1f8e902e5a37e47e052b6a87a4cc3d82952ea4dcfca80531905cfd",
        },
        "alpha": [5, 4, 0, 6, 3, 7, 1, 2],
        "beta": [3, 0, 6, 7, 2, 4, 5, 1],
    },
    "H64": {
        "upstream_files_sha256": {
            "red_adj_mat.txt": "1c8ffcff9fc0fa3ac5a066144f68c681862bbf959ebe6fa6d8e86281c26e3985",
            "green_adj_mat.txt": "ba901d943e2790eeb243efce7faee112ad2d08b1ea44021ccf907d3adcf00f49",
            "blue_adj_mat.txt": "5317d7757c3d5a8466d0268794b56e38c8aecef0740edc3fb4594d530e642466",
        },
        "alpha": [
            4, 7, 0, 5, 12, 20, 18, 25, 27, 21, 14, 19, 2, 1, 16, 28,
            23, 9, 8, 24, 22, 30, 3, 10, 31, 13, 29, 6, 26, 15, 17, 11,
        ],
        "beta": [
            5, 0, 14, 24, 23, 9, 4, 26, 2, 1, 19, 7, 22, 15, 17, 3,
            31, 8, 29, 18, 11, 6, 30, 21, 13, 12, 20, 28, 16, 10, 25, 27,
        ],
    },
    "H144": {
        "upstream_files_sha256": {
            "red_adj_mat.txt": "e7fa057e9745eb4a6d676fa65fd90fae16c04d2d8b60bff258378e70a4c1bc24",
            "green_adj_mat.txt": "63993d32c0f8d8f87600a18b31554799674c6d4dbdd73a3cac642325a2c32967",
            "blue_adj_mat.txt": "3839e03fd8a8286bd080e699b0271dc9858d92edf7bc8f9787c3c323047bd40d",
        },
        "alpha": [
            3, 9, 0, 14, 6, 20, 17, 34, 12, 28, 37, 1, 31, 40, 2, 23, 30, 27,
            26, 44, 53, 7, 61, 35, 5, 50, 57, 4, 11, 64, 43, 48, 54, 46, 62, 69,
            49, 52, 39, 29, 58, 19, 10, 63, 51, 13, 47, 71, 8, 55, 65, 41, 42, 24,
            66, 56, 36, 70, 45, 32, 25, 68, 21, 16, 38, 60, 59, 22, 67, 15, 18, 33,
        ],
        "beta": [
            6, 0, 12, 26, 23, 3, 7, 1, 40, 49, 2, 43, 29, 9, 46, 20, 5, 56,
            41, 4, 39, 66, 14, 52, 36, 17, 16, 45, 60, 10, 71, 30, 13, 65, 70, 8,
            42, 63, 11, 59, 68, 28, 62, 67, 31, 57, 55, 34, 25, 32, 37, 61, 19, 58,
            50, 22, 48, 64, 33, 15, 18, 21, 24, 54, 27, 53, 51, 38, 35, 47, 69, 44,
        ],
    },
    "H400": {
        "upstream_files_sha256": {
            "red_adj_mat.txt": "adf2cb6b5c7f0ceb38ec008f7313b6268d167c8c07b8e1e29d7fc1d4fda33c24",
            "green_adj_mat.txt": "1424c9631f9ef339aae9afc6ae2fe7687d4bb9965053e2f6b50850466fa82664",
            "blue_adj_mat.txt": "dfbc34ae27ad1bed52eb6118e62e759c130966bc8a87c15967dc50150627bce7",
        },
        "alpha": [
            4, 7, 0, 5, 12, 20, 18, 35, 29, 30, 14, 32, 2, 1, 40, 50, 23, 9, 66, 24,
            22, 56, 3, 68, 69, 60, 61, 6, 41, 110, 75, 89, 112, 91, 36, 13, 94, 95, 48, 49,
            44, 115, 100, 101, 10, 103, 8, 11, 122, 123, 108, 26, 86, 76, 147, 78, 166, 137, 21, 63,
            97, 169, 117, 116, 81, 82, 27, 84, 74, 77, 155, 156, 28, 109, 16, 17, 93, 19, 104, 159,
            15, 172, 129, 118, 174, 102, 163, 25, 124, 57, 111, 154, 138, 128, 127, 161, 85, 87, 133, 37,
            198, 168, 196, 151, 177, 71, 70, 113, 80, 134, 46, 150, 47, 182, 140, 72, 179, 197, 144, 114,
            146, 88, 131, 132, 160, 107, 165, 34, 53, 173, 106, 38, 39, 164, 188, 170, 157, 31, 178, 33,
            183, 171, 42, 43, 149, 45, 180, 136, 195, 83, 190, 145, 120, 192, 139, 130, 185, 54, 175, 167,
            121, 99, 98, 184, 162, 148, 58, 193, 143, 51, 189, 194, 176, 65, 181, 153, 64, 55, 186, 59,
            152, 67, 125, 119, 52, 105, 92, 62, 73, 199, 90, 141, 158, 79, 191, 126, 96, 187, 142, 135,
        ],
        "beta": [
            5, 0, 14, 24, 23, 9, 4, 41, 2, 1, 32, 7, 48, 49, 36, 3, 81, 82, 76, 18,
            78, 6, 84, 21, 63, 12, 20, 28, 134, 123, 124, 10, 111, 13, 140, 128, 8, 11, 100, 101,
            133, 37, 29, 30, 144, 35, 146, 88, 70, 113, 40, 16, 17, 185, 19, 148, 178, 22, 143, 130,
            180, 131, 27, 15, 60, 61, 120, 109, 139, 182, 25, 26, 159, 50, 189, 190, 54, 138, 71, 56,
            194, 99, 98, 66, 167, 68, 69, 53, 198, 122, 166, 129, 34, 165, 126, 149, 38, 39, 52, 51,
            157, 181, 44, 153, 46, 47, 193, 170, 74, 103, 72, 31, 158, 33, 108, 184, 42, 43, 107, 45,
            173, 106, 187, 116, 117, 89, 91, 147, 119, 94, 95, 151, 186, 73, 62, 110, 75, 191, 112, 175,
            197, 115, 195, 55, 168, 90, 192, 174, 58, 59, 64, 65, 160, 67, 121, 163, 118, 96, 77, 135,
            80, 127, 79, 177, 87, 137, 179, 57, 102, 171, 156, 132, 188, 83, 161, 85, 86, 183, 162, 145,
            150, 97, 176, 155, 196, 164, 169, 125, 142, 114, 199, 93, 104, 154, 152, 172, 141, 92, 105, 136,
        ],
    },
}


def _build_sn(deg: int) -> tuple[list[Any], Any]:
    elems = list(itertools.permutations(range(deg)))

    def mul(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(a[b[i]] for i in range(deg))

    return elems, mul


def _build_an(deg: int) -> tuple[list[Any], Any]:
    elems, mul = _build_sn(deg)

    def parity(p: tuple[int, ...]) -> int:
        inv = 0
        for i in range(deg):
            for j in range(i + 1, deg):
                if p[i] > p[j]:
                    inv ^= 1
        return inv

    return [e for e in elems if parity(e) == 0], mul


def _build_sl2(q: int) -> tuple[list[Any], Any]:
    elems = [
        (a, b, c, d)
        for a in range(q)
        for b in range(q)
        for c in range(q)
        for d in range(q)
        if (a * d - b * c) % q == 1
    ]

    def mul(x: tuple[int, int, int, int], y: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return (
            (x[0] * y[0] + x[1] * y[2]) % q,
            (x[0] * y[1] + x[1] * y[3]) % q,
            (x[2] * y[0] + x[3] * y[2]) % q,
            (x[2] * y[1] + x[3] * y[3]) % q,
        )

    return elems, mul


def _build_direct(g1: tuple[list[Any], Any], g2: tuple[list[Any], Any]) -> tuple[list[Any], Any]:
    e1, m1 = g1
    e2, m2 = g2
    elems = [(x, y) for x in e1 for y in e2]

    def mul(u: tuple[Any, Any], v: tuple[Any, Any]) -> tuple[Any, Any]:
        return (m1(u[0], v[0]), m2(u[1], v[1]))

    return elems, mul


def _build_cn(order: int) -> tuple[list[Any], Any]:
    return list(range(order)), lambda a, b: (a + b) % order


def _build_agl1_prime(p: int, sub_ord: int) -> tuple[list[Any], Any]:
    gen = -1
    for g in range(2, p):
        if len({pow(g, i, p) for i in range(1, p)}) == p - 1:
            gen = g
            break
    if gen < 0 or (p - 1) % sub_ord != 0:
        raise ValueError(f"invalid AGL(1,{p}) subgroup order {sub_ord}")
    mult = pow(gen, (p - 1) // sub_ord, p)
    elems = [(x, y) for x in range(p) for y in range(sub_ord)]
    pows = [pow(mult, y, p) for y in range(sub_ord)]

    def mul(u: tuple[int, int], v: tuple[int, int]) -> tuple[int, int]:
        return ((u[0] + pows[u[1]] * v[0]) % p, (u[1] + v[1]) % sub_ord)

    return elems, mul


def _build_mat_semidirect(
    mod_m: int,
    dim: int,
    mat_gens: list[tuple[tuple[int, ...], ...]],
) -> tuple[list[Any], Any]:
    def mm(a: tuple[tuple[int, ...], ...], b: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, ...], ...]:
        return tuple(
            tuple(sum(a[i][k] * b[k][j] for k in range(dim)) % mod_m for j in range(dim))
            for i in range(dim)
        )

    def mv(a: tuple[tuple[int, ...], ...], v: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(sum(a[i][k] * v[k] for k in range(dim)) % mod_m for i in range(dim))

    ident = tuple(tuple(1 if i == j else 0 for j in range(dim)) for i in range(dim))
    h_set = {ident}
    q = [ident]
    while q:
        cur = q.pop()
        for g in mat_gens:
            nxt = mm(cur, g)
            if nxt not in h_set:
                h_set.add(nxt)
                q.append(nxt)
    h_list = sorted(h_set)
    v_list = list(itertools.product(range(mod_m), repeat=dim))
    elems = [(v, h) for v in v_list for h in h_list]

    def mul(
        u: tuple[tuple[int, ...], tuple[tuple[int, ...], ...]],
        w: tuple[tuple[int, ...], tuple[tuple[int, ...], ...]],
    ) -> tuple[tuple[int, ...], tuple[tuple[int, ...], ...]]:
        hv = mv(u[1], w[0])
        return (tuple((u[0][i] + hv[i]) % mod_m for i in range(dim)), mm(u[1], w[1]))

    return elems, mul


def build_cayley_hypermap_ab(group_spec: dict[str, Any]) -> tuple[list[int], list[int]]:
    """Deterministically build (alpha, beta) in S_m^2 for a finite-group Cayley hypermap."""
    kind = group_spec["kind"]
    if kind == "fahimniya_verbatim":
        key = group_spec["lattice_name"]
        rec = FAHIMNIYA_LATTICES[key]
        return list(rec["alpha"]), list(rec["beta"])
    if kind == "Sn":
        elems, mul = _build_sn(group_spec["deg"])
        a_elem = tuple(group_spec["a_elem"])
        b_elem = tuple(group_spec["b_elem"])
    elif kind == "An":
        elems, mul = _build_an(group_spec["deg"])
        a_elem = tuple(group_spec["a_elem"])
        b_elem = tuple(group_spec["b_elem"])
    elif kind == "SL2":
        elems, mul = _build_sl2(group_spec["q"])
        a_elem = tuple(group_spec["a_elem"])
        b_elem = tuple(group_spec["b_elem"])
    elif kind == "Sn_x_Cr":
        elems, mul = _build_direct(_build_sn(group_spec["deg"]), _build_cn(group_spec["r"]))
        a_elem = (tuple(group_spec["a_elem"][0]), int(group_spec["a_elem"][1]))
        b_elem = (tuple(group_spec["b_elem"][0]), int(group_spec["b_elem"][1]))
    elif kind == "AGL1_prime":
        elems, mul = _build_agl1_prime(group_spec["p"], group_spec["sub_ord"])
        a_elem = (int(group_spec["a_elem"][0]), int(group_spec["a_elem"][1]))
        b_elem = (int(group_spec["b_elem"][0]), int(group_spec["b_elem"][1]))
    elif kind == "mat_semidirect":
        mat_gens = [tuple(tuple(int(x) for x in row) for row in mat) for mat in group_spec["mat_gens"]]
        elems, mul = _build_mat_semidirect(group_spec["mod_m"], group_spec["dim"], mat_gens)
        a_elem = (
            tuple(int(x) for x in group_spec["a_elem"][0]),
            tuple(tuple(int(x) for x in row) for row in group_spec["a_elem"][1]),
        )
        b_elem = (
            tuple(int(x) for x in group_spec["b_elem"][0]),
            tuple(tuple(int(x) for x in row) for row in group_spec["b_elem"][1]),
        )
    else:
        raise ValueError(f"unknown group_spec kind: {kind!r}")

    idx = {e: i for i, e in enumerate(elems)}
    if a_elem not in idx or b_elem not in idx:
        raise ValueError(f"generator element missing from group {kind}")
    alpha = [idx[mul(a_elem, x)] for x in elems]
    beta = [idx[mul(b_elem, x)] for x in elems]
    return alpha, beta


# ==================== Bipartite Hypermap Topology, CSS ISG, & Automorphisms ====================


def cycles_of_perm(perm: list[int]) -> list[list[int]]:
    m = len(perm)
    seen = [False] * m
    cycs: list[list[int]] = []
    for i in range(m):
        if seen[i]:
            continue
        cur = i
        cyc: list[int] = []
        while not seen[cur]:
            seen[cur] = True
            cyc.append(cur)
            cur = perm[cur]
        cycs.append(cyc)
    return cycs


def invert_perm(perm: list[int]) -> list[int]:
    m = len(perm)
    inv = [-1] * m
    for i, v in enumerate(perm):
        if not is_strict_int(v) or v < 0 or v >= m or inv[v] != -1:
            raise ValueError("not a valid permutation")
        inv[v] = i
    return inv


def compose_perm(p: list[int], q: list[int]) -> list[int]:
    return [p[q[i]] for i in range(len(p))]


def find_color_automorphism_generators(alpha: list[int], beta: list[int]) -> tuple[int, list[list[int]]]:
    """Compute exact color-preserving white-preserving automorphism group & minimal generators on 2m qubits."""
    m = len(alpha)
    auts: list[list[int]] = []
    for img0 in range(m):
        pi = [-1] * m
        pi[0] = img0
        stack = [0]
        ok = True
        while stack and ok:
            u = stack.pop()
            for perm in (alpha, beta):
                v = perm[u]
                tv = perm[pi[u]]
                if pi[v] == -1:
                    pi[v] = tv
                    stack.append(v)
                elif pi[v] != tv:
                    ok = False
                    break
        if ok and len(set(pi)) == m:
            auts.append(pi)

    gens: list[list[int]] = []
    reached = {0}
    for pi in auts:
        if pi[0] not in reached:
            lifted = pi + [x + m for x in pi]
            gens.append(lifted)
            q = list(reached)
            while q:
                u = q.pop()
                for g in gens:
                    v = g[u]
                    if v not in reached:
                        reached.add(v)
                        q.append(v)
        if len(reached) == m:
            break
    return len(auts), gens


def count_automorphism_orbits(n: int, gens: list[list[int]]) -> int:
    seen = [False] * n
    orbits = 0
    for start in range(n):
        if seen[start]:
            continue
        orbits += 1
        seen[start] = True
        stack = [start]
        while stack:
            u = stack.pop()
            for g in gens:
                v = g[u]
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
    return orbits


def verify_permutation_preserves_css(n: int, hx: list[list[int]], hz: list[list[int]], perm: list[int]) -> bool:
    if len(perm) != n or sorted(perm) != list(range(n)):
        return False
    orig_x = sorted(tuple(sorted(r)) for r in hx)
    mapped_x = sorted(tuple(sorted(perm[q] for q in r)) for r in hx)
    if orig_x != mapped_x:
        return False
    orig_z = sorted(tuple(sorted(r)) for r in hz)
    mapped_z = sorted(tuple(sorted(perm[q] for q in r)) for r in hz)
    return orig_z == mapped_z


def build_css_snapshot(n: int, hx: list[list[int]], hz: list[list[int]], gens: list[list[int]]) -> dict[str, Any]:
    """Build and verify a single CSS ISG snapshot ``(H_X, H_Z)``."""
    hx_masks = [sum(1 << q for q in r) for r in hx]
    hz_masks = [sum(1 << q for q in r) for r in hz]
    for ri, xm in enumerate(hx_masks):
        for rj, zm in enumerate(hz_masks):
            if ((xm & zm).bit_count() & 1) != 0:
                raise ValueError(f"CSS commutation failed between hx[{ri}] and hz[{rj}]")
    bx = gf2_rref(hx_masks)
    bz = gf2_rref(hz_masks)
    rank_x = len(bx)
    rank_z = len(bz)
    k = n - rank_x - rank_z
    if k <= 0:
        raise ValueError(f"non-positive k={k}")
    all_ones = (1 << n) - 1
    # Parity check: does the all-ones vector lie in row(H_X) / row(H_Z)?
    parity_z = gf2_in_span(all_ones, bx)
    parity_x = gf2_in_span(all_ones, bz)
    for gi, g in enumerate(gens):
        if not verify_permutation_preserves_css(n, hx, hz, g):
            raise ValueError(f"automorphism generator {gi} does not preserve CSS snapshot")
    w_x = max(len(r) for r in hx)
    w_z = max(len(r) for r in hz)
    return {
        "n": n,
        "mx": len(hx),
        "mz": len(hz),
        "hx": hx,
        "hz": hz,
        "hx_masks": hx_masks,
        "hz_masks": hz_masks,
        "bx": bx,
        "bz": bz,
        "rank_x": rank_x,
        "rank_z": rank_z,
        "k": k,
        "w_x": w_x,
        "w_z": w_z,
        "parity_Z": parity_z,
        "parity_X": parity_x,
        "gens": gens,
        "orbits": count_automorphism_orbits(n, gens),
    }


def instantiate_hyperbolic_floquet_code(
    code_id: str,
    alpha: list[int],
    beta: list[int],
    *,
    verify_symplectic_evolution: bool = True,
) -> dict[str, Any]:
    """Instantiate and verify an orientable 3-face-colorable trivalent hyperbolic Floquet lattice."""
    m = len(alpha)
    if m < 4 or len(beta) != m:
        raise ValueError(f"{code_id}: invalid hypermap size m={m}")
    ainv = invert_perm(alpha)
    _ = invert_perm(beta)
    gamma = compose_perm(ainv, beta)
    for i in range(m):
        if alpha[i] == i or beta[i] == i or gamma[i] == i:
            raise ValueError(f"{code_id}: fixed point at white vertex {i} (not simple 3-edge-colored)")

    # Check connectivity of <alpha, beta>
    seen = [False] * m
    seen[0] = True
    stack = [0]
    while stack:
        u = stack.pop()
        for v in (alpha[u], beta[u]):
            if not seen[v]:
                seen[v] = True
                stack.append(v)
    if not all(seen):
        raise ValueError(f"{code_id}: hypermap is disconnected")

    n = 2 * m
    c_b = cycles_of_perm(alpha)
    c_g = cycles_of_perm(beta)
    c_r = cycles_of_perm(gamma)

    # Explicit faces (vertex sets in 0..n-1)
    f_r = [sorted([i for i in cyc] + [alpha[i] + m for i in cyc]) for cyc in c_r]
    f_g = [sorted([i for i in cyc] + [i + m for i in cyc]) for cyc in c_g]
    f_b = [sorted([i for i in cyc] + [i + m for i in cyc]) for cyc in c_b]
    faces = {"R": f_r, "G": f_g, "B": f_b}

    edges: dict[str, list[tuple[int, int]]] = {
        "R": [(i, i + m) for i in range(m)],
        "G": [(i, alpha[i] + m) for i in range(m)],
        "B": [(i, beta[i] + m) for i in range(m)],
    }

    # Verify involutions, 3-regularity, bipartiteness, and 3-face-coloring incidence
    v2f: dict[str, list[int]] = {"R": [-1] * n, "G": [-1] * n, "B": [-1] * n}
    for col in COLORS:
        for fi, vs in enumerate(faces[col]):
            if (len(vs) & 1) != 0 or len(vs) < 4:
                raise ValueError(f"{code_id}: invalid face length {len(vs)} in color {col}")
            for v in vs:
                if v2f[col][v] != -1:
                    raise ValueError(f"{code_id}: vertex {v} appears in multiple {col}-faces")
                v2f[col][v] = fi
        if any(x == -1 for x in v2f[col]):
            raise ValueError(f"{code_id}: vertex missing from {col}-faces")

    num_faces = len(f_r) + len(f_g) + len(f_b)
    chi = num_faces - m  # n - 3n/2 + F = F - n/2
    if ((2 - chi) & 1) != 0 or chi > 0:
        raise ValueError(f"{code_id}: non-hyperbolic Euler characteristic chi={chi}")
    genus = (2 - chi) // 2
    k = 2 * genus
    if k != 2 + m - num_faces:
        raise ValueError(f"{code_id}: Euler k mismatch")

    face_profile = {
        col: sorted({len(vs) for vs in faces[col]}) for col in COLORS
    }
    sorted_tiling = sorted(
        [face_profile["R"][0], face_profile["G"][0], face_profile["B"][0]]
    )
    uniform_tiling = all(len(face_profile[c]) == 1 for c in COLORS)
    tiling_label = ".".join(str(x) for x in sorted_tiling) if uniform_tiling else "mixed"

    # Exact color-preserving automorphism group
    aut_order, gens = find_color_automorphism_generators(alpha, beta)

    # Build all 3 color ISG CSS snapshots: ISG(cX) = (E_c union F_c, F_{o1} union F_{o2})
    isg_snapshots: dict[str, dict[str, Any]] = {}
    for col, o1, o2 in (("R", "G", "B"), ("G", "B", "R"), ("B", "R", "G")):
        hx = [sorted([u, v]) for u, v in edges[col]] + [list(f) for f in faces[col]]
        hz = [list(f) for f in faces[o1]] + [list(f) for f in faces[o2]]
        snap = build_css_snapshot(n, hx, hz, gens)
        snap_k = require_strict_int(snap["k"], f"{code_id}:ISG({col}X):k")
        if snap_k != k:
            raise ValueError(f"{code_id}: ISG({col}X) k={snap_k} != 2g={k}")
        isg_snapshots[col] = snap

    # Verify exact GF(2) symplectic 18-round projective evolution from S = empty!
    symplectic_verified = False
    if verify_symplectic_evolution:
        e_masks = {col: [(1 << u) | (1 << v) for u, v in edges[col]] for col in COLORS}
        p_masks = {col: [sum(1 << v for v in vs) for vs in faces[col]] for col in COLORS}
        sched = [
            ("rX", "R", "X", e_masks["R"]),
            ("gZ", "G", "Z", [em << n for em in e_masks["G"]]),
            ("bX", "B", "X", e_masks["B"]),
            ("rZ", "R", "Z", [em << n for em in e_masks["R"]]),
            ("gX", "G", "X", e_masks["G"]),
            ("bZ", "B", "Z", [em << n for em in e_masks["B"]]),
        ]
        s_state: list[int] = []
        hist: list[list[int]] = []
        for rnd in range(18):
            _, _, _, m_ops = sched[rnd % 6]
            s_state = gf2_project_measure_symplectic(s_state, m_ops, n)
            hist.append(s_state)
        for t in range(6):
            if hist[6 + t] != hist[12 + t]:
                raise ValueError(f"{code_id}: 6-round steady-state periodicity failed at t={t}")
        mask_n = (1 << n) - 1
        for t in range(6):
            _, col, ptype, _ = sched[t]
            o1, o2 = [c for c in COLORS if c != col]
            s_cur = hist[12 + t]
            hx_cur: list[int] = []
            hz_cur: list[int] = []
            for op in s_cur:
                sx = op & mask_n
                sz = op >> n
                if sx != 0 and sz != 0:
                    raise ValueError(f"{code_id}: non-CSS mixed stabilizer at steady-state round {t}")
                if sx != 0:
                    hx_cur.append(sx)
                elif sz != 0:
                    hz_cur.append(sz)
            if ptype == "X":
                exp_x = gf2_rref_sorted(e_masks[col] + p_masks[col])
                exp_z = gf2_rref_sorted(p_masks[o1] + p_masks[o2])
            else:
                exp_x = gf2_rref_sorted(p_masks[o1] + p_masks[o2])
                exp_z = gf2_rref_sorted(e_masks[col] + p_masks[col])
            if gf2_rref_sorted(hx_cur) != exp_x or gf2_rref_sorted(hz_cur) != exp_z:
                raise ValueError(f"{code_id}: steady-state ISG({t}) does not match exact CSS formula")
        symplectic_verified = True

    return {
        "code_id": code_id,
        "n": n,
        "m": m,
        "num_edges": 3 * m,
        "num_faces": num_faces,
        "face_counts": {col: len(faces[col]) for col in COLORS},
        "face_profile": face_profile,
        "tiling_label": tiling_label,
        "chi": chi,
        "genus": genus,
        "k": k,
        "alpha": list(alpha),
        "beta": list(beta),
        "edges": edges,
        "faces": faces,
        "v2f": v2f,
        "aut_order": aut_order,
        "gens": gens,
        "orbits": count_automorphism_orbits(n, gens),
        "isg_snapshots": isg_snapshots,
        "symplectic_6round_verified": symplectic_verified,
    }


# ==================== Exact Bulk Phenomenological Spacetime DEM & Circuit Verification ====================


def _face_edges_of_color(face_verts: list[int], edges_col: list[tuple[int, int]]) -> list[int]:
    vset = set(face_verts)
    return [ei for ei, (u, v) in enumerate(edges_col) if u in vset and v in vset]


def build_spacetime_dem(lat: dict[str, Any]) -> dict[str, Any]:
    """Build exact infinite-time bulk phenomenological spacetime DEM for the 6-round CSS schedule.

    Schedule (period 6):
      0: rX (XX on E_R), 1: gZ (ZZ on E_G), 2: bX (XX on E_B),
      3: rZ (ZZ on E_R), 4: gX (XX on E_G), 5: bZ (ZZ on E_B).

    Noise model (phenomenological, X-detector sector; Z-detector sector is
    isomorphic under +3 round shift and X <-> Z swap):
      - Single-qubit Z data error at any qubit v in 0..n-1 in any of the 3
        distinct inter-X-round slots (after rX/gZ, after bX/rZ, after gX/bZ):
        flips exactly 2 active X-plaquette detectors.
      - Single weight-2 X-edge measurement error on any edge e in E_R (at rX),
        E_B (at bX), or E_G (at gX): flips exactly 2 X-plaquette detectors.

    Returns exact strictly periodic logical trajectories ``L_X(0), L_X(2), L_X(4)``
    with ``L_X(6) == L_X(0)`` (zero plaquette discrepancy), the exact list of
    graphlike spacetime fault edges ``(u_face, v_face, delta_s, lmask, desc)``,
    and the canonical ASCII input for ``certify_hyperbolic_floquet_spacetime.c``.
    """
    n = lat["n"]
    k = lat["k"]
    edges = lat["edges"]
    faces = lat["faces"]
    v2f = lat["v2f"]

    p_r = [sum(1 << v for v in vs) for vs in faces["R"]]
    p_g = [sum(1 << v for v in vs) for vs in faces["G"]]
    p_b = [sum(1 << v for v in vs) for vs in faces["B"]]
    e_r = [(1 << u) | (1 << v) for u, v in edges["R"]]
    e_g = [(1 << u) | (1 << v) for u, v in edges["G"]]
    e_b = [(1 << u) | (1 << v) for u, v in edges["B"]]

    hx1_basis = gf2_rref(p_r + p_b)
    ker_z1 = gf2_nullspace(e_g + p_g, n)
    cur_basis = dict(hx1_basis)
    logs_0: list[int] = []
    for vec in ker_z1:
        x = vec
        for piv, brow in cur_basis.items():
            if x & piv:
                x ^= brow
        if x != 0:
            logs_0.append(vec)
            lsb = x & -x
            for piv in list(cur_basis.keys()):
                if cur_basis[piv] & lsb:
                    cur_basis[piv] ^= x
            cur_basis[lsb] = x
    if len(logs_0) != k:
        raise ValueError(f"{lat['code_id']}: expected {k} X-logicals, got {len(logs_0)}")

    def solve_edge_update(vec: int, edge_masks: list[int], target_z: list[int]) -> tuple[int, set[int]]:
        mm = len(edge_masks)
        aug: list[int] = []
        for tz in target_z:
            row = 0
            for j, em in enumerate(edge_masks):
                if ((em & tz).bit_count() & 1) != 0:
                    row |= 1 << j
            if ((vec & tz).bit_count() & 1) != 0:
                row |= 1 << mm
            aug.append(row)
        basis = gf2_rref(aug)
        if (1 << mm) in basis:
            raise ValueError(f"{lat['code_id']}: unsolvable edge update")
        sol = 0
        for piv, r in basis.items():
            if (r >> mm) & 1:
                sol |= piv
        upd = 0
        chosen: set[int] = set()
        for j in range(mm):
            if (sol >> j) & 1:
                upd ^= edge_masks[j]
                chosen.add(j)
        v_new = vec ^ upd
        for tz in target_z:
            if ((v_new & tz).bit_count() & 1) != 0:
                raise ValueError(f"{lat['code_id']}: edge update commutation failed")
        return v_new, chosen

    f_r_gedges = [set(_face_edges_of_color(vs, edges["G"])) for vs in faces["R"]]
    f_b_redges = [set(_face_edges_of_color(vs, edges["R"])) for vs in faces["B"]]

    trajs: list[tuple[int, int, int, set[int], set[int], set[int]]] = []
    for v0 in logs_0:
        v2, ch_b = solve_edge_update(v0, e_b, e_r + p_r)
        v4, ch_g = solve_edge_update(v2, e_g, e_b + p_b)
        v6, ch_r = solve_edge_update(v4, e_r, e_g + p_g)
        sol = gf2_solve_combination(p_r + p_b, v6 ^ v0)
        if sol is None:
            raise ValueError(f"{lat['code_id']}: 1-period logical return failed mod plaquettes")
        for fi in range(len(p_r)):
            if (sol >> fi) & 1:
                ch_g ^= f_r_gedges[fi]
                v4 ^= p_r[fi]
                v6 ^= p_r[fi]
        for fi in range(len(p_b)):
            if (sol >> (len(p_r) + fi)) & 1:
                ch_r ^= f_b_redges[fi]
                v6 ^= p_b[fi]
        if v6 != v0:
            raise ValueError(f"{lat['code_id']}: strict 1-period logical closure failed")
        for tz in e_g + p_g + p_b:
            if ((v0 & tz).bit_count() & 1) != 0:
                raise ValueError(f"{lat['code_id']}: v0 commutation failed")
        for tz in e_r + p_r + p_g:
            if ((v2 & tz).bit_count() & 1) != 0:
                raise ValueError(f"{lat['code_id']}: v2 commutation failed")
        for tz in e_b + p_b + p_r:
            if ((v4 & tz).bit_count() & 1) != 0:
                raise ValueError(f"{lat['code_id']}: v4 commutation failed")
        trajs.append((v0, v2, v4, ch_b, ch_g, ch_r))

    nb = len(faces["B"])
    ng = len(faces["G"])
    nr = len(faces["R"])
    num_f = nb + ng + nr

    def fid(col: str, fi: int) -> int:
        if col == "B":
            return fi
        if col == "G":
            return nb + fi
        return nb + ng + fi

    # Enumerate all 9m = 4.5n elementary fault mechanisms in one 6-round period:
    # Each fault has endpoints (u_fid at cycle 0, v_fid at cycle delta_s), logical bitmask lmask, and structured descriptor.
    faults: list[dict[str, Any]] = []
    # 1. Data Z faults in 3 distinct slots per cycle: slot 0 (after rX/gZ), slot 2 (after bX/rZ), slot 4 (after gX/bZ)
    for slot, c1, ds1, c2, ds2, tidx in (
        (0, "B", 0, "R", -1, 0),
        (2, "B", 0, "G", 0, 1),
        (4, "G", 0, "R", 0, 2),
    ):
        for v in range(n):
            lm = 0
            for j, tr in enumerate(trajs):
                if (tr[tidx] >> v) & 1:
                    lm |= 1 << j
            faults.append(
                {
                    "idx": len(faults),
                    "kind": "Z",
                    "slot": slot,
                    "qubit": v,
                    "u": fid(c1, v2f[c1][v]),
                    "v": fid(c2, v2f[c2][v]),
                    "ds": ds2 - ds1,
                    "ds_base": ds1,
                    "lmask": lm,
                }
            )
    # 2. X-edge measurement faults at rX (slot 0), bX (slot 2), gX (slot 4)
    for col, slot, c1, ds1, c2, ds2, chidx in (
        ("R", 0, "G", -1, "B", 0, 5),
        ("B", 2, "R", -1, "G", 0, 3),
        ("G", 4, "B", 0, "R", 0, 4),
    ):
        for ei, (qu, qv) in enumerate(edges[col]):
            if v2f[c1][qu] != v2f[c1][qv] or v2f[c2][qu] != v2f[c2][qv]:
                raise ValueError(f"{lat['code_id']}: edge {col}[{ei}] face incidence mismatch")
            lm = 0
            for j, tr in enumerate(trajs):
                if ei in tr[chidx]:
                    lm |= 1 << j
            faults.append(
                {
                    "idx": len(faults),
                    "kind": "M",
                    "slot": slot,
                    "color": col,
                    "edge_idx": ei,
                    "edge": [qu, qv],
                    "u": fid(c1, v2f[c1][qu]),
                    "v": fid(c2, v2f[c2][qu]),
                    "ds": ds2 - ds1,
                    "ds_base": ds1,
                    "lmask": lm,
                }
            )

    return {
        "num_faces": num_f,
        "nb": nb,
        "ng": ng,
        "nr": nr,
        "k": k,
        "trajs": trajs,
        "faults": faults,
    }


def format_spacetime_input(dem: dict[str, Any]) -> str:
    """Canonical ASCII input for Engine 1-ST (certify_hyperbolic_floquet_spacetime.c)."""
    num_f = dem["num_faces"]
    k = dem["k"]
    faults = dem["faults"]
    lines = [f"{num_f} {len(faults)} {k}"]
    for f in faults:
        lo = f["lmask"] & ((1 << 64) - 1)
        hi = f["lmask"] >> 64
        lines.append(f"{f['u']} {f['v']} {f['ds']} {f['ds_base']} {lo:x} {hi:x}")
    return "\n".join(lines) + "\n"


def exact_spacetime_bfs_python(dem: dict[str, Any], upper_cap: int) -> dict[str, Any]:
    """Independent exact Python 2-label BFS in F x Z for bulk phenomenological d_spacetime."""
    num_f = require_strict_int(dem["num_faces"], "dem.num_faces")
    k_val = require_strict_int(dem["k"], "dem.k")
    if num_f < 1 or k_val < 1 or k_val > 128:
        raise ValueError(f"invalid DEM dimensions num_faces={num_f}, k={k_val}")
    faults = dem["faults"]
    adj: list[list[tuple[int, int, int, int]]] = [[] for _ in range(num_f)]
    for f in faults:
        fi = require_strict_int(f["idx"], "fault.idx")
        u = require_strict_int(f["u"], "fault.u")
        v = require_strict_int(f["v"], "fault.v")
        ds = require_strict_int(f["ds"], "fault.ds")
        ds_base = require_strict_int(f["ds_base"], "fault.ds_base")
        lm = require_strict_int(f["lmask"], "fault.lmask")
        if u < 0 or u >= num_f or v < 0 or v >= num_f:
            raise ValueError(f"fault {fi}: face id out of range")
        if ds < -1 or ds > 1 or ds_base < -1 or ds_base > 1:
            raise ValueError(f"fault {fi}: ds={ds} / ds_base={ds_base} violates unit-stride contract [-1, 1]")
        if lm < 0 or (lm >> k_val) != 0:
            raise ValueError(f"fault {fi}: logical label {lm:#x} exceeds width k={k_val}")
        adj[u].append((v, ds, lm, fi))
        adj[v].append((u, -ds, lm, fi))

    best_d = upper_cap + 1
    best_path: list[tuple[int, int]] = []  # list of (fault_idx, cycle_shift_s)
    best_lmask = 0
    states_visited = 0

    for src in range(num_f):
        d1: dict[tuple[int, int], tuple[int, int]] = {(src, 0): (0, 0)}
        d2: dict[tuple[int, int], tuple[int, int]] = {}
        q: deque[tuple[int, int, int, int, list[tuple[int, int]]]] = deque([(src, 0, 0, 0, [])])
        while q:
            u, cur_ds, dist, mask, path = q.popleft()
            states_visited += 1
            if dist >= best_d:
                continue
            for v, dds, lm, fi in adj[u]:
                nd = dist + 1
                nds = cur_ds + dds
                nm = mask ^ lm
                f = faults[fi]
                fu = require_strict_int(f["u"], "fault.u")
                fv = require_strict_int(f["v"], "fault.v")
                fds = require_strict_int(f["ds"], "fault.ds")
                fds_base = require_strict_int(f["ds_base"], "fault.ds_base")
                if u == fu and v == fv and dds == fds:
                    s_inst = cur_ds - fds_base
                else:
                    s_inst = cur_ds - (fds_base + fds)
                npath = path + [(fi, s_inst)]
                if v == src and nds == 0:
                    if nm != 0 and nd < best_d:
                        best_d = nd
                        best_path = npath
                        best_lmask = nm
                    continue
                if nd >= best_d or abs(nds) > best_d - nd:
                    continue
                st = (v, nds)
                if st not in d1:
                    d1[st] = (nd, nm)
                    q.append((v, nds, nd, nm, npath))
                elif d1[st][1] != nm and st not in d2:
                    d2[st] = (nd, nm)
                    q.append((v, nds, nd, nm, npath))

    if best_d > upper_cap or not best_path:
        raise ValueError("spacetime BFS failed to find nontrivial fault cycle")
    return {
        "exact_d_spacetime": best_d,
        "states_visited": states_visited,
        "witness_fault_instances": [{"fault_idx": fi, "cycle_offset": s} for fi, s in best_path],
        "logical_flip_mask_hex": f"{best_lmask:x}",
    }


def _css_project_measure_state(
    x_gens: list[tuple[int, int]],
    z_gens: list[tuple[int, int]],
    m_type: str,
    m_mask: int,
) -> tuple[int, list[tuple[int, int]], list[tuple[int, int]]]:
    """Exact projective measurement of pure X or Z Pauli m_mask on a pure CSS stabilizer state."""
    if m_type == "X":
        anti = [i for i, (zm, _) in enumerate(z_gens) if ((zm & m_mask).bit_count() & 1) != 0]
        if anti:
            p = anti[0]
            pm, ps = z_gens[p]
            anti_set = set(anti)
            new_z = [z_gens[i] for i in range(len(z_gens)) if i not in anti_set]
            for i in anti[1:]:
                zm, zs = z_gens[i]
                new_z.append((zm ^ pm, zs ^ ps))
            new_x = list(x_gens) + [(m_mask, 0)]
            return 0, new_x, new_z
        basis: dict[int, tuple[int, int]] = {}
        for xm, xs in x_gens:
            x, s = xm, xs
            for piv, (bm, bs) in basis.items():
                if x & piv:
                    x ^= bm
                    s ^= bs
            if x != 0:
                basis[x & -x] = (x, s)
        x, s = m_mask, 0
        for piv, (bm, bs) in basis.items():
            if x & piv:
                x ^= bm
                s ^= bs
        if x != 0:
            raise ValueError("CSS projective measurement state incomplete (X)")
        return s, x_gens, z_gens
    anti = [i for i, (xm, _) in enumerate(x_gens) if ((xm & m_mask).bit_count() & 1) != 0]
    if anti:
        p = anti[0]
        pm, ps = x_gens[p]
        anti_set = set(anti)
        new_x = [x_gens[i] for i in range(len(x_gens)) if i not in anti_set]
        for i in anti[1:]:
            xm, xs = x_gens[i]
            new_x.append((xm ^ pm, xs ^ ps))
        new_z = list(z_gens) + [(m_mask, 0)]
        return 0, new_x, new_z
    basis = {}
    for zm, zs in z_gens:
        x, s = zm, zs
        for piv, (bm, bs) in basis.items():
            if x & piv:
                x ^= bm
                s ^= bs
        if x != 0:
            basis[x & -x] = (x, s)
    x, s = m_mask, 0
    for piv, (bm, bs) in basis.items():
        if x & piv:
            x ^= bm
            s ^= bs
    if x != 0:
        raise ValueError("CSS projective measurement state incomplete (Z)")
    return s, x_gens, z_gens


def verify_spacetime_witness_by_circuit_simulation(
    lat: dict[str, Any],
    dem: dict[str, Any],
    witness_instances: list[dict[str, Any]],
    expected_d: int,
    *,
    run_full_stabilizer_sim: bool = True,
) -> dict[str, Any]:
    """Independently verify a spacetime fault witness by:
      1. Exact detector-syndrome & logical-flip check in the bulk DEM;
      2. Exact open-boundary Pauli-frame simulation across clean cycles;
      3. Optional full projective CSS quantum stabilizer circuit simulation (from |+>^n
         through warmup + faulty cycles + noiseless cooldown + final rX readout).
    """
    if len(witness_instances) != expected_d:
        raise ValueError(f"{lat['code_id']}: spacetime witness length {len(witness_instances)} != {expected_d}")
    faults = dem["faults"]
    trajs = dem["trajs"]
    edges = lat["edges"]
    faces = lat["faces"]
    n = lat["n"]

    # 1. Exact DEM zero-detector and nonzero-logical check
    det_parity: dict[tuple[int, int], int] = {}
    lmask = 0
    min_s = 10**9
    max_s = -10**9
    seen_inst: set[tuple[int, int]] = set()
    for inst in witness_instances:
        fi = require_strict_int(inst["fault_idx"], "fault_idx")
        s_off = require_strict_int(inst["cycle_offset"], "cycle_offset")
        if fi < 0 or fi >= len(faults):
            raise ValueError(f"{lat['code_id']}: fault_idx {fi} out of range")
        if (fi, s_off) in seen_inst:
            raise ValueError(f"{lat['code_id']}: duplicate fault instance ({fi}, {s_off})")
        seen_inst.add((fi, s_off))
        f = faults[fi]
        k1 = (f["u"], s_off + f["ds_base"])
        k2 = (f["v"], s_off + f["ds_base"] + f["ds"])
        det_parity[k1] = det_parity.get(k1, 0) ^ 1
        det_parity[k2] = det_parity.get(k2, 0) ^ 1
        lmask ^= f["lmask"]
        min_s = min(min_s, s_off)
        max_s = max(max_s, s_off)
    fired = [k for k, v in det_parity.items() if v != 0]
    if fired:
        raise ValueError(f"{lat['code_id']}: spacetime witness triggers DEM detectors: {fired}")
    if lmask == 0:
        raise ValueError(f"{lat['code_id']}: spacetime witness is logically trivial (lmask=0)")

    # 2. Shift fault cycle offsets into clean open-boundary window [2 .. 2 + span] with noiseless warmup & cooldown
    shift = 2 - min_s
    t_cycles = (max_s + shift) + 3
    z_faults_by_step: dict[tuple[int, int], list[int]] = {}
    m_faults_by_step: dict[tuple[int, str], set[int]] = {}
    for inst in witness_instances:
        f = faults[inst["fault_idx"]]
        s_clean = inst["cycle_offset"] + shift
        if f["kind"] == "Z":
            z_faults_by_step.setdefault((s_clean, f["slot"]), []).append(f["qubit"])
        else:
            m_faults_by_step.setdefault((s_clean, f["color"]), set()).add(f["edge_idx"])

    fb_r = [_face_edges_of_color(vs, edges["R"]) for vs in faces["B"]]
    fb_g = [_face_edges_of_color(vs, edges["G"]) for vs in faces["B"]]
    fg_b = [_face_edges_of_color(vs, edges["B"]) for vs in faces["G"]]
    fg_r = [_face_edges_of_color(vs, edges["R"]) for vs in faces["G"]]
    fr_g = [_face_edges_of_color(vs, edges["G"]) for vs in faces["R"]]
    fr_b = [_face_edges_of_color(vs, edges["B"]) for vs in faces["R"]]

    # Open-boundary Pauli-frame check
    z_err = 0
    meas: dict[tuple[int, str, int], int] = {}
    for s in range(t_cycles):
        for slot, col in ((0, "R"), (1, "G"), (2, "B"), (3, "R"), (4, "G"), (5, "B")):
            rnd = 6 * s + slot
            if slot in (0, 2, 4):
                mset = m_faults_by_step.get((s, col), set())
                for ei, (u, v) in enumerate(edges[col]):
                    bit = (((z_err >> u) ^ (z_err >> v)) & 1) ^ (1 if ei in mset else 0)
                    meas[(rnd, col, ei)] = bit
            for q in z_faults_by_step.get((s, slot), []):
                z_err ^= 1 << q
    for ei, (u, v) in enumerate(edges["R"]):
        meas[(6 * t_cycles, "R", ei)] = ((z_err >> u) ^ (z_err >> v)) & 1

    for s in range(t_cycles):
        for fi in range(len(faces["B"])):
            v1 = sum(meas[(6 * s + 0, "R", ei)] for ei in fb_r[fi]) & 1
            v2 = sum(meas[(6 * s + 4, "G", ei)] for ei in fb_g[fi]) & 1
            if (v1 ^ v2) != 0:
                raise ValueError(f"{lat['code_id']}: Pauli-frame D_B({s},{fi}) fired")
        for fi in range(len(faces["G"])):
            v1 = sum(meas[(6 * s + 2, "B", ei)] for ei in fg_b[fi]) & 1
            v2 = sum(meas[(6 * s + 6, "R", ei)] for ei in fg_r[fi]) & 1
            if (v1 ^ v2) != 0:
                raise ValueError(f"{lat['code_id']}: Pauli-frame D_G({s},{fi}) fired")
        if s < t_cycles - 1:
            for fi in range(len(faces["R"])):
                v1 = sum(meas[(6 * s + 4, "G", ei)] for ei in fr_g[fi]) & 1
                v2 = sum(meas[(6 * s + 8, "B", ei)] for ei in fr_b[fi]) & 1
                if (v1 ^ v2) != 0:
                    raise ValueError(f"{lat['code_id']}: Pauli-frame D_R({s},{fi}) fired")

    sim_lmask = 0
    for j, (v0, _v2, _v4, ch_b, ch_g, ch_r) in enumerate(trajs):
        flip = (z_err & v0).bit_count() & 1
        for s in range(t_cycles):
            for ei in ch_b:
                flip ^= meas[(6 * s + 2, "B", ei)]
            for ei in ch_g:
                flip ^= meas[(6 * s + 4, "G", ei)]
            for ei in ch_r:
                flip ^= meas[(6 * s + 6, "R", ei)]
        if flip != 0:
            sim_lmask |= 1 << j
    if sim_lmask != lmask:
        raise ValueError(f"{lat['code_id']}: Pauli-frame logical flip mask {sim_lmask:x} != DEM {lmask:x}")

    proj_verified = False
    if run_full_stabilizer_sim:
        x_gens = [(1 << i, 0) for i in range(n)]
        z_gens: list[tuple[int, int]] = []
        p_meas: dict[tuple[int, str, int], int] = {}
        for s in range(t_cycles):
            for slot, (col, mtype) in enumerate((("R", "X"), ("G", "Z"), ("B", "X"), ("R", "Z"), ("G", "X"), ("B", "Z"))):
                rnd = 6 * s + slot
                mset = m_faults_by_step.get((s, col), set()) if mtype == "X" else set()
                for ei, (u, v) in enumerate(edges[col]):
                    out, x_gens, z_gens = _css_project_measure_state(x_gens, z_gens, mtype, (1 << u) | (1 << v))
                    if ei in mset:
                        out ^= 1
                    p_meas[(rnd, col, ei)] = out
                for q in z_faults_by_step.get((s, slot), []):
                    bit = 1 << q
                    x_gens = [(xm, xs ^ (1 if (xm & bit) else 0)) for xm, xs in x_gens]
        for ei, (u, v) in enumerate(edges["R"]):
            out, x_gens, z_gens = _css_project_measure_state(x_gens, z_gens, "X", (1 << u) | (1 << v))
            p_meas[(6 * t_cycles, "R", ei)] = out
        for s in range(1, t_cycles):
            for fi in range(len(faces["B"])):
                v1 = sum(p_meas[(6 * s + 0, "R", ei)] for ei in fb_r[fi]) & 1
                v2 = sum(p_meas[(6 * s + 4, "G", ei)] for ei in fb_g[fi]) & 1
                if (v1 ^ v2) != 0:
                    raise ValueError(f"{lat['code_id']}: projective sim D_B({s},{fi}) fired")
            for fi in range(len(faces["G"])):
                v1 = sum(p_meas[(6 * s + 2, "B", ei)] for ei in fg_b[fi]) & 1
                v2 = sum(p_meas[(6 * s + 6, "R", ei)] for ei in fg_r[fi]) & 1
                if (v1 ^ v2) != 0:
                    raise ValueError(f"{lat['code_id']}: projective sim D_G({s},{fi}) fired")
            if s < t_cycles - 1:
                for fi in range(len(faces["R"])):
                    v1 = sum(p_meas[(6 * s + 4, "G", ei)] for ei in fr_g[fi]) & 1
                    v2 = sum(p_meas[(6 * s + 8, "B", ei)] for ei in fr_b[fi]) & 1
                    if (v1 ^ v2) != 0:
                        raise ValueError(f"{lat['code_id']}: projective sim D_R({s},{fi}) fired")
        # Measure final X-logical v0 signs directly from x_gens + frame outcomes (from s=0..t_cycles-1)
        proj_lmask = 0
        for j, (v0, _v2, _v4, ch_b, ch_g, ch_r) in enumerate(trajs):
            # Initial |+>^n has every pure-X operator at +1; evaluate final v0 sign directly in x_gens!
            out_v0, x_gens, z_gens = _css_project_measure_state(x_gens, z_gens, "X", v0)
            flip = out_v0
            for s in range(t_cycles):
                for ei in ch_b:
                    flip ^= p_meas[(6 * s + 2, "B", ei)]
                for ei in ch_g:
                    flip ^= p_meas[(6 * s + 4, "G", ei)]
                for ei in ch_r:
                    flip ^= p_meas[(6 * s + 6, "R", ei)]
            if flip != 0:
                proj_lmask |= 1 << j
        if proj_lmask != lmask:
            raise ValueError(f"{lat['code_id']}: projective sim logical mask {proj_lmask:x} != DEM {lmask:x}")
        proj_verified = True

    return {
        "dem_detectors_fired": 0,
        "pauli_frame_detectors_fired": 0,
        "projective_circuit_verified": proj_verified,
        "open_boundary_cycles": t_cycles,
        "logicals_flipped_count": lmask.bit_count(),
        "logical_flip_mask_hex": f"{lmask:x}",
    }


# ==================== Certifier Input Format & Prover Validators ====================


def format_css_certifier_input(snap: dict[str, Any]) -> str:
    """Format canonical ASCII input file for Engine 1 (certify_hyperbolic_floquet_exact.c)."""
    n = snap["n"]
    hx = snap["hx"]
    hz = snap["hz"]
    gens = snap["gens"]
    lines = [f"{n} {len(hx)} {len(hz)} {len(gens)}"]
    for r in hx:
        lines.append(f"{len(r)} " + " ".join(str(q) for q in r))
    for r in hz:
        lines.append(f"{len(r)} " + " ".join(str(q) for q in r))
    for g in gens:
        lines.append(" ".join(str(v) for v in g))
    return "\n".join(lines) + "\n"


def validate_css_witness(
    witness: object,
    expected_w: int,
    n: int,
    chk_masks: list[int],
    own_basis: dict[int, int],
    label: str,
) -> None:
    if not isinstance(witness, list) or len(witness) != expected_w:
        raise ValueError(f"{label}: witness length mismatch (expected {expected_w})")
    prev = -1
    wmask = 0
    for q in witness:
        qi = require_strict_int(q, f"{label}: witness qubit")
        if qi < 0 or qi >= n or qi <= prev:
            raise ValueError(f"{label}: witness not strictly increasing in 0..{n - 1}: {witness!r}")
        prev = qi
        wmask |= 1 << qi
    for idx, cm in enumerate(chk_masks):
        if ((wmask & cm).bit_count() & 1) != 0:
            raise ValueError(f"{label}: witness fails syndrome check {idx}")
    if gf2_in_span(wmask, own_basis):
        raise ValueError(f"{label}: witness is trivial (lies in stabilizer span)")


def validate_engine1_result(
    raw: dict[str, Any],
    snap: dict[str, Any],
    input_sha256: str,
    c_sha256: str,
    label: str,
    *,
    expected_maxw: int | None = None,
    expected_sym_mode: int | None = None,
) -> dict[str, Any]:
    """Fail-closed validation of Engine 1 JSON output + independent GF(2) witness check."""
    if not isinstance(raw, dict):
        raise ValueError(f"{label}: Engine 1 output must be a dict")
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
    if set(raw.keys()) != expected_root_keys:
        raise ValueError(f"{label}: Engine 1 root key set mismatch: {sorted(raw.keys())!r}")
    if raw.get("engine") != "certify_hyperbolic_floquet_exact":
        raise ValueError(f"{label}: unexpected engine {raw.get('engine')!r}")
    expected_orbits = count_automorphism_orbits(snap["n"], snap["gens"])
    for key, exp in (
        ("n", snap["n"]),
        ("mx", snap["mx"]),
        ("mz", snap["mz"]),
        ("rank_x", snap["rank_x"]),
        ("rank_z", snap["rank_z"]),
        ("k", snap["k"]),
        ("max_rw_x", snap["w_x"]),
        ("max_rw_z", snap["w_z"]),
        ("automorphism_gens", len(snap["gens"])),
        ("automorphism_orbits", expected_orbits),
    ):
        val = raw.get(key)
        if not is_strict_int(val) or val != exp:
            raise ValueError(f"{label}: Engine 1 {key}={val!r} != expected {exp!r}")
    if raw.get("input_sha256") != input_sha256:
        raise ValueError(f"{label}: Engine 1 input_sha256 mismatch")
    if raw.get("c_source_sha256") != c_sha256:
        raise ValueError(f"{label}: Engine 1 c_source_sha256 mismatch")

    sym = raw.get("sym_mode")
    threads = raw.get("threads")
    split_depth = raw.get("split_depth")
    maxw = raw.get("maxw")
    want_sym = (1 if len(snap["gens"]) > 0 else 0) if expected_sym_mode is None else expected_sym_mode
    if not is_strict_int(sym) or sym != want_sym:
        raise ValueError(f"{label}: invalid sym_mode {sym!r} (expected {want_sym!r})")
    if not is_strict_int(threads) or not 1 <= threads <= 16:
        raise ValueError(f"{label}: invalid threads {threads!r}")
    if not is_strict_int(split_depth) or not 0 <= split_depth <= 10:
        raise ValueError(f"{label}: invalid split_depth {split_depth!r}")
    if not is_strict_int(maxw) or not 1 <= maxw <= 64:
        raise ValueError(f"{label}: invalid maxw {maxw!r}")
    if expected_maxw is not None and maxw != expected_maxw:
        raise ValueError(f"{label}: Engine 1 maxw={maxw} != expected {expected_maxw}")

    sector_keys = {"side", "exact_d", "proven_lb", "complete", "total_nodes", "elapsed_ms", "witness", "levels"}
    level_keys = {"w", "tasks", "tasks_done", "nodes", "found", "elapsed_ms"}
    out_d: dict[str, int] = {}
    for side, chk_masks, own_basis in (("Z", snap["hx_masks"], snap["bz"]), ("X", snap["hz_masks"], snap["bx"])):
        sec = raw.get(f"sector_{side}")
        if not isinstance(sec, dict) or set(sec.keys()) != sector_keys:
            raise ValueError(f"{label}: sector_{side} malformed")
        if not strict_json_equal(sec.get("side"), side) or sec.get("complete") is not True:
            raise ValueError(f"{label}: sector_{side} incomplete")
        d = sec["exact_d"]
        lb = sec["proven_lb"]
        if not is_strict_int(d) or not is_strict_int(lb) or d <= 0 or d != lb or d > maxw:
            raise ValueError(f"{label}: sector_{side} invalid exact_d/proven_lb")
        if not is_strict_int(sec["elapsed_ms"]) or sec["elapsed_ms"] < 0:
            raise ValueError(f"{label}: sector_{side} invalid elapsed_ms")
        levels = sec["levels"]
        if not isinstance(levels, list) or len(levels) != d:
            raise ValueError(f"{label}: sector_{side} levels length mismatch")
        total = 0
        for idx, lv in enumerate(levels, start=1):
            if not isinstance(lv, dict) or set(lv.keys()) != level_keys or not strict_json_equal(lv.get("w"), idx):
                raise ValueError(f"{label}: sector_{side} malformed level {idx}")
            nodes = lv["nodes"]
            tasks = lv["tasks"]
            done = lv["tasks_done"]
            ms = lv["elapsed_ms"]
            if not all(is_strict_int(v) and v >= 0 for v in (nodes, tasks, done, ms)) or nodes <= 0:
                raise ValueError(f"{label}: sector_{side} invalid counters at w={idx}")
            if done > tasks:
                raise ValueError(f"{label}: sector_{side} impossible tasks_done={done} > tasks={tasks} at w={idx}")
            total += nodes
            if idx < d:
                if lv["found"] is not False or done != tasks:
                    raise ValueError(f"{label}: sector_{side} incomplete or early hit at w={idx}")
            else:
                if lv["found"] is not True:
                    raise ValueError(f"{label}: sector_{side} missing witness at w=d")
        if not strict_json_equal(sec.get("total_nodes"), total):
            raise ValueError(f"{label}: sector_{side} total_nodes mismatch")
        validate_css_witness(sec["witness"], d, snap["n"], chk_masks, own_basis, f"{label}:{side}")
        out_d[side] = d

    return {
        "exact_d_Z": out_d["Z"],
        "exact_d_X": out_d["X"],
        "sector_Z": raw["sector_Z"],
        "sector_X": raw["sector_X"],
    }


def validate_spacetime_c_result(
    raw: dict[str, Any],
    dem: dict[str, Any],
    input_sha256: str,
    c_sha256: str,
    label: str,
    expected_cap: int,
) -> dict[str, Any]:
    """Fail-closed validation of Spacetime C11 Prover JSON output."""
    if not isinstance(raw, dict):
        raise ValueError(f"{label}: spacetime C11 output must be a dict")
    expected_keys = {
        "engine",
        "num_faces",
        "num_faults",
        "k",
        "upper_cap",
        "exact_d_spacetime",
        "complete",
        "states_visited",
        "elapsed_ms",
        "witness_verified_in_c",
        "logical_flip_mask_hex",
        "witness_fault_instances",
        "input_sha256",
        "c_source_sha256",
    }
    if set(raw.keys()) != expected_keys:
        raise ValueError(f"{label}: spacetime C11 root key set mismatch: {sorted(raw.keys())!r}")
    if raw.get("engine") != "certify_hyperbolic_floquet_spacetime":
        raise ValueError(f"{label}: unexpected spacetime engine {raw.get('engine')!r}")
    for key, exp in (
        ("num_faces", dem["num_faces"]),
        ("num_faults", len(dem["faults"])),
        ("k", dem["k"]),
        ("upper_cap", expected_cap),
    ):
        val = raw.get(key)
        if not is_strict_int(val) or val != exp:
            raise ValueError(f"{label}: spacetime C11 {key}={val!r} != {exp!r}")
    if raw.get("complete") is not True or raw.get("witness_verified_in_c") is not True:
        raise ValueError(f"{label}: spacetime C11 not complete/verified")
    d_st = require_strict_int(raw.get("exact_d_spacetime"), f"{label}: exact_d_spacetime")
    if d_st < 1 or d_st > expected_cap:
        raise ValueError(f"{label}: invalid exact_d_spacetime={d_st}")
    states_visited = require_strict_int(raw.get("states_visited"), f"{label}: states_visited")
    elapsed_ms = require_strict_int(raw.get("elapsed_ms"), f"{label}: elapsed_ms")
    if states_visited < dem["num_faces"] or elapsed_ms < 0:
        raise ValueError(f"{label}: invalid states_visited={states_visited} (min {dem['num_faces']}) or elapsed_ms={elapsed_ms}")
    if raw.get("input_sha256") != input_sha256:
        raise ValueError(f"{label}: spacetime C11 input_sha256 mismatch")
    if raw.get("c_source_sha256") != c_sha256:
        raise ValueError(f"{label}: spacetime C11 c_source_sha256 mismatch")
    w_list = raw.get("witness_fault_instances")
    if not isinstance(w_list, list) or len(w_list) != d_st:
        raise ValueError(f"{label}: spacetime C11 witness_fault_instances length mismatch")
    faults = dem["faults"]
    seen_insts: set[tuple[int, int]] = set()
    det_parity: dict[tuple[int, int], int] = {}
    recomputed_mask = 0
    for inst in w_list:
        if not isinstance(inst, dict) or set(inst.keys()) != {"fault_idx", "cycle_offset"}:
            raise ValueError(f"{label}: malformed spacetime witness instance: {inst!r}")
        fi = require_strict_int(inst["fault_idx"], f"{label}: fault_idx")
        s_off = require_strict_int(inst["cycle_offset"], f"{label}: cycle_offset")
        if fi < 0 or fi >= len(faults):
            raise ValueError(f"{label}: witness fault_idx={fi} out of range")
        key_inst = (fi, s_off)
        if key_inst in seen_insts:
            raise ValueError(f"{label}: duplicate witness fault instance {key_inst}")
        seen_insts.add(key_inst)
        f = faults[fi]
        d_a = (f["u"], s_off + f["ds_base"])
        d_b = (f["v"], s_off + f["ds_base"] + f["ds"])
        det_parity[d_a] = det_parity.get(d_a, 0) ^ 1
        det_parity[d_b] = det_parity.get(d_b, 0) ^ 1
        recomputed_mask ^= f["lmask"]
    if any(v != 0 for v in det_parity.values()):
        raise ValueError(f"{label}: spacetime C11 witness leaves nonzero detector flips")
    if recomputed_mask == 0 or (recomputed_mask >> dem["k"]) != 0:
        raise ValueError(f"{label}: spacetime C11 witness has trivial or out-of-width logical mask")
    lhex = raw.get("logical_flip_mask_hex")
    if not isinstance(lhex, str) or not re.match(r"^[0-9a-f]+\Z", lhex) or int(lhex, 16) == 0:
        raise ValueError(f"{label}: invalid logical_flip_mask_hex {lhex!r}")
    want_lhex = f"{recomputed_mask:x}"
    if not strict_json_equal(lhex, want_lhex):
        raise ValueError(f"{label}: logical_flip_mask_hex mismatch ({lhex!r} != recomputed {want_lhex!r})")
    return {
        "exact_d_spacetime": d_st,
        "states_visited": states_visited,
        "witness_fault_instances": w_list,
        "logical_flip_mask_hex": lhex,
    }


def parse_exactb_word_line(line: str, expected_w: int, label: str) -> list[int]:
    m = _EXACTB_WORD_RE.match(line)
    if m is None:
        raise ValueError(f"{label}: exactB WORD line malformed: {line!r}")
    wt = int(m.group(1))
    coords = [int(tok) for tok in m.group(2).split(" ")]
    if wt != expected_w or len(coords) != expected_w:
        raise ValueError(f"{label}: exactB WORD weight mismatch ({wt}, len={len(coords)}, expected={expected_w})")
    return sorted(coords)


def validate_exactb_run(
    run: dict[str, Any],
    *,
    snap: dict[str, Any],
    code_id: str,
    color: str,
    side: str,
    expected_mode: str,
    expected_w: int,
    expected: str,
    parity: bool,
) -> None:
    """Fail-closed validation for a single-threaded exactB cross-check run + WORD witness."""
    if not isinstance(run, dict):
        raise ValueError(f"{code_id}:{color}: exactB run must be a dict")
    exactb_run_keys = {
        "code_id",
        "color",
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
    if set(run.keys()) != exactb_run_keys:
        raise ValueError(f"{code_id}:{color}: exactB run key set mismatch: {sorted(run.keys())!r}")
    if not strict_json_equal(run.get("code_id"), code_id):
        raise ValueError(f"{code_id}:{color}: exactB code_id mismatch")
    if not strict_json_equal(run.get("color"), color) or color not in COLORS:
        raise ValueError(f"{code_id}:{color}: exactB color mismatch")
    if not strict_json_equal(run.get("side"), side) or side not in ("Z", "X"):
        raise ValueError(f"{code_id}:{color}: exactB side mismatch")
    if not strict_json_equal(run.get("mode"), expected_mode) or expected_mode not in ("translations", "no_symmetry"):
        raise ValueError(f"{code_id}:{color}: exactB mode mismatch")
    w_val = run.get("W")
    if not is_strict_int(w_val) or w_val != expected_w or expected_w < 1:
        raise ValueError(f"{code_id}:{color}: exactB W mismatch ({w_val!r} != {expected_w!r})")
    if expected not in ("none", "yes"):
        raise ValueError(f"{code_id}:{color}: invalid expected token {expected!r}")
    if not strict_json_equal(run.get("expected"), expected) or not strict_json_equal(run.get("found"), expected):
        raise ValueError(f"{code_id}:{color}: exactB expected/found mismatch")
    if run.get("agrees") is not True:
        raise ValueError(f"{code_id}:{color}: exactB agrees is not True")

    res_line = run.get("result")
    concl = run.get("conclusion")
    if not isinstance(res_line, str) or not isinstance(concl, str):
        raise ValueError(f"{code_id}:{color}: exactB result/conclusion must be strings")
    m = _EXACTB_RESULT_RE.match(res_line)
    if m is None:
        raise ValueError(f"{code_id}:{color}: exactB RESULT line malformed: {res_line!r}")

    r_side = m.group(1)
    r_w = int(m.group(2))
    r_searched = int(m.group(3))
    r_found = m.group(4)
    r_nodes = int(m.group(5))
    r_generated = int(m.group(6))
    r_leaves = int(m.group(7))
    r_threads = int(m.group(8))

    if r_side != side or r_w != expected_w or r_found != expected:
        raise ValueError(f"{code_id}:{color}: exactB RESULT fields inconsistent: {res_line!r}")
    if r_threads != 1:
        raise ValueError(f"{code_id}:{color}: exactB must run single-threaded (threads=1), got {r_threads}")
    max_chk_w = snap["w_x"] if side == "Z" else snap["w_z"]
    if r_generated > r_nodes * max_chk_w:
        raise ValueError(
            f"{code_id}:{color}: exactB impossible generated={r_generated} > nodes*max_chk_w ({r_nodes}*{max_chk_w})"
        )

    if expected == "none":
        parity_skip = parity and ((expected_w & 1) == 1)
        want_searched = expected_w - 1 if parity_skip else expected_w
        if r_searched != want_searched:
            raise ValueError(
                f"{code_id}:{color}: exactB searched={r_searched} != expected {want_searched}"
            )
        if want_searched == 0:
            if r_nodes != 0 or r_generated != 0 or r_leaves != 0:
                raise ValueError(f"{code_id}:{color}: exactB parity-0 run has unexpected counters")
        elif want_searched >= 3:
            if r_nodes < 1 or r_generated < 1:
                raise ValueError(f"{code_id}:{color}: exactB RESULT must show positive search work at searched={want_searched}")
        elif r_nodes < 0 or r_generated < 0:
            raise ValueError(f"{code_id}:{color}: exactB RESULT has negative counters")
        if r_leaves < 0 or r_leaves > r_nodes:
            raise ValueError(f"{code_id}:{color}: exactB negative run has invalid leaves={r_leaves} for nodes={r_nodes}")
        if run.get("word") is not None:
            raise ValueError(f"{code_id}:{color}: exactB negative run must have word=None")
        want_concl = (
            f"CONCLUSION: no nontrivial {side}-logical of weight <= {expected_w}, d_{side} >= {expected_w + 1}"
            + (" (parity)" if parity_skip else "")
        )
        if concl != want_concl:
            raise ValueError(f"{code_id}:{color}: exactB conclusion mismatch ({concl!r} != {want_concl!r})")
    else:
        if r_nodes < 1 or r_generated < 1:
            raise ValueError(f"{code_id}:{color}: exactB RESULT must show positive search work")
        if r_searched != expected_w:
            raise ValueError(f"{code_id}:{color}: exactB witness run searched={r_searched} != W={expected_w}")
        if r_leaves < 1 or r_leaves > r_nodes:
            raise ValueError(f"{code_id}:{color}: exactB witness run has invalid leaves={r_leaves} for nodes={r_nodes}")
        chk_masks = snap["hx_masks"] if side == "Z" else snap["hz_masks"]
        own_basis = snap["bz"] if side == "Z" else snap["bx"]
        validate_css_witness(run.get("word"), expected_w, snap["n"], chk_masks, own_basis, f"{code_id}:{color}:exactB:{side}")
        want_concl = f"CONCLUSION: d_{side} <= {expected_w}"
        if concl != want_concl:
            raise ValueError(f"{code_id}:{color}: exactB conclusion mismatch ({concl!r} != {want_concl!r})")
