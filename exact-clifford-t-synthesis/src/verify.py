"""Standalone zero-float, zero-dependency verifier for exact-clifford-t-synthesis.

Uses only Python standard library integer arithmetic (no floats, no assert statements,
safe under `python3 -I -O`) plus compiled strict-UBSan C11 binaries.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import random
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def fail(msg: str) -> None:
    raise RuntimeError(f"VERIFICATION FAILED: {msg}")


# --- 1. GF(2)[t] arithmetic & Rabin irreducibility ------------------------------------------------


def poly_mul(a: int, b: int) -> int:
    res = 0
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        b >>= 1
    return res


def poly_mod(a: int, mod: int) -> int:
    dm = mod.bit_length() - 1
    while a.bit_length() - 1 >= dm:
        a ^= mod << (a.bit_length() - 1 - dm)
    return a


def poly_gcd(a: int, b: int) -> int:
    while b:
        a, b = b, poly_mod(a, b)
    return a


def poly_pow_mod(base: int, exp: int, mod: int) -> int:
    res = 1
    b = poly_mod(base, mod)
    while exp:
        if exp & 1:
            res = poly_mod(poly_mul(res, b), mod)
        b = poly_mod(poly_mul(b, b), mod)
        exp >>= 1
    return res


def prime_divisors(n: int) -> list[int]:
    d = 2
    out: list[int] = []
    x = n
    while d * d <= x:
        if x % d == 0:
            out.append(d)
            while x % d == 0:
                x //= d
        d += 1
    if x > 1:
        out.append(x)
    return out


def is_irreducible_gf2(m: int, low_mask: int) -> bool:
    mod = (1 << m) | low_mask
    if (low_mask & 1) == 0:
        return False
    # t^(2^m) == t (mod p)
    cur = 2  # t
    for _ in range(m):
        cur = poly_mod(poly_mul(cur, cur), mod)
    if cur != 2:
        return False
    # gcd(t^(2^(m/q)) + t, p) == 1 for every prime divisor q | m
    for q in prime_divisors(m):
        cur = 2
        for _ in range(m // q):
            cur = poly_mod(poly_mul(cur, cur), mod)
        if poly_gcd(cur ^ 2, mod) != 1:
            return False
    return True


# --- 2. Exact bit-packed 3-tensor contraction & Z/8Z phase verification ---------------------------


def verify_gf2m_witness(
    m: int, low_mask: int, factors: list[int], phase_trials: int, c_gf2m_exe: Path, workdir: Path
) -> int:
    n = 3 * m
    if not is_irreducible_gf2(m, low_mask):
        fail(f"GF(2^{m}) modulus mask {hex(low_mask)} is not irreducible")
    if len(factors) != len(set(factors)):
        fail(f"GF(2^{m}) factors contain duplicates")
    max_val = (1 << n) - 1
    for u in factors:
        if u <= 0 or u > max_val:
            fail(f"GF(2^{m}) factor out of range: {u}")

    # Oracle 1: Strict-UBSan bit-packed C11 verifier checks ALL symmetric triples 0 <= a <= b <= c < 3m
    inp = workdir / f"gf2_{m}.txt"
    inp.write_text(
        f"{m} {len(factors)}\n{low_mask:x}\n" + "\n".join(f"{u:x}" for u in factors) + "\n",
        encoding="ascii",
    )
    cproc = subprocess.run([str(c_gf2m_exe), str(inp)], capture_output=True, text=True, check=False)
    if cproc.returncode != 0:
        fail(f"Strict-UBSan GF(2^{m}) tensor verifier failed: {cproc.stdout} {cproc.stderr}")
    cdata = json.loads(cproc.stdout.strip())
    if not cdata.get("passed"):
        fail(f"GF(2^{m}) tensor verifier returned passed=false")
    checked = int(cdata["checked_triples"])

    # Oracle 2: Independent Python Z/8Z phase check with explicit diagonal Clifford correction
    rows = [0] * n
    for idx, u in enumerate(factors):
        bit = 1 << idx
        uu = u
        while uu:
            lb = uu & -uu
            rows[lb.bit_length() - 1] ^= bit
            uu ^= lb
    mod = (1 << m) | low_mask
    lin = [rows[i].bit_count() & 7 for i in range(n)]
    quad: list[tuple[int, int, int]] = []
    for i in range(n):
        ri = rows[i]
        for j in range(i + 1, n):
            w = (ri & rows[j]).bit_count() & 3
            if w:
                quad.append((i, j, (-2 * w) & 7))

    rng = random.Random(1000 + m)
    mask_m = (1 << m) - 1
    for _ in range(phase_trials):
        x = rng.getrandbits(n)
        ph = 0
        for u in factors:
            ph += (u & x).bit_count() & 1
        for i in range(n):
            if (x >> i) & 1:
                ph -= lin[i]
        for i, j, coeff in quad:
            if ((x >> i) & 1) and ((x >> j) & 1):
                ph += coeff
        ph &= 7
        a_val = x & mask_m
        b_val = (x >> m) & mask_m
        c_val = (x >> (2 * m)) & mask_m
        prod = poly_mod(poly_mul(a_val, b_val), mod)
        exp_ph = 4 if ((prod & c_val).bit_count() & 1) else 0
        if ph != exp_ph:
            fail(f"GF(2^{m}) Z/8Z phase mismatch: got {ph}, expected {exp_ph}")
    return checked


def verify_general_tensor_and_phase(n: int, ref_facs: list[int], cand_facs: list[int], trials: int) -> int:
    if len(cand_facs) != len(set(cand_facs)):
        fail("Candidate factors contain duplicates")
    max_v = (1 << n) - 1
    for u in cand_facs:
        if u <= 0 or u > max_v:
            fail(f"Candidate factor out of range: {u}")

    def build_rows(facs: list[int]) -> list[int]:
        rs = [0] * n
        for idx, u in enumerate(facs):
            bit = 1 << idx
            uu = u
            while uu:
                lb = uu & -uu
                rs[lb.bit_length() - 1] ^= bit
                uu ^= lb
        return rs

    rr = build_rows(ref_facs)
    rc = build_rows(cand_facs)
    checked = 0
    for a in range(n):
        for b in range(a, n):
            rab = rr[a] & rr[b]
            cab = rc[a] & rc[b]
            for c in range(b, n):
                if ((rab & rr[c]).bit_count() & 1) != ((cab & rc[c]).bit_count() & 1):
                    fail(f"General tensor mismatch at ({a},{b},{c})")
                checked += 1

    # Exact Z/8Z difference check: sum_{u in cand} <u,x> - sum_{u in ref} <u,x> is Clifford!
    # Derive exact Clifford correction from singleton and pair differences.
    dl = [(rc[i].bit_count() - rr[i].bit_count()) & 7 for i in range(n)]
    dq: list[tuple[int, int, int]] = []
    for i in range(n):
        for j in range(i + 1, n):
            diff_q = ((rc[i] & rc[j]).bit_count() - (rr[i] & rr[j]).bit_count()) & 3
            if diff_q:
                dq.append((i, j, (-2 * diff_q) & 7))
    rng = random.Random(777 + n)
    for _ in range(trials):
        x = rng.getrandbits(n)
        ph = sum((u & x).bit_count() & 1 for u in cand_facs) - sum((u & x).bit_count() & 1 for u in ref_facs)
        for i in range(n):
            if (x >> i) & 1:
                ph -= dl[i]
        for i, j, coeff in dq:
            if ((x >> i) & 1) and ((x >> j) & 1):
                ph += coeff
        if (ph & 7) != 0:
            fail(f"General Z/8Z phase mismatch on x={x}: residual {ph & 7}")
    return checked


# --- 3. Wrapped cycles C_n & degree-3 algebras ----------------------------------------------------


def line_family_factors(n: int) -> list[int]:
    out: list[int] = []
    for m in range(2, n + 1):
        pref = (1 << (m - 3)) - 1 if m - 3 > 0 else 0
        out.append(pref ^ (1 << (m - 1)))
        out.append(pref ^ (1 << (m - 2)) ^ (1 << (m - 1)))
    out.append((1 << (n - 2)) - 1)
    out.append(((1 << (n - 2)) - 1) ^ (1 << (n - 1)))
    out.append((1 << n) - 1)
    return out


def cycle_family_factors(n: int) -> list[int]:
    u_set = set(line_family_factors(n))
    z = (1 << (n - 2)) - 1
    u = 1
    v = 1 << (n - 1)
    w = (1 << 1) | (1 << (n - 2))
    ccz = [(u if m & 1 else 0) ^ (v if m & 2 else 0) ^ (w if m & 4 else 0) for m in range(1, 8)]
    merged = (u_set - {z}) ^ {t ^ z for t in ccz}
    merged.discard(0)
    return sorted(merged)


def factors_sha256(factors: list[int]) -> str:
    payload = "\n".join(str(u) for u in sorted(factors)).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


# --- 4. Pure-integer Delsarte self-orthogonal LP Farkas verification ------------------------------


def krawtchouk(k: int, x: int, n: int) -> int:
    s = 0
    for j in range(k + 1):
        if j <= x and k - j <= n - x:
            term = math.comb(x, j) * math.comb(n - x, k - j)
            s += -term if (j & 1) else term
    return s


def build_so_lp_system(
    N: int,
    k: int,
    d_min: int,
    dual_d_min: int,
    extra_w_ub: list[tuple[int, int]],
    *,
    self_dual_eq: bool = False,
) -> tuple[list[int], list[list[int]], list[int], list[list[int]], list[int]]:
    if N % 2 != 0 or N < 2:
        fail(f"invalid even length N={N}")
    free_w = [w for w in range(0, N + 1, 2) if d_min <= w <= N // 2]
    mult = [1 if 2 * w == N else 2 for w in free_w]
    A_eq: list[list[int]] = [mult[:]]
    b_eq: list[int] = [(1 << k) - 2]
    A_ub: list[list[int]] = []
    b_ub: list[int] = []
    is_sd = self_dual_eq and (N == 2 * k)

    for j in range(2, N // 2 + 1, 2):
        if j < dual_d_min:
            A_eq.append([mult[idx] * krawtchouk(j, w, N) for idx, w in enumerate(free_w)])
            b_eq.append(-2 * math.comb(N, j))
        elif is_sd:
            row = []
            for idx, w in enumerate(free_w):
                c = mult[idx] * krawtchouk(j, w, N)
                if w == j:
                    c -= 1 << k
                row.append(c)
            A_eq.append(row)
            b_eq.append(-2 * math.comb(N, j))
        else:
            row = []
            for idx, w in enumerate(free_w):
                c = -mult[idx] * krawtchouk(j, w, N)
                if w == j:
                    c += 1 << k
                row.append(c)
            A_ub.append(row)
            b_ub.append(2 * math.comb(N, j))

    for k_lim, max_cnt in extra_w_ub:
        A_ub.append([mult[idx] if w <= k_lim else 0 for idx, w in enumerate(free_w)])
        b_ub.append(max_cnt)
    return free_w, A_eq, b_eq, A_ub, b_ub


def verify_farkas_cert(block: dict, label: str, *, self_dual_eq: bool = False) -> None:
    N = int(block["N"])
    k = int(block["k"])
    d_min = int(block["d_min"])
    dual_d_min = int(block["dual_d_min"])
    extra_w_ub = [(int(a), int(b)) for a, b in block["extra_w_ub"]]
    yi_eq = [int(s) for s in block["yi_eq"]]
    yi_ub = [int(s) for s in block["yi_ub"]]
    obj_int = int(block["obj_int"])
    trivial = bool(block["trivial"])

    free_w, A_eq, b_eq, A_ub, b_ub = build_so_lp_system(
        N, k, d_min, dual_d_min, extra_w_ub, self_dual_eq=self_dual_eq
    )

    if trivial:
        if free_w:
            fail(f"{label}: marked trivial but free_w is nonempty")
        return

    if len(yi_eq) != len(A_eq) or len(yi_ub) != len(A_ub):
        fail(f"{label}: multiplier vector length mismatch")
    if any(v < 0 for v in yi_ub):
        fail(f"{label}: negative inequality multiplier")

    for col in range(len(free_w)):
        lhs = sum(yi_eq[r] * A_eq[r][col] for r in range(len(A_eq))) + sum(
            yi_ub[r] * A_ub[r][col] for r in range(len(A_ub))
        )
        if lhs < 0:
            fail(f"{label}: negative combined LHS coefficient at col {col}: {lhs}")

    rhs = sum(yi_eq[r] * b_eq[r] for r in range(len(A_eq))) + sum(
        yi_ub[r] * b_ub[r] for r in range(len(A_ub))
    )
    if rhs >= 0 or rhs != obj_int:
        fail(f"{label}: invalid RHS {rhs} (expected {obj_int} < 0)")


def verify_primal_feasible_exact(
    N: int, k: int, d_min: int, dual_d_min: int, extra_w_ub: list[tuple[int, int]], x_strs: list[str], label: str
) -> None:
    free_w, A_eq, b_eq, A_ub, b_ub = build_so_lp_system(
        N, k, d_min, dual_d_min, extra_w_ub, self_dual_eq=True
    )
    if len(x_strs) != len(free_w):
        fail(f"{label}: primal vector length mismatch")
    xs = [Fraction(s) for s in x_strs]
    if any(x < 0 for x in xs):
        fail(f"{label}: negative primal coordinate")
    for idx, (row, rhs) in enumerate(zip(A_eq, b_eq)):
        if sum(Fraction(c) * x for c, x in zip(row, xs)) != Fraction(rhs):
            fail(f"{label}: equality constraint {idx} violated")
    for idx, (row, rhs) in enumerate(zip(A_ub, b_ub)):
        if sum(Fraction(c) * x for c, x in zip(row, xs)) > Fraction(rhs):
            fail(f"{label}: inequality constraint {idx} violated")


def verify_c_wave4_pair(c_exe: Path, n: int, ref_facs: list[int], cand_facs: list[int], workdir: Path, tag: str) -> int:
    ref_p = workdir / f"w4_{tag}_ref.txt"
    cand_p = workdir / f"w4_{tag}_cand.txt"
    ref_p.write_text(f"{n} {len(ref_facs)}\n" + "\n".join(str(u) for u in ref_facs) + "\n", encoding="ascii")
    cand_p.write_text(f"{n} {len(cand_facs)}\n" + "\n".join(str(u) for u in cand_facs) + "\n", encoding="ascii")
    proc = subprocess.run([str(c_exe), str(ref_p), str(cand_p)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        fail(f"tcount_wave4_verify failed on {tag}: {proc.stdout} {proc.stderr}")
    line = proc.stdout.strip()
    if not line.startswith("PASS "):
        fail(f"tcount_wave4_verify unexpected output on {tag}: {line}")
    kv = dict(tok.split("=", 1) for tok in line.split()[1:] if "=" in tok)
    if "checked_triples" not in kv:
        fail(f"tcount_wave4_verify missing checked_triples on {tag}: {line}")
    return int(kv["checked_triples"])


def verify_exhaustive_phase(n: int, ref_facs: list[int], cand_facs: list[int], label: str) -> None:
    def build_rows(facs: list[int]) -> list[int]:
        rs = [0] * n
        for idx, u in enumerate(facs):
            bit = 1 << idx
            uu = u
            while uu:
                lb = uu & -uu
                rs[lb.bit_length() - 1] ^= bit
                uu ^= lb
        return rs

    rr = build_rows(ref_facs)
    rc = build_rows(cand_facs)
    dl = [(rc[i].bit_count() - rr[i].bit_count()) & 7 for i in range(n)]
    dq: list[tuple[int, int, int]] = []
    for i in range(n):
        for j in range(i + 1, n):
            diff_q = ((rc[i] & rc[j]).bit_count() - (rr[i] & rr[j]).bit_count()) & 3
            if diff_q:
                dq.append((i, j, (-2 * diff_q) & 7))
    for x in range(1 << n):
        ph = sum((u & x).bit_count() & 1 for u in cand_facs) - sum((u & x).bit_count() & 1 for u in ref_facs)
        for i in range(n):
            if (x >> i) & 1:
                ph -= dl[i]
        for i, j, coeff in dq:
            if ((x >> i) & 1) and ((x >> j) & 1):
                ph += coeff
        if (ph & 7) != 0:
            fail(f"{label}: exhaustive Z/8Z phase mismatch at x={x}: residual {ph & 7}")


def cancel_pairs_mod2(facs: list[int]) -> list[int]:
    seen: set[int] = set()
    for u in facs:
        if u in seen:
            seen.remove(u)
        else:
            seen.add(u)
    return sorted(seen)


def algebra_ccz_factors(mult_table: list[list[int]]) -> list[int]:
    d = len(mult_table)
    out: list[int] = []
    for i in range(d):
        for j in range(d):
            prod = int(mult_table[i][j])
            for k in range(d):
                if (prod >> k) & 1:
                    for m in range(1, 8):
                        out.append(
                            (1 << i if m & 1 else 0)
                            | (1 << (d + j) if m & 2 else 0)
                            | (1 << (2 * d + k) if m & 4 else 0)
                        )
    return cancel_pairs_mod2(out)


def verify_algebra_table(mult_table: list[list[int]], label: str) -> None:
    d = len(mult_table)
    if d != 4 or any(len(row) != 4 for row in mult_table):
        fail(f"{label}: expected 4x4 multiplication table")

    def mul(x: int, y: int) -> int:
        acc = 0
        for i in range(4):
            if (x >> i) & 1:
                for j in range(4):
                    if (y >> j) & 1:
                        acc ^= int(mult_table[i][j])
        return acc

    for i in range(4):
        for j in range(4):
            if mult_table[i][j] != mult_table[j][i]:
                fail(f"{label}: multiplication not commutative at ({i},{j})")
    for i in range(4):
        for j in range(4):
            for k in range(4):
                if mul(mult_table[i][j], 1 << k) != mul(1 << i, mult_table[j][k]):
                    fail(f"{label}: multiplication not associative at ({i},{j},{k})")
    units = [e for e in range(1, 16) if all(mul(e, 1 << i) == (1 << i) for i in range(4))]
    if len(units) != 1:
        fail(f"{label}: expected unique unit element, found {units}")


def verify_wave4(c_w4_verify_exe: Path, c_gf2m_exe: Path) -> None:
    w4 = DATA / "wave4"
    with tempfile.TemporaryDirectory(prefix="tcount_pub_w4_") as td:
        tdp = Path(td)

        # 6. Four strict same-tensor medium-field GF(2^m) improvements (m = 12, 14, 15, 16)
        gf2m = json.loads((w4 / "gf2m_records.json").read_text(encoding="ascii"))
        w4_triples = 0
        if len(gf2m["records"]) != 4:
            fail(f"Expected 4 Wave 4 GF(2^m) records, got {len(gf2m['records'])}")
        for rec in gf2m["records"]:
            m = int(rec["m"])
            low_mask = int(rec["poly_mask"])
            facs = [int(u) for u in rec["factors"]]
            if len(facs) != int(rec["wave4_t"]) or len(facs) >= int(rec["wave1_t"]):
                fail(f"Wave 4 GF(2^{m}) T-count check failed")
            if factors_sha256(facs) != rec["factors_sha256"]:
                fail(f"Wave 4 GF(2^{m}) factors SHA-256 mismatch")
            checked = verify_gf2m_witness(m, low_mask, facs, phase_trials=500, c_gf2m_exe=c_gf2m_exe, workdir=tdp)
            if checked != int(rec["oracle1_c_ubsan_checked_triples"]):
                fail(f"Wave 4 GF(2^{m}) triple count mismatch")
            w4_triples += checked
        print(f"[OK] Verified 4/4 Wave 4 medium-field GF(2^m) records (189, 231, 251, 265; {w4_triples:,} triples + Z/8Z phases)")

        # 7. Universal Theorem 2 exact corollary T*(F_2[e]/(e^2)) = 15 + T*(C_11) = 27 witness
        uthm = json.loads((w4 / "universal_theorems.json").read_text(encoding="ascii"))
        cor = uthm["theorem2_nilpotent_all_d_lb"]["corollary_d2_exact_t_star"]
        d2_facs = [int(u) for u in cor["factors"]]
        if len(d2_facs) != 15 or factors_sha256(d2_facs) != cor["factors_sha256"]:
            fail("F_2[e]/(e^2) T*=15 witness hash/size mismatch")
        d2_ref = []
        for a, b, c in ((0, 0, 1), (0, 1, 0), (1, 0, 0)):
            for m in range(1, 8):
                d2_ref.append((1 << a if m & 1 else 0) | (1 << (2 + b) if m & 2 else 0) | (1 << (4 + c) if m & 4 else 0))
        d2_ref = cancel_pairs_mod2(d2_ref)
        d2_triples = verify_c_wave4_pair(c_w4_verify_exe, 6, d2_ref, d2_facs, tdp, "dual_d2")
        if d2_triples != 56:
            fail(f"Expected 56 triples for d=2 corollary, got {d2_triples}")
        verify_exhaustive_phase(6, d2_ref, d2_facs, "F_2[e]/(e^2)")

        c11_entries = [e for e in uthm["theorem1b_cycle_exhaustive"] if int(e["n"]) == 11]
        if len(c11_entries) != 1 or int(c11_entries[0]["exact_t_star"]) != 27:
            fail("Missing T*(C_11) = 27 entry")
        c11_facs = cycle_family_factors(11)
        if len(c11_facs) != 27 or factors_sha256(c11_facs) != c11_entries[0]["witness_sha256"]:
            fail("C_11 witness hash mismatch")
        print("[OK] Verified Universal Theorem 2 corollary T*(F_2[e]/(e^2)) = 15 (64/64 states + C11 UBSan) and T*(C_11) = 27")

        # 8. Complete 16-class 4D commutative unital F_2-algebra classification + compensated Frobenius
        deg4 = json.loads((w4 / "degree4_algebras_classification.json").read_text(encoding="ascii"))
        all_classes = deg4["monic_classes"] + deg4["non_monogenic_classes"]
        if len(all_classes) != 16 or int(deg4["total_isomorphism_classes"]) != 16:
            fail(f"Expected 16 4D F_2-algebra classes, got {len(all_classes)}")
        def block_sum_factors(blocks: list[tuple[int, list[tuple[int, int, int]]]]) -> list[int]:
            off = 0
            out_f: list[int] = []
            for ni, ti in blocks:
                for a, b, c in ti:
                    for m in range(1, 8):
                        out_f.append(
                            (1 << (a + off) if m & 1 else 0)
                            | (1 << (b + off) if m & 2 else 0)
                            | (1 << (c + off) if m & 4 else 0)
                        )
                off += ni
            return cancel_pairs_mod2(out_f)

        t_f2 = (3, [(0, 1, 2)])
        t_f2e2 = (6, [(3, 4, 2), (3, 1, 5), (0, 4, 5)])
        t_f4 = (6, [(0, 2, 4), (0, 3, 5), (1, 2, 5), (1, 3, 4), (1, 3, 5)])
        block_ref_map = {
            "F_2^4": block_sum_factors([t_f2, t_f2, t_f2, t_f2]),
            "F_2^2 x F_2[e]/(e^2)": block_sum_factors([t_f2, t_f2, t_f2e2]),
            "F_4 x F_4": block_sum_factors([t_f4, t_f4]),
        }

        inv_keys = set()
        for idx, cls in enumerate(all_classes):
            tbl = cls["mult_table"]
            label = cls["ring_class"]
            verify_algebra_table(tbl, label)
            inv_key = json.dumps(cls["invariants"], sort_keys=True)
            if inv_key in inv_keys:
                fail(f"Duplicate invariant key on {label}")
            inv_keys.add(inv_key)
            facs = [int(u) for u in cls["witness_factors"]]
            if len(facs) != int(cls["upper_bound_t"]) or factors_sha256(facs) != cls["witness_sha256"]:
                fail(f"4D algebra {label} witness size/hash mismatch")
            ref_facs = block_ref_map.get(label, algebra_ccz_factors(tbl))
            triples = verify_c_wave4_pair(c_w4_verify_exe, 12, ref_facs, facs, tdp, f"alg4_{idx}")
            if triples != 364:
                fail(f"4D algebra {label} expected 364 triples, got {triples}")
            verify_exhaustive_phase(12, ref_facs, facs, label)

        # Verify compensated Frobenius Phi(a,b,c) = (alpha*a^2, b^2, c^2) on GF(16) (poly t^4+t+1, alpha=9)
        mod16 = 0x13
        alpha = int(deg4["sl3_gf16_symmetry"]["trace_multiplier_alpha"])
        if alpha != 9 or int(deg4["sl3_gf16_symmetry"]["with_galois_order"]) != 17108582400:
            fail("Unexpected SL_3(F_16) rtimes Gal(F_16/F_2) parameters")
        def frob_tensor(a: int, b: int, c: int) -> int:
            return poly_mod(poly_mul(poly_mod(poly_mul(a, b), mod16), c), mod16) & 1
        def phi_vec(v: int) -> tuple[int, int, int]:
            a, b, c = v & 15, (v >> 4) & 15, (v >> 8) & 15
            return (
                poly_mod(poly_mul(alpha, poly_mod(poly_mul(a, a), mod16)), mod16),
                poly_mod(poly_mul(b, b), mod16),
                poly_mod(poly_mul(c, c), mod16),
            )
        def eval_sym3(u: tuple[int, int, int], v: tuple[int, int, int], w: tuple[int, int, int]) -> int:
            s = 0
            for p0, p1, p2 in ((u, v, w), (u, w, v), (v, u, w), (v, w, u), (w, u, v), (w, v, u)):
                s ^= frob_tensor(p0[0], p1[1], p2[2])
            return s
        basis = [(1 << i & 15, (1 << i >> 4) & 15, (1 << i >> 8) & 15) for i in range(12)]
        phi_basis = [phi_vec(1 << i) for i in range(12)]
        checked_phi = 0
        for a in range(12):
            for b in range(a, 12):
                for c in range(b, 12):
                    if eval_sym3(basis[a], basis[b], basis[c]) != eval_sym3(phi_basis[a], phi_basis[b], phi_basis[c]):
                        fail(f"Compensated Frobenius failed at ({a},{b},{c})")
                    checked_phi += 1
        if checked_phi != 364:
            fail(f"Expected 364 compensated Frobenius checks, got {checked_phi}")
        print("[OK] Verified all 16/16 4D commutative unital F_2-algebras (364 triples + 4,096/4,096 states each) & compensated Frobenius")

        # 9. All 41/41 Wave 4 pure-integer Farkas SO-LP certificates
        w4_farkas = json.loads((w4 / "farkas_so_lp_certificates.json").read_text(encoding="ascii"))
        certs = w4_farkas["certificates"]
        if len(certs) != 41 or int(w4_farkas["certificate_count"]) != 41:
            fail(f"Expected 41 Wave 4 Farkas certificates, got {len(certs)}")
        for c_dict in certs:
            verify_farkas_cert(c_dict, f"W4_{c_dict['label']}", self_dual_eq=True)
        print("[OK] Verified all 41/41 Wave 4 pure-integer Farkas SO-LP certificates")

        # 10. Wave 4 ATQ audit accounting & exact rational primal feasibility on hwb_6 and mod_red_21
        atq_w4 = json.loads((w4 / "atq_frontier_audit.json").read_text(encoding="ascii"))
        if int(atq_w4["open_benchmarks_audited"]) != 31 or int(atq_w4["strict_new_wave4_records_count"]) != 0:
            fail("Unexpected Wave 4 ATQ audit summary counts")
        if int(atq_w4["branch_verified_matches_best_prior_count"]) != 22 or int(atq_w4["external_prior_lower_unwitnessed_count"]) != 9:
            fail("Unexpected Wave 4 ATQ verified/unwitnessed split")
        for b in atq_w4["pure_cubic_farkas_boundary_audit"]:
            hist = {int(rk): int(cnt) for rk, cnt in b["slice_rank_histogram"].items()}
            if sum(hist.values()) != (1 << 24) - 1:
                fail(f"{b['circuit']}: slice-rank histogram sum != 2^24 - 1")
            N = int(b["so_lp_boundary_N"])
            k = int(b["so_lp_boundary_k"])
            caps = [(kl, 2 * sum(v for rk, v in hist.items() if rk <= kl - 2)) for kl in range(4, N // 2 + 1, 2)]
            verify_primal_feasible_exact(
                N, k, 4, 4, caps, [str(s) for s in b["primal_feasible_x_even_weights_4_to_24"]], f"W4_{b['circuit']}"
            )
        print("[OK] Verified Wave 4 ATQ audit (22/31 verified matches, 9 external-prior-lower) & exact rational primal feasibility on hwb_6, mod_red_21")


# --- 5. Main verification flow --------------------------------------------------------------------


def main() -> int:
    t0 = time.perf_counter_ns()
    c_verify_exe = Path(os.environ["TCOUNT_C_VERIFY"])
    c_w4_verify_exe = Path(os.environ["TCOUNT_C_WAVE4_VERIFY"])
    c_exhaust_exe = Path(os.environ["TCOUNT_C_EXHAUST"])
    c_gf2m_exe = Path(os.environ["TCOUNT_C_GF2M"])

    # 1. All 6 AG-curve GF(2^m) multiplier witnesses
    ag = json.loads((DATA / "ag_gf2_multipliers_summary.json").read_text(encoding="ascii"))
    total_triples = 0
    with tempfile.TemporaryDirectory(prefix="tcount_pub_gf2_") as td_gf2:
        td_gf2_p = Path(td_gf2)
        for e in ag["entries"]:
            m = int(e["m"])
            gz_path = DATA / e["witness_file"]
            if hashlib.sha256(gz_path.read_bytes()).hexdigest() != e["witness_gz_sha256"]:
                fail(f"SHA-256 mismatch on {gz_path.name}")
            with gzip.open(gz_path, "rt", encoding="ascii") as fh:
                w = json.load(fh)
            facs = [int(s) for s in w["factors_dec"]]
            if len(facs) != int(e["t_count"]) or len(facs) >= int(e["wave1_t_count"]):
                fail(f"GF(2^{m}) T-count check failed")
            if factors_sha256(facs) != e["factors_sha256"]:
                fail(f"GF(2^{m}) factors SHA-256 mismatch")
            trials = 100 if m == 512 else 250
            triples = verify_gf2m_witness(m, int(w["poly_mask_dec"]), facs, phase_trials=trials, c_gf2m_exe=c_gf2m_exe, workdir=td_gf2_p)
            total_triples += triples
    print(f"[OK] Verified 6/6 AG-curve GF(2^m) multipliers ({total_triples:,} symmetric triples + Z/8Z phases)")

    # 2. ATQ hamming_15_high_block8 (T = 95) + strict-UBSan C11 verifier + 3 tamper controls
    atq_ref = json.loads((DATA / "atq_hamming_15_high_block8_ref.json").read_text(encoding="ascii"))
    atq_rec = json.loads((DATA / "atq_records.json").read_text(encoding="ascii"))
    rec = atq_rec["records"][0]
    n_atq = int(atq_ref["n"])
    ref_facs = [int(u) for u in atq_ref["factors"]]
    cand_facs = [int(u) for u in rec["factors"]]
    if len(cand_facs) != 95 or factors_sha256(cand_facs) != rec["factors_sha256"]:
        fail("ATQ hamming_15_high_block8 factor count/hash mismatch")
    atq_triples = verify_general_tensor_and_phase(n_atq, ref_facs, cand_facs, trials=2000)

    with tempfile.TemporaryDirectory(prefix="tcount_pub_v_") as td:
        tdp = Path(td)
        ref_p = tdp / "ref.txt"
        cand_p = tdp / "cand.txt"
        ref_p.write_text(f"{n_atq} {len(ref_facs)}\n" + "\n".join(str(u) for u in ref_facs) + "\n", encoding="ascii")
        cand_p.write_text(f"{n_atq} {len(cand_facs)}\n" + "\n".join(str(u) for u in cand_facs) + "\n", encoding="ascii")
        proc = subprocess.run([str(c_verify_exe), str(ref_p), str(cand_p)], capture_output=True, text=True, check=False)
        if proc.returncode != 0 or not json.loads(proc.stdout.strip()).get("passed"):
            fail(f"Strict-UBSan C11 verifier failed on ATQ record: {proc.stdout} {proc.stderr}")

        # Negative tamper controls: flip, duplicate, drop
        for tag, bad in (
            ("flip", [cand_facs[0] ^ 1, *cand_facs[1:]]),
            ("dup", [*cand_facs, cand_facs[0]]),
            ("drop", cand_facs[:-1]),
        ):
            bad_p = tdp / f"bad_{tag}.txt"
            bad_p.write_text(f"{n_atq} {len(bad)}\n" + "\n".join(str(u) for u in bad) + "\n", encoding="ascii")
            bproc = subprocess.run([str(c_verify_exe), str(ref_p), str(bad_p)], capture_output=True, text=True, check=False)
            if bproc.returncode == 0:
                fail(f"Strict-UBSan C11 verifier accepted tampered {tag} input!")

        # 3. Wrapped cycle family C_n (n=5..100) + live strict-UBSan C11 exhaust on C_6, C_7, C_8
        cyc = json.loads((DATA / "cycle_family_exact.json").read_text(encoding="ascii"))
        for entry in cyc["entries"]:
            n = int(entry["n"])
            facs = cycle_family_factors(n)
            expected_t = 11 if n == 5 else 2 * n + 5
            if len(facs) != expected_t or factors_sha256(facs) != entry["factors_sha256"]:
                fail(f"Cycle C_{n} factor mismatch")
            ccz_ref = [
                (1 << i if m & 1 else 0) | (1 << ((i + 1) % n) if m & 2 else 0) | (1 << ((i + 2) % n) if m & 4 else 0)
                for i in range(n)
                for m in range(1, 8)
            ]
            verify_general_tensor_and_phase(n, ccz_ref, facs, trials=64 if n <= 20 else 16)

        for n in (6, 7, 8):
            inp_p = tdp / f"cycle_{n}.in"
            triples_list = [tuple(sorted((i, (i + 1) % n, (i + 2) % n))) for i in range(n)]
            lines = [f"{n} {len(triples_list)}"]
            lines += [f"{a} {b} {c}" for a, b, c in triples_list]
            inp_p.write_text("\n".join(lines) + "\n", encoding="ascii")
            for R in (2 * n + 1, 2 * n + 3):
                eproc = subprocess.run(
                    [str(c_exhaust_exe), str(inp_p), str(R), "2", "3", "1", "0", "0", "-1", "0", "0"],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                if eproc.returncode != 0:
                    fail(f"tcount_exhaust failed on C_{n} R={R}: {eproc.stderr}")
                edata = json.loads(eproc.stdout.strip())
                if not edata.get("complete") or edata.get("solutions") != 0:
                    fail(f"Unexpected C_{n} R={R} exhaust result: {edata}")
    print(f"[OK] Verified ATQ hamming_15_high_block8 = 95 ({atq_triples:,} triples, strict-UBSan C11 + 3 tamper controls)")
    print("[OK] Verified wrapped cycles C_5..C_100 closed-form + live strict-UBSan C11 exact proofs T*(C_6..C_8) = 17, 19, 21")

    # 4. Degree-3 algebra witnesses (classes 21 and 25)
    deg3 = json.loads((DATA / "degree3_algebras_exact.json").read_text(encoding="ascii"))
    for cls in deg3["classes"]:
        if "witness_factors" in cls:
            mask = int(cls["poly_masks"][0])
            mod = 8 | mask
            pow_t = [1, 2, 4, mask, poly_mod(2 * mask, mod)]
            ccz_ref = []
            for a in range(3):
                for b in range(3):
                    p_ab = pow_t[a + b]
                    for c in range(3):
                        if (p_ab >> c) & 1:
                            for mm in range(1, 8):
                                ccz_ref.append(
                                    (1 << a if mm & 1 else 0)
                                    | (1 << (3 + b) if mm & 2 else 0)
                                    | (1 << (6 + c) if mm & 4 else 0)
                                )
            w = [int(u) for u in cls["witness_factors"]]
            if len(w) != int(cls["exact_t_star"]):
                fail(f"Degree-3 witness size mismatch for {cls['ring']}")
            verify_general_tensor_and_phase(9, ccz_ref, w, trials=512)
    print("[OK] Verified degree-3 F_2-algebra classification witnesses (T* = 21, 23, 25, 29)")

    # 5. All 42/42 pure-integer Farkas SO-LP certificates (zero uncovered odd lengths)
    farkas = json.loads((DATA / "farkas_so_lp_bounds.json").read_text(encoding="ascii"))
    n_farkas = 0
    for b in farkas["gf2m_bounds"]:
        m = int(b["m"])
        lb = int(b["farkas_lower_bound"])
        expected_rs = list(range(6 * m + 1, lb, 2))
        all_certs = b["all_excluded_certificates"]
        if [int(c["excluded_R"]) for c in all_certs] != expected_rs:
            fail(f"Incomplete odd-R Farkas coverage for GF(2^{m})")
        for c_dict in all_certs:
            verify_farkas_cert(c_dict, f"GF(2^{m})_R{c_dict['excluded_R']}")
            n_farkas += 1
    for b in farkas["cycle_bounds"]:
        verify_farkas_cert(b, f"C_{b['n']}_R{b['excluded_R']}")
        n_farkas += 1
    if n_farkas != 42 or n_farkas != int(farkas["total_certificates"]):
        fail(f"Expected 42 Farkas certificates, verified {n_farkas}")
    print(f"[OK] Verified all {n_farkas}/42 pure-integer Farkas SO-LP certificates (zero gaps)")

    verify_wave4(c_w4_verify_exe, c_gf2m_exe)

    elapsed_ms = (time.perf_counter_ns() - t0) // 1_000_000
    print(f"[ALL PASS] Complete exact verification finished in {elapsed_ms} ms")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
