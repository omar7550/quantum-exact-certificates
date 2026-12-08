"""Comprehensive verification, differential-fuzzing, tamper-control, and hygiene suite
for Wave 10 Track 16 (Minimum-Ancilla CSS Code Surgery on IBM Gross & BB qLDPC Codes).
"""

from __future__ import annotations

import ast
import copy
import json
import os
import random
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = ROOT / "scripts"
DATA_DIR = ROOT / "data" / "css_surgery_bb"
DOC_NOTE = ROOT / "docs" / "css_surgery_bb_note.md"

sys.path.insert(0, str(SCRIPTS_DIR))

import css_surgery_certify as cert_mod  # noqa: E402
import css_surgery_lib as lib  # noqa: E402
import render_css_surgery_note as note_mod  # noqa: E402

RUNTIME_PY_FILES = [
    SCRIPTS_DIR / "css_surgery_lib.py",
    SCRIPTS_DIR / "css_surgery_certify.py",
    SCRIPTS_DIR / "render_css_surgery_note.py",
]


def _brute_force_css_distance(n: int, chk_masks: list[int], own_masks: list[int]) -> int:
    """Exact exhaustive 2^n enumeration of minimum nontrivial logical weight (for n <= 15)."""
    own_piv = lib.gf2_echelon(own_masks)
    best = n + 1
    for mask in range(1, 1 << n):
        w = mask.bit_count()
        if w >= best:
            continue
        ok = True
        for cm in chk_masks:
            if ((mask & cm).bit_count() & 1) != 0:
                ok = False
                break
        if not ok:
            continue
        if not lib.gf2_in_span(mask, own_piv):
            best = w
    return best


def _compile_engine1(tmp_path: Path) -> Path:
    bin_path = tmp_path / "certify_css_surgery_exact"
    cmd = [
        "cc",
        "-std=c11",
        "-pedantic-errors",
        "-O3",
        "-Wall",
        "-Wextra",
        "-Werror",
        "-DNDEBUG",
        "-fsanitize=undefined",
        "-fno-sanitize-recover=all",
        "-pthread",
        "-o",
        str(bin_path),
        str(SCRIPTS_DIR / "certify_css_surgery_exact.c"),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    assert proc.returncode == 0, f"C11+UBSan compile failed:\n{proc.stderr}"
    return bin_path


def _copy_worktree_subset(tmp_path: Path) -> Path:
    """Copy minimal Track 16 tree into tmp_path for isolated fail-closed tamper tests."""
    wt = tmp_path / "wt"
    (wt / "scripts").mkdir(parents=True)
    for name in ("certify_css_surgery_exact.c", "css_surgery_lib.py", "css_surgery_certify.py"):
        shutil.copy2(SCRIPTS_DIR / name, wt / "scripts" / name)
    shutil.copytree(DATA_DIR, wt / "data" / "css_surgery_bb")
    return wt


def _rewrite_frontier_and_rehash_xb(wt: Path, frontier_doc: dict[str, Any]) -> None:
    f_path = wt / "data" / "css_surgery_bb" / "css_surgery_certified_frontier.json"
    xb_path = wt / "data" / "css_surgery_bb" / "crosscheck_exactB.json"
    lib.write_strict_json(f_path, frontier_doc)
    xb_doc = lib.read_strict_json(xb_path)
    xb_doc["frontier_sha256"] = lib.sha256_bytes(f_path.read_bytes())
    lib.write_strict_json(xb_path, xb_doc)


# ==================== 1. Live End-to-End Verification & Renderer ====================


def test_live_verify_all_and_cli() -> None:
    res = cert_mod.verify_all()
    assert len(res["base_entries"]) == 5
    assert len(res["surgery_entries"]) == 10
    assert res["exactb"]["total_runs"] == 60
    assert res["exactb"]["all_agree"] is True

    # Verify flagship IBM Gross single-logical n_anc == 3 and joint n_anc == 10
    by_id = {e["code_id"]: e for e in res["surgery_entries"]}
    for cid in (
        "gross_144_wy_unprimed_Z_nanc3",
        "gross_144_bravyi_primed_Z_nanc3",
        "gross_144_bravyi_primed_Z_nanc3_explicit_cycle",
        "gross_144_cross_Z_nanc3",
        "gross_144_bravyi_primed_X_nanc3",
    ):
        e = by_id[cid]
        assert e["n"] == 147 and e["k"] == 11 and e["exact_d_X"] == 12 and e["exact_d_Z"] == 12
        assert e["surgery"]["n_anc"] == 3
        assert e["deg_max"] <= 7

    jnt = by_id["gross_144_joint_ZuZp_nanc10"]
    assert jnt["n"] == 154 and jnt["k"] == 11 and jnt["exact_d_X"] == 12 and jnt["exact_d_Z"] == 12
    assert jnt["surgery"]["n_anc"] == 10 and jnt["surgery"]["total_ancilla"] == 16

    opt72 = by_id["bb_72_12_6_Z_nanc0"]
    assert opt72["n"] == 72 and opt72["k"] == 11 and opt72["exact_d_X"] == 6 and opt72["exact_d_Z"] == 6
    assert opt72["surgery"]["n_anc"] == 0 and opt72["surgery"]["total_ancilla"] == 1
    assert opt72["w_x"] == 6 and opt72["w_z"] == 6 and opt72["deg_max"] == 7
    assert opt72["surgery"]["analytic_n_anc_lower_bound"] == 0

    opt108 = by_id["bb_108_8_10_Z_nanc1"]
    assert opt108["n"] == 109 and opt108["k"] == 7 and opt108["exact_d_X"] == 10 and opt108["exact_d_Z"] == 10
    assert opt108["surgery"]["n_anc"] == 1
    assert opt108["surgery"]["analytic_n_anc_lower_bound"] == 1

    proc = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS_DIR / "css_surgery_certify.py"), "verify"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    assert "VERIFIED OK" in proc.stdout


def test_deterministic_note_renderer_and_tables() -> None:
    proc = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS_DIR / "render_css_surgery_note.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    if DOC_NOTE.exists():
        text = DOC_NOTE.read_text(encoding="ascii")
    else:
        assert note_mod._published_pdf_ok(), "Expected PDF-only publication artifact when markdown note is absent"
        text = note_mod.render_note(cert_mod.verify_all())
    assert "## Oracle Policy & Verification Architecture" in text
    assert "exactB.c" in text
    assert "certify_css_surgery_exact.c" in text

    # Verify every GFM table has uniform pipe column counts
    table_block: list[str] = []
    for ln in text.splitlines() + [""]:
        if ln.startswith("|"):
            table_block.append(ln)
        elif table_block:
            counts = {row.count("|") for row in table_block}
            assert len(counts) == 1, f"Inconsistent GFM table pipe counts in {table_block[0]!r}"
            table_block = []


# ==================== 2. Engine 1 C11+UBSan Determinism, /dev/full, & Differential Fuzzing ====================


def test_engine1_threads_determinism_and_dev_full(tmp_path: Path) -> None:
    bin_path = _compile_engine1(tmp_path)
    inp = DATA_DIR / "inputs" / "bb_72_12_6_Z_nanc0.txt"

    r1 = subprocess.run(
        [str(bin_path), "--input", str(inp), "--maxw", "8", "--threads", "1", "--sym-mode", "0", "--side", "both"],
        capture_output=True,
        text=True,
        check=False,
    )
    r2 = subprocess.run(
        [str(bin_path), "--input", str(inp), "--maxw", "8", "--threads", "2", "--sym-mode", "0", "--side", "both"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert r1.returncode == 0 and r2.returncode == 0
    j1 = lib.loads_strict_json(r1.stdout)
    j2 = lib.loads_strict_json(r2.stdout)
    for side in ("Z", "X"):
        assert j1[f"sector_{side}"]["exact_d"] == j2[f"sector_{side}"]["exact_d"] == 6
        assert j1[f"sector_{side}"]["proven_lb"] == j2[f"sector_{side}"]["proven_lb"] == 6
        for lv1, lv2 in zip(j1[f"sector_{side}"]["levels"][:-1], j2[f"sector_{side}"]["levels"][:-1]):
            assert lv1["nodes"] == lv2["nodes"]

    # /dev/full stdout write-error check
    dev_full = Path("/dev/full")
    if dev_full.exists():
        with dev_full.open("wb") as fh:
            rf = subprocess.run(
                [str(bin_path), "--input", str(inp), "--maxw", "8", "--threads", "1", "--sym-mode", "0", "--side", "Z"],
                stdout=fh,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
        assert rf.returncode != 0, "Engine 1 must fail cleanly when writing stdout to /dev/full"


def test_engine1_differential_fuzzing_vs_bruteforce(tmp_path: Path) -> None:
    bin_path = _compile_engine1(tmp_path)
    rng = random.Random(20261208)

    # Test 10 random small CSS codes (n=9..12) + Steane [[7,1,3]] + a small super-vertex surgery code
    steane_h = [[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]]
    cases: list[tuple[int, list[list[int]], list[list[int]]]] = [(7, steane_h, steane_h)]

    # Build a small [[12,2,2]]-like CSS code and random valid CSS codes
    while len(cases) < 11:
        n = rng.randint(8, 12)
        # Generate random H_X of 2..4 rows, then sample rows from ker(H_X) for H_Z
        mx = rng.randint(2, 4)
        hx_masks = []
        for _ in range(mx):
            m = rng.randrange(1, 1 << n)
            if m.bit_count() >= 2:
                hx_masks.append(m)
        if not hx_masks:
            continue
        ker = lib.gf2_nullspace(hx_masks, n)
        if len(ker) < 3:
            continue
        mz = rng.randint(2, min(4, len(ker) - 1))
        hz_masks = []
        for _ in range(mz):
            comb = 0
            for v in ker:
                if rng.random() < 0.5:
                    comb ^= v
            if comb.bit_count() >= 2:
                hz_masks.append(comb)
        if not hz_masks:
            continue
        rkx = len(lib.gf2_echelon(hx_masks))
        rkz = len(lib.gf2_echelon(hz_masks))
        if n - rkx - rkz <= 0:
            continue
        hx = [lib.mask_to_row(m) for m in hx_masks]
        hz = [lib.mask_to_row(m) for m in hz_masks]
        cases.append((n, hx, hz))

    for idx, (n, hx, hz) in enumerate(cases):
        code = lib.analyze_css_code(n, hx, hz, gens=[])
        bf_dz = _brute_force_css_distance(n, code["hx_masks"], code["hz_masks"])
        bf_dx = _brute_force_css_distance(n, code["hz_masks"], code["hx_masks"])

        inp = tmp_path / f"fuzz_{idx}.txt"
        inp.write_text(lib.format_certifier_input(code), encoding="ascii")
        proc = subprocess.run(
            [str(bin_path), "--input", str(inp), "--maxw", str(n), "--threads", "1", "--sym-mode", "0", "--side", "both"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, f"fuzz_{idx} failed: {proc.stderr}"
        out = lib.loads_strict_json(proc.stdout)
        assert out["sector_Z"]["exact_d"] == bf_dz
        assert out["sector_X"]["exact_d"] == bf_dx


# ==================== 3. Fail-Closed Tamper Controls ====================


def test_tamper_surgery_axioms_hx_hz_logical() -> None:
    base = lib.build_bb_code(6, 6, [[3, 0], [0, 1], [0, 2]], [[0, 3], [1, 0], [2, 0]])
    L = [0, 3, 4, 5, 19, 23]
    part = [[0], [3, 4, 5, 19, 23]]
    merged = lib.build_supervertex_surgery_code(base, "Z", L, part)
    ax = lib.verify_css_surgery_axioms(base, merged, "Z", L)
    assert ax["axioms_verified"] is True

    # Tamper 1: drop a qubit from one merged H_Z' row -> breaks CSS orthogonality
    bad1 = copy.deepcopy(merged)
    bad1["hz"][-1] = bad1["hz"][-1][:-1]
    with pytest.raises(ValueError, match="CSS orthogonality"):
        lib.verify_css_surgery_axioms(base, bad1, "Z", L)

    # Tamper 2: use a trivial stabilizer as target logical L
    with pytest.raises(ValueError, match="base stabilizer"):
        lib.verify_css_surgery_axioms(base, merged, "Z", base["hz"][0])

    # Tamper 3: use an anticommuting vector as target logical L
    with pytest.raises(ValueError, match="anticommutes"):
        lib.verify_css_surgery_axioms(base, merged, "Z", [0])

    # Tamper 4: measure a DIFFERENT genuine logical -> [L2 | 0] not in row(H_Z')
    L2 = sorted(base["gens"][0][q] for q in L)
    with pytest.raises(ValueError, match=r"\[L \| 0\] not in row"):
        lib.verify_css_surgery_axioms(base, merged, "Z", L2)

    # Tamper 5: add an extra code-only logical to H_Z' -> k' != k-1 (unintended logical collapse)
    bad5 = copy.deepcopy(merged)
    bad5["hz"].append(sorted(L2))
    bad5_analyzed = lib.analyze_css_code(bad5["n"], bad5["hx"], bad5["hz"], gens=[])
    with pytest.raises(ValueError, match="expected k'="):
        lib.verify_css_surgery_axioms(base, bad5_analyzed, "Z", L)


def test_tamper_certificates_and_exactb_and_sources(tmp_path: Path) -> None:
    # Control 1: tamper witness inside frontier JSON
    wt1 = _copy_worktree_subset(tmp_path / "t1")
    f1 = lib.read_strict_json(wt1 / "data" / "css_surgery_bb" / "css_surgery_certified_frontier.json")
    f1["entries"][0]["engine1"]["sector_Z"]["witness"][0] ^= 1
    _rewrite_frontier_and_rehash_xb(wt1, f1)
    with pytest.raises(ValueError):
        cert_mod.verify_all(base_dir=wt1)

    # Control 2: bool-as-int in exact_d / exactB W
    wt2 = _copy_worktree_subset(tmp_path / "t2")
    xb2_path = wt2 / "data" / "css_surgery_bb" / "crosscheck_exactB.json"
    xb2 = lib.read_strict_json(xb2_path)
    xb2["runs"][0]["W"] = True
    lib.write_strict_json(xb2_path, xb2)
    with pytest.raises(ValueError, match="strict int"):
        cert_mod.verify_all(base_dir=wt2)

    # Control 3: tamper exactB RESULT line with NODE-LIMIT (incomplete)
    wt3 = _copy_worktree_subset(tmp_path / "t3")
    xb3_path = wt3 / "data" / "css_surgery_bb" / "crosscheck_exactB.json"
    xb3 = lib.read_strict_json(xb3_path)
    xb3["runs"][0]["result"] += " NODE-LIMIT (incomplete)"
    lib.write_strict_json(xb3_path, xb3)
    with pytest.raises(ValueError, match="RESULT line malformed"):
        cert_mod.verify_all(base_dir=wt3)

    # Control 4: tamper prior_art_pin.json -> source SHA-256 binding must reject
    wt4 = _copy_worktree_subset(tmp_path / "t4")
    p4_path = wt4 / "data" / "css_surgery_bb" / "prior_art_pin.json"
    p4 = lib.read_strict_json(p4_path)
    p4["benchmarks"][0]["total_ancilla"] = 9999
    lib.write_strict_json(p4_path, p4)
    with pytest.raises(ValueError, match="canonical build_prior_art_pin"):
        cert_mod.verify_all(base_dir=wt4)

    # Control 4b: tamper prior_art_pin.json AND re-hash frontier + exactB -> canonical pin check still rejects
    f4 = lib.read_strict_json(wt4 / "data" / "css_surgery_bb" / "css_surgery_certified_frontier.json")
    f4["sources"]["prior_art_pin_sha256"] = lib.sha256_bytes(p4_path.read_bytes())
    _rewrite_frontier_and_rehash_xb(wt4, f4)
    with pytest.raises(ValueError, match="canonical build_prior_art_pin"):
        cert_mod.verify_all(base_dir=wt4)

    # Control 5: tamper canonical input .txt file (both extra newline and CRLF line endings)
    wt5 = _copy_worktree_subset(tmp_path / "t5")
    inp5 = wt5 / "data" / "css_surgery_bb" / "inputs" / "gross_144_bravyi_primed_Z_nanc3.txt"
    inp5.write_bytes(inp5.read_bytes().replace(b"\n", b"\r\n"))
    with pytest.raises(ValueError, match="canonical input file raw bytes mismatch"):
        cert_mod.verify_all(base_dir=wt5)

    # Control 5b: CRLF inside JSON must be rejected by read_strict_json
    wt5b = _copy_worktree_subset(tmp_path / "t5b")
    p5b = wt5b / "data" / "css_surgery_bb" / "prior_art_pin.json"
    p5b.write_bytes(p5b.read_bytes().replace(b"\n", b"\r\n"))
    with pytest.raises(ValueError, match="CR or NUL"):
        cert_mod.verify_all(base_dir=wt5b)

    # Control 6: tamper exactB pinned commit/SHA-256
    wt6 = _copy_worktree_subset(tmp_path / "t6")
    xb6_path = wt6 / "data" / "css_surgery_bb" / "crosscheck_exactB.json"
    xb6 = lib.read_strict_json(xb6_path)
    xb6["program"]["commit"] = "0" * 40
    lib.write_strict_json(xb6_path, xb6)
    with pytest.raises(ValueError, match="exactB pinned program provenance mismatch"):
        cert_mod.verify_all(base_dir=wt6)

    # Control 7: tamper Engine 1 C11 source -> SHA-256 binding must reject
    wt7 = _copy_worktree_subset(tmp_path / "t7")
    c7 = wt7 / "scripts" / "certify_css_surgery_exact.c"
    c7.write_text(c7.read_text(encoding="ascii") + "\n/* tamper */\n", encoding="ascii")
    with pytest.raises(ValueError, match="frontier.sources"):
        cert_mod.verify_all(base_dir=wt7)

    # Control 8: bool-as-int inside nested surgery.axioms + rehashed frontier_sha256 -> strict_json_equal rejects
    wt8 = _copy_worktree_subset(tmp_path / "t8")
    f8 = lib.read_strict_json(wt8 / "data" / "css_surgery_bb" / "css_surgery_certified_frontier.json")
    f8["entries"][5]["surgery"]["axioms"]["n_anc"] = True
    _rewrite_frontier_and_rehash_xb(wt8, f8)
    with pytest.raises(ValueError, match="surgery metadata or axioms mismatch"):
        cert_mod.verify_all(base_dir=wt8)

    # Control 9: forged surgery.target_logical_name + rehashed frontier_sha256 -> rejects
    wt9 = _copy_worktree_subset(tmp_path / "t9")
    f9 = lib.read_strict_json(wt9 / "data" / "css_surgery_bb" / "css_surgery_certified_frontier.json")
    f9["entries"][5]["surgery"]["target_logical_name"] = "FORGED"
    _rewrite_frontier_and_rehash_xb(wt9, f9)
    with pytest.raises(ValueError, match="surgery metadata or axioms mismatch"):
        cert_mod.verify_all(base_dir=wt9)

    # Control 10: forged frontier.summary + rehashed frontier_sha256 -> rejects
    wt10 = _copy_worktree_subset(tmp_path / "t10")
    f10 = lib.read_strict_json(wt10 / "data" / "css_surgery_bb" / "css_surgery_certified_frontier.json")
    f10["summary"]["gross_single_logical_min_n_anc"] = 1
    _rewrite_frontier_and_rehash_xb(wt10, f10)
    with pytest.raises(ValueError, match="frontier.summary mismatch"):
        cert_mod.verify_all(base_dir=wt10)

    # Control 11: Engine 1 winning-level impossible tasks_done=999 with tasks=0 -> rejects
    wt11 = _copy_worktree_subset(tmp_path / "t11")
    f11 = lib.read_strict_json(wt11 / "data" / "css_surgery_bb" / "css_surgery_certified_frontier.json")
    f11["entries"][0]["engine1"]["sector_Z"]["levels"][-1]["tasks_done"] = 999
    _rewrite_frontier_and_rehash_xb(wt11, f11)
    with pytest.raises(ValueError, match="impossible tasks_done"):
        cert_mod.verify_all(base_dir=wt11)

    # Control 12: Engine 1 forged automorphism_orbits=1 -> rejects
    wt12 = _copy_worktree_subset(tmp_path / "t12")
    f12 = lib.read_strict_json(wt12 / "data" / "css_surgery_bb" / "css_surgery_certified_frontier.json")
    f12["entries"][0]["engine1"]["automorphism_orbits"] = 1
    _rewrite_frontier_and_rehash_xb(wt12, f12)
    with pytest.raises(ValueError, match="automorphism_orbits"):
        cert_mod.verify_all(base_dir=wt12)

    # Control 13: Engine 1 unexpected root field + sym_mode relabel -> rejects
    wt13 = _copy_worktree_subset(tmp_path / "t13")
    f13 = lib.read_strict_json(wt13 / "data" / "css_surgery_bb" / "css_surgery_certified_frontier.json")
    f13["entries"][0]["engine1"]["extra_field"] = 1
    _rewrite_frontier_and_rehash_xb(wt13, f13)
    with pytest.raises(ValueError, match="root key set mismatch"):
        cert_mod.verify_all(base_dir=wt13)

    # Control 14: exactB zero-work transcript (nodes=0, generated=0) -> rejects
    wt14 = _copy_worktree_subset(tmp_path / "t14")
    xb14_path = wt14 / "data" / "css_surgery_bb" / "crosscheck_exactB.json"
    xb14 = lib.read_strict_json(xb14_path)
    xb14["runs"][0]["result"] = "RESULT side=Z W=5 searched=4 found=none nodes=0 generated=0 leaves=0 threads=1"
    lib.write_strict_json(xb14_path, xb14)
    with pytest.raises(ValueError, match="positive search work"):
        cert_mod.verify_all(base_dir=wt14)

    # Control 15: exactB multithreaded transcript (threads=2) -> rejects
    wt15 = _copy_worktree_subset(tmp_path / "t15")
    xb15_path = wt15 / "data" / "css_surgery_bb" / "crosscheck_exactB.json"
    xb15 = lib.read_strict_json(xb15_path)
    xb15["runs"][0]["result"] = xb15["runs"][0]["result"].replace("threads=1", "threads=2")
    lib.write_strict_json(xb15_path, xb15)
    with pytest.raises(ValueError, match="single-threaded"):
        cert_mod.verify_all(base_dir=wt15)

    # Control 16: exactB trailing newline in RESULT and tampered WORD witness -> rejects
    wt16 = _copy_worktree_subset(tmp_path / "t16")
    xb16_path = wt16 / "data" / "css_surgery_bb" / "crosscheck_exactB.json"
    xb16 = lib.read_strict_json(xb16_path)
    xb16["runs"][0]["result"] += "\n"
    lib.write_strict_json(xb16_path, xb16)
    with pytest.raises(ValueError, match="RESULT line malformed"):
        cert_mod.verify_all(base_dir=wt16)

    wt17 = _copy_worktree_subset(tmp_path / "t17")
    xb17_path = wt17 / "data" / "css_surgery_bb" / "crosscheck_exactB.json"
    xb17 = lib.read_strict_json(xb17_path)
    xb17["runs"][1]["word"][0] ^= 1
    lib.write_strict_json(xb17_path, xb17)
    with pytest.raises(ValueError, match="witness"):
        cert_mod.verify_all(base_dir=wt17)


def test_strict_json_and_symlink_and_lower_bounds(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="duplicate JSON key"):
        lib.loads_strict_json('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="floating-point"):
        lib.loads_strict_json('{"a": 1.0}')
    with pytest.raises(ValueError, match="non-finite"):
        lib.loads_strict_json('{"a": NaN}')
    with pytest.raises(ValueError, match="CR or NUL"):
        lib.loads_strict_json('{"a": 1}\r\n')
    with pytest.raises(ValueError, match="strict int"):
        lib.require_strict_int(True, "flag")

    real_f = tmp_path / "real.json"
    real_f.write_text('{"x": 1}\n', encoding="ascii")
    sym_f = tmp_path / "link.json"
    os.symlink(real_f, sym_f)
    with pytest.raises(ValueError, match="symlink"):
        lib.read_strict_json(sym_f)

    # Analytic lower bounds (including edge case d=1, w=1 -> 0)
    assert lib.verify_weight_limited_ancilla_lower_bound(10, 6)["proven_n_anc_lower_bound"] == 1
    assert lib.verify_weight_limited_ancilla_lower_bound(12, 6)["proven_n_anc_lower_bound"] == 2
    assert lib.verify_weight_limited_ancilla_lower_bound(12, 7)["proven_n_anc_lower_bound"] == 1
    assert lib.verify_weight_limited_ancilla_lower_bound(6, 6)["proven_n_anc_lower_bound"] == 0
    assert lib.verify_weight_limited_ancilla_lower_bound(1, 1)["proven_n_anc_lower_bound"] == 0


# ==================== 4. Zero-Assert, Zero-Float, & Package Hygiene ====================


def test_zero_assert_and_zero_float_in_runtime_python() -> None:
    for path in RUNTIME_PY_FILES:
        tree = ast.parse(path.read_text(encoding="ascii"), filename=str(path))
        for node in ast.walk(tree):
            assert not isinstance(node, ast.Assert), f"ast.Assert found in {path}:{getattr(node, 'lineno', 0)}"
            if isinstance(node, ast.Constant):
                assert not isinstance(node.value, (float, complex)), f"float literal in {path}:{getattr(node, 'lineno', 0)}"
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                assert node.func.id != "float", f"float() call in {path}:{getattr(node, 'lineno', 0)}"


def test_zero_floats_in_all_committed_json() -> None:
    for jpath in sorted(DATA_DIR.glob("*.json")):
        lib.read_strict_json(jpath)


def test_certify_stages_verified_bytes_before_compile(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify cmd_certify hashes source bytes once and compiles private staged copies (no TOCTOU)."""
    fake_xb_bytes = b"/* synthetic pinned bytes */\nint main(void) { return 0; }\n"
    fake_xb_path = tmp_path / "mutable_exactB.c"
    fake_xb_path.write_bytes(fake_xb_bytes)
    fake_xb_sha = lib.sha256_bytes(fake_xb_bytes)

    compiled_sources: list[tuple[Path, bytes]] = []

    def fake_build() -> None:
        # Mutate the original path AFTER hashing (simulating a TOCTOU swap)
        fake_xb_path.write_bytes(b"int main(void) { return 77; }\n")

    def fake_compile_e1(src: Path, _out: Path) -> None:
        compiled_sources.append((src, src.read_bytes()))

    def fake_compile_xb(src: Path, _out: Path) -> None:
        compiled_sources.append((src, src.read_bytes()))
        raise RuntimeError("stop-after-compile-check")

    monkeypatch.setattr(lib, "EXACTB_EXPECTED_SHA256", fake_xb_sha)
    monkeypatch.setattr(cert_mod, "cmd_build", fake_build)
    monkeypatch.setattr(cert_mod, "_compile_engine1_from_source", fake_compile_e1)
    monkeypatch.setattr(cert_mod, "_compile_exactb_from_source", fake_compile_xb)

    with pytest.raises(RuntimeError, match="stop-after-compile-check"):
        cert_mod.cmd_certify(fake_xb_path, 1)

    assert len(compiled_sources) == 2
    e1_src_path, e1_compiled_bytes = compiled_sources[0]
    xb_src_path, xb_compiled_bytes = compiled_sources[1]
    assert e1_src_path != cert_mod.C_ENGINE1_SOURCE
    assert xb_src_path != fake_xb_path
    assert e1_compiled_bytes == cert_mod.C_ENGINE1_SOURCE.read_bytes()
    assert xb_compiled_bytes == fake_xb_bytes


def test_package_hygiene_no_host_paths_or_build_flags() -> None:
    forbidden_res = [
        re.compile(r"/home/[A-Za-z0-9_.-]+"),
        re.compile(r"/Users/[A-Za-z0-9_.-]+"),
        re.compile(r"/var/tmp"),
        re.compile(r"/tmp/"),
        re.compile(r"UndefinedBehavior"),
        re.compile(r"-fsanitize"),
    ]
    targets = ([DOC_NOTE] if DOC_NOTE.exists() else []) + sorted(DATA_DIR.glob("*.json")) + sorted((DATA_DIR / "inputs").glob("*.txt"))
    for path in targets:
        text = path.read_text(encoding="ascii")
        for pat in forbidden_res:
            assert pat.search(text) is None, f"hygiene leak {pat.pattern!r} found in {path}"
