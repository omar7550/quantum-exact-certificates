"""Comprehensive test suite for Wave 10 Track 20 (Weight-3 Gauge CSS Subsystem qLDPC Frontier).

Covers:
  - Small-code brute-force differential fuzzing of subsystem algebra and C11+UBSan Engine 1
    across all 4 exact distances (d_X^dressed, d_Z^dressed, d_X^bare, d_Z^bare)
  - /dev/full stdout write-error detection in Engine 1
  - Strict JSON parser rejections (duplicate keys, floats, NaN/Inf, CR, NUL, symlinks)
  - Complete nested recursive schema rejections on prior_art_pin.json, frontier.json,
    and crosscheck_exactB.json (including bool-for-int and missing/extra nested keys)
  - Adversarial tamper controls on isolated bundle copies
  - Source-staging SHA-256 & symlink rejection tests
  - Zero-float / zero-assert AST audit on all runtime Python scripts
  - Live end-to-end verify_all() and deterministic note renderer --check
"""

from __future__ import annotations

import ast
import copy
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts import render_weight3_subsystem_note as rend_mod
from scripts import weight3_subsystem_certify as cert_mod
from scripts import weight3_subsystem_lib as lib

DATA_DIR = ROOT / "data" / "weight3_subsystem_qldpc"


def _compile_engine1(out_dir: Path) -> Path:
    src = ROOT / "scripts" / "certify_weight3_subsystem_exact.c"
    staged = out_dir / "certify_weight3_subsystem_exact.c"
    staged.write_bytes(src.read_bytes())
    bin_path = out_dir / "engine1"
    proc = subprocess.run(
        ["gcc", *cert_mod.ENGINE1_COMPILE_FLAGS, "-o", str(bin_path), str(staged)],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, f"Engine 1 compile failed: {proc.stderr}"
    return bin_path


def _copy_bundle(tmp_path: Path) -> Path:
    dst = tmp_path / "bundle"
    shutil.copytree(DATA_DIR, dst)
    return dst


def _write_json_raw(path: Path, obj: Any) -> None:
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8", newline="\n")


def _rehash_exactb(bundle: Path) -> None:
    f_sha = lib.sha256_bytes((bundle / "frontier.json").read_bytes())
    xb = lib.load_strict_json(bundle / "crosscheck_exactB.json")
    xb["frontier_sha256"] = f_sha
    _write_json_raw(bundle / "crosscheck_exactB.json", xb)


def test_live_verify_all_and_renderer_check() -> None:
    res = cert_mod.verify_all()
    s = res["frontier"]["summary"]
    assert s["baseline_count"] == 8
    assert s["new_frontier_count"] == 12
    assert s["total_codes"] == 20
    assert s["max_new_w_g"] == 3
    assert s["engine1_total_sectors"] == 80
    assert s["exactb_total_runs"] == 160
    assert res["exactb"]["total_runs"] == 160
    assert rend_mod.main(["--check"]) == 0


def test_small_code_brute_force_differential_fuzzing(tmp_path: Path) -> None:
    """Differential test: C11+UBSan Engine 1 vs exhaustive brute force across all 4 subsystem distances."""
    bin_e1 = _compile_engine1(tmp_path)

    # Deterministic small subsystem codes: Bacon-Shor L=3, Bravyi STC L=2, Bravyi SSC L=2
    small_cases: list[tuple[str, dict[str, Any]]] = [
        ("bs3", lib.build_bacon_shor(3)),
        ("stc2", lib.build_bravyi_stc(2)),
        ("ssc2", lib.build_bravyi_planar_ssc(2)),
    ]

    # Plus randomized small weight-3 CSS subsystem codes (n = 12..15)
    rng = random.Random(20261208)
    found_rand = 0
    for trial in range(400):
        if found_rand >= 5:
            break
        n = rng.choice([12, 13, 14, 15])
        gx = []
        gz = []
        for _ in range(n):
            q3 = rng.sample(range(n), 3)
            gx.append((1 << q3[0]) | (1 << q3[1]) | (1 << q3[2]))
            q3z = rng.sample(range(n), 3)
            gz.append((1 << q3z[0]) | (1 << q3z[1]) | (1 << q3z[2]))
        sx = lib.gf2_intersect(gx, lib.gf2_nullspace(gz, n), n)
        sz = lib.gf2_intersect(gz, lib.gf2_nullspace(gx, n), n)
        if not sx or not sz:
            continue
        rgx, rsx, rsz = lib.gf2_rank(gx), lib.gf2_rank(sx), lib.gf2_rank(sz)
        g = rgx - rsx
        k = n - rgx - rsz
        if k < 1 or g < 1:
            continue
        small_cases.append(
            (
                f"rand_{trial}",
                {"n": n, "gx": gx, "gz": gz, "sx": sx, "sz": sz, "aut_gens": [], "hadamard_tau": None},
            )
        )
        found_rand += 1
    assert found_rand >= 3

    for name, b in small_cases:
        n = b["n"]
        info = lib.analyze_subsystem_code(b["gx"], b["gz"], b["sx"], b["sz"], n, b["aut_gens"], b["hadamard_tau"])
        assert info["w_g"] <= 3
        dx_dr_bf, _ = lib.brute_force_css_distance(b["gx"], b["sz"], n)
        dz_dr_bf, _ = lib.brute_force_css_distance(b["gz"], b["sx"], n)
        dx_br_bf, _ = lib.brute_force_css_distance(b["sx"], b["gz"], n)
        dz_br_bf, _ = lib.brute_force_css_distance(b["sz"], b["gx"], n)
        assert dx_dr_bf <= dx_br_bf
        assert dz_dr_bf <= dz_br_bf

        xfix_p = tmp_path / f"{name}_xfix.txt"
        zfix_p = tmp_path / f"{name}_zfix.txt"
        xfix_p.write_text(lib.format_engine1_input(b["gx"], b["sz"], n, b["aut_gens"]), encoding="utf-8")
        zfix_p.write_text(lib.format_engine1_input(b["sx"], b["gz"], n, b["aut_gens"]), encoding="utf-8")

        e1_xf = cert_mod.run_engine1_on_input(bin_e1, xfix_p, n, 2)
        e1_zf = cert_mod.run_engine1_on_input(bin_e1, zfix_p, n, 2)
        assert e1_xf["sector_X"]["exact_d"] == dx_dr_bf
        assert e1_xf["sector_Z"]["exact_d"] == dz_br_bf
        assert e1_zf["sector_Z"]["exact_d"] == dz_dr_bf
        assert e1_zf["sector_X"]["exact_d"] == dx_br_bf


def test_engine1_dev_full_fails_closed(tmp_path: Path) -> None:
    if not Path("/dev/full").exists():
        pytest.skip("/dev/full not available")
    bin_e1 = _compile_engine1(tmp_path)
    inp = DATA_DIR / "inputs" / "BS_L4_xfix.txt"
    with open("/dev/full", "wb") as devfull:
        proc = subprocess.run(
            [str(bin_e1), "--input", str(inp), "--maxw", "6", "--threads", "1", "--side", "both"],
            stdout=devfull,
            stderr=subprocess.PIPE,
        )
    assert proc.returncode != 0


def test_strict_json_and_symlink_rejections(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="duplicate JSON key"):
        lib.loads_strict_json('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="floating-point"):
        lib.loads_strict_json('{"a": 1.5}')
    with pytest.raises(ValueError, match="non-finite"):
        lib.loads_strict_json('{"a": NaN}')
    with pytest.raises(ValueError, match="non-finite"):
        lib.loads_strict_json('{"a": Infinity}')
    with pytest.raises(ValueError, match="CR or NUL"):
        lib.loads_strict_json('{"a": 1}\r\n')
    with pytest.raises(ValueError, match="CR or NUL"):
        lib.loads_strict_json('{"a": 1}\x00')

    real_f = tmp_path / "real.json"
    real_f.write_text('{"ok": 1}\n', encoding="utf-8")
    link_f = tmp_path / "link.json"
    link_f.symlink_to(real_f)
    with pytest.raises(ValueError, match="symlink"):
        lib.load_strict_json(link_f)

    assert not lib.strict_json_equal({"a": True}, {"a": 1})
    assert lib.strict_json_equal({"a": 1}, {"a": 1})


def test_complete_nested_schema_rejections(tmp_path: Path) -> None:
    # 1. prior_art_pin.json nested rejections (missing key, extra key, bool-for-int)
    prior_base = lib.load_strict_json(DATA_DIR / "prior_art_pin.json")

    p1 = copy.deepcopy(prior_base)
    del p1["papers"][0]["venue"]
    with pytest.raises(ValueError, match="key mismatch"):
        lib.validate_schema(p1, cert_mod.PRIOR_ART_SCHEMA, "prior")

    p2 = copy.deepcopy(prior_base)
    p2["papers"][0]["extra_field"] = "bad"
    with pytest.raises(ValueError, match="key mismatch"):
        lib.validate_schema(p2, cert_mod.PRIOR_ART_SCHEMA, "prior")

    p3 = copy.deepcopy(prior_base)
    p3["published_reference_codes"][0]["n"] = True
    with pytest.raises(ValueError, match="strict int"):
        lib.validate_schema(p3, cert_mod.PRIOR_ART_SCHEMA, "prior")

    p4 = copy.deepcopy(prior_base)
    del p4["published_reference_codes"][0]["note"]
    with pytest.raises(ValueError, match="key mismatch"):
        lib.validate_schema(p4, cert_mod.PRIOR_ART_SCHEMA, "prior")

    # 2. frontier.json nested rejections (bool-for-int & extra key)
    f_base = lib.load_strict_json(DATA_DIR / "frontier.json")
    f1 = copy.deepcopy(f_base)
    f1["codes"][0]["d_x_dressed"] = True
    with pytest.raises(ValueError, match="strict int"):
        lib.validate_schema(f1, cert_mod.FRONTIER_SCHEMA, "frontier")

    f2 = copy.deepcopy(f_base)
    f2["codes"][0]["engine1_xfix"]["sector_X"]["extra"] = 0
    with pytest.raises(ValueError, match="key mismatch"):
        lib.validate_schema(f2, cert_mod.FRONTIER_SCHEMA, "frontier")

    # 3. crosscheck_exactB.json nested rejections (bool-for-int & missing key)
    xb_base = lib.load_strict_json(DATA_DIR / "crosscheck_exactB.json")
    xb1 = copy.deepcopy(xb_base)
    xb1["codes"][0]["d_x_dressed_ub"]["W"] = True
    with pytest.raises(ValueError, match="strict int"):
        lib.validate_schema(xb1, cert_mod.EXACTB_SCHEMA, "exactb")

    xb2 = copy.deepcopy(xb_base)
    del xb2["codes"][0]["d_x_dressed_ub"]["conclusion"]
    with pytest.raises(ValueError, match="key mismatch"):
        lib.validate_schema(xb2, cert_mod.EXACTB_SCHEMA, "exactb")


def test_tamper_controls_on_isolated_bundle(tmp_path: Path) -> None:
    # Control 1: untouched copy passes
    b = _copy_bundle(tmp_path / "c0")
    cert_mod.verify_all(b)

    # Control 2: tamper dressed distance + rehash frontier_sha256 -> must fail
    b = _copy_bundle(tmp_path / "c1")
    fr = lib.load_strict_json(b / "frontier.json")
    fr["codes"][10]["d_x_dressed"] += 1
    _write_json_raw(b / "frontier.json", fr)
    _rehash_exactb(b)
    with pytest.raises(ValueError):
        cert_mod.verify_all(b)

    # Control 3: tamper witness coordinate -> must fail
    b = _copy_bundle(tmp_path / "c2")
    fr = lib.load_strict_json(b / "frontier.json")
    fr["codes"][10]["engine1_xfix"]["sector_X"]["witness"][0] ^= 1
    _write_json_raw(b / "frontier.json", fr)
    _rehash_exactb(b)
    with pytest.raises(ValueError):
        cert_mod.verify_all(b)

    # Control 4: tamper exactB threads to 2 -> must fail
    b = _copy_bundle(tmp_path / "c3")
    xb = lib.load_strict_json(b / "crosscheck_exactB.json")
    xb["codes"][10]["d_x_dressed_lb"]["threads"] = 2
    _write_json_raw(b / "crosscheck_exactB.json", xb)
    with pytest.raises(ValueError):
        cert_mod.verify_all(b)

    # Control 5: tamper exactB nodes to 0 on W >= 4 frontier run -> must fail
    b = _copy_bundle(tmp_path / "c4")
    xb = lib.load_strict_json(b / "crosscheck_exactB.json")
    rec = xb["codes"][10]["d_x_dressed_lb"]
    rec["nodes"] = 0
    rec["result_line"] = (
        f"RESULT side={rec['side']} W={rec['W']} searched={rec['searched']} found={rec['found']} "
        f"nodes=0 generated={rec['generated']} leaves={rec['leaves']} threads=1"
    )
    _write_json_raw(b / "crosscheck_exactB.json", xb)
    with pytest.raises(ValueError, match="positive int"):
        cert_mod.verify_all(b)

    # Control 6: tamper frontier_sha256 in crosscheck_exactB.json -> must fail
    b = _copy_bundle(tmp_path / "c5")
    xb = lib.load_strict_json(b / "crosscheck_exactB.json")
    xb["frontier_sha256"] = "0" * 64
    _write_json_raw(b / "crosscheck_exactB.json", xb)
    with pytest.raises(ValueError, match="frontier_sha256"):
        cert_mod.verify_all(b)

    # Control 6b (B1): deleting lower search levels [1..d-1] with matching total_nodes & rehashed frontier_sha256 -> must fail
    b = _copy_bundle(tmp_path / "c5b")
    fr = lib.load_strict_json(b / "frontier.json")
    sec_x = fr["codes"][10]["engine1_xfix"]["sector_X"]
    assert len(sec_x["levels"]) >= 2
    last_lv = sec_x["levels"][-1]
    sec_x["levels"] = [last_lv]
    sec_x["total_nodes"] = last_lv["nodes"]
    _write_json_raw(b / "frontier.json", fr)
    _rehash_exactb(b)
    with pytest.raises(ValueError, match="levels length"):
        cert_mod.verify_all(b)

    # Control 7: tamper raw .txt input bytes -> must fail
    b = _copy_bundle(tmp_path / "c6")
    inp = b / "inputs" / "W3SLP_Q8_72_xfix.txt"
    inp.write_text(inp.read_text(encoding="utf-8") + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="raw bytes"):
        cert_mod.verify_all(b)

    # Control 8: stray .txt file in inputs/ -> must fail
    b = _copy_bundle(tmp_path / "c7")
    (b / "inputs" / "stray.txt").write_text("1 1 1 0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="inputs directory mismatch"):
        cert_mod.verify_all(b)


def test_source_staging_rejects_bad_sha256_and_symlink(tmp_path: Path) -> None:
    bad_xb = tmp_path / "bad_exactB.c"
    bad_xb.write_text("int main(void){return 0;}\n", encoding="utf-8")
    stage = tmp_path / "stage"
    stage.mkdir()
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        cert_mod.stage_and_compile_engines(stage, bad_xb)

    link_xb = tmp_path / "link_exactB.c"
    link_xb.symlink_to(bad_xb)
    with pytest.raises(ValueError, match="symlink"):
        cert_mod.stage_and_compile_engines(stage, link_xb)


def test_zero_float_and_zero_assert_ast_in_runtime_scripts() -> None:
    runtime_files = [
        ROOT / "scripts" / "weight3_subsystem_lib.py",
        ROOT / "scripts" / "weight3_subsystem_certify.py",
        ROOT / "scripts" / "render_weight3_subsystem_note.py",
    ]
    for path in runtime_files:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            assert not isinstance(node, ast.Assert), f"ast.Assert forbidden in {path}"
            if isinstance(node, ast.Constant):
                assert not isinstance(node.value, (float, complex)), f"float literal forbidden in {path}"
            if isinstance(node, ast.Name):
                assert node.id not in {"float", "complex"}, f"float/complex call forbidden in {path}"
