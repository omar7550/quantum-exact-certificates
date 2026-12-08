"""Comprehensive exact verification, brute-force fuzzing, tamper-control, and hygiene test suite
for Wave 10 Track 21: Biased-Noise Clifford-Deformed Low-Weight (w <= 6) qLDPC Frontier.
"""

from __future__ import annotations

import ast
import copy
import json
import os
import re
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

from scripts import biased_noise_qldpc_certify as cert
from scripts import biased_noise_qldpc_lib as lib
from scripts import render_biased_noise_qldpc_note as renderer


@pytest.fixture(scope="module")
def compiled_engine1(tmp_path_factory: pytest.TempPathFactory) -> Path:
    tdir = tmp_path_factory.mktemp("engine1_bin")
    c_bytes = cert.C_ENGINE1_SOURCE.read_bytes()
    assert lib.sha256_bytes(c_bytes) == lib.ENGINE1_EXPECTED_SHA256
    staged = tdir.joinpath("certify_biased_noise_qldpc_exact.c")
    staged.write_bytes(c_bytes)
    out_bin = tdir.joinpath("engine1_test")
    cert._compile_engine1_from_source(staged, out_bin)
    return out_bin


def _copy_bundle(dst: Path) -> Path:
    shutil.copytree(cert.DATA_DIR, dst)
    return dst


# ==================== 1. End-to-End Bundle & Renderer Verification ====================


def test_committed_bundle_verifies_and_matches_headline_records() -> None:
    frontier = cert.verify_bundle()
    s = frontier["summary"]
    assert s["total_codes"] == 31
    assert s["baseline_count"] == 11
    assert s["ibm_hr_audit_count"] == 4
    assert s["ibm_pure_h_count"] == 2
    assert s["ibm_s3_frontier_count"] == 4
    assert s["new_frontier_count"] == 10
    assert s["new_w5_count"] == 5
    assert s["new_w6_count"] == 5
    assert s["all_tanner_connected"] is True
    assert s["all_pure_pauli_dim_conserved"] is True
    assert s["s3_frontier_mutually_nondominated_5tuple"] is True
    assert s["s3_frontier_nondominated_vs_baselines_5tuple"] is True
    assert s["exactb_total_runs"] == 168

    by_id = {c["code_id"]: c for c in frontier["codes"]}
    # Headline IBM Gross progression
    assert (by_id["IBM_144_Gross_CSS"]["exact_d_Z_bias"], by_id["IBM_144_Gross_CSS"]["exact_d_X_bias"], by_id["IBM_144_Gross_CSS"]["exact_d_Y_bias"]) == (12, 12, 12)
    assert (by_id["IBM_144_Gross_HR"]["exact_d_Z_bias"], by_id["IBM_144_Gross_HR"]["exact_d_X_bias"], by_id["IBM_144_Gross_HR"]["exact_d_Y_bias"]) == (12, 12, 12)
    assert (by_id["IBM_144_Gross_H_1x2"]["exact_d_Z_bias"], by_id["IBM_144_Gross_H_1x2"]["exact_d_X_bias"], by_id["IBM_144_Gross_H_1x2"]["exact_d_Y_bias"]) == (32, 32, 12)
    assert (by_id["IBM_144_Gross_S3_4x3"]["exact_d_Z_bias"], by_id["IBM_144_Gross_S3_4x3"]["exact_d_X_bias"], by_id["IBM_144_Gross_S3_4x3"]["exact_d_Y_bias"]) == (56, 52, 48)
    assert by_id["IBM_144_Gross_S3_4x3"]["v_inf_Z_str"] == "4.667"
    # Headline compact new codes
    assert (by_id["BT_W6_120_K8_D12"]["exact_d_pauli"], by_id["BT_W6_120_K8_D12"]["exact_d_Z_bias"]) == (12, 56)
    assert (by_id["BT_W5_84_K6_D6"]["exact_d_Z_bias"], by_id["BT_W5_84_K6_D6"]["exact_d_X_bias"], by_id["BT_W5_84_K6_D6"]["exact_d_Y_bias"]) == (40, 38, 36)


def test_deterministic_renderer_check_matches_note() -> None:
    proc = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(ROOT.joinpath("scripts", "render_biased_noise_qldpc_note.py")), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert "CHECK OK" in proc.stdout


# ==================== 2. Algebraic Theorems & Griesmer Bounds ====================


def test_pure_pauli_dimension_conservation_and_coset_invariance() -> None:
    # Steane [[7, 1, 3]] CSS code
    hx = lib.rows_to_masks([[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]], 7)
    hz = list(hx)
    rng = random.Random(2026)
    for _ in range(40):
        clif = [rng.choice(lib.CLIFFORD_NAMES) for _ in range(7)]
        sx, sz = lib.apply_local_clifford_to_css(hx, hz, 7, clif)
        lib.verify_stabilizer_commutation(sx, sz)
        for axis in ("Z", "X", "Y"):
            sec = lib.build_pure_pauli_sector(sx, sz, 7, 1, axis, [])
            assert sec["k_eff"] == 1
        # Coset invariance: swap I<->S, H<->SH, HSH<->HS leaves S_X (and d_Z^bias) identically unchanged!
        swap_map = {"I": "S", "S": "I", "H": "SH", "SH": "H", "HSH": "HS", "HS": "HSH"}
        clif2 = [swap_map[g] if rng.randrange(2) else g for g in clif]
        sx2, sz2 = lib.apply_local_clifford_to_css(hx, hz, 7, clif2)
        assert sx2 == sx
        sec_z1 = lib.build_pure_pauli_sector(sx, sz, 7, 1, "Z", [])
        sec_z2 = lib.build_pure_pauli_sector(sx2, sz2, 7, 1, "Z", [])
        e1 = lib.exact_enum_independent_py(sec_z1["hx_masks"], sec_z1["hz_masks"], 7)
        e2 = lib.exact_enum_independent_py(sec_z2["hx_masks"], sec_z2["hz_masks"], 7)
        assert e1["min_weight"] == e2["min_weight"]


def test_griesmer_upper_bound_known_values() -> None:
    assert lib.griesmer_upper_bound(12, 1) == 12
    assert lib.griesmer_upper_bound(30, 1) == 30
    assert lib.griesmer_upper_bound(120, 8) == 59
    assert lib.griesmer_upper_bound(144, 12) == 68


# ==================== 3. Brute-Force Fuzzing of All 3 Engine 1 Modes ====================


def test_engine1_css_and_enum_fuzz_vs_independent_bruteforce(compiled_engine1: Path, tmp_path: Path) -> None:
    # Steane [[7, 1, 3]] and Shor [[9, 1, 3]] CSS codes
    cases = [
        ("steane", 7, [[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]], [[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]], 3, 3),
        (
            "shor",
            9,
            [[0, 1, 2, 3, 4, 5], [3, 4, 5, 6, 7, 8]],
            [[0, 1], [1, 2], [3, 4], [4, 5], [6, 7], [7, 8]],
            3,
            3,
        ),
    ]
    c_sha = lib.ENGINE1_EXPECTED_SHA256
    for name, n, hx_rows, hz_rows, exp_dz, exp_dx in cases:
        hx_m = lib.rows_to_masks(hx_rows, n)
        hz_m = lib.rows_to_masks(hz_rows, n)
        css_view = {"n": n, "hx": hx_rows, "hz": hz_rows, "hx_masks": hx_m, "hz_masks": hz_m, "gens": []}
        inp = tmp_path.joinpath(f"{name}.txt")
        txt = lib.format_css_input(css_view)
        inp.write_text(txt, encoding="ascii")
        sha = lib.sha256_bytes(txt.encode("ascii"))
        run = cert._run_engine1_css(str(compiled_engine1), inp, 4, 1, 0, "both", c_sha)
        val = lib.validate_engine1_css_run(run, css_view=css_view, input_sha256=sha, c_sha256=c_sha, label=name, sides=("Z", "X"), expected_maxw=4)
        assert val["exact_d"] == {"Z": exp_dz, "X": exp_dx}

        # Fuzz --mode enum on 10 random Clifford deformations of Steane/Shor
        rng = random.Random(100 + n)
        for trial in range(10):
            clif = [rng.choice(lib.CLIFFORD_NAMES) for _ in range(n)]
            sx, sz = lib.apply_local_clifford_to_css(hx_m, hz_m, n, clif)
            for axis in ("Z", "X", "Y"):
                sec = lib.build_pure_pauli_sector(sx, sz, n, 1, axis, [])
                einp = tmp_path.joinpath(f"{name}_{trial}_{axis}.enum")
                etxt = lib.format_enum_input(sec)
                einp.write_text(etxt, encoding="ascii")
                esha = lib.sha256_bytes(etxt.encode("ascii"))
                e_run = cert._run_engine1_enum(str(compiled_engine1), einp, c_sha)
                lib.validate_engine1_enum_run(e_run, sector=sec, input_sha256=esha, c_sha256=c_sha, label=f"{name}_{trial}_{axis}")
                py_run = lib.exact_enum_independent_py(sec["hx_masks"], sec["hz_masks"], n)
                assert e_run["min_weight"] == py_run["min_weight"]
                assert e_run["min_weight_count"] == py_run["min_weight_count"]
                assert e_run["nontrivial_checked"] == py_run["nontrivial_checked"]


def test_engine1_pauli_mode_vs_naive_4n_bruteforce_laflamme_5qubit(compiled_engine1: Path, tmp_path: Path) -> None:
    # [[5, 1, 3]] perfect Laflamme non-CSS code: XZZXI, IXZZX, XIXZZ, ZXIXZ
    sx_rows = [[0, 3], [1, 4], [0, 2], [1, 3]]
    sz_rows = [[1, 2], [2, 3], [3, 4], [0, 4]]
    n = 5
    sx_m = lib.rows_to_masks(sx_rows, n)
    sz_m = lib.rows_to_masks(sz_rows, n)
    code = {
        "n": n,
        "m_stabs": 4,
        "rank_s": 4,
        "k": 1,
        "sx": sx_rows,
        "sz": sz_rows,
        "sx_masks": sx_m,
        "sz_masks": sz_m,
    }
    inp = tmp_path.joinpath("five_qubit.pauli")
    txt = lib.format_pauli_input(code)
    inp.write_text(txt, encoding="ascii")
    sha = lib.sha256_bytes(txt.encode("ascii"))
    c_sha = lib.ENGINE1_EXPECTED_SHA256

    r_neg = cert._run_engine1_pauli(str(compiled_engine1), inp, 2, c_sha)
    lib.validate_engine1_pauli_run(r_neg, code=code, input_sha256=sha, c_sha256=c_sha, expected_maxw=2, expected_found=False, expected_d=3, label="5q:neg")
    r_pos = cert._run_engine1_pauli(str(compiled_engine1), inp, 3, c_sha)
    lib.validate_engine1_pauli_run(r_pos, code=code, input_sha256=sha, c_sha256=c_sha, expected_maxw=3, expected_found=True, expected_d=3, label="5q:pos")

    # Exhaustive 4^5 - 1 naive Pauli brute-force check
    symp = [x | (z << n) for x, z in zip(sx_m, sz_m)]
    rref_s, pivs_s = lib.gf2_rref(symp, 2 * n)
    naive_min = n + 1
    for mx in range(1 << n):
        for mz in range(1 << n):
            if mx == 0 and mz == 0:
                continue
            comm = all((((mx & sz).bit_count() + (mz & sx).bit_count()) & 1) == 0 for sx, sz in zip(sx_m, sz_m))
            if comm and not lib.gf2_in_span(mx | (mz << n), rref_s, pivs_s):
                naive_min = min(naive_min, (mx | mz).bit_count())
    assert naive_min == 3
    assert r_pos["exact_d_pauli"] == naive_min


# ==================== 4. /dev/full Safety Check on All 3 Engine 1 Modes ====================


def test_engine1_dev_full_failure_all_modes(compiled_engine1: Path) -> None:
    if not Path("/dev/full").exists():
        pytest.skip("/dev/full unavailable")
    cases = [
        ["--mode", "css", "--input", str(cert.INPUTS_DIR.joinpath("Roffe_Twisted_XZZX_12_css.txt")), "--maxw", "4", "--side", "Z"],
        ["--mode", "enum", "--input", str(cert.INPUTS_DIR.joinpath("Roffe_Twisted_XZZX_12_pure_Z_enum.txt"))],
        ["--mode", "pauli", "--input", str(cert.INPUTS_DIR.joinpath("XZZX_Torus_3x4_pauli.txt")), "--maxw", "3"],
    ]
    for args in cases:
        with open("/dev/full", "wb") as devfull:
            proc = subprocess.run([str(compiled_engine1)] + args, stdout=devfull, stderr=subprocess.PIPE, check=False)
        assert proc.returncode != 0, f"Engine 1 failed to detect /dev/full write error for {args}"


# ==================== 5. Fail-Closed Tamper Controls & Strict JSON/Symlink Checks ====================


def test_tamper_engine1_source_sha256_rejected_before_verify(tmp_path: Path) -> None:
    bad_c = tmp_path.joinpath("tampered_engine1.c")
    bad_c.write_bytes(cert.C_ENGINE1_SOURCE.read_bytes() + b"\n/* tamper */\n")
    with pytest.raises(ValueError, match="Engine 1 SHA-256 mismatch"):
        cert.verify_bundle(c_source_path=bad_c)


def test_tamper_exactb_leaves_gt_nodes_rejected(tmp_path: Path) -> None:
    ddir = _copy_bundle(tmp_path.joinpath("bundle"))
    xb_p = ddir.joinpath("crosscheck_exactB.json")
    obj = lib.read_strict_json(xb_p)
    # Tamper a positive run's RESULT line so leaves > nodes
    for r in obj["runs"]:
        if r["expected"] == "yes":
            r["result"] = r["result"].replace("leaves=1", "leaves=999999")
            break
    lib.write_strict_json_atomic(xb_p, obj)
    with pytest.raises(ValueError, match="invalid leaves"):
        cert.verify_bundle(data_dir=ddir)


def test_tamper_exactb_threads_rejected(tmp_path: Path) -> None:
    ddir = _copy_bundle(tmp_path.joinpath("bundle"))
    xb_p = ddir.joinpath("crosscheck_exactB.json")
    obj = lib.read_strict_json(xb_p)
    obj["runs"][0]["result"] = obj["runs"][0]["result"].replace("threads=1", "threads=2")
    lib.write_strict_json_atomic(xb_p, obj)
    with pytest.raises(ValueError, match="RESULT field mismatch"):
        cert.verify_bundle(data_dir=ddir)


def test_tamper_prior_art_nested_field_with_rehash_rejected(tmp_path: Path) -> None:
    ddir = _copy_bundle(tmp_path.joinpath("bundle"))
    pa_p = ddir.joinpath("prior_art_pin.json")
    fr_p = ddir.joinpath("biased_noise_qldpc_certified_frontier.json")
    pa = lib.read_strict_json(pa_p)
    pa["sources"][0]["baseline_codes"][0]["d_Z_bias"] = 999
    lib.write_strict_json_atomic(pa_p, pa)
    # Re-sign frontier's prior_art_pin_sha256 to prove semantic schema check still catches it!
    fr = lib.read_strict_json(fr_p)
    fr["prior_art_pin_sha256"] = lib.sha256_bytes(pa_p.read_bytes())
    lib.write_strict_json_atomic(fr_p, fr)
    with pytest.raises(ValueError, match="prior_art_pin.json does not match"):
        cert.verify_bundle(data_dir=ddir)


def test_tamper_raw_input_byte_rejected(tmp_path: Path) -> None:
    ddir = _copy_bundle(tmp_path.joinpath("bundle"))
    inp = ddir.joinpath("inputs", "IBM_144_Gross_S3_4x3_pure_Z_enum.txt")
    inp.write_bytes(inp.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="raw input bytes mismatch"):
        cert.verify_bundle(data_dir=ddir)


def test_tamper_engine1_missing_subdistance_levels_rejected(tmp_path: Path) -> None:
    def _find_css_sector(obj: Any) -> dict[str, Any]:
        if isinstance(obj, dict):
            if isinstance(obj.get("levels"), list) and isinstance(obj.get("exact_d"), int) and len(obj["levels"]) >= 3:
                return obj
            for v in obj.values():
                found = _find_css_sector(v)
                if found is not None:
                    return found
        elif isinstance(obj, list):
            for v in obj:
                found = _find_css_sector(v)
                if found is not None:
                    return found
        return None  # type: ignore[return-value]

    # Variant A: strip lower levels [1..d-1], keep only final level, reconcile total_nodes
    ddir = _copy_bundle(tmp_path.joinpath("bundle_strip"))
    fr_p = ddir.joinpath("biased_noise_qldpc_certified_frontier.json")
    fr = lib.read_strict_json(fr_p)
    sec = _find_css_sector(fr)
    last_lv = sec["levels"][-1]
    sec["levels"] = [last_lv]
    sec["total_nodes"] = last_lv["nodes"]
    lib.write_strict_json_atomic(fr_p, fr)
    with pytest.raises(ValueError, match="levels length mismatch"):
        cert.verify_bundle(data_dir=ddir)

    # Variant B: shift interior level weight while keeping length == exact_d
    ddir2 = _copy_bundle(tmp_path.joinpath("bundle_shift"))
    fr_p2 = ddir2.joinpath("biased_noise_qldpc_certified_frontier.json")
    fr2 = lib.read_strict_json(fr_p2)
    sec2 = _find_css_sector(fr2)
    sec2["levels"][0]["w"] = 2
    lib.write_strict_json_atomic(fr_p2, fr2)
    with pytest.raises(ValueError, match="non-consecutive level weight"):
        cert.verify_bundle(data_dir=ddir2)


def test_tamper_b3_metadata_and_counter_invariants_rejected(tmp_path: Path) -> None:
    def _find_css_run(obj: Any) -> dict[str, Any]:
        if isinstance(obj, dict):
            if obj.get("mode") == "css" and "automorphism_orbits" in obj and isinstance(obj.get("sector_Z"), dict):
                return obj
            for v in obj.values():
                hit = _find_css_run(v)
                if hit is not None:
                    return hit
        elif isinstance(obj, list):
            for v in obj:
                hit = _find_css_run(v)
                if hit is not None:
                    return hit
        return None  # type: ignore[return-value]

    # 1. Forged automorphism_orbits
    d1 = _copy_bundle(tmp_path.joinpath("b3_orb"))
    fp1 = d1.joinpath("biased_noise_qldpc_certified_frontier.json")
    fr1 = lib.read_strict_json(fp1)
    _find_css_run(fr1)["automorphism_orbits"] = 999
    lib.write_strict_json_atomic(fp1, fr1)
    with pytest.raises(ValueError, match="automorphism_orbits mismatch"):
        cert.verify_bundle(data_dir=d1)

    # 2. Winning level tasks_done > tasks
    d2 = _copy_bundle(tmp_path.joinpath("b3_tasks"))
    fp2 = d2.joinpath("biased_noise_qldpc_certified_frontier.json")
    fr2 = lib.read_strict_json(fp2)
    lv_win = _find_css_run(fr2)["sector_Z"]["levels"][-1]
    lv_win["tasks"] = 0
    lv_win["tasks_done"] = 1
    lib.write_strict_json_atomic(fp2, fr2)
    with pytest.raises(ValueError, match="tasks_done"):
        cert.verify_bundle(data_dir=d2)

    # 3. Zero nodes on a CSS level with reconciled total_nodes
    d3 = _copy_bundle(tmp_path.joinpath("b3_nodes0"))
    fp3 = d3.joinpath("biased_noise_qldpc_certified_frontier.json")
    fr3 = lib.read_strict_json(fp3)
    sec3 = _find_css_run(fr3)["sector_Z"]
    delta = sec3["levels"][0]["nodes"]
    sec3["levels"][0]["nodes"] = 0
    sec3["total_nodes"] -= delta
    lib.write_strict_json_atomic(fp3, fr3)
    with pytest.raises(ValueError, match="non-positive nodes"):
        cert.verify_bundle(data_dir=d3)

    # 4. Wrong exactB mode when translation group is nonempty
    d4 = _copy_bundle(tmp_path.joinpath("b3_mode"))
    xp4 = d4.joinpath("crosscheck_exactB.json")
    xb4 = lib.read_strict_json(xp4)
    for r in xb4["runs"]:
        if r["mode"] == "translations":
            r["mode"] = "no_group"
            break
    lib.write_strict_json_atomic(xp4, xb4)
    with pytest.raises(ValueError, match="mode mismatch"):
        cert.verify_bundle(data_dir=d4)

    # 5. Unicode fullwidth digit in exactB RESULT line
    d5 = _copy_bundle(tmp_path.joinpath("b3_unicode"))
    xp5 = d5.joinpath("crosscheck_exactB.json")
    xb5 = lib.read_strict_json(xp5)
    xb5["runs"][0]["result"] = xb5["runs"][0]["result"].replace("threads=1", "threads=\uff11")
    lib.write_strict_json_atomic(xp5, xb5)
    with pytest.raises(ValueError, match="malformed RESULT|non-ASCII|strict"):
        cert.verify_bundle(data_dir=d5)

    # 6. Impossible exactB generated > nodes * max_check_weight
    d6 = _copy_bundle(tmp_path.joinpath("b3_gen"))
    xp6 = d6.joinpath("crosscheck_exactB.json")
    xb6 = lib.read_strict_json(xp6)
    xb6["runs"][1]["result"] = re.sub(r"generated=[0-9]+", "generated=999999999999", xb6["runs"][1]["result"])
    lib.write_strict_json_atomic(xp6, xb6)
    with pytest.raises(ValueError, match="impossible generated"):
        cert.verify_bundle(data_dir=d6)


def test_source_staging_rejects_unpinned_exactb(tmp_path: Path) -> None:
    fake_xb = tmp_path.joinpath("exactB.c")
    fake_xb.write_text("int main(void){return 0;}\n", encoding="ascii")
    with pytest.raises(ValueError, match="exactB.c SHA-256 mismatch"):
        cert.cmd_certify(fake_xb, 1)


def test_strict_json_and_symlink_and_bool_int_rejections(tmp_path: Path) -> None:
    for bad in ('{"a": 1, "a": 2}', '{"a": 1.5}', '{"a": NaN}', '{"a": Infinity}', '{"a": 1}\r\n', '{"a": 1}\x00'):
        with pytest.raises(ValueError):
            lib.loads_strict_json(bad)
    assert lib.strict_json_equal(True, 1) is False
    assert lib.strict_json_equal(False, 0) is False
    assert lib.strict_json_equal({"a": [1, True]}, {"a": [1, 1]}) is False

    real_f = tmp_path.joinpath("real.json")
    real_f.write_text('{"x": 1}\n', encoding="ascii")
    sym_f = tmp_path.joinpath("link.json")
    os.symlink(real_f, sym_f)
    with pytest.raises(ValueError, match="symlink"):
        lib.read_strict_json(sym_f)


# ==================== 6. Zero-Float / Zero-Div / Zero-Assert AST & Hygiene Gate ====================


def test_runtime_scripts_zero_float_zero_div_zero_assert() -> None:
    runtime_files = [
        ROOT.joinpath("scripts", "biased_noise_qldpc_lib.py"),
        ROOT.joinpath("scripts", "biased_noise_qldpc_certify.py"),
        ROOT.joinpath("scripts", "render_biased_noise_qldpc_note.py"),
    ]
    for fp in runtime_files:
        tree = ast.parse(fp.read_text(encoding="utf-8"), filename=str(fp))
        for node in ast.walk(tree):
            assert not isinstance(node, ast.Assert), f"assert forbidden in {fp}"
            assert not isinstance(node, ast.Div), f"true division forbidden in {fp}"
            if isinstance(node, ast.Constant):
                assert not isinstance(node.value, (float, complex)), f"float literal forbidden in {fp}"
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                assert node.func.id != "float", f"float() call forbidden in {fp}"
