"""Comprehensive verification, exact brute-force cross-check, mutation-control,
and hygiene suite for Wave 10 Track 18 (Hyperbolic Floquet Spacetime Frontier).
"""

from __future__ import annotations

import ast
import copy
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = ROOT / "scripts"
DATA_DIR = ROOT / "data" / "hyperbolic_floquet"
DOC_NOTE = ROOT / "docs" / "hyperbolic_floquet_spacetime_frontier_note.md"

sys.path.insert(0, str(SCRIPTS_DIR))

import hyperbolic_floquet_certify as cert_mod  # noqa: E402
import hyperbolic_floquet_lib as lib  # noqa: E402
import render_hyperbolic_floquet_note as note_mod  # noqa: E402

RUNTIME_PY_FILES = [
    SCRIPTS_DIR / "hyperbolic_floquet_lib.py",
    SCRIPTS_DIR / "hyperbolic_floquet_certify.py",
    SCRIPTS_DIR / "render_hyperbolic_floquet_note.py",
]


def _brute_force_css_distance(n: int, chk_masks: list[int], own_masks: list[int]) -> int:
    """Exact exhaustive 2^n enumeration of minimum nontrivial logical weight (for n <= 16)."""
    own_basis = lib.gf2_rref(own_masks)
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
        if not lib.gf2_in_span(mask, own_basis):
            best = w
    return best


def _copy_data_subset(tmp_path: Path) -> Path:
    dst = tmp_path / "data_copy"
    shutil.copytree(DATA_DIR, dst)
    return dst


def _rewrite_frontier_and_rehash_xb(ddir: Path, frontier_doc: dict[str, Any]) -> None:
    f_path = ddir / "hyperbolic_floquet_certified_frontier.json"
    xb_path = ddir / "crosscheck_exactB.json"
    lib.write_strict_json(f_path, frontier_doc)
    xb_doc = lib.read_strict_json(xb_path)
    xb_doc["frontier_sha256"] = lib.sha256_bytes(f_path.read_bytes())
    lib.write_strict_json(xb_path, xb_doc)


# ==================== 1. Live End-to-End Verification & Renderer ====================


def test_live_verify_all_and_key_findings() -> None:
    res = cert_mod.verify_all(run_projective_sim=False)
    baselines = res["baselines"]
    records = res["records"]
    summary = res["frontier"]["summary"]

    assert len(baselines) == 7
    assert len(records) == 12
    assert res["exactb"]["total_runs"] == 228
    assert res["exactb"]["all_agree"] is True
    assert summary["new_records_mutually_nondominated"] is True
    assert summary["no_baseline_dominates_new_record"] is True
    assert summary["hb_baselines_strictly_dominated_by_new_records"] == [
        "base_hb_4_10_10_n120",
        "base_hb_4_10_10_n160",
        "base_hb_4_8_10_n240",
    ]

    by_id = {e["code_id"]: e for e in baselines + records}
    # Certified spacetime distance drops on Fahimniya H144 and H400
    assert by_id["base_fahimniya_H16"]["d_ISG"] == 2
    assert by_id["base_fahimniya_H16"]["d_spacetime"] == 2
    assert by_id["base_fahimniya_H64"]["d_ISG"] == 4
    assert by_id["base_fahimniya_H64"]["d_spacetime"] == 4
    assert by_id["base_fahimniya_H144"]["d_ISG"] == 6
    assert by_id["base_fahimniya_H144"]["d_spacetime"] == 5
    assert by_id["base_fahimniya_H144"]["spacetime_drop"] == 1
    assert by_id["base_fahimniya_H400"]["d_ISG"] == 8
    assert by_id["base_fahimniya_H400"]["d_spacetime"] == 6
    assert by_id["base_fahimniya_H400"]["spacetime_drop"] == 2

    # Key new quotient frontier records
    assert by_id["rec_S4_n48_k6_688"]["n"] == 48
    assert by_id["rec_S4_n48_k6_688"]["d_ISG"] == 4
    assert by_id["rec_S4_n48_k6_688"]["d_spacetime"] == 4

    assert by_id["rec_Z4sq_C3_n96_k6_668"]["n"] == 96
    assert by_id["rec_Z4sq_C3_n96_k6_668"]["k"] == 6
    assert by_id["rec_Z4sq_C3_n96_k6_668"]["d_ISG"] == 6
    assert by_id["rec_Z4sq_C3_n96_k6_668"]["d_spacetime"] == 6

    assert by_id["rec_Z5sq_C3_n150_k12_6610"]["n"] == 150
    assert by_id["rec_Z5sq_C3_n150_k12_6610"]["k"] == 12
    assert by_id["rec_Z5sq_C3_n150_k12_6610"]["d_ISG"] == 6
    assert by_id["rec_Z5sq_C3_n150_k12_6610"]["d_spacetime"] == 6

    assert by_id["rec_AGL11_n110_k24_101010"]["n"] == 110
    assert by_id["rec_AGL11_n110_k24_101010"]["k"] == 24
    assert by_id["rec_AGL11_n110_k24_101010"]["d_spacetime"] == 4
    assert by_id["rec_AGL11_n110_k24_101010"]["d_emb"] == 3

    assert by_id["rec_Z4sq_C4_n128_k18_888"]["n"] == 128
    assert by_id["rec_Z4sq_C4_n128_k18_888"]["k"] == 18
    assert by_id["rec_Z4sq_C4_n128_k18_888"]["d_emb"] == 4

    assert by_id["rec_F3cb_C4_n216_k20_688"]["n"] == 216
    assert by_id["rec_F3cb_C4_n216_k20_688"]["k"] == 20
    assert by_id["rec_F3cb_C4_n216_k20_688"]["d_ISG"] == 6
    assert by_id["rec_F3cb_C4_n216_k20_688"]["d_spacetime"] == 6

    assert by_id["rec_S5_n240_k22_688"]["n"] == 240
    assert by_id["rec_S5_n240_k22_688"]["k"] == 22
    assert by_id["rec_S5_n240_k22_688"]["d_ISG"] == 6
    assert by_id["rec_S5_n240_k22_688"]["d_spacetime"] == 6

    assert by_id["rec_SL25_n240_k62_101020"]["k"] == 62
    assert by_id["rec_SL25_n240_k62_101020"]["eff_k_d_st2_over_n"]["decimal_2"] == "4.13"


def test_renderer_check_cli() -> None:
    proc = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS_DIR / "render_hyperbolic_floquet_note.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"renderer --check failed:\n{proc.stdout}\n{proc.stderr}"
    assert "CHECK OK:" in proc.stdout
    assert note_mod.OUT_NOTE.exists() or note_mod._published_pdf_ok()


# ==================== 2. Exhaustive Brute-Force & Projective Circuit Verification ====================


def test_h16_engine1_matches_exhaustive_2pow16_enumeration(tmp_path: Path) -> None:
    e1_bin = tmp_path / "engine1"
    cert_mod._compile_engine1_from_source(cert_mod.C_ENGINE1_SOURCE, e1_bin)
    c_sha = lib.sha256_bytes(cert_mod.C_ENGINE1_SOURCE.read_bytes())

    alpha, beta = lib.build_cayley_hypermap_ab({"kind": "fahimniya_verbatim", "lattice_name": "H16"})
    lat = lib.instantiate_hyperbolic_floquet_code("H16_bf", alpha, beta, verify_symplectic_evolution=True)
    for col in lib.COLORS:
        snap = lat["isg_snapshots"][col]
        bf_z = _brute_force_css_distance(snap["n"], snap["hx_masks"], snap["hz_masks"])
        bf_x = _brute_force_css_distance(snap["n"], snap["hz_masks"], snap["hx_masks"])
        inp = tmp_path / f"h16_{col}.txt"
        lib.write_atomic_ascii(inp, lib.format_css_certifier_input(snap))
        out = cert_mod._run_engine1(e1_bin, inp, 6, 1, 1, c_sha)
        val = lib.validate_engine1_result(
            out, snap, lib.sha256_bytes(inp.read_bytes()), c_sha, f"H16_bf:{col}", expected_maxw=6, expected_sym_mode=1
        )
        assert val["exact_d_Z"] == bf_z == 4
        assert val["exact_d_X"] == bf_x == 2


def test_projective_circuit_simulation_verifies_h144_drop_and_eisenstein_d6() -> None:
    frontier = lib.read_strict_json(DATA_DIR / "hyperbolic_floquet_certified_frontier.json")
    by_id = {e["code_id"]: e for e in frontier["codes"]}
    for cid, exp_d_st in (
        ("base_fahimniya_H144", 5),
        ("rec_Z4sq_C3_n96_k6_668", 6),
    ):
        entry = by_id[cid]
        alpha, beta = lib.build_cayley_hypermap_ab(entry["group_spec"])
        lat = lib.instantiate_hyperbolic_floquet_code(cid, alpha, beta, verify_symplectic_evolution=True)
        dem = lib.build_spacetime_dem(lat)
        c11 = entry["spacetime"]["spacetime_c11"]
        chk = lib.verify_spacetime_witness_by_circuit_simulation(
            lat, dem, c11["witness_fault_instances"], exp_d_st, run_full_stabilizer_sim=True
        )
        assert chk["dem_detectors_fired"] == 0
        assert chk["pauli_frame_detectors_fired"] == 0
        assert chk["projective_circuit_verified"] is True
        assert chk["logicals_flipped_count"] >= 1


# ==================== 3. Fail-Closed Mutation & TOCTOU Staging Tests ====================


def test_certify_stages_verified_bytes_before_compile(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify cmd_certify hashes source bytes once and compiles private staged copies (no TOCTOU)."""
    fake_xb_bytes = b"/* synthetic pinned exactB bytes */\nint main(void) { return 0; }\n"
    fake_xb_path = tmp_path / "mutable_exactB.c"
    fake_xb_path.write_bytes(fake_xb_bytes)
    fake_xb_sha = lib.sha256_bytes(fake_xb_bytes)

    compiled: list[tuple[str, Path, bytes]] = []

    def fake_build() -> None:
        # Mutate the source path AFTER hashing to verify compilation reads private staged bytes only
        fake_xb_path.write_bytes(b"int main(void) { return 77; }\n")

    def fake_compile_e1(src: Path, _out: Path) -> None:
        compiled.append(("e1", src, src.read_bytes()))

    def fake_compile_st(src: Path, _out: Path) -> None:
        compiled.append(("st", src, src.read_bytes()))

    def fake_compile_xb(src: Path, _out: Path) -> None:
        compiled.append(("xb", src, src.read_bytes()))
        raise RuntimeError("stop-after-staged-compile-check")

    monkeypatch.setattr(lib, "EXACTB_EXPECTED_SHA256", fake_xb_sha)
    monkeypatch.setattr(cert_mod, "cmd_build", fake_build)
    monkeypatch.setattr(cert_mod, "_compile_engine1_from_source", fake_compile_e1)
    monkeypatch.setattr(cert_mod, "_compile_spacetime_from_source", fake_compile_st)
    monkeypatch.setattr(cert_mod, "_compile_exactb_from_source", fake_compile_xb)

    with pytest.raises(RuntimeError, match="stop-after-staged-compile-check"):
        cert_mod.cmd_certify(fake_xb_path, 1)

    assert len(compiled) == 3
    assert compiled[0][1] != cert_mod.C_ENGINE1_SOURCE
    assert compiled[1][1] != cert_mod.C_SPACETIME_SOURCE
    assert compiled[2][1] != fake_xb_path
    assert compiled[0][2] == cert_mod.C_ENGINE1_SOURCE.read_bytes()
    assert compiled[1][2] == cert_mod.C_SPACETIME_SOURCE.read_bytes()
    assert compiled[2][2] == fake_xb_bytes


def test_fail_closed_mutation_controls(tmp_path: Path) -> None:
    # 1. Corrupt spacetime distance even with rehashed exactB
    d1 = _copy_data_subset(tmp_path / "m1")
    fdoc = lib.read_strict_json(d1 / "hyperbolic_floquet_certified_frontier.json")
    fdoc["codes"][2]["d_spacetime"] = 6
    _rewrite_frontier_and_rehash_xb(d1, fdoc)
    with pytest.raises(ValueError, match="d_spacetime|mismatch"):
        cert_mod.verify_all(data_dir=d1, run_projective_sim=False)

    # 2. Corrupt exactB WORD witness
    d2 = _copy_data_subset(tmp_path / "m2")
    xb = lib.read_strict_json(d2 / "crosscheck_exactB.json")
    pos_run = next(r for r in xb["runs"] if r["expected"] == "yes")
    pos_run["word"] = list(range(len(pos_run["word"])))
    lib.write_strict_json(d2 / "crosscheck_exactB.json", xb)
    with pytest.raises(ValueError, match="witness|syndrome|trivial"):
        cert_mod.verify_all(data_dir=d2, run_projective_sim=False)

    # 3. Forge multi-threaded exactB RESULT line
    d3 = _copy_data_subset(tmp_path / "m3")
    xb3 = lib.read_strict_json(d3 / "crosscheck_exactB.json")
    xb3["runs"][0]["result"] = xb3["runs"][0]["result"].replace("threads=1", "threads=2")
    lib.write_strict_json(d3 / "crosscheck_exactB.json", xb3)
    with pytest.raises(ValueError, match="single-threaded"):
        cert_mod.verify_all(data_dir=d3, run_projective_sim=False)

    # 4. Stray file in inputs/
    d4 = _copy_data_subset(tmp_path / "m4")
    (d4 / "inputs" / "stray_extra.txt").write_text("0\n", encoding="ascii")
    with pytest.raises(ValueError, match="inputs/ directory mismatch"):
        cert_mod.verify_all(data_dir=d4, run_projective_sim=False)

    # 5. CRLF byte in an input file
    d5 = _copy_data_subset(tmp_path / "m5")
    sample_inp = d5 / "inputs" / "base_fahimniya_H16_R.txt"
    sample_inp.write_bytes(sample_inp.read_bytes().replace(b"\n", b"\r\n"))
    with pytest.raises(ValueError, match="CR or NUL"):
        cert_mod.verify_all(data_dir=d5, run_projective_sim=False)

    # 6. Impossible tasks_done > tasks in Engine 1 output
    d6 = _copy_data_subset(tmp_path / "m6")
    f6 = lib.read_strict_json(d6 / "hyperbolic_floquet_certified_frontier.json")
    lv0 = f6["codes"][0]["isg_by_color"]["R"]["engine1"]["sector_Z"]["levels"][0]
    lv0["tasks_done"] = lv0["tasks"] + 1
    _rewrite_frontier_and_rehash_xb(d6, f6)
    with pytest.raises(ValueError, match="tasks_done"):
        cert_mod.verify_all(data_dir=d6, run_projective_sim=False)

    # 6b. Impossible leaves > nodes in exactB RESULT line
    d6b = _copy_data_subset(tmp_path / "m6b")
    xb6b = lib.read_strict_json(d6b / "crosscheck_exactB.json")
    for r in xb6b["runs"]:
        if "nodes=1 " in r["result"] or "leaves=" in r["result"]:
            r["result"] = re.sub(r"leaves=\d+", "leaves=999999999", r["result"])
            break
    lib.write_strict_json(d6b / "crosscheck_exactB.json", xb6b)
    with pytest.raises(ValueError, match="invalid leaves"):
        cert_mod.verify_all(data_dir=d6b, run_projective_sim=False)

    # 6c (B2). False spacetime C11 logical_flip_mask_hex ("2" -> "1") with rehashed exactB
    d6c = _copy_data_subset(tmp_path / "m6c")
    f6c = lib.read_strict_json(d6c / "hyperbolic_floquet_certified_frontier.json")
    orig_mask = f6c["codes"][0]["spacetime"]["spacetime_c11"]["logical_flip_mask_hex"]
    f6c["codes"][0]["spacetime"]["spacetime_c11"]["logical_flip_mask_hex"] = "1" if orig_mask != "1" else "2"
    _rewrite_frontier_and_rehash_xb(d6c, f6c)
    with pytest.raises(ValueError, match="logical_flip_mask_hex mismatch"):
        cert_mod.verify_all(data_dir=d6c, run_projective_sim=False)

    # 6d (B2). Tampered schedule, noise_model, states_visited=1, and integer projective_circuit_verified
    d6d = _copy_data_subset(tmp_path / "m6d")
    f6d = lib.read_strict_json(d6d / "hyperbolic_floquet_certified_frontier.json")
    f6d["schedule"] = "unrelated schedule"
    _rewrite_frontier_and_rehash_xb(d6d, f6d)
    with pytest.raises(ValueError, match="schedule metadata mismatch"):
        cert_mod.verify_all(data_dir=d6d, run_projective_sim=False)

    d6e = _copy_data_subset(tmp_path / "m6e")
    f6e = lib.read_strict_json(d6e / "hyperbolic_floquet_certified_frontier.json")
    f6e["noise_model"] = False
    _rewrite_frontier_and_rehash_xb(d6e, f6e)
    with pytest.raises(ValueError, match="noise_model metadata mismatch"):
        cert_mod.verify_all(data_dir=d6e, run_projective_sim=False)

    d6f = _copy_data_subset(tmp_path / "m6f")
    f6f = lib.read_strict_json(d6f / "hyperbolic_floquet_certified_frontier.json")
    f6f["codes"][0]["spacetime"]["spacetime_c11"]["states_visited"] = 1
    _rewrite_frontier_and_rehash_xb(d6f, f6f)
    with pytest.raises(ValueError, match="states_visited"):
        cert_mod.verify_all(data_dir=d6f, run_projective_sim=False)

    d6g = _copy_data_subset(tmp_path / "m6g")
    f6g = lib.read_strict_json(d6g / "hyperbolic_floquet_certified_frontier.json")
    f6g["codes"][0]["spacetime"]["circuit_simulation_check"]["projective_circuit_verified"] = 1
    _rewrite_frontier_and_rehash_xb(d6g, f6g)
    with pytest.raises(ValueError, match="projective_circuit_verified"):
        cert_mod.verify_all(data_dir=d6g, run_projective_sim=False)

    # 6h (B1). Stride-2 25-detector/26-edge adversarial graph & out-of-width logical label rejected in BOTH C and Python
    ring1 = [{"idx": i, "u": i, "v": (i + 1) % 13, "ds": 0, "ds_base": 0, "lmask": (1 if i == 0 else 0)} for i in range(13)]
    ring2 = [
        {
            "idx": 13 + i,
            "u": 13 + i,
            "v": 13 + ((i + 1) % 12),
            "ds": (2 if i < 6 else -2),
            "ds_base": 0,
            "lmask": (1 if i == 0 else 0),
        }
        for i in range(12)
    ]
    bridge = [{"idx": 25, "u": 0, "v": 13, "ds": 0, "ds_base": 0, "lmask": 0}]
    dem_s2 = {"num_faces": 25, "k": 1, "faults": ring1 + ring2 + bridge}
    with pytest.raises(ValueError, match="unit-stride"):
        lib.exact_spacetime_bfs_python(dem_s2, 13)

    dem_bad_w = {
        "num_faces": 2,
        "k": 1,
        "faults": [
            {"idx": 0, "u": 0, "v": 1, "ds": 0, "ds_base": 0, "lmask": 2},
            {"idx": 1, "u": 1, "v": 0, "ds": 0, "ds_base": 0, "lmask": 0},
        ],
    }
    with pytest.raises(ValueError, match="exceeds width"):
        lib.exact_spacetime_bfs_python(dem_bad_w, 4)

    st_bin = tmp_path / "st_b1_bin"
    cert_mod._compile_spacetime_from_source(cert_mod.C_SPACETIME_SOURCE, st_bin)
    s2_in = tmp_path / "stride2.txt"
    s2_in.write_text(lib.format_spacetime_input(dem_s2), encoding="ascii")
    p_s2 = subprocess.run([str(st_bin), "--input", str(s2_in), "--cap", "13"], capture_output=True, text=True, check=False)
    assert p_s2.returncode != 0
    bw_in = tmp_path / "bad_width.txt"
    bw_in.write_text(lib.format_spacetime_input(dem_bad_w), encoding="ascii")
    p_bw = subprocess.run([str(st_bin), "--input", str(bw_in), "--cap", "4"], capture_output=True, text=True, check=False)
    assert p_bw.returncode != 0

    # 7. Strict JSON parser & type guards
    with pytest.raises(ValueError, match="duplicate JSON key"):
        lib.loads_strict_json('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="floating-point"):
        lib.loads_strict_json('{"a": 1.5}')
    with pytest.raises(ValueError, match="non-finite"):
        lib.loads_strict_json('{"a": NaN}')
    with pytest.raises(ValueError, match="CR or NUL"):
        lib.loads_strict_json('{"a": 1}\r\n')
    with pytest.raises(ValueError, match="strict int"):
        lib.require_strict_int(True, "flag")
    assert not lib.strict_json_equal({"a": True}, {"a": 1})

    real_f = tmp_path / "real.json"
    real_f.write_text('{"x": 1}\n', encoding="ascii")
    sym_f = tmp_path / "link.json"
    os.symlink(real_f, sym_f)
    with pytest.raises(ValueError, match="symlink"):
        lib.read_strict_json(sym_f)


# ==================== 4. Zero-Assert, Zero-Float, & Artifact Hygiene ====================


def test_zero_assert_and_zero_float_in_runtime_python() -> None:
    for path in RUNTIME_PY_FILES:
        tree = ast.parse(path.read_text(encoding="ascii"), filename=str(path))
        for node in ast.walk(tree):
            assert not isinstance(node, ast.Assert), f"ast.Assert in {path}:{getattr(node, 'lineno', 0)}"
            if isinstance(node, ast.Constant):
                assert not isinstance(node.value, (float, complex)), f"float in {path}:{getattr(node, 'lineno', 0)}"
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                assert node.func.id != "float", f"float() call in {path}:{getattr(node, 'lineno', 0)}"


def test_zero_floats_and_clean_hygiene_in_committed_artifacts() -> None:
    for jpath in sorted(DATA_DIR.glob("*.json")):
        lib.read_strict_json(jpath)
    forbidden = [
        re.compile(r"/home/[A-Za-z0-9_.-]+"),
        re.compile(r"/Users/[A-Za-z0-9_.-]+"),
        re.compile(r"/var/tmp"),
        re.compile(r"/tmp/"),
        re.compile(r"UndefinedBehavior"),
        re.compile(r"-fsanitize"),
    ]
    assert DOC_NOTE.exists() or note_mod._published_pdf_ok()
    doc_targets = [DOC_NOTE] if DOC_NOTE.exists() else []
    targets = doc_targets + sorted(DATA_DIR.glob("*.json")) + sorted((DATA_DIR / "inputs").glob("*.txt"))
    for path in targets:
        text = path.read_text(encoding="ascii")
        for pat in forbidden:
            assert pat.search(text) is None, f"hygiene pattern {pat.pattern!r} found in {path}"
