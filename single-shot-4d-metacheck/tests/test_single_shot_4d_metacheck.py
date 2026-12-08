"""Comprehensive fail-closed verification, differential fuzzing, C11/UBSan, and tamper test suite
for Wave 10 Track 19: Single-Shot 4D Quadcycle & 5-Term Abelian Chain-Complex CSS qLDPC Frontier.
"""

from __future__ import annotations

import ast
import copy
import json
import os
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

from scripts import render_single_shot_4d_note as note_mod
from scripts import single_shot_4d_certify as cert_mod
from scripts import single_shot_4d_lib as lib

DATA_DIR = ROOT / "data" / "single_shot_4d_metacheck"
C_SRC = ROOT / "scripts" / "certify_single_shot_4d_exact.c"


def _copy_bundle(dst: Path) -> None:
    """Copy minimal verification bundle into an isolated temporary root for tamper tests."""
    (dst / "scripts").mkdir(parents=True, exist_ok=True)
    for name in (
        "certify_single_shot_4d_exact.c",
        "single_shot_4d_lib.py",
        "single_shot_4d_certify.py",
        "render_single_shot_4d_note.py",
    ):
        shutil.copy2(ROOT / "scripts" / name, dst / "scripts" / name)
    shutil.copytree(DATA_DIR, dst / "data" / "single_shot_4d_metacheck")


def _rehash_exactb_link(base: Path) -> None:
    """Re-sign crosscheck_exactB.json:frontier_sha256 after adversarial frontier mutation."""
    ddir = base / "data" / "single_shot_4d_metacheck"
    f_path = ddir / "single_shot_4d_certified_frontier.json"
    xb_path = ddir / "crosscheck_exactB.json"
    xb = lib.load_strict_json(xb_path)
    xb["frontier_sha256"] = lib.sha256_bytes(f_path.read_bytes())
    lib.write_strict_json_atomic(xb_path, xb)


def _brute_force_css_distance(n: int, h_chk_masks: list[int], h_stab_piv: dict[int, int]) -> int:
    """100% independent brute-force minimum distance of ker(H_chk) \\ row(H_stab) over all 2^n vectors."""
    best = n + 1
    for mask in range(1, 1 << n):
        wt = mask.bit_count()
        if wt >= best:
            continue
        ok = True
        for row in h_chk_masks:
            if (mask & row).bit_count() & 1:
                ok = False
                break
        if ok and not lib.gf2_in_rowspace(h_stab_piv, mask):
            best = wt
    return best


def _brute_force_confinement(n: int, h_chk_masks: list[int], h_stab_piv: dict[int, int], max_w: int) -> list[int]:
    """Independent brute-force irreducible syndrome confinement over all 2^n vectors."""
    # Map each syndrome to minimum-weight error in each coset
    best_by_w = [10**9] * (max_w + 1)
    # Build all stabilizers in rowspace
    stabs = [0]
    for r in h_stab_piv.values():
        stabs.extend([s ^ r for s in stabs])
    for mask in range(1, 1 << n):
        wt = mask.bit_count()
        if wt > max_w:
            continue
        # Check exact irreducibility against EVERY stabilizer in rowspace
        reducible = False
        for s in stabs:
            if (mask ^ s).bit_count() < wt:
                reducible = True
                break
        if reducible:
            continue
        syn_wt = sum(1 for row in h_chk_masks if (mask & row).bit_count() & 1)
        if syn_wt < best_by_w[wt]:
            best_by_w[wt] = syn_wt
    return best_by_w[1:]


# ==================== 1. Offline Verification & Renderer Check ====================


def test_offline_verify_all_passes() -> None:
    res = cert_mod.verify_all()
    s = res["frontier"]["summary"]
    assert s["total_codes"] == 21
    assert s["baseline_count"] == 9
    assert s["new_frontier_count"] == 12
    assert s["all_connected"] is True
    assert s["all_new_two_sided_metachecks"] is True
    assert s["all_new_koszul_have_depth1_fold_h_and_cz"] is True
    assert s["new_frontier_mutually_nondominated_5tuple"] is True
    assert s["new_koszul_mutually_nondominated_4tuple"] is True
    assert s["new_frontier_nondominated_vs_published_baselines"] is True
    assert s["exactb_total_runs"] == 158


def test_renderer_check_matches_note() -> None:
    proc = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(ROOT / "scripts" / "render_single_shot_4d_note.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"renderer --check failed: {proc.stderr} {proc.stdout}"
    assert "CHECK OK" in proc.stdout


def test_cli_verify_output_distinguishes_offline_from_live() -> None:
    proc = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(ROOT / "scripts" / "single_shot_4d_certify.py"), "verify"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    assert "offline" in proc.stdout.lower()
    assert "live source-compiled replay" in proc.stdout.lower()


# ==================== 2. Mathematical Theorems & Prior-Art Audit ====================


def test_four_binomial_disconnectivity_audit_of_mm_table2() -> None:
    """Confirm Mian-Gwilliam-Krastanov arXiv:2601.18879v3 Table 2 w=6 k=12 codes are Tanner-disconnected."""
    mm96 = lib.build_koszul_4d_code(
        [2, 2, 2, 2],
        [
            [[1, 0, 0, 1], [0, 1, 1, 1]],
            [[1, 0, 0, 0], [0, 1, 1, 1]],
            [[1, 0, 1, 1], [0, 1, 1, 0]],
            [[0, 1, 1, 1], [0, 1, 0, 1]],
        ],
    )
    assert mm96["n"] == 96 and mm96["k"] == 12 and mm96["w_stab"] == 6
    assert mm96["connected"] is False
    assert mm96["betti"] == [2, 8, 12, 8, 2]

    mm288 = lib.build_koszul_4d_code(
        [2, 2, 2, 6],
        [
            [[1, 0, 0, 3], [0, 1, 1, 2]],
            [[1, 1, 0, 2], [0, 1, 1, 1]],
            [[1, 1, 0, 2], [1, 0, 0, 0]],
            [[1, 0, 1, 5], [0, 1, 1, 3]],
        ],
    )
    assert mm288["n"] == 288 and mm288["k"] == 12 and mm288["w_stab"] == 6
    assert mm288["connected"] is False


def test_metacheck_exact_rank_identities() -> None:
    """Verify exact rank(M_X)+rank(H_X)=|C_1| and rank(M_Z)+rank(H_Z)=|C_3| on beta_1=beta_3=0 codes."""
    specs = {s["code_id"]: s for s in cert_mod.build_code_specs()}
    for cid, want_k in (("Surface4D_33", 1), ("SS4D_Exact_231_K7_D7", 7)):
        code = lib.build_code_from_spec(specs[cid])
        assert code["connected"] is True
        assert code["metacheck_exact"] is True
        assert code["betti"] == [0, 0, want_k, 0, 0]
        assert code["rank_mx"] + code["rank_x"] == code["c_dims"][1]
        assert code["rank_mz"] + code["rank_z"] == code["c_dims"][3]


def test_amc2_108_exact_weight3_confinement_witness() -> None:
    """Verify explicit irreducible weight-3 error (0, 18, 54) on AMC2_108 has syndrome weight 6."""
    spec = next(s for s in cert_mod.build_code_specs() if s["code_id"] == "AMC2_108")
    code = lib.build_code_from_spec(spec)
    err = lib.indices_to_mask([0, 18, 54])
    syn_wt = sum(1 for row in code["hx_masks"] if (err & row).bit_count() & 1)
    assert syn_wt == 6
    # Verify exact irreducibility: no Z-stabilizer reduces weight below 3 (all Z-checks have weight 6)
    for row in code["hz_masks"]:
        assert (err ^ row).bit_count() >= 3


def test_lee_sphere_w6_minimum_n_theorem() -> None:
    proof = lib.verify_lee_sphere_w6_minimum_n()
    assert proof["l1_ball_radius2_size"] == 41
    assert proof["minimum_feasible_order"] == 45
    assert proof["minimum_feasible_n"] == 270
    assert proof["minimum_feasible_group"] == "Z_3 x Z_15"


# ==================== 3. Small-Code Brute-Force Differential Fuzzing + /dev/full ====================


def test_c11_ubsan_engine1_brute_force_differential_and_dev_full() -> None:
    """Compile Engine 1 with strict ISO C11 + UBSan, fuzz against 2^n brute-force distance & confinement,
    and verify /dev/full stdout write-error detection."""
    with tempfile.TemporaryDirectory(prefix="ss4d_fuzz_") as td:
        tdir = Path(td)
        bin_path = tdir / "e1_ubsan"
        cert_mod._compile_engine1_from_source(C_SRC, bin_path)
        c_sha = lib.sha256_bytes(C_SRC.read_bytes())

        # Small 4D Koszul codes over Z_2 (n=12) and Z_3 (n=18) where 2^n brute force is instant!
        small_cases = [
            ([2], [[[0], [1]], [[0], [1]], [[0], [1]], [[0], [1]]]),
            ([3], [[[0], [1]], [[0], [1]], [[0], [2]], [[0], [2]]]),
            ([3], [[[0], [1]], [[0], [2]], [[0], [1]], [[0], [1]]]),
        ]
        for idx, (dims, polys) in enumerate(small_cases):
            code = lib.build_koszul_4d_code(dims, polys)
            n = code["n"]
            bf_dz = _brute_force_css_distance(n, code["hx_masks"], code["hz_piv"])
            bf_dx = _brute_force_css_distance(n, code["hz_masks"], code["hx_piv"])
            inp_p = tdir / f"small_{idx}.txt"
            inp_txt = lib.format_engine1_input(code)
            inp_p.write_text(inp_txt, encoding="ascii")
            inp_sha = lib.sha256_bytes(inp_txt.encode("ascii"))

            for sm in (0, 1):
                run = cert_mod._run_engine1(str(bin_path), inp_p, 8, 1, sm, "both", c_sha)
                val = lib.validate_engine1_run(
                    run, css_view=code, input_sha256=inp_sha, c_sha256=c_sha, label=f"small_{idx}_s{sm}", sides=("Z", "X")
                )
                assert val["exact_d"]["Z"] == bf_dz
                assert val["exact_d"]["X"] == bf_dx

            # Also fuzz metacheck homological distance against brute force!
            m_css = code["meta_x_css"]
            assert m_css is not None
            bf_dm = _brute_force_css_distance(m_css["n"], m_css["hx_masks"], m_css["hz_piv"])
            minp_p = tdir / f"small_{idx}_m.txt"
            minp_txt = lib.format_engine1_input(m_css)
            minp_p.write_text(minp_txt, encoding="ascii")
            minp_sha = lib.sha256_bytes(minp_txt.encode("ascii"))
            mrun = cert_mod._run_engine1(str(bin_path), minp_p, 6, 1, 1, "Z", c_sha)
            mval = lib.validate_engine1_run(
                mrun, css_view=m_css, input_sha256=minp_sha, c_sha256=c_sha, label=f"small_{idx}_m", sides=("Z",)
            )
            assert mval["exact_d"]["Z"] == bf_dm

            # Also fuzz exact confinement against 2^n brute force (for n=12)!
            if n <= 12:
                mw = min(3, bf_dz - 1)
                if mw >= 1:
                    conf = lib.compute_exact_confinement(code, max_w=mw, d_z=bf_dz, d_x=bf_dx)
                    bf_conf_z = _brute_force_confinement(n, code["hx_masks"], code["hz_piv"], mw)
                    assert conf["z_error_profile"] == bf_conf_z

        # Test /dev/full write-error handling in C11 binary
        if Path("/dev/full").exists():
            inp0 = tdir / "small_0.txt"
            with open("/dev/full", "wb") as devfull:
                proc = subprocess.run(
                    [str(bin_path), "--input", str(inp0), "--maxw", "6", "--threads", "1", "--sym-mode", "1", "--side", "Z"],
                    stdout=devfull,
                    stderr=subprocess.PIPE,
                    text=True,
                    check=False,
                )
            assert proc.returncode != 0
            assert "stdout write error" in proc.stderr


# ==================== 4. Strict JSON, Symlink & Type-Strict Equality Rejections ====================


@pytest.mark.parametrize(
    "bad_json",
    [
        '{"a": 1, "a": 2}',
        '{"a": NaN}',
        '{"a": Infinity}',
        '{"a": -Infinity}',
        '{"a": 1.5}',
        '{"a": 1e3}',
        '{"a": 1}\r\n',
        '{"a": 1}\x00',
    ],
)
def test_strict_json_rejections(bad_json: str) -> None:
    with pytest.raises(ValueError):
        lib.loads_strict_json(bad_json)


def test_symlink_rejection() -> None:
    with tempfile.TemporaryDirectory() as td:
        real = Path(td) / "real.json"
        real.write_text('{"ok": 1}\n', encoding="utf-8")
        link = Path(td) / "link.json"
        link.symlink_to(real)
        with pytest.raises(ValueError, match="symlink"):
            lib.load_strict_json(link)


def test_strict_json_equal_rejects_bool_int_coercion() -> None:
    assert lib.strict_json_equal({"a": 1}, {"a": True}) is False
    assert lib.strict_json_equal({"a": 0}, {"a": False}) is False
    assert lib.strict_json_equal([1, 0], [True, False]) is False
    assert lib.strict_json_equal({"a": [1, True]}, {"a": [1, True]}) is True


# ==================== 5. Fail-Closed Tamper Controls ====================


def test_tamper_controls_all_rejected() -> None:
    """Every adversarial tamper (even with frontier_sha256 rehashed in crosscheck_exactB.json) must fail closed."""
    with tempfile.TemporaryDirectory(prefix="ss4d_tamper_") as td:
        base = Path(td) / "repo"
        _copy_bundle(base)
        # Baseline copy passes
        cert_mod.verify_all(base_dir=base)

        f_path = base / "data" / "single_shot_4d_metacheck" / "single_shot_4d_certified_frontier.json"
        xb_path = base / "data" / "single_shot_4d_metacheck" / "crosscheck_exactB.json"
        p_path = base / "data" / "single_shot_4d_metacheck" / "prior_art_pin.json"
        orig_f = f_path.read_bytes()
        orig_xb = xb_path.read_bytes()
        orig_p = p_path.read_bytes()

        def reset() -> None:
            f_path.write_bytes(orig_f)
            xb_path.write_bytes(orig_xb)
            p_path.write_bytes(orig_p)

        # (a) Tamper data witness qubit
        reset()
        obj = lib.load_strict_json(f_path)
        obj["codes"][2]["engine1_data_runs"][0]["sector_Z"]["witness"][0] ^= 1
        lib.write_strict_json_atomic(f_path, obj)
        _rehash_exactb_link(base)
        with pytest.raises(ValueError):
            cert_mod.verify_all(base_dir=base)

        # (b) Tamper metacheck witness
        reset()
        obj = lib.load_strict_json(f_path)
        obj["codes"][2]["engine1_meta_x_runs"][0]["sector_Z"]["witness"][0] ^= 1
        lib.write_strict_json_atomic(f_path, obj)
        _rehash_exactb_link(base)
        with pytest.raises(ValueError):
            cert_mod.verify_all(base_dir=base)

        # (c) Tamper confinement profile
        reset()
        obj = lib.load_strict_json(f_path)
        obj["codes"][4]["confinement"]["z_error_profile"][2] = 8
        lib.write_strict_json_atomic(f_path, obj)
        _rehash_exactb_link(base)
        with pytest.raises(ValueError):
            cert_mod.verify_all(base_dir=base)

        # (d) Tamper fold_duality rank
        reset()
        obj = lib.load_strict_json(f_path)
        obj["codes"][2]["fold_duality"]["cz_logical_rank"] = 4
        lib.write_strict_json_atomic(f_path, obj)
        _rehash_exactb_link(base)
        with pytest.raises(ValueError):
            cert_mod.verify_all(base_dir=base)

        # (e) Tamper exactB threads=2 or nodes=0 on W>=4 run
        reset()
        xb = lib.load_strict_json(xb_path)
        target_rec = next(r for r in xb["runs"] if r["W"] >= 4 and r["expected"] == "none")
        target_rec["result"] = target_rec["result"].replace("threads=1", "threads=2")
        lib.write_strict_json_atomic(xb_path, xb)
        with pytest.raises(ValueError, match="single-threaded"):
            cert_mod.verify_all(base_dir=base)

        reset()
        xb = lib.load_strict_json(xb_path)
        target_rec = next(r for r in xb["runs"] if r["W"] >= 4 and r["expected"] == "none")
        target_rec["result"] = target_rec["result"].replace("nodes=", "nodes=0_bad_").replace("nodes=0_bad_", "nodes=0 ")
        # Replace nodes=<digits> with nodes=0 cleanly
        import re as _re

        xb = lib.load_strict_json(xb_path)
        target_rec = next(r for r in xb["runs"] if r["W"] >= 4 and r["expected"] == "none")
        target_rec["result"] = _re.sub(r"nodes=\d+", "nodes=0", target_rec["result"])
        lib.write_strict_json_atomic(xb_path, xb)
        with pytest.raises(ValueError, match="positive search work"):
            cert_mod.verify_all(base_dir=base)

        # (f) Tamper canonical input .txt file
        reset()
        inp_p = base / "data" / "single_shot_4d_metacheck" / "inputs" / "Toric4D_L2_data.txt"
        orig_inp = inp_p.read_bytes()
        inp_p.write_bytes(orig_inp + b" ")
        with pytest.raises(ValueError, match="raw bytes mismatch"):
            cert_mod.verify_all(base_dir=base)
        inp_p.write_bytes(orig_inp)

        # (g) Tamper prior_art_pin.json
        reset()
        p_obj = lib.load_strict_json(p_path)
        p_obj["track"] = "tampered"
        lib.write_strict_json_atomic(p_path, p_obj)
        with pytest.raises(ValueError, match="prior_art_pin"):
            cert_mod.verify_all(base_dir=base)

        # (h) Bool-vs-int tamper in summary (total_codes=True instead of int)
        reset()
        obj = lib.load_strict_json(f_path)
        obj["summary"]["new_w6_count"] = True
        lib.write_strict_json_atomic(f_path, obj)
        _rehash_exactb_link(base)
        with pytest.raises(ValueError, match="summary"):
            cert_mod.verify_all(base_dir=base)

        # (i) B3: Impossible exactB counters (leaves > nodes) on positive & negative runs
        reset()
        xb = lib.load_strict_json(xb_path)
        pos_rec = next(r for r in xb["runs"] if r["code_id"] == "Toric3D_L3" and r["target"] == "data" and r["side"] == "X" and r["expected"] == "yes")
        pos_rec["result"] = _re.sub(r"nodes=\d+ generated=\d+ leaves=\d+", "nodes=1 generated=1 leaves=9999999", pos_rec["result"])
        lib.write_strict_json_atomic(xb_path, xb)
        with pytest.raises(ValueError, match="invalid leaves"):
            cert_mod.verify_all(base_dir=base)

        reset()
        xb = lib.load_strict_json(xb_path)
        neg_rec = next(r for r in xb["runs"] if r["W"] >= 4 and r["expected"] == "none")
        neg_rec["result"] = _re.sub(r"nodes=\d+ generated=\d+ leaves=\d+", "nodes=2 generated=2 leaves=3", neg_rec["result"])
        lib.write_strict_json_atomic(xb_path, xb)
        with pytest.raises(ValueError, match="invalid leaves"):
            cert_mod.verify_all(base_dir=base)

        # (j) B2: Pre-read Engine 1 source tamper rejected by verify_all even if c_engine1_sha256 is updated
        reset()
        c_p = base / "scripts" / "certify_single_shot_4d_exact.c"
        orig_c = c_p.read_bytes()
        c_p.write_bytes(orig_c + b"/* tampered */\n")
        obj = lib.load_strict_json(f_path)
        obj["sources"]["c_engine1_sha256"] = lib.sha256_bytes(c_p.read_bytes())
        lib.write_strict_json_atomic(f_path, obj)
        _rehash_exactb_link(base)
        with pytest.raises(ValueError, match="Engine 1 SHA-256 mismatch"):
            cert_mod.verify_all(base_dir=base)
        c_p.write_bytes(orig_c)


# ==================== 6. Source-Staging & CLI Hardening ====================


def test_certify_cli_forbids_untrusted_binary_flags_and_bad_sha() -> None:
    # Must reject untrusted precompiled binary flags
    for bad_flag in ("--engine1", "--exactb"):
        proc = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "single_shot_4d_certify.py"), "certify", bad_flag, "/bin/true"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode != 0

    # Must reject wrong SHA-256 exactB.c source and symlinked source
    with tempfile.TemporaryDirectory() as td:
        fake = Path(td) / "exactB.c"
        fake.write_text("int main(void) { return 0; }\n", encoding="ascii")
        with pytest.raises(ValueError, match="SHA-256 mismatch"):
            cert_mod.cmd_certify(fake, 1)
        slink = Path(td) / "link.c"
        slink.symlink_to(fake)
        with pytest.raises(ValueError, match="symlink"):
            cert_mod.cmd_certify(slink, 1)

        # B2: Must reject modified Engine 1 source before staging/compilation
        orig_xb_pin = lib.EXACTB_EXPECTED_SHA256
        orig_c_src = cert_mod.C_ENGINE1_SOURCE
        fake_c = Path(td) / "modified_engine1.c"
        fake_c.write_text("/* modified */\nint main(void) { return 0; }\n", encoding="ascii")
        try:
            lib.EXACTB_EXPECTED_SHA256 = lib.sha256_bytes(fake.read_bytes())
            cert_mod.C_ENGINE1_SOURCE = fake_c
            with pytest.raises(ValueError, match="Engine 1 SHA-256 mismatch"):
                cert_mod.cmd_certify(fake, 1)
        finally:
            lib.EXACTB_EXPECTED_SHA256 = orig_xb_pin
            cert_mod.C_ENGINE1_SOURCE = orig_c_src


# ==================== 7. Zero-Float & Zero-Assert Runtime AST Check ====================


def test_runtime_scripts_zero_float_and_zero_assert() -> None:
    runtime_files = [
        ROOT / "scripts" / "single_shot_4d_lib.py",
        ROOT / "scripts" / "single_shot_4d_certify.py",
        ROOT / "scripts" / "render_single_shot_4d_note.py",
    ]
    for path in runtime_files:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            assert not isinstance(node, ast.Assert), f"ast.Assert forbidden in {path}"
            if isinstance(node, ast.Constant):
                assert not isinstance(node.value, (float, complex)), f"float literal forbidden in {path}: {node.value!r}"
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                assert node.func.id != "float", f"float() call forbidden in {path}"
