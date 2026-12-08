"""Comprehensive fail-closed verification suite for Wave 10 Track 15:
Trivariate Tricycle (TT) CSS qLDPC Frontier with Constant-Depth Transversal CCZ.
"""

from __future__ import annotations

import ast
import copy
import itertools
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = ROOT / "scripts"
DATA_DIR = ROOT / "data" / "trivariate_tricycle_ccz"
DOC_NOTE = ROOT / "docs" / "trivariate_tricycle_ccz_note.md"
C_SRC = SCRIPTS_DIR / "certify_tt_ccz_exact.c"

RUNTIME_PY_FILES = [
    SCRIPTS_DIR / "tt_ccz_lib.py",
    SCRIPTS_DIR / "tt_ccz_certify.py",
    SCRIPTS_DIR / "render_tt_ccz_note.py",
]

sys.path.insert(0, str(SCRIPTS_DIR))
import render_tt_ccz_note as note_mod  # noqa: E402
import tt_ccz_certify as cert_mod  # noqa: E402
import tt_ccz_lib as lib  # noqa: E402


@pytest.fixture(scope="module")
def engine1_binary(tmp_path_factory: pytest.TempPathFactory) -> Path:
    build_dir = tmp_path_factory.mktemp("tt_c11_bin")
    bin_path = build_dir / "certify_tt_ccz_exact"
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
        str(C_SRC),
    ]
    env = dict(os.environ, TMPDIR="/var/tmp")
    subprocess.run(cmd, check=True, capture_output=True, text=True, env=env)
    return bin_path


def _brute_force_css_distances(n: int, hx: list[list[int]], hz: list[list[int]]) -> tuple[int, int]:
    """Independent pure-Python exhaustive brute-force distance solver for small n <= 18."""
    hx_m = [sum(1 << q for q in r) for r in hx]
    hz_m = [sum(1 << q for q in r) for r in hz]
    bx = lib.gf2_basis(hx_m)
    bz = lib.gf2_basis(hz_m)

    def solve_side(chk_masks: list[int], own_bas: dict[int, int]) -> int:
        for w in range(1, n + 1):
            for comb in itertools.combinations(range(n), w):
                v = 0
                for q in comb:
                    v |= 1 << q
                if any((v & c).bit_count() & 1 for c in chk_masks):
                    continue
                if not lib.gf2_in_span(v, own_bas):
                    return w
        raise RuntimeError("no logical operator found")

    return solve_side(hx_m, bz), solve_side(hz_m, bx)


# ==================== 1. Live End-to-End Certification & Baseline Verification ====================

def test_live_verify_all_passes() -> None:
    res = cert_mod.verify_all()
    assert len(res["baselines"]) == 11
    assert len(res["records"]) == 8
    assert len(res["exactb"]["runs"]) == 76
    assert res["exactb"]["all_agree"] is True


def test_published_baselines_exact_parameters_and_ccz() -> None:
    res = cert_mod.verify_all()
    by_id = {e["code_id"]: e for e in res["baselines"]}

    expected = {
        "jacob_t1_72_6_12_6": (72, 6, 12, 6, 9, 6, False),
        "jacob_t2_21_3_6_3": (21, 3, 6, 3, 6, 4, True),
        "jacob_t2_36_3_8_4": (36, 3, 8, 4, 6, 4, True),
        "jacob_t2_81_3_15_5": (81, 3, 15, 5, 6, 4, True),
        "jacob_t2_114_3_19_6": (114, 3, 19, 6, 6, 4, True),
        "jacob_t2_210_3_28_7": (210, 3, 28, 7, 6, 4, True),
        "jacob_t3_96_12_8_4": (96, 12, 8, 4, 12, 10, True),
        "jacob_t3_96_24_4_4": (96, 24, 4, 4, 18, 16, True),
        "menon_t1_48_6_8_4": (48, 6, 8, 4, 8, 6, True),
        "menon_t1_108_12_6_4": (108, 12, 6, 4, 10, 8, True),
        "menon_t1_180_12_15_6": (180, 12, 15, 6, 10, 8, True),
    }
    for cid, (n, k, dx, dz, wx, wz, has_ccz) in expected.items():
        e = by_id[cid]
        assert (e["n"], e["k"], e["exact_d_X"], e["exact_d_Z"], e["w_x"], e["w_z"]) == (n, k, dx, dz, wx, wz)
        assert e["rank_m"] > 0
        if has_ccz:
            assert e["ccz_verification"] is not None
            assert e["ccz_verification"]["code_space_preserved"] is True
            assert e["ccz_verification"]["logical_tensor_nonzero_triples"] > 0
            assert e["ccz_verification"]["decoupled_logical_ccz_count"] >= 1
        else:
            assert e["ccz_verification"] is None


def test_frontier_records_mutually_nondominated_and_strictly_beat_baselines() -> None:
    res = cert_mod.verify_all()
    records = res["records"]
    by_id = {e["code_id"]: e for e in res["frontier"]["entries"]}

    # Strict mutual non-dominance in (n, k, d_X, d_Z) alone
    cert_mod.check_frontier_nondominance(records)

    # Exact integer dominance checks (zero floats)
    # 1. tt_72_12_7_4 strictly dominates menon_t1_108_12_6_4 in (n, k, d_X, d_Z)
    assert cert_mod._dominates_nkdd(by_id["tt_72_12_7_4"], by_id["menon_t1_108_12_6_4"])
    # 2. tt_180_12_16_7 strictly dominates menon_t1_180_12_15_6 in BOTH d_Z and d_X on identical group
    assert cert_mod._dominates_nkdd(by_id["tt_180_12_16_7"], by_id["menon_t1_180_12_15_6"])
    # 3. tt_72_12_7_4 beats jacob_t3_96_12_8_4 in kd^2/n (8/3 > 2) and k*dX*dZ/n (14/3 > 4)
    n1, d1 = by_id["tt_72_12_7_4"]["kd2_over_n"]
    n2, d2 = by_id["jacob_t3_96_12_8_4"]["kd2_over_n"]
    assert n1 * d2 > n2 * d1
    # 4. tt_162_24_12_6 beats jacob_t3_96_24_4_4 in kd^2/n (16/3 > 4) and k*dX*dZ/n (32/3 > 4) and weights (12,8) < (18,16)
    a_num, a_den = by_id["tt_162_24_12_6"]["kd2_over_n"]
    b_num, b_den = by_id["jacob_t3_96_24_4_4"]["kd2_over_n"]
    assert a_num * b_den > b_num * a_den
    assert by_id["tt_162_24_12_6"]["w_x"] < by_id["jacob_t3_96_24_4_4"]["w_x"]
    assert by_id["tt_162_24_12_6"]["w_z"] < by_id["jacob_t3_96_24_4_4"]["w_z"]
    # 5. Every record has K_CCZ >= 2 parallel decoupled logical CCZ gates and D == max_qubit_degree
    for r in records:
        ccz = r["ccz_verification"]
        assert ccz["decoupled_logical_ccz_count"] >= 2
        assert ccz["circuit_depth"] == ccz["max_qubit_degree"]


# ==================== 2. Shift-Doubled Trinomial STCP Theorem Verification ====================

def test_shift_doubled_trinomial_stcp_theorem() -> None:
    """Verify our generalized Shift-Doubled STCP construction (a_in = f, a_out = u*f, |f|=3)."""
    dims = (6, 3, 3)
    f = [(0, 0, 0), (4, 0, 2), (0, 1, 2)]
    u = (1, 2, 1)
    uf = [lib.g_add(u, e, dims) for e in f]
    b_in, b_out = [(0, 0, 0)], [(5, 0, 0)]
    c_in, c_out = [(0, 0, 0)], [(1, 2, 2)]
    code = lib.build_tt_chain_complex(dims, sorted(f + uf), sorted(b_in + b_out), sorted(c_in + c_out))
    assert (code["n"], code["k"], code["w_x"], code["w_z"]) == (162, 9, 10, 8)
    shifts = lib.build_ccz_shift_triples(dims, [f, b_in, c_in], [uf, b_out, c_out], "shift_doubled_stcp")
    gates, layers = lib.schedule_ccz_layers(dims, shifts)
    res = lib.verify_ccz_exact(code, gates, layers, check_all_stabilizers=True)
    assert res["code_space_preserved"] is True
    assert res["circuit_depth"] == 18
    assert res["max_qubit_degree"] == 18
    assert res["logical_tensor_nonzero_triples"] > 0


# ==================== 3. Engine 1 C11 Differential Fuzzing, Determinism, & /dev/full ====================

def test_engine1_differential_vs_brute_force(engine1_binary: Path, tmp_path: Path) -> None:
    """Differential test Engine 1 (C11+UBSan) against independent pure-Python brute force."""
    test_codes: list[tuple[str, int, list[list[int]], list[list[int]], list[list[int]]]] = [
        ("steane_7_1_3", 7, [[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]], [[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]], []),
    ]
    for dims, a, b, c in [
        ((5, 1, 1), [(0, 0, 0), (1, 0, 0)], [(0, 0, 0), (2, 0, 0)], [(0, 0, 0), (3, 0, 0)]),
        ((4, 1, 1), [(0, 0, 0), (1, 0, 0)], [(0, 0, 0), (2, 0, 0)], [(0, 0, 0), (3, 0, 0)]),
        ((3, 2, 1), [(0, 0, 0), (1, 0, 0)], [(0, 0, 0), (0, 1, 0)], [(0, 0, 0), (1, 1, 0)]),
    ]:
        cc = lib.build_tt_chain_complex(dims, a, b, c)
        test_codes.append((f"tt_{dims}", cc["n"], cc["hx"], cc["hz"], cc["gens"]))

    for name, n, hx, hz, gens in test_codes:
        bf_dz, bf_dx = _brute_force_css_distances(n, hx, hz)
        inp = tmp_path / f"{name}.txt"
        inp.write_text(lib.format_prover_input(n, hx, hz, gens), encoding="ascii")
        for sym in (0, 1):
            proc = subprocess.run(
                [str(engine1_binary), "--input", str(inp), "--maxw", str(n), "--threads", "2", "--sym-mode", str(sym)],
                check=True,
                capture_output=True,
                text=True,
            )
            out = lib.loads_strict_json(proc.stdout)
            assert out["sector_Z"]["exact_d"] == bf_dz
            assert out["sector_X"]["exact_d"] == bf_dx


def test_engine1_thread_determinism_and_dev_full_rejection(engine1_binary: Path) -> None:
    inp = DATA_DIR / "inputs" / "tt_72_12_7_4.txt"
    r1 = subprocess.run(
        [str(engine1_binary), "--input", str(inp), "--maxw", "10", "--threads", "1", "--sym-mode", "1"],
        check=True,
        capture_output=True,
        text=True,
    )
    r2 = subprocess.run(
        [str(engine1_binary), "--input", str(inp), "--maxw", "10", "--threads", "2", "--sym-mode", "1"],
        check=True,
        capture_output=True,
        text=True,
    )
    j1 = lib.loads_strict_json(r1.stdout)
    j2 = lib.loads_strict_json(r2.stdout)
    assert j1["sector_Z"]["exact_d"] == j2["sector_Z"]["exact_d"] == 4
    assert j1["sector_X"]["exact_d"] == j2["sector_X"]["exact_d"] == 7

    # /dev/full MUST fail closed with non-zero exit status
    with open("/dev/full", "wb") as dev_full:
        rf = subprocess.run(
            [str(engine1_binary), "--input", str(inp), "--maxw", "10", "--threads", "1"],
            stdout=dev_full,
            stderr=subprocess.PIPE,
            check=False,
        )
    assert rf.returncode != 0


def test_engine1_rejects_malformed_inputs(engine1_binary: Path, tmp_path: Path) -> None:
    # Non-commuting H_X and H_Z
    bad1 = tmp_path / "bad_noncomm.txt"
    bad1.write_text("4 1 1 0\n2 0 1\n2 1 2\n", encoding="ascii")
    p1 = subprocess.run([str(engine1_binary), "--input", str(bad1), "--maxw", "4"], capture_output=True, check=False)
    assert p1.returncode != 0

    # Trailing garbage token
    good_text = (DATA_DIR / "inputs" / "jacob_t2_21_3_6_3.txt").read_text(encoding="ascii")
    bad2 = tmp_path / "bad_trailing.txt"
    bad2.write_text(good_text + "999\n", encoding="ascii")
    p2 = subprocess.run([str(engine1_binary), "--input", str(bad2), "--maxw", "8"], capture_output=True, check=False)
    assert p2.returncode != 0


# ==================== 4. Tamper / Mutation Rejection Tests ====================

def test_tamper_ccz_gate_and_schedule_rejected() -> None:
    spec = [s for s in cert_mod.build_code_specs() if s["code_id"] == "tt_72_12_7_4"][0]
    dims = tuple(spec["dims"])
    code = lib.build_tt_chain_complex(dims, spec["A"], spec["B"], spec["C"])
    cs = spec["ccz_spec"]
    shifts = lib.build_ccz_shift_triples(
        dims,
        [lib.normalize_terms(cs["A_in"], dims), lib.normalize_terms(cs["B_in"], dims), lib.normalize_terms(cs["C_in"], dims)],
        [lib.normalize_terms(cs["A_out"], dims), lib.normalize_terms(cs["B_out"], dims), lib.normalize_terms(cs["C_out"], dims)],
        cs["method"],
    )
    gates, layers = lib.schedule_ccz_layers(dims, shifts)

    # 1. Tamper a single CCZ gate -> must fail code-space preservation
    bad_gates = list(gates)
    u, v, w = bad_gates[0]
    bad_gates[0] = ((u + 1) % code["n"], v, w)
    with pytest.raises(ValueError, match="code-space preservation|collision"):
        lib.verify_ccz_exact(code, bad_gates, layers, check_all_stabilizers=True)

    # 2. Tamper layer schedule by merging two layers -> must fail qubit collision check
    bad_layers = [layers[0] + layers[1]] + layers[2:]
    with pytest.raises(ValueError, match="collision"):
        lib.verify_ccz_layer_schedule(code["n"], gates, bad_layers)

    # 3. Drop a gate from schedule -> must fail coverage check
    bad_layers_drop = [layers[0][:-1]] + layers[1:]
    with pytest.raises(ValueError, match="covers"):
        lib.verify_ccz_layer_schedule(code["n"], gates, bad_layers_drop)


def test_tamper_witness_and_exactb_and_strict_json_rejected() -> None:
    spec = [s for s in cert_mod.build_code_specs() if s["code_id"] == "jacob_t2_21_3_6_3"][0]
    code = lib.build_tt_chain_complex(tuple(spec["dims"]), spec["A"], spec["B"], spec["C"])

    # Replacing Z-witness with a Z-stabilizer row must be rejected
    z_stab_row = code["hz"][0]
    with pytest.raises(ValueError, match="stabilizer rowspace"):
        lib.validate_witness(z_stab_row, len(z_stab_row), code["n"], code["hx_masks"], code["bz"], "tamper")

    # Mutating exactB run to NODE-LIMIT or wrong CONCLUSION must be rejected
    bad_xb = {
        "code_id": "jacob_t2_21_3_6_3",
        "side": "Z",
        "mode": "translations",
        "W": 2,
        "expected": "none",
        "found": "none",
        "conclusion": "CONCLUSION: NODE-LIMIT (incomplete)",
        "result": "RESULT side=Z W=2 searched=2 found=none nodes=10 generated=10 leaves=0 threads=1",
        "agrees": True,
    }
    with pytest.raises(ValueError, match="conclusion mismatch"):
        lib.validate_exactb_run(bad_xb, code_id="jacob_t2_21_3_6_3", side="Z", expected_w=2, expected="none", parity=False)

    # Strict JSON must reject duplicate keys, NaN, Infinity, and floats
    for bad_json in ['{"a": 1, "a": 2}', '{"x": NaN}', '{"x": Infinity}', '{"x": 1.5}', '{"x": 1e3}']:
        with pytest.raises(ValueError):
            lib.loads_strict_json(bad_json)


def test_tamper_certificate_copy_rejected(tmp_path: Path) -> None:
    """Tampering a single field in a copied data directory must fail verify_all()."""
    copy_dir = tmp_path / "tt_copy"
    (copy_dir / "inputs").mkdir(parents=True)
    for p in (DATA_DIR / "inputs").iterdir():
        (copy_dir / "inputs" / p.name).write_bytes(p.read_bytes())
    for fname in ("prior_art_pin.json", "tt_ccz_certified_frontier.json", "crosscheck_exactB.json"):
        (copy_dir / fname).write_bytes((DATA_DIR / fname).read_bytes())

    # Unmodified copy passes
    cert_mod.verify_all(data_dir=copy_dir)

    # Tamper exact_d_Z in frontier JSON -> must fail SHA-256 or validator
    doc = lib.load_strict_json(copy_dir / "tt_ccz_certified_frontier.json")
    doc_bad = copy.deepcopy(doc)
    doc_bad["entries"][-1]["exact_d_Z"] += 1
    lib.write_strict_json_atomic(copy_dir / "tt_ccz_certified_frontier.json", doc_bad)
    with pytest.raises(ValueError):
        cert_mod.verify_all(data_dir=copy_dir)


def test_r1_remediation_b1_b3_strict_validation_controls(tmp_path: Path) -> None:
    """Regression coverage for Sol R1 B1 (Jacob v3 Table III/IV) and all B3 strict-type/metadata probes."""
    pin = lib.load_strict_json(DATA_DIR / "prior_art_pin.json")
    t3_by_id = {c["id"]: c for c in pin["jacob_2508_08191_table3_ccz"]}
    t4_by_id = {c["id"]: c for c in pin["jacob_2508_08191_table4_ccz"]}
    assert t3_by_id["jacob_t2_210_3_28_7"]["table"] == "Table III"
    assert t4_by_id["jacob_t3_96_12_8_4"]["table"] == "Table IV"
    assert t4_by_id["jacob_t3_96_24_4_4"]["table"] == "Table IV"

    def _fresh_copy() -> Path:
        cdir = tmp_path / f"probe_{len(list(tmp_path.iterdir()))}"
        (cdir / "inputs").mkdir(parents=True)
        for p in (DATA_DIR / "inputs").iterdir():
            (cdir / "inputs" / p.name).write_bytes(p.read_bytes())
        for fname in ("prior_art_pin.json", "tt_ccz_certified_frontier.json", "crosscheck_exactB.json"):
            (cdir / fname).write_bytes((DATA_DIR / fname).read_bytes())
        return cdir

    def _write_frontier_and_rehash_xb(cdir: Path, doc: dict) -> None:
        lib.write_strict_json_atomic(cdir / "tt_ccz_certified_frontier.json", doc)
        xb = lib.load_strict_json(cdir / "crosscheck_exactB.json")
        xb["certificate_sha256"] = lib.sha256_bytes((cdir / "tt_ccz_certified_frontier.json").read_bytes())
        lib.write_strict_json_atomic(cdir / "crosscheck_exactB.json", xb)

    # B3.1: engine1_runs[0].sector_X.levels[0].w = True (bool-as-int)
    c1 = _fresh_copy()
    d1 = lib.load_strict_json(c1 / "tt_ccz_certified_frontier.json")
    d1["entries"][0]["engine1_runs"][0]["sector_X"]["levels"][0]["w"] = True
    _write_frontier_and_rehash_xb(c1, d1)
    with pytest.raises(ValueError, match="malformed level"):
        cert_mod.verify_all(data_dir=c1)

    # B3.2a: decoupled_logical_ccz_count = True on jacob_t3_96_24_4_4
    c2 = _fresh_copy()
    d2 = lib.load_strict_json(c2 / "tt_ccz_certified_frontier.json")
    for e in d2["entries"]:
        if e["code_id"] == "jacob_t3_96_24_4_4":
            e["ccz_verification"]["decoupled_logical_ccz_count"] = True
    _write_frontier_and_rehash_xb(c2, d2)
    with pytest.raises(ValueError, match="live CCZ verification"):
        cert_mod.verify_all(data_dir=c2)

    # B3.2b: False in place of logical index 0 in a CCZ triple on jacob_t2_21_3_6_3
    c3 = _fresh_copy()
    d3 = lib.load_strict_json(c3 / "tt_ccz_certified_frontier.json")
    for e in d3["entries"]:
        if e["code_id"] == "jacob_t2_21_3_6_3":
            e["ccz_verification"]["decoupled_logical_ccz_triples"][0][0] = False
    _write_frontier_and_rehash_xb(c3, d3)
    with pytest.raises(ValueError, match="live CCZ verification"):
        cert_mod.verify_all(data_dir=c3)

    # B3.3: tampered exactB repository, commit, and run_count
    for field, bad_val, subkey in (
        ("program", "https://example.invalid/wrong", "repository"),
        ("program", "0" * 40, "commit"),
        ("run_count", 1, None),
    ):
        cx = _fresh_copy()
        xb = lib.load_strict_json(cx / "crosscheck_exactB.json")
        if subkey is not None:
            xb[field][subkey] = bad_val
        else:
            xb[field] = bad_val
        lib.write_strict_json_atomic(cx / "crosscheck_exactB.json", xb)
        with pytest.raises(ValueError):
            cert_mod.verify_all(data_dir=cx)

    # B3.4a: tampered toric_3d_savings_ratio = [1, 1]
    c4 = _fresh_copy()
    d4 = lib.load_strict_json(c4 / "tt_ccz_certified_frontier.json")
    for e in d4["entries"]:
        if e["code_id"] == "tt_72_12_7_4":
            e["toric_3d_savings_ratio"] = [1, 1]
    _write_frontier_and_rehash_xb(c4, d4)
    with pytest.raises(ValueError, match="toric_3d_savings_ratio"):
        cert_mod.verify_all(data_dir=c4)

    # B3.4b: tampered records_mutually_nondominated_nkdd = False
    c5 = _fresh_copy()
    d5 = lib.load_strict_json(c5 / "tt_ccz_certified_frontier.json")
    d5["records_mutually_nondominated_nkdd"] = False
    _write_frontier_and_rehash_xb(c5, d5)
    with pytest.raises(ValueError, match="records_mutually_nondominated_nkdd"):
        cert_mod.verify_all(data_dir=c5)

    # B1 (forged published_ref added to a frontier record must be rejected)
    c6 = _fresh_copy()
    d6 = lib.load_strict_json(c6 / "tt_ccz_certified_frontier.json")
    for e in d6["entries"]:
        if e["code_id"] == "tt_72_12_7_4":
            e["published_ref"] = "Forged external reference"
    _write_frontier_and_rehash_xb(c6, d6)
    with pytest.raises(ValueError, match="published_ref mismatch"):
        cert_mod.verify_all(data_dir=c6)

    # B2 & N3: every GFM table in the rendered note has consistent pipe column counts, and Section 3 renders true STCP A_in/B_in/C_in
    note_text = DOC_NOTE.read_text(encoding="utf-8") if DOC_NOTE.exists() else note_mod.render_note(cert_mod.verify_all())
    note_lines = note_text.splitlines()
    table_block: list[str] = []
    for ln in note_lines + [""]:
        if ln.startswith("|"):
            table_block.append(ln)
        elif table_block:
            col_counts = [row.count("|") for row in table_block]
            assert len(set(col_counts)) == 1, f"Inconsistent GFM table pipe counts: {col_counts} in {table_block[0]}"
            table_block = []
    assert "(canonical cup)" not in note_text
    assert "`1 + x^17; 1 + x^17; 1`" in note_text
    assert "`1 + x; 1 + x^5y^2z^2; 1 + x^3z`" in note_text


# ==================== 5. Zero-Assert, Zero-Float, Renderer --check, & Package Hygiene ====================

def test_zero_assert_and_zero_float_in_runtime_python() -> None:
    for path in RUNTIME_PY_FILES:
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            assert not isinstance(node, ast.Assert), f"ast.Assert found in {path}:{getattr(node, 'lineno', 0)}"
            if isinstance(node, ast.Constant):
                assert not isinstance(node.value, (float, complex)), f"float literal in {path}:{getattr(node, 'lineno', 0)}"
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                assert node.func.id != "float", f"float() call in {path}:{getattr(node, 'lineno', 0)}"


def test_zero_floats_in_all_committed_json() -> None:
    for jpath in sorted(DATA_DIR.glob("*.json")):
        # load_strict_json rejects every float literal, NaN/Inf, and duplicate key!
        lib.load_strict_json(jpath)


def test_deterministic_note_renderer_check() -> None:
    proc = subprocess.run(
        [sys.executable, "-O", "-W", "error", str(SCRIPTS_DIR / "render_tt_ccz_note.py"), "--check"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    target_note = note_mod.OUT_NOTE if note_mod.OUT_NOTE.exists() else note_mod.OUT_NOTE.with_suffix(".pdf")
    assert target_note.is_file() and not target_note.is_symlink()
    if target_note.suffix == ".pdf":
        assert target_note.read_bytes().startswith(b"%PDF-")


def test_package_hygiene_no_host_or_temp_or_sanitizer_leaks() -> None:
    forbidden_res = [
        re.compile(r"/home/[A-Za-z0-9_.-]+"),
        re.compile(r"/Users/[A-Za-z0-9_.-]+"),
        re.compile(r"/var/tmp"),
        re.compile(r"/tmp/"),
        re.compile(r"LD_PRELOAD"),
        re.compile(r"DYLD_"),
        re.compile(r"AddressSanitizer"),
        re.compile(r"UndefinedBehaviorSanitizer"),
        re.compile(r"fsanitize"),
    ]
    targets = ([DOC_NOTE] if DOC_NOTE.exists() else []) + sorted(DATA_DIR.glob("*.json")) + sorted((DATA_DIR / "inputs").glob("*.txt"))
    for path in targets:
        text = path.read_text(encoding="utf-8")
        for pat in forbidden_res:
            assert pat.search(text) is None, f"hygiene leak {pat.pattern!r} found in {path}"
