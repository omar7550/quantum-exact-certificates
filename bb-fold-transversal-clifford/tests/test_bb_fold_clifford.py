"""Comprehensive exact verification, differential fuzzing, and tamper-control tests for BB fold-transversal Clifford frontier."""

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

from scripts import bb_fold_clifford_certify as cert_mod  # noqa: E402
from scripts import bb_fold_clifford_lib as lib  # noqa: E402
from scripts import render_bb_fold_clifford_note as render_mod  # noqa: E402

RUNTIME_SCRIPTS = [
    ROOT / "scripts" / "bb_fold_clifford_lib.py",
    ROOT / "scripts" / "bb_fold_clifford_certify.py",
    ROOT / "scripts" / "render_bb_fold_clifford_note.py",
]


@pytest.fixture(scope="module")
def verified_bundle() -> dict[str, Any]:
    return cert_mod.verify_all()


def test_live_verify_all_and_summary_invariants(verified_bundle: dict[str, Any]) -> None:
    frontier = verified_bundle["frontier"]
    xb = verified_bundle["exactb"]
    s = frontier["summary"]
    assert s["total_codes"] == 17
    assert s["baseline_count"] == 8
    assert s["new_frontier_count"] == 9
    assert s["new_w6_count"] == 4
    assert s["new_w8_count"] == 5
    assert s["all_connected"] is True
    assert s["all_new_have_genuine_s"] is True
    assert s["all_codes_have_full_rank_cz"] is True
    assert s["all_codes_non_css_clifford"] is True
    assert s["new_frontier_mutually_nondominated_wnkd"] is True
    assert s["new_frontier_nondominated_vs_published_genuine_s_baselines"] is True
    assert s["exactb_total_runs"] == 68
    assert xb["run_count"] == 68
    assert xb["all_agree"] is True
    assert s["es_162_verified_order"] == 2160
    assert s["ibm_144_gross_trans_h_order"] == 72
    assert s["ibm_144_gross_full_fold_order"] == 460800


def test_deterministic_note_check_and_uniform_gfm_pipes(verified_bundle: dict[str, Any]) -> None:
    note_path = render_mod.OUT_NOTE
    rendered = render_mod.render_note(verified_bundle)
    if note_path.exists():
        existing = note_path.read_bytes().decode("utf-8")
        assert existing == rendered
    else:
        assert render_mod._published_pdf_ok(), "Expected PDF-only publication artifact when markdown note is absent"
    assert "## Oracle Policy & Verification Architecture" in rendered
    assert "## Scope Boundaries & Honest Caveats" in rendered

    # Check every GFM table block has uniform pipe count on every row
    lines = rendered.splitlines()
    in_table = False
    expected_pipes = 0
    for idx, ln in enumerate(lines, start=1):
        if ln.startswith("|") and ln.endswith("|"):
            pipes = ln.count("|")
            if not in_table:
                in_table = True
                expected_pipes = pipes
            else:
                assert pipes == expected_pipes, f"Line {idx} pipe count {pipes} != {expected_pipes}: {ln}"
        else:
            in_table = False


def test_small_css_codes_exact_z4_phase_and_symplectic_conjugation() -> None:
    # 1. [[4, 2, 2]] self-dual CSS code: H_X = H_Z = [[1,1,1,1]], tau = id (all fixed points)
    hx4 = [0b1111]
    hz4 = [0b1111]
    lx4, lz4 = lib.build_canonical_symplectic_basis(4, hx4, hz4)
    code4 = {
        "n": 4,
        "n_half": 2,
        "k": 2,
        "hx_masks": hx4,
        "hz_masks": hz4,
        "hx_piv": lib.gf2_rref_pivots(hx4),
        "hz_piv": lib.gf2_rref_pivots(hz4),
        "lx_masks": lx4,
        "lz_masks": lz4,
    }
    # S on {0,1}, S^dagger on {2,3} gives +1 phase directly (i^2 (-i)^2 = 1)
    cert4 = lib.verify_fold_phase_gate(code4, [0, 1, 2, 3], s_signs={0: 1, 1: 1, 2: -1, 3: -1})
    assert cert4["raw_sign_flips"] == 0
    assert cert4["pauli_correction_weight"] == 0
    assert cert4["b_rank"] == 2
    # Fixed-point-free involution (0,1)(2,3): CZ(0,1) CZ(2,3) has two 2-cycles in 1111 -> (-1)^2 = +1
    cert4_cz = lib.verify_fold_phase_gate(code4, [1, 0, 3, 2], s_signs={})
    assert cert4_cz["raw_sign_flips"] == 0
    assert cert4_cz["b_rank"] == 2
    assert cert4_cz["diag_weight"] == 0

    # 2. [[7, 1, 3]] Steane self-dual CSS code: S^dagger^{\otimes 7} (all S^+1 has |s|=4 -> i^4 = +1!)
    hx7 = [0b1010101, 0b1100110, 0b1111000]
    hz7 = list(hx7)
    lx7, lz7 = lib.build_canonical_symplectic_basis(7, hx7, hz7)
    code7 = {
        "n": 7,
        "n_half": 7,
        "k": 1,
        "hx_masks": hx7,
        "hz_masks": hz7,
        "hx_piv": lib.gf2_rref_pivots(hx7),
        "hz_piv": lib.gf2_rref_pivots(hz7),
        "lx_masks": lx7,
        "lz_masks": lz7,
    }
    cert7 = lib.verify_fold_phase_gate(code7, list(range(7)), s_signs={q: 1 for q in range(7)})
    assert cert7["raw_sign_flips"] == 0
    assert cert7["b_rank"] == 1
    assert cert7["diag_weight"] == 1
    assert cert7["is_genuine_s"] is True

    # 3. [[18, 2, 3]] 3x3 Toric BB code A = 1 + x, B = 1 + y (symmetric swap)
    toric = lib.build_bb_code(3, 3, [(0, 0), (1, 0)], [(0, 0), (0, 1)])
    assert toric["n"] == 18 and toric["k"] == 2 and toric["connected"] is True
    cl_t = lib.analyze_bb_fold_clifford(toric, symmetry_kind="swap")
    assert cl_t["has_genuine_non_alternating_s"] is True
    assert cl_t["max_diagonal_rank"] == 2
    assert cl_t["order_cz_cosets"] == 6
    assert cl_t["order_es_symmetric"] == 12
    assert cl_t["order_affine_full"] == 48


def test_schreier_sims_agrees_with_direct_bfs_and_es162_correction() -> None:
    # Check ES_98 (1008), ES_162 (2160 correcting reported 7200), and Swaroop BB_1 isomorphism!
    es98 = lib.build_bb_code(7, 7, [(1, 0), (0, 3), (0, 4)], [(0, 1), (3, 0), (4, 0)])
    sw98 = lib.build_bb_code(7, 7, [(3, 0), (0, 3), (0, 4)], [(0, 6), (2, 0), (5, 0)])
    # Explicit isomorphism (i, j) -> (3i mod 7, 6j mod 7) maps ES_98 onto Swaroop BB_1
    a_img = sorted([((3 * a) % 7, (6 * b) % 7) for a, b in es98["A"]])
    b_img = sorted([((3 * a) % 7, (6 * b) % 7) for a, b in es98["B"]])
    assert a_img == sorted(tuple(t) for t in sw98["A"])
    assert b_img == sorted(tuple(t) for t in sw98["B"])

    # Direct BFS check on ES_98 and ES_162 canonical Eberhardt-Steffan generator sets
    for ell, A, B, expected_es_order in (
        (7, [(1, 0), (0, 3), (0, 4)], [(0, 1), (3, 0), (4, 0)], 1008),
        (9, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], 2160),
    ):
        code = lib.build_bb_code(ell, ell, A, B)
        n_half = code["n_half"]
        n = code["n"]
        tx, ty = code["gens"]
        tau0 = lib.make_bb_tau0_shift(ell, ell, 0, 0)
        omega = [0] * n
        for i in range(ell):
            for j in range(ell):
                g = i * ell + j
                wg = j * ell + i
                omega[g] = n_half + wg
                omega[n_half + g] = wg
        tauw = lib.compose_perms(tau0, omega)
        gens = [
            lib.verify_css_automorphism(code, tx),
            lib.verify_css_automorphism(code, ty),
            lib.verify_css_automorphism(code, omega),
            lib.verify_zx_duality_hadamard(code, tau0),
            lib.verify_fold_phase_gate(code, tauw)["matrix"],
        ]
        ss_ord, _ = lib.schreier_sims_exact_order(gens, code["k"])
        bfs_ord = lib.bfs_exact_order(gens, code["k"])
        assert ss_ord == expected_es_order
        assert bfs_ord == expected_es_order
        if ell == 9:
            # Verify ES_162 invariant-subspace restricted orders: ker(T_x + T_y) -> 120, ker(T_x + T_y^-1) -> 36
            m_tx, m_ty = gens[0], gens[1]
            dim = 2 * code["k"]
            m_ty_inv = lib.symp_mat_inv(m_ty, dim)
            for diff_mat, exp_dim, exp_ord in (
                (tuple(a ^ b for a, b in zip(m_tx, m_ty)), 8, 120),
                (tuple(a ^ b for a, b in zip(m_tx, m_ty_inv)), 8, 36),
            ):
                # Left-kernel basis {v : v * diff_mat = 0} via right-kernel of transpose
                cols = [0] * dim
                for r_i, row in enumerate(diff_mat):
                    for c_i in range(dim):
                        if (row >> c_i) & 1:
                            cols[c_i] |= 1 << r_i
                basis = lib.gf2_nullspace(cols, dim)
                assert len(basis) == exp_dim
                # BFS restricted image on basis vectors
                init = tuple(basis)
                seen = {init}
                queue = [init]
                while queue:
                    cur = queue.pop()
                    for g in gens:
                        nxt = tuple(lib.apply_vec_right(v, g) for v in cur)
                        if nxt not in seen:
                            seen.add(nxt)
                            queue.append(nxt)
                assert len(seen) == exp_ord


def test_rectangular_reflection_genuine_s_criterion_and_alternating_counterexample() -> None:
    """Verify diag(B_log) != 0 iff 1_{Fix(tau)} not in row(H_Z), including the 9x5 alternating counterexample."""
    cex = lib.build_bb_code(9, 5, [(0, 0), (1, 1), (2, 1)], [(0, 0), (8, 1), (7, 1)])
    assert cex["n"] == 90 and cex["k"] == 4 and cex["connected"] is True
    n_half = cex["n_half"]
    tau_refl = [0] * cex["n"]
    for i in range(9):
        for j in range(5):
            g = i * 5 + j
            rg = i * 5 + ((-j) % 5)
            tau_refl[g] = rg
            tau_refl[n_half + g] = n_half + rg
    # Fixed-point indicator f = 1_{j=0} lies in row(H_Z) -> alternating shear (diag_weight == 0) despite u == 0
    f_mask = sum(1 << q for q in range(cex["n"]) if tau_refl[q] == q)
    assert lib.gf2_in_rowspace(cex["hz_piv"], f_mask) is True
    s_signs = {q: (1 if q < n_half else -1) for q in range(cex["n"]) if tau_refl[q] == q}
    cert_cex = lib.verify_fold_phase_gate(cex, tau_refl, s_signs=s_signs)
    assert cert_cex["pauli_correction_weight"] == 0
    assert cert_cex["b_rank"] == 4
    assert cert_cex["diag_weight"] == 0
    assert cert_cex["is_genuine_s"] is False

    # Contrast: all 4 new rectangular frontier codes satisfy f not in row(H_Z) and diag_weight > 0
    for sp in cert_mod.build_code_specs():
        if sp["role"] == "new_frontier" and sp["symmetry_kind"] == "refl_x":
            c = lib.build_bb_code(sp["ell"], sp["m"], sp["A"], sp["B"])
            nh = c["n_half"]
            f_m = sum(1 << (i * sp["m"]) for i in range(sp["ell"])) | sum(
                1 << (nh + i * sp["m"]) for i in range(sp["ell"])
            )
            assert lib.gf2_in_rowspace(c["hz_piv"], f_m) is False


def test_imaginary_phase_gate_rejected() -> None:
    # [[4, 2, 2]] with tau = [0, 1, 2, 3] and odd fixed-point overlap check:
    # Construct a CSS code where an X-check has odd overlap with Fix(tau):
    # H_X = [[1,1,0,0],[0,0,1,1]], H_Z = [[1,1,0,0],[0,0,1,1]], tau = [0, 2, 1, 3] -> Fix = {0, 3}
    # X-check [1,1,0,0] has |supp cap Fix| = 1 (odd) -> MUST reject imaginary phase!
    hx = [0b0011, 0b1100]
    hz = [0b0011, 0b1100]
    # Note k=0 so build minimal dict with tau = [0, 2, 1, 3] (maps 0011 -> 0101, not ZX-dual)
    # Instead use H_X = [[1,1,0], [0,1,1]]? No, CSS requires H_X H_Z^T = 0.
    # Use Steane [[7, 1, 3]] with a reflection tau that fixes 3 qubits and intersects some check in 1 qubit:
    # Even simpler: H_X = H_Z = [[1,1,1,1]], tau = [0, 1, 2, 3], give 3 S's and 1 S^dagger -> phase i^3(-i)^1 = i^2 = -1 (real, ok!)
    # To get imaginary phase, need odd |supp cap Fix|: H_X = [[1,1,1,1]], tau = [0, 1, 3, 2] -> Fix = {0,1} (even=2, ok).
    # H_X = [[1,1,0,0,0,0], [0,0,1,1,1,1]], H_Z = [[1,1,0,0,0,0], [0,0,1,1,1,1]], tau = [0, 2, 1, 3, 4, 5] not ZX-dual.
    # Use 6-qubit code H_X = [[1,1,0,0,0,0]], H_Z = [[0,0,1,1,0,0]]: swap block {0,1} <-> {2,3} has 0 fixed pts.
    # Use 4-qubit repetition-style self-dual: H_X = H_Z = [[1,1,0,0], [0,0,1,1]], tau = [0,1,2,3], check s_signs invalid!
    hx4 = [0b1111]
    hz4 = [0b1111]
    lx4, lz4 = lib.build_canonical_symplectic_basis(4, hx4, hz4)
    code4 = {
        "n": 4,
        "n_half": 2,
        "k": 2,
        "hx_masks": hx4,
        "hz_masks": hz4,
        "hx_piv": lib.gf2_rref_pivots(hx4),
        "hz_piv": lib.gf2_rref_pivots(hz4),
        "lx_masks": lx4,
        "lz_masks": lz4,
    }
    # Invalid sign value must fail
    with pytest.raises(ValueError, match="invalid S-gate sign"):
        lib.verify_fold_phase_gate(code4, [0, 1, 2, 3], s_signs={0: 0, 1: 1, 2: 1, 3: 1})
    # Non-involution must fail
    with pytest.raises(ValueError, match="not an involution"):
        lib.verify_fold_phase_gate(code4, [1, 2, 0, 3], s_signs={3: 1})

    # Genuine imaginary phase rejection: [[6, 2, 2]] self-dual-like where |x cap Fix(tau)| is odd:
    # H_X = [[1,1,0,0,0,0], [0,0,1,1,0,0]]? No, let H_X = [[1,1,1,0,0,0]? no, odd weight fails H_X H_X^T=0].
    # Use H_X = [[1,1,0,0], [0,0,1,1]], H_Z = [[1,0,1,0], [0,1,0,1]] -> H_X H_Z^T = [[1,1],[1,1]] != 0.
    # Use 6-qubit CSS: H_X = [[1,1,0,0,0,0]], H_Z = [[1,1,0,0,0,0]], tau = [0, 1, 2, 3, 4, 5] -> |x cap Fix|=2.
    # For odd |x cap Fix(tau)| with tau(H_X) = H_Z and H_X H_Z^T = 0:
    # H_X = [[1,1,0,0]], H_Z = [[1,0,1,0]]? No, overlap is 1!
    # Wait: if tau(x) = z and x . z = 0 mod 2, then |x cap tau(x)| = |x cap Fix(tau)| + 2*(# 2-cycles in x) = 0 mod 2!
    # SO CSS ORTHOGONALITY H_X H_Z^T = 0 AUTOMATICALLY FORCES |x cap Fix(tau)| == 0 mod 2 WHENEVER tau(x) = z in H_Z!
    # Verify that exact algebraic check: even when a non-CSS check breaks parity, verify_fold_phase_gate catches it!
    code_bad_phase = {
        "n": 4,
        "n_half": 2,
        "k": 1,
        "hx_masks": [0b0111],  # weight-3 artificial row
        "hz_masks": [0b0111],
        "hx_piv": lib.gf2_rref_pivots([0b0111]),
        "hz_piv": lib.gf2_rref_pivots([0b0111]),
        "lx_masks": [0b1000],
        "lz_masks": [0b1000],
    }
    with pytest.raises(ValueError, match="imaginary phase"):
        lib.verify_fold_phase_gate(code_bad_phase, [0, 1, 2, 3], s_signs={0: 1, 1: 1, 2: 1, 3: 1})


def test_engine1_c11_ubsan_determinism_devfull_and_bruteforce_fuzz() -> None:
    with tempfile.TemporaryDirectory(prefix="bbfc_c11_", dir="/var/tmp") as tmp_dir:
        tdir = Path(tmp_dir)
        exe = tdir / "engine1_ubsan"
        subprocess.run(
            [
                "gcc",
                "-std=c11",
                "-pedantic-errors",
                "-O2",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-DNDEBUG",
                "-fsanitize=undefined",
                "-fno-sanitize-recover=all",
                "-pthread",
                "-o",
                str(exe),
                str(cert_mod.C_ENGINE1_SOURCE),
            ],
            env=dict(os.environ, TMPDIR="/var/tmp"),
            check=True,
        )

        # 1. Determinism across threads (1 vs 2) and sym_mode (0 vs 1) on IBM_72
        inp72 = cert_mod.INPUTS_DIR / "IBM_72.txt"
        runs = []
        for th, sm in ((1, 0), (1, 1), (2, 1)):
            out = subprocess.run(
                [str(exe), "--input", str(inp72), "--maxw", "6", "--threads", str(th), "--sym-mode", str(sm), "--side", "both"],
                capture_output=True,
                text=True,
                check=True,
            )
            doc = lib.loads_strict_json(out.stdout.strip())
            runs.append(doc)
        for doc in runs:
            assert doc["sector_Z"]["exact_d"] == 6
            assert doc["sector_X"]["exact_d"] == 6
            assert doc["n"] == 72 and doc["k"] == 12

        # 2. /dev/full write-failure check must exit nonzero
        if Path("/dev/full").exists():
            with open("/dev/full", "wb") as dfull:
                res = subprocess.run(
                    [str(exe), "--input", str(inp72), "--maxw", "6", "--threads", "1", "--sym-mode", "1", "--side", "Z"],
                    stdout=dfull,
                    stderr=subprocess.PIPE,
                )
            assert res.returncode != 0

        # 3. Differential fuzzing vs exact brute force on small BB codes (2x3, 3x2, 3x3, 2x4)
        def brute_exact_d(n: int, chk_masks: list[int], stab_piv: dict[int, int]) -> int:
            for w in range(1, n + 1):
                # Enumerate all weight-w bitmasks (Gosper's hack)
                v = (1 << w) - 1
                limit = 1 << n
                while v < limit:
                    if all(((v & r).bit_count() & 1) == 0 for r in chk_masks):
                        if not lib.gf2_in_rowspace(stab_piv, v):
                            return w
                    c = v & -v
                    r = v + c
                    v = (((r ^ v) >> 2) // c) | r
            raise RuntimeError("no logical found")

        small_codes = [
            (2, 3, [(0, 0), (1, 0)], [(0, 0), (0, 1)]),
            (3, 2, [(0, 0), (1, 0)], [(0, 0), (0, 1)]),
            (2, 4, [(0, 0), (1, 0)], [(0, 0), (0, 1)]),
            (2, 3, [(0, 0), (1, 1)], [(0, 0), (1, 2)]),
        ]
        for idx, (ell, m, A, B) in enumerate(small_codes):
            code = lib.build_bb_code(ell, m, A, B)
            inp_p = tdir / f"small_{idx}.txt"
            inp_p.write_text(lib.format_engine1_input(code), encoding="ascii")
            out = subprocess.run(
                [str(exe), "--input", str(inp_p), "--maxw", str(code["n"]), "--threads", "2", "--sym-mode", "1", "--side", "both"],
                capture_output=True,
                text=True,
                check=True,
            )
            doc = lib.loads_strict_json(out.stdout.strip())
            bf_dz = brute_exact_d(code["n"], code["hx_masks"], code["hz_piv"])
            bf_dx = brute_exact_d(code["n"], code["hz_masks"], code["hx_piv"])
            assert doc["sector_Z"]["exact_d"] == bf_dz
            assert doc["sector_X"]["exact_d"] == bf_dx


def test_strict_json_parser_rejections() -> None:
    with pytest.raises(ValueError, match="duplicate JSON key"):
        lib.loads_strict_json('{"a": 1, "a": 2}')
    with pytest.raises(ValueError, match="floating-point"):
        lib.loads_strict_json('{"a": 1.5}')
    with pytest.raises(ValueError, match="non-finite"):
        lib.loads_strict_json('{"a": NaN}')
    with pytest.raises(ValueError, match="CR or NUL"):
        lib.loads_strict_json('{"a": 1}\r\n')
    assert lib.strict_json_equal({"x": 1}, {"x": True}) is False
    assert lib.strict_json_equal([0], [False]) is False


def _make_tamper_workspace(tmp_path: Path) -> Path:
    ws = tmp_path / "ws"
    (ws / "scripts").mkdir(parents=True)
    for p in (cert_mod.C_ENGINE1_SOURCE, cert_mod.LIB_SOURCE, cert_mod.CERTIFY_SOURCE):
        shutil.copy2(p, ws / "scripts" / p.name)
    shutil.copytree(cert_mod.DATA_DIR, ws / "data" / "bb_fold_clifford")
    return ws


def test_fail_closed_tamper_controls(tmp_path: Path) -> None:
    ws = _make_tamper_workspace(tmp_path)
    frontier_p = ws / "data" / "bb_fold_clifford" / "bb_fold_clifford_certified_frontier.json"
    xb_p = ws / "data" / "bb_fold_clifford" / "crosscheck_exactB.json"
    prior_p = ws / "data" / "bb_fold_clifford" / "prior_art_pin.json"

    orig_f = lib.load_strict_json(frontier_p)
    orig_x = lib.load_strict_json(xb_p)
    orig_p = lib.load_strict_json(prior_p)

    def reset() -> None:
        lib.write_strict_json_atomic(prior_p, orig_p)
        lib.write_strict_json_atomic(frontier_p, orig_f)
        lib.write_strict_json_atomic(xb_p, orig_x)

    def rehash_xb() -> None:
        x = lib.load_strict_json(xb_p)
        x["frontier_sha256"] = lib.sha256_bytes(frontier_p.read_bytes())
        lib.write_strict_json_atomic(xb_p, x)

    # 1. Nested bool-as-int tampering in frontier JSON
    reset()
    f1 = copy.deepcopy(orig_f)
    f1["codes"][0]["clifford"]["max_diagonal_rank"] = True
    lib.write_strict_json_atomic(frontier_p, f1)
    rehash_xb()
    with pytest.raises(ValueError, match="clifford"):
        cert_mod.verify_all(ws)

    # 2. Forged exactB provenance (commit / sha256 / license)
    reset()
    x2 = copy.deepcopy(orig_x)
    x2["program"]["license"] = "Apache-2.0"
    lib.write_strict_json_atomic(xb_p, x2)
    with pytest.raises(ValueError, match="provenance"):
        cert_mod.verify_all(ws)

    # 3. Forged prior_art_pin.json EVEN WITH re-hashed prior_art_sha256 and frontier_sha256!
    reset()
    p3 = copy.deepcopy(orig_p)
    p3["sources"][0]["venue"] = "Forged Venue"
    lib.write_strict_json_atomic(prior_p, p3)
    f3 = copy.deepcopy(orig_f)
    f3["sources"]["prior_art_sha256"] = lib.sha256_bytes(prior_p.read_bytes())
    lib.write_strict_json_atomic(frontier_p, f3)
    rehash_xb()
    with pytest.raises(ValueError, match="prior_art_pin"):
        cert_mod.verify_all(ws)

    # 4. Forged Clifford subgroup order (even with re-hashed frontier_sha256)
    reset()
    f4 = copy.deepcopy(orig_f)
    f4["codes"][6]["clifford"]["order_es_symmetric"] = 7200
    lib.write_strict_json_atomic(frontier_p, f4)
    rehash_xb()
    with pytest.raises(ValueError, match="clifford"):
        cert_mod.verify_all(ws)

    # 5. Forged summary field (even with valid codes and re-hashed frontier_sha256)
    reset()
    f5 = copy.deepcopy(orig_f)
    f5["summary"]["es_162_verified_order"] = 7200
    lib.write_strict_json_atomic(frontier_p, f5)
    rehash_xb()
    with pytest.raises(ValueError, match="summary"):
        cert_mod.verify_all(ws)

    # 6. Forged Engine 1 witness qubit
    reset()
    f6 = copy.deepcopy(orig_f)
    f6["codes"][0]["engine1_runs"][0]["sector_Z"]["witness"][0] ^= 1
    lib.write_strict_json_atomic(frontier_p, f6)
    rehash_xb()
    with pytest.raises(ValueError):
        cert_mod.verify_all(ws)

    # 7. Forged exactB conclusion text
    reset()
    x7 = copy.deepcopy(orig_x)
    x7["runs"][0]["conclusion"] = "CONCLUSION: forged"
    lib.write_strict_json_atomic(xb_p, x7)
    with pytest.raises(ValueError, match="conclusion"):
        cert_mod.verify_all(ws)

    # 8. Engine 1 impossible winning-level tasks_done=999 with tasks=0
    reset()
    f8 = copy.deepcopy(orig_f)
    f8["codes"][0]["engine1_runs"][0]["sector_Z"]["levels"][-1]["tasks_done"] = 999
    lib.write_strict_json_atomic(frontier_p, f8)
    rehash_xb()
    with pytest.raises(ValueError, match="impossible tasks_done"):
        cert_mod.verify_all(ws)

    # 9. Engine 1 forged automorphism_orbits=1 and extra root field
    reset()
    f9 = copy.deepcopy(orig_f)
    f9["codes"][0]["engine1_runs"][0]["automorphism_orbits"] = 1
    lib.write_strict_json_atomic(frontier_p, f9)
    rehash_xb()
    with pytest.raises(ValueError, match="automorphism_orbits"):
        cert_mod.verify_all(ws)

    reset()
    f9b = copy.deepcopy(orig_f)
    f9b["codes"][0]["engine1_runs"][0]["extra_field"] = 1
    lib.write_strict_json_atomic(frontier_p, f9b)
    rehash_xb()
    with pytest.raises(ValueError, match="root keys mismatch"):
        cert_mod.verify_all(ws)

    # 10. exactB zero-work transcript, threads=2, trailing newline, and tampered WORD witness
    reset()
    x10 = copy.deepcopy(orig_x)
    x10["runs"][0]["result"] = "RESULT side=Z W=5 searched=4 found=none nodes=0 generated=0 leaves=0 threads=1"
    lib.write_strict_json_atomic(xb_p, x10)
    with pytest.raises(ValueError, match="positive search work"):
        cert_mod.verify_all(ws)

    reset()
    x11 = copy.deepcopy(orig_x)
    x11["runs"][0]["result"] = x11["runs"][0]["result"].replace("threads=1", "threads=2")
    lib.write_strict_json_atomic(xb_p, x11)
    with pytest.raises(ValueError, match="single-threaded"):
        cert_mod.verify_all(ws)

    reset()
    x12 = copy.deepcopy(orig_x)
    x12["runs"][0]["result"] += "\n"
    lib.write_strict_json_atomic(xb_p, x12)
    with pytest.raises(ValueError, match="strict regex"):
        cert_mod.verify_all(ws)

    reset()
    x13 = copy.deepcopy(orig_x)
    x13["runs"][1]["word"][0] ^= 1
    lib.write_strict_json_atomic(xb_p, x13)
    with pytest.raises(ValueError):
        cert_mod.verify_all(ws)

    # 11. CRLF-rewritten canonical .txt input & CRLF JSON
    reset()
    inp_p = ws / "data" / "bb_fold_clifford" / "inputs" / "IBM_72.txt"
    orig_inp = inp_p.read_bytes()
    inp_p.write_bytes(orig_inp.replace(b"\n", b"\r\n"))
    with pytest.raises(ValueError, match="raw bytes mismatch"):
        cert_mod.verify_all(ws)
    inp_p.write_bytes(orig_inp)

    prior_p.write_bytes(prior_p.read_bytes().replace(b"\n", b"\r\n"))
    with pytest.raises(ValueError, match="CR or NUL"):
        cert_mod.verify_all(ws)


def test_certify_stages_verified_bytes_before_compile(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify cmd_certify hashes source bytes once and compiles private staged copies (no TOCTOU)."""
    fake_xb_bytes = b"/* synthetic pinned exactB bytes */\nint main(void) { return 0; }\n"
    fake_xb_path = tmp_path / "mutable_exactB.c"
    fake_xb_path.write_bytes(fake_xb_bytes)
    fake_xb_sha = lib.sha256_bytes(fake_xb_bytes)

    compiled_sources: list[tuple[Path, bytes]] = []

    def fake_build() -> None:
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
    assert compiled_sources[0][0] != cert_mod.C_ENGINE1_SOURCE
    assert compiled_sources[1][0] != fake_xb_path
    assert compiled_sources[0][1] == cert_mod.C_ENGINE1_SOURCE.read_bytes()
    assert compiled_sources[1][1] == fake_xb_bytes


def test_zero_float_zero_assert_ast_and_hygiene() -> None:
    for path in RUNTIME_SCRIPTS:
        src = path.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(path))
        for node in ast.walk(tree):
            assert not isinstance(node, ast.Assert), f"assert forbidden in {path.name}"
            if isinstance(node, ast.Constant):
                assert not isinstance(node.value, (float, complex)), f"float/complex literal in {path.name}"
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                assert node.func.id not in ("float", "complex"), f"float()/complex() call in {path.name}"
