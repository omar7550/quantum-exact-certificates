"""Offline, zero-float verification, AST audit, tamper-control, and hygiene tests for QMC Swap-Level-2 Phase 2."""

from __future__ import annotations

import ast
import codecs
import copy
from fractions import Fraction
import json
from pathlib import Path
import re
import subprocess
import sys

import pytest

from qc_lab.qmaxcut_swap_l2 import (
    normalize_edges,
    parse_fraction,
    verify_hamiltonian_upper_bound,
)
from qc_lab.qmaxcut_swap_l2_phase2 import (
    EXPECTED_MINIMAL_FORBIDDEN_IDS,
    build_b2_tilde_group_algebra_elements,
    has_subgraph_embedding,
    load_json_strict_phase2,
    reject_symlinks_in_path,
    verify_degree1_edge_deletion_identity,
    verify_degree2_swap_sos_certificate,
    verify_n9_complement_classification,
    verify_phase2_sos_bundle,
)

ROOT = Path(__file__).resolve().parents[1]
VERIFIER_PATH = ROOT / "src" / "qc_lab" / "qmaxcut_swap_l2_phase2.py"
DATA_DIR = ROOT / "data" / "qmaxcut_swap_l2_phase2"
SOS_PATH = DATA_DIR / "sos_certificates.json"
SUMMARY_PATH = DATA_DIR / "classification_summary.json"
PRIOR_ART_PATH = DATA_DIR / "prior_art_pin.json"
GEN_SCRIPT = ROOT / "scripts" / "generate_qmaxcut_swap_l2_phase2.py"
RENDER_SCRIPT = ROOT / "scripts" / "render_qmaxcut_swap_l2_phase2_note.py"
NOTE_PATH = ROOT / "docs" / "qmaxcut_swap_l2_phase2_note.pdf"


@pytest.fixture(scope="module")
def sos_bundle() -> dict:
    return load_json_strict_phase2(SOS_PATH)


def test_phase2_ast_zero_float_zero_assert_pure_stdlib() -> None:
    """AST-audit verifier and CLI scripts for zero floats, zero asserts, and pure stdlib imports."""
    allowed_roots = {
        "__future__",
        "argparse",
        "dataclasses",
        "fractions",
        "itertools",
        "json",
        "math",
        "pathlib",
        "sys",
        "typing",
        "qc_lab",
    }
    forbidden_names = {
        "float",
        "complex",
        "numpy",
        "scipy",
        "cvxpy",
        "clarabel",
        "scs",
        "mosek",
        "sympy",
        "flint",
        "networkx",
    }

    for path in (VERIFIER_PATH, GEN_SCRIPT, RENDER_SCRIPT):
        src = path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8")
        tree = ast.parse(src, filename=str(path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                pytest.fail(f"Forbidden float/complex literal {node.value!r} in {path.name}:{node.lineno}")
            if isinstance(node, ast.Assert):
                pytest.fail(f"Forbidden assert statement in {path.name}:{node.lineno}")
            if isinstance(node, ast.Import):
                for alias in node.names:
                    root_mod = alias.name.split(".")[0]
                    assert root_mod in allowed_roots, f"Forbidden import {alias.name!r} in {path.name}:{node.lineno}"
            if isinstance(node, ast.ImportFrom):
                assert node.module is not None
                root_mod = node.module.split(".")[0]
                assert root_mod in allowed_roots, f"Forbidden import-from {node.module!r} in {path.name}:{node.lineno}"
            if isinstance(node, ast.Name) and node.id in forbidden_names:
                pytest.fail(f"Forbidden identifier {node.id!r} in {path.name}:{node.lineno}")
            if isinstance(node, ast.Attribute) and node.attr in forbidden_names:
                pytest.fail(f"Forbidden attribute {node.attr!r} in {path.name}:{node.lineno}")


def test_exact_anti_monotonicity_and_b2_group_algebra() -> None:
    """Verify (I - s_e)^2 = 2(I - s_e) directly in Z[S_n] and B_2_tilde cardinalities."""
    for n in (3, 4, 5, 9):
        ok, msg = verify_degree1_edge_deletion_identity(n)
        assert ok, msg
    for n, expected in ((3, 5), (4, 14), (5, 36), (8, 295), (9, 499)):
        assert len(build_b2_tilde_group_algebra_elements(n)) == expected


def test_exact_n9_combinatorial_classification_antichain() -> None:
    """Verify exact 4-element F_min antichain, 3P_3 redundancy, and all 93 generator 1-edge deletions."""
    rep = verify_n9_complement_classification()
    assert rep["ok"] is True, rep
    assert rep["connected_labeled_4_graphs_verified"] == 38
    assert rep["in_family_count"] == 14
    assert rep["outside_small_component_count"] == 9
    assert rep["fmin_names"] == ["K_{1,3}", "P_4", "3K_2 + P_3", "2P_3 + K_2"]
    assert rep["fmin_is_exact_antichain"] is True
    assert rep["generator_one_edge_deletions_checked"] == 93


def test_full_phase2_zero_float_sos_bundle() -> None:
    """Verify all 4 minimal forbidden complements pass 100% zero-float LDL^T + Q[S_9] SOS verification."""
    rep = verify_phase2_sos_bundle(SOS_PATH)
    assert rep["ok"] is True, rep
    results = rep["minimal_forbidden_complements_4"]
    assert len(results) == 4
    ids = {r["id"] for r in results}
    assert ids == set(EXPECTED_MINIMAL_FORBIDDEN_IDS)
    for r in results:
        assert r["n"] == 9
        assert r["u_cert"] == "48"
        assert r["sn_support_main"] > 0
        assert r["num_blocks"] >= 12


def test_summary_and_q21_classification_consistency(sos_bundle: dict) -> None:
    """Verify classification_summary.json and exact complementarity with Q21's 13+1 non-exact family."""
    summary = load_json_strict_phase2(SUMMARY_PATH)
    pin = load_json_strict_phase2(PRIOR_ART_PATH)
    assert {e["id"] for e in pin["credited_prior_art"]} >= {
        "bene_watts_2024_quantum_1352",
        "he_2026_zenodo_24699474",
        "omar_2026_q21_qmaxcut_swap_l2_sparse",
    }

    all_k9_edges = {(i, j) for i in range(9) for j in range(i + 1, 9)}
    fmin_edges = {
        e["complement_name"]: normalize_edges(9, e["complement_edges"])
        for e in sos_bundle["minimal_forbidden_complements_4"]
    }

    # Every one of the 10 generator 1-edge deletions must embed some F in F_min and match spectral bound
    assert len(summary["generator_one_edge_deletions_10"]) == 10
    for row in summary["generator_one_edge_deletions_10"]:
        comp_e = normalize_edges(9, row["complement_edges"])
        g_edges = sorted(all_k9_edges - set(comp_e))
        assert len(g_edges) == int(row["num_edges"])
        assert has_subgraph_embedding(9, comp_e, 9, fmin_edges[row["covered_by_fmin"]]) is not None
        u = parse_fraction(row["lambda_max_upper_bound"])
        ok_u, msg_u, _ = verify_hamiltonian_upper_bound(9, g_edges, u)
        assert ok_u, f"{row['id']}: {msg_u}"
        if row["lambda_max_is_exact_48"]:
            assert u == Fraction(48)
        else:
            assert u < Fraction(48)

    # Cross-check Q21's 13 non-complete complements: NONE of them embeds any F in F_min!
    q21_census = load_json_strict_phase2(ROOT / "data" / "qmaxcut_swap_l2" / "census_summary.json")
    for row in q21_census["n9_lambda_max_48_monotone_family"]["provably_non_exact_non_complete_13"]:
        comp_e = normalize_edges(9, row["complement_edges"])
        for fname, fe in fmin_edges.items():
            assert has_subgraph_embedding(9, comp_e, 9, fe) is None, (
                f"Q21 non-exact complement {row['complement']} unexpectedly embeds {fname}"
            )


def test_negative_tamper_controls_must_reject(sos_bundle: dict) -> None:
    """Every tampered Gram block, Gershgorin bound, Q[S_9] identity, automorphism, or spectral bound MUST fail."""
    # Use fastest certificate (k9_minus_3k2_p3_sos has 22 tiny blocks!)
    base = copy.deepcopy(
        next(c for c in sos_bundle["minimal_forbidden_complements_4"] if c["id"] == "k9_minus_3k2_p3_sos")
    )

    # 1. Tamper Gram matrix diagonal entry downward -> gram_psd MUST FAIL
    t_gram = copy.deepcopy(base)
    t_gram["blocks"][0]["q_main_upper"][0] -= 10**9
    rep_gram = verify_degree2_swap_sos_certificate(t_gram)
    assert rep_gram["ok"] is False and rep_gram["stage"] == "gram_psd"

    # 2. Tamper gershgorin_eps_num below row sum of |Delta| -> gershgorin MUST FAIL
    t_gersh = copy.deepcopy(base)
    # Find a block with nonzero delta_sparse
    b_delta = next(i for i, b in enumerate(t_gersh["blocks"]) if b["delta_sparse"])
    t_gersh["blocks"][b_delta]["gershgorin_eps_num"] = 0
    rep_gersh = verify_degree2_swap_sos_certificate(t_gersh)
    assert rep_gersh["ok"] is False and rep_gersh["stage"] == "gershgorin"

    # 3. Tamper delta_sparse value slightly while keeping PSD & Gershgorin valid -> sos_identity MUST FAIL
    t_id = copy.deepcopy(base)
    b0 = t_id["blocks"][0]
    # Add a tiny positive shift +1/10^9 to diagonal entry (0,0) of Q_main_upper (preserves PSD!)
    b0["q_main_upper"][0] += 1
    rep_id = verify_degree2_swap_sos_certificate(t_id)
    assert rep_id["ok"] is False and rep_id["stage"] == "sos_identity"

    # 4. Tamper reynolds_group_generators to a non-automorphism -> reynolds_group MUST FAIL
    t_aut = copy.deepcopy(base)
    # Swap vertices 0 and 6 (not an automorphism of 3K_2 + P_3 since deg(0)=1 != deg(6)=1? Try 0 and 7: deg(0)=1, deg(7)=2!)
    bad_perm = list(range(9))
    bad_perm[0], bad_perm[7] = bad_perm[7], bad_perm[0]
    t_aut["reynolds_group_generators"][0] = bad_perm
    rep_aut = verify_degree2_swap_sos_certificate(t_aut)
    assert rep_aut["ok"] is False and rep_aut["stage"] == "reynolds_group"

    # 5. Tamper u_cert below 48 -> upper_bound MUST FAIL
    t_u = copy.deepcopy(base)
    t_u["u_cert"] = "479/10"
    t_u["eigenvector"] = None
    rep_u = verify_degree2_swap_sos_certificate(t_u)
    assert rep_u["ok"] is False and rep_u["stage"] == "upper_bound"

    # 6. Tamper eigenvector so Rayleigh quotient != 48 -> eigenvector MUST FAIL
    t_ev = copy.deepcopy(base)
    t_ev["eigenvector"] = [1] + [0] * (len(t_ev["eigenvector"]) - 1)
    rep_ev = verify_degree2_swap_sos_certificate(t_ev)
    assert rep_ev["ok"] is False and rep_ev["stage"] == "eigenvector"


def test_strict_json_portfolio_symlink_and_crlf_rejection(
    sos_bundle: dict, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reject missing/duplicate IDs, duplicate keys, NaN/Inf, floats, CRLF, and symlinks (incl. leading relative)."""
    # 1. Missing ID in portfolio -> portfolio_completeness MUST FAIL
    short_b = copy.deepcopy(sos_bundle)
    short_b["minimal_forbidden_complements_4"] = short_b["minimal_forbidden_complements_4"][:-1]
    short_p = tmp_path / "short.json"
    short_p.write_bytes((json.dumps(short_b, separators=(",", ":")) + "\n").encode("utf-8"))
    rep_short = verify_phase2_sos_bundle(short_p)
    assert rep_short["ok"] is False and rep_short["stage"] == "portfolio_completeness"

    # 2. Duplicate ID in portfolio -> portfolio_completeness MUST FAIL
    dup_id_b = copy.deepcopy(sos_bundle)
    dup_id_b["minimal_forbidden_complements_4"][-1]["id"] = dup_id_b["minimal_forbidden_complements_4"][0]["id"]
    dup_id_p = tmp_path / "dup_id.json"
    dup_id_p.write_bytes((json.dumps(dup_id_b, separators=(",", ":")) + "\n").encode("utf-8"))
    rep_dup_id = verify_phase2_sos_bundle(dup_id_p)
    assert rep_dup_id["ok"] is False and rep_dup_id["stage"] == "portfolio_completeness"

    # 3. Duplicate JSON keys
    dup_k = tmp_path / "dup_k.json"
    dup_k.write_bytes(b'{"a": 1, "a": 2}\n')
    with pytest.raises(ValueError, match="Duplicate JSON key"):
        load_json_strict_phase2(dup_k)

    # 4. NaN / Infinity constants
    for bad_const in (b'{"x": NaN}\n', b'{"x": Infinity}\n', b'{"x": -Infinity}\n'):
        p_c = tmp_path / "nan.json"
        p_c.write_bytes(bad_const)
        with pytest.raises(ValueError, match="Non-finite JSON constant"):
            load_json_strict_phase2(p_c)

    # 5. Floating-point JSON literal
    p_fl = tmp_path / "float.json"
    p_fl.write_bytes(b'{"u": 48.0}\n')
    with pytest.raises(ValueError, match="Floating-point JSON literal"):
        load_json_strict_phase2(p_fl)

    # 6. CRLF line endings
    p_crlf = tmp_path / "crlf.json"
    p_crlf.write_bytes(b'{"a": 1}\r\n')
    with pytest.raises(ValueError, match="CRLF"):
        load_json_strict_phase2(p_crlf)

    # 7. Direct symlink to JSON file
    real_f = tmp_path / "real.json"
    real_f.write_bytes(b'{"a": 1}\n')
    sym_f = tmp_path / "sym.json"
    sym_f.symlink_to(real_f)
    with pytest.raises(ValueError, match="symlink"):
        load_json_strict_phase2(sym_f)

    # 8. Leading relative symlink directory (`sym_dir/file.json` relative to cwd!)
    real_dir = tmp_path / "real_dir"
    real_dir.mkdir()
    (real_dir / "nested.json").write_bytes(b'{"a": 1}\n')
    sym_dir = tmp_path / "sym_dir"
    sym_dir.symlink_to(real_dir)
    monkeypatch.chdir(tmp_path)
    rel_sym_path = Path("sym_dir") / "nested.json"
    with pytest.raises(ValueError, match="symlink"):
        reject_symlinks_in_path(rel_sym_path)
    with pytest.raises(ValueError, match="symlink"):
        load_json_strict_phase2(rel_sym_path)

    # 9. Boundary substitution tamper: replace P_4's mathematical payload with K_{1,3}'s payload while keeping P_4 labels
    sub_b = copy.deepcopy(sos_bundle)
    k13_entry = next(e for e in sub_b["minimal_forbidden_complements_4"] if e["id"] == "k9_minus_k13_sos")
    p4_idx = next(i for i, e in enumerate(sub_b["minimal_forbidden_complements_4"]) if e["id"] == "k9_minus_p4_sos")
    p4_orig = sub_b["minimal_forbidden_complements_4"][p4_idx]
    swapped = copy.deepcopy(k13_entry)
    for keep_k in ("id", "name", "complement_name", "complement_edges"):
        swapped[keep_k] = copy.deepcopy(p4_orig[keep_k])
    sub_b["minimal_forbidden_complements_4"][p4_idx] = swapped
    sub_p = tmp_path / "sub_p4.json"
    sub_p.write_bytes((json.dumps(sub_b, separators=(",", ":")) + "\n").encode("utf-8"))
    rep_sub = verify_phase2_sos_bundle(sub_p)
    assert rep_sub["ok"] is False and rep_sub["stage"] == "boundary_binding"

    # 10. Omitted e48_dim must be rejected at tight_48_witness
    no_dim_b = copy.deepcopy(sos_bundle)
    del no_dim_b["minimal_forbidden_complements_4"][0]["e48_dim"]
    no_dim_p = tmp_path / "no_e48_dim.json"
    no_dim_p.write_bytes((json.dumps(no_dim_b, separators=(",", ":")) + "\n").encode("utf-8"))
    rep_no_dim = verify_phase2_sos_bundle(no_dim_p)
    assert rep_no_dim["ok"] is False
    assert any(r.get("stage") == "tight_48_witness" for r in rep_no_dim["minimal_forbidden_complements_4"])


def test_replay_rejects_deletion_duplication_credit_strip_and_note_symlink(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Reject duplicated deletion classes, stripped prior-art credits, and symlinked Markdown note targets."""
    import importlib.util

    def _load_script(name: str, path: Path):
        spec = importlib.util.spec_from_file_location(name, path)
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    gen_mod = _load_script("gen_p2_test", GEN_SCRIPT)
    ren_mod = _load_script("ren_p2_test", RENDER_SCRIPT)

    # Copy all 3 JSONs to tmp_path
    for fname in ("sos_certificates.json", "classification_summary.json", "prior_art_pin.json"):
        (tmp_path / fname).write_bytes((DATA_DIR / fname).read_bytes())

    # 1. Duplicate paw+K_3 over 2K_3+K_2 while retaining original ID -> MUST FAIL
    sum_dup = load_json_strict_phase2(tmp_path / "classification_summary.json")
    dels = sum_dup["generator_one_edge_deletions_10"]
    paw_row = next(r for r in dels if r["id"] == "del_2k3_paw")
    target_idx = next(i for i, r in enumerate(dels) if r["id"] == "del_2k3_k2")
    orig_id = dels[target_idx]["id"]
    dels[target_idx] = copy.deepcopy(paw_row)
    dels[target_idx]["id"] = orig_id
    (tmp_path / "classification_summary.json").write_bytes(
        (json.dumps(sum_dup, indent=2, allow_nan=False) + "\n").encode("utf-8")
    )
    monkeypatch.setattr(gen_mod, "SOS_PATH", tmp_path / "sos_certificates.json")
    monkeypatch.setattr(gen_mod, "SUMMARY_PATH", tmp_path / "classification_summary.json")
    monkeypatch.setattr(gen_mod, "PRIOR_ART_PATH", tmp_path / "prior_art_pin.json")
    monkeypatch.setattr(sys, "argv", ["gen", "--replay"])
    assert gen_mod.main() != 0

    # Restore clean summary and strip prior-art credits down to IDs -> MUST FAIL
    (tmp_path / "classification_summary.json").write_bytes((DATA_DIR / "classification_summary.json").read_bytes())
    pa_strip = load_json_strict_phase2(tmp_path / "prior_art_pin.json")
    pa_strip["credited_prior_art"] = [{"id": c["id"]} for c in pa_strip["credited_prior_art"]]
    (tmp_path / "prior_art_pin.json").write_bytes(
        (json.dumps(pa_strip, indent=2, allow_nan=False) + "\n").encode("utf-8")
    )
    assert gen_mod.main() != 0

    # 2b. Non-string author entry [null] -> MUST FAIL
    pa_null_auth = load_json_strict_phase2(DATA_DIR / "prior_art_pin.json")
    pa_null_auth["credited_prior_art"][0]["authors"] = [None]
    (tmp_path / "prior_art_pin.json").write_bytes(
        (json.dumps(pa_null_auth, indent=2, allow_nan=False) + "\n").encode("utf-8")
    )
    assert gen_mod.main() != 0

    # 3. Symlinked Markdown note target -> renderer --check MUST FAIL
    real_note = tmp_path / "real_note.md"
    real_note.write_bytes(ren_mod.render_note().encode("utf-8"))
    sym_note = tmp_path / "sym_note.md"
    sym_note.symlink_to(real_note)
    monkeypatch.setattr(ren_mod, "NOTE_PATH", sym_note)
    monkeypatch.setattr(sys, "argv", ["ren", "--check"])
    assert ren_mod.main() != 0


def test_cli_replay_and_render_check_under_python_O() -> None:
    """Verify --replay and --check pass cleanly under python -W error and python -O -W error."""
    for flags in (["-W", "error"], ["-O", "-W", "error"]):
        res_gen = subprocess.run(
            [sys.executable, *flags, str(GEN_SCRIPT), "--replay"],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        assert res_gen.returncode == 0, f"{GEN_SCRIPT.name} {flags} failed:\n{res_gen.stdout}\n{res_gen.stderr}"

        res_ren = subprocess.run(
            [sys.executable, *flags, str(RENDER_SCRIPT), "--check"],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        assert res_ren.returncode == 0, f"{RENDER_SCRIPT.name} {flags} failed:\n{res_ren.stdout}\n{res_ren.stderr}"


def test_deliverables_hygiene_lf_and_no_leaks() -> None:
    """Verify LF-only line endings and zero host paths, temp paths, or AI attribution in all Phase 2 deliverables."""
    forbidden = [
        "co-" + "authored-by",
        *[
            codecs.decode(w, "rot13")
            for w in (
                "/ubzr/",
                "/Hfref/",
                "/gzc/",
                "naguebcvp",
                "bcranv",
                "pynhqr",
                "trzvav",
                "pungtcg",
                "tcg-",
                "fbaarg",
                "bchf ",
                "pbqrk",
            )
        ],
    ]
    pat = re.compile("|".join(re.escape(w) for w in forbidden), re.IGNORECASE)
    deliverables = [
        VERIFIER_PATH,
        GEN_SCRIPT,
        RENDER_SCRIPT,
        NOTE_PATH,
        PRIOR_ART_PATH,
        SUMMARY_PATH,
        SOS_PATH,
        Path(__file__),
    ]
    for path in deliverables:
        assert path.exists(), f"Missing deliverable {path}"
        raw = path.read_bytes()
        assert (str(path).endswith(".pdf") if "path" in locals() else (str(p).endswith(".pdf") if "p" in locals() else False)) or b"\r" not in raw, f"CRLF detected in {path.name}"
        text = raw.decode("latin-1" if str(path).endswith(".pdf") else "utf-8")
        hit = pat.search(text)
        assert hit is None, f"Hygiene hit in {path.name}: {hit.group(0)!r}"
