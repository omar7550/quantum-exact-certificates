"""Offline, zero-float verification, AST audit, tamper-control, and hygiene tests for QMC Level-2 swap certificates."""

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

from qc_lab.oracles import verify_exact_rational_psd
from qc_lab.qmaxcut_swap_l2 import (
    _moment_entry_int,
    build_b2_tilde_basis,
    build_hamiltonian_sz,
    build_weight_space,
    load_json_strict,
    normalize_edges,
    parse_fraction,
    reconstruct_x_tilde_from_orbits,
    verify_certificate_bundle,
    verify_complete_graph_degree1_swap_sos,
    verify_exact_baseline,
    verify_hamiltonian_upper_bound,
    verify_level2_polynomial_sos,
    verify_moment_matrix_psd_blocks,
    verify_nonexactness_certificate,
    verify_swap_algebra_relations,
)

ROOT = Path(__file__).resolve().parents[1]
VERIFIER_PATH = ROOT / "src" / "qc_lab" / "qmaxcut_swap_l2.py"
DATA_DIR = ROOT / "data" / "qmaxcut_swap_l2"
CERT_PATH = DATA_DIR / "certificates.json"
PRIOR_ART_PATH = DATA_DIR / "prior_art_pin.json"
CENSUS_PATH = DATA_DIR / "census_summary.json"
GEN_SCRIPT = ROOT / "scripts" / "generate_qmaxcut_swap_l2_certs.py"
RENDER_SCRIPT = ROOT / "scripts" / "render_qmaxcut_swap_l2_note.py"
NOTE_PATH = ROOT / "docs" / "qmaxcut_swap_l2_sparse_note.pdf"


@pytest.fixture(scope="module")
def cert_bundle() -> dict:
    return json.loads(CERT_PATH.read_text(encoding="utf-8"))


def test_verifier_ast_zero_float_and_pure_stdlib() -> None:
    """AST-audit src/qc_lab/qmaxcut_swap_l2.py for zero float literals/calls and zero numeric/solver imports."""
    src = VERIFIER_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(VERIFIER_PATH))

    allowed_roots = {
        "__future__",
        "dataclasses",
        "fractions",
        "itertools",
        "json",
        "math",
        "pathlib",
        "typing",
        "qc_lab",
    }
    forbidden_names = {"float", "complex", "numpy", "scipy", "cvxpy", "clarabel", "scs", "mosek", "sympy"}

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            pytest.fail(f"Forbidden float/complex literal {node.value!r} at line {node.lineno}")
        if isinstance(node, ast.Import):
            for alias in node.names:
                root_mod = alias.name.split(".")[0]
                assert root_mod in allowed_roots, f"Forbidden import {alias.name!r} at line {node.lineno}"
        if isinstance(node, ast.ImportFrom):
            assert node.module is not None
            root_mod = node.module.split(".")[0]
            assert root_mod in allowed_roots, f"Forbidden import-from {node.module!r} at line {node.lineno}"
        if isinstance(node, ast.Name) and node.id in forbidden_names:
            pytest.fail(f"Forbidden identifier {node.id!r} at line {node.lineno}")
        if isinstance(node, ast.Assert):
            pytest.fail(f"Forbidden assert statement at line {node.lineno} (must survive python -O)")
        if isinstance(node, ast.Attribute) and node.attr in forbidden_names:
            pytest.fail(f"Forbidden attribute {node.attr!r} at line {node.lineno}")

    for cli_path in (GEN_SCRIPT, RENDER_SCRIPT):
        cli_tree = ast.parse(cli_path.read_text(encoding="utf-8"), filename=str(cli_path))
        assert [n.lineno for n in ast.walk(cli_tree) if isinstance(n, ast.Assert)] == [], cli_path.name


def test_swap_algebra_and_antisymmetrizer_relations_exact() -> None:
    """Verify all Bene Watts et al. Definition 2.9 swap + 3-qubit antisymmetrizer relations on W_{floor(n/2)}."""
    for n in (3, 4, 5, 9):
        ok, msg = verify_swap_algebra_relations(n)
        assert ok, msg


def test_b2_tilde_cardinality_and_unblocked_moment_crosscheck() -> None:
    """Cross-check exact |B_2_tilde| formula and direct un-blocked moment matrix PSD vs block decomposition."""
    for n, expected in ((3, 5), (4, 14), (5, 36), (8, 295), (9, 499)):
        elems = build_b2_tilde_basis(n)
        assert len(elems) == expected

    # On n=4 (|B_2| = 14, d = 6), verify direct full moment matrix M(I) equals block decomposition
    # and satisfies the explicit 3-qubit antisymmetrizer linear functional relation L(s12*s23 + s23*s12 - s12 - s23 - s13 + I) = 0
    states, idx = build_weight_space(4)
    elems = build_b2_tilde_basis(4, states, idx)
    x_id = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
    full_m = [[_moment_entry_int(x_id, elems, a, b) for b in range(len(elems))] for a in range(len(elems))]
    ok_full, msg_full = verify_exact_rational_psd(full_m)
    assert ok_full, msg_full

    edges_k4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    ok_blk, msg_blk, sizes = verify_moment_matrix_psd_blocks(
        4, edges_k4, x_id, [(1, 0, 2, 3), (0, 1, 3, 2)], (2, 3, 0, 1)
    )
    assert ok_blk, msg_blk
    assert sum(sizes) == 14


def test_exact_baselines_k3_k4_k5_k8(cert_bundle: dict) -> None:
    """Verify exact lambda_max, integer eigenvectors, Level-2 polynomial SOS, and K_8/K_9 degree-1 swap SOS."""
    expected = {"k3_complete": "6", "k4_complete": "12", "k5_complete": "16", "k8_complete": "40"}
    seen: dict[str, str] = {}
    for entry in cert_bundle["exact_baselines"]:
        rep = verify_exact_baseline(entry)
        assert rep["ok"], rep
        seen[rep["id"]] = rep["lambda_max"]
    assert seen == expected

    ok8, msg8, b8 = verify_complete_graph_degree1_swap_sos(8)
    assert ok8 and b8 == Fraction(40), msg8
    ok9, msg9, b9 = verify_complete_graph_degree1_swap_sos(9)
    assert ok9 and b9 == Fraction(99, 2), msg9


def test_k9_complete_baseline_credited_to_he_2026(cert_bundle: dict) -> None:
    """Verify K_9 baseline (exact 99/2 > 48, gap 3/2) with explicit attribution to Z. He (2026)."""
    k9 = cert_bundle["complete_baseline_k9"]
    assert "He" in k9["credit"] and "24699474" in k9["credit"]
    rep = verify_nonexactness_certificate(k9)
    assert rep["ok"], rep
    assert rep["u_cert"] == "48"
    assert rep["l_cert"] == "99/2"
    assert rep["gap"] == "3/2"
    assert rep["moment_dim"] == 499


def test_all_eight_flagship_non_complete_certificates(cert_bundle: dict) -> None:
    """Verify all 8 flagship non-complete 9-vertex certificates with 100% zero-float LDL^T."""
    flagship = cert_bundle["flagship_non_complete"]
    assert len(flagship) == 8
    edge_counts = set()
    inclusion_minimal_ids = set()
    for cert in flagship:
        assert cert["n"] == 9
        assert cert["num_edges"] < 36, "Must be strictly non-complete"
        rep = verify_nonexactness_certificate(cert)
        assert rep["ok"], f"{cert['id']} failed: {rep}"
        assert parse_fraction(rep["l_cert"]) > parse_fraction(rep["u_cert"])
        assert rep["moment_dim"] == 499
        edge_counts.add(cert["num_edges"])
        if cert["inclusion_minimal"]:
            inclusion_minimal_ids.add(cert["id"])

    assert edge_counts == {30, 31, 32, 33, 34, 35}
    assert inclusion_minimal_ids == {"k9_minus_2k3", "k9_minus_k3_2k2", "k9_minus_4k2"}


def test_full_bundle_verifier_entry_point() -> None:
    """Verify verify_certificate_bundle returns ok=True across all baselines and flagship graphs."""
    rep = verify_certificate_bundle(CERT_PATH)
    assert rep["ok"] is True
    assert len(rep["flagship_non_complete"]) == 8


def test_tamper_controls_must_reject(cert_bundle: dict) -> None:
    """Negative tamper controls: every tampered or invalid claim must be rejected deterministically."""
    base = copy.deepcopy(cert_bundle["flagship_non_complete"][0])  # k9_minus_2k3 (30 edges)
    base_e = copy.deepcopy(cert_bundle["flagship_non_complete"][-1])  # k9_minus_e (35 edges, fastest)

    # 1. Lower u_cert below true lambda_max = 48 -> upper_bound LDL^T MUST FAIL
    tamper_u = copy.deepcopy(base_e)
    tamper_u["u_cert"] = "479/10"
    tamper_u["eigenvector"] = None
    rep_u = verify_nonexactness_certificate(tamper_u)
    assert rep_u["ok"] is False and rep_u["stage"] == "upper_bound"

    # 2. Perturb an orbit weight strongly to violate moment matrix PSD -> moment_psd MUST FAIL
    tamper_m = copy.deepcopy(base_e)
    tamper_m["orbit_weights"][1] += 10**6
    # Recompute l_cert so it reaches the moment_psd stage!
    edges = normalize_edges(9, tamper_m["edges"])
    states, idx = build_weight_space(9)
    orbit_gens = [tuple(g) for g in tamper_m["orbit_generators"]]
    x_t, tr = reconstruct_x_tilde_from_orbits(9, edges, orbit_gens, tamper_m["orbit_weights"], states, idx)
    h_mat = build_hamiltonian_sz(9, edges, states, idx)
    obj = sum(x_t[i][j] * h_mat[i][j] for i in range(len(states)) for j in range(len(states)))
    lf = Fraction(obj, tr)
    tamper_m["l_cert"] = f"{lf.numerator}/{lf.denominator}"
    if lf <= Fraction(48):
        # Flip sign of perturbation so l_cert > 48 while still breaking PSD
        tamper_m["orbit_weights"][1] -= 2 * 10**6
        x_t, tr = reconstruct_x_tilde_from_orbits(9, edges, orbit_gens, tamper_m["orbit_weights"], states, idx)
        obj = sum(x_t[i][j] * h_mat[i][j] for i in range(len(states)) for j in range(len(states)))
        lf = Fraction(obj, tr)
        tamper_m["l_cert"] = f"{lf.numerator}/{lf.denominator}"
    assert lf > Fraction(48)
    rep_m = verify_nonexactness_certificate(tamper_m)
    assert rep_m["ok"] is False and rep_m["stage"] == "moment_psd"

    # 3. Break a block involution (non-automorphism of K_9 - e: swap 0 with 2!) -> MUST FAIL
    tamper_aut = copy.deepcopy(base_e)
    tamper_aut["block_involutions"][0] = [2, 1, 0, 3, 4, 5, 6, 7, 8]
    rep_aut = verify_nonexactness_certificate(tamper_aut)
    assert rep_aut["ok"] is False and rep_aut["stage"] == "moment_psd"

    # 4. Break normalizing_involution on K_9 - 2K_3 (use non-normalizing involution) -> MUST FAIL
    tamper_norm = copy.deepcopy(base)
    tamper_norm["normalizing_involution"] = [0, 2, 1, 3, 4, 5, 6, 7, 8]
    rep_norm = verify_nonexactness_certificate(tamper_norm)
    assert rep_norm["ok"] is False and rep_norm["stage"] == "moment_psd"

    # 5. Break recorded l_cert -> objective_match MUST FAIL
    tamper_l = copy.deepcopy(base_e)
    tamper_l["l_cert"] = "49"
    rep_l = verify_nonexactness_certificate(tamper_l)
    assert rep_l["ok"] is False and rep_l["stage"] == "objective_match"

    # 6. Break exact baseline upper bound & Level-2 SOS on K_5 -> MUST FAIL
    k5 = copy.deepcopy(cert_bundle["exact_baselines"][2])
    assert k5["id"] == "k5_complete"
    ok_k5_bad, _, _ = verify_hamiltonian_upper_bound(5, normalize_edges(5, k5["edges"]), Fraction(159, 10))
    assert ok_k5_bad is False
    bad_sos = copy.deepcopy(k5["sos_poly_terms"])
    bad_sos[0]["weight"] = "1/15"
    ok_sos_bad, _ = verify_level2_polynomial_sos(5, normalize_edges(5, k5["edges"]), Fraction(16), bad_sos)
    assert ok_sos_bad is False

    # 7. Reject floating-point string in parse_fraction
    with pytest.raises(ValueError):
        parse_fraction("48.5")


def test_prior_art_pin_and_census_consistency(cert_bundle: dict) -> None:
    """Verify prior_art_pin.json and all exact-traceable entries in census_summary.json."""
    pin = load_json_strict(PRIOR_ART_PATH)
    ids = {entry["id"] for entry in pin["credited_prior_art"]}
    assert "bene_watts_2024_quantum_1352" in ids
    assert "he_2026_zenodo_24699474" in ids

    census = load_json_strict(CENSUS_PATH)
    fam = census["n9_lambda_max_48_monotone_family"]
    non_complete_13 = fam["provably_non_exact_non_complete_13"]
    assert len(non_complete_13) == 13
    assert sum(1 for r in non_complete_13 if r["exact_rational_certified_directly"]) == 8
    assert sum(1 for r in non_complete_13 if r["minimal_in_certified_13_family"]) == 3

    all_k9_edges = {(i, j) for i in range(9) for j in range(i + 1, 9)}
    certs_by_id = {c["id"]: c for c in cert_bundle["flagship_non_complete"]}

    for row in non_complete_13:
        comp_e = {(min(int(u), int(v)), max(int(u), int(v))) for u, v in row["complement_edges"]}
        g_edges = all_k9_edges - comp_e
        assert len(g_edges) == int(row["num_edges"])
        sub_cert = certs_by_id[row["certified_subgraph_id"]]
        sub_edges = set(normalize_edges(9, sub_cert["edges"]))
        assert sub_edges.issubset(g_edges), f"{row['complement']} does not contain certified subgraph {sub_cert['id']}"
        assert row["proved_l2_lower_bound"] == sub_cert["l_cert"]
        assert parse_fraction(row["proved_l2_lower_bound"]) > Fraction(48)

    # Verify exact spectral upper bounds over Q on all 5 boundary complements and all 3 29-edge subgraphs of K_9 - 2K_3
    for row in fam["boundary_complements_5_spectral_verified"]:
        comp_e = {(min(int(u), int(v)), max(int(u), int(v))) for u, v in row["complement_edges"]}
        g_edges = sorted(all_k9_edges - comp_e)
        assert len(g_edges) == int(row["num_edges"])
        u = parse_fraction(row["exact_lambda_max"])
        ok_u, msg_u, _ = verify_hamiltonian_upper_bound(9, g_edges, u)
        assert ok_u, f"{row['complement']}: {msg_u}"
        ok_below, _, _ = verify_hamiltonian_upper_bound(9, g_edges, u - Fraction(1, 5))
        assert not ok_below, f"{row['complement']} should attain lambda_max={u}"

    for row in fam["subgraphs_29_edge_of_k9_minus_2k3"]:
        comp_e = {(min(int(u), int(v)), max(int(u), int(v))) for u, v in row["complement_edges"]}
        g_edges = sorted(all_k9_edges - comp_e)
        assert len(g_edges) == int(row["num_edges"]) == 29
        u = parse_fraction(row["lambda_max_upper_bound"])
        ok_u, msg_u, _ = verify_hamiltonian_upper_bound(9, g_edges, u)
        assert ok_u, f"{row['complement']}: {msg_u}"
        if row["lambda_max_is_exact_48"]:
            assert u == Fraction(48)
            ok_below, _, _ = verify_hamiltonian_upper_bound(9, g_edges, u - Fraction(1, 5))
            assert not ok_below
        else:
            assert u < Fraction(48)


def test_b2_portfolio_completeness_duplicate_key_and_crlf_rejection(cert_bundle: dict, tmp_path: Path) -> None:
    """Reject empty portfolios, missing/duplicate IDs, duplicate JSON keys, and CRLF across all loaders."""
    # 1. Empty exact_baselines / flagship_non_complete must be rejected
    empty_bundle = copy.deepcopy(cert_bundle)
    empty_bundle["exact_baselines"] = []
    empty_bundle["flagship_non_complete"] = []
    empty_p = tmp_path / "empty_bundle.json"
    empty_p.write_bytes((json.dumps(empty_bundle, indent=2) + "\n").encode("utf-8"))
    rep_empty = verify_certificate_bundle(empty_p)
    assert rep_empty["ok"] is False and rep_empty["stage"] == "portfolio_completeness"

    # 2. Missing flagship ID must be rejected
    short_bundle = copy.deepcopy(cert_bundle)
    short_bundle["flagship_non_complete"] = short_bundle["flagship_non_complete"][:-1]
    short_p = tmp_path / "short_bundle.json"
    short_p.write_bytes((json.dumps(short_bundle, indent=2) + "\n").encode("utf-8"))
    rep_short = verify_certificate_bundle(short_p)
    assert rep_short["ok"] is False and rep_short["stage"] == "portfolio_completeness"

    # 3. Duplicate JSON keys must be rejected by load_json_strict and verify_certificate_bundle
    dup_p = tmp_path / "dup.json"
    dup_p.write_bytes(b'{"schema": "a", "schema": "b"}\n')
    with pytest.raises(ValueError, match="duplicate JSON key"):
        load_json_strict(dup_p)
    rep_dup = verify_certificate_bundle(dup_p)
    assert rep_dup["ok"] is False and rep_dup["stage"] == "load_json_strict"

    # 4. CRLF line endings must be rejected by load_json_strict and verify_certificate_bundle
    crlf_p = tmp_path / "crlf.json"
    crlf_p.write_bytes(CERT_PATH.read_bytes().replace(b"\n", b"\r\n"))
    with pytest.raises(ValueError, match="CRLF"):
        load_json_strict(crlf_p)
    rep_crlf = verify_certificate_bundle(crlf_p)
    assert rep_crlf["ok"] is False and rep_crlf["stage"] == "load_json_strict"


def test_cli_check_scripts_reproducibility() -> None:
    """Verify --check passes cleanly under both python and python -O on both CLI scripts."""
    for flags in ([], ["-O"]):
        for script in (GEN_SCRIPT, RENDER_SCRIPT):
            res = subprocess.run(
                [sys.executable, *flags, str(script), "--check"],
                cwd=str(ROOT),
                capture_output=True,
                text=True,
                check=False,
            )
            assert res.returncode == 0, f"{script.name} {flags} --check failed:\n{res.stdout}\n{res.stderr}"


def test_deliverables_hygiene_no_host_paths_or_attribution() -> None:
    """Scan all new deliverables for forbidden host paths, temp paths, or AI/model attribution strings."""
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
        CERT_PATH,
        CENSUS_PATH,
        Path(__file__),
    ]
    for path in deliverables:
        assert path.exists(), f"Missing deliverable {path}"
        hit = pat.search(path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8"))
        assert hit is None, f"Hygiene hit in {path.name}: {hit.group(0)!r}"
