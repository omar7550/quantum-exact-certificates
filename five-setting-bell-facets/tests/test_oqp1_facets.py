"""Tests for the (2,5,3,2) facet classes of arXiv:2611.37893v1 (Table 2) and their quantum bounds."""

from __future__ import annotations

import codecs
import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

from qc_lab.oqp1_facets import (
    facet_report,
    functional_from_row,
    npa_basis,
    parse_affine,
    reduce_word,
    word_product,
)

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "oqp1_facets"


def _load(name):
    return json.loads((DATA / name).read_text())


# ---------------------------------------------------------------------------------------------
# T0: transcription and exact facet verification
# ---------------------------------------------------------------------------------------------


def test_transcription_rows_are_verbatim_and_parse():
    table = _load("table2_facets.json")
    assert [r["class"] for r in table["classes"]] == list(range(1, 11))
    for r in table["classes"]:
        line = r["tex_line_verbatim"]
        assert line.strip().startswith(f"{r['class']} & {r['m']} &")
        assert f"${r['g_tex']}$" in line
        assert ",\\; ".join(r["ells_tex"]) in line
        assert len(r["ells_tex"]) == r["m"]
    assert parse_affine("1+r-c") == {"1": 1, "r0": 0, "r1": 1, "r2": 1, "c0": 0, "c1": -1, "c2": -1}
    assert parse_affine("2r_1+r_2")["r1"] == 2


def test_t0_every_row_is_a_facet_exactly():
    table = _load("table2_facets.json")
    for r in table["classes"]:
        F = functional_from_row(r["g_tex"], r["ells_tex"])
        rep = facet_report(F, 5)
        assert rep["n_deterministic"] == 288
        assert rep["valid"] and rep["min_value"] == 0
        assert rep["affine_rank_saturating"] == 28 == rep["dimension_D"] - 1
        assert rep["indispensable_settings"] == list(range(1, r["m"] + 1))
        rep_m = facet_report(F, r["m"])
        assert rep_m["is_facet"]


def test_t0_committed_summary_matches_recomputation():
    out = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "oqp1_t0_verify_facets.py")], capture_output=True, text=True, check=True
    )
    assert '"t0_pass": true' in out.stdout
    summary = _load("t0_facet_verification.json")
    assert summary["t0_pass"] is True
    assert summary["class_counts_by_m"] == {"1": 1, "2": 1, "3": 3, "4": 3, "5": 2}
    assert summary["saturating_counts_classes_9_10"] == {"9": 50, "10": 64}
    cc = summary["cope_colbeck_2332"]
    assert cc["orbit_sizes_match_published"] and cc["total_facets_2332"] == 1260
    assert {r["class"]: r["equivalent_to_cope_colbeck"] for r in cc["classes"]} == {
        1: [],
        2: [],
        3: ["I2"],
        4: ["I3"],
        5: ["I1"],
    }


def test_word_algebra_relations():
    # A^x_1 A^x_2 = 0, A^x_a A^x_a = A^x_a, B_y B_y = B_y, Alice and Bob commute.
    assert reduce_word(((0, 1), (0, 2)), ()) is None
    assert reduce_word(((0, 1), (0, 1)), ()) == (((0, 1),), ())
    assert reduce_word((), (3, 3, 2)) == ((), (3, 2))
    u = (((0, 1),), (1,))
    v = (((1, 2),), (2,))
    assert word_product(u, v) == (((0, 1), (1, 2)), (1, 2))
    assert len(npa_basis("1+A+B+AB")) == 30
    assert len(npa_basis("1+A+B+AA+AB+BB")) == 58


# ---------------------------------------------------------------------------------------------
# T1 / T2: exact re-verification from committed data, and the generated note
# ---------------------------------------------------------------------------------------------


def _strip(obj):
    if isinstance(obj, dict):
        return {k: _strip(v) for k, v in obj.items() if k != "seconds"}
    if isinstance(obj, list):
        return [_strip(v) for v in obj]
    return obj


def test_small_certificates_and_strategies_exactly():
    """Certificates with Gram size <= 30 and every strategy, re-verified inside the test."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import oqp1_certify as oc

    table = _load("table2_facets.json")
    rows = {r["class"]: r for r in table["classes"]}
    committed = {c["class"]: c for c in _load("t1_results.json")["classes"]}
    for k in range(2, 11):
        F = functional_from_row(rows[k]["g_tex"], rows[k]["ells_tex"])
        _, psi, alice, bob = oc.load_strategy(DATA / "strategies" / f"class{k}.json")
        from qc_lab.oqp1_facets import behaviour_from_strategy, is_nonsignalling, verify_gram_certificate

        p, checks = behaviour_from_strategy(psi, alice, bob)
        p5 = oc.pad_bob(p)
        assert checks["projective_and_complete"] and is_nonsignalling(p5)
        val = F.value(p5)
        assert val < 0
        assert Fraction(committed[k]["achievable"]["value"]) == val
        meta, basis, G, lam = oc.load_certificate(DATA / "certificates" / f"class{k}.json")
        assert Fraction(committed[k]["bound"]["lam"]) == lam
        assert lam <= val
        if len(basis) <= 30:
            ok, msg = verify_gram_certificate(F, basis, G, lam)
            assert ok, msg


def test_certify_script_reproduces_committed_results(tmp_path):
    """Full exact re-verification (all certificates, including the large Gram matrices)."""
    before1 = _strip(_load("t1_results.json"))
    before2 = _strip(_load("t2_results.json"))
    subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "oqp1_certify.py"), "--out-dir", str(tmp_path)],
        check=True,
        capture_output=True,
    )
    after1 = _strip(json.loads((tmp_path / "t1_results.json").read_text()))
    after2 = _strip(json.loads((tmp_path / "t2_results.json").read_text()))
    assert before1 == after1
    assert before2 == after2
    assert all(c["bound"]["certified"] and c["consistent"] for c in after1["classes"])
    assert all(c["achievable"]["violation"] for c in after1["classes"])
    assert max(c["bound"]["basis_size"] for c in after1["classes"]) < 200
    assert after2["t2_proved"] is True


def test_t2_construction_exact():
    res = _load("t2_results.json")
    assert res["t2_proved"] is True
    assert res["nonlocal"] and Fraction(res["F_value"]) < 0
    assert res["all_five_restrictions_local"] and res["sets_of_four"]
    assert len(res["restrictions"]) == 5
    assert all(Fraction(r["min_weight"]) > 0 for r in res["restrictions"])


def test_no_host_paths_or_attribution_in_committed_files():
    files = [p for p in DATA.rglob("*") if p.is_file()]
    files += list((ROOT / "scripts").glob("*oqp1*.py"))
    files += [ROOT / "src" / "qc_lab" / "oqp1_facets.py", Path(__file__)]
    note = ROOT / "docs" / "oqp1_five_setting_facets_note.pdf"
    if note.exists():
        files.append(note)
    # The forbidden strings are stored rot13-encoded so that this file does not contain them.
    words = [
        codecs.decode(w, "rot13")
        for w in ("/ubzr/", "/Hfref/", "pb-nhguberq-ol", "naguebcvp", "bcranv", "pynhqr", "trzvav", "pungtcg", "tcg-", "fbaarg", "bchf ")
    ]
    pat = re.compile("|".join(re.escape(w) for w in words), re.IGNORECASE)
    for f in files:
        hit = pat.search(f.read_text(errors="ignore"))
        assert hit is None, f"{f.name}: {hit.group(0) if hit else ''}"
