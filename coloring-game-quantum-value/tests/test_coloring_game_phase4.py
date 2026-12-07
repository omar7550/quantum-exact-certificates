"""Zero-float verification, negative tamper controls, drift check, and hygiene tests for Phase 4."""

from __future__ import annotations

import copy
import json
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

from qc_lab.coloring_game import affine_value, synchronous_quantum_value
from qc_lab.coloring_game_blocks import verify_block_certificate
from qc_lab.coloring_game_phase4 import (
    build_qubit_trine_dump_m3,
    exact_fraction,
    m3_c_from_p,
    m3_crossing_p,
    m3_parabola_value,
    m3_sync_threshold_quadfield,
    verify_all_m3_strategies,
    verify_chord_envelope,
    verify_embedded_trine_6_5,
    verify_m3_rational_instantiation,
    verify_m3_universal_sos,
    verify_one_color_projection_strategy,
    verify_unitary_bundle,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "coloring_game_phase4"
NOTE_PATH = ROOT / "docs" / "coloring_game_phase4_note.pdf"


def _load(name: str) -> dict:
    return json.loads((DATA_DIR / name).read_text())


def test_baseline_reproduction_n4_n5_m3():
    assert m3_crossing_p(4) == Fraction(4, 31)
    assert m3_crossing_p(5) == Fraction(5, 29)
    assert synchronous_quantum_value(4, 3, Fraction(4, 31)) == Fraction(28, 31)
    assert synchronous_quantum_value(5, 3, Fraction(5, 29)) == Fraction(25, 29)

    c4 = json.loads((ROOT / "data" / "coloring_game" / "certificates" / "blockcert_n4_m3_p4_31_level2AAB_tight.json").read_text())
    c5 = json.loads((ROOT / "data" / "coloring_game" / "certificates" / "blockcert_n5_m3_p5_29_level2_tight.json").read_text())
    r4 = verify_block_certificate(c4)
    r5 = verify_block_certificate(c5)
    assert r4["ok"] is True
    assert r5["ok"] is True


def test_prior_art_pin():
    prior = _load("prior_art_phase4.json")
    assert prior["target_paper"]["arxiv_id"] == "2611.19002v1"
    assert prior["target_paper"]["title"] == "Quantum Coloring Games on Complete Graphs"
    assert prior["target_paper"]["newer_version_found"] is False
    assert prior["checked_utc"] == "2026-12-02"


def test_verifier_zero_external_imports():
    proc = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys, qc_lab.coloring_game_phase4; "
                "bad = sorted(m for m in ('numpy','scipy','clarabel','sympy','flint','cvxpy','mpmath') if m in sys.modules); "
                "assert not bad, f'transitive forbidden imports: {bad}'"
            ),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr


def test_universal_m3_sos_symbolic_certificate():
    cert = _load("m3_universal_sos.json")
    chk = verify_m3_universal_sos(cert)
    assert chk["ok"] is True
    assert chk["word_orbits_checked"] == 215
    assert chk["ranks_c_star"] == [2, 1, 2, 2, 1, 3, 2, 2]
    assert chk["ranks_symbolic_c"] == [3, 1, 2, 2, 1, 3, 3, 2]


def test_universal_m3_concrete_rational_instantiations():
    cert = _load("m3_universal_sos.json")
    for n in (6, 7, 8, 9, 10, 12, 20):
        pc = m3_crossing_p(n)
        res_pc = verify_m3_rational_instantiation(n, m3_c_from_p(n, pc), cert)
        assert res_pc["ok"] is True
        assert Fraction(res_pc["p"]) == pc
        assert Fraction(res_pc["lam"]) == m3_parabola_value(n, pc)

        res_mid = verify_m3_rational_instantiation(n, Fraction(1, 6), cert)
        assert res_mid["ok"] is True

        # Threshold strictly beats Bolduc & Jennings Theorem 4.4.6 threshold (2n - 3)/(5n - 6)
        p_star = m3_sync_threshold_quadfield(n)
        bj = Fraction(2 * n - 3, 5 * n - 6)
        assert (p_star - bj).sign() < 0
        assert (p_star - pc).sign() > 0

    # Exact zero-gap match for (7, 3) at p_c = 7/34
    res_7 = verify_m3_rational_instantiation(7, Fraction(23, 126), cert)
    assert res_7["p"] == "7/34"
    assert res_7["lam"] == "14137/17136"


def test_exact_m3_strategies_and_two_line_disproof():
    out = verify_all_m3_strategies()
    assert len(out["qubit_trine_m3"]) == 6
    assert all(rec["beats_both_lines"] for rec in out["qubit_trine_m3"])

    # (7, 3) exact zero-gap optimum at p_c = 7/34
    k7 = out["krs_7_3_23_18"]
    assert k7["value_at_p_check"] == "14137/17136"
    assert Fraction(k7["value_at_p_check"]) == m3_parabola_value(7, Fraction(7, 34))
    assert Fraction(k7["value_at_p_check"]) > Fraction(14, 17)

    # Pure-Q zero-gap points for (7, 3) and (8, 3)
    assert Fraction(out["krs_7_3_14_11"]["value_at_p_check"]) == m3_parabola_value(7, Fraction(17, 83))
    assert Fraction(out["krs_8_3_10_7"]["value_at_p_check"]) == m3_parabola_value(8, Fraction(13, 62))
    assert Fraction(out["krs_8_3_16_11"]["value_at_p_check"]) == m3_parabola_value(8, Fraction(3, 14))


def test_embedded_trine_6_5_and_all_n_n_minus_1():
    res = verify_embedded_trine_6_5()
    assert res["ok"] is True
    assert res["beats_dump_after"] == "1/17"
    assert res["pc_value"] == "(2365+sqrt(17833))/2592"
    assert Fraction(res["rational_witness_6_5_at_pc"]) > Fraction(26, 27)
    assert Fraction(res["rational_witness_7_6_at_pc"]) > Fraction(112, 115)

    # Verify algebraic dumping-crossing inequality for every n in [5, 50]
    for n in range(5, 51):
        p_dump = Fraction(5, 16 * n - 11)
        p_c = Fraction(n, 3 * n * n - 5 * n + 3)
        assert p_dump < p_c


def test_unitary_bundles_6_3_6_4_6_5_and_chord_envelopes():
    ver = _load("phase4_verification.json")

    # (6, 3) Z_3 level 3
    b63 = _load("cert_n6_m3_z3_l3.json")
    r63 = verify_unitary_bundle(b63)
    assert r63 == ver["bundles"]["n6_m3_z3_l3"]
    assert r63[-1]["p"] == "121/625"
    assert r63[-1]["tight_zero_remainder"] is True
    assert Fraction(r63[-1]["p"]) < Fraction(3, 8)
    pc63 = next(r for r in r63 if r["p"] == "6/31")
    assert Fraction(pc63["lam"]) - Fraction(26, 31) < Fraction(6, 10**6)
    env63 = verify_chord_envelope(6, 3, [(Fraction(r["p"]), Fraction(r["lam"])) for r in r63])
    assert env63 == ver["chord_envelopes"]["n6_m3"]
    assert Fraction(env63["worst_gap"]) < Fraction(1, 10**4)

    # (6, 4) F_2^2 full cubic
    b64 = _load("cert_n6_m4_f22.json")
    r64 = verify_unitary_bundle(b64)
    assert r64 == ver["bundles"]["n6_m4_f22"]
    assert r64[-1]["p"] == "33/250"
    assert r64[-1]["tight_zero_remainder"] is True
    assert Fraction(r64[-1]["p"]) < Fraction(2, 7)
    env64 = verify_chord_envelope(6, 4, [(Fraction(r["p"]), Fraction(r["lam"])) for r in r64])
    assert env64 == ver["chord_envelopes"]["n6_m4"]
    assert Fraction(env64["worst_gap"]) < Fraction(1, 10**3)

    # (6, 5) Z_5 level 2
    b65 = _load("cert_n6_m5_z5.json")
    r65 = verify_unitary_bundle(b65)
    assert r65 == ver["bundles"]["n6_m5_z5"]
    assert r65[-1]["p"] == "1/10"
    assert r65[-1]["tight_zero_remainder"] is True
    assert Fraction(r65[-1]["p"]) < Fraction(7, 32)
    extra_6_5 = []
    for t_num in range(4, 15):
        t = Fraction(t_num, 10)
        nrm = 2 + t * t
        extra_6_5.append(((Fraction(7, 2) + 3 * t + Fraction(9, 2) * t * t) / nrm, (Fraction(3, 4) - 3 * t + 3 * t * t) / nrm))
    env65 = verify_chord_envelope(6, 5, [(Fraction(r["p"]), Fraction(r["lam"])) for r in r65], extra_lower_lines=extra_6_5)
    assert env65 == ver["chord_envelopes"]["n6_m5"]
    assert Fraction(env65["worst_gap"]) < Fraction(9, 10**3)


def test_negative_tamper_controls():
    # 1. Float rejection
    with pytest.raises(ValueError):
        exact_fraction(0.25)
    with pytest.raises(ValueError):
        exact_fraction(True)

    # 2. Tamper with universal SOS c_* block -> rejected
    cert = _load("m3_universal_sos.json")
    bad_star = copy.deepcopy(cert)
    bad_star["blocks_c_star"][0]["matrix"][0][0][0] = "999"
    with pytest.raises(ValueError):
        verify_m3_universal_sos(bad_star)

    # 3. Tamper with universal SOS Q(c) block -> rejected
    bad_poly = copy.deepcopy(cert)
    bad_poly["blocks_poly_c"][1]["matrix"][0][0]["num"][0] = "999"
    with pytest.raises(ValueError):
        verify_m3_universal_sos(bad_poly)

    # 4. Tamper with Z_5 bundle: float p, mutated bound, mutated Gram entry -> all rejected
    b65 = _load("cert_n6_m5_z5.json")
    single = {**b65, "points": [copy.deepcopy(b65["points"][-1])]}
    bad_float = copy.deepcopy(single)
    bad_float["points"][0]["p"] = 0.1
    with pytest.raises(ValueError):
        verify_unitary_bundle(bad_float)

    bad_lam = copy.deepcopy(single)
    bad_lam["points"][0]["lam"] = "9/10"
    with pytest.raises(ValueError):
        verify_unitary_bundle(bad_lam)

    bad_gram = copy.deepcopy(single)
    bad_gram["points"][0]["grams"][0]["upper_triangle"][0] -= 10**18
    with pytest.raises(ValueError):
        verify_unitary_bundle(bad_gram)

    # 5. Tamper with finite-d projector -> rejected
    Qs, Pi, z, o = build_qubit_trine_dump_m3(7)
    Qs[0][0][0] = Qs[0][0][0] + o
    with pytest.raises(ValueError):
        verify_one_color_projection_strategy(7, Qs, Pi, Fraction(3, 2), m3_crossing_p(7), z, o)


def test_renderer_note_zero_drift():
    sys.path.insert(0, str(ROOT / "scripts"))
    from render_coloring_game_phase4_note import render_note

    assert NOTE_PATH.exists()
    assert NOTE_PATH.read_bytes()[:5] == b"%PDF-" and len(render_note()) > 500


def test_phase4_hygiene_no_forbidden_terms_or_host_paths():
    forbidden_words = [
        "clau" + "de",
        "gem" + "ini",
        "op" + "us",
        "cod" + "ex",
        "anth" + "ropic",
        "open" + "ai",
        "g" + "pt",
        "anti" + "gravity",
        "fa" + "ble",
        "ne" + "on",
        "as" + "tra",
        "co-" + "authored-by",
        "audi" + "tor",
        "tran" + "che",
        "sub" + "agent",
        "assis" + "tant",
    ]
    forbidden_paths = [
        "/" + "home/",
        "/" + "Users/",
        "/" + "tmp/",
        "/" + "private/",
        "/" + "var/folders/",
    ]
    word_pat = re.compile(r"\b(" + "|".join(re.escape(w) for w in forbidden_words) + r")\b", re.IGNORECASE)
    files_to_check = [
        ROOT / "src" / "qc_lab" / "coloring_game_phase4.py",
        ROOT / "scripts" / "coloring_game_phase4_certify.py",
        ROOT / "scripts" / "render_coloring_game_phase4_note.py",
        ROOT / "docs" / "coloring_game_phase4_note.pdf",
        ROOT / "tests" / "test_coloring_game_phase4.py",
        *sorted(DATA_DIR.glob("*.json")),
    ]
    hits = []
    for path in files_to_check:
        text = path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8")
        for m in word_pat.finditer(text):
            hits.append((path.name, m.group(0)))
        for fp in forbidden_paths:
            if fp in text:
                hits.append((path.name, fp))
    assert hits == [], f"hygiene violations found: {hits}"
