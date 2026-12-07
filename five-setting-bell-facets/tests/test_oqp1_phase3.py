"""Tests for phase 3 of the (2,5,3,2) facet classes: literature identification, hygiene, exact values."""

from __future__ import annotations

import codecs
import json
import random
import re
import subprocess
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

from qc_lab.qsqrt2 import QS2

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "oqp1_exact"


def test_literature_identification_is_reproduced():
    committed = json.loads((DATA / "literature_identification.json").read_text())
    sys.path.insert(0, str(ROOT / "scripts"))
    import oqp1_literature_identification as li
    from qc_lab.oqp1_facets import functional_from_row

    lit = json.loads((DATA / "literature_class5.json").read_text())
    table = json.loads((ROOT / "data" / "oqp1_facets" / "table2_facets.json").read_text())
    rows = {r["class"]: r for r in table["classes"]}
    F5 = functional_from_row(rows[5]["g_tex"], rows[5]["ells_tex"])
    F3 = functional_from_row(rows[3]["g_tex"], rows[3]["ells_tex"])
    for key in ("pironio2014_eq3", "brunner2008_eq5"):
        fresh = li.analyse(lit["inequalities"][key], F5)
        assert fresh == committed[key]
        assert fresh["identified"] and fresh["requires_output_lifting"]
    fresh3 = li.analyse(lit["inequalities"]["pironio2014_eq3"], F3)
    assert fresh3 == committed["class3_as_pironio2014_eq3"] and fresh3["identified"]
    # the printed constant of the 2008 expression violates its stated local bound; -1 does not
    cv = committed["brunner2008_eq5"]["constant_variants"]
    assert cv["printed"]["max_over_deterministic"] == "2" and cv["minus_one"]["max_over_deterministic"] == "0"


def test_qs2_coerces_to_fraction():
    x = QS2(1, "1/2")
    assert isinstance(x.a, Fraction) and isinstance(x.b, Fraction)
    assert x == QS2(Fraction(1), Fraction(1, 2))
    assert (x * x).a == Fraction(3, 2)


def test_no_forbidden_strings_in_phase3_files():
    words = [
        codecs.decode(w, "rot13")
        for w in ("/ubzr/", "/Hfref/", "pb-nhguberq-ol", "naguebcvp", "bcranv", "pynhqr", "trzvav", "pungtcg", "tcg-", "fbaarg", "bchf ")
    ]
    pat = re.compile("|".join(re.escape(w) for w in words), re.IGNORECASE)
    files = [ROOT / "README.md", Path(__file__)] + [p for p in DATA.rglob("*") if p.is_file()]
    files += list((ROOT / "scripts").glob("oqp1_*.py")) + list((ROOT / "src" / "qc_lab").glob("*.py"))
    for f in files:
        hit = pat.search(f.read_text(errors="ignore"))
        assert hit is None, f"{f.name}: {hit.group(0) if hit else ''}"


# ---------------------------------------------------------------------------------------------
# B1: classes 5 and 3 over Q(sqrt 6)(sqrt(4 - sqrt 6))
# ---------------------------------------------------------------------------------------------


def _class5_objects():
    sys.path.insert(0, str(ROOT / "scripts"))
    import oqp1_phase3_certify as pc
    from qc_lab.numfield_tower import Elem
    from qc_lab.oqp1_facets import functional_from_row
    from qc_lab.oqp1_phase3 import polynomial_with_letters

    c = json.loads((DATA / "class5_qsqrt6_certificate.json").read_text())
    s = json.loads((DATA / "class5_tower_strategy.json").read_text())
    K1, K2 = pc.build_fields(s["field_definition"])
    table = json.loads((ROOT / "data" / "oqp1_facets" / "table2_facets.json").read_text())
    row = next(r for r in table["classes"] if r["class"] == 5)
    F = functional_from_row(row["g_tex"], row["ells_tex"])
    poly = polynomial_with_letters(F, [[pc.parse_expr(d) for d in r_] for r_ in c["alice_expressions"]])
    basis = [(tuple(tuple(l) for l in w[0]), tuple(w[1])) for w in c["basis"]]
    n = len(basis)
    G = [[K1.zero()] * n for _ in range(n)]
    for i, r_ in enumerate(c["gram_upper"]):
        for jj, e in enumerate(r_):
            G[i][i + jj] = Elem.from_json(K1, e)
            G[i + jj][i] = G[i][i + jj]
    return K1, K2, poly, basis, G, Elem.from_json(K1, c["lam"])


def test_class5_exact_minimum_reproduced(tmp_path):
    subprocess.run([sys.executable, str(ROOT / "scripts" / "oqp1_phase3_certify.py"), "--out-dir", str(tmp_path)], check=True, capture_output=True)
    fresh = json.loads((tmp_path / "phase3_results.json").read_text())
    assert fresh == json.loads((DATA / "phase3_results.json").read_text())
    b1 = fresh["b1_class5"]
    assert b1["proved_min_class5"] and b1["proved_min_class3"]
    assert b1["target"] == ["2/5", "-4/15"]


def test_class5_certificate_mutations_are_rejected():
    from qc_lab.oqp1_phase3 import verify_gram_certificate_field

    K1, K2, poly, basis, G, lam = _class5_objects()
    assert verify_gram_certificate_field(poly, basis, G, lam)[0]
    # a larger bound
    assert not verify_gram_certificate_field(poly, basis, G, lam + Fraction(1, 10**12))[0]
    # one Gram entry changed
    G2 = [row[:] for row in G]
    G2[3][7] = G2[3][7] + Fraction(1, 10**9)
    G2[7][3] = G2[3][7]
    assert not verify_gram_certificate_field(poly, basis, G2, lam)[0]
    # PSD test alone: G is singular, so G - delta I is not PSD
    from qc_lab.numfield_tower import psd_ldl

    assert psd_ldl(G)[0]
    G3 = [[G[i][j] - (Fraction(1, 10**30) if i == j else 0) for j in range(len(G))] for i in range(len(G))]
    assert not psd_ldl(G3)[0]


def test_class5_strategy_mutation_and_field_checks(tmp_path):
    sys.path.insert(0, str(ROOT / "scripts"))
    import oqp1_phase3_certify as pc
    from qc_lab.numfield_tower import QuadField

    good = pc.verify_class5()
    assert good["proved_min_class5"]
    # the same data read in the field K1(sqrt(4 + sqrt 6)) is not an optimal strategy
    s = json.loads((DATA / "class5_tower_strategy.json").read_text())
    s["field_definition"]["K2"]["D_over_K1"] = ["4", "1"]
    p = tmp_path / "strategy_mutated.json"
    p.write_text(json.dumps(s))
    bad = pc.verify_class5(strategy_path=p)
    assert not bad["proved_min_class5"]
    # a square D is rejected by the non-square certificate: 7 + 2 sqrt 6 = (1 + sqrt 6)^2
    K1 = QuadField(6)
    try:
        QuadField(K1(7, 2), base=K1)
        raise AssertionError("square accepted")
    except ValueError:
        pass


def test_tower_sign_decisions_against_high_precision():
    from qc_lab.numfield_tower import QuadField

    getcontext().prec = 100
    K1 = QuadField(6)
    K2 = QuadField(K1(4, -1), base=K1)
    r6 = Decimal(6).sqrt()
    rho = (4 - r6).sqrt()

    def dec1(x):
        return Decimal(x.a.numerator) / x.a.denominator + Decimal(x.b.numerator) / x.b.denominator * r6

    rng = random.Random(11)
    for _ in range(300):
        a = K1(Fraction(rng.randint(-999, 999), rng.randint(1, 99)), Fraction(rng.randint(-999, 999), rng.randint(1, 99)))
        b = K1(Fraction(rng.randint(-999, 999), rng.randint(1, 99)), Fraction(rng.randint(-999, 999), rng.randint(1, 99)))
        x = K2(a, b)
        d = dec1(a) + dec1(b) * rho
        assert x.sign() == (d > 0) - (d < 0)
        assert a.sign() == (dec1(a) > 0) - (dec1(a) < 0)


# ---------------------------------------------------------------------------------------------
# B2/B3: symmetry-reduced rational certificates
# ---------------------------------------------------------------------------------------------


def test_symmetric_rational_certificates_and_mutation():
    sys.path.insert(0, str(ROOT / "scripts"))
    import oqp1_phase3_certify as pc
    from qc_lab.oqp1_facets import functional_from_row, gram_identity_residuals
    from qc_lab.oqp1_phase3 import polynomial_with_letters

    res = json.loads((DATA / "phase3_results.json").read_text())["rational_symmetric"]
    assert res and all(r["verified"] and r["letter_expressions_valid"] for r in res)
    assert all(Fraction(r["gap"]) > 0 for r in res)
    c = json.loads((DATA / "symmetric_certificates" / "class7_level3_symmetric.json").read_text())
    table = json.loads((ROOT / "data" / "oqp1_facets" / "table2_facets.json").read_text())
    row = next(r for r in table["classes"] if r["class"] == 7)
    F = functional_from_row(row["g_tex"], row["ells_tex"])
    poly = polynomial_with_letters(F, [[pc.parse_expr(d) for d in r_] for r_ in c["alice_expressions"]])
    basis = [(tuple(tuple(l) for l in w[0]), tuple(w[1])) for w in c["basis"]]
    n = len(basis)
    G = [[Fraction(0)] * n for _ in range(n)]
    for i, r_ in enumerate(c["gram_upper"]):
        for jj, e in enumerate(r_):
            G[i][i + jj] = Fraction(e)
            G[i + jj][i] = G[i][i + jj]
    lam = Fraction(c["lam"])
    assert not gram_identity_residuals(poly, basis, G, lam)
    assert gram_identity_residuals(poly, basis, G, lam + Fraction(1, 10**12))
    # an invalid elimination is detected
    bad = [[pc.parse_expr(d) for d in r_] for r_ in c["alice_expressions"]]
    bad[1][0] = {(): 1, (1, 1): -1}
    assert not pc.elimination_valid(bad)


def test_blockwise_psd_check_of_class9_and_mutations():
    sys.path.insert(0, str(ROOT / "scripts"))
    import oqp1_phase3_certify as pc

    c = json.loads((DATA / "symmetric_certificates" / "class9_level3aaa_symmetric.json").read_text())
    basis = [(tuple(tuple(l) for l in w[0]), tuple(w[1])) for w in c["basis"]]
    n = len(basis)
    G = [[Fraction(0)] * n for _ in range(n)]
    for i, r_ in enumerate(c["gram_upper"]):
        for jj, e in enumerate(r_):
            G[i][i + jj] = Fraction(e)
            G[i + jj][i] = G[i][i + jj]
    ok, msg = pc.psd_by_symmetry_blocks(basis, G, c["symmetry_generators"])
    assert ok, msg
    # breaking the invariance is detected
    G1 = [row[:] for row in G]
    G1[5][5] += Fraction(1, 10**20)
    assert not pc.psd_by_symmetry_blocks(basis, G1, c["symmetry_generators"])[0]
    # an invariant but indefinite matrix is rejected: G - delta I with delta above the smallest eigenvalue
    G2 = [[G[i][j] - (Fraction(1, 10**6) if i == j else 0) for j in range(n)] for i in range(n)]
    assert not pc.psd_by_symmetry_blocks(basis, G2, c["symmetry_generators"])[0]
