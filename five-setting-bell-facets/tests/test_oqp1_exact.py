"""Tests for the exact values over Q(sqrt 2) and the other phase-2 results for the (2,5,3,2) classes."""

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

from qc_lab.qsqrt2 import QS2, SQRT2, psd_ldl, qs2

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "oqp1_exact"


def _dec(x: QS2) -> Decimal:
    getcontext().prec = 120
    return Decimal(x.a.numerator) / Decimal(x.a.denominator) + Decimal(x.b.numerator) / Decimal(x.b.denominator) * Decimal(2).sqrt()


# ---------------------------------------------------------------------------------------------
# Field arithmetic and sign decisions
# ---------------------------------------------------------------------------------------------


def test_field_operations():
    x, y = qs2(Fraction(3, 7), -2), qs2(-1, Fraction(5, 3))
    assert SQRT2 * SQRT2 == qs2(2)
    assert (x * y) / y == x
    assert x * x.inverse() == qs2(1)
    assert x.norm() == Fraction(9, 49) - 8
    assert (x + y) - y == x
    assert qs2(1, -1) * qs2(1, 1) == qs2(-1)


def test_sign_decisions_against_high_precision():
    rng = random.Random(7)
    cases = [qs2(1393, -985), qs2(-1393, 985), qs2(99, -70), qs2(-3363, 2378), qs2(0, -1), qs2(5, 0), qs2(0)]
    for _ in range(400):
        cases.append(qs2(Fraction(rng.randint(-10**6, 10**6), rng.randint(1, 999)), Fraction(rng.randint(-10**6, 10**6), rng.randint(1, 999))))
    for x in cases:
        d = _dec(x)
        expected = (d > 0) - (d < 0)
        assert x.sign() == expected, x
    # Convergents of sqrt 2 alternate around it: 1393/985 < sqrt 2 < 3363/2378
    assert qs2(1393, -985).sign() == -1 and qs2(3363, -2378).sign() == 1
    assert qs2(99, -70).sign() == 1 and qs2(140, -99).sign() == -1


def test_psd_ldl_uses_the_real_embedding():
    # [[1, sqrt2], [sqrt2, 2]] is PSD of rank 1; replacing 2 by 199/100 makes it indefinite.
    assert psd_ldl([[qs2(1), SQRT2], [SQRT2, qs2(2)]])[0]
    assert not psd_ldl([[qs2(1), SQRT2], [SQRT2, qs2(Fraction(199, 100))]])[0]
    # sqrt2 - 1 > 0 in the real embedding although its Galois conjugate -sqrt2 - 1 is negative
    assert psd_ldl([[qs2(-1, 1)]])[0]
    assert not psd_ldl([[qs2(-1, -1)]])[0]
    # random Gram matrices over Q(sqrt 2) are PSD; subtracting a large multiple of e1 e1^T is not
    rng = random.Random(3)
    for _ in range(5):
        V = [[qs2(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(3)] for _ in range(5)]
        G = [[sum((V[i][k] * V[j][k] for k in range(3)), qs2(0)) for j in range(5)] for i in range(5)]
        assert psd_ldl(G)[0]
        G[0][0] = G[0][0] - qs2(1000)
        assert not psd_ldl(G)[0]


# ---------------------------------------------------------------------------------------------
# Committed results
# ---------------------------------------------------------------------------------------------


def test_exact_certify_reproduces_committed_results(tmp_path):
    subprocess.run(
        [sys.executable, str(ROOT / "scripts" / "oqp1_exact_certify.py"), "--out-dir", str(tmp_path)], check=True, capture_output=True
    )
    fresh = json.loads((tmp_path / "exact_results.json").read_text())
    committed = json.loads((DATA / "exact_results.json").read_text())
    assert fresh == committed
    targets = {r["class"]: tuple(r["target"]) for r in fresh["p1_p2"] if r["proved_min_equals_target"]}
    assert targets == {2: ("1/2", "-1/2"), 4: ("1/1", "-1/1"), 6: ("1/1", "-1/1"), 8: ("1/1", "-1/1"), 10: ("1/1", "-1/1")}
    assert fresh["p3_equality"]["equal_quantum_minima_classes_3_5"] is True
    assert all(r["verified"] for r in fresh["rational_certificates"])


def test_no_host_paths_or_attribution_in_new_files():
    files = [p for p in DATA.rglob("*") if p.is_file()]
    files += [ROOT / "scripts" / "oqp1_exact_certify.py"]
    files += [ROOT / "src" / "qc_lab" / "qsqrt2.py", ROOT / "src" / "qc_lab" / "oqp1_exact.py", ROOT / "src" / "qc_lab" / "oracles.py", Path(__file__)]
    words = [
        codecs.decode(w, "rot13")
        for w in ("/ubzr/", "/Hfref/", "pb-nhguberq-ol", "naguebcvp", "bcranv", "pynhqr", "trzvav", "pungtcg", "tcg-", "fbaarg", "bchf ")
    ]
    pat = re.compile("|".join(re.escape(w) for w in words), re.IGNORECASE)
    for f in files:
        hit = pat.search(f.read_text(errors="ignore"))
        assert hit is None, f"{f.name}: {hit.group(0) if hit else ''}"
