"""Exact checks of the qudit triorthogonal verifier and the certified [[15,1,4]]_7 code."""

from __future__ import annotations

import itertools
import json
import re
import subprocess
import sys
from pathlib import Path

from qc_lab.qudit_triorthogonal import (
    certify_code,
    code_text,
    is_z_logical,
    nullspace_mod_p,
    parse_code_text,
    rank_mod_p,
    sha256_file,
    triorthogonality_report,
    unit_coefficient_cost,
    z_logicals_of_weight,
    z_logicals_of_weight_naive,
)

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "qudit_triorthogonal"
CODE_FILE = DATA / "codes" / "qt-p7-15-1-4.txt"
CERT_FILE = DATA / "certificates" / "qt-p7-15-1-4.json"


def _load_certified_code():
    return parse_code_text(CODE_FILE.read_text())


def _mutations(H: list[list[int]], cc: list[int], p: int, d_claimed: int):
    n = len(cc)
    m1 = [row[:] for row in H]
    m1[1][1] = (m1[1][1] + 1) % p  # one stabilizer entry changed (not a cube-root scaling of a unit column)
    yield "entry", m1, cc, d_claimed
    m2 = cc[:]
    m2[0] = (m2[0] % (p - 1)) + 1 if p > 2 else 1
    if m2[0] == cc[0]:
        m2[0] = (m2[0] + 1) % p or 1
    yield "coefficient", H, m2, d_claimed
    m3 = [row[:] for row in H]
    m3[2] = [(a + b) % p for a, b in zip(m3[1], m3[1])]  # dependent stabilizer rows
    yield "dependent rows", m3, cc, d_claimed
    yield "zero coefficient", H, [0] + cc[1:], d_claimed
    yield "distance claim + 1", H, cc, d_claimed + 1
    m6 = [row[:] for row in H]
    for row in m6[1:]:
        row[1] = row[0]  # columns 0 and 1 share their stabilizer part
    if m6[0][1] == m6[0][0]:
        m6[0][1] = (m6[0][1] + 1) % p
    yield "parallel stabilizer columns", m6, cc, d_claimed
    assert n > 2


def test_rank_and_nullspace_small():
    M = [[1, 2, 0], [2, 4, 0], [0, 1, 1]]
    assert rank_mod_p(M, 7) == 2
    ker = nullspace_mod_p(M, 3, 7)
    assert len(ker) == 1
    assert all(sum(a * b for a, b in zip(row, ker[0])) % 7 == 0 for row in M)


def test_mutated_copies_rejected():
    H, cc, p = _load_certified_code()
    for label, Hm, cm, d in _mutations(H, cc, p, 4):
        cert = certify_code(Hm, cm, p, d, naive_crosscheck=False)
        assert not cert["certified"], label


def test_two_distance_methods_agree_on_mutant():
    H, _, p = _load_certified_code()
    Hm = [row[:] for row in H]
    for row in Hm[1:]:
        row[1] = row[0]
    if Hm[0][1] == Hm[0][0]:
        Hm[0][1] = (Hm[0][1] + 1) % p
    for w in (1, 2, 3):
        assert z_logicals_of_weight(Hm, p, w)[0] == z_logicals_of_weight_naive(Hm, p, w)
    assert z_logicals_of_weight(Hm, p, 2)[0] > 0


def test_triorthogonality_report_counts():
    H, cc, p = _load_certified_code()
    rep = triorthogonality_report(H, cc, p)
    m = len(H)
    assert rep["conditions_total"] == len(list(itertools.combinations_with_replacement(range(m), 3))) - 1 == 34
    assert rep["conditions_checked"] == {"single": 4, "pair": 20, "triple": 10}
    assert rep["lambda"] == 6 and rep["triorthogonal"]


def test_unit_cost():
    assert unit_coefficient_cost([1, 6, 2, 3], 7) == min(1 + 1 + 2 + 3, 2 + 2 + 3 + 1, 3 + 3 + 1 + 2)
    assert unit_coefficient_cost([1, 2], 3) is None


def test_certificate_matches_code_file():
    cert = json.loads(CERT_FILE.read_text())
    path = ROOT / cert["file"]
    assert sha256_file(path) == cert["sha256"]
    H, c, p = parse_code_text(path.read_text())
    fresh = certify_code(H, c, p, 4, naive_crosscheck=True)
    assert fresh["certified"] and cert["certified"]
    assert (fresh["n"], fresh["k"], fresh["distance"]["d"], p) == (15, 1, 4, 7)
    assert fresh["distance"]["A_d"] == cert["A_d"] == 792
    assert {str(k): v for k, v in fresh["distance"]["counts_by_weight"].items()} == cert["z_logicals_by_weight_method1"]
    assert {str(k): v for k, v in fresh["naive_counts_by_weight"].items()} == cert["z_logicals_by_weight_method2"]
    assert cert["z_logicals_by_weight_method1"] == {"1": 0, "2": 0, "3": 0, "4": 792}
    assert is_z_logical(H, p, cert["witness"]) and sum(1 for x in cert["witness"] if x) == 4
    assert code_text(H, c, p, [l[2:] for l in path.read_text().splitlines() if l.startswith("# ")]) == path.read_text()


def test_certify_script_check_mode():
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "qudit_triorth_certify.py"), "--check"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "ALL CERTIFIED (committed files match)" in r.stdout


def test_comparison_entries():
    comp = json.loads((DATA / "comparison.json").read_text())
    allowed = set(comp["status_vocabulary"])
    assert {e["status"] for e in comp["entries"]} <= allowed
    for e in comp["entries"]:
        assert e["source"] and e["pin"]
    p7 = [e["length"] for e in comp["entries"] if e["p"] == 7 and isinstance(e["length"], int)]
    assert min(p7) == 15 and sorted(p7)[1] == 16


def test_sources_pinned():
    src = json.loads((DATA / "sources.json").read_text())["sources"]
    s1 = src["arXiv:2610.29457v1"]
    assert s1["eprint_sha256"] == "58b2b60f8490f1d291d0bfd61f77182e2cd774fe728f37ebbb5d8a3d8cab0868"
    texts = {q["label"]: q["text"] for q in s1["quotes"]}
    assert any("\\lambda:=\\tau_{\\mathbf c}(y,y,y)\\neq0" in t for t in texts.values())
    assert any("between $20$ and $28$ and between $12$ and $20$" in t for t in texts.values())
    assert src["zenodo:10.5281/zenodo.24684549"]["version"] == "4.0"


def _first_ints(row: str) -> list:
    out = []
    for cell in row.split("&"):
        m = re.search(r"\$(?:\\mathbf\{)?(\d+)", cell)
        out.append(int(m.group(1)) if m else None)
    return out


def test_population_is_the_d4_rows_and_higher_rows_are_not_shorter():
    src = json.loads((DATA / "sources.json").read_text())["sources"]
    comp = json.loads((DATA / "comparison.json").read_text())
    lengths = {p: {e["length"] for e in comp["entries"] if e["p"] == p and isinstance(e["length"], int)}
               for p in (3, 7)}
    zen = {q["label"]: q["text"] for q in src["zenodo:10.5281/zenodo.24684549"]["quotes"]}
    assert zen["README table row for p = 7"].startswith("| 7 | [[16,1,4]]_7 |")
    expected = {3: set(), 7: {15, 16}}  # the certified code and the code of the Zenodo record
    tables = (
        ("arXiv:2610.29457v1", "Table 2 (tab:best)", "$d$ & $p=3$ & $p=5$ & $p=7$\\\\", {3: [1], 7: [3]}),
        ("arXiv:2610.08012v1", "Table 1 (tab:records)", None, {3: [1, 2, 3], 7: [7, 8, 9]}),
    )
    for key, table, heads, cols in tables:
        quotes = {q["label"]: q["text"] for q in src[key]["quotes"]}
        if heads is not None:
            assert quotes[f"{table}, column heads"] == heads
        else:
            first, second = quotes[f"{table}, column heads"].splitlines()
            assert [c.strip() for c in first.rstrip("\\").split("&")][1:] == [
                "\\multicolumn{3}{c|}{$p=3$}", "\\multicolumn{3}{c|}{$p=5$}", "\\multicolumn{3}{c}{$p=7$}"]
            assert [c.strip() for c in second.rstrip("\\").split("&")] == ["$d$"] + ["RM", "conc.", "cyclic"] * 3
        d4 = _first_ints(quotes[f"{table}, row d = 4"])
        high = [_first_ints(r) for r in quotes[f"{table}, higher-distance rows d = 5 to 8"].splitlines()]
        assert d4[0] == 4 and [r[0] for r in high] == [5, 6, 7, 8]
        for p, idx in cols.items():
            for j in idx:
                expected[p].add(d4[j])
                assert all(r[j] is None or r[j] >= d4[j] for r in high), (key, j)
    assert lengths == expected


def test_no_host_paths_or_attribution():
    bad = [w[::-1] for w in ("/emoh/", "/sresU/", "-yB-detohtuA-oC", "edualC", "ciporhtnA", "IAnepO", "TPG",
                              "inimeG", "xedoC", "tolipoC")]
    release_files = [
        ROOT / "README.md",
        ROOT / "LICENSE",
        ROOT / "pyproject.toml",
        ROOT / "verify.sh",
        ROOT / "src" / "qc_lab" / "qudit_triorthogonal.py",
        ROOT / "scripts" / "qudit_triorth_certify.py",
        Path(__file__),
        *sorted(DATA.rglob("*")),
    ]
    for path in release_files:
        if path.is_file():
            text = path.read_text(errors="ignore").lower()
            for b in bad:
                assert b.lower() not in text, (str(path.relative_to(ROOT)), b[:2])
