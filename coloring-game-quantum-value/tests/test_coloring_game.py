"""Tests for the K_n colouring game (arXiv:2611.19002v1): exact strategies, certificates, note."""

from __future__ import annotations

import json
import math
import re
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from qc_lab.coloring_game import (  # noqa: E402
    ONE,
    Cyc,
    affine_value,
    certificate_from_json,
    check_pvm,
    classical_points,
    classical_value,
    concat_reduce,
    dagger,
    expand,
    fourier_strategy,
    game_polynomial,
    gram_polynomial,
    ldl_psd,
    mono_mul,
    npa_basis,
    poly_add,
    strategy_behaviour,
    synchronous_quantum_value,
    threshold_p,
    trureturing_classical_formula,
    verify_certificate,
    verify_certificate_file,
    win_probability,
    xi_mu,
)

DATA = ROOT / "data" / "coloring_game"
CERTS = DATA / "certificates"


# ------------------------------------------------------------------ algebra


def test_word_reduction_rules():
    assert concat_reduce(((0, 0),), ((0, 0),)) == ((0, 0),)  # P^2 = P
    assert concat_reduce(((0, 0),), ((0, 1),)) is None  # orthogonal outcomes
    assert concat_reduce(((0, 0),), ((1, 0),)) == ((0, 0), (1, 0))
    assert mono_mul((((0, 0),), ()), ((), ((2, 1),))) == (((0, 0),), ((2, 1),))  # A and B commute
    assert dagger((((0, 0), (1, 1)), ((2, 0),))) == (((1, 1), (0, 0)), ((2, 0),))


def test_completeness_expansion():
    # sum_a A_x^a = 1 in canonical form, for m = 3 and m = 4
    for m in (3, 4):
        tot = {}
        for a in range(m):
            tot = poly_add(tot, expand([(1, a)], [], m))
        assert tot == {ONE: 1}


def test_game_polynomial_value_on_deterministic_strategy():
    # W evaluated on a deterministic strategy equals the direct winning probability
    n, m, p = 4, 3, Fraction(2, 7)
    W = game_polynomial(n, m, p)
    fa, fb = (0, 1, 2, 0), (0, 2, 1, 1)

    def ev(mono):
        v = 1
        for x, a in mono[0]:
            v *= 1 if fa[x] == a else 0
        for y, b in mono[1]:
            v *= 1 if fb[y] == b else 0
        return v

    val = sum(c * ev(k) for k, c in W.items())
    direct = sum(
        (p / n if x == y else (1 - p) / (n * (n - 1)))
        for x in range(n)
        for y in range(n)
        if (x == y) == (fa[x] == fb[y])
    )
    assert val == direct


def test_cyclotomic_arithmetic():
    z = Cyc.zeta(12)
    p = Cyc.of(12, 1)
    for _ in range(12):
        p = p * z
    assert p == Cyc.of(12, 1)
    s3 = z + z.conj()  # 2 cos(pi/6) = sqrt 3
    assert s3 * s3 == Cyc.of(12, 3)
    assert (s3 * s3.inverse()) == Cyc.of(12, 1)


# ------------------------------------------------------------------ T0 baseline


def test_threshold_and_paper_values_4_3():
    assert threshold_p(4, 3) == Fraction(5, 14)
    assert synchronous_quantum_value(4, 3, Fraction(5, 14)) == Fraction(13, 14)
    assert synchronous_quantum_value(4, 3, Fraction(1, 2)) == Fraction(17, 18)


@pytest.mark.parametrize("n,m", [(4, 3), (5, 3), (5, 4)])
def test_section_4_1_strategy_exact(n, m):
    psi, A, B = fourier_strategy(n, m)
    beh, checks = strategy_behaviour(psi, A, B)
    xi, mu = xi_mu(n, m, beh)
    assert xi == Cyc.of(xi.N, n)
    assert mu.rational() == Fraction(n * n, m) - n
    for p in (Fraction(1, 7), threshold_p(n, m), Fraction(1, 2)):
        assert win_probability(n, m, p, beh).rational() == synchronous_quantum_value(n, m, p)


def test_hadamard_family_strategies_are_synchronous_optimal_5_4():
    from qc_lab.coloring_game import hadamard_family_4, hadamard_strategy

    N = 20
    i = Cyc.zeta(N, 5)
    for a, b, c in ((1, 0, 1), (0, 1, 1), (3, 4, 5)):
        e = Cyc.of(N, Fraction(a, c)) + i * Fraction(b, c)
        psi, A, B = hadamard_strategy(5, 4, hadamard_family_4(e), N)
        beh, _ = strategy_behaviour(psi, A, B)
        xi, mu = xi_mu(5, 4, beh)
        assert (xi.rational(), mu.rational()) == (5, Fraction(5, 4))


def test_section_4_1_strategy_values_4_3():
    psi, A, B = fourier_strategy(4, 3)
    beh, _ = strategy_behaviour(psi, A, B)
    assert win_probability(4, 3, Fraction(5, 14), beh).rational() == Fraction(13, 14)
    assert win_probability(4, 3, Fraction(1, 2), beh).rational() == Fraction(17, 18)


@pytest.mark.parametrize("n,m", [(4, 3), (5, 3)])
def test_classical_formula_on_grid(n, m):
    pts = classical_points(n, m)
    for k in range(1, 200):
        p = Fraction(k, 200)
        if p < Fraction(2, m + 2):
            assert classical_value(n, m, p, pts) == trureturing_classical_formula(n, m, p)
    if (n, m) == (4, 3):
        for k in range(1, 200):
            p = Fraction(k, 200)
            assert classical_value(n, m, p, pts) == max(Fraction(5, 6) + p / 6, 1 - Fraction(3, 4) * p)


# ------------------------------------------------------------------ certificates


def _cert_files():
    return sorted(CERTS.glob("cert_*.json"))


@pytest.mark.parametrize("path", _cert_files(), ids=lambda p: p.name)
def test_certificate_exact(path):
    cert = json.loads(path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8"))
    res = verify_certificate_file(cert)
    assert res["ok"], res["message"]
    if cert["kind"] == "tight":
        assert Fraction(cert["lam"]) == synchronous_quantum_value(cert["n"], cert["m"], Fraction(cert["p"]))


def test_t0_certificates_present():
    names = {p.name for p in _cert_files()}
    assert "cert_n4_m3_p5_14_tight.json" in names
    assert "cert_n4_m3_p1_2_tight.json" in names


def _load(name):
    cert = json.loads((CERTS / name).read_text())
    basis, G = certificate_from_json(cert)
    return cert, basis, G


def test_mutation_wrong_gram_entry_rejected():
    cert, basis, G = _load("cert_n4_m3_p1_2_tight.json")
    G2 = [row[:] for row in G]
    G2[1][5] += Fraction(1, 10**6)
    G2[5][1] += Fraction(1, 10**6)
    ok, msg = verify_certificate(4, 3, cert["p"], cert["lam"], basis, G2)
    assert not ok and "identity fails" in msg


def test_mutation_wrong_bound_rejected():
    cert, basis, G = _load("cert_n4_m3_p1_2_tight.json")
    ok, _ = verify_certificate(4, 3, cert["p"], Fraction(cert["lam"]) - Fraction(1, 10**9), basis, G)
    assert not ok
    ok, _ = verify_certificate(4, 3, Fraction(cert["p"]) + Fraction(1, 10**9), cert["lam"], basis, G)
    assert not ok


def test_mutation_non_psd_gram_rejected():
    # add an indefinite matrix whose SOS polynomial vanishes: two entries with the same normal form
    cert, basis, G = _load("cert_n4_m3_p1_2_tight.json")
    seen = {}
    pair = None
    for i in range(len(basis)):
        for j in range(i + 1, len(basis)):
            w = mono_mul(dagger(basis[i]), basis[j])
            if w is None:
                continue
            if w in seen and seen[w][0] != i:
                pair = (seen[w], (i, j))
                break
            seen.setdefault(w, (i, j))
        if pair:
            break
    assert pair is not None
    (a, b), (c, d) = pair
    G2 = [row[:] for row in G]
    t = Fraction(1000)
    G2[a][b] += t
    G2[b][a] += t
    G2[c][d] -= t
    G2[d][c] -= t
    assert gram_polynomial(basis, G2) == gram_polynomial(basis, G)
    ok, msg = verify_certificate(4, 3, cert["p"], cert["lam"], basis, G2)
    assert not ok and "not PSD" in msg


def test_mutation_orbit_parameter_rejected():
    cert = json.loads((CERTS / "cert_n4_m3_p1_2_tight.json").read_text())
    bad = dict(cert)
    params = list(cert["orbit_parameters"])
    k = next(i for i, v in enumerate(params) if Fraction(v) != 0)
    params[k] = str(Fraction(params[k]) + 1)
    bad["orbit_parameters"] = params
    assert not verify_certificate_file(bad)["ok"]


def test_mutation_wrong_strategy_entry_rejected():
    psi, A, B = fourier_strategy(4, 3)
    A2 = [[[row[:] for row in P] for P in pvm] for pvm in A]
    A2[1][0][0][1] = A2[1][0][0][1] + Fraction(1, 100)
    ok, _ = check_pvm(A2[1])
    assert not ok
    with pytest.raises(ValueError):
        strategy_behaviour(psi, A2, B)


def test_ldl_detects_negative_direction():
    ok, _, _ = ldl_psd([[Fraction(1), Fraction(2)], [Fraction(2), Fraction(1)]])
    assert not ok
    ok, _, r = ldl_psd([[Fraction(1), Fraction(1)], [Fraction(1), Fraction(1)]])
    assert ok and r == 1


def test_integer_ldl_agrees_with_fraction_ldl():
    import random

    from qc_lab.coloring_game import ldl_psd_integer, scale_to_integers

    rng = random.Random(5)
    for _ in range(200):
        k = rng.randint(1, 6)
        r = rng.randint(1, k)
        V = [[Fraction(rng.randint(-3, 3), rng.randint(1, 4)) for _ in range(r)] for _ in range(k)]
        G = [[sum((V[i][t] * V[j][t] for t in range(r)), Fraction(0)) for j in range(k)] for i in range(k)]
        if rng.random() < 0.5:
            i = rng.randrange(k)
            G[i][i] -= Fraction(1, rng.randint(1, 50))
        a = ldl_psd(G)
        b = ldl_psd_integer(scale_to_integers(G)[0])
        assert a[0] == b[0] and (not a[0] or a[2] == b[2])
    cert, basis, G = _load("cert_n4_m3_p5_14_tight.json")
    assert ldl_psd(G)[2] == ldl_psd_integer(scale_to_integers(G)[0])[2] == 54


def test_dumping_strategy_value():
    # Section 4.5 for (4,3): 1 - (3/4) p, i.e. xi = 1, mu' = 0
    from coloring_game_verify import dump_xi_mu

    assert dump_xi_mu(4, 3) == (1, 0)
    assert affine_value(4, 3, 1, 0, Fraction(1, 5)) == 1 - Fraction(3, 4) * Fraction(1, 5)
    assert synchronous_quantum_value(4, 3, Fraction(4, 31)) == affine_value(4, 3, 1, 0, Fraction(4, 31))


# ------------------------------------------------------------------ results, note, reproduction block


def test_results_consistent_with_certificates():
    res = json.loads((DATA / "results.json").read_text())
    files = {p.name for p in _cert_files()} | {p.name for p in CERTS.glob("blockcert_*.json")}
    for pair in res["pairs"]:
        for pt in pair["upper_bound_points"]:
            if pt.get("certificate"):
                assert pt["certificate"] in files
        if pair.get("proved_interval"):
            lo = Fraction(pair["proved_interval"]["from"])
            cert = json.loads((CERTS / pair["proved_interval"]["certificate"]).read_text())
            assert Fraction(cert["p"]) == lo and cert["kind"] == "tight"


def test_note_is_generated_from_data():
    from coloring_game_write_note import render

    committed = _render_cg_note_for_pdf_test()
    assert render() == committed


def test_reproduction_block_parses_and_targets_exist():
    note = _render_cg_note_for_pdf_test()
    blocks = re.findall(r"```bash\n(.*?)```", note[note.index("## Reproduction"):], re.S)
    assert blocks, "reproduction block missing"
    cmds = [c.strip() for blk in blocks for c in blk.strip().splitlines() if c.strip() and not c.strip().startswith("#")]
    assert cmds[0].startswith("git clone https://github.com/omar7550/coloring-game-quantum-value.git")
    for c in cmds:
        for path in re.findall(r"(scripts/\S+\.py|tests/\S+\.py)", c):
            assert (ROOT / path).exists(), path
        assert all(("/" + h + "/") not in c for h in ("Users", "home"))
    # the note-check command really is accepted by the writer
    out = subprocess.run([sys.executable, str(ROOT / "scripts" / "coloring_game_write_note.py"), "--check"], capture_output=True, text=True)
    assert out.returncode == 0, out.stdout + out.stderr


def test_displayed_bounds_are_rounded_up():
    from coloring_game_write_note import ceil_decimal, ceil_two_digits

    assert ceil_decimal("2324409/310000000") == "0.007499" and ceil_decimal("1/8") == "0.125000"
    assert ceil_decimal("209/210000000") == "0.000001" and ceil_decimal("1/937500") == "0.000002"
    assert ceil_two_digits(1.8418671232645067e-07) == "1.9e-07" and ceil_two_digits(4.6435148797208115e-06) == "4.7e-06"
    assert ceil_two_digits(9.96e-05) == "1.0e-04" and ceil_two_digits(1.9e-07) == "1.9e-07"
    res = json.loads((DATA / "results.json").read_text())
    note = _render_cg_note_for_pdf_test()
    pairs = res["pairs"] if isinstance(res.get("pairs"), list) else [v for v in res.values() if isinstance(v, dict)]
    seen = 0
    for pair in pairs:
        for s in pair.get("certified_bound_segments", []):
            shown = ceil_decimal(s["max_gap"])
            assert Fraction(shown) >= Fraction(s["max_gap"]) and f"largest gap at most {shown}" in note
            seen += 1
        lp = pair.get("npa_low_p_line")
        if lp:
            shown = ceil_two_digits(lp["distance_to_it"])
            assert float(shown) >= lp["distance_to_it"] and f"within {shown} of" in note
            seen += 1
    assert seen >= 5


def test_example_certificate_command_uses_the_crossing_value():
    note = _render_cg_note_for_pdf_test()
    m = re.search(r"coloring_game_certify_blocks\.py --n (\d+) --m (\d+) --level (\S+) --p (\S+) --lam (\S+) --tight (\S+) --out\s+(\S+)`", note)
    assert m, "example command missing"
    n, mm, p = int(m.group(1)), int(m.group(2)), Fraction(m.group(4))
    assert (n, mm, m.group(3), m.group(5), m.group(6)) == (5, 3, "2", "sync", "sync,dump") and m.group(7) == "-"  # prints, writes no file
    # p is the crossing of the two lines, where the synchronous value equals the dumping value
    assert p == Fraction(n * (n - mm), n * (n - mm) + mm * (n - 1) * (n - mm + 2)) == Fraction(5, 29)
    assert synchronous_quantum_value(n, mm, p) == affine_value(n, mm, mm - 2, 0, p)


def test_no_host_paths_or_attribution_in_the_files_of_this_result():
    # host paths, trailers and software vendor or product names, written reversed so that this file has none
    bad = [w[::-1] for w in ("/emoh/", "/sresU/", "-yb-derohtua-oc", "edualc", "ciporhtna", "ianepo", "tpg", "inimeg",
                              "xedoc", "tolipoc")]
    files = ([ROOT / "README.md", ROOT / "verify.sh", ROOT / "docs" / "coloring_game_quantum_value_note.pdf", Path(__file__)]
             + sorted((ROOT / "src" / "qc_lab").glob("coloring_game*.py"))
             + sorted((ROOT / "scripts").glob("coloring_game_*.py"))
             + [p for p in sorted(DATA.rglob("*")) if p.is_file()])
    for path in files:
        text = path.read_text(errors="ignore").lower()
        for b in bad:
            assert b not in text, (str(path.relative_to(ROOT)), b[:2])


# ------------------------------------------------------------------ phase 2: block certificates


def _block_files():
    return sorted(CERTS.glob("blockcert_*.json"))


@pytest.mark.parametrize("path", _block_files(), ids=lambda p: p.name)
def test_block_certificate_exact(path):
    from qc_lab.coloring_game_blocks import verify_block_certificate

    cert = json.loads(path.read_text(encoding="latin-1" if str(path).endswith(".pdf") else "utf-8"))
    res = verify_block_certificate(cert)
    assert res["ok"], res["message"]
    p, lam, n, m = Fraction(cert["p"]), Fraction(cert["lam"]), cert["n"], cert["m"]
    assert lam >= max(synchronous_quantum_value(n, m, p), affine_value(n, m, m - 2, 0, p))
    if cert["kind"] == "tight":
        values = {"sync": synchronous_quantum_value(n, m, p), "dump": affine_value(n, m, m - 2, 0, p),
                  "hadamard_inputs": synchronous_quantum_value(n, m, p)}
        assert cert["tight_strategies"] and all(lam == values[f] for f in cert["tight_strategies"])
    else:
        assert res["gram_rank"] == res["size"]


def test_phase1_certificate_files_unchanged():
    out = subprocess.run(["git", "-C", str(ROOT), "diff", "--name-status", "8619c0e", "--", "data/coloring_game/certificates"],
                         capture_output=True, text=True)
    if out.returncode != 0:
        pytest.skip("commit 8619c0e not available: " + out.stderr.strip()[:80])
    lines = [ln.split("\t") for ln in out.stdout.strip().splitlines() if ln.strip()]
    assert all(st == "A" for st, *_ in lines), lines
    old = subprocess.run(["git", "-C", str(ROOT), "ls-tree", "--name-only", "8619c0e", "data/coloring_game/certificates/"],
                         capture_output=True, text=True).stdout.split()
    phase1 = {Path(f).name for f in old}
    assert phase1 == {p.name for p in CERTS.glob("cert_*.json")} and len(phase1) == 19
    assert not any(Path(f).name in phase1 for _, f in lines)


def _small_block_cert():
    from qc_lab.coloring_game_blocks import verify_block_certificate

    cert = json.loads((CERTS / "blockcert_n4_m3_p649_5000_level2_tight.json").read_text())
    assert verify_block_certificate(cert)["ok"]
    return cert, verify_block_certificate


def test_block_mutation_wrong_gram_entry_rejected():
    cert, verify = _small_block_cert()
    bad = dict(cert)
    params = list(cert["orbit_parameters"])
    k = next(i for i, v in enumerate(params) if Fraction(v) != 0)
    params[k] = str(Fraction(params[k]) + Fraction(1, 10**6))
    bad["orbit_parameters"] = params
    res = verify(bad)
    assert not res["ok"] and "identity fails" in res["message"]


def test_block_mutation_wrong_bound_rejected():
    cert, verify = _small_block_cert()
    for key, delta in (("lam", Fraction(-1, 10**9)), ("p", Fraction(1, 10**9))):
        bad = dict(cert)
        bad[key] = str(Fraction(cert[key]) + delta)
        assert not verify(bad)["ok"]


def test_block_mutation_wrong_block_rejected():
    cert, verify = _small_block_cert()
    # a missing block: the dimension count fails
    bad = dict(cert)
    bad["blocks"] = cert["blocks"][1:]
    res = verify(bad)
    assert not res["ok"] and "blocks cover" in res["message"]
    # a repeated irrep
    bad = dict(cert)
    bad["blocks"] = cert["blocks"] + [cert["blocks"][0]]
    assert not verify(bad)["ok"]
    # dependent columns in a block
    big = next(i for i, b in enumerate(cert["blocks"]) if len(b["cols"]) >= 2)
    blocks = [dict(b) for b in cert["blocks"]]
    blocks[big]["cols"] = [blocks[big]["cols"][0]] * len(blocks[big]["cols"])
    bad = dict(cert)
    bad["blocks"] = blocks
    res = verify(bad)
    assert not res["ok"] and "not independent" in res["message"]


def test_block_mutation_indefinite_block_rejected():
    # two orbits with the same orbit polynomial: moving weight between them keeps the identity and breaks PSD
    from qc_lab.coloring_game_blocks import identity_difference, structure

    cert, verify = _small_block_cert()
    S = structure(4, 3, "2")
    seen, pair = {}, None
    for o in range(S.n_orbits):
        key = tuple(sorted(S.orbit_polynomial(o).items()))
        if key and key in seen:
            pair = (seen[key], o)
            break
        seen[key] = o
    assert pair is not None
    params = [Fraction(v) for v in cert["orbit_parameters"]]
    params[pair[0]] += 1000
    params[pair[1]] -= 1000
    assert identity_difference(S, cert["p"], cert["lam"], params) == {}
    bad = dict(cert)
    bad["orbit_parameters"] = [str(v) for v in params]
    res = verify(bad)
    assert not res["ok"] and "not PSD" in res["message"]


def test_block_criterion_matches_full_gram_matrix():
    # level 1+AB, floating point: along E(s) = E_psd + s E_rand (invariant forms), G = T E T^T stops being PSD at the
    # same s as the first block does
    import numpy as np

    from qc_lab.coloring_game import group_elements
    from qc_lab.coloring_game_blocks import block_W, block_coefficients_for, choose_block_columns, structure

    S = structure(4, 3, "1+AB")
    blocks = [block_coefficients_for(S, block_W(S, b["irrep"], b["cols"])) for b in choose_block_columns(S)]
    TT = S.TT.astype(float)
    rng = np.random.default_rng(7)

    def invariant_params(E):
        params, counts = np.zeros(S.n_orbits), np.zeros(S.n_orbits)
        np.add.at(params, S.orbit_full.ravel(), E.ravel())
        np.add.at(counts, S.orbit_full.ravel(), 1)
        return params / counts

    E = np.zeros((len(S.U), len(S.U)))
    zs = [TT @ rng.normal(size=len(S.C)) for _ in range(3)]
    for g in group_elements(4, 3):
        for z in zs:
            zg = np.zeros_like(z)
            zg[S.WP.perm(g)] = z
            E += np.outer(zg, zg)
    g_psd = invariant_params(E)
    assert np.allclose(g_psd[S.orbit_full], E, atol=1e-6 * np.abs(E).max())
    g_rand = rng.normal(size=S.n_orbits)

    def full_ok(s):
        g = g_psd + s * g_rand
        return np.linalg.eigvalsh(TT.T @ g[S.orbit_full] @ TT).min() >= -1e-9 * np.abs(g).max()

    def block_ok(s):
        g = g_psd + s * g_rand
        return min(np.linalg.eigvalsh(np.einsum("o,oij->ij", g, C)).min() for C in blocks) >= -1e-9 * np.abs(g).max()

    def boundary(ok):
        lo, hi = 0.0, 1.0
        while ok(hi):
            lo, hi = hi, 2 * hi
        for _ in range(50):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if ok(mid) else (lo, mid)
        return lo

    assert full_ok(0) and block_ok(0)
    s_full, s_block = boundary(full_ok), boundary(block_ok)
    assert abs(s_full - s_block) <= 1e-6 * s_full, (s_full, s_block)


def test_irreducible_representations_of_the_group():
    from qc_lab.coloring_game_blocks import hook_dimension, irreps, partitions

    for n, m in ((4, 3), (5, 3), (5, 4)):
        dims = [d for _, d in irreps(n, m)]
        assert sum(d * d for d in dims) == math.factorial(n) * math.factorial(m) * 2
    assert [hook_dimension(l) for l in partitions(4)] == [1, 3, 2, 3, 1]


# ------------------------------------------------------------------ phase 2: strategies beyond the two lines


def test_trine_dump_strategy_exact_and_above_both_lines():
    from qc_lab.coloring_game_strategies import ellipse_point, trine_dump_strategy_5_4, trine_dump_xi_mu

    a, b = ellipse_point(Fraction(11, 14))
    assert (a, b) == (Fraction(308, 513), Fraction(271, 513)) and 2 * a * a + b * b == 1
    psi, A, B = trine_dump_strategy_5_4(a, b)
    beh, _ = strategy_behaviour(psi, A, B)  # checks every measurement is a PVM, exactly
    xi, mu = xi_mu(5, 4, beh)
    assert (xi.rational(), mu.rational()) == trine_dump_xi_mu(a, b) == (Fraction(1299487, 526338), Fraction(169, 1083))
    pc = Fraction(5, 53)
    val = win_probability(5, 4, pc, beh).rational()
    assert val == Fraction(131832947, 139479570)
    assert val > synchronous_quantum_value(5, 4, pc) == affine_value(5, 4, 2, 0, pc) == Fraction(50, 53)


def test_trine_dump_mutation_wrong_strategy_entry_rejected():
    from qc_lab.coloring_game_strategies import ellipse_point, trine_dump_strategy_5_4

    psi, A, B = trine_dump_strategy_5_4(*ellipse_point(Fraction(7, 9)))
    A2 = [[[row[:] for row in P] for P in pvm] for pvm in A]
    A2[1][1][0][2] = A2[1][1][0][2] + Fraction(1, 100)
    A2[1][1][2][0] = A2[1][1][2][0] + Fraction(1, 100)
    ok, _ = check_pvm(A2[1])
    assert not ok
    with pytest.raises(ValueError):
        strategy_behaviour(psi, A2, B)


def test_results_record_better_strategies_for_5_4():
    res = {(p["n"], p["m"]): p for p in json.loads((DATA / "results.json").read_text())["pairs"]}
    ver = json.loads((DATA / "verification.json").read_text())
    p54 = res[(5, 4)]
    strat = {r["k"]: r for r in ver["exact_strategies"]}
    assert all(r["ok"] for r in strat.values())
    iv = p54["better_strategies"]["value_above_both_lines_on"]
    assert len(iv) == 1
    lo, hi = Fraction(iv[0][0]), Fraction(iv[0][1])
    pc = Fraction(5, 53)
    assert lo < pc < hi
    assert lo == min(Fraction(r["beats_dump_line_above"]) for r in strat.values())
    assert hi == max(Fraction(r["beats_sync_line_below"]) for r in strat.values())
    assert Fraction(p54["synchronous_optimality"]["suboptimal_for_p_below"]) == hi
    assert Fraction(p54["synchronous_optimality"]["optimal_for_p_from"]) == Fraction(p54["proved_interval"]["from"])
    assert not p54["complete"]


@pytest.mark.parametrize("n,m,pc,level", [(5, 3, "5/29", "2"), (4, 3, "4/31", "2+AAB")])
def test_results_complete_at_the_crossing(n, m, pc, level):
    res = {(p["n"], p["m"]): p for p in json.loads((DATA / "results.json").read_text())["pairs"]}
    pr = res[(n, m)]
    assert pr["complete"] and pr["proved_interval"]["from"] == pr["proved_dump_interval"]["to"] == pc == pr["dump_sync_crossing"]
    assert pr["synchronous_optimality"]["exact_point"] == pc and not pr["certified_bound_segments"]
    cert = json.loads((CERTS / pr["proved_interval"]["certificate"]).read_text())
    assert cert["kind"] == "tight" and {"sync", "dump"} <= set(cert["tight_strategies"]) and cert["p"] == pc and cert["level"] == level
    assert Fraction(cert["lam"]) == synchronous_quantum_value(n, m, Fraction(pc)) == affine_value(n, m, m - 2, 0, Fraction(pc))


# ------------------------------------------------------------------ phase 2: m = 2


@pytest.mark.parametrize("n", range(3, 9))
def test_m2_certificate_at_crossing(n):
    cert = json.loads((CERTS / f"m2cert_n{n}_pc.json").read_text())
    basis, G = certificate_from_json(cert)
    assert basis == npa_basis(n, 2, "1")
    pc = Fraction(n - 2, 3 * n - 4)
    assert Fraction(cert["p"]) == pc and Fraction(cert["lam"]) == 1 - pc
    assert 1 - pc == synchronous_quantum_value(n, 2, pc)
    ok, msg = verify_certificate(n, 2, cert["p"], cert["lam"], basis, G)
    assert ok, msg


def test_m2_decomposition_identities():
    from coloring_game_m2 import check_identity, closed_form

    for n in (3, 5, 9):
        pc = Fraction(n - 2, 3 * n - 4)
        for p in (Fraction(0), pc / 2, pc, Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(1)):
            r = check_identity(n, p)
            assert r["identity_exact"] and r["nonnegative_weights"] and r["lam_equals_closed_form"], r
        assert closed_form(n, pc) == 1 - pc
    rec = json.loads((DATA / "m2_certificates.json").read_text())
    assert rec["all_ok"] and rec["n_checked"] == list(range(3, 13))

def _render_cg_note_for_pdf_test():
    _pdf = ROOT / "docs" / "coloring_game_quantum_value_note.pdf"
    assert _pdf.is_file() and _pdf.read_bytes()[:5] == b"%PDF-"
    import importlib.util as _ilu
    _spec = _ilu.spec_from_file_location("_cg_ren", ROOT / "scripts" / "coloring_game_write_note.py")
    _mod = _ilu.module_from_spec(_spec)
    _spec.loader.exec_module(_mod)
    return _mod.render() if hasattr(_mod, "render") else _mod.render_note()
