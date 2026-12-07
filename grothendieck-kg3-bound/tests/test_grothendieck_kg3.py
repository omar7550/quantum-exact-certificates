"""Tests for the exact upper-bound certificate on K_G(3) (qc_lab.grothendieck_kg3).

Everything before the final "numerical sanity checks" section is exact (Fraction, integers and
outward-rounded dyadic intervals). The last section compares the exact enclosures with
independent floating-point formulas (mean width of a polytope, Monte Carlo) as a guard against
modelling mistakes; those checks are not part of the certificate.
"""

from __future__ import annotations

import copy
import json
import random
from fractions import Fraction
from pathlib import Path

import pytest

from qc_lab import grothendieck_kg3 as G

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "grothendieck"
CERT_PATH = DATA / "kg3_upper_rotation_certificate.json"
VERTICES_PATH = DATA / "pol406_dib23_rational.txt"
POL406_PATH = DATA / "pol406.dat"
RATIONALS_PATH = DATA / "dib23_published_rationals.json"


@pytest.fixture(scope="module")
def cert() -> dict:
    return json.loads(CERT_PATH.read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def vertices_text() -> str:
    return VERTICES_PATH.read_text(encoding="utf-8")


@pytest.fixture(scope="module")
def blob() -> bytes:
    return POL406_PATH.read_bytes()


@pytest.fixture(scope="module")
def rationals() -> dict:
    return json.loads(RATIONALS_PATH.read_text(encoding="utf-8"))["rationals"]


@pytest.fixture(scope="module")
def points(vertices_text) -> list:
    return G.symmetric_points(G.parse_rational_vertices(vertices_text))


@pytest.fixture(scope="module")
def facet_data(points, cert) -> list:
    return G.verify_hull_facets(points, cert["hull_facets"])


@pytest.fixture(scope="module")
def recomputed(cert, vertices_text, blob, rationals) -> dict:
    """Full exact recomputation of the certificate from the raw inputs (about 20 s)."""
    return G.verify_certificate(cert, vertices_text, blob, rationals)


# ---------------------------------------------------------------------------- arithmetic


def test_dyadic_interval_encloses_exact_operations():
    rng = random.Random(20261129)
    for _ in range(300):
        x = Fraction(rng.randint(-10**30, 10**30), rng.randint(1, 10**25))
        y = Fraction(rng.randint(-10**30, 10**30), rng.randint(1, 10**25))
        q = Fraction(rng.randint(-10**6, 10**6), rng.randint(1, 10**6))
        ix, iy = G.DyadicInterval.of(x), G.DyadicInterval.of(y)
        assert ix.contains(x) and iy.contains(y)
        assert (ix + iy).contains(x + y)
        assert (ix - iy).contains(x - y)
        assert (ix * iy).contains(x * y)
        assert ix.scale(q).contains(x * q)
        assert (-ix).contains(-x)
    with pytest.raises(ValueError):
        G.DyadicInterval(2, 1)


def test_square_root_bounds():
    for x in (Fraction(2), Fraction(1, 3), Fraction(10**-9), Fraction(4), Fraction(0)):
        lo, hi = G.sqrt_lower(x), G.sqrt_upper(x)
        assert lo * lo <= x <= hi * hi
        assert hi - lo <= Fraction(1, 2**G.PREC_BITS)
    assert G.sqrt_upper(Fraction(4)) == 2 and G.sqrt_lower(Fraction(4)) == 2
    with pytest.raises(ValueError):
        G.sqrt_lower(Fraction(-1))


def test_pi_and_krivine_constants():
    lo, hi = G.pi_bounds()
    digits = Fraction("3.14159265358979323846264338327950288419716939937510")
    assert digits < hi and lo < digits + Fraction(1, 10**50)  # pi = 3.14159...5105820974...
    assert hi - lo < Fraction(1, 10**100)
    k = G.krivine_upper()
    # pi / (2 ln(1 + sqrt 2)) = 1.78221397819136...
    assert Fraction("1.7822139781913") < k <= Fraction("1.782213978192")
    ln_lo = G.ln_one_plus_sqrt2_lower()  # ln(1 + sqrt 2) = 0.8813735870195430252...
    assert Fraction("0.8813735870195430") < ln_lo < Fraction("0.88137358701954303")


# ---------------------------------------------------------------------------- provenance


def test_input_hashes_match_certificate(cert, vertices_text, blob):
    assert G.sha256_hex(vertices_text.encode("utf-8")) == cert["inputs"]["rational_vertices"]["sha256"]
    assert G.sha256_hex(blob) == cert["inputs"]["pol406_dat"]["sha256"]
    assert G.sha256_hex(RATIONALS_PATH.read_bytes()) == cert["inputs"]["published_rationals"]["sha256"]
    julia = ROOT / "scripts" / "rationalize_pol406.jl"
    assert G.sha256_hex(julia.read_bytes()) == cert["inputs"]["rational_vertices"]["generator_sha256"]


def test_certificate_is_pinned_to_the_current_sources(cert):
    for rel, digest in cert["source_sha256"].items():
        assert G.sha256_hex((ROOT / rel).read_bytes()) == digest, f"{rel} changed: regenerate the certificate"


def test_vertices_are_exact_unit_vectors_near_the_float_source(vertices_text, blob):
    vertices = G.parse_rational_vertices(vertices_text)
    floats = G.read_julia_float64_matrix(blob, 406, 3)
    assert len(vertices) == 406
    worst = Fraction(0)
    for v, f in zip(vertices, floats, strict=True):
        assert v[0] ** 2 + v[1] ** 2 + v[2] ** 2 == 1
        worst = max(worst, sum((a - b) ** 2 for a, b in zip(v, f)))
    assert worst <= Fraction(1, 10**16)  # every vertex within 1e-8 of pol406.dat
    assert vertices[0] == (0, 0, 1)


def test_published_rationals(rationals):
    eta2 = G.parse_big_rational(rationals["eta_squared"])
    upsilon = G.parse_big_rational(rationals["upsilon"])
    assert G.parse_big_rational(rationals["v0"]) == Fraction(173, 250)
    assert len(rationals["eta_squared"][0]) == 285 and len(rationals["upsilon"][0]) == 30437
    assert Fraction("0.9935") < eta2 < Fraction("0.9936")
    assert Fraction("7.4e-9") < upsilon < Fraction("7.6e-9")


def test_exact_hull_reproduces_published_inradius(facet_data, rationals, points):
    assert len(facet_data) == 1620 == 2 * len(points) - 4
    eta2 = G.exact_eta_squared(facet_data)
    assert eta2 == G.parse_big_rational(rationals["eta_squared"])  # 285-digit rational, exactly
    links = G.vertex_links(len(points), facet_data)
    assert sorted({len(link) for link in links}) == [5, 6]
    assert sum(len(link) for link in links) == 3 * 1620


# ---------------------------------------------------------------------------- certificate


def test_certificate_recomputes_exactly(recomputed, cert):
    assert recomputed["provenance_checks"]["eta_squared_equals_published_dib23_value"] is True
    assert recomputed["hull"]["facets_certified"] == 1620
    assert recomputed["series"]["normal_cone_triangles"] == 4860
    for key in ("results", "means", "series", "hull", "baselines"):
        assert recomputed[key] == cert[key]


def test_claims_strictly_beat_previous_record(recomputed, cert):
    claim = cert["claim"]
    record = Fraction(claim["previous_record_upper"])
    assert record == G.POKUTTA_2611_UPPER
    l2 = Fraction(recomputed["results"]["l2_krivine_robust"]["value"])
    l2_exact = Fraction(recomputed["results"]["l2_krivine_exact_vertices"]["value"])
    free = Fraction(recomputed["results"]["deviation_krivine_free_robust"]["value"])
    assert l2_exact < l2 < Fraction(claim["kg3_upper_l2_krivine"]) == Fraction("1.4503918") < record
    assert free < Fraction(claim["kg3_upper_krivine_free"]) == Fraction("1.4505072") < record
    assert l2 < free
    # both stay above the best published lower bound
    assert G.POKUTTA_2611_LOWER < l2_exact
    assert record - Fraction(claim["kg3_upper_l2_krivine"]) > Fraction("0.00087")


def test_means_and_their_brackets(recomputed):
    m = recomputed["means"]
    alpha, beta, rho2 = (Fraction(m[k]) for k in ("alpha_lower", "beta_lower", "E_rho_squared_upper"))
    assert Fraction("0.99874053689553") < alpha < Fraction("0.99874053689554")
    assert Fraction("0.99772614735351") < beta < Fraction("0.99772614735352")
    assert Fraction("0.99545786604570") < rho2 < Fraction("0.99545786604571")
    s = recomputed["series"]
    pi_lo, pi_hi = (Fraction(x) for x in s["pi_bounds"])
    for key in ("facet_cone_solid_angle", "normal_cone_solid_angle"):
        lo, hi = (Fraction(x) for x in s[key])
        assert lo <= 4 * pi_hi and hi >= 4 * pi_lo and hi - lo < Fraction(1, 10**15)
    for key in ("four_pi_times_E_rho", "four_pi_times_E_rho_squared", "four_pi_times_E_h_P"):
        lo, hi = (Fraction(x) for x in s[key])
        assert 0 < hi - lo < Fraction(1, 10**15)
    # the mean support function exceeds the mean radial function (h_P >= rho pointwise)
    assert alpha > beta


def test_published_baselines_replayed_exactly(recomputed):
    b = recomputed["baselines"]
    lo, hi = (Fraction(x) for x in b["dib23_upper_bracket"])
    # DIB23 Eq. (7) and supplement line 19: 1/(eta^2 nu_2 v0) = 1.4546336567186929...
    assert lo <= hi and Fraction("1.45463365671869294") < lo and hi < Fraction("1.45463365671869295")
    pok = Fraction(b["pokutta2611_rotation_replay"])
    assert Fraction("1.4512635752265846") < pok < Fraction("1.4512635752265847")
    assert b["pokutta2611_claim_check"] is True


def test_theorem2_with_inradius_estimates_reproduces_pokutta(rationals):
    """Theorem 2 with Pokutta's estimates alpha >= (1+h)/2, beta >= h + h^3(1-h)/4 and eps = 0
    is exactly the rotation bound of 2611.00009 (up to the precision of the square root)."""
    eta2 = G.parse_big_rational(rationals["eta_squared"])
    upsilon = G.parse_big_rational(rationals["upsilon"])
    h = Fraction("0.9967561175483381")
    w = Fraction("0.6919401772871383")
    g = G.GeometryBounds(alpha_lo=(1 + h) / 2, beta_lo=h + h**3 * (1 - h) / 4, rho2_hi=Fraction(1),
                         eta_lo=h, pi_lo=Fraction(3), pi_hi=Fraction(4))
    ours = G.deviation_rotation_bound(g, 1 / w, Fraction(0), Fraction(19, 20), (1 + h) / 2)
    replay = G.pokutta2611_rotation_upper(eta2, upsilon)
    assert ours.value <= replay and replay - ours.value < Fraction(1, 10**18)
    assert ours.value < Fraction("1.4512635753")


def test_krivine_free_variant_is_independent_of_krivine(recomputed):
    dev = recomputed["results"]["deviation_krivine_free_robust"]
    assert "krivine_upper" not in dev
    assert Fraction(dev["c_a"]) == Fraction(961, 1000)


# ---------------------------------------------------------------------------- negative controls


def test_tampered_claim_is_rejected(cert, vertices_text, blob, rationals, recomputed):
    bad = copy.deepcopy(cert)
    bad["claim"]["kg3_upper_l2_krivine"] = "1.4503"  # below the certified value
    with pytest.raises(ValueError, match="not certified"):
        G.verify_certificate(bad, vertices_text, blob, rationals)


def test_tampered_mean_is_rejected(cert, vertices_text, blob, rationals, recomputed):
    bad = copy.deepcopy(cert)
    bad["means"]["beta_lower"] = "9978/10000"
    with pytest.raises(ValueError, match="means"):
        G.verify_certificate(bad, vertices_text, blob, rationals)


def test_tampered_inputs_are_rejected(cert, vertices_text, blob, rationals):
    with pytest.raises(ValueError, match="hash"):
        G.verify_certificate(cert, vertices_text.replace("1/1", "1/1 ", 1), blob, rationals)
    with pytest.raises(ValueError, match="hash"):
        G.verify_certificate(cert, vertices_text, blob[:-1] + bytes([blob[-1] ^ 1]), rationals)
    bad_rat = dict(rationals)
    bad_rat["v0"] = ["174", "250"]
    with pytest.raises(ValueError, match="v0"):
        G.compute_certificate(vertices_text, blob, bad_rat, cert["hull_facets"])


def test_perturbed_vertex_breaks_the_inradius_match(points, cert, rationals):
    # Move vertex 282 (on a facet of minimal distance) to a nearby rational point of the unit
    # sphere (within 1e-12) that lowers that facet's distance: the hull certificate still
    # passes, but the published 285-digit eta^2 is no longer reproduced.
    def facet_d2(p, q, r):
        a = G._cross(G._sub(q, p), G._sub(r, p))
        return G._dot(a, p) ** 2 / G._dot(a, a)

    x, y, z = points[282]
    u, w = x / (1 + z), y / (1 + z)  # stereographic coordinates of the exact point
    scale = 10**13
    base = facet_d2(points[282], points[283], points[280])
    moved = None
    for du, dw in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        u2 = Fraction(round(u * scale) + du, scale)
        w2 = Fraction(round(w * scale) + dw, scale)
        den = 1 + u2 * u2 + w2 * w2
        cand = (2 * u2 / den, 2 * w2 / den, (1 - u2 * u2 - w2 * w2) / den)
        if facet_d2(cand, points[283], points[280]) < base:
            moved = cand
            break
    assert moved is not None
    assert sum(c * c for c in moved) == 1
    assert sum((a - b) ** 2 for a, b in zip(moved, points[282])) < Fraction(1, 10**24)
    tampered = list(points)
    tampered[282] = moved
    tampered[282 + 406] = tuple(-c for c in moved)
    fdata = G.verify_hull_facets(tampered, cert["hull_facets"])
    assert G.exact_eta_squared(fdata) < G.parse_big_rational(rationals["eta_squared"])


def test_bad_facet_lists_are_rejected(points, cert):
    facets = [list(f) for f in cert["hull_facets"]]
    with pytest.raises(ValueError, match="expected 1620 facets"):
        G.verify_hull_facets(points, facets[1:])
    flipped = [list(f) for f in facets]
    flipped[0] = [flipped[0][0], flipped[0][2], flipped[0][1]]
    with pytest.raises(ValueError, match="oriented outward"):
        G.verify_hull_facets(points, flipped)
    wrong = [list(f) for f in facets]
    i, j, _ = wrong[0]
    far = max(range(len(points)), key=lambda m: -(points[m][0] * points[i][0] + points[m][1] * points[i][1]
                                                    + points[m][2] * points[i][2]))
    wrong[0] = [i, j, far]
    with pytest.raises(ValueError):
        G.verify_hull_facets(points, wrong)
    dup = [list(f) for f in facets]
    dup[1] = list(dup[0])
    with pytest.raises(ValueError, match="distinct"):
        G.verify_hull_facets(points, dup)


def test_missing_facet_cone_fails_the_solid_angle_check(points, facet_data):
    full_f = G.facet_cone_sums(points, facet_data, kmax=4)
    partial_f = G.facet_cone_sums(points, facet_data[1:], kmax=4)
    pi_lo, pi_hi = G.pi_bounds()
    assert full_f.omega.lower() <= 4 * pi_hi and full_f.omega.upper() >= 4 * pi_lo
    assert partial_f.omega.upper() < 4 * pi_lo
    fake_cells = G.CellSums(G.DyadicInterval.of(0), full_f.omega, 0, 9)
    with pytest.raises(ValueError, match="does not bracket"):
        G.geometry_bounds(partial_f, fake_cells, Fraction(99, 100))


def test_series_bracket_width_guard(points, facet_data):
    coarse = G.facet_cone_sums(points, facet_data, kmax=0)
    fake_cells = G.CellSums(G.DyadicInterval.of(0), coarse.omega, 0, 9)
    with pytest.raises(ValueError, match="solid angle"):
        G.geometry_bounds(coarse, fake_cells, Fraction(99, 100))


def test_bound_rejects_invalid_parameters(recomputed):
    g = G.GeometryBounds(Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(9, 10),
                         Fraction(3), Fraction(4))
    with pytest.raises(ValueError):
        G.l2_rotation_bound(g, Fraction(2), Fraction(1, 10**6), Fraction(0), Fraction(1, 2), Fraction(2))
    with pytest.raises(ValueError):
        G.deviation_rotation_bound(g, Fraction(2), Fraction(1), Fraction(1, 2), Fraction(1, 2))


# ---------------------------------------------------------------------------- numerical sanity checks


def test_mean_width_formula_cross_check(points, facet_data, recomputed):
    """alpha = E h_P equals (1/(8 pi)) sum_e |e| psi_e for a centrally symmetric polytope."""
    import math

    import numpy as np

    pts = np.array([[float(c) for c in p] for p in points])
    normals = {}
    for idx, fd in enumerate(facet_data):
        a = np.array([float(c) for c in fd.normal])
        normals[idx] = a / np.linalg.norm(a)
    edges: dict[frozenset, list[int]] = {}
    for idx, fd in enumerate(facet_data):
        i, j, k = fd.index
        for u, v in ((i, j), (j, k), (k, i)):
            edges.setdefault(frozenset((u, v)), []).append(idx)
    assert len(edges) == 2430 and all(len(v) == 2 for v in edges.values())
    total = 0.0
    for e, (f1, f2) in edges.items():
        u, v = tuple(e)
        total += float(np.linalg.norm(pts[u] - pts[v])) * math.acos(min(1.0, float(normals[f1] @ normals[f2])))
    alpha_mean_width = total / (8 * math.pi)
    assert abs(alpha_mean_width - float(Fraction(recomputed["means"]["alpha_lower"]))) < 1e-12


def test_monte_carlo_cross_check(points, facet_data, recomputed):
    import numpy as np

    pts = np.array([[float(c) for c in p] for p in points])
    gauge = []
    for fd in facet_data:
        a = np.array([float(c) for c in fd.normal])
        gauge.append(a / float(fd.offset))
    gauge = np.array(gauge)
    rng = np.random.default_rng(7)
    z = rng.normal(size=(200_000, 3))
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    h = (z @ pts.T).max(axis=1)
    rho = 1.0 / (z @ gauge.T).max(axis=1)
    m = recomputed["means"]
    se = 1.0 / np.sqrt(len(z))
    assert abs(h.mean() - float(Fraction(m["alpha_lower"]))) < 6 * h.std() * se
    assert abs(rho.mean() - float(Fraction(m["beta_lower"]))) < 6 * rho.std() * se
    assert abs((rho**2).mean() - float(Fraction(m["E_rho_squared_upper"]))) < 6 * (rho**2).std() * se
