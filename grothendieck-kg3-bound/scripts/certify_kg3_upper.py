#!/usr/bin/env python3
"""Generate or check data/grothendieck/kg3_upper_rotation_certificate.json.

Certified claim (exact, zero-float verification; finite local model of Designolle et al. 2023
as the single cited input, exactly as in lemmata 2611.00009):

    K_G(3) < 1.4503918   (rotation average + L^2 remainder, Krivine's bound on K_G)
    K_G(3) < 1.4505072   (rotation average + three-dimensional deviation, no Krivine)

both strictly below the previous record K_G(3) < 1.451263576 (Pokutta, lemmata 2611.00009).

The facet list of conv(+-V) is found with scipy's Qhull on float64 copies of the exact
vertices. That search is the only floating-point step; every facet is then re-verified with
integer arithmetic (qc_lab.grothendieck_kg3.verify_hull_facets) and all bounds are recomputed
exactly by qc_lab.grothendieck_kg3.verify_certificate.

Usage:
    uv run python scripts/certify_kg3_upper.py            # write the certificate
    uv run python scripts/certify_kg3_upper.py --check    # recompute and compare
    uv run python scripts/certify_kg3_upper.py --supplement DIB_23_sup.jl   # also compare the
        three published rationals with a downloaded copy of the PRR supplement
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

from qc_lab import grothendieck_kg3 as G

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "grothendieck"
VERTICES = DATA / "pol406_dib23_rational.txt"
POL406 = DATA / "pol406.dat"
RATIONALS = DATA / "dib23_published_rationals.json"
OUTPUT = DATA / "kg3_upper_rotation_certificate.json"
MODULE = ROOT / "src" / "qc_lab" / "grothendieck_kg3.py"
JULIA = ROOT / "scripts" / "rationalize_pol406.jl"

CLAIM_L2 = "1.4503918"
CLAIM_FREE = "1.4505072"


def find_facets(points: list[G.Vec]) -> list[list[int]]:
    """Float search for the hull facets (verified exactly afterwards), outward oriented and
    listed in a canonical order."""
    import numpy as np
    from scipy.spatial import ConvexHull

    arr = np.array([[float(c) for c in p] for p in points])
    hull = ConvexHull(arr)
    facets = []
    for simplex in hull.simplices:
        i, j, k = (int(t) for t in simplex)
        p, q, r = arr[i], arr[j], arr[k]
        if float(np.cross(q - p, r - p) @ p) < 0:
            j, k = k, j
        # rotate so the smallest index comes first (keeps the orientation)
        rot = [(i, j, k), (j, k, i), (k, i, j)]
        facets.append(list(min(rot)))
    facets.sort()
    return facets


def check_supplement(path: Path, rationals: dict) -> None:
    source = path.read_text(encoding="utf-8")
    for key, symbol in (("eta_squared", "η²"), ("upsilon", "υ"), ("v0", "v₀")):
        match = re.search(r"^" + symbol + r" = ([0-9]+)//([0-9]+)$", source, re.M)
        if not match or list(match.groups()) != rationals[key]:
            raise SystemExit(f"{symbol} differs from the stored published value")
    print("supplement: eta^2, upsilon and v0 match the stored rationals digit for digit")


def build() -> dict:
    vertices_text = VERTICES.read_text(encoding="utf-8")
    blob = POL406.read_bytes()
    rat_json = json.loads(RATIONALS.read_text(encoding="utf-8"))
    points = G.symmetric_points(G.parse_rational_vertices(vertices_text))
    facets = find_facets(points)
    params = G.CertificateParameters()
    # Fix the free scalars from a first exact pass so that the stored parameters are explicit.
    body = G.compute_certificate(vertices_text, blob, rat_json["rationals"], facets, params)
    l2 = body["results"]["l2_krivine_robust"]
    dev = body["results"]["deviation_krivine_free_robust"]
    cert = {
        "schema_version": 1,
        "title": "Exact upper bounds on the order-three real Grothendieck constant K_G(3) "
                 "from the published 406-direction local model",
        "claim": {
            "kg3_upper_l2_krivine": CLAIM_L2,
            "kg3_upper_krivine_free": CLAIM_FREE,
            "previous_record_upper": "1.451263576",
            "previous_record_source": "S. Pokutta, Bounds for finite-order Grothendieck constants, "
                                      "lemmata 2611.00009 (2026), Theorem 3",
            "best_published_lower": "1.4397098471655953",
            "statement": "K_G(3) < 1.4503918 (and < 1.4505072 without Krivine's bound), "
                         "assuming the finite local model of Designolle et al. (PRR 5, 043059, 2023) "
                         "at visibility (173/250)/(1+sqrt(upsilon)) for 406 unit Bloch vectors "
                         "within 1e-6 of the certified vertices.",
            "cited_inputs": [
                "Finite local model of Designolle, Iommazzo, Besancon, Knebel, Gelss, Pokutta, "
                "Phys. Rev. Research 5, 043059 (2023), Eq. (4) and supplement (explicit "
                "decomposition available from the authors on request); identical input to "
                "lemmata 2611.00009.",
                "Krivine (1979): K_G <= pi/(2 ln(1+sqrt 2)) (only for kg3_upper_l2_krivine).",
            ],
        },
        "inputs": {
            "pol406_dat": {
                "path": "data/grothendieck/pol406.dat",
                "sha256": G.sha256_hex(blob),
                "origin": "https://github.com/ZIB-IOL/BellPolytopes.jl/blob/"
                          "15c68a11967a2a41c92e4eb9c4b9b20062b762b9/polyhedra/pol406.dat",
                "note": "Julia-serialized 406x3 Float64 matrix (MIT License); identical at "
                        "v0.1.0 and v0.2.3.",
            },
            "rational_vertices": {
                "path": "data/grothendieck/pol406_dib23_rational.txt",
                "sha256": G.sha256_hex(vertices_text.encode("utf-8")),
                "generator": "scripts/rationalize_pol406.jl (verbatim BellPolytopes.jl v0.1.0 "
                             "pythagorean_approximation, Julia 1.9.4)",
                "generator_sha256": G.sha256_hex(JULIA.read_bytes()),
            },
            "published_rationals": {
                "path": "data/grothendieck/dib23_published_rationals.json",
                "sha256": G.sha256_hex(RATIONALS.read_bytes()),
            },
        },
        "source_sha256": {
            "src/qc_lab/grothendieck_kg3.py": G.sha256_hex(MODULE.read_bytes()),
            "scripts/certify_kg3_upper.py": G.sha256_hex(Path(__file__).read_bytes()),
        },
        "parameters": {
            "epsilon": l2["epsilon"],
            "facet_kmax": params.facet_kmax,
            "cell_nmax": params.cell_nmax,
            "c_a": l2["c_a"],
            "c_b": l2["c_b"],
            "c_a_dev": dev["c_a"],
            "c_b_dev": dev["c_b"],
        },
        "hull_facets": facets,
    }
    cert.update(body)
    return cert


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="verify the stored certificate")
    parser.add_argument("--supplement", type=Path, help="downloaded DIB_23_sup.jl to compare")
    args = parser.parse_args()
    rat_json = json.loads(RATIONALS.read_text(encoding="utf-8"))
    if args.supplement:
        check_supplement(args.supplement, rat_json["rationals"])
    if args.check:
        cert = json.loads(OUTPUT.read_text(encoding="utf-8"))
        if cert["inputs"]["published_rationals"]["sha256"] != G.sha256_hex(RATIONALS.read_bytes()):
            raise SystemExit("published rationals file hash mismatch")
        body = G.verify_certificate(cert, VERTICES.read_text(encoding="utf-8"), POL406.read_bytes(),
                                    rat_json["rationals"])
        src = cert["source_sha256"]
        if src["src/qc_lab/grothendieck_kg3.py"] != G.sha256_hex(MODULE.read_bytes()):
            raise SystemExit("verifier source hash mismatch")
        if src["scripts/certify_kg3_upper.py"] != G.sha256_hex(Path(__file__).read_bytes()):
            raise SystemExit("certificate script hash mismatch")
        if cert["inputs"]["rational_vertices"]["generator_sha256"] != G.sha256_hex(JULIA.read_bytes()):
            raise SystemExit("rationalization script hash mismatch")
    else:
        cert = build()
        OUTPUT.write_text(json.dumps(cert, indent=1) + "\n", encoding="utf-8")
        body = cert
        print(f"wrote {OUTPUT.relative_to(ROOT)}")
    r = body["results"]
    print("eta^2 equals the published DIB23 rational:", body["provenance_checks"]["eta_squared_equals_published_dib23_value"])
    print("alpha = E h_P  >=", body["means"]["alpha_lower_decimal"])
    print("beta  = E rho  >=", body["means"]["beta_lower_decimal"])
    print("E rho^2        <=", body["means"]["E_rho_squared_upper_decimal"])
    print("K_G(3) <=", r["l2_krivine_robust"]["decimal_upper"], "(Krivine variant, eps = 1e-6)")
    print("K_G(3) <=", r["l2_krivine_exact_vertices"]["decimal_upper"], "(Krivine variant, exact vertices)")
    print("K_G(3) <=", r["deviation_krivine_free_robust"]["decimal_upper"], "(Krivine-free, eps = 1e-6)")
    print("previous record 1.451263576 (lemmata 2611.00009); replayed",
          body["baselines"]["pokutta2611_rotation_replay_decimal"])
    ok_l2 = Fraction(r["l2_krivine_robust"]["value"]) < Fraction(CLAIM_L2) < G.POKUTTA_2611_UPPER
    ok_free = Fraction(r["deviation_krivine_free_robust"]["value"]) < Fraction(CLAIM_FREE) < G.POKUTTA_2611_UPPER
    print(f"claims: K_G(3) < {CLAIM_L2} certified: {ok_l2}; K_G(3) < {CLAIM_FREE} certified: {ok_free}")
    return 0 if ok_l2 and ok_free else 1


if __name__ == "__main__":
    raise SystemExit(main())
