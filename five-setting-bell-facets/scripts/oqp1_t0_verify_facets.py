"""T0: exact facet verification of the (2,5,3,2) class representatives of arXiv:2611.37893v1, Table 2.

Reads   data/oqp1_facets/table2_facets.json      (verbatim transcription with source hashes)
        data/oqp1_facets/cope_colbeck_2332.json   (Cope-Colbeck arXiv:1812.10017v3 matrices)
Writes  data/oqp1_facets/t0_facet_verification.json

Checks, all in exact integer / rational arithmetic:
  * the parse of every verbatim table row;
  * validity of F >= 0 on all 3^2 * 2^5 deterministic strategies and affine rank D - 1 of the
    saturating strategies (facet of the (2,5,3,2) local polytope), and the same test in the
    (2,m,3,2) scenario of the m indispensable settings;
  * the number of indispensable Bob settings m of every row and the counts per m;
  * the saturating-vertex counts quoted in Section 8.6 for classes 9 and 10;
  * pairwise inequivalence of the ten rows through a relabelling invariant (value histogram);
  * for the classes with m <= 3: orbit sizes under the relabelling group of (2,3,3,2) and the
    identification with the representatives of Cope and Colbeck (arXiv:1812.10017v3, Section IV.C
    and Table III).
"""

from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

from qc_lab.oqp1_facets import dimension, facet_report, functional_from_row, parse_affine

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "oqp1_facets"


def value_vector_2332(fn, settings=(0, 1, 2)):
    """Values of F on the 72 deterministic strategies of (2,3,3,2) (Bob settings ``settings``)."""
    vals = {}
    for alpha in itertools.product(range(3), repeat=2):
        for beta in itertools.product(range(2), repeat=3):
            full = [0] * 5
            for k, y in enumerate(settings):
                full[y] = beta[k]
            vals[(alpha, beta)] = Fraction(fn.det_value(alpha, tuple(full)))
    return vals


def cc_value_vector(matrix):
    """Values of tr(I^T Pi) - 1 on the 72 deterministic strategies (rows (x,a), columns (y,b))."""
    vals = {}
    for alpha in itertools.product(range(3), repeat=2):
        for beta in itertools.product(range(2), repeat=3):
            tot = Fraction(0)
            for x in range(2):
                for y in range(3):
                    tot += matrix[3 * x + alpha[x]][2 * y + beta[y]]
            vals[(alpha, beta)] = tot - 1
    return vals


def normalise(vals):
    """Primitive integer vector proportional to the value vector (canonical under positive scaling)."""
    keys = sorted(vals)
    den = 1
    for k in keys:
        den = den * vals[k].denominator // math.gcd(den, vals[k].denominator)
    ints = [int(vals[k] * den) for k in keys]
    g = 0
    for v in ints:
        g = math.gcd(g, v)
    return tuple(v // g for v in ints), keys


def group_2332():
    """All 2 * 6^2 * 6 * 2^3 = 3456 relabellings of (2,3,3,2), as maps on deterministic strategies."""
    perms3 = list(itertools.permutations(range(3)))
    out = []
    for sa in itertools.permutations(range(2)):
        for pa in itertools.product(perms3, repeat=2):
            for sb in itertools.permutations(range(3)):
                for fb in itertools.product(range(2), repeat=3):
                    out.append((sa, pa, sb, fb))
    return out


def act(g, alpha, beta):
    sa, pa, sb, fb = g
    a2 = [0, 0]
    for x in range(2):
        a2[sa[x]] = pa[x][alpha[x]]
    b2 = [0, 0, 0]
    for y in range(3):
        b2[sb[y]] = beta[y] ^ fb[y]
    return tuple(a2), tuple(b2)


def orbit(vals, group):
    keys = sorted(vals)
    seen = set()
    for g in group:
        img = {act(g, a, b): v for (a, b), v in vals.items()}
        seen.add(normalise(img)[0])
    return seen


def main() -> None:
    table = json.loads((DATA / "table2_facets.json").read_text())
    cc = json.loads((DATA / "cope_colbeck_2332.json").read_text())
    classes = []
    fns = {}
    for row in table["classes"]:
        k = row["class"]
        fn = functional_from_row(row["g_tex"], row["ells_tex"])
        fns[k] = fn
        rep5 = facet_report(fn, 5)
        m = row["m"]
        # Facet test in the scenario of the m indispensable settings (Bob settings 1..m).
        rep_m = facet_report(fn, m)
        classes.append(
            {
                "class": k,
                "m_table": m,
                "g_tex": row["g_tex"],
                "ells_tex": row["ells_tex"],
                "parsed_g": parse_affine(row["g_tex"]),
                "parsed_ells": [parse_affine(t) for t in row["ells_tex"]],
                "scenario_2532": rep5,
                "scenario_2m32": {
                    "m": m,
                    "n_deterministic": rep_m["n_deterministic"],
                    "dimension_D": rep_m["dimension_D"],
                    "valid": rep_m["valid"],
                    "n_saturating": rep_m["n_saturating"],
                    "affine_rank_saturating": rep_m["affine_rank_saturating"],
                    "is_facet": rep_m["is_facet"],
                },
                "m_verified": len(rep5["indispensable_settings"]),
            }
        )
    counts_by_m = {str(m): sum(1 for c in classes if c["m_verified"] == m) for m in range(1, 6)}

    # Inequivalence: the normalised histogram of F-values over the 288 deterministic strategies is
    # invariant under relabellings (which permute the strategies) and positive rescaling.
    def hist_key(c):
        h = c["scenario_2532"]["value_histogram"]
        g = 0
        for v, _ in h:
            g = math.gcd(g, v)
        return tuple((v // g, n) for v, n in h)

    keys = [hist_key(c) for c in classes]
    pairwise_distinct = len(set(keys)) == len(keys)

    # Cope-Colbeck cross-check in (2,3,3,2).
    group = group_2332()
    cc_vecs = {}
    for name, mat in cc["matrices"].items():
        matF = [[Fraction(e) for e in row] for row in mat]
        vals = cc_value_vector(matF)
        cc_vecs[name] = {
            "min_value": str(min(vals.values())),
            "vector": normalise(vals)[0],
        }
    cc_rows = []
    for c in classes:
        if c["m_verified"] > 3:
            continue
        k = c["class"]
        vals = value_vector_2332(fns[k])
        orb = orbit(vals, group)
        matches = [name for name, d in cc_vecs.items() if d["vector"] in orb]
        cc_rows.append({"class": k, "orbit_size_2332": len(orb), "equivalent_to_cope_colbeck": matches})
    cc_orbit_sizes = sorted(r["orbit_size_2332"] for r in cc_rows)
    published_sizes = sorted(cc["table_III_facet_counts"].values())
    out = {
        "source_table": table["source"]["table_location"],
        "source_tex_sha256": table["source"]["tex_sha256"],
        "scenario": "(X,Y,A,B) = (2,5,3,2)",
        "dimension_D_2532": dimension(5),
        "n_rows_table2": len(classes),
        "n_nontrivial_rows_table2": sum(1 for c in classes if c["class"] != 1),
        "all_rows_facets_of_2532": all(c["scenario_2532"]["is_facet"] for c in classes),
        "all_rows_facets_of_2m32": all(c["scenario_2m32"]["is_facet"] for c in classes),
        "m_matches_table": all(c["m_verified"] == c["m_table"] for c in classes),
        "class_counts_by_m": counts_by_m,
        "class_counts_by_m_published": {"1": 1, "2": 1, "3": 3, "4": 3, "5": 2},
        "saturating_counts_classes_9_10": {
            "9": next(c for c in classes if c["class"] == 9)["scenario_2532"]["n_saturating"],
            "10": next(c for c in classes if c["class"] == 10)["scenario_2532"]["n_saturating"],
        },
        "saturating_counts_classes_9_10_published": {"9": 50, "10": 64},
        "value_histograms_pairwise_distinct": pairwise_distinct,
        "cope_colbeck_2332": {
            "source": cc["source"],
            "relabelling_group_order_2332": len(group),
            "cope_colbeck_min_values": {k: v["min_value"] for k, v in cc_vecs.items()},
            "classes": cc_rows,
            "orbit_sizes_sorted": cc_orbit_sizes,
            "published_table_III_counts_sorted": published_sizes,
            "orbit_sizes_match_published": cc_orbit_sizes == published_sizes,
            "total_facets_2332": sum(cc_orbit_sizes),
        },
        "classes": classes,
    }
    out["t0_pass"] = bool(
        out["all_rows_facets_of_2532"]
        and out["all_rows_facets_of_2m32"]
        and out["m_matches_table"]
        and counts_by_m == out["class_counts_by_m_published"]
        and out["saturating_counts_classes_9_10"] == {"9": 50, "10": 64}
        and pairwise_distinct
        and out["cope_colbeck_2332"]["orbit_sizes_match_published"]
        and all(len(r["equivalent_to_cope_colbeck"]) == 1 for r in cc_rows if r["class"] in (3, 4, 5))
        and sorted(r["equivalent_to_cope_colbeck"][0] for r in cc_rows if r["class"] in (3, 4, 5)) == ["I1", "I2", "I3"]
    )
    (DATA / "t0_facet_verification.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "classes"}, indent=1))


if __name__ == "__main__":
    main()
