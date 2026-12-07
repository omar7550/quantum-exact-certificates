"""Assemble data/coloring_game/results.json from committed certificates, strategies and numerics.

    uv run python scripts/coloring_game_results.py

Exact statements are derived only from certificates that ``coloring_game_verify.py`` accepts (phase 1:
level 1+AB Gram certificates ``cert_*.json``; phase 2: block certificates ``blockcert_*.json``) and from the
exact strategies; numerical files are summarised in their own sections and never enter a statement.

Derivation (convexity in p, see the note): with p_s the smallest p of a tight certificate for the
Section 4.1 family, the tensor-product and the commuting-operator value equal the sync line on [p_s, 1];
with p_d the largest p of a tight certificate for the dumping family (p_d = 0 if there is none), both
equal the dump line on [0, p_d]; in between, the lower convex envelope of all certified points (with the
exact values at p_d and p_s) is a certified upper bound and max(sync line, dump line) a lower bound.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.coloring_game import affine_value, synchronous_quantum_value, threshold_p  # noqa: E402

DATA = ROOT / "data" / "coloring_game"


def lower(n: int, m: int, p: Fraction, extra=()) -> Fraction:
    """max of the Section 4.1 strategy, the Section 4.5 dumping strategy (xi = m - 2, mu' = 0) and the exact
    strategies with (xi, mu') in `extra`."""
    vals = [synchronous_quantum_value(n, m, p), affine_value(n, m, m - 2, 0, p)]
    vals += [affine_value(n, m, xi, mu, p) for xi, mu in extra]
    return max(vals)


def line_breakpoints(n: int, m: int, extra=()) -> list[Fraction]:
    """All p in (0, 1) where two of the lower-bound lines cross (the kinks of their maximum)."""
    lines = [(Fraction(n), Fraction(n * n, m) - n), (Fraction(m - 2), Fraction(0))] + [(Fraction(a), Fraction(b)) for a, b in extra]
    out = set()
    for i in range(len(lines)):
        for j in range(i + 1, len(lines)):
            f = lambda p: affine_value(n, m, *lines[i], p) - affine_value(n, m, *lines[j], p)  # noqa: E731
            f0, f1 = f(Fraction(0)), f(Fraction(1))
            if f0 != f1:
                z = f0 / (f0 - f1)
                if 0 < z < 1:
                    out.add(z)
    return sorted(out)


def merged_intervals(iv):
    iv = sorted(iv)
    out = []
    for a, b in iv:
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out


def crossing(n: int, m: int) -> Fraction:
    """p where the dumping line meets the synchronous line."""
    q = Fraction(n - m, m * (n - 1))
    f = lambda p: 1 - p + p * Fraction(m - 2, n) - (p + (1 - p) * (1 - q))  # noqa: E731
    f0, f1 = f(Fraction(0)), f(Fraction(1))
    return f0 / (f0 - f1)


def lower_hull(points):
    """Lower convex envelope of points (p, lam, info) sorted by p (at equal p the smallest lam is kept)."""
    best: dict = {}
    for p, lam, info in points:
        if p not in best or lam < best[p][0]:
            best[p] = (lam, info)
    pts = sorted((p, lam, info) for p, (lam, info) in best.items())
    hull: list = []
    for pt in pts:
        while len(hull) >= 2:
            (p1, l1, _), (p2, l2, _) = hull[-2], hull[-1]
            # drop the middle point if it is not strictly below the chord from hull[-2] to pt
            if (l2 - l1) * (pt[0] - p1) >= (pt[1] - l1) * (p2 - p1):
                hull.pop()
            else:
                break
        hull.append(pt)
    return hull


def build():
    ver = json.loads((DATA / "verification.json").read_text())
    ok1 = {c["file"]: c for c in ver["certificates"] if c["ok"]}
    ok2 = {c["file"]: c for c in ver.get("block_certificates", []) if c["ok"]}
    certs: dict = {}
    for path in sorted((DATA / "certificates").glob("cert_*.json")):
        if path.name in ok1:
            c = json.loads(path.read_text())
            fam = c.get("tight_strategies", []) if c["kind"] == "tight" else []
            certs.setdefault((c["n"], c["m"]), []).append((path.name, c["p"], c["lam"], c["kind"], c["level"], fam, "phase 1 (Gram certificate)"))
    for path in sorted((DATA / "certificates").glob("blockcert_*.json")):
        if path.name in ok2:
            c = json.loads(path.read_text())
            fam = c.get("tight_strategies", []) if c["kind"] == "tight" else []
            certs.setdefault((c["n"], c["m"]), []).append((path.name, c["p"], c["lam"], c["kind"], c["level"], fam, "phase 2 (block certificate)"))
    out = {"source": "arXiv:2611.19002v1", "pairs": []}
    for pair in ver["pairs"]:
        n, m = pair["n"], pair["m"]
        cs = certs.get((n, m), [])
        pc = crossing(n, m)
        rec = {
            "n": n,
            "m": m,
            "p_th": str(threshold_p(n, m)),
            "sync_line": f"p + (1 - p)(1 - {Fraction(n - m, m * (n - 1))})",
            "dump_line": f"1 - p + p*{Fraction(m - 2, n)}",
            "dump_sync_crossing": str(pc),
            "fourier_strategy": pair["fourier_strategy"],
            "dump_strategy": pair["dump_strategy"],
        }
        pts = [{"p": "0", "lam": "1", "certificate": None, "kind": "trivial (1 - W is a sum of squares of the losing products)", "level": None,
                "families": [], "phase": None}]
        for name, p, lam, kind, level, fam, phase in cs:
            pts.append({"p": p, "lam": lam, "certificate": name, "kind": kind, "level": level, "families": fam, "phase": phase})
        pts.sort(key=lambda q: (Fraction(q["p"]), Fraction(q["lam"])))
        rec["upper_bound_points"] = pts
        sync_t = [q for q in pts if q["kind"] == "tight" and "sync" in q["families"]]
        dump_t = [q for q in pts if q["kind"] == "tight" and "dump" in q["families"]]
        ps = min(sync_t, key=lambda q: Fraction(q["p"])) if sync_t else None
        pd = max(dump_t, key=lambda q: Fraction(q["p"])) if dump_t else None
        if ps:
            rec["proved_interval"] = {
                "from": ps["p"],
                "to": "1",
                "value": f"p + (1 - p)(1 - {Fraction(n - m, m * (n - 1))})",
                "certificate": ps["certificate"],
                "level": ps["level"],
                "sets": "tensor-product and commuting-operator",
                "argument": "Section 4.1 strategy attains the value; the tight certificate at p = from bounds the commuting-operator value there; both values are convex in p and equal 1 at p = 1, so they equal the synchronous line on [from, 1].",
            }
        if pd:
            rec["proved_dump_interval"] = {
                "from": "0",
                "to": pd["p"],
                "value": f"1 - p + p*{Fraction(m - 2, n)}",
                "certificate": pd["certificate"],
                "level": pd["level"],
                "sets": "tensor-product and commuting-operator",
                "argument": "the dumping strategy attains the value; the tight certificate at p = to bounds the commuting-operator value there by the dump line; both values are convex in p and at most 1 = dump line at p = 0, so they equal the dump line on [0, to].",
            }
        better = [r for r in ver.get("exact_strategies", []) if r["ok"]] if (n, m) == (5, 4) else []
        extra = [(Fraction(r["xi"]), Fraction(r["mu_off"])) for r in better]
        if better:
            rec["better_strategies"] = {
                "family": "trine-dumping strategies of qc_lab.coloring_game_strategies (local dimension 3, entries in Q(sqrt 3))",
                "strategies": better,
                "value_above_both_lines_on": [[str(a), str(b)] for a, b in merged_intervals(
                    [(Fraction(r["beats_dump_line_above"]), Fraction(r["beats_sync_line_below"])) for r in better
                     if Fraction(r["beats_dump_line_above"]) < Fraction(r["beats_sync_line_below"])])],
                "sync_line_beaten_below": str(max(Fraction(r["beats_sync_line_below"]) for r in better)),
                "evidence": "proved exactly",
            }
        lo = Fraction(pd["p"]) if pd else Fraction(0)
        hi = Fraction(ps["p"]) if ps else Fraction(1)
        rec["complete"] = bool(ps and pd and lo == hi)
        if rec["complete"]:
            rec["synchronous_optimality"] = {"suboptimal_for_p_below": str(lo), "optimal_for_p_from": str(lo), "exact_point": str(lo), "equals_crossing": lo == pc}
        else:
            below = max([pc] + [Fraction(r["beats_sync_line_below"]) for r in better])
            rec["synchronous_optimality"] = {"suboptimal_for_p_below": str(below), "optimal_for_p_from": str(hi), "exact_point": None,
                                             "bracket": [str(below), str(hi)],
                                             "suboptimality_from": "dumping strategy" + (" and trine-dumping strategies" if better else "")}
        segs = []
        if not rec["complete"]:
            cand = [(Fraction(q["p"]), Fraction(q["lam"]), q["certificate"]) for q in pts if lo <= Fraction(q["p"]) <= hi]
            hull = lower_hull(cand)
            kinks = line_breakpoints(n, m, extra)
            for (pa, la, fa), (pb, lb, fb) in zip(hull, hull[1:]):
                xs = [pa, pb] + [x for x in kinks if pa < x < pb]
                gaps = [la + (lb - la) * (x - pa) / (pb - pa) - lower(n, m, x, extra) for x in xs]
                segs.append({"from": str(pa), "to": str(pb), "upper_at_from": str(la), "upper_at_to": str(lb), "certificate_from": fa,
                             "certificate_to": fb, "lower": "max(sync line, dump line" + (", trine-dumping lines)" if extra else ")"),
                             "max_gap": str(max(gaps)), "max_gap_float": float(max(gaps))})
        rec["certified_bound_segments"] = segs
        for name in ("npa_scan", "seesaw"):
            f = DATA / f"{name}_n{n}_m{m}.json"
            rec[name + "_file"] = f.name if f.exists() else None
        f = DATA / f"npa_scan_n{n}_m{m}.json"
        if f.exists():
            scan = json.loads(f.read_text())
            low = [q for q in scan["points"] if q["p_float"] <= 0.1 and q["npa_minus_max_lower"] > 1e-6]
            if low:
                slopes = [(1 - q["npa_upper_float"]) / q["p_float"] for q in low]
                ident = Fraction(sum(slopes) / len(slopes)).limit_denominator(200)
                rec["npa_low_p_line"] = {
                    "evidence": "numerical evidence only",
                    "level": scan["level"],
                    "points": [q["p"] for q in low],
                    "slopes_float": slopes,
                    "spread": max(slopes) - min(slopes),
                    "rational_with_denominator_at_most_200": str(ident),
                    "distance_to_it": max(abs(x - float(ident)) for x in slopes),
                }
        f2 = DATA / f"npa_level2_scan_n{n}_m{m}.json"
        if f2.exists():
            sc = json.loads(f2.read_text())
            rec["level2_numerics"] = {
                "evidence": "numerical evidence only",
                "file": f2.name,
                "dump_bracket": sc.get("dump_bracket"),
                "sync_bracket": sc.get("sync_bracket"),
                "largest_excess_over_max_lower": max(q["margin_over_max_lower"] for q in sc["points"]),
                "smallest_sanity_margin": min(q["margin_over_max_lower"] for q in sc["points"]),
            }
        out["pairs"].append(rec)
    return out


def main():
    res = build()
    (DATA / "results.json").write_text(json.dumps(res, indent=1) + "\n")
    print("wrote data/coloring_game/results.json")


if __name__ == "__main__":
    main()
