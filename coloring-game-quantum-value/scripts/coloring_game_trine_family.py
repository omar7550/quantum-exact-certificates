"""The trine-dumping family for (n, m) = (5, 4) in floating point (evidence only).

    uv run python scripts/coloring_game_trine_family.py     # writes data/coloring_game/trine_family_n5_m4.json

With 2a^2 + b^2 = 1, a = sin(t)/sqrt 2, b = cos(t), the family has xi = 2b^2 + (3/2)(a + b)^2 and
mu' = 3(b - a/2)^2 (the closed form re-derived exactly at rational points by coloring_game_verify.py).
This script maximises over t, by a fine grid followed by golden-section refinement, (i) the value at a
grid of p, (ii) the largest p at which a member is above the sync line and (iii) the smallest p at which a
member is above the dump line.  Only floating point; nothing here is a result.
"""

from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "coloring_game" / "trine_family_n5_m4.json"


def xi_mu(t):
    a, b = math.sin(t) / math.sqrt(2), math.cos(t)
    return 2 * b * b + 1.5 * (a + b) ** 2, 3 * (b - a / 2) ** 2


def value(t, p):
    xi, mu = xi_mu(t)
    return 1 - p + p * xi / 5 - (1 - p) * mu / 20


def p_hi(t):
    xi, mu = xi_mu(t)
    return (1 / 16 - mu / 20) / (17 / 16 - xi / 5 - mu / 20)


def p_lo(t):
    xi, mu = xi_mu(t)
    den = xi / 5 - 2 / 5 + mu / 20
    return (mu / 20) / den if den > 0 else math.inf


def maximise(f, lo=0.0, hi=math.pi / 2, grid=20000):
    ts = [lo + (hi - lo) * i / grid for i in range(grid + 1)]
    i = max(range(len(ts)), key=lambda k: f(ts[k]))
    a, b = ts[max(i - 1, 0)], ts[min(i + 1, grid)]
    g = (math.sqrt(5) - 1) / 2
    for _ in range(200):
        c, d = b - g * (b - a), a + g * (b - a)
        if f(c) >= f(d):
            b = d
        else:
            a = c
    t = (a + b) / 2
    return t, f(t)


def main():
    pc = 5 / 53
    rec = {"n": 5, "m": 4, "evidence": "numerical evidence only", "method": "grid of 20000 points in t, then golden-section search"}
    t, v = maximise(lambda t: value(t, pc))
    rec["value_at_crossing"] = {"p": "5/53", "max_value": v, "t": t, "xi_mu": xi_mu(t),
                                "closed_form_candidate": "48/53 + (sqrt(25849) - 77)/2120",
                                "closed_form_candidate_float": 48 / 53 + (math.sqrt(25849) - 77) / 2120}
    t, v = maximise(p_hi)
    rec["largest_p_above_sync_line"] = {"p": v, "t": t, "xi_mu": xi_mu(t)}
    t, v = maximise(lambda t: -p_lo(t))
    rec["smallest_p_above_dump_line"] = {"p": -v, "t": t, "xi_mu": xi_mu(t)}
    grid = []
    for k in range(1, 23):
        p = k / 200
        t, v = maximise(lambda t: value(t, p))
        sync, dump = 15 / 16 + p / 16, 1 - 3 * p / 5
        grid.append({"p": str(Fraction(k, 200)), "family_max": v, "minus_max_lines": v - max(sync, dump)})
    rec["grid"] = grid
    disc = ROOT / "data" / "coloring_game" / "seesaw_discovery_n5_m4.json"
    if disc.exists():
        d = json.loads(disc.read_text())
        best = max(r["best"] for r in d["runs"] if r["p"] == "5/53")
        rec["seesaw_best_at_crossing"] = best
        rec["seesaw_minus_family_max"] = best - rec["value_at_crossing"]["max_value"]
    OUT.write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps({k: rec[k] for k in ("value_at_crossing", "largest_p_above_sync_line", "smallest_p_above_dump_line")}, indent=1))


if __name__ == "__main__":
    main()
