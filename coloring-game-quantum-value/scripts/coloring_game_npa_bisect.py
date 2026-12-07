"""Bisection for the p where the numerical NPA bound leaves the synchronous line (evidence only).

    uv run --no-project --python 3.12 --with numpy --with scipy --with cvxpy --with clarabel \\
        python scripts/coloring_game_npa_bisect.py --n 4 --m 3 --lo 71/500 --hi 29/200 --steps 6 \\
        --out data/coloring_game/npa_scan_n4_m3.json

A point counts as 'above' when NPA - sync > 2e-7 (solver tolerance about 1e-9).  The bracket
[lo, hi] is stored as "departure_bracket" in the scan file, with every evaluated point.
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from coloring_game_symmetric_sdp import SymmetricNPA  # noqa: E402

from qc_lab.coloring_game import synchronous_quantum_value  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--lo", required=True)
    ap.add_argument("--hi", required=True)
    ap.add_argument("--steps", type=int, default=6)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    n, m = args.n, args.m
    S = SymmetricNPA(n, m, "1+AB")
    lo, hi = Fraction(args.lo), Fraction(args.hi)
    path = Path(args.out)
    rec = json.loads(path.read_text()) if path.exists() else {"n": n, "m": m, "level": "1+AB", "solver": "CLARABEL via cvxpy, tolerances 1e-10", "points": []}
    evals = []
    for _ in range(args.steps):
        mid = (lo + hi) / 2
        res = S.solve(mid)
        gap = res["lam"] - float(synchronous_quantum_value(n, m, mid))
        evals.append({"p": str(mid), "npa_minus_sync": gap})
        print(json.dumps(evals[-1]), flush=True)
        if gap > 2e-7:
            lo = mid
        else:
            hi = mid
    rec["departure_bracket"] = [float(lo), float(hi)]
    rec["departure_bisection"] = evals
    path.write_text(json.dumps(rec, indent=1) + "\n")
    print("bracket", float(lo), float(hi))


if __name__ == "__main__":
    main()
