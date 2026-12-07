"""Numerical NPA upper bounds (symmetry-reduced, level 1+AB) on a grid of p; floating point, evidence only.

    uv run --no-project --python 3.12 --with numpy --with scipy --with cvxpy --with clarabel \\
        python scripts/coloring_game_npa_scan.py --n 4 --m 3 --p 1/100 1/10 ... --out data/coloring_game/npa_scan_n4_m3.json
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from coloring_game_symmetric_sdp import SymmetricNPA  # noqa: E402

from qc_lab.coloring_game import synchronous_quantum_value  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--level", default="1+AB")
    ap.add_argument("--p", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    n, m = args.n, args.m
    S = SymmetricNPA(n, m, args.level)
    path = Path(args.out)
    import os

    solver = "SCS via cvxpy, eps 1e-8, at most 60000 iterations" if os.environ.get("COLORING_SDP_SOLVER") == "SCS" else "CLARABEL via cvxpy, tolerances 1e-10"
    rec = json.loads(path.read_text()) if path.exists() else {"n": n, "m": m, "level": args.level, "solver": solver, "points": []}
    for s in args.p:
        p = Fraction(s)
        t = time.time()
        res = S.solve(p)
        ev = np.linalg.eigvalsh(res["G"])
        sync = float(synchronous_quantum_value(n, m, p))
        dump = float(1 - p + p * Fraction(m - 2, n))
        pt = {
            "p": str(p),
            "p_float": float(p),
            "status": res["status"],
            "npa_upper_float": res["lam"],
            "sync_value": sync,
            "dump_value": dump,
            "npa_minus_max_lower": res["lam"] - max(sync, dump),
            "dual_gram_numerical_rank": int((ev > 1e-6).sum()),
            "seconds": round(time.time() - t, 1),
        }
        rec["points"] = [q for q in rec["points"] if q["p"] != pt["p"]] + [pt]
        rec["points"].sort(key=lambda q: q["p_float"])
        path.write_text(json.dumps(rec, indent=1) + "\n")
        print(json.dumps(pt), flush=True)


if __name__ == "__main__":
    main()
