"""Numerical scan and bisection of the block-diagonal NPA bound (floating point, evidence only).

    uv run --no-project --python 3.12 --with numpy --with scipy --with clarabel \\
        python scripts/coloring_game_block_scan.py --n 4 --m 3 --level 2 --p 1/20 1/8 4/31 --bisect 14 \\
        --out npa_scan_example.json

Every point records Clarabel's status, primal and dual residuals, the residual of the identity recomputed
here, the smallest block eigenvalue and lam - max(sync line, dump line) (a valid upper bound never makes it
negative beyond solver accuracy).  --bisect k adds k bisection steps on each side of p_c for the largest p
at which the bound meets the dump line (to 1e-8) and the smallest p from which it meets the sync line.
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

from coloring_game_block_sdp import BlockSDP  # noqa: E402

KEYS = ("status", "lam", "r_prim", "r_dual", "identity_residual_inf", "min_block_eig", "sync", "dump", "margin_over_max_lower", "iterations")


def point(B: BlockSDP, p: Fraction) -> dict:
    r = B.solve(p)
    out = {"p": str(p), "p_float": float(p)}
    out.update({k: r[k] for k in KEYS})
    out["settings"] = r["settings"]
    out["tries"] = r["tries"]
    out["formulation"] = r.get("formulation", "orbit variables")
    out["lam_minus_sync"] = r["lam"] - r["sync"]
    out["lam_minus_dump"] = r["lam"] - r["dump"]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--level", default="2")
    ap.add_argument("--p", nargs="*", default=[])
    ap.add_argument("--bisect", type=int, default=0)
    ap.add_argument("--tol", type=float, default=1e-8)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    n, m = args.n, args.m
    B = BlockSDP(n, m, args.level)
    path = Path(args.out)
    rec = json.loads(path.read_text()) if path.exists() else {"n": n, "m": m, "level": args.level, "points": []}
    rec["solver"] = "Clarabel (interior point) on the block-diagonal problem, tolerances 1e-10"
    rec["blocks"] = sorted([b["W"].shape[1] for b in B.blocks], reverse=True)
    rec["block_count"] = len(B.blocks)
    rec["canonical_basis_size"] = len(B.S.C)
    rec["orbit_parameters"] = B.S.n_orbits
    rec["orbit_variables"] = B.nO

    def add(pt):
        rec["points"] = [q for q in rec["points"] if q["p"] != pt["p"]] + [pt]
        rec["points"].sort(key=lambda q: q["p_float"])
        path.write_text(json.dumps(rec, indent=1) + "\n")
        print(json.dumps({k: pt[k] for k in ("p", "status", "lam", "margin_over_max_lower", "lam_minus_sync", "lam_minus_dump")}), flush=True)

    for s in args.p:
        add(point(B, Fraction(s)))
    if args.bisect:
        pc = Fraction(n * (n - m), n * (n - m) + m * (n - 1) * (n - m + 2))
        lo, hi = Fraction(0), pc
        steps = []
        for _ in range(args.bisect):
            mid = (lo + hi) / 2
            pt = point(B, mid)
            steps.append({"side": "dump", "p": str(mid), "lam_minus_dump": pt["lam_minus_dump"], "status": pt["status"], "tries": pt["tries"]})
            if pt["lam_minus_dump"] < args.tol:
                lo = mid
            else:
                hi = mid
        rec["dump_bracket"] = [str(lo), str(hi)]
        lo2, hi2 = pc, Fraction(1, 2)
        for _ in range(args.bisect):
            mid = (lo2 + hi2) / 2
            pt = point(B, mid)
            steps.append({"side": "sync", "p": str(mid), "lam_minus_sync": pt["lam_minus_sync"], "status": pt["status"], "tries": pt["tries"]})
            if pt["lam_minus_sync"] < args.tol:
                hi2 = mid
            else:
                lo2 = mid
        rec["sync_bracket"] = [str(lo2), str(hi2)]
        rec["bisection"] = steps
        rec["bisection_tolerance"] = args.tol
        path.write_text(json.dumps(rec, indent=1) + "\n")
        print("dump bracket", float(lo), float(hi), "sync bracket", float(lo2), float(hi2), flush=True)


if __name__ == "__main__":
    main()
