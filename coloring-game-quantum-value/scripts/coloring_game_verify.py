"""Exact re-verification of every committed claim for the K_n colouring game (no solver, no floats).

    uv run python scripts/coloring_game_verify.py            # writes data/coloring_game/verification.json

Checks, for every (n, m) with committed data:
  * the Section 4.1 strategy (built exactly over Q(zeta_N), N = lcm(n, m)): PVMs, behaviour, xi and mu',
    hence its value as an exact affine function of p;
  * the dumping strategy of Section 4.5 (deterministic): xi = m - 2, mu' = 0;
  * the classical optimum by exhaustive enumeration of deterministic strategy pairs against the closed form
    of trureturing PR #33142 on the grid p = k/200, 0 < p < 2/(m+2);
  * every certificate in data/coloring_game/certificates/: basis, orbit expansion of the Gram matrix,
    the identity lam - W = SOS and PSD by exact LDL^T;
  * phase 2: every block certificate (blockcert_*.json) with ``verify_block_certificate`` (identity of
    canonical expansions, invariance of the orbit labelling, one exact LDL^T per irreducible block and the
    count sum dim(rho) * size(rho) = |C|), and for a tight one that lam equals the exact value of each
    named strategy family at p; every m = 2 certificate (m2cert_*.json) with ``verify_certificate``;
    the m = 2 strategies (the Section 4.1 strategy with m = 2 and the dumping strategy) for n = 3 to 8.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.coloring_game import (  # noqa: E402
    affine_value,
    certificate_from_json,
    classical_points,
    classical_value,
    fourier_strategy,
    npa_basis,
    strategy_behaviour,
    synchronous_quantum_value,
    trureturing_classical_formula,
    verify_certificate,
    verify_certificate_file,
    xi_mu,
)
from qc_lab.coloring_game_blocks import verify_block_certificate  # noqa: E402

DATA = ROOT / "data" / "coloring_game"


def dump_xi_mu(n: int, m: int) -> tuple[int, int]:
    fa = [x if x < m - 2 else m - 2 for x in range(n)]
    fb = [y if y < m - 2 else m - 1 for y in range(n)]
    xi = sum(1 for x in range(n) if fa[x] == fb[x])
    mu = sum(1 for x in range(n) for y in range(n) if x != y and fa[x] == fb[y])
    return xi, mu


def verify_all(pairs=None, log=print) -> dict:
    certs = sorted((DATA / "certificates").glob("cert_*.json"))
    present = {(json.loads(c.read_text())["n"], json.loads(c.read_text())["m"]) for c in certs}
    for f in DATA.glob("npa_scan_n*_m*.json"):
        d = json.loads(f.read_text())
        if d.get("level", "1+AB") == "1+AB":
            present.add((d["n"], d["m"]))
    present = sorted(present)
    pairs = pairs or present
    out = {"pairs": [], "certificates": []}
    for n, m in pairs:
        t = time.time()
        psi, A, B = fourier_strategy(n, m)
        beh, _ = strategy_behaviour(psi, A, B)
        xi, mu = xi_mu(n, m, beh)
        dx, dm = dump_xi_mu(n, m)
        pts = classical_points(n, m)
        grid = [Fraction(k, 200) for k in range(1, 200) if Fraction(k, 200) < Fraction(2, m + 2)]
        mism = [str(p) for p in grid if classical_value(n, m, p, pts) != trureturing_classical_formula(n, m, p)]
        rec = {
            "n": n,
            "m": m,
            "fourier_strategy": {
                "local_dimension": m,
                "field": f"Q(zeta_{n * m // math.gcd(n, m)})",
                "xi": str(xi.rational()),
                "mu_off": str(mu.rational()),
            },
            "dump_strategy": {"xi": dx, "mu_off": dm},
            "classical": {"grid_points": len(grid), "deterministic_xi_mu_points": len(pts), "mismatches": mism},
            "seconds": round(time.time() - t, 1),
        }
        out["pairs"].append(rec)
        log(f"(n,m)=({n},{m}): Fourier xi={xi.rational()} mu'={mu.rational()}; dump xi={dx} mu'={dm}; classical grid {len(grid)} points, {len(mism)} mismatches")
    for c in certs:
        t = time.time()
        cert = json.loads(c.read_text())
        if (cert["n"], cert["m"]) not in pairs:
            continue
        res = verify_certificate_file(cert)
        res["file"] = c.name
        res["kind"] = cert["kind"]
        res["seconds"] = round(time.time() - t, 1)
        out["certificates"].append(res)
        log(f"{c.name}: {res['ok']} {res['message']} ({res['seconds']}s)")
    out["block_certificates"] = []
    for c in sorted((DATA / "certificates").glob("blockcert_*.json")):
        t = time.time()
        cert = json.loads(c.read_text())
        res = verify_block_certificate(cert)
        res["file"] = c.name
        res["kind"] = cert["kind"]
        res["tight_strategies"] = cert.get("tight_strategies", [])
        p, lam = Fraction(cert["p"]), Fraction(cert["lam"])
        n, m = cert["n"], cert["m"]
        values = {"sync": synchronous_quantum_value(n, m, p), "dump": affine_value(n, m, m - 2, 0, p),
                  "hadamard_inputs": synchronous_quantum_value(n, m, p)}
        if cert["kind"] == "tight":
            fam = [f for f in res["tight_strategies"] if f in values]
            res["lam_equals_strategy_values"] = bool(fam) and all(lam == values[f] for f in fam)
            res["ok"] = res["ok"] and res["lam_equals_strategy_values"]
        res["nonzero_orbit_parameters"] = sum(1 for v in cert["orbit_parameters"] if Fraction(v) != 0)
        res["seconds"] = round(time.time() - t, 1)
        out["block_certificates"].append(res)
        log(f"{c.name}: {res['ok']} {res['message']} ({res['seconds']}s)")
    out["m2_certificates"] = []
    for c in sorted((DATA / "certificates").glob("m2cert_*.json")):
        cert = json.loads(c.read_text())
        n = cert["n"]
        basis, G = certificate_from_json(cert)
        ok_basis = cert["m"] == 2 and basis == npa_basis(n, 2, cert["level"])
        ok, msg = verify_certificate(n, 2, cert["p"], cert["lam"], basis, G)
        pc = Fraction(n - 2, 3 * n - 4)
        rec = {"file": c.name, "n": n, "p": cert["p"], "lam": cert["lam"], "level": cert["level"], "size": len(basis),
               "ok": ok and ok_basis and Fraction(cert["p"]) == pc and Fraction(cert["lam"]) == 1 - pc, "message": msg,
               "gram_rank": int(msg.split("rank ")[1].split(" ")[0]) if ok else None}
        out["m2_certificates"].append(rec)
        log(f"{c.name}: {rec['ok']} {msg}")
    out["m2_strategies"] = []
    for n in range(3, 9):
        psi, A, B = fourier_strategy(n, 2)
        beh, _ = strategy_behaviour(psi, A, B)
        xi, mu = xi_mu(n, 2, beh)
        out["m2_strategies"].append({"n": n, "fourier_field": f"Q(zeta_{n * 2 // math.gcd(n, 2)})", "fourier_xi": str(xi.rational()),
                                     "fourier_mu_off": str(mu.rational()), "dump_xi_mu": list(dump_xi_mu(n, 2))})
    out["hadamard_input_strategies"] = verify_hadamard_inputs()
    log(f"Hadamard-row synchronous strategies (4,3): {len(out['hadamard_input_strategies'])} checked, all with the synchronous value: "
        f"{all(r['ok'] for r in out['hadamard_input_strategies'])}")
    out["exact_strategies"] = verify_trine_dump()
    for r in out["exact_strategies"]:
        log(f"trine-dumping strategy (5,4), k = {r['k']}: xi = {r['xi']}, mu' = {r['mu_off']}, value at p_c = {r['value_at_crossing']}, "
            f"beats the sync line for p < {r['beats_sync_line_below']}, the dump line for p > {r['beats_dump_line_above']}")
    out["all_ok"] = (all(r["ok"] for r in out["certificates"]) and all(not r["classical"]["mismatches"] for r in out["pairs"])
                     and all(r["ok"] for r in out["block_certificates"]) and all(r["ok"] for r in out["m2_certificates"])
                     and all(r["ok"] for r in out["exact_strategies"]) and all(r["ok"] for r in out["hadamard_input_strategies"]))
    return out


TRINE_K = ("11/14", "7/9", "46/55")


def verify_hadamard_inputs() -> list[dict]:
    """The n = 4 synchronous strategies from m = 3 rows of H(e) used as a kernel family by the level-2+AAB
    certificate for (4, 3): PVMs over Q(zeta_12) and the synchronous value (xi = 4, mu' = 4/3), for every
    sample point e and every choice of rows."""
    from qc_lab.coloring_game_strategies import HADAMARD_POINTS, hadamard_input_strategies

    out = []
    strategies = hadamard_input_strategies(4, 3)
    for idx, (psi, A, B) in enumerate(strategies):
        beh, _ = strategy_behaviour(psi, A, B)
        xi, mu = xi_mu(4, 3, beh)
        e = HADAMARD_POINTS[idx // 4]
        out.append({"e": f"({e[0]} + {e[1]} i)/{e[2]}", "rows_choice": idx % 4, "xi": str(xi.rational()), "mu_off": str(mu.rational()),
                    "ok": (xi.rational(), mu.rational()) == (Fraction(4), Fraction(4, 3))})
    return out


def verify_trine_dump() -> list[dict]:
    """Exact check of the trine-dumping strategies of qc_lab.coloring_game_strategies for (5, 4): PVMs over
    Q(zeta_12), behaviour, (xi, mu'), the closed form, and the p-intervals where the (affine) value exceeds the
    sync line and the dump line."""
    from qc_lab.coloring_game import win_probability
    from qc_lab.coloring_game_strategies import ellipse_point, trine_dump_strategy_5_4, trine_dump_xi_mu

    n, m = 5, 4
    pc = Fraction(5, 53)
    out = []
    for ks in TRINE_K:
        k = Fraction(ks)
        a, b = ellipse_point(k)
        psi, A, B = trine_dump_strategy_5_4(a, b)
        beh, checks = strategy_behaviour(psi, A, B)
        xi, mu = xi_mu(n, m, beh)
        xi, mu = xi.rational(), mu.rational()
        val = win_probability(n, m, pc, beh).rational()
        # value(p) - sync(p) and value(p) - dump(p) are affine in p: zeros from two evaluations
        d_sync = lambda p: affine_value(n, m, xi, mu, p) - synchronous_quantum_value(n, m, p)  # noqa: E731
        d_dump = lambda p: affine_value(n, m, xi, mu, p) - affine_value(n, m, m - 2, 0, p)  # noqa: E731
        z_sync = d_sync(Fraction(0)) / (d_sync(Fraction(0)) - d_sync(Fraction(1)))
        z_dump = d_dump(Fraction(0)) / (d_dump(Fraction(0)) - d_dump(Fraction(1)))
        rec = {"k": ks, "a": str(a), "b": str(b), "local_dimension": 3, "field": "Q(sqrt 3), represented in Q(zeta_12)", "pvm": True,
               "norm_sq": str(checks["norm_sq"].rational()), "xi": str(xi), "mu_off": str(mu), "closed_form_matches": (xi, mu) == trine_dump_xi_mu(a, b),
               "value_at_crossing": str(val), "max_lines_at_crossing": str(max(synchronous_quantum_value(n, m, pc), affine_value(n, m, m - 2, 0, pc))),
               "beats_sync_line_below": str(z_sync), "beats_dump_line_above": str(z_dump),
               "sync_difference_at_0_positive": d_sync(Fraction(0)) > 0, "dump_difference_at_1_positive": d_dump(Fraction(1)) > 0}
        rec["ok"] = (rec["closed_form_matches"] and val == affine_value(n, m, xi, mu, pc) and rec["sync_difference_at_0_positive"]
                     and rec["dump_difference_at_1_positive"] and val > Fraction(rec["max_lines_at_crossing"]))
        out.append(rec)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(DATA / "verification.json"))
    args = ap.parse_args()
    res = verify_all()
    for r in res["certificates"] + res["block_certificates"]:
        r.pop("seconds", None)
    for r in res["pairs"]:
        r.pop("seconds", None)
    Path(args.out).write_text(json.dumps(res, indent=1) + "\n")
    print(f"all_ok={res['all_ok']}; wrote {Path(args.out).relative_to(ROOT)}")
    if not res["all_ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
