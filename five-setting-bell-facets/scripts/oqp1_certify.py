"""Exact verification of every T1 / T2 claim from committed data (no floating point, no solver).

T1, for each nontrivial class k of Table 2 (arXiv:2611.37893v1):
  * achievable side: the committed strategy data/oqp1_facets/strategies/class{k}.json (state vector
    and projectors with rational entries) is checked to consist of orthogonal projectors summing to
    the identity, its behaviour p is computed exactly, checked to be nonsignalling, and F(p) is
    computed exactly; F(p) is an upper bound on the quantum minimum of F;
  * bound side: the committed certificate data/oqp1_facets/certificates/class{k}.json
    (F - lam = sum_{uv} G_uv u^dagger v with G >= 0) is checked exactly; lam is a lower bound on
    F over all quantum behaviours (any dimension, projective realisations, hence all POVMs).
T2: the committed construction data/oqp1_facets/t2_construction.json is checked exactly: the
  behaviour is a convex combination of a committed exact quantum behaviour and deterministic
  strategies, it violates a valid inequality, and every restriction to four of Bob's settings is
  an explicit convex combination of deterministic strategies.

Writes data/oqp1_facets/t1_results.json and data/oqp1_facets/t2_results.json.
"""

from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.oqp1_facets import (  # noqa: E402
    behaviour_from_strategy,
    check_deterministic_decomposition,
    deterministic_behaviour,
    facet_report,
    functional_from_row,
    is_nonsignalling,
    restrict_behaviour,
    verify_gram_certificate,
)

DATA = ROOT / "data" / "oqp1_facets"


def F_(s: str) -> Fraction:
    return Fraction(s)


def fmt(q: Fraction) -> str:
    return f"{q.numerator}/{q.denominator}"


def dec(q: Fraction, digits: int = 12) -> str:
    """Decimal string of q rounded *toward the side stated* is not needed here: plain rounding."""
    sign = "-" if q < 0 else ""
    q = abs(q)
    scaled = q * 10**digits
    n = scaled.numerator // scaled.denominator
    if scaled - n >= Fraction(1, 2):
        n += 1
    s = str(n).rjust(digits + 1, "0")
    return f"{sign}{s[:-digits]}.{s[-digits:]}"


def load_strategy(path: Path):
    d = json.loads(path.read_text())
    s = d["strategy"]
    psi = [F_(v) for v in s["psi"]]
    alice = [[[[F_(e) for e in row] for row in P] for P in meas] for meas in s["alice"]]
    bob = [[[[F_(e) for e in row] for row in P] for P in meas] for meas in s["bob"]]
    return d, psi, alice, bob


def pad_bob(p, n_bob=5):
    """Lift a behaviour on the first m Bob settings to 5 settings (unused settings: outcome 0)."""
    m = len(p[0])
    out = []
    for x in range(2):
        row = list(p[x])
        marg = [sum(p[x][0][a][b] for b in range(2)) for a in range(3)]
        for _ in range(m, n_bob):
            row.append([[marg[a], Fraction(0)] for a in range(3)])
        out.append(row)
    return out


def load_certificate(path: Path):
    d = json.loads(path.read_text())
    basis = [(tuple(tuple(l) for l in w[0]), tuple(w[1])) for w in d["basis"]]
    n = len(basis)
    G = [[Fraction(0)] * n for _ in range(n)]
    for i, row in enumerate(d["gram_upper"]):
        for k, s in enumerate(row):
            j = i + k
            G[i][j] = F_(s)
            G[j][i] = G[i][j]
    return d, basis, G, F_(d["lam"])


def t1() -> dict:
    table = json.loads((DATA / "table2_facets.json").read_text())
    rows = {r["class"]: r for r in table["classes"]}
    out = []
    for k in range(2, 11):
        F = functional_from_row(rows[k]["g_tex"], rows[k]["ells_tex"])
        rec = {"class": k, "m": rows[k]["m"]}
        sp = DATA / "strategies" / f"class{k}.json"
        if sp.exists():
            t0 = time.time()
            meta, psi, alice, bob = load_strategy(sp)
            p, checks = behaviour_from_strategy(psi, alice, bob)
            p5 = pad_bob(p)
            val = F.value(p5)
            rec["achievable"] = {
                "dims": checks["dims"],
                "projective_and_complete": checks["projective_and_complete"],
                "nonsignalling": is_nonsignalling(p5),
                "value": fmt(val),
                "value_decimal": dec(val),
                "violation": val < 0,
            }
        cp = DATA / "certificates" / f"class{k}.json"
        if cp.exists():
            t0 = time.time()
            meta, basis, G, lam = load_certificate(cp)
            ok, msg = verify_gram_certificate(F, basis, G, lam)
            rec["bound"] = {
                "level": meta["level"],
                "basis_size": len(basis),
                "largest_psd_block": len(basis),
                "certified": ok,
                "message": msg,
                "lam": fmt(lam),
                "lam_decimal": dec(lam),
            }
        if "achievable" in rec and "bound" in rec and rec["bound"]["certified"]:
            val = F_(rec["achievable"]["value"])
            gap = val - lam
            rec["gap"] = fmt(gap)
            rec["gap_decimal"] = dec(gap, 12)
            rec["consistent"] = gap >= 0
            # Exact enclosure tests (no closed-form claim): lam < s < val for s = 1 - sqrt(2) and
            # s = (1 - sqrt(2))/2, decided by comparing squares of positive rationals.
            rec["interval_contains_1_minus_sqrt2"] = (1 - lam) > 0 and (1 - val) > 0 and (1 - lam) ** 2 > 2 > (1 - val) ** 2
            rec["achievable_below_1_minus_sqrt2"] = (1 - val) > 0 and (1 - val) ** 2 > 2
            rec["interval_contains_half_1_minus_sqrt2"] = (
                (1 - 2 * lam) > 0 and (1 - 2 * val) > 0 and (1 - 2 * lam) ** 2 > 2 > (1 - 2 * val) ** 2
            )
        out.append(rec)
        print(json.dumps(rec), flush=True)
    return {"classes": out}


def t2() -> dict | None:
    path = DATA / "t2_construction.json"
    if not path.exists():
        return None
    d = json.loads(path.read_text())
    table = json.loads((DATA / "table2_facets.json").read_text())
    rows = {r["class"]: r for r in table["classes"]}
    k = d["facet_class"]
    F = functional_from_row(rows[k]["g_tex"], rows[k]["ells_tex"])
    rep = facet_report(F, 5)
    # quantum part
    meta, psi, alice, bob = load_strategy(DATA / d["quantum_strategy_file"])
    q, checks = behaviour_from_strategy(psi, alice, bob)
    # local part: uniform mixture of the listed deterministic strategies
    local = [(tuple(a), tuple(b)) for a, b in d["local_part"]["strategies"]]
    wl = F_(d["local_part"]["weight_each"])
    t = F_(d["t"])
    p = [[[[Fraction(0)] * 2 for _ in range(3)] for _ in range(5)] for _ in range(2)]
    for alpha, beta in local:
        db = deterministic_behaviour(alpha, beta)
        for x in range(2):
            for y in range(5):
                for a in range(3):
                    for b in range(2):
                        p[x][y][a][b] += (1 - t) * wl * db[x][y][a][b]
    for x in range(2):
        for y in range(5):
            for a in range(3):
                for b in range(2):
                    p[x][y][a][b] += t * q[x][y][a][b]
    res = {
        "facet_class": k,
        "facet_valid_and_tight": rep["is_facet"],
        "quantum_strategy_projective": checks["projective_and_complete"],
        "quantum_dims": checks["dims"],
        "local_part_weights_sum_to_one": wl * len(local) == 1,
        "local_part_saturating": all(F.det_value(a, b) == 0 for a, b in local),
        "n_local_strategies": len(local),
        "t": fmt(t),
        "t_in_open_unit_interval": 0 < t < 1,
        "behaviour_nonsignalling": is_nonsignalling(p),
        "F_quantum_part": fmt(F.value(q)),
        "F_value": fmt(F.value(p)),
        "F_value_decimal": dec(F.value(p), 15),
        "nonlocal": F.value(p) < 0,
        "restrictions": [],
    }
    all_local = True
    for entry in d["restrictions"]:
        S = tuple(entry["settings"])
        weights = [(tuple(a), tuple(b), F_(w)) for a, b, w in entry["decomposition"]]
        ok, msg = check_deterministic_decomposition(restrict_behaviour(p, S), weights)
        all_local &= ok
        res["restrictions"].append(
            {
                "bob_settings_1based": [s + 1 for s in S],
                "local": ok,
                "message": msg,
                "n_deterministic_terms": len(weights),
                "min_weight": fmt(min(w for _, _, w in weights)),
            }
        )
    res["all_five_restrictions_local"] = all_local and len(res["restrictions"]) == 5
    res["sets_of_four"] = sorted(tuple(r["bob_settings_1based"]) for r in res["restrictions"]) == [
        (1, 2, 3, 4),
        (1, 2, 3, 5),
        (1, 2, 4, 5),
        (1, 3, 4, 5),
        (2, 3, 4, 5),
    ]
    res["t2_proved"] = bool(
        res["facet_valid_and_tight"]
        and res["quantum_strategy_projective"]
        and res["local_part_weights_sum_to_one"]
        and res["t_in_open_unit_interval"]
        and res["behaviour_nonsignalling"]
        and res["nonlocal"]
        and res["all_five_restrictions_local"]
        and res["sets_of_four"]
    )
    print(json.dumps({k2: v for k2, v in res.items() if k2 != "restrictions"}), flush=True)
    return res


def main() -> None:
    args = sys.argv[1:]
    out_dir = DATA
    if "--out-dir" in args:
        i = args.index("--out-dir")
        out_dir = Path(args[i + 1])
        args = args[:i] + args[i + 2 :]
    which = args or ["t1", "t2"]
    if "t1" in which:
        r1 = t1()
        (out_dir / "t1_results.json").write_text(json.dumps(r1, indent=1) + "\n")
    if "t2" in which:
        r2 = t2()
        if r2 is not None:
            (out_dir / "t2_results.json").write_text(json.dumps(r2, indent=1) + "\n")


if __name__ == "__main__":
    main()
