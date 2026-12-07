"""Exact identification of classes 5 and 3 of Table 2 (arXiv:2611.37893v1) with published inequalities.

Inequalities (transcribed in data/oqp1_exact/literature_class5.json with pinned sources):
  * S. Pironio, arXiv:1402.6914v2 (J. Phys. A 47, 424020 (2014)), Eq. (3) of the arXiv PDF, scenario
    [(2 3),(2 2 2)]: Alice's setting 1 binary, setting 2 ternary; Bob three binary settings; outcomes 1,2,3.
  * N. Brunner, S. Pironio, A. Acin, N. Gisin, A. A. Methot, V. Scarani, arXiv:0802.0760v2
    (Phys. Rev. Lett. 100, 210503 (2008)), Eq. (5) of the arXiv PDF: x = 0 binary, x = 1 ternary,
    outcomes from 0.  As printed the constant is +1 with "local bound E <= 0"; this script evaluates
    the printed expression and the variant with constant -1 on all deterministic strategies.

For each inequality the script searches all maps phi from deterministic strategies of (2,5,3,2) to
those of the published scenario of the form: Alice's second setting (class 5 uses it only through
c_0) goes to the published binary setting, with outcome 0 sent to one binary outcome and outcomes 1,
2 merged into the other (an output lifting); Alice's first setting goes to the published ternary
setting through a bijection of outcomes; Bob's settings 1..3 go to the published ones through a
permutation and an outcome bijection per setting.  A map is accepted when F5(s) = G(phi(s)) for all
3^2 * 2^5 deterministic strategies s, where G >= 0 is the published inequality written with local
minimum 0.  Exact integer arithmetic only.

Writes data/oqp1_exact/literature_identification.json.
"""

from __future__ import annotations

import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.oqp1_facets import deterministic_strategies, functional_from_row  # noqa: E402

DATA = ROOT / "data" / "oqp1_exact"


def eval_terms(terms, const, alpha, beta):
    """Value of sum(coef * term) + const on a deterministic strategy (alpha[x], beta[y], published labels)."""
    tot = Fraction(const)
    for t in terms:
        kind, coef = t["kind"], Fraction(t["coef"])
        if kind == "PA":
            tot += coef * (alpha[t["x"]] == t["a"])
        elif kind == "PB":
            tot += coef * (beta[t["y"]] == t["b"])
        else:
            tot += coef * (alpha[t["x"]] == t["a"] and beta[t["y"]] == t["b"])
    return tot


def published_strategies(spec):
    xs, ys = spec["alice_outcomes"], spec["bob_outcomes"]
    for alpha in itertools.product(*[xs[x] for x in sorted(xs)]):
        for beta in itertools.product(*[ys[y] for y in sorted(ys)]):
            yield dict(zip(sorted(xs), alpha)), dict(zip(sorted(ys), beta))


def analyse(spec, F5):
    xs, ys = spec["alice_outcomes"], spec["bob_outcomes"]
    xbin = spec["binary_alice_setting"]
    xter = spec["ternary_alice_setting"]
    bob_settings = sorted(ys)
    out = {"constant_variants": {}}
    for name, const in spec["constants"].items():
        vals = [eval_terms(spec["terms"], const, a, b) for a, b in published_strategies(spec)]
        out["constant_variants"][name] = {"constant": str(const), "max_over_deterministic": str(max(vals)), "min_over_deterministic": str(min(vals))}
    # G >= 0 with local minimum 0
    sign = spec["direction"]  # +1: published form is "expr >= 0"; -1: published "expr <= 0"
    const = Fraction(spec["constants"][spec["valid_constant"]])
    matches = []
    for zero_to in xs[xbin]:
        other = [o for o in xs[xbin] if o != zero_to][0]
        for perm in itertools.permutations(xs[xter]):
            for sigma in itertools.permutations(bob_settings):
                for flips in itertools.product((0, 1), repeat=len(bob_settings)):
                    ok = True
                    for alpha, beta in deterministic_strategies(5):
                        pa = {xbin: zero_to if alpha[1] == 0 else other, xter: perm[alpha[0]]}
                        pb = {}
                        for k, y in enumerate(sigma):
                            outs = ys[y]
                            pb[y] = outs[beta[k] ^ flips[k]]
                        g = sign * eval_terms(spec["terms"], const, pa, pb)
                        if g != F5.det_value(alpha, beta):
                            ok = False
                            break
                    if ok:
                        matches.append(
                            {
                                "alice_second_setting_outcome0_to": zero_to,
                                "alice_second_setting_outcomes12_to": other,
                                "alice_first_setting_outcomes_0_1_2_to": list(perm),
                                "bob_settings_1_2_3_to": list(sigma),
                                "bob_outcome_flips": list(flips),
                            }
                        )
    out["n_maps_searched"] = 2 * 6 * 6 * 8
    out["n_maps_with_identity_on_all_288_deterministic_strategies"] = len(matches)
    out["first_map"] = matches[0] if matches else None
    out["requires_output_lifting"] = True
    out["identified"] = bool(matches)
    return out


def main() -> None:
    lit = json.loads((DATA / "literature_class5.json").read_text())
    table = json.loads((ROOT / "data" / "oqp1_facets" / "table2_facets.json").read_text())
    row = next(r for r in table["classes"] if r["class"] == 5)
    F5 = functional_from_row(row["g_tex"], row["ells_tex"])
    res = {}
    for key, spec in lit["inequalities"].items():
        res[key] = analyse(spec, F5)
        print(key, json.dumps({k: v for k, v in res[key].items() if k != "first_map"}), flush=True)
    # class 3: the other output lifting of the same published inequality
    row3 = next(r for r in table["classes"] if r["class"] == 3)
    F3 = functional_from_row(row3["g_tex"], row3["ells_tex"])
    res["class3_as_pironio2014_eq3"] = analyse(lit["inequalities"]["pironio2014_eq3"], F3)
    print("class3", json.dumps({k: v for k, v in res["class3_as_pironio2014_eq3"].items() if k != "first_map"}), flush=True)
    (DATA / "literature_identification.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
