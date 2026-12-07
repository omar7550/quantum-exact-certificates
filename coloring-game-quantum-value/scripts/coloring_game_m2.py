"""m = 2 (an XOR game): exact sum-of-squares certificates from the closed-form decomposition (no solver).

    uv run python scripts/coloring_game_m2.py            # writes data/coloring_game/m2_certificates.json

With observables X_x = 2 A_x^0 - 1, Y_y = 2 B_y^0 - 1 (X_x^2 = Y_y^2 = 1, [X_x, Y_y] = 0) the winning
probability is W = 1/2 + (1/2) sum_{x,y} M_xy X_x Y_y with M = alpha I - beta J, beta = (1-p)/(n(n-1)),
alpha = p/n + beta.  Write c = (alpha - n beta)/n, P = I - J/n, S_X = sum_x X_x, S_Y = sum_y Y_y and
D = sum_z (sum_x P_zx (X_x - Y_x))^2.  The decomposition used (a written proof for every n; checked here
exactly in the canonical expansion for the n and p listed in the output):

  sync side, alpha/n >= |c|:  nalpha - sum M XY = (alpha/2) D + ((alpha/n - |c|)/2)(S_X^2 + S_Y^2) + (|c|/2)(S_X - s S_Y)^2
  dump side, |c| >= alpha/n:  n^2|c| - sum M XY = (alpha/2) D + ((|c| - alpha/n)/2) (R_X + R_Y) + (|c|/2)(S_X - s S_Y)^2

with s = sign(c) (s = 1 for c = 0) and R_X = sum_{x<y} (X_x - X_y)^2 = n^2 - S_X^2 (the last identity holds
without commutation between Alice's observables).  Hence the value is 1/2 + (n/2) max(alpha, |alpha - n beta|)
= max(1 - p, (1 + p)/2 + (1 - p)/(2(n - 1))) once both are attained: the dumping strategy (Alice always 0,
Bob always 1) gives 1 - p for p <= 1/2, the Section 4.1 strategy with m = 2 gives the second expression.
"""

from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.coloring_game import (  # noqa: E402
    ONE,
    affine_value,
    fourier_strategy,
    game_polynomial,
    npa_basis,
    poly_add,
    poly_mul,
    strategy_behaviour,
    synchronous_quantum_value,
    verify_certificate,
    win_probability,
    xi_mu,
)

DATA = ROOT / "data" / "coloring_game"


def lin(n, coeffs_a, coeffs_b, const):
    """Linear form const + sum_x a_x A_x^0 + sum_y b_y B_y^0 as a canonical polynomial (m = 2)."""
    out = {ONE: Fraction(const)} if const else {}
    for x, v in enumerate(coeffs_a):
        if v:
            out[(((x, 0),), ())] = Fraction(v)
    for y, v in enumerate(coeffs_b):
        if v:
            out[((), ((y, 0),))] = Fraction(v)
    return out


def X_(n, x):
    return lin(n, [2 if i == x else 0 for i in range(n)], [0] * n, -1)


def Y_(n, y):
    return lin(n, [0] * n, [2 if i == y else 0 for i in range(n)], -1)


def square(f):
    return poly_mul(f, f)


def decomposition(n: int, p: Fraction):
    """Squares (weight, linear form) with lam - W = sum weight * form^2, and lam."""
    p = Fraction(p)
    beta = (1 - p) / (n * (n - 1))
    alpha = p / n + beta
    c = (alpha - n * beta) / n
    s = 1 if c >= 0 else -1
    terms = []
    # (alpha/2) D, D = sum_z L_z^2, L_z = sum_x P_zx (X_x - Y_x) = sum_x P_zx (2A_x - 2B_x)
    for z in range(n):
        P = [Fraction(1 if x == z else 0) - Fraction(1, n) for x in range(n)]
        terms.append((alpha / 2, lin(n, [2 * v for v in P], [-2 * v for v in P], 0)))
    SX = lin(n, [2] * n, [0] * n, -n)
    SY = lin(n, [0] * n, [2] * n, -n)
    SXmsSY = lin(n, [2] * n, [-2 * s] * n, -n + s * n)
    terms.append((abs(c) / 2, SXmsSY))
    if alpha / n >= abs(c):
        lam_half = n * alpha
        terms.append(((alpha / n - abs(c)) / 2, SX))
        terms.append(((alpha / n - abs(c)) / 2, SY))
    else:
        lam_half = n * n * abs(c)
        for x in range(n):
            for y in range(x + 1, n):
                terms.append(((abs(c) - alpha / n) / 2, poly_add(X_(n, x), X_(n, y), -1)))
                terms.append(((abs(c) - alpha / n) / 2, poly_add(Y_(n, x), Y_(n, y), -1)))
    # lam - W = (1/2)(n alpha or n^2|c| - sum M XY) = (1/2) sum weight * form^2
    lam = Fraction(1, 2) + lam_half / 2
    terms = [(w / 2, f) for w, f in terms if w != 0]
    return lam, terms


def closed_form(n: int, p: Fraction) -> Fraction:
    p = Fraction(p)
    return max(1 - p, (1 + p) / 2 + (1 - p) / (2 * (n - 1)))


def check_identity(n: int, p: Fraction) -> dict:
    """Exact check of lam - W = sum weight * form^2 in the canonical expansion, and of lam = closed form."""
    lam, terms = decomposition(n, p)
    tot: dict = {}
    for w, f in terms:
        tot = poly_add(tot, square(f), w)
    target = poly_add({ONE: lam}, game_polynomial(n, 2, Fraction(p)), -1)
    diff = poly_add(tot, target, -1)
    return {"n": n, "p": str(p), "lam": str(lam), "identity_exact": not diff, "lam_equals_closed_form": lam == closed_form(n, p),
            "nonnegative_weights": all(w >= 0 for w, _ in terms), "squares": len(terms)}


def gram_certificate(n: int, p: Fraction) -> dict:
    """Level-1 Gram matrix G = sum weight * v v^T in the canonical basis (1, A_x^0, B_y^0)."""
    lam, terms = decomposition(n, p)
    basis = npa_basis(n, 2, "1")
    idx = {b: i for i, b in enumerate(basis)}
    G = [[Fraction(0)] * len(basis) for _ in basis]
    for w, f in terms:
        v = [Fraction(0)] * len(basis)
        for k, c in f.items():
            v[idx[k]] = c
        for i in range(len(basis)):
            if v[i]:
                for j in range(len(basis)):
                    if v[j]:
                        G[i][j] += w * v[i] * v[j]
    ok, msg = verify_certificate(n, 2, p, lam, basis, G)
    return {"n": n, "m": 2, "p": str(p), "lam": str(lam), "level": "1", "basis": [[list(map(list, u[0])), list(map(list, u[1]))] for u in basis],
            "gram_upper": [[str(G[i][j]) for j in range(i, len(basis))] for i in range(len(basis))], "verified": ok, "message": msg}


def main():
    out = {"m": 2, "statement": "value = max(1 - p, (1 + p)/2 + (1 - p)/(2(n - 1))) for every p in [0, 1]", "crossing": "(n - 2)/(3n - 4)",
           "identity_checks": [], "certificates_at_crossing": [], "strategies": []}
    out["affine_pieces"] = ("for fixed n both sides of each decomposition are affine in p on each of [0, p_c], [p_c, 1/2], [1/2, 1] "
                            "(the forms do not depend on p and the weights are affine there), so the exact checks at the endpoints of "
                            "the pieces (and at p = 1/7, 5/6) give the identity and the signs of the weights on the whole of [0, 1]")
    out["n_checked"] = list(range(3, 13))
    for n in out["n_checked"]:
        pc = Fraction(n - 2, 3 * n - 4)
        assert 1 - pc == (1 + pc) / 2 + (1 - pc) / (2 * (n - 1))
        for p in sorted({Fraction(0), Fraction(1, 7), pc, Fraction(1, 2), Fraction(5, 6), Fraction(1)}):
            out["identity_checks"].append(check_identity(n, p))
    for n in out["n_checked"]:
        pc = Fraction(n - 2, 3 * n - 4)
        if n <= 8:
            cert = gram_certificate(n, pc)
            out["certificates_at_crossing"].append({k: cert[k] for k in ("n", "p", "lam", "verified", "message")})
            (DATA / "certificates").mkdir(parents=True, exist_ok=True)
            cert.pop("verified")
            cert.pop("message")
            (DATA / "certificates" / f"m2cert_n{n}_pc.json").write_text(json.dumps(cert) + "\n")
        psi, A, B = fourier_strategy(n, 2)
        beh, _ = strategy_behaviour(psi, A, B)
        xi, mu = xi_mu(n, 2, beh)
        out["strategies"].append({
            "n": n, "sync_field": f"Q(zeta_{math.lcm(n, 2)})", "sync_xi": str(xi.rational()), "sync_mu_off": str(mu.rational()),
            "sync_value_at_crossing": str(win_probability(n, 2, pc, beh).rational()),
            "sync_value_formula_matches": all(win_probability(n, 2, q, beh).rational() == synchronous_quantum_value(n, 2, q) for q in (Fraction(1, 5), pc)),
            "dump_value_at_crossing": str(affine_value(n, 2, 0, 0, pc)),
        })
    out["all_ok"] = (all(c["identity_exact"] and c["lam_equals_closed_form"] and c["nonnegative_weights"] for c in out["identity_checks"])
                     and all(c["verified"] for c in out["certificates_at_crossing"])
                     and all(s["sync_value_formula_matches"] and Fraction(s["sync_value_at_crossing"]) == Fraction(s["dump_value_at_crossing"]) for s in out["strategies"]))
    (DATA / "m2_certificates.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"all_ok={out['all_ok']}; {len(out['identity_checks'])} identity checks, {len(out['certificates_at_crossing'])} certificates")
    if not out["all_ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
