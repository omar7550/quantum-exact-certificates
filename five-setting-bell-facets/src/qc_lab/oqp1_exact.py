"""Exact verification over a number field (here Q(sqrt 2)) for the facet classes of (2,5,3,2).

* ``real_strategy_behaviour``: behaviour of a real pure state and real projective measurements
  whose entries lie in an ordered field (``Fraction`` or ``qc_lab.qsqrt2.QS2``); the projector
  relations (symmetry, P^2 = P, sum = identity) are checked exactly and every probability is
  computed exactly in the field.
* ``verify_gram_certificate_qs2``: exact check of F - lam = sum_{uv} G_uv u^dagger v (identity of
  normal forms, ``qc_lab.oqp1_facets.gram_identity_residuals``) with G symmetric over Q(sqrt 2)
  and positive semidefinite in the real embedding (``qc_lab.qsqrt2.psd_ldl``).
* ``postprocess``: classical post-processing of a behaviour (relabelling and merging of outcomes),
  used to compare classes whose functionals differ by such a map.
"""

from __future__ import annotations

from fractions import Fraction

from qc_lab.oqp1_facets import BellFunctional, gram_identity_residuals
from qc_lab.qsqrt2 import QS2, psd_ldl

__all__ = ["postprocess", "real_strategy_behaviour", "verify_gram_certificate_qs2"]


def _matmul(P, Q, zero):
    n, m, k = len(P), len(Q[0]), len(Q)
    out = [[zero] * m for _ in range(n)]
    for i in range(n):
        for t in range(k):
            if P[i][t] != 0:
                pit = P[i][t]
                row = Q[t]
                for j in range(m):
                    if row[j] != 0:
                        out[i][j] = out[i][j] + pit * row[j]
    return out


def real_strategy_behaviour(psi, alice, bob, zero, one):
    """Exact behaviour p[x][y][a][b] = <psi|A^x_a (x) B^y_b|psi>/<psi|psi> over an ordered field.

    psi: list of length dA*dB (index i*dB + k); alice[x][a], bob[y][b]: square matrices.
    Returns (p, checks) with checks['projective_and_complete'] decided exactly.
    """
    dA, dB = len(alice[0][0]), len(bob[0][0])
    ok = True
    for meas in list(alice) + list(bob):
        d = len(meas[0])
        tot = [[zero] * d for _ in range(d)]
        for P in meas:
            ok &= all(P[i][j] == P[j][i] for i in range(d) for j in range(d))
            ok &= _matmul(P, P, zero) == [list(r) for r in P]
            tot = [[tot[i][j] + P[i][j] for j in range(d)] for i in range(d)]
        ok &= all(tot[i][j] == (one if i == j else zero) for i in range(d) for j in range(d))
    Psi = [[psi[i * dB + k] for k in range(dB)] for i in range(dA)]
    PsiT = [[Psi[i][k] for i in range(dA)] for k in range(dB)]
    norm = zero
    for v in psi:
        norm = norm + v * v
    p = []
    for meas_a in alice:
        Xs = [_matmul(PsiT, _matmul(PA, Psi, zero), zero) for PA in meas_a]  # dB x dB
        px = []
        for meas_b in bob:
            pxy = []
            for X in Xs:
                row = []
                for PB in meas_b:
                    val = zero
                    for k in range(dB):
                        for l in range(dB):
                            if X[k][l] != 0 and PB[k][l] != 0:
                                val = val + X[k][l] * PB[k][l]
                    row.append(val / norm)
                pxy.append(row)
            px.append(pxy)
        p.append(px)
    return p, {"dims": [dA, dB], "projective_and_complete": bool(ok)}


def verify_gram_certificate_qs2(F: BellFunctional, basis, G, lam: QS2) -> tuple[bool, str]:
    """Exact proof of F(p) >= lam for every quantum (commuting-operator) behaviour p."""
    n = len(basis)
    if len(G) != n or any(len(r) != n for r in G):
        return False, "Gram matrix has the wrong shape"
    res = gram_identity_residuals(F.reduced_polynomial(), basis, G, lam)
    if res:
        return False, f"identity fails on {len(res)} words"
    ok, msg = psd_ldl(G)
    if not ok:
        return False, f"Gram matrix not PSD: {msg}"
    return True, "identity exact over Q(sqrt 2) and Gram matrix PSD (" + msg + ")"


def postprocess(p, alice_maps, bob_maps):
    """Behaviour after local classical post-processing of the outcomes.

    alice_maps[x][a] = new outcome of Alice's raw outcome a at setting x (a function, so outcomes may
    merge); bob_maps[y][b] likewise.  Every quantum (local, nonsignalling) behaviour is mapped to a
    quantum (local, nonsignalling) behaviour: in a quantum model the new projectors are sums of the old.
    """
    X, Y = len(p), len(p[0])
    A, B = len(p[0][0]), len(p[0][0][0])
    out = [[[[Fraction(0)] * B for _ in range(A)] for _ in range(Y)] for _ in range(X)]
    for x in range(X):
        for y in range(Y):
            for a in range(A):
                for b in range(B):
                    out[x][y][alice_maps[x][a]][bob_maps[y][b]] += p[x][y][a][b]
    return out
