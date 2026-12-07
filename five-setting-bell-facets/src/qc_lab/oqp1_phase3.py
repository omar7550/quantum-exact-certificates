"""Phase-3 tools for the (2,5,3,2) classes: custom generator sets and field-agnostic certificate checks.

* ``polynomial_with_letters``: F as a noncommutative polynomial in a chosen set of Alice letters.
  For each Alice setting x the caller gives, for every outcome a, the operator A^x_a as a linear
  combination of the identity and letters (x, c); e.g. A^x_0 = 1 - A^x_1 - A^x_2 (outcome 0
  eliminated) or A^x_0 = C with C = letter (x, 0) when F uses setting x only through outcome 0.
  Letters of one setting are orthogonal projectors (A^x_c A^x_c' = delta A^x_c), letters of
  different parties commute, Bob's letters B_y are projectors: the normal forms of
  qc_lab.oqp1_facets.reduce_word, which hold in every projective (commuting-operator) realisation.
* ``basis_with_letters``: NPA word bases over a chosen letter set.
* ``verify_gram_certificate_field``: exact check, over any ordered field of qc_lab.numfield_tower,
  of F - lam = sum_{uv} G_uv u^dagger v (identity of normal forms) with G PSD (exact LDL^T).
"""

from __future__ import annotations

import itertools
from fractions import Fraction

from qc_lab.numfield_tower import psd_ldl
from qc_lab.oqp1_facets import BellFunctional, _reduce_alice, _reduce_bob, gram_identity_residuals

__all__ = ["basis_with_letters", "polynomial_with_letters", "verify_gram_certificate_field"]


def polynomial_with_letters(F: BellFunctional, alice_expr) -> dict:
    """alice_expr[x][a]: dict mapping () (identity) or a letter (x, c) to a rational coefficient."""
    poly: dict = {}

    def add(word, c):
        if c:
            poly[word] = poly.get(word, Fraction(0)) + Fraction(c)
            if poly[word] == 0:
                del poly[word]

    def alice_terms(x, a):
        for key, coef in alice_expr[x][a].items():
            yield ((), coef) if key == () else (((key,)), coef)

    add(((), ()), F.const)
    for x in range(2):
        for a in range(3):
            if F.alpha[x][a]:
                for aw, c in alice_terms(x, a):
                    add((aw, ()), F.alpha[x][a] * c)
    for y in range(5):
        if F.beta[y]:
            add(((), (y,)), F.beta[y])
        for x in range(2):
            for a in range(3):
                if F.gamma[x][a][y]:
                    for aw, c in alice_terms(x, a):
                        add((aw, (y,)), F.gamma[x][a][y] * c)
    return poly


def basis_with_letters(level: str, alice_letters, bob_settings) -> list:
    """Words of the given types ('1', 'A', 'B', 'AB', 'AA', 'BB', 'AAB', 'ABB', ...) over the letters."""
    words, seen = [], set()
    for t in level.split("+"):
        na, nb = (0, 0) if t == "1" else (t.count("A"), t.count("B"))
        for aw in itertools.product(alice_letters, repeat=na):
            ra = _reduce_alice(aw)
            if ra is None or len(ra) != na:
                continue
            for bw in itertools.product(bob_settings, repeat=nb):
                rb = _reduce_bob(bw)
                if len(rb) != nb:
                    continue
                w = (ra, rb)
                if w not in seen:
                    seen.add(w)
                    words.append(w)
    return words


def verify_gram_certificate_field(poly: dict, basis, G, lam) -> tuple[bool, str]:
    """Exact proof of F >= lam for every quantum (commuting-operator) behaviour, over a tower field."""
    n = len(basis)
    if len(G) != n or any(len(r) != n for r in G):
        return False, "Gram matrix has the wrong shape"
    res = gram_identity_residuals(poly, basis, G, lam)
    if res:
        return False, f"identity fails on {len(res)} words"
    ok, msg = psd_ldl(G)
    if not ok:
        return False, f"Gram matrix not PSD: {msg}"
    return True, "identity exact and Gram matrix PSD (" + msg + ")"
