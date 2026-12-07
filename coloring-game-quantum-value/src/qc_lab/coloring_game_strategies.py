"""Exact strategies for the K_n colouring game beyond the Section 4.1 and Section 4.5 strategies (phase 2).

1. Hadamard-row synchronous strategies for n = 4 (``hadamard_input_strategies``): the Section 4.1 strategy with
   the phases omega_n^{kx} replaced by m rows of a 4 x 4 complex Hadamard matrix H(e); all of them have the
   synchronous value.  They are a kernel family of the level-2+AAB certificate for (4, 3).

2. Trine-dumping strategy for (n, m) = (5, 4), found by the seesaw of ``scripts/coloring_game_seesaw_fast.py``
and written here in exact arithmetic.  Local dimension 3 for both players, orthonormal basis e1, e2, e3.

  state      psi = a (|11> + |22>) + b |33>   (2 a^2 + b^2 = 1; unnormalised rational a, b are allowed,
             the behaviour is divided by <psi|psi>)
  trine      w_k = cos(2 pi k / 3) e1 + sin(2 pi k / 3) e2,  u_k = -sin(2 pi k / 3) e1 + cos(2 pi k / 3) e2
  inputs     special inputs s0, s1 and trine inputs t0, t1, t2 (a permutation of [5])
  Alice      x = s0: colour 0 always;  x = s1: colour 0 on span{e1, e2}, colour 3 on e3;
             x = t_k: colour 0 on u_k, colour 1 on (w_k + e3)/sqrt 2, colour 2 on (-w_k + e3)/sqrt 2
  Bob        y = s0: colour 0 on e3, colour 3 on span{e1, e2};  y = s1: colour 3 always;
             y = t_k: colour 3 on u_k, colour 1 on (w_k + e3)/sqrt 2, colour 2 on (-w_k + e3)/sqrt 2

All projectors have entries in Q(sqrt 3), represented in Q(zeta_12).  With a normalised state,
xi = 2 b^2 + (3/2)(a + b)^2 and mu' = 3 (b - a/2)^2; ``qc_lab.coloring_game.strategy_behaviour`` computes the
behaviour exactly, so these formulas are re-derived, not assumed, by the checks that use it.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction

from qc_lab.coloring_game import Cyc, hadamard_family_4

N12 = 12


def _c(q) -> Cyc:
    return Cyc.of(N12, Fraction(q))


def sqrt3() -> Cyc:
    return Cyc.zeta(N12, 1) + Cyc.zeta(N12, 11)  # 2 cos(pi/6)


def _outer(u, v):
    return [[ui * vj.conj() for vj in v] for ui in u]


def _scale(P, q):
    return [[v * Fraction(q) for v in row] for row in P]


def _add(P, Q):
    return [[a + b for a, b in zip(r1, r2)] for r1, r2 in zip(P, Q)]


def _zero(d=3):
    return [[_c(0) for _ in range(d)] for _ in range(d)]


def _diag(entries):
    return [[_c(entries[i]) if i == j else _c(0) for j in range(len(entries))] for i in range(len(entries))]


def trine_vectors():
    """(w_k, u_k) for k = 0, 1, 2 with exact entries in Q(sqrt 3) (third coordinate 0)."""
    s = sqrt3()
    cos = [_c(1), _c(Fraction(-1, 2)), _c(Fraction(-1, 2))]
    sin = [_c(0), s * Fraction(1, 2), s * Fraction(-1, 2)]
    out = []
    for k in range(3):
        w = [cos[k], sin[k], _c(0)]
        u = [-sin[k], cos[k], _c(0)]
        out.append((w, u))
    return out


def trine_dump_strategy_5_4(a, b, special=(0, 2), trine=(1, 3, 4)):
    """(psi, alice, bob) of the trine-dumping strategy for (n, m) = (5, 4) with state a(|11>+|22>) + b|33>."""
    n, m = 5, 4
    a, b = Fraction(a), Fraction(b)
    e3 = [_c(0), _c(0), _c(1)]
    psi = [_c(0)] * 9
    psi[0] = _c(a)
    psi[4] = _c(a)
    psi[8] = _c(b)
    alice = [None] * n
    bob = [None] * n
    I12 = _diag([1, 1, 0])
    I3 = _diag([0, 0, 1])
    s0, s1 = special
    alice[s0] = [_diag([1, 1, 1]), _zero(), _zero(), _zero()]
    alice[s1] = [I12, _zero(), _zero(), I3]
    bob[s0] = [I3, _zero(), _zero(), I12]
    bob[s1] = [_zero(), _zero(), _zero(), _diag([1, 1, 1])]
    for (w, u), t in zip(trine_vectors(), trine):
        plus = [wi + ei for wi, ei in zip(w, e3)]
        minus = [-wi + ei for wi, ei in zip(w, e3)]
        Pu = _outer(u, u)
        Pp = _scale(_outer(plus, plus), Fraction(1, 2))
        Pm = _scale(_outer(minus, minus), Fraction(1, 2))
        alice[t] = [Pu, Pp, Pm, _zero()]
        bob[t] = [_zero(), Pp, Pm, Pu]
    assert all(v is not None for v in alice + bob)
    return psi, alice, bob


def ellipse_point(k) -> tuple[Fraction, Fraction]:
    """Rational (a, b) with 2 a^2 + b^2 = 1: a = 2k/(k^2 + 2), b = (2 - k^2)/(k^2 + 2)."""
    k = Fraction(k)
    return 2 * k / (k * k + 2), (2 - k * k) / (k * k + 2)


def trine_dump_xi_mu(a, b) -> tuple[Fraction, Fraction]:
    """Closed form of (xi, mu') for the normalised state (2 a^2 + b^2 = 1)."""
    a, b = Fraction(a), Fraction(b)
    return 2 * b * b + Fraction(3, 2) * (a + b) ** 2, 3 * (b - a / 2) ** 2


# ----------------------------------------------------------------------------------------------
# synchronous strategies for n = 4 from rows of 4 x 4 complex Hadamard matrices
# ----------------------------------------------------------------------------------------------


HADAMARD_POINTS = [(1, 0, 1), (0, 1, 1), (-1, 0, 1), (0, -1, 1), (3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13), (8, 15, 17), (15, 8, 17)]


def hadamard_input_strategies(n: int, m: int, points=HADAMARD_POINTS):
    """Synchronous strategies for n = 4 from m rows of H(e) (qc_lab.coloring_game.hadamard_family_4), over Q(zeta_N),
    N = lcm(12, m): Alice's basis for input x is v_{x,a}[k] = omega_m^{a k} H(e)[r_k][x] / sqrt m, Bob's its conjugate,
    state sum_k |kk>.  Yields (psi, alice, bob) for every sample point e and every choice of m rows."""
    if n != 4:
        raise ValueError("hadamard_inputs is defined for n = 4")
    N = 12 * m // math.gcd(12, m)
    i = Cyc.zeta(N, N // 4)
    wm = N // m
    for a_, b_, c_ in points:
        e = Cyc.of(N, Fraction(a_, c_)) + i * Fraction(b_, c_)
        H = hadamard_family_4(e)
        for rows in itertools.combinations(range(4), m):
            alice, bob = [], []
            for x in range(n):
                pa, pb = [], []
                for a in range(m):
                    v = [Cyc.zeta(N, (wm * a * k) % N) * H[rows[k]][x] for k in range(m)]
                    P = [[v[r] * v[c].conj() * Fraction(1, m) for c in range(m)] for r in range(m)]
                    pa.append(P)
                    pb.append([[val.conj() for val in row] for row in P])
                alice.append(pa)
                bob.append(pb)
            psi = [Cyc.of(N, 1 if r == c else 0) for r in range(m) for c in range(m)]
            yield psi, alice, bob
