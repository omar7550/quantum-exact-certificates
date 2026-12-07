"""Exact tools for the facet classes of the (2,5,3,2) Bell scenario.

Scenario (X, Y, A, B) = (2, 5, 3, 2): Alice has two settings x in {1, 2} with outcomes a in {0, 1, 2};
Bob has five settings y in {1, ..., 5} with outcomes b in {0, 1}.  The facet representatives are those
of arXiv:2611.37893v1 (E. Zambrini Cruzeiro and N. Gisin), Table 2 of the PDF (LaTeX label
``tab:ternaryclasses``, Section 8.6).  A row (g; l_1, ..., l_m) denotes the inequality

    F(alpha, b) = g(alpha) + sum_{y=1}^{m} b_y l_y(alpha) >= 0,

with r_i = [alpha_1 = i], c_j = [alpha_2 = j], r = r_1 + r_2, c = c_1 + c_2.  On a behaviour p the
term b_y r_i is p(i,1|1,y), b_y c_j is p(j,1|2,y), r_i is p_A(i|1), c_j is p_A(j|2), b_y is p_B(1|y).

Everything in this module is exact (``fractions.Fraction`` and Gaussian rationals); floating point
is never used to decide anything.

Contents
--------
* parsing of the table rows and evaluation of F on deterministic strategies and on behaviours;
* the exact facet test (validity on all 3^2 * 2^5 deterministic strategies, affine rank D - 1);
* the free *-algebra of projectors used by the NPA hierarchy (Alice: A^x_a, a = 1, 2, with
  A^x_0 = 1 - A^x_1 - A^x_2; Bob: B_y = projector of outcome 1) and an exact verifier for
  sum-of-squares (Gram) certificates F - lambda = sum_{u,v} G_{uv} u^dagger v with G >= 0;
* exact evaluation of quantum strategies with entries in Q or Q(i);
* exact checks of explicit convex decompositions into deterministic strategies.
"""

from __future__ import annotations

import itertools
import re
from dataclasses import dataclass
from fractions import Fraction

from qc_lab.oracles import verify_exact_rational_psd

X_SETTINGS = 2
A_OUTCOMES = 3
Y_SETTINGS = 5
B_OUTCOMES = 2

VARIABLES = ("1", "r0", "r1", "r2", "c0", "c1", "c2")

__all__ = [
    "A_OUTCOMES",
    "B_OUTCOMES",
    "BellFunctional",
    "VARIABLES",
    "X_SETTINGS",
    "Y_SETTINGS",
    "affine_rank",
    "behaviour_coordinates",
    "behaviour_from_strategy",
    "check_deterministic_decomposition",
    "deterministic_behaviour",
    "deterministic_strategies",
    "dimension",
    "eval_affine",
    "facet_report",
    "functional_from_row",
    "gram_identity_residuals",
    "is_nonsignalling",
    "npa_basis",
    "parse_affine",
    "reduce_word",
    "restrict_behaviour",
    "verify_gram_certificate",
    "word_product",
]


# ---------------------------------------------------------------------------------------------
# Parsing of the table rows
# ---------------------------------------------------------------------------------------------

_TERM = re.compile(r"^(\d*)(r_\d|c_\d|r|c)?$")


def parse_affine(tex: str) -> dict[str, int]:
    """Parse an affine expression of Table 2 (e.g. ``1-r_2-c_0`` or ``1+r-c``) into coefficients.

    The result maps each of ``VARIABLES`` to an integer; ``r`` expands to ``r1 + r2`` and ``c``
    to ``c1 + c2`` as defined in Section 8.6 of the source.
    """
    s = tex.replace("$", "").replace(" ", "").replace("\\;", "").replace("{", "").replace("}", "")
    if s in ("", "0"):
        return {v: 0 for v in VARIABLES}
    out = {v: 0 for v in VARIABLES}
    for tok in re.findall(r"[+-]?[^+-]+", s):
        sign = -1 if tok.startswith("-") else 1
        body = tok.lstrip("+-")
        m = _TERM.match(body)
        if m is None or (m.group(1) == "" and m.group(2) is None):
            raise ValueError(f"cannot parse term {tok!r} of {tex!r}")
        coef = int(m.group(1)) if m.group(1) else 1
        var = m.group(2)
        if var is None:
            out["1"] += sign * coef
        elif var == "r":
            out["r1"] += sign * coef
            out["r2"] += sign * coef
        elif var == "c":
            out["c1"] += sign * coef
            out["c2"] += sign * coef
        else:
            out[var.replace("_", "")] += sign * coef
    return out


def eval_affine(coeffs: dict[str, int], alpha: tuple[int, int]) -> int:
    """Value of an affine function of Alice's response string alpha = (alpha_1, alpha_2)."""
    a1, a2 = alpha
    return coeffs["1"] + coeffs[f"r{a1}"] + coeffs[f"c{a2}"]


@dataclass(frozen=True)
class BellFunctional:
    """F(p) = const + sum alpha[x][a] p_A(a|x) + sum beta[y] p_B(1|y) + sum gamma[x][a][y] p(a,1|x,y).

    Settings are 0-based here (x in {0,1}, y in {0..4}); outcomes are the physical labels.
    """

    const: Fraction
    alpha: tuple[tuple[Fraction, ...], ...]  # [x][a]
    beta: tuple[Fraction, ...]  # [y]
    gamma: tuple[tuple[tuple[Fraction, ...], ...], ...]  # [x][a][y]
    g: tuple[tuple[str, int], ...]
    ells: tuple[tuple[tuple[str, int], ...], ...]

    @property
    def used_settings(self) -> tuple[int, ...]:
        return tuple(y for y in range(Y_SETTINGS) if self.ell(y) is not None)

    def ell(self, y: int) -> dict[str, int] | None:
        if y < len(self.ells):
            d = dict(self.ells[y])
            if any(d.values()):
                return d
        return None

    def det_value(self, alpha: tuple[int, int], beta: tuple[int, ...]) -> int:
        """F on the deterministic strategy (alpha, beta)."""
        val = eval_affine(dict(self.g), alpha)
        for y, ell in enumerate(self.ells):
            if y >= len(beta):
                if any(v for _, v in ell):
                    raise ValueError("strategy omits a Bob setting that F uses")
                continue
            if beta[y]:
                val += eval_affine(dict(ell), alpha)
        return val

    def value(self, p) -> Fraction:
        """F on a behaviour p[x][y][a][b] (exact entries; p must be nonsignalling)."""
        tot = Fraction(self.const)
        for x in range(X_SETTINGS):
            for a in range(A_OUTCOMES):
                if self.alpha[x][a]:
                    tot += self.alpha[x][a] * sum(p[x][0][a][b] for b in range(B_OUTCOMES))
        for y in range(Y_SETTINGS):
            if self.beta[y]:
                tot += self.beta[y] * sum(p[0][y][a][1] for a in range(A_OUTCOMES))
            for x in range(X_SETTINGS):
                for a in range(A_OUTCOMES):
                    if self.gamma[x][a][y]:
                        tot += self.gamma[x][a][y] * p[x][y][a][1]
        return tot

    def reduced_polynomial(self) -> dict[tuple, Fraction]:
        """F as a polynomial in the reduced generators (A^x_a for a = 1, 2; B_y).

        Words are pairs (alice_word, bob_word) with alice letters (x, a) and bob letters y.
        A^x_0 is eliminated through A^x_0 = 1 - A^x_1 - A^x_2.
        """
        poly: dict[tuple, Fraction] = {}

        def add(w, c):
            if c:
                poly[w] = poly.get(w, Fraction(0)) + Fraction(c)
                if poly[w] == 0:
                    del poly[w]

        add(((), ()), self.const)
        for x in range(X_SETTINGS):
            add(((), ()), self.alpha[x][0])
            for a in (1, 2):
                add((((x, a),), ()), self.alpha[x][a] - self.alpha[x][0])
        for y in range(Y_SETTINGS):
            add(((), (y,)), self.beta[y])
            for x in range(X_SETTINGS):
                add(((), (y,)), self.gamma[x][0][y])
                for a in (1, 2):
                    add((((x, a),), (y,)), self.gamma[x][a][y] - self.gamma[x][0][y])
        return poly


def functional_from_row(g_tex: str, ells_tex: list[str]) -> BellFunctional:
    """Build the Bell functional of a Table 2 row; Bob's settings y = 1..m carry l_1..l_m."""
    g = parse_affine(g_tex)
    ells = [parse_affine(t) for t in ells_tex]
    while len(ells) < Y_SETTINGS:
        ells.append({v: 0 for v in VARIABLES})
    const = Fraction(g["1"])
    alpha = tuple(
        tuple(Fraction(g[f"{'r' if x == 0 else 'c'}{a}"]) for a in range(A_OUTCOMES)) for x in range(X_SETTINGS)
    )
    beta = tuple(Fraction(e["1"]) for e in ells)
    gamma = tuple(
        tuple(
            tuple(Fraction(ells[y][f"{'r' if x == 0 else 'c'}{a}"]) for y in range(Y_SETTINGS))
            for a in range(A_OUTCOMES)
        )
        for x in range(X_SETTINGS)
    )
    return BellFunctional(
        const=const,
        alpha=alpha,
        beta=beta,
        gamma=gamma,
        g=tuple(sorted(g.items())),
        ells=tuple(tuple(sorted(e.items())) for e in ells),
    )


# ---------------------------------------------------------------------------------------------
# Deterministic strategies, coordinates and the exact facet test
# ---------------------------------------------------------------------------------------------


def dimension(n_bob: int = Y_SETTINGS) -> int:
    """D = X(A-1) + Y(B-1) + XY(A-1)(B-1) for X=2, A=3, B=2 and Y = n_bob."""
    return X_SETTINGS * (A_OUTCOMES - 1) + n_bob * (B_OUTCOMES - 1) + X_SETTINGS * n_bob * (A_OUTCOMES - 1) * (B_OUTCOMES - 1)


def deterministic_strategies(n_bob: int = Y_SETTINGS):
    """All (alpha, beta) with alpha in {0,1,2}^2 and beta in {0,1}^n_bob, in a fixed order."""
    return [
        (alpha, beta)
        for alpha in itertools.product(range(A_OUTCOMES), repeat=X_SETTINGS)
        for beta in itertools.product(range(B_OUTCOMES), repeat=n_bob)
    ]


def deterministic_behaviour(alpha, beta):
    """p[x][y][a][b] of the deterministic strategy (alpha, beta), entries 0/1 (as Fractions)."""
    n_bob = len(beta)
    return [
        [
            [[Fraction(int(a == alpha[x] and b == beta[y])) for b in range(B_OUTCOMES)] for a in range(A_OUTCOMES)]
            for y in range(n_bob)
        ]
        for x in range(X_SETTINGS)
    ]


def behaviour_coordinates(p) -> list[Fraction]:
    """Independent coordinates (p_A(a|x) a=1,2; p_B(1|y); p(a,1|x,y) a=1,2) of a NS behaviour."""
    n_bob = len(p[0])
    v = []
    for x in range(X_SETTINGS):
        for a in (1, 2):
            v.append(sum(p[x][0][a][b] for b in range(B_OUTCOMES)))
    for y in range(n_bob):
        v.append(sum(p[0][y][a][1] for a in range(A_OUTCOMES)))
    for x in range(X_SETTINGS):
        for a in (1, 2):
            for y in range(n_bob):
                v.append(p[x][y][a][1])
    return v


def _det_coordinates(alpha, beta) -> list[int]:
    n_bob = len(beta)
    v = []
    for x in range(X_SETTINGS):
        for a in (1, 2):
            v.append(int(alpha[x] == a))
    for y in range(n_bob):
        v.append(int(beta[y]))
    for x in range(X_SETTINGS):
        for a in (1, 2):
            for y in range(n_bob):
                v.append(int(alpha[x] == a and beta[y] == 1))
    return v


def affine_rank(points: list[list]) -> int:
    """Exact affine rank of a list of rational points (dimension of their affine span)."""
    if not points:
        return -1
    base = points[0]
    rows = [[Fraction(p[i]) - Fraction(base[i]) for i in range(len(base))] for p in points[1:]]
    rank = 0
    ncols = len(base)
    for col in range(ncols):
        piv = next((r for r in range(rank, len(rows)) if rows[r][col] != 0), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        pv = rows[rank][col]
        for r in range(len(rows)):
            if r != rank and rows[r][col] != 0:
                f = rows[r][col] / pv
                rows[r] = [rows[r][j] - f * rows[rank][j] for j in range(ncols)]
        rank += 1
    return rank


def facet_report(F: BellFunctional, n_bob: int = Y_SETTINGS) -> dict:
    """Exact facet test of F >= 0 on the local polytope of (2, n_bob, 3, 2)."""
    strategies = deterministic_strategies(n_bob)
    values = [F.det_value(alpha, beta) for alpha, beta in strategies]
    saturating = [s for s, v in zip(strategies, values) if v == 0]
    pts = [_det_coordinates(a, b) for a, b in saturating]
    rank = affine_rank(pts)
    D = dimension(n_bob)
    indispensable = [y + 1 for y in range(n_bob) if F.ell(y) is not None]
    return {
        "n_deterministic": len(strategies),
        "min_value": min(values),
        "valid": min(values) >= 0,
        "n_saturating": len(saturating),
        "affine_rank_saturating": rank,
        "dimension_D": D,
        "is_facet": min(values) == 0 and rank == D - 1,
        "indispensable_settings": indispensable,
        "value_histogram": sorted(
            {v: values.count(v) for v in set(values)}.items()
        ),
    }


# ---------------------------------------------------------------------------------------------
# Behaviours: nonsignalling check, restriction, strategies
# ---------------------------------------------------------------------------------------------


def is_nonsignalling(p) -> bool:
    n_bob = len(p[0])
    for x in range(X_SETTINGS):
        for y in range(n_bob):
            if sum(p[x][y][a][b] for a in range(A_OUTCOMES) for b in range(B_OUTCOMES)) != 1:
                return False
            if any(p[x][y][a][b] < 0 for a in range(A_OUTCOMES) for b in range(B_OUTCOMES)):
                return False
    for x in range(X_SETTINGS):
        for a in range(A_OUTCOMES):
            m0 = sum(p[x][0][a][b] for b in range(B_OUTCOMES))
            if any(sum(p[x][y][a][b] for b in range(B_OUTCOMES)) != m0 for y in range(n_bob)):
                return False
    for y in range(n_bob):
        for b in range(B_OUTCOMES):
            m0 = sum(p[0][y][a][b] for a in range(A_OUTCOMES))
            if any(sum(p[x][y][a][b] for a in range(A_OUTCOMES)) != m0 for x in range(X_SETTINGS)):
                return False
    return True


def restrict_behaviour(p, settings: tuple[int, ...]):
    """Restriction of p to Bob settings ``settings`` (0-based), in the given order."""
    return [[p[x][y] for y in settings] for x in range(X_SETTINGS)]


def check_deterministic_decomposition(p, weights: list[tuple[tuple, tuple, Fraction]]) -> tuple[bool, str]:
    """Check exactly that p = sum w * p_{alpha,beta} with w >= 0 and sum w = 1."""
    n_bob = len(p[0])
    if any(w < 0 for _, _, w in weights):
        return False, "negative weight"
    if sum(w for _, _, w in weights) != 1:
        return False, "weights do not sum to one"
    acc = [[[[Fraction(0)] * B_OUTCOMES for _ in range(A_OUTCOMES)] for _ in range(n_bob)] for _ in range(X_SETTINGS)]
    for alpha, beta, w in weights:
        if len(beta) != n_bob:
            return False, "wrong number of Bob settings in a strategy"
        for x in range(X_SETTINGS):
            for y in range(n_bob):
                acc[x][y][alpha[x]][beta[y]] += w
    for x in range(X_SETTINGS):
        for y in range(n_bob):
            for a in range(A_OUTCOMES):
                for b in range(B_OUTCOMES):
                    if acc[x][y][a][b] != p[x][y][a][b]:
                        return False, f"mismatch at x={x} y={y} a={a} b={b}"
    return True, "exact decomposition verified"


# Gaussian rationals are represented as pairs (re, im) of Fractions.


def _cmul(u, v):
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def _cadd(u, v):
    return (u[0] + v[0], u[1] + v[1])


def _conj(u):
    return (u[0], -u[1])


def _mat_vec(M, v):
    out = []
    for row in M:
        acc = (Fraction(0), Fraction(0))
        for m, x in zip(row, v):
            if m[0] or m[1]:
                acc = _cadd(acc, _cmul(m, x))
        out.append(acc)
    return out


def _as_complex_matrix(M):
    return [[(Fraction(e[0]), Fraction(e[1])) if isinstance(e, (tuple, list)) else (Fraction(e), Fraction(0)) for e in row] for row in M]


def _kron(P, Q):
    n, m = len(P), len(Q)
    return [[_cmul(P[i // m][j // m], Q[i % m][j % m]) for j in range(n * m)] for i in range(n * m)]


def _is_projector(P) -> bool:
    n = len(P)
    for i in range(n):
        for j in range(n):
            if P[i][j] != _conj(P[j][i]):
                return False
    for i in range(n):
        for j in range(n):
            acc = (Fraction(0), Fraction(0))
            for k in range(n):
                acc = _cadd(acc, _cmul(P[i][k], P[k][j]))
            if acc != P[i][j]:
                return False
    return True


def behaviour_from_strategy(psi, alice, bob) -> tuple[list, dict]:
    """Exact behaviour of a pure state and projective measurements with entries in Q or Q(i).

    psi: vector of length dA*dB (unnormalised; entries rational or (re, im) pairs);
    alice[x][a]: dA x dA projectors; bob[y][b]: dB x dB projectors.
    Returns (p, checks) where p[x][y][a][b] = <psi|A^x_a (x) B^y_b|psi> / <psi|psi> exactly.
    """
    psi_c = [(Fraction(e[0]), Fraction(e[1])) if isinstance(e, (tuple, list)) else (Fraction(e), Fraction(0)) for e in psi]
    A = [[_as_complex_matrix(P) for P in meas] for meas in alice]
    Bm = [[_as_complex_matrix(P) for P in meas] for meas in bob]
    dA, dB = len(A[0][0]), len(Bm[0][0])
    checks = {"dims": [dA, dB]}
    if len(psi_c) != dA * dB:
        raise ValueError("state dimension mismatch")
    ident = lambda n: [[(Fraction(int(i == j)), Fraction(0)) for j in range(n)] for i in range(n)]  # noqa: E731
    ok = True
    for meas, d in [(m, dA) for m in A] + [(m, dB) for m in Bm]:
        tot = [[(Fraction(0), Fraction(0)) for _ in range(d)] for _ in range(d)]
        for P in meas:
            ok &= _is_projector(P)
            tot = [[_cadd(tot[i][j], P[i][j]) for j in range(d)] for i in range(d)]
        ok &= tot == ident(d)
    checks["projective_and_complete"] = ok
    norm = sum(e[0] * e[0] + e[1] * e[1] for e in psi_c)
    # psi = sum_{ik} Psi[i][k] |i>|k>;  <psi|(PA (x) PB)|psi> = sum_{kl} X[k][l] PB[k][l]
    # with X = Psi^dagger PA Psi (indices of Bob), computed once per Alice projector.
    Psi = [[psi_c[i * dB + k] for k in range(dB)] for i in range(dA)]
    zero = (Fraction(0), Fraction(0))
    p = []
    for x, measA in enumerate(A):
        Xs = []
        for PA in measA:
            PAPsi = [[zero] * dB for _ in range(dA)]
            for i in range(dA):
                for j in range(dA):
                    if PA[i][j] != zero:
                        for k in range(dB):
                            PAPsi[i][k] = _cadd(PAPsi[i][k], _cmul(PA[i][j], Psi[j][k]))
            X = [[zero] * dB for _ in range(dB)]
            for k in range(dB):
                for l in range(dB):
                    acc = zero
                    for i in range(dA):
                        acc = _cadd(acc, _cmul(_conj(Psi[i][k]), PAPsi[i][l]))
                    X[k][l] = acc
            Xs.append(X)
        px = []
        for y, measB in enumerate(Bm):
            pxy = []
            for a in range(len(measA)):
                row = []
                for PB in measB:
                    val = zero
                    for k in range(dB):
                        for l in range(dB):
                            # <psi|(PA (x) PB)|psi> = sum_{k,l} X[k][l] * PB[k][l]  (PB acts as k <- l)
                            val = _cadd(val, _cmul(Xs[a][k][l], PB[k][l]))
                    if val[1] != 0:
                        raise ValueError("non-real expectation value")
                    row.append(val[0] / norm)
                pxy.append(row)
            px.append(pxy)
        p.append(px)
    return p, checks


# ---------------------------------------------------------------------------------------------
# Free *-algebra of projectors and the NPA / sum-of-squares certificate verifier
# ---------------------------------------------------------------------------------------------


def _reduce_alice(seq):
    out: list = []
    for letter in seq:
        if out and out[-1][0] == letter[0]:
            if out[-1][1] == letter[1]:
                continue
            return None
        out.append(letter)
    return tuple(out)


def _reduce_bob(seq):
    out: list = []
    for y in seq:
        if out and out[-1] == y:
            continue
        out.append(y)
    return tuple(out)


def reduce_word(alice_seq, bob_seq):
    """Normal form of a product of reduced generators; None if the product is zero.

    Relations used: A^x_a A^x_a' = delta_{aa'} A^x_a (a, a' in {1, 2}), B_y^2 = B_y, and
    Alice's operators commute with Bob's.  All of them hold in every projective realisation.
    """
    ra = _reduce_alice(alice_seq)
    if ra is None:
        return None
    return (ra, _reduce_bob(bob_seq))


def word_product(u, v):
    """Normal form of u^dagger v for words u = (alice, bob), v = (alice, bob)."""
    return reduce_word(tuple(reversed(u[0])) + tuple(v[0]), tuple(reversed(u[1])) + tuple(v[1]))


def npa_basis(level: str, bob_settings: tuple[int, ...] = tuple(range(Y_SETTINGS))) -> list[tuple]:
    """Operator words indexing the moment / Gram matrix.

    ``level`` is a '+'-separated list of word types: '1', 'A', 'B', 'AB', 'AA', 'BB', 'AAB', 'ABB',
    'AAA', 'BBB'.  Level "1+AB" is '1+A+B+AB'; level 2 is '1+A+B+AA+AB+BB'.
    Each type lists all nonzero normal-form words with that many Alice and Bob letters.
    """
    aletters = [(x, a) for x in range(X_SETTINGS) for a in (1, 2)]
    types = level.split("+")
    words = []
    seen = set()
    for t in types:
        na, nb = t.count("A"), t.count("B")
        if t == "1":
            na = nb = 0
        for aw in itertools.product(aletters, repeat=na):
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


def gram_identity_residuals(poly, basis, G, lam) -> dict:
    """Residuals of  F - lam = sum_{u,v} G[u][v] [u^dagger v]  per normal-form word (exact)."""
    coeff: dict = {}
    n = len(basis)
    for i in range(n):
        for j in range(n):
            gij = G[i][j]
            if gij == 0:
                continue
            w = word_product(basis[i], basis[j])
            if w is None:
                continue
            coeff[w] = coeff.get(w, Fraction(0)) + gij
    target = dict(poly)
    one = ((), ())
    target[one] = target.get(one, Fraction(0)) - lam
    res = {}
    for w in set(coeff) | set(target):
        r = target.get(w, Fraction(0)) - coeff.get(w, Fraction(0))
        if r != 0:
            res[w] = r
    return res


def verify_gram_certificate(F: BellFunctional, basis, G, lam) -> tuple[bool, str]:
    """Exact check that F(p) >= lam for every quantum behaviour p.

    Certificate: real symmetric G >= 0 (exact LDL^T) with F - lam = sum_{u,v} G_{uv} u^dagger v as
    an identity of normal forms.  Evaluating in a state psi gives
    <F> - lam = sum_{uv} G_{uv} <u psi, v psi> = Tr(G X) >= 0, X the Gram matrix of the vectors u psi.
    """
    n = len(basis)
    if len(G) != n or any(len(r) != n for r in G):
        return False, "Gram matrix has the wrong shape"
    for i in range(n):
        for j in range(i + 1, n):
            if G[i][j] != G[j][i]:
                return False, "Gram matrix is not symmetric"
    res = gram_identity_residuals(F.reduced_polynomial(), basis, G, Fraction(lam))
    if res:
        return False, f"identity fails on {len(res)} words"
    ok, msg = verify_exact_rational_psd(G)
    if not ok:
        return False, f"Gram matrix not PSD: {msg}"
    return True, "identity exact and Gram matrix PSD (exact LDL^T)"
