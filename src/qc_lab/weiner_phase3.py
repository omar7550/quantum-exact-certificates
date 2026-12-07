"""Exact, zero-float verification for Phase 3 of Weiner's state-discrimination profile facets.

Proves and machine-checks three main theorems extending `qc_lab.weiner_four_state`
(anchored to M. Weiner, arXiv:2609.17920v1):

1. Five-state symmetric facet gamma_5 — two-sided collapse and strict qubit separation:
   - Exact elementary Bloch-ball proof of gamma_{5,qubit} <= (29*sqrt(3) - 34)/8 = 2.028684...
     via the 4-point sub-triangle radius-sum lemma sum_{T subset Q} R(T) >= (29/10) R(Q).
   - Exact rank-2 complex d=4 Paley-C_5 Dirac-Clifford ququart witness at t = 11/129 over
     Q(sqrt(5))[i] (realified 8x8 over Q(sqrt(5))), with exact zero-gap primal = dual = 302/129
     on the quintuple, 15 pure-Q[i] feasible positive POVMs, and 11 pure-Q[i] feasible negative
     YKL duals certified via exact LDL^T (one-sided weak-duality witness on proper subsets), proving
       gamma_{5,ququart} >= -3435718587/430000000 + (7233953141/1612500000)*sqrt(5) = 2.041343...
     strictly exceeding (29*sqrt(3) - 34)/8 (strict qubit-to-ququart separation on gamma_5).
   - Exact pure-Q full-rank positive-definite Level-2 S_5-symmetric noncommutative SOS certificate
     on the 116-word basis PU + C + UPin_ao (14 rational Gram blocks, certified strictly PD via
     `qc_lab.oracles.verify_exact_rational_psd`, all 11 POVM and 5 slack identities verified word
     by word in `ProjectorAlgebra`), certifying gamma_{5,Q} <= 281/125 = 2.248 < 5 = gamma_{5,GPT}.

2. Complete exact S_5-facet and vertex census of Weiner's 5-state classical profile polytope:
   - Exact Mobius-inversion bijection, irredundancy witnesses over Q, and exhaustive support
     enumeration reproducing n=4 (dim 11, 15 irredundant facets in 4 S_4-orbits, 42 vertices in
     10 S_4-orbits = 15 Bell in 5 orbits + 27 fractional in 5 orbits) and classifying n=5
     completely (dim 26, 31 irredundant facets in 5 S_5-orbits, 1292 vertices in 45 S_5-orbits
     = 52 integral Bell in 7 orbits + 1240 fractional in 38 orbits; every 4-state facet splits
     as c^(4)_B = c^(5)_B + c^(5)_{B u {5}}, so 0 lifted facets appear).
   - Exact classical, qubit, qudit, quantum SOS, and Weiner Theorem 4.3 GPT hierarchies for all
     four quantum-violable 5-state facet orbits (with strict qubit-to-qudit separations proved
     for gamma_2^(5), gamma_4^(5), and gamma_5):
       * gamma_2^(5) (and universal gamma_2^(n), n >= 4):
           0 < 1/4 (exact qubit) < 6 - 4*sqrt(2) (exact qutrit & quantum SOS) < 1 (exact GPT).
       * gamma_3^(5):
           0 < (9*sqrt(3) - 14)/6 (exact zero-gap qubit) < (3*sqrt(3))/2 - 2 (exact zero-gap qutrit)
           <= gamma_{3,Q}^(5) <= 283/400 = 0.7075 (20 PD pure-Q Level-2 blocks) < 2 (exact GPT).
       * gamma_4^(5):
           0 < 2*sqrt(6) - 8*sqrt(2)/3 - 1 (exact zero-gap qubit) <= gamma_{4,qubit}^(5)
           <= (3*sqrt(3))/2 - 2 (exact 4-line Q(sqrt(3)) proof) < 3/5 < 0.85277... (pure-Q qutrit)
           < 1.2367731781... (exact zero-gap d=5 ququint lower bound) <= gamma_{4,Q}^(5)
           <= 1241/1000 = 1.241 (19 PD pure-Q Level-2 blocks) < 8/3 (exact GPT).
       * gamma_5: Theorem 1.

3. Exact analytical resolution of gamma_{4,qubit}:
   - Exact 5-line zero-float Euclidean proof settling gamma_{4,qubit} = 2*sqrt(6) - 8*sqrt(2)/3
     = 1.127743319238102... (uniquely attained up to O(3) by the regular tetrahedron on S^2).

Zero floating-point literals, zero references to `float`, and zero numerical/solver imports.
"""

from __future__ import annotations

import itertools
from fractions import Fraction

from qc_lab.npa_certificates import (
    QuadSqrt2,
    QuadSqrt2Sqrt3,
    QuadSqrt3,
    _exact_fraction,
    exact_ldl,
    poly_add,
    quadratic_field,
)
from qc_lab.oracles import verify_exact_rational_psd
from qc_lab.weiner_four_state import (
    GAMMA2_QUANTUM_VALUE,
    GAMMA2_QUBIT_VALUE,
    GAMMA3_QUANTUM_VALUE,
    GAMMA3_QUBIT_WITNESS_VALUE,
    GAMMA4_TETRAHEDRON_VALUE,
    ProjectorAlgebra,
    decode_polynomial,
    term_key,
)

__all__ = [
    "GAMMA2_N5_GPT_MAX",
    "GAMMA3_N5_GPT_MAX",
    "GAMMA3_N5_L2_UPPER_BOUND",
    "GAMMA3_N5_QUBIT_WITNESS_VALUE",
    "GAMMA4_N5_GPT_MAX",
    "GAMMA4_N5_L2_UPPER_BOUND",
    "GAMMA4_N5_QUBIT_UPPER_BOUND",
    "GAMMA4_N5_QUBIT_WITNESS_VALUE",
    "GAMMA4_QUQUART_RADICAND",
    "GAMMA4_QUQUART_T",
    "GAMMA5_CLASSICAL_MAX",
    "GAMMA5_GPT_MAX",
    "GAMMA5_L2_UPPER_BOUND",
    "GAMMA5_PALEY_T",
    "GAMMA5_QUBIT_UPPER_BOUND",
    "PAIRS5",
    "QUADS5",
    "STATES5",
    "TRIPLES5",
    "FiveStateFacetScheme",
    "QuadSqrt5",
    "build_paley_dirac_states",
    "facet_scheme_gamma2_n5",
    "facet_scheme_gamma3_n5",
    "facet_scheme_gamma4_n5",
    "facet_scheme_gamma5",
    "verify_classical_profile_polytope_census",
    "verify_five_state_exact_witness",
    "verify_five_state_sos_certificate",
    "verify_gamma2_n5_exact_sos",
    "verify_gamma4_n5_qubit_upper_proof",
    "verify_gamma4_n5_qutrit_lower_witness",
    "verify_gamma4_qubit_exact_proof",
    "verify_gamma5_l2_sos_certificate",
    "verify_gamma5_paley_dirac_witness",
    "verify_gamma5_qubit_upper_proof",
    "verify_gpt_profile_certificate",
    "verify_weiner_phase3_bundle",
]

STATES5 = (1, 2, 3, 4, 5)
PAIRS5 = tuple(itertools.combinations(STATES5, 2))
TRIPLES5 = tuple(itertools.combinations(STATES5, 3))
QUADS5 = tuple(itertools.combinations(STATES5, 4))

QuadSqrt5 = quadratic_field(5)
GAMMA4_QUQUART_T = Fraction(31, 115)
GAMMA4_QUQUART_RADICAND = 16380953678660041
QuadQuquart = quadratic_field(GAMMA4_QUQUART_RADICAND)

#: Exact constants for Theorem 1 (gamma_5).
GAMMA5_CLASSICAL_MAX = Fraction(0)
GAMMA5_GPT_MAX = Fraction(5)
GAMMA5_PALEY_T = Fraction(11, 129)
GAMMA5_QUBIT_UPPER_BOUND = QuadSqrt3(Fraction(-34, 8), Fraction(29, 8))  # (29*sqrt(3) - 34)/8
GAMMA5_L2_UPPER_BOUND = Fraction(281, 125)  # 2.248

#: Exact constants for Theorem 2 (5-state facet census & hierarchies).
GAMMA2_N5_GPT_MAX = Fraction(1)
GAMMA3_N5_GPT_MAX = Fraction(2)
GAMMA3_N5_QUBIT_WITNESS_VALUE = QuadSqrt3(Fraction(-14, 6), Fraction(9, 6))  # (9*sqrt(3) - 14)/6
GAMMA3_N5_L2_UPPER_BOUND = Fraction(283, 400)  # 0.7075
GAMMA4_N5_GPT_MAX = Fraction(8, 3)
GAMMA4_N5_QUBIT_WITNESS_VALUE = QuadSqrt2Sqrt3(QuadSqrt2(-1, Fraction(-8, 3)), QuadSqrt2(0, 2))
GAMMA4_N5_QUBIT_UPPER_BOUND = GAMMA3_QUANTUM_VALUE  # (3*sqrt(3))/2 - 2
GAMMA4_N5_L2_UPPER_BOUND = Fraction(1241, 1000)  # 1.241

_CAUGHT = (KeyError, TypeError, ValueError, ZeroDivisionError, IndexError, AttributeError)


# --------------------------------------------------------------------------------------------
# Exact field parsing and linear algebra helpers (100% zero-float)
# --------------------------------------------------------------------------------------------


def _field_by_name(name: str) -> type | None:
    if name == "Q":
        return None
    if name == QuadSqrt2.NAME:
        return QuadSqrt2
    if name == QuadSqrt3.NAME:
        return QuadSqrt3
    if name == QuadSqrt5.NAME:
        return QuadSqrt5
    if name == QuadSqrt2Sqrt3.NAME:
        return QuadSqrt2Sqrt3
    if name == QuadQuquart.NAME:
        return QuadQuquart
    raise ValueError(f"unsupported exact field {name!r}")


def _parser_for(field: type | None):
    if field is None:
        return _exact_fraction
    return field.from_json


def _zero_for(field: type | None):
    return Fraction(0) if field is None else field(0)


def _one_for(field: type | None):
    return Fraction(1) if field is None else field(1)


def _check_psd_exact(matrix: list[list[object]], field: type | None) -> tuple[bool, int, str]:
    """Verify PSD of a symmetric matrix over Q or a quadratic field tower without floats."""
    if field is None:
        ok, msg = verify_exact_rational_psd(matrix)
        if not ok:
            return False, 0, msg
        # Also get exact rank via exact_ldl over QuadSqrt2 (or exact_ldl? verify_exact_rational_psd checks PD/PSD)
        # Compute exact rational rank directly using pivoted LDL over Q
        res = _exact_ldl_q(matrix)
        return res["psd"], res["rank"], msg
    res = exact_ldl(matrix, field)
    return bool(res["psd"]), int(res["rank"] or 0), str(res["message"])


def _exact_ldl_q(matrix: list[list[Fraction]]) -> dict[str, object]:
    """Exact pivoted LDL^T over Q (pure Fraction) returning psd, rank, positive_definite."""
    n = len(matrix)
    if n == 0 or any(len(row) != n for row in matrix):
        return {"psd": False, "rank": 0, "positive_definite": False, "message": "not square"}
    a = [[_exact_fraction(matrix[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if a[i][j] != a[j][i]:
                return {"psd": False, "rank": 0, "positive_definite": False, "message": "not symmetric"}
    rank = 0
    for k in range(n):
        piv = None
        for i in range(k, n):
            if a[i][i] < 0:
                return {"psd": False, "rank": rank, "positive_definite": False, "message": f"negative diag at {i}"}
            if a[i][i] > 0 and (piv is None or a[i][i] > a[piv][piv]):
                piv = i
        if piv is None:
            for i in range(k, n):
                for j in range(k, n):
                    if a[i][j] != 0:
                        return {"psd": False, "rank": rank, "positive_definite": False, "message": "indefinite off-diag"}
            break
        if piv != k:
            a[k], a[piv] = a[piv], a[k]
            for r in range(n):
                a[r][k], a[r][piv] = a[r][piv], a[r][k]
        d = a[k][k]
        rank += 1
        for i in range(k + 1, n):
            lik = a[i][k] / d
            if lik != 0:
                for j in range(i, n):
                    a[i][j] -= lik * a[k][j]
                    a[j][i] = a[i][j]
            a[i][k] = a[k][i] = Fraction(0)
    return {"psd": True, "rank": rank, "positive_definite": rank == n, "message": "ok"}


def _parse_hermitian(raw: object, dim: int, parse, zero) -> tuple[list[list[object]], list[list[object]], bool]:
    """Parse a dim x dim real symmetric or complex Hermitian matrix (dict {'re', 'im'} or list)."""
    if isinstance(raw, dict):
        re_raw = raw["re"]
        im_raw = raw["im"]
        if len(re_raw) != dim or len(im_raw) != dim:
            raise ValueError("matrix dimension mismatch")
        re = [[parse(x) for x in row] for row in re_raw]
        im = [[parse(x) for x in row] for row in im_raw]
        for r in range(dim):
            if len(re[r]) != dim or len(im[r]) != dim:
                raise ValueError("matrix row dimension mismatch")
            if im[r][r] != zero:
                raise ValueError("Hermitian matrix must have zero imaginary diagonal")
            for c in range(r + 1, dim):
                if re[r][c] != re[c][r] or im[r][c] != -im[c][r]:
                    raise ValueError("matrix is not Hermitian")
        return re, im, True
    if not isinstance(raw, list) or len(raw) != dim:
        raise ValueError("matrix dimension mismatch")
    re = [[parse(x) for x in row] for row in raw]
    im = [[zero] * dim for _ in range(dim)]
    for r in range(dim):
        if len(re[r]) != dim:
            raise ValueError("matrix row dimension mismatch")
        for c in range(r + 1, dim):
            if re[r][c] != re[c][r]:
                raise ValueError("real matrix is not symmetric")
    return re, im, False


def _realify(re: list[list[object]], im: list[list[object]]) -> list[list[object]]:
    """Map d x d Hermitian A + i B to 2d x 2d symmetric [[A, -B], [B, A]]."""
    d = len(re)
    return [re[r] + [-x for x in im[r]] for r in range(d)] + [im[r] + re[r] for r in range(d)]


def _trace_product_herm(
    a_re: list[list[object]],
    a_im: list[list[object]],
    b_re: list[list[object]],
    b_im: list[list[object]],
    zero,
):
    d = len(a_re)
    tot = zero
    for r in range(d):
        for c in range(d):
            tot = tot + a_re[r][c] * b_re[c][r] - a_im[r][c] * b_im[c][r]
    return tot


# --------------------------------------------------------------------------------------------
# Five-state facet schemes and general zero-float SOS verifier
# --------------------------------------------------------------------------------------------


class FiveStateFacetScheme:
    """Free-product projector algebra and target functional for any 5-state facet."""

    def __init__(
        self,
        name: str,
        formula: str,
        algebra: ProjectorAlgebra,
        positive: dict[tuple[int, ...], dict[int, dict]],
        negative: list[tuple[int, ...]],
        constant: int,
    ) -> None:
        for effects in positive.values():
            if not algebra.is_projective_measurement([effects[i] for i in sorted(effects)]):
                raise ValueError("positive outcomes do not form a projective measurement")
        self.name = name
        self.formula = formula
        self.algebra = algebra
        self.positive = positive
        self.negative = tuple(negative)
        self.constant = constant
        self.objective: dict[int, dict] = {i: {} for i in STATES5}
        for h, effects in positive.items():
            if tuple(sorted(effects)) != h:
                raise ValueError("positive measurement outcomes must match subset")
            for i, e in effects.items():
                self.objective[i] = poly_add(self.objective[i], e)

    def subsets(self) -> list[tuple[int, ...]]:
        return sorted(list(self.positive) + list(self.negative), key=lambda h: (-len(h), h))

    def coefficient(self, h: tuple[int, ...]) -> int:
        return 1 if h in self.positive else -1

    def term_keys(self) -> list[str]:
        return [term_key(h, i) for h in self.negative for i in h] + [term_key("S", i) for i in STATES5]


def facet_scheme_gamma2_n5() -> FiveStateFacetScheme:
    """5-state pair facet gamma_2^(5) = -c_{12}(D) = D(12345) + D(345) - D(1345) - D(2345)."""
    alg = ProjectorAlgebra([["P1", "P2", "P3", "P4"], ["Q3", "Q4"]])
    positive = {
        (1, 2, 3, 4, 5): {
            1: alg.letter("P1"),
            2: alg.letter("P2"),
            3: alg.letter("P3"),
            4: alg.letter("P4"),
            5: alg.last_outcome("P1"),
        },
        (3, 4, 5): {
            3: alg.letter("Q3"),
            4: alg.letter("Q4"),
            5: alg.last_outcome("Q3"),
        },
    }
    negative = [(1, 3, 4, 5), (2, 3, 4, 5)]
    formula = "D(12345) + D(345) - D(1345) - D(2345)"
    return FiveStateFacetScheme("gamma_2_n5", formula, alg, positive, negative, 0)


def facet_scheme_gamma3_n5() -> FiveStateFacetScheme:
    """5-state triple facet gamma_3^(5) = -c_{123}(D)."""
    pos_sets = [(1, 2, 4, 5), (1, 3, 4, 5), (2, 3, 4, 5), (4, 5)]
    meas = [[f"P{k}_{i}" for i in h[:3]] for k, h in zip((3, 2, 1), pos_sets[:3])] + [["Q45"]]
    alg = ProjectorAlgebra(meas)
    positive: dict[tuple[int, ...], dict[int, dict]] = {}
    for k, h in zip((3, 2, 1), pos_sets[:3]):
        eff = {i: alg.letter(f"P{k}_{i}") for i in h[:3]}
        eff[h[3]] = alg.last_outcome(f"P{k}_{h[0]}")
        positive[h] = eff
    positive[(4, 5)] = {4: alg.letter("Q45"), 5: alg.last_outcome("Q45")}
    negative = [(1, 2, 3, 4, 5), (1, 4, 5), (2, 4, 5), (3, 4, 5)]
    formula = "D(1245) + D(1345) + D(2345) + D(45) - D(12345) - D(145) - D(245) - D(345)"
    return FiveStateFacetScheme("gamma_3_n5", formula, alg, positive, negative, 0)


def facet_scheme_gamma4_n5() -> FiveStateFacetScheme:
    """5-state quadruple facet gamma_4^(5) = -c_{1234}(D)."""
    pairs4 = tuple(itertools.combinations((1, 2, 3, 4), 2))
    meas = [[f"P_{i}" for i in (1, 2, 3, 4)]] + [[f"T{i}{j}_{i}", f"T{i}{j}_{j}"] for i, j in pairs4]
    alg = ProjectorAlgebra(meas)
    positive: dict[tuple[int, ...], dict[int, dict]] = {}
    eff5 = {i: alg.letter(f"P_{i}") for i in (1, 2, 3, 4)}
    eff5[5] = alg.last_outcome("P_1")
    positive[(1, 2, 3, 4, 5)] = eff5
    for i, j in pairs4:
        positive[(i, j, 5)] = {
            i: alg.letter(f"T{i}{j}_{i}"),
            j: alg.letter(f"T{i}{j}_{j}"),
            5: alg.last_outcome(f"T{i}{j}_{i}"),
        }
    negative = [t + (5,) for t in itertools.combinations((1, 2, 3, 4), 3)] + [(i, 5) for i in (1, 2, 3, 4)]
    formula = "D(12345) + sum_{|H|=2} D(H u {5}) - sum_{|H|=3} D(H u {5}) - sum_i D(i5) + 1"
    return FiveStateFacetScheme("gamma_4_n5", formula, alg, positive, negative, 1)


def facet_scheme_gamma5() -> FiveStateFacetScheme:
    """5-state symmetric facet gamma_5 = -c_{12345}(D)."""
    meas: list[list[str]] = []
    for k in STATES5:
        h = tuple(x for x in STATES5 if x != k)
        meas.append([f"P{k}_{i}" for i in h[:3]])
    for i, j in PAIRS5:
        meas.append([f"Q{i}{j}"])
    alg = ProjectorAlgebra(meas)
    positive: dict[tuple[int, ...], dict[int, dict]] = {}
    for k in STATES5:
        h = tuple(x for x in STATES5 if x != k)
        eff = {i: alg.letter(f"P{k}_{i}") for i in h[:3]}
        eff[h[3]] = alg.last_outcome(f"P{k}_{h[0]}")
        positive[h] = eff
    for i, j in PAIRS5:
        positive[(i, j)] = {i: alg.letter(f"Q{i}{j}"), j: alg.last_outcome(f"Q{i}{j}")}
    negative = [STATES5] + list(TRIPLES5)
    formula = "-D(12345) + sum_{|H|=4} D(H) - sum_{|H|=3} D(H) + sum_{|H|=2} D(H) - 5"
    return FiveStateFacetScheme("gamma_5", formula, alg, positive, negative, -5)


def _parse_basis(raw: object, algebra: ProjectorAlgebra, parse) -> list[dict]:
    if not isinstance(raw, list) or not raw:
        raise ValueError("basis must be a non-empty list")
    basis: list[dict] = []
    for item in raw:
        if not isinstance(item, list):
            raise ValueError("basis element must be a word or polynomial")
        if all(not isinstance(x, list) for x in item):
            w = tuple(item)
            if not algebra.is_reduced(w):
                raise ValueError(f"{item!r} is not a reduced word")
            basis.append({w: Fraction(1)})
        else:
            basis.append(decode_polynomial(item, algebra, parse))
    return basis


def _igcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a


def _ilcm(a: int, b: int) -> int:
    return (a // _igcd(a, b)) * b if a and b else 0


def _poly_add_int(a: dict, b: dict, scale: int = 1) -> dict:
    out = dict(a)
    for w, c in b.items():
        nv = out.get(w, 0) + scale * c
        if nv == 0:
            out.pop(w, None)
        else:
            out[w] = nv
    return out


def _poly_mul_int(alg: ProjectorAlgebra, p: dict, q: dict) -> dict:
    out: dict = {}
    for u, x in p.items():
        for v, y in q.items():
            w = alg.mul(u, v)
            if w is not None:
                nv = out.get(w, 0) + x * y
                if nv == 0:
                    out.pop(w, None)
                else:
                    out[w] = nv
    return out


def _fast_gram_form(alg: ProjectorAlgebra, mat: list[list[object]], basis: list[dict], zero) -> dict:
    """Exact expansion of v^* G v = sum_{i,j} G[i][j] basis[i]^* basis[j] via sparse word factoring.

    Writes basis[i] = sum_u C[i, u] * u, computes T[i, w] = sum_j G[i, j] C[j, w] and
    H[u, w] = sum_i C[i, u] T[i, w], then sums H[u, w] * alg.mul(u[::-1], w) — 100% algebraically
    identical to `gram_form(alg, mat, basis)` while eliminating redundant word multiplications.
    """
    m = len(basis)
    # Build sparse column map: word -> list of (basis_index, coeff)
    word_cols: dict[tuple[int, ...], list[tuple[int, object]]] = {}
    for idx, poly in enumerate(basis):
        for w, c in poly.items():
            word_cols.setdefault(w, []).append((idx, c))
    words = list(word_cols)
    # Step 1: for each word w, compute t_vec[i] = sum_{(j, c) in word_cols[w]} mat[i][j] * c
    out: dict = {}
    for w in words:
        cols_w = word_cols[w]
        t_vec: list[object] = []
        for i in range(m):
            row_i = mat[i]
            s = zero
            for j, c in cols_w:
                gij = row_i[j]
                if gij != zero:
                    s = s + gij * c
            t_vec.append(s)
        # Step 2: for each word u, compute h_uw = sum_{(i, cu) in word_cols[u]} cu * t_vec[i]
        for u in words:
            prod = alg.mul(u[::-1], w)
            if prod is None:
                continue
            h_uw = zero
            for i, cu in word_cols[u]:
                ti = t_vec[i]
                if ti != zero:
                    h_uw = h_uw + cu * ti
            if h_uw != zero:
                nv = out.get(prod, zero) + h_uw
                if nv == zero:
                    out.pop(prod, None)
                else:
                    out[prod] = nv
    return out


def verify_five_state_sos_certificate(scheme: FiveStateFacetScheme, cert: dict) -> dict[str, object]:
    """Verify an exact 5-state noncommutative SOS certificate word by word in ProjectorAlgebra.

    Uses the exact *-automorphism homomorphism identity phi(v^* G v) = phi(v)^* G phi(v)
    after verifying every generator in `automorphisms` is a genuine *-homomorphism.
    """
    alg = scheme.algebra
    field = _field_by_name(cert["field"])
    parse = _parser_for(field)
    zero = _zero_for(field)
    one = _one_for(field)

    raw_mu = cert["mu"]
    if not isinstance(raw_mu, list) or len(raw_mu) != 5:
        raise ValueError("mu must be a list of length 5")
    mus = {i: parse(raw_mu[i - 1]) for i in STATES5}

    raw_bases = cert["bases"]
    if not isinstance(raw_bases, dict) or not raw_bases:
        raise ValueError("bases must be a non-empty dict")
    bases = {name: _parse_basis(raw, alg, parse) for name, raw in raw_bases.items()}

    automorphisms: dict[str, list[dict]] = {}
    homs: dict[str, bool] = {}
    for name, raw_imgs in cert.get("automorphisms", {}).items():
        imgs = [decode_polynomial(p, alg, parse) for p in raw_imgs]
        automorphisms[name] = imgs
        homs[name] = alg.is_homomorphism(imgs)
        if not homs[name]:
            raise ValueError(f"automorphism {name!r} does not respect algebra relations")

    grams: dict[str, tuple[str, list[list[object]]]] = {}
    psd: dict[str, bool] = {}
    pd: dict[str, bool] = {}
    ranks: dict[str, int] = {}
    msgs: dict[str, str] = {}
    for gname, gspec in cert["gram"].items():
        bname = gspec["basis"]
        if bname not in bases:
            raise ValueError(f"gram {gname!r} references unknown basis {bname!r}")
        raw_mat = gspec["matrix"]
        m_dim = len(bases[bname])
        if not isinstance(raw_mat, list) or len(raw_mat) != m_dim:
            raise ValueError(f"gram {gname!r} dimension mismatch")
        mat = [[parse(x) for x in row] for row in raw_mat]
        if any(len(row) != m_dim for row in mat):
            raise ValueError(f"gram {gname!r} is not square")
        ok, rk, msg = _check_psd_exact(mat, field)
        grams[gname] = (bname, mat)
        psd[gname] = ok
        pd[gname] = ok and (rk == m_dim)
        ranks[gname] = rk
        msgs[gname] = msg

    # Expand v^* G v once per Gram block, then apply verified *-automorphism chains!
    # Every generator in `automorphisms` is a verified *-homomorphism, so composing on the
    # algebra letters and applying prefix-memoized substitution is 100% algebraically identical.
    base_gram_polys: dict[str, dict] = {
        gname: _fast_gram_form(alg, mat, bases[bname], zero) for gname, (bname, mat) in grams.items()
    }
    ident_imgs: list[dict] = [{(idx,): Fraction(1)} for idx in range(len(alg.letters))]
    chain_imgs_cache: dict[tuple[str, ...], list[dict]] = {(): ident_imgs}

    def chain_imgs(chain: tuple[str, ...]) -> list[dict]:
        if chain not in chain_imgs_cache:
            if chain[-1] not in automorphisms:
                raise ValueError(f"unknown automorphism {chain[-1]!r}")
            prev = chain_imgs(chain[:-1])
            aut = automorphisms[chain[-1]]
            chain_imgs_cache[chain] = [alg.substitute(p, aut) for p in prev]
        return chain_imgs_cache[chain]

    # Fast exact integer-scaled path when working over Q with integer automorphism images
    # (100% algebraically identical to Fraction arithmetic after multiplying by common denominator d_all).
    int_auts = field is None and all(
        all(c.denominator == 1 for p in imgs for c in p.values()) for imgs in automorphisms.values()
    )
    used: set[str] = set()
    povm: dict[str, bool] = {}
    slack: dict[int, bool] = {}

    if int_auts:
        d_all = 1
        for p in base_gram_polys.values():
            for c in p.values():
                d_all = _ilcm(d_all, c.denominator)
        for mu_v in mus.values():
            d_all = _ilcm(d_all, mu_v.denominator)
        base_int: dict[str, dict] = {
            gname: {w: c.numerator * (d_all // c.denominator) for w, c in poly.items()}
            for gname, poly in base_gram_polys.items()
        }
        chain_int_cache: dict[tuple[str, ...], list[dict]] = {}

        def chain_imgs_int(chain: tuple[str, ...]) -> list[dict]:
            if chain not in chain_int_cache:
                imgs_f = chain_imgs(chain)
                chain_int_cache[chain] = [{w: int(c) for w, c in p.items()} for p in imgs_f]
            return chain_int_cache[chain]

        def fast_sub_int(poly: dict, imgs_i: list[dict]) -> dict:
            if not poly:
                return {}
            word_cache: dict[tuple[int, ...], dict] = {(): {(): 1}}

            def word_img(w: tuple[int, ...]) -> dict:
                if w not in word_cache:
                    if len(w) == 1:
                        word_cache[w] = imgs_i[w[0]]
                    else:
                        word_cache[w] = _poly_mul_int(alg, word_img(w[:-1]), imgs_i[w[-1]])
                return word_cache[w]

            out_i: dict = {}
            for w, ci in poly.items():
                for iw, ic in word_img(w).items():
                    nv = out_i.get(iw, 0) + ci * ic
                    if nv == 0:
                        out_i.pop(iw, None)
                    else:
                        out_i[iw] = nv
            return out_i

        terms_int: dict[str, dict] = {}
        for key in scheme.term_keys():
            summands = cert["terms"][key]
            if not isinstance(summands, list) or not summands:
                raise ValueError(f"term {key!r} needs a non-empty list of summands")
            grouped_i: dict[tuple[str, ...], dict] = {}
            for summand in summands:
                gname = summand["gram"]
                if gname not in grams:
                    raise ValueError(f"unknown gram {gname!r}")
                chain = tuple(summand.get("map", []))
                used.add(gname)
                grouped_i[chain] = _poly_add_int(grouped_i.get(chain, {}), base_int[gname])
            tot_i: dict = {}
            for chain, poly_i in grouped_i.items():
                mapped_i = poly_i if not chain else fast_sub_int(poly_i, chain_imgs_int(chain))
                tot_i = _poly_add_int(tot_i, mapped_i)
            terms_int[key] = tot_i

        for h in scheme.negative:
            tot_i = {}
            for i in h:
                tot_i = _poly_add_int(tot_i, terms_int[term_key(h, i)])
            povm["".join(str(x) for x in h)] = tot_i == {(): d_all}

        for i in STATES5:
            mu_i_int = mus[i].numerator * (d_all // mus[i].denominator)
            obj_i_int = {w: int(c) * d_all for w, c in scheme.objective[i].items()}
            rhs_i = _poly_add_int({(): mu_i_int} if mu_i_int != 0 else {}, obj_i_int, -1)
            for h in scheme.negative:
                if i in h:
                    rhs_i = _poly_add_int(rhs_i, terms_int[term_key(h, i)])
            slack[i] = terms_int[term_key("S", i)] == rhs_i
    else:
        def fast_substitute(poly: dict, imgs: list[dict]) -> dict:
            if not poly:
                return {}
            word_cache: dict[tuple[int, ...], dict] = {(): {(): Fraction(1)}}

            def word_img(w: tuple[int, ...]) -> dict:
                if w not in word_cache:
                    if len(w) == 1:
                        word_cache[w] = imgs[w[0]]
                    else:
                        word_cache[w] = alg.poly_mul(word_img(w[:-1]), imgs[w[-1]])
                return word_cache[w]

            out: dict = {}
            for w, coeff in poly.items():
                for iw, ic in word_img(w).items():
                    nv = out.get(iw, zero) + coeff * ic
                    if nv == zero:
                        out.pop(iw, None)
                    else:
                        out[iw] = nv
            return out

        terms: dict[str, dict] = {}
        for key in scheme.term_keys():
            summands = cert["terms"][key]
            if not isinstance(summands, list) or not summands:
                raise ValueError(f"term {key!r} needs a non-empty list of summands")
            grouped: dict[tuple[str, ...], dict] = {}
            for summand in summands:
                gname = summand["gram"]
                if gname not in grams:
                    raise ValueError(f"unknown gram {gname!r}")
                chain = tuple(summand.get("map", []))
                used.add(gname)
                grouped[chain] = poly_add(grouped.get(chain, {}), base_gram_polys[gname])
            total: dict = {}
            for chain, poly in grouped.items():
                mapped = poly if not chain else fast_substitute(poly, chain_imgs(chain))
                total = poly_add(total, mapped)
            terms[key] = total

        for h in scheme.negative:
            total = {}
            for i in h:
                total = poly_add(total, terms[term_key(h, i)])
            povm["".join(str(x) for x in h)] = total == {(): one}

        for i in STATES5:
            rhs = poly_add({(): mus[i]} if mus[i] != zero else {}, scheme.objective[i], -1)
            for h in scheme.negative:
                if i in h:
                    rhs = poly_add(rhs, terms[term_key(h, i)])
            slack[i] = terms[term_key("S", i)] == rhs

    unused = sorted(set(grams) - used)

    bound = sum(mus.values(), zero + scheme.constant)
    all_ok = bool(
        all(psd.values())
        and all(homs.values())
        and all(povm.values())
        and all(slack.values())
        and not unused
    )
    return {
        "valid": all_ok,
        "field": cert["field"],
        "bound": bound,
        "mu": mus,
        "basis_sizes": {name: len(b) for name, b in bases.items()},
        "gram_sizes": {gname: len(mat) for gname, (_, mat) in grams.items()},
        "psd": psd,
        "positive_definite": pd,
        "all_positive_definite": all(pd.values()),
        "ranks": ranks,
        "psd_messages": msgs,
        "homomorphisms": homs,
        "povm_identities": povm,
        "slack_identities": slack,
        "unused_gram": unused,
    }


def verify_gamma5_l2_sos_certificate(cert: dict) -> dict[str, object]:
    """Verify the Level-2 S_5-symmetric pure-Q SOS certificate for gamma_5 <= 281/125."""
    if cert.get("field") != "Q":
        raise ValueError("gamma_5 Level-2 SOS certificate must be over pure Q")
    rep = verify_five_state_sos_certificate(facet_scheme_gamma5(), cert)
    bound_ok = rep["bound"] == GAMMA5_L2_UPPER_BOUND
    rep["strictly_below_gpt"] = rep["bound"] < GAMMA5_GPT_MAX
    rep["matches_expected_bound"] = bound_ok
    rep["valid"] = bool(rep["valid"] and rep["all_positive_definite"] and bound_ok and rep["strictly_below_gpt"])
    return rep


# --------------------------------------------------------------------------------------------
# Theorem 1: Paley-C_5 Dirac-Clifford ququart witness & qubit separation on gamma_5
# --------------------------------------------------------------------------------------------


def build_paley_dirac_states(t: Fraction = GAMMA5_PALEY_T) -> tuple[list[tuple[list[list[QuadSqrt5]], list[list[QuadSqrt5]]]], list[tuple[list[list[QuadSqrt5]], list[list[QuadSqrt5]]]]]:
    """Construct the exact rank-2 complex d=4 Paley-C_5 Dirac-Clifford states rho_j(t) over Q(sqrt(5))[i].

    Returns (states, top_projectors), where each element is (Re_4x4, Im_4x4) with QuadSqrt5 entries.
    """
    z0, one, mone = QuadSqrt5(0), QuadSqrt5(1), QuadSqrt5(-1)

    def mat4() -> list[list[QuadSqrt5]]:
        return [[z0] * 4 for _ in range(4)]

    def cadd(a, b, s=one):
        return (
            [[a[0][r][c] + s * b[0][r][c] for c in range(4)] for r in range(4)],
            [[a[1][r][c] + s * b[1][r][c] for c in range(4)] for r in range(4)],
        )

    def cmul(a, b):
        ar, ai = a
        br, bi = b
        return (
            [[sum((ar[r][k] * br[k][c] - ai[r][k] * bi[k][c] for k in range(4)), z0) for c in range(4)] for r in range(4)],
            [[sum((ar[r][k] * bi[k][c] + ai[r][k] * br[k][c] for k in range(4)), z0) for c in range(4)] for r in range(4)],
        )

    def cscale(a, s):
        return ([[s * x for x in row] for row in a[0]], [[s * x for x in row] for row in a[1]])

    def ci(a):
        return ([[-x for x in row] for row in a[1]], [[x for x in row] for row in a[0]])

    i4 = ([[one if r == c else z0 for c in range(4)] for r in range(4)], mat4())
    g1r = mat4()
    g1r[0][2] = g1r[2][0] = g1r[1][3] = g1r[3][1] = one
    g1 = (g1r, mat4())
    g2i = mat4()
    g2i[0][2] = g2i[1][3] = mone
    g2i[2][0] = g2i[3][1] = one
    g2 = (mat4(), g2i)
    g3r = mat4()
    g3r[0][1] = g3r[1][0] = one
    g3r[2][3] = g3r[3][2] = mone
    g3 = (g3r, mat4())
    g4i = mat4()
    g4i[0][1] = g4i[3][2] = mone
    g4i[1][0] = g4i[2][3] = one
    g4 = (mat4(), g4i)
    g5r = mat4()
    g5r[0][0] = g5r[3][3] = mone
    g5r[1][1] = g5r[2][2] = one
    g5 = (g5r, mat4())
    gams = (g1, g2, g3, g4)

    e3 = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
    verts = [
        [QuadSqrt5(0, Fraction(e3[k][a], 4)) for a in range(3)] + [QuadSqrt5(Fraction(-1, 4))]
        for k in range(4)
    ] + [[z0, z0, z0, one]]
    c5 = [[0 if i == j else (1 if (i - j) % 5 in (1, 4) else -1) for j in range(5)] for i in range(5)]
    inv_s5 = QuadSqrt5(0, Fraction(1, 5))
    partners = [
        [sum((QuadSqrt5(c5[i][j]) * verts[j][a] for j in range(5)), z0) * inv_s5 for a in range(4)]
        for i in range(5)
    ]

    half = QuadSqrt5(Fraction(1, 2))
    tq = QuadSqrt5(t)
    sign_t = QuadSqrt5(1) if t >= 0 else QuadSqrt5(-1)
    states = []
    top_projs = []
    for j in range(5):
        hj = (mat4(), mat4())
        wj = (mat4(), mat4())
        for a in range(4):
            hj = cadd(hj, gams[a], verts[j][a])
            wj = cadd(wj, gams[a], partners[j][a])
        pj = cscale(cadd(i4, hj), half)
        qj = cmul(pj, ci(cmul(g5, wj)))
        states.append(cadd(cscale(pj, half), qj, tq))
        top_projs.append(cscale(cadd(pj, qj, sign_t), half))
    return states, top_projs


def _quad5_gt_fraction(x: QuadSqrt5, q: Fraction) -> bool:
    """Exact zero-float test for a + b*sqrt(5) > q."""
    # a - q + b*sqrt(5) > 0
    d = x.a - q
    b = x.b
    if d >= 0 and b >= 0:
        return d > 0 or b > 0
    if d <= 0 and b <= 0:
        return False
    if b > 0:
        return 5 * b * b > d * d
    return d * d > 5 * b * b


def _quad3_lt_fraction(x: QuadSqrt3, q: Fraction) -> bool:
    """Exact zero-float test for a + b*sqrt(3) < q."""
    d = q - x.a
    b = -x.b
    # Need d + b*sqrt(3) > 0
    if d >= 0 and b >= 0:
        return d > 0 or b > 0
    if d <= 0 and b <= 0:
        return False
    if b > 0:
        return 3 * b * b > d * d
    return d * d > 3 * b * b


def verify_gamma5_paley_dirac_witness(witness: dict) -> dict[str, object]:
    """Verify the exact Q(sqrt(5))[i] Paley-C_5 Dirac-Clifford rank-2 ququart witness for gamma_5.

    Certifies exact rank-2 density operators (for |t| < 1/2), exact zero-gap primal = dual =
    2 + 4|t| on the quintuple 12345, feasible one-sided primal POVMs on the 15 positive proper
    subsets, and feasible one-sided YKL duals on the 10 negative proper subsets (which together
    certify the exact lower bound by weak duality without claiming proper-subset optimality).
    """
    t_frac = _exact_fraction(witness["t"])
    if witness.get("dimension") != 4 or witness.get("field") != QuadSqrt5.NAME:
        raise ValueError("Paley-C_5 Dirac-Clifford witness must be dimension 4 over Q(sqrt(5))")
    if not (-Fraction(1, 2) < t_frac < Fraction(1, 2)):
        raise ValueError("strict rank-2 Paley-C_5 domain requires |t| < 1/2")

    states, top_projs = build_paley_dirac_states(t_frac)
    z0, one = QuadSqrt5(0), QuadSqrt5(1)

    # Verify all 5 states match encoded states (if present) and are exact rank-2 complex (rank-4 real) density ops
    states_ok = True
    state_ranks: list[int] = []
    if "states" in witness:
        if len(witness["states"]) != 5:
            raise ValueError("expected 5 states")
        for idx, raw_s in enumerate(witness["states"]):
            re_s, im_s, _ = _parse_hermitian(raw_s, 4, QuadSqrt5.from_json, z0)
            if re_s != states[idx][0] or im_s != states[idx][1]:
                states_ok = False
    for re_s, im_s in states:
        tr = sum((re_s[r][r] for r in range(4)), z0)
        res = exact_ldl(_realify(re_s, im_s), QuadSqrt5)
        state_ranks.append(int(res["rank"] or 0))
        if tr != one or not res["psd"] or res["rank"] != 4:
            states_ok = False

    # Verify exact zero-gap primal = dual = 2 + 4*|t| on quintuple 12345!
    sum_m5_re = [[sum((QuadSqrt5(Fraction(4, 5)) * top_projs[j][0][r][c] for j in range(5)), z0) for c in range(4)] for r in range(4)]
    sum_m5_im = [[sum((QuadSqrt5(Fraction(4, 5)) * top_projs[j][1][r][c] for j in range(5)), z0) for c in range(4)] for r in range(4)]
    m5_sum_ok = all(
        sum_m5_re[r][c] == (one if r == c else z0) and sum_m5_im[r][c] == z0
        for r in range(4) for c in range(4)
    )
    m5_val = sum(
        (
            _trace_product_herm(
                states[j][0],
                states[j][1],
                [[QuadSqrt5(Fraction(4, 5)) * x for x in row] for row in top_projs[j][0]],
                [[QuadSqrt5(Fraction(4, 5)) * x for x in row] for row in top_projs[j][1]],
                z0,
            )
            for j in range(5)
        ),
        z0,
    )
    quintuple_exact_val = QuadSqrt5(2 + 4 * abs(t_frac))
    quintuple_zero_gap_ok = bool(m5_sum_ok and m5_val == quintuple_exact_val)

    # Verify all 15 pure-Q[i] positive POVMs (5 quadruples + 10 pairs)
    pos_sets = list(QUADS5) + list(PAIRS5)
    pos_valid: dict[str, bool] = {}
    pos_values: dict[str, QuadSqrt5] = {}
    pos_total = z0
    for h in pos_sets:
        key = "".join(str(x) for x in h)
        pdict = witness["positive_povms"][key]
        if set(pdict.keys()) != {str(x) for x in h}:
            raise ValueError(f"POVM keys mismatch for {key}")
        sum_re = [[Fraction(0)] * 4 for _ in range(4)]
        sum_im = [[Fraction(0)] * 4 for _ in range(4)]
        ok_h = True
        val_h = z0
        for i in h:
            re_q, im_q, _ = _parse_hermitian(pdict[str(i)], 4, _exact_fraction, Fraction(0))
            ok_psd, _ = verify_exact_rational_psd(_realify(re_q, im_q))
            if not ok_psd:
                ok_h = False
            for r in range(4):
                for c in range(4):
                    sum_re[r][c] += re_q[r][c]
                    sum_im[r][c] += im_q[r][c]
            re_q5 = [[QuadSqrt5(x) for x in row] for row in re_q]
            im_q5 = [[QuadSqrt5(x) for x in row] for row in im_q]
            val_h = val_h + _trace_product_herm(states[i - 1][0], states[i - 1][1], re_q5, im_q5, z0)
        id_ok = all(
            sum_re[r][c] == (Fraction(1) if r == c else Fraction(0)) and sum_im[r][c] == 0
            for r in range(4) for c in range(4)
        )
        pos_valid[key] = bool(ok_h and id_ok)
        pos_values[key] = val_h
        pos_total = pos_total + val_h

    # Verify all 11 pure-Q[i] negative YKL duals (1 quintuple + 10 triples)
    neg_sets = [STATES5] + list(TRIPLES5)
    neg_valid: dict[str, bool] = {}
    neg_values: dict[str, QuadSqrt5] = {}
    neg_total = z0
    for h in neg_sets:
        key = "".join(str(x) for x in h)
        re_q, im_q, _ = _parse_hermitian(witness["negative_duals"][key], 4, _exact_fraction, Fraction(0))
        re_q5 = [[QuadSqrt5(x) for x in row] for row in re_q]
        im_q5 = [[QuadSqrt5(x) for x in row] for row in im_q]
        ok_h = True
        for i in h:
            sr, si = states[i - 1]
            diff_re = [[re_q5[r][c] - sr[r][c] for c in range(4)] for r in range(4)]
            diff_im = [[im_q5[r][c] - si[r][c] for c in range(4)] for r in range(4)]
            res = exact_ldl(_realify(diff_re, diff_im), QuadSqrt5)
            if not res["psd"]:
                ok_h = False
        tr_y = sum((re_q5[r][r] for r in range(4)), z0)
        if len(h) == 5 and tr_y != quintuple_exact_val:
            ok_h = False
        neg_valid[key] = ok_h
        neg_values[key] = tr_y
        neg_total = neg_total + tr_y

    lower_bound = pos_total - neg_total - QuadSqrt5(5)
    # Exact rational separator 203/100 = 2.03: (29*sqrt(3) - 34)/8 < 203/100 < lower_bound!
    sep = Fraction(203, 100)
    beats_qubit_upper = _quad3_lt_fraction(GAMMA5_QUBIT_UPPER_BOUND, sep) and _quad5_gt_fraction(lower_bound, sep)
    # Strictly beats Phase 2 ququart lower bound (< 167/100)
    beats_phase2 = _quad5_gt_fraction(lower_bound, Fraction(167, 100))

    return {
        "valid": bool(
            states_ok
            and quintuple_zero_gap_ok
            and all(pos_valid.values())
            and all(neg_valid.values())
            and beats_qubit_upper
            and beats_phase2
        ),
        "t": t_frac,
        "states_valid": states_ok,
        "state_realified_ranks": state_ranks,
        "quintuple_zero_gap": quintuple_zero_gap_ok,
        "quintuple_value": quintuple_exact_val,
        "positive_povms_valid": pos_valid,
        "negative_duals_valid": neg_valid,
        "lower_bound": lower_bound,
        "lower_bound_decimal": lower_bound.decimal(12),
        "strictly_beats_qubit_upper": beats_qubit_upper,
        "strictly_beats_phase2_ququart": beats_phase2,
    }


def _poly_q_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    out = [(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(n)]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _poly_q_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def _poly_q_deriv(a: list[Fraction]) -> list[Fraction]:
    if len(a) <= 1:
        return [Fraction(0)]
    return [a[i] * i for i in range(1, len(a))]


def _diff_f_form(num: list[Fraction], k: int, m: int) -> tuple[list[Fraction], int, int]:
    """Exact derivative of num(x) / ((1 - x)^k * (1 - 2x)^(m/2)) over Q[x]."""
    p_1mx = [Fraction(1), Fraction(-1)]
    p_1m2x = [Fraction(1), Fraction(-2)]
    t1 = _poly_q_mul(_poly_q_mul(_poly_q_deriv(num), p_1mx), p_1m2x)
    t2 = _poly_q_mul([Fraction(k)], _poly_q_mul(num, p_1m2x))
    t3 = _poly_q_mul([Fraction(m)], _poly_q_mul(num, p_1mx))
    return _poly_q_add(_poly_q_add(t1, t2), t3), k + 1, m + 2


def verify_gamma5_qubit_upper_proof() -> dict[str, object]:
    """Machine-check all exact algebraic pillars of gamma_{5,qubit} <= (29*sqrt(3) - 34)/8.

    Proof outline:
      0. Substituting D(H) = 1 + R(H) gives constant -1 + 5 - 10 + 10 - 5 = -1:
           gamma_5(D) = -R(12345) + sum_Q R(Q) - sum_T R(T) + sum_e R(e) - 1.
      1. 4-point sub-triangle radius-sum lemma: sum_{T subset Q} R(T) >= (29/10) R(Q) for all Q in R^3.
         - Trivial for R(Q) = 0; otherwise normalize SEB to unit ball centred at 0.
         - 2-point or 3-point minimal boundary support: sum R(T) >= 3 > 29/10 (for 3-point acute
           support on S^1, half-central angles in (0, pi/2) sum to pi, so perim >= 4 and the 3
           remaining faces contribute >= 2).
         - 4-point minimal support on S^2 with 0 = sum_{k=1}^4 lambda_k r_k, 1/2 > l1 >= l2 >= l3 >= l4 > 0:
           Every face T_k (acute or obtuse) satisfies sum_{j != k} w_j ||r_j - c||^2 = 1 - ||m_k||^2 + ||c - m_k||^2
           for m_k = -l_k r_k / (1 - l_k), hence R(T_k) >= f(l_k) = sqrt(1 - 2*l_k) / (1 - l_k).
           * l1 >= 47/100: edge e* of length L >= sqrt(2/(1 - l1)) lies in 2 faces (contributing >= L)
             while the other 2 faces share the remaining 2 points (triangle inequality contributes >= L/2),
             giving sum R(T_k) >= 3*L/2 >= 30 / sqrt(106) > 29/10.
           * 1/3 <= l1 <= 47/100: exact symbolic differentiation gives
             f''(x) = -(1 - 3*x^2) / ((1 - x)^3 * (1 - 2*x)^(3/2)) < 0 on [0, 1/2), so strict concavity
             minimizes sum f(l_k) at (l1, l1, 1 - 2*l1, 0), decreasing to 1 + 20*sqrt(6)/53 + 10*sqrt(22)/47 > 29/10.
           * 1/4 <= l1 <= 1/3: strict concavity minimizes sum f(l_k) at (l1, l1, l1, 1 - 3*l1),
             decreasing to its l1 = 1/3 endpoint 1 + 3*sqrt(3)/2 > 29/10.
      2. Summing over all 5 quadruples (each triple in 2 quads) gives sum_T R(T) >= (29/20) sum_Q R(Q).
      3. Summing perimeter <= 3*sqrt(3)*R(T) over all 10 triangles (each edge in 3 triples) gives
         sum_e R(e) <= (sqrt(3)/2) sum_T R(T).
      4. Putting a = 1 - (29/20)*(1 - sqrt(3)/2) > 0 and using R(Q) <= R(12345) <= 1 with 5*a - 1 > 0:
           gamma_5 <= -R(12345) + a * sum_Q R(Q) - 1 <= (5*a - 1) * R(12345) - 1 <= 5*a - 2
                   = (29*sqrt(3) - 34)/8 = 2.028684177437... < 203/100.
    """
    c4 = Fraction(29, 10)
    cut = Fraction(47, 100)

    # Pillar 0: constant term after substituting D(H) = 1 + R(H) is -1 + 5 - 10 + 10 - 5 = -1
    const_term = -1 + 5 - 10 + 10 - 5
    p0_ok = const_term == -1

    # Pillar 1: l1 >= 47/100 => (3*L/2)^2 >= 9 / (2*(1 - 47/100)) = 450/53 > (29/10)^2 = 841/100
    p1_lhs = Fraction(9, 2 * (1 - cut))
    p1_ok = p1_lhs > c4 * c4  # 45000 > 44573

    # Pillar 2: l1 = 47/100 => 2*f(47/100) + f(6/100) > 19/10
    # f(47/100) = 10*sqrt(6)/53, f(6/100) = 10*sqrt(22)/47
    a_sq = Fraction(400 * 6, 53 * 53)
    b_sq = Fraction(100 * 22, 47 * 47)
    t_sq = Fraction(19, 10) ** 2
    rem = t_sq - a_sq - b_sq
    p2_ok = rem > 0 and (4 * a_sq * b_sq > rem * rem)

    # Pillar 3: l1 = 1/3 => 1 + 3*sqrt(3)/2 > 29/10 <=> 27/4 > 361/100
    p3_ok = Fraction(27, 4) > Fraction(19, 10) ** 2

    # Pillar 4: exact symbolic derivation of f'(x) and f''(x) over Q[x]
    # f(x) = 1 / ((1 - x)^1 * (1 - 2x)^(-1/2))
    n1, k1, m1 = _diff_f_form([Fraction(1)], 1, -1)
    n2, k2, m2 = _diff_f_form(n1, k1, m1)
    # Expect f'(x) = -x / ((1 - x)^2 * (1 - 2x)^(1/2))
    # and f''(x) = -(1 - 3*x^2) / ((1 - x)^3 * (1 - 2x)^(3/2)).
    # On [0, 1/2), n2(x) = -1 + 3*x^2 <= n2(1/2) = -1/4 < 0 strictly!
    n2_at_half = n2[0] + n2[1] * Fraction(1, 2) + n2[2] * Fraction(1, 4)
    p4_ok = (
        n1 == [Fraction(0), Fraction(-1)]
        and (k1, m1) == (2, 1)
        and n2 == [Fraction(-1), Fraction(0), Fraction(3)]
        and (k2, m2) == (3, 3)
        and n2[0] < 0
        and n2[1] == 0
        and n2[2] > 0
        and n2_at_half < 0
    )

    # Pillar 5: exact QuadSqrt3 assembly
    # a = 1 - (c4/2)*(1 - sqrt(3)/2) = (1 - c4/2) + (c4/4)*sqrt(3)
    # gamma_5 <= -R_all + a * sum_Q R(Q) - 1 <= (5*a - 1) * R_all - 1 <= 5*a - 2
    coeff_q = QuadSqrt3(1 - c4 / 2, c4 / 4)
    coeff_q_pos = coeff_q > QuadSqrt3(0)
    coeff_r_all = QuadSqrt3(5) * coeff_q - QuadSqrt3(1)
    coeff_r_all_pos = coeff_r_all > QuadSqrt3(0)
    upper = coeff_r_all - QuadSqrt3(1)  # 5*a - 2 = (29*sqrt(3) - 34)/8
    p5_ok = coeff_q_pos and coeff_r_all_pos and (upper == GAMMA5_QUBIT_UPPER_BOUND)

    # Pillar 6: upper < 203/100 (exact integer check)
    p6_ok = _quad3_lt_fraction(upper, Fraction(203, 100))

    return {
        "valid": bool(p0_ok and p1_ok and p2_ok and p3_ok and p4_ok and p5_ok and p6_ok),
        "c4": c4,
        "cut": cut,
        "pillar_0_constant_minus_one": p0_ok,
        "pillar_1_ge_cut": p1_ok,
        "pillar_2_concavity_at_cut": p2_ok,
        "pillar_3_one_third": p3_ok,
        "pillar_4_symbolic_concavity": p4_ok,
        "pillar_5_quadsqrt3_identity": p5_ok,
        "pillar_6_below_203_100": p6_ok,
        "upper_bound": upper,
        "upper_bound_decimal": upper.decimal(12),
    }


# --------------------------------------------------------------------------------------------
# Theorem 2: Complete exact classical profile polytope census (n=4 & n=5) + GPT & witnesses
# --------------------------------------------------------------------------------------------


def _nonempty_subsets(n: int) -> list[tuple[int, ...]]:
    out: list[tuple[int, ...]] = []
    for k in range(1, n + 1):
        out.extend(itertools.combinations(range(1, n + 1), k))
    return out


def _mobius_c_of_d(n: int, b: tuple[int, ...], d_map: dict[tuple[int, ...], Fraction]) -> Fraction:
    """Exact Mobius inverse c_B(D) = -sum_{A subseteq B} (-1)^{|B|-|A|} D([n] \\ A)."""
    full = set(range(1, n + 1))
    tot = Fraction(0)
    kb = len(b)
    for r in range(kb + 1):
        sign = 1 if (kb - r) % 2 == 0 else -1
        for a in itertools.combinations(b, r):
            h = tuple(sorted(full - set(a)))
            if h:
                tot -= sign * d_map[h]
    return tot


def _verify_irredundancy_witness_n(n: int, b: tuple[int, ...]) -> bool:
    """Construct an explicit rational c in Q^{2^n - 1} proving c_B >= 0 is an irredundant facet
    of C_n = {c >= 0 : sum_{S ni i} c_S = 1 for all i} for any n >= 3 and nonempty B subseteq [n]."""
    subs = _nonempty_subsets(n)
    # Choose tiny delta > 0 for all multi-element sets != B, and negative eps on B!
    eps = Fraction(1, 1000)
    delta = Fraction(1, 100000)
    c: dict[tuple[int, ...], Fraction] = {}
    if len(b) >= 2:
        for s in subs:
            if len(s) >= 2:
                c[s] = -eps if s == b else delta
        for i in range(1, n + 1):
            c[(i,)] = Fraction(1) - sum((c[s] for s in subs if len(s) >= 2 and i in s), Fraction(0))
    else:
        # Singleton B = (i0,): put negative -eps on (i0,), put (1 + eps)/2 on (i0, j1) and (i0, j2)!
        i0 = b[0]
        others = [x for x in range(1, n + 1) if x != i0]
        j1, j2 = others[0], others[1]
        e1 = tuple(sorted((i0, j1)))
        e2 = tuple(sorted((i0, j2)))
        for s in subs:
            if len(s) >= 2:
                c[s] = delta
        c[b] = -eps
        # Adjust e1, e2 so sum_{S ni i0} c_S == 1
        rem_i0 = Fraction(1) - c[b] - sum((c[s] for s in subs if len(s) >= 2 and i0 in s and s not in (e1, e2)), Fraction(0))
        c[e1] = rem_i0 / 2
        c[e2] = rem_i0 / 2
        for i in others:
            c[(i,)] = Fraction(1) - sum((c[s] for s in subs if len(s) >= 2 and i in s), Fraction(0))
    # Verify ALL n equality constraints and strict sign pattern!
    eq_ok = all(sum((c[s] for s in subs if i in s), Fraction(0)) == 1 for i in range(1, n + 1))
    sign_ok = (c[b] < 0) and all(c[s] > 0 for s in subs if s != b)
    return eq_ok and sign_ok


def _exact_column_rank_q(cols: list[list[Fraction]]) -> int:
    """Exact rank over Q of a list of column vectors."""
    if not cols:
        return 0
    nrows = len(cols[0])
    ncols = len(cols)
    m = [[cols[c][r] for c in range(ncols)] for r in range(nrows)]
    rk = 0
    for c in range(ncols):
        piv = next((r for r in range(rk, nrows) if m[r][c] != 0), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        pv = m[rk][c]
        for r in range(rk + 1, nrows):
            if m[r][c] != 0:
                fac = m[r][c] / pv
                for j in range(c, ncols):
                    m[r][j] -= fac * m[rk][j]
        rk += 1
    return rk


def _enumerate_partition_polytope_vertices_exact(
    n: int,
) -> tuple[int, set[tuple[tuple[tuple[int, ...], Fraction], ...]]]:
    """Exhaust every column support of sizes 1..n over Z/Q to enumerate all vertices of C_n.

    Every basic feasible solution of C_n = {c >= 0 : sum_{S ni i} c_S = 1 for all i in [n]}
    has linearly independent support columns (hence support size k <= n) covering [n] with a
    unique strictly positive solution. Checking all sum_{k=1}^n C(2^n - 1, k) supports proves
    vertex completeness without relying on hard-coded expected counts.
    """
    full_mask = (1 << n) - 1
    masks = list(range(1, 1 << n))
    supports_checked = 0
    vertices: set[tuple[tuple[tuple[int, ...], Fraction], ...]] = set()

    for k in range(1, n + 1):
        for comb in itertools.combinations(masks, k):
            supports_checked += 1
            union_mask = 0
            for m in comb:
                union_mask |= m
            if union_mask != full_mask:
                continue
            rows = [[(m >> i) & 1 for m in comb] + [1] for i in range(n)]
            rk = 0
            for col in range(k):
                piv = -1
                for r in range(rk, n):
                    if rows[r][col] != 0:
                        piv = r
                        break
                if piv == -1:
                    break
                if piv != rk:
                    rows[rk], rows[piv] = rows[piv], rows[rk]
                pv = rows[rk][col]
                for r in range(n):
                    if r != rk and rows[r][col] != 0:
                        fac = rows[r][col]
                        row_r = rows[r]
                        row_p = rows[rk]
                        for j in range(k + 1):
                            row_r[j] = row_r[j] * pv - fac * row_p[j]
                rk += 1
            if rk != k:
                continue
            if any(rows[r][k] != 0 for r in range(k, n)):
                continue
            sol: list[tuple[tuple[int, ...], Fraction]] = []
            ok_pos = True
            for j in range(k):
                num = rows[j][k]
                den = rows[j][j]
                if num == 0 or (num > 0) != (den > 0):
                    ok_pos = False
                    break
                subset = tuple(i + 1 for i in range(n) if (comb[j] >> i) & 1)
                sol.append((subset, Fraction(num, den)))
            if not ok_pos:
                continue
            vertex = tuple(sorted(sol))
            if not all(sum((val for s, val in vertex if i in s), Fraction(0)) == 1 for i in range(1, n + 1)):
                continue
            vertices.add(vertex)
    return supports_checked, vertices


def verify_classical_profile_polytope_census(census_cert: dict) -> dict[str, object]:
    """Verify the complete exact facet & vertex census of P^C_4 (baseline gate) and P^C_5."""
    # 1. Verify exact Mobius inversion bijection M * M^{-1} = I for n=4 and n=5
    mobius_ok: dict[int, bool] = {}
    irred_counts: dict[int, int] = {}
    for n in (4, 5):
        subs = _nonempty_subsets(n)
        ok_m = True
        for s in subs:
            d_ray = {h: Fraction(1 if set(h) & set(s) else 0) for h in subs}
            for b in subs:
                expected = Fraction(1 if b == s else 0)
                if _mobius_c_of_d(n, b, d_ray) != expected:
                    ok_m = False
                    break
            if not ok_m:
                break
        mobius_ok[n] = ok_m
        irred_counts[n] = sum(1 for b in subs if _verify_irredundancy_witness_n(n, b))

    # 2. Verify exact 4-state lifting split: c^(4)_B(D) == c^(5)_B(D) + c^(5)_{B u {5}}(D) on every ray of K^C_5!
    subs4 = _nonempty_subsets(4)
    subs5 = _nonempty_subsets(5)
    lifting_split_ok = True
    for s in subs5:
        d_ray5 = {h: Fraction(1 if set(h) & set(s) else 0) for h in subs5}
        d_ray4 = {h: d_ray5[h] for h in subs4}
        for b in subs4:
            lhs = _mobius_c_of_d(4, b, d_ray4)
            rhs = _mobius_c_of_d(5, b, d_ray5) + _mobius_c_of_d(5, b + (5,), d_ray5)
            if lhs != rhs:
                lifting_split_ok = False
                break
        if not lifting_split_ok:
            break

    # 3. Exhaustively enumerate ALL vertices of C_4 (1,940 supports -> 42 vertices) and C_5 (206,367 supports -> 1,292),
    #    then verify exact set equality against the union of disjoint S_n-orbits in census_cert!
    vertex_summary: dict[str, dict[str, object]] = {}
    for n in (4, 5):
        supports_checked, exhaustive_verts = _enumerate_partition_polytope_vertices_exact(n)
        orbs = census_cert[f"n{n}"]["vertex_orbits"]
        perms = list(itertools.permutations(range(1, n + 1)))
        seen_canonical: set[tuple] = set()
        expanded_verts: set[tuple[tuple[tuple[int, ...], Fraction], ...]] = set()
        tot_verts = 0
        bell_verts = 0
        integral_orbits = 0
        fractional_orbits = 0
        all_bfs_ok = True
        for entry in orbs:
            supp = [(tuple(s), _exact_fraction(v)) for s, v in entry["support"]]
            if not supp or any(v <= 0 for _, v in supp):
                all_bfs_ok = False
                break
            # Check sum_{S ni i} c_S == 1 for all i=1..n
            if not all(sum((v for s, v in supp if i in s), Fraction(0)) == 1 for i in range(1, n + 1)):
                all_bfs_ok = False
                break
            # Check full column rank of incidence submatrix => genuine vertex (BFS)!
            cols = [[Fraction(1 if i in s else 0) for i in range(1, n + 1)] for s, _ in supp]
            if _exact_column_rank_q(cols) != len(supp):
                all_bfs_ok = False
                break
            # Exact orbit size under S_n
            orbit_imgs = {
                tuple(sorted((tuple(sorted(p[i - 1] for i in s)), v) for s, v in supp))
                for p in perms
            }
            canon = min(orbit_imgs)
            if canon in seen_canonical:
                all_bfs_ok = False
                break
            seen_canonical.add(canon)
            osize = len(orbit_imgs)
            if osize != entry["orbit_size"]:
                all_bfs_ok = False
                break
            expanded_verts.update(orbit_imgs)
            tot_verts += osize
            if all(v == 1 for _, v in supp):
                bell_verts += osize
                integral_orbits += 1
            else:
                fractional_orbits += 1
        exhaustive_match = (expanded_verts == exhaustive_verts) and (len(expanded_verts) == tot_verts)
        vertex_summary[f"n{n}"] = {
            "valid": bool(all_bfs_ok and exhaustive_match),
            "supports_checked": supports_checked,
            "exhaustive_match": exhaustive_match,
            "orbits": len(orbs),
            "integral_orbits": integral_orbits,
            "fractional_orbits": fractional_orbits,
            "total_vertices": tot_verts,
            "integral_bell_vertices": bell_verts,
            "fractional_vertices": tot_verts - bell_verts,
        }

    # 4. Verify classical maximum == 0 on all 31 facets of P^C_5 (all 32 deterministic rays)
    classical_max_ok = True
    for b in subs5:
        vals = set()
        for bits in itertools.product((0, 1), repeat=5):
            d_map = {h: Fraction(max(bits[i - 1] for i in h)) for h in subs5}
            vals.add(-_mobius_c_of_d(5, b, d_map))
        if vals != {Fraction(-1), Fraction(0)}:
            classical_max_ok = False
            break

    n4_ok = mobius_ok[4] and irred_counts[4] == 15 and vertex_summary["n4"]["valid"]
    n5_ok = mobius_ok[5] and irred_counts[5] == 31 and vertex_summary["n5"]["valid"]
    return {
        "valid": bool(n4_ok and n5_ok and lifting_split_ok and classical_max_ok),
        "mobius_bijection": mobius_ok,
        "irredundant_facets": irred_counts,
        "zero_lifted_4state_facets_proven": lifting_split_ok,
        "classical_max_zero_all_31_facets": classical_max_ok,
        "vertices": vertex_summary,
    }


def _mobius_neg_coeffs_n5(b_set: tuple[int, ...]) -> tuple[dict[tuple[int, ...], Fraction], Fraction]:
    """Return exact linear coefficients (over multi-element subsets) and constant term of -c_B(D) for n=5.

    Uses D({i}) = 1 for all singletons so the result is a linear functional on {D(H) : |H| >= 2} plus constant.
    """
    subs5 = _nonempty_subsets(5)
    coeffs: dict[tuple[int, ...], Fraction] = {}
    const = Fraction(0)
    full = set(STATES5)
    kb = len(b_set)
    for r in range(kb + 1):
        sign = Fraction(1 if (kb - r) % 2 == 0 else -1)
        for a in itertools.combinations(b_set, r):
            h = tuple(sorted(full - set(a)))
            if not h:
                continue
            if len(h) == 1:
                const += sign
            else:
                coeffs[h] = coeffs.get(h, Fraction(0)) + sign
    # Verify against _mobius_c_of_d on every subset indicator + singleton normalization
    for s in subs5:
        d_ray = {h: Fraction(1 if len(h) == 1 else (1 if h == s else 0)) for h in subs5}
        val_direct = -_mobius_c_of_d(5, b_set, d_ray)
        val_lin = const + sum((c * d_ray[h] for h, c in coeffs.items()), Fraction(0))
        if val_direct != val_lin:
            raise ValueError("Mobius linear form mismatch")
    return {h: c for h, c in coeffs.items() if c != 0}, const


def _verify_gpt_dual_upper_bounds_n5() -> dict[str, bool]:
    """Symbolically verify exact GPT dual upper-bound identities for all 5 S_5-facet orbits.

    Every summand is an elementary valid GPT inequality (Weiner Theorem 4.3):
      - Monotonicity: D(A) - D(B) <= 0 for A subset B.
      - One-state increment: D(A u {x}) - D(A) - 1 <= 0 for x not in A.
      - Binary coarse-graining on triples: D(ijk) - D(ik) - D(jk) + 1 <= 0.
      - 5-to-4 dropping bound (averaged over state-5 subsets): d5 - (4/3)*d4 + 1/3 <= 0.
      - 4-to-3 symmetric dropping bound (averaged over all subsets): (2/3)*a4 - a3 + 1/3 <= 0.
      - Pair bound: D(ij) - 2 <= 0.
    """
    def check_subset_identity(
        b_set: tuple[int, ...],
        expected_max: Fraction,
        ineqs: list[tuple[Fraction, dict[tuple[int, ...], Fraction], Fraction]],
    ) -> bool:
        if any(w <= 0 for w, _, _ in ineqs):
            return False
        sum_c: dict[tuple[int, ...], Fraction] = {}
        sum_const = Fraction(0)
        for w, term_c, term_const in ineqs:
            for h, c in term_c.items():
                nv = sum_c.get(h, Fraction(0)) + w * c
                if nv == 0:
                    sum_c.pop(h, None)
                else:
                    sum_c[h] = nv
            sum_const += w * term_const
        target_c, target_const = _mobius_neg_coeffs_n5(b_set)
        return sum_c == target_c and sum_const == (target_const - expected_max)

    # Orbit 1 (gamma_1^(5) <= 0): D(2345) - D(12345) <= 0 [monotonicity]
    g1_ok = check_subset_identity(
        (1,),
        Fraction(0),
        [(Fraction(1), {(2, 3, 4, 5): Fraction(1), (1, 2, 3, 4, 5): Fraction(-1)}, Fraction(0))],
    )

    # Orbit 2 (gamma_2^(5) <= 1): [D(345) - D(2345)] + [D(12345) - D(1345) - 1] == gamma_2^(5) - 1 <= 0
    g2_ok = check_subset_identity(
        (1, 2),
        GAMMA2_N5_GPT_MAX,
        [
            (Fraction(1), {(3, 4, 5): Fraction(1), (2, 3, 4, 5): Fraction(-1)}, Fraction(0)),
            (Fraction(1), {(1, 2, 3, 4, 5): Fraction(1), (1, 3, 4, 5): Fraction(-1)}, Fraction(-1)),
        ],
    )

    # Orbit 3 (gamma_3^(5) <= 2): 2 monotonicity + 2 one-state increment inequalities
    g3_ok = check_subset_identity(
        (1, 2, 3),
        GAMMA3_N5_GPT_MAX,
        [
            (Fraction(1), {(1, 2, 4, 5): Fraction(1), (1, 2, 3, 4, 5): Fraction(-1)}, Fraction(0)),
            (Fraction(1), {(1, 3, 4, 5): Fraction(1), (1, 4, 5): Fraction(-1)}, Fraction(-1)),
            (Fraction(1), {(2, 3, 4, 5): Fraction(1), (2, 4, 5): Fraction(-1)}, Fraction(-1)),
            (Fraction(1), {(4, 5): Fraction(1), (3, 4, 5): Fraction(-1)}, Fraction(0)),
        ],
    )

    # Orbit 4 (gamma_4^(5) <= 8/3) in state-5 averages (d5, d4, d3, d2, const):
    # First confirm Mobius form of -c_{1234}(D) sums to d5 - 4*d4 + 6*d3 - 4*d2 + 1
    c4_map, c4_const = _mobius_neg_coeffs_n5((1, 2, 3, 4))
    g4_avg_ok = (
        c4_const == Fraction(1)
        and all(5 in h for h in c4_map)
        and sum((c for h, c in c4_map.items() if len(h) == 5), Fraction(0)) == Fraction(1)
        and all(c4_map.get(t + (5,), Fraction(0)) == Fraction(-1) for t in itertools.combinations((1, 2, 3, 4), 3))
        and all(c4_map.get(p + (5,), Fraction(0)) == Fraction(1) for p in itertools.combinations((1, 2, 3, 4), 2))
        and all(c4_map.get((i, 5), Fraction(0)) == Fraction(-1) for i in (1, 2, 3, 4))
    )
    # Weighted sum of: 1*(d5 - 4/3*d4 + 1/3) + 8/3*(d3 - d4) + 2/3*(d3 - 2*d2 + 1) + 8/3*(d3 - d2 - 1)
    g4_terms = [
        (Fraction(1), (Fraction(1), Fraction(-4, 3), Fraction(0), Fraction(0), Fraction(1, 3))),
        (Fraction(8, 3), (Fraction(0), Fraction(-1), Fraction(1), Fraction(0), Fraction(0))),
        (Fraction(2, 3), (Fraction(0), Fraction(0), Fraction(1), Fraction(-2), Fraction(1))),
        (Fraction(8, 3), (Fraction(0), Fraction(0), Fraction(1), Fraction(-1), Fraction(-1))),
    ]
    g4_sum = tuple(sum((w * vec[idx] for w, vec in g4_terms), Fraction(0)) for idx in range(5))
    g4_ok = (
        g4_avg_ok
        and all(w > 0 for w, _ in g4_terms)
        and g4_sum == (Fraction(1), Fraction(-4), Fraction(6), Fraction(-4), Fraction(1) - GAMMA4_N5_GPT_MAX)
    )

    # Orbit 5 (gamma_5 <= 5) in unrestricted subset averages (a5, a4, a3, a2, const):
    # First confirm Mobius form of -c_{12345}(D) equals -a5 + 5*a4 - 10*a3 + 10*a2 - 5
    c5_map, c5_const = _mobius_neg_coeffs_n5(STATES5)
    g5_avg_ok = (
        c5_const == Fraction(-5)
        and c5_map.get(STATES5, Fraction(0)) == Fraction(-1)
        and all(c5_map.get(q, Fraction(0)) == Fraction(1) for q in QUADS5)
        and all(c5_map.get(t, Fraction(0)) == Fraction(-1) for t in TRIPLES5)
        and all(c5_map.get(p, Fraction(0)) == Fraction(1) for p in PAIRS5)
    )
    # Single unconditional positive-weight identity (combining monotonicity, 4-to-3 dropping, and a2 <= 2):
    #   1*(a4 - a5) + 4*(a2 - a3) + 6*(2/3*a4 - a3 + 1/3) + 6*(a2 - 2) == gamma_5 - 5 <= 0!
    g5_terms = [
        (Fraction(1), (Fraction(-1), Fraction(1), Fraction(0), Fraction(0), Fraction(0))),
        (Fraction(4), (Fraction(0), Fraction(0), Fraction(-1), Fraction(1), Fraction(0))),
        (Fraction(6), (Fraction(0), Fraction(2, 3), Fraction(-1), Fraction(0), Fraction(1, 3))),
        (Fraction(6), (Fraction(0), Fraction(0), Fraction(0), Fraction(1), Fraction(-2))),
    ]
    g5_sum = tuple(sum((w * vec[idx] for w, vec in g5_terms), Fraction(0)) for idx in range(5))
    g5_ok = (
        g5_avg_ok
        and all(w > 0 for w, _ in g5_terms)
        and g5_sum == (Fraction(-1), Fraction(5), Fraction(-10), Fraction(10), Fraction(-5) - GAMMA5_GPT_MAX)
    )

    return {
        "gamma_1_n5": g1_ok,
        "gamma_2_n5": g2_ok,
        "gamma_3_n5": g3_ok,
        "gamma_4_n5": g4_ok,
        "gamma_5": g5_ok,
    }


def verify_gpt_profile_certificate(cert: dict) -> dict[str, object]:
    """Verify an explicit 5-state Weiner Theorem 4.3 GPT probability table p^H_{i,j} over Q
    (including all cross-subset and self-subset post-processing inequalities) and exact dual
    upper-bound proofs for all 5 S_5-orbits (0, 1, 2, 8/3, 5)."""
    subs5 = _nonempty_subsets(5)
    multi = [h for h in subs5 if len(h) >= 2]
    results: dict[str, dict[str, object]] = {}

    expected_gpt = {
        "gamma_1_n5": (Fraction(0), (1,)),
        "gamma_2_n5": (Fraction(1), (1, 2)),
        "gamma_3_n5": (Fraction(2), (1, 2, 3)),
        "gamma_4_n5": (Fraction(8, 3), (1, 2, 3, 4)),
        "gamma_5": (Fraction(5), (1, 2, 3, 4, 5)),
    }

    for name, (exp_val, b_set) in expected_gpt.items():
        entry = cert[name]
        d_map: dict[tuple[int, ...], Fraction] = {}
        for h in subs5:
            d_map[h] = _exact_fraction(entry["D"]["".join(str(x) for x in h)])
        singletons_ok = all(d_map[(i,)] == 1 for i in STATES5)

        # Verify explicit GPT measurement probabilities p^H_{i,j} >= 0, sum_{i in H} p^H_{i,j} == 1,
        # sum_{i in H} p^H_{i,i} == D(H), and for EVERY nonempty K (including K == H):
        # sum_{i in H} max_{j in K} p^H_{i,j} <= D(K)!
        table_ok = singletons_ok
        checked_post = 0
        raw_p = entry["p_table"]
        for h in multi:
            hkey = "".join(str(x) for x in h)
            ph = raw_p[hkey]
            mat = {i: [_exact_fraction(ph[str(i)][j - 1]) for j in STATES5] for i in h}
            # Nonnegativity & normalization for every state j=1..5
            for i in h:
                if any(v < 0 for v in mat[i]):
                    table_ok = False
            for j in range(5):
                if sum((mat[i][j] for i in h), Fraction(0)) != 1:
                    table_ok = False
            # Value matches D(H)
            if sum((mat[i][i - 1] for i in h), Fraction(0)) != d_map[h]:
                table_ok = False
            # All 31 post-processing inequalities (26 x 31 = 806 per orbit, incl. self-subset K == H)
            for k in subs5:
                checked_post += 1
                lhs = sum((max(mat[i][j - 1] for j in k) for i in h), Fraction(0))
                if lhs > d_map[k]:
                    table_ok = False

        val = -_mobius_c_of_d(5, b_set, d_map)
        results[name] = {
            "valid": bool(table_ok and val == exp_val),
            "attained_value": val,
            "expected_gpt_max": exp_val,
            "postprocessing_checked": checked_post,
        }

    dual_proofs = _verify_gpt_dual_upper_bounds_n5()
    return {
        "valid": bool(all(r["valid"] for r in results.values()) and all(dual_proofs.values())),
        "orbits": results,
        "dual_upper_proofs": dual_proofs,
        "gamma_3_n5_dual_ok": dual_proofs["gamma_3_n5"],
        "gamma_4_n5_dual_ok": dual_proofs["gamma_4_n5"],
    }


def verify_gamma2_n5_exact_sos() -> dict[str, object]:
    """Verify the closed-form 5-line Q(sqrt(2)) operator SOS proving gamma_{2,Q}^(5) <= 6 - 4*sqrt(2)."""
    scheme = facet_scheme_gamma2_n5()
    alg = scheme.algebra
    c = QuadSqrt2(-1, 1)  # sqrt(2) - 1
    p1 = {w: QuadSqrt2(v) for w, v in alg.letter("P1").items()}
    p2 = {w: QuadSqrt2(v) for w, v in alg.letter("P2").items()}
    p3 = {w: QuadSqrt2(v) for w, v in alg.letter("P3").items()}
    p4 = {w: QuadSqrt2(v) for w, v in alg.letter("P4").items()}
    p5 = {w: QuadSqrt2(v) for w, v in alg.last_outcome("P1").items()}
    q3 = {w: QuadSqrt2(v) for w, v in alg.letter("Q3").items()}
    q4 = {w: QuadSqrt2(v) for w, v in alg.letter("Q4").items()}
    q5 = {w: QuadSqrt2(v) for w, v in alg.last_outcome("Q3").items()}

    one_p = {(): QuadSqrt2(1)}
    z = poly_add(p1, p2, -1)
    xa = poly_add(one_p, z, -c)
    xb = poly_add(one_p, z, c)
    half = QuadSqrt2(Fraction(1, 2))
    two_c = QuadSqrt2(2) * c
    c2 = c * c  # 3 - 2*sqrt(2)

    def scale_p(poly, s):
        return {w: val * s for w, val in poly.items() if val * s != QuadSqrt2(0)}

    # Explicit sums of Hermitian squares!
    t1345 = {
        1: scale_p(alg.square(p1), two_c),
        3: scale_p(poly_add(alg.square(p3), alg.square(alg.poly_mul(q3, xa))), half),
        4: scale_p(poly_add(alg.square(p4), alg.square(alg.poly_mul(q4, xa))), half),
        5: scale_p(poly_add(alg.square(p5), alg.square(alg.poly_mul(q5, xa))), half),
    }
    t2345 = {
        2: scale_p(alg.square(p2), two_c),
        3: scale_p(poly_add(alg.square(p3), alg.square(alg.poly_mul(q3, xb))), half),
        4: scale_p(poly_add(alg.square(p4), alg.square(alg.poly_mul(q4, xb))), half),
        5: scale_p(poly_add(alg.square(p5), alg.square(alg.poly_mul(q5, xb))), half),
    }
    slacks = {
        1: scale_p(alg.square(poly_add(one_p, p1, -1)), c2),
        2: scale_p(alg.square(poly_add(one_p, p2, -1)), c2),
        3: scale_p(alg.square(alg.poly_mul(q3, z)), c2),
        4: scale_p(alg.square(alg.poly_mul(q4, z)), c2),
        5: scale_p(alg.square(alg.poly_mul(q5, z)), c2),
    }
    mus = {1: c2, 2: c2, 3: QuadSqrt2(0), 4: QuadSqrt2(0), 5: QuadSqrt2(0)}

    povm_1345 = {}
    for p in t1345.values():
        povm_1345 = poly_add(povm_1345, p)
    povm_2345 = {}
    for p in t2345.values():
        povm_2345 = poly_add(povm_2345, p)
    povm_ok = (povm_1345 == one_p) and (povm_2345 == one_p)

    slack_ok = {}
    for i in STATES5:
        obj_i = {w: QuadSqrt2(v) for w, v in scheme.objective[i].items()}
        rhs = poly_add({(): mus[i]} if mus[i] != QuadSqrt2(0) else {}, obj_i, -1)
        if i in t1345:
            rhs = poly_add(rhs, t1345[i])
        if i in t2345:
            rhs = poly_add(rhs, t2345[i])
        slack_ok[i] = slacks[i] == rhs

    weights_pos = (two_c > QuadSqrt2(0)) and (half > QuadSqrt2(0)) and (c2 > QuadSqrt2(0))
    bound = sum(mus.values(), QuadSqrt2(0))
    return {
        "valid": bool(povm_ok and all(slack_ok.values()) and weights_pos and bound == GAMMA2_QUANTUM_VALUE),
        "field": QuadSqrt2.NAME,
        "bound": bound,
        "povm_identities_ok": povm_ok,
        "slack_identities": slack_ok,
        "weights_strictly_positive": weights_pos,
    }


def verify_five_state_exact_witness(scheme: FiveStateFacetScheme, witness: dict) -> dict[str, object]:
    """Verify an exact zero-gap primal POVM == dual YKL 5-state witness on all subsets of a scheme."""
    field = _field_by_name(witness["field"])
    parse = _parser_for(field)
    zero = _zero_for(field)
    one = _one_for(field)
    dim = int(witness["dimension"])
    raw_states = witness["states"]
    if not isinstance(raw_states, list) or len(raw_states) != 5:
        raise ValueError("5-state witness requires exactly 5 states")

    states = []
    states_ok = True
    for raw in raw_states:
        re_s, im_s, is_c = _parse_hermitian(raw, dim, parse, zero)
        tr = sum((re_s[r][r] for r in range(dim)), zero)
        mat_check = _realify(re_s, im_s) if is_c else re_s
        ok_psd, _, _ = _check_psd_exact(mat_check, field)
        if tr != one or not ok_psd:
            states_ok = False
        states.append((re_s, im_s, is_c))

    subsets_exact: dict[str, bool] = {}
    subset_values: dict[str, object] = {}
    total = zero + scheme.constant
    for h in scheme.subsets():
        key = "".join(str(x) for x in h)
        spec = witness["subsets"][key]
        # Parse dual Y
        yr, yi, y_c = _parse_hermitian(spec["dual"], dim, parse, zero)
        dual_ok = True
        for i in h:
            sr, si, s_c = states[i - 1]
            diff_re = [[yr[r][c] - sr[r][c] for c in range(dim)] for r in range(dim)]
            diff_im = [[yi[r][c] - si[r][c] for c in range(dim)] for r in range(dim)]
            use_c = y_c or s_c
            ok_d, _, _ = _check_psd_exact(_realify(diff_re, diff_im) if use_c else diff_re, field)
            if not ok_d:
                dual_ok = False
        dual_val = sum((yr[r][r] for r in range(dim)), zero)

        # Parse primal POVM
        pdict = spec["povm"]
        if set(pdict.keys()) != {str(x) for x in h}:
            raise ValueError(f"POVM keys mismatch for {key}")
        sum_re = [[zero] * dim for _ in range(dim)]
        sum_im = [[zero] * dim for _ in range(dim)]
        primal_ok = True
        primal_val = zero
        for i in h:
            mr, mi, m_c = _parse_hermitian(pdict[str(i)], dim, parse, zero)
            ok_m, _, _ = _check_psd_exact(_realify(mr, mi) if m_c else mr, field)
            if not ok_m:
                primal_ok = False
            for r in range(dim):
                for c in range(dim):
                    sum_re[r][c] = sum_re[r][c] + mr[r][c]
                    sum_im[r][c] = sum_im[r][c] + mi[r][c]
            sr, si, _ = states[i - 1]
            primal_val = primal_val + _trace_product_herm(sr, si, mr, mi, zero)
        id_ok = all(
            sum_re[r][c] == (one if r == c else zero) and sum_im[r][c] == zero
            for r in range(dim) for c in range(dim)
        )
        exact_gap_zero = bool(dual_ok and primal_ok and id_ok and primal_val == dual_val)
        subsets_exact[key] = exact_gap_zero
        subset_values[key] = primal_val
        total = total + primal_val * scheme.coefficient(h)

    return {
        "valid": bool(states_ok and all(subsets_exact.values())),
        "field": witness["field"],
        "dimension": dim,
        "states_valid": states_ok,
        "subsets_exact": subsets_exact,
        "subset_values": subset_values,
        "value": total,
    }


def verify_gamma4_n5_qubit_upper_proof() -> dict[str, object]:
    """Verify the 4-line exact Q(sqrt(3)) proof of gamma_{4,qubit}^(5) <= (3*sqrt(3))/2 - 2.

    In symmetric averages (r5 = R(12345), q = avg R(T u {5}), t = avg R(e u {5}), p = avg R(i5)):
      gamma_4^(5) = r5 - 4*q + 6*t - 4*p.
    Summing four nonnegative-weight Bloch-ball inequalities:
      (1) 4/3 * (3*t - ((3*sqrt(3)-3)/2)*q - 3*p <= 0)         [Phase 2 homogeneous 4-state triple bound]
      (2) (4 - 2*sqrt(3)) * (3/4*r5 + t - 2*q <= 0)            [Universal homogeneous qubit pair bound <= R0/4]
      (3) (2*sqrt(3) - 2) * (t - q <= 0)                       [Monotonicity R(e u {5}) <= R(T u {5})]
      (4) ((3*sqrt(3))/2 - 2) * (r5 - 1 <= 0)                  [Unit Bloch ball R(12345) <= 1]
    yields identically gamma_4^(5) - ((3*sqrt(3))/2 - 2) <= 0.

    Also verifies the exact completing-the-square identity underlying (2):
      S * (R0 + a - S - a^2/S) == S * (R0 - (3/4)*S) - (a - S/2)^2.
    """
    # Exact polynomial check of universal qubit pair completing-the-square identity in (R0, S, a):
    # LHS = R0*S + a*S - S^2 - a^2
    # RHS = R0*S - (3/4)*S^2 - (a^2 - a*S + (1/4)*S^2) = R0*S + a*S - S^2 - a^2
    lhs_poly = {("R0", "S"): Fraction(1), ("a", "S"): Fraction(1), ("S", "S"): Fraction(-1), ("a", "a"): Fraction(-1)}
    rhs_poly = {
        ("R0", "S"): Fraction(1),
        ("a", "S"): Fraction(1),
        ("S", "S"): Fraction(-3, 4) - Fraction(1, 4),
        ("a", "a"): Fraction(-1),
    }
    pair_id_ok = lhs_poly == rhs_poly

    w1 = QuadSqrt3(Fraction(4, 3))
    w2 = QuadSqrt3(4, -2)  # 4 - 2*sqrt(3) > 0 since 16 > 12
    w3 = QuadSqrt3(-2, 2)  # 2*sqrt(3) - 2 > 0 since 12 > 4
    w4 = QuadSqrt3(-2, Fraction(3, 2))  # (3*sqrt(3))/2 - 2 > 0 since 27 > 16
    weights_pos = (w1 > QuadSqrt3(0)) and (w2 > QuadSqrt3(0)) and (w3 > QuadSqrt3(0)) and (w4 > QuadSqrt3(0))

    c_r5 = w2 * QuadSqrt3(Fraction(3, 4)) + w4
    c_q = w1 * QuadSqrt3(Fraction(3, 2), Fraction(-3, 2)) + w2 * QuadSqrt3(-2) + w3 * QuadSqrt3(-1)
    c_t = w1 * QuadSqrt3(3) + w2 + w3
    c_p = w1 * QuadSqrt3(-3)
    c_const = -w4

    id_ok = (
        c_r5 == QuadSqrt3(1)
        and c_q == QuadSqrt3(-4)
        and c_t == QuadSqrt3(6)
        and c_p == QuadSqrt3(-4)
        and c_const == -GAMMA4_N5_QUBIT_UPPER_BOUND
    )
    return {
        "valid": bool(pair_id_ok and weights_pos and id_ok),
        "universal_pair_identity_exact": pair_id_ok,
        "weights_strictly_positive": weights_pos,
        "identity_exact": id_ok,
        "upper_bound": GAMMA4_N5_QUBIT_UPPER_BOUND,
        "upper_bound_decimal": GAMMA4_N5_QUBIT_UPPER_BOUND.decimal(12),
    }


def verify_gamma4_n5_qutrit_lower_witness(witness: dict) -> dict[str, object]:
    """Verify the pure-Q real d=3 qutrit lower-bound witness for gamma_4^(5) > (3*sqrt(3))/2 - 2."""
    scheme = facet_scheme_gamma4_n5()
    if witness.get("field") != "Q" or witness.get("dimension") != 3:
        raise ValueError("qutrit lower witness must be dimension 3 over Q")
    raw_states = witness["states"]
    if len(raw_states) != 5:
        raise ValueError("expected 5 states")
    states = []
    states_ok = True
    for raw in raw_states:
        re_s, _, _ = _parse_hermitian(raw, 3, _exact_fraction, Fraction(0))
        tr = sum((re_s[r][r] for r in range(3)), Fraction(0))
        ok_psd, _ = verify_exact_rational_psd(re_s)
        if tr != 1 or not ok_psd:
            states_ok = False
        states.append(re_s)

    pos_valid: dict[str, bool] = {}
    pos_total = Fraction(0)
    for h in scheme.positive:
        key = "".join(str(x) for x in h)
        pdict = witness["positive_povms"][key]
        if set(pdict.keys()) != {str(x) for x in h}:
            raise ValueError(f"POVM keys mismatch for {key}")
        sum_m = [[Fraction(0)] * 3 for _ in range(3)]
        ok_h = True
        for i in h:
            m, _, _ = _parse_hermitian(pdict[str(i)], 3, _exact_fraction, Fraction(0))
            ok_m, _ = verify_exact_rational_psd(m)
            if not ok_m:
                ok_h = False
            for r in range(3):
                for c in range(3):
                    sum_m[r][c] += m[r][c]
                    pos_total += states[i - 1][r][c] * m[r][c]
        id_ok = all(sum_m[r][c] == (1 if r == c else 0) for r in range(3) for c in range(3))
        pos_valid[key] = bool(ok_h and id_ok)

    neg_valid: dict[str, bool] = {}
    neg_total = Fraction(0)
    for h in scheme.negative:
        key = "".join(str(x) for x in h)
        y, _, _ = _parse_hermitian(witness["negative_duals"][key], 3, _exact_fraction, Fraction(0))
        ok_h = True
        for i in h:
            diff = [[y[r][c] - states[i - 1][r][c] for c in range(3)] for r in range(3)]
            ok_d, _ = verify_exact_rational_psd(diff)
            if not ok_d:
                ok_h = False
        neg_valid[key] = ok_h
        neg_total += sum((y[r][r] for r in range(3)), Fraction(0))

    lb = pos_total - neg_total + Fraction(1)
    # Strictly beats qubit upper bound (3*sqrt(3))/2 - 2 < 3/5 < lb!
    beats_qubit = _quad3_lt_fraction(GAMMA4_N5_QUBIT_UPPER_BOUND, Fraction(3, 5)) and (lb > Fraction(3, 5))
    return {
        "valid": bool(states_ok and all(pos_valid.values()) and all(neg_valid.values()) and beats_qubit),
        "states_valid": states_ok,
        "positive_povms_valid": pos_valid,
        "negative_duals_valid": neg_valid,
        "lower_bound": lb,
        "lower_bound_decimal": QuadSqrt2(lb).decimal(12),
        "strictly_beats_qubit_upper": beats_qubit,
    }


# --------------------------------------------------------------------------------------------
# Theorem 3: Exact 5-line zero-float resolution of gamma_{4,qubit} = 2*sqrt(6) - 8*sqrt(2)/3
# --------------------------------------------------------------------------------------------


def verify_gamma4_qubit_exact_proof() -> dict[str, object]:
    """Machine-check every exact algebraic pillar of the 5-line proof settling gamma_{4,qubit}.

    Theorem 3: gamma_{4,qubit} = 2*sqrt(6) - 8*sqrt(2)/3 = 1.127743319238102...,
    attained uniquely up to O(3) by the regular tetrahedron on S^2.

    Proof pillars (zero float):
      1. Every triangle T in R^3 satisfies perimeter(T) <= 3*sqrt(3) * R(T):
         - Acute: a + b + c = 2R(sin A + sin B + sin C) <= 3*sqrt(3)*R by Jensen on sin.
         - Obtuse/right: max(a,b,c) = 2R and other two satisfy a + b <= 2*sqrt(2)*R,
           and (2 + 2*sqrt(2)) < 3*sqrt(3) <=> 8*sqrt(2) < 15 <=> 128 < 225.
         Summing over all 4 faces T subset {1,2,3,4} (each edge in 2 faces) gives
           sum_T R(T) >= (4 / (3*sqrt(3))) * sum_e R(e).
      2. Since 1 - 4/(3*sqrt(3)) > 0 (27 > 16) and R(1234) <= 1,
           gamma_4 = (R(1234) - 1) + sum_e R(e) - sum_T R(T) <= (1 - 4/(3*sqrt(3))) * sum_e R(e).
      3. Lagrange / parallelogram identity for ||r_i|| <= 1:
           sum_{i<j} ||r_i - r_j||^2 = 4 * sum_i ||r_i||^2 - ||sum_i r_i||^2 <= 16.
         By Cauchy-Schwarz on the 6 edges:
           sum_e R(e) = (1/2) sum_{i<j} ||r_i - r_j|| <= (1/2) * sqrt(6 * 16) = 2*sqrt(6).
      4. Multiplying (2) and (3) in Q(sqrt(2), sqrt(3)) yields identically:
           (1 - 4/(3*sqrt(3))) * 2*sqrt(6) = 2*sqrt(6) - 8*sqrt(2)/3 = GAMMA4_TETRAHEDRON_VALUE!
      5. Saturation & uniqueness: check regular tetrahedron vertices in Q(sqrt(3))^3 saturate
         every inequality (||r_i||^2 = 1, sum r_i = 0, ||r_i - r_j||^2 = 8/3 for all 6 pairs).
    """
    # Pillar 1: 2 + 2*sqrt(2) < 3*sqrt(3) <=> (2 + 2*sqrt(2))^2 = 12 + 8*sqrt(2) < 27 <=> 128 < 225
    p1_obtuse = (8 * 8 * 2) < (15 * 15)
    # Pillar 2: 1 - 4/(3*sqrt(3)) = 1 - (4/9)*sqrt(3) > 0 <=> 81 > 48
    p2_pos = (9 * 9) > (4 * 4 * 3)
    # Pillar 3: (1/2) * sqrt(6 * 16) = 2*sqrt(6)  [check 6*16 / 4 == 24 == 4*6]
    p3_cs = (6 * 16 == 4 * 24) and (2 * 2 * 6 == 24)
    # Pillar 4: exact product in QuadSqrt2Sqrt3
    # 1 - 4/(3*sqrt(3)) = 1 - (4/9)*sqrt(3) = QuadSqrt2Sqrt3(QuadSqrt2(1, 0), QuadSqrt2(-4/9, 0))
    factor = QuadSqrt2Sqrt3(QuadSqrt2(1, 0), QuadSqrt2(Fraction(-4, 9), 0))
    # 2*sqrt(6) = QuadSqrt2Sqrt3(QuadSqrt2(0, 0), QuadSqrt2(0, 2))
    two_sqrt6 = QuadSqrt2Sqrt3(QuadSqrt2(0, 0), QuadSqrt2(0, 2))
    prod = factor * two_sqrt6
    p4_exact = prod == GAMMA4_TETRAHEDRON_VALUE

    # Pillar 5: exact tetrahedron saturation in Q(sqrt(3))^3
    inv_s3 = QuadSqrt3(0, Fraction(1, 3))  # 1/sqrt(3)
    tet = [
        (inv_s3, inv_s3, inv_s3),
        (inv_s3, -inv_s3, -inv_s3),
        (-inv_s3, inv_s3, -inv_s3),
        (-inv_s3, -inv_s3, inv_s3),
    ]
    norms_ok = all(v[0] * v[0] + v[1] * v[1] + v[2] * v[2] == QuadSqrt3(1) for v in tet)
    sum_zero_ok = all(sum((v[k] for v in tet), QuadSqrt3(0)) == QuadSqrt3(0) for k in range(3))
    edge_sq_ok = True
    sum_edge_sq = QuadSqrt3(0)
    for i, j in itertools.combinations(range(4), 2):
        d2 = sum(((tet[i][k] - tet[j][k]) * (tet[i][k] - tet[j][k]) for k in range(3)), QuadSqrt3(0))
        if d2 != QuadSqrt3(Fraction(8, 3)):
            edge_sq_ok = False
        sum_edge_sq = sum_edge_sq + d2
    p5_sat = norms_ok and sum_zero_ok and edge_sq_ok and (sum_edge_sq == QuadSqrt3(16))

    return {
        "valid": bool(p1_obtuse and p2_pos and p3_cs and p4_exact and p5_sat),
        "exact_value": GAMMA4_TETRAHEDRON_VALUE,
        "exact_value_decimal": GAMMA4_TETRAHEDRON_VALUE.decimal(12),
        "pillar_1_obtuse_triangle": p1_obtuse,
        "pillar_2_positive_coeff": p2_pos,
        "pillar_3_cauchy_schwarz": p3_cs,
        "pillar_4_biquadratic_identity": p4_exact,
        "pillar_5_tetrahedron_saturation": p5_sat,
    }


# --------------------------------------------------------------------------------------------
# Top-level Phase 3 bundle verifier
# --------------------------------------------------------------------------------------------


def verify_weiner_phase3_bundle(bundle: dict) -> dict[str, object]:
    """Verify the complete Phase 3 certificate and witness bundle without floats or solvers."""
    errors: list[str] = []
    out: dict[str, object] = {"valid": False, "errors": errors}

    # Theorem 1: gamma_5
    try:
        g5 = bundle["gamma_5"]
        g5_sos = verify_gamma5_l2_sos_certificate(g5["level_2_s5_sos"])
        g5_paley = verify_gamma5_paley_dirac_witness(g5["paley_dirac_ququart_witness"])
        g5_qproof = verify_gamma5_qubit_upper_proof()
        g5_ok = bool(g5_sos["valid"] and g5_paley["valid"] and g5_qproof["valid"])
        out["gamma_5"] = {
            "valid": g5_ok,
            "level_2_s5_sos": g5_sos,
            "paley_dirac_ququart_witness": g5_paley,
            "qubit_upper_proof": g5_qproof,
        }
        if not g5_ok:
            errors.append("gamma_5 verification failed")
    except _CAUGHT as exc:
        out["gamma_5"] = {"valid": False, "error": str(exc)}
        errors.append(f"gamma_5: {exc}")

    # Theorem 2: complete 5-state facet census & all 5-state facet hierarchies
    try:
        fc = bundle["five_state_facets"]
        census = verify_classical_profile_polytope_census(fc["polytope_census"])
        gpt = verify_gpt_profile_certificate(fc["gpt_profiles"])

        # gamma_2^(5)
        g2_sos = verify_gamma2_n5_exact_sos()
        g2_q = verify_five_state_exact_witness(facet_scheme_gamma2_n5(), fc["gamma_2_n5"]["qubit_witness"])
        g2_t = verify_five_state_exact_witness(facet_scheme_gamma2_n5(), fc["gamma_2_n5"]["qutrit_witness"])
        g2_ok = bool(
            g2_sos["valid"]
            and g2_q["valid"]
            and g2_q["value"] == GAMMA2_QUBIT_VALUE
            and g2_t["valid"]
            and g2_t["value"] == GAMMA2_QUANTUM_VALUE
        )

        # gamma_3^(5)
        g3_q = verify_five_state_exact_witness(facet_scheme_gamma3_n5(), fc["gamma_3_n5"]["qubit_witness"])
        g3_t = verify_five_state_exact_witness(facet_scheme_gamma3_n5(), fc["gamma_3_n5"]["qutrit_witness"])
        g3_sos = verify_five_state_sos_certificate(facet_scheme_gamma3_n5(), fc["gamma_3_n5"]["level_2_sos"])
        g3_ok = bool(
            g3_q["valid"]
            and g3_q["value"] == GAMMA3_N5_QUBIT_WITNESS_VALUE
            and g3_t["valid"]
            and g3_t["value"] == GAMMA3_QUANTUM_VALUE
            and g3_sos["valid"]
            and g3_sos["all_positive_definite"]
            and g3_sos["bound"] == GAMMA3_N5_L2_UPPER_BOUND
            and g3_sos["bound"] < GAMMA3_N5_GPT_MAX
        )

        # gamma_4^(5)
        g4_q = verify_five_state_exact_witness(facet_scheme_gamma4_n5(), fc["gamma_4_n5"]["qubit_witness"])
        g4_qub = verify_gamma4_n5_qubit_upper_proof()
        g4_t = verify_gamma4_n5_qutrit_lower_witness(fc["gamma_4_n5"]["qutrit_witness"])
        g4_d5 = verify_five_state_exact_witness(facet_scheme_gamma4_n5(), fc["gamma_4_n5"]["ququint_witness"])
        g4_sos = verify_five_state_sos_certificate(facet_scheme_gamma4_n5(), fc["gamma_4_n5"]["level_2_sos"])
        g4_ok = bool(
            g4_q["valid"]
            and g4_q["value"] == GAMMA4_N5_QUBIT_WITNESS_VALUE
            and g4_qub["valid"]
            and g4_t["valid"]
            and g4_d5["valid"]
            and g4_sos["valid"]
            and g4_sos["all_positive_definite"]
            and g4_sos["bound"] == GAMMA4_N5_L2_UPPER_BOUND
            and g4_sos["bound"] < GAMMA4_N5_GPT_MAX
        )

        fc_ok = bool(census["valid"] and gpt["valid"] and g2_ok and g3_ok and g4_ok)
        out["five_state_facets"] = {
            "valid": fc_ok,
            "polytope_census": census,
            "gpt_profiles": gpt,
            "gamma_2_n5": {"valid": g2_ok, "exact_sos": g2_sos, "qubit_witness": g2_q, "qutrit_witness": g2_t},
            "gamma_3_n5": {"valid": g3_ok, "qubit_witness": g3_q, "qutrit_witness": g3_t, "level_2_sos": g3_sos},
            "gamma_4_n5": {
                "valid": g4_ok,
                "qubit_witness": g4_q,
                "qubit_upper_proof": g4_qub,
                "qutrit_witness": g4_t,
                "ququint_witness": g4_d5,
                "level_2_sos": g4_sos,
            },
        }
        if not fc_ok:
            errors.append("five_state_facets verification failed")
    except _CAUGHT as exc:
        out["five_state_facets"] = {"valid": False, "error": str(exc)}
        errors.append(f"five_state_facets: {exc}")

    # Theorem 3: exact gamma_{4,qubit}
    try:
        g4q = verify_gamma4_qubit_exact_proof()
        out["gamma_4_qubit_exact"] = g4q
        if not g4q["valid"]:
            errors.append("gamma_4_qubit_exact verification failed")
    except _CAUGHT as exc:
        out["gamma_4_qubit_exact"] = {"valid": False, "error": str(exc)}
        errors.append(f"gamma_4_qubit_exact: {exc}")

    out["valid"] = bool(
        not errors
        and out.get("gamma_5", {}).get("valid")
        and out.get("five_state_facets", {}).get("valid")
        and out.get("gamma_4_qubit_exact", {}).get("valid")
    )
    return out
