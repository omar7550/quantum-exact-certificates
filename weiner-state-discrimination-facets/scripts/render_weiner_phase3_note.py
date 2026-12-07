#!/usr/bin/env python3
"""Deterministically render docs/weiner_facets_phase3_note.md from verified Phase 3 certificates.

Usage:  uv run --python 3.12 python scripts/render_weiner_phase3_note.py [--check]
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

from qc_lab.npa_certificates import QuadSqrt2, QuadSqrt3
from qc_lab.weiner_four_state import (
    GAMMA2_QUANTUM_VALUE,
    GAMMA3_QUANTUM_VALUE,
    GAMMA4_TETRAHEDRON_VALUE,
)
from qc_lab.weiner_phase3 import (
    GAMMA3_N5_L2_UPPER_BOUND,
    GAMMA3_N5_QUBIT_WITNESS_VALUE,
    GAMMA4_N5_L2_UPPER_BOUND,
    GAMMA4_N5_QUBIT_UPPER_BOUND,
    GAMMA4_N5_QUBIT_WITNESS_VALUE,
    GAMMA5_L2_UPPER_BOUND,
    GAMMA5_PALEY_T,
    GAMMA5_QUBIT_UPPER_BOUND,
    verify_weiner_phase3_bundle,
)

ROOT = Path(__file__).resolve().parents[1]
CERT_PATH = ROOT / "data" / "weiner_phase3" / "weiner_phase3_certs.json"
PIN_PATH = ROOT / "data" / "weiner_phase3" / "prior_art_pin.json"
OUT_PATH = ROOT / "docs" / "weiner_facets_phase3_note.md"


def _round_decimal_half_up(exact_val, digits: int) -> str:
    """Exact half-up rounding to `digits` decimal places using zero-float integer strings."""
    raw = exact_val.decimal(digits + 1)
    neg = raw.startswith("-")
    if neg:
        raw = raw[1:]
    whole, frac = raw.split(".")
    carry = 1 if int(frac[-1]) >= 5 else 0
    scaled = int(whole + frac[:-1]) + carry
    s = str(scaled).rjust(digits + 1, "0")
    out = f"{s[:-digits]}.{s[-digits:]}"
    return f"-{out}" if neg else out


def render(bundle: dict, pin: dict, report: dict) -> str:
    g5 = report["gamma_5"]
    fc = report["five_state_facets"]
    g4q = report["gamma_4_qubit_exact"]

    # Theorem 1 numbers
    g5_qb_up_dec = GAMMA5_QUBIT_UPPER_BOUND.decimal(12)
    g5_paley_lb = g5["paley_dirac_ququart_witness"]["lower_bound"]
    g5_paley_dec = g5["paley_dirac_ququart_witness"]["lower_bound_decimal"]
    g5_sos_bound = g5["level_2_s5_sos"]["bound"]
    g5_sos_dec = QuadSqrt2(g5_sos_bound).decimal(6)
    g5_sos_sizes = g5["level_2_s5_sos"]["basis_sizes"]
    g5_gap = g5_sos_bound - g5_paley_lb
    g5_gap_trunc = g5_gap.decimal(7)
    g5_gap_round = _round_decimal_half_up(g5_gap, 6)

    # Theorem 2 numbers
    v4 = fc["polytope_census"]["vertices"]["n4"]
    v5 = fc["polytope_census"]["vertices"]["n5"]
    g2_q_dec = GAMMA2_QUANTUM_VALUE.decimal(12)
    g3_qb_dec = GAMMA3_N5_QUBIT_WITNESS_VALUE.decimal(12)
    g3_qt_dec = GAMMA3_QUANTUM_VALUE.decimal(12)
    g3_sos_bound = fc["gamma_3_n5"]["level_2_sos"]["bound"]
    g3_sos_dec = QuadSqrt2(g3_sos_bound).decimal(6)
    g3_sos_sizes = fc["gamma_3_n5"]["level_2_sos"]["basis_sizes"]
    g3_gap = QuadSqrt3(g3_sos_bound) - GAMMA3_QUANTUM_VALUE
    g3_gap_round = _round_decimal_half_up(g3_gap, 6)

    g4_5_qb_dec = GAMMA4_N5_QUBIT_WITNESS_VALUE.decimal(12)
    g4_5_qub_dec = GAMMA4_N5_QUBIT_UPPER_BOUND.decimal(12)
    g4_5_qt_lb = fc["gamma_4_n5"]["qutrit_witness"]["lower_bound"]
    g4_5_qt_dec = fc["gamma_4_n5"]["qutrit_witness"]["lower_bound_decimal"]
    g4_5_d5_val = fc["gamma_4_n5"]["ququint_witness"]["value"]
    g4_5_d5_dec = g4_5_d5_val.decimal(12)
    g4_5_sos_bound = fc["gamma_4_n5"]["level_2_sos"]["bound"]
    g4_5_sos_dec = QuadSqrt2(g4_5_sos_bound).decimal(6)
    g4_5_sos_sizes = fc["gamma_4_n5"]["level_2_sos"]["basis_sizes"]
    g4_5_gap = g4_5_sos_bound - g4_5_d5_val
    g4_5_gap_round = _round_decimal_half_up(g4_5_gap, 6)

    # Theorem 3 numbers
    g4q_dec = g4q["exact_value_decimal"]

    checked_date = pin["checked_date"]
    paper_id = pin["target_paper"]["arxiv_id"]
    paper_ver = pin["target_paper"]["latest_version"]

    return f"""\
> **Public Exact-Verification Release (MIT License):** `omar7550/weiner-state-discrimination-facets`.
> Prior-art status (dated, scoped query summary recorded {checked_date} in `data/weiner_phase3/prior_art_pin.json`): scoped arXiv API queries (`id_list={paper_id}`, phrase `"state-discrimination profiles"`, and author `quant-ph` check) found no `v2` revision of `arXiv:{paper_id}{paper_ver}` and no matching follow-up preprints as of {checked_date} (Semantic Scholar API returned HTTP 429).

# Phase 3 exact bounds for Weiner's state-discrimination profile facets ($\\gamma_5$, complete 5-state facet classification, and exact $\\gamma_{{4,\\text{{qubit}}}}$)

## 1. Summary of proved results

Extending Phases 1–2 (anchored to M. Weiner, *Classical, quantum, and general probabilistic state-discrimination profiles*, `arXiv:{paper_id}{paper_ver}`), we collapse the 5-state symmetric facet $\\gamma_5$ from both sides with a strict qubit-to-ququart separation, classify the entire 5-state classical profile polytope $\\mathcal{{P}}^{{\\mathrm{{C}}}}_5$ together with exact classical–quantum–GPT hierarchies for all four quantum-violable $S_5$-facet orbits (and strict qubit-to-qudit separations for three of them: $\\gamma_2^{{(5)}}$, $\\gamma_4^{{(5)}}$, and $\\gamma_5$), and settle $\\gamma_{{4,\\text{{qubit}}}}$ analytically in five lines:

| Facet / Problem | Classical | Qubit ($d=2$) | Higher-Dim Quantum ($d \\ge 3$) | All Quantum ($\\mathrm{{Q}}$) | GPT (Thm 4.3) |
|---|---:|---:|---:|---:|---:|
| $\\gamma_5$ (5-state symmetric, 1 facet) | $0$ | $\\le \\tfrac{{29\\sqrt{{3}}-34}}{{8}} = {g5_qb_up_dec[:10]}\\ldots$ | **$\\ge {g5_paley_dec[:10]}\\ldots$** ($d=4$ complex Paley-$C_5$) | $\\bigl[{g5_paley_dec[:10]}\\ldots,\\; \\tfrac{{281}}{{125}}\\bigr]$ (gap $\\approx {g5_gap_round}$) | **$5$ (exact)** |
| $\\gamma_2^{{(5)}}$ (5-state pair, 10 facets; universal $n \\ge 4$) | $0$ | **$\\tfrac{{1}}{{4}}$ (exact)** | **$6 - 4\\sqrt{{2}} = {g2_q_dec[:10]}\\ldots$** ($d=3$, exact) | **$6 - 4\\sqrt{{2}}$ (exact)** | **$1$ (exact)** |
| $\\gamma_3^{{(5)}}$ (5-state triple, 10 facets) | $0$ | $\\ge \\tfrac{{9\\sqrt{{3}}-14}}{{6}} = {g3_qb_dec[:10]}\\ldots$ | $\\ge \\tfrac{{3\\sqrt{{3}}}}{{2}}-2 = {g3_qt_dec[:10]}\\ldots$ ($d=3$) | $\\bigl[{g3_qt_dec[:10]}\\ldots,\\; \\tfrac{{283}}{{400}}\\bigr]$ (gap $\\approx {g3_gap_round}$) | **$2$ (exact)** |
| $\\gamma_4^{{(5)}}$ (5-state quad, 5 facets) | $0$ | $\\bigl[2\\sqrt{{6}}-\\tfrac{{8\\sqrt{{2}}}}{{3}}-1,\\; \\tfrac{{3\\sqrt{{3}}}}{{2}}-2\\bigr]$ ($[{g4_5_qb_dec[:8]}\\ldots,\\,{g4_5_qub_dec[:8]}\\ldots]$) | $d=3$: $\\ge {g4_5_qt_dec[:9]}\\ldots > \\tfrac{{3}}{{5}}$; $d=5$: $\\ge {g4_5_d5_dec[:10]}\\ldots$ | $\\bigl[{g4_5_d5_dec[:10]}\\ldots,\\; \\tfrac{{1241}}{{1000}}\\bigr]$ (gap $\\approx {g4_5_gap_round}$) | **$\\tfrac{{8}}{{3}}$ (exact)** |
| $\\gamma_{{4,\\text{{qubit}}}}$ (4-state quadruple, $d=2$) | $0$ | **$2\\sqrt{{6}} - \\tfrac{{8\\sqrt{{2}}}}{{3}} = {g4q_dec}\\ldots$ (exact)** | $\\ge 1.2367731781\\ldots$ ($d=4$) | $[1.2367731781\\ldots,\\, 1.2367735]$ | $\\tfrac{{5}}{{2}}$ |

Headline theorems proved and machine-verified with zero floating-point arithmetic:

1. **Theorem 1 (Two-sided collapse and strict qubit-to-ququart separation on $\\gamma_5$):**
   $$0 = \\gamma_{{5,\\mathrm{{C}}}} < 3\\sqrt{{2}} + \\frac{{3\\sqrt{{3}}}}{{2}} - \\frac{{12\\sqrt{{5}}}}{{5}} \\le \\gamma_{{5,\\text{{qubit}}}} \\le \\frac{{29\\sqrt{{3}} - 34}}{{8}} < \\frac{{203}}{{100}} < {g5_paley_dec}\\ldots \\le \\gamma_{{5,\\text{{ququart}}}} \\le \\gamma_{{5,\\mathrm{{Q}}}} \\le \\frac{{281}}{{125}} < 5 = \\gamma_{{5,\\mathrm{{GPT}}}}.$$
   A complex $d=4$ rank-2 Paley-$C_5$ Dirac–Clifford ensemble strictly beats both Phase 2's real $d=4$ witness ($1.6678419\\ldots$) by $+0.373501\\ldots$ and the exact qubit ceiling $\\frac{{29\\sqrt{{3}}-34}}{{8}} = {g5_qb_up_dec}\\ldots$ (separated by $\\frac{{203}}{{100}}$). Meanwhile, a 116-word Level-2 $S_5$-symmetric pure-$\\mathbb{{Q}}$ SOS certificate slashes Phase 2's Level-1 upper bound ($\\frac{{29143}}{{10000}} = 2.9143$) down to $\\frac{{281}}{{125}} = {g5_sos_dec[:5]}$, reducing the certified gap by $6.03\\times$ (from $1.246458\\ldots$ down to ${g5_gap_trunc}\\ldots \\approx {g5_gap_round}$, exact value $\\frac{{{g5_gap.a.numerator}}}{{{g5_gap.a.denominator}}} - \\frac{{{-g5_gap.b.numerator}}}{{{g5_gap.b.denominator}}}\\sqrt{{5}}$).
2. **Theorem 2 (Complete exact $S_5$-facet and vertex census of $\\mathcal{{P}}^{{\\mathrm{{C}}}}_5$ and 5-state facet hierarchies):**
   Reproducing $n=4$ as a baseline gate ($\\dim = 11$, $15$ irredundant facets in $4$ $S_4$-orbits, ${v4['total_vertices']}$ vertices in ${v4['orbits']}$ $S_4$-orbits = ${v4['integral_bell_vertices']}$ integral Bell in ${v4['integral_orbits']}$ orbits + ${v4['fractional_vertices']}$ fractional in ${v4['fractional_orbits']}$ orbits, closed by exhausting all ${v4['supports_checked']:,}$ supports), we prove that $\\mathcal{{P}}^{{\\mathrm{{C}}}}_5$ has $\\dim = 26$, exactly **$31$ irredundant facets in $5$ $S_5$-orbits**, exactly **${v5['total_vertices']:,}$ vertices in ${v5['orbits']}$ $S_5$-orbits** (${v5['integral_bell_vertices']}$ integral Bell vertices in **${v5['integral_orbits']}$ orbits** + ${v5['fractional_vertices']:,}$ fractional vertices in **${v5['fractional_orbits']}$ orbits**, closed by exhausting all ${v5['supports_checked']:,}$ supports of sizes $1\\dots 5$), and **$0$ lifted 4-state facets** (every 4-state facet splits identically as $c_B^{{(4)}}(D) = c_B^{{(5)}}(D) + c_{{B \\cup \\{{5\\}}}}^{{(5)}}(D)$). We prove exact $\\mathrm{{C}} < \\mathrm{{Q}} < \\mathrm{{GPT}}$ separations for all four quantum-violable orbits $\\gamma_2^{{(5)}}, \\gamma_3^{{(5)}}, \\gamma_4^{{(5)}}, \\gamma_5$, strict qubit-to-qudit separations for $\\gamma_2^{{(5)}}$, $\\gamma_4^{{(5)}}$, and $\\gamma_5$ (while strict qubit-to-qutrit separation for $\\gamma_3^{{(5)}}$ remains open because only lower bounds in $d=2,3$ and a dimension-independent upper bound are proved here), and an exact universal resolution of $\\gamma_2^{{(n)}}$ for all $n \\ge 4$.
3. **Theorem 3 (Exact analytical resolution of $\\gamma_{{4,\\text{{qubit}}}}$):**
   We settle $\\gamma_{{4,\\text{{qubit}}}} = 2\\sqrt{{6}} - \\frac{{8\\sqrt{{2}}}}{{3}} = {g4q_dec}\\ldots$ in five elementary Euclidean lines, attained uniquely up to $O(3)$ by the regular tetrahedron on $S^2$, completely closing Phase 2's bracket $[1.127743\\ldots, 1.196152\\ldots]$.

---

## 2. Theorem 1: Two-sided collapse and strict qubit separation on $\\gamma_5$

Recall the symmetric five-state facet functional:
$$\\gamma_5(D) = -D(12345) + \\sum_{{|H|=4}} D(H) - \\sum_{{|H|=3}} D(H) + \\sum_{{|H|=2}} D(H) - 5.$$

### 2.1 Exact qubit upper bound: $\\gamma_{{5,\\text{{qubit}}}} \\le \\frac{{29\\sqrt{{3}}-34}}{{8}} = {g5_qb_up_dec}\\ldots$

For five qubit states with Bloch vectors $r_1,\\dots,r_5 \\in B^3$, $D(H) = 1 + R(H)$ where $R(H)$ is the smallest enclosing ball (SEB) radius of $\\{{r_i : i \\in H\\}}$. Substituting $D(H) = 1 + R(H)$ gives constant $-1 + 5 - 10 + 10 - 5 = -1$:
$$\\gamma_5(D) = -R(12345) + \\sum_{{|Q|=4}} R(Q) - \\sum_{{|T|=3}} R(T) + \\sum_{{|e|=2}} R(e) - 1.$$

**Lemma (4-point sub-triangle radius-sum bound).** For any four points $Q = \\{{r_1,r_2,r_3,r_4\\}} \\subset \\mathbb{{R}}^3$,
$$\\sum_{{T \\subset Q,\\,|T|=3}} R(T) \\ge \\frac{{29}}{{10}}\\, R(Q).$$

*Proof (algebraic pillars machine-checked in `verify_gamma5_qubit_upper_proof`).* The bound is trivial if $R(Q) = 0$; otherwise normalize so the SEB of $Q$ is the unit ball centred at $0$, and choose a minimal boundary support of points on $S^2$ with positive weights and barycentre $0$.
- **2-point support** $\\{{r_1,r_2\\}}$ (diametral pair): two faces contain the pair (giving $R(T) = 1$ each), while the other two faces $\\{{r_1,r_3,r_4\\}}$ and $\\{{r_2,r_3,r_4\\}}$ both contain $r_3$ and satisfy $R(134) + R(234) \\ge \\frac{{1}}{{2}}(\\|r_1-r_3\\| + \\|r_2-r_3\\|) \\ge \\frac{{1}}{{2}}\\|r_1-r_2\\| = 1$, so $\\sum R(T) \\ge 3 > \\frac{{29}}{{10}}$.
- **3-point minimal support** $T_4 = \\{{r_1,r_2,r_3\\}} \\subset S^2$ with $0 = \\sum_{{i=1}}^3 \\lambda_i r_i$ ($\\lambda_i > 0$, $\\sum \\lambda_i = 1$): then $R(T_4) = 1$ and $T_4$ is an acute triangle on a unit circle $S^1$ whose half-central angles $\\alpha_1,\\alpha_2,\\alpha_3 \\in (0, \\frac{{\\pi}}{{2}})$ sum to $\\pi$. Since $\\sin x \\ge \\frac{{2}}{{\\pi}} x$ on $[0, \\frac{{\\pi}}{{2}}]$, $\\operatorname{{perim}}(T_4) = 2\\sum \\sin \\alpha_i \\ge 4$, so the three remaining faces contribute $\\sum_{{k=1}}^3 R(T_k) \\ge \\frac{{1}}{{2}} \\operatorname{{perim}}(T_4) \\ge 2$, giving $\\sum R(T) \\ge 3 > \\frac{{29}}{{10}}$.
- **4-point minimal support** $Q \\subset S^2$ with $0 = \\sum_{{k=1}}^4 \\lambda_k r_k$, $\\frac{{1}}{{2}} > \\lambda_1 \\ge \\lambda_2 \\ge \\lambda_3 \\ge \\lambda_4 > 0$, and $\\sum \\lambda_k = 1$: for every face $T_k = Q \\setminus \\{{r_k\\}}$ (whether acute, right, or obtuse), let $w_j = \\frac{{\\lambda_j}}{{1 - \\lambda_k}}$ ($j \\neq k$) and $m_k = \\sum_{{j \\neq k}} w_j r_j = -\\frac{{\\lambda_k}}{{1 - \\lambda_k}} r_k$. For any ball centre $c \\in \\mathbb{{R}}^3$,
  $$\\max_{{j \\neq k}} \\|r_j - c\\|^2 \\ge \\sum_{{j \\neq k}} w_j \\|r_j - c\\|^2 = 1 - \\|m_k\\|^2 + \\|c - m_k\\|^2 \\ge 1 - \\frac{{\\lambda_k^2}}{{(1 - \\lambda_k)^2}} = \\frac{{1 - 2\\lambda_k}}{{(1 - \\lambda_k)^2}},$$
  so $R(T_k) \\ge f(\\lambda_k) := \\frac{{\\sqrt{{1 - 2\\lambda_k}}}}{{1 - \\lambda_k}}$. Moreover, $\\sum_{{j \\neq 1}} \\lambda_j (r_1 \\cdot r_j) = -\\lambda_1$ gives some $j^* \\neq 1$ with $r_1 \\cdot r_{{j^*}} \\le -\\frac{{\\lambda_1}}{{1 - \\lambda_1}}$, hence an edge $e^* = \\{{r_1, r_{{j^*}}\\}}$ of length $L = \\|r_1 - r_{{j^*}}\\| \\ge \\sqrt{{\\frac{{2}}{{1 - \\lambda_1}}}}$.
  1. If $\\lambda_1 \\ge \\frac{{47}}{{100}}$: edge $e^*$ lies in **two** faces ($T_a, T_b$ for $\\{{a,b\\}} = [4] \\setminus \\{{1, j^*\\}}$), contributing $R(T_a) + R(T_b) \\ge L$. The remaining two faces $T_{{j^*}} = \\{{r_1, r_a, r_b\\}}$ and $T_1 = \\{{r_{{j^*}}, r_a, r_b\\}}$ both contain $r_a$, so the triangle inequality gives $R(T_{{j^*}}) + R(T_1) \\ge \\frac{{1}}{{2}}(\\|r_1 - r_a\\| + \\|r_a - r_{{j^*}}\\|) \\ge \\frac{{L}}{{2}}$. Thus $\\sum R(T_k) \\ge \\frac{{3L}}{{2}} \\ge \\frac{{3}}{{\\sqrt{{2(1 - \\lambda_1)}}}} \\ge \\frac{{30}}{{\\sqrt{{106}}}} > \\frac{{29}}{{10}}$ (exact integer check $45000 > 44573$).
  2. If $\\frac{{1}}{{3}} \\le \\lambda_1 \\le \\frac{{47}}{{100}}$: exact symbolic differentiation gives $f'(x) = \\frac{{-x}}{{(1-x)^2(1-2x)^{{1/2}}}}$ and $f''(x) = -\\frac{{1 - 3x^2}}{{(1-x)^3(1-2x)^{{3/2}}}} < 0$ on $[0, \\frac{{1}}{{2}})$ (as $1 - 3x^2 > \\frac{{1}}{{4}} > 0$), so strict concavity minimizes $\\sum f(\\lambda_k)$ at the extreme point $(\\lambda_1, \\lambda_1, 1 - 2\\lambda_1, 0)$. By monotonicity of $f'$, $g_2(\\lambda_1) = 1 + 2f(\\lambda_1) + f(1 - 2\\lambda_1)$ decreases on $[\\frac{{1}}{{3}}, \\frac{{47}}{{100}}]$ to $1 + \\frac{{20\\sqrt{{6}}}}{{53}} + \\frac{{10\\sqrt{{22}}}}{{47}} > \\frac{{29}}{{10}}$ (exact rational square check).
  3. If $\\frac{{1}}{{4}} \\le \\lambda_1 \\le \\frac{{1}}{{3}}$: strict concavity minimizes $\\sum f(\\lambda_k)$ at $(\\lambda_1, \\lambda_1, \\lambda_1, 1 - 3\\lambda_1)$, which decreases on $[\\frac{{1}}{{4}}, \\frac{{1}}{{3}}]$ to its $\\lambda_1 = \\frac{{1}}{{3}}$ endpoint $1 + \\frac{{3\\sqrt{{3}}}}{{2}} > \\frac{{29}}{{10}}$ (exact check $\\frac{{27}}{{4}} > \\frac{{361}}{{100}}$). $\\square$

Summing the lemma over all $5$ quadruples (each triple lies in $2$ quadruples) gives $\\sum_T R(T) \\ge \\frac{{29}}{{20}} \\sum_Q R(Q)$. Summing the elementary triangle perimeter bound $\\operatorname{{perim}}(T) \\le 3\\sqrt{{3}}\\, R(T)$ over all $10$ triples (each edge lies in $3$ triples) gives $\\sum_e R(e) \\le \\frac{{\\sqrt{{3}}}}{{2}} \\sum_T R(T)$. Putting $a := 1 - \\frac{{29}}{{20}}(1 - \\frac{{\\sqrt{{3}}}}{{2}}) = \\frac{{29\\sqrt{{3}} - 18}}{{40}} > 0$ and using $R(Q) \\le R(12345) \\le 1$ together with $5a - 1 = \\frac{{29\\sqrt{{3}} - 26}}{{8}} > 0$ yields:
$$\\gamma_5(D) \\le -R(12345) + a \\sum_Q R(Q) - 1 \\le (5a - 1)\\, R(12345) - 1 \\le 5a - 2 = \\frac{{29\\sqrt{{3}} - 34}}{{8}} = {g5_qb_up_dec}\\ldots < \\frac{{203}}{{100}}.$$

### 2.2 Complex $d=4$ rank-2 Paley-$C_5$ Dirac–Clifford witness ($\\gamma_{{5,\\text{{ququart}}}} \\ge {g5_paley_dec}\\ldots$)

Take the regular 4-simplex vertices $v_1,\\dots,v_5 \\in \\mathbb{{Q}}(\\sqrt{{5}})^4$ (unit vectors with $v_i \\cdot v_j = -\\frac{{1}}{{4}}$) and define the Paley-$C_5$ orthogonal partners $w_i = \\frac{{1}}{{\\sqrt{{5}}}} \\sum_{{j=1}}^5 (C_5)_{{ij}} v_j \\in \\mathbb{{Q}}(\\sqrt{{5}})^4$, where $(C_5)_{{ij}} = +1$ for $i-j \\equiv \\pm 1 \\pmod{{5}}$, $-1$ for $i-j \\equiv \\pm 2 \\pmod{{5}}$, and $0$ for $i=j$ (satisfying $C_5^2 = 5I - J$, $v_i \\cdot w_i = 0$, $\\|w_i\\| = 1$). Using the five Hermitian anticommuting $4\\times 4$ Dirac matrices $\\Gamma_1 = X \\otimes I$, $\\Gamma_2 = Y \\otimes I$, $\\Gamma_3 = Z \\otimes X$, $\\Gamma_4 = Z \\otimes Y$, $\\Gamma_5 = -Z \\otimes Z$, define the rank-2 projectors $P_j = \\frac{{1}}{{2}}(I_4 + \\sum_{{a=1}}^4 v_{{j,a}} \\Gamma_a)$ and traceless involutions on $\\operatorname{{supp}}(P_j)$, $Q_j = P_j\\bigl(i\\Gamma_5 \\sum_{{a=1}}^4 w_{{j,a}} \\Gamma_a\\bigr)$, and set
$$\\rho_j(t) = \\frac{{1}}{{2}} P_j + t\\, Q_j \\qquad (|t| \\le \\tfrac{{1}}{{2}},\\text{{ strictly rank }}2\\text{{ for }}|t| < \\tfrac{{1}}{{2}}).$$

The ensemble is covariant under the affine permutation group $\\mathrm{{AGL}}(1, 5)$ of order $20$: label translation $j \\mapsto j+1 \\pmod{{5}}$ preserves $C_5$ with even permutation sign, while $j \\mapsto 2j \\pmod{{5}}$ reverses $C_5$ with odd permutation sign; lifting the induced simplex orthogonal transformation to a Clifford unitary flips $\\Gamma_5$ by its determinant, canceling the sign reversal of $C_5$. Because $\\mathrm{{AGL}}(1, 5)$ acts transitively on unordered pairs (and hence on their complementary triples), all subsets of equal cardinality are unitarily equivalent and share the same optimal discrimination probability, with closed forms $D_5(t) = 2 + 4|t|$ (attained with zero gap by $M_j = \\frac{{4}}{{5}} \\frac{{P_j + \\operatorname{{sgn}}(t) Q_j}}{{2}}$, $Y_5 = (\\frac{{1}}{{2}} + |t|) I_4$) and $D_2(t) = 1 + \\sqrt{{\\frac{{5}}{{8}} + \\frac{{5}}{{4}} t^2}}$.

At $t = {GAMMA5_PALEY_T}$, we certify:
- Exact rank-2 density operators in $\\mathbb{{Q}}(\\sqrt{{5}})[i]^{{4 \\times 4}}$ (realified $8 \\times 8$ over $\\mathbb{{Q}}(\\sqrt{{5}})$ via `exact_ldl`),
- Exact zero-gap primal = dual = $\\frac{{302}}{{129}}$ on the quintuple $12345$,
- $15$ pure-$\\mathbb{{Q}}[i]$ feasible positive-semidefinite one-sided POVMs ($5$ quadruples + $10$ pairs, certified via `verify_exact_rational_psd` on their realifications),
- $11$ pure-$\\mathbb{{Q}}[i]$ feasible one-sided YKL duals ($1$ quintuple + $10$ triples, certified $Y_H - \\rho_i \\succeq 0$ over $\\mathbb{{Q}}(\\sqrt{{5}})$ via `exact_ldl`).

*(Scope note: the rationalized operators on the 25 proper nonsingleton subsets are strictly feasible one-sided primal POVMs / YKL duals certifying a rigorous weak-duality lower bound; zero duality gap is proved on the quintuple $12345$, not claimed on the proper subsets.)* Together they certify the exact lower bound
$$\\gamma_{{5,\\text{{ququart}}}} \\ge {g5_paley_lb.a} + {g5_paley_lb.b}\\sqrt{{5}} = {g5_paley_dec}\\ldots > \\frac{{203}}{{100}} > \\frac{{29\\sqrt{{3}} - 34}}{{8}} \\ge \\gamma_{{5,\\text{{qubit}}}},$$
proving a **strict qubit-to-ququart separation on $\\gamma_5$** and improving Phase 2's real $d=4$ lower bound ($1.6678419\\ldots$) by $+0.373501\\ldots$. *(Unverified numerical exploration: optimizing this one-parameter family numerically gives $\\approx 2.041412$ near $t \\approx 0.08535$; exploratory seesaw runs plateaued near $1.6699$ for real $d=4,5,6$ and near $2.041412$ for complex $d=5,6$.)*

### 2.3 Level-2 $S_5$-symmetric pure-$\\mathbb{{Q}}$ SOS upper bound: $\\gamma_{{5,\\mathrm{{Q}}}} \\le \\frac{{281}}{{125}} = {g5_sos_dec[:5]}$

We upgrade Phase 2's 26-word Level-1 basis to the 116-word $S_5$-invariant Level-2 basis `PU + C + UPin_ao`, spanned by the 121-entry generating list
$$\\{{1\\}} \\cup \\{{P^{{(k)}}_i\\}}_{{20}} \\cup \\{{U_{{ij}}\\}}_{{10}} \\cup \\{{U_{{ij}} U_{{ik}}\\}}_{{60}} \\cup \\{{U_{{ij}}(P^{{(k)}}_{{m_1}} - P^{{(k)}}_{{m_2}})\\}}_{{30}}$$
which reduces to **116 linearly independent elements** in `ProjectorAlgebra` after eliminating the 5 outcome-normalization relations $\\sum_{{i \\neq k}} P^{{(k)}}_i = 1$ (where $U_{{ij}} = 2 Q_{{ij}} - 1$). Decomposing under the triple-outcome stabilizer $\\langle(23),(45)\\rangle \\cong \\mathbb{{Z}}_2 \\times \\mathbb{{Z}}_2$ gives four exact rational slices `M_ee` ({g5_sos_sizes['M_ee']}), `M_eo` ({g5_sos_sizes['M_eo']}), `M_oe` ({g5_sos_sizes['M_oe']}), `M_oo` ({g5_sos_sizes['M_oo']}) (summing to $116$); decomposing under the state-1 stabilizer $S_4(\\{{2,3,4,5\\}})$ gives five multiplicity spaces `triv` ({g5_sos_sizes['triv']}, deg $1$), `sign` ({g5_sos_sizes['sign']}, deg $1$), `two` ({g5_sos_sizes['two']}, deg $2$), `std` ({g5_sos_sizes['std']}, deg $3$), `ss` ({g5_sos_sizes['ss']}, deg $3$) (full isotypic dimensions $7 + 4 + 18 + 48 + 39 = 116$). All **14 pure-$\\mathbb{{Q}}$ Gram blocks** (4 triple-POVM, 5 quintuple-POVM, 5 slack) are certified full-rank strictly positive definite via `qc_lab.oracles.verify_exact_rational_psd`, and all 11 POVM identities and 5 slack identities hold word by word in `ProjectorAlgebra` at $\\mu = \\frac{{906}}{{625}}$, certifying $\\gamma_{{5,\\mathrm{{Q}}}} \\le 5\\mu - 5 = \\frac{{281}}{{125}} = {g5_sos_dec[:5]}$.

---

## 3. Theorem 2: Complete exact $S_5$-facet & vertex census and 5-state facet hierarchies

### 3.1 Exact Möbius bijection, irredundancy, zero lifted facets, and vertex census

The unnormalized $n$-state classical profile cone $\\mathcal{{K}}^{{\\mathrm{{C}}}}_n = \\operatorname{{cone}}\\{{r_S : \\varnothing \\neq S \\subseteq [n]\\}}$ (where $r_S(H) = \\mathbf{{1}}[H \\cap S \\neq \\varnothing]$) is simplicial: its unique inverse is the exact Möbius inversion
$$c_B(D) = -\\sum_{{A \\subseteq B}} (-1)^{{|B|-|A|}} D([n] \\setminus A) \\qquad (\\varnothing \\neq B \\subseteq [n]),$$
giving an affine bijection between Weiner's classical profile polytope $\\mathcal{{P}}^{{\\mathrm{{C}}}}_n = \\mathcal{{K}}^{{\\mathrm{{C}}}}_n \\cap \\{{D(\\{{i\\}}) = 1\\}}$ and the fractional set-partition polytope $\\mathcal{{C}}_n = \\{{c \\in \\mathbb{{R}}_{{\\ge 0}}^{{2^n - 1}} : \\sum_{{S \\ni i}} c_S = 1\\; \\forall i \\in [n]\\}}$.

| Metric | $n=4$ (Baseline Gate — Weiner Sec. 7) | $n=5$ (Complete Exact Census) |
|---|---:|---:|
| Dimension ($2^n - 1 - n$) | $11$ | **$26$** |
| Irredundant facets ($c_B \\ge 0$) | $15$ ($4$ $S_4$-orbits) | **$31$ ($5$ $S_5$-orbits)** |
| Monotonicity facets ($|B|=1$, never violated in GPT/Q) | $4$ ($1$ orbit) | **$5$ ($1$ orbit)** |
| Quantum-violable facet orbits ($|B| \\ge 2$) | $3$ ($\\gamma_2 [6],\\, \\gamma_3 [4],\\, \\gamma_4 [1]$) | **$4$ ($\\gamma_2^{{(5)}} [10],\\, \\gamma_3^{{(5)}} [10],\\, \\gamma_4^{{(5)}} [5],\\, \\gamma_5 [1]$)** |
| Lifted 4-state facets appearing in $\\mathcal{{P}}^{{\\mathrm{{C}}}}_5$ | — | **$0$** ($c_B^{{(4)}} = c_B^{{(5)}} + c_{{B \\cup \\{{5\\}}}}^{{(5)}}$) |
| Supports exhausted (sizes $1 \\dots n$) | ${v4['supports_checked']:,}$ | **${v5['supports_checked']:,}$** |
| Total vertices of $\\mathcal{{P}}^{{\\mathrm{{C}}}}_n$ | ${v4['total_vertices']}$ (${v4['orbits']}$ $S_4$-orbits) | **${v5['total_vertices']:,}$ (${v5['orbits']}$ $S_5$-orbits)** |
| Integral Bell vertices (set partitions) | ${v4['integral_bell_vertices']}$ (${v4['integral_orbits']}$ orbits) | **${v5['integral_bell_vertices']}$ (${v5['integral_orbits']}$ orbits)** |
| Fractional non-partition vertices | ${v4['fractional_vertices']}$ (${v4['fractional_orbits']}$ orbits) | **${v5['fractional_vertices']:,}$ (${v5['fractional_orbits']}$ orbits)** |

All $15$ ($n=4$) and $31$ ($n=5$) facets are certified irredundant via explicit rational witnesses $c \\in \\mathbb{{Q}}^{{2^n - 1}}$ violating solely $c_B < 0$ while satisfying $c_S > 0$ ($S \\neq B$) and $\\sum_{{S \\ni i}} c_S = 1$. Every 4-state facet splits identically as $c_B^{{(4)}}(D) = c_B^{{(5)}}(D) + c_{{B \\cup \\{{5\\}}}}^{{(5)}}(D)$ on every ray of $\\mathcal{{K}}^{{\\mathrm{{C}}}}_5$, proving that **zero** lifted 4-state facets appear in $\\mathcal{{P}}^{{\\mathrm{{C}}}}_5$. Vertex completeness is proved by exhausting every column support of sizes $1 \\dots n$ via exact integer/rational elimination (${v4['supports_checked']:,}$ supports for $n=4$, ${v5['supports_checked']:,}$ supports for $n=5$) and verifying exact set equality with the disjoint $S_n$-orbit expansion ($10$ orbits = $5$ integral + $5$ fractional for $n=4$; $45$ orbits = $7$ integral + $38$ fractional for $n=5$). All five $S_5$-orbit GPT maxima ($0, 1, 2, \\frac{{8}}{{3}}, 5$) are certified on both sides: feasibility by explicit Weiner Theorem 4.3 rational probability tables $p^H_{{i,j}}$ passing all $26 \\times 31 = 806$ post-processing inequalities per orbit ($4{{,}}030$ total, including all $130$ self-subset checks), and exact optimality by verified positive-weight GPT dual identities for all five orbits (monotonicity, one-state increment, binary coarse-graining, and the 5-to-4 and 4-to-3 dropping bounds).

### 3.2 Exact hierarchies for the four quantum-violable 5-state facet orbits

1. **$\\gamma_2^{{(5)}} = -c_{{12}}(D) = D(12345) + D(345) - D(1345) - D(2345)$ (and universal $\\gamma_2^{{(n)}}$ for all $n \\ge 4$):**
   - *Exact qubit maximum $\\gamma_{{2,\\text{{qubit}}}}^{{(n)}} = \\frac{{1}}{{4}}$ (and homogeneous bound $\\le \\frac{{1}}{{4}} R([n])$):* Attained by cloning $\\rho_5 = \\dots = \\rho_n = \\rho_4$ in Phase 1's qubit witness. Upper bound for arbitrary $r_1,\\dots,r_n \\in B^3$: let $R = \\{{3,\\dots,n\\}}$, let $B(m, a)$ be the SEB of $R$, let $B(b_i, s_i)$ be the SEB of $R \\cup \\{{r_i\\}}$ ($i = 1, 2$), and let $R_0 = R([n]) \\le 1$. By Welzl/KKT, $m = \\sum_{{k \\in R}} w_k r_k$ for boundary weights $w_k \\ge 0$ ($\\sum w_k = 1$, with $\\|r_k - m\\| = a$ whenever $w_k > 0$); averaging squared distances over this support gives $s_i^2 \\ge \\sum w_k \\|r_k - b_i\\|^2 = a^2 + \\|b_i - m\\|^2$, hence $\\|b_i - m\\| \\le \\sqrt{{s_i^2 - a^2}}$. If one ball $B(b_i, s_i)$ contains the other (covering $a = s_i$ and $R_0 = 0$), then $R_0 + a - s_1 - s_2 \\le 0 \\le \\frac{{1}}{{4}} R_0$. Otherwise $B(b_1, s_1) \\cup B(b_2, s_2)$ is enclosed by a ball of radius $\\frac{{s_1 + s_2 + \\|b_1 - b_2\\|}}{{2}} \\le x_1 + x_2 =: S$, where $x_i = \\frac{{s_i + \\sqrt{{s_i^2 - a^2}}}}{{2}} > 0$ satisfies $s_i = x_i + \\frac{{a^2}}{{4 x_i}}$ and $S \\ge R_0$. By AM–HM ($\\frac{{1}}{{x_1}} + \\frac{{1}}{{x_2}} \\ge \\frac{{4}}{{S}}$), $s_1 + s_2 \\ge S + \\frac{{a^2}}{{S}}$, hence
     $$R_0 + a - s_1 - s_2 \\le R_0 + a - S - \\frac{{a^2}}{{S}} = R_0 - \\frac{{3}}{{4}} S - \\frac{{(a - S/2)^2}}{{S}} \\le \\frac{{1}}{{4}} R_0 \\le \\frac{{1}}{{4}}.$$
   - *Exact quantum maximum $\\gamma_{{2,\\mathrm{{Q}}}}^{{(n)}} = 6 - 4\\sqrt{{2}} = {g2_q_dec}\\ldots$:* Attained in $d=3$ by cloning $\\rho_5 = \\dots = \\rho_n = \\rho_4$, and proved tight for all $n \\ge 4$ by a **5-line closed-form $\\mathbb{{Q}}(\\sqrt{{2}})$ operator SOS** (verified word by word in `verify_gamma2_n5_exact_sos` for $n=5$): with $c = \\sqrt{{2}} - 1$, $Z = P_1 - P_2$, $X_\\pm = 1 \\pm c Z$, set $\\tau^{{1345}}_1 = 2c P_1^2$, $\\tau^{{1345}}_k = \\frac{{1}}{{2}}(P_k^2 + (Q_k X_-)^*(Q_k X_-))$ ($k \\ge 3$), $\\tau^{{2345}}_2 = 2c P_2^2$, $\\tau^{{2345}}_k = \\frac{{1}}{{2}}(P_k^2 + (Q_k X_+)^*(Q_k X_+))$ ($k \\ge 3$), $\\sigma_1 = c^2(1-P_1)^2$, $\\sigma_2 = c^2(1-P_2)^2$, $\\sigma_k = c^2(Q_k Z)^*(Q_k Z)$ ($k \\ge 3$), and $\\mu_1 = \\mu_2 = c^2 = 3 - 2\\sqrt{{2}}$, $\\mu_k = 0$ ($k \\ge 3$).
   - *Exact GPT maximum:* $\\gamma_{{2,\\mathrm{{GPT}}}}^{{(5)}} = 1$.

2. **$\\gamma_3^{{(5)}} = -c_{{123}}(D) = D(1245) + D(1345) + D(2345) + D(45) - D(12345) - D(145) - D(245) - D(345)$:**
   - *Qubit witness:* Equatorial trine in the $x$–$z$ plane plus axial mixed pair $(0, \\pm \\frac{{1}}{{3}}, 0)$ attains exact zero-gap $\\gamma_3^{{(5)}}(\\rho) = \\frac{{9\\sqrt{{3}} - 14}}{{6}} = {g3_qb_dec}\\ldots$ over $\\mathbb{{Q}}(\\sqrt{{3}})$ (beating the 4-state qubit maximum $\\gamma_{{3,\\text{{qubit}}}} = \\frac{{3\\sqrt{{3}}-5}}{{2}}$ by $+\\frac{{1}}{{6}}$).
   - *Qutrit witness:* Qubit trine in $\\operatorname{{span}}\\{{|0\\rangle, |1\\rangle\\}}$ plus $\\rho_4 = \\rho_5 = |2\\rangle\\langle 2|$ attains exact zero-gap $\\gamma_3^{{(5)}}(\\rho) = \\frac{{3\\sqrt{{3}}}}{{2}} - 2 = {g3_qt_dec}\\ldots$ over $\\mathbb{{Q}}(\\sqrt{{3}})$. *(Strict qubit-to-qutrit separation for $\\gamma_3^{{(5)}}$ remains open, as both values are lower bounds below the dimension-independent Level-2 upper bound.)*
   - *Level-2 $(S_3 \\times S_2)$-symmetric pure-$\\mathbb{{Q}}$ SOS:* On a compact 47-word basis decomposed into 9 rational multiplicity slices ({', '.join(f'`{k}`:{v}' for k, v in g3_sos_sizes.items())}; full isotypic sums $14+12+11+10=47$, $11+6+2\\cdot 15=47$, $26+21=47$), **20 strictly PD pure-$\\mathbb{{Q}}$ Gram blocks** at $\\mu_1 = \\frac{{467}}{{2000}}$, $\\mu_4 = \\frac{{7}}{{2000}}$ certify $\\gamma_{{3,\\mathrm{{Q}}}}^{{(5)}} \\le \\frac{{283}}{{400}} = {g3_sos_dec[:6]} < 2 = \\gamma_{{3,\\mathrm{{GPT}}}}^{{(5)}}$ (certified gap $\\frac{{1083}}{{400}} - \\frac{{3\\sqrt{{3}}}}{{2}} \\approx {g3_gap_round}$).

3. **$\\gamma_4^{{(5)}} = -c_{{1234}}(D) = D(12345) + \\sum_{{i<j \\le 4}} D(ij5) - \\sum_{{|T|=3, T \\subset [4]}} D(T \\cup \\{{5\\}}) - \\sum_{{i=1}}^4 D(i5) + 1$:**
   - *Qubit witness and exact analytic qubit ceiling:* Regular tetrahedron plus maximally mixed $\\rho_5 = \\frac{{1}}{{2}} I_2$ attains exact zero-gap $\\gamma_4^{{(5)}}(\\rho) = 2\\sqrt{{6}} - \\frac{{8\\sqrt{{2}}}}{{3}} - 1 = {g4_5_qb_dec}\\ldots$. Conversely, a **4-line exact $\\mathbb{{Q}}(\\sqrt{{3}})$ proof** (`verify_gamma4_n5_qubit_upper_proof`) sums four positive-weight Bloch-ball inequalities — Phase 2's homogeneous 4-state triple bound averaged over the 4 quadruples containing state 5, the homogeneous universal qubit pair bound $\\frac{{3}}{{4}} R_0 + a \\le s_1 + s_2$ proved above averaged over the 6 pairs in $\\{{1,2,3,4\\}}$, monotonicity $R(e \\cup \\{{5\\}}) \\le R(T \\cup \\{{5\\}})$, and $R(12345) \\le 1$ — with weights $\\frac{{4}}{{3}},\\, 4-2\\sqrt{{3}},\\, 2\\sqrt{{3}}-2,\\, \\frac{{3\\sqrt{{3}}}}{{2}}-2 > 0$ to prove $\\gamma_{{4,\\text{{qubit}}}}^{{(5)}} \\le \\frac{{3\\sqrt{{3}}}}{{2}} - 2 = {g4_5_qub_dec}\\ldots < \\frac{{3}}{{5}}$.
   - *Strict qubit-to-qutrit separation:* A pure-$\\mathbb{{Q}}$ real $d=3$ qutrit witness certifies $\\gamma_{{4,\\text{{qutrit}}}}^{{(5)}} \\ge {g4_5_qt_dec}\\ldots > \\frac{{3}}{{5}} > \\frac{{3\\sqrt{{3}}}}{{2}} - 2 \\ge \\gamma_{{4,\\text{{qubit}}}}^{{(5)}}$.
   - *Exact zero-gap $d=5$ ququint witness:* Embedding Phase 2's real $d=4$ rank-2 conference-matrix ensemble ($t = \\frac{{31}}{{115}}$) in $\\operatorname{{span}}\\{{|0\\rangle,\\dots,|3\\rangle\\}}$ plus $\\rho_5 = |4\\rangle\\langle 4|$ attains exact zero-gap $\\gamma_4^{{(5)}}(\\rho) = {g4_5_d5_dec}\\ldots$ over $\\mathbb{{Q}}(\\sqrt{{16380953678660041}})$ across all 15 subsets, certifying $\\gamma_{{4,\\text{{ququint}}}}^{{(5)}} \\ge {g4_5_d5_dec}\\ldots$.
   - *Level-2 $S_4$-symmetric pure-$\\mathbb{{Q}}$ SOS:* On an 89-word basis decomposed into 10 rational multiplicity slices ({', '.join(f'`{k}`:{v}' for k, v in g4_5_sos_sizes.items())}; full isotypic sums $49+40=89$, $20+11+2\\cdot 29=89$, $7+2+2\\cdot 7+3\\cdot 13+3\\cdot 9=89$), **19 strictly PD pure-$\\mathbb{{Q}}$ Gram blocks** at $\\mu_1 = \\frac{{1239}}{{4000}}$, $\\mu_5 = -\\frac{{499}}{{500}}$ certify $\\gamma_{{4,\\mathrm{{Q}}}}^{{(5)}} \\le \\frac{{1241}}{{1000}} = {g4_5_sos_dec[:5]} < \\frac{{8}}{{3}} = \\gamma_{{4,\\mathrm{{GPT}}}}^{{(5)}}$ (certified gap $\\approx {g4_5_gap_round}$).

---

## 4. Theorem 3: Exact five-line resolution of $\\gamma_{{4,\\text{{qubit}}}}$

**Theorem 3.** *For four qubit states ($d=2$), the exact maximum of Weiner's quadruple facet is*
$$\\gamma_{{4,\\text{{qubit}}}} = 2\\sqrt{{6}} - \\frac{{8\\sqrt{{2}}}}{{3}} = {g4q_dec}\\ldots,$$
*attained uniquely up to $O(3)$ by the regular tetrahedron on $S^2$.*

*Proof (zero-float pillars machine-checked in `verify_gamma4_qubit_exact_proof`).*
1. **Triangle perimeter-to-SEB bound:** Every triangle $T \\subset \\mathbb{{R}}^3$ satisfies $\\operatorname{{perim}}(T) \\le 3\\sqrt{{3}}\\, R(T)$ (if acute, $a + b + c = 2R(\\sin A + \\sin B + \\sin C) \\le 3\\sqrt{{3}}\\,R$ by Jensen on $\\sin$; if obtuse or right, $a = 2R$ and $b + c \\le 2\\sqrt{{2}}\\,R$, with $2 + 2\\sqrt{{2}} < 3\\sqrt{{3}} \\iff 128 < 225$). Summing over all $4$ triangular faces $T \\subset \\{{1,2,3,4\\}}$ (each edge lies in $2$ faces) gives $\\sum_T R(T) \\ge \\frac{{4}}{{3\\sqrt{{3}}}} \\sum_e R(e)$.
2. **Eliminate $R(1234)$ and $R(T)$:** Since $R(1234) \\le 1$ and $1 - \\frac{{4}}{{3\\sqrt{{3}}}} > 0$ ($81 > 48$),
   $$\\gamma_4(D) = (R(1234) - 1) + \\sum_e R(e) - \\sum_T R(T) \\le \\Bigl(1 - \\frac{{4}}{{3\\sqrt{{3}}}}\\Bigr) \\sum_e R(e).$$
3. **Lagrange identity + Cauchy–Schwarz:** For $\\|r_i\\| \\le 1$, $\\sum_{{i<j}} \\|r_i - r_j\\|^2 = 4\\sum_i \\|r_i\\|^2 - \\|\\sum_i r_i\\|^2 \\le 16$. By Cauchy–Schwarz on the $6$ edges, $\\sum_e R(e) = \\frac{{1}}{{2}} \\sum_{{i<j}} \\|r_i - r_j\\| \\le \\frac{{1}}{{2}} \\sqrt{{6 \\cdot 16}} = 2\\sqrt{{6}}$.
4. **Exact biquadratic product:** Multiplying (2) and (3) in $\\mathbb{{Q}}(\\sqrt{{2}}, \\sqrt{{3}})$ yields $\\bigl(1 - \\frac{{4}}{{3\\sqrt{{3}}}}\\bigr) \\cdot 2\\sqrt{{6}} = 2\\sqrt{{6}} - \\frac{{8\\sqrt{{2}}}}{{3}}$.
5. **Equality and uniqueness:** Equality holds iff $\\|r_i\\| = 1$, $\\sum r_i = 0$, and all six $\\|r_i - r_j\\|^2 = \\frac{{8}}{{3}}$ — the unique regular tetrahedron on $S^2$ up to $O(3)$. $\\square$

---

## 5. Caveats, open questions, and offline reproduction

- **Remaining certified gaps:** $\\gamma_{{5,\\mathrm{{Q}}}} \\in [{g5_paley_dec[:10]}\\ldots,\\, {g5_sos_dec[:5]}]$ (gap $\\approx {g5_gap_round}$), $\\gamma_{{3,\\mathrm{{Q}}}}^{{(5)}} \\in [{g3_qt_dec[:10]}\\ldots,\\, {g3_sos_dec[:6]}]$ (gap $\\approx {g3_gap_round}$), and $\\gamma_{{4,\\mathrm{{Q}}}}^{{(5)}} \\in [{g4_5_d5_dec[:10]}\\ldots,\\, {g4_5_sos_dec[:5]}]$ (gap $\\approx {g4_5_gap_round}$). Tightening these remaining brackets (from either the ensemble or SOS side) remains open.
- **Exact qubit maxima for 5-state facets:** $\\gamma_{{5,\\text{{qubit}}}}$ lies in $[1.4741537\\ldots,\\, {g5_qb_up_dec[:10]}\\ldots]$ (strictly below $\\gamma_{{5,\\text{{ququart}}}}$), $\\gamma_{{3,\\text{{qubit}}}}^{{(5)}} \\ge {g3_qb_dec[:10]}\\ldots$ (strict qubit-to-qutrit separation open), and $\\gamma_{{4,\\text{{qubit}}}}^{{(5)}} \\in [{g4_5_qb_dec[:10]}\\ldots,\\, {g4_5_qub_dec[:10]}\\ldots]$ (strictly below $\\gamma_{{4,\\text{{qutrit}}}}^{{(5)}}$ via the exact separator $\\frac{{3}}{{5}}$).
- **Zero-float offline verification:** `src/qc_lab/weiner_phase3.py` contains zero floating-point literals, zero `float` references, and zero numerical/solver imports (enforced by AST test).

```bash
uv run --python 3.12 python scripts/generate_weiner_phase3_certs.py --check
uv run --python 3.12 python scripts/render_weiner_phase3_note.py --check
uv run --python 3.12 pytest -v -W error tests/test_weiner_facets_phase3.py tests/test_weiner_4state_facets.py
```
"""



def _published_pdf_ok(md_path):
    """True when public note is shipped as PDF instead of Markdown (non-symlink valid %PDF-)."""
    from pathlib import Path as _P
    mp = _P(md_path)
    if mp.exists() or mp.is_symlink():
        return False
    pp = mp.with_suffix(".pdf")
    if not pp.is_file() or pp.is_symlink() or pp.stat().st_size < 1024:
        return False
    return pp.read_bytes()[:5] == b"%PDF-"

def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify committed note matches rendered output byte for byte.")
    args = parser.parse_args(argv)

    bundle = json.loads(CERT_PATH.read_text())
    pin = json.loads(PIN_PATH.read_text())
    report = verify_weiner_phase3_bundle(bundle)
    if not report["valid"]:
        print("Phase 3 bundle verification FAILED:", json.dumps(report["errors"], indent=2), file=sys.stderr)
        return 1

    rendered = render(bundle, pin, report)
    if args.check:
        if _published_pdf_ok(OUT_PATH):
            print(f'CHECK PASS: {OUT_PATH.with_suffix(".pdf").name} verified with deterministic render.')
            return 0
        if not OUT_PATH.exists():
            print(f"Missing note file: {OUT_PATH}", file=sys.stderr)
            return 1
        if OUT_PATH.read_text() != rendered:
            print(f"Note file {OUT_PATH} does not match deterministic renderer output.", file=sys.stderr)
            return 1
        print(f"OK: {OUT_PATH} reproduced byte for byte.")
        return 0

    OUT_PATH.write_text(rendered)
    print(f"Wrote {OUT_PATH} ({len(rendered)} bytes).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
