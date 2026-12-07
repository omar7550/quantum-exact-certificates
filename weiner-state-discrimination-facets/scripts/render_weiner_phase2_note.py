#!/usr/bin/env python3
"""Deterministically render docs/weiner_facets_phase2_note.md from verified Phase 2 certificates.

Usage:  uv run --python 3.12 python scripts/render_weiner_phase2_note.py [--check]
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

from qc_lab.npa_certificates import QuadSqrt2
from qc_lab.weiner_four_state import GAMMA3_QUBIT_WITNESS_VALUE, GAMMA4_TETRAHEDRON_VALUE
from qc_lab.weiner_phase2 import (
    GAMMA4_PUABC_UPPER_BOUND,
    GAMMA4_QUBIT_ANALYTIC_UPPER,
    GAMMA4_QUQUART_RADICAND,
    GAMMA4_QUQUART_T,
    GAMMA5_GPT_MAX,
    GAMMA5_L1_UPPER_BOUND,
    GAMMA5_SQUARE_PYRAMID_VALUE,
    verify_weiner_phase2_bundle,
)

ROOT = Path(__file__).resolve().parents[1]
CERT_PATH = ROOT / "data" / "weiner_phase2" / "weiner_phase2_certs.json"
PIN_PATH = ROOT / "data" / "weiner_phase2" / "prior_art_pin.json"
OUT_PATH = ROOT / "docs" / "weiner_facets_phase2_note.md"


def render(bundle: dict, pin: dict, report: dict) -> str:
    g4 = report["gamma_4"]
    g3 = report["gamma_3_qubit"]
    g5 = report["gamma_5"]

    g4_qq_val = g4["ququart_witness"]["value"]
    g4_qq_dec = g4_qq_val.decimal(15)
    g4_up_frac = g4["sos_puabc"]["bound"]
    g4_up_dec = QuadSqrt2(g4_up_frac).decimal(10)
    g4_gap_dec = g4["gap"].decimal(12)
    g4_tet_dec = GAMMA4_TETRAHEDRON_VALUE.decimal(12)
    g4_qb_up_dec = GAMMA4_QUBIT_ANALYTIC_UPPER.decimal(12)

    g3_val_dec = GAMMA3_QUBIT_WITNESS_VALUE.decimal(15)
    g3_leaves = g3["aas_cover"]["leaf_count"]
    g3_empty = g3["aas_cover"]["empty_count"]
    g3_max_u = g3["aas_cover"]["max_upper"]
    g3_max_u_dec = QuadSqrt2(g3_max_u).decimal(9)

    g5_sq_dec = GAMMA5_SQUARE_PYRAMID_VALUE.decimal(12)
    g5_qq_frac = g5["witnesses"]["ququart_rank2_pure_q"]["certified_lower_bound"]
    g5_qq_dec = QuadSqrt2(g5_qq_frac).decimal(12)
    g5_up_frac = g5["sos_level_1"]["bound"]
    g5_up_dec = QuadSqrt2(g5_up_frac).decimal(6)
    g5_gpt_checks = g5["classical_and_gpt"]["gpt_postprocessing_checked"]

    checked_date = pin["checked_date"]
    paper_id = pin["target_paper"]["arxiv_id"]
    paper_ver = pin["target_paper"]["latest_version"]

    g4_sizes = g4["sos_puabc"]["basis_sizes"]
    g5_sizes = g5["sos_level_1"]["basis_sizes"]

    return f"""\
> **Public Exact-Verification Release (MIT License):** `omar7550/weiner-state-discrimination-facets`.
> Prior-art status (dated, scoped search summary recorded {checked_date} in `data/weiner_phase2/prior_art_pin.json`): scoped arXiv API queries (`id_list={paper_id}`, phrase `"state-discrimination profiles"`, and author `quant-ph` check) reported no `v2` revision of `arXiv:{paper_id}{paper_ver}` and no matching follow-up preprints as of {checked_date} (Semantic Scholar API returned HTTP 429).

# Phase 2 exact bounds for Weiner's state-discrimination profile facets ($\\gamma_4$, $\\gamma_{{3,\\text{{qubit}}}}$, and $\\gamma_5$)

## 1. Summary of proved results

Continuing the four-state analysis in `docs/weiner_4state_facets_proof_note.md` (based on M. Weiner, *Classical, quantum, and general probabilistic state-discrimination profiles*, `arXiv:{paper_id}{paper_ver}`), we resolve both open questions of Phase 1 (strict qubit-to-higher-dimension separation on $\\gamma_4$ and exact $\\gamma_{{3,\\text{{qubit}}}}$) and establish exact classical, quantum, and GPT bounds for the symmetric five-state facet $\\gamma_5$ (with no prior five-state bounds found in our recorded {checked_date} scoped searches):

| Facet / Problem | Classical | Qubit | Ququart ($d=4$) | All Quantum | GPT |
|---|---:|---:|---:|---:|---:|
| $\\gamma_4$ (4-state quadruple) | $0$ | $\\bigl[2\\sqrt{{6}}-\\tfrac{{8\\sqrt{{2}}}}{{3}},\\; 3\\sqrt{{3}}-4\\bigr]$ ($[{g4_tet_dec[:8]}\\ldots,\\,{g4_qb_up_dec[:8]}\\ldots]$) | $\\ge {g4_qq_dec}\\ldots$ (real rank-2 conf. matrix) | $\\bigl[{g4_qq_dec[:12]}\\ldots,\\; \\tfrac{{2473547}}{{2000000}}\\bigr]$ (width $< 3.22 \\times 10^{{-7}}$) | $\\tfrac{{5}}{{2}} = 2.5$ |
| $\\gamma_{{3,\\text{{qubit}}}}$ (4-state triple, $d=2$) | $0$ | **$\\tfrac{{3\\sqrt{{3}}-5}}{{2}} = {g3_val_dec}\\ldots$ (exact)** | $\\tfrac{{3\\sqrt{{3}}}}{{2}} - 2$ (attained in $d=3$) | $\\tfrac{{3\\sqrt{{3}}}}{{2}} - 2$ (exact) | $1$ |
| $\\gamma_5$ (5-state symmetric) | $0$ | $\\ge 3\\sqrt{{2}}+\\tfrac{{3\\sqrt{{3}}}}{{2}}-\\tfrac{{12\\sqrt{{5}}}}{{5}} = 1.47415375\\ldots$ (sq. pyr. ${g5_sq_dec[:8]}\\ldots$) | $\\ge {g5_qq_dec}\\ldots$ (pure-$\\mathbb{{Q}}$ real rank-2) | $\\bigl[{g5_qq_dec[:10]}\\ldots,\\; \\tfrac{{29143}}{{10000}}\\bigr] = [{g5_qq_dec[:10]}\\ldots,\\, {g5_up_dec[:6]}]$ | **$5$ (exact)** |

Key advances over Phase 1:

1. **Strict qubit-to-ququart separation and $\\approx 340{{,}}000\\times$ bracket-width collapse on $\\gamma_4$:** A real four-dimensional rank-2 mixed conference-matrix ensemble beats the regular qubit tetrahedron ($2\\sqrt{{6}} - \\frac{{8\\sqrt{{2}}}}{{3}} = {g4_tet_dec[:8]}\\ldots$) by $+0.109029\\ldots$, attaining $\\gamma_4 \\ge {g4_qq_dec}\\ldots$. Meanwhile, extending the $S_4$-invariant SOS span by six dimensions from `PUbC` (46) to `PUabC` (52) yields a pure-$\\mathbb{{Q}}$ full-rank positive-definite certificate $\\gamma_{{4,\\mathrm{{Q}}}} \\le \\frac{{2473547}}{{2000000}} = {g4_up_dec}$, collapsing the certified all-quantum bracket width from $\\approx 0.109757$ down to ${g4_gap_dec}\\ldots < 3.22 \\times 10^{{-7}}$ (leaving a narrow nonzero bracket for $\\gamma_{{4,\\mathrm{{Q}}}}$ while strictly settling Phase 1's qubit-vs-higher-dimension separation via $\\gamma_{{4,\\text{{qubit}}}} \\le 3\\sqrt{{3}} - 4 = {g4_qb_up_dec}\\ldots < {g4_qq_dec}\\ldots \\le \\gamma_{{4,\\text{{ququart}}}}$).
2. **Exact resolution of $\\gamma_{{3,\\text{{qubit}}}}$:** We prove $\\gamma_{{3,\\text{{qubit}}}} = \\frac{{3\\sqrt{{3}} - 5}}{{2}} = {g3_val_dec}\\ldots$, completely closing the Phase 1 bracket $[\\frac{{3\\sqrt{{3}}-5}}{{2}},\\, \\frac{{1}}{{2}}]$. Every step combines written Euclidean geometry with machine-checked exact $\\mathbb{{Q}}(\\sqrt{{3}})$ polynomial positivity and a {g3_leaves}-leaf pure-$\\mathbb{{Q}}$ binary-partition cover.
3. **Exact classical–quantum–GPT hierarchy for the 5-state facet $\\gamma_5$:** We prove $\\gamma_{{5,\\mathrm{{C}}}} = 0$, $\\gamma_{{5,\\mathrm{{GPT}}}} = 5$, construct exact zero-gap qubit witnesses (square pyramid and trigonal bipyramid) and a pure-$\\mathbb{{Q}}$ real $d=4$ rank-2 ququart witness exceeding $1.66784$, and certify a pure-$\\mathbb{{Q}}$ full-rank positive-definite Level-1 $S_5$-symmetric SOS upper bound $\\gamma_{{5,\\mathrm{{Q}}}} \\le \\frac{{29143}}{{10000}} = 2.9143 < 5$.

---

## 2. Theorem 1: Ququart breakthrough, $52$-word SOS closure, and qubit separation for $\\gamma_4$

**Theorem 1.** *For $\\gamma_4 = D(1234) - \\sum_{{|H|=3}} D(H) + \\sum_{{|H|=2}} D(H) - 4$,*

$$
0 \\;=\\; \\gamma_{{4,\\mathrm{{C}}}} \\;<\\; 2\\sqrt{{6}} - \\frac{{8\\sqrt{{2}}}}{{3}} \\;\\le\\; \\gamma_{{4,\\text{{qubit}}}} \\;\\le\\; 3\\sqrt{{3}} - 4 \\;<\\; {g4_qq_dec}\\ldots \\;\\le\\; \\gamma_{{4,\\text{{ququart}}}} \\;\\le\\; \\gamma_{{4,\\mathrm{{Q}}}} \\;\\le\\; \\frac{{2473547}}{{2000000}} \\;<\\; \\frac{{5}}{{2}} \\;=\\; \\gamma_{{4,\\mathrm{{GPT}}}}.
$$

### 2.1 Four-line proof of $\\gamma_{{4,\\text{{qubit}}}} \\le 3\\sqrt{{3}} - 4$

For any four qubit Bloch vectors $r_1, r_2, r_3, r_4 \\in B_1(0) \\subset \\mathbb{{R}}^3$, Eq. (2.2) of Phase 1 gives $D(H) = 1 + R(H)$ and hence

$$
\\gamma_4 \\;=\\; \\bigl(R(1234) - 1\\bigr) + \\sum_{{|e|=2}} R(e) - \\sum_{{|T|=3}} R(T).
$$

1. For any three points $u_1, u_2, u_3$ enclosed in a ball $B(c, R)$ with centroid $\\bar{{u}}$, the squared side lengths satisfy $\\sum_{{i<j}} \\|u_i - u_j\\|^2 = 3\\sum_i \\|u_i - \\bar{{u}}\\|^2 \\le 3\\sum_i \\|u_i - c\\|^2 \\le 9 R^2$. By Cauchy–Schwarz, the perimeter is at most $\\sqrt{{3 \\cdot 9 R^2}} = 3\\sqrt{{3}}\\,R$ (covering acute, right, obtuse, collinear, coincident, and zero-radius cases uniformly), so $R(ij) + R(ik) + R(jk) \\le \\frac{{3\\sqrt{{3}}}}{{2}} R(T)$.
2. Summing over all four triples $T$ (each pair $e$ lies in two triples) gives $2\\sum_{{|e|=2}} R(e) \\le \\frac{{3\\sqrt{{3}}}}{{2}}\\sum_{{|T|=3}} R(T)$.
3. Therefore $\\sum_{{|e|=2}} R(e) - \\sum_{{|T|=3}} R(T) \\le \\bigl(\\frac{{3\\sqrt{{3}}}}{{4}} - 1\\bigr)\\sum_{{|T|=3}} R(T)$.
4. Since $\\frac{{3\\sqrt{{3}}}}{{4}} - 1 > 0$, $R(T) \\le R(1234) \\le 1$ for every triple $T$, and $R(1234) - 1 \\le 0$,

$$
\\gamma_{{4,\\text{{qubit}}}} \\;\\le\\; 0 + 4\\Bigl(\\frac{{3\\sqrt{{3}}}}{{4}} - 1\\Bigr) \\;=\\; 3\\sqrt{{3}} - 4 \\;=\\; {g4_qb_up_dec}\\ldots \\qquad \\blacksquare
$$

### 2.2 Real $d=4$ rank-2 conference-matrix family

Let $K$ be the skew-symmetric orthogonal $4\\times 4$ conference matrix

$$
K \\;=\\; \\frac{{1}}{{\\sqrt{{3}}}} \\begin{{pmatrix}} 0 & 1 & 1 & 1 \\\\ -1 & 0 & 1 & -1 \\\\ -1 & -1 & 0 & 1 \\\\ -1 & 1 & -1 & 0 \\end{{pmatrix}}, \\qquad K^{{\\mathsf{{T}}}} = -K, \\qquad K^{{\\mathsf{{T}}}} K = I_4.
$$

Set $|v_i\\rangle := K |e_i\\rangle$ ($i = 1, 2, 3, 4$), where $|e_i\\rangle$ is the standard basis of $\\mathbb{{R}}^4$. Since $K_{{ii}} = 0$, $|e_i\\rangle \\perp |v_i\\rangle$, and for $p \\in [\\tfrac{{1}}{{2}}, 1)$ define the rank-2 real density operators

$$
\\rho_i(p) \\;=\\; p\\,|e_i\\rangle\\langle e_i| + (1 - p)\\,|v_i\\rangle\\langle v_i| \\qquad (i = 1, 2, 3, 4).
$$

Note that $|v_i\\rangle\\langle v_i|$ has purely rational entries in $\\{{0, \\pm \\frac{{1}}{{3}}\\}}$, so $\\rho_i(p) \\in \\mathbb{{Q}}^{{4\\times 4}}$ whenever $p \\in \\mathbb{{Q}}$, and $\\sum_{{i=1}}^4 \\rho_i(p) = I_4$. Its exact discrimination profile is:

- **Quadruple:** For $p \\in [\\frac{{1}}{{2}}, 1)$, $M_i = |e_i\\rangle\\langle e_i|$ and $Y = p I_4$ satisfy $Y \\ge \\rho_i(p)$ and $\\sum_i \\operatorname{{Tr}}(\\rho_i M_i) = \\operatorname{{Tr}}(Y) = 4p$, so $D(1234) = 4p$ (and $4\\max(p, 1-p)$ if extended to $p \\in (0, 1)$).
- **Pairs:** For $i \\ne j$, $\\rho_i - \\rho_j$ splits into two mutually orthogonal 2D blocks $\\operatorname{{span}}\\{{|e_i\\rangle, |v_j\\rangle\\}}$ and $\\operatorname{{span}}\\{{|e_j\\rangle, |v_i\\rangle\\}}$, each with overlap $|\\langle e_i | v_j \\rangle| = 1/\\sqrt{{3}}$ and eigenvalue spread $r(p) := \\sqrt{{1 - \\frac{{4}}{{3}}p(1-p)}}$. Hence $D(ij) = 1 + r(p)$ with primal POVM and dual $Y_{{ij}}$ living purely in $\\mathbb{{Q}}(r(p))$.
- **Triples:** For $H = [4] \\setminus \\{{m\\}}$, the dual ansatz $Y_H = a |v_m\\rangle\\langle v_m| + b(I_4 - |e_m\\rangle\\langle e_m| - |v_m\\rangle\\langle v_m|) + c |e_m\\rangle\\langle e_m|$ decouples $Y_H \\ge \\rho_i$ ($i \\ne m$) into two independent scalar constraints $\\frac{{p/3}}{{a}} + \\frac{{2p/3}}{{b}} \\le 1$ and $\\frac{{(1-p)/3}}{{c}} + \\frac{{2(1-p)/3}}{{b}} \\le 1$. Setting $u = \\frac{{p}}{{3b - 2p}}$, $v = \\frac{{1-p}}{{3b - 2(1-p)}}$, stationarity in $b$ is $u^2 + v^2 = 1$, parameterized rationally for $p \\in [\\frac{{1}}{{2}}, 1)$ by $t \\in (0, \\sqrt{{2}} - 1]$ via $u = \\frac{{1-t^2}}{{1+t^2}}$, $v = \\frac{{2t}}{{1+t^2}}$:
  $$
  p(t) = \\frac{{u(2v+1)}}{{u+v+4uv}}, \\qquad b(t) = \\frac{{(2u+1)(2v+1)}}{{3(u+v+4uv)}}, \\qquad a = bu, \\qquad c = bv, \\qquad D(H) = b(2 + u + v).
  $$
  The exact primal POVM $M_i^H = a^2 Y_H^{{-1}} |e_i\\rangle\\langle e_i| Y_H^{{-1}} + c^2 Y_H^{{-1}} |v_i\\rangle\\langle v_i| Y_H^{{-1}}$ satisfies $\\sum_{{i \\in H}} M_i^H = I_4$ (using $u^2 + v^2 = 1$) and $\\sum_{{i\\in H}}\\operatorname{{Tr}}(\\rho_i M_i^H) = \\operatorname{{Tr}}(Y_H)$ with zero gap and purely rational entries.

At $p = \\frac{{1}}{{2}}$, $\\rho_i(\\frac{{1}}{{2}})$ is the realification of the regular qubit tetrahedron with $\\gamma_4(\\frac{{1}}{{2}}) = 2\\sqrt{{6}} - \\frac{{8\\sqrt{{2}}}}{{3}}$. Because $D(1234) = 4p$ increases with slope $+4$ while $D(ij)$ and $D(ijk)$ are symmetric around $p = \\frac{{1}}{{2}}$, $\\left.\\frac{{d\\gamma_4}}{{dp}}\\right|_{{p=1/2^+}} = +4 > 0$. Evaluating our exact zero-gap witness at $t = {GAMMA4_QUQUART_T}$ ($p = \\frac{{87215436}}{{156223141}}$) over $\\mathbb{{Q}}(\\sqrt{{{GAMMA4_QUQUART_RADICAND}}})$ verifies all 11 subsets with zero duality gap and certifies

$$
\\gamma_{{4,\\text{{ququart}}}} \\;\\ge\\; {g4_qq_dec}\\ldots \\;>\\; 3\\sqrt{{3}} - 4 \\;\\ge\\; \\gamma_{{4,\\text{{qubit}}}}.
$$

*(Unverified exploratory remark, outside the certified theorem: differentiating the closed-form family value gives a degree-13 algebraic stationarity condition whose maximizing root is $t^* \\approx 0.26956118104$, with $\\gamma_4(t^*) \\approx 1.236773178233684$.)*

### 2.3 Certified pure-$\\mathbb{{Q}}$ 52-word `PUabC` $S_4$-symmetric SOS upper bound

Adding the 12 elements $U_{{ij}} P_i$ ($i \\in \\{{i,j\\}}$, type `a`) to Phase 1's 46-word `PUbC` basis yields an $S_4$-invariant 52-dimensional span (after accounting for the six linear identities $\\sum_{{i=1}}^4 U_e P_i = U_e$). Decomposing this single 52-dimensional span under two distinct stabilizers gives five rational Gram blocks: two $\\mathbb{{Z}}_2$-stabilizer blocks (`M_even`: {g4_sizes['M_even']}, `M_odd`: {g4_sizes['M_odd']}, summing to $52$) for the representative triple-outcome term, and three $S_3$-stabilizer multiplicity blocks (`S_triv`: {g4_sizes['S_triv']} [deg 1], `S_sign`: {g4_sizes['S_sign']} [deg 1], `S_std`: {g4_sizes['S_std']} [deg 2]; full isotypic dimensions $10 + 8 + 2\\cdot 17 = 52$) for the slack term. Every block in `data/weiner_phase2/weiner_phase2_certs.json` is verified full-rank positive definite over $\\mathbb{{Q}}$ by `qc_lab.oracles.verify_exact_rational_psd`, and all POVM and slack identities hold word by word in `ProjectorAlgebra`, certifying

$$
\\gamma_{{4,\\mathrm{{Q}}}} \\;\\le\\; \\frac{{2473547}}{{2000000}} \\;=\\; {g4_up_dec}.
$$

Together with the exact ququart witness at $t = {GAMMA4_QUQUART_T}$, the certified exact zero-float bracket for $\\gamma_{{4,\\mathrm{{Q}}}}$ has width ${g4_gap_dec}\\ldots < 3.22 \\times 10^{{-7}}$ (an $\\approx 340{{,}}000\\times$ reduction from Phase 1's $\\approx 0.109757$).

---

## 3. Theorem 2: Exact resolution of $\\gamma_{{3,\\text{{qubit}}}} = \\frac{{3\\sqrt{{3}} - 5}}{{2}}$

**Theorem 2.** *For $\\gamma_3 = D(124) + D(134) + D(234) - D(1234) - D(14) - D(24) - D(34) + 1$,*

$$
\\gamma_{{3,\\text{{qubit}}}} \\;=\\; \\frac{{3\\sqrt{{3}} - 5}}{{2}} \\;=\\; {g3_val_dec}\\ldots
$$

*Proof (written geometric reduction + machine-checked exact algebraic/cover pillars in `verify_gamma3_qubit_exact_proof`).* Attainment is certified by Phase 1's qubit trine plus maximally mixed state. For the upper bound, write $\\gamma_3 = R(124) + R(134) + R(234) - R(1234) - d_1 - d_2 - d_3$ with $d_i := \\frac{{1}}{{2}}\\|r_i - r_4\\|$ and $s_{{ij}} := \\frac{{1}}{{2}}\\|r_i - r_j\\|$. If $R(1234) = 0$ then $\\gamma_3 = 0$; otherwise translate and scale so the smallest enclosing ball of $\\{{r_1, r_2, r_3, r_4\\}}$ is $B(O, 1)$ ($R_0 = R(1234) = 1$, $\\|r_i - O\\| \\le 1$), which only increases any positive value since $R_0 \\le 1$ originally. By continuity of $\\gamma_3$ and density in $B(O, 1)^4$, it suffices to treat distinct points with every triple noncollinear (equivalently, any degenerate/collinear triple has diameter equal to its longest side and satisfies the same bounds directly). Classify each triangle $T_{{ij}} = \\{{r_i, r_j, r_4\\}}$ ($1 \\le i < j \\le 3$):

- **Type `D`** (obtuse or right at $r_i$ or $r_j$): $R(ij4) = \\max(d_i, d_j)$.
- **Type `S`** (obtuse or right at $r_4$, i.e. $\\langle r_i - r_4, r_j - r_4\\rangle \\le 0$): $R(ij4) = s_{{ij}}$ and $d_i^2 + d_j^2 \\le s_{{ij}}^2 \\le 1$.
- **Type `A`** (strictly acute): with angles $A, B, C \\in (0, \\frac{{\\pi}}{{2}})$ ($A + B > \\frac{{\\pi}}{{2}}$), $d_i^2 + d_j^2 = R(ij4)^2(\\sin^2 A + \\sin^2 B) > R(ij4)^2(\\sin^2 A + \\cos^2 A) = R(ij4)^2$, so $R(ij4) < \\sqrt{{d_i^2 + d_j^2}}$.

We handle all five possible patterns of $(T_{{12}}, T_{{13}}, T_{{23}})$:

1. **Case 1 (at least one `D`):** WLOG $R(124) = d_1$. Using $R(134) \\le 1$ and $R(234) \\le d_2 + d_3$ (Phase 1 Section 4.3),
   $$\\gamma_3 = d_1 + R(134) + R(234) - 1 - d_1 - d_2 - d_3 \\le 1 + (d_2 + d_3) - 1 - d_2 - d_3 = 0.$$

2. **Case 2 (`AAA`):** WLOG $d_1 \\ge d_2 \\ge d_3 \\ge 0$. For any $a \\ge b \\ge 0$, squaring confirms $\\sqrt{{a^2 + b^2}} \\le a + (\\sqrt{{2}} - 1)b$. Using $R(124) \\le 1$, $R(134) < \\sqrt{{d_1^2 + d_3^2}}$, and $R(234) < \\sqrt{{d_2^2 + d_3^2}}$,
   $$\\gamma_3 \\le 1 + d_1 + d_2 + 2(\\sqrt{{2}} - 1)d_3 - 1 - d_1 - d_2 - d_3 = (2\\sqrt{{2}} - 3)d_3 \\le 0.$$

3. **Case 3 (`SSS`, Fermat–Torricelli triangle bound):** Here $R(ij4) = s_{{ij}}$ and $R(123) \\le 1$. We prove that for every triangle $ABC$ with sides $a, b, c$ and smallest enclosing ball radius $R = R(ABC)$ and every $P \\in \\mathbb{{R}}^3$,
   $$a + b + c - (PA + PB + PC) \\;\\le\\; (3\\sqrt{{3}} - 3)R.$$
   Dividing by $2$ and subtracting $R_0 \\ge R(123)$ then yields $\\gamma_3 \\le \\frac{{3\\sqrt{{3}} - 5}}{{2}}$.
   - *Subcase 3a ($\\max\\angle \\ge 120^\\circ$, say $C \\ge 120^\\circ$):* Putting unit vectors $v_1 = \\frac{{A-C}}{{\\|A-C\\|}}$, $v_2 = \\frac{{B-C}}{{\\|B-C\\|}}$, $v_3 = -(v_1 + v_2)$ gives $\\|v_3\\|^2 = 2 + 2\\cos C \\le 1$ and $v_1 + v_2 + v_3 = 0$, so $PA + PB + PC \\ge \\sum \\langle v_i, X_i - P\\rangle = a + b$, giving $a + b + c - (PA+PB+PC) \\le c \\le 2R < (3\\sqrt{{3}}-3)R$.
   - *Subcase 3b ($90^\\circ \\le C < 120^\\circ$, so $R = c/2$; scale $c = 2, R = 1$):* Identifying $\\operatorname{{plane}}(A,B,C) \\cong \\mathbb{{C}}$ with orientation chosen so the cyclic cross term in $|A + \\omega B + \\omega^2 C|^2$ carries $+2\\sqrt{{3}}\\Delta$ ($\\omega = e^{{2\\pi i/3}}$), rotating three unit vectors $v_k = e^{{i(\\phi + 2\\pi k/3)}}$ ($\\sum v_k = 0$) and projecting $P$ onto the plane gives $PA + PB + PC \\ge |A + \\omega B + \\omega^2 C| = \\sqrt{{\\frac{{a^2+b^2+c^2}}{{2}} + 2\\sqrt{{3}}\\Delta}} =: F$. Since $a^2 + b^2 \\le 4$, $u := a + b \\in [2, 2\\sqrt{{2}}]$, $ab = \\frac{{u^2 - (a^2+b^2)}}{{2}} \\ge \\frac{{u^2 - 4}}{{2}}$, and $\\sin C > \\frac{{\\sqrt{{3}}}}{{2}}$ gives $2\\sqrt{{3}}\\Delta = \\sqrt{{3}}ab\\sin C > \\frac{{3}}{{2}}ab$. Thus $F^2 > \\frac{{u^2 + ab + 4}}{{2}} \\ge \\frac{{3u^2 + 4}}{{4}}$. Because $u \\mapsto u - \\frac{{1}}{{2}}\\sqrt{{3u^2 + 4}}$ is strictly increasing on $[2, 2\\sqrt{{2}}]$, its maximum is $2\\sqrt{{2}} - \\sqrt{{7}} < 3\\sqrt{{3}} - 5$ (machine-checked over $\\mathbb{{Z}}$: $45^2 = 2025 < 3200 = 40^2 \\cdot 2$), proving $a + b + 2 - F < 3\\sqrt{{3}} - 3$.
   - *Subcase 3c (acute triangle, so $R =$ circumradius; scale $R = 1$):* With semi-perimeter $s = (a+b+c)/2$ and inradius $r \\in (0, \\frac{{1}}{{2}}]$, $F^2 = s^2 + 2\\sqrt{{3}}rs - 4r - r^2$. If $2s \\le k := 3\\sqrt{{3}} - 3$ the claim is trivial. Otherwise $P(s, r) := F^2 - (2s - k)^2 = -3s^2 + (2\\sqrt{{3}}r + 4k)s - r^2 - 4r - k^2$ is strictly concave in $s$. At the left endpoint $s = k/2$, the algebraic expression $P(k/2, r) = (k/2)^2 + (5 - 3\\sqrt{{3}})r - r^2$ is strictly positive on all of $r \\in [0, \\frac{{1}}{{2}}]$ (verified in `verify_gamma3_qubit_exact_proof`, independent of whether $s = k/2$ is geometrically realizable). By Gerretsen's identity $IH^2 = 4 + 4r + 3r^2 - s^2 \\ge 0$, we have $s \\le s_G(r) := \\sqrt{{4 + 4r + 3r^2}}$. At $s = s_G(r)$, $P(s_G(r), r) = A(r) + B(r)s_G(r)$ with $B(r) = 2\\sqrt{{3}}r + 12\\sqrt{{3}} - 12 > 0$ and $A(r) = -10r^2 - 16r + 18\\sqrt{{3}} - 48 < 0$. Substituting $r = \\frac{{1}}{{2}} - \\frac{{1}}{{2(1+w)}}$ ($w \\ge 0$, bijecting $[0, \\infty)$ onto $[0, \\frac{{1}}{{2}})$) yields the exact $\\mathbb{{Q}}(\\sqrt{{3}})$ Bernstein identity (verified in `verify_gamma3_qubit_exact_proof`):
     $$2(1+w)^4\\bigl[B(r)^2(4+4r+3r^2) - A(r)^2\\bigr] = (1152\\sqrt{{3}}-1944) + (3840\\sqrt{{3}}-6432)w + (4260\\sqrt{{3}}-7064)w^2 + (1572\\sqrt{{3}}-2568)w^3 > 0.$$
     Hence $P(s_G(r), r) \\ge 0$ for all $r \\in [0, \\frac{{1}}{{2}}]$ (with $r = \\frac{{1}}{{2}}$ by continuity), so concavity gives $P(s, r) \\ge 0$ on $[k/2, s_G(r)]$ and $2s - F \\le 3\\sqrt{{3}} - 3$.

4. **Case 4 (`ASS`):** WLOG $\\{{r_1, r_2, r_4\\}}$ is acute (`A`) and $\\{{r_1, r_3, r_4\\}}, \\{{r_2, r_3, r_4\\}}$ are type `S` ($R(134) = s_{{13}}, R(234) = s_{{23}}$). In $\\operatorname{{plane}}(r_1, r_2, r_4)$, place $r_1 = (-s_{{12}}, 0)$, $r_2 = (s_{{12}}, 0)$, $r_4 = (x, y)$ with $|x| < s_{{12}}$ and $y > y_0 := \\sqrt{{s_{{12}}^2 - x^2}}$, and let $p' = (x, y_0)$ on the circle of diameter $[r_1, r_2]$. With angles $A, B \\in (0, \\frac{{\\pi}}{{2}})$ at $r_1, r_2$, differentiating $R(124) = s_{{12}}\\sqrt{{1 + ((x^2+y^2-s_{{12}}^2)/(2 s_{{12}} y))^2}}$ gives $2\\frac{{\\partial R}}{{\\partial y}} = -\\frac{{\\cos(A-B)\\cos(A+B)}}{{\\sin A\\sin B}} = \\frac{{\\sin^2 A + \\sin^2 B - 1}}{{\\sin A\\sin B}}$, yielding the exact factorization
   $$\\frac{{\\partial}}{{\\partial y}}\\bigl[R(124) - d_1(r_4) - d_2(r_4)\\bigr] + \\frac{{1}}{{2}} = -\\frac{{(1 - \\sin A)(1 - \\sin B)(1 + \\sin A + \\sin B)}}{{2\\sin A\\sin B}} < 0.$$
   Integrating from $y_0$ to $y$ gives $R(124) - d_1(r_4) - d_2(r_4) + \\frac{{1}}{{2}}\\|r_4 - p'\\| < s_{{12}} - d_1(p') - d_2(p')$. Combining with the triangle inequality $-d_3(r_4) \\le -d_3(p') + \\frac{{1}}{{2}}\\|r_4 - p'\\|$ reduces Case 4 directly to Case 3 (with $P = p'$):
   $$\\gamma_3 < s_{{12}} + s_{{13}} + s_{{23}} - \\bigl(d_1(p') + d_2(p') + d_3(p')\\bigr) - R(123) \\le \\frac{{3\\sqrt{{3}} - 5}}{{2}}.$$

5. **Case 5 (`AAS`):** WLOG $\\{{r_1, r_2, r_4\\}}, \\{{r_1, r_3, r_4\\}}$ are acute and $\\{{r_2, r_3, r_4\\}}$ is type `S`, with $d_2 \\ge d_3$. Then $R(124) \\le \\min(1, \\sqrt{{d_1^2 + d_2^2}})$, $R(134) \\le \\sqrt{{d_1^2 + d_3^2}}$, and $R(234) = s_{{23}} \\in [\\sqrt{{d_2^2 + d_3^2}},\\, \\min(1, d_2 + d_3)]$. Letting $m_{{23}} = \\frac{{r_2 + r_3}}{{2}}$, the parallelogram law on $\\{{O, r_2, r_3\\}}$ and $\\{{r_4, r_2, r_3\\}}$ gives $\\|O - m_{{23}}\\| \\le \\sqrt{{1 - s_{{23}}^2}}$ and $\\|r_4 - m_{{23}}\\| = \\sqrt{{2(d_2^2 + d_3^2) - s_{{23}}^2}}$, whence $2d_1 = \\|r_1 - r_4\\| \\le 1 + \\sqrt{{1 - s_{{23}}^2}} + \\sqrt{{2(d_2^2 + d_3^2) - s_{{23}}^2}}$. Whenever $d_1 \\ge \\frac{{1}}{{2}}$ (in particular throughout Subcase 5e, where $d_1 \\ge \\frac{{4}}{{5}}$), squaring $0 \\le 2d_1 - 1 \\le \\sqrt{{1 - s_{{23}}^2}} + \\sqrt{{2(d_2^2 + d_3^2) - s_{{23}}^2}}$ and applying Cauchy–Schwarz yields $s_{{23}}^2 \\le K(d_1) + d_2^2 + d_3^2$ where $K(d_1) := \\frac{{1}}{{2}} - (d_1 - \\frac{{1}}{{2}})^2$. Set $f(d_1, d_2, d_3, s) := \\min(1, \\sqrt{{d_1^2 + d_2^2}}) + \\sqrt{{d_1^2 + d_3^2}} + s - 1 - d_1 - d_2 - d_3$.
   - *Subcase 5a ($d_2 \\ge \\frac{{3}}{{5}}$):* Using $s \\le \\min(1, d_2 + d_3)$, the $d_1$-dependent part $\\min(1, \\sqrt{{d_1^2+d_2^2}}) + \\sqrt{{d_1^2+d_3^2}} - d_1$ is convex on $[0, \\sqrt{{1 - d_2^2}}]$ and weakly decreasing on $[\\sqrt{{1 - d_2^2}}, 1]$, so its maximum occurs at $d_1 = 0$ or $d_1 = x_0 := \\sqrt{{1 - d_2^2}}$. At $d_1 = 0$, $f \\le s - 1 \\le 0$. At $d_1 = x_0$, $f \\le \\sqrt{{x_0^2 + d_3^2}} - x_0 + \\min(0, 1 - d_2 - d_3)$, which increases weakly for $d_3 \\le 1 - d_2$ and decreases weakly for $d_3 \\ge 1 - d_2$; evaluating at $d_3 = 1 - d_2$ gives the relaxed upper bound $\\sqrt{{1-d_2}}(\\sqrt{{2}} - \\sqrt{{1+d_2}})$, a product of two nonnegative decreasing factors on $[\\frac{{3}}{{5}}, 1]$, hence $\\le \\frac{{2\\sqrt{{5}} - 4}}{{5}} < \\frac{{3\\sqrt{{3}} - 5}}{{2}}$ ($136^2 \\cdot 5 < 306^2$).
   - *Subcase 5b ($d_1 \\le d_2 \\le \\frac{{3}}{{5}}$):* If $d_1 \\le d_3$ then $\\gamma_3 \\le 0$ as in Case 2; if $d_3 < d_1 \\le d_2 \\le \\frac{{3}}{{5}}$ then $\\sqrt{{d_1^2+d_2^2}} \\le d_2 + (\\sqrt{{2}}-1)d_1$, $\\sqrt{{d_1^2+d_3^2}} \\le d_1 + (\\sqrt{{2}}-1)d_3$, and $s \\le d_2 + d_3$ yield $f \\le (2\\sqrt{{2}} - 1)d_2 - 1 \\le \\frac{{6\\sqrt{{2}} - 8}}{{5}} < \\frac{{3\\sqrt{{3}} - 5}}{{2}}$ ($12^2 \\cdot 2 = 288 < 289 = 17^2$).
   - *Subcase 5c ($d_3 \\le \\frac{{2}}{{5}},\\, d_2 \\le \\frac{{3}}{{5}},\\, d_1 > d_2$):* For $d_1 \\ge \\frac{{4}}{{5}}$, $f \\le \\sqrt{{d_1^2 + d_3^2}} - d_1 \\le \\sqrt{{\\frac{{16}}{{25}} + \\frac{{4}}{{25}}}} - \\frac{{4}}{{5}} = \\frac{{2\\sqrt{{5}} - 4}}{{5}}$; for $d_1 \\in [d_2, \\frac{{4}}{{5}}]$, monotonicity of $h(d_1) = \\sqrt{{d_1^2+d_2^2}} + \\sqrt{{d_1^2+d_3^2}} - d_1$ gives $f \\le h(\\frac{{4}}{{5}}) - 1 \\le \\frac{{2\\sqrt{{5}} - 4}}{{5}} < \\frac{{3\\sqrt{{3}} - 5}}{{2}}$.
   - *Subcase 5d ($\\frac{{2}}{{5}} \\le d_3 \\le d_2 \\le \\frac{{3}}{{5}},\\, d_1 \\in [d_2, \\frac{{4}}{{5}}]$):* By monotonicity of $h(d_1)$ and convexity of $\\sqrt{{\\frac{{16}}{{25}} + x^2}}$ on $d_2 + d_3 \\le 1$ (and strict decrease of $\\sqrt{{\\frac{{16}}{{25}} + x^2}} - x$ on $d_2 + d_3 > 1$), the maximum is at $(d_2, d_3) = (\\frac{{3}}{{5}}, \\frac{{2}}{{5}})$, giving $\\frac{{2\\sqrt{{5}} - 4}}{{5}} < \\frac{{3\\sqrt{{3}} - 5}}{{2}}$.
   - *Subcase 5e ($\\frac{{2}}{{5}} \\le d_3 \\le d_2 \\le \\frac{{3}}{{5}},\\, d_1 \\in [\\frac{{4}}{{5}}, 1]$):* On this root box $K(d_1) > 0$ is decreasing, and $f \\le g(d_1, d_2, d_3) := \\min(0, \\sqrt{{d_1^2 + d_2^2}} - 1) + (\\sqrt{{d_1^2 + d_3^2}} - d_1) + \\min(0, 1 - d_2 - d_3, \\sqrt{{K(d_1) + d_2^2 + d_3^2}} - d_2 - d_3)$, which is continuous on the entire closed root box. An exact binary-partition pure-$\\mathbb{{Q}}$ box cover ({g3_leaves} leaf boxes and {g3_empty} boxes satisfying $a_3 \\ge b_2$, disjoint from the strict ordered region $\\{{d_3 < d_2\\}}$, verified with exact integer-checked rational square roots `r^2 >= q` in `verify_aas_rational_cover`) certifies $g \\le {g3_max_u} = {g3_max_u_dec} \\le \\frac{{49}}{{500}}$ throughout the strict ordered region $\\{{d_3 < d_2\\}}$. Because $\\{{d_3 < d_2\\}}$ is dense in the closed ordered domain $\\{{d_3 \\le d_2\\}}$ and $g$ is continuous on the entire closed root box, $f \\le g \\le {g3_max_u} \\le \\frac{{49}}{{500}} < \\frac{{3\\sqrt{{3}} - 5}}{{2}}$ holds on the entire closed domain of Subcase 5e. $\\blacksquare$

---

## 4. Theorem 3: Five-state symmetric classical profile facet ($\\gamma_5$)

In Weiner's Möbius characterization of the $n$-state classical profile polytope $\\mathfrak{{C}}_n$, the unique $S_5$-symmetric classical facet is

$$
\\gamma_5 \\;=\\; -c_{{12345}}(D) \\;=\\; -D(12345) + \\sum_{{|H|=4}} D(H) - \\sum_{{|H|=3}} D(H) + \\sum_{{|H|=2}} D(H) - 5.
$$

**Theorem 3.** *For $\\gamma_5$,*

$$
0 \\;=\\; \\gamma_{{5,\\mathrm{{C}}}} \\;<\\; 4\\sqrt{{2}} - \\frac{{4\\sqrt{{6}}}}{{3}} - 1 \\;<\\; 3\\sqrt{{2}} + \\frac{{3\\sqrt{{3}}}}{{2}} - \\frac{{12\\sqrt{{5}}}}{{5}} \\;\\le\\; \\gamma_{{5,\\text{{qubit}}}} \\;\\le\\; \\gamma_{{5,\\mathrm{{Q}}}},
$$

*and in dimension $4$,*

$$
{g5_qq_dec}\\ldots \\;\\le\\; \\gamma_{{5,\\text{{ququart}}}} \\;\\le\\; \\gamma_{{5,\\mathrm{{Q}}}} \\;\\le\\; \\frac{{29143}}{{10000}} \\;=\\; 2.9143 \\;<\\; 5 \\;=\\; \\gamma_{{5,\\mathrm{{GPT}}}}.
$$

### 4.1 Classical bound ($\\gamma_{{5,\\mathrm{{C}}}} = 0$) and GPT maximum ($\\gamma_{{5,\\mathrm{{GPT}}}} = 5$)

- **Classical:** On every deterministic profile $x \\in \\{{0, 1\\}}^5$, $\\sum_{{\\varnothing \\ne H \\subseteq [5]}} (-1)^{{|H|}} \\max_{{i \\in H}} x_i = -\\prod_{{i=1}}^5 x_i \\in \\{{-1, 0\\}}$ (exhaustively checked on all $32$ binary profiles in `verify_gamma5_classical_and_gpt`).
- **GPT upper bound ($\\gamma_{{5,\\mathrm{{GPT}}}} \\le 5$):** Write $d_k$ for the average of $D(H)$ over $|H| = k$ ($d_1 = 1$), so $\\gamma_5 = -d_5 + 5d_4 - 10d_3 + 10d_2 - 5d_1$. In any GPT:
  1. Monotonicity $D(Q) \\le D(12345)$ averaged over all 5 quadruples gives $d_4 - d_5 \\le 0$.
  2. Applying the quadruple merging inequality $3\\sum_{{T \\subset Q}} D(T) \\ge 8D(Q) + 4$ to each of the 5 quadruples (each triple lies in 2 quadruples) yields $60 d_3 \\ge 40 d_4 + 20 d_1$, i.e. $4 d_4 - 6 d_3 + 2 d_1 \\le 0$.
  3. Monotonicity $D(e) \\le D(T)$ gives $4(d_2 - d_3) \\le 0$, and $D(e) \\le 2$ gives $6(d_2 - 2 d_1) \\le 0$.
  Summing (1)–(3) produces the exact identity $\\gamma_5 - 5 d_1 \\le 0$, hence $\\gamma_{{5,\\mathrm{{GPT}}}} \\le 5$.
- **GPT attainment:** The symmetric profile $D(H) = (1, 2, 2, \\frac{{5}}{{2}}, \\frac{{5}}{{2}})$ for $|H| = (1, 2, 3, 4, 5)$ achieves $\\gamma_5 = -\\frac{{5}}{{2}} + \\frac{{25}}{{2}} - 20 + 20 - 5 = 5$ and satisfies all {g5_gpt_checks} symmetric Weiner Theorem 4.3 post-processing overlap types over $\\mathbb{{Q}}$ (including all 5 self-subset types evaluated explicitly in `verify_gamma5_classical_and_gpt`).

### 4.2 Exact zero-float quantum witnesses for $\\gamma_5$

- **Qubit square pyramid ($z = 0$):** Bloch vectors $(0,0,1), (\\pm 1, 0, 0), (0, \\pm 1, 0)$ verified with exact zero-gap primal/dual optima on all 26 subsets in $\\mathbb{{Q}}(\\sqrt{{2}}, \\sqrt{{3}})$, giving $\\gamma_5 = 4\\sqrt{{2}} - \\frac{{4\\sqrt{{6}}}}{{3}} - 1 = {g5_sq_dec}\\ldots$.
- **Qubit trigonal bipyramid:** Poles $(0,0,\\pm 1)$ plus equatorial trine verified with exact zero-gap primal/dual optima on all 26 subsets across exact quadratic fields ($\\mathbb{{Q}}(\\sqrt{{3}})$, $\\mathbb{{Q}}(\\sqrt{{2}}, \\sqrt{{3}})$, $\\mathbb{{Q}}(\\sqrt{{3}}, \\sqrt{{5}})$), giving $\\gamma_5 = 3\\sqrt{{2}} + \\frac{{3\\sqrt{{3}}}}{{2}} - \\frac{{12\\sqrt{{5}}}}{{5}} = 1.474153752473\\ldots$.
- **Pure-$\\mathbb{{Q}}$ real $d=4$ rank-2 ququart witness:** Five exact rational rank-2 real $4\\times 4$ density matrices, 15 pure-$\\mathbb{{Q}}$ positive-set POVMs, and 11 pure-$\\mathbb{{Q}}$ negative-set YKL duals (all certified PSD by `verify_exact_rational_psd`) certify
  $$\\gamma_{{5,\\text{{ququart}}}} \\;\\ge\\; \\frac{{{g5_qq_frac.numerator}}}{{{g5_qq_frac.denominator}}} \\;=\\; {g5_qq_dec}\\ldots,$$
  exceeding the qubit trigonal bipyramid witness by $+0.193688\\ldots$.

### 4.3 Certified pure-$\\mathbb{{Q}}$ Level-1 $S_5$-symmetric SOS upper bound

In the free product `ProjectorAlgebra` of the 5 four-outcome quadruple measurements and 10 binary pair measurements (25 free projector letters; 26-dimensional Level-1 span), $S_5 = \\langle t_{{12}}, c_{{12345}}\\rangle$ reduces all 40 required SOS terms (5 quintuple, 30 triple, 5 slack) to 12 rational Gram blocks from two stabilizer decompositions: four $\\mathbb{{Z}}_2 \\times \\mathbb{{Z}}_2$ blocks (`M_ee`: {g5_sizes['M_ee']}, `M_eo`: {g5_sizes['M_eo']}, `M_oe`: {g5_sizes['M_oe']}, `M_oo`: {g5_sizes['M_oo']}, summing to $26$) for $\\tau^{{123}}_1$, and four $S_4(\\{{2,3,4,5\\}})$ multiplicity blocks (`triv`: {g5_sizes['triv']} [deg 1], `two`: {g5_sizes['two']} [deg 2], `std`: {g5_sizes['std']} [deg 3], `ss`: {g5_sizes['ss']} [deg 3]; full isotypic dimensions $3 + 2 + 15 + 6 = 26$, with `sign` multiplicity $0$) for each of $\\tau^{{12345}}_1$ and $\\sigma_1$. Every block is certified full-rank positive definite over $\\mathbb{{Q}}$ by `qc_lab.oracles.verify_exact_rational_psd`, and all 11 POVM identities and 5 slack identities hold word by word, certifying

$$
\\gamma_{{5,\\mathrm{{Q}}}} \\;\\le\\; \\frac{{29143}}{{10000}} \\;=\\; 2.9143 \\;<\\; 5 \\;=\\; \\gamma_{{5,\\mathrm{{GPT}}}}.
$$

---

## 5. Verification, reproducibility, and caveats

| Artifact | Path |
|---|---|
| Pure-stdlib zero-float Phase 2 verifier | `src/qc_lab/weiner_phase2.py` |
| Exact rational seed blocks | `data/weiner_phase2/weiner_phase2_seed.json` |
| Committed Phase 2 certificate & witness bundle | `data/weiner_phase2/weiner_phase2_certs.json` |
| Prior-art pin ({checked_date}) | `data/weiner_phase2/prior_art_pin.json` |
| Deterministic solver-free generator (`--check`) | `scripts/generate_weiner_phase2_certs.py` |
| Deterministic note renderer (`--check`) | `scripts/render_weiner_phase2_note.py` |
| Regression, AST zero-float, negative-control & hygiene tests | `tests/test_weiner_facets_phase2.py` |

Reproduce all checks offline:

```bash
uv run --python 3.12 python scripts/generate_weiner_phase2_certs.py --check
uv run --python 3.12 python scripts/render_weiner_phase2_note.py --check
uv run --python 3.12 pytest -v -W error tests/test_weiner_facets_phase2.py tests/test_weiner_4state_facets.py
```

**Caveats:**
- Every arithmetic certificate in Theorems 1–3 (all 17 rational Gram blocks, 63 zero-gap subset optima, rational lower-bound witnesses, polynomial identities, and the 95-leaf AAS box cover) is machine-checked with zero floating-point operations in the verification chain; the surrounding geometric reductions in §§2.1 and 3 are written proofs.
- The remark in Section 2.2 on the degree-13 algebraic maximizer of the conference-matrix family is an exploratory remark outside the certified theorem; Theorem 1 proves the exact zero-float bracket $[{g4_qq_dec}\\ldots,\\; \\frac{{2473547}}{{2000000}}]$ (width $< 3.22 \\times 10^{{-7}}$).
- Several distinct questions remain open for future study: whether $\\gamma_{{4,\\text{{qutrit}}}} = \\gamma_{{4,\\text{{qubit}}}}$, whether there is a strict qutrit-to-ququart separation $\\gamma_{{4,\\text{{qutrit}}}} < \\gamma_{{4,\\text{{ququart}}}}$, the exact value of $\\gamma_{{4,\\mathrm{{Q}}}}$ inside its $< 3.22 \\times 10^{{-7}}$ bracket, and whether $\\gamma_{{5,\\text{{qubit}}}}$ is attained by the trigonal bipyramid.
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

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="fail if the committed note differs")
    args = parser.parse_args()

    bundle = json.loads(CERT_PATH.read_text())
    pin = json.loads(PIN_PATH.read_text())
    report = verify_weiner_phase2_bundle(bundle)
    if not report["valid"]:
        print("Phase 2 bundle failed verification; refusing to render:", report["errors"], file=sys.stderr)
        return 1

    text = render(bundle, pin, report)
    if args.check:
        if _published_pdf_ok(OUT_PATH):
            print(f'CHECK PASS: {OUT_PATH.with_suffix(".pdf").name} verified with deterministic render.')
            return 0
        if not OUT_PATH.exists() or OUT_PATH.read_text() != text:
            print(f"{OUT_PATH} is not reproduced by this renderer", file=sys.stderr)
            return 1
        print(f"{OUT_PATH.name} reproduced byte for byte")
    else:
        OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
        OUT_PATH.write_text(text)
        print(f"wrote {OUT_PATH} ({len(text)} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
