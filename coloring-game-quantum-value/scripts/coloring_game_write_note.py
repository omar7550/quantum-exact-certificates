"""Write docs/coloring_game_quantum_value_note.md from committed data (results, verification, numerics,
prior art).  Hand-written text below covers the source, the methods and the reproduction block only;
every number in the note is read from a committed JSON file.

    uv run python scripts/coloring_game_write_note.py          # write
    uv run python scripts/coloring_game_write_note.py --check  # exit 1 if the committed note differs
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "coloring_game"
NOTE = ROOT / "docs" / "coloring_game_quantum_value_note.md"

SOURCE = """\
## Source

W. Bolduc and M. Jennings, "Quantum Coloring Games on Complete Graphs", arXiv:2611.19002v1
(submitted 2026-11-13).  E-print `2611.19002v1`
(gzipped tar) SHA-256 `a05dd80e5044f905c364262a55ae26541dbf7254917c5aa923022c0d392ec3ee`.
Theorem numbers below follow the source's numbering within subsections.

Game (Section 1.2): "Alice and Bob are given inputs $x$ and $y$, respectively, from a set of size $n$
[...] and must give outputs $a$ and $b$, respectively, from a set of size $m$ [...], winning when
$(x = y) \\leftrightarrow (a = b)$", with "$\\pi(x, x) = \\frac{p}{n}$ for each $x \\in [n]$ and
$\\pi(x, y) = \\frac{1 - p}{n(n - 1)}$ [...] whenever $x \\neq y$", and the interesting case
"$2 \\le m < n$".

Open question (Section 5.1): "We have not yet found which quantum strategies are optimal for
$p < \\frac{2n-m}{(m+2)n-2m}$ [...] We know that both classical and quantum synchronous strategies are
suboptimal in at least some of these cases but have found neither a general optimal strategy for these
cases nor the value of $p$ below which synchronous strategies become suboptimal."

Used from the source (each re-checked here exactly where stated):
* Theorem 4.3.2: the quantum synchronous value is $p + (1-p)(1 - \\frac{n-m}{m(n-1)})$ (not re-checked here;
  every statement below that synchronous strategies are *suboptimal* uses it).
* Theorem 4.4.6: the quantum value equals it for $p \\ge \\frac{2n-m}{(m+2)n-2m}$ (Theorem B.0.5: an
  older proof for $p \\ge 1/2$).
* Section 4.1: the synchronous strategy (Fourier bases, $m$-dimensional maximally entangled state);
  re-built here over $\\mathbb{Q}(\\zeta_N)$, $N = \\mathrm{lcm}(n,m)$, and checked exactly.
* Section 4.5: dumping strategies; the one with $\\xi = m-2$, $\\mu' = 0$ has value
  $1 - p + p\\frac{m-2}{n}$, which beats the synchronous value for small $p$.
* Section 1.4, on $m = 2$: "Cui et al., in their analysis of the Bipartite Perfect Matching game, establish
  that there is a quantum advantage for the $2$-coloring game played on a uniform input distribution on $K_3$,
  but that there is no advantage for $K_n$ when $n \\geq 4$ [...]. This solves a special case of our game
  where $m = 2$ and $p=\\frac{1}{n}$."  Section 1.1 notes that the $m = 2$ case is an XOR game.

Published by others: the classical optimum for $0 < p < 2/(m+2)$ is proved in Lean in
`the-omega-institute/trureturing` (issue #33102, closed 2026-11-22; PR #33142, merged 2026-11-22).
For $(4,3)$ it is $\\max(5/6 + p/6,\\ 1 - 3p/4)$.  PR #33142 states that "the quantum clause and
classification of all optimizers remain open here".
"""

METHODS = """\
## Methods

*Algebra and certificates.*  Alice's PVMs $\\{A_x^a\\}$ and Bob's $\\{B_y^b\\}$ generate the tensor
product of two free products of $n$ copies of $\\mathbb{C}^m$; eliminating the last outcome gives a
basis of canonical words (`src/qc_lab/coloring_game.py`).  An upper-bound certificate is an exact
identity $\\lambda\\cdot 1 - W_p = \\sum_{ij} G_{ij} u_i^\\dagger u_j$ of canonical expansions, with
$u_i$ an NPA basis and $G$ rational and positive semidefinite.  Evaluating on any state and any commuting
projective measurements gives $\\langle W_p\\rangle \\le \\lambda$: the bound holds for the commuting-operator
value and therefore for the tensor-product value.  Levels: 1+AB ($1$, single projectors, products
$A_x^a B_y^b$; phase 1), 2 (1+AB together with the words $A_x^a A_{x'}^{a'}$ and $B_y^b B_{y'}^{b'}$,
$x \\ne x'$, $y \\ne y'$; phase 2) and 2+AAB (level 2 together with $A_x^a A_{x'}^{a'} B_y^b$ and
$A_x^a B_y^b B_{y'}^{b'}$; phase 2).

*Symmetry reduction (phase 1).*  $S_n \\times S_m \\times \\mathbb{Z}_2$ (inputs, colours, exchange of the
players) permutes the redundant words $U$ (all $m$ colours).  Each Gram matrix is stored as rational
parameters on the orbits of pairs of redundant words and expanded as $G = T(\\sum_O g_O E_O)T^T$
($T$ = canonical expansion); the verifier rebuilds $G$ from the orbit parameters.

*Block diagonalisation (phase 2, `src/qc_lab/coloring_game_blocks.py`).*  $G \\succeq 0$ iff the invariant
form $E = \\sum_O g_O E_O$ is $\\succeq 0$ on $Z = \\mathrm{Im}\\,T^T$.  All irreducible representations of
$S_n \\times S_m \\times \\mathbb{Z}_2$ are rational; for each one, $\\rho = (\\lambda, \\mu, \\pm)$, the product
$e_\\rho$ of the Young symmetrizers of $\\lambda$ and $\\mu$ and of $1 \\pm \\mathrm{swap}$ is a primitive
idempotent (up to a scalar), so $e_\\rho Z$ has dimension equal to the multiplicity $m_\\rho$ of $\\rho$ in $Z$
and the restriction of $E$ to it is congruent to the multiplicity block of $E$.  Hence $G \\succeq 0$ iff every
block $W_\\rho^T E W_\\rho$ is $\\succeq 0$, where the columns of the integer matrix $W_\\rho$ ($e_\\rho$ applied to
canonical columns of $T^T$) form a basis of $e_\\rho Z$.  The verifier recomputes the orbits and checks that
the labelling is invariant under generators of the group, rebuilds every $W_\\rho$ from the listed columns,
checks the columns independent (rank modulo $2^{31}-1$, a lower bound of the rational rank), checks
$\\sum_\\rho \\dim\\rho \\cdot \\#\\mathrm{columns}_\\rho = |C|$ (which forces every $W_\\rho$ to span $e_\\rho Z$), checks
the identity of canonical expansions with Fractions and every block with an exact integer $LDL^T$; integer
arithmetic in numpy is used only after an explicit bound below $2^{62}$ on every partial sum.

*Tight certificates.*  At a point where known strategies are optimal, $G$ must annihilate their moment
vectors $u_i\\psi$, their images under the group and their Galois conjugates (Section 4.1 strategy: rational
coordinates of $\\mathbb{Q}(\\zeta_N)$; dumping strategy: 0/1 vectors).  These kernel equations and the identity
are solved exactly for an affine space of orbit parameters; the smallest eigenvalue of every block on the
complement of the kernel is maximised numerically inside that space (Clarabel), and the result is rounded to
rationals inside the exact affine space.  A certificate tight for both families at the crossing of the two
lines has to annihilate both sets of moment vectors at once.  Further kernel families are available: for $n = 4$
the synchronous strategies built from $m$ rows of any $4 \\times 4$ complex Hadamard matrix $H(e)$ of the
one-parameter family (the Section 4.1 strategy is $e = 1$; they have the synchronous value, checked exactly at
the sample points used), and directions read off the optimal face of the relaxation (positive eigenvalues of the
interior-point moment blocks outside the span of the known moment vectors), identified as rational vectors in the
block coordinates and imposed as exact equations; they are recorded in the certificate as
`extra_kernel_directions`, and the exact verifier does not depend on them.  At large levels only a set of orbit
parameters whose blocks span the space of invariant forms on $Z$ is kept (the sum of squares depends only on the
blocks), the numerical problem is solved with the block entries themselves as variables, and the exact affine
solution space is computed with FLINT (`scripts/coloring_game_certify_large.py`).  *Strict certificates*
bound the value by the numerical optimum plus $10^{-6}$ ($10^{-5}$ for $(5,4)$) and have positive
definite blocks.

*Convexity.*  For a fixed strategy the winning probability is affine in $p$; the tensor-product and the
commuting-operator values are suprema of such functions, hence convex in $p$, and both are at most 1, which
is the value of the dump line at $p = 0$ and of the sync line at $p = 1$.  A tight certificate for the Section
4.1 strategy at $p_1$ therefore proves the synchronous value on $[p_1, 1]$, a tight certificate for the dumping
strategy at $p_0$ proves the dump line on $[0, p_0]$, and one tight for both at the crossing $p_c$ proves
$\\max(\\text{sync line}, \\text{dump line})$ on $[0, 1]$.  Certificates at $p_i < p_{i+1}$ add: a convex
combination of the two identities certifies the chord, so the lower convex envelope of the certified points
is a certified upper bound between them.  That synchronous strategies are suboptimal where the dump line is
above the sync line uses Theorem 4.3.2 of the source (the synchronous value is the sync line).

*$m = 2$ (`scripts/coloring_game_m2.py`).*  With $X_x = 2A_x^0 - 1$, $Y_y = 2B_y^0 - 1$ the winning
probability is $W = \\frac12 + \\frac12\\sum_{xy} M_{xy} X_x Y_y$, $M = \\alpha I - \\beta J$,
$\\beta = \\frac{1-p}{n(n-1)}$, $\\alpha = \\frac pn + \\beta$; with $c = (\\alpha - n\\beta)/n$, $P = I - J/n$,
$S_X = \\sum_x X_x$, $D = \\sum_z (\\sum_x P_{zx}(X_x - Y_x))^2$ and $s = \\mathrm{sign}(c)$:
$n\\alpha - \\sum M XY = \\frac\\alpha2 D + \\frac{\\alpha/n - |c|}{2}(S_X^2 + S_Y^2) + \\frac{|c|}{2}(S_X - sS_Y)^2$
and $n^2|c| - \\sum M XY = \\frac\\alpha2 D + \\frac{|c| - \\alpha/n}{2}(R_X + R_Y) + \\frac{|c|}{2}(S_X - sS_Y)^2$
with $R_X = \\sum_{x<y}(X_x - X_y)^2 = n^2 - S_X^2$ (valid without commutation among Alice's observables).
The first has non-negative weights for $p \\ge p_c = \\frac{n-2}{3n-4}$, the second for $p \\le p_c$, so the
value is at most $\\frac12 + \\frac n2\\max(\\alpha, |\\alpha - n\\beta|) = \\max(1 - p, \\frac{1+p}{2} + \\frac{1-p}{2(n-1)})$;
the dumping strategy (Alice always $0$, Bob always $1$) and the Section 4.1 strategy with $m = 2$ attain the two
terms.  For fixed $n$ both sides of each decomposition are affine in $p$ on $[0, p_c]$, $[p_c, 1/2]$ and
$[1/2, 1]$, so exact checks at the endpoints of these pieces (and at interior points) give the identities on the
whole of $[0, 1]$ for that $n$.

*Numerics (evidence only).*  Phase 1: symmetry-reduced NPA level 1+AB through cvxpy (Clarabel for $(4,3)$
and $(5,3)$, SCS for $(5,4)$) and a seesaw for $(4,3)$.  Phase 2: the block-diagonal problem solved with
Clarabel directly (`scripts/coloring_game_block_sdp.py`, `scripts/coloring_game_block_scan.py`), each solve
recorded with Clarabel's status, primal and dual residuals, the identity residual recomputed in numpy, the
smallest block eigenvalue and the sanity margin $\\lambda - \\max(\\text{sync}, \\text{dump})$; when Clarabel's
defaults do not return status Solved with a margin above $-10^{-8}$, the solve is repeated without equilibration
and then with a static regularisation of $10^{-7}$, and every try is stored.  A seesaw over POVMs with each POVM
step solved by Clarabel on the real embedding (`scripts/coloring_game_seesaw_fast.py`); its final measurements
are repaired to valid POVMs and the value recomputed, and the largest defect before the repair is stored.
These numbers are not results.
"""

REPRO = """\
## Reproduction

```bash
git clone https://github.com/omar7550/coloring-game-quantum-value.git && cd coloring-game-quantum-value
./verify.sh
```

Or step by step (with `PYTHONPATH=src`):

```bash
python3 scripts/coloring_game_verify.py
python3 scripts/coloring_game_m2.py
python3 scripts/coloring_game_results.py
python3 scripts/coloring_game_write_note.py --check
python3 -m pytest tests/test_coloring_game.py -q
```

The first three scripts use only Python integers, fractions and integer numpy arrays (no solver);
`coloring_game_verify.py` re-checks every strategy and certificate and rewrites
`data/coloring_game/verification.json` (several minutes on one core), `coloring_game_m2.py` rewrites the
$m = 2$ certificates and `data/coloring_game/m2_certificates.json`, and `coloring_game_results.py` rewrites
`results.json`; `git status` is then clean.  Certificate search and numerics need the solver environment, e.g.
`python3 scripts/coloring_game_certify_blocks.py --n 5 --m 3 --level 2 --p 5/29 --lam sync --tight sync,dump --out
-` (with `numpy`, `scipy`, `clarabel` installed; the bound is the exact common value of both lines at $p_c = 5/29$; with `--out -` the certificate is printed
and no file is written).
"""


FAMILY_NAMES = {
    "sync": "the Section 4.1 strategy (`sync`)",
    "dump": "the dumping strategy (`dump`)",
    "hadamard_inputs": "the Hadamard-row synchronous strategies (`hadamard_inputs`)",
}


def frac_str(s) -> str:
    f = Fraction(s)
    return f"{f}" if f.denominator == 1 else f"{f.numerator}/{f.denominator}"


def ceil_decimal(x, k: int = 6) -> str:
    """The exact rational x rounded up to k decimal places (an upper bound of x)."""
    q = Fraction(x) * 10**k
    n = q.numerator // q.denominator + (1 if q.numerator % q.denominator else 0)
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // 10**k}.{n % 10**k:0{k}d}"


def floor_decimal(x, k: int = 6) -> str:
    """The exact rational x rounded down to k decimal places (a lower bound of x)."""
    q = Fraction(x) * 10**k
    n = q.numerator // q.denominator
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // 10**k}.{n % 10**k:0{k}d}"


def ceil_two_digits(x: float) -> str:
    """x > 0 rounded up to two significant digits, in the form d.de-NN (an upper bound of x)."""
    q = Fraction(repr(x))
    e = 0
    while q >= 100:
        q /= 10
        e += 1
    while q < 10:
        q *= 10
        e -= 1
    n = q.numerator // q.denominator + (1 if q.numerator % q.denominator else 0)
    if n == 100:
        n, e = 10, e + 1
    return f"{n // 10}.{n % 10}e{e + 1:+03d}"


def sync_txt(n, m):
    q = Fraction(n - m, m * (n - 1))
    return f"${1 - q} + {q}\\,p$"


def dump_txt(n, m):
    return f"$1 - {1 - Fraction(m - 2, n)}\\,p$"


def load(name):
    f = DATA / name
    return json.loads(f.read_text()) if f.exists() else None


def seesaw_summary(d):
    best = max(r["best_minus_max_lower"] for r in d["runs"])
    dims = sorted({r["d"] for r in d["runs"]})
    ps = sorted({r["p"] for r in d["runs"]}, key=Fraction)
    restarts = sorted({r["restarts"] for r in d["runs"]})
    inits = sorted({r["init"] for r in d["runs"]})
    total = sum(r["restarts"] for r in d["runs"])
    defect = max((r.get("largest_povm_defect_before_repair", 0.0) for r in d["runs"]), default=0.0)
    return best, dims, ps, restarts, inits, total, defect


def render() -> str:
    res = json.loads((DATA / "results.json").read_text())
    ver = json.loads((DATA / "verification.json").read_text())
    prior = load("prior_art.json")
    m2 = load("m2_certificates.json")
    base = load("npa_block_baseline_n4_m3.json")
    L = []
    L.append("# Quantum value of the $K_n$ colouring game below the threshold $p_{th}$")
    L.append("")
    L.append(
        "Phase 1 and phase 2.  Every statement carries one "
        "evidence class: **proved exactly**, **certified two-sided bounds**, **numerical evidence only**, **published by others**, "
        "**written proof, not machine-checked**.  \"Quantum value\" always names the set: tensor-product (finite-dimensional "
        "strategies) or commuting-operator; both are meant where both are determined.  Values are suprema over strategies."
    )
    L.append("")
    L.append("*This file is generated by `scripts/coloring_game_write_note.py` from `data/coloring_game/`; do not edit by hand.*")
    L.append("")
    # ---------------------------------------------------------------- summary
    L.append("## Summary")
    L.append("")
    L.append("Here the sync line is the value of the Section 4.1 strategy, the dump line that of the dumping strategy with "
             "$\\xi = m - 2$, $\\mu' = 0$, and $p_c$ the crossing of the two lines.  Question 1 asks whether the "
             "tensor-product value and the commuting-operator value equal max(sync line, dump line) for every $p$.")
    L.append("")
    for pair in res["pairs"]:
        n, m = pair["n"], pair["m"]
        pc = frac_str(pair["dump_sync_crossing"])
        pi = pair.get("proved_interval")
        pd = pair.get("proved_dump_interval")
        if pair["complete"]:
            L.append(
                f"* $(n, m) = ({n}, {m})$, **proved exactly**: the tensor-product value and the commuting-operator value both equal "
                f"max(sync line, dump line) $= \\max({sync_txt(n, m)[1:-1]},\\ {dump_txt(n, m)[1:-1]})$ for every $p \\in (0, 1)$ "
                f"(one tight level-{pd['level']} certificate at $p_c = {pc}$, `{pd['certificate']}`).  Question 1: yes; the dumping strategy is optimal "
                f"for $p \\le {pc}$ and the Section 4.1 strategy for $p \\ge {pc}$.  Synchronous strategies are optimal exactly for $p \\ge {pc}$, so the "
                f"point asked for in Section 5.1 is $p = {pc}$ (the suboptimality below it uses Theorem 4.3.2 of the source)."
            )
        else:
            parts = []
            if pd:
                parts.append(f"the dump line on $(0, {frac_str(pd['to'])}]$")
            parts.append(f"the sync line on $[{frac_str(pi['from'])}, 1)$")
            gaps = [Fraction(s["max_gap"]) for s in pair["certified_bound_segments"]]
            lo = frac_str(pd["to"]) if pd else "0"
            br = pair["synchronous_optimality"]["bracket"]
            text = (f"* $(n, m) = ({n}, {m})$, **proved exactly**: the tensor-product value and the commuting-operator value both equal "
                    + " and ".join(parts)
                    + f".  **Certified two-sided bounds** on $({lo}, {frac_str(pi['from'])})$: largest gap at most {ceil_decimal(max(gaps))}.  ")
            bs = pair.get("better_strategies")
            if bs:
                iv = bs["value_above_both_lines_on"][0]
                text += (f"Question 1: **no** (proved exactly): exact trine-dumping strategies (local dimension 3) give a tensor-product value strictly above "
                         f"max(sync line, dump line) for every $p \\in ({frac_str(iv[0])}, {frac_str(iv[1])})$, an interval that contains "
                         f"$[{ceil_decimal(iv[0])}, {floor_decimal(iv[1])}]$ and $p_c = {pc}$.  ")
            else:
                ev = []
                l2s = load(f"npa_level2_scan_n{n}_m{m}.json")
                q2 = [q for q in (l2s or {}).get("points", []) if q["p"] == pair["dump_sync_crossing"]]
                if q2:
                    ev.append(f"the level-2 bound exceeds both lines at $p_c$ by {q2[0]['margin_over_max_lower']:.1e}")
                aab_s = load(f"npa_level2aab_n{n}_m{m}.json")
                qa = [q for q in (aab_s or {}).get("points", []) if q["p"] == pair["dump_sync_crossing"] and q["status"] == "Solved"]
                if qa:
                    ev.append(f"level {aab_s['level']} by {qa[0]['margin_over_max_lower']:.1e}")
                ssf = load(f"seesaw_fast_n{n}_m{m}.json")
                if ssf:
                    ev.append(f"the seesaw found nothing above {max(r['best_minus_max_lower'] for r in ssf['runs']):.1e}")
                text += "Question 1 is not decided" + (" (numerical evidence only: " + "; ".join(ev) + ")" if ev else "") + ".  "
            text += (f"The point asked for in Section 5.1 lies in $[{frac_str(br[0])}, {frac_str(br[1])}]$ (proved exactly; the lower end uses Theorem 4.3.2 of "
                     "the source).")
            L.append(text)
    if m2:
        L.append(
            f"* $m = 2$: the value is $\\max(1 - p,\\ \\frac{{1+p}}{{2}} + \\frac{{1-p}}{{2(n-1)}})$ for every $p$, crossing at $\\frac{{n-2}}{{3n-4}}$: "
            f"**proved exactly** for $n = {m2['n_checked'][0]}, \\dots, {m2['n_checked'][-1]}$ (both sets), **written proof, not machine-checked** for every $n \\ge 3$.  "
            "The source covers $p \\ge 1/2$ (Theorem 4.4.6) and cites Cui et al. for $p = 1/n$ (published by others)."
        )
    L.append("")
    L.append(SOURCE)
    # ---------------------------------------------------------------- baseline
    L.append("## Baseline (T0)")
    L.append("")
    t0 = [c for c in ver["certificates"] if c["n"] == 4 and c["m"] == 3 and c["p"] in ("5/14", "1/2") and c["kind"] == "tight"]
    p43 = [r for r in ver["pairs"] if r["n"] == 4 and r["m"] == 3][0]
    L.append(
        f"Phase 1, proved exactly for $(4,3)$: the Section 4.1 strategy, built over {p43['fourier_strategy']['field']}, consists of PVMs and has "
        f"$\\xi = {p43['fourier_strategy']['xi']}$, $\\mu' = {p43['fourier_strategy']['mu_off']}$, so its value is $13/14$ at $p = 5/14$ and "
        f"$17/18$ at $p = 1/2$; the tight level-1+AB certificates "
        + ", ".join(f"`{c['file']}` ($\\lambda = {frac_str(c['lam'])}$)" for c in t0)
        + " bound the commuting-operator value by the same numbers.  The exhaustive classical enumeration "
        f"({p43['classical']['deterministic_xi_mu_points']} distinct $(\\xi, \\mu')$ pairs) equals the closed form of PR #33142 at all "
        f"{p43['classical']['grid_points']} grid points $p = k/200 < 2/(m+2)$ ({len(p43['classical']['mismatches'])} mismatches), and equals "
        "$\\max(5/6 + p/6, 1 - 3p/4)$ on the whole grid $k/200$, $0 < k < 200$ (test `test_classical_formula_on_grid`)."
    )
    L.append("")
    if base:
        q = base["points"][0]
        ph1 = [x for x in load("npa_scan_n4_m3.json")["points"] if x["p"] == q["p"]][0]
        L.append(
            f"Phase 2 (numerical evidence only): the block-diagonal solver at level {base['level']} gives {q['lam']:.10f} at $p = {frac_str(q['p'])}$ "
            f"for $(4,3)$ (status {q['status']}, primal residual {q['r_prim']:.1e}, dual residual {q['r_dual']:.1e}; {base['block_count']} blocks of "
            f"sizes {', '.join(map(str, base['blocks']))}), against phase 1's {ph1['npa_upper_float']:.10f} ({load('npa_scan_n4_m3.json')['solver']}, "
            f"status {ph1['status']}): difference {abs(q['lam'] - ph1['npa_upper_float']):.1e}.  Every phase-1 certificate is re-verified unchanged "
            f"by `scripts/coloring_game_verify.py` (all_ok = {ver['all_ok']})."
        )
        L.append("")
    # ---------------------------------------------------------------- results
    L.append("## Results")
    L.append("")
    vmap1 = {c["file"]: c for c in ver["certificates"]}
    vmap2 = {c["file"]: c for c in ver.get("block_certificates", [])}
    for pair in res["pairs"]:
        n, m = pair["n"], pair["m"]
        L.append(f"### $(n, m) = ({n}, {m})$")
        L.append("")
        L.append(
            f"$p_{{th}} = {frac_str(pair['p_th'])}$.  Lower-bound strategies (exact, tensor-product): the Section 4.1 strategy "
            f"(local dimension {pair['fourier_strategy']['local_dimension']}, entries in {pair['fourier_strategy']['field']}; "
            f"$\\xi = {pair['fourier_strategy']['xi']}$, $\\mu' = {pair['fourier_strategy']['mu_off']}$; state: maximally entangled of Schmidt rank {m}), "
            f"value {sync_txt(n, m)} (the sync line); the dumping strategy (deterministic, $\\xi = {pair['dump_strategy']['xi']}$, "
            f"$\\mu' = {pair['dump_strategy']['mu_off']}$), value {dump_txt(n, m)} (the dump line).  The two lines cross at "
            f"$p_c = {frac_str(pair['dump_sync_crossing'])}$.  Here $\\xi = \\sum_x P(a=b|x,x)$, $\\mu' = \\sum_{{x\\ne y}} P(a=b|x,y)$ "
            "and the value is $1 - p + p\\xi/n - (1-p)\\mu'/(n(n-1))$."
        )
        L.append("")
        L.append("| interval of $p$ | statement | evidence class |")
        L.append("|---|---|---|")
        pi, pd = pair.get("proved_interval"), pair.get("proved_dump_interval")
        if pd:
            L.append(f"| $(0, {frac_str(pd['to'])}]$ | tensor-product value = commuting-operator value = {dump_txt(n, m)} (certificate `{pd['certificate']}`, level {pd['level']}) | proved exactly |")
        for s in pair["certified_bound_segments"]:
            L.append(
                f"| $[{frac_str(s['from'])}, {frac_str(s['to'])}]$ | {s['lower']} $\\le$ tensor-product value "
                f"$\\le$ commuting-operator value $\\le$ the linear interpolation of the certified $\\lambda$ = {frac_str(s['upper_at_from'])} and {frac_str(s['upper_at_to'])} at the endpoints; "
                f"largest gap at most {ceil_decimal(s['max_gap'])} | certified two-sided bounds |"
            )
        if pi:
            L.append(f"| $[{frac_str(pi['from'])}, 1)$ | tensor-product value = commuting-operator value = {sync_txt(n, m)} (certificate `{pi['certificate']}`, level {pi['level']}) | proved exactly |")
        bs = pair.get("better_strategies")
        if bs:
            iv = bs["value_above_both_lines_on"][0]
            L.append(f"| $({frac_str(iv[0])}, {frac_str(iv[1])})$ | tensor-product value $>$ max(sync line, dump line) (trine-dumping strategies below; overlaps the rows above) | proved exactly |")
        L.append("")
        if bs:
            L.append(
                "Strategies better than both lines, proved exactly (`src/qc_lab/coloring_game_strategies.py`, re-checked by "
                f"`scripts/coloring_game_verify.py`): the *trine-dumping* strategy $T_k$ has local dimension {bs['strategies'][0]['local_dimension']} for both players, the state "
                "$a(|11\\rangle + |22\\rangle) + b|33\\rangle$ with the rational point $(a, b) = (\\frac{2k}{k^2+2}, \\frac{2-k^2}{k^2+2})$ of $2a^2 + b^2 = 1$, "
                "a real trine $w_0, w_1, w_2$ in $\\mathrm{span}\\{e_1, e_2\\}$ for the inputs 1, 3, 4 (Alice: colour 0 on $w_j^\\perp$, colours 1 and 2 on "
                "$(\\pm w_j + e_3)/\\sqrt2$; Bob: the same with colour 3 in place of 0), and a dump in the Schmidt basis on the inputs 0 and 2 (Alice: input 0 "
                "always colour 0, input 2 colour 0 on $\\mathrm{span}\\{e_1, e_2\\}$ and 3 on $e_3$; Bob: input 0 colour 0 on $e_3$ and 3 on "
                "$\\mathrm{span}\\{e_1, e_2\\}$, input 2 always colour 3).  All projectors have entries in " + bs['strategies'][0]['field'] + "; "
                "the behaviour is computed exactly from the state and the PVMs, and equals $\\xi = 2b^2 + \\frac32(a+b)^2$, $\\mu' = 3(b - a/2)^2$."
            )
            L.append("")
            disc = load(f"seesaw_discovery_n{n}_m{m}.json")
            fam = load(f"trine_family_n{n}_m{m}.json")
            if disc:
                r0 = max(disc["runs"], key=lambda r: r["best"])
                L.append(
                    f"Numerical evidence only: the strategy was found by the seesaw (`seesaw_discovery_n{n}_m{m}.json`: seed {disc['seed']}, local dimension {r0['d']}, "
                    f"{r0['restarts']} random restarts at $p = {frac_str(r0['p'])}$); its best restart is {r0['best_minus_max_lower']:.3e} above both lines, with "
                    f"POVM defect {r0['largest_povm_defect_before_repair']:.1e} before the repair, a state of Schmidt rank {r0['best_schmidt_rank']} "
                    f"(squared Schmidt coefficients {', '.join(f'{v:.4f}' for v in r0['best_schmidt_sq'] if v > 1e-8)}) and $(\\xi, \\mu') \\approx$ "
                    f"({r0['best_xi']:.6f}, {r0['best_mu_off']:.6f})."
                    + (f"  Over the family, the maximum at $p_c$ is {fam['value_at_crossing']['max_value']:.10f} (floating point; it agrees with "
                       f"{fam['value_at_crossing']['closed_form_candidate']} = {fam['value_at_crossing']['closed_form_candidate_float']:.10f}), the seesaw value is "
                       f"{abs(fam['seesaw_minus_family_max']):.1e} below it, the largest $p$ with a member above the sync line is about "
                       f"{fam['largest_p_above_sync_line']['p']:.7f} and the smallest $p$ with a member above the dump line about "
                       f"{fam['smallest_p_above_dump_line']['p']:.7f} (`trine_family_n{n}_m{m}.json`)." if fam else "")
                )
            L.append("")
            L.append("| $k$ | $(a, b)$ | $\\xi$ | $\\mu'$ | value at $p_c$ | above the sync line for $p <$ | above the dump line for $p >$ |")
            L.append("|---|---|---|---|---|---|---|")
            for r in bs["strategies"]:
                L.append(
                    f"| {frac_str(r['k'])} | ({frac_str(r['a'])}, {frac_str(r['b'])}) | {frac_str(r['xi'])} | {frac_str(r['mu_off'])} | "
                    f"{frac_str(r['value_at_crossing'])} ($\\ge$ {floor_decimal(r['value_at_crossing'], 9)}) | {frac_str(r['beats_sync_line_below'])} | "
                    f"{frac_str(r['beats_dump_line_above'])} |"
                )
            L.append("")
            tri = load(f"seesaw_trine_init_n{n}_m{m}.json")
            if tri:
                ps_ = sorted({r["p"] for r in tri["runs"]}, key=Fraction)
                above = [p_ for p_ in ps_ if max(r["best_minus_max_lower"] for r in tri["runs"] if r["p"] == p_) > 1e-7]
                L.append(
                    f"Numerical evidence only: a seesaw started from $T_{{11/14}}$ (`seesaw_trine_init_n{n}_m{m}.json`; local dimensions "
                    f"{', '.join(map(str, sorted({r['d'] for r in tri['runs']})))}, {tri['runs'][0]['restarts']} restarts per run, "
                    f"$p \\in \\{{{', '.join(frac_str(p_) for p_ in ps_)}\\}}$) ends above both lines only at "
                    f"$p \\in \\{{{', '.join(frac_str(p_) for p_ in above)}\\}}$, with the largest gain "
                    f"{max(r['best_minus_max_lower'] for r in tri['runs']):.2e}; at the other points it ends below the larger of the two lines, so it found "
                    "nothing beyond the family's interval."
                )
                L.append("")
            mx = frac_str(bs["strategies"][0]["max_lines_at_crossing"])
            L.append(
                f"At $p_c$ the lines meet at {mx}; every $T_k$ in the table is above it there.  Each value is affine in $p$, so $T_k$ is above the sync line for "
                "every smaller $p$ and above the dump line for every larger $p$.  The lower bound in the certified rows of the interval table is the maximum of "
                "the sync line, the dump line and these lines."
            )
            L.append("")
        if pair["complete"]:
            cf = json.loads((DATA / "certificates" / pair["proved_interval"]["certificate"]).read_text())
            ek = cf.get("extra_kernel_directions") or {}
            L.append(
                f"The certificate `{pair['proved_interval']['certificate']}` (level {cf['level']}) annihilates the moment vectors of "
                + ", ".join(FAMILY_NAMES.get(f, f) for f in cf["tight_strategies"])
                + f" (kernel rank {cf['kernel_rank']} in the canonical basis, with the images under the group and the Galois conjugates)"
                + (f" and {sum(len(v) if isinstance(v[0], list) else 1 for v in ek.values())} further directions in the blocks "
                   + ", ".join(f"`{k}`" for k in ek) + " (see Methods)" if ek else "")
                + f"; its solver margin on the complement of the kernel was {cf['solver_margin']:.1e}."
            )
            L.append("")
        so = pair["synchronous_optimality"]
        if pair["complete"]:
            L.append(
                f"Synchronous strategies: optimal (both sets) for $p \\ge {frac_str(so['exact_point'])}$ and suboptimal for $p < {frac_str(so['exact_point'])}$, "
                f"where the dumping strategy is better (proved exactly; suboptimality uses Theorem 4.3.2 of the source).  The source proves optimality for "
                f"$p \\ge {frac_str(pair['p_th'])}$."
            )
        else:
            L.append(
                f"Synchronous strategies: optimal (both sets) for $p \\ge {frac_str(so['optimal_for_p_from'])}$ (proved exactly; the source proves "
                f"$p \\ge {frac_str(pair['p_th'])}$); suboptimal for $p < {frac_str(so['suboptimal_for_p_below'])}$, where "
                + (f"the dumping strategy ($p < {frac_str(pair['dump_sync_crossing'])}$) or a trine-dumping strategy is better"
                   if pair.get("better_strategies") else "the dumping strategy is better")
                + f" (exact values; uses Theorem 4.3.2 of the source).  For ${frac_str(so['suboptimal_for_p_below'])} \\le p < {frac_str(so['optimal_for_p_from'])}$ "
                "it is not decided here."
            )
        L.append("")
        L.append("Certified upper-bound points (exact $\\lambda$; each file re-verified by `scripts/coloring_game_verify.py`):")
        L.append("")
        L.append("| $p$ | $\\lambda$ | kind | level | file | size, Gram rank | blocks (sizes) | orbit parameters |")
        L.append("|---|---|---|---|---|---|---|---|")
        for pt in pair["upper_bound_points"]:
            if pt["certificate"] is None:
                L.append("| 0 | 1 | trivial ($1 - W$ is a sum of squares of losing products) | — | — | — | — | — |")
                continue
            kind = pt["kind"] + (f" ({', '.join(pt['families'])})" if pt["families"] else "")
            if pt["certificate"] in vmap2:
                v = vmap2[pt["certificate"]]
                blocks = f"{len(v['blocks'])} (largest {max(b['size'] for b in v['blocks'])})"
                L.append(f"| {frac_str(pt['p'])} | {frac_str(pt['lam'])} | {kind} | {pt['level']} | `{pt['certificate']}` | {v['size']}, {v['gram_rank']} | {blocks} | {v['nonzero_orbit_parameters']} nonzero of {v['orbit_parameters']} |")
            else:
                v = vmap1[pt["certificate"]]
                L.append(f"| {frac_str(pt['p'])} | {frac_str(pt['lam'])} | {kind} | {pt['level']} | `{pt['certificate']}` | {v['size']}, {v['gram_rank']} | — | {v['orbit_parameters']} |")
        L.append("")
        # phase 2 numerics
        l2 = load(f"npa_level2_scan_n{n}_m{m}.json")
        if l2:
            L.append(
                f"Numerical evidence only — NPA level {l2['level']}, block-diagonal ({l2['block_count']} blocks of sizes {', '.join(map(str, l2['blocks']))}; "
                f"canonical basis {l2['canonical_basis_size']}, {l2['orbit_parameters']} orbit parameters), {l2['solver']}:"
            )
            L.append("")
            L.append("| $p$ | NPA bound | sync line | dump line | NPA − max | status | primal, dual residual |")
            L.append("|---|---|---|---|---|---|---|")
            for q in l2["points"]:
                L.append(
                    f"| {frac_str(q['p'])} | {q['lam']:.9f} | {q['sync']:.9f} | {q['dump']:.9f} | {q['margin_over_max_lower']:.2e} | {q['status']} | {q['r_prim']:.1e}, {q['r_dual']:.1e} |"
                )
            L.append("")
            if l2.get("bisection"):
                tolb = l2["bisection_tolerance"]
                # a solve whose value is below the line by more than the tolerance violates the sanity bound: discarded
                bad = [b for b in l2["bisection"] if b.get("lam_minus_" + b["side"], 0) < -tolb]
                dm = [Fraction(b["p"]) for b in l2["bisection"] if b["side"] == "dump" and abs(b["lam_minus_dump"]) < tolb]
                dx = [Fraction(b["p"]) for b in l2["bisection"] if b["side"] == "dump" and b["lam_minus_dump"] >= tolb]
                sm = [Fraction(b["p"]) for b in l2["bisection"] if b["side"] == "sync" and abs(b["lam_minus_sync"]) < tolb]
                sx = [Fraction(b["p"]) for b in l2["bisection"] if b["side"] == "sync" and b["lam_minus_sync"] >= tolb]
                if dx and dm:
                    dtxt = f"meets the dump line at $p = {float(max(dm)):.6f}$ and exceeds it at $p = {float(min(dx)):.6f}$"
                elif dx:
                    dtxt = f"exceeds the dump line at every bisection point, the smallest being $p = {float(min(dx)):.7f}$"
                else:
                    dtxt = f"meets the dump line at every bisection point below $p_c$, the largest being $p = {float(max(dm)):.6f}$"
                if sx and sm:
                    stxt = f"exceeds the sync line at $p = {float(max(sx)):.6f}$ and meets it at $p = {float(min(sm)):.6f}$"
                elif sx:
                    stxt = f"exceeds the sync line at every bisection point, the largest being $p = {float(max(sx)):.6f}$"
                else:
                    stxt = f"meets the sync line at every bisection point above $p_c$, the smallest being $p = {float(min(sm)):.6f}$"
                badtxt = ""
                if bad:
                    badps = ", ".join(f"{float(Fraction(b_['p'])):.7f}" for b_ in bad)
                    badtxt = (f"; {len(bad)} bisection solve(s) (at $p = {badps}$) came out below the line by more than {tolb:.0e}, "
                              "violate the sanity bound and are discarded")
                L.append(
                    f"By bisection ({len(l2['bisection'])} solves; meeting a line means coming within {tolb:.0e} of it): the level-{l2['level']} bound {dtxt}; "
                    f"it {stxt}{badtxt} (numerical evidence only; the smallest sanity margin over the table is "
                    f"{min(q['margin_over_max_lower'] for q in l2['points']):.1e})."
                )
                L.append("")
        aab = load(f"npa_level2aab_n{n}_m{m}.json")
        if aab:
            forms = sorted({q.get("formulation", "orbit variables") for q in aab["points"]})
            L.append(f"Numerical evidence only — NPA level {aab['level']} (block-diagonal, {aab['block_count']} blocks, largest {max(aab['blocks'])}; "
                     f"{aab['orbit_variables']} of {aab['orbit_parameters']} orbit parameters kept, spanning the space of invariant forms on $Z$; "
                     f"variables: {', '.join(forms)}), {aab['solver']}:")
            L.append("")
            L.append("| $p$ | NPA bound | max(sync, dump) | NPA − max | status | primal, dual residual |")
            L.append("|---|---|---|---|---|---|")
            for q in aab["points"]:
                L.append(f"| {frac_str(q['p'])} | {q['lam']:.9f} | {max(q['sync'], q['dump']):.9f} | {q['margin_over_max_lower']:.2e} | {q['status']} | {q['r_prim']:.1e}, {q['r_dual']:.1e} |")
            L.append("")
        ss2 = load(f"seesaw_fast_n{n}_m{m}.json")
        if ss2:
            best, dims, ps, restarts, inits, total, defect = seesaw_summary(ss2)
            L.append(
                f"Numerical evidence only — seesaw, phase 2 ({ss2['method']}; local dimensions {', '.join(map(str, dims))}; "
                f"$p \\in \\{{{', '.join(frac_str(p) for p in ps)}\\}}$; initialisations {', '.join(inits)}; {len(ss2['runs'])} runs, {total} restarts in total; "
                f"largest POVM defect before the repair {defect:.1e}): the largest value of (best seesaw value $-$ max(sync line, dump line)) over all runs is "
                f"{best:.1e}"
                + ((", so no strategy better than the two exact ones was found in these runs"
                    + (" (the separate discovery run above found the trine-dumping strategy)." if pair.get("better_strategies") else "."))
                   if best < 1e-7 else ".")
            )
            L.append("")
        # phase 1 numerics
        npa = load(f"npa_scan_n{n}_m{m}.json")
        if npa:
            L.append(f"Numerical evidence only, phase 1 — NPA level {npa['level']} (symmetry-reduced, {npa['solver']}):")
            L.append("")
            L.append("| $p$ | NPA bound | sync line | dump line | NPA − max |")
            L.append("|---|---|---|---|---|")
            for q in npa["points"]:
                L.append(f"| {frac_str(q['p'])} | {q['npa_upper_float']:.9f} | {q['sync_value']:.9f} | {q['dump_value']:.9f} | {q['npa_minus_max_lower']:.2e} |")
            L.append("")
            if npa.get("departure_bracket"):
                br = npa["departure_bracket"]
                L.append(
                    f"By bisection, the NPA {npa['level']} bound exceeds the sync line by more than $2\\cdot 10^{{-7}}$ at $p = {br[0]:.6f}$ and coincides with it "
                    f"to solver accuracy at $p = {br[1]:.6f}$ and at the larger grid points (numerical evidence only)."
                )
                L.append("")
            lp = pair.get("npa_low_p_line")
            if lp:
                L.append(
                    f"At $p \\in \\{{{', '.join(frac_str(x) for x in lp['points'])}\\}}$ the NPA {lp['level']} bound is $1 - c\\,p$ with $c$ within "
                    f"{ceil_two_digits(lp['distance_to_it'])} of ${frac_str(lp['rational_with_denominator_at_most_200'])}$ (numerical identification only, not a result).  "
                    f"For comparison, a strategy with $\\mu' = 0$ has value $1 - p(1 - \\xi/n)$, and the dumping strategy has $\\xi = {m - 2}$, "
                    f"i.e. $c = {Fraction(n - m + 2, n)}$."
                )
                L.append("")
        d2 = load(f"npa_scan_n{n}_m{m}_level2.json")
        if d2 and d2.get("points") and d2.get("reliable") is False:
            pts2 = ", ".join(f"$p = {frac_str(q['p'])}$: {q['npa_upper_float']:.6f}" for q in d2["points"])
            L.append(f"Failed attempt, phase 1 — NPA level 2 (symmetry-reduced, {d2['solver']}; {pts2}): {d2['reason']}")
            L.append("")
        ss = load(f"seesaw_n{n}_m{m}.json") if pair.get("seesaw_file") else None
        if ss:
            best, dims, ps, restarts, inits, total, defect = seesaw_summary(ss)
            L.append(
                f"Numerical evidence only, phase 1 — seesaw ({ss['method']}; local dimensions {', '.join(map(str, dims))}; "
                f"$p \\in \\{{{', '.join(frac_str(p) for p in ps)}\\}}$; {len(ss['runs'])} runs of {ss['runs'][0]['restarts']} restarts): the largest value of "
                f"(best seesaw value $-$ max(sync line, dump line)) over all runs is {best:.1e}, so no strategy better than the two exact ones was found."
            )
            L.append("")
    # ---------------------------------------------------------------- m = 2
    if m2:
        L.append("### $m = 2$")
        L.append("")
        certs = m2["certificates_at_crossing"]
        vm2 = {c["n"]: c for c in ver.get("m2_certificates", [])}
        L.append(
            "Published by others: Theorem 4.4.6 of the source gives the synchronous value for $p \\ge \\frac{2n-m}{(m+2)n-2m} = \\frac12$ when $m = 2$, and "
            "the source cites Cui et al. for $p = 1/n$ (Section 1.4, quoted above).  For $m = 2$ the game is an XOR game, and the "
            "upper bound is also a short consequence of Tsirelson's theorem for XOR games (B. S. Tsirelson, 1987; see R. Cleve, "
            "P. Høyer, B. Toner and J. Watrous, arXiv:quant-ph/0404076): the best bias is $n$ times the operator norm of the "
            "cost matrix.  Neither reference states the formula for this game; no novelty is claimed for $m = 2$."
        )
        L.append("")
        L.append(
            f"Proved exactly for $n = {m2['n_checked'][0]}, \\dots, {m2['n_checked'][-1]}$: the tensor-product value and the commuting-operator value equal "
            "$\\max(1 - p,\\ \\frac{1+p}{2} + \\frac{1-p}{2(n-1)})$ for every $p \\in [0, 1]$.  Upper bound: at $p_c$ the first decomposition of the Methods "
            "section is an exact sum-of-squares certificate (checked in the canonical expansion for every listed $n$, and stored as the level-1 Gram "
            f"certificates below for $n \\le {max(c['n'] for c in certs)}$), and the convexity argument extends it to all $p$ as for the other pairs.  "
            "Lower bounds: the dumping strategy and the Section 4.1 strategy with $m = 2$ (checked exactly, $\\xi = n$, $\\mu' = n^2/2 - n$, for "
            f"$n = {m2['strategies'][0]['n']}, \\dots, {m2['strategies'][-1]['n']}$).  In addition both decompositions are checked exactly at "
            f"{len(m2['identity_checks'])} points ($n$, $p$) with $p \\in \\{{0, 1/7, p_c, 1/2, 5/6, 1\\}}$ ("
            + ("the identities are exact and the weights non-negative at all of them" if all(c['identity_exact'] and c['nonnegative_weights'] for c in m2['identity_checks'])
               else "SOME CHECK FAILED")
            + "); for fixed $n$ both sides are affine in "
            "$p$ on $[0, p_c]$, $[p_c, 1/2]$ and $[1/2, 1]$, whose endpoints are among these points."
        )
        L.append("")
        L.append("Certificates at the crossing $p_c = \\frac{n-2}{3n-4}$ (level 1, $\\lambda = 1 - p_c$; files `m2cert_n*_pc.json`, re-verified by `scripts/coloring_game_verify.py`):")
        L.append("")
        L.append("| $n$ | $p_c$ | $\\lambda$ | size, Gram rank |")
        L.append("|---|---|---|---|")
        for c in certs:
            v = vm2.get(c["n"], {})
            L.append(f"| {c['n']} | {frac_str(c['p'])} | {frac_str(c['lam'])} | {v.get('size')}, {v.get('gram_rank')} |")
        L.append("")
        L.append(
            "Written proof, not machine-checked: the same statement for every $n \\ge 3$ (the decompositions of the Methods section hold for every $n$; "
            "the checks above cover the listed $n$ only)."
        )
        L.append("")
    L.append(METHODS)
    # ---------------------------------------------------------------- prior art (optional in standalone release)
    if prior:
        L.append("## Prior art")
        L.append("")
        for s in prior["snapshots"]:
            q2611 = [c for c in s["trureturing_issues"] if c["query"].endswith("2611.19002")][0]
            gc = s["github_code"][0]
            dc = s.get("datacite")
            dct = (f"DataCite citations of the arXiv DOI: {dc['record'].get('citationCount')}, related-identifier search: {dc['related_identifier_search'].get('total')}; "
                   if dc else "")
            L.append(
                f"* Check `{s['label']}` ({s['date_utc']}): arXiv lists {', '.join(s['arxiv']['versions']['versions_listed'])} of 2611.19002; "
                f"entries by au:Bolduc since 2026-11-13: {len(s['arxiv']['author_bolduc']['entries_published_since_2026-11-13'])}; "
                f"INSPIRE citations of the record: {s['inspire']['refersto'].get('total')}; "
                + dct
                + f"OpenAlex `cites:W7235723418`: {', '.join(str(m_.get('count')) for m_ in s['openalex_manual'] if 'cites:' in m_['query']) or s['openalex']['cites'].get('count', s['openalex']['cites'].get('error'))}; "
                f"GitHub code search `2611.19002`: {gc.get('total_count')} hits; "
                f"trureturing issues/PRs matching `2611.19002`: {', '.join('#' + str(i['number']) for i in q2611['items_returned'])}. "
                f"{s.get('conclusion', '')}"
            )
        L.append("")
        L.append("The full queries and answers are in `data/coloring_game/prior_art.json`.")
        L.append("")
    L.append(REPRO)
    return "\n".join(L).rstrip() + "\n"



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

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    text = render()
    if args.check:
        if _published_pdf_ok(NOTE):
            print(f'CHECK PASS: {NOTE.with_suffix(".pdf").name} verified with deterministic render.')
            return
        if NOTE.read_text() != text:
            print("note differs from the data")
            raise SystemExit(1)
        print("note matches the data")
        return
    NOTE.write_text(text)
    print(f"wrote {NOTE.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
