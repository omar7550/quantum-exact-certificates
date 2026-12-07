# Tensor-Product and Commuting-Operator Quantum Values of the $K_n$ Colouring Game Below $p_{\mathrm{th}}$

Self-contained exact-arithmetic strategies, rational NPA sum-of-squares certificates (levels `1+AB`, `2`, `2+AAB`, $m = 2$, Phase 4 universal all-$n$ $m = 3$ symbolic SOS theorem + $(6, 3)/(6, 4)/(6, 5)$ bundles, and Phase 5 universal all-$n$ / all-$(n, m)$ symbolic SOS theorems + $(7, 4)/(7, 5)/(7, 6)/(6, 3)$ zero-remainder bundles), preprint paper ([`paper/note.pdf`](paper/note.pdf), source [`paper/note.tex`](paper/note.tex)), full audited notes ([`docs/coloring_game_quantum_value_note.pdf`](docs/coloring_game_quantum_value_note.pdf), [`docs/coloring_game_phase4_note.pdf`](docs/coloring_game_phase4_note.pdf), [`docs/coloring_game_phase5_note.pdf`](docs/coloring_game_phase5_note.pdf)), and standalone exact Python verification scripts for the complete-graph colouring game of W. Bolduc and M. Jennings, *Quantum Coloring Games on Complete Graphs*, preprint [`arXiv:2611.19002v1`](https://arxiv.org/abs/2611.19002v1) (2026), open question of Section 5.1.

## Phase 4 Addition: Universal All-$n$ $m = 3$ Exact Symbolic SOS Theorem, KRS Non-Synchronous Advantage, & $(6, 3)/(6, 4)/(6, 5)$ Bundles

See [`docs/coloring_game_phase4_note.pdf`](docs/coloring_game_phase4_note.pdf) and `data/coloring_game_phase4/` (verified read-only with pure-Python stdlib arithmetic by `python3 scripts/coloring_game_phase4_certify.py --verify-only` and included in `./verify.sh`):

1. **Universal All-$n$ $m = 3$ Exact Symbolic SOS Theorem (proved exactly):** A single 8-block symbolic certificate (`data/coloring_game_phase4/m3_universal_sos.json`, 215 $S_n$-word orbits, 17 pivots certified strictly positive over $\mathbb{Q}(c)$ on $[7/50, 1 - \sqrt{6}/3)$ via exact `LDL^T` + Sturm root counting, plus 26 concrete pure-`Fraction` `LDL^T` replays) establishes the universal parabola upper bound $P_{n, 3}(p)$ and proves $\omega_q(n, 3; p) = \omega_{qc}(n, 3; p) = S_{n, 3}(p)$ for every $n \ge 6$ and $p \ge p_*(n, 3) \in \mathbb{Q}(\sqrt{6})$ (strictly slashing Bolduc–Jennings Thm 4.4.6 for every $n \ge 6$, asymptotically $(3 - \sqrt{6})/(9 - \sqrt{6}) \approx 0.08402$ vs $2/5 = 0.4$).
2. **All-$n \ge 7$ Exact Synchronous Onset and Two-Line Failure for $m = 3$ (proved exactly):** Explicit one-color-shared KRS finite-dimensional strategies over $\mathbb{Q}$ strictly exceed $\max(S_{n, 3}, D_{n, 3})$ for **every $n \ge 7$** and match $P_{n, 3}(p)$ tangentially at $p_*(n, 3)$, proving exact synchronous optimality onset $p_*(n, 3)$ for all $n \ge 7$.
3. **Exact Finite Zero-Remainder Integer-`LDL^T` Bundles for $(6, 3)$, $(6, 4)$, and $(6, 5)$ (826 Gram blocks):** Improves sufficient synchronous optimality thresholds to `121/625` for `(6, 3)` (crossing gap `< 5.33e-6`), `33/250` for `(6, 4)` (crossing gap `< 7.81e-4`), and `1/10` for `(6, 5)`, paired with an exact 3D $\mathbb{Q}(\sqrt{3})$ embedded trine-dumping family proving strict non-synchronous advantage for all $(n, n - 1)$ with $n \ge 5$.

## Phase 5 Addition: Universal Symbolic SOS Theorems, Shared-Colour KRS Transitions, & $(7, 4)/(7, 5)/(7, 6)$ Bundles

See [`docs/coloring_game_phase5_note.pdf`](docs/coloring_game_phase5_note.pdf) and `data/coloring_game_phase5/` (verified read-only with pure-Python stdlib arithmetic by `python3 scripts/coloring_game_phase5_certify.py --verify-only` and included in `./verify.sh`):

1. **Universal All-$n$ $m = 4$ Exact Symbolic $\mathbb{F}_2^2$ SOS Theorem (proved exactly):** At certified sufficient scalar $c_4^{\mathrm{sharp}} = 379/2500$ (11 blocks, 111 symbolic orbit equations, exact rational `LDL^T`), $\omega_q(n, 4; p) = \omega_{qc}(n, 4; p) = S_{n, 4}(p)$ for all $n \ge 4$ and $p \ge \frac{379n - 1250}{1629n - 2500}$ (strictly beating Bolduc–Jennings Thm 4.4.6 for every $n \ge 5$, asymptotically $379/1629 \approx 0.2327 < 1/3$), paired with a certified symbolic $\mathbb{Q}[c][n]$ upper curve on $c \in [3/50, 19/125]$ for all $n \ge 2$ via exact $\mathbb{Q}(c)$ `LDL^T` + Sturm root counting.
2. **Universal All-$(n, m)$ Exact Symbolic $\mathbb{Q}(m)[n]$ Projector SOS Theorem (proved exactly):** A single 11-block bivariate certificate (215 equations, exact $\mathbb{Q}(m)$ `LDL^T` + Sturm root counting on $[4, 13]$ + concrete `Fraction` `LDL^T` at every integer $m \in \{4, \dots, 13\}$) proves $\omega_q(n, m; p) = \omega_{qc}(n, m; p) = S_{n, m}(p)$ for all $m \in \{4, \dots, 13\}$, $n \ge m$, and $p \ge \frac{(m + 13)n - 13m}{(14m + 13)n - 26m}$, strictly slashing Thm 4.4.6 for every $m \in \{4, \dots, 12\}, n > m$ and matching it identically at $m = 13$.
3. **Exact Shared-Colour KRS Phase Transitions & 19 Explicit Zero-Float Finite-$d$ Strategies (proved exactly):** Exact threshold $n_{\mathrm{KRS}}(m) = \lfloor(2m + 1 + \sqrt{8m + 1})/2\rfloor + 1$ (`7, 8, 9, 11, 12, 13` for $m = 3 \dots 8$, triangular ties `(6, 3), (10, 6), (15, 10)`) for the $(m - 2)$-color-shared KRS family ($1 < \alpha < t_c(n, m)$), plus 19 explicit zero-float strategies (Paley skew-orthogonal, Quaternion 5-simplex, Octonion 9-simplex), including the exact zero-gap hit at `(8, 4)`, $p_c = 4/25$ (`Paley q=7, d=6` attaining `1057/1200`).
4. **Exact Zero-Remainder Integer-`LDL^T` Unitary Bundles:** Certifies $\omega_q = \omega_{qc} = S_{n, m}$ on `[151/1000, 1]` for `(7, 4)` ($1.95\times$ below Thm 4.4.6), `[57/500, 1]` for `(7, 5)` ($2.02\times$), `[93/1000, 1]` for `(7, 6)` ($1.96\times$), and companion pure zero-remainder `(6, 3)` on `[97/500, 1]`.

---

## Evidence Classes & Terminology

Every statement in this repository carries one of five evidence classes:

1. **Proved exactly:** Verified from committed data in exact integer, rational, and cyclotomic arithmetic (zero floating-point operations in proofs, no external solver; integer NumPy arrays are used in block verification only after an explicit $< 2^{62}$ overflow bound on every partial sum) by `scripts/coloring_game_verify.py`, `scripts/coloring_game_m2.py`, and `scripts/coloring_game_results.py`.
2. **Certified two-sided bounds:** Lower bounds from exact finite-dimensional strategies and upper bounds from exact rational sum-of-squares certificates (extended between adjacent certified points by convexity); **no exact value is claimed on these intervals**.
3. **Numerical evidence only:** Floating-point SDP scans and seesaw runs (`data/coloring_game/npa_*scan*.json`, `npa_block_baseline_*.json`, `npa_level2aab_*.json`, `seesaw_*.json`, `trine_family_n5_m4.json`), included solely as context and never used as proof.
4. **Published by others:** Prior results from `arXiv:2611.19002v1` (the Section 4.1 synchronous strategy, Theorem 4.3.2, Theorem 4.4.6, Section 4.5 dumping strategy, and Section 1.4 citing Cui et al. for $m = 2, p = 1/n$), Tsirelson's theorem for XOR games (B. S. Tsirelson, 1987; see R. Cleve, P. Høyer, B. Toner, and J. Watrous, `arXiv:quant-ph/0404076`), and the classical optimum for $0 < p < 2/(m + 2)$ formalized in Lean in `the-omega-institute/trureturing` (issue `#33102`, PR `#33142`, merged 2026-11-22).
5. **Written proof, not machine-checked:** The general-$n$ ($n \ge 3$) $m = 2$ sum-of-squares identity written in the Methods section of [`docs/coloring_game_quantum_value_note.pdf`](docs/coloring_game_quantum_value_note.pdf) beyond the explicitly machine-checked cases $n = 3, \dots, 12$.

Throughout this repository, **"quantum value"** always names the correlation set: the **tensor-product quantum value** (supremum over finite-dimensional strategies), the **commuting-operator quantum value** (supremum over commuting projective strategies), or **both tensor-product and commuting-operator quantum values** where both coincide.

---

## Problem Statement (Source: `arXiv:2611.19002v1`)

In the $K_n$ colouring game with $m$ colours ($2 \le m < n$) and diagonal weight $p \in [0, 1]$ (`arXiv:2611.19002v1`, Section 1.2):
- Alice and Bob receive inputs $x, y \in [n]$ with $\pi(x, x) = p / n$ and $\pi(x, y) = (1 - p) / (n(n - 1))$ for $x \neq y$, and output colours $a, b \in [m]$, winning when $(x = y) \leftrightarrow (a = b)$.
- Writing $\xi = \sum_x P(a = b \mid x, x)$ and $\mu' = \sum_{x \neq y} P(a = b \mid x, y)$, the winning probability is $1 - p + p\,\xi/n - (1 - p)\,\mu' / (n(n - 1))$.
- **Published by others (`arXiv:2611.19002v1`):**
  - **Sync line (Theorem 4.3.2 & Section 4.1):** The quantum synchronous value is $p + (1 - p)\bigl(1 - \frac{n - m}{m(n - 1)}\bigr)$, attained by the Fourier-basis strategy of Section 4.1.
  - **Theorem 4.4.6:** Proves synchronous optimality for $p \ge p_{\mathrm{th}} := \frac{2n - m}{(m + 2)n - 2m}$ ($5/14$ for $(4, 3)$, $7/19$ for $(5, 3)$, $3/11$ for $(5, 4)$, and $1/2$ for $m = 2$). Section 5.1 asks which quantum strategies are optimal below $p_{\mathrm{th}}$ and at what value of $p$ synchronous strategies become suboptimal.
  - **Dump line (Section 4.5):** The deterministic dumping strategy with $\xi = m - 2$, $\mu' = 0$ achieves $1 - p + p\,(m - 2)/n$, crossing the sync line at $p_c = 4/31$ for $(4, 3)$, $5/29$ for $(5, 3)$, and $5/53$ for $(5, 4)$ (suboptimality of synchronous strategies below these points follows from Section 4.5 and Theorem 4.3.2 of `arXiv:2611.19002v1`).
- **Published by others (`the-omega-institute/trureturing`, PR `#33142`):** The classical optimum for $0 < p < 2 / (m + 2)$ is proved in Lean, while noting that the quantum clause remains open.

---

## Summary of Results

### Overview Table

| Case | Sync line & dump line (crossing $p_c$) | Tensor-product & commuting-operator quantum values | Synchronous optimality threshold (Section 5.1) | Evidence class |
|---|---|---|---|---|
| **$(4, 3)$** | Sync: $8/9 + \frac{1}{9}p$<br>Dump: $1 - \frac{3}{4}p$<br>$p_c = 4/31$ (paper $p_{\mathrm{th}} = 5/14$) | **Both tensor-product and commuting-operator quantum values** equal $\max(8/9 + \frac{1}{9}p,\; 1 - \frac{3}{4}p)$ for **every** $p \in (0, 1)$ (tight level-`2+AAB` certificate `blockcert_n4_m3_p4_31_level2AAB_tight.json`, 945 words, 30 blocks). | **Exact:** optimal for $p \ge 4/31$ and suboptimal for $p < 4/31$ (suboptimality below $4/31$ uses Theorem 4.3.2). | **Proved exactly** |
| **$(5, 3)$** | Sync: $5/6 + \frac{1}{6}p$<br>Dump: $1 - \frac{4}{5}p$<br>$p_c = 5/29$ (paper $p_{\mathrm{th}} = 7/19$) | **Both tensor-product and commuting-operator quantum values** equal $\max(5/6 + \frac{1}{6}p,\; 1 - \frac{4}{5}p)$ for **every** $p \in (0, 1)$ (tight level-`2` certificate `blockcert_n5_m3_p5_29_level2_tight.json`, 281 words, 24 blocks). | **Exact:** optimal for $p \ge 5/29$ and suboptimal for $p < 5/29$ (suboptimality below $5/29$ uses Theorem 4.3.2). | **Proved exactly** |
| **$(5, 4)$** | Sync: $15/16 + \frac{1}{16}p$<br>Dump: $1 - \frac{3}{5}p$<br>$p_c = 5/53$ (paper $p_{\mathrm{th}} = 3/11$) | 1. **Above both lines (two-line picture is false):** new local-dimension-3 strategies over $\mathbb{Q}(\sqrt{3})$ give a **tensor-product quantum value** strictly above both lines for every $p \in (739206/10201033,\; 192605/1974773)$ ($\approx 0.0725$ to $0.0975$), which contains $p_c = 5/53$.<br>2. **Sync line on $[2767/25000,\, 1)$:** **both tensor-product and commuting-operator quantum values** equal $15/16 + \frac{1}{16}p$ (`blockcert_n5_m4_p2767_25000_level2_tight.json`, level `2`, 616 words, 32 blocks).<br>3. **Below $2767/25000$:** **both tensor-product and commuting-operator quantum values** are bounded on both sides (largest gap $\le 0.005792$) and **not determined**. | **Bracketed:** threshold lies in $[192605/1974773,\; 2767/25000]$ (suboptimality below $192605/1974773$ uses Theorem 4.3.2). | Items 1–2: **Proved exactly**.<br>Item 3: **Certified two-sided bounds** |
| **$m = 2$** | $\max\bigl(1 - p,\; \frac{1 + p}{2} + \frac{1 - p}{2(n - 1)}\bigr)$<br>$p_c = \frac{n - 2}{3n - 4}$ | **Both tensor-product and commuting-operator quantum values** equal $\max\bigl(1 - p,\; \frac{1 + p}{2} + \frac{1 - p}{2(n - 1)}\bigr)$ for every $p \in [0, 1]$. **No novelty is claimed:** short consequence of Tsirelson's theorem for XOR games; the source covers $p \ge 1/2$ (Theorem 4.4.6) and cites Cui et al. for $p = 1/n$. | $p_c = \frac{n - 2}{3n - 4}$ | $n = 3\dots 12$: **Proved exactly**.<br>All $n \ge 3$: **Written proof, not machine-checked**.<br>Context: **Published by others** |

### Details by Case

#### 1. $(n, m) = (4, 3)$ — Settled for Every $p \in (0, 1)$ (**Proved exactly**)
- One tight rational block-diagonal level-`2+AAB` certificate at the crossing $p_c = 4/31$ (`blockcert_n4_m3_p4_31_level2AAB_tight.json`, $\lambda = 28/31$, 945 canonical words, Gram rank 859, 30 irreducible blocks of largest size 26, 1,765 nonzero orbit parameters) proves that **both the tensor-product quantum value and the commuting-operator quantum value** equal $\max(8/9 + p/9,\, 1 - 3p/4)$ for every $p \in (0, 1)$ via convexity and exact lower-bound strategies (Section 4.1 strategy over $\mathbb{Q}(\zeta_{12})$ and Section 4.5 dumping strategy).
- Synchronous strategies are optimal **exactly** for $p \ge 4/31$ and suboptimal for $p < 4/31$ (suboptimality below $4/31$ uses Theorem 4.3.2 of `arXiv:2611.19002v1`), answering the Section 5.1 question completely for $(4, 3)$.
- All phase-1 statements (including level-`1+AB` synchronous optimality on $[143/1000, 1)$ via `cert_n4_m3_p143_1000_tight.json`, the level-`2` bounds, and the baseline checks against `trureturing` PR `#33142`) remain true and are now special cases.

#### 2. $(n, m) = (5, 3)$ — Settled for Every $p \in (0, 1)$ (**Proved exactly**)
- One tight rational block-diagonal level-`2` certificate at the crossing $p_c = 5/29$ (`blockcert_n5_m3_p5_29_level2_tight.json`, $\lambda = 25/29$, 281 canonical words, Gram rank 198, 24 irreducible blocks of largest size 5, 423 nonzero orbit parameters) proves that **both the tensor-product quantum value and the commuting-operator quantum value** equal $\max(5/6 + p/6,\, 1 - 4p/5)$ for every $p \in (0, 1)$.
- Synchronous strategies are optimal **exactly** for $p \ge 5/29$ and suboptimal for $p < 5/29$ (suboptimality below $5/29$ uses Theorem 4.3.2 of `arXiv:2611.19002v1`), answering the Section 5.1 question completely for $(5, 3)$.
- All phase-1 statements (including level-`1+AB` synchronous optimality on $[181/1000, 1)$ via `cert_n5_m3_p181_1000_tight.json`) remain true and are now special cases.

#### 3. $(n, m) = (5, 4)$ — Two-Line Picture Disproved; Synchronous Optimality on $[2767/25000, 1)$; Value Undetermined Below $2767/25000$
- **Two-line picture is false (proved exactly):** Explicit *trine-dumping* strategies $T_k$ (`src/qc_lab/coloring_game_strategies.py`) of local dimension 3 with entries in $\mathbb{Q}(\sqrt{3})$ (represented in $\mathbb{Q}(\zeta_{12})$), shared state $a(|11\rangle + |22\rangle) + b|33\rangle$ with $(a, b) = \bigl(\frac{2k}{k^2 + 2}, \frac{2 - k^2}{k^2 + 2}\bigr)$, exact $\xi = 2b^2 + \frac{3}{2}(a + b)^2$, and $\mu' = 3(b - a/2)^2$ (verified at $k \in \{11/14,\, 7/9,\, 46/55\}$) achieve a **tensor-product quantum value** strictly above $\max(15/16 + p/16,\, 1 - 3p/5)$ for every $p \in (739206/10201033,\, 192605/1974773)$ ($\approx 0.0725$ to $0.0975$), which contains the crossing $p_c = 5/53$. At $p_c = 5/53$, $T_{11/14}$ attains $131832947/139479570 \ge 0.945177469 > 50/53 \approx 0.943396226$.
- **Synchronous value on $[2767/25000,\, 1)$ and threshold bracket (proved exactly):** The tight level-`2` certificate `blockcert_n5_m4_p2767_25000_level2_tight.json` ($\lambda = 377767/400000$, 616 canonical words, Gram rank 504, 32 blocks of largest size 5) proves that **both the tensor-product quantum value and the commuting-operator quantum value** equal $15/16 + p/16$ on $[2767/25000,\, 1)$ (tightening phase 1's $[13/100,\, 1)$). Because synchronous strategies are suboptimal below $192605/1974773$ (using Theorem 4.3.2), the point asked for in Section 5.1 lies in $[192605/1974773,\, 2767/25000]$.
- **Below $2767/25000$ (certified two-sided bounds; value not determined):** Between certified points $(0, 1)$, $(1/100, 1243351/1250000)$, $(1/20, 4867537/5000000)$, $(5/53, 2377061/2500000)$, $(1/10, 1896291/2000000)$, and $(2767/25000, 377767/400000)$, **both the tensor-product quantum value and the commuting-operator quantum value** lie between $\max(\text{sync line}, \text{dump line}, \text{trine-dumping lines})$ and the piecewise-linear upper envelope, with largest gap at most **`0.005792`** (on $[1/20, 5/53]$); the exact value below $2767/25000$ is **not determined**.

#### 4. $m = 2$ — Exact Formula (No Novelty Claimed)
- **Both the tensor-product quantum value and the commuting-operator quantum value** equal $\max\bigl(1 - p,\; \frac{1 + p}{2} + \frac{1 - p}{2(n - 1)}\bigr)$ for every $p \in [0, 1]$, crossing at $p_c = \frac{n - 2}{3n - 4}$.
- **Proved exactly** for $n = 3, \dots, 12$ (`scripts/coloring_game_m2.py`: 60 exact canonical sum-of-squares identities at $p \in \{0, 1/7, p_c, 1/2, 5/6, 1\}$, exact strategies for $n = 3\dots 12$, and level-1 Gram certificates `m2cert_n3_pc.json`–`m2cert_n8_pc.json`); **written proof, not machine-checked** for every $n \ge 3$ in [`docs/coloring_game_quantum_value_note.pdf`](docs/coloring_game_quantum_value_note.pdf).
- **No novelty is claimed for $m = 2$:** the $m = 2$ game is an XOR game and the upper bound is a short consequence of **Tsirelson's theorem** for XOR games (B. S. Tsirelson, 1987; see R. Cleve, P. Høyer, B. Toner, and J. Watrous, `arXiv:quant-ph/0404076`); Bolduc & Jennings (`arXiv:2611.19002v1`) covers $p \ge 1/2$ (Theorem 4.4.6) and cites Cui et al. for $p = 1/n$ (Section 1.4).

---

## Quick Verification

Requirements: Python 3.10+ and `numpy` (exact integer arrays only; no external SDP solver needed; `pytest` optional for the full test suite).

```bash
./verify.sh
```

Running `./verify.sh` (several minutes on one core) executes:
1. `scripts/coloring_game_verify.py`: re-verifies all Section 4.1 Fourier strategies over $\mathbb{Q}(\zeta_N)$, Section 4.5 dumping strategies, classical grid checks against `trureturing` PR `#33142`, the Hadamard-row synchronous family, the three exact $\mathbb{Q}(\sqrt{3})$ trine-dumping strategies for $(5, 4)$, and **all 37 exact rational sum-of-squares certificates** (`19` level-`1+AB`, `12` symmetry-adapted block level-`2` / `2+AAB`, `6` $m = 2$ level-`1`), matching `data/coloring_game/verification.json` exactly.
2. `scripts/coloring_game_m2.py`: re-verifies all 60 $m = 2$ canonical SOS identities ($n = 3\dots 12$), strategies, and the 6 crossing certificates (`m2cert_n3_pc.json`–`m2cert_n8_pc.json`), matching committed data.
3. `scripts/coloring_game_results.py`: rebuilds `data/coloring_game/results.json` from verified data and checks exact equality.
4. `scripts/coloring_game_write_note.py --check`: verifies that [`docs/coloring_game_quantum_value_note.pdf`](docs/coloring_game_quantum_value_note.pdf) matches the committed JSON data byte-for-byte.
5. `pytest` (when installed): runs algebra, mutation, block-criterion, trine-dumping, $m = 2$, consistency, and hygiene checks (run `uv run --extra test pytest tests/test_coloring_game.py -q` or `PYTHONPATH=src python3 -m pytest -q tests/` to also re-run every parametrized certificate test inside `pytest`).

---

## Repository Layout

```text
.
├── README.md
├── LICENSE                                          # MIT License
├── pyproject.toml
├── .gitignore
├── verify.sh                                        # One-command exact verifier (no solver required)
├── paper/
│   ├── note.pdf                                     # 13-page preprint note
│   └── note.tex                                     # LaTeX source for the preprint note
├── docs/
│   └── coloring_game_quantum_value_note.pdf          # Generated complete note (tables, methods, numerics)
├── src/qc_lab/
│   ├── __init__.py
│   ├── coloring_game.py                             # Exact cyclotomic strategies, canonical algebra, exact LDL^T
│   ├── coloring_game_blocks.py                      # Exact S_n x S_m x Z_2 Young-symmetrizer block verification
│   └── coloring_game_strategies.py                  # Hadamard-row synchronous & Q(sqrt 3) trine-dumping strategies
├── scripts/
│   ├── coloring_game_verify.py                      # Exact re-verifier for all 37 certificates & strategies
│   ├── coloring_game_m2.py                          # Exact m = 2 SOS decompositions & level-1 certificates
│   ├── coloring_game_results.py                     # Rebuilds results.json from verified certificates & strategies
│   ├── coloring_game_write_note.py                  # Generates / --checks docs/coloring_game_quantum_value_note.pdf
│   └── coloring_game_*.py                           # Optional solver-side search, SDP scan & seesaw scripts
├── tests/
│   └── test_coloring_game.py                        # Algebra, baseline, certificate, block, mutation & hygiene tests
└── data/coloring_game/
    ├── certificates/
    │   ├── cert_*.json                              # 19 exact rational NPA level-1+AB SOS certificates (phase 1)
    │   ├── blockcert_*.json                         # 12 exact rational block level-2 / 2+AAB certificates (phase 2)
    │   └── m2cert_n*_pc.json                        # 6 exact rational m = 2 level-1 crossing certificates (n = 3..8)
    ├── verification.json                            # Committed output of coloring_game_verify.py
    ├── m2_certificates.json                         # Committed output of coloring_game_m2.py
    ├── results.json                                 # Committed output of coloring_game_results.py
    └── npa_*.json, seesaw_*.json, trine_family_*.json  # Numerical evidence only (not proofs)
```

---

## References

- **W. Bolduc and M. Jennings**, *Quantum Coloring Games on Complete Graphs*, preprint [`arXiv:2611.19002v1`](https://arxiv.org/abs/2611.19002v1) (2026-11-13; e-print gzipped tar SHA-256 `a05dd80e5044f905c364262a55ae26541dbf7254917c5aa923022c0d392ec3ee`).
- **M. Navascués, S. Pironio, and A. Acín**, *A convergent hierarchy of semidefinite programs characterizing the set of quantum correlations*, New J. Phys. **10**, 073013 (2008), [`arXiv:0803.4290`](https://arxiv.org/abs/0803.4290).
- **B. S. Tsirelson**, *Quantum analogues of the Bell inequalities. The case of two spatially separated domains*, J. Soviet Math. **36**, 557–570 (1987); see also **R. Cleve, P. Høyer, B. Toner, and J. Watrous**, *Consequences and limits of nonlocal strategies*, [`arXiv:quant-ph/0404076`](https://arxiv.org/abs/quant-ph/0404076) (2004).
- **The Omega Institute (`the-omega-institute/trureturing`)**, Lean formalization of the classical optimum for $0 < p < 2/(m + 2)$, issue `#33102` and PR `#33142` (merged 2026-11-22).
