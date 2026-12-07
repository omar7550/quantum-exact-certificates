# Quantum Bounds for the Facet Classes of the `(2, 5, 3, 2)` Bell Scenario and a Five-Setting Quantum Behaviour

Self-contained exact-arithmetic data, strategies, sum-of-squares certificates, four-setting local decompositions, literature identifications, and standalone Python verification scripts for the nine nontrivial facet classes of the `(2, 5, 3, 2)` Bell scenario classified in Table 2 (Section 8.6) of E. Zambrini Cruzeiro and N. Gisin, [`arXiv:2611.37893v1`](https://arxiv.org/abs/2611.37893v1) (2026).

In the convention of Table 2 of `arXiv:2611.37893v1`, each facet inequality is written as $F \ge 0$ on the local polytope (local minimum $0$, quantum violation $F < 0$).

---

## Paper

- **Title:** *Quantum bounds for the facet classes of the `(2,5,3,2)` Bell scenario and a five-setting quantum behaviour*
- **Author:** Omar Mohamed (The City College of New York)
- **Files:** [`paper/note.pdf`](paper/note.pdf) (11 pages) · [`paper/note.tex`](paper/note.tex)
- **Status:** Not peer reviewed; not on arXiv.

The paper presents the exact quantum minima for seven of the nine nontrivial facet classes of `(2,5,3,2)` — $(1 - \sqrt{2})/2$ for class 2, $1 - \sqrt{2}$ for classes 4, 6, 8, and 10 over $\mathbb{Q}(\sqrt{2})$, and $(6 - 4\sqrt{6})/15$ for classes 3 and 5 via a two-qutrit strategy over $\mathbb{Q}(\sqrt{6})(\sqrt{4 - \sqrt{6}})$ and a sum-of-squares certificate over $\mathbb{Q}(\sqrt{6})$ — together with certified rational intervals for classes 7 and 9 (widths $1.0 \times 10^{-9}$ and $6.9 \times 10^{-8}$; no exact value claimed), the identification of classes 3 and 5 as the two output liftings of Pironio's inequality studied by Brunner et al. (with numerical value `0.2532` in the literature and in two rows of Jesus and Zambrini Cruzeiro, *Phys. Rev. A* **108**, 052220 (2023)), the explicit class-10 five-setting quantum behaviour whose five four-setting restrictions are local, and the written proof of the general $K$-versus-$(K-1)$ theorem.

---

## Evidence Classes

Four evidence classes are kept strictly separate throughout this repository:

1. **Proved in exact arithmetic:** Checked from the committed data by exact-arithmetic scripts without floating-point steps (`scripts/oqp1_t0_verify_facets.py`, `scripts/oqp1_certify.py`, `scripts/oqp1_exact_certify.py`, `scripts/oqp1_phase3_certify.py`, `scripts/oqp1_literature_identification.py`), over $\mathbb{Q}$, $\mathbb{Q}(\sqrt{2})$, $\mathbb{Q}(\sqrt{6})$, or $\mathbb{Q}(\sqrt{6})(\sqrt{4 - \sqrt{6}})$. Statements about a quantum minimum come in two distinct kinds:
   - *Proved exactly over a number field:* an exact strategy and an exact sum-of-squares certificate over a number field match to the same algebraic number, determining the minimum.
   - *Certified rational interval:* a rational strategy value (upper bound) and a rational sum-of-squares certificate bound (lower bound) enclose the minimum, which is not determined.
2. **Numerical evidence only:** Floating-point or high-precision solver output (`data/oqp1_exact/numerics/`), used solely to locate candidates and never as proof.
3. **Published by others:** Prior results from the literature (Tsirelson's bound for class 2; the Pironio / Brunner et al. / Navascués–Vértesi dimension-witness inequality and numerical values for classes 5 and 3; the numerical tables of Jesus and Zambrini Cruzeiro; the completeness of the `(2, 5, 3, 2)` facet classification of `arXiv:2611.37893v1`).
4. **Written proof, not machine-checked:** The general $K$-versus-$(K-1)$ theorem below is established by a complete written proof in [`paper/note.pdf`](paper/note.pdf) and is not machine-checked; only its class-10 instance is checked in exact arithmetic.

Every certified lower bound in this repository uses only projector relations and Alice–Bob commutation, so it holds for **every commuting-operator behaviour**, while every achievable strategy is finite-dimensional.

---

## Quick Verification

Requirements: Python 3.10+ (standard library only for full exact verification; `pytest` optional for the unit test suite).

```bash
./verify.sh
```

This runs without floating-point arithmetic or external solvers and checks:
1. `scripts/oqp1_t0_verify_facets.py`: exact transcription of all 10 rows of Table 2 (`arXiv:2611.37893v1`), validity on all 288 deterministic strategies, affine rank $28 = D - 1$, indispensable Bob setting counts (`1, 1, 3, 3, 2` for $m = 1,\dots,5$), saturating counts for classes 9 and 10 (`50` and `64`), pairwise inequivalence, and Cope–Colbeck `(2, 3, 3, 2)` equivalences (classes 3, 4, 5 $\leftrightarrow$ $I^2, I^3, I^1$).
2. `scripts/oqp1_certify.py`: exact rational orthogonality/completeness/nonsignalling of all 9 first-stage strategies, exact rational normal-form identities and pivoted $LDL^\top$ positive semidefiniteness of all 9 first-stage Gram certificates, and exact verification of the class-10 five-setting / four-local construction (`data/oqp1_facets/t1_results.json`, `t2_results.json`).
3. `scripts/oqp1_exact_certify.py`: exact $\mathbb{Q}(\sqrt{2})$ strategies and pivoted $LDL^\top$ Gram certificates for classes 2, 4, 6, 8, and 10, and exact verification on all 288 deterministic strategies of the post-processing maps $T$ and $T'$ equating classes 3 and 5 (`data/oqp1_exact/exact_results.json`, `postprocessing_3_5.json`).
4. `scripts/oqp1_phase3_certify.py`: exact $\mathbb{Q}(\sqrt{6})(\sqrt{4 - \sqrt{6}})$ strategy and exact $\mathbb{Q}(\sqrt{6})$ Gram certificate proving $\min F_5 = \min F_3 = (6 - 4\sqrt{6})/15$, plus symmetry-reduced exact rational certificates tightening the certified intervals for classes 7 and 9 (`data/oqp1_exact/phase3_results.json`).
5. `scripts/oqp1_literature_identification.py`: exact integer check over all 288 deterministic strategies identifying classes 5 and 3 as the two output liftings of Pironio (2014) Eq. (3) and Brunner et al. (2008) Eq. (5) (`data/oqp1_exact/literature_identification.json`).
6. `tests/test_oqp1_facets.py`, `tests/test_oqp1_exact.py`, and `tests/test_oqp1_phase3.py` (when `pytest` is installed).

---

## Summary of Results

### 1. Status of the Nine Nontrivial Classes (Proved in Exact Arithmetic)

Seven of the nine nontrivial facet classes (2, 3, 4, 5, 6, 8, and 10) have quantum minima **proved exactly over a number field** (an exact finite-dimensional strategy and an exact sum-of-squares certificate match to the same algebraic number, valid for every commuting-operator behaviour). For classes 7 and 9, **the minimum is not determined**; only **certified rational intervals** are proved (endpoints rounded **outward** to 12 decimal places):

| Class | $m$ | Status | Quantum minimum of $F$, or certified interval | Field | Certificate level | Gram size |
|---:|---:|:---|:---|:---|:---|---:|
| 2 | 2 | Proved exactly over a number field | $(1 - \sqrt{2})/2$ | $\mathbb{Q}(\sqrt{2})$ | `1+A+B` | 7 |
| 3 | 3 | Proved exactly over a number field (via equality with class 5) | $(6 - 4\sqrt{6})/15$ | certificate $\mathbb{Q}(\sqrt{6})$, strategy $\mathbb{Q}(\sqrt{6})(\sqrt{4 - \sqrt{6}})$ | `1+A+B+AB+AAB` | 28 |
| 4 | 3 | Proved exactly over a number field | $1 - \sqrt{2}$ | $\mathbb{Q}(\sqrt{2})$ | `1+A+B+AB` | 20 |
| 5 | 3 | Proved exactly over a number field | $(6 - 4\sqrt{6})/15$ | certificate $\mathbb{Q}(\sqrt{6})$, strategy $\mathbb{Q}(\sqrt{6})(\sqrt{4 - \sqrt{6}})$ | `1+A+B+AB+AAB` | 28 |
| 6 | 4 | Proved exactly over a number field | $1 - \sqrt{2}$ | $\mathbb{Q}(\sqrt{2})$ | `1+A+B+AB` | 25 |
| 7 | 4 | Certified rational interval | `[-0.306279984155, -0.306279983159]`, width `1.0e-09` | $\mathbb{Q}$ | `1+A+B+AA+AB+BB+AAB+ABB` | 125 |
| 8 | 4 | Proved exactly over a number field | $1 - \sqrt{2}$ | $\mathbb{Q}(\sqrt{2})$ | `1+A+B+AB` | 25 |
| 9 | 5 | Certified rational interval | `[-0.414222930000, -0.414222860662]`, width `6.9e-08` | $\mathbb{Q}$ | `1+A+B+AA+AB+BB+AAB+ABB+AAA` | 194 |
| 10 | 5 | Proved exactly over a number field | $1 - \sqrt{2}$ | $\mathbb{Q}(\sqrt{2})$ | `1+A+B+AB` | 30 |

*Class 2 baseline (published by others):* Class 2 is a lifted CHSH inequality (Section 8.5, Eqs. (103)–(104) of `arXiv:2611.37893v1`), and its quantum minimum $(1 - \sqrt{2})/2$ follows from Tsirelson's bound $2\sqrt{2}$ (B. S. Cirel'son, *Lett. Math. Phys.* **4**, 93–100 (1980)). It serves as the baseline here, not a new value.

*Consequences:*
- **All nine nontrivial classes admit quantum violations** ($F < 0$ for classes 2–10). Conditional on the completeness of the classification in `arXiv:2611.37893v1` (published by others: Theorem 1 and Section 8.6), every facet of `(2, Y, 3, 2)` other than positivity is violated by quantum correlations for every $Y$.
- **Class 9 lies strictly below $1 - \sqrt{2}$:** the $6 \times 6$ rational strategy achieves `-0.414222860662` (rounded up), strictly below $1 - \sqrt{2}$ (checked exactly by comparing squares).

### 2. Classes 5 and 3: Exact Quantum Minimum `(6 - 4*sqrt(6))/15` and Relation to Published Work

- **Exact equality of classes 3 and 5 (proved in exact arithmetic):** Two local post-processing maps $T$ and $T'$ (`data/oqp1_exact/postprocessing_3_5.json`) satisfy $F_5(T(p)) = F_3(p)$ and $F_3(T'(p)) = F_5(p)$ on all 288 deterministic strategies of `(2, 5, 3, 2)`, hence on the whole nonsignalling space. Since the new measurement operators are sums of the old ones on the same Hilbert space, $T$ and $T'$ preserve both finite-dimensional and commuting-operator quantum behaviours, proving $\min F_3 = \min F_5$.
- **Quantum minimum over $\mathbb{Q}(\sqrt{6})$ (proved exactly over a number field):** Fields $K_1 = \mathbb{Q}(\sqrt{6})$ and $K_2 = K_1(\sqrt{4 - \sqrt{6}})$ are constructed as an exact tower of real quadratic extensions (`src/qc_lab/numfield_tower.py`), with every sign decided recursively down to $\mathbb{Q}$ and each radicand certified a non-square because its norm to $\mathbb{Q}$ is not a rational square.
  - *Achievable side:* a committed $3 \times 3$ projective two-qutrit strategy with entries in $K_2$ (`data/oqp1_exact/class5_tower_strategy.json`) achieves $F_5 = (6 - 4\sqrt{6})/15$ exactly in $K_2$.
  - *Bound side:* a committed sum-of-squares certificate over $K_1 = \mathbb{Q}(\sqrt{6})$ (`data/oqp1_exact/class5_qsqrt6_certificate.json`, level `1+A+B+AB+AAB`, Gram size 28) proves $F_5 \ge (6 - 4\sqrt{6})/15$ for every commuting-operator behaviour via exact normal-form identity and exact pivoted $LDL^\top$ over $K_1$.
  - Hence the quantum minimum of class 5 is $(6 - 4\sqrt{6})/15$, and by the exact equality above the quantum minimum of class 3 is $(6 - 4\sqrt{6})/15$ as well.
- **Published work on classes 5 and 3 (published by others; identifications proved in exact arithmetic):** Checked in exact integer arithmetic by `scripts/oqp1_literature_identification.py` (`data/oqp1_exact/literature_identification.json`), class 5 is, after relabelling and an output lifting (merging two outcomes of Alice's second setting), the facet inequality of **S. Pironio**, *J. Phys. A: Math. Theor.* **47**, 424020 (2014), [`arXiv:1402.6914v2`](https://arxiv.org/abs/1402.6914v2), Eq. (3) (6 of 576 maps match on all 288 deterministic strategies), and of **N. Brunner, S. Pironio, A. Acín, N. Gisin, A. A. Méthot, and V. Scarani**, *Phys. Rev. Lett.* **100**, 210503 (2008), [`arXiv:0802.0760v2`](https://arxiv.org/abs/0802.0760v2), Eq. (5) (6 maps; as printed, Eq. (5) has constant $+1$ and maximum $2$ on deterministic strategies, whereas with constant $-1$ its local bound is $0$ and matches $-F_5$); class 3 is the other output lifting of Pironio's Eq. (3) (6 maps). Those papers and **M. Navascués and T. Vértesi**, *Phys. Rev. Lett.* **115**, 020501 (2015), [`arXiv:1412.0924`](https://arxiv.org/abs/1412.0924), state the two-qutrit quantum value numerically as `0.2532` (here `-0.2532`) and the two-qubit value as $1/\sqrt{2} - 1/2 \approx 0.2071$. **J. Jesus and E. Zambrini Cruzeiro**, *Phys. Rev. A* **108**, 052220 (2023), [`arXiv:2212.03212v3`](https://arxiv.org/abs/2212.03212v3), Tables X–XII, list two rows named `I_[[2,3],[2,2,2]]` with numerical values `0.2071` ($d = 2$) and `0.2532` ($d = 3, 4$, NPA level 2) and a row `I_2332` with `0.4142` (coefficients not displayed; attributed to that paper as numerical values published by others).
- **What is new here:** New here, against the sources and searches recorded in `data/oqp1_facets/prior_art_checks.json`, `data/oqp1_exact/prior_art_checks_phase2.json`, and `data/oqp1_exact/prior_art_checks_phase3.json` (the citing-literature lists checked there are incomplete) and beyond the numerical values above and Tsirelson's bound for class 2: the certified rational intervals (classes 3 to 10) and the quantum minima determined over number fields for classes 3, 4, 5, 6, 8, and 10. That classes 3 and 5 have equal quantum minima is not new as a numerical fact: both are output liftings of the same inequality, and the two rows named `I_[[2,3],[2,2,2]]` of `arXiv:2212.03212v3` carry the same values; it is proved here exactly.

### 3. Classes Whose Minimum Is Not Determined (Classes 7 and 9)

For classes 7 and 9, **no exact value is claimed**. Exact rational finite-dimensional strategies give upper bounds on $\min F$, and exact rational symmetry-reduced sum-of-squares certificates (verified by exact normal-form identity and exact blockwise pivoted $LDL^\top$ over $\mathbb{Q}$ under a symmetry-adapted integer congruence $W = U^\top G U$) give lower bounds valid for every commuting-operator behaviour:

- **Class 7** (`data/oqp1_exact/symmetric_certificates/class7_level3_symmetric.json`, level `1+A+B+AA+AB+BB+AAB+ABB`, Gram size 125): certified rational interval `[-0.306279984155, -0.306279983159]`, width `1.0e-09` (improved from `1.0e-07` in the first stage).
  - *Numerical evidence only:* high-precision refinement (`data/oqp1_exact/numerics/highprec_class7_extended.json`, 110 digits, last step stable to 102 digits) gave `-0.30627998316053000961262739063919340880795278715...`; integer-relation searches found no integer polynomial of degree $\le 16$ with $|\text{coeff}| \le 10^4$, nor of degree $\le 12$ with $|\text{coeff}| \le 10^7$.
- **Class 9** (`data/oqp1_exact/symmetric_certificates/class9_level3aaa_symmetric.json`, level `1+A+B+AA+AB+BB+AAB+ABB+AAA`, Gram size 194, symmetry blocks `52, 48, 48, 46`): certified rational interval `[-0.414222930000, -0.414222860662]`, width `6.9e-08` (improved from `1.1e-05` in the first stage).
  - *Numerical evidence only:* a 40-digit refinement (`data/oqp1_exact/numerics/highprec_class9.json`, $6 \times 6$, 200 iterations, last step stable to 11 digits) reached `-0.41422286520028545028407536137662285` without converging, so no polynomial search is reported.

### 4. Five-Setting Nonlocal Quantum Behaviour with Local Four-Setting Restrictions (Proved in Exact Arithmetic)

Using the class-10 facet (all five Bob settings indispensable; 64 saturating deterministic strategies), let $p_0$ be the uniform mixture of the 64 saturating deterministic strategies, let $q$ be the first-stage rational $2 \times 2$ strategy for class 10 ($F(q) \le -0.414213562371$, rounded up to 12 decimal places), and set

$$p_t = (1 - t)\,p_0 + t\,q, \qquad t = \frac{115909}{1000000},$$

realised on $(\mathbb{C}^{64} \oplus \mathbb{C}^2) \otimes (\mathbb{C}^{64} \oplus \mathbb{C}^2)$ (`data/oqp1_facets/t2_construction.json`, `t2_results.json`):
- $p_t$ is nonsignalling and satisfies $F(p_t) = t F(q) \le -0.048011079800 < 0$ (rounded up to 12 decimal places; exact rational in the data), so $p_t$ is nonlocal.
- Each of the five four-setting restrictions of $p_t$ is given as an explicit convex combination of 144 deterministic strategies of `(2, 4, 3, 2)` with nonnegative rational weights summing to 1: smallest weight $\ge 0.001201$ for $\{1, 2, 3, 4\}$ and $\ge 0.000325$ for $\{1, 2, 3, 5\}$, $\{1, 2, 4, 5\}$, $\{1, 3, 4, 5\}$, and $\{2, 3, 4, 5\}$ (rounded down to 6 decimal places). Hence all five four-setting restrictions are local.

This answers positively, for the `(2, 5, 3, 2)` scenario ($K = 5$), the quantum question raised in Sections 2 and 11 of E. Zambrini Cruzeiro and N. Gisin, `arXiv:2611.37893v1`.

### 5. General Statement (Written Proof, Not Machine-Checked)

**Theorem.** *In any Bell scenario $(X, K, A, B)$ with $K \ge 2$, let $F \ge 0$ be a facet inequality of the local polytope $\mathcal{L}$ for which all $K$ Bob settings are indispensable, and let $q$ be a quantum behaviour with $F(q) < 0$. Then some quantum behaviour $p$ has $F(p) < 0$ (hence is nonlocal), while its restriction $\pi_S(p)$ lies in the local polytope $\mathcal{L}_S$ for every nonempty proper subset $S$ of Bob's settings, in particular for every subset of $K - 1$ settings.*

The proof of this general theorem is a complete written proof in [`paper/note.pdf`](paper/note.pdf) and is **not machine-checked** (only its class-10 instance is checked in exact arithmetic).

---

## Limits

- **Undetermined minima:** The quantum minima of classes 7 and 9 are not determined; only the certified rational intervals above are proved, and no closed form is claimed for them.
- **Scope of the five-setting results:** The explicit exact-arithmetic example is for `(2, 5, 3, 2)` ($K = 5$) only. The general theorem holds in every scenario but is conditional: whether the $K$-versus-$(K - 1)$ phenomenon occurs for given $(X, A, B)$ depends on whether some facet with $K$ indispensable settings is quantum-violated in that scenario, which is not addressed here. The proof of the general theorem is written out in full in [`paper/note.pdf`](paper/note.pdf) and is not machine-checked; only its class-10 instance is checked in exact arithmetic.
- **Prior-art coverage:** The dated source checks recorded in `data/oqp1_facets/prior_art_checks.json`, `data/oqp1_exact/prior_art_checks_phase2.json`, and `data/oqp1_exact/prior_art_checks_phase3.json` have incomplete citing-literature coverage; novelty claims above are strictly scoped to those recorded sources and searches.

---

## Repository Layout

```text
.
├── README.md
├── LICENSE                                         # MIT License
├── pyproject.toml
├── verify.sh                                       # One-command zero-dependency exact verifier
├── paper/
│   ├── note.pdf                                    # 11-page preprint (not peer reviewed; not on arXiv)
│   └── note.tex                                    # LaTeX source of the preprint
├── src/qc_lab/
│   ├── __init__.py
│   ├── oracles.py                                  # Exact rational pivoted LDL^T PSD oracle
│   ├── oqp1_facets.py                              # Facet verification, NPA normal forms, Q certificates
│   ├── oqp1_exact.py                               # Exact Q(sqrt(2)) strategies, certificates, post-processing
│   ├── qsqrt2.py                                   # Exact Q(sqrt(2)) ordered field & pivoted LDL^T
│   ├── numfield_tower.py                           # Ordered towers of real quadratic extensions & exact LDL^T
│   └── oqp1_phase3.py                              # Custom-letter polynomials & tower-field certificate checks
├── scripts/
│   ├── oqp1_t0_verify_facets.py                    # Table 2 facet & Cope-Colbeck equivalence checks
│   ├── oqp1_certify.py                             # Exact rational verifier (Phase 1 + class-10 T2)
│   ├── oqp1_exact_certify.py                       # Exact Q(sqrt(2)) & class 3/5 equivalence verifier
│   ├── oqp1_phase3_certify.py                      # Exact Q(sqrt(6)) & symmetry-reduced class 7/9 verifier
│   ├── oqp1_literature_identification.py           # Exact identification of classes 5 & 3 with published forms
│   └── oqp1_t2_construct.py                        # Optional LP finder for the class-10 local decompositions
├── tests/
│   ├── test_oqp1_facets.py
│   ├── test_oqp1_exact.py
│   └── test_oqp1_phase3.py
└── data/
    ├── oqp1_facets/
    │   ├── table2_facets.json                      # Verbatim Table 2 rows with source hashes
    │   ├── cope_colbeck_2332.json                  # Cope-Colbeck (2,3,3,2) representatives
    │   ├── prior_art_checks.json                   # Phase 1 dated source checks
    │   ├── t0_facet_verification.json
    │   ├── t1_results.json                         # First-stage certified intervals
    │   ├── t2_construction.json                    # Class-10 five-setting / four-local construction
    │   ├── t2_results.json
    │   ├── strategies/class{2..10}.json            # Exact rational projective strategies
    │   └── certificates/class{2..10}.json          # Exact rational SOS Gram certificates
    └── oqp1_exact/
        ├── exact_results.json                      # Phase 2 Q(sqrt(2)) & class 3/5 equality results
        ├── phase3_results.json                     # Phase 3 Q(sqrt(6)) & tightened class 7/9 results
        ├── strategy_class{2,4,6,8,10}.json         # Exact Q(sqrt(2)) two-qubit strategies
        ├── certificate_class{2,4,6,8,10}.json      # Exact Q(sqrt(2)) SOS Gram certificates
        ├── postprocessing_3_5.json                 # Local post-processing maps T and T'
        ├── class5_tower_strategy.json              # Exact Q(sqrt(6))(sqrt(4-sqrt(6))) two-qutrit strategy
        ├── class5_qsqrt6_certificate.json          # Exact Q(sqrt(6)) Gram-size-28 SOS certificate
        ├── literature_class5.json                  # Pinned source transcriptions of Pironio (2014) & Brunner (2008)
        ├── literature_identification.json          # Exact 288-strategy identifications for classes 5 & 3
        ├── prior_art_checks_phase2.json            # Phase 2 dated source checks
        ├── prior_art_checks_phase3.json            # Phase 3 dated source checks
        ├── symmetric_certificates/
        │   ├── class7_level3_symmetric.json        # Tightened exact rational certificate for class 7 (size 125)
        │   └── class9_level3aaa_symmetric.json     # Tightened exact rational certificate for class 9 (size 194)
        └── numerics/                               # Numerical evidence only (not proofs)
            ├── class9_level3_dual.json
            ├── class9_symmetric_attempts.json
            ├── highprec_class5.json
            ├── highprec_class7.json
            ├── highprec_class7_extended.json
            └── highprec_class9.json
```

---

## References

- **E. Zambrini Cruzeiro and N. Gisin**, *How many settings can a tight Bell inequality require?*, [`arXiv:2611.37893v1`](https://arxiv.org/abs/2611.37893v1) (2026).
- **J. Jesus and E. Zambrini Cruzeiro**, *Tight Bell inequalities from polytope slices*, Phys. Rev. A **108**, 052220 (2023), [`arXiv:2212.03212v3`](https://arxiv.org/abs/2212.03212v3).
- **T. Cope and R. Colbeck**, *Bell inequalities from no-signaling distributions*, Phys. Rev. A **100**, 022114 (2019), [`arXiv:1812.10017v3`](https://arxiv.org/abs/1812.10017v3).
- **S. Pironio**, *All Clauser–Horne–Shimony–Holt polytopes*, J. Phys. A: Math. Theor. **47**, 424020 (2014), [`arXiv:1402.6914v2`](https://arxiv.org/abs/1402.6914v2).
- **N. Brunner, S. Pironio, A. Acín, N. Gisin, A. A. Méthot, and V. Scarani**, *Testing the Dimension of Hilbert Spaces*, Phys. Rev. Lett. **100**, 210503 (2008), [`arXiv:0802.0760v2`](https://arxiv.org/abs/0802.0760v2).
- **M. Navascués and T. Vértesi**, *Bounding the Set of Finite Dimensional Quantum Correlations*, Phys. Rev. Lett. **115**, 020501 (2015), [`arXiv:1412.0924`](https://arxiv.org/abs/1412.0924).
- **M. Navascués, S. Pironio, and A. Acín**, *Bounding the Set of Quantum Correlations*, Phys. Rev. Lett. **98**, 010401 (2007), [`arXiv:quant-ph/0607119`](https://arxiv.org/abs/quant-ph/0607119); and *A convergent hierarchy of semidefinite programs characterizing the set of quantum correlations*, New J. Phys. **10**, 073013 (2008), [`arXiv:0803.4290`](https://arxiv.org/abs/0803.4290).
- **B. S. Cirel'son**, *Quantum generalizations of Bell's inequality*, Lett. Math. Phys. **4**, 93–100 (1980).
- **S. Pironio**, *Lifting Bell inequalities*, J. Math. Phys. **46**, 062112 (2005), [`arXiv:quant-ph/0503179`](https://arxiv.org/abs/quant-ph/0503179).
- **R. Ramanathan**, *Violation of all two-party facet Bell inequalities by almost-quantum correlations*, Phys. Rev. Research **3**, 033100 (2021), [`arXiv:2004.07673`](https://arxiv.org/abs/2004.07673).
- **IQOQI Vienna**, *Open Quantum Problems*, [Problem 1](https://oqp.iqoqi.oeaw.ac.at/all-the-bell-inequalities) and [Problem 26](https://oqp.iqoqi.oeaw.ac.at/bell-inequalities-holding-for-all-quantum-states).
