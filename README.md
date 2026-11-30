# A Certified `[[15, 1, 4]]_7` Qudit Triorthogonal Code

Self-contained generator matrix, exact finite-field certificate, pinned comparison data, and zero-dependency Python verifier for a triorthogonal `[[15, 1, 4]]_7` qudit code in the sense of Definition 1 of S. Prakash and K. L. Ramya, *Short qudit triorthogonal codes from doubling*, [`arXiv:2610.29457v1`](https://arxiv.org/abs/2610.29457v1) (2026).

---

## Result

- **Certified here:** a triorthogonal `[[15, 1, 4]]_7` code (`data/qudit_triorthogonal/codes/qt-p7-15-1-4.txt`, SHA-256 `40c4b3f17e41152bf821902767bedb5a0575bda7716de01860deb36558b4ef33`), with `792` minimum-weight $Z$-logicals (counted as vectors). It is **shorter than every other $p = 7$ code length of distance at least $4$ in the comparison population below (compared on 2026-11-30)**; the two shortest of those are the `[[16, 1, 4]]_7` code of Zenodo [`10.5281/zenodo.24684549`](https://doi.org/10.5281/zenodo.24684549) version `4.0` (*claimed without peer review*) and the `[[20, 1, 4]]_7` code of [`arXiv:2610.29457v1`](https://arxiv.org/abs/2610.29457v1) (*constructed and verified*).
- **Open lengths for $p = 7$:** `arXiv:2610.29457v1` Table 5 exhaustively excludes $n \le 11$ (arbitrary coefficients) and unit-coefficient $\mathrm{cost} \le 13$; lengths **$n = 12, 13, 14$ remain open** (no nonexistence is claimed here).
- **Distillation metrics:** only $A_4 = 792$, leading output-error coefficient $A_4 / 6^4 = 11/18$ (Section 5.2 formula), and best-rescaling unit-coefficient cost `26` (Appendix B) are computed here; distillation thresholds, acceptance probabilities, and transversal-gate exactness were not computed.

---

## Quick Verification

Requirements: Python 3.10+ (standard library only for full exact verification; runs in seconds; `pytest` optional for the test suite).

```bash
./verify.sh
```

Using exact integer arithmetic modulo $7$ only (no floating point, no external libraries), `./verify.sh` checks:
1. `scripts/qudit_triorth_certify.py --check`: SHA-256 of `qt-p7-15-1-4.txt`, all coefficients nonzero, `rank(H) = 5` (independent rows), `rank(A) = 4`, `k = rank(H) - rank(A) = 1`, all `34` single/pair/triple conditions of Definition 1 (`4` single, `20` pair, `10` triple, zero violations), `lambda = tau_c(y, y, y) = 6 != 0`, and exact $Z$-distance `d = 4` (`A_4 = 792`, zero nontrivial $Z$-logicals of weights `1, 2, 3`) by **two different complete-enumeration methods** (support-kernel enumeration and full weight-$w$ vector enumeration), matching `data/qudit_triorthogonal/certificates/qt-p7-15-1-4.json` exactly.
2. Consistency of `data/qudit_triorthogonal/comparison.json` and pinned source hashes in `data/qudit_triorthogonal/sources.json`.
3. `tests/test_qudit_triorthogonal.py` (when `pytest` is installed), including six mutation checks verifying that the certifier rejects altered entries, altered coefficients, dependent rows, zero coefficients, inflated distance claims, and parallel stabilizer columns.

---

## Definitions

All definitions follow S. Prakash and K. L. Ramya, *Short qudit triorthogonal codes from doubling*, `arXiv:2610.29457v1` (Section 2.2, Section 4.1, Section 5.2, and Appendix B; exact source quotes and hashes in `data/qudit_triorthogonal/sources.json`):

- A matrix $H \in \mathbb{F}_p^{m \times n}$ with independent rows, whose first row is the logical row $y$ and whose remaining rows span the stabilizer space $\mathcal{A}$, defines a CSS code with $X$-stabilizers $X(\mathcal{A})$ and $Z$-stabilizers $Z(\mathcal{H}^\perp)$, where $\mathcal{H}$ is the row space of $H$ and $k = \operatorname{rank}(H) - \operatorname{rank}(\mathcal{A}) = 1$.
- Its distance is the $Z$-distance $d = \min\{\operatorname{wt}(v) : v \in \mathcal{A}^\perp \setminus \mathcal{H}^\perp\}$; vectors of $\mathcal{A}^\perp \setminus \mathcal{H}^\perp$ are the nontrivial $Z$-logicals, and $A_d$ counts those of weight $d$ as vectors.
- For $\mathbf{c} \in (\mathbb{F}_p^\times)^n$, define $\tau_{\mathbf{c}}(a, b, e) = \sum_{\ell=1}^n c_\ell a_\ell b_\ell e_\ell \pmod p$. The pair $(H, \mathbf{c})$ with logical row $y$ is **triorthogonal** (Definition 1) if:
  1. $\tau_{\mathbf{c}}(h^\alpha, h^\beta, h^\gamma) = 0$ for all rows $h^\alpha, h^\beta, h^\gamma$, not necessarily distinct, except $h^\alpha = h^\beta = h^\gamma = y$; and
  2. $\lambda := \tau_{\mathbf{c}}(y, y, y) \neq 0$.
- Length is the number of columns $n$ of $H$. For $p = 7$, Appendix B of `arXiv:2610.29457v1` also defines the unit-coefficient **cost**: replacing a column whose coefficient lies in $\pm k$ ($k \in \{1, 2, 3\}$) by $k$ parallel unit-coefficient copies gives $\operatorname{cost}(\pm k) = k$, minimized here over global rescalings of $\mathbf{c}$.

---

## The Certified Code

| Field | Value |
|---|---|
| Parameters | `[[15, 1, 4]]_7` |
| Generator matrix file | `data/qudit_triorthogonal/codes/qt-p7-15-1-4.txt` |
| SHA-256 of code file | `40c4b3f17e41152bf821902767bedb5a0575bda7716de01860deb36558b4ef33` |
| Rows of $H$ (logical + stabilizer) | `5` (`1` logical + `4` stabilizer) |
| $\operatorname{rank}(H)$ over $\mathbb{F}_7$ | `5` (rows independent) |
| $\operatorname{rank}(\mathcal{A})$ over $\mathbb{F}_7$ | `4` |
| $k = \operatorname{rank}(H) - \operatorname{rank}(\mathcal{A})$ | `1` |
| $\lambda = \tau_{\mathbf{c}}(y, y, y)$ | `6` |
| Definition 1 conditions checked (besides $\lambda$) | `34` (`4` single, `20` pair, `10` triple; `0` violations) |
| Exact $Z$-distance $d$ | `4` |
| Minimum-weight $Z$-logicals $A_4$ (counted as vectors) | `792` |
| $Z$-logicals by weight, method 1 (kernel per support) | `{1: 0, 2: 0, 3: 0, 4: 792}` |
| $Z$-logicals by weight, method 2 (every weight-$w$ vector) | `{1: 0, 2: 0, 3: 0, 4: 792}` |
| Minimum-weight $Z$-logical witness | `[4, 6, 3, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0]` |
| Unit-coefficient cost (Appendix B, best global rescaling) | `26` |
| Leading output-error coefficient $A_4 / 6^4$ (Section 5.2) | `11/18` |
| Certificate file | `data/qudit_triorthogonal/certificates/qt-p7-15-1-4.json` |

Generator matrix (`row 0` is the logical row $y$; `rows 1..4` are the stabilizer rows; `c` is the coefficient vector):

```text
p 7
c 5 2 5 2 1 3 5 2 6 5 4 1 2 1 4
H
0 2 4 2 1 0 4 3 5 5 3 5 6 1 5
1 5 1 4 4 2 3 5 4 5 4 2 3 3 2
0 5 3 5 0 1 4 5 3 3 5 3 2 0 3
0 5 2 5 2 2 3 1 5 6 3 0 2 0 1
0 2 1 0 4 0 4 5 0 6 4 2 4 1 0
```

### Construction Method (Method Only — Not Part of the Certificate)

Four quadrics $F_i(y, a) = y a_i + Q_i(a)$ ($i = 1, \dots, 4$) in $\mathrm{PG}(4, 7)$ all pass through $e_0 = (1, 0, 0, 0, 0)$ and meet there transversally; their remaining common points are $(-\mu, a)$ with $Q(a) = \mu a$, the eigenvectors of the quadratic map $Q$ on $\mathbb{F}_7^4$. When the four quadrics meet in 16 distinct $\mathbb{F}_7$-rational points forming a reduced 0-dimensional complete intersection, the Cayley–Bacharach theorem (degree $2 + 2 + 2 + 2 - 4 - 1 = 3$) implies that every cubic form vanishing on 15 of them vanishes on the 16th: their cubic Veronese images satisfy a linear relation with all coefficients nonzero, defining a length-16 triorthogonal space (Section 4.1 of `arXiv:2610.29457v1`). Puncturing at a point $z_0$ that lies in no 4-subset of rank $\le 3$ yields a length-15 code of distance at least 4. This geometric construction is only how the candidate was located; the proof of validity is solely the exact verification of the committed matrix above.

---

## Comparison with Published Lengths

**Comparison population (compared on 2026-11-30), for $p = 7$:** (i) the $d = 4$ rows of `arXiv:2610.29457v1` Table 2 (`tab:best`) and of `arXiv:2610.08012v1` Table 1 (`tab:records`); by the captions of these tables the entry of row $d$ in a column is the shortest length of an `[[n,1,d']]_p` code with $d' \ge d$ in that column, so every entry of the rows $d = 5$ to $8$ is at least as long as the $d = 4$ entry of its column, and those rows are not listed; (ii) the distance-4 rows of `arXiv:2610.29457v1` Table 3 (`tab:perf`); (iii) the $d \ge 4$ column of `arXiv:2610.29457v1` Table 5 (`tab:search`); (iv) the $p = 7$ row of the code table in the README of Zenodo `10.5281/zenodo.24684549` version `4.0`; and the code certified here. The same population for $p = 3$ is kept in `data/qudit_triorthogonal/comparison.json`.

### $p = 7$, $d' \ge 4$

| Length | Parameters | Status (as given by its source) | Source |
|---:|---|---|---|
| **15** | **`[[15, 1, 4]]_7`** | **certified here** | `data/qudit_triorthogonal/certificates/qt-p7-15-1-4.json` |
| 16 | `[[16, 1, 4]]_7` | claimed without peer review | Zenodo `10.5281/zenodo.24684549` v4.0 (2026-11-30), README table (line 105) and `codes/code_16_1_4_p7.json` |
| 20 | `[[20, 1, 4]]_7` | constructed and verified | `arXiv:2610.29457v1` Table 2 (`tab:best`, line 941) & Table 3 (`tab:perf`, line 975, $A_4 = 1194$) |
| 28 | `[[28, 1, 5]]_7` | constructed and verified | `arXiv:2610.08012v1` Table 1 (`tab:records`, cyclic column, line 864) |
| 36 | `[[36, 1, 4]]_7` | constructed and verified | `arXiv:2610.08012v1` Table 1 (`tab:records`, conc. column, line 864) |
| 48 | `[[48, 1, 4]]_7` | constructed and verified | `arXiv:2610.08012v1` Table 1 (`tab:records`, RM column, line 864) |
| $n \le 11$ | none ($d \ge 4$, arbitrary coeff.) | exhaustively excluded | `arXiv:2610.29457v1` Table 5 (`tab:search`, line 1092) |
| $\mathrm{cost} \le 13$ | none ($d \ge 4$, unit coeff.) | exhaustively excluded | `arXiv:2610.29457v1` Table 5 (line 1093) & Appendix B (lines 1482–1485) |

*Status vocabulary (from `data/qudit_triorthogonal/comparison.json`):*
- **certified here:** entry of a certificate file of this repository (exact verifier, both distance enumeration methods).
- **claimed without peer review:** an explicit code in a record that states it has not been reviewed by a human expert.
- **constructed and verified:** an explicit code whose parameters the source states as verified.
- **exhaustively excluded:** lengths for which the source reports a completed exhaustive search with no code.

Both arXiv sources are used in their first versions (v1), which are preprints; the Zenodo record states that no human expert has reviewed it.

*Pinned source hashes (recorded in `data/qudit_triorthogonal/sources.json`):*
- `arXiv:2610.29457v1` e-print SHA-256 `58b2b60f8490f1d291d0bfd61f77182e2cd774fe728f37ebbb5d8a3d8cab0868` (`main.tex` SHA-256 `31cbe2d478e099cdab7f3772edc28556b430ed3e2191cfc46a46c979935e97d3`).
- `arXiv:2610.08012v1` e-print SHA-256 `d4893492bfede03e24649a0a8dc274c1c0bff8e6f7c2f6e787dcdae4b8e6b626` (`cyclic_triorthogonal_draft.tex` SHA-256 `b73a4ee0e3a46e77e1b506a91e6f81ab98a057a4d691a19ae1b5c9afeed71bd9`).
- Zenodo `10.5281/zenodo.24684549` v4.0 (`2026-11-30`), `q12_codes_v4.zip` SHA-256 `52095c9a92d6e4010aafbb9b7c5dbeae03ac4449c5bb1c1f1b74a5e6e0fb0835`.

---

## Evidence Classes

- **Proved here in exact arithmetic:** the certificate of `qt-p7-15-1-4` (all 34 conditions of Definition 1, $\lambda = 6$, ranks over $\mathbb{F}_7$, $k = 1$, exact $Z$-distance $d = 4$, and $A_4 = 792$ by two different complete-enumeration methods).
- **Reported by others (with source status):** every other row of the comparison table, including the exhaustive exclusions $n \le 11$ and $\mathrm{cost} \le 13$.

---

## Repository Layout

```text
.
├── README.md
├── LICENSE                                          # MIT License
├── pyproject.toml
├── .gitignore
├── verify.sh                                        # One-command zero-dependency exact verifier
├── src/qc_lab/
│   ├── __init__.py
│   └── qudit_triorthogonal.py                       # Exact F_p triorthogonality & dual distance verifier
├── scripts/
│   └── qudit_triorth_certify.py                     # Certificate checker / writer (--check)
├── tests/
│   └── test_qudit_triorthogonal.py                  # Verifier, mutation, certificate & schema tests
└── data/qudit_triorthogonal/
    ├── codes/qt-p7-15-1-4.txt                       # Certified [[15,1,4]]_7 generator matrix & c
    ├── certificates/qt-p7-15-1-4.json               # Exact certificate matching code SHA-256
    ├── comparison.json                              # Comparison population & status vocabulary (2026-11-30)
    └── sources.json                                 # Pinned source quotes & SHA-256 hashes
```

---

## References

- **S. Prakash and K. L. Ramya**, *Short qudit triorthogonal codes from doubling*, preprint [`arXiv:2610.29457v1`](https://arxiv.org/abs/2610.29457v1) (2026); code repository `https://github.com/spdei/qudit-triorthogonal-codes-from-doubling` (commit `5ace361154161d3e3e3c8fea2f2c69628ec8cb8d`).
- **S. Prakash**, *Cyclic triorthogonal codes in prime dimension*, preprint [`arXiv:2610.08012v1`](https://arxiv.org/abs/2610.08012v1) (2026).
- **S. Prakash and T. Saha**, *Low Overhead Qutrit Magic State Distillation*, Quantum **9**, 1768 (2025), [`arXiv:2403.06228v3`](https://arxiv.org/abs/2403.06228v3).
- **Vichien Fugsukjit**, *Short qudit triorthogonal codes (v4): distance-4 codes for p = 5, 7, 11, 13, 17, 19, 23, [[10,1,4]]_p for p >= 11, and search logs for the p = 5 length bound*, Zenodo [`10.5281/zenodo.24684549`](https://doi.org/10.5281/zenodo.24684549), version `4.0` (2026-11-30), CC-BY-4.0 (not peer reviewed).
