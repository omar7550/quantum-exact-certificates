# Exact Bounds for Weiner's State-Discrimination Profile Facets ($n = 3, 4, 5$)

Self-contained, pure-Python standard-library, **zero-floating-point** noncommutative sum-of-squares (SOS) certificates, exact primal–dual quantum witnesses, exhaustive classical profile polytope censuses, and exact GPT bounds for M. Weiner, *Classical, quantum, and general probabilistic state-discrimination profiles*, [`arXiv:2609.17920v1`](https://arxiv.org/abs/2609.17920v1) (2026).

All five verification modules in `src/qc_lab/` contain **zero floating-point literals, zero references to `float`, and zero external numerical or solver imports** (enforced by AST tests and `./verify.sh`).

---

## Summary of Certified Results

### 1. Three-State Trine Bound — Conjecture 6.3 (`docs/weiner_trine_conj63_proof_note.pdf`)
- Proves **$\beta_{\mathrm{Q}} = \frac{3\sqrt{3}}{2} - 2 \approx 0.598076$** in every Hilbert-space dimension (including infinite dimensions), closing Conjecture 6.3 of `arXiv:2609.17920v1` via a closed-form degree-4 $\mathbb{Q}(\sqrt{3})$ SOS identity (6 rank-4 $10 \times 10$ Gram blocks) and a pure-$\mathbb{Q}$ positive-definite certificate within $2.402 \times 10^{-12}$.

### 2. Complete Four-State Classical Profile Facets (`docs/weiner_4state_facets_proof_note.pdf`, `docs/weiner_facets_phase2_note.pdf`, `docs/weiner_facets_phase3_note.pdf`)

| Facet | Classical | Qubit ($d = 2$) | Higher-Dim Quantum | All Quantum ($\mathrm{Q}$) | GPT |
|---|---:|---:|---:|---:|---:|
| $\gamma_2$ (pair, 6 facets) | $0$ | **$\frac{1}{4}$ (exact)** | **$6 - 4\sqrt{2}$ ($d = 3$, exact)** | **$6 - 4\sqrt{2}$ (exact)** | **$1$ (exact)** |
| $\gamma_3$ (triple, 4 facets) | $0$ | **$\frac{3\sqrt{3} - 5}{2}$ (exact)** | **$\frac{3\sqrt{3}}{2} - 2$ ($d = 3$, exact)** | **$\frac{3\sqrt{3}}{2} - 2$ (exact)** | **$1$ (exact)** |
| $\gamma_4$ (quadruple, 1 facet) | $0$ | **$2\sqrt{6} - \frac{8\sqrt{2}}{3}$ (exact, unique up to $O(3)$)** | $\ge 1.236773178128991\ldots$ ($d = 4$ real rank-2 conference matrix) | $\bigl[1.2367731781\ldots,\; \frac{2473547}{2000000}\bigr]$ (width $< 3.22 \times 10^{-7}$) | **$\frac{5}{2}$ (exact)** |

- **Exact $\gamma_{3,\text{qubit}} = \frac{3\sqrt{3}-5}{2}$:** Complete 5-case Euclidean reduction (`D, AAA, SSS, ASS, AAS`) with machine-checked exact $\mathbb{Q}(\sqrt{3})$ Gerretsen–Fermat–Torricelli Bernstein positivity and a 95-leaf pure-$\mathbb{Q}$ binary-partition cover.
- **Exact $\gamma_{4,\text{qubit}} = 2\sqrt{6} - \frac{8\sqrt{2}}{3}$:** Five-line Euclidean proof with uniqueness up to $O(3)$ (regular tetrahedron on $S^2$).
- **Strict qubit-to-ququart separation & $\approx 340{,}000\times$ bracket collapse on $\gamma_4$:** Real $d = 4$ rank-2 skew-symmetric conference-matrix witness at $t = \frac{31}{115}$ over $\mathbb{Q}(\sqrt{16380953678660041})$ (exact zero-gap on all 11 subsets) paired with a 52-word `PUabC` $S_4$-symmetric pure-$\mathbb{Q}$ PD SOS certificate ($\le \frac{2473547}{2000000} = 1.2367735$).

### 3. Complete Five-State Polytope Census & All Five-State Facet Hierarchies (`docs/weiner_facets_phase3_note.pdf`)

- **Complete exact census of $\mathcal{P}^{\mathrm{C}}_5$:** $\dim = 26$, exactly **$31$ irredundant facets in $5$ $S_5$-orbits**, **$0$ lifted 4-state facets** ($c_B^{(4)} = c_B^{(5)} + c_{B \cup \{5\}}^{(5)}$ identically on every ray), and exactly **$1{,}292$ vertices in $45$ $S_5$-orbits** ($52$ integral Bell vertices in $7$ orbits + $1{,}240$ fractional vertices in $38$ orbits), proved complete by exhausting all $206{,}367$ column supports of sizes $1 \dots 5$ over $\mathbb{Z}/\mathbb{Q}$ (reproducing $n = 4$: $15$ facets, $42$ vertices in $10$ orbits across $1{,}940$ supports).
- **Exact GPT maxima for all five $S_5$-orbits ($0, 1, 2, \frac{8}{3}, 5$):** Certified on both sides by explicit Weiner Theorem 4.3 rational probability tables passing all $4{,}030$ post-processing checks (including all $130$ self-subset checks) and verified positive-weight GPT dual identities for all five orbits.

| Five-State Facet | Classical | Qubit ($d = 2$) | Higher-Dim Quantum ($d \ge 3$) | All Quantum ($\mathrm{Q}$) | GPT |
|---|---:|---:|---:|---:|---:|
| $\gamma_2^{(5)}$ (10 facets; universal $n \ge 4$) | $0$ | **$\frac{1}{4}$ (exact)** | **$6 - 4\sqrt{2}$ ($d = 3$, exact)** | **$6 - 4\sqrt{2}$ (exact)** | **$1$ (exact)** |
| $\gamma_3^{(5)}$ (10 facets) | $0$ | $\ge \frac{9\sqrt{3} - 14}{6}$ | $\ge \frac{3\sqrt{3}}{2} - 2$ ($d = 3$) | $\bigl[\frac{3\sqrt{3}}{2} - 2,\; \frac{283}{400}\bigr]$ (gap $\approx 0.109424$) | **$2$ (exact)** |
| $\gamma_4^{(5)}$ (5 facets) | $0$ | $\bigl[2\sqrt{6} - \frac{8\sqrt{2}}{3} - 1,\; \frac{3\sqrt{3}}{2} - 2\bigr]$ | $d=3$: $\ge 0.8527706\ldots > \frac{3}{5}$; $d=5$: $\ge 1.23677317\ldots$ | $\bigl[1.23677317\ldots,\; \frac{1241}{1000}\bigr]$ (gap $\approx 0.004227$) | **$\frac{8}{3}$ (exact)** |
| $\gamma_5$ (1 facet) | $0$ | $\bigl[3\sqrt{2}+\frac{3\sqrt{3}}{2}-\frac{12\sqrt{5}}{5},\; \frac{29\sqrt{3}-34}{8}\bigr]$ | $\ge 2.04134342\ldots > \frac{203}{100}$ ($d = 4$ complex Paley-$C_5$) | $\bigl[2.04134342\ldots,\; \frac{281}{125}\bigr]$ (gap $\approx 0.206657$) | **$5$ (exact)** |

- Strict $\mathrm{C} < \mathrm{Q} < \mathrm{GPT}$ separations proved for all four quantum-violable orbits, and strict qubit-to-qudit ($d = 2 < d \ge 3$) separations proved for $\gamma_2^{(5)}$, $\gamma_4^{(5)}$, and $\gamma_5$ (with strict qubit-to-qutrit separation for $\gamma_3^{(5)}$ left open). All **53 pure-$\mathbb{Q}$ Level-2 Gram blocks** (`14` for $\gamma_5$, `20` for $\gamma_3^{(5)}$, `19` for $\gamma_4^{(5)}$) are certified full-rank strictly positive definite via exact rational `LDL^T`.

---

## Quick Offline Verification

Requirements: Python 3.12+ (pure standard library for all certificate/generator/renderer checks; optional `pytest` + `numpy` for the full regression suite).

```bash
./verify.sh
```

Or with `uv`:

```bash
uv run --python 3.12 --extra test bash ./verify.sh
```

---

## Repository Layout

```text
.
├── LICENSE                                      # MIT License
├── README.md
├── CHECKSUMS.sha256                             # SHA-256 digests for all tracked files
├── pyproject.toml
├── verify.sh                                    # One-command pure-stdlib exact verifier
├── docs/
│   ├── weiner_trine_conj63_proof_note.pdf        # Phase 1: Conjecture 6.3
│   ├── weiner_4state_facets_proof_note.pdf       # Phase 1: 4-state facets
│   ├── weiner_facets_phase2_note.pdf             # Phase 2: gamma_4 closure, exact gamma_{3,qubit}, gamma_5 L1
│   └── weiner_facets_phase3_note.pdf             # Phase 3: exact gamma_{4,qubit}, gamma_5 L2, complete 5-state census
├── src/qc_lab/
│   ├── oracles.py                               # Exact rational LDL^T PSD oracle
│   ├── npa_certificates.py                      # Exact quadratic-field towers & LDL^T
│   ├── weiner_four_state.py                     # Phase 1 projector algebra & 4-state verifiers
│   ├── weiner_phase2.py                         # Phase 2 exact verifiers
│   └── weiner_phase3.py                         # Phase 3 exact verifiers & exhaustive vertex closure
├── scripts/
│   ├── generate_weiner_trine_cert.py            # Phase 1 Conjecture 6.3 (--check)
│   ├── generate_weiner_4state_certs.py          # Phase 1 4-state facets (--check)
│   ├── generate_weiner_phase2_certs.py          # Phase 2 bundle (--check)
│   ├── generate_weiner_phase3_certs.py          # Phase 3 bundle (--check)
│   ├── render_weiner_phase2_note.py             # Deterministic Phase 2 note renderer (--check)
│   └── render_weiner_phase3_note.py             # Deterministic Phase 3 note renderer (--check)
├── data/
│   ├── npa/                                     # Phase 1 exact certificates & seeds
│   ├── weiner_phase2/                           # Phase 2 exact certificates, seeds, prior-art pin
│   └── weiner_phase3/                           # Phase 3 exact certificates, seeds, prior-art pin
└── tests/
    ├── test_weiner_trine_conj63.py
    ├── test_weiner_4state_facets.py
    ├── test_weiner_facets_phase2.py
    └── test_weiner_facets_phase3.py
```
