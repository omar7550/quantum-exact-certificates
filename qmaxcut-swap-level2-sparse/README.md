# Complete Exact Classification of 9-Vertex $\lambda_{\max} = 48$ Quantum MaxCut Swap-Level-2 Graphs (Phases 1 & 2)

Zero-float, pure-stdlib exact rational ($\mathbb{Q}$, pivoted $\mathrm{LDL}^T$) primal non-exactness and dual degree-2 swap-SOS certificates **completely classifying** the Level-2 swap-operator non-commutative sum-of-squares (ncSoS) Quantum MaxCut hierarchy on all **9-vertex graphs with $\lambda_{\max}(H_G) = 48$**, anchored to:

- **A. Bene Watts, A. Chowdhury, A. Epperly, J. W. Helton, & I. Klep**, *Quantum* **8**, 1352 (2024) (`arXiv:2307.15661v3`, Definition 2.1, Eqs. (2.13)–(2.14), Proposition 2.3, and Section 4.3.4 Proposition 4.14), under their normalization $H_G = \sum_{(i,j)\in E(G)} (I - X_i X_j - Y_i Y_j - Z_i Z_j) = \sum_{(i,j)\in E(G)} 2(I - \mathrm{SWAP}_{ij}) = 4\sum_{(i,j)\in E(G)} P^-_{ij}$.
- **Explicit Prior-Art Credit (Odd Complete Graphs):** **Z. He**, *"Exact linear-degree obstruction for odd complete-graph Pauli sum of squares"* (`10.5281/zenodo.24699474`, 2026-12-01), proving the odd complete-graph Pauli hierarchy obstruction on $K_{2k+1}$ (yielding the Level-2 swap lower bound $L_2^{\mathrm{swap}}(K_9) \ge 99/2$ via degree-2 Pauli substitution; combined with our machine-verified exact degree-1 swap-SOS upper certificate $\frac{n(n+2)}{2} I - H_{K_n} = \frac{2}{n+2}\sum_i(\sum_{j\neq i} S_{ij} - \frac{n-4}{2}I)^2$, this proves sharp equality $L_2^{\mathrm{swap}}(K_9) = 99/2$ and exactness $L_2^{\mathrm{swap}}(K_8) = 40$).

## Certified Results (100% Zero-Float Over $\mathbb{Q}$)

1. **Eight Directly Certified Non-Complete 9-Vertex Graphs ($30 \le |E| \le 35$):** Strictly outside Z. He's odd complete-graph scope, every graph below is certified over $\mathbb{Q}$ on both sides — exact pivoted rational $\mathrm{LDL}^T$ proving $48 I - \rho_0(H_G) \succeq 0$ (plus an exact integer eigenvector attaining $48$) AND exact rational $\mathrm{LDL}^T$ PSD of every symmetry block spanning all $|\tilde{\mathcal{B}}_2(9)| = 499$ degree-$\le 2$ swap basis elements proving $L_2^{\mathrm{swap}}(G) \ge \ell_{\mathrm{cert}} > 48$:

| Graph $G$ | $\overline{G}$ | $|E|$ | Exact $\lambda_{\max}(H_G)$ | Certified $\ell_{\mathrm{cert}}$ | Certified Gap |
|---|---|---:|---:|---:|---:|
| $K_9$ *(prior-art baseline)* | $\emptyset$ | 36 | 48 | `99/2` | `+3/2` |
| $K_9 - e$ | $K_2$ | 35 | 48 | `1722720/35713` | `+8496/35713` |
| $K_9 - 2K_2$ | $2K_2$ | 34 | 48 | `4815800/99971` | `+17192/99971` |
| $K_9 - 3K_2$ | $3K_2$ | 33 | 48 | `16030788/333331` | `+30900/333331` |
| $K_9 - K_3$ | $K_3$ | 33 | 48 | `40033690/833331` | `+33802/833331` |
| $K_9 - (K_3 + K_2)$ | $K_3 + K_2$ | 32 | 48 | `48023604/999997` | `+23748/999997` |
| **$K_9 - 4K_2$** | $4K_2$ | 32 | 48 | `4803504/99995` | `+3744/99995` |
| **$K_9 - (K_3 + 2K_2)$** | $K_3 + 2K_2$ | 31 | 48 | `600034746/12499997` | `+34890/12499997` |
| **$K_9 - 2K_3$** *(sparsest certified)* | $2K_3$ | 30 | 48 | `800012364/16666679` | `+11772/16666679` |

2. **Phase 2 — Complete Exact Classification Theorem & Sharp Threshold $e_{\min}(9; \lambda_{\max} = 48) = 30$:**
   - **Theorem 1 (Complete Exact Classification at $n = 9, \lambda_{\max} = 48$):** A 9-vertex simple graph $G$ with $\lambda_{\max}(H_G) = 48$ fails Level-2 ($L_2^{\mathrm{swap}}(G) > 48$) **if and only if** its complement $\overline{G}$ is isomorphic to a subgraph of $\{2K_3, K_3 + 2K_2, 4K_2\}$ — i.e., **exactly the 14 graphs** consisting of $K_9$ and the 13 non-complete graphs above. Every other 9-vertex graph with $\lambda_{\max}(H_G) = 48$ is proved Level-2 exact ($L_2^{\mathrm{swap}}(G) = 48$) over $\mathbb{Q}$.
   - **Corollary 1 (Exact Threshold & Unique Inclusion-Minimality):** $e_{\min}(9; \lambda_{\max} = 48) = 30$ unconditionally, and $\{K_9 - 2K_3\text{ (30e)},\; K_9 - (K_3 + 2K_2)\text{ (31e)},\; K_9 - 4K_2\text{ (32e)}\}$ are the unique inclusion-minimal non-exact witnesses among all 9-vertex $\lambda_{\max} = 48$ graphs.
   - **Exact 4-Element Minimal Forbidden Complement Antichain & Four Zero-Float Degree-2 Swap-SOS Proofs:** Exact combinatorial verification proves $3P_3$ is strictly redundant ($2P_3 + K_2 \subsetneq 3P_3$), leaving the exact 4-element antichain $\mathcal{F}_{\min} = \{K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2\}$. All four maximal boundary graphs $H = K_9 - F$ ($F \in \mathcal{F}_{\min}$) are certified via 100% zero-float exact rational `LDL^T` + exact Gershgorin dominance + direct symbolic $\mathbb{Q}[S_9]$ expansion + exact equality in the faithful qubit swap quotient $\mathbb{Q}[S_9] / I_{\mathrm{qubit}}$ on $W_4$ (plus exact rational nullity $\dim \ker(48I - H) \ge 1$ and exact degree-1 edge-deletion anti-monotonicity $(I - s_e)^2 = 2(I - s_e)$ in $\mathbb{Z}[S_9]$), resolving all 10 isomorphism classes (93 labeled edges) of 1-edge deletions from the 3 minimal generators.
   - **Exploratory Part B Numerical Screen:** Full-$\mathrm{Aut}(G)$ Clarabel screening across 36 recorded graphs ($n = 8, 9, 10$) finds all 36 within numerical solver tolerance (`[-8.09e-06, +3.72e-09]`; numerical screening only, distinct from the exact rational proofs in Phases 1 & 2).

## Standalone Zero-Dependency Verification

Requires only `python3` (3.11+ / 3.12, pure standard library — zero NumPy/SciPy/SDP solver dependencies):

```bash
./verify.sh
```

`./verify.sh` verifies `CHECKSUMS.sha256` and runs all **6** optimized (`python3 -I -B -O`) zero-float pure-stdlib verification gates across both **Phase 1** (primal `LDL^T` moment certificates, baselines, $K_8$/$K_9$ degree-1 swap SOS, 13-graph monotone family) and **Phase 2** (exact 4-element $\mathcal{F}_{\min}$ antichain, exact $\mathbb{Z}[S_9]$ anti-monotonicity, all 4 exact rational degree-2 swap-SOS certificates in the qubit swap quotient $W_4$, exact rational nullity on all 4 boundaries & 10 generator 1-edge deletion classes, and deterministic note rendering).

See [docs/qmaxcut_swap_l2_sparse_note.pdf](docs/qmaxcut_swap_l2_sparse_note.pdf) (Phase 1) and [docs/qmaxcut_swap_l2_phase2_note.pdf](docs/qmaxcut_swap_l2_phase2_note.pdf) (Phase 2) for the complete mathematical expositions.

## License

MIT License — see [LICENSE](LICENSE).
