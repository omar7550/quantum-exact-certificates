# Exact Rational Level-2 Swap-Hierarchy Non-Exactness on Non-Complete 9-Vertex Quantum MaxCut Graphs

Zero-float, pure-stdlib exact rational ($\mathbb{Q}$, pivoted $\mathrm{LDL}^T$) non-exactness certificates for the Level-2 swap-operator non-commutative sum-of-squares (ncSoS) Quantum MaxCut hierarchy on **non-complete 9-vertex graphs**, anchored to:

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

2. **Monotone Non-Exact Family of 13 Non-Complete 9-Vertex Graphs & Unconditional Bound $e_{\min}(9; \lambda_{\max} = 48) \le 30$:** Because $2(I - s_{ij}) = (I - s_{ij})^2$ is a degree-1 square in the swap algebra $\mathcal{A}_9$, spanning-supergraph monotonicity transfers the three sparsest certified witnesses ($K_9 - 2K_3$, $K_9 - (K_3 + 2K_2)$, $K_9 - 4K_2$) to all **13** non-complete 9-vertex graphs whose complements are nonempty subgraphs of $\{2K_3, K_3 + 2K_2, 4K_2\}$, proving unconditionally $\lambda_{\max}(H_G) = 48$, $L_2^{\mathrm{swap}}(G) > 48$, and $e_{\min}(9; \lambda_{\max} = 48) \le 30$.
3. **Explicit Open Boundary Scope:** Completeness of this 13-graph family among all $\lambda_{\max} = 48$ graphs, equality $e_{\min}(9; \lambda_{\max} = 48) = 30$, global inclusion-minimality of the three generators, and Level-2 exactness of the five boundary complements ($K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2, 3P_3$, all certified $\lambda_{\max} = 48$ over $\mathbb{Q}$) and the three 29-edge subgraphs of $K_9 - 2K_3$ (including $K_9 - (K_3\text{-bridge-}K_3)$, whose $\lambda_{\max} \le 236/5 < 48$ requires its own upper bound) remain **open** pending exact degree-2 swap-SOS upper certificates.

## Standalone Zero-Dependency Verification

Requires only `python3` (3.11+ / 3.12, pure standard library — zero NumPy/SciPy/SDP solver dependencies):

```bash
./verify.sh
```

`./verify.sh` verifies `CHECKSUMS.sha256`, runs both optimized (`python3 -I -B -O`) exact zero-float certificate and note-renderer checks (verifying swap-algebra relations, all 4 exact baselines including $K_8$ degree-1 swap SOS, $K_9$ exact $99/2$ lower + degree-1 swap SOS upper certificates, and all 8 non-complete 9-vertex certificates across all 499 swap basis elements), verifies all 13 monotone family inclusions and all 8 exact spectral bounds in `data/qmaxcut_swap_l2/census_summary.json`, and runs `pytest` if installed.

See [docs/qmaxcut_swap_l2_sparse_note.md](docs/qmaxcut_swap_l2_sparse_note.md) for the complete mathematical exposition and prior-art provenance.

## License

MIT License — see [LICENSE](LICENSE).
