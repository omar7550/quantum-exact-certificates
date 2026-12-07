# Exact Rational Level-2 Swap-Hierarchy Non-Exactness on Non-Complete 9-Vertex Graphs

## 1. Executive Summary & Prior-Art Attribution

In A. Bene Watts, A. Chowdhury, A. Epperly, J. W. Helton, & I. Klep, *Quantum* **8**, 1352 (2024) (`arXiv:2307.15661v3`, Section 4.3.4, Proposition 4.14 and the subsequent open question), the authors reported numerical evidence up to tolerance $10^{-7}$ that the second level $L_2^{\mathrm{swap}}(G)$ of the swap-operator non-commutative sum-of-squares (ncSoS) hierarchy is exact for all unweighted graphs on $n \le 8$ vertices, and asked for the smallest graph on which $L_2^{\mathrm{swap}}(G) > \lambda_{\max}(H_G)$.

**Explicit Prior-Art Credit (Odd Complete Graphs):**
- On `2026-12-01`, Z. He posted *"Exact linear-degree obstruction for odd complete-graph Pauli sum of squares"* (`10.5281/zenodo.24699474`, v1.0), proving that on odd complete graphs $K_{2k+1}$ ($n \ge 3$), the Pauli moment/SoS hierarchy without total-spin constraints first becomes exact at level $\ell = (n+1)/2$, with exact gap $3/8$ in singlet-projector units ($3/2$ in Bene Watts et al. units). Substituting each swap operator $S_{ij} = \frac{1}{2}(I + X_i X_j + Y_i Y_j + Z_i Z_j)$ sends the level-2 swap relaxation into Pauli level 4, giving the lower bound $L_2^{\mathrm{swap}}(K_9) \ge 99/2$. Combining that lower bound with the exact degree-1 swap-SOS upper certificate $\frac{n(n+2)}{2} I - H_{K_n} = \frac{2}{n+2}\sum_i(\sum_{j \ne i} S_{ij} - \frac{n-4}{2}I)^2$ (verified over $\mathbb{Q}$ in `qc_lab.qmaxcut_swap_l2`) establishes sharp equality $L_2^{\mathrm{swap}}(K_9) = 99/2$ and exactness $L_2^{\mathrm{swap}}(K_8) = 40$.
- Z. He's theorem applies **only to odd complete graphs $K_{2k+1}$**. It does not address non-complete 9-vertex graphs or minimum-edge non-exact thresholds on 9 vertices.

**New Results Certified Here (100% Zero-Float Exact Rational $\mathrm{LDL}^T$):**
1. **Eight directly certified non-complete 9-vertex graphs strictly outside Z. He's complete-graph scope**, spanning every edge count from $|E| = 35$ down to **$|E| = 30$ ($K_9 - 2K_3$)**, with machine-checked zero-float exact rational $\mathrm{LDL}^T$ proofs of BOTH $\lambda_{\max}(H_G) \le 48$ (with exact integer eigenvectors attaining $48$) AND $L_2^{\mathrm{swap}}(G) \ge \ell_{\mathrm{cert}} > 48$ across all $499$ degree-$\le 2$ swap basis elements.
2. **Exact monotonicity family of 13 provably non-exact non-complete 9-vertex graphs & unconditional bound $e_{\min}(9; \lambda_{\max} = 48) \le 30$:** Because $2(I - s_{ij}) = (I - s_{ij})^2$ is a degree-1 square in $\mathcal{A}_n$, both $\lambda_{\max}(H_{G'}) \le \lambda_{\max}(H_G)$ and $L_2^{\mathrm{swap}}(G') \le L_2^{\mathrm{swap}}(G)$ hold for every spanning subgraph $G' \subseteq G$. Transferring our three sparsest certified witnesses — $K_9 - 2K_3$ ($30$ edges), $K_9 - (K_3 + 2K_2)$ ($31$ edges), and $K_9 - 4K_2$ ($32$ edges, near-regular $7^8, 8^1$) — to all spanning supergraphs inside $K_9$ proves unconditionally that **all 13 non-complete graphs** whose complements are nonempty subgraphs of $\{2K_3, K_3 + 2K_2, 4K_2\}$ have $\lambda_{\max}(H_G) = 48$ and $L_2^{\mathrm{swap}}(G) > 48$, proving $e_{\min}(9; \lambda_{\max} = 48) \le 30$.
3. **Explicit open boundary scope:** Completeness of this 13-graph family among all $\lambda_{\max}(H_G) = 48$ non-complete 9-vertex graphs, equality $e_{\min}(9; \lambda_{\max} = 48) = 30$, global inclusion-minimality of the three generators, and Level-2 exactness of the three 29-edge subgraphs of $K_9 - 2K_3$ remain **open** pending exact degree-2 swap-SOS upper certificates on the five boundary complements $H \in \{K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2, 3P_3\}$ (whose exact spectral maxima $\lambda_{\max} = 48$ are verified here over $\mathbb{Q}$).

## 2. Hamiltonian Normalization & Exact Proof Architecture

We adopt the exact convention of Bene Watts et al. (*Quantum* **8**, 1352, 2024, Definition 2.1, Eq. (2.13)–(2.14), and Proposition 2.3):

$$H_G = \sum_{(i,j) \in E(G)} (I - X_i X_j - Y_i Y_j - Z_i Z_j) = \sum_{(i,j) \in E(G)} 2(I - \mathrm{SWAP}_{ij}) = 4 \sum_{(i,j) \in E(G)} P^-_{ij}.$$

- **Unit conversions:** Divide all energies and gaps by $2$ for the unscaled $\sum (I - \mathrm{SWAP}_{ij})$ convention, or by $4$ for Z. He's singlet-projector $\sum P^-_{ij}$ convention (e.g., on $K_9$, $48 \leftrightarrow 24 \leftrightarrow 12$ and gap $3/2 \leftrightarrow 3/4 \leftrightarrow 3/8$).

### Zero-Float Certification on Both Sides of $\lambda_{\max}(H_G) < L_2^{\mathrm{swap}}(G)$

Let $W_{\lfloor n/2 \rfloor} \subset (\mathbb{C}^2)^{\otimes n}$ be the Hamming-weight-$\lfloor n/2 \rfloor$ subspace ($\dim W_4 = \binom{9}{4} = 126$ for $n = 9$). By Young's rule, $W_{\lfloor n/2 \rfloor} \cong \bigoplus_{k=0}^{\lfloor n/2 \rfloor} S^{(n-k, k)}$ carries every two-row Specht irrep with multiplicity $1$, so the restriction $\rho_0: \mathcal{A}_n \to \mathrm{End}(W_{\lfloor n/2 \rfloor})$ is a faithful $*$-isomorphism onto the qubit swap matrix algebra $\mathcal{S}_n^{\mathrm{swap}}$.

1. **Unconditional Upper Bound $\lambda_{\max}(H_G) \le u_{\mathrm{cert}}$:** Every $SU(2)$ multiplet intersects $W_{\lfloor n/2 \rfloor}$, so $\lambda_{\max}(H_G) = \lambda_{\max}(\rho_0(H_G))$. We certify $u_{\mathrm{cert}} I - \rho_0(H_G) \succeq 0$ on the exact integer $126 \times 126$ matrix via pivoted rational $\mathrm{LDL}^T$ (`qc_lab.oracles.verify_exact_rational_psd`), and also provide an exact integer eigenvector $v \in \mathbb{Z}^{126}$ verifying $\rho_0(H_G) v = u_{\mathrm{cert}} v$.
2. **Unconditional Lower Bound $L_2^{\mathrm{swap}}(G) \ge \ell_{\mathrm{cert}}$:** We exhibit an explicit symmetric integer matrix $\tilde{X} \in \mathbb{Z}^{126 \times 126}$ (compactly encoded by exact integer weights on $\mathrm{Aut}(G)$ pair-orbits) with $D = \mathrm{Tr}(\tilde{X}) > 0$. Because $L(A) := \mathrm{Tr}(\tilde{X} \rho_0(A))/D$ is a unital real $*$-linear functional on the entire swap algebra $\mathcal{A}_n$, it **automatically satisfies every $S_n$, 3-qubit antisymmetrizer, and degree-4 Temperley-Lieb relation identically**. On the orthogonalized Bene Watts et al. degree-$\le 2$ basis $\tilde{\mathcal{B}}_2$ ($|\tilde{\mathcal{B}}_2(9)| = 499$), we decompose the moment matrix $M(\tilde{X})_{a,b} = \mathrm{Tr}(\tilde{X} \rho_0(a)\rho_0(b)^T)$ across an exact integer orthogonal symmetry basis generated by commuting involutions $H \cong \mathbb{Z}_2^k \le \mathrm{Aut}(G)$ (plus an optional normalizing involution $s$, with explicit zero cross-block verification) and certify **every single block PSD via exact rational $\mathrm{LDL}^T$**.

## 3. Certified Portfolio (Exact Rational $\mathrm{LDL}^T$)

### 3.1 Exact Baselines ($K_3, K_4, K_5, K_8$)

| Graph | $n$ | $|E|$ | Exact $\lambda_{\max}(H_G)$ | Upper Bound Proof | Level-2 Exactness SOS Proof |
|---|---:|---:|---:|---|---|
| $K_3$ | 3 | 3 | $6$ | Exact $\mathrm{LDL}^T$ + exact integer eigenvector | Closed-form degree-2 polynomial SOS in $H_G$ verified over $\mathbb{Q}$ |
| $K_4$ | 4 | 6 | $12$ | Exact $\mathrm{LDL}^T$ + exact integer eigenvector | Closed-form degree-2 polynomial SOS in $H_G$ verified over $\mathbb{Q}$ |
| $K_5$ | 5 | 10 | $16$ | Exact $\mathrm{LDL}^T$ + exact integer eigenvector | Closed-form degree-2 polynomial SOS in $H_G$ verified over $\mathbb{Q}$ |
| $K_8$ | 8 | 28 | $40$ | Exact $\mathrm{LDL}^T$ + exact integer eigenvector | Exact degree-1 swap-SOS identity $40I - H_{K_8} = \frac{1}{5}\sum_i(\sum_{j\ne i} S_{ij} - 2I)^2$ verified over $\mathbb{Q}$ |

### 3.2 Certified Non-Exact Graphs ($K_9$ Prior-Art Baseline + 8 New Non-Complete 9-Vertex Graphs)

| Graph $G$ | $\overline{G}$ | $|E|$ | Degree Sequence | $|\mathrm{Aut}(G)|$ | Exact $u_{\mathrm{cert}}$ | Certified $\ell_{\mathrm{cert}}$ (decimal) | Certified Gap $\ell_{\mathrm{cert}} - u_{\mathrm{cert}}$ | Exact Rational $\ell_{\mathrm{cert}}$ | Role |
|---|---|---:|---|---:|---:|---:|---:|---|---|
| $K_9$ | $\emptyset$ | 36 | `8^9` | 362880 | 48 | `49.50000000` | `+1.50000000` | `99/2` | Prior-art baseline (Z. He 2026 + degree-1 SOS) |
| $K_9 - 2K_3$ | $2K_3$ | 30 | `6^6, 8^3` | 432 | 48 | `48.00070632` | `+0.00070632` | `800012364/16666679` | **Sparsest certified (30 edges; minimal in 13-family)** |
| $K_9 - (K_3 + 2K_2)$ | $K_3 + 2K_2$ | 31 | `6^3, 7^4, 8^2` | 96 | 48 | `48.00279120` | `+0.00279120` | `600034746/12499997` | **Minimal generator in 13-family** |
| $K_9 - 4K_2$ | $4K_2$ | 32 | `7^8, 8^1` | 384 | 48 | `48.03744187` | `+0.03744187` | `4803504/99995` | **Minimal generator in 13-family** |
| $K_9 - (K_3 + K_2)$ | $K_3 + K_2$ | 32 | `6^3, 7^2, 8^4` | 288 | 48 | `48.02374807` | `+0.02374807` | `48023604/999997` | Certified non-complete |
| $K_9 - K_3$ | $K_3$ | 33 | `6^3, 8^6` | 4320 | 48 | `48.04056251` | `+0.04056251` | `40033690/833331` | Certified non-complete |
| $K_9 - 3K_2$ | $3K_2$ | 33 | `7^6, 8^3` | 288 | 48 | `48.09270065` | `+0.09270065` | `16030788/333331` | Certified non-complete |
| $K_9 - 2K_2$ | $2K_2$ | 34 | `7^4, 8^5` | 960 | 48 | `48.17196987` | `+0.17196987` | `4815800/99971` | Certified non-complete |
| $K_9 - e$ | $K_2$ | 35 | `7^2, 8^7` | 10080 | 48 | `48.23789656` | `+0.23789656` | `1722720/35713` | Certified non-complete |

> Note on $K_9$: Using exact Lagrange interpolation on the five 2-row irreps of $S_9$ with weights $w = (175, -1760, 8019, -22176, 48510)/32768$, the five $S_9$ overlap-orbit integers are `[81920, -19456, 12224, -17080, 62417]`, certifying the lower bound $L_2^{\mathrm{swap}}(K_9) \ge 99/2$. Combined with the exact degree-1 swap-SOS upper certificate $\frac{99}{2} I - H_{K_9} = \frac{2}{11}\sum_{i=0}^{8}(\sum_{j \ne i} S_{ij} - \frac{5}{2}I)^2$, this proves sharp equality $L_2^{\mathrm{swap}}(K_9) = 99/2$ (gap $+3/2 = 4 \times 3/8$).

## 4. Monotone Non-Exact Family of 13 Non-Complete Graphs & Open Boundary ($n = 9$)

Because 2*(I - s_{ij}) = (I - s_{ij})^2 is a degree-1 Hermitian square in the swap algebra A_n, both lambda_max(H_{G'}) <= lambda_max(H_G) and L_2^{swap}(G') <= L_2^{swap}(G) hold for every spanning subgraph G' <= G. Every spanning supergraph G = K_9 - H of any of the three exact-rational LDL^T-certified sparse graphs K_9 - 2K_3 (30 edges), K_9 - (K_3 + 2K_2) (31 edges), or K_9 - 4K_2 (32 edges) therefore has exact lambda_max(H_G) = 48 and strict Level-2 non-exactness L_2^{swap}(G) > 48. Enumerating all nonempty subgraphs H of {2K_3, K_3 + 2K_2, 4K_2} up to isomorphism yields exactly 13 provably non-exact non-complete 9-vertex graphs (8 directly certified by exact rational LDL^T plus 5 exact monotonicity supergraphs), establishing unconditionally e_min(9; lambda_max = 48) <= 30.

| Complement $\overline{G}$ | $|E(G)|$ | $|\mathrm{Aut}(G)|$ | Minimal in 13-Family | Proof Source | Exact Proved $L_2^{\mathrm{swap}}(G)$ Lower Bound | Exact Gap Lower Bound |
|---|---:|---:|---|---|---|---|
| $K_2$ | 35 | 10080 | No | Direct $\mathrm{LDL}^T$ (`k9_minus_e`) | `1722720/35713` | `+8496/35713` |
| $2K_2$ | 34 | 960 | No | Direct $\mathrm{LDL}^T$ (`k9_minus_2k2`) | `4815800/99971` | `+17192/99971` |
| $P_3$ | 34 | 1440 | No | Monotonicity from `k9_minus_k3` | `40033690/833331` | `+33802/833331` |
| $3K_2$ | 33 | 288 | No | Direct $\mathrm{LDL}^T$ (`k9_minus_3k2`) | `16030788/333331` | `+30900/333331` |
| $K_3$ | 33 | 4320 | No | Direct $\mathrm{LDL}^T$ (`k9_minus_k3`) | `40033690/833331` | `+33802/833331` |
| $P_3 + K_2$ | 33 | 96 | No | Monotonicity from `k9_minus_k3_k2` | `48023604/999997` | `+23748/999997` |
| $4K_2$ | 32 | 384 | Yes | Direct $\mathrm{LDL}^T$ (`k9_minus_4k2`) | `4803504/99995` | `+3744/99995` |
| $K_3 + K_2$ | 32 | 288 | No | Direct $\mathrm{LDL}^T$ (`k9_minus_k3_k2`) | `48023604/999997` | `+23748/999997` |
| $P_3 + 2K_2$ | 32 | 32 | No | Monotonicity from `k9_minus_k3_2k2` | `600034746/12499997` | `+34890/12499997` |
| $2P_3$ | 32 | 48 | No | Monotonicity from `k9_minus_2k3` | `800012364/16666679` | `+11772/16666679` |
| $K_3 + 2K_2$ | 31 | 96 | Yes | Direct $\mathrm{LDL}^T$ (`k9_minus_k3_2k2`) | `600034746/12499997` | `+34890/12499997` |
| $K_3 + P_3$ | 31 | 72 | No | Monotonicity from `k9_minus_2k3` | `800012364/16666679` | `+11772/16666679` |
| $2K_3$ | 30 | 432 | Yes | Direct $\mathrm{LDL}^T$ (`k9_minus_2k3`) | `800012364/16666679` | `+11772/16666679` |

### 4.1 Open Boundary Complements & 29-Edge Subgraphs of $K_9 - 2K_3$ (Exact Spectral Verification Only)

Equivalently, the 14 graphs (K_9 plus the 13 non-complete graphs above) are exactly the 9-vertex complements of disjoint unions of K_2, P_3, K_3 components avoiding the five minimal forbidden complements H in {K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2, 3P_3}. While all five boundary complements have exact verified lambda_max(H_{K_9 - H}) = 48 over Q, exact degree-2 swap-SOS upper certificates proving L_2^{swap}(K_9 - H) <= 48 have not yet been constructed; consequently, completeness of the 13-graph list among all lambda_max = 48 graphs, equality e_min(9; lambda_max = 48) = 30, global inclusion-minimality of the three generators, and Level-2 exactness of the three 29-edge subgraphs of K_9 - 2K_3 remain open.

| Complement $\overline{G}$ | $|E(G)|$ | Certified Spectral Bound over $\mathbb{Q}$ | Level-2 Upper-SOS Status |
|---|---:|---|---|
| $K_{1,3}$ | 33 | Exact $\lambda_{\max}(H_G) = 48$ | `open_upper_sos_not_certified` |
| $P_4$ | 33 | Exact $\lambda_{\max}(H_G) = 48$ | `open_upper_sos_not_certified` |
| $3K_2 + P_3$ | 31 | Exact $\lambda_{\max}(H_G) = 48$ | `open_upper_sos_not_certified` |
| $2P_3 + K_2$ | 31 | Exact $\lambda_{\max}(H_G) = 48$ | `open_upper_sos_not_certified` |
| $3P_3$ | 30 | Exact $\lambda_{\max}(H_G) = 48$ | `open_upper_sos_not_certified` |
| $2K_3 + K_2$ (29-edge subgraph of $K_9 - 2K_3$) | 29 | Exact $\lambda_{\max}(H_G) = 48$ | `open_upper_sos_not_certified` |
| $paw + K_3$ (29-edge subgraph of $K_9 - 2K_3$) | 29 | Exact $\lambda_{\max}(H_G) = 48$ | `open_upper_sos_not_certified` |
| $K_3-bridge-K_3$ (29-edge subgraph of $K_9 - 2K_3$) | 29 | Certified $\lambda_{\max}(H_G) \le 236/5 < 48$ | `open_upper_sos_not_certified` |

## 5. Reproducibility & Verification Commands

All verification is 100% offline, solver-free, pure Python stdlib (`Fraction` + exact `LDL^T`), with zero floating-point operations and zero `assert` statements in `src/qc_lab/qmaxcut_swap_l2.py` (enforced under both `python` and `python -O`):

```bash
uv run --python 3.12 python -O scripts/generate_qmaxcut_swap_l2_certs.py --check
uv run --python 3.12 python -O scripts/render_qmaxcut_swap_l2_note.py --check
uv run --python 3.12 pytest -v -W error tests/test_qmaxcut_swap_l2.py
```

## 6. Prior-Art Pin Summary

Observed UTC: `2026-12-04T20:36:00Z` (see `data/qmaxcut_swap_l2/prior_art_pin.json`).

- **Adam Bene Watts, Anirban Chowdhury, Aidan Epperly, J. William Helton, Igor Klep**, *Relaxations and Exact Solutions to Quantum Max Cut via the Algebraic Structure of Swap Operators* (Quantum 8, 1352 (2024), `10.22331/q-2024-05-22-1352`, 2024-05-22): Introduces the swap-operator algebra A_n = C[S_n]/I_n and its ncSoS hierarchy (Algorithm 1); numerically checks L_2^swap(G) exactness for all unweighted graphs with n <= 8 (Proposition 4.14) and asks for the smallest non-exact graph.
- **Zixuan He**, *Exact linear-degree obstruction for odd complete-graph Pauli sum of squares* (Zenodo v1.0, `10.5281/zenodo.24699474`, 2026-12-01): Proves that on odd complete graphs K_{2k+1} (n >= 3), the Pauli moment/SoS hierarchy without added total-spin constraints first becomes exact at level l = (n+1)/2, with exact gap 3/8 in singlet-projector units (= 3/2 in Bene Watts et al. units) for all 1 <= l <= (n-1)/2. Substituting each swap S_{ij} = (I + X_i X_j + Y_i Y_j + Z_i Z_j)/2 sends the level-2 swap test into Pauli level 4, yielding the lower bound L_2^swap(K_9) >= 99/2; combining with the exact degree-1 swap-SOS upper certificate [n(n+2)/2]I - H_{K_n} = [2/(n+2)] sum_i (sum_{j!=i} S_{ij} - ((n-4)/2)I)^2 establishes sharp equality L_2^swap(K_9) = 99/2 (and L_2^swap(K_8) = 40). Explicitly limited to odd complete graphs K_{2k+1}; does NOT cover non-complete 9-vertex graphs.
- **Zixuan He**, *An exact first-level projector certificate for the six-cycle quantum Max Cut* (Zenodo v1.0, `10.5281/zenodo.24699478`, 2026-12-01): Exact level-1 NPA projector SoS certificate for C_6 (m = (5 + sqrt(13))/2 in singlet-projector units). Does not address level-2 swap-hierarchy non-exactness.
- **Jun Takahashi, Chaithanya Rayudu, Cunlu Zhou, Robbie King, Kevin Thompson, Ojas Parekh**, *An SU(2)-symmetric Semidefinite Programming Hierarchy for Quantum Max Cut* (arXiv, `2307.15688v3`, 2023-07-28): Parallel SU(2)-symmetric SDP hierarchy for Quantum Max Cut; does not establish non-complete n=9 or n=10 level-2 swap-hierarchy non-exactness certificates.
- **Igor Klep, Tea Strekelj, Jurij Volcic**, *Quantum Max d-Cut via qudit swap operators* (Quantum 10, 2203 (2026), `10.22331/q-2026-09-03-2203`, 2026-09-03): Extends the swap-operator algebra and hierarchy to qudits (local dimension d); exact solutions for complete bipartite graphs and isotypic-component refinements. Does not establish non-complete qubit level-2 non-exactness at n=9 or n=10.
- **Tea Strekelj**, *Quantum Max Cut for complete tripartite graphs* (arXiv, `2512.03740v1`, 2025-12-03): Exact QMC maximum eigenvalues for complete tripartite graphs for local dimensions d <= 3.
