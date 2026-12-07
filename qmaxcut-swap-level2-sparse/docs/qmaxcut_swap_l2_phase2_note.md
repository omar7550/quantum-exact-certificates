# Complete Exact Classification of 9-Vertex $\lambda_{\max} = 48$ Quantum MaxCut Swap-Level-2 Graphs via Zero-Float Rational Degree-2 Swap-SOS Certificates

## 1. Executive Summary & Main Theorems

This Phase 2 note **completely closes** the exact open classification problem left by Q21 (`docs/qmaxcut_swap_l2_sparse_note.md`, `omar7550/qmaxcut-swap-level2-sparse`) for the second level $L_2^{\mathrm{swap}}(G)$ of the Bene Watts et al. (*Quantum* **8**, 1352, 2024; `arXiv:2307.15661v3`) swap-operator non-commutative sum-of-squares (ncSoS) hierarchy on 9-vertex unweighted graphs with $\lambda_{\max}(H_G) = 48$, and reports an exploratory Phase 2 numerical Clarabel screen of 36 graphs across $n \in \{8, 9, 10\}$.

We retain the exact Bene Watts et al. (2024) Hamiltonian normalization throughout:

$$H_G = \sum_{(i,j) \in E(G)} (I - X_i X_j - Y_i Y_j - Z_i Z_j) = \sum_{(i,j) \in E(G)} 2(I - \mathrm{SWAP}_{ij}) = 4 \sum_{(i,j) \in E(G)} P^-_{ij}.$$

### Theorem 1 (Complete Exact Classification at $n = 9, \lambda_{\max} = 48$)

> A 9-vertex simple graph G with lambda_max(H_G) = 48 fails Level-2 of the swap-operator ncSoS hierarchy (L_2^{swap}(G) > 48) if and only if its complement G_bar is isomorphic to a subgraph of {2K_3, K_3 + 2K_2, 4K_2} -- namely, exactly the 14 graphs consisting of K_9 (Z. He 2026) and the 13 non-complete graphs certified in Q21. Every other 9-vertex graph G with lambda_max(H_G) = 48 is Level-2 exact (L_2^{swap}(G) = 48), proved unconditionally over Q by exact rational degree-2 swap-SOS certificates on the four maximal boundary graphs K_9 - F (F in F_min = {K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2}) together with exact degree-1 edge-deletion anti-monotonicity (I - s_e)^2 = 2(I - s_e) in Z[S_9].

### Corollary 1 (Exact Threshold & Global Inclusion-Minimality)

> e_min(9; lambda_max = 48) = 30 unconditionally (improving Q21's upper bound <= 30 to sharp equality), and {K_9 - 2K_3 (30 edges), K_9 - (K_3 + 2K_2) (31 edges), K_9 - 4K_2 (32 edges)} are the unique inclusion-minimal non-exact witnesses among all 9-vertex graphs with lambda_max(H_G) = 48.

### Combinatorial Sharpening over Q21 ($|\mathcal{F}_{\min}| = 4$, Not $5$)

Q21 conjectured five minimal forbidden complements {K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2, 3P_3}. Exact combinatorial analysis proves that 3P_3 is strictly redundant because deleting one edge from a P_3 component yields 2P_3 + K_2 subsetneq 3P_3 (explicit embedding [0, 1, 2, 3, 4, 5, 6, 7]). Thus the exact minimal forbidden complement antichain has cardinality 4: F_min = {K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2}.

## 2. Proof Architecture (100% Zero-Float Exact Rational over $\mathbb{Q}$)

1. **Exact Anti-Monotonicity in $\mathbb{Z}[S_9]$:** Directly expanding $(I - s_{ij})(I - s_{ij})^* = 2(I - s_{ij})$ via exact permutation composition in $\mathbb{Z}[S_9]$ for all $\binom{9}{2} = 36$ edges proves that for any spanning subgraph $G \subseteq H$, $H_H - H_G = \sum_{e \in E(H) \setminus E(G)} (I - s_e)^2$ is a degree-1 swap-SOS. Consequently, if $48 I - H_H \in \Sigma_2(\mathcal{A}_9)$ is a degree-2 swap-SOS ($L_2^{\mathrm{swap}}(H) \le 48$), then $48 I - H_G \in \Sigma_2(\mathcal{A}_9)$ automatically, proving $L_2^{\mathrm{swap}}(G) \le 48$ (and hence exactness $L_2^{\mathrm{swap}}(G) = 48$ whenever $\lambda_{\max}(H_G) = 48$).
2. **Exact Combinatorial Poset Proof:** Exhaustive verification over all $2^6 = 64$ labeled 4-vertex graphs confirms that every one of the $38$ connected 4-vertex graphs contains either $K_{1,3}$ or $P_4$ as a subgraph; by spanning-tree leaf deletion, every connected graph on $\ge 4$ vertices contains $K_{1,3}$ or $P_4$. Among all $23$ multisets $(n_{K_2}, n_{P_3}, n_{K_3})$ of non-trivial components of order $\le 3$ satisfying $2 n_{K_2} + 3(n_{P_3} + n_{K_3}) \le 9$, exactly $14$ embed into $\{2K_3, K_3 + 2K_2, 4K_2\}$ ($K_9$ plus Q21's 13 non-complete graphs), and all $9$ remaining multisets embed $3K_2 + P_3$ or $2P_3 + K_2$ (with $3P_3$ strictly containing $2P_3 + K_2$). Thus every 9-vertex graph outside the 14-graph family is a spanning subgraph of $K_9 - F$ for at least one of the **four** antichain-minimal complements $F \in \mathcal{F}_{\min} = \{K_{1,3}, P_4, 3K_2 + P_3, 2P_3 + K_2\}$.
3. **Facial-Reduced Zero-Float Degree-2 Swap-SOS Certificates in the Qubit Swap Quotient:** For each $H = K_9 - F$ ($F \in \mathcal{F}_{\min}$), every SOS polynomial factor $f_i$ in a degree-2 certificate of $48 I - H_H$ with positive Gram decomposition $\sum q_{ij} f_i f_j^*$ must satisfy the adjoint facial constraint $\rho_0(f_i^*) E_{48} = 0$ on the exact top eigenspace $E_{48} = \ker(48 I - \rho_0(H_H)) \subseteq W_4$. Intersecting this exact integer facial subspace $\mathcal{V}_0(H)$ with an exact integer orthogonal symmetry block decomposition yields strictly positive-definite Gram blocks $Q_b = Q_{\mathrm{main}, b} + \Delta_b \succ 0$. For each block $b$, our pure-stdlib verifier checks: (a) exact rational Gershgorin dominance $\sum_j |(\Delta_b)_{ij}| \le \varepsilon_b$ (certifying $\Delta_b + \varepsilon_b I \succeq 0$); (b) exact pivoted rational $\mathrm{LDL}^T$ on $Q_{\mathrm{main}, b} - \varepsilon_b I \succeq 0$ (certifying $Q_b \succeq 0$ unconditionally); (c) direct symbolic expansion of $\sum_{a,b} Q_{a,b} e_a e_b^*$ in $\mathbb{Q}[S_9]$ using exact permutation composition (zero precomputed tables); and (d) exact equality in the faithful qubit swap quotient $\mathbb{Q}[S_9] / I_{\mathrm{qubit}}$ via evaluation on $W_4$ ($\dim W_4 = 126$, which by Young's rule contains one copy of every 2-row irreducible $S^{(9)}, S^{(8,1)}, S^{(7,2)}, S^{(6,3)}, S^{(5,4)}$, matching Bene Watts et al. Theorem 3.6 & Eq. (4.1)) with exact $\mathrm{Aut}(H)$-Reynolds verification matching $48 I - \rho_0(H_H)$ entry-by-entry over $\mathbb{Q}$. (Equality in the unquotiented group algebra $\mathbb{Q}[S_9]$ is impossible since the sign character satisfies $\chi(48 I - H_H) = 48 - 4|E(H)| < 0$.)

## 3. Certified Exact Rational Degree-2 Swap-SOS Portfolio ($\mathcal{F}_{\min}$)

| Certificate ID | Graph $H = K_9 - F$ | $F \in \mathcal{F}_{\min}$ | $|E(H)|$ | Degree Sequence | $|\mathrm{Aut}(H)|$ | $\dim E_{48}$ | Facial Blocks | $\dim \mathcal{V}_0$ | $\mathrm{Aut}(H)$ Orbits | $D_{\mathrm{main}}$ | Sparse $\Delta$ Entries | Status |
|---|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| `k9_minus_k13_sos` | $K_9 - K_{1,3}$ | $K_{1,3}$ | 33 | `5^1, 7^3, 8^5` | 720 | 5 | 12 | 321 | 100 | `10000000` | 37 | **Certified $L_2^{\mathrm{swap}}(H) = 48$ over $\mathbb{Q}$** |
| `k9_minus_p4_sos` | $K_9 - P_4$ | $P_4$ | 33 | `6^2, 7^2, 8^5` | 240 | 5 | 12 | 321 | 173 | `10000000` | 66 | **Certified $L_2^{\mathrm{swap}}(H) = 48$ over $\mathbb{Q}$** |
| `k9_minus_3k2_p3_sos` | $K_9 - (3K_2 + P_3)$ | $3K_2 + P_3$ | 31 | `6^1, 7^8` | 96 | 5 | 22 | 321 | 238 | `10000000` | 84 | **Certified $L_2^{\mathrm{swap}}(H) = 48$ over $\mathbb{Q}$** |
| `k9_minus_2p3_k2_sos` | $K_9 - (2P_3 + K_2)$ | $2P_3 + K_2$ | 31 | `6^2, 7^6, 8^1` | 16 | 4 | 12 | 349 | 921 | `100000000` | 277 | **Certified $L_2^{\mathrm{swap}}(H) = 48$ over $\mathbb{Q}$** |

> Note on $K_9 - 3P_3$ (30 edges): Because $2P_3 + K_2 \subsetneq 3P_3$ via the explicit vertex embedding `[0, 1, 2, 3, 4, 5, 6, 7]`, $K_9 - 3P_3$ is a spanning subgraph of $K_9 - (2P_3 + K_2)$, so $L_2^{\mathrm{swap}}(K_9 - 3P_3) = 48$ follows immediately by exact degree-1 edge-deletion anti-monotonicity from `k9_minus_2p3_k2_sos`.

### 3.1 Complete Resolution of All 10 One-Edge Deletions of the 3 Minimal Generators

Every single 1-edge deletion from the three minimal non-exact generators $\{K_9 - 2K_3, K_9 - (K_3 + 2K_2), K_9 - 4K_2\}$ falls into one of $10$ isomorphism classes (exhausting all $93$ labeled edge deletions). Nine attain $\lambda_{\max}(H_G) = 48$ and are unconditionally proved exact ($L_2^{\mathrm{swap}}(G) = 48$) by anti-monotonicity from $\mathcal{F}_{\min}$; the sole remaining deletion, $K_9 - (K_3\text{-bridge-}K_3)$ ($29$ edges), satisfies $\lambda_{\max}(H_G) = 43 + \sqrt{17} \le 236/5 < 48$ (certified over $\mathbb{Q}$) and is also numerically exact ($L_2^{\mathrm{swap}} = 47.123106$ to $6 \times 10^{-6}$).

| ID | Generator | Complement $\overline{G}$ | $|E(G)|$ | Certified $\lambda_{\max}$ Bound over $\mathbb{Q}$ | Covering $F \in \mathcal{F}_{\min}$ | Level-2 Status |
|---|---|---|---:|---|---|---|
| `del_2k3_bridge` | $K_9 - 2K_3$ | $K_3\text{-bridge-}K_3$ | 29 | Certified $\lambda_{\max} \le 236/5 < 48$ | $K_{1,3}$ | Proved $L_2^{\mathrm{swap}} \le 48$ over $\mathbb{Q}$; numerically exact at $43+\sqrt{17}$ |
| `del_2k3_paw` | $K_9 - 2K_3$ | $\mathrm{paw} + K_3$ | 29 | Exact $\lambda_{\max} = 48$ | $K_{1,3}$ | **Proved exact $L_2^{\mathrm{swap}} = 48$ over $\mathbb{Q}$** |
| `del_2k3_k2` | $K_9 - 2K_3$ | $2K_3 + K_2$ | 29 | Exact $\lambda_{\max} = 48$ | $2P_3 + K_2$ | **Proved exact $L_2^{\mathrm{swap}} = 48$ over $\mathbb{Q}$** |
| `del_k3_2k2_k3_to_k2` | $K_9 - (K_3 + 2K_2)$ | $(K_3\text{-edge-}K_2) + K_2$ | 30 | Exact $\lambda_{\max} = 48$ | $K_{1,3}$ | **Proved exact $L_2^{\mathrm{swap}} = 48$ over $\mathbb{Q}$** |
| `del_k3_2k2_paw` | $K_9 - (K_3 + 2K_2)$ | $\mathrm{paw} + 2K_2$ | 30 | Exact $\lambda_{\max} = 48$ | $K_{1,3}$ | **Proved exact $L_2^{\mathrm{swap}} = 48$ over $\mathbb{Q}$** |
| `del_k3_2k2_p4` | $K_9 - (K_3 + 2K_2)$ | $K_3 + P_4$ | 30 | Exact $\lambda_{\max} = 48$ | $P_4$ | **Proved exact $L_2^{\mathrm{swap}} = 48$ over $\mathbb{Q}$** |
| `del_k3_2k2_p3` | $K_9 - (K_3 + 2K_2)$ | $K_3 + P_3 + K_2$ | 30 | Exact $\lambda_{\max} = 48$ | $2P_3 + K_2$ | **Proved exact $L_2^{\mathrm{swap}} = 48$ over $\mathbb{Q}$** |
| `del_k3_2k2_3k2` | $K_9 - (K_3 + 2K_2)$ | $K_3 + 3K_2$ | 30 | Exact $\lambda_{\max} = 48$ | $3K_2 + P_3$ | **Proved exact $L_2^{\mathrm{swap}} = 48$ over $\mathbb{Q}$** |
| `del_4k2_p4` | $K_9 - 4K_2$ | $P_4 + 2K_2$ | 31 | Exact $\lambda_{\max} = 48$ | $P_4$ | **Proved exact $L_2^{\mathrm{swap}} = 48$ over $\mathbb{Q}$** |
| `del_4k2_p3` | $K_9 - 4K_2$ | $3K_2 + P_3$ | 31 | Exact $\lambda_{\max} = 48$ | $3K_2 + P_3$ | **Proved exact $L_2^{\mathrm{swap}} = 48$ over $\mathbb{Q}$** |

## 4. Part B Exploratory Numerical Screen ($n = 8$, Sparse/Regular $n = 9$, Connected $n = 10$; 36 Recorded Graphs)

As an exploratory numerical extension beyond Q21's 9-vertex classification questions, we ran Full-Aut(G) Wedderburn-reduced Clarabel Level-2 swap SDP screening across the 36 recorded graphs below spanning n = 8 (7 graphs), sparse/regular/near-complete n = 9 outside the 14-graph family (12 graphs, including all four 6-regular graphs on 9 vertices, Paley-9, 4-regular circulants, C_9, W_9, bowtie K_5 vee_1 K_5, K_9 - (K_3-bridge-K_3), and K_8 + 1e), and connected sparse/regular/near-complete n = 10 graphs (17 graphs, including Petersen, K_10 - Petersen, K_{5,5}, K_5 x K_2, K_{4,6}, K_{3,7}, K_{3,3,4}, K_10 - 5K_2, K_10 - 2C_5, K_10 - 3K_3, K_10 - e, 2K_5 + bridge, and the bridge family K_9 + k edges for k = 1..5). Theoretically L_2^{swap}(G) >= lambda_max(H_G) always holds; across all 36 recorded Clarabel numerical screens the signed solver residual L_2^{num} - lambda_max lies in [-8.09e-06, +3.72e-09] (|L_2^{num} - lambda_max| < 10^{-5}). Only the two n = 9, lambda_max = 48 rows (K_{3,3,3} and K_9 - (C_4 + C_5)) are proved exact over Q by Theorem 1; all remaining 34 rows are numerical screening evidence only (no exact degree-2 swap-SOS certificate at n = 8 or n = 10).

All entries below report exact diagonalization $\lambda_{\max}(H_G)$ on $W_{\lfloor n/2 \rfloor}$ against Full-$\mathrm{Aut}(G)$ Wedderburn-reduced Clarabel Level-2 swap SDP screening (numerical screening only; distinct from the zero-float exact rational proofs in Sections 2–3).

| Regime | Graph | $|E|$ | $\lambda_{\max}(H_G)$ (dec.) | $L_2^{\mathrm{swap}}(G)$ (Clarabel) | Gap $L_2 - \lambda_{\max}$ | Screen Outcome |
|---|---|---:|---:|---:|---:|---|
| n=8 | Cube $Q_3$ (3-reg) | 12 | `31.280357` | `31.280357` | `-6.45e-07` | Exact (numerical screen) |
| n=8 | Wagner $M_8$ (3-reg) | 12 | `29.553959` | `29.553959` | `-4.82e-07` | Exact (numerical screen) |
| n=8 | $\mathrm{Circ}(8,[1,2])$ (4-reg) | 16 | `32.513676` | `32.513676` | `-3.38e-07` | Exact (numerical screen) |
| n=8 | $K_{4,4}$ (4-reg) | 16 | `40.000000` | `40.000000` | `+3.72e-09` | Exact (numerical screen) |
| n=8 | $K_8 - C_8$ (5-reg) | 20 | `37.842019` | `37.842019` | `-7.02e-07` | Exact (numerical screen) |
| n=8 | $K_8 - 4K_2$ (6-reg) | 24 | `40.000000` | `40.000000` | `-4.74e-09` | Exact (numerical screen) |
| n=8 | Wheel $W_8$ | 14 | `28.420717` | `28.420717` | `-3.76e-07` | Exact (numerical screen) |
| n=9 (sparse/reg) | $C_9$ (2-reg) | 9 | `24.189199` | `24.189198` | `-1.33e-06` | Exact (numerical screen) |
| n=9 (sparse/reg) | Wheel $W_9$ | 16 | `32.513676` | `32.513675` | `-9.97e-07` | Exact (numerical screen) |
| n=9 (sparse/reg) | Paley-9 $= K_3 \square K_3$ (4-reg) | 18 | `33.876007` | `33.876007` | `-4.88e-07` | Exact (numerical screen) |
| n=9 (sparse/reg) | $\mathrm{Circ}(9,[1,2])$ (4-reg) | 18 | `33.835763` | `33.835762` | `-8.33e-07` | Exact (numerical screen) |
| n=9 (sparse/reg) | $\mathrm{Circ}(9,[1,3])$ (4-reg) | 18 | `38.443082` | `38.443080` | `-2.25e-06` | Exact (numerical screen) |
| n=9 (sparse/reg) | $K_5 \vee_1 K_5$ (bowtie) | 20 | `32.000000` | `32.000000` | `-8.60e-08` | Exact (numerical screen) |
| n=9 (sparse/reg) | $K_{3,3,3} = K_9 - 3K_3$ (6-reg) | 27 | `48.000000` | `47.999993` | `-7.42e-06` | Exact (proved by Thm. 1 + screen) |
| n=9 (sparse/reg) | $K_9 - C_9$ (6-reg) | 27 | `46.003313` | `46.003313` | `-2.04e-07` | Exact (numerical screen) |
| n=9 (sparse/reg) | $K_9 - (C_3 + C_6)$ (6-reg) | 27 | `46.000000` | `46.000000` | `-3.69e-07` | Exact (numerical screen) |
| n=9 (sparse/reg) | $K_9 - (C_4 + C_5)$ (6-reg) | 27 | `48.000000` | `47.999999` | `-5.99e-07` | Exact (proved by Thm. 1 + screen) |
| n=9 (sparse/reg) | $K_9 - (K_3\text{-bridge-}K_3)$ (29e) | 29 | `47.123106` | `47.123099` | `-6.22e-06` | Exact (numerical screen) |
| n=9 (sparse/reg) | $K_8 + 1$ edge (29e) | 29 | `42.000000` | `41.999998` | `-1.69e-06` | Exact (numerical screen) |
| n=10 (connected) | Petersen (3-reg) | 15 | `32.357817` | `32.357817` | `-6.83e-09` | Exact (numerical screen) |
| n=10 (connected) | $2K_5 + \text{bridge}$ | 21 | `36.000000` | `36.000000` | `-3.59e-08` | Exact (numerical screen) |
| n=10 (connected) | $K_{3,7}$ ($S = 2$) | 21 | `48.000000` | `47.999992` | `-8.09e-06` | Exact (numerical screen) |
| n=10 (connected) | $K_{4,6}$ ($S = 1$) | 24 | `56.000000` | `55.999996` | `-4.47e-06` | Exact (numerical screen) |
| n=10 (connected) | $K_{5,5}$ (5-reg) | 25 | `60.000000` | `60.000000` | `-3.70e-08` | Exact (numerical screen) |
| n=10 (connected) | $K_5 \square K_2$ (5-reg) | 25 | `46.828892` | `46.828892` | `-2.45e-07` | Exact (numerical screen) |
| n=10 (connected) | $K_{10} - \mathrm{Petersen}$ (6-reg) | 30 | `50.357817` | `50.357817` | `-6.31e-08` | Exact (numerical screen) |
| n=10 (connected) | $K_{3,3,4}$ | 33 | `60.000000` | `60.000000` | `-3.36e-07` | Exact (numerical screen) |
| n=10 (connected) | $K_{10} - 2C_5$ (7-reg) | 35 | `60.000000` | `60.000000` | `-4.92e-07` | Exact (numerical screen) |
| n=10 (connected) | $K_{10} - 3K_3$ | 36 | `60.000000` | `60.000000` | `-1.78e-08` | Exact (numerical screen) |
| n=10 (connected) | $K_9 + 1$ edge (pendant) | 37 | `52.000000` | `52.000000` | `+3.43e-09` | Exact (numerical screen; physical singlet pairing attains $\lambda_{\max}=52$) |
| n=10 (connected) | $K_9 + 2$ edges | 38 | `54.000000` | `54.000000` | `-6.58e-08` | Exact (numerical screen) |
| n=10 (connected) | $K_9 + 3$ edges | 39 | `56.000000` | `56.000000` | `-1.14e-07` | Exact (numerical screen) |
| n=10 (connected) | $K_9 + 4$ edges | 40 | `58.000000` | `58.000000` | `-7.67e-08` | Exact (numerical screen) |
| n=10 (connected) | $K_{10} - 5K_2$ (8-reg) | 40 | `60.000000` | `60.000000` | `-2.18e-08` | Exact (numerical screen) |
| n=10 (connected) | $K_9 + 5$ edges | 41 | `60.000000` | `60.000000` | `-4.68e-07` | Exact (numerical screen) |
| n=10 (connected) | $K_{10} - e$ | 44 | `60.000000` | `60.000000` | `-8.44e-08` | Exact (numerical screen) |

### Key Structural Findings from the Frontier Sweep

- Exploratory n = 8 numerical screen (7 recorded graphs): Cube Q_3, Wagner M_8, Circ(8,[1,2]), K_{4,4}, K_8 - C_8, K_8 - 4K_2, and Wheel W_8 all exhibit numerical residuals in [-7.02e-07, +3.72e-09], consistent with Bene Watts et al. (2024) Proposition 4.14 (numerical screening only).
- Exploratory n = 9 screen outside the 14-graph family (12 recorded graphs): Two rows with lambda_max = 48 (K_{3,3,3} and K_9 - (C_4 + C_5)) are proved exact over Q by Theorem 1; the remaining 10 recorded sparse/regular/lambda_max < 48 graphs -- including K_9 - C_9, K_9 - (C_3 + C_6), Paley-9 = K_3 x K_3, Circ(9,[1,2]), Circ(9,[1,3]), C_9, Wheel W_9, bowtie K_5 vee_1 K_5, K_8 + 1e, and K_9 - (K_3-bridge-K_3) (lambda_max = 43 + sqrt(17) < 48) -- all show numerical residuals in [-6.22e-06, -8.60e-08] (numerical screening only).
- Exploratory n = 10 connected screen (17 recorded graphs): While disconnected K_9 + K_1 inherits K_9's +3/2 Level-2 gap (L_2 = 99/2 > 48), attaching a single pendant edge (K_9 + 1e, 37 edges) allows a singlet on the pendant edge tensored with an S = 0 state on the remaining 8 vertices to attain the physical upper bound lambda_max = 52; Clarabel screening across all 17 recorded connected n = 10 graphs (including Petersen, K_10 - Petersen, K_10 - 2C_5, K_10 - 5K_2, K_5 x K_2, K_{5,5}, K_{4,6}, K_{3,7}, K_{3,3,4}, K_9 + 1..5 edges, K_10 - e, and 2K_5 + bridge) yields numerical residuals in [-8.09e-06, +3.43e-09] (numerical screening only; no exact degree-2 SOS proof at n = 10).

## 5. Reproducibility & Verification Commands

All Phase 2 verification is **100% offline, solver-free, pure Python stdlib** (`fractions.Fraction` + exact integer permutation composition in $\mathbb{Q}[S_9]$ + exact pivoted rational $\mathrm{LDL}^T$), with zero floating-point operations and zero `assert` statements in all non-test Python files (enforced under both `python` and `python -O -W error`):

```bash
uv run --python 3.12 python -O -W error scripts/generate_qmaxcut_swap_l2_phase2.py --replay
uv run --python 3.12 python -O -W error scripts/render_qmaxcut_swap_l2_phase2_note.py --check
uv run --python 3.12 pytest -v -W error tests/test_qmaxcut_swap_l2_phase2.py
```

## 6. Prior-Art Pin Summary

Observed UTC: `2026-12-07T17:34:00Z` (see `data/qmaxcut_swap_l2_phase2/prior_art_pin.json`).

- **Adam Bene Watts, Anirban Chowdhury, Aidan Epperly, J. William Helton, Igor Klep**, *Relaxations and Exact Solutions to Quantum Max Cut via the Algebraic Structure of Swap Operators* (Quantum 8, 1352 (2024), `10.22331/q-2024-05-22-1352`, 2024-05-22): Introduces the swap-operator algebra A_n = C[S_n]/I_n and its ncSoS hierarchy; reports numerical exactness of L_2^{swap}(G) for all unweighted graphs with n <= 8 (Proposition 4.14) and asks for the smallest non-exact graph.
- **Zixuan He**, *Exact linear-degree obstruction for odd complete-graph Pauli sum of squares* (Zenodo v1.0, `10.5281/zenodo.24699474`, 2026-12-01): Proves the odd complete-graph Pauli SoS obstruction on K_{2k+1} (n >= 3), giving L_2^{swap}(K_9) >= 99/2 (exact gap 3/8 in singlet-projector units = 3/2 in Bene Watts et al. units). Explicitly limited to odd complete graphs K_{2k+1}.
- **Omar**, *Exact Rational Level-2 Swap-Hierarchy Non-Exactness on Non-Complete 9-Vertex Graphs (Q21)* (GitHub, `omar7550/qmaxcut-swap-level2-sparse`, 2026-12-04): Certifies 8 non-complete 9-vertex graphs down to 30 edges (K_9 - 2K_3) via exact rational LDL^T moment matrices, proving via spanning-supergraph monotonicity that all 13 non-complete graphs whose complements are nonempty subgraphs of {2K_3, K_3 + 2K_2, 4K_2} have lambda_max(H_G) = 48 < L_2^{swap}(G) and e_min(9; lambda_max = 48) <= 30. Explicitly leaves open completeness of the 13-graph family, exact equality e_min = 30, global inclusion-minimality, and exact degree-2 swap-SOS upper certificates on the boundary complements and 29-edge deletions.
- **Jun Takahashi, Chaithanya Rayudu, Cunlu Zhou, Robbie King, Kevin Thompson, Ojas Parekh**, *An SU(2)-symmetric Semidefinite Programming Hierarchy for Quantum Max Cut* (arXiv, `2307.15688v3`, 2023-07-28): SU(2)-symmetric SDP hierarchy for Quantum Max Cut; does not establish exact n=9 swap-level-2 classification or degree-2 swap-SOS certificates.
- **Igor Klep, Tea Strekelj, Jurij Volcic**, *Quantum Max d-Cut via qudit swap operators* (Quantum 10, 2203 (2026), `10.22331/q-2026-09-03-2203`, 2026-09-03): Extends the swap-operator algebra and hierarchy to qudits (local dimension d); exact solutions for complete bipartite graphs.
- **Tea Strekelj**, *Quantum Max Cut for complete tripartite graphs* (arXiv, `2512.03740v1`, 2025-12-03): Exact QMC maximum eigenvalues for complete tripartite graphs for local dimensions d <= 3.
