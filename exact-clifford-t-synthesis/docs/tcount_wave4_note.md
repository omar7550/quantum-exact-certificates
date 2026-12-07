# Exact Clifford+$T$ Synthesis (Wave 4): Medium-Field $\mathrm{GF}(2^m)$ Improvements, Universal All-$n$ Cycle & Nilpotent Lower-Bound Theorems, Complete 16-Class 4D $\mathbb{F}_2$-Algebra Classification, and ATQ Frontier Audit

## 1. Scope, Prior-Art Pin, and Executive Summary

All results below hold strictly within the Hadamard-free Clifford+$T$ phase-polynomial signature-tensor model (zero ancillas, zero measurement gadgets, zero floating-point arithmetic), verified by two independent exact oracles: (1) exact $\mathbb{F}_2$ symmetric $3$-tensor contraction checking distinct nonzero columns before canonicalization and every triple $0 \le a \le b \le c < n$ via both bit-packed Python integer verification and standalone strict-UBSan C11 (`scripts/tcount_wave4_verify.c`), and (2) independent exact $\mathbb{Z}/8\mathbb{Z}$ Clifford-corrected phase-polynomial verification (exhaustive over all $2^n$ basis states for small $n$, $10{,}000$ deterministic seeded trials for large $n$, plus exact $\mathbb{Z}[1/\sqrt{2}, i]$ `DyadicCyclotomic` checks for $n \le 7$). All linear-programming lower bounds are certified by pure-integer, zero-float Farkas dual vectors stored on disk and re-verified directly under `--verify-only`, while boundary LP feasibility claims are certified by explicit exact rational (`Fraction`) primal feasible vectors.

All novelty and comparator claims are scoped strictly to the pinned prior-art corpus dated `2026-12-04` in `data/tcount_wave4/prior_art_pin.json`, covering AlphaTensor-Quantum (`arXiv:2402.14396`), FastTODD/TOHPE (`arXiv:2407.08695v2`), Polytof (`arXiv:2602.15285`), VarTODD+GigaEvo valid `K`-column (`arXiv:2603.29894v2`, excluding the corrupted `V`-column prior to commit `ad7df686`), Mazumder (`arXiv:2610.01024v3`), Wang (`arXiv:2612.03497v1`, Dec. 2, 2026), and internal Waves 1–3.

Wave 4 establishes four verified results:
1. **Four Strict Same-Tensor Medium-Field $\mathrm{GF}(2^m)$ Improvements (Section 2):** Full-signature multi-level bounded heuristic C11 search (`scripts/tcount_wave4_opt.c`, combining active-nullspace TODD, bounded weight-16 $4$-flat + Kasami–Tokura weight-24 $2$-plane triple matching, and deadline-bounded sub-tensor LNS) strictly improves Wave 1 on the exact same signature tensors (zero ancillas, identical irreducible polynomial and bit ordering) and beats all comparators in the pinned `2026-12-04` corpus across all four medium binary fields untouched by Wave 3: **`GF(2^{12})` $191 \to 189$**, **`GF(2^{14})` $233 \to 231$**, **`GF(2^{15})` $253 \to 251$**, and **`GF(2^{16})` $267 \to 265$** ($-155$ vs. $7\mu_2 = 420$ constructive bilinear upper-bound multiplier, $-160$ vs. Vandaele's published circuit count $425$). Small-field baselines `GF(2^4..10)` are verified at `39, 59, 77, 101, 113, 139, 157`.
2. **Two Universal All-Parameter Exact Optimality Theorems + Exhaustive $T^*(C_{11}) = 27$ (Section 3):**
   - **Universal Theorem 1:** Pure-algebraic proof that **$T^*(C_n) \ge 2n + 3$ for ALL $n \ge 6$** via the Support-Shortening Lemma, dual direct-sum centralizer indecomposability, and exact aggregate weight contradiction $6n \le 3t + 2(N - t) \le 5n + 4$ ($t \le n$).
   - **Theorem 1B (Exhaustive $C_{11}$):** Dihedral $D_{11}$-broken exact exhaustive search via `scripts/tcount_exhaust.c` proves exact **$T^*(C_{11}) = 27$** (`17,282,418` nodes, `0` solutions at $R = 25$, `positive_replay = 2` at $R = 27$), extending exact $T^*(C_n) = 2n + 5$ to **$n \in \{6, 7, 8, 9, 10, 11\}$**.
   - **Universal Theorem 2:** Pure-algebraic proof that **$T^*(\mathbb{F}_2[t]/(t^d)) \ge 6d + 3$ for ALL $d \ge 2$** via the Support-Shortening Lemma, dual cross-term elimination on $Z(a_{d-1})/\langle a_{d-1} \rangle$, the determinant-$1$ shear $\tau(a, b, c) = (a, a+b, c)$, and disjoint weight-$4$ sum contradiction ($8 \notin \{4, 6d-2\}$). **Immediate zero-search Corollary:** exact **$T^*(\mathbb{F}_2[\varepsilon]/(\varepsilon^2)) = 15$**.
3. **Complete 16-Class Classification of Commutative Unital 4D $\mathbb{F}_2$-Algebras & 41 Pure-Integer Farkas SO-LP Certificates (Section 4):** Complete verified classification of all **`16` isomorphism classes** of $4$-dimensional commutative unital $\mathbb{F}_2$-algebras (`8` monogenic classes partitioning all $16$ monic degree-$4$ polynomials + `8` non-monogenic classes: $4$ direct products and $4$ local; `13` Frobenius, `3` non-Frobenius; all $n = n_{\mathrm{eff}} = 12$, isotropy floor $25$), programmatically verified pairwise non-isomorphic via exact intrinsic invariants. Establishes exact **$T^*(\mathbb{F}_2^4) = 25$**, proves lower bounds strictly above isotropy ($\ge 27$ or $\ge 29$) on **11 of 16 classes**, provides dual-oracle + C11-UBSan verified exact witnesses for all 16 classes, and explicitly verifies the compensated Frobenius $\mathrm{SL}_3(\mathbb{F}_{16}) \rtimes \mathrm{Gal}(\mathbb{F}_{16}/\mathbb{F}_2)$ symmetry of order `17,108,582,400` on all `364` symmetric entries.
4. **Honest AlphaTensor-Quantum 31-Open-Benchmark Audit & Exact Rational $2^{24}-1$ Boundary (Section 5):** Audits all `48` benchmarks in `benchmarks_no_gadgets.npz` (`17` optimal at isotropy, `31` open). Reports ONLY counts backed by verified exact factor arrays on this branch: **`22/31`** match best pinned prior art (`21` exact ATQ archive ties + `1` carried Wave 3 `95`-factor witness for `hamming_15_high_block8` stored and verified on this branch), while the remaining **`9`** rows where external literature (FastTODD / Wang) reports lower counts without committed branch witnesses are reported strictly at their verified ATQ archive baselines with prior-art metadata separated (`0` strict new Wave 4 ATQ records). Complete $2^{24}-1$ slice-rank censuses and **exact rational (`Fraction`) primal feasible vectors** prove the $N = 50, k = 25$ Delsarte SO-LP is feasible on both `hwb_6` and `mod_red_21` (`LB = 49 < 51`).

---

## 2. Medium-Field $\mathrm{GF}(2^m)$ Improvements ($m \in \{12, 14, 15, 16\}$) and Small-Field Baselines

Wave 1 lifted small-field witnesses over $\mathbb{P}^1_K$ using pure-cubic place merging (`merge_pure_cubic_places`), which merges places one shift vector at a time without exploring cross-place nullspace or Reed–Muller flat cancellations. Running our deadline-enforced multi-level bounded heuristic C11 portfolio optimizer (`scripts/tcount_wave4_opt.c`, combining popcount-sorted active-nullspace TODD, bounded heuristic weight-16 $4$-flat + Kasami–Tokura weight-24 $2$-plane triple matching capped at $36$ pairs per repeated difference group and top $20$ coset buckets for weight-24 while skipping weight-24 once a weight-16 improvement is found, deadline-bounded destructive sub-tensor LNS, and a fast RM-chain + tabu ring) on the full $n = 3m$ signature tensor yields cross-place cancellations cutting $-2$ $T$-gates across all four medium binary fields $m \in \{12, 14, 15, 16\}$.

**Comparator Notes (Pinned `2026-12-04` Corpus):** All four Wave 1 comparisons are **exact same-tensor comparisons** (zero ancillas, identical irreducible polynomial and bit ordering). The `7\mu_2` column reports **seven times the specific constructive bilinear multiplication counts/upper bounds** ($7\mu_2(m)$), not same-tensor Waring witnesses; Vandaele's `425` at $m = 16$ is a **published circuit-level $T$-count comparator** (not a same-tensor witness).

| Field | Qubits ($3m$) | Polynomial | Iso LB | Constructive $7\mu_2$ UB (Pub. Circuit) | Wave 1 (Same-Tensor) | **Wave 4 $T$** | $\Delta$ vs. W1 | $\Delta$ vs. $7\mu_2$ | C-UBSan Triples | O2 Trials | Witness SHA-256 (12) |
|---|---:|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| $\mathrm{GF}(2^{12})$ | 36 | $t^{12} + t^3 + 1$ | 73 | 294 | 191 | **189** | **-2** | **-105** | 8,436 | 10,000 | `cecaaf2d4479` |
| $\mathrm{GF}(2^{14})$ | 42 | $t^{14} + t^5 + t^3 + t + 1$ | 85 | 357 | 233 | **231** | **-2** | **-126** | 13,244 | 10,000 | `c7e31fb9b575` |
| $\mathrm{GF}(2^{15})$ | 45 | $t^{15} + t + 1$ | 91 | 378 | 253 | **251** | **-2** | **-127** | 16,215 | 10,000 | `2e16f2b5cb67` |
| $\mathrm{GF}(2^{16})$ | 48 | $t^{16} + t^5 + t^3 + t + 1$ | 97 | 420 (Vandaele circuit 425) | 267 | **265** | **-2** | **-155** | 19,600 | 10,000 | `bdfc057a34bf` |

All `4` witnesses are stored in full inside `data/tcount_wave4/gf2m_records.json` and pass both standalone strict-UBSan C11 exact `GF(2)` $3$-tensor verification (`scripts/tcount_wave4_verify.c`, SHA-256 `8cc7802fc7ff`) and independent $10{,}000$-trial $\mathbb{Z}/8\mathbb{Z}$ phase-polynomial verification.

### Small-Field $\mathrm{GF}(2^m)$ Baseline Verification ($m \in \{4..10\}$)

Bounded heuristic C11 LNS + $4$-flat/Kasami–Tokura searches on $m \in \{4..10\}$ matched (without strictly improving) the pinned corpus baselines:

| Field | Qubits ($3m$) | Pinned Best / Verified $T$ | Status | Witness SHA-256 (12) |
|---|---:|---:|---|---|
| $\mathrm{GF}(2^{4})$ | 12 | 39 | `parity_verified` | `d9a1927f8555` |
| $\mathrm{GF}(2^{5})$ | 15 | 59 | `parity_verified` | `f132004c30ab` |
| $\mathrm{GF}(2^{6})$ | 18 | 77 | `parity_verified` | `55e4607eae83` |
| $\mathrm{GF}(2^{7})$ | 21 | 101 | `parity_verified` | `2c977cff9e35` |
| $\mathrm{GF}(2^{8})$ | 24 | 113 | `parity_verified` | `6ad4e87d8ded` |
| $\mathrm{GF}(2^{9})$ | 27 | 139 | `parity_verified` | `26eeff3ae208` |
| $\mathrm{GF}(2^{10})$ | 30 | 157 | `parity_verified` | `5d27f75a0e11` |

---

## 3. Universal Exact Optimality Theorems

### 3.0 Preliminaries & Support-Shortening Lemma

Let $S$ be a nondegenerate ($\mathrm{rad}(S) = 0$) pure-cubic symmetric $3$-tensor over $\mathbb{F}_2^n$ ($S(x, x, y) = 0$), with isotropy lower bound $2n + 1$. Given a factor list $U$ of size $R$ (distinct nonzero vectors in $\mathbb{F}_2^n$ forming matrix $A \in \mathbb{F}_2^{n \times R}$), form the augmented code $E = \mathrm{rowspan}\begin{pmatrix} 1 & \mathbf{1}^T \\ \mathbf{0} & A \end{pmatrix} \subseteq \mathbb{F}_2^N$ of length $N = R + 1$. Because $S$ is pure-cubic, the first and second moments of $A$ vanish, so $E$ is self-orthogonal ($E \subseteq E^\perp$) and the triple product descends through $\langle \mathbf{1} \rangle$. Injectivity of the unaugmented message map $x \mapsto x^T A$ follows directly from $\mathrm{rad}(S) = 0$ (for $C_n$, each coordinate slice is detected on its unique distance-$2$ endpoint pair; for $\mathbb{F}_2[t]/(t^d)$, pairing any register with a unit in another register reduces to the nondegenerate top-coefficient pairing), so $\dim E = n + 1$.

**Even-Length Reduction:** If $|U| = R$ is even, translating every factor by any $z \in U$ leaves the third tensor unchanged (since the first two moments and $|U| \bmod 2$ vanish); dropping the resulting zero factor $z + z = 0$ yields an odd-size decomposition of size $R - 1$. Hence ruling out odd $R = 2n + 1$ proves $T^*(S) \ge 2n + 3$. At $R = 2n + 1$, we have $N = 2n + 2$ and $\dim E = n + 1 = N/2$, so $E = E^\perp$ is **self-dual**.

**Support-Shortening Lemma.** *Let $E = E^\perp$ be self-dual of length $N = 2n + 2$ and dimension $n + 1$ realizing $S$. For a nonzero message $x$ with slice rank $r = \mathrm{rk}\,S(x, \cdot, \cdot)$, choose a representative codeword $c_x \in \{c, c + \mathbf{1}\}$ with support $I = \mathrm{supp}(c_x)$, complement $J = [N] \setminus I$, and $|I| \le n + 1$. Let $E_I = \{u \in E : \mathrm{supp}(u) \subseteq I\}$ and $E_J = \{u \in E : \mathrm{supp}(u) \subseteq J\}$ be the shortenings on $I$ and $J$, and let $K = \langle \mathbf{1}, Z(x) \rangle \subseteq E$ be the slice radical. Then:*
1. *$r = |I| - 2\dim E_I = |J| - 2\dim E_J$, and $K = E_I \oplus E_J$.*
2. *Quotienting by $\langle \mathbf{1}_I, \mathbf{1}_J \rangle = \langle c_x, c_x + \mathbf{1} \rangle$ gives an orthogonal direct-sum split $W = Z(x)/\langle x \rangle = W_I \oplus W_J$ with respect to every alternating slice form $M_k = S(\cdot, \cdot, e_k)|_W$, with $\dim W_I = \dim E_I - 1$ and $\dim W_J = \dim E_J - 1$.*
3. *If $W$ is orthogonally indecomposable and $2n - r > n + 1$ (equivalently $n > r + 1$), then $\dim E_I = 1$, $|I| = r + 2$, the low-weight representative $c_x$ of weight $r + 2$ is unique, and every $w \in K$ restricts to a constant ($\{0, \mathbf{1}_I\}$) on $I$.*

*Proof.* Because $E \subseteq E^\perp$, the restricted dot products on $I$ and $J$ sum to the zero dot product on $E$, and both represent the alternating slice form $S(x, \cdot, \cdot)$ of rank $r$. By self-duality $E = E^\perp$, the orthogonal complement of $\mathrm{proj}_I(E)$ in $\mathbb{F}_2^{|I|}$ is $E_I$, and self-orthogonality gives $E_I \subseteq \mathrm{proj}_I(E)$ with $\dim \mathrm{proj}_I(E) = |I| - \dim E_I$. Since the radical of the dot product on $\mathrm{proj}_I(E)$ is $\mathrm{proj}_I(E) \cap (\mathrm{proj}_I(E))^\perp = E_I$, its rank is $r = \dim \mathrm{proj}_I(E) - \dim E_I = |I| - 2\dim E_I$, and identically $r = |J| - 2\dim E_J$. For any $u \in E_I$ and $v \in E$, $S(x, u, v) = (u|_I) \cdot (v|_I) = u \cdot v = 0$, so $E_I \subseteq K$ (and similarly $E_J \subseteq K$). Since $E_I \cap E_J = \{0\}$ and $\dim E_I + \dim E_J = (|I| + |J| - 2r)/2 = (2n + 2 - 2r)/2 = n + 1 - r = \dim K$, we obtain $K = E_I \oplus E_J$. For $u \in E_I$, $v \in E_J$, and any $w \in E$, $\mathrm{supp}(u) \cap \mathrm{supp}(v) = \emptyset$ gives $S(u, v, w) = 0$; quotienting by $\langle \mathbf{1}_I, \mathbf{1}_J \rangle$ therefore yields an orthogonal decomposition $W = W_I \oplus W_J$ for every $M_k|_W$. If $W$ is indecomposable, then either $W_I = 0$ or $W_J = 0$. If $W_J = 0$, then $\dim E_J = 1$ and $\dim E_I = \dim K - 1 = n - r$, which forces $|I| = r + 2(n - r) = 2n - r > n + 1$, contradicting $|I| \le n + 1$. Thus $W_I = 0$, forcing $\dim E_I = 1$ (so $E_I = \{0, c_x\}$), $|I| = r + 2 < n + 1$ (uniqueness of $c_x$), and $K = \langle c_x \rangle \oplus E_J$, meaning every $w \in K$ restricts to $0$ or $\mathbf{1}_I$ on $I$. $\square$

### 3.1 Universal Theorem 1: $T^*(C_n) \ge 2n + 3$ for ALL $n \ge 6$

**Theorem 1.** *For every n >= 6, T*(C_n) >= 2n + 3 (ruling out the isotropy floor 2n + 1 universally via the Support-Shortening Lemma, dual direct-sum centralizer indecomposability, and exact aggregate weight contradiction 6n <= 3t + 2(N - t) <= 5n + 4 for t <= n).*

**Proof.** Suppose for contradiction that $C_n = \sum_{i=0}^{n-1} x_i x_{i+1} x_{i+2} \pmod n$ ($n \ge 6$) admits a decomposition of size $R = 2n + 1$, yielding a self-dual code $E = E^\perp$ of length $N = 2n + 2$ and dimension $n + 1$.

1. **Rank-4 Slice & Dual Direct-Sum Indecomposability:** For each basis vector $e_i$ ($i \in \mathbb{Z}/n\mathbb{Z}$), the slice $S(e_i, \cdot, \cdot) = e_{i-2}^* \wedge e_{i-1}^* + e_{i-1}^* \wedge e_{i+1}^* + e_{i+1}^* \wedge e_{i+2}^*$ is a $4$-vertex path whose adjacency matrix over $\mathbb{F}_2$ is nonsingular; all four indices are distinct for $n \ge 6$, so $r = 4$. By cyclic symmetry take $i = 0$; its centralizer is $Z(e_0) = \langle e_0, e_3, \dots, e_{n-3} \rangle$ and $W = Z(e_0)/\langle e_0 \rangle = \langle e_3, \dots, e_{n-3} \rangle$ ($\dim W = n - 5 \ge 1$). Suppose $W = W_1 \oplus W_2$ is an orthogonal decomposition for all $M_k|_W \in \Lambda^2 W^*$, giving dual direct sum $W^* = W_1^* \oplus W_2^*$ in which every $M_k|_W$ has zero cross-component in $W_1^* \wedge W_2^*$. Note that any nonzero decomposable rank-$2$ alternating bivector $\alpha \wedge \beta \in \Lambda^2(W_1^* \oplus W_2^*)$ with zero cross-component must lie entirely in $\Lambda^2 W_1^*$ or $\Lambda^2 W_2^*$, placing its $2$-dimensional support $\langle \alpha, \beta \rangle$ inside a single dual summand.
   - For $n = 6$, $\dim W = 1$, which is trivially indecomposable.
   - For $n \ge 7$, $M_2|_W = e_3^* \wedge e_4^*$ is rank-$2$, placing $e_3^*, e_4^*$ in one dual summand, say $W_1^*$. Inductively for $k = 3, \dots, n - 5$, removing all edges of $M_k|_W$ whose endpoints both lie in the already-established set $\{e_3^*, \dots, e_{k+1}^*\} \subseteq W_1^*$ leaves a single residual rank-$2$ edge $e_{k+1}^* \wedge e_{k+2}^*$ (still having zero cross-component because the removed terms lie in $\Lambda^2 W_1^*$). Since $e_{k+1}^* \in W_1^*$ is nonzero, the shared direction places $e_{k+2}^* \in W_1^*$.
   Thus $W^* = W_1^*$, proving $W$ is orthogonally indecomposable.
2. **Exact Weight-6 Forcing & Disjointness:** Since $r = 4$ and $2n - 4 > n + 1$ for every $n \ge 6$, the Support-Shortening Lemma yields a unique representative $c_i \in \{c_{e_i}, c_{e_i} + \mathbf{1}\}$ of **exact weight $6$** with support $I_i = \mathrm{supp}(c_i)$. For any $|j - i| \ge 3 \pmod n$, $e_j \in Z(e_i)$ implies $c_j|_{I_i} \in \{0, \mathbf{1}_{I_i}\}$; since $\mathrm{wt}(c_j) = 6 = |I_i|$ and $c_j \ne c_i$, we must have **$I_i \cap I_j = \emptyset$**.
3. **Exact Aggregate Weight Contradiction:** Form the $n \times N$ binary matrix $M$ with rows $c_0, \dots, c_{n-1}$ (total number of ones $= 6n$). Its columns are pairwise distinct because complementing a subset of rows translates all columns by a common vector, preserving distinctness from the distinct columns of $G$. Every column support $S \subseteq \mathbb{Z}/n\mathbb{Z}$ has pairwise cyclic distance $\le 2$, so $|S| \le 3$ (no $4$-subset of $\mathbb{Z}/n\mathbb{Z}$ has pairwise cyclic distance $\le 2$ for $n \ge 6$). Every weight-$3$ column support is either one of the $n$ consecutive triples $\{i, i+1, i+2\}$ or (only when $n = 6$) one of the two gaps-$(2,2,2)$ triples $\{0, 2, 4\}, \{1, 3, 5\}$. At $n = 6$, both exceptional triples have zero tensor entry ($S(e_0, e_2, e_4) = S(e_1, e_3, e_5) = 0$); because columns are distinct and no weight-$\ge 4$ columns exist, each exceptional triple occurs $0$ times. Hence the exact number $t$ of weight-$3$ columns satisfies **$t \le n$**, while the remaining $N - t$ columns each have weight $\le 2$. Summing column weights yields:
   $$6n \le 3t + 2(N - t) = 2N + t = 4n + 4 + t \le 5n + 4,$$
   forcing $n \le 4$ — **contradiction for ALL $n \ge 6$**. $\square$

Machine verification (`verify_cycle_self_dual_obstruction`) confirmed the dual-sum induction forms, $\dim \mathcal{A}(W)$, and aggregate weight contradiction across all **`n = 6..20`**, and the closed-form $2n + 5$ upper-bound construction (`cycle_family_factors`) passed dual-oracle verification across **`n = 5..30`** (with exact `DyadicCyclotomic` checks on $n = 5, 6, 7$).

### 3.2 Theorem 1B: Exhaustive Exact Optimality $T^*(C_n) = 2n + 5$ Extended to $n = 6..11$

Using our separate dihedral $D_n$-symmetry-broken exact exhaustive solver (`scripts/tcount_exhaust.c`, order-$2n$ stabilizer chain `[(1, n, 2n), (2, 2, 2)]`, `half_first = 1`), we extend Wave 3's exhaustive exact optimality ($n = 6..10$) to **$n = 11$ ($T^*(C_{11}) = 27$)**, confirming `0` solutions at $R = 2n + 3$ and `positive_replay = 2` at $R = 2n + 5$ across every $n \in \{6, 7, 8, 9, 10, 11\}$:

| $n$ | Isotropy LB | Thm 1 Universal LB | Exhausted $R$ (`sol = 0`) | **Exact $T^*(C_n)$** | Symmetry Chain | Exhaust Nodes | Time (ms) | Replay at $T^*$ | Witness SHA-256 (12) |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| 6 | 13 | 15 | 15 | **17** | `D_6 (order 12, half_first=1)` | 52 | 51 | 2 | `4c329918822b` |
| 7 | 15 | 17 | 17 | **19** | `D_7 (order 14, half_first=1)` | 136 | 52 | 2 | `226c63e4aae4` |
| 8 | 17 | 19 | 19 | **21** | `D_8 (order 16, half_first=1)` | 2,076 | 52 | 2 | `661f065a3bb1` |
| 9 | 19 | 21 | 21 | **23** | `D_9 (order 18, half_first=1)` | 16,118 | 53 | 2 | `f28e13214312` |
| 10 | 21 | 23 | 23 | **25** | `D_10 (order 20, half_first=1)` | 398,318 | 202 | 2 | `308cb5949cb0` |
| 11 | 23 | 25 | 25 | **27** | `D_11 (order 22, half_first=1)` | 17,282,418 | 7,521 | 2 | `daac85e4eafc` |

### 3.3 Universal Theorem 2: $T^*(\mathbb{F}_2[t]/(t^d)) \ge 6d + 3$ for ALL $d \ge 2$ & Exact $T^*(\mathbb{F}_2[\varepsilon]/(\varepsilon^2)) = 15$

**Theorem 2.** *For every d >= 2, T*(F_2[t]/(t^d)) >= 6d + 3 via the Support-Shortening Lemma, dual cross-term elimination on Z(a_{d-1})/<a_{d-1}>, the determinant-1 shear tau(a,b,c)=(a,a+b,c), and disjoint weight-4 sum contradiction 8 not in {4, 6d-2}.*

**Proof.** Let $S_d$ be the $n = 3d$-qubit multiplication signature tensor of $\mathbb{F}_2[t]/(t^d)$ in basis $(a_0, \dots, a_{d-1}, b_0, \dots, b_{d-1}, c_0, \dots, c_{d-1})$ with triples $\{(a_i, b_j, c_k) : i + j + k = d - 1\}$ (isotropy floor $6d + 1$). Suppose for contradiction that $S_d$ admits a decomposition of size $R = 6d + 1$, giving a self-dual code $E = E^\perp$ of length $N = 6d + 2$ and dimension $k = 3d + 1 = N/2$.

1. **Rank-2 Top-Degree Centralizer Indecomposability (Dual Cross-Term Elimination):** At $a_{d-1}$, the slice is $S_d(a_{d-1}, \cdot, \cdot) = b_0^* \wedge c_0^*$ of rank $r = 2$, and the centralizer quotient is $W = Z(a_{d-1})/\langle a_{d-1} \rangle = \langle a_0, \dots, a_{d-2};\, b_1, \dots, b_{d-1};\, c_1, \dots, c_{d-1} \rangle$ ($\dim W = 3d - 3$). Suppose $W = W_1 \oplus W_2$ is an orthogonal decomposition, giving dual direct sum $W^* = W_1^* \oplus W_2^*$ in which every $M_v|_W \in \Lambda^2 W^*$ has zero cross-component in $W_1^* \wedge W_2^*$.
   - **Base ($s = 1$):** The slices $M_{c_{d-2}}|_W = a_0^* \wedge b_1^*$ and $M_{b_{d-2}}|_W = a_0^* \wedge c_1^*$ are nonzero rank-$2$ decomposable bivectors sharing $a_0^*$; hence $a_0^*, b_1^*, c_1^*$ all lie in one dual summand, say $W_1^*$. (At $d = 2$, $W^* = \langle a_0^*, b_1^*, c_1^* \rangle = W_1^*$ completes the proof.)
   - **Induction ($2 \le s \le d - 1$):** Assume $a_0^*, \dots, a_{s-2}^*, b_1^*, \dots, b_{s-1}^*, c_1^*, \dots, c_{s-1}^* \in W_1^*$. In $M_{c_{d-1-s}}|_W = \sum_{i+j=s,\, i \le d-2,\, j \ge 1} a_i^* \wedge b_j^*$, every term with $1 \le i \le s - 2$ has both factors already in $W_1^*$. Removing these $\Lambda^2 W_1^*$-terms leaves the exact residual bivector $\omega_s = a_0^* \wedge b_s^* + a_{s-1}^* \wedge b_1^*$, which must still have zero cross-component in $W_1^* \wedge W_2^*$. Writing $b_s^* = u_1 + u_2$ and $a_{s-1}^* = v_1 + v_2$ ($u_i, v_i \in W_i^*$), the $W_1^* \wedge W_2^*$-component of $\omega_s$ is $a_0^* \wedge u_2 + b_1^* \wedge v_2 = 0$. Because $a_0^*, b_1^*$ are linearly independent in $W_1^*$, this forces $u_2 = 0$ and $v_2 = 0$, i.e., $b_s^*, a_{s-1}^* \in W_1^*$. Symmetrically, the residual $a_0^* \wedge c_s^* + a_{s-1}^* \wedge c_1^*$ of $M_{b_{d-1-s}}|_W$ places $c_s^* \in W_1^*$.
   Hence $W^* = W_1^*$, proving $W$ is orthogonally indecomposable.
2. **Exact Weight-4 Forcing & Determinant-1 Shear $\tau$:** Since $r = 2$ and $2n - r = 6d - 2 > 3d + 1 = n + 1$ for all $d \ge 2$, the Support-Shortening Lemma gives unique weight-$4$ representatives $c_a$ for $a_{d-1}$ and (by $a \leftrightarrow b$ symmetry) $c_b$ for $b_{d-1}$, with supports $I_a, I_b$ of size $4$. Viewed as an alternating trilinear form on $(a, b, c) \in (\mathbb{F}_2[t]/(t^d))^3$, $S_d$ is the top-coefficient functional on the determinant of three vectors over $\mathbb{F}_2[t]/(t^d)$. The determinant-$1$ shear $\tau(a, b, c) = (a, a + b, c)$ preserves $S_d$ identically and maps $a_{d-1} \mapsto a_{d-1} + b_{d-1}$; therefore $a_{d-1} + b_{d-1}$ also has folded weight $4$, forcing **$\mathrm{wt}(c_a + c_b) \in \{4, N - 4\} = \{4, 6d - 2\}$**.
3. **Disjoint Weight-4 Sum Contradiction:** Because $2(d - 1) > d - 1$ for all $d \ge 2$, $a_{d-1}$ and $b_{d-1}$ centralize each other ($S_d(a_{d-1}, b_{d-1}, \cdot) = 0$). By the Support-Shortening Lemma, $c_b|_{I_a} \in \{0, \mathbf{1}_{I_a}\}$; since $\mathrm{wt}(c_b) = 4 = |I_a|$ and $c_b \ne c_a$, we must have $I_a \cap I_b = \emptyset$, so $\mathrm{wt}(c_a + c_b) = 4 + 4 = \mathbf{8}$. For every $d \ge 2$, $6d - 2 \ge 10 > 8$, so **$8 \notin \{4, 6d - 2\}$** — contradiction! Hence $T^*(\mathbb{F}_2[t]/(t^d)) \ge 6d + 3$ for **all $d \ge 2$**. $\square$

**Corollary (Zero-Search Exact Optimality at $d = 2$).** For the dual-numbers algebra $\mathbb{F}_2[\varepsilon]/(\varepsilon^2)$ ($n = 6$ qubits, isotropy floor $13$), Theorem 2 gives $T^*(\mathbb{F}_2[\varepsilon]/(\varepsilon^2)) \ge 15$ with zero search, and our explicit analytical $15$-factor witness (`factors_sha256 = 9dc78283beba`) achieves $T = 15$, proving exact **$T^*(\mathbb{F}_2[\varepsilon]/(\varepsilon^2)) = 15$** (verified over all `64` basis states, `DyadicCyclotomic` unitary check = `True`, and `56` C-UBSan triples). Theorem 2 checks were further verified computationally for **`d = 2..10`**.

---

## 4. Complete 16-Class Classification of Commutative Unital 4D $\mathbb{F}_2$-Algebras ($n = 12$) & Pure-Integer Farkas SO-LP Certificates

Every finite-dimensional Artinian commutative unital $\mathbb{F}_2$-algebra decomposes uniquely into a direct product of local commutative unital $\mathbb{F}_2$-algebras. Counting local classes by dimension: $L(1) = 1$ ($\mathbb{F}_2$), $L(2) = 2$ ($\mathbb{F}_4$, $\mathbb{F}_2[\varepsilon]/(\varepsilon^2)$), $L(3) = 3$ ($\mathbb{F}_8$, $\mathbb{F}_2[\varepsilon]/(\varepsilon^3)$, $\mathbb{F}_2[x,y]/(x,y)^2$), and $L(4) = 7$:
- Residue field $\mathbb{F}_{16}$ or $\mathbb{F}_4$: $\mathbb{F}_{16}$ and $\mathbb{F}_4[\varepsilon]/(\varepsilon^2)$ (lifting $\mathbb{F}_4$ via the simple-root equation $x^2 + x + 1 = 0$).
- Residue field $\mathbb{F}_2$ ($\dim \mathfrak{m} = 3$): $\dim \mathfrak{m}^2 = 2$ forces $\mathfrak{m}$ principal by Nakayama ($\mathbb{F}_2[\varepsilon]/(\varepsilon^4)$); $\dim \mathfrak{m}^2 = 0$ gives the square-zero algebra $\mathbb{F}_2[x,y,z]/(x,y,z)^2$; and $\dim \mathfrak{m}^2 = 1$ forces $\mathfrak{m}^3 = 0$ by Nakayama, classifying multiplication by the congruence class of the nonzero symmetric bilinear form $(\mathfrak{m}/\mathfrak{m}^2)^2 \to \mathfrak{m}^2 \cong \mathbb{F}_2$ on $2$ generators into exactly $3$ classes: **rank-$1$ nonalternating** ($\mathbb{F}_2[x,y]/(x^3, xy, y^2)$), **rank-$2$ alternating** ($\mathbb{F}_2[x,y]/(x^2, y^2)$), and **rank-$2$ nonalternating** ($\mathbb{F}_2[x,y]/(x^2 + y^2, xy)$).

Summing across local-factor dimension partitions (`4`: `7`, `3+1`: `3`, `2+2`: `3`, `2+1+1`: `2`, `1+1+1+1`: `1`) yields exactly **`16` isomorphism classes** (`8` monogenic classes partitioning all `16` monic degree-$4$ polynomials + `8` non-monogenic classes; `13` Frobenius, `3` non-Frobenius). Because every algebra is unital, all $16$ multiplication tensors have full effective dimension $n = n_{\mathrm{eff}} = 12$ and isotropy floor $25$. Pairwise non-isomorphism of all $16$ classes is verified programmatically via exact intrinsic ring invariants (`classify_all_degree4_algebras`), and all $16$ classes have dual-oracle (`4,096/4,096` exhaustive basis states) + C11-UBSan (`364/364` triples) verified witnesses.

### 4.1 All 8 Monogenic 4D $\mathbb{F}_2$-Algebras (16 Monic Polynomials; All Frobenius)

| Ring Class $\mathbb{F}_2[t]/(p(t))$ | # Polys | Rep. Poly | Iso LB | Farkas LB | Alg. SD-LB | **Best LB** | **Wave 4 UB** | LB Provenance | Witness SHA-256 (12) |
|---|---:|---|---:|---:|---:|---:|---:|---|---|
| $\mathbb{F}_2 \times \mathbb{F}_2 \times \mathbb{F}_4$ | 1 | `$t^4 + t$` | 25 | 25 | 25 | **25** | **29** | isotropy_floor | `d3a1b7a0130f` |
| $\mathbb{F}_2[\varepsilon]/(\varepsilon^2) \times \mathbb{F}_2[\varepsilon]/(\varepsilon^2)$ | 1 | `$t^4 + t^2$` | 25 | 25 | 25 | **25** | **29** | isotropy_floor | `ee01c73c2dc6` |
| $\mathbb{F}_2 \times \mathbb{F}_2[\varepsilon]/(\varepsilon^3)$ | 2 | `$t^4 + t^3$` | 25 | 25 | 27 | **27** | **31** | Self-dual F_2-block Walsh-inversion + Theorem 2 (d=3: T* >= 21 > 19) | `69ca315d84f8` |
| $\mathbb{F}_2[\varepsilon]/(\varepsilon^2) \times \mathbb{F}_4$ | 2 | `$t^4 + t^3 + t + 1$` | 25 | 25 | 25 | **25** | **31** | isotropy_floor | `a3e9a297cf7c` |
| $\mathbb{F}_2 \times \mathbb{F}_8$ | 4 | `$t^4 + t^2 + t$` | 25 | 27 | 27 | **27** | **35** | Farkas SO-LP AND self-dual F_2-block inheritance (GF(2^3) Farkas LB 23 > 19) | `6fe8b7b2fc4f` |
| $\mathbb{F}_2[\varepsilon]/(\varepsilon^4)$ | 2 | `$t^4$` | 25 | 25 | 27 | **27** | **37** | Theorem 2 (d=4 nilpotent self-dual obstruction) | `ddfe79e7200d` |
| $\mathbb{F}_4[\varepsilon]/(\varepsilon^2)$ | 1 | `$t^4 + t^2 + 1$` | 25 | 27 | 25 | **27** | **35** | Farkas SO-LP | `c194d37645ef` |
| $\mathbb{F}_{16}$ | 3 | `$t^4 + t + 1$` | 25 | 29 | 25 | **29** | **39** | Farkas SO-LP | `d9a1927f8555` |

### 4.2 All 8 Non-Monogenic 4D $\mathbb{F}_2$-Algebras (4 Direct Products + 4 Local)

| Ring Class | Family | Frobenius? | Iso LB | Farkas LB | Alg. SD-LB | **Best LB** | **Wave 4 UB** | Exact? | Slice-Rank Histogram | Witness SHA-256 (12) |
|---|---|---|---:|---:|---:|---:|---:|---|---|---|
| $\mathbb{F}_2^4$ | Direct product | Yes | 25 | 25 | 25 | **25** | **25** | **YES ($T^* = 25$)** | rk 2: 28, rk 4: 294, rk 6: 1,372, rk 8: 2,401 | `40416dd2e70e` |
| $\mathbb{F}_2^2 \times \mathbb{F}_2[\varepsilon]/(\varepsilon^2)$ | Direct product | Yes | 25 | 25 | 25 | **25** | **27** | No | rk 2: 21, rk 4: 203, rk 6: 1,127, rk 8: 2,744 | `4cbb628f93e3` |
| $\mathbb{F}_4 \times \mathbb{F}_4$ | Direct product | Yes | 25 | 27 | 25 | **27** | **33** | No | rk 4: 126, rk 8: 3,969 | `3bf7ee071e02` |
| $\mathbb{F}_2 \times \mathbb{F}_2[x,y]/(x,y)^2$ | Direct product | No | 25 | 25 | 27 | **27** | **29** | No | rk 2: 26, rk 4: 241, rk 6: 1,140, rk 8: 2,688 | `b2ef52e098ec` |
| $\mathbb{F}_2[x,y,z]/(x,y,z)^2$ | Local | No | 25 | 25 | 27 | **27** | **31** | No | rk 2: 43, rk 4: 980, rk 8: 3,072 | `8f23ee777e91` |
| $\mathbb{F}_2[x,y]/(x^3, xy, y^2)$ | Local | No | 25 | 25 | 27 | **27** | **33** | No | rk 2: 19, rk 4: 204, rk 6: 800, rk 8: 3,072 | `82f20031b892` |
| $\mathbb{F}_2[x,y]/(x^2, y^2)$ | Local | Yes | 25 | 25 | 27 | **27** | **35** | No | rk 2: 7, rk 4: 168, rk 6: 336, rk 8: 3,584 | `588fb064c670` |
| $\mathbb{F}_2[x,y]/(x^2+y^2, xy)$ | Local | Yes | 25 | 25 | 27 | **27** | **35** | No | rk 2: 7, rk 4: 168, rk 6: 336, rk 8: 3,584 | `8f3cb7f02a9a` |

Key algebraic & symmetry highlights across all 16 classes:
- **11 of 16 Classes Proved Strictly Above Isotropy:** Four via pure-integer Farkas SO-LP ($5$ certificates: `F_2 x F_8`, `F_4[e]/(e^2)`, `F_4 x F_4` at LB `27`, plus `F_16` at LB `29` with $R \in \{25, 27\}$), and seven additional classes via exact self-dual code obstructions (`F_2[e]/(e^4)` via Theorem 2 at $d = 4$; `F_2 x F_2[e]/(e^3)` and `F_2 x F_2[x,y]/(x,y)^2` via $\mathbb{F}_2$-block Walsh inversion leaving $\le 19$ factors for an indecomposable complementary summand $B$ with $T^*(B) \ge 21$; and all four local non-monogenic algebras `F_2[x,y,z]/(x,y,z)^2`, `F_2[x,y]/(x^3, xy, y^2)`, `F_2[x,y]/(x^2, y^2)`, `F_2[x,y]/(x^2+y^2, xy)` via the disjoint weight-$4$ sum contradiction $4 + 4 = 8 \notin \{4, 22\}$ on their commuting socle rank-$2$ pair $(a_3, b_3, a_3 + b_3)$ with machine-verified indecomposable centralizers). `F_2^4` meets its exact isotropy bound $T^*(\mathbb{F}_2^4) = 25$, while the four remaining reducible products (`F_2 x F_2 x F_4`, `F_2[e]/(e^2) x F_2[e]/(e^2)`, `F_2[e]/(e^2) x F_4`, `F_2^2 x F_2[e]/(e^2)`) stay conservatively at isotropy floor `25`.
- **$\mathbb{F}_4[\varepsilon]/(\varepsilon^2)$ ($p(t) = t^4 + t^2 + 1$):** Slice-rank histogram `{4: 63, 8: 4032}` (zero rank-$6$ words) yields pure-integer Farkas SO-LP LB **`27`** via the cumulative weight-$8$ cap, while our bounded heuristic C11 optimizer reduced its verified upper bound from schoolbook $57$ / Karatsuba $49$ / initial $39$ down to **$T = 35$**.
- **$\mathrm{GF}(2^4) = \mathbb{F}_{16}$ Exact $\mathrm{SL}_3(\mathbb{F}_{16}) \rtimes \mathrm{Gal}(\mathbb{F}_{16}/\mathbb{F}_2)$ Symmetry via Compensated Frobenius:** On the polynomial-basis Frobenius tensor $S_{\mathrm{frob}}(a, b, c) = \ell(abc)$ with $\ell(x) = (x \mathbin{\&} 1)$, writing $\ell(x) = \mathrm{Tr}_{\mathbb{F}_{16}/\mathbb{F}_2}(\alpha x)$ uniquely yields $\alpha = t^3 + 1$ (`9`) with norm $N(\alpha) = \alpha^{15} = 1$. Ordinary squaring $(a^2, b^2, c^2)$ does **not** preserve $\ell$ in these coordinates ($\ell(t^2) = 0 \ne 1 = \ell(t^4)$); instead, the **compensated Frobenius map** $\Phi(a, b, c) = (\alpha a^2, b^2, c^2)$ preserves $\ell(\alpha(abc)^2) = \mathrm{Tr}((\alpha abc)^2) = \mathrm{Tr}(\alpha abc) = \ell(abc)$ identically across all `364` symmetric tensor entries, has exact order `4` (since $N(\alpha) = 1$), is $\mathbb{F}_{16}$-semilinear ($\Phi \notin \mathrm{SL}_3(\mathbb{F}_{16})$), and normalizes all `6` verified determinant-$1$ generators of $\mathrm{SL}_3(\mathbb{F}_{16})$ (order `4,277,145,600`). Together they certify the semilinear symmetry group $\mathrm{SL}_3(\mathbb{F}_{16}) \rtimes \mathrm{Gal}(\mathbb{F}_{16}/\mathbb{F}_2)$ of exact order **`17,108,582,400`** acting transitively on all $4{,}095$ nonzero vectors of $\mathrm{GF}(2^4)$.

### 4.3 Pure-Integer Delsarte Self-Orthogonal LP Farkas Certificates (`41` Certified)

All `41` certificates in `data/tcount_wave4/farkas_so_lp_certificates.json` (covering the degree-$4$ algebras above plus $\mathrm{GF}(2^m)$ for $m = 2..10$ with complete cumulative even-weight caps at every $k_{\mathrm{lim}} \le N/2$ and self-dual equality at $N = 2k$) are stored as exact integer dual tuples `(yi_eq, yi_ub, obj_int)`. Under `--verify-only`, the certifier loads and verifies every stored integer vector directly from disk with zero floating-point arithmetic and zero SciPy calls:

| Field | $n = 3m$ | Isotropy LB ($6m+1$) | **Farkas SO-LP LB** | Gain over Iso |
|---|---:|---:|---:|---:|
| $\mathrm{GF}(2^{2})$ | 6 | 13 | **15** | **+2** |
| $\mathrm{GF}(2^{3})$ | 9 | 19 | **23** | **+4** |
| $\mathrm{GF}(2^{4})$ | 12 | 25 | **29** | **+4** |
| $\mathrm{GF}(2^{5})$ | 15 | 31 | **37** | **+6** |
| $\mathrm{GF}(2^{6})$ | 18 | 37 | **45** | **+8** |
| $\mathrm{GF}(2^{7})$ | 21 | 43 | **53** | **+10** |
| $\mathrm{GF}(2^{8})$ | 24 | 49 | **61** | **+12** |
| $\mathrm{GF}(2^{9})$ | 27 | 55 | **67** | **+12** |
| $\mathrm{GF}(2^{10})$ | 30 | 61 | **75** | **+14** |

---

## 5. Honest AlphaTensor-Quantum 31-Open-Benchmark Audit & Exact Rational $2^{24}-1$ Boundary

We audited all `48` benchmarks in `data/alphatensor_quantum/benchmarks_no_gadgets.npz`: `17` already meet the exact isotropy lower bound, leaving **`31` open benchmarks**. Every count reported in the verified-branch column below is backed by an exact verified factor array on this branch — prior-art literature counts without committed Wave 4 factor witnesses are kept strictly in the separate prior-art metadata column:
- **`21` open benchmarks:** verified ATQ archive witnesses match the best pinned prior-art count (`atq_archive_verified_matches_prior`).
- **`1` open benchmark (`hamming_15_high_block8`):** carried Wave 3 `95`-factor witness (`factors_sha256 = 1b8315e13a20`) is stored in `data/tcount_wave4/atq_frontier_audit.json` and independently verified against all `10` ATQ reference factor sets (`34,220` C11-UBSan triples + `10,000` phase trials), matching the best pinned prior art (`95`, vs. ATQ `100`, Wang `97`).
- **`9` open benchmarks:** external prior literature (FastTODD or Wang `arXiv:2612.03497v1`) reports a lower count than ATQ, and no Wave 4 factor witness improving ATQ is committed on this branch; accordingly, these rows are reported honestly at their verified ATQ archive baselines (`external_prior_lower_unwitnessed_on_branch`).
- **Strict new Wave 4 ATQ records:** **`0`**.

| Circuit | $n$ ($n_{\mathrm{eff}}$) | $\mathrm{rk}(Q)$ | Iso LB | ATQ | Pinned Prior Best (Metadata) | Verified Branch $T$ | Gap to Iso | Witness SHA-256 (12) | Status |
|---|---:|---:|---:|---:|---|---:|---:|---|---|
| `8_bit_adder_block1` | 31 (28) | 14 | 43 | 48 | 48 (ATQ/FastTODD/TOHPE/Wang tie) | **48** | 5 | `52a7bc9b306e` | `atq_archive_verified_matches_prior` |
| `8_bit_adder_block2` | 50 (45) | 14 | 77 | 91 | 91 (ATQ/FastTODD/TOHPE/Wang tie) | **91** | 14 | `f12dfd9035e2` | `atq_archive_verified_matches_prior` |
| `hamming_15_high_block1` | 58 (47) | 8 | 86 | 92 | 92 (ATQ/FastTODD/TOHPE/Wang tie) | **92** | 6 | `2fd94a19a049` | `atq_archive_verified_matches_prior` |
| `hamming_15_high_block2` | 49 (40) | 8 | 72 | 78 | 78 (ATQ/FastTODD/TOHPE/Wang tie) | **78** | 6 | `b961dae84dce` | `atq_archive_verified_matches_prior` |
| `hamming_15_high_block3` | 56 (44) | 12 | 77 | 81 | 81 (ATQ/FastTODD/TOHPE/Wang tie) | **81** | 4 | `4fc741f67cc5` | `atq_archive_verified_matches_prior` |
| `hamming_15_high_block4` | 57 (47) | 11 | 84 | 94 | 92 (FastTODD / Wang) | **94** | 10 | `3b0b81e2f563` | `external_prior_lower_unwitnessed_on_branch` |
| `hamming_15_high_block5` | 46 (34) | 8 | 60 | 66 | 66 (ATQ/FastTODD/TOHPE/Wang tie) | **66** | 6 | `8a7112484f96` | `atq_archive_verified_matches_prior` |
| `hamming_15_high_block6` | 50 (39) | 9 | 69 | 77 | 75 (FastTODD / Wang) | **77** | 8 | `5f54624db6d0` | `external_prior_lower_unwitnessed_on_branch` |
| `hamming_15_high_block7` | 53 (40) | 8 | 72 | 86 | 86 (ATQ/FastTODD/TOHPE/Wang tie) | **86** | 14 | `b5a83bce3fa7` | `atq_archive_verified_matches_prior` |
| `hamming_15_high_block8` | 58 (48) | 9 | 88 | 100 | 95 (Wave 3 (Wang 97)) | **95** | 7 | `1b8315e13a20` | `carried_wave3_witness_verified_matches_prior` |
| `hamming_15_high_block9` | 59 (46) | 7 | 86 | 99 | 97 (Wang arXiv:2612.03497v1) | **99** | 13 | `b2fb0927841e` | `external_prior_lower_unwitnessed_on_branch` |
| `hamming_15_low` | 42 (35) | 0 | 71 | 73 | 73 (ATQ/FastTODD/TOHPE/Wang tie) | **73** | 2 | `76f5beb56adf` | `atq_archive_verified_matches_prior` |
| `hamming_15_med_block1` | 25 (18) | 4 | 33 | 38 | 38 (ATQ/FastTODD/TOHPE/Wang tie) | **38** | 5 | `cee93238e557` | `atq_archive_verified_matches_prior` |
| `hamming_15_med_block2` | 59 (54) | 4 | 105 | 118 | 111 (Wang arXiv:2612.03497v1) | **118** | 13 | `3c754e36a102` | `external_prior_lower_unwitnessed_on_branch` |
| `hwb_6` | 27 (24) | 0 | 49 | 51 | 51 (ATQ/FastTODD/TOHPE/Wang tie) | **51** | 2 | `e19caab12afc` | `atq_archive_verified_matches_prior` |
| `mod_adder_1024_block1` | 54 (41) | 10 | 73 | 75 | 75 (ATQ/FastTODD/TOHPE/Wang tie) | **75** | 2 | `a67f4428df75` | `atq_archive_verified_matches_prior` |
| `mod_adder_1024_block10` | 53 (33) | 11 | 56 | 59 | 59 (ATQ/FastTODD/TOHPE/Wang tie) | **59** | 3 | `dcdc158dac95` | `atq_archive_verified_matches_prior` |
| `mod_adder_1024_block2` | 52 (41) | 17 | 66 | 70 | 70 (ATQ/FastTODD/TOHPE/Wang tie) | **70** | 4 | `c8d425d68866` | `atq_archive_verified_matches_prior` |
| `mod_adder_1024_block3` | 53 (43) | 16 | 71 | 76 | 75 (Wang arXiv:2612.03497v1) | **76** | 5 | `4f0c47578af5` | `external_prior_lower_unwitnessed_on_branch` |
| `mod_adder_1024_block4` | 55 (42) | 15 | 70 | 77 | 77 (ATQ/FastTODD/TOHPE/Wang tie) | **77** | 7 | `5213809ed483` | `atq_archive_verified_matches_prior` |
| `mod_adder_1024_block5` | 54 (44) | 21 | 68 | 73 | 73 (ATQ/FastTODD/TOHPE/Wang tie) | **73** | 5 | `357f247a44de` | `atq_archive_verified_matches_prior` |
| `mod_adder_1024_block6` | 52 (42) | 15 | 70 | 83 | 81 (FastTODD / Wang) | **83** | 13 | `1a795c6fc1f6` | `external_prior_lower_unwitnessed_on_branch` |
| `mod_adder_1024_block7` | 59 (50) | 22 | 79 | 87 | 86 (Wang arXiv:2612.03497v1) | **87** | 8 | `d8bd6f335bcb` | `external_prior_lower_unwitnessed_on_branch` |
| `mod_adder_1024_block8` | 56 (43) | 22 | 65 | 73 | 73 (ATQ/FastTODD/TOHPE/Wang tie) | **73** | 8 | `c29cf2726069` | `atq_archive_verified_matches_prior` |
| `mod_adder_1024_block9` | 56 (46) | 18 | 75 | 89 | 85 (Wang arXiv:2612.03497v1) | **89** | 14 | `5bd4c2398fb9` | `external_prior_lower_unwitnessed_on_branch` |
| `mod_red_21` | 28 (24) | 0 | 49 | 51 | 51 (ATQ/FastTODD/TOHPE/Wang tie) | **51** | 2 | `7934ed582b6c` | `atq_archive_verified_matches_prior` |
| `qcla_adder_10_block1` | 37 (33) | 19 | 48 | 53 | 53 (ATQ/FastTODD/TOHPE/Wang tie) | **53** | 5 | `3beaa4b54343` | `atq_archive_verified_matches_prior` |
| `qcla_adder_10_block2` | 48 (43) | 19 | 68 | 82 | 82 (ATQ/FastTODD/TOHPE/Wang tie) | **82** | 14 | `cbc612c674d0` | `atq_archive_verified_matches_prior` |
| `qcla_mod_7_block1` | 50 (50) | 18 | 83 | 95 | 95 (ATQ/FastTODD/TOHPE/Wang tie) | **95** | 12 | `ef9e96de542c` | `atq_archive_verified_matches_prior` |
| `qcla_mod_7_block2` | 59 (54) | 18 | 91 | 104 | 102 (Wang arXiv:2612.03497v1) | **104** | 13 | `fddb786cfe59` | `external_prior_lower_unwitnessed_on_branch` |
| `qft_4` | 43 (41) | 36 | 47 | 53 | 53 (ATQ/FastTODD/TOHPE/Wang tie) | **53** | 6 | `ad717c049129` | `atq_archive_verified_matches_prior` |

### Complete $2^{24} - 1$ Slice-Rank Census & Exact Rational Primal Feasibility on `hwb_6` and `mod_red_21`

To test whether Delsarte self-orthogonal LP bounds can close the $+2$ gap above isotropy ($49$ vs. $51$) on the two smallest open pure-cubic ATQ benchmarks (`hwb_6` and `mod_red_21`, both compressing to $n_{\mathrm{eff}} = 24$), we enumerated the exact slice rank of every single one of the $2^{24} - 1 = 16{,}777{,}215$ nonzero messages and explicitly verified **exact rational (`Fraction`) primal feasible vectors** for the $N = 50, k = 25, d_{\min} = 4$ self-dual LP (stored in `data/tcount_wave4/atq_frontier_audit.json`, proving feasibility directly rather than inferring it from non-discovery of a Farkas ray):

| Circuit | $n$ ($n_{\mathrm{eff}}$) | Messages Enumerated | ATQ $T$ | Iso LB | SO-LP LB | Exact Primal Verified? | Low-Rank Tail (rk 2 / 4 / 6) |
|---|---:|---:|---:|---:|---:|---|---|
| `hwb_6` | 27 (24) | 16,777,215 | 51 | 49 | 49 | `YES` | 41 / 768 / 9,534 |
| `mod_red_21` | 28 (24) | 16,777,215 | 51 | 49 | 49 | `YES` | 60 / 1,686 / 25,884 |

Both self-dual LPs are **provably feasible** at $N = 50, k = 25$ via exact rational primal witnesses (`LB = 49`), establishing a sharp boundary: ruling out $R = 49$ on `hwb_6` or `mod_red_21` requires structural / algebraic obstructions beyond weight-enumerator MacWilliams inequalities.

---

## 6. Reproducibility & Verification Commands

```bash
# Offline re-verification (zero SciPy in --verify-only; enforced under both python and python -O):
uv run --python 3.12 python scripts/certify_tcount_wave4.py --verify-only
uv run --python 3.12 python -O scripts/certify_tcount_wave4.py --verify-only

# Deterministic note integrity check:
uv run --python 3.12 python scripts/render_tcount_wave4_note.py --check

# Full offline Wave 4 test suite (0 warnings, 0 network calls):
uv run --python 3.12 pytest -v -W error tests/test_tcount_wave4.py
```
