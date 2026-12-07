# Exact Clifford+$T$ Synthesis (Wave 3): Chudnovsky–Chudnovsky AG-Curve $\mathrm{GF}(2^m)$ Multipliers, AlphaTensor-Quantum Records, and Exact Optimality Theorems

## 1. Scope, Prior-Art Pin, and Executive Summary

All results below hold strictly within the Hadamard-free Clifford+$T$ phase-polynomial signature-tensor model (free diagonal Cliffords, zero ancillas, zero measurement gadgets; exact verification uses integer-only arithmetic, while untrusted search/discovery helpers use `SciPy/HiGHS` LP + rational reconstruction for Farkas synthesis and wall-clock deadline timers in `scripts/tcount_wave3_lns.c`). Every committed witness is verified by two independent exact integer oracles: (1) exact $\mathbb{F}_2$ symmetric $3$-tensor contraction checking all nonzero distinct columns and every triple $0 \le a \le b \le c < n$ (standalone strict-UBSan C11 `scripts/tcount_wave3_verify.c` for $n \le 64$ variables, and bit-packed exact integer verification in Python for both small and large $m \ge 64$ fields), and (2) independent exact $\mathbb{Z}/8\mathbb{Z}$ phase-polynomial verification (exhaustive over all $2^n$ basis states for small $n$, plus $2{,}000$–$10{,}000$ deterministic seeded states for large $n$ and exact $\mathbb{Z}[1/\sqrt{2}, i]$ `DyadicCyclotomic` checks for $n \le 7$).

Published fixed-tensor comparators are pinned as of `2026-12-04` in `data/tcount_wave3/prior_art_pin.json`, covering AlphaTensor-Quantum (`arXiv:2402.14396`), FastTODD/TOHPE (`arXiv:2407.08695v2`), Polytof (`arXiv:2602.15285`), VarTODD+GigaEvo valid `K`-column (`arXiv:2603.29894v2`, excluding the corrupted `V`-column prior to commit `ad7df686`), Mazumder (`arXiv:2610.01024v3`), and Wang (`arXiv:2612.03497v1`, Dec. 2, 2026).

Wave 3 establishes four exact results:
1. **Chudnovsky–Chudnovsky AG-Curve Symmetric-Tensor Lifting (Section 2):** Explicit, zero-ancilla multipliers strictly improving Wave 1 across all six large cryptographic binary fields — notably **`GF(2^64)` at $T = 1{,}253$** ($-176$, $-12.3\%$), **`GF(2^{128})` (AES-GCM) at $T = 2{,}773$** ($-450$, $-14.0\%$; $4.13$ $T$-gates per Toffoli relative to Polytof Table 3's published $672$-Toffoli bilinear construction, with zero ancillas), NIST **`GF(2^{163})` at $T = 4{,}241$** ($-56$), NIST **`GF(2^{233})` at $T = 6{,}245$** ($-40$), **`GF(2^{256})` at $T = 6{,}631$** ($-176$), and **`GF(2^{512})` at $T = 13{,}907$** ($-68$).
2. **Strict AlphaTensor-Quantum Fixed-Tensor Records (Section 3):** Strictly beating every identified published fixed-tensor comparator through `2026-12-04` (including ATQ/FastTODD/TOHPE and Wang `arXiv:2612.03497v1`) on **1** fixed phase block(s): `hamming_15_high_block8`: 97 $\to$ **95** (ATQ 100).
3. **Exact Wrapped-Cycle Theorem & Complete Degree-3 Algebra Classification (Section 4):** Closed-form $T^*(C_n) \le 2n + 5$ for every $n \ge 6$ (with exact collapse $T^*(C_5) = 11$, machine-verified $n = 5..100$), exact optimality $T^*(C_n) = 2n + 5$ proved exhaustively for **$n \in \{6, 7, 8, 9, 10\}$** (extending Mazumder `arXiv:2610.01024v3` Supplementary Tables 2–3), and complete exact $T^*$-classification of all $8$ monic degree-$3$ polynomials over $\mathbb{F}_2$ (all $4$ isomorphism classes of $\mathbb{F}_2[t]/(p(t))$: **$21, 23, 25, 29$**).
4. **Pure-Integer Delsarte Self-Orthogonal LP + Lemma W Lower Bounds (Section 5):** 42 zero-float integer Farkas dual certificates covering every odd length from the isotropy floor $6m + 1$ through $\mathrm{LB} - 2$ without gaps across $\mathrm{GF}(2^m)$ ($m = 2..10$: $15, 23, 29, 37, 45, 53, 61, 67, 75$, gains $+2$ to $+14$) and proving $T^*(C_n) \ge 2n + 3$ ($n = 6..11$).

---

## 2. Chudnovsky–Chudnovsky AG-Curve Symmetric-Tensor Lifting for Cryptographic $\mathrm{GF}(2^m)$

Wave 1 lifted small-field pure-cubic witnesses solely across genus-$0$ projective lines $\mathbb{P}^1_K$ (at most $q + 1$ degree-$1$ places). Over $K = \mathbb{F}_{16}$ ($T_4 = 39$, marginal cost $38 = 9.50$ $T$/bit after pure-cubic place merging) versus degree-$2$ places ($\mathbb{F}_{256}$, $T_8 = 113$, marginal cost $112 = 14.00$ $T$/bit), a Chudnovsky–Chudnovsky evaluation-interpolation scheme using $r$ degree-$1$ places and $s$ degree-$2$ places has marginal $T$-cost $38r + 112s = 56(r + 2s) - 18r$ (total cost $1 + 38r + 112s$). In the saturated regime where the interpolation degree budget $D = r + 2s$ is large enough to absorb all $B_1$ usable rational places (ignoring parity and assuming a valid CCMA setup exists), replacing degree-$2$ places by additional rational places motivates the design heuristic $18(B_1 - 17) > 56g$, i.e. $(B_1 - 17)/g > 56/18 \approx 3.11$; at small extension degrees $d$ (or when place-parity or divisor constraints restrict $r, s$), concrete cost depends on the exact place allocation $(r, s)$ rather than this asymptotic slope alone. Formally, a valid Chudnovsky–Chudnovsky multiplication algorithm on a smooth projective curve $C/\mathbb{F}_{16}$ of genus $g$ requires a divisor $G$ with $\ell(G) = d$ and a degree-$d$ place $Q$ with $\ell(G - Q) = 0$ (so $\mathrm{ev}_Q : \mathcal{L}(G) \xrightarrow{\sim} \mathbb{F}_{16^d}$ is an isomorphism), together with interpolation places $P_1, \dots, P_t$ (with appropriate local trivializations / leading-coefficient evaluations at support points of $G$, as used at $R_0 = (0,0)$ and $P_\infty$ alongside $31$ affine places for $m = 64$) satisfying $\ell(2G - \sum_k P_k) = 0$ so that evaluation on $\mathcal{L}(2G)$ is injective; in every concrete witness below, both linear maps are verified explicitly by full-rank matrix inversion over the base field $K$ ($\mathbb{F}_{16}$ for $m \in \{64, 128, 256, 512\}$ and $\mathbb{F}_2$ for $m \in \{163, 233\}$), followed by pure-cubic place merging (Wave 1 Lemma 1) and exact $\mathbb{F}_2$-linear field-isomorphism pullback. Over $K = \mathbb{F}_2$, Artin–Schreier curves with both split and inert places similarly concentrate low-degree places ($d \in \{2..6\}$) for prime NIST ECC degrees.

| Field | Qubits (`3m`) | Polynomial | Wave 1 ($\mathbb{P}^1$) | **Wave 3 (AG-Curve)** | $\Delta$ vs. Wave 1 | $T/m$ | Curve & Places | Oracle 2 Trials |
|---|---:|---|---:|---:|---:|---:|---|---:|
| $\mathrm{GF}(2^{64})$ | 192 | $t^{64}+t^4+t^3+t+1$ | 1,429 | **1,253** | **-176 (-12.3%)** | 19.58 | `AG-CCMA(C_2/F_16: y^2+y=x^5, g=2, G=18*P_inf-R_0, 33 deg-1 places + merge)` | 10,000 |
| $\mathrm{GF}(2^{128})$ | 384 | $t^{128}+t^7+t^2+t+1$ | 3,223 | **2,773** | **-450 (-14.0%)** | 21.66 | `AG-CCMA(H/F_16: y^4+y=x^5, g=6, G=37*P_inf, 63 deg-1 + 2 deg-3 places + merge)` | 10,000 |
| $\mathrm{GF}(2^{163})$ | 489 | $t^{163}+t^7+t^6+t^3+1$ | 4,297 | **4,241** | **-56 (-1.3%)** | 26.02 | `AG-CCMA(AS_g4/F_2: y^2+y=x^9+x^7+1, split+inert places D=329 + merge)` | 10,000 |
| $\mathrm{GF}(2^{233})$ | 699 | $t^{233}+t^{74}+1$ | 6,285 | **6,245** | **-40 (-0.6%)** | 26.80 | `AG-CCMA(AS_g4/F_2: y^2+y=x^9+x^7+1, split+inert places D=469 + merge)` | 10,000 |
| $\mathrm{GF}(2^{256})$ | 768 | $t^{256}+t^{10}+t^5+t^2+1$ | 6,807 | **6,631** | **-176 (-2.6%)** | 25.90 | `AG-CCMA(C_2/F_16: y^2+y=x^5, g=2, G=65*P_inf, 33 deg-1 + 48 deg-2 places + merge)` | 10,000 |
| $\mathrm{GF}(2^{512})$ | 1536 | $t^{512}+t^8+t^5+t^2+1$ | 13,975 | **13,907** | **-68 (-0.5%)** | 27.16 | `AG-CCMA(Hyp_g2/F_16: y^2+(7x^2+4x+8)y=5x^5+13x^4+15x^3+8x^2, g=2, 27 deg-1 + 115 deg-2 + merge)` | 2,000 |

Every entry above is stored as an explicit compressed factor witness under `data/tcount_wave3/gf2_<m>_ag_t<T>.json.gz` and passes both exact bit-packed $3$-tensor verification (including all $605{,}159{,}936$ symmetric triples at $m = 512$) and independent $\mathbb{Z}/8\mathbb{Z}$ phase verification.

---

## 3. Strict New Fixed-Tensor Records on AlphaTensor-Quantum Benchmarks

Our strict-UBSan C11 optimizer (`scripts/tcount_wave3_lns.c`) combines register-packed ($r \le 256$, $n \le 64$) pivot-compressed full-nullspace TODD (including padded-$0$ column shifts, exhaustive coset enumeration for homogeneous dimension $\le 3$, and random sampling of up to $12$ vectors for larger cosets), exhaustive $4$-dimensional affine-flat reduction via $2$-plane coset bucketing, exact $0$-cost / $+2$-cost $4$-flat basin-hops, $5$-column anchored $4$-flats, and exact effective-rank compression ($n \to n_{\mathrm{eff}}$). Evaluated on the fixed phase-polynomial signature tensor (counting odd-parity terms after diagonal Clifford correction; no claim is made regarding raw native circuit pipelines or two-qubit gate overhead) against all identified published fixed-tensor comparators through `2026-12-04` (`ATQ`, `FastTODD`, `TOHPE`, and Wang `arXiv:2612.03497v1` Table 1), we record only strict improvements below every comparator:

| Circuit (`benchmarks_no_gadgets.npz`) | $n$ ($n_{\mathrm{eff}}$) | $\mathrm{rk}(Q)$ | Isotropy LB | ATQ | Best Published | **Wave 3 $T$** | $\Delta$ vs. Best Pub. | $\Delta$ vs. ATQ | C-UBSan Triples | O2 Trials |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `hamming_15_high_block8` | 58 (48) | 9 | 88 | 100 | 97 (Wang arXiv:2612.03497v1) | **95** | **-2** | **-5** | 34,220 | 10,000 |

---

## 4. Exact Optimality Theorems: Wrapped Cycles $C_n$ and All Degree-3 $\mathbb{F}_2$-Algebras

### 4.1 Theorem 1: Wrapped Cycle Family $C_n = \sum_{i=0}^{n-1} x_i x_{i+1} x_{i+2} \pmod n$

In `arXiv:2610.01024v3` Supplementary Notes Table 2 (radical and isotropy floor) and Table 3 (exact counts), Mazumder proved $n_{\mathrm{eff}}(C_n) = n$ (isotropy floor $2n + 1$) for all $n \ge 5$ and recorded exact values only for $n = 5$ ($11$) and $n = 6$ ($17 = 2n + 5$). (As related work on the open path, Wang's public Oct. 25, 2026 note `rainwangphy.github.io/aftd-platform/blog/2026-10-25-op-4/` independently proved the line-family bound while leaving wrapped cycles $C_n$ open.)

**Theorem 1A (Closed-Form Upper Bound for All $n \ge 6$).** *Let $U_n$ be Wave 2's $(2n+1)$-factor optimal line-family decomposition of $f_n = \sum_{i=0}^{n-3} x_i x_{i+1} x_{i+2}$ (0-indexed), let $z = P_{n-2} = \sum_{j=0}^{n-3} e_j \in U_n$, and let $W_n = \mathrm{CCZ}(e_0, e_{n-1}, e_1 + e_{n-2})$ be the $7$-factor pure-cubic decomposition of $x_0 x_{n-1}(x_1 + x_{n-2}) = x_{n-2} x_{n-1} x_0 + x_{n-1} x_0 x_1$. Then $V_n = (U_n \setminus \{z\}) \triangle (W_n \oplus z)$ is a pure-cubic decomposition of $C_n$ of size $|V_n| = 2n + 5$ for every $n \ge 6$ (and $|V_5| = 11$).*

*Proof.* Write $P_\ell = \sum_{i=0}^{\ell-1} e_i$ ($P_\ell = 0$ for $\ell \le 0$). In $0$-indexed coordinates, $U_n$ consists of the $2n - 2$ line vectors $A_j = P_{j-2} \oplus e_j$ and $B_j = P_{j-2} \oplus e_{j-1} \oplus e_j$ for $j = 1, \dots, n - 1$ (each having top set bit $j$ and, for $j \ge 2$, bit $j - 2$ equal to $0$), together with $z = P_{n-2}$, $z \oplus e_{n-1}$, and $P_n$. Since $U_n$ and $W_n$ are pure-cubic odd sets, pure-cubic place merging at $z \in U_n$ preserves $S(V_n) = S(f_n) + S(x_0 x_{n-1}(x_1 + x_{n-2})) = S(C_n)$. Because $z \in U_n$, $z \oplus e_{n-1} \in U_n$, and $e_{n-1} \in W_n$, merging deletes $z$ and cancels $z \oplus e_{n-1}$. We prove that for every $n \ge 6$, none of the remaining $6$ distinct nonzero shifted vectors $z \oplus t$ ($t \in W_n \setminus \{e_{n-1}\}$) lies in $U_n \setminus \{z, z \oplus e_{n-1}\}$: (i) $z \oplus t \neq P_n$ because $1 < n - 2$ gives opposite bits at coordinates $1$ and $n - 2$ in $z = P_{n-2}$ and every $t \in W_n$ flips bits $1$ and $n - 2$ together, so $z \oplus t$ has opposite bits at $(1, n - 2)$ whereas $P_n$ has $(1, 1)$; (ii) for the top set bit $j$ of $z \oplus t$, consider the three exhaustive cases: if $e_{n-1}$ occurs in $t$ (with $t \neq e_{n-1}$), then $j = n - 1$ and coordinate $j - 2 = n - 3 \notin \{0, 1, n - 2, n - 1\}$ has bit $1$ in $z \oplus t$; if $e_{n-1}$ is absent and $e_1 \oplus e_{n-2}$ occurs in $t$, then $j = n - 2$ and coordinate $j - 2 = n - 4 \notin \{0, 1, n - 2, n - 1\}$ has bit $1$ in $z \oplus t$; if both are absent, then $t = e_0$, $j = n - 3$, and coordinate $j - 2 = n - 5 \ge 1$ has bit $1$ in $z \oplus e_0$. In every case $z \oplus t$ has bit $j - 2$ equal to $1$, whereas both line vectors $A_j, B_j$ with top bit $j$ have bit $j - 2$ equal to $0$. Hence $|V_n| = (2n + 1) - 1 + 7 - 2 = 2n + 5$ for all $n \ge 6$. (At $n = 5$, $W_5 \oplus z$ intersects $U_5 \setminus \{z\}$ in three masks $6, 13, 23$, giving $|V_5| = 11$; all $n = 5..100$ are also machine-verified in `data/tcount_wave3/cycle_family_exact.json`, with exhaustive $2^n$-state `DyadicCyclotomic` unitary equality for $n \in \{5, 6, 7\}$.) $\square$

**Theorem 1B (Exact Optimality $T^*(C_n) = 2n + 5$ for $n \in \{6, 7, 8, 9, 10\}$).** Complete branch-and-bound enumeration via `scripts/tcount_exhaust.c` (unreduced for $n \in \{6, 7, 8\}$; exact dihedral $D_n$-stabilizer symmetry breaking for $n \in \{9, 10\}$, validated by `replay == 2` positive controls) proves zero solutions at both $R = 2n + 1$ and $R = 2n + 3$:

| $n$ | Isotropy Floor | Excluded $R$ | Symmetry | Total Nodes ($R = 2n+3$) | Elapsed (ms) | **Exact $T^*(C_n)$** | Positive Replay |
|---:|---:|---|---|---:|---:|---:|---:|
| 6 | 13 | 13, 15 | None (unreduced) | 173 | 50 | **17** | 2 |
| 7 | 15 | 15, 17 | None (unreduced) | 330 | 50 | **19** | 2 |
| 8 | 17 | 17, 19 | None (unreduced) | 5,590 | 50 | **21** | 2 |
| 9 | 19 | 19, 21 | $D_{9}$ ($|G|=18$, `order_pairs=9`, `half_first=1`) | 16,118 | 50 | **23** | 2 |
| 10 | 21 | 21, 23 | $D_{10}$ ($|G|=20$, `order_pairs=10`, `half_first=1`) | 398,318 | 351 | **25** | 2 |

### 4.2 Theorem 2: Complete Exact $T^*$-Classification of All Monic Degree-3 $\mathbb{F}_2$-Algebras

Every one of the $8$ monic degree-$3$ polynomials $p(t) \in \mathbb{F}_2[t]$ belongs to one of four ring isomorphism classes under $t \mapsto t + 1$. Combining Wave 2 ($t^3 + 1$ and $t^3 + t + 1$) with Wave 3's complete exhaustive proofs for $\mathbb{F}_2[t]/(t^3 + t^2)$ ($R = 19 \implies 0$ solutions; explicit $R = 21$ witness) and $\mathbb{F}_2[t]/(t^3)$ ($R \in \{19, 21, 23\} \implies 0$ solutions under its exact order-$192$ automorphism stabilizer chain; explicit $R = 25$ witness passing `replay == 2`) yields the complete classification:

| Ring Class $\mathbb{F}_2[t]/(p(t))$ | Monic Polynomials | Slice-Rank Histogram | Isotropy Floor | **Exact $T^*$** | Source |
|---|---|---|---:|---:|---|
| `F_2 x F_2[e]/(e^2)` | `t^3 + t^2`, `t^3 + t` | `{2: 14, 4: 105, 6: 392}` | 19 | **21** | Wave 3 |
| `F_2 x F_4` | `t^3 + 1`, `t^3 + t^2 + t` | `{2: 7, 4: 63, 6: 441}` | 19 | **23** | Wave 2 |
| `F_2[t]/(t^3)` | `t^3`, `t^3 + t^2 + t + 1` | `{2: 7, 4: 56, 6: 448}` | 19 | **25** | Wave 3 |
| `GF(2^3)` | `t^3 + t + 1`, `t^3 + t^2 + 1` | `{6: 511}` | 19 | **29** | Wave 2 Theorem B |

---

## 5. Theorem 3: Pure-Integer Delsarte Self-Orthogonal LP + Lemma W Lower Bounds

For any pure-cubic non-degenerate tensor $S$ on $n$ variables with odd decomposition size $R$, appending a zero column yields a self-orthogonal binary linear code $\widetilde{C} \subseteq \mathbb{F}_2^{R+1}$ of dimension $k = n + 1$ containing $\mathbf{1}$, whose nonzero words $\tilde{c}_x$ ($x \neq 0$) satisfy Lemma W: $\mathrm{rk}\,S(x) + 2 \le \mathrm{wt}(\tilde{c}_x) \le R - 1 - \mathrm{rk}\,S(x)$ (giving the imposed minimum-distance lower bound $d_{\min} = 2m + 2$ for $\mathrm{GF}(2^m)$). Because all $R + 1$ columns of $\widetilde{U} = [0, u_1, \dots, u_R]$ are pairwise distinct, the dual code $\widetilde{C}^\perp$ has no weight-$2$ codewords ($A'_2 = 0$, hence $d(\widetilde{C}^\perp) \ge 4$). Combining self-orthogonality ($A'_j \ge A_j$ for all even $j$), $A'_2 = 0$, and Lemma W cumulative weight caps produces an exact linear system whose infeasibility is certified strictly over $\mathbb{Z}$ by a Farkas dual vector $(y_{\mathrm{eq}}, y_{\mathrm{ub}})$ with $y_{\mathrm{ub}} \ge 0$, $y_{\mathrm{eq}}^\top A_{\mathrm{eq}} + y_{\mathrm{ub}}^\top A_{\mathrm{ub}} \ge 0$, and $y_{\mathrm{eq}}^\top b_{\mathrm{eq}} + y_{\mathrm{ub}}^\top b_{\mathrm{ub}} < 0$ (verified zero-float in `qc_lab.tcount_wave3.verify_farkas_so_lp_certificate`). Because excluding a larger $R$ does not automatically exclude smaller odd lengths (padding with duplicate columns would break $A'_2 = 0$), `data/tcount_wave3/farkas_so_lp_bounds.json` commits all **42** explicit integer Farkas certificates covering every odd $R$ from the isotropy floor through $\mathrm{LB} - 2$ without gaps (these are lower bounds only; no optimality is implied):

| Field $\mathrm{GF}(2^m)$ | $n = 3m$ | Imposed $d_{\min}$ | Isotropy Floor ($6m+1$) | Certified Excluded Odd $R$ | **Farkas SO-LP LB** | Gain over Isotropy |
|---|---:|---:|---:|---|---:|---:|
| $\mathrm{GF}(2^{2})$ | 6 | 6 | 13 | `13` | **15** | **+2** |
| $\mathrm{GF}(2^{3})$ | 9 | 8 | 19 | `19, 21` | **23** | **+4** |
| $\mathrm{GF}(2^{4})$ | 12 | 10 | 25 | `25, 27` | **29** | **+4** |
| $\mathrm{GF}(2^{5})$ | 15 | 12 | 31 | `31, 33, 35` | **37** | **+6** |
| $\mathrm{GF}(2^{6})$ | 18 | 14 | 37 | `37, 39, 41, 43` | **45** | **+8** |
| $\mathrm{GF}(2^{7})$ | 21 | 16 | 43 | `43, 45, 47, 49, 51` | **53** | **+10** |
| $\mathrm{GF}(2^{8})$ | 24 | 18 | 49 | `49, 51, 53, 55, 57, 59` | **61** | **+12** |
| $\mathrm{GF}(2^{9})$ | 27 | 20 | 55 | `55, 57, 59, 61, 63, 65` | **67** | **+12** |
| $\mathrm{GF}(2^{10})$ | 30 | 22 | 61 | `61, 63, 65, 67, 69, 71, 73` | **75** | **+14** |

On the wrapped cycle family, the same pure-integer Farkas verifier certifies $C_{6} \ge 15$, $C_{7} \ge 17$, $C_{8} \ge 19$, $C_{9} \ge 21$, $C_{10} \ge 23$, $C_{11} \ge 25$ (ruling out the isotropy floor $2n + 1$ directly from slice-rank histograms without tree search).

---

## 6. Artifacts and Reproducibility

- Core library: `src/qc_lab/tcount_wave3.py`
- Strict-UBSan C11 LNS optimizer and standalone exact $3$-tensor verifier: `scripts/tcount_wave3_lns.c`, `scripts/tcount_wave3_verify.c`
- Certificate generator & deterministic renderer: `scripts/certify_tcount_wave3.py`, `scripts/render_tcount_wave3_note.py`
- Certificates: `data/tcount_wave3/prior_art_pin.json`, `data/tcount_wave3/ag_gf2_multipliers_summary.json`, `data/tcount_wave3/gf2_*_ag_t*.json.gz`, `data/tcount_wave3/atq_records.json`, `data/tcount_wave3/cycle_family_exact.json`, `data/tcount_wave3/degree3_algebras_exact.json`, `data/tcount_wave3/farkas_so_lp_bounds.json`
- Offline verification suite:
  ```bash
  uv run --python 3.12 python scripts/certify_tcount_wave3.py --verify-only
  uv run --python 3.12 pytest -v -W error tests/test_tcount_wave3.py tests/test_tcount_wave2.py
  uv run --python 3.12 python scripts/render_tcount_wave3_note.py --check
  ```
