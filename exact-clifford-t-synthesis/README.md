# Exact Clifford+T Synthesis: AG-Curve GF(2^m) Multipliers, AlphaTensor-Quantum Records, and Optimality Theorems

Exact, zero-ancilla Clifford+$T$ synthesis witnesses, optimality proofs, and pure-integer lower-bound certificates in the Hadamard-free phase-polynomial signature-tensor model (free diagonal Cliffords, zero ancillas, zero measurement gadgets).

Every numerical result in this repository is checked by an independent, zero-float, zero-dependency verifier (`./verify.sh`, pure Python 3.12 stdlib + strict-UBSan C11) with full `CHECKSUMS` verification.

## Summary of Certified Results

### 1. Chudnovsky–Chudnovsky AG-Curve $\mathrm{GF}(2^m)$ Multipliers (`data/gf2_*_ag_t*.json.gz`)

Explicit zero-ancilla, Hadamard-free $3m$-qubit multiplication witnesses lifting pure-cubic small-field witnesses via Chudnovsky–Chudnovsky evaluation–interpolation on algebraic curves (over $\mathbb{F}_{16}$ for $m \in \{64, 128, 256, 512\}$ and Artin–Schreier curves over $\mathbb{F}_2$ for prime NIST ECC degrees $m \in \{163, 233\}$), followed by pure-cubic place merging and $\mathbb{F}_2$-linear field-isomorphism pullback:

| Field | Qubits (`3m`) | Irreducible Polynomial | Prior $\mathbb{P}^1$ Lift | **AG-Curve $T$-Count** | $\Delta$ | $T/m$ | Curve & Places |
|---|---:|---|---:|---:|---:|---:|---|
| $\mathrm{GF}(2^{64})$ | 192 | $t^{64}+t^4+t^3+t+1$ | 1,429 | **1,253** | -176 (-12.3%) | 19.58 | Genus-2 $y^2+y=x^5/\mathbb{F}_{16}$, 31 affine + $R_0, P_\infty$ |
| $\mathrm{GF}(2^{128})$ | 384 | $t^{128}+t^7+t^2+t+1$ | 3,223 | **2,773** | -450 (-14.0%) | 21.66 | Hermitian $y^4+y=x^5/\mathbb{F}_{16}$, 63 deg-1 + 2 deg-3 |
| $\mathrm{GF}(2^{163})$ | 489 | $t^{163}+t^7+t^6+t^3+1$ | 4,297 | **4,241** | -56 (-1.3%) | 26.02 | Artin–Schreier $g=4/\mathbb{F}_2$, $D=329$ |
| $\mathrm{GF}(2^{233})$ | 699 | $t^{233}+t^{74}+1$ | 6,285 | **6,245** | -40 (-0.6%) | 26.80 | Artin–Schreier $g=4/\mathbb{F}_2$, $D=469$ |
| $\mathrm{GF}(2^{256})$ | 768 | $t^{256}+t^{10}+t^5+t^2+1$ | 6,807 | **6,631** | -176 (-2.6%) | 25.90 | Genus-2 $y^2+y=x^5/\mathbb{F}_{16}$, 33 deg-1 + 48 deg-2 |
| $\mathrm{GF}(2^{512})$ | 1,536 | $t^{512}+t^8+t^5+t^2+1$ | 13,975 | **13,907** | -68 (-0.5%) | 27.16 | Genus-2 hyperelliptic$/\mathbb{F}_{16}$, 27 deg-1 + 115 deg-2 |

At $\mathrm{GF}(2^{128})$, $2{,}773$ corresponds to $4.13$ $T$-gates per Toffoli relative to Polytof Table 3's published $672$-Toffoli bilinear construction, with zero ancillas.

### 2. AlphaTensor-Quantum Fixed-Tensor Record (`data/atq_records.json`)

- **`hamming_15_high_block8`** ($n = 58$, $n_{\mathrm{eff}} = 48$, $\mathrm{rk}(Q) = 9$, isotropy floor $88$): reduced to **$T = 95$**, strictly improving on all identified published fixed-tensor comparators through 2026-12-04: AlphaTensor-Quantum / FastTODD / TOHPE (`100`, $-5$) and Wang (`arXiv:2612.03497v1` Table 1, `97`, $-2$).
- Scope: fixed phase-polynomial signature tensor counting odd-parity terms after diagonal Clifford correction; makes no claim regarding raw native circuit pipelines or two-qubit gate overhead.

### 3. Wrapped-Cycle Exact Optimality & Degree-3 $\mathbb{F}_2$-Algebra Classification

- **Wrapped cycles $C_n = \sum_{i=0}^{n-1} x_i x_{i+1} x_{i+2} \pmod n$ (`data/cycle_family_exact.json`):** Closed-form pure-cubic decomposition of size **$T^*(C_n) \le 2n + 5$** for every $n \ge 6$ (with exact collapse $T^*(C_5) = 11$, machine-verified $n = 5..100$), paired with complete branch-and-bound exclusions via `src/tcount_exhaust.c` proving exact optimality **$T^*(C_n) = 2n + 5$ for $n \in \{6, 7, 8, 9, 10\}$** (extending Mazumder `arXiv:2610.01024v3` Supplementary Tables 2–3).
- **All 8 monic degree-3 $\mathbb{F}_2$-algebras (`data/degree3_algebras_exact.json`):** Complete exact $T^*$-classification of all 4 isomorphism classes:
  - $\mathbb{F}_2 \times \mathbb{F}_2[\varepsilon]/(\varepsilon^2)$ ($t^3+t^2, t^3+t$): **$T^* = 21$**
  - $\mathbb{F}_2 \times \mathbb{F}_4$ ($t^3+1, t^3+t^2+t$): **$T^* = 23$**
  - $\mathbb{F}_2[t]/(t^3)$ ($t^3, t^3+t^2+t+1$): **$T^* = 25$**
  - $\mathrm{GF}(2^3)$ ($t^3+t+1, t^3+t^2+1$): **$T^* = 29$**

### 4. Pure-Integer Delsarte Self-Orthogonal LP + Lemma W Lower Bounds (`data/farkas_so_lp_bounds.json`)

**42 explicit pure-integer Farkas dual certificates** (`36` field + `6` cycle) covering every odd length $R$ from the isotropy floor through $\mathrm{LB} - 2$ with zero gaps:
- $\mathrm{GF}(2^m)$ ($m = 2..10$, isotropy floor $6m+1$): **$15, 23, 29, 37, 45, 53, 61, 67, 75$** (gains $+2$ to $+14$ over isotropy).
- Wrapped cycles $C_6 \dots C_{11}$: **$T^*(C_n) \ge 2n + 3$** directly from slice-rank histograms without tree search.

### 5. Wave 4 Extension (`data/wave4/`, `docs/tcount_wave4_note.pdf`)

- **Four Strict Same-Tensor Medium-Field $\mathrm{GF}(2^m)$ Improvements (`data/wave4/gf2m_records.json`):** Zero-ancilla full-signature heuristic search (`src/tcount_wave4_opt.c`) strictly improves on the exact same signature tensors across all four medium binary fields: **`GF(2^{12})`: $191 \to 189$**, **`GF(2^{14})`: $233 \to 231$**, **`GF(2^{15})`: $253 \to 251$**, and **`GF(2^{16})`: $267 \to 265$** ($-155$ vs. constructive $7\mu_2 = 420$, $-160$ vs. Vandaele's published circuit count $425$).
- **Two Universal All-Parameter Lower-Bound Theorems + Exhaustive $T^*(C_{11}) = 27$ (`data/wave4/universal_theorems.json`):**
  - **Universal Theorem 1:** Pure-algebraic proof that **$T^*(C_n) \ge 2n + 3$ for ALL $n \ge 6$** via the Support-Shortening Lemma, dual direct-sum centralizer indecomposability, and exact aggregate weight contradiction $6n \le 3t + 2(N - t) \le 5n + 4$.
  - **Theorem 1B:** Dihedral $D_{11}$-broken exhaustive search (`src/tcount_exhaust.c`, `17,282,418` nodes, `0` solutions at $R = 25$) proves exact **$T^*(C_{11}) = 27$**, extending exact $T^*(C_n) = 2n + 5$ to **$n \in \{6, 7, 8, 9, 10, 11\}$**.
  - **Universal Theorem 2:** Pure-algebraic proof that **$T^*(\mathbb{F}_2[t]/(t^d)) \ge 6d + 3$ for ALL $d \ge 2$** via dual cross-term elimination, determinant-$1$ shear $\tau(a, b, c) = (a, a+b, c)$, and disjoint weight-$4$ contradiction ($8 \notin \{4, 6d-2\}$), with immediate zero-search corollary **$T^*(\mathbb{F}_2[\varepsilon]/(\varepsilon^2)) = 15$**.
- **Complete 16-Class Classification of Commutative Unital 4D $\mathbb{F}_2$-Algebras & 41 Stored Farkas Certificates (`data/wave4/degree4_algebras_classification.json`, `data/wave4/farkas_so_lp_certificates.json`):** All **16** isomorphism classes (`8` monogenic partitioning all `16` monic degree-$4$ polynomials + `8` non-monogenic; `13` Frobenius, `3` non-Frobenius), exact **$T^*(\mathbb{F}_2^4) = 25$**, lower bounds strictly above isotropy on **11/16 classes**, dual-oracle + strict-UBSan C11 witnesses (`364/364` triples + exhaustive `4,096/4,096` states) for all 16 classes, and compensated Frobenius $\mathrm{SL}_3(\mathbb{F}_{16}) \rtimes \mathrm{Gal}(\mathbb{F}_{16}/\mathbb{F}_2)$ symmetry of exact order `17,108,582,400`.
- **Honest 31-Open-Benchmark ATQ Audit & Exact Rational $2^{24}-1$ Boundary (`data/wave4/atq_frontier_audit.json`):** `22/31` open benchmarks backed by verified branch witnesses matching best pinned prior art (`21` ATQ archive ties + carried `hamming_15_high_block8 = 95`), `9` external-prior-lower rows honestly kept at verified ATQ baselines (`0` strict new Wave 4 ATQ records), plus explicit exact rational (`Fraction`) primal feasible vectors at $N = 50, k = 25$ on `hwb_6` and `mod_red_21`.

### 6. AlphaTensor-Quantum & Feynman Concrete Circuit Frontier (`data/atq_frontier/`, `docs/clifford_t_atq_frontier.pdf`)

- **Regime A (ancilla-free fixed-tensor, $h = 0$): `qcla_mod_7_block2`** ($n = 59$, $n_{\mathrm{eff}} = 54$, isotropy floor $91$): concrete Hadamard-free Clifford+$T$ OpenQASM 2.0 circuit (`data/atq_frontier/circuits/regime_a_qcla_mod_7_block2_t100.qasm`) with **`T = 100`** ($4{,}828$ CNOTs, $k = 0$), strictly improving on the matched published rows of **Wang** (`arXiv:2612.03497v1`, Table 1: `102`, **$-2$**) and **AlphaTensor-Quantum** (*Nature Machine Intelligence* 2025, Table 3: `104`, **$-4$**).
- **Regime B (pre-measurement Hadamard-gadgetized unitary, $n_{\mathrm{data}} = 12, h = 1103$): `hwb8`** (pre-optimization $T = 3517$): concrete gate-only $1{,}115$-qubit Clifford+$T$ OpenQASM 2.0 circuit (`data/atq_frontier/circuits/regime_b_hwb8_h1103_t2698.qasm.gz`) with **`T = 2698`** ($929{,}235$ CNOTs, $0$ internal Hadamards), strictly improving by **$-65$ $T$-gates** on the matched published row of **Vandaele** (*Quantum* 9, 1860, 2025, Table 1: `TOHPE = 2763`, `FastTODD = 2763` at 24h cutoff). Recovering the 12-qubit logical map directly from the gate-only QASM uses all-zero ancilla post-selection $2^{1103/2}\langle 0^{1103}|_{\mathrm{anc}} U_{\mathrm{opt}}|x, 0^{1103}\rangle = \omega^k U_{\mathrm{hwb8}}|x\rangle$ (input-independent success probability $2^{-1103}$); deterministic realization without post-selection requires ancilla measurements and classical feed-forward Pauli corrections (omitted from the gate-only QASM).
- **Dual Independent Exact Verification:** Pure Python stdlib (`src/verify_atq_frontier.py`) + strict ISO C11 `-std=c11 -pedantic-errors -fsanitize=undefined` with arbitrary-precision `BigInt` $\mathbb{Z}[1/\sqrt{2}, i]$ arithmetic (`src/clifford_t_atq_verify.c`), including three full $2^n \times 2^n$ exact unitary controls (`mod5_4`, `barenco_tof_3`, `tof_3`). Because upstream `hwb8.qc` carries a copyright/no-redistribution notice, it is omitted here; pass `./verify.sh --fetch-hwb8` (or `--hwb8-qc /path/to/hwb8.qc`) to verify SHA-256 `26971cde288e304fc155ebe0a80fd5b40df6d4ebe72a77cde177376fe3c3b45c` and run the full $231{,}654{,}630$-triple dual-engine equivalence proof against `hwb8.qc`.

## Verification

Requires only `python3` (3.11+ / 3.12, pure standard library) and a C11 compiler (`gcc`, `cc`, or `clang`):

```bash
./verify.sh                # 100% offline verification (Wave 3 + Wave 4 + ATQ/Feynman frontier)
./verify.sh --fetch-hwb8   # Also fetches pinned upstream hwb8.qc and runs full 231,654,630-triple dual-engine proof
```

`./verify.sh` verifies `CHECKSUMS.sha256`, compiles all seven C11 binaries under strict UBSan (with `-pedantic-errors` on the Wave 4 and ATQ/Feynman verifiers), and runs `src/verify.py` and `src/verify_atq_frontier.py` under `python3 -I -O`.

See [docs/clifford_t_atq_frontier.pdf](docs/clifford_t_atq_frontier.pdf) for the ATQ/Feynman concrete circuit frontier report, and [docs/tcount_wave3_note.pdf](docs/tcount_wave3_note.pdf) and [docs/tcount_wave4_note.pdf](docs/tcount_wave4_note.pdf) for earlier Wave 3–4 proofs.

## License

MIT License — see [LICENSE](LICENSE).
