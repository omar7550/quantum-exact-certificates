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

## Verification

Requires only `python3` (3.11+ / 3.12, pure standard library) and a C11 compiler (`gcc`, `cc`, or `clang`):

```bash
./verify.sh
```

`./verify.sh` verifies all file SHA-256 `CHECKSUMS`, compiles all four C11 sources under `-std=c11 -O3 -Wall -Wextra -Werror -DNDEBUG -fsanitize=undefined -fno-sanitize-recover=all -pthread`, and runs `python3 -I -O src/verify.py` to independently check every AG multiplier witness (full exact 3-tensor contraction + seeded $\mathbb{Z}/8\mathbb{Z}$ phase oracle), the 95-factor ATQ witness (+ 3 negative tamper controls), all wrapped-cycle $n = 5..100$ tensors + live strict-UBSan C11 exclusions for $C_6, C_7, C_8$, degree-3 algebra witnesses, and all 42/42 pure-integer Farkas certificates from scratch.

See [docs/tcount_wave3_note.md](docs/tcount_wave3_note.md) for full mathematical statements, proofs, and prior-art provenance.

## License

MIT License — see [LICENSE](LICENSE).
