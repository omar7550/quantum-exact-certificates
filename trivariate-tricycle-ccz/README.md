# Trivariate Tricycle (TT) CSS qLDPC Frontier with Constant-Depth Transversal CCZ

Self-contained, offline-verifiable package certifying **11 reproduced published baselines** (`arXiv:2508.08191v3` & `arXiv:2508.10714v2`) and **8 pairwise mutually non-dominated Trivariate Tricycle (TT) CSS qLDPC frontier codes** (`n = 72..276`, `d_Z = 4..8`, `d_X = 7..34`) equipped with exact local Z-metacheck syndrome redundancy (`M_Z H_Z = 0 mod 2`, `rank(M_Z) = 20..91`) and exact-verified constant-depth physical CCZ circuits across three code copies (`K_CCZ = 2..3` greedy lower bound on parallel decoupled logical CCZ gates when remaining logical qubits are initialized to `|0>`).

Every `(d_X, d_Z)` pair across all 19 codes is 100% dual-prover exact-certified by:
1. **Engine 1 (`scripts/certify_tt_ccz_exact.c`):** Strict ISO C11 + UBSan parallel indecomposable-cluster branch-and-bound prover with verified automorphism orbit reduction, exact XOR unit propagation, and stabilizer-majority pruning.
2. **Engine 2 (pinned unmodified `exactB.c`):** T. Keller's independent solver (`commit 2a15e549f6f4`, SHA-256 `e793e5b34eb60098...`) across all **76/76 runs** (`Z` and `X` sectors at `W = d - 1` `none` and `W = d` `yes`, `all_agree = true`).

## Certified New Frontier (`8` Mutually Non-Dominated Records)

| Code ID | Type | Group | `[[n, k, (d_X, d_Z)]]` | `(w_X, w_Z)` | `rank(M_Z)` | Regen. CCZ Depth | `K_CCZ` (0-init cond.) | `k d^2 / n` | `k d_X d_Z / n` | vs 3DTC (`n_TC / n`) |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `tt_72_12_7_4` | `4-4-2` | `C_24` | `[[72, 12, (7, 4)]]` | `(10, 8)` | `20` | `16` (deg `16`) | `3` | `8/3` (`2.667`) | `14/3` (`4.667`) | `10.667x` |
| `tt_84_9_7_5` | `4-4-2` | `C_28` | `[[84, 9, (7, 5)]]` | `(10, 8)` | `25` | `32` (deg `32`) | `2` | `75/28` (`2.679`) | `15/4` (`3.750`) | `13.393x` |
| `tt_144_12_12_6` | `4-4-2` | `C_4 x C_4 x C_3` | `[[144, 12, (12, 6)]]` | `(10, 8)` | `44` | `32` (deg `32`) | `2` | `3` (`3.000`) | `6` (`6.000`) | `18.000x` |
| `tt_162_24_12_6` | `4-4-4` | `C_6 x C_3 x C_3` | `[[162, 24, (12, 6)]]` | `(12, 8)` | `46` | `128` (deg `128`) | `3` | `16/3` (`5.333`) | `32/3` (`10.667`) | `32.000x` |
| `tt_180_12_16_7` | `4-4-2` | `C_3 x C_4 x C_5` | `[[180, 12, (16, 7)]]` | `(10, 8)` | `56` | `32` (deg `32`) | `2` | `49/15` (`3.267`) | `112/15` (`7.467`) | `22.867x` |
| `tt_240_18_16_8` | `4-4-4` | `C_4 x C_4 x C_5` | `[[240, 18, (16, 8)]]` | `(12, 8)` | `74` | `128` (deg `128`) | `2` | `24/5` (`4.800`) | `48/5` (`9.600`) | `38.400x` |
| `tt_270_12_18_8` | `4-4-2` | `C_3 x C_5 x C_6` | `[[270, 12, (18, 8)]]` | `(10, 8)` | `86` | `32` (deg `32`) | `2` | `128/45` (`2.844`) | `32/5` (`6.400`) | `22.756x` |
| `tt_276_3_34_8` | `2-2-2` | `C_92` | `[[276, 3, (34, 8)]]` | `(6, 4)` | `91` | `2` (deg `2`) | `2` | `16/23` (`0.696`) | `68/23` (`2.957`) | `5.565x` |

## One-Command Offline Verification

Requires Python 3.12+, `pytest`, and `gcc` with pthreads/UBSan:

```bash
./verify.sh
```

## Full Technical Report (PDF)

- [docs/trivariate_tricycle_ccz_note.pdf](docs/trivariate_tricycle_ccz_note.pdf)
