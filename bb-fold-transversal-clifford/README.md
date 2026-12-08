# Bivariate Bicycle (BB) Fold-Transversal Symplectic Clifford Frontier

Self-contained, zero-float, dual-prover exact-certified fold-transversal symplectic Clifford group classification and genuine-`S+CZ` frontier for connected Bivariate Bicycle (BB / abelian 2BGA) CSS qLDPC codes.

## Headline Results

- **17 connected BB codes** (`8` published baselines + `9` mutually non-dominated new genuine-`S+CZ` fold-transversal frontier codes; `n = 72..210`, `d = 8..18`), every single distance dual-prover exact-certified on both `Z` and `X` sectors (`68/68` single-threaded UBSan `exactB.c` runs + `34/34` `WORD` witnesses agreeing with Engine 1 `scripts/certify_bb_fold_clifford_exact.c`).
- **Universal Pauli-Frame-Corrected Depth-1 `CZ_{tau_0 t}` Theorem (No Symmetry Required):** Proves every abelian BB/2BGA code admits a depth-1 Pauli frame `Z(u_t)` making `Z(u_t) U_CZ(tau_t)` stabilize every generator with exact `+1` phase and act as a full-rank alternating logical `CZ`. Lifts **IBM Gross `[[144,12,12]]`** from `|<T, H>| = 72` (Bravyi et al., Nature 2024) and `|Lambda| = 144` (Sayginel et al.) to **`230,400`** (canonical translations + `H` + 4 parity cosets) and **`460,800`** (with affine automorphisms) — a `3,200x` / `6,400x` lift.
- **Exact Correction to Eberhardt & Steffan (`arXiv:2407.03973v1` §6.2 `[[162,8,12]]`):** Confirms `ES_98 [[98,6,12]]` (`|G_ES| = 1,008` and explicit isomorphism to Swaroop et al. `BB_1`), and proves on `ES_162 [[162,8,12]]` via direct BFS and exact Schreier–Sims that `|G_ES| = 2,160` (`Sp_2(F_4) x (S_3 x S_3)`) rather than the reported `7,200`, with invariant-subspace restricted orders `120` on `ker(T_x + T_y)` (`x = y`) and `36` on `ker(T_x + T_y^{-1})` (`x = y^{-1}`). Adding Pauli-corrected `CZ_{tau_0}` lifts `ES_162` to `2,764,800` (`1,280x`).
- **Exact Genuine-`S` Criterion & 9 New Frontier Codes:** Establishes `diag(B_log) != 0 iff 1_{Fix(tau)} not in row(H_Z)` (with an explicit `9 x 5` zero-frame alternating counterexample where `1_{Fix(tau)} in row(H_Z)`), and certifies `4` weight-6 rectangular reflection-symmetric codes (including `[[210,10,16]]` with `kd^2/n = 12.190 >` Gross and `[[210,6,18]]`) plus `5` weight-8 square-symmetric codes (`[[72,14,8]]`, `[[98,8,12]]`, `[[128,10,14]]`, `[[162,10,16]]` with `kd^2/n = 15.802`, `[[200,12,16]]`), all mutually non-dominated and non-dominated by the four cited genuine-`S+CZ` baselines (`IBM_72`, `ES_98`, `ES_128_W8`, `ES_162`).

## Technical Report

- [`docs/bb_fold_transversal_clifford_frontier_note.pdf`](./docs/bb_fold_transversal_clifford_frontier_note.pdf) — Complete publication note generated deterministically from the verified certificates.

## Standalone Verification

```bash
./verify.sh
```

`./verify.sh` runs four fail-closed checks:
1. `sha256sum -c --strict CHECKSUMS.sha256`
2. `python -O -W error scripts/bb_fold_clifford_certify.py verify` (exact `GF(2)` / `Z_4` Clifford, Schreier–Sims, raw-byte inputs, and 68-run / 34-`WORD` cross-check validation)
3. `python -O -W error scripts/render_bb_fold_clifford_note.py --check` (live deterministic render and PDF artifact check)
4. `pytest -v -W error tests/test_bb_fold_clifford.py` (all 11 tests including C11+UBSan differential fuzzing, `ES_162` `(120, 36)` subspace BFS, `9 x 5` counterexample, tamper controls, and source-staging verification)

For full live source-compiled dual-prover replay against upstream pinned `exactB.c` (`SHA-256 9145a0f6...`):
```bash
python3 -O -W error scripts/bb_fold_clifford_certify.py certify --exactb-source /path/to/exactB.c
```

## License

MIT — see [`LICENSE`](./LICENSE).
