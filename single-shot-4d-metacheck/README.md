# Single-Shot 4D Quadcycle & 5-Term Abelian Metacheck CSS qLDPC Frontier

Self-contained, zero-float, dual-prover exact-certified frontier of compact, Tanner-connected **two-sided single-shot 4D quadrivariate quadcycle & 5-term abelian chain-complex CSS qLDPC codes** (`C_4 -> C_3 -> C_2 -> C_1 -> C_0` over `F_2`, with both `M_X H_X = 0` and `M_Z H_Z = 0`), alongside 9 exact-certified published single-shot baselines.

## Headline Results

- **21 Exact-Certified Single-Shot Codes (`9` published baselines + `12` mutually non-dominated new connected frontier codes):** Every data distance `(d_X, d_Z)` and every finite homological metacheck distance `(d_MX^hom, d_MZ^hom)` is independently certified by Engine 1 (`scripts/certify_single_shot_4d_exact.c`, ISO C11 + UBSan) and Engine 2 (unmodified pinned MIT-licensed `exactB.c` + UBSan, `--threads 1`, **`158/158`** runs agreeing + live `WORD` witnesses).
- **Crown Jewel `SS4D_W8_288_K12_D16`:** `[[288, 12, (16, 16)]]` (`w_stab = 8`, avg `7.50`, `w_meta = 10`, two-sided `d_M^hom = (5, 5)`, `kd^2/n = 10.667`, exact linear low-weight confinement `[4, 6, 8]`, depth-1 fold-transversal `H` and full-rank `CZ`).
- **Exact 4D Lee-Sphere Ceiling & Minimum-`n` `w_stab = 6, d_M^hom = 5` Record (`SS4D_W6_270_K6_D15`):** Proves via `|B_{l1}^4(2)| = 41` and exhaustive search across all finite abelian groups of orders `41..44` that `n = 270` (`[[270, 6, (15, 15)]]`, `d_M^hom = 5`, on `Z_3 x Z_15`) is the exact minimum block length across all finite abelian groups for connected `w_stab = 6, d_M^hom >= 5`.
- **Literature Audits & Exact Upgrades:**
  - **4-Binomial Rigidity:** Every connected non-degenerate `w_stab = 6` 4D Koszul code has rigid `beta = (1, 4, 6, 4, 1)` (`k = 6`), explaining why `MM_w6_96_12_4` and `MM_w6_288_12_8` in `arXiv:2601.18879v3` Table 2 are Tanner-disconnected.
  - **Exact Confinement Correction:** Exhaustive irreducible confinement proves exact `sigma(3) = 6` on `AMC2_108` and `AMC2_180` (correcting the heuristic `8` in `arXiv:2506.16910v3` Table 1).
  - **Exact Dual-Prover Upgrade of `Quadcycle_162` (`arXiv:2610.10731v1` Table II):** Upgrades the Stern/Monte Carlo estimate to exact `[[162, 6, (14, 14)]]` with `d_M^hom = (5, 5)`.
  - **Additional Frontier Highlights:** Explicit dual-prover exact-certified `w = 7` (`(2,2,2,3)`, `w_m = 9`) connected `k = 12` codes (`[[126,12,6]]`, `[[216,12,8]]`, `[[252,12,9]]`), compact `w = 8` codes (`[[84,12,6]]`, `[[192,24,6]]`, `[[216,12,12]]`, `[[252,12,14]]`), and metacheck-exact (`beta = (0,0,7,0,0)`) 4D lifted product `SS4D_Exact_231_K7_D7 [[231, 7, (7, 7)]]`.

## Technical Report

- [`docs/single_shot_4d_metacheck_frontier_note.pdf`](./docs/single_shot_4d_metacheck_frontier_note.pdf) — Complete publication note generated deterministically from the verified certificates.

## Standalone Verification

```bash
./verify.sh
```

`./verify.sh` runs four fail-closed checks:
1. `sha256sum -c --strict CHECKSUMS.sha256`
2. `python -O -W error scripts/single_shot_4d_certify.py verify` (exact chain complexes, Betti numbers, confinement, fold-duality, Lee-sphere theorem, raw-byte inputs & 158-run `exactB` verification)
3. `python -O -W error scripts/render_single_shot_4d_note.py --check` (live deterministic render and PDF artifact check)
4. `pytest -v -W error tests/test_single_shot_4d_metacheck.py` (all 21 tests including C11+UBSan brute-force differential fuzzing, tamper controls, and zero-float/zero-assert AST check)

For full live source-compiled dual-prover replay against upstream pinned `exactB.c` (`SHA-256 e793e5b3...`):
```bash
python3 -O -W error scripts/single_shot_4d_certify.py certify --exactb-source /path/to/exactB.c
```

## License

MIT — see [`LICENSE`](./LICENSE).
