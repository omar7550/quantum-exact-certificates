# Exact Dual-Prover Weight-3 Gauge CSS Subsystem qLDPC Frontier

Self-contained exact-arithmetic certificate bundle for **20 CSS subsystem qLDPC codes** (`8` exact-certified baselines — `6` directly published instances plus `2` track-instantiated baselines of published recipes — and `12` mutually non-dominated new strictly weight-3 gauge **Weight-3 Group-Algebra Subsystem Lifted Product (W3SLP)** codes across `n = 45..192`, `k = 8..26`, exact dressed distances `d_dressed = 4..8`, and exact bare distances `d_bare = 4..9`).

All four exact distances `(d_X^dressed, d_Z^dressed, d_X^bare, d_Z^bare)` across all 20 codes are **100% dual-prover exact-certified** via:
1. **Engine 1 (`scripts/certify_weight3_subsystem_exact.c`):** Strict ISO C11 + non-recovering UBSan prover (`80/80` consecutive `1..exact_d` complete sectors, plus orbit-disabled `--sym-mode 0` differential cross-checks).
2. **Engine 2 (T. Keller's pinned unmodified `exactB.c`, MIT, `--threads 1` + UBSan):** `160/160` single-threaded runs (`80` lower-bound negatives + `80` positive `WORD` witnesses) matching Engine 1 with zero discrepancies.

## Headline Certified Codes

| Code ID | Group | Parameters | `w_G` | `deg_G` | `w_S` (min..max) | `d_dressed` | `d_bare` | `k d_dressed^2 / n` | Fold `H` |
| :--- | :--- | :--- | ---: | ---: | ---: | :---: | :---: | ---: | :---: |
| `W3SLP_Q8_72` | `Q_8` | `[[72, 10, g=28]]` | 3 | 4 | `16..18` | `(6, 6)` | `(6, 6)` | `5.000` | yes |
| `W3SLP_C12_192` | `C_12` | `[[192, 16, g=96]]` | 3 | 6 | `24..27` | `(8, 8)` | `(9, 9)` | `5.333` | yes |
| `W3SLP_C7_175` | `C_7` | `[[175, 13, g=88]]` | 3 | 6 | `21..29` | `(8, 8)` | `(9, 9)` | `4.754` | yes |
| `W3SLP_C21_189` | `C_21` | `[[189, 26, g=77]]` | 3 | 4 | `18..46` | `(6, 6)` | `(6, 6)` | `4.952` | no |
| `W3SLP_C13_117` | `C_13` | `[[117, 16, g=49]]` | 3 | 4 | `18..24` | `(6, 6)` | `(6, 6)` | `4.923` | no |

See [`docs/weight3_subsystem_qldpc_frontier_note.pdf`](./docs/weight3_subsystem_qldpc_frontier_note.pdf) for the complete 20-code frontier tables, mathematical construction, center-weight tradeoffs, literature provenance ledger, and cryptographic SHA-256 digests.

## Quick Verification

```bash
./verify.sh
```

Or run individual checks directly:

```bash
sha256sum -c --strict CHECKSUMS.sha256
uv run --python 3.12 python -O -W error scripts/weight3_subsystem_certify.py verify
uv run --python 3.12 python -O -W error scripts/render_weight3_subsystem_note.py --check
uv run --python 3.12 --with pytest pytest -v -W error tests/test_weight3_subsystem_qldpc.py
```

For full live source-staged dual-prover distance replay (`certify`, ~18s):

```bash
uv run --python 3.12 python -O -W error scripts/weight3_subsystem_certify.py certify --exactb-source /path/to/exactB.c --threads 4
```

## License

MIT — see [`LICENSE`](./LICENSE).
