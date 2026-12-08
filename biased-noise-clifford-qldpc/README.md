# Exact Dual-Prover Biased-Noise Clifford-Deformed Low-Weight (w <= 6) Bivariate Bicycle & qLDPC Frontier

Self-contained exact-arithmetic certificate bundle for **31 stabilizer code instances** (`124` exact dual-prover certified distances across unbiased `d_Pauli` and pure-Pauli `(d_Z^bias, d_X^bias, d_Y^bias)` at **zero added check weight `w <= 6`** and **zero added physical qubits**):
- `11` exact-certified biased-noise & CSS baselines (`XZZX` toric `3x4/5x5/5x6`, Roffe twisted `12/30`, Romanesco `w = 6` `36/108`, IBM BB `72/90/108/144` CSS),
- `4` exact IBM BB uniform block-`H_R` failure audits (`IBM_72/90/144`: zero gain; `IBM_108`: `1.20x` only),
- `2` IBM BB `1x2` pure-Hadamard breakthroughs (`IBM_72` `(16,16,6)` and `IBM_144_Gross` `(32,32,12)`),
- `4` flagship 2-stage `S_3`-coset-lifted IBM BB deformations (`IBM_72/90/108/144`), and
- `10` new compact `w = 5` (`5` codes) and `w = 6` (`5` codes) bias-tailored qLDPC constructions.

All 124 exact distances are independently dual-prover certified via Engine 1 (`scripts/certify_biased_noise_qldpc_exact.c`, ISO C11 + non-recovering UBSan, `--mode css|enum|pauli`) and Engine 2 (T. Keller's pinned unmodified MIT `exactB.c`, `--threads 1` + UBSan, **168/168** agreeing runs plus independent exact Python reverse-pivot quotient and Pauli meet-in-the-middle replays, **332** independently verified witnesses).

## Headline Certified Codes

| Code ID | Group | `w` | `[[n, k, d_Pauli]]` | Exact `(d_Z, d_X, d_Y)` | `d_Z / d` | `v_inf^Z` | Classical Griesmer (`Z`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `IBM_144_Gross_S3_4x3` | `Z_12 x Z_6` | 6 | `[[144, 12, 12]]` | `(56, 52, 48)` | `4.67x` | `4.667` | `82.4% of 68` |
| `BT_W6_120_K8_D12` | `Z_60` | 6 | `[[120, 8, 12]]` | `(56, 32, 32)` | `4.67x` | `3.733` | `94.9% of 59` |
| `BT_W5_84_K6_D6` | `Z_42` | 5 | `[[84, 6, 6]]` | `(40, 38, 36)` | `6.67x` | `2.857` | `97.6% of 41` |
| `BT_W5_36_K4_D5` | `Z_18` | 5 | `[[36, 4, 5]]` | `(18, 12, 15)` | `3.60x` | `2.000` | `100.0% of 18` |
| `BT_W5_48_K4_D7` | `Z_24` | 5 | `[[48, 4, 7]]` | `(24, 20, 16)` | `3.43x` | `2.000` | `100.0% of 24` |
| `BT_W5_96_K4_D10` | `Z_48` | 5 | `[[96, 4, 10]]` | `(48, 32, 40)` | `4.80x` | `2.000` | `96.0% of 50` |
| `BT_W6_84_K10_D6` | `Z_42` | 6 | `[[84, 10, 6]]` | `(33, 28, 28)` | `5.50x` | `3.929` | `82.5% of 40` |

See [`docs/biased_noise_qldpc_frontier_note.pdf`](./docs/biased_noise_qldpc_frontier_note.pdf) for the complete 31-instance tables, Universal Pure-Pauli Dimension Conservation & Griesmer Ceiling theorem, explicit polynomials & periodic Clifford tiles, literature provenance, and SHA-256 digests.

## Quick Verification

```bash
./verify.sh
```

Or run individual checks directly:

```bash
sha256sum -c --strict CHECKSUMS.sha256
uv run --python 3.12 python -O -W error scripts/biased_noise_qldpc_certify.py verify
uv run --python 3.12 python -O -W error scripts/render_biased_noise_qldpc_note.py --check
uv run --python 3.12 --with pytest pytest -v -W error tests/test_biased_noise_qldpc.py
```

## License

MIT — see [`LICENSE`](./LICENSE).
