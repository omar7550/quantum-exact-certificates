# Dual-Prover Exact Instantaneous & Spacetime Fault-Distance Certification for Hyperbolic Floquet Dynamical Measurement Codes

Exact zero-float certification bundle and new finite-group Cayley quotient frontier for **orientable 3-face-colorable trivalent hyperbolic Floquet dynamical measurement codes** using **weight-2 two-qubit Pauli checks only** under the 6-round CSS schedule `rX -> gZ -> bX -> rZ -> gX -> bZ`.

## Key Certified Results

Across **19 orientable hyperbolic Floquet codes** (`7` reproduced published baselines from Fahimniya et al. `arXiv:2309.10033v4` and Higgott & Breuckmann `arXiv:2308.03750v2` + `12` mutually Pareto non-dominated finite-group Cayley quotients, `57` CSS instantaneous stabilizer snapshots, `228/228` single-threaded UBSan `exactB.c` runs + `114` live `WORD` witnesses, and `19` dual-prover infinite-time bulk phenomenological spacetime DEM proofs + open-boundary circuit simulations):

- **Certified 6-round CSS phenomenological spacetime distance drops on Fahimniya et al. `{8,3}` lattices:** `H144 [[144,20]]` drops by **`-1`** (`d_ISG = 6`, exact `d_spacetime = 5` via 4 data faults + 1 `bX` outcome flip flipping `11/20` logicals in signed projective simulation), and `H400 [[400,52]]` drops by **`-2`** (`d_ISG = 8`, exact `d_spacetime = 6`).
- **Eisenstein mixed-hyperbolic zero-drop `d_ISG = d_spacetime = 6` at 96 & 150 qubits:** `rec_Z4sq_C3_n96_k6_668` (`[[96,6]]`, `6.6.8`) achieves exact `d_ISG = d_spacetime = 6` (`4.17x` fewer qubits than `H400`, `2.50x` fewer than reconstructed HB `4.8.10 n = 240` under the matched 6-round CSS bulk model); `rec_Z5sq_C3_n150_k12_6610` (`[[150,12]]`, `6.6.10`) doubles `k` to `12` at zero drop.
- **Strict Pareto dominance over all 3 reconstructed HB baselines (`n = 120, 160, 240`)** under the matched 6-round CSS bulk model, plus `rec_S4_n48_k6_688` (`[[48,6]]`, `d_ISG = d_st = 4`) and `rec_SL25_n240_k62_101020` (`[[240,62]]`, `k d_st^2 / n = 4.13`).

## Publication Report

- Compiled technical report (PDF): [`docs/hyperbolic_floquet_spacetime_frontier_note.pdf`](./docs/hyperbolic_floquet_spacetime_frontier_note.pdf)

## One-Command Verification

```bash
./verify.sh
```

Live exhaustive C11+UBSan replay (Engine 1 CSS + Engine 1 Spacetime + T. Keller's pinned MIT `exactB.c` @ `2a15e549f6f4`, SHA-256 `e793e5b34eb60098f9ff72d02f6608e4a7f5975fc8e4f02ada8b5213ad0ae1a1`) is supported via:

```bash
uv run --python 3.12 python -O -W error scripts/hyperbolic_floquet_certify.py certify --exactb-source /path/to/exactB.c
```

## License

MIT
