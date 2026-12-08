# Low-Ancilla Distance-Preserving CSS Code Surgery Gadgets for IBM Gross `[[144,12,12]]` & Bivariate Bicycle qLDPC Codes

Self-contained, zero-float, dual-prover exact-certified **Super-Vertex Quotient Gauging** CSS code surgery gadgets for weight-6 IBM Bivariate Bicycle (BB) qLDPC codes.

## Highlights

- **IBM Gross `[[144,12,12]]` → `[[147,11,(12,12)]]` (single-logical `Z` and `X`; certified upper bound `n_anc = 3` vs. analytic LB `≥ 2`):** All four canonical Gross logicals — primed `Z(0, f^T)` (ZX-dual of Williamson–Yoder unprimed `X(f, 0)`), Bravyi et al. unprimed `Z(h^T, g^T)`, Cross et al. `Z(r, s)`, and ZX-dual primed `X(g, h)` — are measured with **`n_anc = 3` ancilla data qubits** and **`6` total additional qubits** (`w = (7, 6)` or `(6, 7)`, `deg_max = 7`), plus an explicit local weight-3 cycle variant (`tot_anc = 7`, `deg_max = 7`). Against single-logical published benchmarks this gives **6.00× data / 5.50× total** vs. *Tour de Gross* (`arXiv:2506.03094`: `18/33`), **7.33× / 6.83×** vs. Williamson–Yoder (`arXiv:2410.02213`: `22/41`), **6.00×–26.00×** vs. Cowtan SSIP (`arXiv:2407.09423`: `18..78`), and **115.00×** per ancilla system vs. Bravyi et al. §9.4 (`690` per system; `1,380` for two systems).
- **IBM Gross `[[144,12,12]]` → `[[154,11,(12,12)]]` (dedicated intra-code joint measurement within one 144-qubit block):** Weight-20 parity product `Z(0, f^T) · shift_(0,2)(Z(h^T, g^T))` using **`n_anc = 10` data / `16` total** (`w = (7, 7)`, `deg_max = 7`; **3.00×** below the 30-data single-operation 1-vertex floor; scope-labeled architectural comparator: *Tour de Gross* App. A.3 in-module 15-Pauli LPU `47/90`).
- **Provably globally optimal constructions:** `[[72,12,6]] → [[72,11,(6,6)]]` (`n_anc = 0`, `1` added check, `w = (6, 6)`, `deg = 7`) and `[[108,8,10]] → [[109,7,(10,10)]]` (`n_anc = 1`, `tot = 3`, `w = (7, 6)`, `deg = 7`, matching `n_anc ≥ 1` for `w_Z' < 10`).
- **Additional IBM BB codes:** Direct single-logical improvement on Swaroop et al. `BB_1 [[98,6,12]] → [[101,5,(12,12)]]` `Z_3` (`17 → 3` data, `35 → 6` total at `w = (7, 6)`, `deg = 7`) and `[[90,8,10]] → [[93,7,(10,10)]]` (`n_anc = 3`, `tot = 6`).
- **Dual-prover exact certification:** All 15 codes (`30/30` sectors) certified by strict ISO C11+UBSan `scripts/certify_css_surgery_exact.c` AND unmodified pinned single-threaded UBSan `exactB.c` (`60/60` runs + `30/30` live validated `WORD` witnesses).

## Contents

- [`docs/css_surgery_bb_note.pdf`](./docs/css_surgery_bb_note.pdf) — Full technical note (PDF)
- [`data/css_surgery_bb/`](./data/css_surgery_bb) — Pinned prior-art benchmarks, dual-prover frontier certificate, `exactB` transcript + 30 `WORD` witnesses, and 15 canonical ASCII input matrices
- [`scripts/`](./scripts) — Strict ISO C11 exact prover, zero-float GF(2) surgery library, source-staged certifier/verifier, and deterministic note renderer
- [`tests/test_css_surgery_bb.py`](./tests/test_css_surgery_bb.py) — 11-test verification, C11+UBSan differential fuzzing, TOCTOU staging, and fail-closed tamper suite
- [`verify.sh`](./verify.sh) & [`CHECKSUMS.sha256`](./CHECKSUMS.sha256) — Standalone verification script and SHA-256 manifest

## Quick Verification

```bash
./verify.sh
```

For full live source-compiled dual-prover replay (compiling both Engine 1 and SHA-256-verified `exactB.c` from staged private bytes):

```bash
uv run --python 3.12 python -O -W error scripts/css_surgery_certify.py certify --exactb-source /path/to/exactB.c
```
