# Quantum Exact Certificates

Consolidated repository of self-contained, exact-arithmetic quantum computing and quantum information certificates (zero-ancilla Clifford+T synthesis, Quantum MaxCut hierarchy bounds, Bell/state-discrimination facets, Grothendieck `K_G(3)` bound, quantum coloring value, and qudit triorthogonal codes). Each subdirectory preserves its full original Git history and standalone `./verify.sh`.

Larger multi-phase quantum code repositories remain standalone: [`pure-t-msd-frontier`](https://github.com/omar7550/pure-t-msd-frontier), [`qudit-msd-frontier`](https://github.com/omar7550/qudit-msd-frontier), [`low-weight-qldpc-frontier`](https://github.com/omar7550/low-weight-qldpc-frontier), [`oqp35-ame-open-cases`](https://github.com/omar7550/oqp35-ame-open-cases), [`bell-polytope-complete-facets`](https://github.com/omar7550/bell-polytope-complete-facets), and [`stabilizer-codetables-records`](https://github.com/omar7550/stabilizer-codetables-records).

**Total imported modules:** `13` · **License:** MIT · **Verification:** enter any directory and run `./verify.sh` (and `sha256sum -c --strict CHECKSUMS.sha256` where included).

| Folder | Files | `verify.sh` | Source Commit | Summary |
| :--- | ---: | :---: | :--- | :--- |
| [`bb-fold-transversal-clifford/`](./bb-fold-transversal-clifford) | 30 | yes | `97836f424e` | Exact `GF(2)`/`Z_4` fold-transversal symplectic Clifford group classification & 9-code genuine-`S+CZ` BB frontier (`17` connected BB codes, `68/68` single-threaded `exactB.c` + `34` `WORD` witnesses; universal Pauli-frame `CZ` lifting IBM Gross `72 -> 460,800`; exact `ES_162` correction `2,160` vs `7,200`; `[[210,10,16]]`, `[[210,6,18]]`, `[[162,10,16]]`, `[[200,12,16]]`, `[[72,14,8]]`) |
| [`biased-noise-clifford-qldpc/`](./biased-noise-clifford-qldpc) | 137 | yes | `d815888414` | Exact dual-prover biased-noise Clifford-deformed low-weight (`w <= 6`) BB & qLDPC frontier (`31` instances, `124` exact distances, `168/168` single-threaded `exactB.c` + `332` witnesses; Universal Pure-Pauli Dimension Conservation & Griesmer ceiling; exact `H_R` zero-gain audit on IBM Gross; `IBM_144_Gross_S3_4x3` `(56,52,48)` at zero added weight `w = 6` (`82.4%` Griesmer), `BT_W6_120_K8_D12` `(56,32,32)` (`94.9%` Griesmer), `BT_W5_36/48` `100%` Griesmer, `BT_W5_84_K6_D6` `(40,38,36)`) |
| [`coloring-game-quantum-value/`](./coloring-game-quantum-value) | 109 | yes | `74df1661b9` | Exact cyclotomic strategies, 19 rational NPA level-1+AB sum-of-squares certificates, and standalone verifier for the K_n quantum colouring game below p_th |
| [`css-surgery-bb-ancilla/`](./css-surgery-bb-ancilla) | 28 | yes | `cb1f561dc0` | Low-ancilla distance-preserving CSS code surgery gadgets for IBM Gross `[[144,12,12]]` & BB qLDPC codes (`n_anc = 3`/tot `6` single-logical on Gross, `n_anc = 10`/tot `16` intra-code joint, optimal `n_anc = 0` BB72 & `n_anc = 1` BB108, Swaroop BB98 `17->3`; 60/60 single-threaded `exactB.c` + 30 `WORD` witnesses) |
| [`exact-clifford-t-synthesis/`](./exact-clifford-t-synthesis) | 49 | yes | `e4b4d6275f` | Exact Clifford+T synthesis: AG-curve GF(2^m) multipliers, ATQ fixed-tensor records (`hamming_15_high_block8` T=95, `qcla_mod_7_block2` T=100), pre-measurement Hadamard-gadgetized `hwb8` (T=2698, h=1103), wrapped-cycle & degree-3/4 algebra optimality, and Farkas lower bounds |
| [`five-setting-bell-facets/`](./five-setting-bell-facets) | 75 | yes | `821344bef1` | Exact-arithmetic quantum bounds for the facet classes of the (2,5,3,2) Bell scenario and a five-setting nonlocal quantum behaviour with local four-setting restrictions |
| [`grothendieck-kg3-bound/`](./grothendieck-kg3-bound) | 16 | yes | `cbe8fc9787` | Exact zero-float proof and certificate establishing K_G(3) < 1.4503918 (and < 1.4505072 without Krivine's bound) on pol406 |
| [`hyperbolic-floquet-spacetime/`](./hyperbolic-floquet-spacetime) | 89 | yes | `5f7fb63bda` | Dual-prover exact instantaneous & bulk phenomenological spacetime fault-distance frontier for orientable hyperbolic Floquet dynamical measurement codes (`19` codes: `7` baselines + `12` mutually non-dominated Cayley quotients, `57` CSS ISG snapshots, `228/228` single-threaded `exactB.c` runs, `19` dual-prover spacetime DEMs; certified `H144` `-1` and `H400` `-2` drops; Eisenstein `n=96,150` zero-drop `d_st=6`; strict Pareto dominance over HB `n=120,160,240`) |
| [`qmaxcut-swap-level2-sparse/`](./qmaxcut-swap-level2-sparse) | 23 | yes | `24464065d0` | Exact rational LDL^T Level-2 swap-hierarchy Quantum MaxCut non-exactness certificates on non-complete 9-vertex graphs |
| [`qudit-triorthogonal-15-1-4/`](./qudit-triorthogonal-15-1-4) | 13 | yes | `504605577d` | Certified [[15,1,4]]_7 qudit triorthogonal code, exact finite-field verifier, and pinned comparison data |
| [`single-shot-4d-metacheck/`](./single-shot-4d-metacheck) | 71 | yes | `5a15cd15c2` | Two-sided single-shot 4D quadcycle & 5-term abelian metacheck CSS qLDPC frontier (`21` exact-certified codes: `9` baselines + `12` new frontier codes, `158/158` Engine 1 + single-threaded `exactB.c` agreement; `[[288,12,(16,16)]]` `d_M=5` `kd^2/n=10.667`, provably minimum-`n` `w=6` `d_M=5` `[[270,6,(15,15)]]`, metacheck-exact `[[231,7,(7,7)]]`, exact `AMC2` `sigma(3)=6` & 4-binomial rigidity audits) |
| [`trivariate-tricycle-ccz/`](./trivariate-tricycle-ccz) | 32 | yes | `32431ecdbc` | Trivariate Tricycle (TT) CSS qLDPC constant-depth transversal CCZ frontier: 11 reproduced baselines (arXiv:2508.08191v3 & arXiv:2508.10714v2) + 8 mutually non-dominated dual-prover exact-certified records (`[[72,12,(7,4)]]` to `[[276,3,(34,8)]]`, 76/76 `exactB.c` agreement) |
| [`weiner-state-discrimination-facets/`](./weiner-state-discrimination-facets) | 36 | yes | `3d051d4266` | Zero-float exact noncommutative SOS certificates, polytope censuses, and quantum/GPT bounds for Weiner's state-discrimination profile facets (n = 3, 4, 5). |
| [`weight3-subsystem-qldpc/`](./weight3-subsystem-qldpc) | 53 | yes | `2121030416` | Exact dual-prover Weight-3 Gauge CSS Subsystem qLDPC frontier (`20` exact-certified codes: `8` baselines + `12` mutually non-dominated new strictly `w_G = 3` W3SLP codes across `n = 45..192`, `80/80` Engine 1 sectors + `160/160` single-threaded `exactB.c` runs; `W3SLP_Q8_72 [[72,10,g=28,d=6]]` `kd^2/n = 5.000`, `W3SLP_C12_192 [[192,16,g=96,d_dr=8,d_br=9]]` `kd^2/n = 5.333`, `5` exact depth-1 fold-transversal Hadamards) |

## Quick Integrity Check

```bash
# Verify SHA-256 checksums across every module containing CHECKSUMS.sha256
for f in */CHECKSUMS.sha256; do (cd "$(dirname "$f")" && sha256sum -c --strict CHECKSUMS.sha256 >/dev/null && echo "OK: $(dirname "$f")") || exit 1; done
```

## License

MIT — see [`LICENSE`](./LICENSE) and each module's directory.
