# Exact Upper Bound $K_G(3) < 1.4503918$

Zero-float, independently verifiable proof and certificate establishing new upper bounds on the order-three real Grothendieck constant $K_G(3)$ (equivalently, new lower bounds on the critical visibility $v_{\mathrm{proj}}^c = 1/K_G(3)$ of two-qubit Werner states under projective measurements).

![Certified K_G(3) < 1.4503918 Figure](figures/kg3_bound_figure.png)

---

## Main Result

Using the **exact same single cited input** as Designolle et al. (*Phys. Rev. Research* 5, 043059, 2023; "DIB23") and Pokutta (*lemmata* 2611.00009, Nov 2026) — the 406-direction finite local model on `pol406` — we prove:

$$K_G(3) \;<\; 1.4503918 \qquad\text{(Theorem 1: } L^2(\mathrm{SO}(3);\mathbb{R}^3) \text{ remainder + Krivine's bound)}$$

$$K_G(3) \;<\; 1.4505072 \qquad\text{(Theorem 2: Krivine-free 3-D pointwise deviation)}$$

| Bound on $K_G(3)$ | Method | Certified Value |
| :--- | :--- | ---: |
| Designolle et al. (*PRR* 2023), Eq. (7) | $1/(w_D \eta^2)$ | $1.4546336567\ldots$ |
| Pokutta (*lemmata* 2611.00009, Nov 2026), Thm. 3 | Rotation average, inradius-only estimates | $< 1.451263576$ |
| **Theorem 2 (this work)** | Rotation average, exact polytope means, 3-D deviation (no Krivine) | **$\le 1.4505071414$ ($< 1.4505072$)** |
| **Theorem 1 (this work)** | Rotation average, exact polytope means, $L^2$ remainder | **$\le 1.4503917197$ ($< 1.4503918$)** |
| *(Theorem 1 at $\varepsilon = 0$, exact certified vertices)* | | *$\le 1.4503887898$* |

- **Improvement over `1.451263576`:** $-8.72 \times 10^{-4}$ (Theorem 1) and $-7.56 \times 10^{-4}$ (Theorem 2).
- **New certified window:** $1.4397098 < K_G(3) < 1.4503918$, raising the certified local-model threshold for two-qubit Werner states to $v_{\mathrm{proj}}^c = 1/K_G(3) > 0.6894688$.
- **Robustness:** Both headline bounds hold for any vertex set within $\varepsilon = 10^{-6}$ of the certified rational vertices (`pol406_dib23_rational.txt`, which reproduces DIB23's published 285-digit exact $\eta^2$ digit for digit).

---

## Key Idea

Rather than bounding the Haar rotation average on $\mathrm{SO}(3)$ via worst-case inradius estimates ($\eta$) alone, we compute **exact zero-float enclosures** of the true polytope geometry of $P = \operatorname{conv}(\pm V)$ across all **1,620 certified triangular facets** (checked via exact integer determinants and Euler completeness $2n - 4 = 1620$) and all **4,860 normal-cone triangles**:

- $\alpha = \mathbb{E}_{z \sim S^2}\, h_P(z) \ge 0.9987405368955377$
- $\beta = \mathbb{E}_{z \sim S^2}\, \rho(z) \ge 0.9977261473535165$
- $\mu_2 = \mathbb{E}_{z \sim S^2}\, \rho(z)^2 \le 0.9954578660457078$

All integrals are evaluated in exact `fractions.Fraction` and outward-rounded **320-bit dyadic intervals** (`DyadicInterval`), with both sphere decompositions independently bracketing total solid angle $4\pi$ to $< 10^{-15}$.

Full mathematical writeup: [`paper/note.pdf`](paper/note.pdf).

---

## One-Command Verification (~20 Seconds, Pure Python Stdlib)

Verification requires **only Python 3.10+ (zero third-party packages, zero floats)**:

```bash
chmod +x verify.sh
./verify.sh
```

Or directly:

```bash
PYTHONPATH=src python3 scripts/certify_kg3_upper.py --check
```

Optional checks:
- Compare the stored published rationals against a downloaded copy of DIB23's supplement `DIB_23_sup.jl`:
  ```bash
  PYTHONPATH=src python3 scripts/certify_kg3_upper.py --check --supplement DIB_23_sup.jl
  ```
- Run the full test suite (requires `pytest` + `numpy`/`scipy` for floating-point cross-checks):
  ```bash
  PYTHONPATH=src pytest -q tests/test_grothendieck_kg3.py
  ```

---

## Files

- `src/qc_lab/grothendieck_kg3.py` — Zero-float `Fraction` + 320-bit `DyadicInterval` verifier & exact hull/cone integrators
- `scripts/certify_kg3_upper.py` — Certificate generator and `--check` CLI verifier (verifies all SHA-256 hashes & bounds)
- `scripts/rationalize_pol406.jl` — Verbatim `BellPolytopes.jl` v0.1.0 rationalization script
- `data/grothendieck/kg3_upper_rotation_certificate.json` — Complete exact certificate (1,620 facets, parameters, enclosures)
- `data/grothendieck/pol406.dat` & `pol406_dib23_rational.txt` — Upstream `BellPolytopes.jl` (MIT License) vertices and exact rational unit vectors
- `data/grothendieck/dib23_published_rationals.json` — Exact 285-digit $\eta^2$, $\upsilon$, and $v_0 = 173/250$ from DIB23 supplement
- `paper/note.pdf` — Complete self-contained mathematical proof note
- `figures/kg3_bound_figure.png` & `figures/make_three_options.py` — Publication-grade figure (`2880×1620`) rendered directly from the certified `pol406` vertices and 1,620 hull facets (with the 120 facets touching the inscribed sphere $\eta = 0.9967561$ highlighted)
- `tests/test_grothendieck_kg3.py` — 25 verification, tamper-resistance, and numerical cross-check tests
