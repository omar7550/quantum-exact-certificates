# An exact upper bound $K_G(3) < 1.4503918$ from the published 406-direction local model

## 1. Result

For a real matrix $M$ write $C(M)=\max_{a,b\in\{\pm1\}} a^{\mathsf T}Mb$ and let $Q_d(M)$ be the maximum of $F(x,y)=\sum_{ij}M_{ij}\langle x_i,y_j\rangle$ over unit vectors of $\mathbb R^d$. The order-three real Grothendieck constant is $K_G(3)=\sup_M Q_3(M)/C(M)$; its inverse is the critical visibility of two-qubit Werner states under projective measurements (Acín, Gisin and Toner 2006).

**Theorem.** Assume the finite local model of Designolle, Iommazzo, Besançon, Knebel, Gelß and Pokutta (PRR 5, 043059, 2023; "DIB23"): for their 406 unit Bloch vectors $v'_x$, the matrix $w_D(\langle v'_x,v'_y\rangle)_{x,y}$ is local, where $w_D=(173/250)/(1+\sqrt\upsilon)$ and $\upsilon$ is the exact rational of their supplement. Then

$$
K_G(3) \;<\; 1.4503918 \qquad\text{and, without Krivine's bound,}\qquad K_G(3) \;<\; 1.4505072 .
$$

Both are strict improvements on the previous record $K_G(3)<1.451263576$ (Pokutta, lemmata 2611.00009, Theorem 3), which rests on the same finite model. The finite model is the only cited input, exactly as in 2611.00009 and in DIB23's own bound $1.4546$; its explicit decomposition is available from the DIB23 authors on request. The theorem tolerates any vertex set within $10^{-6}$ of the certified one (Section 4).

| Bound on $K_G(3)$ | Method | Value |
|---|---|---:|
| DIB23 (2023), Eq. (7) | $1/(w_D\eta^2)$ | $1.4546336567\ldots$ (replayed exactly) |
| Pokutta (2611.00009), Thm. 3 | rotation average, inradius only | $1.4512635752\ldots < 1.451263576$ (replayed exactly) |
| **This note, Thm. 2** | rotation average, exact means, 3-D deviation | $\le 1.4505071414$, claim $< 1.4505072$ |
| **This note, Thm. 1** | rotation average, exact means, $L^2$ remainder | $\le 1.4503917197$, claim $< 1.4503918$ |
| (Thm. 1 with the exact certified vertices, $\varepsilon=0$) | | $\le 1.4503887898$ |

The improvement over 1.451263576 is $8.72\times10^{-4}$ (Theorem 1) and $7.56\times10^{-4}$ (Theorem 2). The best published lower bound is $K_G(3)>1.4397098471655953$ (2611.00009), so the certified window is now $(1.4397098,\,1.4503918)$. The bound $K_G(3)\le1.44705$ attributed to unpublished work of Porto et al. (quoted by Márton et al., arXiv:2611.22893) is stronger, but no proof is available to check.

## 2. The finite model on the polytope

Let $V=\{v_1,\dots,v_{406}\}$ be the certified rational unit vectors (`data/grothendieck/pol406_dib23_rational.txt`) and $P=\operatorname{conv}(\pm V)$. Write $h_P(z)=\max_{p\in P}\langle p,z\rangle$ for the support function, $\rho(z)=\max\{t:tz\in P\}$ for the radial function, $\eta=\min_{|z|=1}h_P(z)$ for the inradius, and $\mathbb E$ for the average over the uniform probability measure $\sigma$ on $S^2$. Define the three means

$$
\alpha=\mathbb E\,h_P(z),\qquad \beta=\mathbb E\,\rho(z),\qquad \mu_2=\mathbb E\,\rho(z)^2 .
$$

**Finite model on the hull** (2611.00009, Eq. (6)). If $w(\langle v'_x,v'_y\rangle)$ is local and $P'=\operatorname{conv}(\pm V')$, then $\sum_{ij}M_{ij}\langle p_i,q_j\rangle\le C(M)/w$ for every real $M$ and all $p_i,q_j\in P'$. Write each $p_i$, $q_j$ as a convex combination of the vertices $\pm v'_x$. For each choice of vertices, relabeling settings and flipping outcomes for antipodes turns the local decomposition into one of $w(\langle u_i,u'_j\rangle)_{ij}$ (the singlet sign is absorbed by flipping Bob's outcomes). Averaging over the vertex choices proves the claim.

**Equivariance lemma.** Let $R$ be Haar-distributed on $SO(3)$ and $f:S^2\to\mathbb R^3$ bounded and measurable. Then $\mathbb E_R\,R^{\mathsf T}f(Ry)=\gamma_f\,y$ with $\gamma_f=\mathbb E\langle z,f(z)\rangle$.

*Proof.* Put $u(y)=\mathbb E_R R^{\mathsf T}f(Ry)$. Haar invariance gives $u(Sy)=Su(y)$ for all $S\in SO(3)$. Rotations about $y$ then fix $u(y)$, so $u(y)=\gamma(y)y$. Equivariance makes $\gamma$ constant, and $\gamma=\langle y,u(y)\rangle=\mathbb E_R\langle Ry,f(Ry)\rangle=\mathbb E\langle z,f(z)\rangle$ because $Ry$ is uniform. $\square$

## 3. Two rotation bounds

Fix $\varepsilon\in[0,\eta)$ and suppose $|v'_x-v_x|\le\varepsilon$ for all $x$, with $|v'_x|=1$. Put $\theta=1-\varepsilon/\eta$. Define

* $a(z)=\pm v'_{x}$ when $\pm v_x$ is a vertex of $P$ maximizing $\langle\cdot,z\rangle$ (smallest index on ties, a measurable selection). Then $|a(z)|=1$ and $\langle a(z),z\rangle\ge h_P(z)-\varepsilon$.
* $b(z)=\theta\rho(z)z$.

Both maps take values in $P'$. For $a$ this is clear. For $b$, $h_{P'}(u)\ge h_P(u)-\varepsilon\ge h_P(u)-(\varepsilon/\eta)h_P(u)=h_{\theta P}(u)$ for all $u$, so $\theta P\subseteq P'$. Let $x_i,y_j$ be unit vectors attaining $Q=Q_3(M)$. For each $R$, the points $a(Rx_i),b(Ry_j)\in P'$ give $\sum_{ij}M_{ij}\langle a(Rx_i),b(Ry_j)\rangle\le C(M)/w$, hence

$$
\textstyle\sum_{ij}M_{ij}\,k(x_i,y_j)\le C(M)/w,\qquad k(x,y)=\mathbb E_R\langle a(Rx),b(Ry)\rangle .\tag{1}
$$

The means of the two maps are $\alpha_a=\mathbb E\langle a(z),z\rangle\ge\alpha-\varepsilon$ and $\beta_b=\mathbb E\langle b(z),z\rangle=\theta\beta$.

**Theorem 1 ($L^2$ remainder).** For $c_a,c_b\in(0,1]$ put
$\lambda=\theta\,(c_b(\alpha-\varepsilon)+c_a\beta-c_ac_b)$, $\sigma_a^2=1-2c_a(\alpha-\varepsilon)+c_a^2$ and $\sigma_b^2=\mu_2-2c_b\beta+c_b^2$. If $\lambda>0$, then
$$
K_G(3)\le\frac{1/w+K_G\,\sigma_a\sigma_b}{\lambda},
$$
where $K_G\le\pi/(2\ln(1+\sqrt2))$ is the real Grothendieck constant (Krivine 1979).

*Proof.* Write $a(z)=c_az+a_\perp(z)$ and $b(z)=c'_bz+b_\perp(z)$ with $c'_b=\theta c_b$. By the lemma, $\mathbb E_R\langle Rx,b_\perp(Ry)\rangle=(\beta_b-c'_b)\langle x,y\rangle$ and $\mathbb E_R\langle a_\perp(Rx),Ry\rangle=(\alpha_a-c_a)\langle x,y\rangle$. Also $\mathbb E_R\langle Rx,Ry\rangle=\langle x,y\rangle$. Hence
$$
k(x,y)=\lambda'\langle x,y\rangle+\langle\Phi(x),\Psi(y)\rangle_H,\qquad \lambda'=c_a\beta_b+c'_b\alpha_a-c_ac'_b\ge\lambda,
$$
where $H=L^2(SO(3);\mathbb R^3)$, $\Phi(x)=[R\mapsto a_\perp(Rx)]$ and $\Psi(y)=[R\mapsto b_\perp(Ry)]$. Since $Rx$ is uniform, $\|\Phi(x)\|_H^2=\mathbb E|a(z)-c_az|^2\le1-2c_a\alpha_a+c_a^2\le\sigma_a^2$. Likewise $\|\Psi(y)\|_H^2=\theta^2\,\mathbb E(\rho-c_b)^2\le\sigma_b^2$. The finitely many vectors $\Phi(x_i)/\sigma_a$ and $\Psi(y_j)/\sigma_b$ are unit vectors of a Hilbert space, so $-\sum_{ij}M_{ij}\langle\Phi(x_i),\Psi(y_j)\rangle\le\sigma_a\sigma_bQ_\infty(M)\le\sigma_a\sigma_bK_GC(M)$. Inserting this in (1) gives $\lambda Q\le\lambda'Q\le C(M)/w+K_G\sigma_a\sigma_bC(M)$, using $\lambda'\ge\lambda$ and $Q\ge0$. Dividing by $\lambda C(M)$ and taking the supremum over $M\ne0$ proves the theorem. $\square$

**Theorem 2 (three-dimensional deviation, no Krivine).** For $c_a,c_b\in(0,1]$ put $s^2=1-2c_a(\eta-\varepsilon)+c_a^2$ and $\delta=\max(\theta c_b-\theta\eta,\,1-\theta c_b)$. If $\lambda_3=\theta\,(c_b(\alpha-\varepsilon)+c_a\beta-c_ac_b)-s\delta>0$, then $K_G(3)\le1/(w\lambda_3)$.

*Proof.* This is Lemma 2 of 2611.00009 with the exact means. Take $A_R(x)=R^{-1}a(Rx)$ and $B_R(y)=R^{-1}b(Ry)$. Then $F(A_R,B_R)\le C(M)/w$ pointwise, and by the lemma $\mathbb EF(A_R,y)=\alpha_aQ$ and $\mathbb EF(x,B_R)=\beta_bQ$. Pointwise $|A_R(x)-c_ax|^2\le1-2c_a(h_P(Rx)-\varepsilon)+c_a^2\le s^2$ and $|B_R(y)-c'_by|=\theta|\rho(Ry)-c_b|\le\delta$, because $\rho\in[\eta,1]$. Rescaled, the deviations lie in the unit ball of $\mathbb R^3$, where $|F|\le Q$, so $F(A_R-c_ax,B_R-c'_by)\ge-s\delta Q$. Expanding $F$ bilinearly and taking expectations gives $(c'_b\alpha_a+c_a\beta_b-c_ac'_b-s\delta)Q\le C(M)/w$, and the coefficient is at least $\lambda_3$. $\square$

With $\alpha\ge b=(1+\eta)/2$ and $\beta\ge\eta+\eta^3(1-\eta)/4$ (the estimates of 2611.00009) and $\varepsilon=0$, Theorem 2 reproduces Pokutta's $1.451263575\ldots$. The gain comes entirely from replacing those two estimates by the exact means of $P$.

## 4. Certified parameters and numbers

All values are exact rationals in the certificate. Rounded:

| Quantity | Certified enclosure |
|---|---|
| $\eta^2$ | the published 285-digit DIB23 rational, reproduced exactly; $\eta\ge0.9967561175483381$ |
| $\alpha=\mathbb E h_P$ | $\ge 0.9987405368955377$ (bracket width $<10^{-20}$) |
| $\beta=\mathbb E\rho$ | $\ge 0.9977261473535165$ |
| $\mu_2=\mathbb E\rho^2$ | $\le 0.9954578660457078$ |
| $1/w_D=(250/173)(1+\sqrt\upsilon)$ | $\le 1.4452116423137\ldots$ |
| $K_G$ (Krivine) | $\le 1.782213978192$ |

Theorem 1 uses $\varepsilon=10^{-6}$, $c_a=124842567/125000000$ and $c_b=997726147/10^9$. These give $\lambda\ge0.9964675506$, $\sigma_a^2\le0.0025193374$, $\sigma_b^2\le4.0093\times10^{-7}$ and the value $1.4503917196\ldots$. Theorem 2 uses $\varepsilon=10^{-6}$, $c_a=961/1000$ and $c_b=499189029387/(5\cdot10^{11})\approx(1+\eta)/2$. These give $\lambda_3\ge0.9963492085$ and the value $1.4505071413\ldots$.

The choice $\varepsilon=10^{-6}$ covers any rationalization of the DIB23 directions. The certified vertices lie within $5.988\times10^{-9}$ of the float64 source, and that maximum occurs only on the two vertices of the $y=0$ meridian, where the half-angle formula is ill-conditioned; every other vertex is within $1.4\times10^{-15}$. The robustness costs $3\times10^{-6}$ in the bound.

## 5. Exact computation of the means

**Hull certificate** (`verify_hull_facets`). The 812 points $\pm V$ are distinct exact unit vectors. For each of the 1620 stored triangles $(p_1,p_2,p_3)$, put $a_F=(p_2-p_1)\times(p_3-p_1)$ and $\beta_F=\langle a_F,p_1\rangle=\det(p_1,p_2,p_3)$. Integer arithmetic checks $\beta_F>0$ and $\langle a_F,p\rangle<\beta_F$ for every other point $p$. Each triangle is therefore a facet whose plane contains exactly three points. A 3-polytope with $n$ vertices has at most $2n-4$ facets, with equality exactly when all facets are triangles ($V-E+F=2$, $2E\ge3F$). The $2\cdot812-4=1620$ certified facets are therefore all facets of $P$, and their cones partition $\mathbb R^3$. The links of the vertices are single cycles of length 5 or 6, giving $2430$ edges and $4860$ vertex–facet incidences.

**Radial means (facet cones).** On the cone over a facet $F$, the point $q=\sum_k\lambda_kp_k$ is the boundary point in direction $z=q/|q|$, so $\rho(z)=|q|$. The solid-angle element is $dS=d_F|q|^{-3}dA$, with $d_F=\beta_F/|a_F|$ and $dA=|a_F|\,d\lambda$. Hence
$$
\int_{\mathrm{cone}\,F}\rho^s\,dS=\beta_F\int_\Delta(1-y)^{(s-3)/2}d\lambda,\qquad y=1-|q|^2=2\sum_{k<l}e_{kl}\lambda_k\lambda_l,\quad e_{kl}=1-\langle p_k,p_l\rangle .
$$
Here $0\le y\le1-d_F^2<0.007$ and every coefficient is rational. The moments $m_k=\int_\Delta y^k$ follow exactly from $\int_\Delta\lambda_1^a\lambda_2^b\lambda_3^c=a!b!c!/(a+b+c+2)!$. The positive series $(1-y)^{-1}=\sum y^k$ ($s=1$), $(1-y)^{-1/2}=\sum\binom{2k}{k}4^{-k}y^k$ ($s=2$) and $(1-y)^{-3/2}=\sum(2k+1)\binom{2k}{k}4^{-k}y^k$ ($s=0$, total solid angle) are truncated at $k=8$. The tails are bounded by $c_{9}m_{9}/(1-ry_{\max})$, with $r=1$ for the first two series (coefficients nonincreasing) and $r=3/2$ for the third (coefficient ratio $\le3/2$). Then $4\pi\beta$, $4\pi\mu_2$ and $4\pi$ are the sums over all facets.

**Support mean (normal cones).** On the normal cone $N(v)$ of a vertex $v$ one has $h_P(z)=\langle v,z\rangle$. Its gnomonic image on the plane $\langle v,q\rangle=1$ is the polar facet $\operatorname{conv}\{q_F=a_F/\beta_F:F\ni v\}$, with rational corners, and $\int_{N(v)\cap S^2}\langle v,z\rangle\,dS=\int|q|^{-4}dA$. The polar facet is fanned from $v$, an interior point, in link order. On the triangle $(v,q_1,q_2)$ one has $dA=\langle v,(q_1-v)\times(q_2-v)\rangle\,d\lambda$, which is rational and checked positive, and $|q|^2=1+x$ with $x=|\lambda_1(q_1-v)+\lambda_2(q_2-v)|^2\le\max_k|q_k-v|^2<1/2$. The alternating series $(1+x)^{-2}=\sum(-1)^k(k+1)x^k$ and $(1+x)^{-3/2}=\sum(-1)^k(2k+1)\binom{2k}k4^{-k}x^k$ have decreasing terms for $x\le1/2$. By Leibniz, their partial sums of orders 9 and 8 bracket the integrals.

**Arithmetic.** All moments are evaluated in outward-rounded dyadic intervals with $2^{-320}$ resolution (`DyadicInterval`), starting from the exact rational coefficients. $\pi$ is bracketed by Machin's formula, $\pi=16\arctan\frac15-4\arctan\frac1{239}$, with partial sums of the alternating series. Square roots are bracketed by `isqrt`, and $\ln(1+\sqrt2)=2\operatorname{artanh}(\sqrt2-1)$ is bounded below by a truncated positive series. Both decompositions are checked to reproduce the total solid angle $4\pi$ within $10^{-15}$. This rules out a missing or doubly covered cone, whose solid angle is about $0.008$.

## 6. Provenance of the polytope

* `data/grothendieck/pol406.dat` is `polyhedra/pol406.dat` of BellPolytopes.jl (MIT License), identical at v0.1.0 (Feb 2023) and v0.2.3. It is a Julia-serialized $406\times3$ float64 matrix. DIB23 (Table III) uses it for the lower bound of their Eq. (4) ($m=406$, recipe Su3Su3I, $\eta\approx0.9968$).
* `scripts/rationalize_pol406.jl` is a verbatim copy of `pythagorean_approximation` from BellPolytopes.jl v0.1.0, which maps each float vector to an exact rational point of the unit sphere through rational half-angle tangents. Run with Julia 1.9.4, it writes `pol406_dib23_rational.txt` byte for byte.
* The exact squared inradius of the hull of these vertices equals the published 285-digit numerator and denominator of line 8 of the DIB23 supplement **exactly**. The certificate also stores the supplement's $\upsilon$ (line 10) and $v_0=173/250$ (line 14) in `dib23_published_rationals.json`. These are the same three rationals used by 2611.00009 (`rotation-upper/inputs.json`), and that paper's `verify.py` accepts the retrieved supplement digit for digit.

## 7. Baselines and cross-checks

* **DIB23 upper bound.** $1/(\eta^2\nu_2v_0)$ with the exact $\eta^2$ and $\upsilon$ is bracketed in $(1.45463365671869294,\,1.45463365671869295)$, matching supplement line 19 ($1.4546336567186929$).
* **2611.00009 upper bound.** The exact replay of its `verify.py` arithmetic gives $1/(w\lambda)=1.45126357522658\ldots\le1.4512635753<1.451263576$.
* **Lower-bound context** (replayed exactly during this work; the replays are not part of this certificate). DIB23's 97-setting Bell inequality: the attaining signs give $L=13921227005628453160441$, both best responses reproduce $L$, and the exact quantum value gives $Q/L=1.4366549724326636\ldots$ (the 1.4367 baseline; $C=L$ is DIB23's exact QUBO computation). The 301-row matrix $W$ of 2611.00009: the integer numerator $N$ of its archived triples ($D=10^{40}$) and the attaining Bob signing ($\|Wb\|_1=C_*$) are reproduced, giving $N/(D^2C_*)=1.43970984716559536\ldots$ ($C(W)\le C_*$ is their exhaustive C++ certificate). Its authors certify a ceiling of $1.4397119$ for that construction with the directions held fixed, so a new lower bound needs new directions and a new exhaustive classical certificate. That route was not pursued here.
* **Independent floating-point checks** (tests, not part of the certificate). The mean-width formula $\alpha=\frac1{8\pi}\sum_e|e|\,\psi_e$, with $\psi_e$ the exterior dihedral angles, agrees with the exact $\alpha$ to $4\times10^{-15}$. Monte Carlo estimates of $\alpha$, $\beta$ and $\mu_2$ agree within about one standard error.

## 8. Limits of the method

With this finite model every rotation argument is bounded below by $1/w_D=1.4452116\ldots$. A discretized Gram kernel $M_{ij}=\langle x_i,x_j\rangle$ on a fine uniform grid indicates (up to discretization error) that no argument using only $P$ can give a polytope factor much above $\alpha^2$, that is, a bound much below $1/(w_D\alpha^2)\approx1.44886$. Theorems 1–2 achieve $\lambda\approx\alpha\beta$, because one side of the rounding must stay nearly linear to control the remainder. Going beyond $1.4489$ requires a better finite local model: a larger visibility or a finer polytope.

## 9. Reproduction

```sh
uv run python scripts/certify_kg3_upper.py --check        # exact recomputation (about 20 s)
uv run pytest -q tests/test_grothendieck_kg3.py
# optional: compare the stored rationals with a downloaded copy of the PRR supplement
uv run python scripts/certify_kg3_upper.py --check --supplement DIB_23_sup.jl
# optional (Julia 1.9.4): regenerate the rational vertices
julia --startup-file=no scripts/rationalize_pol406.jl data/grothendieck/pol406.dat pol406_rational.txt
```

The facet list was found with Qhull on float copies of the vertices (`find_facets` in the generator). That search is the only floating-point step, and every facet is re-verified exactly.

## References

* A. Acín, N. Gisin, B. Toner, Grothendieck's constant and local models for noisy entangled quantum states, Phys. Rev. A 73, 062105 (2006).
* T. Vértesi, More efficient Bell inequalities for Werner states, Phys. Rev. A 78, 032112 (2008).
* F. Hirsch, M. T. Quintino, T. Vértesi, M. Navascués, N. Brunner, Better local hidden variable models for two-qubit Werner states and an upper bound on the Grothendieck constant $K_G(3)$, Quantum 1, 3 (2017).
* S. Designolle, G. Iommazzo, M. Besançon, S. Knebel, P. Gelß, S. Pokutta, Improved local models and new Bell inequalities via Frank–Wolfe algorithms, Phys. Rev. Research 5, 043059 (2023), and supplement `DIB_23_sup.jl`.
* S. Designolle, T. Vértesi, S. Pokutta, Better bounds on finite-order Grothendieck constants with applications to Bell nonlocality, Phys. Rev. A 113, 022401 (2026).
* S. Pokutta, Bounds for finite-order Grothendieck constants, lemmata 2611.00009 (2026), https://lemmata.iol.berlin/html/2611.00009.
* I. Márton, E. Bene, P. Diviánszky, T. Vértesi, Exact classical bounds of bipartite correlation Bell inequalities using improved branch-and-bound, arXiv:2611.22893 (2026).
* J.-L. Krivine, Constantes de Grothendieck et fonctions de type positif sur les sphères, Adv. Math. 31, 16–30 (1979).
