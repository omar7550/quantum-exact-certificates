> **Public Exact-Verification Release (MIT License):** `omar7550/weiner-state-discrimination-facets`.
> Status (2026-11-29): all exact sum-of-squares certificates are machine-checked with zero floating-point arithmetic by `scripts/generate_weiner_trine_cert.py --check` and `tests/test_weiner_trine_conj63.py`.

# An exact sum-of-squares proof of the trine bound $\beta_{\mathrm Q} = \tfrac{3\sqrt3}{2} - 2$ (Weiner's Conjecture 6.3)

## 1. Result

For density operators $\rho_1,\rho_2,\rho_3$ put

$$
T=\sum_{i<j}\tfrac12\lVert\rho_i-\rho_j\rVert_1,\qquad
S=\max\Bigl\{\sum_{i=1}^3\operatorname{Tr}(\rho_iM_i)\;:\;M_i\ge0,\ M_1+M_2+M_3=\mathbb 1\Bigr\},\qquad
\beta=T-S .
$$

In the notation of M. Weiner, *Classical, quantum, and general probabilistic state-discrimination profiles*, `arXiv:2609.17920v1`, $\beta=F(123)-F(12)-F(13)-F(23)$ is the only classical facet of the three-state profile polytope that quantum states can violate, and $\beta_{\mathrm Q}$ is its supremum over all triples in all finite dimensions. The paper proves $\tfrac{3\sqrt3}{2}-2\le\beta_{\mathrm Q}\le\tfrac{3\sqrt{15}-9}{4}$ and conjectures equality on the left (Conjecture 6.3), proving it for qubits and for pure states.

**Theorem.** For every triple of density operators on a Hilbert space of any dimension,
$$\beta\;\le\;\frac{3\sqrt3}{2}-2\;=\;0.5980762113533159\ldots,$$
with equality for the qubit trine. Hence $\beta_{\mathrm Q}=\tfrac{3\sqrt3}{2}-2$.

| Upper bound on $\beta_{\mathrm Q}$ | Value | Source |
|---|---:|---|
| $2/3$ | `0.666667` | `arXiv:2609.17920v1`, Theorem 6.2 |
| $(3\sqrt{15}-9)/4$ | `0.654738` | `arXiv:2609.17920v1`, Section 6.4 |
| rational certificate B of this note | `0.598076211355718` | Section 8 |
| $3\sqrt3/2-2$ (tight) | `0.598076211353316` | Sections 2 to 5 |

The proof is a degree-4 sum-of-squares identity in the group algebra of $\mathbb Z_2*\mathbb Z_2*\mathbb Z_2$ with coefficients in $\mathbb Q(\sqrt3)$. It fits in Section 4; Sections 2 and 3 explain why such an identity suffices.

## 2. Reduction to three reflections

Let $X$ be self-adjoint and trace class with $\operatorname{Tr}X=0$, and let $U=\operatorname{sgn}(X)$ be a self-adjoint unitary with $UX=|X|$ (choose either sign on $\ker X$). Then $\lVert X\rVert_1=\operatorname{Tr}(XU)$. With indices modulo 3, define the three **reflections**

$$U_k=\operatorname{sgn}(\rho_k-\rho_{k+1}),\qquad U_k=U_k^*,\quad U_k^2=\mathbb 1\qquad(k=1,2,3).$$

Then

$$
T=\tfrac12\sum_k\operatorname{Tr}\bigl((\rho_k-\rho_{k+1})U_k\bigr)=\sum_{k}\operatorname{Tr}(\rho_kc_k),\qquad c_k:=\tfrac12\,(U_k-U_{k-1}). \tag{2.1}
$$

In terms of the Helstrom projectors $P_{ij}$ (the projector onto the positive part of $\rho_i-\rho_j$): $U_1=2P_{12}-\mathbb 1$, $U_2=2P_{23}-\mathbb 1$, $U_3=\mathbb 1-2P_{13}$. The repository stores the certificate in the projectors $Q_k=\tfrac12(\mathbb 1+U_k)$, that is $(Q_1,Q_2,Q_3)=(P_{12},P_{23},\mathbb 1-P_{13})$, for which $c_1=Q_1-Q_3$, $c_2=Q_2-Q_1$, $c_3=Q_3-Q_2$.

From here on $U_1,U_2,U_3$ are **arbitrary** reflections: nothing below uses how they were obtained.

## 3. The certificate lemma, and where Yuen–Kennedy–Lax duality enters

Let $\mathcal A=\mathbb R\langle U_1,U_2,U_3\mid U_k^2=1,\ U_k^*=U_k\rangle$, the real group algebra of $\mathbb Z_2*\mathbb Z_2*\mathbb Z_2$. Reduced words (no two equal adjacent letters) form a basis, so an identity in $\mathcal A$ is a finite comparison of coefficients. Call an element *positive* if it is a combination $\sum_r\lambda_rg_r^*g_r$ with $\lambda_r>0$.

**Lemma.** Suppose $\tau_1,\tau_2,\tau_3,\sigma_1,\sigma_2,\sigma_3\in\mathcal A$ are positive, $\mu_1,\mu_2,\mu_3\in\mathbb R$, and
$$\tau_1+\tau_2+\tau_3=1,\qquad \sigma_i=\mu_i-c_i+\tau_i\quad(i=1,2,3). \tag{3.1}$$
Then $\beta\le\mu_1+\mu_2+\mu_3$ for every triple of density operators.

*Proof.* Three reflections on a Hilbert space $\mathcal H$ define a unital $*$-homomorphism $\pi:\mathcal A\to B(\mathcal H)$, and $\pi(g^*g)=\pi(g)^*\pi(g)\ge0$. So $M_i:=\pi(\tau_i)\ge0$ with $M_1+M_2+M_3=\mathbb 1$: a three-outcome POVM. Also $N_i:=\pi(\sigma_i)\ge0$. By (2.1) and (3.1),
$$T=\sum_i\operatorname{Tr}(\rho_ic_i)=\sum_i\bigl[\mu_i+\operatorname{Tr}(\rho_iM_i)-\operatorname{Tr}(\rho_iN_i)\bigr]\le\sum_i\mu_i+\sum_i\operatorname{Tr}(\rho_iM_i)\le\sum_i\mu_i+S.\qquad\blacksquare$$

*Duality.* The paper writes the optimal success through the Yuen–Kennedy–Lax / Holevo dual, $S=\min\{\operatorname{Tr}Y: Y\ge\rho_i\ \forall i\}$. The last step above then reads $\sum_i\operatorname{Tr}(\rho_iM_i)\le\sum_i\operatorname{Tr}(YM_i)=\operatorname{Tr}Y$ for every feasible $Y$, which is weak duality. So the lemma holds with either formula for $S$ and never needs strong duality. Strong duality explains why a certificate of this shape can be tight: at an optimum, $M_i$ is an optimal measurement, $Y=\sum_i\rho_iM_i$, and $\operatorname{Tr}(\rho_iN_i)=0$.

*By-product.* The POVM $M_i=\pi(\tau_i)$ is built from the three pairwise Helstrom projectors alone and always achieves success at least $T-\sum_i\mu_i$.

## 4. The certificate

Write $r=\sqrt3$ and, in $\mathcal A\otimes\mathbb Q(\sqrt3)$,

$$
\begin{aligned}
D&=U_1-U_3, & E&=U_1+U_3, & W&=U_1+U_2+U_3, & X_\pm&=r\pm D,\\
F&=1+EU_2, & V&=U_2-E, & &
\end{aligned}
$$
$$
\begin{aligned}
A&=(3+D)X_++F, & C&=(3+r)\,W-U_2X_+-X_-V,\\
B&=(3+D)X_--F, & C'&=(3-3r)\,W+U_2X_-+X_+V.
\end{aligned}
$$

Define $\mu=\tfrac{r}{2}-\tfrac23$ and

$$
\boxed{\;
\begin{aligned}
\tau_1&=\frac{(3+2r)\,X_+^2+(7-2r)\,W^2}{432}+\frac{9-4r}{3888}\bigl(3A^*A+C^*C\bigr),\\[4pt]
\sigma_1&=\frac{(44r-69)\,W^2+(68r-85)\,X_-^2+(6r-8)\,(W+U_2X_-)^*(W+U_2X_-)}{432}+\frac{9-4r}{3888}\bigl(3B^*B+C'^*C'\bigr),
\end{aligned}}
$$

and let $\tau_2,\tau_3,\sigma_2,\sigma_3$ be the images of $\tau_1,\sigma_1$ under the cyclic relabelling $U_1\to U_2\to U_3\to U_1$ (once and twice).

**Proposition.** In $\mathcal A\otimes\mathbb Q(\sqrt3)$:
$$\text{(I1)}\quad\tau_1+\tau_2+\tau_3=1,\qquad\qquad\text{(I2)}\quad\sigma_1=\mu-\tfrac12(U_1-U_3)+\tau_1 .$$

Every weight is positive, by integer comparisons: $3+2r>0$; $7>2r$ since $49>12$; $9>4r$ since $81>48$; $44r>69$ since $5808>4761$; $68r>85$ since $13872>7225$; $6r>8$ since $108>64$. $X_\pm$ and $W$ are self-adjoint, so their squares are hermitian squares, and $X_-^2=(U_2X_-)^*(U_2X_-)$. Hence all $\tau_i,\sigma_i$ are positive. The relabelling maps $c_1\to c_2\to c_3$, so (I2) gives $\sigma_i=\mu-c_i+\tau_i$ for all $i$, and the Lemma yields
$$\beta\le3\mu=\frac{3\sqrt3}{2}-2 .$$

### Equivalent fraction-free form

Collecting the terms of degree at most 2 (use $\sum_kD_k=0$ and $\sum_kD_k^2=9-W^2$ for $D_k=U_k-U_{k-1}$), (I1) and (I2) are equivalent to

$$
\begin{aligned}
\text{(I1}'\text{)}\quad&\sum_{k=1}^{3}\bigl(3A_k^*A_k+C_k^*C_k\bigr)=18\,\bigl(45+18r-W^2\bigr),\\
\text{(I2}'\text{)}\quad&3\bigl(A^*A-B^*B\bigr)+\bigl(C^*C-C'^*C'\bigr)=180r\,D+72r\,D^2+36(r-1)\,W^2+6r\,\bigl(WU_2X_-+X_-U_2W\bigr),
\end{aligned}
$$

where $A_k,C_k$ are the cyclic images of $A,C$. Useful relations for a hand check: $DE=-ED$ and $D^2+E^2=4$ (so $D^2$ is central in the algebra of $U_1,U_3$ and $X_+X_-=3-D^2=E^2-1$), $X_++X_-=2r$, and the differences in (I2$'$) are differences of squares, e.g. $A^*A-B^*B=4r\,D(3+D)^2+2r\bigl((3+D)F+F^*(3+D)\bigr)$.

### What "checked" means here

(I1) and (I2) are identities between elements with at most 46 words (reduced words of length at most 4). They are verified exactly, with no floating point, in three independent ways (Section 9): by expanding the Gram matrices in projector words, by multiplying out the nine squares in projector words, and by multiplying out the formulas of this section in reflection words with a separate implementation; (I1$'$) and (I2$'$) are checked in the last one. A hand verification is a finite, mechanical expansion; it has not been written out line by line in this note.

## 5. Tightness: the trine

Take $\rho_k=|\psi_k\rangle\langle\psi_k|$ in $\mathbb C^2$ with Bloch angles $0^\circ,120^\circ,240^\circ$ in a real plane. Then $\tfrac12\lVert\rho_i-\rho_j\rVert_1=\tfrac{\sqrt3}{2}$, so $T=\tfrac{3\sqrt3}{2}$; $Y=\mathbb 1$ dominates each $\rho_k$ and $M_k=\tfrac23\rho_k$ is a POVM with success $2$, so $S=2$ and $\beta=\tfrac{3\sqrt3}{2}-2$. The reflections $U_k$ have Bloch angles $-30^\circ,90^\circ,210^\circ$, and they generate the two-dimensional irreducible representation of the dihedral group $S_3$: $W=0$, $D=\sqrt3\,\sigma_z$, $E=-U_2$ in the basis where $\rho_1=\tfrac12(\mathbb 1+\sigma_z)$.

In this representation every inequality of the Lemma is an equality: $\pi(\tau_k)=\tfrac23\rho_k$ (the optimal measurement) and $\pi(\sigma_k)\rho_k=0$. Both statements are checked exactly in `tests/test_weiner_trine_conj63.py::test_trine_attains_the_bound_exactly`. Complementary slackness also explains the shape of the certificate: each square in $\tau_1$ annihilates $\psi_1^\perp$ and each square in $\sigma_1$ annihilates $\psi_1$ in the trine representation ($X_+\psi_1^\perp=0$, $X_-\psi_1=0$, $W=0$, and likewise $A,C$ and $B,C'$).

## 6. Remarks on generality

1. **Infinite dimensions.** Let $\rho_k$ be positive trace-class operators of trace one on any Hilbert space. $U_k=\operatorname{sgn}(\rho_k-\rho_{k+1})$ exists by the spectral theorem and (2.1) holds. $\pi(\tau_i),\pi(\sigma_i)$ are bounded positive operators, $\operatorname{Tr}(\rho N)\ge0$ for $\rho\ge0$ trace class and $N\ge0$ bounded, and $\pi(\tau_i)$ is a POVM. So $T\le3\mu+\sup_{\text{POVM}}\sum_i\operatorname{Tr}(\rho_iM_i)$, and also $T\le3\mu+\operatorname{Tr}Y$ for every trace-class $Y\ge\rho_i$. The theorem holds verbatim with $S$ defined as the supremum over POVMs or as the infimum of $\operatorname{Tr}Y$; no attainment or strong duality is used.
2. **Operator form.** For any three reflections there is a POVM $(M_k)$, given by explicit polynomials of degree 4 in them, with $\tfrac12(U_k-U_{k-1})-M_k\le\bigl(\tfrac{\sqrt3}{2}-\tfrac23\bigr)\mathbb 1$ for $k=1,2,3$.
3. **Unnormalised operators and priors.** (2.1) holds for arbitrary positive trace-class operators, and $\operatorname{Tr}\rho_k=1$ is used only in $\operatorname{Tr}(\rho_k\mu)=\mu$. So in general $T-S\le\mu\,(\operatorname{Tr}\rho_1+\operatorname{Tr}\rho_2+\operatorname{Tr}\rho_3)$. Applied to $w_k\rho_k$ this bounds the prior-weighted functional $B_w$ of Section 8 of the paper, which equals $T-S$ for the operators $w_k\rho_k$, by $\bigl(\tfrac{\sqrt3}{2}-\tfrac23\bigr)(w_1+w_2+w_3)$. This is not claimed to be sharp for unequal weights.
4. **Equality cases** are not classified here. The paper already exhibits mixed triples attaining the value.

## 7. Structure of the certificate

**Symmetry.** The $*$-automorphisms $\varrho:U_1\to U_2\to U_3\to U_1$ and $s:(U_1,U_2,U_3)\mapsto(-U_3,-U_2,-U_1)$ generate a copy of $S_3$ that permutes $(c_1,c_2,c_3)$ like the indices ($s$ fixes $c_1$ and swaps $c_2,c_3$; in projector letters $s:Q_1\mapsto1-Q_3$, $Q_2\mapsto1-Q_2$, $Q_3\mapsto1-Q_1$). Averaging any certificate over this group gives one with $\mu_1=\mu_2=\mu_3$, $\tau_k=\varrho^{k-1}(\tau_1)$, and $s$-invariant $\tau_1,\sigma_1$; only two Gram matrices remain. The certificate of Section 4 has this form ($s(D)=D$, $s(E)=-E$, $s(W)=-W$; $X_\pm,A,B$ are $s$-even and $W,U_2X_\pm,C,C'$ are $s$-odd), which the verifier reports as `s3_covariant`.

**Ranks.** With the ten words of length at most 2 as Gram basis, the Gram matrices of $\tau_k$ and $\sigma_k$ in `data/npa/weiner_trine_conj63_exact.json` all have exact rank 4 (out of 10). $\tau_1$ is listed with 4 squares (2 even, 2 odd). $\sigma_1$ is listed with 5 squares for readability; the three squares in $W$ and $U_2X_-$ span two dimensions, so its Gram matrix has rank $4=1+3$ (even plus odd), and the exact $LDL^{\mathsf T}$ of that matrix returns 4 squares with less pleasant coefficients.

**A one-parameter family.** The certificate is not unique. For a parameter $m$, replace $3+D$ by $m+D$ in $A,B$, the coefficients $3+r$ and $3-3r$ of $W$ in $C,C'$ by $m+r$ and $m-3r$, and use, with $\delta=(9-4r)/108$,
$$
\begin{aligned}
\tau_1^{(m)}&=a_mX_+^2+b_mW^2+\tfrac{\delta}{4m}A_m^*A_m+\tfrac{\delta}{12m}C_m^*C_m,\\
\sigma_1^{(m)}&=e_mW^2+f_mX_-^2+g_m\bigl(WU_2X_-+X_-U_2W\bigr)+\tfrac{\delta}{4m}B_m^*B_m+\tfrac{\delta}{12m}C_m'^*C_m',
\end{aligned}
$$
$$
a_m=\tfrac1{18}-\tfrac{\delta}{4m}(m^2+2rm+6),\quad b_m=\tfrac{48-18r-(9-4r)m}{1296},\quad
e_m=\tfrac{r-1}{18}-\tfrac{\delta}{12m}(m^2-2rm+36),\quad f_m=\tfrac{3r-2}{36}-\tfrac{\delta}{4m}(m^2-2rm+6),\quad g_m=\tfrac{r\delta}{2m}.
$$
(I1) and (I2) hold for every $m\ne0$: after multiplication by $m$ both sides are polynomials of degree at most 2 in $m$, and the identities are checked exactly at more than three values. The squares have non-negative weights exactly when $a_m,b_m\ge0$ and $\begin{pmatrix}e_m&g_m\\g_m&f_m\end{pmatrix}\succeq0$; this set of $m$ is an interval (the conditions are matrix-concave in $m$ after multiplication by $m$) and it contains $[\tfrac32,7]$ by exact checks at both ends. $m=3$ gives Section 4. The test `test_one_parameter_family_of_certificates` covers these statements.

**Exploratory observations (numerical, not reproduced by repository code).** A level-2 moment/SOS semidefinite program in three free projectors (six $10\times10$ blocks, or two after symmetrisation) returns `0.5980762113` to solver accuracy; the scout that proposed this target found the same value. After symmetry reduction and removal of the kernel directions forced by the trine, the certificates at the optimal value form a 20-dimensional affine slice of the positive semidefinite cone (exact Gauss–Jordan elimination over $\mathbb Q(\sqrt3)$: rank 20, nullity 20, in 40 coordinates); interior-point solutions have rank 8 for both Gram matrices. Random-restart Levenberg–Marquardt searches found symmetric certificates with $\operatorname{rank}T_1+\operatorname{rank}S_1=6$ for several block patterns, and none with total rank 5 among the patterns tried. No rank-6 point with coordinates in $\mathbb Q(\sqrt3)$ was found: in the three-parameter family containing Section 4, the rank-6 points tested have coordinates outside $\mathbb Q(\sqrt3)$ (integer-relation tests at 50 digits). So rank $4+4$ is the smallest rank obtained *exactly*; it is not claimed to be minimal.

## 8. Certificate B: rational numbers only

For readers who prefer not to trust arithmetic in $\mathbb Q(\sqrt3)$, the same file contains a second certificate with entries in $\mathbb Q$, verified by the repository's rational oracle `qc_lab.oracles.verify_exact_rational_psd`. It is written in the Helstrom letters $(P_{12},P_{13},P_{23})$ with the unshifted objective $c=(P_{12}+P_{13},\;P_{23}-P_{12},\;-P_{13}-P_{23})$, so it depends neither on the relabelling of Section 2 nor on the symmetry.

Construction (`scripts/generate_weiner_trine_cert.py`): every entry of certificate A is $a+b\sqrt3$ with rational $a,b$, and the identities (3.1) are linear with rational coefficients, so they remain true when $\sqrt3$ is replaced by any rational number; the convergent $3784796725797431/2185153408467161$ is used. Positivity on the kernels is restored by mixing in, with weight $10^{-12}$, an explicit positive definite certificate of the trivial bound $\beta\le3$ (Gram matrix of $1$ averaged over ten elementary decompositions such as $1=Q^2+(1-Q)^2$). The six resulting $10\times10$ matrices are positive definite, and

$$\beta\;\le\;\frac{237616049412195103991570847}{397300619721302000000000000}=0.598076211355717864\ldots,$$

which exceeds $\tfrac{3\sqrt3}{2}-2$ by $2.402\times10^{-12}$ and is below $(3\sqrt{15}-9)/4$ by `0.0566`. Both comparisons are decided with integers: $x\ge\tfrac{3\sqrt3}2-2\iff\bigl(\tfrac23(x+2)\bigr)^2\ge3$ and $x<\tfrac{3\sqrt{15}-9}4\iff(4x+9)^2<135$.

## 9. Exact verification summary

| Item | Location |
|---|---|
| Engine (standard library and `qc_lab.oracles` only; no solver, no floating point) | `src/qc_lab/npa_certificates.py` |
| Certificates A and B and the trine witness | `data/npa/weiner_trine_conj63_exact.json` |
| Deterministic, solver-free generator (`--check` reproduces the file byte for byte) | `scripts/generate_weiner_trine_cert.py` |
| Tests | `tests/test_weiner_trine_conj63.py` |
| Floating-point scout for the four-state pair facet (Section 11; not exact, not in the test suite) | `scripts/scout_four_state_pair_facet.py` |

`verify_weiner_trine_exact_certificate` checks, with exact arithmetic:

- **A:** six Gram matrices over $\mathbb Q(\sqrt3)$, symmetric and positive semidefinite by pivoted $LDL^{\mathsf T}$ with exact sign decisions (`QuadSqrt3.sign` compares $a^2$ with $3b^2$ as integers); $\tau_1+\tau_2+\tau_3=1$ and $\sigma_i=\mu_i-c_i+\tau_i$ word by word, without identifying a word with its adjoint; $\mu_1+\mu_2+\mu_3=\tfrac{3\sqrt3}2-2$ exactly; the listed weighted squares have positive weights, multiply out to the same identities, and reproduce $T_1,S_1$ entry by entry.
- **B:** six rational Gram matrices accepted by `verify_exact_rational_psd`, the same identities in the Helstrom letters, and a bound within $10^{-10}$ of the trine value and below the published bound.
- **Witness:** exact qubit states, projectors and $Y=\mathbb 1$ with $\sum_i\operatorname{Tr}(\rho_ic_i)-\operatorname{Tr}Y=\tfrac{3\sqrt3}2-2$, which lower-bounds $\beta$ for the trine.

The tests add: an expansion routine and a reflection-word algebra written independently of the engine; (I1$'$) and (I2$'$); the family of Section 7; exact evaluation at the trine and in the eight one-dimensional representations; negative controls (sign flips, moves along directions that preserve every identity but break positivity, a smaller $\mu$, a weaker but valid rational certificate, malformed input, exact sign decisions for numbers as small as $(2-\sqrt3)^{80}$); and floating-point sanity checks on random mixed triples in dimensions 2, 3, 4 with $S$ bracketed by an iterative measurement optimisation and a dual-feasible $Y$, on noisy embedded trines, and on random projector triples in dimensions 2 to 5.

Reproduce:

```
uv run python scripts/generate_weiner_trine_cert.py --check
uv run pytest -q tests/test_weiner_trine_conj63.py
```

## 10. Status and caveats

- The mathematical content is Sections 2 to 4. Its only computational input is the pair of polynomial identities (I1), (I2), checked exactly by machine in three ways but not written out by hand.
- No independent review has taken place yet; a blind audit is planned before the branch is merged.
- Prior art: on 2026-11-29 the arXiv record of `2609.17920` still had the single version v1, which states the bound as open. No other source was checked while preparing this note; the search for later proofs must be repeated before any external use.
- The observations marked exploratory in Section 7 come from scratch computations that are not part of the repository.

## 11. Outlook: the four-state pair facet (numerical scout)

Section 7 of the paper shows that the pair facets of the four-state classical polytope, such as
$$\widehat c_{12}(D)=D(234)+D(134)-D(34)-D(1234)\ \ge0,$$
are violated by a qubit family, down to $-\tfrac14$, and leaves their quantum minimum open. The method of this note applies with different free variables: a four-outcome projective measurement $\Pi_1,\dots,\Pi_4$ (a Naimark dilation of the optimal measurement for all four states) and the reflection $U=\operatorname{sgn}(\rho_3-\rho_4)$. If $\tau^A_j$ ($j=2,3,4$) and $\tau^B_j$ ($j=1,3,4$) are positive with sum $1$ each, and
$$\sigma_1=\mu_1-\Pi_1+\tau^B_1,\quad\sigma_2=\mu_2-\Pi_2+\tau^A_2,\quad\sigma_3=\mu_3-\Pi_3-\tfrac U2+\tau^A_3+\tau^B_3,\quad\sigma_4=\mu_4-\Pi_4+\tfrac U2+\tau^A_4+\tau^B_4$$
are positive, then $-\widehat c_{12}\le1+\mu_1+\mu_2+\mu_3+\mu_4$ for all states. `scripts/scout_four_state_pair_facet.py` (floating point; needs `cvxpy` and `clarabel`) reports:

- the bound $-\widehat c_{12}\le0.3431457$ at levels 2 and 3 (Gram sizes 11 and 23), with $\mu\approx(3-2\sqrt2,\;3-2\sqrt2,\;-\tfrac12,\;-\tfrac12)$; for comparison $6-4\sqrt2=0.3431457505$;
- for the qutrit family $\rho_1=|0\rangle\langle0|$, $\rho_2=|1\rangle\langle1|$, $\rho_{3,4}=\lambda|\pm\rangle\langle\pm|+(1-\lambda)|2\rangle\langle2|$: $D(34)=1+\lambda$, $D(1234)=3-\lambda$, $D(134)=D(234)=1-\lambda+\tfrac{2}{2-\lambda}$, hence $\widehat c_{12}=-\tfrac{2\lambda(1-\lambda)}{2-\lambda}$, minimised at $\lambda=2-\sqrt2$ with value $4\sqrt2-6=-0.3431457505$.

So the quantum minimum of the pair facet appears to be $4\sqrt2-6$, below the qubit example of the paper; a random-restart search over qubit quadruples (scratch computation) did not go below $-\tfrac14$. The lower bound is elementary. The upper bound is numerical only: no exact certificate has been produced, and one over $\mathbb Q(\sqrt2)$ would be the analogue of Section 4. The triple facets and the four-set facet for four states were not examined.

> **Update:** Exact machine-checked certificates for all three four-state classical facets ($\gamma_2 = 6 - 4\sqrt2$ over $\mathbb Q(\sqrt2)$, $\gamma_3 = \tfrac{3\sqrt3}{2} - 2$ over $\mathbb Q(\sqrt3)$, and pure-$\mathbb Q$ Level-1/Level-2 upper bounds $\gamma_4 \le \tfrac{99}{80} < \tfrac{361}{250} < \tfrac{5}{2}$, together with exact primal/dual witnesses and the elementary qubit proof $\gamma_{2,\text{qubit}} = \tfrac14$) are now proved and verified in `docs/weiner_4state_facets_proof_note.md` and `data/npa/weiner_4state_facets_exact.json`.
