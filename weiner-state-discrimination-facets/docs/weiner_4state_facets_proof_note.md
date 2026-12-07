> **Public Exact-Verification Release (MIT License):** `omar7550/weiner-state-discrimination-facets`.
> Status (2026-11-29): all six sum-of-squares certificates, all 33 primal–dual subset optima, and all analytic proofs are machine-checked with zero floating-point arithmetic by `scripts/generate_weiner_4state_certs.py --check` and `tests/test_weiner_4state_facets.py`.

# Exact noncommutative sum-of-squares bounds for Weiner's four-state classical profile facets ($\gamma_2$, $\gamma_3$, $\gamma_4$)

## 1. Setting and summary of results

For four states $s_1, s_2, s_3, s_4$ and every nonempty subset $H \subseteq \{1,2,3,4\}$, define the optimal unnormalised state-discrimination success

$$
D(H) \;=\; \max\Bigl\{\sum_{i\in H} e_i(s_i) \;:\; (e_i)_{i\in H}\text{ a measurement}\Bigr\}.
$$

For quantum density operators $\rho_1, \dots, \rho_4$ on a Hilbert space $\mathcal{H}$, $e_i(\rho_i) = \operatorname{Tr}(\rho_i M_i)$ with $M_i \ge 0$, $\sum_{i\in H} M_i = \mathbb{1}$, and Yuen–Kennedy–Lax / Holevo duality gives $D(H) = \min\{\operatorname{Tr} Y : Y \ge \rho_i\ \forall i \in H\}$. In the notation of M. Weiner, *Classical, quantum, and general probabilistic state-discrimination profiles*, `arXiv:2609.17920v1` (Sections 3 and 7), the classical profiles form a polytope with facets $c_B(D) \ge 0$ ($\varnothing \neq B \subseteq \{1,2,3,4\}$). Up to relabelling of the four states, exactly three facet families can be violated by quantum states. We study their maximal violations:

$$
\begin{aligned}
\gamma_2 &= -c_{12}(D)   &&= D(1234) + D(34) - D(134) - D(234),\\
\gamma_3 &= -c_{123}(D)  &&= D(124) + D(134) + D(234) - D(1234) - D(14) - D(24) - D(34) + 1,\\
\gamma_4 &= -c_{1234}(D) &&= D(1234) - \sum_{|H|=3} D(H) + \sum_{|H|=2} D(H) - 4.
\end{aligned}
$$

Denote by $\gamma_{k,\mathrm{C}}, \gamma_{k,\text{qubit}}, \gamma_{k,\text{qutrit}}, \gamma_{k,\mathrm{Q}}, \gamma_{k,\mathrm{GPT}}$ the suprema of $\gamma_k$ over classical states, qubit states ($\dim\mathcal{H}=2$), qutrit states ($\dim\mathcal{H}=3$), all quantum states (arbitrary dimension), and general probabilistic theories (GPTs, characterised by Weiner's Theorem 4.3).

| Facet | Classical | Qubit | Qutrit | All Quantum ($\gamma_{k,\mathrm{Q}}$) | GPT ($\gamma_{k,\mathrm{GPT}}$) |
|---|---:|---:|---:|---:|---:|
| $\gamma_2$ (pair) | $0$ | $\tfrac{1}{4} = 0.25$ | $6 - 4\sqrt{2} \approx 0.343146$ | **$6 - 4\sqrt{2}$ (exact)** | $1$ |
| $\gamma_3$ (triple) | $0$ | $\bigl[\tfrac{3\sqrt{3}-5}{2},\; \tfrac{1}{2}\bigr]$ ($0.098076\ldots$ attained) | $\tfrac{3\sqrt{3}}{2} - 2 \approx 0.598076$ | **$\tfrac{3\sqrt{3}}{2} - 2$ (exact)** | $1$ |
| $\gamma_4$ (quadruple) | $0$ | $\ge 2\sqrt{6} - \tfrac{8\sqrt{2}}{3} \approx 1.127743$ | $\ge 2\sqrt{6} - \tfrac{8\sqrt{2}}{3}$ | **$\bigl[2\sqrt{6} - \tfrac{8\sqrt{2}}{3},\; \tfrac{99}{80}\bigr] = [1.127743\ldots,\, 1.2375]$** | $\tfrac{5}{2} = 2.5$ |

All three facets exhibit strict hierarchy separations, and both $\gamma_2$ and $\gamma_3$ exhibit a strict qubit-to-qutrit gap (qutrits strictly beat all qubits and already achieve the dimension-independent quantum maximum).

---

## 2. General noncommutative sum-of-squares certificate lemma

Write any facet violation as

$$
\Phi \;=\; \sum_{H \in \mathrm{Pos}} D(H) - \sum_{H \in \mathrm{Neg}} D(H) + \text{const}.
$$

Fix a free product of finite projective measurements (`ProjectorAlgebra` in `src/qc_lab/weiner_four_state.py`): for each $H \in \mathrm{Pos}$, introduce $|H| - 1$ self-adjoint orthogonal projector generators $(\Pi^H_i)_{i \in H \setminus \{i_H\}}$ satisfying $(\Pi^H_i)^* = \Pi^H_i = (\Pi^H_i)^2$ and $\Pi^H_i \Pi^H_j = 0$ ($i \ne j$), with implicit last outcome $\Pi^H_{i_H} := 1 - \sum_{i \ne i_H} \Pi^H_i$. No relations are imposed between generators from distinct sets $H \in \mathrm{Pos}$, so the resulting unital $*$-algebra $\mathcal{A}$ is the free product $\bigast_{H \in \mathrm{Pos}} \mathbb{C}^{|H|}$. Reduced words (adjacent letters from distinct measurements) form a linear basis of $\mathcal{A}$, and a word is never identified with its adjoint. Set

$$
A_i \;:=\; \sum_{\substack{H \in \mathrm{Pos} \\ i \in H}} \Pi^H_i \qquad (i = 1, 2, 3, 4).
$$

**Lemma (Operator SOS Certificate).** *Suppose that in $\mathcal{A}$ there exist sums of hermitian squares $\tau^H_i$ ($H \in \mathrm{Neg}$, $i \in H$) and $\sigma_i$ ($i = 1,2,3,4$), together with real scalars $\mu_1, \dots, \mu_4$, satisfying*

$$
\sum_{i \in H} \tau^H_i \;=\; 1 \quad (H \in \mathrm{Neg}), \qquad
\sigma_i \;=\; \mu_i - A_i + \sum_{\substack{H \in \mathrm{Neg} \\ i \in H}} \tau^H_i \quad (i = 1, 2, 3, 4). \tag{2.1}
$$

*Then $\Phi(\rho_1, \dots, \rho_4) \le \text{const} + \sum_{i=1}^4 \mu_i$ for every quadruple of density operators $\rho_1, \dots, \rho_4$ on a Hilbert space $\mathcal{H}$ of any dimension.*

*Proof.* For each $H \in \mathrm{Pos}$ and any $\varepsilon > 0$, choose a POVM achieving $D(H) - \varepsilon$. By Naimark's dilation theorem (embedding $\mathcal{H}$ into a larger Hilbert space $\widetilde{\mathcal{H}}$ while replacing each $\rho_i$ by $\rho_i \oplus 0$, which leaves every $D(H)$ invariant), we may take each measurement $(\pi(\Pi^H_i))_{i \in H}$ to be projective. These define a unital $*$-homomorphism $\pi: \mathcal{A} \to B(\widetilde{\mathcal{H}})$ sending every hermitian square $g^* g$ to $\pi(g)^*\pi(g) \ge 0$. Thus $M^H_i := \pi(\tau^H_i)$ is a POVM for each $H \in \mathrm{Neg}$ and $N_i := \pi(\sigma_i) \ge 0$. Taking traces against $\rho_i \oplus 0$ and summing over $i = 1, \dots, 4$:

$$
\begin{aligned}
\sum_{H \in \mathrm{Pos}} \sum_{i \in H} \operatorname{Tr}\bigl(\rho_i \pi(\Pi^H_i)\bigr)
&= \sum_{i=1}^4 \operatorname{Tr}\bigl(\rho_i \pi(A_i)\bigr)
= \sum_{i=1}^4 \Bigl[\mu_i + \sum_{\substack{H \in \mathrm{Neg} \\ i \in H}} \operatorname{Tr}(\rho_i M^H_i) - \operatorname{Tr}(\rho_i N_i)\Bigr]\\
&\le \sum_{i=1}^4 \mu_i + \sum_{H \in \mathrm{Neg}} \sum_{i \in H} \operatorname{Tr}(\rho_i M^H_i)
\le \sum_{i=1}^4 \mu_i + \sum_{H \in \mathrm{Neg}} D(H).
\end{aligned}
$$

Adding $\text{const}$ and letting $\varepsilon \downarrow 0$ yields $\Phi \le \text{const} + \sum_{i=1}^4 \mu_i$. $\blacksquare$

**Qubit Bloch-ball geometry.** For qubit density operators $\rho_i = \frac{1}{2}(\mathbb{1} + r_i \cdot \sigma)$ with Bloch vectors $r_i \in \mathbb{R}^3$, $\|r_i\| \le 1$, a dual operator $Y = \frac{1}{2}(t\,\mathbb{1} + c \cdot \sigma)$ satisfies $Y \ge \rho_i \iff t - 1 \ge \|r_i - c\|$. Minimising $\operatorname{Tr}(Y) = t$ yields the exact identity

$$
D(H) \;=\; 1 + R(H), \qquad R(H) \;:=\; \min_{c \in \mathbb{R}^3} \max_{i \in H} \|r_i - c\|, \tag{2.2}
$$

where $R(H)$ is the radius of the smallest enclosing Euclidean ball of $\{r_i : i \in H\}$.

---

## 3. Theorem 1: The pair / submodularity facet ($\gamma_2$)

**Theorem 1.** *For $\gamma_2 = D(1234) + D(34) - D(134) - D(234)$,*

$$
0 \;=\; \gamma_{2,\mathrm{C}} \;<\; \frac{1}{4} \;=\; \gamma_{2,\text{qubit}} \;<\; 6 - 4\sqrt{2} \;=\; \gamma_{2,\text{qutrit}} \;=\; \gamma_{2,\mathrm{Q}} \;<\; 1 \;=\; \gamma_{2,\mathrm{GPT}}.
$$

*(Numerically, $6 - 4\sqrt{2} = (2 - \sqrt{2})^2 = 0.3431457505076198\ldots$.)*

### 3.1 Five-line exact $\mathbb{Q}(\sqrt{2})$ operator SOS proof of $\gamma_{2,\mathrm{Q}} \le 6 - 4\sqrt{2}$

The positive sets are $\{1,2,3,4\}$ (projective measurement $P_1, P_2, P_3, P_4 = 1 - P_1 - P_2 - P_3$) and $\{3,4\}$ (projective measurement $Q, Q_\perp = 1 - Q$), with $A_1 = P_1$, $A_2 = P_2$, $A_3 = P_3 + Q$, $A_4 = P_4 + Q_\perp$. Let

$$
c \;=\; \sqrt{2} - 1, \qquad Z \;=\; P_1 - P_2, \qquad X_a \;=\; 1 - cZ, \qquad X_b \;=\; 1 + cZ, \qquad \mu_1 = \mu_2 = c^2 = 3 - 2\sqrt{2}, \qquad \mu_3 = \mu_4 = 0.
$$

Define the two negative-set measurements for $\{1,3,4\}$ and $\{2,3,4\}$ by

$$
\begin{aligned}
\tau^{134}_1 &= 2c\, P_1, & \tau^{134}_3 &= \tfrac{1}{2}\bigl(P_3 + X_a Q X_a\bigr), & \tau^{134}_4 &= \tfrac{1}{2}\bigl(P_4 + X_a Q_\perp X_a\bigr),\\
\tau^{234}_2 &= 2c\, P_2, & \tau^{234}_3 &= \tfrac{1}{2}\bigl(P_3 + X_b Q X_b\bigr), & \tau^{234}_4 &= \tfrac{1}{2}\bigl(P_4 + X_b Q_\perp X_b\bigr).
\end{aligned}
$$

Because $P_1, P_2$ are orthogonal projectors, $Z^2 = P_1 + P_2$, and $c = \sqrt{2} - 1$ satisfies $c^2 + 2c = 1$ and $1 - 2c = c^2$, we have $X_a^2 = 1 + (c^2 - 2c)P_1 + (c^2 + 2c)P_2 = 1 + (1 - 4c)P_1 + P_2$, so

$$
\tau^{134}_1 + \tau^{134}_3 + \tau^{134}_4 \;=\; 2c\, P_1 + \tfrac{1}{2}\bigl((1 - P_1 - P_2) + 1 + (1 - 4c)P_1 + P_2\bigr) \;=\; 1,
$$

and symmetrically $\tau^{234}_2 + \tau^{234}_3 + \tau^{234}_4 = 1$. The four slacks simplify directly to hermitian squares:

$$
\begin{aligned}
\sigma_1 &= c^2 - P_1 + 2c\,P_1 = c^2(1 - P_1)^*(1 - P_1), &
\sigma_2 &= c^2 - P_2 + 2c\,P_2 = c^2(1 - P_2)^*(1 - P_2),\\
\sigma_3 &= \tfrac{1}{2}(X_a Q X_a + X_b Q X_b) - Q = c^2 (QZ)^*(QZ), &
\sigma_4 &= \tfrac{1}{2}(X_a Q_\perp X_a + X_b Q_\perp X_b) - Q_\perp = c^2 (Q_\perp Z)^*(Q_\perp Z).
\end{aligned}
$$

Every term is a sum of $1$ or $2$ hermitian squares with strictly positive weights ($2c, \tfrac{1}{2}, c^2 > 0$). By the Lemma, $\gamma_2 \le \mu_1 + \mu_2 = 2c^2 = 6 - 4\sqrt{2}$. $\blacksquare$

**One-parameter rational family and pure-$\mathbb{Q}$ certificate.** For any rational $c$ with $0 < c < \sqrt{2} - 1$, putting $w_1 = 1 - \frac{(1-c)^2}{2} > 0$, $w_2 = 1 - \frac{(1+c)^2}{2} > 0$, $\mu = \frac{(1-c)^2}{2}$ and replacing $\tau^{134}_1$ by $w_1 P_1 + w_2 P_2$ (and $\tau^{234}_2$ by $w_1 P_2 + w_2 P_1$) gives a valid exact rational SOS with $\sigma_1 = \mu(1 - P_1) + w_2 P_2$, $\sigma_2 = \mu(1 - P_2) + w_2 P_1$, $\sigma_3 = c^2 (QZ)^*(QZ)$, $\sigma_4 = c^2 (Q_\perp Z)^*(Q_\perp Z)$ and bound $(1 - c)^2$ (`gamma2_rational_family` in `src/qc_lab/weiner_four_state.py`). Choosing the continued-fraction convergent $\sqrt{2} \approx \frac{54608393}{38613965}$ ($c = \frac{15994428}{38613965}$) and mixing with weight $10^{-13}$ against the strictly positive-definite interior certificate (`interior_certificate`) yields ten $7\times 7$ full-rank positive-definite rational Gram matrices (certified by `qc_lab.oracles.verify_exact_rational_psd`) with bound

$$
\gamma_2 \;\le\; \frac{5116434540955106662890075431}{14910382930212250000000000000} \;=\; 0.343145750508385768\ldots,
$$

exceeding $6 - 4\sqrt{2}$ by only $7.66 \times 10^{-13}$.

### 3.2 Exact mixed-qutrit attainment ($\gamma_{2,\text{qutrit}} \ge 6 - 4\sqrt{2}$)

Take $\rho_1 = |0\rangle\langle 0|$, $\rho_2 = |1\rangle\langle 1|$, and $\rho_{3,4} = p\,|\pm\rangle\langle\pm| + (1-p)|2\rangle\langle 2|$ in $\mathbb{C}^3$ with $|\pm\rangle = (|0\rangle \pm |1\rangle)/\sqrt{2}$ and $p = 2 - \sqrt{2}$ (so $1 - p = \sqrt{2} - 1 = c$). Direct primal POVM and YKL dual verification (encoded and machine-checked in `data/npa/weiner_4state_facets_exact.json`) gives the exact profile:

- $D(1234) = 1 + \sqrt{2}$ (POVM $|0\rangle\langle 0|, |1\rangle\langle 1|, |2\rangle\langle 2|, 0$; dual $Y = \operatorname{diag}(1, 1, 1 - p)$),
- $D(34) = 3 - \sqrt{2}$ (POVM $|+\rangle\langle +| + |2\rangle\langle 2|,\; |-\rangle\langle -|$; dual $Y = \operatorname{diag}(p, p, 1 - p)$),
- $D(134) = D(234) = 2\sqrt{2} - 1$ (duals $Y_{134} = \operatorname{diag}(1, c, c)$ and $Y_{234} = \operatorname{diag}(c, 1, c)$).

Hence $\gamma_2 = (1 + \sqrt{2}) + (3 - \sqrt{2}) - 2(2\sqrt{2} - 1) = 6 - 4\sqrt{2}$. Moreover, evaluating the closed-form SOS certificate of Section 3.1 on the optimal projective measurements satisfies exact complementary slackness $\pi(\sigma_i)\rho_i = 0$ for all $i \in \{1,2,3,4\}$ (`test_gamma2_qutrit_complementary_slackness`).

### 3.3 Six-line elementary Euclidean proof of $\gamma_{2,\text{qubit}} = \frac{1}{4}$

By (2.2), for any four qubit Bloch vectors $r_1, r_2, r_3, r_4$ in the unit ball $\|r_i\| \le 1$, $\gamma_2 = R(1234) + R(34) - R(134) - R(234)$. Put $R_0 := R(1234) \le 1$, $a := R(34) = \tfrac{1}{2}\|r_3 - r_4\|$, $m := \tfrac{1}{2}(r_3 + r_4)$, and let $B(c_1, R_1), B(c_2, R_2)$ be the smallest enclosing balls of $\{r_1, r_3, r_4\}$ and $\{r_2, r_3, r_4\}$, so $R_1, R_2 \ge a$.

1. By the parallelogram law on $\{c_i, r_3, r_4\}$, $\|c_i - m\|^2 + a^2 = \tfrac{1}{2}(\|c_i - r_3\|^2 + \|c_i - r_4\|^2) \le R_i^2$, so $\|c_i - m\| \le \sqrt{R_i^2 - a^2}$ for $i = 1, 2$.
2. Set $L := \|c_1 - c_2\|$. By the triangle inequality, $L \le \|c_1 - m\| + \|c_2 - m\| \le \sqrt{R_1^2 - a^2} + \sqrt{R_2^2 - a^2}$.
3. If $|R_1 - R_2| \ge L$ (say $R_1 \ge R_2 + L$), then $B(c_1, R_1) \supseteq B(c_2, R_2) \ni r_2$, so $R_0 \le R_1$ and $\gamma_2 = R_0 + a - R_1 - R_2 \le a - R_2 \le 0$.
4. Otherwise $|R_1 - R_2| < L$, which forces $L > 0$ and $R_1, R_2 > 0$ (since $R_1 = 0 \implies a = 0 \implies L \le R_2 = |R_1 - R_2|$). Set $t := \frac{L + R_2 - R_1}{2L} \in (0, 1)$, $c := (1 - t)c_1 + t c_2$, and $r_* := \frac{R_1 + R_2 + L}{2}$. Then $\|c - r_1\| \le tL + R_1 = r_*$, $\|c - r_2\| \le (1-t)L + R_2 = r_*$, and $\|c - r_j\| \le (1-t)R_1 + t R_2 \le \max(R_1, R_2) < r_*$ for $j \in \{3, 4\}$.
5. Thus $B(c, r_*)$ encloses all four points, giving $R_0 \le r_* \le x_1 + x_2$, where $x_i := \frac{R_i + \sqrt{R_i^2 - a^2}}{2} > 0$ satisfies $R_i = x_i + \frac{a^2}{4 x_i}$.
6. Writing $S := x_1 + x_2 \ge R_0 > 0$ and applying AM–HM ($\frac{1}{x_1} + \frac{1}{x_2} \ge \frac{4}{S}$),
   $$
   \gamma_2 \;=\; (R_0 - S) + a - \frac{a^2}{4}\Bigl(\frac{1}{x_1} + \frac{1}{x_2}\Bigr) \;\le\; R_0 - S + a - \frac{a^2}{S} \;=\; R_0 - \frac{3}{4}S - \frac{(a - S/2)^2}{S} \;\le\; \frac{1}{4} R_0 \;\le\; \frac{1}{4}. \qquad \blacksquare
   $$

Attainment of $\gamma_2 = \frac{1}{4}$ is achieved by Weiner's qubit family at $a = \frac{1}{2}$: Bloch vectors $(0,0,1), (0,0,-1), (\frac{1}{2},0,0), (-\frac{1}{2},0,0)$, giving $D(1234) = 2$, $D(34) = \frac{3}{2}$, $D(134) = D(234) = \frac{13}{8}$ (verified exactly in `gamma2_qubit_witness`).

### 3.4 GPT maximum ($\gamma_{2,\mathrm{GPT}} = 1$)

In any GPT, monotonicity gives $D(34) \le D(134)$ and dropping state $1$ from an optimal measurement for $\{1,2,3,4\}$ gives $D(1234) \le D(234) + 1$ (since $e_1(s_1) \le 1$). Summing yields $\gamma_2 \le 1$. Attainment of $\gamma_2 = 1$ occurs in the GPT profile polytope of Weiner Theorem 4.3 at $D(1234) = 3$, $D(34) = 2$, $D(134) = D(234) = 2$.

---

## 4. Theorem 2: The triple facet ($\gamma_3$)

**Theorem 2.** *For $\gamma_3 = D(124) + D(134) + D(234) - D(1234) - D(14) - D(24) - D(34) + 1$,*

$$
0 \;=\; \gamma_{3,\mathrm{C}} \;<\; \frac{3\sqrt{3} - 5}{2} \;\le\; \gamma_{3,\text{qubit}} \;\le\; \frac{1}{2} \;<\; \frac{3\sqrt{3}}{2} - 2 \;=\; \gamma_{3,\text{qutrit}} \;=\; \gamma_{3,\mathrm{Q}} \;<\; 1 \;=\; \gamma_{3,\mathrm{GPT}}.
$$

*(Numerically, $\frac{3\sqrt{3}-5}{2} = 0.0980762113533159\ldots$ and $\frac{3\sqrt{3}}{2} - 2 = 0.5980762113533159\ldots$.)*

### 4.1 Exact $\mathbb{Q}(\sqrt{3})$ and pure-$\mathbb{Q}$ certificates of $\gamma_{3,\mathrm{Q}} \le \frac{3\sqrt{3}}{2} - 2$

The positive sets are $\{1,2,4\}$, $\{1,3,4\}$, $\{2,3,4\}$, represented by three 3-outcome projective measurements $(A_1, A_2, A_4)$, $(B_1, B_3, B_4)$, $(C_2, C_3, C_4)$ with 6 free projector letters $(A_1, A_2, B_1, B_3, C_2, C_3)$ and last outcomes $A_4 = 1 - A_1 - A_2$, $B_4 = 1 - B_1 - B_3$, $C_4 = 1 - C_2 - C_3$. The negative sets are $\{1,2,3,4\}, \{1,4\}, \{2,4\}, \{3,4\}$ with constant $+1$.

The $\mathbb{Z}_3$-rotation $\mathrm{rot}: 1 \to 2 \to 3 \to 1$ acts on the six letters by $(A_1, A_2, B_1, B_3, C_2, C_3) \mapsto (C_2, C_3, A_2, A_1, B_3, B_1)$, reducing the 14 required SOS polynomials to **6 representative Gram matrices** (`N1` for $\tau^{1234}_1$, `N4` for $\tau^{1234}_4$, `R1` for $\tau^{14}_1$, `R1p` for $\tau^{14}_4$, `S1` for $\sigma_1$, `S4` for $\sigma_4$) over the **13-word basis**

$$
v \;=\; \bigl(1,\; A_1, A_2, B_1, B_3, C_2, C_3,\; A_1 B_1,\; A_2 C_2,\; B_1 A_1,\; B_3 C_3,\; C_2 A_2,\; C_3 B_3\bigr)
$$

consisting of $1$, the six letters, and the six length-2 products of two projectors announcing the same state.

- **Exact $\mathbb{Q}(\sqrt{3})$ certificate (`gamma_3.exact`):** With $\mu_1 = \mu_2 = \mu_3 = \frac{\sqrt{3}}{2} - \frac{2}{3}$ and $\mu_4 = -1$, all six $13\times 13$ Gram matrices over $\mathbb{Q}(\sqrt{3})$ are certified positive semidefinite by exact pivoted $LDL^{\mathsf{T}}$ (`exact_ldl` over `QuadSqrt3`), with exact ranks `N1: 10, N4: 9, R1: 12, R1p: 11, S1: 11, S4: 12`. Together with the cyclic $*$-automorphism `rot`, they satisfy all four POVM identities and all four slack identities word by word in `ProjectorAlgebra`, certifying
  $$
  \gamma_3 \;\le\; 1 + 3\Bigl(\frac{\sqrt{3}}{2} - \frac{2}{3}\Bigr) - 1 \;=\; \frac{3\sqrt{3}}{2} - 2.
  $$
- **Pure-$\mathbb{Q}$ certificate (`gamma_3.rational`):** Specialising $\sqrt{3} \mapsto \frac{3784796725797431}{2185153408467161}$ and mixing with weight $10^{-12}$ against `interior_certificate` yields six $13\times 13$ full-rank positive-definite rational Gram matrices (certified directly by `qc_lab.oracles.verify_exact_rational_psd`) with bound
  $$
  \gamma_3 \;\le\; \frac{237616049414976208329619961}{397300619721302000000000000} \;=\; 0.598076211362717864\ldots,
  $$
  exceeding $\frac{3\sqrt{3}}{2} - 2$ by $9.40 \times 10^{-12}$.

### 4.2 Exact qutrit attainment and reduction from Conjecture 6.3

Whenever $\rho_4$ has support orthogonal to $\rho_1, \rho_2, \rho_3$, we have $D(1234) = D(123) + 1$, $D(ij4) = D(ij) + 1$ ($1 \le i < j \le 3$), and $D(i4) = 2$, so $\gamma_3$ collapses identically to the three-state trine functional $\beta = T - S$:

$$
\gamma_3(\rho_1, \rho_2, \rho_3, \rho_4) \;=\; D(12) + D(13) + D(23) - D(123) - 3 \;=\; \beta(\rho_1, \rho_2, \rho_3).
$$

Taking $\rho_1, \rho_2, \rho_3$ to be the qubit trine in $\operatorname{span}\{|0\rangle, |1\rangle\}$ and $\rho_4 = |2\rangle\langle 2|$ gives $D(1234) = 3$, $D(124) = D(134) = D(234) = 2 + \frac{\sqrt{3}}{2}$, $D(14) = D(24) = D(34) = 2$, and $\gamma_3 = \frac{3\sqrt{3}}{2} - 2$ (`gamma3_qutrit_witness`). Theorem 2 thus proves that embedding an orthogonal fourth state is globally optimal for $\gamma_3$ over all four-state ensembles in arbitrary dimension.

### 4.3 Qubit separation: $\frac{3\sqrt{3}-5}{2} \le \gamma_{3,\text{qubit}} \le \frac{1}{2} < \gamma_{3,\mathrm{Q}}$

**Lower bound.** Taking $\rho_1, \rho_2, \rho_3$ to be the qubit trine (Bloch angles $0^\circ, 120^\circ, 240^\circ$ in the $x$-$z$ plane) and $\rho_4 = \frac{1}{2}\mathbb{1}$ (Bloch vector $0$) yields $D(1234) = 2$, $D(124) = D(134) = D(234) = 1 + \frac{\sqrt{3}}{2}$, $D(14) = D(24) = D(34) = \frac{3}{2}$, and $\gamma_3 = \frac{3\sqrt{3} - 5}{2}$ (verified exactly in `gamma3_qubit_witness`). Numerical Bloch-ball optimisation (`qubit_max.py`, scratch) did not exceed $\frac{3\sqrt{3}-5}{2}$, suggesting equality $\gamma_{3,\text{qubit}} = \frac{3\sqrt{3}-5}{2}$.

**Elementary proof of strict qubit–qutrit separation ($\gamma_{3,\text{qubit}} \le \frac{1}{2} < \frac{3\sqrt{3}}{2} - 2$).** By (2.2), $\gamma_3 = R(124) + R(134) + R(234) - R(1234) - R(14) - R(24) - R(34)$. Set $R_0 := R(1234) \le 1$ and $d_i := R(i4) = \frac{1}{2}\|r_i - r_4\|$, ordered without loss of generality so $d_1 \ge d_2 \ge d_3$.

1. The ball centred at $r_4$ of radius $2 d_1 = \max_{i=1,2,3}\|r_i - r_4\|$ contains all four points, so $R_0 \le 2 d_1$, i.e. $d_1 \ge \frac{1}{2} R_0$.
2. For any triangle $\{a, b, p\}$ in Euclidean space, $R(a, b, p) \le R(a, p) + R(b, p)$: if the triangle is obtuse or right, $R(a, b, p) = \max(R(a, p), R(b, p), R(a, b)) \le R(a, p) + R(b, p)$ by the triangle inequality; if it is acute with angles $\alpha, \beta, \gamma \in (0, \frac{\pi}{2})$ opposite $bp, ap, ab$, then $\alpha > \frac{\pi}{2} - \beta$ implies $R(a, p) + R(b, p) = R(a, b, p)(\sin\alpha + \sin\beta) > R(a, b, p)(\cos\beta + \sin\beta) > R(a, b, p)$.
3. Applying $R(124) \le R_0$, $R(134) \le R_0$, and $R(234) \le d_2 + d_3$ gives
   $$
   \gamma_3 \;\le\; R_0 + R_0 + (d_2 + d_3) - R_0 - d_1 - d_2 - d_3 \;=\; R_0 - d_1 \;\le\; \frac{1}{2} R_0 \;\le\; \frac{1}{2} \;<\; \frac{3\sqrt{3}}{2} - 2. \qquad \blacksquare
   $$

### 4.4 GPT maximum ($\gamma_{3,\mathrm{GPT}} = 1$)

In any GPT: (i) $D(134) \le D(1234)$ by monotonicity; (ii) $D(234) \le D(34) + 1$ by dropping state $2$; and (iii) for an optimal measurement $(e_1, e_2, e_4)$ of $\{1,2,4\}$, using $(e_1, e_2 + e_4)$ for $\{1,4\}$ and $(e_2, e_1 + e_4)$ for $\{2,4\}$ gives $D(14) + D(24) \ge e_1(s_1) + e_2(s_2) + e_4(s_4) + (e_1 + e_2 + e_4)(s_4) = D(124) + 1$. Summing (i)–(iii) yields $\gamma_3 \le 1$, attained in the GPT polytope at $D(124) = D(134) = D(234) = D(1234) = 3$, $D(14) = D(24) = D(34) = 2$.

---

## 5. Theorem 3: The quadruple facet ($\gamma_4$)

**Theorem 3.** *For $\gamma_4 = D(1234) - \sum_{|H|=3} D(H) + \sum_{|H|=2} D(H) - 4$,*

$$
0 \;=\; \gamma_{4,\mathrm{C}} \;<\; \frac{3\sqrt{3}}{2} - 2 \;\;(\text{cloned trine}) \;<\; 2\sqrt{6} - \frac{8\sqrt{2}}{3} \;\le\; \gamma_{4,\text{qubit}} \;\le\; \gamma_{4,\mathrm{Q}} \;\le\; \frac{99}{80} \;<\; \frac{361}{250} \;<\; \frac{5}{2} \;=\; \gamma_{4,\mathrm{GPT}}.
$$

### 5.1 Regular qubit tetrahedron lower bound ($1.89\times$ cloning)

Cloning one state ($\rho_4 = \rho_3$) reduces $\gamma_4(\rho_1, \rho_2, \rho_3, \rho_3) = D(12) + D(13) + D(23) - D(123) - 3 = \beta(\rho_1, \rho_2, \rho_3) \le \frac{3\sqrt{3}}{2} - 2 \approx 0.5980762$.

Much larger violations occur already for four pure qubit states forming a regular tetrahedron on the Bloch sphere:

$$
r_1 = \frac{(1, 1, 1)}{\sqrt{3}}, \qquad r_2 = \frac{(1, -1, -1)}{\sqrt{3}}, \qquad r_3 = \frac{(-1, 1, -1)}{\sqrt{3}}, \qquad r_4 = \frac{(-1, -1, 1)}{\sqrt{3}}.
$$

Working in the biquadratic tower $\mathbb{Q}(\sqrt{2}, \sqrt{3})$ (`QuadSqrt2Sqrt3`, with complex Hermitian matrices verified via exact realification $\Phi(A + iB) = \begin{pmatrix} A & -B \\ B & A \end{pmatrix}$ in `gamma4_tetrahedron_witness`), the exact discrimination profile is:

- $D(1234) = 2$ (smallest enclosing ball radius $1$),
- $D(H) = 1 + \frac{2\sqrt{2}}{3}$ for all four triples $|H| = 3$ (equilateral triangle of side $\frac{2\sqrt{6}}{3}$, circumradius $\frac{2\sqrt{2}}{3}$),
- $D(H) = 1 + \frac{\sqrt{6}}{3}$ for all six pairs $|H| = 2$ (half edge length $\frac{\sqrt{6}}{3}$).

Therefore

$$
\gamma_4(\text{tetrahedron}) \;=\; 2 - 4\Bigl(1 + \frac{2\sqrt{2}}{3}\Bigr) + 6\Bigl(1 + \frac{\sqrt{6}}{3}\Bigr) - 4 \;=\; 2\sqrt{6} - \frac{8\sqrt{2}}{3} \;=\; 1.127743319238102\ldots,
$$

which is $\frac{2\sqrt{6} - 8\sqrt{2}/3}{3\sqrt{3}/2 - 2} = 1.885618\ldots \approx 1.89\times$ the cloned-trine construction.

### 5.2 Certified pure-$\mathbb{Q}$ Level-1 and Level-2 $S_4$-symmetric upper bounds

The positive sets are $\{1,2,3,4\}$ (projectors $P_1, P_2, P_3, P_4 = 1 - P_1 - P_2 - P_3$) and all six pairs $\{i, j\}$ ($i < j$, binary projectors $Q_{ij}, 1 - Q_{ij}$, or reflections $U_{ij} = 2Q_{ij} - 1$ with $U_{ji} = -U_{ij}$). The negative sets are the four triples $\{1,2,3\}, \{1,2,4\}, \{1,3,4\}, \{2,3,4\}$, with constant $-4$.

The full symmetric group $S_4$ (generated by the transposition $t_{12} = (1\,2)$ and 4-cycle $c_{1234} = (1\,2\,3\,4)$) acts by $*$-automorphisms permuting the 12 measurement terms $\tau^H_i$ in one orbit (stabiliser $\langle(2\,3)\rangle \cong \mathbb{Z}_2$ for $\tau^{123}_1$) and the 4 slack terms $\sigma_i$ in one orbit (stabiliser $S_3$ on $\{2,3,4\}$ for $\sigma_1$). Decomposing an $S_4$-invariant polynomial basis into isotypic components reduces all 16 SOS terms to **5 rational Gram blocks**: `M_even`, `M_odd` for $\tau^{123}_1$, and `S_triv`, `S_sign`, plus three cyclic images of `S_std` for $\sigma_1$.

- **Level 1 (`gamma_4.rational_level_1`, types `PU`, total basis size $10 = 4 + 6$):** Five full-rank positive-definite rational blocks of sizes `M_even: 6, M_odd: 4, S_triv: 3, S_sign: 1, S_std: 3` with $\mu_i = \frac{1361}{1000}$, certifying
  $$
  \gamma_{4,\mathrm{Q}} \;\le\; 4\cdot\frac{1361}{1000} - 4 \;=\; \frac{361}{250} \;=\; 1.444.
  $$
- **Level 2 (`gamma_4.rational_level_2`, types `PUbC`, total basis size $46 = 4 + 6 + 12 + 24$):** Extending the basis with $U_{jk} P_i$ ($i \notin \{j,k\}$) and $U_e U_f$ (edges sharing one vertex) yields five full-rank positive-definite rational blocks of sizes `M_even: 23, M_odd: 23, S_triv: 8, S_sign: 8, S_std: 15` with $\mu_i = \frac{419}{320}$, certifying
  $$
  \gamma_{4,\mathrm{Q}} \;\le\; 4\cdot\frac{419}{320} - 4 \;=\; \frac{99}{80} \;=\; 1.2375.
  $$

Every block in both levels is certified full-rank positive definite over $\mathbb{Q}$ by `qc_lab.oracles.verify_exact_rational_psd`, cutting the gap above the tetrahedron value from $\gamma_{4,\mathrm{GPT}} - \gamma_4(\text{tet}) \approx 1.372$ down to $0.1098$ (over $92\%$ of the GPT-to-tetrahedron gap eliminated).

### 5.3 Three-line proof of $\gamma_{4,\mathrm{GPT}} = \frac{5}{2}$

1. Let $(e_1, e_2, e_3, e_4)$ attain $D(1234)$. For fixed $m \in \{1,2,3,4\}$ and each triple $H = \{1,2,3,4\} \setminus \{j\}$ containing $m$, merging $e_j$ into $e_m$ gives $D(H) \ge \sum_{i \in H} e_i(s_i) + e_j(s_m)$. Summing over the three triples $H \ni m$ gives $\sum_{H \ni m} D(H) \ge 2 D(1234) + (e_1 + e_2 + e_3 + e_4)(s_m) = 2 D(1234) + 1$. Summing over $m \in \{1,2,3,4\}$ yields $3\sum_{|H|=3} D(H) \ge 8 D(1234) + 4$, i.e. $D(1234) \le \frac{3}{8}\sum_{|H|=3} D(H) - \frac{1}{2}$.
2. Monotonicity $D(ijk) \ge D(ij)$ averaged over the three pairs in each triple and summed over all four triples yields $\sum_{|H|=3} D(H) \ge \frac{2}{3}\sum_{|e|=2} D(e)$.
3. Since $D(e) \le 2$ for each of the six pairs,
   $$
   \gamma_4 \;\le\; -\frac{5}{8}\sum_{|H|=3} D(H) + \sum_{|e|=2} D(e) - \frac{9}{2} \;\le\; \frac{7}{12}\sum_{|e|=2} D(e) - \frac{9}{2} \;\le\; \frac{7}{12}\cdot 12 - \frac{9}{2} \;=\; \frac{5}{2}. \qquad \blacksquare
   $$

Attainment of $\gamma_4 = \frac{5}{2}$ occurs in the GPT profile polytope at $D(1234) = \frac{5}{2}$ and $D(H) = 2$ for every $|H| \in \{2, 3\}$.

---

## 6. Complete certificate table

| Facet | Certificate | Field | Basis / Block Sizes | Exact Ranks | Certified Bound | Decimal | Pure-$\mathbb{Q}$ Excess / Gap |
|---|---|---|---:|---:|---:|---:|---:|
| $\gamma_2$ | `exact` | $\mathbb{Q}(\sqrt{2})$ | $7$ (10 blocks) | six $1$, four $2$ | $6 - 4\sqrt{2}$ | `0.343145750507620` | $0$ (tight) |
| $\gamma_2$ | `rational` | $\mathbb{Q}$ | $7$ (10 blocks) | all $7$ (PD) | $\frac{5116434540955106662890075431}{14910382930212250000000000000}$ | `0.343145750508386` | $7.66 \times 10^{-13}$ |
| $\gamma_3$ | `exact` | $\mathbb{Q}(\sqrt{3})$ | $13$ (6 blocks + $\mathbb{Z}_3$) | $10, 9, 12, 11, 11, 12$ | $\frac{3\sqrt{3}}{2} - 2$ | `0.598076211353316` | $0$ (tight) |
| $\gamma_3$ | `rational` | $\mathbb{Q}$ | $13$ (6 blocks + $\mathbb{Z}_3$) | all $13$ (PD) | $\frac{237616049414976208329619961}{397300619721302000000000000}$ | `0.598076211362718` | $9.40 \times 10^{-12}$ |
| $\gamma_4$ | `rational_level_1` | $\mathbb{Q}$ | $6, 4, 3, 1, 3$ (+ $S_4$) | $6, 4, 3, 1, 3$ (PD) | $361/250$ | `1.444000000000` | $\le 0.3163$ above tet. |
| $\gamma_4$ | `rational_level_2` | $\mathbb{Q}$ | $23, 23, 8, 8, 15$ (+ $S_4$) | $23, 23, 8, 8, 15$ (PD) | $99/80$ | `1.237500000000` | $\le 0.1098$ above tet. |

---

## 7. Exact verification and reproducibility

| Item | Location |
|---|---|
| Quadratic fields (`QuadSqrt2`, `QuadSqrt3`, `QuadSqrt2Sqrt3`) & exact $LDL^{\mathsf{T}}$ | `src/qc_lab/npa_certificates.py` |
| Free-product `ProjectorAlgebra` verifier, closed-form $\gamma_2$, and witness checker | `src/qc_lab/weiner_four_state.py` |
| Committed exact certificates and witnesses | `data/npa/weiner_4state_facets_exact.json` |
| Exact seed data for $\gamma_3$ and $\gamma_4$ Gram blocks | `data/npa/weiner_4state_seed.json` |
| Deterministic, solver-free generator (`--check` verifies byte-for-byte reproduction) | `scripts/generate_weiner_4state_certs.py` |
| Regression, AST hygiene, and negative-control test suite | `tests/test_weiner_4state_facets.py` |

Reproduce all exact checks:

```bash
uv run python scripts/generate_weiner_4state_certs.py --check
uv run pytest -q tests/test_weiner_4state_facets.py tests/test_weiner_trine_conj63.py tests/test_oracles.py
```

Both `src/qc_lab/weiner_four_state.py` and `src/qc_lab/npa_certificates.py` are AST-checked to contain zero floating-point literals, zero references to `float`, and zero solver or numerical library imports.

---

## 8. Open questions

1. **Exact quantum value of $\gamma_4$:** Does the regular qubit tetrahedron achieve $\gamma_{4,\mathrm{Q}} = 2\sqrt{6} - \frac{8\sqrt{2}}{3} \approx 1.127743$, or do higher-dimensional states (qutrits/ququarts) beat qubits as they do for $\gamma_2$ and $\gamma_3$? An exploratory full Level-2 SDP (76-element basis) gave $\approx 1.2368$, suggesting either a genuine higher-dimensional quantum ensemble above the tetrahedron or a Level-3 NPA gap.
2. **Exact qubit maximum of $\gamma_3$:** Prove (or refute) $\gamma_{3,\text{qubit}} = \frac{3\sqrt{3} - 5}{2}$ analytically in Bloch-ball geometry (Section 4.3 proves $\frac{3\sqrt{3}-5}{2} \le \gamma_{3,\text{qubit}} \le \frac{1}{2}$).

---

## 9. Status and caveats

- Every upper bound and witness in Theorems 1–3 is checked by exact integer/rational/quadratic-field arithmetic with zero floating-point operations in the verification chain.
- The remark in Section 4.3 that numerical Bloch-ball optimisation did not exceed $\frac{3\sqrt{3}-5}{2}$ and the exploratory full Level-2 SDP remark in Section 8 are numerical observations, not part of any theorem.
- An independent zero-import blind verification passed on all 42 Gram blocks, 20 POVM identities, 24 slack identities, 26 rational PD blocks, 33 primal–dual subset optima, and all analytic proofs (zero blockers); prior-art checks against any future revisions of `arXiv:2609.17920` or subsequent literature should still be repeated before any external use.
