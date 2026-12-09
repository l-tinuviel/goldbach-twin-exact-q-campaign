# Phase 42 (Package #48): Breaking the $\frac{3}{2}$-Power Conductor Barrier ($3 \le q \le x^{\frac{107}{160} - \delta}$, Including Literal $x \ge q^{3/2}$) for Siegel-Zero Twin Primes, Uniform Polignac, and Complete Binary Goldbach via Corner-Pattern Decoupling and Spectral Kuznetsov Theory

**Status**: Proof manuscript (inheriting the foundational divisor, local-density, 4D beta-sieve, Burgess hyperbola, and square-removal machinery of frozen Packages #46–#47 where explicitly cited) paired with pure exact-$\mathbb{Q}$ certifier `certify_three_halves_siegel_exact_Q.py` (`0 float` literals/calls including integer-only `monotonic_ns` timer, `0 assert`, `0 /`, stdlib only).

---

## 0. Overview and Main Results

In frozen Package #47 (`spectral_sqrt_siegel_twin_goldbach_proof.md`, Codex R4 `0 CRITICAL, 0 MAJOR, 0 MINOR`), we shattered the square-root conductor barrier $q = x^{1/2}$ ($x \ge q^2$) up to **$\eta \in (0, \frac{25}{48})$** ($x \ge q^{1.92 + \varepsilon}$). What stopped Package #47 at $\eta = \frac{25}{48} \approx 0.5208$ was **not** the spectral Kuznetsov bound on the middle strips M2 + M3 ($O_\varepsilon(D^{3/2} q^{1/2} x^{\frac{39}{64} + \theta_0 + \varepsilon})$), nor the elementary Option-A bound on Strip M1 ($O_\varepsilon(D q^{1/2} x^{\frac{3}{4} - \frac{3}{2}\theta_0 + \varepsilon})$): those two curves intersect only at **$\eta = \frac{107}{160} = 0.66875 > \frac{2}{3}$** ($\theta_0 = \frac{9}{160}$)! Rather, Package #47 was held back solely by bounding the incomplete-period error in the **four corners** via pointwise Pólya–Vinogradov ($O_\varepsilon(D^{1/2} q^{1/2} x^{1 - 2\theta_0 + \varepsilon})$), which forced $2\theta_0 > \frac{1}{2}\eta$.

Here we **eliminate the Pólya–Vinogradov four-corner barrier completely** by **Corner-Pattern Decoupling (Proposition 3.1, Step 1)** — decomposing each of the four corners $(u_s \le 2 U_1, w_s \le 2 W_1)$ under sign-sector projection $\frac{1}{4}(1 + \varepsilon_1\chi(A m_1))(1 + \varepsilon_2\chi(B m_2))$ into its four exact character patterns relative to `(small_1, large_1; small_2, large_2)`:
1. **Pattern $(0, 0)$** ($\chi$ on both small variables only): pure Möbius-inverted AP counting on $(v_\ell t_\ell, q) = 1$, error $O_\varepsilon(D^{1/2} x^{1 - 2\theta_0 + \varepsilon})$ (**zero $q^{1/2}$!**);
2. **Patterns $(1, 0)$ and $(0, 1)$** ($\chi$ on one large variable and one small variable): treated directly by **Option A** (1D Poisson in $v_\ell \pmod{q M}$ first — whose $k = 0$ mode yields the **exact** $\alpha_1, \alpha_2$ main terms identically for both odd and even $q$ — followed by 1D Poisson in $u'' \pmod{b r_2 M}$ on the $k \neq 0$ remainder), giving $O_\varepsilon(D q^{1/2} x^{\frac{3}{4} - \frac{3}{2}\theta_0 + \varepsilon} + D q^{1/2} x^{\frac{1}{2} - \theta_0 + \varepsilon})$;
3. **Pattern $(1, 1)$** ($\chi$ on both large variables only): orienting each dyadic box $(U, W)$ by symmetry so **$B' W \le A' U$**, executing 1D Poisson in $v_\ell \pmod{q M}$ first (whose $k = 0$ mode gives the **exact** $\widetilde{\nu}$ main term identically across both halves via $B' w_s t_\ell = a' + \sigma_0 A' u_s v_\ell$), and feeding the $(k \neq 0, \ell \neq 0)$ remainder into Package #47's **Exact CRT–Kloosterman Collapse + $W_S$ Cusp-$\infty$ Oldform Extraction + Kuznetsov + Level-$q_0$ Spectral Large Sieve** engine with **Kim–Sarnak $\theta_{\mathrm{KS}} = \frac{7}{64}$**, giving $O_\varepsilon(D^{3/2} q^{1/2} x^{\frac{39}{64} + \varepsilon})$ (**no $+\theta_0$ loss!**).

Combining Corner-Pattern Decoupling with Strips M1–M3 unlocks the **sharp unconditional ceiling $\eta \in (0, \frac{107}{160})$ ($x \ge q^{\frac{160}{107} + \varepsilon}$, where $\frac{160}{107} \approx 1.49533 < \frac{3}{2}$, strictly shattering the $\frac{3}{2}$-power conductor barrier $x \ge q^{3/2}$!)** for **Twin Primes**, **Uniform Polignac Primes**, and **Complete Optimal Binary Goldbach**, with:
- **Zero Deuring–Heilbronn repulsion** (and zero $\delta_{\mathrm{corr}}$);
- **Zero Bombieri–Friedlander–Iwaniec (BFI) dispersion**;
- **Zero zero-free region for $\zeta(s)$ or $L(s, \chi)$**.

Lowering the 1D Selberg cutoff in Term 2 of Proposition 5.5 from $x^{1/10}$ to $D_{\mathrm{Sel}} = x^{1/16}$ simultaneously clears the Term-2 remainder ($o(x)$ whenever $\eta + z' < \frac{3}{4}$, and $o(x^{49/50})$ whenever $\eta + z' < \frac{71}{100}$, leaving main term $\le 146 z'\Theta\,\mathfrak{S}(a) x$).

*Literature context*: Heath–Brown (1983, *Proc. LMS*) treats twin primes on $q^{250} \le x \le q^{500}$; Matomäki–Merikoski (2023, `arXiv:2112.11412`) treat $X = q^V$ ($V \ge 10$) using a zero-free region for $\zeta$. Our frozen campaign progressed from Package #45 ($q \le x^{1/49}$) $\to$ Package #46 ($\forall\,\eta < \frac{1}{3}$, $x \ge q^{3+\varepsilon}$) $\to$ Package #47 ($\forall\,\eta < \frac{25}{48}$, $x \ge q^{\frac{48}{25}+\varepsilon}$, preset $\eta = \frac{51}{100}$). Package #48 advances all the way to **$\forall\,\eta \in (0, \frac{107}{160})$** ($x \ge q^{\frac{160}{107} + \varepsilon}$, $\frac{160}{107} \approx 1.49533$), certifying five concrete exact-$\mathbb{Q}$ presets up to **literal $\eta = \frac{2}{3}$ ($x \ge q^{3/2}$)** — conductor-exponent ratios $\frac{200}{153} \approx 1.307\times$ over Package #47's $\frac{51}{100}$ preset ($\frac{32}{25} = 1.28\times$ over its $\frac{25}{48}$ limit, $\frac{4}{3}\times$ over $x \ge q^2$), $\frac{20}{9} \approx 2.222\times$ over Package #46's $\frac{3}{10}$ preset ($2\times$ over its $\frac{1}{3}$ limit), $\frac{98}{3} \approx 32.67\times$ over Package #45, $\frac{20}{3} \approx 6.67\times$ over $V = 10$, and $\frac{500}{3} \approx 166.67\times$ over Heath–Brown's $\frac{1}{250}$.

### Setup and Notation

Let $\chi \pmod q$ ($q \ge 3$) be a primitive real Dirichlet character of fundamental discriminant $D$ ($|D| = q$), and set $t := L(1, \chi)\log x > 0$. For an even shift/target $a \in 2\mathbb{Z}_{>0}$ and sign $\sigma_0 \in \{+1, -1\}$, consider $n' = a + \sigma_0 n$ ($\sigma_0 = +1, a = 2h \in (0, 2x]$ for Twin/Uniform Polignac; $\sigma_0 = -1, a = N = x$ for Binary Goldbach). Define $\varphi_{\mathrm{sift}}(q, a)$, $\varphi_{\mathrm{sift}}^{\mathrm{cop}}(q, a)$, $\widetilde{\nu}(\chi; a, \sigma_0)$, $c_{-,-}(q; a, \sigma_0)$, $\mathfrak{S}(a)$, and the realizable smooth bump $W \in C_c^\infty([\frac{1}{1000}, \frac{999}{1000}])$ ($\int_0^1 W(u)\, du = \frac{997}{1000}$) identically to Package #47.

### Theorem 1 (Universal Beyond-$\frac{3}{2}$-Power Theorem for Every $\eta \in (0, \frac{107}{160})$)

For **every** real $\eta \in (0, \frac{107}{160})$ — in particular for **literal $\eta = \frac{2}{3}$ ($x \ge q^{3/2}$)** and $x \ge q^{\frac{160}{107} + \varepsilon}$ for every fixed $\varepsilon > 0$ (where $\frac{160}{107} = 1.495327\dots < \frac{3}{2}$) — there exist explicit positive rational thresholds $\Theta_{\mathrm{Tw}}(\eta), \Theta_{\mathrm{Gold}}(\eta) > 0$ and constants $x_0(\eta), M_0(\eta) > 0$ such that for all $x \ge x_0(\eta)$, every primitive real character $\chi \pmod q$ with $3 \le q \le x^\eta$, and every even $a$ ($0 < a \le 2x$ for $\sigma_0 = +1$, or $a = N = x$ for $\sigma_0 = -1$):
1. **(Complete Optimal Binary Goldbach & Uniform Polignac)**: Whenever $c_{-,-}(q; a, \sigma_0) > 0$ — equivalently, $\widetilde{\nu}(\chi; a, \sigma_0) > -1$ and $(D, a \bmod q)$ is outside $\{(+5, 2), (+5, 3)\}$ ($\sigma_0 = +1$) or $\{(-3, 2), (+5, 2), (+5, 3), (-15, 1), (-15, 2), (-15, 4), (-15, 8)\}$ ($\sigma_0 = -1$), and in particular for **all** $q > 15$ with $\widetilde{\nu}(\chi; a, \sigma_0) > -1$ — if $L(1, \chi)\log x \le \Theta_{\mathrm{Gold}}(\eta)$, then
   $$\sum_{n \ge 1} W\!\left(\frac{n}{x}\right)\Lambda(n)\,\Lambda(a + \sigma_0 n) \;\ge\; \frac{1}{4}\,\mathfrak{S}(a)\, x.$$
2. **(Twin Primes & Fixed-Shift Polignac)**: Whenever $\varphi_{\mathrm{sift}}^{\mathrm{cop}}(q, a) \ge M_0(\eta)$ (automatic for Twin Primes $a = 2$ and every fixed even shift $a = 2h$ once $q \ge q_0(2h, \eta)$, with $q \to \infty$ automatic as $x \to \infty$ under $L(1, \chi)\log x \le \Theta_{\mathrm{Tw}}(\eta)$), if $L(1, \chi)\log x \le \Theta_{\mathrm{Tw}}(\eta)$, then
   $$\sum_{n \ge 1} W\!\left(\frac{n}{x}\right)\Lambda(n)\,\Lambda(a + \sigma_0 n) \;\ge\; \frac{2}{5}\,\mathfrak{S}(a)\, x.$$

### Theorem 2 (Five Exact-$\mathbb{Q}$ Certified Presets up to Literal $\eta = \frac{2}{3}$, $x \ge q^{3/2}$)

For each of the five exact-$\mathbb{Q}$ parameter presets below (all with $s = 12$, $\Delta = 12 z$, $r = 10$, $D_{\mathrm{Sel}} = x^{1/16}$, $c_{\mathrm{Tw}} = \frac{2}{5} = 0.400$, and $c_{\mathrm{Gold}} = \frac{1}{4} = 0.250$, verified in `certify_three_halves_siegel_exact_Q.py`), Conclusions (1) and (2) of Theorem 1 hold with the stated explicit rational thresholds $\Theta_{\mathrm{Tw}}$ and $\Theta_{\mathrm{Gold}}$:

| Preset | $\eta$ ($q \le x^\eta$) | $\theta_0$ | $z$ | $z'$ | $\mu$ | $K$ | $\Theta_{\mathrm{Tw}}$ ($0.400$) | $\Theta_{\mathrm{Gold}}$ ($0.250$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Sub-Quad-Plus** | **$11/20$** ($x \ge q^{20/11}$) | $9/160$ | $1/700$ | $1/800$ | $4/25$ | $128$ | $10^{-1227}$ | $10^{-1251}$ |
| **Three-Fifths** | **$3/5$** ($x \ge q^{5/3}$) | $9/160$ | $1/1300$ | $1/1500$ | $7/40$ | $263$ | $10^{-2746}$ | $10^{-2793}$ |
| **Five-Eighths** | **$5/8$** ($x \ge q^{8/5}$) | $9/160$ | $1/2000$ | $1/2300$ | $9/50$ | $414$ | $10^{-4555}$ | $10^{-4627}$ |
| **Sub-3/2-Bridge** | **$13/20$** ($x \ge q^{20/13}$) | $9/160$ | $1/4500$ | $1/5200$ | $19/100$ | $988$ | $10^{-11937}$ | $10^{-12115}$ |
| **Exact-3/2-Power ★** | **$2/3$** (**$x \ge q^{3/2}$**) | $561/10000$ | $1/18000$ | $1/20500$ | $37/200$ | $3793$ | $10^{-52545}$ | $10^{-53224}$ |

### Corollary 3 (Full-Range Coverage with Frozen Package #44)

For all sufficiently large $x$ (in particular $\log x \ge 3 > (\frac{3}{2})^2 = \frac{9}{4}$, where $\exp((\log x)^{1/2}) < x^{2/3}$ strictly) and every admissible $(D, a, \sigma_0)$ with $c_{-,-}(q; a, \sigma_0) > 0$, frozen Package #44 covers $3 \le q \le \exp((\log x)^{1/2 - \delta})$ under its dispersion threshold while Theorem 2 covers the entire range $3 \le q \le x^{2/3}$ (and Theorem 1 covers $3 \le q \le x^\eta$ for every $\eta < \frac{107}{160}$).

---

## 1. The Divisor Surrogate $\lambda = \chi * \log$ and Exact Algebraic Identities

Set $r(n) := (1 * \chi)(n) \ge 0$, $\lambda(n) := (\Lambda * r)(n) = (\chi * \log)(n) \ge 0$, and $E(n) := \lambda(n) - \Lambda(n) \ge 0$, so
$$\Lambda(n)\,\Lambda(n') = \lambda(n)\,\lambda(n') - E(n)\,\Lambda(n') - \Lambda(n)\, E(n') - E(n)\, E(n'). \tag{1.1}$$

### Lemma 1.1 (Exact Squarefree Divisor-Extraction Identities)
For every squarefree $d \ge 1$ with $(d, q) = 1$ and every $m \ge 1$:
$$r(d m) = \sum_{e \mid d} \mu(e)\chi(e)\, r(d/e)\,\mathbf{1}_{e \mid m}\, r(m/e), \tag{1.2a}$$
$$\lambda(d m) = \sum_{e \mid d} \mu(e)\chi(e)\,\mathbf{1}_{e \mid m}\Bigl(r(d/e)\,\lambda(m/e) + \bigl(\log(e)\, r(d/e) + \lambda(d/e)\bigr)\, r(m/e)\Bigr). \tag{1.2b}$$
*Proof.* Identical to Package #46 Lemma 1.1 (spot-checked across 2,052 triples in Module 1). $\square$

### Lemma 1.2 (Exact Classification, Corner Zero-Mode Identities, and Lower Bounds for $c_{-,-}(q; a, \sigma_0)$)
With $\alpha_1 := \frac{\mu(q)}{q}\chi(-\sigma_0 a)$ and $\alpha_2 := \frac{\mu(q)}{q}\chi(a)$, for every primitive real character $\chi \pmod q$ and integer $a$ (with $2 \mid a$ when $2 \mid q$):
$$\frac{1}{q}\sum_{\substack{n \pmod q \\ (n(a + \sigma_0 n), q) = 1}} \chi(n) = \alpha_1, \qquad \frac{1}{q}\sum_{\substack{n \pmod q \\ (n(a + \sigma_0 n), q) = 1}} \chi(a + \sigma_0 n) = \alpha_2, \tag{1.3}$$
and $4 c_{\varepsilon_1, \varepsilon_2}(q; a, \sigma_0) = \frac{\varphi_{\mathrm{sift}}(q, a)}{q}(1 + \varepsilon_1\varepsilon_2\widetilde{\nu}(\chi; a, \sigma_0)) + \varepsilon_1\alpha_1 + \varepsilon_2\alpha_2$. In particular:
1. $c_{-,-}(q; a, \sigma_0) > 0$ holds iff $\widetilde{\nu}(\chi; a, \sigma_0) > -1$ and $(D, a \bmod q)$ avoids the exact finite exceptional sets in Theorem 1(1);
2. Whenever $c_{-,-}(q; a, \sigma_0) > 0$, $\frac{4 c_{-,-}(q; a, \sigma_0)}{\varphi_{\mathrm{sift}}(q, a)/q} \ge \frac{2}{3}$;
3. $|\frac{4 c_{-,-}(q; a, \sigma_0)}{\varphi_{\mathrm{sift}}(q, a)/q} - 1| \le \frac{3}{\varphi_{\mathrm{sift}}^{\mathrm{cop}}(q, a)}$.
*Proof.* Identical to Package #46 Lemma 1.2 (identities (1.3), the $4 c_{-,-}$ formula, the exceptional sets, and the $\ge \frac{2}{3}$ lower bound are verified across all 122 fundamental discriminants $|D| \le 200$ — 20,088 exact checks — in Module 1). $\square$

---

## 2. Paired Sifting Moduli $(P_1^*, P_2^*)$ and Zero-DH Bounds on $A_{P_1^*}(\chi)$

Fix $Y_0 := (\log x)^{1/8}$, $\mathcal{Z} := \{p < Y_0 : p \nmid q,\, \chi(p) = -1,\, v_p(a) = 1\}$, and define $P_1^*, P_2^*, \mathcal{T}_{P_2^*}(x), L^{(P_1^*)}(s, \chi), X_{P_1^*}, Y_{P_1^*}, A_{P_1^*}(\chi)$ identically to Package #47 Section 2.

### Proposition 2.1 (Zero-DH Universal Bounds on $\frac{\varphi(q)}{q} A_{P_1^*}(\chi)$ for $\eta < \frac{3}{4}$)
Assume $3 \le q \le x^\eta$ with $0 < \eta < \frac{3}{4}$ (note that for every $\eta < \frac{107}{160}$, $\frac{5}{8} + \frac{1}{2}\eta < \frac{307}{320} < \frac{24}{25} < 1$), $0 < t \le 1$, and $s_1 := \frac{1}{4 z} \ge 12 > \beta_2$. Then uniformly in $q, \chi, t \in (0, 1]$ as $x \to \infty$:
$$\frac{\varphi(q)}{q}\, A_{P_1^*}(\chi) \;\ge\; \frac{1 - (F_2(12) - 1)(\frac{1}{4} + z)\, t}{F_2(12)} - o(1), \qquad \frac{\varphi(q)}{q}\, A_{P_1^*}(\chi) = O_z(1), \tag{2.1}$$
and $\frac{\varphi(q)}{q}(X_{P_1^*} + 2 Y_{P_1^*}) \ge 2\bigl(\frac{1 - (F_2(12) - 1)(\frac{1}{4} + z) t}{F_2(12)} - \frac{t}{2}\bigr) - o(1)$.
*Proof.* Identical to Package #46 Proposition 2.1 (2D beta sieve at $D_1 = x^{1/4}$ with remainder $O(x^{\frac{5}{8} + \frac{1}{2}\eta + o(1)}) = o(x)$ valid for all $\eta < \frac{3}{4}$). $\square$

---

## 3. Corner-Pattern Decoupling and Beyond-$\frac{3}{2}$-Power Spectral Asymptotic ($\eta < \frac{107}{160}$)

For squarefree $d \mid P_2^*$ with $d \le D = x^\Delta$, write $d = d_0 d_a$ ($d_a := (d, a), (d_0, a) = 1$) and expand $\mathcal{T}(x; d)$ via Lemma 1.1(1.2b) into shifted divisor sums $S_{\Phi_1, \Phi_2}(A, B)$ ($\Phi_j \in \{\lambda, r\}$, $A = d_1 d_a e_1, B = d_2 d_a e_2, (A B, q) = 1$). Let $g := (A, B) = d_a(e_{1, a}, e_{2, a})$; any tuple with $g \nmid a$ contributes an empty sum and is discarded, while for $g \mid a$ dividing by $g$ gives $B' m_2 - \sigma_0 A' m_1 = a'$ ($(A', B') = 1, A' \ge d_1, B' \ge d_2, A' B' \le d_1^2 d_2^2 d_a, x' := x/g$).

### Lemma 3.2 (Universal CRT-Kloosterman Collapse Identity and Coprime $W_S$ Cusp-Switch)
1. **(Odd-prime local collapse)**: For every odd prime $p$, integer $M \ge 1$ with $p \nmid M$, $\sigma_0 \in \{\pm 1\}$, $A'' \ge 1$ with $(A'', p M) = 1$, and $a'', k, \ell \in \mathbb{Z}$, the complete Option-B sum $\Sigma_p(k, \ell; M)$ satisfies (3.1) of Package #47:
   $$\Sigma_p(k, \ell; M) = \tau(\chi_p)\Bigl(\chi_p(\sigma_0 A'' \ell)\, S\bigl(\ell, -\sigma_0 k a'' \overline{A''};\; p M\bigr) + \bigl(p\,\mathbf{1}_{p \mid (k, a'')}\,\chi_p(\sigma_0 A'' \ell) - \chi_p(k a'')\bigr)\, S\bigl(\ell\overline{p}, -\sigma_0 k a''\overline{p A''};\; M\bigr)\Bigr). \tag{3.1}$$
2. **(Composite odd-squarefree expansion)**: For any odd squarefree $q_{\mathrm{odd}}$ and integers $M, A'' \ge 1$ with $(q_{\mathrm{odd}}, M A'') = (A'', M) = 1$,
   $$\Sigma_{q_{\mathrm{odd}}}(k, \ell; M) = \sum_{r s_1 s_2 = q_{\mathrm{odd}}} \mathbf{1}_{s_2 \mid (k, a'')}\, C_{r, s_1, s_2}(k, \ell; A'', a'')\, S\!\left(\ell\overline{s},\; -\sigma_0 k a''\overline{s A''};\; r M\right) \tag{3.2}$$
   with $M$-independent separable coefficients $|C_{r, s_1, s_2}| \le \sqrt{q_{\mathrm{odd}}}\, s_2$ (and $(r, a'') = 1$ after simplifying $p \mid (q_{\mathrm{odd}}, a'')$).
3. **(Exact coprime cusp-pair Kloosterman identity and $W_S$ cusp-switch)**: For any coprime integers $R, S \ge 1$ and any real Dirichlet character $\psi \pmod S$ of conductor $q_\psi \mid S$, on $\Gamma_0(R S)$ with nebentypus $\psi$ (scaling $\sigma_{1/R} := \begin{pmatrix} \sqrt{S} & 0 \\ R\sqrt{S} & 1/\sqrt{S} \end{pmatrix}$, singular cusps $\infty, 1/R$ with $\mu(\infty) = \mu(1/R) = \frac{1}{R S}$), the positive Kuznetsov moduli are $\{R w\sqrt{S} : w \in \mathbb{Z}_{\ge 1},\; (w, S) = 1\}$,
   $$S_{\infty, 1/R}\bigl(m,\, n';\; R w \sqrt{S};\; \psi\bigr) = \psi(w)\, e\!\left(\frac{n'\overline{R}}{S}\right) S\!\left(m,\, n'\overline{S};\; R w\right), \tag{3.3}$$
   and for $S w_0 - R y = 1$ ($y \equiv -\overline{R} \pmod S$), the Atkin–Lehner operator $W_S := \begin{pmatrix} \sqrt{S} & y/\sqrt{S} \\ R\sqrt{S} & w_0\sqrt{S} \end{pmatrix}$ satisfies $\sigma_{1/R} = W_S\begin{pmatrix} 1 & -y/S \\ 0 & 1 \end{pmatrix}$ and $\rho_{u, 1/R}(n') = e(-n' y/S)\rho_{u|W_S, \infty}(n')$ as a unitary automorphism of $L^2(\Gamma_0(R S), \psi)$.
*Proof.* Identical to Package #47 Lemma 3.2 (verified across 2,970 odd $\mathbb{Z}[\zeta_{p M}]$, 768 even $\mathbb{Z}[\zeta_{4 M}]$, and 199 cusp/$W_S$ exact integer checks in Module 1). $\square$

### Proposition 3.1 (Corner-Decoupled Beyond-$\frac{3}{2}$-Power Spectral Binary Additive Asymptotic)
Let $\theta_{\mathrm{KS}} := \frac{7}{64}$ be the Kim–Sarnak exponent (Kim–Sarnak 2003, Appendix 2). Suppose $\Delta, \eta, \theta_0 > 0$ satisfy the strict inequalities
$$\frac{1}{2}\Delta < 2\theta_0, \qquad \Delta + \frac{1}{2}\eta - \frac{3}{2}\theta_0 < \frac{1}{4}, \qquad \frac{3}{2}\Delta + \frac{1}{2}\eta + \theta_0 < \frac{1}{2} - \theta_{\mathrm{KS}} = \frac{25}{64}, \qquad 2\theta_0 < \frac{1}{2}, \qquad \frac{1}{2} - \theta_0 - \Delta > \frac{1}{6}. \tag{3.4}$$
(Notice that the Pólya–Vinogradov wall $\frac{1}{2}\eta < 2\theta_0$ is **completely absent** from (3.4), and the third inequality implies $\Delta + \frac{1}{2}\eta + \theta_0 < \frac{25}{64} < \frac{1}{2}$.) Then there exists $\delta_0 > 0$ (depending only on the margins in (3.4)) such that for all $3 \le q \le x^\eta$ and all $|\lambda_d| \le 1$,
$$\sum_{d \le D,\, d \mid P_2^*} \lambda_d\,\mathcal{T}(x; d) = x \sum_{d \le D,\, d \mid P_2^*} \lambda_d\,\mathcal{M}(d; W) + O\bigl(x^{1 - \delta_0}\bigr), \tag{3.5}$$
where $\mathcal{M}(d; W)$ is the exact archimedean-coupled 4-region main term (3.6) of Package #47, and the auxiliary-factor clause holds verbatim (with error $O(x^{1 - \delta_0/2})$ and on each sign sector $(\varepsilon_1, \varepsilon_2)$ individually).

*Proof.* Set $U_1 := (x')^{1/2 - \theta_0}/\sqrt{A'}$, $U_2 := (x')^{1/2 + \theta_0}/\sqrt{A'}$, $W_1 := (x')^{1/2 - \theta_0}/\sqrt{B'}$, $W_2 := (x')^{1/2 + \theta_0}/\sqrt{B'}$ ($U_1, W_1 > x^{1/6}$). Apply smooth partitions of unity on $(0, \infty)$: $1 = \psi_{\mathrm{sm}}(u) + \psi_{\mathrm{mid}}(u, v) + \psi_{\mathrm{sm}}(v)$ (with smooth $\psi_{\mathrm{sm}} \in C_c^\infty([\frac{1}{2}, 2 U_1])$ satisfying $\psi_{\mathrm{sm}} \equiv 1$ on $[1, U_1]$) and $1 = \psi_{\mathrm{sm}}(w) + \psi_{\mathrm{mid}}(w, t) + \psi_{\mathrm{sm}}(t)$ ($\psi_{\mathrm{sm}} \in C_c^\infty([\frac{1}{2}, 2 W_1])$ with $\psi_{\mathrm{sm}} \equiv 1$ on $[1, W_1]$).

#### Step 1: Corner-Pattern Decoupling (Eliminating the Pólya–Vinogradov Barrier $\frac{1}{2}\eta < 2\theta_0$)
Consider any of the four corners — say $(u_s, w_s)$ small ($\le 2 U_1, \le 2 W_1$) and $(v_\ell, t_\ell)$ large ($v_\ell \gg_W U_2, t_\ell \gg_W W_2$ on the support of $W$) with $B' w_s t_\ell - \sigma_0 A' u_s v_\ell = a'$ and $(u_s v_\ell w_s t_\ell, q) = 1$ (including signed auxiliary shifts $a' \in \mathbb{Z}\setminus\{0\}$, $|a'| \le 2 x'$, with $2 \mid a'$ whenever $2 \mid q$ since $(A B, q) = 1$). Projecting onto sign sector $(\varepsilon_1, \varepsilon_2)$ via $\frac{1}{4}(1 + \varepsilon_1\chi(A m_1))(1 + \varepsilon_2\chi(B m_2))\cdot \chi(u)\chi(w)$ expands the corner sum into exactly **four character patterns** relative to $(u_s, v_\ell; w_s, t_\ell)$ (carrying the constant corner sign factor $\varepsilon_1^{\mathbf{1}_{u_s=v}}\varepsilon_2^{\mathbf{1}_{w_s=t}}\chi(A)^{\cdots}\chi(B)^{\cdots}$ identically to Package #45 Step 1):

1. **Pattern $(0, 0)$** (character $\chi(u_s)\chi(w_s)$ on the two small variables; neither $v_\ell$ nor $t_\ell$ carries $\chi$):
   Fix $(u_s, w_s)$ with $(u_s w_s, q) = 1$ and $g_0 := (A' u_s, B' w_s) \mid a'$, and set $M := B' w_s / g_0$ ($(M, q) = 1$). Enforce $(v_\ell, q) = (t_\ell, q) = 1$ via Möbius inversion $\sum_{d_1 \mid q}\mu(d_1)\mathbf{1}_{d_1 \mid v_\ell}\sum_{d_2 \mid q}\mu(d_2)\mathbf{1}_{d_2 \mid (a' + \sigma_0 A' u_s v_\ell)}$. For each pair $(d_1, d_2)$ with $(d_1, d_2) \mid a'$ (otherwise empty), $v_\ell$ lies in a single arithmetic progression modulo $\operatorname{lcm}(d_1, d_2) M$. Smooth counting gives the exact main term $\frac{\varphi_{\mathrm{sift}}(q, a')}{q}\cdot\frac{1}{M}\int_0^\infty F(u_s, v, w_s, t(v))\, dv$ plus error $O(\tau(q)^2(\log x)^2)$ per $(u_s, w_s)$ — **with zero $q^{1/2}$ factor**! Summing over $u_s \le 2 U_1, w_s \le 2 W_1$ and $d_a d_1 d_2 \le D$ (using $\frac{(x')^{1 - 2\theta_0}}{\sqrt{A' B'}} \le \frac{x^{1 - 2\theta_0}}{\sqrt{d}}$ since $2\theta_0 < \frac{1}{2}$) yields
   $$E_{\mathrm{corner}}^{(0, 0),\,\mathrm{tot}} \;\ll_\varepsilon\; D^{1/2}\, x^{1 - 2\theta_0 + \varepsilon} \;\ll\; x^{1 - \delta_0}$$
   by $\frac{1}{2}\Delta < 2\theta_0$.

2. **Patterns $(1, 0)$ and $(0, 1)$** (by symmetry, treat $(1, 0)$: character $\chi(v_\ell)\chi(w_s)$ on `large_1` and `small_2`; $u_s$ and $t_\ell$ are character-free):
   Decompose $u_s \in [\frac{3}{4} U, 2 U]$ ($1 \le U \le 2 U_1$) and $w_s \in [\frac{3}{4} W, 2 W]$ ($1 \le W \le 2 W_1$) into $O((\log x)^2)$ smooth dyadic boxes (fixing $v_\ell \asymp_W V \asymp_W \frac{x'}{A' U} \gg_W U_2$). Write $q = b q_{\mathrm{odd}}$ ($b \in \{1, 4, 8\}$), fix $w_s$ ($(w_s, q) = 1$) and $g_0 = (A' u_s, B' w_s) \mid a'$ ($g_A = (A', w_s)$, $A'' = A'/g_A$, $g_1 = (u_s, B' w_s/g_A)$, $u_s = g_1 u'$, $U' := U/g_1 \ge \frac{1}{2}$, $M := B' w_s / g_0$, $(M, q) = 1$, $a'' := a'/g_0$). Enforce $(t_\ell, q_{\mathrm{odd}}) = 1$ via $\sum_{r_2 \mid q_{\mathrm{odd}}}\mu(r_2)\mathbf{1}_{r_2 \mid t_\ell}$ (setting $s_2 := q_{\mathrm{odd}}/r_2$), and **first** apply 1D Poisson summation in $v_\ell \pmod{q M}$ (cutoff $|k| \le K := \frac{q M}{V} x^\varepsilon$; tail $O_A(x^{-A})$):
   - **$k = 0$ mode (exact $\alpha_1$ main term)**: By CRT over $M, r_2, s_2, b$: mod $s_2$ gives $\sum_{v \pmod{s_2}}\chi_{s_2}(v) = 0$ unless $s_2 = 1$ ($r_2 = q_{\mathrm{odd}}$); mod $b$ vanishes identically when $b \in \{4, 8\}$ (if $2 \mid a''$, $(t_\ell, 2) = 1$ is automatic from $(v_\ell, 2) = 1$ and $\sum_{(v, b)=1}\chi_b(v) = 0$; if $2 \nmid a''$, $a'' + \sigma_0 A'' u' v_\ell$ is even so the sum is empty), matching $\mu(q) = 0$; and when $b = 1, r_2 = q$, $q \mid t_\ell$ fixes $v_\ell \equiv -\sigma_0 a''\overline{A'' u'} \pmod q$, yielding $\frac{\mu(q)}{q}\chi(-\sigma_0 a')\chi(A')\cdot\frac{\chi(u_s)\chi(w_s)}{M}\int_0^\infty F\, dv$. Summing over the smooth dyadic partition of unity in $(u_s, w_s)$ produces **identically** the exact $\alpha_1$ contribution to the corner main term (and symmetrically $\alpha_2$ for Pattern $(0, 1)$)!
   - **$k \neq 0$ remainder**: Enforce $(u', s_2) = 1$ via $\sum_{r_3 \mid s_2,\, r_3 \le 2 U'}\mu(r_3)\mathbf{1}_{r_3 \mid u'}$ (terms with $r_3 > 2 U'$ are empty; write $u' = r_3 u''$, $U'' := U'/r_3 \ge \frac{1}{2}$, $(u'', b r_2 M) = 1$) and apply 1D Poisson in $u'' \pmod{b r_2 M}$ ($|\ell| \le L'' := \frac{b r_2 M}{U''} x^\varepsilon$). By CRT over the four pairwise coprime moduli $s_2, r_2, b, M$: mod $s_2$ gives a Gauss sum ($\le \sqrt{s_2}$); mod $r_2$ gives a twisted Kloosterman sum ($\le 2^{\omega(r_2)}\sqrt{r_2}$, vanishing if $p \mid (\ell, k a'')$); mod $b$ is $\le 16$; and mod $M$ gives $S(\ell\overline{b r_2}, -\sigma_0 k a''\overline{q A'' r_3}; M)$.
     - For $\ell = 0, k \neq 0$ (empty if $K < 1$): $|c_M| \le (k, M)(|a''|, M)$ and $g_0(|a''|, M) = (|a'|, B' w_s)$ give $\ll_\varepsilon \frac{V U''}{q b r_2 M^2}\cdot\frac{q M}{V}\sqrt{q_{\mathrm{odd}}}(|a''|, M) x^\varepsilon \le \sqrt{q}\, U\frac{(|a'|, B' w_s)}{B' w_s} x^\varepsilon$; summing over $w_s \le 2 W_1$ (via $\sum_{w_s \le 2 W_1}\frac{(|a'|, B' w_s)}{B' w_s} \le \tau(|a'|)^2\log x$) and $d \le D$ yields $O_\varepsilon(D q^{1/2} x^{\frac{1}{2} - \theta_0 + \varepsilon}) \ll x^{1 - \delta_0}$.
     - For $\ell \neq 0, k \neq 0$ (empty if $K < 1$ or $L'' < 1$): Weil's bound on $M$ ($\le \tau(M)\sqrt{M}(\ell, M)^{1/2}$) and $\frac{V U''}{q b r_2 M^2} K L'' = x^{2\varepsilon}$ leave $\sqrt{q M}\, x^\varepsilon \le \sqrt{q B' w_s}\, x^\varepsilon$ per $(r_2, r_3)$. Summing over $w_s \le 2 W_1$ gives $\ll_\varepsilon q^{1/2}(B')^{-1/4}(x')^{\frac{3}{4} - \frac{3}{2}\theta_0 + \varepsilon}$, and over $d_a d_1 d_2 \le D$ yields
       $$E_{\mathrm{corner}}^{(1, 0), (0, 1),\,\mathrm{tot}} \;\ll_\varepsilon\; D\, q^{1/2}\, x^{\frac{3}{4} - \frac{3}{2}\theta_0 + \varepsilon} + D\, q^{1/2}\, x^{\frac{1}{2} - \theta_0 + \varepsilon} \;\ll\; x^{1 - \delta_0}$$
       by $\Delta + \frac{1}{2}\eta - \frac{3}{2}\theta_0 < \frac{1}{4}$ and $\Delta + \frac{1}{2}\eta + \theta_0 < \frac{1}{2}$.

3. **Pattern $(1, 1)$** (character $\chi(v_\ell)\chi(t_\ell)$ on BOTH large variables; neither $u_s$ nor $w_s$ carries $\chi$):
   Decompose $u_s \in [\frac{3}{4} U, 2 U]$ ($U \le 2 U_1$) and $w_s \in [\frac{3}{4} W, 2 W]$ ($W \le 2 W_1$) into $O((\log x)^2)$ smooth dyadic boxes ($V \asymp_W \frac{x'}{A' U} \gg_W U_2$, $T \asymp_W \frac{x'}{B' W} \gg_W W_2$). By exact symmetry of Pattern $(1, 1)$ between $(A', u_s, v_\ell)$ and $(B', w_s, t_\ell)$, partition the dyadic box labels into the two disjoint sets $B' W \le A' U$ and $B' W > A' U$ (swapping sides on the latter). Fix $w_s$ and $g_0 = (A' u_s, B' w_s) \mid a'$ ($M = B' w_s / g_0$, $U' = U/g_1 \ge \frac{1}{2}$), and **first** apply 1D Poisson in $v_\ell \pmod{q M}$ ($|k| \le K := \frac{q M}{V} x^{\varepsilon/4}$):
   - **$k = 0$ mode (exact $\widetilde{\nu}$ main term)**: By CRT ($(q, M) = 1$), the mod-$M$ congruence fixes $v_\ell$ uniquely and mod $q$ gives $\sum_{v \pmod q}\chi(v)\chi(\overline{M}(a'' + \sigma_0 A'' u' v)) = \chi(M A'' u')\varphi_{\mathrm{sift}}(q, a')\widetilde{\nu}(\chi; a', \sigma_0)$, yielding $\frac{\varphi_{\mathrm{sift}}(q, a)}{q}\widetilde{\nu}(\chi; a, \sigma_0)\chi(A' B')\frac{\chi(u_s)\chi(w_s)}{B' w_s / g_0}\int_0^\infty F(u_s, v, w_s, t(v))\, dv$. On swapped boxes ($B' W > A' U$), the change of variable $B' w_s t = a' + \sigma_0 A' u_s v$ has oriented differential $\frac{dt}{A' u_s / g_0} = \sigma_0\frac{dv}{B' w_s / g_0}$ (reversing the integration limits when $\sigma_0 = -1$ preserves the positive measure), yielding the exact same integral; summing $k = 0$ over ALL dyadic boxes recombines the smooth partition of unity into the **exact** $\widetilde{\nu}$ contribution to the corner main term!
   - **$k \neq 0, \ell = 0$ mode** (applying 1D Poisson in $u' \pmod{q M}$ to the $k \neq 0$ remainder; empty if $K < 1$): By Lemma 3.2(1) at $\ell = 0$, $|\Sigma_q(k, 0; M)| \le 16\sqrt{q_{\mathrm{odd}}}(k, M)(|a''|, M)$. Summing over $1 \le |k| \le K$ and $w_s \le 2 W_1$ gives $\ll_\varepsilon \frac{V U'}{q^2 M^2}\frac{q M}{V}\sqrt{q_{\mathrm{odd}}}(|a''|, M) x^\varepsilon \le q^{-1/2} U_1\frac{(|a'|, B' w_s)}{B' w_s} x^\varepsilon \ll_\varepsilon q^{-1/2}(A')^{-1/2}(x')^{\frac{1}{2} - \theta_0 + \varepsilon}$, summing over $d \le D$ to $O_\varepsilon(D q^{-1/2} x^{\frac{1}{2} - \theta_0 + \varepsilon}) \ll x^{1 - \delta_0}$.
   - **$k \neq 0, \ell \neq 0$ modes** (empty if $K < 1$ or $L = \frac{q M_0}{U'} x^{\varepsilon/4} < 1$): Feed directly into the **exact** Spectral Option-B engine of Package #47 Proposition 3.1 Step 2 (CRT split $q = b q_{\mathrm{odd}}$ + Lemma 3.2(2) + $d_* = (|a''|, b^2 s_1^2 s_2)$ + Möbius $f_1 = f_{1, r} f_{1, s}$ with $T_3 = W/(g_A g_3 f_1) \ge \frac{1}{2}$ + Lemma 3.2(3) + 2-variable Mellin separation with Poisson weight $T_3/t_3$ + Kuznetsov trace formula + $W_S$ cusp-$\infty$ oldform extraction via Blomer–Milićević *GAFA* Lemma 9 / Humphries Lemmas 3.13 & 3.15 / Young Prop. 4.1 eq. (4.2) with $(d_2/d_1)^{it}$ & §§6, 8.4–8.5, 9 + level-$q_0$ Hecke extraction with $\psi_{q_0}(\delta)$ + Drappeau Prop. 4.7 level-$q_0$ Spectral Large Sieve). With $(u_{\mathrm{ch}}, v_{\mathrm{tr}}, t_{\mathrm{tr}}) = (v_\ell, u_s, w_s)$ of sizes $(V, U, W)$ satisfying $U \le 2 U_1$, $V \gg_W U_2$, $W \le 2 W_1$, and **$B' W \le A' U$**, the four terms of $\frac{r\sqrt{s_{\mathrm{eff}} s_2}}{q_{\mathrm{odd}}^{1/2}\sqrt{g_0}}\sqrt{(1 + L_*/Q_{\mathrm{DI}})(1 + f_a K_{1,*}/Q_{\mathrm{DI}})}$ satisfy:
     - Constant $1$: $\le q^{1/2}$;
     - $\sqrt{L_*/Q_{\mathrm{DI}}}$: $\ll q^{1/2}\sqrt{\frac{W}{A' U}} = q^{1/2}\sqrt{\frac{B' W}{A' B' U}} \le q^{1/2}(B')^{-1/2} \le q^{1/2}$;
     - $\sqrt{f_a K_{1,*}/Q_{\mathrm{DI}}}$: $\ll \sqrt{f_{a, D}}\, q^{1/2}\sqrt{\frac{W}{A' V}} \ll_W \sqrt{A' B'}\, q^{1/2}\sqrt{\frac{W_1}{A' U_2}} = (A' B')^{1/4}\, q^{1/2}(x')^{-\theta_0}$;
     - $\sqrt{L_* f_a K_{1,*}/Q_{\mathrm{DI}}^2}$: $\ll \sqrt{f_{a, D}}\, q^{1/2}\frac{W}{\sqrt{A' x'}} \ll_W \sqrt{A' B'}\, q^{1/2}\frac{W_1}{\sqrt{A' x'}} = q^{1/2}(x')^{-\theta_0}$!
     Multiplying by $(x')^{\frac{39}{64} + \varepsilon}$ and summing $(A' B')^{1/4} \le d_1^{1/2} d_2^{1/2} d_a^{1/4}$ over $d_a d_1 d_2 \le D$ yields
     $$E_{\mathrm{corner}}^{(1, 1),\,\mathrm{tot}} \;\ll_\varepsilon\; D^{3/2}\, q^{1/2}\, x^{\frac{39}{64} + \varepsilon} \;\ll\; x^{1 - \delta_0}$$
     by $\frac{3}{2}\Delta + \frac{1}{2}\eta < \frac{25}{64}$ (even without $+\theta_0$!).

Within **each** of the four geometric corners, summing the four local character-pattern main terms (with the $\frac{1}{4}$ factor from the sign-sector projector) yields $c_{\varepsilon_1, \varepsilon_2}(q; a, \sigma_0)$ identically by Lemma 1.2. Extending the smooth corner cutoffs $\psi_{\mathrm{sm}}(u_s)\psi_{\mathrm{sm}}(w_s)$ to all $u_s, w_s \ge 1$ via $(1 - \psi_u) + \psi_u(1 - \psi_w)$ (Package #45 Step 1) and then summing over the four geometric corners combines their logarithmic weights into the two differential operators in Package #47 eq. (3.6), giving the exact 4-region main term $\mathcal{M}(d; W)$ with corner-tail error $O_\varepsilon(D q^{1/2} x^{\frac{1}{2} + \theta_0 + \varepsilon}) \ll x^{1 - \delta_0}$ (by $\Delta + \frac{1}{2}\eta + \theta_0 < \frac{1}{2}$).

#### Step 2: Middle Strips M1, M2, and M3 (Inherited Verbatim from Package #47 Proposition 3.1)
- **Elementary Strip M1** (Option A): Identical to Package #47 Step 1, giving $E_{\mathrm{M1}}^{\mathrm{tot}} \ll_\varepsilon D q^{1/2} x^{\frac{1}{2} + \theta_0 + \varepsilon} + D q^{1/2} x^{\frac{3}{4} - \frac{3}{2}\theta_0 + \varepsilon} \ll x^{1 - \delta_0}$ by $\Delta + \frac{1}{2}\eta + \theta_0 < \frac{1}{2}$ and $\Delta + \frac{1}{2}\eta - \frac{3}{2}\theta_0 < \frac{1}{4}$.
- **Spectral Strips M2 and M3** (Option B + Lemma 3.2 + $W_S$ Cusp-$\infty$ Oldform Extraction + Kuznetsov & Level-$q_0$ Spectral Large Sieve): Identical to Package #47 Step 2, giving
  $$E_{\mathrm{M2, M3}}^{\mathrm{tot}} \;\ll_\varepsilon\; D^{3/2}\, q^{1/2}\, x^{\frac{39}{64} + \theta_0 + \varepsilon} \;\ll\; x^{1 - \delta_0}$$
  by $\frac{3}{2}\Delta + \frac{1}{2}\eta + \theta_0 < \frac{25}{64}$. $\square$

---

## 4. Exact 4D Beta-Sieve Main-Term Lower Bound on $\mathcal{T}_{P_2^*}(x)$

### Lemma 4.1 and Proposition 4.2 (4D Beta-Sieve Main-Term Lower Bound & Exact-$\mathbb{Q}$ Sieve Constants)
Identical to Package #47 Lemma 4.1 and Proposition 4.2 (under (3.4) with $0 < t \le 1$, $s = \Delta/z = 12 > \beta_4 \in (11.113, 11.114)$, $s_1 = \frac{1}{4 z} \ge 12 > \beta_2 \in (4.833, 4.834)$, and $c_{\mathrm{ratio}} := \frac{4 c_{-,-}(q; a, \sigma_0)}{\varphi_{\mathrm{sift}}(q, a)/q}$):
$$\mathcal{T}_{P_2^*}(x) \;\ge\; \Bigl[\Bigl(\int W\Bigr)\, c_{\mathrm{ratio}}\, Y_{\mathrm{eff}}(t)^2\,\bigl(f_4(12) - (1 - f_4(12))\delta_{\mathrm{der}}(t)\bigr) - o(1)\Bigr]\,\mathfrak{S}(a)\, x, \tag{4.1}$$
where Module 2 certifies the uniform algebraic derivative majorants $\frac{21}{16} < \frac{3}{2}$, $\frac{33}{16} < 4$ and finite-range local densities, and Module 3 certifies in pure exact $\mathbb{Q}$ that $f_4(12) \ge 0.603357$ and $F_2(12) \le 1.018874$ (`--scale 1`). $\square$

---

## 5. Burgess Hyperbola, the "No-Jump" Lemma, and Excess Bounds at $D_{\mathrm{Sel}} = x^{1/16}$

### Lemma 5.1 (Non-Squarefree Removal on $(n n', q P_2^*) = 1$)
Assume (3.4) holds, $3 \le q \le x^\eta$, $z > 0$, and $0 < t = L(1, \chi)\log x \le 1$. The contribution to $\mathcal{T}_{P_2^*}(x)$ from integers $n$ where $p^2 \mid n$ or $p^2 \mid n'$ for some prime $p \nmid q P_2^*$ is $o_{z, \Delta}(\mathfrak{S}(a) x)$.
*Proof.* Identical to Package #47 Lemma 5.1, decreasing the split-prime cutoff to $z_* := \min(z, \frac{1}{60}, \frac{\Delta}{14})$ (so $s_1(z_*) \ge 15 > 12$ and $s(z_*) \ge 14 > \beta_4$) and applying the auxiliary-factor clause of Proposition 3.1 at scales $X \in \{x, x/p, x/p^2\}$ for $p \le (\log x)^{12}$. $\square$

### Lemmas 5.2–5.4 (Burgess Hyperbola, Elementary "No-Jump" Lemma, and 1D Selberg Distribution Bound)
- **Lemma 5.2 (Burgess Hyperbola)** and **Lemma 5.3 (Elementary "No-Jump" Lemma)**: Identical to Package #47 Lemmas 5.2–5.3: for any $r \ge 1$ and $0 < z' < \mu < \frac{1}{2}$ with $\mu > \frac{r+1}{4 r}\eta$, setting $K := \lceil \mu / z' \rceil \ge 2$ and $A_K := \sum_{j=2}^K j!$, whenever $0 < t \le \Theta \le 1$ and $u_0 \in (0, 1]$ satisfy $A_K(2\mu\Theta) < u_0^K$, with $\Sigma_{\mathrm{ub}} := u_0 + (1 - \mu)\Theta$ we have $\sum_{x^{z'} \le p \le C x,\, p \nmid q}\frac{1+\chi(p)}{p} \le \Sigma_{\mathrm{ub}} + o(1)$ and $\sum_{1 < u \le C x,\, (u, q)=1,\, P^-(u)\ge x^{z'},\, \mu^2(u)=1}\frac{r(u)^k}{u} \le e^{k\Sigma_{\mathrm{ub}}} - 1 + o(1)$ ($C \in \{1, 3\}, k \in \{1, 2\}$).
- **Lemma 5.4 (Weighted 1D Selberg Bound on $r(m)$)**: Identical to Package #47 Lemma 5.4: for $D_{\mathrm{Sel}} \in [x^{z'}, x^{1/10}]$, $\varepsilon_a \in \{\pm 1\}$, $X = x/p_0$, and $|I| \le X$,
  $$\sum_{\substack{m \in I,\, (m, q) = 1 \\ p_0' \mid (p_0 m + \varepsilon_a a),\, \left(\frac{p_0 m + \varepsilon_a a}{p_0'},\, q P(D_{\mathrm{Sel}})\right) = 1}} r(m) \;\le\; \frac{9/2 + o(1)}{\log D_{\mathrm{Sel}}}\,\frac{L(1, \chi)\,\mathfrak{S}(a)\, x}{p_0\, p_0'} + O_\varepsilon\!\left(D_{\mathrm{Sel}}^2 \sqrt{q X}\, x^\varepsilon\right). \tag{5.1}$$

### Proposition 5.5 (Explicit Rational Upper Bound on the Squarefree Excess at $D_{\mathrm{Sel}} = x^{1/16}$)
Under the hypotheses of Lemma 5.3 with $0 < z' < z \le \frac{1}{16}$, $\frac{5}{8} + \frac{1}{2}(\eta + z') < \frac{49}{50}$, and $\frac{1}{2} + 2 z + \frac{1}{2}\eta + 2 z' < \frac{9}{10}$, uniformly for all $0 < t \le \Theta \le 1$:
$$\frac{\mathcal{E}_{\mathrm{tot}}^{\mathrm{sqf}}(x)}{\mathfrak{S}(a)\, x} \;\le\; \mathcal{E}_{\mathrm{UB}}(\Theta, \Sigma_{\mathrm{ub}}) + o(1), \tag{5.2}$$
$$\mathcal{E}_{\mathrm{UB}}(\Theta, \Sigma_{\mathrm{ub}}) := \bigl(10 + 156 z'\bigr)\Theta + \frac{16}{z'}\bigl(e^{\Sigma_{\mathrm{ub}}} - 1\bigr) + \left(\frac{8}{(z')^2} + \frac{96}{z'} + 32\left(\frac{z'}{z - z'}\right)^2\right)\bigl(e^{2\,\Sigma_{\mathrm{ub}}} - 1\bigr). \tag{5.3}$$
*Proof.* Identical to Package #47 Proposition 5.5 except in **Term 2 ($E_2\Lambda + \Lambda E_2$)**: applying Lemma 5.4 in both orientations ($\varepsilon_a \in \{\pm 1\}$) with $p_0' = 1$ and **$D_{\mathrm{Sel}} := x^{1/16}$** (strictly inside $[x^{z'}, x^{1/10}]$ since $z' < z \le \frac{1}{16}$), multiplying by $\log(3x)\log p_0$ and summing over $p_0 \in [Y_0, x^{z'})$ gives remainder $O_\varepsilon(x^{\frac{5}{8} + \frac{1}{2}(\eta + z') + \varepsilon}) = o(x^{49/50})$ and main term $\le (\frac{9}{2}\cdot 16 + o(1)) z' t\,\mathfrak{S}(a) x = (72 + o(1)) z' t\,\mathfrak{S}(a) x < 73 z'\Theta\,\mathfrak{S}(a) x$; doubling gives **$146 z'\Theta\,\mathfrak{S}(a) x$**. Combined with Terms 1, 3, 4 ($10\Theta$), and 5 ($10 z'\Theta$, remainder $O_\varepsilon(x^{\frac{1}{2} + 2 z + \frac{1}{2}\eta + 2 z' + \varepsilon}) = o(x^{9/10})$ at $D_{\mathrm{Sel}} = x^z \le x^{1/16} < x^{1/10}$), we obtain $10 + 146 z' + 10 z' = 10 + 156 z'$ and (5.2)–(5.3). $\square$

---

## 6. Proofs of Theorems 1–2 and Corollary 3 (Exact-$\mathbb{Q}$ Closure)

By (1.1), Proposition 4.2, Lemma 5.1, and Proposition 5.5, uniformly for $0 < t \le \Theta \le 1$,
$$\frac{1}{\mathfrak{S}(a)\, x}\sum_{n \ge 1} W\!\left(\frac{n}{x}\right)\Lambda(n)\,\Lambda(a + \sigma_0 n) \;\ge\; \mathrm{MT}_{\mathrm{LB}}(\Theta) - \mathcal{E}_{\mathrm{UB}}(\Theta, \Sigma_{\mathrm{ub}}) - o(1). \tag{6.1}$$

### Proof of Theorem 1 (Universal $\forall\,\eta \in (0, \frac{107}{160})$)
Given any real $\eta \in (0, \frac{107}{160})$, pick rational $\eta' \in (\eta, \frac{107}{160})$ and set $\delta := \frac{107}{160} - \eta' \in (0, \frac{107}{160})$, $s := 12$, $z := \frac{\delta}{48}$ ($\Delta = 12 z = \frac{1}{4}\delta$), $z' := \frac{9}{10} z$, and **constant $\theta_0 := \frac{9}{160}$**. Every condition of (3.4), Proposition 2.1, Lemma 5.2 ($r = 2$), and Proposition 5.5 holds strictly (all exact affine endpoints and slopes verified in Module 4):
- Corner $(0, 0)$: $2\theta_0 - \frac{1}{2}\Delta = \frac{9}{80} - \frac{1}{8}\delta > \frac{37}{1280} > 0$ on $(0, \frac{107}{160})$;
- Corners $(1, 0), (0, 1)$ & Strip M1: $\Delta + \frac{1}{2}\eta' - \frac{3}{2}\theta_0 = \frac{1}{4} - \frac{1}{4}\delta < \frac{1}{4}$;
- Corner $(1, 1)$ & Strips M2/M3: $\frac{3}{2}\Delta + \frac{1}{2}\eta' + \theta_0 = \frac{25}{64} - \frac{1}{8}\delta < \frac{25}{64} < \frac{1}{2}$;
- Cutoff sanity: $2\theta_0 = \frac{9}{80} < \frac{1}{2}$ and $\frac{1}{2} - \theta_0 - \Delta = \frac{71}{160} - \frac{1}{4}\delta > \frac{177}{640} > \frac{1}{6}$;
- $z < \frac{107}{7680} < \frac{1}{70} < \frac{1}{16} < \frac{1}{10}$, $s_1 = \frac{1}{4 z} > 17 > 12$, $\frac{5}{8} + \frac{1}{2}\eta' < \frac{307}{320} < \frac{24}{25}$, $\frac{5}{8} + \frac{1}{2}(\eta' + z') < \frac{49}{50}$, and $\frac{1}{2} + 2 z + \frac{1}{2}\eta' + 2 z' < \frac{9}{10}$.

Setting $r := 2$, $\mu := \max(\frac{3}{8}\eta' + \frac{1}{100}, 2 z') \in (\frac{3}{8}\eta', \frac{3}{10})$, and $K := \lceil \mu/z' \rceil \ge 2$, as $(\Theta, u_0) \to (0^+, 0^+)$ we have $\mathrm{MT}_{\mathrm{LB}}(\Theta) \to \frac{997}{1000} c_{\mathrm{ratio}} F_2(12)^{-2} f_4(12) \ge 0.579467\, c_{\mathrm{ratio}}$ while $\mathcal{E}_{\mathrm{UB}}(\Theta, u_0 + (1-\mu)\Theta) \to 0$. Choosing explicit rational $u_0 \in (0, \frac{1}{4})$ and $\Theta \in (0, u_0^K/(2\mu A_K))$, and $M_0(\eta)$ so that $3/\varphi_{\mathrm{sift}}^{\mathrm{cop}}(q, a) < 0.015$, yields Conclusions (1) and (2). $\square$

### Proof of Theorem 2 and Corollary 3 (Exact-$\mathbb{Q}$ Certification)
While the analytic estimates reside in Propositions 2.1, 3.1, 4.2, and 5.1–5.5, the paired pure exact-$\mathbb{Q}$ certifier `certify_three_halves_siegel_exact_Q.py` (`0 float`, `0 assert`, `0 /`, stdlib only) independently verifies:
- **M1**: Symbolic spot-checks of Lemma 1.1(1.2a)–(1.2b) (2,052 triples at `--scale 2`), 96 1D corner-sign checks, **20,088 exact integer checks of Lemma 1.2's Corner $(1,0)/(0,1)$ $\alpha_1/\alpha_2$ zero-mode identities (1.3) and $4 c_{-,-}$ formula** (plus exceptional sets and $\ge \frac{2}{3}$ lower bound across all 122 fundamental discriminants $|D| \le 200$), **2,970 odd $\mathbb{Z}[\zeta_{p M}]$**, **768 even $\mathbb{Z}[\zeta_{4 M}]$**, and **199 cusp/$W_S$** exact integer checks of Lemma 3.2;
- **M2–M3**: Algebraic uniform derivative majorants $\frac{21}{16}, \frac{33}{16}$, finite-range local-density sampling, derived `199/196`-tail Euler ratio $\le 1.492350 < \frac{9}{4}$, and exact-$\mathbb{Q}$ enclosures $f_4(12) \ge 0.603357$, $F_2(12) \le 1.018874$ (`--scale 1`);
- **M4–M5**: All universal Theorem-1 affine endpoint/slope inequalities, $2^a \le a!(a+1)$ ($a \le 50$), strict No-Jump integer checks $A_K \cdot 2\mu\Theta < u_0^K$, and conservative $e^u - 1 \le u + u^2$ margins across all five presets (`--scale 1`, rounded outward, directly using the finite-$M_0$ uniform lower bound $c_{\mathrm{ratio}} = \frac{197}{200} = 0.985$ for Twin/Fixed-Polignac and $c_{\mathrm{ratio}} = \frac{2}{3}$ for Goldbach/Uniform-Polignac):
  - **Sub-Quad-Plus ($q \le x^{11/20}, K = 128$)**: Twin $\ge 0.439009 > 0.400$, Goldbach $\ge 0.299565 > 0.250$;
  - **Three-Fifths ($q \le x^{3/5}, K = 263$)**: Twin $\ge 0.441080 > 0.400$, Goldbach $\ge 0.299848 > 0.250$;
  - **Five-Eighths ($q \le x^{5/8}, K = 414$)**: Twin $\ge 0.439819 > 0.400$, Goldbach $\ge 0.298557 > 0.250$;
  - **Sub-3/2-Bridge ($q \le x^{13/20}, K = 988$)**: Twin $\ge 0.439343 > 0.400$, Goldbach $\ge 0.299566 > 0.250$;
  - **Exact-3/2-Power ($q \le x^{2/3}, x \ge q^{3/2}, K = 3793$)**: Twin $\ge 0.438848 > 0.400$, Goldbach $\ge 0.298931 > 0.250$;
- **M6**: Exact conductor-exponent ratios at literal $\eta = \frac{2}{3}$ ($x \ge q^{3/2}$): $\frac{200}{153}$ vs Package #47 preset ($\frac{32}{25} = 1.28\times$ vs its $\frac{25}{48}$ limit; $\frac{4}{3}\times$ vs $x \ge q^2$), $\frac{20}{9}$ vs Package #46 preset ($2\times$ vs its $\frac{1}{3}$ limit), $\frac{98}{3}$ vs Package #45, $\frac{20}{3}$ vs $V = 10$, $\frac{500}{3}$ vs Heath–Brown 1983, and Package #44 overlap $\log x \ge 3 > \frac{9}{4}$.

Choosing $M_0 = 201$ so that $3/\varphi_{\mathrm{sift}}^{\mathrm{cop}}(q, a) < 0.015$ ($c_{\mathrm{ratio}} > \frac{197}{200}$) yields Theorem 2(2), and Corollary 3 follows immediately from $\log x \ge 3$. $\square$
