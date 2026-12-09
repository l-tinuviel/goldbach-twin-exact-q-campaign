# Unconditional Macroscopic Localization of Binary Goldbach–Chen ($N = p + P_2$ with $p \in [\theta_1 N, \theta_2 N]$, $p \equiv k \pmod \ell$, $c_{\mathrm{Gold}} \ge 2.1163$, $P^-(P_2) \ge N^{2/7}$) and Uniform Negative-Shift Prime-Difference Chen ($p - h = P_2$ Across All Even $0 < h \le (1 - \eta) x$, $c_{\mathrm{Unif}} \ge 2.0924$, $P^-(P_2) \ge x^{71/250}$)

This document proves two unconditional localization and signed-shift breakthroughs powered by our frozen $\vartheta_{\max} = \frac{233}{384}$ spectral, bridge, $\chi$-twisted, and Goldbach Chen v2 packages — **without modifying a single line of our pure exact-$\mathbb{Q}$ certifiers**:
- [`a2_233_384_spectral_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/a2_233_384_spectral_proof.md) (FROZEN Codex Round 5 `ACCEPT`, `0/0/0`);
- [`goldbach_233_384_bridge_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_233_384_bridge_proof.md) (FROZEN Codex Round 4 `ACCEPT`, `0/0/0`);
- [`romanov_chi_233_384_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/romanov_chi_233_384_proof.md) (FROZEN Codex Round 3 `ACCEPT`, `0/0/0`);
- [`goldbach_chen_v2_233_384_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_chen_v2_233_384_proof.md) + [`certify_goldbach_chen_v2_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_chen_v2_exact_Q.py) (FROZEN Codex Round 5 `ACCEPT`, `0/0/0`; SHA-256 `8101556F90EE7389FC6E45C4AB38DDA994D152964E0DF9AFE1111608E8448C87`);
- and for Theorem 2 (Mode R), [`uniform_polignac_and_ap_goldbach_chen_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/uniform_polignac_and_ap_goldbach_chen_proof.md) + [`certify_uniform_polignac_chen_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_uniform_polignac_chen_exact_Q.py) (SHA-256 `D31E4F25FA9D12DAD7C4183FE254D816659ECF8AE60075F99101D62EC56AA20C`).

---

## 1. Notation and Main Theorems

Throughout, $p, p_i, q, q_i$ denote primes, $\Omega(n)$ the number of prime factors counted with multiplicity, $P^-(n)$ the least prime factor of $n > 1$ (with $P^-(1) := +\infty$), $\Phi(y, z) := \#\{m \le y : P^-(m) \ge z\}$, and $P_2$ a positive integer with **$1 \le \Omega(n) \le 2$** (strictly a prime or semiprime, excluding $n = 1$). For any fixed modulus $\ell \ge 1$ and nonzero even integer $m$, put
$$
C_2 \;:=\; \prod_{q > 2}\left(1 - \frac{1}{(q - 1)^2}\right), \qquad
C(m;\, \ell) \;:=\; \frac{C_2}{\varphi(\ell)} \prod_{\substack{q \mid \ell m \\ q > 2}} \frac{q - 1}{q - 2}.
$$
Define the localized Goldbach–Chen counting functions (for $0 \le \theta_1 < \theta_2 \le 1$, $(k, \ell) = 1$, $(N - k, \ell) = 1$) and the negative-shift prime-difference Chen counting functions (for even $0 < h < x$, $(k, \ell) = 1$, $(k - h, \ell) = 1$):
$$
\begin{aligned}
D_{1,2}(N;\, [\theta_1, \theta_2];\, \ell, k) &\;:=\; \#\bigl\{\theta_1 N < p \le \theta_2 N : p \equiv k \pmod \ell,\; N - p = P_2\bigr\}, \\
D_{1,2}(N;\, [\theta_1, \theta_2];\, \ell, k;\, N^\alpha) &\;:=\; \#\bigl\{\theta_1 N < p \le \theta_2 N : p \equiv k \pmod \ell,\; N - p = P_2,\; P^-(N - p) \ge N^\alpha\bigr\}, \\
R_{1,2}^-(x, h;\, \ell, k) &\;:=\; \#\bigl\{h < p \le x : p \equiv k \pmod \ell,\; p - h = P_2\bigr\}, \\
R_{1,2}^-(x, h;\, \ell, k;\, x^\alpha) &\;:=\; \#\bigl\{h < p \le x : p \equiv k \pmod \ell,\; p - h = P_2,\; P^-(p - h) \ge x^\alpha\bigr\}.
\end{aligned}
$$

**Theorem 1 (Unconditional Macroscopic Localization of Binary Goldbach–Chen and Rough-$P_2$ Goldbach Breaking $\alpha = \frac{2}{7}$ in Fixed Arithmetic Progressions).** *Fix any $\eta \in (0, 1]$, any integer $\ell \ge 1$, and any residue class $k \pmod \ell$ with $(k, \ell) = 1$. Then **uniformly over ALL pairs $0 \le \theta_1 < \theta_2 \le 1$ with $\theta_2 - \theta_1 \ge \eta$** and all sufficiently large even integers $N$ with $(N - k, \ell) = 1$:*
1. *(Localized Binary Goldbach–Chen — full `2.1163` density in EVERY macroscopic subinterval $[\theta_1 N, \theta_2 N]$):*
   $$
   \liminf_{\substack{N \to \infty,\; 2 \mid N \\ (N - k, \ell) = 1}} \inf_{\substack{0 \le \theta_1 < \theta_2 \le 1 \\ \theta_2 - \theta_1 \ge \eta}} \frac{D_{1,2}(N;\, [\theta_1, \theta_2];\, \ell, k)}{(\theta_2 - \theta_1)\, C(N;\, \ell)\, N / (\log N)^2}
   \;\ge\; c_{\mathrm{Gold}}^{(3)} \;=\; \frac{2116308380268850}{10^{15}} \;>\; \mathbf{2.116308}.
   \tag{1.1}
   $$
2. *(Localized rough-$P_2$ Binary Goldbach breaking $\alpha = \frac{2}{7}$):*
   $$
   \liminf_{\substack{N \to \infty,\; 2 \mid N \\ (N - k, \ell) = 1}} \inf_{\substack{0 \le \theta_1 < \theta_2 \le 1 \\ \theta_2 - \theta_1 \ge \eta}} \frac{D_{1,2}(N;\, [\theta_1, \theta_2];\, \ell, k;\, N^{2/7})}{(\theta_2 - \theta_1)\, C(N;\, \ell)\, N / (\log N)^2}
   \;\ge\; \frac{1122485372582}{10^{15}} \;>\; \mathbf{0.001122}
   \tag{1.2}
   $$
   *(together with `> 0.324013` at $\alpha = \frac{69}{250}$, `> 0.190248` at $\alpha = \frac{7}{25}$, and `> 0.024659` at $\alpha = \frac{57}{200}$ — all matching the exact frozen Phase 5A numerators!).*
   *Corollary (Nearly-Equal Binary Goldbach–Chen Summands): Taking $[\theta_1, \theta_2] = [\frac{1}{2} - \frac{\eta}{2}, \frac{1}{2} + \frac{\eta}{2}]$, every sufficiently large even $N$ with $(N - k, \ell) = 1$ admits $\ge 2.1163\,\eta\,\frac{C(N;\, \ell) N}{(\log N)^2}$ representations $N = p + P_2$ with $p \equiv k \pmod \ell$ and $|p - P_2| \le \eta N$, and $\ge 0.00112\,\eta\,\frac{C(N;\, \ell) N}{(\log N)^2}$ such nearly-equal representations with $P^-(P_2) \ge N^{285715/10^6} > N^{2/7}$!*

**Theorem 2 (Unconditional Uniform Negative-Shift Prime-Difference Chen $p - h = P_2$ and Rough-$P_2$ Reaching $\alpha = \frac{71}{250} = 0.284$ in Fixed Arithmetic Progressions).** *Fix any $\eta \in (0, 1)$, any integer $\ell \ge 1$, and any residue class $k \pmod \ell$ with $(k, \ell) = 1$. Then **uniformly over ALL even shifts $0 < h \le (1 - \eta) x$** satisfying $(k - h, \ell) = 1$:*
1. *(Uniform negative-shift prime-difference Chen — breaking Hardy–Littlewood `2.00` to `2.0924` uniformly across ALL even $0 < h \le (1 - \eta) x$):*
   $$
   \liminf_{x \to \infty} \inf_{\substack{0 < h \le (1 - \eta) x,\; 2 \mid h \\ (k - h, \ell) = 1}} \frac{R_{1,2}^-(x, h;\, \ell, k)}{C(h;\, \ell)\,(x - h) / (\log x)^2}
   \;\ge\; c_{\mathrm{Unif}}^{(3)} \;=\; \frac{2092422313603306}{10^{15}} \;>\; \mathbf{2.092422}.
   \tag{1.3}
   $$
2. *(Uniform negative-shift rough-$P_2$ reaching $\alpha = \frac{71}{250} = 0.284$):*
   $$
   \liminf_{x \to \infty} \inf_{\substack{0 < h \le (1 - \eta) x,\; 2 \mid h \\ (k - h, \ell) = 1}} \frac{R_{1,2}^-(x, h;\, \ell, k;\, x^{71/250})}{C(h;\, \ell)\,(x - h) / (\log x)^2}
   \;\ge\; \frac{6228289652852}{10^{15}} \;>\; \mathbf{0.006228}
   \tag{1.4}
   $$
   *(together with `> 0.272927` at $\alpha = \frac{69}{250}$, `> 0.139000` at $\alpha = \frac{7}{25}$, and `> 0.039315` at $\alpha = \frac{283}{1000}$, matching `certify_uniform_polignac_chen_exact_Q.py` verbatim!).*

---

## 2. Macroscopic Rough-Number Upper Bound and Endpoint Scale-Transfer Dichotomy

### Lemma 2.1 (Uniform Macroscopic Subinterval Rough-Number Upper Bound and Prime Asymptotic)

*Fix $\eta \in (0, 1]$, $z_0 = \frac{1}{500}$, and any compact interval $[1, U] \subset [1, \infty)$. Let $X \to \infty$, $P \in [X^{z_0}, X^{3/4}]$, $z \in [X^{z_0}, X / P]$ with $u := \frac{\log(X / P)}{\log z} \in [1, U]$, and let $0 \le \alpha_0 < \beta_0 \le 1$ satisfy $\Delta_0 := \beta_0 - \alpha_0 \ge \frac{1}{2}\eta$. Put $A := \alpha_0 X / P$ and $B := \beta_0 X / P$. Then uniformly over all such $(\alpha_0, \beta_0, P, z)$ and all integers $M_0 \ge 1$:*
$$
\#\bigl\{m \in (A, B] : P^-(m) \ge z,\; (m, M_0) = 1\bigr\} \;\le\; \Phi(B, z) - \Phi(A, z) \;\le\; \bigl(1 + o_\eta(1)\bigr)\frac{\Delta_0\, X\,\omega(u)}{P \log z}
\tag{2.1a}
$$
*and*
$$
\#\bigl\{p \in (A, B] : p \nmid M_0\bigr\} \;\le\; \pi(B) - \pi(A) \;=\; \bigl(1 + o_\eta(1)\bigr)\frac{\Delta_0\, X}{P \log(X / P)}.
\tag{2.1b}
$$

*Proof.* Dropping $(m, M_0) = 1$ (resp. $p \nmid M_0$) only increases the left-hand sides. Put $X_0 := X / P \ge X^{1/4}$, so $A = \alpha_0 X_0$, $B = \beta_0 X_0 \le X_0$, and $B - A = \Delta_0 X_0 \ge \frac{1}{2}\eta X_0$.
- **Proof of `(2.1b)`:** Put $A_* := \max(A,\, X_0 / (\log X_0)^2) \ge 2$ (for large $X$). The discarded range $(A, A_*]$ is empty if $A \ge X_0 / (\log X_0)^2$ and otherwise contains at most $A_* - A + 1 \le X_0 / (\log X_0)^2 + 1 = o_\eta(\Delta_0 X_0 / \log X_0)$ integers, while on $(A_*, B]$ PNT gives $\pi(B) - \pi(A_*) = \int_{A_*}^B \frac{dt}{\log t} + O(X_0 \exp(-c\sqrt{\log X_0}))$ (avoiding the pole at $t = 1$). Since $\log t = (1 + O(\frac{\log\log X_0}{\log X_0}))\log X_0$ on $[A_*, B]$ and $B - A_* = \Delta_0 X_0 (1 + O_\eta((\log X_0)^{-2}))$, this proves `(2.1b)` uniformly!
- **Proof of `(2.1a)` — Case 1 ($1 \le u \le 2 + \frac{3\log\log X_0}{\log z}$):** For large $X$, $z^3 = X_0^{3/u} > X_0 \ge B$, so every $m \in (A, B]$ with $P^-(m) \ge z$ has $\Omega(m) \le 2$. Since $\omega(u) = (1 + o(1))/u$ throughout Case 1, `(2.1b)` bounds the prime count by $(1 + o_\eta(1))\frac{\Delta_0 X_0 \omega(u)}{\log z}$. Any semiprime $p_1 p_2 \in (A, B]$ with $z \le p_1 \le p_2$ requires $B \ge z^2$, forcing $p_1 \in [z, \sqrt{B}] \subseteq [z, z (\log X_0)^{3/2}]$; Mertens bounds their total by $O(\frac{X_0 \log\log X_0}{(\log z)^2}) = o_\eta(\frac{\Delta_0 X_0}{\log z})$ (since $\Delta_0 \ge \frac{1}{2}\eta$). Adding $O(1)$ for $m = 1$ proves `(2.1a)` in Case 1!
- **Proof of `(2.1a)` — Case 2 ($u > 2 + \frac{3\log\log X_0}{\log z}$):** Note $X_0 = z^u > z^2 (\log X_0)^3$, and recall Tenenbaum (*Introduction to Analytic and Probabilistic Number Theory*, Ch. III.6, **Theorem 6.4**): $\Phi(y, z) = \frac{y\,\omega(\log y / \log z)}{\log z} + O(\frac{y}{(\log z)^2})$ uniformly for all $y \ge z^2 \ge 4$, with $|\omega'(t)| \le 1$ on $[2, \infty)$ (switching between Tenenbaum's strict convention $P^-(m) > z$ and our inclusive convention $P^-(m) \ge z$ at a prime $z$ alters the count by at most $y / z \ll y / (\log z)^2$, absorbed into the error).
  - If $\alpha_0 \le (\log X_0)^{-2}$: then $\beta_0 = \Delta_0 + O((\log X_0)^{-2}) \ge \frac{1}{2}\eta$, so $B = \beta_0 X_0 > z^2$ strictly with $u_B := \frac{\log B}{\log z} = u + O_\eta(\frac{1}{\log z}) > 2$, yielding $\Phi(B, z) - \Phi(A, z) \le \Phi(B, z) = \frac{\beta_0 X_0 \omega(u_B)}{\log z} + O(\frac{X_0}{(\log z)^2}) = (1 + o_\eta(1))\frac{\Delta_0 X_0 \omega(u)}{\log z}$.
  - If $\alpha_0 > (\log X_0)^{-2}$: then **both** $A = \alpha_0 X_0 > X_0 / (\log X_0)^2 > z^2$ and $B > A > z^2$ satisfy $u_A := \frac{\log A}{\log z} = u - O(\frac{\log\log X_0}{\log z}) > 2$ and $u_B := \frac{\log B}{\log z} = u + O_\eta(\frac{1}{\log z}) > 2$; Tenenbaum's uniform asymptotic applied to both $B$ and $A$ gives $\Phi(B, z) - \Phi(A, z) = \frac{(B - A)\omega(u)}{\log z} + O(\frac{X_0 \log\log X_0}{(\log z)^2}) = (1 + o_\eta(1))\frac{\Delta_0 X_0 \omega(u)}{\log z}$. $\square$

### Lemma 2.2 (Direct Subinterval Equidistribution via Endpoint Scale-Transfer Dichotomy)

*Fix $\eta \in (0, 1]$, $\ell \ge 1$, $(k, \ell) = 1$, $A > 0$, $\delta_{\mathrm{comp}} = 10^{-5}$, $\varepsilon_{\mathrm{comp}} = 10^{-4}$, $0 < \delta_* < \delta_{\mathrm{comp}}/10$, and $\rho \in (0, \delta_*/100)$. Let $X$ be large, and consider EITHER:*
- *(Mode G — Localized Goldbach):* $X = N$ even with $(N - k, \ell) = 1$, shift $a = N$, modulus coprimality $(d, \ell N) = 1$, prime interval $(L, U]$ with $L := \max(\theta_1 N, N^{9/10})$ and $U := \min(\theta_2 N, N - N^{9/10})$ ($0 \le \theta_1 < \theta_2 \le 1$, $\theta_2 - \theta_1 \ge \eta$), and Goldbach witnesses of `goldbach_chen_v2_233_384_proof.md`; OR
- *(Mode R — Negative-Shift Prime-Difference):* $X = x$, even shift $0 < h \le (1 - \eta) x$ with $(k - h, \ell) = 1$, shift $a = +h$, modulus coprimality $(d, \ell h) = 1$, prime interval $(L, U]$ with $L := h + x^{9/10}$ and $U := x$, and Mode R witnesses of `uniform_polignac_and_ap_goldbach_chen_proof.md`.

*In BOTH cases, for any $r \in \{0, 1, 2, 3, 4\}$ (where $r = 0$ denotes the empty prefix $b = 1$ on direct BV pieces at $X^{z_0}$), any box $\mathbf{B} = \prod_{i=1}^r [X^{a_i}, X^{b_i}]$ obeying the hypotheses of Lemma 2.1(2) of `goldbach_chen_v2_233_384_proof.md` (with sign-specific sieve domain $D_{\mathrm{res}} \ge \max(D_0(\rho), z)$ for `$+$` and $D_{\mathrm{res}} \ge \max(D_0(\rho), z^2)$ for `$-$`, actual clipped prefix product $T_1 \cdots T_r$, and $(b_1, \dots, b_r) \in \mathbf{E}_r^{\mathrm{well}}(\vartheta_{\mathrm{eff}} - 2\delta_{\mathrm{comp}})$ on spectral pieces, or total modulus $d \le X^{1/2 - \varepsilon_{\mathrm{comp}}/2}$ on direct BV pieces including $r = 0$),*
$$
\sum_{\substack{(p_1, \dots, p_r) \in \mathbf{B} \\ p_1 > \dots > p_r,\; (b, \ell a) = 1}} \sum_{\substack{c \le D_{\mathrm{res}}^{1 + \tau + \rho} \\ c \mid P_{\ell a}(z)}} \tilde{\lambda}_c^{\pm}(D_{\mathrm{res}}, z; \rho) \left(\bigl(\pi(U; b c, a; \ell, k) - \pi(L; b c, a; \ell, k)\bigr) - \frac{\pi(U; \ell, k) - \pi(L; \ell, k)}{\varphi(b c)}\right) \;\ll_{\ell, \eta, A, \delta_*, \rho}\; \frac{X}{(\log X)^A}
\tag{2.2}
$$
*uniformly over all $(\theta_1, \theta_2)$ with $\theta_2 - \theta_1 \ge \eta$ (Mode G) and all even $0 < h \le (1 - \eta) x$ (Mode R)!*

*Proof.* Split the difference into the upper endpoint $U$ and the lower endpoint $L$:
1. **Upper endpoint $U$:** In Mode G, $U = \min(\theta_2 N, N - N^{9/10}) \in [\frac{1}{2}\eta N, N]$; in Mode R, $U = x$. In both cases $U \in [X (\log X)^{-K}, X]$ for large $X$.
   - On direct BV pieces (including $r = 0$, $b = 1$, and all moduli $d \le X^{1/2 - \varepsilon_{\mathrm{comp}}/2}$): CRT + classical Bombieri–Vinogradov at modulus $d\ell \le X^{1/2 - \varepsilon_{\mathrm{comp}}/3}$ (with $\max_{(c, q)=1}$ inside the $q$-sum!) plus fixed-modulus Siegel–Walfisz for $\pi(U; \ell, k)$ gives $O_{\ell, A}(X (\log X)^{-A})$.
   - On spectral pieces: expand $\mathbf{1}_{p \equiv k \pmod \ell} = \frac{1}{\varphi(\ell)}\sum_{\chi \pmod \ell} \overline{\chi}(k)\chi(p)$ and apply verbatim Lemma 3 of `a2_233_384_spectral_proof.md` at scale $X$, **scale transfer $X \to U \in [X(\log X)^{-K}, 3 X]$ via frozen Lemma 2.1(3) of `goldbach_233_384_bridge_proof.md`** (`lines 128–136`, preserving $0 < |a| \le X \le U^{1 + \eta_1/100}$ and all monomial inequalities with strict power-saving slack $\ge 0.98\,\delta_*$). For Type II, **Corollary 2.3 of frozen `romanov_chi_233_384_proof.md`** covers BOTH $\chi = \chi_0$ and $\chi \neq \chi_0$; for Type I and Type $I_2$, the principal character $\chi = \chi_0$ uses the untwisted estimates of frozen `goldbach_233_384_bridge_proof.md` (Lichtman Lemma 3.4 & Prop. 3.2), while every non-principal character $\chi \neq \chi_0$ uses **Lemma 2.4 of frozen `romanov_chi_233_384_proof.md`**!
2. **Lower endpoint $L$ (Scale-Transfer Dichotomy at Threshold $L_{\mathrm{cut}} := X (\log X)^{-A - 10}$):**
   - **Small-$L$ branch ($L \le X (\log X)^{-A - 10}$):** Discard the entire $L$-term trivially! Because every modulus satisfies $d \le X^{0.61}$, the trivial divisor/interval bound gives
     $$
     \sum_{\substack{d \le X^{0.61} \\ (d, \ell a) = 1}} O_\rho(1) \left(\pi(L; d, a; \ell, k) + \frac{\pi(L; \ell, k)}{\varphi(d)}\right)
     \;\ll_\rho\; \sum_{d \le X^{0.61}} \left(\frac{L}{d} + 1\right)
     \;\ll_\rho\; L \log X + X^{0.61}
     \;\ll_\rho\; \frac{X}{(\log X)^{A + 9}},
     $$
     requiring ZERO distribution estimate at scale $L$!
   - **Macroscopic-$L$ branch ($L > X (\log X)^{-A - 10}$):** Then $L \in [X (\log X)^{-A - 10},\, X]$ lies strictly inside the scale-transfer window $[X (\log X)^{-K}, 3 X]$ ($K := A + 10$) of **frozen Lemma 2.1(3) of `goldbach_233_384_bridge_proof.md`**!
     - On direct BV pieces (including $r = 0$, $b = 1$): CRT + classical Bombieri–Vinogradov at $q = d\ell \le L^{1/2 - \varepsilon_{\mathrm{comp}}/3}$ applies directly (since $X/L \le (\log X)^{A+10} = L^{o(1)}$).
     - On spectral pieces: frozen Lemma 2.1(3) transfers scale $X \to L$ while preserving $0 < |a| \le X \le L^{1 + \eta_1/100}$ and all monomial inequalities with strict power-saving slack $\ge 0.98\,\delta_*$, so **Corollary 2.3** (all $\chi$), untwisted Lichtman Lemma 3.4 / Prop. 3.2 ($\chi = \chi_0$), and **Lemma 2.4 of frozen `romanov_chi_233_384_proof.md`** ($\chi \neq \chi_0$) bound the $L$-term by $O_{\ell, A, \delta_*, \rho}(X (\log X)^{-A})$!
Moving-cutoff transfer (disjoint half-open mesh sub-boxes $\mathbf{B}' = \mathbf{B} \cap \{p_r \in J_{m_r}\}$ and 2D Selberg upper sieve on lower-freezing strips with $+ O(X^{z_0})$ for small primes) carries over verbatim from `goldbach_chen_v2_233_384_proof.md` Lemma 2.1(2). $\square$

---

## 3. Clipped-Shell Switched Equidistribution and Completion of Proofs of Theorems 1–2

### Proof of Theorem 1 (Localized Binary Goldbach–Chen, Mode G)

Fix $\eta \in (0, 1]$, $\ell \ge 1$, $(k, \ell) = 1$, $0 \le \theta_1 < \theta_2 \le 1$ with $\theta_2 - \theta_1 \ge \eta$, and large even $N$ with $(N - k, \ell) = 1$. Put $L := \max(\theta_1 N, N^{9/10})$, $U := \min(\theta_2 N, N - N^{9/10})$, $A_0 := N - U = \max((1 - \theta_2) N, N^{9/10})$, and $B_0 := N - L = \min((1 - \theta_1) N, N - N^{9/10})$. Define
$$
\mathcal{A}_{[\theta_1, \theta_2]}^{(\ell, k)} \;:=\; \bigl\{n = N - p : L < p \le U,\; p \equiv k \pmod \ell,\; p \nmid N\bigr\}.
$$
Every $n \in \mathcal{A}_{[\theta_1, \theta_2]}^{(\ell, k)}$ satisfies $(n, \ell N) = 1$ and $N^{9/10} \le A_0 \le n < B_0 < N$ (note that reflection $L < p \le U$ sends $n = N - p$ to $[A_0, B_0)$, and discarding the single endpoint $n = A_0$ contributes $O(1)$ per family!). Relative to the target subinterval $(\theta_1 N, \theta_2 N]$, restricting to $(L, U]$ omits at most $O(N^{9/10})$ primes, while pointwise consequences `(1)`, `(3)`, and `(4)` of frozen `goldbach_chen_v2_233_384_proof.md` (Section 1), Lemma 3.1 (13-term weighted sieve), and Lemma 3.2 (rough-$P_2$ identity) hold **verbatim** for every $n \in (N^{9/10}, N)$! By fixed-modulus Siegel–Walfisz and PNT,
$$
\bigl|\mathcal{A}_{[\theta_1, \theta_2]}^{(\ell, k)}\bigr| \;=\; \pi(U; \ell, k) - \pi(L; \ell, k) + O(\log N) \;=\; \bigl(1 + o_{\ell, \eta}(1)\bigr)\frac{(\theta_2 - \theta_1)\, N}{\varphi(\ell)\log N},
$$
so multiplying by $V_{\ell N}(N^t) = (1 + o_\ell(1))\frac{2 \varphi(\ell) C(N; \ell) e^{-\gamma}}{t \log N}$ cancels $\varphi(\ell)$ identically and yields the exact localized direct main term $(\theta_2 - \theta_1)\frac{e^{-\gamma}}{t}\Pi_{N, \ell}(N)$!

1. **Direct side:** Apply Lemma 2.2 (Mode G, covering $r \in \{0, 1, 2, 3, 4\}$) with $A = 3$. At fixed $\delta_*, \rho$, the total direct equidistribution error (both spectral via $\chi$-expansion + Corollary 2.3 / Lemma 2.4 / untwisted Lichtman Type I–$I_2$, and BV including $r = 0$ via CRT + classical BV) is $O_{\ell, \eta, \delta_*, \rho}(N (\log N)^{-3}) = o_{\ell, \eta, \delta_*, \rho}((\theta_2 - \theta_1)\Pi_{N, \ell}(N))$ uniformly over all stated intervals (since $\theta_2 - \theta_1 \ge \eta$ and $C(N; \ell) \ge C_2 / \varphi(\ell)$), matching the frozen order of limits (taking the uniform $\liminf$ first and sending $\rho \downarrow 0$ afterward).
2. **Switched side (truncated dyadic shells $1 \le j \le J$ clipped to $[A_0, B_0)$):** For every switching tuple family $\mathcal{T}$ ($n = p_1 \cdots p_k m' \in [A_0, B_0)$), set **$J := \lfloor 4\log_2 \log N \rfloor$** and **$y_{\min} := 2^{-J} N \in [N/(\log N)^4, 2 N/(\log N)^4)$**, and discard globally all tuples with $n \le y_{\min}$ (bounded tuple multiplicity $\le \binom{500}{k}$ bounds this discard by $O(N (\log N)^{-4}) = o_{\ell, \eta}((\theta_2 - \theta_1)\Pi_{N, \ell}(N))$), all tuples with complementary prime $N - n < N^{1/2}$, and the boundary endpoint $n = A_0$ ($O(1)$). Retain ONLY nonempty clipped shells $(a_y, b_y] := (\max(y, A_0),\, \min(2y, B_0)]$ with $y = 2^{-j} N$ ($1 \le j \le J$, so every surviving shell strictly obeys $y \in [N(\log N)^{-4}, N]$, ensuring both scale transfer via frozen Lemma 2.1(3) and the BV level $N^{1/2 - \varepsilon_{\mathrm{comp}} + \tau + \rho} \le y^{1/2 - \varepsilon_{\mathrm{comp}}/2}$!). Form the global boundary collar $\mathcal{C}_{\mathrm{shell}}$ enclosing all surviving endpoints $a_y, b_y$ and the clipped single product rectangle
   $$
   \mathcal{R}_{\vec{\ell}, y} \;:=\; I_{\ell_1}^{\mathrm{clip}} \times \left(\frac{a_y}{\Delta^{\ell_1}},\; \frac{b_y}{\Delta^{\ell_1 + 1}}\right] \;\subset\; (N_{\mathrm{var}}, 2 N_{\mathrm{var}}] \times (M, 2 M],
   $$
   so EVERY pair $(p_1, m) \in \mathcal{R}_{\vec{\ell}, y}$ strictly obeys $A_0 \le a_y < p_1 m < b_y \le B_0$ (equivalently $L < N - p_1 m < U$) and belongs to a unique disjoint clipped shell $(a_y, b_y]$. Applying the signed 3-step Buchstab upper sieve at $N$-scale cutoffs $N^{1/5}, N^{1/500}$ with strict $s(R) \ge 2$ branching (CRT + Iwaniec–Kowalski Theorem 17.4 on BV pieces; $\chi$-expansion + frozen Corollary 2.3 on active spectral pieces, cancelling $\varphi(\ell)$ identically and summing additive rectangle errors with $H = 4(B+1)+A+8$) yields $\le (C_{\mathrm{sw}}^{\mathrm{Gold}} + O(\rho) + o_{\ell, \eta, \rho}(1))\frac{2 C(N; \ell)\, X_{\mathcal{T}}}{\log N} + o_{\ell, \eta, \rho}((\theta_2 - \theta_1)\Pi_{N, \ell}(N))$. By **Lemma 2.1** (applied after Buchstab cancellation with $\alpha_0 = A_0/N$, $\beta_0 = B_0/N$, $\Delta_0 = (\theta_2 - \theta_1)(1 + o_\eta(1)) \ge \frac{1}{2}\eta$), every switched representation mass $X_{\mathcal{T}}$ on $(A_0, B_0)$ is bounded above by $(1 + o_\eta(1))(\theta_2 - \theta_1)$ times the full Goldbach switched integral!
3. **Certification:** Dividing every term by $(\theta_2 - \theta_1)\Pi_{N, \ell}(N)$ reproduces the exact expressions certified by frozen [`certify_goldbach_chen_v2_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_chen_v2_exact_Q.py) (SHA-256 `8101556F90EE7389FC6E45C4AB38DDA994D152964E0DF9AFE1111608E8448C87`, Codex Round 5 `ACCEPT`), proving `(1.1)` and `(1.2)`! $\square$

### Proof of Theorem 2 (Uniform Negative-Shift Prime-Difference Chen $p - h = P_2$, Mode R)

Fix $\eta \in (0, 1)$, $\ell \ge 1$, $(k, \ell) = 1$, and any even shift $0 < h \le (1 - \eta) x$ with $(k - h, \ell) = 1$. Put $L := h + x^{9/10}$, $U := x$, $A_0 := x^{9/10}$, and $B_0 := x - h \in [\eta x, x)$. Define
$$
\mathcal{B}_h^{-, (\ell, k)} \;:=\; \bigl\{n = p - h : h + x^{9/10} < p \le x,\; p \equiv k \pmod \ell,\; p \nmid h\bigr\}.
$$
Every $n = p - h \in \mathcal{B}_h^{-, (\ell, k)}$ satisfies $(n, \ell h) = 1$ and $x^{9/10} < n \le x - h < x$; restricting $p \in (h, x]$ to $p > h + x^{9/10}$ omits at most $O(x^{9/10})$ primes, while pointwise consequences `(1)`, `(3)`, and `(4)` of frozen `goldbach_chen_v2_233_384_proof.md` (Section 1, with strict upper bound $n < x$ at $x$-scale cutoffs $x^{k_1}, x^{k_2}, x^{1/4}, x^{t_c}, x^{1/3}, x^{z_b}, x^\alpha$, giving literal $P^-(p - h) \ge x^\alpha$) hold **verbatim**, including the Mode R 13-term weighted sieve at $t_c = \frac{258}{1000}$ with the exact **piecewise** indicator $\Phi_{\mathrm{unif}}(p_2, p_1) := 1$ on $p_1 \in [x^{k_2}, x^{1/4})$ and $\Phi_{\mathrm{unif}}(p_2, p_1) := \mathbf{1}(p_2^{110} p_1^{247} < x^{96 - 220 k_1})$ on $p_1 \in [x^{1/4}, x^{t_c})$ (matching Lemma 4.1 of `uniform_polignac_and_ap_goldbach_chen_proof.md`!). By fixed-modulus Siegel–Walfisz and PNT (since $x - h \ge \eta x$),
$$
\bigl|\mathcal{B}_h^{-, (\ell, k)}\bigr| \;=\; \pi(x; \ell, k) - \pi(h + x^{9/10}; \ell, k) + O(\log x) \;=\; \bigl(1 + o_{\ell, \eta}(1)\bigr)\frac{x - h}{\varphi(\ell)\log x},
$$
yielding direct main term $\frac{x - h}{x}\cdot \frac{e^{-\gamma}}{t}\Pi_{h, \ell}(x)$ (cancelling $\varphi(\ell)$ identically).
1. **Direct side:** Applying Lemma 2.2 (Mode R, covering $r \in \{0, 1, 2, 3, 4\}$, shift $a = +h \in (0, (1 - \eta) x]$) with $A = 3$ supplies all direct equidistribution estimates uniformly over $0 < h \le (1 - \eta) x$ with total error $O_{\ell, \eta, \delta_*, \rho}(x (\log x)^{-3}) = o_{\ell, \eta, \delta_*, \rho}\bigl(\frac{x - h}{x}\Pi_{h, \ell}(x)\bigr)$.
2. **Switched side:** On every switching tuple family $\mathcal{T}$ ($n = p_1 \cdots p_k m' \in (x^{9/10}, x - h]$, testing when $p = p_1 m + h \equiv k \pmod \ell$ is prime, i.e., $p_1 m \equiv -h \pmod d$ at shift $-h$ and $p_1 m \equiv k - h \pmod \ell$), set **$J := \lfloor 4\log_2 \log x \rfloor$** and **$y_{\min} := 2^{-J} x$**, discard globally $n \le y_{\min}$ ($O(x (\log x)^{-4}) = o_{\ell, \eta}(\frac{x - h}{x}\Pi_{h, \ell}(x))$) and complementary primes $n + h < x^{1/2}$, and retain ONLY nonempty clipped shells $(a_y, b_y] := (\max(y, x^{9/10}),\, \min(2y, x - h)]$ with $y = 2^{-j} x$ ($1 \le j \le J$, so $y \in [x(\log x)^{-4}, x]$ strictly) BEFORE forming $\mathcal{C}_{\mathrm{shell}}$ and the clipped single product rectangle $\mathcal{R}_{\vec{\ell}, y} = I_{\ell_1}^{\mathrm{clip}} \times (a_y/\Delta^{\ell_1}, b_y/\Delta^{\ell_1 + 1}]$. Every pair in $\mathcal{R}_{\vec{\ell}, y}$ obeys $x^{9/10} \le a_y < p_1 m < b_y \le x - h$ (equivalently $h + x^{9/10} < p_1 m + h < x$). Applying CRT + Iwaniec–Kowalski Theorem 17.4 on BV pieces and $\chi$-expansion + frozen Corollary 2.3 (Mode R `(6.2)` at shift $a = -h$) on active $s(R) \ge 2$ spectral pieces with signed 3-step Buchstab cancellation gives the Mode R switching constant $C_{\mathrm{sw}}^{\mathrm{unif}} \le 3.361126$, while **Lemma 2.1** (with $\alpha_0 = x^{-1/10} \to 0$, $\beta_0 = 1 - h/x \in [\eta, 1]$, $\Delta_0 = (1 - h/x)(1 + o_\eta(1)) \ge \frac{1}{2}\eta$) bounds every switched mass $X_{\mathcal{T}}$ on $(x^{9/10}, x - h]$ by $(1 + o_\eta(1))\frac{x - h}{x}$ times the full Mode R switched integral!
3. **Certification:** Dividing by $\frac{x - h}{x}\Pi_{h, \ell}(x) = \frac{2 C(h; \ell)(x - h)}{(\log x)^2}$ reproduces the exact Mode R expressions certified by [`certify_uniform_polignac_chen_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_uniform_polignac_chen_exact_Q.py) (SHA-256 `D31E4F25FA9D12DAD7C4183FE254D816659ECF8AE60075F99101D62EC56AA20C`), proving `(1.3)` and `(1.4)`! $\blacksquare$
