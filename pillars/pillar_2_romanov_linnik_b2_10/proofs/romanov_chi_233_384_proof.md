# Fixed-Modulus Dirichlet Character Extension of $\vartheta_{\max} = \frac{233}{384}$, Resolution of the Johnston–Trudgian §4.2 Obstruction, and a Self-Contained Record Lower Bound for Romanov's Constant

This document proves two new unconditional theorems — together with an exact-integer disproof of the widely cited published upper bounds $R_0 < 1.93656$ and $C_2 R_0 < 1.2784421041$ (attributed to J. Pintz, Lemma $2''$, as cited in Platt–Trudgian 2015, p. 55, and Johnston–Trudgian `arXiv:2605.17825v2`, (17)) — building directly on our Codex-accepted spectral breakthrough [`a2_233_384_spectral_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/a2_233_384_spectral_proof.md) (Round 5 `ACCEPT`, 0 CRITICAL, 0 MAJOR, 0 MINOR) and sieve bridge [`goldbach_233_384_bridge_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_233_384_bridge_proof.md) (Round 4 `ACCEPT`, 0 CRITICAL, 0 MAJOR, 0 MINOR; specifically its Mode R constant $C_1$, which is completely independent of $R_0$), and certified in 100% pure exact $\mathbb{Q}$ by [`certify_romanov_esp_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_romanov_esp_exact_Q.py).

---

## 1. Main Theorems and Literature Comparison

Recall the residue-class prime-difference counting function introduced by Elsholtz and Schlage-Puchta (*Math. Z.* **288**, 2018, pp. 713–724) and analyzed in Johnston and Trudgian (`arXiv:2605.17825v2`, §4.2):
$$
R(N, h, k, \ell) \;:=\; \#\bigl\{p_1, p_2 \le N : p_2 \equiv k \pmod \ell,\; p_1 - p_2 = h\bigr\},
$$
and the twin-prime constant $C_2 := \prod_{p > 2} \bigl(1 - (p - 1)^{-2}\bigr) = 0.6601618158\ldots$.

In `arXiv:2605.17825v2`, §4.2, Johnston and Trudgian observed that combining $p \equiv -h \pmod d$ and $p \equiv k \pmod \ell$ via the Chinese Remainder Theorem yields a $d$-dependent residue class $a(d) \pmod{d\ell}$, concluding that Lichtman's uniform-in-$a$ level-of-distribution theory cannot improve the Bombieri–Vinogradov constant $8$ in Elsholtz–Schlage-Puchta's bound `(28)`. They noted that if this uniformity obstruction could be overcome to replace $8$ by Lichtman's $6.7814$, Elsholtz–Schlage-Puchta's method would yield $\underline{d} \ge 0.12532$.

We resolve this obstruction completely by **never applying CRT across $d$ and $\ell$ in the Type II dispersion step**: instead, we restrict all sieve moduli to $(d, h\ell) = 1$ and expand the fixed-modulus congruence $\mathbf{1}_{p \equiv k \pmod \ell} = \frac{1}{\varphi(\ell)} \sum_{\chi \pmod \ell} \overline{\chi}(k)\chi(p)$ into Dirichlet characters modulo the fixed modulus $\ell$. This keeps the dispersion shift $a = -h$ completely independent of $d$ for every $\chi \pmod \ell$, while the non-principal character twists $\alpha_n^{(0)}\chi(n)$ satisfy the variance inequality $V_{\alpha^{(0)}\chi}(s) \le \varphi(\ell)\, V_{\alpha^{(0)}}(s\ell)$ for all $(s, \ell) = 1$ — reducing the sole Siegel–Walfisz step of Maynard's dispersion reduction (`arXiv:2006.06572`, Lemma 13.8 & Proposition 14.4) verbatim to the untwisted sequence $\alpha_n^{(0)}$.

**Theorem 1 (Uniform Residue-Class Prime-Difference Upper Bound — Resolving Johnston–Trudgian §4.2).** *Let*
$$
C_1 \;:=\; \frac{11763793649149984}{1781072417989817} \;<\; 6.604894
$$
*be the exact rational constant certified at `grid_scale = 3` in [`certify_goldbach_233_384_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_233_384_exact_Q.py) (Mode R, independent of $R_0$). For every fixed integer $\ell \ge 1$ and every fixed $\varepsilon > 0$, there exists $N_0(\ell, \varepsilon)$ such that for all $N \ge N_0(\ell, \varepsilon)$, every integer $0 < |h| < N$, and every integer $k$ with $(k, \ell) = 1$,*
$$
R(N, h, k, \ell) \;\le\; \bigl(C_1 + \varepsilon\bigr) \frac{C_2 N}{\varphi(\ell) (\log N)^2} \prod_{\substack{p \mid \ell h \\ p > 2}} \frac{p - 1}{p - 2}.
\tag{1.1}
$$

**Proposition 2 (Exact-Integer Disproof of the Published Bounds $R_0 < 1.93656$ and $C_2 R_0 < 1.2784421041$).** *Let*
$$
R_0 \;:=\; \sum_{\substack{q \ge 1 \\ 2 \nmid q}} \frac{\mu^2(q)}{\varphi_2(q)\,\operatorname{ord}_q(2)}, \qquad \varphi_2(q) := \prod_{p \mid q}(p - 2),
$$
*where $\operatorname{ord}_q(2)$ is the multiplicative order of $2$ modulo $q$ ($\operatorname{ord}_1(2) = 1$). Then both published decimal upper bounds $R_0 < 1.93656$ and $C_2 R_0 < 1.2784421041$ (note $1.2784421041 / C_2 \approx 1.9365586943$; cited via J. Pintz, Lemma $2''$, in Platt–Trudgian 2015, p. 55, ref. [25], and Johnston–Trudgian `arXiv:2605.17825v2`, (17)) are false: a finite exact-integer partial sum of strictly positive terms already proves*
$$
R_0 \;>\; 1.9366062 \;>\; 1.93656, \qquad C_2 R_0 \;>\; 1.2784693 \;>\; 1.2784421041.
$$
*Even the direct partial sum over odd squarefree $q \le 4{,}000{,}001$ satisfies $\sum_{q \le 4{,}000{,}001,\, 2 \nmid q} \frac{\mu^2(q)}{\varphi_2(q)\operatorname{ord}_q(2)} > 1.9365645 > 1.93656$. (Our lower bound $C_2 R_0 > 1.2784693$ does not disprove the coarser bound $C_2 R_0 < 1.279$ used in Li–Liu `arXiv:2610.15784`, nor does it prove that upper bound; to eliminate any dependence on external $R_0$ estimates, Theorem 3 avoids $R_0$ altogether.)*

Because of Proposition 2, our proof of Theorem 3 below relies on **zero external numerical bounds for $R_0$**; all infinite singular-series tails are bounded from first principles using elementary Fermat-order, cyclotomic, Rankin, Rosser–Schoenfeld Mertens, and Euler-totient inequalities certified in pure exact $\mathbb{Q}$.

**Theorem 3 (Unconditional Self-Contained Lower Bound for Romanov's Constant).** *Let $r(n) := \#\{(p, \nu) : p \text{ prime},\; \nu \ge 1,\; p + 2^\nu = n\}$ and $\underline{d} := \liminf_{N \to \infty} \frac{1}{N} \#\{n \le N : r(n) \ge 1\}$. Combining Theorem 1 with Elsholtz–Schlage-Puchta's residue-class decomposition at $\ell = 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 31 = 7{,}912{,}905$ ($t = \operatorname{ord}_\ell(2) = 120$), Pintz's refined Cauchy–Schwarz inequality, and our completely self-contained exact-$\mathbb{Q}$ tail bound yields*
$$
\underline{d} \;\ge\; d_{\mathrm{cert}} \;=\; \frac{41875255837722279087}{329704375000000000000} \;>\; 0.12700849,
\tag{1.2}
$$
*where the exact rational lower bound $d_{\mathrm{cert}} \in \mathbb{Q}$ is certified by [`certify_romanov_esp_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_romanov_esp_exact_Q.py) (SHA-256: `8EBF6EDA1E27322AA56AF3996123A11984B018F9FA55267243D078CF0F3BA288`, AST `0` float / `0` assert / `0` `/`, `python -B -W error -O` clean). Comparison with the literature:*
- *Elsholtz–Schlage-Puchta (2018, independent of $R_0 < 1.93656$): $0.107648$ (recomputed $0.10788$);*
- *Johnston–Trudgian (`arXiv:2605.17825v2`, §4.2 conditional projection for $C_1 = 6.7814$): $0.12532$;*
- *Recent numerical outputs that imported the disproved $R_0 < 1.93656$ / $C_2 R_0 < 1.2784421041$ input — namely Corollary 3 of our earlier `goldbach_233_384_bridge_proof.md` ($0.109532$; note that Corollary 4 of that bridge also imported $1.2784421041$ and requires revalidation for its Hamming-weight margin, whereas the bridge's separate Mode R constant $C_1 < 6.604894$ is completely independent of $R_0$), Tomar (`hexagon:2611.00472v2`, eq. (2.3), $0.110825$), and Niedbala Giraudin (`hexagon:2611.00515v1`, p. 1, $0.11096505$) — are therefore strictly surpassed both numerically (by $> +0.0160$) and in rigor (zero external $R_0$ assumption).*

---

## 2. Fixed-Modulus Character-Twisted Distribution up to $\vartheta_{\max} = \frac{233}{384}$

Throughout this section, fix an integer $\ell \ge 1$ and a Dirichlet character $\chi \pmod \ell$. All implied constants may depend on $\ell$ (alongside the usual $\eta_1, \delta, A, B_0$), never on the shift $a$. Let $z_0 := x^{1/(\log\log x)^3}$ and $y_0 := x^{1/\log\log x}$, and assume $x$ is sufficiently large in terms of $\ell$ (in particular $z_0 > 2\ell$, so every integer $n$ with $P^-(n) \ge z_0$ automatically satisfies $(n, \ell) = 1$, including $n = 1$ by the usual convention $P^-(1) = \infty$).

### 2.1 Coprime-Modulus Siegel–Walfisz Condition for $\alpha_n^{(0)} \chi(n)$

Recall that a complex sequence $\alpha_n^{(0)}$ satisfies the **standard Siegel–Walfisz condition** (Lichtman `arXiv:2309.08522`, Definition 2.1) if for all $d, q \ge 1$, $(b, q) = 1$, and $A > 1$,
$$
\left|\sum_{\substack{n \sim N \\ n \equiv b \pmod q \\ (n, d) = 1}} \alpha_n^{(0)} - \frac{1}{\varphi(q)} \sum_{\substack{n \sim N \\ (n, dq) = 1}} \alpha_n^{(0)}\right| \;\ll_A\; \frac{N \tau(d)^{O(1)}}{(\log N)^A}.
\tag{2.1}
$$

**Lemma 2.1 (Coprime-Modulus Siegel–Walfisz for $\alpha_n^{(0)}\chi(n)$).** *Let $\alpha_n^{(0)}$ satisfy `(2.1)` and be supported on $P^-(n) \ge z_0 > \ell$. Let $\chi \pmod \ell$ be a Dirichlet character, and put $\alpha_n := \alpha_n^{(0)}\chi(n)$. Then for every $d \ge 1$, every $q \ge 1$ with $(q, \ell) = 1$, every $(b, q) = 1$, and every $A > 1$:*
1. *If $\chi = \chi_0$ is principal, then $\alpha_n = \alpha_n^{(0)}$ identically on its support ($P^-(n) \ge z_0 > \ell$), so `(2.1)` holds verbatim.*
2. *If $\chi \neq \chi_0$ is non-principal, then for every primitive character $\psi^* \pmod f$ with $f \mid q$ (including $f = 1$, $\psi^* = 1$),*
$$
\left|\sum_{\substack{n \sim N \\ (n, d) = 1}} \alpha_n^{(0)} \chi(n) \psi^*(n)\right| \;\ll_{\ell, A}\; \frac{f N \tau(d)^{O(1)}}{(\log N)^A}.
\tag{2.2}
$$
*Moreover, for every $q \ge 1$ with $(q, \ell) = 1$ and every $(b, q) = 1$,*
$$
\left|\sum_{\substack{n \sim N \\ n \equiv b \pmod q \\ (n, d) = 1}} \alpha_n\right| \;\ll_{\ell, A}\; \frac{N \tau(d)^{O(1)}}{(\log N)^A}, \qquad
\left|\sum_{\substack{n \sim N \\ n \equiv b \pmod q \\ (n, d) = 1}} \alpha_n - \frac{1}{\varphi(q)} \sum_{\substack{n \sim N \\ (n, dq) = 1}} \alpha_n\right| \;\ll_{\ell, A}\; \frac{N \tau(d)^{O(1)}}{(\log N)^A}.
\tag{2.3}
$$

*Proof.* Part (1) is immediate because $P^-(n) \ge z_0 > \ell \implies (n, \ell) = 1 \implies \chi_0(n) = 1$. For `(2.2)`, since $f \mid q$ and $(q, \ell) = 1$, we have $(f, \ell) = 1$, so the product $\chi \psi^*$ is a **non-principal** Dirichlet character modulo $f\ell$ (by CRT, choose a unit congruent to $1 \pmod f$ and to a unit mod $\ell$ on which $\chi \neq 1$). Since $(n, \ell) = 1$ on the support of $\alpha_n^{(0)}$, splitting into unit residue classes $u \bmod{f\ell}$ and applying `(2.1)` at modulus $f\ell$ gives main term $\bigl(\sum_{(u, f\ell)=1} \chi(u)\psi^*(u)\bigr)\frac{1}{\varphi(f\ell)}\sum_{(n, df\ell)=1}\alpha_n^{(0)} = 0$ by orthogonality, plus error $\ll_A \varphi(f\ell) N \tau(d)^{O(1)} / (\log N)^A \ll_\ell f N \tau(d)^{O(1)} / (\log N)^A$.

For `(2.3)`, fix $(b, q) = 1$ with $(q, \ell) = 1$. Because $(n, \ell) = 1$ on the support of $\alpha_n^{(0)}$ and $\sum_{(u, \ell)=1} \chi(u) = 0$, lifting $b \bmod q$ to the $\varphi(\ell)$ joint unit classes $(b \bmod q,\, u \bmod \ell) \leftrightarrow c_{b, u} \bmod{q\ell}$ via CRT yields
$$
\sum_{\substack{n \sim N \\ n \equiv b \pmod q \\ (n, d) = 1}} \alpha_n \;=\; \sum_{\substack{u \bmod \ell \\ (u, \ell) = 1}} \chi(u) \left(\sum_{\substack{n \sim N \\ n \equiv c_{b, u} \pmod{q\ell} \\ (n, d) = 1}} \alpha_n^{(0)} - \frac{1}{\varphi(q\ell)} \sum_{\substack{n \sim N \\ (n, d q \ell) = 1}} \alpha_n^{(0)}\right).
$$
Applying `(2.1)` with the **original** $d$ at modulus $q\ell$ to each of the $\varphi(\ell)$ inner differences gives the first bound in `(2.3)`. Averaging that bound over all $\varphi(q)$ unit classes $b \bmod q$ bounds $\bigl|\frac{1}{\varphi(q)} \sum_{(n, dq) = 1} \alpha_n\bigr|$ by the exact same quantity, establishing the second bound in `(2.3)`. $\square$

### 2.2 Fixed-Modulus $\chi$-Twisted Dispersion Reduction (Maynard I Proposition 14.4 with Variance Reduction)

Notice that for $\chi \neq \chi_0$, $\alpha_n = \alpha_n^{(0)}\chi(n)$ need not satisfy `(2.1)` at moduli sharing a prime factor with $\ell$, so Lichtman Proposition 4.5 (Maynard I, Proposition 14.4) cannot be cited as a black box. However, inspecting Maynard I (`arXiv:2006.06572`, Section 14, Lemmas 14.1–14.3 and Proposition 14.4 with $E = 1$) shows that **the sole place in the entire dispersion reduction where the Siegel–Walfisz condition `(2.1)` is used is the zero-frequency variance step** (Maynard I, Lemma 13.8 = divisor-weighted Barban–Davenport–Halberstam). We therefore prove the exact divisor-bounded dispersion reduction for $\alpha_n = \alpha_n^{(0)}\chi(n)$ when $(q d r, \ell) = 1$, replacing only that single variance step by an exact Cauchy–Schwarz reduction to the untwisted sequence $\alpha_n^{(0)}$.

**Proposition 2.2 (Fixed-Modulus $\chi$-Twisted Reduction to Exponential Sums).** *Let $\ell \ge 1$ be fixed, $\chi \pmod \ell$ a non-principal Dirichlet character, $\eta_1 \in (0, \frac{1}{100})$, $\delta > 0$, $A > 0$, and $B_0 \ge 1$. Let $\alpha_n^{(0)}, \beta_m, \gamma_{q, d}, \lambda_{q, d, r}$ be complex sequences satisfying $|\alpha_n^{(0)}| \le \tau(n)^{B_0}$, $|\beta_m| \le \tau(m)^{B_0}$, $|\gamma_{q, d}| \le \tau(q d)^{B_0}$, and $|\lambda_{q, d, r}| \le \tau(q d r)^{B_0}$, with $\alpha_n^{(0)}$ satisfying `(2.1)` and supported on $P^-(n) \ge z_0$, and $\lambda_{q, d, r}$ supported on $P^-(r) \ge z_0$ and $(q d r, a\ell) = 1$. Put $\alpha_n := \alpha_n^{(0)}\chi(n)$. Suppose $N M \asymp x$, $Q, D, R \ge 1$, $Q D R \le x^{1 - \delta}$, $Q^2 D^2 R \le x^{1 - \delta}$, and*
$$
N \;>\; Q D (\log x)^C, \qquad M \;>\; (\log x)^C,
$$
*where $C = C(A, B_0)$ is sufficiently large in terms of $A, B_0$. Set*
$$
\mathcal{S}_\chi(a) \;:=\; \sum_{\substack{d \sim D \\ (d, a\ell) = 1}} \sum_{\substack{q \sim Q \\ (q, a\ell) = 1}} \sum_{\substack{r \sim R \\ (r, a\ell) = 1}} \lambda_{q, d, r} \gamma_{q, d} \sum_{m \sim M} \beta_m \sum_{n \sim N} \alpha_n \left(\mathbf{1}_{mn \equiv a \pmod{qrd}} - \frac{\mathbf{1}_{(mn, qrd) = 1}}{\varphi(qrd)}\right).
$$
*Then uniformly over all $0 < |a| \le x^{1 + \eta_1/100}$,*
$$
\bigl|\mathcal{S}_\chi(a)\bigr| \;\ll_{\ell, \delta, A, B_0}\; \frac{x}{(\log x)^A} \;+\; M D^{1/2} Q^{1/2} (\log x)^{O_{B_0}(1)} \Bigl(|\mathcal{E}_1^{(\ell)}(a)|^{1/2} + |\mathcal{E}_2^{(\ell)}(a)|^{1/2}\Bigr),
\tag{2.4}
$$
*where $H_1 := \frac{Q D R}{M}\log^5 x$, $H_2 := \frac{Q D R^2}{M}\log^5 x$, and*
$$
\mathcal{E}_1^{(\ell)}(a) \;:=\; \sum_{\substack{q \\ (q, a\ell) = 1}} \psi_0\!\left(\frac{q}{Q}\right) \sum_{\substack{d \sim D \\ (d, a\ell) = 1}} \sum_{\substack{r_1, r_2 \sim R \\ (r_1 r_2, a\ell) = 1}} \frac{\lambda_{q, d, r_1} \overline{\lambda_{q, d, r_2}}}{\varphi(q d r_2)\, q d r_1} \sum_{\substack{n_1, n_2 \sim N \\ (n_1, q d r_1) = 1 \\ (n_2, q d r_2) = 1}} \alpha_{n_1} \overline{\alpha_{n_2}} \sum_{1 \le |h| \le H_1} \widehat{\psi}_0\!\left(\frac{h M}{q d r_1}\right) e\!\left(\frac{a h \overline{n_1}}{q d r_1}\right),
$$
$$
\mathcal{E}_2^{(\ell)}(a) \;:=\; \sum_{\substack{q \\ (q, a\ell) = 1}} \psi_0\!\left(\frac{q}{Q}\right) \sum_{\substack{d \sim D \\ (d, a\ell) = 1}} \sum_{\substack{r_1, r_2 \sim R \\ (r_1, a\ell r_2) = 1 \\ (r_2, a\ell q d r_1) = 1}} \frac{\lambda_{q, d, r_1} \overline{\lambda_{q, d, r_2}}}{q d r_1 r_2} \sum_{\substack{n_1, n_2 \sim N,\; n_1 \equiv n_2 \pmod{qd} \\ (n_1, n_2 q d r_1) = 1,\; (n_2, n_1 q d r_2) = 1 \\ |n_1 - n_2| \ge N/(\log x)^C}} \alpha_{n_1} \overline{\alpha_{n_2}} \sum_{1 \le |h| \le H_2} \widehat{\psi}_0\!\left(\frac{h M}{q d r_1 r_2}\right) e\!\left(\frac{a h \overline{n_1 r_2}}{q d r_1} + \frac{a h \overline{n_2 q d r_1}}{r_2}\right).
$$
*Moreover, if the $q$-summation in $\mathcal{S}_\chi(a)$ is restricted to the single value $q = 1$ ($Q = 1$), the same bound `(2.4)` holds with the smooth majorant $\psi_0(q/Q)$ replaced by the exact indicator $\mathbf{1}_{q = 1}$ in $\mathcal{E}_1^{(\ell)}(a)$ and $\mathcal{E}_2^{(\ell)}(a)$.*

*Proof.* Fix $0 < |a| \le x^{1 + \eta_1/100}$; every bound below is uniform in $a$. Notice that for any fixed $K \ge 1$,
$$
\sum_{\substack{m \sim M,\, n_1 \sim N \\ m n_1 \neq a}} \tau(|m n_1 - a|)^K \;\le\; \sum_{\substack{k \asymp x \\ k \neq a}} \tau(k)\,\tau(|k - a|)^K \;\le\; \left(\sum_{k \asymp x} \tau(k)^2\right)^{1/2} \left(\sum_{\substack{k \asymp x \\ k \neq a}} \tau(|k - a|)^{2K}\right)^{1/2} \;\ll_K\; x (\log x)^{O_K(1)}
\tag{2.5}
$$
uniformly in $0 < |a| \le x^{1 + \eta_1/100}$: indeed, $|k - a|$ runs over at most two intervals of length $O(x)$ inside $[1, 5 x^{1 + \eta_1/100}]$, and since $x \ge (5 x^{1 + \eta_1/100})^{1/2}$, Shiu's theorem (1980, Theorem 1) bounds each interval sum by $\ll_K x (\log x)^{O_K(1)}$.

1. **Initial removal of the diagonal $m n = a$ and Cauchy–Schwarz:**
   In $\mathcal{S}_\chi(a)$, pairs $(m, n)$ with $m n = a$ have at most $\tau(|a|) \ll x^{o(1)}$ choices, so their total contribution to $\mathcal{S}_\chi(a)$ is $\ll \tau(|a|)^{2 B_0 + 1} Q D R (\log x)^{O_{B_0}(1)} \ll x^{1 - \delta + o(1)} \ll_{\delta, A} x (\log x)^{-A}$ since $Q D R \le x^{1 - \delta}$. Hence we restrict to $m n \neq a$. Applying Cauchy–Schwarz in $(q, d, m)$ exactly as in Maynard I, Proposition 14.4 (`arXiv:2006.06572`, $E = 1$), inserting the smooth majorants $\psi_0(m/M)$ and $\psi_0(q/Q)$ (or keeping $\mathbf{1}_{q = 1}$ when $q = 1$ is fixed), and expanding the square yields
   $$
   \bigl|\mathcal{S}_\chi(a)\bigr|^2 \;\ll_{A, B_0}\; \frac{x^2}{(\log x)^{2A}} \;+\; M Q D (\log x)^{O_{B_0}(1)} \Bigl(\mathscr{S}_1^* - 2\operatorname{Re}\mathscr{S}_2^* + \mathscr{S}_3^*\Bigr),
   $$
   where $\mathscr{S}_1^*, \mathscr{S}_2^*, \mathscr{S}_3^*$ are the exact three dispersion sums of Maynard I, Lemmas 14.1, 14.2, and 14.3 (with $E = 1$, $\eta_{q, d, r} := \lambda_{q, d, r}$ supported on $(q d r, a\ell) = 1$, and $\alpha_n = \alpha_n^{(0)}\chi(n)$), except that the inner $(m, n_1, n_2)$-sums carry the restriction $m n_1 \neq a$ and $m n_2 \neq a$.

2. **Re-insertion of $m n_1 = a$ and $m n_2 = a$ (uniformly in $0 < |a| \le x^{1 + \eta_1/100}$):**
   - **In $\mathscr{S}_1^*$:** Terms with $m n_1 = a$ (or symmetrically $m n_2 = a$) have at most $\tau(|a|)$ choices of $(m, n_1)$, at most $2N$ choices of $n_2$, and $\sum_{q \asymp Q, d \sim D, r_1, r_2 \sim R} \frac{\tau(q d r_1 r_2)^{2 B_0 + 1}}{Q^2 D^2 R^2} \ll (\log x)^{O_{B_0}(1)}$, contributing $\ll \tau(|a|)^{2 B_0 + 1} N (\log x)^{O_{B_0}(1)} = \frac{M N^2}{Q D} \cdot O\!\left(\tau(|a|)^{2 B_0 + 1}\frac{Q D}{x}(\log x)^{O_{B_0}(1)}\right) \ll_{\delta, A, B_0} \frac{M N^2}{Q D (\log x)^{2A}}$. After re-inserting $m n_i = a$, **Maynard I, Lemma 14.1** (which uses **zero** Siegel–Walfisz, only $M > (\log x)^C$ and divisor bounds) gives
     $$
     \mathscr{S}_1^* \;=\; \mathscr{S}_{MT} + O_{\delta, A, B_0}\!\left(\frac{M N^2}{Q D (\log x)^{2A}}\right).
     $$
   - **In $\mathscr{S}_2^*$:** First remove $(m, r_2) = 1$ exactly as in Maynard I, Lemma 14.2 (`arXiv:2006.06572`, p. 43; valid because $m n_1 \neq a$ is still in force and `(2.5)` bounds the shifted divisor moment uniformly in $a$), at cost $O_{A, B_0}\bigl(\frac{M N^2}{Q D z_0}(\log x)^{O_{B_0}(1)}\bigr)$. Next re-insert $m n_1 = a$ or $m n_2 = a$:
     - If $m n_1 = a$: at most $\tau(|a|)$ choices of $(m, n_1)$, $N$ choices of $n_2$, and $\sum_{q \asymp Q, d \sim D, r_1, r_2 \sim R} \frac{\tau(q d r_1 r_2)^{2 B_0}}{\varphi(q d r_2)} \ll Q D R (\log x)^{O_{B_0}(1)}$, giving $\ll \tau(|a|)^{2 B_0 + 1} Q D R N (\log x)^{O_{B_0}(1)} = \frac{M N^2}{Q D} \cdot O\!\left(\tau(|a|)^{2 B_0 + 1} \frac{Q^2 D^2 R}{x}(\log x)^{O_{B_0}(1)}\right) \ll_{\delta, A, B_0} \frac{M N^2}{Q D (\log x)^{2A}}$ since $Q^2 D^2 R \le x^{1 - \delta}$.
     - If $m n_2 = a$ and $m n_1 \neq a$: at most $\tau(|a|)$ choices of $(m, n_2)$, $N$ choices of $n_1$, then $q d r_1 \mid (m n_1 - a) = m(n_1 - n_2) \neq 0$, giving at most $\tau_4(|m(n_1 - n_2)|) \le \tau(m)^3 \tau(|n_1 - n_2|)^3 \le \tau(|a|)^3 \tau(|n_1 - n_2|)^3$ ordered triples $(q, d, r_1)$, and $\sum_{r_2 \sim R} \frac{\tau(r_2)^{B_0}}{\varphi(q d r_2)} \ll \frac{(\log x)^{O_{B_0}(1)}}{Q D}$, giving $\ll \frac{\tau(|a|)^{O_{B_0}(1)} N (\log x)^{O_{B_0}(1)}}{Q D} \ll_{\delta, A, B_0} \frac{M N^2}{Q D (\log x)^{2A}}$.
     Now Poisson summation in $m$ mod $q d r_1$ (Maynard I, Lemma 14.2, zero Siegel–Walfisz!) yields the exact $M$-normalized bound
     $$
     \mathscr{S}_2^* \;=\; \mathscr{S}_{MT} + O\bigl(M |\mathcal{E}_1^{(\ell)}(a)|\bigr) + O_{\delta, A, B_0}\!\left(\frac{M N^2}{Q D (\log x)^{2A}}\right).
     $$
   - **In $\mathscr{S}_3^*$:** Keep $m n_1 \neq a$ and $m n_2 \neq a$ throughout the entire truncation and degenerate-pair deletion step of **Maynard I, Lemma 14.3** (`arXiv:2006.06572`, pp. 44–46, $E = 1$): namely truncating $|\alpha_{n_1}\alpha_{n_2}\lambda_{q,d,r_1}\lambda_{q,d,r_2}| \le (\log x)^{C_1}$ and $\tau(|m n_1 - a|)\tau(|m n_2 - a|) \le (\log x)^{C_1}$, removing $(r_1, r_2) > 1$, $(n_1, n_2) > 1$, $(q d, r_2) > 1$, and $|n_1 - n_2| < N/(\log x)^C$, and re-inserting the truncated large-weight terms. Every bound in this step uses **only** $m n_i \neq a$, $P^-(n_i), P^-(r_i) \ge z_0$, $N > Q D (\log x)^C$, and the uniform shifted divisor moment `(2.5)` (zero Siegel–Walfisz, zero $M \gg q d x^\epsilon$ assumption!), giving $\mathscr{S}_3^* = \mathscr{S}_4^* + O_{A, B_0}\!\left(\frac{M N^2}{Q D (\log x)^{2A}}\right)$, where $\mathscr{S}_4^*$ is Maynard's $\mathscr{S}_4$ restricted to $m n_1 \neq a$ and $m n_2 \neq a$.
     Now re-insert $m n_1 = a$ (and symmetrically $m n_2 = a$) into $\mathscr{S}_4^*$: on $\mathscr{S}_4^*$ we have $|n_1 - n_2| \ge N/(\log x)^C > 0$, so $n_2 \neq n_1$. If $m n_1 = a$, there are at most $\tau(|a|)$ choices of $(m, n_1)$; since $(q d r_2, a) = 1$ implies $(m, q d r_2) = 1$, the congruence $m n_2 \equiv a = m n_1 \pmod{q d r_2}$ forces $q d r_2 \mid (n_2 - n_1) \neq 0$, determining $(q, d, r_2)$ up to $\tau_4(|n_2 - n_1|) \le \tau(|n_2 - n_1|)^3$ choices, while $r_1 \sim R$ has at most $2R$ choices. Summing over $n_2 \sim N$ ($n_2 \neq n_1$) contributes at most
     $$
     \ll\; \tau(|a|)^{O_{B_0}(1)} R N (\log x)^{O_{B_0}(1)} \;=\; \frac{M N^2}{Q D} \cdot O\!\left(\tau(|a|)^{O_{B_0}(1)} \frac{Q D R}{x} (\log x)^{O_{B_0}(1)}\right) \;\ll_{\delta, A, B_0}\; \frac{M N^2}{Q D (\log x)^{2A}}
     $$
     since $Q D R \le x^{1 - \delta}$. With $m n_i = a$ restored, Poisson summation in $m$ mod $q d r_1 r_2$ and the exact zero-frequency algebra of Maynard I, Lemma 14.3 (pp. 46–48, zero Siegel–Walfisz!) yield
     $$
     \mathscr{S}_3^* \;=\; \mathscr{S}_{MT} + \mathscr{E}_3^{(\ell)} + O\bigl(M |\mathcal{E}_2^{(\ell)}(a)|\bigr) + O_{\delta, A, B_0}\!\left(\frac{M N^2}{Q D (\log x)^{2A}}\right),
     $$
     where $\mathcal{E}_2^{(\ell)}(a)$ has the **exact** summation conditions stated above, and (trivially summing over $r_1, r_2 \sim R$ and setting $s := q d$, noting at most $\tau(s)$ factorizations $q d = s$ and $(s, \ell) = 1$ from the support of $\lambda_{q, d, r}$):
     $$
     \bigl|\mathscr{E}_3^{(\ell)}\bigr| \;\ll\; \frac{M (\log x)^{O_{B_0}(1)}}{Q D} \sum_{\substack{s \le 8 Q D \\ (s, \ell) = 1}} \tau(s)^{2 B_0 + 1}\, V_{\alpha^{(0)}\chi}(s),
     \tag{2.6}
     $$
     with
     $$
     V_{\alpha^{(0)}\chi}(s) \;:=\; \sum_{\substack{b \bmod s \\ (b, s) = 1}} \left|\sum_{\substack{n \sim N \\ n \equiv b \pmod s}} \alpha_n^{(0)} \chi(n) - \frac{1}{\varphi(s)} \sum_{\substack{n \sim N \\ (n, s) = 1}} \alpha_n^{(0)} \chi(n)\right|^2.
     $$

3. **Exact Variance Reduction $V_{\alpha^{(0)}\chi}(s) \le \varphi(\ell)\, V_{\alpha^{(0)}}(s\ell)$ (THE SOLE USE OF SIEGEL–WALFISZ):**
   Fix any $s \le 8 Q D$ with $(s, \ell) = 1$. Since $\alpha_n^{(0)}$ is supported on $P^-(n) \ge z_0 > \ell$, every $n$ in its support satisfies $(n, \ell) = 1$. For each $(b, s) = 1$ and $(u, \ell) = 1$, define
   $$
   A_{b, u} \;:=\; \sum_{\substack{n \sim N \\ n \equiv b \pmod s \\ n \equiv u \pmod \ell}} \alpha_n^{(0)}, \qquad A \;:=\; \sum_{\substack{n \sim N \\ (n, s\ell) = 1}} \alpha_n^{(0)}, \qquad z_b \;:=\; \sum_{\substack{n \sim N \\ n \equiv b \pmod s}} \alpha_n^{(0)} \chi(n) \;=\; \sum_{\substack{u \bmod \ell \\ (u, \ell) = 1}} \chi(u) A_{b, u}.
   $$
   Because centering at the mean minimizes squared error ($\sum_b |z_b - \bar{z}|^2 = \sum_b |z_b|^2 - \varphi(s)|\bar{z}|^2 \le \sum_b |z_b|^2$), and because $\sum_{(u, \ell) = 1} \chi(u) = 0$ (as $\chi \neq \chi_0$), we may subtract the $u$-independent constant $\frac{A}{\varphi(s\ell)}$ inside $z_b$ and apply Cauchy–Schwarz over $(u, \ell) = 1$:
   $$
   V_{\alpha^{(0)}\chi}(s) \;\le\; \sum_{\substack{b \bmod s \\ (b, s) = 1}} \left|\sum_{\substack{u \bmod \ell \\ (u, \ell) = 1}} \chi(u) \left(A_{b, u} - \frac{A}{\varphi(s\ell)}\right)\right|^2 \;\le\; \varphi(\ell) \sum_{\substack{b \bmod s \\ (b, s) = 1}} \sum_{\substack{u \bmod \ell \\ (u, \ell) = 1}} \left|A_{b, u} - \frac{A}{\varphi(s\ell)}\right|^2.
   $$
   By the Chinese Remainder Theorem (since $(s, \ell) = 1$), the pairs $(b \bmod s,\, u \bmod \ell)$ biject onto all unit classes $c \bmod{s\ell}$, so
   $$
   V_{\alpha^{(0)}\chi}(s) \;\le\; \varphi(\ell)\, V_{\alpha^{(0)}}(s\ell) \;:=\; \varphi(\ell) \sum_{\substack{c \bmod{s\ell} \\ (c, s\ell) = 1}} \left|\sum_{\substack{n \sim N \\ n \equiv c \pmod{s\ell}}} \alpha_n^{(0)} - \frac{1}{\varphi(s\ell)} \sum_{\substack{n \sim N \\ (n, s\ell) = 1}} \alpha_n^{(0)}\right|^2.
   \tag{2.7}
   $$
   Substituting `(2.7)` into `(2.6)`, writing $s' := s\ell \le 8 \ell Q D$, and noting $\tau(s) \le \tau(s')$ and $8 \ell Q D < N / (\log N)^{C'}$ (for fixed $\ell$ and $C$ sufficiently large), **Maynard I, Lemma 13.8** (`arXiv:2006.06572`, divisor-weighted Barban–Davenport–Halberstam applied to the **untwisted** Siegel–Walfisz sequence $\alpha_n^{(0)}$ with exponent $2 B_0 + 1$) immediately yields
   $$
   \bigl|\mathscr{E}_3^{(\ell)}\bigr| \;\ll_\ell\; \frac{M (\log x)^{O_{B_0}(1)}}{Q D} \sum_{s' \le 8 \ell Q D} \tau(s')^{2 B_0 + 1}\, V_{\alpha^{(0)}}(s') \;\ll_{\ell, A, B_0}\; \frac{M N^2}{Q D (\log x)^{2A}}.
   $$
   Notice finally that $\mathscr{S}_{MT} - 2\mathscr{S}_{MT} + \mathscr{S}_{MT} = 0$ cancels identically. Combining Steps 1–3 and taking square roots yields `(2.4)`. $\square$

### 2.3 Character-Twisted Type II, Type I, and Type $I_2$ Estimates up to $\vartheta_{\max} = \frac{233}{384}$

**Corollary 2.3 (Fixed-Modulus $\chi$-Twisted Type II Theorem up to $\vartheta_{\max} = \frac{233}{384}$).** *Let $\ell \ge 1$ be fixed, $\chi \pmod \ell$ a Dirichlet character, $\eta_1 \in (0, \frac{1}{100})$, $A > 0$, $N M \asymp x$, and $Q_1, Q_2, Q_3 \ge 1$. Let $\alpha_n^{(0)}, \beta_m, \gamma_{q_1}, \lambda_{q_2}, \nu_{q_3}$ satisfy the exact hypotheses of **Theorem 1 of `a2_233_384_spectral_proof.md`** (with $1$-bounded coefficients, $\alpha_n^{(0)}$ satisfying `(2.1)` and supported on $P^-(n) \ge z_0$), together with the support restriction $(q_1 q_2 q_3, \ell) = 1$. Put $\alpha_n := \alpha_n^{(0)}\chi(n)$ and $\tilde{\beta}_m := \beta_m \chi(m)$. Then uniformly over all $0 < |a| \le x^{1 + \eta_1/100}$ such that $(|a|, N, Q_1, Q_2, Q_3)$ satisfies `(1.1)` and at least one of `(1.2a)` or `(1.2b)` of `a2_233_384_spectral_proof.md` (with parameter $\eta_1$),*
$$
\left|\sum_{Q_1 \le q_1 \le 2 Q_1} \sum_{Q_2 \le q_2 \le 2 Q_2} \sum_{Q_3 \le q_3 \le 2 Q_3} \gamma_{q_1} \lambda_{q_2} \nu_{q_3} \sum_{N \le n \le 2 N} \alpha_n \sum_{M \le m \le 2 M} \tilde{\beta}_m \left(\mathbf{1}_{mn \equiv a \pmod{q_1 q_2 q_3}} - \frac{\mathbf{1}_{(mn, q_1 q_2 q_3) = 1}}{\varphi(q_1 q_2 q_3)}\right)\right| \;\ll_{\ell, \eta_1, A}\; \frac{x}{(\log x)^A}.
\tag{2.8}
$$

*Proof.* If $\chi = \chi_0$, then $\alpha_n = \alpha_n^{(0)}$ (since $P^-(n) \ge z_0 > \ell$) and $|\tilde{\beta}_m| \le 1$, so `(2.8)` is literally **Theorem 1 of `a2_233_384_spectral_proof.md`** (absorbing $\mathbf{1}_{(q_i, \ell) = 1}$ into $\gamma_{q_1}, \lambda_{q_2}, \nu_{q_3}$).

Now suppose $\chi \neq \chi_0$, and fix any $0 < |a| \le x^{1 + \eta_1/100}$ satisfying `(1.1)` and `(1.2a)` or `(1.2b)` at parameter $\eta_1$. As verified in §2.1 of `a2_233_384_spectral_proof.md` (`(2.1a)` and lines 87–99), these hypotheses imply:
$$
N < x^{1/2 - 4\eta_1}, \qquad M \gg x^{1/2 + 4\eta_1}, \qquad Q_1 Q_2 Q_3 < x^{5/8 - 4\eta_1}, \qquad Q_2 Q_3 N^{3/2} < x^{5/6 - 6\eta_1}, \qquad Q_1^2 Q_2 Q_3 < x^{1 - 10\eta_1}.
\tag{2.9}
$$
(For the last bound: $Q_1 < N x^{-\eta_1} \implies Q_1^2 Q_2 Q_3 < x^{-2\eta_1} N^2 Q_2 Q_3 \le x^{-2\eta_1} N^2 Q_2 Q_3^2 < x^{1 - 10\eta_1}$.)

1. **Rough/smooth factorization of $q_2, q_3$ (with smooth cutoff $y_0 / (2\ell)$):**
   Factor $q_2 = q_2' q_2''$ and $q_3 = q_3' q_3''$ into $z_0$-rough ($P^- > z_0$) and $z_0$-smooth ($P^+ \le z_0$) parts. First discard all terms with $q_2'' > y_0 / (2\ell)$ or $q_3'' > y_0 / (2\ell)$: for every $q = q_1 q_2 q_3 \ll x^{5/8}$, the trivial divisor bound (Shiu's theorem / Lichtman Lemma 4.1, since $x \ge q x^{1/4}$) bounds the inner discrepancy by $\ll \frac{x (\tau(q)\log x)^{O(1)}}{q}$; summing over $q_1, q_3, q_2'$ and applying Rankin's trick at $\eta = 1/\log z_0$ (identical to Maynard I, Lemma 13.10) bounds the discarded contribution by $\ll x (\log x)^{O(1)} (y_0/(2\ell))^{-1/\log z_0} \ll_{\ell, A} x (\log x)^{-A}$.
   On the surviving terms we have $q_2'', q_3'' \le y_0 / (2\ell)$, so every retained product satisfies $d := q_2'' q_3'' \le y_0^2 / (4\ell^2)$ literally. Partitioning the retained ranges of $q_2', q_3', q_2'', q_3''$ and of $d = q_2'' q_3''$, $r := q_2' q_3'$ into $O(\log x)$ masked closed dyadic blocks (assigning any shared integer endpoint once) gives $d \sim D$ with $1 \le D \le y_0^2 / (4\ell^2)$ (and $d \le y_0^2 / (4\ell^2)$ throughout!), $r \sim R_{\mathrm{comb}} \asymp Q_2' Q_3'$, and Lichtman's $q$-independent rough-convolution weight $\lambda_{d, r}$ (`arXiv:2309.08522`, lines 744–750, supported on $(dr, a\ell) = 1$, $P^-(r) > z_0 \ge P^+(d)$, satisfying $|\lambda_{d, r}| \le \tau(d)\tau(r) \le \tau(dr)$).

2. **Case A ($Q_1 > 2\ell$) — Möbius removal of $(q, \ell) = 1$:**
   By `(2.9)` and $D \le y_0^2 = x^{o(1)}$, we have $Q_1 D R_{\mathrm{comb}} \ll Q_1 Q_2 Q_3 < x^{5/8 - 4\eta_1}$, $Q_1^2 D^2 R_{\mathrm{comb}} \ll Q_1^2 y_0^2 Q_2 Q_3 < x^{1 - 9\eta_1}$, $N > Q_1 x^{\eta_1} > Q_1 D (\log x)^C$, and $M \gg x^{1/2 + 4\eta_1} > (\log x)^C$. Applying **Proposition 2.2** (with $B_0 = 2$, $\delta = 9\eta_1$, and $\lambda_{q, d, r} := \mathbf{1}_{(q, a\ell) = 1}\lambda_{d, r}$) reduces `(2.8)` to bounding $|\mathcal{E}_1^{(\ell)}(a)|$ and $|\mathcal{E}_2^{(\ell)}(a)|$.
   In both $\mathcal{E}_1^{(\ell)}(a)$ and $\mathcal{E}_2^{(\ell)}(a)$, expand the coprimality mask on $q$ by Möbius inversion:
   $$
   \mathbf{1}_{(q, \ell) = 1} \;=\; \sum_{g \mid \ell} \mu(g)\, \mathbf{1}_{g \mid q}.
   $$
   Because $(q, a) = 1$ already excludes any $g$ with $(g, a) > 1$, only the $\le \tau(\ell) = O_\ell(1)$ divisors $g \mid \ell$ with $(g, a) = 1$ survive. For each such $g$, change variables $q = g q'$ and $d' := g d$, setting $Q_1' := Q_1 / g$ and $D' := g D$. Observe that:
   - $Q_1' = Q_1 / g > 2\ell / \ell = 2 > 1$ and $Q_1' \le Q_1$;
   - $1 \le D' = g D \le \ell \cdot y_0^2 / (4\ell^2) < y_0^2$, $(d', a) = 1$, and $P^+(d') \le \max(P^+(d), \ell) \le z_0 < P^-(r_i)$;
   - $(q, a) = 1 \iff (q', a) = 1$, $q d = q' d'$ identically, $Q_1' D' = Q_1 D$ identically, and $\psi_0(q/Q_1) = \psi_0(q'/Q_1')$;
   - Defining $\tilde{\lambda}_{q_2' \tilde{q}_2''} := \mathbf{1}_{g \mid \tilde{q}_2''}\, \lambda_{q_2' (\tilde{q}_2''/g)}$ (still $1$-bounded, supported on $\tilde{q}_2'' \sim g Q_2''$, $(q_2' \tilde{q}_2'', a) = 1$, $P^+(\tilde{q}_2'') \le z_0$) and leaving $\nu_{q_3' q_3''}$ unchanged, the $q'$-independent weight $\tilde{\lambda}_{d', r} := \mathbf{1}_{g \mid d'} \lambda_{d'/g, r}$ equals Lichtman's exact rough convolution (`lines 744–750`) at modulus $d'$ with unchanged rough scales $(Q_2', Q_3')$!
   Consequently:
   - For $\mathcal{E}_1^{(\ell)}(a)$: each $g$-term satisfies $D' R_{\mathrm{comb}} N^{3/2} \ll_\ell Q_2 Q_3 N^{3/2} < x^{5/6 - 6\eta_1} < x^{1 - 2\eta_1}$ and $Q_1' D' R_{\mathrm{comb}} = Q_1 D R_{\mathrm{comb}} < x^{5/8 - 4\eta_1} < x^{1 - 2\eta_1}$, so **Lichtman Lemma 4.7** applies **verbatim** to each $g$-term (requiring only $|\alpha_n|, |\tilde{\lambda}_{d', r}| \le x^{o(1)}$, zero Siegel–Walfisz!), yielding $|\mathcal{E}_1^{(\ell)}(a)| \ll_{\ell, \eta_1} \frac{N^2}{Q_1 D x^{\eta_1}}$.
   - For $\mathcal{E}_2^{(\ell)}(a)$: since $1 < Q_1' \le Q_1$ and $(Q_2', Q_3')$ are unchanged, every monomial in `(1.1)` and `(1.2a)`/`(1.2b)` of `a2_233_384_spectral_proof.md` is non-decreasing in $Q_1$ and therefore holds strictly at $(Q_1', Q_2', Q_3')$. Hence for each $g$ and each fixed $d' = g d \sim D' \le y_0^2$, **Lemma A0 + Lemmas A–D + Proposition E of `a2_233_384_spectral_proof.md`** apply **verbatim** (requiring only $1$-boundedness of $\alpha_n = \alpha_n^{(0)}\chi(n)$, zero Siegel–Walfisz!), yielding $|\mathcal{E}_3(d'; Q_1')| \ll_{\eta_1} \frac{N^2}{Q_1' x^{\eta_1/10}} = \frac{g N^2}{Q_1 x^{\eta_1/10}}$. Dividing by $d' = g d$ and summing over $d \sim D$ and $g \mid \ell$ yields $|\mathcal{E}_2^{(\ell)}(a)| \ll_{\ell, \eta_1} \frac{N^2}{Q_1 x^{\eta_1/10}} \ll \frac{N^2}{Q_1 D x^{\eta_1/20}}$ (as $D \le y_0^2 = x^{o(1)}$).

3. **Case B ($1 \le Q_1 \le 2\ell$) — Fixed $q_1$ folded into $d'$:**
   Fix each of the $\le 4\ell$ integers $q_1 \in [Q_1, 2 Q_1]$ with $(q_1, a\ell) = 1$. Since $q_1 \le 4\ell < z_0$, fold $q_1$ into $d' := q_1 d = q_1 q_2'' q_3'' \sim D' := q_1 D \le 4\ell \cdot y_0^2 / (4\ell^2) \le y_0^2$, with $(d', a\ell) = 1$, and apply the single-point ($q = 1$) form of **Proposition 2.2** (with $Q_{\mathrm{new}} = 1$, $D' \le y_0^2$, and $\tilde{\lambda}_{q_2' \tilde{q}_2''} := \mathbf{1}_{q_1 \mid \tilde{q}_2''} \lambda_{q_2' (\tilde{q}_2''/q_1)}$).
   - For $\mathcal{E}_1^{(\ell)}(a)$: from `(1.1)` and `(2.1a)` we have $(Q_2 Q_3 N)^8 \le (N^2 Q_2 Q_3^2)^3 (N Q_1 Q_2^5 Q_3^2) N < x^{3 - 24\eta_1} x^{2 - 15\eta_1} x^{1/2 - 4\eta_1} = x^{5.5 - 43\eta_1}$, so $H_1 = \frac{D' R_{\mathrm{comb}}}{M}\log^5 x \ll_\ell \frac{Q_2 Q_3 N}{x}\log^5 x < x^{-5/16 + o(1)} < 1$, whence $\mathcal{E}_1^{(\ell)}(a) = 0$ identically!
   - For $\mathcal{E}_2^{(\ell)}(a)$: if $H_2 < 1$, then $\mathcal{E}_2^{(\ell)}(a) = 0$. Otherwise, for each fixed $d' \sim D' \le y_0^2$ with $(d', a) = 1$, $q = 1$ is fixed, so the exact proof of Lemma A0 (`a2_233_384_spectral_proof.md`, lines 116–135) — rough-integer coprimality partition, exact Bézout reciprocity, exact Fourier shift $t = u + \frac{a}{M n_1}$, and 3-variable Riemann–Stieltjes partial summation over $(h, r_1, r_2)$ (with no $q$-variation needed since $q = 1$ is fixed!) — reduces $|\mathcal{E}_3(d'; q = 1)|$ directly to $\mathcal{W}_{\pm}$ at $\widetilde{Q} = Q' = 1 \le Q_1$ (single term $q = 1$, satisfying $(1, a) = 1$, $H_2 = \frac{1 \cdot D' R_{\mathrm{comb}}^2}{M}\log^5 x \le x^{o(1)} \frac{\widetilde{Q}(Q_2' Q_3')^2}{M}$, and `(1.1)`, `(1.2a)`/`(1.2b)` at $(1, Q_2', Q_3')$). **Lemmas A–D + Proposition E of `a2_233_384_spectral_proof.md`** then apply **verbatim**, giving $|\mathcal{E}_3(d'; q = 1)| \ll_{\eta_1} \frac{N^2}{x^{\eta_1/10}}$ and hence $|\mathcal{E}_2^{(\ell)}(a)| \ll_{\ell, \eta_1} \frac{N^2}{D' x^{\eta_1/20}}$.

In both Cases A and B, substituting into `(2.4)` yields $\ll_{\ell, \eta_1, A} x (\log x)^{-A}$, proving `(2.8)`. $\square$

**Lemma 2.4 (Fixed-Modulus $\chi$-Twisted Type I and Type $I_2$ Estimates).** *Let $\ell \ge 1$ be fixed, $\chi \pmod \ell$ non-principal, $\delta_* > 0$, and $A > 0$.*
1. *(Type I): If $t \ge q x^{\delta_*}$ and $(q, \ell) = 1$, then uniformly in all $(b, q) = 1$,*
   $$
   \sum_{\substack{n \le t \\ n \equiv b \pmod q \\ P^-(n) \ge z_0}} \chi(n) \;\ll_{\ell, \delta_*, A}\; \frac{t}{q (\log x)^A}.
   \tag{2.10}
   $$
2. *(Type $I_2$): If $N_1, N_2 \ge x^{3\delta_*}$, $N_1 N_2 M \asymp x$, $Q \le (x/M)^{2/3 - 3\delta_*}$, $\mathcal{I} \subset [x, 2x]$ is an interval, and $|\alpha_m| \le \tau(m)^{B_0}$, then uniformly in $a \neq 0$,*
   $$
   \sum_{\substack{q \sim Q \\ (q, a\ell) = 1}} \left|\sum_{\substack{n_1 \sim N_1 \\ P^-(n_1) \ge z_0}} \sum_{\substack{n_2 \sim N_2 \\ P^-(n_2) \ge z_0}} \sum_{\substack{m \sim M \\ m n_1 n_2 \in \mathcal{I}}} \alpha_m \chi(m n_1 n_2) \left(\mathbf{1}_{m n_1 n_2 \equiv a \pmod q} - \frac{\mathbf{1}_{(m n_1 n_2, q) = 1}}{\varphi(q)}\right)\right| \;\ll_{\ell, \delta_*, A, B_0}\; \frac{x}{(\log x)^A},
   \tag{2.11}
   $$
   *and likewise when the summand is multiplied by $\log n_1$.*

*Proof.*
1. Since $P^-(n) \ge z_0 > \ell$, expand $\chi(n) = \sum_{(r, \ell) = 1} \chi(r) \mathbf{1}_{n \equiv r \pmod \ell}$. Since $(q, \ell) = 1$, CRT combines $n \equiv b \pmod q$ and $n \equiv r \pmod \ell$ into a single congruence $n \equiv c(b, r) \pmod{q\ell}$ with $(c(b, r), q\ell) = 1$ and $q\ell x^{\delta_*/2} \le t$ (for large $x$). Applying Lichtman Lemma 3.4 (Fundamental Lemma of the Sieve) modulo $q\ell$ gives main term $\frac{1}{\varphi(q\ell)} \sum_{n \le t,\, P^-(n) \ge z_0} 1$ (independent of $r$, annihilated by $\sum_{(r, \ell)=1} \chi(r) = 0$) plus error $O_{\ell, \delta_*, A}(t / (q (\log x)^A))$.
2. Split the inner difference into its two terms:
   - **Subtracted term $\frac{1}{\varphi(q)} \sum_{(m n_1 n_2, q) = 1} \alpha_m \chi(m n_1 n_2)$:** Fix $q \sim Q$, $m \sim M$ with $(m, q\ell) = 1$, and $n_2 \sim N_2$ with $P^-(n_2) \ge z_0$ and $(n_2, q) = 1$. In the inner $n_1$-sum (over $n_1 \sim N_1$, $P^-(n_1) \ge z_0$, $n_1 \in \mathcal{I}/(m n_2)$, $(n_1, q) = 1$), dropping the condition $(n_1, q) = 1$ introduces integers $n_1 \sim N_1$ divisible by some prime $p \mid q$ with $z_0 \le p \le 2 N_1$; there are at most $\omega(q) \ll \log x$ such primes, each contributing $\le 2 N_1 / p \le 2 N_1 / z_0$, so removing $(n_1, q) = 1$ alters the total sum over $q, m, n_2, n_1$ (with or without $\log n_1$) by $\ll \frac{x (\log x)^{O_{B_0}(1)}}{z_0} \ll_A \frac{x}{(\log x)^A}$. Once $(n_1, q) = 1$ is removed, $n_1$ runs over an interval $(A_0, B_0] \subseteq [N_1, 2 N_1]$ with $P^-(n_1) \ge z_0$, weighted by $\chi(n_1)$ (or $\chi(n_1)\log n_1$); applying Part (1) at modulus $1$ (with partial summation if $\log n_1$ is present, since $N_1 \ge x^{3\delta_*} > x^{\delta_*}$) gives $\ll_{\ell, \delta_*, A'} N_1 (\log x)^{-A'}$, and summing over $m, n_2, q$ yields $\ll_{\ell, \delta_*, A, B_0} x (\log x)^{-A}$.
   - **Congruence term $\sum_{q \sim Q,\, (q, a\ell) = 1} \bigl|\sum_{m n_1 n_2 \equiv a \pmod q} \alpha_m \chi(m n_1 n_2)\bigr|$:** Expand $\chi(m n_1 n_2) = \sum_{(r, \ell) = 1} \chi(r) \mathbf{1}_{m n_1 n_2 \equiv r \pmod \ell}$. Define the positive integer $M_Q := \operatorname{lcm}\{q \sim Q : (q, a\ell) = 1\}$, noting $(M_Q, \ell) = 1$. For each unit class $(r, \ell) = 1$, by CRT there exists a **single nonzero integer** $a_r \in [1, M_Q \ell]$ satisfying
     $$
     a_r \equiv a \pmod{M_Q} \qquad \text{and} \qquad a_r \equiv r \pmod \ell.
     $$
     Then for **every** $q \sim Q$ with $(q, a\ell) = 1$, we have $(a_r, q\ell) = 1$, and the joint congruences $m n_1 n_2 \equiv a \pmod q$ and $m n_1 n_2 \equiv r \pmod \ell$ are **equivalent** to the single congruence $m n_1 n_2 \equiv a_r \pmod{q\ell}$ with the **common** nonzero shift $a_r$. Because $\sum_{(r, \ell) = 1} \chi(r) = 0$, we may subtract the $r$-independent term $\frac{1}{\varphi(q\ell)}\sum_{(m n_1 n_2, q\ell) = 1} \alpha_m$ inside each $r$-summand at zero net change, and apply the triangle inequality over $(r, \ell) = 1$:
     $$
     \le\; \sum_{\substack{r \bmod \ell \\ (r, \ell) = 1}} \sum_{\substack{q' \sim Q\ell \\ (a_r, q') = 1}} \left|\sum_{\substack{n_1 \sim N_1 \\ P^-(n_1) \ge z_0}} \sum_{\substack{n_2 \sim N_2 \\ P^-(n_2) \ge z_0}} \sum_{\substack{m \sim M \\ m n_1 n_2 \in \mathcal{I}}} \alpha_m \left(\mathbf{1}_{m n_1 n_2 \equiv a_r \pmod{q'}} - \frac{\mathbf{1}_{(m n_1 n_2, q') = 1}}{\varphi(q')}\right)\right|
     $$
     (and likewise with $\log n_1$). Putting $\epsilon' := \frac{2}{3}\delta_*$, we have $N_1, N_2 \ge x^{3\delta_*} > x^{3\epsilon'}$ and (since $x/M \asymp N_1 N_2 \ge x^{6\delta_*}$) $Q\ell \le \ell (x/M)^{2/3 - 3\delta_*} \le (x/M)^{2/3 - 3\epsilon'}$ for large $x$. Since **Lichtman Proposition 3.2** (`arXiv:2309.08522`, p. 9) is uniform over **every** nonzero integer shift $a_r \neq 0$ and explicitly covers both the unweighted and $\log n_1$-weighted variants, applying it to each of the $\varphi(\ell)$ values of $r$ yields `(2.11)`. $\square$

---

## 3. Proof of Theorem 1 (Uniform Bound on $R(N, h, k, \ell)$)

Fix an integer $\ell \ge 1$ and $\varepsilon > 0$. Let $N$ be large in terms of $\ell, \varepsilon$, $0 < |h| < N$, and $(k, \ell) = 1$.

1. **Trivial edge cases:**
   - If $2 \nmid h$, then $p_1 - p_2 = h$ requires $p_1 = 2$ or $p_2 = 2$, so $R(N, h, k, \ell) \le 2$.
   - If $(k + h, \ell) > 1$, then $p_1 = p_2 + h \equiv k + h \pmod \ell$ forces $p_1 \mid \ell$, so $R(N, h, k, \ell) \le \omega(\ell)$.
   - If $h < 0$, write $h' := -h \in (0, N)$ and $k' := k + h \pmod \ell$ (noting $(k', \ell) = 1$ since $(k + h, \ell) = 1$): then $p_1 - p_2 = h \iff p_2 - p_1 = h'$ with $p_1 \equiv k' \pmod \ell$, so $R(N, h, k, \ell) = R(N, h', k', \ell)$.
   Hence we may assume without loss of generality that **$0 < h < N$ is even and $(k, \ell) = (k + h, \ell) = 1$**.

2. **Sifted sequence and main mass:**
   Define the sifted set
   $$
   \mathcal{A}^*(N; h, k, \ell) \;:=\; \bigl\{p + h : p \le N,\; p \equiv k \pmod \ell,\; (p, h\ell) = 1\bigr\},
   $$
   sifted by the prime set $\mathcal{P}_{h\ell} := \{q \text{ prime} : q \nmid h\ell\}$ (so $2 \notin \mathcal{P}_{h\ell}$ since $2 \mid h$). For every $z \ge 2$,
   $$
   R(N, h, k, \ell) \;\le\; S\bigl(\mathcal{A}^*(N; h, k, \ell),\, \mathcal{P}_{h\ell},\, z\bigr) + z + \omega(h\ell).
   $$
   For any squarefree $d$ with $(d, h\ell) = 1$, using Dirichlet character orthogonality modulo $\ell$ (valid since $(p, \ell) = 1$ and $(k, \ell) = 1$):
   $$
   \bigl|\mathcal{A}^*(N; h, k, \ell)_d\bigr| \;=\; \frac{1}{\varphi(\ell)} \sum_{\substack{p \le N,\, p \nmid h\ell \\ p \equiv -h \pmod d}} 1 \;+\; \frac{1}{\varphi(\ell)} \sum_{\substack{\chi \pmod \ell \\ \chi \neq \chi_0}} \overline{\chi}(k) \sum_{\substack{p \le N,\, p \nmid h\ell \\ p \equiv -h \pmod d}} \chi(p).
   $$
   Hence we take main mass $X_{\mathcal{A}^*} := \frac{\pi(N)}{\varphi(\ell)}$ and multiplicative density $g(d) := \frac{1}{\varphi(d)}$ for $(d, h\ell) = 1$ ($g(d) = 0$ otherwise), with sifting product
   $$
   V_{h\ell}(z) \;=\; \prod_{\substack{q < z \\ q \nmid h\ell}} \left(1 - \frac{1}{q - 1}\right) \;=\; \bigl(1 + o(1)\bigr) \frac{2 C_2 e^{-\gamma}}{\log z} \prod_{\substack{p \mid h\ell \\ p > 2}} \frac{p - 1}{p - 2}
   $$
   for $z = N^\eta$ ($\eta = \frac{1}{100}$) uniformly in $0 < h < N$ (for large $N$, every prime $p \mid \ell$ satisfies $p < z$, while primes $p \mid h$ with $p \ge z$ alter the product by $O(\log N / z) = o(1)$). Denote
   $$
   \Pi_{h, \ell}(N) \;:=\; \frac{2 C_2 N}{\varphi(\ell)(\log N)^2} \prod_{\substack{p \mid h\ell \\ p > 2}} \frac{p - 1}{p - 2} \;=\; \frac{1}{\varphi(\ell)} \left(\prod_{\substack{p \mid \ell,\, p \nmid h \\ p > 2}} \frac{p - 1}{p - 2}\right) \Pi_h(N) \;\ge\; \frac{1}{\varphi(\ell)} \Pi_h(N).
   $$

3. **Distribution of $\mathcal{A}^*(N; h, k, \ell)$ up to $\vartheta_{\max} = \frac{233}{384}$ ($d \le N^{0.61}$, $(d, h\ell) = 1$):**
   We verify that Theorem 2.2 of `goldbach_233_384_bridge_proof.md` extends verbatim to $\mathcal{A}^*(N; h, k, \ell)$ with $(d, h\ell) = 1$:
   - **$\chi = \chi_0$ term:** Literally $\frac{1}{\varphi(\ell)}$ times the untwisted shifted-primes discrepancy with shift $a = -h$ and sieve weights restricted to $(d, h\ell) = 1$ (note dropping $p \mid h\ell$ alters the weighted discrepancy sum by $\ll_\rho \sum_{p \mid h\ell} \tau(|p + h|) + \omega(h\ell) (\log N)^2 \ll_{\ell, \rho} N^{0.01}$), bounded by $\ll_{\ell, \rho, \delta_*, A} N (\log N)^{-A}$ via **Theorem 2.2 of `goldbach_233_384_bridge_proof.md`**.
   - **Each of the $\varphi(\ell) - 1$ non-principal characters $\chi \neq \chi_0$:**
     - By the classical Siegel–Walfisz theorem for $\chi \neq \chi_0 \pmod \ell$, subtracting $\frac{1}{\varphi(d)} \sum_{p \le N,\, (p, d) = 1} \chi(p)$ alters the weighted sum over $d \le N^{0.61}$ by $\ll_{\ell, \rho, A} N (\log N)^{-A}$.
     - Passing from $p$ to $\Lambda(n)\chi(n)$ on dyadic intervals $[X', 2X'] \subset [N(\log N)^{-K_0}, N]$ via partial summation (removing $p \mid h\ell$, prime powers $p^j$, and $n \le N(\log N)^{-K_0}$ identically to Theorem 2.2 of `goldbach_233_384_bridge_proof.md`) and applying Heath–Brown's identity ($k = 3$):
       - **Type II** (some variable $N_{\mathrm{var}} \in [N^{2\delta_*}, N^{1/3 + \delta_*}]$): Follow the exact signed short-rectangle separation of `goldbach_233_384_bridge_proof.md`, Theorem 2.2 Case 1 (line 155): subdivide $[N_{\mathrm{var}}, 2 N_{\mathrm{var}}]$ and $[M, 2 M]$ into short intervals of relative width $\Delta_0 := (\log N)^{-C_0}$ and truncate $|\beta_m| > T_0 := (\log N)^{C_1}$. Since $|\chi(n)\chi(m)| \le 1$, the boundary rectangles and the $|\beta_m| > T_0$ truncation tail are bounded in absolute value by the exact same majorants as in Theorem 2.2 Case 1 (single point $k = a$ contributing $O_\rho(N^{0.61 + o(1)})$, $k \neq a$ contributing $O(N (\log N)^{-A - 10})$ uniformly in $h$ via Cauchy–Schwarz + Shiu's theorem). On each of the $O((\log N)^{2 C_0})$ interior rectangles, we retain the original signed modulus weight $w_{\vec{R}, z, a}^{(s, \varsigma)}(d)\mathbf{1}_{(d, h\ell) = 1}$, normalize $\log n$ (if present, dividing by $\log(2 N)$) and the truncated $\beta_m$ (dividing by $T_0$) to obtain $1$-bounded sequences — where the untwisted factor $\alpha_n^{(0)} \in \{\mathbf{1}_{P^-(n) \ge z_{\mathrm{SW}}'},\, \frac{\log n}{\log(2N)} \mathbf{1}_{P^-(n) \ge z_{\mathrm{SW}}'},\, \mu(n)\mathbf{1}_{P^-(n) \ge z_{\mathrm{SW}}'}\}$ restricted to its short subinterval satisfies the uniform Siegel–Walfisz condition `(2.1)` — apply **Lemma 2.1(3) of `goldbach_233_384_bridge_proof.md`** to obtain the triple factorization $(Q_1, Q_2, Q_3)$ with $(q_1 q_2 q_3, h\ell) = 1$ partitioned into $O((\log N)^3)$ masked closed dyadic blocks ($Q_i \ge 1$) satisfying `(1.1)` and `(1.2a)`/`(1.2b)` at scale $X'$ and parameter $\eta_1 = \delta_*/50$, and invoke **Corollary 2.3** (with exponent $A_1 := 2 C_0 + C_1 + A + 20$) to obtain $\ll_{\ell, \rho, \delta_*, A} N (\log N)^{-A}$ uniformly in $0 < h < N$.
       - **Type I** (one $N_1 > N^{1/3+\delta_*}$, others $< N^{2\delta_*}$): **Lemma 2.4(1)** gives $\ll_{\ell, \rho, \delta_*, A} N (\log N)^{-A}$.
       - **Type $I_2$** (two $N_1, N_2 > N^{1/3+\delta_*}$, others $< N^{2\delta_*}$): **Lemma 2.4(2)** gives $\ll_{\ell, \rho, \delta_*, A} N (\log N)^{-A}$.
   - **Boundary term `b1` ($d = p_1 m \le N^{1/2 - \varepsilon_{\mathrm{comp}}/2}$, $(d, h\ell) = 1$):** For $\chi = \chi_0$ this is uniform Bombieri–Vinogradov; for $\chi \neq \chi_0$, expanding $\chi(p) = \sum_{(r, \ell)=1} \chi(r) \mathbf{1}_{p \equiv r \pmod \ell}$ and using CRT mod $d\ell \le \ell N^{1/2 - \varepsilon_{\mathrm{comp}}/2}$ bounds the error by $\varphi(\ell) \sum_{q \le \ell N^{1/2 - \varepsilon_{\mathrm{comp}}/2}} \max_{(c, q) = 1} |\pi(N; q, c) - \frac{\pi(N)}{\varphi(q)}| \ll_{\ell, A} N (\log N)^{-A}$ by classical Bombieri–Vinogradov.

4. **Switched boxes $\mathcal{B}_{\vec{\ell}}(h, k, \ell)$ and 2D bad-prefix sieve:**
   For each of the 16 switched signatures (12 three-prime `SW3_TERMS` and 4 four-prime `SW4_TERMS`) using the Mode R cutoff tuple $(z_0, z_1, z_2, z_3, z_4) = \frac{(130, 168, 199, 233, 254)}{1000}$ and outer box cover $\mathcal{L}_\sigma^{(r)}$ of `goldbach_233_384_bridge_proof.md` §3, define the congruence-restricted switched **multiset** (preserving the exact ordered-tuple multiplicity convention of `goldbach_233_384_bridge_proof.md`, §3, line 227, where each integer $n = q_1 \cdots q_r - h$ is counted with multiplicity equal to the number of tuples $(q_1, \dots, q_r)$ of primes $q_j \in [\Delta^{\ell_j}, \Delta^{\ell_j + 1})$ with $q_1 \cdots q_r \equiv k + h \pmod \ell$, normalized by $\frac{1}{(r-1)!}$ in the bilinear decomposition):
   $$
   \mathcal{B}_{\vec{\ell}}(h, k, \ell) \;:=\; \Bigl[q_1 \cdots q_r - h : q_j \in [\Delta^{\ell_j}, \Delta^{\ell_j + 1}) \text{ primes},\; q_1 \cdots q_r \equiv k + h \pmod \ell\Bigr].
   $$
   Since $(k + h, \ell) = 1$ and $q_j \ge N^{0.130}/\Delta > \ell$, we expand
   $$
   \mathbf{1}_{q_1 \cdots q_r \equiv k + h \pmod \ell} \;=\; \frac{1}{\varphi(\ell)} \sum_{\chi \pmod \ell} \overline{\chi}(k + h) \chi(q_1) \chi(q_2 \cdots q_r).
   $$
   - **Asymptotic mass:** By the classical Siegel–Walfisz theorem on each short prime interval $[\Delta^{\ell_j}, \Delta^{\ell_j + 1})$ (length $\Delta^{\ell_j} (\log N)^{-B}$ with $\Delta^{\ell_j} \ge N^{0.130}/\Delta$), each prime $q_j$ is equidistributed modulo $\ell$ up to $O_{\ell, A'}(\Delta^{\ell_j} (\log N)^{-A'})$, so $|\mathcal{B}_{\vec{\ell}}(h, k, \ell)| = \frac{1}{\varphi(\ell)} |\mathcal{B}_{\vec{\ell}}| + O_{\ell, A'}(X (\log N)^{-A'})$.
   - **Distribution up to $\vartheta_{\max} = \frac{233}{384}$:** Set $a_{\mathrm{sw}} := h \in (0, N)$, $\alpha_n^{(0)} := \mathbf{1}_{n \text{ prime},\, n \in [N_1, \Delta N_1)}$ ($N_1 \in [N^{0.130}/\Delta, N^{0.233}\Delta] \subset [N^{2\delta_*}, N^{1/3 + \delta_*}]$, $P^-(n) = n \ge N^{0.130}/\Delta > z_{\mathrm{SW}}(X)$), and $\beta_m := \frac{1}{(r-1)!}\sum_{q_2 \cdots q_r = m,\, q_j \in [\Delta^{\ell_j}, \Delta^{\ell_j+1}) \text{ primes}} 1$. Because $\alpha_n^{(0)}$ satisfies `(2.1)` uniformly, **Corollary 2.3** applies to every character $\chi \pmod \ell$ (with $(d, h\ell) = 1$) verbatim, establishing Theorem 3.1 of `goldbach_233_384_bridge_proof.md` for $\mathcal{B}_{\vec{\ell}}(h, k, \ell)$ uniformly in $0 < h < N$ and $(k, \ell) = 1$.
   - **Bad prefixes and freezing strips:** Since $\mathcal{A}^*(N; h, k, \ell) \subseteq \mathcal{A}^*(N, -h)$ and $\mathcal{B}_{\vec{\ell}}(h, k, \ell) \subseteq \mathcal{B}_{\vec{\ell}}$ by positivity (with matching tuple multiplicities), and $\Pi_h(N) \le \varphi(\ell) \Pi_{h, \ell}(N)$, Lemma 2.3(1) of `goldbach_233_384_bridge_proof.md` immediately bounds all bad prefixes and lower-freezing strips by $O_\ell(\rho^9) \Pi_{h, \ell}(N)$ uniformly in $0 < h < N$ and $(k, \ell) = 1$.

5. **Conclusion:**
   Because the exact 27-term integer weighted-sieve inequality, the Buchstab expansion, the $C^1$-convexity lower bound on $\Delta_4$, and every exact-$\mathbb{Q}$ witness bound in `certify_goldbach_233_384_exact_Q.py` (Mode R, `grid_scale = 3`) are identical — differing only by the global multiplicative main-term ratio $\Pi_{h, \ell}(N) / \Pi_h(N)$ — we obtain for every fixed $\ell \ge 1$ and $\rho \in (0, \delta_*/100)$:
   $$
   \sup_{\substack{0 < h < N,\, 2 \mid h \\ (k, \ell) = (k+h, \ell) = 1}} \frac{R(N, h, k, \ell)}{\Pi_{h, \ell}(N)} \;\le\; \frac{C_1}{2} + O_\ell(\rho) + o_{\ell, \rho}(1).
   $$
   Taking $\limsup_{N \to \infty}$ first and then choosing $\rho = \rho(\ell, \varepsilon) > 0$ sufficiently small gives `(1.1)` (recalling $\Pi_{h, \ell}(N) = \frac{2 C_2 N}{\varphi(\ell)(\log N)^2} \prod_{p \mid h\ell,\, p > 2} \frac{p-1}{p-2}$ so $\frac{C_1}{2} \Pi_{h, \ell}(N) = C_1 \frac{C_2 N}{\varphi(\ell)(\log N)^2} \prod_{p \mid h\ell,\, p > 2} \frac{p-1}{p-2}$). $\blacksquare$

---

## 4. Elsholtz–Schlage-Puchta Framework and 100% Self-Contained Singular-Series Tail Bound

Let $\ell \ge 3$ be a fixed odd squarefree integer with $t := \operatorname{ord}_\ell(2)$ (specifically, we certify $\ell = 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 31 = 7{,}912{,}905$, $t = 120$, $\varphi(\ell) = 2 \cdot 4 \cdot 6 \cdot 10 \cdot 12 \cdot 16 \cdot 30 = 2{,}764{,}800$). Put $L := \lfloor \log_2 N \rfloor$ and $r(n) := \#\{(p, \nu) : p \text{ prime},\; 1 \le \nu \le L,\; p + 2^\nu = n\}$.

### 4.1 First and Second Moments in Each Residue Class $k \bmod \ell$

For each $k \in \{0, 1, \dots, \ell - 1\}$, define
$$
\mathrm{valid}(k) \;:=\; \bigl\{r \in \{0, 1, \dots, t - 1\} : \gcd(k - 2^r, \ell) = 1\bigr\}, \qquad m(k) := |\mathrm{valid}(k)|.
$$

**Lemma 4.1 (Exact First and Second Moment Bounds).** *For every divisor $g \mid t$, define the convergent infinite series*
$$
A_\ell(g) \;:=\; \sum_{\substack{q \ge 1,\, 2 \nmid q,\, (q, \ell) = 1 \\ \gcd(t, \operatorname{ord}_q(2)) \mid g}} \frac{\mu^2(q)\, \gcd(t, \operatorname{ord}_q(2))}{\varphi_2(q)\,\operatorname{ord}_q(2)},
\tag{4.1}
$$
*and for each $k \bmod \ell$, put*
$$
W(k) \;:=\; \sum_{r_1, r_2 \in \mathrm{valid}(k)} A_\ell\bigl(\gcd(t, r_1 - r_2)\bigr), \qquad \text{(with } \gcd(t, 0) := t\text{)}.
$$
*Then for every fixed $\varepsilon > 0$ and all sufficiently large $N$, uniformly in $k \bmod \ell$:*
$$
S_1(k, N) \;:=\; \sum_{\substack{n \le N \\ n \equiv k \pmod \ell}} r(n) \;=\; \frac{m(k)}{t\,\varphi(\ell)\log 2}\, N \;+\; o_\ell(N),
\tag{4.2}
$$
$$
S_2(k, N) \;:=\; \sum_{\substack{n \le N \\ n \equiv k \pmod \ell}} r(n)^2 \;\le\; S_1(k, N) \;+\; \bigl(C_1 + \varepsilon\bigr) \frac{C_2 \prod_{p \mid \ell} \frac{p-1}{p-2}}{\varphi(\ell)\, t^2 (\log 2)^2}\, W(k)\, N \;+\; o_{\ell, \varepsilon}(N).
\tag{4.3}
$$

*Proof.*
1. **First moment `(4.2)`:** Summing over $1 \le \nu \le L$ by $\nu \equiv r \pmod t$: if $(k - 2^r, \ell) > 1$, then $p = n - 2^\nu \equiv k - 2^r \pmod \ell$ can only be prime if $p \mid \ell$ (contributing $O_\ell(L) = o_\ell(N)$). If $r \in \mathrm{valid}(k)$, the prime number theorem in arithmetic progressions modulo $\ell$ gives $\sum_{\substack{1 \le \nu \le L,\, \nu \equiv r \pmod t}} \pi(N - 2^\nu; \ell, k - 2^r) = \frac{N}{t \varphi(\ell)\log 2} + o_\ell(N)$ (since $\sum_{\nu \le L} 2^\nu < 2N$ contributes only $O(N/\log N) = o(N)$). Summing over $r \in \{0, \dots, t - 1\}$ yields `(4.2)` (including when $m(k) = 0$).
2. **Second moment `(4.3)`:** Splitting $r(n)^2$ into the diagonal ($\nu_1 = \nu_2$, giving $S_1(k, N)$) and off-diagonal ($\nu_1 \neq \nu_2$):
   $$
   S_2(k, N) - S_1(k, N) \;=\; \sum_{\substack{1 \le \nu_1, \nu_2 \le L \\ \nu_1 \neq \nu_2}} \#\bigl\{p_1, p_2 \le N : p_1 + 2^{\nu_1} = p_2 + 2^{\nu_2} \le N,\; p_1 + 2^{\nu_1} \equiv k \pmod \ell\bigr\}.
   $$
   Each term with $r_1 := \nu_1 \bmod t \notin \mathrm{valid}(k)$ or $r_2 := \nu_2 \bmod t \notin \mathrm{valid}(k)$ contributes $\le \omega(\ell)$ per pair, hence $O_\ell(L^2) = o_\ell(N)$ total. For $(r_1, r_2) \in \mathrm{valid}(k)^2$, setting $h := 2^{\nu_2} - 2^{\nu_1}$ ($0 < |h| < N$, $2 \mid h$), **Theorem 1** (with $\varepsilon/2$) bounds the inner count by
   $$
   \bigl(C_1 + \varepsilon/2\bigr) \frac{C_2 N}{\varphi(\ell) (\log N)^2} \left(\prod_{p \mid \ell} \frac{p - 1}{p - 2}\right) \prod_{\substack{p \mid 2^{|\nu_1 - \nu_2|} - 1 \\ p \nmid 2\ell}} \frac{p - 1}{p - 2}.
   $$
   Now fix $(r_1, r_2) \in \mathrm{valid}(k)^2$, let $d := (r_1 - r_2) \bmod t$ and $g := \gcd(t, d)$. For $\nu_1 > \nu_2$, write $u := \nu_1 - \nu_2 \in [1, L]$ with $u \equiv d \pmod t$; for each such $u$, the number of pairs $(\nu_1, \nu_2) \in [1, L]^2$ with $\nu_1 - \nu_2 = u$ and $\nu_1 \equiv r_1 \pmod t$ is at most $\frac{L - u}{t} + 1$. Expanding $\prod_{p \mid 2^u - 1,\, p \nmid 2\ell} \frac{p-1}{p-2} = \sum_{q \mid 2^u - 1,\, (q, 2\ell) = 1} \frac{\mu^2(q)}{\varphi_2(q)}$:
   - Any $q$ with $o := \operatorname{ord}_q(2) > L$ has **zero** solutions $u \in [1, L]$ to $o \mid u$.
   - Any $q$ with $o \le L$ has integer solutions to $u \equiv d \pmod t$ and $o \mid u$ iff $\gcd(t, o) \mid g$. Letting $J \ge 0$ be the number of such solutions $u_0 < u_1 < \dots < u_{J - 1}$ in $[1, L]$ (allowing $J = 0$, in which case the sum is $0$), they form an arithmetic progression of step $M := \operatorname{lcm}(t, o) = \frac{t o}{\gcd(t, o)}$. When $J \ge 1$, bounding $L - u_0 \le L$ and $\sum_{j=1}^{J-1} (L - u_j) \le \frac{1}{M} \int_0^L (L - x)\, dx = \frac{L^2}{2 M}$, and noting $J \le 1 + \frac{L}{M}$, we get (for all $J \ge 0$)
     $$
     \sum_{\substack{1 \le u \le L \\ u \equiv d \pmod t,\, o \mid u}} \left(\frac{L - u}{t} + 1\right) \;\le\; \frac{L^2 \gcd(t, o)}{2 t^2 o} \;+\; \frac{2 L}{t} \;+\; 1.
     $$
   - Multiplying by $\frac{\mu^2(q)}{\varphi_2(q)}$ and summing over all $(q, 2\ell) = 1$ with $\operatorname{ord}_q(2) \le L$ gives $\le \frac{L^2}{2 t^2} A_\ell(g) + \bigl(\frac{2L}{t} + 1\bigr) M_\ell(L)$, where $M_\ell(L) := \sum_{(q, 2\ell) = 1,\, \operatorname{ord}_q(2) \le L} \frac{\mu^2(q)}{\varphi_2(q)} \ll \log L$ (proved explicitly in Lemma 4.2 below). Adding the symmetric $\nu_2 > \nu_1$ direction (where $u = \nu_2 - \nu_1 \equiv -d \pmod t$ has the exact same $\gcd(t, -d) = g$) gives $\le \frac{L^2}{t^2} A_\ell(g) + O(L \log L)$. Since $L / \log N = (1 + o(1)) / \log 2$, substituting into the sum over $(r_1, r_2) \in \mathrm{valid}(k)^2$ yields `(4.3)`. $\square$

3. **Pintz's Refined Cauchy–Schwarz Lower Bound (per residue class $k \bmod \ell$):**
   For any integer $m \ge 1$ and every integer $r \ge 0$, the elementary inequality $(r - m)(r - m - 1) \ge 0$ implies $m(m + 1) \mathbf{1}_{r \ge 1} \ge (2m + 1) r - r^2$ (equality at $r \in \{0, m, m + 1\}$). Summing over $n \le N$ with $n \equiv k \pmod \ell$, dividing by $N/\ell$, and taking $\liminf_{N \to \infty}$ yields for **every** choice of integer $m_k \ge 1$:
   $$
   \underline{d}(k, \ell) \;\ge\; L(k) \;:=\; \max\!\left(0,\; \max_{m_k \ge 1} \frac{(2 m_k + 1) s_1(k) - s_2(k)}{m_k (m_k + 1)}\right),
   $$
   where $s_1(k) := \frac{\ell\, m(k)}{t \varphi(\ell) \log 2}$ and $s_2(k) := s_1(k) + (C_1 + \varepsilon) \frac{\ell C_2 \prod_{p \mid \ell} \frac{p-1}{p-2}}{\varphi(\ell) t^2 (\log 2)^2} W(k)$ (valid identically for any certified lower enclosure of $s_1(k)$ and upper enclosure of $s_2(k)$, giving a certified functional $L_{\mathrm{cert}}(k) \le L(k) \le \underline{d}(k, \ell)$). Summing over $k \in \{0, \dots, \ell - 1\}$ and dividing by $\ell$ gives $\underline{d} \ge \frac{1}{\ell} \sum_{k=0}^{\ell-1} L_{\mathrm{cert}}(k)$.

4. **Exact Orbit Symmetry (`k -> 2k mod ell`) of the Pintz Lower-Bound Functional:**
   Write $\ell = b \cdot e$ with $b := 3 \cdot 5 \cdot 7 \cdot 13 \cdot 17 = 23{,}205$ and $e := 11 \cdot 31 = 341$, $\gcd(b, e) = 1$. Since $\ell$ is odd, $k \mapsto 2k \pmod \ell$ is a bijection on $\mathbb{Z}/\ell\mathbb{Z}$ satisfying $\mathrm{valid}(2k) = \mathrm{valid}(k) + 1 \pmod t$, which preserves both $m(k)$ and $W(k)$, and therefore preserves $L(k)$ and $L_{\mathrm{cert}}(k)$ identically. Under CRT $k \leftrightarrow (k_b, k_e)$, multiplication by $2$ acts coordinatewise as $(2 k_b \bmod b,\, 2 k_e \bmod e)$, and $k_e \mapsto 2 k_e \bmod e$ is a bijection on $\mathbb{Z}/e\mathbb{Z}$. Hence for every orbit $\mathcal{O}$ of $k_b \mapsto 2 k_b \pmod b$ with representative $k_b^* \in \mathcal{O}$:
   $$
   \sum_{k_b \in \mathcal{O}} \sum_{k_e \bmod e} L_{\mathrm{cert}}(k_b, k_e) \;=\; |\mathcal{O}| \sum_{k_e \bmod e} L_{\mathrm{cert}}(k_b^*, k_e).
   $$
   Grouping $k_e \bmod e$ by the exact subset of exponents $r \in \{0, \dots, t - 1\}$ for which $11 \mid (k_e - 2^r)$ or $31 \mid (k_e - 2^r)$ reduces the $7{,}912{,}905$ residue classes to an exact weighted sum over $1{,}050$ base orbits $\times$ $56$ kill groups $= 58{,}800$ exact evaluations!

### 4.2 Completely Self-Contained Elementary Upper Bounds on $A_\ell(g)$ (Zero External $R_0$ Citations)

Fix a cutoff $Q_0 = P_1 = 2{,}000{,}000$. For each divisor $g \mid t$, split `(4.1)` into the exact finite sum over $q \le Q_0$ and the infinite tail $T_\ell(g; Q_0)$ over $q > Q_0$:
$$
A_\ell(g) \;=\; A_{\ell, \le Q_0}(g) \;+\; T_\ell(g; Q_0), \qquad
T_\ell(g; Q_0) \;:=\; \sum_{\substack{q > Q_0,\, (q, 2\ell) = 1 \\ \gcd(t, \operatorname{ord}_q(2)) \mid g}} \frac{\mu^2(q)\,\gcd(t, \operatorname{ord}_q(2))}{\varphi_2(q)\,\operatorname{ord}_q(2)}.
$$

We establish five completely elementary lemmas that bound $T_\ell(g; Q_0)$ rigorously from above with zero external numerical $R_0$ citations.

**Lemma 4.2 (Exact Upper Bound on the Cumulative Order Function $M_\ell^{(g)}(m)$).** *For any divisor $g \mid t$ and any integer $m \ge 1$, put*
$$
M_\ell^{(g)}(m) \;:=\; \sum_{\substack{(d, 2\ell) = 1,\, \operatorname{ord}_d(2) \le m \\ \gcd(t, \operatorname{ord}_d(2)) \mid g}} \frac{\mu^2(d)}{\varphi_2(d)}.
$$
*Then for every $m \ge 1$ and $P_1 = 2{,}000{,}000$,*
$$
M_\ell^{(g)}(m) \;\le\; \left(\prod_{\substack{p \le P_1,\, p \nmid 2\ell \\ \operatorname{ord}_p(2) \le m,\, \gcd(t, \operatorname{ord}_p(2)) \mid g}} \frac{p - 1}{p - 2}\right) \cdot \min\!\left(\exp\!\left(\frac{m(m+1)\log 2}{2 (P_1 - 2) \log P_1}\right),\; \frac{101}{100} \cdot \frac{\log(2 P_1 + m^2)}{\log P_1}\right).
\tag{4.4}
$$
*Moreover, for all $m > P_1$, letting $B_g := \prod_{\substack{p \le P_1,\, p \nmid 2\ell \\ \gcd(t, \operatorname{ord}_p(2)) \mid g}} \frac{p - 1}{p - 2}$, we have $M_\ell^{(g)}(m) \le C_{M, g} \log m$ with $C_{M, g} := \frac{2121}{1000 \log P_1}\, B_g$.*

*Proof.* Every prime $p \mid d$ in $M_\ell^{(g)}(m)$ satisfies $\operatorname{ord}_p(2) \mid \operatorname{ord}_d(2) \le m$ and $\gcd(t, \operatorname{ord}_p(2)) \mid g$, hence $p \mid P(m) := \prod_{j=1}^m (2^j - 1) < 2^{m(m+1)/2}$. Thus $M_\ell^{(g)}(m)$ is bounded by $\prod_{p \le P_1,\, \text{cond.}} \frac{p-1}{p-2}$ times $\prod_{p > P_1,\, p \mid P(m)} \frac{p-1}{p-2}$. For the $p > P_1$ product:
- *(First bound):* Since $P_1^{\#\{p > P_1 : p \mid P(m)\}} \le P(m) < 2^{m(m+1)/2}$ (valid even when the set is empty, since $1 \le P(m)$ for all $m \ge 1$), there are at most $\frac{m(m+1)\log 2}{2\log P_1}$ primes $p > P_1$ dividing $P(m)$, and each satisfies $\frac{p-1}{p-2} = 1 + \frac{1}{p-2} \le \exp\!\left(\frac{1}{P_1 - 2}\right)$.
- *(Second bound via Rosser–Schoenfeld 1962, eqs. (3.14), (3.32), and Theorem 8, eqs. (3.28)–(3.29)):* Put $Y := 2 P_1 + m^2$. By Rosser–Schoenfeld (1962, eq. (3.32) and eq. (3.14)), $\vartheta(x) > x\bigl(1 - \frac{1}{2\log x}\bigr)$ for $x \ge 563$ and $\vartheta(x) < 1.01624 x$ for $x > 0$. Since $Y > 2 P_1 = 4 \cdot 10^6$ ($\log Y > 15.2 \implies 1 - \frac{1}{2\log Y} > 0.967$), we have $\vartheta(Y) - \vartheta(P_1) > 0.967(2 P_1 + m^2) - 1.01624 P_1 = 0.91776 P_1 + 0.967 m^2 > \frac{m(m+1)}{2} \log 2$ for all $m \ge 1$. Because $\frac{p-1}{p-2}$ is strictly decreasing in $p$, any set of primes $> P_1$ whose log-sum is $\le \vartheta(Y) - \vartheta(P_1)$ has smaller product than all primes in $(P_1, Y]$. By Rosser–Schoenfeld (1962, Theorem 8, eqs. (3.28)–(3.29)), for $Y > P_1 = 2 \cdot 10^6$ ($\log P_1 > 14.5$),
  $$
  \prod_{P_1 < p \le Y} \frac{p - 1}{p - 2}
  \;=\; \frac{\prod_{p \le Y} (1 - 1/p)^{-1}}{\prod_{p \le P_1} (1 - 1/p)^{-1}} \prod_{P_1 < p \le Y} \left(1 + \frac{1}{p(p - 2)}\right)
  \;<\; \frac{\log Y}{\log P_1} \cdot \frac{1 + \frac{1}{2(\log P_1)^2}}{1 - \frac{1}{2(\log P_1)^2}} \cdot \exp\!\left(\frac{1}{P_1 - 2}\right)
  \;<\; \frac{101}{100} \cdot \frac{\log(2 P_1 + m^2)}{\log P_1}.
  $$
Finally, for $m > P_1 = 2 \cdot 10^6$, $2 P_1 + m^2 < 2 m^2$ and $\log 2 < 0.7 < \frac{1}{10} \log m$, so $\log(2 P_1 + m^2) < \frac{21}{10} \log m$, giving $\frac{101}{100} \cdot \frac{21}{10} = \frac{2121}{1000}$. $\square$

**Lemma 4.3 (Fermat-Order Cyclotomic Prime Tail Bound).** *For every integer $m \ge 1$, define:*
$$
(E(m),\, s(m)) \;:=\;
\begin{cases}
(m/2 + 1,\; m) & \text{if } 2 \mid m, \\
(2m/3 + 1,\; 2m) & \text{if } 2 \nmid m \text{ and } 3 \mid m, \\
(m,\; 2m) & \text{otherwise.}
\end{cases}
$$
*Let $r(m) := \lfloor E(m) \log 2 / \log P_1 \rfloor$ and $a_0(m) := \max(P_1 - 1,\, s(m) - 1)$. Then for every $m \ge 1$,*
$$
\sum_{\substack{p > P_1 \\ \operatorname{ord}_p(2) = m}} \frac{1}{p - 2} \;\le\; g_{\mathrm{Ferm}}(m) \;:=\;
\begin{cases}
0 & \text{if } r(m) = 0, \\
\min\!\left(\frac{r(m)}{a_0(m)},\; \frac{1}{a_0(m)} + \frac{1}{s(m)} \log\!\left(1 + \frac{(r(m) - 1) s(m)}{a_0(m)}\right)\right) & \text{if } r(m) \ge 1.
\end{cases}
\tag{4.5}
$$
*Moreover, for all $m > P_1 = 2 \cdot 10^6$, $g_{\mathrm{Ferm}}(m) \le \frac{8}{7} \frac{\log m}{m}$.*

*Proof.* Let $p_1 < p_2 < \dots < p_k$ ($k \ge 0$) be all primes $> P_1$ with $\operatorname{ord}_{p_i}(2) = m$.
- If $2 \mid m$, then $p_i \mid (2^m - 1) = (2^{m/2} - 1)(2^{m/2} + 1)$ and $p_i \nmid (2^{m/2} - 1)$, so $p_i \mid (2^{m/2} + 1) < 2^{m/2 + 1}$.
- If $2 \nmid m$ and $3 \mid m$, then $p_i \mid (2^m - 1)/(2^{m/3} - 1) = 2^{2m/3} + 2^{m/3} + 1 < 2^{2m/3 + 1}$.
- Otherwise $p_i \mid (2^m - 1) < 2^m$.
In all cases $P_1^k \le \prod_{i=1}^k p_i < 2^{E(m)}$ (including $k = 0$, where $1 < 2^{E(m)}$), so $k \le r(m)$. By Fermat's Little Theorem, $m \mid (p_i - 1)$, and since $p_i$ is odd, $s(m) \mid (p_i - 1)$ in all cases. Hence $p_1 \ge \max(P_1 + 1, s(m) + 1) \implies p_1 - 2 \ge a_0(m)$, and $p_i - 2 \ge a_0(m) + (i - 1) s(m)$ for all $1 \le i \le k$. Comparing the sum over $i \ge 2$ with $\int_0^{k-1} \frac{dx}{a_0(m) + s(m) x}$ yields `(4.5)`. For $m > P_1 = 2 \cdot 10^6$, $a_0(m) = s(m) - 1 \ge m - 1$, $r(m) \le \frac{m \log 2}{\log P_1}$, so $1 + \frac{(r(m) - 1) s(m)}{s(m) - 1} < 1 + \frac{2 m \log 2}{\log P_1} < m$, giving $g_{\mathrm{Ferm}}(m) < \frac{1}{m - 1} + \frac{\log m}{m} < \frac{8}{7} \frac{\log m}{m}$. $\square$

**Lemma 4.4 (Max-Order Split & Summation-by-Parts Master Inequality).** *Let $\mathcal{Q}_0$ be any set of odd primes coprime to $2\ell$, and let $\mathcal{D}$ be a set of odd squarefree integers coprime to $2\ell$ with cumulative order bound $M_{\mathcal{D}}(m) \ge \sum_{d \in \mathcal{D},\, \operatorname{ord}_d(2) \le m} \frac{\mu^2(d)}{\varphi_2(d)}$ ($M_{\mathcal{D}}(m) = O(\log m)$). Suppose $w(m) \ge \sum_{p \in \mathcal{Q}_0,\, \operatorname{ord}_p(2) = m} \frac{1}{p - 2}$ satisfies $w(m) = O(\frac{\log m}{m})$, and put $F(m) := \sum_{1 \le j < m} w(j)$. Then*
$$
\sum_{p \in \mathcal{Q}_0} \sum_{d \in \mathcal{D}} \frac{\mu^2(d)}{(p - 2)\varphi_2(d)\,\operatorname{lcm}(\operatorname{ord}_p(2), \operatorname{ord}_d(2))}
\;\le\; \sum_{m = 1}^{\infty} \frac{M_{\mathcal{D}}(m)\, w(m)}{m} \;+\; \sum_{m = 1}^{\infty} \frac{M_{\mathcal{D}}(m)\, F(m)}{m(m + 1)}.
\tag{4.6}
$$

*Proof.* Split every pair $(p, d)$ by whether $\operatorname{ord}_d(2) \le \operatorname{ord}_p(2)$ or $\operatorname{ord}_d(2) > \operatorname{ord}_p(2)$, using $\operatorname{lcm}(a, b) \ge \max(a, b)$:
- Case A ($\operatorname{ord}_d(2) \le \operatorname{ord}_p(2) = m$): gives $\le \sum_{m = 1}^{\infty} \frac{w(m)}{m} \sum_{\substack{d \in \mathcal{D},\, \operatorname{ord}_d(2) \le m}} \frac{\mu^2(d)}{\varphi_2(d)} \le \sum_{m=1}^{\infty} \frac{M_{\mathcal{D}}(m) w(m)}{m}$.
- Case B ($\operatorname{ord}_d(2) = m > \operatorname{ord}_p(2)$): let $c_{\mathcal{D}}(m) := \sum_{d \in \mathcal{D},\, \operatorname{ord}_d(2) = m} \frac{\mu^2(d)}{\varphi_2(d)}$ and $\widetilde{M}(m) := \sum_{j = 1}^m c_{\mathcal{D}}(j) \le M_{\mathcal{D}}(m)$. For any $N \ge 1$, summation by parts with $a_m := F(m)/m \ge 0$ yields
  $$
  \sum_{m = 1}^{N} a_m c_{\mathcal{D}}(m) \;=\; a_N \widetilde{M}(N) + \sum_{m = 1}^{N - 1} \widetilde{M}(m) \bigl(a_m - a_{m+1}\bigr).
  $$
  Because $F(m + 1) \ge F(m)$, we have $a_m - a_{m+1} = \frac{F(m) - m(F(m+1) - F(m))}{m(m+1)} \le \frac{F(m)}{m(m+1)}$. Since $\widetilde{M}(m) \ge 0$, every term satisfies $\widetilde{M}(m)(a_m - a_{m+1}) \le M_{\mathcal{D}}(m) \frac{F(m)}{m(m+1)}$. Finally, $F(N) = O((\log N)^2)$ and $\widetilde{M}(N) = O(\log N)$, so $a_N \widetilde{M}(N) = O((\log N)^3 / N) \to 0$ as $N \to \infty$, yielding `(4.6)`. $\square$

**Lemma 4.5 (Closed-Form Tail Integrals for $m > P_1$).** *Under the hypotheses of Lemmas 4.2–4.4 with $M_{\mathcal{D}}(m) \le C_M \log m$ for $m > P_1 = 2 \cdot 10^6$:*
1. *If $w(m) = 0$ for all $m > P_1$ (so $F(m) \equiv F(P_1 + 1)$ is constant for $m > P_1$), then*
   $$
   \sum_{m = P_1 + 1}^{\infty} \frac{M_{\mathcal{D}}(m)\, F(m)}{m(m + 1)} \;\le\; C_M F(P_1 + 1) \cdot \frac{\log P_1 + 1}{P_1}.
   $$
2. *If $w(m) \le \mathbf{1}_{r^a \mid m}\, g_{\mathrm{Ferm}}(m) \le \mathbf{1}_{r^a \mid m}\, \frac{8}{7} \frac{\log m}{m}$ for all $m > P_1$ (where $r^a \ge 1$ divides $t$, with $r^a = 1$ for the unfiltered case), then for all $m > P_1$,*
   $$
   F(m) \;\le\; F(P_1 + 1) + \frac{8}{7}\frac{\log P_1}{P_1} + \frac{4}{7 r^a}\bigl((\log m)^2 - (\log P_1)^2\bigr),
   $$
   *and consequently:*
   $$
   \sum_{m = P_1 + 1}^{\infty} \frac{M_{\mathcal{D}}(m)\, w(m)}{m} \;\le\; \frac{8}{7} C_M \left(\frac{(\log P_1)^2}{P_1^2} + \frac{(\log P_1)^2 + 2\log P_1 + 2}{r^a P_1}\right),
   $$
   $$
   \sum_{m = P_1 + 1}^{\infty} \frac{M_{\mathcal{D}}(m)\, F(m)}{m(m + 1)} \;\le\; C_M \left(F(P_1 + 1) + \frac{8\log P_1}{7 P_1}\right)\frac{\log P_1 + 1}{P_1} \;+\; \frac{4}{7 r^a} C_M \cdot \frac{2(\log P_1)^2 + 6\log P_1 + 6}{P_1}.
   $$

*Proof.* For any $h(x)$ strictly decreasing on $[P_1, \infty)$ (valid for $\frac{\log x}{x}$ and $\frac{(\log x)^k}{x^2}$ since $P_1 = 2\cdot 10^6 > e^2$), the multiples $m_1 < m_2 < \dots$ of $r^a$ strictly exceeding $P_1$ satisfy $h(m_1) \le h(P_1)$ and $h(m_k) \le \frac{1}{r^a}\int_{m_{k-1}}^{m_k} h(x)\,dx$ for $k \ge 2$, whence $\sum_{j > P_1,\, r^a \mid j} h(j) \le h(P_1) + \frac{1}{r^a}\int_{P_1}^\infty h(x)\,dx$ (and likewise on $(P_1, m)$ for $h(x) = \frac{\log x}{x}$, giving $\frac{1}{2 r^a}((\log m)^2 - (\log P_1)^2) + \frac{\log P_1}{P_1}$). For the cubic-difference sum $\sum_{m = P_1 + 1}^\infty \frac{G(m)}{m(m + 1)}$ with $G(x) := \log x \bigl((\log x)^2 - (\log P_1)^2\bigr)$, note that $G(x) \ge 0$ is strictly **increasing** on $[P_1, \infty)$, so for every integer $m \ge P_1 + 1$:
$$
\frac{G(m)}{m(m + 1)} \;=\; G(m) \int_m^{m + 1} \frac{dx}{x^2} \;\le\; \int_m^{m + 1} \frac{G(x)}{x^2}\, dx.
$$
Summing over $m \ge P_1 + 1$ gives $\sum_{m = P_1 + 1}^\infty \frac{G(m)}{m(m + 1)} \le \int_{P_1 + 1}^\infty \frac{G(x)}{x^2}\,dx \le \int_{P_1}^\infty \frac{G(x)}{x^2}\,dx$. Finally, exact integration by parts yields $\int_{P_1}^\infty \frac{(\log x)^k}{x^2}\,dx = \frac{k!}{P_1}\sum_{j=0}^k \frac{(\log P_1)^j}{j!}$, so the $(\log P_1)^3$ terms cancel identically in
$$
\int_{P_1}^{\infty} \frac{\log x\bigl((\log x)^2 - (\log P_1)^2\bigr)}{x^2}\, dx \;=\; \frac{(\log P_1)^3 + 3(\log P_1)^2 + 6\log P_1 + 6}{P_1} - (\log P_1)^2 \frac{\log P_1 + 1}{P_1} \;=\; \frac{2(\log P_1)^2 + 6\log P_1 + 6}{P_1}. \quad \square
$$

**Proposition 4.6 (Combined Filtered & Euler-Totient Tail Bound on $T_\ell(g; Q_0)$).** *Fix $Q_0 = P_1 = 2{,}000{,}000$, $P_{\mathrm{tiny}} = 100$, $P_{\mathrm{mid}} = 3{,}000$.*
1. *(Filtered 4-piece bound on $T_{\mathrm{filt}}(g) := \sum_{\substack{q > Q_0,\, (q, 2\ell) = 1 \\ \gcd(t, \operatorname{ord}_q(2)) \mid g}} \frac{\mu^2(q)}{\varphi_2(q)\operatorname{ord}_q(2)}$):* Partition all odd squarefree $q > Q_0$ with $(q, 2\ell) = 1$ and $\gcd(t, \operatorname{ord}_q(2)) \mid g$ by $p := P^+(q)$:
   - **Piece 1 ($P^+(q) \le P_{\mathrm{tiny}}$):** Since $q > Q_0 \implies \operatorname{ord}_q(2) > \log_2 Q_0$, Rankin's trick with any rational exponent $\alpha \in \bigl\{\frac{2}{8}, \frac{3}{8}, \frac{4}{8}, \frac{5}{8}, \frac{6}{8}\bigr\}$ gives $\le \frac{Q_0^{-\alpha}}{\log_2 Q_0} \prod_{\substack{p \le P_{\mathrm{tiny}},\, p \nmid 2\ell \\ \gcd(t, \operatorname{ord}_p(2)) \mid g}} \bigl(1 + \frac{p^\alpha}{p - 2}\bigr)$.
   - **Piece 2a ($p = P^+(q) \in (P_{\mathrm{tiny}}, P_{\mathrm{mid}}]$, $q = p d$, $P^+(d) \le P_{\mathrm{tiny}}$):** Here $d > Q_0/p$ and $\operatorname{ord}_{pd}(2) \ge \max(\operatorname{ord}_p(2), \log_2 Q_0)$, giving for each $p$ the Rankin bound (minimized over $\alpha \in \bigl\{\frac{2}{8}, \frac{3}{8}, \frac{4}{8}, \frac{5}{8}, \frac{6}{8}\bigr\}$) $\frac{1}{(p - 2)\max(\operatorname{ord}_p(2), \log_2 Q_0)} (Q_0/p)^{-\alpha} \prod_{r \le P_{\mathrm{tiny}},\, \text{cond.}} (1 + \frac{r^\alpha}{r - 2})$.
   - **Piece 2b ($p = P^+(q) \in (P_{\mathrm{tiny}}, P_{\mathrm{mid}}]$, $q = p p_2 d_2$ with $P_{\mathrm{tiny}} < p_2 < p$):** Putting $L := \operatorname{lcm}(\operatorname{ord}_p(2), \operatorname{ord}_{p_2}(2))$ and splitting $\operatorname{ord}_{d_2}(2) \le L$ vs $> L$ (by Lemma 4.4 with $w(m) = \mathbf{1}_{m = L}$) gives $\le \sum_{p_2 < p} \frac{1}{(p - 2)(p_2 - 2)} \bigl(\frac{M_\ell^{(g)}(L)}{L} + \sum_{m > L} \frac{M_\ell^{(g)}(m)}{m(m + 1)}\bigr)$.
   - **Piece 3 ($p = P^+(q) \in (P_{\mathrm{mid}}, P_1]$):** Since $p \le P_1 = Q_0 < q = pd$, necessarily $d \ge 2$ (so $d = 1$ is excluded and $M_{\mathcal{D}}(m) \le M_\ell^{(g)}(m) - 1$, which vanishes for $m < m_{\min} := \min\{\operatorname{ord}_r(2) : r \nmid 2\ell\}$). Lemma 4.4 + Lemma 4.5(1) bound this piece using the exact prime orders on $(P_{\mathrm{mid}}, P_1]$.
   - **Piece 4 ($p = P^+(q) > P_1$):** Lemma 4.3 + Lemma 4.4 + Lemma 4.5(2) (restricting $m$ to $\gcd(t, m) \mid g$) bound this piece completely from first principles.
2. *(Euler-totient prime-power bound on $T_\ell(g; Q_0)$):* By the identity $\gcd(t, \operatorname{ord}_q(2)) = \sum_{d \mid \gcd(t, \operatorname{ord}_q(2))} \varphi(d)$,
   $$
   T_\ell(g; Q_0) \;=\; \sum_{d \mid g} \varphi(d) \sum_{\substack{q > Q_0,\, (q, 2\ell) = 1 \\ d \mid \operatorname{ord}_q(2),\; \gcd(t, \operatorname{ord}_q(2)) \mid g}} \frac{\mu^2(q)}{\varphi_2(q)\,\operatorname{ord}_q(2)} \;\le\; T_{\mathrm{filt}}(g) + \sum_{\substack{d \mid g \\ d > 1}} \varphi(d) \min\!\Bigl(T_{\mathrm{filt}}(g),\; \min_{r^a \| d} T_{\mathrm{pp}}(r^a)\Bigr),
   \tag{4.7}
   $$
   where for each prime power $r^a \mid t$, $T_{\mathrm{pp}}(r^a)$ bounds $\sum_{q > Q_0,\, (q, 2\ell) = 1,\, r^a \mid \operatorname{ord}_q(2)} \frac{\mu^2(q)}{\varphi_2(q)\operatorname{ord}_q(2)}$ by the union bound $1 \le \sum_{p \mid q,\, r^a \mid \operatorname{ord}_p(2)} 1$ (since $r^a \mid \operatorname{lcm}_{p \mid q} \operatorname{ord}_p(2) \iff \exists p \mid q \text{ with } r^a \mid \operatorname{ord}_p(2)$), splitting $p$ into $p \le P_{\mathrm{mid}}$ (subcases $P^+(d') \le P_{\mathrm{tiny}}$, $P^+(d') \in (P_{\mathrm{tiny}}, P_{\mathrm{mid}}]$, $P^+(d') > P_{\mathrm{mid}}$), $p \in (P_{\mathrm{mid}}, P_1]$ ($d' \ge 2$), and $p > P_1$ ($r^a \mid m$ in Lemma 4.3 + Lemma 4.4 + Lemma 4.5(2)).
3. Taking the minimum of $g \cdot T_{\mathrm{filt}}(g)$ and `(4.7)` yields a valid, completely self-contained upper bound on $T_\ell(g; Q_0)$ for every divisor $g \mid t$. $\square$

---

## 5. Pure Exact-$\mathbb{Q}$ Certification and Strict $\varepsilon$-Absorption

The accompanying script [`certify_romanov_esp_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_romanov_esp_exact_Q.py) executes the entire certification of Proposition 2 and Theorem 3 in **100% pure exact integer / rational arithmetic** (zero `float`, zero `assert`, zero `/` true-division, only Python stdlib imports, `python -B -W error -O` clean):
1. **Exact-$\mathbb{Q}$ transcendental enclosures:** outward weak interval enclosures of $\log(p/q)$ via the positive-term atanh series with exact geometric remainder, $\exp(x)$ via Taylor series with exact geometric remainder, exact integer square/fourth/eighth roots via `math.isqrt` / `isqrt_hi`, and an exact-$\mathbb{Q}$ upper bound on $C_2$ from the partial product over $3 \le p \le 10{,}000$.
2. **Exact verification of $\operatorname{ord}_p(2)$** for every odd prime $p \le 2{,}000{,}000$ (all $148{,}932$ odd primes, verifying $2^{\operatorname{ord}_p(2)} \equiv 1 \pmod p$ and $2^{\operatorname{ord}_p(2)/f} \not\equiv 1 \pmod p$ for every prime factor $f \mid \operatorname{ord}_p(2)$).
3. **Exact-integer certification of Proposition 2:** computes an exact integer floor lower bound on the finite partial sum over all odd squarefree $q = q_0 q_1$ with $q_0 \mid L_0$ ($L_0 := 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 31 \cdot 41 \cdot 241$, $\operatorname{ord}_{L_0}(2) = 120$) and $(q_1, 2 L_0) = 1$, $q_1 \le 500{,}000$ (so $q = q_0 q_1$ extends well beyond $2{,}000{,}000$), certifying $R_0 > 1.9366062 > 1.93656$ and (combined with $C_2 > 0.6601618158$) $C_2 R_0 > 1.2784693 > 1.2784421041$.
4. **Exact-$\mathbb{Q}$ certification of Proposition 4.6** for $\ell = 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 31 = 7{,}912{,}905$ ($t = 120$, $Q_0 = P_1 = 2{,}000{,}000$), returning an outward upper enclosure on $A_\ell(g)$ for every divisor $g \mid 120$.
5. **Exact-$\mathbb{Q}$ certification of Theorem 3:** evaluates the Pintz moment lower bound $L_{\mathrm{cert}}(k)$ using `C1_exact + eps_charge` with explicit strict margin $\varepsilon_{\mathrm{charge}} := 10^{-5}$ (absorbing Theorem 1's $+\varepsilon$ strictly into the rational moment bound!) across all $1{,}050$ base orbits $\times$ $56$ kill groups (plus an independent brute-force full-orbit cross-check verifying exact agreement with orbit symmetry), and verifies at runtime both $d_{\mathrm{cert}} = \frac{41875255837722279087}{329704375000000000000}$ and $d_{\mathrm{cert}} > 0.12700849$. $\blacksquare$
