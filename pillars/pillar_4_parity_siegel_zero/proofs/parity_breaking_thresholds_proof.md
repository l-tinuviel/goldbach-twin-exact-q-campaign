# Sharp Quantitative One-Sided Parity-Breaking, Narrow-Window Type II, Spectral-Gap, and Weighted-Sieve LP Duality Theorems for Twin Primes and Binary Goldbach

**Package #35 (Phase 29 — Parity Barrier Quantitative Thresholds)**
**Pure Exact-$\mathbb{Q}$ Companion Certifier:** `certify_parity_breaking_thresholds_exact_Q.py`
**Pinned SHA-256:** `1C852227CE7E26BD1A3ADF4096D1FB4EFF4EFBC20B5610F6C3EE4C963BCB13CB`
**Upstream Frozen Engines Cited (Read-Only):**
- **Package #1 (`a2_233_384_spectral_proof.md`, Codex R5 `ACCEPT 0/0/0`):** Unconditional Binary Goldbach triply well-factorable level $\vartheta_{\max} = \frac{15 - 2\theta}{24} = \frac{233}{384}$ (Theorem 1, Theorem 2, verbatim Lemma 3 with $\delta_{\mathrm{comp}} = 10^{-5}$).
- **Package #10 (`twin_chen_pascadi_proof.md` / `certify_twin_chen_pascadi_exact_Q.py`, Codex R11 `ACCEPT 0/0/0`):** Twin Primes Pascadi $\vartheta_{\max} = \frac{5}{8}$ (`arXiv:2505.00653v2`, Theorem 1.2 & Proposition 5.9, $\delta = 10^{-6}$, $\varepsilon = 10^{-5}$) 3-step Buchstab & 13-term Wu/Chen sieve engine.
- **Package #11 (`goldbach_chen_v2_233_384_proof.md` / `certify_goldbach_chen_v2_exact_Q.py`, Codex R5 `ACCEPT 0/0/0`):** Binary Goldbach $\vartheta_{\max} = \frac{233}{384}$ (verbatim Lemma 3, $\delta_{\mathrm{comp}} = 10^{-5}$, $\varepsilon_{\mathrm{comp}} = 10^{-4}$) 3-step Buchstab & 13-term Wu/Chen sieve engine.

---

## Executive Summary

Selberg's Parity Barrier prevents any classical sieve — even under the full Elliott–Halberstam Conjecture ($\vartheta = 1$) — from distinguishing primes ($\Omega(n) = 1$) from semiprimes ($\Omega(n) = 2$) on its own. Within the sieve-based framework developed in this package, breaking the Parity Barrier for the **Twin Prime Conjecture** or the **Binary Goldbach Conjecture** combines the strongest unconditional sieve lower bounds with a quantitative *non-sieve* (parity-breaking) input.

In this note, we prove and certify in **100% pure exact $\mathbb{Q}$** (zero floating-point literals, zero `float` identifiers, zero `assert` statements, zero true-division `/` operators, stdlib-only, `python -B -W error -O` clean) **four sharp quantitative threshold theorems** powered directly by Pascadi's $\frac{5}{8}$ Twin Prime engine and our $\frac{233}{384}$ Binary Goldbach engine:

1. **Theorem 1 (Unconditional Strictly-Positive One-Sided Liouville Parity-Breaking on $S_\alpha$, $\Omega \le 3$):**
   On the rough sifted set $S_\alpha$ with $\alpha \in (\frac{1}{4}, \frac{1}{3})$ (so every squarefree element has $\Omega(n) \in \{1, 2, 3\}$ only), any one-sided upper bound $\limsup \bar{\lambda}_\alpha < \lambda_*(\alpha)$ on the average Liouville value unconditionally implies $\liminf P_1(\alpha)/\Pi(X) > 0$ (positive lower density on the Hardy–Littlewood scale for Twin Primes, resp. Binary Goldbach for every sufficiently large even $N$). Whereas the uniform 0-step linear-sieve lower bound at classical Bombieri–Vinogradov level $\vartheta = \frac{1}{2}$ vanishes on all $\alpha \ge \frac{1}{4}$, our beyond-$\frac{1}{2}$ engines certify **strictly positive** thresholds $\lambda_*(\alpha) > 0$ both at sharp sampled points and continuously across full intervals for **both** conjectures — meaning Möbius cancellation $\bar{\lambda}_\alpha = o(1)$ is *not* required, and even a substantial positive Liouville bias ($> 63.68\%$ even-$\Omega$ share for Twin Primes, $> 53.16\%$ for Binary Goldbach) still breaks the Parity Barrier.
2. **Theorem 2 (Exact Zero-$P_3$ Chen-Weighted One-Sided Liouville Parity-Breaking Identity):**
   Using our exact-$\mathbb{Z}$ 13-term Chen weight $W(n)$ (with $W(n) = 4$ on primes and $W(n) \le 0$ on all squarefree $n \in (X^{9/10}, X]$ with $\Omega(n) \ge 3$ and $P^-(n) \ge X^{k_1}$), the pointwise identity $\frac{1 - \lambda(n)}{2} W(n) \le 4\,\mathbf{1}_{n \text{ prime}}$ eliminates *every* $\Omega \ge 2$ error term simultaneously, yielding two sufficient one-sided parity-breaking criteria from freshly certified lower bounds $c_{\mathrm{Chen}}$.
3. **Theorem 3 (Narrow-Window Type II Certified Test Points & Exact Goldbach Spectral-Gap Theorem):**
   - **(3A)** Certifies rigorous exact-$\mathbb{Q}$ lower bounds on $\liminf |S_z|/\Pi$ strictly exceeding exact-$\mathbb{Q}$ upper enclosures of the Hardy–Littlewood composite mass $H_{\mathrm{comp}}(z) = H_2(z) + H_3(z) + H_4(z)$ ($\Omega \le 4$ only), certifying test points $z = \frac{19}{80} = 0.2375$ for Binary Goldbach ($\frac{233}{384}$) and $z = \frac{491}{2000} = 0.2455$ for Twin Primes (Pure Pascadi $\frac{5}{8}$, where $H_4(0.2455) \le 0.0000106$), contrasted with the uniform 0-step linear-sieve lower bound at BV level $\frac{1}{2}$ failing already at $z = \frac{1}{5}$.
   - **(3B)** Proves algebraically in exact $\mathbb{Q}$ (certified by symbolic bivariate polynomial-coefficient identities in $\mathbb{Z}[t, \theta]$ and $\mathbb{Z}[r, \theta]$) that within the spectral Cauchy–Schwarz / Hecke moment bounds of Package #1 (`a2_233_384_spectral_proof.md`), the resulting Goldbach exponent depends solely on the finite-place Ramanujan–Petersson exponent $\theta_{\mathrm{fin}}$ (independent of Selberg's archimedean exponent $\theta_{\mathrm{arch}}$), attains its maximum $\vartheta_{\mathrm{Gold}}(\theta_{\mathrm{fin}}) = \frac{15 - 2\theta_{\mathrm{fin}}}{24}$ at $r = 2, t = \frac{1}{2}$ (unique on $t \in [0, \frac{1}{2}]$ whenever $\theta_{\mathrm{fin}} > 0$ and unique on $r \in \mathbb{Z}_{\ge 2}$ for all $\theta_{\mathrm{fin}} \in [0, \frac{7}{32}]$), and closes the entire $\frac{7}{384}$ gap to $\frac{5}{8}$ at $\theta_{\mathrm{fin}} = 0$.
4. **Theorem 4 (Exact Rational Farkas LP Duality Bracket for the Tied 11-Coordinate Wu/Chen Family & Uniform Benchmarks):**
   - **(4A)** Certifies via explicit exact-$\mathbb{Q}$ homogeneous Farkas dual vectors $y \in \mathbb{Q}_{\ge 0}^{|A|}$ (against conservative transcendental brackets on the five semiprime integration intervals) tight 9-decimal brackets $[\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}]$ on the global LP supremum of $(b \cdot c)/H_{\mathrm{exact}}(c)$ across the tied 11-coordinate non-negative Wu/Chen weight family ($c_4 = c_5 = c_{16} =: c_{45}$, single coefficient $c_9$ for $S_{9,10}'$, $A c \le 0$, $H_{\mathrm{exact}}(c) > 0$), reaching $\approx 89.05\%$ of the interval-resolved Semiprime-ONLY Type II criterion for Twin Primes.
   - **(4B)** Certifies exact-$\mathbb{Q}$ uniform-level 0-step linear-sieve brackets showing that composite Type II at $z = \frac{1}{4}$ ($\Omega \le 3$ only) crosses in $(\frac{6172}{10000}, \frac{6173}{10000})$ — lying strictly between $\frac{233}{384}$ and $\frac{5}{8}$ — while unweighted semiprime-ONLY Type II at $z = \frac{1}{3}$ ($\Omega = 2$ only) crosses in $(\frac{7683}{10000}, \frac{7684}{10000})$.

---

## 1. Setup and Theorem 1 (Strictly-Positive One-Sided Liouville Parity-Breaking on $S_\alpha$)

### 1.1 Sifted Sequences and Squarefree Truncation

Let $\Pi_2(x) := \frac{2 C_2 x}{(\log x)^2}$ (with twin prime constant $C_2 := \prod_{p > 2}(1 - (p-1)^{-2})$), and for an even integer $N \ge 4$ let $C(N) := C_2 \prod_{p \mid N,\, p > 2} \frac{p-1}{p-2}$ and $\Pi_N(N) := \frac{2 C(N) N}{(\log N)^2}$. Define the truncated shifted-prime sequences:
$$
\mathcal{B}(x) \;:=\; \bigl\{p + 2 : x^{9/10} < p \le x - 2\bigr\}, \qquad
\mathcal{A}(N) \;:=\; \bigl\{N - p : p < N,\; N - p > N^{9/10},\; (N - p, N) = 1\bigr\}.
$$
Every $n \in \mathcal{B}(x)$ satisfies $x^{9/10} < n \le x$ literally, and every $n \in \mathcal{A}(N)$ satisfies $N^{9/10} < n < N$. Excluding $p \le x^{9/10}$ or $p \in (x - 2, x]$ (resp. $N - p \le N^{9/10}$ or $p \mid N$) removes at most $O(X^{9/10}) = o(\Pi(X))$ primes, where $(X, \Pi, \mathcal{S})$ denotes either $(x, \Pi_2(x), \mathcal{B}(x))$ (Twin Primes) or $(N, \Pi_N(N), \mathcal{A}(N))$ (Binary Goldbach).

For any real $\alpha \in (0, \frac{1}{3})$, set
$$
S_\alpha \;:=\; \bigl\{n \in \mathcal{S} : P^-(n) \ge X^\alpha\bigr\}, \qquad
S_\alpha^{\flat} \;:=\; \bigl\{n \in S_\alpha : \mu^2(n) = 1\bigr\}.
$$

**Lemma 1.1 (Squarefree and $\Omega$-Support Truncation).**
*For every fixed $\alpha \in (\frac{1}{4}, \frac{1}{3})$ and all $X \ge 2$:*
1. $|S_\alpha \setminus S_\alpha^\flat| \le \sum_{p \ge X^\alpha} \lfloor X / p^2 \rfloor \ll \frac{X^{1 - \alpha}}{\log X} = o(\Pi(X))$.
2. *Every $n \in S_\alpha^\flat$ satisfies $n \le X < X^{4\alpha}$ (since $4\alpha > 1$), hence $\Omega(n) \in \{1, 2, 3\}$.*

*Proof.* Every non-squarefree $n \in S_\alpha$ is divisible by $p^2$ for some prime $p \ge X^\alpha$, and $\sum_{p \ge X^\alpha} p^{-2} \ll X^{-\alpha}/\log X$. For (2), if $\Omega(n) \ge 4$ then $n \ge (X^\alpha)^4 = X^{4\alpha} > X$, contradicting $n \le X$. $\square$

### 1.2 Statement and Proof of Theorem 1

For $k \in \{1, 2, 3\}$ let $P_k(\alpha) := \#\{n \in S_\alpha^\flat : \Omega(n) = k\}$, and define the average Liouville value and even-parity proportion on $S_\alpha$:
$$
\bar{\lambda}_\alpha \;:=\; \frac{1}{|S_\alpha|}\sum_{n \in S_\alpha} \lambda(n) \;\in\; [-1, 1], \qquad
e_\alpha \;:=\; \frac{\#\{n \in S_\alpha : \Omega(n) \text{ is even}\}}{|S_\alpha|} \;=\; \frac{1 + \bar{\lambda}_\alpha}{2} \;\in\; [0, 1],
$$
where $\lambda(n) := (-1)^{\Omega(n)}$ is Liouville's function.

**Theorem 1 (Unconditional Strictly-Positive One-Sided Liouville Parity-Breaking).**
*Let $\alpha \in (\frac{1}{4}, \frac{1}{3})$ be a threshold for which the asymptotic sieve bounds $\liminf_{X \to \infty} |S_\alpha|/\Pi(X) \ge L_S > 0$ and $\limsup_{X \to \infty} P_3(\alpha)/\Pi(X) \le U_3$ hold unconditionally. Define*
$$
\lambda_*(\alpha) \;:=\; 1 - \frac{2 U_3}{L_S} \;=\; \frac{L_S - 2 U_3}{L_S}, \qquad
e_*(\alpha) \;:=\; \frac{1 + \lambda_*(\alpha)}{2} \;=\; 1 - \frac{U_3}{L_S}.
$$
*Then for every $\eta > 0$, any one-sided upper bound $\limsup_{X \to \infty} \bar{\lambda}_\alpha \le \lambda_*(\alpha) - \eta$ (equivalently $\limsup_{X \to \infty} e_\alpha \le e_*(\alpha) - \frac{\eta}{2}$) implies*
$$
\liminf_{X \to \infty} \frac{P_1(\alpha)}{\Pi(X)} \;\ge\; \frac{L_S\,\eta}{2} \;>\; 0,
$$
*and in particular proves the Twin Prime Conjecture (for $\mathcal{S} = \mathcal{B}(x)$) or Binary Goldbach for all sufficiently large even integers $N$ (for $\mathcal{S} = \mathcal{A}(N)$) with positive lower density on the Hardy–Littlewood scale.*

*Moreover, using 100% Pure Pascadi $\vartheta_{\max} = \frac{5}{8}$ (zero Fouvry–Grupp) for Twin Primes and our verbatim Lemma 3 $\vartheta_{\max} = \frac{233}{384}$ engine for Binary Goldbach, the pure exact-$\mathbb{Q}$ certifier (at default `scale=2`, with the full $t_3 > A_{\mathrm{lo}}$ tail split restored and regression-checked) certifies:*
- **Twin Primes (100% Pure Pascadi $\frac{5}{8}$, ZERO Fouvry–Grupp):**
  - Best sampled threshold at $\alpha = \frac{2733}{10000} = 0.2733$: $L_S \ge 0.677191$, $U_3 \le 0.245899$, yielding
    $$\lambda_*^{\mathrm{Twin}}(0.2733) \;\ge\; +0.273771, \qquad e_*^{\mathrm{Twin}}(0.2733) \;\ge\; 0.636885$$
    (more than $63.68\%$ of $S_{0.2733}^{\mathrm{Twin}}(x)$ may have even $\Omega(p+2)$ and Twin Primes still holds with positive lower density on the Hardy–Littlewood scale).
  - Continuous strict positivity across **all** real $\alpha \in [\frac{250001}{10^6}, \frac{285715}{10^6}]$ via monotonicity $L_S(b) - 2 U_3(a) > 0$ on 12 consecutive subintervals, with $\min_{[a,b]}(L_S(b) - 2 U_3(a)) \ge 0.056406 > 0$ (sampled endpoint bounds: $\lambda_*^{\mathrm{Twin}}(0.250001) \ge +0.187989$, $\lambda_*^{\mathrm{Twin}}(0.270) \ge +0.271078$, $\lambda_*^{\mathrm{Twin}}(0.285715) \ge +0.209386$).
- **Binary Goldbach (100% verbatim Lemma 3, $\frac{233}{384}$):**
  - Best sampled threshold at $\alpha = \frac{2535}{10000} = 0.2535$: $L_S \ge 0.969819$, $U_3 \le 0.454245$, yielding
    $$\lambda_*^{\mathrm{Gold}}(0.2535) \;\ge\; +0.063239, \qquad e_*^{\mathrm{Gold}}(0.2535) \;\ge\; 0.531619$$
    (more than $53.16\%$ of $S_{0.2535}^{\mathrm{Gold}}(N)$ may have even $\Omega(N-p)$ and Binary Goldbach still holds for every sufficiently large even $N$ with positive lower density on the Hardy–Littlewood scale).
  - Continuous strict positivity across **all** real $\alpha \in [\frac{250001}{10^6}, \frac{260000}{10^6}]$ via monotonicity $L_S(b) - 2 U_3(a) > 0$ on 11 consecutive subintervals, with $\min_{[a,b]}(L_S(b) - 2 U_3(a)) \ge 0.019659 > 0$ (sampled endpoint bounds: $\lambda_*^{\mathrm{Gold}}(0.250001) \ge +0.060692$, $\lambda_*^{\mathrm{Gold}}(0.253) \ge +0.063186$, $\lambda_*^{\mathrm{Gold}}(0.260) \ge +0.051483$).

*Proof.* By Lemma 1.1, every $n \in S_\alpha^\flat$ has $\Omega(n) \in \{1, 2, 3\}$, so
$$
|S_\alpha^\flat| \;=\; P_1(\alpha) + P_2(\alpha) + P_3(\alpha), \qquad
\sum_{n \in S_\alpha^\flat} \lambda(n) \;=\; -P_1(\alpha) + P_2(\alpha) - P_3(\alpha).
$$
Subtracting the second identity from the first eliminates $P_2(\alpha)$ identically:
$$
2 P_1(\alpha) + 2 P_3(\alpha) \;=\; |S_\alpha^\flat| - \sum_{n \in S_\alpha^\flat} \lambda(n) \;=\; \bigl(1 - \bar{\lambda}_\alpha\bigr)|S_\alpha| - 2\,\#\bigl\{n \in S_\alpha \setminus S_\alpha^\flat : \Omega(n) \text{ odd}\bigr\}.
$$
By Lemma 1.1(1), the final term is $O(X^{1-\alpha}/\log X) = o(\Pi(X))$. Since $\bar{\lambda}_\alpha \in [-1, 1]$, we have $0 \le 1 - \bar{\lambda}_\alpha \le 2$ **unconditionally**. Multiplying $1 - \bar{\lambda}_\alpha \ge 0$ by $|S_\alpha|/\Pi(X) \ge L_S - o(1)$ and subtracting $2 P_3(\alpha)/\Pi(X) \le 2 U_3 + o(1)$ gives
$$
\frac{2 P_1(\alpha)}{\Pi(X)} \;\ge\; (1 - \bar{\lambda}_\alpha)(L_S - o(1)) - 2 U_3 - o(1) \;=\; L_S\bigl(\lambda_*(\alpha) - \bar{\lambda}_\alpha\bigr) - o(1).
$$
Taking $\liminf_{X \to \infty}$ under $\limsup_{X \to \infty} \bar{\lambda}_\alpha \le \lambda_*(\alpha) - \eta$ yields $\liminf_{X \to \infty} 2 P_1(\alpha)/\Pi(X) \ge L_S \eta$, i.e. $\liminf_{X \to \infty} P_1(\alpha)/\Pi(X) \ge \frac{1}{2} L_S \eta > 0$.

For each fixed rational $\alpha > z_b$, Buchstab's exact identity gives
$$
|S_\alpha| \;=\; S(\mathcal{S}; X^{z_b}) - \sum_{X^{z_b} \le p < X^\alpha} S(\mathcal{S}_p; p),
$$
where $\liminf S(\mathcal{S}; X^{z_b})/\Pi(X) \ge S_{z_b}^{\mathrm{lo}}$ is certified via 3-step Buchstab down to $z_0 = \frac{1}{500}$ (`compute_S_lower`), each prime-removal integral on $[z_b, \alpha]$ is upper-bounded via the cellwise minimum of Chen switching, closed-form finite-$\varepsilon$ 0-step linear sieve, and hybrid 1-step + 2-step Buchstab (`_S_p_cell_integral`), and $\limsup P_3(\alpha)/\Pi(X) \le U_3(\alpha)$ is upper-bounded via Chen switching (`compute_switched_1D_upper` with the 3-step Buchstab switching constant $G_{\mathrm{sw}}(\frac{1}{5})$, restoring the exact tail split at $t_3 = A_{\mathrm{lo}}$ from frozen Packages #10 and #11):
$$
P_3(\alpha) \;\le\; \sum_{\substack{X^\alpha \le p_1 < X^{1/3} \\ p_1 < p_2 < (X/p_1)^{1/2}}} S(\mathcal{S}_{p_1 p_2}; p_2) + O\!\left(\frac{X^{1-\alpha}}{\log X}\right)
\;\le\; \left(\frac{G_{\mathrm{sw}}(\frac{1}{5})}{e^\gamma} \int_\alpha^{1/3} \frac{\log((1 - 2t)/t)}{t(1-t)}\,dt + o(1)\right)\Pi(X).
$$
Finally, both $|S_\alpha|$ and $P_3(\alpha)$ are non-increasing in $\alpha$: for every subinterval $[a, b] \subset (\frac{1}{4}, \frac{1}{3})$ and every real $\alpha \in [a, b]$, $|S_\alpha| \ge |S_b|$ and $P_3(\alpha) \le P_3(a)$, so $L_S(b) > 2 U_3(a)$ certifies $\lambda_*(\alpha) \ge 1 - \frac{2 U_3(a)}{L_S(b)} > 0$ simultaneously for every real $\alpha \in [a, b]$. All enclosures use exact integer arithmetic scaled by $S = 10^{15}$. $\square$

**Remark 1.2 (Contrast with Uniform 0-Step BV Benchmark and Hardy–Littlewood).**
At classical Bombieri–Vinogradov level $\vartheta = \frac{1}{2}$, the uniform 0-step linear-sieve lower bound $f(\frac{1/2}{\alpha})/(\alpha e^\gamma)$ vanishes identically for every $\alpha \ge \frac{1}{4}$, yielding no positive lower bound on $|S_\alpha|$ in the $\Omega \le 3$ regime. Meanwhile, under the Hardy–Littlewood conjecture, $\bar{\lambda}_\alpha^{\mathrm{HL}} = \frac{-1 + H_2(\alpha) - H_3(\alpha)}{1 + H_2(\alpha) + H_3(\alpha)}$ is *negative* near our sampled thresholds: at $\alpha = 0.273$, $H_2 \approx 0.979455$ and $H_3 \approx 0.075501$ give $\bar{\lambda}_{0.273}^{\mathrm{HL}} \approx -0.046739$; at $\alpha = 0.253$, $H_2 \approx 1.082676$ and $H_3 \approx 0.136365$ give $\bar{\lambda}_{0.253}^{\mathrm{HL}} \approx -0.024195$. Thus our certified strictly positive thresholds sit dramatically above both $0$ and the conjectured true values.

---

## 2. Theorem 2 (Exact Zero-$P_3$ Chen-Weighted One-Sided Liouville Parity-Breaking Identity)

Let $W(n)$ denote the 13-term Wu/Chen weight-4 linear combination certified in Packages #10 and #11 (with parameters $(k_1, k_2, t_c) = (\frac{877}{10000}, \frac{1515}{10000}, \frac{277}{1000})$ for Twin Primes and $(\frac{85}{1000}, \frac{148}{1000}, \frac{260}{1000})$ for Binary Goldbach):
$$
W(n) \;:=\; 3 S_1'(n) + S_2'(n) + S_3'(n) + S_4'(n) + S_5'(n) - 2 S_6'(n) - 2 S_7'(n) - S_{9,10}'(n) - S_{12}'(n) - S_{13}'(n) - 2 S_{14}'(n) - S_{15}'(n) - S_{16}'(n),
$$
supported on $n \in \mathcal{S}$ with $P^-(n) \ge X^{k_1}$.

**Theorem 2 (Exact Zero-$P_3$ Chen-Weighted Liouville Parity-Breaking).**
1. *For every squarefree $n \in \mathcal{S}$ (hence $X^{9/10} < n \le X$) with $P^-(n) \ge X^{k_1}$,*
   $$
   \frac{1 - \lambda(n)}{2}\,W(n) \;\le\; 4\,\mathbf{1}_{n \text{ prime}}.
   \tag{2.1}
   $$
2. *Consequently, setting $A_X := \frac{1}{4\,\Pi(X)}\sum_{n \in \mathcal{S}} W(n)$ and $B_X := \frac{1}{4\,\Pi(X)}\sum_{n \in \mathcal{S}} \lambda(n)\,W(n)$,*
   $$
   \frac{P_1}{\Pi(X)} \;\ge\; \frac{1}{2}\bigl(A_X - B_X\bigr) - o(1).
   \tag{2.2}
   $$
   *Since $\liminf_{X \to \infty} A_X \ge c_{\mathrm{Chen}} > 0$ unconditionally, **either** of the following two sufficient one-sided criteria:*
   - *(i) $\limsup_{X \to \infty} B_X < c_{\mathrm{Chen}}$, **or***
   - *(ii) $\limsup_{X \to \infty} \dfrac{B_X}{A_X} < 1$ (note: (ii) is strictly weaker than (i) whenever $\liminf A_X > c_{\mathrm{Chen}}$)*

   *unconditionally implies $\liminf_{X \to \infty} P_1/\Pi(X) > 0$ (Twin Primes, resp. Binary Goldbach for all sufficiently large even $N$, with positive lower density on the Hardy–Littlewood scale), where the self-contained certifier verifies:*
   - **Twin Primes (100% Pure Pascadi $\frac{5}{8}$):** $c_{\mathrm{Pure}} \ge 1.187026$;
   - **Twin Primes (Pascadi $\frac{5}{8}$ + Fouvry–Grupp):** $c_{\mathrm{FG}} \ge 1.272818$;
   - **Binary Goldbach ($\frac{233}{384}$):** $c_{\Pi} \ge 1.048431$ ($c_{C(N)} = 2 c_\Pi \ge 2.096862$).

*Proof.* On any squarefree $n \in (X^{9/10}, X]$ with $P^-(n) \ge X^{k_1}$, the exhaustive exact-$\mathbb{Z}$ verifier `verify_chen_liouville_identity_exact_Z` checks every feasible prime-factor signature across the five intervals $[k_1, k_2)$, $[k_2, \frac{1}{4})$, $[\frac{1}{4}, t_c)$, $[t_c, \frac{1}{3})$, $[\frac{1}{3}, 1]$ (168 $r \ge 3$ signatures for Twin Primes; 182 $r \ge 3$ signatures for Binary Goldbach) and confirms:
- $r = 1$: $W(n) = 4$ and $\lambda(n) = -1$, so $\frac{1 - \lambda(n)}{2} W(n) = 4$;
- $r = 2$: $\lambda(n) = +1$, so $\frac{1 - \lambda(n)}{2} W(n) = 0$;
- $r \ge 3$: $W(n) \le 0$ for *any* indicator $\Phi \in \{0, 1\}$, and since $\frac{1 - \lambda(n)}{2} \in \{0, 1\}$ is non-negative, $\frac{1 - \lambda(n)}{2} W(n) \le 0$.

For any non-squarefree $n \in \mathcal{S}$ with $P^-(n) \ge X^{k_1}$, $\Omega(n) \le \lfloor 1/k_1 \rfloor \le 11$ for large $X$, so all bounded-order divisor tuple counts in $W(n)$ give $|W(n)| \ll 1$ uniformly (including repeated prime factors); hence non-squarefree $n$ contribute at most $O(X^{1 - k_1}/\log X) = o(\Pi(X))$ to both $\sum W(n)$ and $\sum \lambda(n) W(n)$. Summing `(2.1)` over $n \in \mathcal{S}$ and dividing by $4\Pi(X)$ gives `(2.2)`. Under (i), $\liminf (A_X - B_X) \ge c_{\mathrm{Chen}} - \limsup B_X > 0$; under (ii), $A_X - B_X = A_X(1 - B_X/A_X)$ gives $\liminf (A_X - B_X) \ge c_{\mathrm{Chen}}(1 - \limsup B_X/A_X) > 0$. The lower bounds $\liminf A_X \ge c_{\mathrm{Chen}}$ are freshly certified from first principles by `compute_chen_13_terms` (with the $2 b_1 + 2\delta_{\mathrm{comp}} \le \theta_{\mathrm{lo}}$ admissibility guard enforced on every spectral cell). $\square$

---

## 3. Theorem 3 (Narrow-Window Type II Certified Test Points & Exact Goldbach Spectral-Gap Theorem)

### 3.1 Theorem 3A: Narrow-Window Type II Parity-Breaking in the $\Omega \le 4$ Regime

For any fixed $z \in (\frac{1}{5}, \frac{1}{4})$, every squarefree $n \in S_z^\flat$ has $\Omega(n) \in \{1, 2, 3, 4\}$ (zero $\Omega \ge 5$, since $5z > 1$). Writing $C(z) := P_2(z) + P_3(z) + P_4(z)$ for the count of composite elements in $S_z^\flat$, the Hardy–Littlewood Type II asymptotic for composites with all prime factors $\ge X^z$ predicts
$$
C(z) \;=\; \bigl(H_2(z) + H_3(z) + H_4(z) + o(1)\bigr)\,\Pi(X),
\tag{3.1}
$$
where
$$
H_2(z) := \log\!\left(\frac{1 - z}{z}\right), \qquad
H_3(z) := \int_z^{1/3} \frac{\log((1 - 2t)/t)}{t(1-t)}\,dt, \qquad
H_4(z) := \iint_{\substack{z \le t_1 \le t_2 \\ t_1 + 3 t_2 \le 1}} \frac{\log((1 - t_1 - 2 t_2)/t_2)}{t_1 t_2 (1 - t_1 - t_2)}\,dt_2\,dt_1.
$$

**Lemma 3.1 (Rigorous Exact-$\mathbb{Q}$ Upper Enclosures of $H_2, H_3, H_4$).**
1. $H_2(z)$ is enclosed directly by `log_rat_bounds(Q - z_q, z_q)`.
2. For $H_3(z)$, on each subinterval $[a, b] \subset [z, \lceil Q/3 \rceil/Q]$, $\log((1-2t)/t)$ is strictly decreasing (maximum at $t = a$) while $\int_a^b \frac{dt}{t(1-t)} = \log\!\left(\frac{b(1-a)}{a(1-b)}\right)$ is exact.
3. For $H_4(z)$ ($z = z_q/Q \in (\frac{1}{5}, \frac{1}{4})$), on the feasible triangle $T_z := \{z \le t_1 \le t_2,\; t_1 + 3 t_2 \le 1\}$, the integrand is non-negative everywhere. For each outer interval $[a_1/Q, b_1/Q] \subset [z, \frac{1}{4}]$, the inner grid spans $[a_1/Q, \lceil (Q - a_1)/3 \rceil / Q]$, so every inner cell $[a_2/Q, b_2/Q]$ satisfies $b_1/Q \le \frac{1}{4}$ and $b_2/Q \le \lceil (Q - a_1)/3 \rceil / Q \le \frac{1 - z}{3} + \frac{1}{Q} < \frac{4}{15} + 10^{-6}$, hence $1 - (b_1 + b_2)/Q > 0$ strictly. On every cell intersecting $T_z$ with positive area ($a_1 + 3 a_2 < Q$ and $b_2 \ge a_1$; the skipped equality boundary has zero measure):
   - $\log((1 - t_1 - 2 t_2)/t_2)$ is strictly decreasing in both $t_1$ and $t_2$, hence $\le \log((Q - a_1 - 2 a_2)/a_2)$;
   - $t_1 t_2 (1 - t_1 - t_2) \ge a_1 a_2 (Q - b_1 - b_2)/Q^3 > 0$.
   Summing the outward-rounded cell upper bounds over all such cells yields $H_4^{\mathrm{hi}}(z) \ge H_4(z)$. $\square$

**Theorem 3A (Certified Narrow-Window Type II Test Points).**
*If the composite Type II asymptotic `(3.1)` holds for $S_z$ at a threshold $z \in (\frac{1}{5}, \frac{1}{4})$ satisfying $L_S(z) > H_2^{\mathrm{hi}}(z) + H_3^{\mathrm{hi}}(z) + H_4^{\mathrm{hi}}(z)$ (where $\liminf |S_z|/\Pi \ge L_S(z)$), then $\liminf_{X \to \infty} P_1(z)/\Pi(X) \ge L_S(z) - H_{\mathrm{comp}}^{\mathrm{hi}}(z) > 0$. In pure exact $\mathbb{Q}$ (at default `scale=2`), the certifier establishes the following admissible test points (note: a negative lower-margin estimate at the next grid point merely reflects that our sieve lower bound does not certify that point, not an upper bound on the true threshold):*
- **Uniform 0-step BV benchmark ($\vartheta = \frac{1}{2}$):** the uniform 0-step linear-sieve lower bound fails already at $z = \frac{1}{5} = 0.200$ ($L_{\mathrm{lin}}(\frac{1}{2}, \frac{1}{5}) = 4\log\frac{3}{2} \le 1.621861 < 1.791435 \le H_2(\frac{1}{5}) + H_3(\frac{1}{5})$).
- **Binary Goldbach ($\frac{233}{384}$):** certified at test point $z = \frac{19}{80} = 0.2375$ with $L_S(0.2375) \ge 1.366240 > 1.364775 \ge H_{\mathrm{comp}}(0.2375)$ (margin $\ge +0.001465$, $\Omega \le 4$ only, $H_4(0.2375) \le 0.0002277$; also certified at $z = 0.235$ with margin $\ge +0.037155$ and $z = 0.237$ with margin $\ge +0.008663$).
- **Twin Primes (100% Pure Pascadi $\frac{5}{8}$):** certified at test point $z = \frac{491}{2000} = 0.2455$ with $L_S(0.2455) \ge 1.289638 > 1.287553 \ge H_{\mathrm{comp}}(0.2455)$ (margin $\ge +0.002085$, $\Omega \le 4$ only, $H_4(0.2455) \le 0.0000106$ — so the predicted four-factor Hardy–Littlewood contribution is at most $10.6 \times 10^{-6}$ on the $\Pi_2(x)$ scale; also certified at $z = 0.244$ with margin $\ge +0.020436$ and $z = 0.245$ with margin $\ge +0.008205$).

---

### 3.2 Theorem 3B: Exact Goldbach Spectral-Gap & Moment-Optimality Theorem

To analyze whether the $\frac{7}{384}$ gap between Binary Goldbach ($\frac{233}{384}$) and fixed-shift Twin Primes ($\frac{5}{8}$) can be narrowed within the spectral Cauchy–Schwarz / Hecke moment architecture of Package #1 (`a2_233_384_spectral_proof.md`), separate the Kim–Sarnak exponent into its two independent components:
- **$\theta_{\mathrm{fin}} \in [0, \frac{7}{32}]$** (finite-place Ramanujan–Petersson bound: $|\lambda_g(p)| \le p^{\theta_{\mathrm{fin}}/2} + p^{-\theta_{\mathrm{fin}}/2}$ for primitive Maass newforms $g$ of level $q$ and $p \nmid q$);
- **$\theta_{\mathrm{arch}} \in [0, \frac{7}{32}]$** (archimedean Selberg eigenvalue bound: $\lambda_1(\Gamma_0(q)) \ge \frac{1}{4} - \frac{\theta_{\mathrm{arch}}^2}{4}$).

**Theorem 3B (Exact Goldbach Spectral-Gap & Moment-Family Optimality).**
*Consider the dyadic dispersion architecture of `a2_233_384_spectral_proof.md` at $|a| = x$ ($\beta = 1$, Binary Goldbach) with finite-margin capacities from `a2_233_384_spectral_proof.md` (§5, lines 395–408): on each dyadic scale $T \in [T_0, x]$ with slack $d := 0.02\varepsilon$, $\eta_T := 0.011\varepsilon$, $\vartheta_T := \log_T(x^\vartheta) = \vartheta + o(1)$, $Q_1^{\max} := N T^{-d}$, $Q_2^{\max} := T^{u_T}$ with $u_T := 2\vartheta_T - 1 + 2d + 9\eta_T$, and $Q_3^{\max} := T^{\vartheta_T}/(Q_1^{\max} Q_2^{\max})$ (so `(1.1)` holds strictly: $Q_1^{\max} < N T^{-\eta_T}$ and $N^2 Q_2^{\max} (Q_3^{\max})^2 = T^{1 - 9\eta_T} < T^{1 - 8\eta_T}$):*

1. **Complete Independence from Selberg's Eigenvalue Conjecture:** *In the exceptional Maass bound `(5.3)` of `a2_233_384_spectral_proof.md`,*
   $$
   \left(1 + \left(\frac{N^2 Q_2 Q_3^2}{|a|}\right)^{\theta_{\mathrm{arch}}}\right) |a|^{\theta_{\mathrm{fin}}/2} \left(1 + \frac{|a|^{1/2}}{Z}\right)^{1/2},
   $$
   *`(1.1)` gives $N^2 Q_2 Q_3^2 < T^{1 - 8\eta_T} \le x^{1 - 8\eta_T} < |a| = x$, so $\left(\frac{N^2 Q_2 Q_3^2}{|a|}\right)^{\theta_{\mathrm{arch}}} \le 1$ for EVERY $\theta_{\mathrm{arch}} \ge 0$ (equality at $\theta_{\mathrm{arch}} = 0$, strict inequality for $\theta_{\mathrm{arch}} > 0$), bounding the bracket by $2$. Thus the resulting Goldbach exponent depends solely on $\theta_{\mathrm{fin}}$ (zero dependence on $\theta_{\mathrm{arch}}$).*

2. **Interpolation Branch $t \in [0, \frac{1}{2}]$:** *Geometrically interpolating between Lichtman's $L^\infty$ Hecke pull-out ($t = 0$: $|a|^{\theta_{\mathrm{fin}}}$) and Proposition E ($t = \frac{1}{2}$: $|a|^{\theta_{\mathrm{fin}}/2}(1 + |a|^{1/2}/Z)^{1/2}$) yields the two finite-margin dispersion exponents (at $Q_i = Q_i^{\max}$, $Z = (Q_2^{\max})^2$, with total slack cost $\le 0.61\varepsilon$ absorbed by shifting $\vartheta$ down by $\varepsilon$, then taking the supremum over $\varepsilon \to 0^+$):*
   $$
   v_1(t, \theta_{\mathrm{fin}}) \;=\; \frac{5 - (1 - t)\theta_{\mathrm{fin}}}{8}, \qquad
   v_2(t, \theta_{\mathrm{fin}}) \;=\; \frac{10 - 5t - 2(1 - t)\theta_{\mathrm{fin}}}{16 - 8t} \;=\; \frac{5}{8} - \frac{1 - t}{4(2 - t)}\,\theta_{\mathrm{fin}}.
   $$
   *By exact bivariate polynomial identities in $\mathbb{Z}[t, \theta_{\mathrm{fin}}]$:*
   $$
   v_1(t, \theta_{\mathrm{fin}}) - v_2(t, \theta_{\mathrm{fin}}) \;=\; \frac{t(1 - t)\theta_{\mathrm{fin}}}{8(2 - t)} \;\ge\; 0, \qquad
   v_2(\tfrac{1}{2}, \theta_{\mathrm{fin}}) - v_2(t, \theta_{\mathrm{fin}}) \;=\; \frac{(1 - 2t)\theta_{\mathrm{fin}}}{12(2 - t)} \;\ge\; 0 \quad (t \in [0, \tfrac{1}{2}]).
   $$
   *Hence $\min(v_1, v_2) = v_2(t, \theta_{\mathrm{fin}})$ on $[0, \frac{1}{2}]$; for every $\theta_{\mathrm{fin}} \in (0, \frac{7}{32}]$, $v_2$ is strictly increasing in $t$ with **unique** maximum at $t = \frac{1}{2}$ equal to $\frac{15 - 2\theta_{\mathrm{fin}}}{24}$, while at $\theta_{\mathrm{fin}} = 0$ every $t \in [0, \frac{1}{2}]$ attains $v_1 = v_2 = \frac{5}{8}$.*

3. **Higher Even-Moment Branch $r \in \mathbb{Z}_{\ge 2}$:** *In Proposition E (`(5.1)` of `a2_233_384_spectral_proof.md`), keep the oldform prefactor $q/z$ explicitly:*
   $$
   \Sigma_1(z; K) \;\ll_\varepsilon\; z^\varepsilon \sum_{q \mid z} \frac{q}{z} \sum_{\substack{e \mid (z/q) \\ e \le 2M'}} e \sum_{\substack{g \in \mathcal{B}^*(\Gamma_0(q)) \\ |\kappa_g| \le K}} \frac{|\rho_{g\infty}(1)|^2}{\cosh(\pi \kappa_g)}\, |\lambda_g(k)|^2 \left|\sum_{L \le m' \le 2L} a_{e m'} \overline{\lambda_g(m')}\right|^2 \qquad (L := M'/e \ge \tfrac{1}{2}).
   $$
   *For any fixed integer $r \ge 2$, write $|\lambda_g(k)|^2 = |\lambda_g(k)|^{2/r}\cdot |\lambda_g(k)|^{2(1 - 1/r)}$, pull out $|\lambda_g(k)|^{2/r} \ll_\varepsilon k^{\theta_{\mathrm{fin}}/r + \varepsilon}$, and apply Hölder's inequality with conjugate exponents $(\frac{r}{r-1}, r)$ over $g \in \mathcal{B}^*(\Gamma_0(q))$:*
   - *First factor (Lemma C):* $\bigl(K^2(1 + k^{1/2}/q)\bigr)^{1 - 1/r}$;
   - *Second factor ($2r$-th Hecke moment):* factor $m' = b u$ ($b \mid q^\infty$, $(u, q) = 1$, $|\lambda_g(b)| \le b^{-1/2}$). Splitting $b^{-1/2} = b^{-\frac{r-1}{2r}}\cdot b^{-\frac{1}{2r}}$ and applying Hölder with $(\frac{2r}{2r-1}, 2r)$ gives
     $$\left|\sum_{L \le m' \le 2L} a_{e m'}\overline{\lambda_g(m')}\right|^{2r} \;\le\; \left(\sum_{b \mid q^\infty} b^{-\frac{r-1}{2r-1}}\right)^{2r-1} \sum_{\substack{b \mid q^\infty \\ b \le 2L}} b^{-1} \left|\sum_{\substack{L/b \le u \le 2L/b \\ (u, q) = 1}} a_{e b u}\overline{\lambda_g(u)}\right|^{2r},$$
     where $\frac{r-1}{2r-1} \ge \frac{1}{3}$ gives $\sum_{b \mid q^\infty} b^{-\frac{r-1}{2r-1}} \ll_{\varepsilon'} q^{\varepsilon'}$. For each fixed $b$, iterated exact Hecke multiplicativity writes the inner $r$-th power as $\sum_{1 \le n \le (2L/b)^r,\, (n, q)=1} \alpha_n^{(b, r)} \overline{\lambda_g(n)}$, where each contributing tuple $(u_1, \dots, u_r) \in [L/b, 2L/b]^r$ satisfies $u_1 \cdots u_r = D^2 n$ with $D \le (2L/b)^{r/2}/\sqrt{n}$; for fixed $D$, divisor bounds control the ordered factorizations and intermediate divisor choices by $O_{r,\varepsilon}(L^\varepsilon)$, giving $|\alpha_n^{(b, r)}| \ll_{r,\varepsilon} L^\varepsilon (L/b)^{r/2}/\sqrt{n}$ and $\sum_n |\alpha_n^{(b, r)}|^2 \ll_{r,\varepsilon'} (L/b)^r L^{\varepsilon'}$. Applying Deshouillers–Iwaniec Theorem 2 on dyadic blocks and summing $\sum b^{-1 - r} < 2$ bounds the $2r$-th moment by $\ll_{r,\varepsilon} (q \cdot 2L)^\varepsilon (K^2 + L^r/q) L^r$.
   - *Combining with the oldform prefactor $q/z$:* since $q = q^{1 - 1/r}\cdot q^{1/r}$ and $z = z^{1 - 1/r}\cdot z^{1/r}$,
     $$\frac{q e}{z} \bigl(K^2(1 + k^{1/2}/q)\bigr)^{1 - 1/r} \bigl((K^2 + (M'/e)^r/q)(M'/e)^r\bigr)^{1/r} \;=\; z^{-1} K^{2 - 2/r} M' (q + k^{1/2})^{1 - 1/r}\bigl(q K^2 + (M'/e)^r\bigr)^{1/r},$$
     which by $q \le z$ and $e \ge 1$ is $\le K^{2 - 2/r} M' (1 + k^{1/2}/z)^{1 - 1/r} (K^2 + (M')^r/z)^{1/r}$. Using $(M')^2/z \ll x^{2\varepsilon_1}$ gives $(M')^r/z \ll z^{(r-2)/2} x^{r\varepsilon_1}$, producing the overflow factor $Z^{(r-2)/(2r)} = Q_2^{(r-2)/r}$ (up to $x^{\varepsilon_1}$).
   - *Summing $k = |a| n''$ over $n'' \mid a^\infty$:* the $n''$-exponent in the squared bound is $\frac{\theta_{\mathrm{fin}}}{r} + \frac{r - 1}{2r} = \frac{1}{2} - \frac{1 - 2\theta_{\mathrm{fin}}}{2r} < \frac{1}{2}$, so weighted Cauchy–Schwarz with $(n'')^{\mp 1/20}$ (`a2_233_384_spectral_proof.md`, eq. `(2.3)`) converges cleanly for every $r \ge 2$!
   - *Resulting moment-family exponent bounds:* substituting $Q_i = Q_i^{\max}$ with slack $d = 0.02\varepsilon, \eta_T = 0.011\varepsilon$ (where the `$1$` term shifts $Q_2^5 \to Q_2^{5 + (r-2)/r}$ and the `$|a|^{1/2}/Z$` term shifts $Q_2^5 \to Q_2^{5 - 2(1 - 1/r) + (r-2)/r} = Q_2^4$ identically for all $r \ge 2$) and taking the supremum over $\varepsilon \to 0^+$ yields
     $$\tilde{v}_1(r, \theta_{\mathrm{fin}}) \;=\; \frac{6r - 2 - \theta_{\mathrm{fin}}}{10r - 4}, \qquad \tilde{v}_2(r, \theta_{\mathrm{fin}}) \;=\; \frac{7r + 1 - 2\theta_{\mathrm{fin}}}{12r} \;=\; \frac{7}{12} + \frac{1 - 2\theta_{\mathrm{fin}}}{12r}.$$
   *By exact bivariate polynomial identities in $\mathbb{Z}[r, \theta_{\mathrm{fin}}]$:*
   $$\tilde{v}_1(r, \theta_{\mathrm{fin}}) - \tilde{v}_2(r, \theta_{\mathrm{fin}}) \;=\; \frac{2(r - 1)(r - 2) + 8(r - 1)\theta_{\mathrm{fin}}}{12r(10r - 4)} \;\ge\; 0, \qquad \tilde{v}_2(2, \theta_{\mathrm{fin}}) - \tilde{v}_2(r, \theta_{\mathrm{fin}}) \;=\; \frac{(r - 2)(1 - 2\theta_{\mathrm{fin}})}{24r} \;\ge\; 0.$$
   *Hence $\min(\tilde{v}_1, \tilde{v}_2) = \tilde{v}_2(r, \theta_{\mathrm{fin}})$, which is strictly decreasing in $r \ge 2$ for ALL $\theta_{\mathrm{fin}} \in [0, \frac{7}{32}]$ (including $\theta_{\mathrm{fin}} = 0$), attaining its **unique** maximum on $r \in \mathbb{Z}_{\ge 2}$ at $r = 2$: $\tilde{v}_2(2, \theta_{\mathrm{fin}}) = \frac{15 - 2\theta_{\mathrm{fin}}}{24}$.*

4. **Exact Finite-Place Gap Closure:** *At $\theta_{\mathrm{fin}} = \frac{7}{32}$ (Kim–Sarnak), $\vartheta_{\mathrm{Gold}}(\frac{7}{32}) = \frac{233}{384}$. At $\theta_{\mathrm{fin}} = 0$ (finite-place Ramanujan–Petersson alone, without Selberg's eigenvalue conjecture), $\vartheta_{\mathrm{Gold}}(0) = \frac{5}{8}$ identically — closing the entire $\frac{7}{384}$ gap between Binary Goldbach and fixed-shift Twin Primes.* $\square$

---

## 4. Theorem 4 (Exact Rational Farkas LP Duality Bracket for the Tied 11-Coordinate Wu/Chen Family & Uniform Benchmarks)

### 4.1 Theorem 4A: Tied 11-Coordinate Wu/Chen LP Supremum for Interval-Resolved Semiprime-ONLY Type II

Consider the **tied 11-coordinate non-negative Wu/Chen weight family** $c = (c_1, c_2, c_3, c_{45}, c_6, c_7, c_9, c_{12}, c_{13}, c_{14}, c_{15}) \in \mathbb{R}_{\ge 0}^{11}$ (tying $c_4 = c_5 = c_{16} =: c_{45}$ and using a single coefficient $c_9$ for $S_{9,10}'$) with prime normalization $W_c(p) = c_1 + c_2 > 0$ and combinatorial non-positivity constraints
$$
A c \;\le\; 0 \qquad (\text{i.e. } W_c(n) \le 0 \text{ on every feasible squarefree } r \ge 3 \text{ signature}).
$$
For any such weight $c$, the certified sieve lower bound on $\liminf \sum W_c(n) / \Pi(X)$ is $b \cdot c$, while the exact Hardy–Littlewood semiprime mass of $W_c$ — determined by the **interval-resolved** Hardy–Littlewood semiprime asymptotics on the five elementary intervals $[k_1, k_2), [k_2, \frac{1}{4}), [\frac{1}{4}, t_c), [t_c, \frac{1}{3}), [\frac{1}{3}, \frac{1}{2}]$ (a single unweighted total $P_2$ does not suffice!) — is
$$
H_{\mathrm{exact}}(c) \;=\; c_1 H_2([k_1, \tfrac{1}{2}]) + c_2 H_2([k_2, \tfrac{1}{2}]) - c_6 H_2([k_1, \tfrac{1}{4}]) - c_7 H_2([\tfrac{1}{4}, t_c]) - c_9 H_2([t_c, \tfrac{1}{3}]),
$$
where $H_2([a, b]) := \int_a^b \frac{dt}{t(1-t)} = \log\!\left(\frac{b(1-a)}{a(1-b)}\right)$. The interval-resolved Semiprime-ONLY Type II parity-breaking criterion is
$$
b \cdot c \;>\; H_{\mathrm{exact}}(c)
$$
(which for weights with $H_{\mathrm{exact}}(c) > 0$ is equivalent to $(b \cdot c)/H_{\mathrm{exact}}(c) > 1$).

Let $[h_I^{\mathrm{lo}}, h_I^{\mathrm{hi}}]$ be the exact-$\mathbb{Q}$ brackets on the five semiprime integration intervals $H_2([k_1, \frac{1}{2}])$, $H_2([k_2, \frac{1}{2}])$, $H_2([k_1, \frac{1}{4}])$, $H_2([\frac{1}{4}, t_c])$, $H_2([t_c, \frac{1}{3}])$ from `log_rat_bounds`, and define
$$
h^{\mathrm{cons}} := \bigl(h_1^{\mathrm{lo}},\, h_2^{\mathrm{lo}},\, 0,\, 0,\, -h_6^{\mathrm{hi}},\, -h_7^{\mathrm{hi}},\, -h_9^{\mathrm{hi}},\, 0,\, 0,\, 0,\, 0\bigr), \qquad
h^{\mathrm{up}} := \bigl(h_1^{\mathrm{hi}},\, h_2^{\mathrm{hi}},\, 0,\, 0,\, -h_6^{\mathrm{lo}},\, -h_7^{\mathrm{lo}},\, -h_9^{\mathrm{lo}},\, 0,\, 0,\, 0,\, 0\bigr).
$$
Then for **every** $c \in \mathbb{R}_{\ge 0}^{11}$, $h^{\mathrm{cons}} \cdot c \le H_{\mathrm{exact}}(c) \le h^{\mathrm{up}} \cdot c$ unconditionally.

**Lemma 4.1 (Exact-$\mathbb{Q}$ Homogeneous Farkas Supremum Bracket).**
*Let $c^* := (\frac{3}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{2}, \frac{1}{2}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{2}, \frac{1}{4})$ be Wu/Chen's weight vector, with $\beta_{\mathrm{lo}} := \frac{b \cdot c^*}{h^{\mathrm{up}} \cdot c^*}$ and $\beta_{\mathrm{hi}} := \frac{b \cdot c^*}{h^{\mathrm{cons}} \cdot c^*} > 0$. If there exists $y \in \mathbb{Q}_{\ge 0}^{|A|}$ such that $A^T y \ge b - \beta_{\mathrm{hi}} h^{\mathrm{cons}}$ componentwise in $\mathbb{Q}^{11}$, then for EVERY feasible $c \ge 0$ with $A c \le 0$ and $H_{\mathrm{exact}}(c) > 0$:*
$$
b \cdot c - \beta_{\mathrm{hi}}\,H_{\mathrm{exact}}(c) \;\le\; (b - \beta_{\mathrm{hi}} h^{\mathrm{cons}}) \cdot c \;\le\; (A^T y) \cdot c \;=\; y^T (A c) \;\le\; 0 \implies \frac{b \cdot c}{H_{\mathrm{exact}}(c)} \;\le\; \beta_{\mathrm{hi}},
$$
*and since $c^*$ achieves $\frac{b \cdot c^*}{H_{\mathrm{exact}}(c^*)} \ge \beta_{\mathrm{lo}}$, the exact transcendental supremum $\beta_* := \sup\{ (b \cdot c)/H_{\mathrm{exact}}(c) : c \ge 0,\; A c \le 0,\; H_{\mathrm{exact}}(c) > 0 \}$ lies unconditionally inside $[\beta_{\mathrm{lo}}, \beta_{\mathrm{hi}}]$ (with exact zero duality gap attained by $c^*$ on the conservative rationalized objective $(b, h^{\mathrm{cons}})$).* $\square$

**Theorem 4A (Certified Tied-11 LP Supremum Brackets for Semiprime-ONLY Type II).**
*In `certify_parity_breaking_thresholds_exact_Q.py`, exact-$\mathbb{Q}$ Phase-I Simplex over the tight $r \ge 3$ signatures constructs explicit 10-sparse rational Farkas dual vectors $y \in \mathbb{Q}_{\ge 0}^{|A|}$ satisfying $A^T y = b - \beta_{\mathrm{hi}} h^{\mathrm{cons}}$ with exact zero residual across all 11 coordinates, certifying:*
- **Twin Primes (Pascadi $\frac{5}{8}$ + Fouvry–Grupp):** $H_{\mathrm{exact}}(c^*) \in [1.429367, 1.429368]$, tied-11 LP supremum $\beta_* \in [0.890476848, 0.890476849]$ (gap to $1.0$ in $[0.109523151, 0.109523152]$, 10 active Farkas dual signatures: $(0,4,4)$, $(0,2,4)$, $(0,0,4)$, $(0,0,1,4)$, $(0,0,2,4)$, $(0,0,0,0,4)$, $(1,1,4)$, $(1,3,4)$, $(1,4,4)$, $(3,3,4)$);
- **Twin Primes (100% Pure Pascadi $\frac{5}{8}$):** $H_{\mathrm{exact}}(c^*) \in [1.429367, 1.429368]$, tied-11 LP supremum $\beta_* \in [0.830455953, 0.830455954]$ (gap to $1.0$ in $[0.169544046, 0.169544047]$, 10 active Farkas dual signatures: $(0,4,4)$, $(0,2,4)$, $(0,0,1,4)$, $(0,0,2,4)$, $(0,0,1,1,4)$, $(0,0,0,0,4)$, $(1,1,4)$, $(1,3,4)$, $(1,4,4)$, $(3,3,4)$);
- **Binary Goldbach ($\frac{233}{384}$):** $H_{\mathrm{exact}}(c^*) \in [1.466440, 1.466441]$, tied-11 LP supremum $\beta_* \in [0.714949776, 0.714949777]$ (gap to $1.0$ in $[0.285050223, 0.285050224]$, 10 active Farkas dual signatures: $(0,4,4)$, $(0,1,4)$, $(0,0,1,4)$, $(0,0,2,4)$, $(0,0,1,1,4)$, $(0,0,0,0,4)$, $(1,1,4)$, $(1,3,4)$, $(1,4,4)$, $(3,3,4)$).

### 4.2 Theorem 4B: Uniform-Level 0-Step Linear-Sieve Benchmark Separations

For a uniform doubly well-factorable level $\vartheta \in (\frac{1}{2}, 1)$ and sifting cutoff $z$ with $s = \frac{\vartheta}{z} \in [2, 4]$, the 0-step linear-sieve lower bound is $L_{\mathrm{lin}}(\vartheta, z) := \frac{f(\vartheta/z)}{z e^\gamma} = \frac{2 \log(\vartheta/z - 1)}{\vartheta}$. In pure exact $\mathbb{Q}$, `verify_uniform_benchmarks_exact_Q` certifies:
1. **Uniform 0-step BV benchmark ($\vartheta = \frac{1}{2}$) at $z = \frac{1}{5}$:** $L_{\mathrm{lin}}(\frac{1}{2}, \frac{1}{5}) = 4\log\frac{3}{2} \le 1.621861 < 1.791435 \le H_2(\frac{1}{5}) + H_3(\frac{1}{5})$ (strictly fails this uniform 0-step benchmark).
2. **Uniform 0-step Composite Type II at $z = \frac{1}{4}$ ($\Omega \in \{2, 3\}$ only):** $H_2(\frac{1}{4}) + H_3(\frac{1}{4}) \in [1.245797, 1.245869]$, while $L_{\mathrm{lin}}(\frac{6172}{10000}, \frac{1}{4}) \le 1.245774$ and $L_{\mathrm{lin}}(\frac{6173}{10000}, \frac{1}{4}) \ge 1.246454$, locking the crossing threshold inside $(\frac{6172}{10000}, \frac{6173}{10000})$ — lying strictly between Binary Goldbach's $\frac{233}{384} \approx 0.60677$ and Twin Primes' $\frac{5}{8} = 0.625$.
3. **Uniform 0-step Semiprime-ONLY Type II at $z = \frac{1}{3}$ ($\Omega = 2$ only):** $L_{\mathrm{lin}}(\frac{7683}{10000}, \frac{1}{3}) \le 0.692767 < \log 2 < 0.693275 \le L_{\mathrm{lin}}(\frac{7684}{10000}, \frac{1}{3})$, locking the unweighted crossing threshold inside $(\frac{7683}{10000}, \frac{7684}{10000})$ — showing quantitatively how substantially the tied-11 Wu/Chen weighted sieve (already at $\approx 89.05\%$ at $\vartheta = \frac{5}{8}$) outperforms unweighted 0-step sifting at $z = \frac{1}{3}$.

---

## 5. Exact-$\mathbb{Q}$ Verification Log Summary

Executed cleanly under `python -B -W error -O` (`certify_parity_breaking_thresholds_exact_Q.py`, default `scale=2`, SHA-256 `1C852227CE7E26BD1A3ADF4096D1FB4EFF4EFBC20B5610F6C3EE4C963BCB13CB`, AST purity `0/0/0/0`, stdlib-only, elapsed `56.96s`; C1 tail regression on `[199295,200000] x [198590,199295] x [193793,198590]` verified `> 0.12464`):

| Theorem | Quantity Certified | Engine / Regime | Exact-$\mathbb{Q}$ Certified Bound |
| :--- | :--- | :--- | :--- |
| **Thm 1** | Best sampled one-sided Liouville $\lambda_*(\alpha)$ ($\Omega \le 3$) | Twin Primes (Pure Pascadi $\frac{5}{8}$, $\alpha = 0.2733$) | $\lambda_* \ge +0.273771$ ($e_* \ge 0.636885$) |
| **Thm 1** | Continuous positivity $\lambda_*(\alpha) > 0$ ($\forall\alpha$) | Twin Primes ($\alpha \in [0.250001, 0.285715]$, 12 subintervals) | $\min(L_S(b) - 2 U_3(a)) \ge 0.056406 > 0$ |
| **Thm 1** | Best sampled one-sided Liouville $\lambda_*(\alpha)$ ($\Omega \le 3$) | Binary Goldbach ($\frac{233}{384}$, $\alpha = 0.2535$) | $\lambda_* \ge +0.063239$ ($e_* \ge 0.531619$) |
| **Thm 1** | Continuous positivity $\lambda_*(\alpha) > 0$ ($\forall\alpha$) | Binary Goldbach ($\alpha \in [0.250001, 0.260000]$, 11 subintervals) | $\min(L_S(b) - 2 U_3(a)) \ge 0.019659 > 0$ |
| **Thm 2** | Zero-$P_3$ Chen-weighted lower bounds $c_{\mathrm{Chen}}$ | Twin (Pure / Pascadi+FG) & Goldbach ($\frac{233}{384}$) | $c_{\mathrm{Pure}} \ge 1.187026$, $c_{\mathrm{FG}} \ge 1.272818$, $c_{C(N)} \ge 2.096862$ |
| **Thm 3A** | Certified narrow-window Type II test point ($\Omega \le 4$) | Twin Primes (Pure Pascadi $\frac{5}{8}$, $z = 0.2455$) | $L_S \ge 1.289638 > 1.287553 \ge H_{\mathrm{comp}}$ ($H_4 \le 0.0000106$) |
| **Thm 3A** | Certified narrow-window Type II test point ($\Omega \le 4$) | Binary Goldbach ($\frac{233}{384}$, $z = 0.2375$) | $L_S \ge 1.366240 > 1.364775 \ge H_{\mathrm{comp}}$ ($H_4 \le 0.0002277$) |
| **Thm 3B** | Goldbach spectral-gap moment optimality | Verbatim `#1` at $|a| = x$, independent of $\theta_{\mathrm{arch}}$ | Symbolic $\mathbb{Z}[t,\theta], \mathbb{Z}[r,\theta]$: $\frac{15 - 2\theta_{\mathrm{fin}}}{24}$ ($\frac{233}{384} \to \frac{5}{8}$ at $\theta_{\mathrm{fin}} = 0$) |
| **Thm 4A** | Tied-11 Wu/Chen LP supremum bracket (Farkas) | Twin (FG / Pure) & Goldbach ($\frac{233}{384}$) | $[0.890476848, 0.890476849]$, $[0.830455953, 0.830455954]$, $[0.714949776, 0.714949777]$ |
| **Thm 4B** | Uniform 0-step linear-sieve benchmarks | BV ($z = \frac{1}{5}$), $z = \frac{1}{4}$ ($\Omega \le 3$), $z = \frac{1}{3}$ ($\Omega = 2$) | BV 0-step fails ($1.6219 < 1.7914$); $(0.6172, 0.6173)$; $(0.7683, 0.7684)$ |
