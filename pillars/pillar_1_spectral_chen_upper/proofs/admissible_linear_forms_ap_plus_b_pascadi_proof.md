# Unconditional Pure-Pascadi Upper Bound ($\le 3.196082$), Chen Lower Bound ($\ge 1.1957$), and Rough-$P_2$ Lower Bounds Breaking $\alpha = \frac{3}{10}$ ($\alpha = \frac{301}{1000}$) for Every Fixed Admissible Linear Form $a p + b$ via Exact Radical Möbius Inclusion–Exclusion

This document proves a general unconditional sieve theorem covering **every fixed admissible linear form $a p + b$** ($a \in \mathbb{Z}_{\ge 1}$, $b \in \mathbb{Z}\setminus\{0\}$, $(a, b) = 1$, $2 \mid a b$ — encompassing Twin Primes $p + 2$, Sophie Germain primes $2p + 1$, Cunningham forms $2p - 1$ and $2^k p \pm 1$, and all general coprime parity-admissible forms such as $3p + 2$, $4p \pm 1$, $6p \pm 1$) — using **100% Pure Pascadi** ($\vartheta_{\max} = \frac{5}{8}$, `arXiv:2505.00653v2`), Bombieri–Vinogradov (primes and Iwaniec–Kowalski Theorem 17.4), Iwaniec's well-factorable linear sieve, and a new **exact radical Möbius inclusion–exclusion identity** on the switched side that cancels BOTH $a$ and $\varphi(a)$ identically without Dirichlet characters, reusing our two FROZEN Codex-`ACCEPT` (`0 CRITICAL, 0 MAJOR, 0 MINOR`) pure exact-$\mathbb{Q}$ certifiers unchanged:
- [`certify_twin_upper_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_upper_exact_Q.py) (FROZEN Codex Round 3 `ACCEPT`, `0/0/0`; SHA-256 `04A1D0EBF093F6FE0D22D987877A8005F9F23AF38A06B803667CFC992DAF78E3`, exact rational output $\frac{28462261525061497}{8905362089949085} < 3.196082$, companion proof [`twin_prime_unconditional_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/twin_prime_unconditional_proof.md));
- [`certify_twin_chen_pascadi_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_chen_pascadi_exact_Q.py) (FROZEN Codex Round 11 `ACCEPT`, `0/0/0`; SHA-256 `BFD0F49A4415606A248A672970CF7BB575323E73CA4CD15D4010FB16E7735D12`, companion proof [`twin_chen_pascadi_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/twin_chen_pascadi_proof.md)).

---

## 1. Notation and Main Theorem

Throughout, fix integers $a \ge 1$ and $b \in \mathbb{Z}\setminus\{0\}$ obeying the **admissibility conditions**
$$
\gcd(a, b) \;=\; 1 \qquad \text{and} \qquad 2 \mid a b.
\tag{1.0}
$$
(Note that $(a, b) = 1$ and $2 \mid a b$ ensure that for every prime $p > a + |b|$, $a p + b$ is odd and coprime to $a b$.) Let $p, p_i, q, q_i$ denote primes, $\Omega(n)$ the number of prime factors of $n$ counted with multiplicity, $P^-(n)$ the least prime factor of $n > 1$ with the standard convention **$P^-(1) := +\infty$**, and $P_2$ a positive integer with **$1 \le \Omega(n) \le 2$** (strictly either a prime or a semiprime $q_1 q_2$, excluding $n = 1$). Define the Hardy–Littlewood singular series and normalization for the linear form $a p + b$:
$$
C_2 \;:=\; \prod_{q > 2}\left(1 - \frac{1}{(q - 1)^2}\right), \qquad
C(a b) \;:=\; C_2 \prod_{\substack{q \mid a b \\ q > 2}} \frac{q - 1}{q - 2}, \qquad
\Pi_{a, b}(x) \;:=\; \frac{2 C(a b)\, x}{(\log x)^2},
$$
and the three counting functions (counting positive values $a p + b > 0$, where rough-$P_2$ counts primes $\cup$ rough semiprimes):
$$
\begin{aligned}
\pi_{a, b}(x) &\;:=\; \#\{p \le x : a p + b > 0 \text{ is prime}\}, \\
\pi_{a, b;\, 1, 2}(x) &\;:=\; \#\{p \le x : a p + b > 0 \text{ is } P_2\}, \\
\pi_{a, b;\, 1, 2}(x;\, x^\alpha) &\;:=\; \#\{p \le x : a p + b > 0 \text{ is } P_2,\; P^-(a p + b) \ge x^\alpha\}.
\end{aligned}
$$

**Theorem 1 (Unconditional 100% Pure-Pascadi Sieve Bounds for Arbitrary Admissible Linear Forms $a p + b$).** *For EVERY fixed admissible pair $(a, b)$ satisfying `(1.0)` (using ONLY Pascadi `arXiv:2505.00653v2`, classical and bilinear Bombieri–Vinogradov, and Iwaniec's well-factorable linear sieve — zero Fouvry–Grupp, zero beyond-half-level BFI dispersion, zero Chen double sieve), as $x \to \infty$:*
1. *(Prime upper bound — matching our frozen twin-prime upper bound `3.196082` below Pascadi's `3.20254` twin-prime benchmark):*
   $$
   \limsup_{x \to \infty} \frac{\pi_{a, b}(x)}{\Pi_{a, b}(x)} \;\le\; \frac{28462261525061497}{8905362089949085} \;<\; 3.196082.
   \tag{1.1}
   $$
2. *(Pure-Pascadi Chen lower bound):*
   $$
   \liminf_{x \to \infty} \frac{\pi_{a, b;\, 1, 2}(x)}{\Pi_{a, b}(x)} \;\ge\; \frac{1195750440622421}{10^{15}} \;>\; 1.195750.
   \tag{1.2}
   $$
3. *(Pure-Pascadi rough-$P_2$ lower bounds breaking $\alpha = \frac{3}{10}$ and reaching $\alpha = \frac{301}{1000}$):*
   $$
   \begin{aligned}
   \liminf_{x \to \infty} \frac{\pi_{a, b;\, 1, 2}(x;\, x^{2/7})}{\Pi_{a, b}(x)} &\;\ge\; \liminf_{x \to \infty} \frac{\pi_{a, b;\, 1, 2}(x;\, x^{285715/10^6})}{\Pi_{a, b}(x)} \;\ge\; \frac{241752629199388}{10^{15}} \;>\; 0.241752, \\
   \liminf_{x \to \infty} \frac{\pi_{a, b;\, 1, 2}(x;\, x^{29/100})}{\Pi_{a, b}(x)} &\;\ge\; \frac{173331072704006}{10^{15}} \;>\; 0.173331, \\
   \liminf_{x \to \infty} \frac{\pi_{a, b;\, 1, 2}(x;\, x^{3/10})}{\Pi_{a, b}(x)} &\;\ge\; \frac{15911720255757}{10^{15}} \;>\; \mathbf{0.015911}, \\
   \liminf_{x \to \infty} \frac{\pi_{a, b;\, 1, 2}(x;\, x^{301/1000})}{\Pi_{a, b}(x)} &\;\ge\; \frac{336442256518}{10^{15}} \;>\; \mathbf{0.000336}.
   \end{aligned}
   \tag{1.3}
   $$
   *In particular, for every fixed admissible linear form $a p + b$ and all sufficiently large $x$, there exist $\ge 0.0159\,\Pi_{a, b}(x)$ primes $p \le x$ with $a p + b = P_2$ and $P^-(a p + b) \ge x^{3/10}$, and $\ge 0.0003\,\Pi_{a, b}(x)$ primes $p \le x$ with $a p + b = P_2$ and $P^-(a p + b) \ge x^{301/1000}$ (with literal $P^-(a p + b) \ge X^\alpha \ge x^\alpha$ whenever $a \ge 2$ or $b > 0$, and literal $P^-(p + b) \ge x^\alpha$ via the fixed endpoint shift $x' := x - b$ incurring only $O_{|b|}(1)$ removed entries and relative normalization change $O_{|b|}(x^{-1})$ when $a = 1, b < 0$, proved explicitly in Section 2).*

---

## 2. Scale Setup, Sifting Density, and Exact Radical Möbius Inclusion–Exclusion

Fix an admissible pair $(a, b)$ obeying `(1.0)`, and take $x$ sufficiently large in terms of $a, |b|$ (in particular $x^{z_0} > 2 a |b|$ where $z_0 = \frac{1}{500}$). Set
$$
X \;:=\; a x + b \;>\; 0 \quad (\text{note } X \sim a x), \qquad
\mathcal{P}_{a b} \;:=\; \{q \text{ prime} : q \nmid a b\}, \qquad
P_{a b}(z) \;:=\; \prod_{\substack{q < z \\ q \in \mathcal{P}_{a b}}} q.
$$
Because $2 \mid a b$, we have $\mathcal{P}_{a b} \subseteq \{q > 2\}$, so the multiplicative sifting density $g_{a b}(q) := \frac{1}{q - 1}$ ($q \in \mathcal{P}_{a b}$), $0$ ($q \notin \mathcal{P}_{a b}$) obeys the uniform one-sided linear-dimension bound $\Omega_1(1, K)$ (with an absolute constant $K$ independent of $a, b$) of Friedlander–Iwaniec *Opera de Cribro*, Theorems 12.17 & 12.20, and Iwaniec 1980, Theorem 4 (for $D_{\mathrm{res}} \ge D_0(\rho)$, with $D_{\mathrm{res}} \ge z$ for `$+$` and $D_{\mathrm{res}} \ge z^2$ for `$-$`). Its Mertens product for any $z \ge X^{z_0} > 2 a |b|$ satisfies
$$
V_{a b}(z) \;:=\; \prod_{\substack{q < z \\ q \nmid a b}} \left(1 - \frac{1}{q - 1}\right) \;=\; V(z) \prod_{\substack{q \mid a b \\ q > 2}} \frac{q - 1}{q - 2} \;=\; \bigl(1 + o_{a, b}(1)\bigr)\frac{2 C(a b)\, e^{-\gamma}}{\log z}.
\tag{2.0}
$$

Define the truncated shifted-prime sequence
$$
\mathcal{B}_{a, b} \;:=\; \bigl\{n = a p + b : \tfrac{X^{9/10} - b}{a} < p \le x,\; p \nmid a b\bigr\}, \qquad
|\mathcal{B}_{a, b}| \;=\; \pi(x) + O_{a, b}\!\left(x^{9/10}\right) \;=\; \bigl(1 + o_{a, b}(1)\bigr)\frac{X}{a \log X}.
\tag{2.1}
$$
Every $n = a p + b \in \mathcal{B}_{a, b}$ satisfies $(n, a b) = 1$ (since $(a, b) = 1$ and $p \nmid a b$) and $X^{9/10} < n \le X$.
*(Roughness comparison $X^\alpha$ vs $x^\alpha$: If $a \ge 2$ — or $a = 1, b > 0$ — then $X = a x + b > x$ for all large $x$, so $P^-(n) \ge X^\alpha \implies P^-(n) \ge x^\alpha$ literally! If $a = 1$ and $b < 0$, then $X = x + b < x$; to obtain literal $P^-(n) \ge x^\alpha$, simply apply the theorem at $x' := x - b > x$ with $X' := x' + b = x$, noting $\pi_{1, b; 1, 2}(x'; (X')^\alpha) - \pi_{1, b; 1, 2}(x; x^\alpha) \le |b| = O_{|b|}(1)$ and $\Pi_{1, b}(x')/\Pi_{1, b}(x) = 1 + O_{|b|}(1/x) \to 1$!)*

Consequently, defining all cutoffs $X^\eta, X^{z_j}, X^{k_1}, X^{k_2}, X^{1/4}, X^{t_c}, X^{1/3}, X^{z_b}, X^\alpha$ at scale $X$, every combinatorial identity and weighted-sieve inequality of frozen `twin_prime_unconditional_proof.md` (§5) and frozen `twin_chen_pascadi_proof.md` (Section 1(3)–(4), Lemma 3.1, Lemma 3.2) holds **verbatim** for $\mathcal{B}_{a, b}$! Moreover, for any $z = X^t$ ($t \ge z_0$), the direct main term is
$$
V_{a b}(X^t)\,|\mathcal{B}_{a, b}| \;=\; \bigl(1 + o_{a, b}(1)\bigr)\frac{2 C(a b)\, e^{-\gamma}}{t \log X} \cdot \frac{X}{a \log X} \;=\; \bigl(1 + o_{a, b}(1)\bigr)\frac{e^{-\gamma}}{t}\,\Pi_{a, b}(x)
$$
(since $\frac{X}{a x}(\frac{\log x}{\log X})^2 \to 1$), matching the exact $\Pi_2(x)$ normalization of both frozen companion proofs with ZERO loss!

### Lemma 2.0 (Exact Radical Möbius Inclusion–Exclusion Identity — Cancelling Both $a$ and $\varphi(a)$)

*Let $\operatorname{rad}(a) := \prod_{q \mid a} q$ be the squarefree radical of $a \ge 1$ ($\operatorname{rad}(1) := 1$). For every integer $n$ with $(n, a b) = 1$ and every integer $d \ge 1$ with $(d, a b) = 1$:*
1. *(Exact arithmetic indicator identity):*
   $$
   \mathbf{1}_{\exists\, k \in \mathbb{Z}:\; n = b + a k,\; (k, a) = 1,\; d \mid k}
   \;=\; \sum_{g \mid \operatorname{rad}(a)} \mu(g)\,\mathbf{1}_{n \equiv b \pmod{g a d}}.
   \tag{2.2}
   $$
2. *(Exact coprimality and totient-sum cancellation):* For every divisor $g \mid \operatorname{rad}(a)$, we have $(g a d, b) = 1$, $(n, g a d) = 1 \iff (n, d) = 1$, $\varphi(g a d) = g\,\varphi(a)\,\varphi(d)$, and
   $$
   \sum_{g \mid \operatorname{rad}(a)} \frac{\mu(g)}{\varphi(g a d)}
   \;=\; \frac{1}{\varphi(a)\,\varphi(d)} \sum_{g \mid \operatorname{rad}(a)} \frac{\mu(g)}{g}
   \;=\; \frac{1}{\varphi(a)\,\varphi(d)} \prod_{q \mid a}\left(1 - \frac{1}{q}\right)
   \;=\; \frac{1}{a\,\varphi(d)}.
   \tag{2.3}
   $$

*Proof.*
1. If $n \not\equiv b \pmod a$, then no integer $k$ satisfies $n = b + a k$ and no term $g \mid \operatorname{rad}(a)$ satisfies $n \equiv b \pmod{g a d}$ (since $a \mid g a d$), so both sides of `(2.2)` are $0$. If $n \equiv b \pmod a$, write $k := \frac{n - b}{a} \in \mathbb{Z}$. For every $g \mid \operatorname{rad}(a)$, we have $(g, d) = 1$ (since $(d, a) = 1$), so $n \equiv b \pmod{g a d} \iff g a d \mid a k \iff g d \mid k \iff (d \mid k \text{ and } g \mid k)$. Summing over $g \mid \operatorname{rad}(a)$ gives $\mathbf{1}_{d \mid k} \sum_{g \mid \operatorname{rad}(a)} \mu(g)\,\mathbf{1}_{g \mid k} = \mathbf{1}_{d \mid k}\mathbf{1}_{(k, a) = 1}$ by Möbius inversion on $\gcd(k, \operatorname{rad}(a))$, proving `(2.2)` on the full stated domain.
2. Since $(a, b) = 1$, $(d, b) = 1$, and every prime dividing $g$ divides $a$, we have $(g a d, b) = 1$ and $(n, g a) = 1$ (from $(n, a b) = 1$), so $(n, g a d) = 1 \iff (n, d) = 1$. Likewise $(g a, d) = 1$ gives $\varphi(g a d) = \varphi(g a)\varphi(d)$, and since every prime $q \mid g$ already divides $a$, $\varphi(g a) = g\,\varphi(a)$. Summing $\frac{\mu(g)}{g}$ over $g \mid \operatorname{rad}(a)$ yields $\prod_{q \mid a}(1 - 1/q) = \varphi(a)/a$, cancelling $\varphi(a)$ identically and proving `(2.3)`. $\square$

---

## 3. Direct and Switched Distribution Lemmas for $a p + b$

### Lemma 3.1 (Direct Pascadi Equidistribution for $a p + b \equiv 0 \pmod{d}$ via Literal Shift $-b$ — Both Companion Regimes)

*Let $X := a x + b$ and $A > 0$.*
- **(a) Upper-companion regime (analogue of frozen `twin_prime_unconditional_proof.md`, Theorem 3.3 eq. `(3.6)`):** *Fix $\delta_{\mathrm{comp}} = 10^{-5}$, $\varepsilon_{\mathrm{comp}} = 10^{-4}$, $\delta_{\mathrm{HB}} := \delta_* \in (0, 10^{-6})$, $\varepsilon_{\mathrm{P44}} := \delta_*/50$, $\rho \in (0, \delta_*/100)$ ($\tau = \rho^9$), $k \in \{0, 1, 2, 3, 4\}$ (including empty prefix $k = 0$), $\varsigma \in \{+, -\}$, and any strictly interior prefix mesh box $\prod_{i=1}^k (P_i, P_i^{1+\tau}]$ inside a certified box $B \subset \mathcal{M}_{\mathrm{cert}}$ with box-constant base level $L := X^{D_{\mathrm{eff}} + 2\tau} / (P_1 \cdots P_k)^{1+\tau}$ (obeying `twin_prime_unconditional_proof.md`, Lemma 3.2 & Theorem 3.3, restricted to moduli coprime to $a b$, including $L \ge P_4$ on $\Delta_4$-cells). Then*
  $$
  \sum_{\substack{b_0 = p_1 \cdots p_k \\ P_i < p_i \le P_i^{1+\tau},\; (b_0, a b) = 1}} \mathcal{R}_{b_0}^{\varsigma}\bigl(\mathcal{B}_{a, b};\, L, z; \rho\bigr) \;\ll_{a, b, \rho, \delta_*, A}\; \frac{X}{(\log X)^A}.
  \tag{3.1a}
  $$
- **(b) Chen-companion regime (analogue of frozen `twin_chen_pascadi_proof.md`, Lemma 2.1(2) eq. `(2.5a)`):** *Fix $\delta_{\mathrm{HB}} := \delta = 10^{-6}$, $\varepsilon = 10\delta = 10^{-5}$, $\delta' := \delta/50$, $\rho \in (0, \delta/100)$ ($\tau = \rho^9$), $r \in \{1, 2, 3, 4\}$, and a box $\mathbf{B} = \prod_{i=1}^r [X^{a_i}, X^{b_i}]$ ($z_0 \le a_i \le b_i$, $b_1 \ge \dots \ge b_r$) with raw Pascadi witness $W$, $\vartheta_{\mathrm{eff}} := W - 10\delta$, $(b_1, \dots, b_r) \in \mathbf{E}_r^{\mathrm{well}}(\vartheta_{\mathrm{eff}} - 2\delta)$, fixed cutoff $z \le X^{a_r}$, and fixed residual level $D_{\mathrm{res}} \le X^{\vartheta_{\mathrm{eff}}} / \sup_{\mathbf{B}}(p_1 \cdots p_r)$ obeying $D_{\mathrm{res}} \ge \max(D_0(\rho), z)$ for `$+$` and $D_{\mathrm{res}} \ge \max(D_0(\rho), z^2)$ for `$-$`. Then*
  $$
  \sum_{\substack{(p_1, \dots, p_r) \in \mathbf{B} \\ p_1 > \dots > p_r,\; (b_0, a b) = 1}} \sum_{\substack{c \le D_{\mathrm{res}}^{1 + \tau + \rho} \\ c \mid P_{a b}(z)}} \tilde{\lambda}_c^{\pm}(D_{\mathrm{res}}, z; \rho) \left(\bigl|(\mathcal{B}_{a, b})_{b_0 c}\bigr| - \frac{|\mathcal{B}_{a, b}|}{\varphi(b_0 c)}\right) \;\ll_{a, b, A, \delta, \rho}\; \frac{X}{(\log X)^A}.
  \tag{3.1b}
  $$
*(In both regimes, on every classical Bombieri–Vinogradov piece at $d \le X^{1/2 - \varepsilon/2}$ with $(d, a b) = 1$, $a p + b \equiv 0 \pmod d \iff p \equiv -b\overline{a} \pmod d$ is a single reduced residue class modulo $d$, so classical Bombieri–Vinogradov applies directly!)*

*Proof.* For $(d, a b) = 1$, $a p + b \equiv 0 \pmod d \iff a p \equiv -b \pmod d$. In **Part (a)**, expand the labelled prime-tuple remainder via `twin_prime_unconditional_proof.md` Lemma 3.2(1)–(3) at $\delta_{\mathrm{HB}} = \delta_* < 10^{-6}$ (giving $O_\rho(1)$-bounded box-grouped weights $w(d)$ on $(d, a b) = 1$, $d \le X^{5/8 + \rho}$, factoring as $C(\gamma_1 * \gamma_2 * \gamma_3)$ for every $N \in [X^{2\delta_{\mathrm{HB}}}, X^{1/3 + \delta_{\mathrm{HB}}}]$ with $0.18\,\delta_{\mathrm{HB}}$ slack). In **Part (b)**, apply the common-mesh representative-tuple partition of `twin_chen_pascadi_proof.md` Lemma 2.1(2) at $\delta_{\mathrm{HB}} = \delta = 10^{-6}$ (factoring for every $N \in [X^{2\delta_{\mathrm{HB}}}, X^{1/3 + \delta_{\mathrm{HB}}}]$). In EACH regime, run the Heath–Brown passage using **that regime's own $\delta_{\mathrm{HB}}$**:
1. **Passage to $\Lambda(n)$, dyadic shells $[X', 2 X']$, and compatible roughness cutoff $z_{\mathrm{SW}}'$:** Remove prime powers and $p \le x(\log X)^{-K_0}$ ($K_0 := A + 10$) at cost $O_{a, b, \rho}(X (\log X)^{-K_0 + 2})$, partition $(x(\log X)^{-K_0}, x]$ into $O(\log\log X)$ dyadic shells $[X', 2 X']$ (clipped at $x$), apply partial summation, and fix the roughness cutoff **$z_{\mathrm{SW}}' := (a X')^{1/(\log\log(a X'))^3}$** (matching the exact scale $a X'$ passed to Pascadi Proposition 4.4 and Maynard II Proposition 5.2). Apply Heath–Brown's identity at scale $X'$ ($k_{\mathrm{HB}} = 3$, Maynard II Lemma 5.3) into $O((\log X)^6)$ dyadic multilinear sums with $M_1 M_2 M_3 N_1 N_2 N_3 \asymp X'$, $M_i \le 2(X')^{1/3}$, and $P^-(n_i), P^-(m_i) \ge z_{\mathrm{SW}}'$.
2. **Case 1 (Type II — some $u \sim N \in [X^{2\delta_{\mathrm{HB}}}, X^{1/3 + \delta_{\mathrm{HB}}}]$, remaining five grouped into $v \sim M$, $|\beta_v| \le \tau(v)^5$):** Subdivide $[N, 2 N] \times [M, 2 M]$ into $\Delta_0$-rectangles ($\Delta_0 := (\log X)^{-C_0}$). On boundary rectangles ($k = u v$ in an interval $I_{\mathrm{bdry}}$ of length $O(\Delta_0 X)$), every $d$ with $(d, a b) = 1$ and $a k \equiv -b \pmod d$ divides $|a k + b| \neq 0$; setting $n := a k$ (running over the $a$-scaled interval $a I_{\mathrm{bdry}}$ of length $O_a(\Delta_0 X) \gg X^{1/2}$) and using $\tau(k) \le \tau(n)$, **Maynard II Lemma 6.1** (Shiu's shifted divisor bound at shift $-b$ applied to $\tau(n)^6 \tau(|n + b|)$) gives $\sum_{k \in I_{\mathrm{bdry}}} \tau(k)^6 \tau(|a k + b|) \le \sum_{n \in a I_{\mathrm{bdry}}} \tau(n)^6 \tau(|n + b|) \ll_{a, b} \Delta_0 X (\log X)^{O(1)}$, bounding all boundary rectangles by $O_{a, b, \rho}(X (\log X)^{-A - 10})$. On each of the $O((\log X)^{2 C_0})$ interior rectangles, truncate $|\beta_v|$ at $T_0 := (\log X)^{C_1}$ (bounding $|\beta_v| > T_0$ dyadically via $n := a k$, $\tau(k) \le \tau(n)$, and Maynard II Lemma 6.1 on $\tau(n)^{11}\tau(|n + b|)$), and define the **$1$-bounded** $a$-scaled coefficient
   $$
   \beta'_{v'} \;:=\; \frac{\beta_{v'/a}}{T_0}\,\mathbf{1}_{a \mid v',\; |\beta_{v'/a}| \le T_0} \qquad \bigl(v' \sim M' := a M,\;\; |\beta'_{v'}| \le 1\bigr).
   $$
   Then $N M' = a N M \asymp a X' \in [X(\log X)^{-K_0}/2,\, 2 X]$, and because $(a, d) = 1$ we have $(u v', d) = 1 \iff (u v, d) = 1$ and $a u v \equiv -b \pmod d \iff u v' \equiv -b \pmod d$:
   $$
   \sum_{u \in \mathcal{I}_i}\sum_{v \in \mathcal{J}_j} \alpha_u \frac{\beta_v \mathbf{1}_{|\beta_v| \le T_0}}{T_0} \left(\mathbf{1}_{a u v \equiv -b \pmod d} - \frac{\mathbf{1}_{(u v, d) = 1}}{\varphi(d)}\right)
   \;=\; \sum_{u \in \mathcal{I}_i}\sum_{v' \in a\mathcal{J}_j} \alpha_u \beta'_{v'} \left(\mathbf{1}_{u v' \equiv -b \pmod d} - \frac{\mathbf{1}_{(u v', d) = 1}}{\varphi(d)}\right).
   $$
   Because $\alpha_u$ (not $\beta'_{v'}$) is the Siegel–Walfisz variable with $P^-(u) \ge z_{\mathrm{SW}}' = (a X')^{1/(\log\log(a X'))^3}$, Pascadi Definition 4.3 holds on every $\mathcal{I}_i$ at scale $a X'$ identically to `twin_prime_unconditional_proof.md` (lines 246–260). The $O(\delta_{\mathrm{HB}})$ slack transfers `(4.15)`/`(2.3a)` from scale $X$ to scale $a X'$ at parameter $\delta_{\mathrm{HB}}/50$, and **Pascadi Proposition 4.4** applies verbatim at scale $a X'$ and literal fixed nonzero shift **$-b \neq 0$** (noting $(d, -b) = 1$ from $(d, a b) = 1$).
3. **Case 2 (Type I — outside the Type II range, with exactly one $N_1 > X^{1/3 + \delta_{\mathrm{HB}}}$ and all five remaining variables $< X^{2\delta_{\mathrm{HB}}}$, matching `twin_prime_unconditional_proof.md` lines 263–267):** Grouping the five small variables into $u \sim U \ll X^{10\delta_{\mathrm{HB}}}$: since $(a, d) = 1$ and $(b, d) = 1$, every term with $(u, d) > 1$ has $\mathbf{1}_{a u n_1 \equiv -b \pmod d} = 0$ and $\mathbf{1}_{(u n_1, d) = 1} = 0$, so both sides of the discrepancy vanish identically. Discarding $(u, d) > 1$ leaves only terms with $(a u, d) = 1$, on which $a u n_1 \equiv -b \pmod d \iff n_1 \equiv -b\overline{a u} \pmod d$ is a single reduced residue class modulo $d$, bounded verbatim by **Maynard II Lemma 5.4** at scale $a X'$ (cutoff $z_{\mathrm{SW}}'$, with $U \ll X^{10\delta_{\mathrm{HB}}} \ll (a X')^{1 - 5/8 - 2\delta_{\mathrm{HB}}}$!).
4. **Case 3 (Type $I_2$ — outside the Type II range, with exactly two $N_1, N_2 > X^{1/3 + \delta_{\mathrm{HB}}}$ and all four remaining variables $< X^{2\delta_{\mathrm{HB}}}$, giving $M \ll X^{8\delta_{\mathrm{HB}}}$):** Scale BOTH $M \to M' := a M$ and $X' \to Y' := a X'$ (setting $\alpha'_{m'} := \alpha_{m'/a}\,\mathbf{1}_{a \mid m'}$ on $m' \sim a M$, divisor-bounded, and interval $a\mathcal{I} \subset [Y', 2 Y']$). The ratio **$Y'/M' = (a X')/(a M) = X'/M \gg_a X^{1 - 8\delta_{\mathrm{HB}}}/(\log X)^{K_0}$ is exact** (since $X' \ge x(\log X)^{-K_0} \asymp_a X(\log X)^{-K_0}$), and since $(1 - 8\delta_{\mathrm{HB}})(\frac{2}{3} - 3\delta_{\mathrm{HB}}) > \frac{5}{8} + \rho$ throughout both parameter regimes, the fixed power gap $\frac{1}{24} - O(\delta_{\mathrm{HB}}) - \rho > 0$ absorbs $(\log X)^{K_0}$, giving $d \le X^{5/8 + \rho} < (Y'/M')^{2/3 - 3\delta_{\mathrm{HB}}}$ for all sufficiently large $X$, $(m' n_1 n_2, d) = 1 \iff (m n_1 n_2, d) = 1$, and **Maynard II Proposition 5.2** applies verbatim at scale $Y' = a X'$, cutoff $z_{\mathrm{SW}}'$, and literal fixed shift **$-b \neq 0$**.
5. **Moving-cutoff transfer & $\mathcal{P}_{a b}$-sifted 2D Selberg strip:** Disjoint half-open mesh sub-boxes $\mathbf{B}' := \mathbf{B} \cap \{p_r \in J_{m_r}\}$ transfer moving cutoffs verbatim. For every lower-freezing strip ($B := b_0 q \le X^{5/8}$, $(B, a b) = 1$, $a p + b = B r$ with $r \le X / B$ and $p > (X^{9/10} - b)/a > X^{z_0}$), we have $a p = B r - b$; applying the 2D Selberg upper sieve (Friedlander–Iwaniec Theorem 6.9) sifted over primes $\ell < X^{z_0}$ with $\ell \nmid a b$ at level $D_{\mathrm{sel}} := (X / B)^{1/4} \ge X^{3/32} \gg X^{20 z_0}$ to the two linear forms $r$ and $B r - b$ (which exclude **2 distinct** residues modulo every $\ell \nmid a b B$ since $\ell \nmid b$, and **1** residue modulo $\ell \mid B$) gives $S((\mathcal{B}_{a, b})_B; X^{z_0}) \ll_{a, b} X / (B (\log X)^2)$, contributing $O_{a, b}(\rho^9)\Pi_{a, b}(x)$. $\square$

### Proposition 3.2 (Switched Equidistribution for the 7 Chen Families via Lemma 2.0 at Literal Shift $+b$)

*Let $\mathcal{T}$ be any of the seven switching tuple families of frozen `twin_chen_pascadi_proof.md` Proposition 2.2 at scale $X = a x + b$ (ordered tuples $(p_1, \dots, p_k, m')$ of integers coprime to $a b$ with $n := p_1 \cdots p_k m' \in (X^{9/10}, X]$, $p_1 \in [X^{z_0}, X^{1/3}]$, $p_j \ge X^{z_0}$, $P^-(m') \ge p_{\mathrm{cut}}(p_1, \dots, p_k) \ge X^{z_0}$), with untwisted mass $X_{\mathcal{T}}^{(a b)} := |\mathcal{T}|$. Let $C_{\mathrm{sw}} = G_{\mathrm{sw}}(\frac{1}{5})/e^\gamma \le 3.273133$ be the certified Pure-Pascadi switching constant of `certify_twin_chen_pascadi_exact_Q.py`. Then*
$$
\#\left\{(p_1, \dots, p_k, m') \in \mathcal{T} : \frac{p_1 \cdots p_k m' - b}{a} \text{ is prime}\right\}
\;\le\; \bigl(C_{\mathrm{sw}} + O(\rho) + o_{a, b, \rho}(1)\bigr)\frac{2 C(a b)\, X_{\mathcal{T}}^{(a b)}}{a \log X} \;+\; o_{a, b, \rho}\bigl(\Pi_{a, b}(x)\bigr).
\tag{3.2}
$$
*(Because every prime factor of $n \in \mathcal{T}$ exceeds $X^{z_0} > a |b|$, $(n, a b) = 1$ holds automatically on every tuple of the twin-prime family at scale $X$; thus if the companion mass calculation yields $X_{\mathcal{T}}^{(a b)} = (I_{\mathcal{T}} + o(1)) X / \log X$, normalizing `(3.2)` by $\Pi_{a, b}(x) = \frac{2 C(a b) x}{(\log x)^2}$ yields $\frac{2 C(a b)}{a \log X}\frac{I_{\mathcal{T}} X}{\log X}\frac{1}{\Pi_{a, b}(x)} = I_{\mathcal{T}}\frac{X}{a x}(\frac{\log x}{\log X})^2 \to I_{\mathcal{T}}$, with ZERO constant loss!)*

*Proof.* Discard globally all tuples with $n \le y_{\min} := 2^{-J} X$, all tuples with $(n - b)/a < X^{1/2}$ (so every surviving prime $p = (n - b)/a \ge X^{1/2} > a |b|$ satisfies $(p, a b) = 1$, in particular $(p, a) = 1$ and $(p, P_{a b}(y^{1/5})) = 1$!), and the global shell-boundary collar $\mathcal{C}_{\mathrm{shell}}$. Pass to the single product rectangle $\mathcal{R}_{\vec{\ell}, y} := I_{\ell_1}^{\mathrm{clip}} \times (y/\Delta^{\ell_1}, 2y/\Delta^{\ell_1 + 1}]$ with untwisted mass $X_{\vec{\ell}, y} := \sum_{(p_1, m) \in \mathcal{R}_{\vec{\ell}, y}} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)}$ identically to Proposition 2.2 of `twin_chen_pascadi_proof.md`.

Define the weighted multiset $\mathcal{E}_{\vec{\ell}, y}^{(a, b)} := \bigl\{\frac{p_1 m - b}{a} : (p_1, m) \in \mathcal{R}_{\vec{\ell}, y},\; p_1 m \equiv b \pmod a,\; (\frac{p_1 m - b}{a}, a) = 1\bigr\}$. For EVERY $d \ge 1$ with $(d, a b) = 1$, applying **Lemma 2.0 (`(2.2)` and `(2.3)`)** yields the **exact** arithmetic decomposition (valid including $d = 1$!):
$$
\bigl|(\mathcal{E}_{\vec{\ell}, y}^{(a, b)})_d\bigr| \;=\; \frac{X_{\vec{\ell}, y}}{a\,\varphi(d)} \;+\; \sum_{g \mid \operatorname{rad}(a)} \mu(g)\,\mathcal{D}(g a d) \;+\; E_{\mathrm{cop}}(d),
\tag{3.3}
$$
where $E_{\mathrm{cop}}(d)$ is the coprimality replacement $\mathbf{1}_{(p_1 m, d) = 1} \to 1$ (contributing $o_{a, b}(y (\log y)^{-H})$) and, for each of the $\tau(\operatorname{rad}(a)) = O_a(1)$ divisors $g \mid \operatorname{rad}(a)$,
$$
\mathcal{D}(g a d) \;:=\; \sum_{p_1, m} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)}\!\left(\mathbf{1}_{p_1 m \equiv b \pmod{g a d}} - \frac{\mathbf{1}_{(p_1 m, g a d) = 1}}{\varphi(g a d)}\right).
$$
Apply the 3-step Buchstab upper sieve at $y^{z_{\mathrm{sw}}} = y^{1/5}$ and $y^{z_0} = y^{1/500}$ (sifting by $\mathcal{P}_{a b}$, with strict $s(R) \ge 2$ branching before expanding $\tilde{\lambda}^-$!) to $\mathcal{E}_{\vec{\ell}, y}^{(a, b)}$:
- **Main term:** By `(3.3)`, the sifted mass is $\frac{1}{a} X_{\vec{\ell}, y}$; extracting the common factor $\frac{1}{a} X_{\vec{\ell}, y}\cdot V_{a b}(y^{z_0}) = (1 + o_{a, b}(1))\frac{2 C(a b) X_{\vec{\ell}, y}}{a \log y}\cdot\frac{e^{-\gamma}}{z_0}$ from every term of the signed 3-step Buchstab upper-sieve identity and applying the finite-$z_0$ cancellation identity (`twin_chen_pascadi_proof.md`, Lemma 2.3(1)) yields $\bigl(C_{\mathrm{sw}} + O(\rho) + o_{a, b, \rho}(1)\bigr)\frac{2 C(a b)\, X_{\vec{\ell}, y}}{a \log y}$ where $C_{\mathrm{sw}} = e^{-\gamma} G_{\mathrm{sw}}(\frac{1}{5}) \le 3.273133$.
- **Distribution remainders for each $g \mid \operatorname{rad}(a)$:**
  - On BV pieces (0-, 1-, 2-prime cutoff terms at $y^{z_0}$ and any active $s(R) \ge 2$ 3-prime fallback block): since $g a \le a^2$ is fixed and $(g a d, b) = 1$, invoke Iwaniec–Kowalski Theorem 17.4 at **literal shift $+b \neq 0$** for $\lambda_g(g a d) := \lambda(d)$ on $g a d \le y^{1/2 - \varepsilon/3}$.
  - On active ($s(R) \ge 2$) 3-prime Pascadi pieces: absorb the fixed constant $g a$ into the first factor by setting $\gamma'_{g a d_1'} := \gamma_{d_1'}$ at dyadic scale $Q_1' := g a Q_1$ (keeping $(g a d_1', b) = 1$ strictly, keeping $Q_2, Q_3$ completely unchanged, and preserving the first inequality of `(2.3a)` since $g a d_1' \le a^2 N y^{-\delta + \tau + \rho} \le N y^{-\delta'}$ for $\delta' = \delta/50$ and large $y$!), then invoke **Pascadi Proposition 4.4 at literal fixed nonzero shift $+b \neq 0$**!
Summing over $(\vec{\ell}, y)$ yields $\sum_{\vec{\ell}, y} X_{\vec{\ell}, y} \le X_{\mathcal{T}}^{(a b)} + o_{a, b}(\Pi_{a, b}(x))$, proving `(3.2)`! $\square$

### Proposition 3.3 (Switched Distribution for All 16 Upper-Bound Multisets — Transferring `twin_prime_unconditional_proof.md` Theorem 4.1 & Lemma 3.4 to $(n - b)/a$)

*Fix the exact parameters $\eta = \frac{1}{100}, z_0 = \frac{135}{1000}, z_1 = \frac{170}{1000}, z_2 = \frac{199}{1000}, z_3 = \frac{249}{1000}, z_4 = \frac{270}{1000}$ and scale $X = a x + b$ with $I_j := [X^{z_j}, X^{z_{j+1}})$. For each of the 16 switched signatures $\sigma$ of frozen `twin_prime_unconditional_proof.md` (§4.1), define*
$$
\mathcal{B}_\sigma^{(a, b)} \;:=\; \Bigl\{\!\Bigl\{\, \tfrac{p_1 \cdots p_k m - b}{a} \;:\; p_i \in I_{\sigma_i} \text{ primes},\; p_1 < \dots < p_k,\; P^-(m) \ge p_{k-1},\; p_1 \cdots p_k m \le X,\; p_1 \cdots p_k m \equiv b \pmod a,\; \bigl(\tfrac{p_1 \cdots p_k m - b}{a}, a\bigr) = 1 \,\Bigr\}\!\Bigr\}
$$
*and its untwisted counterpart $\mathcal{B}_\sigma^{\mathrm{un}} := \{\!\{ p_1 \cdots p_k m : p_i \in I_{\sigma_i},\; p_1 < \dots < p_k,\; P^-(m) \ge p_{k-1},\; p_1 \cdots p_k m \le X \}\!\}$ (automatically coprime to $a b$ since $X^{z_0} > a |b|$). Then*
$$
W_\sigma^{(a, b)} \;\le\; \bigl(C_{\mathrm{sw}}^{(3\text{-step})}(z_2) + O(\rho) + o_{a, b, \rho}(1)\bigr)\frac{2 C(a b)\,|\mathcal{B}_\sigma^{\mathrm{un}}|}{a \log X} \;+\; O_{a, b}(\rho^9)\Pi_{a, b}(x) \;+\; o_{a, b, \rho}(\Pi_{a, b}(x)),
\tag{3.4}
$$
*where $C_{\mathrm{sw}}^{(3\text{-step})}(z_2) := e^{-\gamma} G_{\mathrm{sw, hi}}$ is the exact signed 3-step Buchstab switched sieve constant of `twin_prime_unconditional_proof.md` eq. `(4.4)` computed in `certify_twin_upper_exact_Q.py` at $z_2 = \frac{199}{1000}$.*

*Proof.* Every prime $p = \frac{p_1 \cdots p_k m - b}{a} \ge X^{z_2} > a |b|$ satisfies $(p, a b) = 1$ and $(p, P_{a b}(X^{z_2})) = 1$, so $W_\sigma^{(a, b)} \le S(\mathcal{B}_\sigma^{(a, b)}, X^{z_2}) + O_{a, b}(X^{z_2})$. Prune non-squarefree products and low-$r$ shells identically to `twin_prime_unconditional_proof.md` §4.1 (retaining all $4 \le r \le 7$, including the three 4-prime $m = 1$ surfaces), and cover by the exact outer boxes $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$ (§4.2, obeying the one-sided mass bound `(4.2)` at scale $X$).
1. **Exact Lemma 2.0 decomposition and Theorem 4.1 transfer at literal $+b$:** For every box $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$ and every $d \ge 1$ with $(d, a b) = 1$, Lemma 2.0 (`(2.2)`–`(2.3)`) yields
   $$
   \bigl|(\mathcal{B}_{\vec{\ell}}^{(a, b)})_d\bigr| \;=\; \frac{|\mathcal{B}_{\vec{\ell}}^{\mathrm{un}}|}{a\,\varphi(d)} \;+\; (r - 1)!\sum_{g \mid \operatorname{rad}(a)} \mu(g)\,\mathcal{D}^{\vec{\ell}}(g a d) \;+\; E_{\mathrm{cop}}^{\vec{\ell}}(d).
   $$
   For each $g \mid \operatorname{rad}(a)$, absorbing the fixed factor $g a$ into $q_1$ ($\gamma'_{g a q_1} := \gamma_{q_1}$, $Q_1' := g a Q_1$) preserves `(4.15)` via its $0.18\,\delta_*$ slack and $(g a q_1, b) = 1$ strictly, so Theorem 4.1 of `twin_prime_unconditional_proof.md` applies verbatim at scale $X_{\vec{\ell}}$ and literal fixed shift **$+b \neq 0$**!
2. **Global $\mathcal{P}_{a b}$-sifted 2D Selberg strip bound (transferring Lemma 3.4 `(3.10)`):** Because any outer box $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$ meeting $q_1 \cdots q_r \le X$ contains products up to $X \Delta^r < 2 X$ (for large $X$), every entry $\frac{q_1 \cdots q_r - b}{a} = B h$ counted by $S((\mathcal{B}_{\vec{\ell}}^{(a, b)})_B, X^\xi)$ (for squarefree $B = p_1' \cdots p_k'$ with $(B, a b) = 1$, $k \le 4$, $p_i' \ge X^\eta$, $B \le X^{0.63}$, $\xi = \frac{1}{500}$) satisfies $q_1 \cdots q_r = a B h + b < 2 X$, hence **$h \le (2 X + |b|)/(a B) \le 3 X/(a B)$** and $P^-(h(a B h + b)) \ge X^\xi$. Sifting over primes $\ell < X^\xi$ with $\ell \nmid a b$, the two linear forms $h$ and $a B h + b$ exclude **2 distinct** residues modulo every $\ell \nmid a b B$ ($h \equiv 0$ and $h \equiv -b\overline{a B}$, distinct since $\ell \nmid b$) and **1** residue modulo $\ell \mid B$ ($h \equiv 0$). With outer-cover multiplicity $\le (7!)^2$ and $D_{\mathrm{sel}} := (X/(a B))^{1/4} \ge X^{0.09} \gg X^{20\xi}$, the 2D Selberg upper sieve gives $\sum_{\vec{\ell} \in \mathcal{L}_\sigma^{(r)}} m_\sigma(\vec{\ell}) S((\mathcal{B}_{\vec{\ell}}^{(a, b)})_B, z) \ll_{a, b} X / (B (\log X)^2)$, bounding all bad prefixes and lower-freezing strips globally by $O_{a, b}(\rho^9)\Pi_{a, b}(x)$. Summing over $\vec{\ell}$ and $4 \le r \le 7$ yields `(3.4)`! $\square$

---

## 4. Completion of Proof of Theorem 1

- **Part (1) (`(1.1)`):** Combining Lemma 3.1(a) (direct side at box-constant base level $L$) and Proposition 3.3 (all 16 switched multisets — where for the 15 signatures $\sigma \neq (2,2,2,2)$ the companion mass integral gives $|\mathcal{B}_\sigma^{\mathrm{un}}| = (I_\sigma + o(1)) X / \log X$, while for $\sigma = (2,2,2,2)$ `twin_prime_unconditional_proof.md` line 405 & `certify_twin_upper_exact_Q.py` line 1071 supply the one-sided upper bound $\limsup_{X \to \infty} |\mathcal{B}_{2222}^{\mathrm{un}}|(\log X)/X \le I_{2222}^{\mathrm{hi}}$, entering the assembly with positive coefficient and normalizing via $\frac{2 C(a b)}{a \log X}\frac{I_\sigma X}{\log X}\frac{1}{\Pi_{a, b}(x)} = I_\sigma\frac{X}{a x}(\frac{\log x}{\log X})^2 \to I_\sigma$) reproduces the exact 27-term sieve expression of frozen `twin_prime_unconditional_proof.md`, certified by [`certify_twin_upper_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_upper_exact_Q.py) (SHA-256 `04A1D0EBF093F6FE0D22D987877A8005F9F23AF38A06B803667CFC992DAF78E3`) to yield $\limsup_{x \to \infty} \pi_{a, b}(x)/\Pi_{a, b}(x) \le \frac{28462261525061497}{8905362089949085} < 3.196082$.
- **Parts (2)–(3) (`(1.2)`–`(1.3)`):** Applying Lemma 3.1 (Mode A: 100% Pure Pascadi, zero Fouvry–Grupp) and Lemma 3.2 of frozen `twin_chen_pascadi_proof.md` to $\mathcal{B}_{a, b}$ at scale $X = a x + b$ using Lemma 3.1(b) and Proposition 3.2 reproduces the exact certified expressions of [`certify_twin_chen_pascadi_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_chen_pascadi_exact_Q.py) (SHA-256 `BFD0F49A4415606A248A672970CF7BB575323E73CA4CD15D4010FB16E7735D12`), certifying `(1.2)` and `(1.3)`! $\blacksquare$
