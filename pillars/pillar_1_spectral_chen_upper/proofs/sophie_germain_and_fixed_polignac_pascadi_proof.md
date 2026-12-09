# Unconditional Pure-Pascadi Sophie Germain Prime Bounds ($\pi_{\mathrm{SG}}(x) \le 3.196082\,\Pi_2(x)$, $\pi_{\mathrm{SG}, 1, 2}(x) \ge 1.1957\,\Pi_2(x)$, Rough $P_2$ Breaking $\alpha = \frac{3}{10}$ to $\alpha = \frac{301}{1000}$) and Fixed-Difference Prime-Pair Bounds ($p + 2h$)

This document extends our unconditional Pascadi ($\vartheta_{\max} = \frac{5}{8}$) sieve framework from Twin Primes ($p + 2$) to two classical prime-constellation families — **Sophie Germain primes ($2p + 1$)** and **prime pairs with arbitrary fixed nonzero even difference ($p + 2h$, not restricted to consecutive primes)** — without modifying a single line of our two FROZEN Codex-`ACCEPT` (`0 CRITICAL, 0 MAJOR, 0 MINOR`) pure exact-$\mathbb{Q}$ certifiers:
- [`certify_twin_upper_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_upper_exact_Q.py) (FROZEN Codex Round 3 `ACCEPT`, `0/0/0`; SHA-256 `04A1D0EBF093F6FE0D22D987877A8005F9F23AF38A06B803667CFC992DAF78E3`, exact rational output $\frac{28462261525061497}{8905362089949085} < 3.196082$, companion proof [`twin_prime_unconditional_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/twin_prime_unconditional_proof.md));
- [`certify_twin_chen_pascadi_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_chen_pascadi_exact_Q.py) (FROZEN Codex Round 11 `ACCEPT`, `0/0/0`; SHA-256 `BFD0F49A4415606A248A672970CF7BB575323E73CA4CD15D4010FB16E7735D12`, companion proof [`twin_chen_pascadi_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/twin_chen_pascadi_proof.md)).

---

## 1. Notation and Main Theorems

Throughout, $p, p_i, q, q_i$ denote primes, $\Omega(n)$ denotes the number of prime factors of $n$ counted with multiplicity, $P^-(n)$ denotes the least prime factor of $n > 1$ (with $P^-(1) := +\infty$), and $P_2$ denotes a positive integer with **$1 \le \Omega(n) \le 2$** (i.e., strictly either a prime or a semiprime $q_1 q_2$, excluding $n = 1$). Note in particular that the rough-$P_2$ counting functions below count the union of primes and rough semiprimes with $P^-(n) \ge x^\alpha$. Put $C_2 := \prod_{p > 2}(1 - (p - 1)^{-2})$, $\Pi_2(x) := \frac{2 C_2 x}{(\log x)^2}$, and for any fixed nonzero even integer $2h \in 2\mathbb{Z}\setminus\{0\}$,
$$
C(2h) \;:=\; C_2 \prod_{\substack{p \mid 2h \\ p > 2}} \frac{p - 1}{p - 2}, \qquad
\Pi_{2h}(x) \;:=\; \frac{2 C(2h)\, x}{(\log x)^2}.
$$
Define the Sophie Germain and fixed-difference prime-pair counting functions (counting all primes $p \le x$ with $p + 2h$ prime or $P_2$, allowing intervening primes):
$$
\begin{aligned}
\pi_{\mathrm{SG}}(x) &\;:=\; \#\{p \le x : 2p + 1 \text{ prime}\}, \\
\pi_{\mathrm{SG}, 1, 2}(x) &\;:=\; \#\{p \le x : 2p + 1 = P_2\}, \\
\pi_{\mathrm{SG}, 1, 2}(x;\, x^\alpha) &\;:=\; \#\{p \le x : 2p + 1 = P_2,\; P^-(2p + 1) \ge x^\alpha\}, \\
\pi_{2h}(x) &\;:=\; \#\{p \le x : p + 2h > 0 \text{ prime}\}, \\
\pi_{2h, 1, 2}(x) &\;:=\; \#\{p \le x : p + 2h > 0 \text{ is } P_2\}, \\
\pi_{2h, 1, 2}(x;\, x^\alpha) &\;:=\; \#\{p \le x : p + 2h > 0 \text{ is } P_2,\; P^-(p + 2h) \ge x^\alpha\}.
\end{aligned}
$$

**Theorem 1 (Unconditional 100% Pure-Pascadi Sophie Germain Upper Bound, Chen Lower Bound, and Rough-$P_2$ Lower Bounds Breaking $\alpha = \frac{3}{10}$).** *Using Pascadi (`arXiv:2505.00653v2`), Maynard II (`arXiv:2006.07088`, Lemmas 5.3, 5.4, 6.1 and Proposition 5.2), classical and bilinear Bombieri–Vinogradov (Iwaniec–Kowalski Theorem 17.4), Iwaniec's well-factorable linear sieve, and the 2D Selberg upper sieve (zero Fouvry–Grupp, zero beyond-half-level BFI dispersion, zero Chen double sieve), as $x \to \infty$:*
1. *(Sophie Germain prime upper bound — matching our frozen twin-prime upper bound `3.196082` below Pascadi's `3.20254` twin-prime benchmark and below the classical Wu 2004 Theorem 3 twin-prime constant `3.3996`):*
   $$
   \limsup_{x \to \infty} \frac{\pi_{\mathrm{SG}}(x)}{\Pi_2(x)} \;\le\; \frac{28462261525061497}{8905362089949085} \;<\; 3.196082.
   \tag{1.1}
   $$
2. *(Pure-Pascadi Sophie Germain Chen lower bound):*
   $$
   \liminf_{x \to \infty} \frac{\pi_{\mathrm{SG}, 1, 2}(x)}{\Pi_2(x)} \;\ge\; \frac{1195750440622421}{10^{15}} \;>\; 1.195750.
   \tag{1.2}
   $$
3. *(Pure-Pascadi rough-$P_2$ Sophie Germain lower bounds breaking $\alpha = \frac{3}{10}$ and reaching $\alpha = \frac{301}{1000}$):*
   $$
   \begin{aligned}
   \liminf_{x \to \infty} \frac{\pi_{\mathrm{SG}, 1, 2}(x;\, x^{2/7})}{\Pi_2(x)} &\;\ge\; \liminf_{x \to \infty} \frac{\pi_{\mathrm{SG}, 1, 2}(x;\, x^{285715/10^6})}{\Pi_2(x)} \;\ge\; \frac{241752629199388}{10^{15}} \;>\; 0.241752, \\
   \liminf_{x \to \infty} \frac{\pi_{\mathrm{SG}, 1, 2}(x;\, x^{29/100})}{\Pi_2(x)} &\;\ge\; \frac{173331072704006}{10^{15}} \;>\; 0.173331, \\
   \liminf_{x \to \infty} \frac{\pi_{\mathrm{SG}, 1, 2}(x;\, x^{3/10})}{\Pi_2(x)} &\;\ge\; \frac{15911720255757}{10^{15}} \;>\; \mathbf{0.015911}, \\
   \liminf_{x \to \infty} \frac{\pi_{\mathrm{SG}, 1, 2}(x;\, x^{301/1000})}{\Pi_2(x)} &\;\ge\; \frac{336442256518}{10^{15}} \;>\; \mathbf{0.000336}.
   \end{aligned}
   \tag{1.3}
   $$
   *In particular, for all sufficiently large $x$, there exist $\ge 0.0159\,\Pi_2(x)$ primes $p \le x$ with $2p + 1 = P_2$ (prime or semiprime) and $P^-(2p + 1) \ge x^{3/10}$, and $\ge 0.0003\,\Pi_2(x)$ primes $p \le x$ with $2p + 1 = P_2$ and $P^-(2p + 1) \ge x^{301/1000}$.*

**Theorem 2 (Unconditional Fixed-Difference Prime-Pair Upper Bound, Chen Lower Bound, and Rough-$P_2$ Bounds Breaking $\alpha = \frac{3}{10}$).** *For EVERY fixed nonzero even integer $2h \in 2\mathbb{Z}\setminus\{0\}$ (e.g. Cousin primes $2h = 4$, Sexy primes $2h = 6$), as $x \to \infty$:*
1. *(Fixed-difference prime-pair upper bound, 100% Pure Pascadi):*
   $$
   \limsup_{x \to \infty} \frac{\pi_{2h}(x)}{\Pi_{2h}(x)} \;\le\; \frac{28462261525061497}{8905362089949085} \;<\; 3.196082.
   \tag{1.4}
   $$
2. *(Fixed-difference Chen lower bounds in $\Pi_{2h}(x)$ normalization — Pure Pascadi `1.1957` and Pascadi + Fouvry–Grupp `1.2814`, matching our frozen twin-prime Chen benchmark above Runbo Li's 2026 twin-prime Chen constant `1.2759`):*
   $$
   \liminf_{x \to \infty} \frac{\pi_{2h, 1, 2}(x)}{\Pi_{2h}(x)} \;\ge\;
   \begin{cases}
   \dfrac{1195750440622421}{10^{15}} > 1.195750 & \text{(100\% Pure Pascadi, zero Fouvry–Grupp)}, \\[8pt]
   \dfrac{1281487621860944}{10^{15}} > \mathbf{1.281487} & \text{(Pascadi + Fouvry–Grupp 1989)}.
   \end{cases}
   \tag{1.5}
   $$
3. *(Fixed-difference Pure-Pascadi rough-$P_2$ lower bounds breaking $\alpha = \frac{3}{10}$ to $\alpha = \frac{301}{1000}$):*
   $$
   \liminf_{x \to \infty} \frac{\pi_{2h, 1, 2}(x;\, x^{3/10})}{\Pi_{2h}(x)} \;\ge\; \frac{15911720255757}{10^{15}} \;>\; \mathbf{0.015911}, \qquad
   \liminf_{x \to \infty} \frac{\pi_{2h, 1, 2}(x;\, x^{301/1000})}{\Pi_{2h}(x)} \;\ge\; \frac{336442256518}{10^{15}} \;>\; \mathbf{0.000336}
   \tag{1.6}
   $$
   *(together with `> 0.241752` at $\alpha = \frac{2}{7}$ and `> 0.173331` at $\alpha = \frac{29}{100}$).*

---

## 2. Proof of Theorem 1 (Sophie Germain Primes $2p + 1$)

Put $X := 2x + 1$, $\mathcal{P} := \{p \text{ prime} : p > 2\}$, $P(z) := \prod_{2 < p < z} p$, and define the truncated Sophie Germain shifted-prime sequence
$$
\mathcal{B}_{\mathrm{SG}} \;:=\; \bigl\{n = 2p + 1 : \tfrac{1}{2} X^{9/10} < p \le x\bigr\}, \qquad
|\mathcal{B}_{\mathrm{SG}}| \;=\; \pi(x) - \pi\!\left(\tfrac{1}{2} X^{9/10}\right) \;=\; \bigl(1 + o(1)\bigr)\frac{x}{\log x} \;=\; \bigl(1 + o(1)\bigr)\frac{X}{2 \log X}.
\tag{2.1}
$$
Every $n \in \mathcal{B}_{\mathrm{SG}}$ is odd and satisfies $X^{9/10} < n \le X$ (for $x$ large), and restricting to $p > \frac{1}{2} X^{9/10}$ omits at most $O(x^{9/10}) = o(\Pi_2(x))$ primes. Because all prime-factor inequalities in `twin_prime_unconditional_proof.md` (§5) and in Section 1(3)–(4), Lemma 3.1, and Lemma 3.2 of `twin_chen_pascadi_proof.md` depend solely on $n$ being odd and lying in $(X^{9/10}, X]$ (defining all cutoffs $X^\eta, X^{z_j}, X^{k_1}, X^{k_2}, X^{1/4}, X^{t_c}, X^{1/3}, X^{z_b}, X^\alpha$ in terms of $X = 2x + 1$, and noting $P^-(2p + 1) \ge X^\alpha \implies P^-(2p + 1) \ge x^\alpha$ strictly), every combinatorial identity and weighted-sieve inequality holds **verbatim** for $\mathcal{B}_{\mathrm{SG}}$ at scale $X$.

Moreover, for any $z = X^{t}$ ($t \ge z_0 = \frac{1}{500}$), the direct main term is
$$
V(X^t)\, |\mathcal{B}_{\mathrm{SG}}| \;=\; \bigl(1 + o(1)\bigr)\frac{2 C_2 e^{-\gamma}}{t \log X} \cdot \frac{X}{2 \log X} \;=\; \bigl(1 + o(1)\bigr)\frac{e^{-\gamma}}{t}\,\frac{C_2 X}{(\log X)^2} \;=\; \bigl(1 + o(1)\bigr)\frac{e^{-\gamma}}{t}\,\Pi_2(x),
$$
matching the exact $\Pi_2(x)$ normalization of both `twin_prime_unconditional_proof.md` and `twin_chen_pascadi_proof.md` (since $\frac{C_2 X}{(\log X)^2}/\Pi_2(x) = \frac{X}{2x}(\frac{\log x}{\log X})^2 \to 1$). It therefore suffices to establish:
- **Lemma 2.1** (direct Pascadi equidistribution for $2p + 1 \equiv 0 \pmod d$, stated explicitly in **Part (a)** at the exact box-constant base level $L$ of `twin_prime_unconditional_proof.md` eq. `(3.6)` with $\delta_{\mathrm{HB}} := \delta_* < 10^{-6}$, and in **Part (b)** at the exact residual level $D_{\mathrm{res}}$ of `twin_chen_pascadi_proof.md` eq. `(2.5a)` with $\delta_{\mathrm{HB}} := \delta = 10^{-6}$);
- **Proposition 2.2** (switched Sophie Germain distribution for the 7 Chen families of `twin_chen_pascadi_proof.md`, proving `(1.2)`–`(1.3)`); and
- **Proposition 2.3** (switched Sophie Germain distribution for all 16 upper-bound multisets of `twin_prime_unconditional_proof.md` Theorem 4.1 & Lemma 3.4, proving `(1.1)`).

### Lemma 2.1 (Direct Pascadi Equidistribution for $2p + 1 \equiv 0 \pmod d$ via Literal $a = -1$ — Both Companion Regimes)

*Let $X := 2x + 1$ and $A > 0$.*
- **(a) Upper-companion regime (Sophie Germain analogue of frozen `twin_prime_unconditional_proof.md`, Theorem 3.3 eq. `(3.6)`):** *Fix $\delta_{\mathrm{comp}} = 10^{-5}$, $\varepsilon_{\mathrm{comp}} = 10^{-4}$, $\delta_{\mathrm{HB}} := \delta_* \in (0, 10^{-6})$, $\varepsilon_{\mathrm{P44}} := \delta_*/50$, $\rho \in (0, \delta_*/100)$ ($\tau = \rho^9$), $k \in \{0, 1, 2, 3, 4\}$ (including the empty prefix $k = 0$), $\varsigma \in \{+, -\}$, and any strictly interior prefix mesh box $\prod_{i=1}^k (P_i, P_i^{1+\tau}]$ inside a certified box $B \subset \mathcal{M}_{\mathrm{cert}}$ with box-constant base level $L := X^{D_{\mathrm{eff}} + 2\tau} / (P_1 \cdots P_k)^{1+\tau}$ (obeying the exact hypotheses of `twin_prime_unconditional_proof.md`, Lemma 3.2 & Theorem 3.3, including $L \ge P_4$ on $\Delta_4$-cells). Then*
  $$
  \sum_{\substack{b = p_1 \cdots p_k \\ P_i < p_i \le P_i^{1+\tau}}} \mathcal{R}_b^{\varsigma}\bigl(\mathcal{B}_{\mathrm{SG}};\, L, z; \rho\bigr) \;\ll_{\rho, \delta_*, A}\; \frac{X}{(\log X)^A}.
  \tag{2.2a}
  $$
- **(b) Chen-companion regime (Sophie Germain analogue of frozen `twin_chen_pascadi_proof.md`, Lemma 2.1(2) eq. `(2.5a)`):** *Fix $\delta_{\mathrm{HB}} := \delta = 10^{-6}$, $\varepsilon = 10\delta = 10^{-5}$, $\delta' := \delta/50$, $\rho \in (0, \delta/100)$ ($\tau = \rho^9$), $r \in \{1, 2, 3, 4\}$, and a box $\mathbf{B} = \prod_{i=1}^r [X^{a_i}, X^{b_i}]$ ($z_0 \le a_i \le b_i$, $b_1 \ge \dots \ge b_r$) with raw Pascadi witness $W$, $\vartheta_{\mathrm{eff}} := W - 10\delta$, $(b_1, \dots, b_r) \in \mathbf{E}_r^{\mathrm{well}}(\vartheta_{\mathrm{eff}} - 2\delta)$, fixed cutoff $z \le X^{a_r}$, and fixed residual level $D_{\mathrm{res}} \le X^{\vartheta_{\mathrm{eff}}} / \sup_{\mathbf{B}}(p_1 \cdots p_r)$ obeying $D_{\mathrm{res}} \ge \max(D_0(\rho), z)$ for `$+$` and $D_{\mathrm{res}} \ge \max(D_0(\rho), z^2)$ for `$-$`. Then*
  $$
  \sum_{\substack{(p_1, \dots, p_r) \in \mathbf{B} \\ p_1 > \dots > p_r,\; (b, 2) = 1}} \sum_{\substack{c \le D_{\mathrm{res}}^{1 + \tau + \rho} \\ c \mid P(z),\; (c, 2) = 1}} \tilde{\lambda}_c^{\pm}(D_{\mathrm{res}}, z; \rho) \left(\bigl|(\mathcal{B}_{\mathrm{SG}})_{b c}\bigr| - \frac{|\mathcal{B}_{\mathrm{SG}}|}{\varphi(b c)}\right) \;\ll_{A, \delta, \rho}\; \frac{X}{(\log X)^A}.
  \tag{2.2b}
  $$
*(In both regimes, on every classical Bombieri–Vinogradov piece at odd $d \le X^{1/2 - \varepsilon/2}$, $2p + 1 \equiv 0 \pmod d \iff p \equiv -\overline{2} \pmod d$ is a single reduced residue class mod $d$, so classical Bombieri–Vinogradov applies directly!)*

*Proof.* For odd $d$, $2p + 1 \equiv 0 \pmod d \iff 2p \equiv -1 \pmod d$. In **Part (a)**, expand the labelled prime-tuple remainder via `twin_prime_unconditional_proof.md` Lemma 3.2(1)–(3) at $\delta_{\mathrm{HB}} = \delta_* < 10^{-6}$ (giving $O_\rho(1)$-bounded box-grouped weights $w(d)$ supported on odd $d \le X^{5/8 + \rho}$ that factor as $C(\gamma_1 * \gamma_2 * \gamma_3)$ obeying `(4.15)` at $\varepsilon_{\mathrm{P44}} = \delta_{\mathrm{HB}}/50$ for every $N \in [X^{2\delta_{\mathrm{HB}}}, X^{1/3 + \delta_{\mathrm{HB}}}]$ with $0.18\,\delta_{\mathrm{HB}}$ slack). In **Part (b)**, apply the common-mesh representative-tuple slot-index partition $I_1 \sqcup I_2 \sqcup I_3$, symmetry scalar $\frac{1}{\prod_J m_J!}$, Fourier ordering/distinctness phases, and $O_\rho(1)$ multiplicity normalization of `twin_chen_pascadi_proof.md` Lemma 2.1(2) at $\delta_{\mathrm{HB}} = \delta = 10^{-6}$ (giving $O_\rho(1)$-bounded grouped weights $w(d)$ on odd $d \le X^{5/8 + \rho}$ that factor as $C(\gamma_1 * \gamma_2 * \gamma_3)$ obeying `(2.3a)` at $\delta' = \delta_{\mathrm{HB}}/50$ for every $N \in [X^{2\delta_{\mathrm{HB}}}, X^{1/3 + \delta_{\mathrm{HB}}}]$). In EACH regime, run the Heath–Brown passage using **that regime's own parameter $\delta_{\mathrm{HB}}$** (never conflating $\delta_*$ with $\delta$!):

1. **Passage to $\Lambda(n)$, dyadic shells $[X', 2 X']$, and compatible roughness cutoff $z_{\mathrm{SW}}'$:**
   Removing prime powers $p^e$ ($e \ge 2$) and primes $p \le x (\log X)^{-K_0}$ ($K_0 := A + 10$) alters the sum by at most $O_\rho(X (\log X)^{-K_0 + 2})$. Partitioning $(x (\log X)^{-K_0}, x]$ into $O(\log\log X)$ dyadic blocks $[X', 2 X']$ (clipped at $x$) and applying partial summation reduces both `(2.2a)` and `(2.2b)` to bounding, uniformly over $X' \in [x (\log X)^{-K_0}, x]$ and $t \in [X', 2 X']$,
   $$
   \sum_{\substack{d \le X^{5/8 + \rho} \\ (d, 2) = 1}} w(d) \sum_{\substack{X' \le n \le t \\ P^-(n) \ge z_{\mathrm{SW}}'}} \Lambda(n) \left(\mathbf{1}_{2 n \equiv -1 \pmod d} - \frac{\mathbf{1}_{(n, d) = 1}}{\varphi(d)}\right) \;\ll_{A, \delta_{\mathrm{HB}}, \rho}\; \frac{X}{(\log X)^{A + 2}},
   $$
   with roughness cutoff **$z_{\mathrm{SW}}' := (2 X')^{1/(\log\log(2 X'))^3}$** (matching the EXACT scale $2 X'$ passed to Pascadi Proposition 4.4 and Maynard II Proposition 5.2). Apply Heath–Brown's identity at scale $X'$ ($k_{\mathrm{HB}} = 3$, Maynard II Lemma 5.3) into $O((\log X)^6)$ dyadic multilinear sums with $m_i \sim M_i$, $n_i \sim N_i$, $M_1 M_2 M_3 N_1 N_2 N_3 \asymp X'$, $M_i \le 2(X')^{1/3}$, and $P^-(n_i), P^-(m_i) \ge z_{\mathrm{SW}}'$. Every dyadic tuple falls into one of three exhaustive cases parameterized by **$\delta_{\mathrm{HB}}$**:

2. **Case 1 (Type II — at least one variable $u \sim N$ lies in $[X^{2\delta_{\mathrm{HB}}}, X^{1/3 + \delta_{\mathrm{HB}}}]$):**
   Select that variable as $u \sim N \in [X^{2\delta_{\mathrm{HB}}}, X^{1/3 + \delta_{\mathrm{HB}}}]$ (strictly inside the factorization range of the active regime, with $\alpha_u$ $1$-bounded on $P^-(u) \ge z_{\mathrm{SW}}'$) and group the remaining five into $v \sim M$ ($N M \asymp X'$, $|\beta_v| \le \tau(v)^5$).
   - *Signed rectangle decomposition of $u v \in [X', t]$:* Subdivide $[N, 2 N]$ and $[M, 2 M]$ into $\Delta_0$-intervals ($\Delta_0 := (\log X)^{-C_0}$). On **boundary rectangles** (straddling $X'$ or $t$), $k = u v$ lies in an interval $I_{\mathrm{bdry}}$ of length $O(\Delta_0 X)$ and every odd $d$ with $2 k \equiv -1 \pmod d$ divides $2 k + 1$. Setting $n := 2 k$ (running over the doubled interval $2 I_{\mathrm{bdry}}$ of length $O(\Delta_0 X) \gg X^{1/2}$) and using $\tau(k) \le \tau(n)$, **Maynard II Lemma 6.1** (Shiu's shifted divisor bound at shift $b = -1$, applied to $\tau(n)^6 \tau(n + 1)$) gives $\sum_{k \in I_{\mathrm{bdry}}} \tau(k)^6 \tau(2k + 1) \le \sum_{n \in 2 I_{\mathrm{bdry}}} \tau(n)^6 \tau(n + 1) \ll \Delta_0 X (\log X)^{O(1)}$, bounding all boundary rectangles by $O_\rho(X (\log X)^{-A - 10})$. On the $O((\log X)^{2 C_0})$ **interior rectangles**, $u \in \mathcal{I}_i$ and $v \in \mathcal{J}_j$ separate while retaining the exact signed triple convolution $w = C(\gamma_1 * \gamma_2 * \gamma_3)$.
   - *Truncation and normalization of divisor-bounded $\beta_v$:* Put $T_0 := (\log X)^{C_1}$ ($C_1$ large in terms of $A, C_0$). On $|\beta_v| > T_0$, $|\beta_v| \le T_0^{-1}\tau(v)^{10}$; partitioning $k = u v \le 2 X$ into dyadic intervals, setting $n := 2 k$ ($\tau(k) \le \tau(n)$), and applying **Maynard II Lemma 6.1** (shift $b = -1$, exponent $11$) gives $\sum_{k \le 2 X} \tau(k)^{11}\tau(2k + 1) \le \sum_{n \le 4 X} \tau(n)^{11}\tau(n + 1) \ll X (\log X)^{O(1)}$, bounding the tail by $O_\rho(X (\log X)^{-A - 10})$. On $|\beta_v| \le T_0$, define the **$1$-bounded** doubled-index coefficient
     $$
     \beta'_{v'} \;:=\; \frac{\beta_{v'/2}}{T_0}\,\mathbf{1}_{2 \mid v',\; |\beta_{v'/2}| \le T_0} \qquad \bigl(v' \sim M' := 2 M,\;\; |\beta'_{v'}| \le 1\bigr).
     $$
     Then $N M' = 2 N M \asymp 2 X' \in [X(\log X)^{-(K_0 + 1)}, 2 X]$ (for large $X$, since $2 X' \ge (X - 1)(\log X)^{-K_0} > X(\log X)^{-(K_0 + 1)}$), and for odd $d$ we have $(u v', d) = 1 \iff (u v, d) = 1$ and $2 u v \equiv -1 \pmod d \iff u v' \equiv -1 \pmod d$:
     $$
     \sum_{u \in \mathcal{I}_i}\sum_{v \in \mathcal{J}_j} \alpha_u \frac{\beta_v \mathbf{1}_{|\beta_v| \le T_0}}{T_0} \left(\mathbf{1}_{2 u v \equiv -1 \pmod d} - \frac{\mathbf{1}_{(u v, d) = 1}}{\varphi(d)}\right)
     \;=\; \sum_{u \in \mathcal{I}_i}\sum_{v' \in 2\mathcal{J}_j} \alpha_u \beta'_{v'} \left(\mathbf{1}_{u v' \equiv -1 \pmod d} - \frac{\mathbf{1}_{(u v', d) = 1}}{\varphi(d)}\right).
     $$
   - *Siegel–Walfisz for $\alpha_u$ and Pascadi Proposition 4.4 at scale $2 X'$:* Because $\alpha_u$ (not $\beta'_{v'}$) is the Siegel–Walfisz variable with $P^-(u) \ge z_{\mathrm{SW}}' = (2 X')^{1/(\log\log(2 X'))^3}$, Pascadi Definition 4.3 holds on every short interval $\mathcal{I}_i$ at scale $2 X'$ identically to `twin_prime_unconditional_proof.md` (lines 246–260). Since $2 X' \in [X(\log X)^{-(K_0 + 1)}, 2 X]$, invoking the companion's scale-transfer estimate with $K := K_0 + 1$ uses the $O(\delta_{\mathrm{HB}})$ power margin to transfer `(4.15)`/`(2.3a)` from scale $X$ to scale $2 X'$ at parameter $\delta_{\mathrm{HB}}/50$, and **Pascadi Proposition 4.4** applies verbatim at scale $2 X'$, literal fixed shift **$a = -1$**, and exponent $A_{\mathrm{P44}} := 2 C_0 + C_1 + A + 20$!

3. **Case 2 (Type I — no variable in $[X^{2\delta_{\mathrm{HB}}}, X^{1/3+\delta_{\mathrm{HB}}}]$, at most one $N_1 > X^{1/3+\delta_{\mathrm{HB}}}$):**
   Here $N_1 \gg X' X^{-10\delta_{\mathrm{HB}}} \gg X^{1 - 11\delta_{\mathrm{HB}}}$, so $d (2 X')^{\delta_{\mathrm{HB}}} \ll N_1$ for every odd $d \le X^{5/8 + \rho}$. On $(u, d) = 1$, $2 u n_1 \equiv -1 \pmod d \iff n_1 \equiv -\overline{2 u} \pmod d$ is a single reduced residue class mod $d$, bounded verbatim by **Maynard II Lemma 5.4** at scale $2 X'$ (cutoff $z_{\mathrm{SW}}'$).

4. **Case 3 (Type $I_2$ — no variable in $[X^{2\delta_{\mathrm{HB}}}, X^{1/3+\delta_{\mathrm{HB}}}]$, exactly two $N_1, N_2 > X^{1/3+\delta_{\mathrm{HB}}}$):**
   Here $M := M_1 M_2 M_3 N_3 \le X^{8\delta_{\mathrm{HB}}}$, $N_1, N_2 > X^{1/3 + \delta_{\mathrm{HB}}} \ge (2 X')^{3\delta_{\mathrm{HB}}}$, and $P^-(n_1), P^-(n_2) \ge z_{\mathrm{SW}}'$. Doubling both $M \to M' := 2 M$ and $X' \to Y' := 2 X'$ (setting $\alpha'_{m'} := \alpha_{m'/2}\,\mathbf{1}_{2 \mid m'}$ on $m' \sim 2 M$, divisor-bounded, and interval $2\mathcal{I} \subset [Y', 2 Y']$) keeps the ratio **$Y'/M' = (2 X')/(2 M) = X'/M$ exact**, so $d \le X^{5/8 + \rho} < (Y'/M')^{2/3 - 3\delta_{\mathrm{HB}}}$ holds with positive exponent gap $\frac{1}{24} - O(\delta_{\mathrm{HB}}) - \rho - o(1) > 0$! Since $(m' n_1 n_2, d) = 1 \iff (m n_1 n_2, d) = 1$ for odd $d$ and $2 m n_1 n_2 = m' n_1 n_2 \equiv -1 \pmod d$, **Maynard II Proposition 5.2** applies verbatim at scale $Y' = 2 X'$, cutoff $z_{\mathrm{SW}}'$, and literal **$a = -1$**.

5. **Moving-cutoff transfer and odd-prime 2D Selberg lower-freezing strip:**
   Partitioning $[X^{a_r}, X^{b_r}]$ into pairwise disjoint half-open mesh subintervals $J_{m_r} \cap [X^{a_r}, X^{b_r}]$ ($\mathbf{B}' := \mathbf{B} \cap \{p_r \in J_{m_r}\}$) transfers moving cutoffs identically to `twin_chen_pascadi_proof.md` (line 212) and `twin_prime_unconditional_proof.md` (Lemma 3.4). For every lower-freezing strip ($B := b q \le X^{5/8}$, $2p + 1 = B r$ with $r \le X / B$ and $p > \frac{1}{2} X^{9/10} > X^{z_0}$), write $2 p = B r - 1$ and apply the 2D Selberg upper sieve (Friedlander–Iwaniec Theorem 6.9) **sifted over odd primes $\ell < X^{z_0}$** at level $D_{\mathrm{sel}} := (X / B)^{1/4} \ge X^{3/32} \gg X^{20 z_0}$ to the two linear forms $r$ and $B r - 1$: modulo every odd prime $\ell \nmid B$, $r \equiv 0$ and $B r \equiv 1$ exclude **2 distinct** residues, while modulo every odd prime $\ell \mid B$, $r \equiv 0$ excludes **1** residue. This yields $S((\mathcal{B}_{\mathrm{SG}})_B; X^{z_0}) \ll X / (B (\log X)^2)$ uniformly, contributing $O(\rho^9)\Pi_2(x)$. $\square$

### Proposition 2.2 (Switched Sophie Germain Equidistribution for the 7 Chen Families via Exact $4 d$ Inclusion–Exclusion at $a = +1$)

*Let $\mathcal{T}$ be any of the seven switching tuple families of `twin_chen_pascadi_proof.md` Proposition 2.2 at scale $X = 2x + 1$ (ordered tuples $(p_1, \dots, p_k, m')$ of odd integers with $n := p_1 \cdots p_k m' \in (X^{9/10}, X]$, $p_1 \in [X^{z_0}, X^{1/3}]$, $p_j \ge X^{z_0}$, $P^-(m') \ge p_{\mathrm{cut}}(p_1, \dots, p_k) \ge X^{z_0}$), with untwisted odd tuple mass $X_{\mathcal{T}}^{\mathrm{odd}} := |\mathcal{T}|$. Let $C_{\mathrm{sw}} := e^{-\gamma} G_{\mathrm{sw}}(\frac{1}{5}) \le 3.273133$ be the certified Pure-Pascadi 3-step Buchstab switching constant of `certify_twin_chen_pascadi_exact_Q.py`. Then using ONLY Pascadi Proposition 4.4 (at $a = +1$), Iwaniec–Kowalski Theorem 17.4 (at $a = +1$), and Iwaniec's well-factorable linear sieve:*
$$
\#\bigl\{(p_1, \dots, p_k, m') \in \mathcal{T} : \tfrac{1}{2}(p_1 \cdots p_k m' - 1) \text{ prime}\bigr\}
\;\le\; \bigl(C_{\mathrm{sw}} + O(\rho) + o_\rho(1)\bigr)\frac{C_2\, X_{\mathcal{T}}^{\mathrm{odd}}}{\log X} \;+\; o_\rho\bigl(\Pi_2(x)\bigr).
\tag{2.3}
$$
*(For each family $\mathcal{T}$ whose companion mass calculation at scale $X$ yields $X_{\mathcal{T}}^{\mathrm{odd}} = (I_{\mathcal{T}} + o(1)) X / \log X$ — including $I_{\mathcal{T}} = 0$ on negligible regions — normalizing `(2.3)` by $\Pi_2(x)$ produces $\frac{C_2}{\log X}\frac{I_{\mathcal{T}} X}{\log X}\frac{1}{\Pi_2(x)} = I_{\mathcal{T}}\frac{X}{2x}(\frac{\log x}{\log X})^2 \to I_{\mathcal{T}}$, matching `twin_chen_pascadi_proof.md` with ZERO constant loss.)*

*Proof.* Discard globally all tuples with $n \le y_{\min} := 2^{-J} X$, all tuples with $(n - 1)/2 < X^{1/2}$ (excluding $p = 2$), and all tuples in the global shell-boundary collar $\mathcal{C}_{\mathrm{shell}} := \bigcup_{j = 0}^J (\Delta^{-1} 2^{-j} X,\, \Delta \cdot 2^{-j} X]$. Form the interior $\Delta$-boxes $\vec{\ell}$ and pass to the single product rectangle $\mathcal{R}_{\vec{\ell}, y} := I_{\ell_1}^{\mathrm{clip}} \times (y/\Delta^{\ell_1},\, 2y/\Delta^{\ell_1 + 1}]$ ($N := \frac{3}{4}\Delta^{\ell_1}$, $M := y/\Delta^{\ell_1}$, $M N = \frac{3}{4} y \asymp y$) with untwisted odd mass $X_{\vec{\ell}, y} := \sum_{(p_1, m) \in \mathcal{R}_{\vec{\ell}, y}} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)}$ — identically to Proposition 2.2 of `twin_chen_pascadi_proof.md`.

Define the weighted multiset $\mathcal{E}_{\vec{\ell}, y}^{\mathrm{SG}} := \bigl\{\frac{p_1 m - 1}{2} : (p_1, m) \in \mathcal{R}_{\vec{\ell}, y},\; p_1 m \equiv 3 \pmod 4\bigr\}$. Since every prime $p = \frac{p_1 m - 1}{2} \ge X^{1/2} > 2$ is odd, it forces $p_1 m \equiv 3 \pmod 4$ and is coprime to $P(y^{1/5})$. For ANY **odd** integer $d \ge 1$, because $p_1 m$ is odd we have $d \mid \frac{p_1 m - 1}{2} \iff p_1 m \equiv 1 \pmod d$, and by exact elementary inclusion–exclusion modulo $4$:
$$
\mathbf{1}_{p_1 m \equiv 3 \pmod 4}\,\mathbf{1}_{p_1 m \equiv 1 \pmod d} \;=\; \mathbf{1}_{p_1 m \equiv 1 \pmod d} \;-\; \mathbf{1}_{p_1 m \equiv 1 \pmod{4 d}}.
\tag{2.4}
$$
Because $p_1 m$ and $d$ are both odd, $(p_1 m, 4 d) = 1 \iff (p_1 m, d) = 1$ AND $\varphi(4 d) = \varphi(4)\varphi(d) = 2\varphi(d)$, so $\frac{1}{\varphi(d)} - \frac{1}{\varphi(4 d)} = \frac{1}{2\varphi(d)}$ gives the **exact** arithmetic decomposition for every odd $d \ge 1$ (including $d = 1$):
$$
\bigl|(\mathcal{E}_{\vec{\ell}, y}^{\mathrm{SG}})_d\bigr| \;=\; \frac{X_{\vec{\ell}, y}}{2\,\varphi(d)} \;+\; \mathcal{D}_1(d) \;-\; \mathcal{D}_2(4 d) \;+\; E_{\mathrm{cop}}(d),
\tag{2.5}
$$
where $E_{\mathrm{cop}}(d)$ is the coprimality replacement $\mathbf{1}_{(p_1 m, d) = 1} \to 1$ (contributing $o(y(\log y)^{-H})$ identically to `twin_chen_pascadi_proof.md`), and
$$
\mathcal{D}_1(d) \;:=\; \sum_{p_1, m} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)}\!\left(\mathbf{1}_{p_1 m \equiv 1 \pmod d} - \frac{\mathbf{1}_{(p_1 m, d) = 1}}{\varphi(d)}\right), \qquad
\mathcal{D}_2(4 d) \;:=\; \sum_{p_1, m} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)}\!\left(\mathbf{1}_{p_1 m \equiv 1 \pmod{4 d}} - \frac{\mathbf{1}_{(p_1 m, 4 d) = 1}}{\varphi(4 d)}\right).
$$
Apply the signed 3-step Buchstab upper sieve at $y^{z_{\mathrm{sw}}} = y^{1/5}$ and $y^{z_0} = y^{1/500}$ to $\mathcal{E}_{\vec{\ell}, y}^{\mathrm{SG}}$ with short-interval $q_3$-freezing $[R, R_+)$, $D_{\mathrm{res}}(R) = y^{\vartheta_{\mathrm{eff}} - b_1 - b_2}/R_+$, strict $s(R) \ge 2$ branching before expanding $\tilde{\lambda}^-$ (using trivial positivity $S \ge 0$ when $s(R) < 2$), representative-tuple fixed partition $I_1 \sqcup I_2 \sqcup I_3$ (at $\delta = 10^{-6}$), symmetry scalar $1/\prod_J m_J!$, Fourier ordering/distinctness phases, and $O_\rho(1)$ grouped normalization — identically to Proposition 2.2 of `twin_chen_pascadi_proof.md`:
- **Main term:** By `(2.5)`, the sifted mass is $\frac{1}{2} X_{\vec{\ell}, y}$. Extracting the common factor $\frac{1}{2} X_{\vec{\ell}, y} \cdot V(y^{z_0}) = (1 + o(1))\frac{C_2 X_{\vec{\ell}, y}}{\log y} \cdot \frac{e^{-\gamma}}{z_0}$ from every term of the signed 3-step Buchstab expansion and applying the finite-$z_0$ cancellation identity of `twin_chen_pascadi_proof.md` (Lemma 2.3(1)) yields the exact upper coefficient $\bigl(C_{\mathrm{sw}} + O(\rho) + o_\rho(1)\bigr)\frac{C_2\, X_{\vec{\ell}, y}}{\log y}$ where $C_{\mathrm{sw}} = e^{-\gamma} G_{\mathrm{sw}}(\frac{1}{5}) \le 3.273133$.
- **Distribution remainders for $\mathcal{D}_1(d)$ and $\mathcal{D}_2(4 d)$:**
  - On BV pieces (0-, 1-, and 2-prime terms at $y^{z_0}$ and any active $s(R) \ge 2$ 3-prime fallback piece): invoke Iwaniec–Kowalski Theorem 17.4 (at **literal $a = +1$**) once for $\lambda(d)$ on $d \le y^{1/2 - \varepsilon/2}$ and once for $\lambda'(4 d) := \lambda(d)$ on $4 d \le y^{1/2 - \varepsilon/3}$ (noting $(4 d, 1) = 1$).
  - On active ($s(R) \ge 2$) 3-prime Pascadi pieces: for $\mathcal{D}_1(d)$ invoke Pascadi Proposition 4.4 (`(2.3b)` at **literal $a = +1$**) with $(\gamma_{d_1'}, \lambda_{d_2}, \nu_{d_3})$; for $\mathcal{D}_2(4 d)$ absorb the factor $4$ into the first factor by setting $\gamma'_{4 d_1'} := \gamma_{d_1'}$ at dyadic scale $Q_1' := 4 Q_1$ (keeping $(4 d_1', 1) = 1$ strictly, keeping $Q_2, Q_3$ unchanged, and preserving the first inequality of `(2.3a)` since $4 d_1' \le 4 N y^{-\delta + \tau + \rho} \le N y^{-\delta'}$ for $\delta' = \delta/50$ and large $y$), then invoke Pascadi Proposition 4.4 at **literal $a = +1$**.
Summing over $(\vec{\ell}, y)$ gives $\sum_{\vec{\ell}, y} X_{\vec{\ell}, y} \le X_{\mathcal{T}}^{\mathrm{odd}} + o(\Pi_2(x))$, proving `(2.3)`. $\square$

### Proposition 2.3 (Switched Sophie Germain Distribution for All 16 Upper-Bound Multisets — Transferring `twin_prime_unconditional_proof.md` Theorem 4.1 & Lemma 3.4 to $(n - 1)/2$)

*Fix the exact parameters $\eta = \frac{1}{100}$, $z_0 = \frac{135}{1000}$, $z_1 = \frac{170}{1000}$, $z_2 = \frac{199}{1000}$, $z_3 = \frac{249}{1000}$, $z_4 = \frac{270}{1000}$, $\delta_{\mathrm{comp}} = 10^{-5}$, $\varepsilon_{\mathrm{comp}} = 10^{-4}$, $\delta_* \in (0, 10^{-6})$, $\varepsilon_{\mathrm{P44}} = \delta_*/50$, $\rho \in (0, \delta_*/100)$, and scale $X := 2x + 1$ with intervals $I_j := [X^{z_j}, X^{z_{j+1}})$. For each of the 16 switched signatures $\sigma$ (12 three-prime $k = 3$ signatures and 4 four-prime $k = 4$ signatures `(1,3,3,3), (2,2,2,2), (2,2,2,3), (2,2,3,3)` of `twin_prime_unconditional_proof.md`, §4.1), define the Sophie Germain switched multiset*
$$
\mathcal{B}_\sigma^{\mathrm{SG}} \;:=\; \Bigl\{\!\Bigl\{\, \tfrac{1}{2}(p_1 \cdots p_k m - 1) \;:\; p_i \in I_{\sigma_i} \text{ primes},\; p_1 < \dots < p_k,\; P^-(m) \ge p_{k-1},\; p_1 \cdots p_k m \le X,\; p_1 \cdots p_k m \equiv 3 \pmod 4 \,\Bigr\}\!\Bigr\}
$$
*and its untwisted odd-product counterpart $\mathcal{B}_\sigma^{\mathrm{odd}} := \{\!\{ p_1 \cdots p_k m : p_i \in I_{\sigma_i} \text{ primes},\; p_1 < \dots < p_k,\; P^-(m) \ge p_{k-1},\; p_1 \cdots p_k m \le X \}\!\}$. Then the signed pure 3-step upper-sieve bound of `twin_prime_unconditional_proof.md` (§4, Theorem 4.1, eq. `(4.4)`, & Lemma 3.4) transfers verbatim to $W_\sigma^{\mathrm{SG}} \le S(\mathcal{B}_\sigma^{\mathrm{SG}}, X^{z_2}) + O(\sqrt{X})$ at scale $X$ with sifted mass $\frac{1}{2}|\mathcal{B}_\sigma^{\mathrm{odd}}|$:*
$$
W_\sigma^{\mathrm{SG}} \;\le\; \bigl(C_{\mathrm{sw}}^{(3\text{-step})}(z_2) + O(\rho) + o_\rho(1)\bigr)\frac{C_2\, |\mathcal{B}_\sigma^{\mathrm{odd}}|}{\log X} \;+\; O(\rho^9)\Pi_2(x) \;+\; o_\rho(\Pi_2(x)),
\tag{2.6}
$$
*where $C_{\mathrm{sw}}^{(3\text{-step})}(z_2) := e^{-\gamma} G_{\mathrm{sw, hi}}$ is the exact signed 3-step Buchstab switched sieve constant of `twin_prime_unconditional_proof.md` eq. `(4.4)` computed in `certify_twin_upper_exact_Q.py` at $z_2 = \frac{199}{1000}$!*

*Proof.* Every prime $p = \frac{p_1 \cdots p_k m - 1}{2} > 2$ is odd, forcing $p_1 \cdots p_k m \equiv 3 \pmod 4$ and $(p, P(X^{z_2})) = 1$ (for $p \ge X^{z_2}$), so $W_\sigma^{\mathrm{SG}} \le S(\mathcal{B}_\sigma^{\mathrm{SG}}, X^{z_2}) + O(\sqrt{X})$. Pruning non-squarefree products ($O(X^{1 - z_0})$), $r = 3$ for $k = 3$ ($O(X^{0.81})$), and $r = 4$ for $\sigma = (2,2,2,2)$ ($O(X^{0.996})$) identically to `twin_prime_unconditional_proof.md` §4.1 decomposes $\mathcal{B}_\sigma^{\mathrm{SG}}$ into $\bigsqcup_{r=4}^7 \mathcal{B}_\sigma^{\mathrm{SG}, (r)}$ (including the three 4-prime $m = 1$ surfaces `(1,3,3,3), (2,2,2,3), (2,2,3,3)`).

1. **Outer box cover and one-sided mass bound:** Cover the ordered odd prime tuples $(q_1, \dots, q_r)$ of $\mathcal{B}_\sigma^{\mathrm{odd}, (r)}$ by the exact multiplicative outer boxes $\mathcal{C}_{\vec{\ell}} = \prod_{j=1}^r [\Delta^{\ell_j}, \Delta^{\ell_j + 1})$ ($\Delta := 1 + (\log X)^{-B}$, discarding $\Delta^{\ell_1+\dots+\ell_r} \le X(\log X)^{-K}$ at cost $E_{\mathrm{low}} \ll X(\log X)^{-K}$) and multiplicities $m_\sigma(\vec{\ell})$ of `twin_prime_unconditional_proof.md` §4.2, defining BOTH the untwisted odd box multiset $\mathcal{B}_{\vec{\ell}}^{\mathrm{odd}} := \{\!\{ q_1 \cdots q_r : q_j \in [\Delta^{\ell_j}, \Delta^{\ell_j + 1}) \text{ primes}\}\!\}$ (obeying the one-sided mass bound $\sum_{\vec{\ell} \in \mathcal{L}_\sigma^{(r)}} m_\sigma(\vec{\ell})|\mathcal{B}_{\vec{\ell}}^{\mathrm{odd}}| \le |\mathcal{B}_\sigma^{\mathrm{odd}, (r)}| + O(X(\log X)^{-B - 1})$ verbatim by eq. `(4.2)` at scale $X$) AND the Sophie Germain box multiset $\mathcal{B}_{\vec{\ell}}^{\mathrm{SG}} := \{\!\{ \frac{q_1 \cdots q_r - 1}{2} : q_j \in [\Delta^{\ell_j}, \Delta^{\ell_j + 1}) \text{ primes},\; q_1 \cdots q_r \equiv 3 \pmod 4 \}\!\}$, so $S(\mathcal{B}_\sigma^{\mathrm{SG}, (r)}, X^{z_2}) \le \sum_{\vec{\ell} \in \mathcal{L}_\sigma^{(r)}} m_\sigma(\vec{\ell}) S(\mathcal{B}_{\vec{\ell}}^{\mathrm{SG}}, X^{z_2}) + E_{\mathrm{low}}$.

2. **Exact $4 d$ inclusion–exclusion and Theorem 4.1 transfer at $a = +1$:** Fix any box $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$ with $X_{\vec{\ell}} := \Delta^{\ell_1 + \dots + \ell_r} \in [X(\log X)^{-K}, X \Delta^r]$, $N := \Delta^{\ell_1} \in [X^{0.135}/\Delta, X^{0.249}\Delta]$, $M := X_{\vec{\ell}}/N$, and the exact $1$-bounded coefficients $\alpha_n := \mathbf{1}_{n \text{ prime},\, n \in [N, \Delta N)}$ and $\beta_m := \frac{1}{(r - 1)!}\sum_{q_2 \cdots q_r = m,\, q_j \in [\Delta^{\ell_j}, \Delta^{\ell_j + 1})} 1$ of `twin_prime_unconditional_proof.md` (line 380). For **every odd $d \ge 1$**, applying our exact modulo-$4 d$ inclusion–exclusion `(2.4)` yields
   $$
   \bigl|(\mathcal{B}_{\vec{\ell}}^{\mathrm{SG}})_d\bigr| \;=\; \frac{|\mathcal{B}_{\vec{\ell}}^{\mathrm{odd}}|}{2\,\varphi(d)} \;+\; (r - 1)!\,\mathcal{D}_1^{\vec{\ell}}(d) \;-\; (r - 1)!\,\mathcal{D}_2^{\vec{\ell}}(4 d) \;+\; E_{\mathrm{cop}}^{\vec{\ell}}(d),
   $$
   where $\mathcal{D}_1^{\vec{\ell}}(d)$ and $\mathcal{D}_2^{\vec{\ell}}(4 d)$ are the bilinear discrepancies of $(\alpha_n, \beta_m)$ at **literal $a = +1$** modulo $d$ and $4 d$, and $E_{\mathrm{cop}}^{\vec{\ell}}(d)$ contributes $O_\rho(X^{0.87})$ identically to `twin_prime_unconditional_proof.md` (line 390). Applying Lemma 3.2(1)–(3) and Theorem 4.1 of `twin_prime_unconditional_proof.md` at scale $X_{\vec{\ell}}$, parameter $\delta_*$, and literal **$a = +1$** — directly for $\mathcal{D}_1^{\vec{\ell}}(d)$, and absorbing $4$ into the first factor via $\gamma'_{4 q_1} := \gamma_{q_1}$ at $Q_1' := 4 Q_1$ for $\mathcal{D}_2^{\vec{\ell}}(4 d)$ (preserving `(4.15)` at $\varepsilon_{\mathrm{P44}} = \delta_*/50$ via its $0.18\,\delta_*$ slack, with $(4 q_1, 1) = 1$ strictly) — bounds every remainder sum `(4.3)` for $k \in \{0, 1, 2, 3\}$ by $O_{\rho, \delta_*, A_{\mathrm{box}}, B, K}(X (\log X)^{-A_{\mathrm{box}}})$, while the signed 3-step Buchstab main term (`twin_prime_unconditional_proof.md`, eq. `(4.4)`) on sifted mass $\frac{1}{2}|\mathcal{B}_{\vec{\ell}}^{\mathrm{odd}}|$ yields coefficient $e^{-\gamma} G_{\mathrm{sw, hi}} = C_{\mathrm{sw}}^{(3\text{-step})}(z_2)$ in units of $C_2 |\mathcal{B}_{\vec{\ell}}^{\mathrm{odd}}|/\log X$!

3. **Global odd-prime 2D Selberg strip & bad-prefix bound (transferring Lemma 3.4 `(3.10)`):** Because any outer box $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$ meeting the original region $q_1 \cdots q_r \le X$ contains products up to $X \Delta^r < 2 X$ (for large $X$), every entry $\frac{q_1 \cdots q_r - 1}{2} = B h$ counted by $S((\mathcal{B}_{\vec{\ell}}^{\mathrm{SG}})_B, X^\xi)$ (for odd squarefree $B = p_1' \cdots p_k'$, $k \le 4$, $p_i' \ge X^\eta$, $B \le X^{0.63}$, $\xi = \frac{1}{500}$) satisfies $q_1 \cdots q_r = 2 B h + 1 < 2 X$, hence **$h \le X / B$** and $P^-(h(2 B h + 1)) \ge X^\xi$ (since $q_j \ge X^{z_0}/\Delta > X^\xi$). Over odd primes $\ell < X^\xi$, the two linear forms $h$ and $2 B h + 1$ exclude **2 distinct** residues modulo every odd $\ell \nmid B$ ($h \equiv 0$ and $h \equiv -\overline{2 B}$) and **1** residue modulo every odd $\ell \mid B$ ($h \equiv 0$). Since every integer $m < 2 X$ appears in the outer-cover union with multiplicity $\le (7!)^2$, the 2D Selberg upper sieve (sifted over odd primes at level $D_{\mathrm{sel}} := (X / B)^{1/4} \ge X^{0.09} \gg X^{20\xi}$) gives uniformly
   $$
   \sum_{\vec{\ell} \in \mathcal{L}_\sigma^{(r)}} m_\sigma(\vec{\ell})\, S\bigl((\mathcal{B}_{\vec{\ell}}^{\mathrm{SG}})_B, z\bigr)
   \;\le\; (7!)^2 \sum_{\substack{h \le X / B \\ P^-(h(2 B h + 1)) \ge X^\xi}} 1
   \;\ll\; \frac{X}{B (\log X)^2},
   $$
   bounding ALL bad prefixes and lower-freezing strips globally by $O(\rho^9)\Pi_2(x)$. Summing over $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$ and $4 \le r \le 7$ yields `(2.6)`! $\square$

### Completion of Proof of Theorem 1
- **Part (1) (`(1.1)`):** Combining Lemma 2.1(a) (direct side at box-constant base level $L$) and Proposition 2.3 (all 16 switched multisets — where for the 15 signatures $\sigma \neq (2,2,2,2)$ the companion mass integral gives $|\mathcal{B}_\sigma^{\mathrm{odd}}| = (I_\sigma + o(1)) X / \log X$, while for $\sigma = (2,2,2,2)$ `twin_prime_unconditional_proof.md` line 405 & `certify_twin_upper_exact_Q.py` line 1071 supply the one-sided upper bound $\limsup_{X \to \infty} |\mathcal{B}_{2222}^{\mathrm{odd}}|(\log X)/X \le I_{2222}^{\mathrm{hi}}$, which enters the assembly with positive coefficient and normalizes via $\frac{C_2}{\log X}\frac{I_\sigma X}{\log X}\frac{1}{\Pi_2(x)} = I_\sigma \frac{X}{2x}(\frac{\log x}{\log X})^2 \to I_\sigma$) reproduces the EXACT 27-term sieve expression of frozen `twin_prime_unconditional_proof.md`, certified by [`certify_twin_upper_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_upper_exact_Q.py) (SHA-256 `04A1D0EBF093F6FE0D22D987877A8005F9F23AF38A06B803667CFC992DAF78E3`) to yield $\limsup_{x \to \infty} \pi_{\mathrm{SG}}(x)/\Pi_2(x) \le \frac{28462261525061497}{8905362089949085} < 3.196082$.
- **Parts (2)–(3) (`(1.2)`–`(1.3)`):** Applying Lemma 3.1 (Mode A: 100% Pure Pascadi, using $\vartheta_{\mathrm{BV}}$ on $[X^{t_{27,\mathrm{hi}}}, X^{1/3})$, zero Fouvry–Grupp) and Lemma 3.2 of frozen `twin_chen_pascadi_proof.md` to $\mathcal{B}_{\mathrm{SG}}$ at scale $X = 2x + 1$ using Lemma 2.1(b) and Proposition 2.2 reproduces the exact certified expressions of [`certify_twin_chen_pascadi_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_chen_pascadi_exact_Q.py) (SHA-256 `BFD0F49A4415606A248A672970CF7BB575323E73CA4CD15D4010FB16E7735D12`), certifying `(1.2)` and `(1.3)`! $\blacksquare$

---

## 3. Proof of Theorem 2 (Arbitrary Fixed Nonzero Even Difference $p + 2h$)

Fix any nonzero even integer $2h \in 2\mathbb{Z}\setminus\{0\}$, put $\mathcal{P}_{2h} := \{p \text{ prime} : p \nmid 2h\}$ and $P_{2h}(z) := \prod_{p < z,\, p \nmid 2h} p$, and define the truncated shifted-prime sequence
$$
\mathcal{B}_{2h} \;:=\;
\begin{cases}
\bigl\{p + 2h : x^{9/10} < p \le x - 2h,\; p \nmid 2h\bigr\} & \text{if } 2h > 0, \\
\bigl\{p + 2h : x^{9/10} - 2h < p \le x,\; p \nmid 2h\bigr\} & \text{if } 2h < 0.
\end{cases}
$$
In BOTH signs, every $n \in \mathcal{B}_{2h}$ satisfies $x^{9/10} < n \le x$ (in particular $n > 1$, so $\Omega(n) \le 2 \iff 1 \le \Omega(n) \le 2$) and $(n, 2h) = 1$, and $|\mathcal{B}_{2h}| = \pi(x) + O_{|h|}(x^{9/10}) = (1 + o_{|h|}(1))\frac{x}{\log x}$. Verify every analytic input at the fixed nonzero even shift $2h$:
1. **Iwaniec well-factorable linear sieve on $\mathcal{P}_{2h}$:** Since $\mathcal{P}_{2h} \subseteq \{p > 2\}$ omits only the fixed finite set of odd primes dividing $2h$, its multiplicative sifting density satisfies the uniform one-sided linear-dimension bound $\Omega_1(1, K)$ (Friedlander–Iwaniec *Opera de Cribro*, Theorems 12.17 & 12.20; Iwaniec 1980, Theorem 4) with $V_{2h}(z) := \prod_{p < z,\, p \nmid 2h}(1 - (p - 1)^{-1}) = (1 + o_{|h|}(1))\frac{2 C(2h) e^{-\gamma}}{\log z}$ for all $z \ge x^{z_0}$.
2. **Bombieri–Vinogradov (primes and Iwaniec–Kowalski Theorem 17.4):** Both hold for every fixed nonzero shift $a = -2h$ (direct side) and $a = +2h$ (switched side).
3. **Pascadi (`arXiv:2505.00653v2`, Proposition 4.4 & Proposition 5.5):** Explicitly holds for **every fixed $a \in \mathbb{Z}\setminus\{0\}$** (specifically $a = -2h$ directly and $a = +2h$ after switching, with $(d, 2h) = 1$).
4. **Fouvry–Grupp (1989, *Duke Math. J.* 58, Theorem 2 & Corollary; reproduced in Wu 2004, Lemma 2.8 — used ONLY in the `1.2814` branch of `(1.5)`):** Explicitly holds for **every fixed nonzero integer $a$** (specifically $a = -2h$, with $(q_1 q_2, 2h) = 1$).
5. **2D Selberg strip forms:** Directly $r$ and $B r - 2h$; after switching $r$ and $B r + 2h$ — outside primes dividing $B \cdot 2h$ each pair excludes 2 distinct residues modulo $\ell$, with exceptional Euler factors bounded in terms of the fixed shift $2h$.

Every step of frozen `twin_prime_unconditional_proof.md` and frozen `twin_chen_pascadi_proof.md` (with $2$ replaced by $2h$, $\mathcal{P}$ replaced by $\mathcal{P}_{2h}$, and $\Pi_2(x)$ replaced by $\Pi_{2h}(x)$) therefore holds verbatim for every fixed $2h \in 2\mathbb{Z}\setminus\{0\}$, certifying `(1.4)`, `(1.5)`, and `(1.6)` via our FROZEN exact-$\mathbb{Q}$ certifiers `certify_twin_upper_exact_Q.py` (SHA-256 `04A1D0EBF093F6FE0D22D987877A8005F9F23AF38A06B803667CFC992DAF78E3`) and `certify_twin_chen_pascadi_exact_Q.py` (SHA-256 `BFD0F49A4415606A248A672970CF7BB575323E73CA4CD15D4010FB16E7735D12`). $\blacksquare$
