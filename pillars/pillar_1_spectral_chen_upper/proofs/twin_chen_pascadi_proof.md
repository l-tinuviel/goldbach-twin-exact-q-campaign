# Unconditional Twin Prime Chen World Record ($\pi_{1,2}(x) \ge 1.2814\,\Pi_2(x)$) and Pure-Pascadi Rough-Semiprime Twin Primes Breaking $\alpha = \frac{3}{10}$ ($P^-(p + 2) \ge x^{0.301}$) in Pure Exact $\mathbb{Q}$

This document supplies the complete, self-contained analytic sieve proof connecting Pascadi's $\vartheta_{\max} = \frac{5}{8}$ equidistribution theorem (`arXiv:2505.00653v2`), Iwaniec's well-factorable linear sieve (with independent auxiliary parameter $\rho \to 0^+$), and our 100% pure exact-$\mathbb{Q}$ interval-enclosed certifier (with explicit fixed finite analytic margins $\delta = 10^{-6}$, $\varepsilon = 10\delta = 10^{-5}$ embedded directly into every level witness) to two unconditional breakthroughs toward the Twin Prime Conjecture:

- **Theorem 1 (Unconditional Twin Prime Chen Lower Bounds, Zero Chen Double Sieve):** Define $\Pi_2(x) := \frac{2 C_2 x}{(\log x)^2}$ where $C_2 := \prod_{p > 2}(1 - (p - 1)^{-2})$, and $\pi_{1,2}(x) := \#\{p \le x : p + 2 = P_2\}$. Then for all sufficiently large $x$:
  - **Part (a) — 100% Pure Pascadi + Half-Level Bombieri–Vinogradov (zero Fouvry–Grupp, zero beyond-half-level BFI dispersion, zero Chen double sieve):**
    $$
    \pi_{1,2}(x) \;\ge\; 1.1957\,\Pi_2(x) \qquad \left(\text{certified asymptotic constant } \ge \frac{1195750440622421}{10^{15}} > 1.195750\right),
    $$
    surpassing Cai (2002, `1.0974`), Wu (2004, Theorem 4, `1.104`), and Cai (2008, `1.123`, `1.13`) without any Fouvry–Grupp or beyond-half-level BFI dispersion input on $[x^{2/7}, x^{1/3}]$.
  - **Part (b) — World-Record Twin Prime Chen (Pascadi + Fouvry–Grupp 1989 *Duke Math. J.* 58, Thm 2 & Cor. on $[x^{2/7}, x^{1/3}]$, zero Chen double sieve):**
    $$
    \pi_{1,2}(x) \;\ge\; \mathbf{1.2814}\,\Pi_2(x) \qquad \left(\text{certified asymptotic constant } \ge \frac{1281487621860944}{10^{15}} > 1.281487\right),
    $$
    cleanly surpassing Runbo Li's record `1.2759` (*Mathematical Reports* **28(78)** (2026), 39–61; `arXiv:2405.05727v4`) via three new sieve refinements: (i) a self-contained Generalized 13-Term (Wu/Li 16-indexed) Weighted-Sieve Lemma (using residual-cofactor sifting) permitting an **arbitrary** pair-selection indicator $\Phi$ on $I_0 \times I_1$ and a **tunable** cutoff $t_c \in (\frac{1}{4}, \frac{2}{7}]$ (chosen at $t_c = \frac{277}{1000} < \frac{2}{7}$, trading $-2 S_7'$ against $-S_{9,10}'$ on $[t_c, \frac{2}{7}]$ while retaining Pascadi's $\vartheta(t_1) = \frac{2 - 3 t_1}{2}$ there), (ii) the Pascadi-adapted linear support $\Phi(p_2, p_1) = \mathbf{1}(p_2^2 p_1^5 < x^{2 - 4 k_1})$ on $p_1 \in [x^{1/4}, x^{t_c})$ (capturing the positive $S_5'$ mass where $f > 0$ while zeroing $S_{16}'$ outside it), and (iii) re-optimized sieve cutoffs $(k_1, k_2, t_c) = (\frac{877}{10000}, \frac{1515}{10000}, \frac{277}{1000})$.
- **Theorem 2 (Unconditional Rough-Semiprime Twin Primes Breaking $\alpha = \frac{3}{10}$ and Reaching $\alpha = \frac{301}{1000}$ — 100% Pure Pascadi):** Define $\pi_{1,2}(x;\, x^\alpha) := \#\{p \le x : p + 2 = P_2,\; P^-(p + 2) \ge x^\alpha\}$. Using **100% Pure Pascadi + Half-Level Bombieri–Vinogradov** (zero Fouvry–Grupp, zero beyond-half-level BFI dispersion, zero Chen double sieve), for all sufficiently large $x$:
  $$
  \begin{aligned}
  \pi_{1,2}\!\left(x;\, x^{2/7}\right) &\;\ge\; 0.2417\,\Pi_2(x), &\qquad
  \pi_{1,2}\!\left(x;\, x^{29/100}\right) &\;\ge\; 0.1733\,\Pi_2(x), \\
  \pi_{1,2}\!\left(x;\, x^{3/10}\right) &\;\ge\; \mathbf{0.0159}\,\Pi_2(x), &\qquad
  \pi_{1,2}\!\left(x;\, x^{301/1000}\right) &\;\ge\; \mathbf{0.0003}\,\Pi_2(x).
  \end{aligned}
  $$
  In particular, every sufficiently large $x$ yields $\gg \Pi_2(x)$ primes $p \le x$ for which $p + 2$ is either prime or a rough semiprime $q_1 q_2$ with $x^{0.301} \le q_1 \le q_2 \le x^{0.699}$, enabled by two new devices: (a) a **hybrid 1-step-to-$z_1$ + 2-step Buchstab upper bound** for $S(\mathcal{B}_p;\, p)$ on $[x^{31/200}, x^{1/4}]$ unlocking Pascadi's 3-variable level $\vartheta(t_1, t_2, t_3) \le \frac{5}{8}$ via an ordered monotone residual-weight specialization $\vartheta_{\mathrm{mon},\delta}(t_1, t_2; u)$, and (b) **pure-Pascadi Chen switching** $\frac{G_{\mathrm{sw}}}{e^\gamma}\frac{\omega((1 - t)/t)}{t^2}$ on $S(\mathcal{B}_p;\, p)$ for $t \in [0.279, \alpha]$, which beats both Bombieri–Vinogradov and Fouvry–Grupp on $[x^{2/7}, x^{0.301}]$ with zero external bilinear-dispersion input.

**Companion 100% Pure Exact-$\mathbb{Q}$ Certifier:**
- [`certify_twin_chen_pascadi_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_chen_pascadi_exact_Q.py)
- SHA-256: `BFD0F49A4415606A248A672970CF7BB575323E73CA4CD15D4010FB16E7735D12`
- Verified under `python -B -W error -O`: exit code `0` at `grid_scale=1` (`3.34s`), `grid_scale=2` (`19.36s`), and `grid_scale=3` (`60.06s`), zero warnings, AST verified (`0` float literals, `0` `float` names, `0` `assert` statements, `0` true-division `/` operators; stdlib only: `sys`, `time`, `fractions`).

---

## 1. Notation, Main Theorems, and Exact Order of Limits

Throughout, $x$ denotes a sufficiently large real parameter, $p, p_i, q, q_i$ denote primes, $\Omega(n)$ denotes the number of prime factors of $n$ counted with multiplicity, $P^-(n)$ and $P^+(n)$ denote the least and greatest prime factors of $n > 1$ (with $P^-(1) := +\infty$, $P^+(1) := 1$), and $P_2$ denotes a positive integer with $\Omega(n) \le 2$. Put
$$
C_2 \;:=\; \prod_{p > 2}\left(1 - \frac{1}{(p - 1)^2}\right), \qquad
\Pi_2(x) \;:=\; \frac{2 C_2\, x}{(\log x)^2}.
$$
(Note that Wu 2004, Cai 2008, and Runbo Li 2026 write $C_2^{\mathrm{Li}} := 2 \prod_{p > 2}(1 - (p - 1)^{-2}) = 2 C_2$, so their $\frac{C_2^{\mathrm{Li}} x}{(\log x)^2}$ coincides identically with our $\Pi_2(x)$.)

Define the truncated shifted-prime sequence
$$
\mathcal{B} \;:=\; \bigl\{p + 2 : x^{9/10} < p \le x - 2\bigr\}, \qquad
\mathcal{P} \;:=\; \{p : p > 2\}, \qquad
P(z) \;:=\; \prod_{\substack{p \in \mathcal{P} \\ p < z}} p.
$$
For any odd integer $d \ge 1$ and real $z \ge 2$, define $\mathcal{B}_d := \{n \in \mathcal{B} : d \mid n\}$ and the **residual-cofactor sifting function**
$$
S(\mathcal{B}_d;\, z) \;:=\; \#\bigl\{n \in \mathcal{B}_d : (n / d,\, P(z)) = 1\bigr\}.
\tag{1.0}
$$
(For any squarefree $n \in \mathcal{B}_d$, $(n/d, P(z)) = 1$ holds iff every prime factor of $n$ *other than the prime factors of $d$* is $\ge z$.) Notice that:
1. Every $n \in \mathcal{B}$ satisfies $x^{9/10} < n \le x$ and is odd (for $x^{9/10} \ge 2$).
2. Restricting from $p \le x$ to $x^{9/10} < p \le x - 2$ removes at most $x^{9/10} + 2 = o(\Pi_2(x))$ primes.
3. Every squarefree $n = q_1 q_2 q_3 \in \mathcal{B}$ ($q_1 < q_2 < q_3$ primes) satisfies BOTH $q_1 q_2^2 < q_1 q_2 q_3 \le x \implies q_2 < (x / q_1)^{1/2}$ AND $q_3 = n / (q_1 q_2) \ge n^{1/3} > x^{3/10} \implies q_1 q_2 q_3^2 = n q_3 > x^{6/5} > x \implies q_3 > (x / (q_1 q_2))^{1/2}$ unconditionally.
4. Every squarefree $n = q_1 q_2 \in \mathcal{B}$ with $q_1 < x^{1/3}$ satisfies $q_1 q_2^2 = n q_2 > x^{18/10} / q_1 > x^{22/15} > x \implies q_2 > (x / q_1)^{1/2}$ unconditionally (so no semiprime $q_1 q_2 \in \mathcal{B}$ with $q_1 < x^{1/3}$ ever enters any sum with cutoff $p_2 < (x/p_1)^{1/2}$).

### Fixed Exact-Rational Parameters and Order of Limits (Scale $Q = 10^6$)

Fix the exact rational sieve parameters (all exact integer multiples of $Q^{-1} = 10^{-6}$, independent of $x$ and $\rho$):
$$
z_0 := \frac{1}{500} = \frac{2000}{Q}, \qquad
z_{\mathrm{sw}} := \frac{1}{5} = \frac{200000}{Q}, \qquad
z_b := \frac{31}{200} = \frac{155000}{Q},
$$
$$
k_1 := \frac{877}{10000} = \frac{87700}{Q}, \qquad
k_2 := \frac{1515}{10000} = \frac{151500}{Q}, \qquad
t_{\mathrm{mid}} := \frac{1}{4} = \frac{250000}{Q}, \qquad
t_c := \frac{277}{1000} = \frac{277000}{Q},
$$
$$
t_{27,\mathrm{lo}} := \frac{285709}{Q} < \frac{2}{7} < \frac{285715}{Q} =: t_{27,\mathrm{hi}}, \qquad
t_{29} := \frac{29}{100} = \frac{290000}{Q}, \qquad
t_{13,\mathrm{hi}} := \frac{333334}{Q} > \frac{1}{3},
$$
and the **fixed finite equidistribution margins** embedded directly in every level function of the certifier:
$$
\delta \;:=\; \frac{\Delta_Q}{Q} \;=\; \frac{1}{10^6} \;<\; 10^{-5}, \qquad
\varepsilon \;:=\; 10\delta \;=\; \frac{10}{Q} \;=\; 10^{-5}, \qquad
\vartheta_{\mathrm{BV}} \;:=\; \frac{1}{2} - \varepsilon \;=\; \frac{499990}{Q}.
$$
**Auxiliary Iwaniec sieve parameter $\rho$ and order of limits:** Independently of the fixed grids and fixed $(\delta, \varepsilon) = (10^{-6}, 10^{-5})$, let $\rho \in (0, \delta / 100)$ denote the auxiliary parameter of Iwaniec's well-factorable linear sieve (with small-prime cutoff $D^{\rho^2}$ and geometric mesh $1 + \tau$, $\tau := \rho^9$, so $\rho^2 < 10^{-16} \ll \delta$), and in Theorem 1(b) let $\varepsilon' \in (0, 10^{-6})$ be the upper endpoint margin of Fouvry–Grupp `(C.3)`. Holding all grids, $(\delta, \varepsilon)$, $\rho$, and $\varepsilon'$ fixed, we prove as $x \to \infty$ that
$$
\frac{\pi_{1,2}(x)}{\Pi_2(x)} \;\ge\; c_{\mathrm{Pure}}^{(g)} - O(\rho) - o_{\rho}(1), \qquad
\frac{\pi_{1,2}(x)}{\Pi_2(x)} \;\ge\; c_{\mathrm{FG}}^{(g)} - O(\rho) - O(\varepsilon') - o_{\rho, \varepsilon'}(1),
$$
$$
\frac{\pi_{1,2}(x;\, x^\alpha)}{\Pi_2(x)} \;\ge\; c_\alpha^{(g)} - O(\rho) - o_\rho(1),
$$
where every $O(\rho)$ and $O(\varepsilon')$ implicit constant depends only on the fixed grids (never on $x$). Taking $\liminf_{x \to \infty}$ first and then sending $\rho \to 0^+$ (and $\varepsilon' \to 0^+$ in Theorem 1(b)) yields Theorems 1 and 2 with the exact 15-digit certified rational bounds!

### Statement of Main Theorems

**Theorem 1 (Unconditional Twin Prime Chen Lower Bounds).** *As $x \to \infty$:*
1. *(100% Pure Pascadi + Half-Level Bombieri–Vinogradov, zero Fouvry–Grupp, zero beyond-half-level BFI dispersion, zero double sieve):*
   $$
   \liminf_{x \to \infty} \frac{\pi_{1,2}(x)}{\Pi_2(x)} \;\ge\; c_{\mathrm{Pure}}^{(3)} \;:=\; \frac{1195750440622421}{10^{15}} \;>\; 1.195750.
   \tag{1.1}
   $$
   *In particular, $\pi_{1,2}(x) \ge 1.1957\,\Pi_2(x)$ for all sufficiently large $x$.*
2. *(Pascadi + Fouvry–Grupp 1989 *Duke Math. J.* 58, Thm 2 & Cor. on $[x^{t_{27,\mathrm{hi}}}, x^{1/3})$, zero double sieve):*
   $$
   \liminf_{x \to \infty} \frac{\pi_{1,2}(x)}{\Pi_2(x)} \;\ge\; c_{\mathrm{FG}}^{(3)} \;:=\; \frac{1281487621860944}{10^{15}} \;>\; 1.281487.
   \tag{1.2}
   $$
   *In particular, $\pi_{1,2}(x) \ge \mathbf{1.2814}\,\Pi_2(x)$ for all sufficiently large $x$.*

*(At `grid_scale=2` (`19.36s`), the exact-$\mathbb{Q}$ certifier already proves $c_{\mathrm{Pure}}^{(2)} > 1.192564$ and $c_{\mathrm{FG}}^{(2)} > 1.278316 > 1.2759$; at `grid_scale=1` (`3.34s`), $c_{\mathrm{Pure}}^{(1)} > 1.183060$ and $c_{\mathrm{FG}}^{(1)} > 1.268859$.)*

**Theorem 2 (Unconditional Pure-Pascadi Rough-Semiprime Twin Primes Breaking $\alpha = \frac{3}{10}$).** *Using ONLY Pascadi (`arXiv:2505.00653v2`), Half-Level Bombieri–Vinogradov, and Iwaniec's linear sieve (zero Fouvry–Grupp, zero beyond-half-level BFI dispersion, zero double sieve), as $x \to \infty$:*
$$
\begin{aligned}
\liminf_{x \to \infty} \frac{\pi_{1,2}(x;\, x^{2/7})}{\Pi_2(x)} &\;\ge\; \liminf_{x \to \infty} \frac{\pi_{1,2}(x;\, x^{285715/10^6})}{\Pi_2(x)} \;\ge\; \frac{241752629199388}{10^{15}} \;>\; 0.241752, \\
\liminf_{x \to \infty} \frac{\pi_{1,2}(x;\, x^{29/100})}{\Pi_2(x)} &\;\ge\; \frac{173331072704006}{10^{15}} \;>\; 0.173331, \\
\liminf_{x \to \infty} \frac{\pi_{1,2}(x;\, x^{3/10})}{\Pi_2(x)} &\;\ge\; \frac{15911720255757}{10^{15}} \;>\; 0.015911, \\
\liminf_{x \to \infty} \frac{\pi_{1,2}(x;\, x^{301/1000})}{\Pi_2(x)} &\;\ge\; \frac{336442256518}{10^{15}} \;>\; 0.000336.
\end{aligned}
\tag{1.3}
$$
*In particular, for all sufficiently large $x$, $\pi_{1,2}(x;\, x^{3/10}) \ge 0.0159\,\Pi_2(x)$ and $\pi_{1,2}(x;\, x^{301/1000}) \ge 0.0003\,\Pi_2(x)$.* *(At `grid_scale=2` (`19.36s`), $\alpha = \frac{3}{10}$ is already certified with $> 0.010934\,\Pi_2(x)$.)*

---

## 2. Published Analytic Inputs and Self-Contained Distribution & Sieve Lemmas

We import the following published results:

- **(I1) Bombieri–Vinogradov Theorem for Primes (1965) and for Bilinear Convolutions (Bombieri–Friedlander–Iwaniec 1986, *Acta Math.* 156, Theorem 0; Iwaniec–Kowalski, *Analytic Number Theory*, Theorem 17.4):**
  1. *(Primes):* For every $\varepsilon > 0$, $A > 0$, and fixed nonzero integer $a$, uniformly over $1$-bounded complex sequences $\lambda(d)$ supported on $(d, a) = 1$, $d \le x^{1/2 - \varepsilon}$,
     $$
     \sum_{\substack{d \le x^{1/2 - \varepsilon} \\ (d, a) = 1}} \lambda(d) \left(\pi(x;\, d, a) - \frac{\operatorname{li}(x)}{\varphi(d)}\right) \;\ll_{a, \varepsilon, A}\; \frac{x}{(\log x)^A}.
     $$
  2. *(Bilinear convolutions, Iwaniec–Kowalski Theorem 17.4):* For every $\varepsilon, \eta, A > 0$, fixed nonzero $a$, $M N \asymp y$ with $y^\eta \le N \le y^{1/2}$, any $1$-bounded $(\alpha_n)_{n \sim N}$ obeying the Siegel–Walfisz condition (Pascadi Definition 4.3), any $1$-bounded $(\beta_m)_{m \sim M}$, and any $1$-bounded sequence $\lambda(d)$ supported on $(d, a) = 1$, $d \le y^{1/2 - \varepsilon}$ (with **no** factorization restriction on $d$),
     $$
     \sum_{\substack{d \le y^{1/2 - \varepsilon} \\ (d, a) = 1}} \lambda(d) \sum_{\substack{n \sim N,\; m \sim M}} \alpha_n \beta_m \left(\mathbf{1}_{m n \equiv a \pmod d} - \frac{\mathbf{1}_{(m n, d) = 1}}{\varphi(d)}\right) \;\ll_{a, \varepsilon, \eta, A}\; \frac{y}{(\log y)^A}.
     \tag{2.0}
     $$
- **(I2) Pascadi (`arXiv:2505.00653v2`, 2025, Proposition 4.4, Lemma 5.6, Lemma 5.7, Lemma 5.8, Proposition 5.5, Proposition 5.9, and Theorem 5.4):** Let $\mathcal{D}^{\mathrm{well}}(D) := \{d = p_1 \cdots p_r : p_1 \ge \cdots \ge p_r,\; p_1 \cdots p_{m-1} p_m^2 \le D \;\forall m \le r\}$ and $\mathbf{D}_r^{\mathrm{well}}(D) := \{(D_1, \dots, D_r) \in \mathbb{R}^r : D_1 \ge \cdots \ge D_r \ge 1,\; D_1 \cdots D_{m-1} D_m^2 \le D \;\forall m \le r\}$, and define the corresponding **exponent-coordinate** well-factorable region
  $$
  \mathbf{E}_r^{\mathrm{well}}(\vartheta) \;:=\; \Bigl\{(t_1, \dots, t_r) \in \mathbb{R}^r \;:\; t_1 \ge \cdots \ge t_r \ge 0,\;\; \sum_{i=1}^{m-1} t_i + 2 t_m \le \vartheta \;\;\forall\, 1 \le m \le r\Bigr\}
  $$
  (so $(x^{t_1}, \dots, x^{t_r}) \in \mathbf{D}_r^{\mathrm{well}}(x^\vartheta) \iff (t_1, \dots, t_r) \in \mathbf{E}_r^{\mathrm{well}}(\vartheta)$). For $t \ge 0$ and $\frac{1}{4} \ge t_1 \ge t_2 \ge t_3 \ge 0$, define
  $$
  \vartheta(t) \;:=\; \min\!\left(\frac{1 + t}{2},\; \frac{2 - 3 t}{2}\right),
  \tag{2.1}
  $$
  $$
  \begin{aligned}
  \vartheta_\delta(t_1, t_2, t_3) \;:=\; \max\Bigl\{&\vartheta(t_1),\; \vartheta(t_2),\; \vartheta(t_1 + t_2),\; \vartheta(t_1 + t_2 + t_3),\; w_\delta(t_1, t_2, t_3),\; w_\delta(t_2, t_1, t_3), \\
  &\psi_\delta\bigl(\vartheta(t_1 + t_3),\, t_1 + 2 t_2 + t_3\bigr),\; \psi_\delta\bigl(\vartheta(t_2 + t_3),\, 2 t_1 + t_2 + t_3\bigr)\Bigr\},
  \end{aligned}
  \tag{2.2}
  $$
  where $\psi_\delta(u, v) := u\,\mathbbm{1}_{u \ge v + 2\delta}$ and $w_\delta(t_1, t_2, t_3) := \psi_\delta\bigl(\min\{\frac{5 - 3 t_3}{8},\, 1 - 2 t_2 - 2\delta\},\; \frac{1 + t_1}{2}\bigr)$.
  - **(I2a) Triply-well-factorable convolution estimate (Pascadi Proposition 4.4):** For fixed $a \in \mathbb{Z}\setminus\{0\}$, $A, \delta' > 0$, $M N \asymp y$, and $Q_1, Q_2, Q_3 \gg 1$ obeying
    $$
    Q_1 \le \frac{N}{y^{\delta'}}, \qquad N^2 Q_2 Q_3^2 \le y^{1 - 15\delta'}, \qquad N^2 Q_2^5 Q_3^2 \le y^{2 - 40\delta'},
    \tag{2.3a}
    $$
    for any $1$-bounded $(\alpha_n)_{n \sim N}, (\beta_m)_{m \sim M}$ with $\alpha_n$ supported on $P^-(n) \ge y^{1/(\log\log y)^3}$ and obeying Siegel–Walfisz, and any $1$-bounded $(\gamma_{q_1}), (\lambda_{q_2}), (\nu_{q_3})$ supported on $(q_i, a) = 1$,
    $$
    \sum_{q_1 \sim Q_1}\sum_{q_2 \sim Q_2}\sum_{q_3 \sim Q_3} \gamma_{q_1}\lambda_{q_2}\nu_{q_3} \sum_{n \sim N}\sum_{m \sim M} \alpha_n \beta_m \left(\mathbf{1}_{m n \equiv a \pmod{q_1 q_2 q_3}} - \frac{\mathbf{1}_{(m n, q_1 q_2 q_3) = 1}}{\varphi(q_1 q_2 q_3)}\right) \;\ll_{\delta', A, a}\; \frac{y}{(\log y)^A}.
    \tag{2.3b}
    $$
  - **(I2b) Well-factorable 3-factorization (Pascadi Proposition 5.5, Lemma 5.8, Proposition 5.9):** For $0 < \delta < 10^{-5}$, $1 \le D = y^{\vartheta_0}$, $y^{2\delta} \le N \le y^{1/3 + \delta}$, and $d = p_1 \cdots p_r \in \mathcal{D}^{\mathrm{well}}(D)$ ($p_1 \ge \cdots \ge p_r$, $p_i = y^{t_i}$), there exists a factorization $d = d_1 d_2 d_3$ obeying
    $$
    d_1 \le N y^{-\delta}, \qquad N^2 d_2 d_3^2 \le y^{1 - \delta}, \qquad N^2 d_2^5 d_3^2 \le y^{2 - \delta}
    \tag{2.3c}
    $$
    whenever $\vartheta_0 \le \vartheta(t_1) - 2\delta$, and moreover whenever $t_1 \le \frac{1}{4}$, $r \ge 3$, and $\vartheta_0 \le \vartheta_\delta(t_1, t_2, t_3) - 2\delta$. (Choosing $\delta' := \delta / 50$ converts `(2.3c)` into `(2.3a)` on dyadic ranges of $d_1, d_2, d_3$.)
- **(I3) Iwaniec's Well-Factorable Linear Sieve (1980, *Acta Arith.* 37, 307–320; Friedlander–Iwaniec *Opera de Cribro*, Theorem 12.17; Maynard `arXiv:2006.07088`, §5 / `arXiv:2006.06572`, §9; Lichtman `arXiv:2109.02851`, Theorem 2.10, Lemma 5.3 & §5.1 eq. (5.15)) and Buchstab's Rough-Number Asymptotic:** For any small auxiliary parameter $\rho > 0$ ($\tau := \rho^9$, $\upsilon := \rho^2$) and level $D_{\mathrm{res}} \ge z \ge 2$ ($s := \frac{\log D_{\mathrm{res}}}{\log z}$), Iwaniec's well-factorable sieve produces upper/lower sieve weights $\tilde{\lambda}_c^{\pm} = \tilde{\lambda}_c^{\pm}(D_{\mathrm{res}}, z; \rho)$ supported on $c \mid P(z)$ with enlarged convolution support $c \le D_{\mathrm{res}}^{1 + \tau + \rho}$ (alternatively, one may apply the construction at internal level $D_{\mathrm{res}}^{1/(1 + \tau + \rho)}$ to keep $c \le D_{\mathrm{res}}$ at main-term cost $O(\rho)$; we track the enlarged support $D_{\mathrm{res}}^{1 + \tau + \rho}$ directly against our $\delta \gg \rho$ distribution slack below), such that:
  1. *(Main-term accuracy):* For any sifted sequence $\mathcal{C}$ of mass $X$ with multiplicative density $\frac{1}{\varphi(c)}$ on odd squarefree $c$, the main terms satisfy
     $$
     \sum_{c \mid P(z)} \frac{\tilde{\lambda}_c^+}{\varphi(c)} \;\le\; V(z)\bigl(F(s) + O(\rho)\bigr), \qquad
     \sum_{c \mid P(z)} \frac{\tilde{\lambda}_c^-}{\varphi(c)} \;\ge\; V(z)\bigl(f(s) - O(\rho)\bigr),
     $$
     where $V(z) = \prod_{2 < p < z}(1 - (p - 1)^{-1}) = (1 + o(1))\frac{2 C_2 e^{-\gamma}}{\log z}$ (for $z \to \infty$), $F(s), f(s)$ are the linear-sieve functions ($s F(s) = 2 e^\gamma$ on $0 < s \le 3$, $f(s) := 0$ for all $s \le 2$ including $s \le 0$, $s f(s) = 2 e^\gamma \log(s - 1)$ on $2 \le s \le 4$, $(s F(s))' = f(s - 1)$ for $s > 3$, $(s f(s))' = F(s - 1)$ for $s > 4$, $F$ strictly decreasing on $(0, \infty)$, $f$ nondecreasing on $\mathbb{R}$ and strictly increasing on $[2, \infty)$, $0 \le f(s) \le 1 \le F(s)$).
  2. *(Box-weight + small-prime structure):* $\tilde{\lambda}_c^{\pm}$ is a linear combination of $O_\rho(1)$ signed convolutions of the form $\tilde{\lambda}_{c_1, \vec{Q}}^{\pm} * \gamma_{c_2}$ where $c_1 = q_1 \cdots q_k$ runs over a prime box $Q_j < q_j \le Q_j^{1 + \tau}$ ($Q_j \ge D_{\mathrm{res}}^{\rho^2}$) with $(Q_1, \dots, Q_k) \in \mathbf{D}_k^{\mathrm{well}}(D_{\mathrm{res}})$ (so $c_1 \le D_{\mathrm{res}}^{1 + \tau}$), and $\gamma_{c_2}$ is a $1$-bounded weight supported on $D_{\mathrm{res}}^{\rho^2}$-smooth integers $c_2 \le D_{\mathrm{res}}^{\rho}$ (Lichtman `arXiv:2109.02851`, Lemma 5.3 & eq. (5.15)). Attaching $c_2 \le y^\rho$ to the first factor $d_1$ in `(2.3c)` replaces $d_1$ by $d_1' := d_1 c_2 \le N y^{-\delta + \rho} \le N y^{-\delta'}$ (since $\delta' = \delta / 50$ and $\rho < \delta / 100$) while leaving the second and third inequalities of `(2.3a)` strictly unchanged!
  3. *(Buchstab's function):* $\omega(u)$ satisfies $u\omega(u) = 1$ ($1 \le u \le 2$), $(u\omega(u))' = \omega(u - 1)$ ($u > 2$), and $\sum_{n \le y,\, P^-(n) \ge y^{1/u}} 1 = (1 + o(1))\frac{y\,\omega(u)}{\log(y^{1/u})}$ uniformly on every compact interval $[1 + \eta, U] \subset (1, \infty)$ (with the trivial upper bound $\le \pi(y) + 1 \le (1 + o(1))\frac{y\,\omega(1)}{\log y}$ at $u = 1$).
- **(I4) Fouvry & Grupp (1989, *Duke Math. J.* 58, 731–748, Theorem 2 & Corollary; reproduced as Wu 2004, *Acta Arith.* 114, Lemma 2.8) — USED ONLY IN THEOREM 1(b):** Let $\lambda$ be a well-factorable function of level $Q_1$ and order $k$, $|\xi(q_2)| \le \log x$ supported on $q_2 \le Q_2$, and $\Lambda$ the von Mangoldt function. Then for fixed $a = -2$, any $\varepsilon, \varepsilon' > 0$, and any $A > 0$,
  $$
  \sum_{(q_1 q_2, 2) = 1} \lambda(q_1)\,\xi(q_2)\left(\pi(x;\, q_1 q_2, -2) - \frac{\operatorname{li}(x)}{\varphi(q_1 q_2)}\right) \;\ll_{\varepsilon, \varepsilon', k, A}\; \frac{x}{(\log x)^A}
  $$
  whenever either:
  - **(C.2)** $Q_2 \ge Q_1$ and $Q_1 Q_2^6 \le x^{2 - \varepsilon}$ (giving total modulus $Q_1 Q_2 = x^{2 - 5t - \varepsilon}$ for $Q_2 = x^t$ with $t \in (\frac{2}{7}, \frac{29}{100}]$); or
  - **(C.3)** $\xi = \Lambda$, $Q_1 Q_2 \le x^{11/20 - \varepsilon}$, and $Q_2 \le x^{1/3 - \varepsilon'}$ (giving total modulus $Q_1 Q_2 = x^{11/20 - \varepsilon}$ for primes $p \sim x^t$ with $t \in [\frac{29}{100}, \frac{1}{3} - \varepsilon']$).

### Lemma 2.1 (Ordered Residual-Weight Transfer and Monotone Specialization $\vartheta_{\mathrm{mon},\delta}(t_1, t_2; u)$)

*Fix $\delta = 10^{-6}$, $\varepsilon = 10\delta = 10^{-5}$, and $\rho \in (0, \delta / 100)$ ($\tau = \rho^9$). For $t_1 \ge t_2 \ge 0$ and any real $u \ge 0$, define*
$$
\vartheta_{\mathrm{mon},\delta}(t_1, t_2;\, u) \;:=\;
\begin{cases}
\vartheta(t_1) & \text{if } t_1 > \frac{1}{4}, \\
\max\bigl\{\vartheta(t_1),\; \vartheta(t_2),\; \vartheta(t_1 + t_2),\; w_\delta(t_1, t_2, u),\; w_\delta(t_2, t_1, u)\bigr\} & \text{if } t_1 \le \frac{1}{4}.
\end{cases}
\tag{2.4}
$$
*(Note that $w_\delta(t_1, t_2, u)$ is non-increasing in $u \ge 0$, so whenever $t_1 \le \frac{1}{4}$ and $0 \le t_3 \le \min(t_2, u_{\mathrm{hi}})$, we have $\vartheta_{\mathrm{mon},\delta}(t_1, t_2; u_{\mathrm{hi}}) \le \vartheta_{\mathrm{mon},\delta}(t_1, t_2; t_3) \le \vartheta_\delta(t_1, t_2, t_3)$ directly!)*
1. *(Ordered residual-weight 3-factorization):* Let $r \in \{1, 2, 3, 4\}$, $b = p_1 \cdots p_r \in \mathcal{D}^{\mathrm{well}}(D)$ ($p_1 \ge \cdots \ge p_r$, $p_i = y^{t_i}$), and let $c = c_1 c_2 \in \mathcal{D}^{\mathrm{well}}(D / b)$ satisfy $P^+(c) \le y^u$ and **$P^+(c) \le p_r$** (so $(c, b) = 1$ whenever $c \mid P(p_r)$). Then $d := b c \in \mathcal{D}^{\mathrm{well}}(D)$, and for each $N \in [y^{2\delta}, y^{1/3 + \delta}]$, there exists a factorization $d = d_1 d_2 d_3$ obeying `(2.3c)` whenever $D = y^{\vartheta_0}$ satisfies:
   - ($r = 1$): $\vartheta_0 \le \vartheta(t_1) - 2\delta$; or, if $t_1 \le \frac{1}{4}$ and $P^+(c) \le y^{b_2} \le p_1$, $\vartheta_0 \le \inf_{t_2 \in [0, b_2]} \vartheta_{\mathrm{mon},\delta}(t_1, t_2;\, b_2) - 2\delta$ (if $c = 1$ or $c$ is prime, the proof below places $d_2$ directly via $r = 1$ or $r = 2$ with empty residual; if $\Omega(c) \ge 2$, the largest two primes of $c$ satisfy $0 \le t_3 \le t_2 \le b_2$, giving $\vartheta_{\mathrm{mon},\delta}(t_1, t_2; b_2) \le \vartheta_{\mathrm{mon},\delta}(t_1, t_2; t_3) \le \vartheta_\delta(t_1, t_2, t_3)$ directly);
   - ($r = 2$, $P^+(c) \le p_2$ pointwise and $P^+(c) \le y^{u_{\mathrm{hi}}}$): $\vartheta_0 \le \vartheta_{\mathrm{mon},\delta}(t_1, t_2;\, u_{\mathrm{hi}}) - 2\delta$ (since when $t_1 \le \frac{1}{4}$ and $c > 1$, the actual third prime exponent satisfies $0 \le t_3 \le \min(t_2, u_{\mathrm{hi}})$, giving $\vartheta_{\mathrm{mon},\delta}(t_1, t_2; u_{\mathrm{hi}}) \le \vartheta_{\mathrm{mon},\delta}(t_1, t_2; t_3) \le \vartheta_\delta(t_1, t_2, t_3)$ directly; when $t_1 > \frac{1}{4}$, `(2.4)` equals $\vartheta(t_1)$);
   - ($r \in \{3, 4\}$): $\vartheta_0 \le \vartheta_\delta(t_1, t_2, t_3) - 2\delta$ when $t_1 \le \frac{1}{4}$, and $\vartheta_0 \le \vartheta(t_1) - 2\delta$ when $t_1 > \frac{1}{4}$.
2. *(Residual-weight equidistribution for $\mathcal{B}_b$ with Iwaniec parameter $\rho$):* Fix $r \in \{1, 2, 3, 4\}$ and a box $\mathbf{B} = \prod_{i=1}^r [x^{a_i}, x^{b_i}]$ with $z_0 \le a_i \le b_i$ ($z_0 = \frac{1}{500}$, $b_1 \ge \dots \ge b_r$; note the formal $t_2 = 0$ clause in Part 1 still applies to an unnamed residual prime in the level formula). Let $W$ be a uniform **raw** Pascadi witness of Part 1 on $\mathbf{B}$ (i.e., $W \le \vartheta(t_1)$, $\vartheta_{\mathrm{mon},\delta}(t_1, t_2; u_{\mathrm{hi}})$, or $\vartheta_\delta(t_1, t_2, t_3)$ as applicable across $\mathbf{B}$), and set the effective level $\vartheta_{\mathrm{eff}} := W - \varepsilon = W - 10\delta$ (leaving reserve $8\delta$ below Part 1's $W - 2\delta$ threshold!) with $(b_1, \dots, b_r) \in \mathbf{E}_r^{\mathrm{well}}(\vartheta_{\mathrm{eff}} - 2\delta)$. Restrict to strictly ordered distinct odd named primes $p_1 > \dots > p_r$ with $(p_1, \dots, p_r) \in \mathbf{B}$ (so $b = p_1 \cdots p_r$ is squarefree). Let $\tilde{\lambda}_c^{\pm}(D_{\mathrm{res}}, z; \rho)$ be Iwaniec's well-factorable weights of fixed residual level $D_{\mathrm{res}} \le x^{\vartheta_{\mathrm{eff}}} / \sup_{\mathbf{B}}(p_1 \cdots p_r)$ and fixed cutoff $z \le x^{a_r}$ (so $P^+(c) < z \le p_r$, $(c, b) = 1$, $c \mid P(z)$ is squarefree, and $c = c_1 c_2$ with $c_1 \le D_{\mathrm{res}}^{1 + \tau}$, $c_2 \le D_{\mathrm{res}}^\rho$ as in **(I3)(2)**). Then for every $A > 0$,
   $$
   \sum_{\substack{(p_1, \dots, p_r) \in \mathbf{B} \\ p_1 > \dots > p_r,\; (b, 2) = 1}} \sum_{\substack{c \le D_{\mathrm{res}}^{1 + \tau + \rho} \\ c \mid P(z),\; (c, 2) = 1}} \tilde{\lambda}_c^{\pm}(D_{\mathrm{res}}, z; \rho) \left(\pi(x;\, b c, -2) - \frac{\pi(x)}{\varphi(b c)}\right) \;\ll_{A, \delta, \rho}\; \frac{x}{(\log x)^A}.
   \tag{2.5a}
   $$
   *(Sifted-count transfer and fine-interval varying-level $K_1$-integration for a moving cutoff $z = p_r$ with $a_r \ge z_0 = \frac{1}{500}$: partition $[x^{a_r}, x^{b_r}]$ into pairwise disjoint fine subintervals $J_{m_r} \cap [x^{a_r}, x^{b_r}]$ using the common geometric mesh $J_m = (M_m, M_m^{1+\tau}]$ below—retaining line 220's convention of clipping the lowest interval to include $x^{a_r}$—with infimum $P_r := \max(x^{a_r}, M_{m_r}) \ge x^{z_0}$ and supremum $T_r := \min(M_{m_r}^{1+\tau}, x^{b_r}) \le P_r^{1+\tau}$, and apply `(2.5a)` separately to each disjoint restricted sub-box $\mathbf{B}' := \mathbf{B} \cap \{p_r \in J_{m_r}\}$ with fixed cutoff $z := P_r = \inf_{\mathbf{B}'} p_r$ and fixed residual level $D_{\mathrm{res}}(m_r) := x^{\vartheta_{\mathrm{eff}} - b_1 - \dots - b_{r-1}} / T_r \le x^{\vartheta_{\mathrm{eff}}} / \sup_{\mathbf{B}'}(p_1 \cdots p_r)$! Both hypotheses of `(2.5a)` then hold literally on each $\mathbf{B}'$ with zero overlap at internal mesh endpoints, and for every $p_r = x^{t_r} \in J_{m_r} \cap [x^{a_r}, x^{b_r}]$ the upper-sieve argument obeys $s(m_r) := \frac{\log D_{\mathrm{res}}(m_r)}{\log P_r} \ge \frac{\vartheta_{\mathrm{eff}} - b_1 - \dots - b_{r-1} - t_r}{t_r} - \tau = s_{\mathrm{code}}(t_r) - \rho^9$. On the tiny boundary strip $s_{\mathrm{code}}(t_r) \in [1, 1 + 2\rho^9)$ of width $O(\rho^9)$, we use the pure-switching upper bound $G_{\mathrm{sw}}\omega = O_{z_0}(1)$ (contributing $O_{z_0}(\rho^9)\,\Pi_2(x)$); on $s_{\mathrm{code}}(t_r) \ge 1 + 2\rho^9$, we have $s(m_r) > 1$ strictly, and since $F$ is Lipschitz on $[1, \infty)$ ($|F'(s)| \le 2 e^\gamma$), $F(s(m_r)) \le F(s_{\mathrm{code}}(t_r)) + 2 e^\gamma \rho^9$, matching the certifier's exact `K1_bounds` integral over $t_r$ up to $O_{z_0}(\rho^9)\,\Pi_2(x)$! Likewise $1/\log P_r \le (1 + \tau)/\log p_r$ adds $O(\rho^9)\,\Pi_2(x)$ in upper bounds, while in lower bounds $0 \le S(\mathcal{B}_b; P_r) - S(\mathcal{B}_b; p_r) \le \sum_{P_r \le q < p_r} S(\mathcal{B}_{b q}; x^{z_0})$ contributes $O(\rho^9)\,\Pi_2(x)$ by the 2D upper sieve!)*

*Proof.*
1. Write $c = q_1 \cdots q_k$ ($q_1 \ge \cdots \ge q_k$). Since $P^+(c) \le p_r$, the primes of $d = b c$ are ordered $p_1 \ge \cdots \ge p_r \ge q_1 \ge \cdots \ge q_k$. For $1 \le j \le r$, $p_1 \cdots p_{j-1} p_j^2 \le D$ since $b \in \mathcal{D}^{\mathrm{well}}(D)$; for $1 \le i \le k$, $p_1 \cdots p_r q_1 \cdots q_{i-1} q_i^2 = b(q_1 \cdots q_{i-1} q_i^2) \le b(D/b) = D$ since $c \in \mathcal{D}^{\mathrm{well}}(D/b)$. Hence $d \in \mathcal{D}^{\mathrm{well}}(D)$.
   - For $r = 1$ with $\vartheta_0 \le \vartheta(t_1) - 2\delta$, or $r \in \{3, 4\}$ with $t_1 > \frac{1}{4}$: Pascadi Proposition 5.5 applies directly to $d \in \mathcal{D}^{\mathrm{well}}(D)$.
   - For $r = 1$ with $t_1 \le \frac{1}{4}$ and $P^+(c) \le y^{b_2} \le p_1$: if $c = 1$, $d = p_1 \le y^{1/4}$ is placed via $d_2 = p_1$ (Prop. 5.9(i) if $p_1 \ge y^v$) or $(d_1, d_2, d_3) = (1, p_1, 1)$ (Lemma 5.8 if $p_1 \le y^v$); if $c > 1$, let $q_1 = y^{t_2} \le y^{b_2}$ be the largest prime of $c$, reducing to $r = 2$ with $P^+(c/q_1) \le q_1 = y^{t_2}$ (and since $t_2 \le b_2$ and $w_\delta$ is non-increasing in its third argument, $\vartheta_{\mathrm{mon},\delta}(t_1, t_2; t_2)$ is bounded below by the box formula at $u = b_2$).
   - For $r = 2$ ($p_1 \ge p_2 \ge P^+(c)$ pointwise, $P^+(c) \le y^u$): if $t_1 > \frac{1}{4}$, then $\vartheta_{\mathrm{mon},\delta}(t_1, t_2; \min(t_2, u)) = \vartheta(t_1)$, so the one-prime clause of Pascadi Proposition 5.5 applies directly to $d \in \mathcal{D}^{\mathrm{well}}(D)$ whether $c = 1$ or $c > 1$; if $t_1 \le \frac{1}{4}$ and $c > 1$, then $p_3 := q_1 \le y^{\min(t_2, u)}$ gives $\vartheta_{\mathrm{mon},\delta}(t_1, t_2; \min(t_2, u)) \le \vartheta_\delta(t_1, t_2, t_3)$ and Pascadi Proposition 5.5 applies; if $t_1 \le \frac{1}{4}$ and $c = 1$, $\vartheta(t_1), \vartheta(t_2), \vartheta(t_1 + t_2)$ place $d_2 \in \{p_1, p_2, p_1 p_2\}$ in Prop. 5.9(i), while $w_\delta(t_1, t_2, \cdot)$ and $w_\delta(t_2, t_1, \cdot)$ place $\{d_1, d_2, d_3\} = \{1, p_1, p_2\}$ directly at step $j = 2$ of Lemma 5.8 without invoking $p_3$.
   - For $r \in \{3, 4\}$ with $t_1 \le \frac{1}{4}$: $d$ has $\ge 3$ prime factors with largest three $p_1 \ge p_2 \ge p_3$, so Pascadi Proposition 5.5 applies directly.
2. Because every $a_i \ge z_0 = \frac{1}{500}$ is uniformly bounded below, cover $[x^{z_0}, x]$ by a **single common geometric mesh** of intervals $J_m := (M_m, M_m^{1 + \tau}]$ ($M_m := x^{z_0 (1 + \tau)^m}$, $\tau = \rho^9$, clipping the lowest interval to include $x^{z_0}$), yielding at most $\lceil \log(1/z_0) / \log(1 + \tau) \rceil = O_\rho(1)$ mesh intervals uniformly over all boxes $\mathbf{B}$ with $a_i \ge z_0$. Intersecting $\mathbf{B}$ with $J_{m_1} \times \cdots \times J_{m_r}$ produces $O_\rho(1)$ fine boxes with $m_1 \ge \cdots \ge m_r$ (forced by $p_1 > \cdots > p_r$), and every named prime satisfies $p_i \ge x^{z_0} \gg D_{\mathrm{res}}^{\rho^2}$ (since $\rho < \delta / 100 = 10^{-8} \implies \rho^2 < 10^{-16} \ll z_0$). Expand $\tilde{\lambda}_c^{\pm}(D_{\mathrm{res}}, z; \rho)$ by **(I3)(2)** into $O_\rho(1)$ signed convolutions $\tilde{\lambda}_{c_1, \vec{Q}}^{\pm} * \gamma_{c_2}$ where $c_1 = q_1 \cdots q_k \mid P(z)$ runs over $k \le \rho^{-2}$ pairwise distinct primes in $(Q_j, Q_j^{1+\tau}]$ ($Q_1 \ge \cdots \ge Q_k \ge D_{\mathrm{res}}^{\rho^2}$, $(Q_1, \dots, Q_k) \in \mathbf{D}_k^{\mathrm{well}}(D_{\mathrm{res}})$) and $c_2 \le D_{\mathrm{res}}^\rho$ is $D_{\mathrm{res}}^{\rho^2}$-smooth. Whenever an interval $J$ appears $m_J$ times among the residual slots $(Q_j, Q_j^{1+\tau}]$, passing from the arithmetic indicator of unordered squarefree products $c_1$ to labelled distinct tuples $(q_1, \dots, q_k) \in \prod_{j=1}^k (Q_j, Q_j^{1+\tau}]$ with $\prod_{1 \le i < j \le k} \mathbf{1}_{q_i \neq q_j}$ carries the exact symmetry factor $\frac{1}{\prod_J m_J!} \in (0, 1]$ (as in Lichtman eq. (5.10)/(5.14), costing zero logarithms).
   - **Fixed slot-index partition per box via a representative admissible prime tuple (prior to Fourier expansion):** Fix any nonempty fine box $(\mathbf{B}_{\vec{m}}, \vec{Q})$ and any Type II dyadic scale $N \in [x^{2\delta}, x^{1/3 + \delta}]$. Because the box is nonempty, choose **one** representative admissible prime tuple $(p_1^*, \dots, p_r^*, q_1^*, \dots, q_k^*)$ in the box obeying $p_1^* > \dots > p_r^* \ge z > q_1^* > \dots > q_k^*$ (with $d^* := p_1^* \cdots p_r^* q_1^* \cdots q_k^*$). Because $p_1^* \cdots p_r^* D_{\mathrm{res}} \le x^{\vartheta_{\mathrm{eff}}}$ and $q_1^* \cdots q_{j-1}^* (q_j^*)^2 \le D_{\mathrm{res}}^{1+\tau}$, the enlarged box exponent satisfies $\vartheta_{\mathrm{eff}} + \tau \log_x D_{\mathrm{res}} \le W - 10\delta + \tau < W - 2\delta$ (strictly obeying Part 1's reserve before factoring $d^*$!), so $d^* \in \mathcal{D}^{\mathrm{well}}(x^{W - 2\delta})$. Apply Part 1 (Pascadi Proposition 5.5) to this **single** integer $d^*$ to obtain **one fixed partition** $\{1, \dots, r + k\} = I_1 \sqcup I_2 \sqcup I_3$ (depending ONLY on the box and $N$, never on the prime tuple!) whose representative products $d_1^*, d_2^*, d_3^*$ obey `(2.3c)`: $d_1^* \le N x^{-\delta}$, $N^2 d_2^* (d_3^*)^2 \le x^{1 - \delta}$, $N^2 (d_2^*)^5 (d_3^*)^2 \le x^{2 - \delta}$. On the common geometric mesh $J_m = (M_m, M_m^{1+\tau}]$ and Iwaniec intervals $(Q_j, Q_j^{1+\tau}]$, every prime in slot $i$ is at most its representative raised to the $(1 + \tau)$-th power; hence for **every** tuple in the box, the grouped products $d_\nu := \prod_{i \in I_\nu} \text{prime}_i$ satisfy $d_\nu \le (d_\nu^*)^{1 + \tau}$ ($\nu = 1, 2, 3$). Attaching the $1$-bounded smooth factor $c_2 \le x^\rho$ to $d_1$ ($d_1' := d_1 c_2$) yields all three inequalities of `(2.3a)` uniformly across the box (with $\delta' := \delta / 50$, $\rho < \delta / 100$, $\tau = \rho^9$):
     $$
     \begin{aligned}
     d_1' &\;=\; d_1 c_2 \;\le\; (d_1^*)^{1+\tau} x^\rho \;\le\; N x^{-\delta + \tau + \rho} \;\le\; N x^{-\delta'}, \\
     N^2 d_2 d_3^2 &\;\le\; N^2 \bigl(d_2^* (d_3^*)^2\bigr)^{1+\tau} \;\le\; x^{1 - \delta + 2\tau} \;\le\; x^{1 - 15\delta'}, \\
     N^2 d_2^5 d_3^2 &\;\le\; N^2 \bigl((d_2^*)^5 (d_3^*)^2\bigr)^{1+\tau} \;\le\; x^{2 - \delta + 5\tau} \;\le\; x^{2 - 40\delta'}.
     \end{aligned}
     $$
   - **Fourier separation of ordering and distinctness, and grouped normalization:** With the partition $I_1 \sqcup I_2 \sqcup I_3$ now fixed across the box, whenever two named intervals coincide ($m_i = m_{i+1}$, at most $r - 1 \le 3$ constraints), separate $\mathbf{1}_{p_i > p_{i+1}}$ by finite Fourier inversion on $\mathbb{Z}/M_0\mathbb{Z}$ ($M_0 := 4\lceil x \rceil + 1 \asymp x$, normalized Fourier $\ell^1$-norm $O(\log x)$ per constraint, total $\ell^1$-weight $O((\log x)^{r-1})$). Because $p_r \ge x^{a_r} \ge z > q_j$, every named prime is automatically strictly greater than every residual prime $q_j$. To enforce squarefreeness of $c_1 = q_1 \cdots q_k$ whenever residual intervals overlap, insert $\mathbf{1}_{q_i \neq q_j} = 1 - \frac{1}{M_0}\sum_{u \bmod M_0} e(u q_i / M_0) e(-u q_j / M_0)$ (normalized $\ell^1$-weight $\le 2$ per pair $\implies \le 2^{\binom{k}{2}} = O_\rho(1)$ overall, zero extra log!). Attaching all unimodular phases to individual prime slots keeps each slot $1$-bounded and factors the box weight as $\frac{1}{\prod_J m_J!}$ times a superposition of genuinely separated 3-factor products $\gamma_{d_1'} \lambda_{d_2} \nu_{d_3}$! Because the number of labelled rough-prime slots ($r + k \le 4 + \rho^{-2}$) depends only on $\rho$ and $c_2$ is uniquely determined once the rough primes ($\ge D_{\mathrm{res}}^{\rho^2}$) are chosen, dividing each grouped convolution coefficient $(\gamma_{d_1'}, \lambda_{d_2}, \nu_{d_3})$ by its $O_\rho(1)$ representation-multiplicity bound restores strict $1$-boundedness before invoking `(2.3b)` (pulling the $O_\rho(1)$ normalizing constants outside). Decomposing $\pi(x; d, -2)$ via Heath–Brown's identity (as in the proof of Pascadi Theorem 5.4: Type I/Type $I_2$ via Maynard [37, Lemma 4.4 & Prop. 4.2] since $b c_1 c_2 \le x^{5/8 - \varepsilon + O(\tau) + \rho} \le x^{5/8 - \varepsilon/2}$, and Type II on $N \in [x^{2\delta}, x^{1/3 + \delta}]$ via the fixed box partition + `(2.3b)`, choosing the exponent $A' = A'(A, r)$ after counting the Heath–Brown, dyadic, and $O((\log x)^{r-1})$ Fourier $\ell^1$-weight losses) bounds every box by $O_{A, \delta, \rho}(x / (\log x)^A)$. Summing over the $O_\rho(1)$ boxes yields `(2.5a)`. $\square$

### Proposition 2.2 (Switched Representation-Weight Bilinear Equidistribution and Additive Mass-Normalized $G_{\mathrm{sw}}$)

*Fix $A > 0$, $B := A + 30$, $\Delta := 1 + (\log x)^{-B}$, $(\delta, \varepsilon) = (10^{-6}, 10^{-5})$, and $\rho \in (0, \delta / 100)$. Let $\mathcal{T}$ be any of the seven switching tuple families used in Theorems 1 and 2 — namely $S_{12}', S_{13}', S_{14}', S_{15}', S_{16}'$, the 3-prime upper term $\mathrm{ub}_3$ in Lemma 2.3, or the single/double sums in Theorem 2 — each consisting of ordered tuples $(p_1, \dots, p_k, m')$ ($k \in \{1, 2, 3, 4\}$) of odd integers with $n := p_1 \cdots p_k m' \in (x^{9/10}, x]$, distinguished prime $p_1 \in [x^{z_0}, x^{1/3}]$ ($z_0 = \frac{1}{500}$), named primes $p_j \ge x^{z_0}$ ($2 \le j \le k$), and residual cofactor $m'$ obeying $P^-(m') \ge p_{\mathrm{cut}}(p_1, \dots, p_k) \ge x^{z_0}$. Define the total representation mass $X_{\mathcal{T}} := |\mathcal{T}|$ (counting tuple multiplicity), and let $G_{\mathrm{sw}}(\frac{1}{5})$ be the certified finite-$\varepsilon$ upper bound of `(2.7)` below (at `grid_scale=3`: $G_{\mathrm{sw}}(\frac{1}{5}) \le 5.829686$, $C_{\mathrm{sw}} := G_{\mathrm{sw}}(\frac{1}{5})/e^\gamma \le 3.273133$). Then using ONLY **(I1)(2)** (Iwaniec–Kowalski Theorem 17.4), **(I2)** (Pascadi Proposition 4.4 & Proposition 5.5), and **(I3)**:*
$$
\#\bigl\{(p_1, \dots, p_k, m') \in \mathcal{T} : p_1 \cdots p_k m' - 2 \text{ prime}\bigr\}
\;\le\; \bigl(C_{\mathrm{sw}} + O(\rho) + o_\rho(1)\bigr)\frac{2 C_2\, X_{\mathcal{T}}}{\log x} \;+\; o_\rho\bigl(\Pi_2(x)\bigr).
\tag{2.5b}
$$

*Proof.* Let $J := \lfloor 4 \log_2 \log x \rfloor$, so $y_{\min} := 2^{-J} x \in [x / (\log x)^4,\, 2 x / (\log x)^4)$, and discard all tuples in $\mathcal{T}$ with $n = p_1 \cdots p_k m' \le y_{\min}$, as well as all tuples falling in the **global shell-boundary collar**
$$
\mathcal{C}_{\mathrm{shell}} \;:=\; \bigcup_{j = 0}^J \bigl(\Delta^{-1} 2^{-j} x,\; \Delta \cdot 2^{-j} x\bigr].
$$
Since every prime factor of $n$ is $\ge x^{z_0}$, each integer $n$ has $\omega(n) \le 500$ and bounded tuple multiplicity $\le C_k := \binom{500}{k} = O(1)$, so the discarded tuples below $y_{\min}$ contribute $\ll y_{\min} \ll x / (\log x)^4 = o(\Pi_2(x))$ and those in $\mathcal{C}_{\mathrm{shell}}$ contribute at most $C_k \sum_{j=0}^J (2(\Delta - 1) 2^{-j} x + 1) \ll x (\log x)^{-B} + J = o(\Pi_2(x))$. The remaining range $(y_{\min}, x] \setminus \mathcal{C}_{\mathrm{shell}}$ partitions **exactly** into $J = O(\log\log x)$ disjoint interior dyadic shells $\mathcal{I}_y^{\circ} := (\Delta y,\, \Delta^{-1} 2y] \subset \mathcal{I}_y := (y, 2y]$ ($y = 2^{-j} x$, $1 \le j \le J$). Partition each named prime variable $p_j$ ($1 \le j \le k$) into $\Delta$-intervals $I_{\ell_j} := [\Delta^{\ell_j}, \Delta^{\ell_j + 1})$, yielding $O((\log x)^{k(B + 1)}) \le O((\log x)^{4(B + 1)})$ boxes $\vec{\ell} = (\ell_1, \dots, \ell_k)$.
1. **Boundary, repeated-interval, and coupled-face boxes:** Any box $\vec{\ell}$ in which two intervals coincide ($\ell_i = \ell_j$), or an interval crosses a fixed exponent boundary ($x^{z_0}, x^{k_1}, x^{k_2}, x^{1/4}, x^{t_c}, x^{1/3}, x^\alpha$), or the box crosses a coupled constraint face ($p_1 p_2^2 = x$ in $S_{12}', S_{13}', S_{14}'$ and Theorem 2 double sum; $p_3^2 p_4^5 = x^{2 - 4 k_1}$ in $S_{16}'$) confines at least one named prime to a relative window of width $O(\Delta - 1) = O((\log x)^{-B})$. By Chebyshev / Brun–Titchmarsh and bounded divisor multiplicity $C_k = O(1)$, the total number of tuples across all such boundary boxes is $\ll x (\log x)^{-B + 4} = O(x (\log x)^{-A - 26}) = o(\Pi_2(x))$.
2. **Decoupled interior boxes, single product rectangle $\mathcal{R}_{\vec{\ell}, y}$, and $1$-bounded representation weights:** On every remaining interior box $\vec{\ell}$ and interior shell $\mathcal{I}_y^{\circ} = (\Delta y,\, \Delta^{-1} 2y]$:
   - Clip each named interval $I_{\ell_j}$ to its original range in $\mathcal{T}$ (so every $p_j \ge x^{z_0}$ strictly), and replace the moving roughness cutoff $p_{\mathrm{cut}}(p_1, \dots, p_k)$ by its clipped conservative lower endpoint $z_{\vec{\ell}}^* := \max(x^{z_0},\, z_{\vec{\ell}})$ across box $\vec{\ell}$ (where $z_{\vec{\ell}}$ is $\Delta^{\ell_1}$ in Theorem 2 single sum; $\Delta^{\ell_2}$ in $S_{12}', S_{14}'$ and Theorem 2 double sum; $\sqrt{x / \Delta^{\ell_1 + \ell_2 + 2}}$ in $S_{13}'$; $\Delta^{\ell_3}$ in $\mathrm{ub}_3$ and $S_{15}'$; $\Delta^{\ell_2}$ in $S_{16}'$). This can only increase the count, preserves $P^-(p_1 m) \ge x^{z_0}$ strictly for every retained tuple, and completely decouples $m := p_2 \cdots p_k m'$ from $p_1$.
   - **Exact single product rectangle (zero separation loss, preserving signed modulus sums verbatim):** Because $p_1 \in I_{\ell_1}^{\mathrm{clip}} \subseteq [\Delta^{\ell_1}, \Delta^{\ell_1 + 1})$, every surviving pair $(p_1, m)$ with $p_1 m \in \mathcal{I}_y^{\circ} = (\Delta y,\, \Delta^{-1} 2y]$ satisfies $m = (p_1 m)/p_1 \in (y / \Delta^{\ell_1},\, 2y / \Delta^{\ell_1 + 1}]$. Conversely, EVERY pair $(p_1, m)$ in the **single product rectangle**
     $$
     \mathcal{R}_{\vec{\ell}, y} \;:=\; I_{\ell_1}^{\mathrm{clip}} \times \bigl(y / \Delta^{\ell_1},\; 2y / \Delta^{\ell_1 + 1}\bigr]
     $$
     satisfies $y < p_1 m < 2y$, i.e., $p_1 m \in \mathcal{I}_y = (y, 2y]$! Setting $N := \frac{3}{4}\Delta^{\ell_1}$ and $M := y / \Delta^{\ell_1}$ gives $M N = \frac{3}{4} y \asymp y$, $I_{\ell_1}^{\mathrm{clip}} \subset (N, 2N]$ (for $\Delta < \frac{3}{2}$), and $(y / \Delta^{\ell_1},\, 2y / \Delta^{\ell_1 + 1}] \subset (M, 2M]$ strictly.
   - Define $\alpha_{p_1} := \mathbf{1}_{p_1 \text{ prime},\, p_1 \in I_{\ell_1}^{\mathrm{clip}}}$ (which is $1$-bounded, supported on $(N, 2N]$ with $P^-(p_1) \ge x^{z_0} \ge y^{1/(\log\log y)^3}$ and $y^{2\delta} \le N \le y^{1/3 + \delta}$, and obeys the Siegel–Walfisz condition uniformly across boxes by subtracting endpoint Siegel–Walfisz estimates on $I_{\ell_1}^{\mathrm{clip}}$) and
     $$
     \beta_m^{(\vec{\ell}, y)} \;:=\; \mathbf{1}_{m \in (y/\Delta^{\ell_1},\, 2y/\Delta^{\ell_1 + 1}]}\; \#\bigl\{(p_2, \dots, p_k, m') : p_j \in I_{\ell_j}^{\mathrm{clip}}\;(2 \le j \le k),\; P^-(m') \ge z_{\vec{\ell}}^*,\; p_2 \cdots p_k m' = m\bigr\},
     $$
     supported on $(M, 2M]$ with $0 \le \beta_m^{(\vec{\ell}, y)} \le C_k' := \binom{500}{k - 1} = O(1)$ (every prime factor of $m$ is $\ge x^{z_0}$, so $\omega(m) \le 500$). Put $\widetilde{\beta}_m^{(\vec{\ell}, y)} := \beta_m^{(\vec{\ell}, y)} / C_k' \in [0, 1]$ (strictly $1$-bounded!) and let $X_{\vec{\ell}, y} := \sum_{p_1 \sim N}\sum_{m \sim M} \alpha_{p_1} \beta_m^{(\vec{\ell}, y)}$ be the exact product-rectangle representation mass of $\mathcal{R}_{\vec{\ell}, y}$. Notice that every $(p_1, m)$ in the support of $\alpha_{p_1}\beta_m^{(\vec{\ell}, y)}$ has $p_1 m \in \mathcal{I}_y$, so for every fixed integer $n \in \mathcal{I}_y$, $\sum_{p_1 m = n} \alpha_{p_1} \beta_m^{(\vec{\ell}, y)} \le 500 C_k' = O(1)$ (at most $500$ choices of $p_1 \mid n$ and at most $C_k'$ representations of $m = n/p_1$).
3. **Additive 3-step Buchstab upper sieve on each product rectangle $\mathcal{R}_{\vec{\ell}, y}$ (zero division by $X_{\vec{\ell}, y}$, explicit $q_3$-freezing, and explicit exponent hierarchy):** Set the target per-box remainder exponent $H := 4(B + 1) + A + 8$, and apply the 3-step Buchstab upper sieve at $z_{\mathrm{sw}} = \frac{1}{5}$ and $z_0 = \frac{1}{500}$ with Iwaniec parameter $\rho \in (0, \delta/100)$ directly to the decoupled product multiset $\mathcal{E}_{\vec{\ell}, y} - 2 := \{p_1 m - 2 : (p_1, m) \in \mathcal{R}_{\vec{\ell}, y}\}$ weighted by $\alpha_{p_1}\beta_m^{(\vec{\ell}, y)}$ (which upper-bounds the prime count on $(\vec{\ell}, \mathcal{I}_y^{\circ})$ since $(\vec{\ell}, \mathcal{I}_y^{\circ}) \subseteq \mathcal{R}_{\vec{\ell}, y}$):
   - **Uniformly summable $q_3$-freezing in the 3-prime lower sieve:** Inside the subtracted 3-prime sum $-\sum_{y^{z_0} \le q_3 < q_2 < q_1 < y^{1/5}} S((\mathcal{E}_{\vec{\ell}, y} - 2)_{q_1 q_2 q_3};\, q_3)$, partition $q_3 \in [y^{z_0}, y^{1/5})$ into $O(h^{-1} \log y) = O((\log y)^{H + 2})$ short intervals $[R, (1 + h) R)$ of relative width $h := (\log y)^{-H - 1}$, and freeze the sifting cutoff $q_3$ to the left endpoint $R$ (so $S((\mathcal{E}_{\vec{\ell}, y} - 2)_{q_1 q_2 q_3};\, q_3) = S((\mathcal{E}_{\vec{\ell}, y} - 2)_{q_1 q_2 q_3};\, R) - E_{\mathrm{frz}}(\vec{\ell}, y)$). Every dropped representation in $E_{\mathrm{frz}}(\vec{\ell}, y)$ has an additional prime divisor $r \mid (p_1 m - 2)$ in $[R, (1 + h) R)$, so all four primes satisfy $q_1, q_2, q_3, r \le (1 + h) y^{1/5}$ and $q_1 q_2 q_3 r \le 2 y^{4/5} \ll y$. Using the uniform multiplicity bound $\sum_{p_1 m = n} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)} \le 500 C_k'$ (for $n \in \mathcal{I}_y$) and the elementary congruence count $\#\{n \in \mathcal{I}_y : q_1 q_2 q_3 r \mid (n - 2)\} \ll y / (q_1 q_2 q_3 r)$, together with the elementary reciprocal sum over integers $\sum_{R \le r < (1 + h) R} \frac{1}{r} \ll h + R^{-1} \ll (\log y)^{-H - 1} + y^{-z_0}$ ($R \ge y^{z_0}/2$) and $\sum_{y^{z_0} \le q < y^{1/5}} \frac{1}{q} = O(1)$, we obtain the **absolute** per-box freezing error
     $$
     E_{\mathrm{frz}}(\vec{\ell}, y) \;\ll\; 500 C_k'\, y \left(\sum_{y^{z_0} \le q < y^{1/5}} \frac{1}{q}\right)^3 \bigl((\log y)^{-H - 1} + y^{-z_0}\bigr) \;\ll\; \frac{y}{(\log y)^{H + 1}} \;=\; o\!\left(\frac{y}{(\log y)^H}\right).
     $$
     In the resulting lower-sieve main term for $S((\mathcal{E}_{\vec{\ell}, y} - 2)_{q_1 q_2 q_3};\, R)$, replacing $1/\log R$ by $1/\log q_3$ moves strictly in the safe direction ($1/\log R \ge 1/\log q_3$), and the Iwaniec lower-sieve weight $\tilde{\lambda}_c^-(D_{\mathrm{res}}, R; \rho)$ now depends **only** on the fixed interval endpoint $R$ — completely separating $q_3 \in [R, (1 + h) R)$ from the residual modulus factors $(c_1, c_2)$!
   - **Short-interval varying residual level $D_{\mathrm{res}}(R)$, representative slot-index partition, Fourier ordering & distinctness, and direct signed distribution estimates at exponent $A_{\mathrm{dist}}$:** Because $\alpha_{p_1}\beta_m^{(\vec{\ell}, y)}$ is ALREADY a separated product on $(N, 2N] \times (M, 2M]$ with $M N = \frac{3}{4} y \asymp y$, **no** external variable-separation lemma is needed and every signed modulus sum is preserved verbatim! On each 3D numerical cell $\prod_{i=1}^3 [y^{a_i}, y^{b_i}]$ with raw Pascadi witness $W$, effective level $\vartheta_{\mathrm{eff}} := W - 10\delta$, and $(b_1, b_2, b_3) \in \mathbf{E}_3^{\mathrm{well}}(\vartheta_{\mathrm{eff}} - 2\delta)$, clip each short $q_3$-freezing interval $[R, (1 + h)R)$ to the numerical cell $[y^{a_3}, y^{b_3})$ with clipped upper endpoint $R_+ := \min((1 + h)R,\, y^{b_3})$, and fix the residual level on that short interval to
     $$
     D_{\mathrm{res}}(R) \;:=\; \frac{y^{\vartheta_{\mathrm{eff}} - b_1 - b_2}}{R_+}
     $$
     **before** expanding $\tilde{\lambda}_c^-(D_{\mathrm{res}}(R), R; \rho)$ and choosing the representative tuple! (Thus $\tilde{\lambda}_c^-(D_{\mathrm{res}}(R), R; \rho)$ depends ONLY on $(b_1, b_2, R, R_+)$ — completely fixed across the entire $(q_1, q_2, R)$-box!) For every $q_3 = y^{t_3} \in [R, R_+)$, we have $R_+ \le (1 + h) q_3$ and $R \ge (1 + h)^{-1} q_3$, so the actual lower-sieve argument satisfies
     $$
     s(R) \;:=\; \frac{\log D_{\mathrm{res}}(R)}{\log R} \;=\; \frac{(\vartheta_{\mathrm{eff}} - b_1 - b_2)\log y - \log R_+}{\log R} \;\ge\; \frac{\vartheta_{\mathrm{eff}} - b_1 - b_2 - t_3}{t_3} - \frac{\log(1 + h)}{z_0 \log y} \;=\; s_{\mathrm{code}}(t_3) - O\!\left(\frac{h}{z_0 \log y}\right).
     $$
     Because $f$ is Lipschitz on $[0, \infty)$ ($f \equiv 0$ on $[0, 2]$, $0 \le f'(s) \le e^\gamma$ on $(2, 4)$, $|f'(s)| \le \frac{e^\gamma}{s}$ on $(4, \infty)$), replacing $f(s(R))$ by $f(s_{\mathrm{code}}(t_3))$ incurs a pointwise error $O(h / (z_0 \log y)) = O((\log y)^{-H - 2})$ that integrates against $\frac{dt_3 dt_2 dt_1}{t_1 t_2 t_3^2}$ to $o(1)$ (matching the certifier's exact `J_bounds` integral over $t_3$!). Partition $q_1, q_2$ on the common geometric mesh $J_m = (M_m, M_m^{1+\tau}]$ ($\tau = \rho^9$, $O_\rho(1)$ boxes uniformly since $q_j \ge y^{z_0}$) and expand $\tilde{\lambda}_c^-(D_{\mathrm{res}}(R), R; \rho)$ into $O_\rho(1)$ residual boxes $\vec{Q} = (Q_1, \dots, Q_s)$ ($s \le \rho^{-2}$), carrying the exact symmetry scalar $\frac{1}{\prod_J m_J!}$ for repeated residual intervals. For each nonempty fine $(q_1, q_2, R, \vec{Q})$-box, choose **one** representative admissible prime tuple $(q_1^*, q_2^*, q_3^*, r_1^*, \dots, r_s^*)$ in the box ($q_1^* > q_2^* > q_3^* \ge R > r_1^* > \dots > r_s^*$) **before** expanding any Fourier indicators. Since $q_1^* q_2^* q_3^* \le y^{b_1 + b_2} R_+$ and $r_1^* \cdots r_{j-1}^* (r_j^*)^2 \le D_{\mathrm{res}}(R)^{1+\tau}$, the enlarged exponent is $\le \vartheta_{\mathrm{eff}} + \tau = W - 10\delta + \tau < W - 2\delta$ (strictly obeying Part 1's reserve!), so $d^* := q_1^* q_2^* q_3^* r_1^* \cdots r_s^* \in \mathcal{D}^{\mathrm{well}}(y^{W - 2\delta})$. Invoke Part 1 (Pascadi Proposition 5.5) on this single integer $d^*$ to fix **one** slot-index partition $\{1, \dots, 3 + s\} = I_1 \sqcup I_2 \sqcup I_3$ throughout the entire box! Since $1 + h = 1 + (\log y)^{-H - 1} < y^{z_0 \tau} \le (q_3^*)^\tau$ for large $y$, every prime in slot $i$ is at most its representative raised to $(1 + \tau)$, so attaching $c_2 \le y^\rho$ to $d_1$ obeys all three inequalities of `(2.3a)` uniformly across the box exactly as in Lemma 2.1(2) above! Next, remove $\mathbf{1}_{q_3 < q_2}\mathbf{1}_{q_2 < q_1}$ via finite Fourier inversion on $\mathbb{Z}/M_0\mathbb{Z}$ ($M_0 := 4\lceil y \rceil + 1 \asymp y$, total $\ell^1$-weight $O((\log y)^2)$) and enforce residual squarefreeness $\prod_{1 \le i < j \le s} \mathbf{1}_{r_i \neq r_j}$ via $\mathbf{1}_{r_i \neq r_j} = 1 - \frac{1}{M_0}\sum_{u \bmod M_0} e(u r_i/M_0) e(-u r_j/M_0)$ (total $\ell^1$-weight $\le 2^{\binom{s}{2}} = O_\rho(1)$, zero extra log!). Attaching each unimodular phase to its prime slot produces genuinely separated 3-factor products $\gamma_{d_1'}\lambda_{d_2}\nu_{d_3}$; dividing each grouped convolution coefficient by its $O_\rho(1)$ representation-multiplicity bound restores strict $1$-boundedness before invoking Pascadi Proposition 4.4 (pulling $O_\rho(1)$ outside). Partitioning the three modulus factors $(Q_1, Q_2, Q_3)$ of Pascadi Proposition 4.4 into dyadic blocks costs at most $O((\log y)^3)$ sub-sums, while Iwaniec's box decomposition and fine $(q_1, q_2)$ boxes contribute $O_\rho(1)$ pieces. Setting $L_{\mathrm{tot}} := (H + 2) + 2 + 3 = H + 7$ and choosing the distribution exponent $A_{\mathrm{dist}} := H + L_{\mathrm{tot}} + 2 = 2 H + 9$:
     - On the 0-, 1-, and 2-prime terms at cutoff $y^{z_0}$ (main-term sieve level $\vartheta_{\mathrm{BV}} = \frac{1}{2} - \varepsilon$) AND on any 3-prime fallback piece where a nontrivial residual lower sieve is actually invoked (i.e., where $\vartheta_{\mathrm{BV}} - b_1 - b_2 - \log_y R_+ > 2 \log_y R$; on any 3-prime piece where the residual lower-sieve argument is $\le 2$—including diagonal cells near $t_i \approx \frac{1}{5}$ where $q_1 q_2 q_3 > y^{\vartheta_{\mathrm{BV}}}$—the certifier uses the trivial lower bound $S \ge 0$ corresponding to $f \equiv 0$, invoking NO distribution estimate!): since the enlarged Iwaniec convolution support satisfies $d \le y^{1/2 - \varepsilon + \tau + \rho} \le y^{1/2 - \varepsilon/2}$ (as $\tau + \rho < 2\delta/100 \ll \varepsilon/2$), invoke **(I1)(2)** (Iwaniec–Kowalski Theorem 17.4 / BFI Theorem 0(b), `(2.0)`, which requires **no** factorization of $d$) with margin $\varepsilon / 2$ directly for the separated product $(\alpha, \widetilde{\beta}^{(\vec{\ell}, y)})$ on $(N, 2N] \times (M, 2M]$ at exponent $A_{\mathrm{dist}}$, then multiply by $C_k' = O(1)$;
     - On the 3-prime cells with $(b_1, b_2, b_3) \in \mathbf{E}_3^{\mathrm{well}}(\vartheta_{\mathrm{eff}} - 2\delta)$ ($y^{z_0} \le q_3 < q_2 < q_1 < y^{1/5}$, $q_3 \in [R, R_+)$) and short-interval frozen weight $\tilde{\lambda}_c^-(D_{\mathrm{res}}(R), R; \rho)$: using the fixed box partition $I_1 \sqcup I_2 \sqcup I_3$ and normalized 3-factor coefficients above, invoke Pascadi Proposition 4.4 (`(2.3b)`) directly for the separated product $(\alpha, \widetilde{\beta}^{(\vec{\ell}, y)})$ on $(N, 2N] \times (M, 2M]$ at exponent $A_{\mathrm{dist}}$, then multiply by $O_\rho(1) C_k'$.
     Summing the $O_{A, \delta, \rho}(y (\log y)^{-A_{\mathrm{dist}}})$ bounds weighted by the absolute Fourier coefficients and summed over all freezing, Iwaniec, and dyadic blocks (total combined weight and count $O_\rho((\log y)^{L_{\mathrm{tot}}})$) yields a total distribution remainder $O_{A, \delta, \rho}(y (\log y)^{-H - 2}) \ll_{A, \delta, \rho} y (\log y)^{-H}$!
   - **Coprimality replacement $\mathbf{1}_{(p_1 m, d) = 1} \to 1$:** Using $p_1 m \in \mathcal{I}_y$, the uniform integer-multiplicity bound $\sum_{p_1 m = n} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)} \le 500 C_k'$, and $P^-(p_1 m) \ge x^{z_0}$,
     $$
     \sum_{\substack{d \le y^{5/8} \\ (d, 2) = 1}} \frac{1}{\varphi(d)} \sum_{\substack{(p_1, m) \in \mathcal{R}_{\vec{\ell}, y} \\ (p_1 m, d) > 1}} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)}
     \;\le\; 500 C_k' \sum_{p \ge x^{z_0}} \left(\sum_{\substack{d \le y^{5/8} \\ p \mid d}} \frac{1}{\varphi(d)}\right) \frac{2 y}{p}
     \;\ll\; y\, x^{-z_0} \log x \;=\; o\!\left(\frac{y}{(\log y)^H}\right).
     $$
   Combining the 0-, 1-, 2-, and 3-prime main terms via Lemma 2.3(1) (`(2.7)`) together with the freezing, distribution, and coprimality errors yields the **purely additive** bound (valid even when $X_{\vec{\ell}, y} = 0$!):
   $$
   \sum_{\substack{p_1 m \in \mathcal{I}_y^{\circ} \\ p_1 m - 2 \text{ prime}}} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)}
   \;\le\; \sum_{\substack{(p_1, m) \in \mathcal{R}_{\vec{\ell}, y} \\ p_1 m - 2 \text{ prime}}} \alpha_{p_1}\beta_m^{(\vec{\ell}, y)}
   \;\le\; \bigl(C_{\mathrm{sw}} + O(\rho) + o_\rho(1)\bigr)\frac{2 C_2\, X_{\vec{\ell}, y}}{\log y} \;+\; O_{A, \delta, \rho}\!\left(\frac{y}{(\log y)^{4(B+1) + A + 8}}\right).
   \tag{2.5c}
   $$
4. **Summation over boxes and shells:** Summing `(2.5c)` over all $O((\log x)^{4(B+1)})$ interior boxes $\vec{\ell}$ and all $J = O(\log\log x)$ complete dyadic shells $\mathcal{I}_y$ (where $\log y = (1 - o(1))\log x$ and $\sum_y y \le x$), the summed additive error is $O_{A, \delta, \rho}(x / (\log x)^{A + 8}) = o_\rho(\Pi_2(x))$. To bound $\sum_{\vec{\ell}, y} X_{\vec{\ell}, y}$, expand $\beta_m^{(\vec{\ell}, y)}$ back into full tuples $(p_1, p_2, \dots, p_k, m')$: every full tuple uniquely determines all $k$ box indices $\vec{\ell} = (\ell_1, \dots, \ell_k)$ (via $p_j \in I_{\ell_j}^{\mathrm{clip}}$) and its product $p_1 \cdots p_k m' \in \mathcal{I}_y = (y, 2y]$ uniquely determines the complete dyadic shell $y$! Consequently, every tuple satisfying the original roughness cutoff $P^-(m') \ge p_{\mathrm{cut}}(p_1, \dots, p_k)$ contributes **at most once** to $\sum_{\vec{\ell}, y} X_{\vec{\ell}, y}$ (contributing $\le X_{\mathcal{T}}$ with leading coefficient $1$). Every extra tuple arising from relaxing $p_{\mathrm{cut}}$ to $z_{\vec{\ell}}^* \ge \Delta^{-1} p_{\mathrm{cut}}$ has a prime factor $r \mid m'$ in $[z_{\vec{\ell}}^*, p_{\mathrm{cut}})$ ($r \ge x^{z_0}$); fixing the named primes $(p_1, \dots, p_k)$ and summing $1/r$ over $[z_{\vec{\ell}}^*, p_{\mathrm{cut}})$ gives $\ll (\Delta - 1 + x^{-z_0}) \cdot x / (p_1 \cdots p_k)$, and summing $1/p_j$ over $p_j \ge x^{z_0}$ gives $O(1)^k = O(1)$, so total extra tuples are $\ll x(\Delta - 1 + x^{-z_0}) \ll x(\log x)^{-B} = o(\Pi_2(x))$. Thus $\sum_{\vec{\ell}, y} X_{\vec{\ell}, y} \le X_{\mathcal{T}} + o(\Pi_2(x))$, proving `(2.5b)`. $\square$

### Lemma 2.3 (Exact Finite-$z_0$ Cancellation Identities for 3-Step and 2-Step Buchstab)

*Fix $z_0 = \frac{1}{500}$, $\delta = 10^{-6}$, $\varepsilon = 10^{-5}$, $\vartheta_{\mathrm{BV}} = \frac{1}{2} - \varepsilon = \frac{499990}{Q}$, $\rho \in (0, \delta / 100)$, and let $\delta_{14} := \max\bigl(F(14) - 1,\; 1 - f(14)\bigr)$ (certified in exact $\mathbb{Q}$ to satisfy $\delta_{14} \le 2 \times 10^{-8}$). Recall our convention $f(s) := 0$ for all $s \le 2$ (including $s \le 0$).*
1. *(Exact 3-step identity): For every $z \in (z_0, \frac{1}{5}]$,*
   $$
   \frac{1}{z_0} - \frac{1}{z_0}\int_{z_0}^z \frac{dt_1}{t_1} + \frac{1}{z_0}\int_{z_0}^z \int_{z_0}^{t_1} \frac{dt_2\,dt_1}{t_1 t_2} - \int_{z_0}^z \int_{z_0}^{t_1} \int_{z_0}^{t_2} \frac{dt_3\,dt_2\,dt_1}{t_1 t_2 t_3^2} \;=\; \frac{1}{z}.
   \tag{2.6}
   $$
   *Since $z \le \frac{1}{5}$ implies $\frac{\vartheta_{\mathrm{BV}} - 2 z}{z_0} \ge 49.995 > 14$ (with equality at $z = \frac{1}{5}$), applying level $\vartheta_{\mathrm{BV}}$ to the 0-, 1-, and 2-prime terms at cutoff $x^{z_0}$ in the 3-step Buchstab identity gives, with $\mathrm{err}_3(z) := \frac{\delta_{14}}{z_0}\bigl(1 + \log\frac{z}{z_0} + \frac{1}{2}(\log\frac{z}{z_0})^2\bigr)$:*
   - *Switched upper bound constant $G_{\mathrm{sw}}(\frac{1}{5})$ (entering `(2.5c)` with main-term factor $C_{\mathrm{sw}} = G_{\mathrm{sw}}(\frac{1}{5})/e^\gamma$):*
     $$
     G_{\mathrm{sw}}\!\left(\tfrac{1}{5}\right)
     \;:=\; \frac{1}{z_{\mathrm{sw}}} + \mathrm{err}_3(z_{\mathrm{sw}}) + \int_{z_0}^{z_{\mathrm{sw}}} \int_{z_0}^{t_1} \int_{z_0}^{t_2} \frac{1 - f\!\left(\frac{\vartheta_{\mathrm{eff}}(t_1, t_2, t_3) - t_1 - t_2 - t_3}{t_3}\right)}{t_1 t_2 t_3^2}\,dt_3\,dt_2\,dt_1,
     \tag{2.7}
     $$
     *where $\vartheta_{\mathrm{eff}}(t_1, t_2, t_3) := \max\bigl(\vartheta_{\mathrm{BV}},\, \vartheta_\delta(t_1, t_2, t_3) - \varepsilon\bigr)$ whenever $(t_1, t_2, t_3) \in \mathbf{E}_3^{\mathrm{well}}(\vartheta_\delta - \varepsilon - 2\delta)$ and $\vartheta_{\mathrm{eff}} := \vartheta_{\mathrm{BV}}$ otherwise (and $f(s) = 0$ whenever $s \le 2$, including when $\vartheta_{\mathrm{eff}} - t_1 - t_2 - t_3 \le 0$, corresponding to the trivial bound $S \ge 0$).*
   - *Lower bound (used for $S_1', S_2', S(\mathcal{B}; x^{z_b})$):*
     $$
     e^\gamma \liminf_{x \to \infty} \frac{S(\mathcal{B};\, x^z)}{\Pi_2(x)}
     \;\ge\; \frac{1}{z} - \mathrm{err}_3(z) - \int_{z_0}^z \int_{z_0}^{t_1} \int_{z_0}^{t_2} \frac{\mathrm{ub}_3(t_1, t_2, t_3) - 1}{t_1 t_2 t_3^2}\,dt_3\,dt_2\,dt_1 - O(\rho),
     \tag{2.8}
     $$
     *where $\mathrm{ub}_3(t_1, t_2, t_3) := \min\bigl(G_{\mathrm{sw}}\,\omega(\frac{1 - t_1 - t_2 - t_3}{t_3}),\; F(\frac{\vartheta_{\mathrm{eff}}(t_1, t_2, t_3) - t_1 - t_2 - t_3}{t_3})\bigr)$ when $\vartheta_{\mathrm{eff}} \ge t_1 + t_2 + 2 t_3$, and $\mathrm{ub}_3(t_1, t_2, t_3) := G_{\mathrm{sw}}\,\omega(\frac{1 - t_1 - t_2 - t_3}{t_3})$ (omitting the unavailable linear-sieve branch) when $\vartheta_{\mathrm{eff}} < t_1 + t_2 + 2 t_3$.*
2. *(Exact 2-step identity): For every subinterval $[a_1, b_1] \subset [z_0, \frac{1}{4}]$ and $z_1 \in (z_0, a_1]$ with $b_1 + z_1 \le \frac{9}{20}$,*
   $$
   \frac{1}{z_0} - \frac{1}{z_0}\int_{z_0}^{z_1} \frac{dt_2}{t_2} + \int_{z_0}^{z_1} \int_{z_0}^{t_2} \frac{dt_3\,dt_2}{t_2 t_3^2} \;=\; \frac{1}{z_1}.
   \tag{2.9}
   $$
   *Since $\frac{\vartheta_{\mathrm{BV}} - (b_1 + z_1)}{z_0} \ge 24.995 > 14$, applying **(I1)(1)** to the averaged 0- and 1-prime sums at cutoff $x^{z_0}$ yields, with $\mathrm{err}_2(z_1) := \frac{\delta_{14}}{z_0}\bigl(1 + \log\frac{z_1}{z_0}\bigr)$,*
   $$
   e^\gamma \limsup_{x \to \infty} \frac{\sum_{x^{a_1} \le p_1 < x^{b_1}} S(\mathcal{B}_{p_1};\, x^{z_1})}{\Pi_2(x)}
   \;\le\; \log\!\left(\frac{b_1}{a_1}\right)\left(\frac{1}{z_1} + \mathrm{err}_2(z_1) + \int_{z_0}^{z_1} \int_{z_0}^{t_2} \frac{\sup_{t_1 \in [a_1, b_1]}(\mathrm{ub}_3(t_1, t_2, t_3) - 1)}{t_2 t_3^2}\,dt_3\,dt_2\right) + O(\rho).
   \tag{2.10}
   $$

*Proof.* Direct integration gives $\int_{z_0}^{t_2} t_3^{-2}\,dt_3 = z_0^{-1} - t_2^{-1}$, then $\int_{z_0}^{t_1}(z_0^{-1} - t_2^{-1}) t_2^{-1}\,dt_2 = z_0^{-1}\log(t_1/z_0) - z_0^{-1} + t_1^{-1}$ (`(2.9)` at $t_1 = z_1$), and integrating once more against $t_1^{-1}\,dt_1$ gives `(2.6)`. Substituting $F(s) = 1 + (F(s) - 1)$ and $f(s) = 1 - (1 - f(s))$ with $|F(s) - 1|, |1 - f(s)| \le \delta_{14}$ on the 0-, 1-, and 2-prime terms (carrying Iwaniec's $O(\rho)$ main-term error from **(I3)(1)**), and applying Lemma 2.1(2) / Proposition 2.2 on the 3-prime term yields `(2.7)`, `(2.8)`, and `(2.10)`. $\square$

---

## 3. Self-Contained Generalized Weighted-Sieve and Rough-Semiprime Lemmas

### Lemma 3.1 (Generalized 13-Term [Wu/Li 16-Indexed] Weighted-Sieve Inequality with Arbitrary $\Phi$ and Tunable $t_c$)

*Let $0 < k_1 < k_2 \le t_{\mathrm{mid}} := \frac{1}{4} < t_c \le \frac{2}{7} < \frac{1}{3}$ satisfy $k_2 + t_c > \frac{1}{3}$ (satisfied by our parameters $k_1 = \frac{877}{10000}$, $k_2 = \frac{1515}{10000}$, $t_c = \frac{277}{1000}$ since $k_2 + t_c = 0.4285 > \frac{1}{3}$). Let $\Phi : [x^{k_1}, x^{k_2}) \times [x^{k_2}, x^{t_c}) \to \{0, 1\}$ be **any** indicator function with $\Phi(p, q) = 1$ for $q \in [x^{k_2}, x^{1/4})$. Using the residual-cofactor sifting function `(1.0)`, $S(\mathcal{B}_d;\, z) := \#\{n \in \mathcal{B}_d : (n/d,\, P(z)) = 1\}$, on $\mathcal{B} = \{p + 2 : x^{9/10} < p \le x - 2\}$, define the 13 sifted sums (following Wu/Li's 16-term numbering, where $S_{9,10}'$ combines $S_9', S_{10}'$ and Wu/Li's single-prime endpoint strips $S_8', S_{11}'$ near $\frac{2}{7}$ and $\frac{1}{3}$ are omitted since our tunable cutoff $t_c = \frac{277}{1000}$ and $S_{9,10}'$ cover $[x^{t_c}, x^{1/3})$ directly):*
$$
\begin{aligned}
S_1' &:= S(\mathcal{B};\, x^{k_1}), \qquad
S_2' := S(\mathcal{B};\, x^{k_2}), \qquad
S_3' := \sum_{x^{k_1} \le p_2 < p_1 < x^{k_2}} S(\mathcal{B}_{p_1 p_2};\, x^{k_1}), \\
S_4' &:= \sum_{\substack{x^{k_1} \le p_2 < x^{k_2} \\ x^{k_2} \le p_1 < x^{1/4}}} S(\mathcal{B}_{p_1 p_2};\, x^{k_1}), \qquad
S_5' := \sum_{\substack{x^{k_1} \le p_2 < x^{k_2} \\ x^{1/4} \le p_1 < x^{t_c}}} \Phi(p_2, p_1)\, S(\mathcal{B}_{p_1 p_2};\, x^{k_1}), \\
S_6' &:= \sum_{x^{k_1} \le p < x^{1/4}} S(\mathcal{B}_p;\, x^{k_1}), \qquad
S_7' := \sum_{x^{1/4} \le p < x^{t_c}} S(\mathcal{B}_p;\, x^{k_1}), \qquad
S_{9,10}' := \sum_{x^{t_c} \le p < x^{1/3}} S(\mathcal{B}_p;\, x^{k_1}), \\
S_{12}' &:= \sum_{x^{k_1} \le p_1 < x^{1/3} \le p_2 < (x/p_1)^{1/2}} S(\mathcal{B}_{p_1 p_2};\, p_2), \\
S_{13}' &:= \sum_{x^{k_2} \le p_1 < x^{t_c} \le p_2 < (x/p_1)^{1/2}} S\bigl(\mathcal{B}_{p_1 p_2};\, (x/(p_1 p_2))^{1/2}\bigr), \\
S_{14}' &:= \sum_{x^{t_c} \le p_1 < p_2 < (x/p_1)^{1/2}} S(\mathcal{B}_{p_1 p_2};\, p_2), \\
S_{15}' &:= \sum_{x^{k_1} \le p_4 < p_3 < p_2 < p_1 < x^{k_2}} S(\mathcal{B}_{p_1 p_2 p_3 p_4};\, p_3), \\
S_{16}' &:= \sum_{\substack{x^{k_1} \le p_1 < p_2 < p_3 < x^{k_2} \\ x^{k_2} \le p_4 < x^{t_c}}} \Phi(p_3, p_4)\, S(\mathcal{B}_{p_1 p_2 p_3 p_4};\, p_2).
\end{aligned}
$$
*Then*
$$
4\,\pi_{1,2}(x) \;\ge\; 3 S_1' + S_2' + S_3' + S_4' + S_5' - 2 S_6' - 2 S_7' - S_{9,10}' - S_{12}' - S_{13}' - 2 S_{14}' - S_{15}' - S_{16}' + O(x^{1 - k_1}).
\tag{3.1}
$$

*Proof.* Every non-squarefree $n \in \mathcal{B}$ with $P^-(n) \ge x^{k_1}$ is divisible by $p^2$ for some prime $x^{k_1} \le p \le \sqrt{x}$ and has at most $\lfloor 1/k_1 \rfloor$ prime factors ($= 11$ for our certified $k_1 = \frac{877}{10000}$), so its total contribution (counting bounded tuple multiplicities) across all sums in `(3.1)` is $\ll_{k_1} \sum_{x^{k_1} \le p \le \sqrt{x}} \lfloor x / p^2 \rfloor \le \sum_{p \ge x^{k_1}} x / p^2 \ll x^{1 - k_1}$. Now let $n \in \mathcal{B}$ be squarefree with $P^-(n) \ge x^{k_1}$ and prime factorization $n = \prod_{i=1}^r q_i$ with $q_1 < q_2 < \cdots < q_r$, and let $W(n)$ denote its pointwise weight on the RHS of `(3.1)`. Partition $[x^{k_1}, x]$ into $I_0 := [x^{k_1}, x^{k_2})$, $I_1 := [x^{k_2}, x^{t_c})$, $I_2 := [x^{t_c}, x^{1/3})$, $I_3 := [x^{1/3}, x]$, and let $c_j := \#\{i : q_i \in I_j\}$ ($r = c_0 + c_1 + c_2 + c_3$). Put $S_\Phi^+ := S_4' + S_5'$ and $S_\Phi^- := S_{16}'$.
- **If $r \le 2$:** Note $S_1'(n) = 1$, $S_2'(n) = \mathbf{1}_{q_1 \ge x^{k_2}}$, $S_3'(n) = \mathbf{1}_{c_0 = 2}$ (which also triggers $-2 S_6'(n) = -4$), and $S_\Phi^+(n) \le \mathbf{1}_{c_0 = 1,\, c_1 = 1}$ (which triggers $-2(S_6' + S_7') = -4$). All subtracted terms are $\ge 0$. Thus $W(n) \le 4$ for every $r \le 2$.
- **If $r \ge 3$:** We verify $W(n) \le 0$ in all four cases of $c_0$:
  1. **$c_0 = 0$** (so $S_2' = 1$, $S_3' = S_\Phi^+ = S_{15}' = S_\Phi^- = 0$, and $W(n) = 4 - 2 c_1 - c_2 - S_{12}'(n) - S_{13}'(n) - 2 S_{14}'(n)$):
     - If $c_1 \ge 2$: $W(n) \le 4 - 2 c_1 \le 0$.
     - If $c_1 = 1$: $W(n) = 2 - c_2 - S_{12}'(n) - S_{13}'(n)$. If $c_2 \ge 2$, $W(n) \le 0$. If $c_2 = 1$, then $q_1 \in I_1$, $q_2 \in I_2$, and $c_3 \ge 1$; since $k_2 + t_c + \frac{2}{3} > 1$, $c_3 \ge 2$ is impossible, so $r = 3$, and by Section 1(3) our truncation $x^{9/10} < n \le x$ guarantees $q_2 < (x/q_1)^{1/2}$ and $q_3 = n / (q_1 q_2) > (x/(q_1 q_2))^{1/2}$, so the pair $(p_1, p_2) = (q_1, q_2)$ satisfies $(n / (q_1 q_2), P((x/(q_1 q_2))^{1/2})) = 1$, giving **$S_{13}'(n) \ge 1$** and hence $W(n) \le 2 - 1 - 1 = 0$ (note $S_{13}'(n)$ can equal $2$ when $(q_1, q_3)$ also satisfies $q_1 q_3^2 < x$ and $q_2 > (x/(q_1 q_3))^{1/2}$, e.g. $n_3 = 1009 \cdot 3001 \cdot 24439$ at $x = 10^{12}$ where $S_{13}'(n_3) = 2$ and $W(n_3) = -1 \le 0$!). If $c_2 = 0$, then $c_3 \ge 2$ (and $r = 3$ since $k_2 + 3(\frac{1}{3}) > 1$), so $q_1 \in I_1$, $q_2, q_3 \in I_3$, and $(q_1, q_2)$ triggers BOTH $S_{12}'(n) \ge 1$ and $S_{13}'(n) \ge 1$, hence $W(n) \le 2 - 1 - 1 = 0$.
     - If $c_1 = 0$: then $q_1 \ge x^{t_c}$, $q_2 < (x/q_1)^{1/2}$, and $n/(q_1 q_2)$ has all prime factors $> q_2$, so $S_{14}'(n) = 1$ (contributing $-2$). Also $r = 3$ ($4 t_c > 1$), and $c_2 = 0$ is impossible. If $c_2 \ge 2$, $W(n) \le 4 - 2 - 2 = 0$; if $c_2 = 1$, then $q_1 \in I_2, q_2 \in I_3$, so $S_{12}'(n) = 1$ and $W(n) = 4 - 1 - 1 - 2 = 0$.
  2. **$c_0 = 1$** ($S_2' = S_3' = S_{15}' = S_\Phi^- = 0$, $S_\Phi^+(n) \le c_1$): $W(n) \le 3 + c_1 - 2(1 + c_1) - c_2 - S_{12}'(n) = 1 - c_1 - c_2 - S_{12}'(n)$. If $c_1 + c_2 \ge 1$, $W(n) \le 0$; if $c_1 = c_2 = 0$, then $q_1 \in I_0, q_2 \in I_3$, so $S_{12}'(n) = 1$ and $W(n) \le 0$.
  3. **$c_0 = 2$** ($S_2' = S_{15}' = S_\Phi^- = 0$, $S_3'(n) = 1$, $S_\Phi^+(n) \le 2 c_1$): $W(n) \le 3 + 1 + 2 c_1 - 2(2 + c_1) - c_2 = -c_2 \le 0$.
  4. **$c_0 \ge 3$** ($S_2' = 0$, $S_3'(n) = \binom{c_0}{2}$): Since $n$ is squarefree, $(n/(p_1 p_2 p_3 p_4), P(p_3)) = 1$ in $S_{15}'$ forces $p_4 = q_1$ and $p_3 = q_2$, giving $S_{15}'(n) = \binom{c_0 - 2}{2}$ exactly (note $\binom{c_0 - 2}{2} = 0$ when $c_0 = 3$). Similarly, $(n/(p_1 p_2 p_3 p_4), P(p_2)) = 1$ in $S_\Phi^- = S_{16}'$ forces $p_1 = q_1$ and $p_2 = q_2$, giving $S_\Phi^-(n) = \sum_{q \in I_1,\, q \mid n} \sum_{i = 3}^{c_0} \Phi(q_i, q)$, hence $S_\Phi^+(n) - S_\Phi^-(n) = \sum_{q \in I_1,\, q \mid n}(\Phi(q_1, q) + \Phi(q_2, q)) \le 2 c_1$. By $3 + \binom{c_0}{2} - 2 c_0 - \binom{c_0 - 2}{2} = 0$,
     $$
     W(n) \;\le\; \left(3 + \binom{c_0}{2} - 2 c_0 - \binom{c_0 - 2}{2}\right) + \bigl(S_\Phi^+(n) - S_\Phi^-(n) - 2 c_1\bigr) - c_2 \;\le\; 0.
     $$
This proves `(3.1)`. Step `[1]` of `certify_twin_chen_pascadi_exact_Q.py` independently cross-checks a guaranteed upper bound on $W(n)$ (using the conservative lower bound $S_{13}'(n) \ge \mathbf{1}_{r=3,\, q_1 \in I_1,\, q_2 \in I_2 \cup I_3}$) across all $5$ signatures with $r \le 2$ ($\max \le 4$) and all $103$ feasible signatures with $r \ge 3$ and $\sum t_i \in (\frac{9}{10}, 1]$ ($\max = 0$), AND literally evaluates all 13 displayed terms (with exact primality tests and integer cutoff/coprimality tests) on three concrete $x = 10^{12}$ shifted primes: $n_1 = 13\cdot 17\cdot 19\cdot 23\cdot 10354387$ ($S_{15}' = 1, W = 0$), $n_2 = 67\cdot 2111\cdot 7070153$ ($S_{13}' = 1, W = 0$), and $n_3 = 1009\cdot 3001\cdot 24439$ ($S_{13}' = 2, W = -1$). $\square$

### Lemma 3.2 (Truncated Rough-Semiprime Identity and Hybrid Upper Bound for $S(\mathcal{B}_p;\, p)$)

*Let $\alpha \in (\frac{1}{4}, \frac{1}{3})$ and $0 < z_b < \alpha$. Define the truncated rough-semiprime count $\pi_{1,2}^{\mathrm{trunc}}(x;\, x^\alpha) := \#\{n \in \mathcal{B} : \Omega(n) \le 2,\; P^-(n) \ge x^\alpha\} \le \pi_{1,2}(x;\, x^\alpha)$. Then*
$$
\pi_{1,2}^{\mathrm{trunc}}(x;\, x^\alpha) \;=\; S(\mathcal{B};\, x^{z_b}) \;-\; \sum_{x^{z_b} \le p < x^\alpha} S(\mathcal{B}_p;\, p) \;-\; \sum_{x^\alpha \le p_1 < p_2 < (x/p_1)^{1/2}} S(\mathcal{B}_{p_1 p_2};\, p_2) \;+\; O(x^{1 - \alpha}).
\tag{3.2}
$$
*Moreover, when $z_b \ge z_0 = \frac{1}{500}$ (satisfied by our implementation $z_b = \frac{31}{200}$), at fixed $(\delta, \varepsilon) = (10^{-6}, 10^{-5})$ and $\rho \in (0, \delta/100)$, for any subinterval $[a_1, b_1] \subset [z_b, \alpha]$, $\limsup_{x \to \infty} \Pi_2(x)^{-1} \sum_{x^{a_1} \le p < x^{b_1}} S(\mathcal{B}_p;\, p)$ is bounded above (up to $+O(\rho)$) by the minimum of the following three 100% pure-Pascadi estimates:*
1. *(Chen switching, Proposition 2.2):* $\frac{G_{\mathrm{sw}}}{e^\gamma}\bigl(\sup_{u \in [\frac{1-b_1}{b_1}, \frac{1-a_1}{a_1}]} \omega(u)\bigr)\bigl(\frac{1}{a_1} - \frac{1}{b_1}\bigr)$.
2. *(Exact closed-form finite-$\varepsilon$ 0-step linear sieve, valid whenever $2 b_1 + 2\delta \le \vartheta(t) - \varepsilon$ on $[a_1, b_1]$):*
   - *for $[a_1, b_1] \subseteq [\frac{143}{1000}, \frac{1}{4}]$ (where $s = \frac{\vartheta(t) - \varepsilon - t}{t} = \frac{1 - 2\varepsilon - t}{2 t} \le 3$, so $F(s) = \frac{2 e^\gamma}{s}$ exactly):*
     $$
     \int_{a_1}^{b_1} \frac{2\,dt}{t(\vartheta(t) - \varepsilon - t)} \;=\; \frac{4}{1 - 2\varepsilon} \log\!\left(\frac{b_1(1 - 2\varepsilon - a_1)}{a_1(1 - 2\varepsilon - b_1)}\right);
     $$
   - *for $[a_1, b_1] \subseteq [\frac{1}{4}, t_{27,\mathrm{lo}}]$ (where $s = \frac{2 - 2\varepsilon - 5t}{2t} \le \frac{3}{2} \le 3$, so $F(s) = \frac{2 e^\gamma}{s}$ exactly):*
     $$
     \int_{a_1}^{b_1} \frac{2\,dt}{t(\vartheta(t) - \varepsilon - t)} \;=\; \frac{2}{1 - \varepsilon} \log\!\left(\frac{b_1(2 - 2\varepsilon - 5 a_1)}{a_1(2 - 2\varepsilon - 5 b_1)}\right).
     $$
3. *(Hybrid 1-step-to-$z_1$ + 2-step Buchstab, for $b_1 \le \frac{1}{4}$ and any $z_1 \in (z_0, a_1]$ with $b_1 + z_1 \le \frac{9}{20}$):*
   *Applying Buchstab's identity $S(\mathcal{B}_p;\, p) = S(\mathcal{B}_p;\, x^{z_1}) - \sum_{x^{z_1} \le q < p} S(\mathcal{B}_{p q};\, q) \le S(\mathcal{B}_p;\, x^{z_1}) - \sum_{x^{z_1} \le q < x^{a_1}} S(\mathcal{B}_{p q};\, q)$, bounding $\sum_{x^{a_1} \le p < x^{b_1}} S(\mathcal{B}_p;\, x^{z_1})$ above by Lemma 2.3 `(2.10)` and bounding $\sum_p \sum_{x^{a_q} \le q < x^{b_q}} S(\mathcal{B}_{p q};\, q)$ below via Lemma 2.1 (noting that for $c \mid P(q)$ we have $P^+(c) < q$ pointwise and $P^+(c) \le x^{b_q}$ uniformly across $[a_q, b_q]$, so the box lower bound `th_mon_box_lo(a1, b1, aq, bq, bq, pointwise_ordered=True)` supplies a valid uniform level $\vartheta_{\mathrm{eff}}(a_1, b_1; a_q, b_q)$!) gives*
   $$
   \frac{\log(b_1/a_1)}{e^\gamma}\left(\frac{1}{z_1} + \mathrm{err}_2(z_1) + \int_{z_0}^{z_1}\int_{z_0}^{t_2} \frac{\sup_{t_1 \in [a_1, b_1]}(\mathrm{ub}_3(t_1, t_2, t_3) - 1)}{t_2 t_3^2}\,dt_3\,dt_2 - \sum_{[a_q, b_q] \subset [z_1, a_1]} \left(\frac{1}{a_q} - \frac{1}{b_q}\right) f\!\left(\frac{\vartheta_{\mathrm{eff}} - b_1 - b_q}{b_q}\right)\right),
   $$
   *retaining only subcells $[a_q, b_q]$ where $(b_1, b_q) \in \mathbf{E}_2^{\mathrm{well}}(\vartheta_{\mathrm{eff}} - 2\delta)$.*

*Proof.* Every non-squarefree $n \in \mathcal{B}$ with $P^-(n) \ge x^\alpha$ is divisible by $p^2$ for some $x^\alpha \le p \le \sqrt{x}$, contributing $O(x^{1 - \alpha})$. Every squarefree $n \in \mathcal{B}$ with $P^-(n) \ge x^\alpha$ has $\Omega(n) \le 3$ ($4\alpha > 1$): those with $\Omega(n) \le 2$ contribute $+1$ to $S(\mathcal{B};\, x^\alpha)$ and $0$ to the double sum (Section 1(4)), while those with $\Omega(n) = 3$ contribute $1 - 1 = 0$. Expanding $S(\mathcal{B};\, x^\alpha) = S(\mathcal{B};\, x^{z_b}) - \sum_{x^{z_b} \le p < x^\alpha} S(\mathcal{B}_p;\, p)$ gives `(3.2)` (cross-checked in Step `[1]` of the certifier across all $45$ signatures for $\alpha \in \{\frac{285715}{10^6}, \frac{301}{1000}\}$). Parts (1)–(3) follow directly from Lemma 2.1, Proposition 2.2, and Lemma 2.3(2). $\square$

---

## 4. Pure Exact-$\mathbb{Q}$ Interval Arithmetic Certification and Proofs of Theorems 1–2

Every special function ($e^\gamma$, $\log$, $F$, $f$, $J(s) := \int_0^s (1 - f(r))\,dr$, $K_1(s) := \int_1^s (F(r) - 1)\,dr$, and $\omega$) and every 1D, 2D, 3D, and 4D integral is certified with **zero floating-point operations** in [`certify_twin_chen_pascadi_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_chen_pascadi_exact_Q.py) at fixed-point scale $S = 10^{15}$ and coordinate scale $Q = 10^6$, with fixed finite analytic margins $\delta = 10^{-6}$ (`DELTA_Q = 1`) and $\varepsilon = 10\delta = 10^{-5}$ (`EPS_Q = 10`):

1. **Special function tables (Step `[0]`):** Identically to our Codex-accepted `certify_goldbach_chen_233_384_exact_Q.py`:
   - Euler–Maclaurin at $N = 200$ certifies $\gamma \in [0.577215664, 0.577215665]$ and $e^\gamma \in [1.781072417, 1.781072418]$;
   - Second-order trapezoidal enclosures at step $1/M = 1/1000$ on $[1, 14]$ certify $F_{\mathrm{hi}}(14) - 1 \le 3.514 \times 10^{-9}$ and $1 - f_{\mathrm{lo}}(14) \le 1.9992 \times 10^{-8}$ (hence $\delta_{14} \le 2 \times 10^{-8}$);
   - Exact $U(u) = u\omega(u)$ rectangle enclosures on $[1, 10]$ certify $\omega(u) \le \omega_{\mathrm{tail,hi}} \le 0.56166287$ for all $u \ge 10$.
2. **Finite-$\varepsilon$ box-uniform Pascadi levels (`th1_box_lo`, `th_mon_box_lo`, `th3_box_lo`):** Concavity of $\vartheta(s)$ gives $\min_{[s_-, s_+]} \vartheta(s) = \min(\vartheta(s_-), \vartheta(s_+))$ exactly. Every $w_\delta$ clause subtracts $2\delta = 2\Delta_Q / Q$ directly inside $1 - 2 b_i - 2\delta$ and checks $v \ge y + 2\delta$; every `th_mon_box_lo` call guards the ordering ($u \le a_2$ in general, $u \le b_2$ when `pointwise_ordered=True` for $c \mid P(q)$, or $u \le b_2 \le a_1$ when $a_2 = 0$); every returned level subtracts $\varepsilon = 10\Delta_Q / Q = 10^{-5}$ directly. Each certifier branch executes the appropriate well-factorability guard $(b_1, \dots, b_r) \in \mathbf{E}_r^{\mathrm{well}}(\vartheta_{\mathrm{eff}} - 2\delta)$ with conservative fallback semantics:
   - in the 3D branch (`compute_G_sw_upper`, `integrate_t2_t3_ub3_cell_hi`), failure falls back to $\vartheta_{\mathrm{BV}} = \frac{1}{2} - \varepsilon$;
   - in the 2D lower-bound branches ($S_3', S_4'$ via `pair_lb_s`, and the Theorem 2 hybrid loop `S_p_cell_integral`), failure conservatively omits that linear-sieve lower-bound contribution (taking $0$ or retaining only the alternative Buchstab lower bound); in $S_5'$, cells failing the $\Phi$ inclusion test or having insufficient residual level $\vartheta_{\mathrm{eff}} - b_1 - b_2 \le 2 k_1$ are skipped, while well-factorability is enforced as a hard `require` guard (raising `RuntimeError` if violated; all three certified grids pass);
   - in the 4D upper-bound branches ($S_{15}', S_{16}'$), failure leaves the linear-sieve upper bound `lin_b` unavailable and retains the pure-switching upper bound;
   - in the 1D upper-bound branches ($S_6'$ and the Theorem 2 closed-form helper), failure omits that linear-sieve candidate and retains the competing Buchstab / switching upper bound;
   - while on the 1D single-prime Pascadi segments $[t_{\mathrm{mid}}, t_c]$ ($S_7'$) and $[t_c, t_{27,\mathrm{lo}}]$ ($S_{9,10}'$), the shared integrator checks `th_lo > b1` and the required inequality $2 b_1 + 2\delta \le \vartheta(b_1) - \varepsilon$ holds across the entire range $[\frac{1}{4}, t_{27,\mathrm{lo}}]$ by the analytic endpoint verification at $t_{27,\mathrm{lo}}$ in item 5 below (since $\vartheta(t) - 2 t$ is strictly decreasing on $[\frac{1}{4}, t_{27,\mathrm{lo}}]$).
3. **Closed-form inner $t_3$-integration and exact triangle/simplex decomposition:** Closed-form `J_bounds` / `K1_bounds` on $[t_{3,\mathrm{cut}}, \mathrm{cap}]$, BV tail $\delta_{14} / z_0$ on $[z_0, t_{3,\mathrm{cut}}]$, exact diagonal triangle weight $\frac{1}{a_2}\log\frac{b_2}{a_2} - (\frac{1}{a_2} - \frac{1}{b_2})$, and exact 3-simplex upper bound $\frac{L_{\mathrm{hi}}^3}{6 a}$.
4. **Switched constant $G_{\mathrm{sw}}(\frac{1}{5})$ (Step `[2]`):** Applying Lemma 2.3 `(2.7)` at $z_{\mathrm{sw}} = \frac{1}{5}$ certifies:
   - `grid_scale=1`: $G_{\mathrm{sw}}(\frac{1}{5}) \le 5.855701$ ($C_{\mathrm{sw}} \le 3.287739$);
   - `grid_scale=2`: $G_{\mathrm{sw}}(\frac{1}{5}) \le 5.836136$ ($C_{\mathrm{sw}} \le 3.276754$);
   - `grid_scale=3`: $G_{\mathrm{sw}}(\frac{1}{5}) \le 5.829686$ ($C_{\mathrm{sw}} := G_{\mathrm{sw}}(\frac{1}{5})/e^\gamma \le 3.273133$).
5. **Proof of Theorem 1 (Step `[3]`):** We apply Lemma 3.1 `(3.1)` with $\Phi(p_2, p_1) := \mathbf{1}(p_2^2 p_1^5 < x^{2 - 4 k_1})$ on $p_1 \in [x^{1/4}, x^{t_c})$ (and $1$ on $[x^{k_2}, x^{1/4})$):
   - $S_1'$ and $S_2'$ are lower-bounded by Lemma 2.3 `(2.8)` at $z = k_1, k_2$;
   - $S_3'$ and $S_4'$ take pointwise $\max(\text{0-step via }\vartheta_{\mathrm{mon},\delta} - \varepsilon,\; \text{1-step Buchstab down to } z_0 \text{ via BV} + \mathrm{ub}_3)$ on each 2D cell;
   - $S_5'$ includes **only** cells strictly contained inside $2 b_2 + 5 b_1 < 2 - 4 k_1$ (`phi_cell_status == 2`), using Pascadi $\vartheta(t_1) - \varepsilon$ (guarding $2 b_1 + 2\delta \le \vartheta_{\mathrm{eff}}$ and $b_1 + 2 b_2 + 2\delta \le \vartheta_{\mathrm{eff}}$ on every cell);
   - $S_6'$ takes pointwise $\min(\text{0-step via }\vartheta_{\mathrm{mon},\delta} - \varepsilon,\; \text{2-step Buchstab down to } z_0)$ via Lemma 2.3 `(2.10)`;
   - $S_7'$ uses Pascadi $\vartheta(t_1) - \varepsilon$ on $[\frac{1}{4}, t_c]$;
   - $S_{9,10}'$ splits $[t_c, \frac{1}{3})$ at $t_{27,\mathrm{lo}} = \frac{285709}{Q}$, $t_{27,\mathrm{hi}} = \frac{285715}{Q}$, and $t_{29} = \frac{29}{100}$:
     - On $[t_c, t_{27,\mathrm{lo}}]$: Pascadi $\vartheta(t_1) - \varepsilon$ (strictly well-factorable since $2 t_{27,\mathrm{lo}} + 2\delta = \frac{571420}{Q} \le \frac{571426}{Q} = \lfloor Q(\vartheta(t_{27,\mathrm{lo}}) - \varepsilon)\rfloor / Q < \frac{571426.5}{Q} = \vartheta(t_{27,\mathrm{lo}}) - \varepsilon$);
     - On the tiny bridge $[t_{27,\mathrm{lo}}, t_{27,\mathrm{hi}}]$: Bombieri–Vinogradov level $\vartheta_{\mathrm{BV}} = \frac{1}{2} - \varepsilon$ (in BOTH Mode A and Mode B);
     - On $[t_{27,\mathrm{hi}}, \frac{1}{3})$: Mode A uses $\vartheta_{\mathrm{BV}}$; Mode B uses **(I4)(C.2)** $\vartheta = 2 - 5 t - \varepsilon$ on $[t_{27,\mathrm{hi}}, t_{29}]$ and **(I4)(C.3)** $\vartheta = \frac{11}{20} - \varepsilon$ on $[t_{29}, \frac{1}{3} - \varepsilon']$ (with the remaining strip $[x^{1/3 - \varepsilon'}, x^{1/3})$ bounded above by $O(\varepsilon'\,\Pi_2(x))$ via the Bombieri–Vinogradov upper linear sieve of Mode A, and extending the positive upper-bound integral from $\frac{1}{3}$ to $t_{13,\mathrm{hi}} = \frac{333334}{Q} > \frac{1}{3}$ only increasing the upper bound);
   - $S_{12}', S_{13}', S_{14}'$ are upper-bounded by Proposition 2.2 using $C_{\mathrm{sw}}$ and the exact antiderivative $\int_{a_1}^{b_1} \frac{dt}{t(1-t)} = \log\frac{b_1(1-a_1)}{a_1(1-b_1)}$ times the exact cell maximum of the decreasing logarithm at $t = a_1$;
   - $S_{15}'$ and $S_{16}'$ are upper-bounded on 4D simplex-weighted cells (`S16'` includes EVERY cell intersecting $2 a_2 + 5 a_1 < 2 - 4 k_1$, i.e. `phi_cell_status >= 1`) by $\min(\text{linear sieve at cutoff } p_{\min} \text{ via Lemma 2.1(2) if } \mathbf{E}_4^{\mathrm{well}}(\vartheta_{\mathrm{eff}} - 2\delta),\; \text{switching via Proposition 2.2 } C_{\mathrm{sw}}\,\omega)$.

   At `grid_scale=3` (`60.06s`), Step `[3]` certifies the following bounds normalized by $\Pi_2(x)$ (valid up to $\pm O(\rho)$, plus $O(\varepsilon')$ for $S_{9,10}'(\text{FG})$):
   - $S_1'/\Pi_2(x) \ge 6.401919$, $S_2'/\Pi_2(x) \ge 3.635161$, $S_3'/\Pi_2(x) \ge 0.944331$, $S_4'/\Pi_2(x) \ge 1.569705$, $S_5'/\Pi_2(x) \ge 0.205116$;
   - $S_6'/\Pi_2(x) \le 6.723240$, $S_7'/\Pi_2(x) \le 0.676727$, $S_{9,10}'(\text{Pure/BV})/\Pi_2(x) \le 1.837408$, $S_{9,10}'(\text{FG})/\Pi_2(x) \le 1.494460$;
   - $S_{12}'/\Pi_2(x) \le 1.865809$, $S_{13}'/\Pi_2(x) \le 1.535886$, $S_{14}'/\Pi_2(x) \le 0.215071$, $S_{15}'/\Pi_2(x) \le 0.049020$, $S_{16}'/\Pi_2(x) \le 0.258878$;
   - Combining exact scale-$10^{15}$ integer numerators before display rounding yields:
     - **Theorem 1(a) (100% Pure Pascadi):** $c_{\mathrm{Pure}}^{(3)} = \frac{1195750440622421}{10^{15}} > 1.195750 > 1.1957$;
     - **Theorem 1(b) (Pascadi + Fouvry–Grupp 1989):** $c_{\mathrm{FG}}^{(3)} = \frac{1281487621860944}{10^{15}} > 1.281487 > 1.2814$.
   Taking $\liminf_{x \to \infty}$ first and then sending $\rho \to 0^+$ (and $\varepsilon' \to 0^+$ in Mode B) proves Theorem 1.
6. **Proof of Theorem 2 (Step `[4]`):** Applying Lemma 3.2 `(3.2)` at $z_b = \frac{31}{200}$ (100% Pure Pascadi, zero Fouvry–Grupp) at `grid_scale=3` certifies $S(\mathcal{B};\, x^{31/200}) / \Pi_2(x) \ge 3.535479 - O(\rho)$, and:
   - $\alpha = \frac{285715}{10^6} > \frac{2}{7}$: $\mathrm{sub} \le 3.140924$, $\mathrm{sw} \le 0.152804 \implies c_{2/7}^{(3)} \ge \frac{241752629199388}{10^{15}} > 0.241752 > 0.2417$;
   - $\alpha = \frac{29}{100}$: $\mathrm{sub} \le 3.235931$, $\mathrm{sw} \le 0.126218 \implies c_{29/100}^{(3)} \ge \frac{173331072704006}{10^{15}} > 0.173331 > 0.1733$;
   - $\alpha = \frac{3}{10}$: $\mathrm{sub} \le 3.445258$, $\mathrm{sw} \le 0.074311 \implies c_{3/10}^{(3)} \ge \frac{15911720255757}{10^{15}} > 0.015911 > 0.0159$;
   - $\alpha = \frac{301}{1000}$: $\mathrm{sub} \le 3.465255$, $\mathrm{sw} \le 0.069889 \implies c_{301/1000}^{(3)} \ge \frac{336442256518}{10^{15}} > 0.000336 > 0.0003$.

   Since $\pi_{1,2}(x;\, x^\alpha) \ge \pi_{1,2}^{\mathrm{trunc}}(x;\, x^\alpha)$ and $\pi_{1,2}(x;\, x^{2/7}) \ge \pi_{1,2}(x;\, x^{285715/10^6})$ by monotonicity in $\alpha$, taking $\liminf_{x \to \infty}$ first and then sending $\rho \to 0^+$ proves Theorem 2. $\blacksquare$
