# Phase 31 (Package #37 — Route A): Quantitative Pretentious-Character and Siegel-Zero Parity-Breaking for Twin Primes ($\frac{5}{8}$) and Binary Goldbach ($\frac{233}{384}$)

## 1. Overview & Scope

Following the completion of Route B (Package #36, `zero_p4_weighted_type2_proof.md`), this package executes **Route A**: converting our triply well-factorable linear-sieve cushions for Twin Primes (Pascadi's published distribution level $\vartheta = \frac{5}{8}$, plus optional Fouvry–Grupp on $[\frac{2}{7}, \frac{1}{3}]$) and Binary Goldbach (Package #1's uniform-residue level $\vartheta = \frac{233}{384}$) into **asymptotic sufficient parity-breaking criteria with explicit leading constants and exact-$\mathbb{Q}$-certified thresholds**, implemented in `certify_siegel_pretentious_parity_breaking_exact_Q.py`.

*Scope clarification:* The underlying linear-sieve bounds ($L_S, U_3, c_{\mathrm{Chen}}$) take the upstream analytic distribution and switching theorems (Pascadi $\frac{5}{8}$, Fouvry–Grupp, and Package #1 $\frac{233}{384}$) as inputs, and standard asymptotic $o(1)$ / $O(\cdot)$ error terms from Selberg's 2D sieve, Pólya–Vinogradov, and small/non-squarefree truncation remain in the analytic lemmas. Neither the certifier nor Theorem 4 proves the required character-correlation estimate $\delta_{\mathrm{corr}} \le 0$ along a sequence of characters, and the Siegel-regime hypotheses are formulated directly in terms of $L(1, \chi)\log x$ or $L(1, \chi)\log q$ (without asserting a separate numerical conversion to the real zero location $1 - \beta_0$).

Our framework operates on any real completely multiplicative function $\chi : \mathbb{N} \to [-1, +1]$ (in particular, any primitive real Dirichlet character $\chi \pmod q$ of conductor $q \ge 3$):
1. **Exact Bivariate Polynomial Identity**: For all $u, v \in [-1, +1]$, $\frac{1 - uv}{2} + \frac{(1+u)(1+v)}{2} = \frac{1+u}{2} + \frac{1+v}{2}$, converting the one-sided character weight $\frac{1 - \chi(n)}{2}$ into a pointwise lower bound on primes minus $\chi$-anomalous semiprimes weighted by $\gamma_\chi(p) := \frac{1 + \chi(p)}{2} \in [0, 1]$.
2. **Modulus-Free 2D Selberg Upper Bound**: Applying Halberstam–Richert's 2D Selberg sieve (explicit leading constant $8$ on $\Pi(x)$ uniformly over $p \in [x^z, x^{1-z}]$) eliminates modulus restrictions on $\chi$ inside the composite upper bound.
3. **Exact Elementary Dirichlet-Hyperbola Annulus Identity (Zero $L'(1, \chi)$)**: For any primitive real Dirichlet character $\chi \pmod q$ ($q \ge 3$), the non-negative convolution $r_\chi = 1 * \chi \ge 0$ satisfies $r_\chi(p) = 2 \gamma_\chi(p)$ on primes and $\sum_{z < n \le y} \frac{r_\chi(n)}{n} = L(1, \chi) \log\frac{y}{z} + O(q^{1/2} z^{-1/2} (\log q)\log(2y/z))$ — cancelling $L'(1, \chi)$ identically on $(x^z, x^{1-z}]$ for all $q \le x^{z - \delta}$. Stieltjes integration by parts reduces the entire $\chi$-anomalous semiprime penalty to an **exact rational multiple** $K \cdot L(1, \chi)\log x$.
4. **Uniform Prime-Splitting Density Version (No Modulus Restriction)**: For an arbitrary completely multiplicative $\chi : \mathbb{N} \to [-1, +1]$ (not necessarily a Dirichlet character), Stieltjes integration against $\psi_\chi^+(u) := \sum_{p \le u} \gamma_\chi(p)\log p \le \varepsilon_+ u$ yields an explicit exact-$\mathbb{Q}$ prime-splitting tolerance $\varepsilon_* > 0$.

---

## 2. Notation, Coprimality Convention, and Elementary Analytic Lemmas

Let $x$ (for Twin Primes) or even $N = x$ (for Binary Goldbach) be a large parameter:
- **Twin Primes**: $\mathcal{B} = \mathcal{B}^{\mathrm{Twin}}(x) := \{p + 2 : 2 < p \le x - 2\}$, prime count $\Pi_1(x) := \#\{n \in \mathcal{B}^{\mathrm{Twin}}(x) : n \text{ prime}\}$, and Hardy–Littlewood main term $\Pi(x) = \Pi_2(x) := 2 C_2 \frac{x}{(\log x)^2}$, with $C_2 = \prod_{p > 2}(1 - (p-1)^{-2})$.
- **Binary Goldbach**: $\mathcal{B} = \mathcal{B}^{\mathrm{Gold}}(N) := \{N - p : p < N - 1,\; (N - p, N) = 1\}$ (removing $p \mid N$ and the single element $n = 1$ if $N - 1$ is prime — at most $\omega(N) + 1$ elements — so every $n \in \mathcal{B}^{\mathrm{Gold}}(N)$ satisfies $n \ge 2$ and $\Omega(n) \ge 1$), prime count $\Pi_1(N) := \#\{n \in \mathcal{B}^{\mathrm{Gold}}(N) : n \text{ prime}\}$ (counting **ordered** prime pairs $(p, q)$ with $p + q = N$ and $p, q \nmid N$), and Hardy–Littlewood main term $\Pi(N) = \Pi_G(N) := 2 C_2 \prod_{p \mid N,\, p > 2} \frac{p-1}{p-2} \frac{N}{(\log N)^2}$.

On both sequences, the sifting condition $(n, P_2(x^z)) = 1$ (resp. $(n, P_N(N^z)) = 1$) coincides identically with $P^-(n) \ge x^z$. Non-squarefree rough integers contribute $\ll x^{1-z} = o(\Pi(x))$, and rough integers $n \le x^\eta$ (any fixed $\eta \in (0, 1)$) contribute $\le x^\eta = o(\Pi(x))$ (with bounded weight since $\Omega(n) \le \lfloor 1/z \rfloor$).

### Lemma 2.1 (Exact Bivariate Real-Character Identity)
For all $u, v \in \mathbb{R}$,
$$(1 - u v) + (1 + u)(1 + v) = (1 + u) + (1 + v).$$
Consequently, for any completely multiplicative function $\chi : \mathbb{N} \to [-1, +1]$, setting $\gamma_\chi(p) := \frac{1 + \chi(p)}{2} \in [0, 1]$, every semiprime $n = p_1 p_2$ ($p_1 < p_2$) satisfies
$$\frac{1 - \chi(p_1 p_2)}{2} = \gamma_\chi(p_1) + \gamma_\chi(p_2) - 2 \gamma_\chi(p_1)\gamma_\chi(p_2) \;\le\; \gamma_\chi(p_1) + \gamma_\chi(p_2) = \sum_{p \mid n} \gamma_\chi(p),$$
with equality whenever $\chi(p_1) = -1$ or $\chi(p_2) = -1$. *(Verified symbolically in $\mathbb{Z}[u, v]$ and exhaustively over $\{-1, 0, +1\}^2$ by `verify_symbolic_algebraic_identities()`.)*

### Lemma 2.2 (Uniform 2D Selberg Upper Bound on Shifted-Prime Multiples)
Fix $z \in (0, \frac{1}{2})$. Uniformly over all primes $p \in [x^z, x^{1-z}]$ (and all even $N = x$ for Goldbach),
$$\#\bigl\{ q \le x/p : q \text{ prime},\; p q \in \mathcal{B} \bigr\} \;\le\; \bigl(8 + o_z(1)\bigr) \frac{\Pi(x)}{p \bigl(1 - \frac{\log p}{\log x}\bigr)^2}.$$

*Proof.* Set $y := x/p \in [x^z, x^{1-z}]$, so $\log y = (1 - t_p)\log x \ge z \log x$ uniformly.
- For Twin Primes, $p > 2$ is an odd prime and $q \le y$ must satisfy $q$ and $p q - 2$ both prime. Applying Selberg's 2-dimensional $\Lambda^2$ upper-bound sieve to $f(m) = m(p m - 2)$ on $m \le y$ (Halberstam–Richert, *Sieve Methods*, Theorem 5.7, with discriminant parameter $E = 2 p \le 2 x$ so $\frac{\log\log(3E)}{\log y} \ll \frac{\log\log x}{z \log x} = o_z(1)$) gives
  $$\#\{q \le y : q,\; p q - 2 \text{ prime}\} \;\le\; \bigl(8 + o_z(1)\bigr) \cdot 2 C_2 \frac{p - 1}{p - 2} \frac{y}{(\log y)^2} = \bigl(8 + o_z(1)\bigr) \frac{\Pi_2(x)}{p(1 - t_p)^2},$$
  since $\frac{p-1}{p-2} = 1 + O(x^{-z})$.
- For Binary Goldbach, every $n \in \mathcal{B}^{\mathrm{Gold}}(N)$ satisfies $(n, N) = 1$, so $p \mid N$ yields zero solutions; for $p \nmid N$ ($p$ odd prime), $f(m) = m(N - p m)$ has $\omega(2) = 1$, $\omega(\ell) = 1$ for odd $\ell \mid N p$, and $\omega(\ell) = 2$ for $\ell \nmid N p$, with $E = p N \le x^2$. Halberstam–Richert Theorem 5.7 gives the identical leading constant $8$:
  $$\#\{q \le N/p : q,\; N - p q \text{ prime}\} \;\le\; \bigl(8 + o_z(1)\bigr) \cdot 2 C_2 \prod_{\substack{\ell \mid N \\ \ell > 2}} \frac{\ell - 1}{\ell - 2} \cdot \frac{p - 1}{p - 2} \frac{y}{(\log y)^2} = \bigl(8 + o_z(1)\bigr) \frac{\Pi_G(N)}{p(1 - t_p)^2}. \qquad \square$$

### Lemma 2.3 (Elementary Dirichlet-Hyperbola Annulus Bound — Zero $L'(1, \chi)$)
Let $\chi \pmod q$ ($q \ge 3$) be any primitive real Dirichlet character, and set $r_\chi(n) := (1 * \chi)(n) = \sum_{d \mid n} \chi(d)$. Then:
1. $r_\chi(n) \ge 0$ for every integer $n \ge 1$ (since $r_\chi$ is multiplicative and $r_\chi(p^k) \in \{k+1, 1, \frac{1+(-1)^k}{2}\} \ge 0$ on prime powers), and $r_\chi(p) = 1 + \chi(p) = 2 \gamma_\chi(p)$ on every prime $p$.
2. For all $1 \le z < y$,
   $$\sum_{z < n \le y} \frac{r_\chi(n)}{n} = L(1, \chi) \log\frac{y}{z} + O\!\left(\frac{\sqrt{q}\log q \cdot \log(2 y / z)}{\sqrt{z}}\right).$$
3. Consequently, for any fixed $0 < a < b < 1$ and $\delta > 0$, uniformly over all primitive real characters $\chi \pmod q$ with $q \le x^{a - \delta}$,
   $$8 \sum_{x^a \le p \le x^b} \frac{\gamma_\chi(p)}{p \bigl(1 - \frac{\log p}{\log x}\bigr)^2} \;\le\; 4 \left(\frac{1}{1 - b} - \frac{1}{1 - a}\right) L(1, \chi) \log x \;+\; O_{a,b,\delta}\!\left(x^{-\delta/2} (\log x)^2 + x^{-a}\right).$$

*Proof.* Write $A(u) := \sum_{m \le u} \chi(m)$; by Pólya–Vinogradov, $|A(u)| \le \sqrt{q}\log q$ for all $u \ge 0$ and $q \ge 3$. Splitting $n = d m \in (z, y]$ at $d \le \sqrt{z}$ versus $d > \sqrt{z}$:
- For $d \le \sqrt{z}$: $z/d \ge \sqrt{z} \ge 1$, so $\sum_{z/d < m \le y/d} \frac{1}{m} = \log\frac{y}{z} + O(d/z)$. Summing against $\chi(d)/d$ and using $\sum_{d \le \sqrt{z}} \frac{\chi(d)}{d} = L(1, \chi) + O(\sqrt{q}\log q / \sqrt{z})$ (via Abel summation on $A(u)$) yields $L(1, \chi)\log(y/z) + O(\sqrt{q}\log q \cdot \log(2y/z)/\sqrt{z})$.
- For $d > \sqrt{z}$: $m < y/\sqrt{z}$, and Abel summation gives $|\sum_{U < d \le V} \frac{\chi(d)}{d}| \le \frac{3\sqrt{q}\log q}{U}$ with $U = \max(\sqrt{z}, z/m)$. Summing over $m \le \sqrt{z}$ ($U = z/m$) gives $O(\sqrt{q}\log q / \sqrt{z})$, and summing over $\sqrt{z} < m < y/\sqrt{z}$ ($U = \sqrt{z}$) gives $O(\sqrt{q}\log q \cdot \log(2y/z)/\sqrt{z})$.

This proves (2). For (3), the possible single prime $p = x^a$ contributes at most $8 x^{-a} (1-a)^{-2} = O_{a}(x^{-a})$. For $x^a < p \le x^b$, since $8\gamma_\chi(p) = 4 r_\chi(p)$ and $r_\chi(n) \ge 0$, we bound the prime sum by $4 \sum_{x^a < n \le x^b} \frac{r_\chi(n)}{n (1 - \frac{\log n}{\log x})^2}$. Setting $R(t) := \sum_{x^a < n \le x^t} \frac{r_\chi(n)}{n} = L(1, \chi)(t - a)\log x + E(t)$ with $|E(t)| \ll \sqrt{q}\log q \cdot \log x \cdot x^{-a/2}$ uniformly on $t \in [a, b]$ and $\phi(t) := (1-t)^{-2}$ ($\phi'(t) = 2(1-t)^{-3} > 0$), exact Stieltjes integration by parts gives
$$4 \int_a^b \phi(t)\, dR(t) = 4 \phi(b) R(b) - 4 \int_a^b R(t) \phi'(t)\, dt = 4 L(1, \chi)\log x \int_a^b \phi(t)\, dt + O_{a,b}\!\left(\frac{\sqrt{q}\log q \log x}{x^{a/2}}\right),$$
and $\int_a^b (1-t)^{-2} dt = (1-b)^{-1} - (1-a)^{-1}$. For $q \le x^{a-\delta}$, the error is $O_{a,b,\delta}(x^{-\delta/2}(\log x)^2) = o(1)$. $\square$

### Lemma 2.4 (Modulus-Free Uniform Prime-Splitting Density Reduction)
Let $\chi : \mathbb{N} \to [-1, +1]$ be ANY completely multiplicative function (no periodicity or modulus restriction) satisfying $\psi_\chi^+(u) := \sum_{p \le u} \gamma_\chi(p)\log p \le \varepsilon_+ u$ for all $u \in [x^a, x^b]$ ($0 < a < b < 1$). Then for all $x > e^{2/(1-b)}$,
$$8 \sum_{x^a < p \le x^b} \frac{\gamma_\chi(p)}{p \bigl(1 - \frac{\log p}{\log x}\bigr)^2} \;\le\; 8 \varepsilon_+ \left(\log\frac{b(1-a)}{a(1-b)} + \frac{1}{1-b} - \frac{1}{1-a}\right) \;+\; O_{a,b}\!\left(\frac{\varepsilon_+}{\log x}\right).$$

*Proof.* Put $g(u) := \bigl(u \log u \cdot (1 - \frac{\log u}{\log x})^2\bigr)^{-1}$. On $[x^a, x^b]$, $\frac{g'(u)}{g(u)} = -\frac{1}{u} - \frac{1}{u \log u} + \frac{2}{u \log x (1 - \frac{\log u}{\log x})} < 0$ whenever $\log x > \frac{2}{1-b}$, so $-g'(u) > 0$. By Stieltjes integration by parts and $\psi_\chi^+(x^a) \ge 0$:
$$\int_{x^a}^{x^b} g(u)\, d\psi_\chi^+(u) \le \psi_\chi^+(x^b) g(x^b) + \int_{x^a}^{x^b} \psi_\chi^+(u)(-g'(u))\, du \le \varepsilon_+ x^b g(x^b) + \varepsilon_+ \int_{x^a}^{x^b} u(-g'(u))\, du.$$
Integrating the last term by parts gives $\int_{x^a}^{x^b} u(-g'(u))\, du = [-u g(u)]_{x^a}^{x^b} + \int_{x^a}^{x^b} g(u)\, du$; the upper boundary $x^b g(x^b)$ cancels identically, leaving $\frac{1}{a(1-a)^2 \log x} + \int_a^b \frac{dt}{t(1-t)^2}$ (substituting $u = x^t$). Finally, $\frac{d}{dt}[\log\frac{t}{1-t} + \frac{1}{1-t}] = \frac{1}{t} + \frac{1}{1-t} + \frac{1}{(1-t)^2} = \frac{1}{t(1-t)^2}$ (verified symbolically in $\mathbb{Z}[t]$). $\square$

---

## 3. Theorem 1: $S_\alpha$ Pretentious-Character and Siegel-Zero Parity-Breaking

For $\alpha \in (\frac{1}{4}, \frac{1}{3})$, every squarefree $n \in S_\alpha(\mathcal{B}) := \{n \in \mathcal{B} : P^-(n) \ge x^\alpha\}$ satisfies $n \ge 2$ and $\Omega(n) \in \{1, 2, 3\}$. Applying Lemma 2.1 on $\Omega = 2$, $\frac{1 - \chi(p)}{2} \le 1$ on $\Omega = 1$, and $\frac{1 - \chi(n)}{2} \le 1$ on $\Omega = 3$:
$$\sum_{\substack{n \in S_\alpha(\mathcal{B}) \\ n \text{ prime}}} 1 \;\ge\; \frac{1}{2} |S_\alpha(\mathcal{B})| - \frac{1}{2} \sum_{n \in S_\alpha(\mathcal{B})} \chi(n) - |P_3 \cap S_\alpha(\mathcal{B})| - \sum_{\substack{n = p_1 p_2 \in S_\alpha(\mathcal{B}) \\ \mu^2(n)=1}} \sum_{p \mid n} \gamma_\chi(p) - O_\alpha(x^{1-\alpha}).$$
Define the **unnormalized $\Pi$-scale sieve cushion** $M_S(\alpha) := \frac{1}{2}(L_S(\alpha) - 2 U_3(\alpha))$ (where $L_S(\alpha)$ is our exact-$\mathbb{Q}$ lower bound on $|S_\alpha(\mathcal{B})|/\Pi(x)$ and $U_3(\alpha)$ is our exact-$\mathbb{Q}$ upper bound on $|P_3 \cap S_\alpha(\mathcal{B})|/\Pi(x)$), and the one-sided character correlation
$$\delta_{\mathrm{corr}}(\chi; S_\alpha) := \limsup_{x \to \infty} \frac{1}{\Pi(x)} \sum_{n \in S_\alpha(\mathcal{B})} \chi(n).$$
*(Note: $M_S(\alpha)$ is unnormalized on the $\Pi(x)$ scale, whereas Package #35's $\lambda_*(\alpha) = (L_S(\alpha) - 2 U_3(\alpha))/L_S(\alpha)$ was normalized by $L_S(\alpha)$.)*

Combining with Lemma 2.2 and Lemma 2.3 (resp. Lemma 2.4) yields:

### Theorem 1 (Certified $S_\alpha$ Siegel-Zero & Pretentious Thresholds)
*Given the upstream triply well-factorable distribution inputs (at default `scale=2`, verified by `certify_siegel_pretentious_parity_breaking_exact_Q.py`):*
For each problem and cutoff $\alpha \in (\frac{1}{4}, \frac{1}{3})$ in the table below, set $K_S(\alpha) := 4(\frac{1}{\alpha} - \frac{1}{1-\alpha}) = \frac{4(1 - 2\alpha)}{\alpha(1-\alpha)} \in \mathbb{Q}_{>0}$ and $J_S(\alpha) := 8\int_\alpha^{1-\alpha} \frac{dt}{t(1-t)^2}$.
1. **Siegel-Zero Regime ($q \le x^{\alpha - \delta}$)**: Along any sequence of scales $x \to \infty$ (for Goldbach, even $N = x \to \infty$) equipped with primitive real characters $\chi \pmod q$ ($3 \le q \le x^{\alpha - \delta}$, fixed $\delta > 0$),
   $$\liminf \frac{\Pi_1(x)}{\Pi(x)} \;\ge\; M_S(\alpha) - \frac{1}{2}\delta_{\mathrm{corr}}(\chi; S_\alpha) - K_S(\alpha) \cdot \limsup \bigl(L(1, \chi)\log x\bigr).$$
   In particular, if $\delta_{\mathrm{corr}}(\chi; S_\alpha) \le 0$ and $\limsup (L(1, \chi)\log x) < \Theta_x(\alpha) := M_S(\alpha)/K_S(\alpha)$, then $\liminf \Pi_1(x)/\Pi(x) > 0$ (yielding infinitely many twin primes, resp. $\gg \Pi_G(N)$ Goldbach representations along those even $N$).
   *Conductor-scale corollary:* Along conductors $q \to \infty$ with $B := \limsup (L(1, \chi)\log q) < \Theta_q(\alpha) := \alpha \Theta_x(\alpha)$, choose $0 < \delta < \alpha$ so that $B < (\alpha - \delta)\Theta_x(\alpha)$ and set $x := \lceil q^{1/(\alpha - \delta)} \rceil$ for Twin Primes, resp. $N = x := 2 \lceil \frac{1}{2} q^{1/(\alpha - \delta)} \rceil$ for Binary Goldbach. Then $q \le x^{\alpha - \delta}$ and $\limsup L(1, \chi)\log x = \frac{B}{\alpha - \delta} < \Theta_x(\alpha)$, so if $\delta_{\mathrm{corr}}(\chi; S_\alpha) \le 0$ holds **on these chosen scales $x$**, then $\liminf \Pi_1(x)/\Pi(x) > 0$ (with limiting exponent $1/\alpha$).
2. **Modulus-Free Uniform Prime-Splitting Regime**: For ANY completely multiplicative $\chi : \mathbb{N} \to [-1, +1]$ with $\psi_\chi^+(u) \le \varepsilon_+ u$ on $u \in [x^\alpha, x^{1-\alpha}]$,
   $$\liminf \frac{\Pi_1(x)}{\Pi(x)} \;\ge\; M_S(\alpha) - \frac{1}{2}\delta_{\mathrm{corr}}(\chi; S_\alpha) - J_S(\alpha)\,\varepsilon_+;$$
   at $\delta_{\mathrm{corr}} \le 0$, any $\varepsilon_+ < \varepsilon_*(\alpha) := M_S(\alpha) / J_S^{\mathrm{hi}}(\alpha)$ breaks parity.

| Problem (Level) | Cutoff $\alpha$ | Certified $M_S(\alpha)$ | $K_S(\alpha)$ Upper | $L(1,\chi)\log x$ Threshold $\Theta_x$ | Limiting $L(1,\chi)\log q$ Threshold $\Theta_q$ | Uniform $\varepsilon_+$ Threshold $\varepsilon_*$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Twin (Pure $\frac{5}{8}$)** | $0.250001$ | $\ge 0.111447$ | $\le 10.666596$ | $\ge 0.010448$ | $\ge 0.002612$ | $\ge 0.002864$ |
| **Twin (Pure $\frac{5}{8}$)** | $0.256000$ | $\ge 0.116808$ | $\le 10.248656$ | $\ge 0.011397$ | $\ge 0.002917$ | $\ge 0.003109$ |
| **Twin (Pure $\frac{5}{8}$)** | **$0.260000$** | $\ge 0.116384$ | $\le 9.979210$ | **$\ge 0.011662$** | $\ge 0.003032$ | **$\ge 0.003171$** |
| **Twin (Pure $\frac{5}{8}$)** | **$0.265000$** | $\ge 0.111367$ | $\le 9.652163$ | $\ge 0.011538$ | **$\ge 0.003057$** ($1/\alpha = \frac{200}{53}$) | $\ge 0.003125$ |
| **Twin (Pure $\frac{5}{8}$)** | $0.273300$ | $\ge 0.092006$ | $\le 9.131597$ | $\ge 0.010075$ | $\ge 0.002753$ | $\ge 0.002713$ |
| **Twin (Pure $\frac{5}{8}$)** | $0.280000$ | $\ge 0.066265$ | $\le 8.730159$ | $\ge 0.007590$ | $\ge 0.002125$ | $\ge 0.002034$ |
| **Goldbach ($\frac{233}{384}$)** | $0.250001$ | $\ge 0.031353$ | $\le 10.666596$ | $\ge 0.002939$ | $\ge 0.000734$ | $\ge 0.000805$ |
| **Goldbach ($\frac{233}{384}$)** | **$0.250500$** | $\ge 0.031317$ | $\le 10.631173$ | $\ge 0.002945$ | $\ge 0.000737$ | **$\ge 0.000807$** |
| **Goldbach ($\frac{233}{384}$)** | **$0.251000$** | $\ge 0.031224$ | $\le 10.595802$ | **$\ge 0.002946$** | **$\ge 0.000739$** ($1/\alpha = \frac{1000}{251}$) | $\ge 0.000807$ |
| **Goldbach ($\frac{233}{384}$)** | $0.253500$ | $\ge 0.029918$ | $\le 10.420754$ | $\ge 0.002871$ | $\ge 0.000727$ | $\ge 0.000784$ |
| **Goldbach ($\frac{233}{384}$)** | $0.256000$ | $\ge 0.027203$ | $\le 10.248656$ | $\ge 0.002654$ | $\ge 0.000679$ | $\ge 0.000724$ |

*(Two additional interior Twin/Goldbach grid points $\alpha = 0.253000$ and $\alpha = 0.252000$ are also verified in stdout.)*

---

## 4. Theorem 2: Zero-$P_3$ Chen-Weighted Pretentious and Siegel-Zero Parity-Breaking

Now replace $S_\alpha$ by the normalized classical Wu/Chen weight $w_{\mathrm{Chen}}(n) := \frac{1}{4} W_{\mathrm{Chen}}(n)$ supported on rough integers $P^-(n) \ge x^{k_1}$, with $(k_1, k_2, t_c) = (\frac{877}{10000}, \frac{1515}{10000}, \frac{277}{1000})$ for Twin Primes and $(\frac{85}{1000}, \frac{148}{1000}, \frac{260}{1000})$ for Binary Goldbach.

**Exact All-Size Sign & Symmetric Envelope Properties** *(verified exhaustively in exact $\mathbb{Q}$ by `verify_chen_all_size_sign_and_monotonicity`, with `hi_cut = 0` and conservative $S_{13}$ gating crediting $s_{13} = 1$ only when $\mathrm{lo}_5(s_0) + \mathrm{lo}_5(s_1) + 2\mathrm{lo}_5(s_2) \ge 1$ guarantees $p_1 p_2 p_3^2 \ge x$)*:
1. On rough primes ($\Omega = 1$): $w_{\mathrm{Chen}}(p) \le 1$ everywhere, with equality for $p \ge x^{1/3}$.
2. On **all** rough squarefree $\Omega \ge 3$ in $[1, x]$: $w_{\mathrm{Chen}}(n) \le 0$ identically (`max = 0` across `784` Twin and `852` Goldbach $\Phi$-corner evaluations). Since $\frac{1 - \chi(n)}{2} \ge 0$, every $\Omega \ge 3$ term satisfies $\frac{1 - \chi(n)}{2} w_{\mathrm{Chen}}(n) \le 0$ and is discarded (**zero $P_3$ remainder**).
3. On rough squarefree semiprimes $n = p_1 p_2 \in (x^{99/100}, x]$ ($x^{k_1} \le p_1 < p_2$, so $p_2 > x^{0.495} > x^{1/3}$; discarded small rough integers $n \le x^{99/100}$ have bounded weight since $\Omega(n) \le \lfloor 1/k_1 \rfloor$ and contribute $O_{k_1}(x^{99/100}) = o(\Pi(x))$): $w_{\mathrm{Chen}}(p_1 p_2) = \omega(t_1)$ is piecewise constant and **monotone non-decreasing** in $t_1 = \frac{\log p_1}{\log x}$:
   $$\omega(t) := \begin{cases} \frac{1}{4}, & t \in [k_1, k_2), \\ \frac{1}{2}, & t \in [k_2, t_c), \\ \frac{3}{4}, & t \in [t_c, \frac{1}{3}), \\ 1, & t \in [\frac{1}{3}, \frac{1}{2}]. \end{cases}$$
   Define the **symmetric envelope** $W(t) := \omega(\min(t, 1 - t))$ on $[k_1, 1 - k_1]$ (explicitly taking the higher adjacent value at reflected jump points $t \in \{\frac{2}{3}, 1 - t_c, 1 - k_2\}$, which affects neither the integrals nor the $O_{k_1}(x^{-k_1})$ prime-atom terms). Then for **every** rough squarefree semiprime $n = p_1 p_2 \in (x^{99/100}, x]$ — **including balanced semiprimes with $x^{0.495} < p_2 < \sqrt{x}$**:
   - For the smaller divisor $p_1$: $t_1 < \frac{1}{2} \implies \min(t_1, 1 - t_1) = t_1 \implies W(t_1) = \omega(t_1) = w_{\mathrm{Chen}}(n)$.
   - For the larger divisor $p_2$: both $t_2 > t_1$ and $1 - t_2 \ge t_1$ (since $p_1 p_2 \le x$), hence $\min(t_2, 1 - t_2) \ge t_1$, and monotonicity of $\omega$ gives $W(t_2) = \omega(\min(t_2, 1 - t_2)) \ge \omega(t_1) = w_{\mathrm{Chen}}(n)$!

Consequently, applying Lemma 2.1 on $P_2$ and then applying Lemma 2.2 **once** to the single sum over all prime divisors $p \in [x^{k_1}, x^{1 - k_1}]$ weighted by $W(t_p)\gamma_\chi(p)$ gives
$$\sum_{\substack{n = p_1 p_2 \in \mathcal{B},\, \mu^2(n)=1 \\ n > x^{99/100},\, p_1 \ge x^{k_1}}} w_{\mathrm{Chen}}(n) \sum_{p \mid n} \gamma_\chi(p) \;\le\; \sum_{x^{k_1} \le p \le x^{1 - k_1}} W(t_p)\,\gamma_\chi(p)\,\#\{q \le x/p : q \text{ prime},\; p q \in \mathcal{B}\},$$
which, after dividing by $\Pi(x)$, by Lemma 2.2 and Lemma 2.3 (resp. Lemma 2.4) over the 7-piece symmetric partition of $[k_1, 1 - k_1]$ is bounded by $\mathcal{K}_{\mathrm{Chen}} \cdot L(1, \chi)\log x + o(1)$ (resp. $\mathcal{J}_{\mathrm{Chen}} \cdot \varepsilon_+ + o(1)$), where:
$$\mathcal{K}_{\mathrm{Chen}} := 4 \int_{k_1}^{1-k_1} \frac{W(t)}{(1-t)^2}\, dt = \sum_{j=1}^7 4 w_j \left(\frac{1}{1 - b_j} - \frac{1}{1 - a_j}\right) \in \mathbb{Q}_{>0}, \qquad \mathcal{J}_{\mathrm{Chen}} := 8 \int_{k_1}^{1-k_1} \frac{W(t)}{t(1-t)^2}\, dt:$$
- Twin ($k_1 = \frac{877}{10000}$): $\mathcal{K}_{\mathrm{Chen}} = \frac{3562123879589091277}{183091124340079518} \in [19.455470,\, 19.455471]$, $\mathcal{J}_{\mathrm{Chen}} \in [61.780821,\, 61.780822]$.
- Goldbach ($k_1 = \frac{85}{1000}$): $\mathcal{K}_{\mathrm{Chen}} = \frac{4302800083}{212487522} \in [20.249660,\, 20.249661]$, $\mathcal{J}_{\mathrm{Chen}} \in [63.962371,\, 63.962372]$.

### Theorem 2 (Certified Zero-$P_3$ Chen-Weighted Siegel-Zero & Pretentious Thresholds)
*Given the upstream triply well-factorable distribution inputs (at default `scale=2`, verified by `certify_siegel_pretentious_parity_breaking_exact_Q.py`):*
Write $\delta_{\mathrm{corr}}(\chi; w_{\mathrm{Chen}}) := \limsup \Pi(x)^{-1} \sum_{n \in \mathcal{B}} \chi(n) w_{\mathrm{Chen}}(n)$.
1. **Siegel-Zero Regime ($q \le x^{k_1 - \delta}$)**: Along any sequence of scales $x \to \infty$ (even $N = x$ for Goldbach) equipped with primitive real characters $\chi \pmod q$ ($3 \le q \le x^{k_1 - \delta}$, fixed $\delta > 0$),
   $$\liminf \frac{\Pi_1(x)}{\Pi(x)} \;\ge\; \frac{1}{2} c_{\mathrm{Chen}} - \frac{1}{2}\delta_{\mathrm{corr}}(\chi; w_{\mathrm{Chen}}) - \mathcal{K}_{\mathrm{Chen}} \cdot \limsup\bigl(L(1, \chi)\log x\bigr).$$
   For a positive anomaly penalty $P := \mathcal{K}_{\mathrm{Chen}} \limsup(L(1, \chi)\log x)$, strict parity-breaking holds whenever $\delta_{\mathrm{corr}} < c_{\mathrm{Chen}} - 2 P$ (so $c_{\mathrm{Chen}}$ is the **zero-penalty correlation intercept**). At $\delta_{\mathrm{corr}} \le 0$, strict parity-breaking holds whenever $\limsup (L(1, \chi)\log x) < \Theta_x^{\mathrm{Chen}} := \frac{c_{\mathrm{Chen}}}{2 \mathcal{K}_{\mathrm{Chen}}}$.
   *Conductor-scale corollary:* Along conductors $q \to \infty$ with $B := \limsup (L(1, \chi)\log q) < \Theta_q^{\mathrm{Chen}} := k_1 \Theta_x^{\mathrm{Chen}}$, choose $0 < \delta < k_1$ so that $B < (k_1 - \delta)\Theta_x^{\mathrm{Chen}}$ and set $x := \lceil q^{1/(k_1 - \delta)} \rceil$ (Twin), resp. $N = x := 2 \lceil \frac{1}{2} q^{1/(k_1 - \delta)} \rceil$ (Goldbach); then $q \le x^{k_1 - \delta}$ and $\limsup L(1, \chi)\log x = \frac{B}{k_1 - \delta} < \Theta_x^{\mathrm{Chen}}$, breaking parity whenever $\delta_{\mathrm{corr}}(\chi; w_{\mathrm{Chen}}) \le 0$ holds **on these chosen scales $x$** (limiting exponent $1/k_1$).
2. **Modulus-Free Uniform Prime-Splitting Regime**: For ANY completely multiplicative $\chi : \mathbb{N} \to [-1, +1]$ with $\psi_\chi^+(u) \le \varepsilon_+ u$ on $u \in [x^{k_1}, x^{1-k_1}]$ and $\delta_{\mathrm{corr}}(\chi; w_{\mathrm{Chen}}) \le 0$, any $\varepsilon_+ < \varepsilon_*^{\mathrm{Chen}} := \frac{c_{\mathrm{Chen}}}{2 \mathcal{J}_{\mathrm{Chen}}^{\mathrm{hi}}}$ breaks parity.

| Problem (Level) | $c_{\mathrm{Chen}}$ (zero-penalty $\delta_{\mathrm{corr}}$) | $\frac{1}{2} c_{\mathrm{Chen}}$ | $\mathcal{K}_{\mathrm{Chen}}$ Upper | $L(1,\chi)\log x$ Threshold $\Theta_x^{\mathrm{Chen}}$ | Limiting $L(1,\chi)\log q$ Threshold $\Theta_q^{\mathrm{Chen}}$ | Uniform $\varepsilon_+$ Threshold $\varepsilon_*^{\mathrm{Chen}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Twin (Pascadi $\frac{5}{8}$ + FG)** | $\ge 1.272818$ | $\ge 0.636409$ | $\le 19.455471$ | **$\ge 0.032711$** | **$\ge 0.002868$** ($1/k_1 = \frac{10000}{877}$) | **$\ge 0.010301$** |
| **Twin (Pure Pascadi $\frac{5}{8}$)** | $\ge 1.187026$ | $\ge 0.593513$ | $\le 19.455471$ | **$\ge 0.030506$** | **$\ge 0.002675$** ($1/k_1 = \frac{10000}{877}$) | **$\ge 0.009606$** |
| **Binary Goldbach ($\frac{233}{384}$)** | $\ge 1.048431$ | $\ge 0.524215$ | $\le 20.249661$ | **$\ge 0.025887$** | **$\ge 0.002200$** ($1/k_1 = \frac{200}{17}$) | **$\ge 0.008195$** |

---

## 5. Theorem 3: Metric-Specific Regime Comparison (Certified Thresholds, $S_\alpha$ vs. Zero-$P_3$ Chen)

Comparing the exact-$\mathbb{Q}$-certified thresholds of Theorem 2 (zero-$P_3$ $w_{\mathrm{Chen}}$) against the best sampled Theorem 1 ($S_\alpha$) certificate **for each individual metric** at default `scale=2` gives the exact ratios below:

| Zero-$P_3$ Chen Certificate | vs. Best Sampled $S_\alpha$: $L(1,\chi)\log x$ ($\Theta_x$) | vs. Best Sampled $S_\alpha$: Uniform Split Density ($\varepsilon_*$) | vs. Best Sampled $S_\alpha$: Zero-Penalty $\delta_{\mathrm{corr}}$ ($c_{\mathrm{Chen}} / 2 M_S$) | vs. Best Sampled $S_\alpha$: Limiting $L(1,\chi)\log q$ ($\Theta_q$) |
| :--- | :---: | :---: | :---: | :---: |
| **Twin (Pascadi $\frac{5}{8}$ + FG)** | **$\ge 2.8047\times$** ($0.032711$ vs $0.011662$) | **$\ge 3.2477\times$** ($0.010301$ vs $0.003171$) | **$\ge 5.4482\times$** ($1.272818$ vs $0.233617$) | $S_\alpha$ ($\alpha = 0.265$) wins by **$\ge 1.0658\times$** ($0.003057$ vs $0.002868$) |
| **Twin (Pure Pascadi $\frac{5}{8}$)** | **$\ge 2.6157\times$** ($0.030506$ vs $0.011662$) | **$\ge 3.0288\times$** ($0.009606$ vs $0.003171$) | **$\ge 5.0810\times$** ($1.187026$ vs $0.233617$) | $S_\alpha$ ($\alpha = 0.265$) wins by **$\ge 1.1428\times$** ($0.003057$ vs $0.002675$) |
| **Binary Goldbach ($\frac{233}{384}$)** | **$\ge 8.7846\times$** ($0.025887$ vs $0.002946$) | **$\ge 10.1532\times$** ($0.008195$ vs $0.000807$) | **$\ge 16.7193\times$** ($1.048431$ vs $0.062707$) | **$\ge 2.9748\times$** ($0.002200$ vs $0.000739$) |

Thus, for **Twin Primes**, zero-$P_3$ Chen strongly dominates $S_\alpha$ in $L(1, \chi)\log x$, uniform prime-splitting density (tolerating $> 1.03\%$ split primes), and zero-penalty correlation intercept, whereas **$S_\alpha$ ($\alpha = 0.265$) wins in the limiting conductor metric $L(1, \chi)\log q$** at less than one-third the exponent ($1/\alpha = \frac{200}{53} \approx 3.7736$ vs $1/k_1 = \frac{10000}{877} \approx 11.4025$). For **Binary Goldbach ($\frac{233}{384}$)**, zero-$P_3$ Chen dominates $S_\alpha$ in all four metrics simultaneously.

---

## 6. Theorem 4: Exact Local Character-Average Factorization

To clarify why the local residue-class average of $\chi(n)$ over coprime shifted residues vanishes as $q \to \infty$ (whereas for a fixed small conductor such as $q = 3$ and Twin Primes, restricting to $p > 3$ with $3 \nmid (p + 2)$ forces $p \equiv 2 \pmod 3$ and hence $\chi_3(p + 2) = \chi_3(1) = +1$ identically, while $p = 7$ has $3 \mid (p + 2)$ and $\chi_3(9) = 0$), define for any primitive real character $\chi \pmod q$ ($q \ge 3$) and any even shift $h$ (covering Twin Primes $h = 2$ and Binary Goldbach $h = N$) the local shifted-prime character average:
$$\mu_{\mathrm{loc}}(\chi; h) := \frac{1}{\varphi_h(q)} \sum_{\substack{a \pmod q \\ (a(a - h),\, q) = 1}} \chi(a), \qquad \varphi_h(q) := \#\{a \pmod q : (a(a - h), q) = 1\}.$$

### Theorem 4 (Exact Multiplicative Factorization of $\mu_{\mathrm{loc}}(\chi; h)$)
Let $\chi = \chi_D \pmod q$ ($q = |D| \ge 3$) be any primitive real Dirichlet character (fundamental discriminant $D$), and let $h$ be any even integer. Then:
1. If $2 \mid q$ or $\gcd(q, h) > 1$, then $\mu_{\mathrm{loc}}(\chi; h) = 0$ identically.
2. If $q$ is odd squarefree and $\gcd(q, h) = 1$, then
   $$\mu_{\mathrm{loc}}(\chi; h) = \prod_{p \mid q} \frac{-\left(\frac{h}{p}\right)}{p - 2}, \qquad \text{so} \qquad |\mu_{\mathrm{loc}}(\chi; h)| = \prod_{p \mid q} \frac{1}{p - 2} \;\xrightarrow{\,q \to \infty\,}\; 0.$$

*Proof.* Every primitive real character $\chi_D \pmod q$ factors uniquely via the Chinese Remainder Theorem as $\chi_D = \prod_{p^e \parallel q} \chi_{p^e}$, where each $\chi_{p^e}$ is a non-principal primitive real character $\pmod{p^e}$ ($e = 1$ for odd $p \mid q$, $e \in \{2, 3\}$ if $2 \mid q$). Since the coprimality condition $(a(a-h), q) = 1$ also splits multiplicatively across $p^e \parallel q$, $\mu_{\mathrm{loc}}(\chi; h) = \prod_{p^e \parallel q} \mu_{\mathrm{loc}}(\chi_{p^e}; h)$.
- If $2^e \parallel q$ ($e \in \{2, 3\}$): since $h$ is even, $(a(a-h), 2) = 1 \iff 2 \nmid a$, so $\sum_{a \text{ odd} \pmod{2^e}} \chi_{2^e}(a) = 0$ by orthogonality of the non-principal character $\chi_{2^e}$.
- If odd $p \mid q$ and $p \mid h$: $(a(a-h), p) = 1 \iff p \nmid a$, so $\sum_{a=1}^{p-1} \chi_p(a) = 0$ by orthogonality.
- If odd $p \mid q$ and $p \nmid h$: writing $D = (-1)^{(q-1)/2} q = \prod_{p \mid q} p^*$ with $p^* := (-1)^{(p-1)/2} p \equiv 1 \pmod 4$, quadratic reciprocity gives $\left(\frac{p^*}{a}\right) = \left(\frac{a}{p}\right)$ for all integers $a$, so $\chi_p(a) = \left(\frac{a}{p}\right)$ is the Legendre symbol. Removing only $a \equiv h \pmod p$ from $\{1, \dots, p-1\}$ leaves $\sum_{a \not\equiv 0, h \pmod p} \left(\frac{a}{p}\right) = -\left(\frac{h}{p}\right)$ over $\varphi_h(p) = p - 2$ residues. $\square$

*(Remark: Theorem 4 proves the exact local residue-class average; passing from $\mu_{\mathrm{loc}}(\chi; h) \to 0$ to the global weighted correlation bound $\delta_{\mathrm{corr}}(\chi; w) \le 0$ along shifted primes requires a global character-distribution estimate.)*

*Exact-$\mathbb{Q}$ Computational Verification:* `certify_theorem4_local_character_averages(q_max=200)` exhaustively constructs **all 122 primitive real characters** with $3 \le q \le 200$ (`80` odd, `42` even), directly verifies orthogonality, complete multiplicativity across all pairs $1 \le a \le b \le q$, and primitivity of every character, and verifies all **`854 / 854`** exact $\mathbb{Q}$ identities across the 7 even shifts $h \in \{2, 4, 6, 10, 12, 30, 42\}$.

---

## 7. Verification Record

- **Certifier**: `certify_siegel_pretentious_parity_breaking_exact_Q.py`
- **AST purity**: `0` float literals, `0` `float` names, `0` `assert` statements, `0` `ast.Div` (`/`) operators; imports strictly `['fractions', 'sys', 'time']`.
- **Execution**: Default `python -B -W error -O certify_siegel_pretentious_parity_breaking_exact_Q.py` (`scale=2`, valid range `1 <= scale <= 100`) exits `0` (~53s).
- **Symbolic & guard checks**: $\mathbb{Z}[u, v]$ and $\mathbb{Z}[t]$ polynomial identities `[PASS]`; tail-only C1 regression guard `tail-only >= 0.124644 > 0.124640` and `full >= 12.665169 > 12.600000` `[PASS]`; all-size $\Omega \ge 3$ Chen check (`hi_cut = 0`, conservative $S_{13}$) `Twin max = 0 (784 evals), Gold max = 0 (852 evals)` `[PASS]`; all `854/854` local character-average identities ($3 \le q \le 200$) `[PASS]`.
- **Outward-rounded constants (`scale=2`)**: $e^\gamma \in [1.781072417,\, 1.781072418]$; $G_{\mathrm{sw}}^{\mathrm{Twin}} \le 5.846195$ ($C_{\mathrm{sw}} \le 3.282402$), $G_{\mathrm{sw}}^{\mathrm{Gold}} \le 5.996341$ ($C_{\mathrm{sw}} \le 3.366703$).
