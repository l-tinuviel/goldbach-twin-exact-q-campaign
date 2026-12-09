# Macroscopic-Subinterval and Arithmetic-Progression Romanov Theorems (Including Odd Sum-of-Two-Squares Primes $p \equiv 1 \pmod 4$, Inert Primes in $\mathbb{Z}[i]$, $p \equiv 1 \pmod 3$, and Decimal-Digit Primes) in Pure Exact $\mathbb{Q}$

This document establishes two unconditional pure-exact-$\mathbb{Q}$ extensions of Romanov's theorem — simultaneously proving positive explicit lower densities for **total representability ($r \ge 1$)**, **unique representability ($r = 1$)**, and **at-most-2 representability ($1 \le r \le 2$)** inside **every macroscopic subinterval $[\theta_1 N, \theta_2 N]$** ($0 \le \theta_1 < \theta_2 \le 1$) and for **primes restricted to fixed arithmetic progressions $p \equiv a \pmod q$**:

1. **Theorem 1 (Universal Macroscopic-Subinterval and $b$-Power-Modulus Romanov Transfer for All Bases $b \in \{2, 3, 5, 6, 10\}$):** Combining our localized uniform prime-difference bound $C_1 = 2 C_{\mathrm{unif}} = \frac{11754061837036680}{1781072417989817} < 6.599430 < 6.60$ ([`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) Theorem 1, Mode R, localized positive-shift bound, via frozen [`master_linear_goldbach_and_uniform_upper_bounds_proof.md`](master_linear_goldbach_and_uniform_upper_bounds_proof.md) Theorem 2) with our self-contained exact-$\mathbb{Q}$ certificates for $b = 2$ ([`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) Theorem 3) and $b \in \{3, 5, 6, 10\}$ ([`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md) Theorem 1), every certified lower bound $(d_{\mathrm{cert}}(b), d_{1, \mathrm{cert}}(b), d_{\le 2, \mathrm{cert}}(b))$ transfers with exact scaling $1 / \varphi(d)$ to every integer modulus $d \ge 1$ satisfying $\operatorname{rad}(d) \mid b$, every residue $a \pmod d$ with $\gcd(a, d) = 1$, and every macroscopic subinterval $[\theta_1, \theta_2] \subseteq [0, 1]$ ($\theta_1 < \theta_2$).
   - **Primes $p \equiv 1 \pmod 4$ (equivalently, odd primes representable as a sum of two squares $x^2 + y^2$) and primes $p \equiv 3 \pmod 4$ (rational primes that remain prime in $\mathbb{Z}[i]$) $+ 2^k$:** in every macroscopic subinterval $[\theta_1 N, \theta_2 N]$,
     $$
     d\bigl(2; 4, a; [\theta_1, \theta_2]\bigr) \;>\; \mathbf{0.06473877} \;\; (> 25.89\% \text{ of all } n \equiv a \pmod 4), \qquad
     d_1\bigl(2; 4, a; [\theta_1, \theta_2]\bigr) \;>\; \mathbf{3.70 \times 10^{-6}}, \qquad
     d_{\le 2}\bigl(2; 4, a; [\theta_1, \theta_2]\bigr) \;>\; \mathbf{1.89 \times 10^{-4}}.
     $$
   - **Decimal-Last-Digit Primes ($p \equiv a \pmod{10}$, $a \in \{1, 3, 7, 9\}$) $+ 10^k$:** in every macroscopic subinterval $[\theta_1 N, \theta_2 N]$, $d(10; 10, a; [\theta_1, \theta_2]) > \mathbf{0.01651605}$, $d_1(10; 10, a; [\theta_1, \theta_2]) > \mathbf{2.44 \times 10^{-6}}$, $d_{\le 2}(10; 10, a; [\theta_1, \theta_2]) > \mathbf{1.49 \times 10^{-4}}$.
2. **Theorem 2 (Coprime-Modulus AP-Restricted Romanov Theorem for $p + 2^k$ with $p \equiv a \pmod{2^e q_{\mathrm{odd}}}$, $q_{\mathrm{odd}} \in \{3, 5, 7, 13, 15, 17\}$, $e \ge 0$, in Every Macroscopic Subinterval):** Certified in 100% pure exact $\mathbb{Q}$ at $Q_0 = P_1 = 30{,}000{,}000$ and $\ell = 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 31 \cdot 41 \cdot 61 \cdot 151 = 2{,}988{,}316{,}486{,}155$ ($t = 120$, zero external $R_0$ citations) by [`certify_ap_romanov_exact_Q.py`](certify_ap_romanov_exact_Q.py) (SHA-256 `4A5EC33E92BF677589C687615B67E2505EA7C2869502A10A66B7022B8DE5D386`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, stdlib only, `python -B -W error -O` clean).

---

## 1. Main Theorems

For any integer base $b \ge 2$, modulus $q \ge 1$, coprime residue $a \pmod q$ ($\gcd(a, q) = 1$), and macroscopic subinterval $[\theta_1, \theta_2] \subseteq [0, 1]$ with $\theta_1 < \theta_2$, define the full AP-restricted representation counts
$$
r_{b; q, a}(n) \;:=\; \#\bigl\{(p, \nu) : p \text{ prime},\; p \equiv a \pmod q,\; \nu \ge 1,\; p + b^\nu = n\bigr\},
$$
and $r_{b; q, a, 0}(n)$ identically with $\nu \ge 0$, together with the three localized lower asymptotic densities on $[\theta_1, \theta_2]$:
$$
\begin{aligned}
d\bigl(b; q, a; [\theta_1, \theta_2]\bigr) &\;:=\; \liminf_{N \to \infty} \frac{\#\{n \in [\theta_1 N, \theta_2 N] : r_{b; q, a}(n) \ge 1\}}{(\theta_2 - \theta_1) N}, \\
d_1\bigl(b; q, a; [\theta_1, \theta_2]\bigr) &\;:=\; \liminf_{N \to \infty} \frac{\#\{n \in [\theta_1 N, \theta_2 N] : r_{b; q, a}(n) = 1\}}{(\theta_2 - \theta_1) N}, \\
d_{\le 2}\bigl(b; q, a; [\theta_1, \theta_2]\bigr) &\;:=\; \liminf_{N \to \infty} \frac{\#\{n \in [\theta_1 N, \theta_2 N] : 1 \le r_{b; q, a}(n) \le 2\}}{(\theta_2 - \theta_1) N}.
\end{aligned}
$$
(Setting $[\theta_1, \theta_2] = [0, 1]$ recovers the global lower asymptotic densities $d(b; q, a)$, $d_1(b; q, a)$, and $d_{\le 2}(b; q, a)$.)

**Theorem 1 (Universal Macroscopic-Subinterval and $b$-Power-Modulus Romanov Transfer).**
*Let $b \in \{2, 3, 5, 6, 10\}$, let $d \ge 1$ be any integer whose prime factors all divide $b$ (i.e., $\operatorname{rad}(d) \mid b$), let $a \pmod d$ satisfy $\gcd(a, d) = 1$, and let $[\theta_1, \theta_2] \subseteq [0, 1]$ with $\theta_1 < \theta_2$. Let $(d_{\mathrm{cert}}(b), d_{1, \mathrm{cert}}(b), d_{\le 2, \mathrm{cert}}(b))$ denote the certified exact rational lower bounds from Theorem 3 of [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) (for $b = 2$) and Theorem 1 of [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md) (for $b \in \{3, 5, 6, 10\}$). Then unconditionally (and identically for $r_{b; d, a, 0}$ allowing $\nu \ge 0$):*
$$
\begin{aligned}
d\bigl(b; d, a; [\theta_1, \theta_2]\bigr) &\;\ge\; \frac{d_{\mathrm{cert}}(b)}{\varphi(d)}, \\
d_1\bigl(b; d, a; [\theta_1, \theta_2]\bigr) &\;\ge\; \frac{d_{1, \mathrm{cert}}(b)}{\varphi(d)}, \\
d_{\le 2}\bigl(b; d, a; [\theta_1, \theta_2]\bigr) &\;\ge\; \frac{d_{\le 2, \mathrm{cert}}(b)}{\varphi(d)}.
\end{aligned}
\tag{1.1}
$$
*In particular, for every macroscopic subinterval $[\theta_1, \theta_2] \subseteq [0, 1]$ ($\theta_1 < \theta_2$):*
- *$(b = 2, d = 1)$:* $d(2; 1, 0; [\theta_1, \theta_2]) > 0.12947755$, $d_1 > 7.41 \times 10^{-6}$, $d_{\le 2} > 3.785 \times 10^{-4}$;
- *$(b = 2, d = 4, a \in \{1, 3\})$ (odd primes $p = x^2 + y^2$, or rational primes remaining prime in $\mathbb{Z}[i]$):*
  $$
  d\bigl(2; 4, a; [\theta_1, \theta_2]\bigr) \;\ge\; \frac{27637136614706197706999447}{426902355165000000000000000} \;>\; \mathbf{0.06473877},
  $$
  $d_1(2; 4, a; [\theta_1, \theta_2]) > 3.70 \times 10^{-6}$, $d_{\le 2}(2; 4, a; [\theta_1, \theta_2]) > 1.8927 \times 10^{-4}$;
- *$(b = 2, d = 8, a \in \{1, 3, 5, 7\})$:* $d(2; 8, a; [\theta_1, \theta_2]) > 0.03236938$, $d_1 > 1.85 \times 10^{-6}$, $d_{\le 2} > 9.46 \times 10^{-5}$;
- *$(b = 3, d = 3, a \in \{1, 2\})$ ($p \equiv 1 \pmod 3$, i.e. all primes $p = x^2 + 3 y^2$ other than $p = 3$, or $p \equiv 2 \pmod 3$, $+ 3^k$):* $d(3; 3, a; [\theta_1, \theta_2]) > 0.04423947$, $d_1 > 1.16 \times 10^{-11}$, $d_{\le 2} > 1.85 \times 10^{-8}$;
- *$(b = 10, d = 10, a \in \{1, 3, 7, 9\})$ (decimal-last-digit primes $> 5$ $+ 10^k$):* $d(10; 10, a; [\theta_1, \theta_2]) > 0.01651605$, $d_1 > 2.44 \times 10^{-6}$, $d_{\le 2} > 1.496 \times 10^{-4}$.

**Theorem 2 (Coprime-Modulus AP-Restricted Romanov Theorem for $p + 2^k$ in Every Macroscopic Subinterval).**
*Let $q_{\mathrm{odd}} \in \{3, 5, 7, 13, 15, 17\}$, let $e \ge 0$ be any integer, put $q := 2^e q_{\mathrm{odd}}$, let $a \pmod q$ be **any** residue class with $\gcd(a, q) = 1$, and let $[\theta_1, \theta_2] \subseteq [0, 1]$ with $\theta_1 < \theta_2$. Then unconditionally (and identically for $r_{2; q, a, 0}$ allowing $\nu \ge 0$):*
$$
d\bigl(2; q, a; [\theta_1, \theta_2]\bigr) \;\ge\; \frac{d_{\mathrm{AP}}(q_{\mathrm{odd}})}{\varphi(2^e)}, \qquad
d_1\bigl(2; q, a; [\theta_1, \theta_2]\bigr) \;\ge\; \frac{d_{1, \mathrm{AP}}(q_{\mathrm{odd}})}{\varphi(2^e)}, \qquad
d_{\le 2}\bigl(2; q, a; [\theta_1, \theta_2]\bigr) \;\ge\; \frac{d_{\le 2, \mathrm{AP}}(q_{\mathrm{odd}})}{\varphi(2^e)},
\tag{1.2}
$$
*where the exact certified rational lower bounds $(d_{\mathrm{AP}}, d_{1, \mathrm{AP}}, d_{\le 2, \mathrm{AP}})$ (identical across all $\varphi(q_{\mathrm{odd}})$ coprime residue classes modulo $q_{\mathrm{odd}}$) satisfy:*

| Odd Modulus $q_{\mathrm{odd}}$ (All $\varphi(q_{\mathrm{odd}})$ Coprime $a$) | $d_{\mathrm{AP}}(q_{\mathrm{odd}})$ ($e \in \{0, 1\}$, e.g. $q = q_{\mathrm{odd}}, 2 q_{\mathrm{odd}}$) | $d_{1, \mathrm{AP}}(q_{\mathrm{odd}})$ | $d_{\le 2, \mathrm{AP}}(q_{\mathrm{odd}})$ |
|---:|---:|---:|---:|
| **$3$** ($p \equiv 1, 2 \pmod 3$; $a = 1$ gives all $p = x^2 + 3 y^2$ except $3$) | $> \mathbf{0.08342246}$ | $> \mathbf{0.00000741}$ | $> \mathbf{0.00037855}$ |
| **$5$** ($p \equiv 1, 3, 7, 9 \pmod{10}$, all decimal last digits of primes $> 5$) | $> \mathbf{0.06204052}$ | $> \mathbf{0.00001483}$ | $> \mathbf{0.00075705}$ |
| **$7$** ($p \equiv 1, 2, 3, 4, 5, 6 \pmod 7$) | $> \mathbf{0.04631524}$ | $> \mathbf{0.00005455}$ | $> \mathbf{0.00186403}$ |
| **$13$** (all $12$ coprime residues mod $13$) | $> \mathbf{0.03930851}$ | $> \mathbf{0.00017454}$ | $> \mathbf{0.00592614}$ |
| **$15$** (all $8$ coprime residues mod $15$ & mod $30$) | $> \mathbf{0.03102026}$ | $> \mathbf{0.00000741}$ | $> \mathbf{0.00037852}$ |
| **$17$** (all $16$ coprime residues mod $17$) | $> \mathbf{0.02540986}$ | $> \mathbf{0.00005828}$ | $> \mathbf{0.00211261}$ |

*Explicitly, the 18 locked exact rational lower bounds certified by [`certify_ap_romanov_exact_Q.py`](certify_ap_romanov_exact_Q.py) are:*
- $q_{\mathrm{odd}} = 3$: $d_{\mathrm{AP}} = \frac{11331487202468354681215909}{135832567552500000000000000}$, $d_{1, \mathrm{AP}} = \frac{16091863410281097}{2169219284375000000000}$, $d_{\le 2, \mathrm{AP}} = \frac{23567787510736403788481}{62256593461562500000000000}$;
- $q_{\mathrm{odd}} = 5$: $d_{\mathrm{AP}} = \frac{11587295374526562898308287}{186769780384687500000000000}$, $d_{1, \mathrm{AP}} = \frac{16091863410281097}{1084609642187500000000}$, $d_{\le 2, \mathrm{AP}} = \frac{23565805090429953224801}{31128296730781250000000000}$;
- $q_{\mathrm{odd}} = 7$: $d_{\mathrm{AP}} = \frac{46134873234629639773774011}{996105495385000000000000000}$, $d_{1, \mathrm{AP}} = \frac{67922286666146599803}{1245131869231250000000000}$, $d_{\le 2, \mathrm{AP}} = \frac{46419363634645791496647}{24902637384625000000000000}$;
- $q_{\mathrm{odd}} = 13$: $d_{\mathrm{AP}} = \frac{2466949635224632450029}{62758662763671875000000}$, $d_{1, \mathrm{AP}} = \frac{13583384304149991537}{77820741826953125000000}$, $d_{\le 2, \mathrm{AP}} = \frac{46117731402656034129003}{7782074182695312500000000}$;
- $q_{\mathrm{odd}} = 15$: $d_{\mathrm{AP}} = \frac{11587295374526562898308287}{373539560769375000000000000}$, $d_{1, \mathrm{AP}} = \frac{16091863410281097}{2169219284375000000000}$, $d_{\le 2, \mathrm{AP}} = \frac{23565805090429953224801}{62256593461562500000000000}$;
- $q_{\mathrm{odd}} = 17$: $d_{\mathrm{AP}} = \frac{18538261490453470070243}{729569454627685546875000}$, $d_{1, \mathrm{AP}} = \frac{647926185896042577}{11117248832421875000000}$, $d_{\le 2, \mathrm{AP}} = \frac{400989361774490106361}{189806687382812500000000}$.

*Notable specializations of `(1.2)` across every macroscopic subinterval $[\theta_1, \theta_2] \subseteq [0, 1]$:*
- *$(q, e) = (12, 2)$ ($\varphi(4) = 2$, $a \in \{1, 5, 7, 11\}$; in particular $a = 1$ comprises all primes simultaneously of the forms $x^2 + y^2$ and $x^2 + 3 y^2$):* $d(2; 12, a; [\theta_1, \theta_2]) > \mathbf{0.04171123}$, $d_1 > \mathbf{3.70 \times 10^{-6}}$, and $d_{\le 2} > \mathbf{1.8927 \times 10^{-4}}$;
- *$(q, e) = (10, 1)$ ($\varphi(2) = 1$, every decimal last digit $a \in \{1, 3, 7, 9\}$ of primes $> 5$):* $d(2; 10, a; [\theta_1, \theta_2]) > \mathbf{0.06204052}$ and $d_1 > \mathbf{0.00001483}$ (exactly twice the unrestricted certified rational lower bound);
- *$(q, e) = (13, 0)$ ($\varphi(1) = 1$, all $12$ coprime residues mod $13$):* $d_1(2; 13, a; [\theta_1, \theta_2]) > \mathbf{0.00017454}$ (over $23\times$ the unrestricted certified rational lower bound) and $d_{\le 2} > \mathbf{0.00592614}$.

---

## 2. Unified Analytic Proof of Macroscopic Localization, $b$-Power Scaling, and Coprime-Modulus AP Reduction

### Lemma 2.1 (Unified Localized & AP-Restricted Moment Estimates)

*Let $2 \le b \le 10$, let $\ell_0 \ge 1$ be an odd squarefree modulus with $\gcd(\ell_0, 2 b) = 1$ and $6 \mid t := \operatorname{ord}_{\ell_0}(b)$, let $q_{\mathrm{odd}} \mid \ell_0$ be an odd divisor, and let $d \ge 1$ be any integer satisfying $\operatorname{rad}(d) \mid b$ (so $\gcd(d, \ell_0) = 1$). Set $q := d \cdot q_{\mathrm{odd}}$, fix any residue class $a \pmod q$ with $\gcd(a, q) = 1$, fix any macroscopic subinterval $[\theta_1, \theta_2] \subseteq [0, 1]$ with $\theta_1 < \theta_2$, and fix any $\delta \in (0, (\theta_2 - \theta_1) / 4)$. Put $\theta_1' := \theta_1 + \delta$, $\theta_2' := \theta_2 - \delta$, $I_N' := [\theta_1' N, \theta_2' N]$, let $e_0 \ge 1$ be minimal with $d \mid b^{e_0}$, set $L_b'' := \lfloor \log_b(N / (\log N)^3) \rfloor$, and define the truncated count*
$$
\widetilde{r}(n) \;:=\; \#\bigl\{(p, \nu) : p \text{ prime},\; p \equiv a \pmod q,\; e_0 \le \nu \le L_b'',\; p + b^\nu = n\bigr\}.
$$
*For each residue class $k \pmod{\ell_0}$, define the restricted valid exponent set*
$$
V^{(q_{\mathrm{odd}}, a)}(k) \;:=\; \bigl\{r \in \mathbb{Z}/t\mathbb{Z} : k - b^r \equiv a \pmod{q_{\mathrm{odd}}},\; \gcd(k - b^r, \ell_0) = 1\bigr\},
$$
*$m^{(q_{\mathrm{odd}}, a)}(k) := |V^{(q_{\mathrm{odd}}, a)}(k)|$, and $W^{(q_{\mathrm{odd}}, a)}(k) := \sum_{r_1, r_2 \in V^{(q_{\mathrm{odd}}, a)}(k)} A_{\ell_0, b}(\gcd(t, r_1 - r_2))$. Then:*
1. *(Truncated vs. full count on $I_N'$):* $\#\{n \in I_N' : \widetilde{r}(n) \neq r_{b; q, a}(n)\} = o(N)$ and $\#\{n \in I_N' : \widetilde{r}(n) \neq r_{b; q, a, 0}(n)\} = o(N)$.
2. *(Localized first and factorial second moments on $\{n \in I_N' : n \equiv k \pmod{\ell_0},\; n \equiv a \pmod d\}$):* With $C_1 = \frac{11754061837036680}{1781072417989817}$ and $\varepsilon_{\mathrm{charge}} := 10^{-6}$, as $N \to \infty$,
   $$
   \begin{aligned}
   \frac{\ell_0}{N} \sum_{\substack{n \in I_N' \\ n \equiv k \pmod{\ell_0},\; n \equiv a \pmod d}} \widetilde{r}(n)
   &\;=\; \frac{\theta_2' - \theta_1'}{\varphi(d)}\, \frac{\ell_0\, m^{(q_{\mathrm{odd}}, a)}(k)}{t\,\varphi(\ell_0)\log b} + o(1), \\
   \frac{\ell_0}{N} \sum_{\substack{n \in I_N' \\ n \equiv k \pmod{\ell_0},\; n \equiv a \pmod d}} \widetilde{r}(n)\bigl(\widetilde{r}(n) - 1\bigr)
   &\;\le\; \frac{\theta_2' - \theta_1'}{\varphi(d)}\, \bigl(C_1 + \varepsilon_{\mathrm{charge}}\bigr)\frac{\ell_0\, C_2\,\sigma(\ell_0)\,\sigma_{\mathrm{odd}}(b)}{\varphi(\ell_0)\, t^2 (\log b)^2}\, W^{(q_{\mathrm{odd}}, a)}(k) + o(1).
   \end{aligned}
   \tag{2.1}
   $$

*Proof.*
1. **Comparison on $I_N'$:** For any $n \le N$, $\widetilde{r}(n)$ differs from $r_{b; q, a}(n)$ (or $r_{b; q, a, 0}(n)$) only if $n = p + b^\nu$ for some $\nu \in [0, e_0 - 1] \cup (L_b'', \lfloor \log_b N \rfloor]$. There are at most $e_0 + (\lfloor \log_b N \rfloor - L_b'') = O_{b, d}(\log \log N)$ excluded exponents, each contributing at most $\pi(N) \ll N / \log N$ integers $n \le N$. Hence the total number of integers $n \in I_N'$ where $\widetilde{r}(n) \neq r_{b; q, a}(n)$ (or $\neq r_{b; q, a, 0}(n)$) is $O_{b, d}(N \frac{\log \log N}{\log N}) = o(N)$.
2. **First moment:** Put $M := d \cdot \ell_0$. Since $\gcd(d, \ell_0) = 1$, we have $\varphi(M) = \varphi(d)\varphi(\ell_0)$. For every $e_0 \le \nu \le L_b''$, we have $d \mid b^\nu$, so $p + b^\nu \equiv a \pmod d \iff p \equiv a \pmod d$. Simultaneously, $n = p + b^\nu \equiv k \pmod{\ell_0}$ with $\nu \equiv r \pmod t$ holds iff $p \equiv k - b^r \pmod{\ell_0}$. Since $q_{\mathrm{odd}} \mid \ell_0$, the condition $p \equiv a \pmod{q_{\mathrm{odd}}}$ and $\gcd(p, \ell_0) = 1$ holds iff $r \in V^{(q_{\mathrm{odd}}, a)}(k)$ (whereas any $r \notin V^{(q_{\mathrm{odd}}, a)}(k)$ either violates $p \equiv a \pmod{q_{\mathrm{odd}}}$ or forces $p \mid \ell_0$, contributing $O(L_b'') = o(N)$). For each $r \in V^{(q_{\mathrm{odd}}, a)}(k)$, CRT combines $p \equiv a \pmod d$ and $p \equiv k - b^r \pmod{\ell_0}$ into a unique residue class $c_r \pmod M$ with $\gcd(c_r, M) = 1$. Since $b^\nu \le N / (\log N)^3 < (\delta / 2) N$ for large $N$, we have $[\theta_1' N - b^\nu, \theta_2' N - b^\nu] \subseteq [(\delta/2) N, N]$, and the Siegel–Walfisz / PNT-in-AP asymptotic gives
   $$
   \pi\bigl(\theta_2' N - b^\nu;\; M, c_r\bigr) - \pi\bigl(\theta_1' N - b^\nu;\; M, c_r\bigr) \;=\; \bigl(1 + o(1)\bigr)\frac{(\theta_2' - \theta_1') N}{\varphi(d)\varphi(\ell_0)\log N}
   $$
   uniformly in $e_0 \le \nu \le L_b''$. Summing over the $\frac{\log N}{t \log b} + O(\log \log N)$ exponents $\nu \equiv r \pmod t$ and over $r \in V^{(q_{\mathrm{odd}}, a)}(k)$ proves the first identity in `(2.1)`.
3. **Factorial second moment:** Consider ordered pairs $(\nu_1, \nu_2)$ with $e_0 \le \nu_1, \nu_2 \le L_b''$, $\nu_1 \neq \nu_2$, and $\nu_j \equiv r_j \pmod t$ ($r_1, r_2 \in V^{(q_{\mathrm{odd}}, a)}(k)$; any pair with $r_1$ or $r_2 \notin V^{(q_{\mathrm{odd}}, a)}(k)$ contributes $O((L_b'')^2) = o(N)$). Orient the pair by setting $\nu_{\max} := \max(\nu_1, \nu_2)$, $\nu_{\min} := \min(\nu_1, \nu_2)$, and $h := b^{\nu_{\max}} - b^{\nu_{\min}} = b^{\nu_{\min}}(b^{\nu_{\max} - \nu_{\min}} - 1)$. Then:
   - $0 < h < N / (\log N)^3 \le N$, $2 \mid h$ (whether $b$ is even or odd), and $d \mid b^{\nu_{\min}} \mid h$;
   - putting $p_{\mathrm{lo}} := n - b^{\nu_{\max}}$ and $p_{\mathrm{hi}} := n - b^{\nu_{\min}} = p_{\mathrm{lo}} + h$, every $n \in I_N'$ gives $p_{\mathrm{lo}} \in [\theta_1' N - b^{\nu_{\max}}, \theta_2' N - b^{\nu_{\max}}] \subseteq [\alpha_1 N, \alpha_2 N]$, where $\varepsilon_N := (\log N)^{-3}$, $\alpha_1 := \theta_1' - \varepsilon_N > 0$ (for $N$ large enough that $\varepsilon_N < \delta / 2$), and $\alpha_2 := \theta_2' \le 1$, with $[\alpha_1, \alpha_2] \subseteq [0, 1]$ and width $\alpha_2 - \alpha_1 = \theta_2' - \theta_1' + \varepsilon_N \ge \eta_0 := (\theta_2' - \theta_1') / 2 > 0$;
   - $p_{\mathrm{lo}} \equiv c_{\mathrm{lo}} \pmod M$ and $p_{\mathrm{hi}} = p_{\mathrm{lo}} + h \equiv c_{\mathrm{hi}} \pmod M$ both satisfy $\gcd(c_{\mathrm{lo}}, M) = \gcd(c_{\mathrm{lo}} + h, M) = 1$ (since $p_{\mathrm{lo}}, p_{\mathrm{hi}} \equiv a \pmod d$ and $r_1, r_2 \in V^{(q_{\mathrm{odd}}, a)}(k)$).

   Applying **Theorem 1, Mode R (localized positive-shift bound) of [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md)** (via Theorem 2 of frozen [`master_linear_goldbach_and_uniform_upper_bounds_proof.md`](master_linear_goldbach_and_uniform_upper_bounds_proof.md) at $a = 1$, fixed modulus $M = d \ell_0$, fixed width floor $\eta_0$, and `grid_scale = 5` constant $C_{\mathrm{unif}} = C_1 / 2$, with $\varepsilon := \varepsilon_{\mathrm{charge}} / 2$) bounds the number of prime pairs for fixed $(\nu_1, \nu_2)$ by
   $$
   R_{1, +}^{(M, c_{\mathrm{lo}})}\bigl(N, h;\; [\alpha_1, \alpha_2]\bigr)
   \;\le\; \bigl(C_1 + \varepsilon\bigr)\,(\alpha_2 - \alpha_1)\,\frac{C_2 N}{\varphi(M)(\log N)^2}
   \prod_{\substack{\mathfrak{p} \mid h M \\ \mathfrak{p} > 2}} \frac{\mathfrak{p} - 1}{\mathfrak{p} - 2}.
   $$
   Crucially, because $\operatorname{rad}(d) \mid b$ and $d \mid b^{\nu_{\min}} \mid h$, every odd prime factor of $d$ already divides $b$ and hence divides $h$; therefore the odd prime factors of $h M = h d \ell_0$ are **identical** to those of $h \ell_0$ and partition disjointly into $\mathfrak{p} \mid \ell_0$ (contributing $\sigma(\ell_0)$), $\mathfrak{p} \mid b, \mathfrak{p} > 2$ (contributing $\sigma_{\mathrm{odd}}(b)$), and $\mathfrak{p} \nmid 2 b \ell_0$ with $\operatorname{ord}_\mathfrak{p}(b) \mid |\nu_1 - \nu_2|$. Since $\varphi(M) = \varphi(d)\varphi(\ell_0)$ and $\alpha_2 - \alpha_1 = (1 + o(1))(\theta_2' - \theta_1')$, summing over all ordered pairs $e_0 \le \nu_1, \nu_2 \le L_b''$ ($\nu_1 \neq \nu_2$, $\nu_j \equiv r_j \pmod t$) using the exact dominated-convergence majorant from Lemma 2.1 of [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md) (absorbing the $o(1)$ factor into the strict gap $\varepsilon < \varepsilon_{\mathrm{charge}}$) yields the second inequality in `(2.1)`. $\square$

### Lemma 2.2 (Exact CRT Translation Invariance Across All Coprime Residues Modulo $q_{\mathrm{odd}}$)

*Let $\ell_0 = q_{\mathrm{odd}} \cdot \ell'$ with $\gcd(q_{\mathrm{odd}}, \ell') = 1$ and $\gcd(\ell_0, 2 b) = 1$. Then for any two coprime residue classes $a_1, a_2 \in (\mathbb{Z}/q_{\mathrm{odd}}\mathbb{Z})^\times$, the multisets of restricted valid sets $\bigl\{V^{(q_{\mathrm{odd}}, a_1)}(k) : k \in \mathbb{Z}/\ell_0\mathbb{Z}\bigr\}$ and $\bigl\{V^{(q_{\mathrm{odd}}, a_2)}(k) : k \in \mathbb{Z}/\ell_0\mathbb{Z}\bigr\}$ are **identical** (with exact multiplicities).*

*Proof.* Define the bijection $\psi : \mathbb{Z}/\ell_0\mathbb{Z} \to \mathbb{Z}/\ell_0\mathbb{Z}$ via CRT by $\psi(k) \equiv k + (a_2 - a_1) \pmod{q_{\mathrm{odd}}}$ and $\psi(k) \equiv k \pmod{\ell'}$. For every $k \in \mathbb{Z}/\ell_0\mathbb{Z}$ and every $r \in \mathbb{Z}/t\mathbb{Z}$:
- $\psi(k) - b^r \equiv a_2 \pmod{q_{\mathrm{odd}}} \iff k - b^r \equiv a_1 \pmod{q_{\mathrm{odd}}}$ (and both automatically imply $\gcd(\cdot, q_{\mathrm{odd}}) = 1$ because $\gcd(a_1, q_{\mathrm{odd}}) = \gcd(a_2, q_{\mathrm{odd}}) = 1$);
- $\gcd(\psi(k) - b^r, \ell') = \gcd(k - b^r, \ell')$.
Hence $V^{(q_{\mathrm{odd}}, a_2)}(\psi(k)) = V^{(q_{\mathrm{odd}}, a_1)}(k)$ identically for every $k \pmod{\ell_0}$. $\square$

---

## 3. Proofs of Theorems 1 and 2

### Proof of Theorem 1
Apply Lemma 2.1 with $q_{\mathrm{odd}} = 1$ (so $V^{(1, a)}(k) = \mathrm{valid}(k)$ is the unrestricted valid set modulo $\ell_0$). For each $k \pmod{\ell_0}$, apply the three pointwise moment inequalities of Lemma 2.3 of [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) to $\widetilde{r}(n)$ summed over $\{n \in I_N' : n \equiv k \pmod{\ell_0},\; n \equiv a \pmod d\}$. Because each of $\max_{j \ge 1} \frac{2 j s_1 - w}{j(j+1)}$, $\max(0, s_1 - w)$, and $\max(0, \frac{2 s_1 - w}{2})$ is **1-homogeneous** in $(s_1, w)$, the common positive factor $\frac{\theta_2' - \theta_1'}{\varphi(d)}$ in `(2.1)` pulls out verbatim! Summing over $k \pmod{\ell_0}$, using Lemma 2.1(1) to replace $\widetilde{r}(n)$ by $r_{b; d, a}(n)$ (or $r_{b; d, a, 0}(n)$) on $I_N' \subseteq [\theta_1 N, \theta_2 N]$ up to $o(N)$, dividing by $(\theta_2 - \theta_1) N$, and taking $\liminf_{N \to \infty}$ yields
$$
d\bigl(b; d, a; [\theta_1, \theta_2]\bigr) \;\ge\; \frac{\theta_2 - \theta_1 - 2\delta}{\theta_2 - \theta_1}\,\frac{d_{\mathrm{cert}}(b)}{\varphi(d)}
$$
(and identically for $d_1$ and $d_{\le 2}$). Since $\delta \in (0, (\theta_2 - \theta_1)/4)$ is arbitrary, letting $\delta \downarrow 0$ proves `(1.1)`. The explicit corollaries follow directly by substituting the exact certified rational bounds from Theorem 3 of [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) and Theorem 1 of [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md). $\square$

### Proof of Theorem 2
Fix $b = 2$, $Q_0 = P_1 = 30{,}000{,}000$, and the modulus $\ell = \ell_{\mathrm{base}} \cdot \ell_{\mathrm{extra}} = 2{,}988{,}316{,}486{,}155$ with $\ell_{\mathrm{base}} = 3 \cdot 5 \cdot 7 \cdot 13 \cdot 17 = 23{,}205$ ($\operatorname{ord}_{\ell_{\mathrm{base}}}(2) = 24$), $\ell_{\mathrm{extra}} = 11 \cdot 31 \cdot 41 \cdot 61 \cdot 151 = 128{,}778{,}991$, and $t = 120$. Every $q_{\mathrm{odd}} \in \{3, 5, 7, 13, 15, 17\}$ divides $\ell_{\mathrm{base}}$ (hence $\gcd(q_{\mathrm{odd}}, \ell_{\mathrm{extra}}) = 1$).
1. By Lemma 2.1 with $d = 2^e$ ($\varphi(d) = \varphi(2^e)$) and the exact same 1-homogeneity + $\delta \downarrow 0$ argument as in the proof of Theorem 1, it suffices to certify the exact rational lower bounds $(d_{\mathrm{AP}}(q_{\mathrm{odd}}), d_{1, \mathrm{AP}}(q_{\mathrm{odd}}), d_{\le 2, \mathrm{AP}}(q_{\mathrm{odd}}))$ for $d = 1$, $[\theta_1, \theta_2] = [0, 1]$, and (by Lemma 2.2) the single representative $a = 1 \pmod{q_{\mathrm{odd}}}$.
2. Because $q_{\mathrm{odd}} \mid \ell_{\mathrm{base}}$, the restricted valid set factors via CRT as $V^{(q_{\mathrm{odd}}, 1)}(k_b, k_e) = V_{\mathrm{base}}^{(q_{\mathrm{odd}}, 1)}(k_b) \setminus K_{\mathrm{extra}}(k_e)$, where $V_{\mathrm{base}}^{(q_{\mathrm{odd}}, 1)}(k_b)$ is $24$-periodic and the kill-mask multiset $\{K_{\mathrm{extra}}(k_e) : k_e \bmod \ell_{\mathrm{extra}}\}$ and integer kernel $G_S$ are unchanged from [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) (hence $D_{120}$-invariant). Therefore the weighted orbit collapse of Lemma 2.2 of [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) applies verbatim to the dihedral $D_{24}$-orbits of distinct nonempty base masks $V_{\mathrm{base}}^{(q_{\mathrm{odd}}, 1)}(k_b)$ (namely $16, 6, 11, 2, 6, 3$ orbits for $q_{\mathrm{odd}} = 3, 5, 7, 13, 15, 17$, respectively) paired against the $100{,}761$ weighted $\mathrm{rot}_{24}$ kill-mask orbits!
3. Executing [`certify_ap_romanov_exact_Q.py`](certify_ap_romanov_exact_Q.py) under `python -B -W error -O` (SHA-256 `4A5EC33E92BF677589C687615B67E2505EA7C2869502A10A66B7022B8DE5D386`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/`, exit code `0`, wall time $\approx 61\text{s}$) independently verifies:
   - exact $\operatorname{ord}_p(2)$ for all $1{,}857{,}858$ odd primes $p \le 30{,}000{,}000$ and Proposition 4.6 tail bounds `avg_ub_S[g]` at $Q_0 = P_1 = 30{,}000{,}000$ (Lemma 2.1 of [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md));
   - exhaustive runtime verification of Lemma 2.2 on the raw uncanonicalized 24-bit base masks (including empty masks) under the explicit CRT translation $\psi(k_b) \equiv k_b + (a - 1)\pmod{q_{\mathrm{odd}}}$, $\psi(k_b) \equiv k_b \pmod{\ell_{\mathrm{base}}/q_{\mathrm{odd}}}$ across all $42 \times 23{,}205 = 974{,}610$ nontrivial base-residue and unit-residue pairs $a \in (\mathbb{Z}/q_{\mathrm{odd}}\mathbb{Z})^\times \setminus \{1\}$ (with $a = 1$ trivial, lifting verbatim to the full modulus $\ell$ since $\psi$ fixes the extra-prime coordinate modulo $\ell_{\mathrm{extra}}$);
   - two-tier exact collapse cross-checks on `extra_test = [11, 31]` ($\ell_t = 7{,}912{,}905$) for every $q_{\mathrm{odd}}$: Tier-A full-modulus uncollapsed exact-mask oracle across all $7{,}912{,}905$ residues compared directly against the production evaluator `_eval_ap_production`, and Tier-B direct enumeration of every CRT residue in one selected $D_{24}$ mask-orbit class followed by comparison of the three class totals ($d, d_1, d_{\le 2}$) against `_eval_single_vb24_orbit` (with explicit runtime chirality guards `is_chiral == True` for $q_{\mathrm{odd}} \in \{3, 7\}$);
   - all 6 production $D_{24}$-class count guards, all 18 locked exact rational lower-bound equalities, and all 18 strict rational decimal inequalities stated in Theorem 2. $\blacksquare$
