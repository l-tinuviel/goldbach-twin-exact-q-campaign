# Unconditional Signed Romanov's Theorem ($|n - p| = b^k$) Across Five Bases ($b \in \{2, 3, 5, 6, 10\}$) — Shattering $0.14$ in Base $2$ and $0.10$ in Bases $5, 10$, with Universal Macroscopic-Subinterval & $b^e$-Power-Modulus Transfer in Pure Exact $\mathbb{Q}$

This document proves **unconditional** lower bounds (self-contained in their singular-series bounds, with ZERO external $R_0(b)$ citations, importing only our frozen upstream Mode R uniform prime-difference constant $C_1$ and Generalized Proposition 4.6 tail inequalities) for the **Signed Romanov density**
$$
\underline{d}_{\pm}(b) \;:=\; \liminf_{N \to \infty} \frac{\#\bigl\{1 \le n \le N : \exists p \text{ prime},\; k \ge 1 \text{ with } |n - p| = b^k\bigr\}}{N}
$$
across all five bases $b \in \{2, 3, 5, 6, 10\}$, together with **Universal Macroscopic-Subinterval & $b^e$-Power-Modulus Transfer** (showing that over **$25.5\%$ to $28.2\%$** of all admissible integers in **every** macroscopic subinterval $(\theta_1 N, \theta_2 N]$ and **every** admissible $b^e$-power residue class satisfy $|n - p| = b^k$ with $p \equiv n \pmod{b^e}$ and $b^k \le N / (\log N)^3$) and strictly positive bounded-shift signed unique- and $\le 2$-representation densities in bases $b = 6$ and $b = 10$.

All exact rational computations, self-contained singular-series tail bounds at $Q_0 = P_1 = 20{,}000{,}000$, exhaustive opposite-sign $2$-adic kernel brute-force verifications (all 441 eligible odd squarefree $3 \le q \le 500$ across the five bases with zero skips), $(D_{t_{\mathrm{base}}} \times \mathbb{Z}_2)$ signed orbit collapses, $\mathrm{rot}_{t_{\mathrm{base}}}$ kill-mask collapses, reduced-modulus two-tier collapse cross-checks on $\ell_{\mathrm{test}} = \ell_{\mathrm{base}} p_{\mathrm{extra}, 1}$ (visiting 100% of every member of every selected reflection-sensitive orbit), and direct full-production-modulus uniqueness witnesses for $b = 6, 10$ are executed in 100% pure exact $\mathbb{Q}$ by [`certify_signed_romanov_exact_Q.py`](certify_signed_romanov_exact_Q.py) (SHA-256 `0B78C5D7446CA6AB02A218DC203942BAA64AB701A2D394B980D81ED8AE251EF2`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, stdlib only, `python -B -W error -O` clean).

---

## 1. Main Theorems

For $b \in \{2, 3, 5, 6, 10\}$ and sufficiently large $N$, put $L_*(N) := \lfloor \log_b(N / (\log N)^3) \rfloor$ and define the bounded-shift signed representation counts
$$
r_+(n; N) \;:=\; \#\bigl\{(p, \nu) : p \text{ prime},\; 1 \le \nu \le L_*(N),\; p + b^\nu = n\bigr\},
$$
$$
r_-(n; N) \;:=\; \#\bigl\{(p, \nu) : p \text{ prime},\; 1 \le \nu \le L_*(N),\; p - b^\nu = n\bigr\},
$$
$$
r_{\pm}^{(b)}(n; N) \;:=\; r_+(n; N) + r_-(n; N) \;\in\; \mathbb{Z}_{\ge 0}.
$$
Whenever $r_{\pm}^{(b)}(n; N) \ge 1$, there exist a prime $p$ and an exponent $1 \le \nu \le L_*(N)$ (hence $|n - p| = b^\nu \le N / (\log N)^3 = o(N)$) satisfying $|n - p| = b^\nu$; thus every lower bound on $\{n : r_{\pm}^{(b)}(n; N) \ge 1\}$ automatically yields an unconditional lower bound on $\{n \ge 1 : \exists p \text{ prime},\; \nu \ge 1 \text{ with } |n - p| = b^\nu\}$ (and identically on $\nu \ge 0$).

**Theorem 1 (Unconditional Signed Romanov Lower Bounds Across $b \in \{2, 3, 5, 6, 10\}$, Zero External $R_0(b)$).**
*Powered by our frozen `grid_scale = 5` uniform prime-difference constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430 < 6.60$ (frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md), Theorem 1, Mode R, via frozen [`certify_goldbach_233_384_exact_Q.py`](certify_goldbach_233_384_exact_Q.py)) with explicit $\varepsilon_{\mathrm{charge}} = 10^{-6}$ and self-contained singular-series tails at $Q_0 = P_1 = 20{,}000{,}000$ (ZERO external $R_0(b)$ citations), the following unconditional lower bounds hold for all five bases $b \in \{2, 3, 5, 6, 10\}$ (shown alongside our frozen one-sided records from Packages #20 and #21):*

| Base $b$ | Modulus $\ell_0$ ($t = \operatorname{ord}_{\ell_0}(b)$) | Frozen One-Sided $\underline{d}_+(b)$ | Certified Signed $\underline{d}_{\pm}(b)$ | Increase in certified lower bound | Admissible Relative Density $\underline{d}_{\pm}^{\mathrm{rel}}(b)$ |
|---:|---|---:|---:|---:|---:|
| **$b = 2$** | $3{\cdot}5{\cdot}7{\cdot}13{\cdot}17 \times 11{\cdot}31{\cdot}41{\cdot}151$ ($t = 120$) | $> 0.12947755$ | $\ge \frac{6861576280583100061303459}{48988794855000000000000000} > \mathbf{0.14006419}$ | $+0.010586$ | $> \mathbf{28.0128\%}$ (odd $n$) |
| **$b = 3$** | $5{\cdot}7{\cdot}13{\cdot}41 \times 11{\cdot}61{\cdot}73$ ($t = 120$) | $> 0.08847895$ | $\ge \frac{13791706459904120227}{146689511718750000000} > \mathbf{0.09401971}$ | $+0.005540$ | $> \mathbf{28.2059\%}$ ($2 \mid n,\; 3 \nmid n$) |
| **$b = 5$** | $3{\cdot}7{\cdot}13{\cdot}31 \times 11{\cdot}41{\cdot}71{\cdot}181$ ($t = 60$) | $> 0.09592928$ | $\ge \frac{23071348246421013078509}{215888485312500000000000} > \mathbf{0.10686696}$ | $+0.010937$ | $> \mathbf{26.7167\%}$ ($2 \mid n,\; 5 \nmid n$) |
| **$b = 6$** | $5{\cdot}7{\cdot}13{\cdot}37 \times 11{\cdot}31{\cdot}43{\cdot}101$ ($t = 60$) | $> 0.06818967$ | $\ge \frac{222680922968342038588897}{2493201210500000000000000} > \mathbf{0.08931526}$ | $+0.021125$ ($+31.0\%$) | $> \mathbf{26.7945\%}$ ($\gcd(n, 6) = 1$) |
| **$b = 10$** | $3{\cdot}7{\cdot}11{\cdot}13{\cdot}37 \times 31{\cdot}41{\cdot}73{\cdot}101{\cdot}137$ ($t = 120$) | $> 0.06606423$ | $\ge \frac{414036074070932516555582663}{4052516057959687500000000000} > \mathbf{0.10216765}$ | $+0.036103$ ($+54.6\%$) | $> \mathbf{25.5419\%}$ ($\gcd(n, 10) = 1$) |

*Moreover, for bounded-shift representations $1 \le \nu \le L_*(N)$ (i.e., $|n - p| = b^\nu \le N / (\log N)^3$), the bounded-shift signed unique-representation density $d_{1, \pm}^{(L_*)}(b) := \liminf_{N \to \infty} N^{-1}\#\{n \le N : r_{\pm}^{(b)}(n; N) = 1\}$ and at-most-2-representation density $d_{\le 2, \pm}^{(L_*)}(b) := \liminf_{N \to \infty} N^{-1}\#\{n \le N : 1 \le r_{\pm}^{(b)}(n; N) \le 2\}$ satisfy unconditionally:*
$$
d_{1, \pm}^{(L_*)}(6) \;\ge\; \frac{204188879982714129}{97390672285156250000000} \;>\; \mathbf{2.096 \times 10^{-6}}, \qquad
d_{\le 2, \pm}^{(L_*)}(6) \;\ge\; \frac{106637694347365808449}{1558250756562500000000000} \;>\; \mathbf{6.843 \times 10^{-5}},
$$
$$
d_{1, \pm}^{(L_*)}(10) \;\ge\; \frac{36935397676291374434917}{3714806386463046875000000000} \;>\; \mathbf{9.942 \times 10^{-6}}, \qquad
d_{\le 2, \pm}^{(L_*)}(10) \;\ge\; \frac{2086891495236306033787}{3423784687984375000000000} \;>\; \mathbf{6.0952 \times 10^{-4}}.
$$
*(Note: Unlike one-sided $n = p + b^\nu$, where $n \le N$ forces $b^\nu < N$ automatically, for signed $p = n + b^\nu$ unbounded exponents $\nu > L_*(N)$ are not restricted by $n \le N$; hence $d_{1, \pm}^{(L_*)}(b)$ and $d_{\le 2, \pm}^{(L_*)}(b)$ explicitly count representations in the local window $1 \le \nu \le L_*(N)$, whereas $\underline{d}_{\pm}(b)$ holds unconditionally for ALL $\nu \ge 1$ and $\nu \ge 0$.)*

**Theorem 2 (Universal Macroscopic-Subinterval & $b^e$-Power-Modulus Transfer).**
*Fix any base $b \in \{2, 3, 5, 6, 10\}$ with certified exact lower bound $d_{\mathrm{cert}}^{\pm}(b)$ and admissible relative lower bound $d_{\mathrm{rel}}^{\pm}(b) := \frac{b}{\varphi(b)}\,d_{\mathrm{cert}}^{\pm}(b)$ (for even $b \in \{2, 6, 10\}$) or $d_{\mathrm{rel}}^{\pm}(b) := \frac{2 b}{\varphi(b)}\,d_{\mathrm{cert}}^{\pm}(b)$ (for odd $b \in \{3, 5\}$) from Theorem 1. Fix any macroscopic subinterval $[\theta_1, \theta_2] \subseteq [0, 1]$ with $\theta_2 - \theta_1 > 0$, any integer $e \ge 1$, and any admissible residue class $a \pmod{M_b(e)}$ — where $M_b(e) := b^e$ with $\gcd(a, b) = 1$ for even $b \in \{2, 6, 10\}$, and $M_b(e) := 2 b^e$ with $2 \mid a$ and $\gcd(a, b) = 1$ for odd $b \in \{3, 5\}$. Then:*
$$
\liminf_{N \to \infty} \frac{\#\bigl\{n \in (\theta_1 N, \theta_2 N] : n \equiv a \pmod{M_b(e)},\; \exists p \text{ prime},\; e \le \nu \le L_*(N) \text{ with } |n - p| = b^\nu\bigr\}}{(\theta_2 - \theta_1)\, N / M_b(e)} \;\ge\; d_{\mathrm{rel}}^{\pm}(b).
$$
*In particular, since $\nu \ge e$ forces $p = n \mp b^\nu \equiv a \pmod{b^e}$ automatically:*
1. **Binary Gaussian-prime corollary ($b = 2, e = 2$):** In every macroscopic subinterval $(\theta_1 N, \theta_2 N]$, over **$28.0128\%$** of all integers $n \equiv 1 \pmod 4$ satisfy $|n - p| = 2^k$ ($k \ge 2$) with a prime $p \equiv 1 \pmod 4$ (a sum of two squares $p = x^2 + y^2$), and over **$28.0128\%$** of all integers $n \equiv 3 \pmod 4$ satisfy $|n - p| = 2^k$ ($k \ge 2$) with an inert Gaussian prime $p \equiv 3 \pmod 4$;
2. **Decimal last-$e$-digits corollary ($b = 10$):** In every macroscopic subinterval $(\theta_1 N, \theta_2 N]$ and every $e$-digit decimal ending $a \pmod{10^e}$ coprime to $10$ (in particular every last digit `1, 3, 7, 9`), over **$25.5419\%$** of all integers $n \equiv a \pmod{10^e}$ lie within $10^k \le N / (\log N)^3$ ($k \ge e$) of a prime $p$ having the exact same last $e$ decimal digits!

---

## 2. Exact $2$-Adic Compatibility Law and Tail Domination Lemma for $A_{\ell_0, b}^-(g)$

Fix an integer base $b \in \{2, 3, 5, 6, 10\}$ and an odd squarefree modulus $\ell_0 \ge 1$ with $\gcd(\ell_0, 2 b) = 1$. Set $t := \operatorname{ord}_{\ell_0}(b)$ (with convention $o_1 := \operatorname{ord}_1(b) = 1$ and $\varphi_2(1) := 1$, so $q = 1$ contributes the leading term $1$ to both $A_{\ell_0, b}^+$ and $A_{\ell_0, b}^-$), $v_t := v_2(t)$, and $t_{\mathrm{odd}} := t / 2^{v_t}$. For any positive integer $m$, write $v_2(m)$ for its $2$-adic valuation and $m_{\mathrm{odd}} := m / 2^{v_2(m)}$, extending $v_2$ to all integers by $v_2(0) := +\infty$ and $v_2(-m) := v_2(m)$ ($m > 0$); for $\delta \in \mathbb{Z}$, set $\gcd(t, 0) := t$ (so $v_2(\gcd(t, 0)) = v_t$). Recall the same-sign singular-series kernel for $g \mid t$ (Section 2 of frozen [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md)):
$$
A_{\ell_0, b}^+(g) \;:=\; \sum_{\substack{q \ge 1 \text{ sqf} \\ \gcd(q, 2 b \ell_0) = 1 \\ \gcd(t, o_q) \mid g}} \frac{\gcd(t, o_q)}{\varphi_2(q)\, o_q}, \qquad o_q := \operatorname{ord}_q(b), \qquad \varphi_2(q) := \prod_{p \mid q} (p - 2).
\tag{2.1}
$$

**Lemma 2.1 (Exact $2$-Adic Compatibility Law for $b^d + 1$ and Tail Domination Lemma).**
*Let $q > 1$ be odd and squarefree with $\gcd(q, 2 b \ell_0) = 1$, and put $o_p := \operatorname{ord}_p(b)$ for each prime $p \mid q$, so $o_q = \operatorname{lcm}_{p \mid q} o_p$.*
1. *The congruence $b^d \equiv -1 \pmod q$ has an integer solution $d \in \mathbb{Z}$ **if and only if** all prime factors $p \mid q$ share a common positive $2$-adic order valuation $v := v_2(o_p) \ge 1$. When this holds, $v_2(o_q) = v$ and the exact solution set is the single residue class $d \equiv o_q / 2 \pmod{o_q}$.*
2. *For any $\delta \in \mathbb{Z}$ with $g := \gcd(t, \delta)$ (setting $\gcd(t, 0) := t$), the simultaneous system $d \equiv \delta \pmod t$ and $q \mid (b^d + 1)$ has a solution **if and only if** the condition $\mathrm{compat}_-(q; g)$ holds, namely: all $p \mid q$ share a common $v = v_2(o_p) \ge 1$, $\gcd(t_{\mathrm{odd}}, o_{q, \mathrm{odd}}) \mid g_{\mathrm{odd}}$, and*
   $$
   \bigl(v > v_t \;\text{ and }\; v_2(g) = v_t\bigr)
   \qquad\text{or}\qquad
   \bigl(1 \le v \le v_t \;\text{ and }\; v_2(g) = v - 1\bigr).
   \tag{2.2}
   $$
   *In particular, the indicator $\mathbf{1}_{\mathrm{compat}_-(q; g)}$ depends **only** on $g = \gcd(t, \delta)$, and when $\mathrm{compat}_-(q; g)$ holds the exact conditional density of $d \equiv \delta \pmod t$ with $q \mid (b^d + 1)$ is $t / \operatorname{lcm}(t, o_q) = \gcd(t, o_q) / o_q$.*
3. *(Opposite-sign singular-series limit and Tail Domination Lemma):* *Define*
   $$
   A_{\ell_0, b}^-(g) \;:=\; 1 + \sum_{\substack{q \ge 3 \text{ sqf},\; \gcd(q, 2 b \ell_0) = 1 \\ \mathrm{compat}_-(q; g)}} \frac{\gcd(t, o_q)}{\varphi_2(q)\, o_q},
   \qquad
   g^* \;:=\; \begin{cases} 2 g & \text{if } v_2(g) < v_t, \\ g & \text{if } v_2(g) = v_t. \end{cases}
   \tag{2.3}
   $$
   *Then $g^* \mid t$, every odd squarefree $q > 1$ with $\gcd(q, 2 b \ell_0) = 1$ satisfying $\mathrm{compat}_-(q; g)$ automatically satisfies $\gcd(t, o_q) \mid g^*$, and therefore for every cutoff $Q_0 \ge 1$ the exact infinite tail satisfies*
   $$
   T_{\mathrm{tail}, b}^-(g) \;:=\; \sum_{\substack{q > Q_0 \text{ sqf},\; \gcd(q, 2 b \ell_0) = 1 \\ \mathrm{compat}_-(q; g)}} \frac{\gcd(t, o_q)}{\varphi_2(q)\, o_q}
   \;\le\; \sum_{\substack{q > Q_0 \text{ sqf},\; \gcd(q, 2 b \ell_0) = 1 \\ \gcd(t, o_q) \mid g^*}} \frac{\gcd(t, o_q)}{\varphi_2(q)\, o_q} \;=:\; T_{\mathrm{tail}, b}^+(g^*).
   \tag{2.4}
   $$
   *Moreover, for every $\delta \in \mathbb{Z}$ with $g = \gcd(t, \delta)$,*
   $$
   \lim_{D \to \infty} \frac{1}{D / t} \sum_{\substack{1 \le d \le D \\ d \equiv \delta \pmod t}} \prod_{\substack{p \mid (b^d + 1) \\ p \nmid 2 b \ell_0}} \frac{p - 1}{p - 2} \;=\; A_{\ell_0, b}^-(g).
   \tag{2.5}
   $$

*Proof.*
- **(1)** For a single odd prime $p \nmid b$, $b^d \equiv -1 \pmod p$ implies $b^{2 d} \equiv 1 \pmod p$ and $b^d \not\equiv 1 \pmod p$, so $o_p \mid 2 d$ and $o_p \nmid d$, which holds iff $v_2(o_p) \ge 1$ and $d \equiv o_p / 2 \pmod{o_p}$ (equivalently $o_{p, \mathrm{odd}} \mid d$ and $v_2(d) = v_2(o_p) - 1$; conversely, when $v_2(o_p) \ge 1$, $p \mid (b^{o_p/2} - 1)(b^{o_p/2} + 1)$ and minimality of $o_p$ forces $b^{o_p/2} \equiv -1 \pmod p$). By CRT across all primes $p \mid q$, the simultaneous system $\{o_{p, \mathrm{odd}} \mid d,\; v_2(d) = v_2(o_p) - 1\}_{p \mid q}$ has a solution iff all $v_2(o_p)$ equal a common $v \ge 1$, in which case $v_2(o_q) = v$ and the solution set is $\{d : o_{q, \mathrm{odd}} \mid d,\; v_2(d) = v - 1\} = \{d : d \equiv o_q / 2 \pmod{o_q}\}$.
- **(2)** By CRT, the pair $d \equiv \delta \pmod t$ and $d \equiv o_q / 2 \pmod{o_q}$ has a solution iff $\gcd(t, o_q) \mid (\delta - o_q / 2)$, with conditional density $t / \operatorname{lcm}(t, o_q) = \gcd(t, o_q) / o_q$. Splitting into odd and $2$-adic parts:
  - Odd part: $\gcd(t_{\mathrm{odd}}, o_{q, \mathrm{odd}}) \mid o_{q, \mathrm{odd}} \mid (o_q / 2)$, so $\gcd(t_{\mathrm{odd}}, o_{q, \mathrm{odd}}) \mid (\delta - o_q/2) \iff \gcd(t_{\mathrm{odd}}, o_{q, \mathrm{odd}}) \mid \delta \iff \gcd(t_{\mathrm{odd}}, o_{q, \mathrm{odd}}) \mid g_{\mathrm{odd}}$.
  - $2$-adic part: $\gcd(2^{v_t}, 2^v) \mid (\delta - 2^{v - 1} o_{q, \mathrm{odd}})$. If $v > v_t$, then $v - 1 \ge v_t$ and $\gcd(2^{v_t}, 2^v) = 2^{v_t} \mid 2^{v - 1} o_{q, \mathrm{odd}}$, so the condition reduces to $2^{v_t} \mid \delta \iff v_2(g) = v_t$. If $1 \le v \le v_t$, then $\gcd(2^{v_t}, 2^v) = 2^v$, so $2^v \mid (\delta - 2^{v - 1} o_{q, \mathrm{odd}}) \iff v_2(\delta) = v - 1 \iff v_2(g) = v - 1$ (since $v - 1 < v_t$). This proves `(2.2)`.
- **(3)** Clearly $g^* \mid t$. If $\mathrm{compat}_-(q; g)$ holds, then $\gcd(t_{\mathrm{odd}}, o_{q, \mathrm{odd}}) \mid g_{\mathrm{odd}} = g^*_{\mathrm{odd}}$, while for the $2$-adic part: if $v > v_t$ and $v_2(g) = v_t$, then $\gcd(2^{v_t}, 2^v) = 2^{v_t} = 2^{v_2(g^*)}$; if $1 \le v \le v_t$ and $v_2(g) = v - 1 < v_t$, then $\gcd(2^{v_t}, 2^v) = 2^v = 2^{v_2(g) + 1} = 2^{v_2(g^*)}$. Thus $\gcd(t, o_q) \mid g^*$ in both cases, proving `(2.4)` term-by-term. For `(2.5)`, expand $\prod_{p \mid (b^d + 1),\, p \nmid 2 b \ell_0} \frac{p - 1}{p - 2} = \sum_{q \mid (b^d + 1) \text{ sqf},\, \gcd(q, 2 b \ell_0) = 1} \frac{1}{\varphi_2(q)}$ and split at any fixed $Q \ge 1$. For $q \le Q$, part (2) gives exact limit $1 + \sum_{3 \le q \le Q,\, \mathrm{compat}_-(q; g)} \frac{\gcd(t, o_q)}{\varphi_2(q) o_q}$ as $D \to \infty$. For $q > Q$, note that $q \mid (b^d + 1) \implies q \mid (b^{2 d} - 1)$ with $2 d \equiv 2 \delta \pmod t$ ($\gcd(t, 2\delta) = g^*$), so
  $$
  \frac{1}{D / t} \sum_{\substack{1 \le d \le D \\ d \equiv \delta \pmod t}} \sum_{\substack{q > Q \text{ sqf},\; \gcd(q, 2 b \ell_0) = 1 \\ q \mid (b^d + 1)}} \frac{1}{\varphi_2(q)}
  \;\le\; \frac{2}{2 D / t} \sum_{\substack{1 \le m \le 2 D \\ m \equiv 2 \delta \pmod t}} \sum_{\substack{q > Q \text{ sqf},\; \gcd(q, 2 b \ell_0) = 1 \\ q \mid (b^m - 1)}} \frac{1}{\varphi_2(q)}.
  $$
  For any $t \ge 1$, the direct count $\#\{1 \le m \le 2 D : o_q \mid m\} \le 2 D / o_q$ bounds the right-hand side uniformly in $D$ by $2 t \sum_{q > Q \text{ sqf},\, \gcd(q, 2 b \ell_0) = 1} \frac{1}{\varphi_2(q) o_q}$. Enlarging $\ell_0$ by any fixed finite prime set $\mathcal{P}_6$ whose order is divisible by $6$ (so Lemma 2.2 of frozen [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md) applies at $P_1 = 20{,}000{,}000$, and restoring the finitely many primes $p \in \mathcal{P}_6$ via the finite factor $\prod_{p \in \mathcal{P}_6} (1 + (p - 2)^{-1})$ — note all five production configurations already satisfy $6 \mid t$) confirms that $\sum_{q > Q} \frac{1}{\varphi_2(q) o_q} \to 0$ as $Q \to \infty$. Hence the $\limsup_{D \to \infty}$ of the tail vanishes as $Q \to \infty$, establishing `(2.5)`. $\square$

---

## 3. First and Second Moments, Signed Symmetry Collapse, and Proofs of Theorems 1 & 2

Fix $b \in \{2, 3, 5, 6, 10\}$ and an odd squarefree modulus $\ell_0 = \ell_{\mathrm{base}} \ell_{\mathrm{extra}}$ with $\gcd(\ell_0, 2 b) = 1$, $\gcd(\ell_{\mathrm{base}}, \ell_{\mathrm{extra}}) = 1$, $t_{\mathrm{base}} := \operatorname{ord}_{\ell_{\mathrm{base}}}(b)$, $t := \operatorname{ord}_{\ell_0}(b)$ (with $t_{\mathrm{base}} \mid t$), and set $\ell := \operatorname{rad}_{\mathrm{odd}}(b) \cdot \ell_0$. Fix any macroscopic subinterval $[\theta_1, \theta_2] \subseteq [0, 1]$ with $\theta_2 - \theta_1 > 0$.

### 3.1 Asymptotic First and Off-Diagonal Second Moments on $(\theta_1 N, \theta_2 N]$

For any residue class $k \pmod \ell$ with $\gcd(k, \operatorname{rad}_{\mathrm{odd}}(b)) = 1$, set
$$
\mathrm{valid}_+(k) \;:=\; \bigl\{r \in \mathbb{Z}/t\mathbb{Z} : \gcd(k - b^r, \ell_0) = 1\bigr\}, \qquad
\mathrm{valid}_-(k) \;:=\; \bigl\{r \in \mathbb{Z}/t\mathbb{Z} : \gcd(k + b^r, \ell_0) = 1\bigr\},
$$
$m_+(k) := |\mathrm{valid}_+(k)|$, $m_-(k) := |\mathrm{valid}_-(k)|$, $m(k) := m_+(k) + m_-(k)$, and define the three quadratic sums (with $\gcd(t, 0) := t$):
$$
W_{++}(k) := \sum_{r_1, r_2 \in \mathrm{valid}_+(k)} A_{\ell_0, b}^+(\gcd(t, r_1 - r_2)), \qquad
W_{--}(k) := \sum_{r_1, r_2 \in \mathrm{valid}_-(k)} A_{\ell_0, b}^+(\gcd(t, r_1 - r_2)),
$$
$$
W_{+-}(k) := \sum_{r_1 \in \mathrm{valid}_+(k)} \sum_{r_2 \in \mathrm{valid}_-(k)} A_{\ell_0, b}^-(\gcd(t, r_1 - r_2)), \qquad
W_{\mathrm{tot}}(k) := W_{++}(k) + W_{--}(k) + 2\, W_{+-}(k).
$$

**Lemma 3.1 (Localized Signed Moments on $(\theta_1 N, \theta_2 N]$).**
*For every fixed $k \pmod \ell$ with $\gcd(k, \operatorname{rad}_{\mathrm{odd}}(b)) = 1$, every fixed $[\theta_1, \theta_2] \subseteq [0, 1]$ with $\theta_2 - \theta_1 > 0$, and every fixed $\varepsilon_{\mathrm{charge}} > 0$ (specifically $\varepsilon_{\mathrm{charge}} = 10^{-6}$):*
1. *(First moment):*
   $$
   \sum_{\substack{n \in (\theta_1 N, \theta_2 N] \\ n \equiv k \pmod \ell}} r_{\pm}^{(b)}(n; N)
   \;=\; (\theta_2 - \theta_1)\,\frac{m(k)}{t\,\varphi(\ell)\,\log b}\, N + o(N).
   \tag{3.1}
   $$
2. *(Off-diagonal second moment):* With $C_1 := \frac{11754061837036680}{1781072417989817} < 6.599430$ (frozen `grid_scale = 5` Mode R constant) and $C_2 := \prod_{p > 2}(1 - (p - 1)^{-2})$,
   $$
   \sum_{\substack{n \in (\theta_1 N, \theta_2 N] \\ n \equiv k \pmod \ell}} r_{\pm}^{(b)}(n; N)\bigl(r_{\pm}^{(b)}(n; N) - 1\bigr)
   \;\le\; (\theta_2 - \theta_1)\,\frac{(C_1 + \varepsilon_{\mathrm{charge}})\, C_2}{\varphi(\ell)\, t^2\, (\log b)^2}\!\left(\prod_{p \mid \ell} \frac{p - 1}{p - 2}\right) W_{\mathrm{tot}}(k)\, N + o(N).
   \tag{3.2}
   $$

*Proof.*
- **(1)** Since $\gcd(k, \operatorname{rad}_{\mathrm{odd}}(b)) = 1$ and $\nu \ge 1$, $\gcd(k \mp b^\nu, \ell) = 1 \iff (\nu \bmod t) \in \mathrm{valid}_\pm(k)$. Exponents $(\nu \bmod t) \notin \mathrm{valid}_\pm(k)$ can only contribute primes $p \mid \ell$, yielding at most $O_\ell(L_*(N)) = o(N)$ total pairs. For every $\nu \in [1, L_*(N)]$, $b^\nu \le N / (\log N)^3 = o(N)$, so shifting $(\theta_1 N, \theta_2 N]$ by $\mp b^\nu$ changes the prime count in $p \equiv k \mp b^\nu \pmod \ell$ by at most $O(N / (\log N)^3)$ per $\nu$ (hence $O(N / (\log N)^2) = o(N)$ summed over all $\nu \le L_*(N)$). Applying the Prime Number Theorem in APs mod $\ell$ to each of the $(1 + o(1)) L_*(N) / t = (1 + o(1)) \frac{\log N}{t \log b}$ exponents in each valid residue class $r \in \mathrm{valid}_+(k)$ (for $r_+$) and $r \in \mathrm{valid}_-(k)$ (for $r_-$) yields `(3.1)`.
- **(2)** Expand the integer identity
  $$
  r_{\pm}^{(b)}(n; N)\bigl(r_{\pm}^{(b)}(n; N) - 1\bigr) \;=\; r_+(n; N)\bigl(r_+(n; N) - 1\bigr) + r_-(n; N)\bigl(r_-(n; N) - 1\bigr) + 2\, r_+(n; N)\, r_-(n; N).
  $$
  Any pair involving an exponent outside the corresponding valid mask $\mathrm{valid}_\pm(k)$ requires $p_1 \mid \ell$ or $p_2 \mid \ell$, contributing at most $O_\ell(L_*(N)^2) = o(N)$ total pairs (retained explicitly in the additive $+ o(N)$ of `(3.2)`, which remains valid even when $W_{\mathrm{tot}}(k) = 0$). For pairs with both exponents in $\mathrm{valid}_\pm(k)$, put $X := (1 + (\log N)^{-3}) N \sim N$, so $\log X = \log N + o(1)$ and every prime $p = n \mp b^\nu$ ($n \in (\theta_1 N, \theta_2 N]$, $1 \le \nu \le L_*(N)$) lies inside $[\theta_1' X, \theta_2' X] \subseteq [0, X]$ with $\theta_2' - \theta_1' = (\theta_2 - \theta_1) + O((\log N)^{-3})$.
  - For $r_+(r_+ - 1)$ (and identically $r_-(r_- - 1)$): each ordered pair $(\nu_1, \nu_2) \in [1, L_*(N)]^2$ with $\nu_1 \neq \nu_2$ yields an even positive prime difference $h = |b^{\nu_2} - b^{\nu_1}| = b^{\min(\nu_1, \nu_2)}(b^d - 1)$ ($d = |\nu_2 - \nu_1| \ge 1$) with $0 < h \le N / (\log N)^3$ and $\operatorname{rad}_{\mathrm{odd}}(b) \mid h$. Applying Theorem 2 of frozen [`master_linear_goldbach_and_uniform_upper_bounds_proof.md`](master_linear_goldbach_and_uniform_upper_bounds_proof.md) at $a = 1$ with `grid_scale = 5` Mode R constant $C_1$ (frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md), Theorem 1) at tolerance $\varepsilon = \varepsilon_{\mathrm{charge}} / 2$ bounds the prime-pair count for each pair $(\nu_1, \nu_2)$ by $(C_1 + \varepsilon_{\mathrm{charge}}) \frac{(\theta_2 - \theta_1) C_2 N}{\varphi(\ell) (\log N)^2} \prod_{p \mid h \ell,\, p > 2} \frac{p - 1}{p - 2}$ (for all sufficiently large $N$). Factoring out $\prod_{p \mid \ell} \frac{p - 1}{p - 2}$ leaves $\prod_{p \mid (b^d - 1),\, p \nmid 2 b \ell_0} \frac{p - 1}{p - 2}$. Summing over all ordered pairs $(\nu_1, \nu_2) \in [1, L_*(N)]^2$ with $\nu_1 \neq \nu_2$, $\nu_1 \equiv r_1 \pmod t$, $\nu_2 \equiv r_2 \pmod t$ follows the exact same dominated-convergence proof as Lemma 2.1 of frozen [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md) (whose termwise majorant $2 t^2 / (\varphi_2(q) o_q)$ is summable for arbitrary fixed $t \ge 1$ by the convergence already proved in Section 2 above, removing the $6 \mid t$ convenience hypothesis of that file), summing both orderings $\nu_1 < \nu_2$ and $\nu_1 > \nu_2$ to $\frac{L_*(N)^2}{t^2} A_{\ell_0, b}^+(\gcd(t, r_1 - r_2))(1 + o(1))$; noting $L_*(N)^2 / (\log N)^2 \to (\log b)^{-2}$ yields the $W_{++}(k)$ and $W_{--}(k)$ terms up to $o(N)$.
  - For the cross term $r_+(n; N) r_-(n; N)$: every pair $(\nu_1, \nu_2) \in [1, L_*(N)]^2$ satisfies $p_1 + b^{\nu_1} = p_2 - b^{\nu_2} = n$, i.e., $p_2 - p_1 = h := b^{\nu_1} + b^{\nu_2} > 0$ (even, nonzero, $\operatorname{rad}_{\mathrm{odd}}(b) \mid h$, $h \le 2 N / (\log N)^3$). The $L_*(N)$ diagonal pairs $\nu_1 = \nu_2$ have $h = 2 b^{\nu_1}$ (whose odd prime factors all divide $\ell$) and contribute at most $O_\ell(L_*(N) N / (\log N)^2) = O_\ell(N / \log N) = o(N)$. For off-diagonal pairs $\nu_1 < \nu_2$ ($h = b^{\nu_1}(b^d + 1)$, $d = \nu_2 - \nu_1 \equiv r_2 - r_1 \pmod t$) and $\nu_1 > \nu_2$ ($h = b^{\nu_2}(b^{d'} + 1)$, $d' = \nu_1 - \nu_2 \equiv r_1 - r_2 \pmod t$), each fixed $d \in [1, L_*(N)]$ has triangular multiplicity $(L_*(N) - d)/t + O(1)$ on its compatible residue class; partial summation of `(2.5)` against $(L_*(N) - d)/t$ gives $\frac{L_*(N)^2}{2 t^2} A_{\ell_0, b}^-(\gcd(t, r_1 - r_2))(1 + o(1))$ for each ordering, summing to $\frac{L_*(N)^2}{t^2} A_{\ell_0, b}^-(\gcd(t, r_1 - r_2))(1 + o(1))$ and yielding the $W_{+-}(k)$ term up to $o(N)$.
  - Combining $W_{++} + W_{--} + 2 W_{+-} = W_{\mathrm{tot}}(k)$ and retaining the additive $+ o(N)$ proves `(3.2)`. $\square$

### 3.2 Exact $(D_{t_{\mathrm{base}}} \times \mathbb{Z}_2)$ Signed Orbit Collapse, Pintz Bounds, and Proof of Theorems 1 & 2

1. **Pintz's discrete inequality and bounded-shift unique / $\le 2$ inequalities:** For every non-negative integer $r \in \mathbb{Z}_{\ge 0}$ and every integer $m \ge 1$, $(r - m)(r - m - 1) \ge 0$ gives Pintz's inequality
   $$
   \mathbf{1}_{r \ge 1} \;\ge\; \frac{2 m r - r(r - 1)}{m(m + 1)},
   \qquad
   \mathbf{1}_{r = 1} \;\ge\; r - r(r - 1),
   \qquad
   \mathbf{1}_{1 \le r \le 2} \;\ge\; \frac{2 r - r(r - 1)}{2}.
   \tag{3.3}
   $$
   Applying `(3.3)` to $r = r_{\pm}^{(b)}(n; N)$ on each residue class $k \pmod \ell$ with $\gcd(k, \operatorname{rad}_{\mathrm{odd}}(b)) = 1$, using Lemma 3.1 (and noting that all $\varphi(\operatorname{rad}_{\mathrm{odd}}(b))$ unit lifts of a fixed $k_0 \pmod{\ell_0}$ yield identical $(m(k), W_{\mathrm{tot}}(k))$), and summing over all $k_0 \pmod{\ell_0}$ produces an exact rational lower bound on the density in $(\theta_1 N, \theta_2 N]$ — independent of $[\theta_1, \theta_2]$!
2. **Exact $(D_{t_{\mathrm{base}}} \times \mathbb{Z}_2)$ and $\mathrm{rot}_{t_{\mathrm{base}}}$ symmetry collapse:** Since both kernels $G_b^+[r_1][r_2] = A_{\ell_0, b}^+(\gcd(t, r_1 - r_2))$ and $G_b^-[r_1][r_2] = A_{\ell_0, b}^-(\gcd(t, r_1 - r_2))$ are symmetric and $D_t$-invariant (shift $r \mapsto r + 1$ and reflection $r \mapsto -r \pmod t$), the group $D_{t_{\mathrm{base}}} \times \mathbb{Z}_2$ acts on base valid-exponent mask pairs $(V_+, V_-)$ by simultaneous shift, simultaneous reflection, and sign swap $(V_+, V_-) \mapsto (V_-, V_+)$. Every extra prime $p \mid \ell_{\mathrm{extra}}$ produces a kill-mask pair multiset that is invariant under simultaneous shift ($k \mapsto b k \pmod p$), simultaneous reflection ($k \mapsto \iota(k)$ where $\iota(0) = 0$ and $\iota(a) = a^{-1} \pmod p$), and sign swap ($k \mapsto -k \pmod p$). Because $(V_+, V_-)$ is $t_{\mathrm{base}}$-periodic when lifted to $\mathbb{Z}/t\mathbb{Z}$, the kill-mask pairs further quotient cleanly by $\mathrm{rot}_{t_{\mathrm{base}}}$. All invariances (plus exact minimality of $t_{\mathrm{base}}, t$, exhaustive brute-force verification of $A_{\ell_0, b}^-$ on all 441 eligible odd squarefree $3 \le q \le 500$ with zero skips, reduced-modulus two-tier collapse cross-checks on $\ell_{\mathrm{test}} = \ell_{\mathrm{base}} p_{\mathrm{extra}, 1}$ testing reflection-sensitive orbits, and direct full-production-modulus uniqueness & $\le 2$-rep witnesses for $b = 6, 10$) are verified at runtime in [`certify_signed_romanov_exact_Q.py`](certify_signed_romanov_exact_Q.py).
3. **Self-contained tail bounds at $Q_0 = P_1 = 20{,}000{,}000$:** For each $b \in \{2, 3, 5, 6, 10\}$, `compute_exact_Q_signed_A_ell_base_b` computes exact outward-UP finite sums for BOTH $A_{\ell_0, b}^+(g)$ and $A_{\ell_0, b}^-(g)$ over all odd squarefree $1 \le q \le 20{,}000{,}000$ coprime to $2 b \ell_0$, bounds $T_{\mathrm{tail}, b}^+(g)$ via our frozen self-contained Generalized Lemmas 4.2–4.5 & Proposition 4.6 (Section 2 of frozen [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md), valid for every $2 \le b \le 10$ at $P_1 \ge 20{,}000{,}000$), and bounds $T_{\mathrm{tail}, b}^-(g) \le T_{\mathrm{tail}, b}^+(g^*)$ by Lemma 2.1(3).
4. **Proof of Theorem 2 ($b^e$-power-modulus transfer):** Fix $e \ge 1$ and an admissible residue class $a \pmod{M_b(e)}$ as in Theorem 2, and let $r_{\pm, \ge e}^{(b)}(n; N) \le r_{\pm}^{(b)}(n; N)$ denote the count restricted to $e \le \nu \le L_*(N)$. Dropping the $e - 1 = O_e(1)$ exponents $1 \le \nu < e$ changes the first moment `(3.1)` by at most $O_e(N / \log N) = o(N)$, while by pointwise monotonicity $r_{\pm, \ge e}^{(b)}(r_{\pm, \ge e}^{(b)} - 1) \le r_{\pm}^{(b)}(r_{\pm}^{(b)} - 1)$ the second-moment upper bound `(3.2)` transfers immediately. For every $\nu \in [e, L_*(N)]$ and $n \equiv a \pmod{M_b(e)}$:
   - If $b \in \{2, 6, 10\}$ (even squarefree, so $b = 2 \operatorname{rad}_{\mathrm{odd}}(b)$ and $\varphi(b) = \varphi(\operatorname{rad}_{\mathrm{odd}}(b))$): $M_b(e) = b^e$ with $\gcd(a, b) = 1$, and $p = n \mp b^\nu \equiv a \pmod{b^e}$ automatically satisfies $\gcd(p, b^e) = 1$. Working modulo $\operatorname{lcm}(b^e, \ell) = b^e \ell_0$ (since $\gcd(b^e, \ell_0) = 1$), we have $\varphi(b^e \ell_0) = b^{e - 1} \varphi(b) \varphi(\ell_0) = b^{e - 1} \varphi(\ell)$, while the set of odd prime divisors of $b^e \ell_0$ is identical to that of $\ell = \operatorname{rad}_{\mathrm{odd}}(b) \ell_0$. Thus both `(3.1)` and `(3.2)` on $(a \bmod b^e, k_0 \bmod \ell_0)$ scale by the exact factor $b^{-(e - 1)}$ relative to $(a \bmod \operatorname{rad}_{\mathrm{odd}}(b), k_0 \bmod \ell_0)$ mod $\ell$. By homogeneity of `(3.3)`, summing over all $k_0 \pmod{\ell_0}$ gives count $\ge \frac{d_{\mathrm{cert}}^{\pm}(b)}{b^{e - 1} \varphi(b)} (\theta_2 - \theta_1) N + o(N) = \frac{d_{\mathrm{cert}}^{\pm}(b)}{\varphi(b^e)} (\theta_2 - \theta_1) N + o(N)$; dividing by the class size $(\theta_2 - \theta_1) N / b^e$ and taking $\liminf_{N \to \infty}$ yields relative lower density $\ge \frac{b^e}{\varphi(b^e)} d_{\mathrm{cert}}^{\pm}(b) = \frac{b}{\varphi(b)} d_{\mathrm{cert}}^{\pm}(b) = d_{\mathrm{rel}}^{\pm}(b)$.
   - If $b \in \{3, 5\}$ (odd prime): $M_b(e) = 2 b^e$ with $2 \mid a$ and $\gcd(a, b) = 1$, and $p = n \mp b^\nu \equiv a + b^e \pmod{2 b^e}$ is automatically odd and coprime to $b$. Working modulo $2 b^e \ell_0$, we have $\varphi(2 b^e \ell_0) = b^{e - 1} (b - 1) \varphi(\ell_0) = b^{e - 1} \varphi(\ell)$ with the identical set of odd prime divisors as $\ell = b \ell_0$. Summing over $k_0 \pmod{\ell_0}$ gives count $\ge \frac{d_{\mathrm{cert}}^{\pm}(b)}{\varphi(b^e)} (\theta_2 - \theta_1) N + o(N)$; dividing by the class size $(\theta_2 - \theta_1) N / (2 b^e)$ and taking $\liminf_{N \to \infty}$ yields relative lower density $\ge \frac{2 b^e}{\varphi(b^e)} d_{\mathrm{cert}}^{\pm}(b) = \frac{2 b}{\varphi(b)} d_{\mathrm{cert}}^{\pm}(b) = d_{\mathrm{rel}}^{\pm}(b)$.

Executing [`certify_signed_romanov_exact_Q.py`](certify_signed_romanov_exact_Q.py) under `python -B -W error -O` (SHA-256 `0B78C5D7446CA6AB02A218DC203942BAA64AB701A2D394B980D81ED8AE251EF2`, AST `0` float literals / `0` `float` names / `0` `assert` / `0` `/`, exit code `0`, wall time $\approx 150\text{s}$) certifies all five self-contained dual kernels, all 441 exhaustive small-$q$ checks, all exact rational lower bounds, all 14 strict decimal milestone guards, the reduced-modulus two-tier cross-checks (including 100% of every member of every selected reflection-sensitive orbit), and the direct full-production-modulus uniqueness witnesses for $b = 6, 10$. This completes the proofs of Theorems 1 and 2. $\blacksquare$

---

## Primary Literature & Frozen Upstream References

- **[ESP18]** C. Elsholtz and J.-C. Schlage-Puchta, *On Romanov's constant*, Math. Z. **288** (2018), 713–724.
- **[Erd50]** P. Erdős, *On integers of the form $2^k + p$ and some related problems*, Summa Brasil. Math. **2** (1950), 113–123.
- **[Pin06]** J. Pintz, *A note on Romanov's constant*, Acta Math. Hungar. **112** (2006), 1–14.
- **[Rom34]** N. P. Romanov, *Über einige Sätze der additiven Zahlentheorie*, Math. Ann. **109** (1934), 668–678.
- **Frozen upstream packages:** [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) (Package #20), [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md) (Package #21), [`master_linear_goldbach_and_uniform_upper_bounds_proof.md`](master_linear_goldbach_and_uniform_upper_bounds_proof.md) (Package #18), [`romanov_chi_233_384_proof.md`](romanov_chi_233_384_proof.md) (Package #4).
