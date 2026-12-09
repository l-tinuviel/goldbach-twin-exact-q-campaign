# Unconditional Generalized Romanov Constants and Explicit Unique-Representation Densities for $p + 3^k$, $p + 5^k$, $p + 6^k$, and $p + 10^k$ in Pure Exact $\mathbb{Q}$

This document proves completely self-contained, unconditional, 100% pure exact-$\mathbb{Q}$ lower bounds on the generalized Romanov asymptotic lower density
$$
d(b) \;:=\; \underline{d}\bigl(\{n \ge 1 : n = p + b^k\}\bigr),
$$
the **unique-representation density**
$$
d_1(b) \;:=\; \underline{d}\bigl(\{n \ge 1 : n = p + b^k \text{ has exactly } 1 \text{ representation}\}\bigr),
$$
and the **at-most-2-representation density**
$$
d_{\le 2}(b) \;:=\; \underline{d}\bigl(\{n \ge 1 : n = p + b^k \text{ has } 1 \text{ or } 2 \text{ representations}\}\bigr),
$$
for all four bases $b \in \{3, 5, 6, 10\}$ (valid identically whether $k \ge 1$ or $k \ge 0$), with **zero external $R_0(b)$ singular-series citations**. Every computation is certified in pure exact $\mathbb{Q}$ by [`certify_generalized_romanov_exact_Q.py`](certify_generalized_romanov_exact_Q.py) (SHA-256 `0BF0A0C45BC7469C063CA2D03F7FC87CC85D8A8F0F96511110251489AF9A9BC9`, AST verified `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, stdlib only, `python -B -W error -O` clean), powered by our `grid_scale = 5` uniform prime-difference constant
$$
C_1 \;=\; \frac{11754061837036680}{1781072417989817} \;<\; 6.599430 \;<\; 6.60
$$
from frozen [`certify_goldbach_233_384_exact_Q.py`](certify_goldbach_233_384_exact_Q.py) (SHA-256 `C3BC4F68F97281017E351D5C5D16C2F7159F877071DBEBC402F2D28B9D446988`, Codex Round 4 `ACCEPT`) and [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) Theorem 1(a) (together with frozen [`romanov_chi_233_384_proof.md`](romanov_chi_233_384_proof.md) Theorem 1).

---

## 1. Main Theorem

**Theorem 1 (Self-Contained Generalized Romanov, Unique-Representation, and $\le 2$-Representation Densities for $b \in \{3, 5, 6, 10\}$).**
*For each integer base $b \in \{3, 5, 6, 10\}$, let $r_b(n) := \#\{(p, k) : p \text{ prime},\; k \ge 1,\; p + b^k = n\}$ and $r_{b, 0}(n) := \#\{(p, k) : p \text{ prime},\; k \ge 0,\; p + b^k = n\}$. Then unconditionally (with identical bounds for $r_b$ and $r_{b, 0}$):*

| Base $b$ | Certified Modulus $\ell_0$ ($t = \operatorname{ord}_{\ell_0}(b)$) | Lower Bound on $d(b)$ | Lower Bound on $d_1(b)$ | Lower Bound on $d_{\le 2}(b)$ |
|---:|---|---:|---:|---:|
| **$3$** ($p + 3^k$) | $5\cdot 7\cdot 11\cdot 13\cdot 41\cdot 61\cdot 73 = 913{,}777{,}865$ ($t = 120$) | $> \mathbf{0.08847895}$ | — | — |
| **$3$** ($p + 3^k$) | $5\cdot 7\cdot 13\cdot 19\cdot 37\cdot 41\cdot 73\cdot 757 = 724{,}718{,}450{,}365$ ($t = 72$) | $> 0.08787898$ | $> \mathbf{2.3 \times 10^{-11}}$ | $> \mathbf{3.71 \times 10^{-8}}$ |
| **$5$** ($p + 5^k$) | $3\cdot 7\cdot 11\cdot 13\cdot 31\cdot 41\cdot 71\cdot 181 = 49{,}049{,}863{,}863$ ($t = 60$) | $> \mathbf{0.09592928}$ | $> \mathbf{0.00002516}$ | $> \mathbf{0.00145844}$ |
| **$6$** ($p + 6^k$) | $5\cdot 7\cdot 11\cdot 13\cdot 31\cdot 37\cdot 43\cdot 97\cdot 101 = 2{,}418{,}405{,}174{,}185$ ($t = 60$) | $> \mathbf{0.06818967}$ | $> \mathbf{0.00000506}$ | $> \mathbf{0.00014949}$ |
| **$10$** ($p + 10^k$) | $3\cdot 7\cdot 11\cdot 13\cdot 31\cdot 37\cdot 41\cdot 73\cdot 101\cdot 137 = 142{,}648{,}565{,}240{,}181$ ($t = 120$) | $> \mathbf{0.06606423}$ | $> \mathbf{0.00000977}$ | $> \mathbf{0.00059856}$ |

*Specifically, the certified exact rational lower bounds are:*
- **Base $b = 3$:**
  $$
  d(3) \;\ge\; \frac{80850110267213923003553}{913777865000000000000000}, \quad
  d_1(3) \;\ge\; \frac{1057205980525239}{45294903147812500000000000}, \quad
  d_{\le 2}(3) \;\ge\; \frac{1684714850426072727}{45294903147812500000000000}
  $$
  *(with the $t = 72$ modulus also yielding $d(3) \ge \frac{63687520635708672570840307}{724718450365000000000000000} > 0.08787898$).*
- **Base $b = 5$:**
  $$
  d(5) \;\ge\; \frac{4705318248725275829836213}{49049863863000000000000000}, \quad
  d_1(5) \;\ge\; \frac{411470910110545419}{16349954621000000000000}, \quad
  d_{\le 2}(5) \;\ge\; \frac{1490340448218992962159}{1021872163812500000000000}.
  $$
- **Base $b = 6$:**
  $$
  d(6) \;\ge\; \frac{8245513357401258671813909}{120920258709250000000000000}, \quad
  d_1(6) \;\ge\; \frac{191508094659709413}{37787580846640625000000}, \quad
  d_{\le 2}(6) \;\ge\; \frac{4519234718627791164203}{30230064677312500000000000}.
  $$
- **Base $b = 10$:**
  $$
  d(10) \;\ge\; \frac{785330735864035771148500299}{11887380436681750000000000000}, \quad
  d_1(10) \;\ge\; \frac{7261648758661902267981}{742961277292609375000000000}, \quad
  d_{\le 2}(10) \;\ge\; \frac{1778843143027733232789939}{2971845109170437500000000000}.
  $$

*In particular, for every base $b \in \{3, 5, 6, 10\}$ (including ternary powers $p + 3^k$ and decimal powers $p + 10^k$), a strictly positive proportion of all positive integers admit a **unique** representation as $p + b^k$.*

---

## 2. Generalized Analytic Infrastructure for Arbitrary Bases $2 \le b \le 10$

Fix an integer base $2 \le b \le 10$ and an odd squarefree modulus $\ell_0 \ge 1$ satisfying $\gcd(\ell_0, 2 b) = 1$, with multiplicative order $t := \operatorname{ord}_{\ell_0}(b)$ satisfying $6 \mid t$. Define the odd prime-divisor singular-series factor of $b$ and of $\ell_0$:
$$
\sigma_{\mathrm{odd}}(b) \;:=\; \prod_{\substack{\mathfrak{p} \mid b \\ \mathfrak{p} > 2}} \frac{\mathfrak{p} - 1}{\mathfrak{p} - 2}, \qquad
\sigma(\ell_0) \;:=\; \prod_{\mathfrak{p} \mid \ell_0} \frac{\mathfrak{p} - 1}{\mathfrak{p} - 2},
$$
so $\sigma_{\mathrm{odd}}(3) = 2$, $\sigma_{\mathrm{odd}}(5) = \frac{4}{3}$, $\sigma_{\mathrm{odd}}(6) = 2$, and $\sigma_{\mathrm{odd}}(10) = \frac{4}{3}$. For every divisor $g \mid t$, define the base-$b$ filtered multiplicative singular-series average and its cutoff decomposition at $Q_0 = P_1$:
$$
A_{\ell_0, b}(g) \;:=\; \sum_{\substack{q \ge 1 \text{ squarefree} \\ \gcd(q,\, 2 b \ell_0) = 1}} \frac{\gcd\bigl(t,\, \operatorname{ord}_q(b)\bigr)}{\varphi_2(q)\,\operatorname{ord}_q(b)}\,\mathbf{1}_{\gcd(t,\, \operatorname{ord}_q(b)) \mid g}
\;=\; A_{\ell_0, b, \le Q_0}(g) + T_{\ell_0, b}(g; Q_0),
$$
where $\varphi_2(q) := \prod_{\mathfrak{p} \mid q} (\mathfrak{p} - 2)$ (with $\operatorname{ord}_1(b) = 1$ and $\varphi_2(1) = 1$), $A_{\ell_0, b, \le Q_0}(g)$ restricts the sum to $q \le Q_0$, and $T_{\ell_0, b}(g; Q_0)$ is the tail over $q > Q_0$. Define also the $g$-filtered cumulative order-product function
$$
M_{\ell_0, b}^{(g)}(m) \;:=\; \sum_{\substack{d \ge 1 \text{ sqf},\; (d, 2 b \ell_0) = 1 \\ \gcd(t, \operatorname{ord}_d(b)) \mid g,\; \operatorname{ord}_d(b) \le m}} \frac{1}{\varphi_2(d)}, \qquad
B_g \;:=\; \prod_{\substack{\mathfrak{p} \le P_1,\; \mathfrak{p} \nmid 2 b \ell_0 \\ \gcd(t, \operatorname{ord}_\mathfrak{p}(b)) \mid g}} \frac{\mathfrak{p} - 1}{\mathfrak{p} - 2}.
$$

### Lemma 2.1 (Generalized First and Factorial Second Moments Modulo $\ell_0$)

*Put $L_b := \lfloor \log_b N \rfloor$ and $r_b^{(N)}(n) := \#\{(p, \nu) : p \text{ prime},\; 1 \le \nu \le L_b,\; p + b^\nu = n\}$ (note $r_b^{(N)}(n) = r_b(n)$ for every $n \le N$). For every residue class $k \pmod{\ell_0}$, set $\mathrm{valid}(k) := \{r \in \mathbb{Z}/t\mathbb{Z} : \gcd(k - b^r, \ell_0) = 1\}$, $m(k) := |\mathrm{valid}(k)|$, and $W(k) := \sum_{r_1, r_2 \in \mathrm{valid}(k)} A_{\ell_0, b}(\gcd(t, r_1 - r_2))$ (with $\gcd(t, 0) := t$). Applying Theorem 1(a) of [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) (eq. `(1.1)`, via frozen [`romanov_chi_233_384_proof.md`](romanov_chi_233_384_proof.md) Theorem 1) at $C_1 = \frac{11754061837036680}{1781072417989817}$ and $\varepsilon := \varepsilon_{\mathrm{charge}}/2 = 5 \times 10^{-7}$ (where $\varepsilon_{\mathrm{charge}} := 10^{-6}$), we have as $N \to \infty$:*
$$
\begin{aligned}
\frac{\ell_0}{N} \sum_{\substack{n \le N \\ n \equiv k \pmod{\ell_0}}} r_b(n) &\;=\; s_1(k) + o_{\ell_0, b}(1), &\qquad
s_1(k) &\;:=\; \frac{\ell_0\, m(k)}{t\,\varphi(\ell_0)\log b}, \\
\frac{\ell_0}{N} \sum_{\substack{n \le N \\ n \equiv k \pmod{\ell_0}}} r_b(n)\bigl(r_b(n) - 1\bigr) &\;\le\; w(k) + o_{\ell_0, b}(1), &\qquad
w(k) &\;:=\; \bigl(C_1 + \varepsilon_{\mathrm{charge}}\bigr)\frac{\ell_0\, C_2\,\sigma(\ell_0)\,\sigma_{\mathrm{odd}}(b)}{\varphi(\ell_0)\, t^2 (\log b)^2}\, W(k).
\end{aligned}
\tag{2.1}
$$

*Proof.* The argument follows Lemma 4.1 of frozen [`romanov_chi_233_384_proof.md`](romanov_chi_233_384_proof.md), tracking the base $b$ and its odd prime factors:
1. **First moment:** Truncate exponents at $\nu \le L_b' := \lfloor \log_b(N / (\log N)^2) \rfloor$ (the remaining $O(\log \log N)$ exponents contribute $O(N \frac{\log \log N}{\log N}) = o(N)$). For each $r \in \{0, \dots, t - 1\}$ and each $\nu \equiv r \pmod t$ with $1 \le \nu \le L_b'$, $p = n - b^\nu \equiv k - b^r \pmod{\ell_0}$. If $\gcd(k - b^r, \ell_0) > 1$, then at most one prime $p \mid \ell_0$ can satisfy $p \equiv k - b^r \pmod{\ell_0}$, contributing $O(L_b) = o(N)$. If $r \in \mathrm{valid}(k)$, the Siegel–Walfisz / PNT-in-AP asymptotic gives $\pi(N - b^\nu; \ell_0, k - b^r) = (1 + o(1)) \frac{N}{\varphi(\ell_0) \log N}$. Since there are $\frac{\log N}{t \log b} + O(\log \log N)$ such $\nu$, summing over $r \in \mathrm{valid}(k)$ and multiplying by $\frac{\ell_0}{N}$ gives $s_1(k) + o_{\ell_0, b}(1)$.
2. **Factorial second moment:** We count ordered quadruples $(p_1, p_2, \nu_1, \nu_2)$ with $1 \le \nu_1, \nu_2 \le L_b$, $\nu_1 \neq \nu_2$, and $p_1 + b^{\nu_1} = p_2 + b^{\nu_2} = n \le N$, $n \equiv k \pmod{\ell_0}$. Let $h := |b^{\nu_1} - b^{\nu_2}| = b^{\min(\nu_1, \nu_2)}(b^{|\nu_1 - \nu_2|} - 1) > 0$.
   - **Parity:** Whether $b$ is even ($b \in \{2, 4, 6, 8, 10\}$) or odd ($b \in \{3, 5, 7, 9\}$), $b^{\nu_1}$ and $b^{\nu_2}$ have the **same** parity for all $\nu_1, \nu_2 \ge 1$, so $h = |b^{\nu_1} - b^{\nu_2}|$ is **always a positive even integer** ($2 \mid h$, $0 < h < N$).
   - **AP compatibility:** Writing $c_1 := k - b^{r_1} \pmod{\ell_0}$ and $c_2 := k - b^{r_2} \pmod{\ell_0}$ for $\nu_j \equiv r_j \pmod t$, if either $r_1 \notin \mathrm{valid}(k)$ or $r_2 \notin \mathrm{valid}(k)$ then $p_1$ or $p_2$ must divide $\ell_0$, contributing $O(L_b^2) = o(N)$. When $r_1, r_2 \in \mathrm{valid}(k)$, we have $\gcd(c_1, \ell_0) = \gcd(c_2, \ell_0) = 1$, and orienting the pair to have positive difference $h$ yields $p_{\mathrm{hi}} - p_{\mathrm{lo}} = h$ with both residue classes coprime to $\ell_0$. Applying `(1.1)` (uniformly over all even $0 < h < N$, with $\varepsilon = \varepsilon_{\mathrm{charge}}/2$ and $N$ large enough) bounds the number of prime pairs for fixed $(\nu_1, \nu_2)$ by
     $$
     (C_1 + \varepsilon)\,\frac{C_2 N}{\varphi(\ell_0)(\log N)^2} \prod_{\substack{\mathfrak{p} \mid h \ell_0 \\ \mathfrak{p} > 2}} \frac{\mathfrak{p} - 1}{\mathfrak{p} - 2}.
     $$
   - **Exact prime-factor partition and dominated convergence:** Because $\gcd(\ell_0, 2 b) = 1$ and $h = b^{\min(\nu_1, \nu_2)}(b^{|\nu_1 - \nu_2|} - 1)$, every odd prime $\mathfrak{p} \mid h \ell_0$ falls into exactly one of three disjoint sets:
     (i) $\mathfrak{p} \mid \ell_0$, contributing $\sigma(\ell_0)$;
     (ii) $\mathfrak{p} \mid b$ with $\mathfrak{p} > 2$ (always dividing $b^{\min(\nu_1, \nu_2)} \mid h$ since $\min(\nu_1, \nu_2) \ge 1$), contributing $\sigma_{\mathrm{odd}}(b)$;
     (iii) $\mathfrak{p} \nmid 2 b \ell_0$ dividing $b^{|\nu_1 - \nu_2|} - 1$ (equivalently $\operatorname{ord}_\mathfrak{p}(b) \mid |\nu_1 - \nu_2|$).
     Expanding $\prod_{\mathfrak{p} \nmid 2 b \ell_0,\, \operatorname{ord}_\mathfrak{p}(b) \mid |\nu_1 - \nu_2|} \bigl(1 + \frac{1}{\mathfrak{p} - 2}\bigr) = \sum_{\substack{q \ge 1 \text{ sqf} \\ \gcd(q, 2 b \ell_0) = 1}} \frac{\mathbf{1}_{\operatorname{ord}_q(b) \mid |\nu_1 - \nu_2|}}{\varphi_2(q)}$, for each fixed squarefree $q$ with $\gcd(q, 2 b \ell_0) = 1$ and $o := \operatorname{ord}_q(b)$:
     - *Fixed-$q$ limit:* a congruence $\nu_1 - \nu_2 \equiv 0 \pmod o$ restricted to $\nu_1 \equiv r_1 \pmod t$, $\nu_2 \equiv r_2 \pmod t$ is solvable iff $\gcd(t, o) \mid (r_1 - r_2)$ (equivalently $\gcd(t, o) \mid \gcd(t, r_1 - r_2)$), in which case as $L_b \to \infty$ the count of ordered pairs $1 \le \nu_1, \nu_2 \le L_b$ ($\nu_1 \neq \nu_2$) divided by $(L_b / t)^2$ converges to $\frac{\gcd(t, o)}{o}$.
     - *Uniform summable majorant (using $\nu_1 \neq \nu_2$):* there are at most $2 \lfloor (L_b - 1) / o \rfloor$ nonzero signed differences $\nu_1 - \nu_2 \in [-(L_b - 1), L_b - 1] \setminus \{0\}$ divisible by $o$, each attained by at most $L_b$ ordered pairs $(\nu_1, \nu_2) \in \{1, \dots, L_b\}^2$. Dividing this pair count by $(L_b / t)^2$ gives at most $\frac{2 t^2}{o}$; multiplying by the divisor weight $\frac{1}{\varphi_2(q)}$ yields the uniform weighted-summand upper bound $\frac{2 t^2}{\varphi_2(q)\, o} \le 2 t^2 \frac{\gcd(t, o)}{\varphi_2(q)\, o}$, which is summable over all squarefree $q$ with $\gcd(q, 2 b \ell_0) = 1$ by the convergence of $A_{\ell_0, b}(t) < \infty$ proved in Lemma 2.2 below.
     By dominated convergence,
     $$
     \sum_{\substack{1 \le \nu_1, \nu_2 \le L_b,\; \nu_1 \neq \nu_2 \\ \nu_1 \equiv r_1,\; \nu_2 \equiv r_2 \pmod t}} \prod_{\substack{\mathfrak{p} \nmid 2 b \ell_0 \\ \operatorname{ord}_\mathfrak{p}(b) \mid |\nu_1 - \nu_2|}} \frac{\mathfrak{p} - 1}{\mathfrak{p} - 2}
     \;=\; \bigl(1 + o_{\ell_0, b}(1)\bigr)\left(\frac{\log N}{t \log b}\right)^2 A_{\ell_0, b}\bigl(\gcd(t, r_1 - r_2)\bigr).
     $$
     The $(\log N)^2$ cancels identically (leaving $1 / (\log b)^2$), and the strict gap $\varepsilon < \varepsilon_{\mathrm{charge}}$ absorbs the $o_{\ell_0, b}(1)$ factor on $A_{\ell_0, b}$ for all sufficiently large $N$. Multiplying by $\frac{\ell_0}{N}$ and summing over $r_1, r_2 \in \mathrm{valid}(k)$ proves `(2.1)`. $\square$

### Lemma 2.2 (Generalized Self-Contained Tail Bounds for All Bases $2 \le b \le 10$ at $Q_0 = P_1 = 20{,}000{,}000$)

*Set $Q_0 = P_1 := 20{,}000{,}000$, $P_{\mathrm{tiny}} := 100$, $P_{\mathrm{mid}} := 3{,}000$, and $M_{\lim} := 100{,}000$. The analytic upper bounds below hold for every integer base $2 \le b \le 10$ and every odd squarefree modulus $\ell_0$ with $\gcd(\ell_0, 2 b) = 1$ and $6 \mid t = \operatorname{ord}_{\ell_0}(b)$. In particular, for each of the five supported configurations of Theorem 1 (all of whose prime divisors satisfy $p \le P_1$ with nonempty finite eligible prime set), the integer output `avg_ub_S[g]` of `compute_exact_Q_A_ell_base_b` in [`certify_generalized_romanov_exact_Q.py`](certify_generalized_romanov_exact_Q.py) satisfies unconditionally*
$$
A_{\ell_0, b}(g) \;\le\; \frac{\text{\texttt{avg\_ub\_S[g]}}}{S} \qquad (g \mid t,\; S = 10^{12})
$$
*with zero external $R_0(b)$ citations.*

*Proof.* We verify each generalized analogue of Lemmas 4.2–4.5 and Proposition 4.6 of frozen [`romanov_chi_233_384_proof.md`](romanov_chi_233_384_proof.md) for arbitrary $2 \le b \le 10$ at $Q_0 = P_1 = 20{,}000{,}000$:

1. **Generalized Lemma 4.2 (Euler-product majorant for $M_{\ell_0, b}^{(g)}(m)$ with $Y_b(m) := 2 P_1 + 2 m^2$):**
   Every squarefree $d$ counted in $M_{\ell_0, b}^{(g)}(m)$ has prime factors in the union of $\{\mathfrak{p} \le P_1 : \mathfrak{p} \nmid 2 b \ell_0,\; \gcd(t, \operatorname{ord}_\mathfrak{p}(b)) \mid g,\; \operatorname{ord}_\mathfrak{p}(b) \le m\}$ and $\mathcal{P}_m := \{\mathfrak{p} > P_1 : \mathfrak{p} \nmid 2 b \ell_0,\; \operatorname{ord}_\mathfrak{p}(b) \le m\}$ (dropping the $g$-filter on primes $> P_1$ is conservative). Expanding the Euler product gives
   $$
   M_{\ell_0, b}^{(g)}(m) \;\le\; \left(\prod_{\substack{\mathfrak{p} \le P_1,\; \mathfrak{p} \nmid 2 b \ell_0 \\ \gcd(t, \operatorname{ord}_\mathfrak{p}(b)) \mid g,\; \operatorname{ord}_\mathfrak{p}(b) \le m}} \frac{\mathfrak{p} - 1}{\mathfrak{p} - 2}\right)\left(\prod_{\mathfrak{p} \in \mathcal{P}_m} \frac{\mathfrak{p} - 1}{\mathfrak{p} - 2}\right).
   $$
   Every $\mathfrak{p} \in \mathcal{P}_m$ divides $\prod_{j=1}^m (b^j - 1) < b^{m(m+1)/2}$, so $\sum_{\mathfrak{p} \in \mathcal{P}_m} \log \mathfrak{p} < \frac{m(m+1)}{2}\log b$.
   - *Exponential bound (used for $1 \le m \le 3{,}000$):* $|\mathcal{P}_m| \le \frac{m(m+1)\log b}{2\log P_1}$ and every $\mathfrak{p} \in \mathcal{P}_m$ obeys $\frac{\mathfrak{p}-1}{\mathfrak{p}-2} = 1 + \frac{1}{\mathfrak{p}-2} \le \exp(\frac{1}{P_1 - 2})$, hence $\prod_{\mathfrak{p} \in \mathcal{P}_m} \frac{\mathfrak{p}-1}{\mathfrak{p}-2} \le \exp\bigl(\frac{m(m+1)\log b}{2(P_1 - 2)\log P_1}\bigr)$. For $m \le 3{,}000$, $b \le 10$, and $P_1 = 20{,}000{,}000$, the exponent is $< 0.031 < 1$, lying strictly inside `exp_small_hi_S`'s domain $[0, 1)$.
   - *Chebyshev–Mertens bound with $Y_b(m) := 2 P_1 + 2 m^2$:* Since $Y_b(m) \ge 4 \cdot 10^7$, Rosser–Schoenfeld [RS62, Theorems 9–10] give $\vartheta(Y_b(m)) > Y_b(m)(1 - \frac{1}{\log(4 \cdot 10^7)}) > 0.94287\, Y_b(m)$ and $\vartheta(P_1) < 1.01624\, P_1$, whence for every $m \ge 1$ and $2 \le b \le 10$:
     $$
     \vartheta\bigl(Y_b(m)\bigr) - \vartheta(P_1) \;>\; 0.86950\, P_1 + 1.88574\, m^2 \;>\; 1.15130\,(m^2 + m) \;>\; \frac{m(m + 1)}{2}\log b
     $$
     (as $0.86950 \cdot 2 \cdot 10^7 + 0.73444\,m^2 - 1.15130\,m > 1.7 \cdot 10^7 > 0$). By greedy rearrangement, $\prod_{\mathfrak{p} \in \mathcal{P}_m} \frac{\mathfrak{p}-1}{\mathfrak{p}-2} \le \prod_{P_1 < \mathfrak{p} \le Y_b(m)} \frac{\mathfrak{p}-1}{\mathfrak{p}-2}$. Writing $H(x) := \prod_{\mathfrak{p} \le x} \frac{\mathfrak{p}}{\mathfrak{p}-1}$ and $\delta_x := \frac{1}{2(\log x)^2}$, Rosser–Schoenfeld [RS62, Theorem 8, eqs. (3.28)–(3.29)] give $e^\gamma (\log x)(1 - \delta_x) < H(x) < e^\gamma (\log x)(1 + \delta_x)$ for all $x \ge 286$, whence for $Y_b(m) > P_1 = 2 \cdot 10^7$:
     $$
     \prod_{P_1 < \mathfrak{p} \le Y_b(m)} \frac{\mathfrak{p} - 1}{\mathfrak{p} - 2}
     \;=\; \frac{H(Y_b(m))}{H(P_1)} \prod_{P_1 < \mathfrak{p} \le Y_b(m)} \left(1 + \frac{1}{\mathfrak{p}(\mathfrak{p} - 2)}\right)
     \;\le\; \frac{\log Y_b(m)}{\log P_1}\,\frac{1 + \delta_{Y_b(m)}}{1 - \delta_{P_1}}\exp\!\left(\frac{1}{P_1 - 2}\right)
     \;<\; 1.01\,\frac{\log Y_b(m)}{\log P_1}
     $$
     (since $\frac{1 + \delta_{Y_b(m)}}{1 - \delta_{P_1}}\exp(\frac{1}{P_1 - 2}) < 1.004 < 1.01$).
   - *Asymptotic constant $C_{M, g}$ for $m > P_1$:* Bounding the first Euler product by $B_g$ and noting $2 P_1 + 2 m^2 < 2.000001\, m^2$ for all $m > P_1 = 2 \cdot 10^7$ gives
     $$
     1.01\,\frac{\log(2 P_1 + 2 m^2)}{\log P_1} \;<\; 1.01\,\frac{2\log m + \log(2.000001)}{\log P_1}
     \;<\; \frac{1.01\,(2 + 0.0413)}{\log P_1}\,\log m \;<\; \frac{2.121}{\log P_1}\,\log m,
     $$
     establishing $M_{\ell_0, b}^{(g)}(m) \le C_{M, g}\log m$ with $C_{M, g} := \frac{2121}{1000\log P_1}\, B_g$ for all $m > P_1$.

2. **Generalized Lemma 4.3 (Large-prime weight $g_{\mathrm{Ferm}, b}(m)$ for $2 \le b \le 10$):**
   Every odd prime $q > P_1$ with $\operatorname{ord}_q(b) = m$ satisfies $q \equiv 1 \pmod{s_j(m)}$ and divides the algebraic factor of $b^m - 1$ corresponding to its divisibility branch $j \in \{0, 1, 2\}$:
   - $j = 0$ ($2 \mid m$): $s_0(x) := x$, $E_0(x) := \frac{x + 2}{2}$, and $q \mid (b^{m/2} + 1) < 2 b^{m/2} \le b^{(m+2)/2} = b^{E_0(m)}$ (since $b \ge 2$);
   - $j = 1$ ($2 \nmid m$, $3 \mid m$): $s_1(x) := 2 x$ (as $q$ is odd), $E_1(x) := \frac{2 x + 3}{3}$, and $q \mid (b^{2m/3} + b^{m/3} + 1) < b \cdot b^{2m/3} = b^{E_1(m)}$ (for $b = 2$, $2^{m/3} + 1 < 2^{2m/3}$ for all $m \ge 3$; for $b \ge 3$, $b^{2m/3} + b^{m/3} + 1 < 2 b^{2m/3} < b \cdot b^{2m/3}$);
   - $j = 2$ ($\gcd(m, 6) = 1$): $s_2(x) := 2 x$, $E_2(x) := x$, and $q \mid (b^m - 1) < b^{E_2(m)}$.
   In all three branches, the number of such primes $q > P_1$ is at most $N_b(m) := \lfloor E_j(m)\log b / \log P_1 \rfloor$.
   - If $N_b(m) = 0$, no odd prime $q > P_1$ has $\operatorname{ord}_q(b) = m$, so $g_{\mathrm{Ferm}, b}(m) = 0$.
   - If $N_b(m) \ge 1$, ordering such primes as $q_1 < \dots < q_r$ ($r \le N_b(m)$) gives $q_i - 2 \ge a_0(m) + (i - 1) s_j(m)$ where $a_0(m) := \max(P_1 - 1, s_j(m) - 1)$, whence
     $$
     g_{\mathrm{Ferm}, b}(m) \;:=\; \sum_{\substack{q > P_1 \text{ prime} \\ \operatorname{ord}_q(b) = m}} \frac{1}{q - 2}
     \;\le\; \min\!\left(\frac{N_b(m)}{a_0(m)},\; \frac{1}{a_0(m)} + \frac{1}{s_j(m)}\log\!\left(1 + \frac{(N_b(m) - 1)\, s_j(m)}{a_0(m)}\right)\right).
     $$
   Moreover, for all $m > P_1 = 2 \cdot 10^7$ and $2 \le b \le 10$, we have $\frac{\log b}{\log P_1} \le \frac{\log 10}{\log(2 \cdot 10^7)} < 0.1370$, so in branch $j = 0$ ($s_0(m) = m, a_0(m) = m - 1$), $1 + \frac{(N_b(m) - 1)m}{m - 1} = \frac{m N_b(m) - 1}{m - 1} < \frac{m}{m - 1}\frac{m + 2}{2}\cdot 0.1370 < 0.0686 m < m$, giving $g_{\mathrm{Ferm}, b}(m) < \frac{1}{m - 1} + \frac{\log m}{m} < \frac{8}{7}\frac{\log m}{m}$ (since $\frac{m}{m - 1}\frac{1}{\log P_1} < 0.06 < \frac{1}{7}$); and in branches $j \in \{1, 2\}$ ($s_j(m) = 2 m, a_0(m) = 2 m - 1$), $1 + \frac{(N_b(m) - 1)2m}{2m - 1} < 0.1371 m < m$, giving $g_{\mathrm{Ferm}, b}(m) < \frac{1}{2m - 1} + \frac{\log m}{2 m} < \frac{8}{7}\frac{\log m}{m}$. Thus the tail bound $g_{\mathrm{Ferm}, b}(m) \le \frac{8}{7}\frac{\log m}{m}$ for $m > P_1$ holds uniformly for all $2 \le b \le 10$.

3. **Generalized Lemmas 4.4–4.5, Proposition 4.6, $d_2 \ge 2$ exclusion, and exact bucket telescoping:**
   - Every prime $p > P_1 = Q_0$ with $\gcd(p, b) = 1$ obeys $b^{\operatorname{ord}_p(b)} - 1 \ge p > Q_0$, hence $\operatorname{ord}_p(b) \ge \lfloor \log_b Q_0 \rfloor + 1$ (and every integer $q > Q_0$ with $\gcd(q, b) = 1$ obeys $\operatorname{ord}_q(b) > \log_b Q_0$; the exact integer floor $k = \lfloor \log_b Q_0 \rfloor$ is computed via exact power comparisons $b^k \le Q_0 < b^{k+1}$, yielding $k = 15, 10, 9, 7$ for $b = 3, 5, 6, 10$). Thus $m_{\min} := \min\bigl(\{\operatorname{ord}_p(b) : p \le P_1,\; p \nmid 2 b \ell_0\} \cup \{\lfloor \log_b Q_0 \rfloor + 1\}\bigr)$ (always well-defined even if the finite set is empty) is a valid global lower bound on $\operatorname{ord}_p(b)$ over all primes $p \nmid 2 b \ell_0$.
   - Since $P_{\mathrm{mid}}^2 = 9{,}000{,}000 < 20{,}000{,}000 = Q_0$, in both **$g$-filtered Piece 2b** ($p_2 < p_1 \in (P_{\mathrm{tiny}}, P_{\mathrm{mid}}]$, $q = p_1 p_2 d_2 > Q_0$) and **unfiltered `T_pp(1b)`** ($p \le P_{\mathrm{mid}}$, $p_2 \in (P_{\mathrm{tiny}}, P_{\mathrm{mid}}]$, $p_2 \neq p$, $q = p p_2 d_2 > Q_0$) we have $p_1 p_2 \le P_{\mathrm{mid}}^2 < Q_0 \implies d_2 = q / (p_1 p_2) \ge 2$, excluding $d_2 = 1$ rigorously (using $M_{\ell_0, b}^{(g)} - 1$ for $g$-filtered Piece 2b and $M_{\ell_0, b}^{(t)} - 1$ for unfiltered `T_pp(1b)`).
   - Partitioning $(M_{\lim}, P_1]$ into $n_{\mathrm{hb}} = 533$ consecutive 1% geometric buckets $[b_{\mathrm{lo}}, b_{\mathrm{hi}}]$, using $6 \mid t$ so every $m \in [b_{\mathrm{lo}}, b_{\mathrm{hi}}]$ with $\gcd(t, m) = g_0$ falls in the single branch $j = j(g_0)$ with strictly increasing $E_j(x), s_j(x)$ and $a_{0, \mathrm{lo}, j} := \max(P_1 - 1, s_j(b_{\mathrm{lo}}) - 1)$, advancing cumulative weights before applying the telescoping weight $\frac{b_{\mathrm{hi}} + 1 - b_{\mathrm{lo}}}{b_{\mathrm{lo}}(b_{\mathrm{hi}} + 1)}$, and using the exact integral tails for $m > P_1$ from frozen Lemma 4.5 (identical since $C_{M, g}$ and $\frac{8}{7}\frac{\log m}{m}$ hold identically) bounds $T_{\ell_0, b}(g; Q_0)$ from above.
   - Outward exact-$\mathbb{Q}$ rounding: lower-bounding quantities (`log_rat_lo_S`, `pow_eighth_lo_S`, `logb_Q0_lo_s`) round downward via integer floor `//`; the integer prime-count cap $N_b(m)$ is upper-bounded by flooring an upper enclosure of the real ratio; and every upper-bounding quotient rounds upward via `cdiv` or exact negated floor `-((-a) // b)`. Hence $A_{\ell_0, b}(g) \le \text{\texttt{avg\_ub\_S[g]}} / S$ for all $g \mid t$. $\square$

### Lemma 2.3 (Exact $D_{t_{\mathrm{base}}}$ Base-Mask Collapse and $\mathrm{rot}_{t_{\mathrm{base}}}$ Kill-Mask Orbit Collapse for Base $b$)

*Write $\ell_0 = \ell_{\mathrm{base}} \cdot \ell_{\mathrm{extra}}$ with $\gcd(\ell_{\mathrm{base}}, \ell_{\mathrm{extra}}) = 1$, $t_{\mathrm{base}} := \operatorname{ord}_{\ell_{\mathrm{base}}}(b) \mid t := \operatorname{ord}_{\ell_0}(b)$, and $n_{\mathrm{rep}} := t / t_{\mathrm{base}}$. For any divisor-indexed integer weights $\{U(g) : g \mid t\}$, define the $D_t$-invariant kernel $G_S[r_1][r_2] := U(\gcd(t, r_1 - r_2))$ ($r_1, r_2 \in \mathbb{Z}/t\mathbb{Z}$) and $W_S(k) := \sum_{r_1, r_2 \in \mathrm{valid}(k)} G_S[r_1][r_2]$ (so whenever $U(g) \ge S\, A_{\ell_0, b}(g)$ for all $g \mid t$ — as supplied by `avg_ub_S[g]` from Lemma 2.2 on each of the five supported configurations of Theorem 1 — we have $W(k) \le W_S(k) / S$ for all $k \pmod{\ell_0}$). Let $\{(V_{t_{\mathrm{base}}}, \mu_b)\}$ be the dihedral $D_{t_{\mathrm{base}}}$-orbits of distinct nonempty $t_{\mathrm{base}}$-bit valid masks weighted by the number of residues $k_b \in \mathbb{Z}/\ell_{\mathrm{base}}\mathbb{Z}$ whose mask lies in each orbit (with $\sum \mu_b + \mu_0 = \ell_{\mathrm{base}}$, where $\mu_0$ counts empty base masks), and let $\{(K, \mu_e)\}$ be the weighted $\mathrm{rot}_{t_{\mathrm{base}}}$ kill-mask orbits of $\mathbb{Z}/\ell_{\mathrm{extra}}\mathbb{Z}$ (with $\sum \mu_e = \ell_{\mathrm{extra}}$). For each pair $(V_{t_{\mathrm{base}}}, K)$, set $V(V_{t_{\mathrm{base}}}, K) := V_{t_{\mathrm{base}}}^{\mathrm{rep}} \setminus K$ (repeating $V_{t_{\mathrm{base}}}$ across the $n_{\mathrm{rep}}$ blocks of length $t_{\mathrm{base}}$ in $\mathbb{Z}/t\mathbb{Z}$), $m(V_{t_{\mathrm{base}}}, K) := |V(V_{t_{\mathrm{base}}}, K)|$, and $W_S(V_{t_{\mathrm{base}}}, K) := \sum_{r_1, r_2 \in V(V_{t_{\mathrm{base}}}, K)} G_S[r_1][r_2]$. Then for any functional $\Phi(m, W_S)$ satisfying $\Phi(0, 0) = 0$:*
$$
\frac{1}{\ell_0} \sum_{k \bmod \ell_0} \Phi\bigl(m(k), W_S(k)\bigr)
\;=\; \frac{1}{\ell_0} \sum_{(V_{t_{\mathrm{base}}}, \mu_b)} \mu_b \sum_{(K, \mu_e)} \mu_e\, \Phi\bigl(m(V_{t_{\mathrm{base}}}, K),\, W_S(V_{t_{\mathrm{base}}}, K)\bigr).
$$
*In particular, for each of the five supported configurations of Theorem 1 (each with nonempty `extra_primes`), specializing **both** $U(g) := \text{\texttt{avg\_ub\_S[g]}}$ (from Lemma 2.2) and $\Phi$ to the three exact-integer lower-bound functionals $\Phi_d, \Phi_{d_1}, \Phi_{d_{\le 2}}$ defined in Section 3 below (each vanishing at $(0, 0)$), then dividing each average by $S_{\mathrm{HI}}$, yields identically the three exact rational density lower bounds returned by `eval_generalized_esp`.*

*Proof.* Identical to Lemma 2.2 of [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) with $2$ replaced by $b$: since $\gcd(b, p) = 1$ for every $p \mid \ell_{\mathrm{extra}}$, $a \mapsto b a \bmod p$ is a bijection on $\mathbb{Z}/p\mathbb{Z}$ and the involution $\iota : \mathbb{Z}/p\mathbb{Z} \to \mathbb{Z}/p\mathbb{Z}$ defined by $\iota(0) = 0$ and $\iota(a) = a^{-1} \bmod p$ for $a \not\equiv 0 \pmod p$ is a bijection on $\mathbb{Z}/p\mathbb{Z}$, yielding exact $D_t$-invariance of every prime kill-mask multiset $\{M_p(a) : a \bmod p\}$ and of $G_S$ (all exhaustively verified at runtime alongside exact minimality of $t_{\mathrm{base}} = \operatorname{ord}_{\ell_{\mathrm{base}}}(b)$ and production $D_{t_{\mathrm{base}}}$-class count guards). On the five supported configurations of Theorem 1, `eval_generalized_esp` and `main` execute three collapse/convolution checks on each of the five configurations, plus a direct full-modulus positive-witness check on each of the four positive-$d_1$ configurations:
1. a **direct production two-extra-prime mask-union check** comparing the actual production dictionary `kill_groups` (immediately after absorbing `extra_primes[1]`) bit-for-bit against a brute-force gcd histogram modulo `extra_primes[0] * extra_primes[1]`;
2. a **Tier-A full-modulus uncollapsed exact-mask oracle** on `ep_test = extra_primes[0]` ($\ell_{\mathrm{test}} = \ell_{\mathrm{base}} \cdot \mathrm{ep}_{\mathrm{test}}$ residues, using the production period $t$ and production weight table `avg_ub_S` to verify the algebraic collapse) compared directly against the production evaluator `eval_generalized_esp`;
3. a **Tier-B residue-by-residue CRT brute-force check** over a complete chiral $D_{t_{\mathrm{base}}}$ class (reporting the exact CRT iteration count `len(test_kbs) * ep_test` separately from `ell_test`) compared against the shared production kernel `_eval_single_vb_orbit`;
4. *(on the four positive-$d_1$ configurations: $b = 3, t = 72$; $b = 5$; $b = 6$; $b = 10$)* a **direct full-modulus positive unique-representation witness check** ($k = 20{,}036{,}464{,}241$; $27{,}934{,}561{,}777$; $122{,}275{,}730{,}865$; $104{,}244{,}632{,}361{,}990$), independently verifying by direct full-modulus gcd enumeration that $s_{1, \mathrm{lo}} > w_{\mathrm{hi}}$ (strictly positive $d_1$ and $d_{\le 2}$ contributions). $\square$

---

## 3. Proof of Theorem 1

For each of the five modulus configurations $(b, \ell_{\mathrm{base}}, \ell_{\mathrm{extra}})$:
1. $b = 3$ (density, $t = 120$): $\ell_{\mathrm{base}} = 5\cdot 7\cdot 13\cdot 41 = 18{,}655$ ($t_{\mathrm{base}} = 24$, $30$ $D_{24}$-orbits), $\ell_{\mathrm{extra}} = 11\cdot 61\cdot 73 = 48{,}983$, $\ell_0 = 913{,}777{,}865$;
2. $b = 3$ (unique, $t = 72$): $\ell_{\mathrm{base}} = 5\cdot 7\cdot 13\cdot 41 = 18{,}655$ ($t_{\mathrm{base}} = 24$, $30$ $D_{24}$-orbits), $\ell_{\mathrm{extra}} = 19\cdot 37\cdot 73\cdot 757 = 38{,}848{,}483$, $\ell_0 = 724{,}718{,}450{,}365$;
3. $b = 5$ ($t = 60$): $\ell_{\mathrm{base}} = 3\cdot 7\cdot 13\cdot 31 = 8{,}463$ ($t_{\mathrm{base}} = 12$, $16$ $D_{12}$-orbits), $\ell_{\mathrm{extra}} = 11\cdot 41\cdot 71\cdot 181 = 5{,}795{,}801$, $\ell_0 = 49{,}049{,}863{,}863$;
4. $b = 6$ ($t = 60$): $\ell_{\mathrm{base}} = 5\cdot 7\cdot 13\cdot 37\cdot 43 = 723{,}905$ ($t_{\mathrm{base}} = 12$, $18$ $D_{12}$-orbits), $\ell_{\mathrm{extra}} = 11\cdot 31\cdot 97\cdot 101 = 3{,}340{,}777$, $\ell_0 = 2{,}418{,}405{,}174{,}185$;
5. $b = 10$ ($t = 120$): $\ell_{\mathrm{base}} = 3\cdot 7\cdot 11\cdot 13\cdot 37 = 111{,}111$ ($t_{\mathrm{base}} = 6$, $11$ $D_6$-orbits), $\ell_{\mathrm{extra}} = 31\cdot 41\cdot 73\cdot 101\cdot 137 = 1{,}283{,}838{,}371$, $\ell_0 = 142{,}648{,}565{,}240{,}181$;

we apply the pointwise moment inequalities of Lemma 2.3 of [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) ($\mathbf{1}_{r \ge 1} \ge \frac{2 j r - r(r-1)}{j(j+1)}$ for any integer $j \ge 1$, $\mathbf{1}_{r = 1} \ge r - r(r-1)$, and $\mathbf{1}_{1 \le r \le 2} \ge \frac{2 r - r(r-1)}{2}$, each vanishing at $r = 0$, and with $r_{b, 0}(n) - r_b(n) = \mathbf{1}_{n - 1 \text{ prime}}$ altering counts on at most $\pi(N) = o(N)$ integers) to $r_b(n)$ on each residue class $k \pmod{\ell_0}$. Set $S_{\mathrm{HI}} := 10^{15}$, and define the outward-rounded integer coefficients matching `eval_generalized_esp`:
$$
\text{\texttt{s1\_fac\_lo}} \;:=\; \left\lfloor S_{\mathrm{HI}}\,\frac{\ell_0}{t\,\varphi(\ell_0)\,\ln_{\mathrm{hi}}(b)} \right\rfloor, \qquad
\text{\texttt{c1\_fac\_hi}} \;:=\; \left\lceil S_{\mathrm{HI}}\,(C_1 + \varepsilon_{\mathrm{charge}})\,\frac{\ell_0\,\sigma(\ell_0)\,\sigma_{\mathrm{odd}}(b)\, C_{2, \mathrm{hi}}}{\varphi(\ell_0)\, t^2\, \ln_{\mathrm{lo}}(b)^2} \right\rceil
$$
(where $\ln_{\mathrm{lo}}(b), \ln_{\mathrm{hi}}(b)$ come from `log_rat_bounds_hi(b, 1)` and $C_{2, \mathrm{hi}}$ from `compute_C2_upper_exact_Q(20000)`). Then $s_{1, \mathrm{lo}}(m) := m \cdot \text{\texttt{s1\_fac\_lo}}$ and $w_{\mathrm{hi}}(W_S) := \lceil \text{\texttt{c1\_fac\_hi}} \cdot W_S / S \rceil$ satisfy $s_1(k) \ge s_{1, \mathrm{lo}}(m(k)) / S_{\mathrm{HI}}$ and $w(k) \le w_{\mathrm{hi}}(W_S(k)) / S_{\mathrm{HI}}$ (by `(2.1)` and Lemma 2.2 with $U(g) = \text{\texttt{avg\_ub\_S}}[g]$). Define the three exact-integer functionals $\Phi_d, \Phi_{d_1}, \Phi_{d_{\le 2}}$ as:
- $\Phi_d(0, 0) = \Phi_{d_1}(0, 0) = \Phi_{d_{\le 2}}(0, 0) := 0$;
- for $m \ge 1$ (so $s_{1, \mathrm{lo}} > 0$), setting $m_0 := 1 + \lfloor w_{\mathrm{hi}} / s_{1, \mathrm{lo}} \rfloor$,
  $$
  \Phi_d(m, W_S) \;:=\; \max\!\left(\{0\} \cup \left\{\left\lfloor \frac{2 j s_{1, \mathrm{lo}} - w_{\mathrm{hi}}}{j(j + 1)} \right\rfloor : j \in \{m_0 - 1, m_0, m_0 + 1\} \cap \mathbb{Z}_{\ge 1}\right\}\right),
  $$
  $\Phi_{d_1}(m, W_S) := \max(0, s_{1, \mathrm{lo}} - w_{\mathrm{hi}})$, and $\Phi_{d_{\le 2}}(m, W_S) := \max(0, \lfloor (2 s_{1, \mathrm{lo}} - w_{\mathrm{hi}}) / 2 \rfloor)$.

Averaging over $k \bmod \ell_0$ via Lemma 2.3 and dividing by $S_{\mathrm{HI}}$ produces every exact rational lower bound and strict decimal bound stated in Theorem 1.

All five configurations, all runtime $D_t$-invariance and $t_{\mathrm{base}}$-minimality checks, all three collapse/convolution checks on each of the five configurations plus the positive-witness check on each of the four positive-$d_1$ configurations, all 15 locked exact rational equalities (13 positive lower bounds and 2 zeros), and all 13 strict rational decimal inequalities pass under `python -B -W error -O certify_generalized_romanov_exact_Q.py` (exit code `0`, SHA-256 `0BF0A0C45BC7469C063CA2D03F7FC87CC85D8A8F0F96511110251489AF9A9BC9`). $\blacksquare$

---

## Primary Literature References

- **[RS62]** J. B. Rosser and L. Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. **6** (1962), 64–94.
- **[Rom34]** N. P. Romanov, *Über einige Sätze der additiven Zahlentheorie*, Math. Ann. **109** (1934), 668–678.
- **[ESP18]** C. Elsholtz and J.-C. Schlage-Puchta, *On Romanov's constant*, Math. Z. **288** (2018), 713–724.
- **[Pin06]** J. Pintz, *A note on Romanov's constant*, Acta Math. Hungar. **112** (2006), 1–14.
