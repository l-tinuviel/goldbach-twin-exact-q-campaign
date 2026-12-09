# Unconditional Signed Linnik–Goldbach with Eight Powers of Three and Eight Powers of Five in Pure Exact $\mathbb{Q}$

This document proves that **every** sufficiently large even integer $N$ can be written both as the sum of two primes and eight signed powers of three, and as the sum of two primes and eight signed powers of five:
$$
N \;=\; p_1 + p_2 + \sum_{j=1}^{8} \varepsilon_j\, 3^{\nu_j}
\qquad\text{and}\qquad
N \;=\; p_1 + p_2 + \sum_{j=1}^{8} \varepsilon_j\, 5^{\nu_j}
\qquad\bigl(\varepsilon_j \in \{-1, +1\}\bigr),
$$
with $b^{\nu_j} \le N / (\log N)^4 = o(N)$ (so $p_1 + p_2 = N + O(N / (\log N)^4)$) and $\gg N (\log N)^8$ weighted representations in both bases, **unconditionally**, using:
- **Zero GRH** and **zero unpublished exponential-sum improvements** (relying solely on the classical Vinogradov–Vaughan minor-arc estimate $\sigma = 4/5$ [PR20, Lemma 2, eq. (3.1); Dav00, Ch. 25], Pintz–Ruzsa 2020 major arcs, and uniform prime-difference bounds);
- **Zero external $R_0(b)$ singular-series citations** (certifying completely self-contained exact-$\mathbb{Q}$ upper bounds on $R_{\mathrm{sym}}^{(b)}$ and $B_{\mathrm{sym}, b}$ for $b \in \{3, 5\}$ at $Q_0 = P_1 = 2{,}000{,}000$);
- **Zero $h = 0$ major-arc diagonal loss** at leading order $N L_b^8$, achieved via the even-degree reflection polynomial $F_4(X) = X^4 - a L_b^2 X^2$ (whose square $F_4(X)^2$ has lowest-degree term $a^2 L_b^4 X^4$, with zero-sum count $r_4^{(b), \mathrm{signed}}(0) \ll_b L_b^2$, leaving $L_b^4 r_4^{(b), \mathrm{signed}}(0) R_{\mathfrak{M}}(0) \ll_b N L_b^7 = o(N L_b^8)$) together with exact closed-form polynomial maxima $H_4$ and $M_4$;
- **One single 1D real De Bruijn Collatz–Wielandt transfer-matrix certificate per base**, exploiting the exact odd-base reflection symmetry $x_L^{(b)}(\alpha + \frac{1}{2}) = -x_L^{(b)}(\alpha)$ ($b = 3$: $m = 6$, $729$ states, $h_3 = \frac{813}{1000}$; $b = 5$: $m = 4$, $625$ states, $h_5 = \frac{863}{1000}$; `V_SCALE` $= 10^{35}$, $\gamma = \frac{601}{1000} > \frac{3}{5}$);
- **Exact rational Ramanujan-convolution Gram sums** over all odd squarefree $3 \le q \le 300$ with $b \nmid q$ ($90$ moduli for $b = 3$, $100$ moduli for $b = 5$), cross-checked against hand-computed exact values at $q = 5$ ($b = 3$) and $q = 3$ ($b = 5$).

All eight certification regimes — BOTH bases $b \in \{3, 5\}$ $\times$ BOTH our `grid_scale = 5` uniform prime-difference constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ ([`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md), Theorem 1, Mode R, from frozen [`certify_goldbach_233_384_exact_Q.py`](certify_goldbach_233_384_exact_Q.py)) AND Johnston–Trudgian's $C_1 = 6.7814$ (`arXiv:2605.17825v2`, Proposition 2), AND BOTH $\delta_M = \frac{11}{25}$ AND $\delta_M = 0$ (no lower bound on $R_{\mathfrak{M}}(0)$ at all) — are verified in 100% pure exact $\mathbb{Q}$ by [`certify_signed_linnik_bases_3_5_k8_exact_Q.py`](certify_signed_linnik_bases_3_5_k8_exact_Q.py) (SHA-256 `A5ABE607A26A41151A4FCCFEE3D62B94CDE77C736F4DFA9AA10F5725F5ECA828`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, stdlib only, `python -B -W error -O` clean).

---

## 1. Main Theorem

**Theorem 1 (Unconditional Signed Linnik–Goldbach with Eight Powers of $3$ and Eight Powers of $5$).**
*Fix $b \in \{3, 5\}$. Let $N$ be a sufficiently large even integer, set $L_b := \lfloor \log_b(N / (\log N)^4) \rfloor$, $N_1 := \lceil N / (\log N)^3 \rceil$, and $N_2 := N - N_1$. Define the weighted signed representation count*
$$
r_8^{(b), \mathrm{sym}}(N) \;:=\; \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ 1 \le \nu_1, \dots, \nu_8 \le L_b \\ \varepsilon_1, \dots, \varepsilon_8 \in \{-1, +1\} \\ p_1 + p_2 + \sum_{j=1}^8 \varepsilon_j b^{\nu_j} = N}} (\log p_1)(\log p_2).
$$
*Then unconditionally (using the classical Vinogradov–Vaughan minor-arc estimate $\sigma = 4/5$ [PR20, Lemma 2, eq. (3.1); Dav00, Ch. 25], Pintz–Ruzsa 2020 major arcs, and our completely self-contained exact-$\mathbb{Q}$ bounds $B_{\mathrm{sym}, 3} < 1.06473924$ and $B_{\mathrm{sym}, 5} < 1.21241336$ at $P_1 = 2{,}000{,}000$), for every sufficiently large even integer $N$:*

| Base $b$ ($a$, $\mathrm{RHS} = 4(1 - a)^2$) | Regime ($C_1$ with $+10^{-4}$ absorption, $\delta_M$) | Certified $\mathrm{LHS}$ Upper Bound | Normalized Margin $M = \mathrm{RHS} - \mathrm{LHS}$ | Certified Lower Bound on $r_8^{(b), \mathrm{sym}}(N)$ |
|---:|---|---:|---:|---:|
| **$b = 3$** ($a = \frac{49}{100}$, $\mathrm{RHS} = 1.0404$) | Ours $C_1 + 10^{-4}$, $\delta_M = \frac{11}{25}$ | $\le 0.94816244$ | $\ge 0.09223756$ | $\ge \mathbf{23.6128}\, N L_3^8$ |
| **$b = 3$** | Ours $C_1 + 10^{-4}$, $\delta_M = 0$ | $\le 0.95283207$ | $\ge 0.08756793$ | $\ge \mathbf{22.4173}\, N L_3^8$ |
| **$b = 3$** | Johnston–Trudgian $6.7814 + 10^{-4}$, $\delta_M = \frac{11}{25}$ | $\le 0.95377746$ | $\ge 0.08662254$ | $\ge \mathbf{22.1753}\, N L_3^8$ |
| **$b = 3$** | Johnston–Trudgian $6.7814 + 10^{-4}$, $\delta_M = 0$ | $\le 0.95844709$ | $\ge 0.08195291$ | $\ge \mathbf{20.9799}\, N L_3^8$ |
| **$b = 5$** ($a = \frac{11}{20}$, $\mathrm{RHS} = 0.8100$) | Ours $C_1 + 10^{-4}$, $\delta_M = \frac{11}{25}$ | $\le 0.74281731$ | $\ge 0.06718269$ | $\ge \mathbf{17.1987}\, N L_5^8$ |
| **$b = 5$** | Ours $C_1 + 10^{-4}$, $\delta_M = 0$ | $\le 0.75282095$ | $\ge 0.05717905$ | $\ge \mathbf{14.6378}\, N L_5^8$ |
| **$b = 5$** | Johnston–Trudgian $6.7814 + 10^{-4}$, $\delta_M = \frac{11}{25}$ | $\le 0.75060884$ | $\ge 0.05939116$ | $\ge \mathbf{15.2041}\, N L_5^8$ |
| **$b = 5$** | Johnston–Trudgian $6.7814 + 10^{-4}$, $\delta_M = 0$ | $\le 0.76061248$ | $\ge 0.04938752$ | $\ge \mathbf{12.6432}\, N L_5^8$ |

*In particular, every sufficiently large even integer $N$ admits representations $N = p_1 + p_2 + \sum_{j=1}^8 \varepsilon_j 3^{\nu_j}$ and $N = p_1 + p_2 + \sum_{j=1}^8 \varepsilon_j 5^{\nu_j}$ with primes $p_1, p_2 \in (N/(\log N)^3, N - N/(\log N)^3]$, signs $\varepsilon_j \in \{-1, +1\}$, and $1 \le \nu_j \le \log_b(N / (\log N)^4)$ (so $p_1 + p_2 = N + O(N / (\log N)^4)$).*

*(Note: if opposite-sign terms cancel, e.g. $+b^\nu - b^\nu = 0$, $N$ is represented with strictly fewer than $8$ signed powers of $b$ within the same cutoff $b^{\nu_j} \le N / (\log N)^4$. The ordered $8$-term weighted representation count $r_8^{(b), \mathrm{sym}}(N)$ and the existence of an $8$-term representation within the stated cutoff are unaffected.)*

---

## 2. Imported Inputs and Exact Transfer to $(N_1, N_2]$

Let $S(\alpha) := \sum_{N_1 < p \le N_2} (\log p)\, e(p\alpha)$, where $N_1 = \lceil N / (\log N)^3 \rceil$ and $N_2 = N - N_1$. Exactly as established in Section 2, eq. `(2.1)` of frozen [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md), the $L^2$ transfer from Pintz–Ruzsa's prime sum $S_{\mathrm{PR}}(\alpha) = \sum_{N^{1-\kappa} < p \le N} (\log p)\, e(p\alpha)$ to $S(\alpha)$ incurs a uniform error $o(N)$ across all measurable sets $\mathfrak{A} \subseteq (0, 1]$ and all integers $h \in \mathbb{Z}$. We import the following three inputs — external literature inputs **(P1)** (published Pintz–Ruzsa [PR20] and arXiv preprint Li–Liu [LL26]), **(P2)** (published [PR20, Lemma 2, eq. (3.1)] and [Dav00, Ch. 25]), and **(P3b)** (Johnston–Trudgian [JT26], arXiv preprint / *Acta Arith.* to appear), together with our frozen upstream Mode R constant **(P3a)**:
- **(P1) Pintz–Ruzsa [PR20, Theorem 2, Corollary 1, and eq. (4.8)] and Li–Liu [LL26, Lemma 4.3]:** For any fixed sufficiently small $\varepsilon > 0$ and sufficiently large $N$, there exists $P \in [N^{11/25}, N^{4/9 - 1/450}]$ such that the major arcs $\mathfrak{M} = \mathfrak{M}_{\varepsilon, N} := \bigcup_{q \le P} \bigcup_{(r, q) = 1} \{\alpha \in (0, 1] : \|\alpha - r/q\| \le P/(q N)\}$ are disjoint, and for $R_{\mathfrak{M}}(h) := \int_{\mathfrak{M}} |S(\alpha)|^2 e(-h\alpha)\,d\alpha$ (real and even in $h$):
  1. $(\delta_M - o(1)) N \log N \le R_{\mathfrak{M}}(0) \le R(0) := \int_0^1 |S(\alpha)|^2 d\alpha = (1 + o(1)) N \log N$, where $\delta_M = \frac{11}{25}$ follows from the diagonal major-arc $L^2$ lower bound $R_{\mathfrak{M}}(0) \ge (1 - o(1)) N \log P$ for $P \ge N^{11/25}$ ([PR20, eq. (4.8)]; [LL26, Lemma 4.3]), or $\delta_M = 0$ if one uses only the trivial bound $R_{\mathfrak{M}}(0) \ge 0$;
  2. There exist $O_\varepsilon(1)$ integers $r_\ell = r_\ell(N)$ (whose odd squarefree parts $q_\ell := \operatorname{rad}_{\mathrm{odd}}(r_\ell)$ satisfy $q_\ell \to \infty$ as $N \to \infty$) and a fixed integer $c_\varepsilon \ge 1$ such that $|R_{\mathfrak{M}}(h) - N \mathfrak{S}(h)| \le \varepsilon N \mathfrak{S}(h)$ for all even $0 < |h| \le 8 b^{L_b}$ (noting $8 b^{L_b} \le 8 N / (\log N)^4 < \varepsilon N / 4$ for large $N$) with $r_\ell \nmid c_\varepsilon h$ for all $\ell$, and $|R_{\mathfrak{M}}(h)| \ll_\varepsilon N \mathfrak{S}(h)$ for all even $0 < |h| \le 8 b^{L_b}$, where $\mathfrak{S}(h) := 2 C_2 \prod_{p \mid h,\, p > 2} \frac{p - 1}{p - 2}$.
- **(P2) Classical Vinogradov–Vaughan minor-arc estimate ([PR20, Lemma 2, eq. (3.1)]; [Dav00, Ch. 25]):** On $\mathfrak{m} = \mathfrak{m}_{\varepsilon, N} := (0, 1] \setminus \mathfrak{M}_{\varepsilon, N}$, $|S(\alpha)| \ll N^{4/5}(\log N)^4$ uniformly.
- **(P3) Uniform Prime-Difference Upper Bound:** For all even $0 < |h| < N$, $R(h) := \int_0^1 |S(\alpha)|^2 e(-h\alpha)\,d\alpha \le \bigl(\frac{C_1}{2} + o(1)\bigr) N \mathfrak{S}(h)$ uniformly in $h$, with:
  - **(P3a)** our frozen `grid_scale = 5` upstream Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ (proved in frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md), Theorem 1, Mode R, via frozen [`certify_goldbach_233_384_exact_Q.py`](certify_goldbach_233_384_exact_Q.py), and supplied as an exact rational input to the Phase 17 certifier); or
  - **(P3b)** Johnston–Trudgian's uniform prime-difference constant $C_1 = 6.7814$ ([JT26, Proposition 2]).

---

## 3. Even-Degree Symmetric Reflection Inequality

Fix $b \in \{3, 5\}$ and set
$$
G_{\mathrm{sym}, b}(\alpha) \;:=\; \frac{1}{2}\sum_{\nu = 1}^{L_b}\bigl(e(b^\nu \alpha) + e(-b^\nu \alpha)\bigr) \;=\; \sum_{\nu = 1}^{L_b} \cos(2\pi b^\nu \alpha), \qquad
x_L^{(b)}(\alpha) \;:=\; \frac{G_{\mathrm{sym}, b}(\alpha)}{L_b} \;\in\; [-1, 1].
$$
For $j \in \{2, 4\}$ and $n \in \mathbb{Z}$, define the normalized signed representation count
$$
r_j^{(b), \mathrm{sym}}(n) \;:=\; \frac{1}{2^j} \sum_{\vec{\varepsilon} \in \{-1, +1\}^j} \sum_{\substack{N_1 < p \le N_2 \\ 1 \le \nu_1, \dots, \nu_j \le L_b \\ p + \sum_{i=1}^j \varepsilon_i b^{\nu_i} = n}} \log p \;=\; \int_0^1 S(\alpha)\, G_{\mathrm{sym}, b}(\alpha)^j\, e(-n\alpha)\, d\alpha \;\ge\; 0.
$$
Let $U_N := \{1 \le n < N : 2 \nmid n\}$. Since $N$ is even, $|U_N| = N / 2$, and the reflection $n \mapsto N - n$ maps $U_N$ bijectively onto itself.

**Lemma 3.1 (Strict Support Inside $U_N$ and Symmetric Even-Degree Reflection Inequality).**
1. *For $N$ sufficiently large, every $n \in \mathbb{Z}$ with $r_j^{(b), \mathrm{sym}}(n) > 0$ ($j \in \{2, 4\}$) lies strictly inside $U_N$, and*
   $$
   \sum_{n \in U_N} r_j^{(b), \mathrm{sym}}(n) \;=\; L_b^j \sum_{N_1 < p \le N_2} \log p \;=\; \bigl(1 + o(1)\bigr) N L_b^j \qquad (j \in \{2, 4\}).
   \tag{3.1}
   $$
2. *Fix a rational parameter $a \in (0, 1)$, put $F_4(X) := X^4 - a L_b^2 X^2$, $f_4(n) := r_4^{(b), \mathrm{sym}}(n) - a L_b^2\, r_2^{(b), \mathrm{sym}}(n)$, and $g_4(n) := \max\{f_4(n), 0\} \in [0, r_4^{(b), \mathrm{sym}}(n)]$. Defining*
   $$
   \mathcal{I}_4 \;:=\; \int_0^1 \bigl|S(\alpha)\, F_4\bigl(G_{\mathrm{sym}, b}(\alpha)\bigr)\bigr|^2 d\alpha,
   $$
   *we have*
   $$
   2^{-8}\, r_8^{(b), \mathrm{sym}}(N) \;\ge\; \sum_{n \in U_N} g_4(n)\, g_4(N - n) \;\ge\; 4(1 - a)^2 N L_b^8 - \mathcal{I}_4 + o(N L_b^8).
   \tag{3.2}
   $$

*Proof.*
(1) Because $b \in \{3, 5\}$ is odd, every $b^{\nu_i}$ is odd, so for even $j \in \{2, 4\}$ the sum $\sum_{i=1}^j \varepsilon_i b^{\nu_i}$ is **even**, while $p \in (N_1, N_2]$ is an odd prime (for $N$ large enough that $N_1 > 2$). Hence $n = p + \sum_{i=1}^j \varepsilon_i b^{\nu_i}$ is odd. Moreover, $\bigl|\sum_{i=1}^j \varepsilon_i b^{\nu_i}\bigr| \le 4 b^{L_b} \le 4 N / (\log N)^4 < N_1 = N - N_2$ for large $N$, so $1 \le n < N$, i.e. $n \in U_N$. Summing over $n \in U_N$ counts every tuple $(\vec{\varepsilon}, \vec{\nu}, p)$ exactly once, giving `(3.1)` by the Prime Number Theorem.

(2) Since $a > 0$ and $r_2^{(b), \mathrm{sym}}(n) \ge 0$, we have $f_4(n) \le r_4^{(b), \mathrm{sym}}(n)$, hence $0 \le g_4(n) \le r_4^{(b), \mathrm{sym}}(n)$ for all $n \in \mathbb{Z}$, and $f_4, g_4$ are supported inside $U_N$. Thus
$$
2^{-8}\, r_8^{(b), \mathrm{sym}}(N) \;=\; \sum_{n \in U_N} r_4^{(b), \mathrm{sym}}(n)\, r_4^{(b), \mathrm{sym}}(N - n) \;\ge\; \sum_{n \in U_N} g_4(n)\, g_4(N - n).
$$
By the algebraic identity $2 g_4(n) g_4(N - n) = \bigl(g_4(n) + g_4(N - n)\bigr)^2 - g_4(n)^2 - g_4(N - n)^2$, the bijection $n \mapsto N - n$ on $U_N$, Cauchy–Schwarz on $|U_N| = N/2$, $\sum_{n \in U_N} g_4(n) \ge \sum_{n \in U_N} f_4(n) = (1 - a + o(1)) N L_b^4$, and Parseval $\sum_{n \in U_N} g_4(n)^2 \le \sum_{n \in U_N} f_4(n)^2 = \mathcal{I}_4$, we obtain
$$
2 \sum_{n \in U_N} g_4(n)\, g_4(N - n)
\;\ge\; \frac{\bigl(2 \sum_{n \in U_N} g_4(n)\bigr)^2}{N / 2} - 2 \sum_{n \in U_N} g_4(n)^2
\;\ge\; 8(1 - a)^2 N L_b^8 - 2 \mathcal{I}_4 + o(N L_b^8).
$$
Dividing by $2$ proves `(3.2)`. $\square$

---

## 4. Major-Arc, Minor-Arc, Odd-Base Singular-Series, and 1D De Bruijn Analysis

### 4.1 Zero $h = 0$ Major-Arc Loss, Exact $b \mid h$ Factorization, and Gram Matrix $A_{\mathrm{sym}, b}$

For any odd squarefree integer $d \ge 1$ with $\gcd(d, 2 b) = 1$, define $\varphi_2(d) := \prod_{p \mid d}(p - 2)$ (with $\varphi_2(1) := 1$) and let $\operatorname{ord}_d(b)$ be the multiplicative order of $b$ modulo $d$ (with $\operatorname{ord}_1(b) := 1$). For $k \in \{2, 4, 6, 8\}$ and $h \in \mathbb{Z}$, set
$$
r_k^{(b), \mathrm{signed}}(h) \;:=\; \frac{1}{2^k} \#\bigl\{(\vec{\varepsilon}, \vec{\nu}) \in \{-1, +1\}^k \times \{1, \dots, L_b\}^k : \sum_{i=1}^k \varepsilon_i b^{\nu_i} = h\bigr\},
$$
so that $G_{\mathrm{sym}, b}(\alpha)^k = \sum_{h \in \mathbb{Z}} r_k^{(b), \mathrm{signed}}(h)\, e(h\alpha)$. Because $k$ is even and $\nu_i \ge 1$, every $h$ with $r_k^{(b), \mathrm{signed}}(h) > 0$ satisfies $2 b \mid h$ and $|h| \le k\, b^{L_b}$.

**Lemma 4.1 (Zero Major-Arc Diagonal Loss, Exact $b \mid h$ Factorization, $-1 \in \langle b \rangle \bmod q$, and Singular-Series Limits).**
*Fix an odd prime $b \in \{3, 5\}$.*
1. *(Zero $h = 0$ major-arc loss):* $r_2^{(b), \mathrm{signed}}(0) = \frac{1}{2} L_b$, and for $k \in \{4, 6, 8\}$, $r_k^{(b), \mathrm{signed}}(0) \ll_b L_b^{k / 2}$. Consequently, in $\mathcal{I}_{4, \mathfrak{M}} := \int_{\mathfrak{M}} |S(\alpha) F_4(G_{\mathrm{sym}, b}(\alpha))|^2 d\alpha$, all $h = 0$ terms ($k \in \{4, 6, 8\}$) contribute $O(L_b^{8 - k} L_b^{k/2} R_{\mathfrak{M}}(0)) \ll N L_b^7 = o(N L_b^8)$.
2. *(Exact $b \mid h$ factorization & $-1 \in \langle b \rangle \bmod q$ criterion):* For every nonzero integer $h$ with $2 b \mid h$,
   $$
   \mathfrak{S}(h) \;=\; 2 C_2\,\frac{b - 1}{b - 2} \sum_{\substack{d \mid h \text{ sqf} \\ \gcd(d, 2 b) = 1}} \frac{1}{\varphi_2(d)}
   \;=\; \frac{2 b}{b - 1} \sum_{\substack{q \ge 1 \text{ sqf} \\ \gcd(q, 2 b) = 1}} \frac{c_q(h)}{\varphi(q)^2},
   \tag{4.1}
   $$
   where for any **squarefree** $q \ge 1$ the Ramanujan sum $c_q(h) := \sum_{(r, q) = 1} e(r h / q)$ obeys $c_q(h) = \mu(q / \gcd(q, h))\,\varphi(\gcd(q, h))$. For any odd squarefree $q = p_1 \cdots p_r > 1$ with $b \nmid q$,
   $$
   -1 \in \langle b \rangle \bmod q \quad\Longleftrightarrow\quad \text{all } v_2\bigl(\operatorname{ord}_{p_i}(b)\bigr) \text{ are equal and } \ge 1.
   \tag{4.2}
   $$
   Define $w_{\mathrm{sym}, b}(q) := 1$ if $q = 1$ or $-1 \in \langle b \rangle \bmod q$, and $w_{\mathrm{sym}, b}(q) := \frac{1}{2}$ otherwise, and put
   $$
   R_{\mathrm{sym}}^{(b)} \;:=\; \sum_{\substack{q \ge 1 \text{ sqf} \\ \gcd(q, 2 b) = 1}} \frac{w_{\mathrm{sym}, b}(q)}{\varphi_2(q)\,\operatorname{ord}_q(b)}.
   $$
   Then $\lim_{L_b \to \infty} \frac{1}{L_b^2} \sum_{h \neq 0} r_2^{(b), \mathrm{signed}}(h)\, \mathfrak{S}(h) = 2 C_2 \frac{b - 1}{b - 2} R_{\mathrm{sym}}^{(b)}$.
3. *(Uniform singular-series tail and exceptional divisors):* For every $k \in \{2, 4, 6, 8\}$ and every fixed $D_0 \ge 1$,
   $$
   \frac{1}{L_b^k} \sum_{h \neq 0} r_k^{(b), \mathrm{signed}}(h) \sum_{\substack{d > D_0 \text{ sqf},\; \gcd(d, 2 b) = 1 \\ d \mid h}} \frac{1}{\varphi_2(d)}
   \;\le\; \sum_{\substack{d > D_0 \text{ sqf} \\ \gcd(d, 2 b) = 1}} \frac{1}{\varphi_2(d)\,\operatorname{ord}_d(b)} + O_b\!\left(\frac{\log L_b}{L_b}\right).
   \tag{4.3}
   $$
   Moreover, for any fixed $c_\varepsilon \ge 1$ and any sequence of odd squarefree integers $q_\ell = q_\ell(N) \to \infty$, we have $\sum_{h \neq 0,\, q_\ell \mid c_\varepsilon h} r_k^{(b), \mathrm{signed}}(h)\, \mathfrak{S}(h) = o(L_b^k)$.
4. *(Major-arc Gram moments $A_{\mathrm{sym}, b}^{(k)}(q)$):* For every squarefree $q \ge 1$ with $\gcd(q, 2 b) = 1$, let $H_q^{\mathrm{sym}, b}$ be the multiset $\{+b^t \bmod q,\, -b^t \bmod q : 1 \le t \le \operatorname{ord}_q(b)\}$ (size $2\operatorname{ord}_q(b)$) and let $z_q^{\mathrm{sym}, b}(r) := \frac{1}{2\operatorname{ord}_q(b)} \sum_{x \in H_q^{\mathrm{sym}, b}} e(r x / q) \in [-1, 1]$. For $k \in \{2, 4, 6, 8\}$, put
   $$
   A_{\mathrm{sym}, b}^{(k)}(q) \;:=\; \frac{1}{\varphi(q)^2} \sum_{(r, q) = 1} \bigl(z_q^{\mathrm{sym}, b}(r)\bigr)^k \;=\; \frac{1}{\varphi(q)^2 (2\operatorname{ord}_q(b))^k} \sum_{s \bmod q} n_k^{\mathrm{sym}, b}(s)\, c_q(s) \;\in\; \mathbb{Q}_{\ge 0},
   \tag{4.4}
   $$
   where $n_k^{\mathrm{sym}, b}(s)$ is the $k$-fold cyclic convolution of $H_q^{\mathrm{sym}, b}$ on $\mathbb{Z}/q\mathbb{Z}$. Then $A_{\mathrm{sym}, b}^{(k)}(1) = 1$, $0 \le A_{\mathrm{sym}, b}^{(k)}(q) \le A_{\mathrm{sym}, b}^{(2)}(q)$, every series $\sum_{q \ge 1 \text{ sqf},\, \gcd(q, 2b) = 1} A_{\mathrm{sym}, b}^{(k)}(q)$ converges absolutely, and for every $k \in \{2, 4, 6, 8\}$,
   $$
   \lim_{L_b \to \infty} \frac{1}{L_b^k} \sum_{h \neq 0} r_k^{(b), \mathrm{signed}}(h)\, \mathfrak{S}(h) \;=\; \frac{2 b}{b - 1}\!\left(1 + \sum_{\substack{q \ge 3 \text{ sqf} \\ \gcd(q, 2 b) = 1}} A_{\mathrm{sym}, b}^{(k)}(q)\right),
   \tag{4.5}
   $$
   with the exact total-$A^{(2)}$ identity
   $$
   1 + \sum_{\substack{q \ge 3 \text{ sqf} \\ \gcd(q, 2 b) = 1}} A_{\mathrm{sym}, b}^{(2)}(q) \;=\; \frac{(b - 1)^2}{b(b - 2)}\, C_2\, R_{\mathrm{sym}}^{(b)}.
   \tag{4.6}
   $$

*Proof.*
(1) For $k = 2$, $\varepsilon_1 b^{\nu_1} + \varepsilon_2 b^{\nu_2} = 0 \iff \nu_1 = \nu_2$ and $\varepsilon_1 = -\varepsilon_2$ ($2 L_b$ tuples), giving $r_2^{(b), \mathrm{signed}}(0) = \frac{1}{2} L_b$. For even $k \in \{4, 6, 8\}$, partition any zero-sum tuple into minimal zero-sum blocks of size $s \ge 2$: sorting the exponents in a minimal zero-sum block, a gap from $u$ to $v$ with $b^{v - u} > s$ would force the lower partial sum $\sum_{\nu_i \le u} \varepsilon_i b^{\nu_i}$ to be a multiple of $b^v$ of absolute value $\le s\, b^u < b^v$, hence $0$, contradicting minimality. Each minimal block therefore has $O_{b, s}(1)$ relative patterns and $O(L_b)$ translations, giving $r_k^{(b), \mathrm{signed}}(0) \ll_b L_b^{k / 2}$. Since $R_{\mathfrak{M}}(0) \le R(0) \ll N \log N \ll N L_b$, each $k \in \{4, 6, 8\}$ yields $L_b^{8 - k} r_k^{(b), \mathrm{signed}}(0) R_{\mathfrak{M}}(0) \ll N L_b^{9 - k/2} \le N L_b^7 = o(N L_b^8)$.

(2) Since $b$ is an odd prime and $2 b \mid h$, the $p = b$ factor of $\prod_{p \mid h,\, p > 2} \frac{p - 1}{p - 2}$ is always $\frac{b - 1}{b - 2}$, and the $p = b$ factor of $2 \sum_{q \ge 1,\, 2 \nmid q} \frac{\mu^2(q)}{\varphi(q)^2} c_q(h)$ is always $1 + \frac{b - 1}{(b - 1)^2} = \frac{b}{b - 1}$, proving `(4.1)`. The CRT proof of `(4.2)` is identical to Lemma 4.1(2) of frozen [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md) with $2$ replaced by $b$: for each odd prime $p_i \mid q$ ($p_i \neq b$), $b^d \equiv -1 \pmod{p_i} \iff 2 \mid e_i := \operatorname{ord}_{p_i}(b)$ and $d \equiv e_i / 2 \pmod{e_i}$, and generalized CRT gives a simultaneous solution iff all $v_2(e_i)$ are equal and $\ge 1$. Splitting $k = 2$, $h \neq 0$ into opposite-sign pairs ($\varepsilon_1 = -\varepsilon_2$, weight $\frac{1}{2}$, density $1/\operatorname{ord}_q(b)$) and same-sign pairs ($\varepsilon_1 = \varepsilon_2$, weight $\frac{1}{2}$, density $1/\operatorname{ord}_q(b)$ if $q = 1$ or $-1 \in \langle b \rangle \bmod q$, and $0$ otherwise) and applying `(4.3)` yields $2 C_2 \frac{b - 1}{b - 2} R_{\mathrm{sym}}^{(b)}$.

(3) Identical to Lemma 4.1(3) of frozen [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md) with $2$ replaced by $b$ (and $\gcd(d, 2 b) = 1$): fixing all but one exponent and sign gives $\mathcal{P}_m := \prod_{1 \le \nu \le L_b,\, m \neq b^\nu} |m - b^\nu|$ with $\log \mathcal{P}_m = O_b(L_b^2)$, yielding `(4.3)`. For an exceptional divisor $q_\ell \mid c_\varepsilon h$ with $q_\ell = q_\ell(N) \to \infty$ odd squarefree, put $q_\ell'' := q_\ell / \gcd(q_\ell, b c_\varepsilon)$. Then $q_\ell'' \mid h$, $\gcd(q_\ell'', 2 b) = 1$, and $q_\ell'' \ge q_\ell / (b c_\varepsilon) \to \infty$, so $\operatorname{ord}_{q_\ell''}(b) > \log_b q_\ell'' \to \infty$; splitting the sum over $d \mid h$ ($\gcd(d, 2b) = 1$) at $d \le D_0$ and $d > D_0$ and letting $N \to \infty$ then $D_0 \to \infty$ gives $\sum_{h \neq 0,\, q_\ell \mid c_\varepsilon h} r_k^{(b), \mathrm{signed}}(h)\mathfrak{S}(h) = o(L_b^k)$.

(4) For $y \ge 7$, set $P_y := \prod_{2 < p \le y,\, p \neq b} p$ and $C_{2, b}(y) := \prod_{2 < p \le y,\, p \neq b} (1 - (p - 1)^{-2})$. Multiplying out the finite Euler product gives the exact identity
$$
\sum_{q \mid P_y} \frac{c_q(h)}{\varphi(q)^2} \;=\; C_{2, b}(y) \sum_{\substack{d \mid P_y \\ d \mid h}} \frac{1}{\varphi_2(d)}
$$
for every $h \neq 0$ with $2 b \mid h$. Since $C_{2, b}(y) \to C_2 \cdot \frac{(b - 1)^2}{b(b - 2)}$ as $y \to \infty$ (dividing $C_2$ by $1 - \frac{1}{(b - 1)^2} = \frac{b(b - 2)}{(b - 1)^2}$), averaging both sides against $r_k^{(b), \mathrm{signed}}(h) / L_b^k$, applying `(4.3)` for $d > y$, using $0 \le A_{\mathrm{sym}, b}^{(k)}(q) \le A_{\mathrm{sym}, b}^{(2)}(q)$ (since $k$ is even and $|z_q^{\mathrm{sym}, b}(r)| \le 1$), letting $L_b \to \infty$ then $y \to \infty$, and multiplying by $\frac{2 b}{b - 1}$ proves `(4.5)`. Setting $k = 2$ and equating `(4.5)` with $2 C_2 \frac{b - 1}{b - 2} R_{\mathrm{sym}}^{(b)}$ proves `(4.6)`. $\square$

---

### 4.2 Self-Contained Exact-$\mathbb{Q}$ Bound on $B_{\mathrm{sym}, b}$ at $Q_0 = P_1 = 2{,}000{,}000$

**Lemma 4.2 (Self-Contained Exact-$\mathbb{Q}$ Upper Bounds on $R_{\mathrm{sym}}^{(b)}$ and $B_{\mathrm{sym}, b}$ for $b \in \{3, 5\}$).**
*For $b \in \{3, 5\}$, let $B_{\mathrm{sym}, b}$ denote the exact rational output `B_sym_frac` of `certify_self_contained_B_sym_base_b` at $Q_0 = P_1 = 2{,}000{,}000$ in [`certify_signed_linnik_bases_3_5_k8_exact_Q.py`](certify_signed_linnik_bases_3_5_k8_exact_Q.py). Then unconditionally, with zero external $R_0(b)$ citations,*
$$
1 + \sum_{\substack{q \ge 3 \text{ sqf} \\ \gcd(q, 2 b) = 1}} A_{\mathrm{sym}, b}^{(2)}(q)
\;=\; \frac{(b - 1)^2}{b(b - 2)}\, C_2\, R_{\mathrm{sym}}^{(b)}
\;\le\; B_{\mathrm{sym}, b},
$$
*with certified numerical enclosures $B_{\mathrm{sym}, 3} \le 1.06473924$ and $B_{\mathrm{sym}, 5} \le 1.21241336$.*

*Proof.* Split $R_{\mathrm{sym}}^{(b)} = R_{\mathrm{sym}, \le P_1}^{(b)} + T_{\mathrm{sym}, b}(P_1)$ at $Q_0 = P_1 = 2{,}000{,}000$:
1. **Exact finite sum ($q \le P_1$):** Step 1 of [`certify_signed_linnik_bases_3_5_k8_exact_Q.py`](certify_signed_linnik_bases_3_5_k8_exact_Q.py) verifies exact minimal $\operatorname{ord}_p(b)$ for all $148{,}931 = \pi(2{,}000{,}000) - 2$ odd primes $p \le P_1$ with $p \neq b$, tracks $\operatorname{ord}_q(b)$, $\varphi_2(q)$, and the exact criterion `(4.2)` across all odd squarefree $q \le P_1$ with $b \nmid q$, and accumulates an outward-up exact-$\mathbb{Q}$ upper enclosure `sum_rsym_S / S` on $R_{\mathrm{sym}, \le P_1}^{(b)}$ ($\le 1.18717393$ for $b = 3$, $\le 1.68005722$ for $b = 5$).
2. **Self-contained 4-piece tail bound ($q > P_1$):** Since $w_{\mathrm{sym}, b}(q) \le 1$, $T_{\mathrm{sym}, b}(P_1) \le T_{0, b}(P_1) := \sum_{q > P_1 \text{ sqf},\, \gcd(q, 2b) = 1} \frac{1}{\varphi_2(q)\operatorname{ord}_q(b)}$. We give the complete self-contained derivation at $Q_0 = P_1 = 2{,}000{,}000$, $P_{\mathrm{tiny}} = 100$, $P_{\mathrm{mid}} = 1{,}000$, and $b \in \{3, 5\}$:
   - *Cumulative cofactor weight $M_{1, b}(m)$ and Euler-product majorant:* Define
     $$
     M_{1, b}(m) \;:=\; \sum_{\substack{d \ge 1 \text{ sqf},\; \gcd(d, 2 b) = 1 \\ \operatorname{ord}_d(b) \le m}} \frac{1}{\varphi_2(d)},
     \qquad
     B_{\mathrm{all}} \;:=\; \prod_{\substack{p \le P_1 \\ p \nmid 2 b}} \frac{p - 1}{p - 2},
     \qquad
     \mathcal{P}_m \;:=\; \bigl\{p > P_1 \text{ prime} : p \nmid 2 b,\; \operatorname{ord}_p(b) \le m\bigr\}.
     $$
     Expanding the Euler product yields $M_{1, b}(m) \le \bigl(\prod_{p \le P_1,\, p \nmid 2b,\, \operatorname{ord}_p(b) \le m} \frac{p - 1}{p - 2}\bigr) \prod_{p \in \mathcal{P}_m} \frac{p - 1}{p - 2}$. Every $p \in \mathcal{P}_m$ divides $\prod_{j=1}^m (b^j - 1) < b^{m(m+1)/2}$, so $\sum_{p \in \mathcal{P}_m} \log p < \frac{m(m+1)}{2}\log b$.
     - *Exponential bound ($1 \le m \le 2{,}500$):* $|\mathcal{P}_m| \le \frac{m(m+1)\log b}{2\log P_1}$ and $\frac{p - 1}{p - 2} \le \exp(\frac{1}{P_1 - 2})$, giving $\prod_{p \in \mathcal{P}_m} \frac{p - 1}{p - 2} \le \exp\bigl(\frac{m(m+1)\log b}{2(P_1 - 2)\log P_1}\bigr)$ (with exponent $< 0.174 < 20$, strictly inside `exp_small_hi_S`'s domain $[0, 20]$).
     - *Chebyshev–Mertens bound with $Y_b(m) := 2 P_1 + 2 m^2$:* Since $Y_b(m) \ge 4 \cdot 10^6$, Rosser–Schoenfeld [RS62, Theorems 9–10] give $\vartheta(Y_b(m)) > (1 - 1/\log(4\cdot 10^6)) Y_b(m) > 0.93421\, Y_b(m)$ and $\vartheta(P_1) < 1.01624\, P_1$, whence for all $m \ge 1$ and $b \in \{3, 5\}$,
       $$
       \vartheta\bigl(Y_b(m)\bigr) - \vartheta(P_1) \;>\; 0.85218\, P_1 + 1.86842\, m^2 \;>\; 0.80472\,(m^2 + m) \;>\; \frac{m(m + 1)}{2}\log b.
       $$
       By greedy rearrangement and [RS62, Theorem 8, eqs. (3.28)–(3.29)] with $\delta_x := \frac{1}{2(\log x)^2}$, $\prod_{p \in \mathcal{P}_m} \frac{p - 1}{p - 2} \le \prod_{P_1 < p \le Y_b(m)} \frac{p - 1}{p - 2} \le \frac{\log Y_b(m)}{\log P_1}\frac{1 + \delta_{Y_b(m)}}{1 - \delta_{P_1}}\exp(\frac{1}{P_1 - 2}) < 1.01 \frac{\log Y_b(m)}{\log P_1}$ (since $\frac{1 + \delta_{Y_b(m)}}{1 - \delta_{P_1}}\exp(\frac{1}{P_1 - 2}) < 1.0046 < 1.01$). For $m > P_1$, $2 P_1 + 2 m^2 < 2.000001\, m^2$ gives $1.01 \frac{\log Y_b(m)}{\log P_1} < \frac{2.121}{\log P_1}\log m$, establishing $M_{1, b}(m) \le C_M \log m$ for all $m > P_1$ with $C_M := \frac{2121}{1000\log P_1} B_{\mathrm{all}}$.
   - *Large-prime weight $g_{\mathrm{Ferm}, b}(m)$ for $q > P_1$:* Every odd prime $q > P_1$ with $\operatorname{ord}_q(b) = m$ satisfies $q \equiv 1 \pmod{s_j(m)}$ and divides an algebraic factor $< b^{E_j(m)}$ of $b^m - 1$ in its divisibility branch:
     - $2 \mid m$ ($j = 0$): $s_0(m) := m$, $E_0(m) := \frac{m + 2}{2}$ (via $q \mid b^{m/2} + 1 < b^{(m+2)/2}$);
     - $2 \nmid m,\, 3 \mid m$ ($j = 1$): $s_1(m) := 2 m$, $E_1(m) := \frac{2 m + 3}{3}$ (via $q \mid b^{2m/3} + b^{m/3} + 1 < b^{(2m+3)/3}$);
     - $\gcd(m, 6) = 1$ ($j = 2$): $s_2(m) := 2 m$, $E_2(m) := m$ (via $q \mid b^m - 1 < b^m$).

     Hence at most $N_b(m) := \lfloor E_j(m)\log b / \log P_1 \rfloor$ primes $q > P_1$ have $\operatorname{ord}_q(b) = m$. If $N_b(m) = 0$ then $g_{\mathrm{Ferm}, b}(m) := \sum_{q > P_1 \text{ prime},\, \operatorname{ord}_q(b) = m} \frac{1}{q - 2} = 0$; if $N_b(m) \ge 1$, setting $a_0(m) := \max(P_1 - 1, s_j(m) - 1)$ gives $q_i - 2 \ge a_0(m) + (i - 1) s_j(m)$ and therefore
     $$
     g_{\mathrm{Ferm}, b}(m) \;\le\; \min\!\left(\frac{N_b(m)}{a_0(m)},\; \frac{1}{a_0(m)} + \frac{1}{s_j(m)}\log\!\left(1 + \frac{(N_b(m) - 1) s_j(m)}{a_0(m)}\right)\right).
     $$
     For all $m > P_1 = 2 \cdot 10^6$ and $b \in \{3, 5\}$, $\frac{\log b}{\log P_1} < 0.1110$, so $1 + \frac{(N_b(m) - 1) s_j(m)}{a_0(m)} < 0.112 m < m$, yielding $g_{\mathrm{Ferm}, b}(m) < \frac{1}{m - 1} + \frac{\log m}{m} < 1.069 \frac{\log m}{m} < \frac{8}{7}\frac{\log m}{m}$ in all three branches.
   - *Order-split summation by parts and closed-form $m > P_1$ tail integrals:* For any set of primes $\mathcal{Q}_0 \subseteq \{p \text{ prime} : p \nmid 2 b\}$ with weight $w(m) \ge \sum_{p \in \mathcal{Q}_0,\, \operatorname{ord}_p(b) = m} \frac{1}{p - 2}$ satisfying $w(m) = O(\frac{\log m}{m})$ (so $F(m) := \sum_{1 \le j < m} w(j) = O((\log m)^2)$ — specifically $F(m) = O(1)$ in finite-support Piece 3 and $F(m) = O((\log m)^2)$ in Piece 4), and any set $\mathcal{D}$ of squarefree cofactors coprime to $2 b$ with cumulative weight $\widetilde{M}_{\mathcal{D}}(m) := \sum_{d \in \mathcal{D},\, \operatorname{ord}_d(b) \le m} \frac{1}{\varphi_2(d)} \le M_{\mathcal{D}}(m)$ ($M_{\mathcal{D}}(m) \le C_M \log m$ for $m > P_1$), splitting pairs $(p, d)$ by $\operatorname{ord}_d(b) \le \operatorname{ord}_p(b)$ versus $\operatorname{ord}_d(b) > \operatorname{ord}_p(b)$ (using $\operatorname{lcm}(u, v) \ge \max(u, v)$) and summing by parts on the second sum with $a_m := F(m) / m$ (noting $a_m - a_{m+1} \le \frac{F(m)}{m(m+1)}$ since $F$ is nondecreasing, and $a_N \widetilde{M}_{\mathcal{D}}(N) \ll (\log N)^3 / N \to 0$) yields
     $$
     \sum_{p \in \mathcal{Q}_0} \sum_{d \in \mathcal{D}} \frac{1}{(p - 2)\varphi_2(d)\operatorname{lcm}(\operatorname{ord}_p(b), \operatorname{ord}_d(b))}
     \;\le\; \sum_{m = 1}^{\infty} \frac{M_{\mathcal{D}}(m)\, w(m)}{m} \;+\; \sum_{m = 1}^{\infty} \frac{M_{\mathcal{D}}(m)\, F(m)}{m(m + 1)}.
     \tag{4.7a}
     $$
     For $m > P_1$:
     - When $w(m) = 0$ for all $m > P_1$ ($F(m) \equiv F(P_1 + 1)$), integral comparison gives $\sum_{m > P_1} \frac{C_M \log m}{m(m+1)} \le C_M \int_{P_1}^\infty \frac{\log x}{x^2}\,dx = C_M \frac{\log P_1 + 1}{P_1} =: C_M I_1$ (`tail_const_S`).
     - When $w(m) \le \frac{8}{7}\frac{\log m}{m}$ for $m > P_1$ (Piece 4), we have $F(m) \le F(P_1 + 1) + \frac{8\log P_1}{7 P_1} + \frac{4}{7}((\log m)^2 - (\log P_1)^2)$ for all $m > P_1$, whence exact integration by parts ($\int_{P_1}^\infty \frac{(\log x)^k}{x^2}\,dx = \frac{k!}{P_1}\sum_{j=0}^k \frac{(\log P_1)^j}{j!}$, with $\frac{G(m)}{m(m+1)} \le \int_m^{m+1} \frac{G(x)}{x^2}\,dx$ for increasing $G(x) = \log x((\log x)^2 - (\log P_1)^2)$) yields the three exact tail charges computed in lines 618–622 of the certifier:
       $$
       \begin{aligned}
       \sum_{m > P_1} \frac{M_{1, b}(m)\, w(m)}{m} &\;\le\; \frac{8}{7} C_M \left(\frac{(\log P_1)^2}{P_1^2} + \frac{(\log P_1)^2 + 2\log P_1 + 2}{P_1}\right), \\
       \sum_{m > P_1} \frac{M_{1, b}(m)\, F(m)}{m(m + 1)} &\;\le\; \left(F(P_1 + 1) + \frac{8\log P_1}{7 P_1}\right) C_M I_1 \;+\; \frac{4}{7} C_M\,\frac{2(\log P_1)^2 + 6\log P_1 + 6}{P_1}.
       \end{aligned}
       $$
   - *4-piece partition of $q > Q_0 = P_1$:* Every squarefree $q > Q_0$ with $\gcd(q, 2 b) = 1$ falls into one of four disjoint classes by its largest prime factor $p_1 = P^+(q)$:
     - **Piece 1** ($p_1 \le P_{\mathrm{tiny}} = 100$): Rankin's trick with $\theta \in \{\frac{2}{8}, \frac{3}{8}, \frac{4}{8}, \frac{5}{8}, \frac{6}{8}\}$ and $\operatorname{ord}_q(b) > \log_b Q_0$;
     - **Piece 2** ($p_1 \in (P_{\mathrm{tiny}}, P_{\mathrm{mid}}]$, $P_{\mathrm{mid}} = 1{,}000$): split into **Piece 2a** ($q = p_1 d$ with $P^+(d) \le P_{\mathrm{tiny}}$, Rankin's trick with $\operatorname{ord}_q(b) \ge \max(\operatorname{ord}_{p_1}(b), \log_b Q_0)$) and **Piece 2b** ($q = p_1 p_2 d_2$ with $P_{\mathrm{tiny}} < p_2 < p_1 \le P_{\mathrm{mid}}$, where $P_{\mathrm{mid}}^2 = 10^6 < 2 \cdot 10^6 = Q_0 \implies d_2 \ge 2$, using $M_{\mathcal{D}}(m) = M_{1, b}(m) - 1$ for $m \ge m_{\min} := \min(\{\operatorname{ord}_p(b) : p \le P_1, p \nmid 2b\} \cup \{\lfloor \log_b Q_0 \rfloor + 1\})$ and $0$ for $m < m_{\min}$, applied directly to $L = \operatorname{lcm}(\operatorname{ord}_{p_1}(b), \operatorname{ord}_{p_2}(b))$);
     - **Piece 3** ($p_1 \in (P_{\mathrm{mid}}, P_1]$): since $p_1 \le P_1 = Q_0$, the cofactor $d = q / p_1$ satisfies $d \ge 2$, handled by `(4.7a)` with $w(m) = \sum_{P_{\mathrm{mid}} < p \le P_1,\, \operatorname{ord}_p(b) = m} \frac{1}{p - 2}$ (supported on $m \le P_1$) and $M_{\mathcal{D}}(m) = (M_{1, b}(m) - 1)\mathbf{1}_{m \ge m_{\min}}$;
     - **Piece 4** ($p_1 > P_1$): handled by `(4.7a)` with $w(m) = g_{\mathrm{Ferm}, b}(m)$ and $M_{\mathcal{D}}(m) = M_{1, b}(m)$ together with the three $m > P_1$ tail charges above.

     Summing Pieces 1, 2a, 2b, 3, and 4 with outward-up exact-$\mathbb{Q}$ rounding certifies `tail_S / S` ($\le 0.02245487$ for $b = 3$, $\le 0.04169077$ for $b = 5$).
3. Multiplying `rsym_ub_S / S` by the outward-up exact-$\mathbb{Q}$ upper bound `c2_hi_S_HI / S_HI` ($\le 0.6601648613$, truncated Euler product of $C_2$ over odd primes $p \le 20{,}000$) and the exact rational factor $\frac{(b - 1)^2}{b(b - 2)}$ ($\frac{4}{3}$ for $b = 3$, $\frac{16}{15}$ for $b = 5$) yields `B_sym_frac`. $\square$

---

### 4.3 Odd-Base Reflection Symmetry and Single 1D De Bruijn Collatz–Wielandt Certificate

**Lemma 4.3 (Odd-Base Symmetry and Exponential Measure Decay of $\{|x_L^{(b)}(\alpha)| > h_b\}$).**
*For $b = 3$ set $(m, t, h_3) := (6, \frac{17}{10}, \frac{813}{1000})$ ($N_{\mathrm{st}} = 3^6 = 729$ states), and for $b = 5$ set $(m, t, h_5) := (4, \frac{16}{5}, \frac{863}{1000})$ ($N_{\mathrm{st}} = 5^4 = 625$ states). Put $\gamma := \frac{601}{1000} > \frac{3}{5}$ and $\mathcal{E}_b := \{\alpha \in (0, 1] : |x_L^{(b)}(\alpha)| > h_b\}$. Then unconditionally,*
$$
\operatorname{meas}(\mathcal{E}_b) \;=\; 2 \operatorname{meas}\bigl\{\alpha \in (0, 1] : x_L^{(b)}(\alpha) > h_b\bigr\} \;\ll_b\; b^{-\gamma L_b} \;\ll_b\; N^{-601/1000} (\log N)^3.
\tag{4.7}
$$

*Proof.*
1. **Exact odd-base reflection symmetry:** Since $b \in \{3, 5\}$ is odd, $b^\nu$ is odd for every $\nu \ge 1$, so $\cos(2\pi b^\nu (\alpha + \frac{1}{2})) = \cos(2\pi b^\nu \alpha + \pi b^\nu) = -\cos(2\pi b^\nu \alpha)$ identically for all $\alpha \in \mathbb{R}$. Hence $x_L^{(b)}(\alpha + \frac{1}{2}) = -x_L^{(b)}(\alpha)$ identically on $\mathbb{R}/\mathbb{Z}$, and the measure-preserving half-period shift $\alpha \mapsto \alpha + \frac{1}{2} \pmod 1$ bijectively maps $\{\alpha : x_L^{(b)}(\alpha) < -h_b\}$ onto $\{\alpha : x_L^{(b)}(\alpha) > h_b\}$. Since $h_b > 0$, these two sets are disjoint, proving the first equality in `(4.7)`.
2. **1D De Bruijn Collatz–Wielandt transfer-matrix bound:** Partition $[0, 1)$ into the $N_{\mathrm{st}} = b^m$ intervals $I(s) := [s / N_{\mathrm{st}}, (s + 1) / N_{\mathrm{st}})$ ($0 \le s < N_{\mathrm{st}}$). By measure-preservation of $\alpha \mapsto b \alpha \pmod 1$ and Markov's inequality with $t > 0$,
   $$
   \operatorname{meas}\bigl\{\alpha \in [0, 1) : x_L^{(b)}(\alpha) > h_b\bigr\}
   \;\le\; e^{-t h_b L_b} \int_0^1 \exp\!\left(t \sum_{\nu = 0}^{L_b - 1} \cos(2\pi b^\nu \alpha)\right) d\alpha.
   $$
   For each $s \in \{0, \dots, N_{\mathrm{st}} - 1\}$, let $c_{\max}(s) := \max_{\alpha \in \overline{I(s)}} \cos(2\pi \alpha)$ and $w(s) := \frac{1}{b} e^{t\, c_{\max}(s)}$. Writing $\mathrm{idx}(s) := (b s) \bmod N_{\mathrm{st}}$ (a multiple of $b$), the map $\alpha \mapsto b \alpha \pmod 1$ splits $I(s)$ into $b$ equal subintervals mapped linearly onto $I(\mathrm{idx}(s) + d)$ ($0 \le d < b$). Consequently, defining the nonnegative $N_{\mathrm{st}} \times N_{\mathrm{st}}$ matrix $W$ by $W_{s, \mathrm{idx}(s) + d} := w(s)$ ($0 \le d < b$) and $0$ otherwise, induction on $k$ shows that the conditional averages $M_k(s) := \frac{1}{|I(s)|} \int_{I(s)} \exp\bigl(t \sum_{\nu = 0}^{k - 1} \cos(2\pi b^\nu \alpha)\bigr) d\alpha$ obey $M_0 = \mathbf{1}$ and $M_k \le W M_{k - 1}$. Therefore, for any strictly positive integer vector $v \in \mathbb{Z}_{>0}^{N_{\mathrm{st}}}$ and any $\Lambda_{\mathrm{hi}} \ge \max_s \frac{(W v)_s}{v_s}$, we have $M_{L_b}(s) \le \frac{\max_u v_u}{\min_u v_u} \Lambda_{\mathrm{hi}}^{L_b}$, and averaging over $s$ yields
   $$
   \operatorname{meas}\bigl\{\alpha \in [0, 1) : x_L^{(b)}(\alpha) > h_b\bigr\} \;\le\; \frac{\max_u v_u}{\min_u v_u}\,\bigl(\Lambda_{\mathrm{hi}}\, e^{-t h_b}\bigr)^{L_b}.
   $$
   Step 2 of [`certify_signed_linnik_bases_3_5_k8_exact_Q.py`](certify_signed_linnik_bases_3_5_k8_exact_Q.py) computes outward-up exact-$\mathbb{Q}$ upper bounds `cos_hi[k] / S_HI` on $\cos(2\pi k / N_{\mathrm{st}})$ across all four quadrants at scale $S_{\mathrm{HI}} = 10^{25}$ (using exact monotonicity of $\cos(2\pi x)$ on $[0, \frac{1}{2}]$ and $[\frac{1}{2}, 1]$, plus the unique odd-$N_{\mathrm{st}}$ middle interval containing $\frac{1}{2}$ where the maximum is attained at an endpoint), constructs $w_{\mathrm{hi}}(s) \ge w(s)$, computes a strictly positive integer vector $v \in \mathbb{Z}_{>0}^{N_{\mathrm{st}}}$ (`V_SCALE` $= 10^{35}$), and certifies the Collatz–Wielandt inequality over all $N_{\mathrm{st}}$ rows:
   - $b = 3$: $\Lambda_{\mathrm{hi}} \le 2.0544979476 < 2.0582045282 \le \exp_{\mathrm{lo}}\bigl(\frac{17}{10}\cdot\frac{813}{1000} - \frac{601}{1000}\log 3\bigr)$;
   - $b = 5$: $\Lambda_{\mathrm{hi}} \le 5.9962176422 < 6.0154298785 \le \exp_{\mathrm{lo}}\bigl(\frac{16}{5}\cdot\frac{863}{1000} - \frac{601}{1000}\log 5\bigr)$.

   Hence $\Lambda_{\mathrm{hi}} e^{-t h_b} < b^{-\gamma}$ for both bases. Finally, since $L_b > \log_b(N / (\log N)^4) - 1$, $b^{-\gamma L_b} \le b^\gamma N^{-601/1000} (\log N)^{2.404} \ll_b N^{-601/1000} (\log N)^3$, proving `(4.7)`. $\square$

---

### 4.4 Exact Closed-Form Maxima $H_4, M_4$, Circle-Method Assembly, and Proof of Theorem 1

**Lemma 4.4 (Exact Closed-Form Polynomial Maxima $H_4$ and $M_4$).**
*Let $0 < a < 1$ and $h \in (0, 1]$ satisfy $a / 3 \le h^2$. Put $\phi(u) := u(u - a)^2$. Then*
$$
\max_{|x| \le h} x^2 (x^2 - a)^2 \;=\; \max\!\left(\frac{4 a^3}{27},\; h^2 (h^2 - a)^2\right) \;=:\; H_4,
\qquad
\max_{|x| \le 1} x^2 (x^2 - a)^2 \;=\; \max\!\left(\frac{4 a^3}{27},\; (1 - a)^2\right) \;=:\; M_4.
\tag{4.8}
$$

*Proof.* Substituting $u = x^2$ maps $[-h, h]$ onto $[0, h^2]$ and $[-1, 1]$ onto $[0, 1]$. We have $\phi'(u) = (u - a)(3 u - a)$, whose only critical points are the local maximum $u = a / 3 \in (0, h^2]$ (with $\phi(a / 3) = \frac{4 a^3}{27}$) and the local minimum $u = a$ (with $\phi(a) = 0$). Since $\phi(0) = 0$, the maximum of $\phi$ on $[0, R]$ for any $R \ge a / 3$ is $\max(\phi(a/3), \phi(R))$. Taking $R = h^2$ and $R = 1$ proves `(4.8)`. $\square$

*(For our certified parameters: at $b = 3$, $a = \frac{49}{100}$, $h_3 = \frac{813}{1000}$, we have $a / 3 < 0.1634 < 0.6609 < h_3^2$, giving $H_4 = h_3^2(h_3^2 - a)^2 = \frac{19320387570853209}{10^{18}} \le 0.01932039$ and $M_4 = (1 - a)^2 = \frac{2601}{10000} = 0.2601$; at $b = 5$, $a = \frac{11}{20}$, $h_5 = \frac{863}{1000}$, we have $a / 3 < 0.1834 < 0.7447 < h_5^2$, giving $H_4 = h_5^2(h_5^2 - a)^2 = \frac{28252784727408609}{10^{18}} \le 0.02825279$ and $M_4 = (1 - a)^2 = \frac{81}{400} = 0.2025$.)*

#### Proof of Theorem 1
Fix any sufficiently small $\varepsilon > 0$, and let $\mathfrak{M} = \mathfrak{M}_{\varepsilon, N}$ and $\mathfrak{m} = \mathfrak{m}_{\varepsilon, N} := (0, 1] \setminus \mathfrak{M}_{\varepsilon, N}$ be the **same** Pintz–Ruzsa major and minor arcs from **(P1)** across all three pieces of the decomposition $\mathcal{I}_4 = \mathcal{I}_{4, \mathfrak{M}_{\varepsilon, N}} + \mathcal{I}_{4, \mathfrak{m}_{\varepsilon, N} \cap \mathcal{E}_b} + \mathcal{I}_{4, \mathfrak{m}_{\varepsilon, N} \setminus \mathcal{E}_b}$:

1. **Major-arc integral $\mathcal{I}_{4, \mathfrak{M}_{\varepsilon, N}}$:**
   Expanding $F_4(G_{\mathrm{sym}, b}(\alpha))^2 = G_{\mathrm{sym}, b}(\alpha)^8 - 2 a L_b^2 G_{\mathrm{sym}, b}(\alpha)^6 + a^2 L_b^4 G_{\mathrm{sym}, b}(\alpha)^4$, applying **(P1)** at fixed $\varepsilon > 0$ and Lemma 4.1(1),(3),(4) (recall all $h = 0$ terms are $o(N L_b^8)$ and all exceptional divisors $r_\ell \mid c_\varepsilon h$ contribute $o(N L_b^8)$) yields
   $$
   \limsup_{N \to \infty} \frac{\mathcal{I}_{4, \mathfrak{M}_{\varepsilon, N}}}{N L_b^8}
   \;\le\; \frac{2 b}{b - 1}\!\left((1 - a)^2 + \sum_{\substack{3 \le q \le Q_{\mathrm{fin}} \text{ sqf} \\ \gcd(q, 2 b) = 1}} \mathcal{Q}_q + \sum_{\substack{q > Q_{\mathrm{fin}} \text{ sqf} \\ \gcd(q, 2 b) = 1}} \mathcal{Q}_q\right) + O_b(\varepsilon),
   $$
   where $Q_{\mathrm{fin}} := 300$ and
   $$
   \mathcal{Q}_q \;:=\; A_{\mathrm{sym}, b}^{(8)}(q) - 2 a\, A_{\mathrm{sym}, b}^{(6)}(q) + a^2\, A_{\mathrm{sym}, b}^{(4)}(q)
   \;=\; \frac{1}{\varphi(q)^2} \sum_{(r, q) = 1} \bigl(z_q^{\mathrm{sym}, b}(r)\bigr)^4 \Bigl(\bigl(z_q^{\mathrm{sym}, b}(r)\bigr)^2 - a\Bigr)^2 \;\ge\; 0.
   $$
   For every squarefree $q > Q_{\mathrm{fin}}$ with $\gcd(q, 2 b) = 1$, Lemma 4.4 gives $z^4(z^2 - a)^2 \le M_4\, z^2$ for all $z \in [-1, 1]$, hence $\mathcal{Q}_q \le M_4\, A_{\mathrm{sym}, b}^{(2)}(q)$. Summing over $q > Q_{\mathrm{fin}}$ and invoking Lemma 4.2 gives $\sum_{q > Q_{\mathrm{fin}} \text{ sqf},\, \gcd(q, 2b) = 1} A_{\mathrm{sym}, b}^{(2)}(q) \le A_{\mathrm{tail}} := (B_{\mathrm{sym}, b} - 1) - \sum_{3 \le q \le Q_{\mathrm{fin}} \text{ sqf},\, \gcd(q, 2b) = 1} A_{\mathrm{sym}, b}^{(2)}(q)$, whence
   $$
   \limsup_{N \to \infty} \frac{\mathcal{I}_{4, \mathfrak{M}_{\varepsilon, N}}}{N L_b^8}
   \;\le\; \frac{2 b}{b - 1}\!\left((1 - a)^2 + \sum_{\substack{3 \le q \le Q_{\mathrm{fin}} \text{ sqf} \\ \gcd(q, 2 b) = 1}} \mathcal{Q}_q + M_4\, A_{\mathrm{tail}}\right) + O_b(\varepsilon) \;=:\; \mathrm{Maj} + O_b(\varepsilon).
   \tag{4.9}
   $$
   Step 3 of [`certify_signed_linnik_bases_3_5_k8_exact_Q.py`](certify_signed_linnik_bases_3_5_k8_exact_Q.py) computes $\mathcal{Q}_q$ and $A_{\mathrm{sym}, b}^{(2)}(q)$ in exact rational arithmetic via `(4.4)` across all $90$ (for $b = 3$) and $100$ (for $b = 5$) odd squarefree moduli $3 \le q \le 300$ with $b \nmid q$, verifies exact hand-computed values at $q = 5$ for $b = 3$ ($A_{\mathrm{sym}, 3}^{(k)}(5) = 4^{-(k+1)}$) and $q = 3$ for $b = 5$ ($A_{\mathrm{sym}, 5}^{(k)}(3) = 2^{-(k+1)}$), verifies $\mathcal{Q}_q \ge 0$ and $A_{\mathrm{tail}} \ge 0$, and certifies $\mathrm{Maj} \le 0.80029268$ ($b = 3$) and $\mathrm{Maj} \le 0.53314474$ ($b = 5$).

2. **Exceptional minor-arc integral $\mathcal{I}_{4, \mathfrak{m}_{\varepsilon, N} \cap \mathcal{E}_b}$:**
   Combining **(P2)** ($|S(\alpha)|^2 \ll N^{8/5}(\log N)^8$), $|F_4(G_{\mathrm{sym}, b}(\alpha))|^2 \ll L_b^8$, and Lemma 4.3 (`(4.7)`) gives
   $$
   \mathcal{I}_{4, \mathfrak{m}_{\varepsilon, N} \cap \mathcal{E}_b}
   \;\ll_b\; L_b^8 \cdot N^{8/5}(\log N)^8 \cdot N^{-601/1000}(\log N)^3
   \;\ll_b\; N^{1 - 1/1000} (\log N)^{19} \;=\; o(N L_b^8).
   \tag{4.10}
   $$

3. **Main minor-arc integral $\mathcal{I}_{4, \mathfrak{m}_{\varepsilon, N} \setminus \mathcal{E}_b}$:**
   On $\mathfrak{m}_{\varepsilon, N} \setminus \mathcal{E}_b$ we have $|x_L^{(b)}(\alpha)| \le h_b$, so Lemma 4.4 gives $F_4(G_{\mathrm{sym}, b}(\alpha))^2 = L_b^8\, x_L^{(b)}(\alpha)^4 (x_L^{(b)}(\alpha)^2 - a)^2 \le H_4\, L_b^6\, G_{\mathrm{sym}, b}(\alpha)^2$. Extending the nonnegative integrand back to all of $\mathfrak{m}_{\varepsilon, N} = (0, 1] \setminus \mathfrak{M}_{\varepsilon, N}$ yields
   $$
   \mathcal{I}_{4, \mathfrak{m}_{\varepsilon, N} \setminus \mathcal{E}_b}
   \;\le\; H_4\, L_b^6 \int_{\mathfrak{m}_{\varepsilon, N}} |S(\alpha)|^2 G_{\mathrm{sym}, b}(\alpha)^2\, d\alpha
   \;=\; H_4\, L_b^6 \left(r_2^{(b), \mathrm{signed}}(0)\bigl(R(0) - R_{\mathfrak{M}}(0)\bigr) + \sum_{h \neq 0} r_2^{(b), \mathrm{signed}}(h)\bigl(R(h) - R_{\mathfrak{M}}(h)\bigr)\right).
   $$
   - For $h = 0$: $r_2^{(b), \mathrm{signed}}(0) = \frac{1}{2} L_b$ and **(P1)** gives $R(0) - R_{\mathfrak{M}}(0) \le (1 - \delta_M + o(1)) N \log N = (1 - \delta_M + o(1)) (\log b)\, N L_b$, contributing $\le \frac{(1 - \delta_M)\log b}{2} N L_b^2 + o(N L_b^2)$.
   - For $h \neq 0$: by **(P1)** at fixed $\varepsilon > 0$, **(P3)**, and Lemma 4.1(2),(3),(4) together with Lemma 4.2, non-exceptional even $0 < |h| \le 2 b^{L_b}$ satisfy $R(h) - R_{\mathfrak{M}}(h) \le \bigl(\frac{C_1}{2} - 1 + \varepsilon + o(1)\bigr) N \mathfrak{S}(h)$ (while exceptional $r_\ell \mid c_\varepsilon h$ contribute $o(N L_b^2)$). Using the explicit $+10^{-4}$ charge $C_{1, \mathrm{eff}} := C_1 + 10^{-4}$ (noting $C_{1, \mathrm{eff}} > C_1$), we obtain
     $$
     \limsup_{N \to \infty} \frac{\mathcal{I}_{4, \mathfrak{m}_{\varepsilon, N} \setminus \mathcal{E}_b}}{N L_b^8}
     \;\le\; H_4 \left(\frac{(1 - \delta_M)\log_{\mathrm{hi}} b}{2} + \frac{C_{1, \mathrm{eff}} - 2}{2}\,\frac{2 b}{b - 1}\, B_{\mathrm{sym}, b}\right) + O_b(\varepsilon).
     \tag{4.11}
     $$

4. **Assembly via Lemma 3.1 (and sending $\varepsilon \downarrow 0$):**
   Adding `(4.9)`, `(4.10)`, and `(4.11)` on the **same** arcs $\mathfrak{M}_{\varepsilon, N}, \mathfrak{m}_{\varepsilon, N}$ bounds the **arc-independent** total integral $\mathcal{I}_4$:
   $$
   \limsup_{N \to \infty} \frac{\mathcal{I}_4}{N L_b^8} \;\le\; \mathrm{LHS} + O_b(\varepsilon),
   $$
   where $\mathrm{LHS}$ is the exact rational sum of $\mathrm{Maj}$ and the explicit $H_4(\cdots)$ term in `(4.11)` (independent of $\varepsilon$). Since $\mathcal{I}_4$ does not depend on $\varepsilon$, letting $\varepsilon \downarrow 0$ yields $\limsup_{N \to \infty} \mathcal{I}_4 / (N L_b^8) \le \mathrm{LHS}$. By `(3.2)`, whenever $\mathrm{LHS} < \mathrm{RHS} := 4(1 - a)^2$ with strict margin $M := \mathrm{RHS} - \mathrm{LHS} > 0$, we obtain
   $$
   r_8^{(b), \mathrm{sym}}(N) \;\ge\; 256\,(M - o(1))\, N L_b^8.
   $$
   Step 4 of [`certify_signed_linnik_bases_3_5_k8_exact_Q.py`](certify_signed_linnik_bases_3_5_k8_exact_Q.py) (SHA-256 `A5ABE607A26A41151A4FCCFEE3D62B94CDE77C736F4DFA9AA10F5725F5ECA828`, AST `0` float literals / `0` `float` names / `0` `assert` / `0` `/`, `python -B -W error -O` clean) certifies $\mathrm{LHS} < \mathrm{RHS}$ and verifies all eight strict locked lower bounds on $256 M$ stated in Theorem 1 (each strictly below the exact certified rational $256 M$, absorbing the $o(1)$ term for all sufficiently large even $N$). $\blacksquare$

---

## Primary Literature References

- **[Dav00]** H. Davenport, *Multiplicative Number Theory*, 3rd ed. (revised by H. L. Montgomery), Springer GTM **74** (2000), Ch. 25.
- **[JT26]** D. R. Johnston and T. S. Trudgian, *An update on the Linnik–Goldbach problem*, `arXiv:2605.17825v2` (2026).
- **[LL26]** H. Li and Z. Liu, *6 powers of 2 in the Linnik–Goldbach problem*, `arXiv:2610.15784` (2026).
- **[PR20]** J. Pintz and I. Z. Ruzsa, *On Linnik's approximation to Goldbach's problem, II*, Acta Math. Hungar. **161** (2020), 569–582.
- **[RS62]** J. B. Rosser and L. Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. **6** (1962), 64–94.
- **[Vin37]** I. M. Vinogradov, *Representation of an odd number as a sum of three primes*, Dokl. Akad. Nauk SSSR **15** (1937), 291–294.
