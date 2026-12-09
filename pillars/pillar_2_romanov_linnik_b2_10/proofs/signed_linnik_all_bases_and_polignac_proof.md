# Unconditional Signed Linnik–Goldbach Across Five Bases ($b \in \{3, 5, 6, 7, 10\}$) — Including All Large Odd Integers and Twelve Powers of Ten — and Signed Polignac–Linnik Prime Differences in Pure Exact $\mathbb{Q}$

This document proves three unconditional pure-exact-$\mathbb{Q}$ results extending our signed Linnik–Goldbach framework across five bases $b \in \{3, 5, 6, 7, 10\}$ and transferring every certified representation bound to prime differences (signed Polignac–Linnik):

1. **Theorem 1 (All Sufficiently Large Odd Integers with $K = 9$ Powers of $3$, $5$, or $7$, and Even Integers with $K = 10$ Powers of $7$):**
   - For $b \in \{3, 5, 7\}$, **every** sufficiently large **odd** integer $N$ can be written as $N = p_1 + p_2 + \sum_{j=1}^{9} \varepsilon_j b^{\nu_j}$ ($\varepsilon_j \in \{-1, +1\}$, $b^{\nu_j} \le N / (\log N)^4 = o(N)$) with $\gg N L_b^9$ weighted representations across all four parameter regimes (both our frozen Mode R constant $C_1 < 6.599430$ and Johnston–Trudgian's $C_1 = 6.7814$, and both $\delta_M = \frac{11}{25}$ and $\delta_M = 0$). Combined with Theorem 1 of [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) (even $N$, $K = 8$ for $b \in \{3, 5\}$) and our even-$N$ $K = 10$ certificate for $b = 7$, **every sufficiently large integer $N$ — regardless of parity — is unconditionally representable as two primes plus $\le 9$ signed powers of $3$, $\le 9$ signed powers of $5$, or $\le 10$ signed powers of $7$!**
2. **Theorem 2 (Composite Even Bases $b = 6$ with $K = 10$ and Decimal Base $b = 10$ with $K = 12$ Powers of Ten):**
   - **Every** sufficiently large **even** integer $N$ can be written as $N = p_1 + p_2 + \sum_{j=1}^{10} \varepsilon_j 6^{\nu_j}$ ($\ge 7.08\, N L_6^{10}$) and as the sum of two primes and **twelve signed powers of ten**, $N = p_1 + p_2 + \sum_{j=1}^{12} \varepsilon_j 10^{\nu_j}$ ($\ge 24.74\, N L_{10}^{12}$), with $b^{\nu_j} \le N / (\log N)^4 = o(N)$, certified unconditionally via two-sided 1D De Bruijn transfer matrices ($m = 4, 1296$ states for $b = 6$; $m = 3, 1000$ states for $b = 10$).
3. **Theorem 3 (Unconditional Signed Polignac–Linnik Prime-Difference Transfer Across All Six Bases $b \in \{2, 3, 5, 6, 7, 10\}$):**
   - For each certified pair $(b, K)$ and **every** integer shift $H$ with $|H| \le N / (\log N)^3$ satisfying the necessary parity condition ($H \equiv K \pmod 2$ for odd bases $b \in \{3, 5, 7\}$, and $H \equiv 0 \pmod 2$ for even bases $b \in \{2, 6, 10\}$ — in particular fixed even shifts such as $H = 2, 4, 6$ for the even-parity configurations, and fixed odd shifts such as $H = 1, 3, 5$ for the odd-parity $K = 9$ configurations in bases $3, 5, 7$), every sufficiently large $N$ admits $\gg N L_b^K$ weighted solutions in **distinct primes** $p_1 \neq p_2 \in (2 N / (\log N)^3, N - 2 N / (\log N)^3]$ to $p_1 - p_2 + \sum_{j=1}^K \varepsilon_j b^{\nu_j} = H$ ($b^{\nu_j} \le N / (\log N)^4 = o(N)$), with the exact same certified leading constants as in Theorems 1–2 (and in frozen [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md) for $b = 2, K = 5$, and [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) for $b \in \{3, 5\}, K = 8$).

All 22 regimes across all five bases $b \in \{3, 5, 6, 7, 10\}$ are certified with zero external $R_0(b)$ citations at $Q_0 = P_1 = 2{,}000{,}000$ in 100% pure exact $\mathbb{Q}$ by [`certify_signed_linnik_all_bases_exact_Q.py`](certify_signed_linnik_all_bases_exact_Q.py) (SHA-256 `F773F884F008AABE162DDED6363A8AB9E11C8DBEDA8EFC9196F9CA808C509657`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, stdlib only, `python -B -W error -O` clean).

---

## 1. Main Theorems

For any base $b \in \{3, 5, 6, 7, 10\}$, integer $K \ge 8$, and sufficiently large integer $N$, set $L_b := \lfloor \log_b(N / (\log N)^4) \rfloor$, $N_1 := \lceil N / (\log N)^3 \rceil$, $N_2 := N - N_1$, and define the weighted signed representation count
$$
r_K^{(b), \mathrm{sym}}(N) \;:=\; \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ 1 \le \nu_1, \dots, \nu_K \le L_b \\ \varepsilon_1, \dots, \varepsilon_K \in \{-1, +1\} \\ p_1 + p_2 + \sum_{j=1}^K \varepsilon_j b^{\nu_j} = N}} (\log p_1)(\log p_2).
$$

**Theorem 1 (Unconditional Signed Linnik–Goldbach for All Large Odd Integers in Bases $3, 5, 7$ and Even Integers in Base $7$).**
*Unconditionally (using the classical Vinogradov–Vaughan minor-arc estimate $\sigma = 4/5$ [PR20, Lemma 2, eq. (3.1); Dav00, Ch. 25], Pintz–Ruzsa major arcs, our completely self-contained exact-$\mathbb{Q}$ bounds $B_{\mathrm{sym}, 3} \le 1.06473924$, $B_{\mathrm{sym}, 5} \le 1.21241336$, $B_{\mathrm{sym}, 7} \le 1.21203216$ at $P_1 = 2{,}000{,}000$, and either our frozen upstream Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ or Johnston–Trudgian's $C_1 = 6.7814$, each with $+10^{-4}$ absorption), for every sufficiently large integer $N$ of the stated parity:*

| Base $b$ & Parity / Power Count $K$ | Parameters $(a, c, \tau)$ | Ours $C_1, \delta_M = \frac{11}{25}$ | Ours $C_1, \delta_M = 0$ | JT $6.7814, \delta_M = \frac{11}{25}$ | JT $6.7814, \delta_M = 0$ |
|---|---:|---:|---:|---:|---:|
| **$b = 3$, Odd $N$, $K = 9$** ($4 + 5$) | $(\frac{49}{100}, \frac{54}{100}, \frac{6}{5})$ | $\ge \mathbf{64.18}\, N L_3^9$ | $\ge \mathbf{62.71}\, N L_3^9$ | $\ge \mathbf{62.41}\, N L_3^9$ | $\ge \mathbf{60.94}\, N L_3^9$ |
| **$b = 5$, Odd $N$, $K = 9$** ($4 + 5$) | $(\frac{55}{100}, \frac{61}{100}, \frac{13}{10})$ | $\ge \mathbf{57.45}\, N L_5^9$ | $\ge \mathbf{54.30}\, N L_5^9$ | $\ge \mathbf{54.99}\, N L_5^9$ | $\ge \mathbf{51.84}\, N L_5^9$ |
| **$b = 7$, Odd $N$, $K = 9$** ($4 + 5$) | $(\frac{60}{100}, \frac{66}{100}, \frac{7}{5})$ | $\ge \mathbf{24.42}\, N L_7^9$ | $\ge \mathbf{19.48}\, N L_7^9$ | $\ge \mathbf{21.45}\, N L_7^9$ | $\ge \mathbf{16.50}\, N L_7^9$ |
| **$b = 7$, Even $N$, $K = 10$** ($5 + 5$) | $c = \frac{66}{100}$ | $\ge \mathbf{79.07}\, N L_7^{10}$ | $\ge \mathbf{72.78}\, N L_7^{10}$ | $\ge \mathbf{75.29}\, N L_7^{10}$ | $\ge \mathbf{69.00}\, N L_7^{10}$ |

**Theorem 2 (Unconditional Signed Linnik–Goldbach in Base $6$ with $K = 10$ and Decimal Base $10$ with $K = 12$ Powers of Ten).**
*Unconditionally (using our self-contained exact-$\mathbb{Q}$ bounds $B_{\mathrm{sym}, 6} \le 1.22901293$ and $B_{\mathrm{sym}, 10} \le 1.25898773$ at $P_1 = 2{,}000{,}000$ and two-sided 1D De Bruijn certificates), for every sufficiently large even integer $N$:*

| Base $b$ & Power Count $K$ | Parameter $c$ ($\mathrm{RHS} = 4(1 - c)^2$) | Ours $C_1, \delta_M = \frac{11}{25}$ | Ours $C_1, \delta_M = 0$ | JT $6.7814, \delta_M = \frac{11}{25}$ |
|---|---:|---:|---:|---:|
| **$b = 6$, Even $N$, $K = 10$** ($5 + 5$) | $c = \frac{64}{100}$ ($0.5184$) | $\ge \mathbf{7.08}\, N L_6^{10}$ | $\ge \mathbf{2.30}\, N L_6^{10}$ | $\ge \mathbf{3.01}\, N L_6^{10}$ |
| **$b = 10$, Even $N$, $K = 12$** ($6 + 6$) | $c = \frac{74}{100}$ ($0.2704$) | $\ge \mathbf{24.74}\, N L_{10}^{12}$ | $\ge \mathbf{2.25}\, N L_{10}^{12}$ | $\ge \mathbf{12.03}\, N L_{10}^{12}$ |

**Theorem 3 (Unconditional Signed Polignac–Linnik Prime-Difference Transfer Across All Six Bases $b \in \{2, 3, 5, 6, 7, 10\}$).**
*Fix any base $b \in \{2, 3, 5, 6, 7, 10\}$ and any certified pair $(K, \text{parity})$ from Theorems 1–2 above, from Theorem 1 of frozen [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md) ($b = 2$, even, $K = 5$), or from Theorem 1 of [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) ($b \in \{3, 5\}$, even, $K = 8$), with corresponding certified positive leading coefficient $c_{\mathrm{cert}} > 0$. Set $N_1' := \lceil 2 N / (\log N)^3 \rceil$ and $N_2' := N - N_1'$. Then unconditionally, for every sufficiently large $N$ and **every** integer shift $H$ satisfying $|H| \le N / (\log N)^3$ and the parity condition matching $(b, K)$ (namely $H \equiv 0 \pmod 2$ for the even-parity configurations — including fixed even shifts such as $H = 2, 4, 6$ — and $H \equiv 1 \pmod 2$ for the odd-parity $K = 9$ configurations in bases $b \in \{3, 5, 7\}$ — including fixed odd shifts such as $H = 1, 3, 5$):*
$$
r_{K, \mathrm{diff}}^{(b), \mathrm{sym}}(N; H) \;:=\; \sum_{\substack{N_1' < p_1, p_2 \le N_2',\; p_1 \neq p_2 \\ 1 \le \nu_1, \dots, \nu_K \le L_b \\ \varepsilon_1, \dots, \varepsilon_K \in \{-1, +1\} \\ p_1 - p_2 + \sum_{j=1}^K \varepsilon_j b^{\nu_j} = H}} (\log p_1)(\log p_2)
\;\ge\; c_{\mathrm{cert}}\, N L_b^K.
$$

---

## 2. Imported Inputs and Exact Transfer to $(N_1, N_2]$ and $(N_1', N_2']$

Let $S(\alpha) := \sum_{N_1 < p \le N_2} (\log p)\, e(p\alpha)$ (and identically $S'(\alpha) := \sum_{N_1' < p \le N_2'} (\log p)\, e(p\alpha)$ for Theorem 3, noting $\|S_{\le N} - S'\|_2^2 \ll N_1' \log N \ll N / (\log N)^2$ gives the exact same uniform $L^2$ transfer error $o(N)$ as eq. `(2.1)` of frozen [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md)). We import the following three inputs — external literature inputs **(P1)** (published Pintz–Ruzsa [PR20, Theorem 2, Corollary 1, and eq. (4.8)] and arXiv preprint Li–Liu [LL26, Lemma 4.3]), **(P2)** (published [PR20, Lemma 2, eq. (3.1)] and [Dav00, Ch. 25]), and **(P3b)** (Johnston–Trudgian [JT26, Proposition 2], arXiv preprint / *Acta Arith.* to appear), together with our frozen upstream Mode R constant **(P3a)**:
- **(P1)** For any fixed sufficiently small $\varepsilon > 0$ and sufficiently large $N$, there exists $P \in [N^{11/25}, N^{4/9 - 1/450}]$ such that the major arcs $\mathfrak{M}_{\varepsilon, N} := \bigcup_{q \le P} \bigcup_{(r, q) = 1} \{\alpha \in (0, 1] : \|\alpha - r/q\| \le P / (q N)\}$ are disjoint, and for $R(h) := \int_0^1 |S(\alpha)|^2 e(-h\alpha)\,d\alpha$ and $R_{\mathfrak{M}}(h) := \int_{\mathfrak{M}_{\varepsilon, N}} |S(\alpha)|^2 e(-h\alpha)\,d\alpha$ (and identically for $S'$):
  1. $(\delta_M - o(1)) N \log N \le R_{\mathfrak{M}}(0) \le R(0) = (1 + o(1)) N \log N$, with $\delta_M = \frac{11}{25}$ ([PR20, eq. (4.8)]; [LL26, Lemma 4.3]) or $\delta_M = 0$ (trivial $R_{\mathfrak{M}}(0) \ge 0$);
  2. There exist $O_\varepsilon(1)$ integers $r_\ell = r_\ell(N)$ (whose odd squarefree parts $q_\ell := \operatorname{rad}_{\mathrm{odd}}(r_\ell)$ tend to $\infty$ with $N$) and a fixed integer $c_\varepsilon \ge 1$ such that $|R_{\mathfrak{M}}(h) - N \mathfrak{S}(h)| \le \varepsilon N \mathfrak{S}(h)$ for all even $0 < |h| \le 12\, b^{L_b}$ (noting $12\, b^{L_b} \le 12 N / (\log N)^4 < \varepsilon N / 4$ for large $N$) with $r_\ell \nmid c_\varepsilon h$ for all $\ell$, and $|R_{\mathfrak{M}}(h)| \ll_\varepsilon N \mathfrak{S}(h)$ for all even $0 < |h| \le 12\, b^{L_b}$, where $C_2 := \prod_{p > 2}(1 - (p - 1)^{-2})$ is the twin-prime constant and $\mathfrak{S}(h) := 2 C_2 \prod_{p \mid h,\, p > 2} \frac{p - 1}{p - 2}$.
- **(P2)** On $\mathfrak{m}_{\varepsilon, N} := (0, 1] \setminus \mathfrak{M}_{\varepsilon, N}$, $|S(\alpha)| \ll N^{4/5}(\log N)^4$ uniformly (and identically for $S'$).
- **(P3)** For the weighted prime-difference count $R(h) = \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ p_1 - p_2 = h}} (\log p_1)(\log p_2)$ (and identically for $S'$ on $(N_1', N_2']$), restricting $p_1, p_2$ to $(N_1, N_2]$ (or $(N_1', N_2']$) and bounding $(\log p_1)(\log p_2) \le (\log N)^2$ converts the unweighted uniform prime-difference bound $\#\{p_1, p_2 \le N : p_1 - p_2 = h\} \le (C_1 + o(1)) \frac{C_2 N}{(\log N)^2} \prod_{p \mid h,\, p > 2} \frac{p - 1}{p - 2} = (\frac{C_1}{2} + o(1)) \frac{N \mathfrak{S}(h)}{(\log N)^2}$ directly into $R(h) \le (\frac{C_1}{2} + o(1)) N \mathfrak{S}(h)$ uniformly for all even $0 < |h| < N$, with **(P3a)** our frozen `grid_scale = 5` upstream Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ (frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md), Theorem 1, Mode R, via frozen [`certify_goldbach_233_384_exact_Q.py`](certify_goldbach_233_384_exact_Q.py)) or **(P3b)** Johnston–Trudgian's uniform prime-difference constant $C_1 = 6.7814$ ([JT26, Proposition 2]).

---

## 3. Unified Reflection & Shift-Transfer Inequalities for $F_d(X) = X^d - c L_b^2 X^{d - 2}$

Fix $b \in \{3, 5, 6, 7, 10\}$ and put $G_{\mathrm{sym}, b}(\alpha) := \frac{1}{2}\sum_{\nu=1}^{L_b} (e(b^\nu \alpha) + e(-b^\nu \alpha)) = \sum_{\nu=1}^{L_b} \cos(2\pi b^\nu \alpha)$ and $x_L^{(b)}(\alpha) := G_{\mathrm{sym}, b}(\alpha) / L_b \in [-1, 1]$. For $j \in \{2, 3, 4, 5, 6\}$, set
$$
r_j^{(b), \mathrm{sym}}(n) \;:=\; \frac{1}{2^j} \sum_{\vec{\varepsilon} \in \{-1, +1\}^j} \sum_{\substack{N_1 < p \le N_2 \\ 1 \le \nu_1, \dots, \nu_j \le L_b \\ p + \sum_{i=1}^j \varepsilon_i b^{\nu_i} = n}} \log p \;=\; \int_0^1 S(\alpha)\, G_{\mathrm{sym}, b}(\alpha)^j\, e(-n\alpha)\, d\alpha \;\ge\; 0.
$$
For $d \in \{4, 5, 6\}$ and rational $c \in (0, 1)$, define $F_d(X) := X^d - c L_b^2 X^{d - 2}$, $f_d(n) := r_d^{(b), \mathrm{sym}}(n) - c L_b^2\, r_{d - 2}^{(b), \mathrm{sym}}(n)$, $g_d(n) := \max\{f_d(n), 0\} \in [0, r_d^{(b), \mathrm{sym}}(n)]$, and
$$
\mathcal{I}_d(c) \;:=\; \int_0^1 \bigl|S(\alpha)\, F_d\bigl(G_{\mathrm{sym}, b}(\alpha)\bigr)\bigr|^2 d\alpha.
$$
Define the two parity subsets of $(0, N)$: $O_N := \{1 \le n < N : 2 \nmid n\}$ and $E_N := \{2 \le n < N : 2 \mid n\}$. Note that $|O_N| = (1 + o(1)) \frac{N}{2}$ and $|E_N| = (1 + o(1)) \frac{N}{2}$ (specifically: for even $N$, $|O_N| = \frac{N}{2}$ and $|E_N| = \frac{N}{2} - 1$; for odd $N$, $|O_N| = |E_N| = \frac{N - 1}{2}$).

**Lemma 3.1 (Parity Support, Symmetric/Asymmetric Reflection, and Shift-Difference Transfer).**
*For $N$ sufficiently large (so $N_1 > 6 b^{L_b}$ and $N_1 > 2$):*
1. *(Exact parity support):* Every $n$ with $r_j^{(b), \mathrm{sym}}(n) > 0$ lies strictly in $(0, N)$ and satisfies:
   - $n \in O_N$ whenever $b \in \{6, 10\}$ (any $j$), or $b \in \{3, 5, 7\}$ and $j$ is even;
   - $n \in E_N$ whenever $b \in \{3, 5, 7\}$ and $j$ is odd.
   In all cases, $\sum_{n \in \mathbb{Z}} r_j^{(b), \mathrm{sym}}(n) = (1 + o(1)) N L_b^j$, hence $\sum_n g_d(n) \ge \sum_n f_d(n) = (1 - c + o(1)) N L_b^d$ and $\sum_n g_d(n)^2 \le \mathcal{I}_d(c)$ by Parseval.
2. *(Symmetric reflection for even $N$, $K = 2 d \in \{10, 12\}$):* For $(b, d) \in \{(7, 5), (6, 5), (10, 6)\}$ and even $N$, the involution $n \mapsto N - n$ preserves the support parity domain ($E_N$ for $(7, 5)$; $O_N$ for $(6, 5)$ and $(10, 6)$) of cardinality $(\frac{1}{2} + o(1)) N$, yielding
   $$
   2^{-2 d}\, r_{2 d}^{(b), \mathrm{sym}}(N) \;\ge\; 4(1 - c)^2 N L_b^{2 d} - \mathcal{I}_d(c) + o(N L_b^{2 d}).
   \tag{3.1}
   $$
3. *(Asymmetric $(4 + 5)$ reflection for odd $N$, $K = 9$, $b \in \{3, 5, 7\}$):* For odd $N$, the map $n \mapsto N - n$ maps $O_N$ bijectively onto $E_N$ ($|O_N| = |E_N| = \frac{N - 1}{2}$). For any rational $a, c \in (0, 1)$ and $\tau > 0$,
   $$
   2^{-9}\, r_9^{(b), \mathrm{sym}}(N) \;\ge\; \frac{2\bigl(1 - a + \tau(1 - c)\bigr)^2 - \mathcal{I}_4(a) / (N L_b^8) - \tau^2\, \mathcal{I}_5(c) / (N L_b^{10})}{2 \tau}\, N L_b^9 + o(N L_b^9).
   \tag{3.2}
   $$
4. *(Signed Polignac–Linnik prime-difference transfer):* Replace $(N_1, N_2]$ by $(N_1', N_2']$ (with $N_1' = \lceil 2 N / (\log N)^3 \rceil$, $N_2' = N - N_1'$) and let $H \in \mathbb{Z}$ satisfy $|H| \le N / (\log N)^3$ with the parity matching the pair $(d_1, d_2)$ (i.e., $H$ even when $r_{d_1}, r_{d_2}$ share the same parity domain; $H$ odd when one lies in $O_N$ and the other in $E_N$; for the binary configuration $b = 2, K = 5$, use the frozen functions $g_2, g_3$ of [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md) Lemma 3.1(2) with $(d_1, d_2) = (2, 3)$ and $D_1 = D_2 = O_N$). Then for $N$ large enough, every $n$ in the support of $g_{d_1}$ lies in $(|H| + 1, N - |H| - 1)$ and every $m$ in the support of $g_{d_2}$ lies in $(|H| + 1, N - |H| - 1)$, so the translation $n \mapsto n + H$ injects $\operatorname{supp}(g_{d_1})$ into the parity domain of $g_{d_2}$ with $\sum_{n \in D_1} g_{d_2}(n + H) = \sum_{m \in D_2} g_{d_2}(m)$ and $\sum_{n \in D_1} g_{d_2}(n + H)^2 = \sum_{m \in D_2} g_{d_2}(m)^2$ identically (where $D_1, D_2 \in \{O_N, E_N\}$ are the respective parity domains). Applying the exact same identity $2 \tau L_b^{d_2 - d_1} g_{d_1}(n) g_{d_2}(n + H) = (L_b^{d_2 - d_1} g_{d_1}(n) + \tau g_{d_2}(n + H))^2 - L_b^{2(d_2 - d_1)} g_{d_1}(n)^2 - \tau^2 g_{d_2}(n + H)^2$ and Cauchy–Schwarz on $D_1$ yields the identical lower bound as `(3.1)` or `(3.2)` (or eq. `(3.2)` of frozen [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md) for $b = 2, K = 5$, or `(3.2)` of [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) for $b \in \{3, 5\}, K = 8$) for
   $$
   \sum_{n \in D_1} r_{d_1}^{(b), \mathrm{sym}}(n)\, r_{d_2}^{(b), \mathrm{sym}}(n + H)
   \;=\; 2^{-K} \sum_{\substack{N_1' < p_1, p_2 \le N_2' \\ 1 \le \nu_1, \dots, \nu_K \le L_b,\; \vec{\varepsilon} \in \{\pm 1\}^K \\ p_1 - p_2 + \sum_{j=1}^K \varepsilon_j b^{\nu_j} = H}} (\log p_1)(\log p_2),
   $$
   where $K := d_1 + d_2$ (reversing the signs $\varepsilon_j \mapsto -\varepsilon_j$ on the $d_1$ terms from $p_2$). Moreover, for **every** integer base $b \ge 2$, every $H \in \mathbb{Z}$, and every fixed $K \ge 3$, the diagonal $p_1 = p_2$ contributes $O_{b, K}(N L_b^{K/2 + 1}) = o(N L_b^K)$!

*Proof.* Parts (1)–(3) follow immediately from $2 \tau L_b^{d_2 - d_1} g_{d_1}(n) g_{d_2}(N - n) = (L_b^{d_2 - d_1} g_{d_1}(n) + \tau g_{d_2}(N - n))^2 - L_b^{2(d_2 - d_1)} g_{d_1}(n)^2 - \tau^2 g_{d_2}(N - n)^2$ and Cauchy–Schwarz on $|D_1| = (\frac{1}{2} + o(1)) N$ (setting $d_1 = d_2 = d$ and $\tau = 1$ in Part (2), and $(d_1, d_2) = (4, 5)$ in Part (3)). For Part (4), the shift containment follows from $N_1' - 6 b^{L_b} \ge 2 N / (\log N)^3 - 6 N / (\log N)^4 > N / (\log N)^3 + 1 \ge |H| + 1$ for large $N$. For any integer base $b \ge 2$ and any fixed integer $m \ge 1$, every zero-sum $2 m$-tuple $\sum_{i=1}^{2 m} \varepsilon_i b^{\nu_i} = 0$ partitions into at most $m$ minimal zero-sum blocks of size $s \ge 2$; in a minimal block of size $s$, sorting the exponents shows successive gaps satisfy $b^{v - u} \le s$ (otherwise the lower partial sum would be divisible by $b^v$ with absolute value $< b^v$, hence $0$, contradicting minimality), so each minimal block has $O_{b, s}(L_b)$ placements and $r_{2 m}^{(b), \mathrm{signed}}(0) \ll_{b, m} L_b^m$. Consequently, for every $b \ge 2$, $H \in \mathbb{Z}$, and fixed $K \ge 3$, writing $r_K^{(b), \mathrm{signed}}(H) := 2^{-K} \#\{(\vec{\varepsilon}, \vec{\nu}) : \sum_{j=1}^K \varepsilon_j b^{\nu_j} = H\} = \int_0^1 G_{\mathrm{sym}, b}(\alpha)^K e(-H\alpha)\,d\alpha$:
$$
r_K^{(b), \mathrm{signed}}(H) \;\le\; \int_0^1 \bigl|G_{\mathrm{sym}, b}(\alpha)\bigr|^K d\alpha
\;\le\; \left(\int_0^1 G_{\mathrm{sym}, b}(\alpha)^{2\lfloor K/2 \rfloor}\,d\alpha\right)^{1/2} \left(\int_0^1 G_{\mathrm{sym}, b}(\alpha)^{2\lceil K/2 \rceil}\,d\alpha\right)^{1/2}
\;\ll_{b, K}\; L_b^{K / 2}.
$$
Hence the diagonal $p_1 = p_2$ contributes at most $2^K r_K^{(b), \mathrm{signed}}(H) \sum_{p \le N} (\log p)^2 \ll_{b, K} L_b^{K/2} \cdot N \log N \ll_{b, K} N L_b^{K/2 + 1} = o(N L_b^K)$ for every $K \ge 3$. $\square$

---

## 4. Five-Base Singular Series, Self-Contained $B_{\mathrm{sym}, b}$, 1D/2-Sided De Bruijn, and Exact Maxima

### 4.1 Unified Five-Base Singular Series and Zero Leading-Order $h = 0$ Major-Arc Loss

Every base $b \in \{3, 5, 6, 7, 10\}$ has a **unique** odd prime factor $p_b \in \{3, 5, 7\}$, namely $p_3 = p_6 = 3$, $p_5 = p_{10} = 5$, and $p_7 = 7$. For any squarefree $d \ge 1$ with $\gcd(d, 2 b) = 1$ (equivalently $\gcd(d, 2 p_b) = 1$), put $\varphi_2(d) := \prod_{p \mid d}(p - 2)$ ($\varphi_2(1) := 1$) and $\operatorname{ord}_d(b)$ ($\operatorname{ord}_1(b) := 1$). For even $k \in \{2, 4, 6, 8, 10, 12\}$, every $h$ with $r_k^{(b), \mathrm{signed}}(h) > 0$ satisfies $2 p_b \mid h$ (since $k$ is even and $\nu_i \ge 1$) and $|h| \le k\, b^{L_b}$.

**Lemma 4.1 (Zero Leading-Order $h = 0$ Major-Arc Loss, Exact $2 p_b \mid h$ Factorization, and Gram Moments Across $b \in \{3, 5, 6, 7, 10\}$).**
1. *(Zero leading-order $h = 0$ major-arc loss):* $r_2^{(b), \mathrm{signed}}(0) = \frac{1}{2} L_b$, and for every even $k \in \{4, 6, 8, 10, 12\}$, $r_k^{(b), \mathrm{signed}}(0) \ll_{b, k} L_b^{k / 2}$. Consequently, for every $d \in \{4, 5, 6\}$, every $h = 0$ term in $\mathcal{I}_{d, \mathfrak{M}_{\varepsilon, N}}(c)$ ($k \in \{2 d - 4, 2 d - 2, 2 d\}$) contributes $O_b(L_b^{2 d - k} L_b^{k / 2} R_{\mathfrak{M}}(0)) \ll_b N L_b^{2 d - 1} = o(N L_b^{2 d})$ (zero normalized leading contribution).
2. *(Exact $2 p_b \mid h$ singular-series factorization & $-1 \in \langle b \rangle \bmod q$ criterion):* For every nonzero integer $h$ with $2 p_b \mid h$,
   $$
   \mathfrak{S}(h) \;=\; 2 C_2\,\frac{p_b - 1}{p_b - 2} \sum_{\substack{d \mid h \text{ sqf} \\ \gcd(d, 2 b) = 1}} \frac{1}{\varphi_2(d)}
   \;=\; \frac{2 p_b}{p_b - 1} \sum_{\substack{q \ge 1 \text{ sqf} \\ \gcd(q, 2 b) = 1}} \frac{c_q(h)}{\varphi(q)^2},
   \tag{4.1}
   $$
   where for **squarefree** $q \ge 1$, $c_q(h) = \mu(q / \gcd(q, h))\,\varphi(\gcd(q, h))$. For every squarefree $q = p_1 \cdots p_r > 1$ with $\gcd(q, 2 b) = 1$, $-1 \in \langle b \rangle \bmod q \iff$ all $v_2(\operatorname{ord}_{p_i}(b))$ are equal and $\ge 1$. Defining $w_{\mathrm{sym}, b}(q) := 1$ if $q = 1$ or $-1 \in \langle b \rangle \bmod q$, and $\frac{1}{2}$ otherwise, and $R_{\mathrm{sym}}^{(b)} := \sum_{q \ge 1 \text{ sqf},\, \gcd(q, 2b) = 1} \frac{w_{\mathrm{sym}, b}(q)}{\varphi_2(q)\operatorname{ord}_q(b)}$, we have $\lim_{L_b \to \infty} \frac{1}{L_b^2} \sum_{h \neq 0} r_2^{(b), \mathrm{signed}}(h)\mathfrak{S}(h) = 2 C_2 \frac{p_b - 1}{p_b - 2} R_{\mathrm{sym}}^{(b)}$.
3. *(Uniform tail, exceptional divisors, and Gram limits):* For every $k \in \{2, 4, 6, 8, 10, 12\}$, the uniform divisor-tail inequality (eq. `(4.3)` of [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md)) holds verbatim, and every sequence of odd squarefree $q_\ell(N) \to \infty$ satisfies $\sum_{h \neq 0,\, q_\ell \mid c_\varepsilon h} r_k^{(b), \mathrm{signed}}(h)\mathfrak{S}(h) = o(L_b^k)$ (stripping $\gcd(q_\ell, p_b c_\varepsilon)$ to obtain $q_\ell'' \ge q_\ell / (p_b c_\varepsilon) \to \infty$ with $\gcd(q_\ell'', 2 b) = 1$). For every squarefree $q \ge 1$ with $\gcd(q, 2 b) = 1$ and $e := \operatorname{ord}_q(b)$, let $\mathcal{M}_q^{\mathrm{sym}, b}$ denote the size-$2 e$ **multiset** $\{\varepsilon b^t \bmod q : 1 \le t \le e,\; \varepsilon \in \{-1, +1\}\}$ (counting multiplicities, e.g., when $-1 \in \langle b \rangle \bmod q$ each element of $\langle b \rangle \bmod q$ has multiplicity $2$), define its normalized Fourier transform $z_q^{\mathrm{sym}, b}(r) := \frac{1}{2 e} \sum_{x \in \mathcal{M}_q^{\mathrm{sym}, b}} e(r x / q) = \frac{1}{e}\sum_{t=1}^e \cos(2\pi r b^t / q)$, and let $n_k^{\mathrm{sym}, b}(s)$ count ordered $k$-tuples $(x_1, \dots, x_k)$ drawn from the multiset $\mathcal{M}_q^{\mathrm{sym}, b}$ (weighted by multiplicities) satisfying $x_1 + \cdots + x_k \equiv s \pmod q$. Setting $A_{\mathrm{sym}, b}^{(k)}(q) := \frac{1}{\varphi(q)^2} \sum_{(r, q) = 1} (z_q^{\mathrm{sym}, b}(r))^k = \frac{1}{\varphi(q)^2 (2 e)^k} \sum_{s \bmod q} n_k^{\mathrm{sym}, b}(s)\, c_q(s) \in \mathbb{Q}_{\ge 0}$:
   $$
   \lim_{L_b \to \infty} \frac{1}{L_b^k} \sum_{h \neq 0} r_k^{(b), \mathrm{signed}}(h)\, \mathfrak{S}(h) \;=\; \frac{2 p_b}{p_b - 1}\!\left(1 + \sum_{\substack{q \ge 3 \text{ sqf} \\ \gcd(q, 2 b) = 1}} A_{\mathrm{sym}, b}^{(k)}(q)\right),
   \tag{4.2}
   $$
   with the exact total-$A^{(2)}$ identity
   $$
   1 + \sum_{\substack{q \ge 3 \text{ sqf} \\ \gcd(q, 2 b) = 1}} A_{\mathrm{sym}, b}^{(2)}(q) \;=\; \frac{(p_b - 1)^2}{p_b(p_b - 2)}\, C_2\, R_{\mathrm{sym}}^{(b)}.
   \tag{4.3}
   $$

*Proof.* Identical verbatim to Lemma 4.1 of [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md), replacing the odd prime $b$ in the local factor $p = b$ by the unique odd prime factor $p_b \in \{3, 5, 7\}$ of $b \in \{3, 5, 6, 7, 10\}$ (checking $\mathrm{pfac}_2(b) = \frac{2 p_b}{p_b - 1} = 3, \frac{5}{2}, 3, \frac{7}{3}, \frac{5}{2}$ and $\frac{(p_b - 1)^2}{p_b(p_b - 2)} = \frac{4}{3}, \frac{16}{15}, \frac{4}{3}, \frac{36}{35}, \frac{16}{15}$ for $b = 3, 5, 6, 7, 10$, respectively). $\square$

---

### 4.2 Self-Contained Exact-$\mathbb{Q}$ Bounds $B_{\mathrm{sym}, b}$ at $Q_0 = P_1 = 2{,}000{,}000$ for All Five Bases

**Lemma 4.2 (Self-Contained Exact-$\mathbb{Q}$ Upper Bounds $B_{\mathrm{sym}, b}$ for $b \in \{3, 5, 6, 7, 10\}$).**
*For every $b \in \{3, 5, 6, 7, 10\}$, let $B_{\mathrm{sym}, b}$ denote the exact rational output `B_sym_frac` of `certify_self_contained_B_sym_base_b` at $Q_0 = P_1 = 2{,}000{,}000$ in [`certify_signed_linnik_all_bases_exact_Q.py`](certify_signed_linnik_all_bases_exact_Q.py). Then unconditionally (with zero external $R_0(b)$ citations), $1 + \sum_{q \ge 3 \text{ sqf},\, \gcd(q, 2b) = 1} A_{\mathrm{sym}, b}^{(2)}(q) \le B_{\mathrm{sym}, b}$, with certified numerical enclosures:*
$$
B_{\mathrm{sym}, 3} \le 1.06473924, \quad
B_{\mathrm{sym}, 5} \le 1.21241336, \quad
B_{\mathrm{sym}, 6} \le 1.22901293, \quad
B_{\mathrm{sym}, 7} \le 1.21203216, \quad
B_{\mathrm{sym}, 10} \le 1.25898773.
$$

*Proof.* Identical to the standalone proof of Lemma 4.2 of [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) at $Q_0 = P_1 = 2{,}000{,}000$, $P_{\mathrm{tiny}} = 100$, $P_{\mathrm{mid}} = 1{,}000$, verifying that **every** analytic inequality holds uniformly across all $b \in \{3, 5, 6, 7, 10\}$ (in particular at the worst case $b = 10$):
1. **Exact finite sum ($q \le P_1$):** Since each $b \in \{3, 5, 6, 7, 10\}$ has exactly one odd prime factor $p_b \le P_1$, Step 1 verifies exact minimal $\operatorname{ord}_p(b)$ for all $148{,}931 = \pi(2{,}000{,}000) - 2$ odd primes $p \le P_1$ with $p \neq p_b$ and computes outward-up `sum_rsym_S / S`.
2. **Euler-product majorant $M_{1, b}(m) := \sum_{d \ge 1 \text{ sqf},\, \gcd(d, 2b) = 1,\, \operatorname{ord}_d(b) \le m} \frac{1}{\varphi_2(d)}$ with $Y_b(m) := 2 P_1 + 2 m^2$:**
   - For $1 \le m \le 2{,}500$ and $b \le 10$: $\frac{m(m+1)\log b}{2(P_1 - 2)\log P_1} \le \frac{2500 \cdot 2501 \cdot \log 10}{2 \cdot 1{,}999{,}998 \cdot \log(2\cdot 10^6)} < 0.249 < 20$ (strictly inside `exp_small_hi_S`'s domain $[0, 20]$).
   - Chebyshev–Mertens ([RS62, Theorems 8–10]): since $Y_b(m) \ge 4 \cdot 10^6$, $\vartheta(Y_b(m)) - \vartheta(P_1) > 0.85218\, P_1 + 1.86842\, m^2$; comparing against $\frac{m(m+1)}{2}\log b \le 1.15130\,(m^2 + m)$ gives $0.85218 \cdot 2 \cdot 10^6 + 0.71712\, m^2 - 1.15130\, m > 1.7 \cdot 10^6 > 0$ for all $m \ge 1$ and $b \le 10$. The Mertens factor is $< 1.0046 < 1.01$, and $C_M := \frac{2121}{1000\log P_1} B_{\mathrm{all}}$ obeys $M_{1, b}(m) \le C_M \log m$ for all $m > P_1$.
3. **Large-prime weight $g_{\mathrm{Ferm}, b}(m)$ for $m > P_1 = 2 \cdot 10^6$ and $b \le 10$:** Using the three divisibility branches ($s_0(m) = m, E_0(m) = \frac{m+2}{2}$; $s_1(m) = 2m, E_1(m) = \frac{2m+3}{3}$; $s_2(m) = 2m, E_2(m) = m$), we have $\frac{\log b}{\log P_1} \le \frac{\log 10}{\log(2 \cdot 10^6)} < 0.1588$, so in all three branches $1 + \frac{(N_b(m) - 1) s_j(m)}{a_0(m)} < 0.160 m < m$, whence $g_{\mathrm{Ferm}, b}(m) < \frac{1}{m - 1} + \frac{\log m}{m} < 1.069 \frac{\log m}{m} < \frac{8}{7}\frac{\log m}{m}$.
4. **Order-split summation by parts & 4-piece partition:** Under the growth hypothesis $w(m) = O(\frac{\log m}{m})$ (so $F(m) = O(1)$ in Piece 3 and $F(m) = O((\log m)^2)$ in Piece 4, ensuring $a_N \widetilde{M}_{\mathcal{D}}(N) \ll (\log N)^3 / N \to 0$), the order-split inequality `(4.7a)` of [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) and its three exact $m > P_1$ tail-integral charges apply verbatim together with $P_{\mathrm{mid}}^2 = 10^6 < 2 \cdot 10^6 = Q_0$ ($d_2 \ge 2$ exclusion in Piece 2b), certifying `B_sym_frac`. $\square$

---

### 4.3 Unified 1D (Odd-Base 1-Sided & Even-Base 2-Sided) De Bruijn Certificates and Closed-Form $H_d, M_d$

**Lemma 4.3 (1D De Bruijn Collatz–Wielandt Exceptional-Set Bounds for All Five Bases $b \in \{3, 5, 6, 7, 10\}$).**
*Put $\gamma := \frac{601}{1000} > \frac{3}{5}$ and $\mathcal{E}_b := \{\alpha \in (0, 1] : |x_L^{(b)}(\alpha)| > h_b\}$, where:*
- *Odd bases (1-sided certificate on $\{x_L^{(b)} > h_b\}$, doubled by exact reflection symmetry $x_L^{(b)}(\alpha + \frac{1}{2}) = -x_L^{(b)}(\alpha)$):*
  - $b = 3$: $m = 6$ ($729$ states), $t_+ = \frac{17}{10}$, $h_3 = \frac{813}{1000}$ ($\Lambda_{\mathrm{hi}} \le 2.05449795 < 2.05820452$);
  - $b = 5$: $m = 4$ ($625$ states), $t_+ = \frac{16}{5}$, $h_5 = \frac{863}{1000}$ ($\Lambda_{\mathrm{hi}} \le 5.99621765 < 6.01542987$);
  - $b = 7$: $m = 4$ ($2401$ states), $t_+ = \frac{24}{5}$, $h_7 = \frac{899}{1000}$ ($\Lambda_{\mathrm{hi}} \le 23.15428022 < 23.23612083$);
- *Even bases (2-sided certificates on BOTH $\{x_L^{(b)} > h_b\}$ AND $\{-x_L^{(b)} > h_b\}$):*
  - $b = 6$: $m = 4$ ($1296$ states), $h_6 = \frac{883}{1000}$: $+x_L^{(6)}$ at $t_+ = \frac{39}{10}$ ($\Lambda_{\mathrm{hi}} \le 10.61951882 < 10.66377580$) and $-x_L^{(6)}$ at $t_- = \frac{57}{10}$ ($\Lambda_{\mathrm{hi}} \le 47.66144211 < 52.26111309$);
  - $b = 10$: $m = 3$ ($1000$ states), $h_{10} = \frac{932}{1000} = \frac{233}{250}$: $+x_L^{(10)}$ at $t_+ = \frac{73}{10}$ ($\Lambda_{\mathrm{hi}} \le 224.45774087 < 225.82183758$) and $-x_L^{(10)}$ at $t_- = \frac{77}{10}$ ($\Lambda_{\mathrm{hi}} \le 324.37845894 < 327.84677803$).

*Then unconditionally, $\operatorname{meas}(\mathcal{E}_b) \ll_b b^{-\gamma L_b} \ll_b N^{-601/1000}(\log N)^3$ for all $b \in \{3, 5, 6, 7, 10\}$.*

*Proof.* Identical to Lemma 4.3 of [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) on the positive tail $\{x_L^{(b)} > h_b\}$; for even bases $b \in \{6, 10\}$, $N_{\mathrm{st}} = b^m$ is divisible by $4$ (so $x \in \{0, \frac{1}{4}, \frac{1}{2}, \frac{3}{4}, 1\}$ are exact grid endpoints with exact cosine values $+1, 0, -1, 0, +1$), and Step 2 of [`certify_signed_linnik_all_bases_exact_Q.py`](certify_signed_linnik_all_bases_exact_Q.py) additionally certifies the negative tail $\{-x_L^{(b)} > h_b\}$ using $\sup_{I(s)}(-\cos(2\pi x)) = \max_{\overline{I(s)}}(-\cos(2\pi x)) = -\min_{\overline{I(s)}} \cos(2\pi x)$ enclosed by $-\text{\texttt{cos\_lo[s + 1]}} / S_{\mathrm{HI}}$ on $[0, \frac{1}{2}]$ and $-\text{\texttt{cos\_lo[s]}} / S_{\mathrm{HI}}$ on $[\frac{1}{2}, 1]$ (with `exp_pos_bounds_hi` extended to domain $[0, 10]$ at $K = 80$, since $\frac{10}{81 - 10} = \frac{10}{71} < 2$ makes the $+2 t_{\mathrm{hi}}$ tail guard rigorous throughout $[-10, 10]$). $\square$

**Lemma 4.4 (Unified Exact Closed-Form Polynomial Maxima $H_d$ and $M_d$ for $d \in \{4, 5, 6\}$).**
*Let $d \in \{4, 5, 6\}$, put $k := d - 3 \in \{1, 2, 3\}$, and let $c \in (0, 1)$ and $h \in (0, 1]$ satisfy $u_{\mathrm{crit}} := \frac{k}{k + 2} c \le h^2$. Setting $P_d(x) := L_b^{-d} F_d(L_b x) = x^d - c x^{d - 2}$, we have $P_d(x)^2 = x^{2 d - 4}(x^2 - c)^2 = x^2 \phi_d(x^2)$ where $\phi_d(u) := u^k (u - c)^2$, and*
$$
H_d \;:=\; \max_{|x| \le h} \phi_d(x^2) \;=\; \max\!\bigl(\phi_d(u_{\mathrm{crit}}),\; \phi_d(h^2)\bigr),
\qquad
M_d \;:=\; \max_{|x| \le 1} \phi_d(x^2) \;=\; \max\!\bigl(\phi_d(u_{\mathrm{crit}}),\; (1 - c)^2\bigr).
\tag{4.4}
$$

*Proof.* Differentiating gives $\phi_d'(u) = u^{k - 1}(u - c)\bigl[(k + 2) u - k c\bigr]$, whose unique local maximum on $[0, \infty)$ is $u = u_{\mathrm{crit}} \in (0, h^2]$, while $\phi_d(0) = \phi_d(c) = 0$. Hence $\max_{u \in [0, R]} \phi_d(u) = \max(\phi_d(u_{\mathrm{crit}}), \phi_d(R))$ for every $R \ge u_{\mathrm{crit}}$. Taking $R = h^2$ and $R = 1$ proves `(4.4)`. $\square$

---

### 4.4 Circle-Method Assembly and Proofs of Theorems 1, 2, and 3

Fix any sufficiently small $\varepsilon > 0$ and use the **same** Pintz–Ruzsa arcs $\mathfrak{M}_{\varepsilon, N}, \mathfrak{m}_{\varepsilon, N}$ across all three pieces of $\mathcal{I}_d(c) = \mathcal{I}_{d, \mathfrak{M}_{\varepsilon, N}}(c) + \mathcal{I}_{d, \mathfrak{m}_{\varepsilon, N} \cap \mathcal{E}_b}(c) + \mathcal{I}_{d, \mathfrak{m}_{\varepsilon, N} \setminus \mathcal{E}_b}(c)$ ($d \in \{4, 5, 6\}$):
1. **Major arcs:** Put $A_{\mathrm{tail}, b} := (B_{\mathrm{sym}, b} - 1) - \sum_{3 \le q \le 300 \text{ sqf},\, \gcd(q, 2 b) = 1} A_{\mathrm{sym}, b}^{(2)}(q) \ge 0$. By **(P1)**, Lemma 4.1(1),(3), Lemma 4.2, and Lemma 4.4 (with $Q_{\mathrm{fin}} = 300$, exact Ramanujan-convolution Gram moments across all $90, 100, 106, 90, 100$ eligible odd squarefree moduli for $b = 3, 5, 7, 6, 10$, exact hand-computed cross-checks at $q = 5$ for $b \in \{3, 6\}$ and $q = 3$ for $b \in \{5, 7, 10\}$, and per-modulus PSD verification $\mathcal{Q}_{d, q} := A_{\mathrm{sym}, b}^{(2 d)}(q) - 2 c A_{\mathrm{sym}, b}^{(2 d - 2)}(q) + c^2 A_{\mathrm{sym}, b}^{(2 d - 4)}(q) \ge 0$),
   $$
   \limsup_{N \to \infty} \frac{\mathcal{I}_{d, \mathfrak{M}_{\varepsilon, N}}(c)}{N L_b^{2 d}}
   \;\le\; \frac{2 p_b}{p_b - 1}\!\left((1 - c)^2 + \sum_{\substack{3 \le q \le 300 \text{ sqf} \\ \gcd(q, 2 b) = 1}} \mathcal{Q}_{d, q} + M_d\, A_{\mathrm{tail}, b}\right) + O_b(\varepsilon) \;=:\; \mathrm{Maj}_d + O_b(\varepsilon).
   $$
2. **Exceptional minor arcs:** By **(P2)** and Lemma 4.3,
   $$
   \mathcal{I}_{d, \mathfrak{m}_{\varepsilon, N} \cap \mathcal{E}_b}(c)
   \;\ll_b\; L_b^{2 d} \cdot N^{8/5}(\log N)^8 \cdot N^{-601/1000}(\log N)^3
   \;\ll_b\; N^{1 - 1/1000} (\log N)^{2 d + 11} \;=\; o(N L_b^{2 d}).
   $$
3. **Main minor arcs:** Let $\log_{\mathrm{hi}} b := \text{\texttt{lnb\_hi\_hi}} / S_{\mathrm{HI}} \ge \log b$ denote the outward-up exact rational upper enclosure returned by `log_rat_bounds_hi(b, 1)`. On $\mathfrak{m}_{\varepsilon, N} \setminus \mathcal{E}_b$, Lemma 4.4 gives $F_d(G_{\mathrm{sym}, b}(\alpha))^2 \le H_d\, L_b^{2 d - 2} G_{\mathrm{sym}, b}(\alpha)^2$; extending back to $\mathfrak{m}_{\varepsilon, N}$ and applying **(P1)**, **(P3)** (with $C_{1, \mathrm{eff}} := C_1 + 10^{-4} > C_1$), Lemma 4.1(2),(3), and Lemma 4.2 yields
   $$
   \limsup_{N \to \infty} \frac{\mathcal{I}_{d, \mathfrak{m}_{\varepsilon, N} \setminus \mathcal{E}_b}(c)}{N L_b^{2 d}}
   \;\le\; H_d \left(\frac{(1 - \delta_M)\log_{\mathrm{hi}} b}{2} + \frac{C_{1, \mathrm{eff}} - 2}{2}\,\frac{2 p_b}{p_b - 1}\, B_{\mathrm{sym}, b}\right) + O_b(\varepsilon).
   $$
4. **Sending $\varepsilon \downarrow 0$ and certifier verification:** Adding the three estimates on the **same** arcs gives $\limsup_{N \to \infty} \mathcal{I}_d(c) / (N L_b^{2 d}) \le I_{d, \mathrm{ub}}(c) + O_b(\varepsilon)$ for the arc-independent total integral $\mathcal{I}_d(c)$; letting $\varepsilon \downarrow 0$ removes $O_b(\varepsilon)$. Substituting into Lemma 3.1(2)–(3) proves Theorems 1 and 2, and substituting into Lemma 3.1(4) (which uses the identical bounds on $\mathcal{I}_d'(c)$ for $S'$, and excludes $p_1 = p_2$ with error $o(N L_b^K)$) proves Theorem 3. Executing [`certify_signed_linnik_all_bases_exact_Q.py`](certify_signed_linnik_all_bases_exact_Q.py) under `python -B -W error -O` (SHA-256 `F773F884F008AABE162DDED6363A8AB9E11C8DBEDA8EFC9196F9CA808C509657`, AST `0` float literals / `0` `float` names / `0` `assert` / `0` `/`, exit code `0`, wall time $\approx 390\text{s}$) certifies all 22 locked strict inequalities stated in Theorems 1 and 2 (absorbing the $o(1)$ error for all sufficiently large $N$). $\blacksquare$

---

## Primary Literature References

- **[Dav00]** H. Davenport, *Multiplicative Number Theory*, 3rd ed. (revised by H. L. Montgomery), Springer GTM **74** (2000), Ch. 25.
- **[JT26]** D. R. Johnston and T. S. Trudgian, *An update on the Linnik–Goldbach problem*, `arXiv:2605.17825v2` (2026; to appear in *Acta Arithmetica*).
- **[LL26]** H. Li and Z. Liu, *6 powers of 2 in the Linnik–Goldbach problem*, `arXiv:2610.15784` (2026).
- **[PR20]** J. Pintz and I. Z. Ruzsa, *On Linnik's approximation to Goldbach's problem, II*, Acta Math. Hungar. **161** (2020), 569–582.
- **[RS62]** J. B. Rosser and L. Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. **6** (1962), 64–94.
- **[Vin37]** I. M. Vinogradov, *Representation of an odd number as a sum of three primes*, Dokl. Akad. Nauk SSSR **15** (1937), 291–294.
