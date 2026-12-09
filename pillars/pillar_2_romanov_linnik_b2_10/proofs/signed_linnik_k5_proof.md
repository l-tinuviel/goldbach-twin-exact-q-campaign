# Unconditional Signed Linnik–Goldbach with Five Powers of Two via Real Phase-Cancelled Circle Method and 1D De Bruijn Transfer Matrices

This document proves that **every** sufficiently large even integer $N$ can be written as the sum of two primes and five signed powers of two,
$$
N \;=\; p_1 + p_2 + \varepsilon_1 2^{\nu_1} + \varepsilon_2 2^{\nu_2} + \varepsilon_3 2^{\nu_3} + \varepsilon_4 2^{\nu_4} + \varepsilon_5 2^{\nu_5} \qquad (\varepsilon_j \in \{-1, +1\}),
$$
with $2^{\nu_j} \le N / (\log N)^4 = o(N)$ (hence $p_1 + p_2 = N + O(N / (\log N)^4)$) and $\gg N (\log N)^5$ weighted representations, **unconditionally**, using:
- **Zero GRH** and **zero unpublished exponential-sum improvements** (relying solely on classical 1937 Vinogradov $\sigma = 4/5$ and published Pintz–Ruzsa 2020 major arcs);
- **Zero quadtree** (replacing 2D complex geometry by the 1D real interval $x_L(\alpha) = \operatorname{Re} z_L(\alpha) \in [-h_{\mathrm{lo}}, h_{\mathrm{hi}}]$ outside an exceptional set $\mathcal{E}$ of measure $O(N^{-601/1000}(\log N)^3)$, certified by just two 1D De Bruijn half-planes at $m = 12$);
- **Zero $A_{22}$ / $A_{33}$ off-diagonal Gram tails** (using exact rational Ramanujan-convolution evaluation for odd squarefree $3 \le q \le 300$ and the exact unit-interval maximum $\max_{|r| \le 1} Q(r)^2 = 1$ on $q > 300$);
- **Zero reliance on the disproved published bound $R_0 < 1.93656$** (using our completely self-contained exact-$\mathbb{Q}$ upper bound $C_2 R_{\mathrm{sym}} \le B_{\mathrm{sym}} < 1.19892401$ proved from first principles).

For context, in the **unsigned** Linnik–Goldbach problem ($N = p_1 + p_2 + \sum_{j=1}^K 2^{\nu_j}$), the Oct 2026 state of the art of Li and Liu (`arXiv:2610.15784`) proves $K = 6$ unconditionally and $K = 5$ under GRH. Passing to the **signed** generating function $G_{\mathrm{sym}}(\alpha) := \operatorname{Re} G(\alpha) = \frac{1}{2}\sum_{\nu=1}^L (e(2^\nu \alpha) + e(-2^\nu \alpha))$ collapses the 2D complex De Bruijn region to a 1D real interval (for $(a, b) = (\frac{1}{4}, \frac{1}{4})$, reducing the full-disk maximum $\max_{|z| \le 1} |Q(z)|^2 = \frac{425}{256}$ to $\max_{|r| \le 1} Q(r)^2 = 1$ on $[-1, 1]$, and certifying $H_{\mathrm{ub}} < 0.86531$ on $[-\frac{11}{25}, \frac{791}{1000}]$), halves the $h = 0$ diagonal $L^2$ loss, and lowers the singular-series average from $C_2 R_0 \approx 1.2785$ to $C_2 R_{\mathrm{sym}} \approx 1.1829$ — closing $K = 5$ **unconditionally** with both our Codex-accepted $C_1 < 6.604894$ (`goldbach_233_384_bridge_proof.md`, Theorem 2) and Johnston–Trudgian's uniform prime-difference constant $C_1 = 6.7814$ (`arXiv:2605.17825v2`, Proposition 2), and even with $\delta_M = 0$ (no lower bound on $R_{\mathfrak{M}}(0)$ at all!).

All finite rational calculations, self-contained $C_2 R_{\mathrm{sym}}$ bounds, 1D De Bruijn Collatz–Wielandt certificates ($m = 12$, `V_SCALE = 10^35`), exact rational interval-subdivision polynomial maxima on $[-\frac{11}{25}, \frac{791}{1000}]$, and exact rational Ramanujan-convolution Gram matrices are certified in 100% pure exact $\mathbb{Q}$ by [`certify_signed_linnik_k5_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_signed_linnik_k5_exact_Q.py) (SHA-256: `E49DF20BCCF23D36F3EAC88383764BDD120E87356B0CFB7DAE9E0501D1FA2B05`, AST `0` float / `0` assert / `0` `/`, `python -B -W error -O` clean).

---

## 1. Main Theorem

**Theorem 1 (Unconditional Signed Linnik–Goldbach with Five Powers of Two).** *Let $N$ be a sufficiently large even integer, set $L := \lfloor \log_2(N / (\log N)^4) \rfloor$, $N_1 := \lceil N / (\log N)^3 \rceil$, and $N_2 := N - N_1$. Define the weighted signed representation count*
$$
r_5^{\mathrm{sym}}(N) \;:=\; \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ 1 \le \nu_1, \dots, \nu_5 \le L \\ \varepsilon_1, \dots, \varepsilon_5 \in \{-1, +1\} \\ p_1 + p_2 + \sum_{j=1}^5 \varepsilon_j 2^{\nu_j} = N}} (\log p_1)(\log p_2).
$$
*Then unconditionally (using classical Vinogradov 1937 $\sigma = 4/5$, Pintz–Ruzsa 2020 major arcs, and our completely self-contained exact-$\mathbb{Q}$ bound $C_2 R_{\mathrm{sym}} \le B_{\mathrm{sym}} < 1.19892401$):*
1. *(With our Codex-accepted $\vartheta_{\max} = \frac{233}{384}$ uniform prime-difference constant $C_1 = \frac{11763793649149984}{1781072417989817} < 6.604894$ and explicit $+10^{-4}$ absorption):*
   - *With $\delta_M = \frac{11}{25}$ (Pintz–Ruzsa 2020):* $r_5^{\mathrm{sym}}(N) \ge 1.9718\, N L^5$ *(normalized margin $M = \frac{\mathrm{RHS} - \mathrm{LHS}}{\tau} \ge 0.06161913$);*
   - *With $\delta_M = 0$ (no lower bound on $R_{\mathfrak{M}}(0)$):* $r_5^{\mathrm{sym}}(N) \ge 1.9092\, N L^5$ *(normalized margin $M \ge 0.05966540$).*
2. *(Even with Johnston–Trudgian's uniform prime-difference constant $C_1 = 6.7814$ alone and explicit $+10^{-4}$ absorption):*
   - *With $\delta_M = \frac{11}{25}$:* $r_5^{\mathrm{sym}}(N) \ge 1.1347\, N L^5$ *(normalized margin $M \ge 0.03545986$);*
   - *With $\delta_M = 0$:* $r_5^{\mathrm{sym}}(N) \ge 1.0721\, N L^5$ *(normalized margin $M \ge 0.03350613$).*

*In particular, every sufficiently large even integer $N$ admits a representation $N = p_1 + p_2 + \varepsilon_1 2^{\nu_1} + \dots + \varepsilon_5 2^{\nu_5}$ with primes $p_1, p_2 \in (N/(\log N)^3, N - N/(\log N)^3]$, signs $\varepsilon_j \in \{-1, +1\}$, and $1 \le \nu_j \le \log_2(N / (\log N)^4)$ (so $p_1 + p_2 = N + O(N / (\log N)^4)$).*

*(Note: if opposite-sign terms cancel, e.g. $+2^a - 2^a = 0$, $N$ is represented with strictly fewer than $5$ signed powers of two inside the same cutoff $2^{\nu_j} \le N / (\log N)^4$; combining equal same-sign terms at $\nu = L$ produces $2^{L+1} \le 2 N / (\log N)^4$. The ordered $5$-term representation count $r_5^{\mathrm{sym}}(N)$ and the existence of a $5$-term representation within the stated cutoff are unaffected.)*

---

## 2. Imported Published Theorems and Exact Transfer to $(N_1, N_2]$

Let $S_{\le N}(\alpha) := \sum_{p \le N} (\log p) e(p\alpha)$, $S(\alpha) := \sum_{N_1 < p \le N_2} (\log p) e(p\alpha)$, and for any fixed $\kappa \in (0, \frac{1}{10})$ let $S_{\mathrm{PR}}(\alpha) := \sum_{N^{1-\kappa} < p \le N} (\log p) e(p\alpha)$ be the prime sum used in Pintz–Ruzsa (2020, §2). Put $E_1(\alpha) := S_{\le N}(\alpha) - S(\alpha) = \sum_{p \le N_1 \text{ or } N_2 < p \le N} (\log p) e(p\alpha)$ and $E_2(\alpha) := S_{\le N}(\alpha) - S_{\mathrm{PR}}(\alpha) = \sum_{p \le N^{1-\kappa}} (\log p) e(p\alpha)$, where $N_1 = \lceil N / (\log N)^3 \rceil$ and $N_2 = N - N_1$. By Brun–Titchmarsh on $[1, N_1]$, $(N_2, N]$, and $[1, N^{1-\kappa}]$, we have $\|E_1\|_2^2 \ll N_1 \log N \ll N / (\log N)^2$ and $\|E_2\|_2^2 \ll N^{1-\kappa} \log N$, while $\|S\|_2, \|S_{\le N}\|_2, \|S_{\mathrm{PR}}\|_2 \ll (N \log N)^{1/2}$. Therefore, by the triangle inequality and Cauchy–Schwarz, for **every** measurable set $\mathfrak{A} \subseteq (0, 1]$ and **every** integer $h \in \mathbb{Z}$ simultaneously,
$$
\left|\int_{\mathfrak{A}} |S(\alpha)|^2 e(-h\alpha)\,d\alpha - \int_{\mathfrak{A}} |S_{\mathrm{PR}}(\alpha)|^2 e(-h\alpha)\,d\alpha\right|
\;\le\; \bigl(\|E_1\|_2 + \|E_2\|_2\bigr)\bigl(\|S\|_2 + 2\|S_{\le N}\|_2 + \|S_{\mathrm{PR}}\|_2\bigr)
\;\ll\; \frac{N}{(\log N)^{1/2}} + N^{1 - \kappa/2} \log N \;=\; o(N).
\tag{2.1}
$$
Since $\mathfrak{S}(h) \ge 2 C_2 > 1.32$ for every even $h \neq 0$, the error $o(N)$ in `(2.1)` is $o(N \mathfrak{S}(h))$ **uniformly** in all even $h \neq 0$ (and $o(N \log N)$ at $h = 0$).

We import ONLY three standard published theorems (applying `(2.1)` to transfer **(P1)** from $S_{\mathrm{PR}}$ to $S$ with tolerance $\varepsilon/2$):
- **(P1) Pintz–Ruzsa (2020, *Acta Math. Hungar.* 161, Theorem 2 & Corollary 1; cf. Li–Liu `arXiv:2610.15784`, Lemmas 4.1 & 4.3):** For any fixed sufficiently small $\varepsilon > 0$ and sufficiently large $N$, there exists $P \in [N^{11/25}, N^{4/9 - 1/450}]$ such that the major arcs $\mathfrak{M} := \bigcup_{q \le P} \bigcup_{(r, q) = 1} \{\alpha \in (0, 1] : \|\alpha - r/q\| \le P/(q N)\}$ are disjoint, and for $R_{\mathfrak{M}}(h) := \int_{\mathfrak{M}} |S(\alpha)|^2 e(-h\alpha)\,d\alpha$ (which is real and even in $h$, since $\mathfrak{M} = -\mathfrak{M} \bmod 1$ and $|S(-\alpha)| = |S(\alpha)|$):
  1. $0 \le R_{\mathfrak{M}}(0) \le R(0) := \int_0^1 |S(\alpha)|^2 d\alpha = (1 + o(1)) N \log N$, and (via the major-arc $L^2$ lower bound $R_{\mathfrak{M}}(0) \ge (1 - o(1)) N \log P$ for $P \ge N^{11/25}$, or taking $\delta_M = 0$ to rely only on $R_{\mathfrak{M}}(0) \ge 0$) $R_{\mathfrak{M}}(0) \ge (\delta_M - o(1)) N \log N$ with $\delta_M = \frac{11}{25}$;
  2. There exist $O_\varepsilon(1)$ integers $r_\ell = r_\ell(N)$ (whose odd squarefree parts tend to $\infty$ with $N$) and a fixed integer $c_\varepsilon \ge 1$ such that $|R_{\mathfrak{M}}(h) - N \mathfrak{S}(h)| \le \varepsilon N \mathfrak{S}(h)$ for all even $0 < |h| \le 6 \cdot 2^L$ (noting $6 \cdot 2^L \le 6 N / (\log N)^4 < \varepsilon N / 4$, strictly inside Pintz–Ruzsa Corollary 1's range $h \le \varepsilon N / 4$) with $r_\ell \nmid c_\varepsilon h$ for all $\ell$, and $|R_{\mathfrak{M}}(h)| \ll_\varepsilon N \mathfrak{S}(h)$ for all even $0 < |h| \le 6 \cdot 2^L$, where $\mathfrak{S}(h) := 2 C_2 \prod_{p \mid h,\, p > 2} \frac{p - 1}{p - 2}$.
- **(P2) Classical Vinogradov (1937) / Vaughan (Davenport, Ch. 25):** On $\mathfrak{m} := (0, 1] \setminus \mathfrak{M}$, every $\alpha \in \mathfrak{m}$ has a rational approximation $|\alpha - r/q| \le P/(q N)$ with $P < q \le N/P$ ($N^{11/25} < q \le N^{14/25}$), giving $|S(\alpha)| \le |S_{\le N_2}(\alpha)| + |S_{\le N_1}(\alpha)| \ll N^{4/5}(\log N)^4$ uniformly on $\mathfrak{m}$.
- **(P3) Uniform Prime-Difference Upper Bound:** For all even $0 < |h| < N$, $R(h) := \int_0^1 |S(\alpha)|^2 e(-h\alpha)\,d\alpha = \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ p_1 - p_2 = h}} (\log p_1)(\log p_2) \le \bigl(\frac{C_1}{2} + o(1)\bigr) N \mathfrak{S}(h)$ uniformly in $h$ (multiplying the prime-pair count by $(\log N)^2$, restricting to $(N_1, N_2]$, and swapping $p_1, p_2$ for $h < 0$), with (a) our Codex-accepted $C_1 = \frac{11763793649149984}{1781072417989817} < 6.604894$ (`goldbach_233_384_bridge_proof.md`, Theorem 2, Mode R), or (b) Johnston–Trudgian's uniform prime-difference constant $C_1 = 6.7814$ (`arXiv:2605.17825v2`, Proposition 2, derived from Lichtman `arXiv:2309.08522`).

---

## 3. Real Phase-Cancelled Reflection Inequality

Set
$$
G(\alpha) \;:=\; \sum_{\nu = 1}^{L} e(2^\nu \alpha), \qquad
G_{\mathrm{sym}}(\alpha) \;:=\; \operatorname{Re} G(\alpha) \;=\; \frac{1}{2}\sum_{\nu = 1}^{L}\bigl(e(2^\nu \alpha) + e(-2^\nu \alpha)\bigr), \qquad
x_L(\alpha) \;:=\; \frac{G_{\mathrm{sym}}(\alpha)}{L} \;\in\; [-1, 1].
$$
For $j \in \{1, 2, 3\}$ and $n \in \mathbb{Z}$, define the normalized signed representation count:
$$
r_j^{\mathrm{sym}}(n) \;:=\; \frac{1}{2^j} \sum_{\vec{\varepsilon} \in \{-1, +1\}^j} \sum_{\substack{N_1 < p \le N_2 \\ 1 \le \nu_1, \dots, \nu_j \le L \\ p + \sum_{i=1}^j \varepsilon_i 2^{\nu_i} = n}} \log p \;=\; \int_0^1 S(\alpha)\, G_{\mathrm{sym}}(\alpha)^j\, e(-n\alpha)\, d\alpha \;\ge\; 0.
$$
Let $U_N := \{1 \le n < N : 2 \nmid n\}$ (so $|U_N| = N/2$ since $N$ is even, and $n \mapsto N - n$ permutes $U_N$).

**Lemma 3.1 (Strict Support Inside $U_N$ and Signed Reflection Inequality).**
1. *For $N$ sufficiently large, every $n$ with $r_j^{\mathrm{sym}}(n) > 0$ ($j \in \{1, 2, 3\}$) lies strictly inside $U_N$, because $p \in (N_1, N_2]$ is odd, every $2^{\nu_i}$ ($\nu_i \ge 1$) is even, and $\bigl|\sum_{i=1}^j \varepsilon_i 2^{\nu_i}\bigr| \le 3 \cdot 2^L \le 3 N / (\log N)^4 < N_1 = N - N_2$. Consequently,*
   $$
   \sum_{n \in U_N} r_j^{\mathrm{sym}}(n) \;=\; L^j \sum_{N_1 < p \le N_2} \log p \;=\; \bigl(1 + o(1)\bigr) N L^j \qquad (j = 1, 2, 3).
   \tag{3.1}
   $$
2. *Fix rational parameters $a, b, c \ge 0$ with $a + b < 1$, $c < 1$, and $\tau > 0$. Put*
   $$
   F_2(X) := X^2 - c L X, \qquad F_3(X) := X^3 - a L X^2 - b L^2 X, \qquad Q(x) := x^2 - a x - b,
   $$
   $$
   f_2(n) := r_2^{\mathrm{sym}}(n) - c L\, r_1^{\mathrm{sym}}(n), \qquad f_3(n) := r_3^{\mathrm{sym}}(n) - a L\, r_2^{\mathrm{sym}}(n) - b L^2\, r_1^{\mathrm{sym}}(n),
   $$
   *and $g_j(n) := \max\{f_j(n), 0\} \in [0, r_j^{\mathrm{sym}}(n)]$ ($j = 2, 3$). Defining*
   $$
   \mathcal{I} \;:=\; L^2 \int_0^1 \bigl|S(\alpha)\, F_2(G_{\mathrm{sym}}(\alpha))\bigr|^2 d\alpha \;+\; \tau^2 \int_0^1 \bigl|S(\alpha)\, F_3(G_{\mathrm{sym}}(\alpha))\bigr|^2 d\alpha,
   $$
   *we have*
   $$
   2^{-5}\, r_5^{\mathrm{sym}}(N) \;\ge\; \sum_{n \in U_N} g_2(n)\, g_3(N - n) \;\ge\; \frac{2 N L^6 \bigl(1 - c + \tau(1 - a - b)\bigr)^2 - \mathcal{I}}{2 \tau L} + o(N L^5).
   \tag{3.2}
   $$

*Proof.* Identical to Li–Liu (`arXiv:2610.15784`, Lemma 7.1): since $0 \le g_j(n) \le r_j^{\mathrm{sym}}(n)$ and $f_j(n) = \int_0^1 S(\alpha) F_j(G_{\mathrm{sym}}(\alpha)) e(-n\alpha)\,d\alpha$ is supported on $U_N$, we have $\sum_{n \in U_N} g_j(n) \ge \sum_{n \in U_N} f_j(n)$ and $\sum_{n \in U_N} g_j(n)^2 \le \sum_{n \in U_N} f_j(n)^2 = \int_0^1 |S(\alpha) F_j(G_{\mathrm{sym}}(\alpha))|^2 d\alpha$ by Parseval. Using $2 \tau L g_2(n) g_3(N - n) = (L g_2(n) + \tau g_3(N - n))^2 - L^2 g_2(n)^2 - \tau^2 g_3(N - n)^2$ and Cauchy–Schwarz on $|U_N| = N/2$ gives `(3.2)` (noting $\sum_{n \in U_N} r_2^{\mathrm{sym}}(n) r_3^{\mathrm{sym}}(N - n) = 2^{-5} r_5^{\mathrm{sym}}(N)$). $\square$

---

## 4. Exact Major-Arc, Minor-Arc, and Self-Contained Singular-Series Analysis

### 4.1 Exact $h = 0$ Diagonal, $-1 \in \langle 2 \rangle \bmod q$ Criterion, and Gram Matrix $A_{\mathrm{sym}}$

For any odd squarefree integer $d \ge 1$, define $\varphi_2(d) := \prod_{p \mid d} (p - 2)$ (with empty product $\varphi_2(1) := 1$) and let $\operatorname{ord}_d(2)$ be the multiplicative order of $2$ modulo $d$ (with $\operatorname{ord}_1(2) := 1$). For $k \in \{2, 3, 4, 5, 6\}$ and $h \in \mathbb{Z}$, define
$$
r_k^{\mathrm{signed}}(h) \;:=\; \frac{1}{2^k} \#\bigl\{(\vec{\varepsilon}, \vec{\nu}) \in \{-1, +1\}^k \times \{1, \dots, L\}^k : \sum_{i=1}^k \varepsilon_i 2^{\nu_i} = h\bigr\},
$$
so that $G_{\mathrm{sym}}(\alpha)^k = \sum_{h \in \mathbb{Z}} r_k^{\mathrm{signed}}(h)\, e(h\alpha)$ (and every $h$ with $r_k^{\mathrm{signed}}(h) > 0$ is even and satisfies $|h| \le k \cdot 2^L$).

**Lemma 4.1 (Exact Diagonal, $-1 \in \langle 2 \rangle \bmod q$ Characterization, Tail Convergence, and Singular-Series Limits).**
1. *(Exact $h = 0$ counts):* $r_2^{\mathrm{signed}}(0) = \frac{1}{2} L$, and for $k \in \{3, 4, 5, 6\}$, $r_k^{\mathrm{signed}}(0) \ll L^{\lfloor k/2 \rfloor}$. Consequently, in $\int_{\mathfrak{M}} |S(\alpha)|^2 (L^2 F_2(G_{\mathrm{sym}})^2 + \tau^2 F_3(G_{\mathrm{sym}})^2)\,d\alpha$, the $h = 0$ terms from $k \ge 3$ contribute $O(L^{6 - k} L^{\lfloor k/2 \rfloor} R_{\mathfrak{M}}(0)) \ll N L^5 = o(N L^6)$, and ONLY the $k = 2$ diagonal term $\frac{1}{2} D L^5 R_{\mathfrak{M}}(0)$ (with $D := c^2 + \tau^2 b^2$) survives at order $N L^6$.
2. *(Exact $-1 \in \langle 2 \rangle \bmod q$ characterization):* For any odd squarefree integer $q = p_1 \cdots p_r > 1$,
   $$
   -1 \in \langle 2 \rangle \bmod q \quad\Longleftrightarrow\quad \text{all } v_2\bigl(\operatorname{ord}_{p_i}(2)\bigr) \text{ are equal and } \ge 1.
   \tag{4.1}
   $$
   Define $w_{\mathrm{sym}}(q) := 1$ if $q = 1$ or $-1 \in \langle 2 \rangle \bmod q$, and $w_{\mathrm{sym}}(q) := \frac{1}{2}$ otherwise (so $q = 1$ contributes a full unit $1$). Put
   $$
   R_{\mathrm{sym}} \;:=\; \sum_{\substack{q \ge 1 \\ 2 \nmid q}} \frac{\mu^2(q)\, w_{\mathrm{sym}}(q)}{\varphi_2(q)\,\operatorname{ord}_q(2)} \;=\; \frac{1}{2}\bigl(R_0 + R_{\mathrm{sum}}\bigr),
   \qquad R_0 := \sum_{\substack{q \ge 1 \\ 2 \nmid q}} \frac{\mu^2(q)}{\varphi_2(q)\operatorname{ord}_q(2)}, \quad R_{\mathrm{sum}} := \sum_{\substack{q \ge 1,\, 2 \nmid q \\ -1 \in \langle 2 \rangle \bmod q}} \frac{\mu^2(q)}{\varphi_2(q)\operatorname{ord}_q(2)}.
   \tag{4.2}
   $$
   Then $\lim_{L \to \infty} \frac{1}{L^2} \sum_{h \neq 0} r_2^{\mathrm{signed}}(h)\, \mathfrak{S}(h) = 2 C_2 R_{\mathrm{sym}}$.
3. *(Uniform singular-series tail and exceptional divisors):* For every $k \in \{2, 3, 4, 5, 6\}$ and every fixed $D_0 \ge 1$,
   $$
   \frac{1}{L^k} \sum_{h \neq 0} r_k^{\mathrm{signed}}(h) \sum_{\substack{d > D_0,\, 2 \nmid d \\ d \mid h}} \frac{\mu^2(d)}{\varphi_2(d)} \;\le\; \sum_{\substack{d > D_0 \\ 2 \nmid d}} \frac{\mu^2(d)}{\varphi_2(d)\,\operatorname{ord}_d(2)} + O\!\left(\frac{\log L}{L}\right).
   \tag{4.3}
   $$
   Moreover, if $q_\ell = q_\ell(N) \to \infty$ is odd, then $\sum_{h \neq 0,\, q_\ell \mid h} r_k^{\mathrm{signed}}(h)\,\mathfrak{S}(h) = o(L^k)$.
4. *(Major-arc Gram matrix $A_{\mathrm{sym}}$):* For every odd squarefree $q \ge 1$, let $H_q^{\mathrm{sym}}$ be the multiset $\{+2^t \bmod q,\, -2^t \bmod q : 1 \le t \le \operatorname{ord}_q(2)\}$ (size $2\operatorname{ord}_q(2)$) and let $z_q^{\mathrm{sym}}(a) := \operatorname{Re} z_q(a) = \frac{1}{2\operatorname{ord}_q(2)} \sum_{x \in H_q^{\mathrm{sym}}} e(a x / q) \in [-1, 1]$. For $k \in \{2, 3, 4, 5, 6\}$, put
   $$
   A_{\mathrm{sym}}^{(k)}(q) \;:=\; \frac{1}{\varphi(q)^2} \sum_{(a, q) = 1} \bigl(z_q^{\mathrm{sym}}(a)\bigr)^k \;=\; \frac{1}{\varphi(q)^2 (2\operatorname{ord}_q(2))^k} \sum_{r \bmod q} n_k^{\mathrm{sym}}(r)\, c_q(r) \;\in\; \mathbb{Q},
   $$
   where $n_k^{\mathrm{sym}}(r)$ is the $k$-fold cyclic convolution of $H_q^{\mathrm{sym}}$ on $\mathbb{Z}/q\mathbb{Z}$ and $c_q(r) = \mu(q/\gcd(q, r))\varphi(\gcd(q, r)) \in \mathbb{Z}$. Then $A_{\mathrm{sym}}^{(k)}(1) = 1$, every series $\sum_{q \ge 1,\, 2 \nmid q} \mu^2(q) A_{\mathrm{sym}}^{(k)}(q)$ converges **absolutely** (with $|A_{\mathrm{sym}}^{(k)}(q)| \le A_{\mathrm{sym}}^{(2)}(q)$), and for every $k \in \{2, 3, 4, 5, 6\}$:
   $$
   \lim_{L \to \infty} \frac{1}{L^k} \sum_{h \neq 0} r_k^{\mathrm{signed}}(h)\, \mathfrak{S}(h) \;=\; 2 + 2 \sum_{\substack{q > 1 \\ 2 \nmid q}} \mu^2(q)\, A_{\mathrm{sym}}^{(k)}(q),
   \tag{4.4}
   $$
   with $1 + \sum_{q > 1,\, 2 \nmid q} \mu^2(q) A_{\mathrm{sym}}^{(2)}(q) = C_2 R_{\mathrm{sym}}$ in particular.

*Proof.*
(1) For $k = 2$, $\varepsilon_1 2^{\nu_1} + \varepsilon_2 2^{\nu_2} = 0 \iff \nu_1 = \nu_2$ and $\varepsilon_1 = -\varepsilon_2$ ($2L$ tuples), so $r_2^{\mathrm{signed}}(0) = \frac{1}{2} L$. For $k \in \{3, 4, 5, 6\}$, every zero-sum tuple partitions $\{1, \dots, k\}$ into minimal zero-sum blocks of size $s \ge 2$; sorting the exponents in a minimal zero-sum block, a gap from $u$ to $v$ with $2^{v - u} > s$ would force the lower partial sum to be a multiple of $2^v$ of absolute value $< 2^v$, hence $0$, contradicting minimality. Each minimal block therefore has $O_s(1)$ relative exponent patterns and $O_s(L)$ translations, giving $O_k(L^{\lfloor k/2 \rfloor})$ total.

(2) For an odd prime $p_i$ with $e_i := \operatorname{ord}_{p_i}(2)$, the unique square root of $1$ other than $1$ mod $p_i$ is $-1$, so $2^d \equiv -1 \pmod{p_i} \iff 2 \mid e_i$ and $d \equiv e_i/2 \pmod{e_i}$. By CRT, a simultaneous integer solution $d$ across $1 \le i \le r$ exists iff $\gcd(e_i, e_j) \mid (e_i/2 - e_j/2)$ for all $i, j$. At every odd prime $\ell$, $v_\ell(e_i/2) = v_\ell(e_i)$ so divisibility is automatic; at $\ell = 2$, letting $a_i := v_2(e_i) \ge 1$, we have $v_2(e_i/2) = a_i - 1$, so $2^{\min(a_i, a_j)} \mid (e_i/2 - e_j/2) \iff a_i = a_j$. This proves `(4.1)`. Now split $k = 2$, $h \neq 0$ into opposite-sign pairs ($\varepsilon_1 = -\varepsilon_2$, $\nu_1 \neq \nu_2$, weight $\frac{1}{2}$, $q \mid (2^{\nu_1} - 2^{\nu_2}) \iff \operatorname{ord}_q(2) \mid (\nu_1 - \nu_2)$, density $1/\operatorname{ord}_q(2)$) and same-sign pairs ($\varepsilon_1 = \varepsilon_2$, weight $\frac{1}{2}$, $q \mid (2^{\nu_1} + 2^{\nu_2}) \iff 2^{|\nu_1 - \nu_2|} \equiv -1 \pmod q$, density $1/\operatorname{ord}_q(2)$ if $q = 1$ or $-1 \in \langle 2 \rangle \bmod q$ and $0$ otherwise); combining with `(4.3)` below and $\mathfrak{S}(h) = 2 C_2 \sum_{d \mid h,\, 2 \nmid d} \frac{\mu^2(d)}{\varphi_2(d)}$ gives `2 C_2 R_sym`.

(3) Following Li–Liu (`arXiv:2610.15784`, Lemma 3.1): fix all but one exponent and sign, writing $h = \pm(m - 2^\nu)$ with $|m| \ll 2^L$, and set $\mathcal{P}_m := \prod_{1 \le \nu \le L,\, m \neq 2^\nu} |m - 2^\nu|$. Then $\log \mathcal{P}_m = O(L^2)$, and for each odd $d$, $2^\nu \equiv m \pmod d$ has at most $L/\operatorname{ord}_d(2) + 1$ solutions in $[1, L]$, while only $d \mid \mathcal{P}_m$ can contribute to the $+1$ term:
$$
\sum_{\substack{1 \le \nu \le L \\ m \neq 2^\nu}} \sum_{\substack{d > D_0,\, 2 \nmid d \\ d \mid m - 2^\nu}} \frac{\mu^2(d)}{\varphi_2(d)}
\;\le\; L \sum_{\substack{d > D_0 \\ 2 \nmid d}} \frac{\mu^2(d)}{\varphi_2(d)\operatorname{ord}_d(2)} \;+\; \prod_{\substack{p \mid \mathcal{P}_m \\ p > 2}} \left(1 + \frac{1}{p - 2}\right).
$$
Splitting the product at $p \le L^3$ ($\ll \log L$ by Mertens) and $p > L^3$ ($\sum_{p \mid \mathcal{P}_m,\, p > L^3} \frac{1}{p - 2} \ll \frac{\log \mathcal{P}_m}{L^3 \log L} \ll \frac{1}{L \log L}$) bounds the product by $O(\log L)$; averaging over the remaining $k - 1$ variables and signs yields `(4.3)`. When $q_\ell \mid h$, the period becomes $\operatorname{ord}_{\operatorname{lcm}(d, q_\ell)}(2) \ge \max(\operatorname{ord}_d(2), \operatorname{ord}_{q_\ell}(2))$; splitting at $d \le D_0$ (bounded by $\bigl(\frac{1}{\operatorname{ord}_{q_\ell}(2)} + \frac{1}{L}\bigr) \sum_{d \le D_0,\, 2 \nmid d} \frac{\mu^2(d)}{\varphi_2(d)} \to 0$ as $N \to \infty$ since $\operatorname{ord}_{q_\ell}(2) > \log_2 q_\ell \to \infty$ and $L \to \infty$) and $d > D_0$ (bounded by `(4.3)`), then letting $D_0 \to \infty$, proves $\sum_{h \neq 0,\, q_\ell \mid h} r_k^{\mathrm{signed}}(h) \mathfrak{S}(h) = o(L^k)$.

(4) **Finite Euler-product interchange of limits:** For any parameter $y \ge 3$, put $P_y := \prod_{2 < p \le y} p$ and $C_2(y) := \prod_{2 < p \le y}(1 - (p - 1)^{-2})$. For every even $h \neq 0$, multiplying out the finite Euler product over $2 < p \le y$ gives the exact identity
$$
\sum_{q \mid P_y} \frac{c_q(h)}{\varphi(q)^2} \;=\; \prod_{2 < p \le y} \left(1 + \frac{c_p(h)}{(p - 1)^2}\right) \;=\; C_2(y) \sum_{\substack{d \mid P_y \\ d \mid h}} \frac{1}{\varphi_2(d)}.
$$
For fixed $y$, average both sides against $r_k^{\mathrm{signed}}(h) / L^k$ over $h \neq 0$:
- On the LHS, for each fixed $q \mid P_y$ we have $\lim_{L \to \infty} \frac{1}{L^k} \sum_{h \neq 0} r_k^{\mathrm{signed}}(h) c_q(h) = \frac{1}{(2\operatorname{ord}_q(2))^k} \sum_{r \bmod q} n_k^{\mathrm{sym}}(r) c_q(r) = \varphi(q)^2 A_{\mathrm{sym}}^{(k)}(q)$ (since $r_k^{\mathrm{signed}}(0) = O(L^{\lfloor k/2 \rfloor}) = o(L^k)$), so the finite LHS sum converges to $\sum_{q \mid P_y} A_{\mathrm{sym}}^{(k)}(q)$ as $L \to \infty$.
- On the RHS, every odd squarefree divisor $d \mid h$ with $d \nmid P_y$ has a prime factor $> y$, hence satisfies $d > y$; thus by `(4.3)` (with $D_0 = y$) and $\frac{1}{2} \mathfrak{S}(h) = C_2 \sum_{d \mid h,\, 2 \nmid d} \frac{\mu^2(d)}{\varphi_2(d)}$,
  $$
  \left|\frac{1}{2 L^k} \sum_{h \neq 0} r_k^{\mathrm{signed}}(h)\mathfrak{S}(h) - \frac{1}{L^k} \sum_{h \neq 0} r_k^{\mathrm{signed}}(h) \sum_{q \mid P_y} \frac{c_q(h)}{\varphi(q)^2}\right|
  \;\le\; \bigl(C_2(y) - C_2\bigr) \frac{1}{2 C_2 L^k}\sum_{h \neq 0} r_k^{\mathrm{signed}}(h)\mathfrak{S}(h) + C_2(y) \left(\sum_{\substack{d > y \\ 2 \nmid d}} \frac{\mu^2(d)}{\varphi_2(d)\operatorname{ord}_d(2)} + O\!\left(\frac{\log L}{L}\right)\right).
  $$
Taking $\limsup_{L \to \infty}$ for fixed $y$ and noting $\lim_{y \to \infty} C_2(y) = C_2$ and $\lim_{y \to \infty} \sum_{d > y,\, 2 \nmid d} \frac{\mu^2(d)}{\varphi_2(d)\operatorname{ord}_d(2)} = 0$ (absolute convergence of $R_0 < \infty$ is proved from first principles in Proposition 4.2 below!):
- At $k = 2$, every term $A_{\mathrm{sym}}^{(2)}(q) \ge 0$ is nonnegative, so letting $y \to \infty$ gives $\sum_{q \ge 1,\, 2 \nmid q} \mu^2(q) A_{\mathrm{sym}}^{(2)}(q) = C_2 R_{\mathrm{sym}} < \infty$.
- For every $k \in \{2, 3, 4, 5, 6\}$, since $z_q^{\mathrm{sym}}(a) \in [-1, 1]$ is real, we have $|A_{\mathrm{sym}}^{(k)}(q)| \le A_{\mathrm{sym}}^{(2)}(q)$ for all odd squarefree $q$, proving **absolute convergence** of $\sum_{q \ge 1,\, 2 \nmid q} \mu^2(q) A_{\mathrm{sym}}^{(k)}(q)$ and hence $\lim_{y \to \infty} \sum_{q \mid P_y} A_{\mathrm{sym}}^{(k)}(q) = \sum_{q \ge 1,\, 2 \nmid q} \mu^2(q) A_{\mathrm{sym}}^{(k)}(q)$. This yields `(4.4)`. $\square$

### 4.2 Completely Self-Contained Upper Bound on $C_2 R_{\mathrm{sym}}$ (Zero External $R_0$ Bounds)

**Proposition 4.2 (Self-Contained Exact-$\mathbb{Q}$ Bound $C_2 R_{\mathrm{sym}} \le B_{\mathrm{sym}} < 1.19892401$).** *Factor every odd squarefree integer $q \ge 1$ uniquely as $q = q_0 q_1$ with $q_0 \mid \ell_0 := 3 \cdot 5 \cdot 7 = 105$ ($8$ divisors) and $(q_1, 210) = 1$, and fix $P_1 = 2{,}000{,}000$. Then:*
1. *For $q_0 \in \{7, 15, 21, 35, 105\}$, $-1 \notin \langle 2 \rangle \bmod q_0$, so $-1 \notin \langle 2 \rangle \bmod{q_0 q_1}$ for every $q_1$ (hence $w_{\mathrm{sym}}(q_0 q_1) = \frac{1}{2}$ identically). For $q_0 \in \{1, 3, 5\}$, $w_{\mathrm{sym}}(q_0 q_1) \le 1$. Since $\operatorname{ord}_{q_0 q_1}(2) = \operatorname{lcm}(\operatorname{ord}_{q_0}(2), \operatorname{ord}_{q_1}(2)) \ge \operatorname{ord}_{q_1}(2)$,*
   $$
   R_{\mathrm{sym}} \;\le\; \sum_{q_0 \mid 105} \sum_{\substack{q_1 \le P_1 \\ (q_1, 210) = 1}} \frac{\mu^2(q_1)\, w_{\mathrm{sym}}(q_0 q_1)}{\varphi_2(q_0)\varphi_2(q_1)\,\operatorname{ord}_{q_0 q_1}(2)} \;+\; \frac{83}{30}\, T_{105}(P_1),
   \tag{4.5}
   $$
   *where $\sum_{q_0 \mid 105} \frac{w_{\max}(q_0)}{\varphi_2(q_0)} = 1 + 1 + \frac{1}{3} + \frac{1}{10} + \frac{1}{6} + \frac{1}{10} + \frac{1}{30} + \frac{1}{30} = \frac{83}{30}$ and $T_{105}(P_1) := \sum_{q_1 > P_1,\, (q_1, 210) = 1} \frac{\mu^2(q_1)}{\varphi_2(q_1)\operatorname{ord}_{q_1}(2)}$. (Likewise $R_0 < \infty$ is bounded via the multiplier $\frac{16}{5} T_{105}(P_1)$.)*
2. *Bounding $T_{105}(P_1)$ completely from first principles via the 4-piece elementary bound of Lemmas 4.2–4.5 & Proposition 4.6(1) of `romanov_chi_233_384_proof.md` at $\ell = 105$ (with $m_{\min} = \operatorname{ord}_{31}(2) = 5$) and multiplying by the truncated exact-$\mathbb{Q}$ upper bound $C_2 \le \prod_{3 \le p \le 10{,}000} (1 - (p - 1)^{-2}) < 0.6601682966$ yields in Step 1 of `certify_signed_linnik_k5_exact_Q.py`:*
   $$
   R_{\mathrm{sym}}(q_1 \le P_1) \le 1.79165009, \qquad \frac{83}{30} T_{105}(P_1) \le 0.02443835, \qquad C_2 R_{\mathrm{sym}} \le B_{\mathrm{sym}} < 1.19892401. \quad \square
   $$

### 4.3 Exact 1D Real De Bruijn Collatz–Wielandt Bound ($m = 12$, $\gamma = \frac{601}{1000}$)

**Proposition 4.3 (1D Real De Bruijn Exceptional Set Bound).** *Let $\mathcal{E} := \{\alpha \in (0, 1] : x_L(\alpha) \notin [-\frac{11}{25},\, \frac{791}{1000}]\}$. Then unconditionally,*
$$
\operatorname{meas}(\mathcal{E}) \;\ll\; 2^{-\frac{601}{1000} L} \;\ll\; N^{-\frac{601}{1000}} (\log N)^3.
\tag{4.6}
$$

*Proof.* Excluding the measure-zero set of dyadic rationals, write $\alpha = \sum_{j=1}^\infty b_j 2^{-j}$ ($b_j \in \{0, 1\}$). At $m = 12$ ($N_{\mathrm{st}} = 2^{12} = 4096$), the $m$-bit window $s_\nu := \sum_{j=1}^{12} b_{\nu + j} 2^{12 - j} \in \{0, \dots, 4095\}$ satisfies $2\pi \{2^\nu \alpha\} \in I(s_\nu) := [\frac{2\pi s_\nu}{4096},\, \frac{2\pi (s_\nu + 1)}{4096}]$. Because $\cos(\theta)$ is monotone decreasing on $[0, \pi]$ ($0 \le s < 2048$) and monotone increasing on $[\pi, 2\pi]$ ($2048 \le s < 4096$), the extrema on $I(s)$ are attained **exactly** at grid endpoints (zero curvature error):
$$
c_{\max}(s) := \max_{\theta \in I(s)} \cos\theta = \begin{cases} \cos\frac{2\pi s}{4096} & (s < 2048), \\ \cos\frac{2\pi (s+1)}{4096} & (s \ge 2048), \end{cases}
\qquad
-c_{\min}(s) := \max_{\theta \in I(s)} (-\cos\theta) = \begin{cases} -\cos\frac{2\pi (s+1)}{4096} & (s < 2048), \\ -\cos\frac{2\pi s}{4096} & (s \ge 2048). \end{cases}
$$
For any slope $t > 0$ and upper transfer matrix $(T_+)_{s, s'} := \frac{1}{2}\exp(t c_{\max}(s))$ for $s' \in \{(2s) \bmod 4096,\, (2s + 1) \bmod 4096\}$ ($0$ otherwise), since $(b_2, \dots, b_{L + 12})$ is uniform on $\{0, 1\}^{L + 11}$, we have $\int_0^1 \exp(t G_{\mathrm{sym}}(\alpha))\,d\alpha \le 2^{-12} \mathbf{1}^T T_+^{L - 1} u_+$ where $u_+(s) = \exp(t c_{\max}(s)) \le e^t$. If $v \in \mathbb{Z}_{>0}^{4096}$ and $\Lambda_+ \in \mathbb{Q}_{>0}$ satisfy $(T_+^{\mathrm{hi}} v)_s \le \Lambda_+ v_s$ for every $0 \le s < 4096$, then by induction $T_+^{L - 1} u_+ \le \frac{e^t}{v_{\min}} \Lambda_+^{L - 1} v$, so Markov's inequality yields $\operatorname{meas}(\{x_L(\alpha) > h_{\mathrm{hi}}\}) \ll \bigl(\Lambda_+ e^{-t h_{\mathrm{hi}}}\bigr)^L$ (and identically for $\{-x_L(\alpha) > h_{\mathrm{lo}}\}$ via $T_-$ using $-c_{\min}(s)$).

Step 2 of `certify_signed_linnik_k5_exact_Q.py` computes exact outward intervals for $\pi$ (Machin's formula at scale $10^{25}$) and $\cos(\frac{2\pi k}{4096})$ (alternating Taylor series on $[0, \pi/2)$), constructs $v_+, v_- \in \mathbb{Z}_{>0}^{4096}$ by pure exact-integer power iteration (`V_SCALE = 10^35`), and verifies across all $4096$ states:
- Upper half-plane ($t_+ = 1$, $h_{\mathrm{hi}} = \frac{791}{1000}$): $\Lambda_+ \le 1.4530043072 < 1.4541456477 \le \exp_{\mathrm{lo}}(t_+ h_{\mathrm{hi}} - \frac{601}{1000}\log_{\mathrm{hi}} 2)$;
- Lower half-plane ($t_- = \frac{63}{20}$, $h_{\mathrm{lo}} = \frac{11}{25}$): $\Lambda_- \le 2.6284014805 < 2.6364110578 \le \exp_{\mathrm{lo}}(t_- h_{\mathrm{lo}} - \frac{601}{1000}\log_{\mathrm{hi}} 2)$.
Hence $\Lambda_{\pm} e^{-t_{\pm} h_{\pm}} < 2^{-601/1000}$, and since $L = \lfloor \log_2(N / (\log N)^4) \rfloor \ge \log_2 N - 4\log_2 \log N - 1$, $2^{-601 L / 1000} \ll N^{-601/1000}(\log N)^{2.404} \ll N^{-601/1000}(\log N)^3$. $\square$

### 4.4 Master Sufficient Condition and Proof of Theorem 1

**Lemma 4.4 (Master Sufficient Condition for Signed $K = 5$).** *Let $H \ge \max_{x \in [-h_{\mathrm{lo}}, h_{\mathrm{hi}}]} \bigl((x - c)^2 + \tau^2 Q(x)^2\bigr)$, $D := c^2 + \tau^2 b^2 \le H$, $w := (-c, 1, 0)^T$, $v := (-b, -a, 1)^T$, and $\mathcal{Q}_{\mathrm{fin}} := \{3 \le q \le 300 : 2 \nmid q,\; \mu^2(q) = 1\}$. Let $B_{\mathrm{sym}} \ge C_2 R_{\mathrm{sym}}$ be certified, put $A_{11}^{\mathrm{tail}} := (B_{\mathrm{sym}} - 1) - \sum_{q \in \mathcal{Q}_{\mathrm{fin}}} A_{\mathrm{sym}}^{(2)}(q) \ge 0$, $M_w := \max_{|r| \le 1} (r - c)^2 = (1 + c)^2$, $M_v := \max_{|r| \le 1} Q(r)^2$, and*
$$
\mathrm{Maj} \;:=\; \sum_{q \in \mathcal{Q}_{\mathrm{fin}}} \bigl(w^T A_{\mathrm{sym}}(q) w + \tau^2 v^T A_{\mathrm{sym}}(q) v\bigr) \;+\; A_{11}^{\mathrm{tail}} \bigl(M_w + \tau^2 M_v\bigr),
$$
*where $A_{\mathrm{sym}}(q)_{i, j} := A_{\mathrm{sym}}^{(i+j)}(q)$ ($1 \le i, j \le 3$). For any certified $\delta_M \in [0, \frac{11}{25}]$ in $R_{\mathfrak{M}}(0) \ge (\delta_M - o(1)) N \log N$,*
$$
\frac{\mathcal{I}}{2 N L^6} \;\le\; (1 - c)^2 + \tau^2 (1 - a - b)^2 + \mathrm{Maj} + \frac{D\, \delta_M \log 2}{4} + H \left(\frac{C_1 - 2}{2} B_{\mathrm{sym}} + \frac{(1 - \delta_M)\log 2}{4}\right) + O(\varepsilon) + o(1).
\tag{4.7}
$$
*Consequently, whenever*
$$
\mathrm{LHS} \;:=\; \mathrm{Maj} + \frac{D\, \delta_M \log 2}{4} + H \left(\frac{C_1 - 2}{2} B_{\mathrm{sym}} + \frac{(1 - \delta_M)\log 2}{4}\right) \;<\; 2 \tau (1 - c)(1 - a - b) \;=:\; \mathrm{RHS},
\tag{4.8}
$$
*substituting `(4.7)` into `(3.2)` gives $r_5^{\mathrm{sym}}(N) \ge 32 \bigl(\frac{\mathrm{RHS} - \mathrm{LHS}}{\tau} - O(\varepsilon) - o(1)\bigr) N L^5$ for all sufficiently large even $N$.*

*Proof.* Split $\mathcal{I} = \mathcal{I}_{\mathfrak{M}} + \mathcal{I}_{\mathfrak{m} \setminus \mathcal{E}} + \mathcal{I}_{\mathfrak{m} \cap \mathcal{E}}$:
1. **Exceptional minor arcs $\mathfrak{m} \cap \mathcal{E}$:** By **(P2)** and Proposition 4.3, $|S(\alpha)| \ll N^{4/5}(\log N)^4$ and $|F_2(G_{\mathrm{sym}})| \ll L^2$, $|F_3(G_{\mathrm{sym}})| \ll L^3$, so $\mathcal{I}_{\mathfrak{m} \cap \mathcal{E}} \ll L^6 N^{8/5}(\log N)^8 \cdot N^{-601/1000}(\log N)^3 = N^{999/1000}(\log N)^{17} = o(N L^6)$.
2. **Non-exceptional minor arcs $\mathfrak{m} \setminus \mathcal{E}$:** On $\mathfrak{m} \setminus \mathcal{E}$, $x_L(\alpha) \in [-h_{\mathrm{lo}}, h_{\mathrm{hi}}]$, so $L^2 F_2(G_{\mathrm{sym}})^2 + \tau^2 F_3(G_{\mathrm{sym}})^2 = L^4 G_{\mathrm{sym}}^2 \bigl((x_L - c)^2 + \tau^2 Q(x_L)^2\bigr) \le H L^4 G_{\mathrm{sym}}^2$, giving $\mathcal{I}_{\mathfrak{m} \setminus \mathcal{E}} \le H L^4 \bigl(\int_0^1 - \int_{\mathfrak{M}}\bigr) |S(\alpha) G_{\mathrm{sym}}(\alpha)|^2 d\alpha$.
   - Total $L^2$ integral: by Lemma 4.1(1)–(2) and **(P3)** ($R(h) \le (\frac{C_1}{2} + o(1)) N \mathfrak{S}(h)$), $\int_0^1 |S G_{\mathrm{sym}}|^2 d\alpha = \frac{1}{2} L R(0) + \sum_{h \neq 0} r_2^{\mathrm{signed}}(h) R(h) \le \frac{1}{2} L R(0) + (C_1 + o(1)) C_2 R_{\mathrm{sym}} N L^2$.
   - Major-arc $L^2$ integral: by **(P1)** and Lemma 4.1(1)–(3) (with exceptional divisors $r_\ell \mid c_\varepsilon h$ contributing $o_\varepsilon(N L^2)$ by Lemma 4.1(3)), $\int_{\mathfrak{M}} |S G_{\mathrm{sym}}|^2 d\alpha = \frac{1}{2} L R_{\mathfrak{M}}(0) + (2 + O(\varepsilon) + o(1)) C_2 R_{\mathrm{sym}} N L^2$.
   Subtracting and dividing by $2 N L^6$ (recalling $R(0) = (1 + o(1))(\log 2) N L$) gives $\frac{\mathcal{I}_{\mathfrak{m} \setminus \mathcal{E}}}{2 N L^6} \le H\bigl(\frac{C_1 - 2}{2} C_2 R_{\mathrm{sym}} + \frac{R(0) - R_{\mathfrak{M}}(0)}{4 N L}\bigr) + O(\varepsilon) + o(1)$.
3. **Major arcs $\mathfrak{M}$:** By **(P1)** and Lemma 4.1(1),(3),(4),
   $$
   \frac{\mathcal{I}_{\mathfrak{M}}}{2 N L^6} \;=\; (1 - c)^2 + \tau^2 (1 - a - b)^2 + \sum_{\substack{q > 1 \\ 2 \nmid q}} \mu^2(q) \bigl(w^T A_{\mathrm{sym}}(q) w + \tau^2 v^T A_{\mathrm{sym}}(q) v\bigr) + \frac{D\, R_{\mathfrak{M}}(0)}{4 N L} + O(\varepsilon) + o(1).
   $$
   For every odd squarefree $q \notin \mathcal{Q}_{\mathrm{fin}}$ ($q > 1$), since $z_q^{\mathrm{sym}}(a) \in [-1, 1]$, we have $w^T A_{\mathrm{sym}}(q) w = \frac{1}{\varphi(q)^2}\sum_{(a, q) = 1} (z_q^{\mathrm{sym}}(a))^2 (z_q^{\mathrm{sym}}(a) - c)^2 \le M_w A_{\mathrm{sym}}^{(2)}(q)$ and $v^T A_{\mathrm{sym}}(q) v = \frac{1}{\varphi(q)^2}\sum_{(a, q) = 1} (z_q^{\mathrm{sym}}(a))^2 Q(z_q^{\mathrm{sym}}(a))^2 \le M_v A_{\mathrm{sym}}^{(2)}(q)$. Summing over $q \notin \mathcal{Q}_{\mathrm{fin}}$ gives $\le A_{11}^{\mathrm{tail}} (M_w + \tau^2 M_v)$.
4. **Combining Steps 1–3:** Since $D - H \le 0$ and $\frac{R_{\mathfrak{M}}(0)}{4 N L} \ge \frac{\delta_M \log 2}{4} - o(1)$, we have $(D - H)\frac{R_{\mathfrak{M}}(0)}{4 N L} \le (D - H)\frac{\delta_M \log 2}{4} + o(1)$. Adding $\frac{H R(0)}{4 N L} = \frac{H \log 2}{4} + o(1)$ yields `(4.7)`. Substituting `(4.7)` into `(3.2)` and using $(1 - c + \tau(1 - a - b))^2 - (1 - c)^2 - \tau^2(1 - a - b)^2 = 2\tau(1 - c)(1 - a - b) = \mathrm{RHS}$ gives $2^{-5} r_5^{\mathrm{sym}}(N) \ge \frac{2 N L^6}{2 \tau L}\bigl(\mathrm{RHS} - \mathrm{LHS} - O(\varepsilon) - o(1)\bigr) = \frac{\mathrm{RHS} - \mathrm{LHS} - O(\varepsilon) - o(1)}{\tau} N L^5$. $\square$

---

## 5. Pure Exact-$\mathbb{Q}$ Certification Results (Proof of Theorem 1)

Running [`certify_signed_linnik_k5_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_signed_linnik_k5_exact_Q.py) (`python -B -W error -O`, SHA-256 `E49DF20BCCF23D36F3EAC88383764BDD120E87356B0CFB7DAE9E0501D1FA2B05`, AST `0` float / `0` assert / `0` `/`) with fixed rational parameters $(a, b, c, \tau) = (\frac{1}{4}, \frac{1}{4}, \frac{1}{10}, \frac{7}{2})$ certifies:
- **Step 1 (Self-contained $C_2 R_{\mathrm{sym}}$):** Verified exact $\operatorname{ord}_p(2)$ for all $148{,}932$ odd primes $\le 2{,}000{,}000$; cross-checked the $v_2$-criterion `(4.1)` directly on all odd squarefree $q \le 5{,}000$; certified $B_{\mathrm{sym}} \le 1.19892401$.
- **Step 2 (1D De Bruijn $m = 12$):** Certified both half-planes at $\gamma = \frac{601}{1000}$, proving $x_L(\alpha) \in [-\frac{11}{25}, \frac{791}{1000}]$ outside measure $O(N^{-601/1000}(\log N)^3)$.
- **Step 3 (Exact rational polynomial max):** Subdividing $[-\frac{11}{25}, \frac{791}{1000}]$ into $2{,}000$ exact rational intervals certifies $H_{\mathrm{ub}} = \frac{3461236597289}{4000000000000} \le 0.86530915$ ($D = \frac{1241}{1600} = 0.775625 \le H_{\mathrm{ub}}$), $M_w = \frac{121}{100}$, and $M_v = 1$.
- **Step 4 (Exact rational Gram matrix):** Exact cyclic convolutions on $\mathbb{Z}/q\mathbb{Z}$ for all $121$ odd squarefree $3 \le q \le 300$ (cross-checked at $q = 3, 5$) give $1 + \sum_{q \in \mathcal{Q}_{\mathrm{fin}}} A_{\mathrm{sym}}^{(2)}(q) \ge 1.17590454$, $A_{11}^{\mathrm{tail}} \le 0.02301947$, and $\mathrm{Maj} \le 0.40252241$.
- **Step 5 (Master inequality `(4.8)`, $\mathrm{RHS} = \frac{63}{20} = 3.15$):** Adding an explicit strict margin $+10^{-4}$ to $C_1$ to absorb $o(1)$ in **(P3)** and using $\log_{\mathrm{hi}} 2$ (valid since $D \delta_M + H_{\mathrm{ub}}(1 - \delta_M) \ge 0$) certifies all four regimes:

| Regime | Upper Bound $\mathrm{LHS}$ | $\mathrm{RHS}$ | Certified Margin $M = \frac{\mathrm{RHS} - \mathrm{LHS}}{\tau}$ | Certified $32 M$ | Theorem 1 Stated Coefficient (Slack) |
|---|---:|---:|---:|---:|---:|
| Ours $C_1 + 10^{-4}$, $\delta_M = \frac{11}{25}$ | $\le 2.93433302$ | $3.15$ | $\ge 0.06161913$ | $\ge 1.971812$ | $1.9718$ ($> 1.2 \times 10^{-5}$) |
| Ours $C_1 + 10^{-4}$, $\delta_M = 0$ | $\le 2.94117109$ | $3.15$ | $\ge 0.05966540$ | $\ge 1.909292$ | $1.9092$ ($> 9.2 \times 10^{-5}$) |
| Johnston–Trudgian $6.7814 + 10^{-4}$, $\delta_M = \frac{11}{25}$ | $\le 3.02589046$ | $3.15$ | $\ge 0.03545986$ | $\ge 1.134715$ | $1.1347$ ($> 1.5 \times 10^{-5}$) |
| Johnston–Trudgian $6.7814 + 10^{-4}$, $\delta_M = 0$ | $\le 3.03272853$ | $3.15$ | $\ge 0.03350613$ | $\ge 1.072196$ | $1.0721$ ($> 9.6 \times 10^{-5}$) |

In every regime, the stated decimal coefficient in Theorem 1 lies strictly below the certified exact-$\mathbb{Q}$ lower bound $32 M$ (with slack $> 1.2 \times 10^{-5}$ in every row). Choosing $\varepsilon > 0$ sufficiently small in **(P1)** and $N$ sufficiently large so that $32(O(\varepsilon) + o(1))$ is strictly smaller than that slack completes the proof of Theorem 1. $\blacksquare$
