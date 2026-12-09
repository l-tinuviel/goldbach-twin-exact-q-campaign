# GRH Power-Count Reductions for Signed Linnik–Goldbach and Signed Polignac–Linnik Across Five Bases ($b \in \{3, 5, 6, 7, 10\}$) in Pure Exact $\mathbb{Q}$

Assuming the Generalized Riemann Hypothesis (GRH), this document proves **six** sufficient power-count reductions — cutting **two full signed powers of $b$** for $b \in \{3, 5, 6, 7\}$ and **three full signed powers of ten** for $b = 10$ relative to our unconditional bounds in [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md) (both in Linnik–Goldbach $N = p_1 + p_2 + \sum_{j=1}^K \varepsilon_j b^{\nu_j}$ and in signed Polignac–Linnik prime differences $p_1 - p_2 + \sum_{j=1}^K \varepsilon_j b^{\nu_j} = H$, with no lower-bound optimality claimed for smaller $K$):
- **Bases $b = 3, 5, 7$ (Odd $N$): $K = 7$** ($3 + 4$ asymmetric reflection, reducing unconditional $K = 9$ by $2$): every sufficiently large **odd** integer $N$ is representable as $N = p_1 + p_2 + \sum_{j=1}^{7} \varepsilon_j b^{\nu_j}$ ($\ge 12.89\, N L_3^7$, $\ge 15.84\, N L_5^7$, $\ge 2.34\, N L_7^7$);
- **Bases $b = 6, 7$ (Even $N$): $K = 8$** ($4 + 4$ symmetric reflection, reducing unconditional $K = 10$ by $2$): every sufficiently large **even** integer $N$ is representable as $N = p_1 + p_2 + \sum_{j=1}^{8} \varepsilon_j b^{\nu_j}$ ($\ge 2.02\, N L_6^8$, $\ge 38.31\, N L_7^8$);
- **Decimal Base $b = 10$ (Even $N$): $K = 9$ Powers of Ten** ($4 + 5$ asymmetric reflection, reducing unconditional $K = 12$ by **$3$**): every sufficiently large **even** integer $N$ is representable as $N = p_1 + p_2 + \sum_{j=1}^{9} \varepsilon_j 10^{\nu_j}$ across **all four regimes** ($\ge 10.44\, N L_{10}^9$, and even $\ge 1.63\, N L_{10}^9$ with Johnston–Trudgian $C_1 = 6.7814$ and $\delta_M = 0$).

Every theorem uses **zero external $R_0(b)$ singular-series citations** (self-contained $B_{\mathrm{sym}, b}$ at finite cutoff $P_1 = 2{,}000{,}000$), exact 1D real De Bruijn Collatz–Wielandt certificates at $\gamma = \frac{501}{1000} > \frac{1}{2}$ (1-sided for odd $b \in \{3, 5, 7\}$, 2-sided for even $b \in \{6, 10\}$), exact closed-form polynomial maxima $H_d, M_d$ ($d \in \{3, 4, 5\}$), exact affine $h = 0$ major+minor diagonal control for $d = 3$ (and zero leading-order major-arc $h = 0$ loss for $d \in \{4, 5\}$), and exact rational Ramanujan-convolution Gram sums over odd squarefree $3 \le q \le 300$ coprime to $2 b$. All **21 GRH certification regimes** across all five bases are verified in 100% pure exact $\mathbb{Q}$ by [`certify_signed_linnik_grh_all_bases_exact_Q.py`](certify_signed_linnik_grh_all_bases_exact_Q.py) (SHA-256 `B29B3C459033095C4FDC41F5FB9990CB309FD849843C0D8BC7342C145B0174E9`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, stdlib only, `python -B -W error -O` clean).

---

## 1. Main Theorems

For $b \in \{3, 5, 6, 7, 10\}$, $K \in \{7, 8, 9\}$, and sufficiently large $N$, put $L_b := \lfloor \log_b(N / (\log N)^4) \rfloor$, $N_1 := \lceil N / (\log N)^3 \rceil$, $N_2 := N - N_1$, and define the unnormalized weighted two-prime representation count
$$
r_K^{(b), \mathrm{sym}}(N) \;:=\; \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ 1 \le \nu_1, \dots, \nu_K \le L_b \\ \varepsilon_1, \dots, \varepsilon_K \in \{-1, +1\} \\ p_1 + p_2 + \sum_{j=1}^K \varepsilon_j b^{\nu_j} = N}} (\log p_1)(\log p_2).
$$

**Theorem 1 (GRH Power-Count Reductions for Odd Integers $K = 7$ in Bases $3, 5, 7$ and Even Integers $K = 8$ in Bases $6, 7$ and $K = 9$ in Decimal Base $10$).**
*Assume the Generalized Riemann Hypothesis (GRH). Using Pintz–Ruzsa 2003 GRH major/minor arcs [PR03] (with $\delta_M = \frac{1}{2}$ from [LL26, Lemma 4.4, eq. (39)], or $\delta_M = 0$ using only $R_{\mathfrak{M}_{\mathrm{G}}}(0) \ge 0$), our completely self-contained exact-$\mathbb{Q}$ bounds $B_{\mathrm{sym}, b}$ at $P_1 = 2{,}000{,}000$, and either our frozen upstream Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ or Johnston–Trudgian's $C_1 = 6.7814$ (each with $+10^{-4}$ absorption), for every sufficiently large integer $N$ of the stated parity:*

| Base $b$ & Parity / Power Count $K$ | Parameters | Ours $C_1, \delta_M = \frac{1}{2}$ | Ours $C_1, \delta_M = 0$ | JT $6.7814, \delta_M = \frac{1}{2}$ | JT $6.7814, \delta_M = 0$ |
|---|---:|---:|---:|---:|---:|
| **$b = 3$, Odd $N$, $K = 7$** ($3 + 4$) | $(c, a, \tau) = (\frac{28}{100}, \frac{43}{100}, \frac{17}{10})$ | $\ge \mathbf{12.89}\, N L_3^7$ | $\ge \mathbf{12.54}\, N L_3^7$ | $\ge \mathbf{11.66}\, N L_3^7$ | $\ge \mathbf{11.31}\, N L_3^7$ |
| **$b = 5$, Odd $N$, $K = 7$** ($3 + 4$) | $(c, a, \tau) = (\frac{32}{100}, \frac{49}{100}, 2)$ | $\ge \mathbf{15.84}\, N L_5^7$ | $\ge \mathbf{14.84}\, N L_5^7$ | $\ge \mathbf{14.25}\, N L_5^7$ | $\ge \mathbf{13.26}\, N L_5^7$ |
| **$b = 7$, Odd $N$, $K = 7$** ($3 + 4$) | $(c, a, \tau) = (\frac{36}{100}, \frac{54}{100}, \frac{11}{5})$ | $\ge \mathbf{2.34}\, N L_7^7$ | $\ge \mathbf{0.56}\, N L_7^7$ | $\ge \mathbf{0.43}\, N L_7^7$ | — |
| **$b = 7$, Even $N$, $K = 8$** ($4 + 4$) | $a = \frac{54}{100}$ | $\ge \mathbf{38.31}\, N L_7^8$ | $\ge \mathbf{35.18}\, N L_7^8$ | $\ge \mathbf{36.66}\, N L_7^8$ | $\ge \mathbf{33.53}\, N L_7^8$ |
| **$b = 6$, Even $N$, $K = 8$** ($4 + 4$) | $a = \frac{52}{100}$ | $\ge \mathbf{2.02}\, N L_6^8$ | — | $\ge \mathbf{0.23}\, N L_6^8$ | — |
| **$b = 10$, Even $N$, $K = 9$** ($4 + 5$) | $(a, c, \tau) = (\frac{3}{5}, \frac{33}{50}, \frac{3}{2})$ | $\ge \mathbf{10.44}\, N L_{10}^{9}$ | $\ge \mathbf{4.56}\, N L_{10}^{9}$ | $\ge \mathbf{7.52}\, N L_{10}^{9}$ | $\ge \mathbf{1.63}\, N L_{10}^{9}$ |

*Combining Theorem 1 with our unconditional even-$N$ $K = 8$ certificates for $b \in \{3, 5\}$ (Theorem 1 of [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md)), under GRH every sufficiently large integer $N$ — regardless of parity — is representable as $p_1 + p_2 + \sum_{j=1}^{K(N)} \varepsilon_j b^{\nu_j}$ ($b^{\nu_j} \le N / (\log N)^4 = o(N)$) with $K(N) = 7$ (odd $N$) or $K(N) = 8$ (even $N$) for **all three odd prime bases $b \in \{3, 5, 7\}$**, while every sufficiently large even integer $N$ is representable with $K = 8$ signed powers of $6$ and $K = 9$ signed powers of $10$.*

**Theorem 2 (GRH Signed Polignac–Linnik Prime-Difference Transfer Across $b \in \{3, 5, 6, 7, 10\}$).**
*Assume GRH. For every certified row $(b, K, \text{parity})$ and certified leading coefficient $c_{\mathrm{cert}} > 0$ in Theorem 1, set $N_1' := \lceil 2 N / (\log N)^3 \rceil$ and $N_2' := N - N_1'$. Then for every sufficiently large integer $N$ (of arbitrary parity) and every integer shift $H$ satisfying $|H| \le N / (\log N)^3$ and the parity condition matching $(b, K)$ (namely $H \equiv 1 \pmod 2$ for the odd-parity $K = 7$ configurations in bases $3, 5, 7$, and $H \equiv 0 \pmod 2$ for the even-parity configurations $(7, 8)$, $(6, 8)$, $(10, 9)$),*
$$
r_{K, \mathrm{diff}}^{(b), \mathrm{sym}}(N; H) \;:=\; \sum_{\substack{N_1' < p_1, p_2 \le N_2',\; p_1 \neq p_2 \\ 1 \le \nu_1, \dots, \nu_K \le L_b,\; \vec{\varepsilon} \in \{\pm 1\}^K \\ p_1 - p_2 + \sum_{j=1}^K \varepsilon_j b^{\nu_j} = H}} (\log p_1)(\log p_2)
\;\ge\; c_{\mathrm{cert}}\, N L_b^K.
$$

---

## 2. GRH Major/Minor-Arc Inputs and Exact Transfer to $(N_1, N_2]$ and $(N_1', N_2']$

Put $S_0(\alpha) := \sum_{2 < p \le N} e(p\alpha)$, $W(\alpha) := (\log N) S_0(\alpha)$, $S(\alpha) := \sum_{N_1 < p \le N_2} (\log p) e(p\alpha)$ (and $S'(\alpha) := \sum_{N_1' < p \le N_2'} (\log p) e(p\alpha)$ for Theorem 2), $L_0 := \lfloor \log_2 N \rfloor$, $P := N^{1/2} L_0^{-8}$, $Q_{\mathrm{G}} := N^{1/2}$, and define the single ($\varepsilon$-independent) disjoint GRH major/minor-arc decomposition
$$
\mathfrak{M}_{\mathrm{G}} \;:=\; \bigcup_{q \le P} \bigcup_{\substack{a \bmod q \\ (a, q) = 1}} \left\{\alpha \in (0, 1] : \left\|\alpha - \frac{a}{q}\right\| \le \frac{1}{q Q_{\mathrm{G}}}\right\},
\qquad
\mathfrak{m}_{\mathrm{G}} \;:=\; (0, 1] \setminus \mathfrak{M}_{\mathrm{G}}.
$$
Set $R_{\mathfrak{M}_{\mathrm{G}}}(h) := \int_{\mathfrak{M}_{\mathrm{G}}} |S(\alpha)|^2 e(-h\alpha)\,d\alpha$ and $R(h) := \int_0^1 |S(\alpha)|^2 e(-h\alpha)\,d\alpha$ (and identically for $S'$). We import external literature inputs **(G1)** (published Pintz–Ruzsa [PR03, Lemmas 1–2 and eqs. (2.6)–(2.8)] and arXiv preprint Li–Liu [LL26, Lemma 4.4, eq. (39)]) and **(G2b)** (Johnston–Trudgian [JT26, Proposition 2], arXiv preprint / *Acta Arith.* to appear), together with our frozen upstream Mode R constant **(G2a)**:
- **(G1)** Under GRH (for every sufficiently large integer $N$, even or odd):
  1. Uniformly for all nonzero even $h \in \mathbb{Z}$ with $0 < |h| \le 10\, b^{L_b} = o(N / L_0)$,
     $$
     \int_{\mathfrak{M}_{\mathrm{G}}} |S_0(\alpha)|^2 e(-h\alpha)\,d\alpha \;=\; \frac{\mathfrak{S}(h)(N - |h|)}{(\log N)^2} + O\!\left(\frac{\mathfrak{S}(h)\, N}{L_0^3}\right);
     \tag{2.1}
     $$
  2. Uniformly on $\mathfrak{m}_{\mathrm{G}}$, $\sup_{\alpha \in \mathfrak{m}_{\mathrm{G}}} |S_0(\alpha)| \ll N^{3/4} L_0^2$, hence $\sup_{\alpha \in \mathfrak{m}_{\mathrm{G}}} |W(\alpha)|^2 \ll N^{3/2} L_0^6$;
  3. For $\delta_M = \frac{1}{2}$, [LL26, Lemma 4.4, eq. (39)] gives $\int_{\mathfrak{M}_{\mathrm{G}}} |S_{\mathrm{LL}}(\alpha)|^2 d\alpha \ge (\frac{1}{2} - o(1)) N \log N$ (for $S_{\mathrm{LL}}(\alpha) = \sum_{N^{1 - \kappa} < p \le N} (\log p) e(p\alpha)$, fixed admissible $\kappa > 0$). Although [LL26] states its main theorem for even $N$, its proof of `(39)` depends on no parity assumption on $N$: the Ramanujan-sum bound uses only $p > q$, the disjoint arcs contain $|\beta| \le T / N$, and the central-arc PNT asymptotic is independent of parity, so `(39)` holds verbatim for all sufficiently large $N$ (both even and odd). The $\delta_M = 0$ regimes rely only on $R_{\mathfrak{M}_{\mathrm{G}}}(0) \ge 0$.
- **(G2)** Uniformly for all even $0 < |h| < N$, $R(h) \le (\frac{C_1}{2} + o(1)) N \mathfrak{S}(h)$ (and identically for $S'$), with **(G2a)** our frozen `grid_scale = 5` Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ (frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md), Theorem 1, Mode R, via frozen [`certify_goldbach_233_384_exact_Q.py`](certify_goldbach_233_384_exact_Q.py)), or **(G2b)** Johnston–Trudgian's $C_1 = 6.7814$ ([JT26, Proposition 2]).

**Lemma 2.1 (Exact GRH Transfer from $W$ to $S$ and $S'$ for All $b \in \{3, 5, 6, 7, 10\}$ and $k \in \{2, 4, 6, 8, 10\}$).**
*Put $G_{\mathrm{sym}, b}(\alpha) := \frac{1}{2}\sum_{\nu=1}^{L_b}(e(b^\nu \alpha) + e(-b^\nu \alpha)) = \sum_{\nu=1}^{L_b} \cos(2\pi b^\nu \alpha)$ and $r_k^{(b), \mathrm{signed}}(h) := \int_0^1 G_{\mathrm{sym}, b}(\alpha)^k e(-h\alpha)\,d\alpha$. Assuming GRH, the following hold for $S$ (and verbatim for $S'$):*
1. $\|S - W\|_2^2 \ll N / \log N$.
2. *For every even $k \in \{2, 4, 6, 8, 10\}$,*
   $$
   \int_{\mathfrak{M}_{\mathrm{G}}} |S(\alpha)|^2 G_{\mathrm{sym}, b}(\alpha)^k\,d\alpha
   \;=\; r_k^{(b), \mathrm{signed}}(0)\, R_{\mathfrak{M}_{\mathrm{G}}}(0) \;+\; N \sum_{h \neq 0} r_k^{(b), \mathrm{signed}}(h)\,\mathfrak{S}(h) \;+\; o(N L_b^k).
   \tag{2.2}
   $$
3. *$(\delta_M - o(1)) N \log N \le R_{\mathfrak{M}_{\mathrm{G}}}(0) \le R(0) = (1 + o(1)) N \log N$ (for $\delta_M \in \{0, \frac{1}{2}\}$).*
4. *For any measurable $\mathcal{E}_b \subseteq (0, 1]$ with $\operatorname{meas}(\mathcal{E}_b) \ll_b N^{-501/1000}(\log N)^3$, we have $\int_{\mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}_b} |S(\alpha)|^2 d\alpha = o(N)$, hence $\int_{\mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}_b} |S(\alpha) F_d(G_{\mathrm{sym}, b}(\alpha))|^2 d\alpha = o(N L_b^{2 d})$ for every $d \in \{3, 4, 5\}$.*

*Proof.*
- (1) Identical to Lemma 2.1(1) of frozen [`signed_linnik_k4_grh_proof.md`](signed_linnik_k4_grh_proof.md): Parseval, partial summation on $(N_1, N_2]$, and Brun–Titchmarsh on $[1, N_1] \cup (N_2, N]$ give $\|S - W\|_2^2 \ll N/\log N + N_1 \log N \ll N / \log N$ (and identically for $N_1' = \lceil 2 N / (\log N)^3 \rceil$).
- (2) Multiplying `(2.1)` by $(\log N)^2$ and summing against $r_k^{(b), \mathrm{signed}}(h) \ge 0$ (supported on even $h$ with $|h| \le 10\, b^{L_b} = o(N / L_0)$) gives $\int_{\mathfrak{M}_{\mathrm{G}}} |W|^2 G_{\mathrm{sym}, b}^k d\alpha - r_k^{(b), \mathrm{signed}}(0) \int_{\mathfrak{M}_{\mathrm{G}}} |W|^2 d\alpha = N \sum_{h \neq 0} r_k^{(b), \mathrm{signed}}(h)\mathfrak{S}(h) + o(N L_b^k)$ (using $\sum_{h \neq 0} r_k^{(b), \mathrm{signed}}(h)\mathfrak{S}(h) = O_b(L_b^k)$ from Lemma 4.1(3) and Lemma 4.2 of [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md)). Next, write $k = 2 i$ ($i \in \{1, 2, 3, 4, 5\}$). Applying **(G2)** directly to $S$ (and $S'$) together with $r_{2 i}^{(b), \mathrm{signed}}(0) \ll_b L_b^i$ yields
  $$
  \|S G_{\mathrm{sym}, b}^i\|_2^2 \;=\; r_{2 i}^{(b), \mathrm{signed}}(0) R(0) + \sum_{h \neq 0} r_{2 i}^{(b), \mathrm{signed}}(h) R(h) \;\ll_b\; N L_b^{i + 1} + N L_b^{2 i} \;\ll_b\; N L_b^{2 i}.
  $$
  Meanwhile $\|(S - W) G_{\mathrm{sym}, b}^i\|_2 \le L_b^i \|S - W\|_2 \ll N^{1/2} L_b^i / (\log N)^{1/2}$, so by the triangle inequality $\|W G_{\mathrm{sym}, b}^i\|_2 \le \|S G_{\mathrm{sym}, b}^i\|_2 + \|(S - W) G_{\mathrm{sym}, b}^i\|_2 \ll_b N^{1/2} L_b^i$ as well. Applying Cauchy–Schwarz to $|S|^2 - |W|^2 = (S - W)\overline{W} + W\overline{S - W} + |S - W|^2$ multiplied by $G_{\mathrm{sym}, b}^{2 i}$ gives $|\int_{\mathfrak{M}_{\mathrm{G}}} (|S|^2 - |W|^2) G_{\mathrm{sym}, b}^k d\alpha| \ll_b N L_b^k / \sqrt{\log N} = o(N L_b^k)$. Finally, $|\int_{\mathfrak{M}_{\mathrm{G}}} (|S|^2 - |W|^2) d\alpha| \ll \|S - W\|_2 (\|S\|_2 + \|W\|_2) \ll N$, so $N r_k^{(b), \mathrm{signed}}(0) \ll_b N L_b^{k/2} = o(N L_b^k)$ for all $k \ge 2$, proving `(2.2)`.
- (3)–(4) Identical to Lemma 2.1(3)–(4) of frozen [`signed_linnik_k4_grh_proof.md`](signed_linnik_k4_grh_proof.md) (with the parity-independent extension of **(G1)(3)** noted above; $|S|^2 \le 2|W|^2 + 2|S - W|^2$ gives $\int_{\mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}_b} |S|^2 d\alpha \ll_b N^{3/2 - 501/1000}(\log N)^9 + N/\log N = o(N)$). $\square$

---

## 3. Reflection Inequalities, GRH De Bruijn Certificates, and Exact Maxima ($d \in \{3, 4, 5\}$)

Fix $b \in \{3, 5, 6, 7, 10\}$ and put $x_L^{(b)}(\alpha) := G_{\mathrm{sym}, b}(\alpha) / L_b \in [-1, 1]$. For every $j \in \{1, 2, 3, 4, 5\}$ (explicitly including $j = 1$) and $n \in \mathbb{Z}$, define the normalized one-prime signed representation count
$$
r_j^{(b), \mathrm{sym}}(n) \;:=\; \frac{1}{2^j} \sum_{\vec{\varepsilon} \in \{-1, +1\}^j} \sum_{\substack{N_1 < p \le N_2 \\ 1 \le \nu_1, \dots, \nu_j \le L_b \\ p + \sum_{i=1}^j \varepsilon_i b^{\nu_i} = n}} \log p \;=\; \int_0^1 S(\alpha)\, G_{\mathrm{sym}, b}(\alpha)^j\, e(-n\alpha)\, d\alpha \;\ge\; 0.
$$
Observe that $\sum_{n \in \mathbb{Z}} r_{d_1}^{(b), \mathrm{sym}}(n)\, r_{d_2}^{(b), \mathrm{sym}}(N - n) = 2^{-(d_1 + d_2)} r_{d_1 + d_2}^{(b), \mathrm{sym}}(N)$ (recovering the factors $2^7 = 128$, $2^8 = 256$, and $2^9 = 512$ below). For $d \in \{3, 4, 5\}$ and rational $c \in (0, 1)$, put $F_d(X) := X^d - c L_b^2 X^{d - 2}$, $P_d(x) := L_b^{-d} F_d(L_b x) = x^d - c x^{d - 2}$, $f_d(n) := r_d^{(b), \mathrm{sym}}(n) - c L_b^2 r_{d - 2}^{(b), \mathrm{sym}}(n)$, $g_d(n) := \max\{f_d(n), 0\} \in [0, r_d^{(b), \mathrm{sym}}(n)]$, and $\mathcal{I}_d(c) := \int_0^1 |S(\alpha) F_d(G_{\mathrm{sym}, b}(\alpha))|^2 d\alpha$.

1. **Parity support and reflection / shift-transfer inequalities:** Setting $O_N := \{1 \le n < N : 2 \nmid n\}$ and $E_N := \{2 \le n < N : 2 \mid n\}$ (each of cardinality $(\frac{1}{2} + o(1)) N$), exactly as in Lemma 3.1 of [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md):
   - For odd $b \in \{3, 5, 7\}$ and **odd** $N$ ($K = 7 = 3 + 4$): $r_3^{(b), \mathrm{sym}}$ is supported in $E_N$ and $r_4^{(b), \mathrm{sym}}$ is supported in $O_N$ ($|E_N| = |O_N| = \frac{N - 1}{2}$, swapped bijectively by $n \mapsto N - n$), giving for any $\tau > 0$:
     $$
     2^{-7}\, r_7^{(b), \mathrm{sym}}(N) \;\ge\; \frac{2\bigl(1 - c + \tau(1 - a)\bigr)^2 - \mathcal{I}_3(c) / (N L_b^6) - \tau^2\, \mathcal{I}_4(a) / (N L_b^8)}{2 \tau}\, N L_b^7 + o(N L_b^7).
     \tag{3.1}
     $$
   - For $(b, d) \in \{(7, 4), (6, 4)\}$ and **even** $N$ ($K = 8 = 4 + 4$): $r_4^{(b), \mathrm{sym}}$ is supported strictly inside $O_N$ ($|O_N| = \frac{N}{2}$, preserved by $n \mapsto N - n$), giving
     $$
     2^{-8}\, r_8^{(b), \mathrm{sym}}(N) \;\ge\; 4(1 - a)^2 N L_b^8 - \mathcal{I}_4(a) + o(N L_b^8).
     \tag{3.2}
     $$
   - For even base $b = 10$ and **even** $N$ ($K = 9 = 4 + 5$): BOTH $r_4^{(10), \mathrm{sym}}$ and $r_5^{(10), \mathrm{sym}}$ are supported strictly inside $O_N$ ($|O_N| = \frac{N}{2}$, preserved by $n \mapsto N - n$), so the weighted asymmetric $(4 + 5)$ reflection gives for any rational $a, c \in (0, 1)$ and $\tau > 0$:
     $$
     2^{-9}\, r_9^{(10), \mathrm{sym}}(N) \;\ge\; \frac{2\bigl(1 - a + \tau(1 - c)\bigr)^2 - \mathcal{I}_4(a) / (N L_{10}^8) - \tau^2\, \mathcal{I}_5(c) / (N L_{10}^{10})}{2 \tau}\, N L_{10}^9 + o(N L_{10}^9).
     \tag{3.3}
     $$
   - Replacing $(N_1, N_2]$ by $(N_1', N_2']$ and reflecting by $n \mapsto n + H$ ($|H| \le N / (\log N)^3$, matching parity) transfers `(3.1)`–`(3.3)` verbatim to $r_{K, \mathrm{diff}}^{(b), \mathrm{sym}}(N; H)$ with diagonal $p_1 = p_2$ error $O_{b, K}(N L_b^{K/2 + 1}) = o(N L_b^K)$ for all $K \ge 3$ (Lemma 3.1(4) of [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md)).

2. **GRH 1D De Bruijn Collatz–Wielandt certificates ($\gamma = \frac{501}{1000} > \frac{1}{2}$):**
   Step 2 of [`certify_signed_linnik_grh_all_bases_exact_Q.py`](certify_signed_linnik_grh_all_bases_exact_Q.py) certifies $\operatorname{meas}(\mathcal{E}_b) \ll_b b^{-501 L_b / 1000} \ll_b N^{-501/1000}(\log N)^3$ for $\mathcal{E}_b := \{\alpha \in (0, 1] : |x_L^{(b)}(\alpha)| > h_b\}$ via **seven** signed Collatz–Wielandt transfer-matrix inequalities (three 1-sided odd-base matrices and two 2-sided even-base pairs, `V_SCALE` $= 10^{35}$):
   - $b = 3$ ($m = 6$, $729$ states, $t_+ = \frac{3}{2}$, $h_3 = \frac{373}{500} = 0.746$): $\Lambda_{\mathrm{hi}} \le 1.76285954 < 1.76578481$;
   - $b = 5$ ($m = 4$, $625$ states, $t_+ = \frac{13}{5}$, $h_5 = \frac{807}{1000}$): $\Lambda_{\mathrm{hi}} \le 3.63278016 < 3.63959206$;
   - $b = 7$ ($m = 4$, $2401$ states, $t_+ = \frac{18}{5}$, $h_7 = \frac{213}{250} = 0.852$): $\Lambda_{\mathrm{hi}} \le 8.07022385 < 8.10352389$;
   - $b = 6$ ($m = 4$, $1296$ states, $h_6 = \frac{104}{125} = 0.832$): $+x_L^{(6)}$ ($t_+ = \frac{31}{10}$, $\Lambda_{\mathrm{hi}} \le 5.35158628 < 5.37376352$) and $-x_L^{(6)}$ ($t_- = \frac{7}{2}$, $\Lambda_{\mathrm{hi}} \le 7.30864721 < 7.49569237$);
   - $b = 10$ ($m = 3$, $1000$ states, $h_{10} = \frac{447}{500} = 0.894$): $+x_L^{(10)}$ ($t_+ = \frac{49}{10}$, $\Lambda_{\mathrm{hi}} \le 25.03731993 < 25.20405434$) and $-x_L^{(10)}$ ($t_- = 5$, $\Lambda_{\mathrm{hi}} \le 27.39461596 < 27.56108649$).

3. **Exact closed-form maxima $H_d, M_d$ ($d \in \{3, 4, 5\}$) and affine $h = 0$ diagonal bound for $d = 3$:**
   - For $d \in \{4, 5\}$, Lemma 4.4 of [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md) gives $H_d = \max(\phi_d(u_{\mathrm{crit}}), \phi_d(h_b^2))$ and $M_d = \max(\phi_d(u_{\mathrm{crit}}), (1 - c)^2)$ for $P_d(x)^2 = x^2 \phi_d(x^2)$, with zero leading-order major-arc $h = 0$ loss at order $N L_b^{2 d}$.
   - For $d = 3$: $P_3(x)^2 = L_b^{-6} F_3(L_b x)^2 = x^2 (x^2 - c)^2 = x^2 \phi_3(x^2)$ where $\phi_3(u) := (u - c)^2$ is strictly convex, so its maximum on $[0, R]$ is attained at an endpoint:
     $$
     H_3 \;:=\; \max_{|x| \le h_b} (x^2 - c)^2 \;=\; \max\!\bigl(c^2,\; (h_b^2 - c)^2\bigr),
     \qquad
     M_3 \;:=\; \max_{|x| \le 1} (x^2 - c)^2 \;=\; \max\!\bigl(c^2,\; (1 - c)^2\bigr).
     \tag{3.4}
     $$
     On $\mathfrak{m}_{\mathrm{G}} \setminus \mathcal{E}_b$, $F_3(G_{\mathrm{sym}, b}(\alpha))^2 \le H_3 L_b^4 G_{\mathrm{sym}, b}(\alpha)^2$; **first** extending this entire nonnegative majorant $H_3 L_b^4 |S(\alpha)|^2 G_{\mathrm{sym}, b}(\alpha)^2$ to all of $\mathfrak{m}_{\mathrm{G}} = (0, 1] \setminus \mathfrak{M}_{\mathrm{G}}$ and **then** expanding into $h = 0$ and $h \neq 0$ yields the $h = 0$ minor-arc contribution $\frac{H_3}{2} L_b^5 (R(0) - R_{\mathfrak{M}_{\mathrm{G}}}(0))$. On $\mathfrak{M}_{\mathrm{G}}$, the $h = 0$ terms for $k \in \{4, 6\}$ are $O_b(N L_b^5) = o(N L_b^6)$, while the $k = 2$ term contributes $\frac{c^2}{2} L_b^5 R_{\mathfrak{M}_{\mathrm{G}}}(0)$. Setting $\rho_N := R_{\mathfrak{M}_{\mathrm{G}}}(0) / (N \log N) \in [\delta_M - o(1), 1 + o(1)]$ (Lemma 2.1(3)) and noting that $\rho \mapsto c^2 \rho + H_3(1 - \rho)$ is **affine** on $[\delta_M, 1]$ yields the exact combined $h = 0$ upper bound (divided by $N L_b^6$, with $\log_{\mathrm{hi}} b := \text{\texttt{lnb\_hi\_hi}} / S_{\mathrm{HI}} \ge \log b$):
     $$
     \frac{\log_{\mathrm{hi}} b}{2}\,\max\!\bigl(c^2,\; \delta_M c^2 + (1 - \delta_M) H_3\bigr).
     \tag{3.5}
     $$

---

## 4. Proofs of Theorems 1 and 2

For each $b \in \{3, 5, 6, 7, 10\}$ (with unique odd prime factor $p_b \in \{3, 5, 7\}$) and $d \in \{3, 4, 5\}$, decompose $\mathcal{I}_d(c) = \mathcal{I}_{d, \mathfrak{M}_{\mathrm{G}}}(c) + \mathcal{I}_{d, \mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}_b}(c) + \mathcal{I}_{d, \mathfrak{m}_{\mathrm{G}} \setminus \mathcal{E}_b}(c)$ on the fixed GRH arcs $\mathfrak{M}_{\mathrm{G}}, \mathfrak{m}_{\mathrm{G}}$, and set $A_{\mathrm{tail}, b} := (B_{\mathrm{sym}, b} - 1) - \sum_{3 \le q \le 300 \text{ sqf},\, \gcd(q, 2 b) = 1} A_{\mathrm{sym}, b}^{(2)}(q) \ge 0$:
- **Major-arc off-diagonal sum ($h \neq 0$):** By Lemma 2.1(2), Lemma 4.1(3) & Lemma 4.2 of [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md), and `(3.4)` / Lemma 4.4 (with $Q_{\mathrm{fin}} = 300$ and per-modulus PSD verification $\mathcal{Q}_{d, q} \ge 0$), the $h \neq 0$ major-arc contribution divided by $N L_b^{2 d}$ is at most $\mathrm{Maj}_d + o(1)$, where
  $$
  \mathrm{Maj}_d \;:=\; \frac{2 p_b}{p_b - 1}\!\left((1 - c)^2 + \sum_{\substack{3 \le q \le 300 \text{ sqf} \\ \gcd(q, 2 b) = 1}} \mathcal{Q}_{d, q} + M_d\, A_{\mathrm{tail}, b}\right).
  $$
- **Exceptional minor arcs:** $\mathcal{I}_{d, \mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}_b}(c) = o(N L_b^{2 d})$ by Lemma 2.1(4) and Section 3(2).
- **Main minor-arc off-diagonal sum ($h \neq 0$) + combined $h = 0$ diagonal:** Extending $H_d L_b^{2 d - 2} |S(\alpha)|^2 G_{\mathrm{sym}, b}(\alpha)^2$ from $\mathfrak{m}_{\mathrm{G}} \setminus \mathcal{E}_b$ to $\mathfrak{m}_{\mathrm{G}}$, applying **(G2)** (with explicit $+10^{-4}$ charge $C_{1, \mathrm{eff}} = C_1 + 10^{-4} > C_1$), Lemma 2.1(2) at $k = 2$, and Lemma 4.2 of [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md), the $h \neq 0$ minor-arc contribution divided by $N L_b^{2 d}$ is at most $H_d \frac{C_{1, \mathrm{eff}} - 2}{2} \frac{2 p_b}{p_b - 1} B_{\mathrm{sym}, b} + o(1)$. Adding the $h = 0$ contribution — `(3.5)` for $d = 3$, or $H_d \frac{(1 - \delta_M)\log_{\mathrm{hi}} b}{2}$ for $d \in \{4, 5\}$ — yields the exact rational upper bound $I_{d, \mathrm{ub}}(c)$ satisfying $\limsup_{N \to \infty} \mathcal{I}_d(c) / (N L_b^{2 d}) \le I_{d, \mathrm{ub}}(c)$.

Executing [`certify_signed_linnik_grh_all_bases_exact_Q.py`](certify_signed_linnik_grh_all_bases_exact_Q.py) under `python -B -W error -O` (SHA-256 `B29B3C459033095C4FDC41F5FB9990CB309FD849843C0D8BC7342C145B0174E9`, AST `0` float literals / `0` `float` names / `0` `assert` / `0` `/`, exit code `0`, wall time $\approx 392\text{s}$) certifies all five self-contained $B_{\mathrm{sym}, b}$ bounds, all seven signed GRH De Bruijn transfer-matrix inequalities, all exact Gram tables and hand-computed cross-checks, and all 21 locked strict lower bounds in Theorem 1. Substituting into `(3.1)`–`(3.3)` and the shift-transfer inequality of Section 3(1) completes the proofs of Theorems 1 and 2. $\blacksquare$

---

## Primary Literature References

- **[JT26]** D. R. Johnston and T. S. Trudgian, *An update on the Linnik–Goldbach problem*, `arXiv:2605.17825v2` (2026; to appear in *Acta Arithmetica*).
- **[LL26]** H. Li and Z. Liu, *6 powers of 2 in the Linnik–Goldbach problem*, `arXiv:2610.15784` (2026).
- **[PR03]** J. Pintz and I. Z. Ruzsa, *On Linnik's approximation to Goldbach's problem, I*, Acta Arithmetica **109** (2003), 169–194.
- **[RS62]** J. B. Rosser and L. Schoenfeld, *Approximate formulas for some functions of prime numbers*, Illinois J. Math. **6** (1962), 64–94.
