# Classical All-Positive-Sign ($+b^{\nu_j}$ Only) Linnik–Goldbach and Polignac–Linnik Across Bases $b \in \{6, 7, 10\}$ — Including Classical Powers of Ten $+10^{\nu_j}$ via Mod-$p_0$ Support-Exclusion Reflection (Unconditional & GRH, Zero External $R_0(b)$) in Pure Exact $\mathbb{Q}$

Extending our frozen base-$2, 3, 5$ package [`positive_linnik_goldbach_b235_proof.md`](positive_linnik_goldbach_b235_proof.md) to the remaining three bases $b \in \{6, 7, 10\}$ — **including classical all-positive powers of ten** ($N = p_1 + p_2 + \sum_{j=1}^K 10^{\nu_j}$, **every sign $+$, zero minus signs**) — this document introduces an elementary **Mod-$p_0$ Support-Exclusion Reflection Lemma** ($p_0 = 5 \mid (6 - 1)$ boosting the symmetric reflection constant from $4$ to $\mathbf{5}$ for $b = 6$; $p_0 = 3 \mid (b - 1)$ boosting the reflection constant from $4$ to $\mathbf{6}$ for $b \in \{7, 10\}$), cutting target-class all-positive power counts by **42.9%–60.9%** relative to our uniform fixed-$K$ bounds (and cutting the headline all-even / all-integer shift-averaged ceilings by **28.6%–57.9%**) alongside uniform fixed-$K$ bounds across all even integers, both **unconditionally** and under **GRH**, with **zero external $R_0(b)$ citations**:

1. **Theorem 1 (Unconditional All-Positive-Sign Linnik–Goldbach for $b \in \{6, 7, 10\}$, Zero External $R_0(b)$):**
   - **Base $b = 10$ (Classical All-Positive Powers of Ten $+10^{\nu_j}$):**
     - *Mod-$3$ Support-Exclusion Reflection:* Every sufficiently large even integer $N \equiv 0 \pmod 3$ is representable with **exactly $K = 30$** all-positive powers of ten ($\ge 0.167\, N L_{10}^{30}$ at Ours+$\delta_M = \frac{11}{25}$, $\ge 0.099\, N L_{10}^{30}$ at JT+$\delta_M = \frac{11}{25}$); by shift-averaging over $s \in \{0, 1, 2\}$ powers of ten, **every sufficiently large even integer $N$** is representable as $N = p_1 + p_2 + \sum_{j=1}^{k} 10^{\nu_j}$ with **at most $32$ all-positive powers of ten** ($k \in \{30, 31, 32\}$ uniquely fixed by $k \equiv N \pmod 3$, $\ge 0.167\, N L_{10}^k$ / $\ge 0.099\, N L_{10}^k$).
     - *Uniform Fixed-$K$:* Every sufficiently large even integer $N$ (with zero congruence variation in $K$) is representable with **exactly $K = 76$** all-positive powers of ten ($\ge 0.013\, N L_{10}^{76}$ at Ours+$\delta_M = \frac{11}{25}$, $\ge 0.003\, N L_{10}^{76}$ at Ours+$\delta_M = 0$, $\ge 0.009\, N L_{10}^{76}$ at JT+$\delta_M = \frac{11}{25}$).
   - **Base $b = 7$ (All-Positive Powers of Seven $+7^{\nu_j}$):**
     - *Mod-$3$ Support-Exclusion Reflection:* Every sufficiently large even $N \equiv 0 \pmod 6$ has **exactly $K = 18$** all-positive powers of $7$ across **all four regimes** (from $\ge 0.298\, N L_7^{18}$ down to the common four-regime floor $\ge 0.041\, N L_7^{18}$), and every sufficiently large odd $N \equiv 5 \pmod 6$ has **exactly $K = 17$** all-positive powers of $7$ ($\ge 0.082\, N L_7^{17}$ at Ours+$\delta_M = \frac{11}{25}$, $\ge 0.001\, N L_7^{17}$ at JT+$\delta_M = \frac{11}{25}$); by shift-averaging, **every sufficiently large integer $N$ of either parity** is representable with **at most $22$ all-positive powers of $7$** ($k \in \{17, 18, 19, 20, 21, 22\}$ fixed by $k \equiv N \pmod 6$, or $k \in \{18, \dots, 23\}$ across all four regimes).
     - *Uniform Fixed-$K$:* Every sufficiently large even integer $N$ is representable with **exactly $K = 36$** all-positive powers of $7$ ($\ge 0.026\, N L_7^{36}$ at Ours+$\delta_M = \frac{11}{25}$, $\ge 0.013\, N L_7^{36}$ at JT+$\delta_M = \frac{11}{25}$).
   - **Base $b = 6$ (All-Positive Powers of Six $+6^{\nu_j}$):**
     - *Mod-$5$ Support-Exclusion Reflection:* Every sufficiently large even $N \equiv 2 \pmod 5$ has **exactly $K = 22$** all-positive powers of $6$ ($\ge 0.071\, N L_6^{22}$ at Ours+$\delta_M = \frac{11}{25}$, $\ge 0.034\, N L_6^{22}$ at JT+$\delta_M = \frac{11}{25}$); by shift-averaging, **every sufficiently large even integer $N$** is representable with **at most $26$ all-positive powers of $6$** ($k \in \{22, 23, 24, 25, 26\}$ fixed by $k \equiv N \pmod 5$).
     - *Uniform Fixed-$K$:* Every sufficiently large even integer $N$ is representable with **exactly $K = 40$** all-positive powers of $6$ ($\ge 0.012\, N L_6^{40}$ at Ours+$\delta_M = \frac{11}{25}$, $\ge 0.002\, N L_6^{40}$ at Ours+$\delta_M = 0$, $\ge 0.007\, N L_6^{40}$ at JT+$\delta_M = \frac{11}{25}$).
2. **Theorem 2 (GRH All-Positive-Sign Power-Count Reductions for $b \in \{6, 7, 10\}$):** Assuming GRH:
   - **Base $b = 10$ (GRH All-Positive Powers of Ten):** Cuts **12 powers** in Mod-$3$ Reflection (**exactly $K = 18$** for even $N \equiv 0 \pmod 3$, $\ge 0.044\, N L_{10}^{18}$ at Ours+$\delta_M = \frac{1}{2}$, hence **at most $20$ all-positive powers of ten** for every sufficiently large even $N$), and cuts **30 powers** in Uniform Fixed-$K$ (**exactly $K = 46$** for all sufficiently large even $N$, $\ge 0.007\, N L_{10}^{46}$ at Ours+$\delta_M = \frac{1}{2}$, $\ge 0.003\, N L_{10}^{46}$ at JT+$\delta_M = \frac{1}{2}$).
   - **Base $b = 7$ (GRH All-Positive Powers of Seven):** Mod-$3$ Reflection achieves **exactly $K = 12$** for even $N \equiv 0 \pmod 6$ ($\ge 0.219, 0.001, 0.142\, N L_7^{12}$) and **exactly $K = 13$** for odd $N \equiv 1 \pmod 6$ across **all four regimes** (from $\ge 0.516\, N L_7^{13}$ down to $\ge 0.262\, N L_7^{13}$), giving **at most $17$ all-positive powers of $7$** for every sufficiently large integer $N$ of either parity; Uniform Fixed-$K$ achieves **exactly $K = 24$** for all even $N$ ($\ge 0.034$ / $\ge 0.021\, N L_7^{24}$).
   - **Base $b = 6$ (GRH All-Positive Powers of Six):** Mod-$5$ Reflection achieves **exactly $K = 16$** for even $N \equiv 1 \pmod 5$ across **all four regimes** (from $\ge 0.200\, N L_6^{16}$ down to $\ge 0.092\, N L_6^{16}$), giving **at most $20$ all-positive powers of $6$** for every sufficiently large even $N$; Uniform Fixed-$K$ achieves **exactly $K = 28$** across **all four regimes** (from $\ge 0.024$ down to $\ge 0.011\, N L_6^{28}$).
3. **Theorem 3 (All-Positive-Sign Polignac–Linnik Prime-Difference Transfer, Unconditional & GRH):** Every certified configuration (both Mod-$p_0$ boosted and Uniform Fixed-$K$, plus the shift-averaging corollaries) transfers verbatim to the all-positive-sign prime-difference equation $p_1 - p_2 + \sum_{j=1}^K b^{\nu_j} = H$ ($p_1 \neq p_2$) for every integer shift $|H| \le N / (\log N)^3$ satisfying the matching congruence condition, with discarded $p_1 = p_2$ diagonal error $O_{b, K}(N L_b^{K/2 + 1}) = o(N L_b^K)$.

All **38 certification regimes** across all 14 configurations (plus explicit regression guards for all three self-contained $B_{\mathrm{pos}, b}$ ceilings and exact hand-computed Gram cross-checks) are verified in 100% pure exact $\mathbb{Q}$ by [`certify_positive_linnik_b6710_exact_Q.py`](certify_positive_linnik_b6710_exact_Q.py) (SHA-256 `8666C84A3E577EE62BABBA15FB14B85014CC191A1852259EB5993E9DBE31C7B7`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, stdlib only, `python -B -W error -O` clean).

---

## 1. Statements of Main Theorems

For $b \in \{6, 7, 10\}$ and sufficiently large $N$, put $L_b(N) := \lfloor \log_b(N / (\log N)^4) \rfloor$ (abbreviated $L_b$), $N_1(N) := \lceil N / (\log N)^3 \rceil$, $N_2(N) := N - N_1(N)$, and define the all-positive-sign weighted **two-prime** representation count
$$
R_K^{(b), +}(N) \;:=\; \sum_{\substack{N_1(N) < p_1, p_2 \le N_2(N) \\ 1 \le \nu_1, \dots, \nu_K \le L_b(N) \\ p_1 + p_2 + \sum_{j=1}^K b^{\nu_j} = N}} (\log p_1)(\log p_2).
$$

**Theorem 1 (Unconditional All-Positive-Sign Linnik–Goldbach for $b \in \{6, 7, 10\}$).**
*Using Pintz–Ruzsa 2020 major arcs [PR20] ($\delta_M \in \{\frac{11}{25}, 0\}$), Vinogradov–Vaughan minor arcs [PR20; Dav00, Ch. 25], our self-contained exact-$\mathbb{Q}$ bounds $B_{\mathrm{pos}, b}$ at $Q_0 = P_1 = 2{,}000{,}000$, exact $24$-angle 2D complex De Bruijn certificates at $\gamma = \frac{601}{1000}$, and either our frozen upstream Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ or Johnston–Trudgian's $C_1 = 6.7814$ (each with $+10^{-4}$ absorption), for every sufficiently large integer $N$ obeying the stated congruence condition, $R_K^{(b), +}(N)$ satisfies:*

| Base $b$, Mode & Target Congruence on $N$ | Power Count $K$ & Split | Ours $C_1, \delta_M = \frac{11}{25}$ | Ours $C_1, \delta_M = 0$ | JT $6.7814, \delta_M = \frac{11}{25}$ | JT $6.7814, \delta_M = 0$ |
|---|---|---:|---:|---:|---:|
| **$b = 6$, Mod-$5$ Boost ($N \equiv 2 \pmod{10}$)** | $K = 22$ ($11 + 11$, cap $5$) | $\ge \mathbf{0.071}\, N L_6^{22}$ | — | $\ge \mathbf{0.034}\, N L_6^{22}$ | — |
| **$b = 6$, Uniform Fixed-$K$ (all even $N$)** | $K = 40$ ($20 + 20$, cap $4$) | $\ge \mathbf{0.012}\, N L_6^{40}$ | $\ge \mathbf{0.002}\, N L_6^{40}$ | $\ge \mathbf{0.007}\, N L_6^{40}$ | — |
| **$b = 7$, Mod-$3$ Boost ($N \equiv 0 \pmod 6$)** | $K = 18$ ($9 + 9$, cap $6$) | $\ge \mathbf{0.298}\, N L_7^{18}$ | $\ge \mathbf{0.115}\, N L_7^{18}$ | $\ge \mathbf{0.224}\, N L_7^{18}$ | $\ge \mathbf{0.041}\, N L_7^{18}$ |
| **$b = 7$, Mod-$3$ Boost ($N \equiv 5 \pmod 6$)** | $K = 17$ ($8 + 9$, $\tau = \frac{11}{10}$, cap $6$) | $\ge \mathbf{0.082}\, N L_7^{17}$ | — | $\ge \mathbf{0.001}\, N L_7^{17}$ | — |
| **$b = 7$, Uniform Fixed-$K$ (all even $N$)** | $K = 36$ ($18 + 18$, cap $4$) | $\ge \mathbf{0.026}\, N L_7^{36}$ | — | $\ge \mathbf{0.013}\, N L_7^{36}$ | — |
| **$b = 10$, Mod-$3$ Boost ($N \equiv 0 \pmod 6$)** | $K = 30$ ($15 + 15$, cap $6$) | $\ge \mathbf{0.167}\, N L_{10}^{30}$ | — | $\ge \mathbf{0.099}\, N L_{10}^{30}$ | — |
| **$b = 10$, Uniform Fixed-$K$ (all even $N$)** | $K = 76$ ($38 + 38$, cap $4$) | $\ge \mathbf{0.013}\, N L_{10}^{76}$ | $\ge \mathbf{0.003}\, N L_{10}^{76}$ | $\ge \mathbf{0.009}\, N L_{10}^{76}$ | — |

*Corollary 1.1 (Shift-Averaging Coverage of All Integers).* By Lemma 3.2(4): (i) every sufficiently large even $N$ satisfies $R_k^{(10), +}(N) \ge c_{\mathrm{cert}}\, N L_{10}^k$ for the unique $k \in \{30, 31, 32\}$ with $k \equiv N \pmod 3$ ($c_{\mathrm{cert}} = 0.167$ under Ours+$\frac{11}{25}$, $0.099$ under JT+$\frac{11}{25}$); (ii) every sufficiently large even $N$ satisfies $R_k^{(6), +}(N) \ge c_{\mathrm{cert}}\, N L_6^k$ for $k \in \{22, 23, 24, 25, 26\}$ with $k \equiv N \pmod 5$ ($c_{\mathrm{cert}} = 0.071$ under Ours+$\frac{11}{25}$, $0.034$ under JT+$\frac{11}{25}$); (iii) every sufficiently large integer $N$ of **either parity** satisfies $R_k^{(7), +}(N) \ge c_{\mathrm{cert}}(k)\, N L_7^k$ for $k \in \{17, 18, 19, 20, 21, 22\}$ with $k \equiv N \pmod 6$ (using the $K = 17$ seed at $N \equiv 5 \pmod 6$ and $k = 18 + s$ for $N \equiv s \pmod 6$, $s \in \{0, 1, 2, 3, 4\}$), with $c_{\mathrm{cert}}(17) = 0.082$ and $c_{\mathrm{cert}}(k) = 0.298$ for $k \in \{18, \dots, 22\}$ under Ours+$\frac{11}{25}$ (common floor $0.082$), and $c_{\mathrm{cert}}(17) = 0.001$ and $c_{\mathrm{cert}}(k) = 0.224$ for $k \in \{18, \dots, 22\}$ under JT+$\frac{11}{25}$ (common floor $0.001$); alternatively, shifting only the $K = 18$ seed over $s \in \{0, \dots, 5\}$ gives $k \in \{18, \dots, 23\}$ across **all four regimes** with uniform $c_{\mathrm{cert}} = 0.298, 0.115, 0.224, 0.041$ respectively.

**Theorem 2 (GRH All-Positive-Sign Power-Count Reductions for $b \in \{6, 7, 10\}$).**
*Assume GRH. Using Pintz–Ruzsa 2003 GRH major/minor arcs [PR03] ($\delta_M \in \{\frac{1}{2}, 0\}$), our self-contained $B_{\mathrm{pos}, b}$, exact $24$-angle 2D complex De Bruijn certificates at $\gamma = \frac{501}{1000}$, and $C_1$ as in Theorem 1, for every sufficiently large integer $N$ obeying the stated congruence condition, $R_K^{(b), +}(N)$ satisfies:*

| Base $b$, Mode & Target Congruence on $N$ | Power Count $K$ & Split | Ours $C_1, \delta_M = \frac{1}{2}$ | Ours $C_1, \delta_M = 0$ | JT $6.7814, \delta_M = \frac{1}{2}$ | JT $6.7814, \delta_M = 0$ |
|---|---|---:|---:|---:|---:|
| **$b = 6$, Mod-$5$ Boost ($N \equiv 6 \pmod{10}$)** | $K = 16$ ($8 + 8$, cap $5$) | $\ge \mathbf{0.200}\, N L_6^{16}$ | $\ge \mathbf{0.125}\, N L_6^{16}$ | $\ge \mathbf{0.168}\, N L_6^{16}$ | $\ge \mathbf{0.092}\, N L_6^{16}$ |
| **$b = 6$, Uniform Fixed-$K$ (all even $N$)** | $K = 28$ ($14 + 14$, cap $4$) | $\ge \mathbf{0.024}\, N L_6^{28}$ | $\ge \mathbf{0.015}\, N L_6^{28}$ | $\ge \mathbf{0.020}\, N L_6^{28}$ | $\ge \mathbf{0.011}\, N L_6^{28}$ |
| **$b = 7$, Mod-$3$ Boost ($N \equiv 0 \pmod 6$)** | $K = 12$ ($6 + 6$, cap $6$) | $\ge \mathbf{0.219}\, N L_7^{12}$ | $\ge \mathbf{0.001}\, N L_7^{12}$ | $\ge \mathbf{0.142}\, N L_7^{12}$ | — |
| **$b = 7$, Mod-$3$ Boost ($N \equiv 1 \pmod 6$)** | $K = 13$ ($6 + 7$, $\tau = \frac{11}{10}$, cap $6$) | $\ge \mathbf{0.516}\, N L_7^{13}$ | $\ge \mathbf{0.328}\, N L_7^{13}$ | $\ge \mathbf{0.450}\, N L_7^{13}$ | $\ge \mathbf{0.262}\, N L_7^{13}$ |
| **$b = 7$, Uniform Fixed-$K$ (all even $N$)** | $K = 24$ ($12 + 12$, cap $4$) | $\ge \mathbf{0.034}\, N L_7^{24}$ | — | $\ge \mathbf{0.021}\, N L_7^{24}$ | — |
| **$b = 10$, Mod-$3$ Boost ($N \equiv 0 \pmod 6$)** | $K = 18$ ($9 + 9$, cap $6$) | $\ge \mathbf{0.044}\, N L_{10}^{18}$ | — | — | — |
| **$b = 10$, Uniform Fixed-$K$ (all even $N$)** | $K = 46$ ($23 + 23$, cap $4$) | $\ge \mathbf{0.007}\, N L_{10}^{46}$ | — | $\ge \mathbf{0.003}\, N L_{10}^{46}$ | — |

*Corollary 2.1 (GRH Shift-Averaging Coverage).* Under GRH, by Lemma 3.2(4): (i) every sufficiently large even $N$ has $R_k^{(10), +}(N) \ge 0.044\, N L_{10}^k$ for $k \in \{18, 19, 20\}$ with $k \equiv N \pmod 3$; (ii) every sufficiently large even $N$ has $R_k^{(6), +}(N) \ge c_{\mathrm{cert}}\, N L_6^k$ for $k \in \{16, 17, 18, 19, 20\}$ with $k \equiv N \pmod 5$ across all four regimes ($c_{\mathrm{cert}} = 0.200, 0.125, 0.168, 0.092$ respectively); (iii) every sufficiently large integer $N$ of **either parity** has $R_k^{(7), +}(N) \ge c_{\mathrm{cert}}(k)\, N L_7^k$ for $k \in \{12, 13, 14, 15, 16, 17\}$ with $k \equiv N \pmod 6$ (using the $K = 12$ seed at $N \equiv 0 \pmod 6$ and $k = 13 + s$ for $N \equiv 1 + s \pmod 6$, $s \in \{0, 1, 2, 3, 4\}$), with $(c_{\mathrm{cert}}(12), c_{\mathrm{cert}}(13..17)) = (0.219, 0.516)$ under Ours+$\frac{1}{2}$ (common floor $0.219$), $(0.001, 0.328)$ under Ours+$0$ (common floor $0.001$), and $(0.142, 0.450)$ under JT+$\frac{1}{2}$ (common floor $0.142$); alternatively, shifting only the $K = 13$ seed over $s \in \{0, \dots, 5\}$ gives $k \in \{13, \dots, 18\}$ across **all four regimes** with uniform $c_{\mathrm{cert}} = 0.516, 0.328, 0.450, 0.262$ respectively.

**Theorem 3 (All-Positive-Sign Polignac–Linnik Prime-Difference Transfer, Unconditional & GRH).**
*For every certified row $(b, K)$ and leading coefficient $c_{\mathrm{cert}} > 0$ in Theorem 1 (unconditionally) or Theorem 2 (under GRH), put $N_1' := \lceil 2 N / (\log N)^3 \rceil$ and $N_2' := N - N_1'$. Then for every sufficiently large integer $N$ (of arbitrary parity) and every integer shift $H$ satisfying $|H| \le N / (\log N)^3$ and the exact same target congruence condition as $N$ in the corresponding row of Theorem 1 or 2,*
$$
R_{K, \mathrm{diff}}^{(b), +}(N; H) \;:=\; \sum_{\substack{N_1' < p_1, p_2 \le N_2',\; p_1 \neq p_2 \\ 1 \le \nu_1, \dots, \nu_K \le L_b(N) \\ p_1 - p_2 + \sum_{j=1}^K b^{\nu_j} = H}} (\log p_1)(\log p_2)
\;\ge\; c_{\mathrm{cert}}\, N L_b(N)^K.
$$
*Moreover, shift-averaging over $s \in \{0, \dots, p_0 - 1\}$ (or $s \in \{0, \dots, 5\}$ for $b = 7$) at fixed $N$, $(N_1', N_2']$, and $L_b(N)$ yields the exact analogues of Corollaries 1.1 and 2.1 (with the identical $c_{\mathrm{cert}}$ values) for arbitrary $|H| \le N / (\log N)^3$ matching parity (for $b \in \{6, 10\}$) or arbitrary $|H| \le N / (\log N)^3$ of either parity (for $b = 7$).*

---

## 2. Imported Circle-Method & Sieve Inputs

Set $S(\alpha) := \sum_{N_1 < p \le N_2} (\log p)\, e(p\alpha)$ (and $S'(\alpha)$ on $(N_1', N_2']$), $R(h) := \int_0^1 |S(\alpha)|^2 e(-h\alpha)\, d\alpha$, $C_2 := \prod_{p > 2}(1 - (p - 1)^{-2})$, and $\mathfrak{S}(h) := 2 C_2 \prod_{p \mid h,\, p > 2} \frac{p - 1}{p - 2}$ for even $h \neq 0$. We import **(P1)–(P3)** (unconditional, from frozen [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md), Section 2) and **(G1)–(G2)** (GRH, from frozen [`signed_linnik_grh_all_bases_proof.md`](signed_linnik_grh_all_bases_proof.md), Section 2 & Lemma 2.1), noting explicitly that for **every fixed integer $i \ge 1$** (used here for $1 \le i \le 38$ unconditionally and $1 \le i \le 23$ under GRH):
1. $r_{2 i}^{(b), \mathrm{diff}}(h) := \int_0^1 |G_b(\alpha)|^{2 i} e(-h\alpha)\, d\alpha \ge 0$ is supported on even $h$ with $|h| \le 2 i\, b^{L_b} \le 2 i N / (\log N)^4 = o(N / \log N)$ for every fixed $i \ge 1$;
2. By nonnegativity of each integer count $\int_0^1 G_b^j \overline{G_b}^{2 i - j} d\alpha \ge 0$ in the binomial expansion of $r_{2 i}^{(b), \mathrm{signed}}(0) = \int_0^1 (\frac{G_b + \overline{G_b}}{2})^{2 i} d\alpha$, the balanced-sign bound $r_{2 i}^{(b), \mathrm{diff}}(0) \le \frac{2^{2 i}}{\binom{2 i}{i}} r_{2 i}^{(b), \mathrm{signed}}(0) \ll_{b, i} L_b^i$ holds for every fixed $i \ge 1$ (via Lemma 3.1(4) of frozen [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md), valid for all fixed $m \ge 1$);
3. $\sum_{h \neq 0} r_{2 i}^{(b), \mathrm{diff}}(h) \mathfrak{S}(h) = O_{b, i}(L_b^{2 i})$ by Lemma 4.1 below;
hence the proof of Lemma 2.1 of [`signed_linnik_grh_all_bases_proof.md`](signed_linnik_grh_all_bases_proof.md) applies verbatim to $|G_b(\alpha)|^{2 i}$ for every fixed $i \ge 1$ under GRH, and **(P1)–(P2)** apply verbatim for every fixed $i \ge 1$ unconditionally.

---

## 3. Uniform & Mod-$p_0$ Support-Exclusion Reflection Lemmas

Fix $b \in \{6, 7, 10\}$ and put $G_b(\alpha) := \sum_{\nu = 1}^{L_b} e(b^\nu \alpha)$. For every integer $d \ge 1$ and $n \in \mathbb{Z}$, define the **one-prime** count
$$
r_d^{(b), +}(n) \;:=\; \sum_{\substack{N_1 < p \le N_2 \\ 1 \le \nu_1, \dots, \nu_d \le L_b \\ p + \sum_{i = 1}^d b^{\nu_i} = n}} \log p \;=\; \int_0^1 S(\alpha)\, G_b(\alpha)^d\, e(-n\alpha)\, d\alpha \;\ge\; 0,
$$
and put $\mathcal{I}_d^+ := \int_0^1 |S(\alpha)|^2 |G_b(\alpha)|^{2 d}\, d\alpha = \sum_{n \in \mathbb{Z}} r_d^{(b), +}(n)^2$. Set $O_N := \{1 \le n < N : 2 \nmid n\}$ and $E_N := \{2 \le n < N : 2 \mid n\}$, and let $p_0(b)$ denote the odd prime dividing $b - 1$ given by $p_0(6) := 5$ and $p_0(7) := p_0(10) := 3$.

**Lemma 3.1 (Uniform Fixed-$K$ Reflection).**
*For every fixed $d \ge 1$, $\sum_{n \in \mathbb{Z}} r_d^{(b), +}(n) = (1 + o(1)) N L_b^d$, and for every sufficiently large even $N$,*
$$
R_{2 d}^{(b), +}(N) \;\ge\; \bigl(4 - \mathcal{I}_d^+ / (N L_b^{2 d})\bigr) N L_b^{2 d} + o(N L_b^{2 d}).
\tag{3.1}
$$

**Lemma 3.2 (Mod-$p_0$ Support-Exclusion Reflection, Polignac Transfer, and Shift-Averaging).**
*Put $p_0 := p_0(b) \in \{3, 5\}$ and $\mathrm{cap}(b) := \frac{4 p_0}{p_0 - 1}$ (so $\mathrm{cap}(6) = 5$ and $\mathrm{cap}(7) = \mathrm{cap}(10) = 6$). For sufficiently large $N$:*
1. *(Strict support exclusion):* For every fixed $d \ge 1$, $r_d^{(b), +}$ is supported strictly inside $S_{d, p_0}(N) := \{n \in P_d(N) : n \not\equiv d \pmod{p_0}\}$, where $P_d(N) = O_N$ when $b \in \{6, 10\}$ or $d$ is even, $P_d(N) = E_N$ when $b = 7$ and $d$ is odd, and $|S_{d, p_0}(N)| = \frac{p_0 - 1}{2 p_0} N + O(1)$.
2. *(Symmetric Mod-$p_0$ reflection, $K = 2 d$, $d \ge 1$):* Whenever $N$ is even and $N \equiv 2 d \pmod{p_0}$, $n \mapsto N - n$ maps $S_{d, p_0}(N)$ bijectively onto itself, yielding
   $$
   R_{2 d}^{(b), +}(N) \;\ge\; \bigl(\mathrm{cap}(b) - \mathcal{I}_d^+ / (N L_b^{2 d})\bigr) N L_b^{2 d} + o(N L_b^{2 d}).
   \tag{3.2}
   $$
3. *(Asymmetric Mod-$3$ reflection for $b = 7$, $K = 2 d - 1$, $d \ge 2$):* Whenever $N$ is odd and $N \equiv 2 d - 1 \pmod 3$ (equivalently $N \equiv 2 d - 1 \pmod 6$), $n \mapsto N - n$ maps $S_{d-1, 3}(N)$ bijectively onto $S_{d, 3}(N)$ (each of cardinality $\frac{1}{3} N + O(1)$), so for any $\tau > 0$,
   $$
   R_{2 d - 1}^{(7), +}(N) \;\ge\; \frac{3(1 + \tau)^2 - \mathcal{I}_{d - 1}^+ / (N L_7^{2 d - 2}) - \tau^2 \mathcal{I}_d^+ / (N L_7^{2 d})}{2 \tau}\, N L_7^{2 d - 1} + o(N L_7^{2 d - 1}).
   \tag{3.3}
   $$
4. *(Shift-averaging over $s$ extra powers):* Fix $K \ge 1$, $s \ge 0$, and $m_0 := 2 p_0$. Suppose $R_K^{(b), +}(M) \ge (c_{\mathrm{cert}} + \eta) M L_b(M)^K$ (with $\eta > 0$) for all sufficiently large $M \equiv r_0 \pmod{m_0}$. Then for all sufficiently large $N \equiv r_0 + s b \pmod{m_0}$,
   $$
   R_{K + s}^{(b), +}(N) \;\ge\; c_{\mathrm{cert}}\, N L_b(N)^{K + s}.
   \tag{3.4}
   $$
5. *(All-positive Polignac–Linnik prime-difference transfer & fixed-$N$ shift-averaging):* Replacing $(N_1, N_2]$ by $(N_1', N_2']$ (where $N_1' := \lceil 2 X \rceil$ with $X := N / (\log N)^3$) and pairing $r_{d_1}^{\prime, +}(n)$ with $r_{d_2}^{\prime, -}(n - H') := \int_0^1 S'(\alpha) \overline{G_b(\alpha)}^{d_2} e(-(n - H')\alpha)\, d\alpha$ (which obeys $\|r_{d_2}^{\prime, -}\|_2^2 = \mathcal{I}_{d_2}^{\prime, +}$ and is supported strictly inside $\{n \in (0, N) : n \equiv H' + 1 - d_2 b \pmod 2,\; n \not\equiv H' - d_2 \pmod{p_0}\}$ whenever $|H'| + d_2 b^{L_b} < N_1'$), both `(3.1)` (for $H'$ even) and `(3.2)`–`(3.3)` (for $H' \equiv K b \pmod 2$ and $H' \equiv K \pmod{p_0}$) hold verbatim for $\sum_n r_{d_1}^{\prime, +}(n) r_{d_2}^{\prime, -}(n - H')$ uniformly over all $|H'| \le \frac{3}{2} X$, with discarded $p_1 = p_2$ diagonal error $O_{b, K}(N L_b^{K/2 + 1}) = o(N L_b^K)$ uniformly in $|H'| \le \frac{3}{2} X$ for all $K \ge 3$. Consequently, whenever $R_{K, \mathrm{diff}}^{(b), +}(N; H') \ge (c_{\mathrm{cert}} + \eta) N L_b(N)^K$ ($\eta > 0$) uniformly over all $|H'| \le \frac{3}{2} X$ with $H' \equiv r_0 \pmod{2 p_0}$, we have $R_{K + s, \mathrm{diff}}^{(b), +}(N; H) \ge c_{\mathrm{cert}} N L_b(N)^{K + s}$ for all sufficiently large $N$ and every $|H| \le X$ with $H \equiv r_0 + s b \pmod{2 p_0}$.

*Proof.*
- **(1)–(3)** For large $N$, $d b^{L_b} < N_1$ and every $p \in (N_1, N_2]$ satisfies $p > N_1 > p_0$, so $p \not\equiv 0 \pmod{p_0}$. Since $b^\nu \equiv 1 \pmod{p_0}$ for all $\nu \ge 1$, $n = p + \sum_{i=1}^d b^{\nu_i} \equiv p + d \not\equiv d \pmod{p_0}$, establishing strict support inside $S_{d, p_0}(N)$ with density $\rho := \lim_{N \to \infty} |S_{d, p_0}(N)| / N = \frac{p_0 - 1}{2 p_0}$ ($|S_{d, p_0}(N)| = \rho N + O(1)$). In the symmetric case ($2 \mid N$, $N \equiv 2 d \pmod{p_0}$), $n \mapsto N - n$ bijects $S_{d, p_0}(N)$ onto itself; setting $a(n) := r_d^{(b), +}(n)$ and $a^*(n) := a(N - n)$, Cauchy–Schwarz gives $2 R_{2 d}^{(b), +}(N) = \sum_{n \in S_{d, p_0}(N)} (a(n) + a^*(n))^2 - 2 \mathcal{I}_d^+ \ge (2 \sum_{n \in S_{d, p_0}(N)} a(n))^2 / |S_{d, p_0}(N)| - 2 \mathcal{I}_d^+$, and dividing by $2$ yields the leading coefficient $\frac{2}{\rho} = \frac{4 p_0}{p_0 - 1} = \mathrm{cap}(b)$ (`5` for $b = 6$, `6` for $b \in \{7, 10\}$; analogously $\rho = \frac{1}{2}$ gives $\frac{2}{1/2} = 4$ in Lemma 3.1). In the asymmetric case ($b = 7$, $2 \nmid N$, $N \equiv 2 d - 1 \pmod 3$, $\rho = \frac{1}{3}$), $n \mapsto N - n$ bijects $S_{d-1, 3}(N)$ onto $S_{d, 3}(N)$; setting $a(n) := r_{d - 1}^{(7), +}(n)$, $b^*(n) := r_d^{(7), +}(N - n)$, $L := L_7(N)$, and $P := \sum_{N_1 < p \le N_2} \log p = (1 + o(1)) N$ (so $\sum_S a/L^{d-1} = \sum_S b^*/L^d = P$), Cauchy–Schwarz on $a/L^{d-1} + \tau b^*/L^d$ over $S_{d - 1, 3}(N)$ gives $2 \tau R_{2 d - 1}^{(7), +}(N) / L^{2 d - 1} = \sum_{n \in S_{d - 1, 3}(N)} (a(n)/L^{d-1} + \tau b^*(n)/L^d)^2 - \mathcal{I}_{d - 1}^+/L^{2 d - 2} - \tau^2 \mathcal{I}_d^+/L^{2 d} \ge (1 + \tau)^2 P^2 / |S_{d - 1, 3}(N)| - \mathcal{I}_{d - 1}^+/L^{2 d - 2} - \tau^2 \mathcal{I}_d^+/L^{2 d}$, and dividing by $2 \tau$ and multiplying by $L^{2 d - 1}$ yields `(3.3)` with leading coefficient $\frac{(1 + \tau)^2}{2 \tau \rho} = \frac{3(1 + \tau)^2}{2 \tau}$.
- **(4)** If $s = 0$, `(3.4)` is immediate. For $s \ge 1$, set $L_b'' := \lfloor \log_b(N / (\log N)^5) \rfloor = (1 - o(1)) L_b(N)$. For every tuple $(\mu_1, \dots, \mu_s) \in \{1, \dots, L_b''\}^s$, put $N' := N - \sum_{j=1}^s b^{\mu_j}$. Then $N' \equiv N - s b \equiv r_0 \pmod{m_0}$, $N - s N / (\log N)^5 \le N' \le N - s b$, so $N' = (1 - o(1)) N$, $L_b(N') \le L_b(N)$ (since $x / (\log x)^4$ is increasing for $x > e^4$) with $L_b(N') = (1 - o(1)) L_b(N)$, $N_2(N') = N' - N_1(N') < N - N_1(N) = N_2(N)$ (since $N_1(N) - N_1(N') \le \frac{N - N'}{(\log N)^3} + 1 < N - N'$), and $N_1(N) - N_1(N') \ll_s N / (\log N)^8$. Restricting primes in $R_K^{(b), +}(N')$ from $(N_1(N'), N_2(N')]$ to $(N_1(N), N_2(N)]$ discards only pairs with $p_1$ or $p_2$ in the strip $(N_1(N'), N_1(N)]$ of length $O_s(N / (\log N)^8)$; counting integers in that strip and charging $(\log p_1)(\log p_2) \le (\log N)^2$ directly bounds the discarded contribution by $O_s(N (\log N)^{-6} L_b^K) = o(N L_b^K)$ uniformly in $(\mu_1, \dots, \mu_s)$. Summing over all $(L_b'')^s = (1 - o(1)) L_b(N)^s$ tuples $(\mu_1, \dots, \mu_s)$ yields $R_{K + s}^{(b), +}(N) \ge (c_{\mathrm{cert}} + \frac{\eta}{2} - o(1)) N L_b(N)^{K + s} \ge c_{\mathrm{cert}} N L_b(N)^{K + s}$.
- **(5)** For any $|H'| \le \frac{3}{2} X$, we have $|H'| + d_2 b^{L_b} \le \frac{3}{2} X + d_2 N / (\log N)^4 < 2 X \le N_1'$ for large $N$, so every $n = p_2 + H' - \sum_{j=1}^{d_2} b^{\nu_j}$ with $p_2 \in (N_1', N_2']$ satisfies $0 < n < N$, keeping the support of $r_{d_2}^{\prime, -}(n - H')$ strictly inside $(0, N)$. The reflection argument of Lemma 3.1(4) of [`positive_linnik_goldbach_b235_proof.md`](positive_linnik_goldbach_b235_proof.md) then applies verbatim uniformly over $|H'| \le \frac{3}{2} X$: $d_1 \equiv H' - d_2 \pmod{p_0} \iff H' \equiv d_1 + d_2 = K \pmod{p_0}$ aligns the excluded mod-$p_0$ classes, and the balanced-sign bound of Section 2 gives the $p_1 = p_2$ diagonal error $O_{b, K}(N L_b^{K/2 + 1}) = o(N L_b^K)$ uniformly in $H'$. For shift-averaging at fixed $N$, $(N_1', N_2']$, and $L_b(N)$ with $s \ge 1$ extra exponents $(\mu_1, \dots, \mu_s) \in \{1, \dots, L_b''\}^s$ ($L_b'' := \lfloor \log_b(N / (\log N)^5) \rfloor \le L_b(N)$) and any $|H| \le X$ with $H \equiv r_0 + s b \pmod{2 p_0}$, each shifted target $H' := H - \sum_{j=1}^s b^{\mu_j}$ obeys $H' \equiv r_0 \pmod{2 p_0}$ and $|H'| + d_2 b^{L_b} \le X + s N / (\log N)^5 + d_2 N / (\log N)^4 < \frac{3}{2} X + d_2 b^{L_b} < 2 X \le N_1'$. Applying the uniform seed bound at $(N, H')$ and summing over all $(L_b'')^s = (1 - o(1)) L_b(N)^s$ ordered tuples $(\mu_1, \dots, \mu_s)$ yields $R_{K + s, \mathrm{diff}}^{(b), +}(N; H) \ge (1 - o(1)) (c_{\mathrm{cert}} + \eta) N L_b(N)^{K + s} \ge c_{\mathrm{cert}} N L_b(N)^{K + s}$ for all sufficiently large $N$. $\square$

---

## 4. Positive-Sign Gram Limits, Self-Contained $B_{\mathrm{pos}, b}$, and 2D Complex De Bruijn Certificates

### 4.1 Positive-Sign Gram Sums and Self-Contained $B_{\mathrm{pos}, b}$

For $b \in \{6, 7, 10\}$, let $p_b$ be the unique odd prime dividing $b$ ($p_6 = 3, p_7 = 7, p_{10} = 5$), and put $\mathrm{pfac}_2(b) := \frac{2 p_b}{p_b - 1}$ (so $\mathrm{pfac}_2(b) = 3, \frac{7}{3}, \frac{5}{2}$) and $c_b^{\mathrm{fac}} := \frac{(p_b - 1)^2}{p_b (p_b - 2)}$ (so $c_b^{\mathrm{fac}} = \frac{4}{3}, \frac{36}{35}, \frac{16}{15}$). Write $\varphi_2(q) := \prod_{p \mid q}(p - 2)$ for odd squarefree $q \ge 1$, with $\varphi_2(1) := \operatorname{ord}_1(b) := 1$.

**Lemma 4.1 (Exact Positive-Sign Gram Formula & Self-Contained $B_{\mathrm{pos}, b}$ for $b \in \{6, 7, 10\}$).**
1. *For every odd squarefree $q \ge 1$ with $\gcd(q, 2 b) = 1$ and every $d \ge 1$, the Parseval divisor-bucket formula `(4.1)`, monotonicity $0 \le A_{\mathrm{pos}, b}^{(2 d)}(q) \le A_{\mathrm{pos}, b}^{(2)}(q)$, limit `(4.2)`, exact $d = 1$ total identity $1 + \sum_{q \ge 3 \text{ sqf},\, \gcd(q, 2 b) = 1} A_{\mathrm{pos}, b}^{(2)}(q) = c_b^{\mathrm{fac}} C_2 R_0^{(b)}$ with $R_0^{(b)} := \sum_{q \ge 1 \text{ sqf},\, \gcd(q, 2 b) = 1} (\varphi_2(q) \operatorname{ord}_q(b))^{-1}$, and exceptional-divisor vanishing of Lemma 4.1 of [`positive_linnik_goldbach_b235_proof.md`](positive_linnik_goldbach_b235_proof.md) hold verbatim.*
2. *Step 1 of [`certify_positive_linnik_b6710_exact_Q.py`](certify_positive_linnik_b6710_exact_Q.py) certifies and enforces by exact `require` regression guards at $Q_0 = P_1 = 2{,}000{,}000$ (using the uniform $2 \le b \le 10$ 4-piece self-contained tail bound of Section 4.2, Lemma 4.2 of frozen [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md)):*
   $$
   B_{\mathrm{pos}, 6} \;\le\; 1.41934736, \qquad
   B_{\mathrm{pos}, 7} \;\le\; 1.62661632, \qquad
   B_{\mathrm{pos}, 10} \;\le\; 1.68313983,
   $$
   *where $B_{\mathrm{pos}, b}$ denotes the exact rational upper bound on $c_b^{\mathrm{fac}} C_2 R_0^{(b)}$.*
   *(Moreover, for every $d \ge 1$ the trivial-subgroup cases $\operatorname{ord}_q(b) = 1$ have normalized character sums of modulus $1$ and the primitive-root cases $\operatorname{ord}_q(b) = q - 1$ have modulus $(q - 1)^{-1}$, giving the exact identities $A_{\mathrm{pos}, 6}^{(2 d)}(5) = \frac{1}{4}$, $A_{\mathrm{pos}, 6}^{(2 d)}(11) = 10^{-(2 d + 1)}$, $A_{\mathrm{pos}, 7}^{(2 d)}(3) = \frac{1}{2}$, $A_{\mathrm{pos}, 7}^{(2 d)}(5) = 4^{-(2 d + 1)}$, $A_{\mathrm{pos}, 10}^{(2 d)}(3) = \frac{1}{2}$, $A_{\mathrm{pos}, 10}^{(2 d)}(7) = 6^{-(2 d + 1)}$; Step 3 explicitly cross-checks these identities across the executable ranges $1 \le d \le 20$ for $b = 6$, $1 \le d \le 18$ for $b = 7$, and $1 \le d \le 38$ for $b = 10$.)*

### 4.2 Exact 2D Complex De Bruijn Polygonalization ($M = 24$ Angles)

**Lemma 4.2 (Exact $24$-Angle 2D Complex De Bruijn Measure Decay for $b \in \{6, 7, 10\}$).**
*For each $b \in \{6, 7, 10\}$ and $\gamma \in \{\frac{601}{1000}, \frac{501}{1000}\}$, put $\mathcal{E}_b(\gamma) := \{\alpha \in \mathbb{R}/\mathbb{Z} : |G_b(\alpha)| > h_b(\gamma)\, L_b\}$ with:*
- *$b = 6$ ($m = 4$, $N_{\mathrm{st}} = 1{,}296$): $h_6(\frac{601}{1000}) = \frac{89}{100} = 0.890$, $h_6(\frac{501}{1000}) = \frac{419}{500} = 0.838$;*
- *$b = 7$ ($m = 3$, $N_{\mathrm{st}} = 343$): $h_7(\frac{601}{1000}) = \frac{227}{250} = 0.908$, $h_7(\frac{501}{1000}) = \frac{861}{1000}$;*
- *$b = 10$ ($m = 3$, $N_{\mathrm{st}} = 1{,}000$): $h_{10}(\frac{601}{1000}) = \frac{47}{50} = 0.940$, $h_{10}(\frac{501}{1000}) = \frac{901}{1000}$.*

*Then $\operatorname{meas}(\mathcal{E}_b(\gamma)) \ll_b b^{-\gamma L_b} \ll_b N^{-\gamma} (\log N)^3$.*

*Proof.*
Identical to Lemma 4.2 of [`positive_linnik_goldbach_b235_proof.md`](positive_linnik_goldbach_b235_proof.md): $24$-angle polygonalization on $\mathbb{R}/\mathbb{Z}$ via circular angular distance $\operatorname{dist}_{\mathbb{R}/2\pi\mathbb{Z}}(\theta, 2\pi j / 24) \le \pi / 24$, measure-preserving reflection $\alpha \mapsto -\alpha$ on $\mathbb{R}/\mathbb{Z}$ reducing $24$ angles to $13$ ($j \in \{0, \dots, 12\}$), uniform base-$b$ Markov transitions $s_{\nu + 1} = (b s_\nu + a_{\nu + m + 1}) \bmod N_{\mathrm{st}}$ giving $\int_{\mathbb{R}/\mathbb{Z}} \exp(t_j \sum_{\nu = 1}^{L_b} \cos(2\pi(b^\nu \alpha - j/24)))\, d\alpha \le N_{\mathrm{st}}^{-1} \mathbf{1}^\top T^{L_b} \mathbf{1}$, outward-UP cell majorants $M_{j, \mathrm{hi}}(s)$ enclosed inside `certify_2d_complex_debruijn_base` using grid-point cosine upper bounds from `build_cos_2pi_grid_hi`, and all 78 strict Collatz–Wielandt transfer-matrix inequalities certified in Step 2 of [`certify_positive_linnik_b6710_exact_Q.py`](certify_positive_linnik_b6710_exact_Q.py) (noting $\max_j t_j = \frac{77}{10} \le 10$, strictly inside `exp_pos_bounds_hi`'s domain $[0, 10]$). $\square$

---

## 5. Proofs of Theorems 1, 2, and 3

Fix $b \in \{6, 7, 10\}$, and take either $d \in \{8, \dots, 38\}$ with the unconditional arcs $\mathfrak{M}_{\varepsilon, N}, \mathfrak{m}_{\varepsilon, N}$ ($\gamma = \frac{601}{1000}$, $\delta_M \in \{0, \frac{11}{25}\}$), or $d \in \{6, \dots, 23\}$ with the GRH arcs $\mathfrak{M}_{\mathrm{G}}, \mathfrak{m}_{\mathrm{G}}$ ($\gamma = \frac{501}{1000}$, $\delta_M \in \{0, \frac{1}{2}\}$). Put $Q_{\mathrm{fin}} := 400$ and $A_{\mathrm{tail}, b} := (B_{\mathrm{pos}, b} - 1) - \sum_{3 \le q \le 400 \text{ sqf},\, \gcd(q, 2 b) = 1} A_{\mathrm{pos}, b}^{(2)}(q) \ge 0$. Decomposing $\mathcal{I}_d^+ = \int_{\mathfrak{M}} + \int_{\mathfrak{m} \cap \mathcal{E}_b(\gamma)} + \int_{\mathfrak{m} \setminus \mathcal{E}_b(\gamma)}$ identically to Section 5 of [`positive_linnik_goldbach_b235_proof.md`](positive_linnik_goldbach_b235_proof.md) (with zero leading-order $h = 0$ major-arc loss since $d \ge 6 \ge 3$, negligible $\mathfrak{m} \cap \mathcal{E}_b(\gamma)$ by Lemma 4.2, and minor-arc $h = 0$ diagonal $r_2^{(b), \mathrm{diff}}(0) = L_b$ plus off-diagonal **(P3)/(G2)** with $C_{1, \mathrm{eff}} = C_1 + 10^{-4}$) yields $\limsup_{N \to \infty} \mathcal{I}_d^+ / (N L_b^{2 d}) \le I_{d, \mathrm{ub}}^+$, where
$$
\mathrm{Maj}_d^+ \;:=\; \mathrm{pfac}_2(b)\!\left(1 + \sum_{\substack{3 \le q \le 400 \text{ sqf} \\ \gcd(q, 2 b) = 1}} A_{\mathrm{pos}, b}^{(2 d)}(q) + A_{\mathrm{tail}, b}\right),
$$
$$
I_{d, \mathrm{ub}}^+ \;:=\; \mathrm{Maj}_d^+ + h_b(\gamma)^{2 d - 2}\!\left(\frac{C_{1, \mathrm{eff}} - 2}{2}\,\mathrm{pfac}_2(b)\,B_{\mathrm{pos}, b} + (1 - \delta_M)\log_{\mathrm{hi}} b\right).
$$
Executing [`certify_positive_linnik_b6710_exact_Q.py`](certify_positive_linnik_b6710_exact_Q.py) under `python -B -W error -O` (SHA-256 `8666C84A3E577EE62BABBA15FB14B85014CC191A1852259EB5993E9DBE31C7B7`, AST `0` float literals / `0` `float` names / `0` `assert` / `0` `/`, exit code `0`) certifies all three $B_{\mathrm{pos}, b}$ ceilings (with explicit regression guards), all 78 complex De Bruijn transfer-matrix inequalities, all exact positive-sign Gram tables up to $Q_{\mathrm{fin}} = 400$ and hand-computed cross-checks, and all 38 locked strict lower bounds in Theorems 1 and 2. Substituting into Lemmas 3.1 and 3.2 completes the proofs of Theorems 1, 2, and 3 and Corollaries 1.1 and 2.1. $\blacksquare$

---

## Primary Literature & Frozen Upstream References

- **[Dav00]** H. Davenport, *Multiplicative Number Theory*, 3rd ed., Springer GTM **74** (2000), Ch. 25.
- **[JT26]** D. R. Johnston and T. S. Trudgian, *An update on the Linnik–Goldbach problem*, `arXiv:2605.17825v2` (2026).
- **[LL26]** H. Li and Z. Liu, *6 powers of 2 in the Linnik–Goldbach problem*, `arXiv:2610.15784` (2026).
- **[PR03]** J. Pintz and I. Z. Ruzsa, *On Linnik's approximation to Goldbach's problem, I*, Acta Arithmetica **109** (2003), 169–194.
- **[PR20]** J. Pintz and I. Z. Ruzsa, *On Linnik's approximation to Goldbach's problem, II*, Acta Math. Hungar. **161** (2020), 569–582.
- **Frozen upstream packages:** [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) (Package #20), [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md) (Package #24), [`signed_linnik_grh_all_bases_proof.md`](signed_linnik_grh_all_bases_proof.md) (Package #25), [`positive_linnik_goldbach_b235_proof.md`](positive_linnik_goldbach_b235_proof.md) (Package #27).
