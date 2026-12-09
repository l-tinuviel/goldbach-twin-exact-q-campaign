# Classical All-Positive-Sign ($+b^{\nu_j}$ Only) Linnik–Goldbach and Polignac–Linnik Across Bases $b \in \{2, 3, 5\}$ (Unconditional & GRH, Zero External $R_0(b)$) in Pure Exact $\mathbb{Q}$

Whereas our frozen packages [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md), [`signed_linnik_k4_grh_proof.md`](signed_linnik_k4_grh_proof.md), [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md), [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md), and [`signed_linnik_grh_all_bases_proof.md`](signed_linnik_grh_all_bases_proof.md) treat the **signed** equation $N = p_1 + p_2 + \sum_{j=1}^K \varepsilon_j b^{\nu_j}$ ($\varepsilon_j \in \{-1, +1\}$), this document establishes **classical all-positive-sign** representations ($N = p_1 + p_2 + \sum_{j=1}^K b^{\nu_j}$, **every sign $+$, zero minus signs**) and **all-positive-sign Polignac–Linnik prime-difference representations** ($p_1 - p_2 + \sum_{j=1}^K b^{\nu_j} = H$) across bases $b \in \{2, 3, 5\}$, both **unconditionally** and under **GRH**, with **zero external $R_0(b)$ singular-series citations** and 100% pure exact-$\mathbb{Q}$ certification:

1. **Theorem 1 (Unconditional All-Positive-Sign Linnik–Goldbach, Zero External $R_0(b)$):**
   - **Base $b = 2$ (Even $N$, $K = 8$):** Every sufficiently large even integer $N$ is representable as $N = p_1 + p_2 + \sum_{j=1}^8 2^{\nu_j}$ across **all four regimes** (from $\ge 0.232\, N L_2^8$ at Ours+$\delta_M = \frac{11}{25}$ down to the common four-regime floor $\ge 0.090\, N L_2^8$ even under Johnston–Trudgian $C_1 = 6.7814$ and $\delta_M = 0$) — providing an independent 100% pure exact-$\mathbb{Q}$, zero-external-$R_0$ proof of Pintz–Ruzsa's $K = 8$ landmark [PR20];
   - **Base $b = 3$ (All Parities: Even $N$ with $K = 14$, Odd $N$ with $K = 15$):** Every sufficiently large integer $N$ — regardless of parity — is representable as $N = p_1 + p_2 + \sum_{j=1}^{K(N)} 3^{\nu_j}$ across **all four regimes** (from $\ge 0.145\, N L_3^{14}$ down to the common four-regime floor $\ge 0.072\, N L_3^{14}$ for even $N$, and from $\ge 0.257\, N L_3^{15}$ down to the common four-regime floor $\ge 0.196\, N L_3^{15}$ for odd $N$);
   - **Base $b = 5$ (All Parities: Even $N$ with $K = 16$, Odd $N$ with $K = 15$):** Every sufficiently large even integer $N$ is representable as $N = p_1 + p_2 + \sum_{j=1}^{16} 5^{\nu_j}$ across **all four regimes** (from $\ge 0.241\, N L_5^{16}$ down to the common four-regime floor $\ge 0.099\, N L_5^{16}$), while every sufficiently large **odd** integer $N$ is representable with $K = 15$ all-positive powers of $5$ under both sieve inputs with $\delta_M = \frac{11}{25}$ ($\ge 0.063\, N L_5^{15}$ under our Mode R $C_1 < 6.599430$, and $\ge 0.017\, N L_5^{15}$ under Johnston–Trudgian $C_1 = 6.7814$).
2. **Theorem 2 (GRH All-Positive-Sign Power-Count Reductions):** Assuming GRH:
   - **Base $b = 2$ (Even $N$, $K = 6$):** Every sufficiently large even integer $N$ is representable as $N = p_1 + p_2 + \sum_{j=1}^6 2^{\nu_j}$ ($\ge 0.114\, N L_2^6$ at Ours+$\delta_M = \frac{1}{2}$, $\ge 0.018\, N L_2^6$ at Ours+$\delta_M = 0$, $\ge 0.048\, N L_2^6$ at JT+$\delta_M = \frac{1}{2}$) — strictly improving the classical $K = 7$ GRH benchmark of Heath-Brown–Puchta [HBP02] and Pintz–Ruzsa [PR03] by one full positive power of $2$ (with no lower-bound optimality claimed relative to [LL26]'s $K = 5$ under GRH);
   - **Base $b = 3$ (All Parities: Even $N$ with $K = 10$, Odd $N$ with $K = 11$):** Cutting **four full positive powers of $3$** across both parities ($\ge 0.062\, N L_3^{10}$ at Ours+$\delta_M = \frac{1}{2}$, $\ge 0.004\, N L_3^{10}$ at Ours+$\delta_M = 0$, $\ge 0.030\, N L_3^{10}$ at JT+$\delta_M = \frac{1}{2}$ for even $N$; and from $\ge 0.178\, N L_3^{11}$ down to the common four-regime floor $\ge 0.110\, N L_3^{11}$ for odd $N$);
   - **Base $b = 5$ (All Parities: Even $N$ with $K = 12$, Odd $N$ with $K = 11$):** Cutting **four full positive powers of $5$** across both parities (from $\ge 0.344\, N L_5^{12}$ down to the common four-regime floor $\ge 0.201\, N L_5^{12}$ across all four regimes for even $N$, and $\ge 0.097\, N L_5^{11}$ at Ours+$\delta_M = \frac{1}{2}$ / $\ge 0.051\, N L_5^{11}$ at JT+$\delta_M = \frac{1}{2}$ for odd $N$).
3. **Theorem 3 (All-Positive-Sign Polignac–Linnik Prime-Difference Transfer, Unconditional & GRH):** Every certified configuration $(b, K, \text{parity})$ in Theorems 1 and 2 transfers verbatim to the all-positive-sign prime-difference equation $p_1 - p_2 + \sum_{j=1}^K b^{\nu_j} = H$ ($p_1 \neq p_2$) for every integer shift $|H| \le N / (\log N)^3$ matching parity, with discarded $p_1 = p_2$ diagonal error $O_{b, K}(N L_b^{K/2 + 1}) = o(N L_b^K)$.

All **34 certification regimes** across all ten configurations (plus explicit regression guards for all three $B_{\mathrm{pos}, b}$ ceilings) are verified in 100% pure exact $\mathbb{Q}$ by [`certify_positive_linnik_b235_exact_Q.py`](certify_positive_linnik_b235_exact_Q.py) (SHA-256 `55438BBEB2AFAB01967BEA90D11C157976D3FE2ED7D515017B2AEEA7D42701E9`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, stdlib only, `python -B -W error -O` clean).

---

## 1. Statements of Main Theorems

For $b \in \{2, 3, 5\}$ and sufficiently large $N$, put $L_b := \lfloor \log_b(N / (\log N)^4) \rfloor$, $N_1 := \lceil N / (\log N)^3 \rceil$, $N_2 := N - N_1$, and define the all-positive-sign weighted **two-prime** representation count
$$
R_K^{(b), +}(N) \;:=\; \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ 1 \le \nu_1, \dots, \nu_K \le L_b \\ p_1 + p_2 + \sum_{j=1}^K b^{\nu_j} = N}} (\log p_1)(\log p_2).
$$

**Theorem 1 (Unconditional All-Positive-Sign Linnik–Goldbach for $b \in \{2, 3, 5\}$).**
*Using Pintz–Ruzsa 2020 major arcs [PR20] (with $\delta_M = \frac{11}{25}$ from [PR20, eq. (4.8)] / [LL26, Lemma 4.3], or $\delta_M = 0$), Vinogradov–Vaughan minor arcs [PR20, Lemma 2, eq. (3.1); Dav00, Ch. 25], our self-contained exact-$\mathbb{Q}$ bounds $B_{\mathrm{pos}, b}$ at $Q_0 = P_1 = 2{,}000{,}000$, exact $24$-angle 2D complex De Bruijn certificates at $\gamma = \frac{601}{1000}$, and either our frozen upstream `grid_scale = 5` Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ or Johnston–Trudgian's $C_1 = 6.7814$ (each with $+10^{-4}$ absorption), for every sufficiently large integer $N$ of the stated parity, $R_K^{(b), +}(N)$ satisfies:*

| Base $b$ & Parity / Power Count $K$ | Reflection Split | Ours $C_1, \delta_M = \frac{11}{25}$ | Ours $C_1, \delta_M = 0$ | JT $6.7814, \delta_M = \frac{11}{25}$ | JT $6.7814, \delta_M = 0$ |
|---|---|---:|---:|---:|---:|
| **$b = 2$, Even $N$, $K = 8$** | $4 + 4$ | $\ge \mathbf{0.232}\, N L_2^8$ | $\ge \mathbf{0.152}\, N L_2^8$ | $\ge \mathbf{0.170}\, N L_2^8$ | $\ge \mathbf{0.090}\, N L_2^8$ |
| **$b = 3$, Even $N$, $K = 14$** | $7 + 7$ | $\ge \mathbf{0.145}\, N L_3^{14}$ | $\ge \mathbf{0.100}\, N L_3^{14}$ | $\ge \mathbf{0.117}\, N L_3^{14}$ | $\ge \mathbf{0.072}\, N L_3^{14}$ |
| **$b = 3$, Odd $N$, $K = 15$** | $7 + 8$ ($\tau = \frac{5}{4}$) | $\ge \mathbf{0.257}\, N L_3^{15}$ | $\ge \mathbf{0.219}\, N L_3^{15}$ | $\ge \mathbf{0.233}\, N L_3^{15}$ | $\ge \mathbf{0.196}\, N L_3^{15}$ |
| **$b = 5$, Even $N$, $K = 16$** | $8 + 8$ | $\ge \mathbf{0.241}\, N L_5^{16}$ | $\ge \mathbf{0.140}\, N L_5^{16}$ | $\ge \mathbf{0.200}\, N L_5^{16}$ | $\ge \mathbf{0.099}\, N L_5^{16}$ |
| **$b = 5$, Odd $N$, $K = 15$** | $7 + 8$ ($\tau = \frac{11}{10}$) | $\ge \mathbf{0.063}\, N L_5^{15}$ | — | $\ge \mathbf{0.017}\, N L_5^{15}$ | — |

**Theorem 2 (GRH All-Positive-Sign Power-Count Reductions for $b \in \{2, 3, 5\}$).**
*Assume GRH. Using Pintz–Ruzsa 2003 GRH major/minor arcs [PR03] (with $\delta_M = \frac{1}{2}$ from [LL26, Lemma 4.4, eq. (39)], or $\delta_M = 0$), our self-contained $B_{\mathrm{pos}, b}$, exact $24$-angle 2D complex De Bruijn certificates at $\gamma = \frac{501}{1000}$, and $C_1$ as in Theorem 1, for every sufficiently large integer $N$ of the stated parity, $R_K^{(b), +}(N)$ satisfies:*

| Base $b$ & Parity / Power Count $K$ | Reflection Split | Ours $C_1, \delta_M = \frac{1}{2}$ | Ours $C_1, \delta_M = 0$ | JT $6.7814, \delta_M = \frac{1}{2}$ | JT $6.7814, \delta_M = 0$ |
|---|---|---:|---:|---:|---:|
| **$b = 2$, Even $N$, $K = 6$** | $3 + 3$ | $\ge \mathbf{0.114}\, N L_2^6$ | $\ge \mathbf{0.018}\, N L_2^6$ | $\ge \mathbf{0.048}\, N L_2^6$ | — |
| **$b = 3$, Even $N$, $K = 10$** | $5 + 5$ | $\ge \mathbf{0.062}\, N L_3^{10}$ | $\ge \mathbf{0.004}\, N L_3^{10}$ | $\ge \mathbf{0.030}\, N L_3^{10}$ | — |
| **$b = 3$, Odd $N$, $K = 11$** | $5 + 6$ ($\tau = \frac{3}{2}$) | $\ge \mathbf{0.178}\, N L_3^{11}$ | $\ge \mathbf{0.134}\, N L_3^{11}$ | $\ge \mathbf{0.154}\, N L_3^{11}$ | $\ge \mathbf{0.110}\, N L_3^{11}$ |
| **$b = 5$, Even $N$, $K = 12$** | $6 + 6$ | $\ge \mathbf{0.344}\, N L_5^{12}$ | $\ge \mathbf{0.238}\, N L_5^{12}$ | $\ge \mathbf{0.306}\, N L_5^{12}$ | $\ge \mathbf{0.201}\, N L_5^{12}$ |
| **$b = 5$, Odd $N$, $K = 11$** | $5 + 6$ ($\tau = \frac{8}{7}$) | $\ge \mathbf{0.097}\, N L_5^{11}$ | — | $\ge \mathbf{0.051}\, N L_5^{11}$ | — |

**Theorem 3 (All-Positive-Sign Polignac–Linnik Prime-Difference Transfer, Unconditional & GRH).**
*For every certified row $(b, K, \text{parity})$ and certified leading coefficient $c_{\mathrm{cert}} > 0$ in Theorem 1 (unconditionally) or Theorem 2 (under GRH), put $N_1' := \lceil 2 N / (\log N)^3 \rceil$ and $N_2' := N - N_1'$. Then for every sufficiently large integer $N$ (of arbitrary parity) and every integer shift $H$ satisfying $|H| \le N / (\log N)^3$ and the parity condition matching $(b, K)$ (namely $H \equiv 0 \pmod 2$ for even $K$ or $b = 2$, and $H \equiv 1 \pmod 2$ for odd $K$ with $b \in \{3, 5\}$),*
$$
R_{K, \mathrm{diff}}^{(b), +}(N; H) \;:=\; \sum_{\substack{N_1' < p_1, p_2 \le N_2',\; p_1 \neq p_2 \\ 1 \le \nu_1, \dots, \nu_K \le L_b \\ p_1 - p_2 + \sum_{j=1}^K b^{\nu_j} = H}} (\log p_1)(\log p_2)
\;\ge\; c_{\mathrm{cert}}\, N L_b^K.
$$

---

## 2. Imported Circle-Method & Sieve Inputs

Set $S(\alpha) := \sum_{N_1 < p \le N_2} (\log p)\, e(p\alpha)$ (and $S'(\alpha) := \sum_{N_1' < p \le N_2'} (\log p)\, e(p\alpha)$ for Theorem 3), $R(h) := \int_0^1 |S(\alpha)|^2 e(-h\alpha)\,d\alpha$ (and identically for $S'$), $C_2 := \prod_{p > 2}(1 - (p - 1)^{-2})$, and $\mathfrak{S}(h) := 2 C_2 \prod_{p \mid h,\, p > 2} \frac{p - 1}{p - 2}$ for even $h \neq 0$. We import the exact same analytic inputs as our frozen packages [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md) (Section 2, **(P1)–(P3)**) and [`signed_linnik_grh_all_bases_proof.md`](signed_linnik_grh_all_bases_proof.md) (Section 2, **(G1)–(G2)** and Lemma 2.1):
- **Unconditional arcs **(P1)–(P2)**:** For any fixed sufficiently small $\varepsilon > 0$ and large $N$, disjoint major arcs $\mathfrak{M}_{\varepsilon, N}$ with $P \in [N^{11/25}, N^{4/9 - 1/450}]$, $R_{\mathfrak{M}}(h) := \int_{\mathfrak{M}_{\varepsilon, N}} |S(\alpha)|^2 e(-h\alpha)\,d\alpha$, $(\delta_M - o(1)) N \log N \le R_{\mathfrak{M}}(0) \le R(0) = (1 + o(1)) N \log N$ ($\delta_M \in \{0, \frac{11}{25}\}$), $|R_{\mathfrak{M}}(h) - N \mathfrak{S}(h)| \le \varepsilon N \mathfrak{S}(h)$ for all even $0 < |h| \le 16\, b^{L_b}$ outside $O_\varepsilon(1)$ exceptional divisors $r_\ell \mid c_\varepsilon h$ (with $q_\ell := \operatorname{rad}_{\mathrm{odd}}(r_\ell) \to \infty$), $|R_{\mathfrak{M}}(h)| \ll_\varepsilon N \mathfrak{S}(h)$ for all even $0 < |h| \le 16\, b^{L_b}$, and $|S(\alpha)| \ll N^{4/5}(\log N)^4$ on $\mathfrak{m}_{\varepsilon, N} := (0, 1] \setminus \mathfrak{M}_{\varepsilon, N}$ (and identically for $S'$).
- **GRH arcs **(G1)**:** Single disjoint major/minor-arc decomposition $\mathfrak{M}_{\mathrm{G}}, \mathfrak{m}_{\mathrm{G}}$ with $P := N^{1/2} (\lfloor \log_2 N \rfloor)^{-8}$ and $Q_{\mathrm{G}} := N^{1/2}$, obeying Lemma 2.1 of [`signed_linnik_grh_all_bases_proof.md`](signed_linnik_grh_all_bases_proof.md) (replacing $G_{\mathrm{sym}, b}(\alpha)^{2 i}$ verbatim by $|G_b(\alpha)|^{2 i}$ for $i \in \{1, 2, 3, 4, 5, 6\}$, since $r_{2 i}^{(b), \mathrm{diff}}(h) \ge 0$ is supported on even $h$ with $|h| \le 12\, b^{L_b} = o(N / \log N)$ and obeys the exact balanced-sign comparison below:
  $$
  r_{2 i}^{(b), \mathrm{signed}}(0)
  \;=\; \int_0^1 \!\left(\frac{G_b(\alpha) + \overline{G_b(\alpha)}}{2}\right)^{2 i} d\alpha
  \;=\; 2^{-2 i} \sum_{j = 0}^{2 i} \binom{2 i}{j} \int_0^1 G_b(\alpha)^j \overline{G_b(\alpha)}^{2 i - j} d\alpha
  \;\ge\; \frac{\binom{2 i}{i}}{2^{2 i}}\, r_{2 i}^{(b), \mathrm{diff}}(0),
  $$
  because every summand $\int_0^1 G_b^j \overline{G_b}^{2 i - j} d\alpha = \#\{\sum_{a=1}^j b^{\nu_a} = \sum_{c=1}^{2i-j} b^{\mu_c}\} \ge 0$ is nonnegative; hence $r_{2 i}^{(b), \mathrm{diff}}(0) \le \frac{2^{2 i}}{\binom{2 i}{i}} r_{2 i}^{(b), \mathrm{signed}}(0) \ll_{b, i} L_b^i$ by Lemma 3.1(4) of frozen [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md), and $\sum_{h \neq 0} r_{2 i}^{(b), \mathrm{diff}}(h) \mathfrak{S}(h) = O_{b, i}(L_b^{2 i})$ by Lemma 4.1 below).
- **Uniform prime-difference upper bound **(P3)/(G2)**:** Restricting $p_1, p_2$ to $(N_1, N_2]$ (or $(N_1', N_2']$) and bounding $(\log p_1)(\log p_2) \le (\log N)^2$ converts the unweighted uniform prime-difference bound $\#\{p_1, p_2 \le N : p_1 - p_2 = h\} \le (C_1 + o(1)) \frac{C_2 N}{(\log N)^2} \prod_{p \mid h,\, p > 2} \frac{p - 1}{p - 2}$ into $R(h) \le (\frac{C_1}{2} + o(1)) N \mathfrak{S}(h)$ uniformly for all even $0 < |h| < N$, with $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ (frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md), Theorem 1, Mode R) or $C_1 = 6.7814$ ([JT26, Proposition 2]).

---

## 3. All-Positive Reflection & Shift-Transfer Inequalities

Fix $b \in \{2, 3, 5\}$ and put $G_b(\alpha) := \sum_{\nu = 1}^{L_b} e(b^\nu \alpha)$. For every integer $d \ge 1$ and $n \in \mathbb{Z}$, define the **one-prime** representation count
$$
r_d^{(b), +}(n) \;:=\; \sum_{\substack{N_1 < p \le N_2 \\ 1 \le \nu_1, \dots, \nu_d \le L_b \\ p + \sum_{i=1}^d b^{\nu_i} = n}} \log p \;=\; \int_0^1 S(\alpha)\, G_b(\alpha)^d\, e(-n\alpha)\, d\alpha \;\ge\; 0,
$$
and put $\mathcal{I}_d^+ := \int_0^1 |S(\alpha)|^2 |G_b(\alpha)|^{2 d}\, d\alpha = \sum_{n \in \mathbb{Z}} r_d^{(b), +}(n)^2$ and $r_{2 d}^{(b), \mathrm{diff}}(h) := \int_0^1 |G_b(\alpha)|^{2 d} e(-h\alpha)\, d\alpha = \#\{(\vec{\nu}, \vec{\mu}) \in \{1, \dots, L_b\}^{2 d} : \sum_{i=1}^d b^{\nu_i} - \sum_{j=1}^d b^{\mu_j} = h\} \ge 0$. Set $O_N := \{1 \le n < N : 2 \nmid n\}$ and $E_N := \{2 \le n < N : 2 \mid n\}$.

**Lemma 3.1 (All-Positive Reflection & Prime-Difference Shift-Transfer).**
*For sufficiently large $N$:*
1. *For every $d \in \{1, \dots, 8\}$,* $\sum_{n \in \mathbb{Z}} r_d^{(b), +}(n) = (1 + o(1)) N L_b^d$, and $r_d^{(b), +}$ is supported strictly inside $O_N$ when $b = 2$ or $d$ is even, and strictly inside $E_N$ when $b \in \{3, 5\}$ and $d$ is odd.
2. *(Symmetric reflection for even $N$, $K = 2 d$, $d \in \{1, \dots, 8\}$):* Both $O_N$ ($|O_N| = N / 2$) and $E_N$ ($|E_N| = \frac{N}{2} - 1$) are preserved bijectively by $n \mapsto N - n$, giving
   $$
   R_{2 d}^{(b), +}(N) \;=\; \sum_{n \in \mathbb{Z}} r_d^{(b), +}(n)\, r_d^{(b), +}(N - n) \;\ge\; \bigl(4 - \mathcal{I}_d^+ / (N L_b^{2 d})\bigr) N L_b^{2 d} + o(N L_b^{2 d}).
   \tag{3.1}
   $$
3. *(Asymmetric reflection for odd $N$, $b \in \{3, 5\}$, $K = 2 d - 1$, $d \in \{2, \dots, 8\}$):* One of $r_{d-1}^{(b), +}, r_d^{(b), +}$ is supported in $O_N$ and the other in $E_N$ ($|O_N| = |E_N| = \frac{N - 1}{2}$, swapped bijectively by $n \mapsto N - n$). For any $\tau > 0$:
   $$
   R_{2 d - 1}^{(b), +}(N) \;=\; \sum_{n \in \mathbb{Z}} r_{d-1}^{(b), +}(n)\, r_d^{(b), +}(N - n) \;\ge\; \frac{2(1 + \tau)^2 - \mathcal{I}_{d-1}^+ / (N L_b^{2 d - 2}) - \tau^2 \mathcal{I}_d^+ / (N L_b^{2 d})}{2 \tau}\, N L_b^{2 d - 1} + o(N L_b^{2 d - 1}).
   \tag{3.2}
   $$
4. *(All-positive Polignac–Linnik shift transfer):* Replacing $(N_1, N_2]$ by $(N_1', N_2']$, define for $d_1, d_2 \in \{1, \dots, 8\}$ with $K := d_1 + d_2 \ge 3$ the shifted one-prime counts $r_{d_1}^{\prime, +}(n) := \int_0^1 S'(\alpha) G_b(\alpha)^{d_1} e(-n\alpha)\, d\alpha$ and $r_{d_2}^{\prime, -}(m) := \sum_{\substack{N_1' < p \le N_2' \\ 1 \le \mu_1, \dots, \mu_{d_2} \le L_b \\ p - \sum_{j=1}^{d_2} b^{\mu_j} = m}} \log p = \int_0^1 S'(\alpha) \overline{G_b(\alpha)}^{d_2} e(-m\alpha)\, d\alpha \ge 0$. Then $\|r_{d_2}^{\prime, -}\|_2^2 = \int_0^1 |S'(\alpha)|^2 |G_b(\alpha)|^{2 d_2} d\alpha = \mathcal{I}_{d_2}^{\prime, +}$ identically, and for every integer $|H| \le N / (\log N)^3$ matching parity, $\sum_{n \in \mathbb{Z}} r_{d_1}^{\prime, +}(n)\, r_{d_2}^{\prime, -}(n - H)$ obeys the exact same lower bounds `(3.1)` (for $d_1 = d_2 = d$) and `(3.2)` (for $d_1 = d - 1, d_2 = d \ge 2$) with $\mathcal{I}_d^{\prime, +}$. Moreover, the $p_1 = p_2$ diagonal contributes at most $O_{b, K}(N L_b^{K/2 + 1}) = o(N L_b^K)$ for all $K \ge 3$.

*Proof.*
- **(1)–(3)** Since $d b^{L_b} \le 8 N / (\log N)^4 < N_1$, every $n = p + \sum_{i=1}^d b^{\nu_i}$ satisfies $N_1 < n < N$, and its parity is $1 + d b \pmod 2$. Applying $2 a b = (a + b)^2 - a^2 - b^2$ on the supporting parity set $P_N \in \{O_N, E_N\}$ ($|P_N| = (\frac{1}{2} + o(1)) N$) and Cauchy–Schwarz $\sum_{n \in P_N} (r_{d_1}^{(b), +}(n) + \tau L_b^{d_1 - d_2} r_{d_2}^{(b), +}(N - n))^2 \ge |P_N|^{-1}((1 + \tau + o(1)) N L_b^{d_1})^2$ yields `(3.1)` (at $d_1 = d_2 = d, \tau = 1$) and `(3.2)` (at $d_1 = d - 1, d_2 = d \ge 2$).
- **(4)** Since $d_1 b^{L_b} < N_1'$ and $d_2 b^{L_b} + |H| < N_1'$, both $r_{d_1}^{\prime, +}(n)$ and $r_{d_2}^{\prime, -}(n - H)$ are supported strictly inside $(0, N)$ and lie in the same parity class $P_N \in \{O_N, E_N\}$ whenever $H \equiv K b \pmod 2$. Identical Cauchy–Schwarz reflection gives `(3.1)`–`(3.2)` for $\sum_n r_{d_1}^{\prime, +}(n) r_{d_2}^{\prime, -}(n - H) = \sum_{p_1 - p_2 + \sum b^{\nu_j} = H} (\log p_1)(\log p_2)$. For the $p_1 = p_2$ diagonal, put $m := \lceil K / 2 \rceil$; the balanced-sign bound $r_{2 m}^{(b), \mathrm{diff}}(0) \le \frac{2^{2 m}}{\binom{2 m}{m}} r_{2 m}^{(b), \mathrm{signed}}(0)$ of Section 2 and Lemma 3.1(4) of frozen [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md) show that the number of tuples $(\nu_1, \dots, \nu_K) \in \{1, \dots, L_b\}^K$ with $\sum_{j=1}^K b^{\nu_j} = H$ is
  $$
  \int_0^1 G_b(\alpha)^K e(-H\alpha)\, d\alpha
  \;\le\; \int_0^1 |G_b(\alpha)|^K d\alpha
  \;\le\; \bigl(r_{2 m}^{(b), \mathrm{diff}}(0)\bigr)^{K / (2 m)}
  \;\le\; \left(\frac{2^{2 m}}{\binom{2 m}{m}}\, r_{2 m}^{(b), \mathrm{signed}}(0)\right)^{K / (2 m)}
  \;\ll_{b, K}\; L_b^{K / 2}.
  $$
  Multiplying by $\sum_{p \le N} (\log p)^2 \ll N \log N \ll_b N L_b$ yields $O_{b, K}(N L_b^{K/2 + 1}) = o(N L_b^K)$ for all $K \ge 3$. $\square$

---

## 4. Positive-Sign Gram Limits, Self-Contained $B_{\mathrm{pos}, b}$, and 2D Complex De Bruijn Certificates

### 4.1 Positive-Sign Gram Sums and Self-Contained $B_{\mathrm{pos}, b}$

For $b \in \{2, 3, 5\}$, let $\mathrm{pfac}_2(b) := 2$ for $b = 2$ and $\mathrm{pfac}_2(b) := \frac{2 b}{b - 1}$ for $b \in \{3, 5\}$ (so $\mathrm{pfac}_2(b) = 2, 3, \frac{5}{2}$), and put $c_2^{\mathrm{fac}} := 1$ for $b = 2$ and $c_b^{\mathrm{fac}} := \frac{(b - 1)^2}{b(b - 2)}$ for $b \in \{3, 5\}$ (so $c_b^{\mathrm{fac}} = 1, \frac{4}{3}, \frac{16}{15}$). For every odd squarefree $q \ge 1$ with $\gcd(q, 2 b) = 1$, set $e := \operatorname{ord}_q(b)$, $z_q^+(r) := \frac{1}{e}\sum_{t = 1}^e e(r b^t / q)$, and $n_d^+(u) := \#\{(t_1, \dots, t_d) \in \{1, \dots, e\}^d : \sum_{i = 1}^d b^{t_i} \equiv u \pmod q\}$.

**Lemma 4.1 (Exact Positive-Sign Gram Formula & Self-Contained $B_{\mathrm{pos}, b}$).**
1. *For every odd squarefree $q \ge 1$ with $\gcd(q, 2 b) = 1$ and every integer $d \ge 1$,*
   $$
   A_{\mathrm{pos}, b}^{(2 d)}(q) \;:=\; \frac{1}{\varphi(q)^2} \sum_{\substack{r \bmod q \\ (r, q) = 1}} \bigl|z_q^+(r)\bigr|^{2 d}
   \;=\; \frac{1}{\varphi(q)^2\, e^{2 d}} \sum_{a \mid q} \mu(q / a)\, a \sum_{x \bmod a} \Bigl(\sum_{u \equiv x \pmod a} n_d^+(u)\Bigr)^2 \;\in\; \mathbb{Q}_{\ge 0}.
   \tag{4.1}
   $$
   *Moreover $A_{\mathrm{pos}, b}^{(2 d)}(1) = 1$, $0 \le A_{\mathrm{pos}, b}^{(2 d)}(q) \le A_{\mathrm{pos}, b}^{(2)}(q)$ (since $|z_q^+(r)| \le 1$), and for every $d \ge 1$,*
   $$
   \lim_{L_b \to \infty} \frac{1}{L_b^{2 d}} \sum_{h \neq 0} r_{2 d}^{(b), \mathrm{diff}}(h)\, \mathfrak{S}(h)
   \;=\; \mathrm{pfac}_2(b)\!\left(1 + \sum_{\substack{q \ge 3 \text{ sqf} \\ \gcd(q, 2 b) = 1}} A_{\mathrm{pos}, b}^{(2 d)}(q)\right),
   \tag{4.2}
   $$
   *with exact $d = 1$ total identity (writing $\varphi_2(q) := \prod_{p \mid q}(p - 2)$ for odd squarefree $q \ge 1$, with $\varphi_2(1) := \operatorname{ord}_1(b) := 1$)*
   $$
   1 + \sum_{\substack{q \ge 3 \text{ sqf} \\ \gcd(q, 2 b) = 1}} A_{\mathrm{pos}, b}^{(2)}(q)
   \;=\; c_b^{\mathrm{fac}}\, C_2\, R_0^{(b)},
   \qquad
   R_0^{(b)} \;:=\; \sum_{\substack{q \ge 1 \text{ sqf} \\ \gcd(q, 2 b) = 1}} \frac{1}{\varphi_2(q)\,\operatorname{ord}_q(b)},
   \tag{4.3}
   $$
   *and every sequence of odd squarefree $q_\ell(N) \to \infty$ obeys $\sum_{h \neq 0,\, q_\ell \mid c_\varepsilon h} r_{2 d}^{(b), \mathrm{diff}}(h)\mathfrak{S}(h) = o(L_b^{2 d})$.*
2. *Step 1 of [`certify_positive_linnik_b235_exact_Q.py`](certify_positive_linnik_b235_exact_Q.py) certifies and enforces by exact `require` regression guards at $Q_0 = P_1 = 2{,}000{,}000$ (using the 4-piece self-contained tail bound of Lemma 4.2 of frozen [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) for $2 \le b \le 5$ — whose tail estimates apply equally at $b = 2$, where the product over odd prime divisors of $b$ is empty so $c_2^{\mathrm{fac}} = 1$ and $\mathrm{pfac}_2(2) = 2$ — generalized uniformly to $2 \le b \le 10$ in Section 4.2, Lemma 4.2 of frozen [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md)):*
   $$
   B_{\mathrm{pos}, 2} \;\le\; 1.30712154, \qquad
   B_{\mathrm{pos}, 3} \;\le\; 1.10419200, \qquad
   B_{\mathrm{pos}, 5} \;\le\; 1.25643906,
   $$
   *where $B_{\mathrm{pos}, b}$ denotes the exact rational upper bound on $c_b^{\mathrm{fac}} C_2 R_0^{(b)}$.*

*Proof.*
For `(4.1)`, write $|z_q^+(r)|^{2 d} = e^{-2 d} \sum_{u, v \bmod q} n_d^+(u) n_d^+(v) e(r(u - v)/q)$, sum over $(r, q) = 1$ to obtain the Ramanujan sum $c_q(u - v) = \sum_{a \mid q} \mu(q / a) a \mathbf{1}_{u \equiv v \pmod a}$, and collect pairs $u \equiv v \equiv x \pmod a$. Every other claim of `(4.2)`–`(4.3)` and the exceptional-divisor vanishing follows identically to Lemma 4.1 of frozen [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) (with the positive-difference identity $\sum_{h \neq 0} r_2^{(b), \mathrm{diff}}(h) \mathfrak{S}(h) \sim \mathrm{pfac}_2(b) c_b^{\mathrm{fac}} C_2 R_0^{(b)} L_b^2$, noting that $b^{\nu_1} - b^{\nu_2} \equiv 0 \pmod q \iff \nu_1 \equiv \nu_2 \pmod{\operatorname{ord}_q(b)}$ has exact asymptotic density $1 / \operatorname{ord}_q(b)$ for every odd squarefree $q$ coprime to $2 b$). $\square$

### 4.2 Exact 2D Complex De Bruijn Polygonalization ($M = 24$ Angles)

**Lemma 4.2 (Exact $24$-Angle 2D Complex De Bruijn Measure Decay).**
*For each $b \in \{2, 3, 5\}$ and $\gamma \in \{\frac{601}{1000}, \frac{501}{1000}\}$, put $\mathcal{E}_b(\gamma) := \{\alpha \in \mathbb{R}/\mathbb{Z} : |G_b(\alpha)| > h_b(\gamma)\, L_b\}$ with:*
- *$b = 2$ ($m = 9$, $N_{\mathrm{st}} = 512$): $h_2(\frac{601}{1000}) = \frac{4}{5} = 0.800$, $h_2(\frac{501}{1000}) = \frac{727}{1000}$;*
- *$b = 3$ ($m = 6$, $N_{\mathrm{st}} = 729$): $h_3(\frac{601}{1000}) = \frac{821}{1000}$, $h_3(\frac{501}{1000}) = \frac{377}{500} = 0.754$;*
- *$b = 5$ ($m = 4$, $N_{\mathrm{st}} = 625$): $h_5(\frac{601}{1000}) = \frac{87}{100} = 0.870$, $h_5(\frac{501}{1000}) = \frac{102}{125} = 0.816$.*

*Then $\operatorname{meas}(\mathcal{E}_b(\gamma)) \ll_b b^{-\gamma L_b} \ll_b N^{-\gamma} (\log N)^3$.*

*Proof.*
For any $z = r e^{i\theta} \in \mathbb{C}$, choosing $j \in \{0, 1, \dots, 23\}$ minimizing the circular angular distance $\operatorname{dist}_{\mathbb{R}/2\pi\mathbb{Z}}(\theta, 2\pi j / 24) \le \pi / 24$ gives $\operatorname{Re}(e(-j/24) z) = r \cos(\theta - 2\pi j / 24) \ge |z| \cos(\pi / 24)$, so on $\mathbb{T} := \mathbb{R}/\mathbb{Z}$,
$$
\mathcal{E}_b(\gamma) \;\subseteq\; \bigcup_{j = 0}^{23} \mathcal{E}_{b, j}(\gamma), \qquad
\mathcal{E}_{b, j}(\gamma) \;:=\; \left\{\alpha \in \mathbb{R}/\mathbb{Z} : \sum_{\nu = 1}^{L_b} \cos\!\left(2\pi\!\left(b^\nu \alpha - \frac{j}{24}\right)\right) > h_b(\gamma)\cos\!\left(\frac{\pi}{24}\right) L_b\right\}.
$$
Under the measure-preserving reflection $\alpha \mapsto -\alpha$ on $\mathbb{R}/\mathbb{Z}$, $\cos(2\pi(-b^\nu \alpha - j/24)) = \cos(2\pi(b^\nu \alpha + j/24)) = \cos(2\pi(b^\nu\alpha - (24 - j)/24))$, so $\operatorname{meas}(\mathcal{E}_{b, 24 - j}(\gamma)) = \operatorname{meas}(\mathcal{E}_{b, j}(\gamma))$ for $1 \le j \le 11$. Hence it suffices to bound the $13$ angles $j \in \{0, 1, \dots, 12\}$.

For $\alpha$ uniform on $\mathbb{R}/\mathbb{Z}$ with base-$b$ digit expansion $\alpha = \sum_{k=1}^\infty a_k b^{-k}$ ($a_k \in \{0, \dots, b - 1\}$ i.i.d. uniform, valid a.e.), the successive length-$m$ state blocks $s_\nu \in \{0, \dots, N_{\mathrm{st}} - 1\}$ ($N_{\mathrm{st}} := b^m$) encoding $\{b^\nu \alpha\} \in I(s_\nu) := [\frac{s_\nu}{N_{\mathrm{st}}}, \frac{s_\nu + 1}{N_{\mathrm{st}}})$ start uniformly on $\{0, \dots, N_{\mathrm{st}} - 1\}$ at $\nu = 1$ and transition to $s_{\nu + 1} = (b s_\nu + a_{\nu + m + 1}) \bmod N_{\mathrm{st}}$, each with probability $1 / b$. On each closed cell $\overline{I(s)}$, the shifted cell $\overline{I(s)} - \frac{j}{24} \pmod 1$ has rational endpoints $A / D$ and $B / D$ where $D := 24 N_{\mathrm{st}}$ (divisible by $4$), $A := (24 s - j N_{\mathrm{st}}) \bmod D$, and $B := A + 24$. Since $\cos(2\pi u)$ has no interior local maximum on $(0, 1)$, its maximum over $\overline{I(s)} - \frac{j}{24}$ equals $+1$ if $A = 0$ or $B \ge D$ (so $0 \bmod 1$ lies in the closed shifted cell), and $\max(\cos(2\pi A / D), \cos(2\pi B / D))$ otherwise — enclosed outward-UP at scale $S_{\mathrm{HI}} = 10^{25}$ as $M_{j, \mathrm{hi}}(s)$ inside `certify_2d_complex_debruijn_base` using the grid-point cosine upper bounds supplied by `build_cos_2pi_grid_hi`. Defining the nonnegative transfer matrix $T$ with outgoing weights $T_{s, s'} = \frac{1}{b} \exp_{\mathrm{hi}}(t_j M_{j, \mathrm{hi}}(s))$ on the $b$ transitions $s \to (b s + a) \bmod N_{\mathrm{st}}$ ($0 \le a < b$), the exponential moment satisfies
$$
\int_{\mathbb{R}/\mathbb{Z}} \exp\!\left(t_j \sum_{\nu = 1}^{L_b} \cos\!\left(2\pi\!\left(b^\nu \alpha - \frac{j}{24}\right)\right)\right) d\alpha
\;\le\; \frac{1}{N_{\mathrm{st}}}\, \mathbf{1}^\top T^{L_b} \mathbf{1}.
$$
Step 2 of [`certify_positive_linnik_b235_exact_Q.py`](certify_positive_linnik_b235_exact_Q.py) certifies for every $b \in \{2, 3, 5\}$, both $\gamma \in \{\frac{601}{1000}, \frac{501}{1000}\}$, and every $j \in \{0, \dots, 12\}$ a positive integer witness $v \in \mathbb{Z}_{> 0}^{N_{\mathrm{st}}}$ satisfying $T v \le \Lambda_{\mathrm{hi}}(t_j, j)\, v$ with $\Lambda_{\mathrm{hi}}(t_j, j) < \exp_{\mathrm{lo}}(t_j h_b(\gamma) \cos_{\mathrm{lo}}(\pi / 24) - \gamma \log_{\mathrm{hi}} b)$ (all 78 transfer-matrix certificates passing strictly). Comparing $\mathbf{1}$ to $v$ gives $N_{\mathrm{st}}^{-1} \mathbf{1}^\top T^{L_b} \mathbf{1} \le (\max_s v_s / \min_s v_s)\, \Lambda_{\mathrm{hi}}(t_j, j)^{L_b}$, and Markov's inequality immediately yields $\operatorname{meas}(\mathcal{E}_{b, j}(\gamma)) \le (\max_s v_s / \min_s v_s)\, b^{-\gamma L_b} \ll_b b^{-\gamma L_b}$. Summing over the finite union of 24 angles proves the lemma. $\square$

---

## 5. Proofs of Theorems 1, 2, and 3

Fix $b \in \{2, 3, 5\}$, and take either $d \in \{3, 4, 5, 6, 7, 8\}$ with the unconditional arcs $\mathfrak{M} = \mathfrak{M}_{\varepsilon, N}$, $\mathfrak{m} = \mathfrak{m}_{\varepsilon, N}$ ($\gamma = \frac{601}{1000}$, $\delta_M \in \{0, \frac{11}{25}\}$), or $d \in \{3, 4, 5, 6\}$ with the GRH arcs $\mathfrak{M} = \mathfrak{M}_{\mathrm{G}}$, $\mathfrak{m} = \mathfrak{m}_{\mathrm{G}}$ ($\gamma = \frac{501}{1000}$, $\delta_M \in \{0, \frac{1}{2}\}$). Decompose $\mathcal{I}_d^+ = \int_{\mathfrak{M}} + \int_{\mathfrak{m} \cap \mathcal{E}_b(\gamma)} + \int_{\mathfrak{m} \setminus \mathcal{E}_b(\gamma)}$, and put $A_{\mathrm{tail}, b} := (B_{\mathrm{pos}, b} - 1) - \sum_{3 \le q \le 300 \text{ sqf},\, \gcd(q, 2 b) = 1} A_{\mathrm{pos}, b}^{(2)}(q) \ge 0$:

1. **Major arcs ($\mathfrak{M}$):** Since $d \ge 3$, $r_{2 d}^{(b), \mathrm{diff}}(0) R_{\mathfrak{M}}(0) \ll_{b, d} N L_b^{d + 1} = o(N L_b^{2 d})$ (zero leading-order $h = 0$ major-arc loss!). For $h \neq 0$, using **(P1)** (or Lemma 2.1(2) of [`signed_linnik_grh_all_bases_proof.md`](signed_linnik_grh_all_bases_proof.md)), Lemma 4.1(1), and $A_{\mathrm{pos}, b}^{(2 d)}(q) \le A_{\mathrm{pos}, b}^{(2)}(q)$ for all $q > 300$, the major-arc contribution divided by $N L_b^{2 d}$ is at most (plus $O_{b, d}(\varepsilon)$ unconditionally, or $o(1)$ under GRH):
   $$
   \mathrm{Maj}_d^+ \;:=\; \mathrm{pfac}_2(b)\!\left(1 + \sum_{\substack{3 \le q \le 300 \text{ sqf} \\ \gcd(q, 2 b) = 1}} A_{\mathrm{pos}, b}^{(2 d)}(q) + A_{\mathrm{tail}, b}\right).
   $$
2. **Exceptional minor arcs ($\mathfrak{m} \cap \mathcal{E}_b(\gamma)$):** By Lemma 4.2 together with **(P2)** ($\int_{\mathfrak{m} \cap \mathcal{E}_b} |S|^2 d\alpha \ll_b N^{8/5 - 601/1000}(\log N)^{11} = o(N)$) or **(G1)** ($\int_{\mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}_b} |S|^2 d\alpha \ll_b N^{3/2 - 501/1000}(\log N)^9 + N/\log N = o(N)$), $\int_{\mathfrak{m} \cap \mathcal{E}_b(\gamma)} |S|^2 |G_b|^{2 d} d\alpha = o(N L_b^{2 d})$.
3. **Main minor arcs ($\mathfrak{m} \setminus \mathcal{E}_b(\gamma)$):** On $\mathfrak{m} \setminus \mathcal{E}_b(\gamma)$, $|G_b(\alpha)|^{2 d} \le h_b(\gamma)^{2 d - 2} L_b^{2 d - 2} |G_b(\alpha)|^2$. **First** extending this nonnegative majorant to all of $\mathfrak{m} = (0, 1] \setminus \mathfrak{M}$ and **then** expanding into $h = 0$ and $h \neq 0$:
   - The $h = 0$ diagonal uses $r_2^{(b), \mathrm{diff}}(0) = L_b$ and $R(0) - R_{\mathfrak{M}}(0) \le (1 - \delta_M + o(1)) N \log N = (1 - \delta_M + o(1)) (\log b) N L_b$, contributing at most $h_b(\gamma)^{2 d - 2} (1 - \delta_M) \log_{\mathrm{hi}} b + o(1)$ (divided by $N L_b^{2 d}$);
   - The $h \neq 0$ off-diagonal uses **(P3)/(G2)** (with explicit $+10^{-4}$ charge $C_{1, \mathrm{eff}} = C_1 + 10^{-4}$) and **(P1)/(G1)** at $d = 1$ together with Lemma 4.1, contributing at most $h_b(\gamma)^{2 d - 2} \frac{C_{1, \mathrm{eff}} - 2}{2} \mathrm{pfac}_2(b) B_{\mathrm{pos}, b} + O_b(\varepsilon) + o(1)$.
4. **Conclusion:** Adding the three estimates (and letting $\varepsilon \downarrow 0$ in the unconditional case) yields $\limsup_{N \to \infty} \mathcal{I}_d^+ / (N L_b^{2 d}) \le I_{d, \mathrm{ub}}^+$, where
   $$
   I_{d, \mathrm{ub}}^+ \;:=\; \mathrm{Maj}_d^+ + h_b(\gamma)^{2 d - 2}\!\left(\frac{C_{1, \mathrm{eff}} - 2}{2}\,\mathrm{pfac}_2(b)\,B_{\mathrm{pos}, b} + (1 - \delta_M)\log_{\mathrm{hi}} b\right).
   $$
   Executing [`certify_positive_linnik_b235_exact_Q.py`](certify_positive_linnik_b235_exact_Q.py) under `python -B -W error -O` (SHA-256 `55438BBEB2AFAB01967BEA90D11C157976D3FE2ED7D515017B2AEEA7D42701E9`, AST `0` float literals / `0` `float` names / `0` `assert` / `0` `/`, exit code `0`, wall time $\approx 175\text{s}$) certifies all three self-contained $B_{\mathrm{pos}, b}$ bounds (with explicit regression guards), all 78 complex De Bruijn transfer-matrix inequalities, all exact positive-sign Gram tables and hand-computed cross-checks, and all 34 locked strict lower bounds in Theorems 1 and 2. Substituting into Lemma 3.1(2)–(4) completes the proofs of Theorems 1, 2, and 3. $\blacksquare$

---

## Primary Literature & Frozen Upstream References

- **[Dav00]** H. Davenport, *Multiplicative Number Theory*, 3rd ed., Springer GTM **74** (2000), Ch. 25.
- **[HBP02]** D. R. Heath-Brown and J.-C. Puchta, *Integers represented as a sum of primes and powers of two*, Asian J. Math. **6** (2002), 535–566.
- **[JT26]** D. R. Johnston and T. S. Trudgian, *An update on the Linnik–Goldbach problem*, `arXiv:2605.17825v2` (2026; to appear in *Acta Arithmetica*).
- **[LL26]** H. Li and Z. Liu, *6 powers of 2 in the Linnik–Goldbach problem*, `arXiv:2610.15784` (2026).
- **[PR03]** J. Pintz and I. Z. Ruzsa, *On Linnik's approximation to Goldbach's problem, I*, Acta Arithmetica **109** (2003), 169–194.
- **[PR20]** J. Pintz and I. Z. Ruzsa, *On Linnik's approximation to Goldbach's problem, II*, Acta Math. Hungar. **161** (2020), 569–582.
- **Frozen upstream packages:** [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) (Package #20), [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) (Package #23), [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md) (Package #24), [`signed_linnik_grh_all_bases_proof.md`](signed_linnik_grh_all_bases_proof.md) (Package #25).
