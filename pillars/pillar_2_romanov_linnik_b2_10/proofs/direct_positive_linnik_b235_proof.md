# Direct Circle Method Classical All-Positive-Sign ($+b^{\nu_j}$ Only) Linnik–Goldbach & Polignac–Linnik Across Prime Bases $b \in \{2, 3, 5\}$ — Unconditional $K = 7$ Powers of Two Beating Pintz–Ruzsa (2020) and Universal Power-Count Reductions in Pure Exact $\mathbb{Q}$

Upgrading our frozen reflection-method package [`positive_linnik_goldbach_b235_proof.md`](positive_linnik_goldbach_b235_proof.md) (Package #27) to the **Direct Circle Method** on $R_K^{(b), +}(N) = \int_0^1 S(\alpha)^2 G_b(\alpha)^K e(-N\alpha)\, d\alpha$ (Goldbach) and $R_{K, \mathrm{diff}}^{(b), +}(N; H) = \int_0^1 |S(\alpha)|^2 G_b(\alpha)^K e(-H\alpha)\, d\alpha - \mathrm{diag}$ (Polignac–Linnik) — powered directly by our frozen spectral $\vartheta_{\max} = \frac{233}{384}$ Mode R uniform prime-difference constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$, bucket-telescoped self-contained singular-series ceilings $B_{\mathrm{pos}, b}$ at $Q_0 = P_1 \in \{30\mathrm{M}, 5\mathrm{M}, 10\mathrm{M}\}$ (**zero external $R_0(b)$ citations**), and high-resolution $M \in \{72, 36\}$-angle 2D complex De Bruijn transfer-matrix certificates — this document establishes **36 locked strict regimes** across **11 configurations** for classical **all-positive-sign** ($+b^{\nu_j}$ only, **zero minus signs**) representations:

1. **Theorem 1 (Unconditional All-Positive-Sign Linnik–Goldbach for $b \in \{2, 3, 5\}$, Beating Pintz–Ruzsa 2020's $K = 8$ Landmark for $b = 2$):**
   - **Base $b = 2$ (Even $N$, $K = 7$):** Every sufficiently large even integer $N$ is representable as $N = p_1 + p_2 + \sum_{j=1}^{7} 2^{\nu_j}$ ($2^{\nu_j} \le N / (\log N)^4 = o(N)$) with $R_7^{(2), +}(N) \ge \mathbf{0.006}\, N L_2^7$ under our frozen spectral Mode R constant $C_1 < 6.599430$ (with $\delta_M = \frac{11}{25}$ and explicit $+10^{-6}$ charge) — beating Pintz–Ruzsa's $K = 8$ landmark [PR20] by one full power of two in 100% pure exact $\mathbb{Q}$ with zero external $R_0(2)$ citations! *(For historical context, Li–Liu [LL26, Theorems 1.1–1.2] recently established weighted $K = 6$ unconditionally and $K = 5$ under GRH for $b = 2$ using multi-level minor-arc machinery; here we prove $K = 7$ via the single-threshold Direct Circle Method in 100% pure exact $\mathbb{Q}$, where substituting Johnston–Trudgian's $C_1 = 6.7814$ yields `-0.066344`, highlighting the decisive impact of our $\vartheta_{\max} = \frac{233}{384}$ constant. At $K = 8$, all four regimes pass with $\ge 0.293$ up to $\ge 0.425\, N L_2^8$.)*
   - **Base $b = 3$ (All Parities: Odd $N$ with $K = 11$, Even $N$ with $K = 12$):** Every sufficiently large integer $N$ — regardless of parity — is representable with **$K = 11$** (odd $N$, **cutting four full powers of $3$** vs. Package #27, all four regimes $\ge 0.054$ to $\ge 0.178\, N L_3^{11}$) or **$K = 12$** (even $N$, **cutting two full powers of $3$** vs. Package #27, all four regimes $\ge 0.317$ to $\ge 0.419\, N L_3^{12}$).
   - **Base $b = 5$ (All Parities: Odd $N$ with $K = 13$, Even $N$ with $K = 14$):** Every sufficiently large integer $N$ — regardless of parity — is representable with **$K = 13$** (odd $N$, **cutting two full powers of $5$**, all four regimes $\ge 0.007$ to $\ge 0.208\, N L_5^{13}$) or **$K = 14$** (even $N$, **cutting two full powers of $5$**, all four regimes $\ge 0.255$ to $\ge 0.429\, N L_5^{14}$).
2. **Theorem 2 (GRH Direct-Circle-Method All-Positive-Sign Power-Count Reductions for $b \in \{2, 3, 5\}$):** Assuming GRH:
   - **Base $b = 2$ (Even $N$, $K = 6$):** All four regimes pass (including `JT 6.7814` with $\delta_M = 0$, which failed in Package #27!), from $\ge 0.118$ up to $\ge 0.274\, N L_2^6$.
   - **Base $b = 3$ (All Parities: Even $N$ with $K = 8$, Odd $N$ with $K = 9$):** Cutting **two full powers of $3$** across both parities vs. Package #27 ($\ge 0.053$ / $\ge 0.001\, N L_3^8$ for even $N$; all four regimes $\ge 0.299$ to $\ge 0.410\, N L_3^9$ for odd $N$).
   - **Base $b = 5$ (All Parities: Odd $N$ with $K = 9$, Even $N$ with $K = 10$):** Cutting **two full powers of $5$** across both parities vs. Package #27 ($\ge 0.029\, N L_5^9$ for odd $N$ under our Mode R $C_1 < 6.599430$, again separating Ours from `JT 6.7814`'s `-0.034179`; all four regimes $\ge 0.179$ to $\ge 0.378\, N L_5^{10}$ for even $N$).
3. **Theorem 3 (Direct All-Positive-Sign Polignac–Linnik Prime-Difference Transfer, Unconditional & GRH):** Every certified configuration $(b, K, \text{parity})$ and leading coefficient $c_{\mathrm{cert}} > 0$ in Theorems 1 and 2 holds identically for the all-positive-sign prime-difference count $p_1 - p_2 + \sum_{j=1}^K b^{\nu_j} = H$ ($p_1, p_2 \le N$, $p_1 \neq p_2$) uniformly for every integer shift $|H| \le N / (\log N)^3$ satisfying $H \equiv K b \pmod 2$, with discarded $p_1 = p_2$ diagonal error $O_{b, K}(N (\log N) L_b^{K / 2}) = o(N L_b^K)$.

All **3 self-contained bucket-telescoped $B_{\mathrm{pos}, b}$ ceilings**, all **150 2D complex De Bruijn matrix inequalities** (`74` for $b = 2$ at $M = 72$; `38` each for $b = 3, 5$ at $M = 36$), all **656 exact cyclic-convolution second-moment cross-checks against exact Möbius inversion** (plus additive cyclic-convolution higher moments and hand-computed exact formula checks), and all **36 locked strict margins** are verified in 100% pure exact $\mathbb{Q}$ by [`certify_direct_positive_linnik_b235_exact_Q.py`](certify_direct_positive_linnik_b235_exact_Q.py) (SHA-256 `40403CD9F99D9C94EFBFD9FFCBD690BF46F74445B9927A35C647C2C657D385AB`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, integer `time.monotonic_ns()` timing, stdlib only, `python -B -W error -O` clean).

---

## 1. Statements of Main Theorems

For $b \in \{2, 3, 5\}$ and sufficiently large $N$, put $L_b := \lfloor \log_b(N / (\log N)^4) \rfloor$, $S(\alpha) := \sum_{p \le N} (\log p)\, e(p\alpha)$, $G_b(\alpha) := \sum_{\nu = 1}^{L_b} e(b^\nu \alpha)$, and define the classical all-positive-sign weighted Goldbach and Polignac–Linnik representation counts
$$
R_K^{(b), +}(N) \;:=\; \sum_{\substack{p_1, p_2 \le N \\ 1 \le \nu_1, \dots, \nu_K \le L_b \\ p_1 + p_2 + \sum_{j=1}^K b^{\nu_j} = N}} (\log p_1)(\log p_2),
\qquad
R_{K, \mathrm{diff}}^{(b), +}(N; H) \;:=\; \sum_{\substack{p_1, p_2 \le N,\; p_1 \neq p_2 \\ 1 \le \nu_1, \dots, \nu_K \le L_b \\ p_1 - p_2 + \sum_{j=1}^K b^{\nu_j} = H}} (\log p_1)(\log p_2).
$$
Throughout, the four regimes per setting combine our frozen upstream Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ (or Johnston–Trudgian [JT26] $C_1 = 6.7814$), each with explicit $+\varepsilon_{\mathrm{charge}} = 10^{-6}$ absorption ($C_{1, \mathrm{eff}} := C_1 + 10^{-6}$), and major-arc mass $\delta_M \in \{\frac{11}{25}, 0\}$ (unconditional [PR20; LL26, eq. (24) & Lemma 4.3]) or $\delta_M \in \{\frac{1}{2}, 0\}$ (GRH [PR03; LL26, Lemma 4.4, eq. (39)]). In Theorems 1 and 2, a dash `—` denotes a cell where no positive lock is claimed (the stated parameters yield a non-positive margin).

### Theorem 1 (Unconditional Direct-Circle-Method All-Positive-Sign Linnik–Goldbach for $b \in \{2, 3, 5\}$)

*Unconditionally (using the Pintz–Ruzsa / Li–Liu major arcs [PR20; LL26], Vinogradov–Vaughan minor arcs [PR20; Dav00], self-contained exact-$\mathbb{Q}$ ceilings $B_{\mathrm{pos}, b}$, and exact 2D complex De Bruijn certificates at $\gamma = \frac{6001}{10000}$), for every sufficiently large integer $N$ of the stated parity:*

| Base $b$ & Parity / Power Count $K$ | Certified $\mathrm{Main}_{\mathrm{lb}}$ | Ours $C_1, \delta_M = \frac{11}{25}$ | Ours $C_1, \delta_M = 0$ | JT $6.7814, \delta_M = \frac{11}{25}$ | JT $6.7814, \delta_M = 0$ |
|---|---:|---:|---:|---:|---:|
| **$b = 2$, Even $N$, $K = 7$** *(beats [PR20] $K=8$!)* | $\ge 1.954729$ | $\ge \mathbf{0.006}\, N L_2^7$ | — | — | — |
| **$b = 2$, Even $N$, $K = 8$** | $\ge 1.966066$ | $\ge \mathbf{0.425}\, N L_2^8$ | $\ge \mathbf{0.350}\, N L_2^8$ | $\ge \mathbf{0.367}\, N L_2^8$ | $\ge \mathbf{0.293}\, N L_2^8$ |
| **$b = 3$, Odd $N$, $K = 11$** *($-4$ powers vs. #27)* | $\ge 1.473966$ | $\ge \mathbf{0.178}\, N L_3^{11}$ | $\ge \mathbf{0.101}\, N L_3^{11}$ | $\ge \mathbf{0.131}\, N L_3^{11}$ | $\ge \mathbf{0.054}\, N L_3^{11}$ |
| **$b = 3$, Even $N$, $K = 12$** *($-2$ powers vs. #27)* | $\ge 1.474822$ | $\ge \mathbf{0.419}\, N L_3^{12}$ | $\ge \mathbf{0.356}\, N L_3^{12}$ | $\ge \mathbf{0.380}\, N L_3^{12}$ | $\ge \mathbf{0.317}\, N L_3^{12}$ |
| **$b = 5$, Odd $N$, $K = 13$** *($-2$ powers vs. #27)* | $\ge 1.834544$ | $\ge \mathbf{0.208}\, N L_5^{13}$ | $\ge \mathbf{0.064}\, N L_5^{13}$ | $\ge \mathbf{0.151}\, N L_5^{13}$ | $\ge \mathbf{0.007}\, N L_5^{13}$ |
| **$b = 5$, Even $N$, $K = 14$** *($-2$ powers vs. #27)* | $\ge 1.835744$ | $\ge \mathbf{0.429}\, N L_5^{14}$ | $\ge \mathbf{0.304}\, N L_5^{14}$ | $\ge \mathbf{0.379}\, N L_5^{14}$ | $\ge \mathbf{0.255}\, N L_5^{14}$ |

### Theorem 2 (GRH Direct-Circle-Method All-Positive-Sign Power-Count Reductions for $b \in \{2, 3, 5\}$)

*Assume GRH. Using the Pintz–Ruzsa GRH major/minor arcs [PR03; LL26], self-contained ceilings $B_{\mathrm{pos}, b}$, and exact 2D complex De Bruijn certificates at $\gamma = \frac{5001}{10000}$, for every sufficiently large integer $N$ of the stated parity:*

| Base $b$ & Parity / Power Count $K$ | Certified $\mathrm{Main}_{\mathrm{lb}}$ | Ours $C_1, \delta_M = \frac{1}{2}$ | Ours $C_1, \delta_M = 0$ | JT $6.7814, \delta_M = \frac{1}{2}$ | JT $6.7814, \delta_M = 0$ |
|---|---:|---:|---:|---:|---:|
| **$b = 2$, Even $N$, $K = 6$** | $\ge 1.946916$ | $\ge \mathbf{0.274}\, N L_2^6$ | $\ge \mathbf{0.181}\, N L_2^6$ | $\ge \mathbf{0.211}\, N L_2^6$ | $\ge \mathbf{0.118}\, N L_2^6$ |
| **$b = 3$, Even $N$, $K = 8$** *($-2$ powers vs. #27)* | $\ge 1.472097$ | $\ge \mathbf{0.053}\, N L_3^8$ | — | $\ge \mathbf{0.001}\, N L_3^8$ | — |
| **$b = 3$, Odd $N$, $K = 9$** *($-2$ powers vs. #27)* | $\ge 1.472097$ | $\ge \mathbf{0.410}\, N L_3^9$ | $\ge \mathbf{0.338}\, N L_3^9$ | $\ge \mathbf{0.371}\, N L_3^9$ | $\ge \mathbf{0.299}\, N L_3^9$ |
| **$b = 5$, Odd $N$, $K = 9$** *($-2$ powers vs. #27)* | $\ge 1.825796$ | $\ge \mathbf{0.029}\, N L_5^9$ | — | — | — |
| **$b = 5$, Even $N$, $K = 10$** *($-2$ powers vs. #27)* | $\ge 1.832048$ | $\ge \mathbf{0.378}\, N L_5^{10}$ | $\ge \mathbf{0.231}\, N L_5^{10}$ | $\ge \mathbf{0.327}\, N L_5^{10}$ | $\ge \mathbf{0.179}\, N L_5^{10}$ |

### Theorem 3 (Direct All-Positive-Sign Polignac–Linnik Prime-Difference Transfer, Unconditional & GRH)

*For every certified row $(b, K)$ and leading coefficient $c_{\mathrm{cert}} > 0$ in Theorem 1 (unconditionally) or Theorem 2 (under GRH), for every sufficiently large $N$ (of arbitrary parity) and every integer shift $H$ obeying $|H| \le N / (\log N)^3$ and $H \equiv K b \pmod 2$:*
$$
R_{K, \mathrm{diff}}^{(b), +}(N; H) \;\ge\; c_{\mathrm{cert}}\, N L_b^K,
$$
*with discarded $p_1 = p_2$ diagonal contribution $O_{b, K}(N (\log N) L_b^{K / 2}) = o(N L_b^K)$ uniformly in $|H| \le N / (\log N)^3$.*

---

## 2. Imported Circle-Method & Sieve Inputs

Put $C_2 := \prod_{p > 2}(1 - (p - 1)^{-2})$ and $\mathfrak{S}(m) := 2 C_2 \prod_{p \mid m,\, p > 2} \frac{p - 1}{p - 2}$ for even $m \neq 0$. For $S(\alpha) = \sum_{p \le N} (\log p)\, e(p\alpha)$, write $R(h) := \int_0^1 |S(\alpha)|^2 e(-h\alpha)\, d\alpha$, $R_{\mathfrak{M}}(h) := \int_{\mathfrak{M}} |S(\alpha)|^2 e(-h\alpha)\, d\alpha$, and $R_{\mathfrak{M}}^+(m) := \int_{\mathfrak{M}} S(\alpha)^2 e(-m\alpha)\, d\alpha$.

1. **Unconditional Major/Minor Arcs (P1)–(P2) on a Single Common Arc Set** ([Pin18, Theorem 1 and eqs. (1.20)–(1.23), (2.10)–(2.11)]; [PR20, Section 2, Theorem 2, Corollary 1, Lemma 2, eq. (3.1) & (4.8)]; [LL26, Section 4, eq. (24) & Lemma 4.3]; [Dav00, Ch. 25]): For any fixed sufficiently small $\varepsilon > 0$ and sufficiently large $N$, there exists a single choice of $P \in [N^{11/25}, N^{4/9 - 1/450}]$ giving disjoint major arcs $\mathfrak{M}_{\varepsilon, N} := \bigcup_{q \le P} \bigcup_{(a, q)=1} \{\alpha \in (0, 1] : \|\alpha - a/q\| \le P / (q N)\}$ and minor arcs $\mathfrak{m}_{\varepsilon, N} := (0, 1] \setminus \mathfrak{M}_{\varepsilon, N}$ on which **both** kernels $S(\alpha)^2$ and $|S(\alpha)|^2$ obey:
   - **(P1)(1)**: $(\delta_M - o(1)) N \log N \le R_{\mathfrak{M}}(0) \le R(0) = (1 + o(1)) N \log N$ with $\delta_M = \frac{11}{25}$ ([PR20; LL26, eq. (24) & Lemma 4.3]) or $\delta_M = 0$ (trivial $R_{\mathfrak{M}}(0) \ge 0$);
   - **(P1)(2)**: By Pintz's explicit-formula Theorem 1, eqs. (2.10)–(2.11) [Pin18] (giving both the sum and difference formulas simultaneously for the same $P$, with generalized singular series bounded via $r_i / \gcd(r_i, m)$ and $r_j / \gcd(r_j, m)$ across $O_\varepsilon(1)$ generalized exceptional character pairs — where a real Siegel zero contributes $\chi(-1)$ in the sum self-pair and $+1$ in the difference self-pair — and with odd radicals $\operatorname{rad}_{\mathrm{odd}}(r_\ell) \to \infty$ as $N \to \infty$ by the zero-free-region argument of [PR20, Section 2 & Corollary 1]), choosing a fixed integer $c_\varepsilon \ge 1$ divisible by all integers up to a large cutoff $U(\varepsilon)$ makes every nonprincipal pair $\le \varepsilon' N \mathfrak{S}(\cdot)$ outside the exceptional divisors $r_\ell \mid c_\varepsilon m$ (resp. $r_\ell \mid c_\varepsilon h$). The pole–pole terms yield $(m + O(N^{1 - \kappa}))\mathfrak{S}(m)$ and $(N - |h| + O(N^{1 - \kappa}))\mathfrak{S}(h)$, restoring primes $\le N^{1 - \kappa}$ costs $O(N^{1 - \kappa / 2} \log N) = o(N)$ uniformly in the Fourier coefficient by Parseval and Cauchy–Schwarz, and $m > N / 2$ converts $O(\varepsilon' N \mathfrak{S}(m))$ into $\le \varepsilon m \mathfrak{S}(m)$. Hence:
     - for every even $m \in (N/2, N]$ with $r_\ell \nmid c_\varepsilon m$ for all $\ell$, $|R_{\mathfrak{M}}^+(m) - m\,\mathfrak{S}(m)| \le \varepsilon\, m\,\mathfrak{S}(m)$, and $|R_{\mathfrak{M}}^+(m)| \ll_\varepsilon N\,\mathfrak{S}(m)$ for all even $m \in (N/2, N]$;
     - for every even $0 < |h| \le N / (\log N)^2$ with $r_\ell \nmid c_\varepsilon h$ for all $\ell$, $|R_{\mathfrak{M}}(h) - (N - |h|)\,\mathfrak{S}(h)| \le \varepsilon\, N\,\mathfrak{S}(h)$, and $|R_{\mathfrak{M}}(h)| \ll_\varepsilon N\,\mathfrak{S}(h)$ for all even $0 < |h| \le N / (\log N)^2$;
   - **(P2)**: $\sup_{\alpha \in \mathfrak{m}_{\varepsilon, N}} |S(\alpha)| \ll N^{4/5} (\log N)^4$.
2. **GRH Major/Minor Arcs (G1)–(G2) on a Single Common Arc Set** ([LLW99, Section 2, Lemma 1, eq. (2.9), & Lemma 5]; [PR03, Section 2, Lemma 2]; [LL26, Lemma 4.4, eq. (39)]): Assuming GRH, with $P = N^{1/2} (\log N)^{-8}$, $Q_{\mathrm{G}} = N^{1/2}$, and $\mathfrak{M}_{\mathrm{G}} := \bigcup_{q \le P} \bigcup_{(a, q)=1} \{\alpha : \|\alpha - a/q\| \le 1 / (q Q_{\mathrm{G}})\}$ (no exceptional characters):
   - **(G1)**: $R_{\mathfrak{M}_{\mathrm{G}}}(0) \ge (\delta_M - o(1)) N \log N$ with $\delta_M \in \{\frac{1}{2}, 0\}$ ([LL26, Lemma 4.4, eq. (39)]). For the pointwise sum and difference formulas on $\mathfrak{M}_{\mathrm{G}}$, apply the von Mangoldt decomposition $T(\alpha) = V(\alpha) + W(\alpha)$ of Liu–Liu–Wang [LLW99, Section 2, Lemma 1 & eq. (2.9)] (where $T(\alpha) := \sum_{n \le N} \Lambda(n)\, e(n\alpha)$): at $Q_{\mathrm{G}} = N^{1/2}$ and $P = N^{1/2}(\log N)^{-8}$, their mean-square estimate eq. (2.9) gives $\int_{\mathfrak{M}_{\mathrm{G}}} |W(\alpha)|^2 d\alpha \ll P N (\log N)^4 / Q_{\mathrm{G}} = N (\log N)^{-4}$, so Cauchy–Schwarz makes the $W$-cross and $W^2$ contributions $o(N)$ uniformly for **both** $T(\alpha)^2$ and $|T(\alpha)|^2$. With summation endpoint $N$, the principal term $V$ gives exact sum coefficient $m - 1$ for $N/2 < m \le N$ and difference coefficient $N - |h|$ for $0 < |h| \le N / (\log N)^2$, with uniform arc-extension and singular-series-tail errors $o(N)$; removing higher prime powers ($\|T - S\|_2^2 \ll N^{1/2} (\log N)^2$) costs $o(N)$ uniformly by Parseval and Cauchy–Schwarz. Hence $R_{\mathfrak{M}_{\mathrm{G}}}^+(m) = (1 + o(1)) m\,\mathfrak{S}(m)$ uniformly for even $m \in (N/2, N]$, and $R_{\mathfrak{M}_{\mathrm{G}}}(h) = (1 + o(1))(N - |h|)\,\mathfrak{S}(h)$ uniformly for even $0 < |h| \le N / (\log N)^2$;
   - **(G2)**: Applying the GRH minor-arc bound ([PR03, Section 2, Lemma 2]; equivalently [LLW99, Lemma 5]) at variable summation endpoint $u \in [Q_{\mathrm{G}}, N]$ with fixed $(P, Q_{\mathrm{G}})$ (and the trivial bound $O(Q_{\mathrm{G}} \log N)$ for $u < Q_{\mathrm{G}}$) together with partial summation yields $\sup_{\alpha \in \mathfrak{m}_{\mathrm{G}}} |S(\alpha)| \ll N^{3/4} (\log N)^C$ (valid directly for the natural-log choice $P = N^{1/2} (\log N)^{-8}$).
3. **Uniform Prime-Difference Sieve Bound (P3)**: For all even $0 < |h| < N$, $R(h) = \sum_{p_1, p_2 \le N,\, p_1 - p_2 = h} (\log p_1)(\log p_2) \le (\frac{C_1}{2} + o(1)) N \mathfrak{S}(h)$, with **(P3a)** our frozen `grid_scale = 5` Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ (frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md), Theorem 1, Mode R, via frozen `certify_goldbach_233_384_exact_Q.py`) or **(P3b)** Johnston–Trudgian's $C_1 = 6.7814$ ([JT26, Proposition 2]).

---

## 3. Direct Circle Method Framework, Singular-Series Lower Bound, and Exceptional-Divisor Control

For $b \in \{2, 3, 5\}$, note that $b - 1 \in \{1, 2, 4\}$ has **no odd prime divisors**. Define the uniform worst-case local factor at the odd prime divisor of $b$:
$$
f_b^{\min} \;:=\; \begin{cases} 1, & b = 2, \\ \dfrac{b(b - 2)}{(b - 1)^2} = 1 - \dfrac{1}{(b - 1)^2}, & b \in \{3, 5\}, \end{cases}
\qquad
\mathrm{pfac}_2(b) \;:=\; \begin{cases} 2, & b = 2, \\ \dfrac{2 b}{b - 1}, & b \in \{3, 5\}, \end{cases}
$$
and put $r_K^{(b), +}(h) := \#\{(\nu_1, \dots, \nu_K) \in \{1, \dots, L_b\}^K : \sum_{j=1}^K b^{\nu_j} = h\}$.

**Lemma 3.1 (Direct Circle Method Decomposition, Zero-Shift & Exceptional-Divisor Control).**
*Fix $b \in \{2, 3, 5\}$, $K \ge 6$, and let $M_0 = N$ (Goldbach, $N \equiv K b \pmod 2$) or $M_0 = H$ (Polignac–Linnik, $|H| \le N / (\log N)^3$, $H \equiv K b \pmod 2$). Then:*
1. *(Circle-method decomposition):* For Goldbach, $R_K^{(b), +}(N) = \sum_h r_K^{(b), +}(h)\, R_{\mathfrak{M}}^+(N - h) + \int_{\mathfrak{m}} S(\alpha)^2 G_b(\alpha)^K e(-N\alpha)\, d\alpha$; for Polignac–Linnik, $R_{K, \mathrm{diff}}^{(b), +}(N; H) = \sum_{h \neq H} r_K^{(b), +}(h)\, R_{\mathfrak{M}}(H - h) + \int_{\mathfrak{m}} |S(\alpha)|^2 G_b(\alpha)^K e(-H\alpha)\, d\alpha + O_{b, K}(N (\log N) L_b^{K / 2})$ (where the $h = H$ major-arc term and the $p_1 = p_2$ diagonal both have size $\le R(0)\, r_K^{(b), +}(H) \ll_{b, K} N (\log N) L_b^{K / 2} = o(N L_b^K)$ since $r_K^{(b), +}(H) \le \int_0^1 |G_b(\alpha)|^K d\alpha \ll_{b, K} L_b^{K / 2}$ by Lemma 3.1(4) of frozen [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md) and $K \ge 6$).
2. *(Uniform shifted divisor-tail & unconditional exceptional-divisor bound):* Writing $\varphi_2(d) := \prod_{p \mid d}(p - 2)$ for odd squarefree $d \ge 1$ (with $\varphi_2(1) := 1$), uniformly over all integers $M_0$ with $|M_0| \le 2 N$ and every fixed $D_0 \ge 1$,
   $$
   \frac{1}{L_b^K} \sum_{\substack{\vec{\nu} \in \{1, \dots, L_b\}^K \\ M_0 - \sum b^{\nu_j} \neq 0}} \sum_{\substack{d > D_0 \text{ odd sqf},\; \gcd(d, b) = 1 \\ d \mid (M_0 - \sum b^{\nu_j})}} \frac{1}{\varphi_2(d)}
   \;\le\; \sum_{\substack{d > D_0 \text{ odd sqf} \\ \gcd(d, b) = 1}} \frac{1}{\varphi_2(d)\,\operatorname{ord}_d(b)} + O_b\!\left(\frac{\log L_b}{L_b}\right),
   \tag{3.1}
   $$
   and identically for the two-exponent difference sum $h = b^{\nu_1} - b^{\nu_2} \neq 0$ (which is always even) with $r_2^{(b), \mathrm{diff}}(h) := \#\{1 \le \nu_1, \nu_2 \le L_b : b^{\nu_1} - b^{\nu_2} = h\}$ normalized by $L_b^2$. Consequently, for each unconditional generalized exceptional conductor $r_\ell$ in **(P1)(2)**, setting $q' := \operatorname{rad}_{\mathrm{odd}}(r_\ell) / \gcd(\operatorname{rad}_{\mathrm{odd}}(r_\ell), 2 b c_\varepsilon) \to \infty$ (so $\gcd(q', 2 b) = 1$ and $r_\ell \mid c_\varepsilon(M_0 - h) \implies q' \mid (M_0 - h)$), we have
   $$
   \sum_{\substack{h :\, M_0 - h \neq 0 \\ r_\ell \mid c_\varepsilon(M_0 - h)}} r_K^{(b), +}(h)\, \mathfrak{S}(M_0 - h) \;=\; o(L_b^K),
   \qquad
   \sum_{\substack{h \neq 0 \\ r_\ell \mid c_\varepsilon h}} r_2^{(b), \mathrm{diff}}(h)\, \mathfrak{S}(h) \;=\; o(L_b^2),
   \tag{3.2}
   $$
   uniformly over all $M_0$ of compatible parity $M_0 \equiv K b \pmod 2$ with $|M_0| \le 2 N$ (so that every $M_0 - h$ is even).
3. *(Exact major-arc main term):* For both Goldbach ($M_0 = N$) and Polignac–Linnik ($M_0 = H$, $|H| \le N / (\log N)^3$), both unconditionally (letting $N \to \infty$ then $\varepsilon \downarrow 0$) and under GRH,
   $$
   \sum_{\substack{h :\, M_0 - h \neq 0}} r_K^{(b), +}(h)\, R_{\mathfrak{M}}^{\#}(M_0 - h) \;=\; \bigl(1 + o(1)\bigr) N \sum_{\substack{h :\, M_0 - h \neq 0}} r_K^{(b), +}(h)\, \mathfrak{S}(M_0 - h),
   \tag{3.3}
   $$
   where $R_{\mathfrak{M}}^{\#} = R_{\mathfrak{M}}^+$ for Goldbach and $R_{\mathfrak{M}}^{\#} = R_{\mathfrak{M}}$ for Polignac–Linnik.

*Proof.* (1) Immediate from orthogonality and $r_K^{(b), +}(H) \le \int_0^1 |G_b(\alpha)|^K d\alpha \le (\int_0^1 |G_b|^{2 \lfloor K/2 \rfloor})^{1/2}(\int_0^1 |G_b|^{2 \lceil K/2 \rceil})^{1/2} \ll_{b, K} L_b^{K / 2}$ (using $r_{2 i}^{(b), \mathrm{diff}}(0) \le \frac{2^{2 i}}{\binom{2 i}{i}} r_{2 i}^{(b), \mathrm{signed}}(0) \ll_{b, i} L_b^i$).
(2) Fix $(\nu_1, \dots, \nu_{K - 1})$ and put $A := M_0 - \sum_{j = 1}^{K - 1} b^{\nu_j}$ (or fix $\nu_1$ and put $A := b^{\nu_1}$ for the two-exponent difference $h = b^{\nu_1} - b^{\nu_2} \neq 0$). For every $1 \le \nu \le L_b$ with $A \neq b^\nu$, $|A - b^\nu| \le 3 N = O(b^{L_b} (\log N)^4)$, so $\mathcal{P}_A := \prod_{1 \le \nu \le L_b,\, A \neq b^\nu} |A - b^\nu|$ satisfies $\log \mathcal{P}_A = O_b(L_b^2)$ uniformly in $A$. For each odd squarefree $d \mid \mathcal{P}_A$ with $\gcd(d, b) = 1$, there are at most $\lfloor L_b / \operatorname{ord}_d(b) \rfloor + 1$ solutions $\nu \in \{1, \dots, L_b\}$ to $d \mid (A - b^\nu)$; the $+1$ error sums to at most $\prod_{p \mid \mathcal{P}_A,\, p > 2} (1 + \frac{1}{p - 2})$. Splitting this Euler product over **primes** at $p \le L_b^3$ (bounded by $O(\log L_b)$ via Mertens) and $p > L_b^3$ (bounded by $O(1)$ via $\log \mathcal{P}_A = O_b(L_b^2)$, identically to Lemma 4.1(3) of frozen [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md)) proves `(3.1)` uniformly in $A$. For `(3.2)`, whenever $M_0 \equiv K b \pmod 2$ every nonzero $M_0 - h$ is even (and every nonzero $h = b^{\nu_1} - b^{\nu_2}$ is even), so $\mathfrak{S}(m) \le 2 C_2 \frac{b - 1}{b - 2} \sum_{d \mid m,\, \gcd(d, 2 b) = 1} \frac{\mu^2(d)}{\varphi_2(d)}$ (with $\frac{b - 1}{b - 2}$ omitted at $b = 2$); splitting $d$ at $D_0$, the tail $d > D_0$ is bounded by `(3.1)`, while for each fixed $d \le D_0$, $q' \mid (A - b^\nu)$ forces at most $1 + L_b / \operatorname{ord}_{q'}(b) = o(L_b)$ solutions $\nu \in \{1, \dots, L_b\}$ (since $\operatorname{ord}_{q'}(b) > \log_b q' \to \infty$). Letting $N \to \infty$ then $D_0 \to \infty$ proves both estimates in `(3.2)`.
(3) Since $0 < h \le K b^{L_b} \le K N / (\log N)^4 = o(N)$ and $|H| \le N / (\log N)^3 = o(N)$, we have $N - h = (1 - o(1)) N$ and $N - |H - h| = (1 - o(1)) N$ uniformly; substituting **(P1)(2)** + `(3.2)` (unconditionally, with $\sum_h r_K^{(b), +}(h) \mathfrak{S}(M_0 - h) = O_b(L_b^K)$ by `(3.1)` at $D_0 = 1$) or **(G1)** (under GRH) proves `(3.3)`. $\square$

**Lemma 3.2 (Exact-$\mathbb{Q}$ Lower Bound on the Shifted Singular-Series Average).**
*Fix $b \in \{2, 3, 5\}$, $K \ge 6$, $d_K := \lfloor K / 2 \rfloor$, and any finite cutoff $Q_{\mathrm{conv}} \ge 3$. Let $A_{\mathrm{pos}, b}^{(2 d)}(q) := \frac{1}{\varphi(q)^2} \sum_{(r, q)=1} |z_q^+(r)|^{2 d}$ for odd squarefree $q \ge 3$ with $\gcd(q, b) = 1$ (where $z_q^+(r) := \frac{1}{\operatorname{ord}_q(b)} \sum_{j = 0}^{\operatorname{ord}_q(b) - 1} e(r b^j / q)$), and let $B_{\mathrm{pos}, b} \ge 1 + \sum_{q \ge 3 \text{ odd sqf},\, (q, b)=1} A_{\mathrm{pos}, b}^{(2)}(q)$ be any certified upper bound. Define $A_{\mathrm{tail}, b}(Q_{\mathrm{conv}}) := (B_{\mathrm{pos}, b} - 1) - \sum_{3 \le q \le Q_{\mathrm{conv}} \text{ odd sqf},\, (q, b)=1} A_{\mathrm{pos}, b}^{(2)}(q) \ge 0$, and set*
$$
\mathcal{E}_{\mathrm{conv}}^{(b)}(K) \;:=\; \begin{cases}
\displaystyle 2^{-(K + 1)} + \sum_{\substack{5 \le q \le Q_{\mathrm{conv}} \text{ odd sqf}}} A_{\mathrm{pos}, 2}^{(2 d_K)}(q), & b = 2, \\[12pt]
\displaystyle \sum_{\substack{3 \le q \le Q_{\mathrm{conv}} \text{ odd sqf} \\ \gcd(q, b) = 1}} A_{\mathrm{pos}, b}^{(2 d_K)}(q), & b \in \{3, 5\}.
\end{cases}
$$
*Then uniformly over all $M_0$ with $M_0 \equiv K b \pmod 2$ and $|M_0| \le 2 N$,*
$$
\liminf_{N \to \infty} \frac{1}{L_b^K} \sum_{\substack{h :\, M_0 - h \neq 0}} r_K^{(b), +}(h)\, \mathfrak{S}(M_0 - h)
\;\ge\; 2 f_b^{\min}\Bigl(1 - \mathcal{E}_{\mathrm{conv}}^{(b)}(K) - A_{\mathrm{tail}, b}(Q_{\mathrm{conv}})\Bigr).
\tag{3.4}
$$

*Proof.* For every even $M \neq 0$, factor the exact Ramanujan-sum identity $\mathfrak{S}(M) = 2 \prod_{p > 2} (1 + \frac{c_p(M)}{(p - 1)^2})$ by separating the odd prime $p \mid b$ (absent for $b = 2$; $p = b$ for $b \in \{3, 5\}$, where $1 + \frac{c_b(M)}{(b - 1)^2} \ge 1 - \frac{1}{(b - 1)^2} = f_b^{\min}$ pointwise for every $M \neq 0$!). For any finite prime cutoff $Q_1 \ge Q_{\mathrm{conv}}$, every prime $p > Q_1$ obeys $1 + \frac{c_p(M)}{(p - 1)^2} \ge 1 - \frac{1}{(p - 1)^2} > 0$ pointwise, whence
$$
\mathfrak{S}(M) \;\ge\; 2 f_b^{\min} \left(\prod_{p > Q_1} \left(1 - \frac{1}{(p - 1)^2}\right)\right) \sum_{q \mid \Pi_b(Q_1)} \frac{c_q(M)}{\varphi(q)^2},
\qquad \Pi_b(Q_1) \;:=\; \prod_{\substack{3 \le p \le Q_1 \\ p \nmid b}} p.
$$
Averaging this **finite** sum over $\vec{\nu} \in \{1, \dots, L_b\}^K$ for any moving shift $M_0 = M_0(N)$ (excluding the $O_{b, K}(L_b^{K / 2}) = o(L_b^K)$ terms with $M_0(N) - h = 0$, each of bounded finite-sum magnitude $O_{Q_1}(1)$) and using $\frac{1}{L_b} \sum_{\nu = 1}^{L_b} e(r b^\nu / q) = z_q^+(r) + O(q / L_b)$ yields the finite-$N$ equality (with error $o_{Q_1}(1)$ uniform in $M_0(N)$)
$$
\frac{1}{L_b^K} \sum_{\substack{\vec{\nu} :\, M_0(N) - h \neq 0}} \sum_{q \mid \Pi_b(Q_1)} \frac{c_q(M_0(N) - h)}{\varphi(q)^2}
\;=\; 1 + \sum_{\substack{q \mid \Pi_b(Q_1) \\ q \ge 3}} E_K^{(b), +}\bigl(q;\, M_0(N)\bigr) + o_{Q_1}(1),
$$
where $E_K^{(b), +}(q; M_0(N)) := \frac{1}{\varphi(q)^2} \sum_{(r, q) = 1} e(-r M_0(N) / q)\, (z_q^+(r))^K$. Now bound every $q \mid \Pi_b(Q_1)$ with $q \ge 3$ uniformly in $M_0(N)$:
- For $b = 2, q = 3$: since $z_3^+(r) = \frac{1}{2}(e(r/3) + e(2r/3)) = -\frac{1}{2}$ for both $r \in \{1, 2\}$ and $c_3(M_0(N)) \in \{2, -1\}$, we have $E_K^{(2), +}(3; M_0(N)) = \frac{1}{4}(-\frac{1}{2})^K c_3(M_0(N)) \ge -2^{-(K + 1)}$ (attained at $3 \mid M_0(N)$ for odd $K$; for even $K$ it is $\ge -2^{-(K + 2)} > -2^{-(K + 1)}$).
- For every other $q \le Q_{\mathrm{conv}}$: since $|z_q^+(r)| \le 1$ and $K \ge 2 d_K$, $|E_K^{(b), +}(q; M_0(N))| \le \frac{1}{\varphi(q)^2} \sum_{(r, q)=1} |z_q^+(r)|^{2 d_K} = A_{\mathrm{pos}, b}^{(2 d_K)}(q)$.
- For all $q \mid \Pi_b(Q_1)$ with $q > Q_{\mathrm{conv}}$: since $K \ge 2$, $\sum_{q \mid \Pi_b(Q_1),\, q > Q_{\mathrm{conv}}} |E_K^{(b), +}(q; M_0(N))| \le \sum_{q > Q_{\mathrm{conv}} \text{ odd sqf},\, (q, b)=1} A_{\mathrm{pos}, b}^{(2)}(q) \le A_{\mathrm{tail}, b}(Q_{\mathrm{conv}})$.

Substituting these uniform lower bounds before taking $\liminf_{N \to \infty}$ yields $\liminf_{N \to \infty} L_b^{-K} \sum r_K^{(b), +}(h) \mathfrak{S}(M_0(N) - h) \ge 2 f_b^{\min} (\prod_{p > Q_1}(1 - (p - 1)^{-2})) (1 - \mathcal{E}_{\mathrm{conv}}^{(b)}(K) - A_{\mathrm{tail}, b}(Q_{\mathrm{conv}}))$. Letting $Q_1 \to \infty$ sends $\prod_{p > Q_1}(1 - (p - 1)^{-2}) \to 1$, proving `(3.4)`. $\square$

---

## 4. Bucket-Telescoped $B_{\mathrm{pos}, b}$, High-Resolution 2D De Bruijn, Exact Gram Tables, and Proof of Theorems 1–3

### 4.1 Self-Contained Bucket-Telescoped Ceilings $B_{\mathrm{pos}, b}$ and Exact Möbius / Convolution Cross-Check

**Lemma 4.1 (Self-Contained Exact-$\mathbb{Q}$ Ceilings $B_{\mathrm{pos}, b}$ & Exact Gram Cross-Checks).**
1. *For $b \in \{2, 3, 5\}$, combining an exact rational upper enclosure of the finite sum over all odd squarefree $q \le Q_0 = P_1$ coprime to $b$ (enumerating every eligible modulus and rounding each summand upward at scale $S = 10^{12}$) with the monotone right-endpoint bucket-telescoped 4-piece tail bound on $(M_{\mathrm{lim}}, P_1]$ ($M_{\mathrm{lim}} = 5{,}000$, $1\%$ buckets, 3 exact divisibility branches mod $6$ in Piece 4, and exact $d_2 \ge 2$ exclusion in Pieces 2b and 3 using $P_{\mathrm{mid}}^2 < P_1$, matching Lemma 2.1 of frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) and Generalized Lemmas 4.2–4.5 of frozen [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md)), Step 1 of [`certify_direct_positive_linnik_b235_exact_Q.py`](certify_direct_positive_linnik_b235_exact_Q.py) verifies minimal multiplicative orders $\operatorname{ord}_p(b)$ across every eligible odd prime $p \le P_1$ and enforces via `require` regression guards:*
   - *$b = 2$ ($P_1 = 30{,}000{,}000$, $P_{\mathrm{tiny}} = 50$, $P_{\mathrm{mid}} = 5{,}400$, $1{,}857{,}858$ primes, $\min\operatorname{ord} = 2$): $B_{\mathrm{pos}, 2} \le \mathbf{1.28558174}$ (actual $\le 1.28558173$);*
   - *$b = 3$ ($P_1 = 5{,}000{,}000$, $P_{\mathrm{tiny}} = 40$, $P_{\mathrm{mid}} = 2{,}200$, $348{,}511$ primes, $\min\operatorname{ord} = 3$): $B_{\mathrm{pos}, 3} \le \mathbf{1.09439036}$ (actual $\le 1.09439035$);*
   - *$b = 5$ ($P_1 = 10{,}000{,}000$, $P_{\mathrm{tiny}} = 40$, $P_{\mathrm{mid}} = 3{,}100$, $664{,}577$ primes, $\min\operatorname{ord} = 2$): $B_{\mathrm{pos}, 5} \le \mathbf{1.23751085}$ (actual $\le 1.23751084$).*
2. *For every odd squarefree $q \ge 3$ with $\gcd(q, b) = 1$, Parseval on $\mathbb{Z}/q\mathbb{Z}$ gives $\sum_{a \bmod q} |z_q^+(a)|^2 = q / \operatorname{ord}_q(b)$, whence Möbius inversion yields the exact closed form $A_{\mathrm{pos}, b}^{(2)}(q) = \frac{1}{\varphi(q)^2} \sum_{d \mid q} \mu(q / d) \frac{d}{\operatorname{ord}_d(b)}$. Step 3 computes the exact moments $A_{\mathrm{pos}, b}^{(2 d)}(q)$ via sparse additive cyclic convolution on $\mathbb{Z}/q\mathbb{Z}$, Parseval, and divisor-bucket subtraction across all $403$ ($b = 2, Q_{\mathrm{conv}} = 1000, d \le 4$), $120$ ($b = 3, Q_{\mathrm{conv}} = 400, d \le 6$), and $133$ ($b = 5, Q_{\mathrm{conv}} = 400, d \le 7$) eligible odd squarefree moduli, verifying exact entry-by-entry equality of the second moment $A_{\mathrm{pos}, b}^{(2)}(q)$ against the Möbius formula on all $656$ moduli plus hand-computed exact cross-checks across all $1 \le d \le d_{\max}$ ($A_{\mathrm{pos}, 2}^{(2 d)}(3) = 2^{-(2 d + 1)}$, $A_{\mathrm{pos}, 2}^{(2 d)}(5) = 4^{-(2 d + 1)}$, $A_{\mathrm{pos}, 2}^{(2 d)}(7) = \frac{1}{6}(\frac{2}{9})^d$; $A_{\mathrm{pos}, 3}^{(2 d)}(5) = 4^{-(2 d + 1)}$, $A_{\mathrm{pos}, 3}^{(2 d)}(7) = 6^{-(2 d + 1)}$; $A_{\mathrm{pos}, 5}^{(2 d)}(3) = 2^{-(2 d + 1)}$, $A_{\mathrm{pos}, 5}^{(2 d)}(7) = 6^{-(2 d + 1)}$).*

### 4.2 High-Resolution 2D Complex De Bruijn Certificates and Proof of Theorems 1–3

**Lemma 4.2 (High-Resolution 2D Complex De Bruijn Measure Decay for $b \in \{2, 3, 5\}$).**
*For $\gamma = \frac{6001}{10000} > \frac{3}{5}$ (unconditional) and $\gamma = \frac{5001}{10000} > \frac{1}{2}$ (GRH), Step 2 of [`certify_direct_positive_linnik_b235_exact_Q.py`](certify_direct_positive_linnik_b235_exact_Q.py) certifies $\operatorname{meas}(\{\alpha \in \mathbb{R}/\mathbb{Z} : |G_b(\alpha)| > h_b^+(\gamma) L_b\}) \ll_b b^{-\gamma L_b}$ via $M$-gon polygonalization (reduced to $M / 2 + 1$ directions by $\alpha \mapsto -\alpha$, with downward-enclosed projection loss $\cos(\pi / M)$ and all tilts $t_j \in [\frac{9}{10}, 6] \subset (0, 10]$ inside `exp_pos_bounds_hi`'s domain): on length-$m$ base-$b$ digit words, the initial state is uniform (weight $b^{-m}$) and each appended digit has Lebesgue probability $1 / b$, so for the unnormalized weighted De Bruijn adjacency matrix $T_j(t_j)$, the exponential moment is bounded by $\int_0^1 \exp(t_j \operatorname{Re}(e^{-2\pi i j / M} G_b(\alpha)))\, d\alpha \le b^{-m} \mathbf{1}^\top (T_j(t_j) / b)^{L_b} \mathbf{1} \ll_{b, m} (\lambda_{\mathrm{CW}} / b)^{L_b}$, whence Markov's inequality and the checked Collatz–Wielandt inequality $\lambda_{\mathrm{CW}} < b^{1 - \gamma} \exp(t_j h_b^+(\gamma) \cos(\pi / M))$ yield $\operatorname{meas}(\mathcal{E}) \ll_b b^{-\gamma L_b}$ at:*
- *$b = 2$ ($M = 72 \to 37$ checks): $m_u = 10$ ($1024$ states), $h_2^+(\frac{6001}{10000}) = \frac{1977}{2500} = 0.7908$; $m_g = 9$ ($512$ states), $h_2^+(\frac{5001}{10000}) = \frac{719}{1000} = 0.719$;*
- *$b = 3$ ($M = 36 \to 19$ checks, $m = 6$, $729$ states): $h_3^+(\frac{6001}{10000}) = \frac{163}{200} = 0.815$; $h_3^+(\frac{5001}{10000}) = \frac{187}{250} = 0.748$;*
- *$b = 5$ ($M = 36 \to 19$ checks, $m = 4$, $625$ states): $h_5^+(\frac{6001}{10000}) = \frac{173}{200} = 0.865$; $h_5^+(\frac{5001}{10000}) = \frac{809}{1000} = 0.809$.*

**Proof of Theorems 1, 2, and 3.**
For either Goldbach ($M_0 = N$) or Polignac–Linnik ($M_0 = H$, $|H| \le N / (\log N)^3$) with $M_0 \equiv K b \pmod 2$, Lemma 3.1(1) and triangle inequality give
$$
R_K^{\#}(N) \;\ge\; \sum_{\substack{h :\, M_0 - h \neq 0}} r_K^{(b), +}(h)\, R_{\mathfrak{M}}^{\#}(M_0 - h) - \int_{\mathfrak{m}} \bigl|S(\alpha)\bigr|^2 \bigl|G_b(\alpha)\bigr|^K d\alpha - o(N L_b^K).
$$
1. *Main term:* By Lemma 3.1(3) and Lemma 3.2, the major-arc sum is at least $(2 f_b^{\min}(1 - \mathcal{E}_{\mathrm{conv}}^{(b)}(K) - A_{\mathrm{tail}, b}(Q_{\mathrm{conv}})) - o(1)) N L_b^K$.
2. *Minor-arc upper bound:* Split $\mathfrak{m} = (\mathfrak{m} \cap \mathcal{E}) \cup (\mathfrak{m} \setminus \mathcal{E})$ where $\mathcal{E} := \{\alpha : |G_b(\alpha)| > h_b^+(\gamma) L_b\}$.
   - On $\mathfrak{m} \cap \mathcal{E}$: by **(P2)** and Lemma 4.2 (at $\gamma = \frac{6001}{10000} > \frac{3}{5}$), $\int_{\mathfrak{m} \cap \mathcal{E}} |S(\alpha)|^2 |G_b(\alpha)|^K d\alpha \ll_b N^{8/5} (\log N)^8 L_b^K b^{-\gamma L_b} \ll_b N^{8/5 - \gamma} (\log N)^{8 + 4\gamma + K} = o(N L_b^K)$; under GRH, **(G2)** and Lemma 4.2 (at $\gamma = \frac{5001}{10000} > \frac{1}{2}$) give $N^{3/2 - \gamma} (\log N)^{2 C + 4\gamma + K} = o(N L_b^K)$.
   - On $\mathfrak{m} \setminus \mathcal{E}$: $|G_b(\alpha)|^K \le h_b^+(\gamma)^{K - 2} L_b^{K - 2} |G_b(\alpha)|^2$, and
     $$
     \int_{\mathfrak{m}} \bigl|S(\alpha)\bigr|^2 \bigl|G_b(\alpha)\bigr|^2 d\alpha \;=\; \int_0^1 \bigl|S(\alpha)\bigr|^2 \bigl|G_b(\alpha)\bigr|^2 d\alpha - \int_{\mathfrak{M}} \bigl|S(\alpha)\bigr|^2 \bigl|G_b(\alpha)\bigr|^2 d\alpha.
     $$
     Since $r_2^{(b), \mathrm{diff}}(0) = L_b$, $R(0) = (1 + o(1)) N \log N = (\log b + o(1)) N L_b$, and $R_{\mathfrak{M}}(0) \ge (\delta_M - o(1)) N \log N$ by **(P1)(1)** (unconditional) or **(G1)** (GRH), the $h = 0$ diagonal contributes at most $((1 - \delta_M) \log b + o(1)) N L_b^2$. For $h \neq 0$, **(P3)** gives $R(h) \le (\frac{C_1}{2} + o(1)) N \mathfrak{S}(h)$, while **(P1)(2)** + `(3.2)` (applied to $|G_b|^2$ with $M_0 = 0$) or **(G1)** gives $\sum_{h \neq 0} r_2^{(b), \mathrm{diff}}(h) R_{\mathfrak{M}}(h) = (1 + o(1)) N \sum_{h \neq 0} r_2^{(b), \mathrm{diff}}(h) \mathfrak{S}(h)$. Since $\lim_{L_b \to \infty} L_b^{-2} \sum_{h \neq 0} r_2^{(b), \mathrm{diff}}(h) \mathfrak{S}(h) = \mathrm{pfac}_2(b) (1 + \sum_{q \ge 3} A_{\mathrm{pos}, b}^{(2)}(q)) \le \mathrm{pfac}_2(b) B_{\mathrm{pos}, b}$ (with $\frac{C_{1, \mathrm{eff}} - 2}{2} > 0$), enclosing $\log b \le \log_{\mathrm{hi}} b$ outward-UP yields
     $$
     \limsup_{N \to \infty} \frac{1}{N L_b^K} \int_{\mathfrak{m}} \bigl|S(\alpha)\bigr|^2 \bigl|G_b(\alpha)\bigr|^K d\alpha
     \;\le\; h_b^+(\gamma)^{K - 2}\!\left((1 - \delta_M)\log_{\mathrm{hi}} b + \frac{C_{1, \mathrm{eff}} - 2}{2}\,\mathrm{pfac}_2(b)\, B_{\mathrm{pos}, b}\right).
     $$
3. *Exact-$\mathbb{Q}$ Certification:* Executing [`certify_direct_positive_linnik_b235_exact_Q.py`](certify_direct_positive_linnik_b235_exact_Q.py) under `python -B -W error -O` (SHA-256 `40403CD9F99D9C94EFBFD9FFCBD690BF46F74445B9927A35C647C2C657D385AB`, AST `0` float literals / `0` `float` names / `0` `assert` / `0` `/`, integer `time.monotonic_ns()` timing, exit code `0`) certifies all 3 bucket-telescoped $B_{\mathrm{pos}, b}$ ceilings, all 150 2D complex De Bruijn inequalities, all 656 second-moment Möbius cross-checks and hand checks, and all **36 locked strict positive margins** (main-term lower bound strictly exceeding minor-arc upper bound plus locked threshold $c_{\mathrm{cert}}$). This completes the proofs of Theorems 1, 2, and 3. $\blacksquare$

---

## Primary Literature & Frozen Upstream References

- **[Dav00]** H. Davenport, *Multiplicative Number Theory*, 3rd ed., Springer GTM **74** (2000), Ch. 25.
- **[JT26]** D. R. Johnston and T. S. Trudgian, *An update on the Linnik–Goldbach problem*, `arXiv:2605.17825v2` (2026).
- **[LL26]** H. Li and Z. Liu, *6 powers of 2 in the Linnik–Goldbach problem*, `arXiv:2610.15784` (2026).
- **[LLW99]** J. Liu, M.-C. Liu, and T. Wang, *On the almost Goldbach problem of Linnik*, J. Théor. Nombres Bordeaux **11** (1999), 133–147.
- **[Pin18]** J. Pintz, *A new explicit formula in the additive theory of primes with applications I. The explicit formula for the Goldbach and Generalized Twin Prime problems*, `arXiv:1804.05561` (2018).
- **[PR03]** J. Pintz and I. Z. Ruzsa, *On Linnik's approximation to Goldbach's problem, I*, Acta Arithmetica **109** (2003), 169–194.
- **[PR20]** J. Pintz and I. Z. Ruzsa, *On Linnik's approximation to Goldbach's problem, II*, Acta Math. Hungar. **161** (2020), 569–582.
- **Frozen upstream packages:** [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) (#20), [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md) (#21), [`signed_linnik_k5_proof.md`](signed_linnik_k5_proof.md) (#5), [`signed_linnik_bases_3_5_k8_proof.md`](signed_linnik_bases_3_5_k8_proof.md) (#23), [`signed_linnik_all_bases_and_polignac_proof.md`](signed_linnik_all_bases_and_polignac_proof.md) (#24), [`positive_linnik_goldbach_b235_proof.md`](positive_linnik_goldbach_b235_proof.md) (#27).
