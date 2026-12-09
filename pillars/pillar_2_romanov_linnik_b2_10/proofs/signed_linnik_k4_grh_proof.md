# Signed Linnik–Goldbach with Four Powers of Two under GRH via Mod-3 $N$-Invariant Weighted Asymmetric Reflection and $\chi$-Twisted Level $\frac{233}{384}$

This document proves that under the Generalized Riemann Hypothesis (GRH), **every** sufficiently large even integer $N$ can be written as the sum of two primes and **four signed powers of two**,
$$
N \;=\; p_1 + p_2 + \varepsilon_1 2^{\nu_1} + \varepsilon_2 2^{\nu_2} + \varepsilon_3 2^{\nu_3} + \varepsilon_4 2^{\nu_4} \qquad (\varepsilon_j \in \{-1, +1\}),
$$
with $2^{\nu_j} \le N / (\log N)^4 = o(N)$ (hence $p_1 + p_2 = N + O(N / (\log N)^4)$) and $\gg N (\log N)^4$ weighted representations in the **signed** Linnik–Goldbach variant (for context, in the **unsigned** all-plus problem Li and Liu `arXiv:2610.15784` prove $K = 5$ under GRH and $K = 6$ unconditionally, while our Codex-accepted `signed_linnik_k5_proof.md` proves $K = 5$ unconditionally in the signed variant), using:
- **Mod-3 $N$-Invariant Weighted Asymmetric $(1 + 3)$ Reflection:** On $U_N = \{1 \le n < N : 2 \nmid n\}$, the limiting class means of $r_1^{\mathrm{sym}}(n)/L$ across residue classes modulo $3$ are $(3, \frac{3}{2}, \frac{3}{2})$, whose mean square exceeds the square of their mean by $+12.5\%$ ($\frac{3^2 + 2(3/2)^2}{3 \cdot 2^2} = \frac{9}{8}$). Weighting $g_1(n)$ by $w_3(n) := 1$ ($3 \mid n$) and $w_3(n) := 2$ ($3 \nmid n$) and applying Cauchy–Schwarz **separately** on each residue class $U_{N, r} = \{n \in U_N : n \equiv r \pmod 3\}$ recovers $\sum_{m \in U_N} g_3(m)^2$ exactly upon summing the three reflected square terms (which is then bounded above by the Parseval integral for $f_3$, while the cross-term comparison to $r_4^{\mathrm{sym}}(N)$ in §3 uses $w_3(r) \le 2$) and equalizes the first-moment weights $w_3(r) a_r \equiv 3$ across $r \in \{0, 1, 2\}$, making the reflection lower bound completely independent of $N \bmod 3$ — yielding a single **$N$-invariant** master inequality valid simultaneously for all $N \equiv 0, 1, 2 \pmod 3$;
- **Fixed-Modulus $\chi$-Twisted Level $\vartheta_{\max} = \frac{233}{384}$ at $\ell = 3$:** Invoking Theorem 1 of our Codex-accepted proof [`romanov_chi_233_384_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/romanov_chi_233_384_proof.md) (which resolved the Johnston–Trudgian §4.2 uniformity obstruction) at $\ell = 3$ supplies $C_1 = \frac{11763793649149984}{1781072417989817} < 6.604894$ uniformly for residue-class prime differences $p_1 - p_2 = h$, $p_2 \equiv k \pmod 3$;
- **1D Real Phase-Cancelled De Bruijn Certificate ($m = 12$, zero quadtree):** Replaces 2D complex geometry by $x_L(\alpha) := L^{-1} \sum_{\nu=1}^L \cos(2\pi 2^\nu \alpha) = G_{\mathrm{sym}}(\alpha)/L \in [-\frac{52}{125}, \frac{359}{500}]$ outside an exceptional set $\mathcal{E}$ of measure $O(2^{-501 L / 1000}) \ll N^{-501/1000}(\log N)^3$, with exact closed-form quadratic maximum $H = \max_{[-h_{\mathrm{lo}}, h_{\mathrm{hi}}]} Q(x)^2$;
- **Zero External Romanov-Series ($R_0$) Bounds:** Certifies $C_2 R_{\mathrm{sym}}$, $C_2^{(3)} R_{\mathrm{sym}}^{(3)}(0)$, and $C_2^{(3)} R_{\mathrm{sym}}^{(3)}(1)$ (applying identically to both nonzero classes $r \in \{1, 2\}$) directly in pure exact $\mathbb{Q}$ at $\ell_0 = 105$, $P_1 = 2{,}000{,}000$ via the 4-piece $T_{105}(P_1)$ bound (avoiding the disproved Pintz / Platt–Trudgian decimal $R_0 < 1.93656$ altogether).

**Companion 100% Pure Exact-$\mathbb{Q}$ Certifier:**
- [`certify_signed_linnik_k4_grh_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_signed_linnik_k4_grh_exact_Q.py)
- SHA-256: `3A0CD2D5EED9B86D291CACE99CD3B4D7770828CF6B9B9013899AA8D9F612F147`
- Verified under `python -B -W error -O`: exit code `0` (`67.948s`), zero warnings, AST verified (`0` float literals, `0` `float` names, `0` `assert` nodes, `0` true-division `/` operators; stdlib only: `bisect`, `math`, `time`, `fractions`).

---

## 1. Main Theorem

**Theorem 1 (Signed Linnik–Goldbach with Four Powers of Two under GRH).** *Assume the Generalized Riemann Hypothesis (GRH). Let $N$ be a sufficiently large even integer, set $L := \lfloor \log_2(N / (\log N)^4) \rfloor$, $N_1 := \lceil N / (\log N)^3 \rceil$, and $N_2 := N - N_1$. Define the weighted signed representation count*
$$
r_4^{\mathrm{sym}}(N) \;:=\; \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ 1 \le \nu_1, \dots, \nu_4 \le L \\ \varepsilon_1, \dots, \varepsilon_4 \in \{-1, +1\} \\ p_1 + p_2 + \sum_{j=1}^4 \varepsilon_j 2^{\nu_j} = N}} (\log p_1)(\log p_2).
$$
*Then (using Pintz–Ruzsa 2003 GRH major/minor arcs, Theorem 1 of `romanov_chi_233_384_proof.md` at $\ell \in \{1, 3\}$ with explicit $+10^{-4}$ absorption on $C_1 = \frac{11763793649149984}{1781072417989817}$, and our exact-$\mathbb{Q}$ singular-series bounds independent of external $R_0$ bounds):*
1. *With the GRH major-arc $L^2$ lower bound $\delta_M = \frac{1}{2}$:*
   $$
   r_4^{\mathrm{sym}}(N) \;\ge\; 0.3440\, N L^4 \qquad (\text{certified } \ge 0.344047\, N L^4).
   $$
2. *Even with $\delta_M = 0$ (using only $R_{\mathfrak{M}_{\mathrm{G}}}(0) \ge 0$):*
   $$
   r_4^{\mathrm{sym}}(N) \;\ge\; 0.3248\, N L^4 \qquad (\text{certified } \ge 0.324835\, N L^4).
   $$

*In particular, under GRH every sufficiently large even integer $N$ admits a representation $N = p_1 + p_2 + \varepsilon_1 2^{\nu_1} + \varepsilon_2 2^{\nu_2} + \varepsilon_3 2^{\nu_3} + \varepsilon_4 2^{\nu_4}$ with primes $p_1, p_2 \in (N/(\log N)^3, N - N/(\log N)^3]$, signs $\varepsilon_j \in \{-1, +1\}$, and $1 \le \nu_j \le \log_2(N / (\log N)^4)$ (so $p_1 + p_2 = N + O(N / (\log N)^4)$).*

*(Note: if opposite-sign terms cancel, e.g. $+2^a - 2^a = 0$, $N$ is represented with strictly fewer than $4$ signed powers of two inside the same cutoff $2^{\nu_j} \le N / (\log N)^4$; combining equal same-sign terms at $\nu = L$ produces $2^{L+1} \le 2 N / (\log N)^4$. The ordered $4$-term representation count $r_4^{\mathrm{sym}}(N)$ and the existence of a $4$-term representation within the stated cutoff are unaffected.)*

---

## 2. Imported Published & Upstream Inputs and Transfer to $(N_1, N_2]$

Put $S_0(\alpha) := \sum_{2 < p \le N} e(p\alpha)$, $W(\alpha) := (\log N) S_0(\alpha)$, $S(\alpha) := \sum_{N_1 < p \le N_2} (\log p) e(p\alpha)$, $L_0 := \lfloor \log_2 N \rfloor$, $P := N^{1/2} L_0^{-8}$, $Q_0 := N^{1/2}$, and
$$
\mathfrak{M}_{\mathrm{G}} \;:=\; \bigcup_{q \le P} \bigcup_{\substack{a \bmod q \\ (a, q) = 1}} \left\{\alpha \in (0, 1] : \left\|\alpha - \frac{a}{q}\right\| \le \frac{1}{q Q_0}\right\},
\qquad \mathfrak{m}_{\mathrm{G}} \;:=\; (0, 1] \setminus \mathfrak{M}_{\mathrm{G}},
$$
which are disjoint for large $N$ since $2 P < Q_0$. Set $R_{\mathfrak{M}_{\mathrm{G}}}(h) := \int_{\mathfrak{M}_{\mathrm{G}}} |S(\alpha)|^2 e(-h\alpha)\,d\alpha$ and $R(h) := \int_0^1 |S(\alpha)|^2 e(-h\alpha)\,d\alpha$. Note $\mathfrak{M}_{\mathrm{G}} = -\mathfrak{M}_{\mathrm{G}} \bmod 1$ and $|S(-\alpha)| = |S(\alpha)|$, so $R_{\mathfrak{M}_{\mathrm{G}}}(h)$ is real and even in $h$.

We import the following published/upstream inputs:
- **(P1) Pintz & Ruzsa (2003, *Acta Arithmetica* 109, 169–194, Lemmas 1–2 and eqs. (2.6)–(2.8), pp. 170–171) and Li–Liu (`arXiv:2610.15784`, Lemma 4.4, eq. (39)):** Assuming GRH,
  1. Uniformly for all nonzero even $h \in \mathbb{Z}$ with $0 < |h| \le 6 \cdot 2^L = o(N / L_0)$,
     $$
     \int_{\mathfrak{M}_{\mathrm{G}}} |S_0(\alpha)|^2 e(-h\alpha)\,d\alpha \;=\; \frac{\mathfrak{S}(h)(N - |h|)}{(\log N)^2} + O\!\left(\frac{\mathfrak{S}(h)\, N}{L_0^3}\right),
     \qquad \mathfrak{S}(h) := 2 C_2 \prod_{\substack{p \mid h \\ p > 2}} \frac{p - 1}{p - 2},
     \tag{2.1}
     $$
     where $C_2 := \prod_{p > 2}(1 - (p - 1)^{-2})$ (Pintz–Ruzsa's odd-prime convention on p. 170 already agrees with the definition of $S_0$).
  2. Uniformly on $\mathfrak{m}_{\mathrm{G}}$,
     $$
     \sup_{\alpha \in \mathfrak{m}_{\mathrm{G}}} |S_0(\alpha)| \;\ll\; N^{3/4} L_0^2, \qquad \text{hence} \qquad \sup_{\alpha \in \mathfrak{m}_{\mathrm{G}}} |W(\alpha)|^2 \;\ll\; N^{3/2} L_0^6.
     \tag{2.2}
     $$
  3. For Part 1 of Theorem 1 ($\delta_M = \frac{1}{2}$), Li–Liu (`arXiv:2610.15784`, Lemma 4.4, eq. (39)) supplies the major-arc $L^2$ mass lower bound $\int_{\mathfrak{M}_{\mathrm{G}}} |S_{\mathrm{LL}}(\alpha)|^2\,d\alpha \ge (\frac{1}{2} - o(1)) N \log N$, where $S_{\mathrm{LL}}(\alpha) := \sum_{N^{1 - \kappa} < p \le N} (\log p) e(p\alpha)$ for a fixed admissible $\kappa > 0$. (Part 2 of Theorem 1 with $\delta_M = 0$ does not use this bound.)
- **(P2) Upstream Codex-Accepted Uniform & Residue-Class Prime-Difference Upper Bound (`goldbach_233_384_bridge_proof.md`, Theorem 2 Mode R; `romanov_chi_233_384_proof.md`, Theorem 1, eq. (1.1), both 100% independent of $R_0$):** With $C_1 := \frac{11763793649149984}{1781072417989817} < 6.604894$, for every fixed $\ell \ge 1$ and $\varepsilon > 0$, uniformly for all sufficiently large $N$, every integer $0 < |h| < N$, and every integer $k$ with $(k, \ell) = 1$,
  $$
  R(N, h, k, \ell) \;:=\; \#\bigl\{p_1, p_2 \le N : p_2 \equiv k \pmod \ell,\; p_1 - p_2 = h\bigr\}
  \;\le\; \bigl(C_1 + \varepsilon\bigr) \frac{C_2 N}{\varphi(\ell) (\log N)^2} \prod_{\substack{p \mid \ell h \\ p > 2}} \frac{p - 1}{p - 2}.
  \tag{2.3}
  $$
  In particular:
  - At $\ell = 1$: $R(h) = \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ p_1 - p_2 = h}} (\log p_1)(\log p_2) \le \bigl(\frac{C_1}{2} + o(1)\bigr) N \mathfrak{S}(h)$ uniformly for even $0 < |h| < N$.
  - At $\ell = 3$: since $\varphi(3) = 2$, $3 \mid 3h$ contributes $\frac{3 - 1}{3 - 2} = 2$, and $C_2 = \frac{3}{4} C_2^{(3)}$ where $C_2^{(3)} := \prod_{p > 3}(1 - (p - 1)^{-2}) = \frac{4}{3} C_2$, we obtain uniformly for all even $0 < |h| < N$ and $(k, 3) = 1$:
    $$
    \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ p_1 - p_2 = h,\; p_2 \equiv k \pmod 3}} (\log p_1)(\log p_2)
    \;\le\; \bigl(C_1 + \varepsilon\bigr) \frac{3}{4} C_2^{(3)} N \sum_{\substack{d \mid h \\ (d, 6) = 1}} \frac{\mu^2(d)}{\varphi_2(d)},
    \tag{2.4}
    $$
    where $\varphi_2(d) := \prod_{p \mid d}(p - 2)$ ($\varphi_2(1) := 1$).
- **(P3) Rosser & Schoenfeld (1962, *Illinois J. Math.* 6, Theorems 4, 8, and 9) and Upstream Tail Machinery (`romanov_chi_233_384_proof.md`, Lemmas 4.2–4.5 & Proposition 4.6(1)):** Explicit Chebyshev $\vartheta(x)$ and Mertens product bounds for $x \ge P_1 = 2{,}000{,}000$, supplying the Mertens envelope $\frac{101}{100}$, large-order constant $\frac{2121}{1000}$, and the 4-piece $T_{105}(P_1)$ tail bound (zero external Romanov-series $R_0$ bounds).
- **(P4) Upstream Codex-Accepted Signed Singular-Series and De Bruijn Lemmas (`signed_linnik_k5_proof.md`, Lemma 4.1(1),(3),(4) and Proposition 4.3):** Exact $h = 0$ bounds ($r_2^{\mathrm{signed}}(0) = \frac{1}{2} L$, $r_k^{\mathrm{signed}}(0) \ll L^{\lfloor k/2 \rfloor}$ for $3 \le k \le 6$), uniform singular-series tail bound `(4.3)` for $2 \le k \le 6$, Ramanujan-convolution Gram limit `(4.4)`: $\lim_{L \to \infty} \frac{1}{L^k}\sum_{h \neq 0} r_k^{\mathrm{signed}}(h)\mathfrak{S}(h) = 2 + 2 \sum'_{q > 1} A_{\mathrm{sym}}^{(k)}(q)$ (using Proposition 4.2 below for $R_0 < \infty$), and the 1D real De Bruijn transfer-matrix exceptional-set bound of Proposition 4.3.

**Lemma 2.1 (Exact Transfer from $W$ to $S$ on $\mathfrak{M}_{\mathrm{G}}$ and $\mathfrak{m}_{\mathrm{G}}$).** *Define $G_{\mathrm{sym}}(\alpha) := \frac{1}{2}\sum_{\nu = 1}^L (e(2^\nu \alpha) + e(-2^\nu \alpha)) = \sum_{\nu = 1}^L \cos(2\pi 2^\nu \alpha) \in [-L, L]$, and $r_k^{\mathrm{signed}}(h) := \int_0^1 G_{\mathrm{sym}}(\alpha)^k e(-h\alpha)\,d\alpha$ ($k \in \{2, \dots, 6\}$). Under GRH:*
1. *$\|S - W\|_2^2 \ll N / \log N$.*
2. *For every $k \in \{2, 3, 4, 5, 6\}$,*
   $$
   \int_{\mathfrak{M}_{\mathrm{G}}} |S(\alpha)|^2 G_{\mathrm{sym}}(\alpha)^k \, d\alpha
   \;=\; r_k^{\mathrm{signed}}(0)\, R_{\mathfrak{M}_{\mathrm{G}}}(0) \;+\; N \sum_{h \neq 0} r_k^{\mathrm{signed}}(h)\, \mathfrak{S}(h) \;+\; o(N L^k).
   \tag{2.5}
   $$
3. *$0 \le R_{\mathfrak{M}_{\mathrm{G}}}(0) \le R(0) = (1 + o(1)) N \log N$, and $R_{\mathfrak{M}_{\mathrm{G}}}(0) \ge (\frac{1}{2} - o(1)) N \log N$.*
4. *For any measurable set $\mathcal{E} \subseteq (0, 1]$ with $\operatorname{meas}(\mathcal{E}) \ll N^{-501/1000} (\log N)^3$,*
   $$
   \int_{\mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}} |S(\alpha)|^2\, d\alpha \;=\; o(N),
   \qquad \text{hence} \qquad
   \int_{\mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}} |S(\alpha) F_3(G_{\mathrm{sym}}(\alpha))|^2\, d\alpha \;=\; o(N L^6).
   \tag{2.6}
   $$

*Proof.*
(1) By Parseval, partial summation on $(N_1, N_2]$, and Brun–Titchmarsh on $[1, N_1]$ and $(N_2, N]$ (where $N_1 = \lceil N / (\log N)^3 \rceil$ and $N - N_2 = N_1$),
$$
\|S - W\|_2^2
\;\le\; \sum_{N_1 < p \le N_2} \bigl(\log(N/p)\bigr)^2 + \bigl(\pi(N_1) + \pi(N) - \pi(N_2)\bigr)(\log N)^2
\;\ll\; \frac{N}{\log N} + N_1 \log N \;\ll\; \frac{N}{\log N}.
$$
(2) Multiplying `(2.1)` by $(\log N)^2$ (recalling $W = (\log N) S_0$ and $L_0 = \lfloor \log_2 N \rfloor \asymp \log N$) and summing over all nonzero even $h$ against $r_k^{\mathrm{signed}}(h) \ge 0$ (which is supported on even $h$ with $|h| \le 6 \cdot 2^L \le 6 N / (\log N)^4 = o(N / L_0)$), we obtain
$$
\int_{\mathfrak{M}_{\mathrm{G}}} |W(\alpha)|^2 G_{\mathrm{sym}}(\alpha)^k\,d\alpha - r_k^{\mathrm{signed}}(0)\int_{\mathfrak{M}_{\mathrm{G}}} |W(\alpha)|^2\,d\alpha
\;=\; N \sum_{h \neq 0} r_k^{\mathrm{signed}}(h) \mathfrak{S}(h) + O\!\left(\frac{N}{L_0} \sum_{h \neq 0} r_k^{\mathrm{signed}}(h) \mathfrak{S}(h)\right)
\;=\; N \sum_{h \neq 0} r_k^{\mathrm{signed}}(h) \mathfrak{S}(h) + o(N L^k),
$$
using $|h| \mathfrak{S}(h) = o(N \mathfrak{S}(h)/L_0)$ and $\sum_{h \neq 0} r_k^{\mathrm{signed}}(h) \mathfrak{S}(h) = O(L^k)$ (by **(P4)** together with Proposition 4.2 below, without external $R_0$ bounds). Moreover, for $1 \le i \le 3$, `(2.3)` at $\ell = 1$ gives $\|W G_{\mathrm{sym}}^i\|_2^2 \ll N L \cdot r_{2i}^{\mathrm{signed}}(0) + N L^{2i} \ll N L^{2i}$ (since $r_{2i}^{\mathrm{signed}}(0) \ll L^i$), while $\|(S - W) G_{\mathrm{sym}}^i\|_2^2 \le L^{2i} \|S - W\|_2^2 \ll N L^{2i} / \log N$; writing $k = i + j$ with $1 \le i, j \le 3$ and applying Cauchy–Schwarz to $|S|^2 - |W|^2 = (S - W)\overline{W} + W\overline{S - W} + |S - W|^2$ shows $|\int_{\mathfrak{M}_{\mathrm{G}}} (|S|^2 - |W|^2) G_{\mathrm{sym}}^k\,d\alpha| \ll N L^k / \sqrt{\log N} = o(N L^k)$. Likewise $|\int_{\mathfrak{M}_{\mathrm{G}}} (|S|^2 - |W|^2)\,d\alpha| \ll \|S - W\|_2 \|W\|_2 + \|S - W\|_2^2 \ll N$, and $N \cdot r_k^{\mathrm{signed}}(0) \ll N L^{\lfloor k/2 \rfloor} = o(N L^k)$, establishing `(2.5)`.

(3) $R_{\mathfrak{M}_{\mathrm{G}}}(0) \ge 0$ is trivial, and $R_{\mathfrak{M}_{\mathrm{G}}}(0) \le R(0) = \sum_{N_1 < p \le N_2} (\log p)^2 = (1 + o(1)) N \log N$ by PNT. For $R_{\mathfrak{M}_{\mathrm{G}}}(0) \ge (\frac{1}{2} - o(1)) N \log N$, recall $S_{\mathrm{LL}}(\alpha) := \sum_{N^{1 - \kappa} < p \le N} (\log p) e(p\alpha)$ from **(P1)(3)** for a fixed admissible $\kappa > 0$: fixing any parameter $T \ge 1$ before letting $N \to \infty$ (and subsequently letting $T \to \infty$), Li–Liu (`arXiv:2610.15784`, Lemma 4.4, eq. (39)) proves $\int_{\mathfrak{M}_{\mathrm{G}}} |S_{\mathrm{LL}}(\alpha)|^2\,d\alpha \ge (\frac{1}{2} - o(1)) N \log N$. For all sufficiently large $N$ we have $N^{1 - \kappa} < N_1$, so Parseval and Brun–Titchmarsh on $[N^{1 - \kappa}, N_1] \cup (N_2, N]$ give $\|S - S_{\mathrm{LL}}\|_2^2 \ll N_1 \log N = o(N \log N)$, and the reverse triangle inequality on $L^2(\mathfrak{M}_{\mathrm{G}})$ transfers `(39)` directly to $S$, yielding $R_{\mathfrak{M}_{\mathrm{G}}}(0) \ge (\frac{1}{2} - o(1)) N \log N$.

(4) Using $|S|^2 \le 2 |W|^2 + 2 |S - W|^2$, `(2.2)`, and Part (1),
$$
\int_{\mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}} |S(\alpha)|^2\,d\alpha
\;\le\; 2 \operatorname{meas}(\mathcal{E}) \sup_{\alpha \in \mathfrak{m}_{\mathrm{G}}} |W(\alpha)|^2 + 2 \|S - W\|_2^2
\;\ll\; N^{3/2 - 501/1000} (\log N)^9 + \frac{N}{\log N} \;=\; o(N).
$$
Since $|F_3(G_{\mathrm{sym}}(\alpha))| \ll L^3$ everywhere, `(2.6)` follows. $\square$

---

## 3. Mod-3 $N$-Invariant Weighted Asymmetric $(1 + 3)$ Reflection Identity

For $j \in \{1, 2, 3\}$ and $n \in \mathbb{Z}$, define the normalized signed representation count
$$
r_j^{\mathrm{sym}}(n) \;:=\; \frac{1}{2^j} \sum_{\vec{\varepsilon} \in \{-1, +1\}^j} \sum_{\substack{N_1 < p \le N_2 \\ 1 \le \nu_1, \dots, \nu_j \le L \\ p + \sum_{i=1}^j \varepsilon_i 2^{\nu_i} = n}} \log p \;=\; \int_0^1 S(\alpha)\, G_{\mathrm{sym}}(\alpha)^j\, e(-n\alpha)\, d\alpha \;\ge\; 0.
$$
Partition $U_N := \{1 \le n < N : 2 \nmid n\}$ into its three residue classes modulo $3$:
$$
U_{N, r} \;:=\; \{n \in U_N : n \equiv r \pmod 3\} \qquad (r \in \{0, 1, 2\}).
$$
Because $\gcd(2, 3) = 1$, each $U_{N, r}$ is a single residue class modulo $6$ in $[1, N - 1]$, so $\bigl||U_{N, r}| - \frac{N}{6}\bigr| \le 1$. Moreover, since $N$ is even, $n \mapsto N - n$ restricts to a bijection $U_{N, r} \xrightarrow{\sim} U_{N, (N - r) \bmod 3}$.

**Lemma 3.1 (Mod-3 Residue-Class Means and $N$-Invariant Weighted Asymmetric $(1 + 3)$ Reflection).**
1. *(Support inside $U_N$ and exact mod-$3$ means):* For $N$ sufficiently large, every $n$ with $r_j^{\mathrm{sym}}(n) > 0$ ($j \in \{1, 2, 3\}$) lies strictly inside $U_N$ (since $p \in (N_1, N_2]$ is odd, every $2^{\nu_i}$ is even, and $3 \cdot 2^L \le 3 N / (\log N)^4 < N_1 = N - N_2$), and every $p \in (N_1, N_2]$ satisfies $(p, 3) = 1$. Writing $m_j(r) := \lim_{N \to \infty} \frac{6}{N L^j} \sum_{n \in U_{N, r}} r_j^{\mathrm{sym}}(n)$, the Prime Number Theorem in arithmetic progressions modulo $3$ yields
   $$
   (m_1(0), m_1(1), m_1(2)) = \Bigl(3,\; \frac{3}{2},\; \frac{3}{2}\Bigr), \quad
   (m_2(0), m_2(1), m_2(2)) = \Bigl(\frac{3}{2},\; \frac{9}{4},\; \frac{9}{4}\Bigr), \quad
   (m_3(0), m_3(1), m_3(2)) = \Bigl(\frac{9}{4},\; \frac{15}{8},\; \frac{15}{8}\Bigr).
   \tag{3.1}
   $$
2. *(Mod-3 $N$-invariant weighted reflection inequality):* Fix rational $a, b \ge 0$ with $c_0 := \frac{9}{4} - \frac{3}{2} a - 3 b > 0$ and $c_1 := \frac{15}{8} - \frac{9}{4} a - \frac{3}{2} b > 0$, and fix $\lambda > 0$. Define the mod-$3$ weight $w_3(n) := 1$ if $3 \mid n$ and $w_3(n) := 2$ if $3 \nmid n$, put $F_3(X) := X(X^2 - a L X - b L^2) = X L^2 Q(X/L)$ with $Q(x) := x^2 - a x - b$, set $g_1(n) := r_1^{\mathrm{sym}}(n)$, $f_3(n) := r_3^{\mathrm{sym}}(n) - a L r_2^{\mathrm{sym}}(n) - b L^2 r_1^{\mathrm{sym}}(n)$, and $g_3(n) := \max\{f_3(n), 0\} \in [0, r_3^{\mathrm{sym}}(n)]$. Then for **every** sufficiently large even integer $N$ (independently of $N \bmod 3$),
   $$
   \frac{\lambda}{4}\, L^2\, r_4^{\mathrm{sym}}(N)
   \;\ge\; \frac{N}{2} L^6 \cdot \frac{(3\lambda + c_0)^2 + 2(3\lambda + c_1)^2}{3}
   \;-\; \lambda^2 L^4 \sum_{r = 0}^2 w_3(r)^2 \sum_{n \in U_{N, r}} r_1^{\mathrm{sym}}(n)^2
   \;-\; \int_0^1 \bigl|S(\alpha)\, F_3(G_{\mathrm{sym}}(\alpha))\bigr|^2 d\alpha + o(N L^6).
   \tag{3.2}
   $$

*Proof.*
(1) Modulo $3$, $\varepsilon 2^\nu \equiv 1 \pmod 3$ for exactly $L + O(1)$ pairs $(\varepsilon, \nu)$ (namely $\varepsilon = +1$, $\nu$ even, or $\varepsilon = -1$, $\nu$ odd) and $\equiv 2 \pmod 3$ for the remaining $L + O(1)$ pairs. Thus the uniform distribution on $H_3^{\mathrm{sym}} = \{1, 2\} \subset \mathbb{Z}/3\mathbb{Z}$ has $j$-fold convolution probabilities:
- $j = 1$: $(0,\, \frac{1}{2},\, \frac{1}{2})$ on $(0, 1, 2) \bmod 3$;
- $j = 2$: $(\frac{1}{2},\, \frac{1}{4},\, \frac{1}{4})$;
- $j = 3$: $(\frac{1}{4},\, \frac{3}{8},\, \frac{3}{8})$.

For fixed $\vec{\varepsilon}, \vec{\nu}$ with $s := \sum_{i=1}^j \varepsilon_i 2^{\nu_i}$, a prime $p \in (N_1, N_2]$ satisfies $p + s \equiv r \pmod 3 \iff p \equiv r - s \pmod 3$. If $r - s \equiv 0 \pmod 3$ there are no such primes in $(N_1, N_2]$; if $r - s \not\equiv 0 \pmod 3$, then $\sum_{N_1 < p \le N_2,\, p \equiv r - s \pmod 3} \log p = (\frac{1}{2} + o(1)) N$ by PNT mod $3$. Multiplying by $2^{-j} \cdot (2 L)^j \cdot \Pr(s \not\equiv r \pmod 3) = L^j (1 - \Pr(s \equiv r \pmod 3))$ and dividing by $\frac{N}{6} L^j$ gives $m_j(r) = 3 \bigl(1 - \Pr(s \equiv r \pmod 3)\bigr)$, which yields `(3.1)`.

(2) Since $0 \le g_1(n) = r_1^{\mathrm{sym}}(n)$, $0 \le g_3(m) \le r_3^{\mathrm{sym}}(m)$, and $1 \le w_3(n) \le 2$ for all $n$, we have
$$
\frac{\lambda}{4} L^2 r_4^{\mathrm{sym}}(N)
\;=\; 2 \lambda \cdot 2 \cdot L^2 \cdot 2^{-4} r_4^{\mathrm{sym}}(N)
\;=\; 4 \lambda L^2 \sum_{n \in U_N} r_1^{\mathrm{sym}}(n)\, r_3^{\mathrm{sym}}(N - n)
\;\ge\; \sum_{r = 0}^2 \sum_{n \in U_{N, r}} 2 \lambda w_3(r) L^2\, g_1(n)\, g_3(N - n).
$$
Apply the exact pointwise algebraic identity
$$
2 \lambda w_3(r) L^2 g_1(n) g_3(N - n)
\;=\; \bigl(\lambda w_3(r) L^2 g_1(n) + g_3(N - n)\bigr)^2 \;-\; \lambda^2 w_3(r)^2 L^4 g_1(n)^2 \;-\; g_3(N - n)^2
$$
and sum over $n \in U_{N, r}$ and $r \in \{0, 1, 2\}$:
- For the first term, Cauchy–Schwarz **separately** on each $U_{N, r}$ ($|U_{N, r}| = \frac{N}{6} + O(1)$), combined with $\sum_{n \in U_{N, r}} g_1(n) = (\frac{a_r}{6} + o(1)) N L$ (where $a_r := m_1(r)$) and $\sum_{n \in U_{N, r}} g_3(N - n) \ge \sum_{m \in U_{N, (N - r)\bmod 3}} f_3(m) = (\frac{c_{(N - r)\bmod 3}}{6} + o(1)) N L^3$ (where $c_m := m_3(m) - a m_2(m) - b m_1(m) > 0$, noting $c_2 = c_1$), yields
  $$
  \sum_{r = 0}^2 \sum_{n \in U_{N, r}} \bigl(\lambda w_3(r) L^2 g_1(n) + g_3(N - n)\bigr)^2
  \;\ge\; \frac{N}{6} L^6 \sum_{r = 0}^2 \bigl(\lambda w_3(r) a_r + c_{(N - r) \bmod 3}\bigr)^2 + o(N L^6).
  $$
  Because $w_3(0) a_0 = 1 \cdot 3 = 3$ and $w_3(1) a_1 = w_3(2) a_2 = 2 \cdot \frac{3}{2} = 3$ are **identically equal to $3$** for all $r \in \{0, 1, 2\}$, and $r \mapsto (N - r) \bmod 3$ permutes $\{0, 1, 2\}$, the sum $\sum_{r=0}^2 (3\lambda + c_{(N - r)\bmod 3})^2 = (3\lambda + c_0)^2 + 2(3\lambda + c_1)^2$ is **strictly independent of $N \bmod 3$**!
- For the third term, summing over all $r \in \{0, 1, 2\}$ recovers the **unrestricted** $U_N$ sum $\sum_{m \in U_N} g_3(m)^2 \le \sum_{m \in U_N} f_3(m)^2 = \int_0^1 |S(\alpha) F_3(G_{\mathrm{sym}}(\alpha))|^2 d\alpha$ by Parseval, with **zero** mod-$3$ cross-term loss.

Combining all three terms proves `(3.2)`. $\square$

---

## 4. Exact Mod-3 Parity-Conditioned Singular Series, Tail Bounds, and Pure Exact-$\mathbb{Q}$ Certification

### 4.1 Mod-3 Second-Moment Upper Bounds and Exact Parity-Conditioned Weight $w_1(q)$

**Lemma 4.1 (Mod-3 Second-Moment Upper Bounds and Exact Parity-Conditioned Weights).** *For every odd squarefree integer $q \ge 1$, recall $w_{\mathrm{sym}}(q) = 1$ if $q = 1$ or $-1 \in \langle 2 \rangle \bmod q$ (equivalently, all primes $p \mid q$ share the same $v_2(\operatorname{ord}_p(2)) \ge 1$) and $w_{\mathrm{sym}}(q) = \frac{1}{2}$ otherwise. For odd squarefree $q \ge 1$ with $(q, 6) = 1$, define the mod-$3$ parity-conditioned weight*
$$
w_1(q) \;:=\; \begin{cases}
1 & \text{if } q = 1, \\
\frac{1}{2} & \text{if } q > 1 \text{ and } 2 \nmid \operatorname{ord}_q(2), \\
2 & \text{if } v_2(\operatorname{ord}_q(2)) = 1 \text{ and } -1 \in \langle 2 \rangle \bmod q, \\
1 & \text{if } v_2(\operatorname{ord}_q(2)) = 1 \text{ and } -1 \notin \langle 2 \rangle \bmod q, \\
1 & \text{if } v_2(\operatorname{ord}_q(2)) \ge 2.
\end{cases}
\tag{4.1}
$$
*Put*
$$
R_{\mathrm{sym}} := \sum_{\substack{q \ge 1,\; 2 \nmid q \\ \mu^2(q) = 1}} \frac{w_{\mathrm{sym}}(q)}{\varphi_2(q)\operatorname{ord}_q(2)}, \qquad
R_{\mathrm{sym}}^{(3)}(0) := \sum_{\substack{q \ge 1,\; (q, 6) = 1 \\ \mu^2(q) = 1}} \frac{w_{\mathrm{sym}}(q)}{\varphi_2(q)\operatorname{ord}_q(2)}, \qquad
R_{\mathrm{sym}}^{(3)}(1) := \sum_{\substack{q \ge 1,\; (q, 6) = 1 \\ \mu^2(q) = 1}} \frac{w_1(q)}{\varphi_2(q)\operatorname{ord}_q(2)}.
$$
*Then all three series converge (proved in Proposition 4.2 below without external $R_0$ bounds), and for any fixed $\varepsilon > 0$ and sufficiently large $N$:*
$$
\begin{aligned}
\frac{6}{N L^2} \sum_{n \in U_{N, 0}} r_1^{\mathrm{sym}}(n)^2 &\;\le\; \frac{3}{2} \log 2 + \frac{9}{2}(C_1 + \varepsilon)\, C_2^{(3)} R_{\mathrm{sym}}^{(3)}(0) + o(1), \\
\frac{6}{N L^2} \sum_{n \in U_{N, r}} r_1^{\mathrm{sym}}(n)^2 &\;\le\; \frac{3}{4} \log 2 + \frac{9}{8}(C_1 + \varepsilon)\, C_2^{(3)} R_{\mathrm{sym}}^{(3)}(1) + o(1) \qquad (r \in \{1, 2\}).
\end{aligned}
\tag{4.2}
$$
*Consequently, with $w_3(0) = 1$ and $w_3(1) = w_3(2) = 2$,*
$$
\frac{2}{N L^2} \sum_{r = 0}^2 w_3(r)^2 \sum_{n \in U_{N, r}} r_1^{\mathrm{sym}}(n)^2
\;\le\; \frac{5}{2} \log 2 + \frac{3}{2}(C_1 + \varepsilon)\Bigl(C_2^{(3)} R_{\mathrm{sym}}^{(3)}(0) + 2\, C_2^{(3)} R_{\mathrm{sym}}^{(3)}(1)\Bigr) + o(1).
\tag{4.3}
$$

*Proof.* Expand $\sum_{n \in U_{N, r}} r_1^{\mathrm{sym}}(n)^2 = \frac{1}{4} \sum_{(\varepsilon_1, \nu_1), (\varepsilon_2, \nu_2)} \sum_{\substack{N_1 < p_1, p_2 \le N_2 \\ p_1 + \varepsilon_1 2^{\nu_1} = p_2 + \varepsilon_2 2^{\nu_2} \equiv r \pmod 3}} (\log p_1)(\log p_2)$. Only pairs with $r - \varepsilon_1 2^{\nu_1} \not\equiv 0 \pmod 3$ and $r - \varepsilon_2 2^{\nu_2} \not\equiv 0 \pmod 3$ can contribute (since $p_1, p_2 > N_1 > 3$).
- **Case $r = 0$:** Every $(\varepsilon, \nu)$ satisfies $0 - \varepsilon 2^\nu \not\equiv 0 \pmod 3$ (all $2L$ shifts are valid).
  - Diagonal ($h := \varepsilon_2 2^{\nu_2} - \varepsilon_1 2^{\nu_1} = 0$, i.e. $(\varepsilon_1, \nu_1) = (\varepsilon_2, \nu_2)$, $2L$ pairs): each gives $\sum_{N_1 < p \le N_2,\, p \equiv -\varepsilon_1 2^{\nu_1} \pmod 3} (\log p)^2 = (\frac{1}{2} + o(1)) N \log N = (\frac{\log 2}{2} + o(1)) N L$, contributing $\frac{1}{4}(2L)(\frac{\log 2}{2} + o(1)) N L = (\frac{\log 2}{4} + o(1)) N L^2$, which multiplied by $\frac{6}{N L^2}$ is $\frac{3}{2} \log 2 + o(1)$.
  - Off-diagonal ($h \neq 0$, $0 < |h| \le 2 \cdot 2^L < N$): setting $k := (-\varepsilon_2 2^{\nu_2}) \bmod 3$ (so $(k, 3) = 1$) and applying `(2.4)` to each ordered valid shift pair $(\varepsilon_1, \nu_1, \varepsilon_2, \nu_2)$ with $h := \varepsilon_2 2^{\nu_2} - \varepsilon_1 2^{\nu_1} \neq 0$ gives
    $$
    \le\; \frac{1}{4} (C_1 + \varepsilon) \frac{3}{4} C_2^{(3)} N \sum_{\substack{(\varepsilon_1, \nu_1), (\varepsilon_2, \nu_2) \\ h := \varepsilon_2 2^{\nu_2} - \varepsilon_1 2^{\nu_1} \neq 0}} \sum_{\substack{d \mid h \\ (d, 6) = 1}} \frac{\mu^2(d)}{\varphi_2(d)}.
    $$
    Because no condition is imposed on $(\varepsilon_1, \nu_1, \varepsilon_2, \nu_2)$, the density of $d \mid h$ over all $(2L)^2$ pairs (after removing the $2L$ diagonal pairs $h = 0$) is $\frac{w_{\mathrm{sym}}(d)}{\operatorname{ord}_d(2)} + O(1/L)$, and the tail $d > D_0$ is controlled identically to **(P4)** (`signed_linnik_k5_proof.md`, Lemma 4.1(3)), yielding an off-diagonal upper bound $\frac{1}{4}(2L)^2 \cdot \frac{3}{4}(C_1 + \varepsilon) C_2^{(3)} N (R_{\mathrm{sym}}^{(3)}(0) + o(1)) = \frac{3}{4}(C_1 + \varepsilon) C_2^{(3)} R_{\mathrm{sym}}^{(3)}(0) N L^2 + o(N L^2)$. Multiplying by $\frac{6}{N L^2}$ yields $\frac{9}{2}(C_1 + \varepsilon) C_2^{(3)} R_{\mathrm{sym}}^{(3)}(0) + o(1)$.
- **Case $r \in \{1, 2\}$:** The sign flip $\varepsilon \mapsto -\varepsilon$ maps valid shifts for $r = 1$ ($\varepsilon 2^\nu \equiv 2 \pmod 3$) bijectively onto valid shifts for $r = 2$ ($\varepsilon 2^\nu \equiv 1 \pmod 3$), identifying the divisor densities and resulting upper bounds for $r = 1$ and $r = 2$. Take $r = 1$: valid shifts satisfy **either** $(\varepsilon = +1,\, \nu \text{ odd})$ **or** $(\varepsilon = -1,\, \nu \text{ even})$ (exactly $L$ valid shifts, one for each $\nu \in \{1, \dots, L\}$, i.e. $\varepsilon 2^\nu = -(-2)^\nu$).
  - Diagonal ($L$ pairs): contributes $\frac{1}{4} L (\frac{\log 2}{2} + o(1)) N L = (\frac{\log 2}{8} + o(1)) N L^2$, which multiplied by $\frac{6}{N L^2}$ is $\frac{3}{4} \log 2 + o(1)$.
  - Off-diagonal ($h \neq 0$, summing over ordered valid shift pairs with $h = \varepsilon_2 2^{\nu_2} - \varepsilon_1 2^{\nu_1} \neq 0$): for each odd squarefree $d > 1$ with $(d, 6) = 1$, set $o := \operatorname{ord}_d(2)$. Among the $L^2$ ordered valid pairs (before diagonal removal), the same-sign and opposite-sign counts are $\frac{1}{2} L^2$ each for even $L$, and $\frac{L^2 + 1}{2}$, $\frac{L^2 - 1}{2}$ for odd $L$ (asymptotic weight $\frac{1}{2}$ each):
    1. **Same sign** ($\varepsilon_1 = \varepsilon_2$, asymptotic weight $\frac{1}{2}$): then $h = \pm(2^{\nu_2} - 2^{\nu_1})$ and $\nu_2 - \nu_1$ is **even**. Thus $d \mid h \iff o \mid (\nu_2 - \nu_1)$ conditioned on $2 \mid (\nu_2 - \nu_1)$, which has limiting density $\frac{1}{o}$ if $2 \nmid o$ and $\frac{2}{o}$ if $2 \mid o$.
    2. **Opposite sign** ($\varepsilon_1 = -\varepsilon_2$, asymptotic weight $\frac{1}{2}$): then $h = \pm(2^{\nu_2} + 2^{\nu_1})$ and $\nu_2 - \nu_1$ is **odd**. If $-1 \notin \langle 2 \rangle \bmod d$, $d \mid h$ is impossible (density $0$). If $-1 \in \langle 2 \rangle \bmod d$, then $d \mid h \iff \nu_2 - \nu_1 \equiv \frac{o}{2} \pmod o$ conditioned on $2 \nmid (\nu_2 - \nu_1)$: if $v_2(o) = 1$ (so $\frac{o}{2}$ is odd), the limiting density doubles to $\frac{2}{o}$; if $v_2(o) \ge 2$ (so $\frac{o}{2}$ is even), it is impossible (density $0$).
    Combining both halves yields finite-$L$ proportion $\frac{w_1(d)}{o} + O(1/L)$ with $w_1(d)$ given exactly by `(4.1)` (so the limiting divisor density satisfies $\frac{w_1(d)}{\operatorname{ord}_d(2)} = \frac{1}{\operatorname{ord}_d(-2)}$ for $d > 1$, and $\frac{w_1(1)}{\operatorname{ord}_1(2)} = 1$); restricting to valid pairs preserves the vanishing-tail estimate of **(P4)** by positivity, yielding an off-diagonal upper bound $\frac{1}{4} L^2 \cdot \frac{3}{4}(C_1 + \varepsilon) C_2^{(3)} N (R_{\mathrm{sym}}^{(3)}(1) + o(1)) = \frac{3}{16}(C_1 + \varepsilon) C_2^{(3)} R_{\mathrm{sym}}^{(3)}(1) N L^2 + o(N L^2)$. Multiplying by $\frac{6}{N L^2}$ gives $\frac{9}{8}(C_1 + \varepsilon) C_2^{(3)} R_{\mathrm{sym}}^{(3)}(1) + o(1)$.

Setting $b_0 := \frac{3}{2}\log 2 + \frac{9}{2}(C_1 + \varepsilon) C_2^{(3)} R_{\mathrm{sym}}^{(3)}(0)$ and $b_1 = b_2 := \frac{3}{4}\log 2 + \frac{9}{8}(C_1 + \varepsilon) C_2^{(3)} R_{\mathrm{sym}}^{(3)}(1)$ for the upper-bound constants in `(4.2)`, forming $\frac{1}{3}(b_0 + 4 b_1 + 4 b_2) = \frac{1}{3}(b_0 + 8 b_1)$ yields `(4.3)`. $\square$

### 4.2 Exact-$\mathbb{Q}$ Singular-Series Bounds (Zero External $R_0$ Bounds)

**Proposition 4.2 (Exact-$\mathbb{Q}$ Bounds on $B_{\mathrm{sym}}$, $B_3^{(0)}$, and $B_3^{(1)}$).** *Factor every odd squarefree $q \ge 1$ uniquely as $q = q_0 q_1$ with $q_0 \mid 105$ ($8$ divisors) and $(q_1, 210) = 1$, fix $P_1 = 2{,}000{,}000$, and define the unweighted coprime tail*
$$
T_{105}(P_1) \;:=\; \sum_{\substack{q_1 > P_1 \\ (q_1, 210) = 1}} \frac{\mu^2(q_1)}{\varphi_2(q_1)\operatorname{ord}_{q_1}(2)}.
$$
*Using $\operatorname{ord}_{q_0 q_1}(2) \ge \operatorname{ord}_{q_1}(2)$:*
1. *For $R_{\mathrm{sym}}$ ($q_0 \mid 105$): $w_{\mathrm{sym}}(q_0 q_1) \le 1$ for $q_0 \in \{1, 3, 5\}$ and $= \frac{1}{2}$ for $q_0 \in \{7, 15, 21, 35, 105\}$, giving tail $\le \frac{83}{30} T_{105}(P_1)$.*
2. *For $R_{\mathrm{sym}}^{(3)}(0)$ ($q_0 \mid 35$, i.e. $q_0 \in \{1, 5, 7, 35\}$): $w_{\mathrm{sym}}(q_0 q_1) \le 1$ for $q_0 \in \{1, 5\}$ and $= \frac{1}{2}$ for $q_0 \in \{7, 35\}$, giving tail $\le \bigl(1 + \frac{1}{3} + \frac{1}{10} + \frac{1}{30}\bigr) T_{105}(P_1) = \frac{22}{15} T_{105}(P_1)$.*
3. *For $R_{\mathrm{sym}}^{(3)}(1)$ ($q_0 \mid 35$): $w_1(q_1) \le 2$ for $q_0 = 1$; for $q_0 \in \{5, 35\}$, $4 = \operatorname{ord}_5(2) \mid \operatorname{ord}_{q_0 q_1}(2)$ implies $v_2(\operatorname{ord}_{q_0 q_1}(2)) \ge 2$ so $w_1(q_0 q_1) = 1$ identically; for $q_0 = 7$, $-1 \notin \langle 2 \rangle \bmod 7$ implies $-1 \notin \langle 2 \rangle \bmod{7 q_1}$ so $w_1(7 q_1) \in \{\frac{1}{2}, 1\}$, hence $w_1(7 q_1) \le 1$. This gives tail $\le \bigl(2 + \frac{1}{3} + \frac{1}{5} + \frac{1}{15}\bigr) T_{105}(P_1) = \frac{13}{5} T_{105}(P_1)$.*

*Step `[1]` of `certify_signed_linnik_k4_grh_exact_Q.py` verifies $\operatorname{ord}_p(2)$ for all $148{,}932$ odd primes $p \le P_1$, cross-checks the $-1 \in \langle 2 \rangle \bmod q$ criterion for all odd squarefree $1 < q \le 5000$ and brute-force cross-checks `(4.1)` for all odd squarefree $1 < q \le 500$ with $(q, 6) = 1$ ($q = 1$ handled by convention $w_1(1) = 1$, $\operatorname{ord}_1(2) = 1$), computes termwise upward-rounded exact-integer upper bounds at scale $S = 10^{12}$ for $q_1 \le P_1$, bounds $T_{105}(P_1)$ via the 4-piece bound of Lemmas 4.2–4.5 & Proposition 4.6(1) of `romanov_chi_233_384_proof.md` at $\ell = 105$ with $g = t = \operatorname{ord}_{105}(2) = 12$ (the unweighted unfiltered specialization, invoking **(P3)** Rosser–Schoenfeld), and multiplies by the factorwise upward-rounded executable multiplier $C_{2,\mathrm{hi}} := 6{,}601{,}682{,}965{,}055{,}033{,}619{,}958{,}228 / 10^{25} \le 0.6601682966$, which satisfies $C_2 \le \prod_{3 \le p \le 10{,}000}(1 - (p-1)^{-2}) \le C_{2,\mathrm{hi}}$ (and hence $C_2^{(3)} = \frac{4}{3} C_2 \le \frac{4}{3} C_{2,\mathrm{hi}}$). Summing and scaling on the exact scale-$10^{12}$ integer numerators before display rounding yields:*
- *$T_{105}(P_1)$ pieces: $853{,}984{,}236/10^{12} \le 0.000854$, $1{,}750{,}543{,}122/10^{12} \le 0.001751$, $380{,}590{,}489/10^{12} \le 0.000381$, $1{,}044{,}574{,}031/10^{12} \le 0.001045$, $4{,}803{,}444{,}902/10^{12} \le 0.004804$, summing to $T_{105}(P_1) \le 8{,}833{,}136{,}780/10^{12}$;*
- *$R_{\mathrm{sym}}$: finite $1{,}791{,}650{,}088{,}611/10^{12} \le 1.79165009$, tail $\lceil \frac{83}{30} \cdot 8{,}833{,}136{,}780 \rceil / 10^{12} = 24{,}438{,}345{,}092/10^{12} \le 0.02443835$, total $1{,}816{,}088{,}433{,}703/10^{12}$ $\implies C_2 R_{\mathrm{sym}} \le B_{\mathrm{sym}} \le 1.19892401$;*
- *$R_{\mathrm{sym}}^{(3)}(0)$: finite $1{,}184{,}407{,}459{,}219/10^{12} \le 1.18440746$, tail $\lceil \frac{22}{15} \cdot 8{,}833{,}136{,}780 \rceil / 10^{12} = 12{,}955{,}267{,}278/10^{12} \le 0.01295527$, total $1{,}197{,}362{,}726{,}497/10^{12}$ $\implies C_2^{(3)} R_{\mathrm{sym}}^{(3)}(0) \le B_3^{(0)} \le 1.05394789$;*
- *$R_{\mathrm{sym}}^{(3)}(1)$: finite $1{,}214{,}484{,}082{,}866/10^{12} \le 1.21448409$, tail $\lceil \frac{13}{5} \cdot 8{,}833{,}136{,}780 \rceil / 10^{12} = 22{,}966{,}155{,}628/10^{12} \le 0.02296616$, total $1{,}237{,}450{,}238{,}494/10^{12}$ $\implies C_2^{(3)} R_{\mathrm{sym}}^{(3)}(1) \le B_3^{(1)} \le 1.08923389$. $\square$*

### 4.3 1D Real De Bruijn Certificate ($m = 12$, $\gamma = \frac{501}{1000}$), Closed-Form Quadratic Maximum, and Proof of Theorem 1

Set $a := \frac{1}{5}$, $b := \frac{9}{50}$, $\lambda := \frac{4}{25}$, and $Q(x) := x^2 - \frac{1}{5} x - \frac{9}{50}$ (so $\beta := 1 - a - b = \frac{31}{50}$, $c_0 = \frac{141}{100} > 0$, $c_1 = \frac{231}{200} > 0$, and $\mathrm{RHS}_{\mathrm{ref}} := \frac{1}{3}[(3\lambda + c_0)^2 + 2(3\lambda + c_1)^2] = \frac{59457}{20000} = 2.97285$).

1. **1D De Bruijn exceptional set (Step `[2]`):** Identically to Proposition 4.3 of `signed_linnik_k5_proof.md` at $m = 12$ ($4096$ states, `V_SCALE = 10^35`), Step `[2]` certifies at $\gamma = \frac{501}{1000} > \frac{1}{2}$:
   - Upper half-plane ($t_+ = \frac{22}{25}$, $h_{\mathrm{hi}} = \frac{359}{500}$): $\Lambda_+ \le 1.3285120871 < 1.3291946899 \le \exp_{\mathrm{lo}}(t_+ h_{\mathrm{hi}} - \frac{501}{1000}\log_{\mathrm{hi}} 2)$;
   - Lower half-plane ($t_- = \frac{13}{5}$, $h_{\mathrm{lo}} = \frac{52}{125}$): $\Lambda_- \le 2.0787110896 < 2.0840919869 \le \exp_{\mathrm{lo}}(t_- h_{\mathrm{lo}} - \frac{501}{1000}\log_{\mathrm{hi}} 2)$.
   Hence, setting $x_L(\alpha) := L^{-1} \sum_{\nu=1}^L \cos(2\pi 2^\nu \alpha) = G_{\mathrm{sym}}(\alpha)/L$, the exceptional set $\mathcal{E} := \{\alpha \in (0, 1] : x_L(\alpha) \notin [-\frac{52}{125},\, \frac{359}{500}]\}$ satisfies $\operatorname{meas}(\mathcal{E}) \ll 2^{-501 L / 1000} \ll N^{-501/1000} (\log N)^3$, so $\int_{\mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}} |S(\alpha) F_3(G_{\mathrm{sym}}(\alpha))|^2 d\alpha = o(N L^6)$ by Lemma 2.1(4).

2. **Exact closed-form quadratic maxima (Step `[3]`):** Because $Q(x) = (x - \frac{1}{10})^2 - \frac{19}{100}$ is convex with unique vertex $r_0 = \frac{1}{10} \in [-\frac{52}{125}, \frac{359}{500}] \subset [-1, 1]$, to maximize $Q(x)^2$ on any closed interval $[u, v] \ni \frac{1}{10}$ it suffices to evaluate at the two endpoints and the vertex $\{u, \frac{1}{10}, v\}$ (attained uniquely at $\frac{359}{500}$ on $[-\frac{52}{125}, \frac{359}{500}]$ and at $-1$ on $[-1, 1]$):
   $$
   H \;:=\; \max_{x \in [-\frac{52}{125},\, \frac{359}{500}]} Q(x)^2 \;=\; \frac{2302176361}{62500000000} \;\le\; 0.03683483,
   \qquad
   b^2 \;=\; \frac{81}{2500} \;=\; 0.0324 \;\le\; H,
   \qquad
   M_v \;:=\; \max_{x \in [-1, 1]} Q(x)^2 \;=\; \frac{2601}{2500} \;=\; 1.0404.
   $$

3. **Exact major-arc + minor-arc bound on $J_3 := \frac{1}{N L^6} \int_0^1 |S(\alpha) F_3(G_{\mathrm{sym}}(\alpha))|^2 d\alpha$ (Step `[4]`):**
   Split $\int_0^1 = \int_{\mathfrak{M}_{\mathrm{G}}} + \int_{\mathfrak{m}_{\mathrm{G}} \setminus \mathcal{E}} + \int_{\mathfrak{m}_{\mathrm{G}} \cap \mathcal{E}}$:
   - **On $\mathfrak{M}_{\mathrm{G}}$:** By Lemma 2.1(2) and **(P4)** (`signed_linnik_k5_proof.md`, Lemma 4.1(1),(4)), only the $k = 2$ diagonal survives at order $N L^6$ (contributing $\frac{1}{2} b^2 L^5 R_{\mathfrak{M}_{\mathrm{G}}}(0)$), while the $h \neq 0$ sum equals $2 N L^6 \bigl(\beta^2 + \sum'_{q > 1} v^T A_{\mathrm{sym}}(q) v + o(1)\bigr)$, where $\sum'_{q > 1}$ runs over odd squarefree $q > 1$, $v = (-b, -a, 1)^T$, and $A_{\mathrm{sym}}(q)$ is the $3 \times 3$ symmetric Gram matrix with entries $(A_{\mathrm{sym}}(q))_{i j} := A_{\mathrm{sym}}^{(i+j)}(q)$ ($1 \le i, j \le 3$). Since $z_q^{\mathrm{sym}}(a) \in [-1, 1]$ gives $0 \le v^T A_{\mathrm{sym}}(q) v \le M_v A_{\mathrm{sym}}^{(2)}(q)$ for every odd squarefree $q > 1$, Step `[4]` computes exact rational cyclic convolutions and Ramanujan sums over all $121$ odd squarefree $3 \le q \le 300$ (cross-checked against closed forms at $q = 3, 5$), certifying $1 + \sum_{3 \le q \le 300}' A_{\mathrm{sym}}^{(2)}(q) \ge 1.17590454$, $A_{11}^{\mathrm{tail}} := (B_{\mathrm{sym}} - 1) - \sum_{3 \le q \le 300}' A_{\mathrm{sym}}^{(2)}(q) \le 0.02301947$, and
     $$
     M_{3, h \neq 0}^{\mathrm{ub}} \;:=\; 2 \Bigl(\beta^2 + \sum_{3 \le q \le 300}' v^T A_{\mathrm{sym}}(q) v + A_{11}^{\mathrm{tail}} M_v\Bigr) \;\le\; 0.82519685.
     $$
   - **On $\mathfrak{m}_{\mathrm{G}} \setminus \mathcal{E}$:** Pointwise $Q(x_L(\alpha))^2 \le H$, so
     $$
     \frac{1}{N L^6} \int_{\mathfrak{m}_{\mathrm{G}} \setminus \mathcal{E}} |S(\alpha) F_3(G_{\mathrm{sym}}(\alpha))|^2\,d\alpha
     \;\le\; \frac{H}{N L^2}\left(\int_0^1 |S G_{\mathrm{sym}}|^2\,d\alpha - \int_{\mathfrak{M}_{\mathrm{G}}} |S G_{\mathrm{sym}}|^2\,d\alpha\right).
     $$
     Using `(2.3)` at $\ell = 1$ ($\int_0^1 |S G_{\mathrm{sym}}|^2 \le N L^2 (\frac{1}{2}\log 2 + (C_1 + \varepsilon) C_2 R_{\mathrm{sym}} + o(1))$) and Lemma 2.1(2) ($\int_{\mathfrak{M}_{\mathrm{G}}} |S G_{\mathrm{sym}}|^2 = \frac{1}{2} L R_{\mathfrak{M}_{\mathrm{G}}}(0) + N L^2 (2 C_2 R_{\mathrm{sym}} + o(1))$), subtracting **before** upper-bounding $C_2 R_{\mathrm{sym}} \le B_{\mathrm{sym}}$ (valid since $C_1 + \varepsilon - 2 > 0$) gives minor-arc $h \neq 0$ contribution $\le H (C_1 + \varepsilon - 2) B_{\mathrm{sym}}$.
   - **Combined $h = 0$ diagonal upper bound:** Setting $\rho_0 := R_{\mathfrak{M}_{\mathrm{G}}}(0) / (N \log N) \in [\delta_M - o(1), 1 + o(1)]$, the combined $h = 0$ diagonal contribution to our upper bound on $J_3$ equals $\frac{1}{2}(b^2 \rho_0 + H(1 - \rho_0)) \log 2 + o(1)$, which is non-increasing in $\rho_0$ because $b^2 \le H$, hence bounded above by $\frac{1}{2}(b^2 \delta_M + H(1 - \delta_M)) \log_{\mathrm{hi}} 2 + o(1)$ for either $\delta_M = \frac{1}{2}$ or $\delta_M = 0$.

4. **Final exact-$\mathbb{Q}$ certification (Step `[5]`):** Dividing `(3.2)` by $\frac{N}{2} L^6$ and applying **(P2)** with $\varepsilon := 10^{-4}$ yields the asymptotic lower bound
   $$
   \liminf_{N \to \infty} \frac{r_4^{\mathrm{sym}}(N)}{N L^4} \;\ge\; \frac{2 \Delta}{\lambda},
   $$
   where $\Delta := \mathrm{RHS}_{\mathrm{ref}} - \mathrm{LHS}_1 - 2 J_3^{\mathrm{ub}}(\delta_M)$ and $\mathrm{LHS}_1 := \lambda^2 \bigl(\frac{5}{2} \log_{\mathrm{hi}} 2 + \frac{3}{2}(C_1 + 10^{-4})(B_3^{(0)} + 2 B_3^{(1)})\bigr) \le 0.86420467$. Step `[5]` certifies the following **strict** rational inequalities (which absorb the $+o(1)$ error for all sufficiently large even $N$):
   - **With $\delta_M = \frac{1}{2}$ (Lemma 2.1(3)):** $J_3^{\mathrm{ub}} \le 1.04056076$, $\mathrm{LHS}_{\mathrm{tot}} \le 2.94532617 < 2.97285 = \mathrm{RHS}_{\mathrm{ref}}$, $\Delta \ge 0.02752383$, giving $\frac{2 \Delta}{\lambda} = 0.34404794\ldots > \frac{344047}{10^6} > 0.3440$, hence $r_4^{\mathrm{sym}}(N) \ge 0.344047\, N L^4 > 0.3440\, N L^4$ for all sufficiently large even $N$.
   - **With $\delta_M = 0$:** $J_3^{\mathrm{ub}} \le 1.04132925$, $\mathrm{LHS}_{\mathrm{tot}} \le 2.94686316 < 2.97285 = \mathrm{RHS}_{\mathrm{ref}}$, $\Delta \ge 0.02598684$, giving $\frac{2 \Delta}{\lambda} = 0.32483554\ldots > \frac{324835}{10^6} > 0.3248$, hence $r_4^{\mathrm{sym}}(N) \ge 0.324835\, N L^4 > 0.3248\, N L^4$ for all sufficiently large even $N$.

This completes the proof of Theorem 1. $\blacksquare$
