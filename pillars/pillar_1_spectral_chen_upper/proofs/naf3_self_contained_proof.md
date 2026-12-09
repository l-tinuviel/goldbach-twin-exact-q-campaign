# Completely Self-Contained Unconditional Binary Parity Breaking on $O((\log N)^3)$ Signed Binary (NAF) Prime Differences (Zero External $R_0$ Bounds)

This document upgrades our earlier proof [`naf3_prime_diff_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/naf3_prime_diff_proof.md) to be **100% independent of all external Romanov-series ($R_0$) bounds** — eliminating the earlier reliance on J. Pintz's bound $C_2 R_0 < 1.2784421041$ (Lemma $2''$, as quoted in Platt–Trudgian 2015, p. 55; cf. the corresponding rounded interval $1.93642 < R_0 < 1.93656$ quoted in Johnston–Trudgian `arXiv:2605.17825v2`, (17)), which we subsequently disproved by an exact finite partial sum in Proposition 2 of our Codex-accepted proof [`romanov_chi_233_384_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/romanov_chi_233_384_proof.md) ($R_0 > 1.9366062$, $C_2 R_0 > 1.2784693$).

**Companion 100% Pure Exact-$\mathbb{Q}$ Certifier:**
- [`certify_naf3_self_contained_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_naf3_self_contained_exact_Q.py)
- SHA-256: `92F65AC047C94961447B59A8CDBDB3EC0BF4B7F4A6C47576E7986828FE783FA9`
- Verified under `python -B -W error -O`: exit code `0` (`78.288s`), zero warnings, AST verified (`0` float literals, `0` `float` names, `0` `assert` nodes, `0` true-division `/` operators; stdlib only: `sys`, `time`, `math`, `bisect`, `fractions`).

---

## 1. Main Theorems (Zero External $R_0$ Bounds)

Every positive integer $h \ge 1$ admits a unique **Non-Adjacent Form (NAF)** signed binary expansion
$$
h \;=\; \sum_{j = 0}^{k} \varepsilon_j 2^j, \qquad \varepsilon_j \in \{-1, 0, +1\}, \quad \varepsilon_k = 1, \quad \varepsilon_j \varepsilon_{j+1} = 0\ \ (\forall\, j \ge 0),
$$
with NAF weight $w_{\mathrm{NAF}}(h) := \#\{j \ge 0 : \varepsilon_j \neq 0\}$. For sufficiently large $N$ (in particular $L \ge 5$), set $L_0 := \lfloor \log_2 N - \sqrt{\log_2 N} \rfloor$, $L := L_0 - 1$, and $N_1 := N^{1 - \kappa_0}$ (where $\kappa_0 = \kappa_0(\varepsilon) \in (0, 1/10)$ is given by Pintz–Ruzsa's major-arc theorem **(E1)** below), so $3 \cdot 2^L < 2 \cdot 2^{L_0} < 3 \cdot 2^{L_0} = o(N)$ and $L = \frac{\log N}{\log 2} + O(\sqrt{\log N})$. Define the pairwise-disjoint **$O((\log N)^3)$ closed classes**, every one of which is **100% disjoint from Romanov's $\{2^d - 2^c : d > c\}$ and $\{2^a : a \ge 0\}$**:
$$
\begin{aligned}
\mathcal{N}_2^+(N) &\;:=\; \bigl\{\,2^a + 2^b \;:\; 1 \le b \le a - 2,\; a \le L\,\bigr\} && \bigl(|\mathcal{N}_2^+(N)| = \tbinom{L-1}{2} = O((\log N)^2)\bigr), \\
\mathcal{N}_3^+(N) &\;:=\; \bigl\{\,2^a + 2^b + 2^c \;:\; 1 \le c \le b - 2,\; b \le a - 2,\; a \le L\,\bigr\} && \bigl(|\mathcal{N}_3^+(N)| = \tbinom{L-2}{3} = O((\log N)^3)\bigr), \\
\mathcal{N}_3^\pm(N) &\;:=\; \bigl\{\,\bigl|2^a + 2^b - 2^c\bigr| \;:\; 1 \le a, b, c \le L,\; \min(|a-b|,|a-c|,|b-c|) \ge 2\,\bigr\} && \bigl(|\mathcal{N}_3^\pm(N)| = 3\tbinom{L-2}{3} = O((\log N)^3)\bigr),
\end{aligned}
$$
and put $\mathcal{N}_3(N) := \mathcal{N}_3^+(N) \sqcup \mathcal{N}_3^\pm(N)$. Count unordered prime pairs in $(N_1, N]^2$:
$$
P_3^+(N) := \#\bigl\{(p, q) \in \mathbb{P}^2 \cap (N_1, N]^2 : p < q,\; q - p \in \mathcal{N}_3^+(N)\bigr\}, \qquad
P_3^\pm(N) := \#\bigl\{(p, q) \in \mathbb{P}^2 \cap (N_1, N]^2 : p < q,\; q - p \in \mathcal{N}_3^\pm(N)\bigr\},
$$
$$
P_3(N) := P_3^+(N) + P_3^\pm(N), \qquad
P_2^+(N) := \#\bigl\{(p, q) \in \mathbb{P}^2 \cap (N_1, N]^2 : p < q,\; q - p \in \mathcal{N}_2^+(N)\bigr\}.
$$

### Proposition 0 (Self-Contained Exact-$\mathbb{Q}$ Upper Bound on $R_0$ and $C_2 R_0$)

*Let $C_2 := \prod_{p > 2}(1 - (p - 1)^{-2})$, $\varphi_2(q) := \prod_{p \mid q}(p - 2)$ (empty product $1$), and $R_0 := \sum'_{q \ge 1} \frac{1}{\varphi_2(q)\operatorname{ord}_q(2)}$ (where $\sum'$ restricts to positive odd squarefree integers and $\operatorname{ord}_1(2) := 1$). Completely independent of all external Romanov-series ($R_0$) bounds (using only elementary divisor/order counting and the explicit Rosser–Schoenfeld prime/Mertens estimates **(E4)** below), Step `[1]` of `certify_naf3_self_contained_exact_Q.py` certifies in exact $\mathbb{Q}$:*
$$
R_0 \;\le\; 1.96487980, \qquad C_2 \;\le\; 0.6601682966, \qquad C_2 R_0 \;\le\; B_0 \;\le\; 1.29715136 \;<\; 1.297152.
\tag{1}
$$

### Theorem 1 (Self-Contained Unconditional $O((\log N)^3)$ Binary Parity Breaking via a One-Line Algebraic Identity — Zero External $R_0$, Zero Quadtree, Works Even Under 1965 Bombieri–Vinogradov)

*Unconditionally — using **only** classical Vinogradov (1937, $\sigma = 4/5$), Pintz–Ruzsa (2020), Proposition 0 above, and a **single** exact-$\mathbb{Q}$ Collatz–Wielandt De Bruijn half-plane showing $-\operatorname{Re}(z_L(\alpha)) \le h$ outside an exceptional set $\mathcal{E}(L)$ of measure $O(2^{-601 L/1000})$ (zero external $R_0$, zero quadtree, zero MPR, zero $A_{22}$, zero GRH) — for every sufficiently large $N$:*
1. *(Using classical Bombieri–Vinogradov 1965, $C_1 = 8$, alone; at $m = 12$, $h = \frac{11}{25}$, $c_2 = \frac{22}{75}$):*
   $$
   \frac{P_3(N)}{N \log N} \;+\; \frac{22}{75 \log 2}\,\frac{P_2^+(N)}{N} \;\ge\; 0.97.
   $$
   *(Even a tiny $m = 6$, $64$-state 1-half-plane certificate $h = \frac{49}{100}$ closes Bombieri–Vinogradov $C_1 = 8$ with weighted margin $\ge +0.447449 > 0.44$.)*
2. *(Using our Codex-accepted $\vartheta_{\max} = \frac{233}{384}$ uniform prime-difference bound $C_1 = \frac{11763793649149984}{1781072417989817} < 6.604894$ from [`goldbach_233_384_bridge_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_233_384_bridge_proof.md), Theorem 2; at $m = 12$, $h = \frac{11}{25}$, $c_2 = \frac{22}{75}$):*
   $$
   \frac{P_3(N)}{N \log N} \;+\; \frac{22}{75 \log 2}\,\frac{P_2^+(N)}{N} \;\ge\; 1.77.
   $$

### Theorem 2 (Self-Contained Restricted Mixed-Sign Form $q - p = \pm(2^{\nu_1} + 2^{\nu_2} - 2^{\nu_3})$ — Excluding All Separated Positive NAF-3 Sums $\mathcal{N}_3^+(N)$)

*Unconditionally — using classical Vinogradov (1937, $\sigma = 4/5$), Pintz–Ruzsa (2020), Proposition 0 above, an $8$-direction Pythagorean De Bruijn left-polygon ($m = 10$, $\gamma = \frac{601}{1000} > \frac{3}{5}$), and an exact-integer dyadic quadtree ($c_2 = \frac{17}{100}$, $\kappa_B = \frac{31}{100}$) — for every sufficiently large $N$:*
1. *(Using our Codex-accepted $\vartheta_{\max} = \frac{233}{384}$ bound $C_1 = \frac{11763793649149984}{1781072417989817} < 6.604894$):*
   $$
   \frac{P_3^\pm(N)}{N \log N} \;+\; \frac{17}{100 \log 2}\,\frac{P_2^+(N)}{N} \;\ge\; 0.30.
   $$
2. *(Using Lichtman's bound $C_1 = 6.7814$ alone):*
   $$
   \frac{P_3^\pm(N)}{N \log N} \;+\; \frac{17}{100 \log 2}\,\frac{P_2^+(N)}{N} \;\ge\; 0.20.
   $$

*Every counted prime pair $(p, q)$ in Theorem 2 literally admits a mixed-sign representation $q - p = \pm(2^{\nu_1} + 2^{\nu_2} - 2^{\nu_3})$ ($1 \le \nu_1, \nu_2, \nu_3 \le L_0$, since $2^a + 2^b = 2^a + 2^{b+1} - 2^b$ with $b + 1 \le L_0$) while remaining $100\%$ disjoint from $\mathcal{N}_3^+(N)$, $\{2^d - 2^c\}$, and $\{2^a\}$.*

---

## 2. Imported Published Inputs (Zero External $R_0$ Citations)

| ID | Reference | Exact Statement Used |
|---|---|---|
| **(E1)** | Pintz & Ruzsa (2020, *Acta Math. Hungar.* 161, Thm 2 & Cor 1; cf. Li–Liu `arXiv:2610.15784`, (24)–(25) & Lemmas 4.1, 4.3) | For fixed sufficiently small $\varepsilon > 0$ and $\kappa_0 = \kappa_0(\varepsilon) > 0$, there exists $P \in [N^{11/25}, N^{4/9 - 1/450}]$ such that the major arcs $\mathfrak{M} = \bigcup_{q \le P}\bigcup_{(r,q)=1} \{\alpha \in (0, 1] : \|\alpha - r/q\| \le P/(qN)\}$ are disjoint, $R_1(0) \ge (\frac{11}{25} - o(1))N\log N$, and there exist $O_\varepsilon(1)$ integers $r_\ell(N)$ (whose odd squarefree parts tend to $\infty$) and a fixed integer $c_\varepsilon \ge 1$ such that $|R_1(h) - N\mathfrak{S}(h)| \le \varepsilon N\mathfrak{S}(h)$ for all even $0 < |h| \le 3\cdot 2^{L_0}$ with $r_\ell \nmid c_\varepsilon h$ for all $\ell$, and $|R_1(h)| \ll_\varepsilon N\mathfrak{S}(h)$ for all even $0 < |h| \le 3\cdot 2^{L_0}$. |
| **(E2)** | Classical Vinogradov (1937) / Vaughan (Davenport, *Multiplicative Number Theory*, Ch. 25) | For any $X \ge 2$ and $\alpha = r/q + \beta$ with $(r, q) = 1$ and $|\beta| \le q^{-2}$, $|S_{\le X}(\alpha)| \ll (X q^{-1/2} + X^{4/5} + (X q)^{1/2})(\log X)^4$. Applying this to $S(\alpha) = S_{\le N}(\alpha) - S_{\le N_1}(\alpha)$ on $\mathfrak{m}$ (where Dirichlet's theorem gives $N^{11/25} \le P < q \le N/P \le N^{14/25}$) yields $|S(\alpha)| \ll N^{4/5}(\log N)^4$ uniformly on $\mathfrak{m}$. |
| **(E3)** | Uniform prime-difference upper bound $R(h) \le \frac{C_1 + o(1)}{2} N \mathfrak{S}(h)$ uniformly for even $0 < |h| < N$ | (a) Classical Bombieri–Vinogradov (1965) + linear sieve: $C_1 = 8$; (b) Lichtman (`arXiv:2309.08522` Thm 1.2 / Johnston–Trudgian `arXiv:2605.17825v2` Prop. 2): $C_1 = 6.7814$; (c) Our Codex-accepted Theorem 2 of [`goldbach_233_384_bridge_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_233_384_bridge_proof.md) (Mode R, 100% independent of $R_0$): $C_1 = \frac{11763793649149984}{1781072417989817} < 6.604894$. |
| **(E4)** | Rosser & Schoenfeld (1962, *Illinois J. Math.* 6, Theorems 4, 8, and 9) | Explicit Chebyshev $\vartheta(x)$ and Mertens product bounds (all hypotheses satisfied for $x \ge P_1 = 2{,}000{,}000$), invoked via Lemma 4.2 of `romanov_chi_233_384_proof.md` to supply the Mertens envelope factor $\frac{101}{100}$ and large-order constant $\frac{2121}{1000}$ in the $T_{105}(P_1)$ tail bound of Proposition 0. |

---

## 3. Proof of Proposition 0 (Self-Contained Exact-$\mathbb{Q}$ Bound $C_2 R_0 \le B_0 < 1.297152$)

Factor every positive odd squarefree integer $q \ge 1$ uniquely as $q = q_0 q_1$, where $q_0 \mid \ell_0 := 3 \cdot 5 \cdot 7 = 105$ ($8$ divisors) and $(q_1, 210) = 1$. Fix $P_1 := 2{,}000{,}000$. Since $\operatorname{ord}_{q_0 q_1}(2) = \operatorname{lcm}(\operatorname{ord}_{q_0}(2), \operatorname{ord}_{q_1}(2)) \ge \operatorname{ord}_{q_1}(2)$ and $\sum_{q_0 \mid 105} \frac{1}{\varphi_2(q_0)} = (1 + 1)(1 + \frac{1}{3})(1 + \frac{1}{5}) = \frac{16}{5}$, we have
$$
R_0 \;\le\; \sum_{q_0 \mid 105} \sum_{\substack{q_1 \le P_1 \\ (q_1, 210) = 1}} \frac{\mu^2(q_1)}{\varphi_2(q_0)\varphi_2(q_1)\operatorname{ord}_{q_0 q_1}(2)} \;+\; \frac{16}{5}\, T_{105}(P_1),
\qquad
T_{105}(P_1) \;:=\; \sum_{\substack{q_1 > P_1 \\ (q_1, 210) = 1}} \frac{\mu^2(q_1)}{\varphi_2(q_1)\operatorname{ord}_{q_1}(2)}.
\tag{2}
$$
Step `[1]` of `certify_naf3_self_contained_exact_Q.py` executes the following exact-$\mathbb{Q}$ certification (zero floating-point arithmetic, zero external Romanov-series $R_0$ inputs):
1. **Verified prime orders:** Sieves odd integers up to $P_1 = 2{,}000{,}000$ and computes exact $\operatorname{ord}_p(2)$ for all $148{,}932$ odd primes $p \le P_1$, checking both $2^d \equiv 1 \pmod p$ and $2^{d/f} \not\equiv 1 \pmod p$ for every prime $f \mid d$.
2. **Termwise upward-rounded finite-sum upper bound ($q_1 \le P_1$):** Sieves squarefree $(q_1, 210) = 1$ up to $P_1$ ($443{,}283$ values including $1$) and accumulates the termwise upward-rounded exact-integer sum $\sum \lceil S / (\varphi_2(q_0)\varphi_2(q_1)\operatorname{ord}_{q_0 q_1}(2)) \rceil$ over all $8$ divisors $q_0 \mid 105$ at scale $S = 10^{12}$, obtaining exact integer numerator $1{,}936{,}613{,}762{,}064$ (certifying $R_0(q_1 \le P_1) \le 1.936613762064 < 1.93661377$).
3. **4-piece tail bound on $T_{105}(P_1)$ (independent of external $R_0$ bounds):** Applies Lemmas 4.2–4.5 & Proposition 4.6(1) of our Codex-accepted proof [`romanov_chi_233_384_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/romanov_chi_233_384_proof.md) at $\ell = 105$ (using **(E4)** Rosser–Schoenfeld for Lemma 4.2's Mertens envelope $\frac{101}{100}$ and large-order constant $\frac{2121}{1000}$, with $P_{\mathrm{tiny}} = 100$, $P_{\mathrm{mid}} = 3000$, $Q_0 = P_1 = 2{,}000{,}000$, $\lfloor \log_2 P_1 \rfloor = 20$, and minimum remaining prime order $m_{\min} = \operatorname{ord}_{31}(2) = 5$, strictly smaller than $\operatorname{ord}_p(2) \ge 21$ for all $p > P_1$), certifying the following exact scale-$10^{12}$ integer numerators:
   - Piece 1 ($P^+(q_1) \le 100$, Rankin optimization over $\alpha \in \{\frac{2}{8}, \frac{3}{8}, \frac{4}{8}, \frac{5}{8}, \frac{6}{8}\}$): $853{,}984{,}236 / 10^{12} \le 0.0008540$;
   - Piece 2a ($P^+(q_1) \in (100, 3000]$, $P^+(q_1 / P^+(q_1)) \le 100$): $1{,}750{,}543{,}122 / 10^{12} \le 0.0017506$;
   - Piece 2b ($P^+(q_1) \in (100, 3000]$, two primes in $(100, 3000]$): $380{,}590{,}489 / 10^{12} \le 0.0003806$;
   - Piece 3 ($P^+(q_1) \in (3000, P_1]$, $d \ge 2$): $1{,}044{,}574{,}031 / 10^{12} \le 0.0010446$;
   - Piece 4 ($P^+(q_1) > P_1$, cyclotomic divisor-count + Abel summation + Mertens tail): $4{,}803{,}444{,}902 / 10^{12} \le 0.0048035$.
   Summing these exact integer numerators **before** display rounding gives $T_{105}(P_1) \le 8{,}833{,}136{,}780 / 10^{12}$; multiplying by $\frac{16}{5}$ with ceiling division gives $\frac{16}{5} T_{105}(P_1) \le 28{,}266{,}037{,}696 / 10^{12} < 0.02826604$; adding to the finite integer numerator $1{,}936{,}613{,}762{,}064$ gives $R_0 \le 1{,}964{,}879{,}799{,}760 / 10^{12} < 1.96487980$ (and proves $R_0 < \infty$ independently of external Romanov-series bounds).
4. **Exact $C_2$ upper bound:** Since every factor $1 - (p - 1)^{-2} < 1$, truncating at $P_{\max} = 10{,}000$ gives $C_2 \le \prod_{3 \le p \le 10{,}000}(1 - (p - 1)^{-2}) \le 0.6601682966$ (at scale $S_{\mathrm{HI}} = 10^{25}$). Multiplying the exact integer numerators gives the exact rational upper bound $C_2 R_0 \le B_0 \le 1.29715136 < 1.297152$. $\square$

---

## 4. Analytic Proof of Theorems 1 and 2 (Replacing the Earlier Proof's External $R_0$ Input by Proposition 0)

Retain the exact notation of [`naf3_prime_diff_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/naf3_prime_diff_proof.md) §3: $S(\alpha) := \sum_{N_1 < p \le N}(\log p) e(p\alpha)$, $G(\alpha) := \sum_{\nu = 1}^L e(2^\nu \alpha)$, $z_L(\alpha) := G(\alpha)/L$, $R(h) := \int_0^1 |S(\alpha)|^2 e(-h\alpha)\,d\alpha$, $R_1(h) := \int_{\mathfrak{M}} |S(\alpha)|^2 e(-h\alpha)\,d\alpha$, and the exact one-line phase-cancellation identity for $z = x + i y \in \mathbb{C}$ with $x = \operatorname{Re} z \ge -h$ and $c_2 := \frac{2}{3} h$:
$$
\operatorname{Re}\!\left(|z|^2 z + \frac{1}{3} z^3 + c_2 z^2\right) + c_2 |z|^2
\;=\; \frac{4}{3} x^2(x + h) \;\ge\; 0.
\tag{3}
$$
The NAF disjointness, exact multiplicities ($2, 6, 2$), non-separated tuple bounds ($O(N/L)$), singular-series asymptotics, major-arc asymptotics, and minor-arc $L^2$ budget
$$
\int_{\mathfrak{m}} |S(\alpha) G(\alpha)|^2\, d\alpha \;\le\; N L^2 \bigl(E_1(C_1) + O(\varepsilon) + o(1)\bigr),
\qquad
E_1(C_1) \;:=\; (C_1 - 2) C_2 R_0 + \frac{14}{25} \log 2,
$$
carry over verbatim from Lemmas 3.1–3.3 of `naf3_prime_diff_proof.md` (with convergence of $R_0 < \infty$ now proved in Proposition 0 without any external Romanov-series bound, and every occurrence of the earlier proof's external input `(E1)` — J. Pintz's Lemma $2''$ decimal $1.2784421041$ quoted by Platt–Trudgian — replaced by our exact-$\mathbb{Q}$ bound $B_0 \ge C_2 R_0$ of Proposition 0).

Specifically, invoking the completion steps of `naf3_prime_diff_proof.md` §3.3 verbatim with the upgraded margins certified in [`certify_naf3_self_contained_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_naf3_self_contained_exact_Q.py):
1. **Step `[2]` (Exact Ramanujan sums over $|\mathcal{Q}_{\mathrm{fin}}| = 381$ moduli, with brute-force verification at $q \in \{3, 5, 7, 15\}$):** Using $B_0 \le 1.29715136$ from Step `[1]`,
   $$
   \sum_{q \in \mathcal{Q}_{\mathrm{fin}}} A_{11}(q) \ge 0.272273, \qquad
   T_{11}(\mathcal{Q}_{\mathrm{fin}}) = (C_2 R_0 - 1) - \sum_{q \in \mathcal{Q}_{\mathrm{fin}}} A_{11}(q) \le (B_0 - 1) - \sum_{q \in \mathcal{Q}_{\mathrm{fin}}} A_{11}(q) \le 0.024878,
   $$
   certifying $S_{2,1} \ge 1.816122$, $S_{3,0} \ge 1.820504$, and $S_{2,0} \ge 2.123727$.
2. **Step `[3]` (Proof of Theorem 1, $\gamma = \frac{601}{1000} > \frac{3}{5}$, explicit $\varepsilon_{C_1} = 10^{-4}$ absorption):** With $E_{1,\mathrm{ub}}(C) := (C - 2) B_0 + \frac{14}{25} \ln 2_{\mathrm{hi}} \ge E_1(C)$ and the exact Collatz–Wielandt De Bruijn half-plane $-\operatorname{Re} z_L(\alpha) \le h$ outside $\mathcal{E}(L)$ ($\operatorname{meas}(\mathcal{E}(L)) \ll 2^{-601 L/1000}$, so $\int_{\mathfrak{m}\cap\mathcal{E}(L)} |S(\alpha)|^2 |F(z_L(\alpha))|\,d\alpha = o(N)$ by **(E2)**):
   - At $m = 6$ ($M = 64$ states, $t = \frac{14}{5}$, $h = \frac{49}{100}$, $c_2 = \frac{49}{150}$, CW slack $\ge 11024\text{ ppm}$), under Bombieri–Vinogradov ($C_1 = 8 + 10^{-4}$): weighted margin $\ge +0.447449 > 0.44$.
   - At $m = 12$ ($M = 4096$ states, $t = \frac{16}{5}$, $h = \frac{11}{25}$, $c_2 = \frac{22}{75}$, CW slack $\ge 3027\text{ ppm}$), $\mathrm{main} \ge 3.045917$:
     - Under Bombieri–Vinogradov ($C_1 = 8 + 10^{-4}$): $c_2 E_{1,\mathrm{ub}} \le 2.396886$, margin $\ge +0.649031 > 0.64$, and $c_0 = \mathrm{margin}/(2(\ln 2_{\mathrm{hi}})^3) \ge 0.9744 > 0.97$.
     - Under our $\frac{233}{384}$ bound ($C_1 = \frac{11763793649149984}{1781072417989817} + 10^{-4}$): $c_2 E_{1,\mathrm{ub}} \le 1.866051$, margin $\ge +1.179866 > 1.17$, and $c_0 \ge 1.7714 > 1.77$.
   Applying the Parseval prime-pair conversion of `naf3_prime_diff_proof.md` §3.3 (Proof of Theorem 1, step 2) and choosing $\varepsilon > 0$ sufficiently small in **(E1)** to absorb $O(\varepsilon)$ inside the strict margins $0.9744 > 0.97$ and $1.7714 > 1.77$ completes the proof of Theorem 1.
3. **Step `[4]` (Proof of Theorem 2, $8$-direction Pythagorean De Bruijn $m = 10$ + dyadic quadtree):** Following `naf3_prime_diff_proof.md` §3.3 (Proof of Theorem 2, steps 1–3) verbatim:
   - All $8$ Pythagorean half-planes $(c_j, s_j)$ pass with minimum CW slack $\ge 1714\text{ ppm}$; by conjugation $\alpha \mapsto 1 - \alpha$, their $y \mapsto -y$ reflections $(c_j, -s_j)$ hold with the exact same measure bound, defining the symmetric polygon $K_B$.
   - For $x \ge 0$ and all $y \in \mathbb{R}$, since $\kappa_B = \frac{31}{100} > \frac{17}{100} = c_2 > 0$, we have $g_B(x, y) = -x(x^2 + y^2) - \frac{48}{100}x^2 - \frac{14}{100}y^2 \le 0$ directly.
   - By $y \mapsto -y$ symmetry of both $K_B$ and $g_B$, it suffices to certify $g_B(x, y) \le 0$ on $K_B \cap \{x \le 0,\, y \ge 0\} \subseteq [-\frac{1}{2}, 0] \times [0, \frac{1}{2}]$ (using the $90^\circ$ plane $y \le 0.4695$ and $180^\circ$ plane $x \ge -0.4417$), which `certify_theorem2_quadtree` certifies continuously via exact-integer monotonic/mean-value bounds (`c_2 = 17/100`, `kappa_B = 31/100`, `out=268, disk=4, proved=1157, max_depth=10`).
   - Thus $\operatorname{Re}(|z_L|^2 z_L + c_2 z_L^2) \ge -\kappa_B |z_L|^2$ on all of $\mathfrak{m}\setminus\mathcal{E}(L)$. With $\mathrm{main}_{T2} \ge 2.177156$:
     - Under Lichtman ($C_1 = 6.7814 + 10^{-4}$): $\kappa_B E_{1,\mathrm{ub}} \le 2.043053$, margin $\ge +0.134103 > 0.13$, and $c_0 = \mathrm{margin}/(2(\ln 2_{\mathrm{hi}})^3) \ge 0.2013 > 0.20$.
     - Under our $\frac{233}{384}$ bound ($C_1 = \frac{11763793649149984}{1781072417989817} + 10^{-4}$): $\kappa_B E_{1,\mathrm{ub}} \le 1.972077$, margin $\ge +0.205080 > 0.20$, and $c_0 = \mathrm{margin}/(2(\ln 2_{\mathrm{hi}})^3) \ge 0.3079 > 0.30$.
   Applying the Parseval prime-pair conversion of `naf3_prime_diff_proof.md` §3.3 (Proof of Theorem 2, step 3) and choosing $\varepsilon > 0$ small enough in **(E1)** to absorb $O(\varepsilon)$ inside the strict margins $0.2013 > 0.20$ and $0.3079 > 0.30$ completes the proof of Theorem 2. $\blacksquare$
