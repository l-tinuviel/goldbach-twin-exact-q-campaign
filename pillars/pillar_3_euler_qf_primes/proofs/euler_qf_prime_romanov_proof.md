# Unconditional Euler Principal Quadratic-Form Prime Romanov & Signed Romanov's Theorem ($n = (x^2 + d y^2) + 2^k$ and $|n - (x^2 + d y^2)| = 2^k$) Across All Ten Classical Forms $d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$ in Pure Exact $\mathbb{Q}$

This document proves **unconditional**, self-contained (zero external $R_0(2)$ citations) positive lower densities — together with **universal macroscopic-subinterval transfer**, **strictly positive true global one-sided unique-representation densities** $\underline{d}_{1, +}^{(d)} > 0$ and $\underline{d}_{\le 2, +}^{(d)} > 0$ across **all ten forms**, **strictly positive local bounded-shift signed unique-representation densities** for $d \in \{5, 10, 13, 15\}$, and **strictly positive local bounded-shift signed $\le 2$-representation densities** for $d \in \{5, 7, 10, 13, 15\}$ — for integers representable as the sum or difference of a power of two and a prime of Euler's ten classical one-class-per-genus principal binary quadratic forms:
$$
p \;=\; x^2 + d y^2, \qquad d \;\in\; \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}.
$$

All exact rational computations — Step 0 exhaustive brute-force verification of all ten quadratic-form prime characterizations over the $1{,}228$ odd prime candidates $3 \le p \le 10{,}000$ ($12{,}272$ coprime comparisons with $\gcd(p, 2 d) = 1$, `0` mismatches), Step 1 self-contained base-2 dual kernel $A_{\ell_0, 2}^{\pm}(g)$ at $Q_0 = P_1 = 20{,}000{,}000$ (with $86$ exhaustive small-$q$ checks of the $A^-$ formula across all eligible odd squarefree $3 \le q \le 500$), Step 2 exact $D_{24}$ (one-sided) and $(D_{24} \times \mathbb{Z}_2)$ (signed) orbit evaluations across all six odd-modulus congruence families $q_{\mathrm{odd}} \in \{1, 3, 5, 7, 13, 15\}$ dividing $\ell_{\mathrm{base}} = 23{,}205$ (backed on $\ell_{\mathrm{test}} = 11 \ell_{\mathrm{base}}$ by Tier-A checks covering every occurring member of up to two selected orbits per sign mode and family plus explicit reflection checks, and Tier-B literal CRT checks across $4$ base residues $\times 11$ lifts $= 44$ literal CRT residues per family), and Step 3 exact $2^e$-power-modulus transfer with explicit regression guards locking all positive absolute densities, local admissibility fractions, relative percentage floors, and $\ell_{\mathrm{base}}$ survival counts — are executed in 100% pure exact $\mathbb{Q}$ by [`certify_euler_qf_romanov_exact_Q.py`](certify_euler_qf_romanov_exact_Q.py) (SHA-256 `59FBF8B553540E1947F3DC6B9947E5F7B7B34DCF1A2B31AEE21BA57F3F7422E8`, AST verified externally: `0` float literals / `0` `float` names / `0` `assert` / `0` `/` true-division, stdlib only, `python -B -W error -O` clean).

---

## 1. Statements of Main Theorems

For each $d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$, let $\mathcal{P}_d := \{p \text{ prime} : \exists x, y \in \mathbb{Z},\; p = x^2 + d y^2\}$. Put $L_*(N) := \lfloor \log_2(N / (\log N)^3) \rfloor$. For any integer $n \ge 1$ and $N \ge 3$, define:
- the **true global one-sided representation count** $r_+^{(d), \mathrm{glob}}(n) := \#\{(p, \nu) : p \in \mathcal{P}_d,\; \nu \ge 1,\; p + 2^\nu = n\}$;
- the **global signed representability indicator** $\mathbf{1}_{\exists (p, \nu) \in \mathcal{P}_d \times \mathbb{Z}_{\ge 1} : |n - p| = 2^\nu}$;
- the **local bounded-shift signed count** $r_{\pm}^{(d)}(n; N) := \#\{(p, \nu, \varepsilon) : p \in \mathcal{P}_d,\; e_d \le \nu \le L_*(N),\; \varepsilon \in \{-1, +1\},\; n = p + \varepsilon 2^\nu\}$, where $e_d \in \{1, 2, 3\}$ is the $2$-adic modulus exponent in Lemma 2.1.

For every macroscopic subinterval $[\theta_1, \theta_2]$ ($0 \le \theta_1 < \theta_2 \le 1$) and $A \subseteq \mathbb{Z}_{\ge 1}$, write $\underline{d}_{[\theta_1, \theta_2]}(A) := \liminf_{N \to \infty} \frac{\#(A \cap (\theta_1 N, \theta_2 N])}{(\theta_2 - \theta_1) N}$, and $\underline{d}(A) := \underline{d}_{[0, 1]}(A)$.

**Theorem 1 (Unconditional One-Sided Euler Quadratic-Form Prime Romanov & Global Unique-Representation Densities).**
*Unconditionally (importing our frozen upstream `grid_scale = 5` Mode R uniform prime-difference constant $C_1 = \frac{11754061837036680}{1781072417989817} < 6.599430$ with explicit $\varepsilon_{\mathrm{charge}} = 10^{-6}$, the AP and macroscopic-subinterval sieve bound of frozen Theorem 2, the Generalized Lemmas 4.2–4.5 & Proposition 4.6 singular-series tail estimates derived in Lemma 2.2 of frozen [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md) beyond $P_1 = 20{,}000{,}000$, and the Tail Domination Lemma of frozen [`signed_romanov_five_bases_proof.md`](signed_romanov_five_bases_proof.md)), for every $d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$ and **every** macroscopic subinterval $[\theta_1, \theta_2]$ ($0 \le \theta_1 < \theta_2 \le 1$), the global one-sided densities*
$$
\underline{d}_+^{(d)} := \underline{d}_{[\theta_1, \theta_2]}\bigl(\{n : r_+^{(d), \mathrm{glob}}(n) \ge 1\}\bigr),
\quad
\underline{d}_{1, +}^{(d)} := \underline{d}_{[\theta_1, \theta_2]}\bigl(\{n : r_+^{(d), \mathrm{glob}}(n) = 1\}\bigr),
\quad
\underline{d}_{\le 2, +}^{(d)} := \underline{d}_{[\theta_1, \theta_2]}\bigl(\{n : 1 \le r_+^{(d), \mathrm{glob}}(n) \le 2\}\bigr)
$$
*(with the stated lower bound for $\underline{d}_+^{(d)}$ already attained inside $e_d \le \nu \le L_*(N)$) satisfy the certified lower bounds below, where $\rho_{\mathrm{adm}}^+(d)$ denotes the exact local admissibility density mod $M_d := 2^{e_d} q_{\mathrm{odd}}(d)$ for unramified primes ($p \bmod 2^{e_d} \in S_2(d)$ and $p \bmod q_{\mathrm{odd}}(d) \in S_{\mathrm{odd}}(d)$) with exponents $\nu \ge e_d$, and $\mathrm{rel}_+^{(d)} := \underline{d}_+^{(d)} / \rho_{\mathrm{adm}}^+(d)$:*

| Form $x^2 + d y^2$ | Congruence Law ($p \nmid 2 d$) | Local Mod $M_d$ & $\rho_{\mathrm{adm}}^+(d)$ | Global $\underline{d}_+^{(d)} >$ | Admissible Rel. $\mathrm{rel}_+^{(d)} >$ | Global Unique $\underline{d}_{1, +}^{(d)} >$ | Global $\le 2$-Rep $\underline{d}_{\le 2, +}^{(d)} >$ |
|---|---|---:|---:|---:|---:|---:|
| **$d = 1$: $x^2 + y^2$** | $p \equiv 1 \pmod 4$ | $4$ ($\frac{1}{4}$) | **`0.06461344`** | `25.8453%` | **`0.00000281`** | **`0.00016192`** |
| **$d = 2$: $x^2 + 2 y^2$** | $p \equiv 1, 3 \pmod 8$ | $8$ ($\frac{1}{4}$) | **`0.06461344`** | `25.8453%` | **`0.00000281`** | **`0.00016192`** |
| **$d = -2$: $x^2 - 2 y^2$** | $p \equiv 1, 7 \pmod 8$ | $8$ ($\frac{1}{4}$) | **`0.06461344`** | `25.8453%` | **`0.00000281`** | **`0.00016192`** |
| **$d = 3$: $x^2 + 3 y^2$** | $p \equiv 1 \pmod 3$ | $6$ ($\frac{1}{3}$) | **`0.08322504`** | `24.9675%` | **`0.00000562`** | **`0.00032385`** |
| **$d = 5$: $x^2 + 5 y^2$** | $p \equiv 1, 9 \pmod{20}$ | $20$ ($\frac{1}{4}$) | **`0.04842301`** | `19.3692%` | **`0.00000562`** | **`0.00032383`** |
| **$d = 6$: $x^2 + 6 y^2$** | $p \equiv 1, 7 \pmod{24}$ | $24$ ($\frac{1}{6}$) | **`0.04161252`** | `24.9675%` | **`0.00000281`** | **`0.00016192`** |
| **$d = 7$: $x^2 + 7 y^2$** | $p \equiv 1, 2, 4 \pmod 7$ | $14$ ($\frac{3}{7}$) | **`0.09976781`** | `23.2791%` | **`0.00004748`** | **`0.00196263`** |
| **$d = 10$: $x^2 + 10 y^2$** | $p \equiv 1, 9, 11, 19 \pmod{40}$ | $40$ ($\frac{1}{4}$) | **`0.04842301`** | `19.3692%` | **`0.00000562`** | **`0.00032383`** |
| **$d = 13$: $x^2 + 13 y^2$** | $p \equiv 1 \pmod 4$, $(\frac{p}{13}) = +1$ | $52$ ($\frac{1}{4}$) | **`0.05429848`** | `21.7193%` | **`0.00002794`** | **`0.00117492`** |
| **$d = 15$: $x^2 + 15 y^2$** | $p \equiv 1, 4 \pmod{15}$ | $30$ ($\frac{7}{30}$) | **`0.05508437`** | `23.6075%` | **`0.00000843`** | **`0.00048574`** |

*(Note: For $d \in \{1, 2, -2\}$, our unified 9-prime modulus $\ell = 48{,}988{,}794{,}855$ certifies $\underline{d}_+^{(d)} > 0.06461344$ simultaneously with all other forms; applying $2^e$-transfer directly to the 10-prime modulus of frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) yields the slightly higher $\frac{1}{2}(0.12947755) > 0.06473877$ for $d \in \{1, 2, -2\}$ alone.)*

**Theorem 2 (Unconditional Signed Euler Quadratic-Form Prime Romanov & Local Covering-Obstruction Gains).**
*Unconditionally, for every $d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$ and **every** macroscopic subinterval $[\theta_1, \theta_2]$ ($0 \le \theta_1 < \theta_2 \le 1$), the global signed representability density $\underline{d}_{\pm}^{(d)} := \underline{d}_{[\theta_1, \theta_2]}(\{n : \exists p \in \mathcal{P}_d, \nu \ge 1, |n - p| = 2^\nu\})$ (whose stated lower bound below is already attained inside the bounded-shift window $e_d \le \nu \le L_*(N)$), its local-admissible relative density $\mathrm{rel}_{\pm}^{(d)} := \underline{d}_{\pm}^{(d)} / \rho_{\mathrm{adm}}^{\pm}(d)$ (where $\rho_{\mathrm{adm}}^{\pm}(d)$ is the exact local admissibility density mod $M_d := 2^{e_d} q_{\mathrm{odd}}(d)$ for unramified primes and signed shifts $\pm 2^\nu$ with $\nu \ge e_d$), and the local bounded-shift signed multiplicity densities $\underline{d}_{1, \pm}^{(d, L_*)} := \liminf_{N \to \infty} \frac{\#\{n \in (\theta_1 N, \theta_2 N] : r_{\pm}^{(d)}(n; N) = 1\}}{(\theta_2 - \theta_1) N}$ and $\underline{d}_{\le 2, \pm}^{(d, L_*)} := \liminf_{N \to \infty} \frac{\#\{n \in (\theta_1 N, \theta_2 N] : 1 \le r_{\pm}^{(d)}(n; N) \le 2\}}{(\theta_2 - \theta_1) N}$ satisfy (where the "Bound Gain" column compares the certified lower bounds in Theorems 2 and 1):*

| Form $x^2 + d y^2$ | Local Mod $M_d$ & $\rho_{\mathrm{adm}}^{\pm}(d)$ | Global Signed $\underline{d}_{\pm}^{(d)} >$ | Admissible Rel. $\mathrm{rel}_{\pm}^{(d)} >$ | Bound Gain vs. Thm. 1 | Local Signed $\underline{d}_{1, \pm}^{(d, L_*)} >$ | Local Signed $\underline{d}_{\le 2, \pm}^{(d, L_*)} >$ |
|---|---:|---:|---:|---:|---:|---:|
| **$d = 1$: $x^2 + y^2$** | $4$ ($\frac{1}{4}$) | **`0.07003209`** | `28.0128%` | `+8.4%` | — | — |
| **$d = 2$: $x^2 + 2 y^2$** | $8$ ($\frac{1}{4}$) | **`0.07003209`** | `28.0128%` | `+8.4%` | — | — |
| **$d = -2$: $x^2 - 2 y^2$** | $8$ ($\frac{1}{4}$) | **`0.07003209`** | `28.0128%` | `+8.4%` | — | — |
| **$d = 3$: $x^2 + 3 y^2$** | $6$ ($\frac{1}{3}$) | **`0.09203838`** | `27.6115%` | `+10.6%` | — | — |
| **$d = 5$: $x^2 + 5 y^2$** | $20$ ($\frac{1}{4}$) | **`0.06458329`** | `25.8333%` | **`+33.4%`** | **`0.00000281`** | **`0.00016191`** |
| **$d = 6$: $x^2 + 6 y^2$** | $24$ ($\frac{1}{6}$) | **`0.04601919`** | `27.6115%` | `+10.6%` | — | — |
| **$d = 7$: $x^2 + 7 y^2$** | $14$ ($\frac{1}{2}$) | **`0.13069041`** | `26.1380%` | **`+31.0%`** | — | **`0.00000852`** |
| **$d = 10$: $x^2 + 10 y^2$** | $40$ ($\frac{1}{4}$) | **`0.06458329`** | `25.8333%` | **`+33.4%`** | **`0.00000281`** | **`0.00016191`** |
| **$d = 13$: $x^2 + 13 y^2$** | $52$ ($\frac{1}{4}$) | **`0.06533307`** | `26.1332%` | **`+20.3%`** | **`0.00000139`** | **`0.00006241`** |
| **$d = 15$: $x^2 + 15 y^2$** | $30$ ($\frac{1}{3}$) | **`0.08357158`** | `25.0714%` | **`+51.7%`** | **`0.00000562`** | **`0.00032383`** |

---

## 2. Exact Prime Characterizations for the Ten Classical Euler Forms

**Lemma 2.1 (Classical Genus-Theory Characterizations of $\mathcal{P}_d$).**
*For every $d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$, write $M_d = 2^{e_d} q_{\mathrm{odd}}(d)$ with $(e_d, S_2(d), q_{\mathrm{odd}}(d), S_{\mathrm{odd}}(d))$ as below. Then an odd prime $p$ with $\gcd(p, 2 d) = 1$ lies in $\mathcal{P}_d$ if and only if $p \bmod 2^{e_d} \in S_2(d)$ and $p \bmod q_{\mathrm{odd}}(d) \in S_{\mathrm{odd}}(d)$:*

| $d$ | Disc. $D$ | Class No. $h(D)$ | Primitive Reduced Forms / Principal Rep. | $e_d$ & $S_2(d) \bmod 2^{e_d}$ | $q_{\mathrm{odd}}(d)$ & $S_{\mathrm{odd}}(d) \bmod q_{\mathrm{odd}}(d)$ |
|---:|---:|---:|---|---|---|
| $1$ | $-4$ | $1$ | $(1, 0, 1)$ | $2$, $\{1\}$ | $1$, $\{0\}$ |
| $2$ | $-8$ | $1$ | $(1, 0, 2)$ | $3$, $\{1, 3\}$ | $1$, $\{0\}$ |
| $-2$ | $+8$ | $h^+ = 1$ | $(1, 0, -2)$ (principal rep.) | $3$, $\{1, 7\}$ | $1$, $\{0\}$ |
| $3$ | $-12$ | $1$ | $(1, 0, 3)$ | $1$, $\{1\}$ | $3$, $\{1\}$ |
| $5$ | $-20$ | $2$ | $(1, 0, 5),\; (2, 2, 3)$ | $2$, $\{1\}$ | $5$, $\{1, 4\}$ |
| $6$ | $-24$ | $2$ | $(1, 0, 6),\; (2, 0, 3)$ | $3$, $\{1, 7\}$ | $3$, $\{1\}$ |
| $7$ | $-28$ | $1$ | $(1, 0, 7)$ | $1$, $\{1\}$ | $7$, $\{1, 2, 4\}$ |
| $10$ | $-40$ | $2$ | $(1, 0, 10),\; (2, 0, 5)$ | $3$, $\{1, 3\}$ | $5$, $\{1, 4\}$ |
| $13$ | $-52$ | $2$ | $(1, 0, 13),\; (2, 2, 7)$ | $2$, $\{1\}$ | $13$, $\{1, 3, 4, 9, 10, 12\}$ |
| $15$ | $-60$ | $2$ | $(1, 0, 15),\; (3, 0, 5)$ | $1$, $\{1\}$ | $15$, $\{1, 4\}$ |

*Proof.*
- **Positive definite $d > 0$:** By Lagrange–Gauss reduction (Cox [Cox13, Theorems 2.8, 2.26, 3.15]), an odd prime $p \nmid 2 d$ is represented by *some* primitive positive definite binary quadratic form of discriminant $D = -4 d$ iff $(\frac{-d}{p}) = +1$. Checking all reduced triples $(a, b, c)$ with $b^2 - 4 a c = -4 d$, $\gcd(a, b, c) = 1$, $|b| \le a \le c$ ($b \ge 0$ if $|b| = a$ or $a = c$) gives the exact class numbers $h(-4 d) \in \{1, 2\}$ and complete reduced form lists tabulated above. When $h(-4 d) = 1$ ($d \in \{1, 2, 3, 7\}$), quadratic reciprocity directly converts $(\frac{-d}{p}) = +1$ into the stated congruences. When $h(-4 d) = 2$ ($d \in \{5, 6, 10, 13, 15\}$), the two reduced forms lie in distinct genera separated by the stated genus characters:
  - $d = 5$: $x^2 + 5 y^2 \equiv 1, 9 \pmod{20}$ vs. $2 x^2 + 2 x y + 3 y^2 \equiv 3, 7 \pmod{20}$ (since $2(2 x^2 + 2 x y + 3 y^2) = (2 x + y)^2 + 5 y^2$ forces $2 p \equiv 1, 4 \pmod 5$, hence $p \equiv 2, 3 \pmod 5$, and for odd $p$ forces $y$ odd so $(2 x + y)^2 + 5 y^2 \equiv 6 \pmod 8$, hence $p \equiv 3 \pmod 4$).
  - $d = 6$: $x^2 + 6 y^2 \equiv 1, 7 \pmod{24}$ vs. $2 x^2 + 3 y^2 \equiv 5, 11 \pmod{24}$ (separated by $(\frac{p}{3}) = +1$ vs. $-1$).
  - $d = 10$: $x^2 + 10 y^2 \equiv 1, 9, 11, 19 \pmod{40}$ (i.e., $p \equiv 1, 3 \pmod 8$ and $p \equiv 1, 4 \pmod 5$) vs. $2 x^2 + 5 y^2 \equiv 7, 13, 23, 37 \pmod{40}$ (separated by $(\frac{p}{5}) = +1$ vs. $-1$).
  - $d = 13$: $x^2 + 13 y^2 \equiv 1 \pmod 4$ and $(\frac{p}{13}) = +1$ vs. $2 x^2 + 2 x y + 7 y^2$ (for which $2 p = (2 x + y)^2 + 13 y^2$ forces $p \equiv 3 \pmod 4$ and $(\frac{p}{13}) = (\frac{2}{13}) = -1$).
  - $d = 15$: $x^2 + 15 y^2 \equiv 1, 4 \pmod{15}$ (i.e., $(\frac{p}{3}) = (\frac{p}{5}) = +1$) vs. $3 x^2 + 5 y^2 \equiv 2, 8 \pmod{15}$ (i.e., $(\frac{p}{3}) = (\frac{p}{5}) = -1$).
- **Indefinite $d = -2$:** The ring $\mathbb{Z}[\sqrt{2}]$ is a Euclidean domain (hence a UFD) with fundamental unit $1 + \sqrt{2}$ of norm $-1$, so an odd prime $p$ splits in $\mathbb{Q}(\sqrt{2})$ (i.e., $(\frac{2}{p}) = +1 \iff p \equiv 1, 7 \pmod 8$) iff $p = \pm(x^2 - 2 y^2)$; multiplying by $1 + \sqrt{2}$ flips the sign of the norm, so $p = x^2 - 2 y^2$ is solvable iff $p \equiv 1, 7 \pmod 8$. Moreover, if $x > \sqrt{2 p}$ and $y > 0$, multiplying $(x + y\sqrt{2})$ by the norm-$+1$ unit $3 - 2\sqrt{2}$ gives $0 < x' = 3 x - 4 y < x$ (since $9 x^2 - 16 y^2 = x^2 + 8 p > 0$ and $x < 2 y \iff x^2 > 2 p$), so minimal descent (taking $|y'|$ after each step) guarantees a solution with $x^2 \le 2 p$, hence $0 \le y \le \lfloor \sqrt{p / 2} \rfloor \le \lfloor \sqrt{p} \rfloor$.
- **Computational verification:** Step 0 of [`certify_euler_qf_romanov_exact_Q.py`](certify_euler_qf_romanov_exact_Q.py) independently verifies all ten characterizations over the $1{,}228$ odd prime candidates $3 \le p \le 10{,}000$, performing all $12{,}272$ coprime ($\gcd(p, 2 d) = 1$) comparisons (`1228, 1228, 1228, 1227, 1227, 1227, 1227, 1227, 1227, 1226` in table order) against exact integer solvability of $p = x^2 + d y^2$, with `0` mismatches. $\square$

---

## 3. Exact Moment Asymptotics, $2^e$-Power-Modulus Transfer, and Orbit Collapse

### 3.1 Negligibility of Ramified Primes and Boundary Exponents

Fix $d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$ with $e := e_d \in \{1, 2, 3\}$ and $q_{\mathrm{odd}} := q_{\mathrm{odd}}(d) \in \{1, 3, 5, 7, 13, 15\}$.
1. **Ramified primes $p \mid 2 d$:** Each fixed prime $p_0 \mid 2 d$ produces at most $O(\log N)$ integers $n \le N$ with $|n - p_0| = 2^\nu$, contributing $O(\log N) = o(N)$ to any count.
2. **Global vs. local counts for one-sided $n = p + 2^\nu$:** For any $n \le N$, the excluded boundary exponents $\nu \in \{1, \dots, e - 1\}$ contribute at most $(e - 1)\pi(N) = O(N / \log N)$ integers $n \le N$, and the large exponents $\nu \in (L_*(N), \log_2 N]$ (at most $O(\log\log N)$ values!) contribute at most $O(N \frac{\log\log N}{\log N}) = o(N)$ integers $n \le N$. Hence $r_+^{(d), \mathrm{glob}}(n) = r_+^{(d)}(n; N)$ for all but $o(N)$ integers $n \le N$, where
   $$
   r_+^{(d)}(n; N) \;:=\; \#\bigl\{(p, \nu) : p \in \mathcal{P}_d,\; p \nmid 2 d,\; e \le \nu \le L_*(N),\; p + 2^\nu = n\bigr\}.
   $$
   Consequently, lower bounds on $\liminf_{N \to \infty} \frac{\#\{n \in (\theta_1 N, \theta_2 N] : r_+^{(d)}(n; N) = 1\}}{(\theta_2 - \theta_1) N}$ and $\liminf_{N \to \infty} \frac{\#\{n \in (\theta_1 N, \theta_2 N] : 1 \le r_+^{(d)}(n; N) \le 2\}}{(\theta_2 - \theta_1) N}$ immediately yield the **true global** bounds $\underline{d}_{1, +}^{(d)}$ and $\underline{d}_{\le 2, +}^{(d)}$ of Theorem 1. (For signed representations, $p = n + 2^\nu$ permits unbounded $\nu > L_*(N)$, so Theorem 2 states $\underline{d}_{1, \pm}^{(d, L_*)}$ and $\underline{d}_{\le 2, \pm}^{(d, L_*)}$ strictly for the local bounded-shift count $r_{\pm}^{(d)}(n; N)$.)

### 3.2 First & Second Moments with Exact $2^e$-Power-Modulus Transfer

Let $\ell_{\mathrm{base}} := 3 \cdot 5 \cdot 7 \cdot 13 \cdot 17 = 23{,}205$ ($t_{\mathrm{base}} := \operatorname{ord}_{\ell_{\mathrm{base}}}(2) = 24$), $\ell_{\mathrm{extra}} := 11 \cdot 31 \cdot 41 \cdot 151 = 2{,}111{,}131$, and $\ell := \ell_{\mathrm{base}} \ell_{\mathrm{extra}} = 48{,}988{,}794{,}855$ ($t := \operatorname{ord}_\ell(2) = 120$, $n_{\mathrm{rep}} := t / t_{\mathrm{base}} = 5$). Notice that for **every** $d$ in Lemma 2.1, $q_{\mathrm{odd}}(d) \mid \ell_{\mathrm{base}} \mid \ell$, and $S_{\mathrm{odd}}(d) = \prod_{p \mid q_{\mathrm{odd}}(d)} S_p$ factors over the primes dividing $q_{\mathrm{odd}}(d)$ (with $0 \notin S_p$).

For each residue class $k \pmod \ell$, define the filtered valid exponent masks
$$
\mathrm{valid}_+^{(d)}(k) \;:=\; \bigl\{r \in \{0, \dots, t - 1\} : \gcd(k - 2^r, \ell) = 1 \text{ and } (k - 2^r) \bmod p \in S_p \;\;\forall p \mid q_{\mathrm{odd}}(d)\bigr\},
$$
$$
\mathrm{valid}_-^{(d)}(k) \;:=\; \bigl\{r \in \{0, \dots, t - 1\} : \gcd(k + 2^r, \ell) = 1 \text{ and } (k + 2^r) \bmod p \in S_p \;\;\forall p \mid q_{\mathrm{odd}}(d)\bigr\}.
$$
Put $m_+^{(d)}(k) := |\mathrm{valid}_+^{(d)}(k)|$, $m_{\pm}^{(d)}(k) := |\mathrm{valid}_+^{(d)}(k)| + |\mathrm{valid}_-^{(d)}(k)|$, and (with the self-contained base-2 dual kernels $A_{\ell, 2}^+(g)$ and $A_{\ell, 2}^-(g)$ of frozen [`signed_romanov_five_bases_proof.md`](signed_romanov_five_bases_proof.md), Section 2)
$$
W_+^{(d)}(k) \;:=\; \sum_{r_1, r_2 \in \mathrm{valid}_+^{(d)}(k)} A_{\ell, 2}^+\bigl(\gcd(t, r_1 - r_2)\bigr),
$$
$$
W_{\pm}^{(d)}(k) \;:=\; \sum_{r_1, r_2 \in \mathrm{valid}_+^{(d)}(k)} A_{\ell, 2}^+\bigl(\gcd(t, r_1 - r_2)\bigr)
+ \sum_{r_1, r_2 \in \mathrm{valid}_-^{(d)}(k)} A_{\ell, 2}^+\bigl(\gcd(t, r_1 - r_2)\bigr)
+ 2 \sum_{\substack{r_1 \in \mathrm{valid}_+^{(d)}(k) \\ r_2 \in \mathrm{valid}_-^{(d)}(k)}} A_{\ell, 2}^-\bigl(\gcd(t, r_1 - r_2)\bigr),
$$
with the convention $\gcd(t, 0) := t$.

**Lemma 3.1 (Moment Bounds & Exact $2^e$-Power-Modulus Transfer).**
*Fix $d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$, $a_2 \in S_2(d)$, $k \pmod \ell$, and $0 \le \theta_1 < \theta_2 \le 1$. Let $\square \in \{+, \pm\}$ denote either the one-sided or the local signed count. Then as $N \to \infty$:*
1. *(First moment):*
   $$
   \sum_{\substack{n \in (\theta_1 N, \theta_2 N] \\ n \equiv a_2 \pmod{2^e},\; n \equiv k \pmod \ell}} r_{\square}^{(d)}(n; N)
   \;=\; \frac{(\theta_2 - \theta_1) N}{2^{e - 1}\, \varphi(\ell)\, t \log 2}\, m_{\square}^{(d)}(k) + o(N).
   \tag{3.1}
   $$
2. *(Second factorial moment):* With the twin-prime constant $C_2 := \prod_{p > 2,\; p \text{ prime}} (1 - (p - 1)^{-2})$, our frozen upstream `grid_scale = 5` Mode R constant $C_1 = \frac{11754061837036680}{1781072417989817}$, and $\varepsilon_{\mathrm{charge}} = 10^{-6}$,
   $$
   \sum_{\substack{n \in (\theta_1 N, \theta_2 N] \\ n \equiv a_2 \pmod{2^e},\; n \equiv k \pmod \ell}} r_{\square}^{(d)}(n; N)\bigl(r_{\square}^{(d)}(n; N) - 1\bigr)
   \;\le\; \frac{(C_1 + \varepsilon_{\mathrm{charge}}) C_2 (\theta_2 - \theta_1) N}{2^{e - 1}\, \varphi(\ell)\, t^2 (\log 2)^2} \left(\prod_{p \mid \ell} \frac{p - 1}{p - 2}\right) W_{\square}^{(d)}(k) + o(N).
   \tag{3.2}
   $$

*Proof.*
Because every exponent satisfies $\nu \ge e \ge 1$ and $a_2 \in S_2(d)$ is odd, $2^\nu \equiv 0 \pmod{2^e}$, so $p = n \mp 2^\nu \equiv n \equiv a_2 \pmod{2^e}$ is automatically odd. Thus by Lemma 2.1, a prime $p = n \mp 2^\nu \nmid \ell$ lies in $\mathcal{P}_d$ iff $(\nu \bmod t) \in \mathrm{valid}_\pm^{(d)}(k)$ (while primes $p \mid \ell$ — including every odd prime dividing $2 d$ — contribute at most $O_\ell(L_*(N)^2) = o(N)$ to both moments, retained in the additive $+ o(N)$ error so both `(3.1)` and `(3.2)` hold even when $m_{\square}^{(d)}(k) = 0$).
- For `(3.1)`: for each valid residue $r \in \mathrm{valid}_\pm^{(d)}(k)$, the primes $p = n \mp 2^\nu$ lie in the single reduced residue class $(a_2 \bmod 2^e,\; k \mp 2^r \bmod \ell)$ modulo $2^e \ell$. Since $\varphi(2^e \ell) = 2^{e - 1} \varphi(\ell)$ and $2^\nu \le N / (\log N)^3 = o(N)$, the Prime Number Theorem in arithmetic progressions mod $2^e \ell$ summed over $(1 + o(1)) L_*(N) / t$ exponents yields `(3.1)`.
- For `(3.2)`: every ordered pair of distinct representations with $(\nu_1, \nu_2) \in [e, L_*(N)]^2$ and signs $\varepsilon_1, \varepsilon_2 \in \{-1, +1\}$ (with $\varepsilon_1 = \varepsilon_2 = +1$ in the one-sided case) produces a prime pair $(p_1, p_2)$ with $p_1$ in a single reduced residue class modulo $2^e \ell$ and even shift $h = p_2 - p_1 = \varepsilon_1 2^{\nu_1} - \varepsilon_2 2^{\nu_2}$ satisfying $2^e \mid h$ (ensuring compatibility modulo $2^e$, while coprimality of $p_2 = p_1 + h$ to every odd prime dividing $\ell$ follows from the second exponent lying in $\mathrm{valid}_{\pm}^{(d)}(k)$). Applying the AP and macroscopic-subinterval upper bound of Theorem 2 of frozen [`master_linear_goldbach_and_uniform_upper_bounds_proof.md`](master_linear_goldbach_and_uniform_upper_bounds_proof.md) at $a = 1$, modulus $q = 2^e \ell$, and tolerance $\varepsilon = \varepsilon_{\mathrm{charge}} / 2$ together with the `grid_scale = 5` Mode R constant $C_1 = 11754061837036680/1781072417989817$ of Theorem 1 of frozen [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) yields the prefactor $1 / \varphi(2^e \ell) = 1 / (2^{e - 1} \varphi(\ell))$ and the odd-prime singular-series factor $\prod_{p \mid h \cdot 2^e \ell,\, p > 2} \frac{p - 1}{p - 2} = \prod_{p \mid h \ell,\, p > 2} \frac{p - 1}{p - 2}$ (independent of $2^e$). Summing over $(\nu_1, \nu_2)$ identically to Lemma 3.1(2) of frozen [`signed_romanov_five_bases_proof.md`](signed_romanov_five_bases_proof.md) proves `(3.2)`. $\square$

### 3.3 Exact Orbit Collapse, Local Covering-Obstruction Mechanics, and Proof of Theorems 1 & 2

1. **Exact $D_{24}$ (one-sided) and $(D_{24} \times \mathbb{Z}_2)$ (signed) orbit collapse:**
   Since $\gcd(\ell_{\mathrm{base}}, \ell_{\mathrm{extra}}) = 1$ and $q_{\mathrm{odd}}(d) \mid \ell_{\mathrm{base}}$, CRT splits every $k \pmod \ell$ independently into $(k_{\mathrm{base}} \bmod \ell_{\mathrm{base}}, k_{\mathrm{extra}} \bmod \ell_{\mathrm{extra}})$, where the Euler congruence filter $(k \mp 2^r) \bmod p \in S_p$ acts purely on $k_{\mathrm{base}}$, while the extra primes $p \in \{11, 31, 41, 151\}$ retain their full $(D_{120} \times \mathbb{Z}_2)$-invariant kill-mask multisets (verified directly at runtime in `build_shared_base2_tables`). Because both $A_{\ell, 2}^+(\gcd(t, r_1 - r_2))$ and $A_{\ell, 2}^-(\gcd(t, r_1 - r_2))$ are invariant under rotation, sign-swap, and reflection $r \mapsto -r \pmod{120}$, the summed Pintz lower bound over all $k_{\mathrm{extra}} \bmod \ell_{\mathrm{extra}}$ is **strictly invariant** under the entire $D_{24}$ (one-sided) and $(D_{24} \times \mathbb{Z}_2)$ (signed) action on the base masks `(mp, mm)` — even when the base mask multiset itself is chiral (as occurs for $q_{\mathrm{odd}} = 13$, where $2$ is a quadratic non-residue mod $13$).
2. **Local covering-obstruction mechanics behind the signed bound gains:**
   Passing from one-sided $n = p + 2^\nu$ to signed $|n - p| = 2^\nu$ produces certified lower-bound gains of $+20.3\%$ to $+51.7\%$ for $d \in \{5, 7, 10, 13, 15\}$ because signed shifts overcome small-modulus covering obstructions on $\ell_{\mathrm{base}} = 23{,}205$ (verified explicitly via `require` on `nz_plus` and `nz_signed` in Step 2):
   - For $d \in \{5, 10\}$ ($p \equiv 1, 4 \pmod 5$): if $n \equiv 10, 11, 14 \pmod{15}$, every $\nu \ge 1$ making $n - 2^\nu \in \{1, 4\} \pmod 5$ forces $3 \mid (n - 2^\nu)$, leaving only $18{,}564 / 23{,}205 = 4/5$ surviving one-sided classes mod $\ell_{\mathrm{base}}$; signed shifts survive on all $23{,}205 / 23{,}205$ classes mod $\ell_{\mathrm{base}}$ (`+33.4%` certified bound gain).
   - For $d = 7$ ($p \equiv 1, 2, 4 \pmod 7$): among odd classes modulo $14$, one-sided shifts exclude exactly the multiples of $7$ ($6/14 = 3/7$ of all residues mod $14$ survive, and $390/455 = 6/7$ of all residues mod $455 = 5 \cdot 7 \cdot 13$ survive), while coupled obstructions involving $3, 5, 7, 13, 17$ leave $19{,}686 / 23{,}205$ surviving one-sided classes mod $\ell_{\mathrm{base}}$; signed shifts survive on all $23{,}205 / 23{,}205$ classes mod $\ell_{\mathrm{base}}$ (and all odd classes modulo $14$, giving $\rho_{\mathrm{adm}}^{\pm}(7) = 1/2$ and a `+31.0%` certified bound gain, while Erdős-type covering systems over larger primes still obstruct positive-density progressions globally).
   - For $d = 15$ ($p \equiv 1, 4 \pmod{15}$): because $\operatorname{ord}_{15}(2) = 4$ couples $\nu \bmod 2$ and $\nu \bmod 4$, one-sided shifts hit only $7/15$ of all residues mod $15$ (hence $7/30$ of all residues mod $30$ once oddness is imposed, $\rho_{\mathrm{adm}}^+(15) = 7/30$, and $10{,}829 / 23{,}205$ mod $\ell_{\mathrm{base}}$), whereas signed shifts hit all $10/15 = 2/3$ of all residues mod $15$ with $n \equiv 0, 2 \pmod 3$ (hence $10/30 = 1/3$ of all residues mod $30$ once oddness is imposed, $\rho_{\mathrm{adm}}^{\pm}(15) = 1/3$, and $15{,}470 / 23{,}205$ mod $\ell_{\mathrm{base}}$, `+51.7%` certified bound gain).
3. **Completion of Proofs of Theorems 1 & 2:**
   Applying Pintz's discrete inequalities [Pin06] $\mathbf{1}_{r \ge 1} \ge \frac{2 m r - r(r - 1)}{m(m + 1)}$ ($m \in \mathbb{Z}_{\ge 1}$), $\mathbf{1}_{r = 1} \ge r - r(r - 1)$, and $\mathbf{1}_{1 \le r \le 2} \ge \frac{2 r - r(r - 1)}{2}$ to Lemma 3.1 on each class $(a_2 \bmod 2^e, k \bmod \ell)$, dividing by $(\theta_2 - \theta_1) N$, and summing over all $k \pmod \ell$ and all $|S_2(d)|$ classes $a_2 \in S_2(d)$ multiplies the odd-modulus density by the exact factor $|S_2(d)| / 2^{e - 1}$ — independent of $[\theta_1, \theta_2]$. Executing [`certify_euler_qf_romanov_exact_Q.py`](certify_euler_qf_romanov_exact_Q.py) under `python -B -W error -O` (SHA-256 `59FBF8B553540E1947F3DC6B9947E5F7B7B34DCF1A2B31AEE21BA57F3F7422E8`, AST `0` float literals / `0` `float` names / `0` `assert` / `0` `/`, exit code `0`, wall time $\approx 145\text{s}$) passes Step 0 ($12{,}272$ coprime prime comparisons across all $10$ Euler laws), Step 1 (self-contained base-2 dual kernel at $P_1 = 20{,}000{,}000$ + all $86$ small-$q$ checks), Step 2 (all $6$ odd-modulus families, exact $\ell_{\mathrm{base}}$ survival counts, Tier-A selected-orbit & reflection checks, and Tier-B $44$-residue literal CRT checks per family on $\ell_{\mathrm{test}} = 11 \ell_{\mathrm{base}}$), and Step 3 (all locked absolute density bounds, exact local admissibility fractions, and relative percentage floors in Theorems 1 and 2). $\blacksquare$

---

## Primary Literature & Frozen Upstream References

- **[Cox13]** D. A. Cox, *Primes of the Form $x^2 + n y^2$: Fermat, Class Field Theory, and Complex Multiplication*, 2nd ed., Wiley (2013), Ch. 1–3.
- **[Pin06]** J. Pintz, *A note on Romanov's constant*, Acta Math. Hungar. **112** (2006), 1–14.
- **[Rom34]** N. P. Romanov, *Über einige Sätze der additiven Zahlentheorie*, Math. Ann. **109** (1934), 668–678.
- **Frozen upstream packages:** [`master_linear_goldbach_and_uniform_upper_bounds_proof.md`](master_linear_goldbach_and_uniform_upper_bounds_proof.md) (Package #18), [`uniform_lt330_and_romanov_v2_proof.md`](uniform_lt330_and_romanov_v2_proof.md) (Package #20), [`generalized_romanov_bases_3_5_6_10_proof.md`](generalized_romanov_bases_3_5_6_10_proof.md) (Package #21), [`signed_romanov_five_bases_proof.md`](signed_romanov_five_bases_proof.md) (Package #26).
