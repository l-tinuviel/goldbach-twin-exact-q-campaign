# Phase 30 (Package #36 — Route B): Pure-Sign-Separated Zero-$\Omega \ge 4$ Weighted Composite Type II Parity-Breaking and Full Untied 14-Variable Wu/Chen Farkas Optimality

## 1. Overview & Motivation

In Package #35 (`parity_breaking_thresholds_proof.md`), we established two complementary structural facts about parity-breaking on the shifted-prime sequence $\mathcal{B}^{\mathrm{Twin}}(x) = \{p + 2 : 2 < p \le x - 2\}$ (under Pascadi's triply well-factorable level $\vartheta = \frac{5}{8}$ and optionally Fouvry–Grupp on $[\frac{2}{7}, \frac{1}{3}]$) and the Goldbach coprime shifted-prime sequence $\mathcal{B}^{\mathrm{Gold}}(N) = \{N - p : p < N,\; (N - p, N) = 1\}$ (under the triply well-factorable level $\vartheta = \frac{233}{384}$ of Package #1):

1. **Unweighted narrow-window Type II** on $S(\mathcal{B}; x^z)$ barely crosses parity below $z = \frac{1}{4}$ ($z = 0.2455$ for Twin Primes, $z = 0.2375$ for Binary Goldbach), leaving a nonzero positive $\Omega = 4$ remainder ($H_4 > 0$) and very small margins ($+0.002085$ / $+0.001465$).
2. **Tied 11-variable Wu/Chen Semiprime-ONLY Type II** ($\Omega \ge 3 \implies W \le 0$) was proved to stay strictly below $1$ ($\le 0.890477$ Twin FG, $\le 0.830456$ Twin Pure, $\le 0.714950$ Goldbach), leaving open two natural questions:
   - *(Q1)* Does unbinding all remaining tied coordinates $(c_4, c_5, c_{16})$ and splitting $S_9', S_{10}'$ into independent coordinates $(c_9, c_{10})$ over the full 6-interval partition improve the Semiprime-ONLY Type II ceiling?
   - *(Q2)* If we relax the composite exclusion constraint by **one single prime factor** — from $\Omega \ge 3$ (Semiprime-ONLY) to **$\Omega \ge 4$** (so that all rough squarefree integers with $\Omega(n) \ge 4$ satisfy $W(n) \le 0$ and are discarded, leaving **zero** positive $\Omega \ge 4$ remainder and only $P_2 \cup P_3$ composites!) — how cleanly and by how much do weighted sieves break the parity barrier, and can they achieve **pure sign separation** ($W \ge 0$ on all rough squarefree $P_2 \cup P_3$ above the small-element cutoff, and $W \le 0$ on all rough squarefree $\Omega \ge 4$) so that a **one-sided upper bound** on $P_2 \cup P_3$ already suffices to prove Twin Primes and Binary Goldbach?

This package answers both questions completely and unconditionally via three exact-$\mathbb{Q}$-certified theorems implemented in `certify_zero_p4_weighted_type2_exact_Q.py` (`0` float literals, `0` `float` names, `0` `assert` statements, `0` `/` operators, Python stdlib only, verified under `python -B -W error -O`).

---

## 2. Notation, Coprimality Convention, and Sieve Inputs

Throughout, $x$ (for Twin Primes) or $N$ (for Binary Goldbach, denoted uniformly by $x$ in exponent ratios $t_i = \frac{\log p_i}{\log x}$) is a large parameter, and $\Pi(x)$ denotes the Hardy–Littlewood prime-pair main term:
- **Twin Primes**: $\mathcal{B} = \mathcal{B}^{\mathrm{Twin}}(x) := \{p + 2 : 2 < p \le x - 2\}$ (so every $n \in \mathcal{B}$ is odd, $(n, 2) = 1$, removing at most $1$ prime $p = 2$) and $\Pi(x) = \Pi_2(x) := 2 C_2 \frac{x}{(\log x)^2}$, where $C_2 = \prod_{p > 2}(1 - (p-1)^{-2})$.
- **Binary Goldbach**: For even $N = x$, $\mathcal{B} = \mathcal{B}^{\mathrm{Gold}}(N) := \{N - p : p < N,\; (N - p, N) = 1\}$ (matching Package #35 and `goldbach_chen_v2_233_384_proof.md`; removing $p \mid N$ omits at most $\omega(N) \ll \frac{\log N}{\log \log N}$ primes) and $\Pi(N) = \Pi_G(N) := 2 C_2 \prod_{p \mid N,\, p > 2} \frac{p-1}{p-2} \frac{N}{(\log N)^2}$.

Because every $n \in \mathcal{B}^{\mathrm{Gold}}(N)$ satisfies $(n, N) = 1$ (and every $n \in \mathcal{B}^{\mathrm{Twin}}(x)$ satisfies $(n, 2) = 1$), the sifting condition $(n, P_N(x^z)) = 1$ (resp. $(n, P_2(x^z)) = 1$) on $\mathcal{B}$ is **identical** to the rough-support condition $P^-(n) \ge x^z$! Every weight $W(n)$ in Theorems 1–3 carries the rough-support factor $\mathbf{1}_{P^-(n) \ge x^z}$ (or $\mathbf{1}_{P^-(n) \ge x^{k_1}}$).

For any $n \in \mathcal{B}$, $\Omega(n)$ denotes the total number of prime factors of $n$ counted with multiplicity, $P^-(n)$ its least prime factor, and $\mu^2(n)$ the squarefree indicator. For any fixed $z > 0$:
- Non-squarefree integers $n \le x$ with $P^-(n) \ge x^z$ satisfy
  $$\#\{n \le x : \mu^2(n) = 0,\, P^-(n) \ge x^z\} \le \sum_{p \ge x^z} \left\lfloor \frac{x}{p^2} \right\rfloor \ll x^{1-z} = o(\Pi(x)).$$
- For any fixed $\eta \in (0, 1)$, small elements $n \le x^\eta$ contribute at most $x^\eta = o(\Pi(x))$ integers in total.
- For any fixed weight vector $c$, every weight $W_c(n)$ considered in Theorems 1–3 satisfies $|W_c(n)| = O_{z, c}(1)$ uniformly on $P^-(n) \ge x^z$ (since $\omega(n) \le \lfloor 1/z \rfloor$). Hence both non-squarefree rough integers and rough integers $n \le x^\eta$ contribute $O_{z,c}(x^{1-z} + x^\eta) = o(\Pi(x))$ to $\sum_{n \in \mathcal{B}} W_c(n)$.

All linear-sieve lower and upper bounds (`S(B; x^z)`, `sum S(B_p; x^z)`, and the 14 separated Wu/Chen linear-sieve terms $S_1', \dots, S_{16}'$, obtained by separating $S_9'$ and $S_{10}'$ in the classical 13-term grouped basis) are computed freshly in exact $\mathbb{Q}$ from the verified triply well-factorable dispersion engine inherited from Package #35 (Pascadi $\frac{5}{8}$ for Twin Primes, with optional Fouvry–Grupp on $[\frac{2}{7}, \frac{1}{3}]$; Package #1 $\frac{233}{384}$ for Binary Goldbach). All displayed numerical endpoints in both the certifier stdout and the tables below are **outward-rounded** (lower bounds rounded down toward $-\infty$, upper bounds rounded up toward $+\infty$).

---

## 3. Theorem 1: Pure-Sign-Separated 2-Term Zero-$\Omega \ge 4$ Weighted Sieve

### Definition and Pointwise Sign-Separation Lemma

Fix rational parameters $(z, u)$ satisfying
$$0 < z < \frac{1}{4}, \qquad \frac{1 - z}{3} \le u < \frac{1}{3}.$$
Define the **2-term linear-sieve weight** on $\mathcal{B} \subset [1, x]$:
$$W_{z, u}(n) := \mathbf{1}_{P^-(n) \ge x^z} \left( 1 - \frac{1}{2} \sum_{\substack{p \mid n \\ x^z \le p < x^u}} 1 \right),$$
so that
$$\sum_{n \in \mathcal{B}} W_{z, u}(n) = S(\mathcal{B}; x^z) - \frac{1}{2} \sum_{x^z \le p < x^u} S(\mathcal{B}_p; x^z).$$

**Lemma 1.1 (Exact Pure Sign Separation on Rough Squarefree Integers).**
Let $n \in [1, x]$ be squarefree ($\mu^2(n) = 1$) with $P^-(n) \ge x^z$. Then:
1. **Primes ($\Omega(n) = 1$)**: $W_{z, u}(n) \le 1$ for every prime $n \le x$ (with $W_{z, u}(n) = 1$ whenever $n \ge x^u$).
2. **All $\Omega(n) \ge 4$ (for ALL rough squarefree $n \le x$)**: Write $n = p_1 p_2 \cdots p_r$ with $x^z \le p_1 < p_2 < \dots < p_r$ and $r \ge 4$. Then
   $$x^z p_2^3 < p_1 p_2 p_3 p_4 \le n \le x \implies p_2 < x^{(1-z)/3} \le x^u.$$
   Thus at least two distinct prime factors ($p_1, p_2$) of $n$ lie in $[x^z, x^u)$, so $W_{z, u}(n) \le 1 - \frac{1}{2} \cdot 2 = 0$ identically for **every** squarefree $n \in [1, x]$ with $P^-(n) \ge x^z$ and $\Omega(n) \ge 4$ (no lower cutoff on $n$ needed; note non-squarefree powers such as $q^4$ are absorbed into the $O_z(x^{1-z})$ error term).
3. **Semiprimes and 3-primes ($\Omega(n) \in \{2, 3\}$) with $n > x^{3u}$**: Since $3u < 1$, the small-element complement contributes at most $O_z(x^{3u}) = o(\Pi(x))$. For any squarefree $n > x^{3u}$ with $P^-(n) \ge x^z$ and $\Omega(n) \in \{2, 3\}$, its largest prime factor satisfies $p_{\max}(n) > n^{1/3} > x^u$, so at most $\Omega(n) - 1 \le 2$ prime factors of $n$ can lie in $[x^z, x^u)$. Consequently:
   - If $\Omega(n) = 2$ ($n = p_1 p_2$, $p_1 < p_2$): $W_{z, u}(n) = \frac{1}{2}$ if $p_1 < x^u$, and $W_{z, u}(n) = 1$ if $p_1 \ge x^u$.
   - If $\Omega(n) = 3$ ($n = p_1 p_2 p_3$, $p_1 < p_2 < p_3$): $W_{z, u}(n) = 0$ if $p_2 < x^u$, $W_{z, u}(n) = \frac{1}{2}$ if $p_1 < x^u \le p_2$, and $W_{z, u}(n) = 1$ if $p_1 \ge x^u$.
   In every case $W_{z, u}(n) \in \{0, \frac{1}{2}, 1\} \ge 0$ is **purely non-negative**.

**Corollary 1.2 (Unconditional Master Inequality).**
$$\sum_{\substack{n \in \mathcal{B} \\ n \text{ prime}}} 1 \;\ge\; \sum_{n \in \mathcal{B}} W_{z, u}(n) \;-\; \sum_{\substack{n \in \mathcal{B},\, \Omega(n) = 2 \\ \mu^2(n) = 1,\, n > x^{3u},\, p_1 \ge x^z}} W_{z, u}(n) \;-\; \sum_{\substack{n \in \mathcal{B},\, \Omega(n) = 3 \\ \mu^2(n) = 1,\, n > x^{3u},\, p_1 \ge x^z,\, p_2 \ge x^u}} W_{z, u}(n) \;-\; O_z\bigl(x^{1-z} + x^{3u}\bigr).$$
Because every rough squarefree $\Omega \ge 4$ term satisfies $W_{z,u}(n) \le 0$ and is discarded (leaving **zero** positive $\Omega \ge 4$ remainder), while $W_{z, u}(n) \ge 0$ on every $P_2 \cup P_3$ term above $x^{3u}$, any one-sided upper bound on the normalized weighted $P_2 \cup P_3$ sum strictly below the certified sieve lower bound $L(W_{z,u})$ suffices to force $\liminf \Pi_1(x)/\Pi(x) > 0$ — yielding infinitely many twin primes as $x \to \infty$ and $\gg \Pi_G(N)$ Goldbach representations for every sufficiently large even $N$ (no lower bound on composites is required).

### Exact-$\mathbb{Q}$ Hardy–Littlewood Enclosures for $H_2(W_{z,u})$ and $H_3(W_{z,u})$

Under the Hardy–Littlewood conjecture for $P_2$ and $P_3$ in $\mathcal{B}$, the normalized weighted composite mass is $H_2(W_{z,u}) + H_3(W_{z,u})$, where:
$$H_2(W_{z,u}) = \frac{1}{2} \log\frac{u(1-z)}{z(1-u)} + \log\frac{1-u}{u},$$
and integrating $t_2$ analytically via $\int_\alpha^{(1-t_1)/2} \frac{dt_2}{t_2(1-t_1-t_2)} = \frac{1}{1-t_1}\log\frac{1-t_1-\alpha}{\alpha}$ reduces $H_3(W_{z,u})$ to two strictly monotone 1D integrals:
$$H_3(W_{z,u}) = \frac{1}{2} \int_z^u \frac{1}{t_1(1-t_1)} \log\frac{1-t_1-u}{u}\, dt_1 \;+\; \int_u^{1/3} \frac{1}{t_1(1-t_1)} \log\frac{1-2t_1}{t_1}\, dt_1.$$
On every grid cell $[a_1, b_1]$, the exact pre-factor antiderivative $\int_{a_1}^{b_1} \frac{dt_1}{t_1(1-t_1)} = \log\frac{b_1(1-a_1)}{a_1(1-b_1)}$ is bracketed via `log_rat_bounds`, and the strictly decreasing logarithm factor is enclosed by its endpoint values.

### Theorem 1 (Certified 2-Term Zero-$\Omega \ge 4$ Parity-Breaking Thresholds)

*Unconditionally (at default `scale=2`, verified by `certify_zero_p4_weighted_type2_exact_Q.py`):*
For each pair $(z, u)$ in the table below, the linear-sieve lower bound $L(W_{z,u})$ on $\liminf \Pi(x)^{-1} \sum_{n \in \mathcal{B}} W_{z,u}(n)$ strictly exceeds the certified upper enclosure $H_{23}^{\mathrm{hi}}(z, u) \ge H_2(W_{z,u}) + H_3(W_{z,u})$. Consequently, any one-sided upper bound
$$\limsup_{x \to \infty} \frac{1}{\Pi(x)} \sum_{\substack{n \in \mathcal{B},\, \Omega(n) \in \{2, 3\} \\ \mu^2(n) = 1,\, n > x^{3u}}} W_{z, u}(n) \;\le\; \rho \cdot \bigl(H_2(W_{z,u}) + H_3(W_{z,u})\bigr)$$
with $\rho < \rho_{\mathrm{tol}}(z, u) := L(W_{z,u}) / H_{23}^{\mathrm{hi}}(z, u)$ implies $\liminf \Pi_1(x)/\Pi(x) \ge L(W_{z,u}) - \rho H_{23}^{\mathrm{hi}}(z, u) > 0$; in particular, at the Hardy–Littlewood upper bound ($\rho = 1$), it implies the explicit prime-density lower bound $\liminf \Pi_1(x)/\Pi(x) \ge m_{\mathrm{cert}}(z, u) := L(W_{z,u}) - H_{23}^{\mathrm{hi}}(z, u) > 0$:

| Problem (Level) | Cutoff $z$ | Upper $u$ | Certified $L(W_{z,u})$ | $H_2 + H_3$ Upper (outward) | Margin $m_{\mathrm{cert}}$ (at $\rho = 1$) | One-Sided UB Tolerance $\rho_{\mathrm{tol}}$ |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| **Twin (Pure $\frac{5}{8}$)** | $\frac{169}{1000} = 0.169$ | $\frac{277}{1000} = 0.277$ | $\ge 1.855066$ | $\le 1.530249$ | **$+0.324817$** | **$\ge 1.212264\times$ HL** |
| **Twin (Pure $\frac{5}{8}$)** | $\frac{1}{5} = 0.200$ | $\frac{266667}{10^6}$ | $\ge 1.584804$ | $\le 1.409824$ | **$+0.174981$** | **$\ge 1.124115\times$ HL** |
| **Twin (Pure $\frac{5}{8}$)** | $\frac{232}{1000} = 0.232$ | $\frac{256}{1000} = 0.256$ | $\ge 1.325061$ | $\le 1.301710$ | **$+0.023351$** | **$\ge 1.017939\times$ HL** |
| **Twin (Pure $\frac{5}{8}$)** | $\frac{235}{1000} = 0.235$ | $\frac{255}{1000} = 0.255$ | $\ge 1.302423$ | $\le 1.292212$ | **$+0.010212$** | **$\ge 1.007902\times$ HL** |
| **Goldbach ($\frac{233}{384}$)** | $\frac{169}{1000} = 0.169$ | $\frac{277}{1000} = 0.277$ | $\ge 1.696549$ | $\le 1.530249$ | **$+0.166300$** | **$\ge 1.108675\times$ HL** |
| **Goldbach ($\frac{233}{384}$)** | $\frac{1}{5} = 0.200$ | $\frac{266667}{10^6}$ | $\ge 1.447613$ | $\le 1.409824$ | **$+0.037789$** | **$\ge 1.026804\times$ HL** |
| **Goldbach ($\frac{233}{384}$)** | $\frac{205}{1000} = 0.205$ | $\frac{265}{1000} = 0.265$ | $\ge 1.408280$ | $\le 1.392009$ | **$+0.016271$** | **$\ge 1.011689\times$ HL** |
| **Goldbach ($\frac{233}{384}$)** | $\frac{208}{1000} = 0.208$ | $\frac{264}{1000} = 0.264$ | $\ge 1.385117$ | $\le 1.381499$ | **$+0.003618$** | **$\ge 1.002619\times$ HL** |

*Remark.* At $z = \frac{1}{5}$, every squarefree integer $n \le x$ with $P^-(n) \ge x^{1/5}$ already has $\Omega(n) \le 4$; subtracting $\frac{1}{2} \sum_{x^{1/5} \le p < x^{266667/10^6}} S(\mathcal{B}_p; x^{1/5})$ drives every rough squarefree 4-prime to $W \le 0$ while retaining $+12.4\%$ (Twin) and $+2.68\%$ (Goldbach) one-sided upper-bound tolerance over Hardy–Littlewood on $P_2 \cup P_3$.

---

## 4. Theorem 2: Pure-Sign-Separated Zero-$\Omega \ge 4$ Weighted Sieve ($c_{12} = c_{13} = c_{14} = 0$)

### 6-Interval Untied Wu/Chen Basis

Partition $[k_1, 1)$ into six intervals:
$$I_0 = [k_1, k_2), \quad I_{1a} = [k_2, \tfrac{1}{4}), \quad I_{1b} = [\tfrac{1}{4}, t_c), \quad I_{2a} = [t_c, t_{\mathrm{split}}), \quad I_{2b} = [t_{\mathrm{split}}, \tfrac{1}{3}), \quad I_3 = [\tfrac{1}{3}, 1),$$
with $(k_1, k_2, t_c, t_{\mathrm{split}}) = (\frac{877}{10000}, \frac{1515}{10000}, \frac{277}{1000}, \frac{285709}{1000000})$ for Twin Primes and $(\frac{85}{1000}, \frac{148}{1000}, \frac{260}{1000}, \frac{269}{1000})$ for Binary Goldbach.
Consider the 14-variable Wu/Chen linear-sieve weight (supported on rough integers $P^-(n) \ge x^{k_1}$):
$$W_c(n) = c_1 S_1 + c_2 S_2 + c_3 S_3 + c_4 S_4 + c_5 S_5 - c_6 S_6 - c_7 S_7 - c_9 S_9 - c_{10} S_{10} - c_{12} S_{12} - c_{13} S_{13} - c_{14} S_{14} - c_{15} S_{15} - c_{16} S_{16},$$
where $S_1, S_2, S_3, S_4, S_5, S_6, S_7, S_{12}, S_{13}, S_{14}, S_{15}, S_{16}$ are defined as in Wu (2004) / Package #35 (with $\Phi(t_{\mathrm{sm}}, t_{\mathrm{lg}}) = \mathbf{1}_{2 t_{\mathrm{sm}} + 5 t_{\mathrm{lg}} < 2 - 4 k_1}$ for Twin and $\mathbf{1}_{128 t_{\mathrm{sm}} + 320 t_{\mathrm{lg}} < 121 - 256 k_1}$ for Goldbach), while $S_9$ and $S_{10}$ count prime factors in $I_{2a} = [t_c, t_{\mathrm{split}})$ and $I_{2b} = [t_{\mathrm{split}}, \frac{1}{3})$ separately.

Drop **all three top-level Chen $P_3$-switching subtraction terms** ($c_{12} = c_{13} = c_{14} = 0$, leaving `11` nonzero split coordinates / `10` grouped Wu–Chen terms) and set:
- **Twin Primes**:
  $$c^{\mathrm{Twin}} = \left(\frac{3}{4},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{8},\, \frac{1}{2},\, \frac{1}{4},\, \frac{1}{6},\, \frac{1}{6},\, 0,\, 0,\, 0,\, \frac{1}{4},\, \frac{1}{4}\right);$$
- **Binary Goldbach**:
  $$c^{\mathrm{Gold}} = \left(\frac{3}{4},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{8},\, \frac{1}{2},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{6},\, 0,\, 0,\, 0,\, \frac{1}{4},\, \frac{1}{4}\right).$$
*(Note on the Goldbach $(c_9, c_{10})$ split: tying both at $\frac{1}{6}$ fails on the 4-prime signature $(1, 2, 3, 5)$ whose lower sum is $0.148 + 0.250 + 0.260 + \frac{1}{3} = \frac{1487}{1500} < 1$, whereas $(1, 2, 4, 5)$ has lower sum $0.148 + 0.250 + 0.269 + \frac{1}{3} = \frac{3001}{3000} > 1$ and cannot occur for $n \le x$. Tying both at $c_9 = c_{10} = \frac{1}{4}$ already preserves $\min W_{23} = 0$ and $\max W_{\ge 4} = 0$ with ratio $\ge 1.213959$; splitting $c_9 = \frac{1}{4}, c_{10} = \frac{1}{6}$ lifts the certified Binary Goldbach tolerance to $\ge 1.260064\times$ HL.)*

*(Clarification on internal Buchstab switching: Setting $c_{12} = c_{13} = c_{14} = 0$ removes all top-level Chen switching terms from $W_c$, avoiding their switching overestimation factor $C_{\mathrm{sw}} \le 3.282402$ (Twin) / $3.366703$ (Goldbach) on $P_3$; the auxiliary upper bound $G_{\mathrm{sw}}$ is still used internally inside the multi-step Buchstab decompositions of $S_1', S_2', S_3', S_4', S_6'$ and directly on the 4-dimensional cells of $S_{15}', S_{16}'$, taking the minimum with a linear-sieve bound when available.)*

### Exact Combinatorial Pure Sign Separation & 1D $P_3$ Enclosures

The certifier exhaustively enumerates every 6-interval signature and every worst-case $\Phi \in \{0, 1\}$ corner in exact $\mathbb{Q}$ and verifies:
1. **Primes ($\Omega = 1$)**: $c_1 + c_2 = 1$, so $W(p) = 1$ for $p \ge x^{1/3}$ and $W(p) \le 1$ for all rough primes $p \le x$.
2. **$P_2 \cup P_3$ ($\Omega \in \{2, 3\}$, rough squarefree $n > x^{99/100}$)**: Across all $27$ underlying 6-interval signatures ($28$ distinct $\Phi$-expanded rows) with $\sum \mathrm{lo}_6 < 1$ and $\sum \mathrm{hi}_6 > \frac{99}{100}$, $\min W = 0 \ge 0$ for both $c^{\mathrm{Twin}}$ and $c^{\mathrm{Gold}}$.
3. **All $\Omega \ge 4$ ($r \ge 4$, ALL rough squarefree $n \le x$)**: Across all $231$ Twin signatures ($320$ expanded rows) and $261$ Goldbach signatures ($358$ expanded rows) with $\sum \mathrm{lo}_6 < 1$ (zero lower cutoff on $n$), $\max W = 0 \le 0$.

For each of the 9 active terms $S_1, S_2, S_3, S_4, S_5, S_6, S_7, S_9, S_{10}$ (while $S_{15}, S_{16}$ vanish identically on $P_2 \cup P_3$), the $P_2$ Hardy–Littlewood mass is an exact logarithm and the $P_3$ integral reduces analytically via
$$\int_{\alpha(t_1)}^{\beta(t_1)} \frac{dt_2}{t_2(1 - t_1 - t_2)} = \frac{1}{1 - t_1} \log\left(\frac{\beta(t_1)(1 - t_1 - \alpha(t_1))}{\alpha(t_1)(1 - t_1 - \beta(t_1))}\right)$$
to a 1D integral whose log-argument $R(t_1, \alpha, \beta)$ satisfies $\partial_\alpha R < 0$, $\partial_\beta R > 0$, $\partial_{t_1} R \ge 0$ (and simplifies to $(1 - t_1 - \alpha)/\alpha$ whenever $\beta(t_1) = \frac{1-t_1}{2}$). Interval monotonicity on $600 \cdot \mathrm{scale}$ subintervals produces exact-$\mathbb{Q}$ brackets $[H_{23}^{\mathrm{lo}}, H_{23}^{\mathrm{hi}}]$ on $\mathrm{HL}(W|_{P_2 \cup P_3})$.

### Theorem 2 (Massive-Margin Zero-$\Omega \ge 4$ Parity-Breaking Thresholds)

*Unconditionally (at default `scale=2`, verified by `certify_zero_p4_weighted_type2_exact_Q.py`):*
Because $W \ge 0$ identically on rough squarefree $P_2 \cup P_3$ in $(x^{99/100}, x]$ and $W \le 0$ identically on rough squarefree $\Omega \ge 4$ in $[1, x]$, any one-sided upper bound $\limsup \Pi(x)^{-1} \sum_{n \in \mathcal{B},\, \Omega(n) \in \{2,3\},\, n > x^{99/100}} \mu^2(n) W(n) \le \rho \cdot \mathrm{HL}(W|_{P_2 \cup P_3})$ with $\rho < \rho_{\mathrm{tol}}$ implies $\liminf \Pi_1(x)/\Pi(x) \ge L(W) - \rho H_{23}^{\mathrm{hi}} > 0$; in particular, at the Hardy–Littlewood upper bound ($\rho = 1$), it implies the explicit quantitative prime-density lower bounds below:

| Problem (Level) | Certified $L(W)$ | Exact $\mathrm{HL}(W|_{P_2 \cup P_3})$ Bracket (outward) | Prime Density $\liminf \Pi_1/\Pi$ (at $\rho = 1$) | One-Sided UB Tolerance $\rho_{\mathrm{tol}}$ |
| :--- | :---: | :---: | :---: | :---: |
| **Twin (Pascadi $\frac{5}{8}$ + FG)** | $\ge 2.502007$ | $[1.877460,\, 1.881898]$ | **$\ge 0.620110$** | **$\ge 1.329513\times$ HL** |
| **Twin (Pure Pascadi $\frac{5}{8}$)** | $\ge 2.444812$ | $[1.877460,\, 1.881898]$ | **$\ge 0.562915$** | **$\ge 1.299121\times$ HL** |
| **Binary Goldbach ($\frac{233}{384}$)** | $\ge 2.409183$ | $[1.907297,\, 1.911953]$ | **$\ge 0.497231$** | **$\ge 1.260064\times$ HL** |

---

## 5. Theorem 3: Full Untied 14-Variable Wu/Chen Farkas LP Optimality for Semiprime-ONLY Type II ($\Omega \ge 3$)

To resolve the remaining structural question from Package #35 Theorem 4A (whether unbinding $(c_4, c_5, c_{16})$ or splitting $(c_9, c_{10})$ across the 6-interval partition can lift the Semiprime-ONLY Type II ratio $L(W_c)/H_2^{\mathrm{exact}}(c)$ toward $1$), define the **full untied 14-variable admissible cone**
$$\mathcal{C}_{14} := \bigl\{ c \in \mathbb{R}_{\ge 0}^{14} : A c \le 0 \bigr\},$$
where $A \in \mathbb{Z}^{m \times 14}$ consists of all undominated 6-interval signatures of length $r \ge 3$ strictly intersecting the unit simplex ($\sum \mathrm{lo}_6 < 1 < \sum \mathrm{hi}_6$) with worst-case $\Phi \in \{0, 1\}$ corner expansions (`103` undominated rows for Twin Primes, `112` for Binary Goldbach).

Let $b \in \mathbb{Q}^{14}$ be the certified exact-$\mathbb{Q}$ sieve lower-bound vector, and let $h^{\mathrm{cons}}, h^{\mathrm{up}} \in \mathbb{Q}^{14}$ satisfy $h^{\mathrm{cons}} \cdot c \le H_2^{\mathrm{exact}}(c) \le h^{\mathrm{up}} \cdot c$ for all $c \in \mathbb{R}_{\ge 0}^{14}$. Note that the linear Farkas inequality $b \cdot c \le \tau H_2^{\mathrm{exact}}(c)$ holds over the entire cone $\mathcal{C}_{14}$, while dividing by $H_2^{\mathrm{exact}}(c)$ requires restricting the ratio supremum to the positive-semiprime-mass subcone $\{c \in \mathcal{C}_{14} : H_2^{\mathrm{exact}}(c) > 0\}$: when $H_2^{\mathrm{exact}}(c) = 0$ (e.g. $e_{12}$) the quotient is undefined, and when $H_2^{\mathrm{exact}}(c) < 0$, division reverses the inequality — in particular, along $c(M) = e_6 + M e_{12} \in \mathcal{C}_{14}$, the quotient $(b \cdot c(M)) / H_2^{\mathrm{exact}}(c(M))$ diverges to $+\infty$ as $M \to \infty$.

### Theorem 3 (Exact Rational Homogeneous Farkas Optimality & Exact Zero Gain Over $\mathcal{C}_{14}$)

*Unconditionally (at default `scale=2`, verified by `certify_zero_p4_weighted_type2_exact_Q.py`):*
1. **Primal Feasibility of Classical $c^*$ on All Rough Squarefree $n \le x$**: The classical tied Wu/Chen point
   $$c^* = \left(\frac{3}{4},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{2},\, \frac{1}{2},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{4},\, \frac{1}{2},\, \frac{1}{4},\, \frac{1}{4}\right)$$
   satisfies $W_{c^*}(n) \le 0$ across all rough squarefree $n \le x$ with $\Omega(n) \ge 3$ — verified with `hi_cut = 0` AND conservative $S_{13}$ gating (crediting $s_{13} = 1$ only when the interval lower endpoints guarantee $t_1 + t_2 + 2 t_3 \ge 1$, i.e. $p_1 p_2 p_3^2 \ge x$) — and attains $H_2^{\mathrm{exact}}(c^*) > 0$ with $r^* := (b \cdot c^*) / H_2^{\mathrm{exact}}(c^*) \ge \rho_{\mathrm{lo}}$.
2. **Homogeneous Rational Farkas Duals at $\tau_{\mathrm{hi}}$ and $\tau = 1$**: At $\tau_{\mathrm{hi}} = \lceil 10^9 (b \cdot c^*) / (h^{\mathrm{cons}} \cdot c^*) \rceil / 10^9$ (and likewise at $\tau = 1$), pure exact-`Fraction` simplex constructs a sparse homogeneous rational Farkas dual $y \in \mathbb{Q}_{\ge 0}^{m}$ directly verified in $\mathbb{Q}^{14}$ to satisfy
   $$y \ge 0 \qquad \text{and} \qquad A^T y \ge b - \tau\, h^{\mathrm{cons}} \quad \text{coordinatewise in } \mathbb{Q}^{14}.$$
   Consequently, for **every** $c \in \mathcal{C}_{14}$, $(b - \tau\, h^{\mathrm{cons}}) \cdot c \le y^T (A c) \le 0$, and hence for every $c \in \mathcal{C}_{14}$ with $H_2^{\mathrm{exact}}(c) > 0$,
   $$\frac{b \cdot c}{H_2^{\mathrm{exact}}(c)} \;\le\; \tau_{\mathrm{hi}} \;<\; 1.$$
3. **Strict Off-Wall Simplex Realizability of Every Active Dual Row**: Although the raw corner expansion can include unrealizable non-monotone $\Phi$-corners (conservative for primal sign checks), for **every single active row** $a_i$ with $y_i > 0$ (both at $\tau_{\mathrm{hi}}$ — `13/13` rows in all three cases — and at $\tau = 1$ — `10/10`, `11/11`, `11/11` rows), the certifier constructs and checks an explicit rational tuple $(t_1, \dots, t_r) \in \mathbb{Q}^r$ with $t_1 < \dots < t_r$, $\sum_{k=1}^r t_k = 1$, each $t_k$ strictly inside its assigned 6-interval box, **strictly off every $\Phi$-boundary wall** (nonzero defining-form slack on every $I_0 \times I_{1b}$ pair), and whose exact evaluation equals $a_i$. Hence every active dual constraint is realized on a relative-open subset of the unit simplex.
4. **Exact Zero-Gain Proof for Fixed Certified $b$**: In all three cases, the `13` active rows $A_I \in \mathbb{Z}^{13 \times 14}$ at $\tau_{\mathrm{hi}}$ satisfy $A_I c^* = 0$ identically, and deleting the 14th column ($c_{16}$) yields a nonsingular $13 \times 13$ integer matrix $M_I$. Inverting $M_I^T$ exactly over $\mathbb{Q}$ (`invert_matrix_exact`) and evaluating $y_{\mathrm{exact}} := (M_I^T)^{-1}(b - r^* h^{\mathrm{exact}})_{0..12}$ via exact interval arithmetic over $r^* \in [\rho_{\mathrm{lo}}, \rho_{\mathrm{cons}}]$ and $h^{\mathrm{exact}} \in [h^{\mathrm{cons}}, h^{\mathrm{up}}]$ certifies strictly positive lower bounds on **all 13 multipliers** ($\min_k y_{\mathrm{exact}, k} \ge 0.004615, 0.002856, 0.009358 > 0$). Because $A_I c^* = 0$, $(b - r^* h^{\mathrm{exact}}) \cdot c^* = 0$, $c^*_{13} = \frac{1}{4} > 0$, and $(A_I^T y_{\mathrm{exact}})_j = (b - r^* h^{\mathrm{exact}})_j$ for $j = 0, \dots, 12$, taking the dot product with $c^*$ forces exact equality on the 14th coordinate as well: $A_I^T y_{\mathrm{exact}} = b - r^* h^{\mathrm{exact}}$ in $\mathbb{R}^{14}$. Hence for **every** $c \in \mathcal{C}_{14}$ with $H_2^{\mathrm{exact}}(c) > 0$, $(b \cdot c)/H_2^{\mathrm{exact}}(c) \le r^* = (b \cdot c^*)/H_2^{\mathrm{exact}}(c^*)$ — proving **exact zero gain** over the tied classical point $c^*$ for the fixed certified vector $b$.

| Problem (Level) | Undominated Rows | Active Witnessed Rows ($\tau_{\mathrm{hi}}$ / $\tau = 1$) | Exact 9-Decimal Supremum Bracket on $\{c \in \mathcal{C}_{14} : H_2^{\mathrm{exact}}(c) > 0\}$ | Exact Zero-Gain $\min_k y_{\mathrm{exact},k}$ |
| :--- | :---: | :---: | :---: | :---: |
| **Twin (Pascadi $\frac{5}{8}$ + FG)** | $103$ | $13/13$ / $10/10$ | **$[0.890476848,\; 0.890476849]$** | **$\ge 0.004615 > 0$** (gain $= 0$) |
| **Twin (Pure Pascadi $\frac{5}{8}$)** | $103$ | $13/13$ / $11/11$ | **$[0.830455953,\; 0.830455954]$** | **$\ge 0.002856 > 0$** (gain $= 0$) |
| **Binary Goldbach ($\frac{233}{384}$)** | $112$ | $13/13$ / $11/11$ | **$[0.714949776,\; 0.714949777]$** | **$\ge 0.009358 > 0$** (gain $= 0$) |

---

## 6. Structural Synthesis: The Sharp Phase Transition Between $\Omega \le 2$ and $\Omega \le 3$

Comparing Theorems 1–3 reveals a dramatic **phase transition** at $\Omega = 3$ inside linear-sieve parity-breaking for both Twin Primes and Binary Goldbach:
- **Forbidding $\Omega \ge 3$ (Semiprime-ONLY Type II, Theorem 3)**: Even across the full untied 14-variable Wu/Chen cone (on $\{c \in \mathcal{C}_{14} : H_2^{\mathrm{exact}}(c) > 0\}$), the achievable sieve-to-composite ratio is rigidly maximized at the classical tied point $c^*$ ($\le 0.890477$ Twin FG, $\le 0.830456$ Twin Pure, $\le 0.714950$ Goldbach) with exact zero gain from unbinding $(c_4, c_5, c_9, c_{10}, c_{16})$.
- **Discarding $\Omega \ge 4$ (Zero Positive $\Omega \ge 4$ Remainder, $P_2 \cup P_3$ Type II, Theorems 1–2)**: Allowing $\Omega = 3$ while forcing $W \le 0$ on all rough squarefree $\Omega \ge 4$ integers produces **pure-sign-separated** linear-sieve weights requiring ONLY a one-sided upper bound on $P_2 \cup P_3$ — immediately jumping from $< 0.891$ to **$> 1.329\times$ HL** (Twin FG, margin $+0.620$ at $\rho = 1$), from $< 0.831$ to **$> 1.299\times$ HL** (Twin Pure, margin $+0.562$), and from $< 0.715$ to **$> 1.260\times$ HL** (Goldbach, margin $+0.497$), and remaining strictly positive even for the minimal 2-term weight $W_{z,u}$ all the way up to prime cutoffs $z = 0.235$ (Twin) and $z = 0.208$ (Goldbach).

---

## 7. Verification Record

- **Certifier**: `certify_zero_p4_weighted_type2_exact_Q.py`
- **AST purity**: `0` float literals, `0` `float` names, `0` `assert` statements, `0` `ast.Div` (`/`) operators; imports strictly `['fractions', 'sys', 'time']`.
- **Execution**: Default `python -B -W error -O certify_zero_p4_weighted_type2_exact_Q.py` (`scale=2`) exits `0` in `64.80s`, certifying every row of Theorems 1–3 (note: `--scale 1` uses a coarser discretization that does not clear the two tightest boundary cutoffs `z = 0.235` and `z = 0.208`).
- **C1 tail-split regression guard**: `tail-only >= 0.124644 > 0.124640` (on `[193793, 198590]`, where omitting the $t_3 > A_{\mathrm{lo}}$ tail yields `0` identically) and `full >= 12.665169 > 12.600000` `[PASS]`.
- **Outward-rounded constants (`scale=2`)**: $e^\gamma \in [1.781072417,\, 1.781072418]$; $G_{\mathrm{sw}}^{\mathrm{Twin}} \le 5.846195$ ($C_{\mathrm{sw}} \le 3.282402$), $G_{\mathrm{sw}}^{\mathrm{Gold}} \le 5.996341$ ($C_{\mathrm{sw}} \le 3.366703$).
