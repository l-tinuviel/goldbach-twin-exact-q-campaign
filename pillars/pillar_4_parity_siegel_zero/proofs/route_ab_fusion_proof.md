# Phase 32 (Package #38): Unified Route A+B Parity-Breaking Fusion — Conductor-Jump Siegel-Zero Thresholds, Exact One-Sided $(\rho_2,\rho_3)$ Slice Brackets, and Hybrid Siegel-Zero + Coarse-$P_3$ Certification for Twin Primes and Binary Goldbach

**Status**: Complete rigorous proof manuscript + standalone pure exact-$\mathbb{Q}$ certifier (`certify_route_ab_fusion_exact_Q.py`, AST `0/0/0/0`, Python stdlib only, `python -B -W error -O` clean).  
**Scope & Upstream Inputs**: This package builds on the unconditional linear-sieve level-of-distribution infrastructure frozen in Packages #1, #36, and #37 — specifically Pascadi's $\frac{5}{8}$ level of distribution for **triply well-factorable weights** (with optional Fouvry–Grupp levels on $[\frac{2}{7}, \frac{1}{3}]$ for Twin Primes) and Package #1's $\frac{233}{384}$ Goldbach spectral-peeling level — together with the exact Selberg-sieve anomalous-semiprime kernel from Package #37 (`siegel_pretentious_parity_breaking_proof.md`, Lemmas 2.1–2.4) and the pure-sign-separated Zero-$\Omega \ge 4$ weighted-sieve cone from Package #36 (`zero_p4_weighted_type2_proof.md`, §4). All sieve constants, integral enclosures, combinatorial sign checks, and homogeneous Farkas duals in this package are certified from scratch in exact rational arithmetic (`Fraction` / scaled integers, outward rounding throughout).

---

## 1. Conventions, Sequences, and Unified Setup

Let $x \to \infty$ (for Binary Goldbach, $N = x$ running through sufficiently large even integers).

- **Twin Primes**: $\mathcal{B}^{\mathrm{Twin}}(x) := \{p + 2 : p \le x,\; p \text{ prime},\; p > 2\}$, target count $\Pi_1^{\mathrm{Twin}}(x) := \#\{p \le x : p + 2 \text{ prime}\}$, Hardy–Littlewood scale
  $$\Pi^{\mathrm{Twin}}(x) := \frac{2 C_2 x}{(\log x)^2}, \qquad C_2 := \prod_{p > 2}\left(1 - \frac{1}{(p-1)^2}\right).$$
- **Binary Goldbach**: $\mathcal{B}^{\mathrm{Gold}}(N) := \{N - p : p < N - 1,\; p \text{ prime},\; (N - p, N) = 1\}$ (excluding $n = 1$ and prime divisors of $N$), target count $\Pi_1^{\mathrm{Gold}}(N) := \#\{p < N - 1 : N - p \text{ prime},\; (N - p, N) = 1\}$ (counting ordered prime pairs $(p, N - p)$ with $N - p \nmid N$; the excluded pairs with $N - p \mid N$ number at most $\omega(N) \ll \log N = o(\Pi^{\mathrm{Gold}}(N))$), Hardy–Littlewood scale
  $$\Pi^{\mathrm{Gold}}(N) := \frac{2 C_2 \mathfrak{S}(N) N}{(\log N)^2}, \qquad \mathfrak{S}(N) := \prod_{\substack{p \mid N \\ p > 2}} \frac{p - 1}{p - 2}.$$

In both settings we denote $\mathcal{B} = \mathcal{B}(x)$, $\Pi_1(x) = \Pi_1^{\bullet}(x)$, $\Pi(x) = \Pi^{\bullet}(x)$, and work over the 6-interval Wu/Chen exponent partition of $[k_1, 1)$:
$$I_0 = [k_1, k_2), \quad I_{1a} = [k_2, \tfrac{1}{4}), \quad I_{1b} = [\tfrac{1}{4}, t_c), \quad I_2 = [t_c, t_{\mathrm{sp}}), \quad I_3 = [t_{\mathrm{sp}}, \tfrac{1}{3}), \quad I_4 = [\tfrac{1}{3}, 1),$$
with exact rational breakpoints:
- **Twin Primes**: $k_1 = \frac{877}{10000} = 0.0877$, $k_2 = \frac{1515}{10000} = 0.1515$, $t_c = \frac{277}{1000} = 0.277$, $t_{\mathrm{sp}} = \frac{285709}{1000000} = 0.285709$.
- **Binary Goldbach**: $k_1 = \frac{85}{1000} = 0.085$, $k_2 = \frac{148}{1000} = 0.148$, $t_c = \frac{260}{1000} = 0.260$, $t_{\mathrm{sp}} = \frac{269}{1000} = 0.269$.

For any non-negative 14-coordinate weight vector
$$c = (c_1, c_2, c_3, c_4, c_5,\; c_6, c_7, c_9, c_{10},\; c_{12}, c_{13}, c_{14}, c_{15}, c_{16}) \in \mathbb{R}_{\ge 0}^{14}, \qquad c_1 + c_2 = 1,$$
define the weighted-sieve function on $n \in \mathcal{B}$ (vanishing unless $P^-(n) \ge x^{k_1}$):
$$W_c(n) := \sum_{j \in \{1,2,3,4,5\}} c_j S_j(n) - \sum_{j \in \{6,7,9,10,12,13,14,15,16\}} c_j S_j(n),$$
where $S_1, \dots, S_{16}$ are the exact 14 split Wu/Chen **combinatorial multiplicity counts** defined in Package #36 §4 and `twin_chen_pascadi_proof.md` §3 (with $S_9$ supported on $I_2 = [t_c, t_{\mathrm{sp}})$ and $S_{10}$ supported on $I_3 = [t_{\mathrm{sp}}, \frac{1}{3})$, and $\Phi(p_1, p_2) = \mathbf{1}_{2 t_1 + 5 t_2 < 2 - 4 k_1}$ for Twin Primes, $\Phi(p_1, p_2) = \mathbf{1}_{128 t_1 + 320 t_2 < 121 - 256 k_1}$ for Goldbach).

On primes $n = p' \in (x^{1/3}, x]$ we have $S_1(p') = S_2(p') = 1$ and $S_j(p') = 0$ for all $j \ge 3$, so $W_c(p') = c_1 + c_2 = 1$. For any fixed weight vector $c \in \mathbb{R}_{\ge 0}^{14}$, every rough integer $n \in \mathcal{B}(x)$ ($P^-(n) \ge x^{k_1}$) satisfies $\Omega(n) \le \lfloor 1/k_1 \rfloor + 1$ and hence $|W_c(n)| = O_{k_1, c}(1)$. Therefore the exceptional subsets
1. primes $p' \le x^{1/3}$ ($O(x^{1/3})$ elements),
2. non-squarefree rough integers ($p^2 \mid n$ with $p \ge x^{k_1}$, at most $\sum_{p \ge x^{k_1}} \frac{x+2}{p^2} = O(x^{1-k_1})$ elements),
3. rough integers $n \le x^{99/100}$ ($O(x^{99/100})$ elements), and
4. on the Twin side, the at most two boundary elements $n = p + 2 \in (x, x + 2]$ ($O(1)$ elements),

together contribute at most $O_{k_1, c}(x^{1/3} + x^{1-k_1} + x^{99/100} + 1) = o(\Pi(x))$ to any sum $\sum_{n \in \mathcal{B}(x)} W_c(n)$ or $\sum_{n \in \mathcal{B}(x)} W_c(n) \frac{1-\chi(n)}{2}$.

### Certified Unconditional Linear-Sieve Inputs (`scale=2`)

Running `certify_route_ab_fusion_exact_Q.py` at default `scale=2` (with $e^\gamma \in [1.781072417, 1.781072418]$, C1 tail-split guard passing at `tail-only >= 0.124644 > 0.124640`, $G_{\mathrm{sw}}^{\mathrm{Twin}} \le 5.846195$, $G_{\mathrm{sw}}^{\mathrm{Gold}} \le 5.996341$) certifies internal $10^{-15}$-scaled exact-$\mathbb{Q}$ lower bounds for $S_1$–$S_5$ and upper bounds for $S_6$–$S_{16}$. Let $b \in \mathbb{Q}^{14}$ denote the signed vector of these **exact internal $10^{-15}$-scaled endpoints** (whose 6-decimal outward-rounded summaries are displayed below: down for lower bounds, up for upper bounds):

| Term | Twin Primes (`scale=2`) | Binary Goldbach (`scale=2`) | Direction |
|---|---:|---:|:---:|
| $S_1$ | $\ge 6.401926$ | $\ge 6.605274$ | Lower |
| $S_2$ | $\ge 3.633760$ | $\ge 3.712486$ | Lower |
| $S_3$ | $\ge 0.930685$ | $\ge 0.989966$ | Lower |
| $S_4$ | $\ge 1.566948$ | $\ge 1.676118$ | Lower |
| $S_5$ | $\ge 0.204862$ | $\ge 0.051583$ | Lower |
| $S_6$ | $\le 6.723468$ | $\le 7.150545$ | Upper |
| $S_7$ | $\le 0.676750$ | $\le 0.272328$ | Upper |
| $S_9$ | $\le 0.214988$ | $\le 0.245607$ | Upper |
| $S_{10}^{\mathrm{Pure}}$ | $\le 1.622945$ | $\le 2.165745$ | Upper |
| $S_{10}^{\mathrm{FG}}$ | $\le 1.279777$ | $\le 2.165745$ | Upper |
| $S_{12}$ | $\le 1.872085$ | $\le 1.984137$ | Upper |
| $S_{13}$ | $\le 1.540450$ | $\le 1.729187$ | Upper |
| $S_{14}$ | $\le 0.215824$ | $\le 0.380617$ | Upper |
| $S_{15}$ | $\le 0.049834$ | $\le 0.056154$ | Upper |
| $S_{16}$ | $\le 0.261548$ | $\le 0.264447$ | Upper |

Hence for any $c \in \mathbb{R}_{\ge 0}^{14}$, unconditionally
$$\liminf_{x \to \infty} \frac{1}{\Pi(x)} \sum_{n \in \mathcal{B}(x)} W_c(n) \ge L(W_c) := b \cdot c.$$

---

## 2. Anomalous-Semiprime Kernel with Exact Support Shrinkage ($w_0 = 0$)

For any weight $c \in \mathbb{R}_{\ge 0}^{14}$ with $c_1 + c_2 = 1$, consider any rough squarefree semiprime $n = p_1 p_2 \in (x^{99/100}, x]$ ($p_1 < p_2$, $t_i = \frac{\log p_i}{\log x}$):
- Since $p_2 = n/p_1 > x^{99/100 - t_1}$, if $t_1 \le \frac{1}{3}$ then $t_2 > \frac{99}{100} - \frac{1}{3} = \frac{197}{300} > \frac{1}{3}$ (so $p_2 \in I_4$ contributes $0$ to $S_6, S_7, S_9, S_{10}$); and if $t_1 \in [\frac{1}{3}, \frac{1}{2})$ then both $p_1, p_2 \in I_4$, so $W_c(p_1 p_2) = c_1 + c_2 = 1$.
- All of $S_3, S_4, S_5, S_{15}, S_{16}$ require at least two prime factors below $x^{t_c} < x^{1/3}$ and therefore vanish on $P_2 \cap (x^{99/100}, x]$.
- The Chen switching counts $S_{12}, S_{13}, S_{14}$ all require a pair of prime divisors $p_1 < p_2$ of $n$ satisfying the defining cutoff $p_1 p_2^2 < x$ (`twin_chen_pascadi_proof.md` §3). On $P_2 \cap (x^{99/100}, x]$, however, $p_2 > \sqrt{n}$, so $p_1 p_2^2 = n p_2 > n^{3/2} > x^{297/200} = x^{1.485} > x$; hence $S_{12}(n) = S_{13}(n) = S_{14}(n) = 0$ identically (including on balanced semiprimes $p_1 < p_2 < \sqrt{x}$).

Therefore $W_c(p_1 p_2) = \omega_c(t_1)$ is piecewise constant on the six bins of $[k_1, \frac{1}{2}]$:
$$w_0 = c_1 - c_6 \text{ on } [k_1, k_2), \quad w_1 = 1 - c_6 \text{ on } [k_2, \tfrac{1}{4}), \quad w_2 = 1 - c_7 \text{ on } [\tfrac{1}{4}, t_c),$$
$$w_3 = 1 - c_9 \text{ on } [t_c, t_{\mathrm{sp}}), \quad w_4 = 1 - c_{10} \text{ on } [t_{\mathrm{sp}}, \tfrac{1}{3}), \quad w_5 = 1 \text{ on } [\tfrac{1}{3}, \tfrac{1}{2}].$$

**Lemma 2.1 (Symmetric Monotone Envelope & Conductor-Jump Support Shrinkage).** Suppose $0 \le w_0 \le w_1 \le w_2 \le w_3 \le w_4 \le w_5 = 1$, and define the **effective annulus exponent**
$$a := \begin{cases} k_2 & \text{if } w_0 = 0, \\ k_1 & \text{if } w_0 > 0, \end{cases}$$
together with the symmetric envelope $W(t) := \omega_c(\min(t, 1 - t))$ on $[a, 1 - a]$. Then:
1. For every rough squarefree semiprime $n = p_1 p_2 \in (x^{99/100}, x]$ with $p_1 < p_2$ and $W_c(n) > 0$, we have $p_1 \ge x^a$ (when $w_0 = 0$, every semiprime with $p_1 \in [x^{k_1}, x^{k_2})$ has $W_c(p_1 p_2) = w_0 = 0$ identically) and $p_2 = n/p_1 \le x^{1 - a}$. Moreover, both divisors satisfy $t_1, t_2 \in [a, 1 - a]$, $\omega_c(t_1) = W(t_1)$, and $\omega_c(t_1) \le W(t_2)$ — including for balanced semiprimes $t_1 < t_2 < \frac{1}{2}$ because $t_1 \le \min(t_2, 1 - t_2)$ and $\omega_c$ is non-decreasing on $[a, \frac{1}{2}]$.
2. Fix $\delta \in (0, a)$ and let $\chi \pmod q$ be a primitive real Dirichlet character of conductor $3 \le q \le x^{a - \delta}$. Because $q < x^a$ for all sufficiently large $x$, **no prime $p \in [x^a, x^{1-a}]$ divides $q$**, so every rough squarefree semiprime $n = p_1 p_2 \in (x^{99/100}, x]$ with $W_c(n) > 0$ has $(n, q) = 1$. Hence $\frac{1 - \chi(n)}{2} = 1$ implies $\chi(p_1) = +1$ or $\chi(p_2) = +1$ (otherwise $\chi(p_1) = \chi(p_2) = -1 \implies \chi(n) = +1$).
3. By Package #37 Lemma 2.2, for each prime $p \in [x^a, x^{1-a}]$ the Selberg sieve yields the uniform upper bound
   $$\#\{n = p q' \in \mathcal{B}(x) : q' \text{ prime}\} \;\le\; \frac{8 + o(1)}{p\,(1 - \frac{\log p}{\log x})^2}\,\Pi(x).$$
   Summing over primes $p \in [x^a, x^{1-a}]$ with $\chi(p) = +1$ weighted by $W(\frac{\log p}{\log x})$, since $8\,\mathbf{1}_{\chi(p) = +1} \le 4(1 * \chi)(p)$ and $(1 * \chi)(m) \ge 0$ for all $m \ge 1$, extending the sum to all integers $m \in [x^a, x^{1-a}]$ and applying Package #37 Lemma 2.3 on each constant-weight subinterval of $[a, 1 - a]$ (with the uniform Selberg $o(1)$ contributing an additive $o(1)$ after normalization because $\sum_{x^a \le p \le x^{1-a}} 1/p = O_a(1)$) gives
   $$\sum_{\substack{n \in \mathcal{B}(x) \cap P_2 \\ n \in (x^{99/100}, x]}} W_c(n)\,\frac{1 - \chi(n)}{2} \;\le\; \Pi(x)\Bigl(\mathcal{K}(W_c)\,L(1, \chi)\log x + o(1)\Bigr).$$
   Similarly, retaining the factor $8$ in the prime sum and applying partial summation against the prime-density parameter
   $$\varepsilon_+(x; a) := \max_{x^a \le y \le x^{1-a}} \frac{1}{\pi(y)} \sum_{p \le y} \frac{1 + \chi(p)}{2} = \max_{x^a \le y \le x^{1-a}} \left(\frac{\#\{p \le y : \chi(p) = +1\}}{\pi(y)} + \frac{\#\{p \le y : p \mid q\}}{2\pi(y)}\right)$$
   (which weights ramified primes at $\frac{1}{2}$ so the bound holds for arbitrary real characters $\chi \pmod q$ via Package #37 Lemma 2.1, while under $q \le x^{a - \delta}$ the ramified term $\frac{\#\{p \le y : p \mid q\}}{2\pi(y)} \le \frac{\omega(q)}{2\pi(x^a)} = o(1)$ uniformly on $y \in [x^a, x^{1-a}]$; the $\pi(y)$-normalized form follows by partial summation from the same prime sum as Package #37 Lemma 2.4) gives
   $$\sum_{\substack{n \in \mathcal{B}(x) \cap P_2 \\ n \in (x^{99/100}, x]}} W_c(n)\,\frac{1 - \chi(n)}{2} \;\le\; \Pi(x)\Bigl(\mathcal{J}(W_c)\,\varepsilon_+(x; a) + o(1)\Bigr),$$
   where
   $$\mathcal{K}(W_c) := 4 \int_a^{1-a} \frac{W(t)}{(1-t)^2}\,dt > 0, \qquad \mathcal{J}(W_c) := 8 \int_a^{1-a} \frac{W(t)}{t(1-t)^2}\,dt > 0,$$
   with $\mathcal{K}(W_c) \in \mathbb{Q}_{>0}$ whenever $c \in \mathbb{Q}_{\ge 0}^{14}$.

---

## 3. Theorem 1: Conductor-Jump ($w_0 = 0$) & Untied Siegel-Improved Parity-Breaking

For a sequence of scales $x \to \infty$ equipped with primitive real Dirichlet characters $\chi \pmod q$ ($3 \le q \le x^{a-\delta}$), define the character-twisted sieve correlation limsup
$$\delta_{\mathrm{corr}}(W_c, \chi) := \limsup_{x \to \infty} \frac{1}{\Pi(x)} \sum_{n \in \mathcal{B}(x)} W_c(n)\,\chi(n).$$

### Theorem 1A (Conductor-Jump $w_0 = 0$ Parity-Breaking)
Define the two exact rational all-size Zero-$P_3$ conductor-jump weight vectors (each having $w_0 = c_1 - c_6 = \frac{1}{2} - \frac{1}{2} = 0$):
- **Twin Primes (100% Pure Pascadi $\frac{5}{8}$, ZERO Fouvry–Grupp: $c_{10} = c_{12} = 0$)**:
  $$c_{\mathrm{jump}}^{\mathrm{Twin}} = \left(\tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{3}, \tfrac{4}{15}, \tfrac{1}{4},\; \tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{2}, 0,\; 0, \tfrac{1}{2}, 1, \tfrac{1}{2}, \tfrac{3}{10}\right), \quad a = k_2 = 0.1515, \quad \frac{1}{a} = \frac{2000}{303} \le 6.6007.$$
- **Binary Goldbach (Package #1 $\frac{233}{384}$)**:
  $$c_{\mathrm{jump}}^{\mathrm{Gold}} = \left(\tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{3}, \tfrac{4}{15}, \tfrac{1}{4},\; \tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{4}, \tfrac{1}{4},\; \tfrac{1}{4}, \tfrac{1}{4}, \tfrac{1}{2}, \tfrac{1}{2}, \tfrac{3}{10}\right), \quad a = k_2 = 0.148, \quad \frac{1}{a} = \frac{250}{37} \le 6.7568.$$

Both weights satisfy $W_c(n) \le 0$ for **all** rough squarefree $n \le x$ with $\Omega(n) \ge 3$ (verified exhaustively at `hi_cut = 0, conservative_s13 = True` across all 286 Twin / 316 Goldbach signatures $\to$ 353 / 390 combinatorial rows, maximum value $0$) and have monotone $P_2$ weights $w_0 = 0 \le w_1 \le \dots \le w_5 = 1$.

### Theorem 1B (Untied Siegel-Improved Weight Strictly Beating Classical Tied Chen)
Define the single exact rational untied Zero-$P_3$ weight vector:
$$c_{\mathrm{Siegel}}^* = \left(\tfrac{2}{3}, \tfrac{1}{3}, \tfrac{5}{18}, \tfrac{23}{90}, \tfrac{1}{4},\; \tfrac{1}{2}, \tfrac{1}{2}, \tfrac{1}{6}, \tfrac{1}{6},\; \tfrac{1}{6}, \tfrac{1}{3}, \tfrac{2}{3}, \tfrac{1}{3}, \tfrac{4}{15}\right),$$
with $P_2$ weights $(\frac{1}{6}, \frac{1}{2}, \frac{1}{2}, \frac{5}{6}, \frac{5}{6}, 1)$ and $a = k_1$. For every rough squarefree $n = p_1 p_2 p_3 \in (x^{99/100}, x]$ ($p_1 < p_2 < p_3$) with signature in $(I_{1a} \cup I_{1b}) \times (I_2 \cup I_3 \cup I_4)^2$, we have $p_1 p_2^2 < n \le x$ and $p_1 p_2 p_3^2 = n p_3 > x^{99/100 + t_c} > x$ strictly (since $\frac{99}{100} + 0.277 = 1.267 > 1$ for Twin and $\frac{99}{100} + 0.260 = 1.250 > 1$ for Goldbach), so the Chen switching subtraction $S_{13}$ is active with multiplicity $\ge 1$ on every such triple; exhaustive verification across all 221 Twin / 243 Goldbach signatures (`hi_cut = 99/100`, 321 / 347 rows) proves $W_{c_{\mathrm{Siegel}}^*}(n) \le 0$ for all rough squarefree $n \in (x^{99/100}, x]$ with $\Omega(n) \ge 3$.

### Quantitative Master Theorem 1 (Certified at `scale=2`)
For each of the five cases in the table below, fix $\delta \in (0, a)$. Along any sequence $x \to \infty$ with primitive real characters $\chi \pmod q$, $3 \le q \le x^{a - \delta}$:
$$\liminf_{x \to \infty} \frac{\Pi_1(x)}{\Pi(x)} \;\ge\; \frac{1}{2} L(W_c) - \frac{1}{2}\delta_{\mathrm{corr}}(W_c, \chi) - \mathcal{K}(W_c)\,\limsup_{x \to \infty}\bigl(L(1, \chi)\log x\bigr),$$
and likewise with $\mathcal{J}(W_c)\,\limsup_{x \to \infty} \varepsilon_+(x; a)$ in place of $\mathcal{K}(W_c)\,\limsup (L(1,\chi)\log x)$. In particular, if $\delta_{\mathrm{corr}}(W_c, \chi) \le 0$ and $\limsup (L(1,\chi)\log x) < \Theta_x := \frac{L(W_c)}{2 \mathcal{K}(W_c)}$ (or $\limsup \varepsilon_+(x; a) < \varepsilon_* := \frac{L(W_c)}{2 \mathcal{J}(W_c)}$), then $\liminf \Pi_1(x)/\Pi(x) > 0$.

| Case | $a$ ($1/a$) | $L(W_c) \ge$ | $\mathcal{K}_{\mathrm{exact}} \le$ | $\mathcal{J} \le$ | $\Theta_x \ge$ (vs Chen) | $\Theta_q = a\Theta_x \ge$ (vs Chen) | $\varepsilon_* \ge$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **1A: Twin (Pure $\frac{5}{8}$, $w_0=0$)** | $0.1515$ ($\le 6.6007$) | $0.900108$ | $15.044370$ | $51.202348$ | $0.029915$ ($0.9806\times$) | **$0.004532$** (**$1.6940\times$**) | $0.008789$ |
| **1A: Gold ($\frac{233}{384}$, $w_0=0$)** | $0.1480$ ($\le 6.7568$) | $0.408406$ | $15.160899$ | $51.281254$ | $0.013469$ ($0.5202\times$) | $0.001993$ ($0.9059\times$) | $0.003982$ |
| **1B: Twin (Pasc+FG, $c_{\mathrm{Siegel}}^*$)** | $0.0877$ ($\le 11.4026$) | $1.184413$ | $18.069709$ | $58.538741$ | **$0.032773$** (**$1.0019\times$**) | **$0.002874$** (**$1.0019\times$**) | $0.010116$ |
| **1B: Twin (Pure $\frac{5}{8}$, $c_{\mathrm{Siegel}}^*$)** | $0.0877$ ($\le 11.4026$) | $1.127218$ | $18.069709$ | $58.538741$ | **$0.031190$** (**$1.0224\times$**) | **$0.002735$** (**$1.0224\times$**) | **$0.009627$** |
| **1B: Gold ($\frac{233}{384}$, $c_{\mathrm{Siegel}}^*$)** | $0.0850$ ($\le 11.7648$) | $0.993845$ | $18.885007$ | $60.868963$ | **$0.026313$** (**$1.0164\times$**) | **$0.002236$** (**$1.0164\times$**) | $0.008163$ |

*(For reference, classical tied Chen $c_{\mathrm{Chen}}$ on the exact same `scale=2` terms achieves $\Theta_x \ge 0.032711, 0.030506, 0.025887$ and $\Theta_q \ge 0.002868, 0.002675, 0.002200$ across Twin FG, Twin Pure, and Goldbach respectively. Thus Theorem 1B strictly beats classical tied Chen on ALL THREE cases in both $\Theta_x$ and $\Theta_q$, contrasting sharply with Package #36 Theorem 3's exact zero gain for Semiprime-ONLY Type II!)*

### Corollary 1C (Fixed-Exponent Conductor-Scale Siegel-Zero Parity-Breaking)
Let $\chi_j \pmod{q_j}$ ($q_j \to \infty$, $q_j \ge 3$) be an infinite sequence of primitive real Dirichlet characters. For **each fixed** $\delta \in (0, a)$, set the fixed-exponent scales to
- $x_j := \lceil q_j^{1/(a - \delta)} \rceil$ for Twin Primes,
- $N_j = x_j := 2 \lceil \frac{1}{2} q_j^{1/(a - \delta)} \rceil$ (even integers) for Binary Goldbach,

so that $q_j \le x_j^{a - \delta}$ holds identically and $\frac{\log x_j}{\log q_j} \to \frac{1}{a - \delta}$. Assume $\delta_{\mathrm{corr}}(W_c, \chi_j) \le 0$ along this fixed-$\delta$ sequence of scales $x_j$. If
$$\limsup_{j \to \infty} \bigl(L(1, \chi_j)\log q_j\bigr) \;<\; (a - \delta)\,\Theta_x \;=\; \frac{a - \delta}{a}\,\Theta_q,$$
then $\liminf_{j \to \infty} \Pi_1(x_j)/\Pi(x_j) > 0$.

In particular, as the fixed parameter $\delta \to 0^+$, the admissible scale exponent $1/(a - \delta)$ approaches the limiting exponent $1/a$ and the threshold approaches $\Theta_q$:
- For Twin Primes via $c_{\mathrm{jump}}^{\mathrm{Twin}}$ (**100% Pure Pascadi $\frac{5}{8}$, zero Fouvry–Grupp**), the limiting exponent is $1/k_2 = \frac{2000}{303} \le 6.6007$ and the limiting conductor threshold is **$\Theta_q \ge 0.004532$** — surpassing Package #37's best sampled $S_\alpha$ threshold `0.003057` by $+48.2\%$ and Pure Chen `0.002675` by $+69.4\%$!
- For Binary Goldbach via $c_{\mathrm{jump}}^{\mathrm{Gold}}$, the limiting exponent drops from $1/k_1 = \frac{200}{17} \approx 11.7648$ nearly in half to $1/k_2 = \frac{250}{37} \le 6.7568$ with limiting conductor threshold **$\Theta_q \ge 0.001993$** ($\approx 2.70\times$ Package #37's best sampled Goldbach $S_\alpha$ threshold `0.000739` at $\alpha = 0.251$).

*Proof of Theorem 1 & Corollary 1C.* By Section 1, discarding primes $p' \le x^{1/3}$, non-squarefree rough integers, $n \le x^{99/100}$, and (for Twin) the at most two boundary elements $n \in (x, x + 2]$ incurs total error $O_{k_1, c}(x^{1/3} + x^{1-k_1} + x^{99/100} + 1) = o(\Pi(x))$. On the retained set of rough squarefree $n \in \mathcal{B}(x) \cap (x^{99/100}, x]$, since $\frac{1 - \chi(n)}{2} \in \{0, \frac{1}{2}, 1\}$ satisfies $0 \le \frac{1 - \chi(n)}{2} \le 1$ and $W_c(n) \le 0$ on rough squarefree $\Omega(n) \ge 3$ (all $n \le x$ for 1A; all $n \in (x^{99/100}, x]$ for 1B), we have $W_c(n)\frac{1 - \chi(n)}{2} \le 0$ on rough squarefree $\Omega(n) \ge 3$ and $W_c(p)\frac{1 - \chi(p)}{2} \le 1$ on $P_1 \cap (x^{1/3}, x]$. Hence
$$\frac{1}{2}\sum_{n \in \mathcal{B}} W_c(n) - \frac{1}{2}\sum_{n \in \mathcal{B}} W_c(n)\chi(n) = \sum_{n \in \mathcal{B}} W_c(n)\frac{1 - \chi(n)}{2} \le \Pi_1(x) + \sum_{\substack{n \in \mathcal{B} \cap P_2 \\ n \in (x^{99/100}, x]}} W_c(n)\frac{1 - \chi(n)}{2} + o(\Pi(x)).$$
Dividing by $\Pi(x)$, applying Lemma 2.1 on the right and the unconditional lower bound $L(W_c)$ plus $\delta_{\mathrm{corr}}(W_c, \chi)$ on the left, yields Theorem 1. Substituting $\log x_j = \frac{\log q_j}{a - \delta} + O(1)$ for fixed $\delta \in (0, a)$ gives Corollary 1C. $\square$

---

## 4. Theorem 2: Exact One-Sided $(\rho_2, \rho_3)$ Slice Brackets & Homogeneous Farkas Ceilings in $\mathcal{C}_{11}^{\mathrm{sep}}$

Drop the top-level Chen switching terms ($c_{12} = c_{13} = c_{14} = 0$), reducing to the 11-coordinate vector
$$c = (c_1, c_2, c_3, c_4, c_5,\; c_6, c_7, c_9, c_{10},\; c_{15}, c_{16}) \in \mathbb{R}_{\ge 0}^{11}.$$
Define two nested pure-sign-separated Zero-$\Omega \ge 4$ cones:
- **Box-combinatorial cone** $\mathcal{C}_{11}^{\mathrm{sep,box}}$: all $c \in \mathbb{R}_{\ge 0}^{11}$ satisfying $W_c(n) \le 0$ for every abstract box-level signature with $\Omega(n) \ge 4$ (`hi_cut = 0`, all $\Phi \in \{0, 1\}$) and $W_c(n) \ge 0$ for every abstract box-level signature with $\Omega(n) \in \{2, 3\}$ (`hi_cut = 99/100`, all $\Phi \in \{0, 1\}$).
- **Geometric unit-simplex cone** $\mathcal{C}_{11}^{\mathrm{sep,geom}} \supseteq \mathcal{C}_{11}^{\mathrm{sep,box}}$: all $c \in \mathbb{R}_{\ge 0}^{11}$ satisfying $W_c(\mathbf{t}) \le 0$ for every off-wall geometrically realizable tuple $0 < t_1 < \dots < t_r < 1$ ($\sum t_i = 1$, $r \ge 4$, using the true geometric $\Phi$) and $W_c(\mathbf{t}) \ge 0$ for every off-wall geometrically realizable tuple with $r \in \{2, 3\}$ and $\sum t_i = 1$.

For any $c \in \mathcal{C}_{11}^{\mathrm{sep,box}}$ with $c_1 + c_2 = 1$, restricting to rough squarefree $n \in \mathcal{B}(x) \cap (x^{99/100}, x]$ (at error $o(\Pi(x))$ by Section 1), because $W_c(n) \le 0$ on rough squarefree $\Omega(n) \ge 4$ and $W_c(n) \ge 0$ on rough squarefree $P_2 \cup P_3$ in $(x^{99/100}, x]$, **ONLY one-sided upper bounds** on $P_2$ and $P_3$ are ever needed:
$$\sum_{n \in \mathcal{B}} W_c(n) \;\le\; \Pi_1(x) + \sum_{\substack{n \in \mathcal{B} \cap P_2 \\ n \in (x^{99/100}, x]}} W_c(n) + \sum_{\substack{n \in \mathcal{B} \cap P_3 \\ n \in (x^{99/100}, x]}} W_c(n) + o(\Pi(x)).$$
Suppose one has coarse one-sided upper bounds at multiples $(\rho_2, \rho_3)$ of the Hardy–Littlewood asymptotic on $P_2$ and $P_3$:
$$\limsup_{x \to \infty} \frac{1}{\Pi(x)} \sum_{\substack{n \in \mathcal{B} \cap P_2 \\ n \in (x^{99/100}, x]}} W_c(n) \le \rho_2 H_2(W_c), \qquad \limsup_{x \to \infty} \frac{1}{\Pi(x)} \sum_{\substack{n \in \mathcal{B} \cap P_3 \\ n \in (x^{99/100}, x]}} W_c(n) \le \rho_3 H_3(W_c),$$
where $H_2(W_c)$ and $H_3(W_c)$ are the exact Hardy–Littlewood $P_2$ and $P_3$ integrals of $W_c$ (enclosed in exact $\mathbb{Q}$ by `hl_10term_P2_P3_bounds` with $500 \times \text{scale} = 1000$ subdivisions, giving conservative outward brackets $[H_k^{\mathrm{lo}}(W_c), H_k^{\mathrm{hi}}(W_c)]$ for $k \in \{2, 3\}$). Then $\liminf \Pi_1(x)/\Pi(x) \ge L(W_c) - \rho_2 H_2^{\mathrm{hi}}(W_c) - \rho_3 H_3^{\mathrm{hi}}(W_c)$.

### Theorem 2 (One-Sided $(\rho_2, \rho_3)$ Coordinate-Slice Brackets & Homogeneous Farkas Ceilings, `scale=2`)
Let $b_{11} \in \mathbb{Q}^{11}$ denote the 11-coordinate projection of the certified internal vector $b \in \mathbb{Q}^{14}$ of Section 1 obtained by dropping coordinates $(c_{12}, c_{13}, c_{14})$. We certify tight primal lower bounds and homogeneous Farkas upper ceilings on the two coordinate slices $(\rho_2 = 1, \rho_3)$ and $(\rho_2, \rho_3 = 1)$ using explicit simple rational primal weights in $\mathcal{C}_{11}^{\mathrm{sep,box}}$ (all verified exhaustively on `hi_cut = 0` for $\Omega \ge 4$ and `hi_cut = 99/100` for $P_2 \cup P_3$):
- For maximizing $\rho_3^*$ on the slice $\rho_2 = 1$ (setting $c_5 = 0$):
  - $w_{\rho_3}^{\mathrm{Twin,FG}} = (\frac{3}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4}, 0,\; \frac{1}{2}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4},\; \frac{1}{4}, \frac{1}{4})$,
  - $w_{\rho_3}^{\mathrm{Twin,Pure}} = (\frac{3}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4}, 0,\; \frac{1}{2}, \frac{1}{4}, \frac{1}{4}, \frac{1}{8},\; \frac{1}{4}, \frac{1}{4})$,
  - $w_{\rho_3}^{\mathrm{Gold}} = (\frac{3}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4}, 0,\; \frac{1}{2}, \frac{1}{4}, \frac{1}{4}, \frac{1}{6},\; \frac{1}{4}, \frac{1}{4})$.
- For maximizing $\rho_2^*$ on the slice $\rho_3 = 1$ (using Package #36's pure-sign weights with $c_5 = \frac{1}{8}$):
  - $w_{\rho_2}^{\mathrm{Twin}} = (\frac{3}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{8},\; \frac{1}{2}, \frac{1}{4}, \frac{1}{6}, \frac{1}{6},\; \frac{1}{4}, \frac{1}{4})$,
  - $w_{\rho_2}^{\mathrm{Gold}} = (\frac{3}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{4}, \frac{1}{8},\; \frac{1}{2}, \frac{1}{4}, \frac{1}{4}, \frac{1}{6},\; \frac{1}{4}, \frac{1}{4})$.

We certify simultaneously:
1. **Primal lower bounds**: If $\rho_2 = 1$ and $\rho_3 < \rho_{3,\mathrm{lo}}^*$ (or $\rho_3 = 1$ and $\rho_2 < \rho_{2,\mathrm{lo}}^*$), then $\liminf \Pi_1(x)/\Pi(x) > 0$.
2. **Exact rational homogeneous Farkas upper ceilings over the FULL geometric cone $\mathcal{C}_{11}^{\mathrm{sep,geom}}$**: Retaining a witnessed subset of off-wall exact-$\mathbb{Q}$ $\sum t_i = 1$ realizable rows from the extreme-$\Phi$ candidates before dominance pruning yields `83` ($\Omega \ge 4$) $+$ `12` ($P_2 \cup P_3$) $= 95$ undominated witnessed rows for Twin and `96` $+$ `12` $= 108$ for Goldbach. Because every row of this pruned witnessed matrix $A_{\mathrm{sep}}$ is realized by an explicit off-wall unit-simplex tuple, every $c \in \mathcal{C}_{11}^{\mathrm{sep,geom}}$ satisfies $A_{\mathrm{sep}} c \le 0$. Exact-$\mathbb{Q}$ simplex produces homogeneous Farkas duals $y \in \mathbb{Q}_{\ge 0}^{m}$ with $A_{\mathrm{sep}}^T y \ge b_{11} - h_2^{\mathrm{lo}} - \tau_3^{\mathrm{hi}} h_3^{\mathrm{lo}}$ (resp. $b_{11} - \tau_2^{\mathrm{hi}} h_2^{\mathrm{lo}} - h_3^{\mathrm{lo}}$) in $\mathbb{Q}^{11}$, where **100% of active rows have explicit verified off-wall exact-$\mathbb{Q}$ $\sum t_i = 1$ witnesses**. Hence for ALL $c \in \mathcal{C}_{11}^{\mathrm{sep,geom}}$:
   $$b_{11} \cdot c - H_2^{\mathrm{exact}}(c) \;\le\; \tau_3^{\mathrm{hi}}\, H_3^{\mathrm{exact}}(c), \qquad b_{11} \cdot c - H_3^{\mathrm{exact}}(c) \;\le\; \tau_2^{\mathrm{hi}}\, H_2^{\mathrm{exact}}(c),$$
   and therefore on the positive-denominator domains:
   $$\sup_{\substack{c \in \mathcal{C}_{11}^{\mathrm{sep,geom}} \\ H_3^{\mathrm{exact}}(c) > 0}} \frac{b_{11} \cdot c - H_2^{\mathrm{exact}}(c)}{H_3^{\mathrm{exact}}(c)} \;\le\; \tau_3^{\mathrm{hi}}, \qquad \sup_{\substack{c \in \mathcal{C}_{11}^{\mathrm{sep,geom}} \\ H_2^{\mathrm{exact}}(c) > 0}} \frac{b_{11} \cdot c - H_3^{\mathrm{exact}}(c)}{H_2^{\mathrm{exact}}(c)} \;\le\; \tau_2^{\mathrm{hi}}.$$

| Case | $\rho_3^*$ Primal LB $\ge$ | $\tau_3^{\mathrm{hi}}$ Farkas UB $\le$ (Active Witnesses) | Primal $(L \ge,\; H_2 \le,\; H_3 \le)$ | $\rho_2^*$ Primal LB $\ge$ | $\tau_2^{\mathrm{hi}}$ Farkas UB $\le$ (Active Witnesses) | Primal $(L \ge,\; H_2 \le,\; H_3 \le)$ |
|---|---:|---:|---|---:|---:|---|
| **Twin (Pascadi + FG)** | **$2.594415$** | **$2.6356$** (`9/9`) | $(2.351835,\; 1.464173,\; 0.342144)$ | **$1.416902$** | **$1.4316$** (`11/11`) | $(2.502007,\; 1.486360,\; 0.395982)$ |
| **Twin (Pure $\frac{5}{8}$)** | **$2.467319$** | **$2.5010$** (`10/10`) | $(2.468912,\; 1.492069,\; 0.395913)$ | **$1.378422$** | **$1.4028$** (`10/10`) | $(2.444812,\; 1.486360,\; 0.395982)$ |
| **Goldbach ($\frac{233}{384}$)** | **$2.224223$** | **$2.2555$** (`10/10`) | $(2.402735,\; 1.505148,\; 0.403551)$ | **$1.330044$** | **$1.3338$** (`11/11`) | $(2.409183,\; 1.505148,\; 0.407270)$ |

*Significance.* Unconditional Chen switching gives $C_{\mathrm{sw}} \approx 3.28\times$ HL (Twin) and $3.37\times$ HL (Goldbach) on $P_3$. Theorem 2 proves that once a $P_2$ upper bound at $1\times$ HL is available, **one does not need a sharp $P_3$ asymptotic**: shaving the unconditional $P_3$ upper bound merely from $3.28\times$ to $2.59\times$ HL (Twin FG), $2.46\times$ HL (Twin Pure), or from $3.37\times$ to $2.22\times$ HL (Goldbach) already breaks parity! Conversely, our exact geometric Farkas ceilings bracket the two coordinate-slice optima $\rho_3^*$ and $\rho_2^*$ (for the certified vector $b_{11}$) to within $0.28\%$–$1.74\%$ inside the entire geometric cone $\mathcal{C}_{11}^{\mathrm{sep,geom}}$.

---

## 5. Theorem 3: True Route A+B Fusion — Siegel-Zero on $P_2$ + Coarse One-Sided $P_3$ Upper Bound (ZERO $P_2$ Conjecture!)

We now fuse **Route A** (pretentious character / Siegel zero on $P_2$) with **Route B** (pure-sign-separated Zero-$\Omega \ge 4$ weights with $c_{12} = c_{13} = c_{14} = 0$). **No $P_2$ upper-bound conjecture of any kind is assumed!**

### Theorem 3 (Hybrid Route A+B Parity-Breaking, `scale=2`)
Let $W_c \in \mathcal{C}_{11}^{\mathrm{sep,box}}$ be any of the certified pure-sign-separated Zero-$\Omega \ge 4$ weights ($c_{12} = c_{13} = c_{14} = 0$) from Theorem 2:
- `w_c5=1/8` ($w_{\rho_2}^{\mathrm{Twin}}$ for Twin, $w_{\rho_2}^{\mathrm{Gold}}$ for Goldbach),
- `w_c5=0` ($w_{\rho_3}^{\mathrm{Twin,FG}}$ for Twin, $w_{\rho_3}^{\mathrm{Gold}}$ for Goldbach),
- `w_tp` ($w_{\rho_3}^{\mathrm{Twin,Pure}}$ for Twin Pure $\frac{5}{8}$).

Every one of these weights has $W_c(n) \le 0$ on all rough squarefree $\Omega(n) \ge 4$ in $[1, x]$ (`hi_cut = 0`), $W_c(n) \ge 0$ on all rough squarefree $P_2 \cup P_3$ in $(x^{99/100}, x]$ (`hi_cut = 99/100`), and monotone non-decreasing $P_2$ weights $0 < w_0 \le w_1 \le \dots \le w_5 = 1$ (with $a = k_1$).

Fix $\delta \in (0, k_1)$ and $\rho_3 > 0$. Along any sequence $x \to \infty$ with primitive real characters $\chi \pmod q$, $3 \le q \le x^{k_1 - \delta}$, suppose the weighted $P_3$ sum satisfies the coarse one-sided upper bound
$$\limsup_{x \to \infty} \frac{1}{\Pi(x)} \sum_{\substack{n \in \mathcal{B}(x) \cap P_3 \\ n \in (x^{99/100}, x]}} W_c(n) \;\le\; \rho_3\, H_3^{\mathrm{hi}}(W_c).$$
Then unconditionally on $P_2$ and $\Omega \ge 4$,
$$\liminf_{x \to \infty} \frac{\Pi_1(x)}{\Pi(x)} \;\ge\; M_{\mathrm{Liou}}(\rho_3) - \frac{1}{2}\delta_{\mathrm{corr}}(W_c, \chi) - \mathcal{K}(W_c)\,\limsup_{x \to \infty}\bigl(L(1, \chi)\log x\bigr),$$
where the **one-sided Liouville cushion** is $M_{\mathrm{Liou}}(\rho_3) := \frac{1}{2} L(W_c) - \rho_3 H_3^{\mathrm{hi}}(W_c)$, and likewise with $\mathcal{J}(W_c)\,\limsup \varepsilon_+(x; k_1)$ in place of $\mathcal{K}(W_c)\,\limsup (L(1,\chi)\log x)$. Whenever $\delta_{\mathrm{corr}}(W_c, \chi) \le 0$ and $\limsup (L(1,\chi)\log x) < \Theta_x(\rho_3) := M_{\mathrm{Liou}}(\rho_3)/\mathcal{K}(W_c)$ (or $\limsup \varepsilon_+(x; k_1) < \varepsilon_*(\rho_3) := M_{\mathrm{Liou}}(\rho_3)/\mathcal{J}(W_c)$), we obtain $\liminf \Pi_1(x)/\Pi(x) > 0$ — and identically at the fixed-$\delta$ ceiling-rounded conductor scales $x_j = \lceil q_j^{1/(k_1 - \delta)} \rceil$ (Twin) and $N_j = x_j = 2\lceil \frac{1}{2} q_j^{1/(k_1 - \delta)} \rceil$ (Goldbach) whenever both the $\delta_{\mathrm{corr}} \le 0$ and one-sided $P_3$ hypotheses hold along those scales $x_j$ and $\limsup_{j \to \infty} (L(1,\chi_j)\log q_j) < \frac{k_1 - \delta}{k_1}\Theta_q(\rho_3)$ where $\Theta_q(\rho_3) := k_1 \Theta_x(\rho_3)$.

*Proof.* By Section 1, discarding primes $p' \le x^{1/3}$, non-squarefree rough integers, $n \le x^{99/100}$, and (on the Twin side) the at most two boundary elements $n \in (x, x + 2]$ incurs total error $O_{k_1, c}(x^{1/3} + x^{1-k_1} + x^{99/100} + 1) = o(\Pi(x))$. On the retained set of rough squarefree $n \in \mathcal{B}(x) \cap (x^{99/100}, x]$, because $\frac{1 - \chi(n)}{2} \in \{0, \frac{1}{2}, 1\}$ satisfies $0 \le \frac{1 - \chi(n)}{2} \le 1$ pointwise for every $n$:
- on rough squarefree $\Omega(n) \ge 4$: $W_c(n) \le 0$ and $\frac{1 - \chi(n)}{2} \ge 0 \implies W_c(n)\frac{1 - \chi(n)}{2} \le 0$;
- on $P_1 \cap (x^{1/3}, x]$: $W_c(p)\frac{1 - \chi(p)}{2} \le 1$;
- on rough squarefree $P_3 \cap (x^{99/100}, x]$: $W_c(n) \ge 0$ and $\frac{1 - \chi(n)}{2} \le 1 \implies W_c(n)\frac{1 - \chi(n)}{2} \le W_c(n)$ pointwise;
- on rough squarefree $P_2 \cap (x^{99/100}, x]$: Lemma 2.1 bounds $\sum W_c(n)\frac{1 - \chi(n)}{2} \le \Pi(x)(\mathcal{K}(W_c)L(1,\chi)\log x + o(1))$.

Combining these four pieces with the identity $\sum_{n \in \mathcal{B}} W_c(n)\frac{1 - \chi(n)}{2} = \frac{1}{2}\sum W_c(n) - \frac{1}{2}\sum W_c(n)\chi(n)$ and dividing by $\Pi(x)$ proves the theorem verbatim. $\square$

### Certified Route A+B Fusion Table (`scale=2`, ZERO $P_2$ Conjecture!)

| Case | $\rho_3$ | Weight | $L(W_c) \ge$ | $H_3^{\mathrm{hi}} \le$ | $M_{\mathrm{Liou}} \ge$ | $\mathcal{K}_{\mathrm{exact}} \le$ | $\Theta_x(\rho_3) \ge$ | $\Theta_q(\rho_3) \ge$ | $\varepsilon_*(\rho_3) \ge$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| **Twin (Pasc+FG)** | $1.0\times$ HL | `w_c5=1/8` | $2.502007$ | $0.395982$ | **$0.855022$** | $20.137482$ | **$0.042459$** | **$0.003723$** | **$0.013347$** |
| | $1.5\times$ HL | `w_c5=0` | $2.351835$ | $0.342144$ | $0.662702$ | $19.895155$ | $0.033309$ | $0.002921$ | $0.010482$ |
| | $2.0\times$ HL | `w_c5=0` | $2.351835$ | $0.342144$ | $0.491630$ | $19.895155$ | $0.024711$ | $0.002167$ | $0.007776$ |
| | $2.5\times$ HL | `w_c5=0` | $2.351835$ | $0.342144$ | $0.320558$ | $19.895155$ | $0.016112$ | $0.001413$ | $0.005070$ |
| **Twin (Pure $\frac{5}{8}$)** | $1.0\times$ HL | `w_tp` | $2.468912$ | $0.395913$ | **$0.838543$** | $20.195192$ | **$0.041521$** | **$0.003641$** | **$0.013048$** |
| | $1.5\times$ HL | `w_tp` | $2.468912$ | $0.395913$ | $0.640586$ | $20.195192$ | $0.031719$ | $0.002781$ | $0.009968$ |
| | $2.0\times$ HL | `w_c5=0` | $2.266043$ | $0.342144$ | $0.448734$ | $19.895155$ | $0.022554$ | $0.001978$ | $0.007098$ |
| | $2.5\times$ HL | `w_c5=0` | $2.266043$ | $0.342144$ | $0.277662$ | $19.895155$ | $0.013956$ | $0.001223$ | $0.004392$ |
| **Goldbach ($\frac{233}{384}$)** | $1.0\times$ HL | `w_c5=0` | $2.402735$ | $0.403551$ | **$0.797816$** | $20.704686$ | **$0.038533$** | **$0.003275$** | **$0.012181$** |
| | $1.5\times$ HL | `w_c5=0` | $2.402735$ | $0.403551$ | $0.596041$ | $20.704686$ | $0.028787$ | $0.002446$ | $0.009101$ |
| | $2.0\times$ HL | `w_c5=0` | $2.402735$ | $0.403551$ | $0.394266$ | $20.704686$ | $0.019042$ | $0.001618$ | $0.006020$ |
| | $2.5\times$ HL | `w_c5=0` | $2.402735$ | $0.403551$ | $0.192490$ | $20.704686$ | $0.009296$ | $0.000790$ | $0.002939$ |

*Highlights.* Dropping top-level Chen switching ($c_{12} = c_{13} = c_{14} = 0$) and replacing it with even a **coarse $1.5\times$ HL one-sided $P_3$ upper bound** already **exceeds unconditional Chen's Siegel-zero threshold** across all three regimes (Twin FG: `0.033309 > 0.032711`; Twin Pure: `0.031719 > 0.030506`; Goldbach: `0.028787 > 0.025887`), while at $\rho_3 = 1.0\times$ HL it lifts $\Theta_x$ by **$+29.8\%$** (Twin FG), **$+36.1\%$** (Twin Pure), and **$+48.8\%$** (Goldbach) — all with **zero $P_2$ conjecture**!

---

## 6. Reproducibility & Verification Checklist

- **Certifier**: `certify_route_ab_fusion_exact_Q.py`
- **AST Purity**: `0` float literals, `0` `float` references, `0` `assert` statements, `0` `ast.Div` (`/`), stdlib imports `['fractions', 'sys', 'time']`.
- **Commands**:
  - `python -B -W error -O certify_route_ab_fusion_exact_Q.py --scale 1` (exits `0`, all certificates pass).
  - `python -B -W error -O certify_route_ab_fusion_exact_Q.py` (default `scale=2`, exits `0`, reproduces every single table entry in Sections 1–5 above with outward rounding).
