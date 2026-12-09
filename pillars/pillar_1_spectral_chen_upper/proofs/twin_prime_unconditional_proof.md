# Complete Analytic Proof Closure for the Unconditional Twin Prime Upper Bound $\pi_2(x) \le (3.196082 + o(1))\,\Pi_2(x)$

This document supplies the complete analytic proof bridging the pure exact-$\mathbb{Q}$ certified sieve expression in [`certify_twin_upper_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_upper_exact_Q.py) to the unconditional twin prime upper bound strictly below Alexandru Pascadi's record $3.20254$ (`arXiv:2505.00653v2`, Corollary 1.4 / §5.2). All findings from the three rounds of Codex CLI hostile audits ([`steps/1075/output.txt`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/.system_generated/steps/1075/output.txt), [`steps/1138/output.txt`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/.system_generated/steps/1138/output.txt), [`steps/1165/output.txt`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/.system_generated/steps/1165/output.txt), and the Round 3 acceptance [`steps/1208/output.txt`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/.system_generated/steps/1208/output.txt), including its 4 minor polish notes) have been incorporated in full.

---

## 1. Main Theorem and Parameter Hierarchy (Closing M1–M2)

Let $\pi_2(x) := \#\{p \le x : p \text{ and } p+2 \text{ are prime}\}$ and
$$
\Pi_2(x) := \frac{2 C_2 x}{(\log x)^2}, \qquad C_2 := \prod_{p > 2} \frac{p(p-2)}{(p-1)^2}.
$$
Discard $p = 2$ at cost $O(1)$ and set $\mathcal{A} := \{p + 2 : 2 < p \le x\}$ (so every element of $\mathcal{A}$ is odd, and $|\mathcal{A}| = \pi(x) - 1 = \pi(x) + O(1)$). Let $\mathcal{P} := \{p > 2\}$, $P(z) := \prod_{2 < p < z} p$, $V(z) := \prod_{2 < p < z} \bigl(1 - \frac{1}{p - 1}\bigr) \sim \frac{2 C_2 e^{-\gamma}}{\log z}$ (by Mertens' theorem, matching $\mathfrak{S}_2 = 2 C_2$), and $S(\mathcal{E}, z) := \sum_{n \in \mathcal{E}} \mathbf{1}_{(n, P(z)) = 1}$ for any finite multiset $\mathcal{E}$ of positive integers.

**Theorem 1 (Unconditional Twin Prime Upper Bound).** *As $x \to \infty$,*
$$
\pi_2(x) \;\le\; \left(\frac{28462261525061497}{8905362089949085} + o(1)\right)\Pi_2(x) \;<\; \bigl(3.196082 + o(1)\bigr)\Pi_2(x).
$$
*In particular, $\limsup_{x\to\infty} \pi_2(x)/\Pi_2(x) \le 3.196082 < 3.20 < 3.20254$. The proof uses neither Wu's Lemma 4.2 nor Wu's iteration table $H_{4/7}^{\mathrm{Wu}}$, and uses only pure 3-step sieving on switched multisets.*

### 1.1 Exact Parameter Hierarchy and Quantifier Order (M1–M2)

We strictly separate the fixed rational certification geometry from the arbitrarily small analytic proof parameters:

1. **Fixed physical sieve parameters and certification mesh (independent of $x$ and $\rho$):**
   $$
   \eta := \frac{1}{100}, \qquad z_0 := \frac{135}{1000}, \quad z_1 := \frac{170}{1000}, \quad z_2 := \frac{199}{1000}, \quad z_3 := \frac{249}{1000}, \quad z_4 := \frac{270}{1000}.
   $$
   For $j \in \{0, 1, 2, 3\}$, we write $J_j := [z_j, z_{j+1})$ for the **exponent intervals** and $I_j := [x^{z_j}, x^{z_{j+1}})$ for the corresponding **prime intervals**.
   Let $\mathcal{M}_{\mathrm{cert}}$ denote the finite rational box decomposition of [`certify_twin_upper_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_upper_exact_Q.py) at `grid_scale=3` (resp. `grid_scale=2`), with fixed **computational margin**
   $$
   \delta_{\mathrm{comp}} := 10^{-5}, \qquad m_2 := 2\delta_{\mathrm{comp}} = 2\times 10^{-5}, \qquad \varepsilon_{\mathrm{comp}} := 10\delta_{\mathrm{comp}} = 10^{-4}.
   $$
   Each 3D certification box $B \subset \mathcal{M}_{\mathrm{cert}}$ carries a fixed certified rational witness $\theta_{\mathrm{wit}}(B) \in [\frac{1}{2}, \frac{5}{8}]$ and effective distribution exponent $D_3^{\mathrm{box}}(B) := \theta_{\mathrm{wit}}(B) - \varepsilon_{\mathrm{comp}}$, and each accepted 4D $\Delta_4$-sub-box $B' \subset B \times [\eta, v_a]$ carries a fixed certified witness $\theta_{\mathrm{wit},4}(B') \in [\frac{1}{2}, \frac{5}{8}]$ and effective exponent $D_4^{\mathrm{box}}(B') := \theta_{\mathrm{wit},4}(B') - \varepsilon_{\mathrm{comp}} \ge D_3^{\mathrm{box}}(B)$.

2. **Proof parameters (strictly smaller than $\delta_{\mathrm{comp}}$, resolving M1):**
   Fix a proof parameter $\delta_*$ satisfying
   $$
   0 < \delta_* < \frac{\delta_{\mathrm{comp}}}{10} = 10^{-6},
   $$
   sufficiently small so that Pascadi's Lemmas 5.6–5.8 (`0 < \delta < 10^{-5}`) hold with $\delta = \delta_*$, and set the Proposition 4.4 parameter
   $$
   \varepsilon_{\mathrm{P44}} := \frac{\delta_*}{50}.
   $$
   Then $15\varepsilon_{\mathrm{P44}} = 0.3\,\delta_*$ and $40\varepsilon_{\mathrm{P44}} = 0.8\,\delta_*$, leaving a $0.2\,\delta_*$ power-saving cushion in Pascadi's `(4.15)` for smooth factors and polylogarithmic scale shifts. Throughout the proof, the critical Type II range is $N \in [x^{2\delta_*}, x^{1/3+\delta_*}]$.

3. **Independently refinable auxiliary sieve/localization parameter $\rho > 0$ (resolving M2):**
   For any $\rho \in (0, \delta_* / 100)$ (taken arbitrarily small, completely independent of $\eta$, $\delta_{\mathrm{comp}}$, $\delta_*$, and $\mathcal{M}_{\mathrm{cert}}$), we use $\rho$ as the auxiliary parameter in Iwaniec's well-factorable linear sieve (with mesh step $\tau := \rho^9$, base level $L$ defined in Lemma 3.2, smooth cutoff $u_0 := L^{\rho^2}$, and smooth level $L^\rho \le x^\rho$). In particular, $2\rho + 20\tau < 0.03\,\delta_*$, and since every active cofactor base level satisfies $L \ge x^{\eta/2}$ (so $u_0 \ge x^{\eta\rho^2/2}$) while every sifting limit satisfies $z \ge x^\eta$, we have $u_0 < z$ uniformly for all $0 < \rho < \delta_*/100$.

4. **Order of limits:**
   Holding $\eta, z_0, \dots, z_4, \delta_{\mathrm{comp}}, \mathcal{M}_{\mathrm{cert}}, \delta_*$ fixed, we prove for every sufficiently small $\rho \in (0, \delta_*/100)$ that
   $$
   \pi_2(x) \;\le\; \bigl(C_{\mathrm{cert}} + e(\rho) + o_{\rho}(1)\bigr)\,\Pi_2(x) \qquad (x \to \infty),
   $$
   where $C_{\mathrm{cert}} = \frac{28462261525061497}{8905362089949085}$ is the exact rational output of `certify_twin_upper_exact_Q.py` (`grid_scale=3`) and $e(\rho) = O(\rho)$ depends only on $\rho$ (from the $O(\rho)$ main-term error in Iwaniec's linear sieve and $O(\tau)$ bad-prefix/freezing errors). Taking $\limsup_{x\to\infty}$ first gives $\limsup_{x\to\infty} \pi_2(x)/\Pi_2(x) \le C_{\mathrm{cert}} + e(\rho)$; then letting $\rho \to 0^+$ yields Theorem 1.

---

## 2. Imported Published and arXiv Inputs

We rely on the following standard external results:

1. **Pascadi (`arXiv:2505.00653v2`, Definition 4.3 & Proposition 4.4):**
   For any fixed $a \in \mathbb{Z}\setminus\{0\}$, $A, \varepsilon > 0$, and $M, N, x, Q_1, Q_2, Q_3 \gg 1$ with $MN \asymp x$ and
   $$
   Q_1 \le \frac{N}{x^\varepsilon}, \qquad N^2 Q_2 Q_3^2 \le x^{1 - 15\varepsilon}, \qquad N^2 Q_2^5 Q_3^2 \le x^{2 - 40\varepsilon},
   \tag{4.15}
   $$
   if $(\alpha_n)_{n\sim N}, (\beta_m)_{m\sim M}$ are $1$-bounded complex sequences such that $(\alpha_n)$ is supported on $P^-(n) \ge z_{\mathrm{SW}} := x^{1/(\log\log x)^3}$ and satisfies the Siegel–Walfisz condition
   $$
   \sum_{\substack{n\sim N \\ (n, d) = 1}} \alpha_n \left(\mathbf{1}_{n \equiv b \pmod q} - \frac{\mathbf{1}_{(n, q)=1}}{\varphi(q)}\right) \ll_{A'} \tau(d)^{O(1)} \frac{N}{(\log N)^{A'}} \qquad \forall d, q \ge 1,\; (b,q)=1,\; A' > 1,
   \tag{Def. 4.3}
   $$
   then for any $1$-bounded complex sequences $(\gamma_{q_1}), (\lambda_{q_2}), (\nu_{q_3})$ supported on $(q_i, a) = 1$,
   $$
   \sum_{q_1 \sim Q_1} \gamma_{q_1} \sum_{q_2 \sim Q_2} \lambda_{q_2} \sum_{q_3 \sim Q_3} \nu_{q_3} \sum_{n\sim N} \alpha_n \sum_{m\sim M} \beta_m \left(\mathbf{1}_{mn \equiv a \pmod{q_1 q_2 q_3}} - \frac{\mathbf{1}_{(mn, q_1 q_2 q_3)=1}}{\varphi(q_1 q_2 q_3)}\right) \ll_{\varepsilon, A, a} \frac{x}{(\log x)^A}.
   $$
   We also cite Pascadi's elementary factorization lemmas: **Lemma 5.6** (two-factor greedy), **Lemma 5.7** (general criterion: $d_1 \le N x^{-\delta}$, $d_2 \in [x^v, x^u]$, $d_3 \le \max(1, x^{\vartheta-\delta}/(d_2 N))$ with $v = 2\vartheta - 1$, $u = (2-2\vartheta)/3$ implies `(5.3)`), and **Lemma 5.8** (three-factor greedy algorithm).

2. **Maynard II (`arXiv:2006.07088`; *Mem. Amer. Math. Soc.* 306(1543), 2025) and Classical Theorems:**
   - **Bombieri–Vinogradov theorem** (Maynard II `(1.1)`): for fixed $a \neq 0$ and any $c, A > 0$, $\sum_{\substack{d \le x^{1/2 - c} \\ (d, a) = 1}} |\pi(x; d, a) - \pi(x)/\varphi(d)| \ll_{a, c, A} x / (\log x)^A$.
   - **Heath–Brown identity** (Maynard II Lemma 5.3 in `2006.07088` / Lemma 4.3 in *Mem. AMS*) with $k_{\mathrm{HB}} = 3$: decomposes $\Lambda(n)\mathbf{1}_{P^-(n) \ge z_{\mathrm{SW}}}$ ($n \le 2x$) into $O((\log x)^6)$ dyadic multilinear sums with $M_1 M_2 M_3 N_1 N_2 N_3 \asymp x$, $M_i \le 2 x^{1/3}$, and (inherited from $P^-(n) \ge z_{\mathrm{SW}}$) $P^-(n_i), P^-(m_i) \ge z_{\mathrm{SW}}$.
   - **Type I Fundamental Lemma** (Maynard II Lemma 5.4 / *Mem. AMS* Lemma 4.4): for $q x^{\varepsilon'} \le t$ and $(b, q) = 1$, $\sum_{n \le t,\, n\equiv b\pmod q,\, P^-(n)\ge z_{\mathrm{SW}}} 1 = \frac{1}{\varphi(q)}\sum_{n\le t,\, P^-(n)\ge z_{\mathrm{SW}}} 1 + O_A(t / (q (\log x)^A))$.
   - **Type $I_2$ Divisor Estimate** (Maynard II Proposition 5.2 / *Mem. AMS* Proposition 4.2): for $N_1, N_2 \ge x^{3\varepsilon'}$, $N_1 N_2 M \asymp x$, $Q \le (x/M)^{2/3 - 3\varepsilon'}$, $|\alpha_m| \le \tau(m)^{B_0}$, and any interval $\mathcal{I} \subset [x, 2x]$,
     $$
     \sum_{\substack{q \sim Q \\ (q, a) = 1}} \left| \sum_{\substack{n_1 \sim N_1,\; n_2 \sim N_2 \\ P^-(n_i) \ge z_{\mathrm{SW}}}} \sum_{\substack{m \sim M \\ m n_1 n_2 \in \mathcal{I}}} \alpha_m \left(\mathbf{1}_{m n_1 n_2 \equiv a \pmod q} - \frac{\mathbf{1}_{(m n_1 n_2, q)=1}}{\varphi(q)}\right) \right| \ll_{A, B_0} \frac{x}{(\log x)^A},
     $$
     and likewise with a factor $\log n_1$.
   - **Shiu's divisor bound** (Maynard II Lemma 6.1): for $|b| < x - y$ and $y \ge q x^{\varepsilon'}$, $\sum_{x-y \le n \le x,\, n \equiv a \pmod q} \tau(n)^C \tau(n-b)^C \ll \frac{y}{q}(\tau(q)\log x)^{O_C(1)}$.

3. **Iwaniec's Well-Factorable Linear Sieve** (Friedlander–Iwaniec, *Opera de Cribro*, Ch. 12.7, Proposition 12.18 & Theorem 12.20; Lichtman `arXiv:2109.02851`, Theorem 2.10 & §5 `(5.6)`, `(5.10)`–`(5.18)`):
   Let $\mathcal{E}$ be a finite multiset of positive integers, $b \ge 1$ an odd squarefree prefix with all prime factors $\ge z$, and define the density $g(m) := 1/\varphi(m)$ on squarefree odd integers $m \mid P(z)$ (note $(m, 2b) = 1$, so $g$ satisfies the dimension-one product condition $V(w)/V(z) = \prod_{w \le p < z}(1 - g(p))^{-1} = \frac{\log z}{\log w}(1 + O(\frac{1}{\log w}))$ for all $2 \le w \le z$, with absolute implied constant!). Choose main mass $X_b := X_{\mathcal{E}} / \varphi(b)$ and define the remainder on $\mathcal{E}_b$ centered at $X_b$:
   $$
   r_{\mathcal{E}, b}(m) \;:=\; |\mathcal{E}_{b m}| - g(m) X_b \;=\; |\mathcal{E}_{b m}| - \frac{X_{\mathcal{E}}}{\varphi(b m)} \;=\; r_{\mathcal{E}}(b m) \qquad (m \mid P(z)).
   $$
   For each fixed sufficiently small auxiliary parameter $\rho > 0$ (with $\tau := \rho^9$), each sufficiently large base level $L \ge L_0(\rho)$ (note $L \ge x^\eta \to \infty$ uniformly in every application below as $x \to \infty$) with $u_0 := L^{\rho^2} < z \le L$, and sieve ratio $s_L := \frac{\log L}{\log z}$, Iwaniec's construction gives
   $$
   S(\mathcal{E}_b, z) \;\le\; X_b V(z)\bigl(F(s_L) + O(\rho)\bigr) + \mathcal{R}_b^{+}(L, z; \rho) \quad (s_L \ge 1), \qquad
   S(\mathcal{E}_b, z) \;\ge\; X_b V(z)\bigl(f(s_L) + O(\rho)\bigr) + \mathcal{R}_b^{-}(L, z; \rho) \quad (s_L \ge 2),
   \tag{2.1}
   $$
   where the implied constants in $O(\rho)$ depend only on the dimension-one product constant (hence are absolute for $g(p) = 1/(p-1)$). Defining the half-open **clipped cofactor intervals**
   $$
   \mathcal{I}_{\mathrm{cof}}(Q, z) \;:=\; \bigl[Q,\; \min(Q^{1+\tau},\, z)\bigr)
   $$
   for each point $Q$ of the geometric mesh $\{u_0^{(1+\tau)^i} : i \ge 0,\; u_0^{(1+\tau)^i} < z\}$ (so that $\{\mathcal{I}_{\mathrm{cof}}(Q, z)\}$ is an exact pairwise-disjoint partition of $[u_0, z)$, retaining every endpoint prime including $u_0$ while strictly excluding $z$ and matching $P(z)/P(u_0) = \prod_{u_0 \le p < z} p$), the signed remainder $\mathcal{R}_b^{\varsigma}(L, z; \rho)$ ($\varsigma \in \{+, -\}$) is explicitly the **labelled prime-tuple sum** (Lichtman `(5.10)`–`(5.11)` & `(5.17)`, Friedlander–Iwaniec Prop. 12.18):
   $$
   \mathcal{R}_b^{\varsigma}(L, z; \rho) \;=\; \sum_{0 \le s \le \rho^{-2}} \sum_{\vec{Q} \in \mathbf{D}_s^{\varsigma}(L; \tau)} \frac{(-1)^s}{\gamma(\vec{Q})} \sum_{\substack{q_1, \dots, q_s \text{ distinct primes} \\ q_j \in \mathcal{I}_{\mathrm{cof}}(Q_j, z)}} \sum_{\substack{c \mid P(u_0) \\ c \le L^\rho}} \lambda_{\mathrm{smooth}}^{(s, \varsigma)}(c)\, r_{\mathcal{E}}(b\, q_1 \cdots q_s c).
   \tag{2.2}
   $$
   Here:
   - Each $Q_j$ runs over the geometric mesh $\{u_0^{(1+\tau)^i} : i \ge 0\}$ with $z > Q_1 \ge \dots \ge Q_s \ge u_0 = L^{\rho^2}$, and every $q_j \in \mathcal{I}_{\mathrm{cof}}(Q_j, z)$ satisfies $Q_j \le q_j < \min(Q_j^{1+\tau}, z)$.
   - $\mathbf{D}_s^{\varsigma}(L; \tau)$ denotes Iwaniec's parity-dependent mesh support at base level $L$: for $\varsigma = +$, $Q_1 \cdots Q_{m-1} Q_m^3 \le L$ for odd $m \le s$ when $s$ is even, and $Q_1 \cdots Q_{m-1} Q_m^3 \le L^{1/(1+\tau)}$ for odd $m \le s$ when $s$ is odd; for $\varsigma = -$ (where $s_L = \log L / \log z \ge 2$, so $Q_1 < z \le L^{1/2}$ holds automatically), $Q_1 \cdots Q_{m-1} Q_m^3 \le L$ for even $m \le s$ when $s$ is odd, and $Q_1 \cdots Q_{m-1} Q_m^3 \le L^{1/(1+\tau)}$ for even $m \le s$ when $s$ is even (note that $Q_j \le q_j < Q_j^{1+\tau}$ preserves both parity implications identically). Crucially, in **both** parities and **both** signs $\varsigma \in \{+, -\}$, every vector $\vec{Q} \in \mathbf{D}_s^{\varsigma}(L; \tau)$ satisfies the uncontracted well-factorable bound
     $$
     \mathbf{D}_s^{\varsigma}(L; \tau) \;\subset\; \mathbf{D}_s^{\mathrm{well}}(L) \qquad \bigl(Q_1 \cdots Q_{j-1} Q_j^2 \le L \;\; \forall\, 1 \le j \le s\bigr).
     \tag{2.3}
     $$
   - $\gamma(\vec{Q}) = k_1! \cdots k_\ell!$ is the multiplicity product of equal coordinates of $\vec{Q}$; dividing the **labelled** tuple sum over distinct primes $(q_1, \dots, q_s)$ by $\gamma(\vec{Q})$ **once** counts each unordered squarefree product $m' = q_1 \cdots q_s$ with exact weight $1$.
   - $\lambda_{\mathrm{smooth}}^{(s, \varsigma)}(c)$ is the Fundamental-Lemma $\beta$-sieve weight of level $L^\rho$ on squarefree $c \mid P(u_0)$ (normalized by $\lambda_{\mathrm{smooth}}^{(s, \varsigma)}(1) = 1$, with $|\lambda_{\mathrm{smooth}}^{(s, \varsigma)}(c)| \le 1$), chosen as an **upper** (resp. **lower**) sieve weight when $\varsigma = +$ and $s$ is even (resp. odd), and as a **lower** (resp. **upper**) sieve weight when $\varsigma = -$ and $s$ is even (resp. odd). In particular, both signs carry `$+\mathcal{R}_b^{\varsigma}$` in `(2.1)` with coefficient $+1$ at $s = 0, c = 1$, and $\sum_{0 \le s \le \rho^{-2}} |\mathbf{D}_s^{\varsigma}(L; \tau)| \le \exp(\rho^{-3}) = O_\rho(1)$.

---

## 3. Proof of C1: 4-Prime Factorization and Box-Constant Cofactor Distribution

### Lemma 3.1 (Extended Endpoint Factorization in $\mathbf{D}_r^{\mathrm{well}}(D)$)

*Let $0 < \delta_* < \delta_{\mathrm{comp}} / 10$ (with $\delta_{\mathrm{comp}} = 10^{-5}$), $\vartheta \in [\frac{1}{2}, \frac{5}{8}]$, $v := 2\vartheta - 1$, $u := (2 - 2\vartheta)/3$, $N \in [x^{2\delta_*}, x^{1/3+\delta_*}]$, and $1 \le D \le x^{\vartheta - 2\delta_{\mathrm{comp}}}$. Let $\vec{T} = (T_1, \dots, T_r) \in \mathbf{D}_r^{\mathrm{well}}(D)$ be any vector of real numbers $T_1 \ge \dots \ge T_r \ge 1$ (written $T_i = x^{\alpha_i}$, so $\alpha_1 + \dots + \alpha_{j-1} + 2\alpha_j \le \vartheta - 2\delta_{\mathrm{comp}}$ for all $1 \le j \le r$). Suppose one of the following holds:*

- **(0) Low-level 2-factor case:** *$\vartheta = \frac{1}{2}$ (any $r \ge 0$, including $r \in \{0, 1, 2\}$).*
- **(1) One-variable case:** *$r \ge 1$ and $\vartheta \le \vartheta(\alpha_1) := \min\bigl(\frac{1+\alpha_1}{2}, \frac{2-3\alpha_1}{2}\bigr)$.*
- **(3) Three-variable case:** *$r \ge 3$, $\alpha_1 \le \frac{1}{4}$, and $\vartheta$ is achieved by one of the 8 branches of Pascadi's `(5.8)` evaluated with margin $2\delta_{\mathrm{comp}}$ at $(\alpha_1, \alpha_2, \alpha_3)$.*
- **(4) Four-variable case:** *$r \ge 4$, $\alpha_1 \le \frac{1}{4}$, and one of the following 16 conditions holds at $(\alpha_1, \alpha_2, \alpha_3, \alpha_4)$:*
  - **Branch A (8 direct subsets):** *There exists $S \subset \{1, 2, 3, 4\}$ with $4 \in S$ such that $\vartheta \le \vartheta(\sum_{i \in S} \alpha_i)$, and letting $\{1, 2, 3, 4\}\setminus S = \{o_1 < \dots < o_m\}$ ($m \le 3$),*
    $$
    \sum_{i \in S} \alpha_i + \sum_{\ell < j} \alpha_{o_\ell} + 2\alpha_{o_j} \;\le\; \vartheta - 2\delta_{\mathrm{comp}} \qquad \forall\, 1 \le j \le m.
    $$
  - **Branch B (8 Lemma 5.8 peelings from index 4):** *There exists $S \subset \{1, 2, 3\}$ (possibly $S = \varnothing$) such that (i) $\vartheta \le \frac{5 - 3\alpha_4}{8}$ ($\alpha_4 \le u - v$), (ii) $\sum_{i \in S} \alpha_i \le v = 2\vartheta - 1$, and (iii) letting $\{1, 2, 3\}\setminus S = \{o_1 < \dots < o_m\}$,*
    $$
    \sum_{\ell < j} \alpha_{o_\ell} + 2\alpha_{o_j} \;\le\; 1 - \vartheta - 2\delta_{\mathrm{comp}} \qquad \forall\, 1 \le j \le m.
    $$

*Then there exists a partition $\{1, \dots, r\} = I_1 \sqcup I_2 \sqcup I_3$ (depending only on $\vec{T}$ and $N$) such that $Q_a := \prod_{i \in I_a} T_i$ ($a = 1, 2, 3$) satisfy Pascadi's `(5.3)` with margin $\delta_*$:*
$$
Q_1 \le N x^{-\delta_*}, \qquad N^2 Q_2 Q_3^2 \le x^{1 - \delta_*}, \qquad N^2 Q_2^5 Q_3^2 \le x^{2 - \delta_*}.
\tag{3.1}
$$

*Proof.* Primality is never used in Pascadi's Lemmas 5.6–5.8 and Proposition 5.9: only $T_1 \ge \dots \ge T_r \ge 1$ and $T_1 \cdots T_{j-1} T_j^2 \le D$ are used, and the greedy algorithms assign each index $i \in \{1, \dots, r\}$ to one of $I_1, I_2, I_3$. Since $0 < \delta_* < \delta_{\mathrm{comp}}/10$, we have $D_1 := N x^{-\delta_*} \ge x^{\delta_*} \ge 1$ on all $N \in [x^{2\delta_*}, x^{1/3+\delta_*}]$, and every margin $2\delta_{\mathrm{comp}}$ strictly dominates $2\delta_*$.
- **Case (0):** Set $D_1 := N x^{-\delta_*}$, $D_3 := x^{1/2-\delta_*}/N$. Then $D_1 \ge x^{\delta_*} \ge 1$, $D_3 \ge x^{1/6 - 2\delta_*} \ge 1$, and $D_1 D_3 = x^{1/2 - 2\delta_*} > D$. Starting from $I_1 = I_2 = I_3 = \varnothing$, greedily assign $j = 1, \dots, r$ into $I_1$ or $I_3$ using $T_j^2 \le D/(T_1 \cdots T_{j-1}) \le (D_1/Q_1)(D_3/Q_3)$. Then $Q_2 = 1$, $Q_1 \le D_1$, and $N^2 Q_2 Q_3^2 = N^2 Q_2^5 Q_3^2 \le N^2 D_3^2 = x^{1 - 2\delta_*} \le x^{1 - \delta_*}$.
- **Cases (1) and (3):** Identical to Pascadi's Proposition 5.5 (Lemmas 5.6–5.8 and Prop. 5.9 with $\delta = \delta_*$). In Case (1) with $r \in \{1, 2\}$, $Q_2 = T_1 \in [x^v, x^u]$, and if $r = 2$ then $T_1 T_2^2 \le D \le D_1 T_1 D_3 \implies T_2^2 \le D_1 D_3$ places index $2$ into $I_1$ or $I_3$.
- **Case (4), Branch A:** Set $I_2 := S$ (so $Q_2 \in [x^v, x^u]$), $D_1 := N x^{-\delta_*}$, $D_3 := \max(1, x^{\vartheta-\delta_*}/(N Q_2))$. Then $D_1, D_3 \ge 1$ and $D_1 D_3 \ge x^{\vartheta - 2\delta_*}/Q_2$. Greedily assign $o_1, \dots, o_m$ into $I_1, I_3$ via $T_{o_j}^2 \le x^{\vartheta - 2\delta_{\mathrm{comp}}}/(Q_2 \prod_{\ell < j} T_{o_\ell}) < (D_1/Q_1)(D_3/Q_3)$, and then assign $k = 5, \dots, r$ greedily into $I_1, I_3$ via $T_k^2 \le D/(T_1 \cdots T_{k-1}) \le (D_1/Q_1)(D_3/Q_3)$. Pascadi's Lemma 5.7 (invoking Lemma 5.6 to repartition all indices when $D_3 = 1$, which implies $N \ge x^{\vartheta - u - \delta_*}$) gives `(3.1)`.
- **Case (4), Branch B:** Set $D_1 := N x^{-\delta_*}$, $D_2 := x^v$, $D_3 := x^{1-\vartheta-\delta_*}/N$. Since $\vartheta \in [\frac{1}{2}, \frac{5}{8}]$ and $N \le x^{1/3+\delta_*}$, we have $D_1, D_2, D_3 \ge 1$, $D_1 D_3 = x^{1-\vartheta-2\delta_*}$, and $D_1 D_2 D_3 = x^{\vartheta-2\delta_*} \ge D$. Start with $I_2 := S$ ($Q_2 \le D_2$) and greedily assign $o_1, \dots, o_m$ into $I_1, I_3$ via (iii). Run the Lemma 5.8 greedy loop for $j = 4, \dots, r$: if all indices fit, $N^2 Q_2 Q_3^2 \le x^{1-2\delta_*}$ and $N^2 Q_2^5 Q_3^2 \le x^{8\vartheta - 3 - 2\delta_*} \le x^{2-2\delta_*}$; if the loop first sticks at $j \in \{4, \dots, r\}$, then $Q_a T_j > D_a$ ($a = 1, 2, 3$), so $Q_2' := Q_2 T_j \in (D_2, D_2 T_4] \subset [x^v, x^u]$, $D_1 Q_2' Q_3 < (Q_1 T_j) Q_2 Q_3 T_j = T_1 \cdots T_{j-1} T_j^2 \le D \le D_1 D_2 D_3 \implies Q_3 \le D_3' := D_2 D_3 / Q_2'$, and every remaining $k > j$ (if any) fits greedily into $I_1, I_3$ via $T_k^2 \le (D_1/Q_1)(D_3'/Q_3)$. Lemma 5.7 completes the proof. $\square$

---

### Lemma 3.2 (Clipped Labelled Convolution of Iwaniec Cofactor Weights and Non-Squarefree Diagonal)

*Fix $k \in \{0, 1, 2, 3, 4\}$ and a certification box $B \subset \mathcal{M}_{\mathrm{cert}}$ with certified witness $\theta_{\mathrm{wit}} \in [\frac{1}{2}, \frac{5}{8}]$ and effective exponent $D_{\mathrm{eff}} := \theta_{\mathrm{wit}} - 10\delta_{\mathrm{comp}}$ (for $k = 0$ and for switched $k = 1$ with $t_1 \le z_2$, take $\theta_{\mathrm{wit}} = \frac{1}{2}$; for $k = 2$ on $B_3(z_0)$ with $t_1 \in [z_3, z_4]$, take $\theta_{\mathrm{wit}} = \min(\vartheta(t_a), \vartheta(t_b))$). Fix $0 < \rho < \delta_* / 100$ with $\tau := \rho^9$, and let $(P_1, \dots, P_k)$ be a strictly decreasing mesh vector ($P_1 > \dots > P_k \ge x^\eta$) whose closed interval box $\prod_{i=1}^k [P_i, P_i^{1+\tau}]$ lies strictly inside $B$ and satisfies $(P_1 \cdots P_{j-1} P_j^2)^{1+\tau} \le x^{D_{\mathrm{eff}} + 3\tau}$ for all $1 \le j \le k$.*

*Let $z \ge x^\eta$ satisfy $z \le P_k$ (if $k \ge 1$) or $z = x^\eta$ (if $k = 0$). Define the box-constant Iwaniec base level*
$$
L \;:=\; \frac{x^{D_{\mathrm{eff}} + 2\tau}}{(P_1 \cdots P_k)^{1+\tau}},
\tag{3.2}
$$
*and assume $\frac{\log L}{\log x} \ge \eta = \frac{1}{100}$ (verified on every active cell below, since $D_{\mathrm{eff}} - \sum_{i=1}^k t_i \ge \eta$ on all active cells). Note that for every $b = p_1 \cdots p_k$ with $p_i \in (P_i, P_i^{1+\tau}]$ (with empty products $b = \prod_{i=1}^0 P_i = 1$ when $k = 0$), since $b \ge P_1 \cdots P_k$ and $(P_1 \cdots P_k)^\tau \le x^\tau$, we have $L = \frac{x^{D_{\mathrm{eff}} + 2\tau}}{(P_1 \cdots P_k)^{1+\tau}} \ge \frac{x^{D_{\mathrm{eff}} + \tau}}{b} > \frac{x^{D_{\mathrm{eff}}}}{b}$; hence $s_L := \frac{\log L}{\log z} > \frac{\log(x^{D_{\mathrm{eff}}}/b)}{\log z} =: s$, which simultaneously strengthens both sieve bounds ($F(s_L) \le F(s)$ and $f(s_L) \ge f(s)$) with zero main-term displacement! Moreover, $u_0 := L^{\rho^2} \in [x^{\eta\rho^2}, x^{\rho^2}] \subset [x^{0.01\rho^2}, z)$. For each sign $\varsigma \in \{+, -\}$, each $0 \le s \le \rho^{-2}$, and each $\vec{Q} = (Q_1, \dots, Q_s) \in \mathbf{D}_s^{\varsigma}(L; \tau)$ (with $z > Q_1 \ge \dots \ge Q_s \ge u_0$), define the **clipped labelled convolution** on $\vec{R} := (P_1, \dots, P_k, Q_1, \dots, Q_s)$ ($r = k + s$):*
$$
\widetilde{\mu}_{\vec{R}, z}(d) \;:=\; \Bigl(\mathop{*}_{i=1}^{k} \mathbf{1}_{\{p \text{ prime},\; P_i < p \le P_i^{1+\tau}\}}\Bigr) * \Bigl(\mathop{*}_{j=1}^{s} \mathbf{1}_{\{q \text{ prime},\; q \in \mathcal{I}_{\mathrm{cof}}(Q_j, z)\}}\Bigr)(d), \qquad
w_{\vec{R}, z}^{(s, \varsigma)} \;:=\; \frac{1}{\gamma(\vec{Q})} \left(\widetilde{\mu}_{\vec{R}, z} * \lambda_{\mathrm{smooth}}^{(s, \varsigma)}\right).
\tag{3.3}
$$
*Then:*
1. *(Exact agreement with `(2.2)` on squarefree moduli.) For every $b = p_1 \cdots p_k$ ($P_i < p_i \le P_i^{1+\tau}$ primes) and every squarefree $m \mid P(z)$, summing the `(2.2)` remainder for $\vec{Q}$ over $b$ gives*
   $$
   \sum_{\substack{b = p_1 \cdots p_k \\ P_i < p_i \le P_i^{1+\tau}}} \frac{1}{\gamma(\vec{Q})} \sum_{\substack{q_1, \dots, q_s \text{ distinct primes} \\ q_j \in \mathcal{I}_{\mathrm{cof}}(Q_j, z)}} \sum_{\substack{c \mid P(u_0) \\ c \le L^\rho}} \lambda_{\mathrm{smooth}}^{(s, \varsigma)}(c)\, r_{\mathcal{E}}(b\, q_1 \cdots q_s c)
   \;=\; \sum_{\substack{d \ge 1 \\ \mu^2(d) = 1}} w_{\vec{R}, z}^{(s, \varsigma)}(d)\, r_{\mathcal{E}}(d).
   \tag{3.4}
   $$
2. *(Power-saving non-squarefree diagonal.) Every non-squarefree $d \in \mathrm{supp}(w_{\vec{R}, z}^{(s, \varsigma)})$ satisfies $q^2 \mid d$ for some prime $q \ge u_0 \ge x^{0.01\rho^2}$ and $d \le x^{0.63}$. Hence for any $O(1)$-multiplicity sequence $(a_n)_{n \le 2x}$ and shift $a \neq 0$,*
   $$
   \sum_{\substack{d \ge 1 \\ \mu^2(d) = 0}} |w_{\vec{R}, z}^{(s, \varsigma)}(d)| \left(\sum_{\substack{n \le 2x \\ n \equiv a \pmod d}} a_n + \frac{1}{\varphi(d)} \sum_{n \le 2x} a_n\right) \;\ll_\rho\; x^{1 - 0.009\rho^2}.
   \tag{3.5}
   $$
3. *(Triple-convolution factorization satisfying `(4.15)`.) Let $T_i := P_i^{1+\tau}$ ($1 \le i \le k$) and $T_{k+j} := Q_j^{1+\tau}$ ($1 \le j \le s$) (valid ordered majorants of the clipped cofactor intervals $\mathcal{I}_{\mathrm{cof}}(Q_j, z) = [Q_j, \min(Q_j^{1+\tau}, z))$!). Then $\vec{T} = (T_1, \dots, T_r) \in \mathbf{D}_r^{\mathrm{well}}(x^{D_{\mathrm{eff}} + 3\tau}) \subset \mathbf{D}_r^{\mathrm{well}}(x^{\theta_{\mathrm{wit}} - 2\delta_{\mathrm{comp}}})$ satisfies Lemma 3.1 at $\vartheta = \theta_{\mathrm{wit}}$. Consequently, for every $N \in [x^{2\delta_*}, x^{1/3+\delta_*}]$, there exist $1$-bounded sequences $\gamma_1, \gamma_2, \gamma_3$ supported on odd integers in $[1, Q_1^{\mathrm{hi}}], [1, Q_2^{\mathrm{hi}}], [1, Q_3^{\mathrm{hi}} x^\rho]$ respectively, such that*
   $$
   w_{\vec{R}, z}^{(s, \varsigma)} \;=\; C_{\vec{R}, N} \cdot (\gamma_1 * \gamma_2 * \gamma_3), \qquad 0 < C_{\vec{R}, N} \le r! \le (4 + \rho^{-2})!,
   $$
   *and $(Q_1^{\mathrm{hi}}, Q_2^{\mathrm{hi}}, Q_3^{\mathrm{hi}} x^\rho)$ satisfies Pascadi's `(4.15)` at $\varepsilon_{\mathrm{P44}} = \delta_* / 50$ (and likewise at any scale $X \in [x(\log x)^{-K}, 2x]$ for all sufficiently large $x$).*

*Proof.*
(1) Because every cofactor slot in `(3.3)` explicitly enforces $u_0 \le q_j < z \le P_k < p_k < \dots < p_1$, the $k$ prefix intervals $(P_i, P_i^{1+\tau}]$ are pairwise disjoint from each other, from every clipped cofactor interval $\mathcal{I}_{\mathrm{cof}}(Q_j, z) = [Q_j, \min(Q_j^{1+\tau}, z))$, and from all primes dividing $c \mid P(u_0)$ (since every prime factor of $c$ is strictly $< u_0$ and $c$ is squarefree). Thus a tuple $(p_1, \dots, p_k, q_1, \dots, q_s, c)$ produces a squarefree product $d = p_1 \cdots p_k q_1 \cdots q_s c$ if and only if $q_1, \dots, q_s$ are pairwise distinct! Summing $\frac{1}{\gamma(\vec{Q})}\lambda_{\mathrm{smooth}}^{(s, \varsigma)}(c)\, r_{\mathcal{E}}(p_1 \cdots p_k q_1 \cdots q_s c)$ over all such labelled tuples with distinct $q_1, \dots, q_s$ is therefore **identically equal** to $\sum_{\mu^2(d)=1} w_{\vec{R}, z}^{(s, \varsigma)}(d)\, r_{\mathcal{E}}(d)$!

(2) By disjointness of $(P_i, P_i^{1+\tau}]$, $\mathcal{I}_{\mathrm{cof}}(Q_j, z) \subset [u_0, z)$, and $P(u_0)$, any non-squarefree $d \in \mathrm{supp}(w_{\vec{R}, z}^{(s, \varsigma)})$ has $q^2 \mid d$ for some prime $q \ge u_0 \ge x^{0.01\rho^2}$. Using $|w_{\vec{R}, z}^{(s, \varsigma)}(d)| \le r! = O_\rho(1)$, $\varphi(q^2 h) \ge \varphi(q^2)\varphi(h) = q(q-1)\varphi(h)$, and $\sum_{h \le H} 1/\varphi(h) \ll \log(2H)$:
$$
\sum_{\substack{d \le x^{0.63} \\ \mu^2(d) = 0}} |w_{\vec{R}, z}^{(s, \varsigma)}(d)| \left(\frac{2x}{d} + 1 + \frac{2x}{\varphi(d)}\right) \;\ll_\rho\; \sum_{q \ge u_0} \sum_{h \le x^{0.63}/q^2} \left(\frac{x}{q(q-1)\varphi(h)} + 1\right) \;\ll_\rho\; \frac{x \log x}{u_0} + x^{0.63} \;\ll_\rho\; x^{1 - 0.009\rho^2}.
$$

(3) For $1 \le j \le k$, $T_1 \cdots T_{j-1} T_j^2 \le x^{D_{\mathrm{eff}} + 3\tau}$ by hypothesis. For $m = k + j$ ($1 \le j \le s$), `(2.3)` gives $Q_1 \cdots Q_{j-1} Q_j^2 \le L$, so
$$
T_1 \cdots T_{k+j-1} T_{k+j}^2 = (P_1 \cdots P_k)^{1+\tau} (Q_1 \cdots Q_{j-1} Q_j^2)^{1+\tau} \le (P_1 \cdots P_k)^{1+\tau} L^{1+\tau} = x^{D_{\mathrm{eff}} + 2\tau} L^\tau \le x^{D_{\mathrm{eff}} + 3\tau}.
$$
Since $D_{\mathrm{eff}} + 3\tau = \theta_{\mathrm{wit}} - 10\delta_{\mathrm{comp}} + 3\rho^9 < \theta_{\mathrm{wit}} - 9\delta_{\mathrm{comp}} < \theta_{\mathrm{wit}} - 2\delta_{\mathrm{comp}}$ and $T_i = P_i^{1+\tau} \le x^{t_i^{\mathrm{box,hi}}}$ for $1 \le i \le k$, Lemma 3.1 produces a partition $\{1, \dots, r\} = I_1 \sqcup I_2 \sqcup I_3$ with $Q_a^{\mathrm{hi}} := \prod_{i\in I_a} T_i$ obeying `(3.1)`. Factoring the unrestricted labelled convolution `(3.3)` according to $I_1, I_2, I_3$ (absorbing $\lambda_{\mathrm{smooth}}^{(s, \varsigma)}$ into $I_3$, which preserves the $|I_3|!$ bound since $c \mid P(u_0)$ is coprime to all primes $\ge u_0$) and normalizing by $|I_a|!$ yields $1$-bounded sequences $\gamma_1, \gamma_2, \gamma_3$ on odd integers in $[1, Q_1^{\mathrm{hi}}], [1, Q_2^{\mathrm{hi}}], [1, Q_3^{\mathrm{hi}} x^\rho]$ (since every prime $\ge u_0 > 2$ and $c \mid P(u_0)$ is odd). With $\varepsilon_{\mathrm{P44}} = \delta_*/50$ and $\rho < \delta_*/100$, we have $Q_1^{\mathrm{hi}} \le N x^{-\delta_*} \le N x^{-\varepsilon_{\mathrm{P44}}}$, $N^2 Q_2^{\mathrm{hi}}(Q_3^{\mathrm{hi}} x^\rho)^2 \le x^{1 - 0.98\delta_*} < x^{1 - 15\varepsilon_{\mathrm{P44}}}$, and $N^2 (Q_2^{\mathrm{hi}})^5 (Q_3^{\mathrm{hi}} x^\rho)^2 \le x^{2 - 0.98\delta_*} < x^{2 - 40\varepsilon_{\mathrm{P44}}}$, with $0.18\delta_*$ slack absorbing any polylogarithmic scale factor $(x/X)^{O(1)} \le (\log x)^{O(K)}$. $\square$

---

### Theorem 3.3 (4-Prime Distribution Theorem for Primes with Box-Constant Cofactor Weights — Closes C1)

*Under the hypotheses of Lemma 3.2 (with $\mathcal{E} = \mathcal{A}$, $a = -2$, $\varsigma \in \{+, -\}$, $k \in \{0, 2, 3, 4\}$, or $k = 1$ with $t_1 \le z_2$), for any $A > 0$,*
$$
\sum_{\substack{b = p_1 \cdots p_k \\ P_i < p_i \le P_i^{1+\tau}}} \mathcal{R}_b^{\varsigma}(L, z; \rho) \;\ll_{\rho, \delta_*, A}\; \frac{x}{(\log x)^A}.
\tag{3.6}
$$
*(For $k = 1$ with $t_1 > z_2$, e.g. $B_3(z_0)$ where $2 t_1$ exceeds $1/2$, we use Bombieri–Vinogradov directly as in Lemma 3.4(3) below.)*

*Proof.* Expanding `(2.2)` into $O_\rho(1)$ vectors $\vec{Q} \in \mathbf{D}_s^{\varsigma}(L; \tau)$ and applying Lemma 3.2(1)–(2), it suffices to show for each fixed $\vec{R} = (P_1, \dots, P_k, Q_1, \dots, Q_s)$ that
$$
\sum_{\substack{d \le x^{0.63} \\ (d, 2) = 1}} w_{\vec{R}, z}^{(s, \varsigma)}(d) \left(\pi(x; d, -2) - \frac{\pi(x)}{\varphi(d)}\right) \;\ll_{\rho, \delta_*, A}\; \frac{x}{(\log x)^A}.
\tag{3.7}
$$
First pass from $\pi(x; d, -2)$ to $\Lambda(n)$ **after** summing over $d \le x^{0.63}$ (using $|w_{\vec{R}, z}^{(s, \varsigma)}(d)| \le r! = O_\rho(1)$):
- **Prime powers ($p^j \le x$, $j \ge 2$):** On the progression side, $\sum_{d \le x^{0.63}} |w| \sum_{p^j \le x,\, j\ge 2,\, p^j \equiv -2 \pmod d} \log p \ll_\rho (\log x) \sum_{p^j \le x,\, j\ge 2} \tau(p^j + 2) \ll_\rho x^{1/2 + o(1)}$; on the main-term side, $\sum_{d \le x^{0.63}} \frac{|w|}{\varphi(d)} \cdot O(\sqrt{x}) \ll_\rho x^{1/2}\log x$.
- **Small integers ($n \le x (\log x)^{-K_0}$, $K_0 := A + 10$):** On the progression side, $\sum_{d \le x^{0.63}} |w| \sum_{n \le x (\log x)^{-K_0},\, d \mid (n+2)} \Lambda(n) \ll_\rho (\log x) \sum_{n \le x (\log x)^{-K_0}} \tau(n+2) \ll_\rho x (\log x)^{-A-7}$; similarly on the main-term side.
- **Coprimality $(n, d) = 1$ in the main term:** Replacing $\sum_{n} \Lambda(n)$ by $\sum_{(n,d)=1} \Lambda(n)$ alters the sum by $O_\rho(\sum_{d \le x^{0.63}} \frac{\log d}{\varphi(d)} \log x) = O_\rho((\log x)^3)$.

Partitioning $(x(\log x)^{-K_0}, x]$ into $O(\log\log x)$ dyadic intervals $[X', 2X']$ and applying partial summation (removing $1/\log n$), fix any $X' \in [x(\log x)^{-K_0}, x]$ and $t \in [X', 2X']$, and define the **dyadic roughness cutoff**
$$
z_{\mathrm{SW}}' \;:=\; (X')^{1/(\log\log X')^3}
$$
at scale $X'$ before expanding $\Lambda$ (any $n \in [X', t]$ with $\Lambda(n) \neq 0$ and $P^-(n) < z_{\mathrm{SW}}'$ is a prime power $p^j$ with $j \ge 2$, contributing $O_\rho(x^{1/2+o(1)})$). It suffices to show that
$$
\sum_{\substack{d \le x^{0.63} \\ (d, 2) = 1}} w_{\vec{R}, z}^{(s, \varsigma)}(d) \sum_{\substack{X' \le n \le t \\ P^-(n) \ge z_{\mathrm{SW}}'}} \Lambda(n) \left(\mathbf{1}_{n \equiv -2 \pmod d} - \frac{\mathbf{1}_{(n, d) = 1}}{\varphi(d)}\right) \;\ll_{\rho, \delta_*, A}\; \frac{x}{(\log x)^{A + 2}}.
\tag{3.8}
$$
Apply Heath–Brown's identity at scale $X'$ (Maynard II Lemma 5.3, $k_{\mathrm{HB}} = 3$) and place $m_1, m_2, m_3, n_1, n_2, n_3$ into $O((\log x)^6)$ dyadic intervals $m_i \sim M_i$, $n_i \sim N_i$ with $M_1 M_2 M_3 N_1 N_2 N_3 \asymp X'$, $M_i \le 2 (X')^{1/3}$, and $P^-(n_i), P^-(m_i) \ge z_{\mathrm{SW}}'$ (normalize the single factor $\log n_1$ by $1/\log(2x)$, paying one factor of $\log(2x)$). Every dyadic tuple falls into one of three exhaustive cases:

- **Case 1 (Type II): At least one of $M_1, M_2, M_3, N_1, N_2, N_3$ lies in the original $x$-range $[x^{2\delta_*}, x^{1/3+\delta_*}]$.**
  Select that variable as $n \sim N \in [x^{2\delta_*}, x^{1/3+\delta_*}]$ and group the remaining five into $m \sim M$ ($MN \asymp X'$). Apply Lemma 3.2(3) directly at this $N \in [x^{2\delta_*}, x^{1/3+\delta_*}]$; its explicit $0.18\,\delta_*$ slack transfers `(4.15)` from scale $x$ to scale $X' \in [x(\log x)^{-K_0}, x]$ at $\varepsilon_{\mathrm{P44}} = \delta_*/50$ for all sufficiently large $x$.
  1. **Signed rectangle decomposition of $mn \in [X', t]$ (preserving $\gamma_1 * \gamma_2 * \gamma_3$):** Subdivide $[N, 2N]$ and $[M, 2M]$ into short intervals $\mathcal{I}_i = [N_i, N_i(1 + \Delta_0))$ and $\mathcal{J}_j = [M_j, M_j(1 + \Delta_0))$ with $\Delta_0 := (\log x)^{-C_0}$ ($C_0$ sufficiently large in terms of $A$).
     - On **boundary rectangles** (where $\mathcal{I}_i \cdot \mathcal{J}_j$ straddles $X'$ or $t$), $mn$ lies in $[X'(1 - 4\Delta_0), X'(1 + 4\Delta_0)] \cup [t(1 - 4\Delta_0), t(1 + 4\Delta_0)]$, an interval of length $O(\Delta_0 x)$. Using $|w_{\vec{R}, z}^{(s, \varsigma)}(d)| \le r! = O_\rho(1)$ and $|\beta_m| \le \tau(m)^5$, the boundary rectangles are bounded **absolutely** by Shiu's theorem (Maynard II Lemma 6.1):
       $$
       \ll_\rho (\log x) \sum_{k \in \mathrm{bdry}} \tau(k)^6 \tau(k + 2) + (\log x)^2 \sum_{k \in \mathrm{bdry}} \tau(k)^6 \;\ll_\rho\; \Delta_0 x (\log x)^{O(1)} \;\ll_\rho\; \frac{x}{(\log x)^{A + 10}}.
       $$
     - On **interior rectangles** ($\mathcal{I}_i \cdot \mathcal{J}_j \subset [X', t]$), the constraint $mn \in [X', t]$ holds identically, so the variables $n \in \mathcal{I}_i$ and $m \in \mathcal{J}_j$ separate **while retaining the exact signed triple convolution** $w_{\vec{R}, z}^{(s, \varsigma)} = C_{\vec{R}, N}(\gamma_1 * \gamma_2 * \gamma_3)$ from Lemma 3.2(3)! There are $O((\log x)^{2 C_0})$ interior rectangles.
  2. **Truncation of divisor-bounded $\beta_m$:** Set $T_0 := (\log x)^{C_1}$ ($C_1$ sufficiently large in terms of $A$ and $C_0$). Split $\beta_m = \beta_m \mathbf{1}_{|\beta_m| \le T_0} + \beta_m \mathbf{1}_{|\beta_m| > T_0}$:
     - On $|\beta_m| > T_0$, $|\beta_m| \le T_0^{-1} \tau(m)^{10}$, so bounding absolutely via Shiu's theorem gives $\ll_\rho T_0^{-1} \sum_{k \le 2x} \tau(k)^{11}\tau(k+2) \ll_\rho T_0^{-1} x (\log x)^{O(1)} \ll_\rho x (\log x)^{-A - 10}$.
     - On $|\beta_m| \le T_0$, $\beta_m / T_0$ is $1$-bounded; we apply Pascadi Proposition 4.4 with exponent $A_{\mathrm{P44}} := 2 C_0 + C_1 + A + 20$ and restore $T_0$.
  3. **Uniform Siegel–Walfisz (Pascadi Def. 4.3 at scale $X'$) on every short interval $\mathcal{I}_i = [Y_1, Y_2] \subset [N, 2N]$:** Let $d, q \in \mathbb{Z}_+$, $(b, q) = 1$, and $A' > 1$.
     - First, if $q > (\log N)^{2A'}$: for $(\log N)^{2A'} < q \le 2N$, the trivial bound is $\le \frac{N}{q} + 1 + \frac{N}{\varphi(q)} \ll \frac{N \log\log N}{q} \ll_{A'} \frac{N}{(\log N)^{A'}}$; for $q > 2N$, a residue class hits $[N, 2N]$ at most once and $\frac{N}{\varphi(q)} \ll \sqrt{N}$, so the bound is $\ll \sqrt{N} \ll_{A'} \frac{N}{(\log N)^{A'}}$.
     - Second, for $q \le (\log N)^{2A'}$: first remove the coprimality condition $(n, d) = 1$. Since $P^-(n) \ge z_{\mathrm{SW}}'$, any $n \in [N, 2N]$ with $(n, d) > 1$ is divisible by some prime $p \mid d$ with $p \ge z_{\mathrm{SW}}'$; the number of such integers in $[N, 2N]$ is at most $\sum_{p \mid d,\, p \ge z_{\mathrm{SW}}'} \bigl(\frac{N}{p} + 1\bigr) \le \omega(d)\bigl(\frac{N}{z_{\mathrm{SW}}'} + 1\bigr) \ll_{A'} \tau(d) \frac{N}{(\log N)^{A'}}$ (since $z_{\mathrm{SW}}' = (X')^{1/(\log\log X')^3}$ exceeds every power of $\log x$ and $\omega(d) \le \tau(d)$). Without $(n, d) = 1$, the three possible coefficients $\alpha_n$ on $[Y_1, Y_2]$ are:
       - $\alpha_n = \mathbf{1}_{P^-(n) \ge z_{\mathrm{SW}}'}$: Maynard II Lemma 5.4 applied at scale $X'$ at both endpoints $Y_1$ and $Y_2$ (since $q (X')^{\delta_*} \le q x^{\delta_*} \le N \le Y_1 \le Y_2$) immediately gives error $\ll_{A'} N / (\log N)^{A'}$, uniformly in $Y_1, Y_2$.
       - $\alpha_n = \frac{\log n}{\log(2x)} \mathbf{1}_{P^-(n) \ge z_{\mathrm{SW}}'}$: follows immediately from the indicator case by partial summation.
       - $\alpha_n = \mu(n) \mathbf{1}_{P^-(n) \ge z_{\mathrm{SW}}'}$: use the exact multiplicative identity
         $$
         \mu(n) \mathbf{1}_{P^-(n) \ge z_{\mathrm{SW}}'} \;=\; (\mu * \mathbf{1}_{\{h:\, P^+(h) < z_{\mathrm{SW}}'\}})(n)
         $$
         (verified on prime powers $p^e$, $e \ge 1$: for $p < z_{\mathrm{SW}}'$, $\sum_{j=0}^e \mu(p^{e-j}) = \mu(p) + \mu(1) = 0$; for $p \ge z_{\mathrm{SW}}'$, only $j = 0$ survives, giving $\mu(p^e)$). For $n = h m \in [Y_1, Y_2] \subset [N, 2N]$, we have $h \le 2N$; split $h \le N^{1/2}$ vs $N^{1/2} < h \le 2N$:
         - For $h \le N^{1/2}$ (with $(h, q) = 1$; terms with $(h, q) > 1$ vanish in both $\mathbf{1}_{hm \equiv b \pmod q}$ and $\mathbf{1}_{(hm, q) = 1}$ since $(b, q) = 1$): $m = n/h$ runs over $[Y_1/h, Y_2/h]$ with $N/h \ge N^{1/2} \ge x^{\delta_*}$, so the classical Siegel–Walfisz theorem for $\mu(m)$ in APs at both endpoints gives $\ll_{A'} \sum_{h \le N^{1/2}} \frac{N}{h} \exp(-c\sqrt{\log(N/h)}) \ll_{A'} N \exp(-c'\sqrt{\log N}) \ll_{A'} \frac{N}{(\log N)^{A'}}$.
         - For $N^{1/2} < h \le 2N$ ($P^+(h) < y := z_{\mathrm{SW}}'$): we have $\frac{2N}{h} + 1 \le \frac{4N}{h}$. Applying Rankin's trick with $\alpha := (\log y)^{-1}$ (so $p^\alpha \le e$ for all $p < y$, hence $\prod_{p < y}(1 - p^{-1+\alpha})^{-1} \ll (\log y)^e \ll (\log x)^e$, and $N \ge x^{2\delta_*} \ge (X')^{2\delta_*}$ implies $N^{-\alpha/2} \le \exp(-\delta_*(\log\log X')^3)$),
           $$
           \sum_{\substack{N^{1/2} < h \le 2N \\ P^+(h) < y}} \left(\frac{2N}{h} + 1\right) \;\le\; 4N \cdot N^{-\alpha/2} \prod_{p < y} \bigl(1 - p^{-1+\alpha}\bigr)^{-1} \;\ll\; N \exp\!\bigl(-\delta_*(\log\log X')^3 + e\log\log x\bigr) \;\ll_{A'}\; \frac{N}{(\log N)^{A'}}.
           $$
  Applying **Pascadi Proposition 4.4** (at scale $X'$, cutoff $z_{\mathrm{SW}}'$, $a = -2$, $\varepsilon_{\mathrm{P44}} = \delta_*/50$, $A_{\mathrm{P44}}$) to each of the $O((\log x)^{2 C_0 + 3})$ interior rectangles and dyadic triples $(Q_1, Q_2, Q_3)$ completes Case 1.

- **Case 2 (Type I): No variable in $[x^{2\delta_*}, x^{1/3+\delta_*}]$, and at most one $N_i > x^{1/3+\delta_*}$.**
  Then all three $M_i \le 2(X')^{1/3} < x^{1/3+\delta_*}$ and the other two $N_j$ are $< x^{2\delta_*}$, so the remaining $N_1$ satisfies $N_1 \gg X' x^{-10\delta_*} \gg x^{1 - 11\delta_*}$. Since every $d \in \mathrm{supp}(w_{\vec{R}, z}^{(s, \varsigma)})$ has $d \le x^{5/8 + \rho}$, we have $d (X')^{\delta_*} \le d x^{\delta_*} \ll N_1$, so summing over $n_1$ first via **Maynard II Lemma 5.4** at scale $X'$ (cutoff $z_{\mathrm{SW}}'$, $|w_{\vec{R}, z}^{(s, \varsigma)}(d)| = O_\rho(1)$) gives $\ll_{\rho, \delta_*, A} x (\log x)^{-A - 10}$.

- **Case 3 (Type $I_2$): No variable in $[x^{2\delta_*}, x^{1/3+\delta_*}]$, and exactly two $N_1, N_2 > x^{1/3+\delta_*}$.**
  (Three variables $> x^{1/3+\delta_*}$ are impossible since $N_1 N_2 N_3 > x^{1+3\delta_*} \gg X'$.) The product of the other four variables satisfies $M := M_1 M_2 M_3 N_3 \le x^{8\delta_*}$. Taking $\varepsilon' := \delta_*$, we have $N_1, N_2 > x^{1/3+\delta_*} \ge (X')^{3\varepsilon'}$, and every modulus $d \in \mathrm{supp}(w_{\vec{R}, z}^{(s, \varsigma)})$ satisfies $d \le x^{5/8 + \rho} < (X'/M)^{2/3 - 3\varepsilon'}$ (since $\frac{2}{3} - \frac{5}{8} = \frac{1}{24} \gg 10\delta_* + \rho$). Pulling out $|w_{\vec{R}, z}^{(s, \varsigma)}(d)| \le r! = O_\rho(1)$ and summing over $O(\log x)$ dyadic ranges $d \sim Q$, **Maynard II Proposition 5.2** at scale $X'$ (matching its stated roughness cutoff $z_{\mathrm{SW}}'$) yields $\ll_{\rho, \delta_*, A} x (\log x)^{-A - 10}$.

Summing over all $O((\log x)^6)$ Heath–Brown dyadic tuples yields `(3.8)`, hence `(3.7)` and `(3.6)`. $\square$

---

### Lemma 3.4 (Uniform 2D Bad-Prefix Sieve, Sifting-Limit Freezing, Boundary Terms, and Selective 4th Buchstab Step)

We record the exact passage from the discrete sifted sums in our 27-term weighted sieve to the certified box integrals of `certify_twin_upper_exact_Q.py`:

1. **Uniform $O(x / (b \log^2 x))$ upper sieve for bad prefixes and freezing strips (fixing the $\xi < \eta$ direction):**
   Fix $\xi := \frac{1}{500} = 0.002 < \eta = \frac{1}{100}$. Then for EVERY sifting threshold $z \ge x^\eta$, $S(\mathcal{E}_b, z) \le S(\mathcal{E}_b, x^\xi)$ holds in the valid direction!
   - **For the prime sequence $\mathcal{A}$:** For any odd squarefree product $b = p_1 \cdots p_k$ ($k \le 4$, $p_i \ge x^\eta$, $b \le x^{0.63}$ — note that on all active boxes $b \le x^{0.625}$!), every $n = bh = p + 2 \in \mathcal{A}_b$ counted by $S(\mathcal{A}_b, x^\xi)$ has $h \le H := (x+2)/b$ (with $H \ge x^{0.37}$) and $P^-(h(bh - 2)) \ge x^\xi$ (after discarding $p < x^\xi$, which contributes $O(x^\xi)$). Applying the standard 2-dimensional combinatorial/Selberg upper sieve (Halberstam–Richert Theorem 2.3 / Friedlander–Iwaniec Theorem 6.9) at sifting level $x^\xi$ and sieve level $D_{\mathrm{sel}} := H^{1/4} \ge x^{0.09} \gg x^{20\xi}$ to the two linear forms $h$ and $bh - 2$ ($1 \le h \le H$; local density $\nu(p) = 2$ for $p \nmid 2b$ and $\nu(p) = 1$ for $p \mid 2b$, with $\prod_{p \mid 2b}(1 - 1/p)^{-1} \le 2 (1 - x^{-\eta})^{-4} \le 3$) yields uniformly:
     $$
     S(\mathcal{A}_b, z) \;\le\; S(\mathcal{A}_b, x^\xi) \;\ll\; \frac{x}{b (\log x^\xi)^2} + O(x^\xi) \;\ll\; \frac{x}{b (\log x)^2}.
     \tag{3.9}
     $$
   - **For the switched multisets $\widetilde{\mathcal{B}}_\sigma^{(r)}$ (summed globally over the union of outer boxes!):** For any odd squarefree product $b = p_1 \cdots p_k$ ($k \le 4$, $p_i \ge x^\eta$, $b \le x^{0.63}$, so $H := 2x/b \ge x^{0.37}$ and $D_{\mathrm{sel}} := H^{1/4} \ge x^{0.09} \gg x^{20\xi}$), every entry $n = q_1 \cdots q_r - 2 = bh$ of the outer-cover union $\widetilde{\mathcal{B}}_\sigma^{(r)}$ ($4 \le r \le 7$) counted by $S((\mathcal{B}_{\vec{\ell}})_b, x^\xi)$ has $bh + 2 = q_1 \cdots q_r$ with $P^-(bh + 2) \ge x^{z_0}/\Delta > x^\xi$ and $P^-(h) \ge x^\xi$. Since each integer $m \le 2x$ appears in the outer-cover union $\bigsqcup_{\vec{\ell} \in \mathcal{L}_\sigma^{(r)}} m_\sigma(\vec{\ell}) \mathcal{B}_{\vec{\ell}}$ with multiplicity at most $r! \cdot r! \le (7!)^2 = O(1)$, summing over **all** outer boxes at once and applying the exact same 2-dimensional upper sieve to $h$ and $bh + 2$ yields uniformly:
     $$
     \sum_{\vec{\ell} \in \mathcal{L}_\sigma^{(r)}} m_\sigma(\vec{\ell})\, S((\mathcal{B}_{\vec{\ell}})_b, z) \;\le\; (7!)^2 \sum_{\substack{h \le 2x/b \\ P^-(h(bh+2)) \ge x^\xi}} 1 \;\ll\; \frac{x}{b (\log x)^2}.
     \tag{3.10}
     $$
   Using `(3.9)` and `(3.10)`, whenever a prefix $b = p_1 \cdots p_k$ ($k \le 4$, $b \le x^{0.63}$) either has two explicit primes in the same $\tau$-mesh interval ($P_i = P_{i+1}$) or straddles a face of the fixed certification grid $\mathcal{M}_{\mathrm{cert}}$, the reciprocal sum over all such bad prefixes satisfies $\sum_{\text{bad } b} \frac{1}{b} \ll \tau \log^3(1/\eta) = O(\rho^9)$ (since $\mathcal{M}_{\mathrm{cert}}$ has $O(1)$ faces independent of $\rho$ and $\sum_{P < p \le P^{1+\tau}} 1/p \ll \tau$ uniformly for $P \ge x^\eta$). Hence the total contribution of ALL bad prefixes is $O(\rho^9)\Pi_2(x)$ (globally for $\mathcal{A}$ and for each switched multiset $\mathcal{B}_\sigma$).

2. **Freezing the sifting limit $z = p_k \to P_k$:**
   On any strictly interior mesh box $\prod_{i=1}^k (P_i, P_i^{1+\tau}] \subset B$:
   - For **upper** bounds ($S(\mathcal{E}_b, p_k)$): $S(\mathcal{E}_b, p_k) \le S(\mathcal{E}_b, P_k)$ holds identically by monotonicity.
   - For **lower** bounds on $S(\mathcal{E}_{p_1 p_2 p_3}, p_3)$: we invoke lower freezing **only on active 3-prime cells** satisfying $(P_1 P_2 P_3^3)^{1+\tau} \le x^{D_3^{\mathrm{box}}}$ (on inactive cells, item 4 below uses the trivial lower bound $S(\mathcal{E}_{p_1 p_2 p_3}, p_3) \ge 0$ directly without freezing). On every active 3-prime cell, by Buchstab's identity,
     $$
     S(\mathcal{E}_{p_1 p_2 p_3}, p_3) \;=\; S(\mathcal{E}_{p_1 p_2 p_3}, P_3) - \sum_{P_3 \le q < p_3} S(\mathcal{E}_{p_1 p_2 p_3 q}, q).
     $$
     Since $x^\eta \le P_3 \le q < p_3 \le P_3^{1+\tau} \le P_2 < p_2 < p_1$, each product $b' := p_1 p_2 p_3 q$ is an **odd squarefree product of $4$ primes $\ge x^\eta$** with sifting threshold $q \ge x^\eta$ and
     $$
     b' \;=\; p_1 p_2 p_3 q \;<\; (P_1 P_2 P_3^2)^{1+\tau} \;=\; \frac{(P_1 P_2 P_3^3)^{1+\tau}}{P_3^{1+\tau}} \;\le\; \frac{x^{D_3^{\mathrm{box}}}}{P_3^{1+\tau}} \;<\; x^{5/8 - \eta} \;=\; x^{0.615} \;<\; x^{0.63}.
     $$
     Hence `(3.9)` (for $\mathcal{A}$) and `(3.10)` (globally for $\widetilde{\mathcal{B}}_\sigma^{(r)}$) apply directly at threshold $z = q \ge x^\eta$, bounding the subtracted strip sum by $\ll \frac{x}{(\log x)^2} \sum_{P_1, P_2, P_3} \sum_{P_3 \le q \le P_3^{1+\tau}} \frac{1}{p_1 p_2 p_3 q} \ll \tau \Pi_2(x) = O(\rho^9)\Pi_2(x)$.

3. **Zero-, one-, and two-prime boundary terms (`b0`, `b1`, `b2`) and the terminal 2-prime term of $B_3(z_0)$:**
   - **$k = 0$ (`b0`, $z = x^\eta$):** Apply Iwaniec's upper sieve at base level `(3.2)` ($L = x^{1/2 - \varepsilon_{\mathrm{comp}} + 2\tau}$) via Theorem 3.3 (for $\mathcal{A}$) and Theorem 4.1 (for $\mathcal{B}_{\vec{\ell}}$), using Case (0) of Lemma 3.1 ($r \ge 0$, empty prefix). Here $s = (0.4999 + 2\tau)/0.01 > 49.99 > 14$.
   - **$k = 1$ (`b1`, $z = x^\eta$):**
     - For $\mathcal{A}$ ($t_1 \le z_4 = 0.270$): apply Iwaniec's lower sieve at base level `(3.2)` ($L = x^{1/2 - \varepsilon_{\mathrm{comp}} + 2\tau} / P_1^{1+\tau}$). Every total modulus $d = p_1 m$ appearing in $\sum_{P_1 < p_1 \le P_1^{1+\tau}} \mathcal{R}_{p_1}^-(L, x^\eta; \rho)$ is **odd** (hence $(d, -2) = 1$) and satisfies $d = p_1 m \le P_1^{1+\tau} L^{1+\tau+\rho} \le x^{1/2 - \varepsilon_{\mathrm{comp}} + \rho + 3\tau} < x^{1/2 - \varepsilon_{\mathrm{comp}}/2}$. Moreover, in every such modulus $d = p_1 m$, the prefix prime $p_1$ is **uniquely determined** as the sole prime factor of $d$ that is $\ge x^\eta$ (since every prime factor of $m \mid P(x^\eta)$ is strictly $< x^\eta$). Summing over $p_1 \in (P_1, P_1^{1+\tau}]$ first therefore gives an aggregate odd-modulus coefficient bounded in absolute value by $\exp(\rho^{-3}) = O_\rho(1)$, so the **Bombieri–Vinogradov theorem** directly yields
       $$
       \left|\sum_{P_1 < p_1 \le P_1^{1+\tau}} \mathcal{R}_{p_1}^{-}(L, x^\eta; \rho)\right| \;\le\; \exp(\rho^{-3}) \sum_{\substack{d \le x^{1/2 - \varepsilon_{\mathrm{comp}}/2} \\ (d, 2) = 1}} \left|\pi(x; d, -2) - \frac{\pi(x)}{\varphi(d)}\right| \;\ll_{\rho, A}\; \frac{x}{(\log x)^A},
       $$
       without needing $2 t_1 \le 1/2$! Here $\log L / \log(x^\eta) \ge (0.4999 - 0.270 - O(\tau))/0.01 > 22.9 > 14$.
     - For switched $\mathcal{B}_{\vec{\ell}}$ ($t_1 \le z_2 = 0.199$): we have $2 t_1 \le 0.398 < 0.4999$, so Theorem 4.1 (Case (0) of Lemma 3.1) applies directly, with $s > 30 > 14$.
   - **$k = 2$ (`b2`, $t_1 \le z_3 = 0.249$, $z = x^\eta$):** Partition the 2D domains of `a_0, a_1, G_sw, b_0, b_1, b_2, c_00, c_01, c_02, c_11` into fixed rational boxes $[t_a, t_b] \times [u_a, u_b]$ using the $t$-grid of $\mathcal{M}_{\mathrm{cert}}$ (or any uniform rational partition with $\Delta t \le 10^{-3}$) and frozen left-endpoint witness $\theta_{\mathrm{wit}} := \vartheta(t_a) = \frac{1 + t_a}{2}$, $D_{\mathrm{eff}} := \theta_{\mathrm{wit}} - \varepsilon_{\mathrm{comp}}$. On the actual $\mathcal{M}_{\mathrm{cert}}$ $t$-grid below $z_2 = 0.199$ (where $\Delta t$ is coarser on $[0.010, 0.040]$ — $0.0075$ at `scale=2`, $0.005$ at `scale=3` — where $t, u \le 0.040$ gives huge margin $> 0.35$, and tightens near $z_2$), the exact worst-case minima occur on the final cell below $z_2$: at `grid_scale=2` ($[0.198194, 0.199]$), $D_{\mathrm{eff}} - 2 t_b \ge 0.200997 > 0$, $D_{\mathrm{eff}} - t_b - 2 u_b \ge 0.001997 > 0$, and $s_L > (D_{\mathrm{eff}} - t_b - u_b)/\eta \ge 20.0997 > 14$; at `grid_scale=3` ($[0.198462, 0.199]$), $D_{\mathrm{eff}} - 2 t_b \ge 0.201131 > 0$, $D_{\mathrm{eff}} - t_b - 2 u_b \ge 0.002131 > 0$, and $s_L > 20.1131 > 14$. On $t \in [z_2, z_3]$ and $u \le z_1 = 0.170$ (`b_2` and `c_02`), the actual $\mathcal{M}_{\mathrm{cert}}$ widths satisfy $\Delta t \le 10^{-3}$, giving $D_{\mathrm{eff}} - 2 t_b \ge 0.1259 > 0$, $D_{\mathrm{eff}} - t_b - 2 u_b \ge 0.0349 > 0$, and $s_L > 20.49 > 14$. Hence Theorem 3.3 / Theorem 4.1 with Case (1) of Lemma 3.1 applies on every frozen $k = 2$ box with $s_L > 14$.
   - **Terminal 2-prime term of $B_3(z_0)$ (`b3_t2`, $t_1 \in [z_3, z_4] = [0.249, 0.270]$, $u \in [\eta, z_0]$, $z = P_2$):** On each 1D certification interval $[t_a, t_b] \subset [z_3, z_4]$ (`certify_twin_upper_exact_Q.py`, lines 817–835), take $\theta_{\mathrm{wit}} := \min(\vartheta(t_a), \vartheta(t_b))$ (concave minimum on $[t_a, t_b]$, which decreases for $t > 1/4$ to $\vartheta(0.270) = 0.595$). Both prefix inequalities hold with margin $\ge 0.0549 = 549\varepsilon_{\mathrm{comp}}$: $2 t_1 \le 0.540 < 0.5949 \le D_{\mathrm{eff}}$ and $t_1 + 2 u \le 0.270 + 0.270 = 0.540 < D_{\mathrm{eff}}$. Applying Iwaniec's upper sieve at base level `(3.2)` via Theorem 3.3 ($k = 2$, $z = P_2$, Case (1) of Lemma 3.1, valid since $\log L / \log x \ge 0.5949 - 0.270 - 0.135 = 0.1899 > \eta$) gives the exact `b3_t2` upper integral.

4. **Non-$\Delta_4$ vs. $\Delta_4$ 3D boxes (selective 4th Buchstab step):**
   Consider any strictly interior 3-prime mesh box $(P_1, P_2, P_3)$ inside a 3D certification box $B \subset \mathcal{M}_{\mathrm{cert}}$ with certified $D_3^{\mathrm{box}} = \theta_{\mathrm{wit}}(B) - \varepsilon_{\mathrm{comp}}$ (where $2 t_1 \le D_3^{\mathrm{box}}$ and $t_1 + 2 t_2 \le D_3^{\mathrm{box}}$ are verified per box in `th3_box_witness`):
   - **If $B$ is NOT a $\Delta_4$-box:**
     - If $(P_1 P_2 P_3^3)^{1+\tau} \le x^{D_3^{\mathrm{box}}}$, then $(P_1 P_2 P_3^2)^{1+\tau} < x^{D_3^{\mathrm{box}} - \eta}$ (strict 3-prime prefix inequality!) and $\log L / \log x \ge 2\eta > \eta$; Theorem 3.3 / Theorem 4.1 ($k = 3$, $z = P_3$, Case (3) of Lemma 3.1) applies to $-S(\mathcal{E}_{p_1 p_2 p_3}, P_3)$ at base level $L$ from `(3.2)`, with $s = \log L / \log P_3 \ge 2$.
     - If $(P_1 P_2 P_3^3)^{1+\tau} > x^{D_3^{\mathrm{box}}}$, then $(D_3^{\mathrm{box}} - t - u - v)/v \le 2 + O_\eta(\tau)$, so $f(s_3) = O_\eta(\tau)$ (as $f \equiv 0$ on $(0, 2]$ and $f$ is Lipschitz on $[2, \infty)$); we apply the **trivial lower bound** $S(\mathcal{E}_{p_1 p_2 p_3}, p_3) \ge 0$, matching $1 - f(s_3) = 1 + O_\eta(\tau)$ with no distribution estimate needed!
   - **If $B$ IS a selected $\Delta_4$-box** (`certify_twin_upper_exact_Q.py`, line 978: $B$ strictly interior to $v < u < t$ AND $t_b + u_b + 3 v_b \le D_3^{\mathrm{box}}$):
     Every $(p_1, p_2, p_3) \in B$ satisfies $t + u + 3v \le D_3^{\mathrm{box}}$ (hence $(P_1 P_2 P_3^2)^{1+\tau} \le x^{D_3^{\mathrm{box}} - \eta/2}$). Apply the exact Buchstab identity
     $$
     -S(\mathcal{A}_{p_1 p_2 p_3}, p_3) \;=\; -S(\mathcal{A}_{p_1 p_2 p_3}, x^\eta) + \sum_{x^\eta \le p_4 < p_3} S(\mathcal{A}_{p_1 p_2 p_3 p_4}, p_4).
     $$
     - **Parent $-S(\mathcal{A}_{p_1 p_2 p_3}, x^\eta)$:** Theorem 3.3 ($k = 3$, $z = x^\eta$, base level `(3.2)` with $\log L / \log x \ge 2\eta$) applies at $D_3^{\mathrm{box}}$.
     - **Children $S(\mathcal{A}_{p_1 p_2 p_3 p_4}, p_4) \le S(\mathcal{A}_{p_1 p_2 p_3 p_4}, P_4)$:** For every strictly interior mesh interval $(P_4, P_4^{1+\tau}]$ inside a certified 4D sub-box $B' = B \times [w_a, w_{b,\mathrm{eff}}]$ ($w_{b,\mathrm{eff}} \le v_a$) with $D_4^{\mathrm{box}} > D_3^{\mathrm{box}}$, the whole-cell test $t_b + u_b + 3 v_b \le D_3^{\mathrm{box}} \le D_4^{\mathrm{box}}$ implies $(P_1 P_2 P_3 P_4^2)^{1+\tau} \le x^{D_4^{\mathrm{box}} + 2\tau}$ AND $L = x^{D_4^{\mathrm{box}} + 2\tau}/(P_1 P_2 P_3 P_4)^{1+\tau} \ge x^{D_4^{\mathrm{box}}}/(p_1 p_2 p_3 p_4) \ge P_4 \ge x^\eta$ (so $s = \log L / \log P_4 \ge 1$ identically, preserving the $s = 1$ endpoint!). Theorem 3.3 ($k = 4$, $z = P_4$, Case (4) of Lemma 3.1) applies at $D_4^{\mathrm{box}}$. On every unimproved sub-cell ($D_4^{\mathrm{box}} = D_3^{\mathrm{box}}$) and on the residual top strip $x^{v_a} \le p_4 < p_3$, Theorem 3.3 ($k = 4$, $z = P_4$, Case (3) of Lemma 3.1 from the first three slots!) applies at baseline level $D_3^{\mathrm{box}}$ (where again $L \ge x^{D_3^{\mathrm{box}}}/(p_1 p_2 p_3 p_4) \ge P_4 \ge x^\eta$, so $s \ge 1$!).
     - By Mertens' theorem, PNT, partial summation, and the exact Buchstab differential identity
       $$
       -\frac{1}{\eta} f\!\left(\frac{D_3^{\mathrm{box}} - s}{\eta}\right) + \int_\eta^v \frac{dw}{w^2} F\!\left(\frac{D_3^{\mathrm{box}} - s - w}{w}\right) \;=\; -\frac{1}{v} f\!\left(\frac{D_3^{\mathrm{box}} - s}{v}\right) \qquad (s = t+u+v,\; D_3^{\mathrm{box}} - s \ge 2v),
       $$
       the main term on $B$ equals the 3-step main term MINUS $\int_\eta^{v_a} \frac{dw}{w^2}[F(s_3) - F(s_4)] + O(\rho) + O_\eta(\tau)$. Summing the $O(\rho)$ linear-sieve errors over the fixed finite collection of boxes in $\mathcal{M}_{\mathrm{cert}}$ gives a total additive error $O(\rho)\Pi_2(x)$, independent of $x$.

---

## 4. Proof of C2: Pure 3-Step Distribution for All 16 Switched Multisets

### 4.1 Exact Multiset Definitions and Pruning of Negligible Components

For each of the 12 three-prime signatures ($k = 3$) and 4 four-prime signatures ($k = 4$: `(1,3,3,3), (2,2,2,2), (2,2,2,3), (2,2,3,3)`) in `(5.1)`, define the **multiset of marked representations**
$$
\mathcal{B}_\sigma \;:=\; \Bigl\{\!\Bigl\{\, p_1 \cdots p_k m - 2 \;:\; p_i \in I_{\sigma_i} \text{ primes},\; p_1 < \dots < p_k,\; P^-(m) \ge p_{k-1},\; p_1 \cdots p_k m \le x + 2 \,\Bigr\}\!\Bigr\}.
$$
By Chen–Iwaniec switching ($p + 2 = p_1 \cdots p_k m \iff p = p_1 \cdots p_k m - 2$, excluding $p = 2$ at cost $O(1)$),
$$
W_\sigma \;=\; \sum_{\substack{p_1 \in I_{\sigma_1}, \dots, p_k \in I_{\sigma_k} \\ p_1 < \dots < p_k}} S(\mathcal{A}_{p_1 \cdots p_k}, p_{k-1}) \;\le\; S(\mathcal{B}_\sigma, x^{1/2}) + O(\sqrt{x}) \;\le\; S(\mathcal{B}_\sigma, x^{z_2}) + O(\sqrt{x}).
$$
Discard all non-squarefree $n = p_1 \cdots p_k m$ (since $P^-(n) \ge x^{z_0}$, each has $\le 7$ prime factors, multiplicity $\le 7!$, and total count $O(x^{1 - z_0} + \sqrt{x}) = o(\Pi_2(x))$). Decompose by $r = \Omega(n) \le 7$ (since $8 z_0 = 1.08 > 1$):
- **$k = 3$ (all 12 signatures):** $r = 3$ ($m = 1$) satisfies $p_1 p_2 p_3 \le x^{3 z_4} = x^{0.81}$, count $O(x^{0.81}) = o(\Pi_2(x))$; discard. Surviving entries have $r \in \{4, 5, 6, 7\}$.
- **$k = 4$, $\sigma = (2, 2, 2, 2)$:** $r = 4$ ($m = 1$) satisfies $p_1 p_2 p_3 p_4 \le x^{4 z_3} = x^{0.996}$, count $O(x^{0.996}) = o(\Pi_2(x))$; discard. Surviving entries have $r = 5$ ($m$ prime $\ge p_3$, as $6 z_2 = 1.194 > 1$).
- **$k = 4$, $\sigma \in \{(1, 3, 3, 3), (2, 2, 2, 3), (2, 2, 3, 3)\}$:** Since $z_{\sigma_1} + z_{\sigma_2} + 2 z_{\sigma_3} + z_{\sigma_4} \in \{1.166, 1.045, 1.145\} > 1$, entries with $m > 1$ do not exist for large $x$. Every entry has $r = 4$ ($m = 1$).

Thus after discarding $O(x^{0.996}) = o(\Pi_2(x))$ entries, $\mathcal{B}_\sigma = \bigsqcup_{r=4}^7 \mathcal{B}_\sigma^{(r)}$ consists of shifted products $q_1 \cdots q_r - 2$ of $r \in \{4, 5, 6, 7\}$ distinct primes with smallest prime $q_1 = p_1 \in [x^{0.135}, x^{0.249})$.

### 4.2 Outer Box Cover with Retained Small-Product Error and One-Sided Mass Bound

Fix $A > 2$, $B := A + 30$, $K := A + 10$, and $\Delta := 1 + (\log x)^{-B}$. Cover the ordered prime tuples $(q_1, \dots, q_r)$ of $\mathcal{B}_\sigma^{(r)}$ by multiplicative boxes $\mathcal{C}_{\vec{\ell}} := \prod_{j=1}^r [\Delta^{\ell_j}, \Delta^{\ell_j + 1})$.
- Split $\mathcal{B}_\sigma^{(r)}$ into entries with $\Delta^{\ell_1 + \dots + \ell_r} \le x (\log x)^{-K}$ (total count $E_{\mathrm{low}} \ll r! \cdot x (\log x)^{-K} \ll x (\log x)^{-K}$) and the remaining boxes $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$ ($|\mathcal{L}_\sigma^{(r)}| \ll (\log x)^{r(B+1)}$).
- For each $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$, define the factored box multiset $\mathcal{B}_{\vec{\ell}} := \{\!\{ q_1 \cdots q_r - 2 : q_j \in [\Delta^{\ell_j}, \Delta^{\ell_j+1}) \text{ primes}\}\!\}$. On every **interior** box (disjoint from $q_1 \cdots q_r = x + 2$, from all diagonals $q_i = q_{i+1}$, and from all cutoff faces $q_j = x^{z_m}$), the first $k - 1$ sorted slots are forced to be $p_1, \dots, p_{k-1}$, and the multiplicity $m_\sigma(\vec{\ell}) \in \{1, \dots, r - k + 1\}$ is the exact count of slots $j \ge k$ lying in $I_{\sigma_k}$; on every **boundary** box $\vec{\ell} \in \mathcal{L}_\sigma^{(r), \mathrm{bdry}}$, assign the uniform upper multiplicity $m_\sigma(\vec{\ell}) := r! \le 7!$. Retaining $E_{\mathrm{low}}$, monotonicity of $S(\cdot, x^{z_2})$ gives
  $$
  S(\mathcal{B}_\sigma^{(r)}, x^{z_2}) \;\le\; \sum_{\vec{\ell} \in \mathcal{L}_\sigma^{(r)}} m_\sigma(\vec{\ell}) \, S(\mathcal{B}_{\vec{\ell}}, x^{z_2}) + E_{\mathrm{low}}, \qquad E_{\mathrm{low}} \ll \frac{x}{(\log x)^K}.
  \tag{4.1}
  $$
- **One-sided mass upper bound:** Every interior box contributes the exact cardinality of its entries in $\mathcal{B}_\sigma^{(r)}$. On every boundary box $\vec{\ell} \in \mathcal{L}_\sigma^{(r), \mathrm{bdry}}$, at least one prime $q_j$ is pinned to an interval of relative length $O(\Delta - 1)$ at scale $Q_j \ge x^{0.135}/\Delta$ (specifically: near a cutoff $x^{z_m}$, near another prime $q_i$, or near $(x+2)/\prod_{i \neq j} q_i$). Fixing the other $r - 1$ primes, the **short-interval Brun–Titchmarsh inequality** (modulus $1$) on an enclosing interval of length $H \asymp (\Delta - 1) Q_j$ (where $H \gg x^{0.135}(\log x)^{-B} \ge x^{0.13}$, so $\log H \asymp \log x$) gives $\ll H / \log H \ll (\Delta - 1) Q_j / \log x \ll (\Delta - 1) x / (\log x \cdot \prod_{i \neq j} q_i)$ choices for $q_j$; summing $\prod_{i \neq j} q_i^{-1} \ll (\log(1/0.135))^{r-1} = O(1)$ over the other $r - 1$ primes yields $\sum_{\vec{\ell} \in \mathcal{L}_\sigma^{(r), \mathrm{bdry}}} m_\sigma(\vec{\ell}) |\mathcal{B}_{\vec{\ell}}| \ll (\Delta - 1) x / \log x = O(x / (\log x)^{B+1})$, and hence the **one-sided** inequality
  $$
  \sum_{\vec{\ell} \in \mathcal{L}_\sigma^{(r)}} m_\sigma(\vec{\ell}) |\mathcal{B}_{\vec{\ell}}| \;\le\; |\mathcal{B}_\sigma^{(r)}| + O\!\left(\frac{x}{(\log x)^{B + 1}}\right).
  \tag{4.2}
  $$

### Theorem 4.1 (Pure 3-Step Distribution Lemma for Factored Switched Boxes — Closes C2)

*Let $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$ ($4 \le r \le 7$), $X := \Delta^{\ell_1 + \dots + \ell_r} \in [x (\log x)^{-K}, x \Delta^r]$, $N := \Delta^{\ell_1} \in [x^{0.135}/\Delta, x^{0.249}\Delta]$, and $M := X / N$. Fix $k \in \{0, 1, 2, 3\}$, $\varsigma \in \{+, -\}$, and any certification box $B \subset \mathcal{M}_{\mathrm{cert}}$ (with $t_1 \le z_2 = 0.199$) having certified witness $\theta_{\mathrm{wit}} \in [\frac{1}{2}, \frac{5}{8}]$ (for $k = 0, 1$, $\theta_{\mathrm{wit}} = \frac{1}{2}$; for $k = 2$, $\theta_{\mathrm{wit}} = \vartheta(t_1^{\mathrm{box,lo}})$; for $k = 3$, $\theta_{\mathrm{wit}}$ from `th3_box_witness`). Under the hypotheses of Lemma 3.2 (with $\mathcal{E} = \mathcal{B}_{\vec{\ell}}$, $X_{\mathcal{E}} = |\mathcal{B}_{\vec{\ell}}|$, and base level $L$ from `(3.2)`), for any $A_{\mathrm{box}} > 0$,*
$$
\sum_{\substack{b = p_1' \cdots p_k' \\ P_i < p_i' \le P_i^{1+\tau}}} \mathcal{R}_b^{\varsigma}(L, z; \rho) \;\ll_{\rho, \delta_*, A_{\mathrm{box}}, B, K}\; \frac{x}{(\log x)^{A_{\mathrm{box}}}}.
\tag{4.3}
$$

*Proof.* Set $a := +2$ and define on $n \sim N$, $m \sim M$ ($MN = X$):
$$
\alpha_n := \mathbf{1}_{n \text{ prime},\; n \in [N, \Delta N)}, \qquad \beta_m := \frac{1}{(r - 1)!} \sum_{\substack{q_2 \cdots q_r = m \\ q_j \in [\Delta^{\ell_j}, \Delta^{\ell_j + 1}) \text{ primes}}} 1.
$$
1. **$1$-boundedness and roughness:** $\alpha_n \in \{0, 1\}$, $0 \le \beta_m \le 1$ (since every $m$ has at most $(r-1)!$ ordered prime factorizations), and $P^-(n) = n \ge x^{0.135}/\Delta \ge X^{1/(\log\log X)^3}$ for all sufficiently large $x$.
2. **Siegel–Walfisz (Pascadi Def. 4.3) for $\alpha_n$:** Let $d, q \ge 1$, $(b, q) = 1$, $A' > 1$. Removing $(n, d) = 1$ deletes at most $\omega(d) \le \tau(d) \le \tau(d) \frac{N}{(\log N)^{A'}}$ primes in $[N, \Delta N)$ (for large $N$, since $N / (\log N)^{A'} \ge 1$). Without $(n, d) = 1$:
   - If $q \le (\log N)^{2A'}$: Siegel–Walfisz at both endpoints $\Delta N$ and $N$ gives error $\ll_{A'} N \exp(-c\sqrt{\log N}) \ll_{A'} N / (\log N)^{A'}$.
   - If $(\log N)^{2A'} < q \le 2N$: the trivial bound is $\le \frac{\Delta N}{q} + 1 + \frac{\Delta N}{\varphi(q)} \ll \frac{N \log\log N}{q} + 1 \ll_{A'} \frac{N}{(\log N)^{A'}}$.
   - If $q > 2N$: a residue class hits $[N, \Delta N)$ at most once and $\frac{\Delta N}{\varphi(q)} \ll \sqrt{N}$, giving $\ll \sqrt{N} \ll_{A'} \frac{N}{(\log N)^{A'}}$.
3. **Range of $N$ and application of Pascadi Proposition 4.4:** Since $N \in [x^{0.135}/\Delta, x^{0.249}\Delta]$ and $X \in [x(\log x)^{-K}, 2x]$, we have $N \in [x^{2\delta_*}, x^{1/3+\delta_*}]$ for large $x$. Expanding `(2.2)` and applying Lemma 3.2(1)–(3) (with the clipped cofactor intervals $\mathcal{I}_{\mathrm{cof}}(Q_j, z) = [Q_j, \min(Q_j^{1+\tau}, z))$, non-squarefree error $O_\rho(x^{1 - 0.009\rho^2})$, and $k \in \{0, 1, 2, 3\}$; note for $k = 1$, $2 t_1 \le 2 z_2 = 0.398 < 0.4999$ holds with huge margin!), each $w_{\vec{R}, z}^{(s, \varsigma)}$ factors as $C_{\vec{R}, N}(\gamma_1 * \gamma_2 * \gamma_3)$ obeying `(4.15)` at scale $X$ and $\varepsilon_{\mathrm{P44}} = \delta_*/50$. Applying **Pascadi Proposition 4.4** ($a = +2$, exponent $A_{\mathrm{box}} + 5$) to each dyadic triple $(Q_1, Q_2, Q_3)$ bounds the coprime-main-term discrepancy by $\ll x / (\log x)^{A_{\mathrm{box}}}$.
4. **Coprimality main-term correction:** Replacing $\sum_{(mn, d)=1} \alpha_n \beta_m$ by $\sum_{mn} \alpha_n \beta_m = |\mathcal{B}_{\vec{\ell}}|/(r-1)!$ introduces error bounded (using $\sum_{q \mid d,\, d \le H} 1/\varphi(d) \ll \frac{\log(2H)}{q - 1}$ for prime $q$) by
   $$
   \sum_{\substack{d \le x^{0.63} \\ (d, 2) = 1}} \frac{|w_{\vec{R}, z}^{(s, \varsigma)}(d)|}{\varphi(d)} \sum_{\substack{q_1 \cdots q_r - 2 \in \mathcal{B}_{\vec{\ell}} \\ (q_1 \cdots q_r, d) > 1}} 1 \;\ll_\rho\; |\mathcal{B}_{\vec{\ell}}| \cdot \frac{r \log x}{x^{0.135}/\Delta} \;\ll_\rho\; x^{0.87},
   $$
   which remains power-saving even after summing over all $O((\log x)^{r(B+1)})$ boxes. $\square$

### 4.3 Global Switched Upper Bound and Asymptotic Masses $|\mathcal{B}_\sigma|$

Take $A_{\mathrm{box}} := 7(B + 1) + A + 10$ in Theorem 4.1. Apply the 3-step Buchstab expansion of $S(\mathcal{B}_{\vec{\ell}}, x^{z_2})$ down to $x^\eta$ (with NO 4th Buchstab step on switched sets; bad prefixes and lower-freezing strips are bounded globally over the union of outer boxes by $O(\rho^9)\Pi_2(x)$ via `(3.10)` in Lemma 3.4!). Summing `(4.3)` over all $|\mathcal{L}_\sigma^{(r)}| \ll (\log x)^{r(B+1)}$ boxes and substituting `(4.1)` and `(4.2)` (with $A > 2$, so $E_{\mathrm{low}} \ll x (\log x)^{-A-10} = o(\Pi_2(x))$ and $O(x (\log x)^{-B-1}) = o(x/\log x)$) yields
$$
W_\sigma \;\le\; \bigl(e^{-\gamma} G_{\mathrm{sw,hi}} + O(\rho)\bigr) \frac{2 C_2}{\log x} |\mathcal{B}_\sigma| + o_\rho(\Pi_2(x)),
\tag{4.4}
$$
where $G_{\mathrm{sw,hi}}$ is the pure 3-step upper bound certified in `certify_twin_upper_exact_Q.py` (line 1009).

Finally, the asymptotic upper bounds on $|\mathcal{B}_\sigma| / (x / \log x)$ certified in `certify_twin_upper_exact_Q.py` (lines 1015–1113) are:
1. **All 12 three-prime signatures ($W_{abc}$, code lines 1020–1061):** On every $(t, u, v) \in J_a \times J_b \times J_c$ ($t < u < v$), $s := (1 - t - u - v)/u \in [\frac{253}{249}, \frac{481}{135}] \subset (1.016, 3.563)$ is uniformly bounded away from $1$. By Lichtman's Lemma 6.1, $|\mathcal{B}_{abc}| = (I_{abc} + o(1)) \frac{x}{\log x}$ where $I_{abc} = \iiint_{t \in J_a, u \in J_b, v \in J_c,\, t < u < v} \omega((1-t-u-v)/u)\frac{dt\,du\,dv}{t u^2 v}$.
2. **Signature $W_{2222}$ (code lines 1071–1077):** The $m = 1$ entries contribute $O(x^{0.996}) = o(x/\log x)$. For surviving $m > 1$, $m$ is prime ($6 z_2 > 1$) with $p_3 \le m \le Y := (x+2)/(p_1 p_2 p_3 p_4)$, so the count of $m$ is at most $\pi(Y) \le (1 + o(1)) Y / \log p_3$ uniformly (no rough-number transition issue!). Translating $(t, u, v, w) \in J_2^4$ ($t + u + 2v + w \le 1$) by $z_2$ yields $|\mathcal{B}_{2222}| \le \bigl(\frac{(1-5z_2)^4}{48 z_2^5} + o(1)\bigr)\frac{x}{\log x} < (5\times 10^{-8} + o(1))\frac{x}{\log x}$.
3. **Signatures $W_{1333}, W_{2223}, W_{2233}$ ($m = 1$ surfaces, code lines 1078–1111):** Here $m > 1$ is empty for large $x$. Setting $h := 1 - t - u - v$, exhausting the interior $\max(v, z_d) + \kappa \le h \le z_{d+1} - \kappa$ by PNT, discarding $h \ge z_{d+1} + \kappa$ (contribution $O(x^{1-\kappa})$), bounding the $\kappa$-strips by $O(\kappa x / \log x)$ via Chebyshev, and letting $\kappa \to 0^+$ after $x \to \infty$ gives
   $$
   |\mathcal{B}_{abcd}| \;=\; \bigl(I_{abcd}^{\mathrm{surf}} + o(1)\bigr)\frac{x}{\log x}, \qquad I_{abcd}^{\mathrm{surf}} = \iiint_{\substack{t \in J_a,\, u \in J_b,\, v \in J_c \\ t < u < v,\; \max(v, z_d) \le 1-t-u-v \le z_{d+1}}} \frac{dt\,du\,dv}{t u v (1 - t - u - v)},
   $$
   upper-bounded by the outward 3D box cover in `certify_twin_upper_exact_Q.py` (lines 1082–1111).

---

## 5. Assembly of the 27-Term Weighted Sieve and Proof of Theorem 1

### Lemma 5.1 (27-Term Exact Integer Weighted-Sieve Inequality)

*For $z_0 = \frac{135}{1000}, z_1 = \frac{170}{1000}, z_2 = \frac{199}{1000}, z_3 = \frac{249}{1000}, z_4 = \frac{270}{1000}$,*
$$
\begin{aligned}
5 S(\mathcal{A}, x^{z_4}) \;\le\;& 3 S(\mathcal{A}, x^{z_0}) + 2 S(\mathcal{A}, x^{z_1}) \\
&- 2 B_0(z_0) - 2 B_1(z_0) - B_1(z_1) - 2 B_2(z_0) - B_3(z_0) \\
&+ C_{00}(z_0) + C_{01}(z_0) + C_{02}(z_0) + C_{11}(z_0) \\
&+ W_{003} + W_{012} + W_{013} + W_{022} + W_{023} + W_{033} \\
&+ W_{111} + 2 W_{112} + W_{113} + 2 W_{122} + W_{123} + W_{222} \\
&+ W_{1333} + W_{2222} + W_{2223} + W_{2233} + O(x^{1 - z_0} + \sqrt{x}),
\end{aligned}
\tag{5.1}
$$
*where $B_j(z_k) := \sum_{p \in I_j} S(\mathcal{A}_p, x^{z_k})$, $C_{ab}(z_k) := \sum_{p_1 \in I_a,\, p_2 \in I_b,\, p_1 < p_2} S(\mathcal{A}_{p_1 p_2}, x^{z_k})$, and $W_\sigma$ are defined in Section 4.1.*

*Proof.* Integers $n \in \mathcal{A}$ with $P^-(n) < x^{z_0}$ contribute $0$ to both sides. Non-squarefree $n \le x + 2$ with $P^-(n) \ge x^{z_0}$ have $\le 7$ prime factors (pointwise weight $O(1)$) and total count $\le \sum_{x^{z_0} \le q \le \sqrt{x+2}}(\frac{x+2}{q^2} + 1) \ll x^{1 - z_0} + \sqrt{x}$. For any squarefree $n \le x + 2$ with $P^-(n) \ge x^{z_0}$ and $r_j$ prime factors in $I_j$, for large $x$ we have $135 r_0 + 170 r_1 + 199 r_2 + 249 r_3 \le 1000$ (since $x^{1001/1000} > x + 2$). As verified exhaustively in exact $\mathbb{Z}$ by `verify_integer_weighted_sieve` across all 126 feasible tuples (first negative weight $-1$ at cost $1195/1000$), the pointwise RHS weight is $5$ at $r = (0,0,0,0)$ and $\ge 0$ at all other 125 tuples. $\square$

### Proof of Theorem 1

Removing $p = 2$ at cost $O(1)$, we have $\pi_2(x) \le S(\mathcal{A}, x^{z_4}) + O(x^{z_4})$. Apply Lemma 5.1. To each of the 11 non-switched terms on the RHS of `(5.1)`, apply the 3-step Buchstab expansion down to $x^\eta$ (2-step for $B_3(z_0)$), rewrite $F = 1 + (F - 1)$ and $f = 1 - (1 - f)$ using the exact cancellation-free identities, and bound the sifted sums via Theorem 3.3 and Lemma 3.4 (incorporating the selective 4th Buchstab step $\Delta_4 \ge 0$ on certified $\Delta_4$-boxes). To each of the 16 switched terms $W_\sigma$, apply `(4.4)` (Theorem 4.1) together with the asymptotic mass bounds of Section 4.3.

For every fixed $\rho \in (0, \delta_*/100)$, combining these bounds yields
$$
\pi_2(x) \;\le\; \frac{\Pi_2(x)}{5 e^\gamma} \Bigl(\mathrm{Elem} + \mathrm{Bnd} + B_{3,t_2} + T_3 - \Delta_4 + G_{\mathrm{sw}} \sum_\sigma m_\sigma I_\sigma + O(\rho) + o_\rho(1)\Bigr).
$$
By the pure exact-$\mathbb{Q}$ interval certification of [`certify_twin_upper_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_twin_upper_exact_Q.py) at `grid_scale=3` (which uses exact 2nd-order trapezoidal enclosures of $F, f, J, K$ on $[0, 14]$, exact monotonicity $F \downarrow 1, f \uparrow 1$ for $s \ge 14$, non-decreasing $U(u) = u\omega(u)$ on $[1, 4]$, exact convexity $-F'(r) = (F(r)-f(r-1))/r \downarrow$ for $\Delta_4$, and outward rational rounding divided by $5 e^\gamma_{\mathrm{lo}}$),
$$
\frac{\mathrm{Elem} + \mathrm{Bnd} + B_{3,t_2} + T_3 - \Delta_4 + G_{\mathrm{sw}} \sum_\sigma m_\sigma I_\sigma}{5 e^\gamma} \;\le\; \frac{28462261525061497}{8905362089949085} \;<\; 3.196082.
$$
Taking $\limsup_{x\to\infty} \pi_2(x)/\Pi_2(x)$ first and then letting $\rho \to 0^+$ completes the proof of Theorem 1. $\blacksquare$
