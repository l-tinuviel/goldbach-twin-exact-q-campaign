# Phase 33 (Package #39): Unconditional Fixed-$\nu$ Bilinear $P_3$ Compression, Zero-$P_3$-Conjecture Route A+B Inequalities in $\mathcal{C}_{11}^{\mathrm{sep}}$, and Exact 3-Tier Quantitative $P_3$ Parity-Barrier Map to $\rho_3^*$

**Status**: Complete rigorous proof manuscript + standalone pure exact-$\mathbb{Q}$ certifier (`certify_p3_bilinear_compression_exact_Q.py`, AST `0/0/0/0`, Python stdlib only: `['fractions', 'sys', 'time']`, `python -B -W error -O` clean at both default `scale=2` and fast `scale=1`).  
**Scope & Frozen Upstream Inputs**: This package builds strictly on the frozen unconditional infrastructure of Packages #1, #14, #19, #36, #37, and #38 — specifically:
1. Pascadi Proposition 4.4 & Proposition 5.5 (`arXiv:2505.00653`; reproduced in frozen `twin_chen_pascadi_proof.md` `(I2a)`–`(I2b)` and Proposition 2.2) for **triply well-factorable weights** up to $\frac{5}{8}$ (with optional Fouvry–Grupp levels on $[\frac{2}{7}, \frac{1}{3}]$ for Twin Primes) and its pure 2-factor well-factorable specialization at fixed bilinear exponent $\nu$;
2. Frozen Package #1 Theorem 1 & Remark 1.1 (`a2_233_384_spectral_proof.md`, `(1.1)` + `(1.2b)` at Kim–Sarnak exponent $\theta = \frac{7}{32}$ and $|a| = N_{\mathrm{Gold}} = x$) together with frozen `goldbach_chen_v2_233_384_proof.md` Proposition 2.2;
3. Frozen Package #36 (`zero_p4_weighted_type2_proof.md`, §4) pure-sign-separated Zero-$\Omega \ge 4$ cone $\mathcal{C}_{11}^{\mathrm{sep}}$;
4. Frozen Package #37 (`siegel_pretentious_parity_breaking_proof.md`, Lemmas 2.1–2.4) & Package #38 (`route_ab_fusion_proof.md`, Lemma 2.1, Theorems 1A–1B & 2, Corollary 1C) anomalous-semiprime kernel $(\mathcal{K}, \mathcal{J})$ with support shrinkage $w_0 = 0$.

All sieve constants, 1D/2D integral enclosures, algebraic dispersion margin checks, combinatorial sign verifications, and off-wall witnessed homogeneous Farkas duals in this package are certified from scratch in exact rational arithmetic (`Fraction` / $10^{15}$-scaled integers, outward rounding throughout).

---

## 1. Conventions, Sequences, and Certified Unconditional Linear-Sieve Inputs (`scale=2`)

Let $x \to \infty$ (for Binary Goldbach, $N = x$ running through sufficiently large even integers).

- **Twin Primes**: $\mathcal{B}^{\mathrm{Twin}}(x) := \{p + 2 : p \le x,\; p \text{ prime},\; p > 2\}$, target count $\Pi_1^{\mathrm{Twin}}(x) := \#\{p \le x : p + 2 \text{ prime}\}$, Hardy–Littlewood scale
  $$\Pi^{\mathrm{Twin}}(x) := \frac{2 C_2 x}{(\log x)^2}, \qquad C_2 := \prod_{p > 2}\left(1 - \frac{1}{(p - 1)^2}\right).$$
- **Binary Goldbach**: $\mathcal{B}^{\mathrm{Gold}}(N) := \{N - p : p < N - 1,\; p \text{ prime},\; (N - p, N) = 1\}$, target count $\Pi_1^{\mathrm{Gold}}(N) := \#\{p < N - 1 : N - p \text{ prime},\; (N - p, N) = 1\}$ (excluding at most $\omega(N) \ll \log N = o(\Pi^{\mathrm{Gold}}(N))$ pairs with $N - p \mid N$), Hardy–Littlewood scale
  $$\Pi^{\mathrm{Gold}}(N) := \frac{2 C_2 \mathfrak{S}(N) N}{(\log N)^2}, \qquad \mathfrak{S}(N) := \prod_{\substack{p \mid N \\ p > 2}} \frac{p - 1}{p - 2}.$$

We write $\mathcal{B} = \mathcal{B}(x)$, $\Pi_1(x) = \Pi_1^{\bullet}(x)$, $\Pi(x) = \Pi^{\bullet}(x)$, and work over the 6-interval Wu/Chen exponent partition of $[k_1, 1)$:
$$I_0 = [k_1, k_2), \quad I_{1a} = [k_2, \tfrac{1}{4}), \quad I_{1b} = [\tfrac{1}{4}, t_c), \quad I_2 = [t_c, t_{\mathrm{sp}}), \quad I_3 = [t_{\mathrm{sp}}, \tfrac{1}{3}), \quad I_4 = [\tfrac{1}{3}, 1),$$
with exact rational breakpoints:
- **Twin Primes**: $k_1 = \frac{877}{10000} = 0.0877$, $k_2 = \frac{1515}{10000} = 0.1515$, $t_c = \frac{277}{1000} = 0.277$, $t_{\mathrm{sp}} = \frac{285709}{1000000} = 0.285709$.
- **Binary Goldbach**: $k_1 = \frac{85}{1000} = 0.085$, $k_2 = \frac{148}{1000} = 0.148$, $t_c = \frac{260}{1000} = 0.260$, $t_{\mathrm{sp}} = \frac{269}{1000} = 0.269$.

For any non-negative 14-coordinate weight vector
$$c = (c_1, c_2, c_3, c_4, c_5,\; c_6, c_7, c_9, c_{10},\; c_{12}, c_{13}, c_{14}, c_{15}, c_{16}) \in \mathbb{R}_{\ge 0}^{14}, \qquad c_1 + c_2 = 1,$$
define the weighted-sieve function on $n \in \mathcal{B}$ (vanishing unless $P^-(n) \ge x^{k_1}$):
$$W_c(n) := \sum_{j \in \{1,2,3,4,5\}} c_j S_j(n) - \sum_{j \in \{6,7,9,10,12,13,14,15,16\}} c_j S_j(n),$$
where $S_1, \dots, S_{16}$ are the 14 split Wu/Chen combinatorial multiplicity counts of Package #36 §4 and Package #38 §1 (with $\Phi(p_1, p_2) = \mathbf{1}_{2 t_1 + 5 t_2 < 2 - 4 k_1}$ for Twin Primes and $\Phi(p_1, p_2) = \mathbf{1}_{128 t_1 + 320 t_2 < 121 - 256 k_1}$ for Binary Goldbach). For any fixed $c \in \mathbb{R}_{\ge 0}^{14}$, every rough integer $n \in \mathcal{B}(x)$ obeys $\Omega(n) \le \lfloor 1/k_1 \rfloor + 1$ and $|W_c(n)| = O_{k_1, c}(1)$, so the exceptional subsets (primes $p' \le x^{1/3}$, non-squarefree rough integers, rough integers $n \le x^{99/100}$, and on the Twin side the at most two boundary elements $n = p + 2 \in (x, x + 2]$) contribute at most $O_{k_1, c}(x^{1/3} + x^{1-k_1} + x^{99/100} + 1) = o(\Pi(x))$ to $\sum_{n \in \mathcal{B}(x)} W_c(n)$ and $\sum_{n \in \mathcal{B}(x)} W_c(n)\frac{1-\chi(n)}{2}$.

### Certified Baseline Linear-Sieve Globals (`scale=2`)

Running `certify_p3_bilinear_compression_exact_Q.py` at default `scale=2` certifies:
- $e^\gamma \in [1.781072417,\, 1.781072418]$;
- Genuine C1 tail-split regression guard: `tail-only >= 0.124644 > 0.124640`, `full >= 12.665169 > 12.600000` (`[PASS]`);
- Global 3-step Buchstab switching constants ($z_{\mathrm{sw}} = \frac{1}{5}$, $z_0 = \frac{1}{500}$):
  $$G_{\mathrm{sw}}^{\mathrm{Twin}} \le 5.846195 \implies C_{\mathrm{sw}}^{\mathrm{Twin}} := \frac{G_{\mathrm{sw}}^{\mathrm{Twin}}}{e^\gamma} \le 3.282402,$$
  $$G_{\mathrm{sw}}^{\mathrm{Gold}} \le 5.996341 \implies C_{\mathrm{sw}}^{\mathrm{Gold}} := \frac{G_{\mathrm{sw}}^{\mathrm{Gold}}}{e^\gamma} \le 3.366703;$$
- Exact internal $10^{-15}$-scaled signed linear-sieve vector $b \in \mathbb{Q}^{14}$ (matching Package #38 §1 identically) and its 11-coordinate projection $b_{11} \in \mathbb{Q}^{11}$ onto coordinates $(c_1, c_2, c_3, c_4, c_5,\; c_6, c_7, c_9, c_{10},\; c_{15}, c_{16})$ (dropping the Chen $P_3$ subtraction coordinates $c_{12}, c_{13}, c_{14}$).

---

## 2. Analytic Engine: Decoupled Fixed-$\nu$ Pure 2-Factor Well-Factorable Bilinear $P_3$ Compression

Consider rough squarefree triple-primes $n = p_1 p_2 p_3 \in \mathcal{B}(x)$ with $p_1 < p_2 < p_3$ and $t_i := \frac{\log p_i}{\log x}$. Whenever $p_1 p_2 p_3 \le x$, we have $t_1 + 2 t_2 < t_1 + t_2 + t_3 \le 1$, so $(t_1, t_2)$ lies in the 2D $P_3$-simplex $\mathcal{T}_3 := \{(t_1, t_2) : k_1 \le t_1 < t_2 < \frac{1 - t_1}{2}\}$, and for $n \in (x(\log x)^{-4}, x]$ we have $t_3 = 1 - t_1 - t_2 - o(1)$. Define the Hardy–Littlewood $P_3$ measure on any Jordan-measurable polygonal region $D \subseteq \mathcal{T}_3$ by
$$\mu(D) \;:=\; \iint_D \frac{dt_1\,dt_2}{t_1 t_2 (1 - t_1 - t_2)}.$$

### Lemma 2.1 (Fixed-$\nu$ Pure 2-Factor Well-Factorable Level $\vartheta_{\mathrm{WF}}(\nu)$ and Localized Disjoint-Interior Saving Identity)

On the safe domain $\nu \in [\frac{1}{1000}, \frac{495}{1000}] \subset (0, \frac{1}{2})$, define the monotone floor $\vartheta_{\mathrm{WF}}(\nu) := \max(\frac{1}{2}, g(\nu))$ of the concave piecewise-linear function $g(\nu)$:
- **Twin Primes** (Pascadi Prop. 4.4, `twin_chen_pascadi_proof.md` `(2.3a)` with singleton $q_3 = 1$ via masked strict block $Q_3 = \frac{1}{2}$):
  $$g^{\mathrm{Twin}}(\nu) := \min\!\left(\frac{2 + 3\nu}{5},\; 1 - \nu\right), \qquad \vartheta_{\mathrm{WF}}^{\mathrm{Twin}}(\nu) := \max\!\left(\frac{1}{2},\; g^{\mathrm{Twin}}(\nu)\right),$$
  with affine breakpoints $\nu = \frac{1}{6}$ and $\nu = \frac{3}{8}$, peaking at $\vartheta_{\mathrm{WF}}^{\mathrm{Twin}}(\frac{3}{8}) = \frac{5}{8}$ ($2/\vartheta_{\max} = \frac{16}{5} = 3.200000$).
- **Binary Goldbach** (Package #1 Theorem 1, `a2_233_384_spectral_proof.md` `(1.1)` + `(1.2b)` at $|a| = x$, $\theta = \frac{7}{32}$, closed block $Q_3 = 1$):
  $$g^{\mathrm{Gold}}(\nu) := \min\!\left(1 - \nu,\; \frac{121}{320} + \frac{3}{5}\nu,\; \frac{105}{256} + \frac{1}{2}\nu\right), \qquad \vartheta_{\mathrm{WF}}^{\mathrm{Gold}}(\nu) := \max\!\left(\frac{1}{2},\; g^{\mathrm{Gold}}(\nu)\right),$$
  with affine breakpoints $\nu = \frac{13}{64} = 0.203125$, $\nu = \frac{41}{128} = 0.3203125$, and $\nu = \frac{151}{384} \approx 0.39322917$, peaking at $\vartheta_{\mathrm{WF}}^{\mathrm{Gold}}(\frac{151}{384}) = \frac{233}{384}$ ($2/\vartheta_{\max} = \frac{768}{233} \in [3.296137, 3.296138]$).

Set the fixed computational margin $\varepsilon_{\mathrm{WF}} := 10^{-4}$ and analytic dispersion parameter $\eta := 10^{-6}$. For any rational rectangle $R = [x_1, y_1] \times [x_2, y_2] \subseteq \overline{\mathcal{T}_3}$ obeying $k_1 \le x_1 < y_1 \le x_2 < y_2 \le \frac{1 - y_1}{2}$ (allowing boundary touching at $y_1 = x_2$ or $y_2 = \frac{1 - y_1}{2}$), form the four candidate bilinear exponent intervals
$$\mathcal{I}_1(R) := [x_1, y_1], \quad \mathcal{I}_2(R) := [x_2, y_2], \quad \mathcal{I}_{12}(R) := [x_1 + x_2, y_1 + y_2], \quad \mathcal{I}_3(R) := [\max(x_2, 1 - y_1 - y_2),\; 1 - x_1 - x_2],$$
define the cellwise effective bilinear level
$$\vartheta_{\mathrm{eff}}(R) \;:=\; \max\!\left(\frac{1}{2} - \varepsilon_{\mathrm{WF}},\; \max_{\substack{[\nu_{\mathrm{lo}}, \nu_{\mathrm{hi}}] \in \{\mathcal{I}_1, \mathcal{I}_2, \mathcal{I}_{12}, \mathcal{I}_3\} \\ [\nu_{\mathrm{lo}}, \nu_{\mathrm{hi}}] \subseteq [\frac{1}{1000}, \frac{495}{1000}]}} \Bigl(\min\bigl(\vartheta_{\mathrm{WF}}(\nu_{\mathrm{lo}}),\, \vartheta_{\mathrm{WF}}(\nu_{\mathrm{hi}})\bigr) - \varepsilon_{\mathrm{WF}}\Bigr)\right),$$
and set $C_{\mathrm{cell}}(R) := \min\!\bigl(C_{\mathrm{sw}}^{\mathrm{hi}},\, \frac{2}{\vartheta_{\mathrm{eff}}(R)}\bigr)$. Then:

1. **(Cellwise Fixed-$\nu$ Bilinear Upper Bound.)** For every such rectangle $R$,
   $$\limsup_{x \to \infty} \frac{\#\{p_1 p_2 p_3 \in \mathcal{B}(x) : p_1 < p_2 < p_3,\; (t_1, t_2) \in R\}}{\Pi(x)} \;\le\; C_{\mathrm{cell}}(R)\,\mu(R).$$
2. **(Localized Disjoint-Interior Saving Identity for Rational Polygonal $P_3$ Domains.)** Let $D \subseteq \mathcal{T}_3$ be any of the rational polygonal $P_3$ domains of Theorems 1–2 (namely $S_{12}', S_{13}', S_{14}'$ or any of the 14 positive-weight bin regions $(b_1, b_2)$ of $w_{\mathrm{univ}}$), enclosed by regular rational polygonal domains $D_{\mathrm{in}} \subseteq D \subseteq D_{\mathrm{out}} \subseteq \mathcal{T}_3$, and let $\{R_k\}_{k=1}^M$ be any finite collection of closed rectangles $R_k \subseteq \overline{D_{\mathrm{in}}}$ whose open interiors are pairwise disjoint and satisfy $R_k^{\circ} \subset D_{\mathrm{in}}$ (with each $R_k = [x_1, y_1] \times [x_2, y_2]$ obeying $k_1 \le x_1 < y_1 \le x_2 < y_2 \le \frac{1 - y_1}{2}$, allowing boundary touching on $\partial \mathcal{T}_3$ at $y_1 = x_2$ or $y_2 = \frac{1 - y_1}{2}$). Then
   $$\limsup_{x \to \infty} \frac{\#\{p_1 p_2 p_3 \in \mathcal{B}(x) : p_1 < p_2 < p_3,\; (t_1, t_2) \in D\}}{\Pi(x)} \;\le\; C_{\mathrm{sw}}^{\mathrm{hi}}\,H_3^{\mathrm{hi}}(D_{\mathrm{out}}) - \sum_{k=1}^M \bigl(C_{\mathrm{sw}}^{\mathrm{hi}} - C_{\mathrm{cell}}(R_k)\bigr)\,\mu^{\mathrm{lo}}(R_k),$$
   where $H_3^{\mathrm{hi}}(D_{\mathrm{out}}) \ge \mu(D_{\mathrm{out}})$ and, for $R_k = [x_1, y_1] \times [x_2, y_2]$,
   $$\mu^{\mathrm{lo}}(R_k) \;:=\; \log^{\mathrm{lo}}\!\left(\frac{y_1(1 - x_1)}{x_1(1 - y_1)}\right)\cdot \log^{\mathrm{lo}}\!\left(\frac{y_2(1 - x_1 - x_2)}{x_2(1 - x_1 - y_2)}\right) \;\le\; \mu(R_k).$$

*Proof.*

**Step 1 (Endpoint-Minimum Property & Continuous Algebraic Dispersion Margin).** Since $g^{\mathrm{Twin}}$ and $g^{\mathrm{Gold}}$ are pointwise minima of affine functions on $[\frac{1}{1000}, \frac{495}{1000}]$, each $g$ is concave, so $\min_{\nu \in [\nu_{\mathrm{lo}}, \nu_{\mathrm{hi}}]} g(\nu) = \min(g(\nu_{\mathrm{lo}}), g(\nu_{\mathrm{hi}}))$. Because $t \mapsto \max(\frac{1}{2}, t)$ is non-decreasing, the endpoint-minimum property transfers identically to $\vartheta_{\mathrm{WF}}(\nu) = \max(\frac{1}{2}, g(\nu))$:
$$\min_{\nu \in [\nu_{\mathrm{lo}}, \nu_{\mathrm{hi}}]} \vartheta_{\mathrm{WF}}(\nu) \;=\; \min\bigl(\vartheta_{\mathrm{WF}}(\nu_{\mathrm{lo}}),\, \vartheta_{\mathrm{WF}}(\nu_{\mathrm{hi}})\bigr).$$
(In the certifier, `theta_wf_exact_q` applies integer floor division, which is strictly $\le$ the exact rational value.)

For every $\nu \in [\frac{1}{1000}, \frac{495}{1000}]$ with $\vartheta_{\mathrm{WF}}(\nu) > \frac{1}{2}$, define the pointwise capacities $q_1(\nu) := \nu - 20\eta$ and $q_2(\nu) := \vartheta_{\mathrm{WF}}(\nu) - \varepsilon_{\mathrm{WF}} - q_1(\nu)$ (where $\varepsilon_{\mathrm{WF}} = 100\eta = 10^{-4}$). Bounding each affine branch of $g(\nu) - \nu$ from below on $[\frac{1}{1000}, \frac{495}{1000}]$ before taking the minimum gives:
- $1 - 2\nu \ge 1 - 0.990 = 0.01$;
- Twin: $\frac{2 - 2\nu}{5} \ge \frac{1.01}{5} = 0.202$;
- Goldbach: $\frac{121/64 - 2\nu}{5} \ge 0.180125$ and $\frac{105/64 - 2\nu}{4} \ge 0.16265625$.

Therefore $q_1(\nu) \ge 0.00098 > 0$ and $q_2(\nu) \ge 0.01 - 80\eta = 0.00992 > 0$, while direct affine algebra verifies every dispersion inequality with strict continuous slack $\ge 19\eta$:
- **Twin (Pascadi Prop. 4.4, `twin_chen_pascadi_proof.md` `(2.3a)` with masked strict block $Q_3 = \frac{1}{2}$, so $\frac{1}{2} < q_3 \le 1$ isolates $q_3 = 1$ with $Q_3^2 = \frac{1}{4} < 1$):**
  $$q_1(\nu) = \nu - 20\eta \le \nu - \eta, \qquad 2\nu + q_2(\nu) \le 1 - 80\eta \le 1 - 15\eta, \qquad 2\nu + 5 q_2(\nu) \le 2 - 400\eta \le 2 - 40\eta.$$
- **Goldbach (Package #1 Theorem 1, `a2_233_384_spectral_proof.md` `(1.1)` + `(1.2b)` at $|a| = x$, $\theta = \frac{7}{32}$, closed block $Q_3 = 1$, $\frac{\theta}{2} = \frac{7}{64}$, $\frac{\theta}{2} + \frac{1}{4} = \frac{23}{64}$):**
  $$q_1(\nu) = \nu - 20\eta \le \nu - \eta, \qquad 2\nu + q_2(\nu) \le 1 - 80\eta \le 1 - 8\eta,$$
  $$\frac{7}{64} + \nu + q_1(\nu) + 5 q_2(\nu) \le 2 - 420\eta \le 2 - 15\eta, \qquad \frac{23}{64} + \nu + q_1(\nu) + 4 q_2(\nu) \le 2 - 340\eta \le 2 - 15\eta.$$
  Moreover, at any scale $X \in [x(\log x)^{-4}, x]$, $X \le |a| = x \le X(\log x)^4 < X^{1 + \eta/100}$ for sufficiently large $x$, so $N^2 Q_2 Q_3^2 < X^{1 - 8\eta} < |a|$ and **Remark 1.1 of Package #1** implies the second line of `(1.2b)` automatically from the first line. (Supplementing this continuous affine-algebraic proof, the certifier re-verifies `verify_wf_dispersion_margin_exact` at 495 uniform millionth-grid points plus nearest-millionth breakpoint samples `166667, 375000` for Twin and `203125, 320312, 320313, 393229` for Goldbach.)

**Step 2 (Micro-Box Decoupling, 4 Groupings, Full-$q$ Siegel–Walfisz, and Pure 2-Factor Coefficient Separation).** Fix a rectangle $R = [x_1, y_1] \times [x_2, y_2]$ with $k_1 \le x_1 < y_1 \le x_2 < y_2 \le \frac{1 - y_1}{2}$, and fix an auxiliary Iwaniec sieve parameter $\rho \in (0, 10^{-9})$ ($\tau := \rho^9$). Discard triples with $p_1 p_2 p_3 \le x(\log x)^{-4}$ (at most $x(\log x)^{-4} = o(\Pi(x))$ integers). Set $C := 20$, $\Delta := 1 + (\log x)^{-C}$, and cover $[x^{x_1}, x^{y_1}]$, $[x^{x_2}, x^{y_2}]$, and $[x^{x_2}, x^{1 - x_1 - x_2}]$ by $O((\log x)^{C+1})$ multiplicative micro-intervals $I_i = (P_i, \Delta P_i]$, $J_j = (Q_j, \Delta Q_j]$, $K_k = (R_k, \Delta R_k]$, yielding $O((\log x)^{3C+3})$ micro-boxes $B_{i,j,k} = I_i \times J_j \times K_k$.

- *Boundary/overlap micro-boxes:* Any micro-box with $P_i Q_j R_k \Delta^3 > x$, $P_i Q_j R_k < x(\log x)^{-4}$, $\Delta P_i \ge Q_j$, or $\Delta Q_j \ge R_k$ confines $p_1 p_2 p_3$ to $(\Delta^{-3} x, x] \cup [1, \Delta^3 x(\log x)^{-4}]$ or confines $p_2 \in (p_1, \Delta^2 p_1]$ or $p_3 \in (p_2, \Delta^2 p_2]$ (in particular absorbing triples on the simplex boundary walls $t_1 = t_2$ and $t_2 = \frac{1 - t_1}{2}$); summing trivially over all boundary/overlap micro-boxes gives $O(x(\log x)^{-4} + x(\log x)^{-C+1}) = o(\Pi(x))$.
- *Interior micro-boxes:* On every remaining interior micro-box $B_{i,j,k}$, we have $X := P_i Q_j R_k \in [x(\log x)^{-4}, x]$, $P_i Q_j R_k \Delta^3 \le x$, and **strictly disjoint** intervals $I_i < J_j < K_k$. Hence every $(p_1, p_2, p_3) \in B_{i,j,k}$ obeys $p_1 < p_2 < p_3$ and $p_1 p_2 p_3 \in (X, \Delta^3 X] \subset [X, 2X]$. Select the winning bilinear grouping $(u, v) \in \{(p_1, p_2 p_3), (p_2, p_1 p_3), (p_3, p_1 p_2), (p_1 p_2, p_3)\}$ achieving $\vartheta_{\mathrm{eff}}(R)$:
  1. *Strict $1$-boundedness & roughness:* Strict disjointness of $I_i, J_j, K_k$ ensures unique factorization of any product $p_a p_b$ across two intervals, so $\alpha_u, \beta_v \in \{0, 1\}$ are strictly $1$-bounded on dyadic ranges $[U, 2U] \times [V, 2V]$ ($UV = X$), with $P^-(u) \ge x^{k_1} \gg X^{1/(\log\log X)^3}$.
  2. *Full-$q$ Uniform Siegel–Walfisz (`Lichtman arXiv:2309.08522` Def. 2.1 `(2.2)`):* Fix any target exponent $A_0 > 0$, and split $q \ge 1$ at $Q_{\mathrm{SW}} := (\log X)^{A_0 + 2}$:
     - For $q > Q_{\mathrm{SW}}$, since $\alpha_u \in \{0, 1\}$ is supported on $(U, \Delta^2 U] \subset [U, 2U]$, the trivial congruence discrepancy bound gives
       $$\left|\sum_{\substack{u \equiv b \pmod q \\ (u, d) = 1}} \alpha_u - \frac{1}{\varphi(q)} \sum_{(u, qd) = 1} \alpha_u\right| \;\ll\; \frac{U}{q} + 1 + \frac{U}{\varphi(q)} \;\ll\; \frac{U \log\log X}{Q_{\mathrm{SW}}} \;\ll\; \frac{U}{(\log X)^{A_0}}.$$
     - For $1 \le q \le Q_{\mathrm{SW}}$ and any $d \ge 1$, $(b, q) = 1$: for single-prime groupings ($u = p_1, p_2, p_3$), dropping at most $\omega(d) \le \tau(d)$ primes dividing $d$ and applying classical Siegel–Walfisz to the endpoints $U, \Delta U$ at exponent $A' := C + A_0$ gives discrepancy $\ll_{A_0} U \tau(d)(\log X)^{-A_0}$. For the semiprime grouping ($u = p_1 p_2$, $p_1 \in I_i$, $p_2 \in J_j$),
       $$\sum_{\substack{p_1 \in I_i,\; p_2 \in J_j \\ p_1 p_2 \equiv b \pmod q,\; (p_1 p_2, d) = 1}} 1 \;=\; \sum_{\substack{p_1 \in I_i \\ (p_1, qd) = 1}} \sum_{\substack{p_2 \in J_j \\ p_2 \equiv b\overline{p_1} \pmod q,\; (p_2, d) = 1}} 1.$$
       For each fixed $p_1 \in I_i$ with $(p_1, qd) = 1$, discarding at most $\omega(d) \le \tau(d)$ primes $p_2 \mid d$ and applying classical Siegel–Walfisz to $p_2 \in J_j$ yields $\frac{1}{\varphi(q)} \sum_{p_2 \in J_j,\, (p_2, qd) = 1} 1 + O_{A_0}(Q_j(\log X)^{-A'} + \omega(d))$; **summing this over all $p_1 \in I_i$ with $(p_1, qd) = 1$** assembles the exact semiprime main term $\frac{1}{\varphi(q)}\sum_{(p_1 p_2, qd) = 1} \alpha_{p_1 p_2}$ with total error $\ll_{A_0} P_i Q_j (\log X)^{-A'} + P_i \omega(d) \ll_{A_0} U \tau(d)(\log X)^{-A_0}$ (since $P_i \le U x^{-k_1}$).
  3. *Cell-matched capacities $(q_1, q_2^{\mathrm{cell}})$ & base conversion $x \to X$:* Let $\nu := \frac{\log U}{\log x}$. On the winning grouping $[\nu_{\mathrm{lo}}, \nu_{\mathrm{hi}}] \subseteq [\frac{1}{1000}, \frac{495}{1000}]$, we have $\nu \in [\nu_{\mathrm{lo}} - o(1), \nu_{\mathrm{hi}} + o(1)]$ (for $u = p_3$, $R_k > Q_j \ge x^{x_2}$ and $x^{1 - y_1 - y_2}(\log x)^{-4} \le R_k \le x^{1 - x_1 - x_2}$). Apply Iwaniec's upper linear sieve $\tilde{\lambda}_c^+(D, z; \rho)$ (`twin_chen_pascadi_proof.md` **(I3)**) to $\mathcal{A}_{i,j,k} := \{uv - 2\}$ (Twin, $p > 2$) or $\{N_{\mathrm{Gold}} - uv\}$ (Goldbach, $p \nmid N_{\mathrm{Gold}}$) at cell level $D := x^{\vartheta_{\mathrm{eff}}(R)}$ and cutoff $z := D^{1/2}$ ($s = 2$, $F(2) = e^\gamma$, primes $\le z \le x^{1/3}$ contribute $O(x^{1/3}) = o(\Pi(x))$ across all boxes).
     - If $\vartheta_{\mathrm{eff}}(R) = \frac{1}{2} - \varepsilon_{\mathrm{WF}}$, the enlarged support $c \le D^{1 + \tau + \rho} < X^{1/2 - \varepsilon_{\mathrm{WF}}/2}$ is bounded directly by Iwaniec–Kowalski Theorem 17.4 / BFI Theorem 0(b) at exponent $A := 3C + 10$.
     - If $\vartheta_{\mathrm{eff}}(R) > \frac{1}{2} - \varepsilon_{\mathrm{WF}}$, set the **cell-matched** capacities $q_1 := \nu - 20\eta$ and $q_2^{\mathrm{cell}} := \vartheta_{\mathrm{eff}}(R) - q_1$, so that **$x^{q_1 + q_2^{\mathrm{cell}}} = D$ holds identically**! Since $\vartheta_{\mathrm{WF}}$ is $1$-Lipschitz and $\vartheta_{\mathrm{eff}}(R) \le \vartheta_{\mathrm{WF}}(\nu) - \varepsilon_{\mathrm{WF}} + o(1)$, we have $q_2^{\mathrm{cell}} \le q_2(\nu) + o(1)$ while $q_2^{\mathrm{cell}} \ge \frac{1}{2} - \varepsilon_{\mathrm{WF}} - (\nu - 20\eta) \ge 0.00492 > 0$. Because every inequality in `(2.3a)` and `(1.1)+(1.2b)` is non-decreasing in $q_2$, replacing $q_2(\nu)$ by $q_2^{\mathrm{cell}}$ and converting exponents from base $x$ to base $X \in [x(\log x)^{-4}, x]$ (costing $O(\frac{\log\log x}{\log x}) = o(1)$) preserves every inequality of Step 1 with strict slack $> 18\eta$.
  4. *Pure 2-factor greedy partition & exact coefficient separation:* For each of the $O_\rho(1)$ Iwaniec well-factorable mesh vectors $\vec{Q} = (Q_1', \dots, Q_m') \in \mathbf{D}_m^+(D; \tau)$ ($m \le \rho^{-2}$, $Q_1' \ge \dots \ge Q_m' \ge D^{\rho^2}$, $Q_1' \cdots Q_{j-1}' (Q_j')^2 \le D = x^{q_1 + q_2^{\mathrm{cell}}}$), Friedlander–Iwaniec *Opera de Cribro* Lemma 12.16 greedily partitions $\{1, \dots, m\} = I_1 \sqcup I_2$ with $\prod_{I_1} Q_j' \le x^{q_1}$ and $\prod_{I_2} Q_j' \le x^{q_2^{\mathrm{cell}}}$ (if $Q_j'$ failed to fit in both groups, then $Q_1' \cdots Q_{j-1}' (Q_j')^2 > x^{q_1 + q_2^{\mathrm{cell}}} = D$, contradiction). Next, execute the exact frozen coefficient-separation step of `twin_chen_pascadi_proof.md` line 272 (here with two groups $I_1, I_2$):
     - Retain the exact symmetry scalar $\frac{1}{\prod_J m_J!}$ for repeated mesh intervals;
     - Separate residual squarefreeness $\prod_{1 \le a < b \le m} \mathbf{1}_{r_a \neq r_b}$ across repeated slots (including any straddling $I_1$ and $I_2$) via finite Fourier inversion on $\mathbb{Z}/M_0\mathbb{Z}$ ($M_0 := 4\lceil x \rceil + 1$, total $\ell^1$-weight $\le 2^{\binom{m}{2}} = O_\rho(1)$, zero extra $\log x$ factor!), attaching each unimodular phase to its prime slot;
     - Absorb Iwaniec's smooth factor $\gamma_{c_2}$ ($P^+(c_2) < D^{\rho^2}$, $c_2 \le D^\rho \le x^\rho$) into the first group $I_1$, forming separated convolutions $\widetilde{\gamma}_{d_1}$ supported on $d_1 = (\prod_{j \in I_1} r_j) c_2 \le Q_1^{\mathrm{hi}} := x^{q_1(1+\tau) + \rho}$ and $\widetilde{\lambda}_{d_2}$ supported on $d_2 = \prod_{j \in I_2} r_j \le Q_2^{\mathrm{hi}} := x^{q_2^{\mathrm{cell}}(1+\tau)}$ (leaving the third factor to be the singleton $q_3 = 1$, represented by masked strict block $Q_3 = \frac{1}{2}$ in Pascadi Prop. 4.4 and closed block $Q_3 = 1$ in Package #1 Theorem 1!). Because $P^-(r_j) \ge D^{\rho^2} > P^+(c_2)$, $c_2$ is uniquely recoverable from $d_1$, so the grouped representation multiplicity of $d_1$ and $d_2$ is at most $|I_1|! \le m! = O_\rho(1)$ and $|I_2|! \le m! = O_\rho(1)$ respectively; dividing by $m!$ restores strict $1$-boundedness and pulls $O_\rho(1)$ outside.
     - Since $2\tau + \rho < 3\times 10^{-9} \ll 18\eta$, partitioning $[1, Q_1^{\mathrm{hi}}] \times [1, Q_2^{\mathrm{hi}}]$ into $O((\log x)^2)$ masked dyadic blocks and invoking Pascadi Prop. 4.4 `(2.3b)` (Twin) or Package #1 Theorem 1 `(1.3)` (Goldbach) at scale $X$, parameter $\eta = 10^{-6}$, and exponent $A := 3C + 10$ bounds the total remainder summed over all $O((\log x)^{3C+3})$ interior micro-boxes, $O_\rho(1)$ Iwaniec boxes, and $O((\log x)^2)$ dyadic blocks by $O_{\rho, \eta}(x(\log x)^{-5}) = o(\Pi(x))$.
     - Coprimality replacement $\mathbf{1}_{(uv, d) = 1} \to 1$ in the main term costs $O(x^{1 - k_1 + o(1)}) = o(\Pi(x))$, and summing the main terms $|\mathcal{A}_{i,j,k}| \cdot V(z)(F(2) + O(\rho)) = |\mathcal{A}_{i,j,k}| \cdot \frac{(2 + O(\rho)) 2 C_2 \mathfrak{S}^{\bullet}}{\vartheta_{\mathrm{eff}}(R) \log x}$ over all interior micro-boxes in $R$ (using $\sum |\mathcal{A}_{i,j,k}| = (1 + o(1))\frac{x}{\log x}\mu(R)$ by the Prime Number Theorem), taking $\limsup_{x\to\infty}$, and letting $\rho \to 0^+$ yields Part 1 (min'd with $C_{\mathrm{sw}}^{\mathrm{hi}}$ from Step 3 below).

**Step 3 (Localized Switching Corollary of Frozen Proposition 2.2 & Disjoint-Interior Saving Identity).** Let $D_{\mathrm{in}} \subseteq D \subseteq D_{\mathrm{out}} \subseteq \mathcal{T}_3$ be regular rational polygonal enclosures of $D$, and form the Jordan-measurable polygonal complement $E := D_{\mathrm{out}} \setminus \bigcup_{k=1}^M R_k^{\circ}$ (which may retain 1D boundary segments and vertices). Let $\mathcal{T}_E$ be the masked switching tuple family of ordered triples $(p_1, p_2, p_3)$ with $p_1 < p_2 < p_3$, $(t_1, t_2) \in E$, and $p_1 p_2 p_3 \in (x(\log x)^{-4}, x]$. Because $E$ is cut out by $O(1)$ fixed rational linear faces (those of $D_{\mathrm{out}}$ and $\{R_k\}_{k=1}^M$), carrying the indicator mask $\mathbf{1}_{(t_1, t_2) \in E}$ directly through frozen **Proposition 2.2** of `twin_chen_pascadi_proof.md` (Twin) and `goldbach_chen_v2_233_384_proof.md` (Goldbach) — where micro-boxes straddling any of the $O(1)$ fixed linear faces contribute $O(x(\log x)^{-B+4}) = o(\Pi(x))$ exactly as in Step 1 of frozen Proposition 2.2 — yields
$$\#\{(p_1, p_2, p_3) \in \mathcal{T}_E : p_1 p_2 p_3 \in \mathcal{B}(x)\} \;\le\; \bigl(C_{\mathrm{sw}}^{\mathrm{hi}} + O(\rho) + o_\rho(1)\bigr)\frac{2 C_2 \mathfrak{S}^{\bullet} X(\mathcal{T}_E)}{\log x} + o_\rho(\Pi(x)).$$
By the Prime Number Theorem on the Jordan-measurable polygonal set $E$ (covering both $\mu(E) > 0$ and the null-measure case $\mu(E) = 0$),
$$X(\mathcal{T}_E) \;=\; \frac{x}{\log x}\bigl(\mu(E) + o(1)\bigr) \;=\; \frac{x}{\log x}\left(\mu(D_{\mathrm{out}}) - \sum_{k=1}^M \mu(R_k) + o(1)\right).$$
Moreover, any triple lying on a fixed shared horizontal or vertical tile face $t_1 = r$ or $t_2 = r$ ($r \ge k_1$) fixes a prime factor to the single value $x^r$ (if prime at all), contributing at most $O(x^{1 - r}) = o(\Pi(x))$ integers across all $O(1)$ fixed faces. Since $D \subseteq D_{\mathrm{out}} = E \cup \bigcup_{k=1}^M R_k^{\circ} \subseteq E \cup \bigcup_{k=1}^M R_k$, domination gives $N(D) \le N(E) + \sum_{k=1}^M N(R_k) + o(\Pi(x))$. Combining with Part 1 and letting $\rho \to 0^+$ yields
$$\limsup_{x\to\infty} \frac{N(D)}{\Pi(x)} \;\le\; C_{\mathrm{sw}}^{\mathrm{hi}}\,\mu(D_{\mathrm{out}}) - \sum_{k=1}^M \bigl(C_{\mathrm{sw}}^{\mathrm{hi}} - C_{\mathrm{cell}}(R_k)\bigr)\,\mu(R_k) \;\le\; C_{\mathrm{sw}}^{\mathrm{hi}}\,H_3^{\mathrm{hi}}(D_{\mathrm{out}}) - \sum_{k=1}^M \bigl(C_{\mathrm{sw}}^{\mathrm{hi}} - C_{\mathrm{cell}}(R_k)\bigr)\,\mu^{\mathrm{lo}}(R_k),$$
since $C_{\mathrm{sw}}^{\mathrm{hi}} - C_{\mathrm{cell}}(R_k) \ge 0$ and $\mu(R_k) = \int_{x_1}^{y_1} \frac{dt_1}{t_1(1-t_1)} \log\frac{y_2(1-t_1-x_2)}{x_2(1-t_1-y_2)}$ is strictly increasing in $t_1$ inside the logarithm, whence evaluating at $t_1 = x_1$ gives $\mu^{\mathrm{lo}}(R_k) \le \mu(R_k)$. $\square$

---

## 3. Theorem 1: Unconditional Fixed-$\nu$ Bilinear $S_{12}', S_{13}', S_{14}'$ Compression & Downstream Upgrades

### Identification of $S_{12}', S_{13}', S_{14}'$ with Ordered $P_3$ Counts (Including $S_{13}'$ Multiplicity-2 Strip)

Recall the frozen definitions (`twin_chen_pascadi_proof.md` `(3.1)` lines 345–347; `goldbach_chen_v2_233_384_proof.md` §3):
$$S_{12}' := \sum_{x^{k_1} \le p_1 < x^{1/3} \le p_2 < (x/p_1)^{1/2}} S(\mathcal{B}_{p_1 p_2};\, p_2), \qquad S_{14}' := \sum_{x^{t_c} \le p_1 < p_2 < (x/p_1)^{1/2}} S(\mathcal{B}_{p_1 p_2};\, p_2),$$
$$S_{13}' := \sum_{x^{k_2} \le p_1 < x^{t_c} \le p_2 < (x/p_1)^{1/2}} S\bigl(\mathcal{B}_{p_1 p_2};\, (x/(p_1 p_2))^{1/2}\bigr).$$
Up to $O(x^{1 - k_1} + x(\log x)^{-4}) = o(\Pi(x))$ non-squarefree elements and elements $\le x(\log x)^{-4}$:
- In $S_{12}'$ and $S_{14}'$, the sifting cutoff $P^-(n/(p_1 p_2)) \ge p_2$ forces $p_1 < p_2 < p_3$ uniquely ($k_1 + 3 \cdot \frac{1}{3} > 1$ and $4 t_c > 1$ exclude $\Omega \ge 4$, while $p_1 p_2^2 < x$ excludes $P_2 \cap (x^{99/100}, x]$), so $S_{12}'(n), S_{14}'(n) \in \{0, 1\}$ identically on squarefree $n \in (x(\log x)^{-4}, x]$.
- In $S_{13}'$, the cutoff $P^-(n/(p_1 p_2)) \ge (x/(p_1 p_2))^{1/2}$ forces $n/(p_1 p_2)$ to be a single prime $p_3$ (so $S_{13}'$ is supported on $P_3$), with $S_{13}'(n) \in \{0, 1, 2\}$: the second orientation $(p_1, p_3)$ with $p_1 < p_2 < p_3$ occurs **only** when $p_1 p_3^2 < x$. For $n = p_1 p_2 p_3 \in (x(\log x)^{-4}, x]$, dividing $p_1 p_3^2 < x$ by $p_1 p_2 p_3 > x(\log x)^{-4}$ gives $1 < p_3 / p_2 < (\log x)^4$, whence $p_1 p_2^2 > x(\log x)^{-8}$ and $p_2 \in \bigl(\sqrt{x/p_1}(\log x)^{-4},\, \sqrt{x/p_1}\bigr]$. For every fixed pair $(p_1, p_2)$ in this strip, $L := x / (p_1 p_2) \ge \sqrt{x/p_1} \ge x^{(1 - t_c)/2} \ge x^{0.36}$, so the classical 2-dimensional Selberg upper sieve (Halberstam–Richert, *Sieve Methods*, Theorem 5.7) applied to $m \mapsto m(p_1 p_2 m - 2)$ (Twin) or $m \mapsto m(N_{\mathrm{Gold}} - p_1 p_2 m)$ (Goldbach) on $m \le L$ bounds the count of primes $p_3 \le L$ with $p_1 p_2 p_3 \in \mathcal{B}(x)$ by $\ll \frac{\mathfrak{S}^{\bullet} x}{p_1 p_2 (\log x)^2}$ (since $\frac{p_i - 1}{p_i - 2} = 1 + O(x^{-k_2})$ for $p_1, p_2 \ge x^{k_2}$). Summing over primes $p_2 \in (\sqrt{x/p_1}(\log x)^{-4}, \sqrt{x/p_1}]$ by Mertens' theorem gives $\sum 1/p_2 \ll \frac{\log\log x}{\log x}$ uniformly in $p_1 \le x^{t_c}$, and summing $\sum_{p_1 \in [x^{k_2}, x^{t_c})} 1/p_1 = O(1)$ proves that the extra orientation $(p_1, p_3)$ contributes at most $O(\frac{\log\log x}{\log x}\Pi(x)) = o(\Pi(x))$!

Hence Lemma 2.1(2) applies rigorously to **all three** sums $S_{12}', S_{13}', S_{14}'$.

### Theorem 1A (Unconditional Fixed-$\nu$ Bilinear Compression of $S_{12}', S_{13}', S_{14}'$, `scale=2`)

Applying Lemma 2.1(2) at `scale=2` ($n_1 = 128$, $n_2 = 96$, outward/inward separation $\frac{333333}{10^6} < \frac{1}{3} < \frac{333334}{10^6}$; for regions whose raw outer enclosure straddles $\frac{1}{3}$, such as $S_{12}'$ and bin $(4, 5)$, we set $D_{\mathrm{out}}$ to the intersection of the raw outer range with $\mathcal{T}_3$ so $D_{\mathrm{out}} \subseteq \mathcal{T}_3$ literally, and obtain the conservative upper bound $H_3^{\mathrm{hi}}(D_{\mathrm{out}})$ by integrating the strictly positive density over the larger raw outer range, while every inner saving rectangle in those two regions satisfies $b_{1,\mathrm{in}} \le \frac{333333}{10^6} < \frac{333334}{10^6} \le \alpha_{\mathrm{in}}$, and every inner saving rectangle across all regions obeys $y_1 \le x_2$) strictly improves every previous 1D switching certificate (`compute_switched_1D_upper`, which uses its own independent 1D quadrature; the certified saving below is the exact difference of certified upper bounds):

| Problem & Global $C_{\mathrm{sw}}$ | Term | Exact $H_3$ Enclosure $[H_3^{\mathrm{lo}}, H_3^{\mathrm{hi}}]$ | Previous 1D Certificate ($C_{\mathrm{sw}}$) | **New 2D Fixed-$\nu$ Bilinear** | Certified Saving $\ge$ | Effective $C_{\mathrm{eff}} := \frac{U_3^{\mathrm{hi}}}{H_3^{\mathrm{lo}}} \le$ |
|---|---|---|---:|---:|---:|---:|
| **Twin** ($C_{\mathrm{sw}} \le 3.282402$) | $S_{12}'$ | $[0.568576,\, 0.570287]$ | $\le 1.872085$ | **$\le 1.860726$** | $\ge 0.011359$ | $\le 3.272605$ |
| **Twin** ($C_{\mathrm{sw}} \le 3.282402$) | $S_{13}'$ | $[0.468926,\, 0.469294]$ | $\le 1.540450$ | **$\le 1.534738$** | $\ge 0.005711$ | $\le 3.272872$ |
| **Twin** ($C_{\mathrm{sw}} \le 3.282402$) | $S_{14}'$ | $[0.065496,\, 0.065744]$ | $\le 0.215824$ | **$\le 0.214186$** | $\ge 0.001638$ | $\le 3.270205$ |
| **Goldbach** ($C_{\mathrm{sw}} \le 3.366703$) | $S_{12}'$ | $[0.587528,\, 0.589286]$ | $\le 1.984137$ | **$\le 1.975846$** | $\ge 0.008291$ | $\le 3.362977$ |
| **Goldbach** ($C_{\mathrm{sw}} \le 3.366703$) | $S_{13}'$ | $[0.513318,\, 0.513605]$ | $\le 1.729187$ | **$\le 1.725307$** | $\ge 0.003879$ | $\le 3.361086$ |
| **Goldbach** ($C_{\mathrm{sw}} \le 3.366703$) | $S_{14}'$ | $[0.112617,\, 0.113040]$ | $\le 0.380617$ | **$\le 0.379007$** | $\ge 0.001609$ | $\le 3.365441$ |

*(Peak dispersion sample at $\varepsilon_{\mathrm{WF}} = 10^{-4}$: Twin at $\nu = \frac{375000}{10^6}$ gives $\vartheta_{\mathrm{eff}} \ge \frac{624900}{10^6} \implies 2/\vartheta_{\mathrm{eff}} \le 3.200513$; Goldbach at $\nu = \frac{393229}{10^6}$ gives $\vartheta_{\mathrm{eff}} \ge \frac{606670}{10^6} \implies 2/\vartheta_{\mathrm{eff}} \le 3.296686$.)*

### Theorem 1B (Unconditional Downstream Upgrades to Chen Bounds & Package #38 Siegel-Zero Thresholds)

Substituting Theorem 1A's upgraded $(S_{12}', S_{13}', S_{14}')$ directly into the exact combinatorial weight vectors of Package #38 Theorem 1A ($c_{\mathrm{jump}}^{\mathrm{Twin}}$, $c_{\mathrm{jump}}^{\mathrm{Gold}}$ with $w_0 = 0$, $a = k_2$, verified $W_c \le 0$ on all rough squarefree $\Omega \ge 3$ at `hi_cut = 0, conservative_s13 = True`), Package #38 Theorem 1B ($c_{\mathrm{Siegel}}^*$, $a = k_1$, verified $W_c \le 0$ on rough squarefree $\Omega \ge 3$ in $(x^{99/100}, x]$), and Classical Tied Chen ($c_{\mathrm{Chen}}$, $a = k_1$, verified identically) strictly upgrades every unconditional lower bound $L(W_c)$ and every conditional Siegel-zero / pretentious parity-breaking threshold of Package #38 Theorem 1 and Corollary 1C.

Explicitly, for any fixed $\delta \in (0, a)$ and any sequence of primitive real Dirichlet characters $\chi_j \pmod{q_j}$ ($q_j \to \infty$) along scales $x_j$ satisfying $3 \le q_j \le x_j^{a - \delta}$ (in particular the conductor-scale choice $x_j := \lceil q_j^{1/(a-\delta)} \rceil$ for Twin Primes or even $N_j := 2\lceil \frac{1}{2} q_j^{1/(a-\delta)} \rceil$ for Goldbach), if $\delta_{\mathrm{corr}}(W_c, \chi_j) \le 0$ and **either**
$$\limsup_{j \to \infty} L(1, \chi_j)\log x_j \;<\; \Theta_x := \frac{L(W_c)}{2\mathcal{K}(W_c)} \qquad \Bigl(\text{equivalently, at } x_j \asymp q_j^{1/(a-\delta)}:\;\; \limsup_{j \to \infty} L(1, \chi_j)\log q_j \;<\; (a - \delta)\,\Theta_x = \frac{a - \delta}{a}\,\Theta_q\Bigr)$$
**or** $\limsup_{j \to \infty} \varepsilon_+(x_j; a) < \varepsilon_* := \frac{L(W_c)}{2\mathcal{J}(W_c)}$, then $\liminf_{j \to \infty} \Pi_1(x_j) / \Pi(x_j) > 0$. Here $\Theta_q := a\,\Theta_x$ denotes the **limiting conductor-scale threshold as $\delta \downarrow 0$**:

| Case | $L(W_c)$ Old $\to$ **New** (Gain) | $\Theta_x \ge$ | Limiting $\Theta_q = a\Theta_x$ Old $\to$ **New** | $\varepsilon_* \ge$ |
|---|---:|---:|---:|---:|
| **Twin (Pure $\frac{5}{8}$) — Conductor-Jump $w_0=0$ (1A)** | $0.900108 \to \mathbf{0.904602}$ ($+0.004493$) | $0.030064$ | $0.004532 \to \mathbf{0.004554}$ | $0.008833$ |
| **Goldbach ($\frac{233}{384}$) — Conductor-Jump $w_0=0$ (1A)** | $0.408406 \to \mathbf{0.412253}$ ($+0.003847$) | $0.013595$ | $0.001993 \to \mathbf{0.002012}$ | $0.004019$ |
| **Twin (Pascadi + FG) — Untied Siegel-Impr (1B)** | $1.184413 \to \mathbf{1.189302}$ ($+0.004889$) | $0.032908$ | $0.002874 \to \mathbf{0.002886}$ | $0.010158$ |
| **Twin (Pure $\frac{5}{8}$) — Untied Siegel-Impr (1B)** | $1.127218 \to \mathbf{1.132107}$ ($+0.004889$) | $0.031326$ | $0.002735 \to \mathbf{0.002747}$ | $0.009669$ |
| **Goldbach ($\frac{233}{384}$) — Untied Siegel-Impr (1B)** | $0.993845 \to \mathbf{0.997593}$ ($+0.003748$) | $0.026412$ | $0.002236 \to \mathbf{0.002245}$ | $0.008194$ |
| **Twin (Pascadi + FG) — Classical Chen** | $1.272818 \to \mathbf{1.277905}$ ($+0.005086$) | $0.032841$ | $0.002868 \to \mathbf{0.002880}$ | $0.010342$ |
| **Twin (Pure $\frac{5}{8}$) — Classical Chen** | $1.187026 \to \mathbf{1.192113}$ ($+0.005086$) | $0.030636$ | $0.002675 \to \mathbf{0.002686}$ | $0.009647$ |
| **Goldbach ($\frac{233}{384}$) — Classical Chen** | $1.048431 \to \mathbf{1.052279}$ ($+0.003847$) | $0.025982$ | $0.002200 \to \mathbf{0.002208}$ | $0.008225$ |

In particular, **Binary Goldbach Conductor-Jump ($w_0 = 0$) lifts its limiting conductor-scale threshold past $0.0020$** ($\Theta_q \ge 0.002012$, achieving $(a - \delta)\Theta_x > 0.0020$ for any fixed $0 < \delta \le 0.0005$), and **Twin Pure $\frac{5}{8}$ Conductor-Jump ($w_0 = 0$, ZERO Fouvry–Grupp)** rises to $\Theta_q \ge 0.004554$!

---

## 4. Theorem 2: Unconditional Zero-$P_3$-Conjecture Route A+B Inequalities & Off-Wall Witnessed Goldbach Farkas Dichotomy in $\mathcal{C}_{11}^{\mathrm{sep}}$

Recall from Package #36 §4 and Package #38 §4 the 11-variable pure-sign-separated Zero-$\Omega \ge 4$ cone ($c_{12} = c_{13} = c_{14} = 0$, variable order $(c_1, c_2, c_3, c_4, c_5,\; c_6, c_7, c_9, c_{10},\; c_{15}, c_{16})$):
$$\mathcal{C}_{11}^{\mathrm{sep}} := \Bigl\{c \in \mathbb{R}_{\ge 0}^{11} : W_c(n) \le 0 \text{ on all rough sqfree } \Omega(n) \ge 4,\;\; W_c(n) \ge 0 \text{ on all rough sqfree } n \in (P_2 \cup P_3) \cap (x^{99/100}, x]\Bigr\}.$$
Let $\mathcal{C}_{11}^{\mathrm{sep,geom}}$ denote Package #38's geometric cone cut out by **all** off-wall simplex tuples, and let
$$\mathcal{C}_{11}^{\mathrm{sep,wit}} \;:=\; \bigl\{c \in \mathbb{R}_{\ge 0}^{11} : A_{\mathrm{sep}} c \le 0\bigr\} \;\supseteq\; \mathcal{C}_{11}^{\mathrm{sep,geom}} \;\supseteq\; \mathcal{C}_{11}^{\mathrm{sep}}$$
denote the outer relaxation cut out by the pruned witnessed subset $A_{\mathrm{sep}}$ of extreme-$\Phi$ candidate rows strictly realizable off every interval wall and every $\Phi$-wall on the unit simplex $\sum t_i = 1$ ($83 + 12 = 95$ rows for Twin, $96 + 12 = 108$ rows for Goldbach). Every homogeneous Farkas upper ceiling certified over $\mathcal{C}_{11}^{\mathrm{sep,wit}}$ automatically holds on both $\mathcal{C}_{11}^{\mathrm{sep,geom}}$ and $\mathcal{C}_{11}^{\mathrm{sep}}$ (without asserting equality of the cones).

Fix the **universal $c_5 = 0$ pure-sign-separated weight vector**
$$w_{\mathrm{univ}} \;:=\; \left(\tfrac{3}{4},\, \tfrac{1}{4},\, \tfrac{1}{4},\, \tfrac{1}{4},\, 0;\; \tfrac{1}{2},\, \tfrac{1}{4},\, \tfrac{1}{4},\, \tfrac{1}{4};\; \tfrac{1}{4},\, \tfrac{1}{4}\right) \in \mathcal{C}_{11}^{\mathrm{sep}},$$
whose $P_2$ weights $(\frac{1}{4}, \frac{1}{2}, \frac{3}{4}, \frac{3}{4}, \frac{3}{4}, 1)$ are non-negative and monotone ($a = k_1$), and whose $P_3$ weight has **ZERO $\Phi$-wall** (since $c_5 = 0$, while $S_{16}$ vanishes identically on $P_2 \cup P_3$).

### Finite-$x$ Bin Majorant on $P_3 \cap (x^{99/100}, x]$

Consider any rough squarefree triple $n = p_1 p_2 p_3 \in (x^{99/100}, x]$ with $p_1 < p_2 < p_3$. Since $t_1 + t_2 + t_3 > \frac{99}{100}$ and $t_1 < t_2 < t_3$, we have $t_1 < \frac{1}{3}$ (so $b_1 \in \{0, 1, 2, 3, 4\}$), $t_1 + 2 t_2 < 1$ (so $t_2 < \frac{1 - t_1}{2}$ and $b_2 \in \{b_1, \dots, 5\}$), and $t_3 > \frac{99}{300} = 0.33 > t_{\mathrm{sp}}$ (since $t_{\mathrm{sp}} = 0.285709$ Twin, $0.269$ Goldbach), so the true bin of $p_3$ lies in $\{4, 5\}$. Replacing the true bin of $p_3$ by bin $5$ ($[\frac{1}{3}, 1)$) drops the subtraction $-c_{10}\mathbf{1}_{\mathrm{bin}(p_3) = 4} \le 0$ (since $c_{10} = \frac{1}{4} \ge 0$), yielding the **pointwise non-negative majorant**
$$W_{w_{\mathrm{univ}}}(p_1 p_2 p_3) \;\le\; W_{b_1, b_2}^{\mathrm{maj}} \;:=\; W_{w_{\mathrm{univ}}}\bigl((b_1, b_2, 5)\bigr) \qquad \bigl(\forall\; n = p_1 p_2 p_3 \in P_3 \cap (x^{99/100}, x]\bigr),$$
which simultaneously equals the exact limiting-simplex weight on $t_1 + t_2 + t_3 = 1$ (where $t_3 > \frac{1}{3}$ always). Across the **20** possible bin pairs $(b_1, b_2)$ with $0 \le b_1 \le 4$ and $b_1 \le b_2 \le 5$ (15 with $b_2 \le 4$ plus 5 with $b_2 = 5$), exactly **14** have $W_{b_1, b_2}^{\mathrm{maj}} > 0$ and **6** have $W_{b_1, b_2}^{\mathrm{maj}} = 0$.

### Unconditional Zero-$P_2$-Conjecture, Zero-$P_3$-Conjecture Route A+B Inequality

Fix $\delta \in (0, k_1)$ and a sequence of scales $x \to \infty$ equipped with primitive real Dirichlet characters $\chi \pmod q$ ($3 \le q \le x^{k_1 - \delta}$). Summing $W_{w_{\mathrm{univ}}}(n)\,\frac{1 - \chi(n)}{2}$ over $n \in \mathcal{B}(x)$:
1. By definition of $L(w_{\mathrm{univ}}) := b_{11} \cdot w_{\mathrm{univ}}$ and $\delta_{\mathrm{corr}}(w_{\mathrm{univ}}, \chi) := \limsup_{x\to\infty} \frac{1}{\Pi(x)} \sum_{n \in \mathcal{B}(x)} W_{w_{\mathrm{univ}}}(n)\chi(n)$,
   $$\liminf_{x \to \infty} \frac{1}{\Pi(x)} \sum_{n \in \mathcal{B}(x)} W_{w_{\mathrm{univ}}}(n)\,\frac{1 - \chi(n)}{2} \;\ge\; \frac{1}{2} L(w_{\mathrm{univ}}) - \frac{1}{2} \delta_{\mathrm{corr}}(w_{\mathrm{univ}}, \chi).$$
2. Partitioning rough squarefree $n \in \mathcal{B}(x) \cap (x^{99/100}, x]$ by $\Omega(n)$ (with exceptional set contributing $o(\Pi(x))$):
   - **$\Omega(n) = 1$ (primes):** $W(p') = 1$ and $\frac{1 - \chi(p')}{2} \le 1$, contributing $\le \Pi_1(x)$;
   - **$\Omega(n) \ge 4$:** $W(n) \le 0$ and $\frac{1 - \chi(n)}{2} \ge 0$, contributing $\le 0$;
   - **$\Omega(n) = 2$ ($P_2$):** by Package #38 Lemma 2.1(2)–(3) (citing Package #37 Lemmas 2.1–2.4 and the exact ramified-prime identity for $\varepsilon_+(x; k_1)$), the contribution is at most $\Pi(x)\bigl(\mathcal{K}(w_{\mathrm{univ}})\,L(1, \chi)\log x + o(1)\bigr)$ and at most $\Pi(x)\bigl(\mathcal{J}(w_{\mathrm{univ}})\,\varepsilon_+(x; k_1) + o(1)\bigr)$;
   - **$\Omega(n) = 3$ ($P_3$):** since $0 \le W_{w_{\mathrm{univ}}}(n) \le W_{b_1, b_2}^{\mathrm{maj}}$ and $\frac{1 - \chi(n)}{2} \le 1$ **pointwise for every integer $n$** (using **ZERO** character hypothesis on $P_3$ and **ZERO** $P_3$ conjecture!), Lemma 2.1(2) applied bin-by-bin to the 14 positive-weight bin regions $(b_1, b_2)$ gives
     $$\sum_{\substack{n \in \mathcal{B}(x) \cap P_3 \\ n \in (x^{99/100}, x]}} W_{w_{\mathrm{univ}}}(n)\,\frac{1 - \chi(n)}{2} \;\le\; \sum_{W_{b_1, b_2}^{\mathrm{maj}} > 0} W_{b_1, b_2}^{\mathrm{maj}} \, N\bigl(\text{bin }(b_1, b_2)\bigr) \;\le\; \Pi(x)\Bigl(U_3^{\mathrm{bilin}}(w_{\mathrm{univ}}) + o(1)\Bigr).$$

Combining (1) and (2) establishes the **unconditional Zero-$P_2$-conjecture, Zero-$P_3$-conjecture Route A+B lower inequality**:
$$\liminf_{x \to \infty} \frac{\Pi_1(x)}{\Pi(x)} \;\ge\; M_{\mathrm{Liou}}^{\mathrm{uncond}}(w_{\mathrm{univ}}) - \frac{1}{2}\delta_{\mathrm{corr}}(w_{\mathrm{univ}}, \chi) - \mathcal{K}(w_{\mathrm{univ}})\,\limsup_{x\to\infty}\bigl(L(1,\chi)\log x\bigr),$$
with $M_{\mathrm{Liou}}^{\mathrm{uncond}}(w_{\mathrm{univ}}) := \frac{1}{2} L(w_{\mathrm{univ}}) - U_3^{\mathrm{bilin}}(w_{\mathrm{univ}})$ (and identically with $\mathcal{J}(w_{\mathrm{univ}})\,\limsup \varepsilon_+(x; k_1)$). Whenever $M_{\mathrm{Liou}}^{\mathrm{uncond}}(w_{\mathrm{univ}}) > 0$, this yields a **conditional positive-density parity-breaking corollary**: $\liminf_{x\to\infty} \Pi_1(x)/\Pi(x) > 0$ along any sequence $(x, \chi \pmod q)$ ($3 \le q \le x^{k_1 - \delta}$) satisfying
$$\tfrac{1}{2}\delta_{\mathrm{corr}}(w_{\mathrm{univ}}, \chi) + \mathcal{K}(w_{\mathrm{univ}})\,\limsup_{x\to\infty}\bigl(L(1,\chi)\log x\bigr) \;<\; M_{\mathrm{Liou}}^{\mathrm{uncond}}(w_{\mathrm{univ}})$$
(in particular, whenever $\delta_{\mathrm{corr}}(w_{\mathrm{univ}}, \chi) \le 0$ and $\limsup L(1,\chi)\log x < \Theta_x := M_{\mathrm{Liou}}^{\mathrm{uncond}} / \mathcal{K}$, with limiting conductor-scale threshold $\Theta_q := k_1 \Theta_x$ and fixed-$\delta$ threshold $\frac{k_1 - \delta}{k_1}\Theta_q$ at $x_j \asymp q_j^{1/(k_1 - \delta)}$; or whenever $\delta_{\mathrm{corr}} \le 0$ and $\limsup \varepsilon_+(x; k_1) < \varepsilon_* := M_{\mathrm{Liou}}^{\mathrm{uncond}} / \mathcal{J}$).

### Theorem 2 (Unconditional Zero-$P_3$-Conjecture Twin Route A+B Inequalities & Off-Wall Witnessed Goldbach Farkas Dichotomy, `scale=2`)

For the frozen certified objective $b_{11} \in \mathbb{Q}^{11}$, define the exact Route A+B $P_3$-capacity over $\mathcal{C}_{11}^{\mathrm{sep,wit}}$:
$$\rho_{3,\mathrm{Siegel}}^*(b_{11}) \;:=\; \sup_{\substack{c \in \mathcal{C}_{11}^{\mathrm{sep,wit}} \\ H_3^{\mathrm{exact}}(c) > 0}} \frac{\frac{1}{2}\, b_{11} \cdot c}{H_3^{\mathrm{exact}}(c)}.$$
*(For any $\tau > 0$, an exact non-negative dual $y \in \mathbb{Q}_{\ge 0}^{|A_{\mathrm{sep}}|}$ satisfying $A_{\mathrm{sep}}^T y \ge \frac{1}{2} b_{11} - \tau h_3^{\mathrm{lo}}$ proves $\frac{1}{2} b_{11}\cdot c - \tau H_3^{\mathrm{exact}}(c) \le (\frac{1}{2} b_{11} - \tau h_3^{\mathrm{lo}})\cdot c \le y^T A_{\mathrm{sep}} c \le 0$ for all $c \in \mathcal{C}_{11}^{\mathrm{sep,wit}}$, hence $\rho_{3,\mathrm{Siegel}}^*(b_{11}) \le \tau$ on $\mathcal{C}_{11}^{\mathrm{sep,wit}} \supseteq \mathcal{C}_{11}^{\mathrm{sep,geom}} \supseteq \mathcal{C}_{11}^{\mathrm{sep}}$!)*

Running `certify_p3_bilinear_compression_exact_Q.py` at default `scale=2` certifies:

| Problem | $\frac{1}{2} L(w_{\mathrm{univ}}) \ge$ | $H_3(w_{\mathrm{univ}})$ Bracket | $U_3^{\mathrm{bilin}}(w_{\mathrm{univ}}) \le$ (Eff. $\rho_3^{\mathrm{uncond}} \le$) | $\rho_{3,\mathrm{Siegel}}^*(b_{11})$ Bracket (Off-Wall Dual) | Certified Outcome (for Frozen $b_{11}$ in $\mathcal{C}_{11}^{\mathrm{sep}}$) |
|---|---:|---|---:|---|---|
| **Twin (Pascadi + FG)** | $1.175917$ | $[0.339186,\, 0.342144]$ | $1.110023$ ($\le 3.272607\times\mathrm{HL}$) | $[3.436911,\, 3.5407]$ (`9/9`) | **UNCONDITIONAL INEQUALITY WITH $M_{\mathrm{Liou}} > 0$**: $M_{\mathrm{Liou}} \ge +0.065895$, cond. thresholds $\Theta_x \ge 0.003312$, limiting $\Theta_q \ge 0.000290$, $\varepsilon_* \ge 0.001042$ |
| **Twin (Pure $\frac{5}{8}$)** | $1.133021$ | $[0.339186,\, 0.342144]$ | $1.110023$ ($\le 3.272607\times\mathrm{HL}$) | $[3.311537,\, 3.3641]$ (`9/9`) | **UNCONDITIONAL INEQUALITY WITH $M_{\mathrm{Liou}} > 0$**: $M_{\mathrm{Liou}} \ge +0.022999$, cond. thresholds $\Theta_x \ge 0.001156$, limiting $\Theta_q \ge 0.000101$, $\varepsilon_* \ge 0.000363$ |
| **Goldbach ($\frac{233}{384}$)** | $1.111128$ | $[0.349888,\, 0.353043]$ | $1.176476$ ($\le 3.362433\times\mathrm{HL}$) | $[3.147290,\, 3.1982]$ (`9/9`) | **EXACT FARKAS DICHOTOMY**: dual $\tau_{\mathrm{Siegel}}^{\mathrm{hi}} \le 3.1982 < \frac{768}{233}$ and primal $\ge 3.147290 > 3$ $\implies$ critical level $\vartheta_{P_3}^{\mathrm{Siegel}} := 2/\rho_{3,\mathrm{Siegel}}^*(b_{11}) \in [0.625351,\, 0.635468] < \frac{2}{3}$ |

**Remark (Sharp Separation of Twin vs. Goldbach under Frozen $b_{11}$ in $\mathcal{C}_{11}^{\mathrm{sep}}$).**
1. For **Twin Primes** — **even on 100% Pure Pascadi $\frac{5}{8}$ with ZERO Fouvry–Grupp input** — Theorem 2 completely eliminates the coarse-$P_3$ hypothesis of Package #38 Theorem 3 inside $\mathcal{C}_{11}^{\mathrm{sep}}$ ($c_{12} = c_{13} = c_{14} = 0$, ZERO $P_2$ conjecture, and ZERO $P_3$ conjecture!), certifying strictly positive $M_{\mathrm{Liou}}^{\mathrm{uncond}} > 0$ unconditionally (even at coarse `scale=1`, where Pure Twin yields $M_{\mathrm{Liou}}^{\mathrm{uncond}} \ge +0.015957$). The positive prime-density conclusion remains conditional on the stated character correlation and anomaly threshold ($\frac{1}{2}\delta_{\mathrm{corr}} + \mathcal{K}\limsup L(1,\chi)\log x < M_{\mathrm{Liou}}^{\mathrm{uncond}}$).
2. For **Binary Goldbach**, relative to the **frozen objective $b_{11}$** and the **pure linear-sieve model $\rho_3 = 2/\vartheta_{P_3}$**, the `9/9` off-wall witnessed Farkas ceiling $\tau_{\mathrm{Siegel}}^{\mathrm{hi}} \le 3.1982$ over $\mathcal{C}_{11}^{\mathrm{sep,wit}}$ sits strictly **below** the Selberg floor $\frac{768}{233} = 3.296137\ldots$ of level $\frac{233}{384}$. Thus no weight in $\mathcal{C}_{11}^{\mathrm{sep}}$ can achieve $M_{\mathrm{Liou}} > 0$ from the frozen objective $b_{11}$ using a pure linear-sieve $P_3$ bound of level $\le \frac{233}{384}$; the **critical level** $\vartheta_{P_3}^{\mathrm{Siegel}} := 2/\rho_{3,\mathrm{Siegel}}^*(b_{11})$ is bracketed in $[0.625351, 0.635468] < \frac{2}{3}$ — meaning $\vartheta_{P_3} > 0.625351$ is **necessary** over $\mathcal{C}_{11}^{\mathrm{sep,wit}}$, while any $\vartheta_{P_3} > 0.635468$ (for instance $\vartheta_{P_3} = \frac{2}{3}$) is **sufficient** on $w_{\mathrm{univ}}$ to achieve a strictly positive model margin (unless one improves $b_{11}$, leaves $\mathcal{C}_{11}^{\mathrm{sep}}$, or beats $2/\vartheta$ via a non-linear $P_3$ bound).

---

## 5. Theorem 3: Exact 3-Tier Quantitative $P_3$ Parity-Barrier Map & Level Phase Diagram

For the frozen certified objective $b_{11}$ over $\mathcal{C}_{11}^{\mathrm{sep,wit}} \supseteq \mathcal{C}_{11}^{\mathrm{sep,geom}} \supseteq \mathcal{C}_{11}^{\mathrm{sep}}$, we compare:
- **Tier 1**: the unconditional fixed-$\nu$ bilinear $P_3$ constant $\rho_3^{\mathrm{uncond}}(w_{\mathrm{univ}}) \le U_3^{\mathrm{bilin,hi}}/H_3^{\mathrm{strict,lo}}$;
- **Tier 2**: the Selberg pure linear-sieve floor $2/\vartheta_{\max}$ ($\frac{16}{5}$ Twin, $\frac{768}{233}$ Goldbach);
- **Tier 3A**: the exact Route B ($\rho_2 = 1$) $P_3$ threshold $\rho_3^*(b_{11}) := \sup_{c \in \mathcal{C}_{11}^{\mathrm{sep,wit}},\, H_3^{\mathrm{exact}}(c) > 0} \frac{b_{11}\cdot c - H_2^{\mathrm{exact}}(c)}{H_3^{\mathrm{exact}}(c)}$ and corresponding linear-sieve level $\vartheta_{P_3}^* := 2/\rho_3^*(b_{11})$ (under the model $\rho_3 = 2/\vartheta_{P_3}$);
- **Tier 3B**: the Route A+B required linear-sieve level $\vartheta_{P_3}^{\mathrm{Siegel}} := 2/\rho_{3,\mathrm{Siegel}}^*(b_{11})$.

In `certify_p3_bilinear_compression_exact_Q.py`, all three Route B primal weights $w_{\rho_3}$ (with $c_{10} = \frac{1}{4}, \frac{1}{8}, \frac{1}{6}$ respectively) are freshly re-verified to lie in $\mathcal{C}_{11}^{\mathrm{sep}}$, and all three homogeneous Farkas ceilings $\tau_3^{\mathrm{hi}}$ are freshly certified over $\mathcal{C}_{11}^{\mathrm{sep,wit}}$ with $100\%$ off-wall realizable active rows.

### Theorem 3A (Exact 3-Tier Quantitative $P_3$ Parity-Barrier Map for Frozen $b_{11}$, `scale=2`)

| Tier / Quantity | Twin (Pascadi + FG) | Twin (Pure $\frac{5}{8}$) | Binary Goldbach ($\frac{233}{384}$) |
|---|---|---|---|
| **Tier 1** (Uncond. fixed-$\nu$ bilinear $\rho_3^{\mathrm{uncond}}$ on $w_{\mathrm{univ}}$) | $\le 3.272607\times\mathrm{HL}$ | $\le 3.272607\times\mathrm{HL}$ | $\le 3.362433\times\mathrm{HL}$ |
| **Tier 2** (Selberg pure linear-sieve floor $2/\vartheta_{\max}$) | $\frac{16}{5} = 3.200000\times\mathrm{HL}$ | $\frac{16}{5} = 3.200000\times\mathrm{HL}$ | $\frac{768}{233} \in [3.296137,\, 3.296138]\times\mathrm{HL}$ |
| Distance Tier 1 $-$ Tier 2 | $\le 0.072607\times\mathrm{HL}$ | $\le 0.072607\times\mathrm{HL}$ | $\le 0.066296\times\mathrm{HL}$ |
| **Tier 3A** (Route B $\rho_2 = 1$ exact $\rho_3^*(b_{11})$ bracket, off-wall dual) | $[2.594415,\, 2.6356]$ (`9/9`) | $[2.467319,\, 2.5010]$ (`10/10`) | $[2.224223,\, 2.2555]$ (`10/10`) |
| **Tier 3A** Model level $\vartheta_{P_3}^* = 2/\rho_3^*(b_{11})$ (**strictly $< 1$!**) | **$[0.758840,\, 0.770887]$** | **$[0.799680,\, 0.810597]$** | **$[0.886721,\, 0.899191]$** |
| Model Selberg gap (Tier 2 $-$ $\tau_3^{\mathrm{hi}}$) / (Tier 1 $-$ primal $\rho_3^*$) | $\ge 0.564400$ / $\le 0.678192$ | $\ge 0.699000$ / $\le 0.805288$ | $\ge 1.040637$ / $\le 1.138209$ |
| **Tier 3B** (Route A+B model $\vartheta_{P_3}^{\mathrm{Siegel}} = 2/\rho_{3,\mathrm{Siegel}}^*(b_{11})$) | $[0.564860,\, 0.581918]$ (**beaten!**) | $[0.594512,\, 0.603950]$ (**beaten!**) | $[0.625351,\, 0.635468]$ (**$< \frac{2}{3}$!**) |

### Theorem 3B (Pure Linear-Sieve $P_3$ Level Phase Diagram on Displayed Primal Weights, $\rho_3 = 2/\vartheta_{P_3}$, `scale=2`)

Evaluating the **displayed primal weight** $w_{\rho_3}$ for Route B ($\rho_2 = 1$ margin $M_B := L(w_{\rho_3}) - H_2^{\mathrm{hi}}(w_{\rho_3}) - \frac{2}{\vartheta_{P_3}} H_3^{\mathrm{hi}}(w_{\rho_3})$) and $w_{\mathrm{univ}}$ for Route A+B (conditional thresholds $\Theta_x$, limiting $\Theta_q$ with ZERO $P_2$ conjecture) across $\vartheta_{P_3} \in \{\frac{2}{3}, \frac{7}{10}, \frac{3}{4}, \frac{4}{5}, \frac{9}{10}, 1\}$ certifies:

| $\vartheta_{P_3}$ ($\rho_3 \le$) | Twin (Pascadi + FG): Route B ($w_{\rho_3}$) / Route A+B ($w_{\mathrm{univ}}$) | Twin (Pure $\frac{5}{8}$): Route B ($w_{\rho_3}$) / Route A+B ($w_{\mathrm{univ}}$) | Goldbach ($\frac{233}{384}$): Route B ($w_{\rho_3}$) / Route A+B ($w_{\mathrm{univ}}$) |
|---|---|---|---|
| $\frac{2}{3}$ ($3.0000$) | below ($-0.138769$) / $\Theta_x \ge 0.007513, \Theta_q \ge 0.000658$ | below ($-0.210895$) / $\Theta_x \ge 0.005357, \Theta_q \ge 0.000469$ | below ($-0.313066$) / $\Theta_x \ge 0.002546, \Theta_q \ge 0.000216$ |
| $\frac{7}{10}$ ($2.8572$) | below ($-0.089891$) / $\Theta_x \ge 0.009970, \Theta_q \ge 0.000874$ | below ($-0.154337$) / $\Theta_x \ge 0.007814, \Theta_q \ge 0.000685$ | below ($-0.255415$) / $\Theta_x \ge 0.005016, \Theta_q \ge 0.000426$ |
| $\frac{3}{4}$ ($2.6667$) | below ($-0.024721$) / $\Theta_x \ge 0.013246, \Theta_q \ge 0.001161$ | below ($-0.078925$) / $\Theta_x \ge 0.011090, \Theta_q \ge 0.000972$ | below ($-0.178549$) / $\Theta_x \ge 0.008308, \Theta_q \ge 0.000706$ |
| $\frac{4}{5}$ ($2.5000$) | **BREAKS ($+0.032303$)** / $\Theta_x \ge 0.016112, \Theta_q \ge 0.001413$ | below ($-0.012939$)$^\dagger$ / $\Theta_x \ge 0.013956, \Theta_q \ge 0.001223$ | below ($-0.111290$) / $\Theta_x \ge 0.011190, \Theta_q \ge 0.000951$ |
| $\frac{9}{10}$ ($2.2223$) | **BREAKS ($+0.127343$)** / $\Theta_x \ge 0.020889, \Theta_q \ge 0.001832$ | **BREAKS ($+0.097037$)** / $\Theta_x \ge 0.018733, \Theta_q \ge 0.001642$ | **BREAKS ($+0.000807$)** / $\Theta_x \ge 0.015992, \Theta_q \ge 0.001359$ |
| $1$ ($2.0000$) | **BREAKS ($+0.203375$)** / $\Theta_x \ge 0.024711, \Theta_q \ge 0.002167$ | **BREAKS ($+0.185017$)** / $\Theta_x \ge 0.022554, \Theta_q \ge 0.001978$ | **BREAKS ($+0.090485$)** / $\Theta_x \ge 0.019834, \Theta_q \ge 0.001685$ |

*($^\dagger$Note: Each negative Route B entry above tests the single displayed primal weight $w_{\rho_3}$. For Twin Pure $\frac{5}{8}$, the full-cone bracket $\vartheta_{P_3}^* \in [0.799680, 0.810597]$ straddles $\frac{4}{5} = 0.80$, so the negative value $-0.012939$ on $w_{\rho_3}$ does not decide feasibility for the entire cone $\mathcal{C}_{11}^{\mathrm{sep}}$ at $\vartheta_{P_3} = \frac{4}{5}$!)*

**Strategic Structural Conclusion (Relative to Frozen $b_{11}$, $\mathcal{C}_{11}^{\mathrm{sep}}$, and $\rho_3 = 2/\vartheta_{P_3}$).**
1. Unconditional fixed-$\nu$ bilinear $P_3$ compression (**Tier 1**) already operates within $\le 0.072607\times\mathrm{HL}$ (Twin) and $\le 0.066296\times\mathrm{HL}$ (Goldbach) of the Selberg pure linear-sieve floor $2/\vartheta_{\max}$ (**Tier 2**).
2. In **Route A+B** (ZERO $P_2$ conjecture), Tier 1 already yields strictly positive $M_{\mathrm{Liou}}^{\mathrm{uncond}} > 0$ for both Twin (Pascadi + FG) and Twin (Pure $\frac{5}{8}$) with ZERO $P_3$ conjecture, while for Goldbach (under frozen $b_{11}$ and $\rho_3 = 2/\vartheta_{P_3}$) the critical level $\vartheta_{P_3}^{\mathrm{Siegel}} := 2/\rho_{3,\mathrm{Siegel}}^*(b_{11})$ lies in $[0.625351, 0.635468] < \frac{2}{3}$ ($\vartheta_{P_3} > 0.625351$ necessary over $\mathcal{C}_{11}^{\mathrm{sep,wit}}$; any $\vartheta_{P_3} > 0.635468$, such as $\frac{2}{3}$, sufficient on $w_{\mathrm{univ}}$).
3. In **Route B alone** ($\rho_2 = 1$), under frozen $b_{11}$ and $\rho_3 = 2/\vartheta_{P_3}$, the critical $P_3$ level $\vartheta_{P_3}^* := 2/\rho_3^*(b_{11})$ is **strictly sub-Elliott–Halberstam** in all three cases:
   - **Necessary dual lower bounds over $\mathcal{C}_{11}^{\mathrm{sep,wit}}$**: $\vartheta_{P_3} > 0.758840$ (Twin+FG), $\vartheta_{P_3} > 0.799680$ (Twin Pure), and $\vartheta_{P_3} > 0.886721$ (Goldbach);
   - **Sufficient primal thresholds (strict positive model margin on $w_{\rho_3}$)**: any $\vartheta_{P_3} > 0.770887$ (Twin+FG, e.g. $\frac{4}{5}$), $\vartheta_{P_3} > 0.810597$ (Twin Pure, e.g. $\frac{9}{10}$), and $\vartheta_{P_3} > 0.899191$ (Goldbach, e.g. $0.8992 < \frac{9}{10}$).
   Relative to the current $\frac{5}{8}$ / $\frac{233}{384}$ pure linear-sieve floor, this leaves a certified model Selberg gap of $\ge 0.564400$ / $\ge 0.699000$ / $\ge 1.040637\times\mathrm{HL}$ — proving rigorously that closing Route B within this framework requires either stronger lower-bound inputs $b_{11}$, genuine $P_3$ distribution exceeding the certified necessary levels $0.758840$ / $0.799680$ / $0.886721$, or non-linear/parity-breaking $P_3$ upper bounds beating $2/\vartheta$.

---

## 6. Exact-$\mathbb{Q}$ Reproducibility & Verification Checklist

Run the standalone exact-$\mathbb{Q}$ certifier under strict flags:
```powershell
python -B -W error -O certify_p3_bilinear_compression_exact_Q.py --scale 2
python -B -W error -O certify_p3_bilinear_compression_exact_Q.py --scale 1
```
Verified properties:
- **AST Purity**: `0` float literals, `0` `float` references, `0` `assert` statements, `0` `/` (`ast.Div`) nodes; stdlib imports `['fractions', 'sys', 'time']` only; zero dead helpers.
- **Timing**: Integer `time.monotonic_ns()` only (`~59 s` at default `scale=2`, `~32 s` at fast `scale=1`).
- **Rounding**: Outward rounding at every single division, multiplication, logarithm, $P_3$ interior/exterior $1/3$ boundary split, effective ratio $U_3^{\mathrm{hi}}/H_3^{\mathrm{lo}}$, and decimal formatter (`fmt_s` / `frac_to_str` down; `fmt_s_up` / `frac_to_str_up` up).
- **Zero-Warning Execution**: Exit code `0` under `python -B -W error -O` at both `scale=2` and `scale=1`, with clean zero-integral returns on degenerate empty regions and zero weights.
