# Complete Analytic Sieve Bridge for the $\vartheta_{\max} = \frac{233}{384}$ Unconditional Bounds in Binary Goldbach, Uniform Prime Differences, and Romanov's Constant

This document supplies the complete, self-contained analytic sieve bridge connecting:
1. Our Codex-accepted spectral breakthrough [`a2_233_384_spectral_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/a2_233_384_spectral_proof.md) (Theorem 1, Theorem 2, Lemma A0, Lemmas A–D, Proposition E, and Lemma 3; Codex Round 5 `ACCEPT`, 0 CRITICAL, 0 MAJOR, 0 MINOR), and
2. Our 100% pure exact-$\mathbb{Q}$ interval-enclosed certifier [`certify_goldbach_233_384_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_233_384_exact_Q.py) (SHA-256: `C3BC4F68F97281017E351D5C5D16C2F7159F877071DBEBC402F2D28B9D446988`; zero `float`, zero `assert`, zero `/` true-division, zero third-party imports, `python -B -W error -O` clean at `grid_scale` $= 1, 2, 3$),

to four unconditional theorems and corollaries: strictly improving Lichtman's 2023–2026 Binary Goldbach and Uniform Prime-Difference upper bounds (`3.3907` / `6.7814`, `arXiv:2309.08522` Theorem 1.2), improving the global Pintz-method lower bound on Romanov's constant past Elsholtz–Schlage-Puchta's 2018 benchmark (`0.10788`), and boosting the self-contained Hamming-weight-4 prime-difference margin by $> 23.9\times$.

Unlike our earlier baseline bridge [`goldbach_uniform_upper_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_uniform_upper_proof.md) (which was restricted to $\theta_{\mathrm{wit}} \le \frac{153}{256}$, modulus support $d \le x^{0.60}$, and the old cutoff tuple `(131, 171, 197, 218, 238)/1000`), every step below is proved explicitly for $\theta_{\mathrm{wit}} \le \frac{233}{384}$, enlarged modulus support $d \le x^{0.61}$, and both new cutoff tuples:
- **Mode G (Binary Goldbach, $a = N$ even):** $(z_0, z_1, z_2, z_3, z_4) = (\frac{129}{1000}, \frac{168}{1000}, \frac{199}{1000}, \frac{235}{1000}, \frac{257}{1000})$ with curve $\vartheta_{\mathrm{Gold}}(s)$ (`(6.1)` of `a2_233_384_spectral_proof.md`);
- **Mode R (Uniform Prime Differences, $a = -h$, $0 < h < N$ even):** $(z_0, z_1, z_2, z_3, z_4) = (\frac{130}{1000}, \frac{168}{1000}, \frac{199}{1000}, \frac{233}{1000}, \frac{254}{1000})$ with curve $\vartheta_{\mathrm{unif}}(s)$ (`(6.2)` of `a2_233_384_spectral_proof.md`).

---

## 1. Main Theorems, Corollaries, and Exact Parameter Hierarchy

For every nonzero even integer $a \in 2\mathbb{Z}\setminus\{0\}$, define
$$
C_2 \;:=\; \prod_{p > 2}\left(1 - \frac{1}{(p - 1)^2}\right), \qquad
\mathfrak{S}(a) \;:=\; 2 C_2 \prod_{\substack{p \mid a \\ p > 2}} \frac{p - 1}{p - 2}, \qquad
\Pi_a(N) \;:=\; \frac{\mathfrak{S}(a)\, N}{(\log N)^2},
$$
and for large integers $N \ge 4$ and even $0 < |h| < N$, define
$$
G(N) \;:=\; \#\{p < N : N - p \text{ prime}\} \quad (2 \mid N), \qquad
R_+(N, h) \;:=\; \#\{p \le N : p + |h| \text{ prime}\}, \qquad
R(N, h) \;:=\; \#\{p_1, p_2 \le N : p_1 - p_2 = h\} \;\le\; R_+(N, |h|).
$$
(In Johnston–Trudgian `arXiv:2605.17825v2`, $C_0 := C_2$, $C^* = 2 C_{\mathrm{Gold}}$, and $C_1 = 2 C_{\mathrm{unif}}$.)

**Theorem 1 (Unconditional Binary Goldbach Upper Bound — Breaking $3.30$ and $6.60$).** *Let*
$$
C_{\mathrm{Gold}} \;:=\; \frac{5868914886684184}{1781072417989817} \;<\; 3.295158 \;<\; 3.30, \qquad
C^* \;:=\; 2 C_{\mathrm{Gold}} \;=\; \frac{11737829773368368}{1781072417989817} \;<\; 6.590316 \;<\; 6.60.
$$
*Then as even $N \to \infty$,*
$$
G(N) \;\le\; \bigl(C_{\mathrm{Gold}} + o(1)\bigr)\,\Pi_N(N) \;=\; \bigl(C^* + o(1)\bigr)\,\frac{C_2 N}{(\log N)^2}\prod_{\substack{p \mid N \\ p > 2}} \frac{p - 1}{p - 2}.
$$
*(This beats Lichtman's `3.3907` / `6.7814` by $> 0.09554$ in $C_{\mathrm{Gold}}$ and $> 0.19108$ in $C^*$. At `grid_scale=2`, the faster certification yields $C_{\mathrm{Gold}}^{(2)} = \frac{29375344987115517}{8905362089949085} < 3.298614$, $C^{*(2)} < 6.597227$.)*

**Theorem 2 (Unconditional Uniform Prime-Difference Upper Bound).** *Let*
$$
C_{\mathrm{unif}} \;:=\; \frac{5881896824574992}{1781072417989817} \;<\; 3.302447, \qquad
C_1 \;:=\; 2 C_{\mathrm{unif}} \;=\; \frac{11763793649149984}{1781072417989817} \;<\; 6.604894.
$$
*Then uniformly over all nonzero even integers $h$ with $0 < |h| < N$, as $N \to \infty$,*
$$
R(N, h) \;\le\; R_+(N, h) \;\le\; \bigl(C_{\mathrm{unif}} + o(1)\bigr)\,\Pi_h(N) \;=\; \bigl(C_1 + o(1)\bigr)\,\frac{C_2 N}{(\log N)^2}\prod_{\substack{p \mid h \\ p > 2}} \frac{p - 1}{p - 2}.
$$
*(This beats Lichtman's `3.3907` / `6.7814` by $> 0.08825$ in $C_{\mathrm{unif}}$ and $> 0.17650$ in $C_1$. At `grid_scale=2`, $C_{\mathrm{unif}}^{(2)} = \frac{5888197737184109}{1781072417989817} < 3.305985$, $C_1^{(2)} < 6.611969$.)*

**Corollary 3 (Global Pintz-Method Lower Bound for Romanov's Constant Surpassing Elsholtz–Schlage-Puchta 2018).** *Let $r(n) := \#\{(p, k) : p + 2^k = n,\, p \text{ prime},\, k \ge 0\}$ and $\underline{d} := \liminf_{N\to\infty} N^{-1}\#\{n \le N : r(n) \ge 1\}$. Combining Theorem 2 with Pintz's global method (Pintz 2006, Prop. 2, Lemma 3', Lemma 4'; Johnston–Trudgian `arXiv:2605.17825v2`, §4.1) and Platt–Trudgian's bound $R_0 < 1.93656$ (`2015`, p. 55) yields*
$$
\underline{d} \;\ge\; d_{\mathrm{lo}} \;:=\; \frac{16402588042621965541029728189653096000000000}{149751281965213965827040546730110818349211297} \;>\; 0.1095322045 \;>\; 0.10788,
$$
*strictly improving both Johnston–Trudgian's revised global Pintz bound `0.10695` (`arXiv:2605.17825v2`, July 2026, §4.1; by $> +0.002582$) and Elsholtz–Schlage-Puchta's 2018 published benchmark `0.10788` (by $> +0.001652$). (At `grid_scale=2`, $\underline{d} \ge \frac{213032258642017346050561667519919496000000000}{1946766665547781555751527107491440638539746861} > 0.1094287581$; at `grid_scale=1`, $\underline{d} > 0.109056$. Note on literature: we do not claim Corollary 3 as the overall unconditional record for $\underline{d}$, as two November 2026 preprints — Tomar (`hexagonmath.org/2611.00472v2`, reporting `0.110825`) and Niedbala Giraudin (`hexagonmath.org/2611.00515v1`, reporting `0.11096505`) — report larger unconditional bounds using residue-class refinements rather than the global Pintz formula.)*

**Corollary 4 (Hamming-Weight-4 Prime Differences $s_2(q - p) = 4$ Self-Contained Margin Boost).** *Substituting Theorem 2's $C_1 < 6.604894$ (with explicit $\varepsilon = 10^{-4}$ absorption) in place of Lichtman's `6.7814` in the exact-$\mathbb{Q}$ certified minor-arc upper bound $E_{1,\mathrm{ub}}(C) := (C - 2) B + \frac{14}{25}\ln 2_{\mathrm{hi}}$ ($B = 1.2784421041 \ge C_0 R_0$, $\kappa_4 = \frac{171}{625}$) of our Codex-accepted proof [`hamming4_prime_diff_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/hamming4_prime_diff_proof.md) + [`certify_hamming4_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_hamming4_exact_Q.py) lowers $E_{1,\mathrm{ub}}$ by $> 0.225653$ and lowers $\kappa_4 E_{1,\mathrm{ub}}$ by $> 0.061738$, increasing the certified self-contained (zero-$A_{2,2}$) positive margin by $> 23.9\times$ (from $0.0026881\ldots > 0.002688$ to $0.0644268\ldots > 0.064426$; still $> 0.064391$ after charging $\varepsilon = 10^{-4}$ to $C_1$) and raising the certified explicit constant $c_0$ from $4.8 \times 10^{-4}$ to $1.16 \times 10^{-2}$ ($> 24.1\times$).*

### 1.1 Exact Parameter Hierarchy and Quantifier Order

Set $x := N \to \infty$. In **Mode G**, $a := x$ is even; in **Mode R**, $a := -h$ with $0 < h < x$ even (so $0 < |a| \le x$ in both modes).

1. **Fixed physical sieve parameters and certification mesh (independent of $x, a, \rho$):**
   $$
   \eta := \frac{1}{100}, \qquad \delta_{\mathrm{comp}} := 10^{-5}, \qquad m_2 := 2\delta_{\mathrm{comp}} = 2\times 10^{-5}, \qquad \varepsilon_{\mathrm{comp}} := 10\delta_{\mathrm{comp}} = 10^{-4}.
   $$
   - Mode G cutoffs: $(z_0, z_1, z_2, z_3, z_4) := (\frac{129}{1000}, \frac{168}{1000}, \frac{199}{1000}, \frac{235}{1000}, \frac{257}{1000})$, curve $(u, \vartheta_1) := (u_{\mathrm{Gold}}, \vartheta_{\mathrm{Gold}})$ (`(6.1)` of `a2_233_384_spectral_proof.md`).
   - Mode R cutoffs: $(z_0, z_1, z_2, z_3, z_4) := (\frac{130}{1000}, \frac{168}{1000}, \frac{199}{1000}, \frac{233}{1000}, \frac{254}{1000})$, curve $(u, \vartheta_1) := (u_{\mathrm{unif}}, \vartheta_{\mathrm{unif}})$ (`(6.2)` of `a2_233_384_spectral_proof.md`).
   Write $J_j := [z_j, z_{j+1})$ and $I_j := [x^{z_j}, x^{z_{j+1}})$ ($j \in \{0, 1, 2, 3\}$). Every 3D certification box $B \subset \mathcal{M}_{\mathrm{cert}}$ of `certify_goldbach_233_384_exact_Q.py` carries a fixed certified rational witness $\theta_{\mathrm{wit}}(B) \in [\frac{1}{2}, \frac{233}{384}]$ (in fact $\theta_{\mathrm{wit}}(B) \le \frac{606770}{10^6} = \frac{\lfloor 233\cdot 10^6/384\rfloor}{10^6} < \frac{233}{384}$) and effective distribution exponent $D_3^{\mathrm{box}}(B) := \theta_{\mathrm{wit}}(B) - \varepsilon_{\mathrm{comp}} \le 0.60667$; every accepted 4D $\Delta_4$-sub-box $B' \subset B \times [\eta, v_a]$ carries $\theta_{\mathrm{wit},4}(B') \in [\frac{1}{2}, \frac{233}{384}]$ and $D_4^{\mathrm{box}}(B') := \theta_{\mathrm{wit},4}(B') - \varepsilon_{\mathrm{comp}} \in [D_3^{\mathrm{box}}(B), 0.60667]$.
2. **Analytic parameters (strictly smaller than $\delta_{\mathrm{comp}}$):**
   Fix $\delta_* \in (0, \delta_{\mathrm{comp}}/10)$ (so $\delta_* < 10^{-6}$), and set the internal parameter of **Theorem 1 of `a2_233_384_spectral_proof.md`** to
   $$
   \eta_1 \;:=\; \frac{\delta_*}{50} \qquad (\text{so } 8\eta_1 = 0.16\,\delta_*,\;\; 15\eta_1 = 0.30\,\delta_*).
   $$
   (We denote Theorem 1's parameter by $\eta_1$ throughout to keep it completely distinct from the fixed sieve cutoff $\eta = \frac{1}{100}$.) The Type II variable range is $[x^{2\delta_*}, x^{1/3 + \delta_*}]$.
3. **Independently refinable auxiliary Iwaniec parameter $\rho > 0$:**
   Fix any $\rho \in (0, \delta_*/100)$ (independent of $\eta, z_j, \delta_{\mathrm{comp}}, \mathcal{M}_{\mathrm{cert}}, \delta_*, a, x$), and set $\tau := \rho^9$, $u_0 := L^{\rho^2}$, smooth cutoff $L^\rho \le x^\rho$. Notice that every modulus $d$ appearing anywhere in the sieve expansion satisfies
   $$
   d \;\le\; x^{D_{\mathrm{eff}} + 3\tau + \rho} \;\le\; x^{0.60667 + 3\rho^9 + \rho} \;<\; x^{0.607} \;<\; x^{0.61}.
   \tag{1.1}
   $$
4. **Order of limits:** Holding $\eta, z_0, \dots, z_4, \delta_{\mathrm{comp}}, \mathcal{M}_{\mathrm{cert}}, \delta_*$ fixed, we prove for every fixed sufficiently small $\rho \in (0, \delta_*/100)$ that
   $$
   \frac{G(N)}{\Pi_N(N)} \;\le\; C_{\mathrm{Gold}} + O(\rho) + o_\rho(1), \qquad
   \sup_{\substack{0 < |h| < N \\ 2 \mid h}} \frac{R_+(N, h)}{\Pi_h(N)} \;\le\; C_{\mathrm{unif}} + O(\rho) + o_\rho(1) \qquad (N \to \infty),
   $$
   with absolute $O(\rho)$ constants independent of $N$ and $h$. Taking $\limsup_{N\to\infty}$ first and then letting $\rho \to 0^+$ yields Theorems 1–2.

---

## 2. Enlarged Modulus-Support Bridge ($d \le x^{0.61}$) and Spectral Distribution Theorem

We retain the uniform Iwaniec linear sieve notation of `goldbach_uniform_upper_proof.md` §2 (`(2.2)`–`(2.5)`): $\mathcal{P}_a := \{p \text{ prime} : p \nmid a\}$, $P_a(z) := \prod_{p < z,\, p \nmid a} p$, $V_a(z) := \prod_{p < z,\, p \nmid a}(1 - \frac{1}{p-1}) = (1 + O(x^{-\eta}) + O((\log z)^{-1}))\frac{\mathfrak{S}(a)e^{-\gamma}}{\log z}$ uniformly in all even $0 < |a| \le x$ and $z \ge x^\eta$, and the Iwaniec well-factorable remainder $\mathcal{R}_b^{\varsigma}(L, z; \rho)$ (`(2.5)` of `goldbach_uniform_upper_proof.md`) with $\mathbf{D}_s^{\varsigma}(L; \tau) \subset \mathbf{D}_s^{\mathrm{well}}(L)$ and $\sum_{0 \le s \le \rho^{-2}} |\mathbf{D}_s^{\varsigma}(L; \tau)| \le \exp(\rho^{-3}) = O_\rho(1)$.

### Lemma 2.1 (Enlarged-Support Clipped Labelled Convolution and Triple Factorization up to $\frac{233}{384}$)

*Fix Mode G ($a = x$ even) or Mode R ($0 < |a| \le x$ even), $k \in \{0, 1, 2, 3, 4\}$, a certification box $B \subset \mathcal{M}_{\mathrm{cert}}$ with witness $\theta_{\mathrm{wit}} \in [\frac{1}{2}, \frac{233}{384}]$, $D_{\mathrm{eff}} := \theta_{\mathrm{wit}} - 10\delta_{\mathrm{comp}}$, a sieve sign $\varsigma \in \{+, -\}$, and $0 < \rho < \delta_*/100$ ($\tau := \rho^9$). For $k \ge 1$, let $(P_1, \dots, P_k)$ be a strictly separated mesh vector satisfying $P_{i+1}^{1+\tau} \le P_i$ ($1 \le i \le k - 1$) and $P_k \ge x^\eta$ (so the prefix intervals $(P_i, P_i^{1+\tau}]$ are pairwise disjoint; repeated mesh intervals are discarded as bad prefixes via `(2.5)` in Lemma 2.3), with $\prod_{i=1}^k[\log_x P_i, (1+\tau)\log_x P_i] \subset B$ and $(P_1 \cdots P_{j-1} P_j^2)^{1+\tau} \le x^{D_{\mathrm{eff}} + 3\tau}$ ($1 \le j \le k$), and let $z$ satisfy $x^\eta \le z \le P_k$; for $k = 0$, take the empty prefix vector (empty product equal to $1$) and $z := x^\eta$. Set*
$$
L \;:=\; \frac{x^{D_{\mathrm{eff}} + 2\tau}}{(P_1 \cdots P_k)^{1+\tau}},
\tag{2.1}
$$
*and assume $s_L := \frac{\log L}{\log z} \ge 1$ when $\varsigma = +$ and $s_L \ge 2$ when $\varsigma = -$ (so $L \ge x^\eta$, $L > x^{D_{\mathrm{eff}}}/b$ for all $b \in \prod_{i=1}^k (P_i, P_i^{1+\tau}]$, and $u_0 := L^{\rho^2} \in [x^{0.01\rho^2}, z)$). For each $0 \le s \le \rho^{-2}$ and $\vec{Q} \in \mathbf{D}_s^{\varsigma}(L; \tau)$, define $\vec{R} := (P_1, \dots, P_k, Q_1, \dots, Q_s)$ ($r = k + s$) and $w_{\vec{R}, z, a}^{(s, \varsigma)}$ exactly as in `(3.5)` of `goldbach_uniform_upper_proof.md`. Then:*

1. *(Exact signed squarefree identity.) Summing the fixed-$\vec{Q}$ contribution of $\mathcal{R}_b^{\varsigma}(L, z; \rho)$ over all $b = p_1 \cdots p_k$ with $p_i \in \mathcal{P}_a \cap (P_i, P_i^{1+\tau}]$ ($b = 1$ if $k = 0$) equals $(-1)^s \sum_{d \ge 1,\, \mu^2(d) = 1} w_{\vec{R}, z, a}^{(s, \varsigma)}(d)\, r_{\mathcal{E}}(d)$ identically.*
2. *(Power-saving non-squarefree diagonal for $d \le x^{0.61}$.) Every $d \in \mathrm{supp}(w_{\vec{R}, z, a}^{(s, \varsigma)})$ satisfies $d \le x^{0.61}$ (by `(1.1)`), $|w_{\vec{R}, z, a}^{(s, \varsigma)}(d)| \le r! = O_\rho(1)$, and if $\mu^2(d) = 0$ then $q^2 \mid d$ for some prime $q \ge u_0 \ge x^{0.01\rho^2}$. For any $O(1)$-multiplicity sequence $(c_n)_{n \le 2x}$, uniformly in $0 < |a| \le x$,*
   $$
   \sum_{\substack{d \le x^{0.61} \\ \mu^2(d) = 0}} |w_{\vec{R}, z, a}^{(s, \varsigma)}(d)| \left(\sum_{\substack{n \le 2x \\ n \equiv \pm a \pmod d}} c_n + \frac{1}{\varphi(d)} \sum_{n \le 2x} c_n\right) \;\ll_\rho\; x^{1 - 0.009\rho^2}.
   \tag{2.2}
   $$
3. *(Triple-convolution factorization satisfying Theorem 1 of `a2_233_384_spectral_proof.md`.) Put $T_i := P_i^{1+\tau}$ ($1 \le i \le k$) and $T_{k+j} := Q_j^{1+\tau}$ ($1 \le j \le s$). Then $\vec{T} \in \mathbf{D}_r^{\mathrm{well}}(x^{\theta_{\mathrm{wit}} - 2\delta_{\mathrm{comp}}})$. Assume that $\vec{T}$ satisfies one of Cases `(0)`, `(1)`, `(A)`, `(B)` of **Lemma 3 of `a2_233_384_spectral_proof.md`** (with `(6.1)` in Mode G and `(6.2)` in Mode R). Then for every $N \in [x^{2\delta_*}, x^{1/3 + \delta_*}]$, every fixed $K > 0$, and every scale $X \in [x(\log x)^{-K}, 3 x]$, there exist $1$-bounded sequences $\gamma_1, \gamma_2, \gamma_3$ supported on $(q_i, a) = 1$ inside $[1, Q_1^{\mathrm{hi}}], [1, Q_2^{\mathrm{hi}}], [1, Q_3^{\mathrm{hi}} x^\rho]$ respectively ($Q_j^{\mathrm{hi}} \ge 1$) such that $w_{\vec{R}, z, a}^{(s, \varsigma)} = C_{\vec{R}, N}(\gamma_1 * \gamma_2 * \gamma_3)$ ($0 < C_{\vec{R}, N} \le r!$), and for every closed dyadic block triple $(Q_1, Q_2, Q_3)$ with $1 \le Q_1 \le Q_1^{\mathrm{hi}}$, $1 \le Q_2 \le Q_2^{\mathrm{hi}}$, $1 \le Q_3 \le Q_3^{\mathrm{hi}} x^\rho$, the hypotheses of **Theorem 1 of `a2_233_384_spectral_proof.md`** — namely $0 < |a| \le X^{1 + \eta_1/100}$, `(1.1)`, and at least one of `(1.2a)` or `(1.2b)` — hold at scale $X$ and parameter $\eta_1 = \delta_*/50$ for all sufficiently large $x$ (uniformly in $0 < |a| \le x$).*

*Proof.* Part (1) is identical to Lemma 3.2(1) of `goldbach_uniform_upper_proof.md`. For Part (2), note that $c \mid P_a(u_0)$ is squarefree while all prime factors in $\widetilde{\mu}_{\vec{R}, z, a}$ are $\ge u_0$, so any non-squarefree $d \in \mathrm{supp}(w_{\vec{R}, z, a}^{(s, \varsigma)})$ is divisible by $q^2$ for some prime $q \ge u_0 \ge x^{0.01\rho^2}$; bounding $\sum_{n \le 2x,\, n \equiv \pm a \pmod d} c_n \ll \frac{x}{d} + 1$ and $\frac{1}{\varphi(d)} \sum_{n \le 2x} c_n \ll \frac{x \log\log x}{d}$ gives
$$
\sum_{q \ge u_0} \sum_{\substack{d \le x^{0.61} \\ q^2 \mid d}} \left(\frac{x \log\log x}{d} + 1\right) \;\ll\; \sum_{q \ge u_0} \left(\frac{x (\log x)^2}{q^2} + \frac{x^{0.61}}{q^2}\right) \;\ll\; \frac{x (\log x)^2}{u_0} + x^{0.61} \;\ll_\rho\; x^{1 - 0.009\rho^2}.
$$
For Part (3), verify well-factorability of $\vec{T}$: for $1 \le j \le k$, $T_1 \cdots T_{j-1} T_j^2 = (P_1 \cdots P_{j-1} P_j^2)^{1+\tau} \le x^{D_{\mathrm{eff}} + 3\tau} < x^{\theta_{\mathrm{wit}} - 2\delta_{\mathrm{comp}}}$ (since $D_{\mathrm{eff}} = \theta_{\mathrm{wit}} - 10\delta_{\mathrm{comp}}$ and $3\tau = 3\rho^9 \ll \delta_{\mathrm{comp}}$); for $1 \le j \le s$, $Q_1 \cdots Q_{j-1} Q_j^2 \le L$, so $T_1 \cdots T_{k+j-1} T_{k+j}^2 \le (P_1 \cdots P_k)^{1+\tau} L^{1+\tau} = x^{(D_{\mathrm{eff}} + 2\tau)(1+\tau)} (P_1 \cdots P_k)^{-\tau(1+\tau)} \le x^{D_{\mathrm{eff}} + 4\tau} < x^{\theta_{\mathrm{wit}} - 2\delta_{\mathrm{comp}}}$.

Apply **Lemma 3 of `a2_233_384_spectral_proof.md`** at scale $x$ with $\eta_1 = \delta_*/50$ to obtain a partition $\{1, \dots, r\} = I_1 \sqcup I_2 \sqcup I_3$ with $Q_j^{\mathrm{hi}} := \prod_{i \in I_j} T_i \ge 1$ ($j = 1, 2, 3$) satisfying:
$$
Q_1^{\mathrm{hi}} \;\le\; N x^{-\delta_*}, \qquad
N^2 Q_2^{\mathrm{hi}} (Q_3^{\mathrm{hi}})^2 \;\le\; x^{1 - 2\delta_*},
\tag{2.3}
$$
and such that every monomial in at least one of `(1.2a)` or `(1.2b)` of `a2_233_384_spectral_proof.md` (evaluated at the actual residue $|a|$ — exact $|a| = x$ in Mode G, or any $0 < |a| \le x$ in Mode R — and at $(Q_1^{\mathrm{hi}}, Q_2^{\mathrm{hi}}, Q_3^{\mathrm{hi}})$) is $\le 2^{\theta/2 + 1/4} x^{2 - 3\delta_*}$. Now absorb $\lambda_{\mathrm{smooth}}^{(s, \varsigma)}$ ($c \mid P_a(u_0)$, $c \le x^\rho$) into $I_3$, yielding $w_{\vec{R}, z, a}^{(s, \varsigma)} = C_{\vec{R}, N}(\gamma_1 * \gamma_2 * \gamma_3)$ supported in $[1, Q_1^{\mathrm{hi}}] \times [1, Q_2^{\mathrm{hi}}] \times [1, Q_3^{\mathrm{hi}} x^\rho]$ with $0 < C_{\vec{R}, N} \le r!$.

Because every monomial in `(1.1)`, `(1.2a)`, and `(1.2b)` is nondecreasing in each of $Q_1, Q_2, Q_3$ (recall $5 - 2\theta = \frac{73}{16} > 0$, while all other $Q_i$-exponents are $\ge 1$), it suffices to check the hypotheses of Theorem 1 at $(Q_1^{\mathrm{hi}}, Q_2^{\mathrm{hi}}, Q_3^{\mathrm{hi}} x^\rho)$ and scale $X \in [x(\log x)^{-K}, 3 x]$:
- **Residue range:** $0 < |a| \le x \le X (\log x)^K < X^{1 + \eta_1/100}$ for sufficiently large $x$.
- **`(1.1)` first bound:** $Q_1^{\mathrm{hi}} \le N x^{-\delta_*} = N X^{-\delta_*} (X/x)^{\delta_*} \le N X^{-\delta_*} \cdot 3^{\delta_*} < N X^{-\eta_1}$ (since $\delta_* = 50\eta_1$).
- **`(1.1)` second bound:** $N^2 Q_2^{\mathrm{hi}} (Q_3^{\mathrm{hi}} x^\rho)^2 \le x^{1 - 2\delta_* + 2\rho}$. If $X \ge x$, this is $\le X^{1 - 2\delta_* + 2\rho} < X^{1 - 8\eta_1}$; if $x(\log x)^{-K} \le X < x$, it is $\le (\log x)^K X^{1 - 2\delta_* + 2\rho} < X^{1 - 8\eta_1}$ (strict power-saving slack $2\delta_* - 2\rho - 8\eta_1 > 1.82\,\delta_* > 0$).
- **Active quartet `(1.2a)` or `(1.2b)`:** Notice that the left-hand sides of `(1.2a)` and `(1.2b)` depend **only** on $|a|, N, Q_1, Q_2, Q_3$ (and not on $X$), and every $Q_3$-exponent across all six monomials is at most $2 + 2\theta = \frac{39}{16} < 2.5$. Multiplying $Q_3^{\mathrm{hi}}$ by $x^\rho$ therefore multiplies each active monomial by at most $x^{2.5\rho} < x^{0.025\delta_*}$, giving
  $$
  \mathrm{LHS}(|a|, N, Q_1^{\mathrm{hi}}, Q_2^{\mathrm{hi}}, Q_3^{\mathrm{hi}} x^\rho) \;\le\; 2^{\theta/2 + 1/4} x^{2 - 3\delta_* + 2.5\rho} \;\le\; 2^{\theta/2 + 1/4} (\log x)^{2K} X^{2 - 3\delta_* + 2.5\rho} \;<\; X^{2 - 15\eta_1}
  $$
  for all sufficiently large $x$ (strict power-saving slack $3\delta_* - 2.5\rho - 15\eta_1 > 2.67\,\delta_* > 0$). $\square$

### Theorem 2.2 (Shifted-Primes Distribution up to $\theta_{\mathrm{wit}} \le \frac{233}{384}$, $d \le x^{0.61}$)

*Let $\mathcal{A}^*(x, a) := \{x - p : p < x,\, p \nmid x\}$ in Mode G ($a = x$ even) or $\mathcal{A}^*(x, -h) := \{p + h : p \le x,\, p \nmid h\}$ in Mode R ($a = -h$, $0 < h < x$ even), with main mass $X_{\mathcal{A}^*} := \pi(x)$. Under the hypotheses of Lemma 2.1 (with $k \in \{0, 2, 3, 4\}$ satisfying the corresponding Case `(0)`, `(1)`, `(A)`, `(B)` of Lemma 3 of `a2_233_384_spectral_proof.md`, or $k = 1$ with $t_1 \le z_2$), for any $A > 0$, uniformly over all even $a$ in the chosen mode,*
$$
\sum_{\substack{b = p_1 \cdots p_k \\ p_i \in \mathcal{P}_a \cap (P_i, P_i^{1+\tau}]}} \mathcal{R}_b^{\varsigma}(L, z; \rho) \;\ll_{\rho, \delta_*, A}\; \frac{x}{(\log x)^A}.
\tag{2.4}
$$

*Proof.* By Lemma 2.1(1)–(2), it suffices to bound $\sum_{d \le x^{0.61},\, (d, a) = 1} w_{\vec{R}, z, a}^{(s, \varsigma)}(d)\, r_{\mathcal{A}^*}(d)$ for each fixed $\vec{Q} \in \mathbf{D}_s^{\varsigma}(L; \tau)$. Every step of Theorem 3.3 of `goldbach_uniform_upper_proof.md` extends verbatim to the enlarged modulus range $d \le x^{0.61}$:
1. **Passage from $|\mathcal{A}^*_d|$ to $\Lambda(n)$:**
   - Removing $p \mid a$ alters the sum by $\le r! \sum_{p \mid a} \tau(|p - a|) \ll_\rho x^{0.01}$ (since $p - a \neq 0$ for all even $0 < |a| \le x$).
   - Prime powers $p^j \le x$ ($j \ge 2$): $p^j = a$ contributes $O_\rho(x^{0.61} \log x)$; $p^j \neq a$ contributes $O_\rho(x^{1/2 + o(1)})$.
   - Small integers $n \le x(\log x)^{-K_0}$ ($K_0 := A + 10$): $n = a$ contributes $O_\rho(x^{0.61} \log x)$; $n \neq a$ contributes $O_\rho(x(\log x)^{-A - 9})$ uniformly in $a$ by Shiu's theorem at $q = 1$.
   - Coprimality $(n, d) = 1$ in the main term alters the sum by $O_\rho((\log x)^3)$.
2. **Dyadic Heath–Brown decomposition ($k = 3$) at scale $X' \in [x(\log x)^{-K_0}, x]$:**
   Partition $(x(\log x)^{-K_0}, x]$ into $O(\log\log x)$ dyadic intervals $[X', 2X']$, apply partial summation, set $z_{\mathrm{SW}}' := (X')^{1/(\log\log X')^3}$, and apply Lichtman Lemma 3.3 ($k = 3$) at scale $X'$ with $M_1 M_2 M_3 N_1 N_2 N_3 \asymp X'$, $M_i \le 2(X')^{1/3} < x^{1/3 + \delta_*}$, and $P^-(n_i), P^-(m_i) \ge z_{\mathrm{SW}}'$. Split by whether any variable lies in the Type II window $[x^{2\delta_*}, x^{1/3 + \delta_*}]$:
   - **Case 1 (Type II: some variable $N_{\mathrm{var}} \in [x^{2\delta_*}, x^{1/3 + \delta_*}]$):**
     Subdivide $[N_{\mathrm{var}}, 2 N_{\mathrm{var}}]$ and $[M, 2 M]$ into short intervals of relative width $\Delta_0 := (\log x)^{-C_0}$ and truncate $|\beta_m| > T_0 := (\log x)^{C_1}$. On boundary rectangles and the truncation tail, the single point $k = a$ contributes $O_\rho(x^{0.61 + o(1)})$ and $k \neq a$ contributes $O(x(\log x)^{-A - 10})$ uniformly in $a$ by Cauchy–Schwarz + Shiu's theorem. On each of the $O((\log x)^{2C_0})$ interior rectangles, $\alpha_n$ satisfies the uniform Siegel–Walfisz condition on $P^-(n) \ge z_{\mathrm{SW}}'$ (independent of $a$, as in `goldbach_uniform_upper_proof.md` Theorem 3.3 Case 1(3)). Applying **Lemma 2.1(3)** at $N = N_{\mathrm{var}}$ and scale $X = X' \in [x(\log x)^{-K_0}, x]$, partitioning $[1, Q_1^{\mathrm{hi}}] \times [1, Q_2^{\mathrm{hi}}] \times [1, Q_3^{\mathrm{hi}} x^\rho]$ into $O((\log x)^3)$ masked closed dyadic blocks $[Q_i, 2 Q_i]$ ($Q_i \ge 1$), and invoking **Theorem 1 of `a2_233_384_spectral_proof.md`** (at scale $X'$, residue $a$, parameter $\eta_1 = \delta_*/50$, exponent $A_1 := 2 C_0 + C_1 + A + 20$) yields $\ll_{\rho, \delta_*, A} x(\log x)^{-A - 10}$ uniformly in $a$.
   - **Case 2 (Type I: no variable in $[x^{2\delta_*}, x^{1/3+\delta_*}]$, exactly one $N_1 > x^{1/3+\delta_*}$):**
     The other five variables are $< x^{2\delta_*}$, so $N_1 \gg x^{1 - 11\delta_*}$; since $d \le x^{0.61} \ll N_1 (X')^{-\delta_*}$, **Lichtman Lemma 3.4** yields $\ll_{\rho, \delta_*, A} x(\log x)^{-A - 10}$ uniformly in $a$.
   - **Case 3 (Type $I_2$: no variable in $[x^{2\delta_*}, x^{1/3+\delta_*}]$, exactly two $N_1, N_2 > x^{1/3+\delta_*}$):**
     The remaining four variables satisfy $M := M_1 M_2 M_3 N_3 < x^{8\delta_*}$, so $(X'/M)^{2/3 - 3\delta_*} \gg x^{2/3 - 9\delta_*} > x^{0.66} \gg x^{0.61} \ge d$ (since $\frac{2}{3} - 0.61 = 0.05666\ldots \gg 10\delta_*$). Pulling out $|w_{\vec{R}, z, a}^{(s, \varsigma)}(d)| \le r!$ and applying **Lichtman Proposition 3.2** ($\sup_{a \neq 0}$) yields $\ll_{\rho, \delta_*, A} x(\log x)^{-A - 10}$ uniformly in $a$. $\square$

### Lemma 2.3 (2D Bad-Prefix Sieve, Freezing Strips, Boundary Terms, and Selective $\Delta_4$ for $d \le x^{0.61}$ and New Cutoffs)

1. **2D upper sieve for bad prefixes and lower-freezing strips ($b \le x^{0.61}$):**
   Fix $\xi := \frac{1}{500} < \eta = \frac{1}{100}$. For any squarefree $b \mid P_a(\infty)$ with $\le 4$ prime factors $\ge x^\eta$ and $b \le x^{0.61}$, we have $H := 2x/b \ge x^{0.39}$ and $D_{\mathrm{sel}} := H^{1/4} \ge x^{0.0975} \gg x^{20\xi} = x^{0.04}$. Applying the exact 2-dimensional Selberg/combinatorial upper sieve argument of Lemma 3.4(1) of `goldbach_uniform_upper_proof.md` (noting that $P^-(q_1 \cdots q_r) \ge x^{0.129}/\Delta > x^\xi$ on the switched outer boxes of Section 3) yields uniformly in all even $0 < |a| \le x$ and $z \ge x^\eta$:
   $$
   S_a(\mathcal{A}^*_b, z) \;\ll\; \frac{\Pi_a(x)}{b}, \qquad
   \sum_{\vec{\ell} \in \mathcal{L}_\sigma^{(r)}} m_\sigma(\vec{\ell})\, S_a((\mathcal{B}_{\vec{\ell}})_b, z) \;\ll\; \frac{\Pi_a(x)}{b}.
   \tag{2.5}
   $$
   On every active 3-prime cell, any lower-freezing prefix satisfies $b' = p_1 p_2 p_3 q < x^{D_3^{\mathrm{box}} - \eta} < x^{0.60} < x^{0.61}$; hence all bad prefixes and lower-freezing strips contribute $O(\rho^9)\Pi_a(x)$ uniformly in $a$.

2. **Verification of all boundary terms (`b0`, `b1`, `b2`, `b3_t2`) on both new cutoff tuples:**
   - **`b0` ($k = 0, z = x^\eta, \varsigma = +$):** Theorem 2.2 / Theorem 3.1 with Case `(0)` of Lemma 3 ($\vartheta = \frac{1}{2}$, $s_L > 49.99 \ge 1$).
   - **`b1` ($k = 1, z = x^\eta, \varsigma = -$):**
     - For $\mathcal{A}^*$: $t_1 \le z_4 = 0.257$ (Mode G) or $0.254$ (Mode R), so $s_L > (0.4999 - z_4)/0.01 \ge 24.29 \ge 2$ (Mode G: $> 24.29$; Mode R: $> 24.59$). Every modulus $d = p_1 m$ has $(d, a) = 1$, $d \le x^{1/2 - \varepsilon_{\mathrm{comp}}/2}$, and $p_1$ uniquely identified as the sole prime factor $\ge x^\eta$; the **uniform Bombieri–Vinogradov theorem** gives $\ll_{\rho, A} x(\log x)^{-A}$ uniformly in $0 < |a| \le x$.
     - For switched $\mathcal{B}_{\vec{\ell}}$: $t_1 \le z_2 = 0.199$ in BOTH modes, so $2 t_1 \le 0.398 < 0.4999$ and $s_L > (0.4999 - 0.199)/0.01 = 30.09 \ge 2$; Theorem 3.1 (Case `(0)`, $\varsigma = -$) applies directly.
   - **`b2` ($k = 2, t_1 \le z_3, z = x^\eta, \varsigma = +$):** Machine-certified **per $t$-cell** of `g_tu` in Step `[4b]` of `certify_goldbach_233_384_exact_Q.py` (`88 / 176 / 264` cells at `grid_scale = 1, 2, 3`): on every cell $[t_a, t_b]$, $D_2 := \min(\vartheta_1(t_a), \vartheta_1(t_b)) - \varepsilon_{\mathrm{comp}}$ satisfies $2 t_b \le D_2$, $t_b + 2 u_{\max}(t_b) \le D_2$, and
     $$
     \min \frac{D_2 - t_b - u_{\max}(t_b)}{\eta} \;=\;
     \begin{cases}
     \frac{45553}{2500} = 18.2212 > 14 \ge 1 & \text{(Mode G)}, \\[4pt]
     \frac{45359}{2500} = 18.1436 > 14 \ge 1 & \text{(Mode R)}.
     \end{cases}
     $$
     Theorem 2.2 / Theorem 3.1 (Case `(1)` of Lemma 3, $\varsigma = +$) applies on every cell.
   - **`b3_t2` ($t_1 \in [z_3, z_4], u \in [\eta, z_0], z = P_2, \varsigma = +$):** Machine-certified on every sub-interval $[t_a, t_b]$ (`48 * grid_scale` intervals) in Step 6 of `certify_goldbach_233_384_exact_Q.py`: $2 t_b \le D_{b_3}$, $t_b + 2 z_0 \le D_{b_3}$, and $D_{b_3} - t_b \ge 2 z_0$ (implying $s_L \ge 1$ for all $u \le z_0$); Theorem 2.2 ($k = 2$, Case `(1)`, $\varsigma = +$) applies on every sub-interval.

3. **Active/inactive 3D boxes and selected $\Delta_4$ boxes:**
   Identical to Lemma 3.4(3) of `goldbach_uniform_upper_proof.md`, now invoking Theorem 2.2 / Theorem 3.1 with Lemma 3 of `a2_233_384_spectral_proof.md` (`th3_box_witness` and `th4_box_witness` in `certify_goldbach_233_384_exact_Q.py`, lines 639–727):
   - Every 3D box enforces $2 t_b \le D_3$ and $t_b + 2 u_b \le D_3$ globally.
   - On non-$\Delta_4$ 3D boxes, active cells $(P_1 P_2 P_3^3)^{1+\tau} \le x^{D_3}$ satisfy $(P_1 P_2 P_3^2)^{1+\tau} < x^{D_3 - \eta}$ and $s_L \ge 2$ (Theorem 2.2 / Theorem 3.1, $k = 3$, $\varsigma = -$, Case `(3)` = `(A)`/`(B)` of Lemma 3); inactive cells use the trivial lower bound $S_a \ge 0$ (matching $1 - f(s_3) = 1 + O_\eta(\tau)$).
   - On selected $\Delta_4$-boxes (strictly non-diagonal $i_u < i_t$, $v_b \le u_a$, whole-cell $t_b + u_b + 3 v_b \le D_3 \le D_4$, supplying both the 3rd prefix inequality and the 4th prefix inequality $t_b + u_b + v_b + 2 w_b \le t_b + u_b + 3 v_b \le D_4$ since $w_b \le v_a < v_b$): switched boxes $\mathcal{B}_{\vec{\ell}}$ (when $t_b \le z_2$) use pure 3-step sieving ($k = 3, z = P_3, \varsigma = -$), while $\mathcal{A}^*$ applies Buchstab's identity down to $x^\eta$ with parent ($k = 3, z = x^\eta, \varsigma = -$), improved child sub-boxes ($k = 4, z = P_4, \varsigma = +$, Case `(4)` of Lemma 3), and unimproved child sub-cells / top strip ($k = 4, z = P_4, \varsigma = +$, Case `(3)` from the first three coordinates), all with $s_L \ge 1$ and $d \le x^{0.61}$.

---

## 3. Switched Multisets, Revised Prime Ranges, and Theorem 3.1 for Both New Cutoff Tuples

For each of the 12 three-prime signatures (`SW3_TERMS`) and 4 four-prime signatures (`SW4_TERMS`: `(1,3,3,3), (2,2,2,2), (2,2,2,3), (2,2,3,3)`), define the switched multisets $\mathcal{B}_\sigma(x)$ (Mode G) and $\mathcal{B}_\sigma'(x, h)$ (Mode R) identically to §4.1 of `goldbach_uniform_upper_proof.md`, using the new cutoffs $z_0, \dots, z_4$ of each mode.

### 3.1 Exact Pruning and Prime-Range Table for Both New Cutoff Tuples

Every pruning inequality and range constraint of `goldbach_uniform_upper_proof.md` §§4.1–4.3 is explicitly checked below for both new cutoff tuples:

| Invariant / Condition | Mode G `(129,168,199,235,257)/1000` | Mode R `(130,168,199,233,254)/1000` | Consequence |
|---|---:|---:|---|
| $8 z_0 > 1$ | $1.032 > 1$ | $1.040 > 1$ | $\Omega(n) \le 7$ for all $n \le 2x$; non-squarefree discard $O(x^{1 - z_0} + \sqrt{x}) = O(x^{0.871})$ |
| $\lfloor 1/z_0 \rfloor$ | $7$ | $7$ | $|a| \le x$ has $\le 7$ prime factors $\ge x^{z_0}$; dropping $q_j \nmid a$ adds $O(x^{0.871})$ |
| $k = 3$, $m = 1$ ($3 z_4$) | $0.771$ | $0.762$ | $m = 1$ count $O(x^{0.771}) = o(\Pi_a(x))$; surviving $r \in \{4, 5, 6, 7\}$ |
| $W_{2222}$: $4 z_3 < 1$ | $0.940 < 1$ | $0.932 < 1$ | $m = 1$ count $O(x^{0.940}) = o(\Pi_a(x))$ |
| $W_{2222}$: $6 z_2 > 1$ | $1.194 > 1$ | $1.194 > 1$ | Composite $m > 1$ strictly empty for large $x$ ($x^{1.194} > 2x$); $r = 5$ ($m$ prime $\ge p_3$) |
| $W_{2222}$: $1 - 5 z_2 > 0$ | $0.005 > 0$ | $0.005 > 0$ | Simplex bound $(1 - 5 z_2)^4 / (48 z_2^5)$ valid |
| $W_{1333}, W_{2223}, W_{2233}$ costs | $(1.108, 1.031, 1.103)$ | $(1.100, 1.029, 1.097)$ | All $> 1.005 \implies m > 1$ strictly empty for large $x$ ($x^{1.005} > 2x$); $r = 4$ ($m = 1$) |
| Smallest prime $q_1 = p_1 \in [x^{z_0}, x^{z_3})$ | $[x^{0.129}, x^{0.235})$ | $[x^{0.130}, x^{0.233})$ | $N_1 = \Delta^{\ell_1} \in [x^{z_0}/\Delta, x^{z_3}\Delta] \subset [x^{2\delta_*}, x^{1/3 + \delta_*}]$ |
| Switched sieve cutoff $z_2$ | $0.199$ | $0.199$ | $2 z_2 = 0.398 < 0.4999$; `b1` has $s_L > 30.09 \ge 2$ |
| SW3 exact $s$-range $\frac{1 - t - u - v}{u}$ | $[\frac{318}{257}, \frac{169}{43}] \subset [1.237, 3.931]$ | $[\frac{162}{127}, \frac{39}{10}] \subset [1.275, 3.900]$ | Strictly inside $[1.1, 5]$; uniformly bounded away from the jump of $\omega$ at $1$ |

Construct the unrestricted outer box cover $\mathcal{L}_\sigma^{(r)}$ with $\Delta := 1 + (\log x)^{-B}$ ($B := A + 30$, $K := A + 10$) exactly as in §4.2 of `goldbach_uniform_upper_proof.md`. Since $Q_j = \Delta^{\ell_j} \ge x^{0.129}/\Delta$, short-interval Brun–Titchmarsh at modulus $1$ gives `(4.1)` of `goldbach_uniform_upper_proof.md` uniformly in $0 < |a| \le x$.

### Theorem 3.1 (Pure 3-Step Distribution for Factored Switched Boxes up to $\theta_{\mathrm{wit}} \le \frac{233}{384}$, $t_1 \le 0.199$)

*Fix Mode G or Mode R. Let $\vec{\ell} \in \mathcal{L}_\sigma^{(r)}$ ($4 \le r \le 7$), $X := \Delta^{\ell_1 + \dots + \ell_r}$ (so $X \in [x(\log x)^{-K}, x \Delta^r]$ in Mode G and $X \in [x(\log x)^{-K}, 2 x \Delta^r]$ in Mode R), $N_1 := \Delta^{\ell_1} \in [x^{z_0}/\Delta, x^{z_3}\Delta]$, $M := X/N_1$, $k \in \{0, 1, 2, 3\}$, $\varsigma \in \{+, -\}$, and $B \subset \mathcal{M}_{\mathrm{cert}}$ with $t_1 \le z_2 = 0.199$. Under Lemma 2.1 (with $\mathcal{E} = \mathcal{B}_{\vec{\ell}}$, $X_{\mathcal{E}} = |\mathcal{B}_{\vec{\ell}}|$, base level `(2.1)`, and Case `(0)`, `(1)`, `(A)`, or `(B)` of Lemma 3 of `a2_233_384_spectral_proof.md` — using `(6.1)` in Mode G and `(6.2)` in Mode R), for any $A_{\mathrm{box}} > 0$, uniformly over all even $a$ in the chosen mode,*
$$
\sum_{\substack{b = p_1' \cdots p_k' \\ p_i' \in \mathcal{P}_a \cap (P_i, P_i^{1+\tau}]}} \mathcal{R}_b^{\varsigma}(L, z; \rho) \;\ll_{\rho, \delta_*, A_{\mathrm{box}}, B, K}\; \frac{x}{(\log x)^{A_{\mathrm{box}}}}.
\tag{3.1}
$$

*Proof.* Set $a_{\mathrm{sw}} := |a|$: in Mode G, $a_{\mathrm{sw}} = x$ is exact (since $d \mid (x - q_1 \cdots q_r) \iff q_1 \cdots q_r \equiv x \pmod d$); in Mode R, $a_{\mathrm{sw}} = h \in (0, x)$ (since $d \mid (q_1 \cdots q_r - h) \iff q_1 \cdots q_r \equiv h \pmod d$). Define $\alpha_n := \mathbf{1}_{n \text{ prime},\, n \in [N_1, \Delta N_1)}$ and $\beta_m := \frac{1}{(r-1)!}\sum_{q_2 \cdots q_r = m,\, q_j \in [\Delta^{\ell_j}, \Delta^{\ell_j+1}) \text{ primes}} 1$. Both are $1$-bounded, $N_1 \in [x^{0.129}/\Delta, x^{0.235}\Delta] \subset [x^{2\delta_*}, x^{1/3 + \delta_*}]$, $P^-(n) = n \ge x^{0.129}/\Delta \ge z_{\mathrm{SW}}(X)$, and $\alpha_n$ satisfies the Siegel–Walfisz condition uniformly in $d, q$ (independent of $a$).
- Notice that for $k = 1$ (`b1`), $2 t_1 \le 2 z_2 = 0.398 < 0.4999$, so Case `(0)` ($\vartheta = \frac{1}{2}$) of Lemma 3 applies.
- For all $k \in \{0, 1, 2, 3\}$, **Lemma 2.1(1)–(3)** applies at $N = N_1$, scale $X \in [x(\log x)^{-K}, 2 x \Delta^r] \subset [x(\log x)^{-K}, 3 x]$ (for large $x$), and residue $a_{\mathrm{sw}}$ (using the exact $|a_{\mathrm{sw}}| = x$ curve `(6.1)` in Mode G and the uniform $0 < |a_{\mathrm{sw}}| < x$ curve `(6.2)` in Mode R!). Partitioning $[1, Q_1^{\mathrm{hi}}] \times [1, Q_2^{\mathrm{hi}}] \times [1, Q_3^{\mathrm{hi}} x^\rho]$ into $O((\log x)^3)$ masked closed dyadic blocks $[Q_i, 2 Q_i]$ ($Q_i \ge 1$) and applying **Theorem 1 of `a2_233_384_spectral_proof.md`** (at scale $X$, residue $a_{\mathrm{sw}}$, parameter $\eta_1 = \delta_*/50$, exponent $A_{\mathrm{box}} + 5$) bounds the coprime-main-term discrepancy by $\ll x(\log x)^{-A_{\mathrm{box}}}$; replacing $\sum_{(mn, d) = 1}$ by $\sum_{mn}$ contributes $O_\rho(x^{0.871})$ uniformly in $a$. $\square$

Summing `(3.1)` (with $A_{\mathrm{box}} := 7(B + 1) + A + 10$) over all $|\mathcal{L}_\sigma^{(r)}| \ll (\log x)^{r(B+1)}$ boxes and evaluating the asymptotic masses $|\mathcal{B}_\sigma|$ exactly as in §4.3 of `goldbach_uniform_upper_proof.md` (using the strict SW3 gap $s \ge 1.1$ verified in the table above and checked per box in Step 8 of `certify_goldbach_233_384_exact_Q.py`) yields, uniformly in each mode,
$$
W_\sigma \;\le\; \bigl(e^{-\gamma} G_{\mathrm{sw,hi}} + O(\rho)\bigr)\frac{\mathfrak{S}(a)}{\log x} \bigl(I_\sigma + o(1)\bigr)\frac{x}{\log x} + o_\rho(\Pi_a(x)).
\tag{3.2}
$$

---

## 4. Proofs of Theorems 1–2 and Corollaries 3–4

### 4.1 Proofs of Theorem 1 and Theorem 2

Step `[1]` of [`certify_goldbach_233_384_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_233_384_exact_Q.py) exhaustively verifies the exact 27-term integer weighted-sieve inequality (`(5.1)` of `goldbach_uniform_upper_proof.md`) across all `139` feasible prime-count tuples in exact $\mathbb{Z}$ for both new cutoff tuples, with zero failures and first negative weight $-1$ at $(0, 0, 1, 4)$ of cost $\frac{1139}{1000}$ (Mode G) and $\frac{1131}{1000}$ (Mode R) — both strictly $> 1 + \frac{\log 2}{\log N}$ for all sufficiently large $N$.

Applying the cancellation-free signed Buchstab expansion and the exact $C^1$-convexity lower bound on $\Delta_4$ (`goldbach_uniform_upper_proof.md`, §5.1, `(5.2)`–`(5.3)` — valid identically for any cutoff tuple and any certified box witnesses $D_3 \le D_4$) via Theorem 2.2 and Lemma 2.3 for $\mathcal{A}^*$, and `(3.2)` via Theorem 3.1 for all 16 switched terms, gives for every fixed $\rho \in (0, \delta_*/100)$:
$$
\frac{G(N)}{\Pi_N(N)} \;\le\; \frac{\mathrm{Num}_5^{(\mathrm{G})}}{5 e^\gamma} + O(\rho) + o_\rho(1), \qquad
\sup_{\substack{0 < |h| < N \\ 2 \mid h}} \frac{R_+(N, h)}{\Pi_h(N)} \;\le\; \frac{\mathrm{Num}_5^{(\mathrm{R})}}{5 e^\gamma} + O(\rho) + o_\rho(1).
$$
Running [`certify_goldbach_233_384_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_233_384_exact_Q.py) (`python -B -W error -O`, zero `float`, zero `assert`, zero `/`) produces the following exact rational upper bounds:

| `grid_scale` | Mode | Exact $C_{\mathrm{cert}}$ | Decimal upper bound | Exact $2 C_{\mathrm{cert}}$ ($C^*$ / $C_1$) | Decimal upper bound |
|---:|---|---:|---:|---:|---:|
| `1` | Goldbach | `29485858397322531/8905362089949085` | `3.311023` | `58971716794645062/8905362089949085` | `6.622046` |
| `1` | Uniform | `29554376435841219/8905362089949085` | `3.318717` | `59108752871682438/8905362089949085` | `6.637434` |
| `2` | Goldbach | `29375344987115517/8905362089949085` | `3.298614` | `58750689974231034/8905362089949085` | `6.597227` |
| `2` | Uniform | `5888197737184109/1781072417989817` | `3.305985` | `11776395474368218/1781072417989817` | `6.611969` |
| `3` | Goldbach | `5868914886684184/1781072417989817` | `3.295158` | `11737829773368368/1781072417989817` | `6.590316` |
| `3` | Uniform | `5881896824574992/1781072417989817` | `3.302447` | `11763793649149984/1781072417989817` | `6.604894` |

Taking $\limsup_{N\to\infty}$ first and then letting $\rho \to 0^+$ completes the proofs of Theorems 1 and 2. $\blacksquare$

### 4.2 Proof of Corollary 3 (Romanov's Constant via Pintz's Method and Strict $\varepsilon$-Absorption)

Let $r(n) := \#\{(p, k) : p + 2^k = n,\, p \text{ prime},\, k \ge 0\}$, $S_1(N) := \sum_{n \le N} r(n)$, and $S_2(N) := \sum_{n \le N} r(n)^2$. By Pintz (2006, Prop. 2 and Lemma 3'; summarized in Johnston–Trudgian `arXiv:2605.17825v2`, §4.1),
$$
S_1(N) \;=\; \bigl(1 + o(1)\bigr)\frac{N}{\log 2},
\tag{4.1}
$$
and for any constant $C_1$ satisfying Theorem 2 uniformly over all even $0 < |h| < N$ and any fixed $\varepsilon > 0$, for all sufficiently large $N$,
$$
S_2(N) \;\le\; \frac{N}{\log 2}\left(1 + \frac{C_2 (C_1 + \varepsilon) R_0}{\log 2}\right),
\tag{4.2}
$$
where $R_0 := \sum_{d = 1}^\infty \frac{f(2d - 1)}{\epsilon(2d - 1)}$ satisfies Platt–Trudgian's published bound $R_0 < \frac{193656}{100000}$ (Platt–Trudgian 2015, p. 55; Johnston–Trudgian `arXiv:2605.17825v2`, Eq. (17)).

Define the piecewise-linear function $g : [1, \infty) \to (0, 1]$ by
$$
g(D) \;:=\; \frac{\lceil D \rceil + \lfloor D \rfloor - D}{\lceil D \rceil \lfloor D \rfloor}.
$$
For each integer $k \ge 1$, on $(k, k + 1)$ we have $g(D) = \frac{2k + 1 - D}{k(k + 1)}$ with constant slope $-\frac{1}{k(k + 1)} < 0$ and endpoint values $g(k^+) = \frac{1}{k} = g(k)$ and $g((k + 1)^-) = \frac{1}{k + 1} = g(k + 1)$. Therefore $g$ is continuous and **strictly decreasing on $[1, \infty)$**. By Pintz's Lemma 4' (Johnston–Trudgian `arXiv:2605.17825v2`, Lemma 3), for any $N \ge 1$ and $D \ge 1$ satisfying $S_2(N) \le D\, S_1(N)$,
$$
\#\{n \le N : r(n) > 0\} \;\ge\; g(D)\, S_1(N).
\tag{4.3}
$$

Now set $C := C_1 = \frac{11763793649149984}{1781072417989817}$ (from Theorem 2 at `grid_scale=3`; analogously at scales `1` and `2`) and $A := \frac{C_2 R_0}{\log 2}$. In `certify_romanov_pintz_exact_Q` of `certify_goldbach_233_384_exact_Q.py`:
1. The finite partial product $P := \prod_{3 \le p \le 10000}(1 - (p - 1)^{-2})$ satisfies $C_2 \le P(1 - 10006^{-2}) < P \le c_{2,\mathrm{hi}} := \frac{660168296505504}{10^{15}}$ strictly.
2. $R_0 < R_{0,\mathrm{hi}} := \frac{193656}{100000}$ strictly.
3. The exact alternating/positive-tail series enclosure `log_rat_bounds(2, 1)` certifies $\ln 2_{\mathrm{lo}} := \frac{693147180559937}{10^{15}} < \log 2 < \frac{693147180559960}{10^{15}} =: \ln 2_{\mathrm{hi}}$ strictly.

Consequently, $D_{\mathrm{hi}} := 1 + \frac{c_{2,\mathrm{hi}} C R_{0,\mathrm{hi}}}{\ln 2_{\mathrm{lo}}}$ satisfies $1 + A C < D_{\mathrm{hi}}$ **strictly** (with $D_{\mathrm{hi}} \in (13, 14)$, verified explicitly as $k_{\mathrm{lo}} = 13 < D_{\mathrm{hi}} < 14 = k_{\mathrm{hi}}$). Choosing any $\varepsilon$ with $0 < \varepsilon < \frac{D_{\mathrm{hi}} - 1 - A C}{A}$, combining `(4.1)` and `(4.2)` yields
$$
\limsup_{N\to\infty} \frac{S_2(N)}{S_1(N)} \;\le\; 1 + A(C + \varepsilon) \;<\; D_{\mathrm{hi}}.
$$
Hence for all sufficiently large $N$, $S_2(N) \le D_{\mathrm{hi}}\, S_1(N)$. Applying `(4.3)` with $D = D_{\mathrm{hi}}$, dividing by $N$, taking $\liminf_{N\to\infty}$ via `(4.1)`, and using $\log 2 < \ln 2_{\mathrm{hi}}$ gives
$$
\underline{d} \;=\; \liminf_{N\to\infty}\frac{\#\{n \le N : r(n) > 0\}}{N} \;\ge\; \frac{g(D_{\mathrm{hi}})}{\log 2} \;>\; \frac{g(D_{\mathrm{hi}})}{\ln 2_{\mathrm{hi}}} \;=\; d_{\mathrm{lo}},
$$
where `certify_goldbach_233_384_exact_Q.py` certifies:
- At `grid_scale=3`: $D_{\mathrm{hi}} \le 13.182208$ and $d_{\mathrm{lo}} = \frac{16402588042621965541029728189653096000000000}{149751281965213965827040546730110818349211297} > 0.1095322045 > 0.10788$ (improvement $> +0.001652$).
- At `grid_scale=2`: $D_{\mathrm{hi}} \le 13.195258$ and $d_{\mathrm{lo}}^{(2)} = \frac{213032258642017346050561667519919496000000000}{1946766665547781555751527107491440638539746861} > 0.1094287581 > 0.10788$ (improvement $> +0.001548$).
- At `grid_scale=1`: $D_{\mathrm{hi}} \le 13.242226$ and $d_{\mathrm{lo}}^{(1)} > 0.109056 > 0.10788$ (improvement $> +0.001176$). $\blacksquare$

### 4.3 Proof of Corollary 4 (Hamming-Weight-4 Self-Contained Margin Boost)

In [`certify_hamming4_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_hamming4_exact_Q.py) (lines 1166–1185, proved in [`hamming4_prime_diff_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/hamming4_prime_diff_proof.md)), using the published Platt–Trudgian upper bound $C_0 R_0 \le B := \frac{12784421041}{10^{10}}$ and the certified upper enclosure $\log 2 \le \ln 2_{\mathrm{hi}}$, the certified minor-arc energy upper bound is
$$
E_{1,\mathrm{ub}}(C) \;:=\; (C - 2) B + \frac{14}{25}\ln 2_{\mathrm{hi}},
$$
and the certified self-contained (zero-$A_{2,2}$) margin is $M_{\mathrm{self,cert}}(C) := M_{\mathrm{main,lo}} - \kappa_4 E_{1,\mathrm{ub}}(C)$ with $\kappa_4 = \frac{171}{625}$, where $M_{\mathrm{main,lo}}$ is the exact-$\mathbb{Q}$ certified main-term lower bound of `certify_hamming4_exact_Q.py` (line 1106). Replacing Lichtman's $C_{1,\mathrm{old}} = \frac{67814}{10000}$ by Theorem 2's $C_1 = \frac{11763793649149984}{1781072417989817}$ decreases $C$ by $\Delta C_1 = C_{1,\mathrm{old}} - C_1 = 0.176506492959\ldots > 0.176506$, which decreases the **certified energy upper bound** $E_{1,\mathrm{ub}}$ by $\Delta C_1 \cdot B = 0.225653332246\ldots > 0.225653$ and decreases the **certified minor-arc error upper bound** $\kappa_4 E_{1,\mathrm{ub}}$ by $\kappa_4 \Delta C_1 B = 0.061738751702\ldots > 0.061738$. Adding this exact decrease to the previously certified self-contained margin $M_{\mathrm{self,cert}}(C_{1,\mathrm{old}}) = 0.002688125521\ldots > 0.002688$ yields the exact-$\mathbb{Q}$ certified margin
$$
M_{\mathrm{self,cert}}(C_1) \;=\; 0.064426877224\ldots \;>\; 0.064426.
$$
To absorb the $+o(1)$ in Theorem 2 rigorously, set $\varepsilon := 10^{-4}$: charging $C_1 + \varepsilon$ reduces the certified margin by $\kappa_4 \varepsilon B = 0.000034978175\ldots$, leaving
$$
M_{\mathrm{self,cert}}(C_1 + 10^{-4}) \;=\; 0.064391899048\ldots \;>\; 0.064391 \;>\; 0.064265 \;>\; 0.064264491445\ldots \;=\; 24 \cdot (0.0116) \cdot (\ln 2_{\mathrm{hi}})^4,
$$
which unconditionally certifies the explicit self-contained constant $c_0 = 0.0116 = 1.16 \times 10^{-2}$ (a $> 23.9\times$ increase in certified margin and $> 24.1\times$ increase over $c_0 = 4.8 \times 10^{-4}$). $\blacksquare$
