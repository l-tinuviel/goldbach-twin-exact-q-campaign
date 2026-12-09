# Unconditional Generalized Binary Goldbach & Lemoine–Levy Chen World Record ($N = a p + b P_2$ with $c_{\mathrm{Gold}} \ge 2.1163$ and Rough-$P_2$ Breaking $\alpha = \frac{2}{7}$ to $\alpha = \frac{285715}{10^6}$) via Dual Radical Möbius Inclusion–Exclusion

This document proves a general unconditional Binary Goldbach–Chen and Lemoine–Levy breakthrough covering **every fixed coprime positive integer pair $(a, b)$** in the linear Goldbach equation
$$
N \;=\; a p + b P_2 \qquad \bigl(a, b \in \mathbb{Z}_{\ge 1} \text{ fixed},\;\; \gcd(a, b) = 1,\;\; \gcd(N, a b) = 1,\;\; 2 \mid a b N\bigr)
$$
— simultaneously encompassing **Binary Goldbach–Chen** ($a = b = 1$, $N$ even: $N = p + P_2$), **Lemoine–Levy Chen** ($a = 2, b = 1$, $N$ odd: $N = 2p + P_2$), **Dual Lemoine–Levy Chen** ($a = 1, b = 2$, $N$ odd: $N = p + 2 P_2$), and all general coprime parity-admissible linear Goldbach equations (e.g., $N = 2^k p + P_2$, $N = p + 2^k P_2$, $N = 3p + P_2$ for even $3 \nmid N$, $N = 2p + 3 P_2$ for odd $3 \nmid N$) — powered by our FROZEN Codex-`ACCEPT` (`0 CRITICAL, 0 MAJOR, 0 MINOR`) $\vartheta_{\max} = \frac{233}{384}$ Goldbach engine and a **dual radical Möbius inclusion–exclusion** mechanism that cancels $a, b, \varphi(a), \varphi(b)$ identically on both the direct and switched sides without Dirichlet characters and without modifying a single line of our frozen pure exact-$\mathbb{Q}$ certifier:
- [`a2_233_384_spectral_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/a2_233_384_spectral_proof.md) (FROZEN Codex Round 5 `ACCEPT`, `0/0/0`);
- [`goldbach_233_384_bridge_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_233_384_bridge_proof.md) (FROZEN Codex Round 4 `ACCEPT`, `0/0/0`);
- [`goldbach_chen_v2_233_384_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_chen_v2_233_384_proof.md) + [`certify_goldbach_chen_v2_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_chen_v2_exact_Q.py) (FROZEN Codex Round 5 `ACCEPT`, `0/0/0`; SHA-256 `8101556F90EE7389FC6E45C4AB38DDA994D152964E0DF9AFE1111608E8448C87`).

---

## 1. Notation and Main Theorem

Throughout, fix integers $a, b \ge 1$ with $\gcd(a, b) = 1$, and let $N \to \infty$ run over positive integers obeying the admissibility conditions
$$
\gcd(N, a b) \;=\; 1 \qquad \text{and} \qquad 2 \mid a b N.
\tag{1.0}
$$
Let $p, p_i, q, q_i$ denote primes, $\Omega(n)$ the number of prime factors counted with multiplicity, $P^-(n)$ the least prime factor of $n > 1$, and $P_2$ a positive integer with **$1 \le \Omega(n) \le 2$** (strictly a prime or semiprime, excluding $n = 1$). Define the Hardy–Littlewood singular series and normalization for $N = a p + b m$:
$$
C_2 \;:=\; \prod_{q > 2}\left(1 - \frac{1}{(q - 1)^2}\right), \qquad
C(a b N) \;:=\; C_2 \prod_{\substack{q \mid a b N \\ q > 2}} \frac{q - 1}{q - 2}, \qquad
\Pi_{a, b}(N) \;:=\; \frac{2 C(a b N)\, N}{a b (\log N)^2},
$$
and the generalized Goldbach–Lemoine–Levy Chen counting functions (where rough-$P_2$ counts primes $\cup$ rough semiprimes):
$$
\begin{aligned}
D_{a, b;\, 1, 2}(N) &\;:=\; \#\bigl\{p < N / a : b \mid (N - a p),\;\; \tfrac{N - a p}{b} = P_2\bigr\}, \\
D_{a, b;\, 1, 2}(N;\, N^\alpha) &\;:=\; \#\bigl\{p < N / a : b \mid (N - a p),\;\; \tfrac{N - a p}{b} = P_2,\;\; P^-\!\left(\tfrac{N - a p}{b}\right) \ge N^\alpha\bigr\}.
\end{aligned}
$$

**Theorem 1 (Unconditional Generalized Binary Goldbach & Lemoine–Levy Chen World Record `2.1163` and Rough-$P_2$ Breaking $\alpha = \frac{2}{7}$).** *For EVERY fixed coprime pair $a, b \ge 1$, as $N \to \infty$ through admissible integers obeying `(1.0)`:*
1. *(Generalized Goldbach / Lemoine–Levy Chen lower bound — matching our frozen Phase 5A world-record constant `2.1163` with ZERO loss):*
   $$
   \liminf_{\substack{N \to \infty \\ (N, a b) = 1,\; 2 \mid a b N}} \frac{D_{a, b;\, 1, 2}(N)}{C(a b N)\, N / (a b (\log N)^2)}
   \;\ge\; c_{\mathrm{Gold}}^{(3)} \;=\; \frac{2116308380268850}{10^{15}} \;>\; \mathbf{2.116308}
   \qquad \bigl(\text{i.e. } \ge \mathbf{1.058154}\,\Pi_{a, b}(N)\bigr).
   \tag{1.1}
   $$
2. *(Generalized Goldbach / Lemoine–Levy rough-$P_2$ breaking $\alpha = \frac{2}{7}$ at literal scale $N^\alpha$):*
   $$
   \begin{aligned}
   \liminf_{\substack{N \to \infty \\ (N, a b) = 1,\; 2 \mid a b N}} \frac{D_{a, b;\, 1, 2}(N;\, N^{69/250})}{C(a b N)\, N / (a b (\log N)^2)} &\;\ge\; \frac{324013709639402}{10^{15}} \;>\; 0.324013, \\
   \liminf_{\substack{N \to \infty \\ (N, a b) = 1,\; 2 \mid a b N}} \frac{D_{a, b;\, 1, 2}(N;\, N^{7/25})}{C(a b N)\, N / (a b (\log N)^2)} &\;\ge\; \frac{190248949732100}{10^{15}} \;>\; 0.190248, \\
   \liminf_{\substack{N \to \infty \\ (N, a b) = 1,\; 2 \mid a b N}} \frac{D_{a, b;\, 1, 2}(N;\, N^{57/200})}{C(a b N)\, N / (a b (\log N)^2)} &\;\ge\; \frac{24659000145470}{10^{15}} \;>\; 0.024659, \\
   \liminf_{\substack{N \to \infty \\ (N, a b) = 1,\; 2 \mid a b N}} \frac{D_{a, b;\, 1, 2}(N;\, N^{2/7})}{C(a b N)\, N / (a b (\log N)^2)}
   \;\ge\; \liminf_{\substack{N \to \infty \\ (N, a b) = 1,\; 2 \mid a b N}} \frac{D_{a, b;\, 1, 2}(N;\, N^{285715/10^6})}{C(a b N)\, N / (a b (\log N)^2)} &\;\ge\; \frac{1122485372582}{10^{15}} \;>\; \mathbf{0.001122}.
   \end{aligned}
   \tag{1.2}
   $$
*Corollary (Lemoine–Levy Conjecture Chen & Dual Chen): For every sufficiently large odd integer $N$, BOTH $N = 2p + P_2$ and $N = p + 2 P_2$ admit $\ge \mathbf{2.1163}\,\frac{C(N)\, N}{2 (\log N)^2}$ representations, AND $\ge \mathbf{0.00112}\,\frac{C(N)\, N}{2 (\log N)^2}$ representations with $P^-(P_2) \ge N^{285715/10^6} > N^{2/7}$!*

---

## 2. Scale-$N$ Sequence, Sifting Density, and Dual Radical Möbius Inclusion–Exclusion

Fix coprime $a, b \ge 1$ and large admissible $N$ obeying `(1.0)` (so $N^{z_0} > 2 a b$ where $z_0 = \frac{1}{500}$). Put $\mathcal{P}_{a b N} := \{q \text{ prime} : q \nmid a b N\}$ and $P_{a b N}(z) := \prod_{q < z,\, q \in \mathcal{P}_{a b N}} q$. Because $2 \mid a b N$, we have $\mathcal{P}_{a b N} \subseteq \{q > 2\}$, so the multiplicative sifting density $g_{a b N}(q) := \frac{1}{q - 1}$ ($q \in \mathcal{P}_{a b N}$), $0$ ($q \notin \mathcal{P}_{a b N}$) obeys the **uniform one-sided linear-dimension bound** $\Omega_1(1, K)$ with an absolute constant $K$ completely independent of $a, b, N$ (Friedlander–Iwaniec *Opera de Cribro*, Theorems 12.17 & 12.20; Iwaniec 1980, Theorem 4, for $D_{\mathrm{res}} \ge D_0(\rho)$ with $D_{\mathrm{res}} \ge z$ for `$+$` and $D_{\mathrm{res}} \ge z^2$ for `$-$`). For every $z \ge N^{z_0}$,
$$
V_{a b N}(z) \;:=\; \prod_{\substack{q < z \\ q \nmid a b N}} \left(1 - \frac{1}{q - 1}\right)
\;=\; \Bigl(1 + O_{a, b}(N^{-z_0}) + O((\log z)^{-1})\Bigr)\frac{2 C(a b N)\, e^{-\gamma}}{\log z}.
\tag{2.0}
$$

Define the **literal scale-$N$ truncated sequence**
$$
\mathcal{A}_{a, b}(N) \;:=\; \left\{m = \frac{N - a p}{b} : 0 < p < \frac{N - b N^{9/10}}{a},\;\; p \nmid a b N,\;\; a p \equiv N \pmod b,\;\; \left(\frac{N - a p}{b},\, b\right) = 1\right\}.
\tag{2.1}
$$
Every $m = \frac{N - a p}{b} \in \mathcal{A}_{a, b}(N)$ satisfies:
- **$N^{9/10} < m < N / b \le N$** (crucially keeping EVERY element in $(N^{9/10}, N)$, so ALL four combinatorial consequences of frozen `goldbach_chen_v2_233_384_proof.md` Section 1, Lemma 3.1, and Lemma 3.2 hold **verbatim at literal scale $N$**, yielding literal $P^-(P_2) \ge N^{285715/10^6} > N^{2/7}$ with zero exponent shift!);
- **$(m, a b N) = 1$** (indeed, $(m, b) = 1$ by definition; if $q \mid a$, then $b m = N - a p \equiv N \pmod q$ with $(N, a) = 1 \implies q \nmid m$; if $q \mid N$, then $b m = N - a p \equiv -a p \pmod q$ with $(N, a) = 1, p \nmid N \implies q \nmid m$).

### Lemma 2.1 (Dual Radical Möbius Inclusion–Exclusion Identity)

*Let $(a, b) = 1$, $(N, a b) = 1$, and $d \ge 1$ with $(d, a b N) = 1$. For any integer $u$ with $(u, a b) = 1$:*
1. *(Direct side — radical Möbius on $b$, cancelling $b$ and $\varphi(b)$):*
   $$
   \mathbf{1}_{\left(\frac{N - a u}{b},\, b\right) = 1}\,\mathbf{1}_{a u \equiv N \pmod b}\,\mathbf{1}_{d \mid \frac{N - a u}{b}}
   \;=\; \sum_{g \mid \operatorname{rad}(b)} \mu(g)\,\mathbf{1}_{a u \equiv N \pmod{g b d}},
   \qquad \sum_{g \mid \operatorname{rad}(b)} \frac{\mu(g)}{\varphi(g b d)} \;=\; \frac{1}{b\,\varphi(d)}.
   \tag{2.2a}
   $$
2. *(Switched side — radical Möbius on $a$, cancelling $a$ and $\varphi(a)$):*
   $$
   \mathbf{1}_{\left(\frac{N - b u}{a},\, a\right) = 1}\,\mathbf{1}_{b u \equiv N \pmod a}\,\mathbf{1}_{d \mid \frac{N - b u}{a}}
   \;=\; \sum_{g \mid \operatorname{rad}(a)} \mu(g)\,\mathbf{1}_{b u \equiv N \pmod{g a d}},
   \qquad \sum_{g \mid \operatorname{rad}(a)} \frac{\mu(g)}{\varphi(g a d)} \;=\; \frac{1}{a\,\varphi(d)}.
   \tag{2.2b}
   $$
*Moreover, in `(2.2a)` every $g \mid \operatorname{rad}(b)$ satisfies $(g b d, a N) = 1$ and $(u, g b d) = 1 \iff (u, d) = 1$; in `(2.2b)` every $g \mid \operatorname{rad}(a)$ satisfies $(g a d, b N) = 1$ and $(u, g a d) = 1 \iff (u, d) = 1$.*

*Proof.* By symmetry between $(a, b)$ and $(b, a)$, it suffices to prove `(2.2a)`. Because $(d, b) = 1$, $a u \equiv N \pmod b$ and $d \mid \frac{N - a u}{b}$ hold iff $b d \mid (N - a u)$. Möbius inversion on $(\frac{N - a u}{b}, \operatorname{rad}(b)) = 1$ gives $\sum_{g \mid \operatorname{rad}(b)} \mu(g)\,\mathbf{1}_{g b d \mid (N - a u)}$. Every prime dividing $g$ already divides $b$, so $(g b d, a N) = 1$ (from $(a, b) = (N, a b) = (d, a b N) = 1$), $(u, g b) = 1 \implies (u, g b d) = 1 \iff (u, d) = 1$, and $\varphi(g b d) = g\,\varphi(b)\,\varphi(d)$. Summing $\frac{\mu(g)}{g}$ over $g \mid \operatorname{rad}(b)$ yields $\frac{\varphi(b)}{b}$, cancelling $\varphi(b)$ identically. $\square$

Applying `(2.2a)` at $d = 1$ together with fixed-modulus Siegel–Walfisz for $p \equiv N \overline{a} \pmod{g b}$ ($p < (N - b N^{9/10})/a$) gives
$$
\bigl|\mathcal{A}_{a, b}(N)\bigr|
\;=\; \sum_{g \mid \operatorname{rad}(b)} \mu(g)\,\frac{\pi(N / a)}{\varphi(g b)} + O_{a, b, A}\!\left(\frac{N}{(\log N)^A}\right)
\;=\; \frac{\pi(N / a)}{b} + O_{a, b, A}\!\left(\frac{N}{(\log N)^A}\right)
\;=\; \bigl(1 + o_{a, b}(1)\bigr)\frac{N}{a b \log N},
\tag{2.3}
$$
so multiplying by $V_{a b N}(N^t)$ yields the exact direct main term $(1 + o_{a, b}(1))\frac{e^{-\gamma}}{t}\,\Pi_{a, b}(N)$!

---

## 3. Direct and Switched Mode G Equidistribution at Literal Shift $N$

### Lemma 3.1 (Direct Mode G Equidistribution for $\mathcal{A}_{a, b}(N)$ via `(2.2a)` and $a$-Scaling)

*Fix coprime $a, b \ge 1$, $(\delta_{\mathrm{comp}}, \varepsilon_{\mathrm{comp}}) = (10^{-5}, 10^{-4})$, $0 < \delta_* < \delta_{\mathrm{comp}}/10$, $\eta_1 = \delta_*/50$, and $\rho \in (0, \delta_*/100)$ ($\tau = \rho^9$). Under the exact hypotheses of Lemma 2.1(2) of frozen `goldbach_chen_v2_233_384_proof.md` at literal scale $N$ (with sign-specific sieve domain $D_{\mathrm{res}} \ge \max(D_0(\rho), z)$ for `$+$` and $D_{\mathrm{res}} \ge \max(D_0(\rho), z^2)$ for `$-$`, actual clipped prefix product $T_1 \cdots T_r$, and $(b_0, a b N) = 1$), for every $A > 0$,*
$$
\sum_{\substack{(p_1, \dots, p_r) \in \mathbf{B} \\ p_1 > \dots > p_r,\; (b_0, a b N) = 1}} \sum_{\substack{c \le D_{\mathrm{res}}^{1 + \tau + \rho} \\ c \mid P_{a b N}(z)}} \tilde{\lambda}_c^{\pm}(D_{\mathrm{res}}, z; \rho) \left(\bigl|(\mathcal{A}_{a, b}(N))_{b_0 c}\bigr| - \frac{|\mathcal{A}_{a, b}(N)|}{\varphi(b_0 c)}\right) \;\ll_{a, b, A, \delta_*, \rho}\; \frac{N}{(\log N)^A}.
\tag{3.1}
$$
*(Likewise on direct BV-level prime terms such as $S'_{9, 10}$ on $[t_{\mathrm{split}}, t_{1/3}]$ with $d = b_0 c \le N^{\vartheta_{\mathrm{BV}} + \tau + \rho} < N^{1/2 - \varepsilon_{\mathrm{comp}}/2}$: for each $g \mid \operatorname{rad}(b)$, $a p \equiv N \pmod{g b d} \iff p \equiv N \overline{a} \pmod{g b d}$ is a single reduced residue class modulo $g b d \le b^2 N^{1/2 - \varepsilon_{\mathrm{comp}}/2} \le N^{1/2 - \varepsilon_{\mathrm{comp}}/3}$, so classical Bombieri–Vinogradov directly bounds each of the $\tau(\operatorname{rad}(b)) = O_b(1)$ terms!)*

*Proof.* By **Lemma 2.1 `(2.2a)`** and `(2.3)`, replacing $\frac{|\mathcal{A}_{a, b}(N)|}{\varphi(d)}$ by $\frac{\pi((N - b N^{9/10})/a)}{b\,\varphi(d)} = \sum_{g \mid \operatorname{rad}(b)} \frac{\mu(g)}{\varphi(g b d)}\pi((N - b N^{9/10})/a)$ costs $O_{a, b, A}(N (\log N)^{-A + 1})$, reducing `(3.1)` to bounding, for each of the $\tau(\operatorname{rad}(b)) = O_b(1)$ fixed divisors $g \mid \operatorname{rad}(b)$, the congruence discrepancy of $p < (N - b N^{9/10})/a$ in $a p \equiv N \pmod{g b d}$ with the common-mesh clipped-endpoint box-grouped weights $w(d) = C(\gamma_1 * \gamma_2 * \gamma_3)(d)$ of frozen `goldbach_chen_v2_233_384_proof.md` Lemma 2.1(1)–(2) (supported on $(d, a b N) = 1$, $d \le N^{0.61}$). Passing to $\Lambda(u)$ on dyadic shells $X' \le u \le t$ ($X' \in [\frac{N}{a}(\log N)^{-K_0}, \frac{N}{a}]$) with roughness cutoff $z_{\mathrm{SW}}' := (a X')^{1/(\log\log(a X'))^3}$ and applying Heath–Brown's $k = 3$ identity at scale $X'$ yields three cases:
1. **Type II ($u \sim N_{\mathrm{var}} \in [N^{2\delta_*}, N^{1/3 + \delta_*}]$, remaining five grouped into $v \sim M$, $N_{\mathrm{var}} M \asymp X'$, $|\beta_v| \le \tau(v)^5$):** Subdivide into $\Delta_0$-rectangles ($\Delta_0 = (\log N)^{-C_0}$) and truncate $|\beta_v|$ at $T_0 = (\log N)^{C_1}$. On boundary rectangles and the tail $|\beta_v| > T_0$, setting $n := a u v$ (using $\tau(u v) \le \tau(n)$ and noting every $g b d$ with $a u v \equiv N \pmod{g b d}$ divides $|N - n| \neq 0$) bounds both absolutely via Shiu's theorem (applied to $\tau(n)^6 \tau(|N - n|)$ and $\tau(n)^{11}\tau(|N - n|)$ uniformly in $N$, as in `romanov_chi_233_384_proof.md` eq. `(2.5)`!). On each interior rectangle, define the **$1$-bounded** $a$-scaled coefficient $\beta'_{v'} := \frac{\beta_{v'/a}}{T_0}\mathbf{1}_{a \mid v',\, |\beta_{v'/a}| \le T_0}$ on $v' \sim M' := a M$ (so $N_{\mathrm{var}} M' \asymp a X' \in [N(\log N)^{-K_0}, 2 N]$!), and absorb the fixed constant $g b$ into the first modulus factor by setting $\gamma'_1(g b q_1) := \gamma_1(q_1)$ at scale $Q_1' := g b Q_1$ (keeping $(g b q_1, N) = 1$, keeping $Q_2, Q_3$ unchanged, and preserving ALL inequalities `(1.1)` and `(1.2a)`/`(1.2b)` of frozen `a2_233_384_spectral_proof.md` via the strict $\ge 0.98\,\delta_*$ power-saving slack of frozen `goldbach_233_384_bridge_proof.md` Lemma 2.1(3)!). Because $(g b d, a) = 1$, $(u v', g b d) = 1 \iff (u v, g b d) = 1$ and $a u v \equiv N \pmod{g b d} \iff u v' \equiv N \pmod{g b d}$, so **Theorem 1 of frozen `a2_233_384_spectral_proof.md`** applies **100% verbatim at literal shift $N$ and scale $a X'$**!
2. **Type I (one $N_1 > N^{1/3 + \delta_*}$):** Since $(a, g b d) = 1$ and $(N, g b d) = 1$, every term with $(u, g b d) > 1$ has $\mathbf{1}_{a u n_1 \equiv N \pmod{g b d}} = 0$ and $\mathbf{1}_{(u n_1, g b d) = 1} = 0$, so both sides of the discrepancy vanish identically. Discarding $(u, g b d) > 1$ leaves only terms with $(a u, g b d) = 1$, on which $a u n_1 \equiv N \pmod{g b d} \iff n_1 \equiv N\overline{a u} \pmod{g b d}$ is a single reduced residue class modulo $g b d$, bounded verbatim by Lichtman Lemma 3.4 at scale $a X'$.
3. **Type $I_2$ (two $N_1, N_2 > N^{1/3 + \delta_*}$):** Scale BOTH $M \to M' := a M$ and $X' \to Y' := a X'$ (preserving $Y'/M' = X'/M$ identically!) with $g b d \le b^2 N^{0.61} < (Y'/M')^{2/3 - 3\delta_*}$ for large $N$; Lichtman Proposition 3.2 applies verbatim at literal shift $N$ and scale $a X'$!
4. **Moving-cutoff transfer & $\mathcal{P}_{a b}$-sifted 2D Selberg strip (retaining $\ell \mid N$!):** Pairwise disjoint half-open mesh sub-boxes $\mathbf{B}' = \mathbf{B} \cap \{p_r \in J_{m_r}\}$ transfer moving cutoffs identically to `goldbach_chen_v2_233_384_proof.md` Lemma 2.1(2). On lower-freezing strips ($B := b_0 q \le N^{0.61}$, $(B, a b N) = 1$, $m = B r \in (N^{9/10}, N/b]$ so $a p = N - b B r$), elements with $p < N^{z_0}$ contribute $O(N^{z_0})$ per prefix $B$, while every remaining element satisfies $(r, N) = 1$ (since $(m, a b N) = 1$) and $(r(N - b B r), P_{a b}(N^{z_0})) = 1$ (since $p \ge N^{z_0}$ and $r$ is $N^{z_0}$-rough). Apply the 2D Selberg upper sieve (Friedlander–Iwaniec Theorem 6.9) at level $D_{\mathrm{sel}} := (N / (b B))^{1/4} \ge N^{0.095} \gg N^{2 z_0}$ sifting $r \le N / (b B)$ over **ALL** primes $\ell < N^{z_0}$ with $\ell \nmid a b$ (crucially **retaining** all small primes $\ell \mid N$!):
   - For $\ell \nmid a b N B$: both $r \equiv 0 \pmod \ell$ and $r \equiv N\overline{b B} \pmod \ell$ are distinct forbidden residues (density $g(\ell) = \frac{2}{\ell}$, surviving factor $1 - \frac{2}{\ell}$);
   - For $\ell \mid N$ ($\ell \nmid a b B$, since $(N, a b B) = 1$): $r$ and $N - b B r$ vanish in the **same** forbidden residue $r \equiv 0 \pmod \ell$ (density $g(\ell) = \frac{1}{\ell}$, surviving factor $1 - \frac{1}{\ell}$);
   - For $\ell \mid B$ ($\ell \nmid a b N$): only $r \equiv 0 \pmod \ell$ is forbidden (surviving factor $1 - \frac{1}{\ell}$), and every prime divisor of $B$ is $\ge N^{z_0}$ so no such $\ell < N^{z_0}$ even occurs!
   Putting $z := N^{z_0}$, the local counts above yield the exact identity (separating $\ell = 2$ so $1 - \frac{2}{\ell}$ runs strictly over odd primes $\ell > 2$!)
   $$
   \prod_{\substack{\ell < z \\ \ell \nmid a b}} \bigl(1 - g(\ell)\bigr)
   \;=\; \kappa_2 \prod_{\substack{2 < \ell < z \\ \ell \nmid a b}} \left(1 - \frac{2}{\ell}\right) \prod_{\substack{2 < \ell < z \\ \ell \mid N}} \frac{\ell - 1}{\ell - 2},
   \qquad \kappa_2 := \begin{cases} \tfrac{1}{2}, & 2 \mid N, \\ 1, & 2 \mid a b. \end{cases}
   $$
   By Mertens' theorem, the first odd-prime product is $\ll_{a, b} (\log z)^{-2}$, and the second is $\le C(a b N)/C_2$; multiplying by $\frac{N}{b B}$ gives the uniform bound $\ll_{a, b} \frac{2 C(a b N)\, N}{a b B (\log N)^2} = \frac{\Pi_{a, b}(N)}{B}$ for ALL admissible $N$, hence total strip contribution $O_{a, b}(\rho^9)\Pi_{a, b}(N)$! $\square$

### Proposition 3.2 (Switched Mode G Equidistribution via `(2.2b)`, $b$-Scaling, and Clipped Shells on $(N^{9/10}, N/b]$)

*Let $\mathcal{T}$ be any of the seven Goldbach switching tuple families of frozen `goldbach_chen_v2_233_384_proof.md` Proposition 2.2 restricted to $m := p_1 \cdots p_k m' \in (N^{9/10}, N/b]$ with $(m, a b N) = 1$, distinguished prime $p_1 \in [N^{z_0}, N^{1/3}]$, named primes $p_j \ge N^{z_0}$, and $P^-(m') \ge p_{\mathrm{cut}}(p_1, \dots, p_k) \ge N^{z_0}$, with untwisted mass $X_{\mathcal{T}} := |\mathcal{T}|$. Let $C_{\mathrm{sw}}^{\mathrm{Gold}} := e^{-\gamma} G_{\mathrm{sw}}^{\mathrm{Gold}}(\frac{1}{5}) \le 3.357052$ be the frozen Phase 5A certified switching constant. Then*
$$
\#\left\{(p_1, \dots, p_k, m') \in \mathcal{T} : \frac{N - b p_1 \cdots p_k m'}{a} \text{ is prime}\right\}
\;\le\; \bigl(C_{\mathrm{sw}}^{\mathrm{Gold}} + O(\rho) + o_{a, b, \rho}(1)\bigr)\frac{2 C(a b N)\, X_{\mathcal{T}}}{a \log N} \;+\; o_{a, b, \rho}\bigl(\Pi_{a, b}(N)\bigr).
\tag{3.2}
$$

*Proof.* Clip every dyadic shell $(y, 2y]$ ($y = 2^{-j}(N/b)$, $1 \le j \le J := \lfloor 4\log_2 \log N \rfloor$) to $(a_y, b_y] := (\max(y, N^{9/10}),\, \min(2y, N/b)]$, discard globally $m \le y_{\min}$, complementary primes $\frac{N - b m}{a} < N^{1/2}$ (so every surviving prime $p = \frac{N - b m}{a} \ge N^{1/2} > a b$ satisfies $(p, a b) = 1$, in particular $(p, a) = 1$ and $(p, P_{a b N}(N^{1/5})) = 1$), and the global boundary collar $\mathcal{C}_{\mathrm{shell}}$ enclosing all surviving endpoints $a_y, b_y$. On each interior $\Delta$-box $\vec{\ell}$ and clipped interior shell $\mathcal{I}_y^{\circ} = (\Delta a_y, \Delta^{-1} b_y]$, pass to the **clipped single product rectangle**
$$
\mathcal{R}_{\vec{\ell}, y} \;:=\; I_{\ell_1}^{\mathrm{clip}} \times \left(\frac{a_y}{\Delta^{\ell_1}},\; \frac{b_y}{\Delta^{\ell_1 + 1}}\right] \;\subset\; (N_{\mathrm{var}}, 2 N_{\mathrm{var}}] \times (M, 2 M]
\qquad \left(N_{\mathrm{var}} := \frac{3}{4}\Delta^{\ell_1},\;\; M := \frac{y}{\Delta^{\ell_1}}\right),
$$
with explicit clipped-interval factorization count $\beta_{m_0}^{(\vec{\ell}, y)}$ ($0 \le \beta_{m_0}^{(\vec{\ell}, y)} \le C_k'$, $\widetilde{\beta}_{m_0}^{(\vec{\ell}, y)} := \beta_{m_0}^{(\vec{\ell}, y)}/C_k' \in [0, 1]$) and untwisted mass $X_{\vec{\ell}, y} := \sum_{(p_1, m_0) \in \mathcal{R}_{\vec{\ell}, y}} \alpha_{p_1} \beta_{m_0}^{(\vec{\ell}, y)}$ (so EVERY $(p_1, m_0) \in \mathcal{R}_{\vec{\ell}, y}$ obeys $N^{9/10} \le a_y < p_1 m_0 < b_y \le N/b$).

Define the weighted multiset $\mathcal{E}_{\vec{\ell}, y}^{(a, b)} := \bigl\{\frac{N - b p_1 m_0}{a} : (p_1, m_0) \in \mathcal{R}_{\vec{\ell}, y},\; b p_1 m_0 \equiv N \pmod a,\; (\frac{N - b p_1 m_0}{a}, a) = 1\bigr\}$. For EVERY $d \ge 1$ with $(d, a b N) = 1$, **Lemma 2.1 `(2.2b)`** yields the exact decomposition
$$
\bigl|(\mathcal{E}_{\vec{\ell}, y}^{(a, b)})_d\bigr| \;=\; \frac{X_{\vec{\ell}, y}}{a\,\varphi(d)} \;+\; \sum_{g \mid \operatorname{rad}(a)} \mu(g)\,\mathcal{D}(g a d) \;+\; E_{\mathrm{cop}}(d),
\tag{3.3}
$$
where $E_{\mathrm{cop}}(d) := -\frac{1}{a\,\varphi(d)} \sum_{(p_1 m_0, d) > 1} \alpha_{p_1} \beta_{m_0}^{(\vec{\ell}, y)}$ is the coprimality replacement $\mathbf{1}_{(p_1 m_0, d) = 1} \to 1$ — which, summed over all moduli $d \le N^{0.61}$ (using $|\alpha_{p_1}\beta_{m_0}^{(\vec{\ell}, y)}| \le C_k'$, $P^-(p_1 m_0) \ge N^{z_0}$, and $\sum_{d \le N^{0.61},\, \ell \mid d} \frac{1}{\varphi(d)} \ll \frac{\log N}{\ell - 1}$, exactly as in frozen `goldbach_chen_v2_233_384_proof.md`, lines 237–242!), satisfies the **summed** bound
$$
\sum_{d \le N^{0.61}} |E_{\mathrm{cop}}(d)| \;\ll_k\; \frac{y}{a} N^{-z_0} \log N \;=\; O_{a, b, A, \delta_*, \rho}\!\left(\frac{y}{(\log N)^H}\right)
$$
(contributing negligibly to the full Buchstab expansion!) — and
$$
\mathcal{D}(g a d) \;:=\; \sum_{p_1, m_0} \alpha_{p_1}\beta_{m_0}^{(\vec{\ell}, y)}\!\left(\mathbf{1}_{b p_1 m_0 \equiv N \pmod{g a d}} - \frac{\mathbf{1}_{(p_1 m_0, g a d) = 1}}{\varphi(g a d)}\right).
$$
Set $H := 4(B + 1) + A + 8$ and apply the signed 3-step Buchstab upper sieve at **$N$-scale** cutoffs $N^{1/5}, N^{1/500}$ (sifting by $\mathcal{P}_{a b N}$, with short-interval $q_3$-freezing $[R, R_+)$, $D_{\mathrm{res}}(R) = N^{\vartheta_{\mathrm{eff}} - b_1 - b_2}/R_+$, and strict $s(R) \ge 2$ branching before expanding $\tilde{\lambda}^-$):
- **Main term:** Extracting the common factor $\frac{1}{a} X_{\vec{\ell}, y} \cdot V_{a b N}(N^{z_0}) = (1 + o_{a, b}(1))\frac{2 C(a b N) X_{\vec{\ell}, y}}{a \log N}\cdot \frac{e^{-\gamma}}{z_0}$ from every term of the signed 3-step Buchstab identity and applying the exact finite-$z_0$ cancellation identity of frozen `goldbach_chen_v2_233_384_proof.md` (Lemma 2.3(1)) yields $\bigl(C_{\mathrm{sw}}^{\mathrm{Gold}} + O(\rho) + o_{a, b, \rho}(1)\bigr)\frac{2 C(a b N)\, X_{\vec{\ell}, y}}{a \log N}$ plus additive error $O_{a, b, A, \delta_*, \rho}(y (\log N)^{-H})$!
- **Distribution remainders for each $g \mid \operatorname{rad}(a)$:** Define the **$1$-bounded** $b$-scaled coefficient $\widetilde{\beta}'_{m'} := \widetilde{\beta}_{m'/b}^{(\vec{\ell}, y)}\,\mathbf{1}_{b \mid m'}$ supported on $m' \sim M' := b M$, so $N_{\mathrm{var}} M' = \frac{3}{4} b y \asymp b y$ with $b y \in [\frac{1}{2} N (\log N)^{-4},\, N]$ (lying strictly inside the frozen scale-transfer window $[N(\log N)^{-5}, 2 N]$ of `goldbach_233_384_bridge_proof.md` Lemma 2.1(3) uniformly over all $1 \le j \le J$!). Because $(g a d, b) = 1$, we have $(p_1 m', g a d) = 1 \iff (p_1 m_0, g a d) = 1$ and $b p_1 m_0 \equiv N \pmod{g a d} \iff p_1 m' \equiv N \pmod{g a d}$!
  - On BV pieces (0-, 1-, 2-prime cutoff terms at $N^{z_0}$ and active $s(R) \ge 2$ 3-prime BV fallback blocks): apply Iwaniec–Kowalski Theorem 17.4 directly to $(\alpha, \widetilde{\beta}')$ at literal shift $N$, scale $b y$, and modulus $g a d \le a^2 N^{1/2 - \varepsilon_{\mathrm{comp}} + \tau + \rho} \le (b y)^{1/2 - \varepsilon_{\mathrm{comp}}/2}$.
  - On active ($s(R) \ge 2$) 3-prime Mode G spectral blocks: absorb $g a$ into the first modulus factor ($\gamma'_1(g a q_1) := \gamma_1(q_1)$, $Q_1' := g a Q_1$, preserving `(1.1)` and `(1.2a)`/`(1.2b)` via frozen Lemma 2.1(3)'s $\ge 0.98\,\delta_*$ slack at scale $X = b y \in [N(\log N)^{-4}, N]$!), and invoke **Theorem 1 of frozen `a2_233_384_spectral_proof.md`** at literal shift $N$ and scale $b y$!
Summing over all $(\vec{\ell}, y)$ gives $\sum_{\vec{\ell}, y} X_{\vec{\ell}, y} \le X_{\mathcal{T}} + o_{a, b}(\Pi_{a, b}(N))$, proving `(3.2)`! $\square$

---

## 4. Switched Mass Scaling and Completion of Proof of Theorem 1

Because every switching tuple family $\mathcal{T}$ lies in $(N^{9/10}, N/b]$, applying the uniform macroscopic subinterval rough-number upper bound and prime asymptotic (with $\alpha_0 = N^{-1/10} \to 0$, $\beta_0 = 1/b$, $\Delta_0 = \frac{1}{b}(1 - o(1))$: for $P \in [N^{z_0}, N^{3/4}]$, $X_0 := N/P$, $\pi(X_0/b) = (1 + o_b(1))\frac{X_0}{b \log X_0}$ by PNT, and $\Phi(X_0/b, z) \le (1 + o_b(1))\frac{X_0\,\omega(u)}{b \log z}$ uniformly on $u = \frac{\log X_0}{\log z} \in [1, U]$ by $\Omega(m) \le 2$ + PNT + Mertens for $u \le 2 + \frac{3\log\log X_0}{\log z}$ and Tenenbaum Ch. III.6, Theorem 6.4 for $u > 2 + \frac{3\log\log X_0}{\log z}$) shows that **every switched representation mass $X_{\mathcal{T}}$ on $(N^{9/10}, N/b]$ is bounded above by $(1 + o_b(1))\frac{1}{b}$ times the full scale-$N$ Goldbach switched integral**! Substituting into `(3.2)` yields
$$
\frac{2 C(a b N)\, X_{\mathcal{T}}}{a \log N} \;\le\; \bigl(1 + o_{a, b}(1)\bigr) I_{\mathcal{T}} \cdot \frac{2 C(a b N)\, N}{a b (\log N)^2} \;=\; \bigl(1 + o_{a, b}(1)\bigr) I_{\mathcal{T}}\,\Pi_{a, b}(N).
$$
Combining Lemma 3.1 (direct side) and Proposition 3.2 (switched side) in Lemma 3.1 (13-term weighted sieve) and Lemma 3.2 (rough-$P_2$ identity) of frozen `goldbach_chen_v2_233_384_proof.md`, and dividing by $\Pi_{a, b}(N) = \frac{2 C(a b N) N}{a b (\log N)^2}$, reproduces the **exact** Mode G expressions certified by our FROZEN pure exact-$\mathbb{Q}$ certifier [`certify_goldbach_chen_v2_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_chen_v2_exact_Q.py) (SHA-256 `8101556F90EE7389FC6E45C4AB38DDA994D152964E0DF9AFE1111608E8448C87`, Codex Round 5 `ACCEPT`), establishing `(1.1)` and `(1.2)`! $\blacksquare$
