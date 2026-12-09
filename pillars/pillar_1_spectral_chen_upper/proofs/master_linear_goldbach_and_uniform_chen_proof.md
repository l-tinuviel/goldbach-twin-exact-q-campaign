# Master Unconditional Linear Binary Additive Chen Theorem: Simultaneous Generalized Goldbach / Lemoine–Levy ($N = a p + b P_2$ with Macroscopic Localization and Arbitrary APs) and Uniform Linear-Form Prime-Difference Chen ($a p + h = P_2$ for $0 < h \le a x$ and $a p - h = P_2$ for $0 < h \le (1 - \eta) a x$ in Arbitrary APs)

This document establishes the **complete simultaneous unification** of our frozen $\vartheta_{\max} = \frac{233}{384}$ linear-binary-additive breakthroughs — combining **Dual Radical Möbius Inclusion–Exclusion**, **Fixed-Modulus $\chi$-Twisted Distribution**, and **Macroscopic Clipped-Shell Localization** — without modifying a single line of our two FROZEN Codex-`ACCEPT` (`0 CRITICAL, 0 MAJOR, 0 MINOR`) pure exact-$\mathbb{Q}$ certifiers:
- [`certify_goldbach_chen_v2_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_chen_v2_exact_Q.py) (FROZEN Codex Round 5 `ACCEPT`, `0/0/0`; SHA-256 `8101556F90EE7389FC6E45C4AB38DDA994D152964E0DF9AFE1111608E8448C87`, companion proof [`goldbach_chen_v2_233_384_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_chen_v2_233_384_proof.md));
- [`certify_uniform_polignac_chen_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_uniform_polignac_chen_exact_Q.py) (FROZEN Codex Round 5 `ACCEPT`, `0/0/0`; SHA-256 `D31E4F25FA9D12DAD7C4183FE254D816659ECF8AE60075F99101D62EC56AA20C`, companion proof [`uniform_polignac_and_ap_goldbach_chen_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/uniform_polignac_and_ap_goldbach_chen_proof.md));

together with the upstream FROZEN Codex-`ACCEPT` (`0/0/0`) packages [`a2_233_384_spectral_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/a2_233_384_spectral_proof.md), [`goldbach_233_384_bridge_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/goldbach_233_384_bridge_proof.md), [`romanov_chi_233_384_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/romanov_chi_233_384_proof.md), [`localized_goldbach_and_neg_polignac_chen_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/localized_goldbach_and_neg_polignac_chen_proof.md), and [`generalized_goldbach_lemoine_ap_bp2_proof.md`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/generalized_goldbach_lemoine_ap_bp2_proof.md).

---

## 1. Notation and Main Theorems

Let $p, p_i, q, q_i$ denote primes, $\Omega(n)$ the number of prime factors of $n$ counted with multiplicity, $P^-(n)$ the least prime factor of $n > 1$ with **$P^-(1) := +\infty$**, and $P_2$ a positive integer with **$1 \le \Omega(n) \le 2$** (excluding $n = 1$). Define the twin-prime constant and AP-adjusted singular series:
$$
C_2 \;:=\; \prod_{q > 2}\left(1 - \frac{1}{(q - 1)^2}\right), \qquad
C(m;\, \ell) \;:=\; \frac{C_2}{\varphi(\ell)} \prod_{\substack{q \mid \ell m \\ q > 2}} \frac{q - 1}{q - 2},
$$
and the Mode G and Mode R normalizations
$$
\Pi_{a, b, \ell}^{\mathrm{G}}(N) \;:=\; \frac{2 C(a b N;\, \ell)\, N}{a b (\log N)^2}, \qquad
\Pi_{a, h, \ell}^{\mathrm{R}}(x) \;:=\; \frac{2 C(a h;\, \ell)\, x}{(\log x)^2}.
\tag{1.0}
$$
Define the localized generalized Goldbach / Lemoine–Levy AP counting functions:
$$
\begin{aligned}
R_{a, b;\, 1, 2}^{(\ell, k)}\bigl(N;\, [\theta_1, \theta_2]\bigr) &\;:=\; \#\left\{p \in \left[\theta_1 \tfrac{N}{a},\, \theta_2 \tfrac{N}{a}\right] : p \equiv k \pmod \ell,\;\; \tfrac{N - a p}{b} \in \mathbb{Z}_{> 0} \text{ is } P_2\right\}, \\
R_{a, b;\, 1, 2}^{(\ell, k)}\bigl(N;\, [\theta_1, \theta_2];\, N^\alpha\bigr) &\;:=\; \#\left\{p \in \left[\theta_1 \tfrac{N}{a},\, \theta_2 \tfrac{N}{a}\right] : p \equiv k \pmod \ell,\;\; \tfrac{N - a p}{b} \in \mathbb{Z}_{> 0} \text{ is } P_2,\;\; P^-\!\left(\tfrac{N - a p}{b}\right) \ge N^\alpha\right\},
\end{aligned}
$$
and the uniform linear-form prime-difference AP counting functions ($+$ and $-$ signs):
$$
\begin{aligned}
R_{a, \pm;\, 1, 2}^{(\ell, k)}(x, h) &\;:=\; \#\bigl\{p \le x : p \equiv k \pmod \ell,\;\; a p \pm h > 0 \text{ is } P_2\bigr\}, \\
R_{a, \pm;\, 1, 2}^{(\ell, k)}\bigl(x, h;\, (a x)^\alpha\bigr) &\;:=\; \#\bigl\{p \le x : p \equiv k \pmod \ell,\;\; a p \pm h > 0 \text{ is } P_2,\;\; P^-(a p \pm h) \ge (a x)^\alpha\bigr\}.
\end{aligned}
$$

**Theorem 1 (Master Generalized Linear Goldbach & Lemoine–Levy Chen with Simultaneous Macroscopic Localization and Arbitrary Fixed Arithmetic Progressions — Mode G).** *Fix coprime positive integers $a, b \in \mathbb{Z}_{\ge 1}$ ($\gcd(a, b) = 1$), a modulus $\ell \in \mathbb{Z}_{\ge 1}$ with $\gcd(\ell, a b) = 1$, a reduced residue class $k \pmod \ell$ ($\gcd(k, \ell) = 1$), and a macroscopic width $\eta \in (0, 1)$. Let $N \to \infty$ through integers obeying the admissibility conditions*
$$
\gcd(N, a b) \;=\; 1, \qquad 2 \mid a b N, \qquad \gcd(N - a k,\, \ell) \;=\; 1.
\tag{1.1a}
$$
*Then uniformly over ALL macroscopic subintervals $[\theta_1, \theta_2] \subseteq [0, 1]$ with $\theta_2 - \theta_1 \ge \eta$:*
1. *(Unconditional Chen world record `2.116308`, beating Runbo Li's `1.9728` simultaneously across all fixed coprime $(a, b)$, all APs with $(\ell, a b) = 1$, and all macroscopic subintervals):*
   $$
   \liminf_{\substack{N \to \infty \\ N \text{ obeys }(1.1a)}} \;\inf_{\substack{0 \le \theta_1 < \theta_2 \le 1 \\ \theta_2 - \theta_1 \ge \eta}} \frac{R_{a, b;\, 1, 2}^{(\ell, k)}\bigl(N;\, [\theta_1, \theta_2]\bigr)}{(\theta_2 - \theta_1)\,\frac{C(a b N;\, \ell)\, N}{a b (\log N)^2}}
   \;\ge\; \frac{2116308380268850}{10^{15}} \;>\; \mathbf{2.116308}.
   \tag{1.1}
   $$
2. *(Literal scale-$N$ rough-$P_2$ breaking $\alpha = \frac{2}{7}$ uniformly across all $[\theta_1, \theta_2]$ with $\theta_2 - \theta_1 \ge \eta$):*
   $$
   \liminf_{\substack{N \to \infty \\ N \text{ obeys }(1.1a)}} \;\inf_{\substack{0 \le \theta_1 < \theta_2 \le 1 \\ \theta_2 - \theta_1 \ge \eta}} \frac{R_{a, b;\, 1, 2}^{(\ell, k)}\bigl(N;\, [\theta_1, \theta_2];\, N^\alpha\bigr)}{(\theta_2 - \theta_1)\,\Pi_{a, b, \ell}^{\mathrm{G}}(N)} \;\ge\; c_\alpha,
   \tag{1.2}
   $$
   *where $(c_\alpha)$ are the exact frozen Phase 5A rational lower bounds in $\Pi_{a, b, \ell}^{\mathrm{G}}(N)$ units (equivalently $2 c_\alpha$ in $\frac{C(a b N;\, \ell)\, N}{a b (\log N)^2}$ units):*
   - *$\alpha = \frac{285715}{10^6} > \frac{2}{7}$: $c_\alpha = \frac{561242686291}{10^{15}} > \mathbf{0.000561}$ ($2 c_\alpha = \frac{1122485372582}{10^{15}} > 0.001122$);*
   - *$\alpha = \frac{57}{200} = 0.285$: $c_\alpha = \frac{12329500072735}{10^{15}} > 0.012329$ ($2 c_\alpha > 0.024659$);*
   - *$\alpha = \frac{7}{25} = 0.280$: $c_\alpha = \frac{95124474866050}{10^{15}} > 0.095124$ ($2 c_\alpha > 0.190248$);*
   - *$\alpha = \frac{69}{250} = 0.276$: $c_\alpha = \frac{162006854819701}{10^{15}} > 0.162006$ ($2 c_\alpha > 0.324013$).*

*(Immediate flagship corollaries: taking $(a, b) = (2, 1)$ or $(1, 2)$ with any odd $\ell \ge 1$ and $(k, \ell) = 1$ yields **Localized Lemoine–Levy Chen in APs** — e.g., for every sufficiently large odd $N$ obeying $\gcd(N - 2 k, \ell) = 1$, there are $\gg_{\ell, \eta} \Pi_{2, 1, \ell}^{\mathrm{G}}(N)$ representations $N = 2 p + P_2$ with $|2 p - P_2| \le \eta N$, $p \equiv k \pmod \ell$, and literal $P^-(P_2) \ge N^{285715/10^6} > N^{2/7}$!)*

**Theorem 2 (Master Uniform Linear-Form Prime-Difference Chen: $a p + h = P_2$ Across $0 < h \le a x$ and $a p - h = P_2$ Across $0 < h \le (1 - \eta) a x$ in Arbitrary Fixed Arithmetic Progressions — Mode R).** *Fix $a \in \mathbb{Z}_{\ge 1}$, a modulus $\ell \in \mathbb{Z}_{\ge 1}$ with $\gcd(\ell, a) = 1$, a reduced residue class $k \pmod \ell$ ($\gcd(k, \ell) = 1$), and $\eta \in (0, 1)$.*
1. *(Positive shift $a p + h = P_2$, uniformly over ALL admissible $0 < h \le a x$ with $\gcd(h, a) = 1$, $2 \mid a h$, and $\gcd(a k + h, \ell) = 1$):*
   $$
   \liminf_{x \to \infty} \;\inf_{\substack{0 < h \le a x \\ (h, a) = 1,\; 2 \mid a h,\; (a k + h, \ell) = 1}} \frac{R_{a, +;\, 1, 2}^{(\ell, k)}(x, h)}{\frac{C(a h;\, \ell)\, x}{(\log x)^2}} \;\ge\; \frac{2092422313603306}{10^{15}} \;>\; \mathbf{2.092422},
   \tag{1.3}
   $$
   *and uniformly over the same shifts, for $\alpha \in \{\frac{69}{250}, \frac{7}{25}, \frac{283}{1000}, \frac{71}{250}\}$ (noting $(a x)^\alpha \ge x^\alpha$ literally!):*
   $$
   \liminf_{x \to \infty} \;\inf_{\substack{0 < h \le a x \\ (h, a) = 1,\; 2 \mid a h,\; (a k + h, \ell) = 1}} \frac{R_{a, +;\, 1, 2}^{(\ell, k)}\bigl(x, h;\, (a x)^\alpha\bigr)}{\Pi_{a, h, \ell}^{\mathrm{R}}(x)} \;\ge\; c_\alpha^{\mathrm{unif}},
   \tag{1.4}
   $$
   *where $(c_\alpha^{\mathrm{unif}})$ are the exact frozen Phase 6 Mode R rational lower bounds in $\Pi_{a, h, \ell}^{\mathrm{R}}(x)$ units (equivalently $2 c_\alpha^{\mathrm{unif}}$ in $\frac{C(a h;\, \ell)\, x}{(\log x)^2}$ units): $c_{71/250}^{\mathrm{unif}} = \frac{3114144826426}{10^{15}} > \mathbf{0.003114}$ ($\alpha = 0.284$, $2 c_\alpha^{\mathrm{unif}} = \frac{6228289652852}{10^{15}} > 0.006228$), $c_{283/1000}^{\mathrm{unif}} = \frac{19657545327078}{10^{15}} > 0.019657$ ($\alpha = 0.283$, $2 c_\alpha^{\mathrm{unif}} > 0.039315$), $c_{7/25}^{\mathrm{unif}} = \frac{69500244526903}{10^{15}} > 0.069500$ ($\alpha = 0.280$, $2 c_\alpha^{\mathrm{unif}} > 0.139000$), $c_{69/250}^{\mathrm{unif}} = \frac{136463796205839}{10^{15}} > 0.136463$ ($\alpha = 0.276$, $2 c_\alpha^{\mathrm{unif}} > 0.272927$).*
2. *(Negative shift $a p - h = P_2$, uniformly over ALL admissible $0 < h \le (1 - \eta) a x$ with $\gcd(h, a) = 1$, $2 \mid a h$, and $\gcd(a k - h, \ell) = 1$):*
   $$
   \liminf_{x \to \infty} \;\inf_{\substack{0 < h \le (1 - \eta) a x \\ (h, a) = 1,\; 2 \mid a h,\; (a k - h, \ell) = 1}} \frac{R_{a, -;\, 1, 2}^{(\ell, k)}(x, h)}{\left(1 - \frac{h}{a x}\right)\frac{C(a h;\, \ell)\, x}{(\log x)^2}} \;\ge\; \frac{2092422313603306}{10^{15}} \;>\; \mathbf{2.092422},
   \tag{1.5}
   $$
   *and uniformly over the same shifts, for every $\alpha \in \{\frac{69}{250}, \frac{7}{25}, \frac{283}{1000}, \frac{71}{250}\}$:*
   $$
   \liminf_{x \to \infty} \;\inf_{\substack{0 < h \le (1 - \eta) a x \\ (h, a) = 1,\; 2 \mid a h,\; (a k - h, \ell) = 1}} \frac{R_{a, -;\, 1, 2}^{(\ell, k)}\bigl(x, h;\, (a x)^\alpha\bigr)}{\left(1 - \frac{h}{a x}\right)\Pi_{a, h, \ell}^{\mathrm{R}}(x)} \;\ge\; c_\alpha^{\mathrm{unif}}.
   \tag{1.6}
   $$

*(Endpoint reduction $h = a x \to 0 < h < a x$ in Theorem 2(1): Once `(1.3)`–`(1.4)` are proved uniformly over all admissible $0 < h < a x$, the boundary point $h = a x$ follows immediately by evaluating at $x' := x + \frac{1}{2 a} > \frac{h}{a}$: the extra range $(x, x + \frac{1}{2a}]$ contains at most $1$ prime (contributing $O(1)$), the roughness cutoff $(a x')^\alpha > (a x)^\alpha$ is strictly stronger, and $\Pi_{a, h, \ell}^{\mathrm{R}}(x')/\Pi_{a, h, \ell}^{\mathrm{R}}(x) = 1 + O_a(1/x) \to 1$. Hence throughout Sections 2–4 we take $0 < h < a x$ strictly in Theorem 2(1).)*

---

## 2. Dual Radical Möbius Identities, Character Scaling, and Unified Distribution Lemma

### Lemma 2.1 (Clean Radical Möbius Inclusion–Exclusion Identities)

*Let $a, b \in \mathbb{Z}_{\ge 1}$ satisfy $\gcd(a, b) = 1$, let $S \in \mathbb{Z}$ satisfy $\gcd(S, a b) = 1$, and let $d \in \mathbb{Z}_{\ge 1}$ satisfy $\gcd(d, a b S) = 1$.*
1. *(Direct side, radical Möbius on $b$): For every integer $u$ with $\gcd(u, a b) = 1$,*
   $$
   \mathbf{1}_{\exists\, m \in \mathbb{Z}:\; S = a u + b m,\; (m, b) = 1,\; d \mid m}
   \;=\; \sum_{g \mid \operatorname{rad}(b)} \mu(g)\,\mathbf{1}_{a u \equiv S \pmod{g b d}},
   \qquad
   \sum_{g \mid \operatorname{rad}(b)} \frac{\mu(g)}{\varphi(g b d)} \;=\; \frac{1}{b\,\varphi(d)},
   \tag{2.1a}
   $$
   *with $(g b d, a) = 1$, $(g b d, S) = 1$, and $(u, g b d) = 1 \iff (u, d) = 1$ for every $g \mid \operatorname{rad}(b)$.*
2. *(Switched side, radical Möbius on $a$): For every integer $m$ with $\gcd(m, a b) = 1$ and $\epsilon \in \{+1, -1\}$,*
   $$
   \mathbf{1}_{\exists\, u \in \mathbb{Z}:\; a u + \epsilon b m = S,\; (u, a) = 1,\; d \mid u}
   \;=\; \sum_{g \mid \operatorname{rad}(a)} \mu(g)\,\mathbf{1}_{\epsilon b m \equiv S \pmod{g a d}},
   \qquad
   \sum_{g \mid \operatorname{rad}(a)} \frac{\mu(g)}{\varphi(g a d)} \;=\; \frac{1}{a\,\varphi(d)},
   \tag{2.1b}
   $$
   *with $(g a d, b) = 1$, $(g a d, S) = 1$, and $(m, g a d) = 1 \iff (m, d) = 1$ for every $g \mid \operatorname{rad}(a)$.*

*Proof.* Identical to Lemma 2.1 of frozen `generalized_goldbach_lemoine_ap_bp2_proof.md` and Lemma 2.0 of frozen `admissible_linear_forms_ap_plus_b_pascadi_proof.md`: off $a u \equiv S \pmod b$ (resp. $\epsilon b m \equiv S \pmod a$), both sides vanish identically; on the congruence class, $m := (S - a u)/b \in \mathbb{Z}$ (resp. $u := (S - \epsilon b m)/a \in \mathbb{Z}$), and $(g, d) = 1$ makes $g b d \mid (S - a u) \iff g d \mid m$, whereupon Möbius inversion on $\gcd(m, \operatorname{rad}(b))$ and $\varphi(g b d) = g\,\varphi(b)\varphi(d)$ yield `(2.1a)` and `(2.1b)`. $\square$

### Lemma 2.2 (Unified $\chi$-Twisted Scaled Direct Distribution Lemma — Mode G and Mode R)

*Fix coprime $a, b \ge 1$, $\ell \ge 1$ with $\gcd(\ell, a b) = 1$, $(k, \ell) = 1$, $\eta \in (0, 1)$, $z_0 := \frac{1}{500}$, $(\delta_{\mathrm{comp}}, \varepsilon_{\mathrm{comp}}) = (10^{-5}, 10^{-4})$, $0 < \delta_* < \delta_{\mathrm{comp}}/10$, $\eta_1 = \delta_*/50$, and $\rho \in (0, \delta_*/100)$ ($\tau = \rho^9$). Set $X := N$ and $S := N$ in Mode G, or $b := 1$, $X := a x$, $\sigma \in \{+1, -1\}$, and $S := -\sigma h$ ($0 < h < X$) in Mode R (corresponding to $a p + \sigma h = a p - S$); write the unified normalization shorthand $\Pi(X) := \Pi_{a, b, \ell}^{\mathrm{G}}(N)$ in Mode G and $\Pi(X) := \Pi_{a, h, \ell}^{\mathrm{R}}(X/a)$ in Mode R. Let $0 \le L < U \le X/a$ satisfy $U - L \ge \frac{1}{2}\eta X/a$, with $(S - a u)/b \ge X^{9/10}$ on $u \in (L, U]$ in Mode G and $a u - S = a u + \sigma h > X^{9/10}$ on $u \in (L, U]$ in Mode R. Define*
$$
\mathcal{E}_{a, b}^{(\ell, k)}(L, U;\, S) \;:=\; \left\{m = \frac{S - a p}{b} \text{ (Mode G) or } a p - S \text{ (Mode R)} : L < p \le U,\; p \equiv k \pmod \ell,\; p \nmid a b S,\; m \in \mathbb{Z}_{> 0},\; (m, b) = 1\right\},
$$
*with sifted prime set $\mathcal{P}_{\ell a b S} := \{q \text{ prime} : q \nmid \ell a b S\} \subseteq \{q > 2\}$. For any $r \in \{0, 1, 2, 3, 4\}$, any certified box $\mathbf{B} = \prod_{i=1}^r [X^{a_i}, X^{b_i}]$ (with $b_0 := p_1 \cdots p_r$, empty product $1$ if $r = 0$), fixed cutoff $z$ obeying $z \in [X^{z_0}, X^{a_r}]$ when $r \ge 1$ and $z \in [X^{z_0}, X^{1/4}]$ when $r = 0$, and fixed residual level $D_{\mathrm{res}}$ obeying the exact frozen Mode G / Mode R well-factorability and sign-specific sieve-domain hypotheses ($D_{\mathrm{res}} \ge \max(D_0(\rho), z)$ for `$+$`, $D_{\mathrm{res}} \ge \max(D_0(\rho), z^2)$ for `$-$`), and for every $A > 0$, we have uniformly over all admissible $(S, L, U)$:*
$$
\sum_{\substack{(p_1, \dots, p_r) \in \mathbf{B} \\ p_1 > \dots > p_r,\; (b_0, \ell a b S) = 1}} \sum_{\substack{c \le D_{\mathrm{res}}^{1 + \tau + \rho} \\ c \mid P_{\ell a b S}(z)}} \tilde{\lambda}_c^{\pm}(D_{\mathrm{res}}, z; \rho) \left(\bigl|(\mathcal{E}_{a, b}^{(\ell, k)}(L, U;\, S))_{b_0 c}\bigr| - \frac{|\mathcal{E}_{a, b}^{(\ell, k)}(L, U;\, S)|}{\varphi(b_0 c)}\right) \;\ll_{\ell, a, b, \eta, A, \delta_*, \rho}\; \frac{X}{(\log X)^A},
\tag{2.2}
$$
*and likewise on direct BV-level prime terms ($r \in \{0, 1, 2, 3, 4\}$, $d = b_0 c \le X^{\vartheta_{\mathrm{BV}} + \tau + \rho} < X^{1/2 - \varepsilon_{\mathrm{comp}}/2}$, requiring no well-factorability of $d$).*

*Proof.* First compute the untwisted mass: in Mode G, by **Lemma 2.1 `(2.1a)`** at $d = 1$ (since $\gcd(g b, \ell) = 1$ for every $g \mid \operatorname{rad}(b)$, CRT combines $a p \equiv N \pmod{g b}$ and $p \equiv k \pmod \ell$ into a single unit class modulo $g b \ell$) and fixed-modulus Siegel–Walfisz on $(L, U]$,
$$
\bigl|\mathcal{E}_{a, b}^{(\ell, k)}(L, U;\, N)\bigr| \;=\; \sum_{g \mid \operatorname{rad}(b)} \mu(g)\,\frac{\pi(U) - \pi(L)}{\varphi(g b \ell)} + O_{\ell, a, b, A}\!\left(\frac{N}{(\log N)^A}\right) \;=\; \frac{\pi(U) - \pi(L)}{b\,\varphi(\ell)} + O_{\ell, a, b, A}\!\left(\frac{N}{(\log N)^A}\right)
\tag{2.3}
$$
(and in Mode R, $b = 1$ directly gives $\frac{\pi(U) - \pi(L)}{\varphi(\ell)} + O_{\ell, a, A}(X (\log X)^{-A})$). Substituting `(2.1a)` and `(2.3)` into `(2.2)` reduces `(2.2)` to bounding, for each of the $\tau(\operatorname{rad}(b)) = O_b(1)$ fixed divisors $g \mid \operatorname{rad}(b)$, the congruence discrepancy of primes $p \in (L, U]$ with $p \equiv k \pmod \ell$ in $a p \equiv S \pmod{g b d}$ (with $(d, \ell a b S) = 1$, hence $(g b d, \ell a S) = 1$ because $\gcd(\ell, b) = 1$!).
- **Direct BV pieces ($r \in \{0, 1, 2, 3, 4\}$, $d \le X^{1/2 - \varepsilon_{\mathrm{comp}}/2}$):** For each $g \mid \operatorname{rad}(b)$, since $(g b d, \ell) = 1$ and $(a, g b d) = 1$, CRT combines $p \equiv S \overline{a} \pmod{g b d}$ and $p \equiv k \pmod \ell$ into a single unit class $p \equiv c(d) \pmod{g b d \ell}$ with $q := g b d \ell \le b^2 \ell X^{1/2 - \varepsilon_{\mathrm{comp}}/2} \le X^{1/2 - \varepsilon_{\mathrm{comp}}/3}$, so classical Bombieri–Vinogradov (taking $\max_{(c, q) = 1}$ inside the $q$-sum!) directly bounds the modulus-summed discrepancy $\sum_{q \le X^{1/2 - \varepsilon_{\mathrm{comp}}/3}} \max_{(c, q) = 1}\bigl|(\pi(U; q, c) - \pi(L; q, c)) - \frac{\pi(U) - \pi(L)}{\varphi(q)}\bigr| \ll_{\ell, a, b, A} X (\log X)^{-A}$!
- **Spectral pieces:** Expand $\mathbf{1}_{p \equiv k \pmod \ell} = \frac{1}{\varphi(\ell)} \sum_{\chi \pmod \ell} \overline{\chi}(k)\,\chi(p)$. Pass to $\Lambda(u)\chi(u)$ on $O(\log\log X)$ dyadic shells $[X', 2 X']$ (clipped to $(L, U]$, discarding $u \le (X/a)(\log X)^{-K_0}$ where $K_0 := A + 10$) with roughness cutoff $z_{\mathrm{SW}}' := (a X')^{1/(\log\log(a X'))^3} > 2\ell a b$, and apply Heath–Brown's $k = 3$ identity at scale $X'$:
  1. **Type II ($u \sim N_{\mathrm{var}} \in [X^{2\delta_*}, X^{1/3 + \delta_*}]$, $v \sim M$, $N_{\mathrm{var}} M \asymp X'$, $|\beta_v| \le \tau(v)^5$):** Subdivide into $\Delta_0$-rectangles and truncate $|\beta_v|$ at $T_0 := (\log X)^{C_1}$. On boundary rectangles and the tail $|\beta_v| > T_0$, setting $n := a u v$ (using $|\chi| \le 1$, $\tau(u v) \le \tau(n)$, and noting $g b d \mid |S - n| \neq 0$) bounds both absolutely by Shiu's theorem uniformly in $S$ (exact analogue of `romanov_chi_233_384_proof.md` `(2.5)`). On each interior rectangle, use the exact character-scaling identity **$\chi(v) = \overline{\chi}(a)\,\chi(a v)$** (valid with $|\overline{\chi}(a)| = 1$ since $\gcd(\ell, a) = 1$!), define the **$1$-bounded** $a$-scaled coefficient $\beta'_{v'} := \frac{\beta_{v'/a}}{T_0}\mathbf{1}_{a \mid v',\, |\beta_{v'/a}| \le T_0}$ on $v' \sim M' := a M$ (so $N_{\mathrm{var}} M' \asymp a X' \in [X(\log X)^{-K_0}, 2 X]$), and absorb $g b$ into the first modulus factor ($\gamma'_1(g b q_1) := \gamma_1(q_1)$, $Q_1' := g b Q_1$, keeping $(g b q_1, \ell S) = 1$ because $\gcd(\ell, b) = 1$ and preserving `(1.1)` and `(1.2a)`/`(1.2b)` via frozen `goldbach_233_384_bridge_proof.md` Lemma 2.1(3)'s $\ge 0.98\,\delta_*$ slack!). Since $(g b d, a) = 1$, $(u v', g b d) = 1 \iff (u v, g b d) = 1$ and $a u v \equiv S \pmod{g b d} \iff u v' \equiv S \pmod{g b d}$, so **Corollary 2.3 of frozen `romanov_chi_233_384_proof.md`** (covering both $\chi = \chi_0$ and $\chi \neq \chi_0$!) applies **100% verbatim** at scale $a X'$ and literal shift $S$!
  2. **Type I (outside Type II, one $N_1 > X^{1/3 + \delta_*}$ and all five remaining variables $< X^{2\delta_*}$):** Since $(a, g b d) = 1$ and $(S, g b d) = 1$, every term with $(u, g b d) > 1$ has $\mathbf{1}_{a u n_1 \equiv S \pmod{g b d}} = 0$ and $\mathbf{1}_{(u n_1, g b d) = 1} = 0$, so both sides of the discrepancy vanish identically. Discarding $(u, g b d) > 1$ leaves only $(a u, g b d) = 1$, on which $a u n_1 \equiv S \pmod{g b d} \iff n_1 \equiv S\overline{a u} \pmod{g b d}$ is a single reduced class modulo $g b d$ with $(g b d, \ell) = 1$, bounded verbatim by untwisted Lichtman Lemma 3.4 for $\chi = \chi_0$ and **Lemma 2.4(1) of frozen `romanov_chi_233_384_proof.md`** for $\chi \neq \chi_0$!
  3. **Type $I_2$ (outside Type II, two $N_1, N_2 > X^{1/3 + \delta_*}$ and all four remaining variables $< X^{2\delta_*}$, giving $M \ll X^{8\delta_*}$):** Pull out the unit constant $\overline{\chi}(a)$ ($\chi(m n_1 n_2) = \overline{\chi}(a)\chi(a m n_1 n_2)$), scale $m' := a m$ ($M' := a M$, $Y' := a X'$, preserving $Y'/M' = X'/M \gg_a X^{1 - 8\delta_*}/(\log X)^{K_0}$ identically, so $g b d \le b^2 X^{0.61} < (Y'/M')^{2/3 - 3\delta_*}$ for large $X$!), and apply untwisted Lichtman Proposition 3.2 for $\chi = \chi_0$ and **Lemma 2.4(2) of frozen `romanov_chi_233_384_proof.md`** for $\chi \neq \chi_0$ at scale $a X'$ and literal shift $S$!
  4. **Moving-cutoff transfer & $\mathcal{P}_{\ell a b}$-sifted 2D Selberg strip (retaining small primes $q \mid S$ with $q \nmid \ell a b$!):** Pairwise disjoint half-open mesh sub-boxes $\mathbf{B}' = \mathbf{B} \cap \{p_r \in J_{m_r}\}$ transfer moving cutoffs identically to `goldbach_chen_v2_233_384_proof.md` Lemma 2.1(2). On lower-freezing strips ($B := b_0 q_0 \le X^{0.61}$, $(B, \ell a b S) = 1$, $m = B r$ with $r \le \frac{2 X}{b B}$ and $a p = S - b B r$ in Mode G or $a p = B r \mp h$ in Mode R), elements with $p < X^{z_0}$ contribute $O(X^{z_0})$ per prefix $B$, while every remaining element satisfies $(r, S) = 1$ and $(r(S - b B r), P_{\ell a b}(X^{z_0})) = 1$ (resp. $(r(B r \mp h), P_{\ell a}(X^{z_0})) = 1$). Apply the 2D Selberg upper sieve (Friedlander–Iwaniec Theorem 6.9) at level $D_{\mathrm{sel}} := (X/(b B))^{1/4} \ge X^{0.095} \gg X^{2 z_0}$ sifting $r$ over **ALL** primes $q < z := X^{z_0}$ with $q \nmid \ell a b$ (explicitly **retaining** all small primes $q \mid S$ with $q \nmid \ell a b$!):
     - For $q \nmid \ell a b S B$: 2 distinct forbidden residues ($g(q) = \frac{2}{q}$);
     - For $q \mid S$ ($q \nmid \ell a b B$): both forms vanish in the single forbidden residue $r \equiv 0 \pmod q$ ($g(q) = \frac{1}{q}$);
     - For $q \mid B$: all prime divisors of $B$ are $\ge z$, so no such $q < z$ occurs!
     Separating $q = 2$ yields the exact Euler-product identity
     $$
     \prod_{\substack{q < z \\ q \nmid \ell a b}} \bigl(1 - g(q)\bigr)
     \;=\; \kappa_2 \prod_{\substack{2 < q < z \\ q \nmid \ell a b}} \left(1 - \frac{2}{q}\right) \prod_{\substack{2 < q < z \\ q \mid S,\; q \nmid \ell a b}} \frac{q - 1}{q - 2},
     \qquad \kappa_2 := \begin{cases} \tfrac{1}{2}, & 2 \mid S \text{ and } 2 \nmid \ell, \\ 1, & 2 \mid \ell a b. \end{cases}
     $$
     By Mertens' theorem, the first odd-prime product is $\ll_{\ell, a, b} (\log z)^{-2}$, and the second is $\le \frac{\varphi(\ell)}{C_2} C(a b S; \ell) \ll_\ell C(a b S; \ell)$; multiplying by $\frac{2 X}{b B}$ gives the uniform bound $\ll_{\ell, a, b} \frac{2 C(a b S; \ell)\, X}{a b B (\log X)^2}$ ($= \frac{\Pi_{a, b, \ell}^{\mathrm{G}}(N)}{B}$ in Mode G, and $\asymp_a \frac{\Pi_{a, h, \ell}^{\mathrm{R}}(x)}{B}$ in Mode R!), contributing $O_{\ell, a, b}(\rho^9)\Pi(X)$ uniformly in ALL admissible $S$! $\square$

---

## 3. Unified Clipped-Shell $\chi$-Twisted Switching Proposition

### Proposition 3.1 (Master Switched Bilinear Equidistribution via Lemma 2.1 `(2.1b)`, $b$-Scaling, and Character Orthogonality)

*Fix coprime $a, b \ge 1$, $\ell \ge 1$ with $\gcd(\ell, a b) = 1$, $(k, \ell) = 1$, $\eta \in (0, 1)$, $A > 0$, $B := A + 30$, $\Delta := 1 + (\log X)^{-B}$, $(\delta_{\mathrm{comp}}, \varepsilon_{\mathrm{comp}}) = (10^{-5}, 10^{-4})$, $0 < \delta_* < \delta_{\mathrm{comp}}/10$, and $\rho \in (0, \delta_*/100)$.*
- *In **Mode G** ($X = N$, $Y := N$, $S = N$ obeying `(1.1a)`, $\epsilon = +1$, $k' := (N - a k)\overline{b} \pmod \ell$, target interval $[A_0, B_0) \subseteq [N^{9/10}, N/b)$ with $B_0 - A_0 \ge \frac{1}{2}\eta N/b$, $\mathcal{T}$ any of the seven Goldbach switching tuple families of ordered tuples $(p_1, \dots, p_r, m')$ with $r \in \{1, 2, 3, 4\}$, $(p_1 \cdots p_r m', \ell a b N) = 1$, $p_1 \cdots p_r m' \in [A_0, B_0)$, $p_1 \in [N^{z_0}, Y^{1/3}]$, $P^-(m') \ge p_{\mathrm{cut}}(p_1, \dots, p_r) \ge N^{z_0}$, and $X_{\mathcal{T}} := |\mathcal{T}|$),*
  $$
  \#\left\{(p_1, \dots, p_r, m') \in \mathcal{T} : \frac{N - b p_1 \cdots p_r m'}{a} \text{ is prime and } \equiv k \pmod \ell\right\}
  \;\le\; \bigl(C_{\mathrm{sw}}^{\mathrm{Gold}} + O(\rho) + o_{\ell, a, b, \eta, \rho}(1)\bigr)\frac{2 C(a b N;\, \ell)\, X_{\mathcal{T}}}{a \log N} \;+\; o_{\ell, a, b, \eta, \rho}\bigl(\Pi_{a, b, \ell}^{\mathrm{G}}(N)\bigr),
  \tag{3.1}
  $$
  *uniformly over all admissible $N$ and $[A_0, B_0)$ ($C_{\mathrm{sw}}^{\mathrm{Gold}} \le 3.357052$).*
- *In **Mode R** ($b = 1$, $X = a x$, sign $\sigma \in \{+1, -1\}$, $0 < h < X$ with $(h, a) = 1, 2 \mid a h$, $(a k + \sigma h, \ell) = 1$, **$S := -\sigma h$**, **$\epsilon := -1$** — so $u = \frac{S - \epsilon n}{a} = \frac{n - \sigma h}{a}$ and $\epsilon S = \sigma h$! — $k' := a k + \sigma h \pmod \ell$, target interval $(A_0, B_0] = (h + X^{9/10}, X + h]$ with $Y := X + h$ for $\sigma = +1$, or $(A_0, B_0] = (X^{9/10}, X - h]$ with $Y := X$ and $h \le (1 - \eta) X$ for $\sigma = -1$, $\mathcal{T}$ any of the seven Mode R switching tuple families of ordered tuples $(p_1, \dots, p_r, m')$ on $(A_0, B_0]$ with $r \in \{1, 2, 3, 4\}$, $(p_1 \cdots p_r m', \ell a h) = 1$, $p_1 \in [X^{z_0}, Y^{1/3}]$, and $X_{\mathcal{T}} := |\mathcal{T}|$),*
  $$
  \#\left\{(p_1, \dots, p_r, m') \in \mathcal{T} : \frac{p_1 \cdots p_r m' - \sigma h}{a} \text{ is prime and } \equiv k \pmod \ell\right\}
  \;\le\; \bigl(C_{\mathrm{sw}}^{\mathrm{unif}} + O(\rho) + o_{\ell, a, \eta, \rho}(1)\bigr)\frac{2 C(a h;\, \ell)\, X_{\mathcal{T}}}{a \log X} \;+\; o_{\ell, a, \eta, \rho}\bigl(\Pi_{a, h, \ell}^{\mathrm{R}}(x)\bigr),
  \tag{3.2}
  $$
  *uniformly over all admissible $h$ ($C_{\mathrm{sw}}^{\mathrm{unif}} \le 3.361126$).*

*Proof.* Set $Y_0 := N/b$ (Mode G), $Y_0 := X + h$ (Mode R `$+$`), or $Y_0 := X$ (Mode R `$-$`), $J := \lfloor 4\log_2 \log X \rfloor$, and $y_{\min} := 2^{-J} Y_0 \in [Y_0/(\log X)^4,\, 2 Y_0/(\log X)^4)$. Discard globally all tuples with $n \le y_{\min}$ (bounded tuple multiplicity $\le \binom{500}{r}$ bounds this discard by $O(X (\log X)^{-4}) = o_{\ell, a, b, \eta}(\Pi)$ uniformly!), all tuples with complementary prime $p < X^{1/2}$ (ensuring every surviving prime $p \ge X^{1/2} > \ell a b$ obeys $(p, \ell a b) = 1$ and $(p, P_{\ell a b S}(X^{1/5})) = 1$), any closed lower endpoint $n = A_0$ ($O(1)$), and the global boundary collar $\mathcal{C}_{\mathrm{shell}}$ enclosing all surviving clipped shell endpoints $a_y := \max(y, A_0)$, $b_y := \min(2y, B_0)$ ($y = 2^{-j} Y_0$, $1 \le j \le J$, retaining ONLY $a_y < b_y$). Note that every surviving shell satisfies $b y \in [\frac{1}{2} X (\log X)^{-4},\, 2 X]$ (lying strictly inside the frozen scale-transfer window $[X(\log X)^{-5}, 3 X]$ of `goldbach_233_384_bridge_proof.md` Lemma 2.1(3)!) and $(a_y, b_y] \subseteq (A_0, B_0]$ are pairwise disjoint.

On each interior $\Delta$-box $\vec{\ell}$ and clipped interior shell $\mathcal{I}_y^{\circ} := (\Delta a_y, \Delta^{-1} b_y]$, pass to the clipped single product rectangle
$$
\mathcal{R}_{\vec{\ell}, y} \;:=\; I_{\ell_1}^{\mathrm{clip}} \times \left(\frac{a_y}{\Delta^{\ell_1}},\; \frac{b_y}{\Delta^{\ell_1 + 1}}\right] \;\subset\; (N_{\mathrm{var}}, 2 N_{\mathrm{var}}] \times (M, 2 M]
\qquad \left(N_{\mathrm{var}} := \frac{3}{4}\Delta^{\ell_1},\;\; M := \frac{y}{\Delta^{\ell_1}}\right),
$$
with explicit box-minimum roughness cutoff $z_{\vec{\ell}}^* := \inf_{(p_1, \dots, p_r) \in \prod_{j=1}^r I_{\ell_j}^{\mathrm{clip}}} p_{\mathrm{cut}}(p_1, \dots, p_r)$ (using the actual Mode G / Mode R cutoff of $\mathcal{T}$: $\sqrt{Y / (p_1 p_2)}$ for $S_{13}'$, the designated named prime $p_j$ with $j = 3$ for $S_{15}'$, $j = 2$ for $S_{16}'$, and $j = r$ for the other named-prime families, or a fixed $X$-power; in all cases $\Delta^{-1} p_{\mathrm{cut}} \le z_{\vec{\ell}}^* \le p_{\mathrm{cut}}$), clipped factorization count $0 \le \beta_{m_0}^{(\vec{\ell}, y)} \le C_r' := \binom{500}{r - 1}$, $\widetilde{\beta}_{m_0}^{(\vec{\ell}, y)} := \beta_{m_0}^{(\vec{\ell}, y)} / C_r' \in [0, 1]$, and untwisted mass $X_{\vec{\ell}, y} := \sum_{(p_1, m_0) \in \mathcal{R}_{\vec{\ell}, y}} \alpha_{p_1} \beta_{m_0}^{(\vec{\ell}, y)}$. Note EVERY $(p_1, m_0) \in \mathcal{R}_{\vec{\ell}, y}$ obeys $A_0 \le a_y < p_1 m_0 < b_y \le B_0$!

Enforce the AP condition on $p$ ($p \equiv k \pmod \ell \iff p_1 m_0 \equiv k' \pmod \ell$) simultaneously with **Lemma 2.1 `(2.1b)`** (radical Möbius on $a$). For every $d \ge 1$ with $(d, \ell a b S) = 1$, the weighted multiset $\mathcal{M}_{\vec{\ell}, y}$ of surviving quotients $u = (S - \epsilon b p_1 m_0)/a$ with $(u, a) = 1$ and $u \equiv k \pmod \ell$ obeys the exact decomposition
$$
\bigl|(\mathcal{M}_{\vec{\ell}, y})_d\bigr| \;=\; \frac{X_{\vec{\ell}, y}}{a\,\varphi(\ell)\,\varphi(d)} \;+\; \sum_{g \mid \operatorname{rad}(a)} \mu(g)\,\mathcal{D}_{\ell}(g a d) \;+\; E_{\mathrm{cop}}(d),
\tag{3.3}
$$
where:
- $E_{\mathrm{cop}}(d) := -\frac{1}{a\,\varphi(\ell)\,\varphi(d)} \sum_{(p_1 m_0, d) > 1} \alpha_{p_1}\beta_{m_0}^{(\vec{\ell}, y)}$ obeys the **summed** bound $\sum_{d \le X^{0.61}} |E_{\mathrm{cop}}(d)| \ll_r \frac{y}{a\,\varphi(\ell)} X^{-z_0} \log X = O_{\ell, a, b, A, \delta_*, \rho}(y (\log X)^{-H})$ (identical to frozen `goldbach_chen_v2_233_384_proof.md`, lines 237–242, since $P^-(p_1 m_0) \ge X^{z_0}$ and $\sum_{d \le D,\, q \mid d} \frac{1}{\varphi(d)} \ll \frac{\log D}{q - 1}$);
- $\mathcal{D}_{\ell}(g a d) := \sum_{p_1, m_0} \alpha_{p_1}\beta_{m_0}^{(\vec{\ell}, y)}\!\left(\mathbf{1}_{\epsilon b p_1 m_0 \equiv S \pmod{g a d},\; p_1 m_0 \equiv k' \pmod \ell} - \frac{\mathbf{1}_{(p_1 m_0, g a d) = 1}}{\varphi(\ell)\varphi(g a d)}\right)$.

Set $H := 4(B + 1) + A + 8$ and apply the signed 3-step Buchstab upper sieve at $X$-scale cutoffs $X^{1/5}, X^{1/500}$ (sifting by $\mathcal{P}_{\ell a b S}$, with short-interval $q_3$-freezing $[R, R_+)$ and strict $s(R) \ge 2$ branching before expanding $\tilde{\lambda}^-$):
1. **Main term and $\varphi(\ell)$ cancellation:** Extracting $\frac{1}{a\,\varphi(\ell)} X_{\vec{\ell}, y} \cdot V_{\ell a b S}(X^{z_0}) = (1 + o_{\ell, a, b}(1))\frac{2 C(a b S;\, \ell)\, X_{\vec{\ell}, y}}{a \log X}\cdot \frac{e^{-\gamma}}{z_0}$ (cancelling $\varphi(\ell)$ identically!) from every term of the signed 3-step Buchstab identity and applying the exact finite-$z_0$ cancellation identity of frozen `goldbach_chen_v2_233_384_proof.md` Lemma 2.3(1) yields $\bigl(C_{\mathrm{sw}} + O(\rho) + o_{\ell, a, b, \rho}(1)\bigr)\frac{2 C(a b S;\, \ell)\, X_{\vec{\ell}, y}}{a \log X}$ plus additive error $O_{\ell, a, b, A, \delta_*, \rho}(y (\log X)^{-H})$.
2. **Distribution remainders for each $g \mid \operatorname{rad}(a)$:** Since $\gcd(\ell, a b) = 1$, we have $(g a d, \ell b) = 1$!
   - **On BV pieces** (0-, 1-, 2-prime cutoff terms at $X^{z_0}$ and active $s(R) \ge 2$ 3-prime BV fallback blocks): CRT combines $\epsilon b p_1 m_0 \equiv S \pmod{g a d}$ and $p_1 m_0 \equiv k' \pmod \ell$ into a single reduced residue class $p_1 m_0 \equiv c(d) \pmod{g a d \ell}$ with $q := g a d \ell \le a^2 \ell X^{1/2 - \varepsilon_{\mathrm{comp}} + \tau + \rho} \le (b y)^{1/2 - \varepsilon_{\mathrm{comp}}/2}$; Iwaniec–Kowalski Theorem 17.4 (placing $\max_{(c, q) = 1}$ inside the $q$-sum!) bounds $\mathcal{D}_\ell(g a d)$ at exponent $2 H + 9$ by $O_{\ell, a, b, A, \delta_*, \rho}(y (\log X)^{-H})$!
   - **On active ($s(R) \ge 2$) 3-prime spectral blocks:** Expand $\mathbf{1}_{p_1 m_0 \equiv k' \pmod \ell} = \frac{1}{\varphi(\ell)} \sum_{\chi \pmod \ell} \overline{\chi}(k')\,\chi(p_1)\,\chi(m_0)$. Use $\chi(m_0) = \overline{\chi}(b)\,\chi(b m_0)$ ($|\overline{\chi}(b)| = 1$ since $\gcd(\ell, b) = 1$!), define the **$1$-bounded** $b$-scaled coefficient $\widetilde{\beta}'_{m'} := \widetilde{\beta}_{m'/b}^{(\vec{\ell}, y)}\mathbf{1}_{b \mid m'}$ supported on $m' \sim M' := b M$ ($N_{\mathrm{var}} M' = \frac{3}{4} b y$, scale $b y \in [\frac{1}{2} X (\log X)^{-4}, 2 X]$), absorb $g a$ into the first modulus factor ($Q_1' := g a Q_1$, keeping $(g a q_1, \ell S) = 1$ and preserving `(1.1)` and `(1.2a)`/`(1.2b)` via frozen Lemma 2.1(3)'s $\ge 0.98\,\delta_*$ slack!), and invoke **Corollary 2.3 of frozen `romanov_chi_233_384_proof.md`** at scale $b y$ and literal shift $\epsilon S$ (noting that for $\chi = \chi_0$ this yields the exact main term $\frac{1}{\varphi(\ell)\varphi(g a d)}$ while every $\chi \neq \chi_0$ main term is $O_{\ell, A'}(y / (\varphi(g a d)(\log X)^{A'}))$ by Lemma 2.1(2) of `romanov_chi_233_384_proof.md`)!
3. **Full-tuple summation:** Summing over all $O((\log X)^{4(B + 1)})$ interior boxes and surviving shells ($\sum_y y \le 4 Y_0$) gives total additive error $O_{\ell, a, b, A, \delta_*, \rho}(X (\log X)^{-A - 8}) = o_{\ell, a, b, \eta, \rho}(\Pi)$ and $\sum_{\vec{\ell}, y} X_{\vec{\ell}, y} \le X_{\mathcal{T}} + o_{\ell, a, b, \eta}(\Pi)$, proving `(3.1)` and `(3.2)`! $\square$

---

## 4. Completion of Proofs of Theorems 1 and 2

### Proof of Theorem 1 (Mode G)

Fix coprime $a, b \ge 1$, $\gcd(\ell, a b) = 1$, $(k, \ell) = 1$, $\eta \in (0, 1)$, an admissible $N$ obeying `(1.1a)`, and any $[\theta_1, \theta_2] \subseteq [0, 1]$ with $\theta_2 - \theta_1 \ge \eta$. Set
$$
L \;:=\; \max\!\left(\theta_1 \frac{N}{a},\; \frac{N^{9/10}}{a}\right), \qquad U \;:=\; \min\!\left(\theta_2 \frac{N}{a},\; \frac{N - b N^{9/10}}{a}\right), \qquad
A_0 \;:=\; \frac{N - a U}{b}, \qquad B_0 \;:=\; \frac{N - a L}{b}.
$$
For large $N$, $U - L = (\theta_2 - \theta_1)\frac{N}{a}(1 + O_{b, \eta}(N^{-1/10})) \ge \frac{1}{2}\eta \frac{N}{a}$, and every $m = \frac{N - a p}{b} \in \mathcal{E}_{a, b}^{(\ell, k)}(L, U; N)$ satisfies $(m, \ell a b N) = 1$ and **$N^{9/10} \le A_0 \le m < B_0 < N/b \le N$** (discarding the single possible boundary prime with $m = N^{9/10}$ costs $O(1)$!). Because $m \in (N^{9/10}, N)$ literally at scale $N$, pointwise consequences `(1)`, `(3)`, and `(4)` of frozen `goldbach_chen_v2_233_384_proof.md` (Section 1), Lemma 3.1 (13-term weighted sieve), and Lemma 3.2 (rough-$P_2$ identity with literal cutoff $N^\alpha$) hold **verbatim** for $\mathcal{E}_{a, b}^{(\ell, k)}(L, U; N)$!
1. **Direct side:** By `(2.3)` and $V_{\ell a b N}(N^t) = (1 + o_{\ell, a, b}(1))\frac{2 \varphi(\ell) C(a b N; \ell) e^{-\gamma}}{t \log N}$, $\varphi(\ell)$ cancels identically, giving localized direct main term $(\theta_2 - \theta_1)\frac{e^{-\gamma}}{t}\Pi_{a, b, \ell}^{\mathrm{G}}(N)$. Applying **Lemma 2.2** with $A = 3$ gives total direct equidistribution error $O_{\ell, a, b, \eta, \delta_*, \rho}(N (\log N)^{-3}) = o_{\ell, a, b, \eta, \delta_*, \rho}((\theta_2 - \theta_1)\Pi_{a, b, \ell}^{\mathrm{G}}(N))$ uniformly over all admissible $N$ and $[\theta_1, \theta_2]$ (since $\theta_2 - \theta_1 \ge \eta$ and $C(a b N; \ell) \ge C_2 / \varphi(\ell)$!).
2. **Switched side:** By **Proposition 3.1 `(3.1)`** and the uniform macroscopic subinterval rough-number upper bound and PNT asymptotic (Lemma 2.1 of frozen `localized_goldbach_and_neg_polignac_chen_proof.md` — using $0 \le A_* - A \le X_0/(\log X_0)^2$ for PNT and Tenenbaum Ch. III.6, Theorem 6.4 for $u > 2 + \frac{3\log\log X_0}{\log z}$, applied with $\alpha_0 = A_0/N$, $\beta_0 = B_0/N \le 1/b$, $\Delta_0 = \frac{\theta_2 - \theta_1}{b}(1 + o_\eta(1)) \ge \frac{\eta}{2 b}$!), every switched representation mass $X_{\mathcal{T}}$ on $(A_0, B_0)$ is bounded above by $(1 + o_{b, \eta}(1))\frac{\theta_2 - \theta_1}{b}$ times the full scale-$N$ Goldbach switched integral! Substituting into `(3.1)` gives
   $$
   \frac{2 C(a b N;\, \ell)\, X_{\mathcal{T}}}{a \log N} \;\le\; \bigl(1 + o_{\ell, a, b, \eta}(1)\bigr) I_{\mathcal{T}}\,(\theta_2 - \theta_1)\,\Pi_{a, b, \ell}^{\mathrm{G}}(N).
   $$
3. **Certification:** Dividing by $(\theta_2 - \theta_1)\Pi_{a, b, \ell}^{\mathrm{G}}(N)$, taking the uniform $\liminf_{N \to \infty} \inf_{\theta_2 - \theta_1 \ge \eta}$ first and sending $\rho \downarrow 0$ afterward, reproduces the exact Mode G expressions certified by frozen [`certify_goldbach_chen_v2_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_goldbach_chen_v2_exact_Q.py) (SHA-256 `8101556F90EE7389FC6E45C4AB38DDA994D152964E0DF9AFE1111608E8448C87`, Codex Round 5 `ACCEPT`), proving `(1.1)` and `(1.2)`! $\square$

### Proof of Theorem 2 (Mode R)

Fix $a \ge 1$, $\gcd(\ell, a) = 1$, $(k, \ell) = 1$, and $\eta \in (0, 1)$, and set $X := a x$ (so $X^\alpha = (a x)^\alpha \ge x^\alpha$ literally!).
- **Part (1) (Positive shift $a p + h = P_2$, $\sigma = +1$, $S = -h$, $0 < h < X$):** Take $L := \frac{X^{9/10}}{a}$, $U := x = \frac{X}{a}$, $A_0 := h + X^{9/10}$, $B_0 := X + h =: Y \in (X, 2 X)$. Every $n = a p + h \in \mathcal{E}_{a, 1}^{(\ell, k)}(L, U; -h)$ satisfies $(n, \ell a h) = 1$ and $X^{9/10} < h + X^{9/10} < n \le Y < 2 X$, so Lemma 4.1 (Mode R 13-term weighted sieve with exact piecewise $\Phi_{\mathrm{unif}}$ and $Y^{1/3}, (Y/p_1)^{1/2}, (Y/(p_1 p_2))^{1/2}$ cutoffs) and Lemma 4.2 (Mode R rough-$P_2$ identity at scale $X$) of frozen `uniform_polignac_and_ap_goldbach_chen_proof.md` hold verbatim! Direct main term: $\frac{\pi(x)}{\varphi(\ell)} V_{\ell a h}(X^t) = (1 + o_{\ell, a}(1))\frac{e^{-\gamma}}{t}\Pi_{a, h, \ell}^{\mathrm{R}}(x)$ (since $\frac{\log X}{\log x} \to 1$ and $\varphi(\ell)$ cancels identically). Direct equidistribution error: **Lemma 2.2** with $A = 3$ gives $O_{\ell, a, \delta_*, \rho}(X (\log X)^{-3}) = o_{\ell, a, \delta_*, \rho}(\Pi_{a, h, \ell}^{\mathrm{R}}(x))$ uniformly in $0 < h < X$. Switched side: **Proposition 3.1 `(3.2)`** (with $\sigma = +1, S = -h, \epsilon = -1$) plus Lemma 2.0 of frozen `uniform_polignac_and_ap_goldbach_chen_proof.md` (with uniform $Y$-to-$X$ strip $T := \sqrt{X/p_1} \ge 2^{-1/6} X^{1/3}$ contributing $O_{\ell, a, \rho}(\Pi_{a, h, \ell}^{\mathrm{R}}(x)/\log x)$!) bounds every switched mass $X_{\mathcal{T}}$ by $(1 + o(1)) I_{\mathcal{T}} \frac{X}{\log X}$, giving $\frac{2 C(a h; \ell)\, X_{\mathcal{T}}}{a \log X} \le (1 + o_{\ell, a}(1)) I_{\mathcal{T}}\,\Pi_{a, h, \ell}^{\mathrm{R}}(x)$ (cancelling $a$ identically!). Dividing by $\Pi_{a, h, \ell}^{\mathrm{R}}(x)$ reproduces frozen [`certify_uniform_polignac_chen_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_uniform_polignac_chen_exact_Q.py) (SHA-256 `D31E4F25FA9D12DAD7C4183FE254D816659ECF8AE60075F99101D62EC56AA20C`, Codex Round 5 `ACCEPT`), proving `(1.3)` and `(1.4)`.
- **Part (2) (Negative shift $a p - h = P_2$, $\sigma = -1$, $S = +h$, $0 < h \le (1 - \eta) X$):** Take $L := \frac{h + X^{9/10}}{a}$, $U := x = \frac{X}{a}$, $A_0 := X^{9/10}$, $B_0 := X - h \in [\eta X, X)$. Every $n = a p - h \in \mathcal{E}_{a, 1}^{(\ell, k)}(L, U; +h)$ satisfies $(n, \ell a h) = 1$ and $X^{9/10} < n \le X - h < X$, so the exact Mode R 13-term weighted sieve (with piecewise $\Phi_{\mathrm{unif}}$) and rough-$P_2$ identity at scale $X$ hold verbatim! Direct main term: $\frac{\pi(x) - \pi(L)}{\varphi(\ell)} V_{\ell a h}(X^t) = (1 + o_{\ell, a, \eta}(1))(1 - \frac{h}{a x})\frac{e^{-\gamma}}{t}\Pi_{a, h, \ell}^{\mathrm{R}}(x)$, with direct equidistribution error $O_{\ell, a, \eta, \delta_*, \rho}(X (\log X)^{-3}) = o_{\ell, a, \eta, \delta_*, \rho}((1 - \frac{h}{a x})\Pi_{a, h, \ell}^{\mathrm{R}}(x))$ by **Lemma 2.2** ($A = 3$). Switched side: **Proposition 3.1 `(3.2)`** (with $\sigma = -1, S = +h, \epsilon = -1$) plus Lemma 2.1 of frozen `localized_goldbach_and_neg_polignac_chen_proof.md` ($\alpha_0 = X^{-1/10} \to 0$, $\beta_0 = 1 - \frac{h}{X} \in [\eta, 1]$) bounds every switched mass $X_{\mathcal{T}}$ on $(X^{9/10}, X - h]$ by $(1 + o_\eta(1))(1 - \frac{h}{a x}) I_{\mathcal{T}} \frac{X}{\log X}$, giving $\frac{2 C(a h; \ell)\, X_{\mathcal{T}}}{a \log X} \le (1 + o_{\ell, a, \eta}(1))(1 - \frac{h}{a x}) I_{\mathcal{T}}\,\Pi_{a, h, \ell}^{\mathrm{R}}(x)$ (cancelling $a$ identically!). Dividing by $(1 - \frac{h}{a x})\Pi_{a, h, \ell}^{\mathrm{R}}(x)$ reproduces frozen [`certify_uniform_polignac_chen_exact_Q.py`](file:///C:/Users/A/.gemini/antigravity/brain/26eaac9a-f27c-4ba8-bda8-d744c5485546/scratch/certify_uniform_polignac_chen_exact_Q.py) (SHA-256 `D31E4F25FA9D12DAD7C4183FE254D816659ECF8AE60075F99101D62EC56AA20C`), proving `(1.5)` and `(1.6)`! $\blacksquare$
