# Breaking the $3/5$ Barrier for Goldbach and Uniform Large Residues: $\vartheta_{\max} = \frac{233}{384} > \frac{3}{5}$ via Spectral Cauchy–Schwarz and Hecke Fourth Moments

This technical note gives a complete, self-contained analytic proof of a refinement of Jared Duker Lichtman's uniform-in-$a$ bilinear dispersion estimate (`arXiv:2309.08522`, Proposition 5.2 and Theorem 1.7) that raises the unconditional level of distribution of primes in arithmetic progressions with triply well-factorable weights **uniformly for all nonzero residues $0 < |a| \le x^{1+\varepsilon/10000}$ (in particular for all $0 < |a| \le 2x$)** from Lichtman's $\frac{153}{256} = 0.59765625$ to
$$
\vartheta_{\max} \;=\; \frac{15 - 2\theta}{24} \;=\; \frac{5 - \frac{2}{3}\theta}{8} \;=\; \frac{233}{384} \;=\; 0.606770833\ldots \;>\; \frac{3}{5} \;=\; 0.60,
$$
using only the published Kim–Sarnak exponent $\theta = \frac{7}{32}$, Deshouillers–Iwaniec (1982) Theorem 2, Iwaniec's reverse Kuznetsov trace formula (Iwaniec, *Spectral Methods of Automorphic Forms*, Theorem 9.3), Deligne's theorem, Young's explicit Eisenstein theory (`arXiv:1710.03624`), and Atkin–Lehner–Li newform theory. Along the way, Lemma A0 supplies a self-contained exact-shift repair of the reciprocity-phase step in Lichtman's Lemma 4.6 (`arXiv:2309.08522`, p. 13) for large residues $|a| \le x^{1+\delta_0}$.

---

## 1. Main Theorems

Throughout, $\theta = \frac{7}{32}$ denotes the Kim–Sarnak bound towards both the Selberg eigenvalue conjecture ($\lambda_1(\Gamma_0(q)) \ge \frac{1}{4} - \frac{\theta^2}{4}$) and the Ramanujan–Petersson conjecture at finite places ($|\lambda_g(p)| \le p^{\theta/2} + p^{-\theta/2}$ for primitive Maass newforms $g$ of level $q$ and $p \nmid q$, hence $|\lambda_g(k)| \le \tau(k)\,k^{\theta/2}$ for all $(k, q) = 1$). We write $n \sim N$ for the **closed** dyadic interval $N \le n \le 2N$ (so that $n = 1$ is included whenever $N = 1$, and any interval $[1, Q]$ with $Q \ge 1$ is partitioned into $O(\log(2Q))$ disjoint subsets supported inside closed dyadic blocks $[Q^{(j)}, 2 Q^{(j)}]$ with $Q^{(j)} \ge 1$, assigning any shared integer endpoint to a unique block by indicator masking). Whenever we cite Lichtman's strict convention $N < n \le 2N$ (specifically Theorem 9.1), we separate the singleton $n = 1$ explicitly and cover $[j, 2j]$ ($j \ge 2$) by at most two masked strict blocks $(j/2, j]$ and $(j, 2j]$ of scale $\ge 1$.

### Theorem 1 (Refined Uniform-in-$a$ Well-Factorable Convolution Estimate — Strengthening Lichtman Proposition 5.2)

*Let $\theta = \frac{7}{32}$, $A > 0$, $\eta \in (0, \frac{1}{100})$, $N M \asymp x$, and $0 < |a| \le x^{1 + \eta/100}$ (in particular, all $0 < |a| \le 2x$ for sufficiently large $x$). Let $Q_1, Q_2, Q_3 \ge 1$ satisfy*
$$
Q_1 < \frac{N}{x^\eta}, \qquad N^2 Q_2 Q_3^2 < x^{1 - 8\eta},
\tag{1.1}
$$
*together with **EITHER** Lichtman's original pair*
$$
|a|^\theta N Q_1 Q_2^5 Q_3^2 < x^{2 - 15\eta}, \qquad \left(\frac{N Q_3}{Q_2}\right)^{2\theta} N Q_1 Q_2^5 Q_3^2 < x^{2 - 15\eta},
\tag{1.2a}
$$
***OR** the new spectral Cauchy–Schwarz quartet*
$$
\begin{aligned}
|a|^{\theta/2}\, N Q_1 Q_2^5 Q_3^2 &< x^{2 - 15\eta}, &
|a|^{\theta/2 + 1/4}\, N Q_1 Q_2^4 Q_3^2 &< x^{2 - 15\eta}, \\
(N^2 Q_2 Q_3^2)^\theta |a|^{-\theta/2}\, N Q_1 Q_2^5 Q_3^2 &< x^{2 - 15\eta}, &
(N^2 Q_2 Q_3^2)^\theta |a|^{-\theta/2 + 1/4}\, N Q_1 Q_2^4 Q_3^2 &< x^{2 - 15\eta}.
\end{aligned}
\tag{1.2b}
$$
*Let $(\alpha_n)_{N \le n \le 2N}, (\beta_m)_{M \le m \le 2M}$ be $1$-bounded complex sequences such that $\alpha_n$ satisfies the Siegel–Walfisz condition `(2.2)` of Lichtman (`arXiv:2309.08522`) and is supported on $P^-(n) \ge z_0 := x^{1/(\log\log x)^3}$. Let $(\gamma_{q_1}), (\lambda_{q_2}), (\nu_{q_3})$ be $1$-bounded complex sequences supported on $q_i \in [Q_i, 2Q_i]$ with $(q_i, a) = 1$ ($i = 1, 2, 3$). Set*
$$
\Delta(q; a) := \sum_{N \le n \le 2N} \alpha_n \sum_{M \le m \le 2M} \beta_m \left(\mathbf{1}_{n m \equiv a \pmod q} - \frac{\mathbf{1}_{(nm, q) = 1}}{\varphi(q)}\right).
$$
*Then uniformly over all $0 < |a| \le x^{1 + \eta/100}$ satisfying `(1.1)` and either `(1.2a)` or `(1.2b)`,*
$$
\left|\sum_{Q_1 \le q_1 \le 2Q_1} \sum_{Q_2 \le q_2 \le 2Q_2} \sum_{Q_3 \le q_3 \le 2Q_3} \gamma_{q_1} \lambda_{q_2} \nu_{q_3}\, \Delta(q_1 q_2 q_3; a)\right| \;\ll_{A, \eta}\; \frac{x}{(\log x)^A}.
\tag{1.3}
$$

**Remark 1.1.** When $|a| \ge x^{1 - 8\eta}$ (in particular for Binary Goldbach $a = x$), `(1.1)` gives $N^2 Q_2 Q_3^2 < |a|$, so the second line of `(1.2b)` is strictly implied by the first line of `(1.2b)`.

### Theorem 2 (Breaking the $3/5$ Barrier Uniformly for All $0 < |a| \le x^{1+\varepsilon/10000}$)

*Let $A > 0$, $\theta = \frac{7}{32}$, and $0 < \varepsilon < \frac{13}{1920}$. Let $(\lambda_q)$ be triply well-factorable of level $x^{\vartheta}$ with*
$$
\vartheta \;=\; \frac{15 - 2\theta}{24} - \varepsilon \;=\; \frac{5 - \frac{2}{3}\theta}{8} - \varepsilon \;=\; \frac{233}{384} - \varepsilon \;>\; \frac{3}{5}.
$$
*Then*
$$
\sup_{0 < |a| \le x^{1 + \varepsilon/10000}} \left|\sum_{\substack{q \le x^\vartheta \\ (q, a) = 1}} \lambda_q \left(\pi(x; q, a) - \frac{\pi(x)}{\varphi(q)}\right)\right| \;\ll_{A, \varepsilon}\; \frac{x}{(\log x)^A}.
\tag{1.4}
$$
*More precisely, define for $\beta \ge 0$ the shell exponent (extending the affine formulas directly to $\beta \in [0, 1 + \frac{1}{100}]$)*
$$
V(\beta) \;:=\; \max\!\Bigl(\min\!\Bigl(\frac{5 - 4\theta}{8 - 6\theta},\, \frac{5 - \beta\theta}{8}\Bigr),\; \min\!\Bigl(\frac{5 - \frac{1}{2}\beta\theta}{8},\, \frac{4 - \beta(\frac{1}{2}\theta + \frac{1}{4})}{6},\, \frac{5 + \frac{1}{2}\beta\theta - \theta}{8},\, \frac{4 + \beta(\frac{1}{2}\theta - \frac{1}{4}) - \theta}{6}\Bigr)\Bigr).
$$
*Then for every fixed $\beta_0 \in [0, 1]$ and $0 < \varepsilon < \frac{1}{100}$:*
1. *(Fixed-scale shell.) Uniformly over $x^{\max(0, \beta_0 - \varepsilon/10000)} \le |a| \le x^{\beta_0 + \varepsilon/10000}$, `(1.4)` holds with level $\vartheta = V(\beta_0) - \varepsilon$.*
2. *(All residues up to $x^{\alpha + \varepsilon/10000}$.) Uniformly over all $0 < |a| \le x^{\alpha + \varepsilon/10000}$ ($\alpha \in [0, 1]$), `(1.4)` holds with level*
   $$
   \vartheta_{\mathrm{unif}}(\alpha) \;:=\; \inf_{0 \le \beta \le \alpha} V(\beta) - \varepsilon \;=\;
   \begin{cases}
   \min\!\Bigl(\frac{5 - 4\theta}{8 - 6\theta},\; \frac{5 - \alpha\theta}{8}\Bigr) - \varepsilon & \text{if } 0 \le \alpha \le \frac{2}{3}, \\[6pt]
   \frac{233}{384} - \varepsilon & \text{if } \frac{2}{3} \le \alpha \le 1.
   \end{cases}
   \tag{1.5}
   $$

---

## 2. Upstream Dispersion Inequalities, Repair of Lemma 4.6, and Reduction of $\mathcal{W}_{k\neq 0}$

### 2.1 Verification of All Upstream Dispersion Size Hypotheses

Assume `(1.1)` and either `(1.2a)` or `(1.2b)` hold for $0 < |a| \le x^{1 + \eta/100}$ and $Q_1, Q_2, Q_3 \ge 1$. Since $|a| \ge 1$, both `(1.2a)` and the first inequality of `(1.2b)` imply the baseline bound
$$
N Q_1 Q_2^5 Q_3^2 \;<\; x^{2 - 15\eta}.
\tag{2.1a}
$$
In Lichtman's proof of Proposition 5.2 (`arXiv:2309.08522`, lines 737–790), we factor $q_2 = q_2' q_2''$ and $q_3 = q_3' q_3''$ into rough ($P^- > z_0$) and smooth ($P^+ \le z_0$) parts and dyadically partition each factor into closed intervals $[Q_i', 2 Q_i']$, $[Q_i'', 2 Q_i'']$ with $Q_i', Q_i'' \ge 1$ ($Q_i' Q_i'' \asymp Q_i$; note $q_i' = 1$ or $q_i'' = 1$ is included in $[1, 2]$!). Setting $d := q_2'' q_3'' \sim D \le y_0^2 = x^{2/\log\log x}$ and $r := q_2' q_3' \sim R_{\mathrm{comb}} \asymp Q_2' Q_3'$ (so $D R_{\mathrm{comb}} \asymp Q_2 Q_3$), every upstream size hypothesis of Lichtman §§4–5 follows directly from `(1.1)` and `(2.1a)`:
1. **Proposition 4.5 (`lines 389, 753`):** $N > Q_1 x^\eta > Q_1 D (\log x)^C$ and $N \le (N^2 Q_2 Q_3^2)^{1/2} < x^{1/2 - 4\eta}$, hence $M \asymp x / N \gg x^{1/2 + 4\eta} > (\log x)^C$.
2. **Lemma 4.7 `(4.3)–(4.4)` = `(5.17)–(5.18)`:** Since $Q_1, Q_3 \ge 1$ and $Q_1 \le N$,
   $$
   (Q_2 Q_3 N^{3/2})^{18} \;\le\; (N^2 Q_2 Q_3^2)^{13} (N Q_1 Q_2^5 Q_3^2) \;<\; x^{15 - 119\eta} \implies D R_{\mathrm{comb}} N^{3/2} \ll Q_2 Q_3 N^{3/2} < x^{5/6 - 6\eta} \ll x^{1 - 2\eta},
   $$
   $$
   (Q_1 Q_2 Q_3)^8 \;\le\; (N^2 Q_2 Q_3^2)^3 (N Q_1 Q_2^5 Q_3^2) \;<\; x^{5 - 39\eta} \implies Q_1 D R_{\mathrm{comb}} \ll Q_1 Q_2 Q_3 < x^{5/8 - 4\eta} \ll x^{2/3} < x^{1 - 2\eta}.
   $$
3. **Lemma 4.6 `(4.1)–(4.2)`:** $Q_1 R_{\mathrm{comb}} \ll Q_1 Q_2 Q_3 < x^{5/8 - 4\eta} < x^{2/3}$, and since $N M \asymp x$ and $Q_2 \ge 1$,
   $$
   N Q_1 R_{\mathrm{comb}}^2 \;\ll\; N Q_1 Q_2^2 Q_3^2 \;\le\; N Q_1 Q_2^5 Q_3^2 \;<\; x^{2 - 15\eta} \implies Q_1 R_{\mathrm{comb}}^2 < M x^{1 - 3\eta}.
   $$

### 2.2 Lemma A0 (Self-Contained Exact-Shift Repair of Lichtman Lemma 4.6 for Large Residues)

In Lichtman's printed proof of Lemma 4.6 (`arXiv:2309.08522`, p. 13, lines 455–462), Bézout reciprocity leaves a smooth phase $e\!\left(\frac{a h}{q d r_1 r_2 n_1}\right)$ whose argument can be $\gg 1$ when $|a| \asymp x$, so replacing it by $1 + O((|a|/x)\log^6 x)$ does not give an $x^{-1+\varepsilon}$ error. We repair this step **with zero Taylor approximation error** by an exact Fourier shift and $4$-variable Abel summation.

*Let $N M \asymp x$, $0 < |a| \le x^{1 + \delta_0}$ ($\delta_0 \in [0, \frac{\eta}{100}]$), $1 \le D \le y_0^2$, $d \sim D$ with $(d, a) = 1$, $1 \le Q_1, Q_2', Q_3' \le x$, $R_{\mathrm{comb}} \asymp Q_2' Q_3'$, and $H_2 := \frac{Q_1 D R_{\mathrm{comb}}^2}{M}\log^5 x \le x^{O(1)}$. Fix the smooth cutoff $\psi_0 \in C_c^\infty([\frac{1}{2}, \frac{5}{2}])$ with $0 \le \psi_0 \le 1$ and $\psi_0 \equiv 1$ on $[1, 2]$. Consider the exponential sum $\mathcal{E}_3(d)$ of Lichtman (`arXiv:2309.08522`, lines 792–800) with $1$-bounded $(\alpha_n)$ supported on $P^-(n) \ge z_0$ and with $\lambda_{d, r}$ given by Lichtman's rough convolution (`lines 744–750`, fixed $d \sim D$, $1$-bounded $\lambda_{q_2' q_2''}, \nu_{q_3' q_3''}$, supported on $P^-(r) > z_0$):*
$$
\mathcal{E}_3(d) := \sum_{(q, a)=1} \psi_0\!\left(\frac{q}{Q_1}\right) \sum_{\substack{r_1, r_2 \sim R_{\mathrm{comb}} \\ (r_1, a r_2)=1 \\ (r_2, a q d r_1)=1}} \frac{\lambda_{d, r_1}\overline{\lambda_{d, r_2}}}{q r_1 r_2} \sum_{\substack{n_1, n_2 \sim N,\; n_1 \equiv n_2 \pmod{q d} \\ (n_1, n_2 q d r_1)=1,\; (n_2, n_1 q d r_2)=1 \\ |n_1 - n_2| \ge N/(\log x)^C}} \alpha_{n_1}\overline{\alpha_{n_2}} \sum_{1 \le |h| \le H_2} \widehat{\psi}_0\!\left(\frac{h M}{q d r_1 r_2}\right) e\!\left(\frac{a h \overline{n_1 r_2}}{q d r_1} + \frac{a h \overline{n_2 q d r_1}}{r_2}\right).
$$
*Then (with empty sum if $H_2 < 1$),*
$$
\bigl|\mathcal{E}_3(d)\bigr| \;\ll\; \tau(d)^2\,\exp\!\bigl(O((\log\log x)^8)\bigr)\left(1 + \frac{|a|}{x}\right)^5 (\log x)^{21} \sup_{\substack{q_{2,i}'' q_{3,i}'' = d\;(i=1,2) \\ \mathcal{N},\; \pm \\ \widetilde{Q} \in \{Q_1/2, Q_1, 2Q_1\} \\ \widetilde{Q} \le Q' \le 2\widetilde{Q} \\ B_1, B_2 \le 2 R_{\mathrm{comb}},\; H' \le H_2 \\ |u| \le U}} \bigl|\mathcal{W}_{\pm}(d; q_{2,i}'', q_{3,i}'', \mathcal{N}, \widetilde{Q}, Q', B_1, B_2, H', u)\bigr|,
\tag{2.1b}
$$
*where $U := 3 + \frac{|a|}{M N} \ll 1 + \frac{|a|}{x}$, the supremum ranges over smooth factorizations $q_{2,1}'' q_{3,1}'' = q_{2,2}'' q_{3,2}'' = d$ and cross-coprime sets $\mathcal{N}$ (meaning $(a_1, b_1), (a_2, b_2) \in \mathcal{N} \implies (a_1, b_2) = (a_2, b_1) = 1$), and $\mathcal{W}_{\pm}$ is the exact sum $\mathcal{W}$ of Lichtman Lemma 5.1 (`lines 509–521`, with scales $(\widetilde{Q}, Q_3', Q_2')$, one-sided $h$-range $1 \le \pm h \le H'$, $1$-bounded rough factors $\gamma_{r}, \lambda_{s}$ on $r \sim Q_3', s \sim Q_2'$ obtained by fixing $q_{2,i}'', q_{3,i}''$, upper product cutoffs $r_1 s_1 \le B_1, r_2 s_2 \le B_2$, and $1$-bounded $\alpha_{n_1}^{(u)} := \psi_0(u + \frac{a}{M n_1})\alpha_{n_1}$ in place of $\alpha_{n_1}$).*

*Proof.* Expand the two rough convolutions $\lambda_{d, r_1}$ and $\overline{\lambda_{d, r_2}}$ (`lines 744–750`) by fixing the smooth factorizations $q_{2,1}'' q_{3,1}'' = d$ and $q_{2,2}'' q_{3,2}'' = d$ (at most $\tau(d)^2$ pairs, retained explicitly in `(2.1b)`!), so $r_1 = r_1' s_1'$ and $r_2 = r_2' s_2'$ with $r_i' \sim Q_3'$, $s_i' \sim Q_2'$, $r_i' s_i' \sim R_{\mathrm{comb}}$, and $1$-bounded coefficients $\gamma_{r_i'}^{(i)} \lambda_{s_i'}^{(i)}$ (note that the lower product cutoff $r_i' s_i' \ge R_{\mathrm{comb}}$ is a difference of two upper cutoffs $r_i' s_i' \le B_i$).

Next, apply Maynard's rough-integer coprimality partition (Maynard, `arXiv:2006.06572`, Lemma 13.2 / Oxford accepted Lemma 14.5, which partitions the pairs $(n_1 r_2, n_2)$ of integers with all prime factors $\ge z_0$ into $O(\exp(O((\log\log x)^8)))$ disjoint cross-coprime sets $\mathcal{N}$, with **zero error**, independently of $a$ and of the summand). On each fixed $\mathcal{N}$, since $(q d r_1, n_1 r_2) = 1$ and $(n_2, n_1 r_2) = 1$, exact Bézout reciprocity gives
$$
\frac{a h \overline{n_1 r_2}}{q d r_1} + \frac{a h \overline{n_2 q d r_1}}{r_2} \;\equiv\; \frac{a h \overline{n_2 q d r_1}(n_1 - n_2)}{n_1 r_2} + \frac{a h}{q d r_1 r_2 n_1} \pmod 1.
$$
By $\widehat{\psi}_0(\xi) = \int_{\mathbb{R}} \psi_0(t) e(-\xi t)\,dt$ with $\xi := \frac{h M}{q d r_1 r_2}$ and the shift $t = u + \frac{a}{M n_1}$, we obtain the **exact** identity
$$
\widehat{\psi}_0\!\left(\frac{h M}{q d r_1 r_2}\right) e\!\left(\frac{a h}{q d r_1 r_2 n_1}\right)
\;=\; \int_{-U}^{U} \psi_0\!\left(u + \frac{a}{M n_1}\right) e\!\left(-\frac{h M u}{q d r_1 r_2}\right) du,
$$
where $U := 3 + \frac{|a|}{M N} \ll 1 + \frac{|a|}{x}$ (since $\operatorname{supp}(\psi_0) \subset [\frac{1}{2}, \frac{5}{2}]$ and $n_1 \ge N$, $|u| \le \frac{5}{2} + \frac{|a|}{M N} < U$ for either sign of $a$). Pull the $u$-integral outside (losing at most $2 U \ll 1 + |a|/x$) and absorb $\psi_0(u + \frac{a}{M n_1})$ into $\alpha_{n_1}$, setting $\alpha_{n_1}^{(u)} := \psi_0(u + \frac{a}{M n_1})\alpha_{n_1}$ (still $1$-bounded since $0 \le \psi_0 \le 1$).

For each fixed $u \in [-U, U]$, split $1 \le |h| \le H_2$ into $h > 0$ and $h < 0$, split the support $[Q_1/2, 5Q_1/2]$ of $\psi_0(q/Q_1)$ into three closed dyadic blocks $[\widetilde{Q}, 2\widetilde{Q}]$ ($\widetilde{Q} \in \{Q_1/2, Q_1, 2Q_1\}$; intersecting with $[Q_1/2, 5Q_1/2]$ and noting that any lower endpoint adjustment costs an absolute constant), and remove the smooth weight $W_u(h, q, r_1, r_2) := \psi_0(q/Q_1)\, e(\mp \frac{h M u}{q d r_1 r_2})$ via $4$-variable Riemann–Stieltjes partial summation over the box $(h, q, r_1, r_2) \in [1, H_2] \times [\widetilde{Q}, 2\widetilde{Q}] \times [R_{\mathrm{comb}}, 2 R_{\mathrm{comb}}]^2$ (treating the inner sum over $(n_1, n_2)$ and the $(r_i', s_i')$-factorizations with $r_i' s_i' = r_i$ as part of the coefficient $c(h, q, r_1, r_2)$, so rectangular upper limits $r_i \le B_i$ produce precisely the upper product cutoffs $r_i' s_i' \le B_i$!). Because $d \asymp D$ and $|\frac{h M u}{q d r_1 r_2}| \ll U \log^5 x$ throughout the box, every mixed partial derivative satisfies
$$
\left|\left(\prod_{j \in I} \partial_j\right) W_u(h, q, r_1, r_2)\right| \;\ll\; (1 + U \log^5 x)^{|I|} \prod_{j \in I} j^{-1} \qquad (\forall I \subseteq \{h, q, r_1, r_2\}).
$$
Integrating over the $16$ faces $\prod_{j \in I}[a_j, b_j]$ (where $q, r_1, r_2$ contribute $O(1)$ and $h$ contributes $O(\log(2 H_2)) = O(\log x)$) yields total variation $O((1 + U \log^5 x)^4 \log x) = O((1 + |a|/x)^4 (\log x)^{21})$. Multiplying by $2 U$ gives `(2.1b)`.

Finally, to apply Lichtman's Lemma 5.1 (or our refined version below) to $\mathcal{W}_{\pm}$ on each block $\widetilde{Q} \in \{Q_1/2, Q_1, 2Q_1\}$ (note $\widetilde{Q} \le 2 Q_1$ can exceed $N x^{-\eta}$ by a factor $2$!), we invoke Lemma 5.1 with internal parameter **$\eta' := 0.99\,\eta$**: for sufficiently large $x$, $\widetilde{Q} \le 2 Q_1 < 2 N x^{-\eta} < N x^{-\eta'}$, $N^2 (Q_3')^2 Q_2' \le N^2 Q_2 Q_3^2 < x^{1 - 8\eta} < x^{1 - 7\eta'}$, and every monomial in `(1.2a)` or `(1.2b)` satisfies $< x^{2 - 15\eta} < x^{2 - 14\eta'}$ (with $1$-bounded asymmetric coefficients $\alpha_{n_1}^{(u)}, \overline{\alpha_{n_2}}$ and one-sided $h$-range, both directly compatible with Lichtman's Cauchy–Schwarz at `line 563`!). Since $d \le y_0^2 = x^{2/\log\log x}$ implies $\tau(d)^2 = x^{o(1)}$ and $|a| \le x^{1 + \eta/100}$, the prefactor in `(2.1b)` is $\ll x^{\eta/20 + o(1)}$, while $\mathcal{W}_{\pm} \ll N^2 / (\widetilde{Q} x^{\eta'}) \ll N^2 / (Q_1 x^{0.99\eta})$, leaving a net bound $\mathcal{E}_3(d) \ll N^2 / (Q_1 x^{0.94\eta - o(1)}) \ll N^2 / (Q_1 x^{\eta/10})$, strictly meeting Lichtman's target `(line 790)`! $\square$

### 2.3 Reduction of $\mathcal{W}_{k\neq 0}$ and Variable Separation (Lemma A)

In Lichtman's proof of Lemma 5.1 (`arXiv:2309.08522`, lines 525–613, with internal parameter $\eta' = 0.99\eta$, and $(Q, R, S)$ denoting $(\widetilde{Q}, Q_3', Q_2')$, where $Q \le 2 Q_1$, $R \le Q_3$, $S \le Q_2$, and every final monomial in `(1.1)`–`(1.2b)` is non-decreasing in $Q, R, S$), the **only** place where `(1.2a)` is used is in showing the off-diagonal bound
$$
\mathcal{W}_{k \neq 0} \;\ll\; \frac{N^2 R^2 S^3}{x^{6\eta'}}
\tag{2.1}
$$
(Lichtman `(5.5)`), since the diagonal term $\mathcal{W}_{k=0}$ in `(5.6)` requires only $N^2 R^2 S < x^{1 - 7\eta'}$. At lines 567–612 of Lichtman (`arXiv:2309.08522`), the variables satisfy:
- $n_1, n_2 \in [N, 2N]$, $r_1, r_2 \in [R, 2R]$, $s_2^{\mathrm{out}} \in [S, 2S]$, and inner variables $s_1, s_2^{\mathrm{in}} \in [S, 2S]$ with $(s_1 s_2^{\mathrm{in}}, a) = 1$,
- $b := n_2 r_1 \in [N R, 4 N R]$, $c := n_1 r_2 s_2^{\mathrm{out}} \in [N R S, 8 N R S]$, $z := s_1 s_2^{\mathrm{in}} \in [S^2, 4 S^2]$ with **$(z, a) = 1$** (no common divisor is pulled out of $b, c$, or $z$),
- $1 \le |f| \le 2 N / Q$, $1 \le |h_1|, |h_2| \le H' \le H_2 \ll H := \frac{Q D R^2 S^2}{M}\log^5 x = x^{o(1)} Q R^2 S^2 / M$, $y = f(h_1 s_1 - h_2 s_2^{\mathrm{in}}) \neq 0$.

Dyadically partitioning $b, c, z, |f|, |y|$ into $O(\log^2 x)$ closed dyadic ranges $[B, 2B], \dots, [Y, 2Y]$ (with $B \in [N R, 4 N R]$, $C \in [N R S, 8 N R S]$, $Z \in [S^2, 4 S^2]$, $1 \le F \ll N / Q$, and $1 \le Y \ll x^{o(1)} N R^2 S^3 / M = x^{o(1)} N^2 R^2 S^3 / x$) and taking $a > 0$ by complex conjugation if $a < 0$, we have
$$
\mathcal{W}_{k\neq 0} \;\ll\; x^{o(1)} \sup_{\substack{B \asymp NR,\; C \asymp NRS,\; Z \asymp S^2 \\ 1 \le F \ll N/Q,\; 1 \le Y \ll x^{o(1)} N^2 R^2 S^3 / x}} \mathcal{W}(B, C, Z, Y, F),
$$
where
$$
\mathcal{W}(B, C, Z, Y, F) \;:=\; \sum_{\substack{z \sim Z \\ (z, a) = 1}} \sum_{y \sim Y} b_{z, y}\, \epsilon_{z, y} \sum_{\substack{b, c \\ (c, z b) = 1}} \psi_0\!\left(\frac{b}{B}\right) \psi_0\!\left(\frac{c}{C}\right) e\!\left(\frac{a y \overline{zb}}{c}\right),
\tag{2.2}
$$
with $|\epsilon_{z, y}| = 1$, $b_{z, y} \ge 0$ supported on $(z, a) = 1$. Defining the unrestricted norm $\|\mathbf{b}\|_2^2 := \sum_{z\sim Z}\sum_{y\sim Y} b_{z, y}^2$ and the coprime-stripped norms $\|\widetilde{\mathbf{b}}(n'')\|_2^2 := \sum_{z\sim Z}\sum_{Y/n'' \le y' \le 2Y/n'',\, (y', a)=1} b_{z, n'' y'}^2$ (for $n'' \mid a^\infty$, $n'' \le 2Y$), Lichtman's multiplicity count `(5.10)–(5.13)` gives uniformly for all $1 \le Y \ll x^{o(1)} N^2 R^2 S^3 / x$:
$$
\|\mathbf{b}\|_2^2 \;\ll\; x^{o(1)} (H S)^2 F, \qquad
\|\widetilde{\mathbf{b}}(n'')\|_2^2 \;\ll\; x^{o(1)} \frac{(H S)^2 F}{n''} \qquad (\forall n'' \mid a^\infty,\; n'' \le 2 Y).
\tag{2.3}
$$
Note also that by $N^2 R^2 S < x^{1 - 8\eta}$,
$$
Y \;\ll\; x^{o(1)} \frac{N^2 R^2 S^3}{x} \;\asymp\; x^{o(1)} \frac{C B Z}{x} \;<\; Z x^{-7\eta}.
\tag{2.4}
$$

### Lemma A (Poisson Summation and Exact Variable Separation)

*Fix $0 < \varepsilon_1 < \eta / 1000$. Suppose $B \asymp N R$, $C \asymp N R S$, $Z \asymp S^2$, $1 \le Y \ll x^{o(1)} C B Z / x$ with $Y \ll Z x^{-7\eta}$, and $0 < a \le x^{1 + \eta/100}$. Then*
$$
\mathcal{W}(B, C, Z, Y, F) \;\ll_{\varepsilon_1}\; (a x)^{\varepsilon_1} B\sqrt{Y Z}\, \|\mathbf{b}\|_2 \;+\; x^{\varepsilon_1} \sum_{\pm} \sup_{\substack{1 \le M' \ll (C/B) x^{\varepsilon_1} \\ t_1, t_2 \in \mathbb{R}}} \frac{B\sqrt{Z}}{(1 + |t_1|)^4 (1 + |t_2|)^4} \left|\mathcal{K}^{\pm}(M'; t_1, t_2)\right|,
\tag{2.5}
$$
*where, setting $X := \frac{C\sqrt{Z}}{4\pi\sqrt{a M' Y}}$ and $f_{t_1, t_2}(u) := \eta_0(X u)\,(X u)^{i(t_1 - t_2)}$ (with a fixed $\eta_0 \in C_c^\infty([\frac{1}{40}, 40])$ identically $1$ on $[\frac{1}{20}, 20]$),*
$$
\mathcal{K}^{\pm}(M'; t_1, t_2) \;:=\; \sum_{\substack{z \sim Z \\ (z, a) = 1}} \sum_{y \sim Y} \sum_{m \sim M'} a_m\, b'_{z, y} \sum_{\substack{c \ge 1 \\ (c, z) = 1}} \frac{1}{c\sqrt{z}}\, f_{t_1, t_2}\!\left(\frac{4\pi\sqrt{a m y}}{c\sqrt{z}}\right) S(m \overline{z}, \pm a y; c),
\tag{2.6}
$$
*with $|a_m| \le 1$ ($a_m := m^{-i(t_1 + t_2)/2} \mathbf{1}_{M' \le m \le 2M'}$) and $|b'_{z, y}| \asymp b_{z, y}$ ($b'_{z, y} := \epsilon_{z, y} b_{z, y} \sqrt{z/Z}\, y^{-i(t_1-t_2)/2} z^{i(t_1-t_2)/2}$). Moreover, for every $1 \le M' \ll (C/B) x^{\varepsilon_1}$,*
$$
\frac{(M')^2}{Z} \;\ll\; x^{2\varepsilon_1}, \qquad X^2 \;\gg\; \frac{C B Z}{a Y x^{\varepsilon_1}} \;\gg\; \frac{x}{a x^{2\varepsilon_1}} \;\ge\; x^{-\eta/100 - 2\varepsilon_1}.
\tag{2.7}
$$

*Proof.* For each fixed $c$ with $(c, z) = 1$, Poisson summation in $b \pmod c$ gives
$$
\sum_{\substack{b \in \mathbb{Z} \\ (b, c) = 1}} \psi_0\!\left(\frac{b}{B}\right) e\!\left(\frac{a y \overline{z b}}{c}\right)
= \frac{B}{c} \sum_{m \in \mathbb{Z}} \widehat{\psi_0}\!\left(\frac{m B}{c}\right) S(m \overline{z}, a y; c).
$$
- For $m = 0$, $|S(0, a y; c)| = |c_c(a y)| \le (c, a y)$, so $\sum_{c \sim C} \frac{B}{c} |c_c(a y)| \ll B \tau(a y) \ll_{\varepsilon_1} (a x)^{\varepsilon_1} B$; Cauchy–Schwarz over $(z, y)$ yields the first term in `(2.5)`.
- For $m \neq 0$, Schwartz decay $\widehat{\psi_0}^{(j)}(\xi) \ll_{j, A'} (1 + |\xi|)^{-A'}$ kills $|m| > (C/B) x^{\varepsilon_1}$ to $O_A(x^{-A})$. Partition $1 \le |m| \le (C/B) x^{\varepsilon_1}$ into $O(\log x)$ closed dyadic intervals $M' \le |m| \le 2M'$ ($1 \le M' \ll (C/B) x^{\varepsilon_1}$, splitting $m > 0$ and $m < 0$ via $S(-m\overline{z}, a y; c) = S(m\overline{z}, -a y; c)$). Let $\Lambda := M' B / C > 0$, $u := \frac{4\pi\sqrt{a m y}}{c\sqrt{z}} \asymp 1/X$, $v_1 := \frac{c}{C} = \frac{4\pi\sqrt{a m y}}{C\sqrt{z}\, u} \in [\frac{1}{2}, \frac{5}{2}]$, and $w_2 := \frac{m B}{c \Lambda} = \frac{B\sqrt{m z}\, u}{4\pi\Lambda\sqrt{a y}} \in [\frac{1}{10}, 10]$. Let $\eta_2 \in C_c^\infty([\frac{1}{20}, 20])$ be $1$ on $[\frac{1}{10}, 10]$, and define $H_\Lambda(v_1, w_2) := \psi_0(v_1)\, \widehat{\psi_0}(\pm \Lambda w_2)\, \eta_2(w_2)$. By Leibniz's rule, for all $j_1, j_2 \ge 0$ and choosing $A' \ge j_2$,
$$
\left|\partial_{v_1}^{j_1}\partial_{w_2}^{j_2} H_\Lambda(v_1, w_2)\right| \;\ll_{j_1, j_2, A'}\; \sum_{h=0}^{j_2} \Lambda^h (1 + \Lambda)^{-A'} \;\ll_{j_1, j_2, A'}\; (1 + \Lambda)^{-A' + j_2} \;\ll_{j_1, j_2}\; 1
$$
uniformly in $\Lambda > 0$. Thus $|\widetilde{H}_\Lambda(i t_1, i t_2)| \ll_{A'} (1 + |t_1|)^{-A'}(1 + |t_2|)^{-A'}$ uniformly in $\Lambda > 0$, and 2D Mellin inversion yields
$$
\psi_0\!\left(\frac{c}{C}\right) \widehat{\psi_0}\!\left(\pm \frac{m B}{c}\right) = \frac{1}{(2\pi)^2} \iint_{\mathbb{R}^2} \widetilde{H}_\Lambda(i t_1, i t_2)\, c_0(t_1, t_2)\, m^{-i(t_1 + t_2)/2}\, y^{-i(t_1 - t_2)/2} z^{i(t_1 - t_2)/2}\, f_{t_1, t_2}(u)\, dt_1\, dt_2,
$$
with $|c_0(t_1, t_2)| = 1$. Writing $\frac{B}{c} = B\sqrt{Z}\cdot\frac{1}{c\sqrt{z}}\sqrt{\frac{z}{Z}}$ and integrating over $(t_1, t_2)$ yields `(2.5)–(2.6)`, and `(2.7)` follows from $C / B \asymp S \asymp \sqrt{Z}$ and $Y \ll x^{o(1)} C B Z / x$. $\square$

---

## 3. Exact Fricke-Cusp Hecke Factorization & Orthonormal Oldform Basis (Lemma B)

Fix $z \ge 1$ with $(z, a) = 1$, equip $\Gamma_0(z)$ with $\langle f_1, f_2 \rangle_{\Gamma_0(z)} := \int_{\Gamma_0(z)\backslash \mathbb{H}} f_1(\tau)\overline{f_2(\tau)}\frac{dx\,dy}{y^2}$, and take scaling matrices $\sigma_\infty := I$ and $\sigma_0 := W_z := \begin{pmatrix} 0 & -1/\sqrt{z} \\ \sqrt{z} & 0 \end{pmatrix}$.

### Lemma B1 (Exact Kloosterman Identification at $(\infty, 0)$)

*With $\sigma_\infty = I$ and $\sigma_0 = W_z$, the positive lower-left entries $\gamma$ of matrices in $\Gamma_0(z) W_z$ are $\{c\sqrt{z} : c \in \mathbb{Z}_{\ge 1},\; (c, z) = 1\}$, and for every $m \ge 1$, $n \in \mathbb{Z}\setminus\{0\}$, and $(c, z) = 1$,*
$$
S_{\infty, 0}(m, n; c\sqrt{z}) \;=\; S(m \overline{z}, n; c).
\tag{3.1}
$$

*Proof.* For $M = \begin{pmatrix} \alpha & \beta \\ c_1 z & c \end{pmatrix} \in \Gamma_0(z)$ ($\alpha c - \beta c_1 z = 1$, $c > 0$, $(c, z) = 1$), $M W_z = \begin{pmatrix} \beta\sqrt{z} & -\alpha/\sqrt{z} \\ c\sqrt{z} & -c_1\sqrt{z} \end{pmatrix}$ has $\gamma = c\sqrt{z}$, $a'/\gamma = \beta/c$, and $d'/\gamma = -c_1/c$. Setting $u := -c_1 \pmod c$, $\alpha c + \beta u z = 1$ gives $(u, c) = 1$ and $\beta \equiv \overline{z u} \pmod c$, with $u$ running bijectively over $(\mathbb{Z}/c\mathbb{Z})^\times$, giving `(3.1)`. $\square$

### Lemma B2 (Orthonormal Oldform Basis and Exact Factorization at Cusp $0$)

*Let $z \ge 1$ and $k \ge 1$ satisfy $(k, z) = 1$.*
1. *(Maass cusp forms.) $L^2_{\mathrm{cusp}}(\Gamma_0(z)\backslash \mathbb{H}) = \bigoplus_{q \mid z} \bigoplus_{g \in \mathcal{B}^*(\Gamma_0(q))} V_g(z)$, where $\mathcal{B}^*(\Gamma_0(q))$ is an orthonormal basis (w.r.t. $\langle\cdot,\cdot\rangle_{\Gamma_0(q)}$) of primitive Hecke–Maass newforms of level $q$ and $V_g(z) = \operatorname{span}\{g|_d : d \mid (z/q)\}$ ($(g|_d)(\tau) := g(d\tau)$). There exists an orthonormal basis $\{f_{g, d} : d \mid (z/q)\}$ of $V_g(z)$ (w.r.t. $\langle\cdot,\cdot\rangle_{\Gamma_0(z)}$) of the form*
   $$
   f_{g, d}(\tau) \;=\; \nu(q, z)^{-1/2} \sum_{e \mid d} \xi_g(d, e)\, g(e\tau), \qquad \nu(q, z) := [\Gamma_0(q) : \Gamma_0(z)] = \frac{z}{q}\prod_{\substack{p \mid z \\ p \nmid q}}\left(1 + \frac{1}{p}\right) \ge \frac{z}{q},
   \tag{3.2}
   $$
   *with $|\xi_g(d, e)| \ll_\varepsilon z^\varepsilon$ uniformly in $z, q, g, d, e$ (and $\xi_g(d, e) = 0$ unless $d/e$ is cubefree). Moreover, for every $f \in V_g(z)$ and every $y' \ge 1$ with $(y', k) = 1$,*
   $$
   \rho_{f, 0}(\pm k y') \;=\; \lambda_g(k)\, \rho_{f, 0}(\pm y'), \qquad
   \rho_{f_{g, d}, \infty}(m) \;=\; \nu(q, z)^{-1/2} \sum_{\substack{e \mid d \\ e \mid m}} \xi_g(d, e)\sqrt{e}\, \rho_{g\infty}(m/e).
   \tag{3.3}
   $$
2. *(Holomorphic cusp forms.) For every even weight $\ell \ge 2$, $S_\ell(\Gamma_0(z))$ admits an orthonormal basis $\{f_{g, d}\}$ ($q \mid z$, $g \in \mathcal{B}^*_\ell(\Gamma_0(q))$, $d \mid (z/q)$) such that for all $(k, z) = (k, y') = 1$,*
   $$
   (k y')^{-\frac{\ell - 1}{2}} \psi_{f_{g, d}, 0}(k y') \;=\; \lambda_g(k)\, (y')^{-\frac{\ell - 1}{2}} \psi_{f_{g, d}, 0}(y'), \qquad |\lambda_g(k)| \le \tau(k).
   \tag{3.4}
   $$
3. *(Eisenstein series.) For every $r \in \mathbb{R}\setminus\{0\}$, the finite-dimensional continuous-spectrum fiber at $s = \frac{1}{2} + i r$ of $\Gamma_0(z)$ admits a unitary change of basis from the cusp Eisenstein basis $\{E_{\mathfrak{c}}(\cdot, \frac{1}{2}+ir)\}$ to an orthonormal Hecke eigenbasis $\{E_j(\cdot, \frac{1}{2}+ir)\}$ (decomposed into $\chi$-isotypic subspaces $V_{\chi, r}(z)$, $q_1^2 \mid z$, $\chi \pmod{q_1}$ primitive) such that for each $E_j \in V_{\chi, r}(z)$ and all $(k, z) = (k, y') = 1$,*
   $$
   (k y')^{ir} \varphi_{E_j, 0, \pm k y'}\!\left(\tfrac{1}{2} + ir\right) \;=\; \lambda_{\chi, r}(k)\, (y')^{ir} \varphi_{E_j, 0, \pm y'}\!\left(\tfrac{1}{2} + ir\right), \qquad |\lambda_{\chi, r}(k)| \le \tau(k).
   \tag{3.5}
   $$

*Proof.*
1. **Maass cusp forms `(3.2)–(3.3)`:** The normalized shifts $h_{g, e}(\tau) := \nu(q, z)^{-1/2} g(e\tau)$ have $\|h_{g, e}\|_{\Gamma_0(z)} = 1$, and their Gram matrix factorizes over primes $p \mid (z/q)$ (Iwaniec–Luo–Sarnak 2000 Prop. 2.6; Blomer–Milićević 2015 Lemma 9):
   - If $p \nmid q$, $\gamma_j := \langle h_{g, 1}, h_{g, p^j}\rangle$ satisfies $\gamma_1 = \frac{\sqrt{p}}{p+1}\lambda_g(p)$ and $\gamma_{j+1} - \frac{\lambda_g(p)}{\sqrt{p}}\gamma_j + \frac{1}{p}\gamma_{j-1} = 0$ ($j \ge 1$). Thus $v_0 := h_{g, 1}$, $v_1 := h_{g, p} - \gamma_1 h_{g, 1}$, and $v_j := h_{g, p^j} - \frac{\lambda_g(p)}{\sqrt{p}} h_{g, p^{j-1}} + \frac{1}{p} h_{g, p^{j-2}}$ ($j \ge 2$) are pairwise orthogonal with
     $$
     \|v_1\|^2 = \frac{p}{(p+1)^2}\!\left(\!\left(\sqrt{p} + \frac{1}{\sqrt{p}}\right)^2 - \lambda_g(p)^2\right), \qquad
     \|v_j\|^2 = \frac{p - 1}{p(p+1)}\!\left(\!\left(\sqrt{p} + \frac{1}{\sqrt{p}}\right)^2 - \lambda_g(p)^2\right) \quad (j \ge 2).
     $$
     By Kim–Sarnak, $(\sqrt{p} + p^{-1/2})^2 - \lambda_g(p)^2 \ge p - p^{7/32} + p^{-1} - p^{-7/32}$, which is $> 0.476$ at $p = 2$ and $= p(1 - O(p^{-25/32}))$ for all $p \ge 2$, giving $\|v_j\|^{-1} = 1 + O(p^{-25/32})$.
   - If $p \parallel q$, $\lambda_g(p) = \pm p^{-1/2}$ and $\gamma_j = (\pm p^{-1})^j$, so $v_0 := h_{g, 1}$ and $v_j := h_{g, p^j} \mp p^{-1} h_{g, p^{j-1}}$ ($j \ge 1$) are orthogonal with $\|v_j\|^2 = 1 - p^{-2} \ge \frac{3}{4}$.
   - If $p^2 \mid q$, $U_p g = 0$, so $\gamma_j = 0$ ($j \ge 1$) and $\{h_{g, p^j}\}_{j \ge 0}$ are already orthonormal.

   Tensoring $v_j / \|v_j\|$ over $p \mid (z/q)$ yields `(3.2)` with cubefree $d/e$ support and $|\xi_g(d, e)| \ll_\varepsilon z^\varepsilon$. Next, $(W_z(g|_d))(\tau) = (W_q g)(\frac{z}{qd}\tau) = \epsilon_g\, g(\frac{z}{qd}\tau) \in V_g(z)$ ($\epsilon_g \in \{\pm 1\}$), so $(W_z f)(\tau) = \sum_{e \mid (z/q)} c_e g(e\tau)$ has $\rho_{f, 0}(n) = \sum_{e \mid (z/q),\, e \mid n} c_e \sqrt{e}\,\rho_{g\infty}(n/e)$. Since $(k, z) = 1 \implies (k, e) = (k, q) = 1$, $e \mid k y' \iff e \mid y'$ and $(k, y'/e) = 1$, so $\rho_{g\infty}(\pm k(y'/e)) = \lambda_g(k)\,\rho_{g\infty}(\pm y'/e)$, proving `(3.3)`.

2. **Holomorphic cusp forms `(3.4)`:** With the weight-$\ell$ slash operator and shifts $d^{\ell/2} g(d\tau)$, $(g|_{\ell}\begin{pmatrix} d & 0 \\ 0 & 1 \end{pmatrix})|_\ell W_z = \epsilon_g\, g|_\ell\begin{pmatrix} z/(qd) & 0 \\ 0 & 1 \end{pmatrix} \in V_g(z)$. Writing $(f|_\ell W_z)(\tau) = \sum_{e \mid (z/q)} c_e e^{\ell/2} g(e\tau)$ gives $n^{-(\ell-1)/2}\psi_{f, 0}(n) = \sum_{e \mid (z/q),\, e \mid n} c_e \sqrt{e}\,(n/e)^{-(\ell-1)/2}\psi_{g, \infty}(n/e)$. Coprimality and Deligne's theorem $|\lambda_g(k)| \le \tau(k)$ give `(3.4)`.

3. **Eisenstein series `(3.5)`:** By Young (`arXiv:1710.03624`, §§8.1, 9.2–9.3, 10.1), for every $r \in \mathbb{R}\setminus\{0\}$ the continuous-spectrum fiber at $s = \frac{1}{2} + i r$ admits a unitary change of basis from $\{E_{\mathfrak{c}}(\cdot, \frac{1}{2}+ir)\}$ to an orthonormal Hecke eigenbasis $\{E_j(\cdot, \frac{1}{2}+ir)\}$ partitioned into $\chi$-isotypic subspaces $V_{\chi, r}(z)$. Because $\Gamma_0(z)$ has trivial nebentypus, $W_z$ commutes with $T_k$ ($(k, z) = 1$) and preserves each primitive packet while reflecting its dilation index, leaving the unramified eigenvalue $\lambda_{\chi, r}(k) = \lambda_{\bar{\chi}, -r}(k) = \sum_{uv=k}\chi(u)\overline{\chi}(v)(u/v)^{ir}$ invariant (bounded by $\tau(k)$). Unitarity preserves both the signed-index Kuznetsov pairing and the large-sieve quadratic form for all $r \neq 0$. $\square$

---

## 4. Kuznetsov–Weil Second Moment and Hecke Fourth Moment (Lemmas C & D)

### Lemma C (Kuznetsov–Weil Second Moment of $\rho_{g\infty}(k)$ on $\Gamma_0(q)$)

*For all integers $q, k \ge 1$ with $(k, q) = 1$ and all real $K \ge 1$,*
$$
S_k(q; K) \;:=\; \sum_{\substack{g \in \mathcal{B}(\Gamma_0(q)) \\ |\kappa_g| \le K}} \frac{|\rho_{g\infty}(k)|^2}{\cosh(\pi \kappa_g)} \;\ll_\varepsilon\; (q k)^\varepsilon K^2 \left(1 + \frac{k^{1/2}}{q}\right).
\tag{4.1}
$$

*Proof.* Take $h(r) := e^{-(r/K)^2}$ ($h(r) \ge e^{-1}$ on $[-K, K]$, $h(it) = e^{t^2/K^2} \ge 1$ on $i[-\frac{1}{4}, \frac{1}{4}]$). By Iwaniec's reverse Kuznetsov trace formula (Iwaniec, *Spectral Methods of Automorphic Forms*, Theorem 9.3, in the $\sqrt{y} K_{i\kappa}(2\pi |n| y)$ normalization as in Young `arXiv:1710.03624` eq. (10.1), dropping the non-negative Eisenstein term; holomorphic forms vanish identically):
$$
e^{-1} S_k(q; K) \;\le\; \frac{1}{\pi^2} \int_{-\infty}^\infty r \tanh(\pi r)\, e^{-(r/K)^2}\, dr \;+\; \sum_{c \ge 1} \frac{S(k, k; q c)}{q c}\, H^+\!\left(\frac{4\pi k}{q c}\right),
\tag{4.2}
$$
where $H^+(x) := \frac{2 i}{\pi} \int_{-\infty}^\infty J_{2ir}(x)\, \frac{r\, e^{-(r/K)^2}}{\cosh(\pi r)}\, dr$. The diagonal term is $\ll K^2$. By Poisson's integral $J_\nu(x) = \frac{(x/2)^\nu}{\sqrt{\pi}\,\Gamma(\nu + 1/2)}\int_{-1}^1 (1 - t^2)^{\nu - 1/2} e^{ixt}\, dt$ ($\operatorname{Re}\nu > -\frac{1}{2}$, $x > 0$):
1. At $\nu = 2ir$ ($r \in \mathbb{R}$), $|J_{2ir}(x)/\cosh(\pi r)| \le \sqrt{\cosh(2\pi r)}/\cosh(\pi r) \le \sqrt{2}$, so $|H^+(x)| \le \frac{2\sqrt{2}}{\pi} K^2$ for all $x > 0$.
2. For $0 < x \le 1$, shifting the contour to $\operatorname{Im} r = -\frac{1}{2} + \delta$ ($\delta \in (0, \frac{1}{8})$) crosses no poles and gives $|H^+(x)| \ll_\delta K^{1 + 2\delta} x^{1 - 2\delta}$ via Stirling's formula.

Inserting Weil's bound $|S(k, k; qc)| \le \tau(qc)(qc)^{1/2}(k, c)^{1/2}$ (since $(k, q) = 1$) into `(4.2)` and splitting at $C_* := 4\pi k / q$:
- For $1 \le c \le C_*$: $|H^+| \ll K^2$ and $\tau(qc) \ll_\gamma (qk)^\gamma$ give $\ll_\varepsilon (qk)^\varepsilon K^2 \frac{k^{1/2}}{q}$.
- For $c > C_*$: partition into dyadic blocks $c \asymp U = 2^j \max(1, C_*)$ ($j \ge 0$), choosing $\delta, \gamma > 0$ with $2\delta + \gamma < \min(\frac{1}{4}, \frac{\varepsilon}{4})$. On each block, $\tau(qc) \ll_\gamma (q U)^\gamma$ and $\sum_{c \asymp U} (k, c)^{1/2} \le 2 U \tau(k)$, giving $\ll \tau(k) K^{1 + 2\delta} q^{\gamma + 2\delta - 3/2} k^{1 - 2\delta} U^{\gamma + 2\delta - 1/2}$. Summing geometrically over $U \ge \max(1, C_*)$ yields $\ll_\varepsilon (qk)^\varepsilon K^2 \frac{k^{1/2}}{q}$ in both cases $C_* \ge 1$ and $C_* < 1$. $\square$

### Lemma D (Hecke Fourth Moment on Primitive Maass Newforms of Level $q$)

*For all integers $q \ge 1$, real $L \ge \frac{1}{2}$, $K \ge 1$, and any complex sequence $(c_m)_{L \le m \le 2L}$ with $|c_m| \le 1$,*
$$
B(q, L; K) \;:=\; \sum_{\substack{g \in \mathcal{B}^*(\Gamma_0(q)) \\ |\kappa_g| \le K}} \frac{|\rho_{g\infty}(1)|^2}{\cosh(\pi \kappa_g)} \left|\sum_{L \le m \le 2L} c_m \overline{\lambda_g(m)}\right|^4 \;\ll_\varepsilon\; (q \cdot 2L)^\varepsilon \left(K^2 + \frac{L^2}{q}\right) L^2.
\tag{4.3}
$$

*Proof.* Factor $m = b u$ with $b \mid q^\infty$, $(u, q) = 1$. By Atkin–Lehner theory $|\lambda_g(b)| \le b^{-1/2}$, so Hölder's inequality with exponents $(\frac{4}{3}, 4)$ gives
$$
\left|\sum_{L \le m \le 2L} c_m \overline{\lambda_g(m)}\right|^4 \;\le\; \left(\sum_{b \mid q^\infty} b^{-1/3}\right)^3 \sum_{\substack{b \mid q^\infty \\ b \le 2 L}} b^{-1} \left|\sum_{\substack{L/b \le u \le 2L/b \\ (u, q) = 1}} c_{b u} \overline{\lambda_g(u)}\right|^4,
$$
where $\sum_{b \mid q^\infty} b^{-1/3} = \prod_{p \mid q}(1 - p^{-1/3})^{-1} \ll_{\varepsilon'} q^{\varepsilon'}$. For each fixed $b$, exact Hecke multiplicativity $\lambda_g(u_1)\lambda_g(u_2) = \sum_{d \mid (u_1, u_2)} \lambda_g(u_1 u_2 / d^2)$ yields
$$
\left(\sum_{\substack{L/b \le u \le 2L/b \\ (u, q) = 1}} c_{b u} \overline{\lambda_g(u)}\right)^2 \;=\; \sum_{\substack{1 \le n \le 4(L/b)^2 \\ (n, q) = 1}} \alpha_n^{(b)}\, \overline{\lambda_g(n)}, \qquad
\alpha_n^{(b)} \;:=\; \sum_{\substack{d \ge 1 \\ (d, q) = 1}} \sum_{\substack{L/b \le u_1, u_2 \le 2L/b \\ (u_1 u_2, q) = 1 \\ d \mid (u_1, u_2),\; u_1 u_2 = d^2 n}} c_{b u_1} c_{b u_2}.
$$
Writing $u_1 = d v_1, u_2 = d v_2$ with $v_1 v_2 = n$ gives $|\alpha_n^{(b)}| \le \tau(n)\frac{2L}{b\sqrt{n}}$, hence $\sum_{n \le 4(L/b)^2} |\alpha_n^{(b)}|^2 \ll_\varepsilon (2L)^{2\varepsilon}(L/b)^2$. Using $\rho_{g\infty}(1)\lambda_g(n) = \rho_{g\infty}(n)$, splitting $1 \le n \le 4(L/b)^2$ into $O(\log(4L))$ dyadic blocks (starting at $\frac{1}{2}$), extending to $\mathcal{B}(\Gamma_0(q))$ by positivity, applying Deshouillers–Iwaniec Theorem 2 (`Lichtman Theorem 8.2`, $\mu(\infty) = 1/q$), and summing over $b \mid q^\infty$ via $\sum b^{-3} < 2$ proves `(4.3)`. $\square$

---

## 5. Spectral Cauchy–Schwarz Bound and Proof of Theorems 1 and 2

### Proposition E (Key Spectral Bound on $\Sigma_1(z; K)$)

*Let $z, k \ge 1$ with $(k, z) = 1$, $M' \ge 1$, $K \ge 1$, and $|a_m| \le 1$ for $M' \le m \le 2M'$. With the orthonormal basis $\mathcal{B}(\Gamma_0(z)) = \{f_{g, d}\}$ of Lemma B2 ($\lambda_{f_{g, d}}(k) := \lambda_g(k)$),*
$$
\Sigma_1(z; K) \;:=\; \sum_{\substack{f \in \mathcal{B}(\Gamma_0(z)) \\ |\kappa_f| \le K}} \frac{1}{\cosh(\pi \kappa_f)}\, |\lambda_f(k)|^2 \left|\sum_{M' \le m \le 2M'} a_m \overline{\rho_{f\infty}(m)}\right|^2 \;\ll_\varepsilon\; (z k M')^\varepsilon\, k^{\theta/2} \left(1 + \frac{k^{1/2}}{z}\right)^{1/2} K \left(K^2 + \frac{(M')^2}{z}\right)^{1/2} M'.
\tag{5.1}
$$

*Proof.* By Lemma B2 (`(3.3)`), Cauchy–Schwarz over $e \mid d$ ($|\xi_g(d, e)| \ll_\varepsilon z^\varepsilon$, $\nu(q, z) \ge z/q$), and summing over $d \mid (z/q)$,
$$
\Sigma_1(z; K) \;\ll_\varepsilon\; z^\varepsilon \sum_{q \mid z} \frac{q}{z} \sum_{\substack{e \mid (z/q) \\ e \le 2 M'}} e \sum_{\substack{g \in \mathcal{B}^*(\Gamma_0(q)) \\ |\kappa_g| \le K}} \frac{|\rho_{g\infty}(1)|^2}{\cosh(\pi \kappa_g)}\, |\lambda_g(k)|^2 \left|\sum_{M'/e \le m' \le 2M'/e} a_{e m'} \overline{\lambda_g(m')}\right|^2.
$$
Since $e \le 2M' \implies L := M'/e \ge \frac{1}{2}$, Cauchy–Schwarz over $g \in \mathcal{B}^*(\Gamma_0(q))$ with Lemma C (after pulling out $|\lambda_g(k)|^2 \le \tau(k)^2 k^\theta$ by Kim–Sarnak) and Lemma D yields
$$
\frac{q e}{z} A(q; K)^{1/2} B(q, M'/e; K)^{1/2} \;\ll_\varepsilon\; (q k M')^\varepsilon \frac{k^{\theta/2} K M'}{z} (q + k^{1/2})^{1/2}\left(q K^2 + \frac{(M')^2}{e^2}\right)^{1/2}.
$$
Using $q \le z$, $e \ge 1$, dividing by $z = z^{1/2}\cdot z^{1/2}$, and summing over $\tau_3(z) \ll_\varepsilon z^\varepsilon$ pairs $(q, e)$ yields `(5.1)`. $\square$

### Proof of Theorem 1

By Section 2.1, Lemma A0 (with $\delta_0 = \eta/100$ and downstream $\eta' = 0.99\eta$), and Lichtman's Proposition 5.2 (`arXiv:2309.08522`), `(1.3)` holds whenever `(1.1)` and `(1.2a)` hold. Assume now that `(1.1)` and `(1.2b)` hold for a given $0 < |a| \le x^{1 + \eta/100}$ (without loss of generality $a > 0$). By Section 2.3 and Lemma A (choosing **$\varepsilon_1 := \eta / 2000 < \eta / 1000$**), it suffices to bound $B\sqrt{Z}\,|\mathcal{K}^{\pm}(M'; t_1, t_2)|$ for each $1 \le M' \ll (C/B) x^{\varepsilon_1}$ and $t_1, t_2 \in \mathbb{R}$.

By Lemma B1, $S(m\overline{z}, \pm a y; c) = S_{\infty, 0}(m, \pm a y; c\sqrt{z})$ for $(c, z) = 1$. Apply the Kuznetsov trace formula (Lichtman Theorem 8.1) to the $c$-sum in `(2.6)` on $\Gamma_0(z)$ at cusps $(\infty, 0)$, decomposing $\mathcal{K}^{\pm} = \mathcal{H} + \mathcal{E} + \mathcal{M}_{\mathrm{reg}} + \mathcal{M}_{\mathrm{exc}}$. Writing each $y \in [Y, 2Y]$ uniquely as $y = n'' y'$ with $n'' \mid a^\infty$ ($n'' \le 2Y$) and $(y', a) = 1$, and setting $k := a n''$ (so $(k, z) = (k, y') = 1$), apply Lemma B2 to factor $\rho_{f, 0}(\pm a y) = \lambda_f(k)\,\rho_{f, 0}(\pm y')$ (and `(3.4)–(3.5)` for $\mathcal{H}$ and $\mathcal{E}$, noting that $r = 0$ has measure $0$ in the Eisenstein integral). Covering $\operatorname{supp}(f_{t_1, t_2}) \subset [\frac{1}{40 X}, \frac{40}{X}]$ by finitely many multiplicative blocks $[U_i, 8 U_i]$, setting $T := (1 + |t_1 - t_2|)^2$ and $K_0 := \max(80/X, 1)$, Lichtman Lemma 8.3 (combined for the opposite-sign exceptional transform with the uniform small-argument Bessel bound $K_{2s}(u) \ll (1 + |\log u|) u^{-2s}$ on $0 \le s \le \frac{\theta}{2}$) yields:
- $|\widehat{f}_{t_1, t_2}(r)|, |\check{f}_{t_1, t_2}(r)|, |\widetilde{f}_{t_1, t_2}(r)| \ll T \frac{1 + |\log X|}{1 + 1/X}$ for $r \in \mathbb{R}$, and $\ll T (K^{-5/2} + \frac{1}{X K^3})$ for $|r| \sim K \ge K_0$;
- $|\widehat{f}_{t_1, t_2}(ir)|, |\check{f}_{t_1, t_2}(ir)| \ll T (1 + |\log X|) \frac{1 + X^{2r}}{1 + 1/X}$ for $r \in (0, \frac{\theta}{2}]$.

Recall from `(2.4)` and `(2.7)` that $Y / (n'' Z) \ll 1$, $(M')^2 / Z \ll x^{2\varepsilon_1}$, and $K_0 \asymp 1 + 1/X \ll x^{\eta/200 + \varepsilon_1}$.

1. **Holomorphic and Eisenstein spectra $\mathcal{H} + \mathcal{E}$:** By Lemma B2(2)–(3), $|\lambda(k)| \le \tau(k) \ll_{\varepsilon_1} k^{\varepsilon_1}$. Pulling out $\tau(k)$, applying Deshouillers–Iwaniec Theorem 2 (`(8.6)` and `(8.8)`), and applying weighted Cauchy–Schwarz over $n'' \mid a^\infty$ with weights $(n'')^{\mp 1/20}$ yields $(B\sqrt{Z}\,|\mathcal{H} + \mathcal{E}|)^2 \ll T^2 x^{\eta/100 + 6\varepsilon_1} C B Z^2 (H S)^2 F$, strictly dominated by `(5.2)` below.

2. **Regular Maass spectrum $\mathcal{M}_{\mathrm{reg}}$:** Partition $\kappa_f \in \mathbb{R}$ into $|\kappa_f| \le K_0$ and dyadic ranges $|\kappa_f| \sim K = 2^j K_0$ ($j \ge 0$). Apply Cauchy–Schwarz over $(z, f)$ keeping $\lambda_f(k)$ on the $m$-side, bounding the $m$-side by Proposition E (`(5.1)`) and the $y'$-side by Deshouillers–Iwaniec Theorem 2 (`(8.7)` with $\mu(0) = 1/z$, splitting $y' = 1$ from $y' \ge 2$ if needed so every block satisfies $N \ge \frac{1}{2}$):
   - For $|\kappa_f| \le K_0$: using $|\widehat{f}|, |\check{f}| \ll T \frac{1 + |\log X|}{K_0}$, $(M')^2/Z \ll x^{2\varepsilon_1}$, and $Y/(n'' Z) \ll 1$, each $n''$-term is
     $$
     \ll_{\varepsilon_1} T x^{2\varepsilon_1} \cdot \frac{B\sqrt{Z}}{K_0} \cdot \Bigl(Z\, k^{\theta/2}\!\left(1 + \frac{k^{1/2}}{Z}\right)^{1/2} K_0^2 x^{\varepsilon_1} M'\Bigr)^{1/2} \cdot K_0 \|\widetilde{\mathbf{b}}(n'')\|_2
     \;=\; T x^{\frac{5}{2}\varepsilon_1} B Z\, k^{\theta/4}\!\left(1 + \frac{k^{1/2}}{Z}\right)^{1/4} K_0 \sqrt{M'}\, \|\widetilde{\mathbf{b}}(n'')\|_2.
     $$
     Since $K_0^2 M' \asymp (1 + 1/X^2) M' = M' + \frac{16\pi^2 a (M')^2 Y}{C^2 Z}$, using $M' \ll (C/B) x^{\varepsilon_1}$ and $a Y \ll x^{\eta/100 + o(1)} C B Z$ gives
     $$
     B^2 Z^2 K_0^2 M' \;\ll\; x^{2\varepsilon_1} (C B Z^2 + a Y Z) \;\ll\; x^{\eta/100 + 3\varepsilon_1} C B Z^2.
     $$
   - For $|\kappa_f| \sim K = 2^j K_0$ ($j \ge 0$): the $m$-side and $y'$-side together grow as $K^2$, while $|\widehat{f}|, |\check{f}| \ll T(K^{-5/2} + \frac{1}{X K^3})$, summing geometrically over $j \ge 0$ to $O(K_0^{-1/2} + \frac{1}{X K_0}) = O(1) \le K_0$, strictly dominated by $|\kappa_f| \le K_0$.

   Applying weighted Cauchy–Schwarz over $n'' \mid a^\infty$ with weights $(n'')^{\mp 1/20}$ and `(2.3)` (since $\frac{\theta}{2} + \frac{1}{4} - \frac{9}{10} = -\frac{173}{320} < -\frac{1}{2}$) yields
   $$
   \bigl(B\sqrt{Z}\,|\mathcal{M}_{\mathrm{reg}}|\bigr)^2 \;\ll_{\varepsilon_1}\; T^2 x^{\eta/100 + 10\varepsilon_1}\, C B Z^2\, a^{\theta/2}\!\left(1 + \frac{a^{1/2}}{Z}\right)^{1/2} (H S)^2 F.
   \tag{5.2}
   $$

3. **Exceptional Maass spectrum $\mathcal{M}_{\mathrm{exc}}$:** Here $s := i\kappa_f \in (0, \frac{\theta}{2}]$ and $\cosh(\pi\kappa_f) \in [\cos(\pi/4), 1]$. For $X_0 := 1 + \frac{Z n''}{Y} \ge 1$, $1 + X^{2s} \le 2(1 + X/\sqrt{X_0})^{2s}(1 + X_0)^s$ holds for all $s \ge 0$. Split the $y'$-sum for each $n''$ into the singleton $y' = 1$ and the remaining terms $y' \ge 2$ (empty if $2Y/n'' < 2$; otherwise covered by at most two masked strict dyadic intervals $N_j < y' \le 2 N_j$ with $N_j \ge 1$ and $N_j \asymp Y/n''$!). Apply Cauchy–Schwarz over $(z, f)$ keeping $\lambda_f(k)$ on the $m$-side:
   - **On the $y'$-side:**
     - For $y' \ge 2$ ($N_j \ge 1$): Lichtman Theorem 9.1 (`lines 1406–1446`, admissible since $N_j \ge 1$ and $N_j(1 + X_0)/z \ll 1$) bounds the squared $y'$-sum by $\ll_{\varepsilon_1} Y^{\varepsilon_1} \|\widetilde{\mathbf{b}}(n'')\|_2^2$.
     - For the singleton $y' = 1$ (which occurs only when $Y \le n'' \le 2Y$, so $X_0 = 1 + Z n''/Y \asymp Z \asymp z$): apply Pascadi's exceptional large sieve at $N = \frac{1}{2}$ (Pascadi 2026, Corollary 3.10, `doi:10.1017/fmp.2026.10025`, with $X = z$, $a_1 = b'_{z, n''}$, and a fixed nonnegative normalized smooth bump $\Phi \in C_c^\infty((2, 4))$ — or equivalently Lichtman `(9.2)–(9.5)` with the normalized test function $\varphi(u) = \Phi(z u / (4\pi))$, for which every geometric term on $\Gamma_0(z)$ at cusp pair $(0, 0)$ satisfies $z \mid c \implies \Phi(z/c) = 0$, while Deshouillers–Iwaniec Theorem 2 holds at $N = \frac{1}{2}$!). Since $1 + X_0 \asymp z$, this gives
       $$
       \sum_{\lambda_f < 1/4}^{(z)} (1 + X_0)^{2 i \kappa_f} \bigl|b'_{z, n''} \rho_{f, 0}(\pm 1)\bigr|^2 \;\ll\; \sum_{\lambda_f < 1/4}^{(z)} z^{2 i \kappa_f} \bigl|b'_{z, n''} \rho_{f, 0}(\pm 1)\bigr|^2 \;\ll\; |b'_{z, n''}|^2,
       $$
       summing over $z \sim Z$ to $\ll \|\widetilde{\mathbf{b}}(n'')\|_2^2$!
   - **On the $m$-side:** Pulling out $(1 + X/\sqrt{X_0})^{4s} \ll (1 + X^2/X_0)^\theta$ and applying Proposition E at $K = 1$ yields $\ll_{\varepsilon_1} x^{3\varepsilon_1} (1 + X^2/X_0)^\theta Z k^{\theta/2}(1 + k^{1/2}/Z)^{1/2} M'$. Since $\frac{X^2}{X_0} = \frac{C^2 Z}{16\pi^2 a M' (Y + Z n'')} \le \frac{C^2}{a n'' M'}$, the function $M'(1 + \frac{C^2}{a n'' M'})^\theta = (M')^{1-\theta}(M' + \frac{C^2}{a n''})^\theta$ is strictly increasing in $M'$, maximized over $1 \le M' \ll (C/B) x^{\varepsilon_1}$ at $M' \asymp (C/B) x^{\varepsilon_1}$:
     $$
     \left(1 + \frac{C^2}{a n'' M'}\right)^\theta M' \;\ll\; x^{\varepsilon_1} \frac{C}{B}\left(1 + \left(\frac{N^2 R^2 S}{a n''}\right)^\theta\right).
     $$
   Multiplying by $B^2 Z / (1 + 1/X)^2 \le B^2 Z$, applying weighted Cauchy–Schwarz over $n'' \mid a^\infty$ with weights $(n'')^{\mp 1/20}$, and inserting `(2.3)` yields
   $$
   \bigl(B\sqrt{Z}\,|\mathcal{M}_{\mathrm{exc}}|\bigr)^2 \;\ll_{\varepsilon_1}\; T^2 x^{10\varepsilon_1}\, C B Z^2 \left(1 + \left(\frac{N^2 R^2 S}{a}\right)^\theta\right) a^{\theta/2}\!\left(1 + \frac{a^{1/2}}{Z}\right)^{1/2} (H S)^2 F.
   \tag{5.3}
   $$

Combining `(5.2)`, `(5.3)`, $\mathcal{H} + \mathcal{E}$, and the $m = 0$ term, and comparing against Lichtman's squared target `(5.14)–(5.16)` with parameter $\eta' = 0.99\eta$ (which requires the bracket multiplying $Z(HS)^2 F$ to be $< \frac{N x^{2 - 14\eta'}}{Q S^2}$): since $\frac{\eta}{100} + 10\varepsilon_1 = 0.015\eta < \frac{\eta}{50}$ and `(1.2b)` carries margin $15\eta$ while $14\eta' = 13.86\eta$ (leaving $> 1.1\eta$ cushion!), renaming $(Q, R, S) = (\widetilde{Q}, Q_3', Q_2') \le (2 Q_1, Q_3, Q_2)$ yields $\mathcal{W}_{k\neq 0} \ll N^2 R^2 S^3 x^{-6\eta'}$, completing the proof of Theorem 1. $\square$

### Proof of Theorem 2

Fix $0 < \varepsilon < \frac{1}{100}$ (and $\varepsilon < \frac{13}{1920}$ for `(1.4)`), base parameter $\eta := \frac{\varepsilon}{100}$, shifted scale parameter $\eta_T := 1.1\eta = 0.011\varepsilon$, and slack $d := \frac{\varepsilon}{50} = 0.02\varepsilon > \eta_T$.

First perform the dyadic change-of-scale reduction for $\pi(x; q, a)$:
- Because $(\lambda_q)$ is triply well-factorable of level $x^\vartheta$, taking the factorization $(1, 1, x^\vartheta)$ shows $|\lambda_q| \le 1$. Set $T_0 := x / (\log x)^{A + 3}$; the primes $p \le T_0$ contribute trivially $O(T_0 \log x + x^\vartheta) = O(x / (\log x)^{A + 2})$ to `(1.4)` uniformly in $a$.
- Partition $(T_0, x]$ into $O(\log\log x)$ dyadic intervals $[T, 2T]$ (with the final block truncated to $[T, x]$), and write $\vartheta_T := \log_T(x^\vartheta) = \vartheta + o(1)$ and $\beta_T := \log_T |a| = \log_x |a| + o(1)$ uniformly over $T \in [T_0, x]$. For sufficiently large $x$, every residue satisfying $0 < |a| \le x^{1 + \varepsilon/10000} = x^{1 + \eta/100}$ satisfies
  $$
  |a| \;\le\; x^{1 + \eta/100} \;\le\; T^{1 + 1.1\eta/100} \;=\; T^{1 + \eta_T/100}
  $$
  uniformly over all $T \in [T_0, x]$, **matching Theorem 1's residue hypothesis at scale $T$ with parameter $\eta_T$**, while keeping the exact factorization level $x^\vartheta = T^{\vartheta_T}$ of $(\lambda_q)$!

On each fixed dyadic scale $T \in [T_0, x]$, apply Lichtman's Heath–Brown ($k = 3$) reduction (`arXiv:2309.08522`, Section 3, lines 331–346, and lines 826–835 for divisor truncation, logarithmic normalization, and interval removal via Lemma 4.2, with Type II cutoff $[T^d, T^{1/3 + d}]$):
- The Type I terms (one long variable $N \gg T^{1 - 5d}$) are handled by Lemma 3.4 since $x^\vartheta T^{\eta_T} = T^{\vartheta_T + \eta_T} \ll T^{5/8 + 0.02\varepsilon} \ll T^{1 - 5d}$.
- The Type $I_2$ terms (two long variables $N_1, N_2 > T^{1/3+d}$, remaining product $M \ll T^{4d}$) are handled by Proposition 3.2 since $(1 - 4d)(\frac{2}{3} - 3\eta_T) > \frac{2}{3} - 4d - 3\eta_T = \frac{2}{3} - 0.113\varepsilon > \frac{66}{107} + o(1) \ge \vartheta_T$.
- It remains to bound Type II convolutions $N M \asymp T$ with $T^d \le N \le T^{1/3 + d}$ and triply well-factorable weights of level $x^\vartheta = T^{\vartheta_T}$ (where $\frac{233}{384} - \frac{1}{100} \le \vartheta \le \frac{66}{107} < \frac{5}{8}$).

Factor $(\lambda_q)$ at exact capacities $Q_1^{\max} := N T^{-d}$, $Q_2^{\max} := T^{u_T}$ with $u_T := 2\vartheta_T - 1 + 2d + 9\eta_T$, and $Q_3^{\max} := T^{\vartheta_T} / (Q_1^{\max} Q_2^{\max})$ (so $Q_1^{\max} Q_2^{\max} Q_3^{\max} = x^\vartheta$ identically!). All three exponents are nonnegative for large $x$ (no fallback clipping ever occurs):
- $\log_T Q_1^{\max} = \log_T N - d \ge 0$, so $Q_1^{\max} \ge 1$;
- $\log_T Q_2^{\max} = u_T = 2\vartheta_T - 1 + 2d + 9\eta_T > 2(\frac{233}{384} - \frac{1}{100}) - 1 > 0.19 > 0$, so $Q_2^{\max} > 1$;
- $\log_T Q_3^{\max} = 1 - \vartheta_T - \log_T N - d - 9\eta_T \ge \frac{2}{3} - \vartheta_T - 2d - 9\eta_T > \frac{2}{3} - \frac{5}{8} - 0.14\varepsilon - o(1) > 0.03 > 0$, so $Q_3^{\max} > 1$.

Now partition each factor $1 \le q_i \le Q_i^{\max}$ into $O(\log T)$ disjoint masked subsets inside closed dyadic blocks $q_i \in [Q_i, 2 Q_i]$ with $1 \le Q_i \le Q_i^{\max}$ (covering $q_i = 1$ in $[1, 2]$!). Because every monomial in `(1.1)`–`(1.2b)` is nondecreasing in each of $Q_1, Q_2, Q_3$ (including $(N Q_3 / Q_2)^{2\theta} N Q_1 Q_2^5 Q_3^2 = N^{1+2\theta} Q_1 Q_2^{5-2\theta} Q_3^{2+2\theta}$ since $5 - 2\theta = \frac{73}{16} > 0$), it suffices to verify `(1.1)` and either `(1.2a)` or `(1.2b)` at scale $T$, parameter $\eta_T$, and $Q_i = Q_i^{\max}$:
- `(1.1)`: $Q_1^{\max} = N T^{-d} < N T^{-\eta_T}$ and $N^2 Q_2^{\max} (Q_3^{\max})^2 = T^{2\vartheta_T - u_T + 2d} = T^{1 - 9\eta_T} < T^{1 - 8\eta_T}$.
- With $b := \frac{1}{2}\theta + \frac{1}{4} = \frac{23}{64}$, $N Q_1^{\max} (Q_2^{\max})^5 (Q_3^{\max})^2 = T^{2\vartheta_T + d + 3u_T}$, and $N^2 Q_2^{\max} (Q_3^{\max})^2 = T^{1 - 9\eta_T}$, the exact exponents (base $T$) of the six monomials in `(1.2a)` and `(1.2b)` (plus the required $15\eta_T$ on the right, using $d = 0.02\varepsilon$ and $\eta_T = 0.011\varepsilon$) are:
  1. `(Old 1)` $8\vartheta_T - 3 + \beta_T\theta + 7d + 27\eta_T$ (margin cost $+15\eta_T$: $7d + 42\eta_T = 0.602\varepsilon$);
  2. `(Old 2)` $(8 - 6\theta)\vartheta_T - 3 + 4\theta + (7 - 6\theta)d + (27 - 36\theta)\eta_T$ (margin cost $+15\eta_T$: $0.489125\varepsilon$);
  3. `(New 1)` $8\vartheta_T - 3 + \frac{1}{2}\beta_T\theta + 7d + 27\eta_T$ (margin cost $+15\eta_T$: $0.602\varepsilon$);
  4. `(New 2)` $6\vartheta_T - 2 + b\beta_T + 5d + 18\eta_T$ (margin cost $+15\eta_T$: $0.463\varepsilon$);
  5. `(New 3)` $8\vartheta_T - 3 + \theta - \frac{1}{2}\beta_T\theta + 7d + (27 - 9\theta)\eta_T$ (margin cost $+15\eta_T$: $0.58034375\varepsilon$);
  6. `(New 4)` $6\vartheta_T - 2 + \theta + (\frac{1}{4} - \frac{1}{2}\theta)\beta_T + 5d + (18 - 9\theta)\eta_T$ (margin cost $+15\eta_T$: $0.44134375\varepsilon$).

In every row the total margin cost is $\le 0.602\varepsilon$, while shifting $\vartheta$ down by $\varepsilon$ saves at least $6\varepsilon$ (leaving $> 5.3\varepsilon$ cushion to absorb the $o(1)$ scale shifts $\vartheta_T - \vartheta$ and $\beta_T - \log_x |a|$ as well as the $\le (23/64)\varepsilon/10000$ shell perturbation!). Hence for every residue in the shell $x^{\max(0, \beta_0 - \varepsilon/10000)} \le |a| \le x^{\beta_0 + \varepsilon/10000}$, Theorem 1 applies on every dyadic block $T \in [T_0, x]$ at $\vartheta = V(\beta_0) - \varepsilon$, proving Part 1. Taking the infimum over $\beta_0 \in [0, \alpha]$ gives Part 2 (`(1.5)`), and setting $\alpha = 1$ with $0 < \varepsilon < \frac{13}{1920}$ gives `(1.4)`. $\square$

---

## 6. Sieve-Ready Admissible Exponent Curves and Self-Contained Lemma 3

For sieve applications with doubly well-factorable Iwaniec linear sieve weights, fix $\theta = \frac{7}{32}$ and $\vartheta \in [\frac{1}{2}, \frac{233}{384}]$, and set $v(\vartheta) := 2\vartheta - 1$:
- **Goldbach ($\alpha = 1$, $|a| = x$):**
  $$
  u_{\mathrm{Gold}}(\vartheta) \;:=\; \min\!\left(\frac{105 - 128\vartheta}{128},\; \frac{121 - 128\vartheta}{192}\right), \qquad
  \vartheta_{\mathrm{Gold}}(s) \;:=\; \min\!\left(\frac{1 + s}{2},\; \frac{105 - 128 s}{128},\; \frac{121 - 192 s}{128}\right).
  \tag{6.1}
  $$
  Balance point $\mu_1 = \frac{41}{192} \approx 0.213542$, peak $\vartheta_{\mathrm{Gold}}(\mu_1) = \frac{233}{384}$, and Branch B peeling width $u_{\mathrm{Gold}}(\vartheta) - v(\vartheta) \ge w \iff \vartheta \le \min\!\bigl(\frac{233 - 128 w}{384},\; \frac{313 - 192 w}{512}\bigr)$.
- **Uniform-in-all-$0 < |a| \le 2x$ ($\beta \in [0, 1]$):**
  $$
  u_{\mathrm{unif}}(\vartheta) \;:=\; \min\!\left(\frac{96 - 110\vartheta}{137},\; \frac{121 - 128\vartheta}{192}\right), \qquad
  \vartheta_{\mathrm{unif}}(s) \;:=\; \min\!\left(\frac{1 + s}{2},\; \frac{96 - 137 s}{110},\; \frac{121 - 192 s}{128}\right).
  \tag{6.2}
  $$
  *Verification of `(6.2)` over all $\beta \in [0, 1]$:* Let $v_{\mathrm{old}}(s, \beta) := \min(\frac{1+s}{2}, 1 - \frac{3}{2}s - \frac{1}{2}\beta\theta, \frac{2 - (3-4\theta)s}{2+2\theta})$ and $v_{\mathrm{new}}(s, \beta) := \min(\frac{1+s}{2}, 1 - \frac{3}{2}s - \frac{1}{4}\beta\theta, 1 - s - \frac{1}{2}b\beta, \frac{2 + \frac{1}{2}\beta\theta - (3-\theta)s}{2+2\theta}, \frac{2 + (\frac{1}{2}\theta - \frac{1}{4})\beta - (2-\theta)s}{2+2\theta})$.
  - On $0 \le s \le \frac{41}{192}$: feasibility at $s = \frac{41}{192}$ ($\max(v_{\mathrm{old}}, v_{\mathrm{new}}) \ge \frac{233}{384}$ for all $\beta \in [0, 1]$) propagates left along $\frac{1 + s}{2}$ (every other affine constraint is non-increasing in $s$).
  - On $\frac{41}{192} \le s \le \frac{73}{256}$: the crossover $\beta^*(s) := \frac{4 - 8s}{3 + 2\theta}$ lies in $[\frac{1}{2}, \frac{2}{3}] \subset [0, 1]$ (with $\beta^*(\frac{41}{192}) = \frac{2}{3}$ and $\beta^*(\frac{73}{256}) = \frac{1}{2}$). For $\beta \le \beta^*(s)$, every constraint of $v_{\mathrm{old}}(s, \beta)$ is $\ge \frac{96 - 137 s}{110}$; for $\beta \ge \beta^*(s)$, every constraint of $v_{\mathrm{new}}(s, \beta)$ is $\ge \frac{96 - 137 s}{110}$.
  - On $s \ge \frac{73}{256}$: at $s = \frac{73}{256}$, $\frac{96 - 137 s}{110} = \frac{121 - 192 s}{128} = \frac{265}{512}$, and every affine constraint in either branch has slope in $s$ at least $-\frac{3}{2}$; hence the lower bound $\frac{265}{512}$ at $s = \frac{73}{256}$ propagates right along the slope-$-\frac{3}{2}$ line $\frac{121 - 192 s}{128}$ (attained at $\beta = 1$).
  Balance point $\mu_1 = \frac{41}{192}$, peak $\vartheta_{\mathrm{unif}}(\mu_1) = \frac{233}{384}$, and Branch B peeling width $u_{\mathrm{unif}}(\vartheta) - v(\vartheta) \ge w \iff \vartheta \le \min\!\bigl(\frac{233 - 137 w}{384},\; \frac{313 - 192 w}{512}\bigr)$.

### Lemma 3 (Self-Contained 4-Prime Factorization Criterion with $D_3 = 1$ Closure for Theorem 1)

*Let $\theta = \frac{7}{32}$, $\delta_{\mathrm{comp}} = 10^{-5}$, $0 < \delta_* < \delta_{\mathrm{comp}}/10$, and set Theorem 1's internal parameter $\eta := \delta_* / 50$ (so $8\eta = 0.16\,\delta_*$, $15\eta = 0.30\,\delta_*$, and $|a| \le 2x < x^{1 + \eta/100}$ for large $x$). Fix either the Goldbach curve $(u, \vartheta_1) = (u_{\mathrm{Gold}}, \vartheta_{\mathrm{Gold}})$ (`(6.1)`, assuming $|a| = x$) or the uniform curve $(u, \vartheta_1) = (u_{\mathrm{unif}}, \vartheta_{\mathrm{unif}})$ (`(6.2)`, for any $0 < |a| \le 2x$). Let $\vartheta \in [\frac{1}{2}, \frac{233}{384}]$, $N \in [x^{2\delta_*}, x^{1/3 + \delta_*}]$, $1 \le D \le x^{\vartheta - 2\delta_{\mathrm{comp}}}$, and let $\vec{T} = (T_1, \dots, T_r) \in \mathbf{D}_r^{\mathrm{well}}(D)$ ($T_1 \ge \dots \ge T_r \ge 1$, $T_i = x^{\alpha_i}$, $\sum_{i < j}\alpha_i + 2\alpha_j \le \vartheta - 2\delta_{\mathrm{comp}}$ for $1 \le j \le r$). Suppose one of the following holds:*
- **(0)** *$\vartheta = \frac{1}{2}$ (any $r \ge 0$);*
- **(1)** *$r \ge 1$ and $\vartheta \le \vartheta_1(\alpha_1)$ ($k = 1, S = \{1\}$);*
- **(A)** *for $k \in \{3, 4\}$ ($r \ge k$) and a non-empty subset $S \subset \{1, \dots, k\}$: $\vartheta \le \vartheta_1(\sum_{i \in S}\alpha_i)$ and, writing $\{1, \dots, k\}\setminus S = \{o_1 < \dots < o_m\}$, $\sum_{i \in S}\alpha_i + \sum_{\ell < j}\alpha_{o_\ell} + 2\alpha_{o_j} \le \vartheta - 2\delta_{\mathrm{comp}}$ for all $1 \le j \le m$;*
- **(B)** *for $k \in \{3, 4\}$ ($r \ge k$) and $S \subset \{1, \dots, k-1\}$: $\alpha_k \le u(\vartheta) - v(\vartheta)$, $\sum_{i \in S}\alpha_i \le 2\vartheta - 1 - 4\delta_{\mathrm{comp}}$ (for $S = \varnothing$, $\vartheta \ge \frac{1}{2} + 2\delta_{\mathrm{comp}}$), and $\sum_{\ell < j}\alpha_{o_\ell} + 2\alpha_{o_j} \le 1 - \vartheta - 2\delta_{\mathrm{comp}}$ for $\{o_1 < \dots < o_m\} = \{1, \dots, k-1\}\setminus S$.*

*Then there exists a partition $\{1, \dots, r\} = I_1 \sqcup I_2 \sqcup I_3$ (depending only on $\vec{T}$ and $N$) such that $Q_j := \prod_{i \in I_j} T_i \ge 1$ ($j = 1, 2, 3$, with empty product equal to $1$, which is covered by the closed dyadic block $[1, 2]$ of Theorem 1) satisfy `(1.1)` and at least one of `(1.2a)` or `(1.2b)` with parameter $\eta = \delta_*/50$ for sufficiently large $x$ (specifically, $Q_1 \le N x^{-\delta_*}$, $N^2 Q_2 Q_3^2 \le x^{1 - 2\delta_*}$, and the relevant `(1.2a)`/`(1.2b)` monomials are $\le 2^{\theta/2 + 1/4} x^{2 - 3\delta_*} < x^{2 - 15\eta}$).*

*Proof.* First verify the **General Criterion**: suppose $I_1 \sqcup I_2 \sqcup I_3 = \{1, \dots, r\}$ satisfies $Q_1 \le D_1 := N x^{-\delta_*}$, $Q_2 \in [x^{v(\vartheta)}, x^{u(\vartheta)}]$, and $Q_3 \le D_3 := \max(1, x^{\vartheta - \delta_*}/(N Q_2))$.
- **Subcase A ($D_3 = x^{\vartheta - \delta_*}/(N Q_2) \ge 1$):** Here $Q_1 \le N x^{-\delta_*} < N x^{-\eta}$, $N^2 Q_2 Q_3^2 \le x^{2\vartheta - 2\delta_*}/Q_2 \le x^{1 - 2\delta_*} < x^{1 - 8\eta}$, and $N Q_1 Q_3^2 \le (N Q_3)^2 x^{-\delta_*} \le x^{2\vartheta - 3\delta_*}/Q_2^2$. Writing $|a| = c_a x^\beta$ ($\beta \in [0, 1]$, $c_a \in [1, 2]$), the six monomials of `(1.2a)` and `(1.2b)` have positive $Q_2$-exponents $3, 3 - 4\theta, 3, 2, 3 - \theta, 2 - \theta > 0$, so by definition of $u(\vartheta)$ (`(6.1)` or `(6.2)`), at least one of `(1.2a)` or `(1.2b)` holds at $Q_2 \le x^{u(\vartheta)}$ bounded by $2^{\theta/2 + 1/4} x^{2 - 3\delta_*} < x^{2 - 15\eta}$ for large $x$.
- **Subcase B ($D_3 = 1$, i.e. $N Q_2 > x^{\vartheta - \delta_*}$):** Discard the initial partition and run $2$-factor greedy on $\vec{T} \in \mathbf{D}_r^{\mathrm{well}}(D)$ with $\widetilde{D}_1 := N x^{-\delta_*} \ge 1$, $\widetilde{D}_2 := x^{\vartheta - \delta_*}/N \ge 1$, and $\widetilde{I}_3 := \varnothing$ ($\widetilde{Q}_3 = 1$). Since $\widetilde{D}_1 \widetilde{D}_2 = x^{\vartheta - 2\delta_*} > D$, greedy packing yields $\widetilde{Q}_1 \le \widetilde{D}_1 < N x^{-\eta}$ and $\widetilde{Q}_2 \le \widetilde{D}_2 < Q_2 \le x^{u(\vartheta)}$. Then $N^2 \widetilde{Q}_2 \le N x^{\vartheta - \delta_*} \le x^{1/3 + 233/384} = x^{361/384} < x^{0.941} \ll x^{1 - 2\delta_*}$, and writing $N \widetilde{Q}_2 \le x^{\vartheta - \delta_*}$ gives the exact same six upper bounds as Subcase A!

Now verify each case of Lemma 3:
- **Case (0) ($\vartheta = \frac{1}{2}$):** $2$-factor greedy with $D_1 := N x^{-\delta_*}$, $D_3 := x^{1/2 - \delta_*}/N$ ($D_1 D_3 = x^{1/2 - 2\delta_*} > D$), $I_2 := \varnothing$ ($Q_2 = 1$) gives $N^2 Q_3^2 \le x^{1 - 2\delta_*}$ and `(1.2a)` directly ($|a|^\theta N Q_1 Q_3^2 \le 2^\theta x^{39/32 - 3\delta_*}$ and $(N Q_3)^{2\theta} N Q_1 Q_3^2 \le x^{39/32}$).
- **Cases (1) and (A) ($k \in \{1, 3, 4\}$, $S = \{1\}$ for $k = 1$):** Set $I_2 := S$ (so $Q_2 = \prod_{i \in S} T_i \in [x^{v(\vartheta)}, x^{u(\vartheta)}]$), $D_1 := N x^{-\delta_*}$, $D_3 := \max(1, x^{\vartheta - \delta_*}/(N Q_2))$. Greedily pack $\{o_1, \dots, o_m\} = \{1, \dots, k\}\setminus S$ into $I_1, I_3$ via $T_{o_j}^2 \le x^{\vartheta - 2\delta_{\mathrm{comp}}}/(Q_2\prod_{\ell < j} T_{o_\ell}) < (D_1/Q_1)(D_3/Q_3)$, then pack $j = k+1, \dots, r$ via $T_j^2 \le D/(T_1 \cdots T_{j-1}) < (D_1/Q_1)(D_3/Q_3)$. The General Criterion completes the proof.
- **Case (B) (peeling at index $k \in \{3, 4\}$):** Set $D_1 := N x^{-\delta_*}$, $D_2 := x^{v(\vartheta)}$, $D_3 := x^{1 - \vartheta - \delta_*}/N$ (all $\ge 1$, $D_1 D_3 = x^{1 - \vartheta - 2\delta_*}$, $D_1 D_2 D_3 = x^{\vartheta - 2\delta_*} > D$). Set $I_2 := S$ ($Q_2 \le D_2$) and greedily pack $\{o_1, \dots, o_m\} = \{1, \dots, k-1\}\setminus S$ into $I_1, I_3$ via $\sum_{\ell < j}\alpha_{o_\ell} + 2\alpha_{o_j} \le 1 - \vartheta - 2\delta_{\mathrm{comp}}$. Next greedily append $j = k, \dots, r$ to $I_1, I_2$, or $I_3$ keeping $Q_i \le D_i$:
  - *No-stick:* All $j = k, \dots, r$ fit, giving $Q_1 \le N x^{-\delta_*}$, $Q_2 \le x^{2\vartheta - 1}$, $N Q_3 \le x^{1 - \vartheta - \delta_*}$. Then $N^2 Q_2 Q_3^2 \le x^{1 - 2\delta_*} < x^{1 - 8\eta}$, and all six monomials in `(1.2a)` and `(1.2b)` have positive $Q_2$-exponents $5, 5 - 2\theta, 5, 4, 5 + \theta, 4 + \theta > 0$, simultaneously maximized at $Q_2 = x^{2\vartheta - 1}$, where at least one of `(1.2a)` or `(1.2b)` is $\le 2^{\theta/2 + 1/4} x^{2 - 3\delta_*} < x^{2 - 15\eta}$ for all $\vartheta \le \frac{233}{384}$ and all $\beta \in [0, 1]$.
  - *Stick at first index $j \in \{k, \dots, r\}$:* Then $Q_i T_j > D_i$ ($i = 1, 2, 3$). Since $T_j \le T_k \le x^{u(\vartheta) - v(\vartheta)}$, $Q_2' := Q_2 T_j \in (D_2, D_2 T_k] \subset [x^{v(\vartheta)}, x^{u(\vartheta)}]$. Moreover, $D_1 Q_2' Q_3 < (Q_1 T_j) Q_2 Q_3 T_j = T_1 \cdots T_{j-1} T_j^2 \le D < D_1 D_2 D_3$, so $1 \le Q_3 < D_3' := D_2 D_3 / Q_2' = x^{\vartheta - \delta_*}/(N Q_2')$. Every remaining index $j' > j$ satisfies $T_{j'}^2 \le D/(T_1 \cdots T_{j'-1}) < (D_1/Q_1)(D_3'/Q_3)/\prod_{j < i < j'} T_i$, packing greedily into $I_1, I_3$. The General Criterion (Subcase A, since $D_3' > 1$) completes the proof. $\square$
