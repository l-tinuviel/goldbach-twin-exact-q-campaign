# Goldbach–Twin–Chen–Romanov–Linnik–Siegel Exact-$\mathbb{Q}$ Research Campaign

[![Verify 50 Frozen Exact-Q Packages](https://github.com/l-tinuviel/goldbach-twin-exact-q-campaign/actions/workflows/verify.yml/badge.svg)](https://github.com/l-tinuviel/goldbach-twin-exact-q-campaign/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A self-contained, 100% pure exact-$\mathbb{Q}$ analytic number theory research archive comprising **50 permanently frozen theorem packages** (`#1–#50`) organized into **four pillars**, backed by:
- **50 frozen proof manuscripts** (`2.35 MB` of Markdown proofs);
- **42 standalone zero-dependency exact-$\mathbb{Q}$ Python 3 certifiers** + **1 master read-only integrity harness** (`43/43` scripts verified by live AST audit: **`0` float literals, `0` `float` references, `0` `assert` statements, `0` true-division `/` operators, 100% Python stdlib-only**, immune to `python3 -B -W error -O`);
- **42/42 byte-exact SHA-256 digests** preserved via `.gitattributes` (`pillars/** -text`);
- **50/50 adversarial audit logs** (transparently documented below).

See **[COMPENDIUM.md](COMPENDIUM.md)** for the full dependency graph, master result tables, and complete 50-package SHA-256 manifest.

---

## Repository Structure & Four Pillars

| Pillar | Directory | Packages | Certifiers | Headline Certified Results |
| :--- | :--- | :---: | :---: | :--- |
| **Pillar I** | [pillars/pillar_1_spectral_chen_upper](pillars/pillar_1_spectral_chen_upper) | 16 (`#1–#3, #6–#8, #10–#19`) | 9 | Spectral $\vartheta_{\max} = \frac{233}{384}$ & Pure-Pascadi $\frac{5}{8}$: Goldbach UB $< 3.299715$, Twin UB $< 3.196082$, Goldbach–Chen $> 2.116308$ (rough-$P_2$ breaking $\frac{2}{7}$), Uniform Polignac–Chen $> 2.092422$, Twin–Chen $> 1.195750$ (rough-$P_2$ breaking $\frac{3}{10}$ at $0.301$), NAF-3 parity barrier |
| **Pillar II** | [pillars/pillar_2_romanov_linnik_b2_10](pillars/pillar_2_romanov_linnik_b2_10) | 16 (`#4, #5, #9, #20–#27, #29, #30, #32–#34`) | 16 | Complete $2 \le b \le 10$ Grand Slam (zero external $R_0(b)$): One-Sided & Signed Romanov ($b=2$: $> 0.129477 / 0.140064$), Signed & **Direct-Circle-Method All-Positive** Linnik–Goldbach/Polignac (**unconditional $b=2, K=7$** beating Pintz–Ruzsa 2020's $K=8$ in pure exact $\mathbb{Q}$, plus 8 more spectral-separated records) |
| **Pillar III** | [pillars/pillar_3_euler_qf_primes](pillars/pillar_3_euler_qf_primes) | 2 (`#28, #31`) | 2 | All 10 Euler principal quadratic forms $p = x^2 + dy^2$ ($d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$): prime Romanov densities & Goldbach–Chen / Twin–Chen / rough-$P_2$ ($\alpha=0.301$) / 100% odd-$N$ Lemoine–Levy unions |
| **Pillar IV** | [pillars/pillar_4_parity_siegel_zero](pillars/pillar_4_parity_siegel_zero) | 16 (`#35–#50`) | 16 | Direct Parity-Barrier Program (Route B, Route A+B fusion, fixed-$\nu$ bilinear $P_3$, non-sep cones breaking Pure Route B Twin $\frac{4}{5}/\frac{3}{4}$ & Sub-BV $P_3 < \frac{1}{2}$, double-negative $\mathcal{B}_\chi^{--}$ Pure-BV $\frac{1}{2}$ with optimal Goldbach atlas $\forall\,\widetilde{\nu} > -1$) + **Unconditional Zero-Deuring–Heilbronn Dual-Cutoff Spectral Siegel-Zero Twin / Goldbach / Polignac** conquering **$\eta_{\max}^{\mathrm{unif}}(1) = \frac{91}{128} > \frac{7}{10}$ (literal $x \ge q^{10/7}$)**, **$10^{25298}\times$ sharper $x \ge q^{3/2}$ threshold ($10^{-1253}$)**, and **short-interval Twin/Fixed-Polignac down to $\gamma > \frac{5}{6}$** ($y = x^{17/20}, x^{7/8}, x^{9/10}, x^{19/20}$) |

---

## Pillar IV Climax Highlights (Landmark Packages `#49–#50`)

With **zero Deuring–Heilbronn repulsion, zero $\delta_{\mathrm{corr}}$, zero BFI dispersion, zero Shiu/Nair–Tenenbaum black box, and zero zero-free region for $\zeta(s)$ or $L(s,\chi)$**, Landmark Package `#50` (`gpt-6.3-astra` R3 **`0 CRITICAL, 0 MAJOR, 0 MINOR`**) introduces Dual-Cutoff $(\theta_0, \theta_1)$ Swapped-Option-B Decoupling (Lemma 3.2(sw)) and Shift-Size-Separated Kim–Sarnak bounds ($\beta_{\mathrm{shf}} \in [0, 1]$), certifying:

- **New Full-Interval Uniform Polignac & Binary Goldbach Record (`Theorem 1A`, `Q1–Q4`)**: $\eta_{\max}^{\mathrm{unif}}(1) = \frac{91}{128} = 0.7109375 > \frac{7}{10}$ ($x \ge q^{128/91+\varepsilon}$), conquering **literal $x \ge q^{10/7}$** ($\Theta = 10^{-5979}$, $K = 852$) and compressing **literal $x \ge q^{3/2}$** to $\Theta = 10^{-1253}$ ($K = 196$, **$10^{25298}\times$ sharper vs. `#49`**, **$10^{51292}\times$ sharper vs. `#48`**!).
- **Short-Interval Twin Prime & Fixed-Polignac Floor Broken to $\gamma > \frac{5}{6}$ (`Theorem 1B`, `Q7–Q10`)**: Breaks `#49`'s $\gamma > \frac{167}{192} \approx 0.8698$ ceiling down to **$\gamma > \frac{5}{6} = 0.8333\dots$**, certifying **$y = x^{17/20}, x \ge q^{12}$** ($10^{-677}$, strictly below $\frac{167}{192}$!), **$y = x^{7/8}, x \ge q^5$** ($10^{-2019}$, $8\times$ `#49` P6's $\eta$), **$y = x^{9/10}, x \ge q^{10/3}$** ($10^{-1321}$), and **$y = x^{19/20}, x \ge q^2$** ($10^{-2161}$), alongside short-interval Uniform/Goldbach presets `Q5–Q6` ($y = x^{24/25}, x \ge q^2$ and $y = x^{49/50}, x \ge q^{5/3}$) and `#49`'s compressed classical presets `P1–P5` ($x \ge q^4: 10^{-32}$, $x \ge q^3: 10^{-53}$, $x \ge q^2: 10^{-179}$).

---

## Quick Reproduction

Requires **Python 3.10+** only (zero third-party packages):

```bash
# 1. Verify all 50 frozen packages: proofs, 43/43 AST purity (0/0/0/0, stdlib-only),
#    42/42 byte-exact SHA-256 checksums, and 50/50 audit logs (~2s)
python3 -B -W error -O verify_all_frozen_packages_exact_Q.py

# 2. Also live-execute 10 fast flagship exact-Q certifiers (Pillars I, III, IV; ~1 min)
python3 -B -W error -O verify_all_frozen_packages_exact_Q.py --run-smoke

# 3. Run any individual certifier directly (e.g., Landmark Pillar IV #50 with --scale 2,
#    or Pillar II #33 b=2 K=7 Direct-Circle-Method certifier)
python3 -B -W error -O pillars/pillar_4_parity_siegel_zero/certifiers/certify_dual_cutoff_siegel_twin_goldbach_exact_Q.py --scale 2
python3 -B -W error -O pillars/pillar_2_romanov_linnik_b2_10/certifiers/certify_direct_positive_linnik_b235_exact_Q.py
```

---

## Transparent AI Disclosure & Audit Provenance

- **Research & Verification Scope**: The proof manuscripts in `pillars/*/proofs/` are AI-assisted mathematical research drafts authored iteratively with adversarial referee review. Every numerical constant, sieve integral enclosure, Farkas dual certificate, local character-average factorization, and threshold inequality claimed in the manuscripts is independently certified by its companion zero-dependency exact-$\mathbb{Q}$ Python 3 script (`pillars/*/certifiers/`). The analytic estimates (spectral Kuznetsov/Kloosterman dispersion, Drappeau parity-weighted transforms, sieve reductions, etc.) are human-readable mathematics in the proof manuscripts and have **not** been formalized in Lean 4 yet.
- **Adversarial Audit Trail (`pillars/*/audits/`)**:
  - Packages `#1–#43`: Codex CLI adversarial referee `ACCEPT` (`0 CRITICAL, 0 MAJOR, 0 MINOR`).
  - Packages `#44–#48`: Mode-A Codex CLI final audits (`0 CRITICAL, 0 MAJOR`; `#47–#48` achieved literal `0/0/0`).
  - Package `#49`: Completed Codex CLI Rounds 1–3 (`4C/9M/8m` $\to$ `0C/3M/4m` $\to$ `0C/2M/5m`, log preserved in `codex_audit_phase43_compressed_short_r3.txt`). Codex CLI Round 4 was interrupted mid-run by an external OpenAI account usage limit, so an independent internal hostile verifier audited all 7 Round 3 fixes, live `--scale 1`/`--scale 2` execution, AST purity, and full regression checks to `0 CRITICAL, 0 MAJOR, 0 MINOR` (`internal_audit_phase43_compressed_short_r4.txt`). Both logs are preserved transparently and checked by `verify_all_frozen_packages_exact_Q.py`.
  - Package `#50`: Codex CLI (`codex-cli 0.177.1`, `gpt-6.3-astra`, `reasoning effort: high`) Rounds 1–3 (`1C/7M/12m` $\to$ `0C/1M/7m` $\to$ **`0 CRITICAL, 0 MAJOR, 0 MINOR`** in `codex_audit_phase44_dual_cutoff_r3.txt`).
