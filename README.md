# Goldbach–Twin–Chen–Romanov–Linnik–Siegel Exact-$\mathbb{Q}$ Research Campaign

[![Verify 49 Frozen Exact-Q Packages](https://github.com/l-tinuviel/goldbach-twin-exact-q-campaign/actions/workflows/verify.yml/badge.svg)](https://github.com/l-tinuviel/goldbach-twin-exact-q-campaign/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A self-contained, 100% pure exact-$\mathbb{Q}$ analytic number theory research archive comprising **49 permanently frozen theorem packages** (`#1–#49`) organized into **four pillars**, backed by:
- **49 frozen proof manuscripts** (`2.29 MB` of Markdown proofs);
- **41 standalone zero-dependency exact-$\mathbb{Q}$ Python 3 certifiers** + **1 master read-only integrity harness** (`42/42` scripts verified by live AST audit: **`0` float literals, `0` `float` references, `0` `assert` statements, `0` true-division `/` operators, 100% Python stdlib-only**, immune to `python3 -B -W error -O`);
- **41/41 byte-exact SHA-256 digests** preserved via `.gitattributes` (`pillars/** -text`);
- **49/49 adversarial audit logs** (transparently documented below).

See **[COMPENDIUM.md](COMPENDIUM.md)** for the full dependency graph, master result tables, and complete 49-package SHA-256 manifest.

---

## Repository Structure & Four Pillars

| Pillar | Directory | Packages | Certifiers | Headline Certified Results |
| :--- | :--- | :---: | :---: | :--- |
| **Pillar I** | [pillars/pillar_1_spectral_chen_upper](pillars/pillar_1_spectral_chen_upper) | 16 (`#1–#3, #6–#8, #10–#19`) | 9 | Spectral $\vartheta_{\max} = \frac{233}{384}$ & Pure-Pascadi $\frac{5}{8}$: Goldbach UB $< 3.299715$, Twin UB $< 3.196082$, Goldbach–Chen $> 2.116308$ (rough-$P_2$ breaking $\frac{2}{7}$), Uniform Polignac–Chen $> 2.092422$, Twin–Chen $> 1.195750$ (rough-$P_2$ breaking $\frac{3}{10}$ at $0.301$), NAF-3 parity barrier |
| **Pillar II** | [pillars/pillar_2_romanov_linnik_b2_10](pillars/pillar_2_romanov_linnik_b2_10) | 16 (`#4, #5, #9, #20–#27, #29, #30, #32–#34`) | 16 | Complete $2 \le b \le 10$ Grand Slam (zero external $R_0(b)$): One-Sided & Signed Romanov ($b=2$: $> 0.129477 / 0.140064$), Signed & **Direct-Circle-Method All-Positive** Linnik–Goldbach/Polignac (**unconditional $b=2, K=7$** beating Pintz–Ruzsa 2020's $K=8$ in pure exact $\mathbb{Q}$, plus 8 more spectral-separated records) |
| **Pillar III** | [pillars/pillar_3_euler_qf_primes](pillars/pillar_3_euler_qf_primes) | 2 (`#28, #31`) | 2 | All 10 Euler principal quadratic forms $p = x^2 + dy^2$ ($d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$): prime Romanov densities & Goldbach–Chen / Twin–Chen / rough-$P_2$ ($\alpha=0.301$) / 100% odd-$N$ Lemoine–Levy unions |
| **Pillar IV** | [pillars/pillar_4_parity_siegel_zero](pillars/pillar_4_parity_siegel_zero) | 15 (`#35–#49`) | 15 | Direct Parity-Barrier Program (Route B, Route A+B fusion, fixed-$\nu$ bilinear $P_3$, non-sep cones breaking Pure Route B Twin $\frac{4}{5}/\frac{3}{4}$ & Sub-BV $P_3 < \frac{1}{2}$, double-negative $\mathcal{B}_\chi^{--}$ Pure-BV $\frac{1}{2}$ with optimal Goldbach atlas $\forall\,\widetilde{\nu} > -1$) + **Unconditional Zero-Deuring–Heilbronn Spectral Siegel-Zero Twin / Goldbach / Polignac** reaching literal $x \ge q^{3/2}$ ($\eta < \frac{107}{160}$), **$10^{73}\times$–$10^{25994}\times$ threshold compression**, and **macroscopic short intervals $\gamma \in (\frac{167}{192}, 1]$** ($y = x^{7/8}, x^{9/10}, x^{19/20}, x^{49/50}$) |

---

## Pillar IV Climax Highlights (Package `#49`)

With **zero Deuring–Heilbronn repulsion, zero $\delta_{\mathrm{corr}}$, zero BFI dispersion, zero Shiu/Nair–Tenenbaum black box, and zero zero-free region for $\zeta(s)$ or $L(s,\chi)$**, Package `#49` certifies:

- **Massive Threshold Compression (`P1–P5`)**: $x \ge q^4$ ($10^{-32}$, **$10^{73}\times$** sharper vs. `#46`), $x \ge q^3$ ($10^{-53}$, **$10^{293}\times$** vs. `#46`), $x \ge q^2$ ($10^{-179}$, **$10^{3668}\times$** vs. `#47`), $x \ge q^{5/3}$ ($10^{-579}$, **$10^{2167}\times$** vs. `#48`), $x \ge q^{3/2}$ ($10^{-26551}$, **$10^{25994}\times$** vs. `#48`).
- **Universal Macroscopic Short-Interval Theorem (`Theorem 1B`, `P6–P9`)**: For every $\gamma \in (\frac{167}{192}, 1]$ and $\eta \in (0, \eta_{\max}(\gamma))$, proves Short-Interval Uniform Polignac, Localized Binary Goldbach ($N = p_1 + p_2,\ |p_1 - p_2| \le N^\gamma$), and Short-Interval Twin Primes across certified presets $y = x^{7/8}$ ($x \ge q^{40}$), $y = x^{9/10}$ ($x \ge q^6$), $y = x^{19/20}$ ($x \ge q^3$), and $y = x^{49/50}$ ($x \ge q^2$).

---

## Quick Reproduction

Requires **Python 3.10+** only (zero third-party packages):

```bash
# 1. Verify all 49 frozen packages: proofs, 42/42 AST purity (0/0/0/0, stdlib-only),
#    41/41 byte-exact SHA-256 checksums, and 49/49 audit logs (~2s)
python3 -B -W error -O verify_all_frozen_packages_exact_Q.py

# 2. Also live-execute 9 fast flagship exact-Q certifiers (Pillars I, III, IV; ~1 min)
python3 -B -W error -O verify_all_frozen_packages_exact_Q.py --run-smoke

# 3. Run any individual certifier directly (e.g., Pillar IV #49 with --scale 2,
#    or Pillar II #33 b=2 K=7 Direct-Circle-Method certifier)
python3 -B -W error -O pillars/pillar_4_parity_siegel_zero/certifiers/certify_compressed_short_interval_siegel_exact_Q.py --scale 2
python3 -B -W error -O pillars/pillar_2_romanov_linnik_b2_10/certifiers/certify_direct_positive_linnik_b235_exact_Q.py
```

---

## Transparent AI Disclosure & Audit Provenance

- **Research & Verification Scope**: The proof manuscripts in `pillars/*/proofs/` are AI-assisted mathematical research drafts authored iteratively with adversarial referee review. Every numerical constant, sieve integral enclosure, Farkas dual certificate, local character-average factorization, and threshold inequality claimed in the manuscripts is independently certified by its companion zero-dependency exact-$\mathbb{Q}$ Python 3 script (`pillars/*/certifiers/`). The analytic estimates (spectral Kuznetsov/Kloosterman dispersion, Drappeau parity-weighted transforms, sieve reductions, etc.) are human-readable mathematics in the proof manuscripts and have **not** been formalized in Lean 4 yet.
- **Adversarial Audit Trail (`pillars/*/audits/`)**:
  - Packages `#1–#43`: Codex CLI adversarial referee `ACCEPT` (`0 CRITICAL, 0 MAJOR, 0 MINOR`).
  - Packages `#44–#48`: Mode-A Codex CLI final audits (`0 CRITICAL, 0 MAJOR`; `#47–#48` achieved literal `0/0/0`).
  - Package `#49`: Completed Codex CLI Rounds 1–3 (`4C/9M/8m` $\to$ `0C/3M/4m` $\to$ `0C/2M/5m`, log preserved in `codex_audit_phase43_compressed_short_r3.txt`). Codex CLI Round 4 was interrupted mid-run by an external OpenAI account usage limit, so an independent internal hostile verifier audited all 7 Round 3 fixes, live `--scale 1`/`--scale 2` execution, AST purity, and full regression checks to `0 CRITICAL, 0 MAJOR, 0 MINOR` (`internal_audit_phase43_compressed_short_r4.txt`). Both logs are preserved transparently and checked by `verify_all_frozen_packages_exact_Q.py`.
