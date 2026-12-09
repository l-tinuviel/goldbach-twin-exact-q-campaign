# Pillar I — Spectral Level $\vartheta_{\max} = \frac{233}{384}$, Pure-Pascadi $\frac{5}{8}$, Goldbach–Chen, Twin–Chen, Uniform Polignac & Rough-$P_2$ Master Bounds

**16 frozen packages:** `#1, #2, #3, #6, #7, #8, #10, #11, #12, #13, #14, #15, #16, #17, #18, #19` (9 dedicated pure exact-$\mathbb{Q}$ certifiers).

## Headline Certified Results

- **Spectral Dispersion Level (`#1`)**: Self-contained spectral Kloosterman / BFI uniform level $\vartheta_{\max} = \frac{233}{384}$ for Goldbach and uniform prime differences.
- **Uniform Goldbach & Prime-Difference Upper Bound (`#2, #18`)**: $C_{\mathrm{G}} < \mathbf{3.299715} < 3.30$ ($C_1 < \mathbf{6.599430}$ in Mode R, uniform in $h$, AP, and macroscopic subintervals).
- **Pure-Pascadi $\frac{5}{8}$ Twin & Admissible Linear-Form Upper Bound (`#8, #12, #15, #19`)**: $U_{\mathrm{Pasc}} = \frac{28462261525061497}{8905362089949085} < \mathbf{3.196082}$.
- **Goldbach–Chen & Rough-$P_2$ (`#6, #11, #14, #16, #17`)**: $C_{\mathrm{G}} > \mathbf{2.116308}$; literal scale-$N$ rough-$P_2$ breaking $\alpha = \frac{2}{7}$ at $\alpha = \frac{285715}{10^6}$.
- **Uniform Polignac–Chen (`#13, #16, #17`)**: $C_{\mathrm{R}} > \mathbf{2.092422}$ uniformly for $0 < 2h \le x$ ($+$) and $(1-\eta)x$ ($-$); rough-$P_2$ at $\alpha = 0.284$.
- **Fixed Twin–Chen, Sophie Germain & Linear Forms (`#10, #12, #15, #19`)**: $C_{\mathrm{Pasc}} > \mathbf{1.195750}$ ($2C_{\mathrm{Pasc}} > 2.391500$); rough-$P_2$ breaking $\alpha = \frac{3}{10}$ at $\alpha = 0.301$.
- **NAF-3 Prime-Difference Parity Barrier (`#3, #7`)**: Self-contained exact-$\mathbb{Q}$ signed base-2 NAF-3 density and parity barrier analysis.

## Package Index

| # | Proof | Certifier | Final Audit |
|---:|---|---|---|
| **1** | [a2_233_384_spectral_proof.md](proofs/a2_233_384_spectral_proof.md) | *(analytic)* | [codex_audit_a2_r5.txt](audits/codex_audit_a2_r5.txt) |
| **2** | [goldbach_233_384_bridge_proof.md](proofs/goldbach_233_384_bridge_proof.md) | [certify_goldbach_233_384_exact_Q.py](certifiers/certify_goldbach_233_384_exact_Q.py) | [codex_audit_cert233_r4.txt](audits/codex_audit_cert233_r4.txt) |
| **3** | [naf3_prime_diff_proof.md](proofs/naf3_prime_diff_proof.md) | [certify_naf3_exact_Q.py](certifiers/certify_naf3_exact_Q.py) | [codex_audit_naf3_r3.txt](audits/codex_audit_naf3_r3.txt) |
| **6** | [goldbach_chen_233_384_proof.md](proofs/goldbach_chen_233_384_proof.md) | [certify_goldbach_chen_233_384_exact_Q.py](certifiers/certify_goldbach_chen_233_384_exact_Q.py) | [codex_audit_chen_r14.txt](audits/codex_audit_chen_r14.txt) |
| **7** | [naf3_self_contained_proof.md](proofs/naf3_self_contained_proof.md) | [certify_naf3_self_contained_exact_Q.py](certifiers/certify_naf3_self_contained_exact_Q.py) | [codex_audit_naf3_sc_r3.txt](audits/codex_audit_naf3_sc_r3.txt) |
| **8** | [twin_prime_unconditional_proof.md](proofs/twin_prime_unconditional_proof.md) | [certify_twin_upper_exact_Q.py](certifiers/certify_twin_upper_exact_Q.py) | [codex_audit_sophie_germain_r4.txt](audits/codex_audit_sophie_germain_r4.txt) |
| **10** | [twin_chen_pascadi_proof.md](proofs/twin_chen_pascadi_proof.md) | [certify_twin_chen_pascadi_exact_Q.py](certifiers/certify_twin_chen_pascadi_exact_Q.py) | [codex_audit_twin_chen_r11.txt](audits/codex_audit_twin_chen_r11.txt) |
| **11** | [goldbach_chen_v2_233_384_proof.md](proofs/goldbach_chen_v2_233_384_proof.md) | [certify_goldbach_chen_v2_exact_Q.py](certifiers/certify_goldbach_chen_v2_exact_Q.py) | [codex_audit_goldbach_chen_v2_r5.txt](audits/codex_audit_goldbach_chen_v2_r5.txt) |
| **12** | [sophie_germain_and_fixed_polignac_pascadi_proof.md](proofs/sophie_germain_and_fixed_polignac_pascadi_proof.md) | *(reuses `#8, #10`)* | [codex_audit_sophie_germain_r4.txt](audits/codex_audit_sophie_germain_r4.txt) |
| **13** | [uniform_polignac_and_ap_goldbach_chen_proof.md](proofs/uniform_polignac_and_ap_goldbach_chen_proof.md) | [certify_uniform_polignac_chen_exact_Q.py](certifiers/certify_uniform_polignac_chen_exact_Q.py) | [codex_audit_uniform_polignac_r5.txt](audits/codex_audit_uniform_polignac_r5.txt) |
| **14** | [generalized_goldbach_lemoine_ap_bp2_proof.md](proofs/generalized_goldbach_lemoine_ap_bp2_proof.md) | *(reuses `#11`)* | [codex_audit_lemoine_ap_bp2_r3.txt](audits/codex_audit_lemoine_ap_bp2_r3.txt) |
| **15** | [admissible_linear_forms_ap_plus_b_pascadi_proof.md](proofs/admissible_linear_forms_ap_plus_b_pascadi_proof.md) | *(reuses `#8, #10`)* | [codex_audit_linear_forms_r3.txt](audits/codex_audit_linear_forms_r3.txt) |
| **16** | [localized_goldbach_and_neg_polignac_chen_proof.md](proofs/localized_goldbach_and_neg_polignac_chen_proof.md) | *(reuses `#11, #13`)* | [codex_audit_localized_goldbach_r3.txt](audits/codex_audit_localized_goldbach_r3.txt) |
| **17** | [master_linear_goldbach_and_uniform_chen_proof.md](proofs/master_linear_goldbach_and_uniform_chen_proof.md) | *(reuses `#11, #13`)* | [codex_audit_master_linear_chen_r3.txt](audits/codex_audit_master_linear_chen_r3.txt) |
| **18** | [master_linear_goldbach_and_uniform_upper_bounds_proof.md](proofs/master_linear_goldbach_and_uniform_upper_bounds_proof.md) | *(reuses `#2`)* | [codex_audit_master_upper_bounds_r3.txt](audits/codex_audit_master_upper_bounds_r3.txt) |
| **19** | [pascadi_chi_5_8_ap_localized_linear_forms_proof.md](proofs/pascadi_chi_5_8_ap_localized_linear_forms_proof.md) | *(reuses `#8, #10`)* | [codex_audit_pascadi_chi_5_8_r4.txt](audits/codex_audit_pascadi_chi_5_8_r4.txt) |
