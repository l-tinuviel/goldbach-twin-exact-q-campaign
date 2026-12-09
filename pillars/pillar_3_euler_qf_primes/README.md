# Pillar III — All Ten Euler Principal Quadratic-Form ($p = x^2 + dy^2$) Prime Theorems

**2 frozen packages:** `#28, #31` (2 dedicated pure exact-$\mathbb{Q}$ certifiers).

Covers all ten classical one-class-per-genus Euler principal binary quadratic forms $p = x^2 + d y^2$ for $d \in \{1, 2, -2, 3, 5, 6, 7, 10, 13, 15\}$ (each independently brute-force verified across all `1,228` odd primes $3 \le p \le 10{,}000$, `12,272` coprime comparisons, `0` mismatches):

- **Package `#28` — Euler QF Prime Romanov**: Positive lower density and global unique-representation density for $n = p + 2^k$ with $p = x^2 + d y^2$ across all 10 forms (up to $\underline{d}_+^{(7)} > 0.09976781$).
- **Package `#31` — Euler QF Prime Goldbach–Chen, Twin–Chen, Rough-$P_2$ ($\alpha = 0.301$) & Lemoine–Levy Master**: Exact Chebotarev / congruence coverage across all 10 forms, including $100\%$ odd-$N$ Lemoine–Levy unions for $d \in \{3, 7, 15\}$, $60\%$ vs. $40\%$ chiral Twin–Chen asymmetry at $d = 7$, and $\frac{8}{3}\times$ Chebotarev amplification at $d = 15$.

## Package Index

| # | Proof | Certifier | Final Audit |
|---:|---|---|---|
| **28** | [euler_qf_prime_romanov_proof.md](proofs/euler_qf_prime_romanov_proof.md) | [certify_euler_qf_romanov_exact_Q.py](certifiers/certify_euler_qf_romanov_exact_Q.py) | [codex_audit_phase22_euler_qf_r6.txt](audits/codex_audit_phase22_euler_qf_r6.txt) |
| **31** | [euler_qf_chen_master_proof.md](proofs/euler_qf_chen_master_proof.md) | [certify_euler_qf_chen_exact_Q.py](certifiers/certify_euler_qf_chen_exact_Q.py) | [codex_audit_phase25_euler_qf_chen_r7.txt](audits/codex_audit_phase25_euler_qf_chen_r7.txt) |
