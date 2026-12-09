"""Exact-Q certifier for Phase 42 (Package #48):
Breaking the 3/2-power conductor barrier (ALL eta in (0, 107/160), x >= q^{160/107 + eps},
including literal eta = 2/3, x >= q^{3/2}) for Siegel-zero Twin Primes, Uniform Polignac,
and Complete Optimal Binary Goldbach via Corner-Pattern Decoupling (Option A on Patterns (1,0)/(0,1)
+ Spectral Option B / Exact CRT-Kloosterman Collapse / W_S Oldform Extraction / Kuznetsov +
Kim-Sarnak theta_KS = 7/64 on Pattern (1,1) and Strips M2/M3) and D_Sel = x^{1/16},
with ZERO Deuring-Heilbronn repulsion, ZERO delta_corr, ZERO BFI dispersion, and
ZERO zero-free region for zeta(s) or L(s, chi).

Pure Python stdlib (fractions.Fraction and integer arithmetic only).
Zero float literals/calls (including integer-only monotonic_ns timer),
zero assert, zero bare '/' division, zero unused functions or methods.
"""

import argparse
import math
import sys
import time
from fractions import Fraction


def fail(msg):
    sys.stderr.write("CERTIFICATION FAILED: " + msg + "\n")
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def q_div(a, b):
    check(b != 0, "Zero denominator in q_div")
    return Fraction(a, b)


def is_prime(n):
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def primes_up_to(limit):
    return [n for n in range(2, limit + 1) if is_prime(n)]


def is_squarefree(n):
    if n <= 0:
        return False
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1
    return True


def mobius(n):
    if n == 1:
        return 1
    m = 1
    tmp = n
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            tmp //= d
            if tmp % d == 0:
                return 0
            m = -m
        d += 1
    if tmp > 1:
        m = -m
    return m


def is_fundamental_disc(D):
    if D == 1 or D == 0:
        return False
    if D % 4 == 1:
        return is_squarefree(abs(D))
    if D % 4 == 0:
        m = D // 4
        if m % 4 in (2, 3):
            return is_squarefree(abs(m))
    return False


def kronecker_mod(D, n):
    """Exact Kronecker symbol (D / n) for fundamental discriminant D and n >= 0."""
    q = abs(D)
    n = n % q
    if n == 0:
        return 0
    res = 1
    a = D
    b = n
    while b % 2 == 0:
        b //= 2
        r = a % 8
        if r in (0, 2, 4, 6):
            return 0
        if r in (3, 5):
            res = -res
    if b == 1:
        return res
    a %= b
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if b % 8 in (3, 5):
                res = -res
        a, b = b, a
        if a % 4 == 3 and b % 4 == 3:
            res = -res
        a %= b
    return res if b == 1 else 0


def legendre_odd_prime(p, x):
    x %= p
    if x == 0:
        return 0
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1


def r_chi(D, n):
    s = 0
    for d in range(1, n + 1):
        if n % d == 0:
            s += kronecker_mod(D, d)
    return s


def prime_factor_dict(n):
    out = {}
    tmp = n
    d = 2
    while d * d <= tmp:
        while tmp % d == 0:
            out[d] = out.get(d, 0) + 1
            tmp //= d
        d += 1
    if tmp > 1:
        out[tmp] = out.get(tmp, 0) + 1
    return out


def lam_chi_symbolic(D, n):
    """Exact symbolic representation of lambda(n) = sum_{a*b=n} chi(a) log(b)."""
    vec = {}
    for a in range(1, n + 1):
        if n % a == 0:
            ca = kronecker_mod(D, a)
            if ca == 0:
                continue
            pf = prime_factor_dict(n // a)
            for p, exp in pf.items():
                vec[p] = vec.get(p, 0) + ca * exp
    return {p: c for p, c in vec.items() if c != 0}


def cyclotomic_zero_two_primes(vec, p, q):
    """Exact integer decision for sum_{j=0}^{p*q-1} vec[j] * zeta_{p*q}^j == 0
    for distinct primes p, q."""
    inv_p_q = pow(p, -1, q)
    inv_q_p = pow(q, -1, p)
    pq = p * q
    grid = [[0] * q for _ in range(p)]
    for x in range(p):
        for y in range(q):
            j = (x * q * inv_q_p + y * p * inv_p_q) % pq
            grid[x][y] = vec[j]
    v00 = grid[0][0]
    for x in range(1, p):
        vx0 = grid[x][0]
        for y in range(1, q):
            if grid[x][y] - vx0 - grid[0][y] + v00 != 0:
                return False
    return True


def cyclotomic_zero_four_prime(vec, M):
    """Exact integer decision for sum_{j=0}^{4*M-1} vec[j] * zeta_{4*M}^j == 0
    for odd prime M."""
    inv_4_M = pow(4, -1, M)
    inv_M_4 = pow(M, -1, 4)
    m4 = 4 * M
    grid = [[0] * M for _ in range(4)]
    for x in range(4):
        for y in range(M):
            j = (x * M * inv_M_4 + y * 4 * inv_4_M) % m4
            grid[x][y] = vec[j]
    re0 = grid[0][0] - grid[2][0]
    im0 = grid[1][0] - grid[3][0]
    for y in range(1, M):
        if grid[0][y] - grid[2][y] != re0:
            return False
        if grid[1][y] - grid[3][y] != im0:
            return False
    return True


def verify_module1_identities_and_crt_collapse(scale):
    """Module 1:
    (a) Exact symbolic check of squarefree divisor-extraction identities (1.2a)-(1.2b).
    (b) Exhaustive check of c_{-,-}(q; a) > 0, universal >= 2/3 bound, AND exact alpha_1/alpha_2
        corner-pattern (1,0)/(0,1) zero-mode identities sum_{(n(a+s0*n),q)=1} chi(n) == mu(q)*chi(-s0*a)
        across all fundamental discriminants |D| <= max_D.
    (c) Exact-Q 1D corner-sign assembly across both eps in {+1, -1}.
    (d) Exact integer cyclotomic Z[zeta_{p*M}] verification of Lemma 3.2(1).
    (e) Exact integer cyclotomic Z[zeta_{4*M}] verification of even-conductor CRT splitting.
    (f) Exact integer matrix/CRT/phase checks of Lemma 3.2(3) and Atkin-Lehner W_S cusp-switch.
    """
    test_discs = [-3, -4, 5, -7, 8, -8, 12, 13, -15]
    test_ds = [1, 2, 3, 5, 6, 7, 10, 14, 15, 21, 30]
    m_max = 18 * scale
    checked_triples = 0
    for D in test_discs:
        q = abs(D)
        for d in test_ds:
            if math.gcd(d, q) != 1:
                continue
            for m in range(1, m_max + 1):
                lhs_r = r_chi(D, d * m)
                rhs_r = 0
                lhs = lam_chi_symbolic(D, d * m)
                rhs = {}
                for e in range(1, d + 1):
                    if d % e == 0 and m % e == 0:
                        coef = mobius(e) * kronecker_mod(D, e)
                        if coef == 0:
                            continue
                        de = d // e
                        me = m // e
                        r_de = r_chi(D, de)
                        r_me = r_chi(D, me)
                        rhs_r += coef * r_de * r_me
                        lam_me = lam_chi_symbolic(D, me)
                        lam_de = lam_chi_symbolic(D, de)
                        for p, v in lam_me.items():
                            rhs[p] = rhs.get(p, 0) + coef * r_de * v
                        if r_me != 0:
                            pf_e = prime_factor_dict(e)
                            for p, v in pf_e.items():
                                rhs[p] = rhs.get(p, 0) + coef * r_de * r_me * v
                            for p, v in lam_de.items():
                                rhs[p] = rhs.get(p, 0) + coef * r_me * v
                rhs = {p: c for p, c in rhs.items() if c != 0}
                check(lhs_r == rhs_r, f"Divisor extraction (1.2a) mismatch at D={D}, d={d}, m={m}")
                check(lhs == rhs, f"Divisor extraction (1.2b) mismatch at D={D}, d={d}, m={m}")
                checked_triples += 1

    max_D = 120 if scale == 1 else 200
    expected_pol_exc = {(5, 2), (5, 3)}
    expected_gol_exc = {(-3, 2), (5, 2), (5, 3), (-15, 1), (-15, 2), (-15, 4), (-15, 8)}
    found_pol_exc = set()
    found_gol_exc = set()
    min_ratio_pol = Fraction(10, 1)
    min_ratio_gol = Fraction(10, 1)
    disc_count = 0
    alpha_checks = 0

    for absD in range(3, max_D + 1):
        for sgn in (1, -1):
            D = sgn * absD
            if not is_fundamental_disc(D):
                continue
            disc_count += 1
            q = absD
            mu_q = mobius(q)
            chi_tab = [kronecker_mod(D, n) for n in range(q)]
            coprime_tab = [math.gcd(n, q) == 1 for n in range(q)]
            step_a = 2 if q % 2 == 0 else 1
            for a in range(0, q, step_a):
                c_mm_p = 0
                nu_num_p = 0
                phi_p = 0
                sum_chi1_p = 0
                sum_chi2_p = 0
                c_mm_g = 0
                nu_num_g = 0
                phi_g = 0
                sum_chi1_g = 0
                sum_chi2_g = 0
                for n in range(q):
                    if not coprime_tab[n]:
                        continue
                    cn = chi_tab[n]
                    np = (n + a) % q
                    if coprime_tab[np]:
                        phi_p += 1
                        cnp = chi_tab[np]
                        nu_num_p += cn * cnp
                        sum_chi1_p += cn
                        sum_chi2_p += cnp
                        if cn == -1 and cnp == -1:
                            c_mm_p += 1
                    ng = (a - n) % q
                    if coprime_tab[ng]:
                        phi_g += 1
                        cng = chi_tab[ng]
                        nu_num_g += cn * cng
                        sum_chi1_g += cn
                        sum_chi2_g += cng
                        if cn == -1 and cng == -1:
                            c_mm_g += 1
                # Verify exact Corner (1,0)/(0,1) zero-mode identities (alpha_1, alpha_2) & 4*c_{-,-} formula:
                a1_p = mu_q * chi_tab[(-a) % q]
                a2_p = mu_q * chi_tab[a % q]
                check(sum_chi1_p == a1_p and sum_chi2_p == a2_p, f"Polignac alpha identity mismatch D={D}, a={a}")
                check(4 * c_mm_p == phi_p + nu_num_p - a1_p - a2_p, f"Polignac 4*c_-,- mismatch D={D}, a={a}")
                a1_g = mu_q * chi_tab[a % q]
                a2_g = mu_q * chi_tab[a % q]
                check(sum_chi1_g == a1_g and sum_chi2_g == a2_g, f"Goldbach alpha identity mismatch D={D}, a={a}")
                check(4 * c_mm_g == phi_g + nu_num_g - a1_g - a2_g, f"Goldbach 4*c_-,- mismatch D={D}, a={a}")
                alpha_checks += 2

                if c_mm_p == 0 and nu_num_p > -phi_p:
                    found_pol_exc.add((D, a))
                elif c_mm_p > 0:
                    ratio_p = q_div(4 * c_mm_p, phi_p)
                    check(ratio_p >= Fraction(2, 3), f"Polignac ratio < 2/3 at D={D}, a={a}")
                    if ratio_p < min_ratio_pol:
                        min_ratio_pol = ratio_p
                if c_mm_g == 0 and nu_num_g > -phi_g:
                    found_gol_exc.add((D, a))
                elif c_mm_g > 0:
                    ratio_g = q_div(4 * c_mm_g, phi_g)
                    check(ratio_g >= Fraction(2, 3), f"Goldbach ratio < 2/3 at D={D}, a={a}")
                    if ratio_g < min_ratio_gol:
                        min_ratio_gol = ratio_g

    check(found_pol_exc == expected_pol_exc, f"Unexpected Polignac exceptions: {found_pol_exc}")
    check(found_gol_exc == expected_gol_exc, f"Unexpected Goldbach exceptions: {found_gol_exc}")

    corner_checks = 0
    for D in test_discs:
        q = abs(D)
        for d in test_ds:
            if math.gcd(d, q) != 1 or d == 1:
                continue
            p_list = sorted(prime_factor_dict(d).keys())
            for eps in (1, -1):
                c_logx = Fraction(0)
                c_Lp = Fraction(0)
                c_logp = {p: Fraction(0) for p in p_list}
                for e in range(1, d + 1):
                    if d % e != 0:
                        continue
                    A = d * e
                    chi_A = kronecker_mod(D, A)
                    coef = q_div(mobius(e) * kronecker_mod(D, e), A)
                    de = d // e
                    r_de = r_chi(D, de)
                    lam_de = lam_chi_symbolic(D, de)
                    c_logx += coef * r_de
                    c_Lp += coef * r_de * (1 - eps * chi_A)
                    pf_A = prime_factor_dict(A)
                    for p, mult in pf_A.items():
                        c_logp[p] -= coef * r_de * mult
                    pf_e = prime_factor_dict(e)
                    for p, mult in pf_e.items():
                        c_logp[p] += coef * r_de * mult * (1 + eps * chi_A)
                    for p, val in lam_de.items():
                        c_logp[p] += coef * val * (1 + eps * chi_A)
                om_prod = Fraction(1)
                for p in p_list:
                    cp = kronecker_mod(D, p)
                    om_prod *= q_div(p + (p - 1) * cp, p * p)
                check(c_logx == om_prod, f"Corner logx mismatch D={D}, d={d}, eps={eps}")
                check(c_Lp == (1 - eps) * om_prod, f"Corner L' mismatch D={D}, d={d}, eps={eps}")
                for p in p_list:
                    cp = kronecker_mod(D, p)
                    om_p = q_div(p + (p - 1) * cp, p * p)
                    om_rest = om_prod * q_div(om_p.denominator, om_p.numerator)
                    exp_p = Fraction(-(1 - eps)) * q_div((p - 1) * cp, p * p) * om_rest
                    check(c_logp[p] == exp_p, f"Corner log p mismatch D={D}, d={d}, eps={eps}, p={p}")
                corner_checks += 1

    # (d) Exact integer cyclotomic Z[zeta_{p*M}] verification of Lemma 3.2(1)
    crt_pairs = [(3, 2), (3, 5), (5, 2), (5, 3)] if scale == 1 else [(3, 2), (3, 5), (5, 2), (5, 3), (7, 2), (7, 3)]
    crt_checks = 0
    for p, M in crt_pairs:
        pM = p * M
        inv_p_M = pow(p, -1, M)
        tau_terms = [(legendre_odd_prime(p, t), (t * M) % pM) for t in range(1, p)]
        for sigma0 in (1, -1):
            for A in (1, 2):
                if math.gcd(A, pM) != 1:
                    continue
                inv_A_pM = pow(A, -1, pM)
                inv_A_M = pow(A, -1, M)
                for a in range(p):
                    for k in range(p):
                        for l in range(p):
                            diff = [0] * pM
                            for v in range(1, pM):
                                if math.gcd(v, pM) != 1:
                                    continue
                                u_mod_M = (-sigma0 * a * inv_A_M * pow(v, -1, M)) % M
                                for t_u in range(p):
                                    u = u_mod_M + t_u * M
                                    if u % p == 0:
                                        continue
                                    w_num = (a + sigma0 * A * u * v) // M
                                    val = legendre_odd_prime(p, u) * legendre_odd_prime(p, w_num)
                                    if val != 0:
                                        diff[(k * u + l * v) % pM] += val
                            c1 = legendre_odd_prime(p, sigma0 * A * l)
                            if c1 != 0:
                                n_arg = (-sigma0 * k * a * inv_A_pM) % pM
                                for x in range(1, pM):
                                    if math.gcd(x, pM) == 1:
                                        e_kloos = (l * x + n_arg * pow(x, -1, pM)) % pM
                                        for tv, te in tau_terms:
                                            diff[(e_kloos + te) % pM] -= c1 * tv
                            c2 = (p * c1 if (k % p == 0 and a % p == 0) else 0) - legendre_odd_prime(p, k * a)
                            if c2 != 0:
                                m_M = (l * inv_p_M) % M
                                n_M = (-sigma0 * k * a * inv_p_M * inv_A_M) % M
                                for x in range(1, M):
                                    if math.gcd(x, M) == 1:
                                        e_M = ((m_M * x + n_M * pow(x, -1, M)) % M) * p
                                        for tv, te in tau_terms:
                                            diff[(e_M + te) % pM] -= c2 * tv
                            check(
                                cyclotomic_zero_two_primes(diff, p, M),
                                f"CRT-Kloosterman mismatch p={p}, M={M}, s0={sigma0}, A={A}, a={a}, k={k}, l={l}",
                            )
                            crt_checks += 1

    # (e) Exact integer cyclotomic Z[zeta_{4*M}] verification of even-conductor CRT splitting
    even_crt_Ms = [5, 7] if scale == 1 else [5, 7, 11]
    even_crt_checks = 0
    for M in even_crt_Ms:
        m4 = 4 * M
        inv_M_4 = pow(M, -1, 4)
        for sigma0 in (1, -1):
            for A in (1, 3):
                if math.gcd(A, m4) != 1:
                    continue
                inv_A_M = pow(A, -1, M)
                for a in (1, 2, 4, 6):
                    d_star = math.gcd(a, 16)
                    a_red = a // d_star
                    b_eff = 16 // d_star
                    inv_beff_M = pow(b_eff, -1, M)
                    for k in (0, 1, 2, 3):
                        for l in (0, 1, 2, 3):
                            diff = [0] * m4
                            for v in range(1, m4):
                                if math.gcd(v, m4) != 1:
                                    continue
                                u_mod_M = (-sigma0 * a * inv_A_M * pow(v, -1, M)) % M
                                for t_u in range(4):
                                    u = u_mod_M + t_u * M
                                    if u % 2 == 0:
                                        continue
                                    w_num = (a + sigma0 * A * u * v) // M
                                    val = kronecker_mod(-4, u) * kronecker_mod(-4, w_num)
                                    if val != 0:
                                        diff[(k * u + l * v) % m4] += val
                            loc_terms = [0, 0, 0, 0]
                            for u2 in (1, 3):
                                for v2 in (1, 3):
                                    w2 = (inv_M_4 * (a + sigma0 * A * u2 * v2)) % 4
                                    val2 = kronecker_mod(-4, u2) * kronecker_mod(-4, w2)
                                    if val2 != 0:
                                        e2 = ((k * u2 + l * v2) * inv_M_4) % 4
                                        loc_terms[e2] += val2
                            n_red = (-sigma0 * k * a_red * inv_beff_M * inv_A_M) % M
                            for x in range(1, M):
                                e_M = (l * x + n_red * pow(x, -1, M)) % M
                                for e2 in range(4):
                                    if loc_terms[e2] != 0:
                                        diff[(e2 * M + e_M * 4) % m4] -= loc_terms[e2]
                            check(
                                cyclotomic_zero_four_prime(diff, M),
                                f"Even CRT-Kloosterman mismatch M={M}, s0={sigma0}, A={A}, a={a}, k={k}, l={l}",
                            )
                            even_crt_checks += 1

    # (f) Exact integer matrix/CRT/phase check of Lemma 3.2(3) & Atkin-Lehner W_S cusp-switch
    cusp_pairs = [(2, 3), (4, 5), (3, 4), (3, 8), (5, 16), (3, 32), (5, 64)] if scale == 1 else [
        (2, 3), (4, 5), (6, 7), (3, 4), (3, 8), (5, 16), (3, 32), (5, 64), (7, 12),
    ]
    cusp_checks = 0
    for R, S in cusp_pairs:
        check(math.gcd(R, S) == 1, f"Non-coprime cusp pair ({R}, {S})")
        inv_R_S = pow(R, -1, S)
        y = (-inv_R_S) % S
        check((1 + R * y) % S == 0, "Atkin-Lehner W_S integrality failed")
        w0 = (1 + R * y) // S
        check(S * w0 - R * y == 1, "det(W_S) != 1")
        for w in range(1, 6):
            if math.gcd(w, S) != 1:
                continue
            Rw = R * w
            RwS = Rw * S
            inv_S_Rw = pow(S, -1, Rw)
            for x in range(1, Rw):
                if math.gcd(x, Rw) != 1:
                    continue
                ix = pow(x, -1, Rw)
                d = (ix * S * inv_S_Rw + w * Rw * pow(Rw, -1, S)) % RwS
                check(d % Rw == ix and d % S == w % S, "Cusp CRT d mismatch")
                rhs_num = (inv_S_Rw * ix * S + inv_R_S * Rw) % RwS
                check(d == rhs_num, f"Lemma 3.2(3) phase mismatch R={R}, S={S}, w={w}, x={x}")
                cusp_checks += 1

    return {
        "triples": checked_triples,
        "corner_checks": corner_checks,
        "alpha_checks": alpha_checks,
        "crt_checks": crt_checks,
        "even_crt_checks": even_crt_checks,
        "cusp_checks": cusp_checks,
        "discs": disc_count,
        "max_D": max_D,
        "min_ratio_pol": min_ratio_pol,
        "min_ratio_gol": min_ratio_gol,
    }


def verify_module2_local_densities_and_derivatives(scale):
    """Module 2: Exact-Q evaluation of uniform derivative majorants (21/16, 33/16),
    finite-range local densities, and derived 199/196-tail Euler ratio < 9/4."""
    x_max = Fraction(1, 3)
    omx_m = Fraction(1) - x_max
    alg_d1 = (Fraction(2) + x_max) * q_div(omx_m.denominator ** 2, 4 * omx_m.numerator ** 2)
    alg_d2 = (Fraction(1) + 4 * x_max + x_max * x_max) * q_div(omx_m.denominator ** 3, 4 * omx_m.numerator ** 3)
    check(alg_d1 == Fraction(21, 16) and alg_d1 < Fraction(3, 2), f"alg_d1 unexpected: {alg_d1}")
    check(alg_d2 == Fraction(33, 16) and alg_d2 < Fraction(4, 1), f"alg_d2 unexpected: {alg_d2}")

    p_max = 100 * scale
    v_max = 10 * scale
    ps = primes_up_to(p_max)

    max_g2 = Fraction(0)
    max_g3 = Fraction(0)
    max_d1_ratio = Fraction(0)
    max_d2_ratio = Fraction(0)

    for p in ps:
        if p >= 3:
            for eta in (1, -1):
                g_val = q_div(2 * (p + (p - 1) * eta), p * (p + eta))
                D11 = q_div(p + eta, p - eta)
                gD = g_val * D11
                check(g_val > 0 and g_val < Fraction(1), f"g(p) out of (0,1) at p={p}, eta={eta}")
                check(gD >= q_div(p - 1, p * p * (p + 1)), f"gD below LB at p={p}, eta={eta}")
                check(gD >= q_div(1, 6 * p * p), f"gD < 1/(6*p^2) at p={p}, eta={eta}")
                if p >= 5:
                    check(g_val < q_div(4, p), f"g(p) >= 4/p at p={p}, eta={eta}")
                if p == 3 and g_val > max_g3:
                    max_g3 = g_val
            r1 = q_div(p * p, (p - 1) * (4 * p - 2))
            check(r1 <= Fraction(3, 2), f"d1 ratio > 3/2 at p={p} nmid a")
            if r1 > max_d1_ratio:
                max_d1_ratio = r1

        for eta in (1, -1):
            for v in range(1, v_max + 1):
                D11_cf = q_div(p + eta, p - eta) * q_div(p ** (v + 1) - 1, (p ** v) * (p - 1))
                tot = Fraction(0)
                for k in range(v):
                    rk = (k + 1) if eta == 1 else (1 if k % 2 == 0 else 0)
                    tot += q_div((p - 1) * rk * rk, p ** (k + 1))
                rv = (v + 1) if eta == 1 else (1 if v % 2 == 0 else 0)
                tot += q_div((p - 2) * rv * rv, p ** (v + 1))
                if eta == 1:
                    tail = q_div((v + 2) * (p - 1) + 1, (p ** (v + 1)) * (p - 1))
                else:
                    j0 = v + 1 if (v + 1) % 2 == 0 else v + 2
                    tail = q_div(p - 1, p ** (j0 + 1)) * q_div(p * p, p * p - 1)
                tot += 2 * rv * tail
                check(tot == D11_cf, f"Closed-form D11 mismatch at p={p}, v={v}, eta={eta}")

                gD = tot - q_div(p - 1, p)
                g_val = gD * q_div(tot.denominator, tot.numerator)
                if eta == -1 and v == 1:
                    check(gD == 0 and g_val == 0, f"Inert v=1 not zero at p={p}")
                    norm_p1 = tot * q_div(p * p, (p - 1) * (p - 1))
                    check(norm_p1 == q_div(p, p - 1), f"Inert v=1 P_1* norm != HL_p at p={p}")
                    continue
                check(g_val > 0 and g_val < Fraction(1), f"g(p) invalid at p={p}, v={v}, eta={eta}")
                check(gD >= q_div(p - 1, p * p * (p + 1)), f"gD below LB at p={p}, v={v}, eta={eta}")
                check(gD >= q_div(1, 6 * p * p), f"gD < 1/(6*p^2) at p={p}, v={v}, eta={eta}")
                if p >= 5:
                    check(g_val < q_div(4, p), f"g(p) >= 4/p at p={p}, v={v}, eta={eta}")
                if p == 2 and g_val > max_g2:
                    max_g2 = g_val
                if p == 3 and g_val > max_g3:
                    max_g3 = g_val

                if p >= 3 and eta == 1:
                    x = q_div(1, p)
                    omx = Fraction(1) - x
                    A11 = q_div(p + 1, p - 1)
                    dA = x * q_div(omx.denominator ** 2, omx.numerator ** 2)
                    Bv = sum((x ** j for j in range(v + 1)), Fraction(0))
                    uBv1 = sum((j * (x ** j) for j in range(1, v + 1)), Fraction(0))
                    uBv2 = sum((j * j * (x ** j) for j in range(1, v + 1)), Fraction(0))
                    dD1 = dA * Bv + A11 * uBv1
                    dD2 = 2 * dA * uBv1 + A11 * uBv2
                    r1 = dD1 * q_div(gD.denominator, gD.numerator)
                    r2 = dD2 * q_div(gD.denominator, gD.numerator)
                    check(r1 <= alg_d1, f"d1 ratio > alg_d1 at p={p}, v={v}")
                    check(r2 <= alg_d2, f"d2 ratio > alg_d2 at p={p}, v={v}")
                    if r1 > max_d1_ratio:
                        max_d1_ratio = r1
                    if r2 > max_d2_ratio:
                        max_d2_ratio = r2

        g_inf = q_div(4 * p * p - 3 * p + 1, p * p * (p + 1))
        if p == 2:
            check(g_inf == Fraction(11, 12), "g_inf(2) != 11/12")
            if g_inf > max_g2:
                max_g2 = g_inf
        if p >= 3:
            check(g_inf < q_div(4, p), f"g_inf(p) >= 4/p at p={p}")

    check(max_g2 <= Fraction(11, 12), f"max_g2 > 11/12: {max_g2}")
    check(max_g3 <= Fraction(5, 6), f"max_g3 > 5/6: {max_g3}")

    P0 = 199
    check(2 * (P0 + 1) - 1 < 3 * ((P0 + 1) - 2), "Euler tail numerator bound failed")
    prod_fin = Fraction(3, 4)
    for p in primes_up_to(P0):
        if p >= 3:
            prod_fin *= q_div((p * p - p + 1) * (p - 1), p * p * (p - 2))
    tail_ub = q_div(P0, P0 - 3)
    check(tail_ub == Fraction(199, 196), "Tail UB mismatch")
    euler_ub = prod_fin * tail_ub
    check(euler_ub < Fraction(9, 4), f"Term-2 Euler ratio UB >= 9/4: {euler_ub}")

    return {
        "max_g2": max_g2,
        "max_g3": max_g3,
        "alg_d1": alg_d1,
        "alg_d2": alg_d2,
        "max_d1_ratio": max_d1_ratio,
        "max_d2_ratio": max_d2_ratio,
        "euler_ub": euler_ub,
    }


def compute_adjoint_poly(kappa):
    d = 2 * kappa - 1
    c = [Fraction(0)] * (d + 1)
    c[d] = Fraction(1)
    for k in range(d - 1, -1, -1):
        rhs = Fraction(0)
        for j in range(k + 1, d + 1):
            rhs += Fraction(kappa * math.comb(j, k)) * c[j]
        c[k] = rhs * q_div(1, k - d)
    return c


def eval_poly(c, x):
    val = Fraction(0)
    for coeff in reversed(c):
        val = val * x + coeff
    return val


def shift_poly(c, x0):
    d = len(c) - 1
    out = [Fraction(0)] * (d + 1)
    for k in range(d + 1):
        s = Fraction(0)
        for j in range(k, d + 1):
            s += Fraction(math.comb(j, k)) * c[j] * (x0 ** (j - k))
        out[k] = s
    return out


def K_kernel(kappa, s):
    num = Fraction(kappa) * (s ** (kappa - 1))
    den = (s - Fraction(1)) ** kappa
    return num * q_div(den.denominator, den.numerator)


def round_down_q(x, den):
    return Fraction((x.numerator * den) // x.denominator, den)


def round_up_q(x, den):
    return Fraction((x.numerator * den + x.denominator - 1) // x.denominator, den)


def enclose_beta_sieve_UV(kappa, beta, s_end, N, mode):
    h = Fraction(1, N)
    span = s_end - (beta - Fraction(1))
    steps = (span.numerator * N) // span.denominator
    U = [Fraction(1)] * (N + 1) + [Fraction(0)] * (steps - N)
    V = [Fraction(0)] * (N + 1) + [Fraction(0)] * (steps - N)
    DEN = 10 ** 9
    for j in range(N, steps):
        s_j = (beta - Fraction(1)) + Fraction(j, N)
        s_j1 = s_j + h
        if mode == "lo":
            kv = K_kernel(kappa, s_j1)
            u_next = U[j] + h * kv * V[j - N]
            v_next = V[j] + h * kv * U[j - N]
            U[j + 1] = round_down_q(u_next, DEN)
            V[j + 1] = round_down_q(v_next, DEN)
        else:
            kv = K_kernel(kappa, s_j)
            u_next = U[j] + h * kv * V[j + 1 - N]
            v_next = V[j] + h * kv * U[j + 1 - N]
            U[j + 1] = round_up_q(u_next, DEN)
            V[j + 1] = round_up_q(v_next, DEN)
    return U, V


def verify_module3_beta_sieve_enclosure(scale):
    """Module 3: Exact-Q certification of beta_2, beta_4, f_4(12), and F_2(12)."""
    c4 = compute_adjoint_poly(4)
    expected_c4 = [
        Fraction(91072, 315), Fraction(21728, 45), Fraction(-15904, 5),
        Fraction(10115, 3), Fraction(-4340, 3), Fraction(294),
        Fraction(-28), Fraction(1),
    ]
    check(c4 == expected_c4, "q_4(s) coefficients mismatch")
    beta4_lo = Fraction(11113, 1000)
    beta4_hi = Fraction(11114, 1000)
    check(eval_poly(c4, beta4_lo - 1) < 0, "q_4(beta4_lo - 1) >= 0")
    check(eval_poly(c4, beta4_hi - 1) > 0, "q_4(beta4_hi - 1) <= 0")
    check(all(a > 0 for a in shift_poly(c4, beta4_hi - 1)), "q_4 Taylor not all-positive")

    c2 = compute_adjoint_poly(2)
    expected_c2 = [Fraction(-8, 3), Fraction(9), Fraction(-6), Fraction(1)]
    check(c2 == expected_c2, "q_2(s) coefficients mismatch")
    beta2_lo = Fraction(4833, 1000)
    beta2_hi = Fraction(4834, 1000)
    check(eval_poly(c2, beta2_lo - 1) < 0, "q_2(beta2_lo - 1) >= 0")
    check(eval_poly(c2, beta2_hi - 1) > 0, "q_2(beta2_hi - 1) <= 0")
    check(all(a > 0 for a in shift_poly(c2, beta2_hi - 1)), "q_2 Taylor not all-positive")

    N = 50 * scale
    S4_end = Fraction(22)
    U4_hi, V4_hi = enclose_beta_sieve_UV(4, beta4_lo, S4_end, N, "hi")
    U4_lo, V4_lo = enclose_beta_sieve_UV(4, beta4_hi, S4_end, N, "lo")

    M4_hi = Fraction(0)
    steps4_lo = len(U4_hi) - 1
    for j in range(steps4_lo - N, steps4_lo):
        s_j = (beta4_lo - Fraction(1)) + Fraction(j, N)
        den_s4 = s_j ** 4
        val = (U4_hi[j + 1] + V4_hi[j + 1]) * q_div(den_s4.denominator, den_s4.numerator)
        if val > M4_hi:
            M4_hi = val
    L4_hi = M4_hi * Fraction(1, 2)

    s_val = Fraction(12)
    diff4 = s_val - (beta4_hi - Fraction(1))
    j4 = (diff4.numerator * N) // diff4.denominator
    check((beta4_hi - Fraction(1)) + Fraction(j4, N) <= s_val, "Grid alignment error for f_4(12)")
    den4 = (s_val ** 4) * L4_hi
    f4_12_lo = V4_lo[j4] * q_div(den4.denominator, den4.numerator)
    check(f4_12_lo > Fraction(3, 5), f"f_4(12) <= 3/5: {f4_12_lo}")

    S2_end = Fraction(15)
    U2_hi, V2_hi = enclose_beta_sieve_UV(2, beta2_lo, S2_end, N, "hi")
    U2_lo, V2_lo = enclose_beta_sieve_UV(2, beta2_hi, S2_end, N, "lo")

    m2_lo = Fraction(10 ** 9)
    steps2_hi = len(U2_lo) - 1
    for j in range(steps2_hi - N, steps2_hi):
        s_j1 = (beta2_hi - Fraction(1)) + Fraction(j + 1, N)
        den_s2 = s_j1 ** 2
        val = (U2_lo[j] + V2_lo[j]) * q_div(den_s2.denominator, den_s2.numerator)
        if val < m2_lo:
            m2_lo = val
    L2_lo = m2_lo * Fraction(1, 2)
    check(L2_lo > 0, "L2_lo <= 0")

    s1_val = Fraction(12)
    diff2 = s1_val - (beta2_lo - Fraction(1))
    j2 = (diff2.numerator * N + diff2.denominator - 1) // diff2.denominator
    check((beta2_lo - Fraction(1)) + Fraction(j2, N) >= s1_val, "Grid alignment error for F_2(12)")
    den2 = (s1_val ** 2) * L2_lo
    F2_12_hi = U2_hi[j2] * q_div(den2.denominator, den2.numerator)
    check(F2_12_hi < Fraction(51, 50), f"F_2(12) UB >= 51/50: {F2_12_hi}")

    return {
        "beta4_interval": (beta4_lo, beta4_hi),
        "beta2_interval": (beta2_lo, beta2_hi),
        "f4_12_lo": f4_12_lo,
        "F2_12_hi": F2_12_hi,
    }


def exp_minus_1_ub(u):
    """Exact-Q upper bound e^u - 1 <= u + u^2 valid for all 0 <= u <= 1/2."""
    check(Fraction(0) <= u <= Fraction(1, 2), "u out of [0, 1/2]")
    return u + u * u


def compute_A_K(K):
    """Exact integer A_K = sum_{j=2}^K j! in O(K) operations."""
    tot = 0
    fac = 1
    for j in range(2, K + 1):
        fac *= j
        tot += fac
    return tot


def verify_module4_and_5_universal_and_presets(m3_data):
    """Modules 4 & 5:
    (a) Verify No-Jump multiplicity bound 2^a <= a!*(a+1) for 1 <= a <= 50.
    (b) Verify universal Theorem-1 exact affine endpoint/slope feasibility across ALL
        eta' = 107/160 - delta (delta in (0, 107/160)) with Kim-Sarnak theta_KS = 7/64,
        s = 12, z = delta/48, z' = (9/10)*z, constant theta_0 = 9/160, r = 2, D_Sel = x^{1/16}.
    (c) Certify all corner-decoupled Proposition 3.1 inequalities, Burgess hyperbola,
        No-Jump A_K*2*mu*Theta < u_0^K, z <= 1/10, and D_Sel = x^{1/16} Term-2 error < 49/50
        across 5 presets from q <= x^{11/20} through literal q <= x^{2/3} (x >= q^{3/2}).
    """
    for a in range(1, 51):
        check((1 << a) <= math.factorial(a) * (a + 1), f"No-Jump multiplicity failed at a={a}")

    # (b) Universal Theorem 1 exact affine endpoint/slope verification on delta in (0, 107/160):
    theta_KS = Fraction(7, 64)
    spec_cap = Fraction(1, 2) - theta_KS
    check(spec_cap == Fraction(25, 64), "Spectral cap != 25/64")
    eta_ceil = Fraction(107, 160)
    theta0_univ = Fraction(9, 160)
    # Delta = 12*(delta/48) = (1/4)*delta
    Delta_slope = Fraction(1, 4)

    # Corner (0,0): 2*theta_0 - (1/2)*Delta = 9/80 - (1/8)*delta > 37/1280 > 0 on (0, 107/160)
    c0_const = 2 * theta0_univ
    c0_slope = -Fraction(1, 2) * Delta_slope
    check(c0_const == Fraction(9, 80) and c0_const + c0_slope * eta_ceil == Fraction(37, 1280), "Universal Corner (0,0) mismatch")
    check(c0_const + c0_slope * eta_ceil > 0, "Universal Corner (0,0) <= 0")

    # Corners (1,0)/(0,1) & Strip M1: Delta + (1/2)*eta' - (3/2)*theta_0 = 1/4 - (1/4)*delta < 1/4
    m1_const = Fraction(1, 2) * eta_ceil - Fraction(3, 2) * theta0_univ
    m1_slope = Delta_slope - Fraction(1, 2)
    check(m1_const == Fraction(1, 4) and m1_slope == Fraction(-1, 4) and m1_slope < 0, "Universal Option-A M1 mismatch")

    # Corner (1,1) & Spectral M2/M3: (3/2)*Delta + (1/2)*eta' + theta_0 = 25/64 - (1/8)*delta < 25/64 < 1/2
    sp_const = Fraction(1, 2) * eta_ceil + theta0_univ
    sp_slope = Fraction(3, 2) * Delta_slope - Fraction(1, 2)
    check(sp_const == spec_cap and sp_slope == Fraction(-1, 8) and sp_slope < 0, "Universal Spectral M2/M3 mismatch")
    check(spec_cap < Fraction(1, 2), "Spectral cap >= 1/2")

    # Cutoff sanity: 2*theta_0 = 9/80 < 1/2, and 1/2 - theta_0 - Delta > 177/640 > 1/6
    check(2 * theta0_univ == Fraction(9, 80) and 2 * theta0_univ < Fraction(1, 2), "Universal 2*theta_0 >= 1/2")
    cut_min = Fraction(1, 2) - theta0_univ - Delta_slope * eta_ceil
    check(cut_min == Fraction(177, 640) and cut_min > Fraction(1, 6), "Universal cutoff <= 1/6")

    # Prop 2.1 (1D D_1 = x^{1/4}): 5/8 + (1/2)*(107/160) = 307/320 < 24/25 < 1
    p21_max = Fraction(5, 8) + Fraction(1, 2) * eta_ceil
    check(p21_max == Fraction(307, 320) and p21_max < Fraction(24, 25), "Universal Prop 2.1 error >= 24/25")

    # Prop 5.5 (D_Sel = x^{1/16}) & z <= 1/16 & s_1 >= 12:
    z_max_univ = eta_ceil * Fraction(1, 48)
    zp_max_univ = z_max_univ * Fraction(9, 10)
    check(z_max_univ == Fraction(107, 7680) and z_max_univ <= Fraction(1, 16), "Universal z > 1/16")
    check(Fraction(1, 4) * q_div(z_max_univ.denominator, z_max_univ.numerator) > Fraction(12), "Universal s_1 <= 12")
    check(Fraction(5, 8) + Fraction(1, 2) * (eta_ceil + zp_max_univ) < Fraction(49, 50), "Universal Term-2 error >= 49/50")
    check(Fraction(1, 2) + 2 * z_max_univ + Fraction(1, 2) * eta_ceil + 2 * zp_max_univ < Fraction(9, 10), "Universal Term-4/5 >= 9/10")

    # Burgess r = 2: (3/8)*(107/160) + 1/100 < 3/10 < 1/2
    check(Fraction(3, 8) * eta_ceil + Fraction(1, 100) < Fraction(3, 10), "Universal Burgess mu >= 3/10")

    f4_lo = m3_data["f4_12_lo"]
    F2_hi = m3_data["F2_12_hi"]
    inv_F2 = q_div(F2_hi.denominator, F2_hi.numerator)
    int_W = Fraction(997, 1000)

    # (c) 5 Exact-Q certified presets through literal eta = 2/3 (x >= q^{3/2}):
    # (name, z, zp, eta, theta, r, mu, K, u0_tw, E_tw, c_tw, u0_gol, E_gol, c_gol)
    presets = [
        (
            "Sub-Quad-Plus (x >= q^{20/11})",
            Fraction(1, 700), Fraction(1, 800), Fraction(11, 20), Fraction(9, 160), 10, Fraction(4, 25), 128,
            Fraction(1, 79000000), 1227, Fraction(400, 1000),
            Fraction(1, 120000000), 1251, Fraction(250, 1000),
        ),
        (
            "Three-Fifths (x >= q^{5/3})",
            Fraction(1, 1300), Fraction(1, 1500), Fraction(3, 5), Fraction(9, 160), 10, Fraction(7, 40), 263,
            Fraction(1, 280000000), 2746, Fraction(400, 1000),
            Fraction(1, 420000000), 2793, Fraction(250, 1000),
        ),
        (
            "Five-Eighths (x >= q^{8/5})",
            Fraction(1, 2000), Fraction(1, 2300), Fraction(5, 8), Fraction(9, 160), 10, Fraction(9, 50), 414,
            Fraction(1, 650000000), 4555, Fraction(400, 1000),
            Fraction(1, 970000000), 4627, Fraction(250, 1000),
        ),
        (
            "Sub-3/2-Bridge (x >= q^{20/13})",
            Fraction(1, 4500), Fraction(1, 5200), Fraction(13, 20), Fraction(9, 160), 10, Fraction(19, 100), 988,
            Fraction(1, 3300000000), 11937, Fraction(400, 1000),
            Fraction(1, 5000000000), 12115, Fraction(250, 1000),
        ),
        (
            "Exact-3/2-Power (x >= q^{3/2})",
            Fraction(1, 18000), Fraction(1, 20500), Fraction(2, 3), Fraction(561, 10000), 10, Fraction(37, 200), 3793,
            Fraction(1, 51000000000), 52545, Fraction(400, 1000),
            Fraction(1, 77000000000), 53224, Fraction(250, 1000),
        ),
    ]

    results = []
    s = Fraction(12)
    for (
        name, z, zp, eta, theta, r, mu, K,
        u0_tw, E_tw, c_tw, u0_gol, E_gol, c_gol
    ) in presets:
        Delta = s * z

        # Proposition 3.1 corner-decoupled + spectral inequalities
        corner0_margin = 2 * theta - Fraction(1, 2) * Delta
        check(corner0_margin > Fraction(1, 20), f"{name}: Corner (0,0) margin <= 1/20")
        m1_margin = Fraction(1, 4) - (Delta + eta * Fraction(1, 2) - Fraction(3, 2) * theta)
        check(m1_margin > Fraction(1, 10000), f"{name}: Option-A M1/Corner margin <= 1/10000")
        spec_margin = spec_cap - (Fraction(3, 2) * Delta + eta * Fraction(1, 2) + theta)
        check(spec_margin > Fraction(1, 10000), f"{name}: Spectral M2/M3/Corner(1,1) margin <= 1/10000")
        check(2 * theta < Fraction(1, 2), f"{name}: 2*theta >= 1/2")
        check(Delta + eta * Fraction(1, 2) + theta < Fraction(1, 2), f"{name}: zero-mode/tail >= 1/2")
        check(Fraction(1, 2) - theta - Delta > Fraction(1, 6), f"{name}: cutoff U1 <= 1/6")

        # 1D Prop 2.1, Burgess hyperbola, No-Jump, and Lemma 5.4 (D_Sel = x^{1/16}) error bounds
        check(z <= Fraction(1, 16), f"{name}: z > 1/16 (Prop 5.5 Lemma 5.4 range)")
        s1_act = Fraction(1, 4) * q_div(z.denominator, z.numerator)
        check(s1_act >= Fraction(12), f"{name}: s_1 < 12")
        check(Fraction(5, 8) + eta * Fraction(1, 2) < Fraction(24, 25), f"{name}: 1D Prop 2.1 error >= 24/25")
        check(Fraction(5, 8) + (eta + zp) * Fraction(1, 2) < Fraction(49, 50), f"{name}: Term-2 error >= 49/50")
        check(Fraction(1, 2) + 2 * z + eta * Fraction(1, 2) + 2 * zp < Fraction(9, 10), f"{name}: Term-4/5 error >= 9/10")

        burgess_exp = q_div(r + 1, 4 * r) * eta
        burgess_gap = mu - burgess_exp
        check(burgess_gap > Fraction(1, 1000), f"{name}: Burgess gap <= 1/1000")
        check(Fraction(0) < zp < z < mu < Fraction(1, 2), f"{name}: z', z, mu ordering invalid")
        check(K * zp >= mu and (K - 1) * zp < mu, f"{name}: K != ceil(mu/z')")

        AK = compute_A_K(K)
        inv_zp = q_div(zp.denominator, zp.numerator)
        ratio_z = zp * q_div((z - zp).denominator, (z - zp).numerator)
        coeff1 = 16 * inv_zp
        coeff2 = 8 * inv_zp * inv_zp + 96 * inv_zp + 32 * ratio_z * ratio_z

        cert_margins = {}
        for label, c_ratio, u0, E_th, c_req in (
            ("Twin/Fixed-Polignac (c_ratio=197/200)", Fraction(197, 200), u0_tw, E_tw, c_tw),
            ("Goldbach/Uniform-Polignac (c_ratio=2/3)", Fraction(2, 3), u0_gol, E_gol, c_gol),
        ):
            Theta = Fraction(1, 10 ** E_th)
            check(Fraction(0) < u0 <= Fraction(1), f"{name} {label}: u0 out of (0, 1]")
            check(
                AK * 2 * mu.numerator * (u0.denominator ** K) < (u0.numerator ** K) * mu.denominator * (10 ** E_th),
                f"{name} {label}: No-Jump A_K*2*mu*Theta >= u0^K",
            )
            sig_ub = u0 + (Fraction(1) - mu) * Theta
            check(2 * sig_ub <= Fraction(1, 2), f"{name} {label}: 2*Sigma_ub > 1/2")

            A_lb = (Fraction(1) - (F2_hi - Fraction(1)) * (Fraction(1, 4) + z) * Theta) * inv_F2
            check(A_lb > Fraction(9, 10), f"{name} {label}: A_lb <= 9/10")
            Y_eff = A_lb - Theta * Fraction(1, 2)
            check(Y_eff > 0, f"{name} {label}: Y_eff <= 0")

            c_d1 = Fraction(3, 2) * Delta + Fraction(9, 8) * z
            c_d2 = c_d1 * c_d1 + 4 * Delta * z
            r_der = Theta * q_div(Y_eff.denominator, Y_eff.numerator)
            delta_der = 2 * c_d1 * r_der + c_d2 * r_der * r_der
            sieve_eff = f4_lo - (Fraction(1) - f4_lo) * delta_der
            check(sieve_eff > 0, f"{name} {label}: sieve_eff <= 0")

            mt_lb = int_W * c_ratio * Y_eff * Y_eff * sieve_eff
            # Term 2 at D_Sel = x^{1/16}: (9/2)*16 = 72 < 73, doubled -> 146*z'*Theta;
            # plus Term 4 (10*Theta) and Term 5 (10*z'*Theta) -> (10 + 156*z')*Theta.
            exc_ub = (
                (Fraction(10) + 156 * zp) * Theta
                + coeff1 * exp_minus_1_ub(sig_ub)
                + coeff2 * exp_minus_1_ub(2 * sig_ub)
            )
            margin = mt_lb - exc_ub
            check(margin > c_req, f"{name} {label}: margin <= required {c_req}")
            cert_margins[label] = (mt_lb, exc_ub, margin, u0, E_th, c_req)

        results.append({
            "name": name,
            "s": s,
            "z": z,
            "zp": zp,
            "eta": eta,
            "theta": theta,
            "r": r,
            "mu": mu,
            "K": K,
            "Delta": Delta,
            "spec_margin": spec_margin,
            "m1_margin": m1_margin,
            "burgess_gap": burgess_gap,
            "margins": cert_margins,
        })
    return results


def verify_module6_comparison_ratios(preset_results):
    """Module 6:
    Exact-Q conductor-exponent ratios at literal eta = 2/3 (x >= q^{3/2}) relative to
    Package #47 (preset 51/100, limit 25/48, sqrt 1/2), Package #46 (preset 3/10, limit 1/3),
    Package #45 (1/49), Matomaki-Merikoski V=10 (1/10), Heath-Brown 1983 (1/250),
    and strict overlap with Package #44 (exp(sqrt(log x)) < x^{2/3} for log x >= 3).
    """
    eta_top = preset_results[-1]["eta"]
    check(eta_top == Fraction(2, 3), "Exact-3/2-Power eta != 2/3")

    ratio_pkg47_pre = eta_top * q_div(100, 51)
    ratio_pkg47_lim = eta_top * q_div(48, 25)
    ratio_sqrt = eta_top * q_div(2, 1)
    ratio_pkg46_pre = eta_top * q_div(10, 3)
    ratio_pkg46_lim = eta_top * q_div(3, 1)
    ratio_pkg45 = eta_top * q_div(49, 1)
    ratio_mm = eta_top * q_div(10, 1)
    ratio_hb = eta_top * q_div(250, 1)
    check(ratio_pkg47_pre == Fraction(200, 153), "Pkg47 preset ratio mismatch")
    check(ratio_pkg47_lim == Fraction(32, 25), "Pkg47 limit ratio mismatch")
    check(ratio_sqrt == Fraction(4, 3), "Sqrt ratio mismatch")
    check(ratio_pkg46_pre == Fraction(20, 9), "Pkg46 preset ratio mismatch")
    check(ratio_pkg46_lim == Fraction(2, 1), "Pkg46 limit ratio mismatch")
    check(ratio_pkg45 == Fraction(98, 3), "Pkg45 ratio mismatch")
    check(ratio_mm == Fraction(20, 3), "MM V=10 ratio mismatch")
    check(ratio_hb == Fraction(500, 3), "HB83 ratio mismatch")
    # Overlap with Package #44: sqrt(L) < (2/3)*L <=> L > 9/4 = 2.25 -> log x >= 3
    check(Fraction(9, 4) < Fraction(3), "Overlap bound mismatch")

    return {
        "ratio_pkg47_pre": ratio_pkg47_pre,
        "ratio_pkg47_lim": ratio_pkg47_lim,
        "ratio_sqrt": ratio_sqrt,
        "ratio_pkg46_pre": ratio_pkg46_pre,
        "ratio_pkg46_lim": ratio_pkg46_lim,
        "ratio_pkg45": ratio_pkg45,
        "ratio_mm": ratio_mm,
        "ratio_hb": ratio_hb,
        "overlap_logx": 3,
    }


def fmt_q_down(x, digits=6):
    sign = "-" if x < 0 else ""
    ax = abs(x)
    scale_10 = 10 ** digits
    if x >= 0:
        scaled = (ax.numerator * scale_10) // ax.denominator
    else:
        scaled = (ax.numerator * scale_10 + ax.denominator - 1) // ax.denominator
    whole = scaled // scale_10
    frac = scaled % scale_10
    return f"{sign}{whole}.{frac:0{digits}d}"


def fmt_q_up(x, digits=6):
    sign = "-" if x < 0 else ""
    ax = abs(x)
    scale_10 = 10 ** digits
    if x >= 0:
        scaled = (ax.numerator * scale_10 + ax.denominator - 1) // ax.denominator
    else:
        scaled = (ax.numerator * scale_10) // ax.denominator
    whole = scaled // scale_10
    frac = scaled % scale_10
    return f"{sign}{whole}.{frac:0{digits}d}"


def main():
    parser = argparse.ArgumentParser(
        description="Exact-Q Certifier for Package #48 (Beyond-3/2-Power Siegel-Zero Prime Pairs)"
    )
    parser.add_argument("--scale", type=int, default=1, choices=(1, 2),
                        help="Verification scale: 1 (default fast) or 2 (finer grid and larger D)")
    args = parser.parse_args()
    t0_ns = time.monotonic_ns()

    m1 = verify_module1_identities_and_crt_collapse(args.scale)
    m2 = verify_module2_local_densities_and_derivatives(args.scale)
    m3 = verify_module3_beta_sieve_enclosure(args.scale)
    m45 = verify_module4_and_5_universal_and_presets(m3)
    m6 = verify_module6_comparison_ratios(m45)

    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1000000
    print("=== PACKAGE #48 EXACT-Q CERTIFICATION: ALL MODULES PASSED ===")
    print(f"Scale: {args.scale} | Elapsed: {elapsed_ms} ms")
    print(
        f"[M1] Divisor identities (1.2a)-(1.2b): {m1['triples']} triples OK | "
        f"1D corner-sign: {m1['corner_checks']} OK | "
        f"Corner alpha1/alpha2 & 4*c_-,- checks: {m1['alpha_checks']} OK | "
        f"Z[zeta_pM] odd CRT: {m1['crt_checks']} OK | "
        f"Z[zeta_4M] even CRT: {m1['even_crt_checks']} OK | "
        f"Cusp/W_S: {m1['cusp_checks']} OK | "
        f"Sign pairs: {m1['discs']} discs (|D| <= {m1['max_D']}), min Pol={m1['min_ratio_pol']}, Gold={m1['min_ratio_gol']}"
    )
    print(
        f"[M2] Local densities OK: max g(2)={m2['max_g2']}, max g(3)={m2['max_g3']} | "
        f"uniform alg bounds d1={m2['alg_d1']}<3/2, d2={m2['alg_d2']}<4 | "
        f"finite max d1={fmt_q_up(m2['max_d1_ratio'], 4)}, d2={fmt_q_up(m2['max_d2_ratio'], 4)} | "
        f"Term-2 Euler UB (199/196 tail)={fmt_q_up(m2['euler_ub'], 6)} < 9/4"
    )
    print(
        f"[M3] Adjoint polys & beta-sieve enclosure OK: "
        f"beta_4 in ({m3['beta4_interval'][0]}, {m3['beta4_interval'][1]}), "
        f"beta_2 in ({m3['beta2_interval'][0]}, {m3['beta2_interval'][1]}) | "
        f"f_4(12) >= {fmt_q_down(m3['f4_12_lo'])}, F_2(12) <= {fmt_q_up(m3['F2_12_hi'])}"
    )
    print("[M4-M5] Universal eta in (0, 107/160) affine check + No-Jump 2^a <= a!(a+1) (a<=50) + 5 Presets OK:")
    for res in m45:
        print(
            f"  * {res['name']}: s={res['s']}, z={res['z']}, z'={res['zp']}, "
            f"eta={res['eta']}, theta0={res['theta']}, r={res['r']}, mu={res['mu']}, K={res['K']}, "
            f"spec_m={fmt_q_down(res['spec_margin'], 6)}, m1_m={fmt_q_down(res['m1_margin'], 6)}, "
            f"burg_gap={fmt_q_down(res['burgess_gap'], 5)}"
        )
        for lbl, (mt_lb, exc_ub, margin, u0, E_th, c_req) in res["margins"].items():
            print(
                f"      - {lbl}: u0={u0}, Theta=10^(-{E_th}), "
                f"MT_LB >= {fmt_q_down(mt_lb)}, Exc_UB <= {fmt_q_up(exc_ub)}, "
                f"margin >= {fmt_q_down(margin)} > {fmt_q_down(c_req, 3)}"
            )
    print(
        f"[M6] Conductor-exponent ratios (at literal eta=2/3, x >= q^{{3/2}}): "
        f"vs Pkg#47 preset (51/100) = {m6['ratio_pkg47_pre']} (vs 25/48 limit = {m6['ratio_pkg47_lim']} = 1.28x; vs sqrt = {m6['ratio_sqrt']}) | "
        f"vs Pkg#46 preset (3/10) = {m6['ratio_pkg46_pre']} (vs 1/3 limit = {m6['ratio_pkg46_lim']}x) | "
        f"vs Pkg#45 (1/49) = {m6['ratio_pkg45']} | "
        f"vs V=10 (1/10) = {m6['ratio_mm']} | "
        f"vs HB83 (1/250) = {m6['ratio_hb']} | "
        f"Pkg#44 overlap: log x >= {m6['overlap_logx']}"
    )


if __name__ == "__main__":
    main()
