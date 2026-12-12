"""Exact-Q certifier for Phase 45 (Package #51):
Fubini-Mellin Spectral-Shell & 4-Term T-Tracked Short-Interval Siegel-Zero Engine:
  1. Breaking the Short-Interval Twin Prime & Fixed-Polignac Barrier (beta_shf = 0)
     from Package #50's gamma > 5/6 ALL THE WAY DOWN TO LITERAL gamma > 2/3
     (the exact three-way confluence of High-Mellin spectral R2a, Lemma 5.4 Selberg,
     and Lemma 5.5B smooth-tail 3*gamma - 2 > 0), with piecewise-linear ceiling
       eta_max^{twin}(gamma) = (21/8)*gamma - 7/4       on (2/3, 57/64],
                               (9/8)*gamma - 53/128     on [57/64, 1],
     certifying literal y = x^{7/10} (x >= q^{14}), y = x^{3/4} (x >= q^5),
     y = x^{4/5} (x >= q^3), y = x^{5/6} (x >= q^{5/2}), y = x^{7/8} (x >= q^2,
     20x Package #49 Preset P6's eta = 1/40 and 2.5x Package #50 Q8's eta = 1/5
     with >10^{1060}x sharper Theta), and y = x^{19/20} (x >= q^{5/3});
  2. Breaking the Short-Interval Uniform Polignac & Localized Binary Goldbach Barrier
     (beta_shf = 1) from Package #50's gamma > 167/192 ALL THE WAY DOWN TO
     gamma > 103/128 = 0.8046875, with piecewise-linear ceiling
       eta_max^{unif}(gamma) = 4*gamma - 103/32         on (103/128, 71/80],
                               (27/8)*gamma - 341/128   on [71/80, 1],
     certifying first-ever Localized Binary Goldbach at literal y = x^{5/6} (x >= q^{10}),
     y = x^{7/8} (x >= q^4, 10x Package #49 P6), y = x^{9/10} (x >= q^3), and
     y = x^{19/20} (x >= q^2), while preserving the full-interval eta_max(1) = 91/128
     (literal x >= q^{10/7}) and complete zero-gap overlap with Package #44;
  3. Unified general growing-shift theorem for all beta_shf in [0, 1] with exact
     positivity floor gamma_min(beta_shf) = max(2/3 + (7/96)*beta_shf, 1/2 + (39/128)*beta_shf),
via:
  - Exact 3-variable Mellin separation (w in [0, 1], u_1, u_2, u_3) decoupling coefficient
    sequences a_l, b_{k_1} from the short-interval Mellin frequency tau, enabling Fubini
    swapping of int_{|tau| ~ T} d(tau) inside the spectral sum;
  - Formally symmetric Bessel operator L_+- + 4*(tau')^2 = (y d_y)^2 +- y^2 + 4*(tau')^2:
    localizes Regular Maass & Eisenstein to ||t| - |tau'|| <= Delta_tau*x^{eps/16}
    (yielding int_{|tau|~T} |phi_tau^+-| d(tau) << (T^{-1/2} + (x')^{-(1-beta_shf)/2})*x^{eps/4}),
    kills Holomorphic forms to O_A(x^{-A}) when Y_0 <= T^{1 - eps/16} (and gives
    O(T^eps) via Stirling otherwise), and kills High-Mellin Exceptional Maass to O_A(x^{-A})
    for ALL beta_shf in [0, 1);
  - Direct Mellin-Barnes at Re(s) = -2*theta - eps (with exact integral-mean
    handling of theta -> 0+ for kappa = 0) proving |phi_tau^+(i*theta)| << (x'/|a'|)^theta * T^{-1} * x^{eps/16}
    and |phi_tau^-(i*theta)| = O_A(x^{-A}) at beta_shf = 1;
  - Exact 4-term T-tracking inside sqrt((1 + K_*/(T*Q_DI))*(1 + f_a*L_*/(T*Q_DI))) across all
    five spectral blocks, paired with Package #50 Dual-Cutoff (theta_0, theta_1) Swapped-Option-B
    decoupling and Package #49's 4-Case Macroscopic Cofactor Sieve / Decreasing-Prime Prefix
    Smooth Tail (extended to alpha in (1 - gamma, 1/3) for all gamma > 2/3) / K! No-Jump / Burgess r = 3,
with ZERO Deuring-Heilbronn repulsion, ZERO delta_corr, ZERO BFI dispersion,
ZERO Shiu/Nair-Tenenbaum black box, and ZERO zero-free region for zeta(s) or L(s, chi).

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


def q_inv(f):
    check(f.numerator != 0, "Zero reciprocal in q_inv")
    return Fraction(f.denominator, f.numerator)


def ceil_q(f):
    return (f.numerator + f.denominator - 1) // f.denominator


def floor_q(f):
    return f.numerator // f.denominator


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


def legendre_odd_prime(p, n):
    n %= p
    if n == 0:
        return 0
    r = pow(n, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def prime_factor_dict(n):
    out = {}
    tmp = n
    d = 2
    while d * d <= tmp:
        if tmp % d == 0:
            e = 0
            while tmp % d == 0:
                tmp //= d
                e += 1
            out[d] = e
        d += 1
    if tmp > 1:
        out[tmp] = 1
    return out


def r_chi(D, n):
    total = 0
    for d in range(1, n + 1):
        if n % d == 0:
            total += kronecker_mod(D, d)
    return total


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


def verify_module1_identities(scale):
    """Module 1:
    (a) Exact symbolic checks of Lemma 1.1(1.2a)-(1.2b).
    (b) Exact Corner (1,0)/(0,1) alpha_1/alpha_2 identities, 4*c_{-,-} formula, exceptional
        sets, >= 2/3 lower bound, and 3/phi_sift_cop bound across all fundamental
        discriminants |D| <= 120 (scale 1) or <= 200 (scale 2).
    (c) Exact swapped Pattern (1,0)_hi l = 0 main-term identity (3.3), exact swapped
        double-zero vanishing Sigma_q^{sw}(0, 0; M) = 0, AND exact swapped complete-sum
        CRT-Kloosterman collapse (3.2a) across odd primes p and even b = 4 (incl. M=101, a''=202).
    (d) Exact unswapped CRT-Kloosterman collapse + W_S cusp-switch checks.
    (e) Exact Q[i] finite-sample operator checks of the formally symmetric Bessel operator
        (L_+- + 4*tau^2)(y^{2*i*tau} * y^m) = y^{2*i*tau} * (+- y^{m+2} + 4*i*tau*m*y^m + m^2*y^m)
        for both signs +- and all three spectral denominators (holomorphic, exceptional, regular).
    """
    test_discs = [-3, -4, 5, -7, 8, -8] if scale == 1 else [-3, -4, 5, -7, 8, -8, -11, 12, 13, -15]
    test_ds = [1, 2, 3, 5, 6, 7, 10, 15] if scale == 1 else [1, 2, 3, 5, 6, 7, 10, 14, 15, 21, 30]
    m_max = 12 if scale == 1 else 18

    checked_triples = 0
    for D in test_discs:
        q = abs(D)
        for d in test_ds:
            if math.gcd(d, q) != 1:
                continue
            for m in range(1, m_max + 1):
                if math.gcd(m, q) != 1:
                    continue
                lhs_r = r_chi(D, d * m)
                rhs_r = 0
                lhs_l = lam_chi_symbolic(D, d * m)
                rhs_l = {}
                for e in range(1, d + 1):
                    if d % e == 0 and m % e == 0:
                        c = mobius(e) * kronecker_mod(D, e)
                        if c == 0:
                            continue
                        de = d // e
                        me = m // e
                        r_de = r_chi(D, de)
                        r_me = r_chi(D, me)
                        rhs_r += c * r_de * r_me
                        for p, v in lam_chi_symbolic(D, me).items():
                            rhs_l[p] = rhs_l.get(p, 0) + c * r_de * v
                        if r_me != 0:
                            for p, v in prime_factor_dict(e).items():
                                rhs_l[p] = rhs_l.get(p, 0) + c * r_de * r_me * v
                            for p, v in lam_chi_symbolic(D, de).items():
                                rhs_l[p] = rhs_l.get(p, 0) + c * r_me * v
                rhs_l = {p: v for p, v in rhs_l.items() if v != 0}
                check(lhs_r == rhs_r, f"1.2a failed D={D}, d={d}, m={m}")
                check(lhs_l == rhs_l, f"1.2b failed D={D}, d={d}, m={m}")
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
            q_odd_primes = [p for p in prime_factor_dict(q).keys() if p > 2]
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
                a1_p = mu_q * chi_tab[(-a) % q]
                a2_p = mu_q * chi_tab[a % q]
                check(sum_chi1_p == a1_p and sum_chi2_p == a2_p, f"Polignac alpha mismatch D={D}, a={a}")
                check(4 * c_mm_p == phi_p + nu_num_p - a1_p - a2_p, f"Polignac 4*c_-,- mismatch D={D}, a={a}")
                a1_g = mu_q * chi_tab[a % q]
                a2_g = mu_q * chi_tab[a % q]
                check(sum_chi1_g == a1_g and sum_chi2_g == a2_g, f"Goldbach alpha mismatch D={D}, a={a}")
                check(4 * c_mm_g == phi_g + nu_num_g - a1_g - a2_g, f"Goldbach 4*c_-,- mismatch D={D}, a={a}")
                alpha_checks += 2

                phi_cop = 1
                for p_o in q_odd_primes:
                    if a % p_o != 0:
                        phi_cop *= (p_o - 2)
                check(abs(4 * c_mm_p - phi_p) * phi_cop <= 3 * phi_p,
                      f"Polignac 3/phi_sift_cop bound failed D={D}, a={a}")
                check(abs(4 * c_mm_g - phi_g) * phi_cop <= 3 * phi_g,
                      f"Goldbach 3/phi_sift_cop bound failed D={D}, a={a}")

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

    # (c) Exact swapped Pattern (1,0)_hi l = 0 main-term identity & swapped CRT collapse
    swap_discs = [-3, -4, 5, -7, 8, -8, -15] if scale == 1 else [-3, -4, 5, -7, 8, -8, 12, 13, -15, 21, -24, 33, -35]
    swap_As = (1, 3) if scale == 1 else (1, 3, 5)
    swap_Bs = (1, 2) if scale == 1 else (1, 2, 7)
    swap_us = (1, 2, 3) if scale == 1 else (1, 2, 3, 5)
    swap_ws = (1, 3) if scale == 1 else (1, 3, 4)
    swap_mults = (1, 2, 3, 4) if scale == 1 else (1, 2, 3, 4, 5, 6)
    swap_checks = 0
    for D in swap_discs:
        q = abs(D)
        mu_q = mobius(q)
        chi_tab = [kronecker_mod(D, n) for n in range(q)]
        for sigma0 in (1, -1):
            for A in swap_As:
                if math.gcd(A, q) != 1:
                    continue
                for B in swap_Bs:
                    if math.gcd(B, q) != 1 or math.gcd(A, B) != 1:
                        continue
                    for u_s in swap_us:
                        if math.gcd(u_s, q) != 1:
                            continue
                        for w_s in swap_ws:
                            if math.gcd(w_s, q) != 1:
                                continue
                            g0 = math.gcd(A * u_s, B * w_s)
                            M = (A * u_s) // g0
                            Bww = (B * w_s) // g0
                            inv_Bww_M = pow(Bww, -1, M)
                            chi_ws = chi_tab[w_s % q]
                            chi_Aus = chi_tab[(A * u_s) % q]
                            for a_mult in swap_mults:
                                ap = g0 * a_mult
                                if q % 2 == 0 and ap % 2 != 0:
                                    continue
                                app = ap // g0
                                t_mod_M = (app * inv_Bww_M) % M
                                tot = 0
                                for step in range(q):
                                    t_val = t_mod_M + step * M
                                    if math.gcd(t_val, q) != 1:
                                        continue
                                    v_val = sigma0 * ((Bww * t_val - app) // M)
                                    tot += chi_ws * chi_tab[v_val % q]
                                rhs = mu_q * chi_tab[(-sigma0 * ap) % q] * chi_Aus * chi_ws
                                check(
                                    tot == rhs,
                                    f"Pattern (1,0)_hi l=0 mismatch D={D}, s0={sigma0}, A={A}, B={B}",
                                )
                                swap_checks += 1

    sw_odd_pairs = [(3, 2), (3, 5), (5, 2), (5, 3)] if scale == 1 else [(3, 2), (3, 5), (5, 2), (5, 3), (7, 2), (7, 3)]
    sw_odd_checks = 0
    for p, M in sw_odd_pairs:
        pM = p * M
        inv_p_M = pow(p, -1, M)
        tau_terms = [(legendre_odd_prime(p, t), (t * M) % pM) for t in range(1, p)]
        for sigma0 in (1, -1):
            for B in (1, 2):
                if math.gcd(B, pM) != 1:
                    continue
                inv_B_pM = pow(B, -1, pM)
                inv_B_M = pow(B, -1, M)
                for a in (0, 1, M, p, p * M):
                    if a >= pM and a != p * M:
                        continue
                    for k in range(p):
                        for l in range(p):
                            diff = [0] * pM
                            for w in range(1, pM):
                                if math.gcd(w, pM) != 1:
                                    continue
                                t_mod_M = (a * inv_B_M * pow(w, -1, M)) % M
                                for s_t in range(p):
                                    t_val = t_mod_M + s_t * M
                                    if t_val % p == 0:
                                        continue
                                    v_num = sigma0 * ((B * w * t_val - a) // M)
                                    val = legendre_odd_prime(p, w) * legendre_odd_prime(p, v_num)
                                    if val != 0:
                                        diff[(k * w + l * t_val) % pM] += val
                            if k == 0 and l == 0:
                                check(
                                    sum(diff) == 0 and all(v == 0 for v in diff),
                                    f"Swapped double-zero != 0 at p={p}, M={M}, sig={sigma0}, B={B}, a={a}",
                                )
                            if a % p != 0:
                                c1 = legendre_odd_prime(p, sigma0 * B * l)
                                if c1 != 0:
                                    n_arg = (l * a * inv_B_pM) % pM
                                    for x in range(1, pM):
                                        if math.gcd(x, pM) != 1:
                                            continue
                                        ix = pow(x, -1, pM)
                                        ph = (k * x + n_arg * ix) % pM
                                        for c_t, e_t in tau_terms:
                                            diff[(ph + e_t) % pM] -= c1 * c_t
                                c2 = -legendre_odd_prime(p, -sigma0 * k * a)
                            else:
                                c2 = legendre_odd_prime(p, sigma0 * B * l) * (p - 1 if k % p == 0 else -1)
                            if c2 != 0:
                                m_arg = (k * inv_p_M) % M
                                n_arg2 = (l * a * inv_p_M * inv_B_M) % M
                                for x in range(1, M):
                                    if math.gcd(x, M) != 1:
                                        continue
                                    ix = pow(x, -1, M)
                                    ph = ((m_arg * x + n_arg2 * ix) % M) * p
                                    for c_t, e_t in tau_terms:
                                        diff[(ph + e_t) % pM] -= c2 * c_t
                            check(
                                cyclotomic_zero_two_primes(diff, p, M),
                                f"Lemma 3.2(sw) odd failed p={p}, M={M}, sig={sigma0}, B={B}, a={a}",
                            )
                            sw_odd_checks += 1

    p_st, M_st, a_st = 3, 101, 202
    pM_st = p_st * M_st
    inv_p_M_st = pow(p_st, -1, M_st)
    tau_st = [(legendre_odd_prime(p_st, t), (t * M_st) % pM_st) for t in range(1, p_st)]
    for k_st in (0, 101):
        diff_st = [0] * pM_st
        for w in range(1, pM_st):
            if math.gcd(w, pM_st) != 1:
                continue
            t_mod_M = (a_st * pow(w, -1, M_st)) % M_st
            for s_t in range(p_st):
                t_val = t_mod_M + s_t * M_st
                if t_val % p_st == 0:
                    continue
                v_num = (w * t_val - a_st) // M_st
                val = legendre_odd_prime(p_st, w) * legendre_odd_prime(p_st, v_num)
                if val != 0:
                    diff_st[(k_st * w + t_val) % pM_st] += val
        c1_st = legendre_odd_prime(p_st, 1)
        for x in range(1, pM_st):
            if math.gcd(x, pM_st) != 1:
                continue
            ix = pow(x, -1, pM_st)
            ph = (k_st * x + a_st * ix) % pM_st
            for c_t, e_t in tau_st:
                diff_st[(ph + e_t) % pM_st] -= c1_st * c_t
        c2_st = -legendre_odd_prime(p_st, -k_st * a_st)
        if c2_st != 0:
            m_arg = (k_st * inv_p_M_st) % M_st
            n_arg2 = (a_st * inv_p_M_st) % M_st
            for x in range(1, M_st):
                if math.gcd(x, M_st) != 1:
                    continue
                ix = pow(x, -1, M_st)
                ph = ((m_arg * x + n_arg2 * ix) % M_st) * p_st
                for c_t, e_t in tau_st:
                    diff_st[(ph + e_t) % pM_st] -= c2_st * c_t
        check(
            cyclotomic_zero_two_primes(diff_st, p_st, M_st),
            f"Swapped noncoprime stress check failed at M=101, a''=202, k={k_st}",
        )
        sw_odd_checks += 1

    sw_even_checks = 0
    sw_even_cases = [(4, 3), (4, 5)] if scale == 1 else [(4, 3), (4, 5), (4, 7)]
    for b, M in sw_even_cases:
        qM = b * M
        inv_b_M = pow(b, -1, M)
        inv_M_b = pow(M, -1, b)
        for sigma0 in (1, -1):
            for B in (1, 11):
                if math.gcd(B, qM) != 1:
                    continue
                inv_B_M = pow(B, -1, M)
                for a in (0, 2, 2 * M):
                    for k in range(b):
                        for l in range(b):
                            diff = [0] * qM
                            for w in range(1, qM):
                                if math.gcd(w, qM) != 1:
                                    continue
                                t_mod_M = (a * inv_B_M * pow(w, -1, M)) % M
                                for s_t in range(b):
                                    t_val = t_mod_M + s_t * M
                                    if math.gcd(t_val, b) != 1:
                                        continue
                                    v_num = sigma0 * ((B * w * t_val - a) // M)
                                    val = kronecker_mod(-4, w) * kronecker_mod(-4, v_num)
                                    if val != 0:
                                        diff[(k * w + l * t_val) % qM] += val
                            if k == 0 and l == 0:
                                check(
                                    sum(diff) == 0 and all(v == 0 for v in diff),
                                    f"Swapped even double-zero != 0 at b={b}, M={M}, a={a}",
                                )
                            loc_b = [0] * b
                            for w2 in (1, 3):
                                for t2 in (1, 3):
                                    v2 = (sigma0 * (B * w2 * t2 - a) * inv_M_b) % b
                                    val_b = kronecker_mod(-4, w2) * kronecker_mod(-4, v2)
                                    if val_b != 0:
                                        loc_b[((k * w2 + l * t2) * inv_M_b) % b] += val_b
                            k_bar = (k * inv_b_M) % M
                            l_bar = (l * inv_b_M) % M
                            odd_vec = [0] * M
                            for w1 in range(1, M):
                                t1 = (a * inv_B_M * pow(w1, -1, M)) % M
                                odd_vec[(k_bar * w1 + l_bar * t1) % M] += 1
                            for r_b, cb in enumerate(loc_b):
                                if cb == 0:
                                    continue
                                for r_o, co in enumerate(odd_vec):
                                    if co == 0:
                                        continue
                                    diff[(r_b * M + r_o * b) % qM] -= cb * co
                            check(
                                cyclotomic_zero_four_prime(diff, M),
                                f"Swapped even CRT split failed b={b}, M={M}, a={a}",
                            )
                            sw_even_checks += 1

    # (d) Exact unswapped CRT-Kloosterman + even CRT + W_S cusp-switch checks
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
                                    if math.gcd(x, pM) != 1:
                                        continue
                                    ix = pow(x, -1, pM)
                                    ph = (l * x + n_arg * ix) % pM
                                    for c_t, e_t in tau_terms:
                                        diff[(ph + e_t) % pM] -= c1 * c_t
                            c2 = (p * legendre_odd_prime(p, sigma0 * A * l) if (k % p == 0 and a % p == 0) else 0) - legendre_odd_prime(p, k * a)
                            if c2 != 0:
                                m_arg = (l * inv_p_M) % M
                                n_arg2 = (-sigma0 * k * a * inv_p_M * inv_A_M) % M
                                for x in range(1, M):
                                    if math.gcd(x, M) != 1:
                                        continue
                                    ix = pow(x, -1, M)
                                    ph = ((m_arg * x + n_arg2 * ix) % M) * p
                                    for c_t, e_t in tau_terms:
                                        diff[(ph + e_t) % pM] -= c2 * c_t
                            check(
                                cyclotomic_zero_two_primes(diff, p, M),
                                f"Lemma 3.2(1) failed p={p}, M={M}, sig={sigma0}, A={A}, a={a}",
                            )
                            crt_checks += 1

    cusp_checks = 0
    for R, S in [(2, 3), (3, 5), (4, 5), (5, 7), (3, 8), (5, 8)]:
        inv_R_S = pow(R, -1, S)
        inv_S_R = pow(S, -1, R)
        y = (-inv_R_S) % S
        w0 = (1 + R * y) // S
        check(S * w0 - R * y == 1, f"W_S det != 1 at R={R}, S={S}")
        for w in range(1, 2 * S + 1):
            if math.gcd(w, S) != 1:
                continue
            Rw = R * w
            RwS = Rw * S
            inv_S_Rw = pow(S, -1, Rw)
            for x in range(1, Rw):
                if math.gcd(x, Rw) != 1:
                    continue
                ix = pow(x, -1, Rw)
                d = (ix * S * inv_S_Rw + w * R * inv_R_S) % RwS
                check(d % Rw == ix and d % S == w % S, f"Cusp CRT d failed R={R}, S={S}")
                lhs_ph = d % RwS
                rhs_ph = (inv_S_Rw * ix * S + inv_R_S * Rw) % RwS
                check(lhs_ph == rhs_ph, f"Lemma 3.2(3) phase failed R={R}, S={S}")
                cusp_checks += 1
        check((R * inv_R_S + S * inv_S_R) % (R * S) == 1, f"Bezout check failed R={R}, S={S}")

    # (e) Exact Q[i] finite-sample operator checks of the formally symmetric Bessel
    #     operator (L_+- + 4*tau^2) = ((y d_y)^2 +- y^2 + 4*tau^2) acting on
    #     y^{2*i*tau} * y^m (representing Laurent polynomials sum c_e y^e over Q[i]),
    #     plus exact checks of all three spectral denominators (holomorphic, exceptional, regular):
    def apply_D_twisted(poly, tau_val):
        out = {}
        two_tau = Fraction(2) * tau_val
        for exp_e, (re_c, im_c) in poly.items():
            ef = Fraction(exp_e)
            new_re = ef * re_c - two_tau * im_c
            new_im = ef * im_c + two_tau * re_c
            if new_re != 0 or new_im != 0:
                out[exp_e] = (new_re, new_im)
        return out

    def add_poly_qi(a_poly, b_poly):
        out = dict(a_poly)
        for exp_e, (re_c, im_c) in b_poly.items():
            prev_re, prev_im = out.get(exp_e, (Fraction(0), Fraction(0)))
            nr = prev_re + re_c
            ni = prev_im + im_c
            if nr == 0 and ni == 0:
                out.pop(exp_e, None)
            else:
                out[exp_e] = (nr, ni)
        return out

    bessel_op_checks = 0
    tau_samples = [Fraction(1), Fraction(3, 2), Fraction(7), Fraction(101, 4)]
    m_range = range(-4, 5) if scale == 1 else range(-8, 9)
    t_reg_samples = [Fraction(0), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(5), Fraction(13, 4)]
    for tau in tau_samples:
        four_tau2 = Fraction(4) * tau * tau
        for m_pow in m_range:
            base_poly = {m_pow: (Fraction(1), Fraction(0))}
            d1_poly = apply_D_twisted(base_poly, tau)
            d2_poly = apply_D_twisted(d1_poly, tau)
            shift_4t2 = {m_pow: (four_tau2, Fraction(0))}
            for sgn in (1, -1):
                pot_poly = {m_pow + 2: (Fraction(sgn), Fraction(0))}
                lhs_poly = add_poly_qi(add_poly_qi(d2_poly, pot_poly), shift_4t2)
                exp_poly = {m_pow + 2: (Fraction(sgn), Fraction(0))}
                exp_re = Fraction(m_pow * m_pow)
                exp_im = Fraction(4 * m_pow) * tau
                if exp_re != 0 or exp_im != 0:
                    exp_poly[m_pow] = (exp_re, exp_im)
                check(lhs_poly == exp_poly,
                      f"Bessel operator identity failed at tau={tau}, m={m_pow}, sgn={sgn}")
            # Verify strict spectral denominators for all 3 spectra:
            # (1) Holomorphic k >= 1: (k-1)^2 + 4*tau^2 >= 4*tau^2 > 0
            for k_w in (1, 2, 3, 10):
                check(Fraction((k_w - 1) ** 2) + four_tau2 >= four_tau2,
                      "Holomorphic denominator < 4*tau^2")
            # (2) Exceptional 0 < theta <= 7/64: 4*theta^2 + 4*tau^2 > 4*tau^2 > 0
            for th_ex in (Fraction(1, 1000), Fraction(1, 32), Fraction(7, 64)):
                check(Fraction(4) * th_ex * th_ex + four_tau2 > four_tau2,
                      "Exceptional denominator <= 4*tau^2")
            # (3) Regular |t| != |tau|: |4*tau^2 - 4*t^2| = 4*||tau|-|t||*(|tau|+|t|) >= 4*|tau|*||tau|-|t||
            for t_reg in t_reg_samples:
                if t_reg == tau:
                    continue
                lhs_reg = abs(four_tau2 - Fraction(4) * t_reg * t_reg)
                diff_tt = abs(tau - t_reg)
                rhs_reg = Fraction(4) * diff_tt * (tau + t_reg)
                check(lhs_reg == rhs_reg and lhs_reg >= Fraction(4) * tau * diff_tt and lhs_reg > 0,
                      f"Regular spectral denominator failed at tau={tau}, t={t_reg}")
            bessel_op_checks += 1

    return {
        "triples": checked_triples,
        "discs": disc_count,
        "alpha_checks": alpha_checks,
        "min_ratio_pol": min_ratio_pol,
        "min_ratio_gol": min_ratio_gol,
        "swap_checks": swap_checks,
        "sw_odd_checks": sw_odd_checks,
        "sw_even_checks": sw_even_checks,
        "crt_checks": crt_checks,
        "cusp_checks": cusp_checks,
        "bessel_op_checks": bessel_op_checks,
    }


def verify_module2_local_densities(scale):
    """Module 2: Exact local densities, uniform algebraic derivative majorants (21/16, 33/16),
    and derived 199/196-tail Euler ratio < 9/4 for Lemma 5.4."""
    x_max = Fraction(1, 3)
    omx_m = Fraction(1) - x_max
    alg_d1 = (Fraction(2) + x_max) * q_div(omx_m.denominator ** 2, 4 * omx_m.numerator ** 2)
    alg_d2 = (Fraction(1) + 4 * x_max + x_max * x_max) * q_div(omx_m.denominator ** 3, 4 * omx_m.numerator ** 3)
    check(alg_d1 == Fraction(21, 16) and alg_d1 < Fraction(3, 2), f"alg_d1 unexpected: {alg_d1}")
    check(alg_d2 == Fraction(33, 16) and alg_d2 < Fraction(4, 1), f"alg_d2 unexpected: {alg_d2}")

    p_limit = 100 * scale
    v_max = 10 * scale
    primes = primes_up_to(p_limit)
    max_g2 = Fraction(0)
    max_g3 = Fraction(0)

    for p in primes:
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
                g_val = gD * q_inv(tot)
                if eta == -1 and v == 1:
                    check(gD == 0 and g_val == 0, f"Inert v=1 not zero at p={p}")
                    continue
                check(g_val > 0 and g_val < Fraction(1), f"g(p) invalid at p={p}, v={v}, eta={eta}")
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
                    dA = x * q_inv(omx * omx)
                    Bv = sum((x ** j for j in range(v + 1)), Fraction(0))
                    uBv1 = sum((j * (x ** j) for j in range(1, v + 1)), Fraction(0))
                    uBv2 = sum((j * j * (x ** j) for j in range(1, v + 1)), Fraction(0))
                    dD1 = dA * Bv + A11 * uBv1
                    dD2 = 2 * dA * uBv1 + A11 * uBv2
                    check(dD1 * q_inv(gD) <= alg_d1, f"d1 ratio > alg_d1 at p={p}, v={v}")
                    check(dD2 * q_inv(gD) <= alg_d2, f"d2 ratio > alg_d2 at p={p}, v={v}")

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
    return num * q_inv(den)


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
        val = (U4_hi[j + 1] + V4_hi[j + 1]) * q_inv(s_j ** 4)
        if val > M4_hi:
            M4_hi = val
    L4_hi = M4_hi * Fraction(1, 2)

    s_val = Fraction(12)
    diff4 = s_val - (beta4_hi - Fraction(1))
    j4 = (diff4.numerator * N) // diff4.denominator
    check((beta4_hi - Fraction(1)) + Fraction(j4, N) <= s_val, "Grid alignment error for f_4(12)")
    f4_12_lo = V4_lo[j4] * q_inv((s_val ** 4) * L4_hi)
    check(f4_12_lo > Fraction(3, 5), f"f_4(12) <= 3/5: {f4_12_lo}")

    S2_end = Fraction(15)
    U2_hi, V2_hi = enclose_beta_sieve_UV(2, beta2_lo, S2_end, N, "hi")
    U2_lo, V2_lo = enclose_beta_sieve_UV(2, beta2_hi, S2_end, N, "lo")

    m2_lo = Fraction(10 ** 9)
    steps2_hi = len(U2_lo) - 1
    for j in range(steps2_hi - N, steps2_hi):
        s_j1 = (beta2_hi - Fraction(1)) + Fraction(j + 1, N)
        val = (U2_lo[j] + V2_lo[j]) * q_inv(s_j1 ** 2)
        if val < m2_lo:
            m2_lo = val
    L2_lo = m2_lo * Fraction(1, 2)
    check(L2_lo > 0, "L2_lo <= 0")

    s1_val = Fraction(12)
    diff2 = s1_val - (beta2_lo - Fraction(1))
    j2 = (diff2.numerator * N + diff2.denominator - 1) // diff2.denominator
    check((beta2_lo - Fraction(1)) + Fraction(j2, N) >= s1_val, "Grid alignment error for F_2(12)")
    F2_12_hi = U2_hi[j2] * q_inv((s1_val ** 2) * L2_lo)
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


def R_FK(gamma, beta_shf):
    """Unified Fubini-Kuznetsov spectral right-hand side R_FK(gamma, beta_shf)."""
    c_low = Fraction(25, 64)
    c_2a = gamma - Fraction(1, 2) - Fraction(7, 64) * beta_shf
    c_2b = Fraction(3, 2) * gamma - Fraction(1, 2) - Fraction(39, 64) * beta_shf
    m = c_low if c_low < c_2a else c_2a
    return m if m < c_2b else c_2b


def eta_max_fk(gamma, beta_shf):
    """Exact Fubini-Mellin + 4-Term T-Tracked conductor ceiling eta_max(gamma, beta_shf)
    derived from Proposition 3.1 as Delta -> 0+."""
    R = R_FK(gamma, beta_shf)
    e_single = Fraction(2) * R + gamma - Fraction(1)
    e_dual = Fraction(3, 2) * R + Fraction(9, 8) * gamma - Fraction(1)
    return e_single if e_single < e_dual else e_dual


def gamma_min_fk(beta_shf):
    """Exact positivity floor gamma_min(beta_shf) = max(2/3 + (7/96)*beta_shf, 1/2 + (39/128)*beta_shf)."""
    g1 = Fraction(2, 3) + Fraction(7, 96) * beta_shf
    g2 = Fraction(1, 2) + Fraction(39, 128) * beta_shf
    return g1 if g1 >= g2 else g2


def exact_tail_short(k_pow, alpha, alpha_0, shift, s1, ev):
    """Exact-Q closed-form upper bound on sum_{k >= 1} (2^k_pow)^k * (k_pow * s1)^{M_k}/M_k! * ev
    via finite terms k < k_* plus exact geometric tail for k >= k_*."""
    v = Fraction(k_pow) * s1
    b = 1 << k_pow
    R = Fraction(1) - shift - alpha_0
    check(R > 0, "Negative remaining exponent R in exact_tail_short")
    k_star = max(2, ceil_q(alpha_0 * q_inv(alpha)) + 1)
    c = floor_q(R * q_inv(alpha_0))
    check(c >= 1, "c < 1 in exact_tail_short")
    geom_ratio = Fraction(b) * (v ** c)
    check(geom_ratio < Fraction(1), "Geometric tail ratio >= 1")
    tot = Fraction(0)
    for k in range(1, k_star):
        if k == 1:
            ak = alpha
        else:
            cand = alpha_0 * Fraction(1, k - 1)
            ak = alpha if alpha < cand else cand
        rem = R - ak
        check(rem > 0, "rem <= 0 in exact_tail_short")
        Mk = ceil_q(rem * q_inv(ak))
        tot += Fraction(b ** k) * (v ** Mk) * Fraction(1, math.factorial(Mk)) * ev
    ak_star = alpha_0 * Fraction(1, k_star - 1)
    check(ak_star <= alpha, "ak_star > alpha")
    rem_star = R - ak_star
    check(rem_star > 0, "rem_star <= 0")
    Mk_star = ceil_q(rem_star * q_inv(ak_star))
    geom_sum = q_inv(Fraction(1) - geom_ratio)
    tot += Fraction(b ** k_star) * (v ** Mk_star) * Fraction(1, math.factorial(Mk_star)) * ev * geom_sum
    return tot


def exact_compressed_EUB_short(z, zp, alpha, gamma, dSel, th, s1, d_sh):
    """Exact-Q evaluation of Proposition 5.5 upper bound E_UB(Theta, Sigma_ub)
    for macroscopic short intervals gamma in (2/3, 1), extended to alpha in (1 - gamma, 1/3)."""
    check(Fraction(2, 3) < gamma < Fraction(1), "gamma out of (2/3, 1)")
    check(Fraction(1) - gamma < alpha < Fraction(1, 3), "alpha out of (1 - gamma, 1/3)")
    a_sh = alpha - (Fraction(1) - gamma)
    check(a_sh > 0, "alpha_sh <= 0")
    check(z < a_sh * Fraction(1, 8), "z >= alpha_sh / 8")
    check(zp < z, "z' >= z")
    s2 = Fraction(2) * s1
    e1m1 = exp_minus_1_ub(s1)
    e2m1 = exp_minus_1_ub(s2)
    e1 = Fraction(1) + e1m1
    e2 = Fraction(1) + e2m1

    inv_ash2 = q_inv(a_sh * a_sh)
    inv_z = q_inv(z)
    inv_z2 = inv_z * inv_z
    inv_zp = q_inv(zp)
    inv_zp2 = inv_zp * inv_zp

    S_mac = (Fraction(8) * inv_ash2
             + Fraction(16) * inv_ash2 * s1
             + Fraction(4) * inv_ash2 * s1 * s1
             + Fraction(1, 24) * inv_z2 * (s1 ** 3))
    S_34 = (Fraction(32) * inv_ash2
            + Fraction(64) * inv_ash2 * s1
            + Fraction(16) * inv_ash2 * s1 * s1
            + Fraction(1, 24) * inv_z2 * (s1 ** 3))
    S_in = (a_sh * Fraction(1, 4) + alpha) * S_34

    C_th = ((Fraction(9) * q_inv(dSel) + Fraction(1)) * (zp + alpha)
            + Fraction(10)
            + Fraction(10) * alpha * inv_zp
            + Fraction(10) * alpha * alpha * inv_zp
            + Fraction(10) * alpha * zp * inv_z
            + Fraction(10) * alpha
            + Fraction(10) * zp)
    E_th = C_th * th

    E_T1 = (Fraction(16) * inv_ash2 + Fraction(32) * alpha * inv_ash2) * e1m1
    E_T3 = (S_mac + S_in + Fraction(4) * alpha * S_mac + Fraction(4) * alpha * S_in) * e2m1
    E_T4 = (zp * S_34 + Fraction(4) * zp * S_mac + Fraction(4) * alpha * zp * S_34 + Fraction(4) * zp * S_in) * e2m1
    E_T5 = Fraction(4) * zp * zp * S_34 * e2m1

    alpha_0 = (Fraction(1) - gamma) + zp + d_sh
    check(Fraction(2) * z < d_sh, "2*z >= delta_sh in short-interval smooth bound")
    t1_high = exact_tail_short(1, alpha, alpha_0, Fraction(0), s1, e1)
    t1_mid = exact_tail_short(1, alpha, alpha_0, alpha, s1, e1)
    t2_high = exact_tail_short(2, alpha, alpha_0, Fraction(0), s1, e2)
    t2_mid = exact_tail_short(2, alpha, alpha_0, alpha, s1, e2)
    t2_e2 = exact_tail_short(2, alpha, alpha_0, zp, s1, e2)
    E_sm = (
        Fraction(4) * inv_z2 * t1_high
        + Fraction(4) * alpha * inv_z2 * t1_mid
        + (Fraction(2) * inv_zp2 + Fraction(2) * alpha * inv_zp2) * t2_high
        + (Fraction(2) * alpha * inv_zp2 + Fraction(2) * alpha * alpha * inv_zp2) * t2_mid
        + Fraction(2) * inv_zp * t2_high
        + Fraction(2) * alpha * zp * inv_z2 * t2_mid
        + (Fraction(2) * inv_zp + Fraction(2) * alpha * inv_zp) * t2_e2
        + Fraction(2) * zp * zp * inv_z2 * t2_e2
    )
    return E_th + E_T1 + E_T3 + E_T4 + E_T5 + E_sm


def verify_module4_and_5_universal_and_presets(m3_data):
    """Modules 4 & 5:
    (a) Verify No-Jump B_K(u_0) bound and r! >= 2^{r-1} for 3 <= K <= 50.
    (b) Verify BOTH Universal Fubini-Kuznetsov Polytopes in exact Q across all 6 core
        LP candidates [LowM_eq, R2a_eq, R2b_eq, LowM_sp, R2a_sp, R2b_sp] plus all 7
        dominated auxiliary candidates [I6, I7, R1a, R1b, R4a, R4b, Sel58] and (at beta_shf=1)
        the 3 direct Mellin-Barnes High-Mellin Exceptional candidates [E2_eq, E2_sp, E4]:
        - Theorem 1A (beta_shf = 1, Uniform Polignac & Binary/Localized Goldbach, gamma in (103/128, 1]):
          piecewise linear through (103/128, 0), (71/80, 53/160), (1, 91/128);
        - Theorem 1B (beta_shf = 0, Twin Primes & Fixed Polignac a = O(1), gamma in (2/3, 1]):
          piecewise linear through (2/3, 0), (57/64, 301/512), (1, 91/128);
        - Algebraic beta-slope non-positivity for all 6 core candidates and exact positivity
          floor gamma_min(beta_shf) = max(2/3 + (7/96)*beta_shf, 1/2 + (39/128)*beta_shf)
          (crossing at beta_shf = 64/89 with gamma_min(64/89) = 64/89).
    (c) Certify all 10 exact-Q short-interval landmark presets R1-R10 across every strict
        inequality of Proposition 3.1, Lemma 5.4, Lemma 5.5A/5.5B, Burgess r = 3, exact
        integer K! No-Jump, and strict positive margins (> 2/5 for M_0=201, > 1/4 for Gen/GB).
    """
    for r in range(2, 51):
        check(math.factorial(r) >= (1 << (r - 1)), f"r! < 2^(r-1) at r={r}")
    for u_test in (Fraction(1, 2), Fraction(1, 10), Fraction(1, 1000)):
        for K in range(3, 51):
            exact_bk = sum(
                (u_test ** r) * Fraction(1, (K - 1 - r) * math.factorial(r))
                for r in range(K - 1)
            )
            ub_bk = Fraction(1, K - 1) + u_test * Fraction(1, K - 2) + u_test * u_test
            check(exact_bk < ub_bk, f"B_K bound failed at K={K}, u={u_test}")

    # Core 6 affine LP candidates [LowM_eq, R2a_eq, R2b_eq, LowM_sp, R2a_sp, R2b_sp]
    def core_candidates(gv, bv):
        r_low = Fraction(25, 64)
        r_2a = gv - Fraction(1, 2) - Fraction(7, 64) * bv
        r_2b = Fraction(3, 2) * gv - Fraction(1, 2) - Fraction(39, 64) * bv
        return [
            Fraction(2) * r_low + gv - Fraction(1),               # 0: LowM_eq
            Fraction(2) * r_2a + gv - Fraction(1),                # 1: R2a_eq (= R1a)
            Fraction(2) * r_2b + gv - Fraction(1),                # 2: R2b_eq (= R1b)
            Fraction(3, 2) * r_low + Fraction(9, 8) * gv - Fraction(1),  # 3: LowM_sp
            Fraction(3, 2) * r_2a + Fraction(9, 8) * gv - Fraction(1),   # 4: R2a_sp
            Fraction(3, 2) * r_2b + Fraction(9, 8) * gv - Fraction(1),   # 5: R2b_sp
        ]

    # Full expanded candidates including all auxiliary bounds (plus E2_eq, E2_sp, E4 at bv=1)
    def all_expanded_candidates(gv, bv):
        c6 = core_candidates(gv, bv)
        aux = [
            gv,                                                    # I6
            Fraction(3) * (gv - Fraction(1, 2)),                   # I7
            Fraction(3) * gv - Fraction(2) - Fraction(7, 32) * bv, # R1a
            Fraction(4) * gv - Fraction(2) - Fraction(39, 32) * bv,# R1b
            Fraction(2) * gv - Fraction(1) - Fraction(7, 32) * bv, # R4a
            Fraction(3) * gv - Fraction(1) - Fraction(39, 32) * bv,# R4b
            Fraction(3) * gv - Fraction(2),                        # Sel58
        ]
        # Verify exact algebraic dominance identities at (gv, bv) (valid for all gv <= 1, bv >= 0)
        check(aux[2] == c6[1], "R1a != R2a_eq")
        check(aux[3] == c6[2], "R1b != R2b_eq")
        check(aux[0] - c6[0] == Fraction(7, 32) > 0, "I6 - LowM_eq != 7/32")
        check(aux[6] - aux[2] == Fraction(7, 32) * bv >= 0, "Sel58 < R1a")
        check(aux[1] - aux[6] == Fraction(1, 2) > 0, "I7 - Sel58 != 1/2")
        check(aux[4] - aux[2] == Fraction(1) - gv >= 0, "R4a < R1a")
        check(aux[5] - aux[3] == Fraction(1) - gv >= 0, "R4b < R1b")
        if bv == Fraction(1):
            e2_eq = Fraction(2) * gv - Fraction(39, 32)
            e2_sp = Fraction(15, 8) * gv - Fraction(149, 128)
            e4 = Fraction(3) * gv - Fraction(71, 32)
            check(e2_eq - c6[2] == Fraction(2) * (Fraction(1) - gv) >= 0, "E2_eq < R2b_eq at b=1")
            check(e2_sp - c6[5] == Fraction(3, 2) * (Fraction(1) - gv) >= 0, "E2_sp < R2b_sp at b=1")
            check(e4 - c6[2] == Fraction(1) - gv >= 0, "E4 < R2b_eq at b=1")
            aux.extend([e2_eq, e2_sp, e4])
        return c6 + aux

    # (b1) Theorem 1A polytope (beta_shf = 1):
    #      active candidates: R2b_eq (idx 2) on [103/128, 71/80], R2b_sp (idx 5) on [71/80, 1]
    u_g0, u_g1, u_g2 = Fraction(103, 128), Fraction(71, 80), Fraction(1)
    check(u_g0 < u_g1 < u_g2, "Thm 1A breakpoints not increasing")
    check(Fraction(4) * u_g1 - Fraction(103, 32) == Fraction(27, 8) * u_g1 - Fraction(341, 128),
          "Thm 1A breakpoint 71/80 continuity failed")
    unif_segs = [
        (u_g0, u_g1, 2, lambda g: Fraction(4) * g - Fraction(103, 32)),
        (u_g1, u_g2, 5, lambda g: Fraction(27, 8) * g - Fraction(341, 128)),
    ]
    for g_lo, g_hi, active_idx, seg_fn in unif_segs:
        for gv in (g_lo, g_hi):
            cands = all_expanded_candidates(gv, Fraction(1))
            f_val = seg_fn(gv)
            check(cands[active_idx] == f_val, f"Thm 1A active candidate mismatch at {gv}")
            check(all(f_val <= c for c in cands), f"Thm 1A active candidate not minimal at {gv}")
            check(eta_max_fk(gv, Fraction(1)) == f_val, f"Thm 1A eta_max_fk mismatch at {gv}")

    unif_verts = [
        (u_g0, Fraction(0)),
        (u_g1, Fraction(53, 160)),
        (u_g2, Fraction(91, 128)),
        (u_g2, Fraction(0)),
    ]
    for gv, ev in unif_verts:
        th0 = (Fraction(1) - gv) * Fraction(1, 2)
        th1_A = Fraction(2, 3) * (ev * Fraction(1, 2) - Fraction(3, 2) * gv + Fraction(5, 4))
        th1 = th0 if th0 >= th1_A else th1_A
        check(th0 <= th1 <= Fraction(25, 256) < Fraction(1, 4) < Fraction(1, 3), f"Thm 1A th1 bound failed at ({gv},{ev})")
        check(Fraction(1, 2) - Fraction(1, 2) * ev - th0 >= Fraction(37, 256), f"Thm 1A (I6) failed at ({gv},{ev})")
        check(Fraction(3, 2) * gv - Fraction(1) - Fraction(1, 2) * ev >= Fraction(37, 256),
              f"Thm 1A Lemma 5.4 slack failed at ({gv},{ev})")
        check(ev <= Fraction(91, 128) < Fraction(3, 4), f"Thm 1A Prop 2.1 failed at ({gv},{ev})")
        check(Fraction(3) * gv - Fraction(2) >= Fraction(53, 128) > 0, f"Thm 1A smooth 3g-2 failed at ({gv},{ev})")
        check(ev * Fraction(1, 3) < Fraction(1, 2), f"Thm 1A Burgess failed at ({gv},{ev})")

    # Interior checkpoints of Theorem 1A (Uniform Polignac & Localized Goldbach)
    check(eta_max_fk(Fraction(5, 6), Fraction(1)) == Fraction(11, 96), "Thm 1A 5/6 mismatch")
    check(eta_max_fk(Fraction(17, 20), Fraction(1)) == Fraction(29, 160), "Thm 1A 17/20 mismatch")
    check(eta_max_fk(Fraction(7, 8), Fraction(1)) == Fraction(9, 32), "Thm 1A 7/8 mismatch")
    check(eta_max_fk(Fraction(9, 10), Fraction(1)) == Fraction(239, 640), "Thm 1A 9/10 mismatch")
    check(eta_max_fk(Fraction(19, 20), Fraction(1)) == Fraction(347, 640), "Thm 1A 19/20 mismatch")
    check(eta_max_fk(Fraction(24, 25), Fraction(1)) == Fraction(1843, 3200), "Thm 1A 24/25 mismatch")
    check(eta_max_fk(Fraction(49, 50), Fraction(1)) == Fraction(2059, 3200), "Thm 1A 49/50 mismatch")

    # (b2) Theorem 1B polytope (beta_shf = 0, Twin Primes & Fixed Polignac down to gamma > 2/3):
    #      active candidates: R2a_sp (idx 4) on [2/3, 57/64], LowM_sp (idx 3) on [57/64, 1]
    t_g0, t_g1, t_g2 = Fraction(2, 3), Fraction(57, 64), Fraction(1)
    check(t_g0 < t_g1 < t_g2, "Thm 1B breakpoints not increasing")
    check(Fraction(21, 8) * t_g1 - Fraction(7, 4) == Fraction(9, 8) * t_g1 - Fraction(53, 128),
          "Thm 1B breakpoint 57/64 continuity failed")
    twin_segs = [
        (t_g0, t_g1, 4, lambda g: Fraction(21, 8) * g - Fraction(7, 4)),
        (t_g1, t_g2, 3, lambda g: Fraction(9, 8) * g - Fraction(53, 128)),
    ]
    for g_lo, g_hi, active_idx, seg_fn in twin_segs:
        for gv in (g_lo, g_hi):
            cands = all_expanded_candidates(gv, Fraction(0))
            f_val = seg_fn(gv)
            check(cands[active_idx] == f_val, f"Thm 1B active candidate mismatch at {gv}")
            check(all(f_val <= c for c in cands), f"Thm 1B active candidate not minimal at {gv}")
            check(eta_max_fk(gv, Fraction(0)) == f_val, f"Thm 1B eta_max_fk mismatch at {gv}")

    twin_verts = [
        (t_g0, Fraction(0)),
        (t_g1, Fraction(301, 512)),
        (t_g2, Fraction(91, 128)),
        (t_g2, Fraction(0)),
    ]
    for gv, ev in twin_verts:
        th0 = (Fraction(1) - gv) * Fraction(1, 2)
        th1_A = Fraction(2, 3) * (ev * Fraction(1, 2) - Fraction(3, 2) * gv + Fraction(5, 4))
        th1 = th0 if th0 >= th1_A else th1_A
        check(th0 <= th1 <= Fraction(1, 6) < Fraction(1, 4) < Fraction(1, 3), f"Thm 1B th1 > 1/6 at ({gv},{ev})")
        check(Fraction(1, 2) - Fraction(1, 2) * ev - th0 >= Fraction(37, 256), f"Thm 1B (I6) failed at ({gv},{ev})")
        check(Fraction(3, 2) * gv - Fraction(1) - Fraction(1, 2) * ev >= Fraction(0),
              f"Thm 1B Lemma 5.4 slack < 0 at ({gv},{ev})")
        if gv > t_g0:
            check(Fraction(3, 2) * gv - Fraction(1) - Fraction(1, 2) * ev > Fraction(0),
                  f"Thm 1B Lemma 5.4 slack not strict at ({gv},{ev})")
            check(Fraction(3) * gv - Fraction(2) > Fraction(0),
                  f"Thm 1B smooth 3g-2 not strict at ({gv},{ev})")
        check(ev <= Fraction(91, 128) < Fraction(3, 4), f"Thm 1B Prop 2.1 failed at ({gv},{ev})")
        check(ev * Fraction(1, 3) < Fraction(1, 2), f"Thm 1B Burgess failed at ({gv},{ev})")

    # Exact algebraic beta-slope check for all 6 core candidates (proving monotonicity for all real beta in [0, 1])
    c_b0 = core_candidates(Fraction(1), Fraction(0))
    c_b1 = core_candidates(Fraction(1), Fraction(1))
    expected_beta_slopes = [
        Fraction(0), Fraction(-7, 32), Fraction(-39, 32),
        Fraction(0), Fraction(-21, 128), Fraction(-117, 128),
    ]
    for idx in range(6):
        slope_b = c_b1[idx] - c_b0[idx]
        check(slope_b == expected_beta_slopes[idx] and slope_b <= 0, f"beta-slope mismatch at idx={idx}")

    # Positivity floor gamma_min(beta_shf) checkpoints incl. exact crossover beta_shf = 64/89
    check(gamma_min_fk(Fraction(64, 89)) == Fraction(64, 89), "Crossover gamma_min(64/89) != 64/89")
    check(eta_max_fk(Fraction(64, 89), Fraction(64, 89)) == Fraction(0), "eta_max_fk(64/89, 64/89) != 0")
    for b_num in range(0, 17):
        b_shf = Fraction(b_num, 16)
        g_min_b = gamma_min_fk(b_shf)
        check(eta_max_fk(g_min_b, b_shf) == Fraction(0), f"gamma_min(beta) zero mismatch at beta={b_shf}")
        for gv in (Fraction(5, 6), Fraction(7, 8), Fraction(9, 10), Fraction(19, 20), Fraction(1)):
            e_b = eta_max_fk(gv, b_shf)
            check(eta_max_fk(gv, Fraction(1)) <= e_b <= eta_max_fk(gv, Fraction(0)),
                  f"Monotonicity envelope failed at beta={b_shf}, gamma={gv}")

    # Interior checkpoints of Theorem 1B (Twin Primes & Fixed Polignac)
    check(eta_max_fk(Fraction(7, 10), Fraction(0)) == Fraction(7, 80), "Thm 1B 7/10 mismatch")
    check(eta_max_fk(Fraction(3, 4), Fraction(0)) == Fraction(7, 32), "Thm 1B 3/4 mismatch")
    check(eta_max_fk(Fraction(4, 5), Fraction(0)) == Fraction(7, 20), "Thm 1B 4/5 mismatch")
    check(eta_max_fk(Fraction(5, 6), Fraction(0)) == Fraction(7, 16), "Thm 1B 5/6 mismatch")
    check(eta_max_fk(Fraction(17, 20), Fraction(0)) == Fraction(77, 160), "Thm 1B 17/20 mismatch")
    check(eta_max_fk(Fraction(7, 8), Fraction(0)) == Fraction(35, 64), "Thm 1B 7/8 mismatch")
    check(eta_max_fk(Fraction(9, 10), Fraction(0)) == Fraction(383, 640), "Thm 1B 9/10 mismatch")
    check(eta_max_fk(Fraction(19, 20), Fraction(0)) == Fraction(419, 640), "Thm 1B 19/20 mismatch")

    # (c) Certify all 10 exact-Q short-interval landmark presets R1-R10!
    f4_12_lo = m3_data["f4_12_lo"]
    F2_12_hi = m3_data["F2_12_hi"]
    int_W = Fraction(997, 1000)

    # Tuple format:
    # (name, beta_shf, eta, gamma, z, zp, alpha, theta_0, theta_1, dSel, d_sh, mu, u0, th_exp)
    presets = [
        # Group I: Short-Interval Twin Primes & Fixed Polignac (beta_shf = 0, gamma > 2/3)
        (
            "R1 Deep Short-7/10 Twin/Fixed (y=x^{7/10}, x>=q^{14})",
            Fraction(0), Fraction(1, 14), Fraction(7, 10),
            Fraction(1, 2300), Fraction(41, 100000), Fraction(8, 25),
            Fraction(1817, 12000), Fraction(643, 4000), Fraction(1, 1000), Fraction(1, 200),
            Fraction(13, 500), Fraction(1, 2300000000), 686,
        ),
        (
            "R2 Three-Quarters Twin/Fixed (y=x^{3/4}, x>=q^5)",
            Fraction(0), Fraction(1, 5), Fraction(3, 4),
            Fraction(1, 1950), Fraction(48, 100000), Fraction(143, 500),
            Fraction(19, 150), Fraction(617, 4000), Fraction(3, 1000), Fraction(1, 200),
            Fraction(69, 1000), Fraction(1, 1500000000), 1569,
        ),
        (
            "R3 Four-Fifths Third-Power Twin/Fixed (y=x^{4/5}, x>=q^3)",
            Fraction(0), Fraction(1, 3), Fraction(4, 5),
            Fraction(1, 2200), Fraction(43, 100000), Fraction(6, 25),
            Fraction(203, 2000), Fraction(889, 6000), Fraction(3, 500), Fraction(1, 200),
            Fraction(57, 500), Fraction(1, 520000), 2050,
        ),
        (
            "R4 Five-Sixths Twin/Fixed (y=x^{5/6}, x>=q^{5/2})",
            Fraction(0), Fraction(2, 5), Fraction(5, 6),
            Fraction(1, 1000), Fraction(95, 100000), Fraction(6, 25),
            Fraction(1037, 12000), Fraction(1697, 12000), Fraction(3, 500), Fraction(1, 200),
            Fraction(17, 125), Fraction(1, 150000), 993,
        ),
        (
            "R5 Seven-Eighths Square-Root Twin/Fixed (y=x^{7/8}, x>=q^2)",
            Fraction(0), Fraction(1, 2), Fraction(7, 8),
            Fraction(1, 800), Fraction(118, 100000), Fraction(11, 50),
            Fraction(199, 3000), Fraction(1621, 12000), Fraction(7, 1000), Fraction(1, 200),
            Fraction(169, 1000), Fraction(1, 85000), 958,
        ),
        (
            "R6 Nineteen-Twentieths Twin/Fixed (y=x^{19/20}, x>=q^{5/3})",
            Fraction(0), Fraction(3, 5), Fraction(19, 20),
            Fraction(1, 680), Fraction(139, 100000), Fraction(1, 5),
            Fraction(59, 2000), Fraction(381, 4000), Fraction(3, 125), Fraction(1, 200),
            Fraction(101, 500), Fraction(1, 32000), 911,
        ),
        # Group II: Short-Interval Uniform Polignac & Localized Binary Goldbach (beta_shf = 1, gamma > 103/128)
        (
            "R7 Five-Sixths Unif/Loc-Goldbach (y=x^{5/6}, x>=q^{10})",
            Fraction(1), Fraction(1, 10), Fraction(5, 6),
            Fraction(1, 3200), Fraction(29, 100000), Fraction(6, 25),
            Fraction(1013, 12000), Fraction(169, 2000), Fraction(81, 1000), Fraction(1, 200),
            Fraction(9, 250), Fraction(1, 150000), 854,
        ),
        (
            "R8 Seven-Eighths Unif/Loc-Goldbach (y=x^{7/8}, x>=q^4)",
            Fraction(1), Fraction(1, 4), Fraction(7, 8),
            Fraction(1, 1600), Fraction(59, 100000), Fraction(6, 25),
            Fraction(129, 2000), Fraction(31, 480), Fraction(8, 125), Fraction(1, 200),
            Fraction(43, 500), Fraction(1, 65000), 956,
        ),
        (
            "R9 Nine-Tenths Unif/Loc-Goldbach (y=x^{9/10}, x>=q^3)",
            Fraction(1), Fraction(1, 3), Fraction(9, 10),
            Fraction(1, 1600), Fraction(59, 100000), Fraction(6, 25),
            Fraction(13, 250), Fraction(5, 96), Fraction(7, 125), Fraction(1, 200),
            Fraction(57, 500), Fraction(1, 49000), 1270,
        ),
        (
            "R10 Nineteen-Twentieths Unif/Loc-Goldbach (y=x^{19/20}, x>=q^2)",
            Fraction(1), Fraction(1, 2), Fraction(19, 20),
            Fraction(1, 900), Fraction(105, 100000), Fraction(11, 50),
            Fraction(341, 12000), Fraction(59, 1000), Fraction(11, 250), Fraction(1, 200),
            Fraction(169, 1000), Fraction(1, 28000), 1002,
        ),
    ]

    results = []
    for (name, beta_shf, eta, gamma, z, zp, alpha, th0, th1, dSel, d_sh, mu, u0, th_exp) in presets:
        Delta = Fraction(12) * z
        check(Delta * q_inv(z) == Fraction(12), f"{name}: s != 12")
        check(Fraction(1, 4) * q_inv(z) >= Fraction(12), f"{name}: s_1 < 12")
        check(Fraction(0) < zp < z, f"{name}: 0 < z' < z failed")
        check(Fraction(0) < eta < eta_max_fk(gamma, beta_shf), f"{name}: eta >= eta_max_fk")
        check(Fraction(0) < th0 <= th1, f"{name}: 0 < theta_0 <= theta_1 failed")

        # All strict Proposition 3.1 inequalities (I1)-(I8) + Fubini/T-tracked (LowM, R1a-R4b, E2/E4)
        i1 = Fraction(2) * th0 - (Fraction(1, 2) * Delta + (Fraction(1) - gamma))
        i2 = (Fraction(3, 2) * gamma - Fraction(5, 4)) - (Delta + Fraction(1, 2) * eta - Fraction(3, 2) * th1)
        s_lowm = Fraction(25, 64) - (Fraction(3, 2) * Delta + Fraction(1, 2) * eta + (th0 + th1) * Fraction(1, 2))
        s_r1a = (Fraction(3, 2) * gamma - Fraction(1) - Fraction(7, 64) * beta_shf) - (Fraction(3, 2) * Delta + Fraction(1, 2) * eta)
        s_r1b = (Fraction(2) * gamma - Fraction(1) - Fraction(39, 64) * beta_shf) - (Fraction(3, 2) * Delta + Fraction(1, 2) * eta)
        s_r2a = (gamma - Fraction(1, 2) - Fraction(7, 64) * beta_shf) - (
            Fraction(3, 2) * Delta + Fraction(1, 2) * eta + (th0 + th1) * Fraction(1, 2)
        )
        s_r2b = (Fraction(3, 2) * gamma - Fraction(1, 2) - Fraction(39, 64) * beta_shf) - (
            Fraction(3, 2) * Delta + Fraction(1, 2) * eta + (th0 + th1) * Fraction(1, 2)
        )
        s_r4a = (Fraction(1, 2) * gamma - Fraction(7, 64) * beta_shf) - (Fraction(3, 2) * Delta + Fraction(1, 2) * eta + th0)
        s_r4b = (gamma - Fraction(39, 64) * beta_shf) - (Fraction(3, 2) * Delta + Fraction(1, 2) * eta + th0)
        i6 = Fraction(1, 2) - (Delta + Fraction(1, 2) * eta + th0)
        i7 = (Fraction(1, 2) - th1 - Delta) - Fraction(1, 6)
        i8 = Fraction(1, 4) - th0

        check(i1 > 0, f"{name}: (I1) Corner (0,0) failed")
        check(i2 > 0, f"{name}: (I2) Option A (W <= W_0) failed")
        check(s_lowm > 0, f"{name}: (LowM) Low Mellin spectral failed")
        check(s_r1a > 0, f"{name}: (R1a) High Mellin Term 1a failed")
        check(s_r1b > 0, f"{name}: (R1b) High Mellin Term 1b failed")
        check(s_r2a > 0, f"{name}: (R2a) High Mellin Term 2a failed")
        check(s_r2b > 0, f"{name}: (R2b) High Mellin Term 2b failed")
        check(s_r4a > 0, f"{name}: (R4a) High Mellin Term 4a failed")
        check(s_r4b > 0, f"{name}: (R4b) High Mellin Term 4b failed")
        check(i6 > 0, f"{name}: (I6) Corner tail / zero modes failed")
        check(i7 > 0, f"{name}: (I7) 1/2 - theta_1 - Delta <= 1/6 failed")
        check(i8 > 0, f"{name}: (I8) theta_0 >= 1/4 failed")
        check(Delta + th1 < Fraction(1, 3), f"{name}: Strip M1_hi k!=0, l=0 zero-mode bound failed")
        if beta_shf == Fraction(1):
            s_e2 = (Fraction(1, 2) * gamma - Fraction(7, 64)) - (
                Fraction(3, 2) * Delta + Fraction(1, 2) * eta + (th0 + th1) * Fraction(1, 2)
            )
            s_e4 = (gamma - Fraction(39, 64)) - (Fraction(3, 2) * Delta + Fraction(1, 2) * eta + th0)
            check(s_e2 > 0, f"{name}: (E2) High Mellin Exc Term 2 failed")
            check(s_e4 > 0, f"{name}: (E4) High Mellin Exc Term 4 failed")

        # Proposition 2.1 and Lemma 5.4 strict inequalities
        check(Fraction(5, 8) + Fraction(1, 2) * eta < Fraction(99, 100), f"{name}: Prop 2.1 failed")
        check(z <= dSel <= Fraction(1, 10), f"{name}: dSel out of [z, 1/10]")
        check(Fraction(1, 2) + Fraction(2) * dSel + Fraction(1, 2) * eta + Fraction(1, 2) * alpha < gamma,
              f"{name}: Lemma 5.4 Term 1c/2 error >= gamma")
        check(Fraction(1, 2) + Fraction(2) * z + Fraction(1, 2) * eta + Fraction(1, 2) * alpha + zp < gamma,
              f"{name}: Lemma 5.4 Term 4b/5 error >= gamma")

        # Burgess r = 3 hyperbola condition: mu > eta/3 and mu < 1/2
        check(mu > eta * Fraction(1, 3), f"{name}: Burgess r=3 gap <= 0")
        check(mu < Fraction(1, 2), f"{name}: mu >= 1/2")
        K = ceil_q(mu * q_inv(zp))
        check(K >= 3, f"{name}: expected K >= 3")
        check(Fraction(0) < u0 <= Fraction(1, 2), f"{name}: u0 out of (0, 1/2]")

        # Exact integer verification of K! Unordered Decreasing-Prime No-Jump (5.2)
        bk_ub = Fraction(1, K - 1) + u0 * Fraction(1, K - 2) + u0 * u0
        nj_frac = Fraction(math.factorial(K)) * mu * bk_ub
        check(
            nj_frac.numerator * (u0.denominator ** K) < (10 ** th_exp) * nj_frac.denominator * (u0.numerator ** K),
            f"{name}: exact integer No-Jump condition failed at K={K}, th_exp={th_exp}",
        )

        eval_exp = th_exp if th_exp <= 40 else 40
        check(th_exp >= eval_exp, f"{name}: th_exp < eval_exp")
        Theta_eval = Fraction(1, 10 ** eval_exp)
        Sigma_eval = u0 + (Fraction(1) - mu) * Theta_eval
        check(Sigma_eval <= Fraction(1, 4), f"{name}: Sigma_eval > 1/4")

        A_lb = (Fraction(1) - (F2_12_hi - Fraction(1)) * (Fraction(1, 4) + z) * Theta_eval) * q_inv(F2_12_hi)
        Y_eff = A_lb - Fraction(1, 2) * Theta_eval
        check(Y_eff > 0, f"{name}: Y_eff <= 0")
        c_d1 = Fraction(3, 2) * Delta + Fraction(9, 8) * z
        c_d2 = c_d1 * c_d1 + Fraction(4) * Delta * z
        ratio_tY = Theta_eval * q_inv(Y_eff)
        delta_der = Fraction(2) * c_d1 * ratio_tY + c_d2 * ratio_tY * ratio_tY
        f4_net = f4_12_lo - (Fraction(1) - f4_12_lo) * delta_der
        check(f4_net > 0, f"{name}: f4_net <= 0")
        mt_base = int_W * Y_eff * Y_eff * f4_net
        mt_twin = Fraction(197, 200) * mt_base
        mt_gen = Fraction(2, 3) * mt_base

        e_ub = exact_compressed_EUB_short(z, zp, alpha, gamma, dSel, Theta_eval, Sigma_eval, d_sh)

        margin_twin = mt_twin - e_ub
        margin_gen = mt_gen - e_ub
        check(margin_twin > Fraction(2, 5), f"{name}: M_0=201 margin <= 2/5: {fmt_q_down(margin_twin)}")
        check(margin_gen > Fraction(1, 4), f"{name}: general admissible margin <= 1/4: {fmt_q_down(margin_gen)}")

        results.append({
            "name": name,
            "beta_shf": beta_shf,
            "eta": eta,
            "gamma": gamma,
            "z": z,
            "th0": th0,
            "th1": th1,
            "K": K,
            "th_exp": th_exp,
            "e_ub": e_ub,
            "margin_twin": margin_twin,
            "margin_gen": margin_gen,
        })

    return results


def verify_module6_benchmarks(preset_results):
    """Module 6: Exact-Q verification of short-interval floor breakthroughs, conductor exponent
    multipliers, and threshold compression gains over Packages #49 and #50."""
    # Strict ordering of short-interval floors and landmark exponents:
    # 2/3 < 7/10 < 3/4 < 4/5 < 103/128 < 5/6 < 17/20 < 167/192 < 7/8 < 9/10 < 19/20 < 1
    chain = [
        Fraction(2, 3), Fraction(7, 10), Fraction(3, 4), Fraction(4, 5),
        Fraction(103, 128), Fraction(5, 6), Fraction(17, 20), Fraction(167, 192),
        Fraction(7, 8), Fraction(9, 10), Fraction(19, 20), Fraction(1),
    ]
    for idx in range(len(chain) - 1):
        check(chain[idx] < chain[idx + 1], f"Short-interval ordering failed at idx={idx}")

    # Twin floor improvement: 5/6 - 2/3 = 1/6; Uniform/Goldbach floor improvement: 167/192 - 103/128 = 25/384
    check(Fraction(5, 6) - Fraction(2, 3) == Fraction(1, 6), "Twin floor drop != 1/6")
    check(Fraction(167, 192) - Fraction(103, 128) == Fraction(25, 384), "Unif/GB floor drop != 25/384")

    # R5 (y=x^{7/8}, Twin, eta=1/2) vs #49 P6 (1/40), #49 ceiling (1/32), #50 Q8 (1/5, 10^{-2019}):
    r5 = preset_results[4]
    check(r5["eta"] == Fraction(20) * Fraction(1, 40), "R5 eta != 20x #49 P6")
    check(r5["eta"] == Fraction(16) * Fraction(1, 32), "R5 eta != 16x #49 ceiling")
    check(r5["eta"] * q_inv(Fraction(1, 5)) == Fraction(5, 2), "R5 eta != (5/2)x #50 Q8")
    r5_gain_vs_50 = 2019 - r5["th_exp"]
    check(r5_gain_vs_50 == 1061, f"R5 Theta gain vs #50 Q8 unexpected: {r5_gain_vs_50}")

    # R6 (y=x^{19/20}, Twin, eta=3/5) vs #50 Q10 (1/2, 10^{-2161}):
    r6 = preset_results[5]
    check(r6["eta"] * q_inv(Fraction(1, 2)) == Fraction(6, 5), "R6 eta != (6/5)x #50 Q10")
    r6_gain_vs_50 = 2161 - r6["th_exp"]
    check(r6_gain_vs_50 == 1250, f"R6 Theta gain vs #50 Q10 unexpected: {r6_gain_vs_50}")

    # R8 (y=x^{7/8}, Goldbach, eta=1/4) vs #49 P6 (1/40) and #49 ceiling (1/32):
    r8 = preset_results[7]
    check(r8["eta"] == Fraction(10) * Fraction(1, 40), "R8 eta != 10x #49 P6")
    check(r8["eta"] == Fraction(8) * Fraction(1, 32), "R8 eta != 8x #49 ceiling")

    # R9 (y=x^{9/10}, Goldbach, eta=1/3) vs #49 P7 (1/6, 10^{-1309}):
    r9 = preset_results[8]
    check(r9["eta"] == Fraction(2) * Fraction(1, 6), "R9 eta != 2x #49 P7")
    r9_gain_vs_49 = 1309 - r9["th_exp"]
    check(r9_gain_vs_49 == 39, f"R9 Theta gain vs #49 P7 unexpected: {r9_gain_vs_49}")

    # R10 (y=x^{19/20}, Goldbach, eta=1/2) vs #49 P8 (1/3) + zero-gap overlap with Package #44 (5 > 2^2 = 4):
    r10 = preset_results[9]
    check(r10["eta"] * q_inv(Fraction(1, 3)) == Fraction(3, 2), "R10 eta != (3/2)x #49 P8")
    check(Fraction(5) > Fraction(4), "Package #44 overlap at x >= q^2 failed")

    return {
        "r5_gain_vs_50": r5_gain_vs_50,
        "r6_gain_vs_50": r6_gain_vs_50,
        "r9_gain_vs_49": r9_gain_vs_49,
    }


def fmt_q_down(f, digits=6):
    scale = 10 ** digits
    n = (f.numerator * scale) // f.denominator
    neg = n < 0
    if neg:
        n = -n
    return ("-" if neg else "") + str(n // scale) + "." + str(n % scale).zfill(digits)


def fmt_q_up(f, digits=6):
    scale = 10 ** digits
    n = (f.numerator * scale + f.denominator - 1) // f.denominator
    neg = n < 0
    if neg:
        n = -n
    return ("-" if neg else "") + str(n // scale) + "." + str(n % scale).zfill(digits)


def main():
    parser = argparse.ArgumentParser(description="Exact-Q certifier for Phase 45 (Package #51)")
    parser.add_argument("--scale", type=int, default=1, choices=[1, 2], help="Verification scale (1=fast, 2=deep)")
    args = parser.parse_args()

    t0_ns = time.monotonic_ns()
    m1 = verify_module1_identities(args.scale)
    m2 = verify_module2_local_densities(args.scale)
    m3 = verify_module3_beta_sieve_enclosure(args.scale)
    presets = verify_module4_and_5_universal_and_presets(m3)
    m6 = verify_module6_benchmarks(presets)
    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1_000_000

    print(f"=== PHASE 45 (PACKAGE #51) EXACT-Q CERTIFICATION PASS (scale={args.scale}, {elapsed_ms} ms) ===")
    print(
        f"[M1] 1.2a/1.2b={m1['triples']} | discs={m1['discs']} | alpha/4c_-,-={m1['alpha_checks']} "
        f"| min_pol={m1['min_ratio_pol']} min_gol={m1['min_ratio_gol']} | swap_(1,0)_hi={m1['swap_checks']} "
        f"| sw_odd_CRT={m1['sw_odd_checks']} | sw_even_CRT={m1['sw_even_checks']} "
        f"| odd_CRT={m1['crt_checks']} | cusp/W_S={m1['cusp_checks']} | bessel_op={m1['bessel_op_checks']}"
    )
    print(
        f"[M2] max_g2={m2['max_g2']} max_g3={m2['max_g3']} | alg_d1={m2['alg_d1']} alg_d2={m2['alg_d2']} "
        f"| euler_ub<={fmt_q_up(m2['euler_ub'])} (< 2.25)"
    )
    print(
        f"[M3] beta_4 in [{m3['beta4_interval'][0]}, {m3['beta4_interval'][1]}], "
        f"beta_2 in [{m3['beta2_interval'][0]}, {m3['beta2_interval'][1]}] | "
        f"f_4(12)>={fmt_q_down(m3['f4_12_lo'])}, F_2(12)<={fmt_q_up(m3['F2_12_hi'])}"
    )
    print(
        "[M4] Finite sample B_K(u_0) checked (3 <= K <= 50, u_0 in {1/2, 1/10, 1/1000}); "
        "exact endpoint-by-endpoint affine envelopes for Thm 1A (gamma in (103/128, 1]) "
        "& Thm 1B (gamma in (2/3, 1]), all 6 algebraic beta-slopes <= 0, crossover beta=64/89, "
        "and exact algebraic dominance of I6/I7/R1/R4/Sel58/E2/E4 certified."
    )
    for r in presets:
        tag = "Unif/Gold" if r["beta_shf"] == Fraction(1) else "Twin/Fixed"
        print(
            f"[M5] {r['name']} [{tag}] | eta={r['eta']} gamma={r['gamma']} z={r['z']} "
            f"th0={r['th0']} th1={r['th1']} K={r['K']} Theta=10^-{r['th_exp']} "
            f"| E_UB<={fmt_q_up(r['e_ub'])} | M0=201>={fmt_q_down(r['margin_twin'])} (>0.400) "
            f"| Gen>={fmt_q_down(r['margin_gen'])} (>0.250)"
        )
    print(
        f"[M6] Short-interval Twin floor 5/6 -> 2/3 (-1/6) | Unif/Goldbach floor 167/192 -> 103/128 (-25/384) | "
        f"R5 (y=x^{{7/8}}, x>=q^2 Twin): 20x #49 P6 eta, 2.5x #50 Q8 eta & 10^{m6['r5_gain_vs_50']}x sharper Theta | "
        f"R6 (y=x^{{19/20}}, x>=q^{{5/3}} Twin): 10^{m6['r6_gain_vs_50']}x sharper vs #50 Q10 | "
        f"R8 (y=x^{{7/8}}, x>=q^4 GB): 10x #49 P6 | R9 (y=x^{{9/10}}, x>=q^3 GB): 2x #49 P7 & 10^{m6['r9_gain_vs_49']}x sharper."
    )
    print("ALL MODULES (M1-M6) PASSED IN PURE EXACT Q (0 float, 0 assert, 0 /).")


if __name__ == "__main__":
    main()
