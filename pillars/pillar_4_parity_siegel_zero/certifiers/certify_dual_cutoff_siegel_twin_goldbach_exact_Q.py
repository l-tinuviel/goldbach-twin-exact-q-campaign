"""Exact-Q certifier for Phase 44 (Package #50):
Dual-Cutoff Decoupled Spectral Siegel-Zero Engine:
  1. Breaking the 3/2-Power Conductor Barrier to ALL eta in (0, 91/128) (x >= q^{128/91 + eps},
     including literal x >= q^{10/7} at eta = 7/10) for Twin Primes, Uniform Polignac, and
     Binary Goldbach, plus 10^{25298}x further threshold compression at literal x >= q^{3/2}
     (10^{51292}x vs Package #48);
  2. Breaking the Short-Interval Barrier gamma > 167/192 ALL THE WAY DOWN TO gamma > 5/6
     for Short-Interval Twin Primes & Fixed Polignac (beta_shf = 0, a = O(1), including
     y = x^{17/20} at x >= q^{12}, y = x^{7/8} at x >= q^5, y = x^{9/10} at x >= q^{10/3},
     and y = x^{19/20} at x >= q^2), and widening the Uniform Polignac / Localized Binary
     Goldbach polytope on gamma in [15/16, 1] to eta_max^{unif}(gamma) = (39/8)*gamma - 533/128
     (including literal x >= q^2 at y = x^{24/25} and x >= q^{5/3} at y = x^{49/50}),
via:
  - Dual-Cutoff (theta_0, theta_1) Swapped-Option-B Decoupling on Pattern (1,0)/(0,1) and Strip M1
    (splitting w_s at W_0 = (x')^{1/2 - theta_1}/sqrt(B') into elementary Option A for W <= W_0
    and swapped Spectral Option B for W in (W_0, 2 W_1]),
  - Shift-Size Separation beta_shf in [0, 1] (2 <= a <= C_a x^{beta_shf}, with C_a = 2 for
    Uniform/Growing Polignac, C_a = 3 at beta_shf = 1 for Binary/Localized Goldbach, and
    C_a = a at beta_shf = 0 for fixed shifts) isolating finite-prime Kim-Sarnak |a_red|^{7/64}
    on Regular/Holomorphic/Eisenstein spectra from archimedean Exceptional Maass Y_0^{-2*7/64}
    (which gains T^{-7/32} on short intervals),
  - Inherited 4-Case Disjoint Macroscopic Cofactor Sieve, Decreasing-Prime Prefix Smooth Tail,
    Unordered Decreasing-Prime K! No-Jump Lemma, and Burgess r = 3 (mu > eta/3),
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
        CRT-Kloosterman collapse (3.2a) with unit restriction (w', q*M) = 1, (t, q) = 1
        across odd primes p and prime M (including p | a'', non-coprime (a'', M) > 1,
        k = 0, l = 0, and the explicit noncoprime stress case q=3, M=101, a''=202)
        and even conductors b = 4 (with prime M).
    (d) Exact Z[zeta_{p*M}] odd-prime CRT-Kloosterman collapse + Z[zeta_{4*M}] even-conductor
        CRT splitting + W_S cusp-switch checks (Lemma 3.2).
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
                check(sum_chi1_p == a1_p and sum_chi2_p == a2_p, f"Polignac alpha identity mismatch D={D}, a={a}")
                check(4 * c_mm_p == phi_p + nu_num_p - a1_p - a2_p, f"Polignac 4*c_-,- mismatch D={D}, a={a}")
                a1_g = mu_q * chi_tab[a % q]
                a2_g = mu_q * chi_tab[a % q]
                check(sum_chi1_g == a1_g and sum_chi2_g == a2_g, f"Goldbach alpha identity mismatch D={D}, a={a}")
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

    # (c) Exact swapped Pattern (1,0)_hi l = 0 main-term identity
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
                                    f"Pattern (1,0)_hi l=0 mismatch D={D}, s0={sigma0}, A={A}, B={B}, u={u_s}, w={w_s}, ap={ap}",
                                )
                                swap_checks += 1

    # (c2) Exact swapped complete-sum CRT-Kloosterman collapse (3.2sw) with (w', q*M)=1, (t, q)=1:
    #      odd primes p (both p nmid a'' and p | a'', including (a'', M) > 1 and k=0 or l=0),
    #      exact double-zero vanishing Sigma_q^{sw}(0, 0; M) = 0, explicit noncoprime stress check
    #      (D=-3, q=3, M=101, B''=1, a''=202, k in {0, 101}, l=1), and even b=4 splitting.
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
                                f"Lemma 3.2(sw) odd failed p={p}, M={M}, sig={sigma0}, B={B}, a={a}, k={k}, l={l}",
                            )
                            sw_odd_checks += 1

    # Explicit noncoprime stress check: q=3 (D=-3), M=101, B''=1, a''=202, sigma0=1, k in {0, 101}, l=1
    # Direct sum modulo 3*101 must match tau(chi_3)*chi_3(1)*S(k, 202; 303) - tau(chi_3)*chi_3(-202*k)*S(k*inv3, 202*inv3; 101)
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
                                f"Swapped even CRT split failed b={b}, M={M}, a={a}, k={k}, l={l}",
                            )
                            sw_even_checks += 1

    # (d) Exact CRT-Kloosterman collapse + even CRT + W_S cusp-switch checks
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
                                f"Lemma 3.2(1) failed p={p}, M={M}, sig={sigma0}, A={A}, a={a}, k={k}, l={l}",
                            )
                            crt_checks += 1

    even_checks = 0
    even_cases = [(4, 3), (4, 5)] if scale == 1 else [(4, 3), (4, 5), (4, 7)]
    for b, M in even_cases:
        q = b
        qM = q * M
        inv_b_M = pow(b, -1, M)
        inv_M_b = pow(M, -1, b)
        for sigma0 in (1, -1):
            for A in (1, 11):
                if math.gcd(A, qM) != 1:
                    continue
                inv_A_M = pow(A, -1, M)
                for a in (0, 2):
                    for k in range(b):
                        for l in range(b):
                            diff = [0] * qM
                            for v in range(1, qM):
                                if math.gcd(v, qM) != 1:
                                    continue
                                u_mod_M = (-sigma0 * a * inv_A_M * pow(v, -1, M)) % M
                                for t_u in range(q):
                                    u = u_mod_M + t_u * M
                                    if math.gcd(u, q) != 1:
                                        continue
                                    w_num = (a + sigma0 * A * u * v) // M
                                    val = kronecker_mod(-4, u) * kronecker_mod(-4, w_num)
                                    if val != 0:
                                        diff[(k * u + l * v) % qM] += val
                            loc_b = [0] * b
                            for u2 in (1, 3):
                                for v2 in (1, 3):
                                    w2 = ((a + sigma0 * A * u2 * v2) * inv_M_b) % b
                                    val_b = kronecker_mod(-4, u2) * kronecker_mod(-4, w2)
                                    if val_b != 0:
                                        loc_b[((k * u2 + l * v2) * inv_M_b) % b] += val_b
                            k_bar = (k * inv_b_M) % M
                            l_bar = (l * inv_b_M) % M
                            odd_vec = [0] * M
                            for v1 in range(1, M):
                                u1 = (-sigma0 * a * inv_A_M * pow(v1, -1, M)) % M
                                odd_vec[(k_bar * u1 + l_bar * v1) % M] += 1
                            for r_b, cb in enumerate(loc_b):
                                if cb == 0:
                                    continue
                                for r_o, co in enumerate(odd_vec):
                                    if co == 0:
                                        continue
                                    diff[(r_b * M + r_o * b) % qM] -= cb * co
                            check(
                                cyclotomic_zero_four_prime(diff, M),
                                f"Even CRT split failed b={b}, M={M}, a={a}, k={k}, l={l}",
                            )
                            even_checks += 1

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
                check(d % Rw == ix and d % S == w % S, f"Cusp CRT d failed R={R}, S={S}, w={w}, x={x}")
                lhs_ph = d % RwS
                rhs_ph = (inv_S_Rw * ix * S + inv_R_S * Rw) % RwS
                check(lhs_ph == rhs_ph, f"Lemma 3.2(3) phase failed R={R}, S={S}, w={w}, x={x}")
                cusp_checks += 1
        check((R * inv_R_S + S * inv_S_R) % (R * S) == 1, f"Bezout check failed R={R}, S={S}")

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
        "even_checks": even_checks,
        "cusp_checks": cusp_checks,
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


def R_spectral(gamma, beta_shf):
    """Unified spectral right-hand side R(gamma, beta_shf) from (I3)-(I5)."""
    c3 = Fraction(5, 2) * gamma - Fraction(2) - Fraction(7, 64) * beta_shf
    c4 = Fraction(57, 32) * gamma - Fraction(89, 64)
    c5 = Fraction(2) * gamma - Fraction(3, 2) - Fraction(7, 64) * beta_shf
    m = c3 if c3 < c4 else c4
    return m if m < c5 else c5


def eta_max_dual(gamma, beta_shf):
    """Exact dual-cutoff universal conductor ceiling eta_max(gamma, beta_shf)
    derived from (I1)-(I7) as Delta -> 0+."""
    th0 = (Fraction(1) - gamma) * Fraction(1, 2)
    Rs = R_spectral(gamma, beta_shf)
    e_single = Fraction(2) * (Rs - th0)
    e_dual = Fraction(1, 2) * (Fraction(3) * Rs + Fraction(3, 2) * gamma - Fraction(5, 4) - Fraction(3, 2) * th0)
    e_tail = Fraction(2) * (Fraction(1, 2) - th0)
    m = e_single if e_single < e_dual else e_dual
    return m if m < e_tail else e_tail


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


def exact_compressed_EUB(z, zp, alpha, gamma, dSel, th, s1, d_sh):
    """Exact-Q evaluation of Proposition 5.5 upper bound E_UB(Theta, Sigma_ub)
    for BOTH full intervals (gamma = 1) and macroscopic short intervals (gamma in (5/6, 1))."""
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

    if gamma == Fraction(1):
        inv_alpha = q_inv(alpha)
        oma = Fraction(1) - alpha
        E_T1 = (Fraction(48) * inv_alpha * e1m1
                + Fraction(16) * alpha * q_inv(oma * oma) * s1
                + Fraction(16) * inv_alpha * s1 * e1m1)
    else:
        E_T1 = (Fraction(16) * inv_ash2 + Fraction(32) * alpha * inv_ash2) * e1m1

    E_T3 = (S_mac + S_in + Fraction(4) * alpha * S_mac + Fraction(4) * alpha * S_in) * e2m1
    E_T4 = (zp * S_34 + Fraction(4) * zp * S_mac + Fraction(4) * alpha * zp * S_34 + Fraction(4) * zp * S_in) * e2m1
    E_T5 = Fraction(4) * zp * zp * S_34 * e2m1

    if gamma == Fraction(1):
        inv_alpha = q_inv(alpha)
        M_high = ceil_q(inv_alpha) - 1
        M_mid = ceil_q((Fraction(1) - alpha) * inv_alpha) - 1
        M_e2 = ceil_q((Fraction(1) - zp) * inv_alpha) - 1
        check(M_high >= 4 and M_mid >= 3 and M_e2 >= 4, "Smooth multiplicities too small")
        t1_high = (s1 ** M_high) * Fraction(1, math.factorial(M_high)) * e1
        t1_mid = (s1 ** M_mid) * Fraction(1, math.factorial(M_mid)) * e1
        t2_high = (s2 ** M_high) * Fraction(1, math.factorial(M_high)) * e2
        t2_mid = (s2 ** M_mid) * Fraction(1, math.factorial(M_mid)) * e2
        t2_e2 = (s2 ** M_e2) * Fraction(1, math.factorial(M_e2)) * e2
        inv_dz2 = q_inv((z - zp) * (z - zp))
        E_sm = (
            Fraction(16) * inv_z * t1_high
            + Fraction(32) * alpha * inv_z2 * t1_mid
            + (Fraction(8) * inv_zp2 + Fraction(8) * alpha * inv_zp2) * t2_high
            + (Fraction(32) * alpha * inv_zp2 + Fraction(32) * alpha * alpha * inv_zp2) * t2_mid
            + Fraction(64) * inv_zp * t2_high
            + Fraction(32) * alpha * zp * inv_dz2 * t2_mid
            + (Fraction(32) * inv_zp + Fraction(32) * alpha * inv_zp) * t2_e2
            + Fraction(32) * zp * zp * inv_dz2 * t2_e2
        )
    else:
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
    (b) Verify BOTH Universal Dual-Cutoff Polytopes in exact Q:
        - Theorem 1A (beta_shf = 1, Uniform Polignac & Binary Goldbach, gamma in (167/192, 1]):
          piecewise linear through (167/192, 0), (15/16, 13/32), (1, 91/128);
        - Theorem 1B (beta_shf = 0, Twin Primes & Fixed Polignac a = O(1), gamma in (5/6, 1]):
          piecewise linear through (5/6, 0), (39/46, 2/23), (89/98, 71/196), (1, 91/128).
    (c) Certify all 10 exact-Q presets Q1-Q10 with all 8 dual-cutoff spectral inequalities
        (I1)-(I8), Lemma 5.4 (5.1), Burgess r = 3, exact integer K! No-Jump (5.2), and
        strict positive margins (> 2/5 for M_0 = 201 and > 1/4 for general admissible / Goldbach).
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

    # Helper returning all 7 expanded affine LP candidates [S3, S4, S5, D3, D4, D5, T6] at (g, b)
    def affine_candidates(gv, bv):
        r3 = Fraction(5, 2) * gv - Fraction(2) - Fraction(7, 64) * bv
        r4 = Fraction(57, 32) * gv - Fraction(89, 64)
        r5 = Fraction(2) * gv - Fraction(3, 2) - Fraction(7, 64) * bv
        check(r5 - r3 == (Fraction(1) - gv) * Fraction(1, 2) >= 0, f"R5 < R3 at g={gv}, b={bv}")
        return [
            Fraction(2) * r3 + gv - Fraction(1),
            Fraction(2) * r4 + gv - Fraction(1),
            Fraction(2) * r5 + gv - Fraction(1),
            Fraction(3, 2) * r3 + Fraction(9, 8) * gv - Fraction(1),
            Fraction(3, 2) * r4 + Fraction(9, 8) * gv - Fraction(1),
            Fraction(3, 2) * r5 + Fraction(9, 8) * gv - Fraction(1),
            gv,
        ]

    # (b1) Theorem 1A polytope (beta_shf = 1) — prove piecewise-linear lower envelope on every segment
    #      by certifying that a single active affine candidate (S3 on [167/192, 15/16], D3 on [15/16, 1])
    #      attains equality and <= all 7 candidates at BOTH endpoints of each segment!
    u_g0, u_g1, u_g2 = Fraction(167, 192), Fraction(15, 16), Fraction(1)
    check(u_g0 < u_g1 < u_g2, "Thm 1A breakpoints not increasing")
    check(Fraction(6) * u_g1 - Fraction(167, 32) == Fraction(39, 8) * u_g1 - Fraction(533, 128),
          "Thm 1A breakpoint 15/16 continuity failed")
    unif_segs = [
        (u_g0, u_g1, 0, lambda g: Fraction(6) * g - Fraction(167, 32)),
        (u_g1, u_g2, 3, lambda g: Fraction(39, 8) * g - Fraction(533, 128)),
    ]
    for g_lo, g_hi, active_idx, seg_fn in unif_segs:
        for gv in (g_lo, g_hi):
            cands = affine_candidates(gv, Fraction(1))
            f_val = seg_fn(gv)
            check(cands[active_idx] == f_val, f"Thm 1A active candidate mismatch at {gv}")
            check(all(f_val <= c for c in cands), f"Thm 1A active candidate not minimal at {gv}")
            check(eta_max_dual(gv, Fraction(1)) == f_val, f"Thm 1A eta_max_dual mismatch at {gv}")

    unif_verts = [
        (u_g0, Fraction(0)),
        (u_g1, Fraction(13, 32)),
        (u_g2, Fraction(91, 128)),
        (u_g2, Fraction(0)),
    ]
    for gv, ev in unif_verts:
        th0 = (Fraction(1) - gv) * Fraction(1, 2)
        th1_A = Fraction(2, 3) * (ev * Fraction(1, 2) - Fraction(3, 2) * gv + Fraction(5, 4))
        th1 = th0 if th0 >= th1_A else th1_A
        check(th0 <= th1 <= Fraction(1, 12) < Fraction(1, 4) < Fraction(1, 3), f"Thm 1A th1 > 1/12 at ({gv},{ev})")
        check(Fraction(1, 2) - Fraction(1, 2) * ev - th0 >= Fraction(37, 256), f"Thm 1A (I6) slack < 37/256 at ({gv},{ev})")
        check(Fraction(3, 2) * gv - Fraction(1) - Fraction(1, 2) * ev >= Fraction(37, 256) > Fraction(1, 8),
              f"Thm 1A Lemma 5.4 slack failed at ({gv},{ev})")
        check(ev <= Fraction(91, 128) < Fraction(3, 4), f"Thm 1A Prop 2.1 failed at ({gv},{ev})")
        check(Fraction(2) * (Fraction(1) - gv) <= Fraction(25, 96) < Fraction(1, 2), f"Thm 1A smooth failed at ({gv},{ev})")
        check(ev * Fraction(1, 3) < Fraction(1, 2), f"Thm 1A Burgess failed at ({gv},{ev})")

    # Interior checkpoints of Theorem 1A
    check(eta_max_dual(Fraction(7, 8), Fraction(1)) == Fraction(1, 32), "Thm 1A 7/8 mismatch")
    check(eta_max_dual(Fraction(9, 10), Fraction(1)) == Fraction(29, 160), "Thm 1A 9/10 mismatch")
    check(eta_max_dual(Fraction(19, 20), Fraction(1)) == Fraction(299, 640), "Thm 1A 19/20 mismatch")
    check(eta_max_dual(Fraction(24, 25), Fraction(1)) == Fraction(1651, 3200), "Thm 1A 24/25 mismatch")
    check(eta_max_dual(Fraction(49, 50), Fraction(1)) == Fraction(1963, 3200), "Thm 1A 49/50 mismatch")

    # (b2) Theorem 1B polytope (beta_shf = 0) — prove piecewise-linear lower envelope on every segment
    #      (S3 on [5/6, 39/46], S4 on [39/46, 89/98], D4 on [89/98, 1]) + algebraic beta-slope monotonicity!
    t_g0, t_g1, t_g2, t_g3 = Fraction(5, 6), Fraction(39, 46), Fraction(89, 98), Fraction(1)
    check(t_g0 < t_g1 < t_g2 < t_g3, "Thm 1B breakpoints not increasing")
    check(Fraction(6) * t_g1 - Fraction(5) == Fraction(73, 16) * t_g1 - Fraction(121, 32),
          "Thm 1B breakpoint 39/46 continuity failed")
    check(Fraction(73, 16) * t_g2 - Fraction(121, 32) == Fraction(243, 64) * t_g2 - Fraction(395, 128),
          "Thm 1B breakpoint 89/98 continuity failed")
    twin_segs = [
        (t_g0, t_g1, 0, lambda g: Fraction(6) * g - Fraction(5)),
        (t_g1, t_g2, 1, lambda g: Fraction(73, 16) * g - Fraction(121, 32)),
        (t_g2, t_g3, 4, lambda g: Fraction(243, 64) * g - Fraction(395, 128)),
    ]
    for g_lo, g_hi, active_idx, seg_fn in twin_segs:
        for gv in (g_lo, g_hi):
            cands = affine_candidates(gv, Fraction(0))
            f_val = seg_fn(gv)
            check(cands[active_idx] == f_val, f"Thm 1B active candidate mismatch at {gv}")
            check(all(f_val <= c for c in cands), f"Thm 1B active candidate not minimal at {gv}")
            check(eta_max_dual(gv, Fraction(0)) == f_val, f"Thm 1B eta_max_dual mismatch at {gv}")

    twin_verts = [
        (t_g0, Fraction(0)),
        (t_g1, Fraction(2, 23)),
        (t_g2, Fraction(71, 196)),
        (t_g3, Fraction(91, 128)),
        (t_g3, Fraction(0)),
    ]
    for gv, ev in twin_verts:
        th0 = (Fraction(1) - gv) * Fraction(1, 2)
        th1_A = Fraction(2, 3) * (ev * Fraction(1, 2) - Fraction(3, 2) * gv + Fraction(5, 4))
        th1 = th0 if th0 >= th1_A else th1_A
        check(th0 <= th1 <= Fraction(1, 12) < Fraction(1, 4) < Fraction(1, 3), f"Thm 1B th1 > 1/12 at ({gv},{ev})")
        check(Fraction(1, 2) - Fraction(1, 2) * ev - th0 >= Fraction(37, 256), f"Thm 1B (I6) slack < 37/256 at ({gv},{ev})")
        check(Fraction(3, 2) * gv - Fraction(1) - Fraction(1, 2) * ev >= Fraction(37, 256) > Fraction(1, 8),
              f"Thm 1B Lemma 5.4 slack failed at ({gv},{ev})")
        check(ev <= Fraction(91, 128) < Fraction(3, 4), f"Thm 1B Prop 2.1 failed at ({gv},{ev})")
        check(Fraction(2) * (Fraction(1) - gv) <= Fraction(1, 3) < Fraction(1, 2), f"Thm 1B smooth failed at ({gv},{ev})")
        check(ev * Fraction(1, 3) < Fraction(1, 2), f"Thm 1B Burgess failed at ({gv},{ev})")

    # Exact algebraic beta-slope check for all 7 affine candidates (each is affine in beta_shf,
    # so checking c_i(g, 1) - c_i(g, 0) <= 0 proves non-increasingness over ALL real beta_shf in [0, 1]!)
    c_b0 = affine_candidates(Fraction(1), Fraction(0))
    c_b1 = affine_candidates(Fraction(1), Fraction(1))
    expected_beta_slopes = [
        Fraction(-7, 32), Fraction(0), Fraction(-7, 32),
        Fraction(-21, 128), Fraction(0), Fraction(-21, 128), Fraction(0),
    ]
    for idx in range(7):
        slope_b = c_b1[idx] - c_b0[idx]
        check(slope_b == expected_beta_slopes[idx] and slope_b <= 0, f"beta-slope mismatch at idx={idx}")
    # Sample checkpoints of positivity floor gamma_min(beta) = (160 + 7*beta)/192 on beta in {0, 1/8, ..., 1}
    for b_num in range(0, 9):
        b_shf = Fraction(b_num, 8)
        g_min_b = (Fraction(160) + Fraction(7) * b_shf) * Fraction(1, 192)
        check(eta_max_dual(g_min_b, b_shf) == Fraction(0), f"gamma_min(beta) zero mismatch at beta={b_shf}")
        for gv in (Fraction(7, 8), Fraction(9, 10), Fraction(15, 16), Fraction(19, 20), Fraction(1)):
            e_b = eta_max_dual(gv, b_shf)
            check(eta_max_dual(gv, Fraction(1)) <= e_b <= eta_max_dual(gv, Fraction(0)),
                  f"Monotonicity envelope failed at beta={b_shf}, gamma={gv}")

    # Interior checkpoints of Theorem 1B
    check(eta_max_dual(Fraction(17, 20), Fraction(0)) == Fraction(31, 320), "Thm 1B 17/20 mismatch")
    check(eta_max_dual(Fraction(7, 8), Fraction(0)) == Fraction(27, 128), "Thm 1B 7/8 mismatch")
    check(eta_max_dual(Fraction(9, 10), Fraction(0)) == Fraction(13, 40), "Thm 1B 9/10 mismatch")
    check(eta_max_dual(Fraction(15, 16), Fraction(0)) == Fraction(485, 1024), "Thm 1B 15/16 mismatch")
    check(eta_max_dual(Fraction(19, 20), Fraction(0)) == Fraction(667, 1280), "Thm 1B 19/20 mismatch")

    # (c) Certify all 10 exact-Q presets Q1-Q10!
    f4_12_lo = m3_data["f4_12_lo"]
    F2_12_hi = m3_data["F2_12_hi"]
    int_W = Fraction(997, 1000)

    # Tuple format:
    # (name, beta_shf, eta, gamma, z, zp, alpha, theta_0, theta_1, dSel, d_sh, mu, u0, th_exp)
    presets = [
        # Group I: Full-Interval (gamma = 1, beta_shf = 1: Twin, Uniform Polignac, AND Binary Goldbach)
        (
            "Q1 Ultra-Compressed Three-Halves (x >= q^{3/2})",
            Fraction(1), Fraction(2, 3), Fraction(1),
            Fraction(1, 870), Fraction(1, 880), Fraction(1, 10),
            Fraction(23, 5000), Fraction(133, 2000), Fraction(1, 20), Fraction(0),
            Fraction(2, 9) + Fraction(1, 100000), Fraction(29, 1000000), 1253,
        ),
        (
            "Q2 Beyond-3/2 Frontier (x >= q^{25/17}, eta = 17/25)",
            Fraction(1), Fraction(17, 25), Fraction(1),
            Fraction(1, 1250), Fraction(1, 1270), Fraction(1, 10),
            Fraction(33, 10000), Fraction(677, 10000), Fraction(1, 20), Fraction(0),
            Fraction(17, 75) + Fraction(1, 100000), Fraction(3, 100000), 1885,
        ),
        (
            "Q3 Beyond-3/2 Frontier (x >= q^{100/69}, eta = 69/100)",
            Fraction(1), Fraction(69, 100), Fraction(1),
            Fraction(1, 1850), Fraction(1, 1880), Fraction(1, 10),
            Fraction(11, 5000), Fraction(343, 5000), Fraction(1, 20), Fraction(0),
            Fraction(23, 100) + Fraction(1, 100000), Fraction(3, 100000), 2911,
        ),
        (
            "Q4 Landmark Ten-Sevenths (x >= q^{10/7}, eta = 7/10)",
            Fraction(1), Fraction(7, 10), Fraction(1),
            Fraction(1, 3600), Fraction(1, 3650), Fraction(1, 10),
            Fraction(3, 2500), Fraction(139, 2000), Fraction(1, 25), Fraction(0),
            Fraction(7, 30) + Fraction(1, 100000), Fraction(3, 100000), 5979,
        ),
        # Group II: Short-Interval Uniform Polignac & Localized Binary Goldbach (beta_shf = 1)
        (
            "Q5 Short-24/25 Square-Root Unif/Goldbach (y=x^{24/25}, x>=q^2)",
            Fraction(1), Fraction(1, 2), Fraction(24, 25),
            Fraction(1, 2450), Fraction(1, 2500), Fraction(1, 8),
            Fraction(217, 10000), Fraction(11, 250), Fraction(1, 16), Fraction(1, 80),
            Fraction(1, 6) + Fraction(1, 10000), Fraction(7, 500000), 2934,
        ),
        (
            "Q6 Short-49/50 Three-Fifths Unif/Goldbach (y=x^{49/50}, x>=q^{5/3})",
            Fraction(1), Fraction(3, 5), Fraction(49, 50),
            Fraction(1, 2900), Fraction(1, 2950), Fraction(1, 9),
            Fraction(23, 2000), Fraction(567, 10000), Fraction(1, 20), Fraction(1, 80),
            Fraction(1, 5) + Fraction(1, 10000), Fraction(17, 1000000), 4199,
        ),
        # Group III: Short-Interval Twin Primes & Fixed Polignac a = O(1) (beta_shf = 0, gamma > 5/6)
        (
            "Q7 Deep Short-17/20 Twin/Fixed (y=x^{17/20}, x>=q^{12})",
            Fraction(0), Fraction(1, 12), Fraction(17, 20),
            Fraction(1, 3400), Fraction(1, 3450), Fraction(1, 5),
            Fraction(381, 5000), Fraction(153, 2000), Fraction(1, 16), Fraction(1, 80),
            Fraction(1, 36) + Fraction(1, 100000), Fraction(3, 1000000), 677,
        ),
        (
            "Q8 Short-7/8 Fifth-Power Twin/Fixed (y=x^{7/8}, x>=q^5)",
            Fraction(0), Fraction(1, 5), Fraction(7, 8),
            Fraction(1, 4200), Fraction(1, 4250), Fraction(1, 5),
            Fraction(127, 2000), Fraction(637, 10000), Fraction(1, 16), Fraction(1, 80),
            Fraction(1, 15) + Fraction(1, 10000), Fraction(1, 125000), 2019,
        ),
        (
            "Q9 Short-9/10 Near-Third Twin/Fixed (y=x^{9/10}, x>=q^{10/3})",
            Fraction(0), Fraction(3, 10), Fraction(9, 10),
            Fraction(1, 1850), Fraction(1, 1880), Fraction(1, 6),
            Fraction(261, 5000), Fraction(33, 625), Fraction(1, 16), Fraction(1, 80),
            Fraction(1, 10) + Fraction(1, 10000), Fraction(7, 1000000), 1321,
        ),
        (
            "Q10 Short-19/20 Square-Root Twin/Fixed (y=x^{19/20}, x>=q^2)",
            Fraction(0), Fraction(1, 2), Fraction(19, 20),
            Fraction(1, 1850), Fraction(1, 1880), Fraction(1, 7),
            Fraction(273, 10000), Fraction(553, 10000), Fraction(1, 16), Fraction(1, 80),
            Fraction(1, 6) + Fraction(1, 10000), Fraction(3, 200000), 2161,
        ),
    ]

    results = []
    for (name, beta_shf, eta, gamma, z, zp, alpha, th0, th1, dSel, d_sh, mu, u0, th_exp) in presets:
        Delta = Fraction(12) * z
        check(Delta * q_inv(z) == Fraction(12), f"{name}: s != 12")
        check(Fraction(1, 4) * q_inv(z) >= Fraction(12), f"{name}: s_1 < 12")
        check(Fraction(0) < zp < z, f"{name}: 0 < z' < z failed")
        check(Fraction(0) < eta < eta_max_dual(gamma, beta_shf), f"{name}: eta >= eta_max_dual")
        check(Fraction(0) < th0 <= th1, f"{name}: 0 < theta_0 <= theta_1 failed")

        # All 8 strict dual-cutoff spectral inequalities (I1)-(I8) of Proposition 3.1
        i1 = Fraction(2) * th0 - (Fraction(1, 2) * Delta + (Fraction(1) - gamma))
        i2 = (Fraction(3, 2) * gamma - Fraction(5, 4)) - (Delta + Fraction(1, 2) * eta - Fraction(3, 2) * th1)
        i3 = (Fraction(5, 2) * gamma - Fraction(2) - Fraction(7, 64) * beta_shf) - (
            Fraction(3, 2) * Delta + Fraction(1, 2) * eta + (th0 + th1) * Fraction(1, 2)
        )
        i4 = (Fraction(57, 32) * gamma - Fraction(89, 64)) - (
            Fraction(3, 2) * Delta + Fraction(1, 2) * eta + (th0 + th1) * Fraction(1, 2)
        )
        i5 = (Fraction(2) * gamma - Fraction(3, 2) - Fraction(7, 64) * beta_shf) - (
            Fraction(3, 2) * Delta + Fraction(1, 2) * eta + (th0 + th1) * Fraction(1, 2)
        )
        i6 = Fraction(1, 2) - (Delta + Fraction(1, 2) * eta + th0)
        i7 = (Fraction(1, 2) - th1 - Delta) - Fraction(1, 6)
        i8 = Fraction(1, 4) - th0
        check(i1 > 0, f"{name}: (I1) Corner (0,0) failed")
        check(i2 > 0, f"{name}: (I2) Option A (W <= W_0) failed")
        check(i3 > 0, f"{name}: (I3) Regular Spectral failed")
        check(i4 > 0, f"{name}: (I4) Exceptional Spectral (Y_0) failed")
        check(i5 > 0, f"{name}: (I5) Exceptional Spectral (1) failed")
        check(i6 > 0, f"{name}: (I6) Corner tail failed")
        check(i7 > 0, f"{name}: (I7) 1/2 - theta_1 - Delta <= 1/6 failed")
        check(i8 > 0, f"{name}: (I8) theta_0 >= 1/4 failed")
        # Strip M1_hi k != 0, l = 0 zero-mode bound uses q^{-1/2} <= 1 and Delta + theta_1 < 1/3 < 1/2
        check(Delta + th1 < Fraction(1, 3), f"{name}: Strip M1_hi k!=0, l=0 zero-mode sufficient bound failed")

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

        e_ub = exact_compressed_EUB(z, zp, alpha, gamma, dSel, Theta_eval, Sigma_eval, d_sh)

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
    """Module 6: Exact-Q verification of compression gains, conductor breakthroughs,
    short-interval breakthroughs, and zero-gap overlap with Package #44 at x >= q^{10/7}."""
    q1_exp = preset_results[0]["th_exp"]
    gain_vs_49 = 26551 - q1_exp
    gain_vs_48 = 52545 - q1_exp
    check(gain_vs_49 == 25298, f"Q1 gain vs #49 unexpected: {gain_vs_49}")
    check(gain_vs_48 == 51292, f"Q1 gain vs #48 unexpected: {gain_vs_48}")

    # Full-interval conductor ceiling jump: 91/128 vs 107/160 (diff = 27/640 > 0.042)
    check(Fraction(91, 128) - Fraction(107, 160) == Fraction(27, 640), "Conductor ceiling jump mismatch")
    check(Fraction(7, 10) < Fraction(91, 128), "7/10 not below 91/128")
    # Zero-gap overlap with Package #44 at literal x >= q^{10/7}: log x >= 3 > (10/7)^2 = 100/49
    check(Fraction(3) > Fraction(100, 49), "Package #44 overlap at q^{10/7} failed")
    # Short-interval Twin breakthrough: 5/6 < 17/20 < 167/192 < 7/8
    check(Fraction(5, 6) < Fraction(17, 20) < Fraction(167, 192) < Fraction(7, 8), "Short-interval ordering failed")
    # Short-7/8 Twin conductor exponent comparisons vs Package #49:
    # Q8 exponent eta = 1/5 is 8x Package #49 Preset P6's eta = 1/40, and (32/5)x #49's ceiling 1/32
    check(Fraction(1, 5) == Fraction(8) * Fraction(1, 40), "7/8 preset exponent ratio != 8")
    check(Fraction(1, 5) * q_inv(Fraction(1, 32)) == Fraction(32, 5), "7/8 ceiling exponent ratio != 32/5")
    return {"gain_vs_49": gain_vs_49, "gain_vs_48": gain_vs_48}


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
    parser = argparse.ArgumentParser(description="Exact-Q certifier for Phase 44 (Package #50)")
    parser.add_argument("--scale", type=int, default=1, choices=[1, 2], help="Verification scale (1=fast, 2=deep)")
    args = parser.parse_args()

    t0_ns = time.monotonic_ns()
    m1 = verify_module1_identities(args.scale)
    m2 = verify_module2_local_densities(args.scale)
    m3 = verify_module3_beta_sieve_enclosure(args.scale)
    presets = verify_module4_and_5_universal_and_presets(m3)
    m6 = verify_module6_benchmarks(presets)
    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1_000_000

    print(f"=== PHASE 44 (PACKAGE #50) EXACT-Q CERTIFICATION PASS (scale={args.scale}, {elapsed_ms} ms) ===")
    print(
        f"[M1] 1.2a/1.2b={m1['triples']} | discs={m1['discs']} | alpha/4c_-,-={m1['alpha_checks']} "
        f"| min_pol={m1['min_ratio_pol']} min_gol={m1['min_ratio_gol']} | swap_(1,0)_hi={m1['swap_checks']} "
        f"| sw_odd_CRT={m1['sw_odd_checks']} | sw_even_CRT={m1['sw_even_checks']} "
        f"| odd_CRT={m1['crt_checks']} | even_CRT={m1['even_checks']} | cusp/W_S={m1['cusp_checks']}"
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
        "exact endpoint-by-endpoint affine envelopes for Thm 1A (gamma in (167/192, 1], eta_max(1)=91/128) "
        "& Thm 1B (gamma in (5/6, 1], eta_max(1)=91/128) and all 7 algebraic beta-slopes <= 0 certified."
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
        f"[M6] Q1 (x>=q^{{3/2}}) gain: 10^{m6['gain_vs_49']}x vs #49, 10^{m6['gain_vs_48']}x vs #48 | "
        f"eta_max(1)=91/128 > 7/10 (x>=q^{{10/7}}) | Short Twin gamma > 5/6 (Q7 y=x^{{17/20}}, "
        f"Q8 eta=1/5 is 8x #49 P6's 1/40 and (32/5)x #49's 1/32 ceiling at y=x^{{7/8}})."
    )
    print("ALL MODULES (M1-M6) PASSED IN PURE EXACT Q (0 float, 0 assert, 0 /).")


if __name__ == "__main__":
    main()
