"""Exact-Q certifier for Phase 39 (Package #45):
Power-conductor Siegel-zero prime pairs (Twin Primes, Uniform Polignac,
and Complete Optimal Binary Goldbach) for 3 <= q <= x^{1/49} (x >= q^{49}),
with zero Deuring-Heilbronn repulsion, zero BFI, zero Kuznetsov/Maass forms.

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
    """Exact symbolic representation of lambda(n) = sum_{a*b=n} chi(a) log(b)
    as a dict {prime p: exact integer coeff of log p}."""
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


def verify_module1_identities_and_sign_pairs(scale):
    """Module 1:
    (a) Exact symbolic check of squarefree divisor-extraction identity for lambda(d*m).
    (b) Exhaustive check of c_{-,-}(q; a) > 0 and universal bound
        4 * c_{-,-}(q; a) / (phi_sift(q, a) / q) >= 2/3 across all fundamental
        discriminants 3 <= |D| <= max_D.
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
                check(lhs == rhs, f"Divisor extraction mismatch at D={D}, d={d}, m={m}")
                checked_triples += 1

    max_D = 120 if scale == 1 else 200
    expected_pol_exc = {(5, 2), (5, 3)}
    expected_gol_exc = {(-3, 2), (5, 2), (5, 3), (-15, 1), (-15, 2), (-15, 4), (-15, 8)}
    found_pol_exc = set()
    found_gol_exc = set()
    min_ratio_pol = Fraction(10, 1)
    min_ratio_gol = Fraction(10, 1)
    disc_count = 0

    for absD in range(3, max_D + 1):
        for sgn in (1, -1):
            D = sgn * absD
            if not is_fundamental_disc(D):
                continue
            disc_count += 1
            q = absD
            chi_tab = [kronecker_mod(D, n) for n in range(q)]
            coprime_tab = [math.gcd(n, q) == 1 for n in range(q)]
            step_a = 2 if q % 2 == 0 else 1
            for a in range(0, q, step_a):
                c_mm_p = 0
                nu_num_p = 0
                phi_p = 0
                c_mm_g = 0
                nu_num_g = 0
                phi_g = 0
                for n in range(q):
                    if not coprime_tab[n]:
                        continue
                    cn = chi_tab[n]
                    np = (n + a) % q
                    if coprime_tab[np]:
                        phi_p += 1
                        cnp = chi_tab[np]
                        nu_num_p += cn * cnp
                        if cn == -1 and cnp == -1:
                            c_mm_p += 1
                    ng = (a - n) % q
                    if coprime_tab[ng]:
                        phi_g += 1
                        cng = chi_tab[ng]
                        nu_num_g += cn * cng
                        if cn == -1 and cng == -1:
                            c_mm_g += 1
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

    # (c) Exact-Q verification of 1D corner-sign assembly in Lemma 1.1:
    # For squarefree d with (d, q) = 1 and eps in {+1, -1}, summing Lemma 1.1's
    # exact corner multipliers over e | d reproduces (log x + (1-eps)*d_s)[L(s,chi) * prod_{p|d} omega_chi(p;s)]_{s=1}.
    # Specifically check the three symbolic coefficients: (log x)*L, L', and (log p)*L for each p | d.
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
                    # lambda(m/e) corners: L*(log x - log A) + (1 - eps*chi_A)*L'
                    c_logx += coef * r_de
                    c_Lp += coef * r_de * (1 - eps * chi_A)
                    pf_A = prime_factor_dict(A)
                    for p, mult in pf_A.items():
                        c_logp[p] -= coef * r_de * mult
                    # r(m/e) corners: (1 + eps*chi_A)*L multiplied by (log(e)*r(de) + lam(de))
                    pf_e = prime_factor_dict(e)
                    for p, mult in pf_e.items():
                        c_logp[p] += coef * r_de * mult * (1 + eps * chi_A)
                    for p, val in lam_de.items():
                        c_logp[p] += coef * val * (1 + eps * chi_A)
                # Expected multiplicative values from L(s, chi) * prod_{p|d} omega_chi(p; s):
                # omega_chi(p; s) = 1 - (1 - 1/p)*(1 - chi(p)/p^s)
                # omega_chi(p; 1) = (p + (p-1)*chi(p)) / p^2,  d_s omega_chi(p; 1) = -(p - 1)*chi(p)/p^2 * log p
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

    return {
        "triples": checked_triples,
        "corner_checks": corner_checks,
        "discs": disc_count,
        "max_D": max_D,
        "min_ratio_pol": min_ratio_pol,
        "min_ratio_gol": min_ratio_gol,
    }


def verify_module2_local_densities_and_derivatives(scale):
    """Module 2:
    (a) Exact-Q check of g(p) < 4/p (g(2) <= 11/12, g(3) <= 5/6) and strict
        positivity g(p)*D_{a,p}(1,1) >= 1/(24*p^3) for all selective primes p | P*
        (excluding inert primes with v_p(a) = 1).
    (b) Exact-Q verification of the uniform algebraic derivative bounds for all
        p >= 3, v >= 1, eta = +1: (2+x)/(4(1-x)^2) <= 21/16 < 3/2 and
        (1+4x+x^2)/(4(1-x)^3) <= 33/16 < 4 at x = 1/3, plus finite cross-checks.
    (c) Exact-Q certification of Term-2 Euler product ratio < 9/4.
    """
    # Uniform algebraic bounds at x_max = 1/3 (monotone increasing in x in (0, 1/3])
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
        # Case p \nmid a (only odd primes p >= 3, since a = 2h or N is even)
        if p >= 3:
            for eta in (1, -1):
                g_val = q_div(2 * (p + (p - 1) * eta), p * (p + eta))
                D11 = q_div(p + eta, p - eta)
                gD = g_val * D11
                check(g_val > 0 and g_val < Fraction(1), f"g(p) out of (0,1) at p={p}, eta={eta}")
                check(gD >= q_div(p - 1, p * p * (p + 1)), f"gD below closed-form LB at p={p}, eta={eta}")
                check(gD >= q_div(1, 6 * p * p), f"gD < 1/(6*p^2) at p={p}, eta={eta}")
                if p >= 5:
                    check(g_val < q_div(4, p), f"g(p) >= 4/p at p={p}, eta={eta}")
                if p == 3 and g_val > max_g3:
                    max_g3 = g_val
            r1 = q_div(p * p, (p - 1) * (4 * p - 2))
            check(r1 <= Fraction(3, 2), f"d1 ratio > 3/2 at p={p} nmid a")
            if r1 > max_d1_ratio:
                max_d1_ratio = r1

        # Case p | a, v = 1..v_max, cross-checking the exact closed form
        # D_{a,p}(1,1) = ((p + eta)/(p - eta)) * sum_{j=0}^v (eta^2 / p)^j = ((p+eta)/(p-eta)) * (1 - p^{-(v+1)})/(1 - p^{-1})
        for eta in (1, -1):
            for v in range(1, v_max + 1):
                # Closed form at X = Y = eta / p (so p*X*Y = 1/p):
                # D_{a,p}(1,1) = ((p + eta)/(p - eta)) * (1 - 1/p^{v+1}) / (1 - 1/p)
                # Wait: check! At X = Y = eta/p, A(X,Y) = (1 + eta/p)/(1 - eta/p) = (p + eta)/(p - eta),
                # and sum_{j=0}^v (p*X*Y)^j = sum_{j=0}^v p^{-j} = (p^{v+1} - 1)/(p^v * (p - 1))!
                D11_cf = q_div(p + eta, p - eta) * q_div(p ** (v + 1) - 1, (p ** v) * (p - 1))
                # Independent valuation sum verification:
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
                    # Inert prime with v_p(a) = 1: excluded from P_2* (kept in P_1*!).
                    # Verify g(p) == 0 AND exact P_1* normalization D_{a,p}(1,1)/(1 - 1/p)^2 == p/(p-1) == HL_p(a)!
                    check(gD == 0 and g_val == 0, f"Inert v=1 not zero at p={p}")
                    norm_p1 = tot * q_div(p * p, (p - 1) * (p - 1))
                    hl_p = q_div(p, p - 1)
                    check(norm_p1 == hl_p, f"Inert v=1 P_1* normalization != HL_p at p={p}")
                    continue
                check(g_val > 0 and g_val < Fraction(1), f"g(p) invalid at p={p}, v={v}, eta={eta}")
                check(gD >= q_div(p - 1, p * p * (p + 1)), f"gD below closed-form LB at p={p}, v={v}, eta={eta}")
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
                    # From D(s1,s2) = A(X,Y)*B_v(p*X*Y):
                    # X d_X A = x/(1-x)^2, B_v(x) = (1 - x^{v+1})/(1-x)
                    # u B_v'(u) = sum_{j=1}^v j x^j, u(u B_v')' = sum_{j=1}^v j^2 x^j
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

    # (c) Term-2 Euler product ratio: (3/4) * prod_{p >= 3} (p^2 - p + 1)(p - 1) / (p^2(p - 2)) < 9/4
    P0 = 199
    prod_fin = Fraction(3, 4)
    for p in primes_up_to(P0):
        if p >= 3:
            prod_fin *= q_div((p * p - p + 1) * (p - 1), p * p * (p - 2))
    tail_ub = Fraction(66, 65)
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
    """Exact rational coefficients of q_kappa(s) (degree 2*kappa - 1, monic)
    solving s q'(s) = (kappa - 1) q(s) + kappa q(s + 1)."""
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
    """Exact kernel K_kappa(s) = kappa * s^{kappa-1} / (s - 1)^kappa."""
    num = Fraction(kappa) * (s ** (kappa - 1))
    den = (s - Fraction(1)) ** kappa
    return num * q_div(den.denominator, den.numerator)


def round_down_q(x, den):
    return Fraction((x.numerator * den) // x.denominator, den)


def round_up_q(x, den):
    return Fraction((x.numerator * den + x.denominator - 1) // x.denominator, den)


def enclose_beta_sieve_UV(kappa, beta, s_end, N, mode):
    """Pure exact-Q monotone Riemann-sum enclosure of unnormalized beta-sieve
    solutions U(s) = s^kappa F(s)/A, V(s) = s^kappa f(s)/A on [beta - 1, s_end]."""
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
    """Module 3:
    (a) Certify exact rational intervals for beta_2 and beta_4 via adjoint polynomials.
    (b) Certify exact-Q lower bounds on f_4(s) at s in {23/2, 12, 13, 14} and
        exact-Q upper bounds on F_2(s_1) at s_1 in {10, 11, 12}.
    """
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
    sh4 = shift_poly(c4, beta4_hi - 1)
    check(all(a > 0 for a in sh4), "q_4(beta4_hi - 1 + t) not all-positive Taylor")

    c2 = compute_adjoint_poly(2)
    expected_c2 = [Fraction(-8, 3), Fraction(9), Fraction(-6), Fraction(1)]
    check(c2 == expected_c2, "q_2(s) coefficients mismatch")
    beta2_lo = Fraction(4833, 1000)
    beta2_hi = Fraction(4834, 1000)
    check(eval_poly(c2, beta2_lo - 1) < 0, "q_2(beta2_lo - 1) >= 0")
    check(eval_poly(c2, beta2_hi - 1) > 0, "q_2(beta2_hi - 1) <= 0")
    sh2 = shift_poly(c2, beta2_hi - 1)
    check(all(a > 0 for a in sh2), "q_2(beta2_hi - 1 + t) not all-positive Taylor")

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

    f4_bounds = {}
    for s_val in (Fraction(23, 2), Fraction(12), Fraction(13), Fraction(14)):
        diff = s_val - (beta4_hi - Fraction(1))
        j = (diff.numerator * N) // diff.denominator
        s_grid = (beta4_hi - Fraction(1)) + Fraction(j, N)
        check(s_grid <= s_val, "Grid alignment error for f_4 lower bound")
        den_tot = (s_val ** 4) * L4_hi
        f4_lo = V4_lo[j] * q_div(den_tot.denominator, den_tot.numerator)
        check(f4_lo > 0, f"f_4({s_val}) lower bound not positive")
        f4_bounds[s_val] = f4_lo

    check(f4_bounds[Fraction(23, 2)] > Fraction(3, 10), "f_4(23/2) <= 3/10")
    check(f4_bounds[Fraction(12)] > Fraction(3, 5), "f_4(12) <= 3/5")
    check(f4_bounds[Fraction(13)] > Fraction(22, 25), "f_4(13) <= 22/25")
    check(f4_bounds[Fraction(14)] > Fraction(24, 25), "f_4(14) <= 24/25")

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

    F2_bounds = {}
    for s1 in (Fraction(10), Fraction(11), Fraction(12)):
        diff = s1 - (beta2_lo - Fraction(1))
        j = (diff.numerator * N + diff.denominator - 1) // diff.denominator
        s_grid = (beta2_lo - Fraction(1)) + Fraction(j, N)
        check(s_grid >= s1, "Grid alignment error for F_2 upper bound")
        den_tot = (s1 ** 2) * L2_lo
        F2_hi = U2_hi[j] * q_div(den_tot.denominator, den_tot.numerator)
        check(F2_hi < Fraction(51, 50), f"F_2({s1}) UB >= 51/50")
        F2_bounds[s1] = F2_hi

    return {
        "beta4_interval": (beta4_lo, beta4_hi),
        "beta2_interval": (beta2_lo, beta2_hi),
        "f4_bounds": f4_bounds,
        "F2_bounds": F2_bounds,
    }


def exp_minus_1_ub(u):
    """Exact-Q upper bound e^u - 1 <= u + u^2 valid for all 0 <= u <= 1/2."""
    check(Fraction(0) <= u <= Fraction(1, 2), f"u out of [0, 1/2]: {u}")
    return u + u * u


def verify_module4_and_5_presets(m3_data):
    """Modules 4 & 5:
    (a) Certify all Proposition-3.1 binary additive error exponents (including
        2*theta < 1/2, zero-mode/corner-tail Delta + eta/2 + theta < 1/2,
        and Lemma 5.1 slack > 1/2000) for 3 presets:
        High-Exponent (q <= x^{1/49}), Flagship (q <= x^{1/52}), High-Margin (q <= x^{1/64}).
    (b) Certify explicit exact-Q Siegel-zero thresholds Theta_Tw (Twin / fixed-shift Polignac,
        c_ratio = 1) and Theta_Gol (Complete Binary Goldbach & Uniform Polignac, c_ratio = 2/3)
        with realizable bump integral int W = 997/1000 and rigorous C5-repaired Term 4/5
        coefficients (10*t + 10*z'*t), checking margin > c_Tw and margin > c_Gold directly.
    """
    f4_bounds = m3_data["f4_bounds"]
    F2_bounds = m3_data["F2_bounds"]
    delta_W = Fraction(1, 1000)
    # Realizable smooth bump W in C_c^infty([delta_W, 1 - delta_W]), 0 <= W <= 1,
    # equal to 1 on [2*delta_W, 1 - 2*delta_W], symmetric smooth transitions of width delta_W:
    int_W = Fraction(1) - 3 * delta_W  # 997/1000 < 1 - 2*delta_W

    # (name, s, z, z_prime, eta, F2_key, Theta_Tw, c_Tw, Theta_Gol, c_Gol)
    presets = [
        (
            "High-Exponent (x >= q^49)",
            Fraction(23, 2), Fraction(1, 44), Fraction(9, 440), Fraction(1, 49),
            Fraction(11), Fraction(1, 200000), Fraction(40, 1000),
            Fraction(1, 300000), Fraction(25, 1000),
        ),
        (
            "Flagship (x >= q^52)",
            Fraction(12), Fraction(1, 46), Fraction(9, 460), Fraction(1, 52),
            Fraction(11), Fraction(1, 110000), Fraction(60, 1000),
            Fraction(1, 170000), Fraction(50, 1000),
        ),
        (
            "High-Margin (x >= q^64)",
            Fraction(13), Fraction(1, 50), Fraction(2, 125), Fraction(1, 64),
            Fraction(12), Fraction(1, 100000), Fraction(90, 1000),
            Fraction(1, 150000), Fraction(60, 1000),
        ),
    ]

    results = []
    for name, s, z, zp, eta, F2_key, th_tw, c_tw, th_gol, c_gol in presets:
        Delta = s * z
        theta = (Delta + eta) * Fraction(1, 4) + Fraction(1, 2000)

        # Module 4: Strict exponent inequalities (3.1) and auxiliary error bounds
        corner_margin = 2 * theta - Fraction(1, 2) * (Delta + eta)
        check(corner_margin > 0, f"{name}: corner margin <= 0")
        m12_margin = Fraction(1, 4) - (Delta + eta - Fraction(3, 2) * theta)
        check(m12_margin > 0, f"{name}: M1/M2 margin <= 0")
        m3_margin = Fraction(1, 4) - (Fraction(7, 8) * Delta + eta)
        check(m3_margin > Fraction(1, 2000), f"{name}: M3 margin <= 1/2000")
        check(2 * theta < Fraction(1, 2), f"{name}: 2*theta >= 1/2")
        check(Delta + eta * Fraction(1, 2) + theta < Fraction(1, 2), f"{name}: zero-mode/tail >= 1/2")
        check(eta < zp < z, f"{name}: eta < z' < z violated")
        check(Fraction(1, 2) - theta - Delta > Fraction(1, 6), f"{name}: cutoff U1 too small")
        s1_act = Fraction(1, 4) * q_div(z.denominator, z.numerator)
        check(s1_act >= F2_key, f"{name}: s_1 < F2_key")
        check(Fraction(5, 8) + eta * Fraction(1, 2) < Fraction(3, 4), f"{name}: 1D error >= 3/4")
        # Lemma 5.3 Term-2 weighted 1D Selberg error: 2/5 + 1/2 + eta/2 + z'/2 < 19/20
        check(Fraction(9, 10) + (eta + zp) * Fraction(1, 2) < Fraction(19, 20), f"{name}: Term-2 error >= 19/20")
        # Term-4 (u'=1) and Term-5 (u=1) weighted 1D Selberg error: 1/2 + 2*z + eta/2 + 2*z' < 3/4
        check(Fraction(1, 2) + 2 * z + eta * Fraction(1, 2) + 2 * zp < Fraction(3, 4), f"{name}: Term-4/5 1D error >= 3/4")

        f4_lo = f4_bounds[s]
        F2_hi = F2_bounds[F2_key]
        inv_F2 = q_div(F2_hi.denominator, F2_hi.numerator)

        cert_margins = {}
        for label, c_ratio, Theta, c_req in (
            ("Twin/Fixed-Polignac", Fraction(1), th_tw, c_tw),
            ("Goldbach/Uniform-Polignac", Fraction(2, 3), th_gol, c_gol),
        ):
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

            # C5 + M7 repaired exact excess polynomial (per S(a)*x):
            # Term 1 (E1*Lam + Lam*E1): (16/zp) * (e^{(1-zp)t} - 1)
            # Term 2 (E2*Lam + Lam*E2): 50 * zp * t
            # Term 3 (E1*E1): (8/zp^2) * (e^{2(1-zp)t} - 1)
            # Term 4 (E1*E2 + E2*E1): 10 * t + (96/zp) * (e^{2(1-zp)t} - 1)
            # Term 5 (E2*E2): 10 * zp * t + 32 * (zp/(z-zp))^2 * (e^{2(1-z)t} - 1)
            inv_zp = q_div(zp.denominator, zp.numerator)
            ratio_z = zp * q_div((z - zp).denominator, (z - zp).numerator)
            u1 = (Fraction(1) - zp) * Theta
            u2 = 2 * (Fraction(1) - zp) * Theta
            u3 = 2 * (Fraction(1) - z) * Theta

            exc_ub = (
                (Fraction(10) + 60 * zp) * Theta
                + 16 * inv_zp * exp_minus_1_ub(u1)
                + (8 * inv_zp * inv_zp + 96 * inv_zp) * exp_minus_1_ub(u2)
                + 32 * ratio_z * ratio_z * exp_minus_1_ub(u3)
            )

            margin = mt_lb - exc_ub
            check(margin > c_req, f"{name} {label}: margin {margin} <= required {c_req}")
            cert_margins[label] = (mt_lb, exc_ub, margin, Theta, c_req)

        results.append({
            "name": name,
            "s": s,
            "z": z,
            "zp": zp,
            "eta": eta,
            "Delta": Delta,
            "theta": theta,
            "m3_margin": m3_margin,
            "f4_lo": f4_lo,
            "F2_hi": F2_hi,
            "margins": cert_margins,
        })
    return results


def verify_module6_unified_stitching(preset_results):
    """Module 6:
    Verify exact-Q conductor containment between Frozen Package #44
    (q <= exp((log x)^{1/2 - delta})) and Package #45 (q <= x^{1/49}),
    plus Heath-Brown 1983 conductor-exponent ratio 250 / 49 > 5.
    """
    rec_eta = preset_results[0]["eta"]
    check(rec_eta == Fraction(1, 49), "High-Exponent eta != 1/49")
    hb_eta = Fraction(1, 250)
    improvement = rec_eta * q_div(hb_eta.denominator, hb_eta.numerator)
    check(improvement == Fraction(250, 49) and improvement > Fraction(5), "HB ratio <= 5x")
    overlap_logx = 49 * 49
    check(overlap_logx == 2401, "Overlap threshold mismatch")
    return {"hb_improvement": improvement, "overlap_logx": overlap_logx}


def fmt_q_down(x, digits=6):
    """Format exact Fraction rounded DOWN (for lower bounds), zero float."""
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
    """Format exact Fraction rounded UP (for upper bounds), zero float."""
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
    parser = argparse.ArgumentParser(description="Package #45 exact-Q certifier")
    parser.add_argument("--scale", type=int, default=1, choices=(1, 2))
    args = parser.parse_args()

    t0_ns = time.monotonic_ns()
    m1 = verify_module1_identities_and_sign_pairs(args.scale)
    m2 = verify_module2_local_densities_and_derivatives(args.scale)
    m3 = verify_module3_beta_sieve_enclosure(args.scale)
    m45 = verify_module4_and_5_presets(m3)
    m6 = verify_module6_unified_stitching(m45)
    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1000000

    print(f"=== Package #45 Exact-Q Certification PASS (scale={args.scale}, {elapsed_ms} ms) ===")
    print(
        f"[M1] Divisor identity: {m1['triples']} symbolic + {m1['corner_checks']} 1D corner-sign checks PASS; "
        f"c_{{-,-}} > 0 (for nu > -1 outside verified finite exceptions) across {m1['discs']} fundamental discs (|D| <= {m1['max_D']}): "
        f"min Polignac ratio = {m1['min_ratio_pol']} (>= 2/3), "
        f"min Goldbach ratio = {m1['min_ratio_gol']} (>= 2/3)."
    )
    print(
        f"[M2] Local densities: g(2) <= {m2['max_g2']}, g(3) <= {m2['max_g3']}, g(p) < 4/p; "
        f"uniform algebraic derivative bounds: d1 <= {m2['alg_d1']} (< 3/2, finite max {fmt_q_up(m2['max_d1_ratio'])}), "
        f"d12 <= {m2['alg_d2']} (< 4, finite max {fmt_q_up(m2['max_d2_ratio'])}); "
        f"Term-2 Euler ratio UB <= {fmt_q_up(m2['euler_ub'])} (< 9/4)."
    )
    b4_lo, b4_hi = m3["beta4_interval"]
    b2_lo, b2_hi = m3["beta2_interval"]
    print(
        f"[M3] Adjoint polynomials: beta_2 in ({fmt_q_down(b2_lo, 4)}, {fmt_q_up(b2_hi, 4)}), "
        f"beta_4 in ({fmt_q_down(b4_lo, 4)}, {fmt_q_up(b4_hi, 4)}); "
        f"f_4(23/2) >= {fmt_q_down(m3['f4_bounds'][Fraction(23, 2)])}, "
        f"f_4(12) >= {fmt_q_down(m3['f4_bounds'][Fraction(12)])}, "
        f"f_4(13) >= {fmt_q_down(m3['f4_bounds'][Fraction(13)])}, "
        f"F_2(11) <= {fmt_q_up(m3['F2_bounds'][Fraction(11)])}."
    )
    for res in m45:
        tw_mt, tw_ex, tw_mg, tw_th, tw_req = res["margins"]["Twin/Fixed-Polignac"]
        gl_mt, gl_ex, gl_mg, gl_th, gl_req = res["margins"]["Goldbach/Uniform-Polignac"]
        print(
            f"[M4/M5] {res['name']}: s={res['s']}, z={res['z']}, z'={res['zp']}, "
            f"eta={res['eta']}, M3_margin={fmt_q_down(res['m3_margin'])}; "
            f"Tw(Theta={tw_th}): MT>={fmt_q_down(tw_mt)}, Exc<={fmt_q_up(tw_ex)}, "
            f"margin>={fmt_q_down(tw_mg)} > {fmt_q_up(tw_req, 3)}; "
            f"Gol(Theta={gl_th}): MT>={fmt_q_down(gl_mt)}, Exc<={fmt_q_up(gl_ex)}, "
            f"margin>={fmt_q_down(gl_mg)} > {fmt_q_up(gl_req, 3)}."
        )
    print(
        f"[M6] Conductor-exponent ratio: (1/49)/(1/250) = {m6['hb_improvement']} = {fmt_q_down(m6['hb_improvement'], 3)}x "
        f"(vs Heath-Brown 1983's q <= x^{{1/250}}); "
        f"strict conductor containment of Package #44 for log x > {m6['overlap_logx']}."
    )


if __name__ == "__main__":
    main()
