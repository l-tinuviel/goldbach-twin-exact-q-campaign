"""
100% Pure Exact-Q Certifier for Phase 18:
  Unconditional Signed Linnik-Goldbach Across Five Bases (b in {3, 5, 6, 7, 10})
  — Completing ALL Sufficiently Large Integers (Odd N with K = 9) for Bases 3, 5, 7,
    Even N with K = 10 for Bases 6 & 7, and Even N with K = 12 Powers of Ten (Base 10):
      - Base b = 3  (odd N,  K = 9 = 4 + 5):  ALL 4 regimes (Ours/JT x delta_M in {11/25, 0})
      - Base b = 5  (odd N,  K = 9 = 4 + 5):  ALL 4 regimes (Ours/JT x delta_M in {11/25, 0})
      - Base b = 7  (odd N,  K = 9 = 4 + 5):  ALL 4 regimes (Ours/JT x delta_M in {11/25, 0})
      - Base b = 7  (even N, K = 10 = 5 + 5): ALL 4 regimes (Ours/JT x delta_M in {11/25, 0})
      - Base b = 6  (even N, K = 10 = 5 + 5): 3 regimes (Ours+11/25, Ours+0, JT+11/25)
      - Base b = 10 (even N, K = 12 = 6 + 6): 3 regimes (Ours+11/25, Ours+0, JT+11/25)
  Using ONLY:
    - Classical Vinogradov-Vaughan minor-arc estimate (sigma = 4/5; Pintz-Ruzsa 2020 Lemma 2 /
      Davenport Ch. 25), Pintz-Ruzsa 2020 major arcs (with Li-Liu Lemma 4.3 for delta_M = 11/25),
      and uniform prime-difference upper bounds (our frozen upstream Mode R C_1 < 6.599430 or
      Johnston-Trudgian C_1 = 6.7814, each with +10^-4 absorption);
    - Completely self-contained exact-Q upper bounds on R_sym^(b) and B_{sym, b} at
      Q_0 = P_1 = 2,000,000 for ALL FIVE bases (ZERO external R_0(b) citations!);
    - Exact 1D real De Bruijn Collatz-Wielandt certificates (V_SCALE = 10^35, gamma = 601/1000):
      1-sided (using exact odd-base reflection symmetry x_L^(b)(alpha + 1/2) = -x_L^(b)(alpha))
      for odd bases b in {3, 5, 7}, and 2-sided (+x_L^(b) AND -x_L^(b)) for even bases b in {6, 10};
    - Unified reflection-polynomial family F_d(X) = X^d - c * L_b^2 * X^{d - 2} (d in {4, 5, 6}),
      with zero leading-order h = 0 major-arc diagonal loss and exact closed-form maxima H_d, M_d;
    - Exact rational Ramanujan-convolution Gram sums over all odd squarefree 3 <= q <= 300
      with gcd(q, 2*b) = 1 (with exact hand-computed cross-checks for every base).

ZERO floating-point arithmetic anywhere in the entire script; ZERO assert; ZERO true-division
'/' operator; ZERO third-party libraries; 100% anti-`python -O` (`python -B -W error -O` clean).
"""

import bisect
import math
import time
from fractions import Fraction

# Fixed-point scales:
# S       = 10^12 for R_sym^(b) tail certification
# S_HI    = 10^25 for high-precision pi, cos, exp, log, C_2, and De Bruijn spectral verification
# V_SCALE = 10^35 for exact-integer Collatz-Wielandt positive witness vector
S = 10**12
S_HI = 10**25
V_SCALE = 10**35


def require(cond, msg):
    """Anti-`python -O` runtime guard."""
    if not cond:
        raise RuntimeError("CERTIFICATION FAILURE: " + msg)


def cdiv(a, b):
    """Exact ceiling division ceil(a / b) for integer b > 0."""
    require(b > 0, "cdiv denominator must be positive")
    return -((-a) // b)


def isqrt_hi(n):
    """Exact integer ceiling square root ceil(sqrt(n)) for integer n >= 0."""
    require(n >= 0, "isqrt_hi negative argument")
    s = math.isqrt(n)
    return s if s * s == n else s + 1


def frac_div(a, b):
    """Exact Fraction division a / b without using the '/' operator."""
    require(b != 0, "frac_div division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def fmt_dec_trunc(val_s, scale, digits=6):
    """Format exact non-negative val_s / scale truncated toward 0 (outward lower decimal, <= exact)."""
    require(val_s >= 0, "fmt_dec_trunc expects non-negative")
    ten = 10**digits
    scaled = (val_s * ten) // scale
    ip = scaled // ten
    fp = scaled % ten
    return f"{ip}.{fp:0{digits}d}"


def fmt_dec_up(val_s, scale, digits=6):
    """Format exact non-negative val_s / scale rounded outward UP (>= exact)."""
    require(val_s >= 0, "fmt_dec_up expects non-negative")
    ten = 10**digits
    scaled = cdiv(val_s * ten, scale)
    ip = scaled // ten
    fp = scaled % ten
    return f"{ip}.{fp:0{digits}d}"


def fmt_frac_trunc(fr, digits=6):
    require(fr >= 0, "fmt_frac_trunc expects non-negative")
    return fmt_dec_trunc(fr.numerator, fr.denominator, digits)


def fmt_frac_up(fr, digits=6):
    require(fr >= 0, "fmt_frac_up expects non-negative")
    return fmt_dec_up(fr.numerator, fr.denominator, digits)


def odd_prime_factors(n):
    """Distinct odd prime factors of integer n >= 2."""
    res = []
    tmp = n
    while tmp % 2 == 0:
        tmp //= 2
    p = 3
    while p * p <= tmp:
        if tmp % p == 0:
            res.append(p)
            while tmp % p == 0:
                tmp //= p
        p += 2
    if tmp > 1:
        res.append(tmp)
    return res


# =============================================================================
# 1. Exact-Q Transcendental Enclosures at Scale S_HI = 10^25 (pi, cos, exp, log, C_2)
# =============================================================================

def atan_inv_bounds_hi(m, K_pairs=24):
    require(m >= 5 and K_pairs >= 20, "atan_inv_bounds_hi invalid args")
    lo = 0
    hi = 0
    m2 = m * m
    p = m
    n_terms = 2 * K_pairs + 1
    for k in range(n_terms):
        den = (2 * k + 1) * p
        t_lo = S_HI // den
        t_hi = cdiv(S_HI, den)
        if k % 2 == 0:
            hi += t_hi
            if k < n_terms - 1:
                lo += t_lo
        else:
            hi -= t_lo
            lo -= t_hi
        p *= m2
    require(0 < lo <= hi, "atan_inv_bounds_hi invalid interval")
    return lo, hi


def pi_bounds_hi():
    a5_lo, a5_hi = atan_inv_bounds_hi(5, K_pairs=24)
    a239_lo, a239_hi = atan_inv_bounds_hi(239, K_pairs=20)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi_hi = 16 * a5_hi - 4 * a239_lo
    require(
        31415926535897932384600000 < pi_lo <= pi_hi < 31415926535897932384650000,
        "pi_bounds_hi sanity check failed",
    )
    return pi_lo, pi_hi


def cos_series_lo_hi(x_hi_arg, J_pairs=11):
    require(J_pairs >= 11, "cos_series_lo_hi requires J_pairs >= 11")
    require(0 <= x_hi_arg <= (165 * S_HI) // 100, "cos_series_lo_hi domain violation")
    x2_lo = (x_hi_arg * x_hi_arg) // S_HI
    x2_hi = cdiv(x_hi_arg * x_hi_arg, S_HI)
    lo = S_HI
    t_lo = S_HI
    t_hi = S_HI
    for j in range(1, 2 * J_pairs):
        fac = (2 * j - 1) * (2 * j)
        t_lo = (t_lo * x2_lo) // (S_HI * fac)
        t_hi = cdiv(t_hi * x2_hi, S_HI * fac)
        if j % 2 == 1:
            lo -= t_hi
        else:
            lo += t_lo
    return lo


def cos_series_hi_hi(x_lo_arg, J_pairs=11):
    require(J_pairs >= 11, "cos_series_hi_hi requires J_pairs >= 11")
    require(0 <= x_lo_arg <= (165 * S_HI) // 100, "cos_series_hi_hi domain violation")
    x2_lo = (x_lo_arg * x_lo_arg) // S_HI
    x2_hi = cdiv(x_lo_arg * x_lo_arg, S_HI)
    hi = S_HI
    t_lo = S_HI
    t_hi = S_HI
    for j in range(1, 2 * J_pairs + 1):
        fac = (2 * j - 1) * (2 * j)
        t_lo = (t_lo * x2_lo) // (S_HI * fac)
        t_hi = cdiv(t_hi * x2_hi, S_HI * fac)
        if j % 2 == 1:
            hi -= t_lo
        else:
            hi += t_hi
    return hi


def cos_interval_bounds_hi(theta_lo, theta_hi, half_pi_lo):
    require(0 <= theta_lo <= theta_hi <= half_pi_lo, "cos_interval_bounds_hi domain")
    c_lo = max(0, cos_series_lo_hi(theta_hi))
    c_hi = min(S_HI, cos_series_hi_hi(theta_lo))
    require(0 <= c_lo <= c_hi <= S_HI, "cos_interval_bounds_hi order failure")
    return c_lo, c_hi


def exp_pos_bounds_hi(y_lo, y_hi, K=80):
    """Rigorous exact-Q bounds on exp(y) for 0 <= y <= 10 at scale S_HI (tail <= 2*t_hi since 10/71 < 2)."""
    require(K >= 80, "exp_pos_bounds_hi requires K >= 80")
    require(0 <= y_lo <= y_hi <= 10 * S_HI, "exp_pos_bounds_hi domain violation")
    e_lo = S_HI
    e_hi = S_HI
    t_lo = S_HI
    t_hi = S_HI
    for k in range(1, K + 1):
        t_lo = (t_lo * y_lo) // (S_HI * k)
        t_hi = cdiv(t_hi * y_hi, S_HI * k)
        e_lo += t_lo
        e_hi += t_hi
    e_hi += 2 * t_hi
    require(S_HI <= e_lo <= e_hi, "exp_pos_bounds_hi order failure")
    return e_lo, e_hi


def exp_signed_hi(y_hi):
    require(-10 * S_HI <= y_hi <= 10 * S_HI, "exp_signed_hi domain violation")
    if y_hi >= 0:
        return exp_pos_bounds_hi(y_hi, y_hi)[1]
    e_pos_lo = exp_pos_bounds_hi(-y_hi, -y_hi)[0]
    return cdiv(S_HI * S_HI, e_pos_lo)


def log_small_bounds_hi(p, q):
    require(p >= q > 0 and p <= 2 * q, "log_small_bounds_hi domain violation")
    if p == q:
        return 0, 0
    num = p - q
    den = p + q
    K = 36
    lo = 0
    hi = 0
    num2 = num * num
    den2 = den * den
    p_num = 2 * num
    p_den = den
    for k in range(K):
        d = (2 * k + 1) * p_den
        lo += (p_num * S_HI) // d
        hi += cdiv(p_num * S_HI, d)
        p_num *= num2
        p_den *= den2
    rem_num = p_num * den2
    rem_den = (2 * K + 1) * p_den * (den2 - num2)
    hi += cdiv(rem_num * S_HI, rem_den)
    require(0 <= lo <= hi, "log_small_bounds_hi order failure")
    return lo, hi


LN2_LO_HI, LN2_HI_HI = log_small_bounds_hi(2, 1)


def log_rat_bounds_hi(p, q):
    require(p >= q > 0, "log_rat_bounds_hi domain violation")
    k = 0
    qq = q
    while p > 2 * qq:
        qq *= 2
        k += 1
    r_lo, r_hi = log_small_bounds_hi(p, qq)
    return k * LN2_LO_HI + r_lo, k * LN2_HI_HI + r_hi


def log_rat_bounds_S(p, q):
    ratio = S_HI // S
    lo_hi, hi_hi = log_rat_bounds_hi(p, q)
    return lo_hi // ratio, cdiv(hi_hi, ratio)


def exp_small_hi_S(x_s):
    require(0 <= x_s <= 20 * S, "exp_small_hi_S domain violation")
    if x_s == 0:
        return S
    ratio = S_HI // S
    x_hi = x_s * ratio
    res = S_HI
    term = S_HI
    for k in range(1, 81):
        term = cdiv(term * x_hi, S_HI * k)
        res += term
    res += 2 * term
    return cdiv(res, ratio)


def pow_eighth_hi_S(n_num, n_den, num8):
    require(n_num >= n_den >= 1 and num8 in (2, 3, 4, 5, 6), "pow_eighth_hi_S invalid args")
    s2 = isqrt_hi(cdiv(n_num * S * S, n_den))
    if num8 == 4:
        return s2
    s4 = isqrt_hi(s2 * S)
    if num8 == 2:
        return s4
    if num8 == 6:
        return cdiv(s2 * s4, S)
    s8 = isqrt_hi(s4 * S)
    if num8 == 3:
        return cdiv(s4 * s8, S)
    return cdiv(s2 * s8, S)


def pow_eighth_lo_S(n_num, n_den, num8):
    require(n_num >= n_den >= 1 and num8 in (2, 3, 4, 5, 6), "pow_eighth_lo_S invalid args")
    s2 = math.isqrt((n_num * S * S) // n_den)
    if num8 == 4:
        return s2
    s4 = math.isqrt(s2 * S)
    if num8 == 2:
        return s4
    if num8 == 6:
        return (s2 * s4) // S
    s8 = math.isqrt(s4 * S)
    if num8 == 3:
        return (s4 * s8) // S
    return (s2 * s8) // S


def compute_C2_upper_exact_Q(P_max=20000):
    """Exact-Q upper bound at scale S_HI on C_2 = prod_{p > 2} (1 - 1/(p-1)^2)."""
    sieve = bytearray(b"\x01") * (P_max + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(P_max) + 1):
        if sieve[i]:
            sieve[i * i : P_max + 1 : i] = b"\x00" * (((P_max - i * i) // i) + 1)
    c2_hi = S_HI
    for p in range(3, P_max + 1, 2):
        if sieve[p]:
            pm1_sq = (p - 1) * (p - 1)
            c2_hi = cdiv(c2_hi * (pm1_sq - 1), pm1_sq)
    require(
        (66016 * S_HI) // 100000 < c2_hi < (66017 * S_HI) // 100000,
        "C_2 upper bound sanity check failed",
    )
    return c2_hi


def build_log1p_table_S(n_pts=8000):
    """Monotone exact upper table for log(1 + x) on x in [0, 32] at scale S."""
    scale_x = 10**6
    max_x_int = 32 * scale_x
    xs = [0] * (n_pts + 1)
    ys = [0] * (n_pts + 1)
    for j in range(1, n_pts + 1):
        xj = (max_x_int * j * j) // (n_pts * n_pts)
        xs[j] = xj
        ys[j] = log_rat_bounds_S(scale_x + xj, scale_x)[1]
    return scale_x, xs, ys


def lookup_log1p_hi_S(num, den, scale_x, xs, ys):
    if num <= 0:
        return 0
    x_hi = cdiv(num * scale_x, den)
    if x_hi <= xs[-1]:
        idx = bisect.bisect_left(xs, x_hi)
        return ys[idx]
    return log_rat_bounds_S(den + num, den)[1]


# =============================================================================
# 2. Step 1: Self-Contained Exact-Q Upper Bound on R_sym^(b) and B_{sym, b}
#    for ALL FIVE bases b in {3, 5, 6, 7, 10} at Q_0 = P_1 = 2,000,000
# =============================================================================

def build_odd_spf(P1):
    M_half = (P1 - 1) // 2
    spf = [0] * (M_half + 1)
    lim = (math.isqrt(P1) - 1) // 2
    for i in range(1, lim + 1):
        if spf[i] == 0:
            p = 2 * i + 1
            start = (p * p - 1) // 2
            for j in range(start, M_half + 1, p):
                if spf[j] == 0:
                    spf[j] = p
    return spf


def build_verified_prime_orders_base_b(spf, P1, base):
    """Exact, verified minimal ord_p(base) for every odd prime p <= P1 with gcd(p, base) = 1."""
    require(base in (3, 5, 6, 7, 10), "Supports bases b in {3, 5, 6, 7, 10}")
    M_half = (P1 - 1) // 2
    ord_p_all = {}
    for i in range(1, M_half + 1):
        if spf[i] == 0:
            p = 2 * i + 1
            if base % p == 0:
                continue
            d = p - 1
            tmp = d
            pfs = []
            if tmp % 2 == 0:
                pfs.append(2)
                while tmp % 2 == 0:
                    tmp //= 2
                while d % 2 == 0 and pow(base, d // 2, p) == 1:
                    d //= 2
            while tmp > 1:
                f = spf[(tmp - 1) // 2]
                if f == 0:
                    f = tmp
                pfs.append(f)
                while tmp % f == 0:
                    tmp //= f
                while d % f == 0 and pow(base, d // f, p) == 1:
                    d //= f
            require(pow(base, d, p) == 1, f"ord_p({base}) failed at p={p}")
            for f in pfs:
                if d % f == 0:
                    require(pow(base, d // f, p) != 1, f"ord_p({base}) not minimal at p={p}, f={f}")
            ord_p_all[p] = d
    return ord_p_all


def certify_self_contained_B_sym_base_b(base, spf, scale_x, xs, ys, c2_hi_S_HI, P1=2000000):
    """
    Completely self-contained exact-Q upper bound on:
      R_sym^(b) = sum_{q >= 1 sqf, gcd(q, 2*b) = 1} w_{sym, b}(q) / (phi_2(q) * ord_q(b))
    and on:
      B_{sym, b} >= prod_{p|b, p>2} ((p-1)^2 / (p*(p-2))) * C_2 * R_sym^(b)
                  = 1 + sum_{q >= 3 sqf, gcd(q, 2*b) = 1} A_{sym, b}^(2)(q)
    at Q_0 = P_1 = 2,000,000 (ZERO external R_0(b) citations!).
    """
    require(base in (3, 5, 6, 7, 10) and P1 >= 2000000, "Invalid base or P1")
    ord_p_all = build_verified_prime_orders_base_b(spf, P1, base)
    M_half = (P1 - 1) // 2

    ord_arr = [0] * (M_half + 1)
    phi2_arr = [0] * (M_half + 1)
    v2_state = [-2] * (M_half + 1)
    ord_arr[0] = 1
    phi2_arr[0] = 1
    v2_state[0] = 0
    sum_rsym_S = S

    for i in range(1, M_half + 1):
        p = spf[i]
        if p == 0:
            q = 2 * i + 1
            if base % q == 0:
                continue
            o = ord_p_all[q]
            ph = q - 2
            tz = (o & -o).bit_length() - 1
            st = tz if tz >= 1 else -1
        else:
            if base % p == 0:
                continue
            q = 2 * i + 1
            prev = q // p
            if prev % p == 0:
                continue
            pi = (prev - 1) // 2
            o1 = ord_arr[pi]
            if o1 == 0:
                continue
            o2 = ord_p_all[p]
            o = (o1 // math.gcd(o1, o2)) * o2
            ph = phi2_arr[pi] * (p - 2)
            st1 = v2_state[pi]
            tz2 = (o2 & -o2).bit_length() - 1
            st2 = tz2 if tz2 >= 1 else -1
            st = st1 if (st1 >= 1 and st1 == st2) else -1
        ord_arr[i] = o
        phi2_arr[i] = ph
        v2_state[i] = st
        denom = ph * o
        if st >= 1:
            sum_rsym_S += cdiv(S, denom)
        else:
            sum_rsym_S += cdiv(S, 2 * denom)

    # Self-contained 4-piece tail bound T_{0, b}(P_1) >= T_{sym, b}(P_1)
    Q0 = P1
    lnb_lo_S, lnb_hi_S = log_rat_bounds_S(base, 1)
    lnP1_lo_S, lnP1_hi_S = log_rat_bounds_S(P1, 1)
    logb_Q0_lo_S = (lnP1_lo_S * S) // lnb_hi_S
    logb_Q0_lo_int = 0
    pow_b = 1
    while pow_b * base <= Q0:
        pow_b *= base
        logb_Q0_lo_int += 1
    require((base ** logb_Q0_lo_int) <= Q0 < (base ** (logb_Q0_lo_int + 1)), "floor(log_b(Q0)) failed")

    primes_by_ord = [[] for _ in range(P1 + 1)]
    for p, o in ord_p_all.items():
        if o <= P1:
            primes_by_ord[o].append(p)

    M_arr = [0] * (P1 + 1)
    cur_prod = S
    denom_ex = 2 * (P1 - 2) * lnP1_lo_S
    exp_lim = 2500
    gt_cached = 0
    gt_cache_end = 0
    for m in range(1, P1 + 1):
        for p in primes_by_ord[m]:
            cur_prod = cdiv(cur_prod * (p - 1), p - 2)
        if m <= exp_lim:
            ln_y_hi = log_rat_bounds_S(2 * P1 + 2 * m * m, 1)[1]
            mh = cdiv(101 * ln_y_hi * S, 100 * lnP1_lo_S)
            ex_s = cdiv(m * (m + 1) * lnb_hi_S * S, denom_ex)
            ex_hi = exp_small_hi_S(ex_s)
            gt_s = ex_hi if ex_hi < mh else mh
        else:
            if m > gt_cache_end:
                gt_cache_end = min(P1, max(m + 1, (m * 101) // 100))
                ln_y_hi = log_rat_bounds_S(2 * P1 + 2 * gt_cache_end * gt_cache_end, 1)[1]
                gt_cached = cdiv(101 * ln_y_hi * S, 100 * lnP1_lo_S)
            gt_s = gt_cached
        M_arr[m] = cdiv(cur_prod * gt_s, S)

    B_all_S = cur_prod
    CM_S = cdiv(2121 * B_all_S * S, 1000 * lnP1_lo_S)
    I1_hi = cdiv(lnP1_hi_S + S, P1)
    lnP1_sq_hi = cdiv(lnP1_hi_S * lnP1_hi_S, S)
    I2_hi = cdiv(lnP1_sq_hi + 2 * lnP1_hi_S + 2 * S, P1)
    I2_pt_hi = cdiv(lnP1_sq_hi, P1 * P1)
    I3_diff_hi = cdiv(2 * lnP1_sq_hi + 6 * lnP1_hi_S + 6 * S, P1)
    F_pt_hi = cdiv(8 * lnP1_hi_S, 7 * P1)
    tail_const_S = cdiv(CM_S * I1_hi, S)

    P_tiny = 100
    P_mid = 1000
    require(P_mid * P_mid < Q0, "Expected P_mid^2 < Q0 for d_2 >= 2 exclusion")
    small_ps = sorted(p for p in ord_p_all if p <= P_tiny)
    mid_ps = sorted(p for p in ord_p_all if P_tiny < p <= P_mid)
    big_ps = [p for p in ord_p_all if p > P_mid]
    min_ord_le_P1 = min(ord_p_all.values(), default=logb_Q0_lo_int + 1)
    min_d_ord = min_ord_le_P1 if min_ord_le_P1 <= (logb_Q0_lo_int + 1) else (logb_Q0_lo_int + 1)

    num8_list = (2, 3, 4, 5, 6)
    prod_t = {}
    for num8 in num8_list:
        pr = S
        for r in small_ps:
            fac = S + cdiv(pow_eighth_hi_S(r, 1, num8), r - 2)
            pr = cdiv(pr * fac, S)
        prod_t[num8] = pr

    # Piece 1
    p1_best = None
    for num8 in num8_list:
        val = cdiv(prod_t[num8] * S * S, pow_eighth_lo_S(Q0, 1, num8) * logb_Q0_lo_S)
        if p1_best is None or val < p1_best:
            p1_best = val

    # Piece 2a
    p2a_S = 0
    for p in mid_ps:
        op = ord_p_all[p]
        denom_s = op * S if op * S >= logb_Q0_lo_S else logb_Q0_lo_S
        b_best = None
        for num8 in num8_list:
            v = cdiv(prod_t[num8] * S, pow_eighth_lo_S(Q0, p, num8))
            if b_best is None or v < b_best:
                b_best = v
        p2a_S += cdiv(b_best * S, (p - 2) * denom_s)

    # Piece 2b (d_2 >= 2 exclusion)
    tail_M_ge2 = [0] * (P1 + 2)
    tail_M_ge2[P1 + 1] = tail_const_S
    for m in range(P1, 0, -1):
        md = (M_arr[m] - S) if (m >= min_d_ord and M_arr[m] > S) else 0
        tail_M_ge2[m] = tail_M_ge2[m + 1] + cdiv(md, m * (m + 1))

    p2b_S = 0
    for i in range(len(mid_ps)):
        p2 = mid_ps[i]
        o2 = ord_p_all[p2]
        for j in range(i + 1, len(mid_ps)):
            p1v = mid_ps[j]
            o1 = ord_p_all[p1v]
            L = (o1 // math.gcd(o1, o2)) * o2
            if L <= P1:
                md_L = (M_arr[L] - S) if (L >= min_d_ord and M_arr[L] > S) else 0
                val_L = cdiv(md_L, L) + tail_M_ge2[L + 1]
            else:
                lnL_hi = log_rat_bounds_S(L, 1)[1]
                val_L = cdiv(CM_S * (2 * lnL_hi + S), L * S)
            p2b_S += cdiv(val_L, (p2 - 2) * (p1v - 2))

    # Piece 3
    g3 = {}
    for p in big_ps:
        o = ord_p_all[p]
        g3[o] = g3.get(o, 0) + cdiv(S, p - 2)
    p3_S = 0
    F3_s = 0
    for m in range(1, P1 + 1):
        md = (M_arr[m] - S) if (m >= min_d_ord and M_arr[m] > S) else 0
        if F3_s > 0 and md > 0:
            p3_S += cdiv(md * F3_s, m * (m + 1) * S)
        w3 = g3.get(m, 0)
        if w3 > 0:
            if md > 0:
                p3_S += cdiv(md * w3, m * S)
            F3_s += w3
    p3_S += cdiv(F3_s * tail_const_S, S)

    # Piece 4
    p4_S = 0
    F4_s = 0
    for m in range(1, P1 + 1):
        if m % 2 == 0:
            em_num, em_den, step = m + 2, 2, m
        elif m % 3 == 0:
            em_num, em_den, step = 2 * m + 3, 3, 2 * m
        else:
            em_num, em_den, step = m, 1, 2 * m
        r_cap = (em_num * lnb_hi_S) // (em_den * lnP1_lo_S)
        if r_cap > 0:
            a0 = (P1 - 1) if (P1 - 1) >= (step - 1) else (step - 1)
            b1 = cdiv(r_cap * S, a0)
            ln_term = lookup_log1p_hi_S((r_cap - 1) * step, a0, scale_x, xs, ys)
            b2 = cdiv(S, a0) + cdiv(ln_term, step)
            g_s = b1 if b1 <= b2 else b2
        else:
            g_s = 0
        if g_s > 0:
            p4_S += cdiv(M_arr[m] * g_s, m * S)
        if F4_s > 0:
            p4_S += cdiv(M_arr[m] * F4_s, m * (m + 1) * S)
        F4_s += g_s

    p4_S += (
        cdiv(8 * CM_S * (I2_pt_hi + I2_hi), 7 * S)
        + cdiv((F4_s + F_pt_hi) * tail_const_S, S)
        + cdiv(4 * CM_S * I3_diff_hi, 7 * S)
    )

    tail_S = p1_best + p2a_S + p2b_S + p3_S + p4_S
    rsym_ub_S = sum_rsym_S + tail_S

    opfs = odd_prime_factors(base)
    fac_num = 1
    fac_den = 1
    pfac2 = Fraction(2, 1)
    for p in opfs:
        fac_num *= (p - 1) * (p - 1)
        fac_den *= p * (p - 2)
        pfac2 *= Fraction(p, p - 1)
    B_sym_frac = Fraction(fac_num * c2_hi_S_HI * rsym_ub_S, fac_den * S_HI * S)
    return B_sym_frac, pfac2, sum_rsym_S, tail_S, len(ord_p_all), (p1_best, p2a_S, p2b_S, p3_S, p4_S)


# =============================================================================
# 3. Step 2: Exact 1D Real De Bruijn Collatz-Wielandt Certificate
#    (1-Sided for Odd Bases b in {3, 5, 7}; 2-Sided for Even Bases b in {6, 10})
# =============================================================================

def _certify_debruijn_one_side(base, N_st, cos_lo, cos_hi, sign, t_frac, h_frac):
    require(sign in (1, -1), "sign must be +1 or -1")
    cmax_hi = [0] * N_st
    for s in range(N_st):
        if sign == 1:
            if 2 * (s + 1) <= N_st:
                cmax_hi[s] = cos_hi[s]
            elif 2 * s >= N_st:
                cmax_hi[s] = cos_hi[s + 1]
            else:
                cmax_hi[s] = cos_hi[s] if cos_hi[s] >= cos_hi[s + 1] else cos_hi[s + 1]
        else:
            # sup_{I(s)} (-cos(2*pi*x)) = max_{\overline{I(s)}} (-cos(2*pi*x)) = -min_{\overline{I(s)}} cos(2*pi*x)
            if 2 * (s + 1) <= N_st:
                cmax_hi[s] = -cos_lo[s + 1]
            elif 2 * s >= N_st:
                cmax_hi[s] = -cos_lo[s]
            else:
                # Middle interval containing 1/2 where cos = -1 -> -cos = +1
                cmax_hi[s] = S_HI

    t_num, t_den = t_frac.numerator, t_frac.denominator
    w_hi = [0] * N_st
    for s in range(N_st):
        arg_hi = cdiv(t_num * cmax_hi[s], t_den)
        w_hi[s] = cdiv(exp_signed_hi(arg_hi), base)

    v = [V_SCALE] * N_st
    for _ in range(60):
        nv = [0] * N_st
        for s in range(N_st):
            idx = (base * s) % N_st
            acc = 0
            for d in range(base):
                acc += v[idx + d]
            nv[s] = w_hi[s] * acc
        mx = max(nv)
        require(mx > 0, f"b={base} sign={sign}: zero vector in power iteration")
        v = [max(1, (val * V_SCALE) // mx) for val in nv]

    lam_hi = 0
    for s in range(N_st):
        require(v[s] > 0, f"b={base} sign={sign}: non-positive witness entry at s={s}")
        idx = (base * s) % N_st
        acc = 0
        for d in range(base):
            acc += v[idx + d]
        row_hi = cdiv(w_hi[s] * acc, v[s])
        if row_hi > lam_hi:
            lam_hi = row_hi

    gamma = Fraction(601, 1000)
    _, lnb_hi_hi = log_rat_bounds_hi(base, 1)
    th_lo = (t_frac.numerator * h_frac.numerator * S_HI) // (t_frac.denominator * h_frac.denominator)
    g_lnb_hi = cdiv(gamma.numerator * lnb_hi_hi, gamma.denominator)
    rhs_arg_lo = th_lo - g_lnb_hi
    require(rhs_arg_lo > 0, f"b={base} sign={sign}: t*h <= gamma*log(b)")
    rhs_exp_lo = exp_pos_bounds_hi(rhs_arg_lo, rhs_arg_lo)[0]
    require(
        lam_hi < rhs_exp_lo,
        f"b={base} sign={sign}: Collatz-Wielandt FAILED (lam_hi={lam_hi} >= rhs_exp_lo={rhs_exp_lo})",
    )
    return lam_hi, rhs_exp_lo


def certify_1d_debruijn_base(base, m_digits, t_pos, t_neg, h_frac, pi_lo, pi_hi):
    """
    Exact-Q 1D De Bruijn Collatz-Wielandt certification of meas{|x_L^(b)(alpha)| > h_frac} << b^{-0.601*L}:
      - For odd bases b in {3, 5, 7}: certifies exponential measure decay of the tail event
        {x_L^(b)(alpha) > h_frac} (exact odd-base symmetry covers {-x_L^(b)(alpha) > h_frac});
      - For even bases b in {6, 10}: certifies exponential measure decay of BOTH tail events
        {x_L^(b)(alpha) > h_frac} (t_pos) AND {-x_L^(b)(alpha) > h_frac} (t_neg).
    """
    require(base in (3, 5, 6, 7, 10), "Invalid base")
    N_st = base ** m_digits
    half_pi_lo = pi_lo // 2

    cos_lo = [0] * (N_st + 1)
    cos_hi = [0] * (N_st + 1)
    cos_lo[0] = cos_hi[0] = S_HI
    cos_lo[N_st] = cos_hi[N_st] = S_HI

    for k in range(1, N_st):
        if 4 * k == N_st or 4 * k == 3 * N_st:
            cos_lo[k] = 0
            cos_hi[k] = 0
        elif 2 * k == N_st:
            cos_lo[k] = -S_HI
            cos_hi[k] = -S_HI
        elif 4 * k < N_st:
            th_lo = (2 * k * pi_lo) // N_st
            th_hi = cdiv(2 * k * pi_hi, N_st)
            c_lo, c_hi = cos_interval_bounds_hi(th_lo, th_hi, half_pi_lo)
            cos_lo[k] = c_lo
            cos_hi[k] = c_hi
        elif 2 * k < N_st:
            num = N_st - 2 * k
            ph_lo = (num * pi_lo) // N_st
            ph_hi = cdiv(num * pi_hi, N_st)
            c_lo, c_hi = cos_interval_bounds_hi(ph_lo, ph_hi, half_pi_lo)
            cos_lo[k] = -c_hi
            cos_hi[k] = -c_lo
        elif 4 * k < 3 * N_st:
            num = 2 * k - N_st
            ph_lo = (num * pi_lo) // N_st
            ph_hi = cdiv(num * pi_hi, N_st)
            c_lo, c_hi = cos_interval_bounds_hi(ph_lo, ph_hi, half_pi_lo)
            cos_lo[k] = -c_hi
            cos_hi[k] = -c_lo
        else:
            num = 2 * (N_st - k)
            ph_lo = (num * pi_lo) // N_st
            ph_hi = cdiv(num * pi_hi, N_st)
            c_lo, c_hi = cos_interval_bounds_hi(ph_lo, ph_hi, half_pi_lo)
            cos_lo[k] = c_lo
            cos_hi[k] = c_hi
        require(-S_HI <= cos_lo[k] <= cos_hi[k] <= S_HI, f"cos enclosure failed at k={k}")

    res_pos = _certify_debruijn_one_side(base, N_st, cos_lo, cos_hi, 1, t_pos, h_frac)
    if base % 2 == 1:
        require(t_neg is None, "Odd base requires only 1-sided De Bruijn certificate")
        return N_st, res_pos, None
    require(t_neg is not None, "Even base requires 2-sided De Bruijn certificate")
    res_neg = _certify_debruijn_one_side(base, N_st, cos_lo, cos_hi, -1, t_neg, h_frac)
    return N_st, res_pos, res_neg


# =============================================================================
# 4. Step 3: Exact Closed-Form H_d, M_d and Exact Ramanujan-Convolution Gram Sums
# =============================================================================

def compute_Hd_Md(d, c_param, h_frac):
    """
    Exact closed-form maxima for normalized P_d(x) = L_b^{-d} F_d(L_b x) = x^d - c * x^{d - 2} (d in {4, 5, 6}):
      P_d(x)^2 = x^2 * [x^{2*(d-3)} * (x^2 - c)^2] = x^2 * phi_d(x^2),
      phi_d(u) = u^k * (u - c)^2   (k = d - 3 in {1, 2, 3}),
      critical local maximum at u_crit = (k / (k + 2)) * c.
    """
    require(d in (4, 5, 6), "d must be in {4, 5, 6}")
    require(Fraction(0, 1) < c_param < Fraction(1, 1), "c_param must lie in (0, 1)")
    k = d - 3
    h2 = h_frac * h_frac
    u_crit = Fraction(k, k + 2) * c_param
    require(u_crit <= h2, f"Expected u_crit <= h^2 for d={d}")
    crit_val = (u_crit ** k) * ((u_crit - c_param) ** 2)
    end_h = (h2 ** k) * ((h2 - c_param) ** 2)
    Hd = crit_val if crit_val >= end_h else end_h
    one_minus_c_sq = (Fraction(1, 1) - c_param) ** 2
    Md = crit_val if crit_val >= one_minus_c_sq else one_minus_c_sq
    return Hd, Md


def mobius_phi_upto(N):
    mu = [1] * (N + 1)
    phi = list(range(N + 1))
    is_comp = [False] * (N + 1)
    for p in range(2, N + 1):
        if not is_comp[p]:
            for j in range(p, N + 1, p):
                is_comp[j] = True
                phi[j] -= phi[j] // p
                mu[j] = -mu[j]
            p2 = p * p
            for j in range(p2, N + 1, p2):
                mu[j] = 0
    return mu, phi


def compute_exact_A_sym_table(base, Q_fin, max_even_k):
    """
    Exact rational computation of sum_{3 <= q <= Q_fin, gcd(q, 2*b) = 1} mu^2(q) * A_{sym, b}^(k)(q)
    for all even k in {2, 4, ..., max_even_k}, plus exact hand-computed cross-checks for every base.
    Returns (sums_dict, per_q_Ak_list, count_q) where per_q_Ak_list allows exact per-q PSD checks.
    """
    require(max_even_k in (8, 10, 12), "max_even_k must be 8, 10, or 12")
    mu, phi = mobius_phi_upto(Q_fin)
    ks = tuple(range(2, max_even_k + 1, 2))
    sums = {k: Fraction(0, 1) for k in ks}
    per_q = []
    count_q = 0

    for q in range(3, Q_fin + 1, 2):
        if mu[q] == 0 or math.gcd(q, base) > 1:
            continue
        count_q += 1
        cur = base % q
        e = 1
        h1 = [0] * q
        while True:
            h1[cur] += 1
            h1[(q - cur) % q] += 1
            if cur == 1:
                break
            cur = (base * cur) % q
            e += 1
        sz = 2 * e
        nz = [(r, cnt) for r, cnt in enumerate(h1) if cnt > 0]

        def conv(arr):
            out = [0] * q
            for idx, val in enumerate(arr):
                if val == 0:
                    continue
                for r, cnt in nz:
                    out[(idx + r) % q] += val * cnt
            return out

        cq = [0] * q
        for r in range(q):
            g = math.gcd(q, r)
            cq[r] = mu[q // g] * phi[g]

        phi_q2 = phi[q] * phi[q]
        Ak = {}
        cur_n = h1
        for step_k in range(2, max_even_k + 1):
            cur_n = conv(cur_n)
            if step_k % 2 == 0:
                num = 0
                for r in range(q):
                    num += cur_n[r] * cq[r]
                Ak[step_k] = Fraction(num, phi_q2 * (sz ** step_k))

        # Exact hand-computed cross-checks for EVERY base:
        if base == 3 and q == 5:
            for k in ks:
                require(Ak[k] == Fraction(1, 4 ** (k + 1)), f"b=3, q=5 check failed at k={k}")
        if base in (5, 7, 10) and q == 3:
            for k in ks:
                require(Ak[k] == Fraction(1, 1 << (k + 1)), f"b={base}, q=3 check failed at k={k}")
        if base == 6 and q == 5:
            require(Ak[2] == Fraction(3, 32), f"b=6, q=5 k=2 check failed: {Ak[2]}")
            require(Ak[4] == Fraction(7, 128), f"b=6, q=5 k=4 check failed: {Ak[4]}")

        require(Fraction(0, 1) <= Ak[2] <= Fraction(1, 1), f"Invalid A2 at b={base}, q={q}")
        for k in ks:
            sums[k] += Ak[k]
        per_q.append((q, Ak))

    return sums, per_q, count_q


def eval_Id_exact_Q(d, c_param, h_frac, pfac2, B_sym_frac, sum_A2, per_q, lnb_hi_frac, C1_val, delta_M):
    """
    Exact rational upper bound on I_d / (N * L_b^(2*d)) for F_d(X) = X^d - c * L_b^2 * X^{d - 2},
    verifying nonnegativity of the quadratic form at every individual 3 <= q <= Q_fin!
    """
    Hd, Md = compute_Hd_Md(d, c_param, h_frac)
    one_minus_c_sq = (Fraction(1, 1) - c_param) ** 2
    c2 = c_param * c_param
    two_c = 2 * c_param
    k2d = 2 * d
    k2dm2 = 2 * d - 2
    k2dm4 = 2 * d - 4

    sum_quad = Fraction(0, 1)
    for q, Ak in per_q:
        quad_q = Ak[k2d] - two_c * Ak[k2dm2] + c2 * Ak[k2dm4]
        require(quad_q >= 0, f"Negative PSD quadratic form at d={d}, q={q}: {quad_q}")
        sum_quad += quad_q

    A_tail = (B_sym_frac - Fraction(1, 1)) - sum_A2
    require(A_tail >= 0, f"Negative A_tail={A_tail}")
    Maj = pfac2 * (one_minus_c_sq + sum_quad + Md * A_tail)
    diag_min = frac_div((Fraction(1, 1) - delta_M) * lnb_hi_frac, Fraction(2, 1))
    sieve_min = frac_div(C1_val - Fraction(2, 1), Fraction(2, 1)) * pfac2 * B_sym_frac
    I_ub = Maj + Hd * (diag_min + sieve_min)
    return I_ub, Maj, Hd, Md, A_tail


# =============================================================================
# 5. Main Certification Driver (All 5 Bases, 6 Configurations for Theorems 1 & 2, 22 Regimes)
# =============================================================================

def main():
    t_start = time.perf_counter_ns()
    print("=" * 78)
    print("100% PURE EXACT-Q CERTIFIER: SIGNED LINNIK-GOLDBACH ACROSS BASES 3, 5, 6, 7, 10")
    print("=" * 78)

    P1 = 2000000
    Q_fin = 300
    t0 = time.perf_counter_ns()
    pi_lo, pi_hi = pi_bounds_hi()
    spf = build_odd_spf(P1)
    scale_x, xs, ys = build_log1p_table_S(8000)
    c2_hi_S_HI = compute_C2_upper_exact_Q(20000)
    t1 = time.perf_counter_ns()
    print(f"[Init] pi, odd SPF up to P1={P1}, log1p table, C2 <= {fmt_dec_up(c2_hi_S_HI, S_HI, 10)} ({(t1 - t0) // 1000000} ms)")

    eps_C1 = Fraction(1, 10000)
    C1_ours = Fraction(11754061837036680, 1781072417989817) + eps_C1
    C1_jt = Fraction(67814, 10000) + eps_C1

    all_4_regimes = (
        ("Ours C_1 + 1e-4, delta_M = 11/25", C1_ours, Fraction(11, 25)),
        ("Ours C_1 + 1e-4, delta_M = 0    ", C1_ours, Fraction(0, 1)),
        ("JT 6.7814 + 1e-4, delta_M = 11/25", C1_jt, Fraction(11, 25)),
        ("JT 6.7814 + 1e-4, delta_M = 0    ", C1_jt, Fraction(0, 1)),
    )
    top_3_regimes = all_4_regimes[:3]

    # Base configurations:
    # (base, m_digits, t_pos, t_neg, h_frac, max_even_k, exp_n_primes, exp_count_q, tasks)
    base_configs = [
        (
            3, 6, Fraction(17, 10), None, Fraction(813, 1000), 10, 148931, 90,
            [
                ("ODD N, K = 9 (4 + 5)", "odd9", Fraction(49, 100), Fraction(54, 100), Fraction(6, 5), all_4_regimes,
                 (Fraction(6418, 100), Fraction(6271, 100), Fraction(6241, 100), Fraction(6094, 100))),
            ],
        ),
        (
            5, 4, Fraction(16, 5), None, Fraction(863, 1000), 10, 148931, 100,
            [
                ("ODD N, K = 9 (4 + 5)", "odd9", Fraction(55, 100), Fraction(61, 100), Fraction(13, 10), all_4_regimes,
                 (Fraction(5745, 100), Fraction(5430, 100), Fraction(5499, 100), Fraction(5184, 100))),
            ],
        ),
        (
            7, 4, Fraction(24, 5), None, Fraction(899, 1000), 10, 148931, 106,
            [
                ("ODD N, K = 9 (4 + 5)", "odd9", Fraction(60, 100), Fraction(66, 100), Fraction(7, 5), all_4_regimes,
                 (Fraction(2442, 100), Fraction(1948, 100), Fraction(2145, 100), Fraction(1650, 100))),
                ("EVEN N, K = 10 (5 + 5)", "even10", Fraction(66, 100), None, None, all_4_regimes,
                 (Fraction(7907, 100), Fraction(7278, 100), Fraction(7529, 100), Fraction(6900, 100))),
            ],
        ),
        (
            6, 4, Fraction(39, 10), Fraction(57, 10), Fraction(883, 1000), 10, 148931, 90,
            [
                ("EVEN N, K = 10 (5 + 5)", "even10", Fraction(64, 100), None, None, top_3_regimes,
                 (Fraction(708, 100), Fraction(230, 100), Fraction(301, 100))),
            ],
        ),
        (
            10, 3, Fraction(73, 10), Fraction(77, 10), Fraction(932, 1000), 12, 148931, 100,
            [
                ("EVEN N, K = 12 (6 + 6)", "even12", Fraction(74, 100), None, None, top_3_regimes,
                 (Fraction(2474, 100), Fraction(225, 100), Fraction(1203, 100))),
            ],
        ),
    ]

    total_regimes_passed = 0
    for base, m_digits, t_pos, t_neg, h_frac, max_even_k, exp_n_primes, exp_count_q, tasks in base_configs:
        tb0 = time.perf_counter_ns()
        print("=" * 78)
        print(f"BASE b = {base} (m={m_digits}, h={h_frac}, max_even_k={max_even_k})")
        print("=" * 78)

        B_sym_frac, pfac2, sum_rsym_S, tail_S, n_primes, pieces_S = certify_self_contained_B_sym_base_b(
            base, spf, scale_x, xs, ys, c2_hi_S_HI, P1=P1
        )
        require(n_primes == exp_n_primes, f"b={base}: expected {exp_n_primes} primes, got {n_primes}")
        tb1 = time.perf_counter_ns()
        print(
            f"[Step 1] Self-contained B_{{sym,{base}}} <= {fmt_frac_up(B_sym_frac, 8)} "
            f"(R_sym(q<=P1)<= {fmt_dec_up(sum_rsym_S, S, 6)}, tail<= {fmt_dec_up(tail_S, S, 6)}, "
            f"pfac2={pfac2}, {n_primes} primes, {(tb1 - tb0) // 1000000} ms)"
        )

        N_st, res_pos, res_neg = certify_1d_debruijn_base(base, m_digits, t_pos, t_neg, h_frac, pi_lo, pi_hi)
        tb2 = time.perf_counter_ns()
        if res_neg is None:
            print(
                f"[Step 2] 1-Sided Odd-Base De Bruijn CERTIFIED ({N_st} states, t+={t_pos}, h={h_frac}, "
                f"Lam<= {fmt_dec_up(res_pos[0], S_HI, 8)} < {fmt_dec_trunc(res_pos[1], S_HI, 8)}, {(tb2 - tb1) // 1000000} ms)"
            )
        else:
            print(
                f"[Step 2] 2-Sided Even-Base De Bruijn CERTIFIED ({N_st} states, h={h_frac}, {(tb2 - tb1) // 1000000} ms):"
            )
            print(f"    +cos (t+={t_pos}): Lam<= {fmt_dec_up(res_pos[0], S_HI, 8)} < {fmt_dec_trunc(res_pos[1], S_HI, 8)}")
            print(f"    -cos (t-={t_neg}): Lam<= {fmt_dec_up(res_neg[0], S_HI, 8)} < {fmt_dec_trunc(res_neg[1], S_HI, 8)}")

        sums_A, per_q, count_q = compute_exact_A_sym_table(base, Q_fin, max_even_k)
        require(count_q == exp_count_q, f"b={base}: expected {exp_count_q} odd sqf q, got {count_q}")
        tb3 = time.perf_counter_ns()
        print(
            f"[Step 3] Exact Gram Table CERTIFIED (Q_fin={Q_fin}, {count_q} odd sqf q, "
            f"1+sum A^(2) >= {fmt_frac_trunc(Fraction(1, 1) + sums_A[2], 8)}, {(tb3 - tb2) // 1000000} ms)"
        )

        _, lnb_hi_hi = log_rat_bounds_hi(base, 1)
        lnb_hi_frac = Fraction(lnb_hi_hi, S_HI)

        for title, mode, p1, p2, tau, regimes, locked_lbs in tasks:
            print(f"  --- {title} ---")
            for idx_r, (label, C1_val, delta_M) in enumerate(regimes):
                if mode == "odd9":
                    a_param, c_param = p1, p2
                    I4, Maj4, H4, M4, _ = eval_Id_exact_Q(
                        4, a_param, h_frac, pfac2, B_sym_frac, sums_A[2], per_q, lnb_hi_frac, C1_val, delta_M
                    )
                    I5, Maj5, H5, M5, _ = eval_Id_exact_Q(
                        5, c_param, h_frac, pfac2, B_sym_frac, sums_A[2], per_q, lnb_hi_frac, C1_val, delta_M
                    )
                    num_M = 2 * ((Fraction(1, 1) - a_param + tau * (Fraction(1, 1) - c_param)) ** 2) - I4 - (tau * tau) * I5
                    M_val = frac_div(num_M, 2 * tau)
                    require(M_val > 0, f"b={base} {title} FAILED ({label})")
                    coeff = 512 * M_val
                    require(
                        coeff > locked_lbs[idx_r],
                        f"b={base} {title} regime {idx_r} below locked {locked_lbs[idx_r]}: got {fmt_frac_trunc(coeff, 6)}",
                    )
                    print(
                        f"    PASS | {label} | I4<= {fmt_frac_up(I4, 6)}, I5<= {fmt_frac_up(I5, 6)} | "
                        f"M>= {fmt_frac_trunc(M_val, 6)} | 512*M>= {fmt_frac_trunc(coeff, 4)}"
                    )
                elif mode == "even10":
                    c_param = p1
                    I5, Maj5, H5, M5, _ = eval_Id_exact_Q(
                        5, c_param, h_frac, pfac2, B_sym_frac, sums_A[2], per_q, lnb_hi_frac, C1_val, delta_M
                    )
                    RHS = 4 * ((Fraction(1, 1) - c_param) ** 2)
                    require(I5 < RHS, f"b={base} {title} FAILED ({label})")
                    M_val = RHS - I5
                    coeff = 1024 * M_val
                    require(
                        coeff > locked_lbs[idx_r],
                        f"b={base} {title} regime {idx_r} below locked {locked_lbs[idx_r]}: got {fmt_frac_trunc(coeff, 6)}",
                    )
                    print(
                        f"    PASS | {label} | I5<= {fmt_frac_up(I5, 6)} < RHS={fmt_frac_trunc(RHS, 6)} | "
                        f"M>= {fmt_frac_trunc(M_val, 6)} | 1024*M>= {fmt_frac_trunc(coeff, 4)}"
                    )
                elif mode == "even12":
                    c_param = p1
                    I6, Maj6, H6, M6, _ = eval_Id_exact_Q(
                        6, c_param, h_frac, pfac2, B_sym_frac, sums_A[2], per_q, lnb_hi_frac, C1_val, delta_M
                    )
                    RHS = 4 * ((Fraction(1, 1) - c_param) ** 2)
                    require(I6 < RHS, f"b={base} {title} FAILED ({label})")
                    M_val = RHS - I6
                    coeff = 4096 * M_val
                    require(
                        coeff > locked_lbs[idx_r],
                        f"b={base} {title} regime {idx_r} below locked {locked_lbs[idx_r]}: got {fmt_frac_trunc(coeff, 6)}",
                    )
                    print(
                        f"    PASS | {label} | I6<= {fmt_frac_up(I6, 6)} < RHS={fmt_frac_trunc(RHS, 6)} | "
                        f"M>= {fmt_frac_trunc(M_val, 6)} | 4096*M>= {fmt_frac_trunc(coeff, 4)}"
                    )
                else:
                    raise RuntimeError("Unknown mode")
                total_regimes_passed += 1

    require(total_regimes_passed == 22, f"Expected 22 regimes passed, got {total_regimes_passed}")
    t_end = time.perf_counter_ns()
    print("=" * 78)
    print(f"ALL {total_regimes_passed} REGIMES ACROSS ALL 5 BASES PASSED! TOTAL WALL TIME: {(t_end - t_start) // 1000000} ms")
    print("ZERO FLOAT, ZERO ASSERT, ZERO TRUE-DIVISION, ZERO EXTERNAL R_0(b) (AST VERIFIED EXTERNALLY).")


if __name__ == "__main__":
    main()
