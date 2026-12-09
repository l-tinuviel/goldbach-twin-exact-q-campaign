"""
100% Pure Exact-Q Certifier for Phase 26:
  Unconditional & GRH Signed (+-b^{nu_j}) AND Classical All-Positive-Sign (+b^{nu_j} Only)
  Linnik-Goldbach and Polignac-Linnik Prime-Difference Transfer Across ALL Three Perfect-Power Bases
    b = 4  (4^k = (2^k)^2, sparse power-of-2 squares),
    b = 8  (8^k = (2^k)^3, sparse power-of-2 cubes),
    b = 9  (9^k = (3^k)^2, sparse odd power-of-3 squares),
  Completing EVERY Integer Base 2 <= b <= 10 Across Every Major Theorem Family!

  Self-contained in singular-series bounds (ZERO external R_0(b) citations!), using ONLY:
    - Frozen upstream Mode R C_1 = 11754061837036680 / 1781072417989817 (< 6.599430) or JT 6.7814
      (each with +10^-4 absorption), Pintz-Ruzsa 2020/2003 & Li-Liu 2026 major arcs, and classical
      Vinogradov-Vaughan (unconditional) / Pintz-Ruzsa 2003 (GRH) minor arcs;
    - Self-contained exact-Q upper bounds B_{pos, b} AND B_{sym, b} computed simultaneously at
      Q_0 = P_1 = 2,000,000 (with explicit require regression guards);
    - Exact 1D (2-sided for even bases b=4, 8; 1-sided for odd base b=9) AND Exact 2D Complex
      (M = 24 angles -> 13 checks each) Collatz-Wielandt De Bruijn transfer-matrix certificates;
    - Exact rational Gram sums A_{sym, b}^{(2d)}(q) and A_{pos, b}^{(2d)}(q) over odd squarefree
      3 <= q <= 400 with gcd(q, 2*b) = 1 (backed by exact hand-computed cross-checks);
    - Explicit c-subtraction polynomials F_d(x) = x^d - c L_b^2 x^{d-2} for Signed Linnik-Goldbach,
      AND Mod-p_0 Support-Exclusion Reflection (p_0 = 3 cap 6 for b=4; p_0 = 7 cap 14/3 for b=8)
      plus Uniform Fixed-K Reflection (cap 4, including odd K for b=9) for All-Positive Linnik-Goldbach!

ZERO floating-point arithmetic anywhere in the entire script (integer time.monotonic_ns() timing);
ZERO assert; ZERO true-division '/' operator; ZERO third-party libraries; 100% anti-`python -O`
(`python -B -W error -O` clean).
"""

import bisect
import math
import time
from fractions import Fraction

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


def v2_int(n):
    require(n > 0, "v2_int requires positive integer")
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    return v


def fmt_dec_trunc(val_s, scale, digits=6):
    require(val_s >= 0, "fmt_dec_trunc expects non-negative")
    ten = 10**digits
    scaled = (val_s * ten) // scale
    ip = scaled // ten
    fp = scaled % ten
    return f"{ip}.{fp:0{digits}d}"


def fmt_dec_up(val_s, scale, digits=6):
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
# 1. Exact-Q Transcendental Enclosures at Scale S_HI = 10^25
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
    """
    Rigorous exact-Q bounds on exp(y) for 0 <= y <= 10 at scale S_HI.
    For 0 <= y <= 10 and K >= 80, each subsequent term ratio is at most 10/(K+1) <= 10/81 < 1,
    so the omitted Taylor tail has summed tail factor <= (10/81) / (1 - 10/81) = 10/71 < 2,
    hence tail <= (10/71) * t_hi <= 2 * t_hi.
    """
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


def compute_C2_upper_exact_Q(p_limit=20000):
    sieve = bytearray([1]) * (p_limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(p_limit) + 1):
        if sieve[i]:
            for j in range(i * i, p_limit + 1, i):
                sieve[j] = 0
    num = 1
    den = 1
    for p in range(3, p_limit + 1, 2):
        if sieve[p]:
            pm1 = p - 1
            num *= pm1 * pm1 - 1
            den *= pm1 * pm1
            g = math.gcd(num, den)
            if g > 1:
                num //= g
                den //= g
    return cdiv(num * S_HI, den)


def build_log1p_table_S(max_x_int=10000):
    scale_x = 1000
    xs = []
    ys = []
    cur = 0
    max_scaled = max_x_int * scale_x
    while cur <= max_scaled:
        xs.append(cur)
        ys.append(log_rat_bounds_S(cur + scale_x, scale_x)[1])
        if cur < 2000:
            cur += 10
        else:
            nxt = (cur * 101) // 100
            cur = nxt if nxt > cur else cur + 1
    if xs[-1] < max_scaled:
        xs.append(max_scaled)
        ys.append(log_rat_bounds_S(max_scaled + scale_x, scale_x)[1])
    return scale_x, xs, ys


def lookup_log1p_hi_S(num, den, scale_x, xs, ys):
    if num <= 0:
        return 0
    key = cdiv(num * scale_x, den)
    idx = bisect.bisect_left(xs, key)
    if idx < len(xs):
        return ys[idx]
    return log_rat_bounds_S(num + den, den)[1]


# =============================================================================
# 2. Step 1: Simultaneous Self-Contained B_{pos, b} & B_{sym, b} at P_1 = 2,000,000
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
    require(base in (4, 8, 9), "base must be in {4, 8, 9}")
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


def certify_self_contained_B_both_base_b(base, spf, scale_x, xs, ys, c2_hi_S_HI, P1=2000000):
    """
    Simultaneously computes completely self-contained exact-Q upper bounds on BOTH:
      B_{pos, b} >= c_b^{fac} * C_2 * R_0^(b)    = 1 + sum_{q>=3 sqf, (q,2b)=1} A_{pos, b}^(2)(q),
      B_{sym, b} >= c_b^{fac} * C_2 * R_{sym}^(b) = 1 + sum_{q>=3 sqf, (q,2b)=1} A_{sym, b}^(2)(q),
    at Q_0 = P_1 = 2,000,000 (ZERO external R_0(b) citations!).
    For q = p_1...p_r > 1 odd squarefree coprime to 2*b:
      -1 in <b mod q> <=> all v_2(ord_{p_i}(b)) are equal and >= 1,
    giving w_{sym, b}(q) = 1 if q = 1 or -1 in <b mod q>, else 1/2.
    Since w_{sym, b}(q) <= 1 for all q > Q_0, the identical 4-piece tail bound T_{0, b}(P_1)
    rigorously majorizes both tails.
    """
    require(base in (4, 8, 9) and P1 >= 2000000, "Invalid base or P1")
    ord_p_all = build_verified_prime_orders_base_b(spf, P1, base)
    M_half = (P1 - 1) // 2

    ord_arr = [0] * (M_half + 1)
    phi2_arr = [0] * (M_half + 1)
    # v2_arr[i] = common v_2(ord_p(b)) >= 1 if -1 in <b mod q>, else 0
    v2_arr = [0] * (M_half + 1)
    ord_arr[0] = 1
    phi2_arr[0] = 1
    sum_r0_S = S
    sum_rsym_S = S

    for i in range(1, M_half + 1):
        p = spf[i]
        if p == 0:
            q = 2 * i + 1
            if base % q == 0:
                continue
            o = ord_p_all[q]
            ph = q - 2
            v2_q = v2_int(o)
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
            v1 = v2_arr[pi]
            v2_p = v2_int(o2)
            v2_q = v1 if (v1 > 0 and v1 == v2_p) else 0
        ord_arr[i] = o
        phi2_arr[i] = ph
        v2_arr[i] = v2_q
        term_pos = cdiv(S, ph * o)
        sum_r0_S += term_pos
        if v2_q > 0:
            sum_rsym_S += term_pos
        else:
            sum_rsym_S += cdiv(S, 2 * ph * o)

    # Self-contained 4-piece tail bound T_{0, b}(P_1)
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
    require(P_mid * P_mid < Q0, "Expected P_mid^2 < Q0")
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

    p1_best = None
    for num8 in num8_list:
        val = cdiv(prod_t[num8] * S * S, pow_eighth_lo_S(Q0, 1, num8) * logb_Q0_lo_S)
        if p1_best is None or val < p1_best:
            p1_best = val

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
    r0_ub_S = sum_r0_S + tail_S
    rsym_ub_S = sum_rsym_S + tail_S

    opfs = odd_prime_factors(base)
    fac_num = 1
    fac_den = 1
    pfac2 = Fraction(2, 1)
    for p in opfs:
        fac_num *= (p - 1) * (p - 1)
        fac_den *= p * (p - 2)
        pfac2 *= Fraction(p, p - 1)
    B_pos_frac = Fraction(fac_num * c2_hi_S_HI * r0_ub_S, fac_den * S_HI * S)
    B_sym_frac = Fraction(fac_num * c2_hi_S_HI * rsym_ub_S, fac_den * S_HI * S)
    return B_pos_frac, B_sym_frac, pfac2, sum_r0_S, sum_rsym_S, tail_S, len(ord_p_all)


# =============================================================================
# 3. Step 2: Exact 1D (Signed) & 2D Complex (Positive) De Bruijn Certificates
# =============================================================================

def build_cos_2pi_grid_hi(D, pi_lo, pi_hi):
    require(D > 0 and D % 4 == 0, "build_cos_2pi_grid_hi requires 4 | D")
    half_pi_lo = pi_lo // 2
    qD = D // 4
    hD = D // 2
    q_lo = [0] * (qD + 1)
    q_hi = [0] * (qD + 1)
    q_lo[0] = S_HI
    q_hi[0] = S_HI
    q_lo[qD] = 0
    q_hi[qD] = 0
    for k in range(1, qD):
        th_lo = (2 * k * pi_lo) // D
        th_hi = cdiv(2 * k * pi_hi, D)
        q_lo[k], q_hi[k] = cos_interval_bounds_hi(th_lo, th_hi, half_pi_lo)

    cos_hi = [0] * (D + 1)
    for k in range(D + 1):
        km = k if k <= hD else (D - k)
        if km <= qD:
            cos_hi[k] = q_hi[km]
        else:
            cos_hi[k] = -q_lo[hD - km]
    return cos_hi


def certify_1d_signed_debruijn_base(base, m_word, gamma_frac, h_frac, t_pos, t_neg, pi_lo, pi_hi):
    """
    Certifies meas({alpha in R/Z : |Re G_b(alpha)| > h_frac * L_b}) <<_b b^{-gamma * L_b}.
    For odd base b = 9, exact reflection symmetry x_L(alpha + 1/2) = -x_L(alpha) makes
    1-sided certification (+x_L > h_frac) sufficient; for even bases b in {4, 8},
    BOTH +x_L > h_frac (at t_pos) AND -x_L > h_frac (at t_neg) are certified!
    """
    N_st = base ** m_word
    # Use D = 4 * N_st so 4 | D always holds (including odd N_st = 9^3 = 729!)
    D = 4 * N_st
    half_pi_lo = pi_lo // 2
    qD = N_st
    hD = 2 * N_st
    # Build both cos_lo and cos_hi on k / D (0 <= k <= D)
    q_lo = [0] * (qD + 1)
    q_hi = [0] * (qD + 1)
    q_lo[0] = S_HI
    q_hi[0] = S_HI
    for k in range(1, qD):
        th_lo = (2 * k * pi_lo) // D
        th_hi = cdiv(2 * k * pi_hi, D)
        q_lo[k], q_hi[k] = cos_interval_bounds_hi(th_lo, th_hi, half_pi_lo)
    cos_lo = [0] * (D + 1)
    cos_hi = [0] * (D + 1)
    for k in range(D + 1):
        km = k if k <= hD else (D - k)
        if km <= qD:
            cos_lo[k] = q_lo[km]
            cos_hi[k] = q_hi[km]
        else:
            cos_lo[k] = -q_hi[hD - km]
            cos_hi[k] = -q_lo[hD - km]

    _, lnb_hi_hi = log_rat_bounds_hi(base, 1)
    g_lnb_hi = cdiv(gamma_frac.numerator * lnb_hi_hi, gamma_frac.denominator)

    def _run_side(sgn, t_frac):
        t_num, t_den = t_frac.numerator, t_frac.denominator
        cmax_hi = [0] * N_st
        for s in range(N_st):
            A = 4 * s
            B = 4 * (s + 1)
            if sgn == 1:
                if A == 0 or B == D:
                    cmax_hi[s] = S_HI
                else:
                    ca, cb = cos_hi[A], cos_hi[B]
                    cmax_hi[s] = ca if ca >= cb else cb
            else:
                # max of -cos on [A/D, B/D] = -min of cos; interior max of -cos is at u = 1/2 (k = hD)
                if A <= hD <= B:
                    cmax_hi[s] = S_HI
                else:
                    na, nb = -cos_lo[A], -cos_lo[B]
                    cmax_hi[s] = na if na >= nb else nb
        w_hi = [cdiv(exp_signed_hi(cdiv(t_num * cmax_hi[s], t_den)), base) for s in range(N_st)]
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
            require(mx > 0, f"1D b={base} sgn={sgn}: zero power-iter vector")
            v = [max(1, (val * V_SCALE) // mx) for val in nv]
        lam_hi = 0
        for s in range(N_st):
            idx = (base * s) % N_st
            acc = 0
            for d in range(base):
                acc += v[idx + d]
            row_hi = cdiv(w_hi[s] * acc, v[s])
            if row_hi > lam_hi:
                lam_hi = row_hi
        th_lo = (t_num * h_frac.numerator * S_HI) // (t_den * h_frac.denominator)
        rhs_arg_lo = th_lo - g_lnb_hi
        require(rhs_arg_lo > 0, f"1D b={base} sgn={sgn}: t*h <= gamma*log(b)")
        rhs_exp_lo = exp_pos_bounds_hi(rhs_arg_lo, rhs_arg_lo)[0]
        require(lam_hi < rhs_exp_lo, f"1D b={base} sgn={sgn}: Collatz-Wielandt FAILED")
        return lam_hi, rhs_exp_lo

    lp, rp = _run_side(1, t_pos)
    if base % 2 == 0:
        require(t_neg is not None, f"Even base b={base} requires negative-tail t_neg")
        lm, rm = _run_side(-1, t_neg)
        return (lp, rp), (lm, rm)
    return (lp, rp), None


def certify_2d_complex_debruijn_base(base, m_word, gamma_frac, h_frac, t_list_13, pi_lo, pi_hi, cos_hi_grid):
    M_ang = 24
    require(len(t_list_13) == 13, "Expected 13 t parameters for j = 0..12")
    N_st = base ** m_word
    D = M_ang * N_st
    require(len(cos_hi_grid) == D + 1, "cos_hi_grid length mismatch")

    half_pi_lo = pi_lo // 2
    cos_pi_24_lo, _ = cos_interval_bounds_hi(pi_lo // 24, cdiv(pi_hi, 24), half_pi_lo)
    require(cos_pi_24_lo > (9914 * S_HI) // 10000, "cos(pi/24) lower bound sanity failed")

    _, lnb_hi_hi = log_rat_bounds_hi(base, 1)
    g_lnb_hi = cdiv(gamma_frac.numerator * lnb_hi_hi, gamma_frac.denominator)

    worst_ratio_num = 0
    worst_j = -1
    worst_lam = 0
    worst_rhs = 0

    for j in range(13):
        t_frac = t_list_13[j]
        t_num, t_den = t_frac.numerator, t_frac.denominator
        cmax_hi = [0] * N_st
        for s in range(N_st):
            A = (M_ang * s - j * N_st) % D
            B = A + M_ang
            if A == 0 or B >= D:
                cmax_hi[s] = S_HI
            else:
                ca = cos_hi_grid[A]
                cb = cos_hi_grid[B]
                cmax_hi[s] = ca if ca >= cb else cb

        w_hi = [cdiv(exp_signed_hi(cdiv(t_num * cmax_hi[s], t_den)), base) for s in range(N_st)]
        v = [V_SCALE] * N_st
        for _ in range(55):
            nv = [0] * N_st
            for s in range(N_st):
                idx = (base * s) % N_st
                acc = 0
                for d in range(base):
                    acc += v[idx + d]
                nv[s] = w_hi[s] * acc
            mx = max(nv)
            require(mx > 0, f"2D b={base} j={j}: zero vector")
            v = [max(1, (val * V_SCALE) // mx) for val in nv]

        lam_hi = 0
        for s in range(N_st):
            idx = (base * s) % N_st
            acc = 0
            for d in range(base):
                acc += v[idx + d]
            row_hi = cdiv(w_hi[s] * acc, v[s])
            if row_hi > lam_hi:
                lam_hi = row_hi

        th_eff_lo = (t_num * h_frac.numerator * cos_pi_24_lo) // (t_den * h_frac.denominator)
        rhs_arg_lo = th_eff_lo - g_lnb_hi
        require(rhs_arg_lo > 0, f"2D b={base} j={j}: t*h*cos(pi/24) <= gamma*log(b)")
        rhs_exp_lo = exp_pos_bounds_hi(rhs_arg_lo, rhs_arg_lo)[0]
        require(lam_hi < rhs_exp_lo, f"2D b={base} j={j}: Collatz-Wielandt FAILED")
        ratio_s = cdiv(lam_hi * S, rhs_exp_lo)
        if ratio_s > worst_ratio_num:
            worst_ratio_num = ratio_s
            worst_j = j
            worst_lam = lam_hi
            worst_rhs = rhs_exp_lo

    return worst_j, worst_lam, worst_rhs


# =============================================================================
# 4. Step 3: Exact Rational Gram Tables A_{pos, b}^{(2d)}(q) & A_{sym, b}^{(2d)}(q)
# =============================================================================

def compute_exact_A_both_tables(base, Q_fin, max_d_pos, max_d_sym):
    """
    Computes EXACT rational A_{pos, b}^{(2d)}(q) (1 <= d <= max_d_pos) AND
    A_{sym, b}^{(2d)}(q) (1 <= d <= max_d_sym) for all odd squarefree 3 <= q <= Q_fin
    with gcd(q, 2*b) = 1 via exact integer cyclic convolutions & Parseval divisor-bucket formula.
    """
    rows_pos = []
    rows_sym = []
    sums_pos = {d: Fraction(0, 1) for d in range(1, max_d_pos + 1)}
    sums_sym = {d: Fraction(0, 1) for d in range(1, max_d_sym + 1)}

    for q in range(3, Q_fin + 1, 2):
        if math.gcd(q, base) != 1:
            continue
        tmp = q
        pfs = []
        sqf = True
        p = 3
        while p * p <= tmp:
            if tmp % p == 0:
                pfs.append(p)
                tmp //= p
                if tmp % p == 0:
                    sqf = False
                    break
            p += 2
        if not sqf:
            continue
        if tmp > 1:
            pfs.append(tmp)

        phi_q = 1
        for pr in pfs:
            phi_q *= (pr - 1)

        pows = []
        v = base % q
        while True:
            pows.append(v)
            if v == 1:
                break
            v = (v * base) % q
        e = len(pows)
        require(pow(base, e, q) == 1, f"Subgroup order failed at q={q}")
        sym_pows = pows + [(-pw) % q for pw in pows]
        e2 = 2 * e

        divs_mu = [(1, 1 if len(pfs) % 2 == 0 else -1)]
        for pr in pfs:
            divs_mu = divs_mu + [(a * pr, -mu) for a, mu in divs_mu]

        # Positive convolutions
        n_cur = [0] * q
        for pw in pows:
            n_cur[pw] += 1
        A_p_row = {}
        e_pow = e * e
        for d in range(1, max_d_pos + 1):
            if d > 1:
                nxt = [0] * q
                for u in range(q):
                    cu = n_cur[u]
                    if cu:
                        for pw in pows:
                            nxt[(u + pw) % q] += cu
                n_cur = nxt
                e_pow *= (e * e)
            num = 0
            for a, mu_qa in divs_mu:
                if a == 1:
                    s_sq = (e ** d) * (e ** d)
                elif a == q:
                    s_sq = sum(c * c for c in n_cur)
                else:
                    buckets = [0] * a
                    for u in range(q):
                        buckets[u % a] += n_cur[u]
                    s_sq = sum(c * c for c in buckets)
                num += mu_qa * a * s_sq
            val = Fraction(num, phi_q * phi_q * e_pow)
            require(val >= 0, f"Negative A_pos at b={base}, q={q}, d={d}")
            if d > 1:
                require(val <= A_p_row[1], f"Monotonicity A_pos failed at b={base}, q={q}, d={d}")
            A_p_row[d] = val
            sums_pos[d] += val
        rows_pos.append((q, A_p_row))

        # Signed convolutions (multiset M_q^{sym, b} of size 2*e)
        s_cur = [0] * q
        for pw in sym_pows:
            s_cur[pw] += 1
        A_s_row = {}
        e2_pow = e2 * e2
        for d in range(1, max_d_sym + 1):
            if d > 1:
                nxt = [0] * q
                for u in range(q):
                    cu = s_cur[u]
                    if cu:
                        for pw in sym_pows:
                            nxt[(u + pw) % q] += cu
                s_cur = nxt
                e2_pow *= (e2 * e2)
            num = 0
            for a, mu_qa in divs_mu:
                if a == 1:
                    s_sq = (e2 ** d) * (e2 ** d)
                elif a == q:
                    s_sq = sum(c * c for c in s_cur)
                else:
                    buckets = [0] * a
                    for u in range(q):
                        buckets[u % a] += s_cur[u]
                    s_sq = sum(c * c for c in buckets)
                num += mu_qa * a * s_sq
            val = Fraction(num, phi_q * phi_q * e2_pow)
            require(val >= 0 and val <= A_p_row[d], f"A_sym bounds failed at b={base}, q={q}, d={d}")
            if d > 1:
                require(val <= A_s_row[1], f"Monotonicity A_sym failed at b={base}, q={q}, d={d}")
            A_s_row[d] = val
            sums_sym[d] += val
        rows_sym.append((q, A_s_row))

    # Hand-computed exact cross-checks
    qp = dict(rows_pos)
    qs = dict(rows_sym)
    if base == 4:
        for d in range(1, max_d_pos + 1):
            require(qp[3][d] == Fraction(1, 2), f"b=4 q=3 pos d={d}")
        for d in range(1, max_d_sym + 1):
            require(qs[3][d] == Fraction(1, 2 ** (2 * d + 1)), f"b=4 q=3 sym d={d}")
        require(qp[5][1] == Fraction(3, 32) and qs[5][1] == Fraction(3, 32), "b=4 q=5 d=1")
    elif base == 8:
        for d in range(1, max_d_pos + 1):
            require(qp[7][d] == Fraction(1, 6), f"b=8 q=7 pos d={d}")
            require(qp[3][d] == Fraction(1, 2 ** (2 * d + 1)), f"b=8 q=3 pos d={d}")
        for d in range(1, max_d_sym + 1):
            require(qs[3][d] == Fraction(1, 2 ** (2 * d + 1)), f"b=8 q=3 sym d={d}")
    elif base == 9:
        require(qp[5][1] == Fraction(3, 32) and qs[5][1] == Fraction(3, 32), "b=9 q=5 d=1")
        for d in range(1, max_d_pos + 1):
            require(qp[7][d] == Fraction(2 ** d, 6 * (9 ** d)), f"b=9 q=7 pos Gauss-sum d={d}")
        for d in range(1, max_d_sym + 1):
            require(qs[7][d] == Fraction(1, 6 ** (2 * d + 1)), f"b=9 q=7 sym d={d}")

    return rows_pos, rows_sym, sums_pos, sums_sym


def eval_signed_Id_exact(d, c_frac, h_frac, pfac2, B_sym_frac, A_tail_sym, rows_sym, sums_sym, C1_eff, dM_frac, lnb_hi_frac):
    """
    Exact rational upper bound I_{d, ub}^{sym}(c) for F_d(x) = x^d - c * L_b^2 * x^{d-2} (d >= 3):
      phi_d(u) = u^{d-3} * (u - c)^2, u_crit = ((d-3)/(d-1)) * c <= h^2.
      For d = 3, k = 0: phi_3(u) = (u - c)^2 has u_crit = 0, so H_3 = max(c^2, (h^2 - c)^2) >= c^2.
      With a_N := R_M(0) / (N * log(N)) >= dM - o(1) and r_2^{(b), signed}(0) = (1/2) * L_b, the
      combined major- and minor-arc h = 0 diagonal contribution after dividing by N * L_b^6 is
        (log(b) / 2) * [c^2 * a_N + H_3 * (1 - a_N)] + o(1)
        <= (log(b) / 2) * [c^2 * dM + H_3 * (1 - dM)] + o(1),
      because the coefficient (c^2 - H_3) of a_N is nonpositive (retaining u_crit = 0 guarantees
      H_3 >= c^2). Enclosed outward-UP via lnb_hi_frac. For d >= 4, all h = 0 major-arc terms are
      O_b(N * L_b^{d+3}) = o(N * L_b^{2d}).
    """
    require(d >= 3 and Fraction(0, 1) <= c_frac < Fraction(1, 1), "eval_signed_Id_exact invalid d, c")
    k = d - 3
    h2 = h_frac * h_frac
    u_crit = Fraction(k, k + 2) * c_frac
    require(u_crit <= h2, f"u_crit={u_crit} > h^2={h2}")

    def phi_d(u):
        return (u ** k) * ((u - c_frac) * (u - c_frac))

    H_d = max(phi_d(u_crit), phi_d(h2))
    M_d = max(phi_d(u_crit), (Fraction(1, 1) - c_frac) * (Fraction(1, 1) - c_frac))
    # Verify per-modulus PSD Q_{d, q} = A^{(2d)}(q) - 2*c*A^{(2d-2)}(q) + c^2*A^{(2d-4)}(q) >= 0
    for q, arow in rows_sym:
        q_psd = arow[d] - 2 * c_frac * arow[d - 1] + c_frac * c_frac * arow[d - 2]
        require(q_psd >= 0, f"Per-modulus PSD failed at q={q}, d={d}")
    Q_sum = sums_sym[d] - 2 * c_frac * sums_sym[d - 1] + c_frac * c_frac * sums_sym[d - 2]
    maj_h0 = Fraction(1, 2) * c_frac * c_frac * dM_frac * lnb_hi_frac if d == 3 else Fraction(0, 1)
    maj = pfac2 * ((Fraction(1, 1) - c_frac) ** 2 + Q_sum + M_d * A_tail_sym) + maj_h0
    min_fac = Fraction(1, 2) * (Fraction(1, 1) - dM_frac) * lnb_hi_frac + Fraction(1, 2) * (C1_eff - Fraction(2, 1)) * pfac2 * B_sym_frac
    return maj + H_d * min_fac


def eval_pos_Id_exact(d, h_frac, pfac2, B_pos_frac, A_tail_pos, sums_pos, C1_eff, dM_frac, lnb_hi_frac):
    maj = pfac2 * (Fraction(1, 1) + sums_pos[d] + A_tail_pos)
    min_fac = (Fraction(1, 1) - dM_frac) * lnb_hi_frac + Fraction(1, 2) * (C1_eff - Fraction(2, 1)) * pfac2 * B_pos_frac
    return maj + (h_frac ** (2 * d - 2)) * min_fac


def main():
    t0_ns = time.monotonic_ns()
    print("=" * 92)
    print("100% PURE EXACT-Q CERTIFIER: SIGNED (+-b^nu) & ALL-POSITIVE (+b^nu) LINNIK-GOLDBACH")
    print("  FOR PERFECT-POWER BASES b in {4, 8, 9} ((2^k)^2, (2^k)^3, (3^k)^2) — UNCOND & GRH")
    print("=" * 92)

    P1 = 2000000
    Q_fin = 400
    pi_lo, pi_hi = pi_bounds_hi()
    c2_hi_S_HI = compute_C2_upper_exact_Q(20000)
    spf = build_odd_spf(P1)
    scale_x, xs, ys = build_log1p_table_S(10000)

    C1_ours = Fraction(11754061837036680, 1781072417989817) + Fraction(1, 10000)
    C1_jt = Fraction(67814, 10000) + Fraction(1, 10000)
    regimes_uncond = [
        ("Ours C1+1e-4, dM=11/25", C1_ours, Fraction(11, 25)),
        ("Ours C1+1e-4, dM=0    ", C1_ours, Fraction(0, 1)),
        ("JT 6.7814+1e-4,dM=11/25", C1_jt,   Fraction(11, 25)),
        ("JT 6.7814+1e-4,dM=0   ", C1_jt,   Fraction(0, 1)),
    ]
    regimes_grh = [
        ("Ours C1+1e-4, dM=1/2  ", C1_ours, Fraction(1, 2)),
        ("Ours C1+1e-4, dM=0    ", C1_ours, Fraction(0, 1)),
        ("JT 6.7814+1e-4,dM=1/2 ", C1_jt,   Fraction(1, 2)),
        ("JT 6.7814+1e-4,dM=0   ", C1_jt,   Fraction(0, 1)),
    ]

    configs = [
        (4, 5, 4, 9, 4,
         Fraction(838, 1000), Fraction(24, 10), Fraction(53, 10),
         Fraction(777, 1000), Fraction(21, 10), Fraction(32, 10),
         Fraction(848, 1000), [Fraction(x, 10) for x in [25, 27, 52, 98, 98, 98, 63, 27, 25, 27, 57, 98, 98]],
         Fraction(787, 1000), [Fraction(x, 10) for x in [21, 22, 28, 56, 70, 59, 29, 23, 21, 23, 28, 57, 70]]),
        (8, 3, 3, 12, 5,
         Fraction(913, 1000), Fraction(56, 10), Fraction(64, 10),
         Fraction(870, 1000), Fraction(41, 10), Fraction(42, 10),
         Fraction(922, 1000), [Fraction(x, 10) for x in [57, 62, 67, 58, 58, 68, 61, 57, 64, 66, 57, 59, 69]],
         Fraction(878, 1000), [Fraction(x, 10) for x in [41, 42, 42, 41, 41, 42, 42, 41, 42, 42, 41, 41, 42]]),
        (9, 3, 3, 20, 8,
         Fraction(923, 1000), Fraction(65, 10), None,
         Fraction(882, 1000), Fraction(45, 10), None,
         Fraction(932, 1000), [Fraction(x, 10) for x in [65, 70, 70, 65, 70, 70, 65, 70, 70, 65, 70, 70, 65]],
         Fraction(891, 1000), [Fraction(x, 10) for x in [46, 46, 46, 46, 46, 46, 46, 46, 46, 46, 46, 46, 46]]),
    ]

    # Exact regression locks on self-contained ceilings (strictly verified via require())
    B_CEILINGS = {
        4: (Fraction(188489026, 10**8), Fraction(136852349, 10**8), 148932, 161),
        8: (Fraction(155996264, 10**8), Fraction(136453413, 10**8), 148932, 161),
        9: (Fraction(126397747, 10**8), Fraction(117219662, 10**8), 148931, 120),
    }

    # Locked SIGNED configurations per base:
    #   (label, is_grh, is_asym, d1, d2, c1, c2, tau, [lb_r0, lb_r1, lb_r2, lb_r3]) (None = skip regime)
    SIGNED_LOCKS = {
        4: [
            ("UNCOND ASYM EVEN K=7  (3+4)", False, True,  3, 4, Fraction(8, 25),  Fraction(1, 2),   Fraction(9, 5),
             [Fraction(170, 1000), Fraction(159, 1000), Fraction(154, 1000), Fraction(142, 1000)]),
            ("UNCOND SYM  EVEN K=8  (4+4)", False, False, 4, 4, Fraction(1, 2),   Fraction(1, 2),   Fraction(1, 1),
             [Fraction(270, 1000), Fraction(261, 1000), Fraction(263, 1000), Fraction(254, 1000)]),
            ("GRH    SYM  EVEN K=6  (3+3)", True,  False, 3, 3, Fraction(3, 10),  Fraction(3, 10),  Fraction(1, 1),
             [Fraction(251, 1000), Fraction(250, 1000), Fraction(228, 1000), Fraction(227, 1000)]),
        ],
        8: [
            ("UNCOND ASYM EVEN K=9  (4+5)", False, True,  4, 5, Fraction(3, 5),   Fraction(17, 25), Fraction(8, 5),
             [Fraction(41, 1000),  Fraction(28, 1000),  Fraction(34, 1000),  Fraction(22, 1000)]),
            ("UNCOND SYM  EVEN K=10 (5+5)", False, False, 5, 5, Fraction(17, 25), Fraction(17, 25), Fraction(1, 1),
             [Fraction(72, 1000),  Fraction(65, 1000),  Fraction(68, 1000),  Fraction(61, 1000)]),
            ("GRH    ASYM EVEN K=7  (3+4)", True,  True,  3, 4, Fraction(19, 50), Fraction(14, 25), Fraction(11, 5),
             [Fraction(21, 1000),  Fraction(4, 1000),   Fraction(4, 1000),   None]),
            ("GRH    SYM  EVEN K=8  (4+4)", True,  False, 4, 4, Fraction(14, 25), Fraction(14, 25), Fraction(1, 1),
             [Fraction(146, 1000), Fraction(131, 1000), Fraction(139, 1000), Fraction(124, 1000)]),
        ],
        9: [
            ("UNCOND SYM  EVEN K=14 (7+7)", False, False, 7, 7, Fraction(19, 25), Fraction(19, 25), Fraction(1, 1),
             [Fraction(11, 1000),  Fraction(9, 1000),   Fraction(10, 1000),  Fraction(8, 1000)]),
            ("UNCOND ASYM ODD  K=13 (6+7)", False, True,  6, 7, Fraction(37, 50), Fraction(19, 25), Fraction(6, 5),
             [Fraction(3, 1000),   Fraction(3, 10000),  Fraction(1, 1000),   None]),
            ("UNCOND ASYM ODD  K=15 (7+8)", False, True,  7, 8, Fraction(19, 25), Fraction(39, 50), Fraction(1, 1),
             [Fraction(15, 1000),  Fraction(13, 1000),  Fraction(14, 1000),  Fraction(12, 1000)]),
            ("GRH    SYM  EVEN K=10 (5+5)", True,  False, 5, 5, Fraction(16, 25), Fraction(16, 25), Fraction(1, 1),
             [Fraction(15, 1000),  Fraction(9, 1000),   Fraction(11, 1000),  Fraction(5, 1000)]),
            ("GRH    ASYM ODD  K=11 (5+6)", True,  True,  5, 6, Fraction(16, 25), Fraction(17, 25), Fraction(6, 5),
             [Fraction(34, 1000),  Fraction(30, 1000),  Fraction(31, 1000),  Fraction(27, 1000)]),
        ],
    }

    # Locked ALL-POSITIVE configurations per base:
    #   (label, is_grh, is_asym, d1, d2, cap_frac, tau, [lb_r0, lb_r1, lb_r2, lb_r3])
    POS_LOCKS = {
        4: [
            ("UNCOND MOD-3 BOOST EVEN K=10 (5+5)",   False, False,  5,  5, Fraction(6, 1),  Fraction(1, 1),
             [Fraction(289, 1000), Fraction(126, 1000), Fraction(198, 1000), Fraction(34, 1000)]),
            ("UNCOND FIXED-K     EVEN K=18 (9+9)",   False, False,  9,  9, Fraction(4, 1),  Fraction(1, 1),
             [Fraction(180, 1000), Fraction(136, 1000), Fraction(155, 1000), Fraction(112, 1000)]),
            ("GRH    MOD-3 BOOST EVEN K=8  (4+4)",   True,  False,  4,  4, Fraction(6, 1),  Fraction(1, 1),
             [Fraction(562, 1000), Fraction(398, 1000), Fraction(481, 1000), Fraction(316, 1000)]),
            ("GRH    FIXED-K     EVEN K=14 (7+7)",   True,  False,  7,  7, Fraction(4, 1),  Fraction(1, 1),
             [Fraction(315, 1000), Fraction(276, 1000), Fraction(296, 1000), Fraction(257, 1000)]),
        ],
        8: [
            ("UNCOND MOD-7 BOOST EVEN K=20 (10+10)", False, False, 10, 10, Fraction(14, 3), Fraction(1, 1),
             [Fraction(237, 1000), Fraction(25, 1000),  Fraction(171, 1000), None]),
            ("UNCOND FIXED-K     EVEN K=24 (12+12)", False, False, 12, 12, Fraction(4, 1),  Fraction(1, 1),
             [Fraction(107, 1000), None,                Fraction(60, 1000),  None]),
            ("GRH    MOD-7 BOOST EVEN K=14 (7+7)",   True,  False,  7,  7, Fraction(14, 3), Fraction(1, 1),
             [Fraction(444, 1000), Fraction(226, 1000), Fraction(385, 1000), Fraction(166, 1000)]),
            ("GRH    FIXED-K     EVEN K=16 (8+8)",   True,  False,  8,  8, Fraction(4, 1),  Fraction(1, 1),
             [Fraction(174, 1000), Fraction(5, 1000),   Fraction(128, 1000), None]),
        ],
        9: [
            ("UNCOND FIXED-K     EVEN K=38 (19+19)", False, False, 19, 19, Fraction(4, 1),  Fraction(1, 1),
             [Fraction(82, 1000),  Fraction(6, 1000),   Fraction(55, 1000),  None]),
            ("UNCOND FIXED-K     ODD  K=37 (18+19)", False, True,  18, 19, Fraction(4, 1),  Fraction(11, 10),
             [Fraction(19, 1000),  None,                None,                None]),
            ("UNCOND FIXED-K     ODD  K=39 (19+20)", False, True,  19, 20, Fraction(4, 1),  Fraction(11, 10),
             [Fraction(131, 1000), Fraction(59, 1000),  Fraction(105, 1000), Fraction(34, 1000)]),
            ("GRH    FIXED-K     EVEN K=24 (12+12)", True,  False, 12, 12, Fraction(4, 1),  Fraction(1, 1),
             [Fraction(93, 1000),  Fraction(6, 1000),   Fraction(65, 1000),  None]),
            ("GRH    FIXED-K     ODD  K=25 (12+13)", True,  True,  12, 13, Fraction(4, 1),  Fraction(11, 10),
             [Fraction(172, 1000), Fraction(95, 1000),  Fraction(148, 1000), Fraction(71, 1000)]),
        ],
    }

    total_signed_passed = 0
    total_pos_passed = 0
    for (
        b, m1d, m2d, max_dp, max_ds,
        hs_u, tps_u, tms_u, hs_g, tps_g, tms_g,
        hp_u, t2d_u, hp_g, t2d_g
    ) in configs:
        tb0 = time.monotonic_ns()
        print("=" * 92)
        print(f"BASE b = {b} (1D m={m1d}, 2D m={m2d}, Q_fin={Q_fin})")
        print("=" * 92)
        B_pos, B_sym, pfac2, sr0, srs, tail_S, n_ord = certify_self_contained_B_both_base_b(
            b, spf, scale_x, xs, ys, c2_hi_S_HI, P1=P1
        )
        bpos_cap, bsym_cap, exp_n_ord, exp_n_sqf = B_CEILINGS[b]
        require(n_ord == exp_n_ord, f"b={b}: prime count mismatch ({n_ord} != {exp_n_ord})")
        require(B_pos <= bpos_cap, f"b={b}: B_pos regression lock failed ({B_pos} > {bpos_cap})")
        require(B_sym <= bsym_cap, f"b={b}: B_sym regression lock failed ({B_sym} > {bsym_cap})")
        tb1 = time.monotonic_ns()
        print(f"[Step 1] B_pos <= {fmt_frac_up(B_pos, 8)}, B_sym <= {fmt_frac_up(B_sym, 8)} "
              f"(R0_fin<={fmt_dec_up(sr0, S, 6)}, Rsym_fin<={fmt_dec_up(srs, S, 6)}, tail<={fmt_dec_up(tail_S, S, 6)}, "
              f"pfac2={pfac2}, primes={n_ord}, {(tb1 - tb0)//1000000} ms)")

        # Step 2: 1D Signed + 2D Complex De Bruijn
        res1_u = certify_1d_signed_debruijn_base(b, m1d, Fraction(601, 1000), hs_u, tps_u, tms_u, pi_lo, pi_hi)
        res1_g = certify_1d_signed_debruijn_base(b, m1d, Fraction(501, 1000), hs_g, tps_g, tms_g, pi_lo, pi_hi)
        cos_grid_2d = build_cos_2pi_grid_hi(24 * (b ** m2d), pi_lo, pi_hi)
        wj_u, wl_u, wr_u = certify_2d_complex_debruijn_base(b, m2d, Fraction(601, 1000), hp_u, t2d_u, pi_lo, pi_hi, cos_grid_2d)
        wj_g, wl_g, wr_g = certify_2d_complex_debruijn_base(b, m2d, Fraction(501, 1000), hp_g, t2d_g, pi_lo, pi_hi, cos_grid_2d)
        tb2 = time.monotonic_ns()
        print(f"[Step 2] 1D Signed & 2D Complex De Bruijn CERTIFIED ({(tb2 - tb1)//1000000} ms):")
        print(f"    1D UNCOND (h={hs_u}): +Lam <= {fmt_dec_up(res1_u[0][0], S_HI, 6)} < {fmt_dec_trunc(res1_u[0][1], S_HI, 6)}"
              + (f" | -Lam <= {fmt_dec_up(res1_u[1][0], S_HI, 6)} < {fmt_dec_trunc(res1_u[1][1], S_HI, 6)}" if res1_u[1] else " (1-sided sym)"))
        print(f"    1D GRH    (h={hs_g}): +Lam <= {fmt_dec_up(res1_g[0][0], S_HI, 6)} < {fmt_dec_trunc(res1_g[0][1], S_HI, 6)}"
              + (f" | -Lam <= {fmt_dec_up(res1_g[1][0], S_HI, 6)} < {fmt_dec_trunc(res1_g[1][1], S_HI, 6)}" if res1_g[1] else " (1-sided sym)"))
        print(f"    2D UNCOND (h={hp_u}): worst j={wj_u}/24, Lam <= {fmt_dec_up(wl_u, S_HI, 6)} < {fmt_dec_trunc(wr_u, S_HI, 6)}")
        print(f"    2D GRH    (h={hp_g}): worst j={wj_g}/24, Lam <= {fmt_dec_up(wl_g, S_HI, 6)} < {fmt_dec_trunc(wr_g, S_HI, 6)}")

        # Step 3: Exact Gram tables
        rows_p, rows_s, sums_p, sums_s = compute_exact_A_both_tables(b, Q_fin, max_dp, max_ds)
        require(len(rows_p) == exp_n_sqf and len(rows_s) == exp_n_sqf, f"b={b}: sqf count mismatch")
        A_tail_p = (B_pos - Fraction(1, 1)) - sums_p[1]
        A_tail_s = (B_sym - Fraction(1, 1)) - sums_s[1]
        require(A_tail_p >= 0 and A_tail_s >= 0, f"b={b}: negative A_tail")
        tb3 = time.monotonic_ns()
        print(f"[Step 3] Gram Tables ({len(rows_p)} sqf q <= {Q_fin}): A_tail_pos <= {fmt_frac_up(A_tail_p, 6)}, "
              f"A_tail_sym <= {fmt_frac_up(A_tail_s, 6)} ({(tb3 - tb2)//1000000} ms)")

        _, lnb_hi_hi = log_rat_bounds_hi(b, 1)
        lnb_hi_frac = Fraction(lnb_hi_hi, S_HI)

        # Step 4A: Verify ALL locked SIGNED regimes
        print("  --- STEP 4A: LOCKED SIGNED (+-b^nu) REGIMES ---")
        for lbl, is_grh, is_asym, d1, d2, c1, c2, tau, lbs in SIGNED_LOCKS[b]:
            regs = regimes_grh if is_grh else regimes_uncond
            h_s = hs_g if is_grh else hs_u
            print(f"    [{lbl}] c1={c1}, c2={c2}, tau={tau}:")
            for idx_r, (rlbl, C1e, dMf) in enumerate(regs):
                lb_req = lbs[idx_r]
                if lb_req is None:
                    continue
                I1 = eval_signed_Id_exact(d1, c1, h_s, pfac2, B_sym, A_tail_s, rows_s, sums_s, C1e, dMf, lnb_hi_frac)
                if not is_asym:
                    mv = 4 * ((Fraction(1, 1) - c1) ** 2) - I1
                else:
                    I2 = eval_signed_Id_exact(d2, c2, h_s, pfac2, B_sym, A_tail_s, rows_s, sums_s, C1e, dMf, lnb_hi_frac)
                    m1 = Fraction(1, 1) - c1
                    m2 = Fraction(1, 1) - c2
                    num_m = 2 * (m1 + tau * m2) * (m1 + tau * m2) - I1 - tau * tau * I2
                    mv = Fraction(num_m.numerator * tau.denominator, num_m.denominator * (2 * tau.numerator))
                require(mv > lb_req, f"b={b} {lbl} {rlbl}: margin {mv} <= locked {lb_req}")
                total_signed_passed += 1
                print(f"      PASS | {rlbl} | M >= {fmt_frac_trunc(mv, 6)} > {fmt_frac_trunc(lb_req, 4)}")

        # Step 4B: Verify ALL locked ALL-POSITIVE regimes
        print("  --- STEP 4B: LOCKED ALL-POSITIVE (+b^nu ONLY) REGIMES ---")
        for lbl, is_grh, is_asym, d1, d2, cap_f, tau, lbs in POS_LOCKS[b]:
            regs = regimes_grh if is_grh else regimes_uncond
            h_p = hp_g if is_grh else hp_u
            print(f"    [{lbl}] cap={cap_f}, tau={tau}:")
            for idx_r, (rlbl, C1e, dMf) in enumerate(regs):
                lb_req = lbs[idx_r]
                if lb_req is None:
                    continue
                I1 = eval_pos_Id_exact(d1, h_p, pfac2, B_pos, A_tail_p, sums_p, C1e, dMf, lnb_hi_frac)
                if not is_asym:
                    mv = cap_f - I1
                else:
                    I2 = eval_pos_Id_exact(d2, h_p, pfac2, B_pos, A_tail_p, sums_p, C1e, dMf, lnb_hi_frac)
                    # Symmetric cap_f = 2/rho -> asymmetric leading coeff is (1+tau)^2/(2*tau*rho) = cap_f * (1+tau)^2 / (4*tau)
                    num_m = cap_f * (Fraction(1, 1) + tau) * (Fraction(1, 1) + tau) - 2 * I1 - 2 * tau * tau * I2
                    mv = Fraction(num_m.numerator * tau.denominator, num_m.denominator * (4 * tau.numerator))
                require(mv > lb_req, f"b={b} {lbl} {rlbl}: margin {mv} <= locked {lb_req}")
                total_pos_passed += 1
                print(f"      PASS | {rlbl} | M >= {fmt_frac_trunc(mv, 6)} > {fmt_frac_trunc(lb_req, 4)}")

    require(total_signed_passed == 46, f"Expected 46 locked signed regimes, got {total_signed_passed}")
    require(total_pos_passed == 43, f"Expected 43 locked all-positive regimes, got {total_pos_passed}")
    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1000000
    print("=" * 92)
    print(f"ALL {total_signed_passed} SIGNED + {total_pos_passed} ALL-POSITIVE = {total_signed_passed + total_pos_passed} REGIMES CERTIFIED ACROSS b in {{4, 8, 9}}! ({elapsed_ms} ms)")
    print("ZERO FLOAT (INTEGER MONOTONIC_NS TIMING), ZERO ASSERT, ZERO TRUE-DIVISION, ZERO EXTERNAL R_0(b).")
    print("=" * 92)


if __name__ == "__main__":
    main()
