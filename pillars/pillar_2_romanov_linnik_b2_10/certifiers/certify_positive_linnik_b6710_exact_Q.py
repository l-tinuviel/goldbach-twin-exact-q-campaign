"""
100% Pure Exact-Q Certifier for Phase 23:
  Classical All-Positive-Sign (+b^{nu_j} Only — ZERO Minus Signs!) Linnik-Goldbach
  and All-Positive Polignac-Linnik Prime-Difference Transfer Across Bases b in {6, 7, 10}
  (INCLUDING CLASSICAL ALL-POSITIVE POWERS OF TEN +10^{nu_j}!), Both Unconditional AND GRH,
  with ZERO external R_0(b) citations, featuring BOTH:
    (A) Mod-p_0 Support-Exclusion Reflection (p_0 = 5 for b = 6 giving 5 - I_d^+;
        p_0 = 3 for b in {7, 10} giving 6 - I_d^+), cutting target-class power counts by 42%-61%
        relative to uniform fixed-K bounds and covering every sufficiently large even N for b in {6, 10}
        via s in {0, ..., p_0 - 1} extra powers (and every sufficiently large integer N of either parity
        for b = 7 via shifts mod 6: s in {0, ..., 4} combined with the odd seed, or s in {0, ..., 5}
        from a single seed), AND
    (B) Uniform Fixed-K Reflection (4 - I_d^+), covering every sufficiently large even N
        simultaneously with a single fixed power count K!

  Using ONLY:
    - Frozen upstream Mode R C_1 = 11754061837036680 / 1781072417989817 (< 6.599430) or JT 6.7814
      (each with +10^-4 absorption), Pintz-Ruzsa 2020/2003 & Li-Liu 2026 major arcs, and classical
      Vinogradov-Vaughan (unconditional) / Pintz-Ruzsa 2003 (GRH) minor arcs;
    - Completely self-contained exact-Q upper bounds on R_0^(b) and B_{pos, b} at Q_0 = P_1 = 2,000,000
      (with explicit require regression guards for all three B_{pos, b} ceilings);
    - Exact 2D Complex De Bruijn Polygonalization (M = 24 angles -> 13 exact 1D real Collatz-Wielandt
      transfer-matrix certificates per base and gamma, V_SCALE = 10^35, exact cos(pi/24) lower bound);
    - Exact rational positive-sign Gram sums A_{pos, b}^{(2d)}(q) over odd squarefree 3 <= q <= 400
      with gcd(q, 2*b) = 1 via exact integer cyclic convolution & Parseval divisor-bucket formula
      (backed by exact hand-computed cross-checks for every base b in {6, 7, 10}).

ZERO floating-point arithmetic anywhere in the entire script; ZERO assert; ZERO true-division
'/' operator; ZERO third-party libraries; 100% anti-`python -O` (`python -B -W error -O` clean).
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
# 2. Step 1: Completely Self-Contained B_{pos, b} at Q_0 = P_1 = 2,000,000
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
    require(base in (6, 7, 10), "base must be in {6, 7, 10}")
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


def certify_self_contained_B_pos_base_b(base, spf, scale_x, xs, ys, c2_hi_S_HI, P1=2000000):
    """
    Completely self-contained exact-Q upper bound on:
      R_0^(b) = sum_{q >= 1 sqf, gcd(q, 2*b) = 1} 1 / (phi_2(q) * ord_q(b))
    and on:
      B_{pos, b} >= prod_{p|b, p>2} ((p-1)^2 / (p*(p-2))) * C_2 * R_0^(b)
                  = 1 + sum_{q >= 3 sqf, gcd(q, 2*b) = 1} A_{pos, b}^(2)(q)
    at Q_0 = P_1 = 2,000,000 (ZERO external R_0(b) citations!).
    """
    require(base in (6, 7, 10) and P1 >= 2000000, "Invalid base or P1")
    ord_p_all = build_verified_prime_orders_base_b(spf, P1, base)
    M_half = (P1 - 1) // 2

    ord_arr = [0] * (M_half + 1)
    phi2_arr = [0] * (M_half + 1)
    ord_arr[0] = 1
    phi2_arr[0] = 1
    sum_r0_S = S

    for i in range(1, M_half + 1):
        p = spf[i]
        if p == 0:
            q = 2 * i + 1
            if base % q == 0:
                continue
            o = ord_p_all[q]
            ph = q - 2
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
        ord_arr[i] = o
        phi2_arr[i] = ph
        sum_r0_S += cdiv(S, ph * o)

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

    opfs = odd_prime_factors(base)
    fac_num = 1
    fac_den = 1
    pfac2 = Fraction(2, 1)
    for p in opfs:
        fac_num *= (p - 1) * (p - 1)
        fac_den *= p * (p - 2)
        pfac2 *= Fraction(p, p - 1)
    B_pos_frac = Fraction(fac_num * c2_hi_S_HI * r0_ub_S, fac_den * S_HI * S)
    return B_pos_frac, pfac2, sum_r0_S, tail_S, len(ord_p_all)


# =============================================================================
# 3. Step 2: Exact 2D Complex De Bruijn Polygonalization (M = 24 Angles)
# =============================================================================

def build_cos_2pi_grid_hi(D, pi_lo, pi_hi):
    """
    Exact upper-bound table cos_hi[k] >= S_HI * cos(2*pi*k / D) for all 0 <= k <= D
    (requiring 4 | D so D/4 and D/2 are exact integers).
    """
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


def certify_2d_complex_debruijn_base(base, m_word, gamma_frac, h_frac, t_list_13, pi_lo, pi_hi, cos_hi_grid):
    """
    Certify meas({alpha in R/Z : |G_b(alpha)| > h_frac * L_b}) <<_b b^{-gamma * L_b}
    via M = 24 polygonalization:
      |z| <= (1 / cos(pi/24)) * max_{0 <= j < 24} Re(e(-j/24) * z).
    By the measure-preserving reflection alpha -> -alpha on R/Z, angles j and 24 - j have
    identical Lebesgue measure, so certifying all 13 angles j = 0, 1, ..., 12 suffices!
    """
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
                # 0 mod 1 lies in the closed shifted cell [A/D, B/D]
                cmax_hi[s] = S_HI
            else:
                # cos(2*pi*u) has no interior maximum on (0, 1), so max on [A/D, B/D] is at an endpoint
                ca = cos_hi_grid[A]
                cb = cos_hi_grid[B]
                cmax_hi[s] = ca if ca >= cb else cb

        w_hi = [0] * N_st
        for s in range(N_st):
            arg_hi = cdiv(t_num * cmax_hi[s], t_den)
            w_hi[s] = cdiv(exp_signed_hi(arg_hi), base)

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
            require(mx > 0, f"b={base} j={j}: zero vector in power iteration")
            v = [max(1, (val * V_SCALE) // mx) for val in nv]

        lam_hi = 0
        for s in range(N_st):
            require(v[s] > 0, f"b={base} j={j}: non-positive witness entry")
            idx = (base * s) % N_st
            acc = 0
            for d in range(base):
                acc += v[idx + d]
            row_hi = cdiv(w_hi[s] * acc, v[s])
            if row_hi > lam_hi:
                lam_hi = row_hi

        # Rigorous lower bound on t_j * h_b * cos(pi/24) - gamma * log(b)
        th_eff_lo = (t_num * h_frac.numerator * cos_pi_24_lo) // (t_den * h_frac.denominator)
        rhs_arg_lo = th_eff_lo - g_lnb_hi
        require(rhs_arg_lo > 0, f"b={base} j={j}: t*h*cos(pi/24) <= gamma*log(b)")
        rhs_exp_lo = exp_pos_bounds_hi(rhs_arg_lo, rhs_arg_lo)[0]
        require(
            lam_hi < rhs_exp_lo,
            f"b={base} j={j}: 2D Collatz-Wielandt FAILED (lam_hi={lam_hi} >= rhs={rhs_exp_lo})",
        )
        # Track tightest relative ratio lam_hi / rhs_exp_lo
        ratio_s = cdiv(lam_hi * S, rhs_exp_lo)
        if ratio_s > worst_ratio_num:
            worst_ratio_num = ratio_s
            worst_j = j
            worst_lam = lam_hi
            worst_rhs = rhs_exp_lo

    return worst_j, worst_lam, worst_rhs


# =============================================================================
# 4. Step 3: Exact Rational Positive-Sign Gram Table A_{pos, b}^{(2d)}(q)
# =============================================================================

def compute_exact_A_pos_table(base, Q_fin, max_d):
    """
    Compute EXACT rational A_{pos, b}^{(2d)}(q) for all odd squarefree 3 <= q <= Q_fin
    with gcd(q, 2*b) = 1 and all 1 <= d <= max_d:
      A_{pos, b}^{(2d)}(q) = (1 / phi(q)^2) * sum_{(r,q)=1} |z_q^+(r)|^{2d}
                           = (1 / (phi(q)^2 * e^{2d})) * sum_{a | q} mu(q/a) * a * sum_{x mod a} (N_d^+(a; x))^2,
    where n_d^+(u) counts ordered d-tuples (t_1,...,t_d) in {1,...,e}^d with sum b^{t_i} == u (mod q)
    and N_d^+(a; x) = sum_{u == x mod a} n_d^+(u).
    """
    rows = []
    sums_2d = {d: Fraction(0, 1) for d in range(1, max_d + 1)}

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

        # Build cyclic subgroup <base> mod q
        pows = []
        v = base % q
        while True:
            pows.append(v)
            if v == 1:
                break
            v = (v * base) % q
        e = len(pows)
        require(pow(base, e, q) == 1, f"Subgroup order failed at q={q}")

        # Build all divisors a | q with mu(q/a)
        divs_mu = [(1, 1 if len(pfs) % 2 == 0 else -1)]
        for pr in pfs:
            divs_mu = divs_mu + [(a * pr, -mu) for a, mu in divs_mu]

        # Exact integer cyclic convolutions n_1^+, n_2^+, ..., n_{max_d}^+
        n_cur = [0] * q
        for pw in pows:
            n_cur[pw] += 1
        A_row = {}
        e_pow = e * e
        for d in range(1, max_d + 1):
            if d > 1:
                nxt = [0] * q
                for u in range(q):
                    cu = n_cur[u]
                    if cu:
                        for pw in pows:
                            nxt[(u + pw) % q] += cu
                n_cur = nxt
                e_pow *= (e * e)
            # Exact Parseval divisor-bucket formula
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
                require(val <= A_row[1], f"Monotonicity A^(2d) <= A^(2) failed at b={base}, q={q}, d={d}")
            A_row[d] = val
            sums_2d[d] += val
        rows.append((q, A_row))

    # Hand-computed exact cross-checks for b in {6, 7, 10}
    q_map = dict(rows)
    if base == 6:
        # q = 5: 6 == 1 mod 5 => e = 1, |z_5^+(r)| = 1 => A^(2d)(5) = 4 / 16 = 1/4 for all d >= 1
        # q = 11: 6 is primitive root mod 11 (e = 10), z_{11}^+(r) = -1/10 => A^(2d)(11) = 1 / 10^{2d+1}
        for d in range(1, max_d + 1):
            require(q_map[5][d] == Fraction(1, 4), f"b=6, q=5, d={d} hand check failed")
            require(q_map[11][d] == Fraction(1, 10 ** (2 * d + 1)), f"b=6, q=11, d={d} hand check failed")
    elif base == 7:
        # q = 3: 7 == 1 mod 3 => e = 1, |z_3^+(r)| = 1 => A^(2d)(3) = 2 / 4 = 1/2 for all d >= 1
        # q = 5: 7 == 2 mod 5, primitive root (e = 4), z_5^+(r) = -1/4 => A^(2d)(5) = 1 / 4^{2d+1}
        for d in range(1, max_d + 1):
            require(q_map[3][d] == Fraction(1, 2), f"b=7, q=3, d={d} hand check failed")
            require(q_map[5][d] == Fraction(1, 4 ** (2 * d + 1)), f"b=7, q=5, d={d} hand check failed")
    elif base == 10:
        # q = 3: 10 == 1 mod 3 => e = 1, |z_3^+(r)| = 1 => A^(2d)(3) = 1/2 for all d >= 1
        # q = 7: 10 == 3 mod 7, primitive root (e = 6), z_7^+(r) = -1/6 => A^(2d)(7) = 1 / 6^{2d+1}
        for d in range(1, max_d + 1):
            require(q_map[3][d] == Fraction(1, 2), f"b=10, q=3, d={d} hand check failed")
            require(q_map[7][d] == Fraction(1, 6 ** (2 * d + 1)), f"b=10, q=7, d={d} hand check failed")

    return len(rows), sums_2d


# =============================================================================
# 5. Main Certification Driver (All 14 Configurations / 38 Regimes Across b = 6, 7, 10)
# =============================================================================

def main():
    t_start = time.perf_counter_ns()
    print("=" * 80)
    print("100% PURE EXACT-Q CERTIFIER: ALL-POSITIVE LINNIK-GOLDBACH (BASES 6, 7, 10)")
    print("=" * 80)

    t0 = time.perf_counter_ns()
    pi_lo, pi_hi = pi_bounds_hi()
    P1 = 2000000
    spf = build_odd_spf(P1)
    scale_x, xs, ys = build_log1p_table_S(10000)
    c2_hi_S_HI = compute_C2_upper_exact_Q(20000)
    t1 = time.perf_counter_ns()
    print(f"[Init] pi, odd SPF up to P1={P1}, log1p table, C2 <= {fmt_dec_up(c2_hi_S_HI, S_HI, 10)} ({(t1 - t0) // 1000000} ms)")

    C1_ours = Fraction(11754061837036680, 1781072417989817) + Fraction(1, 10000)
    C1_jt = Fraction(67814, 10000) + Fraction(1, 10000)

    def fr10(ints):
        return [Fraction(x, 10) for x in ints]

    # Each job: (name, cap_frac, d1, d2, tau_or_None, active_idxs, locked_lbs)
    # cap_frac = Fraction(4, 1) for uniform fixed-K reflection,
    #            Fraction(5, 1) for b=6 mod-5 support-exclusion reflection (4*5/4 = 5),
    #            Fraction(6, 1) for b in {7, 10} mod-3 support-exclusion reflection (4*3/2 = 6).
    base_configs = [
        (
            6, 4, 20, 120, Fraction(141934736, 100000000),
            Fraction(890, 1000), fr10([39, 43, 53, 51, 41, 39, 43, 55, 49, 41, 39, 45, 57]),
            Fraction(838, 1000), fr10([31, 33, 35, 35, 31, 31, 33, 35, 33, 31, 31, 33, 35]),
            [
                ("UNCOND MOD-5 BOOST EVEN K=22 (11+11)", Fraction(5, 1), 11, 11, None, [0, 2],
                 [Fraction(71, 1000), Fraction(34, 1000)]),
                ("UNCOND FIXED-K     EVEN K=40 (20+20)", Fraction(4, 1), 20, 20, None, [0, 1, 2],
                 [Fraction(12, 1000), Fraction(2, 1000), Fraction(7, 1000)]),
            ],
            [
                ("GRH    MOD-5 BOOST EVEN K=16 (8+8)  ", Fraction(5, 1), 8, 8, None, [0, 1, 2, 3],
                 [Fraction(200, 1000), Fraction(125, 1000), Fraction(168, 1000), Fraction(92, 1000)]),
                ("GRH    FIXED-K     EVEN K=28 (14+14)", Fraction(4, 1), 14, 14, None, [0, 1, 2, 3],
                 [Fraction(24, 1000), Fraction(15, 1000), Fraction(20, 1000), Fraction(11, 1000)]),
            ],
        ),
        (
            7, 3, 18, 140, Fraction(162661632, 100000000),
            Fraction(908, 1000), fr10([47, 51, 59, 51, 47, 51, 59, 51, 47, 51, 59, 51, 47]),
            Fraction(861, 1000), fr10([37, 37, 37, 37, 37, 37, 37, 37, 37, 37, 37, 37, 37]),
            [
                ("UNCOND MOD-3 BOOST EVEN K=18 (9+9)  ", Fraction(6, 1), 9, 9, None, [0, 1, 2, 3],
                 [Fraction(298, 1000), Fraction(115, 1000), Fraction(224, 1000), Fraction(41, 1000)]),
                ("UNCOND MOD-3 BOOST ODD  K=17 (8+9)  ", Fraction(6, 1), 8, 9, Fraction(11, 10), [0, 2],
                 [Fraction(82, 1000), Fraction(1, 1000)]),
                ("UNCOND FIXED-K     EVEN K=36 (18+18)", Fraction(4, 1), 18, 18, None, [0, 2],
                 [Fraction(26, 1000), Fraction(13, 1000)]),
            ],
            [
                ("GRH    MOD-3 BOOST EVEN K=12 (6+6)  ", Fraction(6, 1), 6, 6, None, [0, 1, 2],
                 [Fraction(219, 1000), Fraction(1, 1000), Fraction(142, 1000)]),
                ("GRH    MOD-3 BOOST ODD  K=13 (6+7)  ", Fraction(6, 1), 6, 7, Fraction(11, 10), [0, 1, 2, 3],
                 [Fraction(516, 1000), Fraction(328, 1000), Fraction(450, 1000), Fraction(262, 1000)]),
                ("GRH    FIXED-K     EVEN K=24 (12+12)", Fraction(4, 1), 12, 12, None, [0, 2],
                 [Fraction(34, 1000), Fraction(21, 1000)]),
            ],
        ),
        (
            10, 3, 38, 133, Fraction(168313983, 100000000),
            Fraction(940, 1000), fr10([73, 77, 75, 73, 77, 73, 75, 77, 73, 77, 75, 73, 77]),
            Fraction(901, 1000), fr10([49, 49, 49, 49, 49, 49, 49, 49, 49, 49, 49, 49, 49]),
            [
                ("UNCOND MOD-3 BOOST EVEN K=30 (15+15)", Fraction(6, 1), 15, 15, None, [0, 2],
                 [Fraction(167, 1000), Fraction(99, 1000)]),
                ("UNCOND FIXED-K     EVEN K=76 (38+38)", Fraction(4, 1), 38, 38, None, [0, 1, 2],
                 [Fraction(13, 1000), Fraction(3, 1000), Fraction(9, 1000)]),
            ],
            [
                ("GRH    MOD-3 BOOST EVEN K=18 (9+9)  ", Fraction(6, 1), 9, 9, None, [0],
                 [Fraction(44, 1000)]),
                ("GRH    FIXED-K     EVEN K=46 (23+23)", Fraction(4, 1), 23, 23, None, [0, 2],
                 [Fraction(7, 1000), Fraction(3, 1000)]),
            ],
        ),
    ]

    regimes_unc = [
        ("Ours C_1+1e-4, dM=11/25", C1_ours, Fraction(11, 25)),
        ("Ours C_1+1e-4, dM=0    ", C1_ours, Fraction(0, 1)),
        ("JT 6.7814+1e-4, dM=11/25", C1_jt, Fraction(11, 25)),
        ("JT 6.7814+1e-4, dM=0    ", C1_jt, Fraction(0, 1)),
    ]
    regimes_grh = [
        ("Ours C_1+1e-4, dM=1/2  ", C1_ours, Fraction(1, 2)),
        ("Ours C_1+1e-4, dM=0    ", C1_ours, Fraction(0, 1)),
        ("JT 6.7814+1e-4, dM=1/2 ", C1_jt, Fraction(1, 2)),
        ("JT 6.7814+1e-4, dM=0   ", C1_jt, Fraction(0, 1)),
    ]

    total_passed = 0
    for (
        b, m_word, max_d, exp_q, B_pos_cap,
        hu, tu_list, hg, tg_list,
        unc_jobs, grh_jobs
    ) in base_configs:
        print("=" * 80)
        print(f"BASE b = {b} (m={m_word}, N_st={b**m_word}, max_d={max_d})")
        print("=" * 80)

        # Step 1: Self-contained B_{pos, b}
        ts1 = time.perf_counter_ns()
        B_pos, pfac2, r0_le_S, tail_S, n_primes = certify_self_contained_B_pos_base_b(
            b, spf, scale_x, xs, ys, c2_hi_S_HI, P1=P1
        )
        require(B_pos <= B_pos_cap, f"b={b}: B_pos {B_pos} exceeds published cap {B_pos_cap}")
        ts2 = time.perf_counter_ns()
        print(
            f"[Step 1] Self-contained B_{{pos,{b}}} <= {fmt_frac_up(B_pos, 8)} "
            f"(R_0(q<=P1)<= {fmt_dec_up(r0_le_S, S, 6)}, tail<= {fmt_dec_up(tail_S, S, 6)}, "
            f"pfac2={pfac2}, {n_primes} primes, {(ts2 - ts1) // 1000000} ms)"
        )

        # Step 2: 2D Complex De Bruijn (both gamma=601/1000 and gamma=501/1000)
        ts3 = time.perf_counter_ns()
        cos_grid = build_cos_2pi_grid_hi(24 * (b ** m_word), pi_lo, pi_hi)
        wj_u, wl_u, wr_u = certify_2d_complex_debruijn_base(
            b, m_word, Fraction(601, 1000), hu, tu_list, pi_lo, pi_hi, cos_grid
        )
        wj_g, wl_g, wr_g = certify_2d_complex_debruijn_base(
            b, m_word, Fraction(501, 1000), hg, tg_list, pi_lo, pi_hi, cos_grid
        )
        ts4 = time.perf_counter_ns()
        print(f"[Step 2] 2D Complex De Bruijn CERTIFIED (M=24 angles -> 13 checks each, {(ts4 - ts3) // 1000000} ms):")
        print(f"    UNCOND (gamma=601/1000, h={hu}): worst j={wj_u}/24, Lam<= {fmt_dec_up(wl_u, S_HI, 8)} < {fmt_dec_trunc(wr_u, S_HI, 8)}")
        print(f"    GRH    (gamma=501/1000, h={hg}): worst j={wj_g}/24, Lam<= {fmt_dec_up(wl_g, S_HI, 8)} < {fmt_dec_trunc(wr_g, S_HI, 8)}")

        # Step 3: Exact Positive-Sign Gram Table (Q_fin = 400)
        ts5 = time.perf_counter_ns()
        n_q, sums_2d = compute_exact_A_pos_table(b, 400, max_d)
        require(n_q == exp_q, f"b={b}: expected {exp_q} odd sqf q <= 400, got {n_q}")
        A_tail = (B_pos - Fraction(1, 1)) - sums_2d[1]
        require(A_tail >= 0, f"b={b}: A_tail negative")
        ts6 = time.perf_counter_ns()
        print(
            f"[Step 3] Exact Positive Gram Table CERTIFIED (Q_fin=400, {n_q} odd sqf q, "
            f"1+sum A^(2) >= {fmt_frac_trunc(Fraction(1, 1) + sums_2d[1], 8)}, A_tail <= {fmt_frac_up(A_tail, 6)}, "
            f"{(ts6 - ts5) // 1000000} ms)"
        )

        _, lnb_hi_hi = log_rat_bounds_hi(b, 1)
        logb_hi = Fraction(lnb_hi_hi, S_HI)

        def eval_I_pos(d, h_f, C1_f, dM_f):
            # Major arc: pfac2 * (1 + sum_{q<=400} A_{pos, b}^{(2d)}(q) + A_tail)
            # Minor arc: h^{2d - 2} * (((C1 - 2)/2) * pfac2 * B_pos + (1 - dM) * logb_hi)
            # Note: h=0 diagonal on minor arcs has r_2^{(b),diff}(0) = L_b
            h_pow = h_f ** (2 * d - 2)
            maj = pfac2 * (Fraction(1, 1) + sums_2d[d] + A_tail)
            min_od = h_pow * Fraction(1, 2) * (C1_f - Fraction(2, 1)) * pfac2 * B_pos
            diag = h_pow * (Fraction(1, 1) - dM_f) * logb_hi
            return maj + min_od + diag

        for mode_label, h_f, jobs, regs in [
            ("UNCOND", hu, unc_jobs, regimes_unc),
            ("GRH", hg, grh_jobs, regimes_grh),
        ]:
            for j_name, cap_f, d1, d2, tau_f, active_idxs, locked_lbs in jobs:
                print(f"  --- {j_name} (cap={cap_f}) ---")
                require(len(active_idxs) == len(locked_lbs), "locked_lbs length mismatch")
                for pos_i, idx_r in enumerate(active_idxs):
                    r_lab, C1_f, dM_f = regs[idx_r]
                    lb_req = locked_lbs[pos_i]
                    if d1 == d2:
                        Id = eval_I_pos(d1, h_f, C1_f, dM_f)
                        M_val = cap_f - Id
                        require(M_val > lb_req, f"b={b} {j_name} {r_lab} below locked {lb_req}: got {M_val}")
                        print(f"    PASS | {r_lab} | I{d1}<= {fmt_frac_up(Id, 6)} < {cap_f} | M>= {fmt_frac_trunc(M_val, 6)}")
                    else:
                        I1 = eval_I_pos(d1, h_f, C1_f, dM_f)
                        I2 = eval_I_pos(d2, h_f, C1_f, dM_f)
                        # Boosted asymmetric reflection: (cap/2 * (1+tau)^2 - I1 - tau^2 * I2) / (2*tau)
                        num = Fraction(1, 2) * cap_f * ((Fraction(1, 1) + tau_f) ** 2) - I1 - (tau_f * tau_f) * I2
                        M_val = Fraction(num.numerator * tau_f.denominator, num.denominator * 2 * tau_f.numerator)
                        require(M_val > lb_req, f"b={b} {j_name} {r_lab} below locked {lb_req}: got {M_val}")
                        print(
                            f"    PASS | {r_lab} | I{d1}<= {fmt_frac_up(I1, 6)}, I{d2}<= {fmt_frac_up(I2, 6)} "
                            f"| M>= {fmt_frac_trunc(M_val, 6)}"
                        )
                    total_passed += 1

    require(total_passed == 38, f"Expected 38 regimes passed, got {total_passed}")
    t_end = time.perf_counter_ns()
    print("=" * 80)
    print(f"ALL {total_passed} ALL-POSITIVE REGIMES ACROSS BASES 6, 7, 10 PASSED! WALL TIME: {(t_end - t_start) // 1000000} ms")
    print("ZERO FLOAT, ZERO ASSERT, ZERO TRUE-DIVISION, ZERO EXTERNAL R_0(b) (AST VERIFIED EXTERNALLY).")


if __name__ == "__main__":
    main()
