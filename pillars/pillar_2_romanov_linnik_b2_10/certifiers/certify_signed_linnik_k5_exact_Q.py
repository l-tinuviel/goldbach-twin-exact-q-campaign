"""
100% Pure Exact-Q Certifier for:
  Theorem 1 of `signed_linnik_k5_proof.md`:
  Unconditional Signed Linnik-Goldbach with K = 5 Powers of Two:
    Every sufficiently large even integer N can be written as
      N = p_1 + p_2 + eps_1 2^{nu_1} + ... + eps_5 2^{nu_5}
    with eps_j in {-1, +1} and 2^{nu_j} <= N / (log N)^4 = o(N) (and >> N L^5 weighted
    representations), using ONLY:
      - Classical 1937 Vinogradov sigma = 4/5 and published Pintz-Ruzsa 2020 major arcs;
      - Completely self-contained exact-Q upper bound on C_2 R_sym (ZERO external R_0 bounds!);
      - Two 1D real De Bruijn Collatz-Wielandt transfer-matrix certificates at m = 12
        (V_SCALE = 10^35, gamma = 601/1000 > 3/5);
      - Exact rational interval-subdivision polynomial maximum H on [-44/100, 791/1000];
      - Exact rational Ramanujan-convolution Gram sum over odd squarefree 3 <= q <= 300;
      - Certified for BOTH our Codex-accepted C_1 = 11763793649149984 / 1781072417989817 (< 6.604894)
        AND Johnston-Trudgian's uniform prime-difference C_1 = 6.7814 (arXiv:2605.17825v2, Prop. 2),
        AND for BOTH delta_M = 11/25 (Pintz-Ruzsa 2020) AND delta_M = 0.

ZERO floating-point arithmetic anywhere in the entire script; ZERO assert; ZERO true-division
'/' operator; ZERO third-party libraries; 100% anti-`python -O` (`python -B -W error -O` clean).
"""

import bisect
import math
import time
from fractions import Fraction

# Fixed-point scales:
# S    = 10^12 for R_sym tail certification
# S_HI = 10^25 for high-precision pi, cos, exp, log, C_2, and De Bruijn spectral verification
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
    """Format non-negative Fraction truncated toward 0."""
    require(fr >= 0, "fmt_frac_trunc expects non-negative")
    return fmt_dec_trunc(fr.numerator, fr.denominator, digits)


def fmt_frac_up(fr, digits=6):
    """Format non-negative Fraction rounded outward UP."""
    require(fr >= 0, "fmt_frac_up expects non-negative")
    return fmt_dec_up(fr.numerator, fr.denominator, digits)


# =============================================================================
# 1. Exact-Q Transcendental Enclosures at Scale S_HI = 10^25 (pi, cos, exp, log, C_2)
# =============================================================================

def atan_inv_bounds_hi(m, K_pairs=24):
    """
    Exact outward interval [lo, hi] at scale S_HI for arctan(1/m), integer m >= 5.
    Alternating series sum_{k=0}^infty (-1)^k / ((2k+1) m^{2k+1}) with strictly decreasing terms:
      - Even count (k = 0..2*K_pairs-1, last term negative) gives a rigorous LOWER bound.
      - Odd count  (k = 0..2*K_pairs,   last term positive) gives a rigorous UPPER bound.
    """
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
    """Exact outward interval [pi_lo, pi_hi] at scale S_HI via Machin's identity."""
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
    """
    Exact LOWER bound at scale S_HI on cos(x) for 0 <= x = x_hi_arg / S_HI <= 1.65 < 2.
    For x < 2, terms x^{2j}/(2j)! are strictly decreasing for j >= 1, so stopping at
    odd j = 2*J_pairs - 1 (last term negative, J_pairs >= 11) gives a rigorous LOWER bound.
    """
    require(J_pairs >= 11, "cos_series_lo_hi requires J_pairs >= 11")
    require(0 <= x_hi_arg <= (165 * S_HI) // 100, "cos_series_lo_hi domain violation")
    # Compute term_j = x^{2j} / (2j)! at scale S_HI using outward bounds
    # x^2 in [x2_lo, x2_hi] at scale S_HI
    x2_lo = (x_hi_arg * x_hi_arg) // S_HI
    x2_hi = cdiv(x_hi_arg * x_hi_arg, S_HI)
    lo = S_HI  # j = 0 term is +1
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
    """
    Exact UPPER bound at scale S_HI on cos(x) for 0 <= x = x_lo_arg / S_HI <= 1.65 < 2.
    Stopping at even j = 2*J_pairs (last term positive, J_pairs >= 11) gives a rigorous UPPER bound.
    """
    require(J_pairs >= 11, "cos_series_hi_hi requires J_pairs >= 11")
    require(0 <= x_lo_arg <= (165 * S_HI) // 100, "cos_series_hi_hi domain violation")
    x2_lo = (x_lo_arg * x_lo_arg) // S_HI
    x2_hi = cdiv(x_lo_arg * x_lo_arg, S_HI)
    hi = S_HI  # j = 0 term is +1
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
    """
    Exact outward interval [c_lo, c_hi] at scale S_HI for cos(theta),
    given 0 <= theta_lo <= theta_hi <= half_pi_lo < pi/2 (where cos is strictly positive
    and decreasing, so clamping c_lo >= 0 is strictly valid on the entire domain).
    """
    require(0 <= theta_lo <= theta_hi <= half_pi_lo, "cos_interval_bounds_hi domain")
    c_lo = max(0, cos_series_lo_hi(theta_hi))
    c_hi = min(S_HI, cos_series_hi_hi(theta_lo))
    require(0 <= c_lo <= c_hi <= S_HI, "cos_interval_bounds_hi order failure")
    return c_lo, c_hi


def exp_pos_bounds_hi(y_lo, y_hi, K=64):
    """
    Exact outward interval [e_lo, e_hi] at scale S_HI for exp(y), given
    0 <= y_lo <= y_hi <= 6 * S_HI and K >= 64.
    Remainder bound: for y <= 6 and K >= 64, y / (K + 1) < 1/10, so
      sum_{k=K}^infty y^k / k! <= (10/9) * y^K / K! <= 2 * y^K / K!.
    """
    require(K >= 64, "exp_pos_bounds_hi requires K >= 64")
    require(0 <= y_lo <= y_hi <= 6 * S_HI, "exp_pos_bounds_hi domain violation")
    e_lo = S_HI
    e_hi = S_HI
    t_lo = S_HI
    t_hi = S_HI
    for k in range(1, K + 1):
        t_lo = (t_lo * y_lo) // (S_HI * k)
        t_hi = cdiv(t_hi * y_hi, S_HI * k)
        e_lo += t_lo
        e_hi += t_hi
    # Add geometric remainder upper bound <= 2 * t_hi (since y / (K+1) < 1/2)
    e_hi += 2 * t_hi
    require(S_HI <= e_lo <= e_hi, "exp_pos_bounds_hi order failure")
    return e_lo, e_hi


def exp_signed_hi(y_hi):
    """Exact upper bound at scale S_HI on exp(y) for |y| <= 6."""
    require(-6 * S_HI <= y_hi <= 6 * S_HI, "exp_signed_hi domain violation")
    if y_hi >= 0:
        return exp_pos_bounds_hi(y_hi, y_hi)[1]
    e_pos_lo = exp_pos_bounds_hi(-y_hi, -y_hi)[0]
    return cdiv(S_HI * S_HI, e_pos_lo)


def log_small_bounds_hi(p, q):
    """
    Exact outward interval [lo, hi] at scale S_HI for log(p/q), 1 <= p/q <= 2.
    Uses positive-term atanh series: log(u) = 2 * sum_{k=0}^{K-1} t^{2k+1}/(2k+1) + R_K,
    t = (p-q)/(p+q) in [0, 1/3], 0 <= R_K <= 2 * t^{2K+1} / ((2K+1)*(1 - t^2)).
    """
    require(p >= q > 0 and p <= 2 * q, "log_small_bounds_hi domain violation")
    if p == q:
        return 0, 0
    num = p - q
    den = p + q
    # K = 36: (1/3)^73 < 10^-34 << 10^-25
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
    """Exact outward interval [lo, hi] at scale S_HI for log(p/q), p >= q > 0."""
    require(p >= q > 0, "log_rat_bounds_hi domain violation")
    k = 0
    qq = q
    while p > 2 * qq:
        qq *= 2
        k += 1
    r_lo, r_hi = log_small_bounds_hi(p, qq)
    return k * LN2_LO_HI + r_lo, k * LN2_HI_HI + r_hi


def log_rat_bounds_S(p, q):
    """Exact outward interval [lo, hi] at scale S = 10^12 for log(p/q), p >= q > 0."""
    ratio = S_HI // S
    lo_hi, hi_hi = log_rat_bounds_hi(p, q)
    return lo_hi // ratio, cdiv(hi_hi, ratio)


def exp_small_hi_S(x_s):
    """Exact upper bound at scale S = 10^12 on exp(x_s / S) for 0 <= x_s <= 20 * S."""
    require(0 <= x_s <= 20 * S, "exp_small_hi_S domain violation")
    if x_s == 0:
        return S
    ratio = S_HI // S
    # Split into integer and fractional part if > 5, or direct Taylor with K = 80
    # For x <= 20 and K = 80, x/(K+1) < 1/4, so remainder <= (4/3) * term_K <= 2 * term_K
    x_hi = x_s * ratio
    res = S_HI
    term = S_HI
    for k in range(1, 81):
        term = cdiv(term * x_hi, S_HI * k)
        res += term
    res += 2 * term
    return cdiv(res, ratio)


def pow_eighth_hi_S(n_num, n_den, num8):
    """Exact outward upper bound at scale S on (n_num/n_den)^(num8/8), num8 in {2,3,4,5,6}."""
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
    """Exact outward lower bound at scale S on (n_num/n_den)^(num8/8), num8 in {2,3,4,5,6}."""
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


def compute_C2_upper_exact_Q(P_max=10000):
    """
    Exact-Q upper bound on the twin-prime constant C_2 = prod_{p > 2} (1 - 1/(p-1)^2).
    Truncating at P_max = 10,000 gives a rigorous upper bound because every omitted factor is < 1.
    Returns exact integer at scale S_HI representing c2_hi_s / S_HI >= C_2.
    """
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


# =============================================================================
# 2. Step 1: Completely Self-Contained Exact-Q Upper Bound on R_sym and C_2 R_sym
#    (ZERO external R_0 citations!)
# =============================================================================

def build_verified_prime_orders(P1):
    """
    Sieve odd integers up to P1 and compute EXACT, FULLY VERIFIED ord_p(2) for every
    odd prime p <= P1 (checking 2^d == 1 mod p AND 2^(d/f) != 1 mod p for all prime f | d).
    """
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

    ord_p_all = {}
    for i in range(1, M_half + 1):
        if spf[i] == 0:
            p = 2 * i + 1
            d = p - 1
            tmp = d
            pfs = []
            if tmp % 2 == 0:
                pfs.append(2)
                while tmp % 2 == 0:
                    tmp //= 2
                while d % 2 == 0 and pow(2, d // 2, p) == 1:
                    d //= 2
            while tmp > 1:
                f = spf[(tmp - 1) // 2]
                if f == 0:
                    f = tmp
                pfs.append(f)
                while tmp % f == 0:
                    tmp //= f
                while d % f == 0 and pow(2, d // f, p) == 1:
                    d //= f
            require(pow(2, d, p) == 1, f"ord_p(2) failed at p={p}")
            for f in pfs:
                if d % f == 0:
                    require(pow(2, d // f, p) != 1, f"ord_p(2) not minimal at p={p}, f={f}")
            ord_p_all[p] = d
    return spf, ord_p_all


def build_log1p_table_S(n_pts=8000):
    """Monotone exact upper table for log(1 + x) on x in [0, 32] at scale S."""
    scale_x = 10**6
    max_x_int = 32 * scale_x
    xs = [0] * (n_pts + 1)
    ys = [0] * (n_pts + 1)
    for j in range(1, n_pts + 1):
        # Quadratic spacing x_j = 32 * (j / n_pts)^2
        xj = (max_x_int * j * j) // (n_pts * n_pts)
        xs[j] = xj
        ys[j] = log_rat_bounds_S(scale_x + xj, scale_x)[1]
    return scale_x, xs, ys


def lookup_log1p_hi_S(num, den, scale_x, xs, ys):
    """Exact upper bound at scale S on log(1 + num/den) for num >= 0, den > 0."""
    if num <= 0:
        return 0
    x_hi = cdiv(num * scale_x, den)
    if x_hi <= xs[-1]:
        idx = bisect.bisect_left(xs, x_hi)
        return ys[idx]
    return log_rat_bounds_S(den + num, den)[1]


def build_mertens_table_S(P1, log_P1_lo_S):
    """Bucketed exact upper table for (101/100) * log(2*P1 + m^2) / log(P1) on 1 <= m <= P1."""
    step = 1000
    n_b = cdiv(P1, step)
    tbl = [0] * (n_b + 1)
    for b in range(1, n_b + 1):
        m_hi = min(P1, b * step)
        log_y_hi = log_rat_bounds_S(2 * P1 + m_hi * m_hi, 1)[1]
        tbl[b] = cdiv(101 * log_y_hi * S, 100 * log_P1_lo_S)
    return step, tbl


def certify_self_contained_C2_Rsym_upper(P1=2000000):
    """
    100% self-contained exact-Q upper bound on C_2 * R_sym (ZERO external R_0 citations!):
      Write every odd squarefree q >= 1 uniquely as q = q_0 * q_1 with q_0 | ell_0 := 3*5*7 = 105
      (8 divisors) and (q_1, 210) = 1.
      1. Verify ord_p(2) for all odd primes p <= P1.
      2. For q_1 <= P1, compute the EXACT finite sum over all 8 divisors q_0 | 105 (rounded outward
         UP at scale S) using our exact characterization: for odd squarefree q > 1, -1 in <2> mod q
         iff all p | q share the same v_2(ord_p(2)) >= 1 (cross-checked directly via
         pow(2, ord_q//2, q) == q - 1 for every odd squarefree q <= 5,000!).
      3. For q_1 > P1, since ord_{q_0 q_1}(2) = lcm(ord_{q_0}(2), ord_{q_1}(2)) >= ord_{q_1}(2),
         w_sym(q_0 q_1) = 1/2 identically for q_0 in {7, 15, 21, 35, 105} (where -1 not in <2> mod q_0),
         and w_sym(q_0 q_1) <= 1 for q_0 in {1, 3, 5}, the infinite signed tail is bounded by
           (sum_{q_0 | 105} w_max(q_0) / phi_2(q_0)) * T_{105}(P1) = (83 / 30) * T_{105}(P1),
         where T_{105}(P1) = sum_{q_1 > P1, (q_1, 210) = 1} mu^2(q_1) / (phi_2(q_1) ord_{q_1}(2))
         is bounded completely from first principles via the 4-piece elementary bound of
         Lemmas 4.2-4.5 & Proposition 4.6(1) at ell = 105.
      4. Multiply by exact-Q C_2 upper bound.
    """
    spf, ord_p_all = build_verified_prime_orders(P1)
    M_half = (P1 - 1) // 2
    excl = {3, 5, 7}

    # Precompute the 8 divisors q_0 | 105: (q_0, phi_2(q_0), ord_{q_0}(2), v2_tag)
    # v2_tag = -1 for q_0 = 1; v >= 1 if all p | q_0 share v_2(ord_p(2)) = v; 0 otherwise.
    q0_list = [(1, 1, 1, -1)]
    for p0 in (3, 5, 7):
        op0 = ord_p_all[p0]
        vp0 = (op0 & -op0).bit_length() - 1
        new_items = []
        for q0, ph0, o0, v0 in q0_list:
            nq = q0 * p0
            nph = ph0 * (p0 - 2)
            no = (o0 // math.gcd(o0, op0)) * op0
            if v0 == -1:
                nv = vp0
            else:
                nv = vp0 if (vp0 >= 1 and v0 == vp0) else 0
            new_items.append((nq, nph, no, nv))
        q0_list.extend(new_items)
    require(len(q0_list) == 8, "Expected 8 divisors of 105")
    # Verify sum_{q_0 | 105} 1/phi_2(q_0) == 16/5 and sum_{q_0 | 105} w_max(q_0)/phi_2(q_0) == 83/30
    # where w_max(q_0) = 1 if q_0 in {1, 3, 5} (-1 in <2> mod q_0), and 1/2 if q_0 in {7, 15, 21, 35, 105}
    # (since -1 in <2> mod (q_0 q_1) implies -1 in <2> mod q_0, impossible for those five q_0!).
    sum_inv_phi2 = Fraction(0, 1)
    sum_wmax_inv_phi2 = Fraction(0, 1)
    for _, ph0, _, v0 in q0_list:
        sum_inv_phi2 += Fraction(1, ph0)
        wmax = Fraction(1, 1) if (v0 == -1 or v0 >= 1) else Fraction(1, 2)
        sum_wmax_inv_phi2 += frac_div(wmax, Fraction(ph0, 1))
    require(sum_inv_phi2 == Fraction(16, 5), f"Unexpected sum_inv_phi2={sum_inv_phi2}")
    require(sum_wmax_inv_phi2 == Fraction(83, 30), f"Unexpected sum_wmax_inv_phi2={sum_wmax_inv_phi2}")

    # Direct cross-check of the v2 criterion on ALL odd squarefree q <= 5000 (including 3, 5, 7)
    ord_chk = [0] * 2501
    v2_chk = [0] * 2501
    ord_chk[0] = 1
    v2_chk[0] = -1
    for i in range(1, 2501):
        q = (i << 1) | 1
        p = spf[i]
        if p == 0:
            op = ord_p_all[q]
            ord_chk[i] = op
            v2_chk[i] = (op & -op).bit_length() - 1
        else:
            prev = q // p
            if prev % p == 0 or ord_chk[prev >> 1] == 0:
                continue
            op = ord_p_all[p]
            o_prev = ord_chk[prev >> 1]
            ord_chk[i] = (o_prev // math.gcd(o_prev, op)) * op
            vp = (op & -op).bit_length() - 1
            v_prev = v2_chk[prev >> 1]
            v2_chk[i] = vp if (vp >= 1 and v_prev == vp) else 0
        o = ord_chk[i]
        has_neg1_criterion = v2_chk[i] >= 1
        has_neg1_direct = (o % 2 == 0) and (pow(2, o // 2, q) == q - 1)
        require(has_neg1_criterion == has_neg1_direct, f"-1 in <2> mod q mismatch at q={q}")

    # Sieve (q_1, 210) = 1 up to P1 and accumulate exact finite sum over all q_0 | 105
    ord_arr = [0] * (M_half + 1)
    phi2_arr = [0] * (M_half + 1)
    v2_arr = [0] * (M_half + 1)
    ord_arr[0] = 1
    phi2_arr[0] = 1
    v2_arr[0] = -1

    for p, o in ord_p_all.items():
        if p in excl:
            continue
        idx = p >> 1
        ord_arr[idx] = o
        phi2_arr[idx] = p - 2
        v2_arr[idx] = (o & -o).bit_length() - 1

    sum_r0_S = 0
    sum_rsym_S = 0
    for i in range(0, M_half + 1):
        if i > 0:
            q1 = (i << 1) | 1
            p = spf[i]
            if p == 0:
                if q1 in excl:
                    continue
            else:
                if p in excl:
                    continue
                prev = q1 // p
                if prev % p == 0:
                    continue
                pj = prev >> 1
                o_prev = ord_arr[pj]
                if o_prev == 0:
                    continue
                op = ord_p_all[p]
                ord_arr[i] = (o_prev // math.gcd(o_prev, op)) * op
                phi2_arr[i] = phi2_arr[pj] * (p - 2)
                vp = (op & -op).bit_length() - 1
                v_prev = v2_arr[pj]
                v2_arr[i] = vp if (vp >= 1 and v_prev == vp) else 0
        o1 = ord_arr[i]
        ph1 = phi2_arr[i]
        v1 = v2_arr[i]
        for _, ph0, o0, v0 in q0_list:
            o_tot = (o1 // math.gcd(o1, o0)) * o0
            den = ph0 * ph1 * o_tot
            t_r0 = cdiv(S, den)
            sum_r0_S += t_r0
            # w_sym(q_0 q_1) = 1 iff q_0 q_1 == 1 or all prime factors share common v2 >= 1
            if v0 == -1 and v1 == -1:
                has_neg1 = True
            elif v0 == -1:
                has_neg1 = v1 >= 1
            elif v1 == -1:
                has_neg1 = v0 >= 1
            else:
                has_neg1 = (v0 >= 1) and (v0 == v1)
            if has_neg1:
                sum_rsym_S += t_r0
            else:
                sum_rsym_S += cdiv(S, 2 * den)

    # 4-piece completely self-contained upper bound on T_{105}(P1) (excluding primes 3, 5, 7)
    P_tiny = 100
    P_mid = 3000
    Q0 = P1
    ln2_lo_S, ln2_hi_S = log_rat_bounds_S(2, 1)
    log_P1_lo_S, log_P1_hi_S = log_rat_bounds_S(P1, 1)
    log2_Q0_lo_S = (log_P1_lo_S * S) // ln2_hi_S
    log2_Q0_lo_int = log2_Q0_lo_S // S
    require(log2_Q0_lo_int == 20, f"Expected floor(log2(2e6)) == 20, got {log2_Q0_lo_int}")

    # Build exact cumulative prime product M_{105}(m) for 1 <= m <= P1
    primes_by_ord = {}
    min_d_ord = None
    for p, o in ord_p_all.items():
        if p in excl:
            continue
        if min_d_ord is None or o < min_d_ord:
            min_d_ord = o
        if o in primes_by_ord:
            primes_by_ord[o].append(p)
        else:
            primes_by_ord[o] = [p]
    # Note: for p > P1 = 2e6, ord_p(2) >= 21 > min_d_ord (which is 5 at p = 31)
    require(min_d_ord == 5, f"Expected min_d_ord == 5 (at p=31), got {min_d_ord}")

    step_m, mert_tbl = build_mertens_table_S(P1, log_P1_lo_S)
    M_arr = [0] * (P1 + 1)
    prod_s = S
    for m in range(1, P1 + 1):
        ps_here = primes_by_ord.get(m)
        if ps_here:
            for p in ps_here:
                prod_s = cdiv(prod_s * (p - 1), p - 2)
        b_idx = (m + step_m - 1) // step_m
        mert_s = mert_tbl[b_idx]
        if m <= 3500:
            exp_arg_s = cdiv(m * (m + 1) * ln2_hi_S * S, 2 * (P1 - 2) * log_P1_lo_S)
            f_s = min(exp_small_hi_S(exp_arg_s), mert_s)
        else:
            f_s = mert_s
        M_arr[m] = cdiv(prod_s * f_s, S)

    B_all_S = prod_s
    C_M_S = cdiv(2121 * B_all_S * S, 1000 * log_P1_lo_S)
    tail_const_S = cdiv(C_M_S * (log_P1_hi_S + S), P1 * S)

    M_lim = 200000
    suf_lim = 0
    for m in range(P1, M_lim, -1):
        suf_lim += cdiv(M_arr[m], m * (m + 1))
    suf_lim += tail_const_S
    suf_M = [0] * (M_lim + 2)
    suf_M[M_lim + 1] = suf_lim
    for m in range(M_lim, 0, -1):
        suf_M[m] = suf_M[m + 1] + cdiv(M_arr[m], m * (m + 1))

    def tail_M_gt(L_val):
        if L_val <= M_lim:
            return suf_M[L_val + 1]
        if L_val <= P1:
            return cdiv(M_arr[P1], L_val) + tail_const_S
        log_L_hi = log_rat_bounds_S(L_val, 1)[1]
        return cdiv(C_M_S * (log_L_hi + S), L_val * S)

    tiny_primes = [p for p in ord_p_all if p <= P_tiny and p not in excl]
    mid_primes = sorted(p for p in ord_p_all if P_tiny < p <= P_mid)
    num8_list = (2, 3, 4, 5, 6)

    rankin_prod = {}
    for num8 in num8_list:
        pr = S
        for p in tiny_primes:
            pa = pow_eighth_hi_S(p, 1, num8)
            pr = cdiv(pr * (S + cdiv(pa, p - 2)), S)
        rankin_prod[num8] = pr

    # Piece 1: P^+(q_1) <= P_tiny
    p1_best = None
    for num8 in num8_list:
        q0_a_lo = pow_eighth_lo_S(Q0, 1, num8)
        cand = cdiv(rankin_prod[num8] * S * S, q0_a_lo * log2_Q0_lo_S)
        if p1_best is None or cand < p1_best:
            p1_best = cand

    # Piece 2a: p = P^+(q_1) in (P_tiny, P_mid], q_1 = p * d, P^+(d) <= P_tiny
    p2a_S = 0
    for p in mid_primes:
        op = ord_p_all[p]
        ord_lo_s = max(op * S, log2_Q0_lo_S)
        best_p = None
        for num8 in num8_list:
            q0p_a_lo = pow_eighth_lo_S(Q0, p, num8)
            cand = cdiv(rankin_prod[num8] * S * S, (p - 2) * ord_lo_s * q0p_a_lo)
            if best_p is None or cand < best_p:
                best_p = cand
        p2a_S += best_p

    # Piece 2b: p = P^+(q_1) in (P_tiny, P_mid], q_1 = p * p2 * d2, P_tiny < p2 < p
    p2b_S = 0
    n_mid = len(mid_primes)
    for i in range(1, n_mid):
        p = mid_primes[i]
        op = ord_p_all[p]
        pm2 = p - 2
        for j in range(i):
            p2 = mid_primes[j]
            op2 = ord_p_all[p2]
            L_val = (op // math.gcd(op, op2)) * op2
            if L_val <= P1:
                mL = M_arr[L_val]
            else:
                log_L_hi = log_rat_bounds_S(L_val, 1)[1]
                mL = cdiv(C_M_S * log_L_hi, S)
            inner = cdiv(mL, L_val) + tail_M_gt(L_val)
            p2b_S += cdiv(inner, pm2 * (p2 - 2))

    # Piece 3: p = P^+(q_1) in (P_mid, P1], d >= 2 (so M_D(m) <= M_{105}(m) - 1, 0 for m < min_d_ord)
    w3 = [0] * (P1 + 1)
    for p, o in ord_p_all.items():
        if p > P_mid:
            w3[o] += cdiv(S, p - 2)
    p3_S = 0
    F3_s = 0
    for m in range(1, P1 + 1):
        md_s = 0 if m < min_d_ord else max(0, M_arr[m] - S)
        if w3[m] > 0 and md_s > 0:
            p3_S += cdiv(md_s * w3[m], m * S)
        if F3_s > 0 and md_s > 0:
            p3_S += cdiv(md_s * F3_s, m * (m + 1) * S)
        F3_s += w3[m]
    p3_S += cdiv(F3_s * tail_const_S, S)

    # Piece 4: p = P^+(q_1) > P1 (Lemma 4.3 + Lemma 4.4 + Lemma 4.5(2) with r^a = 1)
    scale_x, xs_tbl, ys_tbl = build_log1p_table_S(8000)
    p4_S = 0
    F4_s = 0
    for m in range(1, P1 + 1):
        if m % 2 == 0:
            E_m = (m // 2) + 1
            s_m = m
        elif m % 3 == 0:
            E_m = (2 * (m // 3)) + 1
            s_m = 2 * m
        else:
            E_m = m
            s_m = 2 * m
        r_m = (E_m * ln2_hi_S) // log_P1_lo_S
        if r_m > 0:
            a0 = max(P1 - 1, s_m - 1)
            b_lin = cdiv(r_m * S, a0)
            if r_m == 1:
                g_s = b_lin
            else:
                lg_s = lookup_log1p_hi_S((r_m - 1) * s_m, a0, scale_x, xs_tbl, ys_tbl)
                b_log = cdiv(S, a0) + cdiv(lg_s, s_m)
                g_s = min(b_lin, b_log)
        else:
            g_s = 0
        if g_s > 0:
            p4_S += cdiv(M_arr[m] * g_s, m * S)
        if F4_s > 0:
            p4_S += cdiv(M_arr[m] * F4_s, m * (m + 1) * S)
        F4_s += g_s

    lp_hi = log_P1_hi_S
    lp2_hi = cdiv(lp_hi * lp_hi, S)
    t4_w = cdiv(
        8 * C_M_S * (cdiv(lp2_hi, P1 * P1) + cdiv(lp2_hi + 2 * lp_hi + 2 * S, P1)),
        7 * S,
    )
    f4_shift = F4_s + cdiv(8 * lp_hi, 7 * P1)
    t4_fa = cdiv(f4_shift * tail_const_S, S)
    t4_fb = cdiv(4 * C_M_S * (2 * lp2_hi + 6 * lp_hi + 6 * S), 7 * P1 * S)
    p4_S += t4_w + t4_fa + t4_fb

    T105_S = p1_best + p2a_S + p2b_S + p3_S + p4_S
    # Total R_sym tail <= (83/30) * T_{105}(P1), total R_0 tail <= (16/5) * T_{105}(P1)
    tail_rsym_S = cdiv(83 * T105_S, 30)
    tail_r0_S = cdiv(16 * T105_S, 5)
    rsym_ub_S = sum_rsym_S + tail_rsym_S
    c2_hi_S_HI = compute_C2_upper_exact_Q(10000)
    B_sym_frac = Fraction(c2_hi_S_HI * rsym_ub_S, S_HI * S)
    return (
        B_sym_frac,
        sum_rsym_S,
        tail_rsym_S,
        sum_r0_S,
        tail_r0_S,
        c2_hi_S_HI,
        len(ord_p_all),
        (p1_best, p2a_S, p2b_S, p3_S, p4_S),
    )


# =============================================================================
# 3. Step 2: Exact 1D Real De Bruijn Collatz-Wielandt Certificates (m = 12)
# =============================================================================

def certify_1d_debruijn_m12():
    """
    Certify BOTH 1D real De Bruijn half-planes at m = 12 (N_st = 4096 states, V_SCALE = 10^35)
    for gamma = 601/1000 > 3/5:
      1. +x_L(alpha) <= h_hi = 791/1000  (slope t_+ = 1)
      2. -x_L(alpha) <= h_lo = 44/100    (slope t_- = 63/20)
    using 100% pure exact-Q arithmetic (ZERO floats!).
    """
    m = 12
    N_st = 1 << m  # 4096
    Q_st = N_st >> 2  # 1024 (pi/2)
    H_st = N_st >> 1  # 2048 (pi)
    mask = N_st - 1

    pi_lo, pi_hi = pi_bounds_hi()

    # Exact outward intervals [cos_lo[k], cos_hi[k]] for cos(2*pi*k / 4096), 0 <= k <= 4096
    q_lo = [0] * (Q_st + 1)
    q_hi = [0] * (Q_st + 1)
    q_lo[0] = S_HI
    q_hi[0] = S_HI
    q_lo[Q_st] = 0
    q_hi[Q_st] = 0
    half_pi_lo = pi_lo // 2
    for k in range(1, Q_st):
        th_lo = (k * pi_lo) // H_st
        th_hi = cdiv(k * pi_hi, H_st)
        q_lo[k], q_hi[k] = cos_interval_bounds_hi(th_lo, th_hi, half_pi_lo)

    cos_lo = [0] * (N_st + 1)
    cos_hi = [0] * (N_st + 1)
    for k in range(N_st + 1):
        if k <= Q_st:
            cos_lo[k], cos_hi[k] = q_lo[k], q_hi[k]
        elif k <= H_st:
            j = H_st - k
            cos_lo[k], cos_hi[k] = -q_hi[j], -q_lo[j]
        elif k <= 3 * Q_st:
            j = k - H_st
            cos_lo[k], cos_hi[k] = -q_hi[j], -q_lo[j]
        else:
            j = N_st - k
            cos_lo[k], cos_hi[k] = q_lo[j], q_hi[j]

    # Exact monotone-interval maxima/minima on I(s) = [2*pi*s/N_st, 2*pi*(s+1)/N_st]
    # Because cos is decreasing on [0, pi] (0 <= s < 2048) and increasing on [pi, 2*pi] (2048 <= s < 4096),
    # max_{I(s)} cos = cos(2*pi*s/N_st) for s < 2048 and cos(2*pi*(s+1)/N_st) for s >= 2048;
    # min_{I(s)} cos = cos(2*pi*(s+1)/N_st) for s < 2048 and cos(2*pi*s/N_st) for s >= 2048.
    cmax_hi = [0] * N_st
    neg_cmin_hi = [0] * N_st
    for s in range(N_st):
        if s < H_st:
            cmax_hi[s] = cos_hi[s]
            neg_cmin_hi[s] = -cos_lo[s + 1]
        else:
            cmax_hi[s] = cos_hi[s + 1]
            neg_cmin_hi[s] = -cos_lo[s]

    gamma = Fraction(601, 1000)

    def certify_half_plane(signed_vals_hi, t_frac, h_frac, label):
        t_num, t_den = t_frac.numerator, t_frac.denominator
        # Exact upper transfer weights w_s = ceil(S_HI * (1/2) * exp_hi(t * val_hi))
        w_hi = [0] * N_st
        for s in range(N_st):
            arg_hi = cdiv(t_num * signed_vals_hi[s], t_den)
            e_hi = exp_signed_hi(arg_hi)
            w_hi[s] = cdiv(e_hi, 2)

        # Pure exact-integer power iteration (V_SCALE = 10^35, ZERO floats!)
        v = [V_SCALE] * N_st
        for _ in range(55):
            nv = [w_hi[s] * (v[(2 * s) & mask] + v[(2 * s + 1) & mask]) for s in range(N_st)]
            mx = max(nv)
            require(mx > 0, f"{label}: zero vector in power iteration")
            v = [max(1, (val * V_SCALE) // mx) for val in nv]

        # Rigorous Collatz-Wielandt certification over ALL 4096 states:
        # Lambda_hi = max_s ceil((w_hi[s] * (v[2s mod N] + v[2s+1 mod N])) / v[s])  at scale S_HI
        lam_hi = 0
        for s in range(N_st):
            require(v[s] > 0, f"{label}: non-positive eigenvector entry at s={s}")
            num_s = w_hi[s] * (v[(2 * s) & mask] + v[(2 * s + 1) & mask])
            row_hi = cdiv(num_s, v[s])
            if row_hi > lam_hi:
                lam_hi = row_hi

        # Verify Lambda_hi < exp_lo(t * h - gamma * log_hi(2))
        # (equivalently Lambda * exp(-t*h) < 2^{-gamma})
        th_lo = (t_frac.numerator * h_frac.numerator * S_HI) // (t_frac.denominator * h_frac.denominator)
        g_ln2_hi = cdiv(gamma.numerator * LN2_HI_HI, gamma.denominator)
        rhs_arg_lo = th_lo - g_ln2_hi
        require(rhs_arg_lo > 0, f"{label}: t*h <= gamma*log(2)")
        rhs_exp_lo = exp_pos_bounds_hi(rhs_arg_lo, rhs_arg_lo)[0]
        require(
            lam_hi < rhs_exp_lo,
            f"{label}: Collatz-Wielandt FAILED (lam_hi={lam_hi} >= rhs_exp_lo={rhs_exp_lo})",
        )
        return lam_hi, rhs_exp_lo

    h_hi = Fraction(791, 1000)
    t_pos = Fraction(1, 1)
    lam_pos, rhs_pos = certify_half_plane(cmax_hi, t_pos, h_hi, "Upper (+x_L <= 791/1000)")

    h_lo = Fraction(44, 100)
    t_neg = Fraction(63, 20)
    lam_neg, rhs_neg = certify_half_plane(neg_cmin_hi, t_neg, h_lo, "Lower (-x_L <= 44/100)")

    return h_lo, h_hi, (lam_pos, rhs_pos), (lam_neg, rhs_neg)


# =============================================================================
# 4. Step 3: Exact Rational Interval-Subdivision Maximum H, M_w, M_v
# =============================================================================

def certify_poly_max_exact_Q(a, b, c, tau, h_lo, h_hi, n_sub=2000):
    """
    Certify exact rational upper bound H >= max_{x in [-h_lo, h_hi]} ((x-c)^2 + tau^2 * Q(x)^2)
    where Q(x) = x^2 - a*x - b = (x - a/2)^2 - (b + a^2/4), via exact rational interval
    subdivision into n_sub sub-intervals (ZERO floats, ZERO root-finding!).
    Also certifies exact M_w = max_{|r| <= 1} (r-c)^2 and M_v = max_{|r| <= 1} Q(r)^2.
    """
    r0 = Fraction(a.numerator, 2 * a.denominator)
    q0 = b + r0 * r0
    tau2 = tau * tau

    def interval_max_P(u, v):
        # Exact max of (x - c)^2 on [u, v]
        m1 = max((u - c) * (u - c), (v - c) * (v - c))
        # Exact range [d_min, d_max] of (x - r0)^2 on [u, v]
        du = (u - r0) * (u - r0)
        dv = (v - r0) * (v - r0)
        d_max = max(du, dv)
        d_min = Fraction(0, 1) if (u <= r0 <= v) else min(du, dv)
        q_lo = d_min - q0
        q_hi = d_max - q0
        m2 = max(q_lo * q_lo, q_hi * q_hi)
        return m1 + tau2 * m2

    width = h_hi + h_lo
    H_ub = Fraction(0, 1)
    for j in range(n_sub):
        u = -h_lo + frac_div(width * j, Fraction(n_sub, 1))
        v = -h_lo + frac_div(width * (j + 1), Fraction(n_sub, 1))
        val = interval_max_P(u, v)
        if val > H_ub:
            H_ub = val

    # Exact M_w and M_v on [-1, 1]
    M_w = max((Fraction(-1, 1) - c) ** 2, (Fraction(1, 1) - c) ** 2)
    d_max_1 = max((Fraction(-1, 1) - r0) ** 2, (Fraction(1, 1) - r0) ** 2)
    d_min_1 = Fraction(0, 1) if (Fraction(-1, 1) <= r0 <= Fraction(1, 1)) else min(
        (Fraction(-1, 1) - r0) ** 2, (Fraction(1, 1) - r0) ** 2
    )
    M_v = max((d_min_1 - q0) ** 2, (d_max_1 - q0) ** 2)

    D_diag = c * c + tau2 * b * b
    require(D_diag <= H_ub, f"Require D <= H failed: D={D_diag} > H={H_ub}")
    return H_ub, M_w, M_v, D_diag


# =============================================================================
# 5. Step 4: Exact Rational Gram Sum over Odd Squarefree 3 <= q <= Q_FIN
# =============================================================================

def mobius_phi_upto(N):
    """Exact Mobius function mu(n) and Euler totient phi(n) for 1 <= n <= N."""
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


def compute_exact_A_sym_finite(Q_fin, w_vec, v_vec, tau):
    """
    Exact rational computation of A_sym^{(k)}(q) (k = 2, 3, 4, 5, 6) for all odd squarefree
    3 <= q <= Q_fin via exact cyclic integer convolutions on Z/qZ and exact Ramanujan sums
      c_q(r) = mu(q / gcd(q, r)) * phi(gcd(q, r)).
    Returns (sum_A2, sum_quad_w, sum_quad_v, count_q).
    """
    mu, phi = mobius_phi_upto(Q_fin)
    tau2 = tau * tau
    sum_A2 = Fraction(0, 1)
    sum_quad_w = Fraction(0, 1)
    sum_quad_v = Fraction(0, 1)
    count_q = 0

    for q in range(3, Q_fin + 1, 2):
        if mu[q] == 0:
            continue
        count_q += 1
        # Exact multiset H_q^sym = {+2^t mod q, -2^t mod q : 1 <= t <= ord_q(2)}
        cur = 2 % q
        e = 1
        h1 = [0] * q
        while True:
            h1[cur] += 1
            h1[(q - cur) % q] += 1
            if cur == 1:
                break
            cur = (2 * cur) % q
            e += 1
        sz = 2 * e
        # Nonzero support of h1 for fast exact cyclic convolution
        nz = [(r, cnt) for r, cnt in enumerate(h1) if cnt > 0]

        def conv(arr):
            out = [0] * q
            for idx, val in enumerate(arr):
                if val == 0:
                    continue
                for r, cnt in nz:
                    out[(idx + r) % q] += val * cnt
            return out

        n2 = conv(h1)
        n3 = conv(n2)
        n4 = conv(n3)
        n5 = conv(n4)
        n6 = conv(n5)

        # Exact Ramanujan sum c_q(r) for 0 <= r < q
        cq = [0] * q
        for r in range(q):
            g = math.gcd(q, r)
            cq[r] = mu[q // g] * phi[g]

        phi_q2 = phi[q] * phi[q]
        Ak = {}
        sz_pow = sz
        for k, nk in ((2, n2), (3, n3), (4, n4), (5, n5), (6, n6)):
            sz_pow *= sz
            num = 0
            for r in range(q):
                num += nk[r] * cq[r]
            Ak[k] = Fraction(num, phi_q2 * sz_pow)

        # Cross-check exact hand-computed values at q = 3 and q = 5:
        # At q = 3: H_3^sym = {2, 1, 1, 2} -> z_3^sym(a) = (2*cos(2pi/3) + 2*cos(4pi/3))/4 = -1/2
        #   so A_sym^{(k)}(3) = (1/4) * 2 * (-1/2)^k = (-1)^k / 2^{k+1}
        if q == 3:
            for k in (2, 3, 4, 5, 6):
                expected = Fraction((-1) ** k, 1 << (k + 1))
                require(Ak[k] == expected, f"q=3 check failed at k={k}: got {Ak[k]} vs {expected}")
        # At q = 5: H_5^sym = {1,2,3,4} twice -> sum_{x in H_5^sym} e(ax/5) = -2 -> z_5^sym(a) = -1/4
        #   so A_sym^{(k)}(5) = (1/16) * 4 * (-1/4)^k = (-1)^k / 4^{k+1}
        if q == 5:
            for k in (2, 3, 4, 5, 6):
                expected = Fraction((-1) ** k, 4 ** (k + 1))
                require(Ak[k] == expected, f"q=5 check failed at k={k}: got {Ak[k]} vs {expected}")

        require(Fraction(0, 1) <= Ak[2] <= Fraction(1, 1), f"Invalid A2 at q={q}: {Ak[2]}")

        # Quadratic forms w^T A(q) w and v^T A(q) v (guaranteed >= 0 because A(q) is PSD!)
        qw = Fraction(0, 1)
        qv = Fraction(0, 1)
        for i in range(3):
            for j in range(3):
                val = Ak[i + j + 2]
                qw += w_vec[i] * w_vec[j] * val
                qv += v_vec[i] * v_vec[j] * val
        require(qw >= 0 and qv >= 0, f"Negative quadratic form at q={q}")

        sum_A2 += Ak[2]
        sum_quad_w += qw
        sum_quad_v += tau2 * qv

    return sum_A2, sum_quad_w, sum_quad_v, count_q


# =============================================================================
# 6. Main Driver: End-to-End Pure Exact-Q Certification
# =============================================================================

def main():
    t0 = time.perf_counter_ns()
    print("=" * 78)
    print("100% PURE EXACT-Q CERTIFIER: UNCONDITIONAL SIGNED LINNIK-GOLDBACH (K = 5)")
    print("=" * 78)
    print(f"Scales: S = {S}, S_HI = 10^25, V_SCALE = 10^35")

    # Step 1: Self-contained C_2 * R_sym upper bound (ZERO external R_0 citations!)
    P1 = 2000000
    (
        B_sym_frac,
        rsym_le_S,
        tail_rsym_S,
        r0_le_S,
        tail_r0_S,
        c2_hi_S_HI,
        n_primes,
        pieces_S,
    ) = certify_self_contained_C2_Rsym_upper(P1=P1)
    t1 = time.perf_counter_ns()
    r0_ub_frac = Fraction(c2_hi_S_HI * (r0_le_S + tail_r0_S), S_HI * S)
    print(
        f"[Step 1] Self-contained C_2 R_sym CERTIFIED (P1={P1}, {n_primes} verified odd primes, "
        f"ZERO external R_0, {(t1 - t0) // 1000000} ms):"
    )
    print(f"  R_sym(q_1<=P1)   <= {fmt_dec_up(rsym_le_S, S, 8)}")
    print(
        f"  T_sym(q_1>P1)    <= {fmt_dec_up(tail_rsym_S, S, 8)} "
        f"((83/30)*T_105; pieces of T_105: {', '.join(fmt_dec_up(x, S, 6) for x in pieces_S)})"
    )
    print(f"  C_2 upper bound  <= {fmt_dec_up(c2_hi_S_HI, S_HI, 10)}")
    print(f"  CERTIFIED B_sym  >= C_2 R_sym: B_sym <= {fmt_frac_up(B_sym_frac, 8)}")
    print(f"  (Diagnostic bonus: self-contained C_2 R_0 <= {fmt_frac_up(r0_ub_frac, 8)})")

    # Step 2: 1D real De Bruijn Collatz-Wielandt certificates at m = 12, gamma = 601/1000
    h_lo, h_hi, (lam_pos, rhs_pos), (lam_neg, rhs_neg) = certify_1d_debruijn_m12()
    t2 = time.perf_counter_ns()
    print(
        f"[Step 2] 1D De Bruijn Collatz-Wielandt CERTIFIED (m=12, 4096 states, gamma=601/1000, "
        f"{(t2 - t1) // 1000000} ms):"
    )
    print(
        f"  Upper (+x_L <= {h_hi}): Lambda_hi <= {fmt_dec_up(lam_pos, S_HI, 10)} < "
        f"{fmt_dec_trunc(rhs_pos, S_HI, 10)} <= exp_lo(t*h - gamma*ln2)"
    )
    print(
        f"  Lower (-x_L <= {h_lo}): Lambda_hi <= {fmt_dec_up(lam_neg, S_HI, 10)} < "
        f"{fmt_dec_trunc(rhs_neg, S_HI, 10)} <= exp_lo(t*h - gamma*ln2)"
    )

    # Step 3: Exact rational interval-subdivision polynomial max H, M_w, M_v
    a = Fraction(1, 4)
    b = Fraction(1, 4)
    c = Fraction(1, 10)
    tau = Fraction(7, 2)
    H_ub, M_w, M_v, D_diag = certify_poly_max_exact_Q(a, b, c, tau, h_lo, h_hi, n_sub=2000)
    t3 = time.perf_counter_ns()
    print(
        f"[Step 3] Exact Rational Polynomial Max CERTIFIED (2000 sub-intervals, "
        f"{(t3 - t2) // 1000000} ms):"
    )
    print(f"  Params: a={a}, b={b}, c={c}, tau={tau}")
    print(f"  H_ub   <= {fmt_frac_up(H_ub, 8)} (exact rational {H_ub}), D = {D_diag} = {fmt_frac_up(D_diag, 8)}")
    print(f"  M_w    = {M_w} (= {fmt_frac_up(M_w, 6)}), M_v = {M_v} (= {fmt_frac_up(M_v, 6)})")

    # Step 4: Exact rational Gram matrix over odd squarefree 3 <= q <= 300
    Q_fin = 300
    w_vec = (-c, Fraction(1, 1), Fraction(0, 1))
    v_vec = (-b, -a, Fraction(1, 1))
    sum_A2, sum_quad_w, sum_quad_v, count_q = compute_exact_A_sym_finite(Q_fin, w_vec, v_vec, tau)
    A11_tail = (B_sym_frac - Fraction(1, 1)) - sum_A2
    require(A11_tail >= 0, f"A11_tail negative: {A11_tail}")
    Maj = sum_quad_w + sum_quad_v + A11_tail * (M_w + tau * tau * M_v)
    t4 = time.perf_counter_ns()
    print(
        f"[Step 4] Exact Rational Gram Matrix CERTIFIED (Q_fin={Q_fin}, {count_q} odd squarefree q, "
        f"{(t4 - t3) // 1000000} ms):"
    )
    print(f"  1 + sum_{{q in Q_fin}} A_sym^(2)(q) (3<=q<=300 odd sqfree) >= {fmt_frac_trunc(1 + sum_A2, 8)}")
    print(f"  A_11^tail (exact)              <= {fmt_frac_up(A11_tail, 8)}")
    print(f"  Maj (exact)                    <= {fmt_frac_up(Maj, 8)}")

    # Step 5: Exact verification of Master Inequality (4.8) across all 4 regimes
    ln2_hi_frac = Fraction(LN2_HI_HI, S_HI)
    RHS = 2 * tau * (Fraction(1, 1) - c) * (Fraction(1, 1) - a - b)
    eps_C1 = Fraction(1, 10000)  # Strict explicit +10^-4 absorption for o(1) in C_1!
    C1_ours = Fraction(11763793649149984, 1781072417989817) + eps_C1
    C1_licht = Fraction(67814, 10000) + eps_C1

    print("-" * 78)
    print(f"[Step 5] Master Inequality (4.8) Verification (RHS = {RHS} = {fmt_frac_trunc(RHS, 6)}):")
    regimes = [
        ("Ours C_1 + 1e-4, delta_M = 11/25 (Pintz-Ruzsa 2020)", C1_ours, Fraction(11, 25), Fraction(19718, 10000)),
        ("Ours C_1 + 1e-4, delta_M = 0     (no R_M(0) bound) ", C1_ours, Fraction(0, 1), Fraction(19092, 10000)),
        ("Johnston-Trudgian 6.7814 + 1e-4, delta_M = 11/25   ", C1_licht, Fraction(11, 25), Fraction(11347, 10000)),
        ("Johnston-Trudgian 6.7814 + 1e-4, delta_M = 0       ", C1_licht, Fraction(0, 1), Fraction(10721, 10000)),
    ]
    min_slack = Fraction(12, 10**6)
    for label, C1_val, delta_M, stated_coeff in regimes:
        # Since D <= H, replacing log(2) by ln2_hi_frac increases (D*delta_M + H*(1-delta_M))*log(2)/4
        diag_term = frac_div((D_diag * delta_M + H_ub * (Fraction(1, 1) - delta_M)) * ln2_hi_frac, Fraction(4, 1))
        minor_sieve = H_ub * frac_div((C1_val - Fraction(2, 1)) * B_sym_frac, Fraction(2, 1))
        LHS = Maj + diag_term + minor_sieve
        require(LHS < RHS, f"Regime FAILED: {label}: LHS={fmt_frac_up(LHS, 8)} >= RHS={RHS}")
        # Exact normalized margin in 2^{-5} r_5^{sym}(N) is (RHS - LHS) / tau
        margin = frac_div(RHS - LHS, tau)
        r5_coeff = 32 * margin
        require(
            r5_coeff > stated_coeff + min_slack,
            f"Coefficient slack below 1.2e-5 in {label}: got {fmt_frac_trunc(r5_coeff, 8)} vs {stated_coeff}",
        )
        print(f"  PASS | {label}")
        print(
            f"       | LHS <= {fmt_frac_up(LHS, 8)} < RHS = {fmt_frac_trunc(RHS, 8)} | "
            f"M = (RHS-LHS)/tau >= {fmt_frac_trunc(margin, 8)} | "
            f"32*M >= {fmt_frac_trunc(r5_coeff, 6)}"
        )

    t5 = time.perf_counter_ns()
    print("-" * 78)
    print(f"TOTAL WALL TIME: {(t5 - t0) // 1000000} ms")
    print("ALL CHECKS PASSED (ZERO FLOAT, ZERO ASSERT, ZERO TRUE-DIVISION, ZERO EXTERNAL R_0).")


if __name__ == "__main__":
    main()
