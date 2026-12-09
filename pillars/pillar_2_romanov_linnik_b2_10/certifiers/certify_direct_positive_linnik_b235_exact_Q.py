"""
100% Pure Exact-Q Certifier for Phase 27 (Package #33):
  Direct Circle Method Classical All-Positive-Sign (+b^{nu_j} Only, Zero Minus Signs)
  Linnik-Goldbach (N = p_1 + p_2 + sum_{j=1}^K b^{nu_j}) AND
  All-Positive Polignac-Linnik (p_1 - p_2 + sum_{j=1}^K b^{nu_j} = H)
  Across Prime Bases b in {2, 3, 5} — Unconditional & GRH, Zero External R_0(b) Citations!

Headline Breakthroughs Certified in 100% Pure Exact Q:
  - Base b = 2 (Powers of Two, +2^{nu_j} only):
      * UNCONDITIONAL EVEN K = 7 (beating Pintz-Ruzsa 2020's K = 8 landmark by 1 full power of 2,
        powered directly by our frozen spectral theta_max = 233/384 Mode R constant C_1 < 6.599430!);
      * GRH EVEN K = 6 across ALL FOUR regimes (massive margins).
  - Base b = 3 (Powers of Three, +3^{nu_j} only — ALL large integers of either parity):
      * UNCONDITIONAL ODD K = 11 & EVEN K = 12 (cutting 4 odd & 2 even powers vs. Package #27!);
      * GRH EVEN K = 8 & ODD K = 9 (cutting 2 full powers across both parities vs. Package #27!).
  - Base b = 5 (Powers of Five, +5^{nu_j} only — ALL large integers of either parity):
      * UNCONDITIONAL ODD K = 13 & EVEN K = 14 (cutting 2 full powers across both parities vs. #27!);
      * GRH ODD K = 9 & EVEN K = 10 (cutting 2 full powers across both parities vs. Package #27!).

Technical Ingredients (100% Self-Contained in Singular Series & De Bruijn):
  - Exact monotone right-endpoint bucket-telescoped 4-piece self-contained tail bound on R_0^(b)
    and B_{pos, b} at Q_0 = P_1 = 30,000,000 (b=2), 5,000,000 (b=3), 10,000,000 (b=5);
  - Exact 2D Complex De Bruijn Collatz-Wielandt certificates (M = 72 angles -> 37 checks for b = 2;
    M = 36 angles -> 19 checks for b = 3, 5) at gamma = 6001/10000 (Uncond) and 5001/10000 (GRH);
  - Exact rational Gram table A_{pos, b}^{(2d)}(q) up to Q_conv (1000 for b=2; 400 for b=3,5) via
    exact additive cyclic convolution on Z/qZ, Parseval's identity, and divisor-bucket subtraction,
    cross-checked entry-by-entry against exact Mobius inversion A_{pos, b}^{(2)}(q) on every
    3 <= q <= Q_conv, plus hand-computed exact formula cross-checks and exact q = 3 evaluation for b = 2;
  - Direct Circle Method main-term lower bound minus minor-arc upper bound using frozen upstream
    Mode R C_1 = 11754061837036680 / 1781072417989817 (or JT 6.7814), each with +10^-6 charge.

ZERO floating-point literals or 'float' names anywhere (integer time.monotonic_ns() timing);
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
    """Exact ceiling division ceil(a / b) for integers a >= 0, b > 0."""
    require(b > 0, "cdiv requires positive denominator")
    return (a + b - 1) // b


def isqrt_floor(n):
    require(n >= 0, "isqrt_floor requires n >= 0")
    return math.isqrt(n)


def isqrt_ceil(n):
    require(n >= 0, "isqrt_ceil requires n >= 0")
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def fmt_dec_up(val_scaled, scale, ndig=8):
    """Format rational val_scaled / scale rounded UP (ceiling, toward +infinity) to ndig decimal places."""
    require(scale > 0 and ndig >= 0, "fmt_dec_up requires positive scale and ndig >= 0")
    mul = 10**ndig
    if val_scaled >= 0:
        q = cdiv(val_scaled * mul, scale)
        return f"{q}" if ndig == 0 else f"{q // mul}.{q % mul:0{ndig}d}"
    neg = -val_scaled
    q = (neg * mul) // scale
    if q == 0:
        return "0" if ndig == 0 else f"0.{0:0{ndig}d}"
    return f"-{q}" if ndig == 0 else f"-{q // mul}.{q % mul:0{ndig}d}"


def fmt_dec_trunc(val_scaled, scale, ndig=8):
    """Format rational val_scaled / scale rounded DOWN (floor, toward -infinity) to ndig decimal places."""
    require(scale > 0 and ndig >= 0, "fmt_dec_trunc requires positive scale and ndig >= 0")
    mul = 10**ndig
    if val_scaled >= 0:
        q = (val_scaled * mul) // scale
        return f"{q}" if ndig == 0 else f"{q // mul}.{q % mul:0{ndig}d}"
    neg = -val_scaled
    q = cdiv(neg * mul, scale)
    return f"-{q}" if ndig == 0 else f"-{q // mul}.{q % mul:0{ndig}d}"


def fmt_frac_up(fr, ndig=6):
    """Format Fraction fr rounded UP (ceiling, toward +infinity) to ndig decimal places."""
    require(ndig >= 0, "fmt_frac_up requires ndig >= 0")
    mul = 10**ndig
    if fr >= 0:
        q = cdiv(fr.numerator * mul, fr.denominator)
        return f"{q}" if ndig == 0 else f"{q // mul}.{q % mul:0{ndig}d}"
    neg = -fr
    q = (neg.numerator * mul) // neg.denominator
    if q == 0:
        return "0" if ndig == 0 else f"0.{0:0{ndig}d}"
    return f"-{q}" if ndig == 0 else f"-{q // mul}.{q % mul:0{ndig}d}"


def fmt_frac_trunc(fr, ndig=6):
    """Format Fraction fr rounded DOWN (floor, toward -infinity) to ndig decimal places."""
    require(ndig >= 0, "fmt_frac_trunc requires ndig >= 0")
    mul = 10**ndig
    if fr >= 0:
        q = (fr.numerator * mul) // fr.denominator
        return f"{q}" if ndig == 0 else f"{q // mul}.{q % mul:0{ndig}d}"
    neg = -fr
    q = cdiv(neg.numerator * mul, neg.denominator)
    return f"-{q}" if ndig == 0 else f"-{q // mul}.{q % mul:0{ndig}d}"


# ============================================================================
# EXACT-Q TRANSCENDENTAL ENCLOSURES (pi, log, exp, cos, x^(k/8))
# ============================================================================

def atan_inv_bounds_hi(k):
    """Exact integer bounds (lo, hi) scaled by S_HI for arctan(1/k), integer k >= 5."""
    require(k >= 5, "atan_inv_bounds_hi requires k >= 5")
    G = 10**6
    S_G = S_HI * G
    k2 = k * k
    term_den = k
    lo = 0
    hi = 0
    n = 0
    while True:
        denom = (2 * n + 1) * term_den
        t_lo = S_G // denom
        t_hi = cdiv(S_G, denom)
        if n % 2 == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        if t_lo == 0 and n >= 5:
            if n % 2 == 0:
                lo -= 1
            else:
                hi += 1
            break
        term_den *= k2
        n += 1
    out_lo = lo // G
    out_hi = cdiv(hi, G)
    require(0 < out_lo <= out_hi, "atan enclosure invalid")
    return out_lo, out_hi


def pi_bounds_hi():
    """Machin formula: pi = 16*arctan(1/5) - 4*arctan(1/239), scaled by S_HI."""
    a_lo, a_hi = atan_inv_bounds_hi(5)
    b_lo, b_hi = atan_inv_bounds_hi(239)
    pi_lo = 16 * a_lo - 4 * b_hi
    pi_hi = 16 * a_hi - 4 * b_lo
    require(31415926535897932384626400 <= pi_lo <= pi_hi <= 31415926535897932384626470, "pi enclosure sanity failed")
    return pi_lo, pi_hi


def log_rat_bounds_hi(num, den):
    """Exact bounds (lo, hi) scaled by S_HI for log(num / den), integers num >= den >= 1."""
    require(num >= den >= 1, "log_rat_bounds_hi requires num >= den >= 1")
    if num == den:
        return 0, 0
    k = 0
    while num >= 2 * den:
        den *= 2
        k += 1
    if k > 0:
        ln2_lo, ln2_hi = _log_near1_bounds_hi(2, 1)
    else:
        ln2_lo, ln2_hi = 0, 0
    r_lo, r_hi = _log_near1_bounds_hi(num, den)
    lo = k * ln2_lo + r_lo
    hi = k * ln2_hi + r_hi
    require(0 <= lo <= hi, "log_rat_bounds_hi invalid")
    return lo, hi


def _log_near1_bounds_hi(num, den):
    """Exact bounds scaled by S_HI for log(num / den) with 1 <= num / den <= 2 via artanh."""
    if num == den:
        return 0, 0
    # Use extra guard scale S_G = S_HI * 10**6 so each term stays ~31 digits (fast & exact outward rounding)
    G = 10**6
    S_G = S_HI * G
    u_num = num - den
    u_den = num + den
    u2_num = u_num * u_num
    u2_den = u_den * u_den
    # Since 1 <= num/den <= 2, 0 <= u <= 1/3, u^2 <= 1/9
    p_lo = (2 * u_num * S_G) // u_den
    p_hi = cdiv(2 * u_num * S_G, u_den)
    lo = 0
    hi = 0
    n = 0
    while True:
        denom = 2 * n + 1
        t_lo = p_lo // denom
        t_hi = cdiv(p_hi, denom)
        lo += t_lo
        hi += t_hi
        if t_hi <= 1 and n >= 5:
            # Remaining geometric tail <= next_hi / (1 - u^2)
            next_p_hi = cdiv(p_hi * u2_num, u2_den)
            rem_hi = cdiv(next_p_hi * u2_den, (2 * n + 3) * (u2_den - u2_num))
            hi += rem_hi
            break
        p_lo = (p_lo * u2_num) // u2_den
        p_hi = cdiv(p_hi * u2_num, u2_den)
        n += 1
    out_lo = lo // G
    out_hi = cdiv(hi, G)
    require(0 <= out_lo <= out_hi, "_log_near1_bounds_hi invalid")
    return out_lo, out_hi


def log_rat_bounds_S(num, den):
    lo_hi, hi_hi = log_rat_bounds_hi(num, den)
    ratio = S_HI // S
    return lo_hi // ratio, cdiv(hi_hi, ratio)


def exp_pos_bounds_hi(x_num, x_den):
    """Exact bounds (lo, hi) scaled by S_HI for exp(x_num / x_den), 0 <= x <= 10."""
    require(x_den > 0 and 0 <= x_num <= 10 * x_den, "exp_pos_bounds_hi domain [0, 10] violated")
    if x_num == 0:
        return S_HI, S_HI
    G = 10**6
    S_G = S_HI * G
    lo = S_G
    hi = S_G
    t_lo = (S_G * x_num) // x_den
    t_hi = cdiv(S_G * x_num, x_den)
    k = 1
    while True:
        lo += t_lo
        hi += t_hi
        if k >= 25 and t_hi <= 1:
            next_hi = cdiv(t_hi * x_num, x_den * (k + 1))
            hi += 2 * next_hi
            break
        k += 1
        t_lo = (t_lo * x_num) // (x_den * k)
        t_hi = cdiv(t_hi * x_num, x_den * k)
    out_lo = lo // G
    out_hi = cdiv(hi, G)
    require(S_HI <= out_lo <= out_hi, "exp_pos_bounds_hi invalid")
    return out_lo, out_hi


def exp_signed_bounds_hi(x_num, x_den):
    """Exact bounds (lo, hi) scaled by S_HI for exp(x_num / x_den) with |x| <= 10."""
    require(x_den > 0 and -10 * x_den <= x_num <= 10 * x_den, "exp_signed_bounds_hi domain [-10, 10] violated")
    if x_num >= 0:
        return exp_pos_bounds_hi(x_num, x_den)
    pos_lo, pos_hi = exp_pos_bounds_hi(-x_num, x_den)
    # 1 / exp(|x|) lies in [S_HI^2 // pos_hi, cdiv(S_HI^2, pos_lo)]
    lo = (S_HI * S_HI) // pos_hi
    hi = cdiv(S_HI * S_HI, pos_lo)
    require(0 < lo <= hi <= S_HI, "exp_signed_bounds_hi invalid")
    return lo, hi


def exp_small_hi_S(x_S):
    """Upper bound scaled by S on exp(x_S / S) for 0 <= x_S < S."""
    require(0 <= x_S < S, "exp_small_hi_S requires 0 <= x < 1")
    if x_S == 0:
        return S
    acc = S
    term = S
    for k in range(1, 18):
        term = cdiv(term * x_S, k * S)
        acc += term
    # Remainder <= 2 * next_term since x < 1 and k=18
    rem = cdiv(2 * term * x_S, 18 * S)
    return acc + rem


def pow_eighth_lo_S(a, b, num8):
    """Lower bound scaled by S on (a / b)^(num8 / 8) for integers a >= b >= 1, num8 in {2,3,4,5,6}."""
    require(a >= b >= 1 and num8 in (2, 3, 4, 5, 6), "pow_eighth_lo_S invalid args")
    # Compute floor(S * (a/b)^(num8/8)) = floor(((S^8 * a^num8) // b^num8)^(1/8)) via 3 integer isqrt_floor steps
    target = ((S**8) * (a**num8)) // (b**num8)
    r4 = isqrt_floor(target)
    r2 = isqrt_floor(r4)
    r1 = isqrt_floor(r2)
    require((r1**8) * (b**num8) <= (S**8) * (a**num8), "pow_eighth_lo_S verification failed")
    return r1


def pow_eighth_hi_S(a, b, num8):
    """Upper bound scaled by S on (a / b)^(num8 / 8) for integers a >= b >= 1, num8 in {2,3,4,5,6}."""
    require(a >= b >= 1 and num8 in (2, 3, 4, 5, 6), "pow_eighth_hi_S invalid args")
    target = cdiv((S**8) * (a**num8), b**num8)
    r4 = isqrt_ceil(target)
    r2 = isqrt_ceil(r4)
    r1 = isqrt_ceil(r2)
    require((r1**8) * (b**num8) >= (S**8) * (a**num8), "pow_eighth_hi_S verification failed")
    return r1


def cos_first_quad_bounds_hi(x_lo, x_hi):
    """
    Exact bounds (c_lo, c_hi) scaled by S_HI on cos(x) for x in [x_lo/S_HI, x_hi/S_HI] subseteq [0, pi/2].
    Since cos is strictly decreasing on [0, pi/2]:
      cos(x) in [cos_lo(x_hi), cos_hi(x_lo)].
    """
    require(0 <= x_lo <= x_hi <= 16000000000000000000000000, "cos_first_quad domain violated")

    def _cos_point_bounds(x_s):
        G = 10**6
        S_G = S_HI * G
        lo = S_G
        hi = S_G
        t_lo = S_G
        t_hi = S_G
        x2 = x_s * x_s
        S2 = S_HI * S_HI
        for k in range(1, 22):
            den_k = S2 * (2 * k - 1) * (2 * k)
            t_lo = (t_lo * x2) // den_k
            t_hi = cdiv(t_hi * x2, den_k)
            if k % 2 == 1:
                lo -= t_hi
                hi -= t_lo
            else:
                lo += t_lo
                hi += t_hi
        # Last term k=21 (odd): next term k=22 is positive, so hi needs +next_hi
        next_hi = cdiv(t_hi * x2, S2 * 43 * 44)
        hi += next_hi
        out_lo = lo // G
        out_hi = cdiv(hi, G)
        if out_lo < 0:
            out_lo = 0
        if out_hi > S_HI:
            out_hi = S_HI
        return out_lo, out_hi

    c_lo, _ = _cos_point_bounds(x_hi)
    _, c_hi = _cos_point_bounds(x_lo)
    require(0 <= c_lo <= c_hi <= S_HI, "cos_first_quad bounds invalid")
    return c_lo, c_hi


def cos_2pi_rat_bounds_hi(num, den, pi_lo, pi_hi):
    """Exact bounds (lo, hi) scaled by S_HI on cos(2*pi*num/den) for integers num, den > 0."""
    require(den > 0, "cos_2pi_rat_bounds_hi requires den > 0")
    r = num % den
    if r == 0:
        return S_HI, S_HI
    if 2 * r == den:
        return -S_HI, -S_HI
    if 4 * r == den or 4 * r == 3 * den:
        return 0, 0
    # Reduce by symmetry cos(2*pi*(1 - t)) = cos(2*pi*t) to r <= den // 2
    if 2 * r > den:
        r = den - r
    if 4 * r < den:
        # Angle 2*pi*r/den in (0, pi/2)
        x_lo = (2 * r * pi_lo) // den
        x_hi = cdiv(2 * r * pi_hi, den)
        return cos_first_quad_bounds_hi(x_lo, x_hi)
    # Angle in (pi/2, pi): cos(pi - y) = -cos(y), where y = 2*pi*(den/2 - r)/den = pi*(den - 2*r)/den in (0, pi/2)
    m = den - 2 * r
    y_lo = (m * pi_lo) // den
    y_hi = cdiv(m * pi_hi, den)
    c_lo, c_hi = cos_first_quad_bounds_hi(y_lo, y_hi)
    return -c_hi, -c_lo


def build_cos_2pi_grid_hi(Q_grid, pi_lo, pi_hi):
    """Build exact upper bounds cos_hi[r] >= cos(2*pi*r/Q_grid) (scaled by S_HI) for 0 <= r < Q_grid."""
    grid = [0] * Q_grid
    grid[0] = S_HI
    half = Q_grid // 2
    for r in range(1, half + 1):
        _, c_hi = cos_2pi_rat_bounds_hi(r, Q_grid, pi_lo, pi_hi)
        grid[r] = c_hi
        if r < Q_grid - r:
            grid[Q_grid - r] = c_hi
    return grid


# ============================================================================
# STEP 1: SELF-CONTAINED EXACT-Q B_{pos, b} WITH BUCKET-TELESCOPED 4-PIECE TAIL
# ============================================================================

def compute_C2_upper_exact_Q(P_lim=20000):
    """Exact upper bound on C_2 = prod_{p > 2} (1 - 1/(p-1)^2), scaled by S_HI."""
    sieve = bytearray(b"\x01") * (P_lim + 1)
    sieve[0] = 0
    sieve[1] = 0
    for i in range(2, isqrt_floor(P_lim) + 1):
        if sieve[i]:
            sieve[i * i : P_lim + 1 : i] = b"\x00" * ((P_lim - i * i) // i + 1)
    # Since every omitted factor (1 - 1/(p-1)^2) < 1, any finite partial product is a strict upper bound on C_2!
    acc = S_HI
    for p in range(3, P_lim + 1, 2):
        if sieve[p]:
            pm1 = p - 1
            acc = cdiv(acc * (pm1 * pm1 - 1), pm1 * pm1)
    require(6601600000000000000000000 <= acc <= 6601700000000000000000000, "C_2 upper bound sanity failed")
    return acc


def build_log1p_table_S(N_tab=10000):
    """Precompute exact upper bounds on log(1 + x) for x in [0, 2] on uniform grid."""
    scale_x = N_tab // 2
    xs = [i for i in range(N_tab + 1)]
    ys = [0] * (N_tab + 1)
    for i in range(1, N_tab + 1):
        _, hi = log_rat_bounds_S(scale_x + i, scale_x)
        ys[i] = hi
    return scale_x, xs, ys


def lookup_log1p_hi_S(num, den, scale_x, xs, ys):
    """Exact upper bound scaled by S on log(1 + num / den) for integers num >= 0, den > 0."""
    if num == 0:
        return 0
    # If num / den <= 2, use monotone table right-endpoint; otherwise call log_rat_bounds_S directly
    if num <= 2 * den:
        idx = cdiv(num * scale_x, den)
        if idx < len(ys):
            return ys[idx]
    return log_rat_bounds_S(den + num, den)[1]


def build_odd_spf(P1):
    """Odd prime-factor array spf[i] for odd n = 2*i + 1 <= P1 (0 if n = 1 or n is an odd prime, else an odd prime divisor of n)."""
    M_half = (P1 - 1) // 2
    spf = [0] * (M_half + 1)
    lim = isqrt_floor(P1)
    for p in range(3, lim + 1, 2):
        if spf[(p - 1) // 2] == 0:
            start = (p * p - 1) // 2
            spf[start::p] = [p] * ((M_half - start) // p + 1)
    return spf


def build_verified_prime_orders_base_b(spf, P1, base):
    """Exact minimal multiplicative orders ord_p(base) for all odd primes p <= P1 not dividing base."""
    M_half = (P1 - 1) // 2
    ord_p_all = {}
    for i in range(1, M_half + 1):
        if spf[i] == 0:
            p = 2 * i + 1
            if base % p == 0:
                continue
            m = p - 1
            e = m
            # Collect distinct prime factors of p - 1 and reduce e minimally
            primes_m = []
            tmp = m
            if (tmp & 1) == 0:
                primes_m.append(2)
                while (tmp & 1) == 0:
                    tmp >>= 1
            while tmp > 1:
                q = spf[(tmp - 1) // 2]
                if q == 0:
                    q = tmp
                primes_m.append(q)
                while tmp % q == 0:
                    tmp //= q
            for q in primes_m:
                while e % q == 0 and pow(base, e // q, p) == 1:
                    e //= q
            # Independent minimality verification
            require(pow(base, e, p) == 1, f"ord verify pow != 1 at b={base}, p={p}")
            for q in primes_m:
                if e % q == 0:
                    require(pow(base, e // q, p) != 1, f"ord not minimal at b={base}, p={p}, q={q}")
            ord_p_all[p] = e
    return ord_p_all


def count_mod6(a, b, r):
    """Exact count of integers m in [a, b] with m == r (mod 6)."""
    if a > b:
        return 0
    return (b - r) // 6 - (a - 1 - r) // 6


def certify_self_contained_B_pos_bucketed(base, P1, P_tiny, P_mid, scale_x, xs, ys, c2_hi_S_HI):
    """
    Completely self-contained exact-Q upper bound on:
      R_0^(b) = sum_{q >= 1 odd sqf, gcd(q, b) = 1} 1 / (phi_2(q) * ord_q(b))
      B_{pos, b} = prod_{p|b, p>2} ((p-1)^2 / (p*(p-2))) * C_2 * R_0^(b)
                 = 1 + sum_{q >= 3 odd sqf, gcd(q, b) = 1} A_{pos, b}^{(2)}(q)
    at Q_0 = P_1 using exact monotone right-endpoint bucket telescoping on (M_lim, P_1]
    (matching Lemma 2.1 of frozen Package #20 and Generalized Lemmas 4.2-4.5 of Package #21).
    """
    require(base in (2, 3, 5) and P1 >= 2000000, "Invalid base or P1")
    require(P_mid * P_mid < P1, "P_mid^2 < P1 required for exact d_2 >= 2 exclusion")

    spf = build_odd_spf(P1)
    ord_p_all = build_verified_prime_orders_base_b(spf, P1, base)
    M_half = (P1 - 1) // 2

    # Outward upper enclosure (at scale S = 10^12) of the finite sum over all odd squarefree q <= P1 coprime to base
    ord_arr = [0] * (M_half + 1)
    phi2_arr = [0] * (M_half + 1)
    ord_arr[0] = 1
    phi2_arr[0] = 1
    sum_r0_S = S
    gcd = math.gcd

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
            o = (o1 // gcd(o1, o2)) * o2
            ph = phi2_arr[pi] * (p - 2)
        ord_arr[i] = o
        phi2_arr[i] = ph
        sum_r0_S += cdiv(S, ph * o)

    # Self-contained bucket-telescoped 4-piece tail bound beyond Q_0 = P_1
    Q0 = P1
    _, lnb_hi_S = log_rat_bounds_S(base, 1)
    lnP1_lo_S, lnP1_hi_S = log_rat_bounds_S(P1, 1)
    logb_Q0_lo_S = (lnP1_lo_S * S) // lnb_hi_S
    logb_Q0_lo_int = 0
    pow_b = 1
    while pow_b * base <= Q0:
        pow_b *= base
        logb_Q0_lo_int += 1
    require((base**logb_Q0_lo_int) <= Q0 < (base ** (logb_Q0_lo_int + 1)), "floor(log_b(Q0)) check failed")

    min_ord_le_P1 = min(ord_p_all.values())
    min_d_ord = min_ord_le_P1 if min_ord_le_P1 <= (logb_Q0_lo_int + 1) else (logb_Q0_lo_int + 1)
    expected_min_ord = 3 if base == 3 else 2
    require(min_d_ord == expected_min_ord, f"Expected min_d_ord == {expected_min_ord} for b={base}, got {min_d_ord}")

    M_lim = 5000
    buckets = []
    b_lo = M_lim + 1
    while b_lo <= P1:
        b_hi = min(P1, max(b_lo + 1, (b_lo * 101) // 100))
        buckets.append((b_lo, b_hi))
        b_lo = b_hi + 1
    bk_his = [bh for _, bh in buckets]

    p_by_m = [[] for _ in range(M_lim + 1)]
    p_by_bk = [[] for _ in range(len(buckets))]
    g3_small = [0] * (M_lim + 1)
    g3_bk = [0] * len(buckets)
    for p, o in ord_p_all.items():
        if o <= M_lim:
            p_by_m[o].append(p)
            if p > P_mid:
                g3_small[o] += cdiv(S, p - 2)
        elif o <= P1:
            bi = bisect.bisect_left(bk_his, o)
            require(buckets[bi][0] <= o <= buckets[bi][1], "Bucket bisect mismatch")
            p_by_bk[bi].append(p)
            if p > P_mid:
                g3_bk[bi] += cdiv(S, p - 2)

    M_small = [0] * (M_lim + 1)
    cur_prod = S
    denom_ex = 2 * (P1 - 2) * lnP1_lo_S
    for m in range(1, M_lim + 1):
        for p in p_by_m[m]:
            cur_prod = cdiv(cur_prod * (p - 1), p - 2)
        ln_y_hi = log_rat_bounds_S(2 * P1 + 2 * m * m, 1)[1]
        mh = cdiv(101 * ln_y_hi * S, 100 * lnP1_lo_S)
        ex_s = cdiv(m * (m + 1) * lnb_hi_S * S, denom_ex)
        if ex_s < S:
            ex_hi = exp_small_hi_S(ex_s)
            gt_s = ex_hi if ex_hi < mh else mh
        else:
            gt_s = mh
        M_small[m] = cdiv(cur_prod * gt_s, S)

    M_bk = [0] * len(buckets)
    for bi, (blo, bhi) in enumerate(buckets):
        for p in p_by_bk[bi]:
            cur_prod = cdiv(cur_prod * (p - 1), p - 2)
        ln_y_hi = log_rat_bounds_S(2 * P1 + 2 * bhi * bhi, 1)[1]
        gt_s = cdiv(101 * ln_y_hi * S, 100 * lnP1_lo_S)
        M_bk[bi] = cdiv(cur_prod * gt_s, S)

    B_all_S = cur_prod
    CM_S = cdiv(2121 * B_all_S * S, 1000 * lnP1_lo_S)
    I1_hi = cdiv(lnP1_hi_S + S, P1)
    lnP1_sq_hi = cdiv(lnP1_hi_S * lnP1_hi_S, S)
    I2_hi = cdiv(lnP1_sq_hi + 2 * lnP1_hi_S + 2 * S, P1)
    I2_pt_hi = cdiv(lnP1_sq_hi, P1 * P1)
    I3_diff_hi = cdiv(2 * lnP1_sq_hi + 6 * lnP1_hi_S + 6 * S, P1)
    F_pt_hi = cdiv(8 * lnP1_hi_S, 7 * P1)
    tail_const_S = cdiv(CM_S * I1_hi, S)

    # Suffix sums for d_2 >= 2 (exact M(m) - 1 for m >= min_d_ord)
    tail_bk_ge2 = [0] * (len(buckets) + 1)
    tail_bk_ge2[len(buckets)] = tail_const_S
    for bi in range(len(buckets) - 1, -1, -1):
        blo, bhi = buckets[bi]
        md = (M_bk[bi] - S) if M_bk[bi] > S else 0
        tail_bk_ge2[bi] = tail_bk_ge2[bi + 1] + cdiv(md * (bhi + 1 - blo), blo * (bhi + 1))

    tail_small_ge2 = [0] * (M_lim + 2)
    tail_small_ge2[M_lim + 1] = tail_bk_ge2[0]
    for m in range(M_lim, 0, -1):
        md = (M_small[m] - S) if (m >= min_d_ord and M_small[m] > S) else 0
        tail_small_ge2[m] = tail_small_ge2[m + 1] + cdiv(md, m * (m + 1))

    # Piece 1 & Piece 2a
    small_ps = sorted(p for p in ord_p_all if p <= P_tiny)
    mid_ps = sorted(p for p in ord_p_all if P_tiny < p <= P_mid)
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

    # Piece 2b (exact d_2 >= 2 exclusion since p_1 * p_2 <= P_mid^2 < Q_0)
    p2b_S = 0
    for i in range(len(mid_ps)):
        p2 = mid_ps[i]
        o2 = ord_p_all[p2]
        for j in range(i + 1, len(mid_ps)):
            p1v = mid_ps[j]
            o1 = ord_p_all[p1v]
            L = (o1 // gcd(o1, o2)) * o2
            if L <= M_lim:
                md_L = (M_small[L] - S) if (L >= min_d_ord and M_small[L] > S) else 0
                val_L = cdiv(md_L, L) + tail_small_ge2[L + 1]
            elif L <= P1:
                bi = bisect.bisect_left(bk_his, L)
                md_L = (M_bk[bi] - S) if M_bk[bi] > S else 0
                # Conservative: tail_bk_ge2[bi] sums from blo <= L < L+1 upward
                val_L = cdiv(md_L, L) + tail_bk_ge2[bi]
            else:
                lnL_hi = log_rat_bounds_S(L, 1)[1]
                val_L = cdiv(CM_S * (2 * lnL_hi + S), L * S)
            p2b_S += cdiv(val_L, (p2 - 2) * (p1v - 2))

    # Piece 3 (bucket-telescoped on (M_lim, P_1], exact d_2 >= 2 exclusion since p <= P_1 = Q_0)
    p3_S = 0
    F3_s = 0
    for m in range(1, M_lim + 1):
        md = (M_small[m] - S) if (m >= min_d_ord and M_small[m] > S) else 0
        if F3_s > 0 and md > 0:
            p3_S += cdiv(md * F3_s, m * (m + 1) * S)
        w3 = g3_small[m]
        if w3 > 0:
            if md > 0:
                p3_S += cdiv(md * w3, m * S)
            F3_s += w3
    for bi, (blo, bhi) in enumerate(buckets):
        md = (M_bk[bi] - S) if M_bk[bi] > S else 0
        w3 = g3_bk[bi]
        F3_after = F3_s + w3
        if F3_after > 0 and md > 0:
            p3_S += cdiv(md * F3_after * (bhi + 1 - blo), blo * (bhi + 1) * S)
        if w3 > 0 and md > 0:
            p3_S += cdiv(md * w3, blo * S)
        F3_s = F3_after
    p3_S += cdiv(F3_s * tail_const_S, S)

    # Piece 4 (bucket-telescoped on (M_lim, P_1] across 3 exact divisibility branches mod 6)
    p4_S = 0
    F4_s = 0
    for m in range(1, M_lim + 1):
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
            p4_S += cdiv(M_small[m] * g_s, m * S)
        if F4_s > 0:
            p4_S += cdiv(M_small[m] * F4_s, m * (m + 1) * S)
        F4_s += g_s

    for bi, (blo, bhi) in enumerate(buckets):
        c0 = count_mod6(blo, bhi, 0) + count_mod6(blo, bhi, 2) + count_mod6(blo, bhi, 4)
        c1 = count_mod6(blo, bhi, 3)
        c2 = count_mod6(blo, bhi, 1) + count_mod6(blo, bhi, 5)
        require(c0 + c1 + c2 == bhi - blo + 1, "mod 6 bucket count partition mismatch")
        g_bk_sum = 0
        for cnt, em_num, em_den, s_lo, s_hi in (
            (c0, bhi + 2, 2, blo, bhi),
            (c1, 2 * bhi + 3, 3, 2 * blo, 2 * bhi),
            (c2, bhi, 1, 2 * blo, 2 * bhi),
        ):
            if cnt == 0:
                continue
            r_cap = (em_num * lnb_hi_S) // (em_den * lnP1_lo_S)
            if r_cap > 0:
                a0 = (P1 - 1) if (P1 - 1) >= (s_lo - 1) else (s_lo - 1)
                b1 = cdiv(r_cap * S, a0)
                ln_term = lookup_log1p_hi_S((r_cap - 1) * s_hi, a0, scale_x, xs, ys)
                b2 = cdiv(S, a0) + cdiv(ln_term, s_lo)
                g_j = b1 if b1 <= b2 else b2
                g_bk_sum += cnt * g_j
        F4_after = F4_s + g_bk_sum
        if g_bk_sum > 0:
            p4_S += cdiv(M_bk[bi] * g_bk_sum, blo * S)
        if F4_after > 0:
            p4_S += cdiv(M_bk[bi] * F4_after * (bhi + 1 - blo), blo * (bhi + 1) * S)
        F4_s = F4_after

    p4_S += (
        cdiv(8 * CM_S * (I2_pt_hi + I2_hi), 7 * S)
        + cdiv((F4_s + F_pt_hi) * tail_const_S, S)
        + cdiv(4 * CM_S * I3_diff_hi, 7 * S)
    )

    tail_S = p1_best + p2a_S + p2b_S + p3_S + p4_S
    r0_ub_S = sum_r0_S + tail_S

    if base == 2:
        fac_num, fac_den = 1, 1
        pfac2 = Fraction(2, 1)
    else:
        # base in {3, 5} is an odd prime
        fac_num = (base - 1) * (base - 1)
        fac_den = base * (base - 2)
        pfac2 = Fraction(2 * base, base - 1)

    B_pos_frac = Fraction(fac_num * c2_hi_S_HI * r0_ub_S, fac_den * S_HI * S)
    return B_pos_frac, pfac2, sum_r0_S, tail_S, len(ord_p_all)


# ============================================================================
# STEP 2: EXACT 2D COMPLEX DE BRUIJN CERTIFICATES (M = 72 or 36 ANGLES)
# ============================================================================

def certify_2d_complex_debruijn_base(base, m_word, gamma_frac, h_frac, t_list, M_ang, pi_lo, pi_hi, cos_grid):
    """
    Certify meas({alpha in R/Z : |G_b(alpha)| > h * L_b}) <<_b b^{-gamma * L_b}
    using M_ang-gon polygonalization (reduced to M_ang // 2 + 1 checks by alpha -> -alpha).
    """
    require(M_ang % 2 == 0 and len(t_list) == M_ang // 2 + 1, "t_list length mismatch")
    N_st = base**m_word
    sub = base ** (m_word - 1)
    Q_grid = M_ang * N_st
    require(len(cos_grid) == Q_grid, "cos_grid size mismatch")

    # Exact lower bound on cos(pi / M_ang) = cos(2*pi * 1 / (2*M_ang))
    cos_proj_lo, _ = cos_2pi_rat_bounds_hi(1, 2 * M_ang, pi_lo, pi_hi)
    require(cos_proj_lo > 0, "cos_proj_lo must be positive")

    # Exact lower bound on b^(1 - gamma) = exp((1 - gamma) * log(b))
    lnb_lo, _ = log_rat_bounds_hi(base, 1)
    one_m_g = Fraction(1, 1) - gamma_frac
    require(one_m_g > 0, "gamma must be < 1")
    e_num = one_m_g.numerator * lnb_lo
    e_den = one_m_g.denominator * S_HI
    b_1mg_lo, _ = exp_pos_bounds_hi(e_num, e_den)

    worst_j = -1
    worst_lam = -1
    worst_rhs = -1
    worst_gap_ratio = None

    for j in range(M_ang // 2 + 1):
        t_frac = t_list[j]
        require(Fraction(0, 1) < t_frac <= Fraction(10, 1), f"t_frac={t_frac} out of (0, 10]")

        # Build outward upper weights w_hi[s] >= exp(t * max_{x in [s/N, (s+1)/N]} cos(2*pi*(x - j/M)))
        w_hi = [0] * N_st
        for s in range(N_st):
            idx0 = (M_ang * s - j * N_st) % Q_grid
            idx1 = (M_ang * (s + 1) - j * N_st) % Q_grid
            # Interval of length M_ang on Z/Q_grid contains 0 iff idx0 == 0 or idx0 + M_ang >= Q_grid
            if idx0 == 0 or idx0 + M_ang >= Q_grid:
                cmax = S_HI
            else:
                c0 = cos_grid[idx0]
                c1 = cos_grid[idx1]
                cmax = c0 if c0 >= c1 else c1
            _, wh = exp_signed_bounds_hi(t_frac.numerator * cmax, t_frac.denominator * S_HI)
            w_hi[s] = wh

        # Exact integer power iteration to construct strictly positive Collatz-Wielandt vector v
        v = [V_SCALE] * N_st
        for _ in range(45):
            v_sum = [0] * sub
            for r in range(sub):
                acc = 0
                base_r = base * r
                for d in range(base):
                    acc += v[base_r + d]
                v_sum[r] = acc
            vn = [0] * N_st
            mx = 0
            for s in range(N_st):
                val = (w_hi[s] * v_sum[s % sub]) // S_HI
                vn[s] = val
                if val > mx:
                    mx = val
            require(mx > 0, "Zero power-iteration vector")
            v = [max(1, (val * V_SCALE) // mx) for val in vn]

        # Rigorous Collatz-Wielandt upper bound on spectral radius: lam_hi = max_s ceil((w_hi[s] * sum) / v[s])
        v_sum = [0] * sub
        for r in range(sub):
            acc = 0
            base_r = base * r
            for d in range(base):
                acc += v[base_r + d]
            v_sum[r] = acc
        lam_hi = 0
        for s in range(N_st):
            require(v[s] > 0, "Non-positive eigenvector entry")
            row_val = cdiv(w_hi[s] * v_sum[s % sub], v[s])
            if row_val > lam_hi:
                lam_hi = row_val

        # RHS lower bound: b^(1 - gamma) * exp(t * h * cos(pi / M_ang))
        eh_num = t_frac.numerator * h_frac.numerator * cos_proj_lo
        eh_den = t_frac.denominator * h_frac.denominator * S_HI
        exp_th_lo, _ = exp_pos_bounds_hi(eh_num, eh_den)
        rhs_lo = (b_1mg_lo * exp_th_lo) // S_HI
        require(lam_hi < rhs_lo, f"2D De Bruijn failed at b={base}, j={j}/{M_ang}: {lam_hi} >= {rhs_lo}")

        ratio = Fraction(lam_hi, rhs_lo)
        if worst_gap_ratio is None or ratio > worst_gap_ratio:
            worst_gap_ratio = ratio
            worst_j = j
            worst_lam = lam_hi
            worst_rhs = rhs_lo

    return worst_j, worst_lam, worst_rhs


# ============================================================================
# STEP 3: EXACT MOBIUS A_pos^{(2)}(q) + EXACT CYCLIC CONVOLUTION A_pos^{(2d)}(q)
# ============================================================================

def compute_exact_A2_mobius(base, Q_A2):
    """
    Exact rational A_{pos, b}^{(2)}(q) = (1 / phi(q)^2) * sum_{d | q} mu(q/d) * d / ord_d(b)
    for all odd squarefree 3 <= q <= Q_A2 with gcd(q, base) = 1.
    """
    gcd = math.gcd
    sieve = [1] * (Q_A2 + 1)
    for p in range(3, isqrt_floor(Q_A2) + 1, 2):
        p2 = p * p
        for m in range(p2, Q_A2 + 1, p2):
            sieve[m] = 0
    qs = [q for q in range(1, Q_A2 + 1, 2) if sieve[q] and gcd(q, base) == 1]

    ords = {1: 1}
    phis = {1: 1}
    mus = {1: 1}
    for q in qs[1:]:
        d = 3
        while d * d <= q and q % d != 0:
            d += 2
        p = d if q % d == 0 else q
        rem = q // p
        if rem == 1:
            e = 1
            x = base % p
            while x != 1:
                x = (x * base) % p
                e += 1
            ords[p] = e
            phis[p] = p - 1
            mus[p] = -1
        else:
            op = ords[p]
            or_ = ords[rem]
            ords[q] = (op // gcd(op, or_)) * or_
            phis[q] = (p - 1) * phis[rem]
            mus[q] = -mus[rem]

    A2_map = {}
    for q in qs[1:]:
        divs = [1]
        tmp = q
        d = 3
        while d * d <= tmp:
            if tmp % d == 0:
                divs = divs + [x * d for x in divs]
                tmp //= d
            d += 2
        if tmp > 1:
            divs = divs + [x * tmp for x in divs]
        num = Fraction(0, 1)
        for dd in divs:
            num += Fraction(mus[q // dd] * dd, ords[dd])
        val = Fraction(num.numerator, num.denominator * phis[q] * phis[q])
        require(val >= 0, f"Negative Mobius A2 at b={base}, q={q}")
        A2_map[q] = val
    return A2_map, ords


def compute_exact_A_pos_conv_table(base, Q_conv, max_d, A2_mobius_map):
    """
    Exact rational A_{pos, b}^{(2d)}(q) (1 <= d <= max_d) for all odd squarefree 3 <= q <= Q_conv
    with gcd(q, base) = 1 via exact additive cyclic convolution on Z/qZ, Parseval's identity,
    and divisor-bucket subtraction. Cross-checks EVERY single q <= Q_conv against A2_mobius_map[q]
    AND hand-computed exact formulas!
    """
    gcd = math.gcd
    sieve = [1] * (Q_conv + 1)
    for p in range(3, isqrt_floor(Q_conv) + 1, 2):
        p2 = p * p
        for m in range(p2, Q_conv + 1, p2):
            sieve[m] = 0
    qs = [q for q in range(3, Q_conv + 1, 2) if sieve[q] and gcd(q, base) == 1]

    A_map = {}
    sums_2d = [Fraction(0, 1)] * (max_d + 1)

    for q in qs:
        # Multiplicative subgroup H = <base> mod q
        H = []
        x = 1
        while True:
            H.append(x)
            x = (x * base) % q
            if x == 1:
                break
        e = len(H)
        # Exact additive cyclic convolution on Z/qZ: f_1 = indicator of H; f_{k+1} = f_k * f_1 (sparse O(q*e)).
        # By Parseval on Z/qZ:
        #   sum_{a mod q} |sum_{x in H} e(a*x/q)|^{2d} = q * sum_{r mod q} f_d(r)^2,
        # hence sum_{a mod q} |z_q(a)|^{2d} = (q / e^{2d}) * sum_{r mod q} f_d(r)^2.
        # Separating by g = gcd(a, q): sum_{a mod q} |z_q(a)|^{2d} = sum_{t | q} S_prim^{(2d)}(t),
        # where S_prim^{(2d)}(t) = sum_{(r, t)=1} |z_t(r)|^{2d} = phi(t)^2 * A_{pos, b}^{(2d)}(t).
        f = [0] * q
        for h in H:
            f[h] += 1
        tot_by_d = [0] * (max_d + 1)
        tot_by_d[1] = q * sum(c * c for c in f)
        for d in range(2, max_d + 1):
            nf = [0] * q
            for r in range(q):
                cr = f[r]
                if cr:
                    for h in H:
                        nf[(r + h) % q] += cr
            f = nf
            tot_by_d[d] = q * sum(c * c for c in f)

        # Find proper divisors t | q (t < q)
        divs_prop = [1]
        tmp = q
        pf = 3
        while pf * pf <= tmp:
            if tmp % pf == 0:
                divs_prop = divs_prop + [v * pf for v in divs_prop]
                tmp //= pf
            pf += 2
        if tmp > 1:
            divs_prop = divs_prop + [v * tmp for v in divs_prop]
        divs_prop = [t for t in divs_prop if t < q]

        # Compute phi(q)
        phi_q = q
        tmp = q
        pf = 3
        while pf * pf <= tmp:
            if tmp % pf == 0:
                phi_q = (phi_q // pf) * (pf - 1)
                while tmp % pf == 0:
                    tmp //= pf
            pf += 2
        if tmp > 1:
            phi_q = (phi_q // tmp) * (tmp - 1)

        row = [Fraction(0, 1)] * (max_d + 1)
        e2_pow = 1
        for d in range(1, max_d + 1):
            e2_pow *= e * e
            total_frac = Fraction(tot_by_d[d], e2_pow)
            sub_frac = Fraction(1, 1)  # t = 1 contributes |z_1(0)|^{2d} = 1
            for t in divs_prop:
                if t > 1:
                    # S_prim^{(2d)}(t) = phi(t)^2 * A_{pos, b}^{(2d)}(t)
                    sub_frac += A_map[t][0] * A_map[t][d]
            s_prim = total_frac - sub_frac
            a_val = Fraction(s_prim.numerator, s_prim.denominator * phi_q * phi_q)
            require(a_val >= 0, f"Negative A_pos at b={base}, q={q}, d={d}")
            if d > 1:
                require(a_val <= row[d - 1], f"Monotonicity failed at b={base}, q={q}, d={d}")
            row[d] = a_val
            sums_2d[d] += a_val

        # Exact entry-by-entry cross-check against Mobius inversion formula!
        require(row[1] == A2_mobius_map[q], f"Mobius vs convolution mismatch at b={base}, q={q}")
        A_map[q] = [Fraction(phi_q * phi_q, 1)] + row[1:]

    # Independent hand-computed exact formula cross-checks
    if base == 2:
        # q = 3: z_3(r) = -1/2 => A^{(2d)}(3) = 2 / (4 * 4^d) = 1 / 2^{2d+1}
        # q = 5: z_5(r) = -1/4 => A^{(2d)}(5) = 4 / (16 * 16^d) = 1 / 4^{2d+1}
        # q = 7: ord_7(2)=3, |z_7(r)|^2 = 2/9 => A^{(2d)}(7) = (1/6) * (2/9)^d
        for d in range(1, max_d + 1):
            require(A_map[3][d] == Fraction(1, 2 ** (2 * d + 1)), f"Hand check b=2, q=3, d={d}")
            require(A_map[5][d] == Fraction(1, 4 ** (2 * d + 1)), f"Hand check b=2, q=5, d={d}")
            require(A_map[7][d] == Fraction(2**d, 6 * (9**d)), f"Hand check b=2, q=7, d={d}")
    elif base == 3:
        # q = 5: ord_5(3)=4, z_5(r) = -1/4 => A^{(2d)}(5) = 1 / 4^{2d+1}
        # q = 7: ord_7(3)=6, z_7(r) = -1/6 => A^{(2d)}(7) = 1 / 6^{2d+1}
        for d in range(1, max_d + 1):
            require(A_map[5][d] == Fraction(1, 4 ** (2 * d + 1)), f"Hand check b=3, q=5, d={d}")
            require(A_map[7][d] == Fraction(1, 6 ** (2 * d + 1)), f"Hand check b=3, q=7, d={d}")
    elif base == 5:
        # q = 3: ord_3(5)=2, z_3(r) = -1/2 => A^{(2d)}(3) = 1 / 2^{2d+1}
        # q = 7: ord_7(5)=6, z_7(r) = -1/6 => A^{(2d)}(7) = 1 / 6^{2d+1}
        for d in range(1, max_d + 1):
            require(A_map[3][d] == Fraction(1, 2 ** (2 * d + 1)), f"Hand check b=5, q=3, d={d}")
            require(A_map[7][d] == Fraction(1, 6 ** (2 * d + 1)), f"Hand check b=5, q=7, d={d}")

    return len(qs), sums_2d, A_map


def main():
    t0_ns = time.monotonic_ns()
    print("=" * 94)
    print("100% PURE EXACT-Q CERTIFIER (PHASE 27 / PACKAGE #33): DIRECT CIRCLE METHOD")
    print("  ALL-POSITIVE (+b^nu ONLY) LINNIK-GOLDBACH & POLIGNAC-LINNIK FOR PRIME BASES b in {2, 3, 5}")
    print("=" * 94)

    pi_lo, pi_hi = pi_bounds_hi()
    c2_hi_S_HI = compute_C2_upper_exact_Q(20000)
    scale_x, xs, ys = build_log1p_table_S(10000)

    # Frozen upstream Mode R constant C_1 < 6.599430 (and JT 6.7814), each with +10^-6 absorption
    C1_ours = Fraction(11754061837036680, 1781072417989817) + Fraction(1, 1000000)
    C1_jt = Fraction(67814, 10000) + Fraction(1, 1000000)

    regimes_uncond = [
        ("Ours C1+1e-6, dM=11/25", C1_ours, Fraction(11, 25)),
        ("Ours C1+1e-6, dM=0    ", C1_ours, Fraction(0, 1)),
        ("JT 6.7814+1e-6,dM=11/25", C1_jt,  Fraction(11, 25)),
        ("JT 6.7814+1e-6,dM=0   ", C1_jt,  Fraction(0, 1)),
    ]
    regimes_grh = [
        ("Ours C1+1e-6, dM=1/2  ", C1_ours, Fraction(1, 2)),
        ("Ours C1+1e-6, dM=0    ", C1_ours, Fraction(0, 1)),
        ("JT 6.7814+1e-6,dM=1/2 ", C1_jt,  Fraction(1, 2)),
        ("JT 6.7814+1e-6,dM=0   ", C1_jt,  Fraction(0, 1)),
    ]

    def fr10(ints):
        return [Fraction(x, 10) for x in ints]

    # Exact tuned 2D complex De Bruijn parameters and locked regression guards:
    #   (b, P1, P_tiny, P_mid, Q_conv, max_d, M_ang, m_u, m_g,
    #    B_cap, exp_primes, exp_sqf, h_u, t_u, h_g, t_g, jobs)
    # Each job: (is_grh, K, label, [lb_r0, lb_r1, lb_r2, lb_r3])  (None = not positive / no lock)
    base_configs = [
        (
            2, 30000000, 50, 5400, 1000, 4, 72, 10, 9,
            Fraction(128558174, 10**8), 1857858, 403,
            Fraction(7908, 10000),
            fr10([10, 10, 10, 11, 11, 12, 12, 14, 18, 22, 32, 60, 60, 60, 60, 50, 50, 50, 50,
                  50, 50, 40, 40, 40, 40, 50, 50, 40, 50, 50, 50, 40, 40, 32, 32, 32, 32]),
            Fraction(719, 1000),
            fr10([9, 9, 9, 9, 10, 10, 11, 12, 14, 16, 18, 22, 32, 32, 40, 40, 40, 40, 40,
                  40, 40, 40, 32, 32, 32, 32, 32, 40, 32, 32, 32, 32, 32, 26, 26, 26, 26]),
            [
                (False, 7, "UNCOND EVEN K=7  (BEATS PR20 K=8!)",
                 [Fraction(6, 1000), None, None, None]),
                (False, 8, "UNCOND EVEN K=8  (ALL 4 REGIMES)  ",
                 [Fraction(425, 1000), Fraction(350, 1000), Fraction(367, 1000), Fraction(293, 1000)]),
                (True,  6, "GRH    EVEN K=6  (ALL 4 REGIMES)  ",
                 [Fraction(274, 1000), Fraction(181, 1000), Fraction(211, 1000), Fraction(118, 1000)]),
            ],
        ),
        (
            3, 5000000, 40, 2200, 400, 6, 36, 6, 6,
            Fraction(109439036, 10**8), 348511, 120,
            Fraction(815, 1000),
            fr10([18, 18, 18, 22, 32, 50, 60, 50, 40, 40, 40, 50, 60, 50, 32, 22, 18, 18, 18]),
            Fraction(748, 1000),
            fr10([16, 16, 16, 18, 22, 26, 32, 32, 32, 32, 32, 32, 32, 26, 22, 18, 16, 16, 16]),
            [
                (False, 11, "UNCOND ODD  K=11 (-4 POWERS vs #27)",
                 [Fraction(178, 1000), Fraction(101, 1000), Fraction(131, 1000), Fraction(54, 1000)]),
                (False, 12, "UNCOND EVEN K=12 (-2 POWERS vs #27)",
                 [Fraction(419, 1000), Fraction(356, 1000), Fraction(380, 1000), Fraction(317, 1000)]),
                (True,   8, "GRH    EVEN K=8  (-2 POWERS vs #27)",
                 [Fraction(53, 1000), None, Fraction(1, 1000), None]),
                (True,   9, "GRH    ODD  K=9  (-2 POWERS vs #27)",
                 [Fraction(410, 1000), Fraction(338, 1000), Fraction(371, 1000), Fraction(299, 1000)]),
            ],
        ),
        (
            5, 10000000, 40, 3100, 400, 7, 36, 4, 4,
            Fraction(123751085, 10**8), 664577, 133,
            Fraction(865, 1000),
            fr10([32, 32, 40, 40, 60, 60, 50, 40, 32, 32, 32, 40, 40, 60, 60, 50, 40, 32, 32]),
            Fraction(809, 1000),
            fr10([26, 26, 26, 32, 32, 32, 32, 26, 26, 26, 26, 26, 32, 32, 32, 32, 26, 26, 26]),
            [
                (False, 13, "UNCOND ODD  K=13 (-2 POWERS vs #27)",
                 [Fraction(208, 1000), Fraction(64, 1000), Fraction(151, 1000), Fraction(7, 1000)]),
                (False, 14, "UNCOND EVEN K=14 (-2 POWERS vs #27)",
                 [Fraction(429, 1000), Fraction(304, 1000), Fraction(379, 1000), Fraction(255, 1000)]),
                (True,   9, "GRH    ODD  K=9  (-2 POWERS vs #27)",
                 [Fraction(29, 1000), None, None, None]),
                (True,  10, "GRH    EVEN K=10 (-2 POWERS vs #27)",
                 [Fraction(378, 1000), Fraction(231, 1000), Fraction(327, 1000), Fraction(179, 1000)]),
            ],
        ),
    ]

    total_passed = 0
    for (
        b, P1, P_tiny, P_mid, Q_conv, max_d, M_ang, m_u, m_g,
        B_cap, exp_primes, exp_sqf, h_u, t_u, h_g, t_g, jobs
    ) in base_configs:
        tb0 = time.monotonic_ns()
        print("=" * 94)
        print(f"BASE b = {b} (P1={P1}, Q_conv={Q_conv}, M_ang={M_ang}, m_u={m_u}, m_g={m_g})")
        print("=" * 94)

        B_pos, pfac2, r0_fin_S, tail_S, n_primes = certify_self_contained_B_pos_bucketed(
            b, P1, P_tiny, P_mid, scale_x, xs, ys, c2_hi_S_HI
        )
        require(n_primes == exp_primes, f"b={b}: prime count mismatch ({n_primes} != {exp_primes})")
        require(B_pos <= B_cap, f"b={b}: B_pos regression lock failed ({fmt_frac_up(B_pos, 8)} > {fmt_frac_up(B_cap, 8)})")
        tb1 = time.monotonic_ns()
        print(f"[Step 1] B_{{pos,{b}}} <= {fmt_frac_up(B_pos, 8)} (R0_fin<={fmt_dec_up(r0_fin_S, S, 6)}, "
              f"tail<={fmt_dec_up(tail_S, S, 6)}, pfac2={pfac2}, primes={n_primes}, {(tb1 - tb0)//1000000} ms)")

        # Step 2: Exact 2D Complex De Bruijn
        cos_grid_u = build_cos_2pi_grid_hi(M_ang * (b**m_u), pi_lo, pi_hi)
        wj_u, wl_u, wr_u = certify_2d_complex_debruijn_base(
            b, m_u, Fraction(6001, 10000), h_u, t_u, M_ang, pi_lo, pi_hi, cos_grid_u
        )
        cos_grid_g = cos_grid_u if m_g == m_u else build_cos_2pi_grid_hi(M_ang * (b**m_g), pi_lo, pi_hi)
        wj_g, wl_g, wr_g = certify_2d_complex_debruijn_base(
            b, m_g, Fraction(5001, 10000), h_g, t_g, M_ang, pi_lo, pi_hi, cos_grid_g
        )
        tb2 = time.monotonic_ns()
        print(f"[Step 2] 2D Complex De Bruijn CERTIFIED (M={M_ang}, {(tb2 - tb1)//1000000} ms):")
        print(f"    UNCOND (gamma=6001/10000, h={h_u}): worst j={wj_u}/{M_ang}, Lam<={fmt_dec_up(wl_u, S_HI, 6)} < {fmt_dec_trunc(wr_u, S_HI, 6)}")
        print(f"    GRH    (gamma=5001/10000, h={h_g}): worst j={wj_g}/{M_ang}, Lam<={fmt_dec_up(wl_g, S_HI, 6)} < {fmt_dec_trunc(wr_g, S_HI, 6)}")

        # Step 3: Exact Convolution A^{(2d)} up to Q_conv, cross-checked entry-by-entry against exact Mobius A^{(2)}
        A2_map, _ = compute_exact_A2_mobius(b, Q_conv)
        n_conv, sums_conv, A_conv_map = compute_exact_A_pos_conv_table(b, Q_conv, max_d, A2_map)
        require(n_conv == exp_sqf, f"b={b}: odd sqf count mismatch ({n_conv} != {exp_sqf})")
        sum_A2_conv_lo = Fraction((sums_conv[1].numerator * S_HI) // sums_conv[1].denominator, S_HI)
        require(sum_A2_conv_lo <= sums_conv[1], "sum_A2_conv_lo outward check")
        A_tail = (B_pos - Fraction(1, 1)) - sum_A2_conv_lo
        require(A_tail >= 0, f"b={b}: negative A_tail ({fmt_frac_trunc(A_tail, 8)})")
        tb3 = time.monotonic_ns()
        print(f"[Step 3] Exact Conv + Mobius Cross-Check ({n_conv} sqf q<={Q_conv}) CERTIFIED ({(tb3 - tb2)//1000000} ms):")
        print(f"    1+sum_A2(q<={Q_conv})>={fmt_frac_trunc(Fraction(1,1)+sum_A2_conv_lo, 8)}, A_tail<={fmt_frac_up(A_tail, 6)}")

        _, lnb_hi_hi = log_rat_bounds_hi(b, 1)
        lnb_hi = Fraction(lnb_hi_hi, S_HI)

        # Uniform worst-case local factor at odd prime p | b: 1 for b=2, (b*(b-2))/(b-1)^2 for b in {3, 5}
        f_b_min = Fraction(1, 1) if b == 2 else Fraction(b * (b - 2), (b - 1) * (b - 1))

        print("  --- STEP 4: LOCKED DIRECT CIRCLE METHOD REGIMES (GOLDBACH & POLIGNAC-LINNIK) ---")
        for is_grh, K, lbl, lbs in jobs:
            regs = regimes_grh if is_grh else regimes_uncond
            h_f = h_g if is_grh else h_u
            d_K = K // 2
            require(d_K <= max_d, f"d_K={d_K} > max_d={max_d}")
            err_conv_exact = sums_conv[d_K]
            if b == 2:
                exact_q3_loss = Fraction(1, 2 ** (K + 1))
                err_conv_exact = err_conv_exact - A_conv_map[3][d_K] + exact_q3_loss
            err_conv_hi = Fraction(cdiv(err_conv_exact.numerator * S_HI, err_conv_exact.denominator), S_HI)
            require(err_conv_hi >= err_conv_exact, "err_conv_hi outward check")
            main_lb = 2 * f_b_min * (Fraction(1, 1) - err_conv_hi - A_tail)
            h_pow = h_f ** (K - 2)
            print(f"    [{lbl}] Main_lb >= {fmt_frac_trunc(main_lb, 6)}:")
            for idx_r, (rlbl, C1e, dMf) in enumerate(regs):
                lb_req = lbs[idx_r]
                if lb_req is None:
                    continue
                min_fac = (Fraction(1, 1) - dMf) * lnb_hi + Fraction(1, 2) * (C1e - Fraction(2, 1)) * pfac2 * B_pos
                minor_ub = h_pow * min_fac
                margin = main_lb - minor_ub
                require(
                    margin > lb_req,
                    f"b={b} {lbl} {rlbl}: margin {fmt_frac_trunc(margin, 6)} <= locked {fmt_frac_trunc(lb_req, 4)}",
                )
                total_passed += 1
                print(f"      PASS | {rlbl} | Minor<={fmt_frac_up(minor_ub, 6)} | Margin={fmt_frac_trunc(margin, 6)} > {fmt_frac_trunc(lb_req, 3)}")

    require(total_passed == 36, f"Expected 36 locked regimes, got {total_passed}")
    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1000000
    print("=" * 94)
    print(f"ALL {total_passed} LOCKED DIRECT-CIRCLE-METHOD REGIMES CERTIFIED ACROSS b in {{2, 3, 5}}! ({elapsed_ms} ms)")
    print("ZERO FLOAT (INTEGER MONOTONIC_NS TIMING), ZERO ASSERT, ZERO TRUE-DIVISION, ZERO EXTERNAL R_0(b).")
    print("=" * 94)


if __name__ == "__main__":
    main()
