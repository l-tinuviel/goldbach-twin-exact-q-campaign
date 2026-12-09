"""
100% Pure Exact-Q Certifier for Phase 28 / Package #34:
  Direct Circle Method Classical All-Positive-Sign (+b^nu_j ONLY)
  Linnik-Goldbach & Polignac-Linnik Across All Six Remaining Bases
  b in {4, 6, 7, 8, 9, 10} (Unconditional and GRH; Uniform Fixed-K and
  Mod-p_0 Boosted p_0 | (M_0 - K) with Shift-Averaging Coverage).

Pure exact-Q software guarantees:
  * ZERO float literals, ZERO `float` name references, ZERO `assert`, ZERO `/` (ast.Div).
  * Stdlib only (`bisect`, `fractions`, `math`, `time`), integer `time.monotonic_ns()` timing.
  * ZERO external R_0(b) citations: self-contained bucket-telescoped exact-Q ceilings on
    B_{pos, b}^{red} and B_{pos, b} (equal to (p_0 / (p_0 - 1)) * B_{pos, b}^{red} for p_0 > 1,
    and B_{pos, b}^{red} for p_0 = 1 at b = 9) via exact analytic factorization of odd primes
    p | b and p_0 | (b - 1).
  * Exact outward 2D complex De Bruijn certificates (M_ang in {36, 48}, Collatz-Wielandt).
  * Exact rational additive cyclic convolution + Parseval on Z/qZ for all odd squarefree
    3 <= q <= Q_conv with gcd(q, b * p_0) = 1, cross-checked entry-by-entry against exact
    Mobius inversion A_{pos, b}^{(2)}(q) AND seven selected hand-computed closed-form checks
    across all six bases.
"""

import bisect
from fractions import Fraction
import math
import time

# High-precision integer scales (zero floating point anywhere)
S = 10**12
S_HI = 10**18
V_SCALE = 10**36


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CERTIFICATION FAILURE: {msg}")


def cdiv(a, b):
    """Exact integer ceiling division ceil(a / b) for integer b > 0."""
    require(b > 0, "cdiv requires positive denominator")
    return -((-a) // b)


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

def atan_inv_bounds_hi(m):
    """Outward integer bounds (lo, hi) at scale S_HI for arctan(1 / m), m >= 2."""
    require(m >= 2, "atan_inv_bounds_hi requires m >= 2")
    G = 10**6
    S_work = S_HI * G
    m2 = m * m
    lo = 0
    hi = 0
    p_lo = S_work // m
    p_hi = cdiv(S_work, m)
    k = 0
    while True:
        denom = 2 * k + 1
        t_lo = p_lo // denom
        t_hi = cdiv(p_hi, denom)
        if k % 2 == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
        if t_lo == 0:
            if k % 2 == 0:
                lo -= 1
            else:
                hi += 1
            break
        p_lo = p_lo // m2
        p_hi = cdiv(p_hi, m2)
        k += 1
    return lo // G, cdiv(hi, G)


def pi_bounds_hi():
    """Outward integer bounds (pi_lo, pi_hi) at scale S_HI via Machin's identity."""
    a5_lo, a5_hi = atan_inv_bounds_hi(5)
    a239_lo, a239_hi = atan_inv_bounds_hi(239)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi_hi = 16 * a5_hi - 4 * a239_lo
    require(3141592653589793000 < pi_lo < pi_hi < 3141592653589794000, "pi bounds sanity failed")
    return pi_lo, pi_hi


def _log_near1_bounds_hi(a, b):
    """
    Outward integer bounds (lo, hi) at scale S_HI for log(a / b) with 1 <= a / b <= 2,
    using log((1 + u) / (1 - u)) = 2 * sum_{k>=0} u^{2k+1} / (2k + 1), u = (a - b) / (a + b) <= 1/3.
    """
    require(b > 0 and b <= a <= 2 * b, "_log_near1_bounds_hi requires 1 <= a/b <= 2")
    if a == b:
        return 0, 0
    G = 10**6
    S_work = S_HI * G
    u_num = a - b
    u_den = a + b
    u2_num = u_num * u_num
    u2_den = u_den * u_den
    p_lo = (2 * S_work * u_num) // u_den
    p_hi = cdiv(2 * S_work * u_num, u_den)
    lo = 0
    hi = 0
    k = 0
    while True:
        denom = 2 * k + 1
        lo += p_lo // denom
        hi += cdiv(p_hi, denom)
        rem_num = p_hi * u2_num
        rem_den = denom * (u2_den - u2_num)
        if rem_num <= rem_den:
            hi += cdiv(rem_num, rem_den)
            break
        p_lo = (p_lo * u2_num) // u2_den
        p_hi = cdiv(p_hi * u2_num, u2_den)
        k += 1
    return lo // G, cdiv(hi, G)


_LN2_HI_CACHE = None


def log_rat_bounds_hi(num, den):
    """Outward integer bounds (lo, hi) at scale S_HI for log(num / den), num >= den > 0."""
    global _LN2_HI_CACHE
    require(den > 0 and num >= den, "log_rat_bounds_hi requires num >= den > 0")
    if _LN2_HI_CACHE is None:
        _LN2_HI_CACHE = _log_near1_bounds_hi(2, 1)
    ln2_lo, ln2_hi = _LN2_HI_CACHE
    k = 0
    d = den
    while d * 2 <= num:
        d *= 2
        k += 1
    r_lo, r_hi = _log_near1_bounds_hi(num, d)
    return k * ln2_lo + r_lo, k * ln2_hi + r_hi


def log_rat_bounds_S(num, den):
    """Outward integer bounds (lo, hi) at scale S = 10^12 for log(num / den), num >= den > 0."""
    lo_hi, hi_hi = log_rat_bounds_hi(num, den)
    ratio = S_HI // S
    return lo_hi // ratio, cdiv(hi_hi, ratio)


def exp_pos_bounds_hi(num, den):
    """Outward integer bounds (lo, hi) at scale S_HI for exp(num / den) with num >= 0, den > 0."""
    require(den > 0 and num >= 0, "exp_pos_bounds_hi requires num >= 0, den > 0")
    if num == 0:
        return S_HI, S_HI
    G = 10**6
    S_work = S_HI * G
    m = 0
    while num > (den << m):
        m += 1
    den_m = den << m
    t_lo = S_work
    t_hi = S_work
    lo = S_work
    hi = S_work
    k = 1
    while True:
        t_lo = (t_lo * num) // (den_m * k)
        t_hi = cdiv(t_hi * num, den_m * k)
        lo += t_lo
        hi += t_hi
        if t_hi <= 1 and k >= 4:
            hi += cdiv(t_hi * (k + 1), k)
            break
        k += 1
    lo_s = lo // G
    hi_s = cdiv(hi, G)
    for _ in range(m):
        lo_s = (lo_s * lo_s) // S_HI
        hi_s = cdiv(hi_s * hi_s, S_HI)
    return lo_s, hi_s


def exp_signed_bounds_hi(num, den):
    """Outward integer bounds (lo, hi) at scale S_HI for exp(num / den) for any integer num, den > 0."""
    require(den > 0, "exp_signed_bounds_hi requires den > 0")
    if num >= 0:
        return exp_pos_bounds_hi(num, den)
    pos_lo, pos_hi = exp_pos_bounds_hi(-num, den)
    return (S_HI * S_HI) // pos_hi, cdiv(S_HI * S_HI, pos_lo)


def exp_small_hi_S(x_S):
    """Outward upper bound at scale S = 10^12 for exp(x_S / S) with 0 <= x_S < S."""
    require(0 <= x_S < S, "exp_small_hi_S requires 0 <= x_S < S")
    if x_S == 0:
        return S
    t = S
    acc = S
    for k in range(1, 30):
        t = cdiv(t * x_S, k * S)
        acc += t
        if t <= 1:
            acc += 2
            break
    return acc


def cos_first_quad_bounds_hi(x_lo, x_hi):
    """
    Outward integer bounds (lo, hi) at scale S_HI for cos(x) given 0 <= x_lo <= x_hi <= pi/2 * S_HI.
    Since cos is decreasing on [0, pi/2], cos(x_hi) <= cos(x) <= cos(x_lo).
    """
    require(0 <= x_lo <= x_hi <= 1570796326794896620, "cos_first_quad_bounds_hi domain violation")
    G = 10**6
    S_work = S_HI * G

    def _cos_point(x_s):
        if x_s == 0:
            return S_HI, S_HI
        x2_lo = (x_s * x_s) // S_HI
        x2_hi = cdiv(x_s * x_s, S_HI)
        lo = S_work
        hi = S_work
        t_lo = S_work
        t_hi = S_work
        k = 1
        while True:
            denom = (2 * k - 1) * (2 * k) * S_HI
            t_lo = (t_lo * x2_lo) // denom
            t_hi = cdiv(t_hi * x2_hi, denom)
            if k % 2 == 1:
                lo -= t_hi
                hi -= t_lo
            else:
                lo += t_lo
                hi += t_hi
            if t_hi <= 1 and k >= 8:
                if k % 2 == 1:
                    hi += 2
                else:
                    lo -= 2
                break
            k += 1
        return max(0, lo // G), min(S_HI, cdiv(hi, G))

    c_lo, _ = _cos_point(x_hi)
    _, c_hi = _cos_point(x_lo)
    return c_lo, c_hi


def cos_2pi_rat_bounds_hi(a, q, pi_lo, pi_hi):
    """Outward integer bounds (lo, hi) at scale S_HI for cos(2 * pi * a / q)."""
    require(q > 0, "cos_2pi_rat_bounds_hi requires q > 0")
    r = a % q
    if r == 0:
        return S_HI, S_HI
    if 2 * r == q:
        return -S_HI, -S_HI
    if 4 * r == q or 4 * r == 3 * q:
        return 0, 0
    if 2 * r > q:
        r = q - r
    if 4 * r < q:
        x_lo = (2 * r * pi_lo) // q
        x_hi = cdiv(2 * r * pi_hi, q)
        return cos_first_quad_bounds_hi(x_lo, x_hi)
    r2 = q - 2 * r
    x_lo = (r2 * pi_lo) // q
    x_hi = cdiv(r2 * pi_hi, q)
    c_lo, c_hi = cos_first_quad_bounds_hi(x_lo, x_hi)
    return -c_hi, -c_lo


def build_cos_2pi_grid_hi(Q_grid, pi_lo, pi_hi):
    """
    Build upper-bound table cos_hi[r] >= cos(2 * pi * r / Q_grid) at scale S_HI
    for 0 <= r < Q_grid, exploiting 4-fold quadrant symmetry (requires 4 | Q_grid).
    """
    require(Q_grid > 0 and Q_grid % 4 == 0, "build_cos_2pi_grid_hi requires 4 | Q_grid")
    q4 = Q_grid // 4
    q2 = Q_grid // 2
    grid = [0] * Q_grid
    grid[0] = S_HI
    grid[q4] = 0
    grid[q2] = -S_HI
    grid[3 * q4] = 0
    for r in range(1, q4):
        x_lo = (2 * r * pi_lo) // Q_grid
        x_hi = cdiv(2 * r * pi_hi, Q_grid)
        c_lo, c_hi = cos_first_quad_bounds_hi(x_lo, x_hi)
        grid[r] = c_hi
        grid[Q_grid - r] = c_hi
        grid[q2 - r] = -c_lo
        grid[q2 + r] = -c_lo
    return grid


def pow_eighth_lo_S(a, b, k):
    """Exact integer lower bound at scale S for (a / b)^(k / 8), a >= b > 0, k in {1..7}."""
    require(a >= b > 0 and 1 <= k <= 7, "pow_eighth_lo_S domain error")
    if k == 4:
        return isqrt_floor((a * S * S) // b)
    if k == 2:
        r2 = isqrt_floor((a * S * S * S * S) // b)
        return isqrt_floor(r2)
    if k == 6:
        r2 = isqrt_floor((a * S * S * S * S) // b)
        r4 = isqrt_floor(r2)
        return (r4 * r4 * r4) // (S * S)
    r2 = isqrt_floor((a * (S**8)) // b)
    r4 = isqrt_floor(r2)
    r8 = isqrt_floor(r4)
    val = S
    for _ in range(k):
        val = (val * r8) // S
    return val


def pow_eighth_hi_S(a, b, k):
    """Exact integer upper bound at scale S for (a / b)^(k / 8), a >= b > 0, k in {1..7}."""
    require(a >= b > 0 and 1 <= k <= 7, "pow_eighth_hi_S domain error")
    if k == 4:
        return isqrt_ceil(cdiv(a * S * S, b))
    if k == 2:
        r2 = isqrt_ceil(cdiv(a * (S**4), b))
        return isqrt_ceil(r2)
    if k == 6:
        r2 = isqrt_ceil(cdiv(a * (S**4), b))
        r4 = isqrt_ceil(r2)
        return cdiv(r4 * r4 * r4, S * S)
    r2 = isqrt_ceil(cdiv(a * (S**8), b))
    r4 = isqrt_ceil(r2)
    r8 = isqrt_ceil(r4)
    val = S
    for _ in range(k):
        val = cdiv(val * r8, S)
    return val


# ============================================================================
# STEP 1: SELF-CONTAINED EXACT-Q B_{pos, b}^{red} & B_{pos, b} (BUCKET TELESCOPING)
# ============================================================================

def compute_C2_upper_exact_Q(P_lim=20000):
    """Rigorous exact-Q upper bound on the twin prime constant C_2 at scale S_HI."""
    sieve = [1] * (P_lim + 1)
    sieve[0] = sieve[1] = 0
    for p in range(2, isqrt_floor(P_lim) + 1):
        if sieve[p]:
            for m in range(p * p, P_lim + 1, p):
                sieve[m] = 0
    c2_hi = S_HI
    for p in range(3, P_lim + 1, 2):
        if sieve[p]:
            pm1 = p - 1
            c2_hi = cdiv(c2_hi * (pm1 * pm1 - 1), pm1 * pm1)
    require(660161800000000000 < c2_hi < 660170000000000000, "C2 upper bound sanity failed")
    return c2_hi


def build_log1p_table_S(n_pts=10000):
    """Exact monotone upward table for log(1 + x) on [0, 1] at scale S = 10^12."""
    xs = list(range(n_pts + 1))
    ys = [0] * (n_pts + 1)
    for i in range(1, n_pts + 1):
        _, hi_s = log_rat_bounds_S(n_pts + i, n_pts)
        ys[i] = hi_s
    return n_pts, xs, ys


def lookup_log1p_hi_S(num, den, scale_x, xs, ys):
    """Outward upper bound at scale S for log(1 + num / den) with num >= 0, den > 0."""
    if num <= 0:
        return 0
    if num <= den:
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


def build_verified_prime_orders_reduced(spf, P1, base, excl_mod):
    """
    Exact minimal multiplicative orders ord_p(base) for all odd primes p <= P1
    coprime to excl_mod (where excl_mod = base * p_0 excludes both odd primes p | b and p_0 | (b - 1)).
    """
    M_half = (P1 - 1) // 2
    ord_p_all = {}
    for i in range(1, M_half + 1):
        if spf[i] == 0:
            p = 2 * i + 1
            if excl_mod % p == 0:
                continue
            m = p - 1
            e = m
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
            require(pow(base, e, p) == 1, f"ord verify pow != 1 at b={base}, p={p}")
            for q in primes_m:
                if e % q == 0:
                    require(pow(base, e // q, p) != 1, f"ord not minimal at b={base}, p={p}, q={q}")
            require(e >= 2, f"Expected reduced ord_p({base}) >= 2 at p={p}, got {e}")
            ord_p_all[p] = e
    return ord_p_all


def count_mod6(a, b, r):
    """Exact count of integers m in [a, b] with m == r (mod 6)."""
    if a > b:
        return 0
    return (b - r) // 6 - (a - 1 - r) // 6


def certify_self_contained_B_pos_reduced_bucketed(
    base, p_b_odd, p0, P1, P_tiny, P_mid, scale_x, xs, ys, c2_hi_S_HI
):
    """
    Completely self-contained exact-Q upper bound on the reduced series:
      R_0^{(b), red} = sum_{q >= 1 odd sqf, gcd(q, b * p_0) = 1} 1 / (phi_2(q) * ord_q(b))
    and the exact identities:
      B_{pos, b}^{red} = prod_{p | b(b-1), p > 2} ((p - 1)^2 / (p * (p - 2))) * C_2 * R_0^{(b), red}
                       = 1 + sum_{q >= 3 odd sqf, gcd(q, b * p_0) = 1} A_{pos, b}^{(2)}(q),
      B_{pos, b}       = (p_0 / (p_0 - 1)) * B_{pos, b}^{red}   (or B_{pos, b}^{red} if p_0 == 1),
    using exact monotone right-endpoint bucket telescoping on (M_lim, P_1].
    """
    require(base in (4, 6, 7, 8, 9, 10) and P1 >= 2000000, "Invalid base or P1")
    require(P_mid * P_mid < P1, "P_mid^2 < P1 required for exact d_2 >= 2 exclusion")
    if p_b_odd > 1:
        require(base % p_b_odd == 0 and p_b_odd % 2 == 1, "Invalid p_b_odd")
    if p0 > 1:
        require((base - 1) % p0 == 0 and p0 % 2 == 1, "Invalid p0")

    excl_mod = base * p0
    spf = build_odd_spf(P1)
    ord_p_all = build_verified_prime_orders_reduced(spf, P1, base, excl_mod)
    M_half = (P1 - 1) // 2

    # Outward upper enclosure (at scale S = 10^12) of the finite sum over all odd sqf q <= P1 coprime to b * p_0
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
            if excl_mod % q == 0:
                continue
            o = ord_p_all[q]
            ph = q - 2
        else:
            if excl_mod % p == 0:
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
    expected_min_ord = 3 if base == 7 else 2
    require(min_d_ord == expected_min_ord, f"Expected reduced min_d_ord == {expected_min_ord} for b={base}, got {min_d_ord}")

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

    # Outward upper suffix sums for d_2 >= 2 (enclosing M(m) - 1 for m >= min_d_ord)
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
        for j in range(i):
            p1 = mid_ps[j]
            o1 = ord_p_all[p1]
            L12 = (o1 // gcd(o1, o2)) * o2
            if L12 <= M_lim:
                m_val = M_small[L12]
                tail_ge2 = tail_small_ge2[L12]
            else:
                bi = bisect.bisect_left(bk_his, L12)
                m_val = M_bk[bi]
                tail_ge2 = tail_bk_ge2[bi]
            b_rem = cdiv(m_val - S, L12) + tail_ge2 if (L12 >= min_d_ord and m_val > S) else tail_ge2
            p2b_S += cdiv(b_rem, (p1 - 2) * (p2 - 2))

    # Piece 3 (primes P_mid < p <= P_1)
    p3_S = 0
    F3_s = 0
    for m in range(1, M_lim + 1):
        g = g3_small[m]
        if g > 0:
            p3_S += cdiv(M_small[m] * g, m * S)
        if F3_s > 0:
            p3_S += cdiv(M_small[m] * F3_s, m * (m + 1) * S)
        F3_s += g
    for bi, (blo, bhi) in enumerate(buckets):
        g = g3_bk[bi]
        F3_after = F3_s + g
        if g > 0:
            p3_S += cdiv(M_bk[bi] * g, blo * S)
        if F3_after > 0:
            p3_S += cdiv(M_bk[bi] * F3_after * (bhi + 1 - blo), blo * (bhi + 1) * S)
        F3_s = F3_after
    p3_S += cdiv(F3_s * tail_const_S, S)

    # Piece 4 (primes p > P_1) via exact bucket telescoping + Phi_m(b) divisor bounds
    p4_S = 0
    F4_s = 0
    for m in range(1, M_lim + 1):
        if m % 2 == 0:
            em_num, em_den, step_m = m + 2, 2, m
        elif m % 3 == 0:
            em_num, em_den, step_m = 2 * m + 3, 3, 2 * m
        else:
            em_num, em_den, step_m = m, 1, 2 * m
        r_cap = (em_num * lnb_hi_S) // (em_den * lnP1_lo_S)
        g_s = 0
        if r_cap > 0:
            a0 = (P1 - 1) if (P1 - 1) >= (step_m - 1) else (step_m - 1)
            b1 = cdiv(r_cap * S, a0)
            ln_term = lookup_log1p_hi_S((r_cap - 1) * step_m, a0, scale_x, xs, ys)
            b2 = cdiv(S, a0) + cdiv(ln_term, step_m)
            g_s = b1 if b1 <= b2 else b2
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
    r0_red_ub_S = sum_r0_S + tail_S

    # Exact Euler factors for odd primes dividing b and (b - 1):
    #   B_{pos, b}^{red} = prod_{p | b(b-1), p > 2} ((p-1)^2 / (p*(p-2))) * C_2 * R_0^{(b), red}
    #   B_{pos, b}       = (p_0 / (p_0 - 1)) * B_{pos, b}^{red}   (for p_0 > 1)
    #   pfac2(b)         = 2 * prod_{p | b, p > 2} (p / (p - 1))
    fac_num = 1
    fac_den = 1
    pfac2 = Fraction(2, 1)
    if p_b_odd > 1:
        fac_num *= (p_b_odd - 1) * (p_b_odd - 1)
        fac_den *= p_b_odd * (p_b_odd - 2)
        pfac2 = Fraction(2 * p_b_odd, p_b_odd - 1)
    if p0 > 1:
        fac_num *= (p0 - 1) * (p0 - 1)
        fac_den *= p0 * (p0 - 2)

    B_pos_red = Fraction(fac_num * c2_hi_S_HI * r0_red_ub_S, fac_den * S_HI * S)
    B_pos = B_pos_red if p0 == 1 else B_pos_red * Fraction(p0, p0 - 1)
    return B_pos_red, B_pos, pfac2, sum_r0_S, tail_S, len(ord_p_all)


# ============================================================================
# STEP 2: EXACT 2D COMPLEX DE BRUIJN CERTIFICATES (M_ang in {36, 48})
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

    cos_proj_lo, _ = cos_2pi_rat_bounds_hi(1, 2 * M_ang, pi_lo, pi_hi)
    require(cos_proj_lo > 0, "cos_proj_lo must be positive")

    lnb_lo, _ = log_rat_bounds_hi(base, 1)
    one_m_g = Fraction(1, 1) - gamma_frac
    require(one_m_g > 0, "gamma must be < 1")
    b_1mg_lo, _ = exp_pos_bounds_hi(one_m_g.numerator * lnb_lo, one_m_g.denominator * S_HI)

    worst_j = -1
    worst_lam = -1
    worst_rhs = -1
    worst_gap_ratio = None

    for j in range(M_ang // 2 + 1):
        t_frac = t_list[j]
        require(Fraction(0, 1) < t_frac <= Fraction(10, 1), f"t_frac={t_frac} out of (0, 10]")

        w_hi = [0] * N_st
        for s in range(N_st):
            idx0 = (M_ang * s - j * N_st) % Q_grid
            idx1 = (M_ang * (s + 1) - j * N_st) % Q_grid
            if idx0 == 0 or idx0 + M_ang >= Q_grid:
                cmax = S_HI
            else:
                c0 = cos_grid[idx0]
                c1 = cos_grid[idx1]
                cmax = c0 if c0 >= c1 else c1
            _, wh = exp_signed_bounds_hi(t_frac.numerator * cmax, t_frac.denominator * S_HI)
            w_hi[s] = wh

        # Damped integer power iteration to construct strictly positive Collatz-Wielandt vector v
        # (damping damps near-periodic transfer-matrix modes at rational angles j/M)
        v = [V_SCALE] * N_st
        for _ in range(70):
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
            v = [max(1, (v[s] + (vn[s] * V_SCALE) // mx) // 2) for s in range(N_st)]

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
# STEP 3: EXACT REDUCED MOBIUS A^{(2)}(q) + EXACT ADDITIVE CYCLIC CONVOLUTION
# ============================================================================

def compute_exact_A2_mobius_reduced(base, p0, Q_A2):
    """
    Exact rational A_{pos, b}^{(2)}(q) = (1 / phi(q)^2) * sum_{d | q} mu(q/d) * d / ord_d(b)
    for all odd squarefree 3 <= q <= Q_A2 with gcd(q, base * p_0) = 1.
    """
    gcd = math.gcd
    excl = base * p0
    sieve = [1] * (Q_A2 + 1)
    for p in range(3, isqrt_floor(Q_A2) + 1, 2):
        p2 = p * p
        for m in range(p2, Q_A2 + 1, p2):
            sieve[m] = 0
    qs = [q for q in range(1, Q_A2 + 1, 2) if sieve[q] and gcd(q, excl) == 1]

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


def compute_exact_A_pos_conv_table_reduced(base, p0, Q_conv, max_d, A2_mobius_map):
    """
    Exact rational A_{pos, b}^{(2d)}(q) (1 <= d <= max_d) for all odd squarefree 3 <= q <= Q_conv
    with gcd(q, base * p_0) = 1 via exact additive cyclic convolution on Z/qZ, Parseval's identity,
    and divisor-bucket subtraction. Cross-checks EVERY single q <= Q_conv against A2_mobius_map[q]
    AND seven selected independent hand-computed closed-form checks across all six bases.
    """
    gcd = math.gcd
    excl = base * p0
    sieve = [1] * (Q_conv + 1)
    for p in range(3, isqrt_floor(Q_conv) + 1, 2):
        p2 = p * p
        for m in range(p2, Q_conv + 1, p2):
            sieve[m] = 0
    qs = [q for q in range(3, Q_conv + 1, 2) if sieve[q] and gcd(q, excl) == 1]

    A_map = {}
    sums_2d = [Fraction(0, 1)] * (max_d + 1)

    for q in qs:
        H = []
        x = 1
        while True:
            H.append(x)
            x = (x * base) % q
            if x == 1:
                break
        e = len(H)
        # Exact additive cyclic convolution on Z/qZ: f_1 = indicator of H; f_{k+1} = f_k * f_1.
        # By Parseval on Z/qZ:
        #   sum_{a mod q} |z_q(a)|^{2d} = (q / e^{2d}) * sum_{r mod q} f_d(r)^2
        #                               = sum_{t | q} phi(t)^2 * A_{pos, b}^{(2d)}(t).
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
            sub_frac = Fraction(1, 1)
            for t in divs_prop:
                if t > 1:
                    sub_frac += A_map[t][0] * A_map[t][d]
            s_prim = total_frac - sub_frac
            a_val = Fraction(s_prim.numerator, s_prim.denominator * phi_q * phi_q)
            require(a_val >= 0, f"Negative A_pos at b={base}, q={q}, d={d}")
            if d > 1:
                require(a_val <= row[d - 1], f"Monotonicity failed at b={base}, q={q}, d={d}")
            row[d] = a_val
            sums_2d[d] += a_val

        require(row[1] == A2_mobius_map[q], f"Mobius vs convolution mismatch at b={base}, q={q}")
        A_map[q] = [Fraction(phi_q * phi_q, 1)] + row[1:]

    # Independent hand-computed exact formula cross-checks across all 6 bases:
    #   b = 4, q = 7: ord_7(4) = 3, H = {1, 2, 4} (quadratic residues mod 7), |z_7(r)|^2 = 2/9 => (1/6)*(2/9)^d.
    #   b = 6, q = 11: ord_11(6) = 10 (primitive root), z_11(r) = -1/10 => 1 / 10^{2d+1}.
    #   b = 7, q = 5: ord_5(7) = 4 (primitive root), z_5(r) = -1/4 => 1 / 4^{2d+1}.
    #   b = 8, q = 3: ord_3(8) = 2 (primitive root), z_3(r) = -1/2 => 1 / 2^{2d+1}.
    #   b = 8, q = 5: ord_5(8) = 4 (primitive root), z_5(r) = -1/4 => 1 / 4^{2d+1}.
    #   b = 9, q = 7: ord_7(9) = 3, H = {1, 2, 4}, |z_7(r)|^2 = 2/9 => (1/6)*(2/9)^d.
    #   b = 10, q = 7: ord_7(10) = 6 (primitive root), z_7(r) = -1/6 => 1 / 6^{2d+1}.
    for d in range(1, max_d + 1):
        if base == 4:
            require(A_map[7][d] == Fraction(2**d, 6 * (9**d)), f"Hand check b=4, q=7, d={d}")
        elif base == 6:
            require(A_map[11][d] == Fraction(1, 10 ** (2 * d + 1)), f"Hand check b=6, q=11, d={d}")
        elif base == 7:
            require(A_map[5][d] == Fraction(1, 4 ** (2 * d + 1)), f"Hand check b=7, q=5, d={d}")
        elif base == 8:
            require(A_map[3][d] == Fraction(1, 2 ** (2 * d + 1)), f"Hand check b=8, q=3, d={d}")
            require(A_map[5][d] == Fraction(1, 4 ** (2 * d + 1)), f"Hand check b=8, q=5, d={d}")
        elif base == 9:
            require(A_map[7][d] == Fraction(2**d, 6 * (9**d)), f"Hand check b=9, q=7, d={d}")
        elif base == 10:
            require(A_map[7][d] == Fraction(1, 6 ** (2 * d + 1)), f"Hand check b=10, q=7, d={d}")

    return len(qs), sums_2d, A_map


def main():
    t0_ns = time.monotonic_ns()
    print("=" * 96)
    print("100% PURE EXACT-Q CERTIFIER (PHASE 28 / PACKAGE #34): DIRECT CIRCLE METHOD")
    print("  ALL-POSITIVE (+b^nu ONLY) LINNIK-GOLDBACH & POLIGNAC-LINNIK ACROSS b in {4, 6, 7, 8, 9, 10}")
    print("=" * 96)

    pi_lo, pi_hi = pi_bounds_hi()
    c2_hi_S_HI = compute_C2_upper_exact_Q(20000)
    scale_x, xs, ys = build_log1p_table_S(10000)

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

    # Per-base configurations and locked regression guards:
    # (b, p_b_odd, p0, P1, P_tiny, P_mid, Q_conv, max_d, M_u, M_g, m_u, m_g,
    #  B_red_cap, B_pos_cap, exp_primes, exp_sqf, h_u, t_u, h_g, t_g, jobs)
    # Each job: (is_grh, is_boost, K, label, [lb_r0, lb_r1, lb_r2, lb_r3])
    #   Positive Fraction lb > 0: locks strict positive margin > lb;
    #   Fraction(0, 1): locks strict negative separation margin < 0 (Ours-exclusive vs JT);
    #   None: unchecked non-headline cell.
    base_configs = [
        (
            4, 1, 3, 5000000, 40, 2200, 400, 7, 36, 36, 5, 5,
            Fraction(124054884, 10**8), Fraction(186082325, 10**8), 348511, 120,
            Fraction(8401, 10000),
            fr10([25, 25, 30, 35, 45, 55, 55, 55, 45, 35, 30, 25, 25, 25, 30, 35, 45, 55, 55]),
            Fraction(7789, 10000),
            fr10([20, 20, 25, 25, 30, 30, 30, 30, 30, 25, 25, 20, 20, 20, 25, 25, 30, 30, 30]),
            [
                (False, False, 13, "UNCOND UNIF EVEN K=13",
                 [Fraction(71, 1000), None, Fraction(21, 1000), None]),
                (False, True,   9, "UNCOND MOD3 EVEN K=9  (ALL EVEN <=11)",
                 [Fraction(87, 1000), None, Fraction(0, 1), None]),
                (True,  False, 10, "GRH    UNIF EVEN K=10",
                 [Fraction(182, 1000), Fraction(89, 1000), Fraction(137, 1000), Fraction(43, 1000)]),
                (True,  True,   7, "GRH    MOD3 EVEN K=7  (ALL EVEN <=9) ",
                 [Fraction(141, 1000), None, Fraction(44, 1000), None]),
            ],
        ),
        (
            6, 3, 5, 5000000, 40, 2200, 400, 10, 36, 36, 4, 4,
            Fraction(112495159, 10**8), Fraction(140618948, 10**8), 348510, 99,
            Fraction(885, 1000),
            fr10([40, 40, 45, 55, 55, 45, 40, 40, 40, 45, 50, 55, 50, 40, 40, 40, 45, 50, 55]),
            Fraction(8335, 10000),
            fr10([30, 30, 35, 35, 35, 35, 30, 30, 30, 35, 35, 35, 35, 30, 30, 30, 30, 35, 35]),
            [
                (False, False, 19, "UNCOND UNIF EVEN K=19",
                 [Fraction(29, 1000), None, Fraction(0, 1), None]),
                (False, True,  17, "UNCOND MOD5 EVEN K=17",
                 [Fraction(111, 1000), None, Fraction(49, 1000), None]),
                (True,  False, 14, "GRH    UNIF EVEN K=14",
                 [Fraction(172, 1000), Fraction(71, 1000), Fraction(129, 1000), Fraction(28, 1000)]),
                (True,  True,  12, "GRH    MOD5 EVEN K=12",
                 [Fraction(96, 1000), None, Fraction(34, 1000), None]),
            ],
        ),
        (
            7, 7, 3, 5000000, 40, 2200, 400, 11, 36, 48, 4, 4,
            Fraction(107160906, 10**8), Fraction(160741359, 10**8), 348510, 105,
            Fraction(9015, 10000),
            fr10([45, 50, 55, 60, 55, 50, 45, 50, 55, 60, 55, 50, 45, 50, 55, 60, 55, 50, 45]),
            Fraction(8523, 10000),
            fr10([35, 35, 35, 35, 40, 35, 35, 35, 35, 35, 35, 35, 40, 35, 35, 35, 35, 35, 35, 35, 40, 35, 35, 35, 35]),
            [
                (False, False, 21, "UNCOND UNIF ODD  K=21",
                 [Fraction(80, 1000), None, Fraction(32, 1000), None]),
                (False, False, 22, "UNCOND UNIF EVEN K=22",
                 [Fraction(213, 1000), Fraction(106, 1000), Fraction(171, 1000), Fraction(63, 1000)]),
                (False, True,  14, "UNCOND MOD3 EVEN K=14 (ALL EVEN <=18)",
                 [Fraction(69, 1000), None, Fraction(0, 1), None]),
                (False, True,  15, "UNCOND MOD3 ODD  K=15 (ALL ODD  <=19)",
                 [Fraction(345, 1000), Fraction(122, 1000), Fraction(256, 1000), Fraction(34, 1000)]),
                (True,  False, 14, "GRH    UNIF EVEN K=14",
                 [Fraction(24, 1000), None, Fraction(0, 1), None]),
                (True,  False, 15, "GRH    UNIF ODD  K=15",
                 [Fraction(232, 1000), Fraction(110, 1000), Fraction(189, 1000), Fraction(67, 1000)]),
                (True,  True,  10, "GRH    MOD3 EVEN K=10",
                 [Fraction(192, 1000), None, Fraction(97, 1000), None]),
                (True,  True,  11, "GRH    MOD3 ODD  K=11",
                 [Fraction(587, 1000), Fraction(356, 1000), Fraction(506, 1000), Fraction(275, 1000)]),
            ],
        ),
        (
            8, 1, 7, 5000000, 40, 2200, 400, 10, 36, 36, 4, 4,
            Fraction(131171269, 10**8), Fraction(153033147, 10**8), 348511, 140,
            Fraction(9146, 10000),
            fr10([55, 55, 60, 65, 60, 55, 55, 60, 65, 60, 55, 55, 60, 65, 60, 55, 55, 60, 65]),
            Fraction(8702, 10000),
            fr10([40] * 19),
            [
                (False, False, 19, "UNCOND UNIF EVEN K=19",
                 [Fraction(69, 1000), None, Fraction(8, 1000), None]),
                (False, True,  17, "UNCOND MOD7 EVEN K=17",
                 [Fraction(91, 1000), None, Fraction(18, 1000), None]),
                (True,  False, 13, "GRH    UNIF EVEN K=13",
                 [Fraction(114, 1000), None, Fraction(54, 1000), None]),
                (True,  True,  12, "GRH    MOD7 EVEN K=12",
                 [Fraction(226, 1000), None, Fraction(157, 1000), None]),
            ],
        ),
        (
            9, 3, 1, 5000000, 40, 2200, 400, 14, 36, 36, 4, 4,
            Fraction(124920691, 10**8), Fraction(124920691, 10**8), 348511, 120,
            Fraction(9252, 10000),
            fr10([65, 65, 70, 70, 65, 65, 70, 70, 65, 65, 65, 70, 70, 65, 65, 70, 70, 65, 65]),
            Fraction(8837, 10000),
            fr10([45] * 19),
            [
                (False, False, 27, "UNCOND UNIF ODD  K=27",
                 [Fraction(46, 1000), None, Fraction(0, 1), None]),
                (False, False, 28, "UNCOND UNIF EVEN K=28",
                 [Fraction(152, 1000), Fraction(24, 1000), Fraction(107, 1000), None]),
                (True,  False, 18, "GRH    UNIF EVEN K=18",
                 [Fraction(108, 1000), None, Fraction(61, 1000), None]),
                (True,  False, 19, "GRH    UNIF ODD  K=19",
                 [Fraction(264, 1000), Fraction(130, 1000), Fraction(223, 1000), Fraction(88, 1000)]),
            ],
        ),
        (
            10, 5, 3, 5000000, 40, 2200, 400, 16, 48, 36, 4, 4,
            Fraction(110911533, 10**8), Fraction(166367299, 10**8), 348510, 99,
            Fraction(9324, 10000),
            fr10([70, 75, 75, 75, 75, 75, 75, 75, 75, 75, 75, 75, 75, 75, 75, 75, 70, 75, 75, 75, 75, 75, 75, 75, 75]),
            Fraction(8948, 10000),
            fr10([50] * 19),
            [
                (False, False, 32, "UNCOND UNIF EVEN K=32",
                 [Fraction(45, 1000), None, Fraction(0, 1), None]),
                (False, True,  22, "UNCOND MOD3 EVEN K=22 (ALL EVEN <=24)",
                 [Fraction(62, 1000), None, Fraction(0, 1), None]),
                (True,  False, 21, "GRH    UNIF EVEN K=21",
                 [Fraction(71, 1000), None, Fraction(25, 1000), None]),
                (True,  True,  15, "GRH    MOD3 EVEN K=15 (ALL EVEN <=17)",
                 [Fraction(198, 1000), None, Fraction(108, 1000), None]),
            ],
        ),
    ]

    total_passed = 0
    total_neg_sep = 0
    for (
        b, p_b_odd, p0, P1, P_tiny, P_mid, Q_conv, max_d, M_u, M_g, m_u, m_g,
        B_red_cap, B_pos_cap, exp_primes, exp_sqf, h_u, t_u, h_g, t_g, jobs
    ) in base_configs:
        tb0 = time.monotonic_ns()
        print("=" * 96)
        print(f"BASE b = {b} (p_b_odd={p_b_odd}, p0={p0}, P1={P1}, Q_conv={Q_conv}, M_u={M_u}, M_g={M_g}, m_u={m_u}, m_g={m_g})")
        print("=" * 96)

        B_red, B_pos, pfac2, r0_fin_S, tail_S, n_primes = certify_self_contained_B_pos_reduced_bucketed(
            b, p_b_odd, p0, P1, P_tiny, P_mid, scale_x, xs, ys, c2_hi_S_HI
        )
        require(n_primes == exp_primes, f"b={b}: reduced prime count mismatch ({n_primes} != {exp_primes})")
        require(B_red <= B_red_cap, f"b={b}: B_red lock failed ({fmt_frac_up(B_red, 8)} > {fmt_frac_up(B_red_cap, 8)})")
        require(B_pos <= B_pos_cap, f"b={b}: B_pos lock failed ({fmt_frac_up(B_pos, 8)} > {fmt_frac_up(B_pos_cap, 8)})")
        tb1 = time.monotonic_ns()
        print(f"[Step 1] B_red<={fmt_frac_up(B_red, 8)}, B_pos<={fmt_frac_up(B_pos, 8)} "
              f"(R0_red_fin<={fmt_dec_up(r0_fin_S, S, 6)}, tail<={fmt_dec_up(tail_S, S, 6)}, "
              f"pfac2={pfac2}, primes={n_primes}, {(tb1 - tb0)//1000000} ms)")

        cos_grid_u = build_cos_2pi_grid_hi(M_u * (b**m_u), pi_lo, pi_hi)
        wj_u, wl_u, wr_u = certify_2d_complex_debruijn_base(
            b, m_u, Fraction(6001, 10000), h_u, t_u, M_u, pi_lo, pi_hi, cos_grid_u
        )
        if M_g == M_u and m_g == m_u:
            cos_grid_g = cos_grid_u
        else:
            cos_grid_g = build_cos_2pi_grid_hi(M_g * (b**m_g), pi_lo, pi_hi)
        wj_g, wl_g, wr_g = certify_2d_complex_debruijn_base(
            b, m_g, Fraction(5001, 10000), h_g, t_g, M_g, pi_lo, pi_hi, cos_grid_g
        )
        tb2 = time.monotonic_ns()
        print(f"[Step 2] 2D Complex De Bruijn CERTIFIED ({(tb2 - tb1)//1000000} ms):")
        print(f"    UNCOND (M={M_u}, h={h_u}): worst j={wj_u}/{M_u}, Lam<={fmt_dec_up(wl_u, S_HI, 6)} < {fmt_dec_trunc(wr_u, S_HI, 6)}")
        print(f"    GRH    (M={M_g}, h={h_g}): worst j={wj_g}/{M_g}, Lam<={fmt_dec_up(wl_g, S_HI, 6)} < {fmt_dec_trunc(wr_g, S_HI, 6)}")

        A2_map, _ = compute_exact_A2_mobius_reduced(b, p0, Q_conv)
        n_conv, sums_conv, _ = compute_exact_A_pos_conv_table_reduced(b, p0, Q_conv, max_d, A2_map)
        require(n_conv == exp_sqf, f"b={b}: reduced odd sqf count mismatch ({n_conv} != {exp_sqf})")
        sum_A2_conv_lo = Fraction((sums_conv[1].numerator * S_HI) // sums_conv[1].denominator, S_HI)
        require(sum_A2_conv_lo <= sums_conv[1], "sum_A2_conv_lo outward check")
        A_tail_red = (B_red - Fraction(1, 1)) - sum_A2_conv_lo
        require(A_tail_red >= 0, f"b={b}: negative A_tail_red ({fmt_frac_trunc(A_tail_red, 8)})")
        tb3 = time.monotonic_ns()
        print(f"[Step 3] Exact Conv + Mobius ({n_conv} sqf q<={Q_conv}) CERTIFIED ({(tb3 - tb2)//1000000} ms):")
        print(f"    1+sum_A2_red>={fmt_frac_trunc(Fraction(1,1)+sum_A2_conv_lo, 8)}, A_tail_red<={fmt_frac_up(A_tail_red, 6)}")

        _, lnb_hi_hi = log_rat_bounds_hi(b, 1)
        lnb_hi = Fraction(lnb_hi_hi, S_HI)
        f_b_min = Fraction(1, 1) if p_b_odd == 1 else Fraction(p_b_odd * (p_b_odd - 2), (p_b_odd - 1) * (p_b_odd - 1))
        f_p0_worst = Fraction(1, 1) if p0 == 1 else Fraction(p0 * (p0 - 2), (p0 - 1) * (p0 - 1))
        f_p0_boost = Fraction(1, 1) if p0 == 1 else Fraction(p0, p0 - 1)

        print("  --- STEP 4: LOCKED DIRECT CIRCLE METHOD REGIMES (GOLDBACH & POLIGNAC-LINNIK) ---")
        for is_grh, is_boost, K, lbl, lbs in jobs:
            regs = regimes_grh if is_grh else regimes_uncond
            h_f = h_g if is_grh else h_u
            d_K = K // 2
            require(d_K <= max_d, f"d_K={d_K} > max_d={max_d}")
            err_conv_exact = sums_conv[d_K]
            err_conv_hi = Fraction(cdiv(err_conv_exact.numerator * S_HI, err_conv_exact.denominator), S_HI)
            require(err_conv_hi >= err_conv_exact, "err_conv_hi outward check")
            f_p0 = f_p0_boost if is_boost else f_p0_worst
            main_lb = 2 * f_b_min * f_p0 * (Fraction(1, 1) - err_conv_hi - A_tail_red)
            h_pow = h_f ** (K - 2)
            print(f"    [{lbl}] Main_lb >= {fmt_frac_trunc(main_lb, 6)}:")
            for idx_r, (rlbl, C1e, dMf) in enumerate(regs):
                lb_req = lbs[idx_r]
                if lb_req is None:
                    continue
                min_fac = (Fraction(1, 1) - dMf) * lnb_hi + Fraction(1, 2) * (C1e - Fraction(2, 1)) * pfac2 * B_pos
                minor_ub = h_pow * min_fac
                margin = main_lb - minor_ub
                if lb_req == Fraction(0, 1):
                    require(
                        margin < Fraction(0, 1),
                        f"b={b} {lbl} {rlbl}: expected negative JT separation, got {fmt_frac_trunc(margin, 6)}",
                    )
                    total_neg_sep += 1
                    print(f"      NEG  | {rlbl} | Minor<={fmt_frac_up(minor_ub, 6)} | Margin={fmt_frac_trunc(margin, 6)} < 0 (Ours-exclusive!)")
                else:
                    require(
                        margin > lb_req,
                        f"b={b} {lbl} {rlbl}: margin {fmt_frac_trunc(margin, 6)} <= locked {fmt_frac_trunc(lb_req, 3)}",
                    )
                    total_passed += 1
                    print(f"      PASS | {rlbl} | Minor<={fmt_frac_up(minor_ub, 6)} | Margin={fmt_frac_trunc(margin, 6)} > {fmt_frac_trunc(lb_req, 3)}")

    require(total_passed == 64, f"Expected 64 locked positive regimes, got {total_passed}")
    require(total_neg_sep == 7, f"Expected 7 locked negative JT separations, got {total_neg_sep}")
    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1000000
    print("=" * 96)
    print(f"ALL {total_passed} LOCKED POSITIVE REGIMES + {total_neg_sep} NEGATIVE JT SEPARATIONS CERTIFIED! ({elapsed_ms} ms)")
    print("ZERO FLOAT (INTEGER MONOTONIC_NS TIMING), ZERO ASSERT, ZERO TRUE-DIVISION, ZERO EXTERNAL R_0(b).")
    print("=" * 96)


if __name__ == "__main__":
    main()
