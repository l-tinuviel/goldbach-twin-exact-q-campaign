"""
100% Pure Exact-Q Certifier for Generalized Romanov's Theorem in Bases b in {3, 5, 6, 10} (Phase 15):
  Completely self-contained (ZERO external R_0(b) citations!) Elsholtz-Schlage-Puchta
  lower bounds on:
    - Generalized Romanov density d(b) := lower_density({n >= 1 : n = p + b^k}),
    - Unique-representation density d_1(b) := lower_density({n >= 1 : n = p + b^k uniquely}),
    - At-most-2-representation density d_{<=2}(b) := lower_density({n >= 1 : 1 <= r_b(n) <= 2}),
  for ALL FOUR bases b in {3, 5, 6, 10}, powered by:
    - Our grid_scale=5 uniform prime-difference constant from FROZEN
      `certify_goldbach_233_384_exact_Q.py` (SHA-256 C3BC4F68...):
        C_1 = 11754061837036680 / 1781072417989817 (< 6.599430 < 6.60)
    - Explicit strict epsilon absorption eps_charge = 1 / 1,000,000
    - Exact-Q C_2 upper bound truncated at odd primes <= 20,000
    - Self-contained generalized Lemmas 4.2-4.5 & Proposition 4.6 tail bound at Q_0 = P_1 = 20,000,000
      (with Y_b(m) = 2*P_1 + 2*m^2 valid for all 2 <= b <= 10, exact d_2 >= 2 exclusion since
      P_mid^2 = 9,000,000 < Q_0, and exact 1% bucket telescoping on (M_lim, P_1])
    - Exact D_{t_base} + rot_{t_base} symmetry collapse backed by runtime D_t-invariance checks
      AND an exact bit-for-bit brute-force CRT cross-check for EVERY base b in {3, 5, 6, 10}!

ZERO floating-point arithmetic anywhere in the entire script; ZERO assert; ZERO true-division
'/' operator; ZERO third-party libraries; 100% anti-`python -O` (`python -B -W error -O` clean).

Analytic proof obligations are established in:
  - `generalized_romanov_bases_3_5_6_10_proof.md` (Phase 15)
  - `uniform_lt330_and_romanov_v2_proof.md` (Phase 12)
  - `romanov_chi_233_384_proof.md` (FROZEN Codex Round 3 ACCEPT, 0/0/0)
"""

import bisect
import math
import time
from fractions import Fraction

# Fixed-point integer scale S = 10^12 and high-precision scale S_HI = 10^15
S = 10**12
S_HI = 10**15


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


def fmt_dec_trunc(val_s, scale, digits=8):
    """Format exact non-negative val_s / scale truncated toward 0 (outward lower decimal, <= exact)."""
    require(val_s >= 0, "fmt_dec_trunc expects non-negative")
    ten = 10**digits
    scaled = (val_s * ten) // scale
    ip = scaled // ten
    fp = scaled % ten
    return f"{ip}.{fp:0{digits}d}"


def fmt_dec_up(val_s, scale, digits=8):
    """Format exact non-negative val_s / scale rounded outward UP (>= exact)."""
    require(val_s >= 0, "fmt_dec_up expects non-negative")
    ten = 10**digits
    scaled = cdiv(val_s * ten, scale)
    ip = scaled // ten
    fp = scaled % ten
    return f"{ip}.{fp:0{digits}d}"


def fmt_frac_trunc(frac, digits=10):
    """Format exact non-negative Fraction truncated toward 0 (<= exact)."""
    require(frac >= 0, "fmt_frac_trunc expects non-negative")
    ten = 10**digits
    scaled = (frac.numerator * ten) // frac.denominator
    ip = scaled // ten
    fp = scaled % ten
    return f"{ip}.{fp:0{digits}d}"


# =============================================================================
# 1. Exact-Q Transcendental Enclosures (log, exp, C_2, rational roots)
# =============================================================================

def log_small_bounds_hi(p, q):
    """Exact interval [lo, hi] at scale S_HI for log(p / q) where 1 <= p/q <= 2."""
    require(p >= q > 0 and p <= 2 * q, "log_small_bounds_hi domain violation")
    if p == q:
        return 0, 0
    num = p - q
    den = p + q
    K = 20
    t = Fraction(num, den)
    t2 = t * t
    term = t
    s_frac = Fraction(0, 1)
    for k in range(K):
        s_frac += Fraction(term.numerator, term.denominator * (2 * k + 1))
        term *= t2
    one_minus_t2 = Fraction(1, 1) - t2
    rem = frac_div(Fraction(2, 1) * term, Fraction(2 * K + 1, 1) * one_minus_t2)
    lo_frac = Fraction(2, 1) * s_frac
    hi_frac = lo_frac + rem
    lo_s = (lo_frac.numerator * S_HI) // lo_frac.denominator
    hi_s = cdiv(hi_frac.numerator * S_HI, hi_frac.denominator)
    require(0 <= lo_s <= hi_s, "log_small_bounds_hi ordering failed")
    return lo_s, hi_s


def init_ln2_hi():
    l1_lo, l1_hi = log_small_bounds_hi(4, 3)
    l2_lo, l2_hi = log_small_bounds_hi(3, 2)
    return l1_lo + l2_lo, l1_hi + l2_hi


LN2_LO_HI, LN2_HI_HI = init_ln2_hi()


def log_rat_bounds_hi(p, q):
    """Exact interval [lo, hi] at scale S_HI for log(p / q) for any integers p >= q > 0."""
    require(p >= q > 0, "log_rat_bounds_hi expects p >= q > 0")
    if p == q:
        return 0, 0
    k = 0
    q_shift = q
    while p > 2 * q_shift:
        q_shift <<= 1
        k += 1
    rem_lo, rem_hi = log_small_bounds_hi(p, q_shift)
    return k * LN2_LO_HI + rem_lo, k * LN2_HI_HI + rem_hi


def log_rat_hi_S(p, q):
    _, hi = log_rat_bounds_hi(p, q)
    return cdiv(hi, S_HI // S)


def log_rat_lo_S(p, q):
    lo, _ = log_rat_bounds_hi(p, q)
    return lo // (S_HI // S)


def exp_small_hi_S(x_s):
    """Exact upper bound at scale S on exp(x_s / S) for 0 <= x_s < S."""
    require(0 <= x_s < S, "exp_small_hi_S expects 0 <= x < 1")
    if x_s == 0:
        return S
    x2_hi = cdiv(x_s * x_s, S)
    x3_hi = cdiv(x2_hi * x_s, S)
    x4_hi = cdiv(x3_hi * x_s, S)
    x5_hi = cdiv(x4_hi * x_s, S)
    x6_hi = cdiv(x5_hi * x_s, S)
    rem_hi = cdiv(7 * S * x6_hi, 720 * (7 * S - x_s))
    return (
        S
        + x_s
        + cdiv(x2_hi, 2)
        + cdiv(x3_hi, 6)
        + cdiv(x4_hi, 24)
        + cdiv(x5_hi, 120)
        + rem_hi
    )


def compute_C2_upper_exact_Q(p_limit=20000):
    """Exact rational upper bound on C_2 = prod_{p>2} (1 - 1/(p-1)^2) truncated at p <= p_limit."""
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
    c2_hi_s = cdiv(num * S_HI, den)
    return Fraction(c2_hi_s, S_HI), c2_hi_s


def pow_eighth_hi_S(r, num8):
    require(r >= 1 and num8 in (2, 3, 4, 5, 6), "pow_eighth_hi_S invalid args")
    s2 = isqrt_hi(r * S * S)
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


def build_log1p_table_S(max_int_u=200000):
    pts_num = [0]
    pts_den = [1]
    for k in range(1, 201):
        pts_num.append(k)
        pts_den.append(200)
    cur_n = 1
    cur_d = 1
    while cur_n < max_int_u * cur_d:
        nxt_n = cur_n * 101
        nxt_d = cur_d * 100
        if nxt_n >= 100 * nxt_d:
            nxt_n = cdiv(nxt_n, nxt_d)
            nxt_d = 1
        elif nxt_d > 100000:
            nxt_n = cdiv(nxt_n * 1000, nxt_d)
            nxt_d = 1000
        pts_num.append(nxt_n)
        pts_den.append(nxt_d)
        cur_n, cur_d = nxt_n, nxt_d
    keys_s = []
    vals_hi_s = []
    for pn, pd in zip(pts_num, pts_den):
        key_s = (pn * S) // pd
        val_hi = log_rat_hi_S(pn + pd, pd)
        if not keys_s or key_s > keys_s[-1]:
            keys_s.append(key_s)
            vals_hi_s.append(val_hi)
        else:
            vals_hi_s[-1] = max(vals_hi_s[-1], val_hi)
    return keys_s, vals_hi_s


def lookup_log1p_hi_S(u_num, u_den, keys_s, vals_hi_s):
    if u_num == 0:
        return 0
    u_hi_s = cdiv(u_num * S, u_den)
    idx = bisect.bisect_left(keys_s, u_hi_s)
    if idx < len(keys_s):
        return vals_hi_s[idx]
    return log_rat_hi_S(u_num + u_den, u_den)


# =============================================================================
# 2. Shared Odd-Integer Prime Sieve & Exact Verified ord_p(b)
# =============================================================================

def build_odd_spf(P1):
    """Build smallest-prime-factor array spf for odd integers 2*i + 1 <= P1."""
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
    """
    Compute EXACT, FULLY VERIFIED ord_p(base) for every odd prime p <= P1 with p nmid base
    (checking base^d == 1 mod p AND base^(d/f) != 1 mod p for every prime f | d).
    """
    require(2 <= base <= 10, "base must lie in [2, 10]")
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
            require(pow(base, d, p) == 1, f"ord_p({base}) not 1 at p={p}")
            for f in pfs:
                if d % f == 0:
                    require(pow(base, d // f, p) != 1, f"ord_p({base}) not minimal at p={p}, f={f}")
            ord_p_all[p] = d
    return ord_p_all


# =============================================================================
# 3. Generalized Base-b Self-Contained Singular-Series Tail Bound
# =============================================================================

def phi_int(n):
    res = n
    tmp = n
    p = 2
    while p * p <= tmp:
        if tmp % p == 0:
            res = (res // p) * (p - 1)
            while tmp % p == 0:
                tmp //= p
        p += 1
    if tmp > 1:
        res = (res // tmp) * (tmp - 1)
    return res


def prime_powers_int(n):
    res = []
    tmp = n
    p = 2
    while p * p <= tmp:
        if tmp % p == 0:
            pp = 1
            while tmp % p == 0:
                tmp //= p
                pp *= p
            res.append(pp)
        p += 1
    if tmp > 1:
        res.append(tmp)
    return res


def count_gcd_in_range(lo, hi, t, go):
    """Exact count of integers m in [lo, hi] with gcd(t, m) == go (for go | t)."""
    if lo > hi:
        return 0

    def count_up_to(n):
        if n <= 0:
            return 0
        q_blk = n // t
        rem = n % t
        full_cnt = 0
        rem_cnt = 0
        for r in range(1, t + 1):
            if math.gcd(t, r) == go:
                full_cnt += 1
                if r <= rem:
                    rem_cnt += 1
        return q_blk * full_cnt + rem_cnt

    return count_up_to(hi) - count_up_to(lo - 1)


def compute_exact_Q_A_ell_base_b(base, base_primes, extra_primes, spf, ord_p_all, keys_s, vals_hi_s, P1=20000000):
    """
    100% pure exact-Q self-contained upper bound on A_{ell_0, b}(g) for every divisor g | t,
    valid for any integer base 2 <= base <= 10 at Q_0 = P_1 >= 20,000,000 (with Y_b(m) = 2*P_1 + 2*m^2
    in Generalized Lemma 4.2, exact d_2 >= 2 exclusion in Piece 2b / T_pp(1b) since P_mid^2 = 9,000,000 < Q_0,
    and exact 1% geometric bucket telescoping on (M_lim, P_1]).
    """
    require(2 <= base <= 10 and P1 >= 20000000, "Requires 2 <= base <= 10 and P1 >= 20,000,000")
    all_p = sorted(base_primes + extra_primes)
    for p in all_p:
        require(p > 2 and base % p != 0, f"Modulus prime p={p} must be odd and coprime to base={base}")
    excl = set(all_p)
    t = 1
    for p in all_p:
        o = ord_p_all[p]
        t = (t // math.gcd(t, o)) * o
    require(t % 6 == 0, f"Expected 6 | t for bucket g_Ferm parity split, got t={t}")
    divs_t = [g for g in range(1, t + 1) if t % g == 0]
    Q0 = P1
    M_half = (P1 - 1) // 2

    # 1. Exact finite sum A_{ell_0, b, <= Q0}(g) (rounded outward UP at scale S)
    ord_arr = [0] * (M_half + 1)
    phi2_arr = [0] * (M_half + 1)
    ord_arr[0] = 1
    phi2_arr[0] = 1
    avg_le_S = {g: S for g in divs_t}
    for i in range(1, M_half + 1):
        p = spf[i]
        if p == 0:
            q = 2 * i + 1
            if q in excl or base % q == 0:
                continue
            o = ord_p_all[q]
            ph = q - 2
            ord_arr[i] = o
            phi2_arr[i] = ph
        else:
            if p in excl or base % p == 0:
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
        go = math.gcd(t, o)
        term_hi = -((-(go * S)) // (ph * o))
        for g in divs_t:
            if g % go == 0:
                avg_le_S[g] += term_hi

    # 2. Precompute exact-Q log(b), log(P1), and Generalized Lemma 4.2/4.3 tables
    lnb_lo_hi, lnb_hi_hi = log_rat_bounds_hi(base, 1)
    lnb_hi_s = cdiv(lnb_hi_hi, S_HI // S)
    lnP1_lo_s = log_rat_lo_S(P1, 1)
    lnP1_hi_s = log_rat_hi_S(P1, 1)
    # Lower real enclosure on log_b(Q0) = log(Q0) / log(b) at scale S (for Rankin denominator)
    logb_Q0_lo_s = (lnP1_lo_s * S) // lnb_hi_s
    # Exact integer floor floor(log_b(Q0)) via exact power comparisons (handles exact powers Q0 = b^k)
    logb_Q0_lo_int = 0
    pow_b = 1
    while pow_b * base <= Q0:
        pow_b *= base
        logb_Q0_lo_int += 1
    require(
        (base ** logb_Q0_lo_int) <= Q0 < (base ** (logb_Q0_lo_int + 1)),
        f"Unexpected floor(log_{base}(Q0))={logb_Q0_lo_int} for Q0={Q0}",
    )

    M_lim = 100000
    gt_small = [S] * (M_lim + 1)
    denom_ex = 2 * (P1 - 2) * lnP1_lo_s
    exp_lim = 3000
    lo = 1
    while lo <= M_lim:
        if lo <= exp_lim:
            hi = lo
            # Generalized Lemma 4.2: Y_b(m) = 2 * P1 + 2 * m^2 (valid for ALL 2 <= b <= 10!)
            ln_num_hi = log_rat_hi_S(2 * P1 + 2 * hi * hi, 1)
            mh = cdiv(101 * ln_num_hi * S, 100 * lnP1_lo_s)
            ex_s = cdiv(hi * (hi + 1) * lnb_hi_s * S, denom_ex)
            ex_hi = exp_small_hi_S(ex_s)
            gt_small[lo] = ex_hi if ex_hi < mh else mh
            lo += 1
        else:
            hi = min(M_lim, max(lo + 1, (lo * 101) // 100))
            ln_num_hi = log_rat_hi_S(2 * P1 + 2 * hi * hi, 1)
            mh = cdiv(101 * ln_num_hi * S, 100 * lnP1_lo_s)
            for m in range(lo, hi + 1):
                gt_small[m] = mh
            lo = hi + 1

    hi_buckets = []
    b_lo = M_lim + 1
    while b_lo <= P1:
        b_hi = min(P1, max(b_lo + 1, (b_lo * 101) // 100))
        ln_num_hi = log_rat_hi_S(2 * P1 + 2 * b_hi * b_hi, 1)
        gt_hi = cdiv(101 * ln_num_hi * S, 100 * lnP1_lo_s)
        hi_buckets.append((b_lo, b_hi, gt_hi, b_hi + 1 - b_lo, b_lo * (b_hi + 1)))
        b_lo = b_hi + 1
    b_ends = [b[1] for b in hi_buckets]
    n_hb = len(hi_buckets)

    # Precompute scaled upper bound gm_small[m] >= S * g_{Ferm, b}(m) via Generalized Lemma 4.3 for m = 1..M_lim
    gm_small = [0] * (M_lim + 1)
    for m in range(1, M_lim + 1):
        if m % 2 == 0:
            em_num = m + 2
            em_den = 2
            step = m
        elif m % 3 == 0:
            em_num = 2 * m + 3
            em_den = 3
            step = 2 * m
        else:
            em_num = m
            em_den = 1
            step = 2 * m
        r = (em_num * lnb_hi_s) // (em_den * lnP1_lo_s)
        if r > 0:
            a0 = P1 - 1 if (P1 - 1) >= (step - 1) else (step - 1)
            b1 = cdiv(r * S, a0)
            ln_term = lookup_log1p_hi_S((r - 1) * step, a0, keys_s, vals_hi_s)
            b2 = cdiv(S, a0) + cdiv(ln_term, step)
            gm_small[m] = b1 if b1 <= b2 else b2

    # Monotone right-endpoint bucket bounds on g_{Ferm, b}(m) for (M_lim, P1]
    G4_b_sum = [{go: 0 for go in divs_t} for _ in range(n_hb)]
    G4_b_div_m = [{go: 0 for go in divs_t} for _ in range(n_hb)]
    for bi, (blo, bhi, _, _, _) in enumerate(hi_buckets):
        gm_par = {}
        for par in (0, 1, 2):
            if par == 0:
                em_num = bhi + 2
                em_den = 2
                step_lo = blo
                step_hi = bhi
            elif par == 1:
                em_num = 2 * bhi + 3
                em_den = 3
                step_lo = 2 * blo
                step_hi = 2 * bhi
            else:
                em_num = bhi
                em_den = 1
                step_lo = 2 * blo
                step_hi = 2 * bhi
            r_hi = (em_num * lnb_hi_s) // (em_den * lnP1_lo_s)
            if r_hi <= 0:
                gm_par[par] = 0
            else:
                a0_lo = (P1 - 1) if (P1 - 1) >= (step_lo - 1) else (step_lo - 1)
                b1 = cdiv(r_hi * S, a0_lo)
                ln_term = lookup_log1p_hi_S((r_hi - 1) * step_hi, a0_lo, keys_s, vals_hi_s)
                b2 = cdiv(S, a0_lo) + cdiv(ln_term, step_lo)
                gm_par[par] = b1 if b1 <= b2 else b2
        for go in divs_t:
            cnt = count_gcd_in_range(blo, bhi, t, go)
            if cnt == 0:
                continue
            par = 0 if (go % 2 == 0) else (1 if (go % 3 == 0) else 2)
            ghi = gm_par[par]
            if ghi > 0:
                G4_b_sum[bi][go] = cnt * ghi
                G4_b_div_m[bi][go] = cdiv(cnt * ghi, blo)

    ord_p = {p: o for p, o in ord_p_all.items() if p not in excl}
    P_tiny = 100
    P_mid = 3000
    require(P_mid * P_mid <= Q0, "Expected P_mid^2 <= Q0 for d_2 >= 2 exclusion")
    small_ps = sorted(p for p in ord_p if p <= P_tiny)
    mid_ps = sorted(p for p in ord_p if P_tiny < p <= P_mid)
    big_ps = [p for p in ord_p if p > P_mid]
    # Global lower bound on ord_p(base) over ALL odd primes p nmid 2*base*ell_0:
    # every p > P1 satisfies base^{ord_p(base)} - 1 >= p > P1 => ord_p(base) >= logb_Q0_lo_int + 1!
    min_ord_le_P1 = min(ord_p.values(), default=logb_Q0_lo_int + 1)
    min_d_ord = min_ord_le_P1 if min_ord_le_P1 <= (logb_Q0_lo_int + 1) else (logb_Q0_lo_int + 1)
    require(min_d_ord >= 1, "min_d_ord must be positive")

    num8_list = (2, 3, 4, 5, 6)
    r_pow_hi = {num8: {r: pow_eighth_hi_S(r, num8) for r in small_ps} for num8 in num8_list}
    Q0_pow_lo = {num8: pow_eighth_lo_S(Q0, 1, num8) for num8 in num8_list}
    Qp_pow_lo = {
        p: {num8: pow_eighth_lo_S(Q0, p, num8) for num8 in num8_list}
        for p in small_ps + mid_ps
    }

    I1_hi = cdiv(lnP1_hi_s + S, P1)
    lnP1_sq_hi = cdiv(lnP1_hi_s * lnP1_hi_s, S)
    I2_hi = cdiv(lnP1_sq_hi + 2 * lnP1_hi_s + 2 * S, P1)
    I2_pt_hi = cdiv(lnP1_sq_hi, P1 * P1)
    I3_diff_hi = cdiv(2 * lnP1_sq_hi + 6 * lnP1_hi_s + 6 * S, P1)
    F_pt_hi = cdiv(8 * lnP1_hi_s, 7 * P1)

    primes_by_e_small = {}
    B_b_primes = [{go: [] for go in divs_t} for _ in range(n_hb)]
    for p, o in ord_p.items():
        if o <= M_lim:
            primes_by_e_small.setdefault(o, []).append(p)
        elif o <= P1:
            bi = bisect.bisect_left(b_ends, o)
            B_b_primes[bi][math.gcd(t, o)].append(p)

    g3_small_all = {}
    W3_b_sum = [{go: 0 for go in divs_t} for _ in range(n_hb)]
    W3_b_div_m = [{go: 0 for go in divs_t} for _ in range(n_hb)]
    for p in big_ps:
        o = ord_p[p]
        w_p = -((-S) // (p - 2))
        if o <= M_lim:
            g3_small_all[o] = g3_small_all.get(o, 0) + w_p
        else:
            bi = bisect.bisect_left(b_ends, o)
            go = math.gcd(t, o)
            W3_b_sum[bi][go] += w_p
            W3_b_div_m[bi][go] += -((-w_p) // o)

    all_pps = sorted(set(pp for g in divs_t for pp in prime_powers_int(g)))

    def build_M_and_T_filt(g):
        g3_s = {o: w for o, w in g3_small_all.items() if g % math.gcd(t, o) == 0}
        M_small = [0] * (M_lim + 1)
        cur_prod = S
        p3A = 0
        p3B = 0
        F3 = 0
        p4A = 0
        p4B = 0
        F4 = 0

        is_full = (g == t)
        P3_any_acc = 0
        F3_all_acc = 0
        P4_any_acc = 0
        F4_all_acc = 0
        s2A_ra = {ra: 0 for ra in all_pps}
        s2B_ra = {ra: 0 for ra in all_pps}
        F2_ra = {ra: 0 for ra in all_pps}
        s3A_ra = {ra: 0 for ra in all_pps}
        s3B_ra = {ra: 0 for ra in all_pps}
        F3_ra = {ra: 0 for ra in all_pps}

        for m in range(1, M_lim + 1):
            go_m = math.gcd(t, m)
            ok_g = (g % go_m == 0)
            if ok_g and m in primes_by_e_small:
                for p in primes_by_e_small[m]:
                    cur_prod = -((-(cur_prod * (p - 1))) // (p - 2))
            Mm = -((-(cur_prod * gt_small[m])) // S)
            M_small[m] = Mm
            md = (Mm - S) if (m >= min_d_ord and Mm > S) else 0
            m_den = m * (m + 1) * S

            if F3 > 0 and md > 0:
                p3B += -((-(md * F3)) // m_den)
            w3 = g3_s.get(m, 0)
            if w3 > 0:
                if md > 0:
                    p3A += -((-(md * w3)) // (m * S))
                F3 += w3

            gm_m = gm_small[m] if ok_g else 0
            if gm_m > 0:
                p4A += -((-(Mm * gm_m)) // (m * S))
            if F4 > 0:
                p4B += -((-(Mm * F4)) // m_den)
            F4 += gm_m

            if is_full:
                if F3_all_acc > 0:
                    P3_any_acc += -((-(Mm * F3_all_acc)) // m_den)
                w_all = g3_small_all.get(m, 0)
                if w_all > 0:
                    P3_any_acc += -((-(Mm * w_all)) // (m * S))
                    F3_all_acc += w_all
                gm_full = gm_small[m]
                if gm_full > 0:
                    P4_any_acc += -((-(Mm * gm_full)) // (m * S))
                if F4_all_acc > 0:
                    P4_any_acc += -((-(Mm * F4_all_acc)) // m_den)
                F4_all_acc += gm_full
                for ra in all_pps:
                    f2 = F2_ra[ra]
                    if f2 > 0 and md > 0:
                        s2B_ra[ra] += -((-(md * f2)) // m_den)
                    if go_m % ra == 0:
                        if w_all > 0:
                            if md > 0:
                                s2A_ra[ra] += -((-(md * w_all)) // (m * S))
                            F2_ra[ra] = f2 + w_all
                        if gm_full > 0:
                            s3A_ra[ra] += -((-(Mm * gm_full)) // (m * S))
                    f3r = F3_ra[ra]
                    if f3r > 0:
                        s3B_ra[ra] += -((-(Mm * f3r)) // m_den)
                    if go_m % ra == 0 and gm_full > 0:
                        F3_ra[ra] = f3r + gm_full

        M_hb_hi = [0] * n_hb
        above_Mlim_ge2 = 0
        for bi, (blo, bhi, gt_hi, t_num, t_den) in enumerate(hi_buckets):
            bp_map = B_b_primes[bi]
            for go in divs_t:
                if g % go == 0:
                    for p in bp_map[go]:
                        cur_prod = -((-(cur_prod * (p - 1))) // (p - 2))
            M_hi = -((-(cur_prod * gt_hi)) // S)
            M_hb_hi[bi] = M_hi
            md_hi = (M_hi - S) if M_hi > S else 0

            if md_hi > 0:
                above_Mlim_ge2 += cdiv(md_hi * t_num, t_den)

            w3_sum_g = 0
            w3_div_g = 0
            for go in divs_t:
                if g % go == 0:
                    w3_sum_g += W3_b_sum[bi][go]
                    w3_div_g += W3_b_div_m[bi][go]
            if w3_div_g > 0 and md_hi > 0:
                p3A += cdiv(md_hi * w3_div_g, S)
            F3 += w3_sum_g
            if F3 > 0 and md_hi > 0:
                p3B += cdiv(md_hi * F3 * t_num, t_den * S)

            g4_sum_g = 0
            g4_div_g = 0
            for go in divs_t:
                if g % go == 0:
                    g4_sum_g += G4_b_sum[bi][go]
                    g4_div_g += G4_b_div_m[bi][go]
            if g4_div_g > 0:
                p4A += cdiv(M_hi * g4_div_g, S)
            F4 += g4_sum_g
            if F4 > 0:
                p4B += cdiv(M_hi * F4 * t_num, t_den * S)

            if is_full:
                if w3_div_g > 0:
                    P3_any_acc += cdiv(M_hi * w3_div_g, S)
                F3_all_acc += w3_sum_g
                if F3_all_acc > 0:
                    P3_any_acc += cdiv(M_hi * F3_all_acc * t_num, t_den * S)
                if g4_div_g > 0:
                    P4_any_acc += cdiv(M_hi * g4_div_g, S)
                F4_all_acc += g4_sum_g
                if F4_all_acc > 0:
                    P4_any_acc += cdiv(M_hi * F4_all_acc * t_num, t_den * S)
                for ra in all_pps:
                    w_ra_s = 0
                    w_ra_d = 0
                    g_ra_s = 0
                    g_ra_d = 0
                    for go in divs_t:
                        if go % ra == 0:
                            w_ra_s += W3_b_sum[bi][go]
                            w_ra_d += W3_b_div_m[bi][go]
                            g_ra_s += G4_b_sum[bi][go]
                            g_ra_d += G4_b_div_m[bi][go]
                    if w_ra_d > 0 and md_hi > 0:
                        s2A_ra[ra] += cdiv(md_hi * w_ra_d, S)
                    F2_ra[ra] += w_ra_s
                    if F2_ra[ra] > 0 and md_hi > 0:
                        s2B_ra[ra] += cdiv(md_hi * F2_ra[ra] * t_num, t_den * S)
                    if g_ra_d > 0:
                        s3A_ra[ra] += cdiv(M_hi * g_ra_d, S)
                    F3_ra[ra] += g_ra_s
                    if F3_ra[ra] > 0:
                        s3B_ra[ra] += cdiv(M_hi * F3_ra[ra] * t_num, t_den * S)

        CM_hi = cdiv(2121 * cur_prod * S, 1000 * lnP1_lo_s)
        p3B += cdiv(cdiv(CM_hi * F3, S) * I1_hi, S)
        p4A_tail = cdiv(8 * CM_hi * (I2_pt_hi + I2_hi), 7 * S)
        p4B_tail = cdiv(cdiv(CM_hi * (F4 + F_pt_hi), S) * I1_hi, S) + cdiv(4 * CM_hi * I3_diff_hi, 7 * S)

        sp_g = [p for p in small_ps if g % math.gcd(t, ord_p[p]) == 0]
        prod_tg = {}
        for num8 in num8_list:
            pr = S
            for r in sp_g:
                fac = S + cdiv(r_pow_hi[num8][r], r - 2)
                pr = cdiv(pr * fac, S)
            prod_tg[num8] = pr

        p1_best = None
        for num8 in num8_list:
            val = cdiv(prod_tg[num8] * S * S, Q0_pow_lo[num8] * logb_Q0_lo_s)
            if p1_best is None or val < p1_best:
                p1_best = val

        mp_g = [(p, ord_p[p]) for p in mid_ps if g % math.gcd(t, ord_p[p]) == 0]
        p2a = 0
        for p, op in mp_g:
            denom_s = op * S if op * S >= logb_Q0_lo_s else logb_Q0_lo_s
            b_best = None
            qp_map = Qp_pow_lo[p]
            for num8 in num8_list:
                v = cdiv(prod_tg[num8] * S, qp_map[num8])
                if b_best is None or v < b_best:
                    b_best = v
            p2a += cdiv(b_best * S, (p - 2) * denom_s)

        tail_above_ge2 = cdiv(CM_hi * I1_hi, S) + above_Mlim_ge2
        tail_M_ge2 = [0] * (M_lim + 2)
        tail_M_ge2[M_lim + 1] = tail_above_ge2
        for m in range(M_lim, 0, -1):
            md = (M_small[m] - S) if (m >= min_d_ord and M_small[m] > S) else 0
            tail_M_ge2[m] = tail_M_ge2[m + 1] + cdiv(md, m * (m + 1))

        p2b = 0
        for idx_i in range(len(mp_g)):
            p2, o2 = mp_g[idx_i]
            for idx_j in range(idx_i + 1, len(mp_g)):
                p1v, o1 = mp_g[idx_j]
                L = (o1 // math.gcd(o1, o2)) * o2
                if L <= M_lim:
                    md_L = (M_small[L] - S) if (L >= min_d_ord and M_small[L] > S) else 0
                    val_L = cdiv(md_L, L) + tail_M_ge2[L + 1]
                elif L <= P1:
                    bi = bisect.bisect_left(b_ends, L)
                    M_L = M_hb_hi[bi]
                    md_L = (M_L - S) if M_L > S else 0
                    val_L = cdiv(md_L, L) + tail_above_ge2
                else:
                    lnL_hi = log_rat_hi_S(L, 1)
                    val_L = cdiv(CM_hi * (2 * lnL_hi + S), L * S)
                p2b += cdiv(val_L, (p2 - 2) * (p1v - 2))

        T_f = p1_best + p2a + p2b + p3A + p3B + p4A + p4B + p4A_tail + p4B_tail
        if not is_full:
            return T_f, None

        P3_any_acc += cdiv(cdiv(CM_hi * F3_all_acc, S) * I1_hi, S)
        P4_any_acc += (
            cdiv(8 * CM_hi * (I2_pt_hi + I2_hi), 7 * S)
            + cdiv(cdiv(CM_hi * (F4_all_acc + F_pt_hi), S) * I1_hi, S)
            + cdiv(4 * CM_hi * I3_diff_hi, 7 * S)
        )
        full_pkg = (
            M_small, M_hb_hi, CM_hi, prod_tg, tail_M_ge2, tail_above_ge2,
            P3_any_acc, P4_any_acc, s2A_ra, s2B_ra, F2_ra, s3A_ra, s3B_ra, F3_ra,
        )
        return T_f, full_pkg

    T_filt_S = {}
    full_pkg = None
    for g in divs_t:
        tf, pkg = build_M_and_T_filt(g)
        T_filt_S[g] = tf
        if g == t:
            full_pkg = pkg

    (
        M_full_small, M_full_hb_hi, CM_full, prod_full, tail_M_ge2_full, tail_above_ge2_full,
        P3_any, P4_any, s2A_ra, s2B_ra, F2_ra, s3A_ra, s3B_ra, F3_ra,
    ) = full_pkg

    T_pp_S = {}
    for ra in all_pps:
        ps_le_mid = [p for p in small_ps + mid_ps if ord_p[p] % ra == 0]
        s1a = 0
        for p in ps_le_mid:
            op = ord_p[p]
            denom_s = op * S if op * S >= logb_Q0_lo_s else logb_Q0_lo_s
            b_best = None
            qp_map = Qp_pow_lo[p]
            for num8 in num8_list:
                v = cdiv(prod_full[num8] * S, qp_map[num8])
                if b_best is None or v < b_best:
                    b_best = v
            s1a += cdiv(b_best * S, (p - 2) * denom_s)
        s1b = 0
        for p in ps_le_mid:
            o1 = ord_p[p]
            for p2 in mid_ps:
                if p2 == p:
                    continue
                o2 = ord_p[p2]
                L = (o1 // math.gcd(o1, o2)) * o2
                if L <= M_lim:
                    md_L = (M_full_small[L] - S) if (L >= min_d_ord and M_full_small[L] > S) else 0
                    val_L = cdiv(md_L, L) + tail_M_ge2_full[L + 1]
                elif L <= P1:
                    bi = bisect.bisect_left(b_ends, L)
                    M_L = M_full_hb_hi[bi]
                    md_L = (M_L - S) if M_L > S else 0
                    val_L = cdiv(md_L, L) + tail_above_ge2_full
                else:
                    lnL_hi = log_rat_hi_S(L, 1)
                    val_L = cdiv(CM_full * (2 * lnL_hi + S), L * S)
                s1b += cdiv(val_L, (p - 2) * (p2 - 2))
        sum_inv_s = 0
        for p in ps_le_mid:
            sum_inv_s += cdiv(S, p - 2)
        s1c = cdiv(sum_inv_s * (P3_any + P4_any), S)
        s2_tot = s2A_ra[ra] + s2B_ra[ra] + cdiv(cdiv(CM_full * F2_ra[ra], S) * I1_hi, S)
        s3_tail = (
            cdiv(8 * CM_full * (I2_pt_hi + cdiv(I2_hi, ra)), 7 * S)
            + cdiv(cdiv(CM_full * (F3_ra[ra] + F_pt_hi), S) * I1_hi, S)
            + cdiv(4 * CM_full * I3_diff_hi, 7 * ra * S)
        )
        tot_ra = s1a + s1b + s1c + s2_tot + s3A_ra[ra] + s3B_ra[ra] + s3_tail
        T_pp_S[ra] = tot_ra if tot_ra < T_filt_S[t] else T_filt_S[t]

    avg_ub_S = {}
    tail_ub_S = {}
    for g in divs_t:
        b1 = g * T_filt_S[g]
        b2 = T_filt_S[g]
        for d in divs_t:
            if g % d == 0 and d > 1:
                td = T_filt_S[g]
                for pp in prime_powers_int(d):
                    if T_pp_S[pp] < td:
                        td = T_pp_S[pp]
                b2 += phi_int(d) * td
        t_best = b1 if b1 <= b2 else b2
        tail_ub_S[g] = t_best
        avg_ub_S[g] = avg_le_S[g] + t_best

    return t, divs_t, avg_le_S, tail_ub_S, avg_ub_S


# =============================================================================
# 4. Exact-Q Generalized ESP Density Evaluation + Brute-Force CRT Cross-Check
# =============================================================================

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


def _eval_single_vb_orbit(vb_tb, t_base, n_rep, t, G_S, ckg_items, s1_fac_lo, c1_fac_hi):
    """Shared production kernel evaluating one D_{t_base} base pattern across all rot_{t_base} kill-mask orbits."""
    vb_mask = 0
    for rep in range(n_rep):
        vb_mask |= (vb_tb << (t_base * rep))
    valid_b = [r for r in range(t) if (vb_mask >> r) & 1]
    wb_full = sum(G_S[r1][r2] for r1 in valid_b for r2 in valid_b)
    mb_full = len(valid_b)
    row_s = [sum(G_S[r][r2] for r2 in valid_b) for r in range(t)]
    orb_d = 0
    orb_d1 = 0
    orb_d2 = 0
    for kmask, mult in ckg_items:
        hit_mask = vb_mask & kmask
        if hit_mask == 0:
            mk = mb_full
            wk = wb_full
        else:
            killed = []
            hm = hit_mask
            while hm:
                lsb = hm & -hm
                killed.append(lsb.bit_length() - 1)
                hm ^= lsb
            mk = mb_full - len(killed)
            if mk == 0:
                continue
            s_row = 0
            for r in killed:
                s_row += row_s[r]
            s_kk = 0
            for r1 in killed:
                gr1 = G_S[r1]
                for r2 in killed:
                    s_kk += gr1[r2]
            wk = wb_full - 2 * s_row + s_kk
        s1_lo = s1_fac_lo * mk
        w_hi = cdiv(c1_fac_hi * wk, S)
        m0 = 1 + (w_hi // s1_lo)
        best = 0
        for mm in (m0 - 1, m0, m0 + 1):
            if mm >= 1:
                num = 2 * mm * s1_lo - w_hi
                if num > 0:
                    val = num // (mm * (mm + 1))
                    if val > best:
                        best = val
        orb_d += mult * best
        if s1_lo > w_hi:
            orb_d1 += mult * (s1_lo - w_hi)
        if 2 * s1_lo > w_hi:
            orb_d2 += mult * ((2 * s1_lo - w_hi) // 2)
    return orb_d, orb_d1, orb_d2


def eval_generalized_esp(
    base, base_primes, extra_primes, ord_p_all, t, avg_ub_S,
    C1_exact_frac, eps_charge_frac, c2_hi_frac, run_crosscheck=True,
):
    """
    Exact-Q evaluation of d(b), d_1(b), d_{<=2}(b) for arbitrary integer base 2 <= b <= 10,
    using exact D_{t_base} base collapse and rot_{t_base} kill-mask orbit collapse, with runtime
    D_t-invariance verification AND a two-tier exact cross-check on extra_primes[:1]:
      (A) Full-modulus uncollapsed exact-mask oracle vs the production function eval_generalized_esp;
      (B) Residue-by-residue CRT brute-force check on a chiral (reflection-sensitive) D_{t_base}
          class whenever one exists (verified at runtime) vs _eval_single_vb_orbit.
    """
    all_p = sorted(base_primes + extra_primes)
    ell = 1
    phi_ell = 1
    sing_num = 1
    sing_den = 1
    for p in all_p:
        ell *= p
        phi_ell *= (p - 1)
        sing_num *= (p - 1)
        sing_den *= (p - 2)
    # Include exact singular-series factor sigma_odd(b) = prod_{p|b, p>2} (p-1)/(p-2)
    for p in odd_prime_factors(base):
        sing_num *= (p - 1)
        sing_den *= (p - 2)

    base_ell = 1
    t_base = 1
    for p in base_primes:
        base_ell *= p
        o = ord_p_all[p]
        t_base = (t_base // math.gcd(t_base, o)) * o
    require(pow(base, t_base, base_ell) == (1 % base_ell), "base_ell order check failed")
    # Verify exact minimality of t_base = ord_{base_ell}(base)
    tmp_tb = t_base
    pf = 2
    while pf * pf <= tmp_tb:
        if tmp_tb % pf == 0:
            require(pow(base, t_base // pf, base_ell) != 1, f"t_base={t_base} not minimal at pf={pf}")
            while tmp_tb % pf == 0:
                tmp_tb //= pf
        pf += 1
    if tmp_tb > 1:
        require(pow(base, t_base // tmp_tb, base_ell) != 1, f"t_base={t_base} not minimal at pf={tmp_tb}")
    require(t % t_base == 0, "t must be a multiple of t_base")
    n_rep = t // t_base

    lnb_lo_hi, lnb_hi_hi = log_rat_bounds_hi(base, 1)
    lnb_lo_frac = Fraction(lnb_lo_hi, S_HI)
    lnb_hi_frac = Fraction(lnb_hi_hi, S_HI)
    C1_eff = C1_exact_frac + eps_charge_frac

    s1_fac_frac = frac_div(Fraction(ell, t * phi_ell), lnb_hi_frac)
    s1_fac_lo = (s1_fac_frac.numerator * S_HI) // s1_fac_frac.denominator

    c1_fac_frac = frac_div(
        Fraction(ell * sing_num, phi_ell * sing_den * t * t) * C1_eff * c2_hi_frac,
        lnb_lo_frac * lnb_lo_frac,
    )
    c1_fac_hi = cdiv(c1_fac_frac.numerator * S_HI, c1_fac_frac.denominator)

    G_S = [
        [avg_ub_S[t if r1 == r2 else math.gcd(t, abs(r1 - r2))] for r2 in range(t)]
        for r1 in range(t)
    ]

    # Runtime verification of exact D_t invariance of G_S
    for r1 in range(t):
        for r2 in range(t):
            require(G_S[r1][r2] == G_S[(r1 + 1) % t][(r2 + 1) % t], "G_S rot invariance failed")
            require(G_S[r1][r2] == G_S[(-r1) % t][(-r2) % t], "G_S rev invariance failed")

    full_t = (1 << t) - 1
    shift_r = t - t_base

    def rot1_t(m):
        return ((m << 1) & full_t) | (m >> (t - 1))

    def rev_t(m):
        res = 0
        for r in range(t):
            if (m >> r) & 1:
                res |= 1 << ((-r) % t)
        return res

    def canon_rot_tb(m):
        best = m
        x = m
        for _ in range(n_rep - 1):
            x = ((x << t_base) & full_t) | (x >> shift_r)
            if x < best:
                best = x
        return best

    kill_groups = {0: 1}
    extra_prod = 1
    for idx_ep, ep in enumerate(extra_primes):
        extra_prod *= ep
        pows_ep = [pow(base, r, ep) for r in range(t)]
        ep_groups = {}
        for kp in range(ep):
            mask = 0
            for r in range(t):
                if pows_ep[r] == kp:
                    mask |= (1 << r)
            ep_groups[mask] = ep_groups.get(mask, 0) + 1
        for m, w in ep_groups.items():
            require(ep_groups.get(rot1_t(m), 0) == w, f"b={base}, ep={ep} rot invariance failed")
            require(ep_groups.get(rev_t(m), 0) == w, f"b={base}, ep={ep} rev invariance failed")
        new_kg = {}
        for m1, c1 in kill_groups.items():
            for m2, c2 in ep_groups.items():
                m = m1 | m2
                new_kg[m] = new_kg.get(m, 0) + c1 * c2
        kill_groups = new_kg
        # Direct two-extra-prime oracle comparison against PRODUCTION kill_groups right after absorbing ep2
        if run_crosscheck and idx_ep == 1:
            mod12 = extra_primes[0] * extra_primes[1]
            pows12 = [pow(base, r, mod12) for r in range(t)]
            bf_kg12 = {}
            for ke in range(mod12):
                km = 0
                for r in range(t):
                    if math.gcd(ke - pows12[r], mod12) != 1:
                        km |= (1 << r)
                bf_kg12[km] = bf_kg12.get(km, 0) + 1
            require(
                bf_kg12 == kill_groups,
                f"b={base}: production two-extra-prime ({extra_primes[0]}*{extra_primes[1]}) kill_groups mismatch",
            )

    require(sum(kill_groups.values()) == extra_prod, "kill_groups sum mismatch")

    ckg = {}
    for m, w in kill_groups.items():
        cm = canon_rot_tb(m)
        ckg[cm] = ckg.get(cm, 0) + w
    require(sum(ckg.values()) == extra_prod, "ckg sum mismatch")
    ckg_items = list(ckg.items())

    # Collapse base_ell by D_{t_base}
    pows_tb = [pow(base, r, base_ell) for r in range(t_base)]
    full_tb = (1 << t_base) - 1

    def canon_tb_rot(m):
        best = m
        x = m
        for _ in range(t_base - 1):
            x = ((x << 1) & full_tb) | (x >> (t_base - 1))
            if x < best:
                best = x
        return best

    def rev_tb(m):
        res = 0
        for r in range(t_base):
            if (m >> r) & 1:
                res |= 1 << ((-r) % t_base)
        return res

    def canon_tb_dih(m):
        r1 = canon_tb_rot(m)
        r2 = canon_tb_rot(rev_tb(m))
        return r1 if r1 <= r2 else r2

    dih_groups = {}
    by_cd_kbs = {}
    zero_count = 0
    for kb in range(base_ell):
        m = 0
        for r in range(t_base):
            if math.gcd(kb - pows_tb[r], base_ell) == 1:
                m |= (1 << r)
        if m == 0:
            zero_count += 1
            continue
        cd = canon_tb_dih(m)
        dih_groups[cd] = dih_groups.get(cd, 0) + 1
        by_cd_kbs.setdefault(cd, []).append(kb)
    require(sum(dih_groups.values()) + zero_count == base_ell, "dih_groups sum mismatch")
    require(math.gcd(base_ell, extra_prod) == 1, "base_ell and extra_prod must be coprime")
    require(ell == base_ell * extra_prod, "ell CRT factorization mismatch")

    n_oracle_checked = 0
    n_crt_checked = 0
    if run_crosscheck and extra_primes:
        # Two-tier algebraic collapse check on ep_test = extra_primes[0] using production period t and avg_ub_S
        ep_test = extra_primes[0]
        ell_test = base_ell * ep_test
        all_p_t = sorted(base_primes + [ep_test])
        phi_t = 1
        sn_t = 1
        sd_t = 1
        for p in all_p_t:
            phi_t *= (p - 1)
            sn_t *= (p - 1)
            sd_t *= (p - 2)
        for p in odd_prime_factors(base):
            sn_t *= (p - 1)
            sd_t *= (p - 2)
        s1_t_frac = frac_div(Fraction(ell_test, t * phi_t), lnb_hi_frac)
        s1_t_lo = (s1_t_frac.numerator * S_HI) // s1_t_frac.denominator
        c1_t_frac = frac_div(
            Fraction(ell_test * sn_t, phi_t * sd_t * t * t) * C1_eff * c2_hi_frac,
            lnb_lo_frac * lnb_lo_frac,
        )
        c1_t_hi = cdiv(c1_t_frac.numerator * S_HI, c1_t_frac.denominator)

        # (A) Full-modulus uncollapsed exact-mask oracle vs production eval_generalized_esp
        raw_base = {}
        for kb in range(base_ell):
            m = 0
            for r in range(t_base):
                if math.gcd(kb - pows_tb[r], base_ell) == 1:
                    m |= (1 << r)
            if m != 0:
                raw_base[m] = raw_base.get(m, 0) + 1
        pows_ep_t = [pow(base, r, ep_test) for r in range(t)]
        raw_ep = {}
        for kp in range(ep_test):
            km = 0
            for r in range(t):
                if pows_ep_t[r] == kp:
                    km |= (1 << r)
            raw_ep[km] = raw_ep.get(km, 0) + 1
        or_d = 0
        or_d1 = 0
        or_d2 = 0
        for vb_tb, vmult in raw_base.items():
            vb_m = 0
            for rep in range(n_rep):
                vb_m |= (vb_tb << (t_base * rep))
            for km, kmult in raw_ep.items():
                eff = vb_m & (~km)
                if eff == 0:
                    continue
                vf = []
                x = eff
                while x:
                    lsb = x & -x
                    vf.append(lsb.bit_length() - 1)
                    x ^= lsb
                mk = len(vf)
                wk = 0
                for r1 in vf:
                    gr1 = G_S[r1]
                    for r2 in vf:
                        wk += gr1[r2]
                s1_lo = s1_t_lo * mk
                w_hi = cdiv(c1_t_hi * wk, S)
                m0 = 1 + (w_hi // s1_lo)
                best = 0
                for mm in (m0 - 1, m0, m0 + 1):
                    if mm >= 1:
                        num = 2 * mm * s1_lo - w_hi
                        if num > 0:
                            val = num // (mm * (mm + 1))
                            if val > best:
                                best = val
                wt = vmult * kmult
                or_d += wt * best
                if s1_lo > w_hi:
                    or_d1 += wt * (s1_lo - w_hi)
                if 2 * s1_lo > w_hi:
                    or_d2 += wt * ((2 * s1_lo - w_hi) // 2)
        prod_t = eval_generalized_esp(
            base, base_primes, [ep_test], ord_p_all, t, avg_ub_S,
            C1_exact_frac, eps_charge_frac, c2_hi_frac, run_crosscheck=False,
        )
        require(prod_t[7] == Fraction(or_d, ell_test * S_HI), f"b={base} prod vs oracle d mismatch")
        require(prod_t[8] == Fraction(or_d1, ell_test * S_HI), f"b={base} prod vs oracle d1 mismatch")
        require(prod_t[9] == Fraction(or_d2, ell_test * S_HI), f"b={base} prod vs oracle d2 mismatch")

        # (B) Residue-by-residue CRT brute-force check on a chiral D_{t_base} class (if any exist)
        chiral_cand = []
        fallback_cand = []
        for cd, kbs in by_cd_kbs.items():
            rc_fwd = canon_tb_rot(cd)
            rc_rev = canon_tb_rot(rev_tb(cd))
            if rc_fwd != rc_rev:
                orbs = set()
                for kb in kbs:
                    m = 0
                    for r in range(t_base):
                        if math.gcd(kb - pows_tb[r], base_ell) == 1:
                            m |= (1 << r)
                    orbs.add(canon_tb_rot(m))
                if rc_fwd in orbs and rc_rev in orbs:
                    chiral_cand.append((len(kbs), cd, kbs))
            if len(kbs) >= t_base:
                fallback_cand.append((len(kbs), cd, kbs))
        if chiral_cand:
            chiral_cand.sort()
            _, test_cd, test_kbs = chiral_cand[0]
        else:
            fallback_cand.sort()
            _, test_cd, test_kbs = fallback_cand[0]

        pows_test = [pow(base, r, ell_test) for r in range(t)]
        inv_ep_mod_b = pow(ep_test, -1, base_ell)
        bf_d = 0
        bf_d1 = 0
        bf_d2 = 0
        for kb in test_kbs:
            for ke in range(ep_test):
                kf = ke + ep_test * (((kb - ke) * inv_ep_mod_b) % base_ell)
                vf = [r for r in range(t) if math.gcd(kf - pows_test[r], ell_test) == 1]
                mk = len(vf)
                if mk == 0:
                    continue
                wk = sum(G_S[r1][r2] for r1 in vf for r2 in vf)
                s1_lo = s1_t_lo * mk
                w_hi = cdiv(c1_t_hi * wk, S)
                m0 = 1 + (w_hi // s1_lo)
                best = 0
                for mm in (m0 - 1, m0, m0 + 1):
                    if mm >= 1:
                        num = 2 * mm * s1_lo - w_hi
                        if num > 0:
                            val = num // (mm * (mm + 1))
                            if val > best:
                                best = val
                bf_d += best
                if s1_lo > w_hi:
                    bf_d1 += (s1_lo - w_hi)
                if 2 * s1_lo > w_hi:
                    bf_d2 += ((2 * s1_lo - w_hi) // 2)

        ckg_t = {}
        for m, w in raw_ep.items():
            cm = canon_rot_tb(m)
            ckg_t[cm] = ckg_t.get(cm, 0) + w
        col_d, col_d1, col_d2 = _eval_single_vb_orbit(
            test_cd, t_base, n_rep, t, G_S, list(ckg_t.items()), s1_t_lo, c1_t_hi
        )
        require(len(test_kbs) * col_d == bf_d, f"b={base} brute-force CRT d mismatch")
        require(len(test_kbs) * col_d1 == bf_d1, f"b={base} brute-force CRT d1 mismatch")
        require(len(test_kbs) * col_d2 == bf_d2, f"b={base} brute-force CRT d2 mismatch")
        n_oracle_checked = ell_test
        n_crt_checked = len(test_kbs) * ep_test

    # Full production evaluation
    total_d_HI = 0
    total_d1_HI = 0
    total_d2_HI = 0
    for vb_tb, vmult in dih_groups.items():
        orb_d, orb_d1, orb_d2 = _eval_single_vb_orbit(
            vb_tb, t_base, n_rep, t, G_S, ckg_items, s1_fac_lo, c1_fac_hi
        )
        total_d_HI += vmult * orb_d
        total_d1_HI += vmult * orb_d1
        total_d2_HI += vmult * orb_d2

    d_frac = Fraction(total_d_HI, ell * S_HI)
    d1_frac = Fraction(total_d1_HI, ell * S_HI)
    d2_frac = Fraction(total_d2_HI, ell * S_HI)
    return (
        ell, t_base, len(dih_groups), len(kill_groups), len(ckg),
        n_oracle_checked, n_crt_checked, d_frac, d1_frac, d2_frac,
        s1_fac_lo, c1_fac_hi, G_S,
    )


# =============================================================================
# 5. Main Certification Driver (Bases b in {3, 5, 6, 10})
# =============================================================================

def main():
    t_start = time.perf_counter_ns()
    print("=" * 78)
    print("100% PURE EXACT-Q CERTIFIER: GENERALIZED ROMANOV CONSTANTS (b = 3, 5, 6, 10)")
    print("=" * 78)

    P1 = 20000000
    t0 = time.perf_counter_ns()
    spf = build_odd_spf(P1)
    keys_s, vals_hi_s = build_log1p_table_S(200000)
    c2_hi_frac, c2_hi_s = compute_C2_upper_exact_Q(20000)
    t1 = time.perf_counter_ns()
    print(f"[Init] Odd SPF sieve up to P1={P1}, log1p table, C2 <= {fmt_dec_up(c2_hi_s, S_HI, 10)} ({(t1 - t0) // 1000000} ms)")

    C1_exact = Fraction(11754061837036680, 1781072417989817)
    eps_charge = Fraction(1, 1000000)

    # Configurations: (label, base, base_primes, extra_primes)
    # Note: For b=3, we certify BOTH:
    #   - b=3 (total density modulus, t=120): maximizes d(3) > 0.088+
    #   - b=3 (unique-rep modulus, t=72): certifies explicit strictly positive d_1(3) > 0 and d_{<=2}(3) > 0!
    configs = [
        ("b=3 (density, t=120)", 3, [5, 7, 13, 41], [11, 61, 73]),
        ("b=3 (unique,  t=72)",  3, [5, 7, 13, 41], [19, 37, 73, 757]),
        ("b=5 (all,     t=60)",  5, [3, 7, 13, 31], [11, 41, 71, 181]),
        ("b=6 (all,     t=60)",  6, [5, 7, 13, 37, 43], [11, 31, 97, 101]),
        ("b=10 (all,    t=120)", 10, [3, 7, 11, 13, 37], [31, 41, 73, 101, 137]),
    ]

    ord_cache = {}
    results = {}
    for label, b, bp, ep in configs:
        tc0 = time.perf_counter_ns()
        if b not in ord_cache:
            ord_cache[b] = build_verified_prime_orders_base_b(spf, P1, b)
        ord_p_all = ord_cache[b]
        t_ord, divs_t, avg_le_S, tail_ub_S, avg_ub_S = compute_exact_Q_A_ell_base_b(
            b, bp, ep, spf, ord_p_all, keys_s, vals_hi_s, P1=P1
        )
        (
            ell, t_base, n_dih, n_kg, n_ckg, n_or, n_crt,
            d_frac, d1_frac, d2_frac, s1_fac_lo, c1_fac_hi, G_S,
        ) = eval_generalized_esp(
            b, bp, ep, ord_p_all, t_ord, avg_ub_S, C1_exact, eps_charge, c2_hi_frac
        )
        # Direct full-modulus positive unique-representation witness check (exercising d_1 > 0 & d_<=2 > 0)
        pos_witnesses = {
            "b=3 (unique,  t=72)":  (20036464241, [2, 50]),
            "b=5 (all,     t=60)":  (27934561777, [7]),
            "b=6 (all,     t=60)":  (122275730865, [1, 13, 25]),
            "b=10 (all,    t=120)": (104244632361990, [44, 68, 116]),
        }
        if label in pos_witnesses:
            k_wit, exp_vf = pos_witnesses[label]
            vf_wit = [r for r in range(t_ord) if math.gcd(k_wit - pow(b, r, ell), ell) == 1]
            require(vf_wit == exp_vf, f"{label}: witness valid exponents mismatch {vf_wit} != {exp_vf}")
            wk_wit = sum(G_S[r1][r2] for r1 in vf_wit for r2 in vf_wit)
            s1_wit = s1_fac_lo * len(vf_wit)
            w_wit = cdiv(c1_fac_hi * wk_wit, S)
            require(s1_wit > w_wit, f"{label}: full-modulus unique-rep witness failed s1_lo > w_hi")
            require(2 * s1_wit > w_wit, f"{label}: full-modulus <=2-rep witness failed 2*s1_lo > w_hi")
        tc1 = time.perf_counter_ns()
        results[label] = (ell, t_ord, n_dih, d_frac, d1_frac, d2_frac)
        print("-" * 78)
        print(
            f"[{label}] ell_0={ell} (t={t_ord}, tb={t_base}, {n_dih} D_{t_base} x {n_ckg} rot_{t_base} "
            f"kill-mask orbits [from {n_kg}], collapse check: Tier-A oracle {n_or} + Tier-B CRT {n_crt} "
            f"+ 2-prime union PASS, {(tc1 - tc0) // 1000000} ms):"
        )
        print(f"  A_ell(1) <= {fmt_dec_up(avg_ub_S[1], S, 6)} (tail <= {fmt_dec_up(tail_ub_S[1], S, 6)}), "
              f"A_ell({t_ord}) <= {fmt_dec_up(avg_ub_S[t_ord], S, 6)} (tail <= {fmt_dec_up(tail_ub_S[t_ord], S, 6)})")
        print(f"  d({b})    >= {fmt_frac_trunc(d_frac, 8)}   EXACT LOWER BOUND = {d_frac.numerator}/{d_frac.denominator}")
        print(f"  d_1({b})  >= {fmt_frac_trunc(d1_frac, 12)} EXACT LOWER BOUND = {d1_frac.numerator}/{d1_frac.denominator}")
        print(f"  d_<=2({b})>= {fmt_frac_trunc(d2_frac, 10)}   EXACT LOWER BOUND = {d2_frac.numerator}/{d2_frac.denominator}")

    # Locked exact-Q rational lower-bound guards + D_{t_base} class-count regression guards (15 rational equalities)
    expected = {
        "b=3 (density, t=120)": (
            913777865, 120, 30,
            Fraction(80850110267213923003553, 913777865000000000000000),
            Fraction(0, 1),
            Fraction(0, 1),
        ),
        "b=3 (unique,  t=72)": (
            724718450365, 72, 30,
            Fraction(63687520635708672570840307, 724718450365000000000000000),
            Fraction(1057205980525239, 45294903147812500000000000),
            Fraction(1684714850426072727, 45294903147812500000000000),
        ),
        "b=5 (all,     t=60)": (
            49049863863, 60, 16,
            Fraction(4705318248725275829836213, 49049863863000000000000000),
            Fraction(411470910110545419, 16349954621000000000000),
            Fraction(1490340448218992962159, 1021872163812500000000000),
        ),
        "b=6 (all,     t=60)": (
            2418405174185, 60, 18,
            Fraction(8245513357401258671813909, 120920258709250000000000000),
            Fraction(191508094659709413, 37787580846640625000000),
            Fraction(4519234718627791164203, 30230064677312500000000000),
        ),
        "b=10 (all,    t=120)": (
            142648565240181, 120, 11,
            Fraction(785330735864035771148500299, 11887380436681750000000000000),
            Fraction(7261648758661902267981, 742961277292609375000000000),
            Fraction(1778843143027733232789939, 2971845109170437500000000000),
        ),
    }
    for label, (exp_ell, exp_t, exp_ndih, exp_d, exp_d1, exp_d2) in expected.items():
        got_ell, got_t, got_ndih, got_d, got_d1, got_d2 = results[label]
        require(got_ell == exp_ell, f"{label}: ell mismatch {got_ell} != {exp_ell}")
        require(got_t == exp_t, f"{label}: t mismatch {got_t} != {exp_t}")
        require(got_ndih == exp_ndih, f"{label}: D_{{t_base}} class count mismatch {got_ndih} != {exp_ndih}")
        require(got_d == exp_d, f"{label}: exact d mismatch {got_d} != {exp_d}")
        require(got_d1 == exp_d1, f"{label}: exact d1 mismatch {got_d1} != {exp_d1}")
        require(got_d2 == exp_d2, f"{label}: exact d2 mismatch {got_d2} != {exp_d2}")

    # Strict rational decimal milestone guards for all 4 bases (13 strict inequalities)
    require(results["b=3 (density, t=120)"][3] > Fraction(8847895, 100000000), "b=3 d > 0.08847895 failed")
    require(results["b=3 (unique,  t=72)"][3] > Fraction(8787898, 100000000), "b=3 (t=72) d > 0.08787898 failed")
    require(results["b=3 (unique,  t=72)"][4] > Fraction(23, 1000000000000), "b=3 d_1 > 2.3e-11 failed")
    require(results["b=3 (unique,  t=72)"][5] > Fraction(371, 10000000000), "b=3 d_<=2 > 3.71e-8 failed")
    require(results["b=5 (all,     t=60)"][3] > Fraction(9592928, 100000000), "b=5 d > 0.09592928 failed")
    require(results["b=5 (all,     t=60)"][4] > Fraction(2516, 100000000), "b=5 d_1 > 0.00002516 failed")
    require(results["b=5 (all,     t=60)"][5] > Fraction(145844, 100000000), "b=5 d_<=2 > 0.00145844 failed")
    require(results["b=6 (all,     t=60)"][3] > Fraction(6818967, 100000000), "b=6 d > 0.06818967 failed")
    require(results["b=6 (all,     t=60)"][4] > Fraction(506, 100000000), "b=6 d_1 > 0.00000506 failed")
    require(results["b=6 (all,     t=60)"][5] > Fraction(14949, 100000000), "b=6 d_<=2 > 0.00014949 failed")
    require(results["b=10 (all,    t=120)"][3] > Fraction(6606423, 100000000), "b=10 d > 0.06606423 failed")
    require(results["b=10 (all,    t=120)"][4] > Fraction(977, 100000000), "b=10 d_1 > 0.00000977 failed")
    require(results["b=10 (all,    t=120)"][5] > Fraction(59856, 100000000), "b=10 d_<=2 > 0.00059856 failed")

    t_end = time.perf_counter_ns()
    print("=" * 78)
    print(f"TOTAL WALL TIME: {(t_end - t_start) // 1000000} ms")
    print("ALL CHECKS PASSED (ZERO FLOAT, ZERO ASSERT, ZERO TRUE-DIVISION, ZERO EXTERNAL R_0(b)).")


if __name__ == "__main__":
    main()
