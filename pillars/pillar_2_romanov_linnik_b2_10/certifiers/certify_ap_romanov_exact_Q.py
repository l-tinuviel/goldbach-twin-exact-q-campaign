"""
100% Pure Exact-Q Certifier for AP-Restricted Romanov's Theorem (Phase 16):
  Completely self-contained (ZERO external R_0 citations!) Elsholtz-Schlage-Puchta
  lower bounds on the lower asymptotic densities (liminf):
    - AP-restricted Romanov density d(2; q, a) := liminf_{N->infty} #{n <= N : n = p + 2^k, p == a (mod q)} / N,
    - Unique-representation density d_1(2; q, a),
    - At-most-2-representation density d_{<=2}(2; q, a),
  simultaneously for EVERY coprime residue class a (mod q) for all six odd moduli
    q_odd in {3, 5, 7, 13, 15, 17}
  (and, via exact 1-homogeneous scaling by 1 / phi(2^e) and macroscopic subinterval transfer
  in `ap_localized_romanov_proof.md`, simultaneously for every q = 2^e * q_odd including
  q in {6, 10, 12, 14, 20, 24, 28, 30, 60} and every macroscopic subinterval [theta_1, theta_2];
  moduli q = 2^e such as 4 and 8 have odd part 1 and are proved by Theorem 1 via the unrestricted
  upstream certificate!),
  powered by:
    - Our grid_scale=5 uniform prime-difference constant from FROZEN
      `certify_goldbach_233_384_exact_Q.py` (SHA-256 C3BC4F68...):
        C_1 = 11754061837036680 / 1781072417989817 (< 6.599430 < 6.60)
    - Explicit strict epsilon absorption eps_charge = 1 / 1,000,000
    - Exact-Q C_2 upper bound truncated at odd primes <= 20,000
    - Self-contained Proposition 4.6 tail bound at Q_0 = P_1 = 30,000,000
      (with exact d_2 >= 2 exclusion in Piece 2b / T_pp(1b) since P_mid^2 = 9,000,000 < Q_0)
    - Full modulus ell = 3*5*7*11*13*17*31*41*61*151 = 2,988,316,486,155 (t = 120)
    - Runtime verification of exact CRT translation invariance across EVERY coprime residue
      a in (Z/qZ)*, runtime D_120-invariance checks, and a two-tier exact cross-check
      (full-modulus 7,912,905 uncollapsed oracle vs production + CRT brute-force check) on EVERY q!

ZERO floating-point arithmetic anywhere in the entire script; ZERO assert; ZERO true-division
'/' operator; ZERO third-party libraries; 100% anti-`python -O` (`python -B -W error -O` clean).
"""
import bisect
import math
import time
from fractions import Fraction

# Fixed-point integer scale S = 10^12 (exact integer n represents exact rational n / S)
S = 10**12
# High-precision scale for transcendental constants and final density accumulation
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


# =============================================================================
# 1. Exact-Q Transcendental Enclosures (log, exp, C_2, rational roots)
# =============================================================================

def log_small_bounds_hi(p, q):
    """
    Exact interval [lo, hi] at scale S_HI for log(p / q) where 1 <= p/q <= 2.
    Uses log(u) = 2 * sum_{k=0}^{K-1} t^{2k+1} / (2k+1) + R_K,
    with t = (p - q) / (p + q) in [0, 1/3], and 0 <= R_K <= 2 * t^{2K+1} / ((2K+1)*(1 - t^2)).
    """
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
    """Exact interval [ln2_lo, ln2_hi] at scale S_HI via log(2) = log(4/3) + log(3/2)."""
    l1_lo, l1_hi = log_small_bounds_hi(4, 3)
    l2_lo, l2_hi = log_small_bounds_hi(3, 2)
    return l1_lo + l2_lo, l1_hi + l2_hi


LN2_LO_HI, LN2_HI_HI = init_ln2_hi()
LN2_LO_S = LN2_LO_HI // (S_HI // S)
LN2_HI_S = cdiv(LN2_HI_HI, S_HI // S)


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
    """Exact upper bound on log(p / q) at scale S."""
    _, hi = log_rat_bounds_hi(p, q)
    return cdiv(hi, S_HI // S)


def log_rat_lo_S(p, q):
    """Exact lower bound on log(p / q) at scale S."""
    lo, _ = log_rat_bounds_hi(p, q)
    return lo // (S_HI // S)


def exp_small_hi_S(x_s):
    """
    Exact upper bound at scale S on exp(x_s / S) for 0 <= x_s < S (so 0 <= x < 1).
    Uses sum_{k=0}^{5} x^k / k! + x^6 / (720 * (1 - x / 7)).
    """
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
    """
    Exact rational upper bound on the twin-prime constant C_2 = prod_{p>2} (1 - 1/(p-1)^2)
    by truncating the strictly decreasing product at odd primes <= p_limit.
    """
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
    """Exact upper bound at scale S on r^(num8 / 8) for integer r >= 1 and num8 in {2,3,4,5,6}."""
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
    """Exact lower bound at scale S on (n_num / n_den)^(num8 / 8) for n_num >= n_den >= 1."""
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


# =============================================================================
# 2. Exact Prime Sieve & Verified Multiplicative Order ord_p(2) up to P1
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
            require(pow(2, d, p) == 1, f"ord_p(2) verification failed (not 1) at p={p}")
            for f in pfs:
                if d % f == 0:
                    require(pow(2, d // f, p) != 1, f"ord_p(2) not minimal at p={p}, f={f}")
            ord_p_all[p] = d
    return spf, ord_p_all


# =============================================================================
# 3. Pure Exact-Q Log Lookup Tables & Fused Mertens Bucket Structure
# =============================================================================

def build_log1p_table_S(max_int_u=200000):
    """Strictly increasing geometric table of exact upper bounds on log(1 + u) at scale S."""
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
    """Exact upper bound at scale S on log(1 + u_num / u_den) via monotone table."""
    if u_num == 0:
        return 0
    u_hi_s = cdiv(u_num * S, u_den)
    idx = bisect.bisect_left(keys_s, u_hi_s)
    if idx < len(keys_s):
        return vals_hi_s[idx]
    return log_rat_hi_S(u_num + u_den, u_den)


# =============================================================================
# 4. Pure Exact-Q Self-Contained Singular-Series Tail Bound (Proposition 4.6)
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
    """
    Exact count of positive integers m in [lo, hi] (with lo >= 1) satisfying
    gcd(t, m) == go (for go | t). Uses exact period-t block counting (O(t) = O(120)).
    """
    require(lo >= 1, "count_gcd_in_range requires positive-integer lower bound lo >= 1")
    if lo > hi:
        return 0
    # Count in [1, n] minus [1, lo - 1]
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


def compute_exact_Q_A_ell_upper(base_primes, extra_primes, spf, ord_p_all, P1=30000000):
    """
    100% pure exact-Q computation of:
      - Exact upper enclosure of A_{ell, <= Q0}(g) (Q0 = P1),
      - 100% self-contained upper bound on T_ell(g; Q0) via Proposition 4.6
        (with exact d_2 >= 2 exclusion in Piece 2b / T_pp(1b) since P_mid^2 <= Q0).
    Uses exact integer summation for m = 1..M_lim (M_lim = 100,000) and exact
    monotone right-endpoint telescoping on 1% geometric buckets for M_lim < m <= P1,
    eliminating all per-divisor order scans above M_lim in Step 2.
    """
    require(P1 >= 2000000, "Requires P1 >= 2,000,000")
    all_p = sorted(base_primes + extra_primes)
    excl = set(all_p)
    t = 1
    for p in all_p:
        o = ord_p_all[p]
        t = (t // math.gcd(t, o)) * o
    divs_t = [g for g in range(1, t + 1) if t % g == 0]
    Q0 = P1
    M_half = (P1 - 1) // 2

    # 1. Exact finite sum A_{ell, <= Q0}(g) (rounded outward UP at scale S)
    ord_arr = [0] * (M_half + 1)
    phi2_arr = [0] * (M_half + 1)
    ord_arr[0] = 1
    phi2_arr[0] = 1
    avg_le_S = {g: S for g in divs_t}
    for i in range(1, M_half + 1):
        p = spf[i]
        if p == 0:
            q = 2 * i + 1
            if q in excl:
                continue
            o = ord_p_all[q]
            ph = q - 2
            ord_arr[i] = o
            phi2_arr[i] = ph
        else:
            if p in excl:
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

    # 2. Precompute exact-Q tables for Proposition 4.6
    lnP1_lo_s = log_rat_lo_S(P1, 1)
    lnP1_hi_s = log_rat_hi_S(P1, 1)
    log2_Q0_lo_s = (lnP1_lo_s * S) // LN2_HI_S
    log2_Q0_lo_int = log2_Q0_lo_s // S
    require(
        (1 << log2_Q0_lo_int) <= Q0 < (1 << (log2_Q0_lo_int + 1)),
        f"Unexpected floor(log_2(Q0))={log2_Q0_lo_int} for Q0={Q0}",
    )

    keys_s, vals_hi_s = build_log1p_table_S(200000)
    M_lim = 100000
    require(M_lim < P1, "Expected M_lim < P1")

    # Exact gt_small[m] for m = 1..M_lim and 1% geometric hi_buckets for (M_lim, P1]
    gt_small = [S] * (M_lim + 1)
    denom_ex = 2 * (P1 - 2) * lnP1_lo_s
    exp_lim = 5000
    lo = 1
    while lo <= M_lim:
        if lo <= exp_lim:
            hi = lo
            ln_num_hi = log_rat_hi_S(2 * P1 + hi * hi, 1)
            mh = cdiv(101 * ln_num_hi * S, 100 * lnP1_lo_s)
            ex_s = cdiv(hi * (hi + 1) * LN2_HI_S * S, denom_ex)
            ex_hi = exp_small_hi_S(ex_s)
            gt_small[lo] = ex_hi if ex_hi < mh else mh
            lo += 1
        else:
            hi = min(M_lim, max(lo + 1, (lo * 101) // 100))
            ln_num_hi = log_rat_hi_S(2 * P1 + hi * hi, 1)
            mh = cdiv(101 * ln_num_hi * S, 100 * lnP1_lo_s)
            for m in range(lo, hi + 1):
                gt_small[m] = mh
            lo = hi + 1

    hi_buckets = []  # [(b_lo, b_hi, gt_hi, tele_num, tele_den)] where 1/b_lo - 1/(b_hi+1) = (b_hi+1-b_lo)/(b_lo*(b_hi+1))
    b_lo = M_lim + 1
    while b_lo <= P1:
        b_hi = min(P1, max(b_lo + 1, (b_lo * 101) // 100))
        ln_num_hi = log_rat_hi_S(2 * P1 + b_hi * b_hi, 1)
        gt_hi = cdiv(101 * ln_num_hi * S, 100 * lnP1_lo_s)
        hi_buckets.append((b_lo, b_hi, gt_hi, b_hi + 1 - b_lo, b_lo * (b_hi + 1)))
        b_lo = b_hi + 1
    b_ends = [b[1] for b in hi_buckets]
    n_hb = len(hi_buckets)

    # Precompute scaled upper bound gm_small[m] >= S * g_Ferm(m) via Lemma 4.3 for m = 1..M_lim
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
        r = (em_num * LN2_HI_S) // (em_den * lnP1_lo_s)
        if r > 0:
            a0 = P1 - 1 if (P1 - 1) >= (step - 1) else (step - 1)
            b1 = cdiv(r * S, a0)
            ln_term = lookup_log1p_hi_S((r - 1) * step, a0, keys_s, vals_hi_s)
            b2 = cdiv(S, a0) + cdiv(ln_term, step)
            gm_small[m] = b1 if b1 <= b2 else b2

    # Precompute monotone bucket upper bounds on gm(m) for each (bucket bi, go | t)
    # Note: 6 | t (t = 120), so (2 | go <=> 2 | m) and (3 | go <=> 3 | m)!
    require(t % 6 == 0, "Expected 6 | t for bucket gm parity split")
    G4_b_sum = [{go: 0 for go in divs_t} for _ in range(n_hb)]
    G4_b_div_m = [{go: 0 for go in divs_t} for _ in range(n_hb)]
    for bi, (blo, bhi, _, _, _) in enumerate(hi_buckets):
        # Compute monotone upper bound gm_hi for the 3 parity classes: even, odd&3|m, odd&3nmid m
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
            r_hi = (em_num * LN2_HI_S) // (em_den * lnP1_lo_s)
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
    min_d_ord = min(ord_p.values())
    require(min_d_ord >= 7 and min_d_ord <= log2_Q0_lo_int, f"Unexpected min_d_ord={min_d_ord}")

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

    # Group primes <= P1 by order (small <= M_lim exact; > M_lim aggregated per bucket & go!)
    primes_by_e_small = {}
    B_b_primes = [{go: [] for go in divs_t} for _ in range(n_hb)]
    for p, o in ord_p.items():
        if o <= M_lim:
            primes_by_e_small.setdefault(o, []).append(p)
        elif o <= P1:
            bi = bisect.bisect_left(b_ends, o)
            B_b_primes[bi][math.gcd(t, o)].append(p)

    # Group big_ps by order (small <= M_lim exact; > M_lim aggregated per bucket & go!)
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
        """Exact-Q computation of T_filt(g) (m <= M_lim exact + 1% bucket telescoping on (M_lim, P1])."""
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

        # Exact loop for m = 1..M_lim (100,000 steps)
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

        # Exact monotone right-endpoint telescoping on the n_hb (= 574) 1% buckets for M_lim < m <= P1
        M_hb_hi = [0] * n_hb
        above_Mlim_ge2 = 0
        for bi, (blo, bhi, gt_hi, t_num, t_den) in enumerate(hi_buckets):
            # Advance cur_prod across all primes in this bucket with gcd(t, ord) | g
            bp_map = B_b_primes[bi]
            for go in divs_t:
                if g % go == 0:
                    for p in bp_map[go]:
                        cur_prod = -((-(cur_prod * (p - 1))) // (p - 2))
            M_hi = -((-(cur_prod * gt_hi)) // S)
            M_hb_hi[bi] = M_hi
            md_hi = (M_hi - S) if M_hi > S else 0

            # Exact telescoping sum_{m=blo}^{bhi} md(m)/(m*(m+1)) <= md_hi * t_num / t_den
            if md_hi > 0:
                above_Mlim_ge2 += cdiv(md_hi * t_num, t_den)

            # Piece 3 on bucket
            w3_sum_g = 0
            w3_div_g = 0
            for go in divs_t:
                if g % go == 0:
                    w3_sum_g += W3_b_sum[bi][go]
                    w3_div_g += W3_b_div_m[bi][go]
            if w3_div_g > 0 and md_hi > 0:
                p3A += cdiv(md_hi * w3_div_g, S)
            F3 += w3_sum_g  # right-endpoint F3(bhi) >= F3(m) for all m in bucket!
            if F3 > 0 and md_hi > 0:
                p3B += cdiv(md_hi * F3 * t_num, t_den * S)

            # Piece 4 on bucket
            g4_sum_g = 0
            g4_div_g = 0
            for go in divs_t:
                if g % go == 0:
                    g4_sum_g += G4_b_sum[bi][go]
                    g4_div_g += G4_b_div_m[bi][go]
            if g4_div_g > 0:
                p4A += cdiv(M_hi * g4_div_g, S)
            F4 += g4_sum_g  # right-endpoint F4(bhi) >= F4(m) for all m in bucket!
            if F4 > 0:
                p4B += cdiv(M_hi * F4 * t_num, t_den * S)

            if is_full:
                # P3_any & P4_any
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
                # All prime-power ra accumulators on bucket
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

        # Piece 1 & Piece 2a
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
            val = cdiv(prod_tg[num8] * S * S, Q0_pow_lo[num8] * log2_Q0_lo_s)
            if p1_best is None or val < p1_best:
                p1_best = val

        mp_g = [(p, ord_p[p]) for p in mid_ps if g % math.gcd(t, ord_p[p]) == 0]
        p2a = 0
        for p, op in mp_g:
            denom_s = op * S if op * S >= log2_Q0_lo_s else log2_Q0_lo_s
            b_best = None
            qp_map = Qp_pow_lo[p]
            for num8 in num8_list:
                v = cdiv(prod_tg[num8] * S, qp_map[num8])
                if b_best is None or v < b_best:
                    b_best = v
            p2a += cdiv(b_best * S, (p - 2) * denom_s)

        # Piece 2b (since P_mid^2 <= Q0, cofactor d_2 >= 2 ALWAYS!)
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

    # 3. Finish Euler-totient prime-power bounds T_pp(ra) (Proposition 4.6(2))
    T_pp_S = {}
    for ra in all_pps:
        ps_le_mid = [p for p in small_ps + mid_ps if ord_p[p] % ra == 0]
        s1a = 0
        for p in ps_le_mid:
            op = ord_p[p]
            denom_s = op * S if op * S >= log2_Q0_lo_s else log2_Q0_lo_s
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

    # 4. Combine min(g * T_filt(g), Euler-totient bound) for every g | t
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
# 5. Exact-Q AP-Restricted ESP Evaluator (D_24 + rot24 + Two-Tier Cross-Check)
# =============================================================================

def _build_ap_raw_masks(base_ell, pows24, q_odd, a_res):
    """Build exact uncanonicalized 24-bit valid mask array (including 0) for every kb in Z/base_ell Z."""
    require(base_ell % q_odd == 0 and math.gcd(a_res, q_odd) == 1, "Invalid (q_odd, a_res)")
    a_can = a_res % q_odd
    masks = [0] * base_ell
    for kb in range(base_ell):
        m = 0
        for r in range(24):
            v = kb - pows24[r]
            if (v % q_odd) == a_can and math.gcd(v, base_ell) == 1:
                m |= (1 << r)
        masks[kb] = m
    return masks


def _build_ap_dih_groups(base_ell, pows24, q_odd, a_res):
    """Build exact D_24 orbit multiset of 24-bit valid masks for p == a_res (mod q_odd), gcd(p, base_ell) = 1."""
    require(base_ell % q_odd == 0 and math.gcd(a_res, q_odd) == 1, "Invalid (q_odd, a_res)")
    a_can = a_res % q_odd
    full24 = (1 << 24) - 1

    def canon24_rot(m):
        best = m
        x = m
        for _ in range(23):
            x = ((x << 1) & full24) | (x >> 23)
            if x < best:
                best = x
        return best

    def rev24(m):
        res = 0
        for r in range(24):
            if (m >> r) & 1:
                res |= 1 << ((-r) % 24)
        return res

    def canon24_dih(m):
        r1 = canon24_rot(m)
        r2 = canon24_rot(rev24(m))
        return r1 if r1 <= r2 else r2

    dih_groups = {}
    by_cd_kbs = {}
    zero_count = 0
    for kb in range(base_ell):
        m = 0
        for r in range(24):
            v = kb - pows24[r]
            if (v % q_odd) == a_can and math.gcd(v, base_ell) == 1:
                m |= (1 << r)
        if m == 0:
            zero_count += 1
            continue
        cd = canon24_dih(m)
        dih_groups[cd] = dih_groups.get(cd, 0) + 1
        by_cd_kbs.setdefault(cd, []).append(kb)
    require(sum(dih_groups.values()) + zero_count == base_ell, "AP dih_groups count mismatch")
    return dih_groups, by_cd_kbs, zero_count


def _eval_single_vb24_orbit(vb24, ord_base, n_rep, t, G_S, ckg_items, s1_fac_lo, c1_fac_hi):
    """Shared production kernel evaluating one D_24 base pattern across all rot24 kill-mask orbits."""
    vb_mask = 0
    for rep in range(n_rep):
        vb_mask |= (vb24 << (ord_base * rep))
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


def _eval_ap_production(dih_groups, ord_base, n_rep, t, ell, G_S, ckg_items, s1_fac_lo, c1_fac_hi):
    """Production AP-restricted ESP evaluator summing over D_24 base classes x rot24 kill-mask orbits."""
    total_d_HI = 0
    total_d1_HI = 0
    total_d2_HI = 0
    for vb24, vmult in dih_groups.items():
        orb_d, orb_d1, orb_d2 = _eval_single_vb24_orbit(
            vb24, ord_base, n_rep, t, G_S, ckg_items, s1_fac_lo, c1_fac_hi
        )
        total_d_HI += vmult * orb_d
        total_d1_HI += vmult * orb_d1
        total_d2_HI += vmult * orb_d2
    return (
        Fraction(total_d_HI, ell * S_HI),
        Fraction(total_d1_HI, ell * S_HI),
        Fraction(total_d2_HI, ell * S_HI),
    )


def build_rot24_kill_orbits(extra_primes, t, ord_base):
    """Build exact rot24 kill-mask orbits for extra_primes with exhaustive runtime D_t-invariance checks."""
    full_t = (1 << t) - 1
    shift_r = t - ord_base
    n_rep = t // ord_base

    def rot1_t(m):
        return ((m << 1) & full_t) | (m >> (t - 1))

    def rev_t(m):
        res = 0
        for r in range(t):
            if (m >> r) & 1:
                res |= 1 << ((-r) % t)
        return res

    def canon_rot24(m):
        best = m
        x = m
        for _ in range(n_rep - 1):
            x = ((x << ord_base) & full_t) | (x >> shift_r)
            if x < best:
                best = x
        return best

    kill_groups = {0: 1}
    extra_prod = 1
    for ep in extra_primes:
        extra_prod *= ep
        pows_ep = [pow(2, r, ep) for r in range(t)]
        ep_groups = {}
        for kp in range(ep):
            mask = 0
            for r in range(t):
                if pows_ep[r] == kp:
                    mask |= (1 << r)
            ep_groups[mask] = ep_groups.get(mask, 0) + 1
        for m, w in ep_groups.items():
            require(ep_groups.get(rot1_t(m), 0) == w, f"ep={ep} rotation invariance failed")
            require(ep_groups.get(rev_t(m), 0) == w, f"ep={ep} reflection invariance failed")
        new_kg = {}
        for m1, c1 in kill_groups.items():
            for m2, c2 in ep_groups.items():
                m = m1 | m2
                new_kg[m] = new_kg.get(m, 0) + c1 * c2
        kill_groups = new_kg
    require(sum(kill_groups.values()) == extra_prod, "kill_groups sum mismatch")

    ckg = {}
    for m, w in kill_groups.items():
        cm = canon_rot24(m)
        ckg[cm] = ckg.get(cm, 0) + w
    require(sum(ckg.values()) == extra_prod, "ckg sum mismatch")
    return extra_prod, len(kill_groups), list(ckg.items())


def verify_ap_two_tier(base_primes, q_odd, a_res, t, avg_ub_S, G_S, C1_exact_frac, eps_charge_frac, c2_hi_frac):
    """
    Two-tier exact bit-for-bit cross-check for AP-restricted Romanov (p == a_res mod q_odd)
    on extra_test = [11, 31] (ell_t = 7,912,905):
      (A) Full-modulus uncollapsed exact-mask oracle over ALL 7,912,905 residues compared
          directly against the production function _eval_ap_production;
      (B) Residue-by-residue CRT brute-force check over a complete D_24 class (choosing a
          genuinely reflection-sensitive class whenever one exists) vs _eval_single_vb24_orbit.
    """
    extra_test = [11, 31]
    a_can = a_res % q_odd
    base_ell = 1
    for p in base_primes:
        base_ell *= p
    extra_prod_t, _, ckg_t_items = build_rot24_kill_orbits(extra_test, t, 24)
    ell_t = base_ell * extra_prod_t
    all_p = sorted(base_primes + extra_test)
    phi_t = 1
    sn_t = 1
    sd_t = 1
    for p in all_p:
        phi_t *= (p - 1)
        sn_t *= (p - 1)
        sd_t *= (p - 2)
    C1_eff = C1_exact_frac + eps_charge_frac
    ln2_lo_frac = Fraction(LN2_LO_HI, S_HI)
    ln2_hi_frac = Fraction(LN2_HI_HI, S_HI)
    s1_t_frac = frac_div(Fraction(ell_t, t * phi_t), ln2_hi_frac)
    s1_t_lo = (s1_t_frac.numerator * S_HI) // s1_t_frac.denominator
    c1_t_frac = frac_div(
        Fraction(ell_t * sn_t, phi_t * sd_t * t * t) * C1_eff * c2_hi_frac,
        ln2_lo_frac * ln2_lo_frac,
    )
    c1_t_hi = cdiv(c1_t_frac.numerator * S_HI, c1_t_frac.denominator)

    pows24 = [pow(2, r, base_ell) for r in range(24)]
    dih_g, by_cd_kbs, _ = _build_ap_dih_groups(base_ell, pows24, q_odd, a_res)

    # (A) Full-modulus uncollapsed exact-mask oracle over ALL 7,912,905 residues
    raw_base = {}
    for kb in range(base_ell):
        m = 0
        for r in range(24):
            v = kb - pows24[r]
            if (v % q_odd) == a_can and math.gcd(v, base_ell) == 1:
                m |= (1 << r)
        if m != 0:
            raw_base[m] = raw_base.get(m, 0) + 1
    pows_e = [pow(2, r, extra_prod_t) for r in range(t)]
    raw_extra = {}
    for ke in range(extra_prod_t):
        km = 0
        for r in range(t):
            if math.gcd(ke - pows_e[r], extra_prod_t) != 1:
                km |= (1 << r)
        raw_extra[km] = raw_extra.get(km, 0) + 1

    n_rep = t // 24
    or_d = 0
    or_d1 = 0
    or_d2 = 0
    for vb24, vmult in raw_base.items():
        vb_mask = 0
        for rep in range(n_rep):
            vb_mask |= (vb24 << (24 * rep))
        for km, kmult in raw_extra.items():
            eff = vb_mask & (~km)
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

    prod_d, prod_d1, prod_d2 = _eval_ap_production(
        dih_g, 24, n_rep, t, ell_t, G_S, ckg_t_items, s1_t_lo, c1_t_hi
    )
    require(prod_d == Fraction(or_d, ell_t * S_HI), f"q={q_odd}: prod vs oracle d mismatch")
    require(prod_d1 == Fraction(or_d1, ell_t * S_HI), f"q={q_odd}: prod vs oracle d1 mismatch")
    require(prod_d2 == Fraction(or_d2, ell_t * S_HI), f"q={q_odd}: prod vs oracle d2 mismatch")

    # (B) Residue-by-residue CRT brute-force check over a complete D_24 class
    full24 = (1 << 24) - 1

    def canon24_rot(m):
        best = m
        x = m
        for _ in range(23):
            x = ((x << 1) & full24) | (x >> 23)
            if x < best:
                best = x
        return best

    def rev24(m):
        res = 0
        for r in range(24):
            if (m >> r) & 1:
                res |= 1 << ((-r) % 24)
        return res

    chiral_cand = []
    fallback_cand = []
    for cd, kbs in by_cd_kbs.items():
        rc_fwd = canon24_rot(cd)
        rc_rev = canon24_rot(rev24(cd))
        if rc_fwd != rc_rev:
            orbs = set()
            for kb in kbs:
                m = 0
                for r in range(24):
                    v = kb - pows24[r]
                    if (v % q_odd) == a_can and math.gcd(v, base_ell) == 1:
                        m |= (1 << r)
                orbs.add(canon24_rot(m))
            if rc_fwd in orbs and rc_rev in orbs:
                chiral_cand.append((len(kbs), cd, kbs))
        fallback_cand.append((len(kbs), cd, kbs))
    if chiral_cand:
        chiral_cand.sort()
        _, test_cd, test_kbs = chiral_cand[0]
        is_chiral = True
    else:
        fallback_cand.sort()
        _, test_cd, test_kbs = fallback_cand[0]
        is_chiral = False

    pows_full = [pow(2, r, ell_t) for r in range(t)]
    inv_e_mod_b = pow(extra_prod_t, -1, base_ell)
    bf_d = 0
    bf_d1 = 0
    bf_d2 = 0
    for kb in test_kbs:
        for ke in range(extra_prod_t):
            k_full = ke + extra_prod_t * (((kb - ke) * inv_e_mod_b) % base_ell)
            vf = [
                r for r in range(t)
                if ((k_full - pows_full[r]) % q_odd) == a_can
                and math.gcd(k_full - pows_full[r], ell_t) == 1
            ]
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

    col_d, col_d1, col_d2 = _eval_single_vb24_orbit(
        test_cd, 24, n_rep, t, G_S, ckg_t_items, s1_t_lo, c1_t_hi
    )
    vmult = len(test_kbs)
    require(vmult * col_d == bf_d, f"q={q_odd}: CRT brute-force d mismatch")
    require(vmult * col_d1 == bf_d1, f"q={q_odd}: CRT brute-force d1 mismatch")
    require(vmult * col_d2 == bf_d2, f"q={q_odd}: CRT brute-force d2 mismatch")
    return ell_t, len(test_kbs) * extra_prod_t, is_chiral


# =============================================================================
# 6. Main Certification Driver (q_odd in {3, 5, 7, 13, 15, 17})
# =============================================================================

def main():
    t_start = time.perf_counter_ns()
    print("=" * 78)
    print("100% PURE EXACT-Q CERTIFIER: AP-RESTRICTED ROMANOV'S THEOREM (Phase 16)")
    print("=" * 78)

    P1 = 30000000
    t0 = time.perf_counter_ns()
    spf, ord_p_all = build_verified_prime_orders(P1)
    t1 = time.perf_counter_ns()
    print(f"[Step 1] Verified exact ord_p(2) for all {len(ord_p_all)} odd primes <= {P1} ({(t1 - t0) // 1000000} ms)")

    base_primes = [3, 5, 7, 13, 17]
    extra_primes = [11, 31, 41, 61, 151]
    base_ell = 1
    for p in base_primes:
        base_ell *= p
    extra_ell = 1
    for p in extra_primes:
        extra_ell *= p
    ell = base_ell * extra_ell
    require(base_ell == 23205 and extra_ell == 128778991 and math.gcd(base_ell, extra_ell) == 1, "Modulus check failed")
    require(ell == 2988316486155, "ell mismatch")
    require(pow(2, 24, base_ell) == 1 and pow(2, 12, base_ell) != 1 and pow(2, 8, base_ell) != 1, "ord_base=24 failed")

    t_ord, divs_t, avg_le_S, tail_ub_S, avg_ub_S = compute_exact_Q_A_ell_upper(
        base_primes, extra_primes, spf, ord_p_all, P1=P1
    )
    require(t_ord == 120, "Expected t = 120")
    t2 = time.perf_counter_ns()
    print(f"[Step 2] Proposition 4.6 CERTIFIED at Q0=P1={P1}, t={t_ord} ({(t2 - t1) // 1000000} ms)")

    # Build G_S and verify exact D_120 invariance
    G_S = [
        [avg_ub_S[t_ord if r1 == r2 else math.gcd(t_ord, abs(r1 - r2))] for r2 in range(t_ord)]
        for r1 in range(t_ord)
    ]
    for r1 in range(t_ord):
        for r2 in range(t_ord):
            require(G_S[r1][r2] == G_S[(r1 + 1) % t_ord][(r2 + 1) % t_ord], "G_S rot invariance failed")
            require(G_S[r1][r2] == G_S[(-r1) % t_ord][(-r2) % t_ord], "G_S rev invariance failed")

    extra_prod, n_kg, ckg_items = build_rot24_kill_orbits(extra_primes, t_ord, 24)
    require(extra_prod == extra_ell, "extra_prod mismatch")
    c2_hi_frac, c2_hi_s = compute_C2_upper_exact_Q(20000)
    C1_exact = Fraction(11754061837036680, 1781072417989817)
    eps_charge = Fraction(1, 1000000)
    C1_eff = C1_exact + eps_charge
    ln2_lo_frac = Fraction(LN2_LO_HI, S_HI)
    ln2_hi_frac = Fraction(LN2_HI_HI, S_HI)

    all_p = sorted(base_primes + extra_primes)
    phi_ell = 1
    sn = 1
    sd = 1
    for p in all_p:
        phi_ell *= (p - 1)
        sn *= (p - 1)
        sd *= (p - 2)
    s1_fac_frac = frac_div(Fraction(ell, t_ord * phi_ell), ln2_hi_frac)
    s1_fac_lo = (s1_fac_frac.numerator * S_HI) // s1_fac_frac.denominator
    c1_fac_frac = frac_div(
        Fraction(ell * sn, phi_ell * sd * t_ord * t_ord) * C1_eff * c2_hi_frac,
        ln2_lo_frac * ln2_lo_frac,
    )
    c1_fac_hi = cdiv(c1_fac_frac.numerator * S_HI, c1_fac_frac.denominator)

    pows24 = [pow(2, r, base_ell) for r in range(24)]
    t3 = time.perf_counter_ns()
    print(f"[Step 3] Built {len(ckg_items)} rot24 kill-mask orbits [from {n_kg}], C2 <= {fmt_dec_up(c2_hi_s, S_HI, 10)} ({(t3 - t2) // 1000000} ms)")

    # Locked exact-Q rational lower-bound guards + production D_24 class-count guards + strict decimal guards
    expected_ap = {
        3: (
            16,
            Fraction(11331487202468354681215909, 135832567552500000000000000),
            Fraction(16091863410281097, 2169219284375000000000),
            Fraction(23567787510736403788481, 62256593461562500000000000),
            Fraction(8342246, 100000000),
            Fraction(741, 100000000),
            Fraction(37855, 100000000),
        ),
        5: (
            6,
            Fraction(11587295374526562898308287, 186769780384687500000000000),
            Fraction(16091863410281097, 1084609642187500000000),
            Fraction(23565805090429953224801, 31128296730781250000000000),
            Fraction(6204052, 100000000),
            Fraction(1483, 100000000),
            Fraction(75705, 100000000),
        ),
        7: (
            11,
            Fraction(46134873234629639773774011, 996105495385000000000000000),
            Fraction(67922286666146599803, 1245131869231250000000000),
            Fraction(46419363634645791496647, 24902637384625000000000000),
            Fraction(4631524, 100000000),
            Fraction(5455, 100000000),
            Fraction(186403, 100000000),
        ),
        13: (
            2,
            Fraction(2466949635224632450029, 62758662763671875000000),
            Fraction(13583384304149991537, 77820741826953125000000),
            Fraction(46117731402656034129003, 7782074182695312500000000),
            Fraction(3930851, 100000000),
            Fraction(17454, 100000000),
            Fraction(592614, 100000000),
        ),
        15: (
            6,
            Fraction(11587295374526562898308287, 373539560769375000000000000),
            Fraction(16091863410281097, 2169219284375000000000),
            Fraction(23565805090429953224801, 62256593461562500000000000),
            Fraction(3102026, 100000000),
            Fraction(741, 100000000),
            Fraction(37852, 100000000),
        ),
        17: (
            3,
            Fraction(18538261490453470070243, 729569454627685546875000),
            Fraction(647926185896042577, 11117248832421875000000),
            Fraction(400989361774490106361, 189806687382812500000000),
            Fraction(2540986, 100000000),
            Fraction(5828, 100000000),
            Fraction(211261, 100000000),
        ),
    }

    moduli = [3, 5, 7, 13, 15, 17]
    for q_odd in moduli:
        tq0 = time.perf_counter_ns()
        dih_ref, _, _ = _build_ap_dih_groups(base_ell, pows24, q_odd, 1)
        exp_ndih, exp_d, exp_d1, exp_d2, thr_d, thr_d1, thr_d2 = expected_ap[q_odd]
        require(len(dih_ref) == exp_ndih, f"q={q_odd}: expected {exp_ndih} D_24 classes, got {len(dih_ref)}")
        # Exhaustive raw 24-bit mask CRT translation check (Lemma 2.2) across EVERY kb and EVERY coprime a (including empty masks)
        raw_ref = _build_ap_raw_masks(base_ell, pows24, q_odd, 1)
        ell_prime = base_ell // q_odd
        inv_ep_mod_q = pow(ell_prime, -1, q_odd)
        coprime_as = [a for a in range(1, q_odd) if math.gcd(a, q_odd) == 1]
        for a in coprime_as[1:]:
            raw_a = _build_ap_raw_masks(base_ell, pows24, q_odd, a)
            shift_crt = (((a - 1) * inv_ep_mod_q) % q_odd) * ell_prime
            for kb in range(base_ell):
                psi_kb = (kb + shift_crt) % base_ell
                require(raw_a[psi_kb] == raw_ref[kb], f"Raw CRT mask bijection failed at q={q_odd}, a={a}, kb={kb}")
        # Two-tier full-modulus oracle + CRT class-total verification
        ell_t, n_bf, is_chiral = verify_ap_two_tier(
            base_primes, q_odd, 1, t_ord, avg_ub_S, G_S, C1_exact, eps_charge, c2_hi_frac
        )
        if q_odd in (3, 7):
            require(is_chiral, f"q={q_odd}: expected chiral Tier-B class")
        # Production certification at full ell = 2,988,316,486,155
        d_frac, d1_frac, d2_frac = _eval_ap_production(
            dih_ref, 24, t_ord // 24, t_ord, ell, G_S, ckg_items, s1_fac_lo, c1_fac_hi
        )
        tq1 = time.perf_counter_ns()
        require(d_frac == exp_d, f"q={q_odd}: exact d mismatch {d_frac} != {exp_d}")
        require(d1_frac == exp_d1, f"q={q_odd}: exact d1 mismatch {d1_frac} != {exp_d1}")
        require(d2_frac == exp_d2, f"q={q_odd}: exact d2 mismatch {d2_frac} != {exp_d2}")
        require(d_frac > thr_d, f"q={q_odd}: strict d > {thr_d} failed")
        require(d1_frac > thr_d1, f"q={q_odd}: strict d1 > {thr_d1} failed")
        require(d2_frac > thr_d2, f"q={q_odd}: strict d2 > {thr_d2} failed")
        print("-" * 78)
        print(
            f"[q={q_odd:2d}] ALL {len(coprime_as)} coprime residues IDENTICAL ({len(dih_ref)} D_24 classes, "
            f"oracle {ell_t} + CRT {n_bf} [chiral={is_chiral}] PASS, {(tq1 - tq0) // 1000000} ms):"
        )
        print(f"  d(2; q={q_odd:2d}, a)    >= {fmt_dec_trunc((d_frac.numerator * S_HI) // d_frac.denominator, S_HI, 8)}  EXACT LOWER BOUND = {d_frac.numerator}/{d_frac.denominator}")
        print(f"  d_1(2; q={q_odd:2d}, a)  >= {fmt_dec_trunc((d1_frac.numerator * S_HI) // d1_frac.denominator, S_HI, 8)}  EXACT LOWER BOUND = {d1_frac.numerator}/{d1_frac.denominator}")
        print(f"  d_<=2(2; q={q_odd:2d}, a)>= {fmt_dec_trunc((d2_frac.numerator * S_HI) // d2_frac.denominator, S_HI, 8)}  EXACT LOWER BOUND = {d2_frac.numerator}/{d2_frac.denominator}")

    t_end = time.perf_counter_ns()
    print("=" * 78)
    print(f"TOTAL WALL TIME: {(t_end - t_start) // 1000000} ms")
    print("ALL RUNTIME CHECKS PASSED (ZERO EXTERNAL R_0; SOURCE AST PURITY VERIFIED EXTERNALLY).")


if __name__ == "__main__":
    main()