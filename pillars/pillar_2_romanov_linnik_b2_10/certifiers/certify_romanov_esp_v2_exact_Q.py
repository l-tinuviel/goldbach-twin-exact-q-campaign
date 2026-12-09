"""
100% Pure Exact-Q Certifier for Romanov's Constant v2 (Phase 12):
  1. Completely self-contained (ZERO external R_0 citations!) Elsholtz-Schlage-Puchta
     lower bound for Romanov's constant d_bar({p + 2^k}), powered by:
       - Our grid_scale=5 uniform prime-difference constant from FROZEN
         `certify_goldbach_233_384_exact_Q.py` (SHA-256 C3BC4F68...):
           C_1 = 11754061837036680 / 1781072417989817 (< 6.599430 < 6.60!)
       - Explicit strict epsilon absorption eps_charge = 1 / 1,000,000
       - Exact-Q C_2 upper bound truncated at odd primes <= 20,000
       - Self-contained Proposition 4.6 tail bound at Q_0 = P_1 = 30,000,000
         (with exact d_2 >= 2 exclusion in Piece 2b / T_pp(1b) since P_mid^2 = 9,000,000 < Q_0)
       - Exact modulus ell = 3*5*7*11*13*17*31*41*61*151 = 2,988,316,486,155 (t = 120)
       - Exact Dihedral D_24 (54 base classes) + cyclic rot24 (5-fold) symmetry collapse,
         backed by runtime verification of D_120-invariance of G_S and every prime kill-mask
         factor AND an exact bit-for-bit brute-force CRT full-orbit cross-check!
  2. Simultaneous 100% pure exact-Q lower bounds on:
       - Unique-representation Romanov density d_1 := d_bar({n : r(n) = 1})
         via 1_{r = 1} >= r - r(r - 1),
       - At-most-2-representation Romanov density d_{<=2} := d_bar({n : 1 <= r(n) <= 2})
         via 1_{1 <= r <= 2} >= (2*r - r(r - 1)) / 2.

ZERO floating-point arithmetic anywhere in the entire script; ZERO assert; ZERO true-division
'/' operator; ZERO third-party libraries; 100% anti-`python -O` (`python -B -W error -O` clean).

Analytic proof obligations are established in:
  - `uniform_lt330_and_romanov_v2_proof.md` (Phase 12)
  - `romanov_chi_233_384_proof.md` (FROZEN Codex Round 3 ACCEPT, 0/0/0)
  - `goldbach_233_384_bridge_proof.md` & `certify_goldbach_233_384_exact_Q.py` (FROZEN Codex Round 4 ACCEPT, 0/0/0)
  - `a2_233_384_spectral_proof.md` (FROZEN Codex Round 5 ACCEPT, 0/0/0)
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
    Exact count of integers m in [lo, hi] with gcd(t, m) == go (for go | t).
    Uses exact period-t block counting (O(t) = O(120)).
    """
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
# 5. Exact-Q Elsholtz-Schlage-Puchta Density Certification (D_24 + rot24)
# =============================================================================

def eval_esp_with_dihedral_collapse(base_primes, extra_primes, t, avg_ub_S, C1_exact_frac, eps_charge_frac, c2_limit=20000):
    """
    100% pure exact-Q evaluation of:
      - Romanov density d_bar({r(n) >= 1}) via Pintz Lemma 3,
      - Unique-representation density d_1 = d_bar({r(n) = 1}) via r - r(r-1),
      - At-most-2-representation density d_{<=2} = d_bar({1 <= r(n) <= 2}) via (2r - r(r-1))/2,
    using exact D_24 dihedral collapse on base_ell and exact cyclic rot24 collapse on extra_primes,
    with runtime verification of D_t-invariance of G_S and every prime kill-mask factor.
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
    base_ell = 1
    for p in base_primes:
        base_ell *= p

    # Verify exact multiplicative order ord_{base_ell}(2) = 24 and 24 | t
    ord_base = 24
    require(pow(2, ord_base, base_ell) == 1, "base_ell order check failed")
    require(pow(2, ord_base // 2, base_ell) != 1, "base_ell order minimality (12) failed")
    require(pow(2, ord_base // 3, base_ell) != 1, "base_ell order minimality (8) failed")
    require(t % ord_base == 0, "t must be a multiple of 24")
    n_rep = t // ord_base

    c2_hi_frac, c2_hi_s = compute_C2_upper_exact_Q(c2_limit)
    C1_eff = C1_exact_frac + eps_charge_frac
    ln2_lo_frac = Fraction(LN2_LO_HI, S_HI)
    ln2_hi_frac = Fraction(LN2_HI_HI, S_HI)

    s1_fac_frac = frac_div(Fraction(ell, t * phi_ell), ln2_hi_frac)
    s1_fac_lo = (s1_fac_frac.numerator * S_HI) // s1_fac_frac.denominator

    c1_fac_frac = frac_div(
        Fraction(ell * sing_num, phi_ell * sing_den * t * t) * C1_eff * c2_hi_frac,
        ln2_lo_frac * ln2_lo_frac,
    )
    c1_fac_hi = cdiv(c1_fac_frac.numerator * S_HI, c1_fac_frac.denominator)

    G_S = [
        [avg_ub_S[t if r1 == r2 else math.gcd(t, abs(r1 - r2))] for r2 in range(t)]
        for r1 in range(t)
    ]

    # Runtime verification of exact D_t invariance of G_S (rotation +1 and reflection -r mod t)
    for r1 in range(t):
        for r2 in range(t):
            require(
                G_S[r1][r2] == G_S[(r1 + 1) % t][(r2 + 1) % t],
                "G_S rotation invariance failed",
            )
            require(
                G_S[r1][r2] == G_S[(-r1) % t][(-r2) % t],
                "G_S reflection invariance failed",
            )

    full_t = (1 << t) - 1
    shift_r = t - ord_base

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

    # Build exact kill_groups for extra_primes and verify D_t invariance of each prime factor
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
        # Verify D_t invariance of ep_groups explicitly
        for m, w in ep_groups.items():
            require(ep_groups.get(rot1_t(m), 0) == w, f"ep={ep} rotation invariance failed")
            require(ep_groups.get(rev_t(m), 0) == w, f"ep={ep} reflection invariance failed")
        new_kg = {}
        for m1, c1 in kill_groups.items():
            for m2, c2 in ep_groups.items():
                m = m1 | m2
                new_kg[m] = new_kg.get(m, 0) + c1 * c2
        kill_groups = new_kg

    require(sum(kill_groups.values()) == extra_prod, "kill_groups multiplicity sum mismatch")

    # Collapse kill_groups by rot24 (exact since vb_mask is 24-periodic and G_S is rot24-invariant!)
    ckg = {}
    for m, w in kill_groups.items():
        cm = canon_rot24(m)
        ckg[cm] = ckg.get(cm, 0) + w
    require(sum(ckg.values()) == extra_prod, "ckg multiplicity sum mismatch")
    ckg_items = list(ckg.items())

    # Collapse base_ell residues by D_24 canonicalization of their 24-bit valid pattern vb24
    pows24 = [pow(2, r, base_ell) for r in range(ord_base)]
    full24 = (1 << ord_base) - 1

    def canon24_rot(m):
        best = m
        x = m
        for _ in range(ord_base - 1):
            x = ((x << 1) & full24) | (x >> (ord_base - 1))
            if x < best:
                best = x
        return best

    def rev24(m):
        res = 0
        for r in range(ord_base):
            if (m >> r) & 1:
                res |= 1 << ((-r) % ord_base)
        return res

    def canon24_dih(m):
        r1 = canon24_rot(m)
        r2 = canon24_rot(rev24(m))
        return r1 if r1 <= r2 else r2

    dih_groups = {}
    zero_count = 0
    for kb in range(base_ell):
        m = 0
        for r in range(ord_base):
            if math.gcd(kb - pows24[r], base_ell) == 1:
                m |= (1 << r)
        if m == 0:
            zero_count += 1
            continue
        cd = canon24_dih(m)
        dih_groups[cd] = dih_groups.get(cd, 0) + 1
    require(sum(dih_groups.values()) + zero_count == base_ell, "dih_groups count mismatch")
    require(math.gcd(base_ell, extra_prod) == 1, "base_ell and extra_prod must be coprime")
    require(ell == base_ell * extra_prod, "CRT modulus factorization mismatch")

    # Full exact evaluation across all D_24 base classes x rot24 kill-mask orbits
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

    d_frac = Fraction(total_d_HI, ell * S_HI)
    d_s = total_d_HI // ell
    d1_frac = Fraction(total_d1_HI, ell * S_HI)
    d1_s = total_d1_HI // ell
    d2_frac = Fraction(total_d2_HI, ell * S_HI)
    d2_s = total_d2_HI // ell
    return (
        ell, len(dih_groups), len(kill_groups), len(ckg), c2_hi_s,
        d_frac, d_s, d1_frac, d1_s, d2_frac, d2_s,
    )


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
        # Pintz Lemma 3: max_{m>=1} (2*m*s1 - w) / (m*(m+1))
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
        # Unique representation (r == 1): 1_{r=1} >= r - r(r-1)
        if s1_lo > w_hi:
            orb_d1 += mult * (s1_lo - w_hi)
        # At most 2 representations (1 <= r <= 2): 1_{1<=r<=2} >= (2*r - r(r-1)) / 2
        if 2 * s1_lo > w_hi:
            orb_d2 += mult * ((2 * s1_lo - w_hi) // 2)
    return orb_d, orb_d1, orb_d2


def verify_dihedral_and_rot24_brute_force(base_primes, t, avg_ub_S, C1_exact_frac, eps_charge_frac):
    """
    Two-tier independent bit-for-bit cross-check on extra_test = [11, 31] (ell_t = 7,912,905):
      (A) Full-modulus uncollapsed exact-mask oracle (NO dihedral quotient, NO rot24 quotient,
          direct quadratic sum without incremental row_s subtraction) across ALL 7,912,905 residues
          compared directly against the PRODUCTION function eval_esp_with_dihedral_collapse(...);
      (B) Residue-by-residue CRT brute-force check over a genuinely reflection-sensitive D_24 class
          (verified canon24_rot(rev24(mask)) != canon24_rot(mask), containing residues from BOTH
          rotation orbits!) compared against _eval_single_vb24_orbit(...).
    """
    extra_test = [11, 31]
    base_ell = 1
    for p in base_primes:
        base_ell *= p
    extra_prod = 11 * 31
    ell_t = base_ell * extra_prod
    all_p = sorted(base_primes + extra_test)
    phi_ell = 1
    sing_num = 1
    sing_den = 1
    for p in all_p:
        phi_ell *= (p - 1)
        sing_num *= (p - 1)
        sing_den *= (p - 2)
    c2_hi_frac, _ = compute_C2_upper_exact_Q(20000)
    C1_eff = C1_exact_frac + eps_charge_frac
    ln2_lo_frac = Fraction(LN2_LO_HI, S_HI)
    ln2_hi_frac = Fraction(LN2_HI_HI, S_HI)
    s1_fac_frac = frac_div(Fraction(ell_t, t * phi_ell), ln2_hi_frac)
    s1_fac_lo = (s1_fac_frac.numerator * S_HI) // s1_fac_frac.denominator
    c1_fac_frac = frac_div(
        Fraction(ell_t * sing_num, phi_ell * sing_den * t * t) * C1_eff * c2_hi_frac,
        ln2_lo_frac * ln2_lo_frac,
    )
    c1_fac_hi = cdiv(c1_fac_frac.numerator * S_HI, c1_fac_frac.denominator)
    G_S = [
        [avg_ub_S[t if r1 == r2 else math.gcd(t, abs(r1 - r2))] for r2 in range(t)]
        for r1 in range(t)
    ]

    # (A) Full-modulus uncollapsed exact-mask oracle over ALL 7,912,905 residues vs PRODUCTION evaluator
    pows24 = [pow(2, r, base_ell) for r in range(24)]
    raw_base = {}
    for kb in range(base_ell):
        m = 0
        for r in range(24):
            if math.gcd(kb - pows24[r], base_ell) == 1:
                m |= (1 << r)
        if m != 0:
            raw_base[m] = raw_base.get(m, 0) + 1

    pows_e = [pow(2, r, extra_prod) for r in range(t)]
    raw_extra = {}
    for ke in range(extra_prod):
        km = 0
        for r in range(t):
            if math.gcd(ke - pows_e[r], extra_prod) != 1:
                km |= (1 << r)
        raw_extra[km] = raw_extra.get(km, 0) + 1
    require(sum(raw_extra.values()) == extra_prod, "raw_extra count mismatch")

    n_rep = t // 24
    oracle_d = 0
    oracle_d1 = 0
    oracle_d2 = 0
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
            w_tot = vmult * kmult
            oracle_d += w_tot * best
            if s1_lo > w_hi:
                oracle_d1 += w_tot * (s1_lo - w_hi)
            if 2 * s1_lo > w_hi:
                oracle_d2 += w_tot * ((2 * s1_lo - w_hi) // 2)

    prod_res = eval_esp_with_dihedral_collapse(
        base_primes, extra_test, t, avg_ub_S, C1_exact_frac, eps_charge_frac, c2_limit=20000
    )
    require(prod_res[1] == 54, f"Expected 54 D_24 production classes (regression check on reflection), got {prod_res[1]}")
    require(
        prod_res[5] == Fraction(oracle_d, ell_t * S_HI),
        f"Production vs full-modulus oracle d mismatch: {prod_res[5]} != {Fraction(oracle_d, ell_t * S_HI)}",
    )
    require(
        prod_res[7] == Fraction(oracle_d1, ell_t * S_HI),
        f"Production vs full-modulus oracle d1 mismatch: {prod_res[7]} != {Fraction(oracle_d1, ell_t * S_HI)}",
    )
    require(
        prod_res[9] == Fraction(oracle_d2, ell_t * S_HI),
        f"Production vs full-modulus oracle d2 mismatch: {prod_res[9]} != {Fraction(oracle_d2, ell_t * S_HI)}",
    )

    # (B) Residue-by-residue CRT brute-force checks on TWO classes:
    #     (B1) a genuinely reflection-sensitive D_24 class (mask=102939, both rotation orbits present),
    #     (B2) the singleton D_24 class (mask=1, 24 masks, 48 base residues, exercising strictly positive d_1 and d_<=2!).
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

    by_cd = {}
    for kb in range(base_ell):
        m = 0
        for r in range(24):
            if math.gcd(kb - pows24[r], base_ell) == 1:
                m |= (1 << r)
        if m != 0:
            cd = canon24_dih(m)
            by_cd.setdefault(cd, []).append((kb, canon24_rot(m)))

    cand = []
    for cd, pairs in by_cd.items():
        rc_rev = canon24_rot(rev24(cd))
        rc_fwd = canon24_rot(cd)
        if rc_rev != rc_fwd:
            orbits_present = set(rc for _, rc in pairs)
            if rc_fwd in orbits_present and rc_rev in orbits_present:
                cand.append((len(pairs), cd, [kb for kb, _ in pairs]))
    require(len(cand) > 0, "Expected at least one genuinely reflection-sensitive D_24 class")
    cand.sort()
    _, chiral_cd, chiral_kbs = cand[0]
    require(
        canon24_rot(rev24(chiral_cd)) != canon24_rot(chiral_cd),
        "Selected chiral test class must be genuinely reflection-sensitive",
    )
    require(1 in by_cd, "Expected singleton D_24 class mask=1")
    singleton_kbs = [kb for kb, _ in by_cd[1]]
    require(len(singleton_kbs) == 48, f"Expected 48 residues in singleton class, got {len(singleton_kbs)}")

    pows_full = [pow(2, r, ell_t) for r in range(t)]
    inv_e_mod_b = pow(extra_prod, -1, base_ell)
    full_t = (1 << t) - 1
    shift_r = t - 24

    def canon_rot24(m):
        best = m
        x = m
        for _ in range(n_rep - 1):
            x = ((x << 24) & full_t) | (x >> shift_r)
            if x < best:
                best = x
        return best

    ckg = {}
    for m, w in raw_extra.items():
        cm = canon_rot24(m)
        ckg[cm] = ckg.get(cm, 0) + w
    ckg_list = list(ckg.items())

    for tag, t_cd, t_kbs, need_pos_d1 in (
        ("chiral", chiral_cd, chiral_kbs, False),
        ("singleton", 1, singleton_kbs, True),
    ):
        bf_d = 0
        bf_d1 = 0
        bf_d2 = 0
        for kb in t_kbs:
            for ke in range(extra_prod):
                k_full = ke + extra_prod * (((kb - ke) * inv_e_mod_b) % base_ell)
                vf = [r for r in range(t) if math.gcd(k_full - pows_full[r], ell_t) == 1]
                mk = len(vf)
                if mk == 0:
                    continue
                wk = sum(G_S[r1][r2] for r1 in vf for r2 in vf)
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
                bf_d += best
                if s1_lo > w_hi:
                    bf_d1 += (s1_lo - w_hi)
                if 2 * s1_lo > w_hi:
                    bf_d2 += ((2 * s1_lo - w_hi) // 2)
        if need_pos_d1:
            require(bf_d1 > 0 and bf_d2 > 0, f"{tag} CRT test expected positive d_1 and d_<=2")
        else:
            require(bf_d1 == 0 and bf_d2 == 0, f"{tag} CRT test expected zero d_1 and d_<=2")
        col_d, col_d1, col_d2 = _eval_single_vb24_orbit(
            t_cd, 24, n_rep, t, G_S, ckg_list, s1_fac_lo, c1_fac_hi
        )
        vmult = len(t_kbs)
        require(vmult * col_d == bf_d, f"{tag} CRT d mismatch: {vmult * col_d} != {bf_d}")
        require(vmult * col_d1 == bf_d1, f"{tag} CRT d1 mismatch: {vmult * col_d1} != {bf_d1}")
        require(vmult * col_d2 == bf_d2, f"{tag} CRT d2 mismatch: {vmult * col_d2} != {bf_d2}")
    return ell_t, len(chiral_kbs), len(singleton_kbs), extra_prod, chiral_cd


# =============================================================================
# 6. Main Certification Driver
# =============================================================================

def main():
    t_start = time.perf_counter_ns()
    print("=" * 78)
    print("100% PURE EXACT-Q CERTIFIER: ROMANOV'S CONSTANT v2 (P1=30M, C1<6.599430)")
    print("=" * 78)
    print(f"Fixed-point scales: S = {S}, S_HI = {S_HI}")
    print(f"Exact log(2) enclosure: [{fmt_dec_trunc(LN2_LO_HI, S_HI, 12)}, {fmt_dec_up(LN2_HI_HI, S_HI, 12)}]")

    P1 = 30000000
    t0 = time.perf_counter_ns()
    spf, ord_p_all = build_verified_prime_orders(P1)
    t1 = time.perf_counter_ns()
    print(
        f"[Step 1] Verified exact ord_p(2) for all {len(ord_p_all)} odd primes <= {P1} "
        f"({(t1 - t0) // 1000000} ms)"
    )

    base_primes = [3, 5, 7, 13, 17]
    extra_primes = [11, 31, 41, 61, 151]
    base_ell_chk = 1
    for p in base_primes:
        base_ell_chk *= p
    extra_ell_chk = 1
    for p in extra_primes:
        extra_ell_chk *= p
    require(base_ell_chk == 23205, f"base_ell mismatch: {base_ell_chk}")
    require(extra_ell_chk == 128778991, f"extra_ell mismatch: {extra_ell_chk}")
    require(math.gcd(base_ell_chk, extra_ell_chk) == 1, "base_ell and extra_ell not coprime")
    require(base_ell_chk * extra_ell_chk == 2988316486155, "ell mismatch")
    t_ord, divs_t, avg_le_S, tail_ub_S, avg_ub_S = compute_exact_Q_A_ell_upper(
        base_primes, extra_primes, spf, ord_p_all, P1=P1
    )
    t2 = time.perf_counter_ns()
    print(
        f"[Step 2] Proposition 4.6 CERTIFIED (ZERO external R_0 citations, Q0=P1={P1}, t={t_ord}, "
        f"{(t2 - t1) // 1000000} ms):"
    )
    for g in (1, 2, 3, 4, 5, 6, 8, 12, 24, 60, 120):
        print(
            f"    g={g:3d}: A_<=Q0 <= {fmt_dec_up(avg_le_S[g], S, 6)}, "
            f"tail <= {fmt_dec_up(tail_ub_S[g], S, 6)}, "
            f"A_ell(g) <= {fmt_dec_up(avg_ub_S[g], S, 6)}"
        )

    # Exact C_1 from FROZEN certify_goldbach_233_384_exact_Q.py at grid_scale = 5
    C1_exact = Fraction(11754061837036680, 1781072417989817)
    eps_charge = Fraction(1, 1000000)  # Strict explicit +10^-6 epsilon absorption

    # Step 3: Two-tier exact cross-check (full-modulus 7,912,905 oracle vs production + chiral & singleton CRT)
    t3a = time.perf_counter_ns()
    ell_t, n_chiral_kbs, n_sing_kbs, n_kes, target_cd = verify_dihedral_and_rot24_brute_force(
        base_primes, t_ord, avg_ub_S, C1_exact, eps_charge
    )
    t3b = time.perf_counter_ns()
    print(
        f"[Step 3] Two-tier exact cross-check PASS: (A) full-modulus oracle vs production over all "
        f"{ell_t} residues + (B1) chiral CRT brute-force (mask={target_cd}, "
        f"{n_chiral_kbs} kb x {n_kes} ke = {n_chiral_kbs * n_kes} residues, exact match on d, d_1=0, d_<=2=0) "
        f"+ (B2) singleton CRT brute-force (mask=1, {n_sing_kbs} kb x {n_kes} ke = {n_sing_kbs * n_kes} residues, "
        f"exact match with positive d_1 and d_<=2) ({(t3b - t3a) // 1000000} ms)"
    )

    # Step 4: Full production certification at ell = 3*5*7*11*13*17*31*41*61*151
    (
        ell, n_dih, n_kg, n_ckg, c2_hi_s,
        d_frac, d_s, d1_frac, d1_s, d2_frac, d2_s,
    ) = eval_esp_with_dihedral_collapse(
        base_primes, extra_primes, t_ord, avg_ub_S, C1_exact, eps_charge, c2_limit=20000
    )
    t4 = time.perf_counter_ns()

    giraudin_2026_s = 11096505 * (S_HI // 100000000)  # 0.11096505
    jt_proj_s = 12532 * (S_HI // 100000)              # 0.12532
    prev_frozen_s = 12700849 * (S_HI // 100000000)    # 0.12700849 (frozen Package #4)
    target_d_s = 12947755 * (S_HI // 100000000)       # 0.12947755
    target_d1_s = 741 * (S_HI // 100000000)           # 0.00000741
    target_d2_s = 37855 * (S_HI // 100000000)         # 0.00037855

    expected_d_frac = Fraction(27637136614706197706999447, 213451177582500000000000000)
    expected_d1_frac = Fraction(16091863410281097, 2169219284375000000000)
    expected_d2_frac = Fraction(23567787510736403788481, 62256593461562500000000000)

    require(n_dih == 54, f"Expected 54 D_24 classes in production (reflection guard), got {n_dih}")
    require(d_s > giraudin_2026_s, "Failed to beat 0.11096505")
    require(d_s > jt_proj_s, "Failed to beat JT Sec. 4.2 projection 0.12532")
    require(d_s > prev_frozen_s, "Failed to beat frozen Package #4 0.12700849")
    require(d_frac > Fraction(12947755, 100000000), f"Failed strict d_cert > 0.12947755: got {d_frac}")
    require(d1_frac > Fraction(741, 100000000), f"Failed strict d_1 > 0.00000741: got {d1_frac}")
    require(d2_frac > Fraction(37855, 100000000), f"Failed strict d_<=2 > 0.00037855: got {d2_frac}")
    require(d_frac == expected_d_frac, f"Exact d_cert mismatch: got {d_frac}")
    require(d1_frac == expected_d1_frac, f"Exact d_1 mismatch: got {d1_frac}")
    require(d2_frac == expected_d2_frac, f"Exact d_<=2 mismatch: got {d2_frac}")

    print("-" * 78)
    print(
        f"[Step 4] Romanov v2 CERTIFIED at ell = {ell} (t = {t_ord}, "
        f"{n_dih} D_24 classes x {n_ckg} rot24 kill-mask orbits [from {n_kg}], "
        f"{(t4 - t3b) // 1000000} ms):"
    )
    print(f"  Input C_1 (exact)                  = {C1_exact.numerator}/{C1_exact.denominator} (< 6.599430 < 6.60)")
    print(f"  Strict eps absorption              = +{eps_charge.numerator}/{eps_charge.denominator} (= +0.000001)")
    print(f"  Exact C_2 upper bound              = {fmt_dec_up(c2_hi_s, S_HI, 10)}")
    print(f"  EXACT RATIONAL LOWER BOUND d_cert  = {d_frac.numerator}/{d_frac.denominator}")
    print(f"  CERTIFIED ROMANOV                  : d_bar   >= {fmt_dec_trunc(d_s, S_HI, 8)}")
    print(f"  EXACT RATIONAL LOWER BOUND d_1     = {d1_frac.numerator}/{d1_frac.denominator}")
    print(f"  CERTIFIED UNIQUE REP               : d_1     >= {fmt_dec_trunc(d1_s, S_HI, 8)}")
    print(f"  EXACT RATIONAL LOWER BOUND d_<=2   = {d2_frac.numerator}/{d2_frac.denominator}")
    print(f"  CERTIFIED <=2 REPS                 : d_<=2   >= {fmt_dec_trunc(d2_s, S_HI, 8)}")
    print(f"  Gain over frozen Pkg #4 (0.12700849)     : +{fmt_dec_trunc(d_s - prev_frozen_s, S_HI, 8)}")
    print(f"  Gain over Giraudin (Nov 2026, 0.11096505): +{fmt_dec_trunc(d_s - giraudin_2026_s, S_HI, 8)}")
    print(f"  Gain over JT Sec. 4.2 proj. (0.12532)    : +{fmt_dec_trunc(d_s - jt_proj_s, S_HI, 8)}")
    print(f"TOTAL WALL TIME: {(t4 - t_start) // 1000000} ms")
    print("ALL CHECKS PASSED (ZERO FLOAT, ZERO ASSERT, ZERO TRUE-DIVISION, ZERO EXTERNAL R_0).")


if __name__ == "__main__":
    main()
