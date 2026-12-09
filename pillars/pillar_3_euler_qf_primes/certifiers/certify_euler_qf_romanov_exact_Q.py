"""
100% Pure Exact-Q Certifier for Phase 22:
  Unconditional Euler Principal Quadratic-Form Prime Romanov & Signed Romanov's Theorem
    n = (x^2 + d*y^2) + 2^k   AND   |n - (x^2 + d*y^2)| = 2^k
  Across ALL TEN Classical Euler One-Class-Per-Genus Forms
    d in {1, 2, -2, 3, 5, 6, 7, 10, 13, 15}
  with Universal Macroscopic-Subinterval Transfer, True Global One-Sided Unique-Representation
  Densities d_{1, +}^{(d)} and d_{<=2, +}^{(d)}, and Local Bounded-Shift Signed Densities
  d_{1, pm}^{(d, L_*)} and d_{<=2, pm}^{(d, L_*)}!

  Self-contained in its singular-series bounds (ZERO external R_0(2) citations!), importing ONLY:
    - Our frozen upstream grid_scale=5 Mode R uniform prime-difference constant:
        C_1 = 11754061837036680 / 1781072417989817 (< 6.599430)
      with explicit strict epsilon absorption eps_charge = 1 / 1,000,000, the AP & macroscopic-subinterval
      sieve bound of frozen master Theorem 2, and the Generalized Lemmas 4.2-4.5 & Proposition 4.6
      singular-series tail estimates of frozen generalized_romanov_bases_3_5_6_10_proof.md (Lemma 2.2)
      together with the Tail Domination Lemma of frozen signed_romanov_five_bases_proof.md;
    - Exact-Q C_2 upper bound truncated at odd primes <= 20,000;
    - Self-contained base-2 dual kernel A_{ell_0, 2}^+(g) & A_{ell_0, 2}^-(g) at Q_0 = P_1 = 20,000,000
      (with 86 exhaustive small-q checks of the A^- formula across all eligible odd squarefree 3 <= q <= 500);
    - Step 0: Exhaustive brute-force verification of ALL TEN Euler quadratic-form prime
      characterizations over the 1,228 odd prime candidates 3 <= p <= 10,000 (12,272 coprime
      comparisons with gcd(p, 2*d) = 1, 0 mismatches);
    - Step 2: Exact D_24 (one-sided) and (D_24 x Z_2) (signed) orbit evaluation across all six
      odd-modulus congruence families q_odd in {1, 3, 5, 7, 13, 15} dividing ell_base = 23,205,
      backed on ell_test = 11 * ell_base by Tier-A (100% occurring-member verification of up to 2
      selected orbits per sign mode, preferring reflection-sensitive orbits, plus explicit reflection
      check) and Tier-B (4 base residues x 11 lifts = 44 literal CRT residues per family) for BOTH
      one-sided and signed on EVERY family;
    - Step 3: Exact 2^e-power-modulus transfer to all ten Euler forms d in {1, 2, -2, 3, 5, 6, 7, 10, 13, 15},
      with exact local-admissibility denominators computed mod lcm(2^e, q_odd) and regression guards.

ZERO floating-point arithmetic anywhere in the entire script; ZERO assert; ZERO true-division
'/' operator; ZERO third-party libraries; 100% anti-`python -O` (`python -B -W error -O` clean).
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


def v2_int(n):
    """Exact 2-adic valuation v_2(n) for positive integer n."""
    require(n > 0, "v2_int expects positive integer")
    return (n & -n).bit_length() - 1


def frac_div(a, b):
    """Exact Fraction division a / b without using the '/' operator."""
    require(b != 0, "frac_div division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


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
    (checking base^d == 1 mod p, base^(d/f) != 1 mod p for every prime f | d, AND
    base^(d/2) == -1 mod p whenever d is even).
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
            if d % 2 == 0:
                require(pow(base, d // 2, p) == p - 1, f"base^(d/2) != -1 mod p at p={p}")
            ord_p_all[p] = d
    return ord_p_all


# =============================================================================
# 3. Self-Contained Dual Kernel Engine A_{ell_0, b}^+(g) and A_{ell_0, b}^-(g)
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
    """Exact count of integers m in [lo, hi] with gcd(t, m) == go (for lo >= 1 and go | t)."""
    require(lo >= 1, "count_gcd_in_range expects lo >= 1")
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


def verify_minus_kernel_brute_force(base, t, excl, spf, ord_p_all, q_limit=500):
    """
    Exhaustive independent literal brute-force congruence check on ALL odd squarefree
    3 <= q <= q_limit with gcd(q, 2*base*ell_0) == 1 (ZERO period skips!): verifies that
    for EVERY delta in {0, ..., t - 1}, the exact density of d == delta (mod t) satisfying
    q | (base^d + 1) equals our 2-adic compatibility formula (dependent only on g = gcd(t, delta)).
    """
    vt = v2_int(t)
    t_odd = t >> vt
    checked_q = 0
    for q in range(3, q_limit + 1, 2):
        # Factor q via spf and verify squarefree & coprime to 2*base*ell_0
        tmp = q
        pfs = []
        sqf = True
        ok = True
        while tmp > 1:
            p = spf[(tmp - 1) // 2]
            if p == 0:
                p = tmp
            tmp //= p
            if tmp % p == 0:
                sqf = False
                break
            if p in excl or base % p == 0:
                ok = False
                break
            pfs.append(p)
        if not sqf or not ok:
            continue
        oq = 1
        v_common = -1
        minus_ok = True
        for p in pfs:
            op = ord_p_all[p]
            oq = (oq // math.gcd(oq, op)) * op
            vp = v2_int(op)
            if vp == 0:
                minus_ok = False
            elif v_common == -1:
                v_common = vp
            elif vp != v_common:
                minus_ok = False
        L = (t // math.gcd(t, oq)) * oq
        n_per_cls = L // t
        counts = [0] * t
        cur = 1
        for d in range(L):
            if (cur + 1) % q == 0:
                counts[d % t] += 1
            cur = (cur * base) % q
        gc = math.gcd(t, oq)
        gco = math.gcd(t_odd, oq >> v_common) if minus_ok else 0
        for delta in range(t):
            g = t if delta == 0 else math.gcd(t, delta)
            vg = v2_int(g)
            g_odd = g >> vg
            fires = (
                minus_ok
                and (g_odd % gco == 0)
                and ((v_common > vt and vg == vt) or (1 <= v_common <= vt and vg == v_common - 1))
            )
            got_frac = Fraction(counts[delta], n_per_cls)
            exp_frac = Fraction(gc, oq) if fires else Fraction(0, 1)
            require(
                got_frac == exp_frac,
                f"Brute-force A^- mismatch at base={base}, q={q}, delta={delta}: got {got_frac} != {exp_frac}",
            )
        checked_q += 1
    return checked_q


def compute_exact_Q_signed_A_ell_base_b(
    base, base_primes, extra_primes, spf, ord_p_all, keys_s, vals_hi_s, P1=20000000
):
    """
    100% pure exact-Q self-contained upper bounds on BOTH:
      - Same-sign kernel A_{ell_0, b}^+(g) (for b^d - 1), and
      - Opposite-sign kernel A_{ell_0, b}^-(g) (for b^d + 1),
    for every divisor g | t, valid for any integer base 2 <= base <= 10 at Q_0 = P_1 >= 20,000,000
    and any odd squarefree modulus ell_0 = prod(base_primes + extra_primes) coprime to base
    satisfying 6 | t := ord_{ell_0}(base), where every modulus prime p in base_primes + extra_primes
    is distinct and present in ord_p_all (requiring p <= P_1 when using build_verified_prime_orders_base_b).
    Uses exact squarefree sweep up to Q_0 = P_1, Generalized Lemmas 4.2-4.5 & Proposition 4.6
    tail bound for T_{tail, b}^+(g), and the exact Tail Domination Lemma
      T_{tail, b}^-(g) <= T_{tail, b}^+(g^*),  g^* = 2*g if v_2(g) < v_2(t) else g.
    """
    require(2 <= base <= 10 and P1 >= 20000000, "Requires 2 <= base <= 10 and P1 >= 20,000,000")
    all_p = sorted(base_primes + extra_primes)
    require(len(set(all_p)) == len(all_p), "Duplicate primes in base_primes + extra_primes")
    for p in all_p:
        require(p > 2 and base % p != 0, f"Modulus prime p={p} must be odd and coprime to base={base}")
        require(p in ord_p_all, f"Modulus prime p={p} missing from ord_p_all (requires p <= P1)")
    excl = set(all_p)
    t = 1
    for p in all_p:
        o = ord_p_all[p]
        t = (t // math.gcd(t, o)) * o
    require(t % 6 == 0, f"Expected 6 | t for bucket g_Ferm parity split, got t={t}")
    vt = v2_int(t)
    t_odd = t >> vt
    divs_t = [g for g in range(1, t + 1) if t % g == 0]
    divs_t_odd = [g for g in range(1, t_odd + 1) if t_odd % g == 0]
    Q0 = P1
    M_half = (P1 - 1) // 2

    # Independent literal brute-force verification of our 2-adic A^- formula on small q <= 500
    n_bf_minus = verify_minus_kernel_brute_force(base, t, excl, spf, ord_p_all, q_limit=500)

    # 1. Exact finite sums A_{ell_0, b, <= Q0}^+(g) and A_{ell_0, b, <= Q0}^-(g) (rounded outward UP at scale S)
    ord_arr = [0] * (M_half + 1)
    phi2_arr = [0] * (M_half + 1)
    v2_arr = bytearray(M_half + 1)  # 0 = incompatible/excluded; v >= 1 = common v_2(ord_p(base)) for all p | q
    ord_arr[0] = 1
    phi2_arr[0] = 1
    bucket_p = {gc: 0 for gc in divs_t}
    bucket_m = {(vb, gco): 0 for vb in range(vt + 1) for gco in divs_t_odd}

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
            vp = (o & -o).bit_length() - 1
            v2_arr[i] = vp
            vq = vp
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
            vp = (o2 & -o2).bit_length() - 1
            vq = vp if (vp > 0 and v2_arr[pi] == vp) else 0
            v2_arr[i] = vq
        go = math.gcd(t, o)
        term_hi = -((-(go * S)) // (ph * o))
        bucket_p[go] += term_hi
        if vq > 0:
            vb = vt if vq > vt else (vq - 1)
            gco = math.gcd(t_odd, o >> vq)
            bucket_m[(vb, gco)] += term_hi

    avg_p_le_S = {}
    avg_m_le_S = {}
    for g in divs_t:
        sp = S
        for gc in divs_t:
            if g % gc == 0:
                sp += bucket_p[gc]
        avg_p_le_S[g] = sp
        vg = v2_int(g)
        g_odd = g >> vg
        sm = S
        for gco in divs_t_odd:
            if g_odd % gco == 0:
                sm += bucket_m[(vg, gco)]
        avg_m_le_S[g] = sm

    # 2. Precompute exact-Q log(b), log(P1), and Generalized Lemma 4.2/4.3 tables
    lnb_lo_hi, lnb_hi_hi = log_rat_bounds_hi(base, 1)
    lnb_hi_s = cdiv(lnb_hi_hi, S_HI // S)
    lnP1_lo_s = log_rat_lo_S(P1, 1)
    lnP1_hi_s = log_rat_hi_S(P1, 1)
    logb_Q0_lo_s = (lnP1_lo_s * S) // lnb_hi_s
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

    ord_p = {p: o for p, o in ord_p_all.items() if p <= P1 and p not in excl}
    P_tiny = 100
    P_mid = 3000
    require(P_mid * P_mid <= Q0, "Expected P_mid^2 <= Q0 for d_2 >= 2 exclusion")
    small_ps = sorted(p for p in ord_p if p <= P_tiny)
    mid_ps = sorted(p for p in ord_p if P_tiny < p <= P_mid)
    big_ps = [p for p in ord_p if p > P_mid]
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

    tail_p_ub_S = {}
    avg_p_ub_S = {}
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
        tail_p_ub_S[g] = t_best
        avg_p_ub_S[g] = avg_p_le_S[g] + t_best

    # Tail Domination Lemma for opposite-sign kernel: T_{tail, b}^-(g) <= T_{tail, b}^+(g^*)
    tail_m_ub_S = {}
    avg_m_ub_S = {}
    for g in divs_t:
        g_star = (2 * g) if (v2_int(g) < vt) else g
        require(t % g_star == 0 and g_star in tail_p_ub_S, f"g_star={g_star} invalid for g={g}, t={t}")
        tail_m_ub_S[g] = tail_p_ub_S[g_star]
        avg_m_ub_S[g] = avg_m_le_S[g] + tail_m_ub_S[g]

    return t, divs_t, n_bf_minus, tail_p_ub_S, avg_p_ub_S, tail_m_ub_S, avg_m_ub_S


# =============================================================================
# 4. Exact-Q Signed ESP Density Evaluation + Two-Tier Brute-Force Cross-Check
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


def _eval_single_signed_orbit(vp_tb, vm_tb, t_base, n_rep, t, Gp_S, Gm_S, ckg_items, s1_fac_lo, c1_fac_hi):
    """
    Shared production kernel evaluating one (D_{t_base} x Z_2) signed base pattern pair (vp_tb, vm_tb)
    across all rot_{t_base} kill-mask orbit pairs (kp, km).
    Computes exact Pintz Lemma 3 lower bound on r(n) = r_+(n) + r_-(n), plus d_1 and d_{<=2}.
    """
    vp_full = 0
    vm_full = 0
    for rep in range(n_rep):
        vp_full |= (vp_tb << (t_base * rep))
        vm_full |= (vm_tb << (t_base * rep))
    lp = [r for r in range(t) if (vp_full >> r) & 1]
    lm = [r for r in range(t) if (vm_full >> r) & 1]
    wpp0 = sum(Gp_S[r1][r2] for r1 in lp for r2 in lp)
    wmm0 = sum(Gp_S[r1][r2] for r1 in lm for r2 in lm)
    wpm0 = sum(Gm_S[r1][r2] for r1 in lp for r2 in lm)
    rp_pp = [sum(Gp_S[r][r2] for r2 in lp) for r in range(t)]
    rm_mm = [sum(Gp_S[r][r2] for r2 in lm) for r in range(t)]
    rp_pm = [sum(Gm_S[r][r2] for r2 in lm) for r in range(t)]
    rm_pm = [sum(Gm_S[r1][r] for r1 in lp) for r in range(t)]
    mp0 = len(lp)
    mm0 = len(lm)

    orb_d = 0
    orb_d1 = 0
    orb_d2 = 0
    for (kp, km), mult in ckg_items:
        hp = vp_full & kp
        hm = vm_full & km
        if hp == 0 and hm == 0:
            mk = mp0 + mm0
            wk = wpp0 + wmm0 + 2 * wpm0
        else:
            klp = []
            x = hp
            while x:
                lsb = x & -x
                klp.append(lsb.bit_length() - 1)
                x ^= lsb
            klm = []
            x = hm
            while x:
                lsb = x & -x
                klm.append(lsb.bit_length() - 1)
                x ^= lsb
            mp = mp0 - len(klp)
            mm = mm0 - len(klm)
            mk = mp + mm
            if mk == 0:
                continue
            wpp = wpp0
            if klp:
                s_rp = 0
                for r in klp:
                    s_rp += rp_pp[r]
                s_kp = 0
                for r1 in klp:
                    gr1 = Gp_S[r1]
                    for r2 in klp:
                        s_kp += gr1[r2]
                wpp = wpp0 - 2 * s_rp + s_kp
            wmm = wmm0
            if klm:
                s_rm = 0
                for r in klm:
                    s_rm += rm_mm[r]
                s_km = 0
                for r1 in klm:
                    gr1 = Gp_S[r1]
                    for r2 in klm:
                        s_km += gr1[r2]
                wmm = wmm0 - 2 * s_rm + s_km
            wpm = wpm0
            if klp:
                s_p = 0
                for r in klp:
                    s_p += rp_pm[r]
                wpm -= s_p
            if klm:
                s_m = 0
                for r in klm:
                    s_m += rm_pm[r]
                wpm -= s_m
            if klp and klm:
                s_pm = 0
                for r1 in klp:
                    gr1 = Gm_S[r1]
                    for r2 in klm:
                        s_pm += gr1[r2]
                wpm += s_pm
            wk = wpp + wmm + 2 * wpm
        s1_lo = s1_fac_lo * mk
        w_hi = cdiv(c1_fac_hi * wk, S)
        # Pintz Lemma 3: max_{m>=1} floor((2*m*s1_lo - w_hi) / (m*(m+1)))
        m0 = 1 + (w_hi // s1_lo)
        best = 0
        for mm_idx in (m0 - 1, m0, m0 + 1):
            if mm_idx >= 1:
                num = 2 * mm_idx * s1_lo - w_hi
                if num > 0:
                    val = num // (mm_idx * (mm_idx + 1))
                    if val > best:
                        best = val
        orb_d += mult * best
        if s1_lo > w_hi:
            orb_d1 += mult * (s1_lo - w_hi)
        if 2 * s1_lo > w_hi:
            orb_d2 += mult * ((2 * s1_lo - w_hi) // 2)
    return orb_d, orb_d1, orb_d2



# =============================================================================
# 5. Step 0: Brute-Force Verification of All 10 Euler Quadratic-Form Prime Laws
# =============================================================================

def _rep_pos_qf(p, d):
    """Exact integer test whether prime p = x^2 + d*y^2 for d > 0."""
    y_max = math.isqrt(p // d)
    for y in range(y_max + 1):
        rem = p - d * y * y
        x = math.isqrt(rem)
        if x * x == rem:
            return True
    return False


def _rep_neg2_qf(p):
    """
    Exact integer test whether odd prime p = x^2 - 2*y^2.
    Since the norm-1 fundamental unit of Z[sqrt(2)] is eps_0 = 3 + 2*sqrt(2), scaling any solution
    (x, y) by powers of eps_0 and taking (|x|, |y|) yields a solution with sqrt(p) <= x <= sqrt(2*p),
    hence 0 <= y <= isqrt(p // 2) <= isqrt(p).
    """
    y_max = math.isqrt(p)
    for y in range(y_max + 1):
        rem = p + 2 * y * y
        x = math.isqrt(rem)
        if x * x == rem:
            return True
    return False


def verify_euler_qf_prime_laws(p_limit=10000):
    """
    Exhaustively verifies all 10 Euler principal quadratic-form prime characterizations
    against exact integer solvability of p = x^2 + d*y^2 for every odd prime 3 <= p <= p_limit
    coprime to 2*d. Returns (n_odd_primes, total_comparisons, counts_by_d).
    """
    require(p_limit >= 3, "p_limit must be >= 3")
    is_comp = bytearray(p_limit + 1)
    for i in range(3, math.isqrt(p_limit) + 1, 2):
        if not is_comp[i]:
            for j in range(i * i, p_limit + 1, 2 * i):
                is_comp[j] = 1
    odd_primes = [p for p in range(3, p_limit + 1, 2) if not is_comp[p]]

    laws = [
        (1,  2,  lambda p: p % 4 == 1),
        (2,  2,  lambda p: (p % 8) in (1, 3)),
        (-2, 2,  lambda p: (p % 8) in (1, 7)),
        (3,  6,  lambda p: p % 3 == 1),
        (5,  10, lambda p: (p % 4 == 1) and ((p % 5) in (1, 4))),
        (6,  6,  lambda p: ((p % 8) in (1, 7)) and (p % 3 == 1)),
        (7,  14, lambda p: (p % 7) in (1, 2, 4)),
        (10, 10, lambda p: ((p % 8) in (1, 3)) and ((p % 5) in (1, 4))),
        (13, 26, lambda p: (p % 4 == 1) and ((p % 13) in (1, 3, 4, 9, 10, 12))),
        (15, 30, lambda p: (p % 15) in (1, 4)),
    ]
    counts = {}
    total_cmp = 0
    for d, bad, cond in laws:
        n_rep = 0
        for p in odd_primes:
            if math.gcd(p, bad) != 1:
                continue
            total_cmp += 1
            got = _rep_neg2_qf(p) if d == -2 else _rep_pos_qf(p, d)
            exp = cond(p)
            require(got == exp, f"Euler QF prime law mismatch at d={d}, p={p}: got={got}, exp={exp}")
            if got:
                n_rep += 1
        counts[d] = n_rep
    return len(odd_primes), total_cmp, counts


# =============================================================================
# 6. Exact-Q One-Sided + Signed Euler Odd-Modulus Family Evaluator + Tier-A/B
# =============================================================================

def _eval_single_plus_orbit(vp_tb, t_base, n_rep, t, Gp_S, ckg_plus_items, s1_fac_lo, c1_fac_hi):
    """
    Shared production kernel evaluating one D_{t_base} one-sided base pattern vp_tb
    across all rot_{t_base} one-sided kill-mask orbits kp.
    """
    vp_full = 0
    for rep in range(n_rep):
        vp_full |= (vp_tb << (t_base * rep))
    lp = [r for r in range(t) if (vp_full >> r) & 1]
    wpp0 = sum(Gp_S[r1][r2] for r1 in lp for r2 in lp)
    rp_pp = [sum(Gp_S[r][r2] for r2 in lp) for r in range(t)]
    mp0 = len(lp)

    orb_d = 0
    orb_d1 = 0
    orb_d2 = 0
    for kp, mult in ckg_plus_items:
        hp = vp_full & kp
        if hp == 0:
            mk = mp0
            wk = wpp0
        else:
            klp = []
            x = hp
            while x:
                lsb = x & -x
                klp.append(lsb.bit_length() - 1)
                x ^= lsb
            mk = mp0 - len(klp)
            if mk == 0:
                continue
            s_rp = 0
            for r in klp:
                s_rp += rp_pp[r]
            s_kp = 0
            for r1 in klp:
                gr1 = Gp_S[r1]
                for r2 in klp:
                    s_kp += gr1[r2]
            wk = wpp0 - 2 * s_rp + s_kp
        s1_lo = s1_fac_lo * mk
        w_hi = cdiv(c1_fac_hi * wk, S)
        m0 = 1 + (w_hi // s1_lo)
        best = 0
        for mm_idx in (m0 - 1, m0, m0 + 1):
            if mm_idx >= 1:
                num = 2 * mm_idx * s1_lo - w_hi
                if num > 0:
                    val = num // (mm_idx * (mm_idx + 1))
                    if val > best:
                        best = val
        orb_d += mult * best
        if s1_lo > w_hi:
            orb_d1 += mult * (s1_lo - w_hi)
        if 2 * s1_lo > w_hi:
            orb_d2 += mult * ((2 * s1_lo - w_hi) // 2)
    return orb_d, orb_d1, orb_d2


def build_shared_base2_tables(
    base_primes, extra_primes, ord_p_all, t, avg_p_ub_S, avg_m_ub_S,
    C1_exact_frac, eps_charge_frac, c2_hi_frac
):
    """
    Precomputes all base-2 shared constants, Gp_S/Gm_S matrices (with full D_t invariance check),
    collapsed extra-prime kill-mask tables for BOTH one-sided (rot_24) and signed (rot_24),
    and the reduced test-modulus table for extra_primes[0] = 11.
    """
    base = 2
    base_ell = 1
    t_base = 1
    for p in base_primes:
        base_ell *= p
        op = ord_p_all[p]
        t_base = (t_base // math.gcd(t_base, op)) * op
    extra_prod = 1
    t_chk = t_base
    for p in extra_primes:
        extra_prod *= p
        op = ord_p_all[p]
        t_chk = (t_chk // math.gcd(t_chk, op)) * op
    require(t_chk == t and t % t_base == 0, "t_base / t divisibility mismatch")
    require(math.gcd(base_ell, extra_prod) == 1, "base_ell and extra_prod must be coprime")
    ell = base_ell * extra_prod
    n_rep = t // t_base

    # Verify exact minimality of ord_{base_ell}(2) = t_base and ord_{ell}(2) = t
    require(pow(base, t_base, base_ell) == 1, "2^{t_base} != 1 mod base_ell")
    for pp in prime_powers_int(t_base):
        f = odd_prime_factors(pp)[0] if pp % 2 == 1 else 2
        require(pow(base, t_base // f, base_ell) != 1, f"t_base not minimal for factor {f}")
    require(pow(base, t, ell) == 1, "2^t != 1 mod ell")
    for pp in prime_powers_int(t):
        f = odd_prime_factors(pp)[0] if pp % 2 == 1 else 2
        require(pow(base, t // f, ell) != 1, f"t not minimal for factor {f}")

    phi_ell = 1
    sing_num = 1
    sing_den = 1
    for p in base_primes + extra_primes:
        phi_ell *= (p - 1)
        sing_num *= (p - 1)
        sing_den *= (p - 2)

    ln2_lo_hi, ln2_hi_hi = log_rat_bounds_hi(2, 1)
    ln2_lo_frac = Fraction(ln2_lo_hi, S_HI)
    ln2_hi_frac = Fraction(ln2_hi_hi, S_HI)

    s1_fac_frac = frac_div(Fraction(ell, phi_ell * t), ln2_hi_frac)
    s1_fac_lo = (s1_fac_frac.numerator * S_HI) // s1_fac_frac.denominator

    C1_eff = C1_exact_frac + eps_charge_frac
    c1_fac_frac = frac_div(
        Fraction(ell * sing_num, phi_ell * sing_den * t * t) * C1_eff * c2_hi_frac,
        ln2_lo_frac * ln2_lo_frac,
    )
    c1_fac_hi = cdiv(c1_fac_frac.numerator * S_HI, c1_fac_frac.denominator)

    Gp_S = [
        [avg_p_ub_S[t if r1 == r2 else math.gcd(t, abs(r1 - r2))] for r2 in range(t)]
        for r1 in range(t)
    ]
    Gm_S = [
        [avg_m_ub_S[t if r1 == r2 else math.gcd(t, abs(r1 - r2))] for r2 in range(t)]
        for r1 in range(t)
    ]
    for r1 in range(t):
        for r2 in range(t):
            require(Gp_S[r1][r2] == Gp_S[r2][r1], "Gp_S not symmetric")
            require(Gm_S[r1][r2] == Gm_S[r2][r1], "Gm_S not symmetric")
            require(Gp_S[(r1 + 1) % t][(r2 + 1) % t] == Gp_S[r1][r2], "Gp_S not shift-invariant")
            require(Gm_S[(r1 + 1) % t][(r2 + 1) % t] == Gm_S[r1][r2], "Gm_S not shift-invariant")
            require(Gp_S[(-r1) % t][(-r2) % t] == Gp_S[r1][r2], "Gp_S not reflection-invariant")
            require(Gm_S[(-r1) % t][(-r2) % t] == Gm_S[r1][r2], "Gm_S not reflection-invariant")

    full_t = (1 << t) - 1

    def rot_t_by(m, shift):
        shift %= t
        if shift == 0:
            return m
        return ((m << shift) & full_t) | (m >> (t - shift))

    def rev_t(m):
        res = 0
        for r in range(t):
            if (m >> r) & 1:
                res |= 1 << ((-r) % t)
        return res

    def canon_rot_tb_pair(kp, km):
        best = (kp, km)
        x, y = kp, km
        for _ in range(n_rep - 1):
            x = ((x << t_base) & full_t) | (x >> (t - t_base))
            y = ((y << t_base) & full_t) | (y >> (t - t_base))
            if (x, y) < best:
                best = (x, y)
        return best

    def canon_rot_tb_single(kp):
        best = kp
        x = kp
        for _ in range(n_rep - 1):
            x = ((x << t_base) & full_t) | (x >> (t - t_base))
            if x < best:
                best = x
        return best

    kill_groups = {(0, 0): 1}
    for p in extra_primes:
        pows_p = [pow(base, r, p) for r in range(t)]
        ep_groups = {}
        for k in range(p):
            kp = 0
            km = 0
            for r in range(t):
                if (k - pows_p[r]) % p == 0:
                    kp |= 1 << r
                if (k + pows_p[r]) % p == 0:
                    km |= 1 << r
            ep_groups[(kp, km)] = ep_groups.get((kp, km), 0) + 1
        for (kp, km), cnt in ep_groups.items():
            require(ep_groups.get((rot_t_by(kp, 1), rot_t_by(km, 1)), 0) == cnt, f"p={p} not shift-inv")
            require(ep_groups.get((rev_t(kp), rev_t(km)), 0) == cnt, f"p={p} not refl-inv")
            require(ep_groups.get((km, kp), 0) == cnt, f"p={p} not swap-inv")
        new_kg = {}
        for (a1, b1), c1 in kill_groups.items():
            for (a2, b2), c2 in ep_groups.items():
                key = (a1 | a2, b1 | b2)
                new_kg[key] = new_kg.get(key, 0) + c1 * c2
        kill_groups = new_kg
    require(sum(kill_groups.values()) == extra_prod, "kill_groups multiplicity mismatch")

    ckg_signed = {}
    ckg_plus = {}
    for (kp, km), w in kill_groups.items():
        cm_s = canon_rot_tb_pair(kp, km)
        ckg_signed[cm_s] = ckg_signed.get(cm_s, 0) + w
        cm_p = canon_rot_tb_single(kp)
        ckg_plus[cm_p] = ckg_plus.get(cm_p, 0) + w
    require(sum(ckg_signed.values()) == extra_prod, "ckg_signed mismatch")
    require(sum(ckg_plus.values()) == extra_prod, "ckg_plus mismatch")

    p_test = extra_primes[0]
    pows_pt = [pow(base, r, p_test) for r in range(t)]
    ep_test_signed = {}
    ep_test_plus = {}
    for k in range(p_test):
        kp = 0
        km = 0
        for r in range(t):
            if (k - pows_pt[r]) % p_test == 0:
                kp |= 1 << r
            if (k + pows_pt[r]) % p_test == 0:
                km |= 1 << r
        ep_test_signed[(kp, km)] = ep_test_signed.get((kp, km), 0) + 1
        ep_test_plus[kp] = ep_test_plus.get(kp, 0) + 1
    ckg_test_signed = {}
    for (kp, km), w in ep_test_signed.items():
        cm = canon_rot_tb_pair(kp, km)
        ckg_test_signed[cm] = ckg_test_signed.get(cm, 0) + w
    ckg_test_plus = {}
    for kp, w in ep_test_plus.items():
        cm = canon_rot_tb_single(kp)
        ckg_test_plus[cm] = ckg_test_plus.get(cm, 0) + w

    return {
        "base_primes": base_primes,
        "extra_primes": extra_primes,
        "base_ell": base_ell,
        "extra_prod": extra_prod,
        "ell": ell,
        "t_base": t_base,
        "t": t,
        "n_rep": n_rep,
        "s1_fac_lo": s1_fac_lo,
        "c1_fac_hi": c1_fac_hi,
        "Gp_S": Gp_S,
        "Gm_S": Gm_S,
        "ckg_signed_items": list(ckg_signed.items()),
        "ckg_plus_items": list(ckg_plus.items()),
        "p_test": p_test,
        "ep_test_signed": ep_test_signed,
        "ep_test_plus": ep_test_plus,
        "ckg_test_signed_items": list(ckg_test_signed.items()),
        "ckg_test_plus_items": list(ckg_test_plus.items()),
    }


def eval_euler_odd_family(fam_label, allowed_mod_p, ctx):
    """
    Evaluates BOTH one-sided (n = p + 2^nu) and signed (|n - p| = 2^nu) lower densities
    (plus d_1 and d_{<=2}) for primes p satisfying p % p_i in allowed_mod_p[p_i]
    for every p_i in allowed_mod_p (a subset of base_primes = [3, 5, 7, 13, 17]).
    Includes Tier-A (100% occurring-member verification of up to 2 selected orbits per sign mode,
    preferring reflection-sensitive orbits, plus explicit reflection check) and
    Tier-B (literal residue-by-residue CRT verification) for BOTH one-sided and signed!
    """
    base = 2
    base_primes = ctx["base_primes"]
    base_ell = ctx["base_ell"]
    ell = ctx["ell"]
    t_base = ctx["t_base"]
    t = ctx["t"]
    n_rep = ctx["n_rep"]
    s1_fac_lo = ctx["s1_fac_lo"]
    c1_fac_hi = ctx["c1_fac_hi"]
    Gp_S = ctx["Gp_S"]
    Gm_S = ctx["Gm_S"]
    full_tb = (1 << t_base) - 1

    for p_f, s_set in allowed_mod_p.items():
        require(p_f in base_primes, f"{fam_label}: filter prime {p_f} not in base_primes")
        require(0 not in s_set, f"{fam_label}: 0 must not be in allowed residues mod {p_f}")

    def rev_tb(m):
        res = 0
        for r in range(t_base):
            if (m >> r) & 1:
                res |= 1 << ((-r) % t_base)
        return res

    def canon_plus_rot(m):
        best = m
        x = m
        for _ in range(t_base - 1):
            x = ((x << 1) & full_tb) | (x >> (t_base - 1))
            if x < best:
                best = x
        return best

    def canon_plus_base(m):
        best = None
        for a in (m, rev_tb(m)):
            x = a
            for _ in range(t_base):
                if best is None or x < best:
                    best = x
                x = ((x << 1) & full_tb) | (x >> (t_base - 1))
        return best

    def canon_rot_swap(mp, mm):
        best = None
        for a, c in ((mp, mm), (mm, mp)):
            x, y = a, c
            for _ in range(t_base):
                if best is None or (x, y) < best:
                    best = (x, y)
                x = ((x << 1) & full_tb) | (x >> (t_base - 1))
                y = ((y << 1) & full_tb) | (y >> (t_base - 1))
        return best

    def canon_signed_base(mp, mm):
        best = None
        for a, c in ((mp, mm), (mm, mp), (rev_tb(mp), rev_tb(mm)), (rev_tb(mm), rev_tb(mp))):
            x, y = a, c
            for _ in range(t_base):
                if best is None or (x, y) < best:
                    best = (x, y)
                x = ((x << 1) & full_tb) | (x >> (t_base - 1))
                y = ((y << 1) & full_tb) | (y >> (t_base - 1))
        return best

    # Build base masks via CRT over base_primes with the Euler odd-modulus filter
    raw_base = {(full_tb, full_tb): 1}
    for p in base_primes:
        pows_p = [pow(base, r, p) for r in range(t_base)]
        s_allow = allowed_mod_p.get(p, None)
        ep_pats = {}
        for k in range(p):
            kp = 0
            km = 0
            for r in range(t_base):
                vp = (k - pows_p[r]) % p
                vm = (k + pows_p[r]) % p
                if s_allow is None:
                    if vp == 0:
                        kp |= 1 << r
                    if vm == 0:
                        km |= 1 << r
                else:
                    if vp not in s_allow:
                        kp |= 1 << r
                    if vm not in s_allow:
                        km |= 1 << r
            ep_pats[(kp, km)] = ep_pats.get((kp, km), 0) + 1
        new_rb = {}
        for (mp, mm), c1 in raw_base.items():
            for (kp, km), c2 in ep_pats.items():
                key = (mp & ~kp, mm & ~km)
                new_rb[key] = new_rb.get(key, 0) + c1 * c2
        raw_base = new_rb
    require(sum(raw_base.values()) == base_ell, f"{fam_label}: raw_base multiplicity mismatch")

    raw_plus = {}
    plus_orbits = {}
    signed_orbits = {}
    nz_plus = 0
    nz_signed = 0
    for (mp, mm), c in raw_base.items():
        if mp:
            raw_plus[mp] = raw_plus.get(mp, 0) + c
            ckp = canon_plus_base(mp)
            plus_orbits[ckp] = plus_orbits.get(ckp, 0) + c
            nz_plus += c
        if mp or mm:
            cks = canon_signed_base(mp, mm)
            signed_orbits[cks] = signed_orbits.get(cks, 0) + c
            nz_signed += c

    # -------------------------------------------------------------------------
    # Tier-A & Tier-B Independent Verification on ell_test = base_ell * 11
    # -------------------------------------------------------------------------
    p_test = ctx["p_test"]
    ep_test_plus = ctx["ep_test_plus"]
    ep_test_signed = ctx["ep_test_signed"]
    ckg_test_plus_items = ctx["ckg_test_plus_items"]
    ckg_test_signed_items = ctx["ckg_test_signed_items"]

    def direct_eval_plus(mp_tb, kp):
        vp_full = 0
        for rep in range(n_rep):
            vp_full |= (mp_tb << (t_base * rep))
        vp = vp_full & ~kp
        lp = [r for r in range(t) if (vp >> r) & 1]
        mk = len(lp)
        if mk == 0:
            return 0, 0, 0
        wk = sum(Gp_S[r1][r2] for r1 in lp for r2 in lp)
        s1_d = s1_fac_lo * mk
        w_d = cdiv(c1_fac_hi * wk, S)
        m0_d = 1 + (w_d // s1_d)
        b_d = 0
        for mm_i in (m0_d - 1, m0_d, m0_d + 1):
            if mm_i >= 1:
                num_d = 2 * mm_i * s1_d - w_d
                if num_d > 0:
                    val_d = num_d // (mm_i * (mm_i + 1))
                    if val_d > b_d:
                        b_d = val_d
        return b_d, (s1_d - w_d) if s1_d > w_d else 0, ((2 * s1_d - w_d) // 2) if 2 * s1_d > w_d else 0

    def direct_eval_signed(mp_tb, mm_tb, kp, km):
        vp_full = 0
        vm_full = 0
        for rep in range(n_rep):
            vp_full |= (mp_tb << (t_base * rep))
            vm_full |= (mm_tb << (t_base * rep))
        vp = vp_full & ~kp
        vm = vm_full & ~km
        lp = [r for r in range(t) if (vp >> r) & 1]
        lm = [r for r in range(t) if (vm >> r) & 1]
        mk = len(lp) + len(lm)
        if mk == 0:
            return 0, 0, 0
        wk = (
            sum(Gp_S[r1][r2] for r1 in lp for r2 in lp)
            + sum(Gp_S[r1][r2] for r1 in lm for r2 in lm)
            + 2 * sum(Gm_S[r1][r2] for r1 in lp for r2 in lm)
        )
        s1_d = s1_fac_lo * mk
        w_d = cdiv(c1_fac_hi * wk, S)
        m0_d = 1 + (w_d // s1_d)
        b_d = 0
        for mm_i in (m0_d - 1, m0_d, m0_d + 1):
            if mm_i >= 1:
                num_d = 2 * mm_i * s1_d - w_d
                if num_d > 0:
                    val_d = num_d // (mm_i * (mm_i + 1))
                    if val_d > b_d:
                        b_d = val_d
        return b_d, (s1_d - w_d) if s1_d > w_d else 0, ((2 * s1_d - w_d) // 2) if 2 * s1_d > w_d else 0

    # Tier-A (One-sided): Check complete selected orbits (preferring reflection-sensitive orbits
    # with both halves in raw_plus, and ALWAYS directly evaluating rev_tb(mp) as well!)
    refl_both_p = []
    refl_one_p = []
    other_p = []
    for mp in raw_plus:
        ckp = canon_plus_base(mp)
        rmp = rev_tb(mp)
        if canon_plus_rot(mp) != canon_plus_rot(rmp):
            if rmp in raw_plus:
                if ckp not in refl_both_p:
                    refl_both_p.append(ckp)
            elif ckp not in refl_one_p:
                refl_one_p.append(ckp)
        elif ckp not in other_p:
            other_p.append(ckp)
    chosen_p = (refl_both_p[:2] + refl_one_p[:2] + other_p)[:2]
    require(len(chosen_p) >= 1, f"{fam_label}: no one-sided orbit for Tier-A")
    tier_a_plus = 0
    for ckp in chosen_p:
        od, od1, od2 = _eval_single_plus_orbit(
            ckp, t_base, n_rep, t, Gp_S, ckg_test_plus_items, s1_fac_lo, c1_fac_hi
        )
        members = [(mp, c) for mp, c in raw_plus.items() if canon_plus_base(mp) == ckp]
        require(sum(c for _, c in members) == plus_orbits[ckp], f"{fam_label}: plus orbit mult mismatch")
        seen_rot = set()
        for mp, _ in members:
            seen_rot.add(canon_plus_rot(mp))
            md_s = 0
            md1_s = 0
            md2_s = 0
            for kp, c2 in ep_test_plus.items():
                bd, bd1, bd2 = direct_eval_plus(mp, kp)
                md_s += c2 * bd
                md1_s += c2 * bd1
                md2_s += c2 * bd2
                tier_a_plus += 1
            require((md_s, md1_s, md2_s) == (od, od1, od2), f"{fam_label}: Tier-A plus mismatch")
        # Explicitly verify reflection invariance on rev_tb(ckp) even if raw_plus is chiral
        rmp_chk = rev_tb(ckp)
        md_r = md1_r = md2_r = 0
        for kp, c2 in ep_test_plus.items():
            bd, bd1, bd2 = direct_eval_plus(rmp_chk, kp)
            md_r += c2 * bd
            md1_r += c2 * bd1
            md2_r += c2 * bd2
            tier_a_plus += 1
        require((md_r, md1_r, md2_r) == (od, od1, od2), f"{fam_label}: Tier-A plus reflection mismatch")
        if ckp in refl_both_p:
            require(len(seen_rot) == 2, f"{fam_label}: Tier-A plus missing reflection half")

    # Tier-A (Signed): Check complete selected orbits (preferring reflection-sensitive orbits
    # with both halves in raw_base, and ALWAYS directly evaluating (rev_tb(mp), rev_tb(mm)) as well!)
    refl_both_s = []
    refl_one_s = []
    other_s = []
    for (mp, mm) in raw_base:
        if mp and mm and mp != mm:
            cks = canon_signed_base(mp, mm)
            rmp, rmm = rev_tb(mp), rev_tb(mm)
            if canon_rot_swap(mp, mm) != canon_rot_swap(rmp, rmm):
                if ((rmp, rmm) in raw_base) or ((rmm, rmp) in raw_base):
                    if cks not in refl_both_s:
                        refl_both_s.append(cks)
                elif cks not in refl_one_s:
                    refl_one_s.append(cks)
            elif cks not in other_s:
                other_s.append(cks)
    chosen_s = (refl_both_s[:2] + refl_one_s[:2] + other_s)[:2]
    require(len(chosen_s) >= 1, f"{fam_label}: no signed orbit for Tier-A")
    tier_a_signed = 0
    for cks in chosen_s:
        od, od1, od2 = _eval_single_signed_orbit(
            cks[0], cks[1], t_base, n_rep, t, Gp_S, Gm_S, ckg_test_signed_items, s1_fac_lo, c1_fac_hi
        )
        members = [(mp, mm, c) for (mp, mm), c in raw_base.items() if (mp or mm) and canon_signed_base(mp, mm) == cks]
        require(sum(c for _, _, c in members) == signed_orbits[cks], f"{fam_label}: signed orbit mult mismatch")
        seen_rs = set()
        for mp, mm, _ in members:
            seen_rs.add(canon_rot_swap(mp, mm))
            md_s = 0
            md1_s = 0
            md2_s = 0
            for (kp, km), c2 in ep_test_signed.items():
                bd, bd1, bd2 = direct_eval_signed(mp, mm, kp, km)
                md_s += c2 * bd
                md1_s += c2 * bd1
                md2_s += c2 * bd2
                tier_a_signed += 1
            require((md_s, md1_s, md2_s) == (od, od1, od2), f"{fam_label}: Tier-A signed mismatch")
        # Explicitly verify reflection invariance on (rev_tb(cks[0]), rev_tb(cks[1]))
        rmp_chk, rmm_chk = rev_tb(cks[0]), rev_tb(cks[1])
        md_r = md1_r = md2_r = 0
        for (kp, km), c2 in ep_test_signed.items():
            bd, bd1, bd2 = direct_eval_signed(rmp_chk, rmm_chk, kp, km)
            md_r += c2 * bd
            md1_r += c2 * bd1
            md2_r += c2 * bd2
            tier_a_signed += 1
        require((md_r, md1_r, md2_r) == (od, od1, od2), f"{fam_label}: Tier-A signed reflection mismatch")
        if cks in refl_both_s:
            require(len(seen_rs) == 2, f"{fam_label}: Tier-A signed missing reflection half")

    # Tier-B: Literal residue-by-residue CRT verification on ell_test = base_ell * 11 (BOTH one-sided & signed!)
    ell_t = base_ell * p_test
    pows_et = [pow(base, r, ell_t) for r in range(t)]
    tier_b_cnt = 0
    for kb_idx in range(min(base_ell, 2000)):
        mp_b = 0
        mm_b = 0
        for r in range(t_base):
            pr = pow(base, r, base_ell)
            vp = (kb_idx - pr) % base_ell
            vm = (kb_idx + pr) % base_ell
            if math.gcd(vp, base_ell) == 1 and all((vp % pf) in sa for pf, sa in allowed_mod_p.items()):
                mp_b |= 1 << r
            if math.gcd(vm, base_ell) == 1 and all((vm % pf) in sa for pf, sa in allowed_mod_p.items()):
                mm_b |= 1 << r
        if mp_b == 0 or mm_b == 0:
            continue
        ckp_b = canon_plus_base(mp_b)
        cks_b = canon_signed_base(mp_b, mm_b)
        odp, odp1, odp2 = _eval_single_plus_orbit(
            ckp_b, t_base, n_rep, t, Gp_S, ckg_test_plus_items, s1_fac_lo, c1_fac_hi
        )
        ods, ods1, ods2 = _eval_single_signed_orbit(
            cks_b[0], cks_b[1], t_base, n_rep, t, Gp_S, Gm_S, ckg_test_signed_items, s1_fac_lo, c1_fac_hi
        )
        cp_d = cp_d1 = cp_d2 = 0
        cs_d = cs_d1 = cs_d2 = 0
        for j in range(p_test):
            k_full = kb_idx + j * base_ell
            lp_c = []
            lm_c = []
            for r in range(t):
                vp = (k_full - pows_et[r]) % ell_t
                vm = (k_full + pows_et[r]) % ell_t
                if math.gcd(vp, ell_t) == 1 and all((vp % pf) in sa for pf, sa in allowed_mod_p.items()):
                    lp_c.append(r)
                if math.gcd(vm, ell_t) == 1 and all((vm % pf) in sa for pf, sa in allowed_mod_p.items()):
                    lm_c.append(r)
            if lp_c:
                mk_p = len(lp_c)
                wk_p = sum(Gp_S[r1][r2] for r1 in lp_c for r2 in lp_c)
                s1_p = s1_fac_lo * mk_p
                w_p = cdiv(c1_fac_hi * wk_p, S)
                m0_p = 1 + (w_p // s1_p)
                bp = 0
                for mm_i in (m0_p - 1, m0_p, m0_p + 1):
                    if mm_i >= 1:
                        num_p = 2 * mm_i * s1_p - w_p
                        if num_p > 0:
                            val_p = num_p // (mm_i * (mm_i + 1))
                            if val_p > bp:
                                bp = val_p
                cp_d += bp
                if s1_p > w_p:
                    cp_d1 += (s1_p - w_p)
                if 2 * s1_p > w_p:
                    cp_d2 += ((2 * s1_p - w_p) // 2)
            mk_s = len(lp_c) + len(lm_c)
            if mk_s:
                wk_s = (
                    sum(Gp_S[r1][r2] for r1 in lp_c for r2 in lp_c)
                    + sum(Gp_S[r1][r2] for r1 in lm_c for r2 in lm_c)
                    + 2 * sum(Gm_S[r1][r2] for r1 in lp_c for r2 in lm_c)
                )
                s1_s = s1_fac_lo * mk_s
                w_s = cdiv(c1_fac_hi * wk_s, S)
                m0_s = 1 + (w_s // s1_s)
                bs = 0
                for mm_i in (m0_s - 1, m0_s, m0_s + 1):
                    if mm_i >= 1:
                        num_s = 2 * mm_i * s1_s - w_s
                        if num_s > 0:
                            val_s = num_s // (mm_i * (mm_i + 1))
                            if val_s > bs:
                                bs = val_s
                cs_d += bs
                if s1_s > w_s:
                    cs_d1 += (s1_s - w_s)
                if 2 * s1_s > w_s:
                    cs_d2 += ((2 * s1_s - w_s) // 2)
        require((cp_d, cp_d1, cp_d2) == (odp, odp1, odp2), f"{fam_label}: Tier-B plus CRT mismatch at kb={kb_idx}")
        require((cs_d, cs_d1, cs_d2) == (ods, ods1, ods2), f"{fam_label}: Tier-B signed CRT mismatch at kb={kb_idx}")
        tier_b_cnt += 1
        if tier_b_cnt >= 4:
            break
    require(tier_b_cnt == 4, f"{fam_label}: expected 4 Tier-B CRT checks, got {tier_b_cnt}")

    # -------------------------------------------------------------------------
    # Full Exact Production Evaluation (BOTH one-sided and signed)
    # -------------------------------------------------------------------------
    ckg_plus_items = ctx["ckg_plus_items"]
    ckg_signed_items = ctx["ckg_signed_items"]

    tot_p_d = tot_p_d1 = tot_p_d2 = 0
    for vp_tb, vmult in plus_orbits.items():
        od, od1, od2 = _eval_single_plus_orbit(
            vp_tb, t_base, n_rep, t, Gp_S, ckg_plus_items, s1_fac_lo, c1_fac_hi
        )
        tot_p_d += vmult * od
        tot_p_d1 += vmult * od1
        tot_p_d2 += vmult * od2

    tot_s_d = tot_s_d1 = tot_s_d2 = 0
    for (vp_tb, vm_tb), vmult in signed_orbits.items():
        od, od1, od2 = _eval_single_signed_orbit(
            vp_tb, vm_tb, t_base, n_rep, t, Gp_S, Gm_S, ckg_signed_items, s1_fac_lo, c1_fac_hi
        )
        tot_s_d += vmult * od
        tot_s_d1 += vmult * od1
        tot_s_d2 += vmult * od2

    return {
        "n_orbs_plus": len(plus_orbits),
        "n_orbs_signed": len(signed_orbits),
        "nz_plus": nz_plus,
        "nz_signed": nz_signed,
        "tier_a_plus": tier_a_plus,
        "tier_a_signed": tier_a_signed,
        "tier_b": tier_b_cnt,
        "d_plus": Fraction(tot_p_d, ell * S_HI),
        "d1_plus": Fraction(tot_p_d1, ell * S_HI),
        "d2_plus": Fraction(tot_p_d2, ell * S_HI),
        "d_pm": Fraction(tot_s_d, ell * S_HI),
        "d1_pm": Fraction(tot_s_d1, ell * S_HI),
        "d2_pm": Fraction(tot_s_d2, ell * S_HI),
    }


def compute_local_admissibility(e_pow, allowed_2, q_odd, allowed_odd_dict):
    """
    Computes exact rational natural density of locally admissible residue classes mod M = 2^e * q_odd
    for BOTH one-sided (n = p + 2^nu, nu >= e) and signed (n = p +- 2^nu, nu >= e) where
    p mod 2^e in allowed_2 and p mod pf in allowed_odd_dict[pf] for all pf | q_odd.
    """
    mod2 = 1 << e_pow
    M = mod2 * q_odd
    ord_q = 1
    if q_odd > 1:
        x = 2 % q_odd
        while x != 1:
            x = (x * 2) % q_odd
            ord_q += 1
    pows_2 = [pow(2, nu, M) for nu in range(e_pow, e_pow + ord_q)]
    adm_p = 0
    adm_pm = 0
    for n in range(M):
        if (n % mod2) not in allowed_2:
            continue
        ok_p = False
        ok_m = False
        for pw in pows_2:
            vp = (n - pw) % M
            vm = (n + pw) % M
            if all((vp % pf) in sa for pf, sa in allowed_odd_dict.items()):
                ok_p = True
            if all((vm % pf) in sa for pf, sa in allowed_odd_dict.items()):
                ok_m = True
        if ok_p:
            adm_p += 1
        if ok_p or ok_m:
            adm_pm += 1
    return M, Fraction(adm_p, M), Fraction(adm_pm, M)


# =============================================================================
# 7. Main Certification Driver (All 10 Euler Principal Quadratic Forms)
# =============================================================================

def main():
    t_start = time.perf_counter_ns()
    print("=" * 84)
    print("100% PURE EXACT-Q CERTIFIER: EULER QUADRATIC-FORM PRIME ROMANOV & SIGNED ROMANOV")
    print("  n = (x^2 + d*y^2) + 2^k  AND  |n - (x^2 + d*y^2)| = 2^k  (10 Euler Forms)")
    print("=" * 84)

    # Step 0: Brute-force verify all 10 Euler quadratic-form prime characterizations up to 10,000
    t0 = time.perf_counter_ns()
    n_primes_bf, total_cmp_bf, qf_counts = verify_euler_qf_prime_laws(10000)
    require(n_primes_bf == 1228 and total_cmp_bf == 12272, f"Unexpected Step 0 counts: {n_primes_bf}, {total_cmp_bf}")
    t1 = time.perf_counter_ns()
    print(f"[Step 0] Brute-force verified ALL 10 Euler QF prime laws over {n_primes_bf} odd primes <= 10,000 ({total_cmp_bf} coprime comparisons, 0 mismatches, {(t1 - t0) // 1000000} ms)")

    # Step 1: Self-contained base-2 dual kernel A_{ell_0, 2}^+ & A_{ell_0, 2}^- at P1 = 20,000,000
    P1 = 20000000
    ts0 = time.perf_counter_ns()
    spf = build_odd_spf(P1)
    keys_s, vals_hi_s = build_log1p_table_S(200000)
    c2_hi_frac, c2_hi_s = compute_C2_upper_exact_Q(20000)
    ord_p_all = build_verified_prime_orders_base_b(spf, P1, 2)
    base_primes = [3, 5, 7, 13, 17]
    extra_primes = [11, 31, 41, 151]
    (
        t_ord, divs_t, n_bf_minus, tail_p_ub_S, avg_p_ub_S, tail_m_ub_S, avg_m_ub_S
    ) = compute_exact_Q_signed_A_ell_base_b(
        2, base_primes, extra_primes, spf, ord_p_all, keys_s, vals_hi_s, P1=P1
    )
    require(n_bf_minus == 86, f"Expected all 86 eligible small q <= 500 for b=2, got {n_bf_minus}")
    C1_exact = Fraction(11754061837036680, 1781072417989817)
    eps_charge = Fraction(1, 1000000)
    ctx = build_shared_base2_tables(
        base_primes, extra_primes, ord_p_all, t_ord, avg_p_ub_S, avg_m_ub_S,
        C1_exact, eps_charge, c2_hi_frac
    )
    ts1 = time.perf_counter_ns()
    print(
        f"[Step 1] Base-2 Dual Kernel at P1={P1}, ell={ctx['ell']}, t={t_ord}, bf_A^-={n_bf_minus}, "
        f"C2<={fmt_dec_up(c2_hi_s, S_HI, 10)}, ckg_plus={len(ctx['ckg_plus_items'])}, "
        f"ckg_signed={len(ctx['ckg_signed_items'])} ({(ts1 - ts0) // 1000000} ms)"
    )

    # Step 2: Evaluate all 6 odd-modulus congruence families dividing ell_base = 23,205
    # Tuple: (q_odd, label, allowed_mod_p, exp_nz_plus, exp_nz_signed)
    odd_families = [
        (1,  "q_odd=1  (all odd p)",            {},                           23205, 23205),
        (3,  "q_odd=3  (p == 1 mod 3)",         {3: {1}},                     15470, 15470),
        (5,  "q_odd=5  (p == 1,4 mod 5)",       {5: {1, 4}},                  18564, 23205),
        (7,  "q_odd=7  (p == 1,2,4 mod 7)",     {7: {1, 2, 4}},               19686, 23205),
        (13, "q_odd=13 (QR mod 13)",            {13: {1, 3, 4, 9, 10, 12}},   21590, 23205),
        (15, "q_odd=15 (p == 1,4 mod 15)",      {3: {1}, 5: {1, 4}},          10829, 15470),
    ]
    fam_res = {}
    for qo, label, adict, exp_nz_p, exp_nz_s in odd_families:
        tf0 = time.perf_counter_ns()
        res = eval_euler_odd_family(label, adict, ctx)
        require(res["nz_plus"] == exp_nz_p, f"{label}: nz_plus {res['nz_plus']} != {exp_nz_p}")
        require(res["nz_signed"] == exp_nz_s, f"{label}: nz_signed {res['nz_signed']} != {exp_nz_s}")
        tf1 = time.perf_counter_ns()
        fam_res[qo] = (adict, res)
        print("-" * 84)
        print(
            f"[Step 2 | {label}] orbs=({res['n_orbs_plus']}+, {res['n_orbs_signed']}+-), "
            f"nz=({res['nz_plus']}+, {res['nz_signed']}+-)/23205, "
            f"Tier-A=({res['tier_a_plus']}+, {res['tier_a_signed']}+-), Tier-B={res['tier_b']} PASS "
            f"({(tf1 - tf0) // 1000000} ms)"
        )
        print(
            f"  ONE-SIDED: d+ >= {fmt_frac_trunc(res['d_plus'], 8)} | "
            f"d1+ >= {fmt_frac_trunc(res['d1_plus'], 8)} | "
            f"d<=2+ >= {fmt_frac_trunc(res['d2_plus'], 8)}"
        )
        print(
            f"  SIGNED:    d+- >= {fmt_frac_trunc(res['d_pm'], 8)} | "
            f"d1+-_loc >= {fmt_frac_trunc(res['d1_pm'], 8)} | "
            f"d<=2+-_loc >= {fmt_frac_trunc(res['d2_pm'], 8)}"
        )

    # Step 3: Exact 2^e-power-modulus transfer to all 10 Euler Principal Quadratic Forms
    # Locked tuple: (d_plus_lb, d1_plus_lb, d2_plus_lb, d_pm_lb, d1_pm_lb, d2_pm_lb, exp_adm_p, exp_adm_pm, rel_p_lb, rel_pm_lb)
    euler_forms = [
        (1,  "x^2 + y^2",    1,  2, {1},    Fraction(1, 2),
         (Fraction(6461344, 10**8), Fraction(281, 10**8), Fraction(16192, 10**8),
          Fraction(7003209, 10**8), Fraction(0, 1), Fraction(0, 1),
          Fraction(1, 4), Fraction(1, 4), Fraction(258453, 10**6), Fraction(280128, 10**6))),
        (2,  "x^2 + 2y^2",   1,  3, {1, 3}, Fraction(1, 2),
         (Fraction(6461344, 10**8), Fraction(281, 10**8), Fraction(16192, 10**8),
          Fraction(7003209, 10**8), Fraction(0, 1), Fraction(0, 1),
          Fraction(1, 4), Fraction(1, 4), Fraction(258453, 10**6), Fraction(280128, 10**6))),
        (-2, "x^2 - 2y^2",   1,  3, {1, 7}, Fraction(1, 2),
         (Fraction(6461344, 10**8), Fraction(281, 10**8), Fraction(16192, 10**8),
          Fraction(7003209, 10**8), Fraction(0, 1), Fraction(0, 1),
          Fraction(1, 4), Fraction(1, 4), Fraction(258453, 10**6), Fraction(280128, 10**6))),
        (3,  "x^2 + 3y^2",   3,  1, {1},    Fraction(1, 1),
         (Fraction(8322504, 10**8), Fraction(562, 10**8), Fraction(32385, 10**8),
          Fraction(9203838, 10**8), Fraction(0, 1), Fraction(0, 1),
          Fraction(1, 3), Fraction(1, 3), Fraction(249675, 10**6), Fraction(276115, 10**6))),
        (5,  "x^2 + 5y^2",   5,  2, {1},    Fraction(1, 2),
         (Fraction(4842301, 10**8), Fraction(562, 10**8), Fraction(32383, 10**8),
          Fraction(6458329, 10**8), Fraction(281, 10**8), Fraction(16191, 10**8),
          Fraction(1, 4), Fraction(1, 4), Fraction(193692, 10**6), Fraction(258333, 10**6))),
        (6,  "x^2 + 6y^2",   3,  3, {1, 7}, Fraction(1, 2),
         (Fraction(4161252, 10**8), Fraction(281, 10**8), Fraction(16192, 10**8),
          Fraction(4601919, 10**8), Fraction(0, 1), Fraction(0, 1),
          Fraction(1, 6), Fraction(1, 6), Fraction(249675, 10**6), Fraction(276115, 10**6))),
        (7,  "x^2 + 7y^2",   7,  1, {1},    Fraction(1, 1),
         (Fraction(9976781, 10**8), Fraction(4748, 10**8), Fraction(196263, 10**8),
          Fraction(13069041, 10**8), Fraction(0, 1), Fraction(852, 10**8),
          Fraction(3, 7), Fraction(1, 2), Fraction(232791, 10**6), Fraction(261380, 10**6))),
        (10, "x^2 + 10y^2",  5,  3, {1, 3}, Fraction(1, 2),
         (Fraction(4842301, 10**8), Fraction(562, 10**8), Fraction(32383, 10**8),
          Fraction(6458329, 10**8), Fraction(281, 10**8), Fraction(16191, 10**8),
          Fraction(1, 4), Fraction(1, 4), Fraction(193692, 10**6), Fraction(258333, 10**6))),
        (13, "x^2 + 13y^2",  13, 2, {1},    Fraction(1, 2),
         (Fraction(5429848, 10**8), Fraction(2794, 10**8), Fraction(117492, 10**8),
          Fraction(6533307, 10**8), Fraction(139, 10**8), Fraction(6241, 10**8),
          Fraction(1, 4), Fraction(1, 4), Fraction(217193, 10**6), Fraction(261332, 10**6))),
        (15, "x^2 + 15y^2",  15, 1, {1},    Fraction(1, 1),
         (Fraction(5508437, 10**8), Fraction(843, 10**8), Fraction(48574, 10**8),
          Fraction(8357158, 10**8), Fraction(562, 10**8), Fraction(32383, 10**8),
          Fraction(7, 30), Fraction(1, 3), Fraction(236075, 10**6), Fraction(250714, 10**6))),
    ]

    print("=" * 84)
    print("[Step 3] EXACT 2^e-POWER-MODULUS TRANSFER TO ALL 10 EULER QUADRATIC FORMS")
    print("=" * 84)
    for d, fname, qo, e_pow, a2_set, sc2, lbs in euler_forms:
        adict, res = fam_res[qo]
        require(sc2 == Fraction(len(a2_set), 1 << (e_pow - 1)), f"d={d}: scale_2_frac mismatch")
        M_loc, adm_p, adm_pm = compute_local_admissibility(e_pow, a2_set, qo, adict)
        dp = sc2 * res["d_plus"]
        d1p = sc2 * res["d1_plus"]
        d2p = sc2 * res["d2_plus"]
        dpm = sc2 * res["d_pm"]
        d1pm = sc2 * res["d1_pm"]
        d2pm = sc2 * res["d2_pm"]
        rel_p = frac_div(dp, adm_p)
        rel_pm = frac_div(dpm, adm_pm)
        lb_dp, lb_d1p, lb_d2p, lb_dpm, lb_d1pm, lb_d2pm, exp_ap, exp_apm, lb_rp, lb_rpm = lbs
        require(adm_p == exp_ap and adm_pm == exp_apm, f"d={d}: local adm mismatch ({adm_p},{adm_pm}) != ({exp_ap},{exp_apm})")
        require(dp > lb_dp, f"d={d}: d_plus {dp} <= locked {lb_dp}")
        require(d1p > lb_d1p, f"d={d}: d1_plus {d1p} <= locked {lb_d1p}")
        require(d2p > lb_d2p, f"d={d}: d2_plus {d2p} <= locked {lb_d2p}")
        require(dpm > lb_dpm and dpm > dp, f"d={d}: d_pm {dpm} <= locked {lb_dpm}")
        require(rel_p > lb_rp and rel_pm > lb_rpm, f"d={d}: relative density below locked threshold")
        if lb_d1pm > 0:
            require(d1pm > lb_d1pm, f"d={d}: d1_pm {d1pm} <= locked {lb_d1pm}")
        if lb_d2pm > 0:
            require(d2pm > lb_d2pm, f"d={d}: d2_pm {d2pm} <= locked {lb_d2pm}")
        print(
            f"d={d:3d} ({fname:11s}) | mod {M_loc:2d} adm=({str(adm_p):>4s}+, {str(adm_pm):>4s}+-) | "
            f"d+ >= {fmt_frac_trunc(dp, 8)} (rel {fmt_frac_trunc(rel_p, 6)}) | "
            f"d1+ >= {fmt_frac_trunc(d1p, 8)} | d<=2+ >= {fmt_frac_trunc(d2p, 8)}"
        )
        print(
            f"                      | SIGNED: "
            f"d+- >= {fmt_frac_trunc(dpm, 8)} (rel {fmt_frac_trunc(rel_pm, 6)}) | "
            f"d1+-_loc >= {fmt_frac_trunc(d1pm, 8)} | d<=2+-_loc >= {fmt_frac_trunc(d2pm, 8)}"
        )

    t_end = time.perf_counter_ns()
    print("=" * 84)
    print(f"ALL 10 EULER QUADRATIC-FORM ROMANOV & SIGNED ROMANOV BOUNDS CERTIFIED! WALL TIME: {(t_end - t_start) // 1000000} ms")
    print("ZERO FLOAT, ZERO ASSERT, ZERO TRUE-DIVISION, ZERO EXTERNAL R_0(2) (AST VERIFIED EXTERNALLY).")


if __name__ == "__main__":
    main()
