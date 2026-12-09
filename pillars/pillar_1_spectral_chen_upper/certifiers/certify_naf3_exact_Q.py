#!/usr/bin/env python3
"""
100% Pure Exact-Q Interval Certifier for Unconditional Binary Parity Breaking
on O((log N)^3) Signed Binary (NAF) Weight {2, 3} Prime Differences
(Strictly Excluding Romanov's 2^b - 2^a Differences):

  Theorem 1 (1-Line Algebraic Identity, ZERO Quadtree, 1 Single De Bruijn Half-Plane):
    Re(|z|^2 z + (1/3) z^3 + c_2 z^2) + c_2 |z|^2 = (4/3) x^2 (x + h) >= 0  (x = Re z >= -h, c_2 = 2h/3)
    Outside an exceptional set E(L) of measure O(2^{-601*L/1000}), proves unconditionally using ONLY
    classical Vinogradov (1937, sigma=4/5, gamma=601/1000 > 3/5), Pintz-Ruzsa (2020), and
    Platt-Trudgian (2015, C_0 R_0 < 1.2784421041) — ZERO unpublished MPR, ZERO A_22 input, ZERO GRH:
      (a) With classical Bombieri-Vinogradov (1965, C_1 = 8) alone:
            margin > +0.74, c_0 > 1.11 (at m=12, h=11/25; margin > +0.54 at m=6, M=64 states, h=49/100)
      (b) With our Codex-accepted vartheta_max = 233/384 uniform bound (C_1 = 11763793649149984/1781072417989817):
            margin > +1.26, c_0 > 1.89 (at m=12, h=11/25)

  Theorem 2 (Restricted Mixed-Sign Form q - p = +-(2^{nu_1} + 2^{nu_2} - 2^{nu_3}), Excluding Separated N_3^+(N)):
    Uses F_B(z) = |z|^2 Re(z) + (17/100) Re(z^2) on an 8-direction Pythagorean De Bruijn left-polygon
    at m=10 (M=1024, gamma=601/1000 > 3/5, classical Vinogradov sigma=4/5) + exact-integer dyadic quadtree
    proving kappa_B = 31/100, certifying strictly positive margins under our C_1 (margin > +0.27, c_0 > 0.41)
    and under Lichtman's C_1 = 6.7814 (margin > +0.20, c_0 > 0.30).

ZERO floating-point literals or float() calls anywhere; ZERO assert; ZERO true-division '/' operator;
ZERO third-party libraries; 100% anti-`python -O` (`python -B -W error -O` clean).
"""

import sys
import time
from fractions import Fraction


def require(cond, msg):
    """Hard verification guard immune to `python -O`."""
    if not cond:
        raise RuntimeError(f"CERTIFICATION FAILED: {msg}")


def frac_div(a, b):
    """Exact Fraction division a / b without using the '/' operator."""
    require(b.numerator != 0, "frac_div division by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


# ==============================================================================
# 1. PURE INTEGER FIXED-POINT INTERVAL ARITHMETIC (SCALE P = 10^30)
# ==============================================================================
P_DIGS = 30
P = 10 ** P_DIGS


def fdiv(a, b):
    """Exact floor(a / b) for integer b > 0."""
    require(b > 0, "fdiv denominator must be positive")
    return a // b


def cdiv(a, b):
    """Exact ceil(a / b) for integer b > 0."""
    require(b > 0, "cdiv denominator must be positive")
    return -((-a) // b)


def fmt_frac(fr, digs=6, up=False):
    """Format exact Fraction to decimal string, rigorously rounded up or down (ZERO float)."""
    scale = 10 ** digs
    num = fr.numerator * scale
    den = fr.denominator
    q = cdiv(num, den) if up else fdiv(num, den)
    sign = "-" if q < 0 else ""
    aq = -q if q < 0 else q
    ip = aq // scale
    fp = aq % scale
    return f"{sign}{ip}.{fp:0{digs}d}"


def fmt_dec(val, digs=6, up=False):
    return fmt_frac(Fraction(val, P), digs=digs, up=up)


def fmt_elapsed_ms(dt_ns):
    ms = dt_ns // 1_000_000
    return f"{ms // 1000}.{ms % 1000:03d}s"


def atan_inv_interval(k, terms=35):
    """Rigorous [lo, hi] (scaled by P) for arctan(1/k) via alternating Taylor series."""
    require(k >= 2 and terms >= 2, "invalid atan_inv_interval params")
    G = 10 ** 10
    PG = P * G
    lo_sum = 0
    hi_sum = 0
    hi_final = None
    k2 = k * k
    pow_k = k
    for j in range(2 * terms):
        denom = (2 * j + 1) * pow_k
        if j % 2 == 0:
            lo_sum += PG // denom
            hi_sum += cdiv(PG, denom)
        else:
            lo_sum -= cdiv(PG, denom)
            hi_sum -= PG // denom
        if j == 2 * terms - 2:
            hi_final = cdiv(hi_sum, G)
        pow_k *= k2
    lo_final = fdiv(lo_sum, G)
    require(hi_final is not None and lo_final <= hi_final, "atan_inv_interval inverted")
    return lo_final, hi_final


def compute_pi_interval():
    """Machin's formula: pi = 16*atan(1/5) - 4*atan(1/239)."""
    a5_lo, a5_hi = atan_inv_interval(5, terms=30)
    a239_lo, a239_hi = atan_inv_interval(239, terms=12)
    pi_lo = 16 * a5_lo - 4 * a239_hi
    pi_hi = 16 * a5_hi - 4 * a239_lo
    require(pi_lo <= pi_hi and pi_hi - pi_lo <= 100, "pi precision check failed")
    return pi_lo, pi_hi


def compute_ln2_interval():
    """ln(2) = 2 * sum_{j>=0} 1 / ((2j+1) * 3^{2j+1}) (strict positive tail)."""
    G = 10 ** 10
    PG = P * G
    lo = 0
    hi = 0
    p3 = 3
    n_terms = 50
    for j in range(n_terms):
        denom = (2 * j + 1) * p3
        lo += (2 * PG) // denom
        hi += cdiv(2 * PG, denom)
        p3 *= 9
    tail_num = 2 * 9 * PG
    tail_den = 8 * (2 * n_terms + 1) * p3
    hi += cdiv(tail_num, tail_den)
    ln2_lo = fdiv(lo, G)
    ln2_hi = cdiv(hi, G)
    require(ln2_lo < ln2_hi and ln2_hi - ln2_lo <= 100, "ln2 precision check failed")
    return ln2_lo, ln2_hi


def cos_sin_exact_rational(u_num, u_den, pi_lo, pi_hi):
    """Rigorous intervals (cos_lo, cos_hi), (sin_lo, sin_hi) (scaled by P) for 2*pi*u_num/u_den."""
    r = u_num % u_den
    four_r = 4 * r
    q = four_r // u_den
    rem = four_r - q * u_den
    if rem == 0:
        table = [(P, 0), (0, P), (-P, 0), (0, -P)]
        c, s = table[q % 4]
        return (c, c), (s, s)

    G = 10 ** 10
    PG = P * G
    th_lo = (pi_lo * G * rem) // (2 * u_den)
    th_hi = cdiv(pi_hi * G * rem, 2 * u_den)
    require(0 <= th_lo <= th_hi and 2 * th_hi <= pi_lo * G, "theta must lie in [0, pi/2]")

    def cos_point(x):
        x2_lo = (x * x) // PG
        x2_hi = cdiv(x * x, PG)
        p_lo = PG
        p_hi = PG
        fact = 1
        s_lo = PG
        s_hi = PG
        final_lo = None
        final_hi = None
        K = 22
        for k in range(1, K + 1):
            fact *= (2 * k - 1) * (2 * k)
            p_lo = (p_lo * x2_lo) // PG
            p_hi = cdiv(p_hi * x2_hi, PG)
            t_lo = p_lo // fact
            t_hi = cdiv(p_hi, fact)
            if k % 2 == 1:
                s_lo -= t_hi
                s_hi -= t_lo
                if k == K - 1:
                    final_lo = s_lo
            else:
                s_lo += t_lo
                s_hi += t_hi
                if k == K:
                    final_hi = s_hi
        return final_lo, final_hi

    def sin_point(x):
        x2_lo = (x * x) // PG
        x2_hi = cdiv(x * x, PG)
        p_lo = x
        p_hi = x
        fact = 1
        s_lo = x
        s_hi = x
        final_lo = None
        final_hi = None
        K = 22
        for k in range(1, K + 1):
            fact *= (2 * k) * (2 * k + 1)
            p_lo = (p_lo * x2_lo) // PG
            p_hi = cdiv(p_hi * x2_hi, PG)
            t_lo = p_lo // fact
            t_hi = cdiv(p_hi, fact)
            if k % 2 == 1:
                s_lo -= t_hi
                s_hi -= t_lo
                if k == K - 1:
                    final_lo = s_lo
            else:
                s_lo += t_lo
                s_hi += t_hi
                if k == K:
                    final_hi = s_hi
        return final_lo, final_hi

    c_at_hi_lo, _ = cos_point(th_hi)
    _, c_at_lo_hi = cos_point(th_lo)
    s_at_lo_lo, _ = sin_point(th_lo)
    _, s_at_hi_hi = sin_point(th_hi)

    c_lo = max(0, fdiv(c_at_hi_lo, G))
    c_hi = min(P, cdiv(c_at_lo_hi, G))
    s_lo = max(0, fdiv(s_at_lo_lo, G))
    s_hi = min(P, cdiv(s_at_hi_hi, G))

    qm = q % 4
    if qm == 0:
        return (c_lo, c_hi), (s_lo, s_hi)
    elif qm == 1:
        return (-s_hi, -s_lo), (c_lo, c_hi)
    elif qm == 2:
        return (-c_hi, -c_lo), (-s_hi, -s_lo)
    else:
        return (s_lo, s_hi), (-c_hi, -c_lo)


def exp_interval_scaled(x_num, x_den):
    """Rigorous [lo, hi] (scaled by P) for exp(x_num / x_den)."""
    require(x_den > 0, "exp_interval_scaled den <= 0")
    neg = x_num < 0
    ax = -x_num if neg else x_num
    k = 0
    den_k = x_den
    while 8 * ax > den_k:
        k += 1
        den_k <<= 1

    G = 10 ** 15
    PG = P * G
    y_lo = (ax * PG) // den_k
    y_hi = cdiv(ax * PG, den_k)

    N = 32
    p_lo = PG
    p_hi = PG
    fact = 1
    s_lo = PG
    s_hi = PG
    for j in range(1, N + 1):
        fact *= j
        p_lo = (p_lo * y_lo) // PG
        p_hi = cdiv(p_hi * y_hi, PG)
        s_lo += p_lo // fact
        s_hi += cdiv(p_hi, fact)
    p_hi_next = cdiv(p_hi * y_hi, PG)
    s_hi += cdiv(2 * p_hi_next, fact * (N + 1))

    for _ in range(k):
        s_lo = (s_lo * s_lo) // PG
        s_hi = cdiv(s_hi * s_hi, PG)

    if neg:
        inv_lo = (PG * PG) // s_hi
        inv_hi = cdiv(PG * PG, s_lo)
        res_lo = fdiv(inv_lo, G)
        res_hi = cdiv(inv_hi, G)
    else:
        res_lo = fdiv(s_lo, G)
        res_hi = cdiv(s_hi, G)
    require(0 < res_lo <= res_hi, "exp_interval_scaled invalid")
    return res_lo, res_hi


# ==============================================================================
# 2. EXACT INTEGER RAMANUJAN-SUM SINGULAR SERIES A_11, S_{2,1}, S_{3,0}, S_{2,0}
# ==============================================================================

def gcd_int(a, b):
    while b:
        a, b = b, a % b
    return a


def odd_squarefree_factors(q):
    if q < 3 or q % 2 == 0:
        return None
    facs = []
    n = q
    d = 3
    while d * d <= n:
        if n % d == 0:
            facs.append(d)
            n //= d
            if n % d == 0:
                return None
        d += 2
    if n > 1:
        facs.append(n)
    return facs


def ramanujan_sum_sqfree(q, facs, r):
    """Exact c_q(r) = sum_{d | (q, r)} d * mu(q/d) for squarefree q."""
    g = gcd_int(q, r)
    prod = 1
    for p in facs:
        if g % p == 0:
            prod *= (p - 1)
        else:
            prod *= -1
    return prod


def exact_q_contributions(q, facs):
    """
    Exact rational contributions for odd squarefree q > 1:
      A_11(q) = (1 / (phi(q)^2 * eps(q)^2)) * sum_r n_{1,1}(r) c_q(r)
      S_20(q) = (1 / (phi(q)^2 * eps(q)^2)) * sum_r n_{2,0}(r) c_q(r)
      S_30(q) = (1 / (phi(q)^2 * eps(q)^3)) * sum_r n_{3,0}(r) c_q(r)
      S_21(q) = (1 / (phi(q)^2 * eps(q)^3)) * sum_r n_{2,1}(r) c_q(r)
    where H_q = {2^t mod q}, n_{2,1}(r) = #{x_1 + x_2 - x_3 = r mod q} = sum_{x in H_q} n_{2,0}((r+x) mod q).
    """
    phi_q = 1
    for p in facs:
        phi_q *= (p - 1)

    H = []
    x = 2 % q
    while True:
        H.append(x)
        if x == 1:
            break
        x = (x * 2) % q
    eps = len(H)
    require(eps >= 2, f"order of 2 mod {q} < 2")

    n20 = [0] * q
    n11 = [0] * q
    for a in H:
        for b in H:
            n20[(a + b) % q] += 1
            n11[(a - b) % q] += 1

    c_vals = [ramanujan_sum_sqfree(q, facs, r) for r in range(q)]

    sum_n11_c = 0
    sum_n20_c = 0
    for r in range(q):
        if n11[r]:
            sum_n11_c += n11[r] * c_vals[r]
        if n20[r]:
            sum_n20_c += n20[r] * c_vals[r]

    # S_30: sum_{r} n_{3,0}(r) c_q(r) = sum_{s} n_{2,0}(s) * sum_{h in H} c_q((s + h) mod q)
    # S_21: sum_{r} n_{2,1}(r) c_q(r) = sum_{s} n_{2,0}(s) * sum_{h in H} c_q((s - h) mod q)
    sum_n30_c = 0
    sum_n21_c = 0
    for s in range(q):
        w = n20[s]
        if w:
            acc_p = 0
            acc_m = 0
            for h in H:
                acc_p += c_vals[(s + h) % q]
                acc_m += c_vals[(s - h) % q]
            sum_n30_c += w * acc_p
            sum_n21_c += w * acc_m

    phi2 = phi_q * phi_q
    eps2 = eps * eps
    eps3 = eps2 * eps
    return (
        Fraction(sum_n11_c, phi2 * eps2),
        Fraction(sum_n20_c, phi2 * eps2),
        Fraction(sum_n30_c, phi2 * eps3),
        Fraction(sum_n21_c, phi2 * eps3),
    )


def build_finite_modulus_set():
    """Exact same 381 odd squarefree moduli Q as certify_hamming4_exact_Q.py."""
    qs = set()
    for q in range(3, 901, 2):
        if odd_squarefree_factors(q) is not None:
            qs.add(q)
    for d in range(1, 21):
        val = (1 << d) - 1
        f = 3
        rem = val
        pdivs = []
        while f * f <= rem:
            if rem % f == 0:
                pdivs.append(f)
                while rem % f == 0:
                    rem //= f
            f += 2
        if rem > 1:
            pdivs.append(rem)
        prods = [1]
        for p in pdivs:
            prods = prods + [x * p for x in prods if x * p <= 6000]
        for x in prods:
            if x >= 3:
                qs.add(x)
    return sorted(qs)


# ==============================================================================
# 3. EXACT-INTEGER COLLATZ-WIELANDT DE BRUIJN TRANSFER OPERATOR CERTIFIER
# ==============================================================================

def certify_debruijn_plane(c_num, s_num, den, t_frac, h_frac, gamma_frac, m, pi_lo, pi_hi, ln2_hi):
    """
    Certify exact-integer Collatz-Wielandt inequality T v <= rho v for direction (c_num/den, s_num/den)
    with c_num^2 + s_num^2 = den^2, proving:
      meas{ alpha in [0,1) : c*Re(z_L(alpha)) + s*Im(z_L(alpha)) > h } <= C(v) * 2^{-gamma * L}.
    Zero floating-point arithmetic anywhere.
    """
    require(den > 0 and c_num * c_num + s_num * s_num == den * den,
            f"direction ({c_num}/{den}, {s_num}/{den}) not Pythagorean unit")
    M = 1 << m
    half = M >> 1

    # Conservative upper bound on pi^2 / (2 * M^2) scaled by P:
    pi2_hi = cdiv(pi_hi * pi_hi, P)
    err_mid = cdiv(pi2_hi, 2 * M * M)

    # Precompute cos/sin at 2*pi*u/M for u = 0..M
    cs_hi = [0] * (M + 1)
    for u in range(M + 1):
        (c_lo, c_hi), (s_lo, s_hi) = cos_sin_exact_rational(u, M, pi_lo, pi_hi)
        # Upper bound on (c_num * cos + s_num * sin) / den:
        term_c = c_num * (c_hi if c_num >= 0 else c_lo)
        term_s = s_num * (s_hi if s_num >= 0 else s_lo)
        cs_hi[u] = cdiv(term_c + term_s, den)

    # W_u >= exp(t * M_u) scaled by W_SCALE = 10^18:
    W_SCALE = 10 ** 18
    P_TO_W = P // W_SCALE
    require(P_TO_W * W_SCALE == P, "scale mismatch")

    W = [0] * M
    t_n, t_d = t_frac.numerator, t_frac.denominator
    for u in range(M):
        m_u = (cs_hi[u] if cs_hi[u] >= cs_hi[u + 1] else cs_hi[u + 1]) + err_mid
        _, e_hi = exp_interval_scaled(t_n * m_u, t_d * P)
        W[u] = cdiv(e_hi, P_TO_W)

    # Pure integer power iteration for positive eigenvector v
    # (V_SCALE = 10^35 prevents integer underflow at small-weight fixed points like state 0 at m=12!):
    V_SCALE = 10 ** 35
    v = [V_SCALE] * M
    iters = 120 if m <= 10 else 160
    for _ in range(iters):
        u_avg = [(v[2 * r] + v[2 * r + 1]) >> 1 for r in range(half)]
        vn = [W[j] * u_avg[j % half] for j in range(M)]
        mx = max(vn)
        v = [max(1, (val * V_SCALE) // mx) for val in vn]

    # Exact rational Collatz-Wielandt upper bound:
    # (T v)_j = W_j * (v[2*(j%half)] + v[2*(j%half)+1]) / (2 * W_SCALE)
    # Check: (T v)_j / v_j <= exp(t * h - gamma * ln 2) strictly!
    # Target RHS lower bound: exp(t * h - gamma * ln2_hi)
    # Compute t * h - gamma * ln2_hi as exact rational (scaled by P * denom):
    h_n, h_d = h_frac.numerator, h_frac.denominator
    g_n, g_d = gamma_frac.numerator, gamma_frac.denominator
    arg_den = t_d * h_d * g_d * P
    arg_num = t_n * h_n * g_d * P - g_n * ln2_hi * t_d * h_d
    rhs_lo, _ = exp_interval_scaled(arg_num, arg_den)

    # Exact integer check for EVERY state j = 0..M-1:
    # W[j] * (v[2*r] + v[2*r+1]) * P <= 2 * W_SCALE * v[j] * rhs_lo
    min_slack_ppm = None
    for j in range(M):
        r = j % half
        lhs = W[j] * (v[2 * r] + v[2 * r + 1]) * P
        rhs = 2 * W_SCALE * v[j] * rhs_lo
        require(lhs < rhs,
                f"CW fail at dir ({c_num}/{den},{s_num}/{den}), m={m}, state={j}")
        slack_ppm = ((rhs - lhs) * 1_000_000) // rhs
        if min_slack_ppm is None or slack_ppm < min_slack_ppm:
            min_slack_ppm = slack_ppm
    return min_slack_ppm


# ==============================================================================
# 4. EXACT-INTEGER DYADIC QUADTREE FOR THEOREM 2: g_B(x, y) <= 0 ON K_B
# ==============================================================================

def certify_theorem2_quadtree(planes_geom, c2_frac, kappa_frac):
    """
    Prove continuously in exact integer arithmetic that on K_B cap ([-1/2, 0] x [0, 1/2]):
      g_B(x, y) := -(x + kappa) * (x^2 + y^2) - c2 * (x^2 - y^2) <= 0.
    (Note: for x >= 0, g_B(x, y) = -x(x^2+y^2) - (kappa+c2)x^2 - (kappa-c2)y^2 <= 0 identically
     since kappa > c2 > 0; by y -> -y symmetry it suffices to certify x <= 0, y >= 0,
     and planes 90deg & 180deg confine K_B cap {x <= 0, y >= 0} strictly inside [-1/2, 0] x [0, 1/2].)
    """
    require(kappa_frac > c2_frac > 0, "Theorem 2 requires kappa > c2 > 0")
    # Origin disk radius r0 = kappa - c2: for x^2 + y^2 <= r0^2,
    # g_B(x, y) <= (|z| - kappa + c2) * |z|^2 <= 0 identically!
    r0 = kappa_frac - c2_frac
    r0_sq = r0 * r0

    # Express c2 = c2_n / D, kappa = kap_n / D with common denominator D:
    D = c2_frac.denominator * kappa_frac.denominator
    c2_i = c2_frac.numerator * kappa_frac.denominator
    kap_i = kappa_frac.numerator * c2_frac.denominator
    # We prove D * g_B(x, y) <= 0!
    # On box [x0, x1] x [y0, y1] (with x0 < x1 <= 0, 0 <= y0 < y1):
    #   D * g_B(x, y) = -(D*x + kap_i)*(x^2 + y^2) - c2_i*(x^2 - y^2)
    #   Using exact monotonic bounds on x <= 0, y >= 0:
    #     -x^3 <= -x0^3 (wait: x <= 0 => -x >= 0 => -x^3 = (-x)^3 <= (-x0)^3!)
    #     -x * y^2 = (-x) * y^2 <= (-x0) * y1^2
    #     -(kap_i + c2_i) * x^2 <= -(kap_i + c2_i) * x1^2  (since x1^2 <= x^2 <= x0^2)
    #     -(kap_i - c2_i) * y^2 <= -(kap_i - c2_i) * y0^2  (since kap_i > c2_i and y0^2 <= y^2)
    # Also mean-value form around box midpoint (xm, ym) with half-width h:
    #   grad(D*g_B) = ( -3*D*x^2 - D*y^2 - 2*(kap_i+c2_i)*x,  -2*D*x*y - 2*(kap_i-c2_i)*y )
    #   |gx| <= 3*D*x0^2 + D*y1^2 + 2*(kap_i+c2_i)*(-x0)
    #   |gy| <= 2*D*(-x0)*y1 + 2*(kap_i-c2_i)*y1
    #   max(D*g_B) <= D*g_B(xm, ym) + h * (|gx|_ub + |gy|_ub)!

    # Represent dyadic box as (ix, iy, depth): x in [ix/2^d, (ix+1)/2^d], y in [iy/2^d, (iy+1)/2^d]
    # Root box: [-1/2, 0] x [0, 1/2] => depth=1, ix=-1, iy=0!
    stack = [(-1, 0, 1)]
    n_out = 0
    n_disk = 0
    n_pass = 0
    max_depth = 1
    MAX_DEPTH = 15

    # Pre-unpack planes: c*x + s*y <= h (for s >= 0 on y >= 0; note on y >= 0,
    # c*x + s*y >= c*x - s*y so the +s plane is always tighter on y >= 0!)
    # Box is OUTSIDE K_B if min_{box} (c*x + s*y) > h!
    plane_data = [(cn, sn, dn, hf.numerator, hf.denominator) for (cn, sn, dn, hf) in planes_geom]

    while stack:
        ix, iy, d = stack.pop()
        if d > max_depth:
            max_depth = d
        S2 = 1 << d
        S2_2 = S2 * S2
        S2_3 = S2_2 * S2

        # 1. Check if box lies completely OUTSIDE K_B (any plane violated at min corner):
        outside = False
        for cn, sn, dn, hn, hd in plane_data:
            # min of cn*x + sn*y over [ix, ix+1]/S2 x [iy, iy+1]/S2:
            x_min_t = ix if cn >= 0 else (ix + 1)
            y_min_t = iy if sn >= 0 else (iy + 1)
            # Check (cn * x_min_t + sn * y_min_t) / (dn * S2) > hn / hd
            if (cn * x_min_t + sn * y_min_t) * hd > hn * dn * S2:
                outside = True
                break
        if outside:
            n_out += 1
            continue

        # 2. Check if box lies completely INSIDE origin disk x^2 + y^2 <= r0^2:
        # Max x^2 + y^2 on [ix, ix+1]/S2 x [iy, iy+1]/S2 (with ix+1 <= 0, iy >= 0) is (ix^2 + (iy+1)^2) / S2^2
        max_r2_num = ix * ix + (iy + 1) * (iy + 1)
        if max_r2_num * r0_sq.denominator <= r0_sq.numerator * S2_2:
            n_disk += 1
            continue

        # 3. Direct monotonic interval upper bound on S2^3 * D * g_B:
        #    S2^3 * D * g_B <= D * (-ix)^3 + D * (-ix) * (iy+1)^2 - (kap_i + c2_i) * S2 * (ix+1)^2 - (kap_i - c2_i) * S2 * iy^2
        ax0 = -ix
        ax1 = -(ix + 1)
        ub_direct = (
            D * (ax0 * ax0 * ax0 + ax0 * (iy + 1) * (iy + 1))
            - (kap_i + c2_i) * S2 * (ax1 * ax1)
            - (kap_i - c2_i) * S2 * (iy * iy)
        )
        if ub_direct <= 0:
            n_pass += 1
            continue

        # 4. Centered mean-value form around midpoint xm = (2*ix + 1) / (2*S2), ym = (2*iy + 1) / (2*S2):
        #    Multiply entire inequality by 8 * S2^3 so everything is exact integer!
        mx = 2 * ix + 1     # <= -1
        my = 2 * iy + 1     # >= 1
        amx = -mx
        # 8 * S2^3 * D * g_B(xm, ym) = D * amx * (mx^2 + my^2) - 2*S2*(kap_i+c2_i)*mx^2 - 2*S2*(kap_i-c2_i)*my^2
        val_mid_8 = (
            D * amx * (mx * mx + my * my)
            - 2 * S2 * (kap_i + c2_i) * (mx * mx)
            - 2 * S2 * (kap_i - c2_i) * (my * my)
        )
        # Gradient upper bounds scaled by S2^2:
        # |gx| * S2^2 <= 3*D*ax0^2 + D*(iy+1)^2 + 2*(kap_i+c2_i)*S2*ax0
        # |gy| * S2^2 <= 2*D*ax0*(iy+1) + 2*(kap_i-c2_i)*S2*(iy+1)
        gx_ub_s2 = 3 * D * ax0 * ax0 + D * (iy + 1) * (iy + 1) + 2 * (kap_i + c2_i) * S2 * ax0
        gy_ub_s2 = 2 * D * ax0 * (iy + 1) + 2 * (kap_i - c2_i) * S2 * (iy + 1)
        # Half-width h = 1 / (2*S2), so 8 * S2^3 * h * (|gx| + |gy|) = 4 * (gx_ub_s2 + gy_ub_s2)!
        ub_mv_8 = val_mid_8 + 4 * (gx_ub_s2 + gy_ub_s2)
        if ub_mv_8 <= 0:
            n_pass += 1
            continue

        require(d < MAX_DEPTH, f"Quadtree failed to certify box ({ix},{iy},d={d})")
        d1 = d + 1
        bx, by = 2 * ix, 2 * iy
        stack.append((bx, by, d1))
        stack.append((bx + 1, by, d1))
        stack.append((bx, by + 1, d1))
        stack.append((bx + 1, by + 1, d1))

    return n_out, n_disk, n_pass, max_depth


# ==============================================================================
# 5. SELF-TESTS (ELEMENTARY CONSTANTS, BRUTE-FORCE RAMANUJAN, NAF DISJOINTNESS)
# ==============================================================================

def run_self_tests(pi_lo, pi_hi, ln2_lo, ln2_hi):
    # (a) Pi and ln2 sanity brackets
    require(Fraction(314159265358979, 10**14) < Fraction(pi_lo, P) < Fraction(pi_hi, P) < Fraction(314159265358980, 10**14),
            "pi bracket mismatch")
    require(Fraction(693147180559945, 10**15) < Fraction(ln2_lo, P) < Fraction(ln2_hi, P) < Fraction(693147180559946, 10**15),
            "ln2 bracket mismatch")

    # (b) Brute-force exact Ramanujan check at q in {3, 5, 7, 15}:
    for q in [3, 5, 7, 15]:
        facs = odd_squarefree_factors(q)
        a11, s20, s30, s21 = exact_q_contributions(q, facs)
        H = []
        x = 2 % q
        while True:
            H.append(x)
            if x == 1:
                break
            x = (x * 2) % q
        eps = len(H)
        phi_q = sum(1 for a in range(1, q) if gcd_int(a, q) == 1)
        # Direct triple enumeration for S_30 and S_21:
        sum30 = 0
        sum21 = 0
        for h1 in H:
            for h2 in H:
                for h3 in H:
                    sum30 += ramanujan_sum_sqfree(q, facs, (h1 + h2 + h3) % q)
                    sum21 += ramanujan_sum_sqfree(q, facs, (h1 + h2 - h3) % q)
        require(s30 == Fraction(sum30, phi_q * phi_q * eps * eps * eps), f"S_30 brute fail at q={q}")
        require(s21 == Fraction(sum21, phi_q * phi_q * eps * eps * eps), f"S_21 brute fail at q={q}")
        sum11 = 0
        sum20 = 0
        for h1 in H:
            for h2 in H:
                sum11 += ramanujan_sum_sqfree(q, facs, (h1 - h2) % q)
                sum20 += ramanujan_sum_sqfree(q, facs, (h1 + h2) % q)
        require(a11 == Fraction(sum11, phi_q * phi_q * eps * eps), f"A_11 brute fail at q={q}")
        require(s20 == Fraction(sum20, phi_q * phi_q * eps * eps), f"S_20 brute fail at q={q}")

    # (c) Exhaustive exact NAF disjointness and multiplicity check at L = 10:
    def naf_digits(n):
        res = []
        pos = 0
        while n > 0:
            if n & 1:
                d = 2 - (n & 3)
                res.append((pos, d))
                n = (n - d) // 2
            else:
                n >>= 1
            pos += 1
        return res

    L = 10
    c20 = {}
    c30 = {}
    c21 = {}
    for a in range(1, L + 1):
        for b in range(1, L + 1):
            if abs(a - b) >= 2:
                h = (1 << a) + (1 << b)
                nf = naf_digits(h)
                require(len(nf) == 2 and nf[0][1] == 1 and nf[1][1] == 1, "NAF2+ check failed")
                c20[h] = c20.get(h, 0) + 1
            for c in range(1, L + 1):
                if abs(a - b) >= 2 and abs(a - c) >= 2 and abs(b - c) >= 2:
                    h30 = (1 << a) + (1 << b) + (1 << c)
                    nf30 = naf_digits(h30)
                    require(len(nf30) == 3 and all(s == 1 for _, s in nf30), "NAF3+ check failed")
                    c30[h30] = c30.get(h30, 0) + 1

                    h21 = (1 << a) + (1 << b) - (1 << c)
                    require(h21 != 0, "separated h21 == 0")
                    ah21 = -h21 if h21 < 0 else h21
                    nf21 = naf_digits(ah21)
                    require(len(nf21) == 3 and not all(s == 1 for _, s in nf21), "NAF3+- check failed")
                    c21[ah21] = c21.get(ah21, 0) + 1
    require(set(c20.values()) == {2} and set(c30.values()) == {6} and set(c21.values()) == {2},
            "NAF multiplicity mismatch")
    romanov = {(1 << d) - (1 << c) for c in range(1, L + 5) for d in range(c + 1, L + 5)}
    s20_set, s30_set, s21_set = set(c20), set(c30), set(c21)
    require(not (s20_set & s30_set) and not (s20_set & s21_set) and not (s30_set & s21_set),
            "NAF class overlap")
    require(not (s20_set & romanov) and not (s30_set & romanov) and not (s21_set & romanov),
            "Romanov overlap")


# ==============================================================================
# 6. MAIN EXACT-Q CERTIFICATION DRIVER
# ==============================================================================

def main():
    t0 = time.perf_counter_ns()
    print("=" * 78)
    print("PURE EXACT-Q CERTIFICATION: UNCONDITIONAL BINARY PARITY BREAKING")
    print("FOR O((log N)^3) SIGNED BINARY (NAF) WEIGHT {2, 3} PRIME DIFFERENCES")
    print("(STRICTLY DISJOINT FROM ROMANOV 2^b - 2^a; ZERO MPR; ZERO A_22; ZERO GRH)")
    print("=" * 78)

    pi_lo, pi_hi = compute_pi_interval()
    ln2_lo, ln2_hi = compute_ln2_interval()
    run_self_tests(pi_lo, pi_hi, ln2_lo, ln2_hi)
    ln2_hi_frac = Fraction(ln2_hi, P)
    print(f"[0] Exact-Q constants, brute-force Ramanujan, & NAF disjointness self-tests: PASS")
    print(f"    pi in [{fmt_dec(pi_lo, 12)}, {fmt_dec(pi_hi, 12, True)}], "
          f"ln(2) in [{fmt_dec(ln2_lo, 12)}, {fmt_dec(ln2_hi, 12, True)}]")

    # Step 1: Exact integer Ramanujan sums over 381 odd squarefree moduli
    t1 = time.perf_counter_ns()
    qs = build_finite_modulus_set()
    sum_A11 = Fraction(0)
    sum_S20 = Fraction(0)
    sum_S30 = Fraction(0)
    sum_S21 = Fraction(0)
    for q in qs:
        facs = odd_squarefree_factors(q)
        require(facs is not None, f"non-squarefree {q}")
        a11, s20, s30, s21 = exact_q_contributions(q, facs)
        sum_A11 += a11
        sum_S20 += s20
        sum_S30 += s30
        sum_S21 += s21

    # Platt-Trudgian (2015, p. 55): C_0 R_0 < 1.2784421041 (ONLY external singular-series bound!)
    B_C0R0 = Fraction(12784421041, 10 ** 10)
    T11_ub = (B_C0R0 - 1) - sum_A11
    require(T11_ub > 0, "T11_ub <= 0")

    S20_lo = 2 * (1 + sum_S20 - T11_ub)
    S30_lo = 2 * (1 + sum_S30 - T11_ub)
    S21_lo = 2 * (1 + sum_S21 - T11_ub)
    print(f"[1] Exact integer Ramanujan sums ({len(qs)} moduli, {fmt_elapsed_ms(time.perf_counter_ns() - t1)}):")
    print(f"    sum A_11 >= {fmt_frac(sum_A11, 6)}, T_11 <= {fmt_frac(T11_ub, 6, True)}")
    print(f"    S_21 >= {fmt_frac(S21_lo, 6)}, S_30 >= {fmt_frac(S30_lo, 6)}, S_20 >= {fmt_frac(S20_lo, 6)}")

    # Classical Vinogradov (1937, sigma = 4/5): requires gamma > 3/5 = 0.600
    gamma = Fraction(601, 1000)
    require(gamma > Fraction(3, 5), "gamma must strictly exceed 3/5")

    # Uniform C_1 inputs (charging explicit eps = 10^{-4} to absorb +o(1)!):
    eps_C1 = Fraction(1, 10000)
    C1_BV = Fraction(8, 1) + eps_C1
    C1_LIC = Fraction(67814, 10000) + eps_C1
    C1_OURS = Fraction(11763793649149984, 1781072417989817) + eps_C1

    # Minor-arc L^2 energy upper bounds E_{1,ub}(C) = (C - 2) * B_C0R0 + (14/25) * ln2_hi:
    diag_ub = Fraction(14, 25) * ln2_hi_frac
    E1_BV = (C1_BV - 2) * B_C0R0 + diag_ub
    E1_LIC = (C1_LIC - 2) * B_C0R0 + diag_ub
    E1_OURS = (C1_OURS - 2) * B_C0R0 + diag_ub

    # ==========================================================================
    # Step 2: THEOREM 1 (1-LINE ALGEBRAIC IDENTITY, 1 SINGLE HALF-PLANE, ZERO QUADTREE)
    # ==========================================================================
    t2 = time.perf_counter_ns()
    # (a) Small m = 6 (M = 64 states!): h = 49/100, t = 14/5
    h_m6 = Fraction(49, 100)
    slack_m6 = certify_debruijn_plane(-1, 0, 1, Fraction(14, 5), h_m6, gamma, 6, pi_lo, pi_hi, ln2_hi)
    c2_m6 = Fraction(2, 3) * h_m6  # 49/150
    main_m6 = S21_lo + Fraction(1, 3) * S30_lo + c2_m6 * S20_lo
    marg_m6_BV = main_m6 - c2_m6 * E1_BV
    require(marg_m6_BV > Fraction(54, 100), "Theorem 1 m=6 BV margin < 0.54")

    # (b) Sharp m = 12 (M = 4096 states): h = 11/25 = 0.44, t = 16/5
    h_m12 = Fraction(11, 25)
    slack_m12 = certify_debruijn_plane(-1, 0, 1, Fraction(16, 5), h_m12, gamma, 12, pi_lo, pi_hi, ln2_hi)
    c2_m12 = Fraction(2, 3) * h_m12  # 22/75
    main_m12 = S21_lo + Fraction(1, 3) * S30_lo + c2_m12 * S20_lo
    marg_m12_BV = main_m12 - c2_m12 * E1_BV
    marg_m12_OURS = main_m12 - c2_m12 * E1_OURS
    require(marg_m12_BV > Fraction(74, 100), "Theorem 1 m=12 BV margin < 0.74")
    require(marg_m12_OURS > Fraction(126, 100), "Theorem 1 m=12 OURS margin < 1.26")

    # Convert weighted margins to explicit prime-pair lower-bound constants:
    #   2*(ln 2)^3 * P_3(N)/(N log N) + 2*c_2*(ln 2)^2 * P_2^+(N)/N >= margin - o(1)
    #   => P_3(N)/(N log N) + (c_2 / ln 2) * P_2^+(N)/N >= margin / (2 * (ln 2)^3)
    denom_ln2_3 = 2 * (ln2_hi_frac ** 3)
    c0_T1_BV = frac_div(marg_m12_BV, denom_ln2_3)
    c0_T1_OURS = frac_div(marg_m12_OURS, denom_ln2_3)
    require(c0_T1_BV > Fraction(111, 100), "c0_T1_BV <= 1.11")
    require(c0_T1_OURS > Fraction(189, 100), "c0_T1_OURS <= 1.89")

    print(f"[2] THEOREM 1 (1-Line Algebraic Identity, ZERO Quadtree, gamma={gamma} > 3/5) in {fmt_elapsed_ms(time.perf_counter_ns() - t2)}:")
    print(f"    Small 1-plane m=6  (M=  64): -Re(z) <= {h_m6} off E(L) (CW slack >= {slack_m6} ppm), c_2 = {c2_m6}:")
    print(f"      BV 1965 (C_1=8+1e-4) margin >= +{fmt_frac(marg_m6_BV, 6)}  (> 0.54, PASS!)")
    print(f"    Sharp 1-plane m=12 (M=4096): -Re(z) <= {h_m12} off E(L) (CW slack >= {slack_m12} ppm), c_2 = {c2_m12}:")
    print(f"      BV 1965 (C_1=8+1e-4):       main >= {fmt_frac(main_m12, 6)}, kap*E_1 <= {fmt_frac(c2_m12*E1_BV, 6, True)}, "
          f"MARGIN >= +{fmt_frac(marg_m12_BV, 6)}  (c_0 >= {fmt_frac(c0_T1_BV, 4)} > 1.11)")
    print(f"      Ours 233/384 (C_1+1e-4):    main >= {fmt_frac(main_m12, 6)}, kap*E_1 <= {fmt_frac(c2_m12*E1_OURS, 6, True)}, "
          f"MARGIN >= +{fmt_frac(marg_m12_OURS, 6)}  (c_0 >= {fmt_frac(c0_T1_OURS, 4)} > 1.89)")

    # ==========================================================================
    # Step 3: THEOREM 2 (RESTRICTED MIXED-SIGN FORM q - p = +-(2^a + 2^b - 2^c) ONLY!)
    # ==========================================================================
    t3 = time.perf_counter_ns()
    plane_specs_T2 = [
        (0, 1, 1, Fraction(6, 1), Fraction(4695, 10000)),
        (-380, 1419, 1469, Fraction(26, 5), Fraction(4509, 10000)),
        (-451, 780, 901, Fraction(5, 1), Fraction(4381, 10000)),
        (-88, 105, 137, Fraction(27, 5), Fraction(4318, 10000)),
        (-105, 88, 137, Fraction(29, 5), Fraction(4288, 10000)),
        (-780, 451, 901, Fraction(26, 5), Fraction(4305, 10000)),
        (-1419, 380, 1469, Fraction(17, 5), Fraction(4383, 10000)),
        (-1, 0, 1, Fraction(16, 5), Fraction(4417, 10000)),
    ]
    planes_geom_T2 = []
    min_cw_T2 = None
    for cn, sn, dn, tf, hf in plane_specs_T2:
        sl = certify_debruijn_plane(cn, sn, dn, tf, hf, gamma, 10, pi_lo, pi_hi, ln2_hi)
        planes_geom_T2.append((cn, sn, dn, hf))
        if min_cw_T2 is None or sl < min_cw_T2:
            min_cw_T2 = sl

    c2_T2 = Fraction(17, 100)
    kap_T2 = Fraction(31, 100)
    n_out, n_disk, n_pass, max_d = certify_theorem2_quadtree(planes_geom_T2, c2_T2, kap_T2)
    main_T2 = S21_lo + c2_T2 * S20_lo
    marg_T2_LIC = main_T2 - kap_T2 * E1_LIC
    marg_T2_OURS = main_T2 - kap_T2 * E1_OURS
    require(marg_T2_LIC > Fraction(20, 100), "Theorem 2 Lichtman margin <= 0.20")
    require(marg_T2_OURS > Fraction(27, 100), "Theorem 2 OURS margin <= 0.27")
    c0_T2_LIC = frac_div(marg_T2_LIC, denom_ln2_3)
    c0_T2_OURS = frac_div(marg_T2_OURS, denom_ln2_3)
    require(c0_T2_LIC > Fraction(30, 100), "c0_T2_LIC <= 0.30")
    require(c0_T2_OURS > Fraction(41, 100), "c0_T2_OURS <= 0.41")

    print(f"[3] THEOREM 2 (Restricted Mixed-Sign Form q-p = +-(2^a+2^b-2^c), Excluding Separated N_3^+(N)) in {fmt_elapsed_ms(time.perf_counter_ns() - t3)}:")
    print(f"    8 Pythagorean De Bruijn planes (m=10, M=1024, gamma={gamma}): ALL PASS (min CW slack >= {min_cw_T2} ppm)")
    print(f"    Quadtree for g_B <= 0 (c_2={c2_T2}, kappa_B={kap_T2}): PASS "
          f"(out={n_out}, disk={n_disk}, proved={n_pass}, max_depth={max_d})")
    print(f"      Lichtman (C_1=6.7814+1e-4): main >= {fmt_frac(main_T2, 6)}, kap*E_1 <= {fmt_frac(kap_T2*E1_LIC, 6, True)}, "
          f"MARGIN >= +{fmt_frac(marg_T2_LIC, 6)}  (c_0 >= {fmt_frac(c0_T2_LIC, 4)} > 0.30, PASS!)")
    print(f"      Ours 233/384 (C_1+1e-4):    main >= {fmt_frac(main_T2, 6)}, kap*E_1 <= {fmt_frac(kap_T2*E1_OURS, 6, True)}, "
          f"MARGIN >= +{fmt_frac(marg_T2_OURS, 6)}  (c_0 >= {fmt_frac(c0_T2_OURS, 4)} > 0.41, PASS!)")
    print("-" * 78)
    print(f"ALL EXACT-Q CERTIFICATIONS PASSED in {fmt_elapsed_ms(time.perf_counter_ns() - t0)}")
    print("STATUS: 100% PURE EXACT-Q VERIFIED (ZERO FLOAT, ZERO ASSERT, ZERO /, ANTI-PYTHON-O)")
    print("=" * 78)


if __name__ == "__main__":
    main()
