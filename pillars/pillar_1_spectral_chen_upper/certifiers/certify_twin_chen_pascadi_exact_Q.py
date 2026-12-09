#!/usr/bin/env python3
"""
100% Pure Exact-Q Interval-Enclosed Certification of Phase 3 Breakthroughs
Powered by Pascadi's vartheta_max = 5/8 Equidistribution Theorem (arXiv:2505.00653v2):

  Theorem 1 (Unconditional Twin Prime Chen Lower Bounds):
      For all sufficiently large x, with Pi_2(x) := 2 C_2 x / (log x)^2:
      (1a) 100% Pure Pascadi + Half-Level Bombieri-Vinogradov
           (ZERO Fouvry-Grupp / ZERO beyond-half-level BFI dispersion / ZERO double sieve):
           pi_{1,2}(x) >= c_Pure * Pi_2(x)   (> 1.195 * Pi_2(x) at grid_scale=3)
      (1b) Pascadi + Fouvry-Grupp (1989, Duke Math. J. 58, Thm 2 & Cor.) on [2/7, 1/3]
           (ZERO double sieve):
           pi_{1,2}(x) >= c_FG * Pi_2(x)     (> 1.281 * Pi_2(x) at grid_scale=3,
                                              surpassing Runbo Li 1.2759)

  Theorem 2 (Unconditional Rough-Semiprime Twin Primes Breaking alpha = 3/10 = 0.300):
      100% Pure Pascadi + Half-Level Bombieri-Vinogradov
      (ZERO Fouvry-Grupp / ZERO beyond-half-level BFI dispersion / ZERO double sieve):
      For all sufficiently large x,
           pi_{1,2}(x; x^alpha) := #{p <= x : p + 2 = P_2, P^-(p + 2) >= x^alpha}
                                >= c_alpha * Pi_2(x)   (c_alpha > 0)
      certified at alpha = 2/7, alpha = 29/100, alpha = 3/10 = 0.300, and alpha = 301/1000.

  Self-Contained Exact-Z Combinatorial Verification:
      Exhaustively verifies the generalized weighted-sieve inequality W(n) <= 4 * 1_{r <= 2}
      (with residual-cofactor sifting S(B_d; z) = #{n in B_d : (n/d, P(z)) = 1}) for ALL
      squarefree signatures r >= 1 with sum(t_i) in (9/10, 1] and ANY indicator Phi on I_0 x I_1,
      tests explicit witness integers in exact Z, and verifies the rough-semiprime identity.

STRICT PURE EXACT-Q STANDARD:
  - ZERO float literals, ZERO float names, ZERO assert statements, ZERO `/` operators
  - Standard library only (sys, time, fractions)
  - 100% anti-`python -O` (`python -B -W error -O` clean)
"""

import sys
import time
from fractions import Fraction

# Fixed-point integer scale S = 10^15: exact integer n represents exact rational n / S.
S = 10**15
# Coordinate scale Q = 10^6: exact integer x represents exact rational x / Q.
Q = 10**6


def require(cond, msg):
    """Anti-`python -O` guard."""
    if not cond:
        raise RuntimeError(f"CERTIFICATION FAILURE: {msg}")


def cdiv(a, b):
    """Exact ceiling division ceil(a / b) for integer b > 0."""
    require(b > 0, "cdiv denominator must be positive")
    return -((-a) // b)


def mul_pos_lo(a, b):
    require(a >= 0 and b >= 0, "mul_pos_lo negative arg")
    return (a * b) // S


def mul_pos_hi(a, b):
    require(a >= 0 and b >= 0, "mul_pos_hi negative arg")
    return cdiv(a * b, S)


def div_pos_lo(a, b):
    require(a >= 0 and b > 0, "div_pos_lo invalid arg")
    return (a * S) // b


def div_pos_hi(a, b):
    require(a >= 0 and b > 0, "div_pos_hi invalid arg")
    return cdiv(a * S, b)


def fmt_dec_down(val_s, digits=6):
    """Conservative LOWER decimal display of exact rational val_s / S."""
    sign = "-" if val_s < 0 else ""
    scale = 10**digits
    if val_s >= 0:
        scaled = (val_s * scale) // S
    else:
        scaled = cdiv((-val_s) * scale, S)
    ip = scaled // scale
    fp = scaled % scale
    return f"{sign}{ip}.{fp:0{digits}d}"


def fmt_dec_up(val_s, digits=6):
    """Conservative UPPER decimal display of non-negative val_s / S."""
    require(val_s >= 0, "fmt_dec_up expects non-negative")
    scale = 10**digits
    scaled = cdiv(val_s * scale, S)
    ip = scaled // scale
    fp = scaled % scale
    return f"{ip}.{fp:0{digits}d}"


def fmt_ns_sec(dt_ns):
    cs = dt_ns // 10_000_000
    return f"{cs // 100}.{cs % 100:02d}s"


# =============================================================================
# 1. Exact log, exp, e^gamma, and Sieve Function Tables (F, f, J, K1, omega)
# =============================================================================

_LOG_CACHE = {}


def log_rat_bounds(p, q):
    """Exact [lo, hi] (scaled by S) for log(p / q) with positive integers p, q."""
    require(p > 0 and q > 0, "log_rat_bounds requires p, q > 0")
    if p == q:
        return 0, 0
    if p < q:
        lo, hi = log_rat_bounds(q, p)
        return -hi, -lo
    key = (p, q)
    if key in _LOG_CACHE:
        return _LOG_CACHE[key]

    def log_small(num, den):
        if num == den:
            return 0, 0
        yn = num - den
        yd = num + den
        yn2 = yn * yn
        yd2 = yd * yd
        lo = 0
        hi = 0
        p_num = 2 * yn
        p_den = yd
        K = 22
        for k in range(K):
            d_tot = p_den * (2 * k + 1)
            lo += (p_num * S) // d_tot
            hi += cdiv(p_num * S, d_tot)
            p_num *= yn2
            p_den *= yd2
        rem_num = p_num * yd2
        rem_den = p_den * (2 * K + 1) * (yd2 - yn2)
        hi += cdiv(rem_num * S, rem_den)
        return lo, hi

    e = 0
    qq = q
    while qq * 2 <= p:
        qq *= 2
        e += 1
    l2_lo, l2_hi = _LOG_CACHE.get((2, 1)) or log_small(2, 1)
    _LOG_CACHE[(2, 1)] = (l2_lo, l2_hi)
    r_lo, r_hi = log_small(p, qq)
    res = (e * l2_lo + r_lo, e * l2_hi + r_hi)
    _LOG_CACHE[key] = res
    return res


def exp_int_bounds(x_lo, x_hi):
    """Exact [lo, hi] (scaled by S) for exp(x) with 0 <= x_lo <= x_hi <= 2*S."""
    require(0 <= x_lo <= x_hi <= 2 * S, "exp_int_bounds range")

    def exp_single(x):
        lo = S
        hi = S
        t_lo = S
        t_hi = S
        K = 30
        for k in range(1, K):
            t_lo = (t_lo * x) // (k * S)
            t_hi = cdiv(t_hi * x, k * S)
            lo += t_lo
            hi += t_hi
        hi += cdiv(t_hi * x * 2, K * S)
        return lo, hi

    lo1, _ = exp_single(x_lo)
    _, hi2 = exp_single(x_hi)
    return lo1, hi2


def compute_egamma():
    """Exact rational bounds on gamma and e^gamma via Euler-Maclaurin at N = 200."""
    N = 200
    H_lo = 0
    H_hi = 0
    for k in range(1, N + 1):
        H_lo += S // k
        H_hi += cdiv(S, k)
    ln_lo, ln_hi = log_rat_bounds(N, 1)
    c_num = -60 * (N**3) + 10 * (N**2) - 1
    c_den = 120 * (N**4)
    c_lo = (c_num * S) // c_den
    c_hi = cdiv(c_num * S, c_den)
    r_hi = cdiv(S, 252 * (N**6))
    g_lo = H_lo - ln_hi + c_lo
    g_hi = H_hi - ln_lo + c_hi + r_hi
    eg_lo, eg_hi = exp_int_bounds(g_lo, g_hi)
    require(0 < eg_lo < eg_hi, "e^gamma bounds invalid")
    return g_lo, g_hi, eg_lo, eg_hi


class SieveTables:
    """
    Exact-Q interval tables:
      - 2nd-order trapezoidal enclosures for F, K1 on [1, S_MAX] and f, J on [0, S_MAX]
      - Exact formulas on [1, 3] plus 1st-order rectangle enclosures for omega on (3, U_MAX]
    """

    def __init__(self, eg_lo, eg_hi, M=1000, S_MAX=14, U_MAX=10):
        self.eg_lo = eg_lo
        self.eg_hi = eg_hi
        self.M = M
        self.S_MAX = S_MAX
        self.U_MAX = U_MAX
        N_GRID = S_MAX * M
        self.N_GRID = N_GRID

        F_lo = [0] * (N_GRID + 1)
        F_hi = [0] * (N_GRID + 1)
        f_lo = [0] * (N_GRID + 1)
        f_hi = [0] * (N_GRID + 1)
        Fp_abs = [0] * N_GRID
        fp_abs = [0] * N_GRID
        Fpp_abs = [0] * N_GRID
        fpp_abs = [0] * N_GRID

        for k in range(M, 3 * M + 1):
            F_lo[k] = (2 * eg_lo * M) // k
            F_hi[k] = cdiv(2 * eg_hi * M, k)
        for k in range(2 * M + 1, 4 * M + 1):
            l_lo, l_hi = log_rat_bounds(k - M, M)
            f_lo[k] = (2 * mul_pos_lo(eg_lo, l_lo) * M) // k
            f_hi[k] = cdiv(2 * mul_pos_hi(eg_hi, l_hi) * M, k)

        def fill_deriv_F(j):
            f_min = f_lo[j - M] if j >= 3 * M else 0
            num = F_hi[j] - f_min
            require(num >= 0, "F_hi < f_lo")
            Fp_abs[j] = cdiv(num * M, j)
            fp_prev = fp_abs[j - M] if j >= 3 * M else 0
            Fpp_abs[j] = cdiv((fp_prev + 2 * Fp_abs[j]) * M, j)

        def fill_deriv_f(j):
            num = F_hi[j - M] - f_lo[j]
            require(num >= 0, "F_hi < f_lo in deriv_f")
            fp_abs[j] = cdiv(num * M, j)
            fpp_abs[j] = cdiv((Fp_abs[j - M] + 2 * fp_abs[j]) * M, j)

        for j in range(M, 3 * M):
            fill_deriv_F(j)
        for j in range(2 * M, 4 * M):
            fill_deriv_f(j)

        M2_12 = 12 * M * M
        for k in range(3 * M, N_GRID):
            err_F = cdiv(fpp_abs[k - M], M2_12)
            rhs_lo = k * F_lo[k] + (f_lo[k - M] + f_lo[k + 1 - M]) // 2 - err_F
            rhs_hi = k * F_hi[k] + cdiv(f_hi[k - M] + f_hi[k + 1 - M], 2) + err_F
            F_lo[k + 1] = rhs_lo // (k + 1)
            F_hi[k + 1] = cdiv(rhs_hi, k + 1)
            if F_lo[k + 1] < S:
                F_lo[k + 1] = S
            if F_hi[k + 1] > F_hi[k]:
                F_hi[k + 1] = F_hi[k]
            require(S <= F_lo[k + 1] <= F_hi[k + 1], f"F bracket invalid at k={k+1}")
            fill_deriv_F(k)

            if k >= 4 * M:
                err_f = cdiv(Fpp_abs[k - M], M2_12)
                rhs_lo = k * f_lo[k] + (F_lo[k - M] + F_lo[k + 1 - M]) // 2 - err_f
                rhs_hi = k * f_hi[k] + cdiv(F_hi[k - M] + F_hi[k + 1 - M], 2) + err_f
                f_lo[k + 1] = rhs_lo // (k + 1)
                f_hi[k + 1] = cdiv(rhs_hi, k + 1)
                if f_hi[k + 1] > S:
                    f_hi[k + 1] = S
                if f_lo[k + 1] < f_lo[k]:
                    f_lo[k + 1] = f_lo[k]
                require(0 <= f_lo[k + 1] <= f_hi[k + 1] <= S, f"f bracket invalid at k={k+1}")
                fill_deriv_f(k)

        self.F_lo = F_lo
        self.F_hi = F_hi
        self.f_lo = f_lo
        self.f_hi = f_hi

        # J(s) = int_0^s (1 - f(r)) dr for s in [0, S_MAX]
        J_lo = [0] * (N_GRID + 1)
        J_hi = [0] * (N_GRID + 1)
        for k in range(0, 2 * M + 1):
            J_lo[k] = (k * S) // M
            J_hi[k] = cdiv(k * S, M)
        M3_12 = 12 * M * M * M
        for k in range(2 * M, N_GRID):
            err_J = cdiv(fpp_abs[k], M3_12)
            g_a_lo = S - f_hi[k]
            g_b_lo = S - f_hi[k + 1]
            g_a_hi = S - f_lo[k]
            g_b_hi = S - f_lo[k + 1]
            d_lo = (g_a_lo + g_b_lo) // (2 * M) - err_J
            d_hi = cdiv(g_a_hi + g_b_hi, 2 * M) + err_J
            if d_lo < 0:
                d_lo = 0
            J_lo[k + 1] = J_lo[k] + d_lo
            J_hi[k + 1] = J_hi[k] + d_hi
            require(J_lo[k + 1] <= J_hi[k + 1], f"J bracket invalid at k={k+1}")

        # K1(s) = int_1^s (F(r) - 1) dr for s in [1, S_MAX]
        K1_lo = [0] * (N_GRID + 1)
        K1_hi = [0] * (N_GRID + 1)
        for k in range(M, N_GRID):
            err_K = cdiv(Fpp_abs[k], M3_12)
            g_a_lo = F_lo[k] - S
            g_b_lo = F_lo[k + 1] - S
            g_a_hi = F_hi[k] - S
            g_b_hi = F_hi[k + 1] - S
            d_lo = (g_a_lo + g_b_lo) // (2 * M) - err_K
            d_hi = cdiv(g_a_hi + g_b_hi, 2 * M) + err_K
            if d_lo < 0:
                d_lo = 0
            K1_lo[k + 1] = K1_lo[k] + d_lo
            K1_hi[k + 1] = K1_hi[k] + d_hi
            require(K1_lo[k + 1] <= K1_hi[k + 1], f"K1 bracket invalid at k={k+1}")

        self.J_lo = J_lo
        self.J_hi = J_hi
        self.K1_lo = K1_lo
        self.K1_hi = K1_hi

        # Exact Buchstab omega(u) table on [1, U_MAX] via non-decreasing U(u) = u * omega(u)
        NW = U_MAX * M
        U_lo = [0] * (NW + 1)
        U_hi = [0] * (NW + 1)
        for k in range(M, 2 * M + 1):
            U_lo[k] = S
            U_hi[k] = S
        for k in range(2 * M + 1, 3 * M + 1):
            l_lo, l_hi = log_rat_bounds(k - M, M)
            U_lo[k] = S + l_lo
            U_hi[k] = S + l_hi
        om_cell_lo = [0] * NW
        om_cell_hi = [0] * NW
        for k in range(M, 3 * M):
            om_cell_lo[k] = (U_lo[k] * M) // (k + 1)
            om_cell_hi[k] = cdiv(U_hi[k + 1] * M, k)
        for k in range(3 * M, NW):
            U_lo[k + 1] = U_lo[k] + om_cell_lo[k - M] // M
            U_hi[k + 1] = U_hi[k] + cdiv(om_cell_hi[k - M], M)
            om_cell_lo[k] = (U_lo[k] * M) // (k + 1)
            om_cell_hi[k] = cdiv(U_hi[k + 1] * M, k)
            require(0 < om_cell_lo[k] <= om_cell_hi[k] <= S, f"omega invalid at k={k}")
        self.om_cell_lo = om_cell_lo
        self.om_cell_hi = om_cell_hi
        self.NW = NW
        # Global upper bound on omega(u) for all u >= U_MAX:
        # Since omega(u) <= sup_{v in [U_MAX-1, U_MAX]} omega(v) (delay averaging property!)
        tail_max = 0
        for k in range((U_MAX - 1) * M, NW):
            if om_cell_hi[k] > tail_max:
                tail_max = om_cell_hi[k]
        self.om_tail_hi = tail_max

    def F_upper(self, s_num, s_den):
        """Rigorous upper bound on F(s_num / s_den) for s > 0."""
        require(s_den > 0 and s_num > 0, f"F_upper requires s > 0, got {s_num}/{s_den}")
        if s_num <= 3 * s_den:
            return cdiv(2 * self.eg_hi * s_den, s_num)
        idx = (s_num * self.M) // s_den
        if idx >= self.N_GRID:
            return self.F_hi[self.N_GRID]
        return self.F_hi[idx]

    def f_lower(self, s_num, s_den):
        """Rigorous lower bound on f(s_num / s_den) for s >= 0."""
        require(s_den > 0, "f_lower s_den <= 0")
        if s_num <= 2 * s_den:
            return 0
        idx = (s_num * self.M) // s_den
        if idx >= self.N_GRID:
            return self.f_lo[self.N_GRID]
        return self.f_lo[idx]

    def J_bounds(self, s_num, s_den):
        """Rigorous [lo, hi] for J(s) = int_0^s (1 - f(r)) dr."""
        require(s_den > 0 and s_num >= 0, "J_bounds invalid")
        if s_num <= 2 * s_den:
            return (s_num * S) // s_den, cdiv(s_num * S, s_den)
        if s_num >= self.S_MAX * s_den:
            rem_hi = cdiv((s_num - self.S_MAX * s_den) * (S - self.f_lo[self.N_GRID]), s_den)
            return self.J_lo[self.N_GRID], self.J_hi[self.N_GRID] + rem_hi
        k = (s_num * self.M) // s_den
        alpha_num = s_num * self.M - k * s_den
        alpha_den = self.M * s_den
        lo = self.J_lo[k] + (alpha_num * (S - self.f_hi[k + 1])) // alpha_den
        hi = self.J_hi[k] + cdiv(alpha_num * (S - self.f_lo[k]), alpha_den)
        return lo, hi

    def K1_bounds(self, s_num, s_den):
        """Rigorous [lo, hi] for K1(s) = int_1^s (F(r) - 1) dr for s = s_num/s_den >= 1."""
        require(s_den > 0 and s_num >= s_den, f"K1_bounds requires s >= 1, got {s_num}/{s_den}")
        if s_num >= self.S_MAX * s_den:
            rem_hi = cdiv((s_num - self.S_MAX * s_den) * (self.F_hi[self.N_GRID] - S), s_den)
            return self.K1_lo[self.N_GRID], self.K1_hi[self.N_GRID] + rem_hi
        k = (s_num * self.M) // s_den
        alpha_num = s_num * self.M - k * s_den
        alpha_den = self.M * s_den
        lo = self.K1_lo[k] + (alpha_num * (self.F_lo[k + 1] - S)) // alpha_den
        hi = self.K1_hi[k] + cdiv(alpha_num * (self.F_hi[k] - S), alpha_den)
        return lo, hi

    def omega_upper_interval(self, a_num, a_den, b_num, b_den):
        """Rigorous upper bound on sup_{u in [a, b]} omega(u) for 1 <= a <= b (any b >= a)."""
        require(a_den > 0 and b_den > 0, "omega_upper_interval den")
        require(a_num >= a_den and a_num * b_den <= b_num * a_den, "omega range invalid")
        if a_num >= self.U_MAX * a_den:
            return self.om_tail_hi
        k0 = (a_num * self.M) // a_den
        if k0 < self.M:
            k0 = self.M
        if k0 >= self.NW:
            k0 = self.NW - 1
        best = 0
        if b_num > self.U_MAX * b_den:
            best = self.om_tail_hi
            k1 = self.NW - 1
        else:
            k1 = cdiv(b_num * self.M, b_den) - 1
            if k1 >= self.NW:
                k1 = self.NW - 1
            if k1 < k0:
                k1 = k0
        for k in range(k0, k1 + 1):
            v = self.om_cell_hi[k]
            if v > best:
                best = v
        require(best > 0, "omega_upper_interval returned 0")
        return best


# =============================================================================
# 2. Pascadi (arXiv:2505.00653v2) Exact-Q Finite-Epsilon Box Level Witnesses (Scale Q = 10^6)
# =============================================================================

# Explicit fixed analytic margin parameters (in Q = 10^6 units):
#   delta = DELTA_Q / Q = 10^-6 (< 10^-5 as required by Pascadi Prop. 5.2 / 5.5)
#   eps   = EPS_Q / Q   = 10 * delta = 10^-5 (matching Pascadi Theorem 5.4 literally!)
# EVERY level function below subtracts EPS_Q (and 2*DELTA_Q inside w_delta / psi guards)
# directly, so every certified 15-digit constant is a rigorous finite-epsilon asymptotic bound.
DELTA_Q = 1   # delta = 10^-6
EPS_Q = 10    # eps = 10 * delta = 10^-5
BV_Q = (Q // 2) - EPS_Q  # Bombieri-Vinogradov level 1/2 - eps = 499990 / 10^6


def th1_raw_q(s):
    """Exact floor of Q * min((1 + s/Q)/2, (2 - 3*s/Q)/2) = min((Q+s)//2, (2*Q-3*s)//2)."""
    a = (Q + s) // 2
    b = (2 * Q - 3 * s) // 2
    return a if a < b else b


def th1_raw_box_lo(s_lo, s_hi):
    """Exact concave minimum of raw vartheta(s) on [s_lo/Q, s_hi/Q]."""
    v1 = th1_raw_q(s_lo)
    v2 = th1_raw_q(s_hi)
    return v1 if v1 < v2 else v2


def th1_box_lo(s_lo, s_hi):
    """Finite-epsilon admissible level vartheta(s) - eps on [s_lo/Q, s_hi/Q] (r = 1)."""
    return th1_raw_box_lo(s_lo, s_hi) - EPS_Q


def th_mon_raw_box_lo(a1, b1, a2, b2, u_hi, pointwise_ordered=False):
    """
    Rigorous lower bound (scaled by Q) on raw ordered vartheta_{mon,delta}(t1, t2; u) for ALL
    (t1, t2) in [a1/Q, b1/Q] x [a2/Q, b2/Q] and ALL c | P(x^{u_hi/Q}) with P^+(c) <= p2:
      - When a2 > 0 and pointwise_ordered is False: requires u_hi <= a2 (so P^+(c) <= x^{u_hi/Q} <= p2).
      - When a2 > 0 and pointwise_ordered is True: caller guarantees P^+(c) <= p2 pointwise
        (e.g. c | P(q) with p2 = q in [x^{a2/Q}, x^{b2/Q}]), and requires u_hi <= b2 so t3 <= u_hi/Q holds uniformly.
      - When a2 == 0: models r = 1 with second prime <= b2 and third prime <= u_hi <= b2 <= a1.
    Every clause includes explicit finite-delta (-2*DELTA_Q) margins per Pascadi (5.8).
    """
    if a2 > 0:
        if pointwise_ordered:
            require(u_hi <= b2, f"pointwise cap exceeded: u_hi={u_hi} > b2={b2}")
        else:
            require(u_hi <= a2, f"ordering P^+(c) <= p2 violated: u_hi={u_hi} > a2={a2}")
    else:
        require(u_hi <= b2 and b2 <= a1, f"r=1 ordering violated: u_hi={u_hi}, b2={b2}, a1={a1}")
    best = th1_raw_box_lo(a1, b1)
    if b1 > Q // 4:
        return best
    c2 = th1_raw_box_lo(a2, b2)
    if c2 > best:
        best = c2
    c3 = th1_raw_box_lo(a1 + a2, b1 + b2)
    if c3 > best:
        best = c3
    # Clause 5: w_delta(t1, t2, u_hi) = psi(min((5 - 3*u_hi)/8, 1 - 2*b2 - 2*delta), (1 + b1)/2)
    w1_a = (5 * Q - 3 * u_hi) // 8
    w1_b = Q - 2 * b2 - 2 * DELTA_Q
    w1_v = w1_a if w1_a < w1_b else w1_b
    w1_y = cdiv(Q + b1, 2)
    if w1_v >= w1_y + 2 * DELTA_Q and w1_v > best:
        best = w1_v
    # Clause 6: w_delta(t2, t1, u_hi) = psi(min((5 - 3*u_hi)/8, 1 - 2*b1 - 2*delta), (1 + b2)/2)
    w2_a = w1_a
    w2_b = Q - 2 * b1 - 2 * DELTA_Q
    w2_v = w2_a if w2_a < w2_b else w2_b
    w2_y = cdiv(Q + b2, 2)
    if w2_v >= w2_y + 2 * DELTA_Q and w2_v > best:
        best = w2_v
    return best


def th_mon_box_lo(a1, b1, a2, b2, u_hi, pointwise_ordered=False):
    """Finite-epsilon admissible level vartheta_{mon,delta}(t1, t2; u) - eps."""
    return th_mon_raw_box_lo(a1, b1, a2, b2, u_hi, pointwise_ordered=pointwise_ordered) - EPS_Q


def th3_box_lo(a1, b1, a2, b2, a3, b3):
    """
    Rigorous finite-epsilon admissible level (scaled by Q) on Pascadi (5.8) vartheta(t1, t2, t3) - eps
    for ALL ordered (t1, t2, t3) in [a1/Q, b1/Q] x [a2/Q, b2/Q] x [a3/Q, b3/Q] (a3 <= b3 <= b2, a2 <= b1).
    """
    # Use raw monotone specialization at u_hi = min(b3, a2) if a2 >= b3; on diagonal a2 == a3, b2 == b3,
    # t3 <= t2 holds pointwise, so w_delta(t1, t2, t3) with t3 <= b3 is still valid by Lemma 5.8 directly!
    best = th1_raw_box_lo(a1, b1)
    if b1 <= Q // 4:
        c2 = th1_raw_box_lo(a2, b2)
        if c2 > best:
            best = c2
        c3 = th1_raw_box_lo(a1 + a2, b1 + b2)
        if c3 > best:
            best = c3
        c4 = th1_raw_box_lo(a1 + a2 + a3, b1 + b2 + b3)
        if c4 > best:
            best = c4
        # Clause 5: w_delta(t1, t2, t3)
        w1_a = (5 * Q - 3 * b3) // 8
        w1_b = Q - 2 * b2 - 2 * DELTA_Q
        w1_v = w1_a if w1_a < w1_b else w1_b
        w1_y = cdiv(Q + b1, 2)
        if w1_v >= w1_y + 2 * DELTA_Q and w1_v > best:
            best = w1_v
        # Clause 6: w_delta(t2, t1, t3)
        w2_a = w1_a
        w2_b = Q - 2 * b1 - 2 * DELTA_Q
        w2_v = w2_a if w2_a < w2_b else w2_b
        w2_y = cdiv(Q + b2, 2)
        if w2_v >= w2_y + 2 * DELTA_Q and w2_v > best:
            best = w2_v
        # Clause 7: psi(vartheta(t1 + t3), t1 + 2*t2 + t3)
        v7 = th1_raw_box_lo(a1 + a3, b1 + b3)
        y7 = b1 + 2 * b2 + b3
        if v7 >= y7 + 2 * DELTA_Q and v7 > best:
            best = v7
        # Clause 8: psi(vartheta(t2 + t3), 2*t1 + t2 + t3)
        v8 = th1_raw_box_lo(a2 + a3, b2 + b3)
        y8 = 2 * b1 + b2 + b3
        if v8 >= y8 + 2 * DELTA_Q and v8 > best:
            best = v8
    return best - EPS_Q


def make_grid(a, b, n):
    """Exact integer grid dividing [a, b] into n subintervals (increasing ints)."""
    require(a < b and n >= 1, "make_grid invalid")
    pts = [a + ((b - a) * i) // n for i in range(n)]
    pts.append(b)
    out = [pts[0]]
    for p in pts[1:]:
        if p > out[-1]:
            out.append(p)
    return out


def make_sieve_grid(z0_q, z_q, n):
    """
    Exact integer grid on [z0_q, z_q] concentrating resolution where the 3-prime
    integrand (F(s)-1 or 1-f(s)) is active (above 0.045), with a coarse exact
    partition on [z0_q, mid_q].
    """
    require(z0_q < z_q and n >= 2, "make_sieve_grid invalid")
    mid_q = 45000
    if z0_q < mid_q < z_q:
        p1 = make_grid(z0_q, mid_q, max(6, n // 8))
        p2 = make_grid(mid_q, z_q, n)
        return p1[:-1] + p2
    return make_grid(z0_q, z_q, n)


# =============================================================================
# 3. Exact-Q Integral Engines (Closed-Form Inner t3 via J / K1 + Interval Boxes)
# =============================================================================

def z0_bv_error_s(tbl, z_q, z0_q, is_2step=False):
    """
    Rigorous upper bound (scaled by S) on the 0D+1D+2D finite-z0 deviation from 1
    in 3-step (or 2-step) Buchstab using finite-margin Bombieri-Vinogradov level BV_Q = 499990/Q.
    For z <= 0.20 and z0 = 1/500 = 2000/Q:
      s_min = (499990/Q - 2*z) / z0 >= 49.995 > S_MAX = 14 (equality at z = 1/5).
    Since F(s) <= F_hi(14) and f(s) >= f_lo(14) for all s >= 14:
      delta := max(F_hi(14) - S, S - f_lo(14)).
    Total 0D+1D+2D error <= delta * (1/z0) * (1 + L + L^2/2) where L = log(z/z0).
    For 2-step (S(B_p; z1) with b1 + z1 <= 0.45): s_min >= 24.995 > 14,
    total 0D+1D error <= delta * (1/z0) * (1 + L).
    """
    delta_F = tbl.F_hi[tbl.N_GRID] - S
    delta_f = S - tbl.f_lo[tbl.N_GRID]
    delta = delta_F if delta_F > delta_f else delta_f
    require(delta >= 0, "delta negative")
    _, log_hi = log_rat_bounds(z_q, z0_q)
    if is_2step:
        # (1 + L) / z0
        fac_hi = S + log_hi
    else:
        # (1 + L + L^2 / 2) / z0
        l2_hi = mul_pos_hi(log_hi, log_hi)
        fac_hi = S + log_hi + cdiv(l2_hi, 2)
    # Multiply delta * fac_hi * (Q / z0_q)
    prod = mul_pos_hi(delta, fac_hi)
    return cdiv(prod * Q, z0_q)


def integrate_t3_one_minus_f_hi(tbl, a1, b1, a2, b2, z0_q, n3, t3_cap_q=None):
    """
    Rigorous UPPER bound (scaled by S) on:
      int_{z0}^{t3_cap} (1 - f((th3(t1, t2, t3) - t1 - t2 - t3)/t3)) / t3^2 dt3
    valid for ALL (t1, t2) in [a1/Q, b1/Q] x [a2/Q, b2/Q].
    """
    cap = b2 if t3_cap_q is None else t3_cap_q
    if cap <= z0_q:
        return 0
    rem_bv = BV_Q - b1 - b2
    t3_cut = rem_bv // 15 if rem_bv > 15 * z0_q else z0_q
    if t3_cut > cap:
        t3_cut = cap
    tot = 0
    if t3_cut > z0_q:
        df = S - tbl.f_lo[tbl.N_GRID]
        tot += cdiv(df * Q, z0_q)
    if t3_cut < cap:
        pts3 = make_grid(t3_cut, cap, n3)
        for i in range(len(pts3) - 1):
            a3 = pts3[i]
            b3 = pts3[i + 1]
            th_cand = th3_box_lo(a1, b1, a2, b2, a3, b3)
            if (2 * b1 + 2 * DELTA_Q <= th_cand and
                b1 + 2 * b2 + 2 * DELTA_Q <= th_cand and
                b1 + b2 + 2 * b3 + 2 * DELTA_Q <= th_cand):
                th_lo = th_cand if th_cand > BV_Q else BV_Q
            else:
                th_lo = BV_Q
            A_lo = th_lo - b1 - b2
            if A_lo <= 0:
                tot += cdiv((b3 - a3) * Q * S, a3 * b3)
            else:
                b3_pos = b3 if b3 < A_lo else A_lo
                if b3_pos < b3:
                    lo_p = a3 if a3 > b3_pos else b3_pos
                    tot += cdiv((b3 - lo_p) * Q * S, lo_p * b3)
                if a3 < b3_pos:
                    _, J_hi_top = tbl.J_bounds(A_lo - a3, a3)
                    J_lo_bot, _ = tbl.J_bounds(A_lo - b3_pos, b3_pos)
                    diff_J = J_hi_top - J_lo_bot
                    require(diff_J >= 0, "diff_J negative")
                    tot += cdiv(diff_J * Q, A_lo)
    return tot


def tri_t2_t3_weight_hi(a2, b2):
    """
    Exact upper bound (scaled by S) on the diagonal triangle integral:
      int_{a2}^{b2} (dt2 / t2) * int_{a2}^{t2} (dt3 / t3^2)
      = (1/a2) * log(b2/a2) - (1/a2 - 1/b2) = (Q / a2) * log(b2/a2) - Q*(b2 - a2)/(a2 * b2).
    """
    _, l_hi = log_rat_bounds(b2, a2)
    t1 = cdiv(l_hi * Q, a2)
    t2 = ((b2 - a2) * Q * S) // (a2 * b2)
    res = t1 - t2
    return res if res > 0 else 0


def ub3_cell_max_minus_1(tbl, a1, b1, a2, b2, a3, b3, G_sw_hi):
    """Rigorous UPPER bound (scaled by S) on sup_{box} (ub3(t1,t2,t3) - 1) >= 0."""
    u_lo_num = Q - b1 - b2 - b3
    u_hi_num = Q - a1 - a2 - a3
    if u_hi_num < a3:
        sw_val = 0
    else:
        om_hi = S if u_lo_num < b3 else tbl.omega_upper_interval(u_lo_num, b3, u_hi_num, a3)
        g_om = mul_pos_hi(G_sw_hi, om_hi)
        sw_val = 0 if g_om <= S else (g_om - S)
    th_cand = th3_box_lo(a1, b1, a2, b2, a3, b3)
    if (2 * b1 + 2 * DELTA_Q <= th_cand and
        b1 + 2 * b2 + 2 * DELTA_Q <= th_cand and
        b1 + b2 + 2 * b3 + 2 * DELTA_Q <= th_cand):
        th_eff = th_cand if th_cand > BV_Q else BV_Q
    else:
        th_eff = BV_Q
    lin_val = None
    if th_eff >= b1 + b2 + 2 * b3:
        f_hi = tbl.F_upper(th_eff - b1 - b2 - b3, b3)
        lin_val = 0 if f_hi <= S else (f_hi - S)
    return lin_val if (lin_val is not None and lin_val < sw_val) else sw_val


def integrate_t2_t3_ub3_cell_hi(tbl, a1, b1, a2, b2, z0_q, n3, G_sw_hi, is_diag_t1_t2=False):
    """
    Rigorous UPPER bound (scaled by S) on:
      int_{a2}^{b2} (dt2 / t2) * int_{z0}^{t2} (ub3(t1, t2, t3) - 1) / t3^2 dt3
    uniformly for t1 in [a1/Q, b1/Q].
    Splits int_{z0}^{t2} = int_{z0}^{a2} (exact rectangle, weight log(b2/a2))
                         + int_{a2}^{t2} (exact triangle, weight tri_t2_t3_weight_hi(a2, b2))!
    For is_diag_t1_t2 (a1==a2, b1==b2), returns upper bound on
      int_{a1}^{b1} (dt1/t1) int_{a1}^{t1} (dt2/t2) int_{z0}^{t2} ...
    using weight (log^2)/2 on [z0, a2] and log(b1/a1) * tri_t2_t3_weight_hi(a2, b2) / 2?
    Wait: for the 3-simplex {a <= t3 <= t2 <= t1 <= b},
      int_a^b (dt1/t1) int_a^{t1} (dt2/t2) int_a^{t2} (dt3/t3^2)
      <= (1/2) * log(b/a) * tri_t2_t3_weight_hi(a, b) ? Let's use the EXACT closed form:
      int_a^b (dt1/t1) [(1/a)*log(t1/a) - (1/a - 1/t1)]
      = (1/a) * (log(b/a))^2 / 2 - (1/a)*log(b/a) + (1/a - 1/b)  (EXACT!!)!
    """
    _, l2_hi = log_rat_bounds(b2, a2)
    rect_inner = integrate_t3_ub3_minus_1_cap_hi(tbl, a1, b1, a2, b2, z0_q, a2, n3, G_sw_hi)
    diag_max = ub3_cell_max_minus_1(tbl, a1, b1, a2, b2, a2, b2, G_sw_hi)
    if not is_diag_t1_t2:
        part_rect = mul_pos_hi(rect_inner, l2_hi)
        part_tri = mul_pos_hi(diag_max, tri_t2_t3_weight_hi(a2, b2))
        return part_rect + part_tri
    else:
        # 3-simplex exact weights for a1=a2=a, b1=b2=b:
        # Rectangle part [z0, a]: weight = (log(b/a))^2 / 2
        w_rect = cdiv(mul_pos_hi(l2_hi, l2_hi), 2)
        part_rect = mul_pos_hi(rect_inner, w_rect)
        # Simplex part a <= t3 <= t2 <= t1 <= b:
        # exact weight = (1/a)*(L^2/2 - L) + (1/a - 1/b) >= 0; bound safely using l_lo, l_hi:
        l_lo, _ = log_rat_bounds(b2, a2)
        # Notice (1/a)*(L^2/2 - L) + (1/a - 1/b) <= L * tri_t2_t3_weight_hi(a2, b2) (or exact!):
        # Exact upper bound: cdiv(Q * (cdiv(mul_pos_hi(l2_hi, l2_hi), 2) - l_lo), a2) + cdiv((b2 - a2)*Q*S, a2*b2)
        # Check: at L = 0.01, L^2/2 - L = -0.00995, (1/a)*(-0.00995) + (1/a)*(1 - e^{-L}) = (1/a)*(L^3/6)!
        # Let's bound (L^2/2 - L + 1 - a/b) * Q / a <= L^3 / 6 * Q / a (since for L >= 0:
        #   1 - e^{-L} - L + L^2/2 = L^3/6 - L^4/24 + ... <= L^3/6!! EXACT alternating Taylor!)
        l3_hi = mul_pos_hi(mul_pos_hi(l2_hi, l2_hi), l2_hi)
        w_simp = cdiv(l3_hi * Q, 6 * a2)
        part_simp = mul_pos_hi(diag_max, w_simp)
        return part_rect + part_simp


def integrate_t2_t3_one_minus_f_cell_hi(tbl, a1, b1, a2, b2, z0_q, n3, is_diag_t1_t2=False):
    """Exact rectangle + triangle/simplex split for (1 - f(s)) in G_sw!"""
    _, l2_hi = log_rat_bounds(b2, a2)
    rect_inner = integrate_t3_one_minus_f_hi(tbl, a1, b1, a2, b2, z0_q, n3, t3_cap_q=a2)
    th_cand = th3_box_lo(a1, b1, a2, b2, a2, b2)
    if (2 * b1 + 2 * DELTA_Q <= th_cand and
        b1 + 2 * b2 + 2 * DELTA_Q <= th_cand and
        b1 + b2 + 2 * b2 + 2 * DELTA_Q <= th_cand):
        th_lo = th_cand if th_cand > BV_Q else BV_Q
    else:
        th_lo = BV_Q
    rem = th_lo - b1 - b2 - b2
    if rem <= 2 * b2:
        diag_max = S
    else:
        diag_max = S - tbl.f_lower(rem, b2)
    if not is_diag_t1_t2:
        return mul_pos_hi(rect_inner, l2_hi) + mul_pos_hi(diag_max, tri_t2_t3_weight_hi(a2, b2))
    else:
        w_rect = cdiv(mul_pos_hi(l2_hi, l2_hi), 2)
        l3_hi = mul_pos_hi(mul_pos_hi(l2_hi, l2_hi), l2_hi)
        w_simp = cdiv(l3_hi * Q, 6 * a2)
        return mul_pos_hi(rect_inner, w_rect) + mul_pos_hi(diag_max, w_simp)


def compute_G_sw_upper(tbl, z_sw_q, z0_q, n12, n3):
    """
    Rigorous UPPER bound (scaled by S) on G_sw(z_sw) via 3-step Buchstab from z0 to z_sw
    using exact rectangle + triangle/simplex decomposition!
    """
    err0 = z0_bv_error_s(tbl, z_sw_q, z0_q, is_2step=False)
    pts = make_sieve_grid(z0_q, z_sw_q, n12)
    log_hi = [log_rat_bounds(pts[i + 1], pts[i])[1] for i in range(len(pts) - 1)]
    tot = 0
    m = len(pts) - 1
    for i in range(m):
        a1, b1 = pts[i], pts[i + 1]
        l1_hi = log_hi[i]
        row = 0
        for j in range(i):
            a2, b2 = pts[j], pts[j + 1]
            c_hi = integrate_t2_t3_one_minus_f_cell_hi(tbl, a1, b1, a2, b2, z0_q, n3, is_diag_t1_t2=False)
            if c_hi > 0:
                row += mul_pos_hi(c_hi, l1_hi)
        row += integrate_t2_t3_one_minus_f_cell_hi(tbl, a1, b1, a1, b1, z0_q, n3, is_diag_t1_t2=True)
        tot += row
    base_hi = cdiv(Q * S, z_sw_q)
    return base_hi + err0 + tot


def compute_S_lower(tbl, z_q, z0_q, n12, n3, G_sw_hi):
    """
    Rigorous LOWER bound (scaled by S) on S(B; P, x^z) / Pi_2(x) via 3-step Buchstab
    using exact rectangle + triangle/simplex decomposition!
    """
    err0 = z0_bv_error_s(tbl, z_q, z0_q, is_2step=False)
    pts = make_sieve_grid(z0_q, z_q, n12)
    log_hi = [log_rat_bounds(pts[i + 1], pts[i])[1] for i in range(len(pts) - 1)]
    tot = 0
    m = len(pts) - 1
    for i in range(m):
        a1, b1 = pts[i], pts[i + 1]
        l1_hi = log_hi[i]
        row = 0
        for j in range(i):
            a2, b2 = pts[j], pts[j + 1]
            c_hi = integrate_t2_t3_ub3_cell_hi(tbl, a1, b1, a2, b2, z0_q, n3, G_sw_hi, is_diag_t1_t2=False)
            if c_hi > 0:
                row += mul_pos_hi(c_hi, l1_hi)
        row += integrate_t2_t3_ub3_cell_hi(tbl, a1, b1, a1, b1, z0_q, n3, G_sw_hi, is_diag_t1_t2=True)
        tot += row
    base_lo = (Q * S) // z_q
    num_lo = base_lo - err0 - tot
    if num_lo <= 0:
        return -cdiv((-num_lo) * S, tbl.eg_lo)
    return div_pos_lo(num_lo, tbl.eg_hi)


# =============================================================================
# 4. Theorem 1 (Twin Prime Chen) Term-by-Term Exact-Q Interval Certifiers
# =============================================================================

def integrate_t3_ub3_minus_1_cap_hi(tbl, a1, b1, a2, b2, z0_q, t3_cap_q, n3, G_sw_hi):
    """
    Rigorous UPPER bound (scaled by S) on:
      int_{z0}^{t3_cap} (ub3(t1, t2, t3) - 1) / t3^2 dt3
    for (t1, t2) in [a1/Q, b1/Q] x [a2/Q, b2/Q] and t3_cap <= a2 (or t3_cap <= b2).
    """
    if t3_cap_q <= z0_q:
        return 0
    rem_bv = BV_Q - b1 - b2
    t3_cut = rem_bv // 15 if rem_bv > 15 * z0_q else z0_q
    if t3_cut > t3_cap_q:
        t3_cut = t3_cap_q
    # Note: on [z0, t3_cut], BV level BV_Q = 1/2 - eps gives s >= (rem_bv - t3_cut)/t3_cut >= 14
    # with ZERO well-factorable requirement!
    tot = 0
    if t3_cut > z0_q:
        dF = tbl.F_hi[tbl.N_GRID] - S
        tot += cdiv(dF * Q, z0_q)
    if t3_cut < t3_cap_q:
        pts3 = make_grid(t3_cut, t3_cap_q, n3)
        for i in range(len(pts3) - 1):
            a3, b3 = pts3[i], pts3[i + 1]
            u_lo_num = Q - b1 - b2 - b3
            u_hi_num = Q - a1 - a2 - a3
            if u_hi_num < a3:
                sw_cell = 0
            else:
                if u_lo_num < b3:
                    om_hi = S
                else:
                    om_hi = tbl.omega_upper_interval(u_lo_num, b3, u_hi_num, a3)
                g_om_hi = mul_pos_hi(G_sw_hi, om_hi)
                sw_cell = 0 if g_om_hi <= S else cdiv((g_om_hi - S) * (b3 - a3) * Q, a3 * b3)

            th_cand = th3_box_lo(a1, b1, a2, b2, a3, b3)
            if (2 * b1 + 2 * DELTA_Q <= th_cand and
                b1 + 2 * b2 + 2 * DELTA_Q <= th_cand and
                b1 + b2 + 2 * b3 + 2 * DELTA_Q <= th_cand):
                th_lo = th_cand if th_cand > BV_Q else BV_Q
            else:
                th_lo = BV_Q
            lin_cell = None
            if th_lo >= b1 + b2 + 2 * b3:
                A_lo = th_lo - b1 - b2
                _, K_hi_top = tbl.K1_bounds(A_lo - a3, a3)
                K_lo_bot, _ = tbl.K1_bounds(A_lo - b3, b3)
                diff_K = K_hi_top - K_lo_bot
                require(diff_K >= 0, "diff_K negative")
                lin_cell = cdiv(diff_K * Q, A_lo)

            tot += lin_cell if (lin_cell is not None and lin_cell < sw_cell) else sw_cell
    return tot


def pair_lb_s(tbl, a1, b1, a2, b2, k1_q, z0_q, n3, G_sw_hi):
    """Max of 0-step and 1-step lower bound for S(B_{p1 p2}; k1) * e^gamma."""
    th0 = th_mon_box_lo(a1, b1, a2, b2, k1_q)
    v0 = 0
    if 2 * b1 + 2 * DELTA_Q <= th0 and b1 + 2 * b2 + 2 * DELTA_Q <= th0:
        rem0 = th0 - b1 - b2
        if rem0 > 2 * k1_q:
            v0 = (tbl.f_lower(rem0, k1_q) * Q) // k1_q
    df0 = S - tbl.f_lo[tbl.N_GRID]
    err0 = cdiv(df0 * Q, z0_q)
    int_hi = integrate_t3_ub3_minus_1_cap_hi(tbl, a1, b1, a2, b2, z0_q, k1_q, n3, G_sw_hi)
    v1 = (Q * S) // k1_q - err0 - int_hi
    return v1 if v1 > v0 else v0


def compute_S3_lower(tbl, k1_q, k2_q, z0_q, n12, n3, G_sw_hi):
    """Rigorous LOWER bound on S3' / Pi_2(x) over k1 <= t2 < t1 < k2."""
    pts = make_grid(k1_q, k2_q, n12)
    log_lo = [log_rat_bounds(pts[i + 1], pts[i])[0] for i in range(len(pts) - 1)]
    m = len(pts) - 1
    tot = 0
    for i in range(m):
        a1, b1 = pts[i], pts[i + 1]
        l1_lo = log_lo[i]
        for j in range(i + 1):
            a2, b2 = pts[j], pts[j + 1]
            val_lo = pair_lb_s(tbl, a1, b1, a2, b2, k1_q, z0_q, n3, G_sw_hi)
            if val_lo <= 0:
                continue
            if j == i:
                w_lo = mul_pos_lo(l1_lo, l1_lo) // 2
            else:
                w_lo = mul_pos_lo(l1_lo, log_lo[j])
            tot += mul_pos_lo(val_lo, w_lo)
    return div_pos_lo(tot, tbl.eg_hi)


def compute_S4_lower(tbl, k1_q, k2_q, tmid_q, z0_q, n12, n3, G_sw_hi):
    """Rigorous LOWER bound on S4' / Pi_2(x) over k1 <= t2 < k2 <= t1 < tmid."""
    pts1 = make_grid(k2_q, tmid_q, n12)
    pts2 = make_grid(k1_q, k2_q, n12)
    log1_lo = [log_rat_bounds(pts1[i + 1], pts1[i])[0] for i in range(len(pts1) - 1)]
    log2_lo = [log_rat_bounds(pts2[j + 1], pts2[j])[0] for j in range(len(pts2) - 1)]
    tot = 0
    for i in range(len(pts1) - 1):
        a1, b1 = pts1[i], pts1[i + 1]
        l1_lo = log1_lo[i]
        for j in range(len(pts2) - 1):
            a2, b2 = pts2[j], pts2[j + 1]
            val_lo = pair_lb_s(tbl, a1, b1, a2, b2, k1_q, z0_q, n3, G_sw_hi)
            if val_lo <= 0:
                continue
            w_lo = mul_pos_lo(l1_lo, log2_lo[j])
            tot += mul_pos_lo(val_lo, w_lo)
    return div_pos_lo(tot, tbl.eg_hi)


def phi_cell_status(a2, b2, a1, b1, k1_q):
    """
    Exact linear Phi(t2, t1) := 1(2*t2 + 5*t1 < 2 - 4*k1) on [a2/Q, b2/Q] x [a1/Q, b1/Q]
    (for t1 >= 1/4, where th1(t1) - t1 - t2 > 2*k1 <=> 2*t2 + 5*t1 < 2 - 4*k1).
    Returns:
      2 if ENTIRE cell satisfies 2*t2 + 5*t1 < 2 - 4*k1 (safe for S5' LOWER bound!)
      1 if cell INTERSECTS 2*t2 + 5*t1 < 2 - 4*k1 (must include in S16' UPPER bound!)
      0 if ENTIRE cell has 2*t2 + 5*t1 >= 2 - 4*k1 (safe to skip in BOTH!)
    """
    rhs = 2 * Q - 4 * k1_q
    if 2 * b2 + 5 * b1 < rhs:
        return 2
    if 2 * a2 + 5 * a1 < rhs:
        return 1
    return 0


def compute_S5_lower(tbl, k1_q, k2_q, tmid_q, tc_q, n5):
    """
    Rigorous LOWER bound on S5' / Pi_2(x) over k1 <= t2 < k2, tmid <= t1 < tc, Phi(t2, t1) = 1.
    Only includes cells with phi_cell_status == 2 (entirely inside Phi = 1).
    Uses th1(t1) = (2 - 3*t1)/2 on [1/4, tc].
    """
    pts1 = make_grid(tmid_q, tc_q, n5)
    pts2 = make_grid(k1_q, k2_q, n5)
    log1_lo = [log_rat_bounds(pts1[i + 1], pts1[i])[0] for i in range(len(pts1) - 1)]
    log2_lo = [log_rat_bounds(pts2[j + 1], pts2[j])[0] for j in range(len(pts2) - 1)]
    tot = 0
    for i in range(len(pts1) - 1):
        a1, b1 = pts1[i], pts1[i + 1]
        th_lo = th1_box_lo(a1, b1)
        l1_lo = log1_lo[i]
        for j in range(len(pts2) - 1):
            a2, b2 = pts2[j], pts2[j + 1]
            if phi_cell_status(a2, b2, a1, b1, k1_q) != 2:
                continue
            # Well-factorable check: 2*b1 + 2*DELTA_Q <= th_lo, b1 + 2*b2 + 2*DELTA_Q <= th_lo
            require(2 * b1 + 2 * DELTA_Q <= th_lo and b1 + 2 * b2 + 2 * DELTA_Q <= th_lo,
                    f"S5 well-factorable failed at b1={b1}, b2={b2}")
            rem = th_lo - b1 - b2
            if rem <= 2 * k1_q:
                continue
            fl = tbl.f_lower(rem, k1_q)
            val_lo = (fl * Q) // k1_q
            w_lo = mul_pos_lo(l1_lo, log2_lo[j])
            tot += mul_pos_lo(val_lo, w_lo)
    return div_pos_lo(tot, tbl.eg_hi)


def compute_S6_upper(tbl, k1_q, tmid_q, z0_q, n1, n2, n3, G_sw_hi):
    """
    Rigorous UPPER bound on S6' / Pi_2(x) over k1 <= t1 < tmid = 1/4.
    For each t1 cell [a1, b1], takes min(0-step via th_mon(t1, k1; k1), 2-step Buchstab to z0).
    In 2-step Buchstab for S(B_{p1}; k1):
      S(B_{p1}; k1) = S(B_{p1}; z0) - sum_{z0<=p2<k1} S(B_{p1 p2}; z0) + sum_{z0<=p3<p2<k1} S(B_{p1 p2 p3}; p3).
    Exact cancellation: 1/z0 - (1/z0)*log(k1/z0) + int_{z0}^{k1} (dt2/t2) int_{z0}^{t2} dt3/t3^2 = 1/k1!
    On 0D and 1D, b1 + k1 <= 0.25 + 0.09 = 0.34 < 0.50, so BV gives s >= 80 >= 14!
    """
    pts1 = make_grid(k1_q, tmid_q, n1)
    pts2 = make_sieve_grid(z0_q, k1_q, n2)
    log2_hi = [log_rat_bounds(pts2[j + 1], pts2[j])[1] for j in range(len(pts2) - 1)]
    err2 = z0_bv_error_s(tbl, k1_q, z0_q, is_2step=True)
    tot = 0
    for i in range(len(pts1) - 1):
        a1, b1 = pts1[i], pts1[i + 1]
        _, l1_hi = log_rat_bounds(b1, a1)
        # 0-step upper bound: F((th_mon(a1, b1, k1, k1, k1) - b1) / k1) / k1
        # Wait: for S(B_{p1}; k1), p2 <= k1 and p3 <= k1, so use th_mon_box_lo(a1, b1, 0, k1_q, k1_q)
        # (valid for all t2 in [0, k1] and t3 in [0, k1] and r=1,2!).
        th0 = th_mon_box_lo(a1, b1, 0, k1_q, k1_q)
        v0 = None
        if 2 * b1 + 2 * DELTA_Q <= th0 and th0 > b1:
            v0 = cdiv(tbl.F_upper(th0 - b1, k1_q) * Q, k1_q)
        # 2-step Buchstab upper bound: 1/k1 + err2 + int_{z0}^{k1} (dt2/t2) * int_{z0}^{t2} (ub3 - 1)/t3^2 dt3
        acc2 = 0
        for j in range(len(pts2) - 1):
            a2, b2 = pts2[j], pts2[j + 1]
            acc2 += integrate_t2_t3_ub3_cell_hi(tbl, a1, b1, a2, b2, z0_q, n3, G_sw_hi, is_diag_t1_t2=False)
        v2 = cdiv(Q * S, k1_q) + err2 + acc2
        best = v0 if (v0 is not None and v0 < v2) else v2
        tot += mul_pos_hi(best, l1_hi)
    return div_pos_hi(tot, tbl.eg_lo)


def compute_S7_S910_upper(tbl, k1_q, tmid_q, tc_q, t27_lo_q, t27_hi_q, t29_q, t13_q, n_seg):
    """
    Rigorous UPPER bounds on:
      - S7' / Pi_2(x) over [tmid, tc] (using Pascadi th1)
      - S9'+S10' (Mode A: Pascadi th1 on [tc, t27_lo] + BV 1/2 on [t27_lo, 1/3])
      - S9'+S10' (Mode B: Pascadi th1 on [tc, t27_lo] + BV 1/2 on tiny gap [t27_lo, t27_hi]
                  + Fouvry-Grupp (C.2) 2-5t on [t27_hi, 29/100] + (C.3) 11/20 on [29/100, 1/3])
    Note: t27_lo_q = 285709 < 2/7 < 285715 = t27_hi_q, so:
      - on [tc, t27_lo]: 2*b + 2*DELTA_Q <= th1_box_lo(a, b) strictly (Pascadi Theorem 5.4 at eps=10^-5);
      - on [t27_hi, 29/100]: a > 2/7 strictly => Q1 = x^{2-6t} < x^t = Q2 (Fouvry-Grupp 1989 (C.2));
      - on [29/100, 1/3): Fouvry-Grupp 1989 (C.3) gives level 11/20 - eps, and extending the positive
        integrand from 1/3 to t13_q = 333334/Q > 1/3 only increases the upper bound.
    """
    def int_single_p_ub(a_q, b_q, mode_fn, n):
        pts = make_grid(a_q, b_q, n)
        tot = 0
        for i in range(len(pts) - 1):
            a1, b1 = pts[i], pts[i + 1]
            _, l1_hi = log_rat_bounds(b1, a1)
            th_lo = mode_fn(a1, b1)
            require(th_lo > b1, f"th_lo <= b1 on [{a1},{b1}]")
            f_hi = tbl.F_upper(th_lo - b1, k1_q)
            val_hi = cdiv(f_hi * Q, k1_q)
            tot += mul_pos_hi(val_hi, l1_hi)
        return div_pos_hi(tot, tbl.eg_lo)

    S7 = int_single_p_ub(tmid_q, tc_q, lambda a, b: th1_box_lo(a, b), n_seg)
    S_tc_27 = int_single_p_ub(tc_q, t27_lo_q, lambda a, b: th1_box_lo(a, b), n_seg)
    S_gap_BV = int_single_p_ub(t27_lo_q, t27_hi_q, lambda a, b: BV_Q, 2)
    S_27_13_BV = int_single_p_ub(t27_hi_q, t13_q, lambda a, b: BV_Q, 2 * n_seg)
    S_27_29_FG = int_single_p_ub(t27_hi_q, t29_q, lambda a, b: 2 * Q - 5 * b - EPS_Q, n_seg)
    S_29_13_FG = int_single_p_ub(t29_q, t13_q, lambda a, b: (11 * Q) // 20 - EPS_Q, 2 * n_seg)
    return S7, S_tc_27 + S_gap_BV + S_27_13_BV, S_tc_27 + S_gap_BV + S_27_29_FG + S_29_13_FG


def compute_switched_1D_upper(tbl, G_sw_hi, a_q, b_q, p2_lo_mode, n):
    """
    Rigorous UPPER bound on (G_sw / e^gamma) * int_{a}^{b} log((1 - t - p2_lo(t)) / p2_lo(t)) / (t * (1 - t)) dt.
      - p2_lo_mode == '1/3': S12' (p2_lo = 1/3)
      - p2_lo_mode == 'tc':  S13' (p2_lo = tc)
      - p2_lo_mode == 't':   S14' (p2_lo = t)
    Notice 1/(t*(1-t)) = 1/t + 1/(1-t), whose EXACT antiderivative on [a1, b1] is
      log((b1/a1) * ((1 - a1)/(1 - b1)))!
    And the numerator log((1 - t - p2_lo(t)) / p2_lo(t)) is strictly DECREASING in t,
    so its exact maximum on [a1, b1] is attained at t = a1!
    """
    pts = make_grid(a_q, b_q, n)
    tot = 0
    for i in range(len(pts) - 1):
        a1, b1 = pts[i], pts[i + 1]
        # Exact upper bound on int_{a1}^{b1} dt / (t*(1-t)) = log(b1*(Q-a1) / (a1*(Q-b1)))
        _, w_hi = log_rat_bounds(b1 * (Q - a1), a1 * (Q - b1))
        if p2_lo_mode == "1/3":
            # (1 - a1 - 1/3) / (1/3) = (2*Q - 3*a1) / Q
            num, den = 2 * Q - 3 * a1, Q
        elif p2_lo_mode == "t":
            # (1 - 2*a1) / a1 = (Q - 2*a1) / a1
            num, den = Q - 2 * a1, a1
        else:
            # p2_lo_mode is integer tc_q: (Q - a1 - tc_q) / tc_q
            tc_q = p2_lo_mode
            num, den = Q - a1 - tc_q, tc_q
        if num <= den:
            continue
        _, ln_hi = log_rat_bounds(num, den)
        tot += mul_pos_hi(ln_hi, w_hi)
    C_sw_hi = div_pos_hi(G_sw_hi, tbl.eg_lo)
    return mul_pos_hi(C_sw_hi, tot)


def compute_S15_upper(tbl, k1_q, k2_q, G_sw_hi, m):
    """
    Rigorous UPPER bound on S15' / Pi_2(x) over k1 <= t4 < t3 < t2 < t1 < k2.
    On each 4D box, takes min(linear sieve via th3(t1, t2, t3) [if D_4^well], switching via G_sw * omega).
    """
    pts = make_grid(k1_q, k2_q, m)
    log_hi = [log_rat_bounds(pts[i + 1], pts[i])[1] for i in range(m)]
    C_sw_hi = div_pos_hi(G_sw_hi, tbl.eg_lo)
    tot = 0
    for i1 in range(m):
        a1, b1 = pts[i1], pts[i1 + 1]
        l1 = log_hi[i1]
        for i2 in range(i1 + 1):
            a2, b2 = pts[i2], pts[i2 + 1]
            l2 = log_hi[i2]
            for i3 in range(i2 + 1):
                a3, b3 = pts[i3], pts[i3 + 1]
                l3 = log_hi[i3]
                th_lo = th3_box_lo(a1, b1, a2, b2, a3, b3)
                for i4 in range(i3 + 1):
                    a4, b4 = pts[i4], pts[i4 + 1]
                    l4 = log_hi[i4]
                    # Volume of simplex intersection in log-measure:
                    # count multiplicities of equal indices (r_1!, r_2!, ...):
                    # Exact upper bound on int_{t4<t3<t2<t1 in box} dlog t1 dlog t2 dlog t3 dlog t4
                    # is (l1 * l2 * l3 * l4) / sym_div where sym_div = prod(mult_k!).
                    # Wait: check! On [a,b]^k, int_{x_k < ... < x_1} prod dlog x_j = (log(b/a))^k / k! EXACTLY!
                    mult = {}
                    for idx in (i1, i2, i3, i4):
                        mult[idx] = mult.get(idx, 0) + 1
                    sym_div = 1
                    for cnt in mult.values():
                        if cnt == 2:
                            sym_div *= 2
                        elif cnt == 3:
                            sym_div *= 6
                        elif cnt == 4:
                            sym_div *= 24
                    w_hi = cdiv(mul_pos_hi(mul_pos_hi(l1, l2), mul_pos_hi(l3, l4)), sym_div)

                    # Switching upper bound: C_sw * omega((1 - t1-t2-t3-t4)/t3) / t3
                    u_lo_num = Q - b1 - b2 - b3 - b4
                    u_hi_num = Q - a1 - a2 - a3 - a4
                    if u_hi_num < a3:
                        sw_b = 0
                    else:
                        om_hi = S if u_lo_num < b3 else tbl.omega_upper_interval(u_lo_num, b3, u_hi_num, a3)
                        sw_b = cdiv(mul_pos_hi(C_sw_hi, om_hi) * Q, a3)

                    # Linear sieve upper bound: (1/e^g) * F((th_lo - b1-b2-b3-b4)/b4) / a4
                    lin_b = None
                    if (2 * b1 + 2 * DELTA_Q <= th_lo and
                        b1 + 2 * b2 + 2 * DELTA_Q <= th_lo and
                        b1 + b2 + 2 * b3 + 2 * DELTA_Q <= th_lo and
                        b1 + b2 + b3 + 2 * b4 + 2 * DELTA_Q <= th_lo):
                        rem = th_lo - b1 - b2 - b3 - b4
                        f_hi = tbl.F_upper(rem, b4)
                        lin_b = cdiv(div_pos_hi(f_hi, tbl.eg_lo) * Q, a4)

                    val_hi = lin_b if (lin_b is not None and lin_b < sw_b) else sw_b
                    tot += mul_pos_hi(val_hi, w_hi)
    return tot


def compute_S16_upper(tbl, k1_q, k2_q, tmid_q, tc_q, G_sw_hi, m, m4):
    """
    Rigorous UPPER bound on S16' / Pi_2(x) over k1 <= t1 < t2 < t3 < k2 <= t4 < tc,
    with Phi(t3, t4) = 1 (all t4 in [k2, tmid), and phi_cell_status >= 1 on [tmid, tc)).
    """
    pts = make_grid(k1_q, k2_q, m)
    log_hi = [log_rat_bounds(pts[i + 1], pts[i])[1] for i in range(m)]
    # Split t4 cleanly at tmid_q so Phi boundary is exact!
    pts4_lo = make_grid(k2_q, tmid_q, m4)
    pts4_hi = make_grid(tmid_q, tc_q, m4)
    segs4 = []
    for k in range(len(pts4_lo) - 1):
        segs4.append((pts4_lo[k], pts4_lo[k + 1], False))
    for k in range(len(pts4_hi) - 1):
        segs4.append((pts4_hi[k], pts4_hi[k + 1], True))

    C_sw_hi = div_pos_hi(G_sw_hi, tbl.eg_lo)
    tot = 0
    for a4, b4, check_phi in segs4:
        _, l4 = log_rat_bounds(b4, a4)
        for i3 in range(m):
            a3, b3 = pts[i3], pts[i3 + 1]
            if check_phi and phi_cell_status(a3, b3, a4, b4, k1_q) == 0:
                continue
            l3 = log_hi[i3]
            for i2 in range(i3 + 1):
                a2, b2 = pts[i2], pts[i2 + 1]
                l2 = log_hi[i2]
                # Largest three primes are t4 >= t3 >= t2!
                th_lo = th3_box_lo(a4, b4, a3, b3, a2, b2)
                for i1 in range(i2 + 1):
                    a1, b1 = pts[i1], pts[i1 + 1]
                    l1 = log_hi[i1]
                    mult = {}
                    for idx in (i1, i2, i3):
                        mult[idx] = mult.get(idx, 0) + 1
                    sym_div = 1
                    for cnt in mult.values():
                        if cnt == 2:
                            sym_div *= 2
                        elif cnt == 3:
                            sym_div *= 6
                    w_hi = cdiv(mul_pos_hi(mul_pos_hi(l1, l2), mul_pos_hi(l3, l4)), sym_div)

                    # Switching bound: C_sw * omega((1 - t1-t2-t3-t4)/t2) / t2
                    u_lo_num = Q - b1 - b2 - b3 - b4
                    u_hi_num = Q - a1 - a2 - a3 - a4
                    if u_hi_num < a2:
                        sw_b = 0
                    else:
                        om_hi = S if u_lo_num < b2 else tbl.omega_upper_interval(u_lo_num, b2, u_hi_num, a2)
                        sw_b = cdiv(mul_pos_hi(C_sw_hi, om_hi) * Q, a2)

                    # Linear sieve bound (D_4^well for t4 >= t3 >= t2 >= t1):
                    lin_b = None
                    if (2 * b4 + 2 * DELTA_Q <= th_lo and
                        b4 + 2 * b3 + 2 * DELTA_Q <= th_lo and
                        b4 + b3 + 2 * b2 + 2 * DELTA_Q <= th_lo and
                        b4 + b3 + b2 + 2 * b1 + 2 * DELTA_Q <= th_lo):
                        rem = th_lo - b4 - b3 - b2 - b1
                        f_hi = tbl.F_upper(rem, b1)
                        lin_b = cdiv(div_pos_hi(f_hi, tbl.eg_lo) * Q, a1)

                    val_hi = lin_b if (lin_b is not None and lin_b < sw_b) else sw_b
                    tot += mul_pos_hi(val_hi, w_hi)
    return tot


# =============================================================================
# 5. Theorem 2 (Rough-Semiprime Twin Primes — 100% Pure Pascadi!)
# =============================================================================

def S_p_cell_integral_pure(tbl, a1, b1, z0_q, G_sw_hi, n2, n3, nq):
    """
    Rigorous UPPER bound (scaled by S) on the INTEGRAL:
      int_{a1}^{b1} S(B_p; P, p) / Pi_2(x)
    (already divided by e^gamma!) on [a1/Q, b1/Q] (100% Pure Pascadi, ZERO Fouvry-Grupp!).
    Takes the minimum of:
      (1) Switching upper bound: (G_sw/e^g) * sup omega((1-t)/t) * int_{a1}^{b1} dt / t^2
      (2) Exact closed-form finite-epsilon 0-step linear sieve when 2*b1 + 2*DELTA_Q <= th1_box_lo(a1, b1):
            - on [a1, b1] <= 1/4: (4 / (1 - 2*eps)) * log(b1*(1 - 2*eps - a1) / (a1*(1 - 2*eps - b1)))
            - on [a1, b1] in [1/4, t27_lo]: (2 / (1 - eps)) * log(b1*(2 - 2*eps - 5*a1) / (a1*(2 - 2*eps - 5*b1)))
      (3) Hybrid 1-step-to-z1 + 2-step Buchstab down to z0 (for b1 <= 1/4), using exact
          rectangle + triangle decomposition on (t2, t3)!
    """
    C_sw_hi = div_pos_hi(G_sw_hi, tbl.eg_lo)
    # (1) Switching bound: C_sw * omega_hi * (1/a1 - 1/b1)
    om_hi = tbl.omega_upper_interval(Q - b1, b1, Q - a1, a1)
    inv_diff_hi = cdiv((b1 - a1) * Q * S, a1 * b1)
    best = mul_pos_hi(mul_pos_hi(C_sw_hi, om_hi), inv_diff_hi)

    # (2) Exact closed-form 0-step linear sieve with finite-epsilon level vartheta(t) - eps
    # Note: for r = 1, Lemma 2.1 (Pascadi Prop. 5.9(i)) does not even need 2*b1 <= th,
    # and we still verify 2*b1 + 2*DELTA_Q <= th1_box_lo(a1, b1) conservatively!
    if b1 <= Q // 4 and a1 >= 143000 and 2 * b1 + 2 * DELTA_Q <= th1_box_lo(a1, b1):
        # Level: (1 + t)/2 - eps = (1 - 2*eps + t)/2 => (th_eff(t) - t)/t = (1 - 2*eps - t)/(2t) <= 3.
        # Exact antiderivative of 4 / (t*(1 - 2*eps - t)):
        #   (4 / (1 - 2*eps)) * log(b1*(1 - 2*eps - a1) / (a1*(1 - 2*eps - b1)))!
        Q_e = Q - 2 * EPS_Q
        _, ln_hi = log_rat_bounds(b1 * (Q_e - a1), a1 * (Q_e - b1))
        lin0 = cdiv(4 * Q * ln_hi, Q_e)
        if lin0 < best:
            best = lin0
    elif a1 >= Q // 4 and 2 * b1 + 2 * DELTA_Q <= th1_box_lo(a1, b1):
        # On [1/4, t27_lo], th_eff(t) = (2 - 2*eps - 3t)/2 => (th_eff(t) - t)/t = (2 - 2*eps - 5t)/(2t) <= 3/2 <= 3!
        # Exact antiderivative of 4 / (t*(2 - 2*eps - 5t)):
        #   (2 / (1 - eps)) * log(b1*(2 - 2*eps - 5*a1) / (a1*(2 - 2*eps - 5*b1)))!
        Q2_e = 2 * Q - 2 * EPS_Q
        _, ln_hi = log_rat_bounds(b1 * (Q2_e - 5 * a1), a1 * (Q2_e - 5 * b1))
        lin0 = cdiv(2 * Q * ln_hi, Q - EPS_Q)
        if lin0 < best:
            best = lin0

    # (3) Hybrid 1-step-to-z1 + 2-step Buchstab (for b1 <= 1/4)
    if b1 <= Q // 4:
        _, l1_hi = log_rat_bounds(b1, a1)
        cand_z1 = [125000, 135000, 145000, 155000, 165000]
        if a1 <= 170000:
            cand_z1.append(a1)
        for z1_q in cand_z1:
            if z1_q > a1 or z1_q <= z0_q:
                continue
            if b1 + z1_q > 450000:
                continue
            th_check = th_mon_box_lo(a1, b1, z1_q, z1_q, z1_q)
            if b1 + 2 * z1_q + DELTA_Q > th_check:
                continue
            err2 = z0_bv_error_s(tbl, z1_q, z0_q, is_2step=True)
            pts2 = make_sieve_grid(z0_q, z1_q, n2)
            acc2 = 0
            for j in range(len(pts2) - 1):
                a2, b2 = pts2[j], pts2[j + 1]
                acc2 += integrate_t2_t3_ub3_cell_hi(tbl, a1, b1, a2, b2, z0_q, n3, G_sw_hi, is_diag_t1_t2=False)
            top_hi = cdiv(Q * S, z1_q) + err2 + acc2

            sub_lo = 0
            if a1 > z1_q:
                ptsq = make_grid(z1_q, a1, nq)
                for j in range(len(ptsq) - 1):
                    aq, bq = ptsq[j], ptsq[j + 1]
                    # For S(B_{pq}; q), c | P(q) => P^+(c) < q holds pointwise, while t3 <= bq/Q uniformly!
                    thq = th_mon_box_lo(a1, b1, aq, bq, bq, pointwise_ordered=True)
                    if 2 * b1 + 2 * DELTA_Q <= thq and b1 + 2 * bq + 2 * DELTA_Q <= thq:
                        rem = thq - b1 - bq
                        if rem > 2 * bq:
                            fl = tbl.f_lower(rem, bq)
                            w_q_lo = ((bq - aq) * Q * S) // (aq * bq)
                            sub_lo += mul_pos_lo(fl, w_q_lo)
            cand_eg = top_hi - sub_lo
            require(cand_eg >= 0, "cand_eg negative")
            cand = div_pos_hi(mul_pos_hi(cand_eg, l1_hi), tbl.eg_lo)
            if cand < best:
                best = cand
    return best


def compute_rough_semiprime_pure(tbl, zb_q, alphas_q, z0_q, G_sw_hi, scale):
    """
    100% Pure Pascadi exact-Q lower bounds for pi_{1,2}(x; x^alpha) / Pi_2(x)
    at all requested rational thresholds alpha in alphas_q (sorted ascending).
    """
    S_zb_lo = compute_S_lower(tbl, zb_q, z0_q, 60 * scale, 16 * scale, G_sw_hi)
    t200_q = 200000
    t14_q = Q // 4
    breaks = sorted(set([zb_q, t200_q, t14_q, 285709] + list(alphas_q)))
    cum_sub = {zb_q: 0}
    running = 0
    for idx in range(len(breaks) - 1):
        sa, sb = breaks[idx], breaks[idx + 1]
        if sb <= t200_q:
            n_sub = 32 * scale
            n2_sub, n3_sub, nq_sub = 24 * scale, 12 * scale, 20 * scale
        elif sb <= t14_q:
            # Closed-form lin0 is exact! Just 4 cells to confirm no 2-step beats it
            n_sub = 4
            n2_sub, n3_sub, nq_sub = 4, 4, 4
        else:
            # Instant 1D zone [0.250, alpha]: ultra-fine for switching!
            n_sub = max(12, (200 * scale * (sb - sa)) // 40000 + 8)
            n2_sub, n3_sub, nq_sub = 2, 2, 2
        pts = make_grid(sa, sb, n_sub)
        for k in range(len(pts) - 1):
            a1, b1 = pts[k], pts[k + 1]
            running += S_p_cell_integral_pure(tbl, a1, b1, z0_q, G_sw_hi, n2_sub, n3_sub, nq_sub)
        cum_sub[sb] = running

    results = {}
    t13_q = cdiv(Q, 3)
    for a_q in alphas_q:
        sub_hi = cum_sub[a_q]
        sw_hi = compute_switched_1D_upper(tbl, G_sw_hi, a_q, t13_q, "t", 200 * scale)
        results[a_q] = (S_zb_lo, sub_hi, sw_hi, S_zb_lo - sub_hi - sw_hi)
    return S_zb_lo, results


# =============================================================================
# 6. Exhaustive Exact-Z Verification of Combinatorial Sieve Inequalities
# =============================================================================

def verify_combinatorial_lemmas_exact_Z(k1_frac, k2_frac, tc_frac):
    """
    Exhaustively verifies in exact Z (fractions.Fraction):
      1. Generalized 13-term (Wu/Li 16-indexed) weighted sieve inequality W(n) <= 4 * 1_{r <= 2}
         (with residual-cofactor sifting S(B_d; z) = #{n in B_d : (n/d, P(z)) = 1}) for ALL
         squarefree signatures r >= 1 with prime factors >= x^{k1}, sum(t_i) in (9/10, 1], and ANY
         indicator Phi : I_0 x I_1 -> {0, 1}. Evaluates a guaranteed upper bound on W(n) across all
         signatures (substituting the conservative lower bound 1_{r=3, q_0 in I_1, q_1 in I_2 u I_3}
         for the subtracted sum S_13').
      2. Literal exact-Z primality and 13-term tuple-definition evaluation (eval_literal_W) on three
         concrete x = 10^12 shifted primes (testing S_15' = 1, S_13' = 1, and S_13' = 2).
      3. Independent exact-Z verification of the rough-semiprime identity (Lemma 3.2) at
         z_base = 31/200 and alpha in {285715/10^6, 301/1000} for all feasible squarefree
         signatures r >= 1 with P^-(n) >= x^{z_base} and sum(t_i) in (9/10, 1] (Lemma 3.2 proves
         the identity analytically for all alpha in (1/4, 1/3)).
    """
    require(Fraction(0) < k1_frac < k2_frac <= Fraction(1, 4) < tc_frac <= Fraction(2, 7) < Fraction(1, 3),
            "parameter ordering invalid")
    require(k2_frac + tc_frac > Fraction(1, 3), "k2 + tc > 1/3 required")
    trunc_lo = Fraction(9, 10)
    max_r = int(Fraction(1) // k1_frac)
    lo = [k1_frac, k2_frac, tc_frac, Fraction(1, 3)]
    hi = [k2_frac, tc_frac, Fraction(1, 3), Fraction(1)]
    # Four intervals: 0:[k1, k2), 1:[k2, tc), 2:[tc, 1/3), 3:[1/3, 1]
    checked_r12 = 0
    checked_r3p = 0
    worst_r12 = -999
    worst_r3p = -999

    def eval_sig_worst_W(seq):
        """
        Evaluate a guaranteed upper bound on W(n) across all choices of Phi: I_0 x I_1 -> {0, 1}
        for a squarefree n whose prime factors q_0 < q_1 < ... < q_{r-1} lie in intervals seq[0..r-1]
        (using the conservative lower bound 1_{r=3, seq[0]=1, seq[1]>=2} for the subtracted term S_13').
        """
        r = len(seq)
        # S1' = 1 (all prime factors >= x^{k1})
        s1 = 1
        # S2' = 1 iff q_0 >= x^{k2}, i.e., seq[0] >= 1
        s2 = 1 if seq[0] >= 1 else 0
        # S3' = #{(i < j) : q_i, q_j in I_0}
        s3 = sum(1 for i in range(r) for j in range(i + 1, r) if seq[i] == 0 and seq[j] == 0)
        # S6' + S7' = #{i : q_i in I_0 union I_1}
        s67 = sum(1 for i in range(r) if seq[i] in (0, 1))
        # S9' + S10' = #{i : q_i in I_2}
        s910 = sum(1 for i in range(r) if seq[i] == 2)
        # S12': ordered pairs (i < j) with q_i in I_0 u I_1 u I_2, q_j in I_3, q_j < (x/q_i)^{1/2},
        # and (n/(q_i q_j), P(q_j)) = 1 (so all other prime factors > q_j, i.e., i=0 and j=1 -> r >= 3!).
        # Note: for r=2 with n > x^{9/10} and q_0 < x^{1/3}, q_0 q_1^2 = n q_1 > x^{9/10 + 9/10 - 1/3} > x,
        # so q_1 < (x/q_0)^{1/2} NEVER holds for r=2; for r >= 3 with seq[0]<=2, seq[1]==3, q_0 q_1^2 < q_0 q_1 q_2 <= x ALWAYS!
        s12 = 1 if (r >= 3 and seq[0] <= 2 and seq[1] == 3) else 0
        # S13': ordered pairs (i < j) with q_i in I_1, q_j in I_2 u I_3, q_j < (x/q_i)^{1/2},
        # and (n/(q_i q_j), P((x/(q_i q_j))^{1/2})) = 1.
        # For r=3, seq[0]==1, seq[1]>=2: q_0 < x^{tc} and q_1 < (x/q_0)^{1/2} give
        # q_0 q_1 < (x q_0)^{1/2} < x^{(1 + tc)/2} = x^{0.6385} < x^{4/5},
        # so residual q_2 = n/(q_0 q_1) > x^{9/10}/(q_0 q_1) > (x/(q_0 q_1))^{1/2} ALWAYS!
        # Conservatively take 1 ONLY when guaranteed (r==3 and seq[0]==1 and seq[1]>=2) and 0 otherwise (lower bound on subtracted S13'!).
        s13 = 1 if (r == 3 and seq[0] == 1 and seq[1] >= 2) else 0
        # S14': ordered pairs (i < j) with q_i, q_j in I_2 u I_3, q_j < (x/q_i)^{1/2}, (n/(q_i q_j), P(q_j)) = 1.
        # Holds iff i=0, j=1, seq[0]>=2, and r >= 3 (if r=2, q_0 q_1^2 > x^{1.8}/q_0 > x since q_0 < x^{1/2}).
        s14 = 1 if (r >= 3 and seq[0] >= 2) else 0
        # S15': ordered 4-tuples i4 < i3 < i2 < i1 in I_0 with (n/(q_{i4} q_{i3} q_{i2} q_{i1}), P(q_{i3})) = 1
        # Residual cofactor has all primes >= q_{i3} iff EVERY prime index < i3 is in {i4, i3}, i.e. i4==0 and i3==1!
        s15 = sum(
            1
            for i4 in range(r)
            for i3 in range(i4 + 1, r)
            for i2 in range(i3 + 1, r)
            for i1 in range(i2 + 1, r)
            if seq[i4] == 0 and seq[i3] == 0 and seq[i2] == 0 and seq[i1] == 0
            and all(k in (i4, i3, i2, i1) or k > i3 for k in range(r))
        )
        # Worst-case over ALL Phi: I_0 x I_1 -> {0, 1} of (S4' + S5' - S16'):
        # S4'+S5' counts pairs (i in I_0, j in I_1) with Phi(q_i, q_j)=1.
        # S16' counts 4-tuples (i1 < i2 < i3 in I_0, j in I_1) with Phi(q_{i3}, q_j)=1 and residual coprime to P(q_{i2}),
        # i.e. i1==0 and i2==1, so every i3 >= 2 in I_0 cancels its (i3, j) pair in S4'+S5' EXACTLY!
        # Leaving only i in {0, 1} intersect I_0 paired with j in I_1!
        i0_idx = [i for i in range(r) if seq[i] == 0]
        i1_idx = [j for j in range(r) if seq[j] == 1]
        # Verify exact cancellation for EVERY j in I_1 and EVERY i in I_0:
        phi_net_max = 0
        for j in i1_idx:
            for i in i0_idx:
                pos_cnt = 1
                neg_cnt = sum(
                    1
                    for i1 in range(i)
                    for i2 in range(i1 + 1, i)
                    if seq[i1] == 0 and seq[i2] == 0
                    and all(k in (i1, i2, i, j) or k > i2 for k in range(r))
                )
                net = pos_cnt - neg_cnt
                require(net in (0, 1), f"unexpected Phi net weight {net}")
                if net > 0:
                    phi_net_max += net
        return 3 * s1 + s2 + s3 + phi_net_max - 2 * s67 - s910 - s12 - s13 - 2 * s14 - s15

    def rec(r, idx, min_c, seq):
        nonlocal checked_r12, checked_r3p, worst_r12, worst_r3p
        if idx == r:
            if sum(lo[c] for c in seq) >= 1:
                return
            if sum(hi[c] for c in seq) <= trunc_lo:
                return
            w = eval_sig_worst_W(seq)
            if r <= 2:
                checked_r12 += 1
                require(w <= 4, f"r<=2 bound failed at r={r}, seq={seq}: w={w}")
                if w > worst_r12:
                    worst_r12 = w
            else:
                checked_r3p += 1
                require(w <= 0, f"r>=3 bound failed at r={r}, seq={seq}: w={w}")
                if w > worst_r3p:
                    worst_r3p = w
            return
        for c in range(min_c, 4):
            rec(r, idx + 1, c, seq + (c,))

    for r in range(1, max_r + 1):
        rec(r, 0, 0, ())
    require(checked_r12 > 0 and worst_r12 == 4, f"unexpected r<=2 check: {checked_r12}, {worst_r12}")
    require(checked_r3p == 103 and worst_r3p == 0, f"unexpected r>=3 check: {checked_r3p}, {worst_r3p}")

    # Direct LITERAL exact-Z evaluation on three concrete x = 10^12 shifted primes (primality + literal tuple counts):
    def is_prime_exact(m):
        if m < 2:
            return False
        if m % 2 == 0:
            return m == 2
        d = 3
        while d * d <= m:
            if m % d == 0:
                return False
            d += 2
        return True

    def eval_literal_W(x_int, factors):
        # Verify primality, strict ordering, squarefreeness, and truncation x^{9/10} < n - 2 <= x - 2:
        n = 1
        for idx, q in enumerate(factors):
            require(is_prime_exact(q), f"factor {q} not prime")
            if idx > 0:
                require(factors[idx - 1] < q, "factors not strictly increasing")
            n *= q
        require(is_prime_exact(n - 2), f"n-2={n-2} not prime")
        require((n - 2) ** 10 > x_int ** 9 and n <= x_int, "truncation x^{9/10} < p <= x-2 failed")

        # Exact rational interval membership: q in [x^{a/b}, x^{c/d}) <=> q^b >= x^a and q^d < x^c
        def ge_x_pow(q, fr):
            return (q ** fr.denominator) >= (x_int ** fr.numerator)

        def lt_x_pow(q, fr):
            return (q ** fr.denominator) < (x_int ** fr.numerator)

        t13 = Fraction(1, 3)
        t14 = Fraction(1, 4)
        for q in factors:
            require(ge_x_pow(q, k1_frac), f"factor {q} below x^k1")
        in_I0 = [q for q in factors if ge_x_pow(q, k1_frac) and lt_x_pow(q, k2_frac)]
        in_I1 = [q for q in factors if ge_x_pow(q, k2_frac) and lt_x_pow(q, tc_frac)]
        in_I1a = [q for q in factors if ge_x_pow(q, k2_frac) and lt_x_pow(q, t14)]
        in_I1b = [q for q in factors if ge_x_pow(q, t14) and lt_x_pow(q, tc_frac)]
        in_I2 = [q for q in factors if ge_x_pow(q, tc_frac) and lt_x_pow(q, t13)]
        in_I3 = [q for q in factors if ge_x_pow(q, t13)]
        require(len(in_I0) + len(in_I1) + len(in_I2) + len(in_I3) == len(factors), "partition error")

        def res_coprime_below(chosen, cutoff_sq_num, cutoff_sq_den):
            """True iff every factor q of n not in chosen satisfies q^2 * cutoff_sq_den >= cutoff_sq_num."""
            for q in factors:
                if q not in chosen:
                    if q * q * cutoff_sq_den < cutoff_sq_num:
                        return False
            return True

        def res_coprime_prime(chosen, z_int):
            """True iff every factor q of n not in chosen satisfies q >= z_int."""
            for q in factors:
                if q not in chosen and q < z_int:
                    return False
            return True

        def phi_val(p2, p1):
            if lt_x_pow(p1, t14):
                return 1
            # Phi(p2, p1) = 1 iff p2^2 * p1^5 < x^{2 - 4*k1}
            exp_rhs = Fraction(2) - 4 * k1_frac
            return 1 if ((p2 * p2 * (p1 ** 5)) ** exp_rhs.denominator) < (x_int ** exp_rhs.numerator) else 0

        s1 = 1
        s2 = 1 if ge_x_pow(factors[0], k2_frac) else 0
        s3 = (len(in_I0) * (len(in_I0) - 1)) // 2
        s4 = len(in_I0) * len(in_I1a)
        s5 = sum(phi_val(p2, p1) for p2 in in_I0 for p1 in in_I1b)
        s6 = len(in_I0) + len(in_I1a)
        s7 = len(in_I1b)
        s910 = len(in_I2)
        s12 = sum(
            1 for p1 in factors for p2 in in_I3
            if lt_x_pow(p1, t13) and p1 * p2 * p2 < x_int and res_coprime_prime((p1, p2), p2)
        )
        s13 = sum(
            1 for p1 in in_I1 for p2 in factors
            if ge_x_pow(p2, tc_frac) and p1 * p2 * p2 < x_int and res_coprime_below((p1, p2), x_int, p1 * p2)
        )
        s14 = sum(
            1 for p1 in factors for p2 in factors
            if ge_x_pow(p1, tc_frac) and p1 < p2 and p1 * p2 * p2 < x_int and res_coprime_prime((p1, p2), p2)
        )
        s15 = sum(
            1
            for i4 in range(len(in_I0))
            for i3 in range(i4 + 1, len(in_I0))
            for i2 in range(i3 + 1, len(in_I0))
            for i1 in range(i2 + 1, len(in_I0))
            if res_coprime_prime((in_I0[i4], in_I0[i3], in_I0[i2], in_I0[i1]), in_I0[i3])
        )
        s16 = sum(
            phi_val(in_I0[i3], p4)
            for i1 in range(len(in_I0))
            for i2 in range(i1 + 1, len(in_I0))
            for i3 in range(i2 + 1, len(in_I0))
            for p4 in in_I1
            if res_coprime_prime((in_I0[i1], in_I0[i2], in_I0[i3], p4), in_I0[i2])
        )
        W_val = 3 * s1 + s2 + s3 + s4 + s5 - 2 * s6 - 2 * s7 - s910 - s12 - s13 - 2 * s14 - s15 - s16
        return W_val, s13, s15

    x12 = 10**12
    W1, _, s15_1 = eval_literal_W(x12, (13, 17, 19, 23, 10354387))
    require(s15_1 == 1 and W1 == 0, f"literal witness 1 failed: W={W1}, s15={s15_1}")
    W2, s13_2, _ = eval_literal_W(x12, (67, 2111, 7070153))
    require(s13_2 == 1 and W2 == 0, f"literal witness 2 failed: W={W2}, s13={s13_2}")
    W3, s13_3, _ = eval_literal_W(x12, (1009, 3001, 24439))
    require(s13_3 == 2 and W3 == -1, f"literal witness 3 failed: W={W3}, s13={s13_3}")

    # 3. Independent exact-Z verification of Rough-Semiprime Identity (Lemma 3.2):
    # For z_base = 31/200 = 155/1000 and alpha in (1/4, 1/3), intervals:
    #   0: [z_base, alpha), 1: [alpha, 1/3), 2: [1/3, 1].
    # Check for alpha = 285715/10^6 and alpha = 301/1000:
    zb_f = Fraction(31, 200)
    rough_checked = 0
    for alpha_f in (Fraction(285715, 1000000), Fraction(301, 1000)):
        r_lo = [zb_f, alpha_f, Fraction(1, 3)]
        r_hi = [alpha_f, Fraction(1, 3), Fraction(1)]
        rmax = int(Fraction(1) // zb_f)

        def rec_rough(r, idx, min_c, seq):
            nonlocal rough_checked
            if idx == r:
                if sum(r_lo[c] for c in seq) >= 1:
                    return
                if sum(r_hi[c] for c in seq) <= trunc_lo:
                    return
                rough_checked += 1
                # LHS: 1 iff r <= 2 and all factors >= alpha (i.e. seq[0] >= 1)
                lhs = 1 if (r <= 2 and seq[0] >= 1) else 0
                # RHS = S(B; z_base) - sum_{p in [z_base, alpha)} S(B_p; p) - sum_{p1 in [alpha, 1/3), p1<p2<(x/p1)^{1/2}} S(B_{p1 p2}; p2)
                # For squarefree n with P^-(n) >= x^{z_base} and n > x^{9/10}:
                t_base = 1
                # sum_{p in [z_base, alpha)} S(B_p; p): picks p = q_0 iff seq[0] == 0 (since residual n/p coprime to P(p) iff p is least prime!)
                t_sub = 1 if seq[0] == 0 else 0
                # double sum: picks (q_0, q_1) iff seq[0] == 1 and q_1 < (x/q_0)^{1/2}.
                # If r == 2 and seq[0] == 1: q_0 < x^{1/3}, q_0 q_1 > x^{9/10} => q_0 q_1^2 = n q_1 > x^{1.8 - 1/3} > x, so NEVER enters!
                # If r == 3 and seq[0] == 1: q_0 q_1^2 < q_0 q_1 q_2 <= x ALWAYS enters once!
                # If r >= 4 and seq[0] >= 1: impossible since 4*alpha > 1!
                require(not (r >= 4 and seq[0] >= 1), "4*alpha > 1 violated")
                t_sw = 1 if (r >= 3 and seq[0] == 1) else 0
                rhs = t_base - t_sub - t_sw
                require(lhs == rhs, f"rough identity mismatch at alpha={alpha_f}, seq={seq}: lhs={lhs}, rhs={rhs}")
                return
            for c in range(min_c, 3):
                rec_rough(r, idx + 1, c, seq + (c,))

        for r in range(1, rmax + 1):
            rec_rough(r, 0, 0, ())
    require(rough_checked > 0, "rough identity checked 0 cases")
    return checked_r12, checked_r3p, worst_r3p, rough_checked


# =============================================================================
# 7. Main Certification Driver
# =============================================================================

def main():
    t0 = time.perf_counter_ns()
    scale = 2
    if len(sys.argv) >= 2:
        scale = int(sys.argv[1])
    require(scale in (1, 2, 3), "grid_scale must be 1, 2, or 3")

    print("======================================================================")
    print(f"Pure Exact-Q Twin Prime Chen & Rough-Semiprime Certifier (grid_scale={scale})")
    print("======================================================================")

    g_lo, g_hi, eg_lo, eg_hi = compute_egamma()
    print(f"[0] gamma in [{fmt_dec_down(g_lo, 9)}, {fmt_dec_up(g_hi, 9)}], "
          f"e^gamma in [{fmt_dec_down(eg_lo, 9)}, {fmt_dec_up(eg_hi, 9)}]")

    tbl = SieveTables(eg_lo, eg_hi, M=1000, S_MAX=14, U_MAX=10)
    print(f"[0] Sieve tables built: F_hi(14)-1 <= {fmt_dec_up(tbl.F_hi[tbl.N_GRID] - S, 12)}, "
          f"1-f_lo(14) <= {fmt_dec_up(S - tbl.f_lo[tbl.N_GRID], 12)}, "
          f"omega_tail_hi <= {fmt_dec_up(tbl.om_tail_hi, 8)}")

    # Exact rational physical parameters (all exact multiples of 10^-6 on the Q = 10^6 grid):
    #   k1 = 877/10000 = 0.0877, k2 = 1515/10000 = 0.1515, tc = 277/1000 = 0.277.
    k1_frac = Fraction(877, 10000)
    k2_frac = Fraction(1515, 10000)
    tc_frac = Fraction(277, 1000)
    k1_q = 87700
    k2_q = 151500
    tmid_q = 250000
    tc_q = 277000
    t27_lo_q = 285709  # 285709/Q < 2/7 (2*t27_lo + 2*DELTA_Q <= th1_box_lo strictly!)
    t27_hi_q = 285715  # 285715/Q > 2/7 (strictly inside Fouvry-Grupp (C.2) domain!)
    t29_q = 290000
    t13_q = 333334     # 333334/Q > 1/3 (conservative outer upper endpoint for upper-bound integrals)
    z0_q = 2000        # 1/500
    z_sw_q = 200000    # 1/5

    # Step [1]: Exact-Z verification of combinatorial sieve lemmas (r >= 1 + rough identity)
    checked_r12, checked_r3p, worst_r3p, rough_checked = verify_combinatorial_lemmas_exact_Z(k1_frac, k2_frac, tc_frac)
    print(f"[1] Exact-Z Combinatorial Lemmas verified: {checked_r12} (r<=2, max<=4), "
          f"{checked_r3p} (r>=3, max={worst_r3p}<=0), {rough_checked} rough-semiprime signatures.")

    # Step [2]: Switched constant G_sw(1/5) via 3-step Buchstab (100% Pure Pascadi!)
    t_s = time.perf_counter_ns()
    G_sw_hi = compute_G_sw_upper(tbl, z_sw_q, z0_q, 110 * scale, 20 * scale)
    C_sw_hi = div_pos_hi(G_sw_hi, eg_lo)
    print(f"[2] G_sw(1/5) <= {fmt_dec_up(G_sw_hi, 6)}  (C_sw = G_sw/e^gamma <= {fmt_dec_up(C_sw_hi, 6)})  [{fmt_ns_sec(time.perf_counter_ns() - t_s)}]")

    # Step [3]: Theorem 1 — Twin Prime Chen (Mode A Pure Pascadi + Mode B Pascadi+FG)
    t_s = time.perf_counter_ns()
    S1_lo = compute_S_lower(tbl, k1_q, z0_q, 32 * scale, 14 * scale, G_sw_hi)
    S2_lo = compute_S_lower(tbl, k2_q, z0_q, 64 * scale, 16 * scale, G_sw_hi)
    S3_lo = compute_S3_lower(tbl, k1_q, k2_q, z0_q, 36 * scale, 12 * scale, G_sw_hi)
    S4_lo = compute_S4_lower(tbl, k1_q, k2_q, tmid_q, z0_q, 48 * scale, 12 * scale, G_sw_hi)
    S5_lo = compute_S5_lower(tbl, k1_q, k2_q, tmid_q, tc_q, 120 * scale)
    S6_hi = compute_S6_upper(tbl, k1_q, tmid_q, z0_q, 80 * scale, 28 * scale, 12 * scale, G_sw_hi)
    S7_hi, S910_A_hi, S910_B_hi = compute_S7_S910_upper(tbl, k1_q, tmid_q, tc_q, t27_lo_q, t27_hi_q, t29_q, t13_q, 120 * scale)
    S12_hi = compute_switched_1D_upper(tbl, G_sw_hi, k1_q, t13_q, "1/3", 240 * scale)
    S13_hi = compute_switched_1D_upper(tbl, G_sw_hi, k2_q, tc_q, tc_q, 240 * scale)
    S14_hi = compute_switched_1D_upper(tbl, G_sw_hi, tc_q, t13_q, "t", 240 * scale)
    S15_hi = compute_S15_upper(tbl, k1_q, k2_q, G_sw_hi, 14 * scale)
    S16_hi = compute_S16_upper(tbl, k1_q, k2_q, tmid_q, tc_q, G_sw_hi, 12 * scale, 16 * scale)

    pos_lo = 3 * S1_lo + S2_lo + S3_lo + S4_lo + S5_lo
    neg_common_hi = 2 * S6_hi + 2 * S7_hi + S12_hi + S13_hi + 2 * S14_hi + S15_hi + S16_hi
    c_pure_lo = (pos_lo - neg_common_hi - S910_A_hi) // 4
    c_fg_lo = (pos_lo - neg_common_hi - S910_B_hi) // 4

    print(f"[3] Theorem 1 (Twin Prime Chen) terms [{fmt_ns_sec(time.perf_counter_ns() - t_s)}]:")
    print(f"    S1' >= {fmt_dec_down(S1_lo)}  S2' >= {fmt_dec_down(S2_lo)}  S3' >= {fmt_dec_down(S3_lo)}  "
          f"S4' >= {fmt_dec_down(S4_lo)}  S5' >= {fmt_dec_down(S5_lo)}")
    print(f"    S6' <= {fmt_dec_up(S6_hi)}  S7' <= {fmt_dec_up(S7_hi)}  "
          f"S9'+10'(Pure/BV) <= {fmt_dec_up(S910_A_hi)}  S9'+10'(FG) <= {fmt_dec_up(S910_B_hi)}")
    print(f"    S12' <= {fmt_dec_up(S12_hi)}  S13' <= {fmt_dec_up(S13_hi)}  S14' <= {fmt_dec_up(S14_hi)}  "
          f"S15' <= {fmt_dec_up(S15_hi)}  S16' <= {fmt_dec_up(S16_hi)}")
    print(f"    ==> Theorem 1(a) PURE PASCADI:   c_Pure >= {c_pure_lo}/10^15 >= {fmt_dec_down(c_pure_lo, 6)}  (pi_{{1,2}}(x) >= {fmt_dec_down(c_pure_lo, 6)} * Pi_2(x))")
    print(f"    ==> Theorem 1(b) PASCADI + FG:   c_FG   >= {c_fg_lo}/10^15 >= {fmt_dec_down(c_fg_lo, 6)}  (pi_{{1,2}}(x) >= {fmt_dec_down(c_fg_lo, 6)} * Pi_2(x))")

    # Step [4]: Theorem 2 — Rough-Semiprime Twin Primes (100% Pure Pascadi!)
    t_s = time.perf_counter_ns()
    zb_q = 155000  # 31/200 = 0.155
    alphas_q = [285715, 290000, 300000, 301000]
    S_zb_lo, rough_res = compute_rough_semiprime_pure(tbl, zb_q, alphas_q, z0_q, G_sw_hi, scale)
    print(f"[4] Theorem 2 (100% Pure Pascadi Rough-Semiprime Twin Primes, zb=31/200) [{fmt_ns_sec(time.perf_counter_ns() - t_s)}]:")
    print(f"    S(B; P, x^(31/200)) / Pi_2(x) >= {fmt_dec_down(S_zb_lo, 6)}")
    for a_q in alphas_q:
        s0, sub_hi, sw_hi, margin = rough_res[a_q]
        print(f"    alpha={a_q}/10^6: sub <= {fmt_dec_up(sub_hi, 6)}, sw <= {fmt_dec_up(sw_hi, 6)}  ==>  "
              f"c_alpha >= {margin}/10^15 >= {fmt_dec_down(margin, 6)}  (pi_{{1,2}}(x; x^alpha) >= {fmt_dec_down(margin, 6)} * Pi_2(x))")

    # Step [5]: Strict Executable Theorem Guards (directly verifying all advertised bounds; active under python -O!)
    if scale == 3:
        require(c_pure_lo > 1195750 * 10**9, "scale=3 c_pure target failed")
        require(c_fg_lo > 1281487 * 10**9, "scale=3 c_fg target failed")
        require(rough_res[285715][3] > 241752 * 10**9, "scale=3 alpha=2/7 target failed")
        require(rough_res[290000][3] > 173331 * 10**9, "scale=3 alpha=29/100 target failed")
        require(rough_res[300000][3] > 15911 * 10**9, "scale=3 alpha=3/10 target failed")
        require(rough_res[301000][3] > 336 * 10**9, "scale=3 alpha=301/1000 target failed")
    elif scale == 2:
        require(c_pure_lo > 1192564 * 10**9, "scale=2 c_pure target failed")
        require(c_fg_lo > 1278316 * 10**9, "scale=2 c_fg target failed")
        require(rough_res[300000][3] > 10934 * 10**9, "scale=2 alpha=3/10 target failed")
    else:
        require(c_pure_lo > 1183060 * 10**9, "scale=1 c_pure target failed")
        require(c_fg_lo > 1268859 * 10**9, "scale=1 c_fg target failed")
        require(rough_res[290000][3] > 154298 * 10**9, "scale=1 alpha=29/100 target failed")

    print(f"Total elapsed: {fmt_ns_sec(time.perf_counter_ns() - t0)}")
    print("ALL STRICT EXACT-Q CERTIFICATION GUARDS PASSED.")


if __name__ == "__main__":
    main()
