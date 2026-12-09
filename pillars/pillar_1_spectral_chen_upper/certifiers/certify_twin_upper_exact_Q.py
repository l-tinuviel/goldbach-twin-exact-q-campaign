#!/usr/bin/env python3
"""
100% Pure Exact-Q Interval-Enclosed Certification of the Sieve Upper-Bound Constant
C <= 3.196082 (scale=3) / C <= 3.199992 (scale=2) < 3.20254 (Pascadi arXiv:2505.00653v2).

ZERO floating-point arithmetic in the mathematical certification (only `time.time()`
for wall-clock timing display); ZERO third-party libraries; 100% anti-`python -O`.

Scope of certification vs analytic proof obligations (audited by Codex CLI):
  - This script rigorously certifies in pure exact Q:
      (i)  the 27-term exact integer weighted-sieve inequality on all 126 feasible tuples,
      (ii) exact-Q enclosures of e^gamma, F(s), f(s), J(s), K(s) on [0, 14] and omega(u) on [1, 4],
      (iii) all 3D/4D box-uniform admissible exponent witnesses (with computational margin
            delta_comp = 10^-5 > delta_* > 0, branch margin 2*delta_comp, level loss 10*delta_comp)
            and all well-factorable prefix inequalities (2t <= D, t+2u <= D checked per box;
            t+u+2v <= D at each contributing point where f(s_3) > 0, and whole-cell t+u+3v <= D_3 <= D_4
            enforced on every selected Delta_4 box implying t+u+v+2w <= D_4),
      (iv) the outward-rounded exact rational upper bound on the combined sieve expression.
  - Passing from the certified sieve expression to the unconditional theorem
      pi_2(x) <= (C + o(1)) * Pi_2(x)
    additionally requires the two analytic distribution lemmas derived from Pascadi Prop. 4.4:
      [C1] 4-prime mesh-weight distribution extension of Pascadi Thm 5.4 / Prop. 5.5 (16 greedy/peeling
           branches on endpoint-grouped well-factorable weights, plus selective 4th Buchstab step),
      [C2] 3-step switched-multiset distribution lemma (lengths 0..3) for the 16 switched multisets
           (including the 3 m=1 surfaces W_{1333}, W_{2223}, W_{2233}) via Prop. 4.4 with smallest
           distinguished prime in [x^{0.135}, x^{0.249}],
    with quantifier order [M1-M2]: fix eta = 1/100 and certification boxes; pick proof parameter
    0 < delta_* < delta_comp = 10^-5 and independent auxiliary Iwaniec/localization parameter rho > 0;
    take limsup_{x->inf} first, then rho -> 0+.
  - Zero Wu (2004) Lemma 4.2 or Lemma 6.4 (H_{4/7}^{Wu}), zero fixed-n* switching, pure 3-step G_sw = G(z_2).
"""

import sys
import time
from fractions import Fraction

# Fixed-point integer scale S = 10^15: exact integer n represents exact rational n / S.
S = 10**15


def require(cond, msg):
    """Anti-`python -O` check."""
    if not cond:
        raise RuntimeError(f"CERTIFICATION FAILURE: {msg}")


def cdiv(a, b):
    """Exact ceiling division ceil(a / b) for integer b > 0."""
    require(b > 0, "cdiv denominator must be positive")
    return -((-a) // b)


def mul_lo(a, b):
    """Lower bound on (a/S)*(b/S) scaled by S (exact for all signs)."""
    return (a * b) // S


def mul_hi(a, b):
    """Upper bound on (a/S)*(b/S) scaled by S (exact for all signs)."""
    return cdiv(a * b, S)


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


def fmt_dec_trunc(val_s, digits=6):
    """Format exact integer val_s (representing val_s / S) truncated toward 0 (display only)."""
    sign = "-" if val_s < 0 else ""
    v = -val_s if val_s < 0 else val_s
    scale = 10**digits
    scaled = (v * scale) // S
    ip = scaled // scale
    fp = scaled % scale
    return f"{sign}{ip}.{fp:0{digits}d}"


def fmt_dec_up(val_s, digits=6):
    """Format exact conservative UPPER decimal bound on val_s / S without float."""
    require(val_s >= 0, "fmt_dec_up expects non-negative")
    scale = 10**digits
    scaled = cdiv(val_s * scale, S)
    ip = scaled // scale
    fp = scaled % scale
    return f"{ip}.{fp:0{digits}d}"


# =============================================================================
# 1. Exact log, exp, e^gamma, and (F, f, omega) Tables in Pure Exact Q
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
        # 1 <= num/den <= 2 => y = (num-den)/(num+den) in [0, 1/3]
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
        K = 22  # (1/3)^45 < 10^-21 << 1/S
        for k in range(K):
            d_tot = p_den * (2 * k + 1)
            lo += (p_num * S) // d_tot
            hi += cdiv(p_num * S, d_tot)
            p_num *= yn2
            p_den *= yd2
        # Geometric tail upper bound: sum_{k>=K} <= term_K / (1 - y^2)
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
        # Since x/S <= 2 and K = 30: 1/(1 - x/(K*S)) <= 1/(1 - 2/30) = 15/14 < 2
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
    # -1/(2N) + 1/(12 N^2) - 1/(120 N^4) = (-60 N^3 + 10 N^2 - 1) / (120 N^4)
    # Remainder R satisfies 0 < R < B_6 / (6 * N^6) = 1 / (252 * N^6)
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
    """Exact-Q 2nd-order trapezoidal tables for F(s), f(s) on [1, 14] and omega(u) on [1, 4]."""

    def __init__(self, eg_lo, eg_hi, M=1000, S_MAX=14):
        self.eg_lo = eg_lo
        self.eg_hi = eg_hi
        self.M = M
        self.S_MAX = S_MAX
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

        # Exact initial intervals: F(s) = 2*eg/s on [1,3], f(s) = 2*eg*log(s-1)/s on [2,4]
        for k in range(M, 3 * M + 1):
            F_lo[k] = (2 * eg_lo * M) // k
            F_hi[k] = cdiv(2 * eg_hi * M, k)
        for k in range(2 * M + 1, 4 * M + 1):
            l_lo, l_hi = log_rat_bounds(k - M, M)
            f_lo[k] = (2 * mul_pos_lo(eg_lo, l_lo) * M) // k
            f_hi[k] = cdiv(2 * mul_pos_hi(eg_hi, l_hi) * M, k)

        def fill_deriv_F(j):
            # On (j/M, (j+1)/M): F'(u) = (f(u-1) - F(u))/u < 0, F''(u) = (f'(u-1) - 2*F'(u))/u
            f_min = f_lo[j - M] if j >= 3 * M else 0
            num = F_hi[j] - f_min
            require(num >= 0, "F_hi < f_lo")
            Fp_abs[j] = cdiv(num * M, j)
            fp_prev = fp_abs[j - M] if j >= 3 * M else 0
            Fpp_abs[j] = cdiv((fp_prev + 2 * Fp_abs[j]) * M, j)

        def fill_deriv_f(j):
            # On (j/M, (j+1)/M): f'(u) = (F(u-1) - f(u))/u > 0, f''(u) = (F'(u-1) - 2*f'(u))/u
            num = F_hi[j - M] - f_lo[j]
            require(num >= 0, "F_hi < f_lo in deriv_f")
            fp_abs[j] = cdiv(num * M, j)
            fpp_abs[j] = cdiv((Fp_abs[j - M] + 2 * fp_abs[j]) * M, j)

        for j in range(M, 3 * M):
            fill_deriv_F(j)
        for j in range(2 * M, 4 * M):
            fill_deriv_f(j)

        # Propagate via exact trapezoidal rule with |g''| bound:
        #   M * int_{k/M}^{(k+1)/M} g(t) dt = (g_a + g_b)/2 +/- M2 / (12 * M^2)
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

        # Build exact antiderivative tables:
        #   J(s) = int_0^s (1 - f(r)) dr  for s in [0, S_MAX]  (and J(s) = s for s <= 2!)
        #   K(s) = int_1^s F(r) dr        for s in [1, S_MAX]
        # On each cell [k/M, (k+1)/M]:
        #   1 - f is decreasing => (1 - f_hi[k+1])/M <= int <= (1 - f_lo[k])/M
        #   F is decreasing     => F_lo[k+1]/M       <= int <= F_hi[k]/M
        # Even sharper (exact trapezoidal with |g''| bound, same as above!):
        #   int_{k/M}^{(k+1)/M} g(t) dt = (g[k] + g[k+1])/(2*M) +/- M2/(12*M^3)
        J_lo = [0] * (N_GRID + 1)
        J_hi = [0] * (N_GRID + 1)
        for k in range(0, 2 * M + 1):
            v_lo = (k * S) // M
            v_hi = cdiv(k * S, M)
            J_lo[k] = v_lo
            J_hi[k] = v_hi
        M3_12 = 12 * M * M * M
        for k in range(2 * M, N_GRID):
            # g(r) = 1 - f(r), |g''| = |f''| <= fpp_abs[k]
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

        K_lo = [0] * (N_GRID + 1)
        K_hi = [0] * (N_GRID + 1)
        for k in range(M, N_GRID):
            err_K = cdiv(Fpp_abs[k], M3_12)
            d_lo = (F_lo[k] + F_lo[k + 1]) // (2 * M) - err_K
            d_hi = cdiv(F_hi[k] + F_hi[k + 1], 2 * M) + err_K
            if d_lo < S // M:
                d_lo = S // M  # Since F(r) > 1 everywhere on [1, inf)
            K_lo[k + 1] = K_lo[k] + d_lo
            K_hi[k + 1] = K_hi[k] + d_hi
            require(K_lo[k + 1] <= K_hi[k + 1], f"K bracket invalid at k={k+1}")

        self.J_lo = J_lo
        self.J_hi = J_hi
        self.K_lo = K_lo
        self.K_hi = K_hi

        # Build exact omega(u) table on [1, 4] via U(u) = u * omega(u) (non-decreasing: constant on [1,2], strictly increasing on [2,4]!)
        # For u in [1, 2]: U(u) = 1.
        # For u in [2, 3]: U(u) = 1 + log(u - 1).
        # For u in [3, 4]: U'(u) = omega(u - 1) = (1 + log(u - 2)) / (u - 1) > 0.
        # On each cell [k/M, (k+1)/M] subset [1, 4], omega(u) = U(u)/u satisfies:
        #   U_lo[k] / ((k+1)/M) <= omega(u) <= U_hi[k+1] / (k/M)  (NO monotonicity of omega assumed!)
        U_MAX = 4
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
        # Cell upper/lower bounds on omega on [2, 3] for integrating U on [3, 4]
        om_cell_lo = [0] * NW
        om_cell_hi = [0] * NW
        for k in range(M, 3 * M):
            om_cell_lo[k] = (U_lo[k] * M) // (k + 1)
            om_cell_hi[k] = cdiv(U_hi[k + 1] * M, k)
        for k in range(3 * M, NW):
            # U((k+1)/M) - U(k/M) = int_{k/M}^{(k+1)/M} omega(t - 1) dt
            # Bounded rigorously by cell min/max of omega on [(k-M)/M, (k+1-M)/M]:
            U_lo[k + 1] = U_lo[k] + om_cell_lo[k - M] // M
            U_hi[k + 1] = U_hi[k] + cdiv(om_cell_hi[k - M], M)
            om_cell_lo[k] = (U_lo[k] * M) // (k + 1)
            om_cell_hi[k] = cdiv(U_hi[k + 1] * M, k)
            require(0 < om_cell_lo[k] <= om_cell_hi[k] <= S, f"omega invalid at k={k}")
        self.om_cell_lo = om_cell_lo
        self.om_cell_hi = om_cell_hi
        self.NW = NW

    def F_upper(self, s_num, s_den):
        """Rigorous upper bound on F(s_num / s_den) (scaled by S). Since F is decreasing, use floor grid index."""
        require(s_den > 0 and s_num >= s_den, f"F_upper requires s >= 1, got {s_num}/{s_den}")
        if s_num <= 3 * s_den:
            return cdiv(2 * self.eg_hi * s_den, s_num)
        idx = (s_num * self.M) // s_den
        if idx >= self.N_GRID:
            return self.F_hi[self.N_GRID]
        return self.F_hi[idx]

    def F_lower(self, s_num, s_den):
        """Rigorous lower bound on F(s_num / s_den) (scaled by S). Since F is decreasing, use ceil grid index."""
        require(s_den > 0 and s_num >= s_den, f"F_lower requires s >= 1, got {s_num}/{s_den}")
        if s_num <= 3 * s_den:
            return (2 * self.eg_lo * s_den) // s_num
        idx = cdiv(s_num * self.M, s_den)
        if idx >= self.N_GRID:
            return S  # F(s) > 1 for all s >= 1
        return self.F_lo[idx]

    def f_lower(self, s_num, s_den):
        """Rigorous lower bound on f(s_num / s_den) (scaled by S). Since f is increasing, use floor grid index."""
        require(s_den > 0, "f_lower s_den <= 0")
        if s_num <= 2 * s_den:
            return 0
        idx = (s_num * self.M) // s_den
        if idx >= self.N_GRID:
            return self.f_lo[self.N_GRID]
        return self.f_lo[idx]

    def J_bounds(self, s_num, s_den):
        """Exact [J_lo, J_hi] (scaled by S) for J(s) = int_0^s (1 - f(r)) dr for ANY rational s = s_num/s_den."""
        require(s_den > 0, "J_bounds s_den <= 0")
        if s_num <= 2 * s_den:
            # 1 - f(r) = 1 for all r <= 2 => J(s) = s identically!
            return (s_num * S) // s_den, cdiv(s_num * S, s_den)
        if s_num >= self.S_MAX * s_den:
            # For r >= S_MAX: 0 <= 1 - f(r) <= 1 - f_lo[N_GRID]
            rem_hi = cdiv((s_num - self.S_MAX * s_den) * (S - self.f_lo[self.N_GRID]), s_den)
            return self.J_lo[self.N_GRID], self.J_hi[self.N_GRID] + rem_hi
        # Inside [2, S_MAX]: s = k/M + alpha, 0 <= alpha < 1/M; 1 - f is decreasing!
        k = (s_num * self.M) // s_den
        alpha_num = s_num * self.M - k * s_den  # alpha = alpha_num / (M * s_den)
        alpha_den = self.M * s_den
        # J(s) = J(k/M) + int_{k/M}^s (1-f(r)) dr in [J_lo[k] + alpha*(1-f_hi[k+1]), J_hi[k] + alpha*(1-f_lo[k])]
        lo = self.J_lo[k] + (alpha_num * (S - self.f_hi[k + 1])) // alpha_den
        hi = self.J_hi[k] + cdiv(alpha_num * (S - self.f_lo[k]), alpha_den)
        return lo, hi

    def K_bounds(self, s_num, s_den):
        """Exact [K_lo, K_hi] (scaled by S) for K(s) = int_1^s F(r) dr for rational s = s_num/s_den >= 1."""
        require(s_den > 0 and s_num >= s_den, f"K_bounds requires s >= 1, got {s_num}/{s_den}")
        if s_num >= self.S_MAX * s_den:
            # For r >= S_MAX: 1 < F(r) <= F_hi[N_GRID]
            rem_num = s_num - self.S_MAX * s_den
            lo = self.K_lo[self.N_GRID] + (rem_num * S) // s_den
            hi = self.K_hi[self.N_GRID] + cdiv(rem_num * self.F_hi[self.N_GRID], s_den)
            return lo, hi
        k = (s_num * self.M) // s_den
        alpha_num = s_num * self.M - k * s_den
        alpha_den = self.M * s_den
        # F is decreasing => F_lo[k+1] <= F(r) <= F_hi[k] on [k/M, (k+1)/M]
        lo = self.K_lo[k] + (alpha_num * self.F_lo[k + 1]) // alpha_den
        hi = self.K_hi[k] + cdiv(alpha_num * self.F_hi[k], alpha_den)
        return lo, hi

    def omega_upper_interval(self, a_num, a_den, b_num, b_den):
        """Rigorous upper bound on sup_{u in [a, b]} omega(u) for 1 <= a <= b <= 4."""
        require(a_den > 0 and b_den > 0, "omega_upper_interval den")
        require(a_num >= a_den and b_num <= 4 * b_den, f"omega range [{a_num}/{a_den}, {b_num}/{b_den}]")
        require(a_num * b_den <= b_num * a_den, "omega a > b")
        k0 = (a_num * self.M) // a_den
        if k0 < self.M:
            k0 = self.M
        if k0 >= self.NW:
            k0 = self.NW - 1
        k1 = cdiv(b_num * self.M, b_den) - 1
        if k1 >= self.NW:
            k1 = self.NW - 1
        if k1 < k0:
            k1 = k0
        best = 0
        for k in range(k0, k1 + 1):
            v = self.om_cell_hi[k]
            if v > best:
                best = v
        require(best > 0, "omega_upper_interval returned 0")
        return best


# =============================================================================
# 2. Exact Box-Uniform Distribution Levels th3_box and th4_box (Integer Scaled)
# =============================================================================

# All exponent coordinates (t, u, v, w) are exact integers divided by Q_EXP = 10^6!
Q = 10**6  # 1 unit = 10^-6


def th1_val(s):
    """Exact min((Q + s)/2, (2Q - 3s)/2) scaled by Q (using floor for conservative lower bound)."""
    a = (Q + s) // 2
    b = (2 * Q - 3 * s) // 2
    return a if a < b else b


def th1_box_min(s_lo, s_hi):
    """Since th1 is concave, its exact minimum on [s_lo, s_hi] is achieved at an endpoint."""
    v1 = th1_val(s_lo)
    v2 = th1_val(s_hi)
    return v1 if v1 < v2 else v2


def psi_box(a_lo, b_hi, m2):
    """Box-uniform psi(A, B) with strict 2*delta margin: returns a_lo if a_lo >= b_hi + m2 else 0."""
    return a_lo if a_lo >= b_hi + m2 else 0


def w_box(t1_hi, t2_hi, t3_hi, m2):
    """Box-uniform lower bound on Pascadi's w(t1, t2, t3) with 2*delta margins."""
    a1 = (5 * Q - 3 * t3_hi) // 8
    a2 = Q - 2 * t2_hi - m2
    a_lo = a1 if a1 < a2 else a2
    b_hi = cdiv(Q + t1_hi, 2)
    return psi_box(a_lo, b_hi, m2)


def th3_box_witness(t0, t1, u0, u1, v0, v1, m2, eps_loss):
    """
    Returns box-uniform admissible distribution level D3_eff (scaled by Q) valid for ALL
    (t, u, v) in [t0, t1] x [u0, u1] x [v0, v1], ALREADY subtracting eps_loss = 10*delta,
    AND explicitly checking the well-factorable prefix inequalities:
      2*t1 <= D3_eff  and  t1 + 2*u1 <= D3_eff  (and t1 <= Q/4 - m2).
    Note: t + u + 2*v < D3_eff holds at each contributing point where f(s_3) > 0 (since t+u+3v < D3_eff);
    whole-cell admissibility tb + ub + 3*vb <= D3_eff is enforced separately on every selected Delta_4 box.
    """
    require(t1 <= Q // 4 - m2, f"t1={t1} too close to 1/4")
    # Pascadi Prop. 5.9 / (5.8) 8 branches (every branch <= 5/8 = 625000):
    b_t = th1_box_min(t0, t1)
    b_u = th1_box_min(u0, u1)
    b_tu = th1_box_min(t0 + u0, t1 + u1)
    b_tuv = th1_box_min(t0 + u0 + v0, t1 + u1 + v1)
    b_w1 = w_box(t1, u1, v1, m2)
    b_w2 = w_box(u1, t1, v1, m2)
    b_tv = psi_box(th1_box_min(t0 + v0, t1 + v1), t1 + 2 * u1 + v1, m2)
    b_uv = psi_box(th1_box_min(u0 + v0, u1 + v1), 2 * t1 + u1 + v1, m2)

    theta_wit = max(b_t, b_u, b_tu, b_tuv, b_w1, b_w2, b_tv, b_uv)
    if theta_wit > (5 * Q) // 8:
        theta_wit = (5 * Q) // 8
    require(Q // 2 <= theta_wit <= (5 * Q) // 8, f"theta_wit out of [1/2, 5/8]: {theta_wit}")
    D3_eff = theta_wit - eps_loss
    # Enforce well-factorable prefix inequalities on the explicit pair (p_1, p_2):
    require(2 * t1 <= D3_eff and t1 + 2 * u1 <= D3_eff,
            f"Prefix failure on box t=[{t0},{t1}], u=[{u0},{u1}], D3={D3_eff}")
    return D3_eff


def th4_box_witness(t0, t1, u0, u1, v0, v1, w0, w1, D3_eff, m2, eps_loss):
    """
    Returns box-uniform admissible 4-prime distribution level D4_eff >= D3_eff (scaled by Q)
    valid on [t0, t1] x [u0, u1] x [v0, v1] x [w0, w1], checking all 16 new branches of
    extended Pascadi Lemma 5.8 + Prop. 5.9 with explicit 2*delta margins and eps_loss = 10*delta.
    """
    # Branch A (8 direct subsets S subset {1,2,3,4} containing 4):
    c_1234 = th1_box_min(t0 + u0 + v0 + w0, t1 + u1 + v1 + w1)
    c_124 = psi_box(th1_box_min(t0 + u0 + w0, t1 + u1 + w1), t1 + u1 + 2 * v1 + w1, m2)
    c_134 = psi_box(th1_box_min(t0 + v0 + w0, t1 + v1 + w1), t1 + 2 * u1 + v1 + w1, m2)
    c_234 = psi_box(th1_box_min(u0 + v0 + w0, u1 + v1 + w1), 2 * t1 + u1 + v1 + w1, m2)
    c_14 = psi_box(th1_box_min(t0 + w0, t1 + w1), t1 + w1 + max(2 * u1, u1 + 2 * v1), m2)
    c_24 = psi_box(th1_box_min(u0 + w0, u1 + w1), u1 + w1 + max(2 * t1, t1 + 2 * v1), m2)
    c_34 = psi_box(th1_box_min(v0 + w0, v1 + w1), v1 + w1 + max(2 * t1, t1 + 2 * u1), m2)
    c_4 = psi_box(th1_box_min(w0, w1), w1 + max(2 * t1, t1 + 2 * u1, t1 + u1 + 2 * v1), m2)

    # Branch B (8 Lemma 5.8 peelings starting at p_4 = w <= u - v <=> theta <= (5 - 3*w)/8):
    lim = (5 * Q - 3 * w1) // 8
    p_123 = psi_box(lim, cdiv(Q + t1 + u1 + v1, 2), m2)
    p_12 = psi_box(min(lim, Q - 2 * v1 - m2), cdiv(Q + t1 + u1, 2), m2)
    p_13 = psi_box(min(lim, Q - 2 * u1 - m2), cdiv(Q + t1 + v1, 2), m2)
    p_23 = psi_box(min(lim, Q - 2 * t1 - m2), cdiv(Q + u1 + v1, 2), m2)
    p_1 = psi_box(min(lim, Q - max(2 * u1, u1 + 2 * v1) - m2), cdiv(Q + t1, 2), m2)
    p_2 = psi_box(min(lim, Q - max(2 * t1, t1 + 2 * v1) - m2), cdiv(Q + u1, 2), m2)
    p_3 = psi_box(min(lim, Q - max(2 * t1, t1 + 2 * u1) - m2), cdiv(Q + v1, 2), m2)
    # S = empty requires theta >= 1/2 (checked via psi_box against Q/2)
    p_0 = psi_box(min(lim, Q - max(2 * t1, t1 + 2 * u1, t1 + u1 + 2 * v1) - m2), Q // 2, m2)

    best_wit = max(
        c_1234, c_124, c_134, c_234, c_14, c_24, c_34, c_4,
        p_123, p_12, p_13, p_23, p_1, p_2, p_3, p_0
    )
    if best_wit < Q // 2:
        return D3_eff
    if best_wit > (5 * Q) // 8:
        best_wit = (5 * Q) // 8
    D4_eff = best_wit - eps_loss
    if D4_eff < D3_eff:
        return D3_eff
    return D4_eff


# =============================================================================
# 3. Exact Integer Weighted-Sieve Inequality Verifier (27 Terms, Zero Floats)
# =============================================================================

SW3_TERMS = [
    ((0, 0, 3), 1), ((0, 1, 2), 1), ((0, 1, 3), 1), ((0, 2, 2), 1),
    ((0, 2, 3), 1), ((0, 3, 3), 1), ((1, 1, 1), 1), ((1, 1, 2), 2),
    ((1, 1, 3), 1), ((1, 2, 2), 2), ((1, 2, 3), 1), ((2, 2, 2), 1),
]
SW4_TERMS = [
    ((1, 3, 3, 3), 1), ((2, 2, 2, 2), 1), ((2, 2, 2, 3), 1), ((2, 2, 3, 3), 1),
]


def count_switched_k(r, sig):
    k = len(sig)
    seq = []
    for j, cnt in enumerate(r):
        seq.extend([j] * cnt)
    if len(seq) < k or tuple(seq[:k - 1]) != sig[:k - 1]:
        return 0
    last = sig[k - 1]
    return sum(1 for x in seq[k - 1:] if x == last)


def verify_integer_weighted_sieve(zs_num, den):
    """Verify the 27-term integer inequality on EVERY feasible tuple r in Z_{>=0}^4 with sum r_j z_j <= 1."""
    z0, z1, z2, z3, z4 = zs_num
    require(0 < z0 < z1 < z2 < z3 < z4 < den, "cutoffs not strictly ordered")
    all_sw = SW3_TERMS + SW4_TERMS
    n_tuples = 0
    min_slack_pos = None
    for r0 in range(den // z0 + 1):
        rem0 = den - r0 * z0
        for r1 in range(rem0 // z1 + 1):
            rem1 = rem0 - r1 * z1
            for r2 in range(rem1 // z2 + 1):
                rem2 = rem1 - r2 * z2
                for r3 in range(rem2 // z3 + 1):
                    n_tuples += 1
                    r = (r0, r1, r2, r3)
                    # RHS pointwise weight on squarefree n with P^-(n) >= x^{z_0}:
                    w = 3 + (2 if r0 == 0 else 0)
                    w -= 2 * r0 + 2 * r1 + (r1 if r0 == 0 else 0) + 2 * r2 + r3
                    w += (r0 * (r0 - 1)) // 2 + r0 * r1 + r0 * r2 + (r1 * (r1 - 1)) // 2
                    for sig, mult in all_sw:
                        w += mult * count_switched_k(r, sig)
                    req = 5 if r == (0, 0, 0, 0) else 0
                    require(w >= req, f"Weighted sieve inequality FAILED at r={r}: w={w} < {req}")
                    if r != (0, 0, 0, 0):
                        if min_slack_pos is None or w < min_slack_pos:
                            min_slack_pos = w
    # Also check strict gap above budget=den: next tuple with cost > den has cost >= den + 1,
    # and check first negative weight occurs well above den (so x+2 endpoint is harmless!)
    min_fail_cost = None
    for r0 in range(9):
        for r1 in range(8):
            for r2 in range(7):
                for r3 in range(7):
                    r = (r0, r1, r2, r3)
                    cost = r0 * z0 + r1 * z1 + r2 * z2 + r3 * z3
                    if cost <= den:
                        continue
                    w = 3 + (2 if r0 == 0 else 0)
                    w -= 2 * r0 + 2 * r1 + (r1 if r0 == 0 else 0) + 2 * r2 + r3
                    w += (r0 * (r0 - 1)) // 2 + r0 * r1 + r0 * r2 + (r1 * (r1 - 1)) // 2
                    for sig, mult in all_sw:
                        w += mult * count_switched_k(r, sig)
                    if w < 0:
                        if min_fail_cost is None or cost < min_fail_cost:
                            min_fail_cost = cost
    require(min_fail_cost is not None and min_fail_cost > den + 100,
            f"First failing tuple too close to budget: {min_fail_cost}/{den}")
    return n_tuples, min_fail_cost


# =============================================================================
# 4. Exact Grid Construction and Monotone Box Integrators
# =============================================================================

def make_subgrid(knots, counts):
    """Build exact sorted integer grid (scaled by Q) subdividing each [knots[i], knots[i+1]] into counts[i] steps."""
    pts = [knots[0]]
    for i in range(len(knots) - 1):
        a = knots[i]
        b = knots[i + 1]
        n = counts[i]
        require(b > a and n >= 1, "Invalid subgrid spec")
        for k in range(1, n + 1):
            p = a + ((b - a) * k) // n
            require(p > pts[-1], "Duplicate grid point")
            pts.append(p)
        require(pts[-1] == b, "Grid endpoint mismatch")
    return pts


def geom_log_hi(a, b):
    """Exact upper bound on log(b / a) (scaled by S)."""
    return log_rat_bounds(b, a)[1]


def geom_log_lo(a, b):
    """Exact lower bound on log(b / a) (scaled by S)."""
    return log_rat_bounds(b, a)[0]


def geom_inv_hi(a, b):
    """Exact upper bound on (1/(a/Q) - 1/(b/Q)) = Q*(b - a)/(a*b) (scaled by S)."""
    require(0 < a < b, "geom_inv_hi")
    return cdiv(Q * (b - a) * S, a * b)


def geom_inv_lo(a, b):
    """Exact lower bound on (1/(a/Q) - 1/(b/Q)) = Q*(b - a)/(a*b) (scaled by S)."""
    require(0 < a < b, "geom_inv_lo")
    return (Q * (b - a) * S) // (a * b)


def certify_all(grid_scale=2):
    t_start = time.time()
    print("=" * 76)
    print("EXACT-Q CERTIFICATION: TWIN PRIME SIEVE UPPER-BOUND EXPRESSION (< 3.20254)")
    print("=" * 76)

    # Cutoffs: z_0=0.135, z_1=0.170, z_2=0.199, z_3=0.249, z_4=0.270 (exact rationals / 1000)
    DEN = 1000
    ZS_NUM = [135, 170, 199, 249, 270]
    z0, z1, z2, z3, z4 = [z * (Q // DEN) for z in ZS_NUM]
    eta = Q // 100          # 0.010000 (fixed physical cutoff)
    delta_comp = Q // 100000  # 0.000010 (computational margin dominating proof parameter 0 < delta_* < delta_comp)
    m2 = 2 * delta_comp       # 0.000020
    eps_loss = 10 * delta_comp  # 0.000100 (1e-4)

    # Step 1: Verify exact integer weighted-sieve inequality
    n_tup, min_fail = verify_integer_weighted_sieve(ZS_NUM, DEN)
    print(f"[1] 27-term exact Z weighted-sieve inequality: PASS "
          f"({n_tup} feasible tuples, 0 failures; first neg weight at {min_fail}/{DEN})")

    # Step 2: Verify global prefix margins across ALL non-switched domains
    # (a) z_2 < 1/5: for all u <= t <= z_2, th1(t) - (t+2u) >= (1 - 5*z_2)/2
    margin_z2 = (Q - 5 * z2) // 2
    require(margin_z2 >= 20 * eps_loss, f"z_2 prefix margin too small: {margin_z2}")
    # (b) z_3 < 1/4: 1/4 - z_3 >= 10*eps_loss
    require(Q // 4 - z3 >= 10 * eps_loss, "z_3 too close to 1/4")
    # (c) c_02 (t in [z2, z3], u in [z0, z1]): (1 - z3)/2 - 2*z1 >= 100*eps_loss
    margin_c02 = (Q - z3) // 2 - 2 * z1
    require(margin_c02 >= 100 * eps_loss, "c_02 prefix margin too small")
    # (d) b_3 (t in [z3, z4], u <= z0): th1(z4) - z4 - 2*z0 >= 100*eps_loss
    margin_b3 = th1_val(z4) - z4 - 2 * z0
    require(margin_b3 >= 100 * eps_loss, "b_3 prefix margin too small")
    print(f"[2] Global well-factorable prefix margins: PASS "
          f"(z2 margin={Fraction(margin_z2, Q)}, c02={Fraction(margin_c02, Q)}, "
          f"b3={Fraction(margin_b3, Q)}; eps={Fraction(eps_loss, Q)})")

    # Step 3: Certify e^gamma and exact-Q (F, f, omega) tables
    g_lo, g_hi, eg_lo, eg_hi = compute_egamma()
    tbl = SieveTables(eg_lo, eg_hi, M=1000, S_MAX=14)
    # Self-test endpoint of omega_upper_interval (regression guard for Codex Minor #1)
    require(tbl.omega_upper_interval(4, 1, 4, 1) > S // 2, "omega endpoint self-test failed")
    F14_err = tbl.F_hi[tbl.N_GRID] - S
    f14_err = S - tbl.f_lo[tbl.N_GRID]
    print(f"[3] Exact-Q tables built in {time.time() - t_start:.2f}s: "
          f"e^gamma in [{fmt_dec_trunc(eg_lo, 9)}, {fmt_dec_up(eg_hi, 9)}], "
          f"F(14)-1 <= {fmt_dec_up(F14_err, 9)}, 1-f(14) <= {fmt_dec_up(f14_err, 9)}")

    # Step 4: Verify all boundary arguments in b0, b1, b2 exceed S_MAX = 14!
    # b0 (k=0) and b1 (k=1) only need level D = 1/2 - eps_loss (2-factor greedy d_2 = 1 in Prop. 4.4 / B-V)!
    D0_eff = Q // 2 - eps_loss
    require(D0_eff >= 14 * eta, "b0 argument < 14")
    # b1: min_{t <= z4} (1/2 - eps_loss - t) / eta = (0.5 - 0.0001 - 0.270) / 0.01 = 22.99 > 14
    min_b1_num = Q // 2 - eps_loss - z4
    require(min_b1_num >= 14 * eta, "b1 argument < 14")
    # b2 (k=2): only needs level th1(t_1) - eps_loss (Pascadi Prop. 5.5(a) + Prop. 4.4, valid for all m >= 1)!
    #   - on u <= t <= z2: th1(t) - t - u >= (1 - 3*z2)/2 = 0.2015 => s >= 20.14 > 14
    #   - on t <= z3, u <= z1 (c02): (1 - z3 - 2*z1)/2 = 0.2055 => s >= 20.54 > 14
    min_b2_num = min((Q - 3 * z2) // 2 - eps_loss, (Q - z3 - 2 * z1) // 2 - eps_loss)
    require(min_b2_num >= 14 * eta, "b2 argument < 14")

    # Upper bounds on all tiny boundary terms (scaled by S):
    # b0_hi <= F14_err / eta_rat = 100 * F14_err
    inv_eta = Q // eta  # exact integer 100
    b0_hi = inv_eta * F14_err

    def b1_bound_hi(a, b):
        return inv_eta * mul_pos_hi(f14_err, geom_log_hi(a, b))

    def b2_diag_hi(a, b):
        # int_a^b int_a^t du dt / (t u) = (1/2) * (log(b/a))^2
        lg = geom_log_hi(a, b)
        return inv_eta * mul_pos_hi(F14_err, cdiv(mul_pos_hi(lg, lg), 2))

    def b2_rect_hi(ta, tb, ua, ub):
        return inv_eta * mul_pos_hi(F14_err, mul_pos_hi(geom_log_hi(ta, tb), geom_log_hi(ua, ub)))

    # Step 5: Closed-form elementary leading terms + b0/b1/b2 for the 5-scaled sum:
    #   5*C_5 = 3*a0 + 2*a1 + 2*b0_z0 + 2*b1_z0 + b1_z1 + 2*b2_z0 + b3_z0
    #           + c00 + c01 + c02 + c11 + G_sw * (sum W_3 + sum W_4)
    # Elementary constant part (exact rational / log):
    #   a0: +1/z0,  a1: +1/z1
    #   b0_z0: -log(z1/z0)/z0,  b1_z0: -log(z2/z1)/z0,  b1_z1: -log(z2/z1)/z1
    #   b2_z0: -log(z3/z2)/z0,  b3_z0: -log(z4/z3)/z0
    #   c00: +(1/2)*(log(z1/z0))^2 / z0
    #   c01: +log(z2/z1)*log(z1/z0) / z0
    #   c02: +log(z3/z2)*log(z1/z0) / z0
    #   c11: +(1/2)*(log(z2/z1))^2 / z0
    l01_lo, l01_hi = log_rat_bounds(z1, z0)
    l12_lo, l12_hi = log_rat_bounds(z2, z1)
    l23_lo, l23_hi = log_rat_bounds(z3, z2)
    l34_lo, l34_hi = log_rat_bounds(z4, z3)

    inv_z0_hi = cdiv(Q * S, z0)
    inv_z0_lo = (Q * S) // z0
    inv_z1_hi = cdiv(Q * S, z1)
    inv_z1_lo = (Q * S) // z1

    elem_hi = 0
    elem_hi += 3 * inv_z0_hi
    elem_hi += 2 * inv_z1_hi
    elem_hi -= 2 * mul_pos_lo(l01_lo, inv_z0_lo)  # 2 * b0_z0
    elem_hi -= 2 * mul_pos_lo(l12_lo, inv_z0_lo)  # 2 * b1_z0
    elem_hi -= 1 * mul_pos_lo(l12_lo, inv_z1_lo)  # 1 * b1_z1
    elem_hi -= 2 * mul_pos_lo(l23_lo, inv_z0_lo)  # 2 * b2_z0
    elem_hi -= 1 * mul_pos_lo(l34_lo, inv_z0_lo)  # 1 * b3_z0
    elem_hi += mul_pos_hi(cdiv(mul_pos_hi(l01_hi, l01_hi), 2), inv_z0_hi)  # c00
    elem_hi += mul_pos_hi(mul_pos_hi(l12_hi, l01_hi), inv_z0_hi)           # c01
    elem_hi += mul_pos_hi(mul_pos_hi(l23_hi, l01_hi), inv_z0_hi)           # c02
    elem_hi += mul_pos_hi(cdiv(mul_pos_hi(l12_hi, l12_hi), 2), inv_z0_hi)  # c11

    # Boundary terms b0, b1, b2 across all 11 non-switched terms:
    bnd_hi = (
        3 * (b0_hi + b1_bound_hi(eta, z0) + b2_diag_hi(eta, z0))
        + 2 * (b0_hi + b1_bound_hi(eta, z1) + b2_diag_hi(eta, z1))
        + 2 * (b1_bound_hi(z0, z1) + b2_rect_hi(z0, z1, eta, z0))
        + 2 * (b1_bound_hi(z1, z2) + b2_rect_hi(z1, z2, eta, z0))
        + 1 * (b1_bound_hi(z1, z2) + b2_rect_hi(z1, z2, eta, z1))
        + 2 * (b1_bound_hi(z2, z3) + b2_rect_hi(z2, z3, eta, z0))
        + 1 * b1_bound_hi(z3, z4)  # b3_z0 is 2-step (no b2)
        + b2_diag_hi(z0, z1)       # c00
        + b2_rect_hi(z1, z2, z0, z1)  # c01
        + b2_rect_hi(z2, z3, z0, z1)  # c02
        + b2_diag_hi(z1, z2)       # c11
    )

    # Step 6: 2D integral in b_3(z_0): int_{z3}^{z4} int_{eta}^{z0} (F((th1(t)-eps-t-u)/u)-1)/(t u^2) du dt
    # Analytic integration in u via K(s) - (s - 1) = int_1^s (F(r)-1) dr!
    # With L = th1_box_min(ta, tb) - eps_loss - tb:
    #   int_{eta}^{z0} (F(L/u - 1) - 1)/u^2 du = [(K(L/eta - 1) - K(L/z0 - 1)) - (L/eta - L/z0)] / L!
    t_b3 = make_subgrid([z3, z4], [48 * grid_scale])
    b3_t2_hi = 0
    for it in range(len(t_b3) - 1):
        ta, tb = t_b3[it], t_b3[it + 1]
        L = th1_box_min(ta, tb) - eps_loss - tb
        require(L >= 2 * z0, "b3 L < 2*z0")
        # s_hi = L/eta - 1 = (L - eta)/eta, s_lo = L/z0 - 1 = (L - z0)/z0
        _, K_hi_top = tbl.K_bounds(L - eta, eta)
        K_lo_bot, _ = tbl.K_bounds(L - z0, z0)
        # int_{s_lo}^{s_hi} (F(r) - 1) dr = (K(s_hi) - K(s_lo)) - (s_hi - s_lo)
        # where s_hi - s_lo = L*(1/eta - 1/z0) = L*(z0 - eta)/(eta*z0)
        ds_lo = (L * (z0 - eta) * S) // (eta * z0)
        int_s_hi = (K_hi_top - K_lo_bot) - ds_lo
        require(int_s_hi >= 0, "b3 int_s_hi negative")
        # Divide by (L / Q): int_u_hi = Q * int_s_hi / L
        int_u_hi = cdiv(Q * int_s_hi, L)
        b3_t2_hi += mul_pos_hi(geom_log_hi(ta, tb), int_u_hi)
    print(f"[4] Elementary const <= {fmt_dec_up(elem_hi, 6)}, tiny bnd <= {fmt_dec_up(bnd_hi, 7)}, b3_t2 <= {fmt_dec_up(b3_t2_hi, 6)}")

    # Step 7: Combined 3D t3 upper bound AND 4D Delta_4 lower bound with ANALYTIC v & w integration!
    # Also simultaneously compute G_sw = G(z_2) (pure 3-step, NO Delta_4!) on the SAME grid!
    def main_weight_cell(ta, tb, ua, ub, va, vb):
        """Exact non-negative integer weight of cell in the 5-scaled sum (for cells with ua < tb and va < ub)."""
        w = 0
        if tb <= z0:
            w += 3
        if tb <= z1:
            w += 2
        if z0 <= ta and tb <= z1 and ub <= z0:
            w += 2
        if z1 <= ta and tb <= z2 and ub <= z0:
            w += 2
        if z1 <= ta and tb <= z2 and ub <= z1:
            w += 1
        if z2 <= ta and tb <= z3 and ub <= z0:
            w += 2
        if z0 <= ta and tb <= z1 and z0 <= ua and ub <= z1 and vb <= z0:
            w += 1
        if z1 <= ta and tb <= z2 and z0 <= ua and ub <= z1 and vb <= z0:
            w += 1
        if z2 <= ta and tb <= z3 and z0 <= ua and ub <= z1 and vb <= z0:
            w += 1
        if z1 <= ta and tb <= z2 and z1 <= ua and ub <= z2 and vb <= z0:
            w += 1
        return w

    # Separate fine (t, u) grid and smart v-grid (since J(s) integrates v analytically, v only resolves th3!).
    # Both grids share exact knots [eta, z0, z1, z2, z3] so region membership is exact!
    tu_knots = [eta, 40000, 80000, z0, z1, z2, z3]
    tu_counts = [2, 6, 20, 18, 18, 28]
    if grid_scale > 1:
        tu_counts = [c * grid_scale for c in tu_counts]
    g_tu = make_subgrid(tu_knots, tu_counts)
    n_tu = len(g_tu) - 1

    # v-grid: coarse on [eta, 0.04], fine on [0.04, z2] to resolve th3 branch boundaries!
    v_knots = [eta, 40000, 80000, z0, z1, z2]
    v_counts = [2, 6, 16, 12, 12]
    if grid_scale > 1:
        v_counts = [c * grid_scale for c in v_counts]
    g_v = make_subgrid(v_knots, v_counts)
    n_v = len(g_v) - 1

    # w-grid for Delta_4 (K(s) integrates w analytically; moderate fixed resolution suffices!)
    w_knots = [eta, 40000, 80000, z0, z1, z2]
    w_scale = 2 if grid_scale >= 2 else 1
    w_counts = [2 * w_scale, 4 * w_scale, 6 * w_scale, 4 * w_scale, 3 * w_scale]
    g_w = make_subgrid(w_knots, w_counts)
    n_w = len(g_w) - 1

    log_hi_tu = [geom_log_hi(g_tu[i], g_tu[i + 1]) for i in range(n_tu)]
    log_lo_tu = [geom_log_lo(g_tu[i], g_tu[i + 1]) for i in range(n_tu)]
    inv_hi_tu = [geom_inv_hi(g_tu[i], g_tu[i + 1]) for i in range(n_tu)]
    inv_lo_tu = [geom_inv_lo(g_tu[i], g_tu[i + 1]) for i in range(n_tu)]
    log_lo_v = [geom_log_lo(g_v[i], g_v[i + 1]) for i in range(n_v)]

    t3_main_hi = 0
    d4_main_lo = 0
    t3_gsw_hi = 0
    n_boxes_3d = 0
    n_boxes_d4 = 0
    t_3d_start = time.time()

    for it in range(n_tu):
        ta, tb = g_tu[it], g_tu[it + 1]
        lt_hi = log_hi_tu[it]
        lt_lo = log_lo_tu[it]
        for iu in range(it + 1):  # u <= t
            ua, ub = g_tu[iu], g_tu[iu + 1]
            if iu < it:
                m_tu_hi = mul_pos_hi(lt_hi, log_hi_tu[iu])
                m_tu_lo = mul_pos_lo(lt_lo, log_lo_tu[iu])
            else:
                m_tu_hi = cdiv(mul_pos_hi(lt_hi, lt_hi), 2)
                m_tu_lo = 0

            for iv in range(n_v):
                va, vb = g_v[iv], g_v[iv + 1]
                if va >= ub:
                    break  # entirely outside v <= u
                vb_eff = ub if vb > ub else vb
                wm = main_weight_cell(ta, tb, ua, ub, va, vb_eff)
                in_gsw = (tb <= z2)
                if wm == 0 and not in_gsw:
                    continue

                n_boxes_3d += 1
                D3 = th3_box_witness(ta, tb, ua, ub, va, vb_eff, m2, eps_loss)
                L_lo = D3 - tb - ub
                require(L_lo > 0, "L_lo <= 0")

                if vb_eff <= ua:
                    # Strictly interior box (v <= u everywhere!): exact analytic v-integral via J(s)!
                    _, J_top_hi = tbl.J_bounds(L_lo - va, va)
                    J_bot_lo, _ = tbl.J_bounds(L_lo - vb_eff, vb_eff)
                    dJ_hi = J_top_hi - J_bot_lo
                    if dJ_hi < 0:
                        dJ_hi = 0
                    int_v_hi = cdiv(Q * dJ_hi, L_lo)
                    contrib_t3 = mul_pos_hi(m_tu_hi, int_v_hi)
                else:
                    # Straddling diagonal cell (va < ub and vb_eff > ua):
                    # Split [va, vb_eff] into interior [va, ua] (if va < ua) + diagonal triangle [max(va, ua), vb_eff] <= u!
                    contrib_t3 = 0
                    if va < ua:
                        _, J_top_hi = tbl.J_bounds(L_lo - va, va)
                        J_bot_lo, _ = tbl.J_bounds(L_lo - ua, ua)
                        dJ_hi = J_top_hi - J_bot_lo
                        if dJ_hi > 0:
                            contrib_t3 += mul_pos_hi(m_tu_hi, cdiv(Q * dJ_hi, L_lo))
                    v_tri_lo = ua if va < ua else va
                    # On {(u, v) : v_tri_lo <= v <= u <= ub, v <= vb_eff}:
                    # Bound 1 - f((L_lo - v)/v) <= 1 - f((L_lo - vb_eff)/vb_eff), and integrate exact triangle!
                    s_tri_num = L_lo - vb_eff
                    omf_tri = S if s_tri_num <= 2 * vb_eff else (S - tbl.f_lower(s_tri_num, vb_eff))
                    if iu < it:
                        # int_{v_tri_lo}^{ub} (1/u) * int_{v_tri_lo}^{min(u, vb_eff)} dv/v^2 du
                        # <= int_{v_tri_lo}^{ub} (1/u) * (1/v_tri_lo - 1/u) du  (exact when vb_eff == ub, upper bound if vb_eff < ub)
                        # Note: if vb_eff < ub, even sharper: exact integral =
                        #   (1/v_tri_lo)*log(ub/v_tri_lo) - (1/v_tri_lo - 1/vb_eff) - (1/vb_eff)*log(ub/vb_eff)!
                        # Wait: check derivative w.r.t. u:
                        #   for u in [v_tri_lo, vb_eff]: 1/v_tri_lo - 1/u -> int (1/u)(1/v_tri_lo - 1/u) du = (1/v_tri_lo)*log(vb_eff/v_tri_lo) - (1/v_tri_lo - 1/vb_eff)
                        #   for u in [vb_eff, ub]: 1/v_tri_lo - 1/vb_eff -> int (1/u)(1/v_tri_lo - 1/vb_eff) du = (1/v_tri_lo - 1/vb_eff)*log(ub/vb_eff)!
                        tri_uv = mul_pos_hi(cdiv(Q * S, v_tri_lo), geom_log_hi(v_tri_lo, vb_eff)) - geom_inv_lo(v_tri_lo, vb_eff)
                        if vb_eff < ub:
                            tri_uv += mul_pos_hi(geom_inv_hi(v_tri_lo, vb_eff), geom_log_hi(vb_eff, ub))
                        require(tri_uv >= 0, "tri_uv negative")
                        contrib_t3 += mul_pos_hi(omf_tri, mul_pos_hi(lt_hi, tri_uv))
                    else:
                        # 3-way diagonal cell v <= u <= t in [ta, tb]^3: bounded by m_tu_hi * geom_inv_hi(v_tri_lo, vb_eff)
                        contrib_t3 += mul_pos_hi(omf_tri, mul_pos_hi(m_tu_hi, geom_inv_hi(v_tri_lo, vb_eff)))
                if wm > 0:
                    t3_main_hi += wm * contrib_t3
                if in_gsw:
                    t3_gsw_hi += contrib_t3

                # Lower bound on Delta_4 (ONLY strictly interior boxes: iu < it AND vb <= ua AND tb+ub+3*vb <= D3):
                if wm > 0 and iu < it and vb <= ua and (tb + ub + 3 * vb <= D3):
                    L3_hi = D3 - ta - ua - va  # upper bound on D3 - t - u - v over the 3D box
                    local_d4_lo = 0
                    for iw in range(n_w):
                        wa, wb = g_w[iw], g_w[iw + 1]
                        if wa >= va:
                            break  # strictly inside w <= v!
                        wb_eff = va if wb > va else wb
                        D4 = th4_box_witness(ta, tb, ua, ub, va, vb, wa, wb_eff, D3, m2, eps_loss)
                        if D4 <= D3:
                            continue
                        n_boxes_d4 += 1
                        # Analytic w-integral lower bound via convexity of F & K(s) = int_1^s F(r) dr:
                        #   s3(t,u,v,w) <= L3_hi/w - 1,  s4 - s3 >= (D4 - D3)/wb_eff =: ds_lo
                        #   int_{wa}^{wb_eff} [F(s3) - F(s4)]/w^2 dw
                        #   >= (1/L3_hi) * [(K(s_top) - K(s_bot)) - (K(s_top + ds_lo) - K(s_bot + ds_lo))]
                        # where s_top = L3_hi/wa - 1, s_bot = L3_hi/wb_eff - 1 >= 1!
                        s_top_num, s_top_den = L3_hi - wa, wa
                        s_bot_num, s_bot_den = L3_hi - wb_eff, wb_eff
                        dD = D4 - D3
                        K_top_lo, _ = tbl.K_bounds(s_top_num, s_top_den)
                        _, K_bot_hi = tbl.K_bounds(s_bot_num, s_bot_den)
                        _, K_top_d_hi = tbl.K_bounds(s_top_num * wb_eff + dD * wa, wa * wb_eff)
                        K_bot_d_lo, _ = tbl.K_bounds(s_bot_num + dD, wb_eff)
                        diff_K_lo = (K_top_lo - K_bot_hi) - (K_top_d_hi - K_bot_d_lo)
                        if diff_K_lo > 0:
                            local_d4_lo += (Q * diff_K_lo) // L3_hi
                    if local_d4_lo > 0:
                        m_tuv_log_lo = mul_pos_lo(m_tu_lo, log_lo_v[iv])
                        d4_main_lo += wm * mul_pos_lo(local_d4_lo, m_tuv_log_lo)

    # Assemble exact upper bound on G_sw = G(z_2) (pure 3-step, NO Delta_4!):
    G_sw_hi = cdiv(Q * S, z2) + b0_hi + b1_bound_hi(eta, z2) + b2_diag_hi(eta, z2) + t3_gsw_hi
    print(f"[5] 3D/4D grid ({n_tu} tu x {n_v} v x {n_w} w, {n_boxes_3d} 3D boxes, {n_boxes_d4} D4 boxes) in {time.time()-t_3d_start:.2f}s:")
    print(f"      t3_main_hi <= {fmt_dec_up(t3_main_hi, 6)}, d4_main_lo >= {fmt_dec_trunc(d4_main_lo, 6)}, "
          f"G_sw_hi <= {fmt_dec_up(G_sw_hi, 6)}")

    # Step 8: Exact upper bounds on all 12 three-prime switched terms W_{abc}
    # and all 4 four-prime switched terms W_{1333}, W_{2222}, W_{2223}, W_{2233}!
    z_arr = [z0, z1, z2, z3, z4]
    n_sw = 10 * grid_scale
    sw3_I_hi = 0
    for (a, b, c), mult in SW3_TERMS:
        gt = make_subgrid([z_arr[a], z_arr[a + 1]], [n_sw])
        gu = make_subgrid([z_arr[b], z_arr[b + 1]], [n_sw])
        gv = make_subgrid([z_arr[c], z_arr[c + 1]], [n_sw])
        lt_arr = [geom_log_hi(gt[i], gt[i + 1]) for i in range(n_sw)]
        iu_arr = [geom_inv_hi(gu[i], gu[i + 1]) for i in range(n_sw)]
        lv_arr = [geom_log_hi(gv[i], gv[i + 1]) for i in range(n_sw)]
        term_hi = 0
        for it in range(n_sw):
            ta, tb = gt[it], gt[it + 1]
            for iu in range(n_sw):
                ua, ub = gu[iu], gu[iu + 1]
                if b == a and ub <= ta:
                    continue
                for iv in range(n_sw):
                    va, vb = gv[iv], gv[iv + 1]
                    if c == b and vb <= ua:
                        continue
                    # s = (1 - t - u - v) / u in [(Q - tb - ub - vb)/ub, (Q - ta - ua - va)/ua]
                    s_lo_num = Q - tb - ub - vb
                    s_hi_num = Q - ta - ua - va
                    require(s_lo_num >= ub, f"SW3 {(a,b,c)} s_lo < 1: {s_lo_num}/{ub}")
                    om_hi = tbl.omega_upper_interval(s_lo_num, ub, s_hi_num, ua)
                    # Geometric measure upper bound on box intersected with {t < u < v}
                    # Exact for non-diagonal boxes; conservative exact triangle/simplex for diagonal boxes:
                    if b == a and it == iu:
                        # {(t, u) in [ta, tb]^2 : t < u}: int_{ta}^{tb} (1/u^2)*log(u/ta) du <= (1/2)*(1/ta - 1/tb)*log(tb/ta)
                        # Wait: even cleaner & strictly exact: int_{ta}^{tb} (1/t)*(1/t - 1/tb) dt
                        #   <= log(tb/ta) * (1/ta - 1/tb)  (outer box bound, valid & tiny!)
                        # Even sharper exact: int_{ta}^{tb} (1/u^2)*log(u/ta) du = (1/ta - 1/tb) - (1/tb)*log(tb/ta)!
                        m_tu = iu_arr[iu] - mul_pos_lo((Q * S) // tb, geom_log_lo(ta, tb))
                        require(m_tu >= 0, "SW3 diag tu negative")
                    else:
                        m_tu = mul_pos_hi(lt_arr[it], iu_arr[iu])
                    if c == b and iu == iv and not (b == a and it == iu):
                        # {(u, v) in [ua, ub]^2 : u < v}: int_{ua}^{ub} (1/u^2)*log(ub/u) du = (1/ua)*log(ub/ua) - (1/ua - 1/ub)!
                        m_uv = mul_pos_hi(cdiv(Q * S, ua), lv_arr[iv]) - geom_inv_lo(ua, ub)
                        require(m_uv >= 0, "SW3 diag uv negative")
                        m_box = mul_pos_hi(lt_arr[it], m_uv)
                    else:
                        m_box = mul_pos_hi(m_tu, lv_arr[iv])
                    term_hi += mul_pos_hi(om_hi, m_box)
        sw3_I_hi += mult * term_hi

    # 4-prime switched terms:
    #   W_{2222}: 4*z3 = 0.996 < 1 excludes the leading m=1 surface (m=1 count <= x^{0.996} = o(x/log x));
    #             for m > 1, 4-simplex bound <= (1 - 5*z2)^4 / (48 * z2^5).
    #   W_{1333}, W_{2223}, W_{2233}: m > 1 impossible (verified below!); outward 3D box cover of m = 1 surface!
    sw4_I_hi = 0
    n_sw4 = 16 * grid_scale
    for (a, b, c, d), mult in SW4_TERMS:
        if (a, b, c, d) == (2, 2, 2, 2):
            require(4 * z3 < Q, "W_2222 leading m=1 surface not excluded")
            rem = Q - 5 * z2
            require(rem > 0, "W_2222 rem <= 0")
            # Exact rational upper bound: (rem/Q)^4 / (48 * (z2/Q)^5) = rem^4 * Q / (48 * z2^5)
            term_hi = cdiv((rem**4) * Q * S, 48 * (z2**5))
            sw4_I_hi += mult * term_hi
            continue
        # Verify m > 1 strictly impossible: z_a + z_b + 2*z_c + z_d > 1
        require(z_arr[a] + z_arr[b] + 2 * z_arr[c] + z_arr[d] > Q,
                f"W_{(a,b,c,d)} m > 1 not excluded!")
        gt = make_subgrid([z_arr[a], z_arr[a + 1]], [n_sw4])
        gu = make_subgrid([z_arr[b], z_arr[b + 1]], [n_sw4])
        gv = make_subgrid([z_arr[c], z_arr[c + 1]], [n_sw4])
        lt_arr = [geom_log_hi(gt[i], gt[i + 1]) for i in range(n_sw4)]
        lu_arr = [geom_log_hi(gu[i], gu[i + 1]) for i in range(n_sw4)]
        lv_arr = [geom_log_hi(gv[i], gv[i + 1]) for i in range(n_sw4)]
        zd_lo, zd_hi = z_arr[d], z_arr[d + 1]
        term_hi = 0
        for it in range(n_sw4):
            ta, tb = gt[it], gt[it + 1]
            for iu in range(n_sw4):
                ua, ub = gu[iu], gu[iu + 1]
                if b == a and ub <= ta:
                    continue
                for iv in range(n_sw4):
                    va, vb = gv[iv], gv[iv + 1]
                    if c == b and vb <= ua:
                        continue
                    # h = 1 - t - u - v in [Q - tb - ub - vb, Q - ta - ua - va]
                    h_lo = Q - tb - ub - vb
                    h_hi = Q - ta - ua - va
                    # Surface requires max(v, z_d) <= h <= z_{d+1}
                    if h_hi < max(va, zd_lo) or h_lo > zd_hi:
                        continue
                    # Conservative lower bound on h on the intersection: max(h_lo, va, zd_lo)
                    h_eff_lo = max(h_lo, va, zd_lo)
                    require(h_eff_lo > 0, "h_eff_lo <= 0")
                    inv_h_hi = cdiv(Q * S, h_eff_lo)
                    m_box = mul_pos_hi(mul_pos_hi(lt_arr[it], lu_arr[iu]), lv_arr[iv])
                    # Note: on diagonal cells (a==b or b==c), full box is a valid conservative upper bound!
                    term_hi += mul_pos_hi(inv_h_hi, m_box)
        sw4_I_hi += mult * term_hi

    sw_tot_hi = mul_pos_hi(G_sw_hi, sw3_I_hi + sw4_I_hi)
    print(f"[6] Switched sums: sw3_I_hi={fmt_dec_up(sw3_I_hi, 6)}, sw4_I_hi={fmt_dec_up(sw4_I_hi, 6)}, "
          f"G_sw*(sw3+sw4)={fmt_dec_up(sw_tot_hi, 6)}")

    # Step 9: Assemble final 5-scaled numerator and divide by 5 * e^gamma_lo!
    num_5_hi = elem_hi + bnd_hi + b3_t2_hi + t3_main_hi - d4_main_lo + sw_tot_hi
    C_hi_s = div_pos_hi(num_5_hi, 5 * eg_lo)
    C_exact_frac = Fraction(num_5_hi, 5 * eg_lo)

    pascadi_s = 320254 * (S // 100000)  # 3.20254
    gain_s = pascadi_s - C_hi_s
    require(C_hi_s < pascadi_s, f"Failed to beat Pascadi 3.20254: got {fmt_dec_up(C_hi_s, 6)}")

    print("-" * 76)
    print(f"5-scaled total numerator <= {fmt_dec_up(num_5_hi, 6)}")
    print(f"CERTIFIED EXACT-Q UPPER BOUND: C <= {fmt_dec_up(C_hi_s, 6)}  (exact: {C_exact_frac.numerator}/{C_exact_frac.denominator})")
    print(f"STRICT IMPROVEMENT OVER PASCADI (3.20254): >= {fmt_dec_trunc(gain_s, 6)}")
    print(f"Total certification wall time: {time.time() - t_start:.2f}s (grid_scale={grid_scale})")
    print("STATUS: 100% PURE EXACT-Q SIEVE-EXPRESSION VERIFIED (ZERO FLOAT IN MATH, ZERO NUMPY, ANTI-PYTHON-O)")
    print("=" * 76)
    return C_hi_s, C_exact_frac


if __name__ == "__main__":
    scale = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    certify_all(grid_scale=scale)
