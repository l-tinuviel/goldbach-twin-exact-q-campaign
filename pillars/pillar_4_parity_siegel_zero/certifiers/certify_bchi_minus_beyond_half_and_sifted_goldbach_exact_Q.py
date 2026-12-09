"""
Phase 36 (Package #42): Sifted-Constructive & Pure-BV Non-Coprime Siegel-Zero Binary Goldbach,
Exact Structural Factorization Reductions Beyond 1/2 on B_chi^-, Certified 2-Parameter
Richert-Chen Margins (Doubly-WF Hybrid, Cut-th/3 Hybrid, & Pure Doubly-WF with Exact Outward
Brackets), Compressed Sufficient Levels theta_tw* <= 0.511 (Twin) / <= 0.513 (Goldbach), and
Parametric Goldbach Density-Sensitivity Map.

100% Pure Exact-Q Standalone Certifier:
  - ZERO float literals, ZERO 'float' names, ZERO assert, ZERO '/' true-division (ast.Div)
  - 100% Python stdlib only (fractions, sys, time), integer time.monotonic_ns()
  - Outward-rounded exact rational / 10^15-scaled integer interval arithmetic throughout
  - `python -B -W error -O` clean at both default `--scale 2` and fast `--scale 1`.

Usage:
  python -B -W error -O certify_bchi_minus_beyond_half_and_sifted_goldbach_exact_Q.py [--scale 1|2]
"""

import sys
import time
from fractions import Fraction

# Fixed-point integer scale S = 10^15: exact integer n represents exact rational n / S.
S = 10**15
# Coordinate scale Q = 10^6: exact integer x represents exact rational x / Q.
Q = 10**6


def require(cond, msg):
    """Anti-`python -O` runtime certification guard."""
    if not cond:
        raise RuntimeError("CERTIFICATION FAILURE: " + msg)


def cdiv(a, b):
    """Exact ceiling division ceil(a / b) for integer a and integer b > 0."""
    require(type(a) is int and type(b) is int and b > 0, "cdiv requires int a and int b > 0")
    return -((-a) // b)


def fdiv(f_num, f_den):
    """Exact rational division f_num / f_den for Fractions without using ast.Div ('/')."""
    require(type(f_num) is Fraction and type(f_den) is Fraction and f_den != 0, "fdiv requires Fraction args and non-zero denominator")
    return f_num * Fraction(f_den.denominator, f_den.numerator)


def mul_pos_lo(a, b):
    require(type(a) is int and type(b) is int and a >= 0 and b >= 0, "mul_pos_lo requires non-negative int args")
    return (a * b) // S


def mul_pos_hi(a, b):
    require(type(a) is int and type(b) is int and a >= 0 and b >= 0, "mul_pos_hi requires non-negative int args")
    return cdiv(a * b, S)


def div_pos_lo(a, b):
    require(type(a) is int and type(b) is int and a >= 0 and b > 0, "div_pos_lo requires int a >= 0, int b > 0")
    return (a * S) // b


def div_pos_hi(a, b):
    require(type(a) is int and type(b) is int and a >= 0 and b > 0, "div_pos_hi requires int a >= 0, int b > 0")
    return cdiv(a * S, b)


# =============================================================================
# 1. Exact-Q Elementary & Linear-Sieve / Buchstab Special Functions
# =============================================================================

_LOG_CACHE = {}


def log_rat_bounds(p, q):
    """Exact [lo, hi] (scaled by S) for log(p / q) with positive integers p, q."""
    require(type(p) is int and type(q) is int and p > 0 and q > 0, "log_rat_bounds requires positive int p, q")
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
        a = num - den
        b = num + den
        P = 10**24
        a2 = a * a
        b2 = b * b
        lo_acc = 0
        hi_acc = 0
        p_lo = (2 * a * P) // b
        p_hi = cdiv(2 * a * P, b)
        for k in range(36):
            denom = 2 * k + 1
            lo_acc += p_lo // denom
            hi_acc += cdiv(p_hi, denom)
            p_lo = (p_lo * a2) // b2
            p_hi = cdiv(p_hi * a2, b2)
        hi_acc += cdiv(p_hi * b2, 73 * (b2 - a2))
        ratio = P // S
        return lo_acc // ratio, cdiv(hi_acc, ratio)

    e = 0
    qq = q
    while qq * 2 <= p:
        qq <<= 1
        e += 1
    l2_pair = _LOG_CACHE.get((2, 1))
    if l2_pair is None:
        l2_pair = log_small(2, 1)
        _LOG_CACHE[(2, 1)] = l2_pair
    r_lo, r_hi = log_small(p, qq)
    res = (e * l2_pair[0] + r_lo, e * l2_pair[1] + r_hi)
    _LOG_CACHE[key] = res
    return res


def exp_bounds_pos(x_lo, x_hi):
    """Exact [lo, hi] (scaled by S) for exp(x) with integer 0 <= x_lo <= x_hi <= 2*S."""
    require(type(x_lo) is int and type(x_hi) is int and 0 <= x_lo <= x_hi <= 2 * S,
            "exp_bounds_pos requires int 0 <= x_lo <= x_hi <= 2*S")
    P = 10**24
    ratio = P // S
    t_lo = P
    t_hi = P
    lo_acc = P
    hi_acc = P
    for k in range(1, 35):
        t_lo = (t_lo * x_lo) // (k * S)
        t_hi = cdiv(t_hi * x_hi, k * S)
        lo_acc += t_lo
        hi_acc += t_hi
    hi_acc += 2 * t_hi
    return lo_acc // ratio, cdiv(hi_acc, ratio)


def compute_egamma():
    """Exact rational bounds on gamma and e^gamma via Euler-Maclaurin at N = 200."""
    N = 200
    P = 10**24
    ratio = P // S
    h_lo = 0
    h_hi = 0
    for k in range(1, N + 1):
        h_lo += P // k
        h_hi += cdiv(P, k)
    ln_lo_s, ln_hi_s = log_rat_bounds(N, 1)
    ln_lo = ln_lo_s * ratio
    ln_hi = ln_hi_s * ratio
    b1_lo = P // (2 * N)
    b1_hi = cdiv(P, 2 * N)
    b2_lo = P // (12 * N * N)
    b2_hi = cdiv(P, 12 * N * N)
    n4 = N * N * N * N
    b4_lo = P // (120 * n4)
    b4_hi = cdiv(P, 120 * n4)
    rem_hi = cdiv(P, 252 * n4 * N * N)
    g_lo = (h_lo - ln_hi - b1_hi + b2_lo - b4_hi) // ratio
    g_hi = cdiv(h_hi - ln_lo - b1_lo + b2_hi - b4_lo + rem_hi, ratio)
    eg_lo, eg_hi = exp_bounds_pos(g_lo, g_hi)
    require(0 < eg_lo < eg_hi, "e^gamma bounds invalid")
    return g_lo, g_hi, eg_lo, eg_hi


class SieveTables:
    """
    Exact-Q interval tables for linear sieve functions F(s), f(s), antiderivatives
    J(s) = int_0^s (1 - f(r)) dr on [0, S_MAX] and K1(s) = int_1^s (F(r) - 1) dr on [1, S_MAX],
    and Buchstab's function omega(u) on [1, U_MAX] with rigorous tail bound.
    """

    def __init__(self, eg_lo, eg_hi, M=1000, S_MAX=14, U_MAX=10):
        self.eg_lo = eg_lo
        self.eg_hi = eg_hi
        self.M = M
        self.S_MAX = S_MAX
        self.U_MAX = U_MAX
        self.N_GRID = M * S_MAX
        self._build_Ff_JK()
        self._build_omega()

    def _build_Ff_JK(self):
        M = self.M
        N = self.N_GRID
        eg_lo = self.eg_lo
        eg_hi = self.eg_hi
        F_lo = [0] * (N + 1)
        F_hi = [0] * (N + 1)
        f_lo = [0] * (N + 1)
        f_hi = [0] * (N + 1)
        Fp_abs = [0] * N
        fp_abs = [0] * N
        Fpp_abs = [0] * N
        fpp_abs = [0] * N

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
        for k in range(3 * M, N):
            err_F = cdiv(fpp_abs[k - M], M2_12)
            rhs_lo = k * F_lo[k] + (f_lo[k - M] + f_lo[k + 1 - M]) // 2 - err_F
            rhs_hi = k * F_hi[k] + cdiv(f_hi[k - M] + f_hi[k + 1 - M], 2) + err_F
            F_lo[k + 1] = rhs_lo // (k + 1)
            F_hi[k + 1] = cdiv(rhs_hi, k + 1)
            if F_lo[k + 1] < S:
                F_lo[k + 1] = S
            if F_hi[k + 1] > F_hi[k]:
                F_hi[k + 1] = F_hi[k]
            require(S <= F_lo[k + 1] <= F_hi[k + 1], f"F bracket invalid at k={k + 1}")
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
                require(0 <= f_lo[k + 1] <= f_hi[k + 1] <= S, f"f bracket invalid at k={k + 1}")
                fill_deriv_f(k)

        require(F_hi[N] - S < 10**8, "F_hi(14) tail error unexpectedly large")
        require(S - f_lo[N] < 10**8, "f_lo(14) tail error unexpectedly large")
        self.F_lo = F_lo
        self.F_hi = F_hi
        self.f_lo = f_lo
        self.f_hi = f_hi

        J_lo = [0] * (N + 1)
        J_hi = [0] * (N + 1)
        for k in range(0, 2 * M + 1):
            J_lo[k] = (k * S) // M
            J_hi[k] = cdiv(k * S, M)
        M3_12 = 12 * M * M * M
        for k in range(2 * M, N):
            err_J = cdiv(fpp_abs[k], M3_12)
            d_lo = (S - f_hi[k] + S - f_hi[k + 1]) // (2 * M) - err_J
            d_hi = cdiv(S - f_lo[k] + S - f_lo[k + 1], 2 * M) + err_J
            if d_lo < 0:
                d_lo = 0
            J_lo[k + 1] = J_lo[k] + d_lo
            J_hi[k + 1] = J_hi[k] + d_hi
            require(J_lo[k + 1] <= J_hi[k + 1], f"J bracket invalid at k={k + 1}")

        K_lo = [0] * (N + 1)
        K_hi = [0] * (N + 1)
        for k in range(M, N):
            err_K = cdiv(Fpp_abs[k], M3_12)
            d_lo = (F_lo[k] - S + F_lo[k + 1] - S) // (2 * M) - err_K
            d_hi = cdiv(F_hi[k] - S + F_hi[k + 1] - S, 2 * M) + err_K
            if d_lo < 0:
                d_lo = 0
            K_lo[k + 1] = K_lo[k] + d_lo
            K_hi[k + 1] = K_hi[k] + d_hi
            require(K_lo[k + 1] <= K_hi[k + 1], f"K bracket invalid at k={k + 1}")
        self.J_lo = J_lo
        self.J_hi = J_hi
        self.K_lo = K_lo
        self.K_hi = K_hi

    def _build_omega(self):
        M = self.M
        NW = M * self.U_MAX
        require(NW <= self.N_GRID, "U_MAX exceeds S_MAX")
        om_cell_hi = [0] * NW
        for k in range(M, 2 * M):
            om_cell_hi[k] = cdiv(M * S, k)
        for k in range(2 * M, NW):
            om_cell_hi[k] = div_pos_hi(self.F_hi[k] + self.f_hi[k + 1], 2 * self.eg_lo)
        tail_hi = 0
        for k in range((self.U_MAX - 1) * M, NW):
            if om_cell_hi[k] > tail_hi:
                tail_hi = om_cell_hi[k]
        require(tail_hi > 0, "omega tail invalid")
        self.om_cell_hi = om_cell_hi
        self.om_tail_hi = tail_hi

    def F_upper(self, num, den):
        require(den > 0 and num > 0, "F_upper requires num > 0 and den > 0")
        if num < den:
            return cdiv(2 * self.eg_hi * den, num)
        idx = (num * self.M) // den
        if idx >= self.N_GRID:
            return self.F_hi[self.N_GRID]
        return self.F_hi[idx]

    def f_lower(self, num, den):
        require(den > 0, "f_lower den <= 0")
        if num <= 2 * den:
            return 0
        idx = (num * self.M) // den
        if idx >= self.N_GRID:
            return self.f_lo[self.N_GRID]
        return self.f_lo[idx]

    def J_bounds(self, num, den):
        require(den > 0, "J_bounds den <= 0")
        if num <= 0:
            return 0, 0
        idx_lo = (num * self.M) // den
        idx_hi = cdiv(num * self.M, den)
        if idx_lo >= self.N_GRID:
            extra_hi = cdiv((num - self.S_MAX * den) * (S - self.f_lo[self.N_GRID]), den)
            return self.J_lo[self.N_GRID], self.J_hi[self.N_GRID] + extra_hi
        # Since idx_lo < N_GRID, we have num/den < S_MAX strictly, so idx_hi <= N_GRID
        # and monotone endpoint enclosure J_hi[idx_hi] is locally valid up to idx_hi == N_GRID!
        return self.J_lo[idx_lo], self.J_hi[idx_hi]

    def K1_bounds(self, num, den):
        require(den > 0 and num >= den, f"K1_bounds invalid: {num}/{den}")
        idx_lo = (num * self.M) // den
        idx_hi = cdiv(num * self.M, den)
        if idx_lo >= self.N_GRID:
            extra_hi = cdiv((num - self.S_MAX * den) * (self.F_hi[self.N_GRID] - S), den)
            return self.K_lo[self.N_GRID], self.K_hi[self.N_GRID] + extra_hi
        # Since idx_lo < N_GRID, we have num/den < S_MAX strictly, so idx_hi <= N_GRID
        # and monotone endpoint enclosure K_hi[idx_hi] is locally valid up to idx_hi == N_GRID!
        return self.K_lo[idx_lo], self.K_hi[idx_hi]

    def omega_upper_interval(self, u_lo_num, u_lo_den, u_hi_num, u_hi_den):
        require(u_lo_den > 0 and u_hi_den > 0, "omega interval den <= 0")
        require(u_lo_num * u_hi_den <= u_hi_num * u_lo_den, "omega interval lo > hi")
        if u_lo_num < u_lo_den:
            return S
        M = self.M
        NW = M * self.U_MAX
        k_lo = (u_lo_num * M) // u_lo_den
        k_hi = cdiv(u_hi_num * M, u_hi_den)
        if k_lo < M:
            k_lo = M
        if k_hi == k_lo:
            k_hi = k_lo + 1
        best = 0
        if k_hi > NW:
            best = self.om_tail_hi
            k_hi = NW
        for k in range(k_lo, k_hi):
            v = self.om_cell_hi[k]
            if v > best:
                best = v
        require(best > 0, "omega_upper_interval returned 0")
        return best


def make_grid(a, b, n):
    require(a < b and n >= 1, "make_grid invalid")
    pts = [a + ((b - a) * i) // n for i in range(n)]
    pts.append(b)
    out = [pts[0]]
    for p in pts[1:]:
        if p > out[-1]:
            out.append(p)
    return out


def make_sieve_grid(z0_q, z_q, n):
    require(z0_q < z_q and n >= 2, "make_sieve_grid invalid")
    mid_q = 45000
    if z0_q < mid_q < z_q:
        p1 = make_grid(z0_q, mid_q, max(6, n // 8))
        p2 = make_grid(mid_q, z_q, n)
        return p1[:-1] + p2
    return make_grid(z0_q, z_q, n)


def tri_t2_t3_weight_hi(a2, b2):
    """Exact upper bound on int_{a2}^{b2} (dt2/t2) int_{a2}^{t2} dt3/t3^2 = log(b2/a2)/a2 - (1/a2 - 1/b2)."""
    _, l_hi = log_rat_bounds(b2, a2)
    diff_lo = ((b2 - a2) * Q * S) // (a2 * b2)
    term1_hi = cdiv(l_hi * Q, a2)
    val = term1_hi - diff_lo
    return val if val > 0 else 0


# =============================================================================
# 2. Parameterized Admissible-Level Engines: Twin (Pascadi 5/8) & Goldbach (233/384)
# =============================================================================

class LevelEngine:
    """Unified exact-Q 3-step Buchstab + 11-coordinate linear-sieve + Rough-Semiprime engine."""

    def __init__(self, mode, tbl):
        require(mode in ("twin", "gold"), "mode must be 'twin' or 'gold'")
        self.mode = mode
        self.tbl = tbl
        if mode == "twin":
            self.DELTA_Q = 1
            self.EPS_Q = 10
            self.BV_Q = (Q // 2) - self.EPS_Q
            self.TH_PEAK_Q = 625000
        else:
            self.DELTA_Q = 10
            self.EPS_Q = 100
            self.BV_Q = (Q // 2) - self.EPS_Q
            self.TH_PEAK_Q = 606770

    def th1_raw_q(self, s):
        if self.mode == "twin":
            a = (Q + s) // 2
            b = (2 * Q - 3 * s) // 2
            return a if a < b else b
        a = (Q + s) // 2
        b = (105 * Q - 128 * s) // 128
        c = (121 * Q - 192 * s) // 128
        res = a if a < b else b
        if c < res:
            res = c
        if res > self.TH_PEAK_Q:
            res = self.TH_PEAK_Q
        return res

    def th1_raw_box_lo(self, s_lo, s_hi):
        v1 = self.th1_raw_q(s_lo)
        v2 = self.th1_raw_q(s_hi)
        return v1 if v1 < v2 else v2

    def th1_box_lo(self, s_lo, s_hi):
        return self.th1_raw_box_lo(s_lo, s_hi) - self.EPS_Q

    def th_peel_q(self, w):
        if self.mode == "twin":
            return (5 * Q - 3 * w) // 8
        a = (233 * Q - 128 * w) // 384
        b = (313 * Q - 192 * w) // 512
        res = a if a < b else b
        if res > self.TH_PEAK_Q:
            res = self.TH_PEAK_Q
        return res

    def th_mon_box_lo(self, a1, b1, a2, b2, u_hi, pointwise_ordered=False):
        D = self.DELTA_Q
        if a2 > 0:
            if pointwise_ordered:
                require(u_hi <= b2, "pointwise cap exceeded")
            else:
                require(u_hi <= a2, "ordering P^+(c) <= p2 violated")
        else:
            require(u_hi <= b2 and b2 <= a1, "r=1 ordering violated")

        if self.mode == "twin":
            best = self.th1_raw_box_lo(a1, b1)
            if b1 <= Q // 4:
                c2 = self.th1_raw_box_lo(a2, b2)
                if c2 > best:
                    best = c2
                c3 = self.th1_raw_box_lo(a1 + a2, b1 + b2)
                if c3 > best:
                    best = c3
                th_p = self.th_peel_q(u_hi)
                w1_b = Q - 2 * b2 - 2 * D
                w1_v = th_p if th_p < w1_b else w1_b
                if w1_v >= cdiv(Q + b1, 2) + 2 * D and w1_v > best:
                    best = w1_v
                w2_b = Q - 2 * b1 - 2 * D
                w2_v = th_p if th_p < w2_b else w2_b
                if w2_v >= cdiv(Q + b2, 2) + 2 * D and w2_v > best:
                    best = w2_v
            return best - self.EPS_Q

        best = Q // 2
        v1 = self.th1_raw_box_lo(a1, b1)
        if b1 + 2 * b2 + 2 * D <= v1 and v1 > best:
            best = v1
        v2 = self.th1_raw_box_lo(a2, b2)
        if 2 * b1 + b2 + 2 * D <= v2 and v2 > best:
            best = v2
        v12 = self.th1_raw_box_lo(a1 + a2, b1 + b2)
        if v12 > best:
            best = v12
        th_p = self.th_peel_q(u_hi)
        b1_hi = Q - 2 * b2 - 2 * D
        th_b1 = th_p if th_p < b1_hi else b1_hi
        if th_b1 >= cdiv(Q + b1, 2) + 2 * D and th_b1 > best:
            best = th_b1
        b2_hi = Q - 2 * b1 - 2 * D
        th_b2 = th_p if th_p < b2_hi else b2_hi
        if th_b2 >= cdiv(Q + b2, 2) + 2 * D and th_b2 > best:
            best = th_b2
        b0_hi_1 = Q - 2 * b1 - 2 * D
        b0_hi_2 = Q - b1 - 2 * b2 - 2 * D
        th_b0 = th_p
        if b0_hi_1 < th_b0:
            th_b0 = b0_hi_1
        if b0_hi_2 < th_b0:
            th_b0 = b0_hi_2
        if th_b0 >= (Q // 2) + 2 * D and th_b0 > best:
            best = th_b0
        if best > self.TH_PEAK_Q:
            best = self.TH_PEAK_Q
        return best - self.EPS_Q

    def th3_box_lo(self, a1, b1, a2, b2, a3, b3):
        D = self.DELTA_Q
        if self.mode == "twin":
            best = self.th1_raw_box_lo(a1, b1)
            if b1 <= Q // 4:
                for val in (
                    self.th1_raw_box_lo(a2, b2),
                    self.th1_raw_box_lo(a1 + a2, b1 + b2),
                    self.th1_raw_box_lo(a1 + a2 + a3, b1 + b2 + b3),
                ):
                    if val > best:
                        best = val
                th_p = self.th_peel_q(b3)
                w1_b = Q - 2 * b2 - 2 * D
                w1_v = th_p if th_p < w1_b else w1_b
                if w1_v >= cdiv(Q + b1, 2) + 2 * D and w1_v > best:
                    best = w1_v
                w2_b = Q - 2 * b1 - 2 * D
                w2_v = th_p if th_p < w2_b else w2_b
                if w2_v >= cdiv(Q + b2, 2) + 2 * D and w2_v > best:
                    best = w2_v
                v7 = self.th1_raw_box_lo(a1 + a3, b1 + b3)
                if v7 >= b1 + 2 * b2 + b3 + 2 * D and v7 > best:
                    best = v7
                v8 = self.th1_raw_box_lo(a2 + a3, b2 + b3)
                if v8 >= 2 * b1 + b2 + b3 + 2 * D and v8 > best:
                    best = v8
            return best - self.EPS_Q

        best = Q // 2
        v1 = self.th1_raw_box_lo(a1, b1)
        if b1 + 2 * b2 + 2 * D <= v1 and b1 + b2 + 2 * b3 + 2 * D <= v1 and v1 > best:
            best = v1
        v2 = self.th1_raw_box_lo(a2, b2)
        if 2 * b1 + b2 + 2 * D <= v2 and b1 + b2 + 2 * b3 + 2 * D <= v2 and v2 > best:
            best = v2
        v12 = self.th1_raw_box_lo(a1 + a2, b1 + b2)
        if b1 + b2 + 2 * b3 + 2 * D <= v12 and v12 > best:
            best = v12
        v123 = self.th1_raw_box_lo(a1 + a2 + a3, b1 + b2 + b3)
        if v123 > best:
            best = v123
        v13 = self.th1_raw_box_lo(a1 + a3, b1 + b3)
        if b1 + 2 * b2 + b3 + 2 * D <= v13 and v13 > best:
            best = v13
        v23 = self.th1_raw_box_lo(a2 + a3, b2 + b3)
        if 2 * b1 + b2 + b3 + 2 * D <= v23 and v23 > best:
            best = v23
        th_p = self.th_peel_q(b3)
        b1_hi = Q - 2 * b2 - 2 * D
        th_b1 = th_p if th_p < b1_hi else b1_hi
        if th_b1 >= cdiv(Q + b1, 2) + 2 * D and th_b1 > best:
            best = th_b1
        b2_hi = Q - 2 * b1 - 2 * D
        th_b2 = th_p if th_p < b2_hi else b2_hi
        if th_b2 >= cdiv(Q + b2, 2) + 2 * D and th_b2 > best:
            best = th_b2
        b0_hi_1 = Q - 2 * b1 - 2 * D
        b0_hi_2 = Q - b1 - 2 * b2 - 2 * D
        th_b0 = th_p
        if b0_hi_1 < th_b0:
            th_b0 = b0_hi_1
        if b0_hi_2 < th_b0:
            th_b0 = b0_hi_2
        if th_b0 >= (Q // 2) + 2 * D and th_b0 > best:
            best = th_b0
        if best > self.TH_PEAK_Q:
            best = self.TH_PEAK_Q
        return best - self.EPS_Q

    def z0_bv_error_s(self, z_q, z0_q, is_2step=False, max_t1_q=None):
        tbl = self.tbl
        require(0 < z0_q <= z_q, "z0_bv_error_s requires 0 < z0_q <= z_q")
        if is_2step:
            require(max_t1_q is not None and max_t1_q > 0,
                    "z0_bv_error_s 2-step mode requires explicit max_t1_q > 0")
            require(self.BV_Q - max_t1_q - z_q - z0_q >= tbl.S_MAX * z0_q,
                    "z0_bv_error_s 2-step tail violates s >= S_MAX")
        else:
            require(self.BV_Q - 2 * z_q - z0_q >= tbl.S_MAX * z0_q,
                    "z0_bv_error_s 3-step tail violates s >= S_MAX")
        dF = tbl.F_hi[tbl.N_GRID] - S
        df = S - tbl.f_lo[tbl.N_GRID]
        delta = dF if dF > df else df
        _, log_hi = log_rat_bounds(z_q, z0_q)
        if is_2step:
            fac_hi = S + log_hi
        else:
            fac_hi = S + log_hi + cdiv(mul_pos_hi(log_hi, log_hi), 2)
        return cdiv(mul_pos_hi(delta, fac_hi) * Q, z0_q)

    def _int_t3_1_minus_f(self, a1, b1, a2, b2, z0_q, n3, t3_cap_q):
        if t3_cap_q <= z0_q:
            return 0
        tbl = self.tbl
        D = self.DELTA_Q
        rem_bv = self.BV_Q - b1 - b2
        s_cut = tbl.S_MAX + 1
        t3_cut = rem_bv // s_cut if rem_bv > s_cut * z0_q else z0_q
        if t3_cut > t3_cap_q:
            t3_cut = t3_cap_q
        tot = 0
        if t3_cut > z0_q:
            tot += cdiv((S - tbl.f_lo[tbl.N_GRID]) * Q, z0_q)
        if t3_cut < t3_cap_q:
            pts3 = make_grid(t3_cut, t3_cap_q, n3)
            for i in range(len(pts3) - 1):
                a3, b3 = pts3[i], pts3[i + 1]
                th_cand = self.th3_box_lo(a1, b1, a2, b2, a3, b3)
                if (2 * b1 + 2 * D <= th_cand and
                    b1 + 2 * b2 + 2 * D <= th_cand and
                    b1 + b2 + 2 * b3 + 2 * D <= th_cand):
                    th_lo = th_cand if th_cand > self.BV_Q else self.BV_Q
                else:
                    th_lo = self.BV_Q
                A_lo = th_lo - b1 - b2
                if A_lo <= 0:
                    tot += cdiv((b3 - a3) * Q * S, a3 * b3)
                else:
                    # Exact split at t3 = A_lo (matching frozen T 661-670 / G 704-713):
                    # on [max(a3, A_lo), b3], f = 0 so integrand is 1/t3^2; on [a3, min(b3, A_lo)], use J_bounds.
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

    def _ub3_cell_max_minus_1(self, a1, b1, a2, b2, a3, b3, G_sw_hi):
        tbl = self.tbl
        D = self.DELTA_Q
        u_lo_num = Q - b1 - b2 - b3
        u_hi_num = Q - a1 - a2 - a3
        if u_hi_num < a3:
            sw_val = 0
        else:
            om_hi = S if u_lo_num < b3 else tbl.omega_upper_interval(u_lo_num, b3, u_hi_num, a3)
            g_om = mul_pos_hi(G_sw_hi, om_hi)
            sw_val = 0 if g_om <= S else (g_om - S)
        th_cand = self.th3_box_lo(a1, b1, a2, b2, a3, b3)
        if (2 * b1 + 2 * D <= th_cand and
            b1 + 2 * b2 + 2 * D <= th_cand and
            b1 + b2 + 2 * b3 + 2 * D <= th_cand):
            th_lo = th_cand if th_cand > self.BV_Q else self.BV_Q
        else:
            th_lo = self.BV_Q
        if th_lo >= b1 + b2 + 2 * b3:
            lin_val = tbl.F_upper(th_lo - b1 - b2 - b3, b3) - S
            if lin_val < 0:
                lin_val = 0
            return lin_val if lin_val < sw_val else sw_val
        return sw_val

    def _int_t3_ub3_minus_1(self, a1, b1, a2, b2, z0_q, t3_cap_q, n3, G_sw_hi):
        if t3_cap_q <= z0_q:
            return 0
        tbl = self.tbl
        D = self.DELTA_Q
        rem_bv = self.BV_Q - b1 - b2
        s_cut = tbl.S_MAX + 1
        t3_cut = rem_bv // s_cut if rem_bv > s_cut * z0_q else z0_q
        if t3_cut > t3_cap_q:
            t3_cut = t3_cap_q
        tot = 0
        if t3_cut > z0_q:
            tot += cdiv((tbl.F_hi[tbl.N_GRID] - S) * Q, z0_q)
        if t3_cut < t3_cap_q:
            pts3 = make_grid(t3_cut, t3_cap_q, n3)
            for i in range(len(pts3) - 1):
                a3, b3 = pts3[i], pts3[i + 1]
                u_lo_num = Q - b1 - b2 - b3
                u_hi_num = Q - a1 - a2 - a3
                if u_hi_num < a3:
                    sw_cell = 0
                else:
                    om_hi = S if u_lo_num < b3 else tbl.omega_upper_interval(u_lo_num, b3, u_hi_num, a3)
                    g_om_hi = mul_pos_hi(G_sw_hi, om_hi)
                    sw_cell = 0 if g_om_hi <= S else cdiv((g_om_hi - S) * (b3 - a3) * Q, a3 * b3)
                th_cand = self.th3_box_lo(a1, b1, a2, b2, a3, b3)
                if (2 * b1 + 2 * D <= th_cand and
                    b1 + 2 * b2 + 2 * D <= th_cand and
                    b1 + b2 + 2 * b3 + 2 * D <= th_cand):
                    th_lo = th_cand if th_cand > self.BV_Q else self.BV_Q
                else:
                    th_lo = self.BV_Q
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

    def _int_t2_t3_1_minus_f(self, a1, b1, a2, b2, z0_q, n3, is_diag):
        D = self.DELTA_Q
        _, l2_hi = log_rat_bounds(b2, a2)
        rect_inner = self._int_t3_1_minus_f(a1, b1, a2, b2, z0_q, n3, a2)
        th_cand = self.th3_box_lo(a1, b1, a2, b2, a2, b2)
        if (2 * b1 + 2 * D <= th_cand and
            b1 + 2 * b2 + 2 * D <= th_cand and
            b1 + b2 + 2 * b2 + 2 * D <= th_cand):
            th_lo = th_cand if th_cand > self.BV_Q else self.BV_Q
        else:
            th_lo = self.BV_Q
        rem = th_lo - b1 - b2 - b2
        diag_max = S if rem <= 2 * b2 else (S - self.tbl.f_lower(rem, b2))
        if not is_diag:
            return mul_pos_hi(rect_inner, l2_hi) + mul_pos_hi(diag_max, tri_t2_t3_weight_hi(a2, b2))
        w_rect = cdiv(mul_pos_hi(l2_hi, l2_hi), 2)
        l3_hi = mul_pos_hi(mul_pos_hi(l2_hi, l2_hi), l2_hi)
        w_simp = cdiv(l3_hi * Q, 6 * a2)
        return mul_pos_hi(rect_inner, w_rect) + mul_pos_hi(diag_max, w_simp)

    def _int_t2_t3_ub3(self, a1, b1, a2, b2, z0_q, n3, G_sw_hi, is_diag):
        _, l2_hi = log_rat_bounds(b2, a2)
        rect_inner = self._int_t3_ub3_minus_1(a1, b1, a2, b2, z0_q, a2, n3, G_sw_hi)
        diag_max = self._ub3_cell_max_minus_1(a1, b1, a2, b2, a2, b2, G_sw_hi)
        if not is_diag:
            return mul_pos_hi(rect_inner, l2_hi) + mul_pos_hi(diag_max, tri_t2_t3_weight_hi(a2, b2))
        w_rect = cdiv(mul_pos_hi(l2_hi, l2_hi), 2)
        l3_hi = mul_pos_hi(mul_pos_hi(l2_hi, l2_hi), l2_hi)
        w_simp = cdiv(l3_hi * Q, 6 * a2)
        return mul_pos_hi(rect_inner, w_rect) + mul_pos_hi(diag_max, w_simp)

    def compute_G_sw_upper(self, z_sw_q, z0_q, n12, n3):
        err0 = self.z0_bv_error_s(z_sw_q, z0_q, is_2step=False)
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
                c_hi = self._int_t2_t3_1_minus_f(a1, b1, a2, b2, z0_q, n3, False)
                if c_hi > 0:
                    row += mul_pos_hi(c_hi, l1_hi)
            row += self._int_t2_t3_1_minus_f(a1, b1, a1, b1, z0_q, n3, True)
            tot += row
        return cdiv(Q * S, z_sw_q) + err0 + tot

    def compute_S_lower(self, z_q, z0_q, n12, n3, G_sw_hi):
        err0 = self.z0_bv_error_s(z_q, z0_q, is_2step=False)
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
                c_hi = self._int_t2_t3_ub3(a1, b1, a2, b2, z0_q, n3, G_sw_hi, False)
                if c_hi > 0:
                    row += mul_pos_hi(c_hi, l1_hi)
            row += self._int_t2_t3_ub3(a1, b1, a1, b1, z0_q, n3, G_sw_hi, True)
            tot += row
        num_lo = (Q * S) // z_q - err0 - tot
        if num_lo <= 0:
            return -cdiv((-num_lo) * S, self.tbl.eg_lo)
        return div_pos_lo(num_lo, self.tbl.eg_hi)

    def compute_switched_1D_upper(self, G_sw_hi, a_q, b_q, p2_lo_mode, n):
        pts = make_grid(a_q, b_q, n)
        tot = 0
        for i in range(len(pts) - 1):
            a1, b1 = pts[i], pts[i + 1]
            _, w_hi = log_rat_bounds(b1 * (Q - a1), a1 * (Q - b1))
            if p2_lo_mode == "1/3":
                num, den = 2 * Q - 3 * a1, Q
            elif p2_lo_mode == "t":
                num, den = Q - 2 * a1, a1
            else:
                tc_q = p2_lo_mode
                num, den = Q - a1 - tc_q, tc_q
            if num <= den:
                continue
            _, ln_hi = log_rat_bounds(num, den)
            tot += mul_pos_hi(ln_hi, w_hi)
        C_sw_hi = div_pos_hi(G_sw_hi, self.tbl.eg_lo)
        return mul_pos_hi(C_sw_hi, tot)

    def _pair_lb_s(self, a1, b1, a2, b2, k1_q, z0_q, n3, G_sw_hi):
        D = self.DELTA_Q
        tbl = self.tbl
        th0 = self.th_mon_box_lo(a1, b1, a2, b2, k1_q)
        v0 = 0
        if 2 * b1 + 2 * D <= th0 and b1 + 2 * b2 + 2 * D <= th0:
            rem0 = th0 - b1 - b2
            if rem0 > 2 * k1_q:
                v0 = (tbl.f_lower(rem0, k1_q) * Q) // k1_q
        require(0 < z0_q and self.BV_Q - b1 - b2 - z0_q >= tbl.S_MAX * z0_q,
                "_pair_lb_s z0 tail violates s >= S_MAX")
        err0 = cdiv((S - tbl.f_lo[tbl.N_GRID]) * Q, z0_q)
        int_hi = self._int_t3_ub3_minus_1(a1, b1, a2, b2, z0_q, k1_q, n3, G_sw_hi)
        v1 = (Q * S) // k1_q - err0 - int_hi
        if v1 < 0:
            v1 = 0
        return v0 if v0 > v1 else v1

    def _phi_status(self, a2, b2, a1, b1, k1_q):
        if self.mode == "twin":
            rhs = 2 * Q - 4 * k1_q
            if 2 * b2 + 5 * b1 < rhs:
                return 2
            if 2 * a2 + 5 * a1 < rhs:
                return 1
            return 0
        rhs = 121 * Q - 256 * k1_q
        if 128 * b2 + 320 * b1 < rhs:
            return 2
        if 128 * a2 + 320 * a1 < rhs:
            return 1
        return 0

    def compute_linear_sieve_11_terms(self, k1_q, k2_q, tc_q, z0_q, G_sw_hi, scale):
        """Fresh exact-Q certification of the 11 retained Wu/Chen linear-sieve coordinates per regime (with alternative S10 values) used in Theorems 1-4."""
        tbl = self.tbl
        D = self.DELTA_Q
        tmid_q = 250000
        t13_q = cdiv(Q, 3)

        S1_lo = self.compute_S_lower(k1_q, z0_q, 32 * scale, 14 * scale, G_sw_hi)
        S2_lo = self.compute_S_lower(k2_q, z0_q, 64 * scale, 16 * scale, G_sw_hi)

        # S3' lower bound (k1 <= t2 < t1 < k2)
        pts = make_grid(k1_q, k2_q, 36 * scale)
        log_lo = [log_rat_bounds(pts[i + 1], pts[i])[0] for i in range(len(pts) - 1)]
        tot3 = 0
        for i in range(len(pts) - 1):
            a1, b1 = pts[i], pts[i + 1]
            for j in range(i):
                val_lo = self._pair_lb_s(a1, b1, pts[j], pts[j + 1], k1_q, z0_q, 12 * scale, G_sw_hi)
                if val_lo > 0:
                    tot3 += mul_pos_lo(val_lo, mul_pos_lo(log_lo[i], log_lo[j]))
        S3_lo = div_pos_lo(tot3, tbl.eg_hi)

        # S4' lower bound (k1 <= t2 < k2 <= t1 < 1/4)
        pts1 = make_grid(k2_q, tmid_q, 48 * scale)
        pts2 = make_grid(k1_q, k2_q, 48 * scale)
        l1_lo = [log_rat_bounds(pts1[i + 1], pts1[i])[0] for i in range(len(pts1) - 1)]
        l2_lo = [log_rat_bounds(pts2[j + 1], pts2[j])[0] for j in range(len(pts2) - 1)]
        tot4 = 0
        for i in range(len(pts1) - 1):
            for j in range(len(pts2) - 1):
                val_lo = self._pair_lb_s(pts1[i], pts1[i + 1], pts2[j], pts2[j + 1], k1_q, z0_q, 12 * scale, G_sw_hi)
                if val_lo > 0:
                    tot4 += mul_pos_lo(val_lo, mul_pos_lo(l1_lo[i], l2_lo[j]))
        S4_lo = div_pos_lo(tot4, tbl.eg_hi)

        # S5' lower bound (k1 <= t2 < k2, 1/4 <= t1 < tc, Phi=1)
        pts1 = make_grid(tmid_q, tc_q, 120 * scale)
        pts2 = make_grid(k1_q, k2_q, 120 * scale)
        l1_lo = [log_rat_bounds(pts1[i + 1], pts1[i])[0] for i in range(len(pts1) - 1)]
        l2_lo = [log_rat_bounds(pts2[j + 1], pts2[j])[0] for j in range(len(pts2) - 1)]
        tot5 = 0
        for i in range(len(pts1) - 1):
            a1, b1 = pts1[i], pts1[i + 1]
            th_lo = self.th1_box_lo(a1, b1)
            for j in range(len(pts2) - 1):
                a2, b2 = pts2[j], pts2[j + 1]
                if self._phi_status(a2, b2, a1, b1, k1_q) != 2:
                    continue
                if not (2 * b1 + 2 * D <= th_lo and b1 + 2 * b2 + 2 * D <= th_lo):
                    continue
                rem = th_lo - b1 - b2
                if rem <= 2 * k1_q:
                    continue
                val_lo = (tbl.f_lower(rem, k1_q) * Q) // k1_q
                tot5 += mul_pos_lo(val_lo, mul_pos_lo(l1_lo[i], l2_lo[j]))
        S5_lo = div_pos_lo(tot5, tbl.eg_hi)

        # S6' upper bound (k1 <= t1 < 1/4)
        pts1 = make_grid(k1_q, tmid_q, 80 * scale)
        pts2 = make_sieve_grid(z0_q, k1_q, 28 * scale)
        err2 = self.z0_bv_error_s(k1_q, z0_q, is_2step=True, max_t1_q=tmid_q)
        tot6 = 0
        for i in range(len(pts1) - 1):
            a1, b1 = pts1[i], pts1[i + 1]
            _, l1_hi = log_rat_bounds(b1, a1)
            th0 = self.th_mon_box_lo(a1, b1, 0, k1_q, k1_q)
            v0 = None
            if 2 * b1 + 2 * D <= th0 and th0 >= b1 + k1_q:
                v0 = cdiv(tbl.F_upper(th0 - b1, k1_q) * Q, k1_q)
            acc2 = 0
            for j in range(len(pts2) - 1):
                acc2 += self._int_t2_t3_ub3(a1, b1, pts2[j], pts2[j + 1], z0_q, 12 * scale, G_sw_hi, False)
            v2 = cdiv(Q * S, k1_q) + err2 + acc2
            best6 = v0 if (v0 is not None and v0 < v2) else v2
            tot6 += mul_pos_hi(best6, l1_hi)
        S6_hi = div_pos_hi(tot6, tbl.eg_lo)

        # S7' and S9'+S10' upper bounds
        def int_p_ub(a_q, b_q, fn, n_seg, check_wf=False):
            pgrid = make_grid(a_q, b_q, n_seg)
            acc = 0
            for i in range(len(pgrid) - 1):
                a1, b1 = pgrid[i], pgrid[i + 1]
                _, lh = log_rat_bounds(b1, a1)
                th_lo = fn(a1, b1)
                if check_wf:
                    require(2 * b1 + 2 * D <= th_lo, f"2*b1 well-factorable guard failed on [{a1},{b1}]")
                require(th_lo >= b1 + k1_q, "s < 1 in int_p_ub")
                acc += mul_pos_hi(cdiv(tbl.F_upper(th_lo - b1, k1_q) * Q, k1_q), lh)
            return div_pos_hi(acc, tbl.eg_lo)

        S7_hi = int_p_ub(tmid_q, tc_q, lambda a, b: self.th1_box_lo(a, b), 120 * scale, check_wf=True)
        if self.mode == "twin":
            t27_lo_q, t27_hi_q, t29_q = 285709, 285715, 290000
            s_a = int_p_ub(tc_q, t27_lo_q, lambda a, b: self.th1_box_lo(a, b), 120 * scale, check_wf=True)
            s_gap = int_p_ub(t27_lo_q, t27_hi_q, lambda a, b: self.BV_Q, 2)
            s_bv = int_p_ub(t27_hi_q, t13_q, lambda a, b: self.BV_Q, 240 * scale)
            s_fg1 = int_p_ub(t27_hi_q, t29_q, lambda a, b: 2 * Q - 5 * b - self.EPS_Q, 120 * scale)
            s_fg2 = int_p_ub(t29_q, t13_q, lambda a, b: (11 * Q) // 20 - self.EPS_Q, 240 * scale)
            S910_pure_hi = s_a + s_gap + s_bv
            S910_fg_hi = s_a + s_gap + s_fg1 + s_fg2
        else:
            tsplit_q = 269000
            s_a = int_p_ub(tc_q, tsplit_q, lambda a, b: self.th1_box_lo(a, b), 120 * scale, check_wf=True)
            s_bv = int_p_ub(tsplit_q, t13_q, lambda a, b: self.BV_Q, 240 * scale)
            S910_pure_hi = s_a + s_bv
            S910_fg_hi = S910_pure_hi

        # S15'
        m15 = 14 * scale
        pts15 = make_grid(k1_q, k2_q, m15)
        l15 = [log_rat_bounds(pts15[i + 1], pts15[i])[1] for i in range(m15)]
        C_sw_hi = div_pos_hi(G_sw_hi, tbl.eg_lo)
        tot15 = 0
        for i1 in range(m15):
            a1, b1 = pts15[i1], pts15[i1 + 1]
            for i2 in range(i1 + 1):
                a2, b2 = pts15[i2], pts15[i2 + 1]
                for i3 in range(i2 + 1):
                    a3, b3 = pts15[i3], pts15[i3 + 1]
                    th_lo = self.th3_box_lo(a1, b1, a2, b2, a3, b3)
                    for i4 in range(i3 + 1):
                        a4, b4 = pts15[i4], pts15[i4 + 1]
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
                        w_hi = cdiv(mul_pos_hi(mul_pos_hi(l15[i1], l15[i2]), mul_pos_hi(l15[i3], l15[i4])), sym_div)
                        u_lo_n = Q - b1 - b2 - b3 - b4
                        u_hi_n = Q - a1 - a2 - a3 - a4
                        if u_hi_n < a3:
                            sw_b = 0
                        else:
                            om_hi = S if u_lo_n < b3 else tbl.omega_upper_interval(u_lo_n, b3, u_hi_n, a3)
                            sw_b = cdiv(mul_pos_hi(C_sw_hi, om_hi) * Q, a3)
                        lin_b = None
                        if (2 * b1 + 2 * D <= th_lo and b1 + 2 * b2 + 2 * D <= th_lo and
                            b1 + b2 + 2 * b3 + 2 * D <= th_lo and b1 + b2 + b3 + 2 * b4 + 2 * D <= th_lo):
                            f_hi = tbl.F_upper(th_lo - b1 - b2 - b3 - b4, b4)
                            lin_b = cdiv(div_pos_hi(f_hi, tbl.eg_lo) * Q, a4)
                        val_hi = lin_b if (lin_b is not None and lin_b < sw_b) else sw_b
                        tot15 += mul_pos_hi(val_hi, w_hi)
        S15_hi = tot15

        # S16'
        m16 = 12 * scale
        m4 = 16 * scale
        pts16 = make_grid(k1_q, k2_q, m16)
        l16 = [log_rat_bounds(pts16[i + 1], pts16[i])[1] for i in range(m16)]
        p4_lo = make_grid(k2_q, tmid_q, m4)
        p4_hi = make_grid(tmid_q, tc_q, m4)
        segs4 = [(p4_lo[k], p4_lo[k + 1], False) for k in range(len(p4_lo) - 1)]
        segs4 += [(p4_hi[k], p4_hi[k + 1], True) for k in range(len(p4_hi) - 1)]
        tot16 = 0
        for a4, b4, check_phi in segs4:
            _, l4 = log_rat_bounds(b4, a4)
            for i3 in range(m16):
                a3, b3 = pts16[i3], pts16[i3 + 1]
                if check_phi and self._phi_status(a3, b3, a4, b4, k1_q) == 0:
                    continue
                for i2 in range(i3 + 1):
                    a2, b2 = pts16[i2], pts16[i2 + 1]
                    th_lo = self.th3_box_lo(a4, b4, a3, b3, a2, b2)
                    for i1 in range(i2 + 1):
                        a1, b1 = pts16[i1], pts16[i1 + 1]
                        mult = {}
                        for idx in (i1, i2, i3):
                            mult[idx] = mult.get(idx, 0) + 1
                        sym_div = 1
                        for cnt in mult.values():
                            if cnt == 2:
                                sym_div *= 2
                            elif cnt == 3:
                                sym_div *= 6
                        w_hi = cdiv(mul_pos_hi(mul_pos_hi(l16[i1], l16[i2]), mul_pos_hi(l16[i3], l4)), sym_div)
                        u_lo_n = Q - b1 - b2 - b3 - b4
                        u_hi_n = Q - a1 - a2 - a3 - a4
                        if u_hi_n < a2:
                            sw_b = 0
                        else:
                            om_hi = S if u_lo_n < b2 else tbl.omega_upper_interval(u_lo_n, b2, u_hi_n, a2)
                            sw_b = cdiv(mul_pos_hi(C_sw_hi, om_hi) * Q, a2)
                        lin_b = None
                        if (2 * b4 + 2 * D <= th_lo and b4 + 2 * b3 + 2 * D <= th_lo and
                            b4 + b3 + 2 * b2 + 2 * D <= th_lo and b4 + b3 + b2 + 2 * b1 + 2 * D <= th_lo):
                            f_hi = tbl.F_upper(th_lo - b4 - b3 - b2 - b1, b1)
                            lin_b = cdiv(div_pos_hi(f_hi, tbl.eg_lo) * Q, a1)
                        val_hi = lin_b if (lin_b is not None and lin_b < sw_b) else sw_b
                        tot16 += mul_pos_hi(val_hi, w_hi)
        S16_hi = tot16

        return {
            "S1": S1_lo, "S2": S2_lo, "S3": S3_lo, "S4": S4_lo, "S5": S5_lo,
            "S6": S6_hi, "S7": S7_hi,
            "S9": s_a, "S10_pure": S910_pure_hi - s_a, "S10_fg": S910_fg_hi - s_a,
            "S15": S15_hi, "S16": S16_hi,
        }


    def _S_p_cell_integral(self, a1, b1, z0_q, G_sw_hi, n2, n3, nq):
        tbl = self.tbl
        D = self.DELTA_Q
        E = self.EPS_Q
        C_sw_hi = div_pos_hi(G_sw_hi, tbl.eg_lo)
        om_hi = tbl.omega_upper_interval(Q - b1, b1, Q - a1, a1)
        inv_diff_hi = cdiv((b1 - a1) * Q * S, a1 * b1)
        best = mul_pos_hi(mul_pos_hi(C_sw_hi, om_hi), inv_diff_hi)

        th_check = self.th1_box_lo(a1, b1)
        if 2 * b1 + 2 * D <= th_check:
            if self.mode == "twin":
                if b1 <= Q // 4 and a1 >= 143000:
                    Qe = Q - 2 * E
                    _, ln_hi = log_rat_bounds(b1 * (Qe - a1), a1 * (Qe - b1))
                    lin0 = cdiv(4 * Q * ln_hi, Qe)
                    if lin0 < best:
                        best = lin0
                elif a1 >= Q // 4:
                    Q2e = 2 * Q - 2 * E
                    _, ln_hi = log_rat_bounds(b1 * (Q2e - 5 * a1), a1 * (Q2e - 5 * b1))
                    lin0 = cdiv(2 * Q * ln_hi, Q - E)
                    if lin0 < best:
                        best = lin0
            else:
                if a1 >= 143000 and b1 <= 213541:
                    Qe = Q - 2 * E
                    _, ln_hi = log_rat_bounds(b1 * (Qe - a1), a1 * (Qe - b1))
                    lin0 = cdiv(4 * Q * ln_hi, Qe)
                    if lin0 < best:
                        best = lin0
                elif a1 == 213541 and b1 == 213542:
                    Qe = Q - 2 * E
                    al, bl = 192 * a1, 41 * Q
                    _, lnl = log_rat_bounds(bl * (192 * Qe - al), al * (192 * Qe - bl))
                    lin_l = cdiv(4 * Q * lnl, Qe)
                    A105 = 105 * Q - 128 * E
                    ar, br = 41 * Q, 192 * b1
                    _, lnr = log_rat_bounds(br * (192 * A105 - 256 * ar), ar * (192 * A105 - 256 * br))
                    lin_r = cdiv(256 * Q * lnr, A105)
                    if lin_l + lin_r < best:
                        best = lin_l + lin_r
                elif a1 >= 213542 and b1 <= 250000:
                    A105 = 105 * Q - 128 * E
                    _, ln_hi = log_rat_bounds(b1 * (A105 - 256 * a1), a1 * (A105 - 256 * b1))
                    lin0 = cdiv(256 * Q * ln_hi, A105)
                    if lin0 < best:
                        best = lin0
                elif a1 >= 250000 and b1 <= 269000:
                    A121 = 121 * Q - 128 * E
                    _, ln_hi = log_rat_bounds(b1 * (A121 - 320 * a1), a1 * (A121 - 320 * b1))
                    lin0 = cdiv(256 * Q * ln_hi, A121)
                    if lin0 < best:
                        best = lin0

        b_cap = Q // 4 if self.mode == "twin" else 260000
        if b1 <= b_cap:
            _, l1_hi = log_rat_bounds(b1, a1)
            if self.mode == "twin":
                cand_z1 = [125000, 135000, 145000, 155000, 165000]
                if a1 <= 170000 and a1 not in cand_z1:
                    cand_z1.append(a1)
            else:
                cand_z1 = [115000, 125000, 130000, 135000, 140000, 145000, 150000, 155000, 160000]
                if a1 <= 165000 and a1 not in cand_z1:
                    cand_z1.append(a1)
            for z1_q in cand_z1:
                if z1_q > a1 or z1_q <= z0_q or b1 + z1_q > 450000:
                    continue
                th_c = self.th_mon_box_lo(a1, b1, z1_q, z1_q, z1_q)
                if 2 * b1 + 2 * D > th_c or b1 + 2 * z1_q + 2 * D > th_c:
                    continue
                err2 = self.z0_bv_error_s(z1_q, z0_q, is_2step=True, max_t1_q=b1)
                pts2 = make_sieve_grid(z0_q, z1_q, n2)
                acc2 = 0
                for j in range(len(pts2) - 1):
                    acc2 += self._int_t2_t3_ub3(a1, b1, pts2[j], pts2[j + 1], z0_q, n3, G_sw_hi, False)
                top_hi = cdiv(Q * S, z1_q) + err2 + acc2
                sub_lo = 0
                if a1 > z1_q:
                    ptsq = make_grid(z1_q, a1, nq)
                    for j in range(len(ptsq) - 1):
                        aq, bq = ptsq[j], ptsq[j + 1]
                        thq = self.th_mon_box_lo(a1, b1, aq, bq, bq, pointwise_ordered=True)
                        if 2 * b1 + 2 * D <= thq and b1 + 2 * bq + 2 * D <= thq:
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


    def compute_S_alpha_profile(self, zb_q, alphas_q, z0_q, G_sw_hi, scale):
        """Returns (S_zb_lo, dict[a_q -> (LB_S_alpha, UB_P3_alpha, LB_pi12_alpha)])."""
        n_s = 60 * scale if self.mode == "twin" else 80 * scale
        n3_s = 16 * scale if self.mode == "twin" else 20 * scale
        S_zb_lo = self.compute_S_lower(zb_q, z0_q, n_s, n3_s, G_sw_hi)
        max_alpha = max(alphas_q)
        if self.mode == "twin":
            base_breaks = [zb_q, 200000, 250000, 285709]
        else:
            base_breaks = [zb_q, 200000, 213541, 213542, 250000, 260000, 269000]
        breaks = sorted(set([b for b in base_breaks if b <= max_alpha] + list(alphas_q)))
        cum_sub = {zb_q: 0}
        running = 0
        for idx in range(len(breaks) - 1):
            sa, sb = breaks[idx], breaks[idx + 1]
            if sb - sa <= 5:
                n_sub, n2_s, n3_sub, nq_s = 1, 2, 2, 2
            elif sb <= 200000:
                n_sub = 32 * scale
                n2_s, n3_sub, nq_s = 24 * scale, 12 * scale, 20 * scale
            elif sb <= 250000:
                if self.mode == "twin":
                    n_sub, n2_s, n3_sub, nq_s = 8, 4, 4, 4
                else:
                    n_sub = max(6, (16 * scale * (sb - sa)) // 40000 + 4)
                    n2_s, n3_sub, nq_s = 12 * scale, 7 * scale, 12 * scale
            else:
                n_sub = max(10, (160 * scale * (sb - sa)) // 40000 + 6)
                n2_s, n3_sub, nq_s = (2, 2, 2) if self.mode == "twin" else (8 * scale, 5 * scale, 8 * scale)
            pts = make_grid(sa, sb, n_sub)
            for k in range(len(pts) - 1):
                running += self._S_p_cell_integral(pts[k], pts[k + 1], z0_q, G_sw_hi, n2_s, n3_sub, nq_s)
            cum_sub[sb] = running

        t13_q = cdiv(Q, 3)
        out = {}
        for a_q in alphas_q:
            lb_S = S_zb_lo - cum_sub[a_q]
            ub_P3 = self.compute_switched_1D_upper(G_sw_hi, a_q, t13_q, "t", 200 * scale)
            out[a_q] = (lb_S, ub_P3, lb_S - ub_P3)
        return S_zb_lo, out


# =============================================================================
# 3. Exact-Q 1D Monotone Hardy-Littlewood P_2 & P_3 Enclosures
# =============================================================================

def fmt_s(v, digits=6):
    """Exact decimal formatting of an integer scaled by S = 10^15, rounded toward -inf (down for v>=0)."""
    neg = v < 0
    a = -v if neg else v
    scale10 = 10 ** digits
    val = cdiv(a * scale10, S) if neg else (a * scale10) // S
    ip = val // scale10
    fp = val % scale10
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


def fmt_s_up(v, digits=6):
    """Exact decimal formatting of an integer scaled by S = 10^15, rounded toward +inf (up for v>=0)."""
    neg = v < 0
    a = -v if neg else v
    scale10 = 10 ** digits
    val = (a * scale10) // S if neg else cdiv(a * scale10, S)
    ip = val // scale10
    fp = val % scale10
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


def frac_to_str(fr, digits=6):
    """Exact decimal formatting of a Fraction rounded toward -inf (safe for lower bounds)."""
    neg = fr < 0
    a = -fr if neg else fr
    scale10 = 10 ** digits
    val = cdiv(a.numerator * scale10, a.denominator) if neg else (a.numerator * scale10) // a.denominator
    ip = val // scale10
    fp = val % scale10
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


def frac_to_str_up(fr, digits=6):
    """Exact decimal formatting of a Fraction rounded toward +inf (safe for upper bounds)."""
    neg = fr < 0
    a = -fr if neg else fr
    scale10 = 10 ** digits
    val = (a.numerator * scale10) // a.denominator if neg else cdiv(a.numerator * scale10, a.denominator)
    ip = val // scale10
    fp = val % scale10
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


def int_P3_1D_bounds(lo_q, hi_q, alpha_box_fn, beta_box_fn, n=240, beta_is_half=False):
    """
    Rigorous exact-Q [lo, hi] (scaled by S) on the positive-slice 2D simplex integral
      I = int_{lo}^{hi} (dt1 / t1) * int_{alpha(t1) <= t2 <= beta(t1)} dt2 / (t2 * (1 - t1 - t2))
        = int_{lo}^{hi} (1 / (t1 * (1 - t1))) * max(0, log(R(t1, alpha(t1), beta(t1)))) dt1,
    where R(t1, a, b) = (b * (1 - t1 - a)) / (a * (1 - t1 - b)) on non-empty slices
    0 < a <= b < 1 - t1 (empty slices with alpha(t1) >= beta(t1) contribute 0, and
    hi_q <= lo_q returns (0, 0)).

    Exact partial derivatives on 0 < a <= b < 1 - t1:
      dR/da < 0  (strictly decreasing in alpha),
      dR/db > 0  (strictly increasing in beta),
      dR/dt1 >= 0 (increasing in t1 since (1 - t1 - a)/(1 - t1 - b) = 1 + (b - a)/(1 - t1 - b)).
    When beta_is_half=True (beta(t1) = (1 - t1)/2), b/(1 - t1 - b) = 1 identically,
    leaving R = (1 - t1 - a) / a, which is strictly decreasing in both t1 and a!

    Pre-factor antiderivative on [a1, b1]:
      int_{a1}^{b1} dt1 / (t1 * (1 - t1)) = log(b1 * (1 - a1) / (a1 * (1 - b1))).

    Precondition for beta_is_half=False: on every sub-cell [a1, b1] of the uniform
    n-grid, the box upper bound bt_hi must satisfy bt_hi < 1 - b1/Q so that
    den_hi = al_lo * (1 - b1/Q - bt_hi) > 0 (if a general decreasing beta(t1)
    violates this per-cell margin on a coarse grid, increase n).
    """
    require(type(beta_is_half) is bool, "beta_is_half must be bool")
    require(type(lo_q) is int and type(hi_q) is int and type(n) is int and 0 < lo_q and hi_q <= Q and n >= 1,
            f"invalid int_P3_1D_bounds domain/grid: [{lo_q}, {hi_q}], n={n}")
    if hi_q <= lo_q:
        return 0, 0
    pts = make_grid(lo_q, hi_q, n)
    tot_lo = 0
    tot_hi = 0
    for i in range(len(pts) - 1):
        a1, b1 = pts[i], pts[i + 1]
        al_lo, al_hi = alpha_box_fn(a1, b1)  # exact Fraction bracket [al_lo, al_hi] of alpha(t1) on [a1, b1]
        require(0 < al_lo <= al_hi, f"invalid alpha bracket in int_P3_1D_bounds: [{al_lo}, {al_hi}]")
        t1_a = Fraction(a1, Q)
        t1_b = Fraction(b1, Q)
        if beta_is_half:
            # R(t1, alpha) = (1 - t1 - alpha) / alpha > 1 iff t1 < 1 - 2*alpha.
            # Clip empty tail t1 >= 1 - 2*al_lo before evaluating log prefactor (avoids pole at b1 = Q).
            t1_cut = Fraction(1) - 2 * al_lo
            if t1_cut <= t1_a:
                continue
            t1_eff_b = t1_b if t1_b < t1_cut else t1_cut
            pref_hi_fr = fdiv(t1_eff_b * (Fraction(1) - t1_a), t1_a * (Fraction(1) - t1_eff_b))
            _, w_hi = log_rat_bounds(pref_hi_fr.numerator, pref_hi_fr.denominator)
            r_hi = fdiv(Fraction(1) - t1_a - al_lo, al_lo)
            if r_hi > 1:
                _, ln_hi = log_rat_bounds(r_hi.numerator, r_hi.denominator)
                tot_hi += mul_pos_hi(w_hi, ln_hi)
            r_lo = fdiv(Fraction(1) - t1_b - al_hi, al_hi)
            if r_lo > 1:
                # r_lo > 1 implies 1 - t1_b > 2*al_hi > 0, so Q - b1 > 0 strictly.
                w_lo, _ = log_rat_bounds(b1 * (Q - a1), a1 * (Q - b1))
                ln_lo, _ = log_rat_bounds(r_lo.numerator, r_lo.denominator)
                tot_lo += mul_pos_lo(w_lo, ln_lo)
        else:
            bt_lo, bt_hi = beta_box_fn(a1, b1)  # exact Fraction bracket [bt_lo, bt_hi] of beta(t1) on [a1, b1]
            require(0 <= bt_lo <= bt_hi, f"invalid beta bracket in int_P3_1D_bounds: [{bt_lo}, {bt_hi}]")
            if bt_hi > al_lo:
                num_hi = bt_hi * (Fraction(1) - t1_b - al_lo)
                den_hi = al_lo * (Fraction(1) - t1_b - bt_hi)
                require(den_hi > 0, "int_P3_1D_bounds den_hi <= 0")
                r_hi = fdiv(num_hi, den_hi)
                if r_hi > 1:
                    _, w_hi = log_rat_bounds(b1 * (Q - a1), a1 * (Q - b1))
                    _, ln_hi = log_rat_bounds(r_hi.numerator, r_hi.denominator)
                    tot_hi += mul_pos_hi(w_hi, ln_hi)
            if bt_lo > al_hi:
                num_lo = bt_lo * (Fraction(1) - t1_a - al_hi)
                den_lo = al_hi * (Fraction(1) - t1_a - bt_lo)
                require(den_lo > 0, "int_P3_1D_bounds den_lo <= 0")
                r_lo = fdiv(num_lo, den_lo)
                if r_lo > 1:
                    w_lo, _ = log_rat_bounds(b1 * (Q - a1), a1 * (Q - b1))
                    ln_lo, _ = log_rat_bounds(r_lo.numerator, r_lo.denominator)
                    tot_lo += mul_pos_lo(w_lo, ln_lo)
    require(tot_lo <= tot_hi, "int_P3_1D_bounds lo > hi")
    return tot_lo, tot_hi

def theta_wf_exact_q(mode, nu_q):
    """
    Exact conservative lower bound (scaled by Q = 10^6) on the pure 2-factor
    well-factorable bilinear distribution level theta_WF(nu) (singleton q_3 = 1)
    at fixed factor exponent nu = nu_q / Q in [1000/Q, 495000/Q]:
      - Twin (Pascadi Prop. 4.4, (2.3a), masked strict block Q_3 = 1/2):
          q1 = nu, q2 = min(1 - 2*nu, (2 - 2*nu)/5)
          => theta_WF(nu) = max(1/2, min((2 + 3*nu)/5, 1 - nu))  [peak 5/8 at 3/8]
      - Goldbach (Package #1 Thm 1, (1.1)+(1.2b), |a| = x, theta = 7/32, closed Q_3 = 1):
          q1 = nu, q2 = min(1 - 2*nu, (121/64 - 2*nu)/5, (105/64 - 2*nu)/4)
          => theta_WF(nu) = max(1/2, nu + q2)                    [peak 233/384 at 151/384]
    Both functions are monotone floors max(1/2, g(nu)) of concave piecewise-linear
    functions g(nu) on [0.001, 0.495], so on any subinterval [nu_lo, nu_hi] subset
    [0.001, 0.495], min_{nu in [nu_lo, nu_hi]} theta_WF(nu) = min(theta_WF(nu_lo), theta_WF(nu_hi)).
    """
    require(type(nu_q) is int and 1000 <= nu_q <= 495000, f"nu_q out of [0.001, 0.495] safe domain: {nu_q}")
    if mode == "twin":
        v1 = (2 * Q + 3 * nu_q) // 5
        v2 = Q - nu_q
        v = v1 if v1 < v2 else v2
    elif mode == "gold":
        q2_1 = Q - 2 * nu_q
        q2_2 = (121 * Q - 128 * nu_q) // 320
        q2_3 = (105 * Q - 128 * nu_q) // 256
        q2 = q2_1
        if q2_2 < q2:
            q2 = q2_2
        if q2_3 < q2:
            q2 = q2_3
        require(q2 > 0, f"gold q2 <= 0 at nu_q={nu_q}")
        v = nu_q + q2
    else:
        require(False, f"unknown mode: {mode}")
    return v if v > Q // 2 else Q // 2


def verify_wf_dispersion_margin_exact(mode, nu_q, eps_wf_q):
    """
    Explicit exact-Q verification that at fixed nu = nu_q / Q (1000 <= nu_q <= 495000)
    and computational margin eps_wf = eps_wf_q / Q in [10^{-4}, 5*10^{-3}]:
      - on the above-1/2 branch (theta_wf_exact_q(mode, nu_q) > Q // 2), taking
        q1 = nu - 2*10^{-5} and q2 = (theta_wf_exact_q(mode, nu_q) - eps_wf_q)/Q - q1
        yields q1 > 0, q2 > 0 (since th_q - nu_q >= 5001 > eps_wf_q - 20) and satisfies
        every inequality of Pascadi Prop. 4.4 (2.3a) (Twin) or Package #1 Thm 1
        (1.1)+(1.2b) (Goldbach, |a| = x, theta = 7/32) with strict analytic slack
        >= 19*eta (eta = 10^{-6});
      - on the 1/2 plateau (theta_wf_exact_q == Q // 2), Bombieri-Vinogradov /
        Iwaniec-Kowalski Thm 17.4 yields positive fallback level 1/2 - eps_wf > 0.
    """
    require(type(eps_wf_q) is int and 100 <= eps_wf_q <= 5000, "eps_wf_q must be int in [100, 5000]")
    th_q = theta_wf_exact_q(mode, nu_q)
    if th_q == Q // 2:
        # Fallback to Bombieri-Vinogradov / Iwaniec-Kowalski Thm 17.4 (1/2 - eps_wf)
        return
    nu = Fraction(nu_q, Q)
    q1 = nu - Fraction(20, Q)
    q2 = Fraction(th_q - eps_wf_q, Q) - q1
    eta = Fraction(1, Q)  # 10^{-6}
    reserve = 19 * eta
    require(q1 > 0 and q2 > 0, f"non-positive (q1, q2) at nu_q={nu_q}")
    require(q1 <= nu - eta - reserve, "Q1 < N*x^{-eta} with 19*eta reserve failed")
    if mode == "twin":
        require(2 * nu + q2 <= 1 - 15 * eta - reserve, "Pascadi (2.3a)b with 19*eta reserve failed")
        require(2 * nu + 5 * q2 <= 2 - 40 * eta - reserve, "Pascadi (2.3a)c with 19*eta reserve failed")
    else:
        th_ks = Fraction(7, 32)
        require(2 * nu + q2 <= 1 - 8 * eta - reserve, "Pkg#1 (1.1b) with 19*eta reserve failed")
        require(fdiv(th_ks, Fraction(2)) + nu + q1 + 5 * q2 <= 2 - 15 * eta - reserve, "Pkg#1 (1.2b1) with 19*eta reserve failed")
        require(fdiv(th_ks, Fraction(2)) + Fraction(1, 4) + nu + q1 + 4 * q2 <= 2 - 15 * eta - reserve, "Pkg#1 (1.2b2) with 19*eta reserve failed")


def cell_bilin_C_upper_s(mode, a1, b1, a2, b2, C_sw_hi, eps_wf_q=100):
    """
    Exact conservative upper bound (scaled by S) on the P_3 switching constant on
    the clipped cell (t1, t2) in [a1/Q, b1/Q] x [a2/Q, b2/Q] (with t1 <= t2 <= t3 = 1-t1-t2),
    taking min(C_sw_hi, ceil(2 / (best_th_eff))) over all 4 decoupled bilinear groupings:
      u = p1 (nu in [a1, b1]),
      u = p2 (nu in [a2, b2]),
      u = p1*p2 (nu in [a1 + a2, b1 + b2]),
      u = p3 (nu in [max(a2, Q - b1 - b2), Q - a1 - a2]).
    """
    require(mode in ("twin", "gold"), f"unknown mode: {mode}")
    require(type(eps_wf_q) is int and 100 <= eps_wf_q <= 5000, f"eps_wf_q must be int in [100, 5000], got {eps_wf_q}")
    require(type(C_sw_hi) is int and C_sw_hi > 0, f"C_sw_hi must be positive int, got {C_sw_hi}")
    k1_min_q = 87700 if mode == "twin" else 85000
    require(all(type(v) is int for v in (a1, b1, a2, b2)) and k1_min_q <= a1 <= b1 <= a2 <= b2 and b1 + 2 * b2 <= Q,
            f"invalid rough ordered P_3 cell bounds: [{a1},{b1}] x [{a2},{b2}]")
    t3_lo = Q - b1 - b2
    if a2 > t3_lo:
        t3_lo = a2
    t3_hi = Q - a1 - a2
    cands = [
        (a1, b1),
        (a2, b2),
        (a1 + a2, b1 + b2),
        (t3_lo, t3_hi),
    ]
    best_th = Q // 2 - eps_wf_q
    for nu_lo, nu_hi in cands:
        if 1000 <= nu_lo <= nu_hi <= 495000:
            v_lo = theta_wf_exact_q(mode, nu_lo)
            v_hi = theta_wf_exact_q(mode, nu_hi)
            th_eff = (v_lo if v_lo < v_hi else v_hi) - eps_wf_q
            if th_eff > best_th:
                best_th = th_eff
    require(best_th > 0, "best_th <= 0")
    c_bilin = cdiv(2 * Q * S, best_th)
    return c_bilin if c_bilin < C_sw_hi else C_sw_hi


def integrate_bilin_P3_region(mode, a1_q, b1_q, alpha_mode, beta_cap_q, C_sw_hi, n1, n2,
                              eps_wf_q=100, b1_in_q=None, alpha_in_q=None, beta_in_q=None):
    """
    Rigorous exact-Q enclosure (h3_lo, h3_hi, u3_bilin_hi) scaled by S on the positive-slice
    2D simplex integrals (empty slices with alpha(t1) >= min((1-t1)/2, beta_cap) contribute 0,
    and b1_q <= a1_q returns (0, 0, 0)):
      H_3 = int_{a1}^{b1} int_{alpha(t1) <= t2 <= min((1-t1)/2, beta_cap)} dt2 dt1 / (t1*t2*(1-t1-t2)),
      U_3 = int_{a1}^{b1} int_{alpha(t1) <= t2 <= min((1-t1)/2, beta_cap)} C_cell(t1, t2) dt2 dt1 / (t1*t2*(1-t1-t2)),
    using the exact disjoint-interior saving identity:
      U_3 <= C_sw_hi * H_3^{1D,hi} - sum_{R_k^o subset D_in} (C_sw_hi - C_cell(R_k)) * mu^{lo}(R_k),
    where outer endpoints (a1_q, b1_q, alpha_mode, beta_cap_q) conservatively enclose D for H_3^{1D,hi},
    and nested inner endpoints (a1_q, b1_in_q, alpha_in_q, beta_in_q) define D_in subseteq D subseteq D_out
    (handling 1/3 outward vs inward cleanly!) for BOTH H_3^{1D,lo} and the subtracted interior saving.
    """
    require(mode in ("twin", "gold"), f"unknown mode: {mode}")
    require(type(eps_wf_q) is int and 100 <= eps_wf_q <= 5000, f"eps_wf_q must be int in [100, 5000], got {eps_wf_q}")
    require(all(type(v) is int for v in (a1_q, b1_q, C_sw_hi, n1, n2)) and C_sw_hi > 0 and n1 >= 1 and n2 >= 1,
            "invalid integer arguments, C_sw_hi, or grid counts")
    require(alpha_mode == "t1" or type(alpha_mode) is int, f"invalid alpha_mode type: {alpha_mode}")
    require(beta_cap_q is None or type(beta_cap_q) is int, f"invalid beta_cap_q type: {beta_cap_q}")
    require(b1_in_q is None or type(b1_in_q) is int, f"invalid b1_in_q type: {b1_in_q}")
    require(alpha_in_q is None or alpha_in_q == "t1" or type(alpha_in_q) is int, f"invalid alpha_in_q type: {alpha_in_q}")
    require(beta_in_q is None or type(beta_in_q) is int, f"invalid beta_in_q type: {beta_in_q}")
    if b1_q <= a1_q:
        return 0, 0, 0
    k1_min_q = 87700 if mode == "twin" else 85000
    require(a1_q >= k1_min_q, f"t1 lower endpoint a1_q={a1_q} below roughness cutoff k1={k1_min_q}")
    b1_use = b1_q if b1_in_q is None else b1_in_q
    al_in_use = alpha_mode if alpha_in_q is None else alpha_in_q
    bt_in_use = beta_cap_q if beta_in_q is None else beta_in_q
    require(type(b1_use) is int and b1_use <= b1_q, f"inner b1_in_q={b1_use} invalid for outer b1_q={b1_q}")
    if b1_use > a1_q:
        require(b1_use <= Q // 3, f"inner b1_in_q={b1_use} exceeds 1/3 simplex ceiling")
    if alpha_mode == "t1":
        require(al_in_use == "t1", f"inner alpha_in_q={al_in_use} incompatible with outer 't1'")
    else:
        require(type(alpha_mode) is int and k1_min_q <= alpha_mode < Q, f"outer alpha_mode={alpha_mode} out of [k1, Q)")
        require(type(al_in_use) is int and alpha_mode <= al_in_use < Q, f"inner alpha_in_q={al_in_use} invalid for outer alpha_mode={alpha_mode}")
        if b1_use > a1_q:
            require(al_in_use >= b1_use, f"unordered inner P_3 domain: alpha_in_q={al_in_use} < b1_in_q={b1_use}")
    if beta_cap_q is not None:
        require(type(beta_cap_q) is int and 0 < beta_cap_q <= Q, f"outer beta_cap_q={beta_cap_q} out of (0, Q]")
        require(type(bt_in_use) is int and 0 < bt_in_use <= beta_cap_q, f"inner beta_in_q={bt_in_use} invalid for outer beta_cap_q={beta_cap_q}")
    elif bt_in_use is not None:
        require(type(bt_in_use) is int and 0 < bt_in_use <= Q, f"inner beta_in_q={bt_in_use} out of (0, Q]")
    # 1. Exact 1D upper bound on H_3(D_out) and lower bound on H_3(D_in)
    #    Split capped beta = min((1 - t1)/2, cap) cleanly at t1_cross = Q - 2*cap
    #    so the half-boundary branch handles t1 >= t1_cross with zero artificial pole.
    def eval_1d_capped(a_lo, b_hi, al_box, cap_q, n_seg):
        if b_hi <= a_lo:
            return 0, 0
        if cap_q is None:
            return int_P3_1D_bounds(a_lo, b_hi, al_box, None, n=n_seg, beta_is_half=True)
        t_cross = Q - 2 * cap_q
        lo_tot, hi_tot = 0, 0
        cap_hi_t1 = b_hi if b_hi < t_cross else t_cross
        if cap_hi_t1 > a_lo:
            cap_fr = Fraction(cap_q, Q)
            l1, h1 = int_P3_1D_bounds(a_lo, cap_hi_t1, al_box, lambda a, b: (cap_fr, cap_fr), n=n_seg, beta_is_half=False)
            lo_tot += l1
            hi_tot += h1
        half_lo_t1 = a_lo if a_lo > t_cross else t_cross
        if b_hi > half_lo_t1:
            l2, h2 = int_P3_1D_bounds(half_lo_t1, b_hi, al_box, None, n=n_seg, beta_is_half=True)
            lo_tot += l2
            hi_tot += h2
        return lo_tot, hi_tot

    if alpha_mode == "t1":
        al_box_out = lambda a, b: (Fraction(a, Q), Fraction(b, Q))
    else:
        al_c = Fraction(alpha_mode, Q)
        al_box_out = lambda a, b: (al_c, al_c)
    _, h3_1d_hi = eval_1d_capped(a1_q, b1_q, al_box_out, beta_cap_q, 4 * n1)

    if b1_use <= a1_q:
        h3_1d_lo = 0
    else:
        if al_in_use == "t1":
            al_box_in = lambda a, b: (Fraction(a, Q), Fraction(b, Q))
        else:
            al_ci = Fraction(al_in_use, Q)
            al_box_in = lambda a, b: (al_ci, al_ci)
        h3_1d_lo, _ = eval_1d_capped(a1_q, b1_use, al_box_in, bt_in_use, 4 * n1)
    require(h3_1d_lo <= h3_1d_hi, "h3_1d_lo > h3_1d_hi")

    # 2. Exact lower bound on the saving over rectangles R_k subseteq cl(D_in)
    #    with pairwise-disjoint open interiors R_k^o subset D_in
    saving_lo = 0
    if b1_use > a1_q:
        pts1 = make_grid(a1_q, b1_use, n1)
        for i in range(len(pts1) - 1):
            x1, y1 = pts1[i], pts1[i + 1]
            w1_lo, _ = log_rat_bounds(y1 * (Q - x1), x1 * (Q - y1))
            in_lo2_q = y1 if al_in_use == "t1" else al_in_use
            in_hi2_q = (Q - y1) // 2
            if bt_in_use is not None and bt_in_use < in_hi2_q:
                in_hi2_q = bt_in_use
            if in_hi2_q <= in_lo2_q:
                continue
            pts2 = make_grid(in_lo2_q, in_hi2_q, n2)
            for j in range(len(pts2) - 1):
                x2, y2 = pts2[j], pts2[j + 1]
                c_cell = cell_bilin_C_upper_s(mode, x1, y1, x2, y2, C_sw_hi, eps_wf_q=eps_wf_q)
                if c_cell >= C_sw_hi:
                    continue
                diff_c = C_sw_hi - c_cell
                num_r = y2 * (Q - x1 - x2)
                den_r = x2 * (Q - x1 - y2)
                require(den_r > 0 and num_r > den_r, "interior cell R_lo invalid")
                ln_lo, _ = log_rat_bounds(num_r, den_r)
                mass_lo = mul_pos_lo(w1_lo, ln_lo)
                saving_lo += mul_pos_lo(diff_c, mass_lo)

    base_hi = mul_pos_hi(C_sw_hi, h3_1d_hi)
    if base_hi == 0:
        require(saving_lo == 0, "positive saving on empty region")
        return 0, 0, 0
    require(saving_lo < base_hi, "saving_lo >= base_hi")
    return h3_1d_lo, h3_1d_hi, base_hi - saving_lo




# =============================================================================
# 6. 12-Variable Non-Sign-Separated Cones & 21-Bin Witnessed Farkas Engine
# =============================================================================

def eval_monotone_P2_K_and_J_12(w_vec_12, k1_q, k2_q, tc_q, tsp_q):
    """
    For any 12-var weight vector
      w = (c0, c1, c2, c3, c4, c5, c6, c7, c9, c10, c15, c16)
    with c0 + c1 + c2 == 1 and monotone non-decreasing P_2 weights on rough squarefree
    n = p1*p2 in (x^{99/100}, x] (p2 > x^{1/3}):
      w0 = c1 - c6            on [k1, k2),
      w1 = c1 + c2 - c6       on [k2, 1/4),
      w2 = c0 + c1 + c2 - c7  on [1/4, tc),
      w3 = c0 + c1 + c2 - c9  on [tc, tsp),
      w4 = c0 + c1 + c2 - c10 on [tsp, 1/3),
      w5 = c0 + c1 + c2 == 1  on [1/3, 1/2],
    with 0 <= w0 <= w1 <= w2 <= w3 <= w4 <= w5 == 1:
      - Effective annulus exponent a_fr (exact unscaled Fraction) jumps to the left
        endpoint of the first bin with strictly positive P_2 weight (k1, k2, 1/4, tc, tsp, or 1/3).
    Returns (a_fr, K_exact, J_lo, J_hi, p2_w).
    """
    require(len(w_vec_12) == 12 and all(isinstance(v, (int, Fraction)) and not isinstance(v, bool) for v in w_vec_12),
            "w_vec_12 must have 12 exact int/Fraction coordinates")
    require(all(type(v) is int for v in (k1_q, k2_q, tc_q, tsp_q))
            and 0 < k1_q < k2_q < 250000 < tc_q < tsp_q < Q // 3,
            f"invalid partition breakpoints: {(k1_q, k2_q, tc_q, tsp_q)}")
    w = [Fraction(v) for v in w_vec_12]
    require(all(v >= 0 for v in w), "w_vec_12 must be non-negative")
    require(w[0] + w[1] + w[2] == 1, "c0 + c1 + c2 must equal 1")
    w0 = w[1] - w[6]
    w1 = w[1] + w[2] - w[6]
    w2 = Fraction(1) - w[7]
    w3 = Fraction(1) - w[8]
    w4 = Fraction(1) - w[9]
    w5 = Fraction(1)
    p2_w = (w0, w1, w2, w3, w4, w5)
    require(w0 >= 0 and w0 <= w1 <= w2 <= w3 <= w4 <= w5, f"P_2 weights not non-negative monotone: {p2_w}")

    k1 = Fraction(k1_q, Q)
    k2 = Fraction(k2_q, Q)
    t14 = Fraction(1, 4)
    tc = Fraction(tc_q, Q)
    tsp = Fraction(tsp_q, Q)
    t13 = Fraction(1, 3)

    edges_fr = (k1, k2, t14, tc, tsp, t13)
    a_fr = t13
    for idx_e in range(6):
        if p2_w[idx_e] > 0:
            a_fr = edges_fr[idx_e]
            break

    bins = [
        (k1, k2, w0),
        (k2, t14, w1),
        (t14, tc, w2),
        (tc, tsp, w3),
        (tsp, t13, w4),
    ]
    K_exact = Fraction(0)
    J_lo = Fraction(0)
    J_hi = Fraction(0)
    for a, b, wv in bins:
        if wv == 0:
            continue
        for lo, hi in ((a, b), (1 - b, 1 - a)):
            rat = fdiv(Fraction(1), 1 - hi) - fdiv(Fraction(1), 1 - lo)
            K_exact += 4 * wv * rat
            arg = fdiv(hi * (1 - lo), lo * (1 - hi))
            ln_lo, ln_hi = log_rat_bounds(arg.numerator, arg.denominator)
            J_lo += 8 * wv * (Fraction(ln_lo, S) + rat)
            J_hi += 8 * wv * (Fraction(ln_hi, S) + rat)
    lo_c, hi_c = t13, Fraction(2, 3)
    rat_c = fdiv(Fraction(1), 1 - hi_c) - fdiv(Fraction(1), 1 - lo_c)
    K_exact += 4 * w5 * rat_c
    arg_c = fdiv(hi_c * (1 - lo_c), lo_c * (1 - hi_c))
    ln_c_lo, ln_c_hi = log_rat_bounds(arg_c.numerator, arg_c.denominator)
    J_lo += 8 * w5 * (Fraction(ln_c_lo, S) + rat_c)
    J_hi += 8 * w5 * (Fraction(ln_c_hi, S) + rat_c)
    require(K_exact > 0 and 0 < J_lo <= J_hi, "K/J bounds invalid")
    return a_fr, K_exact, J_lo, J_hi, p2_w

def verify_primal_weight_12_and_bilin_U3(mode, k1_q, k2_q, tc_q, tsp_q, w_vec_12, all_ge4_rows,
                                         C_sw_hi, scale, eps_wf_q=100, bilin_cache=None):
    """
    Exhaustively verify a 12-variable non-sign-separated weight
      w = (c0, c1, c2, c3, c4, c5, c6, c7, c9, c10, c15, c16) >= 0, c0 + c1 + c2 == 1:
      1. W_w(n) <= 0 on ALL rough squarefree Omega(n) >= 4 in [1, x] (hi_cut = 0, 4 corners);
      2. Monotone non-negative P_2 weights (0 <= w0 <= ... <= w5 == 1), exact (a_fr, K_exact),
         and certified bracket [J_lo, J_hi] (with J_hi used for eps_*);
      3. Free Phi-absorption on bin (0, 2, 5): W_w((0, 2, 5); Phi = 1) <= 0, eliminating
         any Phi-wall on P_3 (so W_w^+(p1*p2*p3) == 0 identically on all of bin (0, 2)!);
      4. Finite-x majorant on P_3 cap (x^{99/100}, x] (c7, c9, c10 >= 0 => moving p3 from
         bin 4 to bin 5 increases W_w, so max(0, W_w(p1*p2*p3)) <= max(0, W_w((b1,b2,5); Phi=0)));
      5. Fixed-nu 2D bilinear P_3 upper bound U3_bilin_hi_fr over ONLY the strictly positive
         P_3 bins (reusing cached bin integrals across weights sharing the same mode & grid).
    Returns dict with exact Fraction fields.
    """
    require(mode in ("twin", "gold"), f"unknown mode: {mode}")
    require(len(w_vec_12) == 12 and all(isinstance(v, (int, Fraction)) and not isinstance(v, bool) for v in w_vec_12),
            "w_vec_12 must have 12 exact int/Fraction coordinates")
    w = [Fraction(v) for v in w_vec_12]
    require(all(v >= 0 for v in w) and w[0] + w[1] + w[2] == 1, "w_vec_12 normalization invalid")

    # 1. Exhaustive Omega >= 4 check (hi_cut = 0, both Phi = 0/1)
    max_ge4 = None
    for r12 in all_ge4_rows:
        val = sum(Fraction(r12[j]) * w[j] for j in range(12))
        if max_ge4 is None or val > max_ge4:
            max_ge4 = val
    require(max_ge4 is not None and max_ge4 <= 0, f"Omega>=4 violation: max={max_ge4}")

    # 2. Monotone P_2 weights, exact (a_fr, K_exact), and certified bracket [J_lo, J_hi]
    a_fr, K_exact, J_lo, J_hi, p2_w = eval_monotone_P2_K_and_J_12(w, k1_q, k2_q, tc_q, tsp_q)

    # 3. Free Phi-absorption check on bin (0, 2, 5) at Phi = 1 (s0=0, s1=1, s2=0, s5=1, s6=1, s7=1)
    c0, c1, c2, c3, c4, c5, c6, c7, c9, c10, c15, c16 = w
    phi1_val = c1 + c5 - c6 - c7
    require(phi1_val <= 0, f"Phi-absorption failed on bin (0,2,5) at Phi=1: {phi1_val}")

    # 4-5. Evaluate all 20 P_3 bins (b1, b2, 5) at Phi = 0 and integrate positive bins bilinearly
    t13_lo = Q // 3
    t13_hi = cdiv(Q, 3)
    bin_lo_out = [k1_q, k2_q, 250000, tc_q, tsp_q, t13_lo]
    bin_hi_out = [k2_q, 250000, tc_q, tsp_q, t13_hi, Q]
    bin_lo_in  = [k1_q, k2_q, 250000, tc_q, tsp_q, t13_hi]
    bin_hi_in  = [k2_q, 250000, tc_q, tsp_q, t13_lo, Q]

    tot_h3_lo = Fraction(0)
    tot_h3_hi = Fraction(0)
    tot_u3_bilin = Fraction(0)
    n_pos = 0
    n_zero = 0
    n_neg = 0
    pos_list = []
    neg_list = []
    n1 = 40 * scale
    n2 = 32 * scale

    for b1 in range(5):
        for b2 in range(b1, 6):
            if bin_lo_out[b1] + 2 * bin_lo_out[b2] >= Q:
                continue
            seq = (b1, b2, 5)
            s0 = 1 if b1 >= 2 else 0
            s1 = 1
            s2 = 1 if b1 >= 1 else 0
            n0 = (1 if b1 == 0 else 0) + (1 if b2 == 0 else 0)
            s3 = (n0 * (n0 - 1)) // 2
            n1a = (1 if b1 == 1 else 0) + (1 if b2 == 1 else 0)
            s4 = n0 * n1a
            s6 = sum(1 for x in seq if x in (0, 1))
            s7 = sum(1 for x in seq if x == 2)
            s9 = sum(1 for x in seq if x == 3)
            s10 = sum(1 for x in seq if x == 4)
            W_val = c0 * s0 + c1 * s1 + c2 * s2 + c3 * s3 + c4 * s4 - c6 * s6 - c7 * s7 - c9 * s9 - c10 * s10
            if W_val < 0:
                n_neg += 1
                neg_list.append(((b1, b2), W_val))
                continue
            if W_val == 0:
                n_zero += 1
                continue
            n_pos += 1
            pos_list.append(((b1, b2), W_val))
            alpha_mode = "t1" if b2 == b1 else bin_lo_out[b2]
            alpha_in = "t1" if b2 == b1 else bin_lo_in[b2]
            beta_cap = None if b2 == 5 else bin_hi_out[b2]
            beta_in = None if b2 == 5 else bin_hi_in[b2]
            cache_key = (mode, bin_lo_out[b1], bin_hi_out[b1], alpha_mode, beta_cap,
                         C_sw_hi, n1, n2, eps_wf_q, bin_hi_in[b1], alpha_in, beta_in)
            if bilin_cache is not None and cache_key in bilin_cache:
                h_lo_s, h_hi_s, u_hi_s = bilin_cache[cache_key]
            else:
                h_lo_s, h_hi_s, u_hi_s = integrate_bilin_P3_region(
                    mode, bin_lo_out[b1], bin_hi_out[b1], alpha_mode, beta_cap, C_sw_hi, n1, n2,
                    eps_wf_q=eps_wf_q, b1_in_q=bin_hi_in[b1], alpha_in_q=alpha_in, beta_in_q=beta_in
                )
                if bilin_cache is not None:
                    bilin_cache[cache_key] = (h_lo_s, h_hi_s, u_hi_s)
            tot_h3_lo += W_val * Fraction(h_lo_s, S)
            tot_h3_hi += W_val * Fraction(h_hi_s, S)
            tot_u3_bilin += W_val * Fraction(u_hi_s, S)

    require(tot_h3_lo > 0 and tot_h3_lo <= tot_h3_hi and tot_u3_bilin > 0, "P_3+ bounds invalid")
    return {
        "max_ge4": max_ge4,
        "phi1_val": phi1_val,
        "a_fr": a_fr,
        "K_exact": K_exact,
        "J_lo": J_lo,
        "J_hi": J_hi,
        "p2_w": p2_w,
        "H3_lo": tot_h3_lo,
        "H3_hi": tot_h3_hi,
        "U3_bilin": tot_u3_bilin,
        "n_pos": n_pos,
        "n_zero": n_zero,
        "n_neg": n_neg,
        "pos_list": pos_list,
        "neg_list": neg_list,
    }

def build_b_vec_12(terms, s0_lo_s, use_fg):
    s10 = terms["S10_fg"] if use_fg else terms["S10_pure"]
    return [
        Fraction(s0_lo_s, S),
        Fraction(terms["S1"], S), Fraction(terms["S2"], S), Fraction(terms["S3"], S),
        Fraction(terms["S4"], S), Fraction(terms["S5"], S),
        -Fraction(terms["S6"], S), -Fraction(terms["S7"], S),
        -Fraction(terms["S9"], S), -Fraction(s10, S),
        -Fraction(terms["S15"], S), -Fraction(terms["S16"], S),
    ]



# =============================================================================
# 7. Package #41 Exact-Q Primitives: C_an Euler Product & Character Arithmetic
# =============================================================================

def compute_C_an_bounds(P_max=50000):
    """
    Rigorous exact-Q bracket (C_an_lo, C_an_hi) on the uniform anomalous-prime Euler product
      C_an := prod_{p > 2} (1 + 1 / (p*(p - 1))) / (1 - 1 / (p - 1)^2)
            = prod_{p > 2} ((p - 1) * (p^2 - p + 1)) / (p^2 * (p - 2)).
    For every prime p > P_max (P_max >= 5):
      1 < ((p - 1)*(p^2 - p + 1)) / (p^2*(p - 2))
        = 1 + (2*p - 1) / (p^2*(p - 2))
        < 1 + 2 / ((p - 2)*(p - 1)),
    since (2*p - 1)*(p - 1) = 2*p^2 - 3*p + 1 < 2*p^2.
    Using log(1 + u) < u for u > 0 and telescoping over all integers n > P_max:
      0 < sum_{p > P_max} log(factor(p)) < sum_{n >= P_max + 1} 2 / ((n - 2)*(n - 1)) = 2 / (P_max - 1),
    giving 1 < prod_{p > P_max} factor(p) < exp(2 / (P_max - 1)).
    """
    require(type(P_max) is int and P_max >= 100, "P_max must be int >= 100")
    sieve = bytearray([1]) * (P_max + 1)
    sieve[0] = 0
    sieve[1] = 0
    p = 2
    while p * p <= P_max:
        if sieve[p]:
            sieve[p * p : P_max + 1 : p] = bytearray(len(sieve[p * p : P_max + 1 : p]))
        p += 1

    lo_s = S
    hi_s = S
    n_odd_primes = 0
    for q in range(3, P_max + 1, 2):
        if sieve[q]:
            num = (q - 1) * (q * q - q + 1)
            den = q * q * (q - 2)
            lo_s = (lo_s * num) // den
            hi_s = cdiv(hi_s * num, den)
            n_odd_primes += 1

    # Tail factor < exp(2 / (P_max - 1))
    x_tail_lo = (2 * S) // (P_max - 1)
    x_tail_hi = cdiv(2 * S, P_max - 1)
    _, exp_tail_hi = exp_bounds_pos(x_tail_lo, x_tail_hi)
    tot_hi_s = mul_pos_hi(hi_s, exp_tail_hi)
    c_lo = Fraction(lo_s, S)
    c_hi = Fraction(tot_hi_s, S)
    require(Fraction(19, 10) < c_lo <= c_hi < Fraction(2), f"C_an bounds out of range: [{c_lo}, {c_hi}]")
    return c_lo, c_hi, n_odd_primes


def is_fundamental_discriminant(D):
    """Exact integer predicate for non-trivial fundamental discriminants D (|D| >= 3)."""
    require(type(D) is int, "D must be int")
    if D == 1 or abs(D) < 3:
        return False
    m = abs(D)
    if D % 4 == 1:
        p = 2
        while p * p <= m:
            if m % (p * p) == 0:
                return False
            p += 1
        return True
    if D % 4 == 0:
        r = D // 4
        if (r % 4) not in (2, 3):
            return False
        ar = abs(r)
        p = 2
        while p * p <= ar:
            if ar % (p * p) == 0:
                return False
            p += 1
        return True
    return False


def kronecker_symbol(D, n):
    """Exact integer Kronecker symbol (D / n) for fundamental discriminant D and int n >= 0."""
    require(type(D) is int and type(n) is int and n >= 0, "kronecker_symbol expects int D and int n >= 0")
    if n == 0:
        return 1 if abs(D) == 1 else 0
    res = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0:
            return 0
        if D % 8 in (3, 5):
            res = -res
    a = D % n
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def gcd_int(a, b):
    """Exact Euclidean gcd for non-negative integers."""
    a = abs(a)
    b = abs(b)
    while b:
        a, b = b, a % b
    return a

def factor_odd_squarefree(r):
    """Return sorted list of prime divisors of positive odd squarefree integer r."""
    require(type(r) is int and r >= 1 and r % 2 == 1, "expected positive odd int")
    primes = []
    t = r
    p = 3
    while p * p <= t:
        if t % p == 0:
            primes.append(p)
            t //= p
            require(t % p != 0, f"not squarefree at p={p}")
        p += 2
    if t > 1:
        primes.append(t)
    return primes

def nu_loc_gold_formula_exact(D, N):
    """
    Exact closed-form multiplicative formula for Binary Goldbach Siegel-zero secondary local average:
      nu_loc^Gold(chi_D; N) := (1 / phi(q)) * sum_{a mod q} chi_D(a) * chi_D(N - a)
    for any primitive real character chi_D mod q (q = |D| >= 3) and any even integer N >= 2.
    """
    require(type(N) is int and N >= 2 and N % 2 == 0, "Goldbach N must be even int >= 2")
    q = abs(D)
    e2 = 0
    r = q
    while r % 2 == 0:
        r //= 2
        e2 += 1
    if e2 == 0:
        f2 = Fraction(1)
    elif e2 == 2:
        f2 = Fraction(1) if (N % 4 == 2) else Fraction(-1)
    elif e2 == 3:
        D_odd = r if (r % 4 == 1) else -r
        D_8 = D // D_odd
        require(D_8 in (8, -8), f"unexpected 2-adic disc D_8={D_8} for D={D}")
        if N % 4 == 2:
            f2 = Fraction(0)
        elif N % 8 == 4:
            f2 = Fraction(-1) if D_8 == 8 else Fraction(1)
        else:
            f2 = Fraction(1) if D_8 == 8 else Fraction(-1)
    else:
        require(False, f"invalid 2-adic valuation e2={e2} for fundamental disc D={D}")

    prod = f2
    for p in factor_odd_squarefree(r):
        s_m1 = 1 if (p % 4 == 1) else -1
        if N % p == 0:
            prod *= Fraction(s_m1)
        else:
            prod *= Fraction(-s_m1, p - 1)
    return prod

def verify_14var_chen_goldbach_4corner(w_vec_14, k1, k2, tc, tsp, hi_cut, conservative_s13):
    """
    Exhaustive exact-Q 4-corner Omega >= 3 sign verification for a 14-variable Chen weight
      w = (c1, c2, c3, c4, c5, c6, c7, c9, c10, c12, c13, c14, c15, c16) >= 0, c1 + c2 == 1.
    Uses exact 4 corners (phi_A, phi_B) in {0, 1}^2 for the (S5, S16) Phi-assignment on every
    rough squarefree signature seq of length r >= 3 with sum(lo6(b)) < 1 and sum(hi6(b)) > hi_cut.
    Also verifies pointwise W(n) <= 1_{P^-(n) >= N^a} on all rough squarefree P_1, P_2, Omega >= 3!
    """
    require(len(w_vec_14) == 14 and all(isinstance(v, Fraction) and v >= 0 for v in w_vec_14),
            "w_vec_14 must be 14 non-negative Fractions")
    require(w_vec_14[0] + w_vec_14[1] == 1, "c1 + c2 must equal 1")
    lo6 = [k1, k2, Fraction(1, 4), tc, tsp, Fraction(1, 3)]
    hi6 = [k2, Fraction(1, 4), tc, tsp, Fraction(1, 3), Fraction(1)]

    # Check P_2 bins (6 bins)
    c1, c2, c3, c4, c5, c6, c7, c9, c10, c12, c13, c14, c15, c16 = w_vec_14
    p2_w = (c1 - c6, c1 + c2 - c6, Fraction(1) - c7, Fraction(1) - c9, Fraction(1) - c10, Fraction(1))
    require(p2_w[0] >= 0 and p2_w[0] <= p2_w[1] <= p2_w[2] <= p2_w[3] <= p2_w[4] <= p2_w[5] == 1,
            f"14-var P_2 weights not monotone in [0,1]: {p2_w}")
    # Determine effective annulus exponent a_fr
    edges = [k1, k2, Fraction(1, 4), tc, tsp, Fraction(1, 3)]
    a_fr = None
    for idx_e in range(6):
        if p2_w[idx_e] > 0:
            a_fr = edges[idx_e]
            break
    require(a_fr is not None, "all P_2 weights zero")

    max_ge3 = None
    n_rows = 0

    def rec(min_c, seq, s_lo, s_hi):
        nonlocal max_ge3, n_rows
        r = len(seq)
        if r >= 3:
            if s_hi > hi_cut:
                s1 = 1
                s2 = 1 if seq[0] >= 1 else 0
                n0 = sum(1 for x in seq if x == 0)
                s3 = (n0 * (n0 - 1)) // 2
                n1a = sum(1 for x in seq if x == 1)
                s4 = n0 * n1a
                n1b = sum(1 for x in seq if x == 2)
                nA = n0 if n0 < 2 else 2
                nB = (n0 - 2) if n0 > 2 else 0
                s6 = n0 + n1a
                s7 = n1b
                s9 = sum(1 for x in seq if x == 3)
                s10 = sum(1 for x in seq if x == 4)
                s15 = ((n0 - 2) * (n0 - 3)) // 2 if n0 >= 4 else 0
                s16_a = nB * n1a

                # Exact Wu/Chen S12, S13, S14 multiplicities (matching frozen Package #39):
                #   S12: r >= 3, seq[0] <= 4, seq[1] == 5
                #   S13: r == 3, seq[0] in (1, 2), seq[1] >= 3 (all-size requires lo[0]+lo[1]+2*lo[2] >= 1)
                #   S14: r >= 3, seq[0] >= 3
                s12 = 1 if (r >= 3 and seq[0] <= 4 and seq[1] == 5) else 0
                if conservative_s13:
                    s13 = 1 if (r == 3 and seq[0] in (1, 2) and seq[1] >= 3
                                and lo6[seq[0]] + lo6[seq[1]] + 2 * lo6[seq[2]] >= Fraction(1)) else 0
                else:
                    s13 = 1 if (r == 3 and seq[0] in (1, 2) and seq[1] >= 3) else 0
                s14 = 1 if (r >= 3 and seq[0] >= 3) else 0

                base_val = (
                    c1 * s1 + c2 * s2 + c3 * s3 + c4 * s4
                    - c6 * s6 - c7 * s7 - c9 * s9 - c10 * s10
                    - c12 * s12 - c13 * s13 - c14 * s14 - c15 * s15
                )
                for phi_A in (0, 1):
                    for phi_B in (0, 1):
                        s5 = (nA * phi_A + nB * phi_B) * n1b
                        s16 = s16_a + (nB * phi_B) * n1b
                        val = base_val + c5 * s5 - c16 * s16
                        if max_ge3 is None or val > max_ge3:
                            max_ge3 = val
                        n_rows += 1
        if r >= 11:
            return
        for c in range(min_c, 6):
            ns_lo = s_lo + lo6[c]
            if ns_lo < Fraction(1):
                rec(c, seq + (c,), ns_lo, s_hi + hi6[c])

    rec(0, (), Fraction(0), Fraction(0))
    require(max_ge3 is not None and max_ge3 <= 0, f"14-var Omega>=3 sign failure: max={max_ge3}")
    # Also compute exact K_exact via 12-var helper (c0 = 0)
    w12_equiv = [Fraction(0), c1, c2, c3, c4, c5, c6, c7, c9, c10, c15, c16]
    a_chk, K_exact, J_lo, J_hi, _ = eval_monotone_P2_K_and_J_12(
        w12_equiv,
        int(k1 * Q), int(k2 * Q), int(tc * Q), int(tsp * Q)
    )
    require(a_chk == a_fr, f"a_fr mismatch: {a_chk} != {a_fr}")
    return a_fr, K_exact, J_lo, J_hi, max_ge3, n_rows


def compute_K_anom_hi(a_fr, c_an_hi, tbl):
    """
    Rigorous exact-Q upper bound on the anomalous-prime 1D Rosser-Iwaniec coefficient
      K_anom(a) := (e^{-gamma} / (2 * a)) * F((1 - a) / (2 * a)) * C_an
    for sifting N - m by primes p < N^a at level D = N^{(1 - a)/2} (q <= N^{a - delta}).
    When (1 - a)/(2*a) <= 3 (i.e. a >= 1/7), F(s) = 2*e^gamma / s identically, so
      K_anom(a) = (2 / (1 - a)) * C_an  (matching pure 1D Selberg!).
    When (1 - a)/(2*a) > 3 (a < 1/7), uses certified tbl.F_upper and tbl.eg_lo.
    """
    require(Fraction(0) < a_fr < Fraction(1, 3), f"invalid a_fr (requires 0 < a < 1/3 so s = (1-a)/(2a) > 1): {a_fr}")
    s_fr = fdiv(Fraction(1) - a_fr, 2 * a_fr)
    if s_fr <= Fraction(3):
        return fdiv(Fraction(2), Fraction(1) - a_fr) * c_an_hi
    F_hi_s = tbl.F_upper(s_fr.numerator, s_fr.denominator)
    eg_inv_F_hi = Fraction(F_hi_s, tbl.eg_lo)
    return fdiv(eg_inv_F_hi, 2 * a_fr) * c_an_hi


# =============================================================================
# 6. Lean 12-Variable Omega >= 4 Exact 4-Corner Row Builder (Primal Verification)
# =============================================================================

def build_12var_all_ge4_rows(mode, k1, k2, tc, tsp):
    """Build exact 4-corner sufficient box-combinatorial Omega >= 4 rows for primal checks."""
    require(mode in ("twin", "gold"), f"unknown mode: {mode}")
    lo6 = [k1, k2, Fraction(1, 4), tc, tsp, Fraction(1, 3)]
    max_r = int(Fraction(1) // k1)
    all_ge4_set = set()

    def build_row_12(seq, phi_a, phi_b):
        r = len(seq)
        s0 = 1 if seq[0] >= 2 else 0
        s1 = 1
        s2 = 1 if seq[0] >= 1 else 0
        i0 = [idx for idx, x in enumerate(seq) if x == 0]
        i1a = [idx for idx, x in enumerate(seq) if x == 1]
        i1b = [idx for idx, x in enumerate(seq) if x == 2]
        s3 = (len(i0) * (len(i0) - 1)) // 2
        s4 = len(i0) * len(i1a)
        s6 = len(i0) + len(i1a)
        s7 = len(i1b)
        s9 = sum(1 for x in seq if x == 3)
        s10 = sum(1 for x in seq if x == 4)
        s15 = sum(
            1 for i4 in range(r) for i3 in range(i4 + 1, r)
            for i2 in range(i3 + 1, r) for i1_ in range(i2 + 1, r)
            if seq[i4] == 0 and seq[i3] == 0 and seq[i2] == 0 and seq[i1_] == 0
            and all(k in (i4, i3, i2, i1_) or k > i3 for k in range(r))
        )
        s16_base = 0
        for j in i1a:
            for i in i0:
                s16_base += sum(
                    1 for a in range(i) for b in range(a + 1, i)
                    if seq[a] == 0 and seq[b] == 0 and all(k in (a, b, i, j) or k > b for k in range(r))
                )
        s5 = 0
        s16 = s16_base
        for j in i1b:
            for i in i0:
                kappa_i = sum(
                    1 for a in range(i) for b in range(a + 1, i)
                    if seq[a] == 0 and seq[b] == 0 and all(k in (a, b, i, j) or k > b for k in range(r))
                )
                require(kappa_i in (0, 1), f"unexpected kappa_i={kappa_i}")
                active = phi_a if kappa_i == 0 else phi_b
                if active == 1:
                    s5 += 1
                    s16 += kappa_i
        return (s0, s1, s2, s3, s4, s5, -s6, -s7, -s9, -s10, -s15, -s16)

    def rec(r, idx, mc, seq):
        if idx == r:
            if sum(lo6[c] for c in seq) >= 1:
                return
            require(seq[0] < 2, "unexpected s0==1 on r>=4 feasible signature")
            for pa in (0, 1):
                for pb in (0, 1):
                    all_ge4_set.add(build_row_12(seq, pa, pb))
            return
        for c in range(mc, 6):
            rec(r, idx + 1, c, seq + (c,))

    for r in range(4, max_r + 1):
        rec(r, 0, 0, ())

    all_ge4_rows = sorted(all_ge4_set)
    exp_ge4 = 320 if mode == "twin" else 358
    require(len(all_ge4_rows) == exp_ge4,
            f"unexpected 4-corner ge4 count for {mode}: got {len(all_ge4_rows)}, expected {exp_ge4}")
    return all_ge4_rows


# =============================================================================
# 7. Exact-Q 2-Parameter Richert-Chen Evaluator W_RC(n; z, y) on B_chi^-
# =============================================================================

def eval_W_RC_2param(mode, th0_q, th1_low_q, th1_hi_q, cut_q, z_q, y_lo_q, y_hi_q, rho_fr, tbl, C_sw_hi, scale, bilin_cache=None):
    """
    Outward-rounded exact-Q evaluation of the 2-parameter Richert-Chen weight
      W_RC(n; z, y) := 1_{P^-(n) >= x^z} * (1 - (1/2) * sum_{x^z <= p < x^y, p | n} 1)
    applied directly to B_chi^-(x) (asymptotic sieve main-term density rho_fr = (1 + nu_tilde)/2)
    with:
      - lower sieve level th0_q / Q on S(B_chi^-; P_q(x^z)),
      - upper sieve level th1_low_q / Q on prime factors t in [z, cut) and th1_hi_q / Q on [cut, y),
      - exact Omega >= 4 non-positivity guard: 3 * y_lo_q >= Q - z_q (forces t_2 <= (1-z)/3 <= y!),
      - exact linear-sieve validity guard: s_min >= 1 on every subinterval of [z, y) (th_t - b_i >= z),
      - exact fixed-nu pure 2-factor bilinear U_3 upper bound on all positive P_3 sub-regions:
          * if 3 * y_lo_q >= Q (y >= 1/3): single triangle [z, 1 - 2*y] x [y, (1-t1)/2] (weight 1/2);
          * if 3 * y_hi_q <= Q (y <= 1/3): two disjoint regions:
              (a) [z, y] x [y, (1-t1)/2] (weight 1/2), and
              (b) [y, 1/3] x [t1, (1-t1)/2] (weight 1);
            brackets straddling 1/3 are rejected;
      - exact 2D Selberg P_2-anomaly constant:
          K_P2^RC(z, y) = 2/z - 2/(1 - z) + 2/y - 2/(1 - y)  (upper bound evaluated at y_lo_q!).
    """
    require(mode in ("twin", "gold"), f"unknown mode: {mode}")
    k1_min_q = 87700 if mode == "twin" else 85000
    t13_lo = Q // 3
    t13_hi = cdiv(Q, 3)
    require(all(type(v) is int for v in (th0_q, th1_low_q, th1_hi_q, cut_q, z_q, y_lo_q, y_hi_q)),
            "integer Q-scaled parameters required")
    require(k1_min_q <= z_q < y_lo_q <= y_hi_q <= 495000,
            f"invalid z, y bounds: z={z_q}, y=[{y_lo_q}, {y_hi_q}] (requires y_hi <= 99/200 for pointwise P_2)")
    # Hard Omega >= 4 non-positivity guard: t_1 >= z and t_1 + 3*t_2 <= 1 => t_2 <= (1 - z)/3 <= y_lo
    require(3 * y_lo_q >= Q - z_q,
            f"Omega >= 4 guard failed: 3*y_lo={3 * y_lo_q} < Q - z={Q - z_q}")
    require(0 < th0_q < Q and 0 < th1_low_q < Q and 0 < th1_hi_q < Q,
            "invalid distribution levels")
    require(type(rho_fr) is Fraction and 0 < rho_fr <= 1, f"invalid density rho_fr={rho_fr}")

    eg_lo_fr = Fraction(tbl.eg_lo, S)
    eg_hi_fr = Fraction(tbl.eg_hi, S)
    z_fr = Fraction(z_q, Q)
    y_lo_fr = Fraction(y_lo_q, Q)

    # 1. Lower bound on S(B_chi^-; P_q(x^z)) / rho_fr
    f_lo_s = tbl.f_lower(th0_q, z_q)
    S1_lo = fdiv(Fraction(f_lo_s, S), eg_hi_fr * z_fr)

    # 2. Upper bound on sum_{x^z <= p < x^y} S((B_chi^-)_p; P_q(x^z)) / rho_fr
    #    Split [z_q, y_hi_q] cleanly at cut_q when z_q < cut_q < y_hi_q.
    segs = []
    if cut_q <= z_q:
        segs.append((z_q, y_hi_q, th1_hi_q))
    elif cut_q >= y_hi_q:
        segs.append((z_q, y_hi_q, th1_low_q))
    else:
        segs.append((z_q, cut_q, th1_low_q))
        segs.append((cut_q, y_hi_q, th1_hi_q))

    Sp_hi = Fraction(0)
    for seg_a, seg_b, th_seg in segs:
        n_seg = max(24 * scale, ((seg_b - seg_a) * 480 * scale) // Q)
        pts = make_grid(seg_a, seg_b, n_seg)
        for i in range(len(pts) - 1):
            a_i, b_i = pts[i], pts[i + 1]
            rem_lo = th_seg - b_i
            # Enforce linear-sieve validity s_min = (th_seg - b_i)/z >= 1 on every subinterval!
            require(rem_lo >= z_q,
                    f"linear-sieve s>=1 guard failed: th_seg={th_seg}, b_i={b_i}, rem_lo={rem_lo} < z={z_q}")
            F_hi_s = tbl.F_upper(rem_lo, z_q)
            val_hi = fdiv(Fraction(F_hi_s, S), eg_lo_fr * z_fr)
            _, l_hi_s = log_rat_bounds(b_i, a_i)
            Sp_hi += val_hi * Fraction(l_hi_s, S)

    L_tw_lo = S1_lo - fdiv(Sp_hi, Fraction(2))
    rho_L_lo = rho_fr * L_tw_lo

    # 3. Exact bilinear P_3 upper bound on positive P_3 region(s)
    n1 = 48 * scale
    n2 = 36 * scale

    def cached_bilin(a1_q, b1_q, alpha_m, b1_in, al_in):
        if b1_q <= a1_q:
            return 0, 0, 0
        ckey = (mode, a1_q, b1_q, alpha_m, C_sw_hi, n1, n2, b1_in, al_in)
        if bilin_cache is not None and ckey in bilin_cache:
            return bilin_cache[ckey]
        res = integrate_bilin_P3_region(
            mode, a1_q, b1_q, alpha_m, None, C_sw_hi, n1, n2,
            eps_wf_q=100, b1_in_q=b1_in, alpha_in_q=al_in
        )
        if bilin_cache is not None:
            bilin_cache[ckey] = res
        return res

    if 3 * y_lo_q >= Q:
        # Exact Case y >= 1/3: single positive P_3 triangle [z, 1 - 2*y] x [y, (1-t1)/2] with weight 1/2.
        # Outer enclosure uses y_lo_q (maximizing [z, 1 - 2*y] and minimizing lower t2 bound);
        # Inner saving rectangle uses y_hi_q (strictly inside the true triangle!).
        b1_out = Q - 2 * y_lo_q
        b1_in = Q - 2 * y_hi_q
        if b1_out > t13_hi:
            b1_out = t13_hi
        if b1_in > t13_lo:
            b1_in = t13_lo
        if b1_out <= z_q:
            H3_lo = Fraction(0)
            H3_hi = Fraction(0)
            U3_hi = Fraction(0)
        else:
            b1_in_use = b1_in if b1_in > z_q else z_q
            h_lo_s, h_hi_s, u_hi_s = cached_bilin(z_q, b1_out, y_lo_q, b1_in_use, y_hi_q)
            H3_lo = Fraction(h_lo_s, 2 * S)
            H3_hi = Fraction(h_hi_s, 2 * S)
            U3_hi = Fraction(u_hi_s, 2 * S)
    elif 3 * y_hi_q <= Q:
        # Exact Case y <= 1/3: y_hi_q <= 1/3.
        # Region A (weight 1/2): [z, y] x [y, (1-t1)/2] (outer uses b1=y_hi, alpha=y_lo; inner uses b1=y_lo, alpha=y_hi)
        # Region B (weight 1):   [y, 1/3] x [t1, (1-t1)/2], split into conservative rounding shell [y_lo, y_hi]
        #                        (bounded by C_sw_hi * h3_1d_hi, zero saving) + [y_hi, 1/3] with full bilinear saving!
        hA_lo_s, hA_hi_s, uA_hi_s = cached_bilin(z_q, y_hi_q, y_lo_q, y_lo_q, y_hi_q)
        hB1_lo_s, hB1_hi_s, uB1_hi_s = cached_bilin(y_hi_q, t13_hi, "t1", t13_lo, "t1")
        if y_hi_q > y_lo_q:
            al_box_b0 = lambda a, b: (Fraction(a, Q), Fraction(b, Q))
            _, hB0_hi_s = int_P3_1D_bounds(y_lo_q, y_hi_q, al_box_b0, None, n=32, beta_is_half=True)
            uB0_hi_s = mul_pos_hi(C_sw_hi, hB0_hi_s)
        else:
            hB0_hi_s = 0
            uB0_hi_s = 0
        H3_lo = Fraction(hA_lo_s, 2 * S) + Fraction(hB1_lo_s, S)
        H3_hi = Fraction(hA_hi_s, 2 * S) + Fraction(hB1_hi_s + hB0_hi_s, S)
        U3_hi = Fraction(uA_hi_s, 2 * S) + Fraction(uB1_hi_s + uB0_hi_s, S)
    else:
        require(False, f"bracket y=[{y_lo_q}, {y_hi_q}] straddles 1/3 exactly")

    M_tw = rho_L_lo - U3_hi
    # K_P2^RC(z, y) = 2/z - 2/(1-z) + 2/y - 2/(1-y), strictly decreasing in y on (0, 1/2), so upper bound uses y_lo_fr!
    K_p2_rc_hi = (fdiv(Fraction(2), z_fr) - fdiv(Fraction(2), Fraction(1) - z_fr)
                  + fdiv(Fraction(2), y_lo_fr) - fdiv(Fraction(2), Fraction(1) - y_lo_fr))
    require(K_p2_rc_hi > 0, f"non-positive K_p2_rc_hi={K_p2_rc_hi}")
    return L_tw_lo, rho_L_lo, H3_lo, H3_hi, U3_hi, M_tw, K_p2_rc_hi


# =============================================================================
# 8. Theorem 1: Sifted Local Correlation nu_tilde, Sifted-Constructive 3|q, 3!|N,
#               & Pure-BV Intermediate Non-Coprime Goldbach (nu_tilde = +1/3)
# =============================================================================

def nu_tilde_gold_formula_exact(D, N):
    """
    Exact closed-form sifted local Goldbach correlation (after sifting by all odd primes p | r_2):
      nu_tilde^Gold(chi_D; N) := nu_loc^Gold(chi_D; N) * prod_{p | r_2} (p - 1)/(p - 2)
                               = f_2(D_2; N) * prod_{p | r_1} (-1/p) * prod_{p | r_2} (-(-1/p))/(p - 2),
    where q = |D| = 2^{e_2} r, r_1 = gcd(r, N), r_2 = r / r_1.
    """
    q = abs(D)
    require(q >= 3 and N % 2 == 0 and N >= 2, "invalid (D, N)")
    e2 = 0
    r = q
    while r % 2 == 0:
        r //= 2
        e2 += 1
    D_odd = r if (r % 4 == 1) else -r
    D2 = D // D_odd
    require(D2 in (1, -4, 8, -8), f"unexpected D2={D2} for D={D}")
    if D2 == 1:
        f2 = 1
    elif D2 == -4:
        f2 = 1 if (N % 4 == 2) else -1
    else:
        sgn = 1 if D2 > 0 else -1
        if N % 4 == 2:
            f2 = 0
        elif N % 8 == 0:
            f2 = sgn
        else:
            f2 = -sgn
    val = Fraction(f2, 1)
    for p in factor_odd_squarefree(r):
        neg1_p = 1 if (p % 4 == 1) else -1
        if N % p == 0:
            val *= Fraction(neg1_p, 1)
        else:
            val *= Fraction(-neg1_p, p - 2)
    return val


def is_sifted_constructive_3_predicate(D, N):
    """
    Closed-form conductor-congruence predicate for the NEW 3|q, 3!|N sifted-constructive class
    (r_2 = 3, nu_loc = +1/2, nu_tilde = +1):
      3 | q, 3 !| N, and setting q' = q // 3 (so chi_q = chi_{-3} * chi_{q'} and chi_{q'}(-1) = -chi_q(-1)):
        - if chi_q(-1) == -1 (odd chi, including ALL 3|q, 4!|q!): q' | N;
        - if chi_q(-1) == +1 (even chi): 4 | q' and N == q'/2 (mod q').
    """
    q = abs(D)
    if q % 3 != 0 or N % 3 == 0:
        return False
    qp = q // 3
    chi_neg1 = 1 if D > 0 else -1
    if chi_neg1 == -1:
        return (N % qp == 0)
    return (qp % 4 == 0) and (N % qp == qp // 2)


def is_nu_tilde_one_third_predicate(D, N):
    """
    Closed-form conductor-congruence predicate for intermediate non-coprime nu_tilde = +1/3
    (r_2 in {5, 15} with matching 2-adic/odd-prime sign):
      5 | q, 5 !| N, every odd prime p | q with p not in {3, 5} divides N, and:
      write q_rem = q // r_2 where r_2 = 5 (if 3!|q or 3|N) or 15 (if 3|q and 3!|N).
      Since (-(-1/5))/(5-2) = -1/3 and (-(-1/3))/(3-2) = +1, we need the complementary
      factor f_2 * prod_{p|r_1}(-1/p) == -1, i.e. (chi_{q_rem}, N) is DESTRUCTIVE!
    """
    q = abs(D)
    if q % 5 != 0 or N % 5 == 0:
        return False
    r2 = 15 if (q % 3 == 0 and N % 3 != 0) else 5
    q_rem = q // r2
    # Check chi_{q_rem}(-1): since (-1/5) = +1 and (-1/3) = -1,
    # chi_{q_rem}(-1) = chi_q(-1) * (-1 if r2 == 15 else 1).
    chi_neg1 = 1 if D > 0 else -1
    rem_neg1 = -chi_neg1 if (r2 == 15) else chi_neg1
    # Destructive condition on (q_rem, N) (note q_rem == 1 is never destructive since f_2=1):
    if q_rem == 1:
        return False
    if rem_neg1 == -1:
        return (N % q_rem == 0)
    return (q_rem % 4 == 0) and (N % q_rem == q_rem // 2)


def compute_C_an_p_gt_3_bounds(P_max=50000):
    """
    Direct outward-rounded exact-Q enclosure of
      C_an^{(3|q, 3!|N)} := (2/3) * prod_{p >= 5} ((p - 1)*(p^2 - p + 1)) / (p^2 * (p - 2))
    (exact identity C_an^{(3)} = (3/7)*C_an is proved analytically from the p=3 factor;
    caller verifies overlap between this direct product enclosure and (3/7)*C_an).
    """
    sieve = bytearray(b"\x01") * (P_max + 1)
    sieve[0] = 0
    sieve[1] = 0
    p = 2
    while p * p <= P_max:
        if sieve[p]:
            for m in range(p * p, P_max + 1, p):
                sieve[m] = 0
        p += 1
    P = 10**24
    ratio = P // S
    lo_p = (2 * P) // 3
    hi_p = cdiv(2 * P, 3)
    n_primes = 0
    for pr in range(5, P_max + 1, 2):
        if sieve[pr]:
            num = (pr - 1) * (pr * pr - pr + 1)
            den = pr * pr * (pr - 2)
            lo_p = (lo_p * num) // den
            hi_p = cdiv(hi_p * num, den)
            n_primes += 1
    tail_exp_hi_s = cdiv(2 * S, P_max - 1)
    _, exp_tail_hi_s = exp_bounds_pos(0, tail_exp_hi_s)
    c_lo = Fraction(lo_p // ratio, S)
    c_hi = Fraction(mul_pos_hi(cdiv(hi_p, ratio), exp_tail_hi_s), S)
    require(c_lo < c_hi, "C_an^{(3)} bounds inverted")
    return c_lo, c_hi, n_primes


def certify_theorem1_sifted_goldbach_and_pure_bv(tbl, eng_g, terms_g, z0_q, G_sw_g, C_sw_g, c_an_lo, c_an_hi, scale):
    """
    Theorem 1:
      - Part 1A: Exact verification of sifted local correlation nu_tilde^Gold(chi; N) across all 122
        primitive real characters (3 <= q <= 200) and all strictly distinct (D, N) pairs, verifying:
          (i) exact brute-force sifted character average == closed-form nu_tilde == nu_loc * prod_{p|r2}(p-1)/(p-2);
          (ii) exact closed-form predicate for the NEW 3|q, 3!|N sifted-constructive class (nu_tilde = +1),
               covering ALL odd characters with 3|q, 4!|q (zero constructive even N in Package #41!);
          (iii) overlapping outward enclosures for the direct p>=5 product & (3/7)*C_an (outer hull
               [0.841174, 0.841209]; analytic ratio 3/7 proved in manuscript Lemma 1.1(3)) and
               upgraded 100% unconditional quantitative Siegel-zero Goldbach thresholds (Th_N^{(3)}, lim Th_q^{(3)})
               across plain S_alpha (up to 0.285), non-sep weights, and zero-P_3 c_Chen (M >= 1.052279).
      - Part 1B: Pure-BV (theta_tw = 1/2, ZERO BFI, ZERO delta_corr, ZERO Deuring-Heilbronn)
        parity breaking for intermediate non-coprime Goldbach at nu_tilde = +1/3 (density rho = 2/3,
        e.g. 5|q, 5!|N):
          (i)  100% UNCONDITIONAL for 3 <= q <= exp((log N)^{1 - delta}) (kappa = 0, full BV 1/2,
               absorbing chi_{r_1} into alpha, beta and killing d_1 <= R_0 via classical Landau-Page!);
          (ii) Certified sub-1/2 level budget theta_tw(kappa) = 1/2 - kappa/2 sampled through kappa = 0.014
               (incorporating the one-sided main-term density lower bound rho(N) >= 2/3 - (1/6)*eta_N - o(1),
               with scale-matched conductor threshold Th_q = kappa * Th_N when log q / log N -> kappa).
    """
    print("\n" + "=" * 96)
    print("THEOREM 1: EXACT SIFTED CORRELATION nu_tilde^Gold, NEW 3|q SIFTED-CONSTRUCTIVE CLASS &")
    print("           PURE-BV INTERMEDIATE GOLDBACH AT nu_tilde = +1/3 (1B(i) UNCOND + 1B(ii) BUDGET)")
    print("=" * 96)

    # Part 1A(i): Exact brute-force vs closed-form verification over all 122 fundamental discriminants
    fund_discs = [D for q in range(3, 201) for D in (q, -q) if is_fundamental_discriminant(D)]
    require(len(fund_discs) == 122, f"expected 122 fundamental discriminants in 3..200, got {len(fund_discs)}")

    n_pairs = 0
    n_class_constr = 0
    n_sift3_constr = 0
    n_one_third = 0
    odd_3_no4_discs = []
    odd_3_no4_covered = 0

    for D in fund_discs:
        q = abs(D)
        chi_vals = [kronecker_symbol(D, a) for a in range(q)]
        chi_neg1 = 1 if D > 0 else -1
        require(chi_vals[q - 1] == chi_neg1, f"chi_D(-1) != sgn(D) at D={D}")
        is_odd_3_no4 = (chi_neg1 == -1 and q % 3 == 0 and q % 4 != 0)
        if is_odd_3_no4:
            odd_3_no4_discs.append(D)
        r = q
        while r % 2 == 0:
            r //= 2
        odd_ps = factor_odd_squarefree(r)

        # Build rich test set of strictly distinct even shifts N (covering constructive, 3|q sifted-constructive,
        # 5|q one-third, destructive, coprime, and mixed intermediate regimes).
        test_Ns = {2, 4, 6, 8, 10, 12, 14, 16, 20, 2 * q, 2 * q + 2, q if (q % 2 == 0) else 2 * q}
        if q % 4 == 0:
            test_Ns.add(q // 2)
            if (q // 2) % 2 == 0:
                test_Ns.add(q // 2 + q)
        if q % 3 == 0:
            qp = q // 3
            cand = 2 * qp if (qp % 2 == 1) else qp
            test_Ns.add(cand)
            test_Ns.add(2 * cand)
            if qp % 4 == 0:
                test_Ns.add(qp // 2)
                test_Ns.add(qp // 2 + qp)
        if q % 5 == 0:
            q5 = q // 5
            cand5 = 2 * q5 if (q5 % 2 == 1) else q5
            test_Ns.add(cand5)
            test_Ns.add(2 * cand5)
            if q5 % 4 == 0:
                test_Ns.add(q5 // 2)
                test_Ns.add(q5 // 2 + q5)
        if q % 15 == 0:
            q15 = q // 15
            cand15 = 2 * q15 if (q15 % 2 == 1) else q15
            test_Ns.add(cand15)
            test_Ns.add(2 * cand15)
            if q15 % 4 == 0:
                test_Ns.add(q15 // 2)
                test_Ns.add(q15 // 2 + q15)
        distinct_Ns = sorted(n_val for n_val in test_Ns if n_val >= 2 and n_val % 2 == 0)

        got_sift3_for_D = False
        for N in distinct_Ns:
            n_pairs += 1
            # Brute-force sifted character sum over (a, q) = (N - a, q) = 1
            m_sift = 0
            s_sift = 0
            all_pos_sift = True
            for a in range(q):
                if gcd_int(a, q) == 1 and gcd_int((N - a) % q, q) == 1:
                    m_sift += 1
                    prod_c = chi_vals[a] * chi_vals[(N - a) % q]
                    s_sift += prod_c
                    if prod_c != 1:
                        all_pos_sift = False
            require(m_sift > 0, f"empty sifted coprime set for (D={D}, N={N})")
            nu_t_brute = Fraction(s_sift, m_sift)
            nu_t_form = nu_tilde_gold_formula_exact(D, N)
            nu_raw = nu_loc_gold_formula_exact(D, N)
            # Check exact ratio nu_tilde == nu_loc * prod_{p | r_2} (p - 1)/(p - 2)
            sift_mult = Fraction(1, 1)
            for p in odd_ps:
                if N % p != 0:
                    sift_mult *= Fraction(p - 1, p - 2)
            require(nu_t_brute == nu_t_form, f"nu_tilde mismatch at (D={D}, N={N}): {nu_t_brute} vs {nu_t_form}")
            require(nu_t_form == nu_raw * sift_mult, f"nu_tilde scaling mismatch at (D={D}, N={N})")
            require((nu_t_form == Fraction(1)) == all_pos_sift,
                    f"pointwise sifted-constructive equivalence failed at (D={D}, N={N})")

            # Check closed-form predicates!
            is_cl_c = (nu_raw == Fraction(1))
            is_s3 = is_sifted_constructive_3_predicate(D, N)
            require((nu_t_form == Fraction(1)) == (is_cl_c or is_s3),
                    f"sifted-constructive classification mismatch at (D={D}, N={N}): nu_t={nu_t_form}, cl={is_cl_c}, s3={is_s3}")
            require(not (is_cl_c and is_s3), f"overlap between classical and 3|q sifted-constructive at (D={D}, N={N})")
            if is_cl_c:
                n_class_constr += 1
            if is_s3:
                require(nu_raw == Fraction(1, 2), f"expected nu_raw=1/2 on 3|q sifted-constructive (D={D}, N={N})")
                n_sift3_constr += 1
                got_sift3_for_D = True
            is_13 = is_nu_tilde_one_third_predicate(D, N)
            require((nu_t_form == Fraction(1, 3)) == is_13,
                    f"nu_tilde=+1/3 predicate mismatch at (D={D}, N={N}): nu_t={nu_t_form}, pred={is_13}")
            if is_13:
                n_one_third += 1
        if is_odd_3_no4:
            require(got_sift3_for_D, f"odd 3|q, 4!|q discriminant D={D} missed sifted-constructive witness")
            odd_3_no4_covered += 1

    # Explicitly verify named witnesses:
    #   - D = -15, N = 10 (odd 3|q, 4!|q -> nu_loc = +1/2, nu_tilde = +1!)
    #   - D = -20, N = 4  (5|q, 5!|N -> nu_loc = +1/4, nu_tilde = +1/3!)
    #   - D = -21, N = 14 (odd 3|q, 4!|q -> wait: -21 = 3 mod 4 -> D = -21? -21 mod 4 = 3 -> NOT fund; D = -39 = 1 mod 4, N = 26 -> nu_tilde = +1!)
    require(nu_tilde_gold_formula_exact(-15, 10) == Fraction(1) and is_sifted_constructive_3_predicate(-15, 10),
            "D=-15, N=10 witness failed")
    require(nu_tilde_gold_formula_exact(-39, 26) == Fraction(1) and is_sifted_constructive_3_predicate(-39, 26),
            "D=-39, N=26 witness failed")
    require(nu_tilde_gold_formula_exact(-20, 4) == Fraction(1, 3) and is_nu_tilde_one_third_predicate(-20, 4),
            "D=-20, N=4 witness failed")
    require(is_fundamental_discriminant(60) and nu_tilde_gold_formula_exact(60, 4) == Fraction(1, 3) and is_nu_tilde_one_third_predicate(60, 4), "D=60, N=4 r2=15 witness failed")
    require(odd_3_no4_covered == len(odd_3_no4_discs) and odd_3_no4_covered == 10,
            f"expected 10 odd 3|q, 4!|q discriminants covered in 3..200, got {odd_3_no4_covered}")
    print(f"\n  [Part 1A-i] Exact Sifted Local Correlation nu_tilde^Gold across 122 chars & {n_pairs} distinct (D,N) pairs:")
    print(f"    0 mismatches (brute-force == formula == nu_loc * prod_{{p|r2}}(p-1)/(p-2))")
    print(f"    Classical constructive: {n_class_constr} | NEW 3|q,3!|N sifted-constructive: {n_sift3_constr} "
          f"| NEW nu_tilde=+1/3: {n_one_third}")
    print(f"    ALL {odd_3_no4_covered}/{len(odd_3_no4_discs)} odd 3|q, 4!|q discriminants (D={odd_3_no4_discs}) "
          f"now 100% covered! [PASS]")

    # Part 1A(ii): Outward exact-Q enclosures for direct p>=5 product & (3/7)*C_an, overlap check, & upgraded thresholds
    c3_lo, c3_hi, n_p5 = compute_C_an_p_gt_3_bounds(50000)
    c3_from_can_lo = Fraction(3, 7) * c_an_lo
    c3_from_can_hi = Fraction(3, 7) * c_an_hi
    # Verify overlapping consistency of direct p>=5 product and (3/7)*C_an!
    require(c3_lo < c3_from_can_hi and c3_from_can_lo < c3_hi,
            f"C_an^(3) direct vs (3/7)*C_an disjoint: [{c3_lo}, {c3_hi}] vs [{c3_from_can_lo}, {c3_from_can_hi}]")
    # Use conservative outer hull max(c3_hi, c3_from_can_hi) for all upper bounds
    c3_use_hi = c3_hi if c3_hi >= c3_from_can_hi else c3_from_can_hi
    c3_use_lo = c3_lo if c3_lo <= c3_from_can_lo else c3_from_can_lo
    print(f"\n  [Part 1A-ii] p=3 Anomalous Constant C_an^(3) = (3/7)*C_an (outer hull of {n_p5}-prime direct product & (3/7)*C_an enclosures):")
    print(f"    C_an^(3) in [{frac_to_str(c3_use_lo)}, {frac_to_str_up(c3_use_hi)}] "
          f"(vs classical C_an in [{frac_to_str(c_an_lo)}, {frac_to_str_up(c_an_hi)}], 2.333x smaller!)")

    # Compute upgraded quantitative Siegel-zero thresholds on all NEW 3|q, 3!|N sifted-constructive pairs!
    t13_lo = Q // 3
    t13_hi = cdiv(Q, 3)
    alphas_g = [250000, 260000, 270000, 280000, 284500, 285000]
    _, prof_g = eng_g.compute_S_alpha_profile(135000, alphas_g, z0_q, G_sw_g, scale)
    s0_g_lo = prof_g[250000][0]
    n1_s = 64 * scale
    n2_s = 48 * scale
    print("\n  [Part 1A-iii] Upgraded 100% Unconditional Siegel-Zero Goldbach for ALL 3|q, 3!|N Sifted-Constructive Pairs:")
    best_s3_thq = None
    for a_q in alphas_g:
        lb_S_s, ub_1d_s, _ = prof_g[a_q]
        _, _, ub_bi_s = integrate_bilin_P3_region(
            "gold", a_q, t13_hi, "t1", None, C_sw_g, n1_s, n2_s, eps_wf_q=100, b1_in_q=t13_lo
        )
        require(ub_bi_s < ub_1d_s, f"bilinear S_alpha failed at alpha={a_q}")
        M_full = Fraction(lb_S_s, S) - Fraction(ub_bi_s, S)
        al = Fraction(a_q, Q)
        K_S = fdiv(4 * (1 - 2 * al), al * (1 - al))
        K_an_3 = compute_K_anom_hi(al, c3_use_hi, tbl)
        K_an_old = compute_K_anom_hi(al, c_an_hi, tbl)
        K_tot_3 = K_S + K_an_3
        K_tot_old = K_S + K_an_old
        must_pos = (a_q <= 285000) if scale >= 2 else (a_q <= 284500)
        if must_pos:
            require(M_full > 0, f"Thm 1A S_alpha M_full <= 0 at alpha={a_q}")
        if M_full > 0:
            th_N_3 = fdiv(M_full, K_tot_3)
            th_q_3 = al * th_N_3
            th_N_old = fdiv(M_full, K_tot_old)
            require(th_N_3 > th_N_old, "expected strict improvement over classical constructive")
            if best_s3_thq is None or th_q_3 > best_s3_thq[2]:
                best_s3_thq = (a_q, th_N_3, th_q_3)
            print(f"    Plain S_{a_q}/10^6: M>=+{frac_to_str(M_full)} | K_an^(3)<={frac_to_str_up(K_an_3)} "
                  f"| Th_N^(3)>={frac_to_str(th_N_3)} (class_Can {frac_to_str(th_N_old)}) | lim Th_q^(3)>={frac_to_str(th_q_3)}")
    require(best_s3_thq is not None and best_s3_thq[2] > Fraction(10, 1000),
            f"expected S_1/4 lim Th_q^(3) > 0.010, got {best_s3_thq}")

    # Non-sep weights + zero-P_3 c_Chen on 3|q, 3!|N sifted-constructive pairs!
    k1_q, k2_q, tc_q, tsp_q = 85000, 148000, 260000, 269000
    k1_fr, k2_fr, tc_fr, tsp_fr = (Fraction(k1_q, Q), Fraction(k2_q, Q), Fraction(tc_q, Q), Fraction(tsp_q, Q))
    all_ge4_g = build_12var_all_ge4_rows("gold", k1_fr, k2_fr, tc_fr, tsp_fr)
    b12_g = build_b_vec_12(terms_g, s0_g_lo, False)
    w_nonsep_star = [
        Fraction(0), Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
    ]
    w_rich_quarter = [
        Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0),
        Fraction(0), Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0), Fraction(0),
    ]
    bcache_g = {}
    for wname, wvec in [("w_rich_1/4", w_rich_quarter), ("w_nonsep*", w_nonsep_star)]:
        st = verify_primal_weight_12_and_bilin_U3(
            "gold", k1_q, k2_q, tc_q, tsp_q, wvec, all_ge4_g, C_sw_g, scale, bilin_cache=bcache_g
        )
        L_fr = sum(b12_g[j] * wvec[j] for j in range(12))
        M_full = L_fr - st["U3_bilin"]
        require(M_full > 0, f"Thm 1A {wname} M_full <= 0")
        K_an_3 = compute_K_anom_hi(st["a_fr"], c3_use_hi, tbl)
        K_an_old = compute_K_anom_hi(st["a_fr"], c_an_hi, tbl)
        K_tot_3 = st["K_exact"] + K_an_3
        th_N_3 = fdiv(M_full, K_tot_3)
        th_N_old = fdiv(M_full, st["K_exact"] + K_an_old)
        th_q_3 = st["a_fr"] * th_N_3
        print(f"    {wname:<10s} (a={str(st['a_fr']):<7s}): M>=+{frac_to_str(M_full)} | K_an^(3)<={frac_to_str_up(K_an_3)} "
              f"| Th_N^(3)>={frac_to_str(th_N_3)} (class_Can {frac_to_str(th_N_old)}) | lim Th_q^(3)>={frac_to_str(th_q_3)} [PASS]")

    n1_c, n2_c = 64 * scale, 48 * scale
    _, _, s12_bi = integrate_bilin_P3_region(
        "gold", k1_q, t13_hi, t13_lo, None, C_sw_g, n1_c, n2_c, eps_wf_q=100, b1_in_q=t13_lo, alpha_in_q=t13_hi
    )
    _, _, s13_bi = integrate_bilin_P3_region("gold", k2_q, tc_q, tc_q, None, C_sw_g, n1_c, n2_c, eps_wf_q=100)
    _, _, s14_bi = integrate_bilin_P3_region("gold", tc_q, t13_hi, "t1", None, C_sw_g, n1_c, n2_c, eps_wf_q=100, b1_in_q=t13_lo)
    b14_g = [
        Fraction(terms_g["S1"], S), Fraction(terms_g["S2"], S), Fraction(terms_g["S3"], S),
        Fraction(terms_g["S4"], S), Fraction(terms_g["S5"], S),
        -Fraction(terms_g["S6"], S), -Fraction(terms_g["S7"], S),
        -Fraction(terms_g["S9"], S), -Fraction(terms_g["S10_pure"], S),
        -Fraction(s12_bi, S), -Fraction(s13_bi, S), -Fraction(s14_bi, S),
        -Fraction(terms_g["S15"], S), -Fraction(terms_g["S16"], S),
    ]
    c_chen = [
        Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 4), Fraction(1, 4), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
    ]
    a_ch, K_ex_ch, _, _, _, n_r_ch = verify_14var_chen_goldbach_4corner(
        c_chen, k1_fr, k2_fr, tc_fr, tsp_fr, Fraction(99, 100), False
    )
    M_chen = sum(b14_g[j] * c_chen[j] for j in range(14))
    require(M_chen > Fraction(1) if scale >= 2 else M_chen > 0, f"c_Chen M_full check failed: {M_chen}")
    K_an_ch3 = compute_K_anom_hi(a_ch, c3_use_hi, tbl)
    K_an_ch_old = compute_K_anom_hi(a_ch, c_an_hi, tbl)
    K_tot_ch3 = K_ex_ch + K_an_ch3
    th_N_ch3 = fdiv(M_chen, K_tot_ch3)
    th_N_ch_old = fdiv(M_chen, K_ex_ch + K_an_ch_old)
    th_q_ch3 = a_ch * th_N_ch3
    amp_str = ""
    if M_chen > Fraction(1):
        th_amp_ch3 = fdiv(M_chen - Fraction(1), K_tot_ch3)
        amp_str = f" [>1.00*Pi(N) for L(1,chi)logN<{frac_to_str(th_amp_ch3)}]"
    print(f"    c_Chen     (a={str(a_ch):<7s}, {n_r_ch} 4c<=0): M>=+{frac_to_str(M_chen)} | K_an^(3)<={frac_to_str_up(K_an_ch3)} "
          f"| Th_N^(3)>={frac_to_str(th_N_ch3)} (class_Can {frac_to_str(th_N_ch_old)}) | lim Th_q^(3)>={frac_to_str(th_q_ch3)}{amp_str} [PASS]")

    # Part 1B: Pure-BV Intermediate Non-Coprime Goldbach at nu_tilde = +1/3 (density rho = 2/3)!
    #   1B(i)  kappa=0 (theta_tw=1/2): 100% UNCONDITIONAL for 3 <= q <= exp((log N)^{1-delta}) (ZERO BFI/DH!)
    #   1B(ii) kappa>0 (theta_tw=1/2-kappa/2): Conditional sub-1/2 level budget (under small-d_1 character bound;
    #          scale-matched Th_q = kappa * Th_N applies when log q / log N -> kappa).
    # One-sided main-term density lower bound under L(1,chi)log N = eta_N:
    #   rho(N) >= (1 + 1/3)/2 - (1/6)*eta_N - o(1) = 2/3 - (1/6)*eta_N - o(1) (elementary hyperbola on h = 1*chi).
    # Since L_tw >= L_tw_lo > 0 and rho(N) > 0 for eta_N < 4:
    #   R_2(N)/Pi_G(N) >= ((2/3)*L_tw_lo - U3_hi) - (K_P2^RC(z,y) + (1/6)*L_tw_lo) * eta_N - o(1)!
    print("\n  [Part 1B] Pure-BV Intermediate Non-Coprime Goldbach at nu_tilde = +1/3 (rho = 2/3, e.g. 5|q, 5!|N):")
    print("            1B(i) kappa=0 (th=1/2): 100% UNCONDITIONAL for 3 <= q <= exp((log N)^{1-delta}) (ZERO BFI/DH!)")
    print("            1B(ii) kappa>0 (th=1/2-kappa/2): Conditional sub-1/2 budget (scale-matched Th_q=kappa*Th_N for log q/log N -> kappa)")
    rho_23 = Fraction(2, 3)
    bv_cache = {}
    bv_cases = [
        (0,     500000, 94000, 346000),
        (4000,  498000, 94000, 346000),
        (8000,  496000, 94000, 346000),
        (10000, 495000, 94000, 346000),
        (12000, 494000, 94000, 346000),
        (14000, 493000, 94000, 346000),
    ]
    best_bv_thq = None
    max_pos_kappa = 0
    for kap_q, th_q, z_q, y_q in bv_cases:
        require(2 * th_q + kap_q == Q, "expected th = 1/2 - kappa/2")
        L_lo, rho_L_lo, h3_lo, _, U3_hi, M_bv, K_p2_hi = eval_W_RC_2param(
            "gold", th_q, th_q, th_q, Q, z_q, y_q, y_q, rho_23, tbl, C_sw_g, scale, bilin_cache=bv_cache
        )
        require(L_lo > 0, f"expected L_lo > 0 at kappa={kap_q}")
        K_eff = K_p2_hi + fdiv(L_lo, Fraction(6))
        must_pos = (kap_q <= 14000) if scale >= 2 else (kap_q <= 12000)
        if must_pos:
            require(M_bv > 0, f"Thm 1B Pure-BV nu_tilde=+1/3 failed at kappa={kap_q}: M={M_bv}")
        if M_bv > 0:
            max_pos_kappa = kap_q
            th_N_bv = fdiv(M_bv, K_eff)
            require(th_N_bv < Fraction(1), "sanity: th_N < 1 guarantees rho(N) > 0")
            kap_fr = Fraction(kap_q, Q)
            th_q_bv = kap_fr * th_N_bv
            if best_bv_thq is None or th_q_bv > best_bv_thq[2]:
                best_bv_thq = (kap_q, th_N_bv, th_q_bv, M_bv)
            q_tag = f" | matched Th_q>={frac_to_str(th_q_bv)}" if kap_q > 0 else " | (q = N^{o(1)})"
            print(f"    kappa={kap_q:5d}/10^6 (th={th_q}/10^6, z={z_q}/10^6, y={y_q}/10^6): "
                  f"(2/3)*L>={frac_to_str(rho_L_lo)} | U3<={frac_to_str_up(U3_hi)} | M>=+{frac_to_str(M_bv)} "
                  f"| K_eff<={frac_to_str_up(K_eff)} | Th_N>={frac_to_str(th_N_bv)}{q_tag} [PASS]")
        else:
            print(f"    kappa={kap_q:5d}/10^6 (th={th_q}/10^6): M>=-{frac_to_str_up(-M_bv)} [NOT CERTIFIED POSITIVE AT scale={scale}]")
    exp_kap = 14000 if scale >= 2 else 12000
    require(max_pos_kappa >= exp_kap and best_bv_thq is not None and best_bv_thq[2] > 0,
            f"unexpected max_pos_kappa={max_pos_kappa} (expected >= {exp_kap})")
    print(f"    -> Certified Pure-BV nu_tilde=+1/3: 1B(i) UNCONDITIONAL at kappa=0 (3<=q<=exp((log N)^(1-delta))); "
          f"1B(ii) conditional sub-1/2 budget largest sampled positive kappa={max_pos_kappa}/10^6 "
          f"(peak sampled Th_q>={frac_to_str(best_bv_thq[2])} at kappa={best_bv_thq[0]}/10^6) [PASS]")
    return best_s3_thq, (max_pos_kappa, best_bv_thq)


# =============================================================================
# 9. Theorem 2: Exact Rational Structural Parameter Checks (Propositions 2.1-2.3)
# =============================================================================

def certify_theorem2_structural_parameters():
    """
    Exact rational verification of the algebraic factorization thresholds, asymmetric triply-WF
    obstruction counterexample below D^{1/3}, and parameter inequalities stated in
    Propositions 2.1-2.3 (doubly-WF prime absorption up to P_+ * D_0 <= D^{1/2} with limiting
    cutoff th/2, triply-WF equal-split D^{1/3} and asymmetric (0.19, 0.19, 0.62) obstructions,
    and sufficient sub-exponential cutoff y_0 = x^{eta/200}, y_0^2 = x^{eta/100} relative to
    Package #1's Q_1 = N*T^{-eta/50}).
    (Analytic proofs of Propositions 2.1-2.3 are given in Section 2 of the manuscript.)
    """
    print("\n" + "=" * 96)
    print("THEOREM 2: EXACT RATIONAL PARAMETER CHECKS FOR PROPOSITIONS 2.1-2.3 (WF CUTOFFS & SLACK)")
    print("=" * 96)

    th_bfi = Fraction(4, 7)
    th_spec = Fraction(233, 384)
    th_pasc = Fraction(5, 8)
    require(fdiv(th_bfi, Fraction(2)) == Fraction(2, 7), "doubly-WF BFI half check")
    require(fdiv(th_spec, Fraction(2)) == Fraction(233, 768) and fdiv(th_spec, Fraction(3)) == Fraction(233, 1152),
            "spectral half/third check")
    require(fdiv(th_pasc, Fraction(2)) == Fraction(5, 16) and fdiv(th_pasc, Fraction(3)) == Fraction(5, 24),
            "Pascadi half/third check")
    # Verify triply-WF obstruction gap D^{1/3} < D^{1/2} strictly for all three levels,
    # AND exact rational asymmetric counterexample below D^{1/3}:
    #   p ~ D^{3/10}, u ~ D^{39/200}, v ~ D^{1/5} (m = p*u*v), capacities (19/100, 19/100, 62/100).
    require(fdiv(th_spec, Fraction(3)) < fdiv(th_spec, Fraction(2)) and fdiv(th_pasc, Fraction(3)) < fdiv(th_pasc, Fraction(2)),
            "triply-WF < doubly-WF cutoff ordering")
    ep, eu, ev = Fraction(300, 1000), Fraction(195, 1000), Fraction(200, 1000)
    ec1, ec2, ec3 = Fraction(19, 100), Fraction(19, 100), Fraction(62, 100)
    require(ep < Fraction(1, 3) and ec1 + ec2 + ec3 == Fraction(1), "asymmetric triply-WF split check")
    require(3 * max(eu, ev) < Fraction(1) - ep, "d=uv inside Rosser-Iwaniec upper-sieve support at D/P_+")
    require(eu > ec1 and ev > ec1 and ep > ec1 and eu > ec2 and ev > ec2 and ep > ec2, "all primes exceed first two capacities")
    require(ep + eu + ev > ec3, "product p*u*v exceeds third capacity")
    # Also verify u, v < x^{0.122} on Spectral Twin level (233/384): 0.200 * (233/384) = 233/1920 < 122/1000.
    require(ev * th_spec < Fraction(122, 1000), "asymmetric counterexample u,v < x^{0.122} on Spectral 233/384")
    # Verify sufficient smooth-part slack in Prop 2.3: Package #1 takes Type-II cutoff d = eta/50 (Q_1 <= N*T^{-eta/50}
    # on Package #1's dyadic range T = x*(log x)^{-O(1)}); choosing y_0 = x^{eta/200} gives d_sm <= y_0^2 = x^{eta/100},
    # leaving ratio T^{eta/50}/x^{eta/100} = x^{eta/100}*(log x)^{-O(eta)} (dominating every fixed log power)!
    pkg1_q1_slack = Fraction(1, 50)
    y0_sq_exp = Fraction(2, 200)
    net_slack = pkg1_q1_slack - y0_sq_exp
    require(y0_sq_exp == Fraction(1, 100) and net_slack == Fraction(1, 100) > 0, "Prop 2.3 smooth slack check")
    z0_exp = Fraction(3, 4)
    maynard_exp = 2 * (Fraction(1) - z0_exp)
    rankin_exp = Fraction(1) - z0_exp
    lp_z0_exp = fdiv(z0_exp, Fraction(2))
    require(rankin_exp == Fraction(1, 4) and lp_z0_exp == Fraction(3, 8) and maynard_exp == Fraction(1, 2),
            "Prop 2.3 sub-exp hierarchy check")
    print(f"  [Prop 2.2] Doubly-WF limiting prime cutoffs (th/2, for P_+*D_0<=D^(1/2)): BFI=2/7, Spec=233/768, Pascadi=5/16 [VERIFIED]")
    print(f"             Triply-WF obstructions: equal-split above D^(1/3) AND asymmetric (0.19,0.19,0.62) at m=puv (0.300,0.195,0.200) below D^(1/3) [VERIFIED]")
    print(f"  [Prop 2.3] Sufficient smooth cutoff y_0=x^(eta/200) => y_0^2=x^(eta/100), ratio T^(eta/50)/x^(eta/100)=x^(eta/{net_slack.denominator})*(log x)^(-O(eta));")
    print(f"             Rankin({rankin_exp}) < LP({lp_z0_exp}) < Maynard({maynard_exp}) < 1 [VERIFIED]")


# =============================================================================
# 10. Theorem 3: Certified Conditional Zero-delta_corr Parity-Breaking Margins
#                on B_chi^- Beyond 1/2 (Cut th/2 Hybrid, Cut th/3 Hybrid, & Pure WF)
# =============================================================================

def certify_theorem3_bchi_minus_beyond_half_margins(tbl, C_sw_t, C_sw_g, scale):
    """
    Theorem 3: Under the explicit whole-sequence B_chi^- distribution hypotheses H_{B_chi^-}^{hyb}(th, c)
    (c in {th/2, th/3}) or H_{B_chi^-}^{pure}(th) of Section 2, certifies exact-Q zero-delta_corr
    parity-breaking margins M_tw > 0 and quantitative L(1, chi)log x thresholds Th_x^RC = M_tw / K_P2^RC(z, y)
    on B_chi^-(x) (asymptotic half-density rho = 1/2):
      - Part 3A-i  (Hybrid cut=th/2: level th on S & p < x^{th/2}, BV 1/2 on [x^{th/2}, x^y));
      - Part 3A-ii (Hybrid cut=th/3: level th on S & p < x^{th/3}, BV 1/2 on [x^{th/3}, x^y));
      - Part 3B    (Pure Doubly-WF H_{B_chi^-}^{pure}: y -> (th/2)^-, ZERO secondary interval, using exact
                    outward rational brackets [y_lo, y_hi] for non-terminating rational cutoffs 2/7 and 233/768!).
    """
    print("\n" + "=" * 96)
    print("THEOREM 3: CERTIFIED ZERO-delta_corr PARITY BREAKING ON B_chi^- BEYOND 1/2 (COND. ON H_{B_chi^-})")
    print("=" * 96)

    rho_half = Fraction(1, 2)
    bcache_t = {}
    bcache_g = {}

    # Conservative downward Q-scaled levels (th_q / Q <= exact rational level)
    th_17_32 = (17 * Q) // 32       # 531250 exact
    th_11_20 = (11 * Q) // 20       # 550000 exact
    th_4_7   = (4 * Q) // 7         # 571428 < 4/7
    th_233   = (233 * Q) // 384     # 606770 < 233/384
    th_5_8   = (5 * Q) // 8         # 625000 exact

    # Part 3A-i: Hybrid cut c_eta -> (th/2)^- (th on S & [z, c_eta), BV 1/2 on [c_eta, y))
    print("\n  [Part 3A-i] Hybrid H_{B_chi^-}^{hyb}(th, th/2) (th on S & p < x^{c_eta}, BV 1/2 on [x^{c_eta}, x^y), c_eta -> (th/2)^-):")
    hybrid_specs = [
        ("Twin Primes (Pure 5/8 U3)", "twin", C_sw_t, bcache_t, [
            ("FI 17/32",      th_17_32, 102000, 360000),
            ("FG 11/20",      th_11_20, 108000, 357000),
            ("BFI 4/7",       th_4_7,   112000, 357000),
            ("Spec 233/384",  th_233,   126000, 348000),
            ("Pascadi 5/8",   th_5_8,   137000, 334000),
        ]),
        ("Coprime Goldbach (233/384 U3)", "gold", C_sw_g, bcache_g, [
            ("FG 11/20",      th_11_20, 108000, 360000),
            ("BFI 4/7",       th_4_7,   114000, 357000),
            ("Spec 233/384",  th_233,   126000, 348000),
            ("Pascadi 5/8",   th_5_8,   137000, 334000),
        ]),
    ]
    hybrid_res = {}
    for label, mode, C_sw_hi, bcache, rows in hybrid_specs:
        print(f"\n    [{label}]")
        for tag, th_q, z_q, y_q in rows:
            cut_q = th_q // 2  # conservative: <= theta_tw / 2
            _, half_L, h3_lo, _, U3_hi, M_tw, K_p2 = eval_W_RC_2param(
                mode, th_q, th_q, 500000, cut_q, z_q, y_q, y_q, rho_half, tbl, C_sw_hi, scale, bilin_cache=bcache
            )
            must_pos = not (tag == "FI 17/32" and scale < 2)
            if must_pos:
                require(M_tw > 0, f"Thm 3A-i doubly-WF hybrid {label} {tag} failed: M_tw={M_tw}")
            if M_tw > 0:
                th_x = fdiv(M_tw, K_p2)
                eff_str = f"eff<={frac_to_str_up(fdiv(U3_hi, h3_lo))}" if h3_lo > 0 else "eff=n/a"
                hybrid_res[(mode, tag)] = (M_tw, K_p2, th_x)
                print(f"      {tag:<14s} (th>={th_q}/10^6, cut={cut_q}/10^6, z={z_q}/10^6, y={y_q}/10^6): "
                      f"0.5*L>={frac_to_str(half_L)} | U3<={frac_to_str_up(U3_hi)} ({eff_str}) "
                      f"| M>=+{frac_to_str(M_tw)} | K_P2<={frac_to_str_up(K_p2)} | Th_x>={frac_to_str(th_x)} [PASS]")
            else:
                print(f"      {tag:<14s} (th>={th_q}/10^6, cut={cut_q}/10^6, z={z_q}/10^6, y={y_q}/10^6): "
                      f"0.5*L>={frac_to_str(half_L)} | U3<={frac_to_str_up(U3_hi)} "
                      f"| M>=-{frac_to_str_up(-M_tw)} [NEEDS scale>=2]")

    # Part 3A-ii: Hybrid cut c_eta -> (th/3)^- (th on S & [z, c_eta), BV 1/2 on [c_eta, y))
    print("\n  [Part 3A-ii] Hybrid H_{B_chi^-}^{hyb}(th, th/3) (th on S & p < x^{c_eta}, BV 1/2 on [x^{c_eta}, x^y), c_eta -> (th/3)^-):")
    tri_specs = [
        ("Twin Pure 5/8",  "twin", C_sw_t, bcache_t, "Spec 233/384 (cut=233/1152)", th_233, (233 * Q) // 1152, 122000, 348000, scale >= 2),
        ("Twin Pure 5/8",  "twin", C_sw_t, bcache_t, "Pascadi 5/8  (cut=5/24)",     th_5_8, (5 * Q) // 24,     128000, 346000, True),
        ("Gold 233/384",   "gold", C_sw_g, bcache_g, "Spec 233/384 (cut=233/1152)", th_233, (233 * Q) // 1152, 121000, 352000, False),
        ("Gold 233/384",   "gold", C_sw_g, bcache_g, "Pascadi 5/8  (cut=5/24)",     th_5_8, (5 * Q) // 24,     128000, 348000, True),
    ]
    for label, mode, C_sw_hi, bcache, tag, th_q, cut_q, z_q, y_q, must_pos in tri_specs:
        require(3 * cut_q <= th_q, f"cut=th/3 check failed: 3*{cut_q} > {th_q}")
        _, half_L, h3_lo, _, U3_hi, M_tw, K_p2 = eval_W_RC_2param(
            mode, th_q, th_q, 500000, cut_q, z_q, y_q, y_q, rho_half, tbl, C_sw_hi, scale, bilin_cache=bcache
        )
        if must_pos:
            require(M_tw > 0, f"Thm 3A-ii cut=th/3 hybrid {label} {tag} failed: M_tw={M_tw}")
        if M_tw > 0:
            th_x = fdiv(M_tw, K_p2)
            print(f"    {label:<14s} | {tag:<28s} (cut={cut_q}/10^6, z={z_q}/10^6, y={y_q}/10^6): "
                  f"0.5*L>={frac_to_str(half_L)} | U3<={frac_to_str_up(U3_hi)} | M>=+{frac_to_str(M_tw)} "
                  f"| K_P2<={frac_to_str_up(K_p2)} | Th_x>={frac_to_str(th_x)} [PASS]")
        else:
            print(f"    {label:<14s} | {tag:<28s} (cut={cut_q}/10^6, z={z_q}/10^6, y={y_q}/10^6): "
                  f"0.5*L>={frac_to_str(half_L)} | U3<={frac_to_str_up(U3_hi)} | M>=-{frac_to_str_up(-M_tw)} [NOT CERTIFIED POSITIVE]")

    # Part 3B: Pure Doubly-WF H_{B_chi^-}^{pure}(th): W_RC(z, y -> (th/2)^-) using EXACT outward brackets [y_lo, y_hi]!
    print("\n  [Part 3B] Pure Doubly-WF H_{B_chi^-}^{pure}(th): W_RC(z, y -> (th/2)^-) (ZERO secondary interval; exact outward [y_lo, y_hi]):")
    # Exact outward brackets enclosing exact rational y = 2/7, 233/768, 5/16:
    y27_lo, y27_hi = (2 * Q) // 7, cdiv(2 * Q, 7)             # [285714, 285715]
    y233_lo, y233_hi = (233 * Q) // 768, cdiv(233 * Q, 768)   # [303385, 303386]
    y516 = (5 * Q) // 16                                      # 312500 exact
    require(7 * y27_lo <= 2 * Q <= 7 * y27_hi and 768 * y233_lo <= 233 * Q <= 768 * y233_hi and 16 * y516 == 5 * Q,
            "exact outward rational y brackets failed")
    pure_wf_specs = [
        ("Twin Pure 5/8",  "twin", C_sw_t, bcache_t, "BFI 4/7 (exact y=2/7)",         th_4_7, 159000, y27_lo,  y27_hi),
        ("Twin Pure 5/8",  "twin", C_sw_t, bcache_t, "Spec 233/384 (exact y=233/768)", th_233, 158000, y233_lo, y233_hi),
        ("Twin Pure 5/8",  "twin", C_sw_t, bcache_t, "Pascadi 5/8 (exact y=5/16)",    th_5_8, 151000, y516,    y516),
        ("Gold 233/384",   "gold", C_sw_g, bcache_g, "Spec 233/384 (exact y=233/768)", th_233, 159000, y233_lo, y233_hi),
        ("Gold 233/384",   "gold", C_sw_g, bcache_g, "Pascadi 5/8 (exact y=5/16)",    th_5_8, 155000, y516,    y516),
    ]
    for label, mode, C_sw_hi, bcache, tag, th_q, z_q, y_lo_q, y_hi_q in pure_wf_specs:
        require(2 * y_lo_q <= th_q, f"pure WF requires y_lo <= th/2: 2*{y_lo_q} > {th_q}")
        _, half_L, h3_lo, _, U3_hi, M_tw, K_p2 = eval_W_RC_2param(
            mode, th_q, th_q, th_q, Q, z_q, y_lo_q, y_hi_q, rho_half, tbl, C_sw_hi, scale, bilin_cache=bcache
        )
        must_pos = not (tag == "BFI 4/7 (exact y=2/7)" and scale < 2)
        if must_pos:
            require(M_tw > 0, f"Thm 3B pure WF {label} {tag} failed: M_tw={M_tw}")
        if M_tw > 0:
            th_x = fdiv(M_tw, K_p2)
            print(f"    {label:<14s} | {tag:<30s} (z={z_q}/10^6, y in [{y_lo_q},{y_hi_q}]/10^6): "
                  f"0.5*L>={frac_to_str(half_L)} | U3<={frac_to_str_up(U3_hi)} "
                  f"| M>=+{frac_to_str(M_tw)} | K_P2<={frac_to_str_up(K_p2)} | Th_x>={frac_to_str(th_x)} [PASS]")
        else:
            print(f"    {label:<14s} | {tag:<30s} (z={z_q}/10^6, y in [{y_lo_q},{y_hi_q}]/10^6): "
                  f"0.5*L>={frac_to_str(half_L)} | U3<={frac_to_str_up(U3_hi)} "
                  f"| M>=-{frac_to_str_up(-M_tw)} [NEEDS scale>=2]")
    return hybrid_res


# =============================================================================
# 11. Theorem 4: Compressed Critical Thresholds theta_tw* <= 0.511 / 0.513
#                & Parametric Goldbach Density-Sensitivity Map rho -> theta_tw*(rho)
# =============================================================================

def certify_theorem4_compressed_thresholds_and_phase_map(tbl, C_sw_t, C_sw_g, scale):
    """
    Theorem 4:
      - Part 4A: Moving the Richert-Chen cutoff y > 1/3 (while enforcing s_min >= 1 and 3*y >= 1 - z)
        shatters Package #41's fixed-cutoff 0.520 barrier and compresses the certified sufficient
        constant B_chi^- level theta_tw* from 0.524 / 0.528 down to:
          * Twin Primes (Pure 5/8 U3):        theta_tw* <= 0.511 (gap above BV 1/2 slashed to +0.011!)
          * Coprime Binary Goldbach (233/384): theta_tw* <= 0.513 (gap above BV 1/2 slashed to +0.013!)
        Also certifies the huge margins at constant 4/7 (+0.35+) and 233/384 (+0.49+).
      - Part 4B: Parametric Goldbach density-sensitivity map rho -> sufficient constant level theta_tw*(rho)
        for rho = (1 + nu_tilde)/2 across rho in {1, 2/3, 3/5, 1/2, 2/5, 1/3, 1/4} (noting rho=1/2 is the
        growing-coprime limit q->inf and rho=1/4 is an unattained parametric benchmark).
    """
    print("\n" + "=" * 96)
    print("THEOREM 4: COMPRESSED SUFFICIENT LEVELS theta_tw* <= 0.511 / 0.513 (BREAKING 0.520 BARRIER!)")
    print("           & PARAMETRIC GOLDBACH DENSITY-SENSITIVITY MAP rho -> theta_tw*(rho)")
    print("=" * 96)

    rho_half = Fraction(1, 2)
    bcache_t = {}
    bcache_g = {}

    print("\n  [Part 4A] Constant-Level 2-Parameter W_RC(z, y) on B_chi^- (rho = 1/2, y > 1/3):")
    const_specs = [
        ("Twin Primes (Pure 5/8)", "twin", C_sw_t, bcache_t, 511000 if scale >= 2 else 512000, [
            (500000,  94000, 366000),
            (510000,  96000, 370000),
            (511000,  96000, 370000),
            (512000,  96000, 370000),
            (515000,  96000, 372000),
            (520000,  98000, 372000),
            (571428, 104000, 390000),
            (606770, 108000, 396000),
        ]),
        ("Coprime Goldbach (233/384)", "gold", C_sw_g, bcache_g, 513000 if scale >= 2 else 514000, [
            (500000,  96000, 366000),
            (512000,  96000, 372000),
            (513000,  97000, 372000),
            (514000,  97000, 372000),
            (515000,  97000, 374000),
            (520000,  98000, 375000),
            (571428, 104000, 390000),
            (606770, 108000, 399000),
        ]),
    ]
    first_pos_4a = {}
    for label, mode, C_sw_hi, bcache, named_th, rows in const_specs:
        print(f"\n    [{label}]")
        fpos = None
        named_ok = False
        for th_q, z_q, y_q in rows:
            _, half_L, h3_lo, _, U3_hi, M_tw, K_p2 = eval_W_RC_2param(
                mode, th_q, th_q, th_q, Q, z_q, y_q, y_q, rho_half, tbl, C_sw_hi, scale, bilin_cache=bcache
            )
            eff_str = f"eff<={frac_to_str_up(fdiv(U3_hi, h3_lo))}" if h3_lo > 0 else "eff=n/a"
            m_tag = f"+{frac_to_str(M_tw)}" if M_tw >= 0 else f"-{frac_to_str_up(-M_tw)}"
            if M_tw > 0:
                th_x = fdiv(M_tw, K_p2)
                pflag = f" | K_P2<={frac_to_str_up(K_p2)}, Th_x>={frac_to_str(th_x)} [BREAK!]"
                if fpos is None:
                    fpos = (th_q, z_q, y_q, M_tw)
            else:
                pflag = ""
            if th_q == named_th:
                require(M_tw > 0, f"named Thm 4A witness th={named_th} failed for {label}: M={M_tw}")
                named_ok = True
            print(f"      th={th_q}/10^6, z={z_q}/10^6, y={y_q}/10^6: 0.5*L>={frac_to_str(half_L)} "
                  f"| U3<={frac_to_str_up(U3_hi)} ({eff_str}) | M>={m_tag}{pflag}")
        require(named_ok and fpos is not None and fpos[0] <= named_th,
                f"Thm 4A failed to break at {named_th} for {label}: got {fpos}")
        first_pos_4a[mode] = fpos

    # Part 4B: Parametric Density-Sensitivity Map rho -> certified sufficient constant level theta_tw*(rho)
    print("\n  [Part 4B] Parametric Goldbach Density-Sensitivity Map rho = (1 + nu_tilde)/2 -> Sufficient theta_tw*(rho):")
    phase_specs = [
        ("rho = 1   (nu_tilde=+1: 3|q,3!|N / constr)", Fraction(1, 1),   466000 if scale >= 2 else 468000,  86000, 334000),
        ("rho = 2/3 (nu_tilde=+1/3: 5|q,5!|N -> BV!)", Fraction(1, 3),   493000 if scale >= 2 else 494000,  94000, 346000),
        ("rho = 3/5 (nu_tilde=+1/5: 7|q,7!|N)",        Fraction(1, 5),   502000 if scale >= 2 else 503000,  95000, 356000),
        ("rho = 1/2 (coprime limit q->inf, nu->0)",    Fraction(0, 1),   513000 if scale >= 2 else 514000,  97000, 372000),
        ("rho = 2/5 (nu_tilde=-1/5: 7|q,7!|N neg)",    Fraction(-1, 5),  529000 if scale >= 2 else 531000, 100000, 386000),
        ("rho = 1/3 (nu_tilde=-1/3: 5|q,5!|N neg)",    Fraction(-1, 3),  545000 if scale >= 2 else 547000, 102000, 396000),
        ("rho = 1/4 (parametric benchmark, unatt.)",   Fraction(-1, 2),  571428, 106000, 412000),
    ]
    for desc, nu_t, th_q, z_q, y_q in phase_specs:
        rho_fr = fdiv(Fraction(1) + nu_t, Fraction(2))
        _, rho_L, _, _, U3_hi, M_tw, K_p2 = eval_W_RC_2param(
            "gold", th_q, th_q, th_q, Q, z_q, y_q, y_q, rho_fr, tbl, C_sw_g, scale, bilin_cache=bcache_g
        )
        require(M_tw > 0, f"Thm 4B density map {desc} failed at th={th_q}: M={M_tw}")
        print(f"    {desc:<44s}: th*<={th_q}/10^6 (z={z_q}/10^6, y={y_q}/10^6) "
              f"| rho*L>={frac_to_str(rho_L)} | U3<={frac_to_str_up(U3_hi)} | M>=+{frac_to_str(M_tw)} [PASS]")
    return first_pos_4a


# =============================================================================
# 12. Main Entry Point
# =============================================================================

def main():
    t0_ns = time.monotonic_ns()
    scale = 2
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--scale":
        scale = int(args[1])
    elif len(args) != 0:
        require(False, "Usage: certify_bchi_minus_beyond_half_and_sifted_goldbach_exact_Q.py [--scale 1|2]")
    require(scale in (1, 2), f"scale must be 1 or 2, got {scale}")

    print("=" * 96)
    print(f"PHASE 36 (PACKAGE #42): BREAKING THE B_chi^- 1/2-BARRIER & ZERO-delta_corr PARITY BREAKING")
    print(f"  100% Pure Exact-Q Certifier | scale={scale} | ZERO float, ZERO assert, ZERO '/', stdlib only")
    print("=" * 96)

    # 1. Exact special functions, C1 tail guard, 995 fixed-nu WF dispersion checks, and C_an enclosure
    _, _, eg_lo, eg_hi = compute_egamma()
    tbl = SieveTables(eg_lo, eg_hi, M=1000, S_MAX=14, U_MAX=10)
    eng_t = LevelEngine("twin", tbl)
    eng_g = LevelEngine("gold", tbl)
    z0_q, z_sw_q = 2000, 200000
    c1_tail_only = eng_t._int_t3_1_minus_f(199295, 200000, 198590, 199295, 193793, 20, 198590)
    require(c1_tail_only > 124640 * 10**9, f"C1 tail-only regression detected: got {c1_tail_only}")
    c1_full = eng_t._int_t3_1_minus_f(199295, 200000, 198590, 199295, z0_q, 20, 198590)
    require(c1_full > 126 * 10**14, f"C1 full regression detected: got {c1_full}")
    print(f"\n[INIT] e^gamma in [{fmt_s(eg_lo, 9)}, {fmt_s_up(eg_hi, 9)}] | C1 tail-only >= {fmt_s(c1_tail_only)}, full >= {fmt_s(c1_full)} [PASS]")

    n_wf_checks = 0
    for mode, bps in [("twin", (166667, 375000)), ("gold", (203125, 320312, 320313, 393229))]:
        pts = sorted(set(range(1000, 496000, 1000)) | set(bps))
        for nu_q in pts:
            verify_wf_dispersion_margin_exact(mode, nu_q, 100)
            n_wf_checks += 1
    require(n_wf_checks == 995, f"expected 995 unique fixed-nu WF checks, got {n_wf_checks}")
    print(f"[INIT] Fixed-nu pure 2-factor WF dispersion margins verified: {n_wf_checks}/995 unique exact Q checks [PASS]")

    c_an_lo, c_an_hi, n_primes_an = compute_C_an_bounds(P_max=50000)
    print(f"[INIT] Uniform Euler product C_an in [{frac_to_str(c_an_lo)}, {frac_to_str_up(c_an_hi)}] ({n_primes_an} odd primes <= 50000) [PASS]")

    # 2. Upstream exact-Q baseline sieve constants for Twin Pure 5/8 and Goldbach 233/384
    G_sw_t = eng_t.compute_G_sw_upper(z_sw_q, z0_q, 110 * scale, 20 * scale)
    G_sw_g = eng_g.compute_G_sw_upper(z_sw_q, z0_q, 110 * scale, 20 * scale)
    C_sw_t = div_pos_hi(G_sw_t, eg_lo)
    C_sw_g = div_pos_hi(G_sw_g, eg_lo)
    terms_g = eng_g.compute_linear_sieve_11_terms(85000, 148000, 260000, z0_q, G_sw_g, scale)
    print(f"[INIT] Upstream exact-Q switching constants: C_sw(Twin) <= {fmt_s_up(C_sw_t)}, C_sw(Gold) <= {fmt_s_up(C_sw_g)}")

    # 3. Theorem 1: Sifted local correlation, 3|q sifted-constructive class, & Pure-BV nu_tilde=+1/3 Goldbach
    best_s3_thq, (max_pos_kappa, best_bv_thq) = certify_theorem1_sifted_goldbach_and_pure_bv(
        tbl, eng_g, terms_g, z0_q, G_sw_g, C_sw_g, c_an_lo, c_an_hi, scale
    )

    # 4. Theorem 2: Exact rational parameter verification for Propositions 2.1-2.3
    certify_theorem2_structural_parameters()

    # 5. Theorem 3: Certified conditional zero-delta_corr parity breaking on B_chi^- beyond 1/2
    hybrid_res = certify_theorem3_bchi_minus_beyond_half_margins(tbl, C_sw_t, C_sw_g, scale)

    # 6. Theorem 4: Compressed thresholds theta_tw* <= 0.511 / 0.513 & parametric density-sensitivity map
    first_pos_4a = certify_theorem4_compressed_thresholds_and_phase_map(tbl, C_sw_t, C_sw_g, scale)

    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1000000
    print("\n" + "=" * 96)
    print(f"ALL PHASE 36 (PACKAGE #42) EXACT-Q CERTIFICATIONS PASSED (scale={scale}, elapsed={elapsed_ms} ms)")
    print(f"  - Thm 1A (3|q,3!|N Sifted-Constructive): ALL 10 odd 3|q,4!|q discs covered; S_1/4 lim Th_q^(3) >= {frac_to_str(best_s3_thq[2])}")
    print(f"  - Thm 1B (Pure-BV nu_tilde=+1/3): 1B(i) UNCOND kappa=0; 1B(ii) cond. largest sampled positive kappa={max_pos_kappa}/10^6 (peak sampled Th_q>={frac_to_str(best_bv_thq[2])} at kappa={best_bv_thq[0]}/10^6)")
    print(f"  - Thm 3A-i (Hybrid cut=th/2 BFI 4/7 Twin): M >= +{frac_to_str(hybrid_res[('twin', 'BFI 4/7')][0])}, Th_x >= {frac_to_str(hybrid_res[('twin', 'BFI 4/7')][2])}")
    print(f"  - Thm 3A-i (Hybrid cut=th/2 Spec 233/384 Gold): M >= +{frac_to_str(hybrid_res[('gold', 'Spec 233/384')][0])}, Th_x >= {frac_to_str(hybrid_res[('gold', 'Spec 233/384')][2])}")
    print(f"  - Thm 4A (Compressed theta_tw*): Twin <= {first_pos_4a['twin'][0]}/10^6, Goldbach <= {first_pos_4a['gold'][0]}/10^6")
    print("=" * 96)


if __name__ == "__main__":
    main()

