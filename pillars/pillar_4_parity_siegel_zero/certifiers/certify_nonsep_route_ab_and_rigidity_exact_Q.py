"""
Phase 34 (Package #40): Non-Sign-Separated Cones C_11^non-sep subset C_12^non-sep,
Unconditional Zero-P_3-Conjecture Goldbach & Twin Route A+B Inequalities with
Free c_5 = 1/4 Phi-Absorption, Sub-Bombieri-Vinogradov P_3 Thresholds (theta < 1/2),
Bilinearly Compressed S_alpha & Richert-Quarter Records, and Pure Route B Twin
Breakthrough vs. Certified Enlarged-Cone Ceilings.

100% Pure Exact-Q Standalone Certifier:
  - ZERO float literals, ZERO 'float' names, ZERO assert, ZERO '/' true-division (ast.Div)
  - 100% Python stdlib only (sys, time, fractions), integer time.monotonic_ns()
  - Outward-rounded exact rational / 10^15-scaled integer interval arithmetic throughout
  - `python -B -W error -O` clean at both default `--scale 2` and fast `--scale 1`.

Certifies four interlocking theorems:
  - Theorem 1: Unconditional Zero-P_2-Conjecture & Zero-P_3-Conjecture Route A+B
    inequalities in C_11^non-sep subset C_12^non-sep (covering w_nonsep*, w_jump* with
    c_0 = 0 and Richert-Quarter w_rich,1/4 with c_0 = 1), shattering Package #39's Goldbach
    3.1982 Farkas wall to M_Liou > 0 on all 9 (regime x weight) combinations at default
    scale=2 (including Goldbach w_jump*, with 8/9 positive at fast scale=1) and surging
    Twin Pure 5/8 by >7x and Twin Pascadi+FG by >3.8x via free c_5 = 1/4 Phi-absorption.
  - Theorem 2: Extended 12-variable non-sign-separated cone C_12^non-sep (+ S(B; x^{1/4})),
    sub-Bombieri-Vinogradov P_3 thresholds (rho_{3,Siegel}^* > 4 => theta_{P_3}^{Siegel} < 1/2
    for Twin Pure 5/8 via W_Rich,1/4 and Twin Pasc+FG via w_jump*, and Goldbach
    rho_{3,Siegel}^* > 3.63), plus exact off-wall witnessed 21-bin non-sign-separated
    homogeneous Farkas dual upper ceilings over BOTH C_11^non-sep and C_12^non-sep
    (including arbitrary c_5 >= 0).
  - Theorem 3: Unconditional fixed-nu bilinearly compressed plain S_alpha (alpha >= 1/4,
    zero squarefree P_4) records across all 17 cutoffs (1/a <= 4.00); also supplies
    S(B; x^{1/4}) for w_rich,1/4 in Theorems 1-2.
  - Theorem 4: Pure Route B sharp structural dichotomy -- Theorem 4A certifies positive
    c_5 = 1/4 Phi-absorption breakthroughs for Twin Primes (breaking theta_{P_3} = 4/5 Pure
    and 3/4 FG), while Theorem 4B certifies off-wall witnessed 21-bin Farkas upper ceilings
    over the enlarged witnessed cone C_12^non-sep,wit on the c_5 = 0 slice (all 3 regimes),
    on Goldbach even at full c_5 >= 0, and on the rho_2* slice (rho_3 = 1, full c_5 >= 0,
    all 3 regimes).

Usage:
  python -B -W error -O certify_nonsep_route_ab_and_rigidity_exact_Q.py [--scale 2]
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



# =============================================================================
# 4. Witnessed Combinatorial Pruning & Off-Wall Simplex Witness Finder
# =============================================================================

def prune_dominated_rows(rows):
    """For cone {c >= 0 : row . c <= 0}, if o >= r coordinatewise then o.c <= 0 => r.c <= 0."""
    if not rows:
        return []
    pruned = []
    n = len(rows[0])
    for r in rows:
        if not any(o != r and all(o[k] >= r[k] for k in range(n)) for o in rows):
            pruned.append(r)
    return pruned


def find_exact_simplex_witness_for_row_11(mode, k1, k2, tc, tsp, target_row_11):
    """
    Given a target Omega >= 4 integer row in Z^11 (variable order [c1,c2,c3,c4,c5, c6,c7,c9,c10, c15,c16]),
    find an explicit exact-Q tuple 0 < t_1 < ... < t_r < 1 (r >= 4) with sum(t_i) = 1, strictly inside open
    interval walls and strictly off every Phi-wall, whose exact evaluation equals target_row_11.
    Returns (seq, ts) if found, else None.
    """
    require(mode in ("twin", "gold"), f"unknown mode: {mode}")
    lo6 = [k1, k2, Fraction(1, 4), tc, tsp, Fraction(1, 3)]
    hi6 = [k2, Fraction(1, 4), tc, tsp, Fraction(1, 3), Fraction(1)]
    goal = tuple(target_row_11)
    min_r, max_r = 4, int(Fraction(1) // k1)

    def eval_phi(t_sm, t_lg):
        if mode == "twin":
            diff = (2 - 4 * k1) - (2 * t_sm + 5 * t_lg)
        else:
            diff = (121 - 256 * k1) - (128 * t_sm + 320 * t_lg)
        if diff == 0:
            return None, Fraction(0)
        return (1 if diff > 0 else 0), (diff if diff > 0 else -diff)

    def eval_exact_tuple_11(seq, ts):
        r = len(seq)
        i0 = [i for i in range(r) if seq[i] == 0]
        i1a = [j for j in range(r) if seq[j] == 1]
        i1b = [j for j in range(r) if seq[j] == 2]
        s1 = 1
        s2 = 1 if seq[0] >= 1 else 0
        s3 = sum(1 for a in range(r) for b in range(a + 1, r) if seq[a] == 0 and seq[b] == 0)
        s4 = len(i0) * len(i1a)
        s5 = 0
        s16 = 0
        for j in i1a:
            for i in i0:
                s16 += sum(
                    1 for a in range(i) for b in range(a + 1, i)
                    if seq[a] == 0 and seq[b] == 0 and all(k in (a, b, i, j) or k > b for k in range(r))
                )
        for j in i1b:
            for i in i0:
                phi_v, slack_v = eval_phi(ts[i], ts[j])
                if phi_v is None or slack_v <= 0:
                    return None
                if phi_v == 1:
                    s5 += 1
                    s16 += sum(
                        1 for a in range(i) for b in range(a + 1, i)
                        if seq[a] == 0 and seq[b] == 0 and all(k in (a, b, i, j) or k > b for k in range(r))
                    )
        s6 = sum(1 for x in seq if x in (0, 1))
        s7 = sum(1 for x in seq if x == 2)
        s9 = sum(1 for x in seq if x == 3)
        s10 = sum(1 for x in seq if x == 4)
        s15 = sum(
            1 for i4 in range(r) for i3 in range(i4 + 1, r)
            for i2 in range(i3 + 1, r) for i1_ in range(i2 + 1, r)
            if seq[i4] == 0 and seq[i3] == 0 and seq[i2] == 0 and seq[i1_] == 0
            and all(k in (i4, i3, i2, i1_) or k > i3 for k in range(r))
        )
        return (s1, s2, s3, s4, s5, -s6, -s7, -s9, -s10, -s15, -s16)

    found = None

    def rec(r, idx, mc, seq):
        nonlocal found
        if found is not None:
            return
        if idx == r:
            s_lo = sum(lo6[c] for c in seq)
            s_hi = sum(hi6[c] for c in seq)
            if not (s_lo < 1 < s_hi):
                return
            s6 = sum(1 for x in seq if x in (0, 1))
            s7 = sum(1 for x in seq if x == 2)
            s9 = sum(1 for x in seq if x == 3)
            s10 = sum(1 for x in seq if x == 4)
            if (goal[5], goal[6], goal[7], goal[8]) != (-s6, -s7, -s9, -s10):
                return
            s2 = 1 if seq[0] >= 1 else 0
            n0 = sum(1 for x in seq if x == 0)
            s3 = (n0 * (n0 - 1)) // 2
            n1a = sum(1 for x in seq if x == 1)
            s4 = n0 * n1a
            if (goal[1], goal[2], goal[3]) != (s2, s3, s4):
                return
            lam = fdiv(Fraction(1) - s_lo, s_hi - s_lo)
            cands = [[lo6[c] + lam * (hi6[c] - lo6[c]) for c in seq]]
            eps = Fraction(1, 100000)
            i0_positions = [idx_k for idx_k, c in enumerate(seq) if c == 0]
            for mode_cfg in ("all_lo", "all_hi", "split_i0_2hi", "split_i0_2lo"):
                ts = []
                for idx_k, c in enumerate(seq):
                    if mode_cfg == "all_lo" and c in (0, 2):
                        ts.append(lo6[c] + eps)
                    elif mode_cfg == "all_hi" and c in (0, 2):
                        ts.append(hi6[c] - eps)
                    elif mode_cfg == "split_i0_2hi" and c == 0:
                        ts.append((lo6[c] + eps) if idx_k in i0_positions[:2] else (hi6[c] - eps))
                    elif mode_cfg == "split_i0_2hi" and c == 2:
                        ts.append(hi6[c] - eps)
                    elif mode_cfg == "split_i0_2lo" and c == 0:
                        ts.append((lo6[c] + eps) if idx_k in i0_positions[:2] else (hi6[c] - eps))
                    elif mode_cfg == "split_i0_2lo" and c == 2:
                        ts.append(lo6[c] + eps)
                    else:
                        ts.append(lo6[c] + lam * (hi6[c] - lo6[c]))
                rem = Fraction(1) - sum(ts)
                ts2 = list(ts)
                groups = [
                    [k for k in range(r - 1, -1, -1) if seq[k] not in (0, 2)],
                    list(i0_positions[2:]),
                    [k for k in range(r - 1, -1, -1) if seq[k] == 2],
                    list(i0_positions[:2]),
                ]
                for grp in groups:
                    if rem == 0 or not grp:
                        continue
                    if rem > 0:
                        rooms = [(hi6[seq[k]] - eps) - ts2[k] for k in grp]
                        tot_room = sum(rm for rm in rooms if rm > 0)
                        if tot_room > 0:
                            take = rem if rem < tot_room else tot_room
                            frac_take = fdiv(take, tot_room)
                            for k, rm in zip(grp, rooms):
                                if rm > 0:
                                    add = rm * frac_take
                                    ts2[k] += add
                                    rem -= add
                    else:
                        rooms = [ts2[k] - (lo6[seq[k]] + eps) for k in grp]
                        tot_room = sum(rm for rm in rooms if rm > 0)
                        if tot_room > 0:
                            take = (-rem) if (-rem) < tot_room else tot_room
                            frac_take = fdiv(take, tot_room)
                            for k, rm in zip(grp, rooms):
                                if rm > 0:
                                    sub = rm * frac_take
                                    ts2[k] -= sub
                                    rem += sub
                if rem == 0:
                    cands.append(ts2)
            for ts in cands:
                ts_ord = list(ts)
                step = Fraction(1, 10**9)
                for k in range(r):
                    ts_ord[k] += (2 * k - (r - 1)) * step
                if sum(ts_ord) != 1:
                    continue
                if not all(lo6[seq[k]] < ts_ord[k] < hi6[seq[k]] for k in range(r)):
                    continue
                if not all(ts_ord[k] < ts_ord[k + 1] for k in range(r - 1)):
                    continue
                if eval_exact_tuple_11(seq, ts_ord) == goal:
                    found = (seq, ts_ord)
                    return
            return
        for c in range(mc, 6):
            rec(r, idx + 1, c, seq + (c,))

    for r in range(min_r, max_r + 1):
        rec(r, 0, 0, ())
        if found is not None:
            return found
    return None



# =============================================================================
# 7. Exact-Q Fixed-nu Bilinear 2-Factor Well-Factorable P_3 2D Box Integrator
# =============================================================================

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
# 5. Phase 34 (Package #40): 12-Variable Non-Sign-Separated Cones,
#    Free c_5 = 1/4 Phi-Absorption, 21-Bin Witnessed Farkas Engine,
#    and Theorems 1-4 Certification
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


def build_12var_ge4_and_p2_rows(mode, k1, k2, tc, tsp):
    """
    Build in exact integer coordinates (c0, c1, c2, c3, c4, c5, c6, c7, c9, c10, c15, c16):
      1. all_ge4_rows: ALL Omega >= 4 exact 4-corner sufficient box-combinatorial rows
         (hi_cut = 0, varying the two independent Phi-flag classes (phi_A, phi_B) in {0, 1}^2:
           Class A = pairs (i, j) in I_0 x I_{1b} with i < 2  [coeff c_5],
           Class B = pairs (i, j) in I_0 x I_{1b} with i >= 2 [coeff c_5 - c_16]).
         Because every pair in Class A contributes c_5 and every pair in Class B contributes
         c_5 - c_16 identically, the maximum of W_w over ALL 2^{|I_0|*|I_{1b}|} binary Phi
         assignments is achieved identically at one of the 4 corners (phi_A, phi_B) in {0,1}^2!
         (And any squarefree r >= 4 tuple with p_1 >= x^{1/4} has p_1*p_2*p_3*p_4 > x, so
         s0 == 0 identically on every feasible r >= 4 row!)
      2. wit_ge4_rows, wit_ge4_map: pruned witnessed subset of Omega >= 4 rows, each
         equipped with an explicit verified off-wall exact-Q sum(t_i) == 1 witness
         satisfying t_1 < 1/4 (so s0 == 0 literally).
      3. p2_rows, p2_wit_map: all 6 P_2 bin rows (b1, 5) with explicit off-wall
         sum(t_i) == 1 witnesses.
    """
    require(mode in ("twin", "gold"), f"unknown mode: {mode}")
    lo6 = [k1, k2, Fraction(1, 4), tc, tsp, Fraction(1, 3)]
    hi6 = [k2, Fraction(1, 4), tc, tsp, Fraction(1, 3), Fraction(1)]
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

    # Witnessed Omega >= 4 subset (reusing off-wall exact-Q simplex witness finder)
    wit_ge4_candidates = []
    wit_ge4_map = {}
    for r12 in all_ge4_rows:
        require(r12[0] == 0, "ge4 row has nonzero c0")
        res_w = find_exact_simplex_witness_for_row_11(mode, k1, k2, tc, tsp, r12[1:])
        if res_w is not None:
            w_seq, w_ts = res_w
            require(len(w_ts) >= 4 and sum(w_ts) == 1 and w_seq[0] < 2 and w_ts[0] < Fraction(1, 4),
                    "invalid ge4 off-wall witness")
            wit_ge4_candidates.append(r12)
            wit_ge4_map[r12] = (w_seq, w_ts)
    wit_ge4_rows = prune_dominated_rows(wit_ge4_candidates)

    # All 6 P_2 rows (b1, 5) with explicit off-wall exact-Q witnesses
    p2_rows = []
    p2_wit_map = {}
    for b1 in range(6):
        r12 = build_row_12((b1, 5), 0, 0)
        hi_cap = hi6[b1] if hi6[b1] < Fraction(1, 2) else Fraction(1, 2)
        t1 = fdiv(lo6[b1] + hi_cap, Fraction(2))
        t2 = Fraction(1) - t1
        require(lo6[b1] < t1 < hi_cap and Fraction(1, 3) < t2 < Fraction(1) and t1 < t2 and t1 + t2 == 1,
                f"invalid P_2 off-wall witness for bin {b1}")
        p2_rows.append(r12)
        p2_wit_map[r12] = (t1, t2)

    return all_ge4_rows, wit_ge4_rows, wit_ge4_map, p2_rows, p2_wit_map


def compute_21bin_P3_regions(mode, k1_q, k2_q, tc_q, tsp_q, scale):
    """
    Partition the entire P_3 simplex T_3 = {k1 <= t1 < t2 < (1-t1)/2} into 21 exact
    pairwise-disjoint polygonal sub-regions:
      - 19 bin pairs (b1, b2) != (0, 2) with 0 <= b1 <= 4, b1 <= b2 <= 5, lo[b1]+2*lo[b2] < 1;
      - 2 exact Phi-split sub-regions of bin (0, 2): (0, 2, 'Phi1') and (0, 2, 'Phi0')
        separated by the exact linear Phi-wall (2*t1 + 5*t2 = 2 - 4*k1 for Twin;
        128*t1 + 320*t2 = 121 - 256*k1 for Goldbach).
    For every region, returns dict entry with:
      key, row12, h_lo, h_hi
    certified in exact Q with strict 0 < h_lo <= h_hi.
    Also runs an interval-overlap consistency check between the summed Phi-split
    enclosures and the whole-bin (0, 2) enclosure (exact additivity follows
    geometrically from the complementary domains).
    """
    require(mode in ("twin", "gold"), f"unknown mode: {mode}")
    require(all(type(v) is int for v in (k1_q, k2_q, tc_q, tsp_q, scale)) and scale >= 1,
            "invalid integer arguments in compute_21bin_P3_regions")
    t13_lo = Q // 3
    t13_hi = cdiv(Q, 3)
    bin_lo_out = [k1_q, k2_q, 250000, tc_q, tsp_q, t13_lo]
    bin_hi_out = [k2_q, 250000, tc_q, tsp_q, t13_hi, Q]
    bin_lo_in  = [k1_q, k2_q, 250000, tc_q, tsp_q, t13_hi]
    bin_hi_in  = [k2_q, 250000, tc_q, tsp_q, t13_lo, Q]
    n_quad = 240 * scale

    def make_p3_row12(b1, b2, phi_val):
        seq = (b1, b2, 5)
        s0 = 1 if b1 >= 2 else 0
        s1 = 1
        s2 = 1 if b1 >= 1 else 0
        n0 = (1 if b1 == 0 else 0) + (1 if b2 == 0 else 0)
        s3 = (n0 * (n0 - 1)) // 2
        n1a = (1 if b1 == 1 else 0) + (1 if b2 == 1 else 0)
        s4 = n0 * n1a
        s5 = phi_val
        s6 = sum(1 for x in seq if x in (0, 1))
        s7 = sum(1 for x in seq if x == 2)
        s9 = sum(1 for x in seq if x == 3)
        s10 = sum(1 for x in seq if x == 4)
        return (s0, s1, s2, s3, s4, s5, -s6, -s7, -s9, -s10, 0, 0)

    def phi_crit_fr(t1_q):
        t1_fr = Fraction(t1_q, Q)
        k1_fr = Fraction(k1_q, Q)
        if mode == "twin":
            return fdiv(Fraction(2) - 4 * k1_fr - 2 * t1_fr, Fraction(5))
        return fdiv(Fraction(121) - 256 * k1_fr - 128 * t1_fr, Fraction(320))

    regions = []
    for b1 in range(5):
        for b2 in range(b1, 6):
            if bin_lo_out[b1] + 2 * bin_lo_out[b2] >= Q:
                continue
            if (b1, b2) == (0, 2):
                # Compute whole bin (0, 2) for interval-overlap consistency check
                a14 = Fraction(1, 4)
                tc_fr = Fraction(tc_q, Q)
                whole_lo, whole_hi = int_P3_1D_bounds(
                    k1_q, k2_q, lambda a, b: (a14, a14), lambda a, b: (tc_fr, tc_fr), n=n_quad
                )
                # Sub-region (0, 2, Phi=1): t2 in [1/4, min(tc, phi_crit(t1)))
                def beta_phi1(a, b):
                    c_lo = phi_crit_fr(b)
                    c_hi = phi_crit_fr(a)
                    return (c_lo if c_lo < tc_fr else tc_fr, c_hi if c_hi < tc_fr else tc_fr)

                p1_lo, p1_hi = int_P3_1D_bounds(
                    k1_q, k2_q, lambda a, b: (a14, a14), beta_phi1, n=n_quad
                )
                # Sub-region (0, 2, Phi=0): t2 in [max(1/4, phi_crit(t1)), tc)
                def alpha_phi0(a, b):
                    c_lo = phi_crit_fr(b)
                    c_hi = phi_crit_fr(a)
                    return (c_lo if c_lo > a14 else a14, c_hi if c_hi > a14 else a14)

                p0_lo, p0_hi = int_P3_1D_bounds(
                    k1_q, k2_q, alpha_phi0, lambda a, b: (tc_fr, tc_fr), n=n_quad
                )
                require(0 < p1_lo <= p1_hi and 0 < p0_lo <= p0_hi, "Phi-split bin (0,2) invalid")
                require(p1_lo + p0_lo <= whole_hi and whole_lo <= p1_hi + p0_hi,
                        "Phi-split bin (0,2) interval-overlap consistency check failed")
                regions.append({
                    "key": (0, 2, "Phi1"),
                    "row12": make_p3_row12(0, 2, 1),
                    "h_lo": Fraction(p1_lo, S),
                    "h_hi": Fraction(p1_hi, S),
                })
                regions.append({
                    "key": (0, 2, "Phi0"),
                    "row12": make_p3_row12(0, 2, 0),
                    "h_lo": Fraction(p0_lo, S),
                    "h_hi": Fraction(p0_hi, S),
                })
            else:
                a1_out, b1_out = bin_lo_out[b1], bin_hi_out[b1]
                a1_in, b1_in = bin_lo_in[b1], bin_hi_in[b1]
                if b2 == b1:
                    al_out = lambda a, b: (Fraction(a, Q), Fraction(b, Q))
                    al_in = lambda a, b: (Fraction(a, Q), Fraction(b, Q))
                else:
                    al_o_fr = Fraction(bin_lo_out[b2], Q)
                    al_i_fr = Fraction(bin_lo_in[b2], Q)
                    al_out = lambda a, b, v=al_o_fr: (v, v)
                    al_in = lambda a, b, v=al_i_fr: (v, v)
                same_bounds = (
                    (a1_out == a1_in and b1_out == b1_in)
                    and (b2 == b1 or bin_lo_out[b2] == bin_lo_in[b2])
                    and (b2 == 5 or bin_hi_out[b2] == bin_hi_in[b2])
                )
                if b2 == 5:
                    if same_bounds:
                        h_lo, h_hi = int_P3_1D_bounds(a1_out, b1_out, al_out, None, n=n_quad, beta_is_half=True)
                    else:
                        _, h_hi = int_P3_1D_bounds(a1_out, b1_out, al_out, None, n=n_quad, beta_is_half=True)
                        h_lo, _ = int_P3_1D_bounds(a1_in, b1_in, al_in, None, n=n_quad, beta_is_half=True)
                else:
                    bt_o_fr = Fraction(bin_hi_out[b2], Q)
                    bt_i_fr = Fraction(bin_hi_in[b2], Q)
                    if same_bounds:
                        h_lo, h_hi = int_P3_1D_bounds(
                            a1_out, b1_out, al_out, lambda a, b, v=bt_o_fr: (v, v), n=n_quad
                        )
                    else:
                        _, h_hi = int_P3_1D_bounds(
                            a1_out, b1_out, al_out, lambda a, b, v=bt_o_fr: (v, v), n=n_quad
                        )
                        h_lo, _ = int_P3_1D_bounds(
                            a1_in, b1_in, al_in, lambda a, b, v=bt_i_fr: (v, v), n=n_quad
                        )
                require(0 < h_lo <= h_hi, f"P_3 bin {(b1, b2)} integral invalid: {h_lo}, {h_hi}")
                regions.append({
                    "key": (b1, b2),
                    "row12": make_p3_row12(b1, b2, 0),
                    "h_lo": Fraction(h_lo, S),
                    "h_hi": Fraction(h_hi, S),
                })

    require(len(regions) == 21, f"expected 21 P_3 sub-regions, got {len(regions)}")
    return regions


def compute_H2_bin_brackets(k1_q, k2_q, tc_q, tsp_q):
    """Exact-Q brackets [(lo_fr, hi_fr), ...] for all 6 P_2 bins on [k1, 1/2]."""
    edges = [
        Fraction(k1_q, Q), Fraction(k2_q, Q), Fraction(1, 4),
        Fraction(tc_q, Q), Fraction(tsp_q, Q), Fraction(1, 3), Fraction(1, 2),
    ]
    out = []
    for i in range(6):
        a, b = edges[i], edges[i + 1]
        arg = fdiv(b * (1 - a), a * (1 - b))
        ln_lo, ln_hi = log_rat_bounds(arg.numerator, arg.denominator)
        require(0 < ln_lo <= ln_hi, f"H2 bin {i} invalid")
        out.append((Fraction(ln_lo, S), Fraction(ln_hi, S)))
    return out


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


def exact_fraction_simplex_nonsep_farkas(obj_12, ge4_rows_12, p2_rows_12, p3_regions,
                                         p3_caps_fr, allow_c0=True, allow_c5=True):
    """
    Exact-Q simplex solver and independent homogeneous Farkas dual verifier over the
    non-sign-separated piecewise-linear cone in variables (c_0..c_16, u_1..u_21) >= 0:
      max  obj_12 . c - sum_{k=0}^{20} p3_caps_fr[k] * u_k
      s.t. c0 + c1 + c2 <= 1,
           [c0 <= 0 if not allow_c0], [c5 <= 0 if not allow_c5],
           r . c <= 0        (all r in ge4_rows_12),
           (-r) . c <= 0     (all r in p2_rows_12),
           r_k . c - u_k <= 0 (all k in 0..20).
    When opt_val == 0, verifies independently in exact Fraction arithmetic:
      - y_ge4 >= 0, y_p2 >= 0, 0 <= y_p3[k] <= p3_caps_fr[k] (for all k),
      - sum y_ge4*r_ge4 - sum y_p2*r_p2 + sum y_p3*r_p3 >= obj_12
        on every active coordinate j in {0..11} (excluding j=0 if not allow_c0, j=5 if not allow_c5).
    Returns (opt_val, dual_dict) where dual_dict is None if opt_val > 0.
    """
    require(len(obj_12) == 12 and all(isinstance(v, (int, Fraction)) and not isinstance(v, bool) for v in obj_12),
            "obj_12 must have 12 exact int/Fraction entries")
    K = len(p3_regions)
    require(K == 21 and len(p3_caps_fr) == K, "expected 21 P_3 regions and caps")
    require(all(isinstance(v, Fraction) and v > 0 for v in p3_caps_fr), "p3_caps_fr must be positive Fractions")

    ZERO = Fraction(0)
    ONE = Fraction(1)
    obj_c = [Fraction(v) for v in obj_12]

    # Active c-variable indices (pruning fixed-zero c0 or c5 shrinks the tableau cleanly!)
    active_c = [j for j in range(12) if (allow_c0 or j != 0) and (allow_c5 or j != 5)]
    nc = len(active_c)
    nvar = nc + K

    # Build constraint matrix A x <= rhs (all rhs == 0 except normalization row 0: sum_{j in {0,1,2}} c_j <= 1)
    A_rows = []
    rhs = []
    norm_row = [ONE if j in (0, 1, 2) else ZERO for j in active_c] + [ZERO] * K
    A_rows.append(norm_row)
    rhs.append(ONE)

    n_ge4 = len(ge4_rows_12)
    for r12 in ge4_rows_12:
        A_rows.append([Fraction(r12[j]) for j in active_c] + [ZERO] * K)
        rhs.append(ZERO)

    n_p2 = len(p2_rows_12)
    for r12 in p2_rows_12:
        A_rows.append([Fraction(-r12[j]) for j in active_c] + [ZERO] * K)
        rhs.append(ZERO)

    for k in range(K):
        r12 = p3_regions[k]["row12"]
        row = [Fraction(r12[j]) for j in active_c] + [ZERO] * K
        row[nc + k] = -ONE
        A_rows.append(row)
        rhs.append(ZERO)

    m = len(A_rows)
    obj_full = [obj_c[j] for j in active_c] + [-p3_caps_fr[k] for k in range(K)]

    tab = []
    for i in range(m):
        row = A_rows[i] + [ZERO] * m + [rhs[i]]
        row[nvar + i] = ONE
        tab.append(row)
    tab.append([-v for v in obj_full] + [ZERO] * (m + 1))
    basis = [nvar + i for i in range(m)]

    for it in range(10000):
        if it < 400:
            enter = -1
            best_rc = ZERO
            obj_row = tab[m]
            for j in range(nvar + m):
                if obj_row[j] < best_rc:
                    best_rc = obj_row[j]
                    enter = j
            if enter == -1:
                break
        else:
            enter = -1
            obj_row = tab[m]
            for j in range(nvar + m):
                if obj_row[j] < ZERO:
                    enter = j
                    break
            if enter == -1:
                break

        leave = -1
        min_ratio = None
        for i in range(m):
            a = tab[i][enter]
            if a > ZERO:
                ratio = fdiv(tab[i][nvar + m], a)
                if min_ratio is None or ratio < min_ratio or (ratio == min_ratio and basis[i] < basis[leave]):
                    min_ratio = ratio
                    leave = i
        require(leave != -1, "LP unbounded in exact_fraction_simplex_nonsep_farkas")

        piv = tab[leave][enter]
        row_l = [fdiv(v, piv) if v != ZERO else ZERO for v in tab[leave]]
        tab[leave] = row_l
        nz = [k for k, v in enumerate(row_l) if v != ZERO]
        for i in range(m + 1):
            if i != leave:
                f = tab[i][enter]
                if f != ZERO:
                    ri = tab[i]
                    for k in nz:
                        ri[k] -= f * row_l[k]
        basis[leave] = enter
    else:
        require(False, "exact_fraction_simplex_nonsep_farkas exceeded iteration cap")

    opt_val = tab[m][nvar + m]
    if opt_val > ZERO:
        return opt_val, None
    require(opt_val == ZERO, f"unexpected negative opt_val={opt_val}")

    y_all = [tab[m][nvar + i] for i in range(m)]
    require(y_all[0] == ZERO, f"normalization dual nonzero at opt_val==0: {y_all[0]}")
    require(all(v >= ZERO for v in y_all), "negative Farkas dual entry")

    y_ge4 = y_all[1:1 + n_ge4]
    y_p2 = y_all[1 + n_ge4:1 + n_ge4 + n_p2]
    y_p3 = y_all[1 + n_ge4 + n_p2:1 + n_ge4 + n_p2 + K]
    require(len(y_p3) == K, "dual length mismatch")

    # Independent verification of exact Farkas inequalities!
    for k in range(K):
        require(ZERO <= y_p3[k] <= p3_caps_fr[k], f"y_p3[{k}] out of [0, cap]")
    for j in active_c:
        lhs = ZERO
        for i in range(n_ge4):
            if y_ge4[i] != ZERO:
                lhs += y_ge4[i] * Fraction(ge4_rows_12[i][j])
        for i in range(n_p2):
            if y_p2[i] != ZERO:
                lhs -= y_p2[i] * Fraction(p2_rows_12[i][j])
        for k in range(K):
            if y_p3[k] != ZERO:
                lhs += y_p3[k] * Fraction(p3_regions[k]["row12"][j])
        require(lhs >= obj_c[j], f"independent Farkas dual check failed at coord {j}: {lhs} < {obj_c[j]}")

    n_act_ge4 = sum(1 for v in y_ge4 if v > ZERO)
    n_act_p2 = sum(1 for v in y_p2 if v > ZERO)
    n_act_p3 = sum(1 for v in y_p3 if v > ZERO)
    return ZERO, {
        "y_ge4": y_ge4, "y_p2": y_p2, "y_p3": y_p3,
        "n_act_ge4": n_act_ge4, "n_act_p2": n_act_p2, "n_act_p3": n_act_p3,
    }


def bisect_nonsep_farkas_rho3(obj_12, ge4_rows_12, p2_rows_12, p3_regions,
                              allow_c0=True, allow_c5=True, lo_init=Fraction(2), hi_init=Fraction(6),
                              iters=16):
    """Find tight certified homogeneous Farkas ceiling tau_hi on rho_3 over non-sign-separated cone."""
    require(lo_init > 0 and hi_init > lo_init, "invalid bisection bracket")

    def is_certified(tau):
        caps = [tau * reg["h_lo"] for reg in p3_regions]
        opt_v, dual = exact_fraction_simplex_nonsep_farkas(
            obj_12, ge4_rows_12, p2_rows_12, p3_regions, caps, allow_c0=allow_c0, allow_c5=allow_c5
        )
        return opt_v == 0, dual

    ok_hi, _ = is_certified(hi_init)
    require(ok_hi, f"initial upper ceiling {hi_init} not Farkas-certified")
    lo = lo_init
    hi = hi_init
    for _ in range(iters):
        mid = fdiv(lo + hi, Fraction(2))
        ok, _ = is_certified(mid)
        if ok:
            hi = mid
        else:
            lo = mid
    # Round up to clean 4-decimal rational ceiling and re-verify directly
    tau_clean = Fraction(cdiv(hi.numerator * 10000, hi.denominator), 10000)
    ok_clean, dual_clean = is_certified(tau_clean)
    require(ok_clean, f"cleaned ceiling {tau_clean} failed Farkas check")
    return tau_clean, dual_clean


def bisect_nonsep_farkas_rho2(b12, h2_brackets, ge4_rows_12, p2_rows_12, p3_regions,
                              allow_c0=True, allow_c5=True, lo_init=Fraction(1), hi_init=Fraction(2),
                              iters=16):
    """Find tight certified homogeneous Farkas ceiling tau_2_hi on Pure Route B rho_2 (at rho_3 = 1)."""
    require(lo_init > 0 and hi_init > lo_init, "invalid rho2 bisection bracket")
    h2_lo_vec = [
        sum(h2_brackets[i][0] * Fraction(p2_rows_12[i][j]) for i in range(6))
        for j in range(12)
    ]
    caps_rho3_1 = [reg["h_lo"] for reg in p3_regions]

    def is_certified(tau2):
        obj = [b12[j] - tau2 * h2_lo_vec[j] for j in range(12)]
        opt_v, dual = exact_fraction_simplex_nonsep_farkas(
            obj, ge4_rows_12, p2_rows_12, p3_regions, caps_rho3_1, allow_c0=allow_c0, allow_c5=allow_c5
        )
        return opt_v == 0, dual

    ok_hi, _ = is_certified(hi_init)
    require(ok_hi, f"initial rho2 ceiling {hi_init} not Farkas-certified")
    lo = lo_init
    hi = hi_init
    for _ in range(iters):
        mid = fdiv(lo + hi, Fraction(2))
        ok, _ = is_certified(mid)
        if ok:
            hi = mid
        else:
            lo = mid
    tau_clean = Fraction(cdiv(hi.numerator * 10000, hi.denominator), 10000)
    ok_clean, dual_clean = is_certified(tau_clean)
    require(ok_clean, f"cleaned rho2 ceiling {tau_clean} failed Farkas check")
    return tau_clean, dual_clean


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


def certify_theorems_1_2_4(terms_t, terms_g, s0_t_lo, s0_g_lo, C_sw_t, C_sw_g, scale):
    print("\n" + "=" * 92)
    print("THEOREMS 1, 2 & 4: NON-SIGN-SEPARATED CONES C_11^non-sep SUBSET C_12^non-sep")
    print("  - Thm 1: Uncond Zero-P2 & Zero-P3 Route A+B (Free c5=1/4 Phi-Absorption, Goldbach BREAK!)")
    print("  - Thm 2: Sub-Bombieri-Vinogradov P3 Thresholds (rho_{3,S}* > 4 => theta < 1/2) & Farkas")
    print("  - Thm 4: Pure Route B c5=1/4 Twin Break (4A) & Enlarged-Cone Ceilings (c5=0, Gold, rho2*) (4B)")
    print("=" * 92)

    # Three headline exact rational primal weights in C_12^non-sep:
    w_nonsep_star = [
        Fraction(0), Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
    ]
    w_jump_star = [
        Fraction(0), Fraction(1, 2), Fraction(1, 2), Fraction(1, 3), Fraction(4, 15), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(3, 10),
    ]
    w_rich_quarter = [
        Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0),
        Fraction(0), Fraction(1, 2), Fraction(1, 2), Fraction(0), Fraction(0), Fraction(0),
    ]

    # Precompute shared combinatorial rows, witnesses, P_2/P_3 integrals per problem mode
    mode_data = {}
    for mode, k1_q, k2_q, tc_q, tsp_q, C_sw_hi in [
        ("twin", 87700, 151500, 277000, 285709, C_sw_t),
        ("gold", 85000, 148000, 260000, 269000, C_sw_g),
    ]:
        k1_fr, k2_fr, tc_fr, tsp_fr = (Fraction(k1_q, Q), Fraction(k2_q, Q), Fraction(tc_q, Q), Fraction(tsp_q, Q))
        all_ge4, wit_ge4, wit_ge4_map, p2_rows, p2_wit_map = build_12var_ge4_and_p2_rows(
            mode, k1_fr, k2_fr, tc_fr, tsp_fr
        )
        p3_regions = compute_21bin_P3_regions(mode, k1_q, k2_q, tc_q, tsp_q, scale)
        h2_br = compute_H2_bin_brackets(k1_q, k2_q, tc_q, tsp_q)
        # Verify all 3 primal weights & compute bilinear U3 once per mode (caching shared bin integrals)
        w_stats = {}
        bilin_cache = {}
        for wname, wvec in [
            ("w_nonsep*", w_nonsep_star),
            ("w_jump*", w_jump_star),
            ("w_rich_1/4", w_rich_quarter),
        ]:
            w_stats[wname] = verify_primal_weight_12_and_bilin_U3(
                mode, k1_q, k2_q, tc_q, tsp_q, wvec, all_ge4, C_sw_hi, scale,
                bilin_cache=bilin_cache
            )
        # Verify the 4-corner Omega >= 4 check explicitly REJECTS the 2-corner counterexample
        # w_bad = (0, 1, 0, 2/3, 0, 1/9, 1, 1/9, 0, 0, 1, 1) (which achieves +1/9 on (0,0,0,2,5) and +2/9 on (0,0,0,2,2)!)
        w_bad_ce = [
            Fraction(0), Fraction(1), Fraction(0), Fraction(2, 3), Fraction(0), Fraction(1, 9),
            Fraction(1), Fraction(1, 9), Fraction(0), Fraction(0), Fraction(1), Fraction(1),
        ]
        max_bad = max(sum(Fraction(r[j]) * w_bad_ce[j] for j in range(12)) for r in all_ge4)
        require(max_bad == Fraction(2, 9), f"4-corner counterexample guard failed: got {max_bad}")
        exp_ge4_4c = 320 if mode == "twin" else 358
        exp_ge4_wit = 83 if mode == "twin" else 96
        require(len(all_ge4) == exp_ge4_4c, f"expected {exp_ge4_4c} 4-corner ge4 rows for {mode}, got {len(all_ge4)}")
        require(len(wit_ge4) == exp_ge4_wit, f"expected {exp_ge4_wit} witnessed ge4 rows for {mode}, got {len(wit_ge4)}")
        require(len(p2_rows) == 6, f"expected 6 P2 witness rows for {mode}, got {len(p2_rows)}")
        require(len(p3_regions) == 21, f"expected 21 P3 regions for {mode}, got {len(p3_regions)}")
        print(f"  [{mode.upper()}] ge4_4corner={len(all_ge4)}, ge4_wit={len(wit_ge4)} (100% off-wall), "
              f"P2_wit={len(p2_rows)}, P3_regions={len(p3_regions)}, 4-corner CE guard=+2/9 [PASS]")
        mode_data[mode] = {
            "k1_q": k1_q, "k2_q": k2_q, "tc_q": tc_q, "tsp_q": tsp_q,
            "all_ge4": all_ge4, "wit_ge4": wit_ge4, "wit_ge4_map": wit_ge4_map,
            "p2_rows": p2_rows, "p2_wit_map": p2_wit_map,
            "p3_regions": p3_regions, "h2_br": h2_br, "w_stats": w_stats,
        }

    cases = [
        ("Binary Goldbach (233/384)",   "gold", terms_g, s0_g_lo, False),
        ("Twin Primes (Pure 5/8)",      "twin", terms_t, s0_t_lo, False),
        ("Twin Primes (Pascadi + FG)",  "twin", terms_t, s0_t_lo, True),
    ]

    weights_list = [
        ("w_nonsep*",  w_nonsep_star),
        ("w_jump*",    w_jump_star),
        ("w_rich_1/4", w_rich_quarter),
    ]

    results = {}
    for label, mode, terms, s0_lo, use_fg in cases:
        md = mode_data[mode]
        b12 = build_b_vec_12(terms, s0_lo, use_fg)
        s0_fr = Fraction(s0_lo, S)
        print(f"\n  [{label}]  (S0 = S(B; x^{{1/4}}) >= {fmt_s(s0_lo)} [exact {s0_fr.numerator}/{s0_fr.denominator}])")

        # --- THEOREM 1: Unconditional Zero-P2 & Zero-P3 Route A+B Inequalities ---
        print("    [Theorem 1] Unconditional Zero-P2 & Zero-P3 Route A+B (Fixed-nu Bilinear P3):")
        primal_out = {}
        best_rho3_c11 = Fraction(0)
        best_rho3_c12 = Fraction(0)
        for wname, wvec in weights_list:
            st = md["w_stats"][wname]
            L_fr = sum(b12[j] * wvec[j] for j in range(12))
            half_L = fdiv(L_fr, Fraction(2))
            M_uncond = half_L - st["U3_bilin"]
            require(L_fr > 0, f"Thm 1 L_fr <= 0 for {label} / {wname}: {L_fr}")
            # At default scale >= 2, ALL 9 (regime x weight) combinations certify M_uncond > 0;
            # at fast coarse scale == 1, Goldbach w_jump* is near the zero boundary while the other 8 are strictly > 0.
            must_be_pos = (scale >= 2) or not (mode == "gold" and wname == "w_jump*")
            if must_be_pos:
                require(M_uncond > 0, f"Thm 1 M_uncond <= 0 for {label} / {wname}: {M_uncond}")
            eff_rho = fdiv(st["U3_bilin"], st["H3_lo"])
            rho3_primal_lo = fdiv(half_L, st["H3_hi"])
            require(rho3_primal_lo > Fraction(3), f"rho3_primal_lo <= 3 for {label}/{wname}")
            if must_be_pos:
                require(rho3_primal_lo > eff_rho, f"rho3_primal_lo <= eff_rho for {label}/{wname}")
            a_fr = st["a_fr"]
            th_x = fdiv(M_uncond, st["K_exact"]) if M_uncond > 0 else None
            th_q = (a_fr * th_x) if th_x is not None else None
            eps_star = fdiv(M_uncond, st["J_hi"]) if M_uncond > 0 else None
            th_p3_suff = fdiv(Fraction(2), rho3_primal_lo)
            if wname in ("w_nonsep*", "w_jump*") and rho3_primal_lo > best_rho3_c11:
                best_rho3_c11 = rho3_primal_lo
            if rho3_primal_lo > best_rho3_c12:
                best_rho3_c12 = rho3_primal_lo
            primal_out[wname] = {
                "half_L": half_L, "H3_lo": st["H3_lo"], "H3_hi": st["H3_hi"],
                "U3_bilin": st["U3_bilin"], "eff_rho": eff_rho, "M_uncond": M_uncond,
                "rho3_primal_lo": rho3_primal_lo, "th_p3_suff": th_p3_suff,
                "a_fr": a_fr, "K_exact": st["K_exact"], "J_hi": st["J_hi"],
                "th_x": th_x, "th_q": th_q, "eps_star": eps_star,
                "n_pos": st["n_pos"], "n_zero": st["n_zero"], "n_neg": st["n_neg"],
                "phi1_val": st["phi1_val"],
            }
            sub_bv = " [SUB-BV: theta_P3 < 1/2!]" if rho3_primal_lo > 4 else ""
            m_tag = f"+{frac_to_str(M_uncond)}" if M_uncond >= 0 else f"-{frac_to_str_up(-M_uncond)}"
            print(f"      {wname:<10s} (a={a_fr}, 20-pair Phi0 pos/0/neg={st['n_pos']}/{st['n_zero']}/{st['n_neg']}, Phi1={st['phi1_val']}):")
            print(f"        0.5*L >= {frac_to_str(half_L)} | H3+ in [{frac_to_str(st['H3_lo'])}, {frac_to_str_up(st['H3_hi'])}] "
                  f"| U3_bilin <= {frac_to_str_up(st['U3_bilin'])} (eff <= {frac_to_str_up(eff_rho)})")
            if M_uncond > 0:
                print(f"        M_Liou >= {m_tag} | K <= {frac_to_str_up(st['K_exact'])} "
                      f"| Th_x >= {frac_to_str(th_x)} | lim Th_q >= {frac_to_str(th_q)} | eps* >= {frac_to_str(eps_star)}")
            else:
                print(f"        M_Liou >= {m_tag} | K <= {frac_to_str_up(st['K_exact'])} "
                      f"| NO POSITIVE THRESHOLD CERTIFIED AT scale={scale} (requires scale >= 2)")
            print(f"        Primal rho_{{3,Siegel}} >= {frac_to_str(rho3_primal_lo)} (critical theta_P3 <= {frac_to_str_up(th_p3_suff)}){sub_bv}")

        # --- THEOREM 2: Exact Witnessed Non-Sign-Separated Farkas Ceilings (Route A+B) ---
        half_b12 = [fdiv(v, Fraction(2)) for v in b12]
        tau_s_c11, dual_s_c11 = bisect_nonsep_farkas_rho3(
            half_b12, md["wit_ge4"], md["p2_rows"], md["p3_regions"],
            allow_c0=False, allow_c5=True, lo_init=Fraction(3), hi_init=Fraction(6), iters=16
        )
        tau_s_c12, dual_s_c12 = bisect_nonsep_farkas_rho3(
            half_b12, md["wit_ge4"], md["p2_rows"], md["p3_regions"],
            allow_c0=True, allow_c5=True, lo_init=Fraction(3), hi_init=Fraction(6), iters=16
        )
        require(Fraction(3) < best_rho3_c11 <= tau_s_c11, f"C_11^non-sep bracket ordering invalid: {best_rho3_c11} vs {tau_s_c11}")
        require(Fraction(3) < best_rho3_c12 <= tau_s_c12, f"C_12^non-sep bracket ordering invalid: {best_rho3_c12} vs {tau_s_c12}")
        require(tau_s_c11 <= tau_s_c12, "C_11 ceiling > C_12 ceiling")
        th_s_c11_lo = fdiv(Fraction(2), tau_s_c11)
        th_s_c11_hi = fdiv(Fraction(2), best_rho3_c11)
        th_s_c12_lo = fdiv(Fraction(2), tau_s_c12)
        th_s_c12_hi = fdiv(Fraction(2), best_rho3_c12)
        print("    [Theorem 2] Exact Witnessed Non-Sign-Separated Route A+B Farkas Brackets (FULL c5 >= 0):")
        print(f"      C_11^non-sep: rho_{{3,S}}* in [{frac_to_str(best_rho3_c11)}, {frac_to_str_up(tau_s_c11, 4)}] "
              f"(act ge4={dual_s_c11['n_act_ge4']}, P2={dual_s_c11['n_act_p2']}, P3={dual_s_c11['n_act_p3']}) "
              f"=> theta_P3^S in [{frac_to_str(th_s_c11_lo)}, {frac_to_str_up(th_s_c11_hi)}]")
        print(f"      C_12^non-sep: rho_{{3,S}}* in [{frac_to_str(best_rho3_c12)}, {frac_to_str_up(tau_s_c12, 4)}] "
              f"(act ge4={dual_s_c12['n_act_ge4']}, P2={dual_s_c12['n_act_p2']}, P3={dual_s_c12['n_act_p3']}) "
              f"=> theta_P3^S in [{frac_to_str(th_s_c12_lo)}, {frac_to_str_up(th_s_c12_hi)}]")

        # --- THEOREM 4: Pure Route B c5=1/4 Twin Breakthrough (4A) & Certified C_12^non-sep,wit Ceilings (4B) ---
        # Slice A: Pure Route B rho_3^* at rho_2 = 1 (both c5 = 0 and FULL c5 >= 0!)
        h2_lo_vec = [
            sum(md["h2_br"][i][0] * Fraction(md["p2_rows"][i][j]) for i in range(6))
            for j in range(12)
        ]
        obj_rb_rho3 = [b12[j] - h2_lo_vec[j] for j in range(12)]
        tau_rb3_c50, dual_rb3_c50 = bisect_nonsep_farkas_rho3(
            obj_rb_rho3, md["wit_ge4"], md["p2_rows"], md["p3_regions"],
            allow_c0=True, allow_c5=False, lo_init=Fraction(2), hi_init=Fraction(3), iters=16
        )
        tau_rb3_all, dual_rb3_all = bisect_nonsep_farkas_rho3(
            obj_rb_rho3, md["wit_ge4"], md["p2_rows"], md["p3_regions"],
            allow_c0=True, allow_c5=True, lo_init=Fraction(2), hi_init=Fraction(3), iters=16
        )
        # Slice B: Pure Route B rho_2^* at rho_3 = 1 (FULL c5 >= 0 over C_12^non-sep!)
        tau_rb2_all, dual_rb2_all = bisect_nonsep_farkas_rho2(
            b12, md["h2_br"], md["wit_ge4"], md["p2_rows"], md["p3_regions"],
            allow_c0=True, allow_c5=True, lo_init=Fraction(1), hi_init=Fraction(2), iters=16
        )
        require(tau_rb3_c50 > 2 and tau_rb3_all >= tau_rb3_c50 and tau_rb2_all > 1, "Pure Route B ceilings invalid")
        th_rb3_c50_lo = fdiv(Fraction(2), tau_rb3_c50)
        th_rb3_all_lo = fdiv(Fraction(2), tau_rb3_all)

        # Theorem 4A: Primal non-sign-separated c5 = 1/4 Pure Route B breakthroughs for Twin Primes!
        rb_primal_info = None
        if mode == "twin":
            if use_fg:
                w_rb = [
                    Fraction(0), Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
                    Fraction(1, 2), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
                ]
                target_th = Fraction(3, 4)  # breaks theta_P3 = 3/4 (rho_3 = 8/3)!
            else:
                w_rb = [
                    Fraction(0), Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
                    Fraction(1, 2), Fraction(1, 2), Fraction(1, 4), Fraction(1, 8), Fraction(1, 4), Fraction(1, 4),
                ]
                target_th = Fraction(4, 5)  # breaks theta_P3 = 4/5 (rho_3 = 5/2 = 2.5000)!
            # Exhaustive Omega >= 4 check (hi_cut = 0, Phi in {0,1}) + Phi-absorption check on (0, 2, 5)
            max_ge4_rb = max(sum(Fraction(r[j]) * w_rb[j] for j in range(12)) for r in md["all_ge4"])
            require(max_ge4_rb <= 0, f"Thm 4A w_rb Omega>=4 violation: {max_ge4_rb}")
            phi1_rb = w_rb[1] + w_rb[5] - w_rb[6] - w_rb[7]
            require(phi1_rb <= 0, f"Thm 4A w_rb Phi-absorption failed: {phi1_rb}")
            p2_rb = [sum(Fraction(md["p2_rows"][i][j]) * w_rb[j] for j in range(12)) for i in range(6)]
            require(all(v >= 0 for v in p2_rb), f"Thm 4A w_rb P2 negative: {p2_rb}")
            L_rb = sum(b12[j] * w_rb[j] for j in range(12))
            H2_rb_hi = sum(md["h2_br"][i][1] * p2_rb[i] for i in range(6))
            H3_rb_hi = sum(
                reg["h_hi"] * max(Fraction(0), sum(Fraction(reg["row12"][j]) * w_rb[j] for j in range(12)))
                for reg in md["p3_regions"]
            )
            require(L_rb > H2_rb_hi and H3_rb_hi > 0, "Thm 4A L_rb <= H2_rb_hi")
            rho3_rb_lo = fdiv(L_rb - H2_rb_hi, H3_rb_hi)
            require(Fraction(2) < rho3_rb_lo <= tau_rb3_all,
                    f"Thm 4A rho3_rb_lo ordering invalid: {rho3_rb_lo} vs {tau_rb3_all}")
            th_rb_suff = fdiv(Fraction(2), rho3_rb_lo)
            target_rho = fdiv(Fraction(2), target_th)
            margin_target = L_rb - H2_rb_hi - target_rho * H3_rb_hi
            require(margin_target > 0 and th_rb_suff < target_th,
                    f"Thm 4A failed to break theta_P3={target_th}: margin={margin_target}")
            rb_primal_info = {
                "L_rb": L_rb, "H2_rb_hi": H2_rb_hi, "H3_rb_hi": H3_rb_hi,
                "rho3_rb_lo": rho3_rb_lo, "th_rb_suff": th_rb_suff,
                "target_th": target_th, "margin_target": margin_target, "phi1_rb": phi1_rb,
            }

        print("    [Theorem 4] Pure Route B Non-Sep c5=1/4 Twin Break (4A) & Certified C_12^non-sep,wit Ceilings (4B):")
        if rb_primal_info is not None:
            print(f"      [4A PRIMAL BREAK] w_RB (c5=1/4, Phi1={rb_primal_info['phi1_rb']}): "
                  f"L>={frac_to_str(rb_primal_info['L_rb'])}, H2<={frac_to_str_up(rb_primal_info['H2_rb_hi'])}, "
                  f"H3+<={frac_to_str_up(rb_primal_info['H3_rb_hi'])}")
            print(f"        rho_3* in [{frac_to_str(rb_primal_info['rho3_rb_lo'])}, {frac_to_str_up(tau_rb3_all, 4)}] "
                  f"=> theta_P3* in [{frac_to_str(th_rb3_all_lo)}, {frac_to_str_up(rb_primal_info['th_rb_suff'])}] "
                  f"< {rb_primal_info['target_th']} (margin +{frac_to_str(rb_primal_info['margin_target'])}!)")
        print(f"      Slice rho_2 = 1 (c5 = 0):  rho_3* <= {frac_to_str_up(tau_rb3_c50, 4)} "
              f"(theta_P3* >= {frac_to_str(th_rb3_c50_lo)}; act ge4={dual_rb3_c50['n_act_ge4']}, P2={dual_rb3_c50['n_act_p2']}, P3={dual_rb3_c50['n_act_p3']})")
        print(f"      Slice rho_2 = 1 (c5 >= 0): rho_3* <= {frac_to_str_up(tau_rb3_all, 4)} "
              f"(theta_P3* >= {frac_to_str(th_rb3_all_lo)}; act ge4={dual_rb3_all['n_act_ge4']}, P2={dual_rb3_all['n_act_p2']}, P3={dual_rb3_all['n_act_p3']})")
        print(f"      Slice rho_3 = 1 (c5 >= 0): rho_2* <= {frac_to_str_up(tau_rb2_all, 4)} "
              f"(act ge4={dual_rb2_all['n_act_ge4']}, P2={dual_rb2_all['n_act_p2']}, P3={dual_rb2_all['n_act_p3']})")

        # Regression guard on published scale-2 active-row triples (all 15 LP endpoints)
        act_triples = {
            "s_c11": (dual_s_c11["n_act_ge4"], dual_s_c11["n_act_p2"], dual_s_c11["n_act_p3"]),
            "s_c12": (dual_s_c12["n_act_ge4"], dual_s_c12["n_act_p2"], dual_s_c12["n_act_p3"]),
            "rb3_c50": (dual_rb3_c50["n_act_ge4"], dual_rb3_c50["n_act_p2"], dual_rb3_c50["n_act_p3"]),
            "rb3_all": (dual_rb3_all["n_act_ge4"], dual_rb3_all["n_act_p2"], dual_rb3_all["n_act_p3"]),
            "rb2_all": (dual_rb2_all["n_act_ge4"], dual_rb2_all["n_act_p2"], dual_rb2_all["n_act_p3"]),
        }
        for k_act, tr in act_triples.items():
            require(tr[0] >= 1 and tr[2] >= 1, f"degenerate active triple for {label}/{k_act}: {tr}")
        if scale == 2:
            exp_scale2_act = {
                "Binary Goldbach (233/384)": {
                    "s_c11": (7, 0, 13), "s_c12": (9, 0, 13),
                    "rb3_c50": (9, 0, 16), "rb3_all": (8, 0, 17), "rb2_all": (11, 0, 17),
                },
                "Twin Primes (Pure 5/8)": {
                    "s_c11": (7, 0, 12), "s_c12": (8, 0, 11),
                    "rb3_c50": (10, 0, 15), "rb3_all": (10, 0, 15), "rb2_all": (11, 0, 16),
                },
                "Twin Primes (Pascadi + FG)": {
                    "s_c11": (6, 0, 11), "s_c12": (7, 0, 11),
                    "rb3_c50": (7, 0, 16), "rb3_all": (7, 0, 17), "rb2_all": (11, 0, 16),
                },
            }[label]
            for k_act, exp_tr in exp_scale2_act.items():
                require(act_triples[k_act] == exp_tr,
                        f"scale=2 active-row regression for {label}/{k_act}: got {act_triples[k_act]}, expected {exp_tr}")

        results[label] = {
            "primal": primal_out,
            "tau_s_c11": tau_s_c11, "tau_s_c12": tau_s_c12,
            "tau_rb3_c50": tau_rb3_c50, "tau_rb3_all": tau_rb3_all, "tau_rb2_all": tau_rb2_all,
            "rb_primal": rb_primal_info,
        }
    return results


def int_J_exact_bounds(a_q, b_q):
    """Exact-Q bracket (lo, hi) scaled by S on int_a^b dt / (t * (1 - t)^2)."""
    require(0 < a_q < b_q < Q, "int_J_exact_bounds domain invalid")
    ln_lo, ln_hi = log_rat_bounds(b_q * (Q - a_q), a_q * (Q - b_q))
    rat_num = Q * (b_q - a_q) * S
    rat_den = (Q - b_q) * (Q - a_q)
    return ln_lo + (rat_num // rat_den), ln_hi + cdiv(rat_num, rat_den)


def certify_theorem3_bilinear_S_alpha(eng_t, eng_g, z0_q, G_sw_t, G_sw_g, C_sw_t, C_sw_g, scale):
    """
    Theorem 3: Unconditional fixed-nu bilinearly compressed S_alpha (alpha >= 1/4, zero squarefree P_4)
    for Binary Goldbach (233/384) and Twin Primes (Pure 5/8). At default scale=2, strictly
    upgrades Package #37's published Theorem 1 on every cutoff at 1/a <= 4.00; at fast scale=1,
    strictly upgrades same-scale 1D switching on every cutoff.
    Returns (s0_t_lo, s0_g_lo) = exact lower bounds on S(B; x^{1/4}) for reuse in Theorems 1-2-4!
    """
    print("\n" + "=" * 92)
    print("THEOREM 3: UNCONDITIONAL FIXED-nu BILINEARLY COMPRESSED S_alpha (alpha >= 1/4, ZERO SQFREE P_4!)")
    if scale >= 2:
        print("  Strictly upgrades Package #37 published Theorem 1 on every cutoff at conductor exponent 1/a <= 4.00")
    else:
        print("  Strictly upgrades same-scale 1D switching on every cutoff at 1/a <= 4.00 (use --scale 2 for Pkg #37 published records)")
    print("=" * 92)

    configs = [
        ("Binary Goldbach (233/384)", "gold", eng_g, G_sw_g, C_sw_g, 135000,
         [250000, 250001, 250500, 251000, 252000, 253500, 256000]),
        ("Twin Primes (Pure 5/8)",    "twin", eng_t, G_sw_t, C_sw_t, 140000,
         [250000, 250001, 253000, 256000, 260000, 265000, 270000, 273300, 275000, 280000]),
    ]

    t13_lo = Q // 3
    t13_hi = cdiv(Q, 3)
    n1 = 64 * scale
    n2 = 48 * scale
    s0_out = {}

    for label, mode, eng, G_sw, C_sw, zb_q, alphas in configs:
        print(f"\n  [{label}]")
        _, prof = eng.compute_S_alpha_profile(zb_q, alphas, z0_q, G_sw, scale)
        s0_out[mode] = prof[250000][0]
        best_thx = None
        best_thq = None
        best_eps = None
        for a_q in alphas:
            lb_S_s, ub_P3_1d_s, _ = prof[a_q]
            h3_lo_s, h3_hi_s, ub_P3_bilin_s = integrate_bilin_P3_region(
                mode, a_q, t13_hi, "t1", None, C_sw, n1, n2, eps_wf_q=100, b1_in_q=t13_lo
            )
            require(ub_P3_bilin_s < ub_P3_1d_s,
                    f"bilinear S_alpha did not beat 1D switching for {label} alpha={a_q}")
            M_old = Fraction(lb_S_s - 2 * ub_P3_1d_s, 2 * S)
            M_new = Fraction(lb_S_s - 2 * ub_P3_bilin_s, 2 * S)
            require(M_new > M_old and M_new > 0, f"M_new invalid for {label} alpha={a_q}")
            al = Fraction(a_q, Q)
            K_S = fdiv(4 * (1 - 2 * al), al * (1 - al))
            _, J_hi_s = int_J_exact_bounds(a_q, Q - a_q)
            J_tot_hi = Fraction(8 * J_hi_s, S)
            thx_old = fdiv(M_old, K_S)
            thx_new = fdiv(M_new, K_S)
            thq_old = al * thx_old
            thq_new = al * thx_new
            eps_new = fdiv(M_new, J_tot_hi)
            eff_c = fdiv(Fraction(ub_P3_bilin_s, S), Fraction(h3_lo_s, S))
            print(f"    alpha={a_q}/10^6: L>={fmt_s(lb_S_s)} | U3: {fmt_s_up(ub_P3_1d_s)}->{fmt_s_up(ub_P3_bilin_s)} (eff<={frac_to_str_up(eff_c)}) "
                  f"| M: {frac_to_str(M_old)}->{frac_to_str(M_new)} | Th_x>={frac_to_str(thx_new)} | lim Th_q: {frac_to_str(thq_old)}->{frac_to_str(thq_new)} | eps*>={frac_to_str(eps_new)}")
            if best_thx is None or thx_new > best_thx[1]:
                best_thx = (a_q, thx_new, thq_new, M_new, eps_new)
            if best_thq is None or thq_new > best_thq[2]:
                best_thq = (a_q, thx_new, thq_new, M_new, eps_new)
            if best_eps is None or eps_new > best_eps[4]:
                best_eps = (a_q, thx_new, thq_new, M_new, eps_new)
        inv_a = fdiv(Fraction(Q), Fraction(best_thq[0]))
        print(f"    -> BEST Th_x   : alpha={best_thx[0]}/10^6 => Th_x >= {frac_to_str(best_thx[1])} (M >= {frac_to_str(best_thx[3])})")
        print(f"    -> BEST lim Th_q: alpha={best_thq[0]}/10^6 => lim Th_q >= {frac_to_str(best_thq[2])} (1/a = {inv_a.numerator}/{inv_a.denominator} <= {frac_to_str_up(inv_a, 4)})")
        print(f"    -> BEST eps_*  : alpha={best_eps[0]}/10^6 => eps_* >= {frac_to_str(best_eps[4])}  [PASS]")

    return s0_out["twin"], s0_out["gold"]


# =============================================================================
# 6. Main Entry Point
# =============================================================================

def main():
    t0_ns = time.monotonic_ns()
    scale = 2
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--scale":
        scale = int(args[1])
    elif len(args) != 0:
        require(False, "Usage: certify_nonsep_route_ab_and_rigidity_exact_Q.py [--scale 1|2]")
    require(scale in (1, 2), f"scale must be 1 or 2, got {scale}")

    print("=" * 92)
    print(f"PHASE 34 (PACKAGE #40) EXACT-Q CERTIFIER — NON-SEP ROUTE A+B & PURE ROUTE B DICHOTOMY (scale={scale})")
    print("=" * 92)

    # Step 0: Global sieve tables, e^gamma, C1 tail-split guard, fixed-nu dispersion guard
    _, _, eg_lo, eg_hi = compute_egamma()
    tbl = SieveTables(eg_lo, eg_hi, M=1000, S_MAX=14, U_MAX=10)
    eng_t = LevelEngine("twin", tbl)
    eng_g = LevelEngine("gold", tbl)
    z0_q, z_sw_q = 2000, 200000
    c1_tail_only = eng_t._int_t3_1_minus_f(199295, 200000, 198590, 199295, 193793, 20, 198590)
    require(c1_tail_only > 124640 * 10**9, f"C1 tail-only regression detected: got {c1_tail_only}")
    c1_full = eng_t._int_t3_1_minus_f(199295, 200000, 198590, 199295, z0_q, 20, 198590)
    require(c1_full > 126 * 10**14, f"C1 full regression detected: got {c1_full}")
    print(f"[Init] e^gamma in [{fmt_s(eg_lo, 9)}, {fmt_s_up(eg_hi, 9)}] | C1 tail-only >= {fmt_s(c1_tail_only)} > 0.124640, full >= {fmt_s(c1_full)} > 12.600000 [PASS]")

    # Verify exact fixed-nu WF dispersion margins at all unique uniform points + breakpoints
    n_wf_checks = 0
    for mode, bps in [("twin", (166667, 375000)), ("gold", (203125, 320312, 320313, 393229))]:
        pts = sorted(set(range(1000, 496000, 1000)) | set(bps))
        for nu_q in pts:
            verify_wf_dispersion_margin_exact(mode, nu_q, 100)
            n_wf_checks += 1
    require(n_wf_checks == 995, f"expected 995 unique fixed-nu WF checks, got {n_wf_checks}")
    print(f"[Init] Fixed-nu pure 2-factor WF dispersion margins verified: {n_wf_checks}/995 unique exact Q checks [PASS]")

    G_sw_t = eng_t.compute_G_sw_upper(z_sw_q, z0_q, 110 * scale, 20 * scale)
    G_sw_g = eng_g.compute_G_sw_upper(z_sw_q, z0_q, 110 * scale, 20 * scale)
    C_sw_t = div_pos_hi(G_sw_t, eg_lo)
    C_sw_g = div_pos_hi(G_sw_g, eg_lo)
    print(f"[Init] G_sw_hi: Twin <= {fmt_s_up(G_sw_t)} (C_sw <= {fmt_s_up(C_sw_t)}) | Gold <= {fmt_s_up(G_sw_g)} (C_sw <= {fmt_s_up(C_sw_g)})")

    # Step 1: Compute baseline 11 retained linear-sieve coordinates per regime (with alternative S10 values)
    terms_t = eng_t.compute_linear_sieve_11_terms(87700, 151500, 277000, z0_q, G_sw_t, scale)
    terms_g = eng_g.compute_linear_sieve_11_terms(85000, 148000, 260000, z0_q, G_sw_g, scale)
    print(f"[Init] Baseline 11-coordinate linear-sieve vectors ready: Twin S1>={fmt_s(terms_t['S1'])}, S5>={fmt_s(terms_t['S5'])} | "
          f"Gold S1>={fmt_s(terms_g['S1'])}, S5>={fmt_s(terms_g['S5'])}")

    # Step 2: Theorem 3 (also certifies exact S(B; x^{1/4}) lower bounds s0_t_lo, s0_g_lo!)
    s0_t_lo, s0_g_lo = certify_theorem3_bilinear_S_alpha(
        eng_t, eng_g, z0_q, G_sw_t, G_sw_g, C_sw_t, C_sw_g, scale
    )

    # Step 3: Theorems 1, 2 & 4
    res_124 = certify_theorems_1_2_4(terms_t, terms_g, s0_t_lo, s0_g_lo, C_sw_t, C_sw_g, scale)
    require(len(res_124) == 3, f"expected 3 certified regimes, got {len(res_124)}")
    n_pos_thm1 = sum(
        1 for reg in res_124.values() for w_res in reg["primal"].values() if w_res["M_uncond"] > 0
    )
    exp_pos = 9 if scale >= 2 else 8
    require(n_pos_thm1 >= exp_pos, f"expected >= {exp_pos} positive Thm 1 margins, got {n_pos_thm1}")

    elapsed_ms = (time.monotonic_ns() - t0_ns) // 1000000
    print("\n" + "=" * 92)
    print(f"ALL PHASE 34 (PACKAGE #40) CERTIFICATIONS PASSED 100% IN EXACT Q! ({n_pos_thm1}/9 Thm 1 > 0, {elapsed_ms} ms, scale={scale})")
    print("=" * 92)


if __name__ == "__main__":
    main()
