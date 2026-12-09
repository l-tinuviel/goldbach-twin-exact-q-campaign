#!/usr/bin/env python3
"""
Pure Exact-Q Certifier for Unified Route A+B Parity-Breaking Fusion:
Conductor-Jump w0=0 & Untied Siegel-Improved Weights, Exact One-Sided (rho2, rho3)
Slice Brackets with Homogeneous Farkas Ceilings, and Hybrid Siegel-Zero + Coarse-P3
Parity-Breaking (Phase 32 — Package #38, Route A+B Fusion)
================================================================================

Zero floating-point literals, zero float() casts, zero assert statements,
zero ast.Div (`/`) operators, stdlib only (sys, time, fractions),
integer-only time.monotonic_ns() timing. Safe under `python -B -W error -O`.

Certifies three main theorem families for BOTH Twin Primes (Pascadi 5/8 for
triply well-factorable weights, plus optional Fouvry-Grupp) and Binary Goldbach
(233/384):

  Theorem 1 (Conductor-Jump w0=0 & Untied Siegel-Improved Parity-Breaking):
    - Part 1A (Conductor-Jump w0 = c1 - c6 = 0): Eliminates [x^{k1}, x^{k2})
      semiprimes identically from the chi-anomalous penalty, shrinking the
      annulus to [x^{k2}, x^{1-k2}] and nearly doubling the conductor exponent
      (k1 -> k2). Verified at hi_cut=0 with conservative_s13=True!
      For Twin Primes (100% Pure Pascadi 5/8, ZERO Fouvry-Grupp, c10=c12=0),
      certifies Theta_q >= 0.004532 at limiting exponent 1/k2 = 2000/303
      (beating Package #37's best sampled S_alpha threshold 0.003057 by >1.48x
      and Pure Chen 0.002675 by >1.69x!). For Goldbach, cuts the limiting
      exponent to 1/k2 = 250/37 with Theta_q >= 0.001993 (>2.69x Package #37's
      best sampled Goldbach S_alpha record 0.000739!).
    - Part 1B (Untied Siegel-Improved c_Siegel* on rough sqfree n > x^{99/100}):
      Lowers w0 from 1/4 to 1/6, strictly beating classical tied Chen (#37 Thm 2)
      across ALL THREE cases (Twin FG, Twin Pure, Binary Goldbach) in BOTH
      Theta_x and Theta_q — contrasting sharply with Package #36 Thm 3's exact
      zero gain for Semiprime-ONLY Type II!

  Theorem 2 (Exact One-Sided (rho2, rho3) Slice Brackets & Farkas Ceilings):
    Inside the 11-variable pure-sign-separated Zero-Omega>=4 cone (c12=c13=c14=0;
    primal weights verified on W<=0 for rough sqfree Omega>=4 in [1,x] and W>=0
    for rough sqfree P_2 u P_3 in (x^{99/100}, x]; Farkas ceilings over the full
    geometric unit-simplex cone C_11^{sep,geom} with 100% off-wall realizable
    active rows), certifies tight primal-vs-Farkas brackets on two slices:
      - MAX coarse one-sided P_3 constant rho_3* (at rho_2 = 1):
        Twin FG >= 2.59x HL, Twin Pure >= 2.46x HL, Goldbach >= 2.22x HL;
      - MAX coarse one-sided P_2 constant rho_2* (at rho_3 = 1):
        Twin FG >= 1.41x HL, Twin Pure >= 1.37x HL, Goldbach >= 1.33x HL.

  Theorem 3 (True Route A+B Fusion: Siegel-Zero on P_2 + Coarse P_3 UB rho_3):
    Eliminates ANY Hardy-Littlewood conjecture on P_2 (killed by chi) while
    using pure-sign-separated Zero-Omega>=4 weights (c12=c13=c14=0) with a
    one-sided P_3 upper bound rho_3 in {1, 3/2, 2, 5/2}. At rho_3 = 1, lifts
    Theta_x to >= 0.0424 (Twin FG), >= 0.0415 (Twin Pure), and >= 0.0385
    (Goldbach, +48.8% above unconditional Chen!), certifying a large one-sided
    Liouville cushion M_Liou = (1/2)*L(W) - rho_3*H_3^hi(W).

Usage:
  python -B -W error -O certify_route_ab_fusion_exact_Q.py [--scale 2]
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
    """Exact ceiling division ceil(a / b) for integer b > 0."""
    require(b > 0, "cdiv denominator must be positive")
    return -((-a) // b)


def fdiv(f_num, f_den):
    """Exact rational division f_num / f_den for Fractions without using ast.Div ('/')."""
    require(f_den != 0, "fdiv division by zero")
    return f_num * Fraction(f_den.denominator, f_den.numerator)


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


def fmt_dec_down(val, digits=6):
    """Exact decimal string truncated strictly downward (for lower bounds)."""
    scale_out = 10**digits
    if val >= 0:
        q = (val * scale_out) // S
        return f"{q // scale_out}.{q % scale_out:0{digits}d}"
    q = cdiv((-val) * scale_out, S)
    return f"-{q // scale_out}.{q % scale_out:0{digits}d}"


def fmt_dec_up(val, digits=6):
    """Exact decimal string rounded strictly upward (for upper bounds)."""
    scale_out = 10**digits
    if val >= 0:
        q = cdiv(val * scale_out, S)
        return f"{q // scale_out}.{q % scale_out:0{digits}d}"
    q = ((-val) * scale_out) // S
    return f"-{q // scale_out}.{q % scale_out:0{digits}d}"


def fmt_frac_down(fr, digits=6):
    """Exact decimal display of Fraction truncated strictly downward."""
    scale_out = 10**digits
    num = fr.numerator * scale_out
    den = fr.denominator
    if num >= 0:
        q = num // den
        return f"{q // scale_out}.{q % scale_out:0{digits}d}"
    q = cdiv(-num, den)
    return f"-{q // scale_out}.{q % scale_out:0{digits}d}"


def fmt_frac_up(fr, digits=6):
    """Exact decimal display of Fraction rounded strictly upward."""
    scale_out = 10**digits
    num = fr.numerator * scale_out
    den = fr.denominator
    if num >= 0:
        q = cdiv(num, den)
        return f"{q // scale_out}.{q % scale_out:0{digits}d}"
    q = (-num) // den
    return f"-{q // scale_out}.{q % scale_out:0{digits}d}"


def fmt_ns_sec(dt_ns):
    cs = dt_ns // 10_000_000
    return f"{cs // 100}.{cs % 100:02d}s"


# =============================================================================
# 1. Exact-Q Elementary & Linear-Sieve / Buchstab Special Functions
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
    """Exact [lo, hi] (scaled by S) for exp(x) with 0 <= x_lo <= x_hi <= 2*S."""
    require(0 <= x_lo <= x_hi <= 2 * S, "exp_bounds_pos out of range")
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
    J(s) = int_0^s (1 - f(r)) dr and K1(s) = int_1^s (F(r) - 1) dr on [0, S_MAX],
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

    def f_upper(self, num, den):
        require(den > 0, "f_upper den <= 0")
        if num <= 2 * den:
            return 0
        idx = cdiv(num * self.M, den)
        if idx >= self.N_GRID:
            return S
        return self.f_hi[idx]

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
    """Unified exact-Q 3-step Buchstab + 13-term Chen + Rough-Semiprime engine."""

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

    def compute_chen_13_terms(self, k1_q, k2_q, tc_q, z0_q, G_sw_hi, scale):
        """Fresh exact-Q certification of the 14 split Wu/Chen linear-sieve terms used in Theorems 1-3."""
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

        # S12', S13', S14'
        S12_hi = self.compute_switched_1D_upper(G_sw_hi, k1_q, t13_q, "1/3", 240 * scale)
        S13_hi = self.compute_switched_1D_upper(G_sw_hi, k2_q, tc_q, tc_q, 240 * scale)
        S14_hi = self.compute_switched_1D_upper(G_sw_hi, tc_q, t13_q, "t", 240 * scale)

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
            "S910_pure": S910_pure_hi, "S910_fg": S910_fg_hi,
            "S12": S12_hi, "S13": S13_hi, "S14": S14_hi, "S15": S15_hi, "S16": S16_hi,
        }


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
    Rigorous exact-Q [lo, hi] (scaled by S) on the 2D simplex integral
      I = int_{lo}^{hi} dt1 / t1 * int_{alpha(t1)}^{beta(t1)} dt2 / (t2 * (1 - t1 - t2))
        = int_{lo}^{hi} (1 / (t1 * (1 - t1))) * log(R(t1, alpha(t1), beta(t1))) dt1,
    where R(t1, a, b) = (b * (1 - t1 - a)) / (a * (1 - t1 - b)).

    Exact partial derivatives on 0 < a <= b < 1 - t1:
      dR/da < 0  (strictly decreasing in alpha),
      dR/db > 0  (strictly increasing in beta),
      dR/dt1 >= 0 (increasing in t1 since (1 - t1 - a)/(1 - t1 - b) = 1 + (b - a)/(1 - t1 - b)).
    When beta_is_half=True (beta(t1) = (1 - t1)/2), b/(1 - t1 - b) = 1 identically,
    leaving R = (1 - t1 - a) / a, which is strictly decreasing in both t1 and a!

    Pre-factor antiderivative on [a1, b1]:
      int_{a1}^{b1} dt1 / (t1 * (1 - t1)) = log(b1 * (1 - a1) / (a1 * (1 - b1))).
    """
    if hi_q <= lo_q:
        return 0, 0
    pts = make_grid(lo_q, hi_q, n)
    tot_lo = 0
    tot_hi = 0
    for i in range(len(pts) - 1):
        a1, b1 = pts[i], pts[i + 1]
        # Exact pre-factor integral bracket on [a1, b1]
        w_lo, w_hi = log_rat_bounds(b1 * (Q - a1), a1 * (Q - b1))
        al_lo, al_hi = alpha_box_fn(a1, b1)  # exact Fraction bracket [al_lo, al_hi] of alpha(t1) on [a1, b1]
        if beta_is_half:
            # R(t1, alpha) = (1 - t1 - alpha) / alpha, strictly decreasing in t1 and in alpha.
            # Upper bound at t1 = a1/Q, alpha = al_lo; lower bound at t1 = b1/Q, alpha = al_hi.
            t1_a = Fraction(a1, Q)
            t1_b = Fraction(b1, Q)
            r_hi = fdiv(Fraction(1) - t1_a - al_lo, al_lo)
            r_lo = fdiv(Fraction(1) - t1_b - al_hi, al_hi)
            if r_hi > 1:
                _, ln_hi = log_rat_bounds(r_hi.numerator, r_hi.denominator)
                tot_hi += mul_pos_hi(w_hi, ln_hi)
            if r_lo > 1:
                ln_lo, _ = log_rat_bounds(r_lo.numerator, r_lo.denominator)
                tot_lo += mul_pos_lo(w_lo, ln_lo)
        else:
            bt_lo, bt_hi = beta_box_fn(a1, b1)  # exact Fraction bracket [bt_lo, bt_hi] of beta(t1) on [a1, b1]
            t1_a = Fraction(a1, Q)
            t1_b = Fraction(b1, Q)
            if bt_hi > al_lo:
                num_hi = bt_hi * (Fraction(1) - t1_b - al_lo)
                den_hi = al_lo * (Fraction(1) - t1_b - bt_hi)
                require(den_hi > 0, "int_P3_1D_bounds den_hi <= 0")
                r_hi = fdiv(num_hi, den_hi)
                if r_hi > 1:
                    _, ln_hi = log_rat_bounds(r_hi.numerator, r_hi.denominator)
                    tot_hi += mul_pos_hi(w_hi, ln_hi)
            if bt_lo > al_hi:
                num_lo = bt_lo * (Fraction(1) - t1_a - al_hi)
                den_lo = al_hi * (Fraction(1) - t1_a - bt_lo)
                require(den_lo > 0, "int_P3_1D_bounds den_lo <= 0")
                r_lo = fdiv(num_lo, den_lo)
                if r_lo > 1:
                    ln_lo, _ = log_rat_bounds(r_lo.numerator, r_lo.denominator)
                    tot_lo += mul_pos_lo(w_lo, ln_lo)
    require(tot_lo <= tot_hi, "int_P3_1D_bounds lo > hi")
    return tot_lo, tot_hi


def hl_10term_P2_P3_bounds(mode, k1_q, k2_q, tc_q, tsp_q, n=200):
    """
    Exact-Q brackets (lo, hi) scaled by S on H_2(S_j) + H_3(S_j) for all 9 active
    terms (S1, S2, S3, S4, S5, S6, S7, S9, S10) of the 6-interval Wu/Chen basis.
    Note: S15 and S16 vanish identically on P_2 u P_3.
    """
    tmid_q = 250000
    t13_lo = Q // 3
    t13_hi = cdiv(Q, 3)
    k1_fr = Fraction(k1_q, Q)
    k2_fr = Fraction(k2_q, Q)
    tm_fr = Fraction(1, 4)
    tc_fr = Fraction(tc_q, Q)
    tsp_fr = Fraction(tsp_q, Q)
    t13_fr = Fraction(1, 3)

    # --- P_2 brackets (exact closed-form logs) ---
    p2 = {}
    p2["S1"] = log_rat_bounds(Q - k1_q, k1_q)
    p2["S2"] = log_rat_bounds(Q - k2_q, k2_q)
    p2["S3"] = (0, 0)
    p2["S4"] = (0, 0)
    p2["S5"] = (0, 0)
    p2["S6"] = log_rat_bounds(Q - k1_q, 3 * k1_q)
    p2["S7"] = log_rat_bounds(3 * tc_q, Q - tc_q)
    p2["S9"] = log_rat_bounds(tsp_q * (Q - tc_q), tc_q * (Q - tsp_q))
    p2["S10"] = log_rat_bounds(Q - tsp_q, 2 * tsp_q)

    # --- P_3 brackets via exact 1D monotone integrals ---
    id_box = lambda a, b: (Fraction(a, Q), Fraction(b, Q))
    p3 = {}

    # S1: t1 in [k1, 1/3], t2 in [t1, (1-t1)/2]
    s1_lo, _ = int_P3_1D_bounds(k1_q, t13_lo, id_box, None, n=n, beta_is_half=True)
    _, s1_hi = int_P3_1D_bounds(k1_q, t13_hi, id_box, None, n=n, beta_is_half=True)
    p3["S1"] = (s1_lo, s1_hi)

    # S2: t1 in [k2, 1/3], t2 in [t1, (1-t1)/2]
    s2_lo, _ = int_P3_1D_bounds(k2_q, t13_lo, id_box, None, n=n, beta_is_half=True)
    _, s2_hi = int_P3_1D_bounds(k2_q, t13_hi, id_box, None, n=n, beta_is_half=True)
    p3["S2"] = (s2_lo, s2_hi)

    # S3: t1 in [k1, k2], t2 in [t1, k2] (since k2 < (1-k2)/2 always)
    p3["S3"] = int_P3_1D_bounds(k1_q, k2_q, id_box, lambda a, b: (k2_fr, k2_fr), n=n)

    # S4: t1 in [k1, k2], t2 in [k2, 1/4]
    p3["S4"] = int_P3_1D_bounds(k1_q, k2_q, lambda a, b: (k2_fr, k2_fr), lambda a, b: (tm_fr, tm_fr), n=n)

    # S5: t1 in [k1, k2], t2 in [1/4, min(tc, beta_phi(t1))]
    #   Twin: 2*t1 + 5*t2 < 2 - 4*k1  =>  beta_phi(t1) = (2 - 4*k1 - 2*t1) / 5
    #   Gold: 128*t1 + 320*t2 < 121 - 256*k1  =>  beta_phi(t1) = (121 - 256*k1 - 128*t1) / 320
    def beta_phi_box(a, b):
        if mode == "twin":
            b_hi_val = Fraction(2 * Q - 4 * k1_q - 2 * a, 5 * Q)
            b_lo_val = Fraction(2 * Q - 4 * k1_q - 2 * b, 5 * Q)
        else:
            b_hi_val = Fraction(121 * Q - 256 * k1_q - 128 * a, 320 * Q)
            b_lo_val = Fraction(121 * Q - 256 * k1_q - 128 * b, 320 * Q)
        if b_hi_val > tc_fr:
            b_hi_val = tc_fr
        if b_lo_val > tc_fr:
            b_lo_val = tc_fr
        return (b_lo_val, b_hi_val)

    p3["S5"] = int_P3_1D_bounds(k1_q, k2_q, lambda a, b: (tm_fr, tm_fr), beta_phi_box, n=n)

    # S6: counts #{i in {1,2}: k1 <= t_i < 1/4} (t3 > 1/3 > 1/4 always)
    #   Part 6a (t1 in [k1, 1/4], t2 in [t1, (1-t1)/2]) + Part 6b (t1 in [k1, 1/4], t2 in [t1, 1/4])
    s6a_lo, s6a_hi = int_P3_1D_bounds(k1_q, tmid_q, id_box, None, n=n, beta_is_half=True)
    s6b_lo, s6b_hi = int_P3_1D_bounds(k1_q, tmid_q, id_box, lambda a, b: (tm_fr, tm_fr), n=n)
    p3["S6"] = (s6a_lo + s6b_lo, s6a_hi + s6b_hi)

    # S7: counts #{i in {1,2}: 1/4 <= t_i < tc} (t3 > 1/3 > tc always)
    #   Part 7a: t1 in [1/4, tc], t2 in [t1, (1-t1)/2]
    #   Part 7b1: t1 in [k1, 1/4], t2 in [1/4, tc]
    #   Part 7b2: t1 in [1/4, tc], t2 in [t1, tc]
    s7a_lo, s7a_hi = int_P3_1D_bounds(tmid_q, tc_q, id_box, None, n=n, beta_is_half=True)
    s7b1_lo, s7b1_hi = int_P3_1D_bounds(k1_q, tmid_q, lambda a, b: (tm_fr, tm_fr), lambda a, b: (tc_fr, tc_fr), n=n)
    s7b2_lo, s7b2_hi = int_P3_1D_bounds(tmid_q, tc_q, id_box, lambda a, b: (tc_fr, tc_fr), n=n)
    p3["S7"] = (s7a_lo + s7b1_lo + s7b2_lo, s7a_hi + s7b1_hi + s7b2_hi)

    # S9: counts #{i in {1,2}: tc <= t_i < tsp} (t3 > 1/3 > tsp always)
    #   Part 9a: t1 in [tc, tsp], t2 in [t1, (1-t1)/2]
    #   Part 9b1: t1 in [k1, tc], t2 in [tc, tsp]
    #   Part 9b2: t1 in [tc, tsp], t2 in [t1, tsp]
    s9a_lo, s9a_hi = int_P3_1D_bounds(tc_q, tsp_q, id_box, None, n=n, beta_is_half=True)
    s9b1_lo, s9b1_hi = int_P3_1D_bounds(k1_q, tc_q, lambda a, b: (tc_fr, tc_fr), lambda a, b: (tsp_fr, tsp_fr), n=n)
    s9b2_lo, s9b2_hi = int_P3_1D_bounds(tc_q, tsp_q, id_box, lambda a, b: (tsp_fr, tsp_fr), n=n)
    p3["S9"] = (s9a_lo + s9b1_lo + s9b2_lo, s9a_hi + s9b1_hi + s9b2_hi)

    # S10: counts #{i in {1,2}: tsp <= t_i < 1/3} (t3 > 1/3 always)
    #   Part 10a: t1 in [tsp, 1/3], t2 in [t1, (1-t1)/2]
    #   Part 10b1: t1 in [k1, tsp], t2 in [tsp, min(1/3, (1-t1)/2)]
    #     Note: (1-t1)/2 <= 1/3 iff t1 >= 1/3; since t1 <= tsp < 1/3, min(1/3, (1-t1)/2) = 1/3 ALWAYS!
    #   Part 10b2: t1 in [tsp, 1/3], t2 in [t1, 1/3]
    s10a_lo, _ = int_P3_1D_bounds(tsp_q, t13_lo, id_box, None, n=n, beta_is_half=True)
    _, s10a_hi = int_P3_1D_bounds(tsp_q, t13_hi, id_box, None, n=n, beta_is_half=True)
    s10b1_lo, s10b1_hi = int_P3_1D_bounds(k1_q, tsp_q, lambda a, b: (tsp_fr, tsp_fr), lambda a, b: (t13_fr, t13_fr), n=n)
    s10b2_lo, _ = int_P3_1D_bounds(tsp_q, t13_lo, id_box, lambda a, b: (t13_fr, t13_fr), n=n)
    _, s10b2_hi = int_P3_1D_bounds(tsp_q, t13_hi, id_box, lambda a, b: (t13_fr, t13_fr), n=n)
    p3["S10"] = (s10a_lo + s10b1_lo + s10b2_lo, s10a_hi + s10b1_hi + s10b2_hi)

    out = {}
    for k in ("S1", "S2", "S3", "S4", "S5", "S6", "S7", "S9", "S10"):
        out[k] = (p2[k][0] + p3[k][0], p2[k][1] + p3[k][1])
    return out, p2, p3


# =============================================================================
# 5. Theorem 2 & 3 Combinatorial Signature Engine (Full Untied 14-Variable Basis)
# =============================================================================

def build_untied_14_signatures(k1, k2, tc, tsp, min_r, max_r=None, hi_cut=Fraction(99, 100), conservative_s13=False):
    """
    Generate conservative one-sided combinatorial rows in Z^14 for all squarefree
    signatures of length r in [min_r, max_r] over the 6-interval partition:
      0:[k1, k2), 1:[k2, 1/4), 2:[1/4, tc), 3:[tc, tsp), 4:[tsp, 1/3), 5:[1/3, 1)
    filtering to boxes with sum(lo6) < 1 and sum(hi6) > hi_cut.
    (When hi_cut < 1, retains every signature box whose exponent sums can lie in
    (hi_cut, 1], covering all rough squarefree n in (x^{hi_cut}, x]; when hi_cut == 1,
    filters to boxes strictly intersecting the unit simplex sum(t_i) = 1.)
    Variable order (14):
      [c1, c2, c3, c4, c5, c6, c7, c9, c10, c12, c13, c14, c15, c16].

    One-sided S13 contract: on qualifying r=3 triples, S13 can have true multiplicity
    1 or 2; this helper credits s13 in {0, 1} (a lower bound on the true multiplicity),
    which gives a sound one-sided upper bound on W_c(n) for non-negative c13 >= 0
    (used in Theorem 1's W_c <= 0 checks; Theorems 2-3 set c13 = 0).
      - When conservative_s13=True (for all-size primal checks), s13 = 1 is credited
        ONLY when lo6[seq[0]] + lo6[seq[1]] + 2*lo6[seq[2]] >= 1 guarantees p1*p2*p3^2 >= x.
      - When conservative_s13=False, enforces hi_cut + tc > 1 so that every qualifying
        r=3 triple with n > x^{hi_cut} satisfies p1*p2*p3^2 = n*p3 > x^{hi_cut + tc} > x.
    Returns (sorted_rows, num_signatures).
    """
    if not conservative_s13 and min_r <= 3 and (max_r is None or max_r >= 3):
        require(hi_cut + tc > 1, "non-conservative S13 with r=3 requires hi_cut + tc > 1")
    lo6 = [k1, k2, Fraction(1, 4), tc, tsp, Fraction(1, 3)]
    hi6 = [k2, Fraction(1, 4), tc, tsp, Fraction(1, 3), Fraction(1)]
    if max_r is None:
        max_r = int(Fraction(1) // k1)
    rows = set()
    sig_count = 0

    def rec(r, idx, mc, seq):
        nonlocal sig_count
        if idx == r:
            if sum(lo6[c] for c in seq) >= 1 or sum(hi6[c] for c in seq) <= hi_cut:
                return
            sig_count += 1
            i0 = [i for i in range(r) if seq[i] == 0]
            i1a = [j for j in range(r) if seq[j] == 1]
            i1b = [j for j in range(r) if seq[j] == 2]
            s1 = 1
            s2 = 1 if seq[0] >= 1 else 0
            s3 = sum(1 for a in range(r) for b in range(a + 1, r) if seq[a] == 0 and seq[b] == 0)
            s4 = len(i0) * len(i1a)
            s16_a = 0
            for j in i1a:
                for i in i0:
                    s16_a += sum(
                        1 for a in range(i) for b in range(a + 1, i)
                        if seq[a] == 0 and seq[b] == 0 and all(k in (a, b, i, j) or k > b for k in range(r))
                    )
            n_b0 = 0
            n_b1 = 0
            for j in i1b:
                for i in i0:
                    neg = sum(
                        1 for a in range(i) for b in range(a + 1, i)
                        if seq[a] == 0 and seq[b] == 0 and all(k in (a, b, i, j) or k > b for k in range(r))
                    )
                    require(neg in (0, 1), "unexpected S16 multiplicity > 1 for single (i, j)")
                    if neg == 0:
                        n_b0 += 1
                    else:
                        n_b1 += 1
            s6 = sum(1 for x in seq if x in (0, 1))
            s7 = sum(1 for x in seq if x == 2)
            s9 = sum(1 for x in seq if x == 3)
            s10 = sum(1 for x in seq if x == 4)
            s12 = 1 if (r >= 3 and seq[0] <= 4 and seq[1] == 5) else 0
            if conservative_s13:
                s13 = 1 if (r == 3 and seq[0] in (1, 2) and seq[1] >= 3 and
                            lo6[seq[0]] + lo6[seq[1]] + 2 * lo6[seq[2]] >= 1) else 0
            else:
                s13 = 1 if (r == 3 and seq[0] in (1, 2) and seq[1] >= 3) else 0
            s14 = 1 if (r >= 3 and seq[0] >= 3) else 0
            s15 = sum(
                1 for i4 in range(r) for i3 in range(i4 + 1, r)
                for i2 in range(i3 + 1, r) for i1_ in range(i2 + 1, r)
                if seq[i4] == 0 and seq[i3] == 0 and seq[i2] == 0 and seq[i1_] == 0
                and all(k in (i4, i3, i2, i1_) or k > i3 for k in range(r))
            )
            # Extreme choices of Phi in {0, 1} on n_b0 and n_b1 pairs cover the convex hull
            for use_b0 in (0, n_b0):
                for use_b1 in (0, n_b1):
                    rows.add((
                        s1, s2, s3, s4, use_b0 + use_b1,
                        -s6, -s7, -s9, -s10, -s12, -s13, -s14, -s15, -(s16_a + use_b1),
                    ))
            return
        for c in range(mc, 6):
            rec(r, idx + 1, c, seq + (c,))

    for r in range(min_r, max_r + 1):
        rec(r, 0, 0, ())
    return sorted(rows), sig_count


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


def find_exact_simplex_witness_for_row_11(mode, k1, k2, tc, tsp, target_row_11, is_p23):
    """
    Given a target integer row in Z^11 (variable order [c1,c2,c3,c4,c5, c6,c7,c9,c10, c15,c16]):
      - if is_p23 is False (Omega >= 4 row): find an explicit exact-Q tuple
        0 < t_1 < ... < t_r < 1 (r >= 4) with sum(t_i) = 1, strictly inside open
        interval walls and strictly off every Phi-wall, whose exact evaluation equals target_row_11.
      - if is_p23 is True (negated P_2 u P_3 row): find an explicit exact-Q tuple
        0 < t_1 < ... < t_r < 1 (r in {2, 3}) with sum(t_i) = 1, strictly inside open
        interval walls and strictly off every Phi-wall, whose exact evaluation equals -target_row_11.
    Returns (seq, ts) if found, else None.
    """
    lo6 = [k1, k2, Fraction(1, 4), tc, tsp, Fraction(1, 3)]
    hi6 = [k2, Fraction(1, 4), tc, tsp, Fraction(1, 3), Fraction(1)]
    if is_p23:
        goal = tuple(-v for v in target_row_11)
        min_r, max_r = 2, 3
    else:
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


def exact_fraction_simplex_homogeneous_farkas(obj_vec, rows_int):
    """
    Pure exact-Q (Fraction) simplex solving:
      max  obj_vec . c   s.t.   c1 + c2 <= 1,  A c <= 0,  c >= 0,
    where A has integer rows `rows_int` and general dimension n = len(obj_vec)
    (called with n = 11 in Theorem 2).

    Because the constraint block [1,1,0..0; A] and RHS [1,0..0] are pure integers,
    all constraint rows of the tableau stay small rationals; only the objective row
    carries the large denominators of obj_vec!

    Returns (opt_val, dual_y_list) where dual_y_list has length len(rows_int) + 1
    (index 0 is normalization row c1+c2 <= 1; indices 1..m are rows_int).
    When opt_val == 0, dual_y_list[0] == 0 and dual_y_list[1:] is an EXACT
    homogeneous Farkas dual y >= 0 satisfying A^T y >= obj_vec!
    """
    n = len(obj_vec)
    m = 1 + len(rows_int)
    ZERO = Fraction(0)
    ONE = Fraction(1)

    A_all = [[ONE, ONE] + [ZERO] * (n - 2)] + [[Fraction(v) for v in r] for r in rows_int]
    rhs_all = [ONE] + [ZERO] * len(rows_int)

    tab = []
    for i in range(m):
        row = A_all[i] + [ZERO] * m + [rhs_all[i]]
        row[n + i] = ONE
        tab.append(row)
    tab.append([-v for v in obj_vec] + [ZERO] * (m + 1))
    basis = [n + i for i in range(m)]

    for it in range(6000):
        # Dantzig pricing for rapid convergence, Bland's rule after 250 pivots to guarantee termination
        if it < 250:
            enter = -1
            best_rc = ZERO
            for j in range(n + m):
                if tab[m][j] < best_rc:
                    best_rc = tab[m][j]
                    enter = j
            if enter == -1:
                break
        else:
            enter = -1
            for j in range(n + m):
                if tab[m][j] < ZERO:
                    enter = j
                    break
            if enter == -1:
                break

        leave = -1
        min_ratio = None
        for i in range(m):
            a = tab[i][enter]
            if a > ZERO:
                ratio = fdiv(tab[i][n + m], a)
                if min_ratio is None or ratio < min_ratio or (ratio == min_ratio and basis[i] < basis[leave]):
                    min_ratio = ratio
                    leave = i
        require(leave != -1, "LP unbounded in exact_fraction_simplex")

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
        require(False, "exact_fraction_simplex exceeded iteration cap")

    opt_val = tab[m][n + m]
    dual_y = [tab[m][n + i] for i in range(m)]
    return opt_val, dual_y


# =============================================================================
# 6. Helper: Exact-Q Anomalous-Semiprime K(c) and J(c) for Monotone P_2 Weights
# =============================================================================

def eval_monotone_P2_K_and_J(c_vec, k1_q, k2_q, tc_q, tsp_q):
    """
    For any 14-var weight vector c_vec = [c1,c2,c3,c4,c5, c6,c7,c9,c10, c12,c13,c14,c15,c16]
    satisfying c1 + c2 == 1 and monotone non-decreasing P_2 weights on rough squarefree
    n = p1*p2 in (x^{99/100}, x]:
      w0 = c1 - c6        on [k1, k2),
      w1 = c1 + c2 - c6   on [k2, 1/4),
      w2 = c1 + c2 - c7   on [1/4, tc),
      w3 = c1 + c2 - c9   on [tc, tsp),
      w4 = c1 + c2 - c10  on [tsp, 1/3),
      w5 = c1 + c2        on [1/3, 1/2],
    with 0 <= w0 <= w1 <= w2 <= w3 <= w4 <= w5 == 1:
      - If w0 == 0, the effective support shrinks to [k2, 1 - k2] (conductor exponent a = k2)!
      - Otherwise the support is [k1, 1 - k1] (conductor exponent a = k1).
    Computes:
      (a_q, K_exact, J_lo, J_hi, p2_weights)
    where K_exact = 4 * int_a^{1-a} W(t)/(1-t)^2 dt in Q_{>0} and
    [J_lo, J_hi] encloses J = 8 * int_a^{1-a} W(t)/(t*(1-t)^2) dt,
    with symmetric envelope W(t) = omega(min(t, 1 - t)) covering all rough sqfree P_2
    in (x^{99/100}, x] (including balanced semiprimes with p1 < p2 < x^{1/2}).
    """
    require(c_vec[0] + c_vec[1] == 1, "c1 + c2 must equal 1")
    w0 = c_vec[0] - c_vec[5]
    w1 = c_vec[0] + c_vec[1] - c_vec[5]
    w2 = c_vec[0] + c_vec[1] - c_vec[6]
    w3 = c_vec[0] + c_vec[1] - c_vec[7]
    w4 = c_vec[0] + c_vec[1] - c_vec[8]
    w5 = c_vec[0] + c_vec[1]
    p2_w = (w0, w1, w2, w3, w4, w5)
    require(w0 >= 0 and w0 <= w1 <= w2 <= w3 <= w4 <= w5, f"P_2 weights not non-negative monotone: {p2_w}")

    k1 = Fraction(k1_q, Q)
    k2 = Fraction(k2_q, Q)
    t14 = Fraction(1, 4)
    tc = Fraction(tc_q, Q)
    tsp = Fraction(tsp_q, Q)
    t13 = Fraction(1, 3)

    a_q = k2_q if w0 == 0 else k1_q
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
    # Symmetrized side bins [a, b) and (1-b, 1-a]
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
    # Central bin [1/3, 2/3] with weight w5 = 1
    lo_c, hi_c = t13, Fraction(2, 3)
    rat_c = fdiv(Fraction(1), 1 - hi_c) - fdiv(Fraction(1), 1 - lo_c)
    K_exact += 4 * w5 * rat_c
    arg_c = fdiv(hi_c * (1 - lo_c), lo_c * (1 - hi_c))
    ln_c_lo, ln_c_hi = log_rat_bounds(arg_c.numerator, arg_c.denominator)
    J_lo += 8 * w5 * (Fraction(ln_c_lo, S) + rat_c)
    J_hi += 8 * w5 * (Fraction(ln_c_hi, S) + rat_c)

    require(K_exact > 0 and J_lo <= J_hi and J_lo > 0, "K/J invalid")
    return a_q, K_exact, J_lo, J_hi, p2_w


def build_b_vec_14(terms, use_fg):
    s10 = terms["S10_fg"] if use_fg else terms["S10_pure"]
    return [
        Fraction(terms["S1"], S), Fraction(terms["S2"], S), Fraction(terms["S3"], S),
        Fraction(terms["S4"], S), Fraction(terms["S5"], S),
        -Fraction(terms["S6"], S), -Fraction(terms["S7"], S),
        -Fraction(terms["S9"], S), -Fraction(s10, S),
        -Fraction(terms["S12"], S), -Fraction(terms["S13"], S),
        -Fraction(terms["S14"], S), -Fraction(terms["S15"], S), -Fraction(terms["S16"], S),
    ]


# =============================================================================
# 7. Theorem 1: Conductor-Jump (w0=0) & Untied Siegel-Improved Parity-Breaking
# =============================================================================

def certify_theorem1_conductor_jump_and_untied_siegel(terms_t, terms_g, scale):
    print("\n" + "=" * 78)
    print("THEOREM 1: CONDUCTOR-JUMP (w0=0) & UNTIED SIEGEL-IMPROVED PARITY-BREAKING")
    print("  (Zero-P_3 regime: W<=0 on rough sqfree Omega>=3 [all n<=x for 1A; n>x^0.99 for 1B];")
    print("   liminf Pi_1/Pi >= (1/2)*L(W) - (1/2)*delta_corr - K(W)*limsup(L(1,chi)*log(x)), q <= x^{a-delta})")
    print("=" * 78)

    # Classical Chen tied baseline (Package #37 Theorem 2)
    c_chen = [
        Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 4), Fraction(1, 4), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
    ]
    # Part 1A: Conductor-Jump w0 = c1 - c6 = 0 weights (verified at hi_cut = 0, conservative_s13 = True!)
    #   Twin: c10 = 0 and c12 = 0 => 100% Pure Pascadi 5/8, ZERO Fouvry-Grupp!
    c_jump_twin = [
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 3), Fraction(4, 15), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(0),
        Fraction(0), Fraction(1, 2), Fraction(1), Fraction(1, 2), Fraction(3, 10),
    ]
    c_jump_gold = [
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 3), Fraction(4, 15), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 4), Fraction(1, 4), Fraction(1, 2), Fraction(1, 2), Fraction(3, 10),
    ]
    # Part 1B: Untied Siegel-improved weight on rough squarefree n in (x^{99/100}, x]
    #   (where p1*p2*p3^2 = n*p3 > x^{0.99 + tc} > x guarantees S13 is active on every (1/2, >=3, >=3) triple!)
    c_sieg_impr = [
        Fraction(2, 3), Fraction(1, 3), Fraction(5, 18), Fraction(23, 90), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 6), Fraction(1, 6),
        Fraction(1, 6), Fraction(1, 3), Fraction(2, 3), Fraction(1, 3), Fraction(4, 15),
    ]

    # Exhaustive combinatorial verification for both Twin and Goldbach parameter sets
    for mode, k1_q, k2_q, tc_q, tsp_q, c_jmp in [
        ("twin", 87700, 151500, 277000, 285709, c_jump_twin),
        ("gold", 85000, 148000, 260000, 269000, c_jump_gold),
    ]:
        k1, k2, tc, tsp = Fraction(k1_q, Q), Fraction(k2_q, Q), Fraction(tc_q, Q), Fraction(tsp_q, Q)
        # 1A: ALL rough sqfree n <= x (hi_cut = 0, conservative_s13 = True!)
        rows_all, sigs_all = build_untied_14_signatures(k1, k2, tc, tsp, min_r=3, max_r=None, hi_cut=Fraction(0), conservative_s13=True)
        mx_jmp = max(sum(r[j] * c_jmp[j] for j in range(14)) for r in rows_all)
        require(mx_jmp <= 0, f"c_jump failed all-size r>=3 on {mode}: max={mx_jmp}")

        # 1B: ALL rough sqfree n in (x^{99/100}, x]: first verify directly that for every S13 triple
        #     with n > x^{99/100}, n*p3 > x^{99/100 + tc} > x (since 99/100 + tc > 1 strictly!).
        require(Fraction(99, 100) + tc > 1, "S13 activation inequality failed")
        rows_99, sigs_99 = build_untied_14_signatures(k1, k2, tc, tsp, min_r=3, max_r=None, hi_cut=Fraction(99, 100), conservative_s13=False)
        mx_impr = max(sum(r[j] * c_sieg_impr[j] for j in range(14)) for r in rows_99)
        require(mx_impr <= 0, f"c_sieg_impr failed n>x^0.99 r>=3 on {mode}: max={mx_impr}")
        print(f"  [Sign Check — {mode}] c_jump (hi_cut=0, cons_S13, {sigs_all} sigs -> {len(rows_all)} rows): max={mx_jmp} <= 0 | "
              f"c_sieg_impr (n>x^0.99, {sigs_99} sigs -> {len(rows_99)} rows): max={mx_impr} <= 0  [PASS]")

    cases = [
        ("Twin (Pure 5/8) — Conductor-Jump w0=0   (1A)", 87700, 151500, 277000, 285709, terms_t, False, c_jump_twin, "jump"),
        ("Gold (233/384)  — Conductor-Jump w0=0   (1A)", 85000, 148000, 260000, 269000, terms_g, False, c_jump_gold, "jump"),
        ("Twin (Pasc+FG)  — Untied Siegel-Impr    (1B)", 87700, 151500, 277000, 285709, terms_t, True,  c_sieg_impr, "impr"),
        ("Twin (Pure 5/8) — Untied Siegel-Impr    (1B)", 87700, 151500, 277000, 285709, terms_t, False, c_sieg_impr, "impr"),
        ("Gold (233/384)  — Untied Siegel-Impr    (1B)", 85000, 148000, 260000, 269000, terms_g, False, c_sieg_impr, "impr"),
    ]

    results = {}
    for label, k1_q, k2_q, tc_q, tsp_q, terms, use_fg, c_vec, tag in cases:
        b_vec = build_b_vec_14(terms, use_fg)
        lb_W = sum(b_vec[j] * c_vec[j] for j in range(14))
        require(lb_W > 0, f"LB(W) <= 0 for {label}")
        half_L = fdiv(lb_W, Fraction(2))
        a_q, K_ex, J_lo, J_hi, p2_w = eval_monotone_P2_K_and_J(c_vec, k1_q, k2_q, tc_q, tsp_q)
        a_fr = Fraction(a_q, Q)
        A_lim = fdiv(Fraction(1), a_fr)
        theta_x = fdiv(half_L, K_ex)
        theta_q = theta_x * a_fr
        eps_star = fdiv(half_L, J_hi)

        # Compare against classical Chen c_chen computed on the exact same terms!
        lb_ch = sum(b_vec[j] * c_chen[j] for j in range(14))
        a_ch_q, K_ch, _, J_ch_hi, _ = eval_monotone_P2_K_and_J(c_chen, k1_q, k2_q, tc_q, tsp_q)
        th_x_ch = fdiv(fdiv(lb_ch, Fraction(2)), K_ch)
        th_q_ch = th_x_ch * Fraction(a_ch_q, Q)
        eps_ch = fdiv(fdiv(lb_ch, Fraction(2)), J_ch_hi)

        if tag == "impr":
            require(theta_x > th_x_ch and theta_q > th_q_ch, f"c_sieg_impr did not strictly beat Chen on {label}")
        elif tag == "jump" and k1_q == 87700:
            # Verify massive Twin Theta_q record over Chen AND over #37's S_alpha (0.003057 at scale=2)
            require(theta_q > th_q_ch, "Twin conductor-jump did not beat Chen Theta_q")
            if scale == 2:
                require(theta_q > Fraction(45, 10000), f"expected Twin jump Theta_q > 0.0045 at scale=2, got {theta_q}")

        gain_x = fdiv(theta_x, th_x_ch)
        gain_q = fdiv(theta_q, th_q_ch)
        print(f"\n  [{label}]")
        print(f"    Annulus a = {a_q}/10^6 (1/a = {A_lim.numerator}/{A_lim.denominator} <= {frac_to_str_up(A_lim, 4)}) | P_2 weights = {[str(x) for x in p2_w]}")
        print(f"    LB(W) >= {frac_to_str(lb_W)} | K_exact in [{frac_to_str(K_ex)}, {frac_to_str_up(K_ex)}] | J in [{frac_to_str(J_lo)}, {frac_to_str_up(J_hi)}]")
        print(f"    Theta_x >= {frac_to_str(theta_x)} (vs Chen {frac_to_str(th_x_ch)}, {frac_to_str(gain_x, 4)}x) | "
              f"Theta_q >= {frac_to_str(theta_q)} (vs Chen {frac_to_str(th_q_ch)}, {frac_to_str(gain_q, 4)}x) | "
              f"eps_* >= {frac_to_str(eps_star)} (vs Chen {frac_to_str(eps_ch)})  [PASS]")
        results[label] = (lb_W, K_ex, J_hi, theta_x, theta_q, eps_star, th_x_ch, th_q_ch, eps_ch)
    return results


# =============================================================================
# 8. Theorem 2: Exact One-Sided (rho2, rho3) Slice Brackets & Farkas Ceilings
# =============================================================================

def certify_theorem2_rho2_rho3_slices(terms_t, terms_g, scale):
    print("\n" + "=" * 78)
    print("THEOREM 2: EXACT ONE-SIDED (rho2, rho3) SLICE BRACKETS & FARKAS CEILINGS IN C_11^sep")
    print("  (Pure-sign-separated Zero-Omega>=4 cone: c12=c13=c14=0; W<=0 on Omega>=4;")
    print("   W>=0 on P_2 u P_3 for n>x^0.99 => ONLY one-sided upper bounds needed!)")
    print("=" * 78)

    # 11-variable index mapping into the 14-var basis (dropping c12=9, c13=10, c14=11):
    keep11 = (0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 13)
    keys9 = ("S1", "S2", "S3", "S4", "S5", "S6", "S7", "S9", "S10")
    sgn9 = (1, 1, 1, 1, 1, -1, -1, -1, -1)

    _, p2_t, p3_t = hl_10term_P2_P3_bounds("twin", 87700, 151500, 277000, 285709, n=500 * scale)
    _, p2_g, p3_g = hl_10term_P2_P3_bounds("gold", 85000, 148000, 260000, 269000, n=500 * scale)

    # Simple exact rational primal weights in R^11 = [c1,c2,c3,c4,c5, c6,c7,c9,c10, c15,c16]:
    #   For MAX rho_3* (at rho_2 = 1): c5 = 0!
    w_rho3_tfg  = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(0),
                   Fraction(1,2), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(1,4)]
    w_rho3_tp   = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(0),
                   Fraction(1,2), Fraction(1,4), Fraction(1,4), Fraction(1,8), Fraction(1,4), Fraction(1,4)]
    w_rho3_gold = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(0),
                   Fraction(1,2), Fraction(1,4), Fraction(1,4), Fraction(1,6), Fraction(1,4), Fraction(1,4)]
    #   For MAX rho_2* (at rho_3 = 1): Package #36 Theorem 2 pure-sign weights!
    w_rho2_twin = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(1,8),
                   Fraction(1,2), Fraction(1,4), Fraction(1,6), Fraction(1,6), Fraction(1,4), Fraction(1,4)]
    w_rho2_gold = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(1,8),
                   Fraction(1,2), Fraction(1,4), Fraction(1,4), Fraction(1,6), Fraction(1,4), Fraction(1,4)]

    cases = [
        ("Twin (Pascadi + FG)", "twin", 87700, 151500, 277000, 285709, terms_t, True,  p2_t, p3_t, w_rho3_tfg,  w_rho2_twin),
        ("Twin (Pure 5/8)",     "twin", 87700, 151500, 277000, 285709, terms_t, False, p2_t, p3_t, w_rho3_tp,   w_rho2_twin),
        ("Goldbach (233/384)",  "gold", 85000, 148000, 260000, 269000, terms_g, False, p2_g, p3_g, w_rho3_gold, w_rho2_gold),
    ]

    results = {}
    geom_cache = {}
    for label, mode_s, k1_q, k2_q, tc_q, tsp_q, terms, use_fg, p2d, p3d, wr3, wr2 in cases:
        k1, k2, tc, tsp = Fraction(k1_q, Q), Fraction(k2_q, Q), Fraction(tc_q, Q), Fraction(tsp_q, Q)

        if mode_s not in geom_cache:
            r4_all, _ = build_untied_14_signatures(k1, k2, tc, tsp, min_r=4, max_r=None, hi_cut=Fraction(0))
            r23_99, _ = build_untied_14_signatures(k1, k2, tc, tsp, min_r=2, max_r=3, hi_cut=Fraction(99, 100))
            r4_all_11 = [tuple(r[j] for j in keep11) for r in r4_all]
            r23_99_11 = [tuple(r[j] for j in keep11) for r in r23_99]

            # Build strictly simplex-intersecting GEOMETRICALLY REALIZABLE cone A_sep (hi_cut = 1):
            # Filter to off-wall exact-Q sum(t_i) = 1 realizable rows BEFORE pruning dominated rows,
            # so NO unrealizable box-level Phi pattern can ever enter the Farkas dual or prune a realizable row!
            r4_1, _ = build_untied_14_signatures(k1, k2, tc, tsp, min_r=4, max_r=None, hi_cut=Fraction(1))
            r23_1, _ = build_untied_14_signatures(k1, k2, tc, tsp, min_r=2, max_r=3, hi_cut=Fraction(1))
            r4_1_11 = sorted(set(tuple(r[j] for j in keep11) for r in r4_1))
            r23_1_neg_11 = sorted(set(tuple(-r[j] for j in keep11) for r in r23_1))
            wit4 = {}
            for row in r4_1_11:
                w = find_exact_simplex_witness_for_row_11(mode_s, k1, k2, tc, tsp, row, False)
                if w is not None:
                    wit4[row] = w
            wit23 = {}
            for row in r23_1_neg_11:
                w = find_exact_simplex_witness_for_row_11(mode_s, k1, k2, tc, tsp, row, True)
                if w is not None:
                    wit23[row] = w
            A4_11 = prune_dominated_rows(sorted(wit4.keys()))
            A23_neg_11 = prune_dominated_rows(sorted(wit23.keys()))
            A_sep = A4_11 + A23_neg_11
            geom_cache[mode_s] = (r4_all_11, r23_99_11, A4_11, A23_neg_11, A_sep, wit4, wit23)

        r4_all_11, r23_99_11, A4_11, A23_neg_11, A_sep, wit4, wit23 = geom_cache[mode_s]

        for tag, wv in (("w_rho3", wr3), ("w_rho2", wr2)):
            require(wv[0] + wv[1] == 1, f"{tag} c1+c2 != 1")
            require(max(sum(r[j] * wv[j] for j in range(11)) for r in r4_all_11) <= 0, f"{tag} > 0 on r>=4")
            require(min(sum(r[j] * wv[j] for j in range(11)) for r in r23_99_11) >= 0, f"{tag} < 0 on P2 u P3")

        b14 = build_b_vec_14(terms, use_fg)
        b11 = [b14[j] for j in keep11]

        # Conservative upper-bound vectors (for primal lower bounds on rho3*, rho2*):
        h2_up = [sgn9[i] * Fraction(p2d[keys9[i]][1 if sgn9[i] > 0 else 0], S) for i in range(9)] + [Fraction(0), Fraction(0)]
        h3_up = [sgn9[i] * Fraction(p3d[keys9[i]][1 if sgn9[i] > 0 else 0], S) for i in range(9)] + [Fraction(0), Fraction(0)]
        # Conservative lower-bound vectors (for Farkas upper ceilings on rho3*, rho2*):
        h2_lo = [sgn9[i] * Fraction(p2d[keys9[i]][0 if sgn9[i] > 0 else 1], S) for i in range(9)] + [Fraction(0), Fraction(0)]
        h3_lo = [sgn9[i] * Fraction(p3d[keys9[i]][0 if sgn9[i] > 0 else 1], S) for i in range(9)] + [Fraction(0), Fraction(0)]

        # 1. Certified primal lower bound on rho_3* (at rho_2 = 1):
        lb3 = sum(b11[j] * wr3[j] for j in range(11))
        h2_3_up = sum(h2_up[j] * wr3[j] for j in range(11))
        h3_3_up = sum(h3_up[j] * wr3[j] for j in range(11))
        require(lb3 > h2_3_up and h3_3_up > 0, f"primal rho3 invalid on {label}")
        rho3_lo = fdiv(lb3 - h2_3_up, h3_3_up)

        # Find tight exact rational Farkas upper ceiling tau3_hi on (b.c - H2_exact(c))/H3_exact(c) over {c in C_11^sep : H3(c)>0}:
        # Bisect in exact Q to 4 decimals, then verify homogeneous Farkas dual y >= 0, A_sep^T y >= b - h2_lo - tau3_hi * h3_lo!
        lo_bi, hi_bi = rho3_lo, Fraction(4)
        for _ in range(16):
            mid_bi = fdiv(lo_bi + hi_bi, Fraction(2))
            obj_m = [b11[j] - h2_lo[j] - mid_bi * h3_lo[j] for j in range(11)]
            ov, _ = exact_fraction_simplex_homogeneous_farkas(obj_m, A_sep)
            if ov > 0:
                lo_bi = mid_bi
            else:
                hi_bi = mid_bi
        tau3_hi = Fraction(cdiv(hi_bi.numerator * 10000, hi_bi.denominator), 10000)
        obj_tau3 = [b11[j] - h2_lo[j] - tau3_hi * h3_lo[j] for j in range(11)]
        ov3, dy3 = exact_fraction_simplex_homogeneous_farkas(obj_tau3, A_sep)
        require(ov3 == 0 and dy3[0] == 0, f"Farkas rho3 ceiling failed on {label}")
        y3 = dy3[1:]
        require(all(yi >= 0 for yi in y3), "negative Farkas y3")
        for j in range(11):
            require(sum(y3[i] * A_sep[i][j] for i in range(len(A_sep)) if y3[i] > 0) >= obj_tau3[j], f"Farkas y3 coord {j} fail")
        nz3 = sum(1 for yi in y3 if yi > 0)
        # Verify off-wall exact-Q sum(t_i)=1 simplex realizability for EVERY active row of y3!
        for idx_r, yi in enumerate(y3):
            if yi > 0:
                is_p23 = idx_r >= len(A4_11)
                wit = wit23.get(A_sep[idx_r]) if is_p23 else wit4.get(A_sep[idx_r])
                require(wit is not None, f"Farkas y3 active row {idx_r} not off-wall simplex realizable on {label}")

        # 2. Certified primal lower bound on rho_2* (at rho_3 = 1):
        lb2 = sum(b11[j] * wr2[j] for j in range(11))
        h2_2_up = sum(h2_up[j] * wr2[j] for j in range(11))
        h3_2_up = sum(h3_up[j] * wr2[j] for j in range(11))
        require(lb2 > h3_2_up and h2_2_up > 0, f"primal rho2 invalid on {label}")
        rho2_lo = fdiv(lb2 - h3_2_up, h2_2_up)

        # Exact rational Farkas upper ceiling tau2_hi on (b.c - H3_exact(c))/H2_exact(c) over {c in C_11^sep : H2(c)>0}:
        lo_b2, hi_b2 = rho2_lo, Fraction(2)
        for _ in range(16):
            mid_bi = fdiv(lo_b2 + hi_b2, Fraction(2))
            obj_m = [b11[j] - mid_bi * h2_lo[j] - h3_lo[j] for j in range(11)]
            ov, _ = exact_fraction_simplex_homogeneous_farkas(obj_m, A_sep)
            if ov > 0:
                lo_b2 = mid_bi
            else:
                hi_b2 = mid_bi
        tau2_hi = Fraction(cdiv(hi_b2.numerator * 10000, hi_b2.denominator), 10000)
        obj_tau2 = [b11[j] - tau2_hi * h2_lo[j] - h3_lo[j] for j in range(11)]
        ov2, dy2 = exact_fraction_simplex_homogeneous_farkas(obj_tau2, A_sep)
        require(ov2 == 0 and dy2[0] == 0, f"Farkas rho2 ceiling failed on {label}")
        y2 = dy2[1:]
        require(all(yi >= 0 for yi in y2), "negative Farkas y2")
        for j in range(11):
            require(sum(y2[i] * A_sep[i][j] for i in range(len(A_sep)) if y2[i] > 0) >= obj_tau2[j], f"Farkas y2 coord {j} fail")
        nz2 = sum(1 for yi in y2 if yi > 0)
        # Verify off-wall exact-Q sum(t_i)=1 simplex realizability for EVERY active row of y2!
        for idx_r, yi in enumerate(y2):
            if yi > 0:
                is_p23 = idx_r >= len(A4_11)
                wit = wit23.get(A_sep[idx_r]) if is_p23 else wit4.get(A_sep[idx_r])
                require(wit is not None, f"Farkas y2 active row {idx_r} not off-wall simplex realizable on {label}")

        print(f"\n  [{label}] (C_11^sep witnessed subset: {len(A4_11)} Omega>=4 + {len(A23_neg_11)} P2uP3 = {len(A_sep)} undom witnessed rows)")
        print(f"    MAX coarse P_3 constant rho_3* (at rho_2=1): primal >= {frac_to_str(rho3_lo)}x HL | Farkas ceiling <= {frac_to_str_up(tau3_hi, 4)}x HL ({nz3}/{nz3} active rows off-wall realizable)")
        print(f"      (primal LB >= {frac_to_str(lb3)}, H_2 <= {frac_to_str_up(h2_3_up)}, H_3 <= {frac_to_str_up(h3_3_up)})")
        print(f"    MAX coarse P_2 constant rho_2* (at rho_3=1): primal >= {frac_to_str(rho2_lo)}x HL | Farkas ceiling <= {frac_to_str_up(tau2_hi, 4)}x HL ({nz2}/{nz2} active rows off-wall realizable)")
        print(f"      (primal LB >= {frac_to_str(lb2)}, H_2 <= {frac_to_str_up(h2_2_up)}, H_3 <= {frac_to_str_up(h3_2_up)})  [PASS]")
        results[label] = (rho3_lo, tau3_hi, rho2_lo, tau2_hi, lb3, h2_3_up, h3_3_up, lb2, h2_2_up, h3_2_up)
    return results, p2_t, p3_t, p2_g, p3_g


# =============================================================================
# 9. Theorem 3: True Route A+B Fusion — Hybrid Siegel-Zero on P_2 + Coarse P_3 UB
# =============================================================================

def certify_theorem3_hybrid_siegel_plus_coarse_p3(terms_t, terms_g, p3_t, p3_g):
    print("\n" + "=" * 78)
    print("THEOREM 3: ROUTE A+B FUSION — SIEGEL-ZERO ON P_2 + COARSE ONE-SIDED P_3 UB")
    print("  (ZERO P_2 conjecture! liminf Pi_1/Pi >= (1/2)*L(W) - rho_3*H_3^hi(W)")
    print("   - (1/2)*delta_corr - K(W)*limsup(L(1,chi)*log(x)), q <= x^{k_1 - delta})")
    print("=" * 78)

    # Pure-sign-separated Zero-Omega>=4 weights WITH monotone non-decreasing P_2 weights (c12=c13=c14=0)!
    # Check P_2 monotonicity:
    #   Twin w_hyb_t: c=(3/4,1/4,1/4,1/4,0, 1/2,1/4,1/4,1/4, 0,0,0, 1/4,1/4) => P_2=(1/4, 1/2, 3/4, 3/4, 3/4, 1) MONOTONE!
    #   Gold w_hyb_g: c=(3/4,1/4,1/4,1/4,0, 1/2,1/4,1/4,1/6, 0,0,0, 1/4,1/4) => P_2=(1/4, 1/2, 3/4, 3/4, 5/6, 1) MONOTONE!
    #   Also test c5 = 1/8 variant for rho_3 = 1 (even larger LB(W)!)
    #     Twin w_hyb_t1: c=(3/4,1/4,1/4,1/4,1/8, 1/2,1/4,1/6,1/6, 0,0,0, 1/4,1/4) => P_2=(1/4, 1/2, 3/4, 5/6, 5/6, 1) MONOTONE!
    #     Gold w_hyb_g1: c=(3/4,1/4,1/4,1/4,1/8, 1/2,1/4,1/4,1/6, 0,0,0, 1/4,1/4) => P_2=(1/4, 1/2, 3/4, 3/4, 5/6, 1) MONOTONE!
    w_t_rho1 = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(1,8),
                Fraction(1,2), Fraction(1,4), Fraction(1,6), Fraction(1,6),
                Fraction(0), Fraction(0), Fraction(0), Fraction(1,4), Fraction(1,4)]
    w_t_hi   = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(0),
                Fraction(1,2), Fraction(1,4), Fraction(1,4), Fraction(1,4),
                Fraction(0), Fraction(0), Fraction(0), Fraction(1,4), Fraction(1,4)]
    w_t_tp   = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(0),
                Fraction(1,2), Fraction(1,4), Fraction(1,4), Fraction(1,8),
                Fraction(0), Fraction(0), Fraction(0), Fraction(1,4), Fraction(1,4)]
    w_g_rho1 = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(1,8),
                Fraction(1,2), Fraction(1,4), Fraction(1,4), Fraction(1,6),
                Fraction(0), Fraction(0), Fraction(0), Fraction(1,4), Fraction(1,4)]
    w_g_hi   = [Fraction(3,4), Fraction(1,4), Fraction(1,4), Fraction(1,4), Fraction(0),
                Fraction(1,2), Fraction(1,4), Fraction(1,4), Fraction(1,6),
                Fraction(0), Fraction(0), Fraction(0), Fraction(1,4), Fraction(1,4)]

    # Explicitly and independently verify pure sign separation (W<=0 on Omega>=4 all-size,
    # W>=0 on P_2 u P_3 for n>x^0.99) for EVERY candidate weight used in Theorem 3!
    for mode_s, k1_q, k2_q, tc_q, tsp_q, cands in [
        ("twin", 87700, 151500, 277000, 285709, [("w_t_rho1", w_t_rho1), ("w_t_hi", w_t_hi), ("w_t_tp", w_t_tp)]),
        ("gold", 85000, 148000, 260000, 269000, [("w_g_rho1", w_g_rho1), ("w_g_hi", w_g_hi)]),
    ]:
        k1, k2, tc, tsp = Fraction(k1_q, Q), Fraction(k2_q, Q), Fraction(tc_q, Q), Fraction(tsp_q, Q)
        r4_all, _ = build_untied_14_signatures(k1, k2, tc, tsp, min_r=4, max_r=None, hi_cut=Fraction(0))
        r23_99, _ = build_untied_14_signatures(k1, k2, tc, tsp, min_r=2, max_r=3, hi_cut=Fraction(99, 100))
        for nm, wv in cands:
            require(wv[9] == 0 and wv[10] == 0 and wv[11] == 0, f"{nm} has nonzero Chen switching")
            require(max(sum(r[j] * wv[j] for j in range(14)) for r in r4_all) <= 0, f"{nm} > 0 on Omega>=4 ({mode_s})")
            require(min(sum(r[j] * wv[j] for j in range(14)) for r in r23_99) >= 0, f"{nm} < 0 on P2 u P3 ({mode_s})")
        print(f"  [Sign Check — {mode_s}] ALL {len(cands)} Theorem 3 pure-sign weights verified on Omega>=4 (hi_cut=0) & P2uP3 (n>x^0.99)  [PASS]")

    keys9 = ("S1", "S2", "S3", "S4", "S5", "S6", "S7", "S9", "S10")
    sgn9 = (1, 1, 1, 1, 1, -1, -1, -1, -1)

    cases = [
        ("Twin (Pascadi + FG)", 87700, 151500, 277000, 285709, terms_t, True,  p3_t, [("w_c5=1/8", w_t_rho1), ("w_c5=0", w_t_hi)]),
        ("Twin (Pure 5/8)",     87700, 151500, 277000, 285709, terms_t, False, p3_t, [("w_c5=1/8", w_t_rho1), ("w_c5=0", w_t_hi), ("w_tp", w_t_tp)]),
        ("Goldbach (233/384)",  85000, 148000, 260000, 269000, terms_g, False, p3_g, [("w_c5=1/8", w_g_rho1), ("w_c5=0", w_g_hi)]),
    ]

    for label, k1_q, k2_q, tc_q, tsp_q, terms, use_fg, p3d, wcands in cases:
        b_vec = build_b_vec_14(terms, use_fg)
        h3_up = [sgn9[i] * Fraction(p3d[keys9[i]][1 if sgn9[i] > 0 else 0], S) for i in range(9)] + [Fraction(0)] * 5
        print(f"\n  [{label}]")
        for rho3 in (Fraction(1), Fraction(3, 2), Fraction(2), Fraction(5, 2)):
            # Pick the certified pure-sign weight maximizing Theta_x
            best = None
            for wtag, wv in wcands:
                a_q, K_ex, _, J_hi, _ = eval_monotone_P2_K_and_J(wv, k1_q, k2_q, tc_q, tsp_q)
                lb_W = sum(b_vec[j] * wv[j] for j in range(14))
                h3_v = sum(h3_up[j] * wv[j] for j in range(14))
                M_hyb = fdiv(lb_W, Fraction(2)) - rho3 * h3_v
                if M_hyb > 0:
                    th_x = fdiv(M_hyb, K_ex)
                    th_q = th_x * Fraction(a_q, Q)
                    eps_s = fdiv(M_hyb, J_hi)
                    if best is None or th_x > best[4]:
                        best = (wtag, lb_W, h3_v, M_hyb, th_x, th_q, eps_s, K_ex, J_hi)
            require(best is not None, f"Hybrid fusion failed at rho3={rho3} for {label}")
            wtag, lb_W, h3_v, M_hyb, th_x, th_q, eps_s, K_ex, J_hi = best
            print(f"    rho_3 = {frac_to_str(rho3, 1)}x HL ({wtag:<8}): LB >= {frac_to_str(lb_W)} | H_3 <= {frac_to_str_up(h3_v)} | "
                  f"M_Liou >= {frac_to_str(M_hyb)} | K <= {frac_to_str_up(K_ex)} | "
                  f"Theta_x >= {frac_to_str(th_x)} | Theta_q >= {frac_to_str(th_q)} | eps_* >= {frac_to_str(eps_s)}  [PASS]")


# =============================================================================
# 10. Main Entry Point
# =============================================================================

def main():
    scale = 2
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--scale":
        scale = int(args[1])
        require(1 <= scale <= 100, "scale must be in [1, 100]")
    elif len(args) != 0:
        raise RuntimeError("Usage: python certify_route_ab_fusion_exact_Q.py [--scale N]")

    t0_ns = time.monotonic_ns()
    print("=" * 78)
    print(f"PHASE 32 (PACKAGE #38, ROUTE A+B FUSION) EXACT-Q CERTIFIER  [scale={scale}]")
    print("=" * 78)

    g_lo, g_hi, eg_lo, eg_hi = compute_egamma()
    print(f"  e^gamma in [{fmt_s(eg_lo, 9)}, {fmt_s_up(eg_hi, 9)}]")
    tbl = SieveTables(eg_lo, eg_hi, M=1000, S_MAX=14, U_MAX=10)
    eng_t = LevelEngine("twin", tbl)
    eng_g = LevelEngine("gold", tbl)

    # Genuine tail-only C1 regression guard (omitting t3 > A_lo tail gives 0 identically on [193793, 198590]!)
    z0_q, z_sw_q = 2000, 200000
    c1_tail_only = eng_t._int_t3_1_minus_f(199295, 200000, 198590, 199295, 193793, 20, 198590)
    require(c1_tail_only > 124640 * 10**9, f"C1 tail-only regression detected: got {c1_tail_only}")
    c1_full = eng_t._int_t3_1_minus_f(199295, 200000, 198590, 199295, z0_q, 20, 198590)
    require(c1_full > 126 * 10**14, f"C1 full regression detected: got {c1_full}")
    print(f"  C1 tail-split regression guard: tail-only >= {fmt_s(c1_tail_only)} > 0.124640, full >= {fmt_s(c1_full)} > 12.600000  [PASS]")

    G_sw_t = eng_t.compute_G_sw_upper(z_sw_q, z0_q, 110 * scale, 20 * scale)
    G_sw_g = eng_g.compute_G_sw_upper(z_sw_q, z0_q, 110 * scale, 20 * scale)
    C_sw_t = div_pos_hi(G_sw_t, tbl.eg_lo)
    C_sw_g = div_pos_hi(G_sw_g, tbl.eg_lo)
    print(f"  G_sw_hi: Twin <= {fmt_s_up(G_sw_t)} (C_sw <= {fmt_s_up(C_sw_t)}), Gold <= {fmt_s_up(G_sw_g)} (C_sw <= {fmt_s_up(C_sw_g)})")

    # Fresh 14-term Wu/Chen linear-sieve bounds (with S9 and S10 separated)
    terms_t = eng_t.compute_chen_13_terms(87700, 151500, 277000, z0_q, G_sw_t, scale)
    terms_g = eng_g.compute_chen_13_terms(85000, 148000, 260000, z0_q, G_sw_g, scale)
    for lbl_t, tm in (("Twin", terms_t), ("Gold", terms_g)):
        print(f"  [{lbl_t} terms] S1>={fmt_s(tm['S1'])} S2>={fmt_s(tm['S2'])} S3>={fmt_s(tm['S3'])} "
              f"S4>={fmt_s(tm['S4'])} S5>={fmt_s(tm['S5'])} | S6<={fmt_s_up(tm['S6'])} S7<={fmt_s_up(tm['S7'])} "
              f"S9<={fmt_s_up(tm['S9'])} S10_p<={fmt_s_up(tm['S10_pure'])} S10_fg<={fmt_s_up(tm['S10_fg'])} "
              f"S12<={fmt_s_up(tm['S12'])} S13<={fmt_s_up(tm['S13'])} S14<={fmt_s_up(tm['S14'])} "
              f"S15<={fmt_s_up(tm['S15'])} S16<={fmt_s_up(tm['S16'])}")

    # Theorem 1: Conductor-jump (w0=0) & untied Siegel-improved parity-breaking
    certify_theorem1_conductor_jump_and_untied_siegel(terms_t, terms_g, scale)

    # Theorem 2: Exact one-sided (rho2, rho3) coordinate-slice brackets & Farkas ceilings
    _, _, p3_t, _, p3_g = certify_theorem2_rho2_rho3_slices(terms_t, terms_g, scale)

    # Theorem 3: True Route A+B fusion (Siegel-zero on P_2 + coarse one-sided P_3 UB)
    certify_theorem3_hybrid_siegel_plus_coarse_p3(terms_t, terms_g, p3_t, p3_g)

    dt_ms = (time.monotonic_ns() - t0_ns) // 10**6
    print("\n" + "=" * 78)
    print(f"ALL PHASE 32 (PACKAGE #38) EXACT-Q CERTIFICATES PASSED  ({dt_ms} ms)")
    print("=" * 78)


if __name__ == "__main__":
    main()
