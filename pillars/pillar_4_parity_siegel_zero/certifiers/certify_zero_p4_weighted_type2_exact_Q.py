#!/usr/bin/env python3
"""
Pure Exact-Q Certifier for Zero-Omega>=4 Weighted Composite Type II
Parity-Breaking & Full Untied 14-Variable Wu/Chen Farkas LP Optimality
(Phase 30 — Package #36, Route B)
================================================================================

Zero floating-point literals, zero float() casts, zero assert statements,
zero ast.Div (`/`) operators, stdlib only (sys, time, fractions),
integer-only time.monotonic_ns() timing. Safe under `python -B -W error -O`.

Certifies three main theorems for BOTH Twin Primes (Pascadi 5/8, plus
Fouvry-Grupp variant) and Binary Goldbach (233/384):

  Theorem 1 (Pure-Sign-Separated 2-Term Zero-Omega>=4 Weighted Sieve):
    For 0 < z < 1/4 and (1-z)/3 <= u < 1/3, define
      W_{z,u}(n) = 1_{P^-(n)>=x^z} * (1 - (1/2) * #{p|n : x^z <= p < x^u}).
    For every squarefree n in (x^{3u}, x] with P^-(n) >= x^z:
      - Omega(n) = 1 (prime):  W_{z,u}(n) = 1 (and <= 1 for all primes);
      - Omega(n) in {2, 3}:    W_{z,u}(n) in {0, 1/2, 1} >= 0 (purely non-negative!);
      - Omega(n) >= 4:         W_{z,u}(n) <= 0 identically for ALL squarefree n <= x.
    Certifies strict parity-breaking margins LB(W_{z,u}) > HL(W_{z,u}|_{P_2 u P_3})
    with exact-Q 1D monotone enclosures of H_2 and H_3, up to z = 0.235
    (Twin Pure 5/8) and z = 0.208 (Binary Goldbach 233/384), plus large
    one-sided upper-bound tolerances at z = 1/5 and z = 0.169.

  Theorem 2 (Pure-Sign-Separated Zero-Omega>=4 Weighted Sieve, c12=c13=c14=0):
    Drops ALL three top-level Chen P_3-switching terms (c12 = c13 = c14 = 0;
    11 nonzero coordinates in the split R^14 basis / 10 grouped Wu-Chen terms)
    and certifies exact rational linear-sieve weights achieving pure sign
    separation (W = 1 on rough primes >= x^{1/3}, W >= 0 on ALL rough
    squarefree P_2 u P_3 in (x^{99/100}, x], W <= 0 on ALL rough squarefree
    Omega >= 4 in [1, x], for all Phi in {0, 1}) with massive conditional
    prime-density lower bounds and one-sided upper-bound slack:
      - Twin (Pascadi + FG):   margin > +0.62, slack ratio > 1.32x HL;
      - Twin (Pure Pascadi):   margin > +0.56, slack ratio > 1.29x HL;
      - Goldbach (233/384):    margin > +0.49, slack ratio > 1.26x HL.

  Theorem 3 (Full Untied 14-Variable Wu/Chen Farkas LP Optimality, Omega >= 3):
    Unbinds all five previously tied coordinates (c4, c5, c9, c10, c16) over
    the 6-interval partition with worst-case Phi in {0, 1} rows. Solves the
    14-variable LP in exact Fraction arithmetic, verifies a homogeneous
    rational Farkas dual y in Q_{>=0}^m proving b.c <= tau * H_2(c) over the
    entire cone C_14 (hence b.c / H_2(c) <= tau on {c in C_14 : H_2(c) > 0}),
    AND proves exact optimality (zero gain for the fixed certified b) via
    exact 13x13 rational inverse interval enclosure of A_I^T y = b - r* h^exact:
      - Twin (Pascadi + FG):   [0.890476848, 0.890476849]  (exact opt = c*);
      - Twin (Pure Pascadi):   [0.830455953, 0.830455954]  (exact opt = c*);
      - Goldbach (233/384):    [0.714949776, 0.714949777]  (exact opt = c*).

Usage:
  python -B -W error -O certify_zero_p4_weighted_type2_exact_Q.py [--scale 2]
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
        require(den > 0, "F_upper den <= 0")
        if num < den:
            return cdiv(2 * self.eg_hi * den, num) if num > 0 else 10**25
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
        lo = self.J_lo[idx_lo]
        if idx_hi >= self.N_GRID:
            extra_hi = cdiv((num - self.S_MAX * den) * (S - self.f_lo[self.N_GRID]), den)
            hi = self.J_hi[self.N_GRID] + extra_hi
        else:
            hi = self.J_hi[idx_hi]
        return lo, hi

    def K1_bounds(self, num, den):
        require(den > 0 and num >= den, f"K1_bounds invalid: {num}/{den}")
        idx_lo = (num * self.M) // den
        idx_hi = cdiv(num * self.M, den)
        if idx_lo >= self.N_GRID:
            extra_hi = cdiv((num - self.S_MAX * den) * (self.F_hi[self.N_GRID] - S), den)
            return self.K_lo[self.N_GRID], self.K_hi[self.N_GRID] + extra_hi
        lo = self.K_lo[idx_lo]
        if idx_hi >= self.N_GRID:
            extra_hi = cdiv((num - self.S_MAX * den) * (self.F_hi[self.N_GRID] - S), den)
            hi = self.K_hi[self.N_GRID] + extra_hi
        else:
            hi = self.K_hi[idx_hi]
        return lo, hi

    def omega_upper_interval(self, u_lo_num, u_lo_den, u_hi_num, u_hi_den):
        require(u_lo_den > 0 and u_hi_den > 0, "omega interval den <= 0")
        if u_lo_num < u_lo_den:
            return S
        M = self.M
        NW = M * self.U_MAX
        k_lo = (u_lo_num * M) // u_lo_den
        k_hi = cdiv(u_hi_num * M, u_hi_den)
        if k_lo < M:
            k_lo = M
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

    def z0_bv_error_s(self, z_q, z0_q, is_2step=False):
        tbl = self.tbl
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
        t3_cut = rem_bv // 15 if rem_bv > 15 * z0_q else z0_q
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
        t3_cut = rem_bv // 15 if rem_bv > 15 * z0_q else z0_q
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
                if a1 <= 170000:
                    cand_z1.append(a1)
            else:
                cand_z1 = [115000, 125000, 130000, 135000, 140000, 145000, 150000, 155000, 160000]
                if a1 <= 165000:
                    cand_z1.append(a1)
            for z1_q in cand_z1:
                if z1_q > a1 or z1_q <= z0_q or b1 + z1_q > 450000:
                    continue
                th_c = self.th_mon_box_lo(a1, b1, z1_q, z1_q, z1_q)
                if 2 * b1 + 2 * D > th_c or b1 + 2 * z1_q + 2 * D > th_c:
                    continue
                err2 = self.z0_bv_error_s(z1_q, z0_q, is_2step=True)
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

    def compute_S_alpha_profile(self, zb_q, alphas_q, z0_q, G_sw_hi, scale):
        """Returns (S_zb_lo, dict[a_q -> (LB_S_alpha, UB_P3_alpha, LB_pi12_alpha)])."""
        n_s = 60 * scale if self.mode == "twin" else 80 * scale
        n3_s = 16 * scale if self.mode == "twin" else 20 * scale
        S_zb_lo = self.compute_S_lower(zb_q, z0_q, n_s, n3_s, G_sw_hi)
        if self.mode == "twin":
            base_breaks = [zb_q, 200000, 250000, 285709]
        else:
            base_breaks = [zb_q, 200000, 213541, 213542, 250000, 260000, 269000]
        breaks = sorted(set(base_breaks + list(alphas_q)))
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

    def _pair_lb_s(self, a1, b1, a2, b2, k1_q, z0_q, n3, G_sw_hi):
        D = self.DELTA_Q
        tbl = self.tbl
        th0 = self.th_mon_box_lo(a1, b1, a2, b2, k1_q)
        v0 = 0
        if 2 * b1 + 2 * D <= th0 and b1 + 2 * b2 + 2 * D <= th0:
            rem0 = th0 - b1 - b2
            if rem0 > 2 * k1_q:
                v0 = (tbl.f_lower(rem0, k1_q) * Q) // k1_q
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
        """Fresh exact-Q certification of all 13 Chen terms for Theorem 2 and Theorem 4."""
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
        err2 = self.z0_bv_error_s(k1_q, z0_q, is_2step=True)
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

    def compute_Sp_fixed_z_upper(self, a_q, b_q, z_q, n_seg):
        """
        Certified exact-Q upper bound (scaled by S) on sum_{x^a <= p < x^b} S(B_p; x^z).
        Uses pointwise minimum of spectral peeling th1_box_lo (with 2*b1+2*D <= th1 guard),
        Bombieri-Vinogradov 1/2, and (for twin primes on [2/7, 1/3]) Fouvry-Grupp levels.
        """
        tbl = self.tbl
        D = self.DELTA_Q
        pts = make_grid(a_q, b_q, n_seg)
        tot = 0
        for i in range(len(pts) - 1):
            a1, b1 = pts[i], pts[i + 1]
            _, lh = log_rat_bounds(b1, a1)
            best = None
            th1 = self.th1_box_lo(a1, b1)
            if 2 * b1 + 2 * D <= th1 and th1 >= b1 + z_q:
                best = cdiv(tbl.F_upper(th1 - b1, z_q) * Q, z_q)
            if self.BV_Q >= b1 + z_q:
                v_bv = cdiv(tbl.F_upper(self.BV_Q - b1, z_q) * Q, z_q)
                if best is None or v_bv < best:
                    best = v_bv
            if self.mode == "twin" and a1 >= 285715:
                th_fg = (2 * Q - 5 * b1 - self.EPS_Q) if b1 <= 290000 else ((11 * Q) // 20 - self.EPS_Q)
                if th_fg >= b1 + z_q:
                    v_fg = cdiv(tbl.F_upper(th_fg - b1, z_q) * Q, z_q)
                    if best is None or v_fg < best:
                        best = v_fg
            require(best is not None, f"no valid upper sieve level on [{a1},{b1}] at z={z_q}")
            tot += mul_pos_hi(best, lh)
        return div_pos_hi(tot, tbl.eg_lo)


# =============================================================================
# 3. Exact-Q 1D Monotone Hardy-Littlewood P_2 & P_3 Enclosures
# =============================================================================

def fdiv(a, b):
    """Exact Fraction division without using the `/` (ast.Div) operator."""
    require(b != 0, "fdiv by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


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


def hl_2term_H2_H3_bounds(z_q, u_q, n=320):
    """
    Exact-Q brackets (scaled by S) on H_2(W_{z,u}) and H_3(W_{z,u}) for
      W_{z,u}(n) = 1_{P^-(n)>=x^z} * (1 - (1/2) * #{p|n : x^z <= p < x^u}),
    assuming 0 < z_q < Q/4 and (Q - z_q)/3 <= u_q < Q/3.

    On P_2 (z <= t1 < 1/2): W = 1/2 on [z, u), W = 1 on [u, 1/2).
      H_2(W) = (1/2) * log(u*(1-z)/(z*(1-u))) + log((1-u)/u).
    On P_3 (z <= t1 < t2 < t3, t1+t2+t3 = 1):
      - Region I  (z <= t1 < u, u <= t2 < (1-t1)/2): W = 1/2;
      - Region II (u <= t1 < 1/3, t1 < t2 < (1-t1)/2): W = 1;
      - All other P_3 (t2 < u): W = 0.
    """
    require(0 < z_q < Q // 4, "z_q out of range")
    require(3 * u_q >= Q - z_q and 3 * u_q < Q, "u_q out of range [(1-z)/3, 1/3)")

    # H_2 exact log bracket
    l1_lo, l1_hi = log_rat_bounds(u_q * (Q - z_q), z_q * (Q - u_q))
    l2_lo, l2_hi = log_rat_bounds(Q - u_q, u_q)
    h2_lo = (l1_lo // 2) + l2_lo
    h2_hi = cdiv(l1_hi, 2) + l2_hi

    # H_3 Region I: t1 in [z, u], alpha = u (constant), beta = (1-t1)/2
    u_fr = Fraction(u_q, Q)
    r1_lo, r1_hi = int_P3_1D_bounds(z_q, u_q, lambda a, b: (u_fr, u_fr), None, n=n, beta_is_half=True)

    # H_3 Region II: t1 in [u, 1/3], alpha = t1, beta = (1-t1)/2
    # Lower bound integrates up to t13_lo = Q // 3 <= 1/3; upper bound up to t13_hi = cdiv(Q, 3) >= 1/3.
    t13_lo = Q // 3
    t13_hi = cdiv(Q, 3)
    r2_lo, _ = int_P3_1D_bounds(u_q, t13_lo, lambda a, b: (Fraction(a, Q), Fraction(b, Q)), None, n=n, beta_is_half=True)
    _, r2_hi = int_P3_1D_bounds(u_q, t13_hi, lambda a, b: (Fraction(a, Q), Fraction(b, Q)), None, n=n, beta_is_half=True)

    h3_lo = (r1_lo // 2) + r2_lo
    h3_hi = cdiv(r1_hi, 2) + r2_hi
    require(h2_lo <= h2_hi and h3_lo <= h3_hi, "hl_2term bracket invalid")
    return (h2_lo, h2_hi), (h3_lo, h3_hi)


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
# 4. Theorem 1: Pure-Sign-Separated 2-Term Zero-Omega>=4 Weighted Sieve
# =============================================================================

def certify_theorem1_2term_zero_p4(eng_t, eng_g, z0_q, G_sw_t, G_sw_g, scale):
    print("\n" + "=" * 78)
    print("THEOREM 1: PURE-SIGN-SEPARATED 2-TERM ZERO-Omega>=4 WEIGHTED SIEVE")
    print("  W_{z,u}(n) = 1_{P^-(n)>=x^z} * (1 - (1/2) * #{p|n : x^z <= p < x^u})")
    print("  (rough sqfree: W <= 1 on P_1; W in {0,1/2,1} on P_2 u P_3 for n>x^{3u}; W <= 0 on Omega>=4)")
    print("=" * 78)

    configs = [
        ("Twin Primes (Pure Pascadi 5/8)", eng_t, G_sw_t, 140000, [
            (169000, 277000, "z = 169/1000 (u = 277/1000 exact)"),
            (200000, 266667, "z = 1/5      (u = 266667/10^6 > 4/15)"),
            (232000, 256000, "z = 232/1000 (u = 256/1000 exact)"),
            (235000, 255000, "z = 235/1000 (u = 255/1000 exact)"),
        ]),
        ("Binary Goldbach (233/384)", eng_g, G_sw_g, 135000, [
            (169000, 277000, "z = 169/1000 (u = 277/1000 exact)"),
            (200000, 266667, "z = 1/5      (u = 266667/10^6 > 4/15)"),
            (205000, 265000, "z = 205/1000 (u = 265/1000 exact)"),
            (208000, 264000, "z = 208/1000 (u = 264/1000 exact)"),
        ]),
    ]
    results = {}
    for label, eng, G_sw, zb_q, pairs in configs:
        print(f"\n  [{label}]")
        zs = [p[0] for p in pairs]
        _, prof = eng.compute_S_alpha_profile(zb_q, zs, z0_q, G_sw, scale)
        res_list = []
        for z_q, u_q, desc in pairs:
            # Exact sign-separation inequalities:
            #   (i)  0 < z < 1/4
            #   (ii) 3*u >= 1 - z  =>  for any squarefree n <= x with Omega(n) >= 4 and p1 >= x^z,
            #        x^z * p2^3 < p1*p2*p3*p4 <= x => p2 < x^{(1-z)/3} <= x^u => >= 2 factors in [x^z, x^u) => W <= 0!
            #   (iii) 3*u < 1      =>  for any n > x^{3*u} (complement O(x^{3u}) = o(Pi(x))),
            #        p_max(n) >= n^{1/Omega(n)} > x^u on Omega in {1, 2, 3} => W >= 0 on ALL P_2 u P_3 and W = 1 on P_1!
            require(0 < z_q < Q // 4, "z_q invalid")
            require(3 * u_q >= Q - z_q, "3*u < 1-z violates W<=0 on Omega>=4")
            require(3 * u_q < Q, "3*u >= 1 violates W>=0 on P_3")

            lb_S_z = prof[z_q][0]
            ub_Sp = eng.compute_Sp_fixed_z_upper(z_q, u_q, z_q, 60 * scale)
            lb_W = lb_S_z - cdiv(ub_Sp, 2)
            (h2_lo, h2_hi), (h3_lo, h3_hi) = hl_2term_H2_H3_bounds(z_q, u_q, n=320 * scale)
            h23_lo = h2_lo + h3_lo
            h23_hi = h2_hi + h3_hi
            margin_lo = lb_W - h23_hi
            require(margin_lo > 0, f"Theorem 1 margin <= 0 for {label} at z={z_q}")
            slack_lo = div_pos_lo(lb_W, h23_hi)
            require(slack_lo > S, f"Theorem 1 slack <= 1 for {label} at z={z_q}")

            print(f"    {desc}:")
            print(f"      LB(S(z)) >= {fmt_s(lb_S_z)}, UB(Sp) <= {fmt_s_up(ub_Sp)} => LB(W) >= {fmt_s(lb_W)}")
            print(f"      H_2 in [{fmt_s(h2_lo)}, {fmt_s_up(h2_hi)}], H_3 in [{fmt_s(h3_lo)}, {fmt_s_up(h3_hi)}], H_2+H_3 <= {fmt_s_up(h23_hi)}")
            print(f"      CERTIFIED MARGIN (at HL) >= +{fmt_s(margin_lo)}  |  ONE-SIDED UB TOLERANCE >= {fmt_s(slack_lo)}x HL  [PASS]")
            res_list.append((z_q, u_q, lb_W, h2_hi, h3_hi, h23_hi, margin_lo, slack_lo))
        results[label] = res_list
    return results


# =============================================================================
# 5. Theorem 2 & 3 Combinatorial Signature Engine (Full Untied 14-Variable Basis)
# =============================================================================

def build_untied_14_signatures(k1, k2, tc, tsp, min_r, max_r=None, hi_cut=Fraction(99, 100), conservative_s13=False):
    """
    Generate exact combinatorial rows in Z^14 for all squarefree signatures of length
    r in [min_r, max_r] over the 6-interval partition:
      0:[k1, k2), 1:[k2, 1/4), 2:[1/4, tc), 3:[tc, tsp), 4:[tsp, 1/3), 5:[1/3, 1)
    filtering to boxes with sum(lo6) < 1 and sum(hi6) > hi_cut.
    (When hi_cut < 1, retains every signature box whose exponent sums can lie in
    (hi_cut, 1], covering all rough squarefree n in (x^{hi_cut}, x]; when hi_cut == 1,
    filters to boxes strictly intersecting the unit simplex sum(t_i) = 1.)
    Variable order (14):
      [c1, c2, c3, c4, c5, c6, c7, c9, c10, c12, c13, c14, c15, c16].
    When conservative_s13=True (for all-size primal feasibility checks), S13 is credited
    ONLY when lo6[seq[0]] + lo6[seq[1]] + 2*lo6[seq[2]] >= 1 guarantees p1*p2*p3^2 >= x
    (so no absent S13 subtraction is ever credited on small n).
    Returns (sorted_rows, num_signatures).
    """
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
    pruned = []
    n = len(rows[0])
    for r in rows:
        if not any(o != r and all(o[k] >= r[k] for k in range(n)) for o in rows):
            pruned.append(r)
    return pruned


def certify_theorem2_10term_zero_p4(terms_t, terms_g, scale):
    print("\n" + "=" * 78)
    print("THEOREM 2: PURE-SIGN-SEPARATED ZERO-Omega>=4 WEIGHTED SIEVE (c12=c13=c14=0)")
    print("  (11 nonzero split coords / 10 grouped Wu-Chen terms; rough sqfree: W<=1 on P_1,")
    print("   W>=0 on P_2 u P_3 for n>x^0.99, W<=0 on ALL Omega>=4 in [1,x], all Phi in {0,1})")
    print("=" * 78)

    # Exact rational weight vectors (14 coordinates, with c12=c13=c14=0):
    #   Twin:     c = (3/4, 1/4, 1/4, 1/4, 1/8, 1/2, 1/4, 1/6, 1/6, 0, 0, 0, 1/4, 1/4)
    #   Goldbach: c = (3/4, 1/4, 1/4, 1/4, 1/8, 1/2, 1/4, 1/4, 1/6, 0, 0, 0, 1/4, 1/4)
    #     (splitting c9 = 1/4 on [0.260, 0.269) and c10 = 1/6 on [0.269, 1/3) kills (1,2,3,5)!)
    w_twin = [
        Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 8),
        Fraction(1, 2), Fraction(1, 4), Fraction(1, 6), Fraction(1, 6),
        Fraction(0), Fraction(0), Fraction(0), Fraction(1, 4), Fraction(1, 4),
    ]
    w_gold = [
        Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 8),
        Fraction(1, 2), Fraction(1, 4), Fraction(1, 4), Fraction(1, 6),
        Fraction(0), Fraction(0), Fraction(0), Fraction(1, 4), Fraction(1, 4),
    ]

    hl_t, _, _ = hl_10term_P2_P3_bounds("twin", 87700, 151500, 277000, 285709, n=600 * scale)
    hl_g, _, _ = hl_10term_P2_P3_bounds("gold", 85000, 148000, 260000, 269000, n=600 * scale)

    cases = [
        ("Twin Primes (Pascadi + FG)", "twin", Fraction(877, 10000), Fraction(1515, 10000),
         Fraction(277, 1000), Fraction(285709, 1000000), w_twin, terms_t, True, hl_t),
        ("Twin Primes (Pure Pascadi 5/8)", "twin", Fraction(877, 10000), Fraction(1515, 10000),
         Fraction(277, 1000), Fraction(285709, 1000000), w_twin, terms_t, False, hl_t),
        ("Binary Goldbach (233/384)", "gold", Fraction(85, 1000), Fraction(148, 1000),
         Fraction(260, 1000), Fraction(269, 1000), w_gold, terms_g, False, hl_g),
    ]

    # Verify combinatorial sign separation once per parameter set
    checked = set()
    results = {}
    for label, mode, k1, k2, tc, tsp, w, terms, use_fg, hl_dict in cases:
        if mode not in checked:
            # 1. Primes (r = 1): on p >= x^{1/3} (seq = (5,)), s1=1, s2=1, all others 0 => W = c1 + c2 = 1.
            require(w[0] + w[1] == 1, f"c1 + c2 != 1 on {mode}")
            #    On any smaller prime (seq = (c,) with c <= 4), W <= c1 + c2 = 1.
            # 2. P_2 u P_3 (r in {2, 3}): verify W(row) >= 0 for EVERY signature & EVERY Phi in {0, 1}!
            rows_23, sigs_23 = build_untied_14_signatures(k1, k2, tc, tsp, min_r=2, max_r=3, hi_cut=Fraction(99, 100))
            min_w23 = min(sum(r[j] * w[j] for j in range(14)) for r in rows_23)
            require(min_w23 >= 0, f"P_2 u P_3 negativity on {mode}: min={min_w23}")
            # 3. Omega >= 4 (r >= 4): verify W(row) <= 0 for EVERY signature & EVERY Phi in {0, 1}!
            #    Check even with hi_cut = 0 (ALL rough squarefree n <= x, regardless of size!)
            rows_4p, sigs_4p = build_untied_14_signatures(k1, k2, tc, tsp, min_r=4, max_r=None, hi_cut=Fraction(0))
            max_w4p = max(sum(r[j] * w[j] for j in range(14)) for r in rows_4p)
            require(max_w4p <= 0, f"Omega >= 4 positivity on {mode}: max={max_w4p}")
            print(f"\n  [Combinatorial Sign-Separation Check — {mode}]")
            print(f"    P_1: c1+c2 = {w[0]+w[1]} | P_2 u P_3 ({sigs_23} sigs -> {len(rows_23)} rows, n>x^0.99): min W = {min_w23} >= 0")
            print(f"    Omega>=4 ({sigs_4p} sigs -> {len(rows_4p)} rows, ALL rough sqfree n<=x): max W = {max_w4p} <= 0  [PASS]")
            checked.add(mode)

        s10_val = terms["S10_fg"] if use_fg else terms["S10_pure"]
        b_vec = [
            Fraction(terms["S1"], S), Fraction(terms["S2"], S), Fraction(terms["S3"], S),
            Fraction(terms["S4"], S), Fraction(terms["S5"], S),
            -Fraction(terms["S6"], S), -Fraction(terms["S7"], S),
            -Fraction(terms["S9"], S), -Fraction(s10_val, S),
            Fraction(0), Fraction(0), Fraction(0),
            -Fraction(terms["S15"], S), -Fraction(terms["S16"], S),
        ]
        lb_W = sum(b_vec[j] * w[j] for j in range(14))

        # Rigorous exact-Q UPPER bound on HL(W|_{P_2 u P_3}):
        #   positive terms (S1..S5) use hi bracket; negative terms (-S6,-S7,-S9,-S10) use lo bracket!
        hl_up = (
            w[0] * Fraction(hl_dict["S1"][1], S)
            + w[1] * Fraction(hl_dict["S2"][1], S)
            + w[2] * Fraction(hl_dict["S3"][1], S)
            + w[3] * Fraction(hl_dict["S4"][1], S)
            + w[4] * Fraction(hl_dict["S5"][1], S)
            - w[5] * Fraction(hl_dict["S6"][0], S)
            - w[6] * Fraction(hl_dict["S7"][0], S)
            - w[7] * Fraction(hl_dict["S9"][0], S)
            - w[8] * Fraction(hl_dict["S10"][0], S)
        )
        hl_lo = (
            w[0] * Fraction(hl_dict["S1"][0], S)
            + w[1] * Fraction(hl_dict["S2"][0], S)
            + w[2] * Fraction(hl_dict["S3"][0], S)
            + w[3] * Fraction(hl_dict["S4"][0], S)
            + w[4] * Fraction(hl_dict["S5"][0], S)
            - w[5] * Fraction(hl_dict["S6"][1], S)
            - w[6] * Fraction(hl_dict["S7"][1], S)
            - w[7] * Fraction(hl_dict["S9"][1], S)
            - w[8] * Fraction(hl_dict["S10"][1], S)
        )
        require(hl_lo <= hl_up and hl_lo > 0, "HL bracket invalid in Theorem 2")
        margin_lo = lb_W - hl_up
        require(margin_lo > 0, f"Theorem 2 margin <= 0 for {label}")
        slack_lo = fdiv(lb_W, hl_up)
        require(slack_lo > 1, f"Theorem 2 slack <= 1 for {label}")

        print(f"\n  [{label}]")
        print(f"    LB(W) >= {frac_to_str(lb_W)} | HL(W|_{{P2 u P3}}) in [{frac_to_str(hl_lo)}, {frac_to_str_up(hl_up)}]")
        print(f"    CERTIFIED PRIME MARGIN (at HL) >= +{frac_to_str(margin_lo)} * Pi  |  ONE-SIDED UB TOLERANCE >= {frac_to_str(slack_lo)}x HL  [PASS]")
        results[label] = (lb_W, hl_lo, hl_up, margin_lo, slack_lo)
    return results


# =============================================================================
# 6. Theorem 3: Exact Rational Simplex & Full Untied 14-Variable Farkas Duality
# =============================================================================

def exact_fraction_simplex_homogeneous_farkas(obj_vec, rows_int):
    """
    Pure exact-Q (Fraction) simplex solving:
      max  obj_vec . c   s.t.   c1 + c2 <= 1,  A c <= 0,  c >= 0,
    where A has integer rows `rows_int` and n = len(obj_vec) = 14.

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


def find_exact_simplex_witness_for_row(mode, k1, k2, tc, tsp, target_row, min_r=3):
    """
    Construct an EXPLICIT rational tuple t = (t_1 < ... < t_r) with sum(t_i) = 1
    strictly inside the open 6-interval boxes and strictly off every Phi-wall whose
    exact evaluation (including exact Phi(t_a, t_b)!) equals `target_row`. Proves every
    active Farkas dual constraint is realized on a relative-open subset of exponent
    tuples on the unit simplex sum(t_i) = 1!
    """
    lo6 = [k1, k2, Fraction(1, 4), tc, tsp, Fraction(1, 3)]
    hi6 = [k2, Fraction(1, 4), tc, tsp, Fraction(1, 3), Fraction(1)]
    max_r = int(Fraction(1) // k1)

    def eval_phi(t_sm, t_lg):
        """Returns (phi_val, abs_wall_slack); requires strictly nonzero wall slack for open realizability."""
        if mode == "twin":
            diff = (2 - 4 * k1) - (2 * t_sm + 5 * t_lg)
        else:
            diff = (121 - 256 * k1) - (128 * t_sm + 320 * t_lg)
        if diff == 0:
            return None, Fraction(0)
        return (1 if diff > 0 else 0), (diff if diff > 0 else -diff)

    def eval_exact_tuple(seq, ts):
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
        s12 = 1 if (r >= 3 and seq[0] <= 4 and seq[1] == 5) else 0
        s13 = 1 if (r == 3 and seq[0] in (1, 2) and seq[1] >= 3) else 0
        s14 = 1 if (r >= 3 and seq[0] >= 3) else 0
        s15 = sum(
            1 for i4 in range(r) for i3 in range(i4 + 1, r)
            for i2 in range(i3 + 1, r) for i1_ in range(i2 + 1, r)
            if seq[i4] == 0 and seq[i3] == 0 and seq[i2] == 0 and seq[i1_] == 0
            and all(k in (i4, i3, i2, i1_) or k > i3 for k in range(r))
        )
        return (s1, s2, s3, s4, s5, -s6, -s7, -s9, -s10, -s12, -s13, -s14, -s15, -s16)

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
            # Quick necessary check on Phi-independent coordinates (all except s5 and s16)
            s6 = sum(1 for x in seq if x in (0, 1))
            s7 = sum(1 for x in seq if x == 2)
            s9 = sum(1 for x in seq if x == 3)
            s10 = sum(1 for x in seq if x == 4)
            if (target_row[5], target_row[6], target_row[7], target_row[8]) != (-s6, -s7, -s9, -s10):
                return
            # Try several convex combinations inside the open box with sum(ts) = 1:
            # First try exact barycenter: ts_i = lo_i + lam * (hi_i - lo_i) with lam = (1 - s_lo)/(s_hi - s_lo)
            lam = fdiv(Fraction(1) - s_lo, s_hi - s_lo)
            cands = [[lo6[c] + lam * (hi6[c] - lo6[c]) for c in seq]]
            # Also try pushing (I0[:2], I0[2:], I1b) to various low/high extremes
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
                # First adjust non-(0,2) coords, then distribute equally across I0[2:], then I1b, then I0[:2]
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
                # Enforce strict ordering inside identical intervals by tiny zero-sum perturbation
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
                if eval_exact_tuple(seq, ts_ord) == target_row:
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


def invert_matrix_exact(mat_int):
    """Exact Gauss-Jordan inversion of a nonsingular d x d matrix over Q (zero ast.Div)."""
    d = len(mat_int)
    ZERO = Fraction(0)
    ONE = Fraction(1)
    aug = [[Fraction(mat_int[i][j]) for j in range(d)] + [ONE if i == j else ZERO for j in range(d)] for i in range(d)]
    for col in range(d):
        piv_row = -1
        for r in range(col, d):
            if aug[r][col] != ZERO:
                piv_row = r
                break
        require(piv_row != -1, f"singular matrix at column {col}")
        if piv_row != col:
            aug[col], aug[piv_row] = aug[piv_row], aug[col]
        piv = aug[col][col]
        aug[col] = [fdiv(v, piv) if v != ZERO else ZERO for v in aug[col]]
        for r in range(d):
            if r != col and aug[r][col] != ZERO:
                fac = aug[r][col]
                aug[r] = [aug[r][k] - fac * aug[col][k] for k in range(2 * d)]
    inv = [row[d:] for row in aug]
    # Direct exact verification M * M^{-1} = I
    for i in range(d):
        for j in range(d):
            val = sum(Fraction(mat_int[i][k]) * inv[k][j] for k in range(d))
            require(val == (ONE if i == j else ZERO), "matrix inverse check failed")
    return inv


def certify_theorem3_untied_14var_farkas(terms_t, terms_g):
    print("\n" + "=" * 78)
    print("THEOREM 3: FULL UNTIED 14-VARIABLE WU/CHEN FARKAS LP OPTIMALITY (Omega >= 3)")
    print("  (Unbinds ALL 5 coordinates c4, c5, c9, c10, c16 over 6-interval partition;")
    print("   exact rational homogeneous Farkas dual y in Q_{>=0}^m verified on C_14,")
    print("   strict sum(t_i)=1 off-wall witness verified for EVERY active row, AND")
    print("   exact 13x13 inverse enclosure proves EXACT zero gain for fixed b on H_2>0)")
    print("=" * 78)

    cases = [
        ("Twin Primes (Pascadi + FG)", "twin", 87700, 151500, 277000, 285709, terms_t, True),
        ("Twin Primes (Pure Pascadi 5/8)", "twin", 87700, 151500, 277000, 285709, terms_t, False),
        ("Binary Goldbach (233/384)", "gold", 85000, 148000, 260000, 269000, terms_g, False),
    ]

    # Classical Wu/Chen tied feasible point embedded in R^14:
    c_star = [
        Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 4), Fraction(1, 4), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
    ]

    results = {}
    for label, mode, k1_q, k2_q, tc_q, tsp_q, terms, use_fg in cases:
        k1 = Fraction(k1_q, Q)
        k2 = Fraction(k2_q, Q)
        tc = Fraction(tc_q, Q)
        tsp = Fraction(tsp_q, Q)

        # Raw corner expansion is conservative for primal sign checks; for every active row in
        # the Farkas dual certificate, find_exact_simplex_witness_for_row verifies an explicit
        # strictly interior sum(t_i)=1 rational tuple strictly off every Phi-wall.
        raw_rows, _ = build_untied_14_signatures(k1, k2, tc, tsp, min_r=3, max_r=None, hi_cut=Fraction(1))
        rows = prune_dominated_rows(raw_rows)

        # Verify classical c_star is primal feasible on ALL rough squarefree n <= x (hi_cut = 0,
        # conservative_s13=True so S13 is only credited when lo6 guarantees p1*p2*p3^2 >= x)!
        all_rows_primal, _ = build_untied_14_signatures(
            k1, k2, tc, tsp, min_r=3, max_r=None, hi_cut=Fraction(0), conservative_s13=True
        )
        max_cstar = max(sum(r[j] * c_star[j] for j in range(14)) for r in all_rows_primal)
        require(max_cstar <= 0, f"c_star infeasible on {label}: max={max_cstar}")
        require(c_star[0] + c_star[1] == 1, "c_star normalization failed")

        s10_val = terms["S10_fg"] if use_fg else terms["S10_pure"]
        b_vec = [
            Fraction(terms["S1"], S), Fraction(terms["S2"], S), Fraction(terms["S3"], S),
            Fraction(terms["S4"], S), Fraction(terms["S5"], S),
            -Fraction(terms["S6"], S), -Fraction(terms["S7"], S),
            -Fraction(terms["S9"], S), -Fraction(s10_val, S),
            -Fraction(terms["S12"], S), -Fraction(terms["S13"], S),
            -Fraction(terms["S14"], S), -Fraction(terms["S15"], S), -Fraction(terms["S16"], S),
        ]

        h1_lo, h1_hi = log_rat_bounds(Q - k1_q, k1_q)
        h2_lo, h2_hi = log_rat_bounds(Q - k2_q, k2_q)
        h6_lo, h6_hi = log_rat_bounds(Q - k1_q, 3 * k1_q)
        h7_lo, h7_hi = log_rat_bounds(3 * tc_q, Q - tc_q)
        h9_lo, h9_hi = log_rat_bounds(tsp_q * (Q - tc_q), tc_q * (Q - tsp_q))
        h10_lo, h10_hi = log_rat_bounds(Q - tsp_q, 2 * tsp_q)

        h_cons = [
            Fraction(h1_lo, S), Fraction(h2_lo, S), Fraction(0), Fraction(0), Fraction(0),
            -Fraction(h6_hi, S), -Fraction(h7_hi, S), -Fraction(h9_hi, S), -Fraction(h10_hi, S),
            Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0),
        ]
        h_up = [
            Fraction(h1_hi, S), Fraction(h2_hi, S), Fraction(0), Fraction(0), Fraction(0),
            -Fraction(h6_lo, S), -Fraction(h7_lo, S), -Fraction(h9_lo, S), -Fraction(h10_lo, S),
            Fraction(0), Fraction(0), Fraction(0), Fraction(0), Fraction(0),
        ]

        lb_star = sum(b_vec[j] * c_star[j] for j in range(14))
        hc_star = sum(h_cons[j] * c_star[j] for j in range(14))
        hu_star = sum(h_up[j] * c_star[j] for j in range(14))
        require(lb_star > 0 and hc_star > 0 and hu_star >= hc_star, "c_star values invalid")

        rho_lo = fdiv(lb_star, hu_star)
        rho_cons = fdiv(lb_star, hc_star)
        n9 = cdiv(rho_cons.numerator * 10**9, rho_cons.denominator)
        tau_hi = Fraction(n9, 10**9)
        require(tau_hi < 1, f"tau_hi >= 1 for {label}")

        # 1. Exact-Q simplex at tau_hi -> homogeneous Farkas dual y >= 0, A^T y >= b - tau_hi * h_cons
        obj_tau = [b_vec[j] - tau_hi * h_cons[j] for j in range(14)]
        opt_val, dual_y = exact_fraction_simplex_homogeneous_farkas(obj_tau, rows)
        require(opt_val == 0, f"Untied 14-var LP beat classical c_star at tau_hi={tau_hi}: opt_val={opt_val}")
        require(dual_y[0] == 0, f"Farkas dual not homogeneous: y0={dual_y[0]}")

        y_cone = dual_y[1:]
        require(len(y_cone) == len(rows), "dual_y length mismatch")
        active_idx = []
        for i, yi in enumerate(y_cone):
            require(yi >= 0, "negative Farkas multiplier")
            if yi > 0:
                active_idx.append(i)
                wit = find_exact_simplex_witness_for_row(mode, k1, k2, tc, tsp, rows[i], min_r=3)
                require(wit is not None, f"Active Farkas row {rows[i]} has no off-wall sum(t_i)=1 witness!")
        for j in range(14):
            lhs_j = sum(y_cone[i] * rows[i][j] for i in active_idx)
            require(lhs_j >= obj_tau[j], f"Farkas check failed at coord {j}: {lhs_j} < {obj_tau[j]}")

        # 2. Exact zero-gain proof for fixed certified b at the EXACT ratio r* = (b.c*)/H_2^exact(c*)!
        #    Check all 13 active rows annihilate c*, invert the 13x13 matrix A_I[:, :13]^T over Q,
        #    and enclose y = (A_I[:, :13]^T)^{-1} (b - r* h^exact)_{:13} strictly > 0 coordinatewise!
        #    Then (A_I^T y)_13 = (b - r* h^exact)_13 follows automatically from A_I c* = 0, (b - r* h^exact).c* = 0, c*_13 = 1/4 > 0!
        require(len(active_idx) == 13, f"expected 13 active rows for exact zero-gain proof, got {len(active_idx)}")
        for i in active_idx:
            require(sum(rows[i][j] * c_star[j] for j in range(14)) == 0, f"active row {i} does not annihilate c_star")
        A_I_T_13 = [[rows[active_idx[k]][j] for k in range(13)] for j in range(13)]
        W_inv = invert_matrix_exact(A_I_T_13)
        # Exact coordinatewise interval [v_lo[j], v_hi[j]] enclosing (b_j - r* h_j^exact) for r* in [rho_lo, rho_cons]:
        v_lo = []
        v_hi = []
        for j in range(13):
            # h_j^exact in [h_cons[j], h_up[j]]; r* in [rho_lo, rho_cons] (both > 0)
            prods = [rho_lo * h_cons[j], rho_lo * h_up[j], rho_cons * h_cons[j], rho_cons * h_up[j]]
            v_lo.append(b_vec[j] - max(prods))
            v_hi.append(b_vec[j] - min(prods))
        y_exact_lo = []
        for k in range(13):
            yk_lo = sum(
                (W_inv[k][j] * v_lo[j] if W_inv[k][j] >= 0 else W_inv[k][j] * v_hi[j])
                for j in range(13)
            )
            require(yk_lo > 0, f"exact zero-gain multiplier {k} not strictly positive: lo={yk_lo}")
            y_exact_lo.append(yk_lo)
        min_y_exact_lo = min(y_exact_lo)

        # 3. Direct strict sub-unity Farkas certificate at tau = 1 (with off-wall witness check on active rows)
        obj_one = [b_vec[j] - h_cons[j] for j in range(14)]
        opt_one, dual_one = exact_fraction_simplex_homogeneous_farkas(obj_one, rows)
        require(opt_one == 0 and dual_one[0] == 0, "tau=1 Farkas failed")
        y_one = dual_one[1:]
        nz_one = 0
        for i, yi in enumerate(y_one):
            require(yi >= 0, "negative tau=1 Farkas multiplier")
            if yi > 0:
                nz_one += 1
                wit = find_exact_simplex_witness_for_row(mode, k1, k2, tc, tsp, rows[i], min_r=3)
                require(wit is not None, f"Active tau=1 Farkas row {rows[i]} has no off-wall sum(t_i)=1 witness!")
        for j in range(14):
            lhs_j = sum(y_one[i] * rows[i][j] for i in range(len(rows)) if y_one[i] > 0)
            require(lhs_j >= obj_one[j], f"tau=1 Farkas failed at coord {j}")

        n9_lo = (rho_lo.numerator * 10**9) // rho_lo.denominator
        br_lo = Fraction(n9_lo, 10**9)
        nz_dual = len(active_idx)
        print(f"\n  [{label}] ({len(raw_rows)} raw -> {len(rows)} undominated rows, strict sum(lo)<1<sum(hi))")
        print(f"    Primal c_star (feasible on ALL rough sqfree n<=x, conservative S13): LB >= {frac_to_str(lb_star)}, H_2 in [{frac_to_str(hc_star)}, {frac_to_str_up(hu_star)}]")
        print(f"    Exact 9-dec supremum bracket on {{c in C_14 : H_2(c) > 0}}: [{frac_to_str(br_lo, 9)}, {frac_to_str_up(tau_hi, 9)}]")
        print(f"    Homogeneous Farkas duals verified in Q^14 (tau_hi: {nz_dual}/{nz_dual}, tau=1: {nz_one}/{nz_one} active rows off-wall witnessed)")
        print(f"    EXACT ZERO-GAIN PROOF (13x13 inverse at r*=b.c*/H_2^exact(c*)): min y_k >= {frac_to_str(min_y_exact_lo, 6)} > 0  [PASS]")
        results[label] = (br_lo, tau_hi, nz_dual, nz_one, len(rows), min_y_exact_lo)
    return results


# =============================================================================
# 7. Main Entry Point
# =============================================================================

def main():
    scale = 2
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--scale":
        scale = int(args[1])
        require(scale >= 1, "scale must be >= 1")
    elif len(args) != 0:
        raise RuntimeError("Usage: python certify_zero_p4_weighted_type2_exact_Q.py [--scale N]")

    t0_ns = time.monotonic_ns()
    print("=" * 78)
    print(f"PHASE 30 (PACKAGE #36, ROUTE B) EXACT-Q CERTIFIER  [scale={scale}]")
    print("=" * 78)

    g_lo, g_hi, eg_lo, eg_hi = compute_egamma()
    print(f"  e^gamma in [{fmt_s(eg_lo, 9)}, {fmt_s_up(eg_hi, 9)}]")
    tbl = SieveTables(eg_lo, eg_hi, M=1000, S_MAX=14, U_MAX=10)
    eng_t = LevelEngine("twin", tbl)
    eng_g = LevelEngine("gold", tbl)

    # C1 tail-split regression guard: on [193793, 198590], t3 > A_lo holds throughout (tail-ONLY cell!),
    # so dropping the t3 > A_lo tail gives 0 identically, whereas including it gives > 0.124640.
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

    # Theorem 1: 2-term pure-sign-separated zero-Omega>=4 weighted sieve
    certify_theorem1_2term_zero_p4(eng_t, eng_g, z0_q, G_sw_t, G_sw_g, scale)

    # Fresh 13-term Wu/Chen linear-sieve bounds (with S9 and S10 split separately!)
    terms_t = eng_t.compute_chen_13_terms(87700, 151500, 277000, z0_q, G_sw_t, scale)
    terms_g = eng_g.compute_chen_13_terms(85000, 148000, 260000, z0_q, G_sw_g, scale)

    # Theorem 2: 10-term pure-sign-separated zero-Omega>=4, zero-switching weighted sieve
    certify_theorem2_10term_zero_p4(terms_t, terms_g, scale)

    # Theorem 3: Full untied 14-variable homogeneous Farkas LP optimality (Omega >= 3)
    certify_theorem3_untied_14var_farkas(terms_t, terms_g)

    dt_ms = (time.monotonic_ns() - t0_ns) // 10**6
    print("\n" + "=" * 78)
    print(f"ALL PHASE 30 (PACKAGE #36) EXACT-Q CERTIFICATES PASSED  ({dt_ms} ms)")
    print("=" * 78)


if __name__ == "__main__":
    main()
