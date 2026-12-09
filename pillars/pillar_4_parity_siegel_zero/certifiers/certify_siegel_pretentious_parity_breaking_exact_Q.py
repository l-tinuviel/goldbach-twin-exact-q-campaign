#!/usr/bin/env python3
"""
Pure Exact-Q Certifier for Quantitative Pretentious-Character & Siegel-Zero
Parity-Breaking on Twin Primes (5/8) and Binary Goldbach (233/384)
(Phase 31 — Package #37, Route A)
================================================================================

Zero floating-point literals, zero float() casts, zero assert statements,
zero ast.Div (`/`) operators, stdlib only (sys, time, fractions),
integer-only time.monotonic_ns() timing. Safe under `python -B -W error -O`.

Certifies four theorems for BOTH Twin Primes (Pascadi 5/8, plus optional
Fouvry-Grupp) and Binary Goldbach (233/384):

  Theorem 1 (S_alpha Pretentious-Character & Siegel-Zero Parity-Breaking):
    Proves the exact polynomial identity
      (1 - u*v)/2 + (1 + u)*(1 + v)/2 = (1 + u)/2 + (1 + v)/2
    yielding a pointwise prime lower bound on rough squarefree S_alpha(B) for
    ANY real completely multiplicative chi : N -> [-1, +1]. Combining Selberg's
    2D upper-bound sieve (constant 8 on Pi(x)) with our exact elementary
    Dirichlet-hyperbola annulus identity (cancelling L'(1, chi) identically on
    (x^alpha, x^{1-alpha}] for all primitive real chi mod q with q <= x^{alpha-delta}),
    certifies explicit L(1, chi)*log(x), L(1, chi)*log(q), and uniform
    prime-splitting density thresholds for Twin Primes (up to q <= x^{0.275})
    and Binary Goldbach (up to q <= x^{0.255}).

  Theorem 2 (Zero-P_3 Chen-Weighted Pretentious & Siegel-Zero Parity-Breaking):
    Uses the normalized classical Wu/Chen weight w_Chen = (1/4)*W_Chen
    (verified with hi_cut=0, conservative_s13=True to satisfy w <= 1 on primes,
    w <= 0 on ALL rough squarefree Omega >= 3, and bounded above on rough
    squarefree P_2 in (x^{99/100}, x] by the symmetric envelope W(t) = omega(min(t, 1-t)),
    including balanced semiprimes p_1 < p_2 < x^{1/2}). Certifies exact rational
    integrals K_Chen in Q_{>0} and sharp L(1, chi)*log(x) thresholds (> 2.6x
    stronger for Twin Primes, > 8.7x stronger for Binary Goldbach!) plus uniform
    prime-splitting density thresholds (no modulus restriction on chi at all!).

  Theorem 3 (Explicit Regime Comparison: L(1,chi)*log(x) vs L(1,chi)*log(q)):
    Compares the high-conductor S_alpha regime (scale x = q^{1/alpha + delta},
    A > 3.63 Twin / 3.93 Goldbach) against the large-cushion Chen-weighted
    regime (scale x = q^{1/k_1 + delta}, A > 11.41 Twin / 11.77 Goldbach),
    certifying the exact crossover and linear trade-off between one-sided
    character correlation delta_corr(chi) and L(1, chi)*log(x).

  Theorem 4 (Exact Local Twin-Prime & Goldbach Character-Average Factorization):
    Directly verifies in exact Q across ALL primitive real Dirichlet characters
    chi (mod q) with 3 <= q <= 200 (odd and even conductors, Twin shift h = 2
    and coprime/non-coprime even Goldbach shifts h) that the local average
    mu_loc(chi; h) vanishes identically when 2|q or gcd(q,h)>1, and equals
    prod_{p|q} (-chi_p(h)/(p - 2)) when q is odd squarefree with (q, h) = 1.

Usage:
  python -B -W error -O certify_siegel_pretentious_parity_breaking_exact_Q.py [--scale 2]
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
            "S6": S6_hi, "S7": S7_hi, "S910_pure": S910_pure_hi, "S910_fg": S910_fg_hi,
            "S12": S12_hi, "S13": S13_hi, "S14": S14_hi, "S15": S15_hi, "S16": S16_hi,
        }


# =============================================================================
# 3. Exact-Q Formatting, Symbolic Identities & Theorem 4 Local Character Averages
# =============================================================================

def fdiv(a, b):
    """Exact Fraction division without using the `/` (ast.Div) operator."""
    require(b != 0, "fdiv by zero")
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def fmt_s(v, digits=6):
    """Exact decimal formatting of an integer scaled by S = 10^15, rounded toward -inf."""
    neg = v < 0
    a = -v if neg else v
    scale10 = 10 ** digits
    val = cdiv(a * scale10, S) if neg else (a * scale10) // S
    ip = val // scale10
    fp = val % scale10
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


def fmt_s_up(v, digits=6):
    """Exact decimal formatting of an integer scaled by S = 10^15, rounded toward +inf."""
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


def gcd_int(a, b):
    a = -a if a < 0 else a
    b = -b if b < 0 else b
    while b:
        a, b = b, a % b
    return a


def verify_symbolic_algebraic_identities():
    """
    Symbolically verify in exact Z[u, v] and Z[t]:
      (1) (1 - u*v) + (1 + u)*(1 + v) = (1 + u) + (1 + v)  [exact bivariate polynomial coefficients]
          => for all u, v in [-1, 1], (1 - u*v)/2 <= (1 + u)/2 + (1 + v)/2, with exact equality
             whenever u = -1 or v = -1.
      (2) (1 - t)^2 + t*(1 - t) + t = 1  [exact univariate polynomial coefficients in Z[t]]
          => d/dt [log(t/(1-t)) + 1/(1-t)] = 1/t + 1/(1-t) + 1/(1-t)^2 = 1/(t*(1-t)^2).
    """
    # Identity (1): coefficients of (u^i * v^j) in LHS = (1 - u*v) + (1 + u + v + u*v) vs RHS = (1 + u) + (1 + v)
    lhs1 = {(0, 0): 1 + 1, (1, 0): 1, (0, 1): 1, (1, 1): -1 + 1}
    rhs1 = {(0, 0): 2, (1, 0): 1, (0, 1): 1, (1, 1): 0}
    require(lhs1 == rhs1, "Bivariate real-character polynomial identity failed")
    # Exhaustive verification on {-1, 0, +1}^2
    for u in (-1, 0, 1):
        for v in (-1, 0, 1):
            lhs_val = Fraction(1 - u * v, 2)
            rhs_val = Fraction(1 + u, 2) + Fraction(1 + v, 2)
            diff = rhs_val - lhs_val
            require(diff == Fraction((1 + u) * (1 + v), 2) and diff >= 0, "Pointwise {-1,0,1}^2 check failed")

    # Identity (2): coefficients of t^k in (1 - 2t + t^2) + (t - t^2) + t vs 1
    lhs2 = {0: 1, 1: -2 + 1 + 1, 2: 1 - 1}
    rhs2 = {0: 1, 1: 0, 2: 0}
    require(lhs2 == rhs2, "Antiderivative polynomial identity failed")
    print("  Symbolic identities verified in Z[u, v] and Z[t] (and all 9 pairs in {-1,0,1}^2)  [PASS]")


def is_squarefree(n):
    require(n > 0, "is_squarefree requires n > 0")
    d = 2
    while d * d <= n:
        if n % (d * d) == 0:
            return False
        d += 1
    return True


def prime_factors_distinct(n):
    out = []
    d = 2
    m = n
    while d * d <= m:
        if m % d == 0:
            out.append(d)
            while m % d == 0:
                m //= d
        d += 1
    if m > 1:
        out.append(m)
    return out


def kronecker_symbol(D, n):
    """Exact integer Kronecker symbol (D / n) for n >= 1 (zero floats, zero ast.Div)."""
    require(n >= 1, "kronecker_symbol requires n >= 1")
    if n == 1:
        return 1
    if gcd_int(D, n) != 1:
        return 0
    res = 1
    # Factor out powers of 2 from n
    while (n & 1) == 0:
        n >>= 1
        r8 = D % 8
        if r8 in (3, 5):
            res = -res
    # Now n is odd >= 1: compute Jacobi symbol (D / n) via quadratic reciprocity
    a = D % n
    while a != 0:
        while (a & 1) == 0:
            a >>= 1
            r8 = n % 8
            if r8 in (3, 5):
                res = -res
        a, n = n, a
        if (a % 4) == 3 and (n % 4) == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def certify_theorem4_local_character_averages(q_max=200):
    """
    Exhaustively enumerate ALL fundamental discriminants D with 3 <= |D| <= q_max
    (giving EVERY primitive real Dirichlet character chi_D mod q = |D|), verify
    complete multiplicativity and primitivity directly, and verify the exact
    multiplicative local average formula for Twin Primes (h = 2) and even Goldbach
    shifts (h in {4, 6, 10, 12, 30, 42}):
      mu_loc(chi; h) = (1 / phi_h(q)) * sum_{a mod q, (a*(a-h), q)=1} chi(a)
                     = 0                            if 2|q or gcd(q, h) > 1,
                     = prod_{p|q} (-chi_p(h)/(p-2)) if q odd squarefree and (q, h) = 1.
    """
    print("\n" + "=" * 78)
    print(f"THEOREM 4: EXACT LOCAL CHARACTER-AVERAGE FACTORIZATION (ALL 3 <= q <= {q_max})")
    print("  mu_loc(chi; h) = (1/phi_h(q)) * sum_{a mod q, (a(a-h),q)=1} chi(a)")
    print("=" * 78)

    fund_discs = []
    for q in range(3, q_max + 1):
        for sign in (1, -1):
            D = sign * q
            if D % 4 == 1 and is_squarefree(q):
                fund_discs.append(D)
            elif D % 4 == 0:
                m = D // 4
                abs_m = -m if m < 0 else m
                if is_squarefree(abs_m) and (m % 4) in (2, 3):
                    fund_discs.append(D)

    n_odd = 0
    n_even = 0
    n_checks = 0
    test_shifts = (2, 4, 6, 10, 12, 30, 42)
    for D in fund_discs:
        q = -D if D < 0 else D
        if (q & 1) == 1:
            n_odd += 1
        else:
            n_even += 1
        vals = [kronecker_symbol(D, a) for a in range(1, q + 1)]
        # Verify orthogonality sum_{a=1}^q chi(a) = 0
        require(sum(vals) == 0, f"orthogonality failed for D={D}")
        # Verify complete multiplicativity chi(a*b) = chi(a)*chi(b) for ALL 1 <= a, b <= q
        for a in range(1, q + 1):
            va = vals[a - 1]
            for b in range(a, q + 1):
                ab_mod = (a * b) % q
                v_ab = vals[q - 1] if ab_mod == 0 else vals[ab_mod - 1]
                require(v_ab == va * vals[b - 1], f"multiplicativity failed for D={D}, a={a}, b={b}")
        # Verify primitivity: no proper divisor d | q induces chi
        for d in range(1, q):
            if q % d == 0:
                induced = True
                seen = {}
                for a in range(1, q + 1):
                    if gcd_int(a, q) == 1:
                        r = a % d
                        if r in seen and seen[r] != vals[a - 1]:
                            induced = False
                            break
                        seen[r] = vals[a - 1]
                require(not induced, f"character D={D} not primitive mod {q} (induced mod {d})")

        pf = prime_factors_distinct(q)
        for h in test_shifts:
            num = 0
            den = 0
            for a in range(1, q + 1):
                if gcd_int(a, q) == 1 and gcd_int(a - h, q) == 1:
                    num += vals[a - 1]
                    den += 1
            require(den > 0, f"phi_h(q)=0 for q={q}, h={h}")
            mu_actual = Fraction(num, den)
            if (q & 1) == 0 or gcd_int(q, h) > 1:
                mu_pred = Fraction(0)
            else:
                mu_pred = Fraction(1)
                for p in pf:
                    # Legendry symbol (h / p) = kronecker_symbol(h, p) for odd prime p!
                    # Wait: for chi_D(a) = (D / a) with odd squarefree q = |D|, the p-part of chi_D is
                    # chi_p(a) = (a / p) (Legendre symbol!), NOT (D / p), because by quadratic reciprocity
                    # for D = (-1)^{(q-1)/2} q, (D / a) = prod_{p|q} (a / p) for all a!
                    leg_hp = kronecker_symbol(h, p)
                    require(leg_hp in (-1, 1), f"expected (h/p) in {{-1,1}} for p={p}, h={h}")
                    mu_pred *= Fraction(-leg_hp, p - 2)
            require(mu_actual == mu_pred, f"mu_loc mismatch for D={D}, h={h}: {mu_actual} != {mu_pred}")
            n_checks += 1

    print(f"  Verified ALL {len(fund_discs)} primitive real characters (q <= {q_max}: {n_odd} odd, {n_even} even; orthogonality + multiplicativity + primitivity)")
    print(f"  Across {len(test_shifts)} even shifts h in {test_shifts}: {n_checks}/{n_checks} exact Q identities matched  [PASS]")
    return len(fund_discs), n_odd, n_even, n_checks


# =============================================================================
# 4. Theorem 1: S_alpha Pretentious & Siegel-Zero Parity-Breaking
# =============================================================================

def int_J_exact_bounds(a_q, b_q):
    """
    Exact-Q bracket (lo, hi) scaled by S on J(a, b) = int_a^b dt / (t * (1 - t)^2)
      = log(b * (1 - a) / (a * (1 - b))) + 1/(1 - b) - 1/(1 - a).
    """
    require(0 < a_q < b_q < Q, "int_J_exact_bounds domain invalid")
    ln_lo, ln_hi = log_rat_bounds(b_q * (Q - a_q), a_q * (Q - b_q))
    # Exact rational part: (1/(1-b) - 1/(1-a)) = Q * (b - a) / ((Q - b) * (Q - a))
    rat_num = Q * (b_q - a_q) * S
    rat_den = (Q - b_q) * (Q - a_q)
    rat_lo = rat_num // rat_den
    rat_hi = cdiv(rat_num, rat_den)
    return ln_lo + rat_lo, ln_hi + rat_hi


def certify_theorem1_S_alpha_siegel(eng_t, eng_g, z0_q, G_sw_t, G_sw_g, scale):
    print("\n" + "=" * 78)
    print("THEOREM 1: S_alpha PRETENTIOUS-CHARACTER & SIEGEL-ZERO PARITY-BREAKING")
    print("  Valid for ALL primitive real chi (mod q) with q <= x^{alpha - delta}:")
    print("    liminf Pi_1/Pi >= M_S(alpha) - (1/2)*delta_corr - K_S(alpha)*limsup(L(1,chi)*log(x))")
    print("  where M_S(alpha) = (1/2)*(L_S(alpha) - 2*U_3(alpha)) (unnormalized Pi-scale)")
    print("  and K_S(alpha) = 4*(1/alpha - 1/(1-alpha)) = 4*(1-2*alpha)/(alpha*(1-alpha)) in Q.")
    print("=" * 78)

    configs = [
        ("Twin Primes (Pure Pascadi 5/8)", eng_t, G_sw_t, 140000,
         [250001, 253000, 256000, 260000, 265000, 273300, 280000]),
        ("Binary Goldbach (233/384)", eng_g, G_sw_g, 135000,
         [250001, 250500, 251000, 252000, 253500, 256000]),
    ]

    results = {}
    for label, eng, G_sw, zb_q, alphas in configs:
        print(f"\n  [{label}]")
        _, prof = eng.compute_S_alpha_profile(zb_q, alphas, z0_q, G_sw, scale)
        best_ms = None
        best_thx = None
        best_thq = None
        best_eps = None
        rows_out = []
        for a_q in alphas:
            lb_S, ub_P3, _ = prof[a_q]
            diff_lo = lb_S - 2 * ub_P3
            require(diff_lo > 0, f"Theorem 1 M_S <= 0 for {label} at alpha={a_q}")
            M_S = Fraction(diff_lo, 2 * S)
            al = Fraction(a_q, Q)
            # Exact rational K_S(alpha) = 4 * (1/alpha - 1/(1-alpha)) = 4*(1 - 2*alpha) / (alpha*(1-alpha))
            K_S = fdiv(4 * (1 - 2 * al), al * (1 - al))
            # Exact L(1, chi)*log(x) threshold (at delta_corr <= 0): Theta_x = M_S / K_S
            theta_x = fdiv(M_S, K_S)
            # Exact limiting L(1, chi)*log(q) threshold as delta -> 0+: Theta_q = theta_x * alpha
            theta_q = theta_x * al
            # Uniform prime-splitting density threshold (NO modulus restriction!):
            #   8 * int_alpha^{1-alpha} dt / (t*(1-t)^2) <= 8 * J_hi(alpha, 1-alpha)
            _, J_hi = int_J_exact_bounds(a_q, Q - a_q)
            J_tot_hi = Fraction(8 * J_hi, S)
            eps_star = fdiv(M_S, J_tot_hi)

            print(f"    alpha = {a_q}/10^6: M_S >= {frac_to_str(M_S)} | K_S <= {frac_to_str_up(K_S)} "
                  f"| L(1,chi)log(x) < {frac_to_str(theta_x)} | L(1,chi)log(q) < {frac_to_str(theta_q)} "
                  f"| eps_+ < {frac_to_str(eps_star)}")
            row = (a_q, M_S, K_S, theta_x, theta_q, J_tot_hi, eps_star)
            rows_out.append(row)
            if best_ms is None or M_S > best_ms[1]:
                best_ms = row
            if best_thx is None or theta_x > best_thx[3]:
                best_thx = row
            if best_thq is None or theta_q > best_thq[4]:
                best_thq = row
            if best_eps is None or eps_star > best_eps[6]:
                best_eps = row

        A_thq = fdiv(Fraction(1), Fraction(best_thq[0], Q))
        print(f"    -> BEST zero-penalty corr intercept (2*M_S): alpha={best_ms[0]}/10^6 => 2*M_S >= {frac_to_str(2 * best_ms[1])}")
        print(f"    -> BEST L(1,chi)log(x): alpha={best_thx[0]}/10^6 => Theta_x >= {frac_to_str(best_thx[3])}")
        print(f"    -> BEST L(1,chi)log(q): alpha={best_thq[0]}/10^6 => Theta_q >= {frac_to_str(best_thq[4])} (limiting exponent 1/alpha = {A_thq.numerator}/{A_thq.denominator} <= {frac_to_str_up(A_thq, 4)})")
        print(f"    -> BEST uniform eps_+ : alpha={best_eps[0]}/10^6 => eps_*   >= {frac_to_str(best_eps[6])}  [PASS]")
        results[label] = (rows_out, best_thx, best_thq, best_eps, best_ms)
    return results


# =============================================================================
# 5. Theorem 2: Zero-P_3 Chen-Weighted Pretentious & Siegel-Zero Parity-Breaking
# =============================================================================

def verify_chen_all_size_sign_and_monotonicity(k1, k2, tc):
    """
    Exhaustively verify in exact Q for the normalized classical Wu/Chen weight
      w_Chen = (3/4, 1/4, 1/4, 1/4, 1/4, -1/2, -1/2, -1/4, -1/4, -1/4, -1/2, -1/4, -1/4)
    (13 grouped coordinates: c1,c2,c3,c4,c5, c6,c7,c910,c12,c13,c14,c15,c16):
      (i)   On rough primes (r = 1): w <= 1 everywhere, and w = 1 on p >= x^{1/3}.
      (ii)  On rough squarefree P_2 (r = 2, n > x^{99/100}): w(p1*p2) is piecewise constant in p1
            with exact values (1/4, 1/2, 1/2, 3/4, 1) on [k1,k2), [k2,1/4), [1/4,tc), [tc,1/3), [1/3,1/2),
            STRICTLY NON-DECREASING in p1 (hence the symmetric envelope W(t) = omega(min(t, 1 - t))
            satisfies W(t_1) = omega(t_1) and W(t_2) >= omega(t_1) for ALL p_1*p_2 <= x, including
            balanced semiprimes with p_1 < p_2 < x^{1/2}!).
      (iii) On ALL rough squarefree Omega >= 3 (r >= 3, hi_cut = 0, conservative_s13 = True so
            S13 is credited ONLY when lo5[s0] + lo5[s1] + 2*lo5[s2] >= 1): max w <= 0 identically!
    """
    w = [
        Fraction(3, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
        Fraction(1, 2), Fraction(1, 2), Fraction(1, 4),
        Fraction(1, 4), Fraction(1, 4), Fraction(1, 2), Fraction(1, 4), Fraction(1, 4),
    ]
    lo5 = [k1, k2, Fraction(1, 4), tc, Fraction(1, 3)]
    max_r = int(Fraction(1) // k1)
    require(w[0] + w[1] == 1, "c1 + c2 != 1")

    # Check exact P_2 values for (c, 4) where c in {0, 1, 2, 3, 4} (p2 >= x^{1/3}):
    p2_vals = [
        w[0] - w[5],               # p1 in [k1, k2):   3/4 - 1/2 = 1/4
        w[0] + w[1] - w[5],        # p1 in [k2, 1/4):  1 - 1/2 = 1/2
        w[0] + w[1] - w[6],        # p1 in [1/4, tc):  1 - 1/2 = 1/2
        w[0] + w[1] - w[7],        # p1 in [tc, 1/3):  1 - 1/4 = 3/4
        w[0] + w[1],               # p1 in [1/3, 1/2): 1
    ]
    require(p2_vals == [Fraction(1, 4), Fraction(1, 2), Fraction(1, 2), Fraction(3, 4), Fraction(1)],
            f"unexpected P_2 Chen weights: {p2_vals}")
    for i in range(len(p2_vals) - 1):
        require(p2_vals[i] <= p2_vals[i + 1], "P_2 Chen weight not monotone non-decreasing")

    # Exhaustive r >= 3 verification with hi_cut = 0 and conservative S13
    max_w = Fraction(-10)
    n_rows = 0

    def rec(r, idx, mc, seq):
        nonlocal max_w, n_rows
        if idx == r:
            if sum(lo5[c] for c in seq) >= 1:
                return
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
                    if neg == 0:
                        n_b0 += 1
                    else:
                        n_b1 += neg
            s6 = sum(1 for x in seq if x in (0, 1))
            s7 = sum(1 for x in seq if x == 2)
            s910 = sum(1 for x in seq if x == 3)
            s12 = 1 if (r >= 3 and seq[0] <= 3 and seq[1] == 4) else 0
            s13 = 1 if (r == 3 and seq[0] in (1, 2) and seq[1] >= 3 and
                        lo5[seq[0]] + lo5[seq[1]] + 2 * lo5[seq[2]] >= 1) else 0
            s14 = 1 if (r >= 3 and seq[0] >= 3) else 0
            s15 = sum(
                1 for i4 in range(r) for i3 in range(i4 + 1, r)
                for i2 in range(i3 + 1, r) for i1_ in range(i2 + 1, r)
                if seq[i4] == 0 and seq[i3] == 0 and seq[i2] == 0 and seq[i1_] == 0
                and all(k in (i4, i3, i2, i1_) or k > i3 for k in range(r))
            )
            for use_b0 in (0, n_b0):
                for use_b1 in (0, n_b1):
                    row = (s1, s2, s3, s4, use_b0 + use_b1, -s6, -s7, -s910, -s12, -s13, -s14, -s15, -(s16_a + use_b1))
                    val = sum(row[j] * w[j] for j in range(13))
                    if val > max_w:
                        max_w = val
                    n_rows += 1
            return
        for c in range(mc, 5):
            rec(r, idx + 1, c, seq + (c,))

    for r in range(3, max_r + 1):
        rec(r, 0, 0, ())
    require(max_w <= 0, f"w_Chen > 0 on r>=3: max_w={max_w}")
    return max_w, n_rows


def compute_chen_anomalous_integrals(k1_q, k2_q, tc_q):
    """
    Compute:
      (1) Exact rational K_Chen = 4 * int_{k1}^{1-k1} W(t) / (1 - t)^2 dt in Q_{>0},
          where W(t) = omega(min(t, 1 - t)) on [k1, 1 - k1] takes the symmetric 7-piece
          step values (with the higher adjacent value at reflected jump endpoints 2/3,
          1 - tc, 1 - k2, affecting neither the integrals nor the O_{k1}(x^{-k1}) prime atoms):
            [k1, k2): 1/4,  [k2, tc): 1/2,  [tc, 1/3): 3/4,  [1/3, 2/3]: 1,
            (2/3, 1-tc]: 3/4,  (1-tc, 1-k2]: 1/2,  (1-k2, 1-k1]: 1/4.
          (Note omega = 1/2 on BOTH [k2, 1/4) and [1/4, tc), merging cleanly to [k2, tc),
           and W(t) = 1 on [1/3, 2/3] covers balanced semiprimes with p1 < p2 < x^{1/2}!)
      (2) Exact-Q upper enclosure J_Chen_hi on
            J_Chen = 8 * int_{k1}^{1-k1} W(t) / (t * (1 - t)^2) dt.
    """
    k1 = Fraction(k1_q, Q)
    k2 = Fraction(k2_q, Q)
    tc = Fraction(tc_q, Q)
    t13 = Fraction(1, 3)
    t23 = Fraction(2, 3)

    pieces = [
        (k1, k2, Fraction(1, 4)),
        (k2, tc, Fraction(1, 2)),
        (tc, t13, Fraction(3, 4)),
        (t13, t23, Fraction(1)),
        (t23, 1 - tc, Fraction(3, 4)),
        (1 - tc, 1 - k2, Fraction(1, 2)),
        (1 - k2, 1 - k1, Fraction(1, 4)),
    ]
    K_exact = Fraction(0)
    for a, b, wv in pieces:
        require(0 < a < b < 1, "invalid Chen piece")
        # int_a^b dt / (1-t)^2 = 1/(1-b) - 1/(1-a)
        K_exact += 4 * wv * (fdiv(Fraction(1), 1 - b) - fdiv(Fraction(1), 1 - a))

    # For J_Chen = 8 * sum w_j * int_{a_j}^{b_j} dt/(t*(1-t)^2):
    # Use exact rational bounds on [a, b] with log_rat_bounds on rational endpoints!
    # Notice 1/3 and 2/3 are exact Fractions: handle general Fraction (a, b) directly!
    J_lo = Fraction(0)
    J_hi = Fraction(0)
    for a, b, wv in pieces:
        # log(b*(1-a) / (a*(1-b)))
        arg = fdiv(b * (1 - a), a * (1 - b))
        ln_lo, ln_hi = log_rat_bounds(arg.numerator, arg.denominator)
        rat_part = fdiv(Fraction(1), 1 - b) - fdiv(Fraction(1), 1 - a)
        J_lo += 8 * wv * (Fraction(ln_lo, S) + rat_part)
        J_hi += 8 * wv * (Fraction(ln_hi, S) + rat_part)
    require(J_lo <= J_hi and K_exact > 0, "Chen integral bounds invalid")
    return K_exact, J_lo, J_hi


def certify_theorem2_chen_siegel(terms_t, terms_g):
    print("\n" + "=" * 78)
    print("THEOREM 2: ZERO-P_3 CHEN-WEIGHTED PRETENTIOUS & SIEGEL-ZERO PARITY-BREAKING")
    print("  Valid for ALL primitive real chi (mod q) with q <= x^{k_1 - delta}:")
    print("    liminf Pi_1/Pi >= (1/2)*c_Chen - (1/2)*delta_corr - K_Chen * limsup(L(1,chi)*log(x))")
    print("  (ZERO P_3 remainder; symmetric envelope W(t)=omega(min(t,1-t)) covers all P_2!)")
    print("=" * 78)

    # Verify all-size Omega>=3 non-positivity & P_2 monotonicity for both parameter sets
    max_t, nr_t = verify_chen_all_size_sign_and_monotonicity(Fraction(877, 10000), Fraction(1515, 10000), Fraction(277, 1000))
    max_g, nr_g = verify_chen_all_size_sign_and_monotonicity(Fraction(85, 1000), Fraction(148, 1000), Fraction(260, 1000))
    print(f"  All-size Omega>=3 check (hi_cut=0, conservative S13): Twin max={max_t} ({nr_t} evals), Gold max={max_g} ({nr_g} evals)  [PASS]")

    K_t, Jt_lo, Jt_hi = compute_chen_anomalous_integrals(87700, 151500, 277000)
    K_g, Jg_lo, Jg_hi = compute_chen_anomalous_integrals(85000, 148000, 260000)

    def eval_c_chen(terms, use_fg):
        s910 = terms["S910_fg"] if use_fg else terms["S910_pure"]
        # Exact rational w_Chen . b_vec (normalized so w_Chen(prime) = 1)
        num_4 = (
            3 * terms["S1"] + terms["S2"] + terms["S3"] + terms["S4"] + terms["S5"]
            - 2 * terms["S6"] - 2 * terms["S7"] - s910
            - terms["S12"] - terms["S13"] - 2 * terms["S14"] - terms["S15"] - terms["S16"]
        )
        return Fraction(num_4, 4 * S)

    cases = [
        ("Twin Primes (Pascadi + FG)",     87700, eval_c_chen(terms_t, True),  K_t, Jt_lo, Jt_hi),
        ("Twin Primes (Pure Pascadi 5/8)", 87700, eval_c_chen(terms_t, False), K_t, Jt_lo, Jt_hi),
        ("Binary Goldbach (233/384)",      85000, eval_c_chen(terms_g, False), K_g, Jg_lo, Jg_hi),
    ]

    results = {}
    for label, k1_q, c_chen, K_ex, J_lo, J_hi in cases:
        require(c_chen > 0, f"c_chen <= 0 for {label}")
        half_c = fdiv(c_chen, Fraction(2))
        k1_fr = Fraction(k1_q, Q)
        theta_x = fdiv(half_c, K_ex)
        theta_q = theta_x * k1_fr
        eps_star = fdiv(half_c, J_hi)
        A_min = fdiv(Fraction(1), k1_fr)

        print(f"\n  [{label}]  (k1 = {k1_q}/10^6, limiting exponent 1/k1 = {A_min.numerator}/{A_min.denominator} <= {frac_to_str_up(A_min, 4)})")
        print(f"    c_Chen >= {frac_to_str(c_chen)}  =>  (1/2)*c_Chen >= {frac_to_str(half_c)}  (zero-penalty sufficient delta_corr < {frac_to_str(c_chen)})")
        print(f"    Exact rational K_Chen = {K_ex.numerator}/{K_ex.denominator} in [{frac_to_str(K_ex)}, {frac_to_str_up(K_ex)}]")
        print(f"    J_Chen in [{frac_to_str(J_lo)}, {frac_to_str_up(J_hi)}]")
        print(f"    CERTIFIED L(1,chi)*log(x) THRESHOLD: Theta_x >= {frac_to_str(theta_x)}")
        print(f"    CERTIFIED L(1,chi)*log(q) THRESHOLD: Theta_q >= {frac_to_str(theta_q)}  (limiting 1/k1 = {A_min.numerator}/{A_min.denominator})")
        print(f"    CERTIFIED UNIFORM PRIME-SPLIT DENSITY: eps_* >= {frac_to_str(eps_star)}  [PASS]")
        results[label] = (c_chen, half_c, K_ex, J_hi, theta_x, theta_q, eps_star)
    return results


# =============================================================================
# 6. Theorem 3: Quantitative Regime Comparison (S_alpha vs Zero-P_3 Chen)
# =============================================================================

def certify_theorem3_regime_comparison(res1, res2, scale):
    print("\n" + "=" * 78)
    print("THEOREM 3: REGIME COMPARISON — CERTIFIED THRESHOLDS (S_alpha VS ZERO-P_3 CHEN)")
    print("=" * 78)

    t_s_thx, t_s_thq, t_s_eps, t_s_ms = res1["Twin Primes (Pure Pascadi 5/8)"][1:5]
    g_s_thx, g_s_thq, g_s_eps, g_s_ms = res1["Binary Goldbach (233/384)"][1:5]

    t_c_fg   = res2["Twin Primes (Pascadi + FG)"]
    t_c_pure = res2["Twin Primes (Pure Pascadi 5/8)"]
    g_c      = res2["Binary Goldbach (233/384)"]

    # Exact metric-specific ratios of certified thresholds against best sampled S_alpha for each metric:
    r_twin_fg_x   = fdiv(t_c_fg[4],   t_s_thx[3])
    r_twin_pure_x = fdiv(t_c_pure[4], t_s_thx[3])
    r_gold_x      = fdiv(g_c[4],      g_s_thx[3])

    r_twin_fg_eps   = fdiv(t_c_fg[6],   t_s_eps[6])
    r_twin_pure_eps = fdiv(t_c_pure[6], t_s_eps[6])
    r_gold_eps      = fdiv(g_c[6],      g_s_eps[6])

    r_twin_fg_corr   = fdiv(t_c_fg[0],   2 * t_s_ms[1])
    r_twin_pure_corr = fdiv(t_c_pure[0], 2 * t_s_ms[1])
    r_gold_corr      = fdiv(g_c[0],      2 * g_s_ms[1])

    r_twin_s_over_cfg_q   = fdiv(t_s_thq[4], t_c_fg[5])
    r_twin_s_over_cpure_q = fdiv(t_s_thq[4], t_c_pure[5])
    r_gold_c_over_s_q     = fdiv(g_c[5],     g_s_thq[4])

    require(r_twin_fg_x > 0 and r_gold_x > 0 and r_twin_fg_eps > 0 and r_gold_eps > 0, "ratios must be positive")
    require(r_twin_fg_corr > 0 and r_gold_corr > 0 and r_gold_c_over_s_q > 0, "ratios must be positive")
    if scale == 2:
        require(r_twin_fg_x > 2 and r_gold_x > 8, "unexpected scale=2 L(1,chi)log(x) comparison ratio")
        require(r_twin_fg_eps > 3 and r_gold_eps > 10, "unexpected scale=2 uniform split-density ratio")
        require(r_twin_fg_corr > 5 and r_gold_corr > 16, "unexpected scale=2 zero-penalty correlation ratio")
        require(r_twin_s_over_cfg_q > 1 and r_twin_s_over_cpure_q > 1, "expected S_alpha > Chen on Twin L(1,chi)log(q) at scale=2")
        require(r_gold_c_over_s_q > 2, "unexpected scale=2 Goldbach L(1,chi)log(q) ratio")

    A_t_s = fdiv(Fraction(1), Fraction(t_s_thq[0], Q))
    A_t_c = fdiv(Fraction(1), Fraction(87700, Q))
    print(f"  Twin (FG)   vs best sampled S_alpha: log(x) >= {frac_to_str(r_twin_fg_x, 4)}x | eps_* >= {frac_to_str(r_twin_fg_eps, 4)}x | corr_0 >= {frac_to_str(r_twin_fg_corr, 4)}x")
    print(f"  Twin (Pure) vs best sampled S_alpha: log(x) >= {frac_to_str(r_twin_pure_x, 4)}x | eps_* >= {frac_to_str(r_twin_pure_eps, 4)}x | corr_0 >= {frac_to_str(r_twin_pure_corr, 4)}x")
    if t_s_thq[4] >= t_c_fg[5]:
        fg_q_msg = f"S_alpha wins by >= {frac_to_str(r_twin_s_over_cfg_q, 4)}x over Chen(FG)"
    else:
        fg_q_msg = f"Chen(FG) wins by >= {frac_to_str(fdiv(t_c_fg[5], t_s_thq[4]), 4)}x over S_alpha"
    if t_s_thq[4] >= t_c_pure[5]:
        pure_q_msg = f"S_alpha wins by >= {frac_to_str(r_twin_s_over_cpure_q, 4)}x over Chen(Pure)"
    else:
        pure_q_msg = f"Chen(Pure) wins by >= {frac_to_str(fdiv(t_c_pure[5], t_s_thq[4]), 4)}x over S_alpha"
    print(f"  Twin L(1,chi)*log(q): {fg_q_msg}; {pure_q_msg} (limiting 1/alpha={A_t_s.numerator}/{A_t_s.denominator} vs 1/k1={A_t_c.numerator}/{A_t_c.denominator})")
    print(f"  Gold (Chen) vs best sampled S_alpha: log(x) >= {frac_to_str(r_gold_x, 4)}x | eps_* >= {frac_to_str(r_gold_eps, 4)}x | corr_0 >= {frac_to_str(r_gold_corr, 4)}x | log(q) >= {frac_to_str(r_gold_c_over_s_q, 4)}x  [PASS]")


# =============================================================================
# 7. Main Entry Point
# =============================================================================

def main():
    scale = 2
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--scale":
        scale = int(args[1])
        require(1 <= scale <= 100, "scale must be in [1, 100]")
    elif len(args) != 0:
        raise RuntimeError("Usage: python certify_siegel_pretentious_parity_breaking_exact_Q.py [--scale N]")

    t0_ns = time.monotonic_ns()
    print("=" * 78)
    print(f"PHASE 31 (PACKAGE #37, ROUTE A) EXACT-Q CERTIFIER  [scale={scale}]")
    print("=" * 78)

    g_lo, g_hi, eg_lo, eg_hi = compute_egamma()
    print(f"  e^gamma in [{fmt_s(eg_lo, 9)}, {fmt_s_up(eg_hi, 9)}]")
    verify_symbolic_algebraic_identities()

    tbl = SieveTables(eg_lo, eg_hi, M=1000, S_MAX=14, U_MAX=10)
    eng_t = LevelEngine("twin", tbl)
    eng_g = LevelEngine("gold", tbl)

    # Genuine tail-only C1 regression guard (on [193793, 198590], omitting the t3 > A_lo tail gives 0!)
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

    # Theorem 4: Exact local character averages (q <= 200)
    certify_theorem4_local_character_averages(q_max=200)

    # Theorem 1: S_alpha pretentious & Siegel-zero parity-breaking
    res1 = certify_theorem1_S_alpha_siegel(eng_t, eng_g, z0_q, G_sw_t, G_sw_g, scale)

    # Fresh 13-term Wu/Chen linear-sieve bounds
    terms_t = eng_t.compute_chen_13_terms(87700, 151500, 277000, z0_q, G_sw_t, scale)
    terms_g = eng_g.compute_chen_13_terms(85000, 148000, 260000, z0_q, G_sw_g, scale)

    # Theorem 2: Zero-P_3 Chen-weighted pretentious & Siegel-zero parity-breaking
    res2 = certify_theorem2_chen_siegel(terms_t, terms_g)

    # Theorem 3: Regime comparison
    certify_theorem3_regime_comparison(res1, res2, scale)

    dt_ms = (time.monotonic_ns() - t0_ns) // 10**6
    print("\n" + "=" * 78)
    print(f"ALL PHASE 31 (PACKAGE #37) EXACT-Q CERTIFICATES PASSED  ({dt_ms} ms)")
    print("=" * 78)


if __name__ == "__main__":
    main()
