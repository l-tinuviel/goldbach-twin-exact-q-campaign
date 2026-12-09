"""
certify_uniform_polignac_chen_exact_Q.py
========================================
100% PURE EXACT-Q (zero float literals, zero float names, zero assert, zero '/' true-division,
stdlib only) interval-arithmetic certifier for:

  Theorem 1 (Uniform Polignac-Chen World Record Across ALL Even Shifts 0 < h <= x):
      liminf_{x -> infty} inf_{0 < h <= x, 2 | h} R_{1,2}(x, h) / (C(h) x / (log x)^2) >= c_Unif > 2.092422,
      and for every fixed l >= 1 and (k, l) = 1, uniformly over all even 0 < h <= x with (k + h, l) = 1,
      liminf_{x -> infty} inf_h R_{1,2}(x, h; l, k) / (C(h; l) x / (log x)^2) >= c_Unif > 2.092422.

  Theorem 2 (Uniform Rough-Semiprime Polignac Reaching alpha = 71/250 = 0.284):
      liminf_{x -> infty} inf_{0 < h <= x, 2 | h} R_{1,2}(x, h; x^alpha) / (C(h) x / (log x)^2) >= c_{CN,alpha}
      (and uniformly over all even 0 < h <= x with (k + h, l) = 1 in every progression p == k (mod l)
      with (k, l) = 1, normalized by C(h; l) x / (log x)^2),
      for alpha in {69/250, 7/25, 283/1000, 71/250}.

Built STRICTLY on 100% verbatim Lemma 3 (Mode R, curve (6.2), literal delta_comp = 10^-5) of
a2_233_384_spectral_proof.md, Lemma 2.1(3) of goldbach_233_384_bridge_proof.md (downstream
effective-level deduction eps_comp = 10*delta_comp = 10^-4), and Corollary 2.3 / Lemma 2.4 of
romanov_chi_233_384_proof.md.

Usage:
    python -B -W error -O certify_uniform_polignac_chen_exact_Q.py [grid_scale]
where grid_scale in {1, 2, 3} (default 2).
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


def fmt_ns_sec(ns):
    """Exact millisecond-resolution timing string without floats."""
    cs = ns // 10**7
    return f"{cs // 100}.{cs % 100:02d}s"


# =============================================================================
# 1. Exact-Q Elementary & Linear-Sieve / Buchstab Special Functions
# =============================================================================

def log_rat_bounds(p, q):
    """
    Rigorous exact-Q bounds (lo, hi) scaled by S on log(p / q) for integers p >= q > 0.
    Uses atanh reduction: log((1+u)/(1-u)) = 2 * sum_{k>=0} u^{2k+1}/(2k+1).
    """
    require(p >= q > 0, f"log_rat_bounds invalid: {p}, {q}")
    if p == q:
        return 0, 0
    if p > 2 * q:
        k = 0
        q_shift = q
        while p > 2 * q_shift:
            q_shift <<= 1
            k += 1
        l2_lo, l2_hi = _log_small_bounds(2, 1)
        r_lo, r_hi = _log_small_bounds(p, q_shift)
        return k * l2_lo + r_lo, k * l2_hi + r_hi
    return _log_small_bounds(p, q)


def _log_small_bounds(p, q):
    """Exact-Q bounds on log(p/q) for 1 <= p/q <= 2 (so 0 <= u = (p-q)/(p+q) <= 1/3)."""
    if p == q:
        return 0, 0
    a = p - q
    b = p + q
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
    tail_hi = cdiv(p_hi * b2, 73 * (b2 - a2))
    hi_acc += tail_hi
    ratio = P // S
    return lo_acc // ratio, cdiv(hi_acc, ratio)


def exp_bounds_pos(x_lo, x_hi):
    """Rigorous exact-Q bounds (lo, hi) scaled by S on exp(x) for 0 <= x_lo <= x_hi <= 2*S."""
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
    """
    Rigorous exact-Q Euler-Maclaurin certification of gamma and e^gamma at N = 200:
      gamma = H_N - log(N) - 1/(2N) + 1/(12 N^2) - 1/(120 N^4) + R,
      0 < R < 1/(252 N^6).
    """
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

    b1 = P // (2 * N)
    b1_hi = cdiv(P, 2 * N)
    b2_lo = P // (12 * N * N)
    b2_hi = cdiv(P, 12 * N * N)
    n4 = N * N * N * N
    b4_lo = P // (120 * n4)
    b4_hi = cdiv(P, 120 * n4)
    n6 = n4 * N * N
    rem_hi = cdiv(P, 252 * n6)

    g_lo_p = h_lo - ln_hi - b1_hi + b2_lo - b4_hi
    g_hi_p = h_hi - ln_lo - b1 + b2_hi - b4_lo + rem_hi
    g_lo = g_lo_p // ratio
    g_hi = cdiv(g_hi_p, ratio)
    eg_lo, eg_hi = exp_bounds_pos(g_lo, g_hi)
    return g_lo, g_hi, eg_lo, eg_hi


class SieveTables:
    """
    Rigorous exact-Q interval tables for linear sieve functions F(s), f(s), their
    exact antiderivatives J(s) = int_0^s (1 - f(r)) dr and K1(s) = int_1^s (F(r) - 1) dr,
    and Buchstab's function omega(u) on u in [1, U_MAX] with rigorous tail bound.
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
            require(J_lo[k + 1] <= J_hi[k + 1], f"J bracket invalid at k={k+1}")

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
            require(K_lo[k + 1] <= K_hi[k + 1], f"K bracket invalid at k={k+1}")
        self.J_lo = J_lo
        self.J_hi = J_hi
        self.K_lo = K_lo
        self.K_hi = K_hi

    def _build_omega(self):
        """
        Rigorous exact-Q upper enclosure for Buchstab's function omega(u) on u in [1, U_MAX]
        via the exact linear-sieve identity omega(u) = (F(u) + f(u)) / (2 * e^gamma) (u >= 1):
          - On [1, 2]: omega(u) = 1/u, so sup_{[k/M, (k+1)/M]} omega(u) = M / k.
          - On [2, U_MAX]: since F is strictly decreasing and f is nondecreasing on [1, inf),
            for every u in [k/M, (k+1)/M],
              omega(u) = (F(u) + f(u)) / (2 * e^gamma) <= (F_hi[k] + f_hi[k + 1]) / (2 * eg_lo).
          - For u >= U_MAX = 10: by the delay-differential maximum principle on (u*omega(u))' = omega(u - 1)
            (any local extremum u* > U_MAX satisfies omega'(u*) = 0 => omega(u*) = omega(u* - 1), and
            lim_{u->inf} omega(u) = e^{-gamma}), sup_{u >= U_MAX} omega(u) <= sup_{u in [U_MAX-1, U_MAX]} omega(u).
        """
        M = self.M
        NW = M * self.U_MAX
        require(NW <= self.N_GRID, "U_MAX exceeds S_MAX")
        om_cell_hi = [0] * NW
        for k in range(M, 2 * M):
            om_cell_hi[k] = cdiv(S * M, k)
        for k in range(2 * M, NW):
            om_cell_hi[k] = div_pos_hi(self.F_hi[k] + self.f_hi[k + 1], 2 * self.eg_lo)
            require(om_cell_hi[k] > 0, f"omega cell non-positive at k={k}")

        tail_hi = 0
        for k in range((self.U_MAX - 1) * M, NW):
            if om_cell_hi[k] > tail_hi:
                tail_hi = om_cell_hi[k]
        require(tail_hi > 0 and tail_hi < 562 * 10**12, "omega tail unexpectedly large")
        self.NW = NW
        self.om_cell_hi = om_cell_hi
        self.om_tail_hi = tail_hi

    def F_upper(self, s_num, s_den):
        """Rigorous UPPER bound on F(s_num / s_den) for s_num > 0, s_den > 0."""
        require(s_num > 0 and s_den > 0, f"F_upper invalid: {s_num}/{s_den}")
        if s_num <= 3 * s_den:
            return cdiv(2 * self.eg_hi * s_den, s_num)
        if s_num >= self.S_MAX * s_den:
            return self.F_hi[self.N_GRID]
        k = (s_num * self.M) // s_den
        return self.F_hi[k]

    def f_lower(self, s_num, s_den):
        """Rigorous LOWER bound on f(s_num / s_den) for any integer s_num, s_den > 0."""
        require(s_den > 0, "f_lower zero den")
        if s_num <= 2 * s_den:
            return 0
        if s_num <= 4 * s_den:
            ln_lo, _ = log_rat_bounds(s_num - s_den, s_den)
            return (mul_pos_lo(2 * self.eg_lo, ln_lo) * s_den) // s_num
        if s_num >= self.S_MAX * s_den:
            return self.f_lo[self.N_GRID]
        k = (s_num * self.M) // s_den
        return self.f_lo[k]

    def J_bounds(self, s_num, s_den):
        """Rigorous (J_lo, J_hi) bounds on J(s) = int_0^s (1 - f(r)) dr for s >= 0."""
        require(s_den > 0 and s_num >= 0, f"J_bounds invalid: {s_num}/{s_den}")
        if s_num == 0:
            return 0, 0
        if s_num <= 2 * s_den:
            return (s_num * S) // s_den, cdiv(s_num * S, s_den)
        if s_num >= self.S_MAX * s_den:
            extra_num = s_num - self.S_MAX * s_den
            df_hi = S - self.f_lo[self.N_GRID]
            return self.J_lo[self.N_GRID], self.J_hi[self.N_GRID] + cdiv(df_hi * extra_num, s_den)
        M = self.M
        k = (s_num * M) // s_den
        rem_num = s_num * M - k * s_den
        lo = self.J_lo[k] + ((S - self.f_hi[k + 1]) * rem_num) // (M * s_den)
        hi = self.J_hi[k] + cdiv((S - self.f_lo[k]) * rem_num, M * s_den)
        return lo, hi

    def K1_bounds(self, s_num, s_den):
        """Rigorous (K1_lo, K1_hi) bounds on K1(s) = int_1^s (F(r) - 1) dr for s >= 1."""
        require(s_den > 0 and s_num >= s_den, f"K1_bounds requires s >= 1, got {s_num}/{s_den}")
        if s_num == s_den:
            return 0, 0
        if s_num <= 3 * s_den:
            ln_lo, ln_hi = log_rat_bounds(s_num, s_den)
            s_lo = (s_num * S) // s_den
            s_hi = cdiv(s_num * S, s_den)
            lo = mul_pos_lo(2 * self.eg_lo, ln_lo) - (s_hi - S)
            hi = mul_pos_hi(2 * self.eg_hi, ln_hi) - (s_lo - S)
            return (lo if lo > 0 else 0), hi
        if s_num >= self.S_MAX * s_den:
            extra_num = s_num - self.S_MAX * s_den
            dF_hi = self.F_hi[self.N_GRID] - S
            return self.K_lo[self.N_GRID], self.K_hi[self.N_GRID] + cdiv(dF_hi * extra_num, s_den)
        M = self.M
        k = (s_num * M) // s_den
        rem_num = s_num * M - k * s_den
        lo = self.K_lo[k] + ((self.F_lo[k + 1] - S) * rem_num) // (M * s_den)
        hi = self.K_hi[k] + cdiv((self.F_hi[k] - S) * rem_num, M * s_den)
        return lo, hi

    def omega_upper_interval(self, a_num, a_den, b_num, b_den):
        """Rigorous UPPER bound on sup_{u in [a_num/a_den, b_num/b_den]} omega(u) for a >= 1."""
        require(a_den > 0 and b_den > 0 and a_num >= a_den and a_num * b_den <= b_num * a_den,
                f"omega_upper_interval invalid: [{a_num}/{a_den}, {b_num}/{b_den}]")
        if a_num >= self.U_MAX * a_den:
            return self.om_tail_hi
        k0 = (a_num * self.M) // a_den
        if k0 < self.M:
            k0 = self.M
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
# 2. Verbatim Lemma 3 (a2_233_384_spectral_proof.md) Exact-Q Goldbach Witnesses
# =============================================================================

# Explicit fixed analytic margins matching verbatim Lemma 3 (a2_233_384_spectral_proof.md):
#   delta_comp = DELTA_COMP_Q / Q = 10^-5  (taking delta_* < delta_comp/10 = 10^-6, eta = delta_*/50)
#   eps_comp   = EPS_COMP_Q / Q   = 10 * delta_comp = 10^-4
# Every Goldbach box witness theta_wit lies in [1/2, 606770/Q] subset [1/2, 233/384],
# and effective level D_eff = theta_wit - eps_comp <= 606670/Q.
DELTA_COMP_Q = 10     # delta_comp = 10^-5 (EXACT literal match to Lemma 3 of a2_233_384_spectral_proof.md!)
EPS_COMP_Q = 100      # eps_comp = 10^-4
TH_PEAK_Q = 606770    # 606770/10^6 < 233/384 = 0.606770833...
BV_Q = (Q // 2) - EPS_COMP_Q  # 499900 / 10^6 = 1/2 - eps_comp


def th_unif1_raw_q(s):
    """
    Exact floor of Q * vartheta_unif(s/Q) = Q * min((1+s/Q)/2, (96-137s/Q)/110, (121-192s/Q)/128)
    (a2_233_384_spectral_proof.md, eq. (6.2), Mode R uniform over all 0 < |a| <= 2x).
    """
    a = (Q + s) // 2
    b = (96 * Q - 137 * s) // 110
    c = (121 * Q - 192 * s) // 128
    res = a if a < b else b
    if c < res:
        res = c
    if res > TH_PEAK_Q:
        res = TH_PEAK_Q
    return res


def th_unif1_raw_box_lo(s_lo, s_hi):
    """Floored, capped integer-grid lower bound <= min_{s in [s_lo/Q, s_hi/Q]} min(vartheta_unif(s), TH_PEAK_Q/Q)."""
    v1 = th_unif1_raw_q(s_lo)
    v2 = th_unif1_raw_q(s_hi)
    return v1 if v1 < v2 else v2


def th_unif1_box_lo(s_lo, s_hi):
    """Effective level D_eff = vartheta_unif(s) - eps_comp on [s_lo/Q, s_hi/Q]."""
    return th_unif1_raw_box_lo(s_lo, s_hi) - EPS_COMP_Q


def th_unif_peel_q(w):
    """
    Exact floor of Q * min((233 - 137*w/Q)/384, (313 - 192*w/Q)/512)
    ensuring u_unif(theta) - v(theta) >= w/Q (a2_233_384_spectral_proof.md, line 434).
    """
    a = (233 * Q - 137 * w) // 384
    b = (313 * Q - 192 * w) // 512
    res = a if a < b else b
    if res > TH_PEAK_Q:
        res = TH_PEAK_Q
    return res


def th_unif_mon_raw_box_lo(a1, b1, a2, b2, u_hi, pointwise_ordered=False):
    """
    Rigorous lower bound (scaled by Q) on raw box witness theta_wit from verbatim Lemma 3
    of a2_233_384_spectral_proof.md (Mode R uniform curve (6.2)) valid for ALL ordered
    (t1, t2) in [a1/Q, b1/Q] x [a2/Q, b2/Q] and ALL c | P_N(x^{u_hi/Q}) with P^+(c) <= p2.
    """
    if a2 > 0:
        if pointwise_ordered:
            require(u_hi <= b2, f"pointwise cap exceeded: u_hi={u_hi} > b2={b2}")
        else:
            require(u_hi <= a2, f"ordering P^+(c) <= p2 violated: u_hi={u_hi} > a2={a2}")
    else:
        require(u_hi <= b2 and b2 <= a1, f"r=1 ordering violated: u_hi={u_hi}, b2={b2}, a1={a1}")
    best = Q // 2  # Case (0)
    # Case (1): S = {1}, theta <= th_gold1(t1)
    v1 = th_unif1_raw_box_lo(a1, b1)
    if b1 + 2 * b2 + 2 * DELTA_COMP_Q <= v1 and v1 > best:
        best = v1
    # Case (A) with S = {2}: requires 2*b1 + b2 <= theta - 2*delta_comp
    v2 = th_unif1_raw_box_lo(a2, b2)
    if 2 * b1 + b2 + 2 * DELTA_COMP_Q <= v2 and v2 > best:
        best = v2
    # Case (A) with S = {1, 2}: theta <= th_gold1(t1 + t2)
    v12 = th_unif1_raw_box_lo(a1 + a2, b1 + b2)
    if v12 > best:
        best = v12
    # Case (B) peeling at u_hi: theta <= th_unif_peel_q(u_hi)
    th_p = th_unif_peel_q(u_hi)
    # B(S = {1}): b1 <= 2*th - 1 - 4*delta_comp <=> th >= (1 + b1)/2 + 2*delta_comp;
    #             2*b2 <= 1 - th - 2*delta_comp <=> th <= 1 - 2*b2 - 2*delta_comp
    b1_hi = Q - 2 * b2 - 2 * DELTA_COMP_Q
    th_b1 = th_p if th_p < b1_hi else b1_hi
    if th_b1 >= cdiv(Q + b1, 2) + 2 * DELTA_COMP_Q and th_b1 > best:
        best = th_b1
    # B(S = {2}): b2 <= 2*th - 1 - 4*delta_comp; 2*b1 <= 1 - th - 2*delta_comp
    b2_hi = Q - 2 * b1 - 2 * DELTA_COMP_Q
    th_b2 = th_p if th_p < b2_hi else b2_hi
    if th_b2 >= cdiv(Q + b2, 2) + 2 * DELTA_COMP_Q and th_b2 > best:
        best = th_b2
    # B(S = empty): th >= 1/2 + 2*delta_comp; 2*b1 <= 1 - th - 2*delta_comp; b1 + 2*b2 <= 1 - th - 2*delta_comp
    b0_hi_1 = Q - 2 * b1 - 2 * DELTA_COMP_Q
    b0_hi_2 = Q - b1 - 2 * b2 - 2 * DELTA_COMP_Q
    th_b0 = th_p
    if b0_hi_1 < th_b0:
        th_b0 = b0_hi_1
    if b0_hi_2 < th_b0:
        th_b0 = b0_hi_2
    if th_b0 >= (Q // 2) + 2 * DELTA_COMP_Q and th_b0 > best:
        best = th_b0
    if best > TH_PEAK_Q:
        best = TH_PEAK_Q
    return best


def th_unif_mon_box_lo(a1, b1, a2, b2, u_hi, pointwise_ordered=False):
    """Effective level D_eff = theta_wit - eps_comp for monotone Mode R Lemma 3."""
    return th_unif_mon_raw_box_lo(a1, b1, a2, b2, u_hi, pointwise_ordered=pointwise_ordered) - EPS_COMP_Q


def th_unif3_box_lo(a1, b1, a2, b2, a3, b3):
    """
    Rigorous effective level D_eff = theta_wit - eps_comp from verbatim Lemma 3 (k = 3)
    of a2_233_384_spectral_proof.md on ordered (t1, t2, t3) in [a1,b1] x [a2,b2] x [a3,b3].
    """
    best = Q // 2
    # Case (1): S = {1}
    v1 = th_unif1_raw_box_lo(a1, b1)
    if b1 + 2 * b2 + 2 * DELTA_COMP_Q <= v1 and b1 + b2 + 2 * b3 + 2 * DELTA_COMP_Q <= v1 and v1 > best:
        best = v1
    # Case (A) S = {2}:
    v2 = th_unif1_raw_box_lo(a2, b2)
    if 2 * b1 + b2 + 2 * DELTA_COMP_Q <= v2 and b1 + b2 + 2 * b3 + 2 * DELTA_COMP_Q <= v2 and v2 > best:
        best = v2
    # Case (A) S = {1, 2}:
    v12 = th_unif1_raw_box_lo(a1 + a2, b1 + b2)
    if b1 + b2 + 2 * b3 + 2 * DELTA_COMP_Q <= v12 and v12 > best:
        best = v12
    # Case (A) S = {1, 2, 3}:
    v123 = th_unif1_raw_box_lo(a1 + a2 + a3, b1 + b2 + b3)
    if v123 > best:
        best = v123
    # Case (A) S = {1, 3}: remaining o_1 = 2 requires b1 + b3 + 2*b2 <= theta - 2*delta_comp
    v13 = th_unif1_raw_box_lo(a1 + a3, b1 + b3)
    if b1 + 2 * b2 + b3 + 2 * DELTA_COMP_Q <= v13 and v13 > best:
        best = v13
    # Case (A) S = {2, 3}: remaining o_1 = 1 requires b2 + b3 + 2*b1 <= theta - 2*delta_comp
    v23 = th_unif1_raw_box_lo(a2 + a3, b2 + b3)
    if 2 * b1 + b2 + b3 + 2 * DELTA_COMP_Q <= v23 and v23 > best:
        best = v23
    # Case (B) peeling at k = 3 (alpha_3 <= b3/Q):
    th_p = th_unif_peel_q(b3)
    # B(S = {1})
    b1_hi = Q - 2 * b2 - 2 * DELTA_COMP_Q
    th_b1 = th_p if th_p < b1_hi else b1_hi
    if th_b1 >= cdiv(Q + b1, 2) + 2 * DELTA_COMP_Q and th_b1 > best:
        best = th_b1
    # B(S = {2})
    b2_hi = Q - 2 * b1 - 2 * DELTA_COMP_Q
    th_b2 = th_p if th_p < b2_hi else b2_hi
    if th_b2 >= cdiv(Q + b2, 2) + 2 * DELTA_COMP_Q and th_b2 > best:
        best = th_b2
    # B(S = empty)
    b0_hi_1 = Q - 2 * b1 - 2 * DELTA_COMP_Q
    b0_hi_2 = Q - b1 - 2 * b2 - 2 * DELTA_COMP_Q
    th_b0 = th_p
    if b0_hi_1 < th_b0:
        th_b0 = b0_hi_1
    if b0_hi_2 < th_b0:
        th_b0 = b0_hi_2
    if th_b0 >= (Q // 2) + 2 * DELTA_COMP_Q and th_b0 > best:
        best = th_b0
    if best > TH_PEAK_Q:
        best = TH_PEAK_Q
    return best - EPS_COMP_Q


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
    """Exact integer grid concentrating resolution on [0.045, z] while partitioning [z0, 0.045]."""
    require(z0_q < z_q and n >= 2, "make_sieve_grid invalid")
    mid_q = 45000
    if z0_q < mid_q < z_q:
        p1 = make_grid(z0_q, mid_q, max(6, n // 8))
        p2 = make_grid(mid_q, z_q, n)
        return p1[:-1] + p2
    return make_grid(z0_q, z_q, n)


# =============================================================================
# 3. Exact-Q Integral Engines (Closed-Form Inner t3 via J / K1 + Triangle/Simplex)
# =============================================================================

def z0_bv_error_s(tbl, z_q, z0_q, is_2step=False):
    """
    Rigorous upper bound (scaled by S) on the 0D+1D+2D finite-z0 deviation from 1
    in 3-step (or 2-step) Buchstab using ONLY Bombieri-Vinogradov level BV_Q = 1/2 - eps_comp.
    """
    delta_F = tbl.F_hi[tbl.N_GRID] - S
    delta_f = S - tbl.f_lo[tbl.N_GRID]
    delta = delta_F if delta_F > delta_f else delta_f
    require(delta >= 0, "delta negative")
    _, log_hi = log_rat_bounds(z_q, z0_q)
    if is_2step:
        fac_hi = S + log_hi
    else:
        l2_hi = mul_pos_hi(log_hi, log_hi)
        fac_hi = S + log_hi + cdiv(l2_hi, 2)
    prod = mul_pos_hi(delta, fac_hi)
    return cdiv(prod * Q, z0_q)


def integrate_t3_one_minus_f_hi(tbl, a1, b1, a2, b2, z0_q, n3, t3_cap_q=None):
    """Rigorous UPPER bound (scaled by S) on int_{z0}^{cap} (1 - f(s)) / t3^2 dt3."""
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
            th_cand = th_unif3_box_lo(a1, b1, a2, b2, a3, b3)
            if (2 * b1 + 2 * DELTA_COMP_Q <= th_cand and
                b1 + 2 * b2 + 2 * DELTA_COMP_Q <= th_cand and
                b1 + b2 + 2 * b3 + 2 * DELTA_COMP_Q <= th_cand):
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
    """Exact upper bound on int_{a2}^{b2} (dt2/t2) int_{a2}^{t2} (dt3/t3^2)."""
    _, l_hi = log_rat_bounds(b2, a2)
    t1 = cdiv(l_hi * Q, a2)
    t2 = ((b2 - a2) * Q * S) // (a2 * b2)
    res = t1 - t2
    return res if res > 0 else 0


def ub3_cell_max_minus_1(tbl, a1, b1, a2, b2, a3, b3, G_sw_hi):
    """Rigorous UPPER bound (scaled by S) on sup_{box} (ub3(t1, t2, t3) - 1) >= 0."""
    u_lo_num = Q - b1 - b2 - b3
    u_hi_num = Q - a1 - a2 - a3
    if u_hi_num < a3:
        sw_val = 0
    else:
        om_hi = S if u_lo_num < b3 else tbl.omega_upper_interval(u_lo_num, b3, u_hi_num, a3)
        g_om = mul_pos_hi(G_sw_hi, om_hi)
        sw_val = 0 if g_om <= S else (g_om - S)
    th_cand = th_unif3_box_lo(a1, b1, a2, b2, a3, b3)
    if (2 * b1 + 2 * DELTA_COMP_Q <= th_cand and
        b1 + 2 * b2 + 2 * DELTA_COMP_Q <= th_cand and
        b1 + b2 + 2 * b3 + 2 * DELTA_COMP_Q <= th_cand):
        th_eff = th_cand if th_cand > BV_Q else BV_Q
    else:
        th_eff = BV_Q
    lin_val = None
    if th_eff >= b1 + b2 + 2 * b3:
        f_hi = tbl.F_upper(th_eff - b1 - b2 - b3, b3)
        lin_val = 0 if f_hi <= S else (f_hi - S)
    return lin_val if (lin_val is not None and lin_val < sw_val) else sw_val


def integrate_t3_ub3_minus_1_cap_hi(tbl, a1, b1, a2, b2, z0_q, t3_cap_q, n3, G_sw_hi):
    """Rigorous UPPER bound (scaled by S) on int_{z0}^{t3_cap} (ub3 - 1) / t3^2 dt3."""
    if t3_cap_q <= z0_q:
        return 0
    rem_bv = BV_Q - b1 - b2
    t3_cut = rem_bv // 15 if rem_bv > 15 * z0_q else z0_q
    if t3_cut > t3_cap_q:
        t3_cut = t3_cap_q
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
                om_hi = S if u_lo_num < b3 else tbl.omega_upper_interval(u_lo_num, b3, u_hi_num, a3)
                g_om_hi = mul_pos_hi(G_sw_hi, om_hi)
                sw_cell = 0 if g_om_hi <= S else cdiv((g_om_hi - S) * (b3 - a3) * Q, a3 * b3)

            th_cand = th_unif3_box_lo(a1, b1, a2, b2, a3, b3)
            if (2 * b1 + 2 * DELTA_COMP_Q <= th_cand and
                b1 + 2 * b2 + 2 * DELTA_COMP_Q <= th_cand and
                b1 + b2 + 2 * b3 + 2 * DELTA_COMP_Q <= th_cand):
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


def integrate_t2_t3_ub3_cell_hi(tbl, a1, b1, a2, b2, z0_q, n3, G_sw_hi, is_diag_t1_t2=False):
    _, l2_hi = log_rat_bounds(b2, a2)
    rect_inner = integrate_t3_ub3_minus_1_cap_hi(tbl, a1, b1, a2, b2, z0_q, a2, n3, G_sw_hi)
    diag_max = ub3_cell_max_minus_1(tbl, a1, b1, a2, b2, a2, b2, G_sw_hi)
    if not is_diag_t1_t2:
        return mul_pos_hi(rect_inner, l2_hi) + mul_pos_hi(diag_max, tri_t2_t3_weight_hi(a2, b2))
    else:
        w_rect = cdiv(mul_pos_hi(l2_hi, l2_hi), 2)
        l3_hi = mul_pos_hi(mul_pos_hi(l2_hi, l2_hi), l2_hi)
        w_simp = cdiv(l3_hi * Q, 6 * a2)
        return mul_pos_hi(rect_inner, w_rect) + mul_pos_hi(diag_max, w_simp)


def integrate_t2_t3_one_minus_f_cell_hi(tbl, a1, b1, a2, b2, z0_q, n3, is_diag_t1_t2=False):
    _, l2_hi = log_rat_bounds(b2, a2)
    rect_inner = integrate_t3_one_minus_f_hi(tbl, a1, b1, a2, b2, z0_q, n3, t3_cap_q=a2)
    th_cand = th_unif3_box_lo(a1, b1, a2, b2, a2, b2)
    if (2 * b1 + 2 * DELTA_COMP_Q <= th_cand and
        b1 + 2 * b2 + 2 * DELTA_COMP_Q <= th_cand and
        b1 + b2 + 2 * b2 + 2 * DELTA_COMP_Q <= th_cand):
        th_lo = th_cand if th_cand > BV_Q else BV_Q
    else:
        th_lo = BV_Q
    rem = th_lo - b1 - b2 - b2
    diag_max = S if rem <= 2 * b2 else (S - tbl.f_lower(rem, b2))
    if not is_diag_t1_t2:
        return mul_pos_hi(rect_inner, l2_hi) + mul_pos_hi(diag_max, tri_t2_t3_weight_hi(a2, b2))
    else:
        w_rect = cdiv(mul_pos_hi(l2_hi, l2_hi), 2)
        l3_hi = mul_pos_hi(mul_pos_hi(l2_hi, l2_hi), l2_hi)
        w_simp = cdiv(l3_hi * Q, 6 * a2)
        return mul_pos_hi(rect_inner, w_rect) + mul_pos_hi(diag_max, w_simp)


def compute_G_sw_upper(tbl, z_sw_q, z0_q, n12, n3):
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
    """Rigorous LOWER bound (scaled by S) on S(A; N^z) / Pi_N(N)."""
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
# 4. Theorem 1 (Goldbach Chen 13-Term [Wu/Li 16-Indexed] Weight-4 Sieve)
# =============================================================================

def pair_lb_s(tbl, a1, b1, a2, b2, k1_q, z0_q, n3, G_sw_hi):
    """Max of 0-step and 1-step lower bound for S(A_{p1 p2}; k1) * e^gamma / Pi_N(N)."""
    th0 = th_unif_mon_box_lo(a1, b1, a2, b2, k1_q)
    v0 = 0
    if 2 * b1 + 2 * DELTA_COMP_Q <= th0 and b1 + 2 * b2 + 2 * DELTA_COMP_Q <= th0:
        rem0 = th0 - b1 - b2
        if rem0 > 2 * k1_q:
            v0 = (tbl.f_lower(rem0, k1_q) * Q) // k1_q
    df0 = S - tbl.f_lo[tbl.N_GRID]
    err0 = cdiv(df0 * Q, z0_q)
    int_hi = integrate_t3_ub3_minus_1_cap_hi(tbl, a1, b1, a2, b2, z0_q, k1_q, n3, G_sw_hi)
    v1 = (Q * S) // k1_q - err0 - int_hi
    return v1 if v1 > v0 else v0


def compute_S3_lower(tbl, k1_q, k2_q, z0_q, n12, n3, G_sw_hi):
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
            w_lo = (mul_pos_lo(l1_lo, l1_lo) // 2) if j == i else mul_pos_lo(l1_lo, log_lo[j])
            tot += mul_pos_lo(val_lo, w_lo)
    return div_pos_lo(tot, tbl.eg_hi)


def compute_S4_lower(tbl, k1_q, k2_q, tmid_q, z0_q, n12, n3, G_sw_hi):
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
            tot += mul_pos_lo(val_lo, mul_pos_lo(l1_lo, log2_lo[j]))
    return div_pos_lo(tot, tbl.eg_hi)


def phi_cell_status_unif(a2, b2, a1, b1, k1_q):
    """
    Exact linear Mode R indicator on t1 in [1/4, tc]:
      Phi_unif(t2, t1) := 1(247*t1 + 110*t2 < 96 - 220*k1)
    (which equals vartheta_unif(t1) - t1 - t2 > 2*k1 since vartheta_unif(t1) = (96 - 137*t1)/110!).
    Returns:
      2 if ENTIRE cell satisfies 247*b1 + 110*b2 < 96*Q - 220*k1_q (safe for S5' LOWER bound!)
      1 if cell INTERSECTS 247*a1 + 110*a2 < 96*Q - 220*k1_q (must include in S16' UPPER bound!)
      0 otherwise.
    """
    rhs = 96 * Q - 220 * k1_q
    if 247 * b1 + 110 * b2 < rhs:
        return 2
    if 247 * a1 + 110 * a2 < rhs:
        return 1
    return 0


def compute_S5_lower(tbl, k1_q, k2_q, tmid_q, tc_q, n5):
    pts1 = make_grid(tmid_q, tc_q, n5)
    pts2 = make_grid(k1_q, k2_q, n5)
    log1_lo = [log_rat_bounds(pts1[i + 1], pts1[i])[0] for i in range(len(pts1) - 1)]
    log2_lo = [log_rat_bounds(pts2[j + 1], pts2[j])[0] for j in range(len(pts2) - 1)]
    tot = 0
    for i in range(len(pts1) - 1):
        a1, b1 = pts1[i], pts1[i + 1]
        th_lo = th_unif1_box_lo(a1, b1)
        l1_lo = log1_lo[i]
        for j in range(len(pts2) - 1):
            a2, b2 = pts2[j], pts2[j + 1]
            if phi_cell_status_unif(a2, b2, a1, b1, k1_q) != 2:
                continue
            if not (2 * b1 + 2 * DELTA_COMP_Q <= th_lo and b1 + 2 * b2 + 2 * DELTA_COMP_Q <= th_lo):
                continue
            rem = th_lo - b1 - b2
            if rem <= 2 * k1_q:
                continue
            fl = tbl.f_lower(rem, k1_q)
            val_lo = (fl * Q) // k1_q
            tot += mul_pos_lo(val_lo, mul_pos_lo(l1_lo, log2_lo[j]))
    return div_pos_lo(tot, tbl.eg_hi)


def compute_S6_upper(tbl, k1_q, tmid_q, z0_q, n1, n2, n3, G_sw_hi):
    pts1 = make_grid(k1_q, tmid_q, n1)
    pts2 = make_sieve_grid(z0_q, k1_q, n2)
    err2 = z0_bv_error_s(tbl, k1_q, z0_q, is_2step=True)
    tot = 0
    for i in range(len(pts1) - 1):
        a1, b1 = pts1[i], pts1[i + 1]
        _, l1_hi = log_rat_bounds(b1, a1)
        th0 = th_unif_mon_box_lo(a1, b1, 0, k1_q, k1_q)
        v0 = None
        if 2 * b1 + 2 * DELTA_COMP_Q <= th0 and th0 >= b1 + k1_q:
            v0 = cdiv(tbl.F_upper(th0 - b1, k1_q) * Q, k1_q)
        acc2 = 0
        for j in range(len(pts2) - 1):
            a2, b2 = pts2[j], pts2[j + 1]
            acc2 += integrate_t2_t3_ub3_cell_hi(tbl, a1, b1, a2, b2, z0_q, n3, G_sw_hi, is_diag_t1_t2=False)
        v2 = cdiv(Q * S, k1_q) + err2 + acc2
        best = v0 if (v0 is not None and v0 < v2) else v2
        tot += mul_pos_hi(best, l1_hi)
    return div_pos_hi(tot, tbl.eg_lo)


def compute_S7_S910_upper(tbl, k1_q, tmid_q, tc_q, tsplit_q, t13_q, n_seg):
    """
    Rigorous UPPER bounds on S7' [tmid, tc] and S_{9,10}' [tc, 1/3) using 100% verbatim Lemma 3:
      - on [tmid, tsplit]: th_unif1_box_lo (verified 2*b + 2*DELTA_COMP_Q <= th_lo strictly!)
      - on [tsplit, 1/3): classical Bombieri-Vinogradov level BV_Q = 1/2 - eps_comp.
    """
    def int_single_p_ub(a_q, b_q, use_unif, n):
        pts = make_grid(a_q, b_q, n)
        tot = 0
        for i in range(len(pts) - 1):
            a1, b1 = pts[i], pts[i + 1]
            _, l1_hi = log_rat_bounds(b1, a1)
            if use_unif:
                th_lo = th_unif1_box_lo(a1, b1)
                require(2 * b1 + 2 * DELTA_COMP_Q <= th_lo, f"2*b1 well-factorable failed on [{a1},{b1}]")
            else:
                th_lo = BV_Q
            require(th_lo >= b1 + k1_q, f"s < 1 on [{a1},{b1}]")
            f_hi = tbl.F_upper(th_lo - b1, k1_q)
            val_hi = cdiv(f_hi * Q, k1_q)
            tot += mul_pos_hi(val_hi, l1_hi)
        return div_pos_hi(tot, tbl.eg_lo)

    S7 = int_single_p_ub(tmid_q, tc_q, True, n_seg)
    S_tc_sp = int_single_p_ub(tc_q, tsplit_q, True, n_seg)
    S_sp_13 = int_single_p_ub(tsplit_q, t13_q, False, 2 * n_seg)
    return S7, S_tc_sp + S_sp_13


def compute_switched_1D_upper(tbl, G_sw_hi, a_q, b_q, p2_lo_mode, n):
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
    C_sw_hi = div_pos_hi(G_sw_hi, tbl.eg_lo)
    return mul_pos_hi(C_sw_hi, tot)


def compute_S15_upper(tbl, k1_q, k2_q, G_sw_hi, m):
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
                th_lo = th_unif3_box_lo(a1, b1, a2, b2, a3, b3)
                for i4 in range(i3 + 1):
                    a4, b4 = pts[i4], pts[i4 + 1]
                    l4 = log_hi[i4]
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

                    u_lo_num = Q - b1 - b2 - b3 - b4
                    u_hi_num = Q - a1 - a2 - a3 - a4
                    if u_hi_num < a3:
                        sw_b = 0
                    else:
                        om_hi = S if u_lo_num < b3 else tbl.omega_upper_interval(u_lo_num, b3, u_hi_num, a3)
                        sw_b = cdiv(mul_pos_hi(C_sw_hi, om_hi) * Q, a3)

                    lin_b = None
                    if (2 * b1 + 2 * DELTA_COMP_Q <= th_lo and
                        b1 + 2 * b2 + 2 * DELTA_COMP_Q <= th_lo and
                        b1 + b2 + 2 * b3 + 2 * DELTA_COMP_Q <= th_lo and
                        b1 + b2 + b3 + 2 * b4 + 2 * DELTA_COMP_Q <= th_lo):
                        rem = th_lo - b1 - b2 - b3 - b4
                        f_hi = tbl.F_upper(rem, b4)
                        lin_b = cdiv(div_pos_hi(f_hi, tbl.eg_lo) * Q, a4)

                    val_hi = lin_b if (lin_b is not None and lin_b < sw_b) else sw_b
                    tot += mul_pos_hi(val_hi, w_hi)
    return tot


def compute_S16_upper(tbl, k1_q, k2_q, tmid_q, tc_q, G_sw_hi, m, m4):
    pts = make_grid(k1_q, k2_q, m)
    log_hi = [log_rat_bounds(pts[i + 1], pts[i])[1] for i in range(m)]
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
            if check_phi and phi_cell_status_unif(a3, b3, a4, b4, k1_q) == 0:
                continue
            l3 = log_hi[i3]
            for i2 in range(i3 + 1):
                a2, b2 = pts[i2], pts[i2 + 1]
                l2 = log_hi[i2]
                th_lo = th_unif3_box_lo(a4, b4, a3, b3, a2, b2)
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

                    u_lo_num = Q - b1 - b2 - b3 - b4
                    u_hi_num = Q - a1 - a2 - a3 - a4
                    if u_hi_num < a2:
                        sw_b = 0
                    else:
                        om_hi = S if u_lo_num < b2 else tbl.omega_upper_interval(u_lo_num, b2, u_hi_num, a2)
                        sw_b = cdiv(mul_pos_hi(C_sw_hi, om_hi) * Q, a2)

                    lin_b = None
                    if (2 * b4 + 2 * DELTA_COMP_Q <= th_lo and
                        b4 + 2 * b3 + 2 * DELTA_COMP_Q <= th_lo and
                        b4 + b3 + 2 * b2 + 2 * DELTA_COMP_Q <= th_lo and
                        b4 + b3 + b2 + 2 * b1 + 2 * DELTA_COMP_Q <= th_lo):
                        rem = th_lo - b4 - b3 - b2 - b1
                        f_hi = tbl.F_upper(rem, b1)
                        lin_b = cdiv(div_pos_hi(f_hi, tbl.eg_lo) * Q, a1)

                    val_hi = lin_b if (lin_b is not None and lin_b < sw_b) else sw_b
                    tot += mul_pos_hi(val_hi, w_hi)
    return tot


# =============================================================================
# 5. Theorem 2 (Rough-Semiprime Goldbach Breaking alpha = 2/7)
# =============================================================================

def S_p_cell_integral_unif(tbl, a1, b1, z0_q, G_sw_hi, n2, n3, nq):
    """
    Rigorous UPPER bound (scaled by S) on int_{a1}^{b1} S(B_{h,p}; p) / Pi_h(x)
    taking the minimum of:
      (1) Uniform Mode R Chen switching: C_sw * omega_hi * (1/a1 - 1/b1)
      (2) Exact closed-form finite-eps_comp 0-step linear sieve for the continuous Mode R curve
          vartheta_unif(t) - eps_comp (valid via verbatim Lemma 3 real witnesses on fine mesh
          intervals; s in (1, 3] everywhere on [0.143, 0.2688] so F(s) = 2*e^gamma/s):
            - [143000, 213541]: th_eff = (1 - 2*eps + t)/2  (<= 233/384 - eps everywhere)
            - [213541, 213542]: exact rational split at peak t_peak = 41/192 in (213541/Q, 213542/Q)
            - [213542, 268800]: th_eff = (96 - 110*eps - 137*t)/110
      (3) Hybrid 1-step-to-z1 + 2-step Buchstab down to z0 (for b1 <= 258000/Q)!
    """
    C_sw_hi = div_pos_hi(G_sw_hi, tbl.eg_lo)
    om_hi = tbl.omega_upper_interval(Q - b1, b1, Q - a1, a1)
    inv_diff_hi = cdiv((b1 - a1) * Q * S, a1 * b1)
    best = mul_pos_hi(mul_pos_hi(C_sw_hi, om_hi), inv_diff_hi)

    # (2) Exact closed-form 0-step linear sieve for the continuous real Mode R curve (s in (1, 3])
    th_check = th_unif1_box_lo(a1, b1)
    if 2 * b1 + 2 * DELTA_COMP_Q <= th_check:
        if a1 >= 143000 and b1 <= 213541:
            # 213541/Q < 41/192: th_eff(t) - t = (1 - 2*eps - t)/2
            Qe = Q - 2 * EPS_COMP_Q
            _, ln_hi = log_rat_bounds(b1 * (Qe - a1), a1 * (Qe - b1))
            lin0 = cdiv(4 * Q * ln_hi, Qe)
            if lin0 < best:
                best = lin0
        elif a1 == 213541 and b1 == 213542:
            # Exact rational split at peak t_peak = 41/192 in (213541/Q, 213542/Q):
            #   Left  [213541/Q, 41/192]  on (1 + t)/2 - eps
            #   Right [41/192, 213542/Q]  on (96 - 137*t)/110 - eps
            Qe = Q - 2 * EPS_COMP_Q
            a_l, b_l = 192 * a1, 41 * Q
            _, ln_l_hi = log_rat_bounds(b_l * (192 * Qe - a_l), a_l * (192 * Qe - b_l))
            lin_l = cdiv(4 * Q * ln_l_hi, Qe)
            A96 = 96 * Q - 110 * EPS_COMP_Q
            a_r, b_r = 41 * Q, 192 * b1
            _, ln_r_hi = log_rat_bounds(b_r * (192 * A96 - 247 * a_r), a_r * (192 * A96 - 247 * b_r))
            lin_r = cdiv(220 * Q * ln_r_hi, A96)
            lin0 = lin_l + lin_r
            if lin0 < best:
                best = lin0
        elif a1 >= 213542 and b1 <= 268800:
            # 213542/Q > 41/192: th_eff(t) - t = (96 - 110*eps - 247*t)/110
            A96 = 96 * Q - 110 * EPS_COMP_Q
            _, ln_hi = log_rat_bounds(b1 * (A96 - 247 * a1), a1 * (A96 - 247 * b1))
            lin0 = cdiv(220 * Q * ln_hi, A96)
            if lin0 < best:
                best = lin0

    # (3) Hybrid 1-step-to-z1 + 2-step Buchstab (for b1 <= 258000)
    if b1 <= 258000:
        _, l1_hi = log_rat_bounds(b1, a1)
        cand_z1 = [115000, 125000, 130000, 135000, 140000, 145000, 150000, 155000, 160000]
        if a1 <= 165000:
            cand_z1.append(a1)
        for z1_q in cand_z1:
            if z1_q > a1 or z1_q <= z0_q or b1 + z1_q > 450000:
                continue
            th_c = th_unif_mon_box_lo(a1, b1, z1_q, z1_q, z1_q)
            if 2 * b1 + 2 * DELTA_COMP_Q > th_c or b1 + 2 * z1_q + 2 * DELTA_COMP_Q > th_c:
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
                    thq = th_unif_mon_box_lo(a1, b1, aq, bq, bq, pointwise_ordered=True)
                    if 2 * b1 + 2 * DELTA_COMP_Q <= thq and b1 + 2 * bq + 2 * DELTA_COMP_Q <= thq:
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


def compute_rough_semiprime_unif(tbl, zb_q, alphas_q, z0_q, G_sw_hi, scale):
    """Exact-Q lower bounds for D_{1,2}(N; N^alpha) / Pi_N(N) (multiply by 2 for C(N)N/(log N)^2)."""
    S_zb_lo = compute_S_lower(tbl, zb_q, z0_q, 80 * scale, 20 * scale, G_sw_hi)
    breaks = sorted(set([zb_q, 200000, 213541, 213542, 250000, 258000, 268800] + list(alphas_q)))
    cum_sub = {zb_q: 0}
    running = 0
    for idx in range(len(breaks) - 1):
        sa, sb = breaks[idx], breaks[idx + 1]
        if sb - sa <= 5:
            n_sub, n2_sub, n3_sub, nq_sub = 1, 2, 2, 2
        elif sb <= 200000:
            n_sub = 32 * scale
            n2_sub, n3_sub, nq_sub = 24 * scale, 12 * scale, 20 * scale
        elif sb <= 250000:
            n_sub = 16 * scale
            n2_sub, n3_sub, nq_sub = 12 * scale, 7 * scale, 12 * scale
        else:
            n_sub = max(12, (160 * scale * (sb - sa)) // 40000 + 8)
            n2_sub, n3_sub, nq_sub = 8 * scale, 5 * scale, 8 * scale
        pts = make_grid(sa, sb, n_sub)
        for k in range(len(pts) - 1):
            a1, b1 = pts[k], pts[k + 1]
            running += S_p_cell_integral_unif(tbl, a1, b1, z0_q, G_sw_hi, n2_sub, n3_sub, nq_sub)
        cum_sub[sb] = running

    results = {}
    t13_q = cdiv(Q, 3)
    for a_q in alphas_q:
        sub_hi = cum_sub[a_q]
        sw_hi = compute_switched_1D_upper(tbl, G_sw_hi, a_q, t13_q, "t", 200 * scale)
        results[a_q] = (S_zb_lo, sub_hi, sw_hi, S_zb_lo - sub_hi - sw_hi)
    return S_zb_lo, results


# =============================================================================
# 6. Exhaustive Exact-Z Verification of Combinatorial Sieve Lemmas
# =============================================================================

def verify_combinatorial_lemmas_exact_Z(k1_frac, k2_frac, tc_frac, zb_frac):
    require(Fraction(0) < k1_frac < k2_frac <= Fraction(1, 4) < tc_frac <= Fraction(2, 7) < Fraction(1, 3),
            "parameter ordering invalid")
    require(k2_frac + tc_frac > Fraction(1, 3), "k2 + tc > 1/3 required")
    trunc_lo = Fraction(9, 10)
    # Normalize exponents relative to Y = x + h in (x, 2x] with I_3 = [Y^{1/3}, Y]:
    # every squarefree n <= Y obeys sum log_Y(q_i) <= 1, and squarefreeness rules out (3, 3, 3)
    # since three distinct primes >= Y^{1/3} have product strictly > Y. Among all ordered signatures
    # of length r <= 11 with unshifted endpoints lo/hi, the ONLY lower sum equal to 1 is (3, 3, 3),
    # the smallest strict excess over 1 is 1/1000, and no upper sum equals 9/10; since
    # log_x(Y) = 1 + O(1/log x), the unshifted endpoint filter is exact for all sufficiently large x.
    max_r = int(Fraction(1) // k1_frac)
    lo = [k1_frac, k2_frac, tc_frac, Fraction(1, 3)]
    hi = [k2_frac, tc_frac, Fraction(1, 3), Fraction(1)]
    checked_r12 = 0
    checked_r3p = 0
    worst_r12 = -999
    worst_r3p = -999

    def eval_sig_worst_W(seq):
        r = len(seq)
        s1 = 1
        s2 = 1 if seq[0] >= 1 else 0
        s3 = sum(1 for i in range(r) for j in range(i + 1, r) if seq[i] == 0 and seq[j] == 0)
        s67 = sum(1 for i in range(r) if seq[i] in (0, 1))
        s910 = sum(1 for i in range(r) if seq[i] == 2)
        s12 = 1 if (r >= 3 and seq[0] <= 2 and seq[1] == 3) else 0
        s13 = 1 if (r == 3 and seq[0] == 1 and seq[1] >= 2) else 0
        s14 = 1 if (r >= 3 and seq[0] >= 2) else 0
        s15 = sum(
            1
            for i4 in range(r)
            for i3 in range(i4 + 1, r)
            for i2 in range(i3 + 1, r)
            for i1 in range(i2 + 1, r)
            if seq[i4] == 0 and seq[i3] == 0 and seq[i2] == 0 and seq[i1] == 0
            and all(k in (i4, i3, i2, i1) or k > i3 for k in range(r))
        )
        i0_idx = [i for i in range(r) if seq[i] == 0]
        i1_idx = [j for j in range(r) if seq[j] == 1]
        phi_net_max = 0
        for j in i1_idx:
            for i in i0_idx:
                neg_cnt = sum(
                    1
                    for i1 in range(i)
                    for i2 in range(i1 + 1, i)
                    if seq[i1] == 0 and seq[i2] == 0
                    and all(k in (i1, i2, i, j) or k > i2 for k in range(r))
                )
                net = 1 - neg_cnt
                require(net in (0, 1), f"unexpected Phi net {net}")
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
                require(w <= 4, f"r<=2 failed: {seq}, w={w}")
                if w > worst_r12:
                    worst_r12 = w
            else:
                checked_r3p += 1
                require(w <= 0, f"r>=3 failed: {seq}, w={w}")
                if w > worst_r3p:
                    worst_r3p = w
            return
        for c in range(min_c, 4):
            rec(r, idx + 1, c, seq + (c,))

    for r in range(1, max_r + 1):
        rec(r, 0, 0, ())
    require(checked_r12 > 0 and worst_r12 == 4, "r<=2 check failed")
    require(checked_r3p > 0 and worst_r3p == 0, "r>=3 check failed")

    # Literal exact-Z primality & 13-term evaluation on 3 concrete X = 10^12, H = 10^11 (Y = 1.1*10^12) Polignac elements!
    def is_prime_exact(m):
        if m < 2:
            return False
        if m in (2, 3, 5, 7):
            return True
        if m % 2 == 0 or m % 3 == 0:
            return False
        d = 5
        while d * d <= m:
            if m % d == 0 or m % (d + 2) == 0:
                return False
            d += 6
        return True

    def gcd_exact(a, b):
        while b:
            a, b = b, a % b
        return a

    def eval_literal_polignac_W(X_int, H_int, p_base, factors):
        require(H_int > 0 and H_int % 2 == 0 and H_int <= X_int, "H must be even in (0, X]")
        Y_int = X_int + H_int
        require(is_prime_exact(p_base), f"base prime p={p_base} not prime")
        require(p_base ** 10 > X_int ** 9 and p_base <= X_int, "base prime truncation X^{9/10} < p <= X failed")
        n = 1
        for idx, q in enumerate(factors):
            require(is_prime_exact(q), f"factor {q} not prime")
            if idx > 0:
                require(factors[idx - 1] < q, "factors not strictly increasing")
            n *= q
        require(p_base + H_int == n, "p + H != n")
        require(gcd_exact(p_base, H_int) == 1 and gcd_exact(n, H_int) == 1, "coprimality to H failed")
        require(n ** 10 > X_int ** 9 and n <= Y_int, "range X^{9/10} < n <= Y failed")

        def ge_X_pow(q, fr):
            return (q ** fr.denominator) >= (X_int ** fr.numerator)

        def lt_X_pow(q, fr):
            return (q ** fr.denominator) < (X_int ** fr.numerator)

        t14 = Fraction(1, 4)
        for q in factors:
            require(ge_X_pow(q, k1_frac), f"factor {q} below X^k1")
        in_I0 = [q for q in factors if ge_X_pow(q, k1_frac) and lt_X_pow(q, k2_frac)]
        in_I1 = [q for q in factors if ge_X_pow(q, k2_frac) and lt_X_pow(q, tc_frac)]
        in_I1a = [q for q in factors if ge_X_pow(q, k2_frac) and lt_X_pow(q, t14)]
        in_I1b = [q for q in factors if ge_X_pow(q, t14) and lt_X_pow(q, tc_frac)]
        in_I2 = [q for q in factors if ge_X_pow(q, tc_frac) and (q ** 3) < Y_int]
        in_I3 = [q for q in factors if (q ** 3) >= Y_int]
        require(len(in_I0) + len(in_I1) + len(in_I2) + len(in_I3) == len(factors), "partition error")

        def res_coprime_below(chosen, cutoff_sq_num, cutoff_sq_den):
            for q in factors:
                if q not in chosen and q * q * cutoff_sq_den < cutoff_sq_num:
                    return False
            return True

        def res_coprime_prime(chosen, z_int):
            for q in factors:
                if q not in chosen and q < z_int:
                    return False
            return True

        def phi_unif_val(p2, p1):
            if lt_X_pow(p1, t14):
                return 1
            # Phi_unif(p2, p1) = 1 iff p2^110 * p1^247 < X^{96 - 220*k1}
            exp_rhs = Fraction(96, 1) - 220 * k1_frac
            return 1 if (((p2 ** 110) * (p1 ** 247)) ** exp_rhs.denominator) < (X_int ** exp_rhs.numerator) else 0

        s1 = 1
        s2 = 1 if ge_X_pow(factors[0], k2_frac) else 0
        s3 = (len(in_I0) * (len(in_I0) - 1)) // 2
        s4 = len(in_I0) * len(in_I1a)
        s5 = sum(phi_unif_val(p2, p1) for p2 in in_I0 for p1 in in_I1b)
        s6 = len(in_I0) + len(in_I1a)
        s7 = len(in_I1b)
        s910 = len(in_I2)
        s12 = sum(
            1 for p1 in factors for p2 in in_I3
            if (p1 ** 3) < Y_int and p1 * p2 * p2 < Y_int and res_coprime_prime((p1, p2), p2)
        )
        s13 = sum(
            1 for p1 in in_I1 for p2 in factors
            if ge_X_pow(p2, tc_frac) and p1 * p2 * p2 < Y_int and res_coprime_below((p1, p2), Y_int, p1 * p2)
        )
        s14 = sum(
            1 for p1 in factors for p2 in factors
            if ge_X_pow(p1, tc_frac) and p1 < p2 and p1 * p2 * p2 < Y_int and res_coprime_prime((p1, p2), p2)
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
            phi_unif_val(in_I0[i3], p4)
            for i1 in range(len(in_I0))
            for i2 in range(i1 + 1, len(in_I0))
            for i3 in range(i2 + 1, len(in_I0))
            for p4 in in_I1
            if res_coprime_prime((in_I0[i1], in_I0[i2], in_I0[i3], p4), in_I0[i2])
        )
        W_val = 3 * s1 + s2 + s3 + s4 + s5 - 2 * s6 - 2 * s7 - s910 - s12 - s13 - 2 * s14 - s15 - s16
        return W_val, s13, s15

    X12 = 10**12
    H11 = 10**11
    W1, _, s15_1 = eval_literal_polignac_W(X12, H11, 999962259253, (11, 13, 17, 19, 23814377))
    require(s15_1 == 1 and W1 == 0, f"Polignac witness 1 failed: W={W1}, s15={s15_1}")
    W2, s13_2, _ = eval_literal_polignac_W(X12, H11, 999993312679, (67, 2111, 7777267))
    require(s13_2 == 1 and W2 == 0, f"Polignac witness 2 failed: W={W2}, s13={s13_2}")
    W3, s13_3, _ = eval_literal_polignac_W(X12, H11, 63751739071, (1009, 6007, 27017))
    require(s13_3 == 2 and W3 == -1, f"Polignac witness 3 failed: W={W3}, s13={s13_3}")

    # Independent check of truncated rough-semiprime identity at z_base = 3/20 and the 4 certified alphas:
    rough_checked = 0
    for alpha_f in (Fraction(69, 250), Fraction(7, 25), Fraction(283, 1000), Fraction(71, 250)):
        r_lo = [zb_frac, alpha_f, Fraction(1, 3)]
        r_hi = [alpha_f, Fraction(1, 3), Fraction(1)]
        rmax = int(Fraction(1) // zb_frac)

        def rec_rough(r, idx, min_c, seq):
            nonlocal rough_checked
            if idx == r:
                if sum(r_lo[c] for c in seq) >= 1:
                    return
                if sum(r_hi[c] for c in seq) <= trunc_lo:
                    return
                rough_checked += 1
                lhs = 1 if (r <= 2 and seq[0] >= 1) else 0
                require(not (r >= 4 and seq[0] >= 1), "4*alpha > 1 violated")
                rhs = 1 - (1 if seq[0] == 0 else 0) - (1 if (r >= 3 and seq[0] == 1) else 0)
                require(lhs == rhs, f"rough identity mismatch at {alpha_f}, {seq}")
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

    print("==========================================================================")
    print(f"Pure Exact-Q Uniform Polignac-Chen (Mode R) Certifier (grid_scale={scale})")
    print("==========================================================================")

    g_lo, g_hi, eg_lo, eg_hi = compute_egamma()
    print(f"[0] gamma in [{fmt_dec_down(g_lo, 9)}, {fmt_dec_up(g_hi, 9)}], "
          f"e^gamma in [{fmt_dec_down(eg_lo, 9)}, {fmt_dec_up(eg_hi, 9)}]")

    tbl = SieveTables(eg_lo, eg_hi, M=1000, S_MAX=14, U_MAX=10)
    print(f"[0] Sieve tables built: F_hi(14)-1 <= {fmt_dec_up(tbl.F_hi[tbl.N_GRID] - S, 12)}, "
          f"1-f_lo(14) <= {fmt_dec_up(S - tbl.f_lo[tbl.N_GRID], 12)}, "
          f"omega_tail_hi <= {fmt_dec_up(tbl.om_tail_hi, 8)}")

    # Exact rational physical parameters (all exact multiples of 10^-6!)
    k1_frac = Fraction(85, 1000)
    k2_frac = Fraction(148, 1000)
    tc_frac = Fraction(258, 1000)
    zb_frac = Fraction(3, 20)
    k1_q = 85000
    k2_q = 148000
    tmid_q = 250000
    tc_q = 258000
    tsplit_q = 268800  # 2*268800 + 20 = 537620 <= 537849 = th_unif1_box_lo(268800, 268800) strictly!
    t13_q = 333334
    z0_q = 2000        # 1/500
    z_sw_q = 200000    # 1/5
    zb_q = 150000      # 3/20 = 0.150

    # Step [1]: Exact-Z verification of combinatorial sieve lemmas (covering Y = x + h <= 2x!)
    c12, c3p, w3p, cr = verify_combinatorial_lemmas_exact_Z(k1_frac, k2_frac, tc_frac, zb_frac)
    print(f"[1] Exact-Z Combinatorial Lemmas verified: {c12} (r<=2, max<=4), "
          f"{c3p} (r>=3, max={w3p}<=0), {cr} rough-semiprime signatures.")

    # Step [2]: Uniform Mode R switched constant G_sw(1/5) via 3-step Buchstab (verbatim Lemma 3!)
    t_s = time.perf_counter_ns()
    G_sw_hi = compute_G_sw_upper(tbl, z_sw_q, z0_q, 110 * scale, 20 * scale)
    C_sw_hi = div_pos_hi(G_sw_hi, eg_lo)
    print(f"[2] Mode R G_sw(1/5) <= {fmt_dec_up(G_sw_hi, 6)}  (C_sw = G_sw/e^gamma <= {fmt_dec_up(C_sw_hi, 6)})  [{fmt_ns_sec(time.perf_counter_ns() - t_s)}]")

    # Step [3]: Theorem 1 — Uniform Polignac-Chen 13-Term Weight-4 Sieve (units: Pi_h(x) = 2 C(h) x / (log x)^2)
    t_s = time.perf_counter_ns()
    S1_lo = compute_S_lower(tbl, k1_q, z0_q, 32 * scale, 14 * scale, G_sw_hi)
    S2_lo = compute_S_lower(tbl, k2_q, z0_q, 64 * scale, 16 * scale, G_sw_hi)
    S3_lo = compute_S3_lower(tbl, k1_q, k2_q, z0_q, 36 * scale, 12 * scale, G_sw_hi)
    S4_lo = compute_S4_lower(tbl, k1_q, k2_q, tmid_q, z0_q, 48 * scale, 12 * scale, G_sw_hi)
    S5_lo = compute_S5_lower(tbl, k1_q, k2_q, tmid_q, tc_q, 120 * scale)
    S6_hi = compute_S6_upper(tbl, k1_q, tmid_q, z0_q, 80 * scale, 28 * scale, 12 * scale, G_sw_hi)
    S7_hi, S910_hi = compute_S7_S910_upper(tbl, k1_q, tmid_q, tc_q, tsplit_q, t13_q, 120 * scale)
    S12_hi = compute_switched_1D_upper(tbl, G_sw_hi, k1_q, t13_q, "1/3", 240 * scale)
    S13_hi = compute_switched_1D_upper(tbl, G_sw_hi, k2_q, tc_q, tc_q, 240 * scale)
    S14_hi = compute_switched_1D_upper(tbl, G_sw_hi, tc_q, t13_q, "t", 240 * scale)
    S15_hi = compute_S15_upper(tbl, k1_q, k2_q, G_sw_hi, 14 * scale)
    S16_hi = compute_S16_upper(tbl, k1_q, k2_q, tmid_q, tc_q, G_sw_hi, 12 * scale, 16 * scale)

    pos_lo = 3 * S1_lo + S2_lo + S3_lo + S4_lo + S5_lo
    neg_hi = 2 * S6_hi + 2 * S7_hi + S910_hi + S12_hi + S13_hi + 2 * S14_hi + S15_hi + S16_hi
    c_pi_lo = (pos_lo - neg_hi) // 4
    c_cn_lo = (pos_lo - neg_hi) // 2  # Pi_h(x) = 2 * C(h) x / (log x)^2, so c_Unif = 2 * c_Pi!

    print(f"[3] Theorem 1 (Uniform Polignac-Chen, Pi_h(x) units) [{fmt_ns_sec(time.perf_counter_ns() - t_s)}]:")
    print(f"    S1' >= {fmt_dec_down(S1_lo)}  S2' >= {fmt_dec_down(S2_lo)}  S3' >= {fmt_dec_down(S3_lo)}  "
          f"S4' >= {fmt_dec_down(S4_lo)}  S5' >= {fmt_dec_down(S5_lo)}")
    print(f"    S6' <= {fmt_dec_up(S6_hi)}  S7' <= {fmt_dec_up(S7_hi)}  S9'+10' <= {fmt_dec_up(S910_hi)}")
    print(f"    S12' <= {fmt_dec_up(S12_hi)}  S13' <= {fmt_dec_up(S13_hi)}  S14' <= {fmt_dec_up(S14_hi)}  "
          f"S15' <= {fmt_dec_up(S15_hi)}  S16' <= {fmt_dec_up(S16_hi)}")
    print(f"    ==> Theorem 1 (Pi_h(x) units):         c_Pi   >= {c_pi_lo}/10^15 >= {fmt_dec_down(c_pi_lo, 6)}")
    print(f"    ==> Theorem 1 (C(h)x/(log x)^2 units): c_Unif >= {c_cn_lo}/10^15 >= {fmt_dec_down(c_cn_lo, 6)}")

    # Step [4]: Theorem 2 — Uniform Rough-Semiprime Polignac Reaching alpha = 71/250 = 0.284!
    t_s = time.perf_counter_ns()
    alphas_q = [276000, 280000, 283000, 284000]
    S_zb_lo, rough_res = compute_rough_semiprime_unif(tbl, zb_q, alphas_q, z0_q, G_sw_hi, scale)
    print(f"[4] Theorem 2 (Uniform Rough-Semiprime Polignac, zb=3/20) [{fmt_ns_sec(time.perf_counter_ns() - t_s)}]:")
    print(f"    S(B_h; x^(3/20)) / Pi_h(x) >= {fmt_dec_down(S_zb_lo, 6)}")
    for a_q in alphas_q:
        s0, sub_hi, sw_hi, margin_pi = rough_res[a_q]
        margin_cn = 2 * margin_pi
        print(f"    alpha={a_q}/10^6: sub <= {fmt_dec_up(sub_hi, 6)}, sw <= {fmt_dec_up(sw_hi, 6)}  ==>  "
              f"c_Pi >= {margin_pi}/10^15 ({fmt_dec_down(margin_pi, 6)}), "
              f"c_CN >= {margin_cn}/10^15 ({fmt_dec_down(margin_cn, 6)})")

    # Step [5]: Strict Executable Theorem Guards (comparing exact c_CN = 2*c_Pi directly against all advertised 6-digit bounds!)
    if scale == 3:
        require(c_cn_lo > 2092422 * 10**9, "scale=3 Uniform Polignac-Chen target failed")
        require(2 * rough_res[276000][3] > 272927 * 10**9, "scale=3 alpha=0.276 target failed")
        require(2 * rough_res[280000][3] > 139000 * 10**9, "scale=3 alpha=0.280 target failed")
        require(2 * rough_res[283000][3] > 39315 * 10**9, "scale=3 alpha=0.283 target failed")
        require(2 * rough_res[284000][3] > 6228 * 10**9, "scale=3 alpha=0.284 target failed")
    elif scale == 2:
        require(c_cn_lo > 2085421 * 10**9, "scale=2 Uniform Polignac-Chen target failed")
        require(2 * rough_res[283000][3] > 30976 * 10**9, "scale=2 alpha=0.283 target failed")
    else:
        require(c_cn_lo > 2064129 * 10**9, "scale=1 Uniform Polignac-Chen target failed")
        require(2 * rough_res[280000][3] > 107965 * 10**9, "scale=1 alpha=0.280 target failed")

    print(f"Total elapsed: {fmt_ns_sec(time.perf_counter_ns() - t0)}")
    print("ALL STRICT EXACT-Q CERTIFICATION GUARDS PASSED.")


if __name__ == "__main__":
    main()
