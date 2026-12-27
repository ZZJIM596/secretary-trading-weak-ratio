"""
Rigorous interval-arithmetic certification of Theorem 5.1 for SPVT0:
  - Certified Dual Lower Bound on c*_rank via an explicit 40-point rational adversary
    and an exact closed-form piecewise super-solution of the backward Bellman ODE.
  - Certified Primal Upper Bound on c_n <= c*_rank (for ALL n >= 1 and ALL online
    algorithms) via an explicit rational infinite-threshold policy, monotone
    Riemann-Stieltjes / Hermite-Hadamard interval enclosures for 1 <= k <= 360,
    and an elementary closed-form analytic tail proof for ALL k >= 361.

Every arithmetic operation in both certificates uses outward-rounded arbitrary-precision
interval arithmetic (mpmath.iv) with zero reliance on uncertified ODE solvers or
Gaussian quadrature.
"""

import json
import os
import time
import mpmath as mp
from mpmath import iv

# 24 decimal digits (~80 bits) of rigorous outward-rounded interval arithmetic
iv.dps = 24

# ==============================================================================
# EXPLICIT RATIONAL ADVERSARY mu (40 support points, denominator D_MU = 10^8)
# ==============================================================================
D_MU = 100_000_000
_RAW_MU = [
    (1, 95681295),
    (4, 359790), (5, 482671), (6, 445742), (7, 393252), (8, 349864),
    (9, 282855), (10, 249487), (11, 212259), (12, 174887), (13, 166401),
    (14, 125859), (15, 100725), (16, 106602), (17, 79865), (18, 79747),
    (19, 60608), (20, 32083), (21, 63502), (22, 61829), (23, 32536),
    (25, 67172), (26, 35570), (27, 18007), (28, 11766), (29, 35051),
    (31, 2594), (32, 40225), (36, 40357), (40, 40306), (45, 31173),
    (51, 29768), (58, 24619), (66, 22536), (76, 17325), (102, 9572),
    (120, 12863), (142, 5599), (205, 11931), (650, 1708),
]
_s_other = sum(m for k, m in _RAW_MU if k > 1)
MU_RATIONAL = [(1, D_MU - _s_other)] + [(k, m) for k, m in _RAW_MU if k > 1]
assert sum(m for _, m in MU_RATIONAL) == D_MU
assert all(m > 0 for _, m in MU_RATIONAL)

# ==============================================================================
# EXPLICIT RATIONAL INFINITE-THRESHOLD POLICY (R0 = 45, denominator 10^8)
#   t_r = TS_RATIONAL_INTS[r-1] / 10^8     for 1 <= r <= 45,
#   t_r = 1 - alpha / (r + beta)^2         for r >= 46,
#   with alpha = 257 / 200 = 1.285, beta = 28257 / 20000 = 1.41285.
# ==============================================================================
TS_DEN = 100_000_000
TS_RATIONAL_INTS = [
    36024046, 97675338, 97675736, 97698256, 97942818,
    98237155, 98497150, 98719469, 98905544, 99059976,
    99187861, 99293901, 99382129, 99455886, 99517887,
    99570318, 99614929, 99653123, 99686023, 99714530,
    99739372, 99761137, 99780304, 99797264, 99812342,
    99825802, 99837867, 99848722, 99858523, 99867403,
    99875472, 99882826, 99889548, 99894239, 99898440,
    99903784, 99908717, 99913281, 99916776, 99919021,
    99922787, 99926296, 99929571, 99932633, 99935500,
]
ALPHA_NUM, ALPHA_DEN = 257, 200          # 1.285
BETA_NUM, BETA_DEN = 28257, 20000        # 1.41285


def certify_dual_lower_bound(mu_rat=MU_RATIONAL, D_den=D_MU):
    """
    Certifies c*_rank >= c_lb via a piecewise-exact super-solution v_bar(t) in mpmath.iv.
    """
    t0 = time.time()
    Kmax = max(k for k, _ in mu_rat)
    active = [(k, iv.mpf(m * (k + 1)) / iv.mpf(D_den * k)) for k, m in mu_rat]

    def eval_all_g_upper(t_iv):
        G = [iv.mpf(0)] * (Kmax + 1)
        om = iv.mpf(1) - t_iv
        ratio = om / t_iv
        for k, wk in active:
            pk = t_iv ** k
            cum = pk
            G[k] = G[k] + wk * cum
            pj = pk
            for j in range(k - 1, 0, -1):
                pj = pj * iv.mpf(j + 1) / iv.mpf(k - j) * ratio
                cum = cum + pj
                G[j] = G[j] + wk * cum
        return [iv.mpf(x.b) for x in G]

    def eval_g1_g1p_g2(t_iv):
        om = iv.mpf(1) - t_iv
        g1 = iv.mpf(0)
        g1p = iv.mpf(0)
        g2 = iv.mpf(0)
        for k, wk in active:
            om_km1 = om ** (k - 1)
            om_k = om_km1 * om
            g1 = g1 + wk * (iv.mpf(1) - om_k)
            g1p = g1p + wk * iv.mpf(k) * om_km1
            if k >= 2:
                g2 = g2 + wk * (iv.mpf(1) - om_k - iv.mpf(k) * t_iv * om_km1)
        return g1, g1p, g2

    # Fine graded exact-rational mesh on [0.976, 1.0]: 1800 intervals
    N_hi = 1800
    grid_hi = [iv.mpf(1)]
    for i in range(1, N_hi + 1):
        u_int = round(240_000_000 * ((i / N_hi) ** 2.0))
        if u_int == 0:
            continue
        t_pt = iv.mpf(10_000_000_000 - u_int) / iv.mpf(10_000_000_000)
        if t_pt.b < grid_hi[-1].a:
            grid_hi.append(t_pt)
    t_split = iv.mpf(976) / iv.mpf(1000)
    if grid_hi[-1].a > t_split.b:
        grid_hi.append(t_split)

    v_cur = iv.mpf(0)
    total_int = iv.mpf(0)

    # Region 1: [0.976, 1.0] via exact piecewise power-law super-solution
    for idx in range(len(grid_hi) - 1):
        b = grid_hi[idx]
        a = grid_hi[idx + 1]
        G = eval_all_g_upper(b)
        t_c = b
        R = Kmax
        while R >= 1 and G[R].b <= v_cur.a:
            R -= 1
        while t_c.a > a.b:
            if R == 0:
                total_int = total_int + v_cur * (t_c - a)
                t_c = a
                break
            S_R = iv.mpf(0)
            for r in range(1, R + 1):
                S_R = S_R + G[r]
            mu_R = S_R / iv.mpf(R)
            diff_v = mu_R - v_cur
            if diff_v.a <= 0:
                R -= 1
                continue
            v_a = mu_R - diff_v * ((a / t_c) ** R)
            if R == 1 or (mu_R - G[R]).a <= 0 or v_a.b <= G[R].a:
                seg_int = mu_R * (t_c - a) - diff_v * (t_c / iv.mpf(R + 1)) * (iv.mpf(1) - (a / t_c) ** (R + 1))
                total_int = total_int + iv.mpf(seg_int.b)
                v_cur = iv.mpf(v_a.b)
                t_c = a
                break
            else:
                t_star_iv = t_c * (((mu_R - G[R]) / diff_v) ** (iv.mpf(1) / iv.mpf(R)))
                t_mid = iv.mpf(t_star_iv.b)
                if t_mid.b >= t_c.a:
                    v_cur = iv.mpf(max(v_cur.b, G[R].b))
                    R -= 1
                    continue
                if t_mid.a <= a.b:
                    t_mid = a
                v_mid = mu_R - diff_v * ((t_mid / t_c) ** R)
                seg_int = mu_R * (t_c - t_mid) - diff_v * (t_c / iv.mpf(R + 1)) * (iv.mpf(1) - (t_mid / t_c) ** (R + 1))
                total_int = total_int + iv.mpf(seg_int.b)
                v_cur = iv.mpf(max(v_mid.b, G[R].b))
                t_c = t_mid
                while R >= 1 and G[R].b <= v_cur.a:
                    R -= 1

    t_r1 = time.time() - t0
    print(f"  [Dual] Region 1 [0.976, 1.0] ({len(grid_hi)-1} cells) done in {t_r1:.2f}s: v(0.976) <= {float(v_cur.b):.10f}", flush=True)

    # Verify g2(0.976) <= v_cur so r >= 2 is strictly inactive on [0, 0.976]
    _, _, g2_sp = eval_g1_g1p_g2(t_split)
    assert g2_sp.b <= v_cur.a, "g2(0.976) > v(0.976)!"

    # Region 2: [0.355, 0.976] via exact concave tangent line L(t) >= g1(t)
    N_mid = 300
    t_end_r2 = iv.mpf(355) / iv.mpf(1000)
    h_r2 = (t_split - t_end_r2) / iv.mpf(N_mid)
    t_stop = None
    for i in range(N_mid):
        b = t_split - iv.mpf(i) * h_r2
        a = t_split - iv.mpf(i + 1) * h_r2
        g1_b, _, g2_b = eval_g1_g1p_g2(b)
        assert g2_b.b <= v_cur.a
        if g1_b.b <= v_cur.a:
            t_stop = b
            total_int = total_int + v_cur * b
            break
        m = (a + b) / iv.mpf(2)
        g1_m, g1p_m, _ = eval_g1_g1p_g2(m)
        B_pt = iv.mpf((g1p_m.a + g1p_m.b) / 2)
        eps_B = (b - a) / iv.mpf(2) * (iv.mpf(g1p_m.b) - iv.mpf(g1p_m.a))
        A_pt = iv.mpf((g1_m - m * B_pt + eps_B).b)
        c1 = (v_cur - A_pt) / b
        ln_ba = iv.log(b / a)
        v_a = A_pt + c1 * a + B_pt * a * ln_ba
        L_a = A_pt + B_pt * a
        if v_a.b <= L_a.a:
            seg_int = (A_pt * (b - a)
                       + c1 * (b * b - a * a) / iv.mpf(2)
                       + B_pt * ((b * b - a * a) / iv.mpf(4) - (a * a / iv.mpf(2)) * ln_ba))
            total_int = total_int + iv.mpf(seg_int.b)
            v_cur = iv.mpf(v_a.b)
        else:
            # Crossing tau_1 inside [a, b]: subdivide finely with constant G1 = g1(sb)
            N_sub = 120
            hs = (b - a) / iv.mpf(N_sub)
            for j in range(N_sub):
                sb = b - iv.mpf(j) * hs
                sa = b - iv.mpf(j + 1) * hs
                g1_sb, _, _ = eval_g1_g1p_g2(sb)
                G1 = iv.mpf(g1_sb.b)
                if G1.b <= v_cur.a:
                    t_stop = sb
                    total_int = total_int + v_cur * sb
                    break
                diff_1 = G1 - v_cur
                v_sa = G1 - diff_1 * (sa / sb)
                seg_int = G1 * (sb - sa) - diff_1 * (sb / iv.mpf(2)) * (iv.mpf(1) - (sa / sb) ** 2)
                total_int = total_int + iv.mpf(seg_int.b)
                v_cur = iv.mpf(v_sa.b)
            if t_stop is not None:
                break

    assert t_stop is not None
    phi_ub = total_int.b
    c_lb = (iv.mpf(1) / iv.mpf(phi_ub)).a
    elapsed = time.time() - t0
    print(f"=== CERTIFIED DUAL LOWER BOUND ({elapsed:.2f}s) ===", flush=True)
    print(f"  t_stop = {float(t_stop.a):.6f}, v(0) <= {float(v_cur.b):.10f}", flush=True)
    print(f"  Phi(mu) <= {mp.nstr(phi_ub, 14)}", flush=True)
    print(f"  ==> c*_rank >= {mp.nstr(c_lb, 14)}", flush=True)
    return {
        "phi_ub": float(phi_ub),
        "phi_ub_str": mp.nstr(phi_ub, 15),
        "c_lb": float(c_lb),
        "c_lb_str": mp.nstr(c_lb, 15),
        "t_stop": float(t_stop.a),
        "v0_ub": float(v_cur.b),
        "support_size": len(mu_rat),
        "Kmax": Kmax,
        "elapsed_sec": round(elapsed, 2),
    }


def certify_primal_upper_bound(K0=360, R_step=15000):
    """
    Certifies c_n <= c*_rank <= c_ub for ALL n >= 1 via the explicit rational
    infinite-threshold policy, exact mpmath.iv enclosures for k <= K0, and
    closed-form analytic tail bound for ALL k >= K0 + 1.
    """
    t0 = time.time()
    R0 = len(TS_RATIONAL_INTS)
    al = iv.mpf(ALPHA_NUM) / iv.mpf(ALPHA_DEN)
    be = iv.mpf(BETA_NUM) / iv.mpf(BETA_DEN)
    ts_pre = [iv.mpf(x) / iv.mpf(TS_DEN) for x in TS_RATIONAL_INTS]

    for i in range(1, R0):
        assert ts_pre[i].a > ts_pre[i - 1].b
    t_next = iv.mpf(1) - al / ((iv.mpf(R0 + 1) + be) ** 2)
    assert t_next.a > ts_pre[-1].b

    # 1) Exact ODE stepping up to R_step + elementary integral-test tail enclosure
    q = ts_pre[0]
    ts_all = [iv.mpf(0)] + ts_pre
    q_pts = [iv.mpf(0), q]
    D_pts = [iv.mpf(0)]
    for r in range(1, R_step):
        a = ts_all[r] if r <= R0 else (iv.mpf(1) - al / ((iv.mpf(r) + be) ** 2))
        b = ts_all[r + 1] if (r + 1) <= R0 else (iv.mpf(1) - al / ((iv.mpf(r + 1) + be) ** 2))
        Dr = q - a / iv.mpf(r + 1)
        assert Dr.a > 0
        if r <= K0:
            if r + 1 > R0:
                ts_all.append(b)
            D_pts.append(Dr)
        fac = iv.exp(iv.mpf(r) * iv.log(a / b))
        q = b / iv.mpf(r + 1) + fac * Dr
        if r <= K0:
            q_pts.append(q)

    R = R_step
    tR = iv.mpf(1) - al / ((iv.mpf(R) + be) ** 2)
    delta_R = al / ((iv.mpf(R + 1) + be) ** 2)
    Lam_lo = -iv.mpf(R) * iv.log(tR) + al / (iv.mpf(R + 1) + be)
    Lam_hi = -iv.mpf(R) * iv.log(tR) + (al / (iv.mpf(1) - delta_R)) / (iv.mpf(R) + be)
    Lam_iv = iv.mpf([Lam_lo.a, Lam_hi.b])
    q1_lo = ((q + (iv.mpf(1) - tR)) * iv.exp(-Lam_iv)).a
    q1_hi = (q * iv.exp(-Lam_iv) + (iv.mpf(1) - tR)).b
    q1_iv = iv.mpf([q1_lo, q1_hi])
    P_inf_lb = (iv.mpf(1) - q1_iv).a
    print(f"  [Primal] q(1) in [{mp.nstr(q1_lo, 14)}, {mp.nstr(q1_hi, 14)}] (width={float(q1_hi-q1_lo):.2e})", flush=True)
    print(f"  [Primal] 1 - q(1) >= {mp.nstr(P_inf_lb, 14)} (c <= {mp.nstr((iv.mpf(1)/iv.mpf(P_inf_lb)).b, 14)})", flush=True)

    # 2) Elementary analytic tail proof for ALL k >= K0 + 1
    K_tail = K0 + 1
    k_iv = iv.mpf(K_tail)
    e_iv = iv.exp(iv.mpf(1))
    assert (iv.mpf(R0) * q1_iv).a > 1
    assert be.a >= 1
    t1, t2, tR0 = ts_all[1], ts_all[2], ts_all[R0]

    B1 = (iv.mpf(1) - t1) ** (K_tail + 1)
    base2 = e_iv * k_iv * (iv.mpf(1) - t2) / iv.mpf(K_tail - R0 + 1)
    assert base2.b < iv.mpf("0.5")
    B2 = (k_iv + iv.mpf(1)) * (tR0 - t2) * (base2 ** (K_tail - R0 + 1))
    base3a = iv.mpf(2) * e_iv * (iv.mpf(1) - tR0)
    assert base3a.b < iv.mpf("0.25")
    B3a = (k_iv + iv.mpf(1)) * (iv.mpf(1) - tR0) * (base3a ** ((k_iv - iv.mpf(1)) / iv.mpf(2)))
    assert (iv.mpf(2) * e_iv * al / k_iv).b < 1
    B3b = (k_iv + iv.mpf(1)) * iv.mpf(16) * (e_iv ** 2) * (al ** 3) / (k_iv ** 4)
    delta_K = al / ((k_iv + be) ** 2)
    Lam_K_ub = (iv.mpf(2) * al) / ((iv.mpf(1) - delta_K) * (k_iv + be))
    assert Lam_K_ub.b < 1
    B4_main = q1_iv * al * (iv.mpf(1) + iv.mpf(1) / (k_iv + be) + iv.mpf(2) * delta_K / (iv.mpf(1) - delta_K))
    B4_quad = q1_iv * (iv.mpf(2) * (al ** 2)) / (((iv.mpf(1) - delta_K) ** 2) * (iv.mpf(1) - Lam_K_ub / iv.mpf(3)) * (k_iv + be))
    RHS_tail_ub = (B1 + B2 + B3a + B3b + B4_main + B4_quad).b
    assert RHS_tail_ub < P_inf_lb
    print(f"  [Primal] Analytic tail (ALL k >= {K_tail}): (k+1)D_k <= {mp.nstr(RHS_tail_ub, 10)} < {mp.nstr(P_inf_lb, 10)} <= 1-q(1)  [PASS]", flush=True)

    # 3) Certify EVERY finite k = 1 .. K0 via Hermite-Hadamard + Monotone Stieltjes
    int_q = [iv.mpf(0)] * (K0 + 2)
    for r in range(1, K0 + 1):
        a, b = ts_all[r], ts_all[r + 1]
        term1 = (b * b - a * a) / iv.mpf(2 * (r + 1))
        if r == 1:
            term2 = D_pts[1] * a * iv.log(b / a)
        else:
            term2 = D_pts[r] * (a / iv.mpf(r - 1)) * (iv.mpf(1) - iv.exp(iv.mpf(r - 1) * iv.log(a / b)))
        int_q[r] = term1 + term2
    int_q[K0 + 1] = iv.mpf(q1_lo) * (iv.mpf(1) - ts_all[K0 + 1])
    suf_int_q = [iv.mpf(0)] * (K0 + 2)
    running = iv.mpf(0)
    for r in range(K0 + 1, 0, -1):
        running = running + int_q[r]
        suf_int_q[r] = running

    # Fine trapezoidal upper bound on convex (1-t)^k / t^2 over [t1, t2]
    M1 = 1024
    u1_grid = [t1 + (t2 - t1) * iv.mpf(j) / iv.mpf(M1) for j in range(M1 + 1)]
    h1 = (t2 - t1) / iv.mpf(M1)
    inv_u1_sq = [iv.mpf(1) / (u * u) for u in u1_grid]
    om_u1 = [iv.mpf(1) - u for u in u1_grid]
    base_int_r1 = (t2 - t1) + q_pts[1] - q_pts[2]

    # Fine monotone Stieltjes subintervals for r = 2..K0-1
    sub_data = {}
    for r in range(2, K0):
        a, b = ts_all[r], ts_all[r + 1]
        M2 = 96 if r <= 25 else (32 if r <= 50 else 6)
        us = [a + (b - a) * iv.mpf(j) / iv.mpf(M2) for j in range(M2 + 1)]
        qs = [q_pts[r]] + [us[j] / iv.mpf(r + 1) + iv.exp(iv.mpf(r) * iv.log(a / us[j])) * D_pts[r] for j in range(1, M2)] + [q_pts[r + 1]]
        ws = [((us[j + 1] - us[j]) + qs[j] - qs[j + 1]) / iv.mpf(r) for j in range(M2)]
        sub_data[r] = (us[:-1], ws)

    def E_min_lb(k, r, u_iv):
        om = iv.mpf(1) - u_iv
        ratio = om / u_iv
        pj = u_iv ** k
        tot = iv.mpf(r) * pj
        for j in range(k - 1, 0, -1):
            pj = pj * iv.mpf(j + 1) / iv.mpf(k - j) * ratio
            tot = tot + iv.mpf(min(r, j)) * pj
            if j < k - 5 and pj.b < 1e-20 and (iv.mpf(j) / iv.mpf(k - j + 1) * ratio).b < 0.5:
                break
        return iv.mpf(tot.a)

    min_scaled_lb = P_inf_lb
    min_k = 0
    scaled_samples = {}
    for k in range(1, K0 + 1):
        Pk = iv.mpf(k) * suf_int_q[k]
        if k >= 2:
            trap = iv.mpf(0)
            for j in range(M1 + 1):
                val = (om_u1[j] ** k) * inv_u1_sq[j]
                trap = trap + (val / iv.mpf(2) if (j == 0 or j == M1) else val)
            trap = trap * h1
            r1_term = base_int_r1 - ((iv.mpf(1) - t1) ** (k + 1) - (iv.mpf(1) - t2) ** (k + 1)) / iv.mpf(2 * (k + 1)) - (t1 * t1 / iv.mpf(2)) * iv.mpf(trap.b)
            Pk = Pk + r1_term
            for r in range(2, k):
                us_left, ws = sub_data[r]
                a = us_left[0]
                m1 = k - r + 1
                if m1 >= 6 and (2.72 * k * float((iv.mpf(1) - a).b) / m1) < 0.25:
                    err_ub = (e_iv * iv.mpf(k) * (iv.mpf(1) - a) / iv.mpf(m1)) ** m1
                    if err_ub.b < 1e-15:
                        Pk = Pk + (iv.mpf(r) - iv.mpf(err_ub.b)) * sum(ws, iv.mpf(0))
                        continue
                for uj, wj in zip(us_left, ws):
                    Pk = Pk + E_min_lb(k, r, uj) * wj

        sc_k = (iv.mpf(k + 1) / iv.mpf(k)) * Pk
        if sc_k.a < min_scaled_lb:
            min_scaled_lb = sc_k.a
            min_k = k
        if k in [1, 2, 3, 4, 5, 10, 20, 45, 100, 200, 360]:
            scaled_samples[str(k)] = float(sc_k.a)

    c_ub = (iv.mpf(1) / iv.mpf(min_scaled_lb)).b
    elapsed = time.time() - t0
    print(f"=== CERTIFIED PRIMAL UPPER BOUND ({elapsed:.2f}s) ===", flush=True)
    print(f"  min_{{k >= 1}} ((k+1)/k) P_k >= {mp.nstr(min_scaled_lb, 14)} (at k={min_k})", flush=True)
    print(f"  ==> c_n <= c*_rank <= {mp.nstr(c_ub, 14)} for ALL n >= 1", flush=True)
    return {
        "q1_lo": float(q1_lo),
        "q1_hi": float(q1_hi),
        "P_inf_lb": float(P_inf_lb),
        "tail_K0": K0,
        "tail_RHS_ub": float(RHS_tail_ub),
        "tail_B1": float(B1.b),
        "tail_B2": float(B2.b),
        "tail_B3a": float(B3a.b),
        "tail_B3b": float(B3b.b),
        "tail_B4_main": float(B4_main.b),
        "tail_B4_quad": float(B4_quad.b),
        "min_scaled_lb": float(min_scaled_lb),
        "min_scaled_lb_str": mp.nstr(min_scaled_lb, 15),
        "binding_k": min_k,
        "c_ub": float(c_ub),
        "c_ub_str": mp.nstr(c_ub, 15),
        "scaled_samples": scaled_samples,
        "elapsed_sec": round(elapsed, 2),
    }


if __name__ == "__main__":
    print("=== RIGOROUS INTERVAL CERTIFICATION OF THEOREM 5.1 (mpmath.iv, 24 dps) ===", flush=True)
    dual_res = certify_dual_lower_bound()
    primal_res = certify_primal_upper_bound(K0=360, R_step=15000)

    width = primal_res["c_ub"] - dual_res["c_lb"]
    print(f"\n===========================================================", flush=True)
    print(f"CERTIFIED BRACKET: {dual_res['c_lb_str']} <= c*_rank <= {primal_res['c_ub_str']}", flush=True)
    print(f"Bracket width = {width:.3e}", flush=True)
    print(f"Unconditional bound for ALL online algorithms & ALL n >= 1: c_n <= {primal_res['c_ub_str']}", flush=True)
    print(f"===========================================================", flush=True)

    out_path = os.path.join(os.path.dirname(__file__), "certified_bounds_output.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"dual": dual_res, "primal": primal_res, "width": width}, f, indent=2)
    print(f"Saved certificate summary to {out_path}", flush=True)
