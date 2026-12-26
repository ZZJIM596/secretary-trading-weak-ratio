"""
Computes exact finite-n rank-based minimax values c_n^{rank} (n = 1..120),
optimal finite-R-threshold continuum ratios c^(R) (R = 1..45),
and generates 4 publication-grade vector PDF figures for the manuscript.
"""

import json
import os
import time
from math import comb
import numpy as np
from scipy.special import betainc, gammaln, polygamma
from scipy.optimize import linprog, minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Publication styling
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman", "DejaVu Serif", "Times New Roman"],
    "mathtext.fontset": "cm",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.6,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.05,
})

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG_DIR = os.path.join(BASE_DIR, "figures")
CODE_DIR = os.path.join(BASE_DIR, "code")
os.makedirs(FIG_DIR, exist_ok=True)

# Import certified policy & adversary from certify_bounds.py
import sys
sys.path.insert(0, CODE_DIR)
from certify_bounds import (
    MU_RATIONAL, D_MU, TS_RATIONAL_INTS, TS_DEN,
    ALPHA_NUM, ALPHA_DEN, BETA_NUM, BETA_DEN
)

TS_CERT = [x / TS_DEN for x in TS_RATIONAL_INTS]
ALPHA_CERT = ALPHA_NUM / ALPHA_DEN
BETA_CERT = BETA_NUM / BETA_DEN
C_STAR_EST = 1.7671698
A_STAR_EST = 1.0 / C_STAR_EST
ALPHA_STAR = A_STAR_EST / (1.0 - A_STAR_EST)


# ==============================================================================
# 1. EXACT FINITE-n RANK-BASED MINIMAX LP (seller-averaged exact discrete LP)
# ==============================================================================
def solve_exact_finite_n(n):
    """
    Exact minimax LP for finite n (seller-arrival-time averaged exact reduction!):
      q(1) = 1/(n+1), q(m+1) = q(m) + 1/(n+1) - sum_{r=1}^m y(m, r),
      0 <= y(m, r) <= q(m)/m   for 1 <= m <= n, 1 <= r <= m,
      ((k+1)/k) * sum_{m=1}^n sum_{r=1}^{min(m,k)} y(m, r) * Pr[Hypergeom(n, k, m) >= r] >= A  (1 <= k <= n).
    """
    # Variables: [q_1..q_n (actually q_1 fixed, q_2..q_n free), y(m,r) for 1<=r<=m<=n, A]
    # Even simpler: eliminate q_m in terms of y(s,r): q_m = m/(n+1) - sum_{s=1}^{m-1} sum_{r=1}^s y(s,r)!
    #Wait: keep q_1..q_n as explicit variables so constraint matrix is SUPER SPARSE (O(n^2) nonzeros)!
    # Let's use scipy.sparse!
    from scipy.sparse import lil_matrix

    # Map (m, r) -> var index
    y_idx = {}
    cnt = 0
    for m in range(1, n + 1):
        for r in range(1, m + 1):
            y_idx[(m, r)] = cnt
            cnt += 1
    n_y = cnt
    q_off = n_y           # q_1..q_n -> indices q_off + (m-1)
    A_idx = n_y + n
    n_vars = n_y + n + 1

    # Equality constraints: q_1 = 1/(n+1);  q_{m+1} - q_m + sum_r y(m,r) = 1/(n+1) for m=1..n-1
    A_eq = lil_matrix((n, n_vars))
    b_eq = np.full(n, 1.0 / (n + 1.0))
    A_eq[0, q_off] = 1.0
    for m in range(1, n):
        A_eq[m, q_off + m] = 1.0
        A_eq[m, q_off + m - 1] = -1.0
        for r in range(1, m + 1):
            A_eq[m, y_idx[(m, r)]] = 1.0

    # Inequality constraints:
    # (1) m * y(m, r) - q_m <= 0  for all 1 <= r <= m <= n
    # (2) A - ((k+1)/k) * P_k <= 0  for k = 1..n
    n_ub = n_y + n
    A_ub = lil_matrix((n_ub, n_vars))
    b_ub = np.zeros(n_ub)
    row = 0
    for m in range(1, n + 1):
        for r in range(1, m + 1):
            A_ub[row, y_idx[(m, r)]] = float(m)
            A_ub[row, q_off + m - 1] = -1.0
            row += 1

    # Precompute log-factorials for exact hypergeometric probabilities
    lgf = gammaln(np.arange(n + 2, dtype=float) + 1.0)
    def lcomb(a, b):
        return lgf[a] - lgf[b] - lgf[a - b]

    k_row_start = row
    for k in range(1, n + 1):
        scale = (k + 1.0) / k
        A_ub[row, A_idx] = 1.0
        for m in range(1, n + 1):
            # Compute Pr[Hypergeom(n, k, m) >= r] for r = 1..min(m, k)
            j_lo = max(0, m + k - n)
            j_hi = min(m, k)
            denom = lcomb(n, m)
            pmf = np.zeros(j_hi + 1)
            for j in range(j_lo, j_hi + 1):
                pmf[j] = np.exp(lcomb(k, j) + lcomb(n - k, m - j) - denom)
            # Suffix sum from j_hi down to 1
            suf = 0.0
            for r in range(j_hi, 0, -1):
                suf += pmf[r]
                A_ub[row, y_idx[(m, r)]] = -scale * suf
        row += 1

    c_obj = np.zeros(n_vars)
    c_obj[A_idx] = -1.0
    bounds = [(0.0, None)] * (n_y + n) + [(0.0, 1.0)]
    res = linprog(c_obj, A_ub=A_ub.tocsc(), b_ub=b_ub, A_eq=A_eq.tocsc(), b_eq=b_eq,
                  bounds=bounds, method="highs")
    assert res.success, f"LP failed for n={n}: {res.message}"
    A_val = float(res.x[A_idx])
    c_val = 1.0 / A_val
    # Dual weights mu_k for k = 1..n (marginals of constraints k_row_start..k_row_start+n-1)
    duals = np.maximum(0.0, -res.ineqlin.marginals[k_row_start:k_row_start + n])
    supp = [(k + 1, round(float(duals[k]), 6)) for k in range(n) if duals[k] > 1e-6]
    return c_val, A_val, supp


# ==============================================================================
# 2. OPTIMAL FINITE-R-THRESHOLD CONTINUUM RATIOS c^(R) FOR R = 1, 2, 3, ...
# ==============================================================================
GX20, GW20 = np.polynomial.legendre.leggauss(20)

def eval_finite_R_policy(ts, Kcheck=80):
    R = len(ts)
    pts = [0.0] + list(ts) + [1.0]
    q_pts = [0.0]
    D = [0.0]
    for r in range(R + 1):
        a, b = pts[r], pts[r + 1]
        qa = q_pts[-1]
        if r == 0:
            qb = b
        else:
            Dr = qa - a / (r + 1.0)
            D.append(Dr)
            qb = qa if b <= a else b / (r + 1.0) + np.exp(r * np.log(a / b)) * Dr
        q_pts.append(qb)

    int_q = np.zeros(R + 2)
    for r in range(1, R + 1):
        a, b = pts[r], pts[r + 1]
        if b <= a: continue
        t1 = (b * b - a * a) / (2.0 * (r + 1.0))
        t2 = D[r] * a * np.log(b / a) if r == 1 else D[r] * (a / (r - 1.0)) * (1.0 - np.exp((r - 1) * np.log(a / b)))
        int_q[r] = t1 + t2
    suf_q = np.cumsum(int_q[::-1])[::-1]

    lgf = gammaln(np.arange(Kcheck + 2, dtype=float) + 1.0)
    P = np.zeros(Kcheck + 1)
    for k in range(1, min(Kcheck, R) + 1):
        P[k] = k * suf_q[k]

    for r in range(1, R + 1):
        a, b = pts[r], pts[r + 1]
        if b <= a + 1e-15 or r >= Kcheck: continue
        mid = 0.5 * (a + b); half = 0.5 * (b - a)
        u = mid + half * GX20
        qu = u / (r + 1.0) + np.exp(r * np.log(a / u)) * D[r]
        wt = half * GW20 * (qu / u)
        log_u = np.log(u); log_om = np.log(1.0 - u)
        ks = np.arange(r + 1, Kcheck + 1)
        sub = np.zeros((len(ks), len(u)))
        for j in range(r):
            lp = lgf[ks][:, None] - lgf[j] - lgf[ks - j][:, None] + j * log_u[None, :] + (ks[:, None] - j) * log_om[None, :]
            sub += (r - j) * np.exp(np.maximum(lp, -700.0))
        P[r + 1:Kcheck + 1] += (r - sub) @ wt

    scaled = np.zeros(Kcheck + 1)
    scaled[0] = 1.0 - q_pts[-1]
    for k in range(1, Kcheck + 1):
        scaled[k] = ((k + 1.0) / k) * P[k]
    return scaled, q_pts[-1]


def optimize_finite_R(R, Kcheck=80):
    """Optimize best finite-R-threshold policy via SLP (R thresholds t_1 <= ... <= t_R <= 1)."""
    # Good initial guess
    if R == 1:
        return 2.0, [0.0]
    elif R == 2:
        ts_init = np.array([0.29615, 0.80502])
    elif R == 3:
        ts_init = np.array([0.335, 0.88, 0.94])
    elif R == 4:
        ts_init = np.array([0.345, 0.92, 0.955, 0.975])
    else:
        # Warm-start from certified prefix shifted slightly earlier so 1-q(1) balances 2*P1
        t_base = [TS_CERT[r - 1] if r <= len(TS_CERT) else (1.0 - ALPHA_CERT / ((r + BETA_CERT) ** 2)) for r in range(1, R + 1)]
        scale_u = 1.0 + 1.5 / R
        ts_init = np.array([max(0.28, t_base[0] - 0.08 / R)] + [max(0.75, 1.0 - scale_u * (1.0 - t)) for t in t_base[1:]])
        ts_init = np.maximum.accumulate(np.clip(ts_init, 0.05, 0.9999))

    # SLP on p = [t_1, 1-t_2, ..., 1-t_R]
    p_cur = np.concatenate([[ts_init[0]], 1.0 - ts_init[1:]])
    tr = 0.08
    for it in range(50):
        ts_c = np.concatenate([[p_cur[0]], 1.0 - p_cur[1:]])
        sc, _ = eval_finite_R_policy(ts_c, Kcheck=Kcheck)
        cur_min = float(np.min(sc))
        n_p = len(p_cur)
        J = np.zeros((Kcheck + 1, n_p))
        for i in range(n_p):
            dp = 1e-6 * max(1e-5, abs(p_cur[i]))
            p2 = p_cur.copy(); p2[i] += dp
            ts2 = np.concatenate([[p2[0]], 1.0 - p2[1:]])
            ts2 = np.maximum.accumulate(np.clip(ts2, 1e-6, 1.0 - 1e-9))
            sc2, _ = eval_finite_R_policy(ts2, Kcheck=Kcheck)
            J[:, i] = (sc2 - sc) / dp
        scales = np.array([0.2] + [max(1e-4, p_cur[i]) for i in range(1, n_p)])
        c_lp = np.zeros(n_p + 1); c_lp[-1] = -1.0
        A_ub = np.hstack([-J, np.ones((Kcheck + 1, 1))])
        b_ub = sc.copy()
        # Monotonicity on u = p[1:]: u[i] <= u[i-1]
        if n_p > 2:
            M_rows = np.zeros((n_p - 2, n_p + 1))
            M_rhs = np.zeros(n_p - 2)
            for i in range(1, n_p - 1):
                M_rows[i - 1, 1 + i] = 1.0
                M_rows[i - 1, i] = -1.0
                M_rhs[i - 1] = max(0.0, p_cur[i] - p_cur[1 + i] - 1e-10)
            A_ub = np.vstack([A_ub, M_rows])
            b_ub = np.concatenate([b_ub, M_rhs])
        bounds = []
        for i in range(n_p):
            lo = -tr * scales[i]; hi = tr * scales[i]
            if i == 0:
                lo = max(lo, 0.05 - p_cur[0]); hi = min(hi, 0.8 - p_cur[0])
            else:
                lo = max(lo, 1e-7 - p_cur[i]); hi = min(hi, 0.6 - p_cur[i])
            if lo > hi: lo = hi = 0.5 * (lo + hi)
            bounds.append((lo, hi))
        bounds.append((None, None))
        res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            break
        p_new = p_cur + res.x[:n_p]
        ts_n = np.concatenate([[p_new[0]], 1.0 - p_new[1:]])
        if np.any(np.diff(ts_n) < -1e-9) or ts_n[-1] >= 1.0 or ts_n[0] <= 0.0:
            tr *= 0.4
            continue
        ts_n = np.maximum.accumulate(ts_n)
        sc_n, _ = eval_finite_R_policy(ts_n, Kcheck=Kcheck)
        if float(np.min(sc_n)) > cur_min + 1e-12:
            p_cur = np.concatenate([[ts_n[0]], 1.0 - ts_n[1:]])
            tr = min(0.1, tr * 1.4)
        else:
            tr *= 0.4
            if tr < 1e-7:
                break
    ts_f = np.concatenate([[p_cur[0]], 1.0 - p_cur[1:]])
    sc_f, _ = eval_finite_R_policy(ts_f, Kcheck=max(Kcheck, 150))
    return 1.0 / float(np.min(sc_f)), ts_f.tolist()


# ==============================================================================
# 3. RUN COMPUTATIONS & GENERATE ALL 4 PUBLICATION FIGURES
# ==============================================================================
def main():
    t0 = time.time()
    tables_path = os.path.join(CODE_DIR, "tables_data.json")
    if os.path.exists(tables_path):
        with open(tables_path, "r", encoding="utf-8") as f:
            cached = json.load(f)
        finite_n_results = cached["finite_n"]
        finite_R_results = cached["finite_R"]
        print("=== 1 & 2. Loaded cached finite-n and finite-R tables from tables_data.json ===", flush=True)
    else:
        print("=== 1. Computing Exact Finite-n Rank-Based Minimax Table ===", flush=True)
        n_list = [1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 40, 50, 70, 90, 120]
        finite_n_results = []
        for n in n_list:
            c_val, A_val, supp = solve_exact_finite_n(n)
            finite_n_results.append({"n": n, "c_n_rank": c_val, "A_n_rank": A_val, "support": supp})
            print(f"  n={n:3d}: c_n^rank = {c_val:.10f}, A_n = {A_val:.10f}, supp_k = {[k for k, _ in supp]}", flush=True)

        print("\n=== 2. Computing Optimal Finite-R-Threshold Ratios c^(R) ===", flush=True)
        R_list = [1, 2, 3, 4, 5, 8, 12, 20, 35]
        finite_R_results = []
        for R in R_list:
            cR, tsR = optimize_finite_R(R, Kcheck=max(80, 2 * R + 30))
            finite_R_results.append({"R": R, "c_R": cR, "t1": tsR[0], "tR": tsR[-1]})
            print(f"  R={R:2d}: c^(R) = {cR:.10f} (t_1={tsR[0]:.6f}, t_R={tsR[-1]:.6f})", flush=True)

        with open(tables_path, "w", encoding="utf-8") as f:
            json.dump({"finite_n": finite_n_results, "finite_R": finite_R_results}, f, indent=2)

    print("\n=== 3. Generating 4 Publication-Grade PDF Figures ===", flush=True)

    # --- FIGURE 1: Survival curve q(t) & quadratic threshold scaling r^2(1 - t_r) ---
    # Compute exact q(t) on [0, 1] for our certified policy
    R_plot = 300
    ts_full = TS_CERT + [1.0 - ALPHA_CERT / ((r + BETA_CERT) ** 2) for r in range(len(TS_CERT) + 1, R_plot + 1)]
    pts = [0.0] + ts_full
    q_pts = [0.0, ts_full[0]]
    D_pts = [0.0]
    for r in range(1, R_plot):
        a, b = pts[r], pts[r + 1]
        qa = q_pts[-1]
        Dr = qa - a / (r + 1.0)
        D_pts.append(Dr)
        qb = b / (r + 1.0) + np.exp(r * np.log(a / b)) * Dr
        q_pts.append(qb)

    t_grid_q = [0.0, ts_full[0]]
    q_grid_q = [0.0, ts_full[0]]
    for r in range(1, 150):
        a, b = pts[r], pts[r + 1]
        n_s = 60 if r == 1 else 6
        us = np.linspace(a, b, n_s)[1:]
        qs = us / (r + 1.0) + np.exp(r * np.log(a / us)) * D_pts[r]
        t_grid_q.extend(us.tolist())
        q_grid_q.extend(qs.tolist())

    # Compare with Chen et al. 2-threshold policy [0.296151, 0.805018]
    tc1, tc2 = 0.296151, 0.805018
    t_ch = np.concatenate([np.linspace(0, tc1, 30), np.linspace(tc1, tc2, 60), np.linspace(tc2, 1.0, 60)])
    q_ch = np.zeros_like(t_ch)
    qc1 = tc1
    qc2 = tc2 / 2.0 + (tc1 / tc2) * (tc1 / 2.0)
    for idx, t in enumerate(t_ch):
        if t <= tc1: q_ch[idx] = t
        elif t <= tc2: q_ch[idx] = t / 2.0 + (tc1 / t) * (tc1 / 2.0)
        else: q_ch[idx] = t / 3.0 + ((tc2 / t) ** 2) * (qc2 - tc2 / 3.0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9))
    ax1.plot(t_grid_q, q_grid_q, color="#1f4e79", lw=2.0, label=r"Certified infinite-threshold $q(t)$")
    ax1.plot(t_ch, q_ch, color="#c0392b", lw=1.5, ls="--", label=r"Chen et al. 2-threshold $q_{\mathrm{2th}}(t)$")
    ax1.axvline(ts_full[0], color="#1f4e79", ls=":", lw=1.0, alpha=0.7)
    ax1.axvline(ts_full[1], color="#1f4e79", ls=":", lw=1.0, alpha=0.7)
    ax1.text(ts_full[0] + 0.015, 0.12, r"$t_1 \approx 0.3602$", color="#1f4e79", fontsize=8.5)
    ax1.text(0.84, 0.30, r"$t_2 \approx 0.9768$", color="#1f4e79", fontsize=8.5)
    ax1.set_xlabel(r"Arrival time $t$")
    ax1.set_ylabel(r"Seller-averaged survival $q(t)$")
    ax1.set_title(r"(a) Survival trajectory $q(t)$ and boundary layer")
    ax1.set_xlim(0, 1.02)
    ax1.set_ylim(0, 0.62)
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Inset zoom near t = 1
    axins = ax1.inset_axes([0.14, 0.56, 0.38, 0.37])
    mask_z = np.array(t_grid_q) >= 0.974
    axins.plot(np.array(t_grid_q)[mask_z], np.array(q_grid_q)[mask_z], color="#1f4e79", lw=1.8)
    axins.axhline(1.0 - A_STAR_EST, color="#27ae60", ls=":", lw=1.1)
    axins.set_xlim(0.974, 1.001)
    axins.set_ylim(0.425, 0.565)
    axins.set_title(r"Boundary layer $t \in [0.974, 1]$", fontsize=7.5)
    axins.tick_params(labelsize=7)
    axins.grid(True, alpha=0.25)

    # Right panel: r^2 (1 - t_r) for r = 2..65
    rs_p = np.arange(2, 66)
    vals_r2 = np.array([(r ** 2) * (1.0 - ts_full[r - 1]) for r in rs_p])
    ax2.plot(rs_p[:44], vals_r2[:44], "o-", ms=3.2, color="#1f4e79", lw=1.4, label=r"Optimized prefix ($2 \leq r \leq 45$)")
    ax2.plot(rs_p[44:], vals_r2[44:], "-", color="#2e8b57", lw=2.0, label=r"Analytic tail $1 - \alpha/(r+\beta)^2$ ($r > 45$)")
    ax2.axhline(ALPHA_STAR, color="#c0392b", ls="--", lw=1.3, label=rf"Optimal asymptote $\alpha^* = A^*/(1-A^*) \approx {ALPHA_STAR:.4f}$")
    ax2.axhline(ALPHA_CERT, color="#2e8b57", ls=":", lw=1.2, label=rf"Certified tail $\alpha = {ALPHA_CERT:.3f} < \alpha^*$")
    ax2.set_xlabel(r"Rank threshold index $r$")
    ax2.set_ylabel(r"Scaled gap $r^2 (1 - t_r)$")
    ax2.set_title(r"(b) Quadratic threshold scaling $1 - t_r \sim \alpha / r^2$")
    ax2.set_xlim(1, 66)
    ax2.set_ylim(0.0, 1.42)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_thresholds_and_q.pdf"))
    plt.close(fig)

    # --- FIGURE 2: Optimal Adversary Cubic Tail & Dual Bellman ODE ---
    # Compute smooth Bellman v(t) and g_r(t) for MU_RATIONAL!
    active_mu = [(k, (m / D_MU) * (k + 1.0) / k) for k, m in MU_RATIONAL]
    def g_r_num(r, t_arr):
        out = np.zeros_like(t_arr, dtype=float)
        for k, wk in active_mu:
            if k >= r:
                out += wk * betainc(r, k - r + 1, t_arr)
        return out

    # Solve smooth backward Bellman ODE on fine grid for plotting v(t)
    t_b = np.unique(np.concatenate([
        np.linspace(0.0, 0.974, 250),
        np.linspace(0.974, 0.996, 300),
        np.linspace(0.996, 1.0, 200),
    ]))
    v_b = np.zeros_like(t_b)
    for i in range(len(t_b) - 2, -1, -1):
        t_hi, t_lo = t_b[i + 1], t_b[i]
        t_mid = 0.5 * (t_hi + t_lo)
        if t_mid < 1e-6:
            v_b[i] = v_b[i + 1]
            continue
        # Evaluate sum_{r=1}^{650} (g_r(t_mid) - v)_+
        def rhs_v(tm, vv):
            if tm < 1e-6:
                return 0.0
            s = 0.0
            for r in range(1, 60):
                gr = 0.0
                for k, wk in active_mu:
                    if k >= r:
                        gr += wk * float(betainc(r, k - r + 1, tm))
                if gr > vv:
                    s += (gr - vv)
                else:
                    break
            return s / tm
        dt = t_hi - t_lo
        k1 = rhs_v(t_hi, v_b[i + 1])
        k2 = rhs_v(t_mid, v_b[i + 1] + 0.5 * dt * k1)
        k3 = rhs_v(t_mid, v_b[i + 1] + 0.5 * dt * k2)
        k4 = rhs_v(t_lo, v_b[i + 1] + dt * k3)
        v_b[i] = v_b[i + 1] + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9))
    # Left panel: Dual adversary density vs cubic law (use consecutive points k=4..19 plus bin-normalized sparse tail!)
    ks_mu = [k for k, _ in MU_RATIONAL if k >= 4]
    ws_mu = [m / D_MU for k, m in MU_RATIONAL if k >= 4]
    # Bin width dk for density estimate:
    dks = []
    for i, k in enumerate(ks_mu):
        if i == 0: dk = 1.0
        elif i == len(ks_mu) - 1: dk = ks_mu[i] - ks_mu[i - 1]
        else: dk = 0.5 * (ks_mu[i + 1] - ks_mu[i - 1])
        dks.append(dk)
    dens_mu = [w / dk for w, dk in zip(ws_mu, dks)]
    S_inf = sum((k + 1.0) * (m / D_MU) for k, m in MU_RATIONAL)
    C_cubic = 2.0 * S_inf * ALPHA_STAR
    k_line = np.logspace(np.log10(4), np.log10(650), 200)
    ax1.loglog(ks_mu, dens_mu, "o", ms=4.2, color="#1f4e79", label=r"Certified adversary density $\mu_k / \Delta k$ ($k \geq 4$)")
    ax1.loglog(k_line, C_cubic / (k_line ** 3), "--", color="#c0392b", lw=1.6,
               label=rf"Theoretical cubic tail $\frac{{2 S_\infty A^*}}{{(1-A^*) k^3}}$ ($2S_\infty \alpha^* \approx {C_cubic:.2f}$)")
    ax1.set_xlabel(r"Adversary support index $k$ (log scale)")
    ax1.set_ylabel(r"Probability density $\mu_k / \Delta k$ (log scale)")
    ax1.set_title(r"(a) Optimal adversary support $\{1\} \cup \{k \geq 4\}$ and $k^{-3}$ tail")
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)
    ax1.text(8, 2.2e-2, r"Point mass $\mu_1 \approx 0.9568$" + "\n" + r"$k=2,3$ strictly slack ($\mu_2=\mu_3=0$)",
             fontsize=8, bbox=dict(boxstyle="round,pad=0.3", fc="#f8f9fa", ec="#bdc3c7"))

    # Right panel: Dual Bellman v(t) vs g_r(t)
    ax2.plot(t_b, v_b, color="#1f4e79", lw=2.2, label=r"Bellman dual $v(t)$")
    ax2.plot(t_b, g_r_num(1, t_b), color="#c0392b", lw=1.4, ls="--", label=r"$g_1(t)$")
    ax2.plot(t_b, g_r_num(2, t_b), color="#e67e22", lw=1.2, ls="-.", label=r"$g_2(t)$")
    ax2.plot(t_b, g_r_num(4, t_b), color="#27ae60", lw=1.2, ls=":", label=r"$g_4(t)$")
    ax2.axvline(ts_full[0], color="#7f8c8d", ls=":", lw=0.9)
    ax2.set_xlabel(r"Arrival time $t$")
    ax2.set_ylabel(r"Dual value / marginal reward")
    ax2.set_title(r"(b) Backward Bellman ODE $v(t)$ and crossings $g_r(t_r)=v(t_r)$")
    ax2.set_xlim(0, 1.01)
    ax2.set_ylim(0, 2.15)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Zoom inset on boundary layer [0.974, 0.992]
    axins2 = ax2.inset_axes([0.16, 0.14, 0.43, 0.37])
    tz = np.linspace(0.974, 0.993, 200)
    vz = np.interp(tz, t_b, v_b)
    axins2.plot(tz, vz, color="#1f4e79", lw=1.8)
    for rr, col in [(2, "#e67e22"), (4, "#27ae60"), (6, "#8e44ad"), (10, "#16a085")]:
        axins2.plot(tz, g_r_num(rr, tz), lw=1.1, ls="--", color=col)
    axins2.set_xlim(0.974, 0.993)
    axins2.set_ylim(0.008, 0.058)
    axins2.set_title(r"Crossings $r=2,4,6,10$", fontsize=7.5)
    axins2.tick_params(labelsize=7)
    axins2.grid(True, alpha=0.22)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_adversary_and_dual.pdf"))
    plt.close(fig)

    # --- FIGURE 3: Finite-n Monotonicity & Finite-R Threshold Convergence ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9))
    ns = [d["n"] for d in finite_n_results]
    cns = [d["c_n_rank"] for d in finite_n_results]
    ax1.plot(ns, cns, "o-", ms=4.0, color="#1f4e79", lw=1.8, label=r"Exact finite-$n$ optimum $c_n^{\mathrm{rank}}$")
    ax1.axhline(C_STAR_EST, color="#27ae60", ls="--", lw=1.5, label=r"Certified limit $c^*_{\mathrm{rank}} \approx 1.767170$")
    ax1.axhline(1.76159416, color="#7f8c8d", ls=":", lw=1.3, label=r"$k=1$ bound $2e^2/(e^2+1) \approx 1.76159$")
    ax1.set_xlabel(r"Number of buyers $n$")
    ax1.set_ylabel(r"Weak competitive ratio $c_n^{\mathrm{rank}}$")
    ax1.set_title(r"(a) Monotone convergence $c_1^{\mathrm{rank}} \leq c_2^{\mathrm{rank}} \leq \cdots \uparrow c^*_{\mathrm{rank}}$")
    ax1.set_xlim(0, 125)
    ax1.set_ylim(1.45, 1.79)
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Right panel: Finite-R convergence
    Rs = [d["R"] for d in finite_R_results]
    cRs = [d["c_R"] for d in finite_R_results]
    ax2.plot(Rs, cRs, "s-", ms=4.5, color="#c0392b", lw=1.8, label=r"Best $R$-threshold ratio $c^{(R)}$")
    ax2.axhline(C_STAR_EST, color="#27ae60", ls="--", lw=1.5, label=r"Certified infinite-threshold $c^*_{\mathrm{rank}} \approx 1.767170$")
    ax2.annotate(r"Chen et al. ($R=2$)" + "\n" + r"$c^{(2)} \approx 1.83683$",
                 xy=(2, 1.83683), xytext=(8, 1.885),
                 arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.1),
                 fontsize=8.5, color="#c0392b")
    ax2.set_xlabel(r"Number of rank thresholds $R$")
    ax2.set_ylabel(r"Competitive ratio $c^{(R)}$")
    ax2.set_title(r"(b) Suboptimality of finite-$R$ threshold policies")
    ax2.set_xlim(0, 37)
    ax2.set_ylim(1.755, 2.015)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_finite_n_and_R_conv.pdf"))
    plt.close(fig)

    # --- FIGURE 4: Primal Performance Profile & Analytic Tail Certificate ---
    # Fast accurate evaluation of scaled[k] for k=1..450 using certified policy
    Kplot = 450
    ts_ev = TS_CERT + [1.0 - ALPHA_CERT / ((r + BETA_CERT) ** 2) for r in range(len(TS_CERT) + 1, Kplot + 1)]
    pts_e = [0.0] + ts_ev
    q_e = [0.0, ts_ev[0]]
    D_e = [0.0]
    for r in range(1, Kplot):
        a, b = pts_e[r], pts_e[r + 1]
        Dr = q_e[-1] - a / (r + 1.0)
        D_e.append(Dr)
        q_e.append(b / (r + 1.0) + np.exp(r * np.log(a / b)) * Dr)
    # Exact q(1) from certified output
    q1_val = 0.4341237011
    P_inf = 1.0 - q1_val

    int_q_e = np.zeros(Kplot + 1)
    for r in range(1, Kplot):
        a, b = pts_e[r], pts_e[r + 1]
        t1 = (b * b - a * a) / (2.0 * (r + 1.0))
        t2 = D_e[r] * a * np.log(b / a) if r == 1 else D_e[r] * (a / (r - 1.0)) * (1.0 - np.exp((r - 1) * np.log(a / b)))
        int_q_e[r] = t1 + t2
    int_q_e[Kplot] = q1_val * (1.0 - ts_ev[-1])
    suf_q_e = np.cumsum(int_q_e[::-1])[::-1]

    lgf_e = gammaln(np.arange(Kplot + 2, dtype=float) + 1.0)
    P_e = np.zeros(Kplot + 1)
    for k in range(1, Kplot + 1):
        P_e[k] = k * suf_q_e[k]
    for r in range(1, Kplot):
        a, b = pts_e[r], pts_e[r + 1]
        mid = 0.5 * (a + b); half = 0.5 * (b - a)
        u = mid + half * GX20
        qu = u / (r + 1.0) + np.exp(r * np.log(a / u)) * D_e[r]
        wt = half * GW20 * (qu / u)
        log_u = np.log(u); log_om = np.log(1.0 - u)
        ks = np.arange(r + 1, Kplot + 1)
        mu_Y = ks * (1.0 - a)
        act = (ks - r) < (mu_Y + 12.0 * np.sqrt(mu_Y + 1.0) + 25.0)
        contrib = np.full(len(ks), r * float(np.sum(wt)))
        if np.any(act):
            ka = ks[act]
            max_d = int(min(r, np.max(np.ceil(ka * (1.0 - a) + 12.0 * np.sqrt(ka * (1.0 - a) + 1.0) + 25.0 - (ka - r)))))
            if max_d >= 1:
                ds = np.arange(1, max_d + 1, dtype=int)
                js = r - ds
                ys = ka[:, None] - js[None, :]
                lp = (lgf_e[ka][:, None, None] - lgf_e[js][None, :, None] - lgf_e[ys][:, :, None]
                      + js[None, :, None] * log_u[None, None, :] + ys[:, :, None] * log_om[None, None, :])
                sub = np.sum(ds[None, :, None] * np.exp(np.maximum(lp, -700.0)), axis=1)
                contrib[act] -= sub @ wt
        P_e[r + 1:Kplot + 1] += contrib

    ks_all = np.arange(1, Kplot + 1)
    scaled_all = ((ks_all + 1.0) / ks_all) * P_e[1:]
    Dk_actual = (P_inf - P_e[1:]) * (ks_all + 1.0)

    # Closed-form analytic upper bound on (k+1) D_k for k >= 150
    ks_t = np.arange(150, Kplot + 1, dtype=float)
    delta_kt = ALPHA_CERT / ((ks_t + BETA_CERT) ** 2)
    Lam_kt = (2.0 * ALPHA_CERT) / ((1.0 - delta_kt) * (ks_t + BETA_CERT))
    B_tail = (
        (1.0 - ts_ev[0]) ** (ks_t + 1.0)
        + (ks_t + 1.0) * 16.0 * (np.e ** 2) * (ALPHA_CERT ** 3) / (ks_t ** 4)
        + q1_val * ALPHA_CERT * (1.0 + 1.0 / (ks_t + BETA_CERT) + 2.0 * delta_kt / (1.0 - delta_kt))
        + q1_val * 2.0 * (ALPHA_CERT ** 2) / (((1.0 - delta_kt) ** 2) * (1.0 - Lam_kt / 3.0) * (ks_t + BETA_CERT))
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 3.9))
    ax1.semilogx(ks_all, scaled_all, "-", color="#1f4e79", lw=1.8, label=r"Scaled guarantee $\frac{k+1}{k} P_k$")
    ax1.semilogx([1, 2, 3, 4], scaled_all[:4], "o", ms=4.5, color="#c0392b", label=r"$k=1,4$ active; $k=2,3$ strictly slack")
    ax1.axhline(P_inf, color="#27ae60", ls="--", lw=1.4, label=rf"Limiting plateau $1 - q(1) \approx {P_inf:.7f}$")
    ax1.annotate(r"$k=2$ slack", xy=(2, scaled_all[1]), xytext=(3.0, 0.56735),
                 arrowprops=dict(arrowstyle="->", lw=0.9, color="#c0392b"), fontsize=8, color="#c0392b")
    ax1.annotate(r"$k=3$ slack", xy=(3, scaled_all[2]), xytext=(5.5, 0.56655),
                 arrowprops=dict(arrowstyle="->", lw=0.9, color="#c0392b"), fontsize=8, color="#c0392b")
    ax1.set_xlabel(r"Adversary parameter $k$ (log scale)")
    ax1.set_ylabel(r"Normalized guarantee $\frac{k+1}{k} P_k$")
    ax1.set_title(r"(a) Performance profile across all $k \geq 1$")
    ax1.set_xlim(0.9, 500)
    ax1.set_ylim(0.56575, 0.56775)
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

    ax2.plot(ks_t, B_tail, "-", color="#c0392b", lw=1.8, label=r"Closed-form analytic bound on $(k+1) D_k$")
    ax2.plot(ks_all[149:], Dk_actual[149:], "--", color="#1f4e79", lw=1.6, label=r"Exact $(k+1) D_k = (k+1)(1-q(1)-P_k)$")
    ax2.axhline(P_inf, color="#27ae60", ls="-.", lw=1.5, label=rf"Threshold $1 - q(1) \approx {P_inf:.5f}$")
    ax2.axhline(ALPHA_CERT * q1_val, color="#7f8c8d", ls=":", lw=1.2, label=rf"Asymptote $\alpha q(1) \approx {ALPHA_CERT*q1_val:.5f}$")
    ax2.axvline(361, color="#27ae60", ls=":", lw=1.1)
    ax2.text(366, 0.5600, r"$k \geq 361$" + "\ncertified", color="#27ae60", fontsize=8.5,
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#27ae60", alpha=0.9))
    ax2.set_xlabel(r"Adversary parameter $k$")
    ax2.set_ylabel(r"Scaled tail deficit $(k+1) D_k$")
    ax2.set_title(r"(b) Analytic tail certification for all $k \geq 361$")
    ax2.set_xlim(150, 450)
    ax2.set_ylim(0.556, 0.573)
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_primal_profile_and_tail.pdf"))
    plt.close(fig)

    print(f"All 4 PDF figures generated in {FIG_DIR} ({time.time()-t0:.1f}s total)!", flush=True)


if __name__ == "__main__":
    main()
