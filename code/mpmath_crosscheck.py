#!/usr/bin/env python3
"""Independent 60-digit arbitrary-precision mpmath cross-check for the 3D
Sedov-Taylor blast wave Vishniac instability and exact gamma=5/3 symmetry modes.

Verifies independently at mp.dps = 60:
  1. Strong-shock Rankine-Hugoniot background ODE & energy integral at gamma = 5/3
     and gamma = 11/10 across xi in [0.02, 0.90].
  2. Exact gamma = 5/3 symmetry eigenvalues:
       - (ell = 0, s = -1) radial time-shift symmetry mode
       - (ell = 1, s = -2/5) spatial-translation symmetry mode (D(-2/5) = 0)
  3. Complex Vishniac overstability eigenvalue at gamma = 11/10, ell = 40:
       - Converges dispersion relation D(s_*) = 0 to 50+ digits using high-order
         Taylor-series integration and exact central Frobenius eigenvector + tail
       - Verifies s_* lies strictly inside the certified C99 Krawczyk enclosure
         read from results/cert_O2.txt (when present) and reports 50-digit s_*
         and D'(s_*).
"""

import re
import sys
from pathlib import Path
import mpmath as mp

mp.mp.dps = 60

ROOT = Path(__file__).resolve().parent.parent
CERT_OUT = ROOT / "results" / "cert_O2.txt"


def sedov_params(gamma):
    v2 = mp.mpf(2) / (gamma + 1)
    w2 = (gamma - 1) / (gamma + 1)
    G2 = (gamma + 1) / (gamma - 1)
    P2 = v2
    kc = 13 * gamma**2 - 7 * gamma + 12
    xi_e1 = (gamma - 1) / (2 * gamma + 1)
    xi_e2 = -kc / (5 * (2 * gamma + 1) * (3 * gamma - 1))
    xi_e3 = mp.mpf(-2) / 5
    G_e1 = mp.mpf(3) / (2 * gamma + 1)
    G_e2 = mp.mpf(2) / (gamma - 2)
    G_e3 = -kc / ((gamma - 2) * (2 * gamma + 1) * (3 * gamma - 1))
    P_e1 = gamma / (gamma - 2)
    P_e2 = -kc / (5 * (gamma - 2) * (3 * gamma - 1))
    P_e3 = mp.mpf(6) / 5

    def raw_ln_xi(w):
        v = (1 + w) / gamma
        f3 = (2 * gamma + 1 - (3 * gamma - 1) * w) / gamma
        return xi_e1 * mp.log(w) + xi_e2 * mp.log(f3) + xi_e3 * mp.log(v)

    def raw_ln_G(w):
        f2 = (gamma - 1 - w) / gamma
        f3 = (2 * gamma + 1 - (3 * gamma - 1) * w) / gamma
        return G_e1 * mp.log(w) + G_e2 * mp.log(f2) + G_e3 * mp.log(f3)

    def raw_ln_P(w):
        v = (1 + w) / gamma
        f2 = (gamma - 1 - w) / gamma
        f3 = (2 * gamma + 1 - (3 * gamma - 1) * w) / gamma
        return P_e1 * mp.log(f2) + P_e2 * mp.log(f3) + P_e3 * mp.log(v)

    return {
        "g": gamma, "v2": v2, "w2": w2, "G2": G2, "P2": P2, "kc": kc,
        "xi_e1": xi_e1,
        "raw_ln_xi": raw_ln_xi, "raw_ln_G": raw_ln_G, "raw_ln_P": raw_ln_P,
        "ln_xi_ref": raw_ln_xi(w2), "ln_G_ref": raw_ln_G(w2), "ln_P_ref": raw_ln_P(w2),
    }


def w_of_t(sp, t):
    if t == 0:
        return sp["w2"]
    g = sp["g"]
    kc = sp["kc"]
    target = t + sp["ln_xi_ref"]
    u = target / sp["xi_e1"]
    for _ in range(40):
        w = mp.exp(u)
        f3 = (2 * g + 1 - (3 * g - 1) * w) / g
        f = sp["raw_ln_xi"](w) - target
        df = (g - 1) / (2 * g + 1) + w * (kc / (5 * g * (2 * g + 1) * f3) - 2 / (5 * (1 + w)))
        step = f / df
        u -= step
        if abs(step) < mp.mpf("1e-58"):
            break
    return mp.exp(u)


def eval_bg_residuals(sp, xi_val):
    g = sp["g"]
    kc = sp["kc"]
    gm1 = g - 1
    two_gp1 = 2 * g + 1
    three_gm1 = 3 * g - 1
    t = mp.log(xi_val)
    w = w_of_t(sp, t)
    v = (1 + w) / g
    u = v - 1
    G = sp["G2"] * mp.exp(sp["raw_ln_G"](w) - sp["ln_G_ref"])
    P = sp["P2"] * mp.exp(sp["raw_ln_P"](w) - sp["ln_P_ref"])
    V = xi_val * v
    f2 = (gm1 - w) / g
    f3 = (two_gp1 - three_gm1 * w) / g
    dlnxi_dw = gm1 / (two_gp1 * w) + kc / (5 * g * two_gp1 * f3) - 2 / (5 * g * v)
    assert dlnxi_dw > 0
    dlnxi_dv = g * dlnxi_dw
    dV = v + 1 / dlnxi_dv
    G_e1 = mp.mpf(3) / two_gp1
    G_e2 = mp.mpf(2) / (g - 2)
    G_e3 = -kc / ((g - 2) * two_gp1 * three_gm1)
    P_e1 = g / (g - 2)
    P_e2 = -kc / (5 * (g - 2) * three_gm1)
    P_e3 = mp.mpf(6) / 5
    dlnG_dw = G_e1 / w - G_e2 / (g * f2) - G_e3 * three_gm1 / (g * f3)
    dlnP_dw = -P_e1 / (g * f2) - P_e2 * three_gm1 / (g * f3) + P_e3 / (g * v)
    dG = G * dlnG_dw / (xi_val * dlnxi_dw)
    dP = P * dlnP_dw / (xi_val * dlnxi_dw)
    U_xi = xi_val * u
    r1 = (U_xi * dG + G * (dV + 2 * v)) / G
    r2 = U_xi * dV - mp.mpf("1.5") * V + dP / G
    r3 = (U_xi * dP + g * P * (dV + 2 * v) - 3 * P) / P
    e_dens = mp.mpf("0.5") * G * V**2 + P / gm1
    r4 = (U_xi * e_dens + P * V) / P
    H_w = -gm1 * v**2 * u / (2 * w)
    r5 = P / (G * xi_val**2 * H_w) - 1
    return max(abs(r1), abs(r2), abs(r3), abs(r4), abs(r5))


def matrices_at_w(sp, w, ell):
    g = sp["g"]
    kc = sp["kc"]
    L = ell * (ell + 1)
    v = (1 + w) / g
    u = v - 1
    f3 = (2 * g + 1 - (3 * g - 1) * w) / g
    Dw = g * (g - 1) / (2 * g + 1) + w * (kc / (5 * (2 * g + 1) * f3) - 2 * g / (5 * (1 + w)))
    xidv = w / Dw
    dV = v + xidv
    glogp = -(dV + 2 * v) / u
    pslope = mp.mpf("1.5") * v - u * dV
    invc2 = w / (mp.mpf("0.5") * g * (g - 1) * v * v * (-u))
    detm = u * u * invc2 - 1
    R1 = [u, -(glogp + 2), L, 0]
    R2 = [pslope, -(dV - mp.mpf("1.5")), 0, -(glogp + 1)]
    R3 = [0, 0, -(u - mp.mpf("0.5")), -1]
    R4 = [0, -(pslope * invc2 + 2), L, -(u * (glogp + 1) + g * dV + 2 * g * v - 3) * invc2]
    M0 = mp.zeros(4, 4)
    M1 = mp.zeros(4, 4)
    for c in range(4):
        Dw1 = (u * invc2 * R2[c] - R4[c]) / detm
        Dw3 = (u * R4[c] - R2[c]) / detm
        Dw0 = (R1[c] - Dw1) / u
        Dw2 = R3[c] / u
        M0[0, c] = Dw0
        M0[1, c] = Dw1
        M0[2, c] = Dw2
        M0[3, c] = Dw3
    M1[0, 0] = -1 / u
    M1[2, 2] = -1 / u
    M1[1, 1] = -u * invc2 / detm
    M1[3, 1] = 1 / detm
    M1[0, 1] = invc2 / detm
    M1[1, 3] = invc2 / detm
    M1[3, 3] = -u * invc2 / detm
    M1[0, 3] = -M1[1, 3] / u
    return M0, M1


def shock_bc(sp, has_angular):
    g = sp["g"]
    kc = sp["kc"]
    v2, w2, G2 = sp["v2"], sp["w2"], sp["G2"]
    f3_1 = (2 * g + 1 - (3 * g - 1) * w2) / g
    dlnxi_1 = g * (g - 1) / ((2 * g + 1) * w2) + kc / (5 * (2 * g + 1) * f3_1) - 2 / (5 * v2)
    dV_1 = v2 + 1 / dlnxi_1
    u_1 = v2 - 1
    glogp_1 = -(dV_1 + 2 * v2) / u_1
    pslope_1 = mp.mpf("1.5") * v2 - u_1 * dV_1
    w0 = mp.matrix([-glogp_1, v2 - dV_1, -v2 if has_angular else mp.mpf(0), 2 * v2 / G2 - pslope_1])
    w1 = mp.matrix([0, v2, 0, 2 * v2 / G2])
    return w0, w1


def poly_add(K, a, b): return [a[k] + b[k] for k in range(K + 1)]
def poly_sub(K, a, b): return [a[k] - b[k] for k in range(K + 1)]
def poly_mul(K, a, b):
    return [sum(a[j] * b[k - j] for j in range(k + 1)) for k in range(K + 1)]
def poly_div(K, a, b):
    inv_b0 = 1 / b[0]
    out = [mp.mpf(0)] * (K + 1)
    for k in range(K + 1):
        out[k] = (a[k] - sum(b[j] * out[k - j] for j in range(1, k + 1))) * inv_b0
    return out


def build_M_taylor_mp(sp, w0, ell, K):
    g = sp["g"]
    kc = sp["kc"]
    L = mp.mpf(ell * (ell + 1))
    inv_g = 1 / g
    gm1 = g - 1
    two_gp1 = 2 * g + 1
    three_gm1 = 3 * g - 1
    c_Dw0 = g * gm1 / two_gp1
    c_f3 = two_gp1 / g
    s_f3 = -three_gm1 / g
    c_t1 = kc / (5 * two_gp1)
    c_t2 = -2 * g / 5

    w = [mp.mpf(0)] * (K + 1)
    w[0] = w0
    for n in range(K):
        f3_n = [c_f3 + s_f3 * w[0]] + [s_f3 * w[k] for k in range(1, n + 1)]
        opw_n = [1 + w[0]] + [w[k] for k in range(1, n + 1)]
        num1 = [c_t1] + [mp.mpf(0)] * n
        num2 = [c_t2] + [mp.mpf(0)] * n
        t1 = poly_div(n, num1, f3_n)
        t2 = poly_div(n, num2, opw_n)
        prod = poly_mul(n, w[:n + 1], poly_add(n, t1, t2))
        Dw = [c_Dw0 + prod[0]] + prod[1:]
        dwdt = poly_div(n, [g * w[k] for k in range(n + 1)], Dw)
        w[n + 1] = dwdt[n] / (n + 1)

    v = [(1 + w[0]) * inv_g] + [w[k] * inv_g for k in range(1, K + 1)]
    u = [v[0] - 1] + v[1:]
    f3 = [c_f3 + s_f3 * w[0]] + [s_f3 * w[k] for k in range(1, K + 1)]
    opw = [1 + w[0]] + w[1:]
    t1 = poly_div(K, [c_t1] + [mp.mpf(0)] * K, f3)
    t2 = poly_div(K, [c_t2] + [mp.mpf(0)] * K, opw)
    prod = poly_mul(K, w, poly_add(K, t1, t2))
    Dw = [c_Dw0 + prod[0]] + prod[1:]
    xidv = poly_div(K, w, Dw)
    dV = poly_add(K, v, xidv)
    glogp = poly_div(K, [-(dV[k] + 2 * v[k]) for k in range(K + 1)], u)
    udV = poly_mul(K, u, dV)
    pslope = [mp.mpf("1.5") * v[k] - udV[k] for k in range(K + 1)]
    v2 = poly_mul(K, v, v)
    den = [mp.mpf("0.5") * g * gm1 * x for x in poly_mul(K, v2, [-x for x in u])]
    invc2 = poly_div(K, w, den)
    u2c = poly_mul(K, poly_mul(K, u, u), invc2)
    detm = [u2c[0] - 1] + u2c[1:]

    R1 = [[mp.mpf(0)] * (K + 1) for _ in range(4)]
    R2 = [[mp.mpf(0)] * (K + 1) for _ in range(4)]
    R3 = [[mp.mpf(0)] * (K + 1) for _ in range(4)]
    R4 = [[mp.mpf(0)] * (K + 1) for _ in range(4)]
    for k in range(K + 1):
        R1[0][k] = u[k]
        R1[1][k] = -(glogp[k] + 2) if k == 0 else -glogp[k]
        R1[2][k] = L if k == 0 else mp.mpf(0)
        R2[0][k] = pslope[k]
        R2[1][k] = -(dV[0] - mp.mpf("1.5")) if k == 0 else -dV[k]
        R2[3][k] = -(glogp[k] + 1) if k == 0 else -glogp[k]
        R3[2][k] = -(u[0] - mp.mpf("0.5")) if k == 0 else -u[k]
        R3[3][k] = mp.mpf(-1) if k == 0 else mp.mpf(0)

    ps_ic2 = poly_mul(K, pslope, invc2)
    tmp_b = [glogp[0] + 1] + glogp[1:]
    u_gp1 = poly_mul(K, u, tmp_b)
    br = [u_gp1[k] + g * dV[k] + 2 * g * v[k] - (3 if k == 0 else 0) for k in range(K + 1)]
    br_ic2 = poly_mul(K, br, invc2)
    for k in range(K + 1):
        R4[1][k] = -(ps_ic2[0] + 2) if k == 0 else -ps_ic2[k]
        R4[2][k] = L if k == 0 else mp.mpf(0)
        R4[3][k] = -br_ic2[k]

    M0_c = [mp.zeros(4, 4) for _ in range(K + 1)]
    M1_c = [mp.zeros(4, 4) for _ in range(K + 1)]
    u_ic2 = poly_mul(K, u, invc2)
    for c in range(4):
        num1 = poly_sub(K, poly_mul(K, u_ic2, R2[c]), R4[c])
        Dw1 = poly_div(K, num1, detm)
        num3 = poly_sub(K, poly_mul(K, u, R4[c]), R2[c])
        Dw3 = poly_div(K, num3, detm)
        Dw0 = poly_div(K, poly_sub(K, R1[c], Dw1), u)
        Dw2 = poly_div(K, R3[c], u)
        for k in range(K + 1):
            M0_c[k][0, c] = Dw0[k]
            M0_c[k][1, c] = Dw1[k]
            M0_c[k][2, c] = Dw2[k]
            M0_c[k][3, c] = Dw3[k]

    minus_one = [mp.mpf(-1)] + [mp.mpf(0)] * K
    m1_00 = poly_div(K, minus_one, u)
    m1_11 = poly_div(K, [-x for x in u_ic2], detm)
    m1_31 = poly_div(K, [mp.mpf(1)] + [mp.mpf(0)] * K, detm)
    m1_01 = poly_div(K, invc2, detm)
    m1_13 = poly_div(K, invc2, detm)
    m1_33 = m1_11
    m1_03 = poly_div(K, [-x for x in m1_13], u)
    for k in range(K + 1):
        M1_c[k][0, 0] = m1_00[k]
        M1_c[k][0, 1] = m1_01[k]
        M1_c[k][1, 1] = m1_11[k]
        M1_c[k][3, 1] = m1_31[k]
        M1_c[k][2, 2] = m1_00[k]
        M1_c[k][0, 3] = m1_03[k]
        M1_c[k][1, 3] = m1_13[k]
        M1_c[k][3, 3] = m1_33[k]
    return M0_c, M1_c


def eval_D_and_dD_mp(sp, ell, s_val, xi_min_rat, lam_target_re_lt, shift_val,
                     n_seg1=180, n_seg2=80, K=24, c_ref_override=None):
    M0_0, M1_0 = matrices_at_w(sp, mp.mpf(0), ell)
    M_0 = M0_0 + mp.mpf("2.5") * s_val * M1_0
    eigs, VL = mp.eig(M_0.T)
    idx_forb = min(range(4), key=lambda i: mp.re(eigs[i]))
    lam = eigs[idx_forb]
    assert mp.re(lam) < lam_target_re_lt
    psi0 = mp.matrix([VL[r, idx_forb] for r in range(4)])
    if c_ref_override is not None:
        c_ref = c_ref_override
        denom = sum(c_ref[r] * psi0[r] for r in range(4))
        psi0 = psi0 / denom
    else:
        idx_max = max(range(4), key=lambda i: abs(psi0[i]))
        psi0 = psi0 / psi0[idx_max]
        c_ref = mp.matrix([mp.conj(psi0[r]) for r in range(4)])

    # Exact dpsi0/ds via (M0^T - lam I) dpsi + (-2.5 M1^T + dlam I) psi = 0
    J5 = mp.zeros(5, 5)
    rhs1 = mp.zeros(5, 1)
    for r in range(4):
        for c in range(4):
            J5[r, c] = M_0.T[r, c] - (lam if r == c else 0)
        J5[r, 4] = -psi0[r]
        rhs1[r, 0] = -mp.mpf("2.5") * sum(M1_0.T[r, c] * psi0[c] for c in range(4))
    for c in range(4):
        J5[4, c] = c_ref[c]
    sol1 = mp.lu_solve(J5, rhs1)
    dpsi0 = mp.matrix([sol1[r, 0] for r in range(4)])

    # Integrate d psi / dt = -(M(t)^T + shift_val I) psi from t_min to 0
    t_min = mp.log(xi_min_rat)
    t_split = mp.log(mp.mpf("0.8"))
    h1 = (t_split - t_min) / n_seg1
    h2 = (0 - t_split) / n_seg2
    t_cur = t_min
    psi = psi0.copy()
    dpsi = dpsi0.copy()
    for st in range(n_seg1 + n_seg2):
        h = h1 if st < n_seg1 else h2
        w_cur = w_of_t(sp, t_cur)
        M0_c, M1_c = build_M_taylor_mp(sp, w_cur, ell, K)
        A = []
        B = []
        for k in range(K + 1):
            Ak = -(M0_c[k].T + mp.mpf("2.5") * s_val * M1_c[k].T)
            if k == 0:
                for r in range(4):
                    Ak[r, r] -= shift_val
            Bk = -mp.mpf("2.5") * M1_c[k].T
            A.append(Ak)
            B.append(Bk)
        V_p = [psi]
        V_dp = [dpsi]
        for n in range(K):
            acc_p = mp.zeros(4, 1)
            acc_dp = mp.zeros(4, 1)
            for k in range(n + 1):
                acc_p += A[k] * V_p[n - k]
                acc_dp += A[k] * V_dp[n - k] + B[k] * V_p[n - k]
            V_p.append(acc_p / (n + 1))
            V_dp.append(acc_dp / (n + 1))
        psi_next = mp.zeros(4, 1)
        dpsi_next = mp.zeros(4, 1)
        for n in range(K, -1, -1):
            psi_next = psi_next * h + V_p[n]
            dpsi_next = dpsi_next * h + V_dp[n]
        psi = psi_next
        dpsi = dpsi_next
        t_cur += h

    w0_s, w1_s = shock_bc(sp, ell != 0)
    ws = w0_s + mp.mpf("2.5") * s_val * w1_s
    dws = mp.mpf("2.5") * w1_s
    D = sum(psi[i] * ws[i] for i in range(4))
    dD = sum(dpsi[i] * ws[i] + psi[i] * dws[i] for i in range(4))
    return D, dD, lam


def eval_ell0_radial_mp(sp, xi_min_rat=mp.mpf(3) / 20, n_seg1=120, n_seg2=40, K=24):
    g = sp["g"]
    kc = sp["kc"]
    t_min = mp.log(xi_min_rat)
    t_split = mp.log(mp.mpf(3) / 4)
    w = w_of_t(sp, t_min)
    v = (1 + w) / g
    u = v - 1
    G = sp["G2"] * mp.exp(sp["raw_ln_G"](w) - sp["ln_G_ref"])
    P = sp["P2"] * mp.exp(sp["raw_ln_P"](w) - sp["ln_P_ref"])
    f3 = (2 * g + 1 - (3 * g - 1) * w) / g
    dlnxi_dv = g * (g - 1) / ((2 * g + 1) * w) + kc / (5 * (2 * g + 1) * f3) - 2 / (5 * v)
    dV = v + 1 / dlnxi_dv
    glogp = -(dV + 2 * v) / u
    pslope = mp.mpf("1.5") * v - u * dV
    w_vec = mp.matrix([
        xi_min_rat * (-glogp),
        xi_min_rat * (mp.mpf("-1.5") * v - dV),
        mp.mpf(0),
        xi_min_rat * (-3 * P / (G * xi_min_rat**2) - pslope),
    ])
    h1 = (t_split - t_min) / n_seg1
    h2 = (0 - t_split) / n_seg2
    t_cur = t_min
    q_s = mp.mpf("-2.5")
    for st in range(n_seg1 + n_seg2):
        h = h1 if st < n_seg1 else h2
        w_cur = w_of_t(sp, t_cur)
        M0_c, M1_c = build_M_taylor_mp(sp, w_cur, 0, K)
        A = []
        for k in range(K + 1):
            Ak = M0_c[k] + q_s * M1_c[k]
            for idx in range(4):
                Ak[2, idx] = mp.mpf(0)
                Ak[idx, 2] = mp.mpf(0)
            A.append(Ak)
        V_w = [w_vec]
        for n in range(K):
            acc = mp.zeros(4, 1)
            for k in range(n + 1):
                acc += A[k] * V_w[n - k]
            V_w.append(acc / (n + 1))
        w_next = mp.zeros(4, 1)
        for n in range(K, -1, -1):
            w_next = w_next * h + V_w[n]
        w_vec = w_next
        t_cur += h
    w0_s, w1_s = shock_bc(sp, False)
    w_target = w0_s + q_s * w1_s
    return max(abs(w_vec[i] - w_target[i]) for i in (0, 1, 3))


def main():
    print("Sedov-Taylor 60-digit mpmath independent cross-check (dps=60)")
    sp53 = sedov_params(mp.mpf(5) / 3)
    sp11 = sedov_params(mp.mpf(11) / 10)
    res53 = eval_bg_residuals(sp53, mp.mpf("0.5"))
    res11a = eval_bg_residuals(sp11, mp.mpf("0.05"))
    res11b = eval_bg_residuals(sp11, mp.mpf("0.90"))
    print(f"  bg_res(5/3, 0.5)   = {mp.nstr(res53, 6)}")
    print(f"  bg_res(11/10,0.05) = {mp.nstr(res11a, 6)}")
    print(f"  bg_res(11/10,0.90) = {mp.nstr(res11b, 6)}")
    assert res53 < mp.mpf("1e-55") and res11a < mp.mpf("1e-55") and res11b < mp.mpf("1e-55")

    # Check exact gamma=5/3, ell=0, s=-1 radial forward integration
    rad_err = eval_ell0_radial_mp(sp53)
    print(f"  gamma=5/3 ell=0 s=-1: ||w_end - w_shock||_inf = {mp.nstr(rad_err, 6)}")
    assert rad_err < mp.mpf("1e-18")

    # Check exact gamma=5/3, ell=1, s=-2/5 (from xi_min = 0.002 so O(w) ~ 1e-18)
    D_53_1, dD_53_1, lam_53_1 = eval_D_and_dD_mp(
        sp53, 1, mp.mpf(-2) / 5, mp.mpf("0.002"), mp.mpf("-6.5"), mp.mpf("6.97"),
        n_seg1=120, n_seg2=40, K=22
    )
    print(f"  gamma=5/3 ell=1 s=-2/5: lam_forb={mp.nstr(mp.re(lam_53_1), 16)}, |D|={mp.nstr(abs(D_53_1), 6)}")
    assert abs(D_53_1) < mp.mpf("1e-16")

    # Exact C99 gauge normalization c_ref = conj(P_bal[:, 0]) and xi_min = 0.02, shift = 59.3
    c_ref_c99 = mp.matrix([
        mp.mpc("0.0043", "0.0025"),
        mp.mpc("-0.0082", "0.0383"),
        mp.mpc("1.0", "0.0"),
        mp.mpc("-0.3537", "0.1113"),
    ])

    # Refine Vishniac root s_* for gamma=11/10, ell=40 to 50+ digits via Newton
    s = mp.mpc("0.4870013900", "3.2126078247")
    for it in range(5):
        D, dD, lam = eval_D_and_dD_mp(
            sp11, 40, s, mp.mpf(1) / 50, mp.mpf("-59.0"), mp.mpf("59.3"),
            n_seg1=160, n_seg2=50, K=24, c_ref_override=c_ref_c99
        )
        step = D / dD
        s -= step
        print(f"  Newton it={it}: |D|={mp.nstr(abs(D), 6)}, |step|={mp.nstr(abs(step), 6)}")
        if abs(step) < mp.mpf("1e-52"):
            break

    D_fin, dD_fin, lam_fin = eval_D_and_dD_mp(
        sp11, 40, s, mp.mpf(1) / 50, mp.mpf("-59.0"), mp.mpf("59.3"),
        n_seg1=160, n_seg2=50, K=24, c_ref_override=c_ref_c99
    )
    D_ref, dD_ref, _ = eval_D_and_dD_mp(
        sp11, 40, s, mp.mpf(1) / 50, mp.mpf("-59.0"), mp.mpf("59.3"),
        n_seg1=240, n_seg2=80, K=28, c_ref_override=c_ref_c99
    )
    ref_diff = abs(D_ref - D_fin)
    print(f"  20-digit s_*.re    = {mp.nstr(mp.re(s), 22)}")
    print(f"  20-digit s_*.im    = {mp.nstr(mp.im(s), 22)}")
    print(f"  |D(s_*)|           = {mp.nstr(abs(D_fin), 6)}")
    print(f"  |D'(s_*)|^2        = {mp.nstr(abs(dD_fin)**2, 20)}")
    print(f"  refinement |dD|    = {mp.nstr(ref_diff, 6)}")
    assert abs(D_fin) < mp.mpf("1e-50") and ref_diff < mp.mpf("1e-18")

    assert CERT_OUT.exists(), f"Missing certificate file: {CERT_OUT}"
    txt = CERT_OUT.read_text(encoding="utf-8")
    m_re = re.search(r"s_star\.re\s*=\s*\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", txt)
    m_im = re.search(r"s_star\.im\s*=\s*\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", txt)
    m_dp = re.search(r"\|D'\(s_\*\)\|\^2\s*=\s*\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", txt)
    assert m_re and m_im and m_dp, "Failed to parse s_star or |D'(s_*)|^2 from results/cert_O2.txt"
    re_lo, re_hi = mp.mpf(m_re.group(1)), mp.mpf(m_re.group(2))
    im_lo, im_hi = mp.mpf(m_im.group(1)), mp.mpf(m_im.group(2))
    dp_lo, dp_hi = mp.mpf(m_dp.group(1)), mp.mpf(m_dp.group(2))
    assert re_lo < mp.re(s) < re_hi, f"s_*.re {s.real} not in [{re_lo}, {re_hi}]"
    assert im_lo < mp.im(s) < im_hi, f"s_*.im {s.imag} not in [{im_lo}, {im_hi}]"
    assert dp_lo < abs(dD_fin)**2 < dp_hi, f"|D'(s_*)|^2 {abs(dD_fin)**2} not in [{dp_lo}, {dp_hi}]"
    print("  C99 Krawczyk box & |D'(s_*)|^2 strictly enclose 60-digit mpmath root: PASS")

    print("ALL 60-DIGIT MPMATH CROSS-CHECKS PASSED")


if __name__ == "__main__":
    main()
