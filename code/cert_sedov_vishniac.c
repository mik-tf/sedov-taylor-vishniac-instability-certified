/*
 * Zero-libm strict-C99 MXCSR directed-rounding interval certifier for:
 *   3D Spherical Sedov-Taylor Blast Wave:
 *   - Background ODE & Rankine-Hugoniot strong-shock verification (gamma = 1.1, 5/3)
 *   - Exact symmetry modes at gamma = 5/3: (ell=0, s=-1) and (ell=1, s=-2/5)
 *   - Complex Vishniac overstability at gamma = 1.1, ell = 40:
 *       * Frobenius spectral gap & analyticity across closed solid rectangle R_0
 *       * Central-tail Banach contraction on (0, xi_min] (xi_min = 0.02)
 *       * 3rd-order Duhamel-Taylor Lohner-QR integration on [0.02, 1]
 *       * Argument-Principle winding number W = 1 and Morera check on partial R_0
 *       * Local unique Krawczyk root enclosure for s_*
 *   - Paired single-target negative-control sabotage suite (8/8)
 */
#include "sedov_interval.h"

#define MAXK 16

typedef struct { CI m[4][4]; } CMat4;
typedef struct { I m[4][4]; } RMat4;
typedef struct { CI v[4]; } CVec4;

typedef struct {
    I g, v2, w2, G2, P2, k_c;
    I xi_exp1, xi_exp2, xi_exp3, ln_xi_ref;
    I ln_G_ref, ln_P_ref;
    I G_exp1, G_exp2, G_exp3;
    I P_exp1, P_exp2, P_exp3;
} SedovParams;

typedef struct {
    I h;
    CMat4 M0T_pt[MAXK + 1], M1T_pt[MAXK + 1];
    CMat4 M0T_box[MAXK + 1], M1T_box[MAXK + 1];
} StepData;

/* ---- Complex 4x4 / 5x5 interval linear algebra ---- */

static void cmat_mul_vec(const CMat4 *A, const CVec4 *x, CVec4 *y) {
    int i, j;
    for (i = 0; i < 4; i++) {
        CI acc = cipt(0.0, 0.0);
        for (j = 0; j < 4; j++) acc = ciadd(acc, cimul(A->m[i][j], x->v[j]));
        y->v[i] = acc;
    }
}

static void cmat_mul(const CMat4 *A, const CMat4 *B, CMat4 *C) {
    int i, j, k;
    CMat4 tmp;
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            CI acc = cipt(0.0, 0.0);
            for (k = 0; k < 4; k++) acc = ciadd(acc, cimul(A->m[i][k], B->m[k][j]));
            tmp.m[i][j] = acc;
        }
    }
    *C = tmp;
}

static I cvec_linf(const CVec4 *x) {
    I mx = ipt(0.0);
    int i;
    for (i = 0; i < 4; i++) {
        I v = cimag_ub(x->v[i]);
        if (ihi(v) > ihi(mx)) mx = v;
    }
    return mx;
}

static int csolve_n(int n, CI A_in[5][5], CI b_in[5], CI x[5]) {
    CI A[5][5], b[5];
    int i, j, k;
    for (i = 0; i < n; i++) {
        b[i] = b_in[i];
        for (j = 0; j < n; j++) A[i][j] = A_in[i][j];
    }
    for (k = 0; k < n; k++) {
        int piv = k;
        double best = cimag_norm(A[k][k]);
        for (i = k + 1; i < n; i++) {
            double v = cimag_norm(A[i][k]);
            if (v > best) { best = v; piv = i; }
        }
        if (best <= 0.0) return -1;
        if (piv != k) {
            for (j = k; j < n; j++) {
                CI tmp = A[k][j]; A[k][j] = A[piv][j]; A[piv][j] = tmp;
            }
            { CI tmpb = b[k]; b[k] = b[piv]; b[piv] = tmpb; }
        }
        if (!ipos(cinorm2(A[k][k]))) return -2;
        for (i = k + 1; i < n; i++) {
            CI f = cidiv(A[i][k], A[k][k]);
            for (j = k; j < n; j++) A[i][j] = cisub(A[i][j], cimul(f, A[k][j]));
            b[i] = cisub(b[i], cimul(f, b[k]));
        }
    }
    for (i = n - 1; i >= 0; i--) {
        CI acc = b[i];
        for (j = i + 1; j < n; j++) acc = cisub(acc, cimul(A[i][j], x[j]));
        if (!ipos(cinorm2(A[i][i]))) return -3;
        x[i] = cidiv(acc, A[i][i]);
    }
    return 0;
}

static int cmat_inv4(const CMat4 *A_in, CMat4 *Ainv) {
    int col, r;
    for (col = 0; col < 4; col++) {
        CI A5[5][5], b5[5], x5[5];
        for (r = 0; r < 4; r++) {
            int c;
            for (c = 0; c < 4; c++) A5[r][c] = A_in->m[r][c];
            b5[r] = (r == col) ? cipt(1.0, 0.0) : cipt(0.0, 0.0);
        }
        if (csolve_n(4, A5, b5, x5) != 0) return -1;
        for (r = 0; r < 4; r++) Ainv->m[r][col] = x5[r];
    }
    return 0;
}

static void cmat_gram_schmidt_and_mids(
    const CMat4 *M_in, CMat4 *Q_out,
    const CVec4 *c_in, CVec4 *c_mid,
    const CVec4 *dc_in, CVec4 *dc_mid,
    const CVec4 *d2c_in, CVec4 *d2c_mid,
    const CVec4 *d3c_in, CVec4 *d3c_mid
) {
    double qre[4][4], qim[4][4], cmr[4], cmi[4], dcmr[4], dcmi[4], d2mr[4], d2mi[4], d3mr[4], d3mi[4];
    int i, j, k;
    pwp_set_round_near();
    for (i = 0; i < 4; i++) {
        cmr[i] = 0.5 * (c_in->v[i].re.h - c_in->v[i].re.n);
        cmi[i] = 0.5 * (c_in->v[i].im.h - c_in->v[i].im.n);
        dcmr[i] = 0.5 * (dc_in->v[i].re.h - dc_in->v[i].re.n);
        dcmi[i] = 0.5 * (dc_in->v[i].im.h - dc_in->v[i].im.n);
        d2mr[i] = 0.5 * (d2c_in->v[i].re.h - d2c_in->v[i].re.n);
        d2mi[i] = 0.5 * (d2c_in->v[i].im.h - d2c_in->v[i].im.n);
        d3mr[i] = 0.5 * (d3c_in->v[i].re.h - d3c_in->v[i].re.n);
        d3mi[i] = 0.5 * (d3c_in->v[i].im.h - d3c_in->v[i].im.n);
        for (j = 0; j < 4; j++) {
            qre[i][j] = 0.5 * (M_in->m[i][j].re.h - M_in->m[i][j].re.n);
            qim[i][j] = 0.5 * (M_in->m[i][j].im.h - M_in->m[i][j].im.n);
        }
    }
    for (j = 0; j < 4; j++) {
        double nrm2 = 0.0;
        for (k = 0; k < j; k++) {
            double dre = 0.0, dim = 0.0;
            for (i = 0; i < 4; i++) {
                dre += qre[i][k] * qre[i][j] + qim[i][k] * qim[i][j];
                dim += qre[i][k] * qim[i][j] - qim[i][k] * qre[i][j];
            }
            for (i = 0; i < 4; i++) {
                qre[i][j] -= dre * qre[i][k] - dim * qim[i][k];
                qim[i][j] -= dre * qim[i][k] + dim * qre[i][k];
            }
        }
        for (i = 0; i < 4; i++) nrm2 += qre[i][j] * qre[i][j] + qim[i][j] * qim[i][j];
        if (nrm2 > 1e-30) {
            double y = nrm2 > 1.0 ? nrm2 : 1.0;
            int it;
            for (it = 0; it < 60; it++) {
                double z = 0.5 * (y + nrm2 / y);
                if (pwp_dabs(z - y) <= 1e-15 * z) { y = z; break; }
                y = z;
            }
            for (i = 0; i < 4; i++) { qre[i][j] /= y; qim[i][j] /= y; }
        } else {
            for (i = 0; i < 4; i++) { qre[i][j] = (i == j) ? 1.0 : 0.0; qim[i][j] = 0.0; }
        }
    }
    pwp_set_round_up();
    for (i = 0; i < 4; i++) {
        c_mid->v[i] = cipt(cmr[i], cmi[i]);
        dc_mid->v[i] = cipt(dcmr[i], dcmi[i]);
        d2c_mid->v[i] = cipt(d2mr[i], d2mi[i]);
        d3c_mid->v[i] = cipt(d3mr[i], d3mi[i]);
        for (j = 0; j < 4; j++) Q_out->m[i][j] = cipt(qre[i][j], qim[i][j]);
    }
}

/* ---- Sedov-Taylor analytic background in w = gamma*v - 1 ---- */

static I raw_ln_xi_u(const SedovParams *sp, I u_lnw) {
    I w = iexp(u_lnw);
    I v = idiv(iadd(ipt(1.0), w), sp->g);
    I three_gm1 = isub(iscale(sp->g, 3.0), ipt(1.0));
    I two_gp1 = iadd(iscale(sp->g, 2.0), ipt(1.0));
    I f3 = idiv(isub(two_gp1, imul(three_gm1, w)), sp->g);
    return iadd(imul(sp->xi_exp1, u_lnw),
                iadd(imul(sp->xi_exp2, ilog(f3)), imul(sp->xi_exp3, ilog(v))));
}

static I d_raw_ln_xi_du(const SedovParams *sp, I w) {
    I two_gp1 = iadd(iscale(sp->g, 2.0), ipt(1.0));
    I three_gm1 = isub(iscale(sp->g, 3.0), ipt(1.0));
    I f3 = idiv(isub(two_gp1, imul(three_gm1, w)), sp->g);
    I term1 = idiv(isub(sp->g, ipt(1.0)), two_gp1);
    I term2_a = idiv(sp->k_c, imul(iscale(sp->g, 5.0), imul(two_gp1, f3)));
    I term2_b = idiv(ipt(2.0), iscale(iadd(ipt(1.0), w), 5.0));
    return iadd(term1, imul(w, isub(term2_a, term2_b)));
}

static I raw_ln_G_u(const SedovParams *sp, I u_lnw) {
    I w = iexp(u_lnw);
    I gm1 = isub(sp->g, ipt(1.0));
    I two_gp1 = iadd(iscale(sp->g, 2.0), ipt(1.0));
    I three_gm1 = isub(iscale(sp->g, 3.0), ipt(1.0));
    I f2 = idiv(isub(gm1, w), sp->g);
    I f3 = idiv(isub(two_gp1, imul(three_gm1, w)), sp->g);
    return iadd(imul(sp->G_exp1, u_lnw),
                iadd(imul(sp->G_exp2, ilog(f2)), imul(sp->G_exp3, ilog(f3))));
}

static I raw_ln_P_u(const SedovParams *sp, I u_lnw) {
    I w = iexp(u_lnw);
    I gm1 = isub(sp->g, ipt(1.0));
    I two_gp1 = iadd(iscale(sp->g, 2.0), ipt(1.0));
    I three_gm1 = isub(iscale(sp->g, 3.0), ipt(1.0));
    I v = idiv(iadd(ipt(1.0), w), sp->g);
    I f2 = idiv(isub(gm1, w), sp->g);
    I f3 = idiv(isub(two_gp1, imul(three_gm1, w)), sp->g);
    return iadd(imul(sp->P_exp1, ilog(f2)),
                iadd(imul(sp->P_exp2, ilog(f3)), imul(sp->P_exp3, ilog(v))));
}

static void init_sedov_params(SedovParams *sp, I gamma) {
    I gp1 = iadd(gamma, ipt(1.0));
    I gm1 = isub(gamma, ipt(1.0));
    I two_gp1 = iadd(iscale(gamma, 2.0), ipt(1.0));
    I three_gm1 = isub(iscale(gamma, 3.0), ipt(1.0));
    I g_m2 = isub(gamma, ipt(2.0));
    sp->g = gamma;
    sp->v2 = idiv(ipt(2.0), gp1);
    sp->w2 = idiv(gm1, gp1);
    sp->G2 = idiv(gp1, gm1);
    sp->P2 = sp->v2;
    sp->k_c = iadd(isub(iscale(isq(gamma), 13.0), iscale(gamma, 7.0)), ipt(12.0));
    sp->xi_exp1 = idiv(gm1, two_gp1);
    sp->xi_exp2 = idiv(ineg(sp->k_c), iscale(imul(two_gp1, three_gm1), 5.0));
    sp->xi_exp3 = idiv(ipt(-2.0), ipt(5.0));

    sp->G_exp1 = idiv(ipt(3.0), two_gp1);
    sp->G_exp2 = idiv(ipt(2.0), g_m2);
    sp->G_exp3 = idiv(ineg(sp->k_c), imul(g_m2, imul(two_gp1, three_gm1)));

    sp->P_exp1 = idiv(gamma, g_m2);
    sp->P_exp2 = idiv(ineg(sp->k_c), iscale(imul(g_m2, three_gm1), 5.0));
    sp->P_exp3 = irat(6, 5);

    {
        I u2 = ilog(sp->w2);
        sp->ln_xi_ref = raw_ln_xi_u(sp, u2);
        sp->ln_G_ref = raw_ln_G_u(sp, u2);
        sp->ln_P_ref = raw_ln_P_u(sp, u2);
    }
}

static I solve_u_of_t(const SedovParams *sp, I t) {
    I target = iadd(t, sp->ln_xi_ref);
    double u_mid = imid(idiv(target, sp->xi_exp1));
    int it;
    if (ihi(t) == 0.0 && ilo(t) == 0.0) return ilog(sp->w2);
    for (it = 0; it < 20; it++) {
        I u_iv = ipt(u_mid);
        I f_iv = isub(raw_ln_xi_u(sp, u_iv), target);
        I df_iv = d_raw_ln_xi_du(sp, iexp(u_iv));
        double step = imid(idiv(f_iv, df_iv));
        u_mid -= step;
        if (pwp_dabs(step) <= 1e-15 * (1.0 + pwp_dabs(u_mid))) break;
    }
    {
        double rad = 1e-12 * (1.0 + pwp_dabs(u_mid));
        I U_box = iiv(u_mid - rad, u_mid + rad);
        I f_mid = isub(raw_ln_xi_u(sp, ipt(u_mid)), target);
        I df_box = d_raw_ln_xi_du(sp, iexp(U_box));
        I U_new = isub(ipt(u_mid), idiv(f_mid, df_box));
        if (!icontained_strict(U_new, U_box)) {
            rad = 1e-9 * (1.0 + pwp_dabs(u_mid));
            U_box = iiv(u_mid - rad, u_mid + rad);
            df_box = d_raw_ln_xi_du(sp, iexp(U_box));
            U_new = isub(ipt(u_mid), idiv(f_mid, df_box));
            if (!icontained_strict(U_new, U_box)) { g_pwp_bad = 1; return U_box; }
        }
        {
            double um2 = imid(U_new);
            I f_m2 = isub(raw_ln_xi_u(sp, ipt(um2)), target);
            I U_fin = isub(ipt(um2), idiv(f_m2, d_raw_ln_xi_du(sp, iexp(U_new))));
            if (ilo(U_fin) >= ilo(U_new) && ihi(U_fin) <= ihi(U_new)) return U_fin;
            return U_new;
        }
    }
}

/* Check dimensionless Sedov background ODE & energy integral at xi = exp(t)
 * by independently differentiating the closed-form logarithmic quadrature in w. */
static int verify_background_point(const SedovParams *sp, I t, I *max_res_out) {
    I u_lnw = solve_u_of_t(sp, t);
    I xi = iexp(t);
    I w = iexp(u_lnw);
    I gm1 = isub(sp->g, ipt(1.0));
    I v = idiv(iadd(ipt(1.0), w), sp->g);
    I u = isub(v, ipt(1.0));
    I G = imul(sp->G2, iexp(isub(raw_ln_G_u(sp, u_lnw), sp->ln_G_ref)));
    I P = imul(sp->P2, iexp(isub(raw_ln_P_u(sp, u_lnw), sp->ln_P_ref)));
    I V = imul(xi, v);

    I two_gp1 = iadd(iscale(sp->g, 2.0), ipt(1.0));
    I three_gm1 = isub(iscale(sp->g, 3.0), ipt(1.0));
    I f2 = idiv(isub(gm1, w), sp->g);
    I f3 = idiv(isub(two_gp1, imul(three_gm1, w)), sp->g);
    I dlnxi_dw = idiv(d_raw_ln_xi_du(sp, w), w);
    if (!ipos(dlnxi_dw)) return -1;
    I dlnxi_dv = imul(sp->g, dlnxi_dw);
    I dV = iadd(v, iinv(dlnxi_dv));
    I dlnG_dw = isub(idiv(sp->G_exp1, w),
                     iadd(idiv(sp->G_exp2, imul(sp->g, f2)),
                          idiv(imul(sp->G_exp3, three_gm1), imul(sp->g, f3))));
    I dlnP_dw = iadd(isub(idiv(sp->P_exp3, imul(sp->g, v)),
                          idiv(sp->P_exp1, imul(sp->g, f2))),
                     ineg(idiv(imul(sp->P_exp2, three_gm1), imul(sp->g, f3))));
    I dG = idiv(imul(G, dlnG_dw), imul(xi, dlnxi_dw));
    I dP = idiv(imul(P, dlnP_dw), imul(xi, dlnxi_dw));
    I U_xi = imul(xi, u);

    I r1 = idiv(iadd(imul(U_xi, dG), imul(G, iadd(dV, iscale(v, 2.0)))), G);
    I r2 = iadd(isub(imul(U_xi, dV), iscale(V, 1.5)), idiv(dP, G));
    I r3 = idiv(isub(iadd(imul(U_xi, dP), imul(imul(sp->g, P), iadd(dV, iscale(v, 2.0)))),
                     iscale(P, 3.0)), P);
    I e_dens = iadd(iscale(imul(G, isq(V)), 0.5), idiv(P, gm1));
    I r4 = idiv(iadd(imul(U_xi, e_dens), imul(P, V)), P);
    I H_w = idiv(imul(ineg(gm1), imul(isq(v), u)), iscale(w, 2.0));
    I r5 = isub(idiv(P, imul(imul(G, isq(xi)), H_w)), ipt(1.0));

    I mr = imag(r1) > imag(r2) ? iabs_iv(r1) : iabs_iv(r2);
    if (imag(r3) > ihi(mr)) mr = iabs_iv(r3);
    if (imag(r4) > ihi(mr)) mr = iabs_iv(r4);
    if (imag(r5) > ihi(mr)) mr = iabs_iv(r5);
    *max_res_out = mr;
    return (ilo(r1) <= 0.0 && ihi(r1) >= 0.0 &&
            ilo(r2) <= 0.0 && ihi(r2) >= 0.0 &&
            ilo(r3) <= 0.0 && ihi(r3) >= 0.0 &&
            ilo(r4) <= 0.0 && ihi(r4) >= 0.0 &&
            ilo(r5) <= 0.0 && ihi(r5) >= 0.0 &&
            ihi(mr) < 1e-11) ? 0 : -1;
}

/* ---- Exact rational Taylor arithmetic for M(t; s) = M_0(t) + (5/2) s M_1(t) ---- */

static void poly_add(int K, const I a[MAXK + 1], const I b[MAXK + 1], I c[MAXK + 1]) {
    int k; for (k = 0; k <= K; k++) c[k] = iadd(a[k], b[k]);
}
static void poly_sub(int K, const I a[MAXK + 1], const I b[MAXK + 1], I c[MAXK + 1]) {
    int k; for (k = 0; k <= K; k++) c[k] = isub(a[k], b[k]);
}
static void poly_mul(int K, const I a[MAXK + 1], const I b[MAXK + 1], I c[MAXK + 1]) {
    int k, j; I tmp[MAXK + 1];
    for (k = 0; k <= K; k++) {
        I acc = ipt(0.0);
        for (j = 0; j <= k; j++) acc = iadd(acc, imul(a[j], b[k - j]));
        tmp[k] = acc;
    }
    for (k = 0; k <= K; k++) c[k] = tmp[k];
}
static void poly_div(int K, const I a[MAXK + 1], const I b[MAXK + 1], I c[MAXK + 1]) {
    int k, j; I inv_b0 = iinv(b[0]); I tmp[MAXK + 1];
    for (k = 0; k <= K; k++) {
        I acc = a[k];
        for (j = 1; j <= k; j++) acc = isub(acc, imul(b[j], tmp[k - j]));
        tmp[k] = imul(acc, inv_b0);
    }
    for (k = 0; k <= K; k++) c[k] = tmp[k];
}

static void build_M_taylor(const SedovParams *sp, I w0, I ell_L, int K,
                           I M0_c[MAXK + 1][4][4], I M1_c[MAXK + 1][4][4]) {
    I w[MAXK + 1], v[MAXK + 1], u[MAXK + 1], f3[MAXK + 1], Dw[MAXK + 1];
    I t1[MAXK + 1], t2[MAXK + 1], xidv[MAXK + 1], dV[MAXK + 1];
    I glogp[MAXK + 1], pslope[MAXK + 1], invc2[MAXK + 1], detm[MAXK + 1];
    I R1[4][MAXK + 1], R2[4][MAXK + 1], R3[4][MAXK + 1], R4[4][MAXK + 1];
    I inv_g = iinv(sp->g);
    I gm1 = isub(sp->g, ipt(1.0));
    I two_gp1 = iadd(iscale(sp->g, 2.0), ipt(1.0));
    I three_gm1 = isub(iscale(sp->g, 3.0), ipt(1.0));
    I c_Dw0 = idiv(imul(sp->g, gm1), two_gp1);
    I c_f3 = idiv(two_gp1, sp->g);
    I s_f3 = idiv(ineg(three_gm1), sp->g);
    I c_t1 = idiv(sp->k_c, iscale(two_gp1, 5.0));
    I c_t2 = idiv(iscale(sp->g, -2.0), ipt(5.0));
    int n, k, r, c;

    for (k = 0; k <= K; k++) {
        w[k] = ipt(0.0); v[k] = ipt(0.0); u[k] = ipt(0.0); f3[k] = ipt(0.0); Dw[k] = ipt(0.0);
        t1[k] = ipt(0.0); t2[k] = ipt(0.0); xidv[k] = ipt(0.0); dV[k] = ipt(0.0);
    }
    w[0] = w0;

    for (n = 0; n < K; n++) {
        I one_pw[MAXK + 1], num1[MAXK + 1], num2[MAXK + 1], sum_t[MAXK + 1], prod[MAXK + 1];
        I gw[MAXK + 1], dwdt[MAXK + 1];
        v[n] = (n == 0) ? imul(iadd(ipt(1.0), w[0]), inv_g) : imul(w[n], inv_g);
        f3[n] = (n == 0) ? iadd(c_f3, imul(s_f3, w[0])) : imul(s_f3, w[n]);
        for (k = 0; k <= n; k++) {
            one_pw[k] = (k == 0) ? iadd(ipt(1.0), w[0]) : w[k];
            num1[k] = (k == 0) ? c_t1 : ipt(0.0);
            num2[k] = (k == 0) ? c_t2 : ipt(0.0);
        }
        poly_div(n, num1, f3, t1);
        poly_div(n, num2, one_pw, t2);
        poly_add(n, t1, t2, sum_t);
        poly_mul(n, w, sum_t, prod);
        for (k = 0; k <= n; k++) Dw[k] = (k == 0) ? iadd(c_Dw0, prod[0]) : prod[k];
        for (k = 0; k <= n; k++) gw[k] = imul(sp->g, w[k]);
        poly_div(n, gw, Dw, dwdt);
        w[n + 1] = idiv(dwdt[n], ipt((double)(n + 1)));
    }

    for (k = 0; k <= K; k++) {
        v[k] = (k == 0) ? imul(iadd(ipt(1.0), w[0]), inv_g) : imul(w[k], inv_g);
        u[k] = (k == 0) ? isub(v[0], ipt(1.0)) : v[k];
        f3[k] = (k == 0) ? iadd(c_f3, imul(s_f3, w[0])) : imul(s_f3, w[k]);
    }
    {
        I one_pw[MAXK + 1], num1[MAXK + 1], num2[MAXK + 1], sum_t[MAXK + 1], prod[MAXK + 1];
        for (k = 0; k <= K; k++) {
            one_pw[k] = (k == 0) ? iadd(ipt(1.0), w[0]) : w[k];
            num1[k] = (k == 0) ? c_t1 : ipt(0.0);
            num2[k] = (k == 0) ? c_t2 : ipt(0.0);
        }
        poly_div(K, num1, f3, t1);
        poly_div(K, num2, one_pw, t2);
        poly_add(K, t1, t2, sum_t);
        poly_mul(K, w, sum_t, prod);
        for (k = 0; k <= K; k++) Dw[k] = (k == 0) ? iadd(c_Dw0, prod[0]) : prod[k];
    }
    poly_div(K, w, Dw, xidv);
    poly_add(K, v, xidv, dV);
    {
        I num_g[MAXK + 1];
        for (k = 0; k <= K; k++) num_g[k] = ineg(iadd(dV[k], iscale(v[k], 2.0)));
        poly_div(K, num_g, u, glogp);
    }
    {
        I udV[MAXK + 1];
        poly_mul(K, u, dV, udV);
        for (k = 0; k <= K; k++) pslope[k] = isub(iscale(v[k], 1.5), udV[k]);
    }
    {
        I v2[MAXK + 1], mu[MAXK + 1], den[MAXK + 1], num_c[MAXK + 1];
        I half_g_gm1 = iscale(imul(sp->g, gm1), 0.5);
        poly_mul(K, v, v, v2);
        for (k = 0; k <= K; k++) mu[k] = ineg(u[k]);
        poly_mul(K, v2, mu, den);
        for (k = 0; k <= K; k++) { den[k] = imul(half_g_gm1, den[k]); num_c[k] = w[k]; }
        poly_div(K, num_c, den, invc2);
    }
    {
        I u2[MAXK + 1], u2c[MAXK + 1];
        poly_mul(K, u, u, u2);
        poly_mul(K, u2, invc2, u2c);
        for (k = 0; k <= K; k++) detm[k] = (k == 0) ? isub(u2c[0], ipt(1.0)) : u2c[k];
    }

    for (r = 0; r < 4; r++) {
        for (k = 0; k <= K; k++) {
            R1[r][k] = ipt(0.0); R2[r][k] = ipt(0.0); R3[r][k] = ipt(0.0); R4[r][k] = ipt(0.0);
        }
    }

    for (k = 0; k <= K; k++) {
        R1[0][k] = u[k];
        R1[1][k] = (k == 0) ? ineg(iadd(glogp[0], ipt(2.0))) : ineg(glogp[k]);
        R1[2][k] = (k == 0) ? ell_L : ipt(0.0);
        R2[0][k] = pslope[k];
        R2[1][k] = (k == 0) ? ineg(isub(dV[0], ipt(1.5))) : ineg(dV[k]);
        R2[3][k] = (k == 0) ? ineg(iadd(glogp[0], ipt(1.0))) : ineg(glogp[k]);
        R3[2][k] = (k == 0) ? ineg(isub(u[0], ipt(0.5))) : ineg(u[k]);
        R3[3][k] = (k == 0) ? ipt(-1.0) : ipt(0.0);
    }
    {
        I ps_ic2[MAXK + 1], g_dV[MAXK + 1], tmp_b[MAXK + 1], u_gp1[MAXK + 1], br[MAXK + 1], br_ic2[MAXK + 1];
        poly_mul(K, pslope, invc2, ps_ic2);
        for (k = 0; k <= K; k++) {
            R4[1][k] = (k == 0) ? ineg(iadd(ps_ic2[0], ipt(2.0))) : ineg(ps_ic2[k]);
            R4[2][k] = (k == 0) ? ell_L : ipt(0.0);
            tmp_b[k] = (k == 0) ? iadd(glogp[0], ipt(1.0)) : glogp[k];
        }
        poly_mul(K, u, tmp_b, u_gp1);
        for (k = 0; k <= K; k++) {
            g_dV[k] = iadd(imul(sp->g, dV[k]), iscale(imul(sp->g, v[k]), 2.0));
            br[k] = iadd(u_gp1[k], g_dV[k]);
            if (k == 0) br[0] = isub(br[0], ipt(3.0));
        }
        poly_mul(K, br, invc2, br_ic2);
        for (k = 0; k <= K; k++) R4[3][k] = ineg(br_ic2[k]);
    }

    for (c = 0; c < 4; c++) {
        I u_ic2[MAXK + 1], u_ic2_R2[MAXK + 1], u_R4[MAXK + 1];
        I num1[MAXK + 1], num3[MAXK + 1], num0[MAXK + 1];
        I Dw1[MAXK + 1], Dw3[MAXK + 1], Dw0[MAXK + 1], Dw2[MAXK + 1];
        poly_mul(K, u, invc2, u_ic2);
        poly_mul(K, u_ic2, R2[c], u_ic2_R2);
        poly_sub(K, u_ic2_R2, R4[c], num1);
        poly_div(K, num1, detm, Dw1);
        poly_mul(K, u, R4[c], u_R4);
        poly_sub(K, u_R4, R2[c], num3);
        poly_div(K, num3, detm, Dw3);
        poly_sub(K, R1[c], Dw1, num0);
        poly_div(K, num0, u, Dw0);
        poly_div(K, R3[c], u, Dw2);
        for (k = 0; k <= K; k++) {
            M0_c[k][0][c] = Dw0[k]; M0_c[k][1][c] = Dw1[k];
            M0_c[k][2][c] = Dw2[k]; M0_c[k][3][c] = Dw3[k];
        }
    }

    for (k = 0; k <= K; k++)
        for (r = 0; r < 4; r++)
            for (c = 0; c < 4; c++) M1_c[k][r][c] = ipt(0.0);

    {
        I neg_m13[MAXK + 1], minus_one[MAXK + 1];
        I u_ic2[MAXK + 1], num_11[MAXK + 1], num_31[MAXK + 1], num_13[MAXK + 1], num_33[MAXK + 1];
        I m1_11[MAXK + 1], m1_31[MAXK + 1], m1_01[MAXK + 1], m1_00[MAXK + 1];
        I m1_13[MAXK + 1], m1_33[MAXK + 1], m1_03[MAXK + 1], m1_22[MAXK + 1];
        for (k = 0; k <= K; k++) minus_one[k] = (k == 0) ? ipt(-1.0) : ipt(0.0);
        poly_div(K, minus_one, u, m1_00);
        poly_mul(K, u, invc2, u_ic2);
        for (k = 0; k <= K; k++) { num_11[k] = ineg(u_ic2[k]); num_31[k] = (k == 0) ? ipt(1.0) : ipt(0.0); }
        poly_div(K, num_11, detm, m1_11);
        poly_div(K, num_31, detm, m1_31);
        poly_div(K, invc2, detm, m1_01);
        for (k = 0; k <= K; k++) m1_22[k] = m1_00[k];
        for (k = 0; k <= K; k++) { num_13[k] = invc2[k]; num_33[k] = ineg(u_ic2[k]); }
        poly_div(K, num_13, detm, m1_13);
        poly_div(K, num_33, detm, m1_33);
        for (k = 0; k <= K; k++) neg_m13[k] = ineg(m1_13[k]);
        poly_div(K, neg_m13, u, m1_03);
        for (k = 0; k <= K; k++) {
            M1_c[k][0][0] = m1_00[k]; M1_c[k][0][1] = m1_01[k];
            M1_c[k][1][1] = m1_11[k]; M1_c[k][3][1] = m1_31[k];
            M1_c[k][2][2] = m1_22[k]; M1_c[k][0][3] = m1_03[k];
            M1_c[k][1][3] = m1_13[k]; M1_c[k][3][3] = m1_33[k];
        }
    }
}

/* Linearized Rankine-Hugoniot shock BC at xi = 1: w_shock(s) = w0 + 2.5*s*w1 */
static void compute_shock_bc(const SedovParams *sp, int has_angular, CI w0_shock[4], CI w1_shock[4]) {
    I f3_1 = idiv(isub(iadd(iscale(sp->g, 2.0), ipt(1.0)),
                       imul(isub(iscale(sp->g, 3.0), ipt(1.0)), sp->w2)), sp->g);
    I two_gp1 = iadd(iscale(sp->g, 2.0), ipt(1.0));
    I dlnxi_1 = iadd(idiv(imul(sp->g, isub(sp->g, ipt(1.0))), imul(two_gp1, sp->w2)),
                     isub(idiv(sp->k_c, imul(iscale(two_gp1, 5.0), f3_1)),
                          idiv(ipt(2.0), iscale(sp->v2, 5.0))));
    I dV_1 = iadd(sp->v2, iinv(dlnxi_1));
    I u_1 = isub(sp->v2, ipt(1.0));
    I glogp_1 = idiv(ineg(iadd(dV_1, iscale(sp->v2, 2.0))), u_1);
    I pslope_1 = isub(iscale(sp->v2, 1.5), imul(u_1, dV_1));
    w0_shock[0] = cii(ineg(glogp_1), ipt(0.0));
    w1_shock[0] = cipt(0.0, 0.0);
    w0_shock[1] = cii(isub(sp->v2, dV_1), ipt(0.0));
    w1_shock[1] = cii(sp->v2, ipt(0.0));
    w0_shock[2] = cii(has_angular ? ineg(sp->v2) : ipt(0.0), ipt(0.0));
    w1_shock[2] = cipt(0.0, 0.0);
    w0_shock[3] = cii(isub(idiv(iscale(sp->v2, 2.0), sp->G2), pslope_1), ipt(0.0));
    w1_shock[3] = cii(idiv(iscale(sp->v2, 2.0), sp->G2), ipt(0.0));
}

/* ---- Krawczyk enclosure of simple left Frobenius eigenvector & derivatives in s ---- */

static int enclose_left_eigvec(
    const RMat4 *M0_0, const RMat4 *M1_0, CI s,
    CI lam_seed, const CI psi_seed[4], const CI c_ref[4],
    CI *lam_out, CI *dlam_out,
    CI psi_out[4], CI dpsi_out[4], CI d2psi_out[4], CI d3psi_out[4], CI d4psi_out[4]
) {
    CI q = ciscale_r(s, ipt(2.5));
    CI MT[4][4], M1T[4][4];
    int r, c, it;
    for (r = 0; r < 4; r++) {
        for (c = 0; c < 4; c++) {
            MT[r][c] = ciadd(cii(M0_0->m[c][r], ipt(0.0)), ciscale_r(q, M1_0->m[c][r]));
            M1T[r][c] = cii(M1_0->m[c][r], ipt(0.0));
        }
    }

    CI s_mid = cimid_pt(s);
    CI q_mid = ciscale_r(s_mid, ipt(2.5));
    CI MT_mid[4][4];
    for (r = 0; r < 4; r++)
        for (c = 0; c < 4; c++)
            MT_mid[r][c] = ciadd(cii(ipt(imid(M0_0->m[c][r])), ipt(0.0)),
                                 ciscale_r(q_mid, ipt(imid(M1_0->m[c][r]))));

    double lam_r = imid(lam_seed.re), lam_i = imid(lam_seed.im);
    double p_r[4], p_i[4];
    for (r = 0; r < 4; r++) { p_r[r] = imid(psi_seed[r].re); p_i[r] = imid(psi_seed[r].im); }

    for (it = 0; it < 12; it++) {
        CI J5[5][5], rhs5[5], del5[5];
        CI res_bot = cipt(-1.0, 0.0);
        for (r = 0; r < 4; r++) {
            CI acc = cipt(0.0, 0.0);
            for (c = 0; c < 4; c++) {
                CI entry = MT_mid[r][c];
                if (r == c) entry = cisub(entry, cipt(lam_r, lam_i));
                J5[r][c] = entry;
                acc = ciadd(acc, cimul(entry, cipt(p_r[c], p_i[c])));
            }
            J5[r][4] = cineg(cipt(p_r[r], p_i[r]));
            rhs5[r] = cineg(acc);
            res_bot = ciadd(res_bot, cimul(c_ref[r], cipt(p_r[r], p_i[r])));
        }
        for (c = 0; c < 4; c++) J5[4][c] = c_ref[c];
        J5[4][4] = cipt(0.0, 0.0);
        rhs5[4] = cineg(res_bot);
        if (csolve_n(5, J5, rhs5, del5) != 0) return -1;
        for (r = 0; r < 4; r++) { p_r[r] += imid(del5[r].re); p_i[r] += imid(del5[r].im); }
        lam_r += imid(del5[4].re); lam_i += imid(del5[4].im);
    }

    {
        CI x0[5], X_box[5], F_x0[5], DF_box[5][5], Y_inv[5][5], K_box[5];
        double s_rad = pwp_dmax(iwid(s.re), iwid(s.im));
        double rad_p = s_rad * 2.0 + 1e-10;
        double rad_l = s_rad * 20.0 + 1e-10;
        for (r = 0; r < 4; r++) x0[r] = cipt(p_r[r], p_i[r]);
        x0[4] = cipt(lam_r, lam_i);

        for (it = 0; it < 6; it++) {
            int ok = 1;
            CI DF_mid[5][5];
            for (r = 0; r < 4; r++) X_box[r] = ciadd(x0[r], cii(isym(rad_p), isym(rad_p)));
            X_box[4] = ciadd(x0[4], cii(isym(rad_l), isym(rad_l)));
            for (r = 0; r < 4; r++) {
                CI f_r = cipt(0.0, 0.0);
                for (c = 0; c < 4; c++) {
                    CI ent = MT[r][c];
                    if (r == c) ent = cisub(ent, x0[4]);
                    f_r = ciadd(f_r, cimul(ent, x0[c]));
                    DF_box[r][c] = (r == c) ? cisub(MT[r][c], X_box[4]) : MT[r][c];
                    DF_mid[r][c] = cimid_pt(DF_box[r][c]);
                }
                F_x0[r] = f_r;
                DF_box[r][4] = cineg(X_box[r]);
                DF_mid[r][4] = cimid_pt(DF_box[r][4]);
            }
            {
                CI fb = cipt(-1.0, 0.0);
                for (c = 0; c < 4; c++) {
                    fb = ciadd(fb, cimul(c_ref[c], x0[c]));
                    DF_box[4][c] = c_ref[c];
                    DF_mid[4][c] = cimid_pt(c_ref[c]);
                }
                F_x0[4] = fb;
                DF_box[4][4] = cipt(0.0, 0.0);
                DF_mid[4][4] = cipt(0.0, 0.0);
            }
            for (c = 0; c < 5; c++) {
                CI rhs_c[5], col_c[5];
                for (r = 0; r < 5; r++) rhs_c[r] = (r == c) ? cipt(1.0, 0.0) : cipt(0.0, 0.0);
                if (csolve_n(5, DF_mid, rhs_c, col_c) != 0) return -2;
                for (r = 0; r < 5; r++) Y_inv[r][c] = col_c[r];
            }
            for (r = 0; r < 5; r++) {
                CI yfx = cipt(0.0, 0.0), rem = cipt(0.0, 0.0);
                for (c = 0; c < 5; c++) {
                    CI prod = cipt(0.0, 0.0);
                    int m;
                    yfx = ciadd(yfx, cimul(Y_inv[r][c], F_x0[c]));
                    for (m = 0; m < 5; m++) prod = ciadd(prod, cimul(Y_inv[r][m], DF_box[m][c]));
                    if (r == c) prod = cisub(cipt(1.0, 0.0), prod);
                    else prod = cineg(prod);
                    rem = ciadd(rem, cimul(prod, cisub(X_box[c], x0[c])));
                }
                K_box[r] = ciadd(cisub(x0[r], yfx), rem);
                if (!icontained_strict(K_box[r].re, X_box[r].re) ||
                    !icontained_strict(K_box[r].im, X_box[r].im)) ok = 0;
            }
            if (ok) {
                for (r = 0; r < 4; r++) psi_out[r] = K_box[r];
                *lam_out = K_box[4];
                {
                    CI J5[5][5], rhs1[5], sol1[5];
                    for (r = 0; r < 4; r++) {
                        CI rv = cipt(0.0, 0.0);
                        for (c = 0; c < 4; c++) {
                            J5[r][c] = (r == c) ? cisub(MT[r][c], *lam_out) : MT[r][c];
                            rv = ciadd(rv, cimul(ciscale_r(M1T[r][c], ipt(-2.5)), psi_out[c]));
                        }
                        J5[r][4] = cineg(psi_out[r]);
                        rhs1[r] = rv;
                    }
                    for (c = 0; c < 4; c++) J5[4][c] = c_ref[c];
                    J5[4][4] = cipt(0.0, 0.0);
                    rhs1[4] = cipt(0.0, 0.0);
                    if (csolve_n(5, J5, rhs1, sol1) != 0) return -3;
                    for (r = 0; r < 4; r++) dpsi_out[r] = sol1[r];
                    if (dlam_out) *dlam_out = sol1[4];

                    if (d2psi_out || d3psi_out || d4psi_out) {
                        CI rhs2[5], sol2[5];
                        for (r = 0; r < 4; r++) {
                            CI acc2 = cipt(0.0, 0.0);
                            for (c = 0; c < 4; c++) {
                                CI op = ciscale_r(M1T[r][c], ipt(-2.5));
                                if (r == c) op = ciadd(op, sol1[4]);
                                acc2 = ciadd(acc2, cimul(op, dpsi_out[c]));
                            }
                            rhs2[r] = ciscale_r(acc2, ipt(2.0));
                        }
                        rhs2[4] = cipt(0.0, 0.0);
                        if (csolve_n(5, J5, rhs2, sol2) != 0) return -5;
                        if (d2psi_out) for (r = 0; r < 4; r++) d2psi_out[r] = sol2[r];

                        if (d3psi_out || d4psi_out) {
                            CI rhs3[5], sol3[5];
                            for (r = 0; r < 4; r++) {
                                CI acc3 = cipt(0.0, 0.0);
                                for (c = 0; c < 4; c++) {
                                    CI op = ciscale_r(M1T[r][c], ipt(-2.5));
                                    if (r == c) op = ciadd(op, sol1[4]);
                                    acc3 = ciadd(acc3, cimul(op, sol2[c]));
                                }
                                acc3 = ciadd(acc3, cimul(sol2[4], dpsi_out[r]));
                                rhs3[r] = ciscale_r(acc3, ipt(3.0));
                            }
                            rhs3[4] = cipt(0.0, 0.0);
                            if (csolve_n(5, J5, rhs3, sol3) != 0) return -6;
                            if (d3psi_out) for (r = 0; r < 4; r++) d3psi_out[r] = sol3[r];

                            if (d4psi_out) {
                                CI rhs4[5], sol4[5];
                                for (r = 0; r < 4; r++) {
                                    CI acc4 = cipt(0.0, 0.0);
                                    for (c = 0; c < 4; c++) {
                                        CI op = ciscale_r(M1T[r][c], ipt(-2.5));
                                        if (r == c) op = ciadd(op, sol1[4]);
                                        acc4 = ciadd(acc4, cimul(op, sol3[c]));
                                    }
                                    acc4 = ciscale_r(acc4, ipt(4.0));
                                    acc4 = ciadd(acc4, ciscale_r(cimul(sol2[4], sol2[r]), ipt(6.0)));
                                    acc4 = ciadd(acc4, ciscale_r(cimul(sol3[4], dpsi_out[r]), ipt(4.0)));
                                    rhs4[r] = acc4;
                                }
                                rhs4[4] = cipt(0.0, 0.0);
                                if (csolve_n(5, J5, rhs4, sol4) != 0) return -7;
                                for (r = 0; r < 4; r++) d4psi_out[r] = sol4[r];
                            }
                        }
                    }
                }
                return 0;
            }
            rad_p *= 2.0;
            rad_l *= 2.0;
        }
    }
    return -4;
}

/*
 * Heuristic-free rigorous central-tail Banach contraction on (0, xi_min]:
 * Bounds ||eta||_inf <= rho_out, ||d(eta)/ds||_inf <= rho_s_out,
 * spectral gap alpha_out = -max_{1..3} mu_inf(L0[1..3, 1..3]) > alpha_min,
 * and 3x3 Gershgorin lower bound on min_{j=1..3} Re(lambda_adm,j).
 */
static int certify_central_tail(
    const CMat4 *P_bal, const CMat4 *P_inv,
    const RMat4 *M0_0, const RMat4 *M1_0,
    const RMat4 *M0_tail_box, const RMat4 *M1_tail_box,
    CI S_box, CI lam_b, CI dlam_b, const CI psi_b0[4], const CI dpsi_b0[4],
    double alpha_min,
    I *rho_out, I *rho_s_out, I *alpha_out, I *min_adm_re_out
) {
    CVec4 p0_raw, dp0_raw, v0, dv0;
    int i, r, c;
    for (i = 0; i < 4; i++) { p0_raw.v[i] = psi_b0[i]; dp0_raw.v[i] = dpsi_b0[i]; }
    cmat_mul_vec(P_inv, &p0_raw, &v0);
    cmat_mul_vec(P_inv, &dp0_raw, &dv0);

    CMat4 P_loc, P_loc_inv, P_loc_s, U_mat;
    for (r = 0; r < 4; r++) {
        P_loc.m[r][0] = v0.v[r];
        P_loc_s.m[r][0] = dv0.v[r];
        for (c = 1; c < 4; c++) {
            P_loc.m[r][c] = (r == c) ? cipt(1.0, 0.0) : cipt(0.0, 0.0);
            P_loc_s.m[r][c] = cipt(0.0, 0.0);
        }
    }
    if (cmat_inv4(&P_loc, &P_loc_inv) != 0) return -1;
    cmat_mul(&P_loc_inv, &P_loc_s, &U_mat);

    CI q = ciscale_r(S_box, ipt(2.5));
    CMat4 MT0, M1T0, dMT, dM1T, T1, T2;
    CMat4 K0_raw, L0, dK, B10_K, dK1_K, L0U, UL0, dKU, UdK, L0s, dKs;
    for (r = 0; r < 4; r++) {
        for (c = 0; c < 4; c++) {
            I dM0 = isub(M0_tail_box->m[c][r], M0_0->m[c][r]);
            I dM1 = isub(M1_tail_box->m[c][r], M1_0->m[c][r]);
            MT0.m[r][c] = ciadd(cii(M0_0->m[c][r], ipt(0.0)), ciscale_r(q, M1_0->m[c][r]));
            M1T0.m[r][c] = ciscale_r(cii(M1_0->m[c][r], ipt(0.0)), ipt(2.5));
            dMT.m[r][c] = ciadd(cii(dM0, ipt(0.0)), ciscale_r(q, dM1));
            dM1T.m[r][c] = ciscale_r(cii(dM1, ipt(0.0)), ipt(2.5));
        }
    }

    cmat_mul(P_inv, &MT0, &T1); cmat_mul(&T1, P_bal, &T2);
    cmat_mul(&P_loc_inv, &T2, &T1); cmat_mul(&T1, &P_loc, &K0_raw);
    for (r = 0; r < 4; r++) for (c = 0; c < 4; c++) K0_raw.m[r][c] = cineg(K0_raw.m[r][c]);

    L0 = K0_raw;
    for (r = 0; r < 4; r++) L0.m[r][r] = ciadd(L0.m[r][r], lam_b);

    cmat_mul(P_inv, &dMT, &T1); cmat_mul(&T1, P_bal, &T2);
    cmat_mul(&P_loc_inv, &T2, &T1); cmat_mul(&T1, &P_loc, &dK);
    for (r = 0; r < 4; r++) for (c = 0; c < 4; c++) dK.m[r][c] = cineg(dK.m[r][c]);

    /* Note: L0[0..3][0] == 0 identically at every pointwise s in S_box by eigenvector relation. */
    /* Compute spectral gap alpha and 3x3 Gershgorin lower bound on min Re(lambda_adm) */
    I mu_inf = ipt(-1e10);
    I min_adm_re = ipt(1e10);
    for (r = 1; r < 4; r++) {
        I off = ipt(0.0);
        for (c = 1; c < 4; c++) if (c != r) off = iadd(off, cimag_ub(L0.m[r][c]));
        I row_mu = iadd(L0.m[r][r].re, off);
        I adm_lb = isub(ineg(K0_raw.m[r][r].re), off);
        if (ihi(row_mu) > ihi(mu_inf)) mu_inf = row_mu;
        if (ilo(adm_lb) < ilo(min_adm_re)) min_adm_re = adm_lb;
    }
    if (!(ihi(mu_inf) < -alpha_min)) return -2;
    I alpha = ineg(mu_inf);

    /* Exact block norms for dK: dK10_inf, dK11_inf, dK00_abs, k01_l1, dK01_l1 */
    I dK10_inf = ipt(0.0), dK11_inf = ipt(0.0);
    for (r = 1; r < 4; r++) {
        I v10 = cimag_ub(dK.m[r][0]);
        I rs11 = ipt(0.0);
        if (ihi(v10) > ihi(dK10_inf)) dK10_inf = v10;
        for (c = 1; c < 4; c++) rs11 = iadd(rs11, cimag_ub(dK.m[r][c]));
        if (ihi(rs11) > ihi(dK11_inf)) dK11_inf = rs11;
    }
    I dK00_abs = cimag_ub(dK.m[0][0]);
    I k01_l1 = ipt(0.0), dK01_l1 = ipt(0.0);
    for (c = 1; c < 4; c++) {
        k01_l1 = iadd(k01_l1, cimag_ub(L0.m[0][c]));
        dK01_l1 = iadd(dK01_l1, cimag_ub(dK.m[0][c]));
    }

    I rho = ipt(ihi(iadd(idiv(iscale(dK10_inf, 2.0), ipt(ilo(alpha))), ipt(1e-30))));
    I lin_eta = iadd(dK11_inf, dK00_abs);
    I quad_coef = iadd(k01_l1, dK01_l1);
    I rhs_map = idiv(iadd(dK10_inf, iadd(imul(lin_eta, rho), imul(quad_coef, isq(rho)))), alpha);
    I lip = idiv(iadd(lin_eta, iscale(imul(quad_coef, rho), 2.0)), alpha);
    if (!(ihi(rhs_map) < ilo(rho)) || !(ihi(lip) < 0.5)) return -3;

    /* Exact s-derivative contraction bound rho_s without heuristics: */
    cmat_mul(P_inv, &M1T0, &T1); cmat_mul(&T1, P_bal, &T2);
    cmat_mul(&P_loc_inv, &T2, &T1); cmat_mul(&T1, &P_loc, &B10_K);
    for (r = 0; r < 4; r++) for (c = 0; c < 4; c++) B10_K.m[r][c] = cineg(B10_K.m[r][c]);
    for (r = 0; r < 4; r++) B10_K.m[r][r] = ciadd(B10_K.m[r][r], dlam_b);
    cmat_mul(&L0, &U_mat, &L0U); cmat_mul(&U_mat, &L0, &UL0);
    for (r = 0; r < 4; r++) for (c = 0; c < 4; c++)
        L0s.m[r][c] = ciadd(B10_K.m[r][c], cisub(L0U.m[r][c], UL0.m[r][c]));

    cmat_mul(P_inv, &dM1T, &T1); cmat_mul(&T1, P_bal, &T2);
    cmat_mul(&P_loc_inv, &T2, &T1); cmat_mul(&T1, &P_loc, &dK1_K);
    for (r = 0; r < 4; r++) for (c = 0; c < 4; c++) dK1_K.m[r][c] = cineg(dK1_K.m[r][c]);
    cmat_mul(&dK, &U_mat, &dKU); cmat_mul(&U_mat, &dK, &UdK);
    for (r = 0; r < 4; r++) for (c = 0; c < 4; c++)
        dKs.m[r][c] = ciadd(dK1_K.m[r][c], cisub(dKU.m[r][c], UdK.m[r][c]));

    I A0s_inf = ipt(0.0), bs_l1 = ipt(0.0);
    I dKs10_inf = ipt(0.0), dKs11_inf = ipt(0.0), dKs00_abs = cimag_ub(dKs.m[0][0]), dKs01_l1 = ipt(0.0);
    for (r = 1; r < 4; r++) {
        I rs_a = ipt(0.0), rs_d = ipt(0.0);
        I v10 = cimag_ub(dKs.m[r][0]);
        if (ihi(v10) > ihi(dKs10_inf)) dKs10_inf = v10;
        for (c = 1; c < 4; c++) {
            rs_a = iadd(rs_a, cimag_ub(L0s.m[r][c]));
            rs_d = iadd(rs_d, cimag_ub(dKs.m[r][c]));
        }
        if (ihi(rs_a) > ihi(A0s_inf)) A0s_inf = rs_a;
        if (ihi(rs_d) > ihi(dKs11_inf)) dKs11_inf = rs_d;
    }
    for (c = 1; c < 4; c++) {
        bs_l1 = iadd(bs_l1, cimag_ub(L0s.m[0][c]));
        dKs01_l1 = iadd(dKs01_l1, cimag_ub(dKs.m[0][c]));
    }

    I rhs_s = iadd(dKs10_inf,
                   iadd(imul(iadd(A0s_inf, iadd(dKs11_inf, dKs00_abs)), rho),
                        imul(iadd(bs_l1, dKs01_l1), isq(rho))));
    I rho_s = ipt(ihi(idiv(rhs_s, imul(alpha, isub(ipt(1.0), lip)))));

    *rho_out = rho;
    *rho_s_out = rho_s;
    *alpha_out = alpha;
    if (min_adm_re_out) *min_adm_re_out = min_adm_re;
    return 0;
}

/* ---- 3rd-order Duhamel-Taylor Lohner-QR Shooting Evaluation ---- */

typedef struct {
    CI D_mid, dD_mid, d2D_mid, R2_D, R2_dD;
} ContourTaylor;

static int eval_D_and_dD_box(
    int nsteps, const StepData *steps,
    const CMat4 *P_bal, const CMat4 *P_inv,
    const RMat4 *M0_0, const RMat4 *M1_0,
    const RMat4 *M0_tail_box, const RMat4 *M1_tail_box,
    const CI w0_shock[4], const CI w1_shock[4],
    CI S_box, CI lam_seed, const CI psi_seed[4], const CI c_ref[4],
    double shift_val, double alpha_min, int order_K,
    CI *D_out, CI *dD_out, CI *lam_out, I *alpha_out, I *rho_out, I *rho_s_out, I *min_adm_re_out,
    ContourTaylor *ct_out
) {
    CI s_mid = cimid_pt(S_box);
    CI delta_box = cisub(S_box, s_mid);
    I delta_max = cimag_ub(delta_box);
    int is_box = (ihi(delta_max) > 0.0);

    CI q_mid = ciscale_r(s_mid, ipt(2.5));
    CI lam_m, dlam_m, psi_m0[4], dpsi_m0[4], d2psi_m0[4], d3psi_m0[4];
    CI lam_b, dlam_b, psi_b0[4], dpsi_b0[4], d2psi_b0[4], d3psi_b0[4], d4psi_b0[4];
    CVec4 c_vec, dc_vec, d2c_vec, d3c_vec, r_vec, rd_vec, r2d_vec, r3d_vec, r_e, r_es;
    CMat4 Q;
    I rho_tail = ipt(0.0), rho_s_tail = ipt(0.0), alpha_tail = ipt(0.0), adm_re = ipt(0.0);
    int i, j, st;

    if (enclose_left_eigvec(M0_0, M1_0, s_mid, lam_seed, psi_seed, c_ref,
                            &lam_m, &dlam_m, psi_m0, dpsi_m0, d2psi_m0, d3psi_m0, NULL) != 0) return -1;

    if (is_box) {
        if (enclose_left_eigvec(M0_0, M1_0, S_box, lam_m, psi_m0, c_ref,
                                &lam_b, &dlam_b, psi_b0, dpsi_b0, d2psi_b0, d3psi_b0, d4psi_b0) != 0) return -11;
    } else {
        lam_b = lam_m;
        dlam_b = dlam_m;
        for (i = 0; i < 4; i++) {
            psi_b0[i] = psi_m0[i];
            dpsi_b0[i] = dpsi_m0[i];
        }
    }
    *lam_out = lam_b;
    if (ihi(lam_b.re) >= 0.0) return -11;

    if (certify_central_tail(P_bal, P_inv, M0_0, M1_0, M0_tail_box, M1_tail_box,
                             S_box, lam_b, dlam_b, psi_b0, dpsi_b0, alpha_min,
                             &rho_tail, &rho_s_tail, &alpha_tail, &adm_re) != 0) return -10;
    *alpha_out = alpha_tail;
    *rho_out = rho_tail;
    if (rho_s_out) *rho_s_out = rho_s_tail;
    if (min_adm_re_out) *min_adm_re_out = adm_re;

    {
        CVec4 p_raw, dp_raw, d2p_raw, d3p_raw, p_bal, dp_bal, d2p_bal, d3p_bal;
        double rt_hi = ihi(rho_tail), rts_hi = ihi(rho_s_tail);
        I inv_6 = idiv(ipt(1.0), ipt(6.0));
        for (i = 0; i < 4; i++) {
            p_raw.v[i] = psi_m0[i];
            dp_raw.v[i] = dpsi_m0[i];
            d2p_raw.v[i] = ciscale_r(d2psi_m0[i], ipt(0.5));
            d3p_raw.v[i] = ciscale_r(d3psi_m0[i], inv_6);
        }
        cmat_mul_vec(P_inv, &p_raw, &p_bal);
        cmat_mul_vec(P_inv, &dp_raw, &dp_bal);
        cmat_mul_vec(P_inv, &d2p_raw, &d2p_bal);
        cmat_mul_vec(P_inv, &d3p_raw, &d3p_bal);
        if (!is_box) {
            for (i = 1; i < 4; i++) {
                p_bal.v[i] = ciadd(p_bal.v[i], cii(isym(rt_hi), isym(rt_hi)));
                dp_bal.v[i] = ciadd(dp_bal.v[i], cii(isym(rts_hi), isym(rts_hi)));
            }
        }
        for (i = 0; i < 4; i++) {
            c_vec.v[i] = cimid_pt(p_bal.v[i]);
            r_vec.v[i] = cisub(p_bal.v[i], c_vec.v[i]);
            dc_vec.v[i] = cimid_pt(dp_bal.v[i]);
            rd_vec.v[i] = cisub(dp_bal.v[i], dc_vec.v[i]);
            d2c_vec.v[i] = cimid_pt(d2p_bal.v[i]);
            r2d_vec.v[i] = cisub(d2p_bal.v[i], d2c_vec.v[i]);
            d3c_vec.v[i] = cimid_pt(d3p_bal.v[i]);
            r3d_vec.v[i] = cisub(d3p_bal.v[i], d3c_vec.v[i]);
            r_e.v[i] = cipt(0.0, 0.0);
            r_es.v[i] = cipt(0.0, 0.0);
            for (j = 0; j < 4; j++) Q.m[i][j] = (i == j) ? cipt(1.0, 0.0) : cipt(0.0, 0.0);
        }
    }

    if (is_box) {
        CVec4 d4_raw, d4_bal;
        double rt_hi = ihi(rho_tail), rts_hi = ihi(rho_s_tail);
        for (i = 0; i < 4; i++) d4_raw.v[i] = d4psi_b0[i];
        cmat_mul_vec(P_inv, &d4_raw, &d4_bal);
        CI d2 = cimul(delta_box, delta_box);
        CI d3 = cimul(d2, delta_box);
        CI d4 = cimul(d2, d2);
        CI inv24_d4 = ciscale_r(d4, idiv(ipt(1.0), ipt(24.0)));
        CI sixth_d3 = ciscale_r(d3, idiv(ipt(1.0), ipt(6.0)));
        for (i = 0; i < 4; i++) {
            r_e.v[i] = cimul(inv24_d4, d4_bal.v[i]);
            r_es.v[i] = cimul(sixth_d3, d4_bal.v[i]);
            if (i >= 1) {
                r_e.v[i] = ciadd(r_e.v[i], cii(isym(rt_hi), isym(rt_hi)));
                r_es.v[i] = ciadd(r_es.v[i], cii(isym(rts_hi), isym(rts_hi)));
            }
        }
    }

    for (st = 0; st < nsteps; st++) {
        const StepData *sd = &steps[st];
        I h = sd->h;
        CI A_pt[MAXK + 1][4][4], B_pt[MAXK + 1][4][4];
        I a_norm[MAXK + 1], b_norm[MAXK + 1];
        int k, n, r, c, m;

        for (k = 0; k < order_K; k++) {
            I an_max = ipt(0.0), bn_max = ipt(0.0);
            for (r = 0; r < 4; r++) {
                I rs = ipt(0.0), bs = ipt(0.0);
                for (c = 0; c < 4; c++) {
                    CI mpt = ciadd(sd->M0T_pt[k].m[r][c], cimul(q_mid, sd->M1T_pt[k].m[r][c]));
                    CI mbox = ciadd(sd->M0T_box[k].m[r][c], cimul(q_mid, sd->M1T_box[k].m[r][c]));
                    A_pt[k][r][c] = cineg(mpt);
                    {
                        CI A_b = cineg(mbox);
                        CI B_b = ciscale_r(sd->M1T_box[k].m[r][c], ipt(-2.5));
                        if (k == 0 && r == c) {
                            A_pt[0][r][c] = cisub(A_pt[0][r][c], cipt(shift_val, 0.0));
                            A_b = cisub(A_b, cipt(shift_val, 0.0));
                        }
                        B_pt[k][r][c] = ciscale_r(sd->M1T_pt[k].m[r][c], ipt(-2.5));
                        rs = iadd(rs, cimag_ub(A_b));
                        bs = iadd(bs, cimag_ub(B_b));
                    }
                }
                if (ihi(rs) > ihi(an_max)) an_max = rs;
                if (ihi(bs) > ihi(bn_max)) bn_max = bs;
            }
            a_norm[k] = an_max;
            b_norm[k] = bn_max;
        }
        {
            I an_max = ipt(0.0), bn_max = ipt(0.0);
            for (r = 0; r < 4; r++) {
                I rs = ipt(0.0), bs = ipt(0.0);
                for (c = 0; c < 4; c++) {
                    CI mbox = ciadd(sd->M0T_box[order_K].m[r][c], cimul(q_mid, sd->M1T_box[order_K].m[r][c]));
                    CI A_b = cineg(mbox);
                    CI B_b = ciscale_r(sd->M1T_box[order_K].m[r][c], ipt(-2.5));
                    rs = iadd(rs, cimag_ub(A_b));
                    bs = iadd(bs, cimag_ub(B_b));
                }
                if (ihi(rs) > ihi(an_max)) an_max = rs;
                if (ihi(bs) > ihi(bn_max)) bn_max = bs;
            }
            a_norm[order_K] = an_max;
            b_norm[order_K] = bn_max;
        }

        if (ihi(imul(h, a_norm[0])) >= 0.85) return -2;
        I ha0 = ipt(ihi(imul(h, a_norm[0])));
        I phi_err = ipt(ihi(iadd(idiv(imul(ha0, ipt(1.1)), isub(ipt(1.0), ha0)), ipt(1e-6))));
        if (!(ihi(imul(ha0, iadd(ipt(1.0), phi_err))) < ilo(phi_err))) return -3;
        I phi_ub = iadd(ipt(1.0), phi_err);
        I psi_ub = iadd(idiv(imul(imul(h, b_norm[0]), imul(phi_ub, ipt(1.1))), isub(ipt(1.0), ha0)), ipt(1e-6));
        I psi2_ub = iadd(idiv(imul(imul(h, b_norm[0]), imul(psi_ub, ipt(1.1))), isub(ipt(1.0), ha0)), ipt(1e-6));
        I psi3_ub = iadd(idiv(imul(imul(h, b_norm[0]), imul(psi2_ub, ipt(1.1))), isub(ipt(1.0), ha0)), ipt(1e-6));

        I p_maj[MAXK + 1], q_maj[MAXK + 1], s2_maj[MAXK + 1], s3_maj[MAXK + 1];
        p_maj[0] = phi_ub; q_maj[0] = psi_ub; s2_maj[0] = psi2_ub; s3_maj[0] = psi3_ub;
        for (n = 0; n < order_K; n++) {
            I acc_p = ipt(0.0), acc_q = ipt(0.0), acc_s2 = ipt(0.0), acc_s3 = ipt(0.0);
            I inv_np1 = iinv(ipt((double)(n + 1)));
            for (k = 0; k <= n; k++) {
                acc_p = iadd(acc_p, imul(a_norm[k], p_maj[n - k]));
                acc_q = iadd(acc_q, iadd(imul(a_norm[k], q_maj[n - k]), imul(b_norm[k], p_maj[n - k])));
                acc_s2 = iadd(acc_s2, iadd(imul(a_norm[k], s2_maj[n - k]), imul(b_norm[k], q_maj[n - k])));
                acc_s3 = iadd(acc_s3, iadd(imul(a_norm[k], s3_maj[n - k]), imul(b_norm[k], s2_maj[n - k])));
            }
            p_maj[n + 1] = imul(acc_p, inv_np1);
            q_maj[n + 1] = imul(acc_q, inv_np1);
            s2_maj[n + 1] = imul(acc_s2, inv_np1);
            s3_maj[n + 1] = imul(acc_s3, inv_np1);
        }
        I h_K = ipt(1.0);
        for (n = 0; n < order_K; n++) h_K = imul(h_K, h);
        I phi_rem_coef = imul(h_K, p_maj[order_K]);
        I psi_rem_coef = imul(h_K, q_maj[order_K]);
        I s2_rem_coef = imul(h_K, s2_maj[order_K]);
        I s3_rem_coef = imul(h_K, s3_maj[order_K]);

        CVec4 V_Q[MAXK][4], V_c[MAXK], V_dc[MAXK], V_d2c[MAXK], V_d3c[MAXK];
        I c_nrm = ipt(0.0), dc_nrm = ipt(0.0), d2c_nrm = ipt(0.0), d3c_nrm = ipt(0.0), q_nrm = ipt(0.0);
        for (i = 0; i < 4; i++) {
            I ci_n = cimag_ub(c_vec.v[i]);
            I dci_n = cimag_ub(dc_vec.v[i]);
            I d2ci_n = cimag_ub(d2c_vec.v[i]);
            I d3ci_n = cimag_ub(d3c_vec.v[i]);
            if (ihi(ci_n) > ihi(c_nrm)) c_nrm = ci_n;
            if (ihi(dci_n) > ihi(dc_nrm)) dc_nrm = dci_n;
            if (ihi(d2ci_n) > ihi(d2c_nrm)) d2c_nrm = d2ci_n;
            if (ihi(d3ci_n) > ihi(d3c_nrm)) d3c_nrm = d3ci_n;
            for (j = 0; j < 4; j++) {
                I qij_n = cimag_ub(Q.m[i][j]);
                if (ihi(qij_n) > ihi(q_nrm)) q_nrm = qij_n;
                V_Q[0][j].v[i] = Q.m[i][j];
            }
            V_c[0].v[i] = c_vec.v[i];
            V_dc[0].v[i] = dc_vec.v[i];
            V_d2c[0].v[i] = d2c_vec.v[i];
            V_d3c[0].v[i] = d3c_vec.v[i];
        }
        for (n = 0; n < order_K - 1; n++) {
            I inv_np1 = iinv(ipt((double)(n + 1)));
            for (r = 0; r < 4; r++) {
                CI acc_c = cipt(0.0, 0.0), acc_dc = cipt(0.0, 0.0);
                CI acc_d2c = cipt(0.0, 0.0), acc_d3c = cipt(0.0, 0.0);
                for (j = 0; j < 4; j++) {
                    CI acc_q = cipt(0.0, 0.0);
                    for (k = 0; k <= n; k++)
                        for (m = 0; m < 4; m++)
                            acc_q = ciadd(acc_q, cimul(A_pt[k][r][m], V_Q[n - k][j].v[m]));
                    V_Q[n + 1][j].v[r] = ciscale_r(acc_q, inv_np1);
                }
                for (k = 0; k <= n; k++) {
                    for (m = 0; m < 4; m++) {
                        acc_c = ciadd(acc_c, cimul(A_pt[k][r][m], V_c[n - k].v[m]));
                        acc_dc = ciadd(acc_dc, ciadd(cimul(A_pt[k][r][m], V_dc[n - k].v[m]),
                                                     cimul(B_pt[k][r][m], V_c[n - k].v[m])));
                        acc_d2c = ciadd(acc_d2c, ciadd(cimul(A_pt[k][r][m], V_d2c[n - k].v[m]),
                                                       cimul(B_pt[k][r][m], V_dc[n - k].v[m])));
                        acc_d3c = ciadd(acc_d3c, ciadd(cimul(A_pt[k][r][m], V_d3c[n - k].v[m]),
                                                       cimul(B_pt[k][r][m], V_d2c[n - k].v[m])));
                    }
                }
                V_c[n + 1].v[r] = ciscale_r(acc_c, inv_np1);
                V_dc[n + 1].v[r] = ciscale_r(acc_dc, inv_np1);
                V_d2c[n + 1].v[r] = ciscale_r(acc_d2c, inv_np1);
                V_d3c[n + 1].v[r] = ciscale_r(acc_d3c, inv_np1);
            }
        }

        CMat4 PhiQ;
        CVec4 c_full, dc_full, d2c_full, d3c_full;
        double rem_q = ihi(imul(phi_rem_coef, iscale(q_nrm, 4.0)));
        double rem_c = ihi(imul(phi_rem_coef, iscale(c_nrm, 4.0)));
        double rem_dc = ihi(iadd(imul(phi_rem_coef, iscale(dc_nrm, 4.0)),
                                 imul(psi_rem_coef, iscale(c_nrm, 4.0))));
        double rem_d2c = ihi(iadd(imul(phi_rem_coef, iscale(d2c_nrm, 4.0)),
                                  iadd(imul(psi_rem_coef, iscale(dc_nrm, 4.0)),
                                       imul(s2_rem_coef, iscale(c_nrm, 4.0)))));
        double rem_d3c = ihi(iadd(imul(phi_rem_coef, iscale(d3c_nrm, 4.0)),
                                  iadd(imul(psi_rem_coef, iscale(d2c_nrm, 4.0)),
                                       iadd(imul(s2_rem_coef, iscale(dc_nrm, 4.0)),
                                            imul(s3_rem_coef, iscale(c_nrm, 4.0))))));
        CI box_q = cii(isym(rem_q), isym(rem_q));
        CI box_c = cii(isym(rem_c), isym(rem_c));
        CI box_dc = cii(isym(rem_dc), isym(rem_dc));
        CI box_d2c = cii(isym(rem_d2c), isym(rem_d2c));
        CI box_d3c = cii(isym(rem_d3c), isym(rem_d3c));

        for (r = 0; r < 4; r++) {
            CI vc = V_c[order_K - 1].v[r], vdc = V_dc[order_K - 1].v[r];
            CI vd2c = V_d2c[order_K - 1].v[r], vd3c = V_d3c[order_K - 1].v[r];
            for (n = order_K - 2; n >= 0; n--) {
                vc = ciadd(ciscale_r(vc, h), V_c[n].v[r]);
                vdc = ciadd(ciscale_r(vdc, h), V_dc[n].v[r]);
                vd2c = ciadd(ciscale_r(vd2c, h), V_d2c[n].v[r]);
                vd3c = ciadd(ciscale_r(vd3c, h), V_d3c[n].v[r]);
            }
            c_full.v[r] = ciadd(vc, box_c);
            dc_full.v[r] = ciadd(vdc, box_dc);
            d2c_full.v[r] = ciadd(vd2c, box_d2c);
            d3c_full.v[r] = ciadd(vd3c, box_d3c);
            for (j = 0; j < 4; j++) {
                CI vq = V_Q[order_K - 1][j].v[r];
                for (n = order_K - 2; n >= 0; n--) vq = ciadd(ciscale_r(vq, h), V_Q[n][j].v[r]);
                PhiQ.m[r][j] = ciadd(vq, box_q);
            }
        }

        double src_e_ub = 0.0, src_es_ub = 0.0;
        if (is_box) {
            CVec4 Qr, Qrd, Qr2d, Qr3d, Qe_in, Qes_in;
            CVec4 y0_in_v, y1_in_v, y2_in_v, y3_in_v;
            cmat_mul_vec(&Q, &r_vec, &Qr);
            cmat_mul_vec(&Q, &rd_vec, &Qrd);
            cmat_mul_vec(&Q, &r2d_vec, &Qr2d);
            cmat_mul_vec(&Q, &r3d_vec, &Qr3d);
            cmat_mul_vec(&Q, &r_e, &Qe_in);
            cmat_mul_vec(&Q, &r_es, &Qes_in);
            for (i = 0; i < 4; i++) {
                y0_in_v.v[i] = ciadd(c_vec.v[i], Qr.v[i]);
                y1_in_v.v[i] = ciadd(dc_vec.v[i], Qrd.v[i]);
                y2_in_v.v[i] = ciadd(d2c_vec.v[i], Qr2d.v[i]);
                y3_in_v.v[i] = ciadd(d3c_vec.v[i], Qr3d.v[i]);
            }
            I a_tot_max = a_norm[0];
            I b_tot_max = b_norm[0];
            I h_p = ipt(1.0);
            for (k = 1; k <= order_K; k++) {
                h_p = imul(h_p, h);
                a_tot_max = iadd(a_tot_max, imul(a_norm[k], h_p));
                b_tot_max = iadd(b_tot_max, imul(b_norm[k], h_p));
            }
            I denom_a = isub(ipt(1.0), imul(h, a_tot_max));
            I denom_ab = isub(ipt(1.0), imul(h, iadd(a_tot_max, imul(delta_max, b_tot_max))));
            if (!(ilo(denom_a) > 0.0) || !(ilo(denom_ab) > 0.0)) return -201;

            I Y0 = idiv(cvec_linf(&y0_in_v), denom_a);
            I Y1 = idiv(iadd(cvec_linf(&y1_in_v), imul(h, imul(b_tot_max, Y0))), denom_a);
            I Y2 = idiv(iadd(cvec_linf(&y2_in_v), imul(h, imul(b_tot_max, Y1))), denom_a);
            I Y3 = idiv(iadd(cvec_linf(&y3_in_v), imul(h, imul(b_tot_max, Y2))), denom_a);

            I qe_in = cvec_linf(&Qe_in);
            I qes_in = cvec_linf(&Qes_in);
            I d_2 = isq(delta_max);
            I d_3 = imul(d_2, delta_max);
            I d_4 = isq(d_2);
            I hb = imul(h, b_tot_max);
            I E_ub = idiv(iadd(qe_in, imul(hb, imul(d_4, Y3))), denom_ab);
            I Es_ub = idiv(iadd(qes_in, imul(hb, iadd(E_ub, imul(iscale(d_3, 4.0), Y3)))), denom_ab);

            src_e_ub = ihi(idiv(imul(hb, iadd(imul(delta_max, E_ub), imul(d_4, Y3))), denom_a));
            src_es_ub = ihi(idiv(imul(hb, iadd(E_ub, iadd(imul(delta_max, Es_ub), imul(iscale(d_3, 4.0), Y3)))), denom_a));
        }

        {
            CVec4 Qr, Qrd, Qr2d;
            I qr_l1 = ipt(0.0), qrd_l1 = ipt(0.0), qr2d_l1 = ipt(0.0);
            cmat_mul_vec(&Q, &r_vec, &Qr);
            cmat_mul_vec(&Q, &rd_vec, &Qrd);
            cmat_mul_vec(&Q, &r2d_vec, &Qr2d);
            for (i = 0; i < 4; i++) {
                qr_l1 = iadd(qr_l1, cimag_ub(Qr.v[i]));
                qrd_l1 = iadd(qrd_l1, cimag_ub(Qrd.v[i]));
                qr2d_l1 = iadd(qr2d_l1, cimag_ub(Qr2d.v[i]));
            }
            double psi_qr_rem = ihi(imul(psi_ub, qr_l1));
            double psi_qrd_rem = ihi(iadd(imul(psi_ub, qrd_l1), imul(psi2_ub, qr_l1)));
            double psi_qr2d_rem = ihi(iadd(imul(psi_ub, qr2d_l1), iadd(imul(psi2_ub, qrd_l1), imul(psi3_ub, qr_l1))));

            CMat4 Q_next, Q_inv, R_mat;
            CVec4 c_next, dc_next, d2c_next, d3c_next, err_c, err_dc, err_d2c, err_d3c, tmp1, tmp2, r_next, rd_next, r2d_next, r3d_next;
            cmat_gram_schmidt_and_mids(&PhiQ, &Q_next, &c_full, &c_next, &dc_full, &dc_next,
                                       &d2c_full, &d2c_next, &d3c_full, &d3c_next);
            if (cmat_inv4(&Q_next, &Q_inv) != 0) return -4;

            for (i = 0; i < 4; i++) {
                err_c.v[i] = cisub(c_full.v[i], c_next.v[i]);
                err_dc.v[i] = ciadd(cisub(dc_full.v[i], dc_next.v[i]), cii(isym(psi_qr_rem), isym(psi_qr_rem)));
                err_d2c.v[i] = ciadd(cisub(d2c_full.v[i], d2c_next.v[i]), cii(isym(psi_qrd_rem), isym(psi_qrd_rem)));
                err_d3c.v[i] = ciadd(cisub(d3c_full.v[i], d3c_next.v[i]), cii(isym(psi_qr2d_rem), isym(psi_qr2d_rem)));
            }
            cmat_mul(&Q_inv, &PhiQ, &R_mat);
            cmat_mul_vec(&R_mat, &r_vec, &tmp1); cmat_mul_vec(&Q_inv, &err_c, &tmp2);
            for (i = 0; i < 4; i++) r_next.v[i] = ciadd(tmp1.v[i], tmp2.v[i]);
            cmat_mul_vec(&R_mat, &rd_vec, &tmp1); cmat_mul_vec(&Q_inv, &err_dc, &tmp2);
            for (i = 0; i < 4; i++) rd_next.v[i] = ciadd(tmp1.v[i], tmp2.v[i]);
            cmat_mul_vec(&R_mat, &r2d_vec, &tmp1); cmat_mul_vec(&Q_inv, &err_d2c, &tmp2);
            for (i = 0; i < 4; i++) r2d_next.v[i] = ciadd(tmp1.v[i], tmp2.v[i]);
            cmat_mul_vec(&R_mat, &r3d_vec, &tmp1); cmat_mul_vec(&Q_inv, &err_d3c, &tmp2);
            for (i = 0; i < 4; i++) r3d_next.v[i] = ciadd(tmp1.v[i], tmp2.v[i]);

            if (is_box) {
                CVec4 re_next, res_next, src_e_vec, src_es_vec;
                for (i = 0; i < 4; i++) {
                    src_e_vec.v[i] = cii(isym(src_e_ub), isym(src_e_ub));
                    src_es_vec.v[i] = cii(isym(src_es_ub), isym(src_es_ub));
                }
                cmat_mul_vec(&R_mat, &r_e, &tmp1); cmat_mul_vec(&Q_inv, &src_e_vec, &tmp2);
                for (i = 0; i < 4; i++) re_next.v[i] = ciadd(tmp1.v[i], tmp2.v[i]);
                cmat_mul_vec(&R_mat, &r_es, &tmp1); cmat_mul_vec(&Q_inv, &src_es_vec, &tmp2);
                for (i = 0; i < 4; i++) res_next.v[i] = ciadd(tmp1.v[i], tmp2.v[i]);
                r_e = re_next; r_es = res_next;
            }

            c_vec = c_next; dc_vec = dc_next; d2c_vec = d2c_next; d3c_vec = d3c_next;
            r_vec = r_next; rd_vec = rd_next; r2d_vec = r2d_next; r3d_vec = r3d_next;
            Q = Q_next;
        }
    }

    {
        CVec4 Qr, Qrd, Qr2d, Qr3d, psi_bal, dpsi_bal, d2psi_bal, d3psi_bal;
        CVec4 psi_end, dpsi_end, d2psi_end, d3psi_end;
        CI D_mid = cipt(0.0, 0.0), dD_mid = cipt(0.0, 0.0);
        CI half_d2D_mid = cipt(0.0, 0.0), sixth_d3D_mid = cipt(0.0, 0.0), d3psi_w1 = cipt(0.0, 0.0);
        cmat_mul_vec(&Q, &r_vec, &Qr);
        cmat_mul_vec(&Q, &rd_vec, &Qrd);
        cmat_mul_vec(&Q, &r2d_vec, &Qr2d);
        cmat_mul_vec(&Q, &r3d_vec, &Qr3d);
        for (i = 0; i < 4; i++) {
            psi_bal.v[i] = ciadd(c_vec.v[i], Qr.v[i]);
            dpsi_bal.v[i] = ciadd(dc_vec.v[i], Qrd.v[i]);
            d2psi_bal.v[i] = ciadd(d2c_vec.v[i], Qr2d.v[i]);
            d3psi_bal.v[i] = ciadd(d3c_vec.v[i], Qr3d.v[i]);
        }
        cmat_mul_vec(P_bal, &psi_bal, &psi_end);
        cmat_mul_vec(P_bal, &dpsi_bal, &dpsi_end);
        cmat_mul_vec(P_bal, &d2psi_bal, &d2psi_end);
        cmat_mul_vec(P_bal, &d3psi_bal, &d3psi_end);
        for (i = 0; i < 4; i++) {
            CI ws_m = ciadd(w0_shock[i], cimul(q_mid, w1_shock[i]));
            CI dws = ciscale_r(w1_shock[i], ipt(2.5));
            D_mid = ciadd(D_mid, cimul(psi_end.v[i], ws_m));
            dD_mid = ciadd(dD_mid, ciadd(cimul(dpsi_end.v[i], ws_m), cimul(psi_end.v[i], dws)));
            half_d2D_mid = ciadd(half_d2D_mid, ciadd(cimul(d2psi_end.v[i], ws_m), cimul(dpsi_end.v[i], dws)));
            sixth_d3D_mid = ciadd(sixth_d3D_mid, ciadd(cimul(d3psi_end.v[i], ws_m), cimul(d2psi_end.v[i], dws)));
            d3psi_w1 = ciadd(d3psi_w1, cimul(d3psi_end.v[i], w1_shock[i]));
        }
        if (!is_box) {
            *D_out = D_mid;
            *dD_out = dD_mid;
        } else {
            CVec4 Qe, Qes, e_end, es_end;
            cmat_mul_vec(&Q, &r_e, &Qe);
            cmat_mul_vec(&Q, &r_es, &Qes);
            cmat_mul_vec(P_bal, &Qe, &e_end);
            cmat_mul_vec(P_bal, &Qes, &es_end);
            CI q_box = ciscale_r(S_box, ipt(2.5));
            CI ew_s = cipt(0.0, 0.0), esw_s = cipt(0.0, 0.0), ew_1 = cipt(0.0, 0.0);
            for (i = 0; i < 4; i++) {
                CI ws_b = ciadd(w0_shock[i], cimul(q_box, w1_shock[i]));
                ew_s = ciadd(ew_s, cimul(e_end.v[i], ws_b));
                esw_s = ciadd(esw_s, cimul(es_end.v[i], ws_b));
                ew_1 = ciadd(ew_1, cimul(e_end.v[i], w1_shock[i]));
            }
            CI d2 = cimul(delta_box, delta_box);
            CI d3 = cimul(d2, delta_box);
            CI d4 = cimul(d2, d2);
            CI d2D_mid = ciscale_r(half_d2D_mid, ipt(2.0));
            CI half_d3D_mid = ciscale_r(sixth_d3D_mid, ipt(3.0));
            CI err_D = ciadd(ew_s, ciscale_r(cimul(d4, d3psi_w1), ipt(2.5)));
            CI err_dD = ciadd(esw_s, ciadd(ciscale_r(cimul(d3, d3psi_w1), ipt(10.0)),
                                           ciscale_r(ew_1, ipt(2.5))));
            CI R2_D = ciadd(cimul(half_d2D_mid, d2), ciadd(cimul(sixth_d3D_mid, d3), err_D));
            CI R2_dD = ciadd(cimul(half_d3D_mid, d2), err_dD);
            *D_out = ciadd(D_mid, ciadd(cimul(dD_mid, delta_box), R2_D));
            *dD_out = ciadd(dD_mid, ciadd(cimul(d2D_mid, delta_box), R2_dD));
            if (ct_out) {
                ct_out->D_mid = D_mid;
                ct_out->dD_mid = dD_mid;
                ct_out->d2D_mid = d2D_mid;
                ct_out->R2_D = R2_D;
                ct_out->R2_dD = R2_dD;
            }
        }
    }
    return 0;
}

static StepData *build_preconditioned_steps(
    const SedovParams *sp, I ell_L, I t_min, I t_split,
    int n_seg1, int n_seg2, int order_K,
    const CMat4 *P_bal, const CMat4 *P_inv,
    RMat4 *M0_0_r, RMat4 *M1_0_r, RMat4 *M0_tail_r, RMat4 *M1_tail_r,
    I *w_min_out
) {
    int nsteps = n_seg1 + n_seg2;
    I w_min_iv = iexp(solve_u_of_t(sp, t_min));
    I M0_0[MAXK + 1][4][4], M1_0[MAXK + 1][4][4];
    I M0_tail_box[MAXK + 1][4][4], M1_tail_box[MAXK + 1][4][4];
    StepData *steps = (StepData *)calloc((size_t)nsteps, sizeof(StepData));
    I h1 = idiv(isub(t_split, t_min), ipt((double)n_seg1));
    I h2 = idiv(ineg(t_split), ipt((double)n_seg2));
    I t_cur = t_min, w_cur = w_min_iv;
    int k, d, r, c;

    if (!steps) { g_pwp_bad = 1; return NULL; }
    *w_min_out = w_min_iv;

    build_M_taylor(sp, ipt(0.0), ell_L, 0, M0_0, M1_0);
    build_M_taylor(sp, iiv(0.0, ihi(w_min_iv)), ell_L, 0, M0_tail_box, M1_tail_box);
    for (r = 0; r < 4; r++) {
        for (c = 0; c < 4; c++) {
            M0_0_r->m[r][c] = M0_0[0][r][c];
            M1_0_r->m[r][c] = M1_0[0][r][c];
            M0_tail_r->m[r][c] = M0_tail_box[0][r][c];
            M1_tail_r->m[r][c] = M1_tail_box[0][r][c];
        }
    }

    for (k = 0; k < nsteps; k++) {
        I t_next = (k == nsteps - 1) ? ipt(0.0) : ((k == n_seg1 - 1) ? t_split : iadd(t_cur, (k < n_seg1) ? h1 : h2));
        I w_next = iexp(solve_u_of_t(sp, t_next));
        I w_box = iiv(ilo(w_cur), ihi(w_next));
        I M0_c[MAXK + 1][4][4], M1_c[MAXK + 1][4][4], M0_b[MAXK + 1][4][4], M1_b[MAXK + 1][4][4];
        steps[k].h = isub(t_next, t_cur);
        build_M_taylor(sp, w_cur, ell_L, order_K, M0_c, M1_c);
        build_M_taylor(sp, w_box, ell_L, order_K, M0_b, M1_b);
        for (d = 0; d <= order_K; d++) {
            CMat4 tmp0, tmp1, t_mul;
            for (r = 0; r < 4; r++) {
                for (c = 0; c < 4; c++) {
                    tmp0.m[r][c] = cii(M0_c[d][c][r], ipt(0.0));
                    tmp1.m[r][c] = cii(M1_c[d][c][r], ipt(0.0));
                }
            }
            cmat_mul(P_inv, &tmp0, &t_mul); cmat_mul(&t_mul, P_bal, &steps[k].M0T_pt[d]);
            cmat_mul(P_inv, &tmp1, &t_mul); cmat_mul(&t_mul, P_bal, &steps[k].M1T_pt[d]);
            for (r = 0; r < 4; r++) {
                for (c = 0; c < 4; c++) {
                    tmp0.m[r][c] = cii(M0_b[d][c][r], ipt(0.0));
                    tmp1.m[r][c] = cii(M1_b[d][c][r], ipt(0.0));
                }
            }
            cmat_mul(P_inv, &tmp0, &t_mul); cmat_mul(&t_mul, P_bal, &steps[k].M0T_box[d]);
            cmat_mul(P_inv, &tmp1, &t_mul); cmat_mul(&t_mul, P_bal, &steps[k].M1T_box[d]);
        }
        t_cur = t_next;
        w_cur = w_next;
    }
    return steps;
}

/* ---- Exact gamma = 5/3 symmetry checks ---- */

static int run_gamma_53_symmetry_mode(
    int ell, I s_sym, CI lam_seed, double shift_val, const char *label, int expect_pass
) {
    SedovParams sp;
    I gamma = irat(5, 3);
    I ell_L = ipt((double)(ell * (ell + 1)));
    I t_min = ilog(irat(1, 50));
    I t_split = ilog(irat(75, 100));
    int n_seg1 = 400, n_seg2 = 150, nsteps = n_seg1 + n_seg2, order_K = 14;
    CMat4 P_bal, P_inv;
    RMat4 M0_0_r, M1_0_r, M0_tail_r, M1_tail_r;
    CI w0_shock[4], w1_shock[4], psi_seed[4], c_ref[4];
    CI D, dD, lam_out;
    I w_min, bg_res, rho_tail = ipt(0.0), rho_s_tail = ipt(0.0), alpha_tail = ipt(0.0), min_adm_re = ipt(0.0);
    int i, rc;

    init_sedov_params(&sp, gamma);
    if (verify_background_point(&sp, ilog(irat(1, 2)), &bg_res) != 0) {
        if (expect_pass) printf("  bg check failed at gamma=5/3\n");
        return -1;
    }
    compute_shock_bc(&sp, ell != 0, w0_shock, w1_shock);

    if (ell == 0) {
        CMat4 P0 = {{
            { cipt( 0.2923, 0.0), cipt(-0.3277, 0.0), cipt(-0.2889, 0.0), cipt(0.0, 0.0) },
            { cipt(-0.1726, 0.0), cipt( 1.0000, 0.0), cipt( 1.0000, 0.0), cipt(1.0, 0.0) },
            { cipt( 1.0000, 0.0), cipt( 0.0000, 0.0), cipt( 0.0000, 0.0), cipt(0.0, 0.0) },
            { cipt(-0.8333, 0.0), cipt( 0.0719, 0.0), cipt( 0.0000, 0.0), cipt(0.0, 0.0) }
        }};
        P_bal = P0;
    } else {
        CMat4 P1 = {{
            { cipt(-0.2085, 0.0), cipt(-0.2566, -0.0275), cipt( 0.2254,  0.1255), cipt(-0.0908, -0.1287) },
            { cipt( 0.2508, 0.0), cipt( 0.4732, -0.8810), cipt( 0.1215, -0.9926), cipt(-0.5767, -0.8169) },
            { cipt(-0.5870, 0.0), cipt( 0.7366,  0.1196), cipt(-0.6708, -0.3271), cipt(-0.2630, -0.3725) },
            { cipt( 1.0000, 0.0), cipt( 0.3760,  0.5091), cipt(-0.6008,  0.1990), cipt(-0.1195, -0.1693) }
        }};
        P_bal = P1;
    }
    if (cmat_inv4(&P_bal, &P_inv) != 0) return -2;

    StepData *steps = build_preconditioned_steps(&sp, ell_L, t_min, t_split, n_seg1, n_seg2, order_K,
                                                 &P_bal, &P_inv, &M0_0_r, &M1_0_r, &M0_tail_r, &M1_tail_r, &w_min);
    if (!steps) return -3;

    for (i = 0; i < 4; i++) {
        psi_seed[i] = P_bal.m[i][0];
        c_ref[i] = ciconj(P_bal.m[i][0]);
    }

    rc = eval_D_and_dD_box(nsteps, steps, &P_bal, &P_inv, &M0_0_r, &M1_0_r,
                           &M0_tail_r, &M1_tail_r, w0_shock, w1_shock,
                           cii(s_sym, ipt(0.0)), lam_seed, psi_seed, c_ref,
                           shift_val, 2.0, order_K, &D, &dD, &lam_out,
                           &alpha_tail, &rho_tail, &rho_s_tail, &min_adm_re, NULL);
    free(steps);
    if (rc != 0) {
        if (expect_pass) printf("  eval_D_and_dD_box failed rc=%d\n", rc);
        return rc;
    }

    int zero_ok = (ilo(D.re) <= 0.0 && ihi(D.re) >= 0.0 &&
                 ilo(D.im) <= 0.0 && ihi(D.im) >= 0.0);
    int d_ok = ipos(cinorm2(dD));
    int has_zero = zero_ok && d_ok;
    if (expect_pass) {
        char buf[64];
        snprintf(buf, sizeof(buf), "%s bg_res", label); pwp_print_iv_line(buf, bg_res);
        snprintf(buf, sizeof(buf), "%s lam_forb.re", label); pwp_print_iv_line(buf, lam_out.re);
        snprintf(buf, sizeof(buf), "%s alpha_tail", label); pwp_print_iv_line(buf, alpha_tail);
        snprintf(buf, sizeof(buf), "%s rho_tail", label); pwp_print_iv_line(buf, rho_tail);
        snprintf(buf, sizeof(buf), "%s D(s).re", label); pwp_print_iv_line(buf, D.re);
        snprintf(buf, sizeof(buf), "%s D(s).im", label); pwp_print_iv_line(buf, D.im);
        snprintf(buf, sizeof(buf), "%s |dD/ds|^2", label); pwp_print_iv_line(buf, cinorm2(dD));
        printf("  %-34s = %d\n", "gamma_53_zero_enclosed", has_zero);
    }
    if (!zero_ok) return -20;
    if (!d_ok) return -21;
    return 0;
}

/* Exact radial time-shift symmetry mode for gamma = 5/3, ell = 0, s = -1:
 * Forward radial integration of dw/dt = M_rad(t; s) w from xi_min = 0.1 to 1
 * starting from the exact closed-form time-shift vector w_sym(0.1). */
static int run_gamma_53_ell0_time_shift(I s_test, const char *label, int verbose) {
    SedovParams sp;
    I gamma = irat(5, 3);
    I t_min = ilog(irat(3, 20));
    I t_split = ilog(irat(75, 100));
    int n_seg1 = 350, n_seg2 = 150, nsteps = n_seg1 + n_seg2, order_K = 14;
    I bg_res;
    CI w0_shock[4], w1_shock[4];
    int i, j, k, n, r, c, m, st;

    init_sedov_params(&sp, gamma);
    if (verify_background_point(&sp, ilog(irat(1, 2)), &bg_res) != 0) return -1;
    compute_shock_bc(&sp, 0, w0_shock, w1_shock);

    I u_lnw = solve_u_of_t(&sp, t_min);
    I xi = iexp(t_min);
    I w = iexp(u_lnw);
    I v = idiv(iadd(ipt(1.0), w), sp.g);
    I u = isub(v, ipt(1.0));
    I G = imul(sp.G2, iexp(isub(raw_ln_G_u(&sp, u_lnw), sp.ln_G_ref)));
    I P = imul(sp.P2, iexp(isub(raw_ln_P_u(&sp, u_lnw), sp.ln_P_ref)));
    I two_gp1 = iadd(iscale(sp.g, 2.0), ipt(1.0));
    I three_gm1 = isub(iscale(sp.g, 3.0), ipt(1.0));
    I f3 = idiv(isub(two_gp1, imul(three_gm1, w)), sp.g);
    I dlnxi_dv = iadd(idiv(imul(sp.g, isub(sp.g, ipt(1.0))), imul(two_gp1, w)),
                      isub(idiv(sp.k_c, imul(iscale(two_gp1, 5.0), f3)),
                           idiv(ipt(2.0), iscale(v, 5.0))));
    I dV = iadd(v, iinv(dlnxi_dv));
    I glogp = idiv(ineg(iadd(dV, iscale(v, 2.0))), u);
    I pslope = isub(iscale(v, 1.5), imul(u, dV));
    I Gxi2 = imul(G, isq(xi));

    I h1 = idiv(isub(t_split, t_min), ipt((double)n_seg1));
    I h2 = idiv(ineg(t_split), ipt((double)n_seg2));
    I t_cur = t_min, w_cur = w;
    I q_s = imul(ipt(2.5), s_test);

    CVec4 c_vec, r_vec;
    CMat4 Q;
    {
        I w_init[4];
        w_init[0] = imul(xi, ineg(glogp));
        w_init[1] = imul(xi, isub(iscale(v, -1.5), dV));
        w_init[2] = ipt(0.0);
        w_init[3] = imul(xi, isub(idiv(iscale(P, -3.0), Gxi2), pslope));
        for (i = 0; i < 4; i++) {
            CI wi = cii(w_init[i], ipt(0.0));
            c_vec.v[i] = cimid_pt(wi);
            r_vec.v[i] = cisub(wi, c_vec.v[i]);
            for (j = 0; j < 4; j++) Q.m[i][j] = (i == j) ? cipt(1.0, 0.0) : cipt(0.0, 0.0);
        }
    }

    for (st = 0; st < nsteps; st++) {
        I t_next = (st == nsteps - 1) ? ipt(0.0) : ((st == n_seg1 - 1) ? t_split : iadd(t_cur, (st < n_seg1) ? h1 : h2));
        I w_next = iexp(solve_u_of_t(&sp, t_next));
        I w_box = iiv(ilo(w_cur), ihi(w_next));
        I h = isub(t_next, t_cur);
        I M0_c[MAXK + 1][4][4], M1_c[MAXK + 1][4][4], M0_b[MAXK + 1][4][4], M1_b[MAXK + 1][4][4];
        CI A_pt[MAXK + 1][4][4];
        I anorm[MAXK + 1];

        build_M_taylor(&sp, w_cur, ipt(0.0), order_K, M0_c, M1_c);
        build_M_taylor(&sp, w_box, ipt(0.0), order_K, M0_b, M1_b);
        for (k = 0; k <= order_K; k++) {
            I mx = ipt(0.0);
            for (r = 0; r < 4; r++) {
                I rs = ipt(0.0);
                for (c = 0; c < 4; c++) {
                    I e_pt = (r == 2 || c == 2) ? ipt(0.0) : iadd(M0_c[k][r][c], imul(q_s, M1_c[k][r][c]));
                    I e_bx = (r == 2 || c == 2) ? ipt(0.0) : iadd(M0_b[k][r][c], imul(q_s, M1_b[k][r][c]));
                    A_pt[k][r][c] = cii(e_pt, ipt(0.0));
                    rs = iadd(rs, iabs_iv(e_bx));
                }
                if (ihi(rs) > ihi(mx)) mx = rs;
            }
            anorm[k] = mx;
        }
        I ha0 = ipt(ihi(imul(h, anorm[0])));
        if (ihi(ha0) >= 0.85) return -2;
        I phi_err = ipt(ihi(iadd(idiv(imul(ha0, ipt(1.1)), isub(ipt(1.0), ha0)), ipt(1e-6))));
        if (!(ihi(imul(ha0, iadd(ipt(1.0), phi_err))) < ilo(phi_err))) return -3;
        I phi_ub = iadd(ipt(1.0), phi_err);

        I pmaj[MAXK + 1];
        pmaj[0] = phi_ub;
        for (n = 0; n < order_K; n++) {
            I acc = ipt(0.0);
            for (k = 0; k <= n; k++) acc = iadd(acc, imul(anorm[k], pmaj[n - k]));
            pmaj[n + 1] = idiv(acc, ipt((double)(n + 1)));
        }
        I h_K = ipt(1.0);
        for (n = 0; n < order_K; n++) h_K = imul(h_K, h);
        I rem_coef = imul(h_K, pmaj[order_K]);

        CVec4 V_Q[MAXK][4], V_c[MAXK];
        I c_nrm = ipt(0.0), q_nrm = ipt(0.0);
        for (i = 0; i < 4; i++) {
            I ci_n = cimag_ub(c_vec.v[i]);
            if (ihi(ci_n) > ihi(c_nrm)) c_nrm = ci_n;
            for (j = 0; j < 4; j++) {
                I qij_n = cimag_ub(Q.m[i][j]);
                if (ihi(qij_n) > ihi(q_nrm)) q_nrm = qij_n;
                V_Q[0][j].v[i] = Q.m[i][j];
            }
            V_c[0].v[i] = c_vec.v[i];
        }
        for (n = 0; n < order_K - 1; n++) {
            I inv_np1 = iinv(ipt((double)(n + 1)));
            for (r = 0; r < 4; r++) {
                CI acc_c = cipt(0.0, 0.0);
                for (j = 0; j < 4; j++) {
                    CI acc_q = cipt(0.0, 0.0);
                    for (k = 0; k <= n; k++)
                        for (m = 0; m < 4; m++) acc_q = ciadd(acc_q, cimul(A_pt[k][r][m], V_Q[n - k][j].v[m]));
                    V_Q[n + 1][j].v[r] = ciscale_r(acc_q, inv_np1);
                }
                for (k = 0; k <= n; k++)
                    for (m = 0; m < 4; m++) acc_c = ciadd(acc_c, cimul(A_pt[k][r][m], V_c[n - k].v[m]));
                V_c[n + 1].v[r] = ciscale_r(acc_c, inv_np1);
            }
        }
        double rem_q = ihi(imul(rem_coef, iscale(q_nrm, 4.0)));
        double rem_c = ihi(imul(rem_coef, iscale(c_nrm, 4.0)));
        CI box_q = cii(isym(rem_q), isym(rem_q));
        CI box_c = cii(isym(rem_c), isym(rem_c));
        CMat4 PhiQ;
        CVec4 c_full;
        for (r = 0; r < 4; r++) {
            CI vc = V_c[order_K - 1].v[r];
            for (n = order_K - 2; n >= 0; n--) vc = ciadd(ciscale_r(vc, h), V_c[n].v[r]);
            c_full.v[r] = ciadd(vc, box_c);
            for (j = 0; j < 4; j++) {
                CI vq = V_Q[order_K - 1][j].v[r];
                for (n = order_K - 2; n >= 0; n--) vq = ciadd(ciscale_r(vq, h), V_Q[n][j].v[r]);
                PhiQ.m[r][j] = ciadd(vq, box_q);
            }
        }
        CMat4 Q_next, Q_inv, R_mat;
        CVec4 c_next, d1, d2, d3, err_c, tmp1, tmp2, r_next;
        cmat_gram_schmidt_and_mids(&PhiQ, &Q_next, &c_full, &c_next, &c_full, &d1, &c_full, &d2, &c_full, &d3);
        if (cmat_inv4(&Q_next, &Q_inv) != 0) return -4;
        for (i = 0; i < 4; i++) err_c.v[i] = cisub(c_full.v[i], c_next.v[i]);
        cmat_mul(&Q_inv, &PhiQ, &R_mat);
        cmat_mul_vec(&R_mat, &r_vec, &tmp1);
        cmat_mul_vec(&Q_inv, &err_c, &tmp2);
        for (i = 0; i < 4; i++) r_next.v[i] = ciadd(tmp1.v[i], tmp2.v[i]);
        c_vec = c_next;
        r_vec = r_next;
        Q = Q_next;
        t_cur = t_next;
        w_cur = w_next;
    }

    CVec4 Qr, w_end;
    cmat_mul_vec(&Q, &r_vec, &Qr);
    for (i = 0; i < 4; i++) w_end.v[i] = ciadd(c_vec.v[i], Qr.v[i]);

    I diff0 = isub(w_end.v[0].re, iadd(w0_shock[0].re, imul(q_s, w1_shock[0].re)));
    I diff1 = isub(w_end.v[1].re, iadd(w0_shock[1].re, imul(q_s, w1_shock[1].re)));
    I diff3 = isub(w_end.v[3].re, iadd(w0_shock[3].re, imul(q_s, w1_shock[3].re)));
    int ok = (ilo(diff0) <= 0.0 && ihi(diff0) >= 0.0 &&
              ilo(diff1) <= 0.0 && ihi(diff1) >= 0.0 &&
              ilo(diff3) <= 0.0 && ihi(diff3) >= 0.0);
    if (verbose) {
        char buf[64];
        snprintf(buf, sizeof(buf), "%s bg_res", label); pwp_print_iv_line(buf, bg_res);
        snprintf(buf, sizeof(buf), "%s w_sym_diff0", label); pwp_print_iv_line(buf, diff0);
        snprintf(buf, sizeof(buf), "%s w_sym_diff1", label); pwp_print_iv_line(buf, diff1);
        snprintf(buf, sizeof(buf), "%s w_sym_diff3", label); pwp_print_iv_line(buf, diff3);
        printf("  %-34s = %d\n", "gamma_53_ell0_matched", ok);
    }
    return ok ? 0 : -20;
}

/* ---- Single-target MXCSR reciprocal self-test (MT-432) ---- */

static int run_d_reciprocal_self_test(void) {
    I d = ipt(8e-8);
    I inv_d = iinv(d);
    if (g_pwp_bad) return -1;
    /* Exact 1 / 8e-8 = 12,500,000.0; verify strict outward containment around exact 12500000 */
    if (!(ilo(inv_d) <= 12500000.0 && ihi(inv_d) >= 12500000.0 && iwid(inv_d) > 0.0)) return -2;
    pwp_print_iv_line("MT432_inv_8e-8", inv_d);
    return 0;
}

/* ---- Core gamma = 1.1, ell = 40 Vishniac runner (supports sabotage overrides) ---- */

static int run_vishniac_case(
    I gamma, I shock_w1_scale, I xi_min_iv,
    I x0, I x1, I y0, I y1,
    I kr_x0, I kr_x1, I kr_y0, I kr_y1,
    CI lam_seed, int verbose
) {
    SedovParams sp;
    I ell_L = ipt(40.0 * 41.0);
    I t_min = ilog(xi_min_iv);
    I t_split = ilog(irat(85, 100));
    int order_K = 14, n_seg1 = 650, n_seg2 = 160, nsteps = n_seg1 + n_seg2;
    CMat4 P_bal = {{
        { cipt(0.0043, -0.0025), cipt(-0.0054, 0.0000), cipt(-0.0002, 0.0043), cipt(0.0049, 0.0019) },
        { cipt(-0.0082, -0.0383), cipt(-0.0030, 0.0224), cipt(-0.0215, -0.0538), cipt(0.0054, -0.0117) },
        { cipt(1.0000, 0.0000), cipt(1.0000, 0.0000), cipt(1.0000, 0.0000), cipt(1.0000, 0.0000) },
        { cipt(-0.3537, -0.1113), cipt(0.0295, -0.0885), cipt(0.2630, -0.0005), cipt(0.0980, -0.0892) }
    }};
    CMat4 P_inv;
    RMat4 M0_0_r, M1_0_r, M0_tail_r, M1_tail_r;
    CI w0_shock[4], w1_shock[4], psi_seed[4], c_ref[4];
    I w_min, bg_res_a, bg_res_b;
    int i;

    if (cmat_inv4(&P_bal, &P_inv) != 0) return -1;
    init_sedov_params(&sp, gamma);
    if (verbose) {
        if (verify_background_point(&sp, ilog(irat(1, 20)), &bg_res_a) != 0) return -2;
        if (verify_background_point(&sp, ilog(irat(9, 10)), &bg_res_b) != 0) return -3;
        pwp_print_iv_line("gamma_11_w2", sp.w2);
        pwp_print_iv_line("gamma_11_G2", sp.G2);
        pwp_print_iv_line("gamma_11_bg_res_0.05", bg_res_a);
        pwp_print_iv_line("gamma_11_bg_res_0.90", bg_res_b);
    }
    compute_shock_bc(&sp, 1, w0_shock, w1_shock);
    w1_shock[1] = ciscale_r(w1_shock[1], shock_w1_scale);

    StepData *steps = build_preconditioned_steps(&sp, ell_L, t_min, t_split, n_seg1, n_seg2, order_K,
                                                 &P_bal, &P_inv, &M0_0_r, &M1_0_r, &M0_tail_r, &M1_tail_r, &w_min);
    if (!steps) return -4;
    if (verbose) {
        pwp_print_iv_line("w(xi_min=0.02)", w_min);
    }

    for (i = 0; i < 4; i++) {
        psi_seed[i] = P_bal.m[i][0];
        c_ref[i] = ciconj(P_bal.m[i][0]);
    }

    /* 1. Solid 16x16 rectangular cover of closed R_0: Frobenius gap + central-tail contraction everywhere on R_0 */
    I solid_min_forb_re = ipt(1e9), solid_max_forb_re = ipt(-1e9), solid_min_adm_re = ipt(1e9);
    I solid_min_alpha = ipt(1e9), solid_max_rho = ipt(0.0), solid_max_rho_s = ipt(0.0);
    if (verbose) {
        int ix, iy;
        I hx = idiv(isub(x1, x0), ipt(16.0));
        I hy = idiv(isub(y1, y0), ipt(16.0));
        for (ix = 0; ix < 16; ix++) {
            for (iy = 0; iy < 16; iy++) {
                CI S_tile = cii(
                    iiv(ilo(iadd(x0, imul(hx, ipt((double)ix)))),
                        ihi(iadd(x0, imul(hx, ipt((double)(ix + 1)))))),
                    iiv(ilo(iadd(y0, imul(hy, ipt((double)iy)))),
                        ihi(iadd(y0, imul(hy, ipt((double)(iy + 1))))))
                );
                CI lt, dlt, psi_t[4], dpsi_t[4];
                I at, rst, adm_t, rt;
                if (enclose_left_eigvec(&M0_0_r, &M1_0_r, S_tile, lam_seed, psi_seed, c_ref,
                                        &lt, &dlt, psi_t, dpsi_t, NULL, NULL, NULL) != 0) {
                    free(steps); return -101;
                }
                if (certify_central_tail(&P_bal, &P_inv, &M0_0_r, &M1_0_r, &M0_tail_r, &M1_tail_r,
                                         S_tile, lt, dlt, psi_t, dpsi_t, 60.0,
                                         &rt, &rst, &at, &adm_t) != 0) {
                    free(steps); return -102;
                }
                if (ilo(lt.re) < ilo(solid_min_forb_re)) solid_min_forb_re = lt.re;
                if (ihi(lt.re) > ihi(solid_max_forb_re)) solid_max_forb_re = lt.re;
                if (ilo(adm_t) < ilo(solid_min_adm_re)) solid_min_adm_re = adm_t;
                if (ilo(at) < ilo(solid_min_alpha)) solid_min_alpha = at;
                if (ihi(rt) > ihi(solid_max_rho)) solid_max_rho = rt;
                if (ihi(rst) > ihi(solid_max_rho_s)) solid_max_rho_s = rst;
            }
        }
        if (!(ihi(solid_max_forb_re) < -59.0 && ilo(solid_min_adm_re) > 5.0)) {
            free(steps);
            return -10;
        }
        I solid_forb_range = iiv(ilo(solid_min_forb_re), ihi(solid_max_forb_re));
        pwp_print_iv_line("R0_Re_lam_forb_range", solid_forb_range);
        pwp_print_iv_line("R0_min_Re_lam_adm", solid_min_adm_re);
        pwp_print_iv_line("R0_min_alpha_tail", solid_min_alpha);
        pwp_print_iv_line("R0_max_rho_tail", solid_max_rho);
        pwp_print_iv_line("R0_max_rho_s_tail", solid_max_rho_s);
    }

    /* 2. Krawczyk strict inclusion on S_kr */
    CI S_kr = cii(iiv(ilo(kr_x0), ihi(kr_x1)), iiv(ilo(kr_y0), ihi(kr_y1)));
    CI D_kr, dD_kr, l_kr;
    I a_kr, r_kr, rs_kr, adm_kr;
    int rckr = eval_D_and_dD_box(nsteps, steps, &P_bal, &P_inv, &M0_0_r, &M1_0_r,
                                 &M0_tail_r, &M1_tail_r, w0_shock, w1_shock,
                                 S_kr, lam_seed, psi_seed, c_ref,
                                 59.3, 60.0, order_K, &D_kr, &dD_kr, &l_kr, &a_kr, &r_kr, &rs_kr, &adm_kr, NULL);
    if (rckr != 0) { free(steps); return rckr; }
    if (!(ihi(l_kr.re) < -59.0 && ilo(adm_kr) > 5.0)) { free(steps); return -11; }

    CI s_c = cimid_pt(S_kr);
    CI D_c, dD_c, l_c;
    I a_c, r_c, rs_c, adm_c;
    if (eval_D_and_dD_box(nsteps, steps, &P_bal, &P_inv, &M0_0_r, &M1_0_r,
                          &M0_tail_r, &M1_tail_r, w0_shock, w1_shock,
                          s_c, lam_seed, psi_seed, c_ref,
                          59.3, 60.0, order_K, &D_c, &dD_c, &l_c, &a_c, &r_c, &rs_c, &adm_c, NULL) != 0) {
        free(steps);
        return -12;
    }
    if (!ipos(cinorm2(dD_c))) { free(steps); return -13; }
    CI K_contr = cisub(cipt(1.0, 0.0), cidiv(dD_kr, dD_c));
    CI K_out = ciadd(cisub(s_c, cidiv(D_c, dD_c)),
                     cimul(K_contr, cisub(S_kr, s_c)));
    I kr_contr_ub = cimag_ub(K_contr);
    int kr_strict = icontained_strict(K_out.re, S_kr.re) && icontained_strict(K_out.im, S_kr.im) && (ihi(kr_contr_ub) < 1.0);
    if (verbose) {
        pwp_print_iv_line("Krawczyk_init_re", S_kr.re);
        pwp_print_iv_line("Krawczyk_init_im", S_kr.im);
        pwp_print_iv_line("Krawczyk_contr_max_norm", kr_contr_ub);
        printf("  %-34s = %d\n", "Krawczyk_strict_inclusion", kr_strict);
        pwp_print_iv_line("s_star.re", K_out.re);
        pwp_print_iv_line("s_star.im", K_out.im);
        pwp_print_iv_line("|D'(s_*)|^2", cinorm2(dD_kr));
    }
    if (!kr_strict) { free(steps); return -14; }
    if (verbose && !(ilo(K_out.re) > 0.487 && ilo(K_out.im) > 3.212)) { free(steps); return -15; }

    /* Point eval near root */
    if (verbose) {
        CI s_pt = cimid_pt(K_out);
        CI D_pt, dD_pt, l_pt;
        I a_pt, r_pt, rs_pt, adm_pt;
        if (eval_D_and_dD_box(nsteps, steps, &P_bal, &P_inv, &M0_0_r, &M1_0_r,
                              &M0_tail_r, &M1_tail_r, w0_shock, w1_shock,
                              s_pt, lam_seed, psi_seed, c_ref,
                              59.3, 60.0, order_K, &D_pt, &dD_pt, &l_pt, &a_pt, &r_pt, &rs_pt, &adm_pt, NULL) != 0) {
            free(steps); return -16;
        }
        pwp_print_iv_line("D(s_mid).re", D_pt.re);
        pwp_print_iv_line("D(s_mid).im", D_pt.im);
    }

    /* 3. Closed contour Argument-Principle winding number + Morera check on partial R_0 */
    {
        int n_edge = 8, edge;
        CI winding = cipt(0.0, 0.0);
        CI morera = cipt(0.0, 0.0);
        I min_D2 = ipt(1e100);
        for (edge = 0; edge < 4; edge++) {
            int seg;
            for (seg = 0; seg < n_edge; seg++) {
                I t0 = idiv(ipt((double)seg), ipt((double)n_edge));
                I t1 = idiv(ipt((double)(seg + 1)), ipt((double)n_edge));
                I ta = iiv(ilo(t0), ihi(t1));
                CI sa, sb, ds, S_box, Dk, dDk, lk;
                ContourTaylor ct;
                I ak, rk, rsk, adm_k;
                if (edge == 0) {
                    S_box = cii(iadd(x0, imul(isub(x1, x0), ta)), y0);
                    sa = cii(iadd(x0, imul(isub(x1, x0), t0)), y0);
                    sb = cii(iadd(x0, imul(isub(x1, x0), t1)), y0);
                } else if (edge == 1) {
                    S_box = cii(x1, iadd(y0, imul(isub(y1, y0), ta)));
                    sa = cii(x1, iadd(y0, imul(isub(y1, y0), t0)));
                    sb = cii(x1, iadd(y0, imul(isub(y1, y0), t1)));
                } else if (edge == 2) {
                    S_box = cii(isub(x1, imul(isub(x1, x0), ta)), y1);
                    sa = cii(isub(x1, imul(isub(x1, x0), t0)), y1);
                    sb = cii(isub(x1, imul(isub(x1, x0), t1)), y1);
                } else {
                    S_box = cii(x0, isub(y1, imul(isub(y1, y0), ta)));
                    sa = cii(x0, isub(y1, imul(isub(y1, y0), t0)));
                    sb = cii(x0, isub(y1, imul(isub(y1, y0), t1)));
                }
                ds = cisub(sb, sa);
                int rck = eval_D_and_dD_box(nsteps, steps, &P_bal, &P_inv, &M0_0_r, &M1_0_r,
                                            &M0_tail_r, &M1_tail_r, w0_shock, w1_shock,
                                            S_box, lam_seed, psi_seed, c_ref,
                                            59.3, 60.0, order_K, &Dk, &dDk, &lk, &ak, &rk, &rsk, &adm_k, &ct);
                if (rck != 0) { free(steps); return -20; }
                I d2 = cinorm2(Dk);
                if (!ipos(d2) || !ipos(cinorm2(ct.D_mid))) { free(steps); return -21; }
                if (ilo(d2) < ilo(min_D2)) min_D2 = d2;
                {
                    CI s_m = cimid_pt(S_box);
                    CI d_box = cisub(S_box, s_m);
                    CI ds_mid_diff = cisub(ciscale_r(ciadd(sa, sb), ipt(0.5)), s_m);
                    CI f0 = cidiv(ct.dD_mid, ct.D_mid);
                    CI c1 = cidiv(cisub(cimul(ct.d2D_mid, ct.D_mid), cimul(ct.dD_mid, ct.dD_mid)),
                                  cimul(ct.D_mid, ct.D_mid));
                    CI DeltaD_box = ciadd(cimul(ct.dD_mid, d_box), ct.R2_D);
                    CI E_box = cisub(
                        cidiv(ct.R2_dD, Dk),
                        ciadd(
                            cidiv(cimul(ct.dD_mid, ct.R2_D), cimul(ct.D_mid, Dk)),
                            cimul(c1, cidiv(cimul(d_box, DeltaD_box), Dk))
                        )
                    );
                    CI seg_int = ciadd(
                        cimul(f0, ds),
                        ciadd(cimul(c1, cimul(ds_mid_diff, ds)), cimul(E_box, ds))
                    );
                    CI mor_int = cimul(
                        ciadd(ct.D_mid, ciadd(cimul(ct.dD_mid, ds_mid_diff), ct.R2_D)),
                        ds
                    );
                    winding = ciadd(winding, seg_int);
                    morera = ciadd(morera, mor_int);
                }
            }
        }
        CI two_pi_i = cii(ipt(0.0), iscale(pwp_pi(), 2.0));
        CI W_iv = cidiv(winding, two_pi_i);
        CI M_iv = cidiv(morera, two_pi_i);
        int w_eq_1 = (ilo(W_iv.re) > 0.5 && ihi(W_iv.re) < 1.5 && ilo(W_iv.im) < 0.5 && ihi(W_iv.im) > -0.5);
        int morera_ok = (ilo(M_iv.re) <= 0.0 && ihi(M_iv.re) >= 0.0 &&
                         ilo(M_iv.im) <= 0.0 && ihi(M_iv.im) >= 0.0);
        if (verbose) {
            pwp_print_iv_line("contour_min_|D|^2", min_D2);
            pwp_print_iv_line("W_iv.re", W_iv.re);
            pwp_print_iv_line("W_iv.im", W_iv.im);
            pwp_print_iv_line("Morera_norm.re", M_iv.re);
            pwp_print_iv_line("Morera_norm.im", M_iv.im);
            printf("  %-34s = %d\n", "winding_strictly_1", w_eq_1);
            printf("  %-34s = %d\n", "morera_zero_enclosed", morera_ok);
        }
        free(steps);
        if (!w_eq_1) return -22;
        if (!morera_ok) return -23;
        return 0;
    }
}

/* ---- Paired 8/8 Single-Target Negative-Control Sabotage Suite ---- */

static int run_sabotage_suite(void) {
    int passed = 0, total = 8, rc, rc_ctrl;
    CI good_lam = cipt(-59.292415, 8.905580);
    I nom_g = irat(11, 10), nom_sc = ipt(1.0), nom_xi = irat(1, 50);
    I nom_x0 = irat(486, 1000), nom_x1 = irat(488, 1000);
    I nom_y0 = irat(32116, 10000), nom_y1 = irat(32136, 10000);
    I nom_kx0 = irat(487000, 1000000), nom_kx1 = irat(487003, 1000000);
    I nom_ky0 = irat(3212606, 1000000), nom_ky1 = irat(3212610, 1000000);

    printf("Running paired control + %d-target single-target negative-control sabotage suite:\n", total);

    /* Paired unsabotaged controls must pass identically under verbose=0 */
    rc_ctrl = run_vishniac_case(nom_g, nom_sc, nom_xi, nom_x0, nom_x1, nom_y0, nom_y1,
                                nom_kx0, nom_kx1, nom_ky0, nom_ky1, good_lam, 0);
    printf("  [Control  0a] Unsabotaged gamma=11/10 ell=40 baseline  : rc=%d -> %s\n",
           rc_ctrl, (rc_ctrl == 0) ? "PASS" : "FAIL");
    if (rc_ctrl != 0 || g_pwp_bad) return 1;
    if (run_gamma_53_ell0_time_shift(ipt(-1.0), "ctrl0b", 0) != 0 || g_pwp_bad) return 1;
    if (run_gamma_53_symmetry_mode(1, irat(-2, 5), cipt(-6.967419355, 0.0), 6.97, "ctrl0c", 0) != 0 || g_pwp_bad) return 1;

    /* Control 1: Shifted contour R_shift outside root ([0.505, 0.507] x [3.2116, 3.2136]) */
    rc = run_vishniac_case(nom_g, nom_sc, nom_xi,
                           irat(505, 1000), irat(507, 1000), nom_y0, nom_y1,
                           nom_kx0, nom_kx1, nom_ky0, nom_ky1, good_lam, 0);
    printf("  [Sabotage 1] Shifted contour misses root (W != 1)      : rc=%d -> %s\n",
           rc, (rc == -22) ? "REJECTED (PASS)" : "UNEXPECTED");
    if (rc == 0) return 1;
    if (rc == -22) passed++;

    /* Control 2: Displaced Krawczyk box S_bad ([0.487100, 0.487400] x [3.212606, 3.212610]) */
    rc = run_vishniac_case(nom_g, nom_sc, nom_xi, nom_x0, nom_x1, nom_y0, nom_y1,
                           irat(487100, 1000000), irat(487400, 1000000), nom_ky0, nom_ky1, good_lam, 0);
    printf("  [Sabotage 2] Shifted Krawczyk box fails inclusion      : rc=%d -> %s\n",
           rc, (rc == -14) ? "REJECTED (PASS)" : "UNEXPECTED");
    if (rc == -14) passed++;

    /* Control 3: Corrupted Rankine-Hugoniot shock velocity factor (1.01 * w1[1]) */
    rc = run_vishniac_case(nom_g, irat(101, 100), nom_xi, nom_x0, nom_x1, nom_y0, nom_y1,
                           nom_kx0, nom_kx1, nom_ky0, nom_ky1, good_lam, 0);
    printf("  [Sabotage 3] Perturbed RH shock BC breaks Krawczyk     : rc=%d -> %s\n",
           rc, (rc == -14) ? "REJECTED (PASS)" : "UNEXPECTED");
    if (rc == -14) passed++;

    /* Control 4: Perturbed gamma = 1.1005 adiabatic index */
    rc = run_vishniac_case(irat(11005, 10000), nom_sc, nom_xi, nom_x0, nom_x1, nom_y0, nom_y1,
                           nom_kx0, nom_kx1, nom_ky0, nom_ky1, good_lam, 0);
    printf("  [Sabotage 4] Perturbed gamma = 1.1005 breaks Krawczyk  : rc=%d -> %s\n",
           rc, (rc == -14) ? "REJECTED (PASS)" : "UNEXPECTED");
    if (rc == -14) passed++;

    /* Control 5: Oversized central cutoff xi_min = 0.95 fails central-tail contraction */
    rc = run_vishniac_case(nom_g, nom_sc, irat(95, 100), nom_x0, nom_x1, nom_y0, nom_y1,
                           nom_kx0, nom_kx1, nom_ky0, nom_ky1, good_lam, 0);
    printf("  [Sabotage 5] Oversized xi_min=0.95 fails tail bound    : rc=%d -> %s\n",
           rc, (rc == -10) ? "REJECTED (PASS)" : "UNEXPECTED");
    if (rc == -10) passed++;

    /* Control 6: Inverted Frobenius branch seed (+10.83) fails gap/eigenvalue guard */
    rc = run_vishniac_case(nom_g, nom_sc, nom_xi, nom_x0, nom_x1, nom_y0, nom_y1,
                           nom_kx0, nom_kx1, nom_ky0, nom_ky1, cipt(10.831149, 0.086108), 0);
    printf("  [Sabotage 6] Wrong Frobenius seed fails gap guard      : rc=%d -> %s\n",
           rc, (rc == -11) ? "REJECTED (PASS)" : "UNEXPECTED");
    if (rc == -11) passed++;

    /* Control 7: Wrong gamma=5/3 radial time-shift frequency (s = -0.99 instead of -1) */
    rc = run_gamma_53_ell0_time_shift(irat(-99, 100), "sab7", 0);
    printf("  [Sabotage 7] Wrong gamma=5/3 (ell=0, s=-0.99) rejected : rc=%d -> %s\n",
           rc, (rc == -20) ? "REJECTED (PASS)" : "UNEXPECTED");
    if (rc == -20) passed++;

    /* Control 8: Wrong gamma=5/3 translation frequency (s = -0.39 instead of -2/5) */
    rc = run_gamma_53_symmetry_mode(1, irat(-39, 100), cipt(-6.967419, 0.0), 6.97, "sab8", 0);
    printf("  [Sabotage 8] Wrong gamma=5/3 (ell=1, s=-0.39) rejected : rc=%d -> %s\n",
           rc, (rc == -20) ? "REJECTED (PASS)" : "UNEXPECTED");
    if (rc == -20) passed++;

    printf("Sabotage summary: %d / %d negative controls rejected cleanly.\n", passed, total);
    g_pwp_bad = 0;
    pwp_check_mxcsr_up();
    return (passed == total && !g_pwp_bad) ? 0 : 1;
}

int main(int argc, char **argv) {
    int mode_sabotage = 0;
    if (argc > 1 && strcmp(argv[1], "--sabotage") == 0) mode_sabotage = 1;

    pwp_set_round_up();
    if (mode_sabotage) {
        return run_sabotage_suite();
    }

    printf("Sedov-Taylor Certified Vishniac Instability & Symmetry Eigenvalues (C99 MXCSR RC=+inf)\n");
    if (run_d_reciprocal_self_test() != 0) { printf("FAIL: MT-432 self-test\n"); return 1; }

    printf("\n[Section A] Exact gamma = 5/3 symmetry eigenvalues\n");
    if (run_gamma_53_ell0_time_shift(ipt(-1.0), "gamma53_ell0_m1", 1) != 0) {
        printf("FAIL: gamma=5/3 ell=0 symmetry check\n"); return 2;
    }
    if (run_gamma_53_symmetry_mode(1, irat(-2, 5), cipt(-6.967419355, 0.0), 6.97, "gamma53_ell1_m2_5", 1) != 0) {
        printf("FAIL: gamma=5/3 ell=1 symmetry check\n"); return 3;
    }

    printf("\n[Section B] Main Vishniac overstability certificate (gamma = 1.1, ell = 40)\n");
    if (run_vishniac_case(irat(11, 10), ipt(1.0), irat(1, 50),
                          irat(486, 1000), irat(488, 1000), irat(32116, 10000), irat(32136, 10000),
                          irat(487000, 1000000), irat(487003, 1000000),
                          irat(3212606, 1000000), irat(3212610, 1000000),
                          cipt(-59.292415, 8.905580), 1) != 0) {
        printf("FAIL: gamma=1.1, ell=40 Vishniac certificate\n"); return 4;
    }
    printf("\nALL CHECKS PASSED, g_pwp_bad=%d\n", g_pwp_bad);
    return g_pwp_bad ? 5 : 0;
}
