/* sedov_interval.h
 *
 * Standalone zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * real and complex interval arithmetic header for the 3D Sedov-Taylor blast
 * wave Vishniac instability and symmetry eigenvalue certificate.
 *
 * All interval arithmetic runs with x86-64 SSE MXCSR rounding mode RC = +inf,
 * FTZ = 0, DAZ = 0. Under RC = +inf, an interval I { n, h } represents [-n, h].
 * Zero <math.h>, zero libm, zero FMA, zero hwsqrt, zero x87 instructions.
 */
#ifndef SEDOV_INTERVAL_H
#define SEDOV_INTERVAL_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static inline uint32_t pwp_get_mxcsr(void) {
    uint32_t m = 0u;
    __asm__ volatile ("stmxcsr %0" : "=m"(m) : : "memory");
    return m;
}

static inline void pwp_set_mxcsr(uint32_t m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m) : "memory");
}

static int g_pwp_bad = 0;

static __attribute__((noinline)) void pwp_check_mxcsr_up(void) {
    uint32_t m = pwp_get_mxcsr();
    /* Require RC == +inf (0x4000), FTZ (0x8000) == 0, DAZ (0x0040) == 0 */
    if (((m & 0x6000u) != 0x4000u) || ((m & 0x8040u) != 0u)) {
        g_pwp_bad = 1;
    }
}

static __attribute__((noinline)) void pwp_set_round_up(void) {
    uint32_t m = pwp_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u)) | 0x4000u;
    pwp_set_mxcsr(m);
    pwp_check_mxcsr_up();
}

static __attribute__((noinline)) void pwp_set_round_near(void) {
    uint32_t m = pwp_get_mxcsr();
    m = (m & ~(0x6000u | 0x8000u | 0x0040u));
    pwp_set_mxcsr(m);
}

/* ==================== Directed-Rounding Real Interval Arithmetic ==================== */
/* Under RC = +inf, I { n, h } represents [-n, h]. */

typedef struct { double n, h; } I;

static inline double pwp_dmax(double a, double b) { return a > b ? a : b; }
static inline double pwp_dmin(double a, double b) { return a < b ? a : b; }
static inline double pwp_dabs(double a) { return a < 0.0 ? -a : a; }

static inline I ipt(double x) {
    I r;
    r.n = -x;
    r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_pwp_bad = 1;
    return r;
}

static inline I iiv(double a, double b) {
    I r;
    r.n = -a;
    r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline double ilo(I a) { return -a.n; }
static inline double ihi(I a) { return a.h; }
static inline double imag(I a) { return pwp_dmax(pwp_dabs(a.n), pwp_dabs(a.h)); }
static inline double iwid(I a) { return a.h + a.n; }

static __attribute__((noinline)) double imid(I a) {
    double m;
    pwp_set_round_near();
    m = 0.5 * (a.h - a.n);
    pwp_set_round_up();
    return m;
}

static inline I iadd(I a, I b) {
    I r;
    r.n = a.n + b.n;
    r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static inline I isub(I a, I b) { return iadd(a, ineg(b)); }

static inline I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = pwp_dmax(pwp_dmax(an * bn, ah * bh), pwp_dmax((-an) * bh, ah * (-bn)));
    r.n = pwp_dmax(pwp_dmax(an * (-bn), (-ah) * bh), pwp_dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline I isq(I a) {
    I r;
    double l = -a.n, h = a.h;
    double m = pwp_dmax(pwp_dabs(l), pwp_dabs(h));
    double s = pwp_dmin(pwp_dabs(l), pwp_dabs(h));
    r.h = m * m;
    r.n = (l <= 0.0 && h >= 0.0) ? 0.0 : ((-s) * s);
    if (!(r.h <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline I iinv(I a) {
    I r;
    if (!(-a.n > 0.0 || a.h < 0.0)) {
        g_pwp_bad = 1;
        r.n = r.h = 1e300;
        return r;
    }
    r.h = 1.0 / (-a.n);
    r.n = (-1.0) / a.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_pwp_bad = 1;
    return r;
}

static inline I idiv(I a, I b) { return imul(a, iinv(b)); }
static inline I irat(int64_t p, int64_t q) { return idiv(ipt((double)p), ipt((double)q)); }
static inline I iscale(I a, double c) { return imul(a, ipt(c)); }
static inline I ihull(I a, I b) { I r; r.n = pwp_dmax(a.n, b.n); r.h = pwp_dmax(a.h, b.h); return r; }
static inline I isym(double r) { return iiv(-r, r); }
static inline int ipos(I a) { return (-a.n) > 0.0; }
static inline int ineg_s(I a) { return a.h < 0.0; }
static inline int icontained_strict(I inner, I outer) {
    return (ilo(outer) < ilo(inner)) && (ihi(inner) < ihi(outer));
}

static inline I iabs_iv(I a) {
    double l = -a.n, h = a.h;
    if (l >= 0.0) return a;
    if (h <= 0.0) return ineg(a);
    return iiv(0.0, pwp_dmax(-l, h));
}

/* ==================== Exact Outward-Rounded Constants ==================== */

static inline I pwp_pi(void) {
    return iiv(0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1);
}

static inline I pwp_half_pi(void) {
    return iiv(0x1.921fb54442d18p+0, 0x1.921fb54442d19p+0);
}

static inline I pwp_ln2(void) {
    return iiv(0x1.62e42fefa39efp-1, 0x1.62e42fefa39f0p-1);
}

/* ==================== Software sqrt (Zero hwsqrt, Zero libm) ==================== */

static __attribute__((noinline)) double pwp_nsqrt_guess(double x) {
    double y;
    int k;
    pwp_set_round_near();
    if (!(x > 0.0)) { pwp_set_round_up(); return 0.0; }
    y = x > 1.0 ? x : 1.0;
    for (k = 0; k < 80; k++) {
        double z = 0.5 * (y + x / y);
        if (pwp_dabs(z - y) <= 1e-15 * z) { y = z; break; }
        y = z;
    }
    pwp_set_round_up();
    return y;
}

static I isqrt(I a) {
    I r;
    double xlo = -a.n, xhi = a.h, y, e;
    if (!(xlo >= 0.0 && xhi < 1e300)) { g_pwp_bad = 1; return ipt(0.0); }
    if (xhi == 0.0) return ipt(0.0);
    y = pwp_nsqrt_guess(xhi);
    if (y <= 0.0) y = 1e-150;
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        double s = -((-y) * y);
        if (s >= xhi) break;
        y = y + e;
        e = e * 2.0;
    }
    r.h = y;
    if (xlo == 0.0) { r.n = 0.0; return r; }
    y = pwp_nsqrt_guess(xlo);
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        if (y <= 0.0) { y = 0.0; break; }
        if (y * y <= xlo) break;
        y = -((-y) + e);
        e = e * 2.0;
    }
    r.n = -y;
    return r;
}

/* ==================== Rigorous exp(I) and log(I) (Zero libm) ==================== */

static __attribute__((noinline)) int pwp_round_near_int(double x) {
    int k;
    pwp_set_round_near();
    if (x >= 0.0) k = (int)(x + 0.5);
    else k = -(int)(-x + 0.5);
    pwp_set_round_up();
    return k;
}

static double pwp_pow2_mul(double x, int k) {
    /* Exact scaling by 2^k for positive normal x when result is normal. */
    uint64_t bits = 0u;
    int exp_bits, new_exp;
    if (x == 0.0) return 0.0;
    memcpy(&bits, &x, sizeof(bits));
    exp_bits = (int)((bits >> 52) & 0x7ffu);
    if (exp_bits == 0 || exp_bits == 0x7ff) {
        g_pwp_bad = 1;
        return x;
    }
    new_exp = exp_bits + k;
    if (new_exp <= 0 || new_exp >= 0x7ff) {
        g_pwp_bad = 1;
        return x;
    }
    bits = (bits & ~(0x7ffULL << 52)) | ((uint64_t)new_exp << 52);
    memcpy(&x, &bits, sizeof(bits));
    return x;
}

static double pwp_exp_scalar(double x, int want_ceil) {
    int k, n;
    I r, term, sum;
    double rm, rem, val;
    if (x == 0.0) return 1.0;
    if (x > 690.0 || x < -690.0) {
        g_pwp_bad = 1;
        return 1.0;
    }
    k = pwp_round_near_int(x * 1.4426950408889634074); /* x / ln(2) */
    r = isub(ipt(x), iscale(pwp_ln2(), (double)k));
    rm = imag(r);
    if (rm > 0.5) {
        g_pwp_bad = 1;
        return 1.0;
    }
    term = ipt(1.0);
    sum = ipt(1.0);
    for (n = 1; n <= 18; n++) {
        term = idiv(imul(term, r), ipt((double)n));
        sum = iadd(sum, term);
    }
    /* Remainder <= |term_18| * rm / 19 * (1 / (1 - rm / 20)) <= |term_18| * rm / 18 */
    rem = imag(term) * rm / 18.0;
    sum = iadd(sum, isym(rem));
    val = want_ceil ? ihi(sum) : ilo(sum);
    if (!(val > 0.0)) {
        g_pwp_bad = 1;
        return 1.0;
    }
    return pwp_pow2_mul(val, k);
}

static I iexp(I a) {
    return iiv(pwp_exp_scalar(ilo(a), 0), pwp_exp_scalar(ihi(a), 1));
}

static double pwp_log_scalar(double x, int want_ceil) {
    uint64_t bits = 0u, mant;
    int exp_bits, k, j;
    double m, um, rem;
    I u, u2, powu, sum, lnx;
    if (!(x > 0.0 && x < 1e300)) {
        g_pwp_bad = 1;
        return 0.0;
    }
    if (x == 1.0) return 0.0;
    memcpy(&bits, &x, sizeof(bits));
    exp_bits = (int)((bits >> 52) & 0x7ffu);
    if (exp_bits == 0 || exp_bits == 0x7ff) {
        g_pwp_bad = 1;
        return 0.0;
    }
    k = exp_bits - 1023;
    mant = bits & ((1ULL << 52) - 1ULL);
    bits = (1023ULL << 52) | mant;
    memcpy(&m, &bits, sizeof(bits));
    if (m > 1.414213562373095) {
        bits = (1022ULL << 52) | mant;
        memcpy(&m, &bits, sizeof(bits));
        k += 1;
    }
    /* m in [0.7071, 1.4143], u = (m - 1)/(m + 1) has |u| <= 0.172 */
    u = idiv(isub(ipt(m), ipt(1.0)), iadd(ipt(m), ipt(1.0)));
    u2 = isq(u);
    powu = u;
    sum = u;
    for (j = 1; j <= 10; j++) {
        powu = imul(powu, u2);
        sum = iadd(sum, idiv(powu, ipt((double)(2 * j + 1))));
    }
    /* Remainder <= 2 * |u|^23 / (23 * (1 - |u|^2)) < 2 * |powu| * |u|^2 / 20 */
    um = imag(u);
    rem = 2.0 * imag(powu) * (um * um) / 20.0;
    lnx = iadd(iscale(pwp_ln2(), (double)k), iadd(iscale(sum, 2.0), isym(rem)));
    return want_ceil ? ihi(lnx) : ilo(lnx);
}

static I ilog(I a) {
    if (!(ilo(a) > 0.0)) {
        g_pwp_bad = 1;
        return ipt(0.0);
    }
    return iiv(pwp_log_scalar(ilo(a), 0), pwp_log_scalar(ihi(a), 1));
}

/* ==================== Rigorous sin(I), cos(I) ==================== */

static void isincos_red(I r, I *s_out, I *c_out) {
    I r2 = isq(r);
    I sp = r, cp = ipt(1.0);
    I ssum = r, csum = ipt(1.0);
    int k;
    for (k = 1; k <= 8; k++) {
        cp = idiv(ineg(imul(cp, r2)), ipt((double)(2 * k - 1) * (double)(2 * k)));
        csum = iadd(csum, cp);
        sp = idiv(ineg(imul(sp, r2)), ipt((double)(2 * k) * (double)(2 * k + 1)));
        ssum = iadd(ssum, sp);
    }
    {
        double rm = imag(r);
        double crem = imag(cp) * (rm * rm) / (17.0 * 18.0);
        double srem = imag(sp) * (rm * rm) / (18.0 * 19.0);
        csum = iadd(csum, isym(crem));
        ssum = iadd(ssum, isym(srem));
    }
    *c_out = iiv(pwp_dmax(-1.0, ilo(csum)), pwp_dmin(1.0, ihi(csum)));
    *s_out = iiv(pwp_dmax(-1.0, ilo(ssum)), pwp_dmin(1.0, ihi(ssum)));
}

static inline void isincos(I a, I *s_out, I *c_out) {
    double m;
    int q, mod4;
    I half_pi, r, sr, cr;
    if (iwid(a) > 1.0) {
        *s_out = iiv(-1.0, 1.0);
        *c_out = iiv(-1.0, 1.0);
        return;
    }
    m = imid(a);
    if (m > 1e8 || m < -1e8) {
        *s_out = iiv(-1.0, 1.0);
        *c_out = iiv(-1.0, 1.0);
        return;
    }
    q = pwp_round_near_int(m * 0.636619772367581343);
    half_pi = pwp_half_pi();
    r = isub(a, iscale(half_pi, (double)q));
    if (imag(r) > 1.0) {
        *s_out = iiv(-1.0, 1.0);
        *c_out = iiv(-1.0, 1.0);
        return;
    }
    isincos_red(r, &sr, &cr);
    mod4 = ((q % 4) + 4) % 4;
    if (mod4 == 0)      { *s_out = sr;        *c_out = cr; }
    else if (mod4 == 1) { *s_out = cr;        *c_out = ineg(sr); }
    else if (mod4 == 2) { *s_out = ineg(sr);  *c_out = ineg(cr); }
    else                { *s_out = ineg(cr);  *c_out = sr; }
}

/* ==================== Rigorous Complex Interval Arithmetic ==================== */

typedef struct { I re, im; } CI;

static inline CI cipt(double re, double im) {
    CI z;
    z.re = ipt(re);
    z.im = ipt(im);
    return z;
}

static inline CI cii(I re, I im) {
    CI z;
    z.re = re;
    z.im = im;
    return z;
}

static inline CI cineg(CI a) { return cii(ineg(a.re), ineg(a.im)); }
static inline CI ciconj(CI a) { return cii(a.re, ineg(a.im)); }
static inline CI ciadd(CI a, CI b) { return cii(iadd(a.re, b.re), iadd(a.im, b.im)); }
static inline CI cisub(CI a, CI b) { return cii(isub(a.re, b.re), isub(a.im, b.im)); }

static inline CI cimul(CI a, CI b) {
    return cii(
        isub(imul(a.re, b.re), imul(a.im, b.im)),
        iadd(imul(a.re, b.im), imul(a.im, b.re))
    );
}

static inline CI ciscale_r(CI a, I s) {
    return cii(imul(a.re, s), imul(a.im, s));
}

static inline I cinorm2(CI a) {
    return iadd(isq(a.re), isq(a.im));
}

static inline I cimag_ub(CI a) {
    return isqrt(cinorm2(a));
}

static inline CI cidiv(CI a, CI b) {
    I d = cinorm2(b);
    if (!ipos(d)) {
        g_pwp_bad = 1;
        return cipt(0.0, 0.0);
    }
    return ciscale_r(cimul(a, ciconj(b)), iinv(d));
}

static inline CI cimid_pt(CI a) {
    return cipt(imid(a.re), imid(a.im));
}

static inline CI cihull(CI a, CI b) {
    return cii(ihull(a.re, b.re), ihull(a.im, b.im));
}

static inline double cimag_norm(CI a) {
    double ar = imag(a.re), ai = imag(a.im);
    return pwp_dmax(ar, ai);
}

/* ==================== Exact Outward Binary64-to-Decimal ==================== */

static void pwp_big_mul_u32(uint32_t *d, int *n, uint32_t mul) {
    uint64_t carry = 0u;
    int i;
    for (i = 0; i < *n; i++) {
        uint64_t v = (uint64_t)d[i] * (uint64_t)mul + carry;
        d[i] = (uint32_t)(v % 1000000000ULL);
        carry = v / 1000000000ULL;
    }
    while (carry > 0u) {
        d[(*n)++] = (uint32_t)(carry % 1000000000ULL);
        carry /= 1000000000ULL;
    }
}

static void pwp_format_outward_dec(double x, int want_ceil, char *buf, size_t cap) {
    uint64_t bits = 0u, exp_bits, mant;
    uint32_t d[140];
    char digs[1300];
    char sig_digs[20];
    int neg, e, nlimbs, shift10, ndigs, dec_exp, mag_ceil, has_rem, len, i, pos;
    const int SIG = 17;

    if (cap < 32u) return;
    if (x == 0.0) {
        snprintf(buf, cap, "0");
        return;
    }
    memcpy(&bits, &x, sizeof(bits));
    neg = (int)(bits >> 63);
    exp_bits = (bits >> 52) & 0x7ffu;
    mant = bits & ((1ULL << 52) - 1ULL);
    if (exp_bits == 0x7ffu) {
        g_pwp_bad = 1;
        snprintf(buf, cap, "INVALID");
        return;
    }
    if (exp_bits == 0u) {
        e = 1 - 1023 - 52;
    } else {
        mant |= (1ULL << 52);
        e = (int)exp_bits - 1023 - 52;
    }

    mag_ceil = neg ? !want_ceil : want_ceil;

    d[0] = (uint32_t)(mant % 1000000000ULL);
    d[1] = (uint32_t)(mant / 1000000000ULL);
    nlimbs = (d[1] > 0u) ? 2 : 1;

    if (e >= 0) {
        int rem = e;
        while (rem >= 30) { pwp_big_mul_u32(d, &nlimbs, 1073741824u); rem -= 30; }
        if (rem > 0) pwp_big_mul_u32(d, &nlimbs, 1u << rem);
        shift10 = 0;
    } else {
        int rem = -e;
        while (rem >= 13) { pwp_big_mul_u32(d, &nlimbs, 1220703125u); rem -= 13; }
        while (rem > 0) { pwp_big_mul_u32(d, &nlimbs, 5u); rem--; }
        shift10 = e;
    }

    ndigs = 0;
    {
        char top[16];
        int k = snprintf(top, sizeof(top), "%u", d[nlimbs - 1]);
        for (i = 0; i < k; i++) digs[ndigs++] = top[i];
        for (i = nlimbs - 2; i >= 0; i--) {
            uint32_t v = d[i];
            int j;
            for (j = 8; j >= 0; j--) {
                digs[ndigs + j] = (char)('0' + (v % 10u));
                v /= 10u;
            }
            ndigs += 9;
        }
    }
    digs[ndigs] = '\0';
    dec_exp = ndigs - 1 + shift10;

    for (i = 0; i < SIG; i++) {
        sig_digs[i] = (i < ndigs) ? digs[i] : '0';
    }
    sig_digs[SIG] = '\0';

    has_rem = 0;
    for (i = SIG; i < ndigs; i++) {
        if (digs[i] != '0') { has_rem = 1; break; }
    }

    if (mag_ceil && has_rem) {
        int carry = 1;
        for (i = SIG - 1; i >= 0; i--) {
            int val = (sig_digs[i] - '0') + carry;
            if (val >= 10) {
                sig_digs[i] = (char)('0' + (val - 10));
                carry = 1;
            } else {
                sig_digs[i] = (char)('0' + val);
                carry = 0;
                break;
            }
        }
        if (carry) {
            sig_digs[0] = '1';
            for (i = 1; i < SIG; i++) sig_digs[i] = '0';
            dec_exp++;
        }
    }

    len = SIG;
    while (len > 1 && sig_digs[len - 1] == '0') len--;
    sig_digs[len] = '\0';

    pos = 0;
    if (neg && pos + 1 < (int)cap) buf[pos++] = '-';

    if (dec_exp >= -4 && dec_exp < SIG) {
        if (dec_exp < 0) {
            pos += snprintf(buf + pos, cap - (size_t)pos, "0.");
            for (i = 0; i < -dec_exp - 1 && pos + 1 < (int)cap; i++) buf[pos++] = '0';
            snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs);
        } else {
            for (i = 0; i <= dec_exp && pos + 1 < (int)cap; i++) {
                buf[pos++] = (i < len) ? sig_digs[i] : '0';
            }
            if (len > dec_exp + 1) {
                buf[pos++] = '.';
                snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + dec_exp + 1);
            } else {
                buf[pos] = '\0';
            }
        }
    } else {
        buf[pos++] = sig_digs[0];
        if (len > 1) {
            buf[pos++] = '.';
            pos += snprintf(buf + pos, cap - (size_t)pos, "%s", sig_digs + 1);
        }
        snprintf(buf + pos, cap - (size_t)pos, "e%+03d", dec_exp);
    }
}

static void pwp_print_iv_line(const char *label, I a) {
    char dlo[64], dhi[64], drad[64];
    double rad;
    if (g_pwp_bad) {
        printf("  %-34s = INVALID (g_pwp_bad=1)\n", label);
        return;
    }
    pwp_format_outward_dec(ilo(a), 0, dlo, sizeof(dlo));
    pwp_format_outward_dec(ihi(a), 1, dhi, sizeof(dhi));
    rad = 0.5 * iwid(a);
    pwp_format_outward_dec(rad, 1, drad, sizeof(drad));
    printf("  %-34s = [%s, %s] ([%a, %a], rad=%s)\n",
           label, dlo, dhi, ilo(a), ihi(a), drad);
}

#endif /* SEDOV_INTERVAL_H */
