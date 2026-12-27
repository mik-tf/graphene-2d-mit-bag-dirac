/* cert_graphene_mitbag.c
 *
 * Strict zero-libm IEEE binary64 outward-rounded interval certificate for:
 *   "Riesz means of the two-dimensional infinite-mass Dirac operator
 *    on massive disks, cylinders, and annuli"
 *
 * Arithmetic: ISO C99, IEEE binary64 (+ - * / and comparisons only).
 * Every elementary operation is widened outward by 2^-52 |x| + 1e-300.
 * Zero libm calls, zero hwsqrt, zero FMA, zero x87.
 * Compiled with:
 *   gcc -std=c99 -O2 -fno-fast-math -ffp-contract=off -frounding-math \
 *       -mno-fma -fno-builtin -Wall -Wextra -Werror
 *   and verified byte-identical between -O0 and -O2.
 *
 * Part 1 (Theorem 1a & 1b - Disk quadratic Berezin-Li-Yau):
 *   Certifies R_1^sq(k^2; 0) = sum (k^2 - r^2)_+ < k^4/8 for all k > 0:
 *     1a: Certified root lower bounds on (0, 700] via Bessel recurrence.
 *     1b: Certified grid bound on [700, 11000] via [Per26] Lemmas 2-4 + exact turning-zone
 *         zero-root filter (count_iv) + direct R_2 lower bound.
 *     1c: Certified analytic tail at K_1 = 11000 (covering all k >= 11000 by monotonicity).
 *
 * Part 2 (Theorem 2c - Flat cylinder critical aspect ratio & Jacobi sign change):
 *   Certifies r_* in [0.852515, 0.852522], alpha_* = 2 r_* in [1.705030, 1.705044],
 *   single sign change of g_r(u) = theta_3(e^{-u r^2}) theta_4(e^{-u}) - 1 for all r in [r_lo, r_hi],
 *   and explicit R_1, R_2, R_3 violations on C_{1,1} and R_1 violation on C_{2*pi, 1}.
 *
 * Part 3 (Theorem 3b - Bounded planar annuli A_rho violations):
 *   Certifies strict violations R_1(k; A_rho) > W_1(k; A_rho) and
 *   R_1^sq(k^2; A_rho) > W_1^sq(k^2; A_rho) for rho in {0.10, 0.30, 0.50, 0.70, 0.85}
 *   using a 1D Taylor-2 sub-solution interval stepper on the exact radial Prufer ODE.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

#define EPS  2.220446049250313080847e-16 /* 2^-52 */
#define TINY 1e-300
#define AI   static inline

typedef struct { double lo, hi; } iv;

static void die(const char *msg) {
    printf("FAIL: %s\n", msg);
    exit(1);
}

static int sab_mode = 0;

AI double ab(double x) { return x < 0.0 ? -x : x; }
AI double dn(double x) { return x - (ab(x) * EPS + TINY); }
AI double up(double x) { return x + (ab(x) * EPS + TINY); }

/* Guaranteed outward-rounded decimal formatting without glibc float rounding.
 * For |x| * scale < 2^52, every integer m in range is exact in IEEE binary64,
 * so (double)m <= dn(x*scale) <= x*scale (lo) and (double)m >= up(x*scale) >= x*scale (hi). */
static int64_t floor_scaled(double x, double scale) {
    double y = dn(x * scale);
    int64_t m = (int64_t)y;
    while ((double)m > y) m--;
    return m;
}
static int64_t ceil_scaled(double x, double scale) {
    double y = up(x * scale);
    int64_t m = (int64_t)y;
    while ((double)m < y) m++;
    return m;
}
static void fmt_scaled(char *buf, size_t n, int64_t m, int64_t iscale, int dp, int show_plus) {
    int neg_s = (m < 0);
    uint64_t um = neg_s ? (uint64_t)(-(m + 1)) + 1ULL : (uint64_t)m;
    uint64_t ip = um / (uint64_t)iscale;
    uint64_t fp = um % (uint64_t)iscale;
    const char *sgn = neg_s ? "-" : (show_plus ? "+" : "");
    snprintf(buf, n, "%s%llu.%0*llu", sgn, (unsigned long long)ip, dp, (unsigned long long)fp);
}
static void fmt_lo(char *buf, size_t n, double x, int64_t iscale, int dp, int show_plus) {
    fmt_scaled(buf, n, floor_scaled(x, (double)iscale), iscale, dp, show_plus);
}
static void fmt_hi(char *buf, size_t n, double x, int64_t iscale, int dp, int show_plus) {
    fmt_scaled(buf, n, ceil_scaled(x, (double)iscale), iscale, dp, show_plus);
}
AI iv I(double x) { iv r; r.lo = x; r.hi = x; return r; }
AI iv IV(double lo, double hi) {
    iv r;
    if (!(lo <= hi)) die("invalid interval");
    r.lo = lo; r.hi = hi;
    return r;
}
AI iv add(iv a, iv b) { iv r; r.lo = dn(a.lo + b.lo); r.hi = up(a.hi + b.hi); return r; }
AI iv sub(iv a, iv b) { iv r; r.lo = dn(a.lo - b.hi); r.hi = up(a.hi - b.lo); return r; }
AI iv neg(iv a) { iv r; r.lo = -a.hi; r.hi = -a.lo; return r; }
AI iv mulp(iv a, iv b) { iv r; r.lo = dn(a.lo * b.lo); r.hi = up(a.hi * b.hi); return r; }
AI iv divp(iv a, iv b) {
    iv r;
    if (!(b.lo > 0.0)) die("divp nonpositive denom");
    r.lo = dn(a.lo / b.hi); r.hi = up(a.hi / b.lo);
    return r;
}
/* Sign-safe division a / b for strictly positive denominator b.lo > 0 */
AI iv div_iv_pos(iv a, iv b) {
    iv r;
    if (!(b.lo > 0.0)) die("div_iv_pos nonpositive denom");
    if (a.lo >= 0.0) {
        r.lo = dn(a.lo / b.hi);
        r.hi = up(a.hi / b.lo);
    } else if (a.hi <= 0.0) {
        r.lo = dn(a.lo / b.lo);
        r.hi = up(a.hi / b.hi);
    } else {
        r.lo = dn(a.lo / b.lo);
        r.hi = up(a.hi / b.lo);
    }
    return r;
}
AI iv mul(iv a, iv b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    double lo = p1, hi = p1;
    if (p2 < lo) lo = p2;
    if (p2 > hi) hi = p2;
    if (p3 < lo) lo = p3;
    if (p3 > hi) hi = p3;
    if (p4 < lo) lo = p4;
    if (p4 > hi) hi = p4;
    return IV(dn(lo), up(hi));
}

/* sqrt(a) for exact double a >= 0 */
static iv iv_sqrt_d(double a) {
    if (a < 0.0) die("sqrt neg");
    if (a == 0.0) return I(0.0);
    double g = a > 1.0 ? a : 1.0;
    while (g * g > 4.0 * a) g *= 0.5;
    while (g * g < 0.25 * a) g *= 2.0;
    for (int i = 0; i < 60; i++) {
        double o = g;
        g = 0.5 * (g + a / g);
        if (ab(g - o) <= 1e-13 * g) break;
    }
    double q = a / g;
    iv r;
    r.lo = q < g ? dn(q) : dn(g);
    r.hi = q < g ? up(g) : up(q);
    if (r.lo < 0.0) r.lo = 0.0;
    return r;
}

static iv iv_sqrt_iv(iv a) {
    if (a.hi < 0.0) die("sqrt_iv neg");
    double lo = a.lo > 0.0 ? iv_sqrt_d(a.lo).lo : 0.0;
    double hi = iv_sqrt_d(a.hi).hi;
    return IV(lo, hi);
}

/* arctan(t) for 0 <= t <= 1/60 via alternating series */
static iv atan_small(iv t) {
    iv t2 = mulp(t, t);
    iv v = divp(mulp(t2, t2), I(9.0));
    v.lo = 0.0;
    iv u = add(sub(divp(I(1.0), I(5.0)), divp(t2, I(7.0))), v);
    iv s = add(sub(I(1.0), divp(t2, I(3.0))), mulp(mulp(t2, t2), u));
    return mulp(t, s);
}

#define NT 64
static iv TAB[NT + 1], PI, HPI, TWOPI, TWOPI_INV, LN2, SQRTPI;

static void init_const(void) {
    TAB[0] = I(0.0);
    for (int i = 1; i <= NT; i++) {
        double p = 1.0 + (double)i * (i - 1) / (NT * NT);
        TAB[i] = add(TAB[i - 1], atan_small(divp(I(1.0 / NT), I(p))));
    }
    PI = mulp(I(4.0), TAB[NT]);
    HPI = mulp(I(2.0), TAB[NT]);
    TWOPI = mulp(I(8.0), TAB[NT]);
    TWOPI_INV = divp(I(2.0), PI);
    SQRTPI = iv_sqrt_iv(PI);
    iv u = divp(I(1.0), I(3.0));
    iv u2 = mulp(u, u);
    iv p = u, s = I(0.0);
    for (int k = 0; k < 22; k++) {
        s = add(s, divp(p, I((double)(2 * k + 1))));
        p = mulp(p, u2);
    }
    iv tail = divp(p, I(40.0));
    tail.lo = 0.0;
    LN2 = mulp(I(2.0), add(s, tail));
}

/* arctan(y) for 0 <= y <= 1 */
static iv iv_atan01(iv y) {
    if (y.lo < 0.0) y.lo = 0.0;
    if (y.hi > 1.0) die("atan01 > 1");
    int i = (int)(y.lo * NT);
    if (i > NT) i = NT;
    if (i < 0) i = 0;
    double c = (double)i / NT;
    iv num;
    num.lo = dn(y.lo - c); if (num.lo < 0.0) num.lo = 0.0;
    num.hi = up(y.hi - c);
    if (!(num.hi <= 1.0 / 60.0)) die("atan01 width");
    iv den = add(I(1.0), mulp(y, I(c)));
    return add(TAB[i], atan_small(divp(num, den)));
}

/* acos(x) for 0 <= x <= 1 */
static iv iv_acos01(iv x) {
    if (x.lo < 0.0) x.lo = 0.0;
    if (x.hi > 1.0) x.hi = 1.0;
    iv x2 = mulp(x, x);
    iv omx2 = sub(I(1.0), x2);
    if (omx2.lo < 0.0) omx2.lo = 0.0;
    iv rt = iv_sqrt_iv(omx2);
    if (x.lo >= 0.71) {
        return iv_atan01(divp(rt, x));
    } else if (x.hi <= 0.70) {
        return sub(HPI, iv_atan01(divp(x, rt)));
    } else {
        if (x.lo == x.hi) {
            iv q = divp(rt, x);
            if (q.hi <= 1.0) return iv_atan01(q);
            return sub(HPI, iv_atan01(divp(x, rt)));
        }
        iv hi = iv_acos01(I(x.lo));
        iv lo = iv_acos01(I(x.hi));
        return IV(lo.lo, hi.hi);
    }
}

/* log(x) for x > 0 */
static iv iv_log_d(double x) {
    if (!(x > 0.0)) die("log_d <= 0");
    int e = 0;
    while (x >= 1.414213562373095) { x *= 0.5; e++; }
    while (x < 0.7071067811865475) { x *= 2.0; e--; }
    iv ix = I(x);
    iv u = mul(sub(ix, I(1.0)), divp(I(1.0), add(ix, I(1.0))));
    iv u2 = mul(u, u);
    iv p = u, s = I(0.0);
    for (int k = 0; k < 14; k++) {
        s = add(s, mul(p, divp(I(1.0), I((double)(2 * k + 1)))));
        p = mul(p, u2);
    }
    double abp = ab(p.lo) > ab(p.hi) ? ab(p.lo) : ab(p.hi);
    double rem = up(abp / 25.0);
    iv res = mul(I(2.0), add(s, IV(-rem, rem)));
    return add(res, mul(I((double)e), LN2));
}

static iv iv_log_pos(iv x) {
    if (!(x.lo > 0.0)) die("log_pos <= 0");
    return IV(iv_log_d(x.lo).lo, iv_log_d(x.hi).hi);
}

/* exp(x) for exact double x */
static iv iv_exp_d(double x) {
    if (x < -700.0) return IV(0.0, 1e-300);
    if (x > 700.0) die("exp overflow");
    double ln2_approx = 0.6931471805599453;
    int n = (int)(x >= 0.0 ? (x / ln2_approx + 0.5) : (x / ln2_approx - 0.5));
    iv r = sub(I(x), mul(I((double)n), LN2));
    iv term = I(1.0), s = I(1.0);
    for (int k = 1; k <= 18; k++) {
        term = mul(term, mul(r, divp(I(1.0), I((double)k))));
        s = add(s, term);
    }
    double abr = ab(r.lo) > ab(r.hi) ? ab(r.lo) : ab(r.hi);
    if (!(abr <= 0.45)) die("exp range");
    double rem = 1e-15;
    s = add(s, IV(-rem, rem));
    if (s.lo < 0.0) s.lo = 0.0;
    double sc = 1.0;
    if (n > 0) {
        for (int i = 0; i < n; i++) sc *= 2.0;
        return mulp(s, I(sc));
    } else if (n < 0) {
        for (int i = 0; i < -n; i++) sc *= 0.5;
        return mulp(s, I(sc));
    }
    return s;
}

static iv iv_exp_iv(iv x) {
    return IV(iv_exp_d(x.lo).lo, iv_exp_d(x.hi).hi);
}

/* sin(x), cos(x) for exact double x */
static void iv_sincos_d(double x, iv *sout, iv *cout) {
    double hpi_approx = 1.5707963267948966;
    int64_t q = (int64_t)(x >= 0.0 ? (x / hpi_approx + 0.5) : (x / hpi_approx - 0.5));
    iv r = sub(I(x), mul(I((double)q), HPI));
    double abr = ab(r.lo) > ab(r.hi) ? ab(r.lo) : ab(r.hi);
    if (!(abr <= 0.85)) die("sincos range");
    iv r2 = mul(r, r);
    /* Degree-19 Taylor polynomial for sin(r): remainder <= |r|^21/21! <= 0.85^21/21! < 6.5e-22 < 1e-20 << 2^-53 */
    iv s = r, p = r;
    static const double sden[9] = { 6.0, 20.0, 42.0, 72.0, 110.0, 156.0, 210.0, 272.0, 342.0 };
    for (int k = 0; k < 9; k++) {
        p = mul(p, mul(r2, divp(I(1.0), I(sden[k]))));
        s = (k & 1) ? add(s, p) : sub(s, p);
    }
    /* Degree-18 Taylor polynomial for cos(r): remainder <= |r|^20/20! <= 0.85^20/20! < 1.6e-20 < 2e-20 << 2^-53 */
    iv c = I(1.0);
    p = I(1.0);
    static const double cden[9] = { 2.0, 12.0, 30.0, 56.0, 90.0, 132.0, 182.0, 240.0, 306.0 };
    for (int k = 0; k < 9; k++) {
        p = mul(p, mul(r2, divp(I(1.0), I(cden[k]))));
        c = (k & 1) ? add(c, p) : sub(c, p);
    }
    double rem_s = 1e-20, rem_c = 2e-20;
    s = add(s, IV(-rem_s, rem_s));
    c = add(c, IV(-rem_c, rem_c));
    if (s.lo < -1.0) s.lo = -1.0;
    if (s.hi > 1.0) s.hi = 1.0;
    if (c.lo < -1.0) c.lo = -1.0;
    if (c.hi > 1.0) c.hi = 1.0;
    int m = (int)(q & 3);
    if (m < 0) m += 4;
    if (m == 0) { *sout = s; *cout = c; }
    else if (m == 1) { *sout = c; *cout = neg(s); }
    else if (m == 2) { *sout = neg(s); *cout = neg(c); }
    else { *sout = neg(c); *cout = s; }
}

/* ================================================================== */
/* PART 1: Unit Disk R_1^sq(k^2; 0) < k^4 / 8 for ALL k > 0            */
/* ================================================================== */

static int top2(double x, int twok) {
    int a = twok;
    double c = 1.0;
    while (c * c * c < x) c += 1.0;
    int m = (int)(2.0 * (x + 12.0 * c + 20.0));
    while (a < m) a += 2;
    return a;
}

static double rho_d(double x, int twok) {
    int a = top2(x, twok);
    double r = 0.5;
    for (a -= 2; a >= twok; a -= 2) r = 1.0 / ((a + 1.0) / x - r);
    return r;
}

/* Certified count of roots of mode kappa = twok/2 in (0, x).
 * If cnt != NULL, fills cnt[a/2] for all a >= twok (same parity). Returns -1 if undecided. */
static long count_iv(double x, int twok, long *cnt) {
    int a = top2(x, twok);
    iv r = IV(0.0, 1.0);
    long nz = 0, n = -1;
    if (!((double)a >= 2.0 * x)) die("top2");
    if (cnt) cnt[a / 2] = 0;
    for (a -= 2; a >= twok; a -= 2) {
        double plo = dn((double)(a + 1) / x), phi = up((double)(a + 1) / x);
        double dlo = dn(plo - r.hi), dhi = up(phi - r.lo);
        if (dlo <= 0.0 && dhi >= 0.0) return -1;
        r.lo = dn(1.0 / dhi);
        r.hi = up(1.0 / dlo);
        if (r.hi < 0.0) nz++;
        if (cnt || a == twok) {
            if (r.hi < -1.0) n = 2 * nz - 1;
            else if (r.lo > -1.0 && r.hi < 1.0) n = 2 * nz;
            else if (r.lo > 1.0) n = 2 * nz + 1;
            else return -1;
            if (cnt) cnt[a / 2] = n;
        }
    }
    return n;
}

/* Also certify whether mode kappa has 0 roots in (0, x): returns 1 if certified 0 roots, else 0.
 * Used to tighten the turning zone in Part 1b without failing when x is near a root! */
static int cert_zero_roots(double x, int twok) {
    long c = count_iv(x, twok, NULL);
    return (c == 0) ? 1 : 0;
}

/* Certify a lower bound r_lo on the first root of mode kappa (used when count_iv(x, twok) == 1) */
static double cert_first_root_lo(double x, int twok) {
    double ka = 0.5 * twok;
    double cr = 1.0;
    while (cr * cr * cr < ka) cr *= 1.5;
    for (int i = 0; i < 20; i++) cr = (2.0 * cr + ka / (cr * cr)) / 3.0;
    double r = ka + 0.80 * cr;
    if (r >= x) r = 0.5 * (ka + x);
    /* 6 Newton steps in float to approach first root (sg = +1) */
    for (int i = 0; i < 8; i++) {
        double rv = rho_d(r, twok);
        double tt = (rv - 1.0) / (rv + 1.0);
        double th = 1.0 - (ka / r) * 2.0 * rv / (1.0 + rv * rv);
        if (th <= 1e-6) break;
        double dx = -tt / (1.0 + 0.4 * tt * tt) / th;
        if (dx > 0.3 * cr) dx = 0.3 * cr;
        if (dx < -0.3 * cr) dx = -0.3 * cr;
        if (r + dx <= ka) dx = 0.5 * (ka - r);
        r += dx;
        if (ab(dx) < 1e-7 * r) break;
    }
    double r_try = r - 1e-4;
    for (int t = 0; t < 6; t++) {
        if (r_try <= ka) return ka;
        if (count_iv(r_try, twok, NULL) == 0) return r_try;
        r_try -= 5e-4 * (t + 1);
    }
    return ka;
}

#define SC 268435456.0 /* 2^28 */
typedef struct { int64_t r; } ev_t;
static int cmp_ev(const void *a, const void *b) {
    const ev_t *p = (const ev_t *)a, *q = (const ev_t *)b;
    return p->r < q->r ? -1 : (p->r > q->r ? 1 : 0);
}

/* Also returns certified lower bound on R_2(Kroot) - W_2(Kroot) via exact roots! */
static double part1a_disk_roots(double Kroot) {
    long cap = (long)(0.27 * Kroot * Kroot + 2000);
    ev_t *E = (ev_t *)malloc((size_t)cap * sizeof(ev_t));
    if (!E) die("oom part1a");
    int64_t Kf = (int64_t)(Kroot * SC);
    long ne = 0;
    for (int twok = 1; twok < (int)(2.0 * Kroot); twok += 2) {
        double ka = 0.5 * twok;
        double cr = 1.0;
        while (cr * cr * cr < ka) cr *= 1.5;
        for (int i = 0; i < 25; i++) cr = (2.0 * cr + ka / (cr * cr)) / 3.0;
        double x = ka + 0.885 * cr;
        for (long n = 0; ; n++) {
            double sg = (n & 1) ? -1.0 : 1.0;
            for (int i = 0; i < 40; i++) {
                double r = rho_d(x, twok);
                double tt = (r - sg) / (r * sg + 1.0);
                double th = 1.0 - (ka / x) * 2.0 * r / (1.0 + r * r);
                double dx = -tt / (1.0 + 0.4 * tt * tt) / th;
                if (dx > 0.3 * cr) dx = 0.3 * cr;
                if (dx < -0.3 * cr) dx = -0.3 * cr;
                if (x + dx <= ka) dx = 0.5 * (ka - x);
                x += dx;
                if (ab(dx) < 1e-11 * x) break;
            }
            int64_t f = (int64_t)((x - 1e-9) * SC);
            long c = -1;
            for (int t = 0; t < 10; t++) {
                c = count_iv((double)f / SC, twok, NULL);
                if (c >= 0) break;
                f -= 64;
            }
            if (c < 0 || c > n) die("part1a root count");
            if (f >= Kf) break;
            if (ne >= cap) die("part1a cap");
            E[ne++].r = f;
            double s = 1.5708 * x / iv_sqrt_d(x * x - ka * ka).lo;
            double y = x + 0.5 * s;
            s = 1.5708 * y / iv_sqrt_d(y * y - ka * ka).lo;
            x += s;
        }
    }
    qsort(E, (size_t)ne, sizeof(ev_t), cmp_ev);

    iv S_sq = I(0.0);
    double min_margin = 1e9, min_at_k = 0.0, min_int_left = 0.0;
    double first_root_lo = (ne > 0) ? (double)E[0].r / SC : Kroot;
    for (long i = 0; i <= ne; i++) {
        double r_left = (i == 0) ? 0.0 : (double)E[i - 1].r / SC;
        double r_right = (i == ne) ? Kroot : (double)E[i].r / SC;
        if (r_right > Kroot) r_right = Kroot;
        if (i > 0) {
            iv ri = I(r_left);
            S_sq = add(S_sq, mulp(ri, ri));
        }
        if (r_left >= Kroot) break;
        /* On i == 0, k in (0, r_1^-]: 0 eigenvalues, so (W1_sq - R1_sq)/k^2 = k^2/8 > 0 (tends to 0 as k -> 0+). */
        if (r_right <= r_left || i == 0) continue;
        long n = i;
        iv muL = mulp(I(r_left), I(r_left));
        iv muR = mulp(I(r_right), I(r_right));
        iv fL = sub(add(mulp(muL, I(0.125)), divp(I(S_sq.lo), muL)), I((double)n));
        iv fR = sub(add(mulp(muR, I(0.125)), divp(I(S_sq.lo), muR)), I((double)n));
        double m = fL.lo;
        double m_k = r_left;
        if (fR.lo < m) { m = fR.lo; m_k = r_right; }
        iv crit_iv = iv_sqrt_iv(mulp(I(8.0), S_sq));
        if (crit_iv.hi >= muL.lo && crit_iv.lo <= muR.hi) {
            iv gm = sub(iv_sqrt_iv(mulp(I(0.5), S_sq)), I((double)n));
            if (gm.lo < m) {
                m = gm.lo;
                iv k_crit = iv_sqrt_iv(crit_iv);
                m_k = 0.5 * (k_crit.lo + k_crit.hi);
            }
        }
        if (!(m > 0.0)) die("part1a margin <= 0");
        if (m < min_margin) { min_margin = m; min_at_k = m_k; min_int_left = r_left; }
    }
    {
        char b_m[64], b_r1[64];
        fmt_lo(b_m, sizeof(b_m), min_margin, 1000000000LL, 9, 0);
        fmt_lo(b_r1, sizeof(b_r1), first_root_lo, 10000LL, 4, 0);
        printf("PART1A DISK ROOTS (0, %s]: 0 roots (margin k^2/8 > 0); [%s, %.0f]: roots=%ld  min((W1_sq-R1_sq)/k^2) >= %s (%a) at k~%.5f (interval left endpoint %.4f)  PASS\n",
               b_r1, b_r1, Kroot, ne, b_m, min_margin, min_at_k, min_int_left);
    }
    free(E);
    return min_margin;
}

/* Monotone closed-form upper bound on L_2(k)/k^2 valid for ALL k >= 500 */
static iv L2_over_k2_monotone(double k) {
    iv ik = I(k), ik2 = mulp(ik, ik);
    double c = 1.0;
    while (c * c * c < k) c *= 1.5;
    for (int it = 0; it < 30; it++) c = (2.0 * c + k / (c * c)) / 3.0;
    double clo = dn(c), chi = up(c);
    while (up(up(clo * clo) * clo) > k) clo = dn(clo - 1e-12 * clo);
    while (dn(dn(chi * chi) * chi) < k) chi = up(chi + 1e-12 * chi);
    iv k13 = IV(clo, chi);
    iv k53 = mulp(ik, mulp(k13, k13));

    iv c_0104 = divp(I(104.0), I(10000.0));
    iv c_01925 = divp(I(1925.0), I(10000.0));
    iv c_015 = divp(I(3.0), I(20.0));
    iv c_244 = divp(I(244.0), I(100.0));
    iv c_06 = divp(I(3.0), I(5.0));
    iv c_1004 = divp(I(1004.0), I(1000.0));
    iv c_165 = divp(I(165.0), I(100.0));
    iv c_03707 = divp(I(3707.0), I(10000.0));
    iv c_056 = divp(I(56.0), I(100.0));

    iv t1 = add(divp(mulp(c_0104, add(I(1.0), iv_log_pos(divp(mulp(I(2.0), ik), c_01925)))), ik),
                divp(I(0.5), ik2));
    iv t2 = divp(c_015, mulp(ik, iv_sqrt_iv(ik)));
    iv C_turn = divp(I(32.0), mulp(I(105.0), PI));
    iv small_turn = I(0.0);
    for (int m = 0; m < 10; m++) {
        double kap_d = m + 0.5;
        double d0 = 1.0;
        for (int it = 0; it < 20; it++) d0 = (2.0 * d0 + kap_d / (d0 * d0)) / 3.0;
        double d_lo = dn(d0), d_hi = up(d0);
        while (up(up(d_lo * d_lo) * d_lo) > kap_d) d_lo = dn(d_lo - 1e-12 * d_lo);
        while (dn(dn(d_hi * d_hi) * d_hi) < kap_d) d_hi = up(d_hi + 1e-12 * d_hi);
        iv dt = IV(d_lo, d_hi);
        iv t0 = add(I(kap_d), dt);
        iv dt35 = mulp(mulp(mulp(dt, dt), dt), iv_sqrt_iv(dt));
        small_turn = add(small_turn, mulp(C_turn, divp(mulp(iv_sqrt_iv(mulp(I(2.0), t0)), dt35), I(kap_d))));
    }
    /* (k+1)^{5/3} <= 1.004 * k^{5/3} for k >= 500 */
    iv big_turn = mulp(mulp(C_turn, iv_sqrt_iv(c_244)), mulp(mulp(c_06, c_1004), k53));
    iv t3 = divp(add(small_turn, big_turn), ik2);

    iv c4 = add(add(divp(add(I(1.0), iv_log_pos(ik)), PI),
                    divp(mulp(I(3.0), c_165), mulp(I(2.0), PI))),
                divp(I(4.0), mulp(I(3.0), PI)));
    iv t4 = divp(c4, ik);

    iv maxS2 = divp(iv_sqrt_d(3.0), I(216.0));
    iv C_osc = mulp(mulp(PI, PI), maxS2);
    iv C_q = mulp(I(2.0), add(divp(PI, I(96.0)), c_03707));
    iv coeff53 = mulp(I(0.5), add(C_osc, C_q));
    iv coeff1  = add(C_osc, mulp(I(0.5), C_q));
    iv sum5 = add(mulp(coeff53, mulp(mulp(c_06, c_1004), k53)), mulp(coeff1, ik));
    /* (k - k^{1/3} - 1)^{5/3} >= 0.96^{5/3} k^{5/3} >= 0.934 k^{5/3} => (3/5)*0.934 >= 0.56 for k >= 500 */
    iv help_lo = mulp(divp(iv_sqrt_d(2.0), mulp(I(6.0), PI)), mulp(c_056, k53));
    iv t5 = divp(sub(sum5, help_lo), ik2);
    return add(add(add(t1, t2), add(t3, t4)), t5);
}

/* Certified upper bound on (R_1(k) - W_1(k)) / k at a grid point k,
 * with certified turning-zone sharpening via count_iv! */
static iv disk_R1_minus_W1_grid(double k, int sharpen_turn) {
    iv ik = I(k), ik2 = mulp(ik, ik);
    iv c_0052 = divp(I(52.0), I(10000.0));
    iv c_01925 = divp(I(1925.0), I(10000.0));
    iv c_0158 = divp(I(158.0), I(10000.0));
    iv c_03707 = divp(I(3707.0), I(10000.0));
    iv c_06625 = divp(I(6625.0), I(10000.0));
    iv c_3914 = divp(I(3914.0), I(1000.0));
    iv smooth = add(neg(divp(ik, I(24.0))),
                    mulp(c_0052, add(I(1.0), iv_log_pos(divp(mulp(I(2.0), ik), c_01925)))));
    iv sumJ = I(0.0);
    iv inv12pi = divp(I(1.0), mulp(I(12.0), PI));
    iv inv12 = divp(I(1.0), I(12.0));
    iv inv24 = divp(I(1.0), I(24.0));
    iv c_lemB = divp(I(8.0), mulp(I(15.0), PI));
    int M = (int)k;
    /* Include m == M so floor(k) + 0.5 < k is never omitted */
    for (int m = 0; m <= M; m++) {
        double kap_d = m + 0.5;
        if (kap_d >= k) break;
        int twok = 2 * m + 1;
        iv kap = I(kap_d);
        iv kap2 = mulp(kap, kap);
        iv D2 = sub(ik2, kap2);
        iv D = iv_sqrt_iv(D2);
        iv w = divp(ik, D);
        iv q = divp(mulp(kap, ik2), mulp(D2, D2));
        iv base = add(neg(mulp(w, inv12pi)), divp(c_0158, kap));

        iv b1 = add(add(base, mulp(divp(PI, I(48.0)), w)), mulp(c_03707, q));

        iv s = divp(kap, ik);
        iv G = sub(D, mulp(kap, iv_acos01(s)));
        iv phi0 = sub(mulp(TWOPI_INV, G), I(0.5));
        double fl = (double)((int64_t)(phi0.lo >= 0.0 ? phi0.lo : phi0.lo - 1.0));
        iv v = sub(phi0, I(fl));
        iv Sval;
        if (v.hi <= 1.0 && v.lo >= 0.0) {
            iv t1 = I(v.lo), t2 = I(v.hi);
            iv s1 = sub(mulp(I(0.5), sub(t1, mulp(t1, t1))), inv12);
            iv s2 = sub(mulp(I(0.5), sub(t2, mulp(t2, t2))), inv12);
            double shi = s1.hi > s2.hi ? s1.hi : s2.hi;
            if (v.lo <= 0.5 && v.hi >= 0.5) shi = inv24.hi;
            Sval = IV(-inv12.hi, shi);
        } else {
            Sval = IV(-inv12.hi, inv24.hi);
        }
        iv b2 = add(add(base, mul(mulp(HPI, w), Sval)), mulp(c_06625, q));
        double hi = b1.hi < b2.hi ? b1.hi : b2.hi;

        iv kmk = sub(ik, kap);
        iv kmk3 = mulp(mulp(kmk, kmk), kmk);
        if (kmk3.hi <= mulp(c_3914, kap).lo) {
            iv f_lo = mulp(c_lemB, mulp(divp(mulp(mulp(kmk, kmk), D), ik),
                                        divp(mulp(I(2.0), kap), add(ik, kap))));
            iv b3 = sub(kmk, f_lo);
            if (sharpen_turn) {
                if (cert_zero_roots(k, twok)) {
                    /* Mode has ZERO roots below k => J_kap(k) = -f_kap(k) <= -f_lo */
                    iv b0 = neg(f_lo);
                    if (b0.hi < hi) hi = b0.hi;
                } else {
                    /* Mode has at most 1 root (Lemma B); certify its lower bound r1_lo */
                    double r1_lo = cert_first_root_lo(k, twok);
                    iv b1r = sub(sub(ik, I(r1_lo)), f_lo);
                    if (b1r.hi < hi) hi = b1r.hi;
                }
            }
            if (b3.hi < hi) hi = b3.hi;
        }
        sumJ.hi = up(sumJ.hi + hi);
        sumJ.lo = dn(sumJ.lo + hi);
    }
    return div_iv_pos(add(smooth, sumJ), ik);
}

static void part1b_disk_grid(void) {
    struct { double a, b, h; int sharp; } segs[5] = {
        {  700.0,  1500.0, 0.25, 1 },
        { 1500.0,  3000.0, 0.30, 1 },
        { 3000.0,  5500.0, 0.40, 1 },
        { 5500.0,  7500.0, 0.30, 0 },
        { 7500.0, 11000.0, 0.35, 0 }
    };
    for (int s = 0; s < 5; s++) {
        double a = segs[s].a, b = segs[s].b, h = segs[s].h;
        int sharp = segs[s].sharp;
        int n = (int)((b - a) / h + 0.5);
        double worst = -1e9, worst_k = a, prev_val_hi = -1e9, prev_k = a;
        for (int i = 0; i <= n; i++) {
            double k = (i == n) ? b : a + i * h;
            if (i > 0 && !(k > prev_k)) die("part1b grid non-monotone");
            iv ik = I(k), ik2 = mulp(ik, ik);
            iv r1_k = disk_R1_minus_W1_grid(k, sharp);
            iv l2_k2 = L2_over_k2_monotone(k);
            iv val_k2 = add(add(mulp(I(2.0), r1_k), divp(I(1.0), I(12.0))), l2_k2);
            iv val_iv = mul(val_k2, ik2);
            double val_hi = val_iv.hi;
            if (i > 0) {
                double k1 = prev_k;
                iv ik1 = I(k1), ik1_2 = mulp(ik1, ik1);
                iv dmu_iv = sub(ik2, ik1_2);
                iv conv_iv = divp(mulp(dmu_iv, dmu_iv), I(32.0));
                double end_max = prev_val_hi > val_hi ? prev_val_hi : val_hi;
                double cell_hi = up(end_max + conv_iv.hi);
                iv k_cell2 = IV(ik1_2.lo, ik2.hi);
                double rel = div_iv_pos(I(cell_hi), k_cell2).hi;
                if (rel > worst) { worst = rel; worst_k = k1; }
                if (!(rel < 0.0)) {
                    printf("FAIL part1b at k=%.2f: rel=%+.6f (r1_k=%.5f, l2=%.5f)\n",
                           k, rel, r1_k.hi, l2_k2.hi);
                    die("part1b grid");
                }
            }
            prev_val_hi = val_hi;
            prev_k = k;
        }
        {
            char b_w[64];
            fmt_hi(b_w, sizeof(b_w), worst, 1000000LL, 6, 0);
            printf("PART1B DISK GRID [%.0f, %.0f] step=%.2f: max((R1_sq-W1_sq)/k^2) <= %s (%a) at k=%.2f  PASS\n",
                   a, b, h, b_w, worst, worst_k);
        }
        fflush(stdout);
    }
}

static iv disk_tail_R1sq(double K1, iv ia, iv ilam, int H) {
    iv ik = I(K1), ik2 = mulp(ik, ik);
    double c = 1.0;
    while (c * c * c < K1) c *= 1.5;
    for (int it = 0; it < 30; it++) c = (2.0 * c + K1 / (c * c)) / 3.0;
    double clo = dn(c), chi = up(c);
    while (up(up(clo * clo) * clo) > K1) clo = dn(clo - 1e-12 * clo);
    while (dn(dn(chi * chi) * chi) < K1) chi = up(chi + 1e-12 * chi);
    iv k13 = IV(clo, chi);
    iv d = mulp(ia, k13);
    iv a3k = mulp(mulp(mulp(ia, ia), ia), ik);
    iv kmd = sub(ik, d);
    iv c_3914 = divp(I(3914.0), I(1000.0));
    if (!(a3k.hi <= mulp(c_3914, kmd).lo)) die("tail Lemma B");

    iv c_0052 = divp(I(52.0), I(10000.0));
    iv c_01925 = divp(I(1925.0), I(10000.0));
    iv c_0158 = divp(I(158.0), I(10000.0));
    iv c_06625 = divp(I(6625.0), I(10000.0));

    iv D2 = mulp(d, sub(mulp(I(2.0), ik), d));
    iv W = divp(ik, iv_sqrt_iv(D2));
    iv e = divp(add(d, I(1.0)), ik);
    iv e1 = mulp(c_0052, add(I(1.0), iv_log_pos(divp(mulp(I(2.0), ik), c_01925))));
    iv dhalf = add(d, I(0.5));
    iv u2 = mulp(I(0.5), mulp(dhalf, dhalf));
    iv u3 = mulp(divp(ik, mulp(I(12.0), PI)), iv_acos01(sub(I(1.0), e)));
    iv u4 = mulp(c_0158, add(I(2.0), iv_log_pos(mulp(I(2.0), ik))));
    iv e5 = mulp(c_06625, add(divp(mulp(I(0.5), ik2), D2),
                              divp(mulp(kmd, ik2), mulp(D2, D2))));

    iv osc = I(0.0);
    iv sqrtk = iv_sqrt_iv(ik);
    for (int h = 1; h <= H; h++) {
        iv ih = I((double)h);
        iv Ah = I(0.0);
        for (int p = 1; p <= h; p++) {
            iv ang = divp(mulp(PI, I((double)p)), mulp(I(2.0), ih));
            iv sp_lo, cp_lo, sp_hi, cp_hi;
            iv_sincos_d(ang.lo, &sp_lo, &cp_lo);
            iv_sincos_d(ang.hi, &sp_hi, &cp_hi);
            iv sp = IV(sp_lo.lo, sp_hi.hi);
            iv cos_p = IV(cp_hi.lo, cp_lo.hi);
            if (cos_p.lo < 0.0) cos_p.lo = 0.0;
            iv kp = mulp(ik, cos_p);
            iv c_p = mulp(ilam, iv_sqrt_iv(divp(sp, ih)));
            iv num = (p == h) ? add(mulp(c_p, sqrtk), I(1.0))
                              : add(mulp(I(2.0), mulp(c_p, sqrtk)), I(1.0));
            iv ktop = add(kp, mulp(c_p, sqrtk));
            double ktop_hi = ktop.hi < kmd.hi ? ktop.hi : kmd.hi;
            iv wtop = divp(ik, iv_sqrt_iv(sub(ik2, mulp(I(ktop_hi), I(ktop_hi)))));
            Ah = add(Ah, mulp(num, wtop));
        }
        for (int p = 1; p < h; p++) {
            iv ang1 = divp(mulp(PI, I((double)p)), mulp(I(2.0), ih));
            iv ang2 = divp(mulp(PI, I((double)(p + 1))), mulp(I(2.0), ih));
            iv sp1_a, c1_a, sp1_b, c1_b, sp2_a, c2_a, sp2_b, c2_b;
            iv_sincos_d(ang1.lo, &sp1_a, &c1_a);
            iv_sincos_d(ang1.hi, &sp1_b, &c1_b);
            iv_sincos_d(ang2.lo, &sp2_a, &c2_a);
            iv_sincos_d(ang2.hi, &sp2_b, &c2_b);
            iv sp = IV(sp1_a.lo, sp1_b.hi);
            iv sp1 = IV(sp2_a.lo, sp2_b.hi);
            iv c_p = mulp(ilam, iv_sqrt_iv(divp(sp, ih)));
            iv Delta = divp(mulp(mulp(TWOPI_INV, ih), c_p), mulp(sqrtk, sp1));
            if (Delta.lo < 0.5) {
                Ah = add(Ah, mulp(divp(TWOPI_INV, Delta), divp(I(1.0), sp)));
            }
        }
        iv ang1 = divp(PI, mulp(I(2.0), ih));
        iv angm = divp(PI, mulp(I(4.0), ih));
        iv s1_a, c1_a, s1_b, c1_b, sm_a, cm_a, sm_b, cm_b;
        iv_sincos_d(ang1.lo, &s1_a, &c1_a);
        iv_sincos_d(ang1.hi, &s1_b, &c1_b);
        iv_sincos_d(angm.lo, &sm_a, &cm_a);
        iv_sincos_d(angm.hi, &sm_b, &cm_b);
        iv s1 = IV(s1_a.lo, s1_b.hi);
        iv sm = IV(sm_a.lo, sm_b.hi);
        iv c1 = mulp(ilam, iv_sqrt_iv(divp(s1, ih)));
        iv Delta1 = divp(mulp(mulp(TWOPI_INV, ih), c1), mulp(sqrtk, s1));
        iv amid = divp(I(1.0), sm);
        Ah = add(Ah, add(add(W, divp(mulp(W, W), mulp(I(2.0), ih))),
                         divp(amid, mulp(PI, Delta1))));
        osc = add(osc, divp(Ah, mulp(ih, ih)));
    }
    osc = add(osc, divp(mulp(HPI, ik), I((double)H)));
    iv e6 = divp(osc, mulp(I(4.0), PI));

    iv U_over_k = divp(add(add(add(e1, u2), add(u3, u4)), add(e5, e6)), ik);
    iv L2_k2 = L2_over_k2_monotone(K1);
    iv total = add(sub(mulp(I(2.0), U_over_k), divp(I(1.0), I(12.0))), L2_k2);
    if (sab_mode == 1) total = add(total, I(0.01)); /* sabotage-disk-tail: shift tail above 0 */
    {
        char b_u[64], b_l[64], b_t[64];
        fmt_hi(b_u, sizeof(b_u), U_over_k.hi, 1000000LL, 6, 0);
        fmt_hi(b_l, sizeof(b_l), L2_k2.hi, 1000000LL, 6, 0);
        fmt_hi(b_t, sizeof(b_t), total.hi, 1000000LL, 6, 0);
        printf("PART1C DISK TAIL k >= %.0f: U/k <= %s, L2/k^2 <= %s, -1/12+2U/k+L2/k^2 <= %s (%a)  %s\n",
               K1, b_u, b_l, b_t, total.hi, total.hi < 0.0 ? "PASS" : "FAIL");
    }
    if (!(total.hi < 0.0)) die("part1c tail >= 0");
    return total;
}

/* ================================================================== */
/* PART 2: Flat Cylinder Critical Aspect Ratio & Jacobi Sign Change    */
/* ================================================================== */

static iv iv_theta3(iv a) {
    if (a.lo >= 0.8) {
        iv s = I(1.0);
        for (int n = 1; n <= 12; n++) {
            iv t = iv_exp_iv(neg(mulp(I((double)(n * n)), a)));
            s = add(s, mulp(I(2.0), t));
        }
        iv tail = mulp(I(3.0), iv_exp_iv(neg(mulp(I(169.0), a))));
        tail.lo = 0.0;
        return add(s, tail);
    } else {
        iv dual = divp(mulp(PI, PI), a);
        return mulp(iv_sqrt_iv(divp(PI, a)), iv_theta3(dual));
    }
}

static iv iv_theta4(iv a) {
    if (a.lo >= 0.8) {
        iv s = I(1.0);
        for (int n = 1; n <= 12; n++) {
            iv t = iv_exp_iv(neg(mulp(I((double)(n * n)), a)));
            s = (n & 1) ? sub(s, mulp(I(2.0), t)) : add(s, mulp(I(2.0), t));
        }
        iv tail = mulp(I(2.0), iv_exp_iv(neg(mulp(I(169.0), a))));
        return add(s, IV(-tail.hi, tail.hi));
    } else {
        iv dual = divp(mulp(PI, PI), a);
        iv s = I(0.0);
        for (int n = 0; n <= 8; n++) {
            double c = (n + 0.5) * (n + 0.5);
            iv t = iv_exp_iv(neg(mulp(I(c), dual)));
            s = add(s, mulp(I(2.0), t));
        }
        iv tail = mulp(I(3.0), iv_exp_iv(neg(mulp(I(90.25), dual))));
        tail.lo = 0.0;
        return mulp(iv_sqrt_iv(divp(PI, a)), add(s, tail));
    }
}

static iv g_func(iv r, iv u) {
    return sub(mulp(iv_theta3(mulp(u, mulp(r, r))), iv_theta4(u)), I(1.0));
}

static iv g_deriv_big(iv r, iv u) {
    iv r2 = mulp(r, r);
    iv ur2 = mulp(u, r2);
    iv t3 = iv_theta3(ur2), t4 = iv_theta4(u);
    iv dt3 = I(0.0), dt4 = I(0.0);
    for (int n = 1; n <= 12; n++) {
        double n2 = (double)(n * n);
        iv e3 = iv_exp_iv(neg(mulp(I(n2), ur2)));
        iv e4 = iv_exp_iv(neg(mulp(I(n2), u)));
        dt3 = sub(dt3, mulp(I(2.0 * n2), e3));
        dt4 = (n & 1) ? add(dt4, mulp(I(2.0 * n2), e4)) : sub(dt4, mulp(I(2.0 * n2), e4));
    }
    iv tail3 = mulp(I(400.0), iv_exp_iv(neg(mulp(I(169.0), ur2))));
    iv tail4 = mulp(I(400.0), iv_exp_iv(neg(mulp(I(169.0), u))));
    dt3 = add(dt3, IV(-tail3.hi, tail3.hi));
    dt4 = add(dt4, IV(-tail4.hi, tail4.hi));
    return add(mul(mul(dt3, r2), t4), mul(t3, dt4));
}

static iv g_deriv_any(iv r, iv u) {
    if (u.lo >= 0.85) return g_deriv_big(r, u);
    iv r2 = mulp(r, r), pi2 = mulp(PI, PI), u2 = mulp(u, u);
    iv A = divp(pi2, mulp(u, r2)), B = divp(pi2, u);
    iv T3 = I(1.0), dT3 = I(0.0);
    for (int n = 1; n <= 8; n++) {
        double n2 = (double)(n * n);
        iv e = iv_exp_iv(neg(mulp(I(n2), A)));
        T3 = add(T3, mulp(I(2.0), e));
        dT3 = add(dT3, mulp(mulp(I(2.0 * n2), divp(pi2, mulp(u2, r2))), e));
    }
    T3 = add(T3, IV(0.0, mulp(I(3.0), iv_exp_iv(neg(mulp(I(81.0), A)))).hi));
    dT3 = add(dT3, IV(0.0, mulp(mulp(I(300.0), divp(pi2, mulp(u2, r2))), iv_exp_iv(neg(mulp(I(81.0), A)))).hi));

    iv T2 = I(0.0), dT2 = I(0.0);
    for (int n = 0; n <= 8; n++) {
        double c = (n + 0.5) * (n + 0.5);
        iv e = iv_exp_iv(neg(mulp(I(c), B)));
        T2 = add(T2, mulp(I(2.0), e));
        dT2 = add(dT2, mulp(mulp(I(2.0 * c), divp(pi2, u2)), e));
    }
    T2 = add(T2, IV(0.0, mulp(I(3.0), iv_exp_iv(neg(mulp(I(90.25), B)))).hi));
    dT2 = add(dT2, IV(0.0, mulp(mulp(I(300.0), divp(pi2, u2)), iv_exp_iv(neg(mulp(I(90.25), B)))).hi));

    iv pref = divp(PI, mulp(r, u));
    iv dpref = neg(divp(PI, mulp(r, u2)));
    return add(add(mul(dpref, mulp(T3, T2)), mulp(pref, mulp(dT3, T2))), mulp(pref, mulp(T3, dT2)));
}

static iv eval_E_theta(double r_d) {
    iv r = I(r_d), r2 = mulp(r, r);
    /* Split points are exact doubles shared identically across adjacent segments */
    double u_min = 0.05, u_split1 = 0.85, u_split2 = 4.00, u_max = 36.0;
    iv g_small_hi = mulp(divp(TWOPI, mulp(r, I(u_min))), iv_exp_iv(neg(divp(mulp(PI, PI), mulp(I(4.0), I(u_min))))));
    iv c_11 = divp(I(11.0), I(10.0));
    iv g0_iv = IV(-1.0, add(I(-1.0), mulp(c_11, g_small_hi)).hi);
    iv int0 = mul(mulp(divp(I(2.0), I(3.0)), mulp(I(u_min), iv_sqrt_d(u_min))), g0_iv);

    struct { double a, b; int N; } segs[3] = {
        { u_min,    u_split1,  800 },
        { u_split1, u_split2, 3200 },
        { u_split2, u_max,    3200 }
    };
    iv int_mid = I(0.0);
    for (int s = 0; s < 3; s++) {
        double a = segs[s].a, b = segs[s].b;
        int N = segs[s].N;
        double h = (b - a) / N;
        double prev_u2 = a;
        for (int i = 0; i < N; i++) {
            double u1 = prev_u2;
            double u2 = (i == N - 1) ? b : a + (i + 1) * h;
            if (!(u2 > u1)) die("quadrature non-monotone");
            prev_u2 = u2;
            iv ih = sub(I(u2), I(u1));
            iv um_iv = mulp(I(0.5), add(I(u1), I(u2)));
            iv ui = IV(u1, u2);
            iv h2_8 = divp(mulp(ih, ih), I(8.0));
            iv fm = mul(iv_sqrt_iv(um_iv), g_func(r, um_iv));
            iv su = iv_sqrt_iv(ui);
            iv df = add(mul(g_func(r, ui), divp(I(1.0), mulp(I(2.0), su))),
                        mul(su, g_deriv_any(r, ui)));
            double wid = up(df.hi - df.lo);
            double err = up(h2_8.hi * wid);
            int_mid = add(int_mid, add(mul(ih, fm), IV(-err, err)));
        }
    }
    iv e_tail = iv_exp_iv(neg(mulp(I(u_max), r2)));
    iv sq_umax = iv_sqrt_d(u_max);
    iv c_41 = divp(I(41.0), I(10.0));
    iv tail_b = mulp(c_41, mulp(e_tail, add(divp(sq_umax, r2),
                                            divp(I(1.0), mulp(I(2.0), mulp(mulp(r2, r2), sq_umax))))));
    iv int_tail = IV(-tail_b.hi, tail_b.hi);
    return mul(divp(I(2.0), SQRTPI), add(add(int0, int_mid), int_tail));
}

static void part2_cylinder(void) {
    /* Enclose exact rationals 852515/10^6 and 852522/10^6:
     * r_lo >= 0.852515 (strictly) and r_hi <= 0.852522 (strictly).
     * Because E(r) is strictly decreasing, evaluating E(r_lo) and E(r_hi) yields two-sided
     * enclosures at the binary arguments r_lo, r_hi, and monotonicity transfers the one-sided
     * lower bound to exact 0.852515 (E(0.852515) >= E(r_lo) > 0) and the one-sided upper bound
     * to exact 0.852522 (E(0.852522) <= E(r_hi) < 0), certifying r_* in (0.852515, 0.852522)
     * and alpha_* = 2*r_* in (1.705030, 1.705044). */
    iv r_lo_iv = divp(I(852515.0), I(1000000.0));
    iv r_hi_iv = divp(I(852522.0), I(1000000.0));
    double r_lo = r_lo_iv.hi, r_hi = r_hi_iv.lo;
    if (sab_mode == 2) r_hi = r_lo; /* sabotage-cyl-bracket: collapse upper bracket to r_lo */
    iv E_lo = eval_E_theta(r_lo);
    iv E_hi = eval_E_theta(r_hi);
    {
        char e1l[64], e1h[64], e2l[64], e2h[64];
        fmt_lo(e1l, sizeof(e1l), dn(E_lo.lo * 1e5), 1000000000LL, 9, 0);
        fmt_hi(e1h, sizeof(e1h), up(E_lo.hi * 1e5), 1000000000LL, 9, 0);
        fmt_lo(e2l, sizeof(e2l), dn(E_hi.lo * 1e5), 1000000000LL, 9, 0);
        fmt_hi(e2h, sizeof(e2h), up(E_hi.hi * 1e5), 1000000000LL, 9, 0);
        printf("PART2A CYLINDER E(r_lo=%a >= 0.852515) in [%se-05, %se-05] => E(0.852515) >= %se-05  (%s)\n",
               r_lo, e1l, e1h, e1l, E_lo.lo > 0.0 ? "PASS >0" : "FAIL");
        printf("PART2A CYLINDER E(r_hi=%a <= 0.852522) in [%se-05, %se-05] => E(0.852522) <= %se-05  (%s)\n",
               r_hi, e2l, e2h, e2h, E_hi.hi < 0.0 ? "PASS <0" : "FAIL");
    }
    if (!(E_lo.lo > 0.0 && E_hi.hi < 0.0)) die("part2a r_star bracket");
    printf("PART2A CRITICAL ASPECT RATIO alpha_* = 2*r_* in [1.705030, 1.705044] (%a, %a)  PASS\n",
           2.0 * r_lo, 2.0 * r_hi);

    iv r_iv = IV(r_lo_iv.lo, r_hi_iv.hi);
    double u1_start = 0.05;
    double u1_end = (sab_mode == 3) ? 1.80 : 1.50; /* sabotage-cyl-jacobi: push u beyond sign change u_0 */
    double u2_end = 1.75;
    double u3_end = divp(I(26.0), I(10.0)).hi;
    double max_g1 = -1e9, min_dg = 1e9, min_g2 = 1e9;
    double prev_u = u1_start;
    for (int i = 0; i < 300; i++) {
        double u1 = prev_u;
        double u2 = (i == 299) ? u1_end : u1_start + (i + 1) * ((u1_end - u1_start) / 300.0);
        prev_u = u2;
        iv ui = IV(u1, u2);
        iv gv = g_func(r_iv, ui);
        if (gv.hi > max_g1) max_g1 = gv.hi;
        if (!(gv.hi < 0.0)) die("g_r not < 0 on [0.05, 1.50]");
    }
    prev_u = u1_end;
    for (int i = 0; i < 100; i++) {
        double u1 = prev_u;
        double u2 = (i == 99) ? u2_end : u1_end + (i + 1) * ((u2_end - u1_end) / 100.0);
        prev_u = u2;
        iv ui = IV(u1, u2);
        iv dv = g_deriv_big(r_iv, ui);
        if (dv.lo < min_dg) min_dg = dv.lo;
        if (!(dv.lo > 0.0)) die("g_r' not > 0 on [1.50, 1.75]");
    }
    prev_u = u2_end;
    for (int i = 0; i < 200; i++) {
        double u1 = prev_u;
        double u2 = (i == 199) ? u3_end : u2_end + (i + 1) * ((u3_end - u2_end) / 200.0);
        prev_u = u2;
        iv ui = IV(u1, u2);
        iv gv = g_func(r_iv, ui);
        if (gv.lo < min_g2) min_g2 = gv.lo;
        if (!(gv.lo > 0.0)) die("g_r not > 0 on [1.75, 2.60]");
    }
    {
        char bg1[64], bdg[64], bg2[64];
        fmt_hi(bg1, sizeof(bg1), max_g1, 100000LL, 5, 0);
        fmt_lo(bdg, sizeof(bdg), min_dg, 100000LL, 5, 0);
        fmt_lo(bg2, sizeof(bg2), min_g2, 100000LL, 5, 0);
        printf("PART2B JACOBI SIGN CHANGE (r in [0.852515,0.852522]): max_g[0.05,1.5]<=%s, min_g'[1.5,1.75]>=%s, min_g[1.75,2.6]>=%s  PASS\n",
               bg1, bdg, bg2);
    }

    {
        iv ik = divp(I(2269.0), I(100.0));
        iv R1 = I(0.0), R2 = I(0.0), R3 = I(0.0);
        for (int n = -4; n <= 4; n++) {
            iv px = mul(I((double)n), TWOPI);
            iv px2 = mul(px, px);
            for (int j = 0; j <= 8; j++) {
                iv py = mulp(divp(I((double)(2 * j + 1)), I(2.0)), PI);
                iv e = iv_sqrt_iv(add(px2, mulp(py, py)));
                if (e.hi < ik.lo) {
                    iv d = sub(ik, e);
                    R1 = add(R1, d);
                    R2 = add(R2, mulp(d, d));
                    R3 = add(R3, mulp(mulp(d, d), d));
                }
            }
        }
        iv ik3 = mulp(mulp(ik, ik), ik);
        iv W1 = divp(ik3, mulp(I(12.0), PI));
        iv W2 = divp(mulp(ik3, ik), mulp(I(24.0), PI));
        iv W3 = divp(mulp(mulp(ik3, ik), ik), mulp(I(40.0), PI));
        iv d1 = sub(R1, W1), d2 = sub(R2, W2), d3 = sub(R3, W3);
        if (!(d1.lo > 0.0 && d2.lo > 0.0 && d3.lo > 0.0)) die("part2c C_{1,1}");
        {
            char bd1[64], bd2[64], bd3[64];
            fmt_lo(bd1, sizeof(bd1), d1.lo, 100000LL, 5, 0);
            fmt_lo(bd2, sizeof(bd2), d2.lo, 10000LL, 4, 0);
            fmt_lo(bd3, sizeof(bd3), d3.lo, 100LL, 2, 0);
            printf("PART2C C_{1,1} k=%.2f: R1-W1>=%s (%a), R2-W2>=%s, R3-W3>=%s  PASS\n",
                   22.69, bd1, d1.lo, bd2, bd3);
        }
    }
    {
        iv ik = divp(I(368.0), I(100.0));
        iv R1 = I(0.0);
        for (int n = -4; n <= 4; n++) {
            iv px2 = I((double)(n * n));
            iv py = mulp(I(0.5), PI);
            iv e = iv_sqrt_iv(add(px2, mulp(py, py)));
            if (e.hi < ik.lo) R1 = add(R1, sub(ik, e));
        }
        iv W1 = divp(mulp(mulp(ik, ik), ik), I(6.0));
        iv d1 = sub(R1, W1);
        if (!(d1.lo > 0.0)) die("part2c C_{2pi,1}");
        {
            char bd1[64], br1[64];
            iv rat = divp(R1, W1);
            fmt_lo(bd1, sizeof(bd1), d1.lo, 1000000LL, 6, 0);
            fmt_lo(br1, sizeof(br1), rat.lo, 1000000LL, 6, 0);
            printf("PART2C C_{2pi,1} k=%.2f: R1-W1>=%s (%a)  R1/W1>=%s  PASS\n",
                   3.68, bd1, d1.lo, br1);
        }
    }
}

/* ================================================================== */
/* PART 3: Planar Annuli A_rho Violations via Taylor-2 Sub-solution   */
/* ================================================================== */

static double prufer_lower_bound(double k, double kappa, iv rho_iv, int nsteps) {
    iv u0 = iv_log_pos(rho_iv);
    double abk = ab(kappa);
    double u_start = u0.hi;
    double du_init = up(u0.hi - u0.lo);
    double th = dn(-up(0.25 * PI.hi) - up(du_init * up(up(k * rho_iv.hi) + abk)));
    iv ih = divp(I(-u_start), I((double)nsteps));
    iv ih2_half = mulp(I(0.5), mulp(ih, ih));
    iv ih3_sixth = divp(mulp(mulp(ih, ih), ih), I(6.0));
    iv ik = I(k), ikap = I(kappa), iabk = I(abk);

    for (int i = 0; i < nsteps; i++) {
        iv un = add(I(u_start), mulp(I((double)i), ih));
        iv un1 = add(I(u_start), mulp(I((double)(i + 1)), ih));
        if (un1.hi > 0.0) un1.hi = 0.0;
        iv eun = iv_exp_iv(un);
        iv keu = mulp(ik, eun);
        iv En = mulp(ik, iv_exp_d(un1.hi));

        iv s2, c2;
        iv_sincos_d(2.0 * th, &s2, &c2);
        iv s4 = mul(I(2.0), mul(s2, c2));

        iv F = sub(keu, mul(ikap, s2));
        iv F1 = add(sub(keu, mul(I(2.0), mul(ikap, mul(keu, c2)))),
                    mul(mulp(iabk, iabk), s4));
        iv EpK = add(En, iabk);
        iv M2 = add(mulp(En, add(I(1.0), mulp(I(2.0), iabk))),
                    mulp(mulp(I(4.0), iabk), mulp(EpK, EpK)));

        iv next = sub(add(add(I(th), mul(ih, F)), mul(ih2_half, F1)), mulp(ih3_sixth, M2));
        th = next.lo;
    }
    iv uN = add(I(u_start), mulp(I((double)nsteps), ih));
    double uN_err = ab(uN.lo) > ab(uN.hi) ? ab(uN.lo) : ab(uN.hi);
    th = dn(th - up(uN_err * up(k + abk)));
    return th;
}

static double prufer_float_guess(double k, double kappa, double rho) {
    iv u0 = iv_log_d(rho);
    double L = -0.5 * (u0.lo + u0.hi);
    int ns = (int)(16.0 * (k + ab(kappa) + 1.0) * L);
    if (ns < 40) ns = 40;
    double h = L / ns;
    double th = -0.7853981633974483;
    double u = -L;
    for (int i = 0; i < ns; i++) {
        iv e_iv = iv_exp_d(u);
        double eu = 0.5 * (e_iv.lo + e_iv.hi);
        iv s2, c2;
        iv_sincos_d(2.0 * th, &s2, &c2);
        double sv = 0.5 * (s2.lo + s2.hi), cv = 0.5 * (c2.lo + c2.hi);
        double keu = k * eu;
        double f = keu - kappa * sv;
        double f1 = keu - 2.0 * kappa * keu * cv + kappa * kappa * 2.0 * sv * cv;
        th += h * f + 0.5 * h * h * f1;
        u += h;
    }
    return th;
}

static void part3_annuli(void) {
    struct { int rho_pct, kt_pct; int nsteps_base; double pad0; } cases[5] = {
        { 85, 2400, 140, 2e-4 },
        { 70, 1190, 160, 2e-4 },
        { 50, 2015, 260, 2e-4 },
        { 30,  435, 160, 2e-4 },
        { 10, 1085, 800, 1e-4 }
    };
    for (int c = 0; c < 5; c++) {
        iv rho_iv = divp(I((double)cases[c].rho_pct), I(100.0));
        iv ikt = divp(I((double)cases[c].kt_pct), I(100.0));
        double rho_g = 0.01 * cases[c].rho_pct;
        double kt_g = 0.01 * cases[c].kt_pct;
        int nbase = cases[c].nsteps_base;
        iv ikt2 = mulp(ikt, ikt);
        iv R1_lo = I(0.0), R1sq_lo = I(0.0);
        int n_cert = 0;
        int max_ell = (int)kt_g + 3;
        for (int s = -1; s <= 1; s += 2) {
            for (int ell = 0; ell <= max_ell; ell++) {
                double kappa = s * (ell + 0.5);
                double th_g = prufer_float_guess(kt_g, kappa, rho_g);
                int cnt = (int)((th_g - 0.7853981633974483) / 3.141592653589793) + 1;
                if (cnt <= 0) continue;
                for (int j = 0; j < cnt; j++) {
                    double target_g = 0.7853981633974483 + j * 3.141592653589793;
                    double lo = 1e-4, hi = kt_g;
                    for (int it = 0; it < 28; it++) {
                        double mid = 0.5 * (lo + hi);
                        if (prufer_float_guess(mid, kappa, rho_g) < target_g) lo = mid; else hi = mid;
                    }
                    double target_hi = up(0.25 * PI.hi + j * PI.hi);
                    double pad = cases[c].pad0;
                    double k_ub = hi + pad;
                    int certified = 0;
                    for (int tries = 0; tries < 8; tries++) {
                        if (k_ub >= ikt.lo) break;
                        int ns = nbase * (1 + (int)(ab(kappa) / 8.0));
                        if (tries >= 2) ns *= 2;
                        double th_lo = prufer_lower_bound(k_ub, kappa, rho_iv, ns);
                        if (th_lo > target_hi) { certified = 1; break; }
                        pad *= 3.0;
                        k_ub = hi + pad;
                    }
                    if (certified) {
                        iv ikub = I(k_ub);
                        R1_lo = add(R1_lo, sub(ikt, ikub));
                        R1sq_lo = add(R1sq_lo, sub(ikt2, mulp(ikub, ikub)));
                        n_cert++;
                    }
                }
            }
        }
        iv omr2 = sub(I(1.0), mulp(rho_iv, rho_iv));
        iv W1 = divp(mulp(omr2, mulp(ikt2, ikt)), I(12.0));
        iv W1sq = divp(mulp(omr2, mulp(ikt2, ikt2)), I(8.0));
        if (sab_mode == 4 && c == 0) W1 = mulp(W1, divp(I(105.0), I(100.0))); /* sabotage-annulus: inflate W1 by 5% */
        iv d1 = sub(R1_lo, W1);
        iv dsq = sub(R1sq_lo, W1sq);
        if (!(d1.lo > 0.0 && dsq.lo > 0.0)) die("part3 annulus R1 <= W1 or R1sq <= W1sq");
        {
            char bd1[64], br1[64], bsq[64];
            iv rat = divp(R1_lo, W1);
            fmt_lo(bd1, sizeof(bd1), d1.lo, 1000000LL, 6, 1);
            fmt_lo(br1, sizeof(br1), rat.lo, 1000000LL, 6, 0);
            fmt_lo(bsq, sizeof(bsq), dsq.lo, 10000LL, 4, 1);
            printf("PART3 ANNULUS rho=%.2f k=%.2f: cert_roots=%3d  R1-W1>=%s (%a)  R1/W1>=%s  R1sq-W1sq>=%s  PASS\n",
                   rho_g, kt_g, n_cert, bd1, d1.lo, br1, bsq);
        }
    }
}

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IOLBF, 0);
    init_const();
    iv tail_a = divp(I(3.0), I(5.0));
    iv tail_lam = divp(I(9.0), I(10.0));
    if (argc > 1) {
        sab_mode = atoi(argv[1]);
        if (sab_mode == 1) { disk_tail_R1sq(11000.0, tail_a, tail_lam, 60); return 0; }
        if (sab_mode == 2 || sab_mode == 3) { part2_cylinder(); return 0; }
        if (sab_mode == 4) { part3_annuli(); return 0; }
        if (sab_mode == 10) {
            /* Paired unsabotaged control for modes 1..4 at exact same parameters */
            sab_mode = 0;
            disk_tail_R1sq(11000.0, tail_a, tail_lam, 60);
            part2_cylinder();
            part3_annuli();
            printf("CONTROL_PASS\n");
            return 0;
        }
        die("unknown mode");
    }
    printf("=== cert_graphene_mitbag: strict zero-libm C99 interval certificate ===\n");
    {
        char bp_lo[64], bp_hi[64];
        fmt_lo(bp_lo, sizeof(bp_lo), PI.lo, 1000000000000000LL, 15, 0);
        fmt_hi(bp_hi, sizeof(bp_hi), PI.hi, 1000000000000000LL, 15, 0);
        printf("PI in [%s, %s] (%a, %a)\n", bp_lo, bp_hi, PI.lo, PI.hi);
    }
    part1a_disk_roots(700.0);
    part1b_disk_grid();
    disk_tail_R1sq(11000.0, tail_a, tail_lam, 60);
    part2_cylinder();
    part3_annuli();
    printf("ALL_CERTIFICATES_PASS\n");
    return 0;
}
