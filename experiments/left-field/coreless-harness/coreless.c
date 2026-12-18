/*
 * coreless.c -- certified coreless extraction of decimal windows of pi (C / FLINT).
 *
 * Identity given as series "C:X:dr:di" meaning   pi = sum_j C_j arg(X_j - d_j),
 * C_j rational "p/q", X_j = 2^a 5^e, d_j = dr + i di, |d_j| < X_j.
 * (harness.py --emit-c prints this form from a JSON identity file.)
 *
 *   arg(X - d) = -Im sum_m d^m/(m X^m),   n = N - 1,   G_m = 10^n d^m / X^m.
 *
 * HEAD  m <= H (G_m a Gaussian integer): fraction of -C Im(G_m)/m from residues
 *       modulo K = den(C) m.  Vectorised: 16 lanes of doubles, exact FMA mulmod
 *       (K < 2^30), Shamir ladder for 2^A 5^B, then 22-bit limbs of R/K summed
 *       exactly in doubles.  Error < count * 2^-(22 L) for L limbs.
 * TAIL  m > H: -C Im(G_H S), S = sum_{t>=1} y^t/(H+t), y = d/X, as a REAL number:
 *       exact binary splitting of the truncated series, then arb division at
 *       precision bits(G_H) + B + 64.  Forms: when y^r is real (r = 1, 2, 4) the
 *       r-1 nonzero real series sum_v z^v/(A + r v), z = y^r, either "plain" or
 *       Pfaff-transformed (z < 0):  sum_v z^v/(A+rv) = q/((q-p)A) 2F1(1,1;A/r+1;w),
 *       w = z/(z-1) > 0, which converges faster because of the k!/(A/r+1)_k factor;
 *       the cheaper form is chosen from a size estimate.  Otherwise one Gaussian
 *       series ("cplx").  Truncation bounded (4-bit margin) and added to the ball.
 * CERTIFY  the total ball [lo, hi]; window certified iff floor(lo 10^w) ==
 *       floor(hi 10^w); otherwise more limbs / guard bits and retry.
 *
 * Usage: coreless N w SERIES... [--limbs L] [--mode grouped|complex|hyp] [--form auto|plain|pfaff]
 *                               [--scalar-head] [--json]
 *   --mode hyp uses FLINT's arb_hypgeom_sum_fmpq_arb for the plain real series (cross-check).
 * Build: gcc -O3 -march=native -ffp-contract=off coreless.c -lflint -lgmp -lm -o coreless
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/arb.h>
#include <flint/arb_hypgeom.h>

typedef struct {
    long cnum, cden;
    long X; int a, e;
    long dr, di;
    int s, u; long d1r, d1i; int unit;
    int r;
    long H;
} series_t;

static double cpu_now(void) {
    struct timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}
static double wall_now(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* ------------------------------------------------------------------ setup */
static long gcd_l(long a, long b) { if (a < 0) a = -a; if (b < 0) b = -b; while (b) { long t = a % b; a = b; b = t; } return a; }

static void parse_series(series_t *S, const char *arg) {
    char buf[256]; strncpy(buf, arg, 255); buf[255] = 0;
    char *f[4]; int k = 0; char *p = strtok(buf, ":");
    while (p && k < 4) { f[k++] = p; p = strtok(NULL, ":"); }
    if (k != 4) { fprintf(stderr, "bad series %s\n", arg); exit(2); }
    char *sl = strchr(f[0], '/');
    if (sl) { *sl = 0; S->cnum = atol(f[0]); S->cden = atol(sl + 1); } else { S->cnum = atol(f[0]); S->cden = 1; }
    long g = gcd_l(S->cnum, S->cden); S->cnum /= g; S->cden /= g;
    if (S->cden < 0) { S->cden = -S->cden; S->cnum = -S->cnum; }
    S->X = atol(f[1]); S->dr = atol(f[2]); S->di = atol(f[3]);
    long X = S->X; S->a = S->e = 0;
    while (X % 2 == 0) { X /= 2; S->a++; }
    while (X % 5 == 0) { X /= 5; S->e++; }
    if (X != 1) { fprintf(stderr, "X must be 2^a 5^e\n"); exit(2); }
    if ((double)S->dr * S->dr + (double)S->di * S->di >= (double)S->X * S->X) { fprintf(stderr, "|d| >= X\n"); exit(2); }
    long re = S->dr, im = S->di; S->s = 0;
    while (re || im) { if ((re + im) & 1) break; long nr = (re + im) / 2, ni = (im - re) / 2; re = nr; im = ni; S->s++; }
    S->u = 0;
    while ((re || im) && re % 5 == 0 && im % 5 == 0) { re /= 5; im /= 5; S->u++; }
    S->d1r = re; S->d1i = im;
    S->unit = -1;
    if (re == 1 && im == 0) S->unit = 0; else if (re == 0 && im == 1) S->unit = 1;
    else if (re == -1 && im == 0) S->unit = 2; else if (re == 0 && im == -1) S->unit = 3;
    /* smallest r in {1,2,4} with d^r real */
    S->r = 0;
    if (S->di == 0) S->r = 1;
    else if (S->dr == 0) S->r = 2;
    else if (S->dr == S->di || S->dr == -S->di) S->r = 4;
}

static long head_bound(const series_t *S, long n) {
    int a_dec = 2 * S->a > S->s, e_dec = S->e > S->u;
    long H = -1;
    if (!a_dec && !e_dec) { fprintf(stderr, "no decreasing exponent\n"); exit(2); }
    if (a_dec) {
        long h = (2 * n) / (2 * S->a - S->s) + 2;
        while (n - (long)S->a * h + ((long)S->s * h) / 2 < 0) h--;
        H = h;
    }
    if (e_dec) { long h = n / (S->e - S->u); if (H < 0 || h < H) H = h; }
    return H < 0 ? 0 : H;
}

/* ------------------------------------------------------------------ head */
#define LANES 16
static inline double mm(double a, double b, double K, double inv) {
    double h = a * b;
    double l = fma(a, b, -h);
    double q = floor(h * inv);
    double r = fma(-q, K, h) + l;
    r = r < 0 ? r + K : r;
    r = r >= K ? r - K : r;
    return r;
}

/* Adds sum over head terms of floor(2^(22 L) R/K) into acc[0..L-1] (limb i weight 2^(-22(i+1))). */
static long head_series_scalar(const series_t *S, long n, int L, double *acc /* L*LANES */) {
    long H = S->H, count = 0;
    const long cnum = S->cnum, cden = S->cden;
    const int a = S->a, e = S->e, s = S->s, u = S->u, unit = S->unit;
    static const int im0[4] = {0, 1, 0, -1}, im1[4] = {1, 1, -1, -1};
    double Kd[LANES], inv[LANES], x[LANES], cm[LANES], gr[LANES], gi[LANES];
    long Ae[LANES], Be[LANES], mm_[LANES];
    for (long m0 = 1; m0 <= H; m0 += LANES) {
        long maxE = 0, maxM = 0;
        for (int l = 0; l < LANES; l++) {
            long m = m0 + l;
            if (m > H) { Kd[l] = 1; inv[l] = 1; Ae[l] = Be[l] = 0; cm[l] = 0; mm_[l] = 0; continue; }
            long K = cden * m;
            Kd[l] = (double)K; inv[l] = 1.0 / (double)K;
            Ae[l] = n - (long)a * m + ((long)s * m) / 2;
            Be[l] = n - (long)e * m + (long)u * m;
            mm_[l] = m;
            if (Ae[l] > maxE) maxE = Ae[l];
            if (Be[l] > maxE) maxE = Be[l];
            if (m > maxM) maxM = m;
            long sm = (long)s * m;
            if (unit >= 0) {
                int k = (int)(((long)unit * m + sm / 2) & 3);
                int sg = (sm & 1) ? im1[k] : im0[k];
                long c = (-cnum * sg) % K; if (c < 0) c += K;
                cm[l] = (double)c;
                if (sg) count++;
            } else {
                long c = (-cnum) % K; if (c < 0) c += K;
                cm[l] = (double)c; count++;
            }
        }
        /* x = 2^Ae 5^Be mod K, Shamir ladder */
        for (int l = 0; l < LANES; l++) x[l] = Kd[l] > 1 ? 1.0 : 0.0;
        int nb = 0; while ((1L << nb) <= maxE) nb++;
        for (int b = nb - 1; b >= 0; b--) {
            for (int l = 0; l < LANES; l++) x[l] = mm(x[l], x[l], Kd[l], inv[l]);
            for (int l = 0; l < LANES; l++) {
                double c = (1.0 + (double)((Ae[l] >> b) & 1)) * (1.0 + 4.0 * (double)((Be[l] >> b) & 1));
                x[l] = mm(x[l], c, Kd[l], inv[l]);
            }
        }
        if (unit < 0) {
            /* Gaussian d1^m mod K */
            double d1r[LANES], d1i[LANES];
            for (int l = 0; l < LANES; l++) {
                long K = (long)Kd[l];
                long t = S->d1r % K; if (t < 0) t += K; d1r[l] = (double)t;
                t = S->d1i % K; if (t < 0) t += K; d1i[l] = (double)t;
                gr[l] = Kd[l] > 1 ? 1.0 : 0.0; gi[l] = 0.0;
            }
            int mb = 0; while ((1L << mb) <= maxM) mb++;
            for (int b = mb - 1; b >= 0; b--) {
                for (int l = 0; l < LANES; l++) {
                    double t1 = mm(gr[l], gr[l], Kd[l], inv[l]);
                    double t2 = mm(gi[l], gi[l], Kd[l], inv[l]);
                    double t3 = mm(gr[l], gi[l], Kd[l], inv[l]);
                    double nr = t1 - t2; nr = nr < 0 ? nr + Kd[l] : nr;
                    double ni = t3 + t3; ni = ni >= Kd[l] ? ni - Kd[l] : ni;
                    gr[l] = nr; gi[l] = ni;
                }
                for (int l = 0; l < LANES; l++) {
                    if ((mm_[l] >> b) & 1) {
                        double t1 = mm(gr[l], d1r[l], Kd[l], inv[l]);
                        double t2 = mm(gi[l], d1i[l], Kd[l], inv[l]);
                        double t3 = mm(gr[l], d1i[l], Kd[l], inv[l]);
                        double t4 = mm(gi[l], d1r[l], Kd[l], inv[l]);
                        double nr = t1 - t2; nr = nr < 0 ? nr + Kd[l] : nr;
                        double ni = t3 + t4; ni = ni >= Kd[l] ? ni - Kd[l] : ni;
                        gr[l] = nr; gi[l] = ni;
                    }
                }
            }
            /* times i^floor(sm/2) (1+i)^(sm mod 2); take Im */
            for (int l = 0; l < LANES; l++) {
                long m = mm_[l]; if (!m) continue;
                long K = (long)Kd[l];
                long re = (long)gr[l], im = (long)gi[l];
                long sm = (long)s * m; int k = (int)((sm / 2) & 3);
                for (int j = 0; j < k; j++) { long t = re; re = (K - im) % K; im = t; }
                if (sm & 1) { long nr = (re - im) % K, ni = (re + im) % K; if (nr < 0) nr += K; re = nr; im = ni; }
                cm[l] = mm(cm[l], (double)im, Kd[l], inv[l]);
            }
        }
        /* R = cm * x mod K, then limbs */
        for (int l = 0; l < LANES; l++) x[l] = mm(x[l], cm[l], Kd[l], inv[l]);
        for (int i = 0; i < L; i++) {
            for (int l = 0; l < LANES; l++) {
                double t = x[l] * 4194304.0;            /* 2^22, exact: < 2^52 */
                double q = floor(t * inv[l]);
                double rr = fma(-q, Kd[l], t);
                q = rr < 0 ? q - 1 : q; rr = rr < 0 ? rr + Kd[l] : rr;
                q = rr >= Kd[l] ? q + 1 : q; rr = rr >= Kd[l] ? rr - Kd[l] : rr;
                acc[i * LANES + l] += q;
                x[l] = rr;
            }
        }
    }
    return count;
}


/* ------------------------------------------------------------------ head, AVX-512 kernel
 * Same arithmetic as head_series_scalar, 16 lanes (two zmm), zero terms skipped. */
#include <immintrin.h>
typedef struct { __m512d v[2]; } d16;
static inline __m512d vmm(__m512d a, __m512d b, __m512d K, __m512d inv) {
    __m512d h = _mm512_mul_pd(a, b);
    __m512d l = _mm512_fmsub_pd(a, b, h);
    __m512d q = _mm512_roundscale_pd(_mm512_mul_pd(h, inv), _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
    __m512d r = _mm512_add_pd(_mm512_fnmadd_pd(q, K, h), l);
    r = _mm512_mask_add_pd(r, _mm512_cmp_pd_mask(r, _mm512_setzero_pd(), _CMP_LT_OQ), r, K);
    r = _mm512_mask_sub_pd(r, _mm512_cmp_pd_mask(r, K, _CMP_GE_OQ), r, K);
    return r;
}
/* a*b with a*b < 2^53 (b a small constant) */
static inline __m512d vmm_small(__m512d a, __m512d b, __m512d K, __m512d inv) {
    __m512d h = _mm512_mul_pd(a, b);
    __m512d q = _mm512_roundscale_pd(_mm512_mul_pd(h, inv), _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
    __m512d r = _mm512_fnmadd_pd(q, K, h);
    r = _mm512_mask_add_pd(r, _mm512_cmp_pd_mask(r, _mm512_setzero_pd(), _CMP_LT_OQ), r, K);
    r = _mm512_mask_sub_pd(r, _mm512_cmp_pd_mask(r, K, _CMP_GE_OQ), r, K);
    return r;
}

typedef struct {
    double K[LANES], cm[LANES], d1r[LANES], d1i[LANES];
    long Ae[LANES], Be[LANES], m[LANES], rot[LANES];
} lanes_t __attribute__((aligned(64)));

static void kernel16(lanes_t *Ln, int nfill, int L, int gauss, __m512d *acc /* L*2 */) {
    for (int l = nfill; l < LANES; l++) { Ln->K[l] = 3; Ln->cm[l] = 0; Ln->Ae[l] = Ln->Be[l] = 0; Ln->m[l] = 0; Ln->d1r[l] = Ln->d1i[l] = 0; Ln->rot[l] = 0; }
    __m512d K[2], inv[2], x[2];
    __m512i Ae[2], Be[2];
    long maxE = 0, maxM = 0;
    for (int l = 0; l < LANES; l++) { if (Ln->Ae[l] > maxE) maxE = Ln->Ae[l]; if (Ln->Be[l] > maxE) maxE = Ln->Be[l]; if (Ln->m[l] > maxM) maxM = Ln->m[l]; }
    const __m512d one = _mm512_set1_pd(1.0), two = _mm512_set1_pd(2.0), five = _mm512_set1_pd(5.0);
    for (int h = 0; h < 2; h++) {
        K[h] = _mm512_loadu_pd(Ln->K + 8 * h);
        inv[h] = _mm512_div_pd(one, K[h]);
        Ae[h] = _mm512_loadu_si512((void *)(Ln->Ae + 8 * h));
        Be[h] = _mm512_loadu_si512((void *)(Ln->Be + 8 * h));
        x[h] = one;
    }
    int nb = 0; while ((1L << nb) <= maxE) nb++;
    for (int b = nb - 1; b >= 0; b--) {
        __m512i bit = _mm512_set1_epi64(1L << b);
        for (int h = 0; h < 2; h++) {
            x[h] = vmm(x[h], x[h], K[h], inv[h]);
            __m512d c = _mm512_mask_blend_pd(_mm512_test_epi64_mask(Ae[h], bit), one, two);
            c = _mm512_mask_mul_pd(c, _mm512_test_epi64_mask(Be[h], bit), c, five);
            x[h] = vmm_small(x[h], c, K[h], inv[h]);
        }
    }
    __m512d cm[2];
    for (int h = 0; h < 2; h++) cm[h] = _mm512_loadu_pd(Ln->cm + 8 * h);
    if (gauss) {
        __m512d gr[2], gi[2], dr[2], di[2];
        __m512i mv[2];
        for (int h = 0; h < 2; h++) {
            gr[h] = one; gi[h] = _mm512_setzero_pd();
            dr[h] = _mm512_loadu_pd(Ln->d1r + 8 * h); di[h] = _mm512_loadu_pd(Ln->d1i + 8 * h);
            mv[h] = _mm512_loadu_si512((void *)(Ln->m + 8 * h));
        }
        int mb = 0; while ((1L << mb) <= maxM) mb++;
        for (int b = mb - 1; b >= 0; b--) {
            __m512i bit = _mm512_set1_epi64(1L << b);
            for (int h = 0; h < 2; h++) {
                __m512d t1 = vmm(gr[h], gr[h], K[h], inv[h]);
                __m512d t2 = vmm(gi[h], gi[h], K[h], inv[h]);
                __m512d t3 = vmm(gr[h], gi[h], K[h], inv[h]);
                __m512d nr = _mm512_sub_pd(t1, t2);
                nr = _mm512_mask_add_pd(nr, _mm512_cmp_pd_mask(nr, _mm512_setzero_pd(), _CMP_LT_OQ), nr, K[h]);
                __m512d ni = _mm512_add_pd(t3, t3);
                ni = _mm512_mask_sub_pd(ni, _mm512_cmp_pd_mask(ni, K[h], _CMP_GE_OQ), ni, K[h]);
                __mmask8 mk = _mm512_test_epi64_mask(mv[h], bit);
                __m512d u1 = vmm(nr, dr[h], K[h], inv[h]);
                __m512d u2 = vmm(ni, di[h], K[h], inv[h]);
                __m512d u3 = vmm(nr, di[h], K[h], inv[h]);
                __m512d u4 = vmm(ni, dr[h], K[h], inv[h]);
                __m512d pr = _mm512_sub_pd(u1, u2);
                pr = _mm512_mask_add_pd(pr, _mm512_cmp_pd_mask(pr, _mm512_setzero_pd(), _CMP_LT_OQ), pr, K[h]);
                __m512d pi = _mm512_add_pd(u3, u4);
                pi = _mm512_mask_sub_pd(pi, _mm512_cmp_pd_mask(pi, K[h], _CMP_GE_OQ), pi, K[h]);
                gr[h] = _mm512_mask_blend_pd(mk, nr, pr);
                gi[h] = _mm512_mask_blend_pd(mk, ni, pi);
            }
        }
        /* rotation i^floor(sm/2) (1+i)^(sm mod 2), then Im: scalar per lane (cheap) */
        double grs[LANES], gis[LANES];
        for (int h = 0; h < 2; h++) { _mm512_storeu_pd(grs + 8 * h, gr[h]); _mm512_storeu_pd(gis + 8 * h, gi[h]); }
        for (int l = 0; l < LANES; l++) {
            long Kl = (long)Ln->K[l], re = (long)grs[l], im = (long)gis[l];
            int k = (int)(Ln->rot[l] >> 1) & 3;
            for (int j = 0; j < k; j++) { long t = re; re = (Kl - im) % Kl; im = t; }
            if (Ln->rot[l] & 1) { long nr = (re - im) % Kl, ni = (re + im) % Kl; if (nr < 0) nr += Kl; re = nr; im = ni; }
            gis[l] = (double)im;
        }
        for (int h = 0; h < 2; h++) cm[h] = vmm(cm[h], _mm512_loadu_pd(gis + 8 * h), K[h], inv[h]);
    }
    for (int h = 0; h < 2; h++) x[h] = vmm(x[h], cm[h], K[h], inv[h]);
    const __m512d s22 = _mm512_set1_pd(4194304.0);
    for (int i = 0; i < L; i++) {
        for (int h = 0; h < 2; h++) {
            __m512d t = _mm512_mul_pd(x[h], s22);
            __m512d q = _mm512_roundscale_pd(_mm512_mul_pd(t, inv[h]), _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC);
            __m512d r = _mm512_fnmadd_pd(q, K[h], t);
            __mmask8 mn = _mm512_cmp_pd_mask(r, _mm512_setzero_pd(), _CMP_LT_OQ);
            r = _mm512_mask_add_pd(r, mn, r, K[h]); q = _mm512_mask_sub_pd(q, mn, q, one);
            __mmask8 mg = _mm512_cmp_pd_mask(r, K[h], _CMP_GE_OQ);
            r = _mm512_mask_sub_pd(r, mg, r, K[h]); q = _mm512_mask_add_pd(q, mg, q, one);
            acc[2 * i + h] = _mm512_add_pd(acc[2 * i + h], q);
            x[h] = r;
        }
    }
}

static long head_series(const series_t *S, long n, int L, double *accout /* L*LANES */) {
    long H = S->H, count = 0;
    const long cnum = S->cnum, cden = S->cden;
    const int a = S->a, e = S->e, s = S->s, u = S->u, unit = S->unit;
    static const int im0[4] = {0, 1, 0, -1}, im1[4] = {1, 1, -1, -1};
    __m512d *acc = aligned_alloc(64, sizeof(__m512d) * 2 * L);
    for (int i = 0; i < 2 * L; i++) acc[i] = _mm512_setzero_pd();
    lanes_t Ln; int f = 0;
    for (long m = 1; m <= H; m++) {
        long K = cden * m, sm = (long)s * m;
        long c;
        if (unit >= 0) {
            int k = (int)(((long)unit * m + sm / 2) & 3);
            int sg = (sm & 1) ? im1[k] : im0[k];
            if (!sg) continue;
            c = (-cnum * sg) % K;
        } else {
            c = (-cnum) % K;
            long t = S->d1r % K; if (t < 0) t += K; Ln.d1r[f] = (double)t;
            t = S->d1i % K; if (t < 0) t += K; Ln.d1i[f] = (double)t;
            Ln.rot[f] = sm;
        }
        if (c < 0) c += K;
        Ln.K[f] = (double)K; Ln.cm[f] = (double)c; Ln.m[f] = m;
        Ln.Ae[f] = n - (long)a * m + sm / 2;
        Ln.Be[f] = n - (long)e * m + (long)u * m;
        count++;
        if (++f == LANES) { kernel16(&Ln, f, L, unit < 0, acc); f = 0; }
    }
    if (f) kernel16(&Ln, f, L, unit < 0, acc);
    for (int i = 0; i < L; i++) {
        double tmp[LANES];
        _mm512_storeu_pd(tmp, acc[2 * i]); _mm512_storeu_pd(tmp + 8, acc[2 * i + 1]);
        for (int l = 0; l < LANES; l++) accout[i * LANES + l] += tmp[l];
    }
    free(acc);
    return count;
}

/* ------------------------------------------------------------------ Gaussian fmpz helpers */
static void gmul_fmpz(fmpz_t rr, fmpz_t ri, const fmpz_t ar, const fmpz_t ai, const fmpz_t br, const fmpz_t bi) {
    fmpz_t k1, k2, k3, t;
    fmpz_init(k1); fmpz_init(k2); fmpz_init(k3); fmpz_init(t);
    fmpz_add(t, ar, ai); fmpz_mul(k1, br, t);          /* c(a+b) */
    fmpz_sub(t, bi, br); fmpz_mul(k2, ar, t);          /* a(d-c) */
    fmpz_add(t, br, bi); fmpz_mul(k3, ai, t);          /* b(c+d) */
    fmpz_sub(rr, k1, k3); fmpz_add(ri, k1, k2);
    fmpz_clear(k1); fmpz_clear(k2); fmpz_clear(k3); fmpz_clear(t);
}
static void gpow_fmpz(fmpz_t rr, fmpz_t ri, long dr, long di, ulong e) {
    fmpz_t br, bi; fmpz_init_set_si(br, dr); fmpz_init_set_si(bi, di);
    fmpz_one(rr); fmpz_zero(ri);
    while (e) {
        if (e & 1) gmul_fmpz(rr, ri, rr, ri, br, bi);
        e >>= 1;
        if (e) gmul_fmpz(br, bi, br, bi, br, bi);
    }
    fmpz_clear(br); fmpz_clear(bi);
}

/* G = 10^n d^H / X^H (exact) */
static void compute_G(fmpz_t Gr, fmpz_t Gi, const series_t *S, long n) {
    long H = S->H;
    gpow_fmpz(Gr, Gi, S->dr, S->di, H);
    long p2 = n - (long)S->a * H, p5 = n - (long)S->e * H;
    if (p2 >= 0) { fmpz_mul_2exp(Gr, Gr, p2); fmpz_mul_2exp(Gi, Gi, p2); }
    else { fmpz_tdiv_q_2exp(Gr, Gr, -p2); fmpz_tdiv_q_2exp(Gi, Gi, -p2); }  /* exact by head criterion */
    fmpz_t f; fmpz_init(f);
    if (p5 >= 0) { fmpz_ui_pow_ui(f, 5, p5); fmpz_mul(Gr, Gr, f); fmpz_mul(Gi, Gi, f); }
    else { fmpz_ui_pow_ui(f, 5, -p5); fmpz_divexact(Gr, Gr, f); fmpz_divexact(Gi, Gi, f); }
    fmpz_clear(f);
}

/* ------------------------------------------------------------------ binary splitting (real) */
typedef struct { long p; fmpz_t q; long A, r; long nc; long clen[128]; fmpz cq[128]; fmpz cp[128]; } rctx_t;
static const fmpz *qpow(rctx_t *c, long len) {
    for (long i = 0; i < c->nc; i++) if (c->clen[i] == len) return &c->cq[i];
    long i = c->nc++;
    c->clen[i] = len; fmpz_init(&c->cq[i]); fmpz_init(&c->cp[i]);
    fmpz_pow_ui(&c->cq[i], c->q, len);
    fmpz_set_si(&c->cp[i], c->p); fmpz_pow_ui(&c->cp[i], &c->cp[i], len);
    return &c->cq[i];
}
static const fmpz *ppow(rctx_t *c, long len) { qpow(c, len); for (long i = 0; i < c->nc; i++) if (c->clen[i] == len) return &c->cp[i]; return NULL; }

#define LEAF 16
/* V(l,rr) = sum_{v=l}^{rr-1} (p/q)^(v-l) / (A + r v) = N / (Bm q^(len-1)) */
static void bs_real(fmpz_t Bm, fmpz_t N, long l, long rr, rctx_t *c) {
    if (rr - l <= LEAF) {
        fmpz_t Qp, t; fmpz_init(Qp); fmpz_init(t);
        fmpz_set_si(Bm, c->A + c->r * (rr - 1)); fmpz_one(N); fmpz_set(Qp, c->q);
        for (long v = rr - 2; v >= l; v--) {
            long b = c->A + c->r * v;
            fmpz_mul(t, Bm, Qp);
            fmpz_mul_si(N, N, c->p * b);
            fmpz_add(N, N, t);
            fmpz_mul_si(Bm, Bm, b);
            if (v > l) fmpz_mul(Qp, Qp, c->q);
        }
        fmpz_clear(Qp); fmpz_clear(t);
        return;
    }
    long mid = l + (rr - l) / 2;
    fmpz_t B2, N2, f; fmpz_init(B2); fmpz_init(N2); fmpz_init(f);
    bs_real(Bm, N, l, mid, c);
    bs_real(B2, N2, mid, rr, c);
    fmpz_mul(f, B2, qpow(c, rr - mid));
    fmpz_mul(N, N, f);                              /* N1 B2 q^len2 */
    if (c->p == 1 || (c->p == -1 && ((mid - l) & 1) == 0)) fmpz_set(f, Bm);
    else if (c->p == -1) fmpz_neg(f, Bm);
    else fmpz_mul(f, Bm, ppow(c, mid - l));
    fmpz_addmul(N, f, N2);                          /* + p^len1 B1 N2 */
    fmpz_mul(Bm, Bm, B2);
    fmpz_clear(B2); fmpz_clear(N2); fmpz_clear(f);
}

/* ------------------------------------------------------------------ binary splitting (hypergeometric PQT, Pfaff form) */
/* f_j = P(j)/Q(j), P(j) = (j+1) r pw, Q(j) = qw (A + r (j+1));  T/Q = sum_{k=l}^{rr-1} prod_{j=l}^{k} f_j */
typedef struct { long r, pw, A; ulong qw; } pctx_t;
static void bs_pqt(fmpz_t P, fmpz_t Q, fmpz_t T, long l, long rr, const pctx_t *c) {
    if (rr - l <= LEAF) {
        fmpz_t q; fmpz_init(q);
        for (long k = l; k < rr; k++) {
            long pk = (k + 1) * c->r * c->pw;
            fmpz_set_ui(q, c->qw); fmpz_mul_ui(q, q, (ulong)(c->A + c->r * (k + 1)));
            if (k == l) { fmpz_set_si(P, pk); fmpz_set(Q, q); fmpz_set_si(T, pk); }
            else { fmpz_mul(T, T, q); fmpz_mul_si(P, P, pk); fmpz_add(T, T, P); fmpz_mul(Q, Q, q); }
        }
        fmpz_clear(q);
        return;
    }
    long mid = l + (rr - l) / 2;
    fmpz_t P2, Q2, T2; fmpz_init(P2); fmpz_init(Q2); fmpz_init(T2);
    bs_pqt(P, Q, T, l, mid, c);
    bs_pqt(P2, Q2, T2, mid, rr, c);
    fmpz_mul(T, T, Q2);
    fmpz_mul(T2, T2, P);
    fmpz_add(T, T, T2);
    fmpz_mul(Q, Q, Q2);
    fmpz_mul(P, P, P2);
    fmpz_clear(P2); fmpz_clear(Q2); fmpz_clear(T2);
}

/* ------------------------------------------------------------------ binary splitting (Gaussian) */
typedef struct { long pr, pi; long q; long H; long nc; long clen[128]; fmpz cq[128]; fmpz cpr[128]; fmpz cpi[128]; } cctx_t;
static long cidx(cctx_t *c, long len) {
    for (long i = 0; i < c->nc; i++) if (c->clen[i] == len) return i;
    long i = c->nc++;
    c->clen[i] = len; fmpz_init(&c->cq[i]); fmpz_init(&c->cpr[i]); fmpz_init(&c->cpi[i]);
    fmpz_ui_pow_ui(&c->cq[i], c->q, len);
    gpow_fmpz(&c->cpr[i], &c->cpi[i], c->pr, c->pi, len);
    return i;
}
/* V(l,rr) = sum_{t=l}^{rr-1} (p/q)^(t-l+1)/(H+t) = N/(Bm q^len) */
static void bs_cplx(fmpz_t Bm, fmpz_t Nr, fmpz_t Ni, long l, long rr, cctx_t *c) {
    if (rr - l <= LEAF) {
        /* sequential from the right: V(t,rr) = y/(H+t) + y V(t+1,rr)
           N = p (B' q^len' + (H+t) N'),  Bm = (H+t) B' */
        fmpz_t Qp, t, u; fmpz_init(Qp); fmpz_init(t); fmpz_init(u);
        fmpz_set_si(Bm, c->H + rr - 1); fmpz_set_si(Nr, c->pr); fmpz_set_si(Ni, c->pi);
        fmpz_set_ui(Qp, c->q);
        for (long tt = rr - 2; tt >= l; tt--) {
            long b = c->H + tt;
            fmpz_mul(t, Bm, Qp);                    /* B' q^len' */
            fmpz_mul_si(Nr, Nr, b); fmpz_mul_si(Ni, Ni, b);
            fmpz_add(Nr, Nr, t);                    /* (B' q^len' + b N') */
            /* times p */
            fmpz_mul_si(t, Nr, c->pr); fmpz_mul_si(u, Ni, c->pi); fmpz_sub(t, t, u);
            fmpz_mul_si(u, Nr, c->pi); fmpz_addmul_si(u, Ni, c->pr);
            fmpz_swap(Nr, t); fmpz_swap(Ni, u);
            fmpz_mul_si(Bm, Bm, b);
            if (tt > l) fmpz_mul_ui(Qp, Qp, c->q);
        }
        fmpz_clear(Qp); fmpz_clear(t); fmpz_clear(u);
        return;
    }
    long mid = l + (rr - l) / 2;
    fmpz_t B2, N2r, N2i, f, tr, ti; fmpz_init(B2); fmpz_init(N2r); fmpz_init(N2i); fmpz_init(f); fmpz_init(tr); fmpz_init(ti);
    bs_cplx(Bm, Nr, Ni, l, mid, c);
    bs_cplx(B2, N2r, N2i, mid, rr, c);
    long i2 = cidx(c, rr - mid), i1 = cidx(c, mid - l);
    fmpz_mul(f, B2, &c->cq[i2]);
    fmpz_mul(Nr, Nr, f); fmpz_mul(Ni, Ni, f);
    fmpz_mul(f, Bm, &c->cpr[i1]); fmpz_mul(tr, Bm, &c->cpi[i1]);     /* p^len1 B1 */
    gmul_fmpz(f, tr, f, tr, N2r, N2i);
    fmpz_add(Nr, Nr, f); fmpz_add(Ni, Ni, tr);
    fmpz_mul(Bm, Bm, B2);
    fmpz_clear(B2); fmpz_clear(N2r); fmpz_clear(N2i); fmpz_clear(f); fmpz_clear(tr); fmpz_clear(ti);
}

/* ------------------------------------------------------------------ tail */
typedef struct { double t_bs, t_fin; long terms; long top_bits; long G_bits; long prec; int nsub; char form[8]; } tstat_t;
static int g_mode = 0;   /* 0 grouped, 1 complex, 2 hyp (FLINT hypgeom sum for grouped series) */
static int g_form = 0;   /* grouped series: 0 auto, 1 plain, 2 pfaff */
static int g_scalar_head = 0;

/* log2 of t_{K} = prod_{j<K} f_j for the Pfaff series (beta = A/r) */
static double pfaff_log2_term(long K, double beta, double l2w) {
    return (lgamma((double)K + 1.0) - lgamma(beta + 1.0 + K) + lgamma(beta + 1.0)) / M_LN2 + K * l2w;
}

/* res = tail value of series S (a ball), absolute accuracy ~2^-B */
static void tail_series(arb_t res, const series_t *S, long n, long B, tstat_t *st) {
    fmpz_t Gr, Gi; fmpz_init(Gr); fmpz_init(Gi);
    compute_G(Gr, Gi, S, n);
    long Gbits = FLINT_MAX(fmpz_bits(Gr), fmpz_bits(Gi)) + 1;
    st->G_bits = Gbits;
    long prec = Gbits + B + 64;
    st->prec = prec;
    double lC = log2(fabs((double)S->cnum)) - log2((double)S->cden);
    arb_zero(res);
    arb_t t, u; arb_init(t); arb_init(u);
    st->terms = 0; st->top_bits = 0; st->t_bs = st->t_fin = 0; st->nsub = 0; strcpy(st->form, "?");
    if (g_mode != 1 && S->r) {
        int r = S->r;
        fmpz_t dr_, di_, X_r, gr_, gi_, tmpr, tmpi, g, qpw;
        fmpz_init(dr_); fmpz_init(di_); fmpz_init(X_r); fmpz_init(gr_); fmpz_init(gi_); fmpz_init(tmpr); fmpz_init(tmpi); fmpz_init(g); fmpz_init(qpw);
        gpow_fmpz(dr_, di_, S->dr, S->di, r);         /* d^r real */
        long dpr = fmpz_get_si(dr_);
        fmpz_ui_pow_ui(X_r, S->X, r);
        fmpz_set_si(g, dpr); fmpz_gcd(g, g, X_r);
        long p = dpr / fmpz_get_si(g);
        rctx_t *c = calloc(1, sizeof(rctx_t));
        fmpz_init(c->q); fmpz_divexact(c->q, X_r, g); c->p = p; c->r = r;
        double l2q = fmpz_dlog(c->q) / M_LN2;
        double lz = log2(fabs((double)p)) - l2q;                          /* log2 |z| < 0 */
        double qd = fmpz_get_d(c->q);
        double l1mz = log2(1.0 - fabs((double)p) / qd);                    /* log2(1-|z|) */
        /* Pfaff: w = -p/(q-p) = pw/qw */
        long pw = -p; ulong qw = (ulong)(fmpz_get_si(c->q) - p);
        int pfaff_ok = fmpz_bits(c->q) < 62 && pw > 0;                     /* w > 0: z < 0 */
        double l2w = pfaff_ok ? log2((double)pw) - log2((double)qw) : 0;
        fmpz_set(gr_, Gr); fmpz_set(gi_, Gi);
        for (int rho = 1; rho <= r; rho++) {
            fmpz_set_si(tmpr, S->dr); fmpz_set_si(tmpi, S->di);
            gmul_fmpz(gr_, gi_, gr_, gi_, tmpr, tmpi);                    /* G d^rho */
            if (fmpz_is_zero(gi_)) continue;
            long A = S->H + rho;
            c->A = A;
            st->nsub++;
            /* coefficient of S_rho: -C Im(G d^rho) / X^rho */
            double lcoef = lC + (double)fmpz_bits(gi_) - rho * log2((double)S->X);
            /* plain: |coef| |z|^V / ((1-|z|)(A + rV)) <= 2^-(B+4) */
            long V = (long)ceil((lcoef + B + 4 - l1mz - log2((double)A)) / (-lz));
            if (V < 1) V = 1;
            /* pfaff: S_rho = q/((q-p) A) sum_k t_k ; tail after k<=K: <= t_{K+1}/(1-w) */
            long K = 0; double cost_plain, cost_pfaff = 1e300;
            cost_plain = V * (2.0 * log2((double)A + (double)r * V) + l2q);
            if (pfaff_ok) {
                double beta = (double)A / r;
                double base = lcoef + log2(qd / ((qd - p) * (double)A)) - log2(1.0 - (double)pw / qw);
                long lo = 1, hi = 2;
                while (base + pfaff_log2_term(hi + 1, beta, l2w) > -(double)B - 4) hi *= 2;
                while (lo < hi) { long mdl = (lo + hi) / 2; if (base + pfaff_log2_term(mdl + 1, beta, l2w) > -(double)B - 4) lo = mdl + 1; else hi = mdl; }
                K = lo;
                cost_pfaff = K * (log2((double)r * K * pw) + 2.0 * log2((double)qw * ((double)A + (double)r * K)));
            }
            int use_pfaff = pfaff_ok && (g_form == 2 || (g_form == 0 && cost_pfaff < cost_plain));
            double t0 = cpu_now();
            if (g_mode == 2) {
                strcpy(st->form, "flint");
                fmpq_t aa, bb; fmpq_init(aa); fmpq_init(bb);
                fmpq_set_si(aa, A, r); fmpq_set_si(bb, A + r, r);
                arb_t zz; arb_init(zz);
                int recip = (p == 1 || p == -1);
                if (recip) { arb_set_fmpz(zz, c->q); arb_div_si(zz, zz, p, prec); }
                else { arb_set_si(zz, p); arb_div_fmpz(zz, zz, c->q, prec); }
                arb_hypgeom_sum_fmpq_arb(t, aa, 1, bb, 1, zz, recip, V, prec);
                arb_div_si(t, t, A, prec);
                arb_clear(zz); fmpq_clear(aa); fmpq_clear(bb);
                st->t_bs += cpu_now() - t0; t0 = cpu_now();
                st->terms += V;
            } else if (use_pfaff) {
                strcpy(st->form, "pfaff");
                pctx_t pc = { r, pw, A, qw };
                fmpz_t P, Q, T; fmpz_init(P); fmpz_init(Q); fmpz_init(T);
                bs_pqt(P, Q, T, 0, K, &pc);
                st->t_bs += cpu_now() - t0; t0 = cpu_now();
                st->top_bits += fmpz_bits(P) + fmpz_bits(Q) + fmpz_bits(T);
                arb_set_round_fmpz(t, T, prec);
                arb_set_round_fmpz(u, Q, prec);
                arb_div(t, t, u, prec);
                arb_add_ui(t, t, 1, prec);                                /* sum_{k=0}^{K} t_k */
                arb_mul_fmpz(t, t, c->q, prec);
                fmpz_set(tmpr, c->q); fmpz_sub_si(tmpr, tmpr, p); fmpz_mul_si(tmpr, tmpr, A);
                arb_div_fmpz(t, t, tmpr, prec);
                fmpz_clear(P); fmpz_clear(Q); fmpz_clear(T);
                st->terms += K;
            } else {
                strcpy(st->form, "plain");
                fmpz_t Bm, N; fmpz_init(Bm); fmpz_init(N);
                bs_real(Bm, N, 0, V, c);
                st->t_bs += cpu_now() - t0; t0 = cpu_now();
                st->top_bits += fmpz_bits(Bm) + fmpz_bits(N);
                fmpz_pow_ui(qpw, c->q, V - 1);
                arb_set_round_fmpz(t, N, prec);
                arb_set_round_fmpz(u, Bm, prec);
                arb_mul_fmpz(u, u, qpw, prec);
                arb_div(t, t, u, prec);
                fmpz_clear(Bm); fmpz_clear(N);
                st->terms += V;
            }
            arb_mul_fmpz(t, t, gi_, prec);
            arb_mul_si(t, t, -S->cnum, prec);
            fmpz_ui_pow_ui(tmpr, S->X, rho);
            fmpz_mul_si(tmpr, tmpr, S->cden);
            arb_div_fmpz(t, t, tmpr, prec);
            arb_add_error_2exp_si(t, -B);              /* truncation */
            arb_add(res, res, t, prec);
            st->t_fin += cpu_now() - t0;
        }
        for (long i = 0; i < c->nc; i++) { fmpz_clear(&c->cq[i]); fmpz_clear(&c->cp[i]); }
        fmpz_clear(c->q); free(c);
        fmpz_clear(dr_); fmpz_clear(di_); fmpz_clear(X_r); fmpz_clear(gr_); fmpz_clear(gi_); fmpz_clear(tmpr); fmpz_clear(tmpi); fmpz_clear(g); fmpz_clear(qpw);
    } else {
        /* general: S = sum_{t=1}^T y^t/(H+t) */
        strcpy(st->form, "cplx");
        double d2 = (double)S->dr * S->dr + (double)S->di * S->di;
        double ly = 0.5 * log2(d2) - log2((double)S->X);
        double rd = ceil(sqrt(d2)); if (rd * rd < d2) rd += 1;
        if (S->X <= rd) { fprintf(stderr, "|d| too close to X\n"); exit(2); }
        double l1my = log2((S->X - rd) / (double)S->X);
        double lcoef = lC + (double)Gbits;
        long T = (long)ceil((lcoef + B + 4 - l1my - log2((double)S->H + 1)) / (-ly));
        if (T < 1) T = 1;
        cctx_t *c = calloc(1, sizeof(cctx_t));
        c->pr = S->dr; c->pi = S->di; c->q = S->X; c->H = S->H;
        double t0 = cpu_now();
        fmpz_t Bm, Nr, Ni, qpw; fmpz_init(Bm); fmpz_init(Nr); fmpz_init(Ni); fmpz_init(qpw);
        bs_cplx(Bm, Nr, Ni, 1, T + 1, c);
        st->t_bs += cpu_now() - t0;
        t0 = cpu_now();
        st->top_bits += fmpz_bits(Bm) + fmpz_bits(Nr) + fmpz_bits(Ni);
        st->nsub = 1;
        /* Im(G N) / (Bm X^T) */
        arb_t nr, ni; arb_init(nr); arb_init(ni);
        arb_set_round_fmpz(nr, Nr, prec); arb_set_round_fmpz(ni, Ni, prec);
        arb_mul_fmpz(nr, nr, Gi, prec); arb_mul_fmpz(ni, ni, Gr, prec);
        arb_add(t, nr, ni, prec);
        fmpz_ui_pow_ui(qpw, S->X, T);
        arb_set_round_fmpz(u, Bm, prec);
        arb_mul_fmpz(u, u, qpw, prec);
        arb_div(t, t, u, prec);
        arb_mul_si(t, t, -S->cnum, prec);
        arb_div_si(t, t, S->cden, prec);
        arb_add_error_2exp_si(t, -B);
        arb_add(res, res, t, prec);
        st->t_fin += cpu_now() - t0;
        st->terms = T;
        arb_clear(nr); arb_clear(ni);
        fmpz_clear(Bm); fmpz_clear(Nr); fmpz_clear(Ni); fmpz_clear(qpw);
        for (long i = 0; i < c->nc; i++) { fmpz_clear(&c->cq[i]); fmpz_clear(&c->cpr[i]); fmpz_clear(&c->cpi[i]); }
        free(c);
    }
    arb_clear(t); arb_clear(u);
    fmpz_clear(Gr); fmpz_clear(Gi);
}

/* ------------------------------------------------------------------ main */
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: coreless N w C:X:dr:di ... [--limbs L] [--mode grouped|complex|hyp] [--json]\n"); return 2; }
    long N = atol(argv[1]); int w = atoi(argv[2]);
    series_t S[16]; int ns = 0; int L = 6; int json = 0;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "--limbs")) L = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mode")) { i++; g_mode = !strcmp(argv[i], "complex") ? 1 : !strcmp(argv[i], "hyp") ? 2 : 0; }
        else if (!strcmp(argv[i], "--json")) json = 1;
        else if (!strcmp(argv[i], "--scalar-head")) g_scalar_head = 1;
        else if (!strcmp(argv[i], "--form")) { i++; g_form = !strcmp(argv[i], "plain") ? 1 : !strcmp(argv[i], "pfaff") ? 2 : 0; }
        else parse_series(&S[ns++], argv[i]);
    }
    long n = N - 1;
    double w0 = wall_now(), c0 = cpu_now();
    double t_head = 0, t_tail = 0;
    tstat_t st[16];
    int tries = 0; char window[64];
    for (;;) {
        tries++;
        long B = 22L * L;
        double h0 = cpu_now();
        double *acc = calloc((size_t)L * LANES, sizeof(double));
        long count = 0;
        for (int j = 0; j < ns; j++) {
            S[j].H = head_bound(&S[j], n);
            if ((double)S[j].cden * S[j].H >= 1073741824.0) { fprintf(stderr, "K too large\n"); return 2; }
            if (getenv("CORELESS_DEBUG")) {
                double *a2 = calloc((size_t)L * LANES, sizeof(double));
                head_series(&S[j], n, L, a2);
                double fr = 0; for (int i = L - 1; i >= 0; i--) { double sacc = 0; for (int l = 0; l < LANES; l++) sacc += a2[i * LANES + l]; fr = fmod((fr + sacc) / 4194304.0, 1048576.0); }
                arb_t tj; arb_init(tj); tstat_t s0; tail_series(tj, &S[j], n, B + 8, &s0);
                arb_t fl; arb_init(fl); arb_floor(fl, tj, s0.prec); arb_sub(tj, tj, fl, s0.prec);
                fprintf(stderr, "DEBUG X=%ld H=%ld head frac %.15f tail frac %.15f\n", S[j].X, S[j].H, fmod(fr, 1.0), arf_get_d(arb_midref(tj), ARF_RND_NEAR));
                arb_clear(tj); arb_clear(fl); free(a2);
            }
            count += g_scalar_head ? head_series_scalar(&S[j], n, L, acc) : head_series(&S[j], n, L, acc);
        }
        fmpz_t F, f; fmpz_init(F); fmpz_init(f);
        for (int i = 0; i < L; i++) {
            double sacc = 0; for (int l = 0; l < LANES; l++) sacc += acc[i * LANES + l];   /* exact: < 2^53 */
            fmpz_set_d(f, sacc);
            fmpz_mul_2exp(F, F, 22);
            fmpz_add(F, F, f);
        }
        free(acc);
        t_head += cpu_now() - h0;
        double t0 = cpu_now();
        arb_t tot, tj; arb_init(tot); arb_init(tj);
        long prec = 64;
        for (int j = 0; j < ns; j++) {
            tail_series(tj, &S[j], n, B + 8, &st[j]);
            if (st[j].prec > prec) prec = st[j].prec;
            arb_add(tot, tot, tj, prec);
        }
        t_tail += cpu_now() - t0;
        /* add head: F 2^-B + [0, count 2^-B] */
        arb_set_fmpz(tj, F); arb_mul_2exp_si(tj, tj, -B);
        arb_add(tot, tot, tj, prec);
        arb_set_si(tj, count); arb_mul_2exp_si(tj, tj, -B - 1);   /* midpoint shift count/2 */
        arb_add(tot, tot, tj, prec);
        arb_add_error_2exp_si(tot, FLINT_BIT_COUNT(count) - B - 1);   /* radius >= count/2 */
        /* window check */
        arf_t lo, hi; arf_init(lo); arf_init(hi);
        arb_get_lbound_arf(lo, tot, prec + 64); arb_get_ubound_arf(hi, tot, prec + 64);
        fmpz_t p10, wl, wh; fmpz_init(p10); fmpz_init(wl); fmpz_init(wh);
        fmpz_ui_pow_ui(p10, 10, w);
        arf_mul_fmpz(lo, lo, p10, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_mul_fmpz(hi, hi, p10, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_get_fmpz(wl, lo, ARF_RND_FLOOR); arf_get_fmpz(wh, hi, ARF_RND_FLOOR);
        int ok = fmpz_equal(wl, wh);
        if (ok) {
            fmpz_fdiv_r(wl, wl, p10);
            char *s = fmpz_get_str(NULL, 10, wl);
            int len = strlen(s); memset(window, '0', w); memcpy(window + w - len, s, len); window[w] = 0; flint_free(s);
        }
        arf_clear(lo); arf_clear(hi); fmpz_clear(p10); fmpz_clear(wl); fmpz_clear(wh);
        arb_clear(tot); arb_clear(tj); fmpz_clear(F); fmpz_clear(f);
        if (ok) break;
        fprintf(stderr, "carry-proximity at %ld limbs; retrying with more\n", (long)L);
        L += 3;
        if (tries > 6) { fprintf(stderr, "failed to certify\n"); return 3; }
    }
    double wall = wall_now() - w0, cpu = cpu_now() - c0;
    if (json) {
        printf("{\"N\":%ld,\"w\":%d,\"window\":\"%s\",\"tries\":%d,\"limbs\":%d,\"cpu\":%.4f,\"wall\":%.4f,\"head\":%.4f,\"tail\":%.4f,\"series\":[",
               N, w, window, tries, L, cpu, wall, t_head, t_tail);
        for (int j = 0; j < ns; j++)
            printf("%s{\"X\":%ld,\"d\":[%ld,%ld],\"H\":%ld,\"form\":\"%s\",\"nsub\":%d,\"G_bits\":%ld,\"prec\":%ld,\"terms\":%ld,\"top_bits\":%ld,\"bs\":%.4f,\"fin\":%.4f}",
                   j ? "," : "", S[j].X, S[j].dr, S[j].di, S[j].H, st[j].form, st[j].nsub, st[j].G_bits, st[j].prec, st[j].terms, st[j].top_bits, st[j].t_bs, st[j].t_fin);
        printf("]}\n");
    } else {
        printf("N=%ld window=%s tries=%d cpu=%.3fs (head %.3f tail %.3f) wall=%.3fs\n", N, window, tries, cpu, t_head, t_tail, wall);
        for (int j = 0; j < ns; j++)
            printf("  series X=%ld d=%ld%+ldi H=%ld form=%s x%d |G|=2^%ld prec=%ld terms=%ld top=%ld bits bs=%.3fs fin=%.3fs\n",
                   S[j].X, S[j].dr, S[j].di, S[j].H, st[j].form, st[j].nsub, st[j].G_bits, st[j].prec, st[j].terms, st[j].top_bits, st[j].t_bs, st[j].t_fin);
    }
    flint_cleanup();
    return 0;
}
