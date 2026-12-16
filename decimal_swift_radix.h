/* Include after the FLINT 3.6.0 conversion functions in the private
   multiplication translation unit. See decimal_swift_build.py.
   FLINT-derived portions (c) Daniel Schultz and Fredrik Johansson,
   LGPL-3.0-or-later. */
#pragma once

/* B = 2^41, p = K B + 1, S = (2^depth * co_prime)^(-1) mod p.
   For c_i in [0,B), S*x equals
      S*B*(c1 - K*c0) + S*B^3*(c3 - K*c2) + S*B^4*c4  mod p.
   Both differences have magnitude < p and are exact binary64 integers.
   Centering the multipliers keeps each mulmod input product below p^2/2.
   Three output residues sum to less than 3p in magnitude, also exact. */
typedef struct {
    double c1[8], c3[8], c4[8], tail[8];
} swift_scale;
static swift_scale swift_table[5][SD_FFT_CTX_W2TAB_SIZE];
static int swift_ready;

static inline double swift_center(ulong a, ulong p) {
    return a > p/2 ? -(double)(p-a) : (double)a;
}

/* cpu_fft_init runs before starting the threads. Once constructed the
   table is immutable. Compute only one inverse per (prime set, prime). */
static void swift_init(const mpn_ctx_struct *r) {
    if (swift_ready) return;
    for (ulong np = 4; np <= 8; ++np) {
        for (ulong i = 0; i < np; ++i) {
            const nmod_t mod = r->ffts[i].mod;
            const ulong p = mod.n, B = UWORD(1) << 41;
            if (p >= (UWORD(1) << 50) || ((p-1) & (B-1))) return;
            ulong s = nmod_inv(*crt_data_co_prime_red(r->crts+np-1, i), mod);
            ulong b1 = nmod_mul(s, B, mod);
            ulong b3 = nmod_mul(nmod_mul(b1, B, mod), B, mod);
            ulong b4 = nmod_mul(b3, B, mod);
            for (ulong d = 0; d < SD_FFT_CTX_W2TAB_SIZE; ++d) {
                swift_scale *a = &swift_table[np-4][d];
                a->tail[i] = swift_center(s, p);
                a->c1[i] = swift_center(b1, p);
                a->c3[i] = swift_center(b3, p);
                a->c4[i] = swift_center(b4, p);
                s = (s + (s & 1)*p) >> 1;
                b1 = (b1 + (b1 & 1)*p) >> 1;
                b3 = (b3 + (b3 & 1)*p) >> 1;
                b4 = (b4 + (b4 & 1)*p) >> 1;
            }
        }
    }
    swift_ready = 1;
}

/* One complete digit. extract41 uses the same input bounds as the
   ordinary, unscaled converter in decimal_next_radix.h. */
#define SWIFT_DIGIT(IR) do { \
    const ulong at = (i+(IR))*bits; \
    const vec4d c0 = vec4d_set_d(extract41(a, at,   0, bits)); \
    const vec4d c1 = vec4d_set_d(extract41(a, at,  41, bits)); \
    const vec4d c2 = vec4d_set_d(extract41(a, at,  82, bits)); \
    const vec4d c3 = vec4d_set_d(extract41(a, at, 123, bits)); \
    const vec4d c4 = vec4d_set_d(extract41(a, at, 164, bits)); \
    for (ulong l = 0; l < nvs; ++l) { \
        const vec4d u = vec4d_fnmadd(K[l], c0, c1); \
        const vec4d v = vec4d_fnmadd(K[l], c2, c3); \
        vec4d x = vec4d_add(vec4d_mulmod(u, s1[l], P[l], I[l]), \
                            vec4d_mulmod(v, s3[l], P[l], I[l])); \
        if (bits > 164) \
            x = vec4d_add(x, vec4d_mulmod(c4, s4[l], P[l], I[l])); \
        X[l] = vec4d_reduce_to_pm1n(x, P[l], I[l]); \
    } \
    for (ulong j = 0; j < np; ++j) \
        (d+j*stride)[i+(IR)] = vec4d_get_index(X[j/4], j%4); \
} while (0)

typedef void (*swift_kernel)(sd_fft_ctx_struct *, double *, ulong,
    const ulong *, ulong, ulong, const vec4d *, ulong, ulong, ulong, ulong,
    const swift_scale *);

#define SWIFT_CONVERTER(NP, BITS) \
static void swift_##BITS(sd_fft_ctx_struct *ffts, double *d, ulong stride, \
    const ulong *src, ulong n, ulong trunc, const vec4d *powers, \
    ulong start, ulong stop, ulong hard, ulong end, const swift_scale *s) { \
    enum { np = NP, nvs = (NP+3)/4, bits = BITS }; \
    const unsigned char *a = (const unsigned char *)src; \
    vec4d P[nvs], I[nvs], K[nvs], X[nvs], s1[nvs], s3[nvs], s4[nvs]; \
    for (ulong l = 0; l < nvs; ++l) { \
        const sd_fft_ctx_struct *q = ffts+4*l; \
        P[l] = vec4d_set_d4(q[0].p,q[1].p,q[2].p,q[3].p); \
        I[l] = vec4d_set_d4(q[0].pinv,q[1].pinv,q[2].pinv,q[3].pinv); \
        K[l] = vec4d_mul(vec4d_sub(P[l], vec4d_set_d(1.0)), vec4d_set_d(0x1p-41)); \
        s1[l] = vec4d_load(s->c1+4*l); \
        s3[l] = vec4d_load(s->c3+4*l); \
        s4[l] = vec4d_load(s->c4+4*l); \
    } \
    for (ulong i = start; i < stop; i += 4) { \
        SWIFT_DIGIT(0); SWIFT_DIGIT(1); SWIFT_DIGIT(2); SWIFT_DIGIT(3); \
    } \
    if (hard < trunc) { \
        CAT(mpn_to_ffts_hard,NP)(ffts,d,stride,(const uint32_t *)src,2*n, \
                                 trunc,powers,hard,end,bits); \
        for (ulong j = 0; j < np; ++j) \
            for (ulong i = hard; i < end; ++i) { \
                double *x = d+j*stride+i; \
                *x = vec1d_mulmod(*x,s->tail[j],ffts[j].p,ffts[j].pinv); \
            } \
    } \
}

#define SWIFT_PROFILES(X) \
    X(4,84)  X(4,88)  X(4,92)  \
    X(5,112) X(5,116) X(5,120) \
    X(6,136) X(6,140) X(6,144) \
    X(7,160) X(7,164) X(7,168) \
    X(8,184) X(8,188) X(8,192)
SWIFT_PROFILES(SWIFT_CONVERTER)

static inline swift_kernel swift_select(ulong np, ulong bits) {
#define SWIFT_CASE(NP, BITS) case BITS: return np == NP ? swift_##BITS : NULL;
    switch (bits) {
        SWIFT_PROFILES(SWIFT_CASE)
        default: return NULL;
    }
#undef SWIFT_CASE
}
#undef SWIFT_PROFILES
#undef SWIFT_CONVERTER
#undef SWIFT_DIGIT
