/* oksieve.c -- generic 2-D lattice sieve in O_K, K = Q(sqrt(-D)), class number 1.
 *
 * Elements x + y w with w^2 = t w - n0.  For each job (T, R2, dy range) it
 * enumerates d = dx + dy w with N(d) <= R2 and reports those d for which
 *     z = T - d = (Tx - dx) + (Ty - dy) w
 * has a norm whose part over the supplied prime-ideal list is within `slack`
 * bits of log2 N(z)  (i.e. N(z) is smooth up to a cofactor of ~2^slack).
 *
 * usage: ./oksieve t n0 < input > output
 * input:
 *   K
 *   K lines:  q s logp kind     kind 0: degree-1 ideal, z in P^e iff X + Y s = 0 mod q
 *                               kind 1: inert p^e,       z in p^e iff q | X and q | Y
 *   job lines: id Tx Ty R2 dymin dymax slack       (Tx, Ty decimal, |.| < 2^126)
 * output: id dx dy  for each survivor.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef __int128 i128;
typedef int64_t i64;

static i128 parse128(const char *s) {
    int neg = 0; i128 v = 0;
    if (*s == '-') { neg = 1; s++; }
    while (*s >= '0' && *s <= '9') { v = v * 10 + (*s - '0'); s++; }
    return neg ? -v : v;
}
static i64 mod128(i128 a, i64 q) { i128 r = a % q; if (r < 0) r += q; return (i64)r; }

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: oksieve t n0\n"); return 1; }
    i64 t = atoll(argv[1]), n0 = atoll(argv[2]);
    int K;
    if (scanf("%d", &K) != 1) return 1;
    i64 *q = malloc(K * sizeof(i64)), *s = malloc(K * sizeof(i64));
    float *lp = malloc(K * sizeof(float)); int *kind = malloc(K * sizeof(int));
    for (int i = 0; i < K; i++) {
        long long qq, ss; float l; int k;
        if (scanf("%lld %lld %f %d", &qq, &ss, &l, &k) != 4) return 1;
        q[i] = qq; s[i] = ss; lp[i] = l; kind[i] = k;
    }
    i64 *txq = malloc(K * sizeof(i64)), *tyq = malloc(K * sizeof(i64));
    size_t cap = 1 << 16; float *acc = malloc(cap * sizeof(float));
    char ids[64], txs[64], tys[64];
    double R2, slack; long long dymin, dymax;
    while (scanf("%63s %63s %63s %lf %lld %lld %lf", ids, txs, tys, &R2, &dymin, &dymax, &slack) == 7) {
        i128 Tx = parse128(txs), Ty = parse128(tys);
        for (int i = 0; i < K; i++) { txq[i] = mod128(Tx, q[i]); tyq[i] = mod128(Ty, q[i]); }
        long double Txl = (long double)Tx, Tyl = (long double)Ty;
        for (i64 dy = dymin; dy <= dymax; dy++) {
            double disc = (double)t * t * dy * dy - 4.0 * ((double)n0 * dy * dy - R2);
            if (disc < 0) continue;
            double sq = sqrt(disc);
            i64 lo = (i64)ceil((-(double)t * dy - sq) / 2.0);
            i64 hi = (i64)floor((-(double)t * dy + sq) / 2.0);
            if (hi < lo) continue;
            size_t len = (size_t)(hi - lo + 1);
            if (len > cap) { while (cap < len) cap <<= 1; acc = realloc(acc, cap * sizeof(float)); }
            memset(acc, 0, len * sizeof(float));
            for (int i = 0; i < K; i++) {
                i64 Q = q[i];
                i64 start;
                if (kind[i] == 0) {
                    /* dx = Tx + (Ty - dy) s  mod Q */
                    i64 yy = (tyq[i] - (dy % Q) + 2 * Q) % Q;
                    start = (i64)((txq[i] + (i128)yy * s[i]) % Q);
                } else {
                    if (((tyq[i] - (dy % Q)) % Q + Q) % Q != 0) continue;
                    start = txq[i];
                }
                /* first dx >= lo with dx = start mod Q */
                i64 off = ((start - lo) % Q + Q) % Q;
                float l = lp[i];
                for (i64 k = off; k < (i64)len; k += Q) acc[k] += l;
            }
            for (size_t k = 0; k < len; k++) {
                i64 dx = lo + (i64)k;
                long double X = Txl - dx, Y = Tyl - dy;
                long double N = X * X + t * X * Y + n0 * Y * Y;
                if (N <= 0) continue;
                double lg = (double)log2l(N);
                if (acc[k] >= lg - slack) printf("%s %lld %lld\n", ids, (long long)dx, (long long)dy);
            }
        }
    }
    return 0;
}
