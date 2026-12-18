/* sieve.c -- enumerate Gaussian integers z = x + i y with |z - 10^b| <= D, y >= 1,
 * and print those whose primitive direction w = z / gcd(x, y) has a norm
 * N(w) = (x^2 + y^2) / gcd^2 that is B-smooth (allowing one large prime <= LP).
 *
 * Primitive norms contain only 2 (at most once) and primes p = 1 mod 4, so only
 * those primes are sieved.  Prime powers are sieved via roots of x^2 + y^2 = 0
 * mod p^k, i.e. x = +-y * sqrt(-1) mod p^k (Hensel-lifted).  Primes dividing y
 * enter only through gcd(x, y) and are added at x = 0 mod q^j.
 *
 * usage: ./sieve b D B slack_bits LP [smax] > out.txt
 * output lines:  b x y g : p^e p^e ... [L R]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef int64_t i64;

static u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1 % m; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
    return r;
}
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
/* inverse of a mod m (gcd = 1) */
static u64 invmod(u64 a, u64 m) {
    i64 t = 0, nt = 1; i64 r = (i64)m, nr = (i64)(a % m);
    /* use 128-bit to be safe */
    __int128 T = 0, NT = 1, R = (__int128)m, NR = (__int128)(a % m);
    while (NR) { __int128 q = R / NR, tmp;
        tmp = T - q * NT; T = NT; NT = tmp;
        tmp = R - q * NR; R = NR; NR = tmp; }
    (void)t; (void)nt; (void)r; (void)nr;
    if (T < 0) T += m;
    return (u64)T;
}

typedef struct { u64 pk; u64 s; uint32_t p; float lg; } PP;   /* prime power with sqrt(-1) mod pk */

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: b D B slack LP\n"); return 1; }
    int b = atoi(argv[1]);
    i64 D = atoll(argv[2]);
    u64 B = strtoull(argv[3], 0, 10);
    double slack = atof(argv[4]);
    double LP = atof(argv[5]);
    int smax = (argc > 6) ? atoi(argv[6]) : 99;   /* max distinct split primes in N(w) */
    u64 X = 1; for (int i = 0; i < b; i++) X *= 10;
    const u64 PKMAX = (u64)1 << 62;

    /* primes */
    char *comp = calloc(B + 1, 1);
    for (u64 i = 2; i * i <= B; i++) if (!comp[i]) for (u64 j = i * i; j <= B; j += i) comp[j] = 1;
    size_t npp = 0, cap = 1 << 16;
    PP *pp = malloc(cap * sizeof(PP));
    u64 *sp = malloc((B / 2 + 10) * sizeof(u64)); /* split primes */
    u64 *ss = malloc((B / 2 + 10) * sizeof(u64)); /* sqrt(-1) mod p */
    size_t nsp = 0;
    for (u64 p = 5; p <= B; p++) {
        if (comp[p] || p % 4 != 1) continue;
        u64 c = 2, s;
        for (;; c++) { s = powmod(c, (p - 1) / 4, p); if (mulmod(s, s, p) == p - 1) break; }
        sp[nsp] = p; ss[nsp] = s; nsp++;
        u64 pk = p, sk = s;
        float lg = (float)log2((double)p);
        while (1) {
            if (npp == cap) { cap *= 2; pp = realloc(pp, cap * sizeof(PP)); }
            pp[npp].pk = pk; pp[npp].s = sk; pp[npp].p = (uint32_t)p; pp[npp].lg = lg; npp++;
            if (pk > PKMAX / p) break;
            u64 nk = pk * p;
            /* Hensel: s' = s - (s^2+1) / (2s) mod nk */
            u64 s2 = (mulmod(sk, sk, nk) + 1) % nk;
            u64 inv = invmod((2 * sk) % nk, nk);
            u64 corr = mulmod(s2, inv, nk);
            sk = (sk + nk - corr) % nk;
            if ((mulmod(sk, sk, nk) + 1) % nk != 0) { fprintf(stderr, "hensel fail %llu\n", (unsigned long long)p); return 1; }
            pk = nk;
        }
    }
    fprintf(stderr, "b=%d D=%lld B=%llu split primes %zu prime powers %zu\n", b, (long long)D,
            (unsigned long long)B, nsp, npp);

    i64 maxlen = 2 * D + 3;
    float *arr = malloc(maxlen * sizeof(float));
    unsigned char *flag = malloc(maxlen);
    /* per-survivor prime lists */
    uint32_t (*plist)[48] = NULL; int *pcnt = NULL; int *sidx = malloc(maxlen * sizeof(int));
    size_t scap = 0;
    long long total = 0, survivors = 0, printed = 0;
    double lgX = log2((double)X);

    for (i64 y = 1; y <= D; y++) {
        i64 xr = (i64)floor(sqrt((double)D * D - (double)y * y));
        while ((xr + 1) * (xr + 1) + y * y <= D * D) xr++;
        while (xr * xr + y * y > D * D) xr--;
        if (xr < 0) continue;
        i64 xlo = (i64)X - xr, xhi = (i64)X + xr;
        if (xlo < 1) xlo = 1;
        if (xhi < xlo) continue;
        i64 len = xhi - xlo + 1;
        total += len;
        memset(arr, 0, len * sizeof(float));
        /* split primes not dividing y */
        for (size_t t = 0; t < npp; t++) {
            u64 p = pp[t].p, pk = pp[t].pk;
            u64 r1;
            if (y % p == 0) {
                /* p | y: p enters the primitive part only when v_p(x) = v_p(y) = t,
                   x = p^t x', x'^2 + (y/p^t)^2 = 0 mod pk */
                u64 pt = 1, yy = (u64)y;
                while (yy % p == 0) { yy /= p; pt *= p; }
                if (pk > PKMAX / pt) continue;
                u64 r0 = mulmod(yy % pk, pp[t].s, pk);
                u64 M = pk * pt;
                u64 rr[2] = { (r0 * pt) % M, (((pk - r0) % pk) * pt) % M };
                for (int q = 0; q < 2; q++) {
                    u64 off = (rr[q] + M - ((u64)xlo % M)) % M;
                    float lg = pp[t].lg;
                    for (u64 i = off; i < (u64)len; i += M) arr[i] += lg;
                }
                continue;
            }
            r1 = mulmod((u64)y % pk, pp[t].s, pk);
            u64 roots[2] = { r1, (pk - r1) % pk };
            for (int q = 0; q < 2; q++) {
                u64 r = roots[q];
                u64 off = (r + pk - ((u64)xlo % pk)) % pk;
                float lg = pp[t].lg;
                for (u64 i = off; i < (u64)len; i += pk) arr[i] += lg;
            }
        }
        /* 2: x = y mod 2 */
        { i64 off = ((y - xlo) % 2 + 2) % 2; for (i64 i = off; i < len; i += 2) arr[i] += 1.0f; }
        /* gcd prime powers of y */
        {
            i64 yy = y;
            for (i64 q = 2; q * q <= yy || yy > 1; q++) {
                if (q * q > yy) q = yy;
                if (yy % q) continue;
                i64 qj = 1; float lq = (float)(2.0 * log2((double)q));
                while (yy % q == 0) {
                    yy /= q; qj *= q;
                    i64 off = ((-xlo) % qj + qj) % qj;
                    for (i64 i = off; i < len; i += qj) arr[i] += lq;
                }
            }
        }
        /* threshold */
        double thr_lp = (LP > 1) ? log2(LP) : 0.0;
        double crude = 2.0 * log2((double)xlo) - slack - thr_lp;
        int ns = 0;
        for (i64 i = 0; i < len; i++) {
            flag[i] = 0;
            if (arr[i] >= crude) {
                double x = (double)(xlo + i);
                double lf = log2(x * x + (double)y * y);
                if (arr[i] >= lf - slack - thr_lp) { flag[i] = 1; sidx[i] = ns++; }
            }
        }
        if (!ns) continue;
        survivors += ns;
        if ((size_t)ns > scap) { scap = ns * 2; plist = realloc(plist, scap * sizeof(*plist)); pcnt = realloc(pcnt, scap * sizeof(int)); }
        memset(pcnt, 0, ns * sizeof(int));
        /* second pass: record primes hitting survivors */
        for (size_t t = 0; t < nsp; t++) {
            u64 p = sp[t];
            if (y % p == 0) continue;
            u64 r1 = mulmod((u64)y % p, ss[t], p);
            u64 roots[2] = { r1, (p - r1) % p };
            for (int q = 0; q < 2; q++) {
                u64 off = (roots[q] + p - ((u64)xlo % p)) % p;
                for (u64 i = off; i < (u64)len; i += p)
                    if (flag[i]) { int k = sidx[i]; if (pcnt[k] < 48) plist[k][pcnt[k]++] = (uint32_t)p; }
            }
        }
        for (i64 i = 0; i < len; i++) {
            if (!flag[i]) continue;
            int k = sidx[i];
            u64 x = (u64)(xlo + i);
            u64 g = gcd64(x, (u64)y);
            u64 xp = x / g, yp = (u64)y / g;
            u128 N = (u128)xp * xp + (u128)yp * yp;
            char buf[1024]; int pos = 0;
            if ((N & 1) == 0) { N >>= 1; pos += sprintf(buf + pos, " 2^1"); }
            /* candidate primes: sieve hits plus prime factors of y (p | g case) */
            u64 cand[96]; int nc = 0;
            for (int j = 0; j < pcnt[k]; j++) cand[nc++] = plist[k][j];
            { u64 yy = (u64)y; while (yy % 2 == 0) yy /= 2; while (yy % 3 == 0) yy /= 3;
              for (u64 q = 5; yy > 1; q += 2) { if (q * q > yy) q = yy; if (yy % q == 0) { if (q % 4 == 1) cand[nc++] = q; while (yy % q == 0) yy /= q; } } }
            int nsplit = 0;
            for (int j = 0; j < nc; j++) {
                u64 p = cand[j]; int e = 0;
                while (N % p == 0) { N /= p; e++; }
                if (e) { pos += sprintf(buf + pos, " %llu^%d", (unsigned long long)p, e); nsplit++; }
            }
            int ok = 0;
            if (N == 1) ok = 1;
            else if (LP > 1 && (double)N <= LP && (u64)N % 4 == 1) { ok = 2; }
            if (!ok) continue;
            if (nsplit + (ok == 2) > smax) continue;
            if (ok == 2) pos += sprintf(buf + pos, " L %llu", (unsigned long long)(u64)N);
            printf("%d %llu %lld %llu :%s\n", b, (unsigned long long)x, (long long)y, (unsigned long long)g, buf);
            printed++;
        }
    }
    fprintf(stderr, "b=%d points %lld survivors %lld printed %lld\n", b, total, survivors, printed);
    (void)lgX;
    return 0;
}
