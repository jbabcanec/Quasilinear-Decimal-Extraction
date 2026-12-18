/* flint_pi_window.c -- baseline: FLINT arb_const_pi to the needed precision, then only the
 * window floor(10^w frac(10^(N-1) pi)) (one multiplication by 10^(N-1), certified ball check).
 * Usage: flint_pi_window N w
 * Build: gcc -O3 -march=native flint_pi_window.c -lflint -lgmp -lm -o flint_pi_window */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <flint/flint.h>
#include <flint/arb.h>
#include <flint/fmpz.h>

static double cpu_now(void) { struct timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static double wall_now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

int main(int argc, char **argv) {
    long N = atol(argv[1]); int w = atoi(argv[2]); long n = N - 1;
    double w0 = wall_now(), c0 = cpu_now();
    long prec = (long)((n + w + 20) * 3.3219280948873623) + 64;
    for (;;) {
        arb_t pi, x; arb_init(pi); arb_init(x);
        double t0 = cpu_now();
        arb_const_pi(pi, prec);
        double t1 = cpu_now();
        fmpz_t p, p10, lo, hi; fmpz_init(p); fmpz_init(p10); fmpz_init(lo); fmpz_init(hi);
        fmpz_ui_pow_ui(p, 10, n + w);
        arb_mul_fmpz(x, pi, p, prec);
        arf_t l, h; arf_init(l); arf_init(h);
        arb_get_lbound_arf(l, x, prec); arb_get_ubound_arf(h, x, prec);
        arf_get_fmpz(lo, l, ARF_RND_FLOOR); arf_get_fmpz(hi, h, ARF_RND_FLOOR);
        double t2 = cpu_now();
        if (fmpz_equal(lo, hi)) {
            fmpz_ui_pow_ui(p10, 10, w);
            fmpz_fdiv_r(lo, lo, p10);
            char *s = fmpz_get_str(NULL, 10, lo);
            int len = strlen(s); char win[64]; memset(win, '0', w); memcpy(win + w - len, s, len); win[w] = 0;
            printf("{\"N\":%ld,\"w\":%d,\"window\":\"%s\",\"prec\":%ld,\"pi\":%.4f,\"window_time\":%.4f,\"cpu\":%.4f,\"wall\":%.4f}\n",
                   N, w, win, prec, t1 - t0, t2 - t1, cpu_now() - c0, wall_now() - w0);
            return 0;
        }
        prec += 64;   /* carry-proximity: retry */
    }
}
