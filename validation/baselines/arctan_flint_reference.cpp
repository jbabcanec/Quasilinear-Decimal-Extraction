// Times FLINT's own binary splitting for the two arctangents of Machin's
// formula against its Chudnovsky pi, at the precision an N-digit job needs.
// arctan(1/239) is taken to the full 3.32 N bits: the 239 series shares no
// factor with 10, so a decimal window needs it at full precision. For
// arctan(1/5) the terms up to 5^N cancel against 10^N; the last line times
// the series at N bits as a stand-in for what remains.
// Build: g++ -O3 -march=native -std=c++17 validation/baselines/arctan_flint_reference.cpp -lflint -lgmp -o arctan_flint_reference.exe
// Usage: arctan_flint_reference DIGITS [THREADS]
#include <flint/flint.h>
#include <flint/arb.h>
#include <flint/fmpz.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>

static double seconds_since(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

int main(int argc, char** argv) {
    slong digits = argc > 1 ? atol(argv[1]) : 10000000;
    int threads = argc > 2 ? atoi(argv[2]) : 1;
    flint_set_num_threads(threads);
    slong full = (slong)(digits * 3.3219280948873626) + 64;
    slong tail = digits + 64;
    arb_t s;
    arb_init(s);
    fmpz_t p, q;
    fmpz_init(p);
    fmpz_init(q);
    fmpz_one(p);

    auto t0 = std::chrono::steady_clock::now();
    arb_const_pi(s, full);
    double pi_time = seconds_since(t0);

    fmpz_set_ui(q, 239);
    t0 = std::chrono::steady_clock::now();
    arb_atan_frac_bsplit(s, p, q, 0, full);
    double atan239 = seconds_since(t0);

    fmpz_set_ui(q, 5);
    t0 = std::chrono::steady_clock::now();
    arb_atan_frac_bsplit(s, p, q, 0, tail);
    double atan5 = seconds_since(t0);

    printf("{\"engine\":\"flint-arctan\",\"digits\":%ld,\"threads\":%d,\"pi_full\":%.4f,"
           "\"atan_239_full\":%.4f,\"atan_5_at_N_bits\":%.4f}\n",
           (long)digits, threads, pi_time, atan239, atan5);

    arb_clear(s);
    fmpz_clear(p);
    fmpz_clear(q);
    flint_cleanup_master();
    return 0;
}
