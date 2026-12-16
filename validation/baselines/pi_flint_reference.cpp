// All digits of pi with FLINT's own arb_const_pi (Chudnovsky, binary
// splitting), used as a reference for timing on the FLINT library.
// Prints the 12 decimal digits starting at position N after the point.
// "pi" is the time of arb_const_pi alone; "window" is the extra time to cut
// the twelve digits out of the binary value (one power of ten, one product).
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/arb.h>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: pi_flint_reference N [threads]\n"); return 2; }
    const unsigned long long N = std::strtoull(argv[1], nullptr, 10);
    const int threads = argc > 2 ? std::atoi(argv[2]) : 1;
    flint_set_num_threads(threads);
    const slong prec = (slong)std::ceil((double)(N + 30) * 3.3219280948873626) + 64;
    auto now = [] { return std::chrono::steady_clock::now(); };
    auto sec = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };

    arb_t pi; arb_init(pi);
    auto t0 = now();
    arb_const_pi(pi, prec);
    auto t1 = now();

    // floor(pi * 10^(N+11)) mod 10^12
    fmpz_t ten, value, modulus;
    fmpz_init(ten); fmpz_init(value); fmpz_init(modulus);
    fmpz_ui_pow_ui(ten, 10, N + 11);
    arb_t scaled; arb_init(scaled);
    arb_mul_fmpz(scaled, pi, ten, prec + 64);
    arb_floor(scaled, scaled, prec + 64);
    if (!arb_get_unique_fmpz(value, scaled)) { std::fprintf(stderr, "window not determined\n"); return 1; }
    fmpz_ui_pow_ui(modulus, 10, 12);
    fmpz_mod(value, value, modulus);
    auto t2 = now();

    char* text = fmpz_get_str(nullptr, 10, value);
    std::string digits(text); flint_free(text);
    while (digits.size() < 12) digits = "0" + digits;
    std::printf("%s\n", digits.c_str());
    std::printf("{\"engine\":\"flint-arb_const_pi\",\"N\":%llu,\"threads\":%d,\"pi\":%.4f,\"window\":%.4f,\"total\":%.4f}\n",
                N, threads, sec(t0, t1), sec(t1, t2), sec(t0, t1));
    arb_clear(pi); arb_clear(scaled); fmpz_clear(ten); fmpz_clear(value); fmpz_clear(modulus);
    flint_cleanup_master();
    return 0;
}
