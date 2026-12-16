#ifndef BETA_SINGLE_ORACLE_HPP
#define BETA_SINGLE_ORACLE_HPP

// Exact finite-triangle reference for the single Gaussian family.
// Return the unreduced sum of unsigned dyadic floors. The caller
// accounts for the analytic tail and one rounding unit per term.
#include <gmpxx.h>
#include <cstdint>
#include <stdexcept>

namespace beta_single {

inline mpz_class sum(std::uint32_t n, std::uint32_t v, std::uint32_t guard) {
    if (n == 0 || guard == 0 || v == 0 || v > 2ULL*n)
        throw std::invalid_argument("expected positive n, guard and 0 < v <= 2n");
    const std::uint32_t q = v/2, r = v%2;
    const std::uint64_t terms = 2ULL*v;

    // Absorb -4*(-1)^v into the common integer multiplier, leaving
    // the phase i^q (1+i)^r for projection below.
    mpz_class multiplier;
    mpz_ui_pow_ui(multiplier.get_mpz_t(), 5, n);
    mpz_mul_2exp(multiplier.get_mpz_t(), multiplier.get_mpz_t(), n-q-r+2);
    if (!r) multiplier = -multiplier;

    mpz_class total = 0, x = 0, y = 0, choose = 1, tmp, component, residue, d;
    for (std::uint64_t s = 0; s < terms; ++s) {
        // W_s = (1+i) W_(s-1) + (-1)^s binom(v,s).
        tmp = x-y;
        y += x;
        x = tmp+choose;
        // Imaginary part after the quarter turn and optional factor 1+i.
        if (q & 1) {
            component = x;
            if (r) component -= y;
        } else {
            component = y;
            if (r) component += x;
        }
        if (q & 2) component = -component;

        const std::uint64_t k = terms-s;
        mpz_import(d.get_mpz_t(), 1, 1, sizeof(k), 0, 0, &k);
        residue = (multiplier % d)*(component % d);
        mpz_fdiv_r(residue.get_mpz_t(), residue.get_mpz_t(), d.get_mpz_t());
        mpz_mul_2exp(residue.get_mpz_t(), residue.get_mpz_t(), guard);
        mpz_fdiv_q(residue.get_mpz_t(), residue.get_mpz_t(), d.get_mpz_t());
        total += residue;

        if (s < v) {
            mpz_mul_ui(choose.get_mpz_t(), choose.get_mpz_t(),
                       static_cast<unsigned long>(v-s));
            mpz_divexact_ui(choose.get_mpz_t(), choose.get_mpz_t(),
                            static_cast<unsigned long>(s+1));
            choose = -choose;
        } else {
            choose = 0;
        }
    }
    return total;
}

}  // namespace beta_single
#endif
