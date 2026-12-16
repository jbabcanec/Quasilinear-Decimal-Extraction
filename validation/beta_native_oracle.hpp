#ifndef BETA_NATIVE_ORACLE_HPP
#define BETA_NATIVE_ORACLE_HPP

// Direct finite-triangle check for beta_projection_2026-12-14.md.
// The coefficient recurrence uses exact integers. The accumulator sees
// only individual residues, never the integer part of the shifted sum.
#include <gmpxx.h>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace beta_oracle {
namespace detail {

inline mpz_class from_u64(std::uint64_t n) {
    mpz_class v;
    mpz_import(v.get_mpz_t(), 1, 1, sizeof(n), 0, 0, &n);
    return v;
}

struct Gaussian { mpz_class x, y; };

inline Gaussian multiply(const Gaussian& a, const Gaussian& b) {
    return {a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x};
}

// V3 = (-1+2i)^n (-i)^floor(n/3) v_(n mod 3).
inline Gaussian v3(std::uint32_t n) {
    const Gaussian units[] = {{1,0}, {0,-1}, {-1,0}, {0,1}};
    const Gaussian small[] = {{1,0}, {2,0}, {1,-1}};
    Gaussian v = multiply(units[n/3 % 4], small[n%3]);
    Gaussian z{-1, 2};
    while (n) {
        if (n & 1) v = multiply(v, z);
        n >>= 1;
        if (n) z = multiply(z, z);
    }
    return v;
}

inline mpz_class triangle(std::uint32_t n, std::uint32_t guard,
                          const mpz_class& padding) {
    if (n < 256 || guard == 0) throw std::invalid_argument("invalid beta oracle inputs");
    const long sign = (n & 1) ? -1L : 1L;
    mpz_class total = 0;
    for (bool imag : {false, true}) {
        const std::uint64_t m = imag ? 2ULL*n/3 : n/2;
        const std::uint64_t end = m+n;
        Gaussian v;
        if (imag) {
            v = v3(n);
            v.x *= -4*sign;
            v.y *= -4*sign;
        } else {
            v.x = sign * ((m & 1) ? -2L : 2L) * ((n & 1) ? 2L : 1L);
        }
        mpz_class x = 0, y = 0, choose = 1, tmp, num, d;
        for (std::uint64_t s = 0; s <= end - (imag ? 1 : 0); ++s) {
            // W_s = B W_(s-1) + (-1)^s binom(n,s).
            const std::uint64_t k = end-s;
            d = padding * from_u64(imag ? k : 2*k+1);
            if (imag) {
                tmp = (x-y)*2;
                y = (x+y)*2;
                x = tmp + choose;
                // Only Im(V3 W_s) modulo the padded denominator is used.
                num = (v.x % d)*(y % d) + (v.y % d)*(x % d);
            } else {
                x = choose - 4*x;
                num = v.x * (x % d);
            }
            mpz_fdiv_r(num.get_mpz_t(), num.get_mpz_t(), d.get_mpz_t());
            mpz_mul_2exp(num.get_mpz_t(), num.get_mpz_t(), guard);
            mpz_fdiv_q(num.get_mpz_t(), num.get_mpz_t(), d.get_mpz_t());
            total += num;
            if (s < n) {
                mpz_mul_ui(choose.get_mpz_t(), choose.get_mpz_t(),
                           static_cast<unsigned long>(n-s));
                mpz_divexact_ui(choose.get_mpz_t(), choose.get_mpz_t(),
                                static_cast<unsigned long>(s+1));
                choose = -choose;
            } else {
                choose = 0;
            }
        }
    }
    return total;
}
}  // namespace detail

// Return the exact sum of unsigned dyadic floors, before reducing modulo 2^guard.
inline mpz_class sum(std::uint32_t n, std::uint32_t guard) {
    return detail::triangle(n, guard, 1);
}

// Positions 1..257 are projected at shift 256. Include the padding
// factor in each denominator before discarding the integral part.
inline std::string padded(std::uint32_t position, std::uint32_t guard) {
    constexpr unsigned n = 256, q = n/3;
    constexpr unsigned count = n/2 + 2*n/3 + 2*n + 1;
    if (position == 0 || position > n+1 || guard == 0)
        throw std::invalid_argument("invalid padded beta position or guard");
    mpz_class padding, scale, five;
    mpz_ui_pow_ui(padding.get_mpz_t(), 10, n+1-position);
    mpz_ui_pow_ui(scale.get_mpz_t(), 10, 12);
    mpz_ui_pow_ui(five.get_mpz_t(), 5, q);
    mpz_class total = detail::triangle(n, guard, padding);
    const mpz_class unit = mpz_class(1) << guard;
    mpz_class error = (unit * 42) << q;
    mpz_cdiv_q(error.get_mpz_t(), error.get_mpz_t(), five.get_mpz_t());
    error += count;
    const mpz_class margin = error * scale;
    mpz_fdiv_r_2exp(total.get_mpz_t(), total.get_mpz_t(), guard);
    total *= scale;
    mpz_class digits, remainder;
    mpz_fdiv_qr(digits.get_mpz_t(), remainder.get_mpz_t(),
                total.get_mpz_t(), unit.get_mpz_t());
    if (remainder <= margin || unit-remainder <= margin)
        throw std::runtime_error("padded beta interval crosses a decimal boundary");
    const auto text = digits.get_str();
    return std::string(12-text.size(), '0') + text;
}

}  // namespace beta_oracle
#endif
