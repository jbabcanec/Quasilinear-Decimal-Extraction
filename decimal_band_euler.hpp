#pragma once

#include "decimal_band_fraction.hpp"
#include "decimal_band_row.hpp"
#include <algorithm>
#include <climits>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace band {
namespace euler_detail {
using fraction_detail::Word;
using fraction_detail::Wide;

// Im R_r(a) = -sum_{j<r/2} (-1)^j (2j)! / (a+1)...(a+2j+1).
// On [lo,hi), t/q is the sum relative to its first term, and p/q
// advances to the next segment. The final advance is unused.
struct Sum {
    mpz_class p, q, t;
};

inline Sum split(Word a, Word lo, Word hi, Word end) {
    if (hi - lo <= 16) {
        Sum z{1, 1, 0};
        for (Word j = lo; j < hi; ++j) {
            z.t += z.p;
            if (j + 1 == end) break;
            const Word k = 2 * (j + 1);
            z.p *= k - 1;
            z.p *= k;
            z.p = -z.p;
            z.q *= a + k;
            z.q *= a + k + 1;
            z.t *= a + k;
            z.t *= a + k + 1;
        }
        return z;
    }
    const Word mid = lo + (hi - lo) / 2;
    Sum x = split(a, lo, mid, end);
    const Sum y = split(a, mid, hi, end);
    x.t *= y.q;
    mpz_addmul(x.t.get_mpz_t(), x.p.get_mpz_t(), y.t.get_mpz_t());
    x.p *= y.p;
    x.q *= y.q;
    return x;
}

inline Fraction direct(Word a, Word r) {
    auto z = split(a, 0, r / 2, r / 2);
    z.t = -z.t;
    z.q *= a + 1;
    // The reduced denominator divides lcm(a+1,...,a+r). Store only
    // the reduced result when several intervals share a terminal row.
    mpz_class g;
    mpz_gcd(g.get_mpz_t(), z.t.get_mpz_t(), z.q.get_mpz_t());
    Fraction out;
    mpz_divexact(out.num.get_mpz_t(), z.t.get_mpz_t(), g.get_mpz_t());
    mpz_divexact(out.den.get_mpz_t(), z.q.get_mpz_t(), g.get_mpz_t());
    return out;
}

inline mpz_class product(const std::vector<Word>& v, std::size_t lo, std::size_t hi) {
    if (hi == lo + 1) return v[lo];
    const std::size_t mid = lo + (hi - lo) / 2;
    return product(v, lo, mid) * product(v, mid, hi);
}

// M contains every prime power <= U with prime base <= r.
inline mpz_class multiplier(Word r, Word U, std::vector<Word>& base) {
    std::vector<bool> composite(r + 1);
    std::vector<Word> powers;
    for (Word p = 2; p <= r; ++p) {
        if (composite[p]) continue;
        if (p <= r / p)
            for (Word k = p * p; k <= r; k += p) composite[k] = true;
        if (p <= U / p) base.push_back(p);
        Word q = p;
        while (q <= U / p) q *= p;
        powers.push_back(q);
    }
    return product(powers, 0, powers.size());
}

// Strip primes <= sqrt(U) from one consecutive interval. Each surviving
// factor > r is prime, occurs just once, and has valuation one. Their
// product divides binom(a+r,r), which bounds the mass of the requests.
inline void requests(Word a, Word r, const std::vector<Word>& base,
                     std::vector<Request>& jobs) {
    std::vector<Word> rest(r);
    for (Word h = 0; h < r; ++h) rest[h] = a + h + 1;
    for (Word p : base)
        for (Word h = p - 1 - a % p; h < r; h += p)
            do { rest[h] /= p; } while (rest[h] % p == 0);
    for (Word h = 0; h < r; ++h)
        if (rest[h] > r) jobs.push_back({h, rest[h], 0});
}

// Return Y modulo 1 where M*(Im R_r - Y) is an integer.
inline Fraction residues(Word a, const std::vector<Request>& jobs,
                         std::size_t lo, std::size_t hi) {
    if (lo == hi) return {0, 1};
    if (hi == lo + 1) {
        const auto& q = jobs[lo];
        const Word m = (a + q.h + 1) / q.p;
        const Word c = fraction_detail::mul(q.value, fraction_detail::inverse(m, q.p), q.p);
        return {c, q.p};
    }
    const std::size_t mid = lo + (hi - lo) / 2;
    return fraction_detail::merge(residues(a, jobs, lo, mid), residues(a, jobs, mid, hi));
}

// With |M*(Im R_r - short_row)| < 1/2, replace the missing integer
// by round(M*(short_row - Y)). All arithmetic is signed and exact.
inline Fraction recover(const Fraction& short_row, const Fraction& y, const mpz_class& M) {
    Fraction out{M * y.num, M * y.den};
    const mpz_class d = short_row.den * y.den;
    mpz_class delta = short_row.num * out.den - short_row.den * out.num + (d >> 1);
    mpz_fdiv_q(delta.get_mpz_t(), delta.get_mpz_t(), d.get_mpz_t());
    mpz_addmul(out.num.get_mpz_t(), delta.get_mpz_t(), y.den.get_mpz_t());
    return out;
}
} // namespace euler_detail

// Return the exact imaginary parts of
// R_r(a) = integral_0^1 x^a [1-(1-x)^r]/(1+i-x) dx, a=A+j*s.
// For r divisible by four the numerator vanishes at 1+i. The coefficient
// row of the resulting polynomial is shared by every interval.
inline std::vector<Fraction> euler(unsigned long A, unsigned long s, unsigned long count,
                                   unsigned long r, unsigned long cutoff,
                                   unsigned long& total_rows) {
    using namespace euler_detail;
    if (!r || r % 4 || r > s || s > A / 2)
        throw std::invalid_argument("invalid band Euler parameters");
    if (!count) return {};
    if (count > (ULONG_MAX - A) / s) throw std::overflow_error("band Euler endpoint");
    const Word U = A + count * s;
    auto terminal = [&]() {
        std::vector<Fraction> rows;
        rows.reserve(count);
        for (Word j = 0; j < count; ++j) rows.push_back(direct(A + j * s, r));
        return rows;
    };
    if (r <= std::max(cutoff, fraction_detail::isqrt(U))) return terminal();

    std::vector<Word> base;
    const mpz_class M = multiplier(r, U, base);
    Word d = 0;
    for (Word q = A / r; q > 1; q >>= 1) ++d;
    // Both tails at lengths k <= r are bounded by (r/A)^k/A.
    // Thus M times their difference is below 1/2 when d*next >= bits(M)+3.
    const Wide target = Wide(mpz_sizeinbase(M.get_mpz_t(), 2)) + 3;
    const Wide next = 4 * ((target + 4 * d - 1) / (4 * d));
    if (next > r - r / 4) return terminal();
    auto rows = euler(A, s, count, static_cast<Word>(next), cutoff, total_rows);
    std::vector<Request> jobs;
    std::vector<std::size_t> ends{0};
    for (Word j = 0; j < count; ++j) {
        requests(A + j * s, r, base, jobs);
        ends.push_back(jobs.size());
    }
    coefficients(r, jobs);
    ++total_rows;
    for (Word j = 0; j < count; ++j) {
        const auto y = residues(A + j * s, jobs, ends[j], ends[j + 1]);
        rows[j] = recover(rows[j], y, M);
    }
    return rows;
}
} // namespace band
