#pragma once
#include "decimal_gaussian_class.hpp"
#include "decimal_band_fraction.hpp"
#include <algorithm>
#include <cstddef>
#include <deque>
#include <limits>
#include <stdexcept>
#include <vector>

namespace band {
namespace event_detail {
using Word = unsigned long;

struct Visit {
    Word j, m;
    std::size_t id;
};

class Batch {
    Word s_, A_, T_, high_;
    // All p in the current interval share a quotient p/s and a hit
    // schedule. The two lanes distinguish p=1 and p=3 modulo four.
    Word right_ = 0, lo_ = 0, hi_ = 0;
    static constexpr std::size_t empty = std::numeric_limits<std::size_t>::max();
    std::size_t lanes_[2] = {empty, empty};
    std::deque<PrimeClass> groups_;
    std::vector<Visit> visits_;

public:
    Batch(Word s, Word A, Word T, Word high) : s_(s), A_(A), T_(T), high_(high) {}

    // Primes arrive in strictly ascending order. For a fixed m, preserving
    // j=floor((mp-1)/s) as p increases is equivalent to p <= (j+1)s/m.
    // Intersect these upper bounds with those preserving the two endpoint
    // quotients and p/s. Only the first prime in each lane needs a hit scan.
    void push(Word p) {
        if (p > right_) {
            lanes_[0] = lanes_[1] = empty;
            lo_ = A_ / p;
            hi_ = T_ / p;
            right_ = p + std::min(high_ - p, s_ - 1 - p % s_);
            if (lo_) right_ = std::min(right_, A_ / lo_);
            if (hi_) right_ = std::min(right_, T_ / hi_);
        }
        if (lo_ == hi_) return;
        auto& lane = lanes_[(p >> 1) & 1];
        if (lane == empty) {
            lane = groups_.size();
            groups_.emplace_back(s_, lo_ + 1);
            for (Word m = lo_ + 1; m <= hi_; ++m) {
                const Word j = (p * m - 1) / s_;
                right_ = std::min(right_, ((j + 1) * s_) / m);
                visits_.push_back({j, m, lane});
            }
        }
        groups_[lane].add(p);
    }

    template<class Emit>
    void flush(Word end_block, Emit& emit) {
        if (visits_.empty()) return;
        for (auto& cl : groups_) cl.finish();
        // A prime larger than s has at most one multiple in each block.
        // Thus this ordering advances every class by consecutive cofactors.
        std::sort(visits_.begin(), visits_.end(), [](const Visit& x, const Visit& y) {
            return x.j != y.j ? x.j < y.j : x.id < y.id;
        });
        for (const auto& v : visits_) emit(v.j, groups_[v.id].hit(v.m));
        groups_.clear();
        visits_.clear();
        right_ = 0;
        emit(end_block, Fraction{0, 1});
    }
};

// Sieve odd candidates only. All candidates exceed sqrt(high), so marking
// starts at the first odd multiple in the segment, never at a base prime.
template<class Visitor>
void primes(Word low, Word high, Word budget, Visitor visit) {
    const Word limit = fraction_detail::isqrt(high);
    std::vector<bool> small(limit / 2 + 1);
    std::vector<Word> base;
    for (Word p = 3; p <= limit; p += 2) {
        if (small[p / 2]) continue;
        base.push_back(p);
        if (p <= limit / p)
            for (Word k = p * p; k <= limit; k += 2 * p) small[k / 2] = true;
    }
    const Word span = std::max(budget, limit);
    std::vector<bool> marked;
    for (Word a = low + 1; ; ) {
        const Word b = a + std::min(high - a, span - 1);
        const Word first = a | 1UL;
        if (first <= b) {
            const Word count = (b - first) / 2 + 1;
            marked.assign(count, false);
            for (const Word p : base) {
                const Word rem = first % p;
                Word gap = rem ? p - rem : 0;
                if (gap & 1) gap += p;
                for (Word i = gap / 2; i < count; i += p) marked[i] = true;
            }
            for (Word i = 0; i < count; ++i)
                if (!marked[i]) visit(first + 2 * i);
        }
        if (b == high) break;
        a = b + 1;
    }
}
} // namespace event_detail

// Stream fractions for low_exclusive < p <= high_inclusive. Each nonempty
// band ends with an extra event at end_block. A prime too large for a tiny
// test budget occupies its own band. No state from previous bands is needed.
template<class Emit>
void grouped(unsigned long s, unsigned long first_block, unsigned long end_block,
             unsigned long low_exclusive, unsigned long high_inclusive,
             unsigned long budget, Emit emit) {
    using Word = unsigned long;
    if (!s || s % 8 || !budget || first_block > end_block)
        throw std::invalid_argument("invalid Gaussian event interval or budget");
    if (first_block == end_block || low_exclusive >= high_inclusive) return;
    if (end_block > std::numeric_limits<Word>::max() / s)
        throw std::overflow_error("Gaussian event endpoint");
    const Word T = end_block * s;
    const Word high = std::min(high_inclusive, T);
    if (low_exclusive >= high) return;
    if (low_exclusive < s || low_exclusive < fraction_detail::isqrt(T) || low_exclusive < 2)
        throw std::invalid_argument("Gaussian event primes must exceed the block and square root");
    event_detail::Batch batch(s, first_block * s, T, high);
    Word remaining = budget;
    event_detail::primes(low_exclusive, high, budget, [&](Word p) {
        Word bits = 0;
        for (Word x = p; x; x >>= 1) ++bits;
        if (bits > remaining) {
            batch.flush(end_block, emit);
            remaining = budget;
        }
        batch.push(p);
        remaining -= std::min(bits, remaining);
    });
    batch.flush(end_block, emit);
}
} // namespace band
