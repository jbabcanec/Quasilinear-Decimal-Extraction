#pragma once

#include <gmpxx.h>
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace band {

struct Fraction {
    mpz_class num, den;
};

namespace fraction_detail {
using Word = unsigned long;
#if ULONG_MAX <= 0xffffffffUL
using Wide = std::uint64_t;
using SignedWide = std::int64_t;
#else
using Wide = unsigned __int128;
using SignedWide = __int128;
#endif

inline Word mul(Word a, Word b, Word q) {
    return static_cast<Word>(Wide(a) * b % q);
}

inline Word pow2mod(Word e, Word q) {
    Word r = 1, b = 2 % q;
    while (e) {
        if (e & 1) r = mul(r, b, q);
        e >>= 1;
        if (e) b = mul(b, b, q);
    }
    return r;
}

inline Word inverse(Word a, Word q) {
    Word x = q, y = a;
    SignedWide u = 0, v = 1;
    while (y) {
        const Word d = x / y;
        const Word z = x - d * y;
        const SignedWide w = u - SignedWide(d) * v;
        x = y; y = z;
        u = v; v = w;
    }
    if (x != 1) throw std::logic_error("non-unit in band fraction");
    return static_cast<Word>(u < 0 ? u + q : u);
}

// Exact p-adic order h, q=p^h. Descend over denominators d=mq.
// Im((1+i)^e) is a signed power of two, zero for e divisible by 4.
// The jump raises e by q, including an extra factor 2 if e,q are odd.
inline Word layer(Word A, Word top, Word p, Word q) {
    const Word lo = A / q, hi = top / q;
    if (lo == hi) return 0;
    Word e = top % q;
    Word weight = pow2mod(e / 2, q);
    // For odd q=p the jump is the Legendre symbol (2/p).
    Word jump = 0;
    if (hi - lo > 1) {
        if (q == p && p != 2)
            jump = ((p & 7) == 1 || (p & 7) == 7) ? 1 : p - 1;
        else jump = pow2mod(q / 2, q);
    }
    Word num = 0, den = 1;
    for (Word m = hi; ; --m) {
        if ((e & 3) && (m < p || m % p) && weight) {
            const Word c = (e & 4) ? q - weight : weight;
            // Add c/m modulo q. Invert only once per layer.
            num = static_cast<Word>((Wide(num) * m + Wide(c) * den) % q);
            den = mul(den, m, q);
        }
        if (m == lo + 1) break;
        if (jump == q - 1 && weight) weight = q - weight;
        else if (jump != 1) weight = mul(weight, jump, q);
        if (e & q & 1) weight = weight >= q - weight ? weight - (q - weight) : 2 * weight;
        e += q;
    }
    return !num || den == 1 ? num : mul(num, inverse(den, q), q);
}

// Inputs have coprime denominators and already lie in [0,1).
inline Fraction merge(const Fraction& a, const Fraction& b) {
    Fraction out{a.num * b.den, a.den * b.den};
    mpz_addmul(out.num.get_mpz_t(), b.num.get_mpz_t(), a.den.get_mpz_t());
    if (out.num >= out.den) out.num -= out.den;
    return out;
}

// Streaming balanced tree. Occupied levels cover disjoint sets of primes.
class Tree {
    std::vector<Fraction> levels;
public:
    void visit(Word A, Word top, Word p) {
        Word num = 0, den = 1;
        for (Word q = p; ; q *= p) {
            if (top / q == A / q) break; // No higher power can hit either.
            const Word c = layer(A, top, p, q);
            num = static_cast<Word>((Wide(num) * p + c) % q);
            den = q;
            if (q > top / p) break;
        }
        if (!num) return;
        while (num % p == 0) {
            num /= p;
            den /= p;
        }
        Fraction term{num, den};
        for (auto& level : levels) {
            if (level.den == 0) {
                level = std::move(term);
                return;
            }
            term = merge(term, level);
            level = Fraction{};
        }
        levels.push_back(std::move(term));
    }

    Fraction finish() const {
        Fraction out{0, 1};
        for (const auto& level : levels)
            if (level.den != 0) out = merge(out, level);
        return out;
    }
};

inline Word isqrt(Word x) {
    Word r = static_cast<Word>(std::sqrt(static_cast<long double>(x)));
    while (r && r > x / r) --r;
    while (r + 1 <= x / (r + 1)) ++r;
    return r;
}

} // namespace fraction_detail

// Fractional part of sum_{k=1}^s Im((1+i)^(s-k))/(A+k).
// Sieve space O(s+sqrt(A+s)) bits. The live rational tree has denominators
// whose product divides lcm(A+1,...,A+s), with O(s log(2+A/s)) bits.
inline Fraction residue(unsigned long A, unsigned long s) {
    using namespace fraction_detail;
    if (!s) return {0, 1};
    if (s > ULONG_MAX - A) throw std::overflow_error("band endpoint overflow");
    const Word top = A + s;
    if (top < 2) return {0, 1};
    const Word cut = std::max(s, isqrt(top));
    Tree tree;
    // If 4 divides top, multiples of 4 have weight zero. At the other
    // even denominators the numerator contains the sole factor of 2.
    if (top % 4) tree.visit(A, top, 2);
    std::vector<bool> composite(cut / 2 + 1);
    for (Word i = 1; i <= (cut - 1) / 2; ++i) {
        if (composite[i]) continue;
        const Word p = 2 * i + 1;
        if (p <= cut / p)
            for (Word j = p * p / 2; j <= cut / 2; j += p)
                composite[j] = true;
        tree.visit(A, top, p);
    }
    if (cut == top) return tree.finish();

    // For p>cut there is at most one multiple mp in (A,top]. Only sieve
    // the disjoint candidate intervals for those quotients m, not [1,top].
    std::vector<bool> segment;
    for (Word m = 1; m <= top / (cut + 1); ++m) {
        const Word lo = std::max(cut + 1, A / m + 1) | 1UL;
        const Word hi = top / m;
        if (lo > hi) continue;
        const Word count = (hi - lo) / 2 + 1;
        segment.assign(count, false);
        for (Word p = 3; p <= hi / p; p += 2) {
            if (composite[p / 2]) continue;
            Word delta = (p - lo % p) % p;
            if (delta & 1) delta += p;
            for (Word j = delta / 2; j < count; j += p)
                segment[j] = true;
        }
        for (Word j = 0; j < count; ++j)
            if (!segment[j]) tree.visit(A, top, lo + 2 * j);
    }
    return tree.finish();
}

} // namespace band
