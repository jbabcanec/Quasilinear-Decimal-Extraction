#pragma once

#include "decimal_band_fraction.hpp"
#include <algorithm>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>

namespace band {
struct Request {
    unsigned long h, p, value = 0;
};

namespace row_detail {
using Word = unsigned long;
using Index = std::size_t;

// B=1+i. Reversal sends e_h to W_j, j=r-1-h, where
// W_j=[x^j](1-x)^r/(1-Bx). Start with (X,Y,Z)=(1,1,1) at j=0.
// At j, the exact state is j! ((-1)^j binom(r,j), W_j, 1).
// A transfer maps it to (a X, (b+i d) X + c B^len Y, c Z).
// The same fields store a state (a,b+i d,c) as the right operand.
struct Block {
    mpz_class a, b, d, c;
    Word len = 0;
};

inline void rotate(mpz_class& x, mpz_class& y, Word len) {
    if (len & 1) {
        mpz_class t = x - y;
        y += x;
        x = std::move(t);
    }
    if (len & 2) {
        x.swap(y);
        x = -x;
    }
    if (len & 4) {
        x = -x;
        y = -y;
    }
    x <<= len / 2;
    y <<= len / 2;
}

inline Block apply(const Block& t, const Block& v) {
    if (!t.len) return v;
    Block out{t.a * v.a, t.c * v.b, t.c * v.d, t.c * v.c, t.len + v.len};
    rotate(out.b, out.d, t.len);
    mpz_addmul(out.b.get_mpz_t(), t.b.get_mpz_t(), v.a.get_mpz_t());
    mpz_addmul(out.d.get_mpz_t(), t.d.get_mpz_t(), v.a.get_mpz_t());
    return out;
}

// Ordered product on (lo,hi]. The denominator at query j is j!, a
// unit for every requested prime, so no inflated moduli are needed.
inline Block transfer(Word r, Word lo, Word hi) {
    if (hi - lo <= 12) {
        Block out{1, 0, 0, 1, hi - lo};
        for (Word j = lo + 1; j <= hi; ++j) {
            out.a *= r - (j - 1);
            out.a = -out.a;
            rotate(out.b, out.d, 1);
            out.b *= j;
            out.b += out.a;
            out.d *= j;
            out.c *= j;
        }
        return out;
    }
    const Word mid = lo + (hi - lo) / 2;
    return apply(transfer(r, mid, hi), transfer(r, lo, mid));
}

struct Node {
    Block t;
    mpz_class modulus;
};

struct Piece {
    Word r;
    std::vector<Request>& jobs;
    const std::vector<Index>& order;
    std::vector<Node> nodes;

    Word index(Index i) const { return r - 1 - jobs[order[i]].h; }

    // A leaf stores its own query modulus and the transfer to the next
    // index. Queries at the same index therefore get identity transfers.
    void build(Index id, Index lo, Index hi, Word end) {
        auto& node = nodes[id];
        if (hi == lo + 1) {
            node.modulus = jobs[order[lo]].p;
            node.t = transfer(r, index(lo), end);
            return;
        }
        const Index mid = lo + (hi - lo) / 2;
        const Index left = id + 1, right = id + 2 * (mid - lo);
        build(left, lo, mid, index(mid));
        build(right, mid, hi, end);
        node.t = apply(nodes[right].t, nodes[left].t);
        node.modulus = nodes[left].modulus * nodes[right].modulus;
    }

    void visit(Index id, Index lo, Index hi, const Block& input) const {
        if (hi == lo + 1) {
            auto& q = jobs[order[lo]];
            const Word y = mpz_fdiv_ui(input.d.get_mpz_t(), q.p);
            const Word z = mpz_fdiv_ui(input.c.get_mpz_t(), q.p);
            q.value = fraction_detail::mul(y, fraction_detail::inverse(z, q.p), q.p);
            return;
        }
        const auto& m = nodes[id].modulus;
        const Block v{input.a % m, input.b % m, input.d % m, input.c % m};
        const Index mid = lo + (hi - lo) / 2;
        const Index left = id + 1, right = id + 2 * (mid - lo);
        visit(left, lo, mid, v);
        visit(right, mid, hi, apply(nodes[left].t, v));
    }
};
} // namespace row_detail

// For r divisible by 4, Im [x^h](1-(1-x)^r)/(1+i-x) modulo p.
// Callers supply odd primes p>r. Only the value fields are modified.
inline void coefficients(unsigned long r, std::vector<Request>& jobs) {
    using namespace row_detail;
    if (r % 4) throw std::invalid_argument("band row length must be divisible by 4");
    if (jobs.empty()) return;
    if (jobs.size() > std::numeric_limits<Index>::max() - r)
        throw std::overflow_error("band row too large");
    for (const auto& q : jobs)
        if (q.h >= r || q.p <= r || !(q.p & 1))
            throw std::invalid_argument("invalid band row request");
    std::vector<Index> order(jobs.size());
    std::iota(order.begin(), order.end(), Index(0));
    std::sort(order.begin(), order.end(), [&](Index a, Index b) {
        return jobs[a].h > jobs[b].h;
    });

    // Bound both the number of queried moduli and the transfer length
    // per piece. Across log levels the live tree then needs O((r+J) log U)
    // bits for J jobs. Only one exact incoming prefix survives a boundary.
    const Index size = jobs.size() + r;
    Index levels = 0;
    for (Index k = size; k; k >>= 1) ++levels;
    const Index span = std::max<Index>(1, size / levels);
    Block prefix{1, 1, 0, 1};
    Word cursor = 0;
    for (Index lo = 0; lo < order.size();) {
        Piece tree{r, jobs, order, {}};
        const Word first = tree.index(lo);
        while (cursor < first) {
            const Word end = cursor + static_cast<Word>(std::min<Index>(span, first - cursor));
            prefix = apply(transfer(r, cursor, end), prefix);
            cursor = end;
        }
        Index hi = lo + 1;
        while (hi < order.size() && hi - lo < span && tree.index(hi) - first <= span)
            ++hi;
        const Word last = tree.index(hi - 1);
        tree.nodes.resize(2 * (hi - lo) - 1);
        tree.build(0, lo, hi, last);
        tree.visit(0, lo, hi, prefix);
        if (hi < order.size() && last != cursor)
            prefix = apply(tree.nodes.front().t, prefix);
        cursor = last;
        lo = hi;
    }
}
} // namespace band
