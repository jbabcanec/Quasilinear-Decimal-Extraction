#pragma once

// Included inside namespace atom after the shared GMP / FLINT helpers.
struct FactorialRequest {
    u64 k, p, m;
    u64 answer = 0;
};

namespace factorial_detail {
// At index k the exact state is
//   k! * (binom(r,k) D^k, sum_{j=0}^k binom(r,j) D^j, 1).
// A transfer (a,b,c) maps (x,y,z) to (ax, bx+cy, cz).
struct Triple {
    mpz_class x, y, z;
};

inline Triple apply(const Triple& t, const Triple& v) {
    if (t.y == 0 && t.x == 1 && t.z == 1) return v;
    auto y = big_product(t.y, v.x);
    y += big_product(t.z, v.y);
    return {big_product(t.x, v.x), std::move(y), big_product(t.z, v.z)};
}

// The steps in (lo,hi] are independent of the requested moduli.
inline Triple transfer(u64 r, std::int64_t D, u64 lo, u64 hi) {
    if (hi - lo <= 8) {
        Triple t{1, 0, 1};
        for (u64 j = lo + 1; j <= hi; ++j) {
            // The two factors separately fit Windows' 32-bit long.
            mpz_mul_ui(t.x.get_mpz_t(), t.x.get_mpz_t(),
                       static_cast<unsigned long>(r + 1 - j));
            mpz_mul_si(t.x.get_mpz_t(), t.x.get_mpz_t(), static_cast<long>(D));
            mpz_mul_ui(t.y.get_mpz_t(), t.y.get_mpz_t(), static_cast<unsigned long>(j));
            t.y += t.x;
            mpz_mul_ui(t.z.get_mpz_t(), t.z.get_mpz_t(), static_cast<unsigned long>(j));
        }
        return t;
    }
    const u64 mid = lo + (hi - lo) / 2;
    const auto left = transfer(r, D, lo, mid);
    return apply(transfer(r, D, mid, hi), left);
}

struct Node {
    Triple t;
    mpz_class modulus;
};

struct Tree {
    u64 r;
    std::int64_t D;
    std::vector<FactorialRequest>& requests;
    const std::vector<u64>& order;
    std::vector<Node> nodes;

    FactorialRequest& at(std::size_t i) const {
        return requests[static_cast<std::uint32_t>(order[i])];
    }
    // Each leaf is a request, including repeated requests at one index.
    // Its outgoing transfer advances exactly to the next request. On the
    // last leaf of a piece the state remains at that leaf's index.
    void build(std::size_t id, std::size_t lo, std::size_t hi, u64 end_k) {
        auto& a = nodes[id];
        if (hi == lo + 1) {
            const auto& q = at(lo);
            a.t = transfer(r, D, q.k, end_k);
            if (q.k < q.p) {
                a.modulus = static_cast<unsigned long>(q.m);
            } else {
                // p^2 > r, so v_p(k!) = floor(k/p) exactly.
                a.modulus = power(q.p, q.k / q.p);
                mpz_mul_ui(a.modulus.get_mpz_t(), a.modulus.get_mpz_t(),
                           static_cast<unsigned long>(q.m));
            }
            return;
        }
        const auto mid = lo + (hi - lo) / 2;
        const auto left = id + 1, right = id + 2 * (mid - lo);
        build(left, lo, mid, at(mid).k);
        build(right, mid, hi, end_k);
        a.t = apply(nodes[right].t, nodes[left].t);
        a.modulus = big_product(nodes[left].modulus, nodes[right].modulus);
    }

    static u64 residue(const mpz_class& value, const mpz_class& m,
                       const mpz_class& loss) {
        mpz_class v;
        floor_remainder(v, value, m);
        exact_quotient(v, v, loss);
        return mpz_get_ui(v.get_mpz_t());
    }

    void visit(std::size_t id, std::size_t lo, std::size_t hi, const Triple& input) {
        const auto& m = nodes[id].modulus;
        if (hi == lo + 1) {
            auto& q = at(lo);
            const auto word = static_cast<unsigned long>(q.m);
            u64 y, z;
            if (q.k < q.p) {
                y = mpz_fdiv_ui(input.y.get_mpz_t(), word);
                z = mpz_fdiv_ui(input.z.get_mpz_t(), word);
            } else {
                mpz_class loss;
                mpz_divexact_ui(loss.get_mpz_t(), m.get_mpz_t(), word);
                y = residue(input.y, m, loss);
                z = residue(input.z, m, loss);
            }
            q.answer = WordModulus(q.m).multiply(y, invmod(z, q.m));
            return;
        }
        Triple v;
        floor_remainder(v.x, input.x, m);
        floor_remainder(v.y, input.y, m);
        floor_remainder(v.z, input.z, m);
        const auto mid = lo + (hi - lo) / 2;
        const auto left = id + 1, right = id + 2 * (mid - lo);
        visit(left, lo, mid, v);
        visit(right, mid, hi, apply(nodes[left].t, v));
    }
};
} // namespace factorial_detail

inline void factorial_prefixes(u64 r, std::int64_t D,
                               std::vector<FactorialRequest>& requests) {
    if (requests.empty()) return;
    if (r > UINT32_MAX || requests.size() > UINT32_MAX || D < INT32_MIN || D > INT32_MAX)
        throw std::overflow_error("factorial prefix range");
    std::vector<u64> order;
    order.reserve(requests.size());
    for (std::size_t i = 0; i < requests.size(); ++i) {
        const auto& q = requests[i];
        if (q.k >= r || q.p < 3 || q.p > q.m || q.m > UINT32_MAX || q.p <= r / q.p)
            throw std::invalid_argument("factorial prefix request");
        order.push_back((q.k << 32) | i);
    }
    std::sort(order.begin(), order.end());
    factorial_detail::Tree tree{r, D, requests, order, {}};
    factorial_detail::Triple prefix{1, 1, 1};
    u64 cursor = 0;
    // Bound both the transfer and modulus mass, including inflated powers.
    // Only the exact state at the last index crosses a piece boundary.
    const u64 budget = std::max<u64>(32768, 8 * r);
    const u64 step_bits = 2 * ::bits(r) + ::bits(static_cast<u64>(D < 0 ? -D : D)) + 2;
    const u64 span = std::max<u64>(1, budget / step_bits);
    for (std::size_t lo = 0; lo < order.size();) {
        const u64 first = tree.at(lo).k;
        while (cursor < first) {
            const u64 end = std::min(first, cursor + span);
            prefix = factorial_detail::apply(
                factorial_detail::transfer(r, D, cursor, end), prefix);
            cursor = end;
        }
        u64 charged = 0, last = first;
        std::size_t hi = lo;
        for (; hi < order.size(); ++hi) {
            const auto& q = tree.at(hi);
            const u64 charge = (q.k - last) * step_bits + ::bits(q.m)
                             + (q.k / q.p) * ::bits(q.p);
            if (hi > lo && charged + charge > budget) break;
            charged += charge;
            last = q.k;
        }
        tree.nodes.resize(2 * (hi - lo) - 1);
        tree.build(0, lo, hi, last);
        tree.visit(0, lo, hi, prefix);
        if (hi < order.size() && last != cursor)
            prefix = factorial_detail::apply(tree.nodes[0].t, prefix);
        cursor = last;
        lo = hi;
    }
}
