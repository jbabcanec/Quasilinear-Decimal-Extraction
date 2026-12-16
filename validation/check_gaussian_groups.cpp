// Small exact controls for gaussian_groups.md. This test retains all
// reference fractions so it can check each block independently.
#include "../decimal_band_euler.hpp"
#include "../decimal_gaussian_class.hpp"
#include <iostream>
#include <map>
#include <tuple>

namespace {
using Word = unsigned long;
struct Gaussian { mpz_class x, y; };
struct Stats {
    Word hits = 0, shared = 0, updates = 0, restored = 0, blocks = 0;
    unsigned gaps = 0;
};

void require(bool test) {
    if (!test) throw std::logic_error("Gaussian fraction control failed");
}

mpz_class mod(const mpz_class& x, const mpz_class& q) {
    mpz_class y;
    mpz_mod(y.get_mpz_t(), x.get_mpz_t(), q.get_mpz_t());
    return y;
}

Gaussian power(Word e) {
    Gaussian v{1, 0};
    while (e--) v = {v.x - v.y, v.x + v.y};
    return v;
}

mpq_class fraction(const mpz_class& a, const mpz_class& b) {
    mpq_class z(a,b);
    z.canonicalize();
    return z;
}

mpz_class floor_q(const mpq_class& v) {
    mpz_class z;
    mpz_fdiv_q(z.get_mpz_t(), v.get_num_mpz_t(), v.get_den_mpz_t());
    return z;
}

mpq_class exact(Word A, Word s) {
    mpq_class total = 0;
    Gaussian v{1, 0};
    for (Word k = s; k; --k) {
        total += fraction(v.y, A+k);
        v = {v.x - v.y, v.x + v.y};
    }
    return total;
}

struct Group {
    std::vector<Word> primes;
    mpz_class Q = 1;
    Gaussian U{0,0};
    std::unique_ptr<band::PrimeClass> implementation;
};

struct Event { Group* state; Word m, gap; };

void sweep(Word first, Word end, Word s, const std::vector<Word>& cuts,
           const std::vector<Word>& primes, std::vector<mpq_class>& exact_sum,
           std::vector<mpq_class>* estimates, Word D, Stats& stats) {
    std::map<std::tuple<Word,Word,Word>,Group> groups;
    for (auto p : primes) {
        const Word rank = static_cast<Word>(
            std::upper_bound(cuts.begin(), cuts.end(), p) - cuts.begin());
        auto& group = groups[{p%4, p/s, rank}];
        group.primes.push_back(p);
        group.Q *= p;
    }
    std::vector<std::vector<Event>> events(end - first);
    for (auto& entry : groups) {
        auto& group = entry.second;
        const Word p = group.primes.front();
        const Word lo = first*s/p+1, hi = end*s/p;
        if (lo > hi) continue;
        if (group.primes.size() > 1) ++stats.shared;
        group.implementation = std::make_unique<band::PrimeClass>(s,lo);
        for (auto it = group.primes.rbegin(); it != group.primes.rend(); ++it)
            group.implementation->add(*it);
        group.implementation->finish();
        for (auto q : group.primes) {
            require(first*s/q+1 == lo && end*s/q == hi);
            const auto v = power(s - 1 - (q*lo - 1)%s);
            group.U.x += (group.Q/q)*v.x;
            group.U.y += (group.Q/q)*v.y;
        }
        group.U = {mod(group.U.x,group.Q), mod(group.U.y,group.Q)};
        Word prev = 0;
        for (Word m = lo; m <= hi; ++m) {
            const Word j = (p*m - 1)/s;
            events[j-first].push_back({&group,m,m == lo ? 0 : j-prev});
            prev = j;
        }
    }
    for (Word j = first; j < end; ++j) {
        for (const auto& event : events[j-first]) {
            auto& group = *event.state;
            const auto& Q = group.Q;
            auto& U = group.U;
            const auto p = group.primes.front(), m = event.m;
            if (event.gap) {
                const auto diff = event.gap - p/s;
                require(diff <= 1);
                stats.gaps |= 1U << diff;
                ++stats.updates;
                const long sign = p%4 == 1 ? 1 : -1;
                mpz_class c = (Q+1)/2;
                c <<= event.gap*s/2;
                U = {mod(c*(U.x + sign*U.y), Q), mod(c*(U.y - sign*U.x), Q)};
            }
            const auto r = mpz_fdiv_ui(Q.get_mpz_t(), m);
            const Word inv = m == 1 ? 0 : band::fraction_detail::inverse(r,m);
            const mpz_class z = mod(-U.y*inv, m);
            const mpz_class y = (U.y+z*Q)/m;
            require(y >= 0 && y < Q && y*m == U.y+z*Q);
            const auto produced = group.implementation->hit(m);
            require(produced.num == y && produced.den == Q);
            for (auto q : group.primes) {
                ++stats.hits;
                require((q*m-1)/s == j);
                const auto v = power((j+1)*s-q*m);
                require(mod(U.x-(Q/q)*v.x, q) == 0);
                require(mod(m*y-(Q/q)*v.y, q) == 0);
            }
            const auto f = fraction(y,Q);
            exact_sum[j] += f;
            if (estimates) (*estimates)[j] += fraction(floor_q(f << D), mpz_class(1)<<D);
        }
    }
}

void check(Word s, Word J, Word count, Stats& stats) {
    const Word T = J*s, t = count*s;
    require(s > J);
    std::vector<bool> composite(T+1);
    std::vector<Word> small, local, large, cuts;
    for (Word p = 2; p <= T; ++p) {
        if (composite[p]) continue;
        for (Word k = 2*p; k <= T; k += p) composite[k] = true;
        (p <= s ? small : p <= t ? local : large).push_back(p);
    }
    for (Word j = 0; j <= J; ++j)
        for (Word m = 1; m <= J; ++m) cuts.push_back(j*s/m+1);
    std::sort(cuts.begin(), cuts.end());
    std::vector<mpq_class> Y(J), Z(J), estimate(J);
    const Word D = static_cast<Word>(mpz_sizeinbase(mpz_class(T).get_mpz_t(),2))+4;
    for (std::size_t lo = 0; lo < large.size();) {
        std::size_t hi = lo;
        Word length = 0;
        while (hi < large.size()) {
            length += static_cast<Word>(mpz_sizeinbase(mpz_class(large[hi]).get_mpz_t(),2));
            if (length > t) break;
            ++hi;
        }
        require(hi > lo);
        const std::vector<Word> segment(large.begin()+lo,large.begin()+hi);
        sweep(0,J,s,cuts,segment,Z,&estimate,D,stats);
        lo = hi;
    }
    for (Word lo = 0; lo < J; lo += count) {
        const Word end = std::min(lo+count,J);
        sweep(lo,end,s,cuts,local,Y,nullptr,D,stats);
        for (Word j = lo; j < end; ++j) {
            ++stats.blocks;
            band::fraction_detail::Tree tree;
            for (auto p : small) tree.visit(j*s,(j+1)*s,p);
            const auto small_f = tree.finish();
            Y[j] += fraction(small_f.num, small_f.den);
            Y[j] -= floor_q(Y[j]);
            const auto H = exact(j*s,s);
            const mpq_class I = H-Y[j]-Z[j];
            require(I.get_den() == 1 && Z[j] >= estimate[j] &&
                    Z[j]-estimate[j] < mpq_class(1,16));
            if (j < 2) continue;
            Word d = 0;
            for (Word k = j; k > 1; k >>= 1) ++d;
            const Word r = 4*((s+8*d-1)/(8*d));
            const auto row = band::euler_detail::direct(j*s,r);
            const auto E = fraction(row.num << (s/2),row.den);
            require(abs(E-H) < mpq_class(1,8));
            require(floor_q(E-Y[j]-estimate[j]+mpq_class(1,2)) == I);
            ++stats.restored;
        }
    }
}
} // namespace

int main() {
    Stats stats;
    check(16, 11, 3, stats);
    check(48, 31, 5, stats);
    check(128, 43, 6, stats);
    check(256, 63, 9, stats);
    require(stats.shared && stats.gaps == 3 && stats.restored);
    std::cout << stats.blocks << " exact blocks, " << stats.restored << " restored, "
              << stats.hits << " prime hits, " << stats.shared << " multi-prime classes, "
              << stats.updates << " Gaussian updates, both block gaps checked\n";
}
