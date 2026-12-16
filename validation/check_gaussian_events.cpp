// g++ -std=c++17 -O2 validation/check_gaussian_events.cpp -lgmpxx -lgmp -o check_events
#include "../decimal_gaussian_events.hpp"
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

using Word = unsigned long;
using Signature = std::vector<Word>;
using Events = std::map<std::pair<Word,mpz_class>,std::vector<Word>>;
static Word cases = 0, bands = 0, visits = 0, multi = 0;

static bool prime(Word p) {
    for (Word i = 2; i <= p/i; ++i) if (p%i == 0) return false;
    return p > 1;
}

static void check(Word s, Word first, Word end, Word low, Word high, Word budget) {
    const Word A = s*first, T = s*end;
    high = std::min(high,T);
    // Reference only. Build the full signature of every active prime.
    std::map<Signature,std::vector<Word>> classes;
    std::vector<Events> expected;
    auto finish = [&]() {
        if (classes.empty()) return;
        auto& batch = expected.emplace_back();
        for (const auto& [key,primes] : classes) {
            mpz_class q = 1;
            for (Word p : primes) q *= p;
            for (Word z = 3; z < key.size(); ++z) batch[{key[z],q}] = primes;
        }
        classes.clear();
    };
    Word left = budget;
    for (Word p = low+1; p <= high; ++p) if (prime(p)) {
        const mpz_class z = p;
        const Word bits = mpz_sizeinbase(z.get_mpz_t(),2);
        if (bits > left) { finish(); left = budget; }
        left -= std::min(left,bits);
        Signature key{p%4,p/s,A/p+1};
        for (Word m = A/p+1; m <= T/p; ++m) key.push_back((m*p-1)/s);
        if (key.size() > 3) classes[key].push_back(p);
    }
    finish();

    Word ix = 0, prev = first;
    band::grouped(s,first,end,low,high,budget,[&](Word j, band::Fraction x) {
        if (ix >= expected.size() || j < prev) throw std::runtime_error("event order");
        auto& batch = expected[ix];
        if (j == end) {
            if (x.num != 0 || x.den != 1 || !batch.empty()) throw std::runtime_error("sentinel");
            ++ix; ++bands; prev = first;
            return;
        }
        prev = j;
        auto it = batch.find({j,x.den});
        if (it == batch.end() || x.num < 0 || x.num >= x.den)
            throw std::runtime_error("signature or representative");
        ++visits;
        if (it->second.size() > 1) ++multi;
        for (Word p : it->second) {
            // Independently multiply by 1+i, one step per exponent.
            const Word m = j*s/p+1, e = (j+1)*s-p*m;
            const long modulus = static_cast<long>(p);
            long re = 1, im = 0;
            for (Word k = 0; k < e; ++k) {
                const long c = re;
                re = (re-im)%modulus;
                im = (c+im)%modulus;
            }
            const mpz_class residual = m*x.num - (x.den/p)*im;
            if (!mpz_divisible_ui_p(residual.get_mpz_t(),p))
                throw std::runtime_error("incorrect Gaussian numerator");
        }
        batch.erase(it);
    });
    if (ix != expected.size()) throw std::runtime_error("missing band");
    ++cases;
}

int main() {
    for (Word s : {8,16,24,64,128,256}) for (Word end : {1,2,7,16,33,57}) {
        const Word low = std::max(s,band::fraction_detail::isqrt(end*s));
        for (Word first : {0UL,end/2,end-1,end}) for (Word budget : {1,9,23,99,15000}) {
            check(s,first,end,low,end*s,budget);
            check(s,first,end,low+3,end*s/3+13,budget);
        }
    }
    check(2048,1,12,2048,24576,20000);
    std::cout << cases << " cases, " << bands << " bands, " << visits
              << " events, " << multi << " multi-prime events passed\n";
}
