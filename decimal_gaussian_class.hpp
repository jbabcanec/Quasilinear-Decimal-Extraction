#pragma once

#include "decimal_band_fraction.hpp"
#include <memory>
#include <utility>
#include <vector>

namespace band {

// One class of primes with the same sequence of block hits.
// See validation/gaussian_groups.md. The caller supplies distinct odd
// primes, one common hit schedule, and consecutive cofactors below them.
class PrimeClass {
    using Word = fraction_detail::Word;
    using Wide = fraction_detail::Wide;

    struct Residue {
        mpz_class x, y, q;
    };
    struct Multi {
        std::vector<Word> primes;
        Residue u;
        mpz_class scale[2];
    };
    Word s_, first_, next_, p_ = 0, rem_ = 0;
    Word x_ = 0, y_ = 0, scale_[2]{};
    bool ready_ = false;
    // A singleton stays entirely in word arithmetic until the output.
    std::unique_ptr<Multi> multi_;

    Word exponent(Word p) const {
        const Word r = fraction_detail::mul(p, first_, s_);
        return r ? s_ - r : 0;
    }

    std::pair<Word,Word> initial(Word p) const {
        const Word e = exponent(p), w = fraction_detail::pow2mod(e / 2, p);
        const Word x = (e & 3) == 2 ? 0 : ((e + 2) & 4) ? p - w : w;
        const Word y = !(e & 3) ? 0 : (e & 4) ? p - w : w;
        return {x,y};
    }

    // Merge real and imaginary residues over the same product q.
    Residue build(std::size_t lo, std::size_t hi) const {
        if (hi == lo + 1) {
            const Word p = multi_->primes[lo];
            const auto v = initial(p);
            return {v.first, v.second, p};
        }
        const auto mid = lo + (hi - lo) / 2;
        const auto a = build(lo,mid), b = build(mid,hi);
        Residue r{a.x*b.q, a.y*b.q, a.q*b.q};
        mpz_addmul(r.x.get_mpz_t(), b.x.get_mpz_t(), a.q.get_mpz_t());
        mpz_addmul(r.y.get_mpz_t(), b.y.get_mpz_t(), a.q.get_mpz_t());
        if (r.x >= r.q) r.x -= r.q;
        if (r.y >= r.q) r.y -= r.q;
        return r;
    }

    // Multiply U by 2^(gap*s/2-1) times (1-i^p). The two possible
    // gaps are floor(p/s) and its successor. rem_ is the exponent at
    // the previous hit of the representative p_.
    void advance() {
        const Word delta = p_ % s_;
        const bool extra = rem_ < delta;
        rem_ = extra ? rem_ + (s_ - delta) : rem_ - delta;
        if (!multi_) {
            const Word sum = x_ >= p_ - y_ ? x_ - (p_ - y_) : x_ + y_;
            const Word diff = x_ >= y_ ? x_ - y_ : p_ - (y_ - x_);
            const Word c = scale_[extra];
            if ((p_ & 3) == 1) {
                x_ = fraction_detail::mul(sum,c,p_);
                y_ = fraction_detail::mul(diff ? p_ - diff : 0,c,p_);
            } else {
                x_ = fraction_detail::mul(diff,c,p_);
                y_ = fraction_detail::mul(sum,c,p_);
            }
            return;
        }
        auto& u = multi_->u;
        const auto& c = multi_->scale[extra];
        mpz_class sum = u.x + u.y;
        if ((p_ & 3) == 1) {
            u.y -= u.x;
            u.x.swap(sum);
        } else {
            u.x -= u.y;
            u.y.swap(sum);
        }
        u.x *= c;
        u.y *= c;
        mpz_mod(u.x.get_mpz_t(), u.x.get_mpz_t(), u.q.get_mpz_t());
        mpz_mod(u.y.get_mpz_t(), u.y.get_mpz_t(), u.q.get_mpz_t());
    }

    static Word correction(Word q, Word v, Word m) {
        if (!v) return 0;
        return fraction_detail::mul(m-v, fraction_detail::inverse(q,m), m);
    }

public:
    PrimeClass(Word s, Word first_cofactor)
        : s_(s), first_(first_cofactor), next_(first_cofactor) {
        if (!s_ || s_ % 8 || !first_)
            throw std::invalid_argument("invalid Gaussian class parameters");
    }

    void add(Word p) {
        if (ready_ || p <= s_ || p <= first_ || !(p & 1))
            throw std::invalid_argument("invalid Gaussian class prime");
        if (!p_) { p_ = p; return; }
        if ((p & 3) != (p_ & 3) || p/s_ != p_/s_ ||
            (Wide(p)*first_-1)/s_ != (Wide(p_)*first_-1)/s_)
            throw std::invalid_argument("inconsistent Gaussian class");
        if (!multi_) {
            multi_ = std::make_unique<Multi>();
            multi_->primes.push_back(p_);
        }
        multi_->primes.push_back(p);
        p_ = std::min(p_,p);
    }

    void finish() {
        if (!p_ || ready_) throw std::logic_error("empty or finished Gaussian class");
        rem_ = exponent(p_);
        const Word e = (p_/s_)*(s_/2)-1;
        if (!multi_) {
            const auto v = initial(p_);
            x_ = v.first;
            y_ = v.second;
            scale_[0] = fraction_detail::pow2mod(e,p_);
            scale_[1] = fraction_detail::pow2mod(e+s_/2,p_);
        } else {
            multi_->u = build(0,multi_->primes.size());
            std::vector<Word>().swap(multi_->primes);
            const mpz_class two = 2;
            for (Word i = 0; i < 2; ++i)
                mpz_powm_ui(multi_->scale[i].get_mpz_t(), two.get_mpz_t(),
                            e+i*(s_/2), multi_->u.q.get_mpz_t());
        }
        ready_ = true;
    }

    Fraction hit(Word m) {
        if (!ready_ || m != next_ || m >= p_)
            throw std::invalid_argument("out-of-order Gaussian class hit");
        if (m != first_) advance();
        ++next_;
        if (!multi_) {
            if (m == 1 || !y_) return {y_,p_};
            const Word z = correction(p_%m,y_%m,m);
            return {static_cast<Word>((Wide(z)*p_+y_)/m),p_};
        }
        const auto& u = multi_->u;
        if (m == 1 || u.y == 0) return {u.y,u.q};
        const Word z = correction(mpz_fdiv_ui(u.q.get_mpz_t(),m),
                                  mpz_fdiv_ui(u.y.get_mpz_t(),m),m);
        Fraction out{u.y,u.q};
        mpz_addmul_ui(out.num.get_mpz_t(), u.q.get_mpz_t(), z);
        mpz_divexact_ui(out.num.get_mpz_t(), out.num.get_mpz_t(), m);
        return out;
    }
};
} // namespace band
