#pragma once
// Standalone random access to conventional radix-2^B digits of 5^n.
// The only retained state is a small interpolation polynomial, its nodes
// and their denominators. No expansion or residue table of 5^n is stored.
#include <gmpxx.h>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace band {

class Power5 {
    using Word = unsigned long;
    using Wide = __uint128_t;
    Word n_, B_, count_;
    struct Node {
        mpz_class a, divisor, inverse;
        bool negative;
    };
    std::vector<Node> nodes_;
    std::vector<mpz_class> coeff_;
    mpz_class carry_bound_;

    // Consecutive Farey neighbors enclosing log2(5)-2 are
    // 3177513141378561833/9870257339578654810 and
    // 3605464778019473612/11199596541212005343. Their denominators
    // sum to more than 2^64. No n in the interface can separate the
    // floors of n times the lower endpoint and n times log2(5)-2.
    static Word digits(Word n, Word B) {
        static_assert(std::numeric_limits<Word>::digits<=64,"unsupported word size");
        if (!B) throw std::invalid_argument("zero power digit width");
        const Wide z = Wide(2)*n + Wide(n)*3177513141378561833ULL /
                                      9870257339578654810ULL;
        const Wide blocks = z/B + 1;
        if (blocks > std::numeric_limits<Word>::max())
            throw std::overflow_error("power digit count");
        return static_cast<Word>(blocks);
    }
    static Word bits(const mpz_class& x) {
        return static_cast<Word>(mpz_sizeinbase(x.get_mpz_t(),2));
    }

    // With R=2^B, the odd moduli R-a_i are pairwise coprime. Indeed any
    // common prime would divide 2*(j-i)*A, hence divide both offsets
    // and R. A includes all odd primes up to d.
    void prepare() {
        if(count_<=2 || B_<16 || Wide(count_)*count_>Wide(8)*B_)return;
        const Word d=count_+1;
        mpz_class A=1;
        for(Word p=3;p<=d;p+=2) {
            bool prime=true;
            for(Word t=3;t<=p/t;t+=2) if(p%t==0){prime=false; break;}
            if(prime)A*=p;
        }
        const mpz_class maximum=(2*d-1)*A;
        // Both bounds are conservative. They ensure cheap folding,
        // a large margin for rounding the CRT quotient, and a polynomial
        // with coefficients small relative to the chunk budget.
        if(bits(maximum)+3>B_/2 || bits(maximum*d)+4>B_ ||
           Wide(bits(maximum+1))*d>Wide(4)*B_)return;

        // P(X)=prod (X-a_i), with coefficients stored low first.
        coeff_.resize(d+1);
        coeff_[0]=1;
        nodes_.reserve(d);
        for(Word i=0;i<d;++i) {
            const mpz_class a=(2*i+1)*A;
            for(Word k=i+1;k>0;--k)
                coeff_[k]=coeff_[k-1]-a*coeff_[k];
            coeff_[0]*=-a;
            nodes_.push_back({a,1,0,false});
        }
        // Absolute coefficient sums for P and all P/(X-a_i) are bounded
        // by prod(1+a_i). Each raw block sum has magnitude < 2*d*R times
        // this quantity, hence incoming carries are at most carry_bound_.
        carry_bound_=4*d;
        for(auto& node:nodes_)carry_bound_*=1+node.a;
        for(auto& node:nodes_) {
            auto& D=node.divisor;
            for(const auto& other:nodes_) if(&other!=&node)D*=node.a-other.a;
            node.negative=(D<0);
            if(node.negative)D=-D;
            // D is the magnitude of P'(a_i). Only a tiny inverse is needed.
            mpz_class r=2;
            mpz_powm_ui(r.get_mpz_t(),r.get_mpz_t(),B_,D.get_mpz_t());
            r-=node.a;
            if(!mpz_invert(node.inverse.get_mpz_t(),r.get_mpz_t(),D.get_mpz_t()))
                throw std::logic_error("power interpolation moduli");
        }
    }

    // Only the last O(1+log d) squarings require modular reduction.
    // Fold each high part using R == a (mod R-a). For smaller exponents
    // the operands grow geometrically, with no full-width padding.
    mpz_class weight(const Node& node) const {
        const mpz_class mod=(mpz_class(1)<<B_)-node.a;
        mpz_class u=1,hi;
        auto reduce=[&]() {
            while(bits(u)>B_) {
                mpz_fdiv_q_2exp(hi.get_mpz_t(),u.get_mpz_t(),B_);
                mpz_fdiv_r_2exp(u.get_mpz_t(),u.get_mpz_t(),B_);
                mpz_addmul(u.get_mpz_t(),hi.get_mpz_t(),node.a.get_mpz_t());
            }
            if(u>=mod)u-=mod;
        };
        Word mask=1;
        while(mask<=n_/2)mask<<=1;
        for(;mask;mask>>=1) {
            u*=u;
            // Reduce before a last odd factor, even if the half power
            // fit in one block and the square only just overflowed it.
            if(n_&mask) {
                if(mask==1)reduce();
                u*=5;
            }
            reduce();
        }
        // Solve D u' == u (mod mod) by exact division. The multiplier
        // k in (u+k*mod)/D is found modulo D, never modulo a B-bit prime.
        const auto D=node.divisor.get_mpz_t();
        mpz_class k;
        mpz_mod(k.get_mpz_t(),u.get_mpz_t(),D);
        k*=-node.inverse;
        mpz_mod(k.get_mpz_t(),k.get_mpz_t(),D);
        mpz_addmul(u.get_mpz_t(),k.get_mpz_t(),mod.get_mpz_t());
        mpz_divexact(u.get_mpz_t(),u.get_mpz_t(),D);
        if(node.negative && u!=0)u=mod-u;
        return u;
    }

    // Raw signed coefficients at h and h-1 of
    // sum_j u_j P(X)/(X-a_j) - q P(X). At X=R this is exactly 5^n.
    std::pair<mpz_class,mpz_class> pair_at(Word h) const {
        const Word d=static_cast<Word>(nodes_.size());
        const Word p=bits(mpz_class(d))+4;
        mpz_class sum=0,high=0,low=0,c,top;
        for(const auto& node:nodes_) {
            const auto u=weight(node);
            mpz_fdiv_q_2exp(top.get_mpz_t(),u.get_mpz_t(),B_-p);
            sum+=top;
            // Synthetic division, using only the requested coefficients.
            c=1;
            for(Word k=d-1;k>h;--k)c=node.a*c+coeff_[k];
            mpz_addmul(high.get_mpz_t(),c.get_mpz_t(),u.get_mpz_t());
            if(h) {
                c=node.a*c+coeff_[h];
                mpz_addmul(low.get_mpz_t(),c.get_mpz_t(),u.get_mpz_t());
            }
        }
        // sum_j u_j/(R-a_j) = q + 5^n/P(R), with 5^n/P(R)<1/4.
        // Truncating u_j/R to p bits and dropping a_j introduces total
        // downward error less than d/2^p + d*max(a_j)/R <= 1/8.
        sum+=(mpz_class(1)<<(p-1));
        sum>>=p;
        high-=sum*coeff_[h];
        if(h)low-=sum*coeff_[h-1];
        return {std::move(high),std::move(low)};
    }

    // Small chunks: recursively square the half power one diagonal at
    // a time. Keep the carry, not the lower expansion. A child can use
    // the interpolation method once its offsets fit the chunk budget.
    mpz_class recursive_digit(Word h) const {
        if(count_<=2) {
            mpz_class v;
            mpz_ui_pow_ui(v.get_mpz_t(),5,n_);
            if(h)v>>=B_;
            mpz_fdiv_r_2exp(v.get_mpz_t(),v.get_mpz_t(),B_);
            return v;
        }
        Power5 child(n_/2,B_);
        mpz_class carry=0;
        for(Word k=0;;++k) {
            mpz_class diagonal=0;
            const Word first=k>=child.count_?k-child.count_+1:0;
            for(Word i=first;i<=k/2;++i) {
                const auto u=child.digit(i);
                if(2*i==k)diagonal+=u*u;
                else diagonal+=2*u*child.digit(k-i);
            }
            if(n_&1)diagonal*=5;
            carry+=diagonal;
            if(k==h)break;
            carry>>=B_;
        }
        mpz_fdiv_r_2exp(carry.get_mpz_t(),carry.get_mpz_t(),B_);
        return carry;
    }

public:
    Power5(Word n,Word chunk_bits)
        : n_(n),B_(chunk_bits),count_(digits(n,chunk_bits)) {prepare();}
    Word count() const {return count_;}

    mpz_class digit(Word h) const {
        if(h>=count_)return 0;
        if(nodes_.empty())return recursive_digit(h);
        auto row=pair_at(h);
        if(h==1)row.first+=row.second>>B_;
        if(h>=2) {
            const mpz_class lo=(row.second-carry_bound_)>>B_;
            const mpz_class hi=(row.second+carry_bound_)>>B_;
            if(lo==hi)row.first+=lo;
            else {
                // Ambiguous boundary. Reconstruct only the incoming carry
                // by a low-to-high pass, discarding each completed pair.
                mpz_class carry=0;
                Word k=0;
                if(h%2==0) {carry=pair_at(0).first>>B_; ++k;}
                for(;k<h-1;k+=2) {
                    const auto block=pair_at(k+1);
                    carry=(carry+block.second)>>B_;
                    carry=(carry+block.first)>>B_;
                }
                row.first+=(carry+row.second)>>B_;
            }
        }
        mpz_fdiv_r_2exp(row.first.get_mpz_t(),row.first.get_mpz_t(),B_);
        return std::move(row.first);
    }
};
} // namespace band
