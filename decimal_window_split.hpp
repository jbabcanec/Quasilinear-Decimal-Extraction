#pragma once
// Include in namespace hyperwin. All intervals (l,h] refer to k >= 1.
// The k=0 constant is added after the tree. See split_series below.
namespace chud_split {
static constexpr u64 intercept=13591409, slope=545140134;
static constexpr u64 odd_base=10005ULL*10005*3335; // (640320^3/24) / 2^15
static constexpr u64 small_width=64;

static u64 binary_scale(u64 l,u64 h) {
    // 15(h-l) + 3 v2(h!/l!)
    return 18*(h-l)+3*__builtin_popcountll(l)-3*__builtin_popcountll(h);
}

struct Plan {
    const u64 n;
    std::vector<u64> primes;
    std::vector<mpz_class> odd;

    explicit Plan(u64 count):n(count),primes(primes_to(n)),odd(bits(n-1)) {
        if(!odd.empty()) odd[0]=integer(odd_base);
    }
    void powers(u64 first,u64 end) {
        for(u64 i=std::max<u64>(first,1);i<end;++i)
            odd[i]=big_product(odd[i-1],odd[i-1]);
    }

    // At q=p^e, p>3, three numerator factors hit before each k multiple
    // of q. The hits occur at ceil(q/6), ceil(q/2), ceil(5q/6) mod q.
    // For p=3 just (2k-1) hits. Two residual powers from each k^3 hit
    // then remain in the denominator. All p=2 powers are shifts.
    static unsigned hits(u64 r,u64 q,bool three) {
        if(three) return 2*r>=q;
        return unsigned(6*r>=q)+unsigned(2*r>=q)+unsigned(6*r>=5*q);
    }

    // A numerator hit can cancel only at the next multiple of q in
    // the denominator. This preserves every intermediate partial sum.
    // At a merge only hits still pending on the left and settled on the
    // right can cancel. No hit lies closer than q/6 to its settlement.
    template<bool raw>
    mpz_class cancellation(u64 l,u64 m,u64 h) const {
        std::vector<std::uint32_t> factors;
        const u64 cap=std::min(h,6*(h-l));
        const u64 width=h-l;
        factors.reserve(std::min<u64>(primes.size(),width/2+8));
        for(const u64 p:primes) {
            if(p>cap) break;
            if(p==2) continue;
            const bool three=p==3;
            u64 exponent=0;
            for(u64 q=p;q<=cap;q*=p) {
                if constexpr(raw) {
                    const u64 r=l%q, count=(r+width)/q;
                    if(count) exponent+=count*(three?1:3)-hits(r,q,three);
                } else {
                    const u64 r=m%q;
                    if(r+(h-m)<q) continue;
                    exponent+=hits(r,q,three);
                    if(r>=m-l) exponent-=hits(r-(m-l),q,three);
                }
            }
            while(exponent) {
                u64 v=p;
                --exponent;
                while(exponent && v*p<=UINT32_MAX) { v*=p; --exponent; }
                factors.push_back(static_cast<std::uint32_t>(v));
            }
        }
        return denominator_product(factors);
    }

    static PQT leaf(u64 k) {
        const u128 p=static_cast<u128>(6*k-5)*(2*k-1)*(6*k-1);
        const u64 u=k>>__builtin_ctzll(k);
        const u128 q=static_cast<u128>(u)*u*u;
        const u64 lin=intercept+slope*k;
        PQT z{integer128(p),integer128(q),{}};
        if(k<(1ULL<<23)) z.t=integer128(p*lin);
        else z.t=big_product(z.p,integer(lin));
        if(k&1) mpz_neg(z.t.get_mpz_t(),z.t.get_mpz_t());
        return z;
    }

    // Only the inner pair carries the cross-cancellation. Store the
    // residual odd Q alone, with odd_base^(h-l) and all 2 shifts implicit.
    // The far left Q and far right P are dead along the outer spines.
    template<bool raw>
    PQT combine(PQT x,PQT y,u64 l,u64 m,u64 h) const {
        if constexpr(!raw) {
            const auto g=cancellation<false>(l,m,h);
            if(g!=1) {
                exact_quotient(x.p,x.p,g);
                exact_quotient(y.q,y.q,g);
            }
        }
        PQT z;
        if(h!=n) z.p=big_product(x.p,y.p);
        if(l!=0) z.q=big_product(x.q,y.q);
        mpz_class().swap(x.q);
        mpz_class().swap(y.p);
        const auto& base=odd[__builtin_ctzll(h-m)];
        if(y.q!=1) y.q=big_product(y.q,base);
        else y.q=base;
        z.t=big_product(x.t,y.q);
        mpz_class().swap(x.t);
        mpz_class().swap(y.q);
        z.t<<=static_cast<mp_bitcnt_t>(binary_scale(m,h));
        z.t+=big_product(x.p,y.t);
        return z;
    }

    // The right child always has a power-of-two length.
    template<bool raw>
    PQT visit(u64 l,u64 h) const {
        const u64 w=h-l;
        if(w==1) return leaf(h);
        if constexpr(!raw) {
            if(w<=small_width) {
                auto z=visit<true>(l,h);
                const auto g=cancellation<true>(l,l,h);
                if(g!=1) {
                    if(h!=n) exact_quotient(z.p,z.p,g);
                    if(l!=0) exact_quotient(z.q,z.q,g);
                    exact_quotient(z.t,z.t,g);
                }
                return z;
            }
        }
        const u64 m=h-(1ULL<<(bits(w-1)-1));
        return combine<raw>(visit<raw>(l,m),visit<raw>(m,h),l,m,h);
    }

    // All odd factorial contributions cancel except 3^(2*v3(n!)).
    // Combine that power with odd_base^n using 2*v3(n!) = n-s_3(n).
    mpz_class denominator() const {
        u64 sum=0;
        for(u64 v=n;v;v/=3) sum+=v%3;
        auto d=power(10005,3*n);
        if(sum) {
            const auto f=power(3,sum);
            exact_quotient(d,d,f);
        }
        d<<=static_cast<mp_bitcnt_t>(binary_scale(0,n));
        return d;
    }
};
} // namespace chud_split

// S_K = sum_{0<=k<K} (-1)^k (13591409+545140134k)
//       * (6k)! / ((3k)!(k!)^3 640320^(3k)).
// Return t/q = S_K. The transfer p is not needed at the root.
static PQT split_series(u64 K,unsigned threads) {
    if(!K || K-1>UINT32_MAX/18) throw std::invalid_argument("hypergeometric series length");
    if(K==1) return {0,1,integer(chud_split::intercept)};
    const u64 n=K-1;
    chud_split::Plan plan(n);
    u64 tile=chud_split::small_width;
    while(tile*8*std::max(1u,threads)<n) tile*=2;
    // A tile can only read powers with index below bits(tile-1).
    // Compute the larger powers and global denominator concurrently.
    // The vector stays at its final size, and get() precedes all merges.
    const bool overlap=threads>=4 && n>=16384;
    const auto ready=overlap?bits(tile-1):plan.odd.size();
    plan.powers(0,ready);
    std::future<mpz_class> pending;
    if(overlap) {
        pending=std::async(std::launch::async,[&] {
            const int old=flint_set_num_workers(1);
            plan.powers(ready,plan.odd.size());
            auto q=plan.denominator();
            flint_reset_num_workers(old);
            flint_cleanup();
            return q;
        });
    }
    struct Piece { u64 l,h; PQT f; };
    std::vector<Piece> pieces;
    pieces.reserve((n+tile-1)/tile);
    for(u64 h=n;h;) {
        const u64 l=h-std::min(tile,h);
        pieces.push_back({l,h,{}});
        h=l;
    }
    parallel_for(pieces.size(),threads,[&](std::size_t i) {
        auto& p=pieces[i];
        p.f=plan.visit<false>(p.l,p.h);
    });
    mpz_class q;
    if(overlap) q=pending.get();
    while(pieces.size()>1) {
        std::vector<Piece> next((pieces.size()+1)/2);
        parallel_for(pieces.size()/2,threads,[&](std::size_t i) {
            auto& l=pieces[2*i+1];
            auto& r=pieces[2*i];
            next[i]={l.l,r.h,plan.combine<false>(std::move(l.f),std::move(r.f),l.l,l.h,r.h)};
        });
        if(pieces.size()&1) next.back()=std::move(pieces.back());
        pieces.swap(next);
    }
    auto z=std::move(pieces.front().f);
    std::vector<mpz_class>().swap(plan.odd);
    z.q=overlap ? std::move(q) : plan.denominator();
    mpz_addmul_ui(z.t.get_mpz_t(),z.q.get_mpz_t(),chud_split::intercept);
    return z;
}
