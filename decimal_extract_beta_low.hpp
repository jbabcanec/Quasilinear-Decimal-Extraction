#pragma once
// Shared low-digit coefficients for the beta extractor.
// In a node for (l,r], with h_s=(-1)^s binom(n,s), store
//   h_r = X h_l / D,   W_r = (Y h_l + D B^(r-l) W_l)/D.
// The downward pass reuses that node for (h_l,W_l,denominator) reduced
// modulo just the descendant primes. At a requested b, p>b, so none
// of the incoming denominator factors can vanish.
#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <vector>
#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/mpn_extras.h>
#include <flint/fmpz.h>
#endif

namespace beta_low {
using u32=std::uint32_t;
using u64=std::uint64_t;
using Z=mpz_class;
struct Request { u32 b,p,index; };
struct Pair { u32 x=0, y=0; };
struct State { Z h,x,y,d; };
struct Node { State t; Z primes=1; };

inline Z product(const Z& a,const Z& b) {
#ifdef USE_FLINT
    const mp_size_t na=mpz_size(a.get_mpz_t()),nb=mpz_size(b.get_mpz_t());
    if(na>=256 && nb>=256) {
        Z z;
        auto ptr=mpz_limbs_write(z.get_mpz_t(),na+nb);
        const auto ap=mpz_limbs_read(a.get_mpz_t()),bp=mpz_limbs_read(b.get_mpz_t());
        if(na>=nb) flint_mpn_mul(ptr,ap,na,bp,nb);
        else flint_mpn_mul(ptr,bp,nb,ap,na);
        const mp_size_t used=na+nb-!ptr[na+nb-1];
        mpz_limbs_finish(z.get_mpz_t(),(sgn(a)==sgn(b)) ? used : -used);
        return z;
    }
#endif
    return a*b;
}

inline Z rem(const Z& a,const Z& m) {
#ifdef USE_FLINT
    if(mpz_size(m.get_mpz_t())>=1024 &&
       mpz_size(a.get_mpz_t())>=mpz_size(m.get_mpz_t())+1024) {
        fmpz_t x,y,t;
        fmpz_init(x); fmpz_init(y); fmpz_init(t);
        fmpz_set_mpz(x,a.get_mpz_t()); fmpz_set_mpz(y,m.get_mpz_t());
        fmpz_fdiv_r(t,x,y);
        Z r;
        fmpz_get_mpz(r.get_mpz_t(),t);
        fmpz_clear(x); fmpz_clear(y); fmpz_clear(t);
        return r;
    }
#endif
    return a%m; // Either sign is allowed until the final word reduction.
}
template<bool Gaussian>
inline State reduced(const State& s,const Z& m) {
    return {rem(s.h,m),rem(s.x,m),Gaussian ? rem(s.y,m) : Z(0),rem(s.d,m)};
}
inline void negate(Z& x) { mpz_neg(x.get_mpz_t(),x.get_mpz_t()); }

// Multiply by B^len without constructing that power. (2+2i)^2 = 8i.
template<bool Gaussian, bool Fold>
inline void shift(Z& x,Z& y,u32 len) {
    if constexpr(Gaussian) {
        if(len&1) {
            Z z=x-y;
            y+=x;
            x.swap(z);
        }
        const unsigned turns=len/2+(Fold ? len : 0);
        if(turns&1) { x.swap(y); negate(x); }
        if(turns&2) { negate(x); negate(y); }
        const unsigned k=Fold ? len/2 : 3*(len/2)+(len&1);
        x<<=k; y<<=k;
    } else {
        x<<=2*len;
        if(len&1) negate(x);
    }
}
// Append one interval to a transfer or apply it to a prefix state.
template<bool Gaussian, bool Fold>
inline State extend(const State& s,const State& t,u32 len) {
    State z;
    z.h=product(t.h,s.h);
    z.d=product(t.d,s.d);
    z.x=product(t.d,s.x);
    if constexpr(Gaussian) z.y=product(t.d,s.y);
    shift<Gaussian,Fold>(z.x,z.y,len);
    z.x+=product(t.x,s.h);
    if constexpr(Gaussian) z.y+=product(t.y,s.h);
    return z;
}
template<bool Gaussian, bool Fold>
inline void step(State& t,u32 n,u32 j) {
    if constexpr(Fold) {
        // C_j = -((2j-1)/(8j)) C_(j-1), R_j = C_j + (-1+i) R_(j-1).
        t.h*=1-static_cast<int>(2*j);
        t.d*=8*j;
        Z z=t.x-t.y;
        t.x+=t.y;
        negate(t.x);
        t.y.swap(z);
        t.x*=8*j; t.y*=8*j;
        t.x+=t.h;
        return;
    }
    t.h*=static_cast<int>(j)-1-static_cast<int>(n);
    t.d*=j;
    if constexpr(Gaussian) {
        Z z=t.x-t.y;
        t.y+=t.x;
        t.x.swap(z);
        t.x*=2*j; t.y*=2*j;
    } else {
        t.x*=4*j;
        negate(t.x);
    }
    t.x+=t.h;
}
inline u32 inverse(u32 a,u32 p) {
    std::int64_t x=0,y=1;
    u32 b=p;
    while(a) {
        const u32 q=b/a,r=b%a;
        const auto z=x-q*y;
        x=y; y=z; b=a; a=r;
    }
    if(b!=1) throw std::runtime_error("nonunit in low coefficient");
    return static_cast<u32>(x<0 ? x+p : x);
}
// Folded transfers have a common odd divisor. Even the first node of
// width w contains w-1 steps. In a summand with a numerator run of
// length t and a denominator run of length w-1-t, each odd prime
// power d occurs at least floor(w/d)-1 times. Subtract the factors
// already stripped from the constituent intervals.
inline Z normalization(u32 w,u32 previous,const std::vector<u32>& primes) {
    std::vector<Z> factors;
    Z z=1;
    for(u32 p:primes) {
        if(p>w/2) break;
        if(p==2) continue;
        u32 e=0;
        for(u64 d=p;d<=w/2;d*=p) {
            e+=w/d-1;
            if(previous>=d) e-=(w/previous)*(previous/d-1);
        }
        if(!e) continue;
        if(e==1) z*=p;
        else {
            Z t;
            mpz_ui_pow_ui(t.get_mpz_t(),p,e);
            z*=t;
        }
        if(mpz_size(z.get_mpz_t())>=8) { factors.push_back(std::move(z)); z=1; }
    }
    factors.push_back(std::move(z));
    for(std::size_t stride=1;stride<factors.size();stride*=2)
        for(std::size_t j=0;j+stride<factors.size();j+=stride*2)
            factors[j]=product(factors[j],factors[j+stride]);
    return factors[0];
}
inline void strip(State& s,const Z& factor) {
    for(Z* z:{&s.h,&s.x,&s.y,&s.d}) {
#ifdef USE_FLINT
        if(mpz_size(factor.get_mpz_t())>=1024) {
            fmpz_t a,b,c;
            fmpz_init(a); fmpz_init(b); fmpz_init(c);
            fmpz_set_mpz(a,z->get_mpz_t()); fmpz_set_mpz(b,factor.get_mpz_t());
            fmpz_divexact(c,a,b); fmpz_get_mpz(z->get_mpz_t(),c);
            fmpz_clear(a); fmpz_clear(b); fmpz_clear(c);
            continue;
        }
#endif
        mpz_divexact(z->get_mpz_t(),z->get_mpz_t(),factor.get_mpz_t());
    }
}
template<bool Gaussian, bool Fold=false>
void evaluate(u32 n,std::vector<Request>& req,std::vector<Pair>& out,
              unsigned threads,u32 leaf,const std::vector<u32>& primes) {
    if(req.empty()) return;
    std::sort(req.begin(),req.end(),[](const auto& x,const auto& y){return x.b<y.b;});
    const u32 end=req.back().b;
    std::size_t size=1;
    while(size<=end/leaf) size*=2;
    std::vector<Node> tree(2*size);
    std::vector<std::size_t> first(size+1);
    std::size_t offset=0;
    for(std::size_t i=0;i<size;++i) {
        first[i]=offset;
        while(offset<req.size() && req[offset].b<(i+1)*leaf) ++offset;
    }
    first[size]=offset;
    // Consecutive groups of leaves share each worker assignment.
    auto leaves=[&](auto body) {
        constexpr unsigned batch=16;
        parallel_for((size+batch-1)/batch,threads,[&](std::size_t k) {
            for(auto i=k*batch;i<std::min(size,(k+1)*batch);++i) body(i);
        });
    };
    u32 previous=0;
    Z factor=1;
    if constexpr(Fold) if(!primes.empty() && leaf>=16) {
        factor=normalization(leaf,0,primes);
        previous=leaf;
    }
    leaves([&](std::size_t i) {
        Node& t=tree[size+i];
        for(auto j=first[i];j<first[i+1];++j) t.primes*=req[j].p;
        if((i+1)*leaf>end) return;
        t.t={1,0,0,1};
        for(u32 j=std::max<u32>(1,i*leaf); j<(i+1)*leaf; ++j)
            step<Gaussian,Fold>(t.t,n,j);
        if(factor!=1) strip(t.t,factor);
    });
    for(std::size_t level=size/2;level;level/=2) {
        const std::size_t width=size/level*leaf;
        factor=1;
        if constexpr(Fold) if(!primes.empty() && width<=end && width>=16 && width>=8*previous) {
            factor=normalization(width,previous,primes);
            previous=width;
        }
        parallel_for(level,threads,[&](std::size_t k) {
            const auto i=level+k;
            auto& l=tree[2*i]; auto& r=tree[2*i+1];
            tree[i].primes=product(l.primes,r.primes);
            if((k+1)*width<=end) {
                tree[i].t=extend<Gaussian,Fold>(l.t,r.t,width/2);
                if(factor!=1) strip(tree[i].t,factor);
            }
            r.t=State{}; // Only left transfers are needed in the descent.
        });
    }
    tree[1].t={1,1,0,1};
    for(std::size_t level=1;level<size;level*=2) {
        const std::size_t width=size/level*leaf;
        parallel_for(level,threads,[&](std::size_t k) {
            const auto i=level+k;
            if(tree[i].primes==1) return;
            auto& l=tree[2*i]; auto& r=tree[2*i+1];
            auto& s=tree[i].t;
            if(r.primes!=1) {
                // Leaf zero includes index 0, whose initial state is given.
                auto v=extend<Gaussian,Fold>(s,l.t,width/2-(k==0));
                r.t=reduced<Gaussian>(v,r.primes);
            }
            if(l.primes!=1) l.t=reduced<Gaussian>(s,l.primes);
            s=State{};
        });
    }
    leaves([&](std::size_t i) {
        auto& s=tree[size+i].t;
        u32 j=std::max<u32>(1,i*leaf);
        for(auto k=first[i];k<first[i+1];++k) {
            const auto& v=req[k];
            while(j<=v.b) step<Gaussian,Fold>(s,n,j++);
            const u64 inv=inverse(mpz_fdiv_ui(s.d.get_mpz_t(),v.p),v.p);
            Pair& z=out[v.index];
            z.x=(mpz_fdiv_ui(s.x.get_mpz_t(),v.p)*inv)%v.p;
            if constexpr(Gaussian) z.y=(mpz_fdiv_ui(s.y.get_mpz_t(),v.p)*inv)%v.p;
            if constexpr(Fold) {
                // W_(2j+1) = (1+2i) R_j / 2 modulo this odd prime.
                const u64 re=(z.x+2ULL*(v.p-z.y))%v.p;
                const u64 im=(z.y+2ULL*z.x)%v.p;
                z.x=(re+((re&1) ? v.p : 0))/2;
                z.y=(im+((im&1) ? v.p : 0))/2;
            }
        }
    });
}
} // namespace beta_low

