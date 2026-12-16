#pragma once

// Weighted binomial rows modulo p^E. See validation/beta_small_2026-12-14.md.
// The digit kernels at full precision work for every valuation simultaneously.
// At digit v the active prefix matches A-a*s == 0 mod p^v. Each mismatch
// contributes the valuation-v inverse polynomial, scaled by p^(E-v), to
// a shared vector indexed by the borrow and the remaining high-digit power.
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace beta_small {
namespace detail {
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using i64 = std::int64_t;

struct Pair {
    u32 x=0, y=0;
};

struct Mod {
    const u32 m;
    const u64 reciprocal;
    explicit Mod(u32 m) : m(m), reciprocal(~u64(0)/m) {}

    inline u32 reduce(u64 a) const {
#if defined(__SIZEOF_INT128__)
        const u64 q = u64((static_cast<unsigned __int128>(a)*reciprocal)>>64);
        const u64 r = a-q*m;
        return u32(r>=m ? r-m : r);
#else
        return u32(a%m);
#endif
    }
    inline u32 mul(u32 x,u32 y) const { return reduce(u64(x)*y); }
    inline u32 add(u32 x,u32 y) const {
        const u32 t=x+y;
        return t>=m ? t-m : t;
    }
    inline u32 neg(u32 x) const { return x ? m-x : 0; }
    u32 inverse(u32 a) const {
        i64 r=m,s=a,x=0,y=1;
        while(s) {
            const i64 q=r/s;
            const i64 r2=r-q*s, x2=x-q*y;
            r=s; s=r2; x=y; y=x2;
        }
        if(r!=1) throw std::domain_error("nonunit in beta small-prime scan");
        return u32(x<0 ? x+m : x);
    }
    // Replace the units by their inverses, leaving zeros in place.
    void invert(std::vector<u32>& v) const {
        std::vector<u32> prefix(v.size());
        u32 t=1;
        for(std::size_t i=0;i<v.size();++i) {
            prefix[i]=t;
            if(v[i]) t=mul(t,v[i]);
        }
        t=inverse(t);
        for(std::size_t i=v.size();i-->0;) {
            if(!v[i]) continue;
            const u32 next=mul(t,v[i]);
            v[i]=mul(prefix[i],t);
            t=next;
        }
    }
};

template<bool Gaussian>
struct Engine : Mod {
    const u32 p,E,width;
    std::vector<u32> pp,choose,unit,inv,val;

    Engine(u32 p,u32 E,u32 modulus)
        : Mod(modulus),p(p),E(E),width(2*E+1),pp(E+1),choose(E*E),
          unit(p*E),inv(p*E),val(p*E) {
        pp[0]=1;
        for(u32 i=1;i<=E;++i) pp[i]=pp[i-1]*p;
        for(u32 i=0;i<E;++i) {
            choose[i*E]=choose[i*E+i]=1;
            for(u32 j=1;j<i;++j)
                choose[i*E+j]=add(choose[(i-1)*E+j],choose[(i-1)*E+j-1]);
        }
        for(u32 i=1;i<unit.size();++i) {
            if(i%p) unit[i]=i;
            else { unit[i]=unit[i/p]; val[i]=val[i/p]+1; }
        }
        inv=unit;
        invert(inv);
    }

    inline Pair product(Pair a,Pair b) const {
        if constexpr(Gaussian) {
            return {reduce(u64(a.x)*b.x+u64(m)*m-u64(a.y)*b.y),
                    reduce(u64(a.x)*b.y+u64(a.y)*b.x)};
        }
        return {mul(a.x,b.x),0};
    }
    inline void accumulate(Pair& a,Pair b,u32 f) const {
        a.x=add(a.x,mul(b.x,f));
        if constexpr(Gaussian) a.y=add(a.y,mul(b.y,f));
    }
    Pair power(Pair B,u32 k) const {
        Pair out{1,0};
        while(k) {
            if(k&1) out=product(out,B);
            k>>=1;
            if(k) B=product(B,B);
        }
        return out;
    }

    // For h=min(q,E-1), expand the first E powers of
    // Delta=(1-x)^p-(1-x^p). The resulting scalar polynomial F is
    // a sum of z_k*(1-x)^(pk+r)*(1-x^p)^(h-k).
    std::vector<Pair> kernel(u32& n,Pair& B) const {
        const u32 q=n/p,r=n%p,h=std::min(q,E-1);
        n=q-h;
        std::vector<u32> z(h+1),F(h*p+r+1);
        if(h==q) z[h]=1;
        else {
            u32 u=1,e=0;
            for(u32 j=0;j<=h;++j) {
                if(j) {
                    u32 a=q+1-j;
                    while(a%p==0) { a/=p; ++e; }
                    e-=val[j];
                    u=mul(mul(u,a),inv[j]);
                }
                if(e>=E) continue;
                const u32 b=mul(u,pp[e]);
                for(u32 k=0;k<=j;++k) {
                    u32 term=mul(b,choose[j*E+k]);
                    z[k]=add(z[k],((j-k)&1) ? neg(term) : term);
                }
            }
        }
        for(u32 k=0;k<=h;++k) {
            if(!z[k]) continue;
            const u32 deg=p*k+r;
            u32 u=z[k],e=0;
            for(u32 i=0;i<=deg;++i) {
                if(i) {
                    const u32 top=deg+1-i;
                    e=e+val[top]-val[i];
                    u=neg(mul(mul(u,unit[top]),inv[i]));
                }
                if(e>=E) continue;
                const u32 b=mul(u,pp[e]);
                for(u32 t=0;t<=h-k;++t) {
                    const u32 term=mul(b,choose[(h-k)*E+t]);
                    F[i+p*t]=add(F[i+p*t],(t&1) ? neg(term) : term);
                }
            }
        }
        const Pair Bp=power(B,p);
        std::vector<Pair> K(F.size()+p-1);
        Pair x{};
        for(u32 i=0;i<K.size();++i) {
            x=product(x,B);
            if(i<F.size()) x.x=add(x.x,F[i]);
            if(i>=p) accumulate(x,Bp,neg(F[i-p]));
            K[i]=x;
        }
        B=Bp;
        return K;
    }

    // Lambda_d(P K). The final digit needs only the constant term.
    void step(const Pair* P,const std::vector<Pair>& K,u32 d,
              Pair* out,u32 size) const {
        for(u32 i=0;i<size;++i) {
            const u32 off=p*i+d;
            const u32 lo=off<K.size() ? 0 : off-u32(K.size())+1;
            const u32 hi=std::min(width,off+1);
            Pair t{};
            for(u32 j=lo;j<hi;++j) {
                if(!(P[j].x|P[j].y)) continue;
                const Pair b=product(P[j],K[off-j]);
                t.x=add(t.x,b.x);
                if constexpr(Gaussian) t.y=add(t.y,b.y);
            }
            out[i]=t;
        }
    }

    Pair sum(u32 n,u32 A,u32 a,u32 limit,u32 base) const {
        Pair B=Gaussian ? Pair{reduce(base),reduce(base)} : Pair{neg(reduce(4)),0};
        const u32 stride=E*width;
        std::vector<Pair> active(width),tmp(width),state(2*stride),next(2*stride);
        active[0]={1,0};
        u32 c=A,borrow=0;
        bool pending=true;
        const u32 ai=inverse(a%m)%p;
        std::vector<u32> den(p),dp(E);
        for(u32 v=0;v<=E;++v) {
            const u32 z=limit%p;
            limit/=p;
            const bool final=limit==0 && (!pending || v==E || c<p);
            const u32 size=final ? 1 : width;
            const auto K=kernel(n,B);
            std::fill(next.begin(),next.end(),Pair{});
            if(pending) {
                const u32 match=u32(u64(c)*ai%p);
                if(v) {
                    u32 x=c%m;
                    for(u32 w=0;w<p;++w) {
                        den[w]=w==match ? 0 : x;
                        x=add(x,neg(a%m));
                    }
                    invert(den);
                    for(u32 w=0;w<p;++w) {
                        const u32 b=(w+borrow>z);
                        if(!den[w] || (!limit && b)) continue;
                        step(active.data(),K,w,tmp.data(),size);
                        u32 f=mul(pp[E-v],den[w]);
                        const u32 ratio=mul(mul(a,p),den[w]);
                        for(u32 i=0;i<(final?1:v);++i) {
                            Pair* dest=next.data()+b*stride+i*width;
                            for(u32 t=0;t<size;++t) accumulate(dest[t],tmp[t],f);
                            f=mul(f,ratio);
                        }
                    }
                }
                // Continue a matching branch only if its smallest index fits.
                const u32 b=match+borrow>z;
                if(v==E || (!limit && b) || u64(a)*match>=c) pending=false;
                else {
                    step(active.data(),K,match,tmp.data(),width);
                    active.swap(tmp);
                    borrow=b;
                    c=(c-a*match)/p;
                }
            }
            // A mismatch at an earlier digit inserted a polynomial in t.
            // Substitute t=d+p*t' and carry the subtraction borrow S-s.
            for(u32 b=0;b<2 && v>=2;++b) {
                for(u32 d=0;d<p;++d) {
                    const u32 nb=d+b>z;
                    if(!limit && nb) continue;
                    dp[0]=1;
                    for(u32 i=1;i<v-1;++i) dp[i]=mul(dp[i-1],d);
                    for(u32 i=0;i<v-1;++i) {
                        step(state.data()+b*stride+i*width,K,d,tmp.data(),size);
                        for(u32 j=0;j<=(final?0:i);++j) {
                            const u32 f=mul(mul(choose[i*E+j],dp[i-j]),pp[j]);
                            if(!f) continue;
                            Pair* dest=next.data()+nb*stride+j*width;
                            for(u32 t=0;t<size;++t) accumulate(dest[t],tmp[t],f);
                        }
                    }
                }
            }
            state.swap(next);
            if(final) break;
        }
        return state[0];
    }
};
inline std::pair<u32,u32>
evaluate(u32 base,u32 n,u32 A,u32 a,u32 limit,u32 p,u32 E) {
    if(p<2 || !a || !(a%p) || u64(a)*limit>=A)
        throw std::invalid_argument("invalid small-prime progression");
    u64 mod=1;
    for(u32 i=0;i<E;++i) {
        mod*=p;
        if(mod>0x7fffffffULL) throw std::overflow_error("beta modulus exceeds 31 bits");
    }
    if(mod*p<=A) throw std::invalid_argument("insufficient prime-power precision");
    if(!E || p>A) return {0,0};
    const auto z=base ? Engine<true>(p,E,u32(mod)).sum(n,A,a,limit,base)
                      : Engine<false>(p,E,u32(mod)).sum(n,A,a,limit,base);
    return {z.x,z.y};
}
} // namespace detail

inline std::pair<std::uint32_t,std::uint32_t>
residue(bool gaussian,std::uint32_t n,std::uint32_t A,std::uint32_t a,
        std::uint32_t limit,std::uint32_t p,std::uint32_t E) {
    return detail::evaluate(gaussian ? 2 : 0,n,A,a,limit,p,E);
}

// One family, W_s = [x^s](1-x)^v/(1-(1+i)x), d_s = 2v-s.
inline std::pair<std::uint32_t,std::uint32_t>
single(std::uint32_t v,std::uint32_t p,std::uint32_t E) {
    if(v>0x7fffffffU) throw std::overflow_error("beta row too long");
    if(!v) return {0,0};
    return detail::evaluate(1,v,2*v,1,2*v-1,p,E);
}
} // namespace beta_small
