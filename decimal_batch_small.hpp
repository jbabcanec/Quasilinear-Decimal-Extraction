#pragma once
// Single Gaussian family of decimal_extract_beta_small.hpp, widened for
// U=2v <= 2^42. The caller supplies a small prime p and p^E <= 2^42
// with p^(E+1)>U. See validation/beta_small_2026-12-14.md, sections 2-5.
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace batch_small {
namespace detail {
using u64=std::uint64_t;
using u128=unsigned __int128;
constexpr u64 maximum=u64(1)<<42;
constexpr u64 prime_limit=u64(1)<<21;
struct Pair { u64 x=0,y=0; };

struct Mod {
    const u64 m;
    const unsigned shift;
    const u64 reciprocal;
    explicit Mod(u64 m) : m(m),shift(62-__builtin_clzll(m)),
        reciprocal(static_cast<u64>((u128(1)<<(64+shift))/m)) {}

    // For m>=2 let s=floor(log2(m))-1. The reciprocal is at most 2^63.
    // For a<2m^2, t=floor(a/2^s) < 8m <= 2^45. The quotient estimate
    // undershoots a/m by < 2^s/m + t/2^64 < 1 before flooring. Thus
    // the low-word subtraction gives the exact residual in [0,2m).
    inline u64 reduce(u128 a) const {
        const u64 t=static_cast<u64>(a>>shift);
        const u64 q=static_cast<u64>((u128(t)*reciprocal)>>64);
        const u64 r=static_cast<u64>(a)-q*m;
        return r>=m?r-m:r;
    }
    inline u64 mul(u64 a,u64 b) const {return reduce(u128(a)*b);}
    inline u64 add(u64 a,u64 b) const {
        const auto r=a+b;
        return r>=m?r-m:r;
    }
    inline u64 neg(u64 a) const {return a?m-a:0;}
    inline Pair product(Pair a,Pair b) const {
        return {reduce(u128(a.x)*b.x+u128(m)*m-u128(a.y)*b.y),
                reduce(u128(a.x)*b.y+u128(a.y)*b.x)};
    }
    inline void accumulate(Pair& a,Pair b,u64 f) const {
        a.x=add(a.x,mul(b.x,f));
        a.y=add(a.y,mul(b.y,f));
    }
    Pair power(Pair x,u64 k) const {
        Pair y{1,0};
        while(k) {
            if(k&1) y=product(y,x);
            k>>=1;
            if(k) x=product(x,x);
        }
        return y;
    }
    u64 inverse(u64 a) const {
        u64 r=m,s=a;
        __int128 x=0,y=1;
        while(s) {
            const u64 q=r/s,t=r-q*s;
            const auto z=x-q*y;
            r=s;s=t;x=y;y=z;
        }
        if(r!=1) throw std::domain_error("nonunit in small-prime scan");
        return static_cast<u64>(x<0?x+m:x);
    }
    void invert(std::vector<u64>& a) const {
        std::vector<u64> prefix(a.size());
        u64 t=1;
        for(std::size_t i=0;i<a.size();++i) {
            prefix[i]=t;
            if(a[i]) t=mul(t,a[i]);
        }
        t=inverse(t);
        for(std::size_t i=a.size();i-->0;) if(a[i]) {
            const u64 v=mul(t,a[i]);
            a[i]=mul(prefix[i],t);
            t=v;
        }
    }
};

struct Engine : Mod {
    const u64 p,E,width;
    std::vector<u64> pp,choose,inv;
    // Only these two tables contain narrow entries. Their indices are
    // below p*E <= 2^21*42 and valuations cannot exceed E <= 42.
    std::vector<std::uint32_t> unit;
    std::vector<std::uint8_t> val;

    Engine(u64 p,u64 E,u64 m) : Mod(m),p(p),E(E),width(2*E+1),
        pp(E+1),choose(E*E),inv(p*E),unit(p*E),val(p*E) {
        pp[0]=1;
        for(u64 i=1;i<=E;++i) pp[i]=pp[i-1]*p;
        for(u64 i=0;i<E;++i) {
            choose[i*E]=choose[i*E+i]=1;
            for(u64 j=1;j<i;++j)
                choose[i*E+j]=add(choose[(i-1)*E+j],choose[(i-1)*E+j-1]);
        }
        for(u64 i=1;i<unit.size();++i) {
            if(i%p) unit[i]=static_cast<std::uint32_t>(i);
            else { unit[i]=unit[i/p]; val[i]=val[i/p]+1; }
            inv[i]=unit[i]; // i < p*E <= p^E
        }
        invert(inv);
    }

    // K=F * sum_{j<p} (Bx)^j. As n=pq+r changes, all paths of the
    // same digit share the same K and B^p.
    std::vector<Pair> kernel(u64& n,Pair& B) const {
        const u64 q=n/p,r=n%p,h=std::min(q,E-1);
        n=q-h;
        std::vector<u64> z(h+1);
        if(h==q) z[h]=1;
        else {
            u64 u=1,e=0;
            for(u64 j=0;j<=h;++j) {
                if(j) {
                    u64 a=q+1-j; // q <= U/p < m
                    while(a%p==0) {a/=p;++e;}
                    e-=val[j];
                    u=mul(mul(u,a),inv[j]);
                }
                if(e>=E) continue;
                const u64 b=mul(u,pp[e]);
                for(u64 k=0;k<=j;++k) {
                    const u64 t=mul(b,choose[j*E+k]);
                    z[k]=add(z[k],((j-k)&1)?neg(t):t);
                }
            }
        }
        // Store F in the real coordinate of K; deg F=h*p+r < p*E.
        std::vector<Pair> K(h*p+r+p);
        for(u64 k=0;k<=h;++k) if(z[k]) {
            const u64 deg=p*k+r;
            u64 u=z[k],e=0;
            for(u64 i=0;i<=deg;++i) {
                if(i) {
                    const u64 top=deg+1-i;
                    e=e+val[top]-val[i];
                    u=neg(mul(mul(u,unit[top]),inv[i]));
                }
                if(e>=E) continue;
                const u64 b=mul(u,pp[e]);
                for(u64 t=0;t<=h-k;++t) {
                    const u64 v=mul(b,choose[(h-k)*E+t]);
                    auto& f=K[i+p*t].x;
                    f=add(f,(t&1)?neg(v):v);
                }
            }
        }
        const Pair Bp=power(B,p);
        // Descend so F[i-p] is still intact. Then divide by 1-Bx.
        for(u64 i=K.size();i-->p;) accumulate(K[i],Bp,neg(K[i-p].x));
        for(u64 i=1;i<K.size();++i) {
            const auto t=product(K[i-1],B);
            K[i]={add(K[i].x,t.x),add(K[i].y,t.y)};
        }
        B=Bp;
        return K;
    }

    // Select coefficients of P*K in the residue class d modulo p.
    void step(const Pair* P,const std::vector<Pair>& K,u64 d,Pair* out,u64 size) const {
        for(u64 i=0;i<size;++i) {
            const u64 off=p*i+d;
            const u64 lo=off<K.size()?0:off-K.size()+1;
            const u64 hi=std::min(width,off+1);
            Pair sum{};
            for(u64 j=lo;j<hi;++j) if(P[j].x|P[j].y) {
                const auto t=product(P[j],K[off-j]);
                sum.x=add(sum.x,t.x);
                sum.y=add(sum.y,t.y);
            }
            out[i]=sum;
        }
    }

    Pair sum(u64 n) const {
        Pair B{1,1};
        const u64 stride=E*width;
        std::vector<Pair> active(width),tmp(width),state(2*stride),next(2*stride);
        active[0]={1,0};
        u64 c=2*n,limit=c-1,borrow=0;
        bool pending=true;
        std::vector<u64> den(p),dp(E);
        for(u64 v=0;v<=E;++v) {
            const u64 z=limit%p;
            limit/=p;
            const bool final=!limit && (!pending || v==E || c<p);
            const u64 size=final?1:width;
            const auto K=kernel(n,B);
            std::fill(next.begin(),next.end(),Pair{});
            if(pending) {
                const u64 match=c%p;
                if(v) {
                    u64 x=c%m;
                    for(u64 w=0;w<p;++w) {
                        den[w]=w==match?0:x;
                        x=x?x-1:m-1;
                    }
                    invert(den);
                    // First mismatch at v contributes p^(E-v)/(c-w-p*t).
                    for(u64 w=0;w<p;++w) {
                        const u64 b=w+borrow>z;
                        if(!den[w] || (!limit && b)) continue;
                        step(active.data(),K,w,tmp.data(),size);
                        u64 f=mul(pp[E-v],den[w]);
                        const u64 ratio=mul(p,den[w]);
                        for(u64 i=0;i<(final?1:v);++i) {
                            Pair* dest=next.data()+b*stride+i*width;
                            for(u64 t=0;t<size;++t) accumulate(dest[t],tmp[t],f);
                            f=mul(f,ratio);
                        }
                    }
                }
                const u64 b=match+borrow>z;
                if(v==E || (!limit && b) || match>=c) pending=false;
                else {
                    step(active.data(),K,match,tmp.data(),width);
                    active.swap(tmp);
                    borrow=b;
                    c/=p;
                }
            }
            // Earlier mismatches carry a polynomial in the unprocessed
            // index. Substitute t=d+p*t' and propagate the endpoint borrow.
            if(v>=2) for(u64 b=0;b<2;++b) {
                for(u64 d=0;d<p;++d) {
                    const u64 nb=d+b>z;
                    if(!limit && nb) continue;
                    dp[0]=1;
                    for(u64 i=1;i<v-1;++i) dp[i]=mul(dp[i-1],d);
                    for(u64 i=0;i<v-1;++i) {
                        step(state.data()+b*stride+i*width,K,d,tmp.data(),size);
                        for(u64 j=0;j<=(final?0:i);++j) {
                            const u64 f=mul(mul(choose[i*E+j],dp[i-j]),pp[j]);
                            if(!f) continue;
                            Pair* dest=next.data()+nb*stride+j*width;
                            for(u64 t=0;t<size;++t) accumulate(dest[t],tmp[t],f);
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
} // namespace detail

// W_s=[x^s](1-x)^v/(1-(1+i)x). Return the two unscaled components
// of the p^E prime-fraction numerator for sum_{0<=s<2v} W_s/(2v-s).
inline std::pair<std::uint64_t,std::uint64_t>
single(std::uint64_t v,std::uint64_t p,std::uint64_t E) {
    using namespace detail;
    if(v>maximum/2) throw std::overflow_error("beta row exceeds 42-bit endpoint");
    if(!v) return {0,0};
    if(p<2 || p>prime_limit) throw std::invalid_argument("expected a small prime");
    u64 m=1;
    for(u64 i=0;i<E;++i) {
        if(m>maximum/p) throw std::overflow_error("beta modulus exceeds 2^42");
        m*=p;
    }
    if(m<=2*v/p) throw std::invalid_argument("insufficient prime-power precision");
    if(p>2*v) return {0,0};
    const auto z=Engine(p,E,m).sum(v);
    return {z.x,z.y};
}
} // namespace batch_small
