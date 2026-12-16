#pragma once
// High rows of the single Gaussian beta expansion. Inputs use u=2v
// and a prime sqrt(u)<p<=u. Output residues are unscaled modulo p.
#include "decimal_batch_low.hpp"

namespace batched {
namespace high_detail {
static inline U cofactor(U u,U p) {
    if((u&1) || u>(U(1)<<42) || p<2 || p>u || (p!=2 && !(p&1)))
        throw std::invalid_argument("invalid high-row parameters");
    const U c=u/p;
    if(c>=p) throw std::invalid_argument("prime not above square root");
    return c;
}
static inline U add(U x,U y,U p) { return x+y>=p?x+y-p:x+y; }
static inline U sub(U x,U y,U p) { return x<y?x+p-y:x-y; }
static inline U mul(U x,U y,U p) {
    if(p<=UINT32_MAX) return x*y%p;
    return static_cast<U>(static_cast<unsigned __int128>(x)*y%p);
}
static inline U power(U x,U n,U p) {
    U z=1;
    while(n) {
        if(n&1) z=mul(z,x,p);
        n>>=1;
        if(n) x=mul(x,x,p);
    }
    return z;
}

// lambda=-1+i, lambda^2=-2i. B^p=1+i or 1-i by Frobenius.
static inline Pair lambda_power(U r,U p) {
    const U v=power(2,r/2,p);
    Pair z=(r&1)?Pair{p-v,v}:Pair{v,0};
    for(U k=(r/2)%4;k;--k) z={z.y,sub(0,z.x,p)};
    return z;
}
static inline Pair frobenius_times(Pair z,U p) {
    return p%4==1 ? Pair{sub(z.x,z.y,p),add(z.y,z.x,p)}
                  : Pair{add(z.x,z.y,p),sub(z.y,z.x,p)};
}
} // namespace high_detail

static Pair even_low(U u,U p) {
    if(high_detail::cofactor(u,p)&1)
        throw std::invalid_argument("even cofactor required");
    // b=2r, so the low coefficient uses the complete binomial sum.
    return high_detail::lambda_power((u%p)/2,p);
}

static U high_im(U u,U p,Pair low) {
    using namespace high_detail;
    const U c=cofactor(u,p);
    if(low.x>=p || low.y>=p) throw std::invalid_argument("unreduced low coefficient");
    if(c==1) return low.y;
    const U q=c/2,r=(u/2)%p;
    // Z=B^(b+p-r) i^r is lambda^r for odd c and B^p w_b for even c.
    Pair z=(c&1)?lambda_power(r,p):frobenius_times(low,p);
    if(c==2) return sub(z.y,(low.y+(low.y&1)*p)/2,p);

    // d_h = h! c(c-1)...(c-h+1), u_h=(-1)^h binom(q,h).
    // At entry to step h, z=d_h u_h Z, y=d_h u_h Im(w_b),
    // k=d_h J_h Z, and sum=d_h times the partial imaginary residue.
    // Each denominator c-h divides d_(h+1)/d_h, leaving one inversion.
    // Since c*p<=2^42 and c<2^21, even p*c*(c+1) fits a 64-bit word.
    U y=low.y,sum=0,d=1;
    Pair k{0,0};
    for(U h=0;h<c;++h) {
        const U f=c-h,g=h+1,step=f*g;
        sum=((f*sum+add(y,k.y,p))*g)%p;
        d=d*step%p;
        if(g==c) break;
        const Pair next=frobenius_times(k,p);
        k={add(next.x,z.x,p)*step%p,add(next.y,z.y,p)*step%p};
        if(h<q) {
            const U scale=f*(q-h);
            z={(p-z.x)*scale%p,(p-z.y)*scale%p};
            y=(p-y)*scale%p;
        } else if(h==q) {
            z={0,0};
            y=0;
        }
    }
    // d=(c!)^2 is a unit since c<p.
    return mul(sum,power(d,p-2,p),p);
}
} // namespace batched
