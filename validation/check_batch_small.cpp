// g++ -O2 -std=c++17 validation/check_batch_small.cpp -o check_batch_small
#include "../decimal_batch_small.hpp"
#include "../decimal_extract_beta_small.hpp"
#include <iostream>
#include <random>
#include <string>

namespace {
using U=std::uint64_t;
using Wide=unsigned __int128;
using Pair=std::pair<U,U>;
constexpr U cap=U(1)<<42;

U mul(U a,U b,U m) {return static_cast<U>(Wide(a)*b%m);}
Pair times(Pair a,U b,U m) {return {mul(a.first,b,m),mul(a.second,b,m)};}
Pair plus(Pair a,Pair b,U m) {return {(a.first+b.first)%m,(a.second+b.second)%m};}
Pair product(Pair a,Pair b,U m) {
    return {(mul(a.first,b.first,m)+m-mul(a.second,b.second,m))%m,
            (mul(a.first,b.second,m)+mul(a.second,b.first,m))%m};
}
Pair power(Pair a,U e,U m) {
    Pair t{1,0};
    for(;e;e>>=1,a=product(a,a,m)) if(e&1) t=product(t,a,m);
    return t;
}
// The modulus m is a positive power of p. Use Euler's theorem on units.
U inverse(U a,U p,U m) {
    const U original=a;
    U r=1;
    for(U e=m-m/p-1;e;e>>=1,a=mul(a,a,m)) if(e&1) r=mul(r,a,m);
    if(mul(r,original,m)!=1) throw std::logic_error("nonunit in oracle");
    return r;
}
U exponent(U p,U bound) {
    U e=0;
    for(U q=1;q<=bound/p;q*=p) ++e;
    return e;
}
void check(U v,U p,U e,Pair expected) {
    const auto got=batch_small::single(v,p,e);
    if(got!=expected)
        throw std::runtime_error("mismatch at v="+std::to_string(v)+" p="+
            std::to_string(p)+" E="+std::to_string(e));
}

// Small rows can use exact binomial coefficients, even for m near 2^42.
// At v<=120 the intermediate is less than 120*2^120.
Pair direct(U v,U p,U e) {
    if(v>120) throw std::logic_error("reference row too large");
    U m=1;
    for(U k=0;k<e;++k) m*=p;
    Wide bin=1;
    Pair w{},sum{};
    for(U s=0;s<2*v;++s) {
        if(s && s<=v) bin=bin*(v+1-s)/s;
        if(s>v) bin=0;
        const U t=static_cast<U>(bin%m);
        w=plus(product(w,{1,1},m),{(s&1)?(m-t)%m:t,0},m);
        U d=2*v-s,f=m;
        if(d%p) continue;
        while(!(d%p)) { d/=p; f/=p; }
        sum=plus(sum,times(w,mul(f,inverse(d,p,m),m),m),m);
    }
    return sum;
}

// Independent large-index control for 2v=p^2+b, 0<b<p odd. Denominators
// divisible by p are (p-h)p, 0<=h<p. At h=0 compute W_b modulo p^2.
// The other terms need W_(hp+b) modulo p only. Factor (1-x)^v modulo p
// as (1-x^p)^q (1-x)^r. All earlier low rows are complete and the
// current low row stops at b (validation/beta_single_2026-12-14.md, eq. 3).
Pair short_row(U n,U b,U p,U m) {
    Pair w{1,0};
    U a=1;
    for(U i=1;i<=b;++i) {
        a=mul(m-a,mul(n+1-i,inverse(i,p,m),m),m);
        w=plus(product({1,1},w,m),{a,0},m);
    }
    return w;
}
Pair square_case(U p,U b) {
    for(U t=2;t<=p/t;++t) if(!(p%t)) throw std::logic_error("expected prime");
    const U m=p*p,v=(m+b)/2,q=v/p,r=v%p;
    const Pair bp=power({1,1},p,p);
    const Pair factor=product(power({1,1},p+b-r,p),power({0,1},r,p),p);
    const Pair low=short_row(r,b,p,p);
    Pair prior{1,0},sum{};
    U a=1;
    for(U h=1;h<p;++h) {
        const U inv=inverse(h,p,p);
        a=h>q?0:mul(p-a,mul(q+1-h,inv,p),p);
        const auto w=plus(product(factor,prior,p),times(low,a,p),p);
        sum=plus(sum,times(w,p-inv,p),p);
        prior=plus(product(prior,bp,p),{a,0},p);
    }
    return plus(short_row(v,b,p,m),times(sum,p,m),m);
}

// Exact upper endpoint, U=2v=2^42. Write B=1+i. The desired 2-adic
// numerator is U times [x^U] (1-x)^v*(-log(1-x))/(1-Bx). In the
// convolution, indices j<=v of the logarithmic product vanish after
// multiplication by U*B^(U-j), since U clears each denominator at 2.
// For j>v, differentiating the binomial in v gives the coefficient
// 1/((j-v)*binom(j,v)). At j=2v-d with 0<d<v, the binomial is odd
// (no carry in v+(v-d)) and ord_2(v-d)=ord_2(d)<=floor(d/2).
// B^d therefore clears that denominator at 2. Only j=2v survives.
Pair power_of_two_case() {
    // C(2n,n)/2 = product_{1<=k<n} (1+n/k). Even k reduce to n/2.
    // For n>=2^21 a power of two, the factors for odd k and n-k
    // multiply to 1+2*n^2/(k*(n-k)), which is 1 modulo 2^42.
    U num=1,den=1;
    for(U n=2;n<=(U(1)<<20);n*=2)
        for(U k=1;k<n;k+=2) {
            num=mul(num,n+k,cap);
            den=mul(den,k,cap);
        }
    return {mul(den,inverse(num,2,cap),cap),0};
}

void expect_reject(U v,U p,U e) {
    try { (void)batch_small::single(v,p,e); }
    catch(const std::invalid_argument&) {return;}
    catch(const std::overflow_error&) {return;}
    throw std::runtime_error("accepted out-of-scope parameters");
}
} // namespace

int main() {
    try {
        std::mt19937_64 rng(20261214);
        unsigned old=0,exact=0,large=0;
        for(U k=1;k<=42;++k) {
            const U hi=U(1)<<k;
            for(U m:{hi,std::max<U>(2,hi-1),hi/2+1}) {
                batch_small::detail::Mod ring(m);
                const Wide bound=2*Wide(m)*m;
                for(unsigned i=0;i<400;++i) {
                    const Wide a=i==0?bound-1:((Wide(rng())<<64)|rng())%bound;
                    if(ring.reduce(a)!=a%m) throw std::runtime_error("bad wide reduction");
                }
            }
        }
        for(U p:{2,3,5,7,11,13,17,31,53,101,257,997}) {
            for(unsigned i=0;i<28;++i) {
                const U v=i<24?1+rng()%4096:1+rng()%1000000000;
                const U e=exponent(p,2*v);
                const auto ref=beta_small::single(static_cast<std::uint32_t>(v),
                    static_cast<std::uint32_t>(p),static_cast<std::uint32_t>(e));
                check(v,p,e,{ref.first,ref.second});
                ++old;
            }
        }
        for(U p:{2,3,5,7,11,13,17,31,53}) {
            const U e=exponent(p,cap);
            for(U v:{1,5,33,78,119,120}) {
                check(v,p,e,direct(v,p,e));
                ++exact;
            }
        }
        for(U p:{65537,65539,100003}) for(U b:{1,15}) {
            check((p*p+b)/2,p,2,square_case(p,b));
            ++large;
        }
        check(cap/2,2,42,power_of_two_case());
        expect_reject(cap/2+1,2,42);
        expect_reject(cap/2,2,43);
        expect_reject(cap/2,2,41);
        expect_reject(101,1,2);
        expect_reject(101,2,0);
        expect_reject(101,(U(1)<<21)+1,1);
        std::cout<<"PASS "<<old<<" original-kernel checks, "<<exact
                 <<" exact small rows, "<<large<<" endpoints and moduli above 2^32, "
                 <<"2^42 endpoint, 50400 wide reductions, 6 rejected inputs\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
