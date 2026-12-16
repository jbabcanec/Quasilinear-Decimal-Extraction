// C++17 + GMP. Independent tests of the complete large-prime residue.
// g++ -std=c++17 -O2 validation/check_batch_high.cpp -lgmpxx -lgmp
#include "../decimal_batch_high.hpp"
#include <iostream>
#include <string>

namespace {
using batched::U;
using batched::Z;
using batched::Pair;
using batched::Request;
using batched::integer;
using batched::word;
constexpr U limit=U(1)<<42;
struct Gaussian { Z x,y; };
struct Counts {
    U direct=0,wide=0,even=0,forward=0,reflected=0,near_square=0,max_c=0;
} counts;

static Z inverse(U k,const Z& p) {
    const Z a=integer(k);
    Z out;
    if(!mpz_invert(out.get_mpz_t(),a.get_mpz_t(),p.get_mpz_t()))
        throw std::logic_error("nonunit reference denominator");
    return out;
}
static Gaussian multiply(const Gaussian& a,const Gaussian& b,const Z& p) {
    return {(a.x*b.x-a.y*b.y)%p,(a.x*b.y+a.y*b.x)%p};
}
static Gaussian power(Gaussian a,U n,const Z& p) {
    Gaussian z{1,0};
    while(n) {
        if(n&1) z=multiply(z,a,p);
        a=multiply(a,a,p);
        n>>=1;
    }
    return z;
}
static Z signed_binomial(U n,U k) {
    const Z top=integer(n);
    Z z;
    if(k>n) return z;
    const U bottom=std::min(k,n-k);
    if(bottom>4096) throw std::logic_error("reference binomial too wide");
    mpz_bin_ui(z.get_mpz_t(),top.get_mpz_t(),static_cast<unsigned long>(bottom));
    if(k&1) z=-z;
    return z;
}
static Pair normalized(const Gaussian& a,const Z& p) {
    return {word(batched::mod(a.x,p)),word(batched::mod(a.y,p))};
}
static void check(U u,U p,Pair low,const Gaussian& ref_low,const Z& ref_im,bool wide) {
    const Z modulus=integer(p);
    const Pair want=normalized(ref_low,modulus);
    if(low.x!=want.x || low.y!=want.y)
        throw std::logic_error("low mismatch at u="+std::to_string(u)+", p="+std::to_string(p));
    if(batched::high_im(u,p,low)!=word(batched::mod(ref_im,modulus)))
        throw std::logic_error("high mismatch at u="+std::to_string(u)+", p="+std::to_string(p));
    if(wide) ++counts.wide;
    else ++counts.direct;
    counts.near_square+=u/p==p-1;
    counts.max_c=std::max(counts.max_c,u/p);
}

// Small independent oracle. Construct all W_s over Z[i] directly from
// binom(v,s), then visit precisely the indices where p divides u-s.
static void small(U u) {
    std::vector<Gaussian> w;
    Gaussian z{0,0};
    for(U s=0;s<u;++s) {
        z={z.x-z.y+signed_binomial(u/2,s),z.x+z.y};
        w.push_back(z);
    }
    std::vector<Request> buf[2];
    auto verify=[&](U p,Pair low) {
        Z sum;
        for(U k=p;k<=u;k+=p) sum+=w[u-k].y*inverse(k/p,integer(p));
        check(u,p,low,w[u%p],sum,false);
    };
    for(U p=2;p<=u;++p) {
        if(p<=u/p) continue;
        bool prime=true;
        for(U i=2;i<=p/i;++i) if(p%i==0) { prime=false; break; }
        if(!prime) continue;
        if(p==2) verify(p,{1,0}); // u=2 only
        else if((u/p)&1) {
            const Request req{p,(u%p)/2};
            buf[req.shorter()].push_back(req);
        } else {
            verify(p,batched::even_low(u,p));
            ++counts.even;
        }
    }
    for(bool d:{false,true}) batched::batch(u,buf[d],d,[&](Request req,Pair low) {
        verify(req.p,low);
        if(d) ++counts.reflected;
        else ++counts.forward;
    });
}

// For wide primes, compute [x^s](1-x)^r/(1-Bx) by the full binomial
// formula, a short explicit sum, or walking backwards from W_r=i^r.
static Gaussian coefficient(U s,U r,const Z& p) {
    if(s>=r) return multiply(power({1,1},s-r,p),power({0,1},r,p),p);
    if(s<=r-s) {
        Gaussian z{0,0};
        for(U k=0;k<=s;++k) {
            const auto b=power({1,1},s-k,p);
            const auto t=signed_binomial(r,k);
            z.x+=t*b.x;
            z.y+=t*b.y;
        }
        return z;
    }
    Gaussian z=power({0,1},r,p);
    const Z half=inverse(2,p);
    for(U k=r;k>s;--k) {
        z.x-=signed_binomial(r,k);
        z=multiply(z,{half,-half},p);
    }
    return z;
}
// Independent convolution in the high digit, without the high-row update
// or any word-sized modular product. The selected b stay near an endpoint.
static void wide(U u,U p) {
    const U c=u/p,b=u%p,q=(u/2)/p,r=(u/2)%p;
    if(u>limit || p<=UINT32_MAX || !c || c>=p) throw std::logic_error("bad wide case");
    const auto modulus=integer(p);
    std::vector<Gaussian> t;
    std::vector<Z> choose;
    for(U i=0;i<c;++i) t.push_back(coefficient(b+i*p,r,modulus));
    for(U i=0;i<=q;++i) choose.push_back(signed_binomial(q,i));
    Z sum;
    for(U h=0;h<c;++h) {
        Z y;
        for(U k=0;k<=std::min(h,q);++k) y+=choose[k]*t[h-k].y;
        sum+=y*inverse(c-h,modulus);
    }
    if(c&1) {
        std::vector<Request> a{{p,b/2}};
        const bool d=a.front().shorter();
        batched::batch(u,a,d,[&](Request,Pair low) {
            check(u,p,low,t[0],sum,true);
            if(d) ++counts.reflected;
            else ++counts.forward;
        });
    } else {
        check(u,p,batched::even_low(u,p),t[0],sum,true);
        ++counts.even;
    }
}
static U next_prime(U start,U residue) {
    Z p=integer(start);
    do mpz_nextprime(p.get_mpz_t(),p.get_mpz_t());
    while(mpz_fdiv_ui(p.get_mpz_t(),4)!=residue);
    return word(p);
}
} // namespace

int main() {
    try {
        for(U u=2;u<=256;u+=2) small(u);
        for(U u:{288,360,528,840,960,1024,4096}) small(u);
        for(U bits:{32,35,39,40,41}) for(U residue:{1,3}) {
            const U p=next_prime(U(1)<<bits,residue);
            for(U c:{1,2,3,4,5,7,10,15,31}) {
                // Odd c tests the two short incomplete tails. Even c also
                // includes complete sums with arbitrary large exponents.
                const U odd[]={1,15,p-2,p-18},even[]={0,2,2*(p/3),p-1};
                for(U i=0;i<4;++i) {
                    const U u=c*p+((c&1)?odd[i]:even[i]);
                    if(u<=limit) wide(u,p);
                }
            }
        }
        wide(limit,next_prime((U(1)<<40)-10000,3));
        wide(1023*next_prime(U(1)<<32,1)+1,next_prime(U(1)<<32,1));
        if(!counts.even || !counts.forward || !counts.reflected || !counts.near_square)
            throw std::logic_error("insufficient high-row coverage");
        std::cout<<"PASS "<<counts.direct<<" direct, "<<counts.wide<<" wide, "
                 <<counts.even<<" even, "<<counts.forward<<" forward, "
                 <<counts.reflected<<" reflected, "<<counts.near_square
                 <<" at c=p-1, maximum c="<<counts.max_c<<'\n';
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
