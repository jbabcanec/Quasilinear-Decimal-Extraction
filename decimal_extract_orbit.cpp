// A decimal window from a sampled half-integer cosine power.
// See validation/orbit.md. No trig, numerical pi or stored tables at run time.
#include <gmpxx.h>
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <future>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace orbit {
using Z=mpz_class;
using U=std::uint64_t;
using Clock=std::chrono::steady_clock;
static double seconds(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now()-t).count();
}
static size_t bits(const Z& z) {return mpz_sizeinbase(z.get_mpz_t(),2);}
static U number(const std::string& s,U lo,U hi) {
    U x;
    auto r=std::from_chars(s.data(),s.data()+s.size(),x);
    if(r.ec!=std::errc{} || r.ptr!=s.data()+s.size() || x<lo || x>hi)
        throw std::invalid_argument("number out of range: "+s);
    return x;
}
static Z power(unsigned long base,unsigned long e) {
    Z x;
    mpz_ui_pow_ui(x.get_mpz_t(),base,e);
    return x;
}
static std::vector<unsigned> primes(unsigned hi) {
    std::vector<bool> composite(hi+1);
    std::vector<unsigned> out;
    for(unsigned p=3;p<=hi;p+=2)if(!composite[p]){
        out.push_back(p);
        if(p<=hi/p)for(unsigned i=p*p;i<=hi;i+=2*p)composite[i]=true;
    }
    return out;
}
static Z product(const std::vector<unsigned>& v,size_t l,size_t h) {
    if(h-l<=12) {
        Z z=1;
        for(;l<h;++l)z*=v[l];
        return z;
    }
    const size_t m=(l+h)/2;
    return product(v,l,m)*product(v,m,h);
}
static Z binomial(unsigned m,const std::vector<unsigned>& ps) {
    std::vector<unsigned> v;
    for(unsigned p:ps) {
        if(p>2*m)break;
        for(U q=p;q<=2*m;q*=p)if(2*m/q>2*(m/q))v.push_back(p);
    }
    Z z=product(v,0,v.size());
    z<<=__builtin_popcount(m);
    return z;
}
struct Triple { Z p,q,t; };
struct Plan {
    unsigned m;
    unsigned fold;
    bool trim;
    std::map<unsigned,Z> div;
    // D(s)=oddpart(s! / lcm(1,...,s)). Each summand contains two
    // consecutive odd progressions with total length s, so D(s) divides it.
    // Cache only the incremental factor D(fw)/(D(fl)D(fr)) for stride f at each width.
    void plan(unsigned w,const std::vector<unsigned>& ps) {
        if(!trim || w==1 || div.count(w))return;
        const unsigned l=w/2,r=w-l;
        plan(l,ps);
        plan(r,ps);
        std::vector<unsigned> v;
        for(unsigned p:ps) {
            if(p>fold*r)break;
            for(U q=p;q<=fold*r;q*=p) {
                auto exponent=[&](U a)->U{return fold*a<q?0:fold*a/q-1;};
                const U e=exponent(w)-exponent(l)-exponent(r);
                if(e>2)throw std::logic_error("bad content");
                for(U i=0;i<e;++i)v.push_back(p);
            }
        }
        div.emplace(w,product(v,0,v.size()));
    }
    Z weight(unsigned k) const {
        if(fold==3)return 1;
        return Z(2*m-1)*(2*m-5)+Z(k)*k*12;
    }
    Triple step(unsigned i) const {
        Z p=1,q=1;
        for(unsigned j=1;j<=fold;++j) {
            const long x=static_cast<long>(2*fold*i+2*j-1);
            p*=static_cast<long>(2*m)-x;
            q*=2*m+static_cast<unsigned>(x);
        }
        if(trim && fold==6) {
            // D(6) = 3, D(3) = 1.
            p/=3;
            q/=3;
        }
        return {p,std::move(q),p*weight(fold*(i+1))};
    }
    // The triple represents the end/initial ratio P/Q and the sum
    // of the normalized noninitial samples T/Q for l < j <= h.
    Triple split(unsigned l,unsigned h,unsigned nt) const {
        if(h-l==1)return step(l);
        const unsigned mid=l+(h-l)/2;
        Triple a,b;
        if(nt>1 && h-l>=512) {
            auto f=std::async(std::launch::async,[this,l,mid,nt] {
                return split(l,mid,nt/2);
            });
            b=split(mid,h,nt-nt/2);
            a=f.get();
        } else {
            a=split(l,mid,1);
            b=split(mid,h,1);
        }
        a.t=a.t*b.q+a.p*b.t;
        a.p*=b.p;
        a.q*=b.q;
        if(trim) {
            const auto& d=div.at(h-l);
            if(d!=1)for(Z* z:{&a.p,&a.q,&a.t}) {
#ifdef ORBIT_CHECK
                if(!mpz_divisible_p(z->get_mpz_t(),d.get_mpz_t()))
                    throw std::logic_error("inexact common factor");
#endif
                mpz_divexact(z->get_mpz_t(),z->get_mpz_t(),d.get_mpz_t());
            }
        }
        return a;
    }
};
struct Metrics {
    unsigned guard=0,passes=0,j=0;
    size_t qbits=0;
    double setup=0,transfers=0,project=0,total=0;
};
// Reduce each signed part before division. There is no unscaled root sum.
static Z fraction(Z x,const Z& den,unsigned g) {
    mpz_mod(x.get_mpz_t(),x.get_mpz_t(),den.get_mpz_t());
    x<<=g;
    x/=den;
    return x;
}
static std::string extract(U N,unsigned threads,unsigned first,unsigned fold,bool trim,Metrics& stats) {
    const auto start=Clock::now();
    const U n=N-1;
    for(unsigned g=first;g<=4096;g*=2) {
        ++stats.passes;
        stats.guard=g;
        auto t=Clock::now();
        const U need=(3321929*n+999999)/1000000+g+(fold==6?12:5);
        const unsigned J=static_cast<unsigned>(4*((5*need+151)/152)),M=2*J;
        const unsigned count=3*J/fold,half=count/2;
        stats.j=J;
        auto ps=primes(2*M);
        Plan plan{M,fold,trim,{}};
        plan.plan(half,ps);
        // For stride 6 multiply the wave by 4 cos²(x/2) - 3.
        // This kills the aliases at ±π/3 exactly.
        const unsigned e=2*M-(fold==6?5:2);
        Z den0=binomial(M,ps)*M*((Z(1)<<e)+(fold==6?-1:1));
        if(fold==6)den0=den0*(2*M-1)*(2*M-2);
        const Z multiplier=(fold*power(5,n))<<static_cast<unsigned>(2*M+e+n);
        stats.setup+=seconds(t);
        t=Clock::now();
        Triple a,b;
        if(threads>1 && count>=512) {
            auto pending=std::async(std::launch::async,[&] {
                return plan.split(0,half,threads/2);
            });
            b=plan.split(half,count,threads-threads/2);
            a=pending.get();
        } else {
            a=plan.split(0,half,1);
            b=plan.split(half,count,1);
        }
        stats.transfers+=seconds(t);
        stats.qbits=bits(a.q)+bits(b.q);
        t=Clock::now();
        const Z den=den0*a.q;
        auto left=[&]()->Z {return fraction(multiplier*(plan.weight(0)*a.q+2*a.t),den,g);};
        auto right=[&]()->Z {return fraction(2*multiplier*a.p*b.t,den*b.q,g);};
        Z z;
        if(threads>1 && count>=512) {
            auto pending=std::async(std::launch::async,left);
            z=right();
            z+=pending.get();
        } else z=left()+right();
        mpz_fdiv_r_2exp(z.get_mpz_t(),z.get_mpz_t(),g);
        const Z decimal("1000000000000"),scaled=z*decimal;
        const Z unit=Z(1)<<g,rem=scaled%unit;
        stats.project+=seconds(t);
        if(rem<=3*decimal || unit-rem<=3*decimal)continue;
        const Z result=scaled>>g;
        const std::string digits=result.get_str();
        stats.total=seconds(start);
        return std::string(12-digits.size(),'0')+digits;
    }
    throw std::runtime_error("unresolved digit boundary");
}
}
#ifndef ORBIT_TEST
int main(int argc,char** argv) {
    try {
        using namespace orbit;
        if(argc<2)throw std::invalid_argument("usage: extract_orbit POSITION [--threads=T] [--guard=G] [--fold=3|6] [--plain] [--timing]");
        U n=number(argv[1],1,500000000);
        unsigned threads=16,guard=96,fold=6;
        bool trim=true,timing=false;
        for(int i=2;i<argc;++i) {
            const std::string arg=argv[i];
            if(arg=="--timing")timing=true;
            else if(arg=="--fold=3")fold=3;
            else if(arg=="--fold=6")fold=6;
            else if(arg=="--plain")trim=false;
            else if(arg.rfind("--threads=",0)==0)threads=number(arg.substr(10),1,64);
            else if(arg.rfind("--guard=",0)==0)guard=number(arg.substr(8),8,4096);
            else throw std::invalid_argument("unknown argument: "+arg);
        }
        Metrics s;
        std::cout<<extract(n,threads,guard,fold,trim,s)<<'\n';
        if(timing)std::cerr<<std::setprecision(10)
            <<"{\"engine\":\"orbit\",\"certified\":true,\"N\":"<<n
            <<",\"threads\":"<<threads<<",\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
            <<",\"fold\":"<<fold<<",\"trim\":"<<(trim?"true":"false")<<",\"J\":"<<s.j<<",\"qbits\":"<<s.qbits
            <<",\"setup\":"<<s.setup<<",\"transfers\":"<<s.transfers
            <<",\"project\":"<<s.project<<",\"total\":"<<s.total<<"}\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
#endif
