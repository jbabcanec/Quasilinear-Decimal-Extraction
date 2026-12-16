// An executable reduction to a single integer sum. The evaluator below
// is the slow reference. See validation/theta_root_2026-12-14.md.
#include "decimal_window_band.hpp"
#include <charconv>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <system_error>
namespace squares {
using U=std::uint64_t;
using Clock=std::chrono::steady_clock;
static double elapsed(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now()-t).count();
}
struct Metrics {
    U P=0,guard=0,passes=0,evals=0,calls=0,terms=0;
    double sums=0,total=0;
};
static mpz_class square_root(const mpz_class& x) {
    mpz_class r;
    mpz_sqrt(r.get_mpz_t(),x.get_mpz_t());
    return r;
}
static unsigned cutoff(U s) {
    // Binary search to avoid an uncharged linear scan in the driver.
    U lo=0,hi=1;
    while(4*hi*hi<s+2)hi*=2;
    while(lo+1<hi) {
        const U mid=(hi+lo)/2;
        if(4*mid*mid>=s+2)hi=mid;
        else lo=mid;
    }
    return static_cast<unsigned>(hi);
}
// Contract for a replacement: absolute integer error <= 2J from
// sum_{j=1..J} floor(u^(j*j) / 2^(s*(j*j-1))). No other callbacks.
static mpz_class square_sum(const mpz_class& u,U s,unsigned J,Metrics& stats) {
    auto start=Clock::now();
    mpz_class term=u,odd=u,sum=0;
    const mpz_class q2=(u*u)>>s;
    for(unsigned j=1;j<=J;++j) {
        sum+=term;
        if(j==J || !term)break;
        odd=(odd*q2)>>s;
        term=(term*odd)>>s;
    }
    stats.terms+=J;
    ++stats.calls;
    stats.sums+=elapsed(start);
    return sum;
}
struct Values { mpz_class T,F; };
static void factors(mpz_class& x,mpz_class& y,U n,U P,U G,Metrics& stats) {
    U old=8;
    mpz_class u=11; // denominator 2^old
    const U target=P+64;
    for(U p=16,extra=0;extra<4;p=std::min(2*p,target)) {
        if(p==target)++extra;
        ++stats.evals;
        const U s=2*p+64;
        const unsigned J=cutoff(s);
        const mpz_class unit=mpz_class(1)<<s,H=mpz_class(1)<<(s-p);
        const unsigned long E=32UL*(J+1);
        u<<=s-old;
        old=s;
        if(u<(unit>>5) || u+H>(unit>>4) || E>=(1UL<<28))
            throw std::runtime_error("square-sum bracket or precision failure");
        const mpz_class c=square_root(square_root((unit>>1)<<s)<<s);
        auto values=[&](const mpz_class& a) {
            const mpz_class a2=(a*a)>>s,a4=(a2*a2)>>s;
            mpz_class T=unit+2*square_sum(a,s,J,stats);
            const mpz_class even=unit+2*square_sum(a4,s,J,stats);
            mpz_class F=2*even-T-((c*T)>>s);
            return Values{std::move(T),std::move(F)};
        };
        const auto left=values(u),right=values(u+H);
        const mpz_class delta=right.F-left.F;
        if(delta>=-2*H)throw std::runtime_error("unresolved square-sum derivative");
        if(p==target && abs(left.F)+E<=H) {
            // D T at the root is within 2*2^(-p) of u deltaT/(unit H).
            const mpz_class den=2*u*(right.T-left.T);
            if(den<=0)throw std::runtime_error("nonpositive factor");
            x=(left.T+(mpz_class(1)<<(s-P)))>>(s-P+1);
            mpz_class num;
            mpz_ui_pow_ui(num.get_mpz_t(),5,n);
            // Keep each shift within the Windows GMP bit-count type.
            num<<=n+G;
            num<<=s;
            num<<=s-p;
            y=(num+(den>>1))/den;
            return;
        }
        // Secant step on the dyadic grid. The final residual is checked
        // independently, so truncation here only affects convergence.
        u-=(left.F*H)/delta;
    }
    throw std::runtime_error("square-sum residual failed");
}
static std::string window(U N,U first,Metrics& stats) {
    const auto start=Clock::now();
    const U n=N-1,width=(3321929*n+999999)/1000000;
    for(U G=first;G<=4096;G*=2) {
        const U P=128*((width+2*G+16+127)/128)-G;
        stats.P=P;stats.guard=G;++stats.passes;
        mpz_class x,y;
        factors(x,y,n,P,G,stats);
        const auto r=window_band::project(x,y,P,G,1,[](size_t count,unsigned,auto job) {
            for(size_t i=0;i<count;++i)job(i);
        });
        const mpz_class cells("1000000000000"),unit=mpz_class(1)<<G;
        mpz_class v=r*cells,digit=v>>G;
        mpz_fdiv_r_2exp(v.get_mpz_t(),v.get_mpz_t(),G);
        if(v<=4*cells || unit-v<=4*cells)continue;
        const auto a=digit.get_str();
        stats.total=elapsed(start);
        return std::string(12-a.size(),'0')+a;
    }
    throw std::runtime_error("unresolved decimal boundary at guard limit");
}
[[maybe_unused]] static U number(const std::string& a,U lo,U hi) {
    U x=0;
    const auto t=std::from_chars(a.data(),a.data()+a.size(),x);
    if(t.ec!=std::errc{} || t.ptr!=a.data()+a.size() || x<lo || x>hi)
        throw std::invalid_argument("invalid number: "+a);
    return x;
}
} // namespace squares
#ifndef SQUARE_SUM_TEST
int main(int argc,char** argv) {
    using namespace squares;
    try {
        if(argc<2)throw std::invalid_argument("usage: extract_squares POSITION [--guard=G] [--timing]");
        U n=number(argv[1],1,500000000),guard=96;
        bool timing=false;
        for(int i=2;i<argc;++i) {
            std::string a=argv[i];
            if(a=="--timing")timing=true;
            else if(a.rfind("--guard=",0)==0)guard=number(a.substr(8),8,4096);
            else throw std::invalid_argument("unknown option "+a);
        }
        Metrics s;
        std::cout<<window(n,guard,s)<<'\n';
        if(timing)std::cerr<<std::setprecision(10)
            <<"{\"engine\":\"integer-squares\",\"certified\":true,\"N\":"<<n
            <<",\"threads\":1,\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
            <<",\"P\":"<<s.P<<",\"evaluations\":"<<s.evals<<",\"calls\":"<<s.calls
            <<",\"terms\":"<<s.terms<<",\"sums\":"<<s.sums<<",\"total\":"<<s.total<<"}\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
#endif
