// Direct decimal extraction via the squares of two means. No series, sieve,
// saved constants or prefix of pi. Build with FLINT (including Arb) and GMP.
#include <flint/arb.h>
#include <flint/fmpz.h>
#include <chrono>
#include <charconv>
#include <string>
#include <iostream>
#include <stdexcept>
#include <iomanip>
#include <system_error>
#include <cstdint>

namespace {
using Clock=std::chrono::steady_clock;
using U=std::uint64_t;
double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now()-t).count(); }

struct Ball {
    arb_t v;
    Ball(){arb_init(v);}
    Ball(const Ball&)=delete;
    ~Ball(){arb_clear(v);}
};
struct Int {
    fmpz_t v;
    Int(){fmpz_init(v);}
    Int(const Int&)=delete;
    ~Int(){fmpz_clear(v);}
};
struct Metrics {
    U attempts=0,guard=0,bits=0,steps=0;
    double multiply=0,roots=0,means=0,divide=0,project=0,total=0;
};
void round_ball(Int& out,const Ball& a) {
    if(!arb_is_finite(a.v) || mag_cmp_2exp_si(arb_radref(a.v),-1)>0)
        throw std::runtime_error("ball too wide to round within one unit");
    arf_get_fmpz(out.v,arb_midref(a.v),ARF_RND_NEAR);
}

// X=a^2, Y=b^2 in Gauss-Legendre. The t correction is exactly
// X_next-Y_next, so one multiplication and one radical suffice per step.
// If d=X-Y<=2^-e then d_next<=d^2/8. On stopping, use (X+Y)/2 as
// a common estimate for M^2 with error <=2*d_next, skipping a radical.
void factors(Int& x,Int& y,U n,U P,U G,Metrics& s) {
    const auto start=Clock::now();
    const slong prec=static_cast<slong>(P+128);
    Ball X,Y,T,A,b;
    arb_one(X.v);
    arb_one(Y.v);
    arb_mul_2exp_si(Y.v,Y.v,-1);
    arb_one(T.v);
    arb_mul_2exp_si(T.v,T.v,-2);
    slong k=0,e=1;
    for(;;) {
        arb_add(A.v,X.v,Y.v,prec);
        arb_mul_2exp_si(A.v,A.v,-1);
        const slong next=2*e+3;
        if(next>=static_cast<slong>(P)+k+16) {
            arb_add_error_2exp_si(A.v,1-next);
            arb_add_error_2exp_si(T.v,k+1-next);
            break;
        }
        auto t=Clock::now();
        arb_mul(b.v,X.v,Y.v,prec);
        s.multiply+=since(t);
        t=Clock::now();
        arb_sqrt(Y.v,b.v,prec);
        s.roots+=since(t);
        arb_add(X.v,A.v,Y.v,prec);
        arb_mul_2exp_si(X.v,X.v,-1);
        arb_sub(b.v,X.v,Y.v,prec);
        arb_mul_2exp_si(b.v,b.v,k);
        arb_sub(T.v,T.v,b.v,prec);
        e=next;
        ++k;
    }
    s.steps=k;
    arb_mul_2exp_si(A.v,A.v,P);
    round_ball(x,A);
    s.means+=since(start);
    const auto t=Clock::now();
    arb_set_ui(b.v,5);
    arb_pow_ui(A.v,b.v,n,prec);
    arb_div(X.v,A.v,T.v,prec);
    arb_mul_2exp_si(X.v,X.v,n+G);
    round_ball(y,X);
    s.divide+=since(t);
}

// x=2^P M^2 + delta, y=2^G 10^n/T + epsilon. Retain bits [P, P+G)
// with P+G=2h. The high-by-high quadrant cannot affect those bits.
void project(Int& z,Int& x,Int& y,U h,U P,U G) {
    Int a,b,r;
    fmpz_fdiv_q_2exp(a.v,x.v,h);
    fmpz_fdiv_q_2exp(b.v,y.v,h);
    fmpz_fdiv_r_2exp(x.v,x.v,h);
    fmpz_fdiv_r_2exp(y.v,y.v,h);
    fmpz_mul(z.v,x.v,y.v);
    fmpz_mul(r.v,a.v,y.v);
    fmpz_addmul(r.v,b.v,x.v);
    fmpz_fdiv_r_2exp(r.v,r.v,h);
    fmpz_mul_2exp(r.v,r.v,h);
    fmpz_add(z.v,z.v,r.v);
    fmpz_fdiv_q_2exp(z.v,z.v,P);
    fmpz_fdiv_r_2exp(z.v,z.v,G);
}

std::string window(U N,U threads,U first,Metrics& s) {
    const auto start=Clock::now();
    flint_set_num_threads(static_cast<int>(threads));
    const U n=N-1, width=(3321929*n+999999)/1000000;
    for(U G=first;G<=4096;G*=2) {
        const U h=64*((width+2*G+16+127)/128), P=2*h-G;
        ++s.attempts;
        s.guard=G;
        s.bits=P;
        Int x,y,f,bottom,top,d;
        factors(x,y,n,P,G,s);
        const auto t=Clock::now();
        project(f,x,y,h,P,G);
        s.project+=since(t);
        // M^2<=1, 1/T<8, 2^G 10^n / 2^P <= 2^-16. Rounding both
        // inputs contributes <2 fixed-point units, flooring adds <1.
        constexpr U scale=1000000000000ULL;
        fmpz_mul_ui(f.v,f.v,scale);
        fmpz_fdiv_r_2exp(bottom.v,f.v,G);
        fmpz_one(top.v);
        fmpz_mul_2exp(top.v,top.v,G);
        fmpz_sub(top.v,top.v,bottom.v);
        if(fmpz_cmp_ui(bottom.v,3*scale)<=0 || fmpz_cmp_ui(top.v,3*scale)<=0)continue;
        fmpz_fdiv_q_2exp(d.v,f.v,G);
        const std::string a=std::to_string(fmpz_get_ui(d.v));
        s.total=since(start);
        return std::string(12-a.size(),'0')+a;
    }
    throw std::runtime_error("unresolved decimal boundary at guard limit");
}
U number(const std::string& s,U minimum,U maximum) {
    U value=0;
    const auto r=std::from_chars(s.data(),s.data()+s.size(),value);
    if(r.ec!=std::errc{} || r.ptr!=s.data()+s.size() || value<minimum || value>maximum)
        throw std::invalid_argument("invalid number: "+s);
    return value;
}
} // namespace
int main(int argc,char** argv) {
    try {
        static_assert(sizeof(ulong)>=8,"64-bit FLINT limbs required");
        if(argc<2)throw std::invalid_argument("usage: extract_means POSITION [--threads=T] [--guard=G] [--timing]");
        const U N=number(argv[1],1,500000000);
        bool timing=false;
        U threads=16,guard=96;
        for(int i=2;i<argc;++i) {
            const std::string a=argv[i];
            if(a=="--timing")timing=true;
            else if(a.rfind("--threads=",0)==0)threads=number(a.substr(10),1,64);
            else if(a.rfind("--guard=",0)==0)guard=number(a.substr(8),8,4096);
            else throw std::invalid_argument("unknown argument "+a);
        }
        Metrics s;
        std::cout<<window(N,threads,guard,s)<<'\n';
        if(timing)std::cerr<<std::setprecision(10)
            <<"{\"engine\":\"squared-means\",\"certified\":true,\"N\":"<<N
            <<",\"threads\":"<<threads<<",\"guard\":"<<s.guard<<",\"passes\":"<<s.attempts
            <<",\"P\":"<<s.bits<<",\"steps\":"<<s.steps<<",\"means\":"<<s.means
            <<",\"multiply\":"<<s.multiply<<",\"roots\":"<<s.roots
            <<",\"divide\":"<<s.divide<<",\"product\":"<<s.project<<",\"total\":"<<s.total<<"}\n";
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}

