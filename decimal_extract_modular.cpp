// A series-free modular transform of the Chudnovsky factors.
// See validation/chud_agm.md. No stored data or pi constant.
#include "decimal_window_band.hpp"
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
    bool corrected=false;
    double seed=0,multiply=0,roots=0,means=0,divide=0,project=0,total=0;
};
void round_ball(mpz_class& out,const Ball& a) {
    if(!arb_is_finite(a.v) || mag_cmp_2exp_si(arb_radref(a.v),-1)>0)
        throw std::runtime_error("ball too wide to round within one unit");
    Int f;
    arf_get_fmpz(f.v,arb_midref(a.v),ARF_RND_NEAR);
    fmpz_get_mpz(out.get_mpz_t(),f.v);
}

constexpr U A=13591409,B=545140134,L=27ULL*53360*53360*53360;

// f(w)=4w^3+L(w-1) has derivative >= L everywhere. A residual
// certificate at the final midpoint encloses the unique real root.
void cubic(Ball& w,slong p) {
    Ball a,b,d;
    arb_one(w.v);
    for(slong bits=48;bits<p;bits*=2) {
        const slong at=std::min(p,2*bits+12);
        arb_mul(a.v,w.v,w.v,at);
        arb_mul(b.v,a.v,w.v,at);
        arb_mul_2exp_si(b.v,b.v,3);
        arb_add_ui(b.v,b.v,L,at);
        arb_mul_ui(a.v,a.v,12,at);
        arb_add_ui(a.v,a.v,L,at);
        arb_div(b.v,b.v,a.v,at);
        arb_get_mid_arb(w.v,b.v);
    }
    arb_mul(a.v,w.v,w.v,p);
    arb_mul(a.v,a.v,w.v,p);
    arb_mul_2exp_si(a.v,a.v,2);
    arb_div_ui(a.v,a.v,L,p);
    arb_sub_ui(d.v,w.v,1,p);
    arb_add(a.v,a.v,d.v,p);
    arb_add_error(w.v,a.v);
    if(!arb_is_positive(w.v))throw std::runtime_error("unresolved cubic");
}

// The Chudnovsky derivative collapses to a weighted sum of the
// differences of the squared means. No coefficient tree is constructed.
void factors(mpz_class& x,mpz_class& y,U n,U P,U G,Metrics& s) {
    auto start=Clock::now();
    const slong prec=static_cast<slong>(P+160);
    Ball w,a,b,T,S,tmp,c,r;
    cubic(w,prec);
    // r=1-2t=sqrt((3+w)/4); a=1; b=1-t; T=t/2.
    arb_add_ui(r.v,w.v,3,prec);
    arb_mul_2exp_si(r.v,r.v,-2);
    arb_sqrt(r.v,r.v,prec);
    arb_one(a.v);
    arb_add_ui(b.v,r.v,1,prec);
    arb_mul_2exp_si(b.v,b.v,-1);
    arb_sub(T.v,a.v,b.v,prec);
    arb_mul_2exp_si(T.v,T.v,-1);
    s.seed+=since(start);
    start=Clock::now();
    slong k=0,e=53;
    for(;;) {
        arb_add(S.v,a.v,b.v,prec);
        arb_mul_2exp_si(S.v,S.v,-1);
        const slong next=2*e+3;
        if(next>=static_cast<slong>(P)+k+40) {
            arb_add_error_2exp_si(S.v,1-next);
            arb_add_error_2exp_si(T.v,k+1-next);
            break;
        }
        if(2*next>=static_cast<slong>(P)+k+48) {
            // d_next=d^2/(16*S)+O(d_next^2). Compute the single
            // retained correction at the precision its magnitude needs.
            slong q=prec-2*e+k;
            arb_sub(c.v,a.v,b.v,q);
            arb_sqr(c.v,c.v,q);
            arb_div(c.v,c.v,S.v,q);
            arb_mul_2exp_si(c.v,c.v,-4);
            arb_mul_ui(tmp.v,c.v,3,q);
            arb_mul_2exp_si(tmp.v,tmp.v,-1);
            arb_sub(S.v,S.v,tmp.v,prec);
            arb_mul_2exp_si(c.v,c.v,k);
            arb_sub(T.v,T.v,c.v,prec);
            arb_add_error_2exp_si(S.v,3+k-2*next);
            arb_add_error_2exp_si(T.v,3+k-2*next);
            s.corrected=true;
            break;
        }
        auto t=Clock::now();
        arb_mul(tmp.v,a.v,b.v,prec);
        s.multiply+=since(t);
        t=Clock::now();
        arb_sqrt(b.v,tmp.v,prec);
        s.roots+=since(t);
        arb_add(a.v,S.v,b.v,prec);
        arb_mul_2exp_si(a.v,a.v,-1);
        arb_sub(tmp.v,a.v,b.v,prec);
        arb_mul_2exp_si(tmp.v,tmp.v,k);
        arb_sub(T.v,T.v,tmp.v,prec);
        e=next;
        ++k;
    }
    s.steps=k;
    s.means+=since(start);
    start=Clock::now();
    // Denominator = B*T + r*(A + (12*A-2*B) w^2/L).
    arb_sqr(c.v,w.v,prec);
    arb_mul_ui(c.v,c.v,2*B-12*A,prec);
    arb_div_ui(c.v,c.v,L,prec);
    arb_set_ui(a.v,A);
    arb_sub(c.v,a.v,c.v,prec);
    arb_mul_ui(T.v,T.v,B,prec);
    arb_addmul(T.v,c.v,r.v,prec);
    arb_mul_ui(S.v,S.v,B,prec);
    arb_div(c.v,S.v,T.v,prec);
    arb_mul_2exp_si(c.v,c.v,static_cast<slong>(P)-6);
    round_ball(x,c);
    arb_set_ui(b.v,5);
    arb_pow_ui(a.v,b.v,n,prec);
    arb_rsqrt_ui(c.v,163,prec);
    arb_mul(c.v,c.v,a.v,prec);
    arb_mul_2exp_si(c.v,c.v,n+G+6);
    round_ball(y,c);
    s.divide+=since(start);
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
        mpz_class x,y;
        factors(x,y,n,P,G,s);
        const auto t=Clock::now();
        const auto f=window_band::project(x,y,P,G,1,[](size_t count,unsigned,auto job) {
            for(size_t i=0;i<count;++i)job(i);
        });
        s.project+=since(t);
        const mpz_class scale("1000000000000"),unit=mpz_class(1)<<static_cast<mp_bitcnt_t>(G);
        const mpz_class shifted=f*scale,bottom=shifted%unit;
        if(bottom<=4*scale || unit-bottom<=4*scale)continue;
        const mpz_class d=shifted>>static_cast<mp_bitcnt_t>(G);
        const std::string a=d.get_str();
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
        if(argc<2)throw std::invalid_argument("usage: extract_modular POSITION [--threads=T] [--guard=G] [--timing]");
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
            <<"{\"engine\":\"modular\",\"certified\":true,\"N\":"<<N
            <<",\"threads\":"<<threads<<",\"guard\":"<<s.guard<<",\"passes\":"<<s.attempts
            <<",\"P\":"<<s.bits<<",\"steps\":"<<s.steps<<",\"means\":"<<s.means
            <<",\"multiply\":"<<s.multiply<<",\"roots\":"<<s.roots
            <<",\"seed\":"<<s.seed<<",\"corrected\":"<<(s.corrected?"true":"false")
            <<",\"divide\":"<<s.divide<<",\"product\":"<<s.project<<",\"total\":"<<s.total<<"}\n";
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}
