// Direct decimal windows from a Jacobi theta root. No pi constant, logarithm,
// exponential, elliptic-function call, Chudnovsky sum or input digit data.
// See validation/theta_root_2026-12-14.md for the residual certificate.
#include <flint/arb.h>
#include <flint/fmpz.h>
#include "decimal_window_band.hpp"
#include <charconv>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <system_error>

namespace theta_root {
using Clock=std::chrono::steady_clock;
using U=std::uint64_t;
static double elapsed(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now()-t).count();
}
struct Ball {
    arb_t v;
    Ball(){arb_init(v);}
    ~Ball(){arb_clear(v);}
    Ball(const Ball&)=delete;
    Ball& operator=(const Ball&)=delete;
};
struct Metrics {
    U guard=0,P=0,passes=0,steps=0,evals=0,terms=0,last_terms=0;
    bool sparse=false;
    U levels=0,last_depth=0;
    double duplication=0,series=0,newton=0,factors=0,product=0,total=0;
};
struct Values {
    Ball a,da,d2a,f,df; // theta3, D theta3, D^2 theta3, theta4-c theta3, D(theta4-c theta3)
};
static bool in_range(const Ball& q) {
    Ball a,b,one;
    arb_mul_ui(a.v,q.v,24,128);
    arb_mul_ui(b.v,q.v,22,128);
    arb_one(one.v);
    return arb_ge(a.v,one.v) && arb_le(b.v,one.v);
}
static bool at_most(const Ball& x,slong e) {
    if(!arb_is_finite(x.v))return false;
    mag_t m;mag_init(m);
    arb_get_mag(m,x.v);
    const bool ok=mag_cmp_2exp_si(m,e)<=0;
    mag_clear(m);
    return ok;
}

// D = q d/dq. For j >= J the sum of each omitted absolute tail
// is at most 4 J^4 2^(-4 J^2), hence at most 2^(-prec) for this J.
static void evaluate(Values& z,const Ball& q,slong prec,Metrics& s) {
    if(!in_range(q))throw std::runtime_error("theta argument outside bracket");
    const auto t=Clock::now();
    slong J=2;
    while(4*J*J < prec+2+4*(64-__builtin_clzll(J)))++J;
    Ball odd,even,dodd,deven,power,step,q2,c,tmp;
    arb_set(power.v,q.v);
    arb_mul(q2.v,q.v,q.v,prec);
    arb_mul(step.v,q2.v,q.v,prec);
    for(slong j=1;j<J;++j) {
        // q^((j+1)^2) = q^(j^2) q^(2j+1).
        auto& v=(j&1)?odd:even;
        auto& dv=(j&1)?dodd:deven;
        arb_add(v.v,v.v,power.v,prec);
        arb_addmul_ui(dv.v,power.v,j*j,prec);
        arb_addmul_ui(z.d2a.v,power.v,j*j*j*j,prec);
        if(j+1<J) {
            const slong work=std::max<slong>(80,prec-4*j*j+16);
            arb_mul(power.v,power.v,step.v,work);
            arb_mul(step.v,step.v,q2.v,work);
        }
    }
    arb_add(z.a.v,even.v,odd.v,prec);
    arb_mul_2exp_si(z.a.v,z.a.v,1);
    arb_add_ui(z.a.v,z.a.v,1,prec);
    arb_sub(z.f.v,even.v,odd.v,prec);
    arb_mul_2exp_si(z.f.v,z.f.v,1);
    arb_add_ui(z.f.v,z.f.v,1,prec);
    arb_add(z.da.v,deven.v,dodd.v,prec);
    arb_mul_2exp_si(z.da.v,z.da.v,1);
    arb_sub(z.df.v,deven.v,dodd.v,prec);
    arb_mul_2exp_si(z.df.v,z.df.v,1);
    arb_mul_2exp_si(z.d2a.v,z.d2a.v,1);
    for(Ball* x:{&z.a,&z.da,&z.d2a,&z.f,&z.df})arb_add_error_2exp_si(x->v,-prec);
    arb_rsqrt_ui(tmp.v,2,prec);
    arb_sqrt(c.v,tmp.v,prec);
    arb_submul(z.f.v,c.v,z.a.v,prec);
    arb_submul(z.df.v,c.v,z.da.v,prec);
    s.last_terms=J-1;
    s.terms+=J-1;
    ++s.evals;
    s.series+=elapsed(t);
}


// A = theta3^2, B = theta2^2, u = D log A. Going from q^2 to q,
// A' = A+B, B' = 2 sqrt(A B), u' = 2u + A B - B^2.
// The previous product gives B^2 for free. Derivatives require only
// additions and binary shifts until the last level.
static_assert(sizeof(slong)==8 && sizeof(ulong)==8,"64-bit FLINT words required");
static slong height(slong p) {
    slong d=1;
    while((4LL<<d)<p+8)++d;
    return d;
}
// Input is the deep power s=q^m, m=2^(depth-1). Its binary exponent
// brackets the implicit q without taking an m-th root.
static void reverse(Values& z,const Ball& seed,slong p,bool last,Metrics& s) {
    const auto t=Clock::now();
    const slong depth=height(p),m=1LL<<(depth-1);
    Ball lower,upper;
    arb_one(lower.v);arb_mul_2exp_si(lower.v,lower.v,-5*m);
    arb_one(upper.v);arb_mul_2exp_si(upper.v,upper.v,-4*m);
    if(!arb_ge(seed.v,lower.v) || !arb_le(seed.v,upper.v))
        throw std::runtime_error("deep theta power outside bracket");
    const slong err=5-(4LL<<depth);
    Ball a,b,b2,u,x,w,h,c;
    arb_one(a.v);
    arb_add_error_2exp_si(a.v,err);
    arb_one(b.v);
    arb_add_error_2exp_si(b.v,err);
    // At t=q^(2^depth), B(t) = 4 sqrt(t) (1+O(t)).
    arb_mul(b.v,b.v,seed.v,p);
    arb_mul_2exp_si(b.v,b.v,2);
    arb_add_error_2exp_si(b2.v,err);
    arb_add_error_2exp_si(u.v,err);
    for(slong k=depth-1;k>=0;--k) {
        arb_mul(w.v,a.v,b.v,p);
        arb_mul_2exp_si(u.v,u.v,1);
        arb_sub(u.v,u.v,b2.v,p);
        arb_add(u.v,u.v,w.v,p);
        arb_add(x.v,a.v,b.v,p);
        if(!k)break;
        arb_mul_2exp_si(b2.v,w.v,2);
        arb_sqrt(b.v,b2.v,p);
        arb_swap(a.v,x.v);
    }
    // At the top, x=theta3^2, h=theta4^2, 4w=theta2^4.
    arb_sub(h.v,a.v,b.v,p);
    arb_sqrt(z.a.v,x.v,p);
    arb_sqrt(z.f.v,h.v,p);
    arb_mul_2exp_si(u.v,u.v,-1);  // D log theta3
    arb_mul(z.da.v,z.a.v,u.v,p);
    if(last) {
        // D² theta3 / theta3 = 3 (D log theta3)^2 + w h^2 / 2.
        arb_mul(x.v,u.v,u.v,p);
        arb_mul_ui(x.v,x.v,3,p);
        arb_mul(h.v,h.v,h.v,p);
        arb_mul_2exp_si(h.v,h.v,-1);
        arb_addmul(x.v,w.v,h.v,p);
        arb_mul(z.d2a.v,x.v,z.a.v,p);
    }
    arb_mul(x.v,z.f.v,w.v,p);
    arb_rsqrt_ui(h.v,2,p);
    arb_sqrt(c.v,h.v,p);
    arb_submul(z.f.v,c.v,z.a.v,p);
    arb_mul(z.df.v,u.v,z.f.v,p);
    arb_sub(z.df.v,z.df.v,x.v,p);
    s.levels+=depth;
    s.last_depth=depth;
    ++s.evals;
    s.duplication+=elapsed(t);
}

static mpz_class rounded(const Ball& x) {
    if(!arb_is_finite(x.v) || mag_cmp_2exp_si(arb_radref(x.v),-1)>0)
        throw std::runtime_error("insufficient factor accuracy");
    fmpz_t f;
    fmpz_init(f);
    arf_get_fmpz(f,arb_midref(x.v),ARF_RND_NEAR);
    mpz_class out;
    fmpz_get_mpz(out.get_mpz_t(),f);
    fmpz_clear(f);
    return out;
}
static void factors(mpz_class& x,mpz_class& y,U n,slong P,slong G,Metrics& s) {
    Ball q,d,tmp;
    arb_set_ui(q.v,11);
    arb_mul_2exp_si(q.v,q.v,-8);
    // Each Newton step only proposes a dyadic argument. Final acceptance
    // uses F(q) and a first-order correction, independent of earlier steps.
    const slong target=P+48;
    std::vector<slong> schedule;
    for(slong p=target;p>8;p=(p+1)/2)schedule.push_back(p);
    // Two inexpensive seed refinements cover the initial power's loss
    // of relative accuracy. Later adjacent heights differ by at most one.
    if(!s.sparse)schedule.insert(schedule.end(),2,8);
    slong exponent=0;
    for(unsigned attempt=0;attempt<schedule.size()+3;++attempt) {
        const slong next=attempt<schedule.size()?schedule[schedule.size()-1-attempt]:target;
        const bool last=next==target;
        const slong prec=next+64+4*(64-__builtin_clzll(next));
        Values z;
        if(s.sparse)evaluate(z,q,prec,s);
        else {
            const auto before=Clock::now();
            // q holds a dyadic approximation to q_star^(2^exponent).
            // Transfer it directly instead of rebuilding every power.
            while(exponent<height(prec)-1) {
                arb_mul(tmp.v,q.v,q.v,prec);
                arb_get_mid_arb(q.v,tmp.v);
                ++exponent;
            }
            s.newton+=elapsed(before);
            reverse(z,q,prec,last,s);
        }
        auto t=Clock::now();
        if(!arb_is_negative(z.df.v))throw std::runtime_error("unresolved derivative");
        arb_div(d.v,z.f.v,z.df.v,prec);
        if(last && at_most(z.f,-((P+1)/2)-16)) {
            // For g = theta3 and D theta3, g(q*) differs from
            // g(q) - (F/DF) Dg(q) by <= 2^(-P-30). See the proof.
            arb_submul(z.a.v,d.v,z.da.v,prec);
            arb_submul(z.da.v,d.v,z.d2a.v,prec);
            arb_add_error_2exp_si(z.a.v,-P-30);
            arb_add_error_2exp_si(z.da.v,-P-30);
            arb_mul_2exp_si(z.a.v,z.a.v,P-1);
            x=rounded(z.a);
            arb_mul_2exp_si(z.da.v,z.da.v,1);
            arb_inv(d.v,z.da.v,prec);
            arb_set_ui(tmp.v,5);
            arb_pow_ui(tmp.v,tmp.v,n,prec);
            arb_mul(d.v,d.v,tmp.v,prec);
            arb_mul_2exp_si(d.v,d.v,n+G);
            y=rounded(d);
            s.factors+=elapsed(t);
            return;
        }
        // Newton for F(seed^(1/m)) in seed. Its logarithmic derivative
        // is DF/m, while the final factor correction uses unscaled F/DF.
        arb_mul_2exp_si(d.v,d.v,exponent);
        arb_set(tmp.v,q.v);
        arb_submul(tmp.v,q.v,d.v,prec);
        arb_get_mid_arb(q.v,tmp.v);
        s.newton+=elapsed(t);
        ++s.steps;
    }
    throw std::runtime_error("root certificate did not converge");
}

static std::string window(U N,U first,Metrics& s) {
    const auto start=Clock::now();
    const U n=N-1,width=(3321929*n+999999)/1000000;
    for(U G=first;G<=4096;G*=2) {
        const U P=128*((width+2*G+16+127)/128)-G;
        s.P=P; s.guard=G;
        ++s.passes;
        mpz_class x,y;
        factors(x,y,n,P,G,s);
        const auto t=Clock::now();
        auto residue=window_band::project(x,y,P,G,1,[](size_t count,unsigned,auto task) {
            for(size_t i=0;i<count;++i)task(i);
        });
        s.product+=elapsed(t);
        // Factor errors <2 units and a floor plus omitted carry <2 units.
        const mpz_class unit=mpz_class(1)<<G,cells("1000000000000");
        mpz_class v=residue*cells;
        mpz_class digit=v>>G;
        mpz_fdiv_r_2exp(v.get_mpz_t(),v.get_mpz_t(),G);
        if(v<=4*cells || unit-v<=4*cells)continue;
        const auto a=digit.get_str();
        s.total=elapsed(start);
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
} // namespace theta_root
#ifndef THETA_ROOT_TEST
int main(int argc,char** argv) {
    using namespace theta_root;
    try {
        if(argc<2)throw std::invalid_argument("usage: extract_theta POSITION [--sparse] [--guard=G] [--timing]");
        U n=number(argv[1],1,500000000),guard=96;
        Metrics s;
        bool timing=false;
        for(int i=2;i<argc;++i) {
            std::string a=argv[i];
            if(a=="--timing")timing=true;
            else if(a=="--sparse")s.sparse=true;
            else if(a.rfind("--guard=",0)==0)guard=number(a.substr(8),8,4096);
            else throw std::invalid_argument("unknown option "+a);
        }
        flint_set_num_threads(1);
        std::cout<<window(n,guard,s)<<'\n';
        if(timing)std::cerr<<std::setprecision(10)
            <<"{\"engine\":\"theta-root\",\"certified\":true,\"N\":"<<n
            <<",\"threads\":1,\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
            <<",\"P\":"<<s.P<<",\"steps\":"<<s.steps<<",\"evaluations\":"<<s.evals
            <<",\"terms\":"<<s.terms<<",\"last_terms\":"<<s.last_terms
            <<",\"sparse\":"<<(s.sparse?"true":"false")<<",\"levels\":"<<s.levels<<",\"last_depth\":"<<s.last_depth
            <<",\"duplication\":"<<s.duplication<<",\"series\":"<<s.series<<",\"newton\":"<<s.newton
            <<",\"factors\":"<<s.factors<<",\"product\":"<<s.product
            <<",\"total\":"<<s.total<<"}\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
#endif
