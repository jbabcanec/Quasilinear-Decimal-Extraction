// Decimal window from two independently rounded factors. With --band,
// only the diagonals that can reach the requested position are evaluated.
// Uses the common integer operations and worker pool. No old CLI is called.
#include <array>
#include <future>
#include <numeric>
#include <flint/arb.h>
#include "decimal_window_band.hpp"
#define main three_term_reference_main
#include "decimal_extract_three_term.cpp"
#undef main

namespace hyperwin {
#include "decimal_window_split.hpp"
#include "decimal_window_edges.hpp"

struct Ball {
    arb_t v;
    Ball(){arb_init(v);}
    ~Ball(){arb_clear(v);}
    Ball(const Ball&)=delete;
    Ball& operator=(const Ball&)=delete;
    mpz_class nearest() const {
        // A midpoint rounded to nearest differs by at most 1 from the
        // exact target, including Arb's rigorous arithmetic enclosure.
        if(!arb_is_finite(v) || mag_cmp_2exp_si(arb_radref(v),-1)>0)
            throw std::runtime_error("auxiliary factor precision insufficient");
        fmpz_t f;
        fmpz_init(f);
        arf_get_fmpz(f,arb_midref(v),ARF_RND_NEAR);
        mpz_class result;
        fmpz_get_mpz(result.get_mpz_t(),f);
        fmpz_clear(f);
        return result;
    }
};
struct View {
    fmpz_t f;
    explicit View(const mpz_class& x){fmpz_init_set_readonly(f,x.get_mpz_t());}
    ~View(){fmpz_clear_readonly(f);}
    View(const View&)=delete;
    View& operator=(const View&)=delete;
};

static mpz_class shifted_root(u64 n,u64 P,u64 G) {
    Ball r;
    const auto fives=power(5,n);
    const View v(fives);
    arb_sqrt_ui(r.v,10005,P+16);
    arb_mul_fmpz(r.v,r.v,v.f,P+16);
    arb_mul_2exp_si(r.v,r.v,n+G);
    return r.nearest();
}
// One reciprocal-square-root correction applied after decimal scaling.
// m carries slightly over half the target precision. The discarded low
// part of A only enters multiplied by the small relative correction E.
static mpz_class corrected_root(u64 n,u64 P,u64 G) {
    constexpr unsigned long D=10005;
    const u64 m=(P+1)/2+32;
    if(m<n+G+8) return shifted_root(n,P,G);
    Ball approx;
    arb_rsqrt_ui(approx.v,D,m+16);
    arb_mul_2exp_si(approx.v,approx.v,m);
    auto r=approx.nearest();
    auto e=big_product(r,r);
    e*=D;
    mpz_neg(e.get_mpz_t(),e.get_mpz_t());
    e+=mpz_class(1)<<bitcount(2*m);
    auto a=big_product(power(5,n),r);
    a*=D;
    const u64 drop=bits(a)>m+24?bits(a)-m-24:0;
    if(drop>=2*m+1)throw std::logic_error("unexpected root scale");
    mpz_class hi=a>>bitcount(drop);
    auto correction=big_product(hi,e);
    a+=correction>>bitcount(2*m+1-drop);
    a+=mpz_class(1)<<bitcount(m-n-G-1);
    a>>=bitcount(m-n-G);
    return a;
}
static mpz_class inverse_sum(PQT z,u64 P) {
    // S_K = T/Q. Only the factor 426880/S_K is evaluated here.
    z.q*=426880UL;
    const View a(z.q),b(z.t);
    Ball v;
    arb_fmpz_div_fmpz(v.v,a.f,b.f,P+16);
    arb_mul_2exp_si(v.v,v.v,P);
    return v.nearest();
}

// Chop numerator A and denominator T to B=P+20 bits on T. Reuse
// r ~= 2^(B+m)/T both for the leading m bits of the quotient and
// for the correction from D = 2^m A - x T. See the band derivation.
static mpz_class half_ratio(PQT z,u64 P) {
    const u64 m=(P+1)/2+24;
    const u64 b=bits(z.t);
    if(b<P+32 || P<=m) return inverse_sum(std::move(z),P);
    const u64 s=b-P-20;
    z.t>>=bitcount(s);
    z.q*=426880UL;
    z.q>>=bitcount(s);
    const u64 B=b-s;
    Ball den,inv;
    {
        const View t(z.t);
        arb_set_round_fmpz(den.v,t.f,m+16);
        arb_ui_div(inv.v,1,den.v,m+16);
        arb_mul_2exp_si(inv.v,inv.v,B+m);
    }
    const auto r=inv.nearest();
    mpz_class a=z.q>>bitcount(B-m-8);
    auto x=big_product(a,r);
    x>>=bitcount(m+8);
    z.q<<=bitcount(m);
    z.q-=big_product(x,z.t);
    z.q>>=bitcount(B-m-8);
    auto u=big_product(z.q,r);
    u+=mpz_class(1)<<bitcount(3*m+7-P);
    u>>=bitcount(3*m+8-P);
    x<<=bitcount(P-m);
    x+=u;
    return x;
}

// For beta=2^h, ignore x1*y1 entirely. The three partial products
// are never assembled above beta^2, even temporarily.
static mpz_class low_product(mpz_class x,mpz_class y,u64 h,unsigned threads) {
    const mpz_class a=x>>bitcount(h),b=y>>bitcount(h);
    reduce(x,h); reduce(y,h);
    std::array<mpz_class,3> out;
    parallel_for(3,threads,[&](size_t i) {
        if(i==0) out[0]=big_product(x,y);
        else {
            out[i]=i==1 ? big_product(a,y):big_product(b,x);
            reduce(out[i],h);
        }
    });
    out[1]+=out[2];
    reduce(out[1],h);
    out[0]+=out[1]<<bitcount(h);
    reduce(out[0],2*h);
    return std::move(out[0]);
}

// Gauss-Legendre: pi = M^2 / T. Keep the two legs distinct.
// With c_j=(a_j-b_j)/2 one has c_0<1/4 and c_{j+1}<=c_j^2.
// After k iterations, c_k < 2^(-2^(k+1)), M in [b_k,a_k],
// 0<=T_k-T<=2^(k+1)*c_k^2. Rounding errors are tracked by Arb.
static std::pair<mpz_class,mpz_class> agm_factors(u64 n,u64 P,u64 G,
                                                 unsigned& steps) {
    Ball a,b,c,t,prod;
    const slong prec=static_cast<slong>(P+64+2*bits(P));
    arb_one(a.v);
    arb_rsqrt_ui(b.v,2,prec);
    arb_one(t.v);
    arb_mul_2exp_si(t.v,t.v,-2);
    u64 exponent=2;
    unsigned k=0;
    while(exponent<P+8) {
        arb_sub(c.v,a.v,b.v,prec);
        arb_mul_2exp_si(c.v,c.v,-1);
        arb_mul(prod.v,a.v,b.v,prec);
        arb_sub(a.v,a.v,c.v,prec);
        arb_sqrt(b.v,prod.v,prec);
        arb_sqr(c.v,c.v,prec);
        arb_mul_2exp_si(c.v,c.v,k);
        arb_sub(t.v,t.v,c.v,prec);
        ++k;
        exponent*=2;
    }
    steps=k;
    arb_sqr(a.v,a.v,prec);
    arb_add_error_2exp_si(a.v,2-static_cast<slong>(exponent));
    arb_add_error_2exp_si(t.v,k+1-2*static_cast<slong>(exponent));
    arb_mul_2exp_si(a.v,a.v,P);
    const auto fives=power(5,n);
    View five(fives);
    arb_set_fmpz(b.v,five.f);
    arb_div(b.v,b.v,t.v,prec);
    arb_mul_2exp_si(b.v,b.v,n+G);
    return {a.nearest(),b.nearest()};
}

struct Timing {
    unsigned steps=0;
    u64 guard=0,terms=0,precision=0,den_bits=0,passes=0;
    double tree=0,root=0,ratio=0,product=0,total=0;
};
static std::string extract_window(u64 N,unsigned threads,u64 first,bool agm,bool edges,bool band,Timing& stats) {
    auto start=Clock::now();
    flint_set_num_threads(static_cast<int>(threads));
    if(threads>1)workers().grow(threads);
    speed_mode=true;
    const u64 n=N-1;
    // 3.321929 is a strict upper bound on log2(10).
    const u64 size=(3321929*n+999999)/1000000;
    for(u64 G=first;G<=4096;G*=2) {
        const u64 h=((size+2*G+16+127)/128)*64;
        const u64 P=2*h-G;
        const u64 K=(P+64+46)/47;
        ++stats.passes;
        stats.terms=K;stats.guard=G;stats.precision=P;
        mpz_class x,y;
        auto t=Clock::now();
        if(agm) {
            stats.terms=0;
            auto f=agm_factors(n,P,G,stats.steps);
            x=std::move(f.first);
            y=std::move(f.second);
            stats.tree+=elapsed(t);
        } else {
            auto radical=[&] {
                const auto t=Clock::now();
                auto y=band?corrected_root(n,P,G):shifted_root(n,P,G);
                stats.root+=elapsed(t);
                return y;
            };
            std::future<mpz_class> future;
            if(threads>1) {
                future=std::async(std::launch::async,[&] {
                    const int prev=flint_set_num_workers(std::max(1u,threads/3)-1);
                    auto y=radical();
                    flint_reset_num_workers(prev);
                    flint_cleanup();
                    return y;
                });
            }
            t=Clock::now();
            auto z=edges?split_series_edges(K,threads):split_series(K,threads);
            stats.den_bits=bits(z.q);
            stats.tree+=elapsed(t);
            t=Clock::now();
            x=band?half_ratio(std::move(z),P):inverse_sum(std::move(z),P);
            stats.ratio+=elapsed(t);
            y=threads>1?future.get():radical();
        }
        t=Clock::now();
        mpz_class residue;
        if(band) {
            residue=window_band::project(x,y,P,G,threads,[](size_t count,unsigned nt,auto task) {
                parallel_for(count,nt,task);
            });
        }else {
            residue=low_product(std::move(x),std::move(y),h,threads);
            residue>>=bitcount(P);
        }
        stats.product+=elapsed(t);
        // For AGM both factor errors total < 2 scaled units (including
        // its tail). For Chudnovsky the two errors total < 1 and the
        // omitted series costs < 1. The final floor costs < 1. The circular margin handles wraparound.
        const mpz_class unit=mpz_class(1)<<bitcount(G);
        const auto cells=power(10,12);
        mpz_class shifted=residue*cells;
        mpz_class digit=shifted>>bitcount(G);
        reduce(shifted,G);
        // Discarding the lower diagonals in band mode adds <1 unit.
        const unsigned margin=band?4:3;
        if(shifted<=margin*cells || unit-shifted<=margin*cells)continue;
        const auto answer=digit.get_str();
        stats.total=elapsed(start);
        return std::string(12-answer.size(),'0')+answer;
    }
    throw std::runtime_error("decimal interval still straddles a boundary");
}
} // namespace hyperwin

int main(int argc,char** argv) {
    try {
        if(argc<2)throw std::invalid_argument("usage: extract_window POSITION [--agm|--edges] [--band] [--threads=T] [--guard=G] [--timing]");
        const u64 N=parse_cli_number(argv[1],1,500000000,"position outside range");
        bool timing=false,agm=false,edges=false,band=false;
        unsigned threads=16;
        u64 guard=96;
        for(int i=2;i<argc;++i) {
            const std::string arg=argv[i];
            if(arg=="--timing")timing=true;
            else if(arg=="--agm")agm=true;
            else if(arg=="--edges")edges=true;
            else if(arg=="--band")band=true;
            else if(arg.rfind("--threads=",0)==0)threads=parse_cli_number(arg.substr(10),1,64,"invalid thread count");
            else if(arg.rfind("--guard=",0)==0)guard=parse_cli_number(arg.substr(8),8,4096,"invalid guard precision");
            else throw std::invalid_argument("unknown argument "+arg);
        }
        if(agm && edges)throw std::invalid_argument("choose either --agm or --edges");
        hyperwin::Timing s;
        std::cout<<hyperwin::extract_window(N,threads,guard,agm,edges,band,s)<<'\n';
        if(timing) {
            std::cerr.precision(10);
            std::cerr<<"{\"engine\":\""<<(agm?"low-product-agm":edges?"low-product-edges":"low-product")<<"\",\"certified\":true,\"N\":"<<N<<",\"steps\":"<<s.steps
                <<",\"threads\":"<<threads<<",\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
                <<",\"band\":"<<(band?"true":"false")<<",\"K\":"<<s.terms<<",\"P\":"<<s.precision<<",\"den_bits\":"<<s.den_bits
                <<",\"tree\":"<<s.tree<<",\"root\":"<<s.root<<",\"ratio\":"<<s.ratio
                <<",\"product\":"<<s.product<<",\"total\":"<<s.total<<"}\n";
        }
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
