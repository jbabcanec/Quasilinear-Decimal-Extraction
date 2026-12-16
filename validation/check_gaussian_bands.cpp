// Test only. MPFR forms a certified reference prefix in this process.
#define BAND_TEST
#include "../decimal_extract_band.cpp"
#include <mpfr.h>
#include <random>
#include <sstream>

using namespace band;

static std::string reference(Index n) {
    const mpfr_prec_t bits=4*n+128;
    mpfr_t x;
    mpfr_init2(x,bits);
    mpz_class p,y[2];
    mpz_ui_pow_ui(p.get_mpz_t(),10,n);
    for(int i=0;i<2;i++) {
        const auto mode=i?MPFR_RNDU:MPFR_RNDD;
        mpfr_const_pi(x,mode);
        mpfr_mul_z(x,x,p.get_mpz_t(),mode);
        mpfr_get_z(y[i].get_mpz_t(),x,MPFR_RNDD);
    }
    mpfr_clear(x);
    if(y[0]!=y[1]) throw std::runtime_error("reference interval is ambiguous");
    return y[0].get_str().substr(1);
}

static void require(bool v,const std::string& err) {
    if(!v) throw std::runtime_error(err);
}
int main() {
    std::mt19937 rng(0x9a0d);
    Index windows=0,retries=0,positive=0,negative=0,restores=0,projections=0,shared=0;
    const std::string ref=reference(100200);
    auto verify=[&](Index pos,Index width,Index guard) {
        Stats stats;
        const auto got=extract(pos,width,guard,stats);
        require(got==ref.substr(pos-1,width),"window N="+std::to_string(pos));
        ++windows;
        shared+=stats.shared_bands>0;
        retries+=stats.passes>1;
        if(stats.magnifications) {
            if(ref[pos-1+width]<'5') ++positive;
            else ++negative;
        }
    };
    for(Index pos=1;pos<=512;pos++) verify(pos,12,10);
    for(Index pos=1;pos<=48;pos++) verify(pos,1+rng()%150,4);
    for(Index pos: {1,2,11,163,245,1024,2047,2048,2049,4084,8181,10000,16991,30001,100000})
        for(Index guard: {13,96}) verify(pos,12,guard);
    for(Index i=0;i<100;i++) verify(1+rng()%2300,1+rng()%55,8+rng()%150);
    verify(1,1000,96);
    for(const std::string target:{"000","999"}) {
        const auto off=ref.find(target,4000);
        require(off!=std::string::npos,"missing boundary test");
        verify(static_cast<Index>(off)-11,12,13);
    }
#ifdef GAUSSIAN_SHARED
    require(shared>0,"no shared bands exercised");
#endif
    require(positive&&negative,"both magnification directions required");
    for(Index s=8;s<=192;s+=8) for(Index q=2;q<=22;q++) {
        const Index A=q*s,r=4*up(s/2,4*(length(A/s)-1));
        Index shared=0;
        const auto x=restore(residue(A,s),euler(A,s,1,r,1,shared)[0],s);
        const auto y=short_block(A,s);
        require(x.num*y.den==x.den*y.num,"integer reconstruction");
        ++restores;
    }
    for(Index b:{32,128,384,1024}) for(Index count=1;count<=9;count++) {
        const Index n=std::max(1UL,b*count*42/100);
        const RadixPower p(n,b);
        mpz_class power;
        mpz_ui_pow_ui(power.get_mpz_t(),5,n);
        for(Signed k: {-9,-3,-2,-1,0,1,5}) for(Signed delta: {-1,0,1}) {
            const Signed offset=k*Signed(b)+delta;
            const mpz_class M=(mpz_class(1)<<132)*1000;
            const Fraction f{mpz_class((long)(rng()%20001)-10000L)<<(b/2),1UL+rng()%100000};
            Index err=0;
            const mpz_class x=project(f,p,b,offset,M,err);
            mpz_class num=-f.num*power,d=f.den;
            if(offset>=0) num<<=offset;
            else d<<=-offset;
            const mpz_class gap=mod(num-x*d,M*d);
            require(gap<err*d,"negative or positive projection");
            ++projections;
        }
    }
    // Force the general power branch inside complete passes. The normal
    // finite schedule uses overlapping half-power coefficients instead.
    Index wide_cases=0;
    for(Index n:{4000,6011,8003,10007}) for(Index b:{2048,1536}) {
        Plan t(n);
        t.b=b;
        t.group=std::max<Index>(1,up(t.b,t.s*t.H));
        RadixPower p(n,b);
        require(p.count()>4,"test did not select the general power algorithm");
        Stats stats;
        Large error=0;
        const mpz_class C=mpz_class(1)<<96;
        mpz_class M=C*mpz_class("1000000000000");
#ifdef GAUSSIAN_SHARED
        const mpz_class got=shared_measure(t,p,0,96,12,M,error,stats);
        require(stats.shared_bands>0,"no general power groups");
#else
        const mpz_class got=measure(t,p,0,96,12,M,error,stats);
#endif
        const mpz_class r=mod(got,C);
        require(error<1000000 && r>1000000 && C-r>1000000,"ambiguous general power test");
        require((got>>96)==mpz_class(ref.substr(n-12,12),10),"general power window mismatch");
        ++wide_cases;
    }
    std::cout<<windows<<" certified MPFR windows ("<<shared<<" grouped), "<<retries<<" retries, "
             <<positive<<" positive and "<<negative<<" negative boundary cases, "
             <<restores<<" integer recoveries, "<<projections<<" projections, "
             <<wide_cases<<" general power windows passed\n";
}
