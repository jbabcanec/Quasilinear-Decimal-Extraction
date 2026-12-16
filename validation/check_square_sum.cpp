// Executable check of the integer subproblem in theta_root_2026-12-14.md.
// It uses a slow reference and a second, bounded-precision computation.
// Neither has a quasilinear bound for the complete sum.
#define SQUARE_SUM_TEST
#include "../decimal_extract_squares.cpp"
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>

static mpz_class power(const mpz_class& x,unsigned k) {
    mpz_class a;
    mpz_pow_ui(a.get_mpz_t(),x.get_mpz_t(),k);
    return a;
}

static void check(const mpz_class& u,unsigned s) {
    const mpz_class unit=mpz_class(1)<<s;
    if(u<0 || u>unit/16)throw std::invalid_argument("outside square-sum range");
    unsigned J=1;
    while(4*J*J<s+2)++J;
    mpz_class exact=0,small=0,t=u,step=u;
    const mpz_class z=(u*u)>>s;
    for(unsigned j=1;j<=J;++j) {
        const mpz_class a=power(u,j*j)>>(s*(j*j-1));
        if(a<t || a-t>2)throw std::runtime_error("power error");
        exact+=a;
        small+=t;
        step=(step*z)>>s;
        t=(t*step)>>s;
    }
    squares::Metrics stats;
    if(squares::cutoff(s)!=J || squares::square_sum(u,s,J,stats)!=small)
        throw std::runtime_error("implementation mismatch");
    if(small>exact || exact-small>2*J)
        throw std::runtime_error("summation error");
}
int main() {
    try {
        gmp_randclass gen(gmp_randinit_mt);gen.seed(123123UL);
        unsigned tested=0;
        for(unsigned s:{8,16,27,31,32,63,64,65,96,127,128,129,256,511,512,769}) {
            mpz_class u=mpz_class(1)<<(s-4);
            check(0,s);check(u,s);check(u-1,s);check(11*(u>>4),s);
            tested+=4;
            for(int j=0;j<12;++j) {check(gen.get_z_bits(s-4),s);++tested;}
        }
        unsigned windows=0;
        for(squares::U n:{1,2,31,32,33,128,1000,1234,4321}) {
            for(squares::U g:{8,48,96}) {
                squares::Metrics a;
                auto w=squares::window(n,g,a);
                if(w.size()!=12 || a.calls!=4*a.evals || (g==8 && a.passes<2) ||
                   (n==32 && (w!="028841971693" || (g==48 && a.passes!=2))))
                    throw std::runtime_error("window check");
                ++windows;
            }
        }
        std::cout<<"PASS "<<windows<<" window checks, "<<tested<<" integer square-sum cases\n";
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}
