// Only synthetic test numbers are multiplied in full. Check the discarded
// lower diagonals, including wraparound and maximal limb carries.
#include "../decimal_window_band.hpp"
#include <iostream>
#include <random>
#include <stdexcept>

int main() {
    using U=std::uint64_t;
    std::mt19937_64 rnd(1729);
    gmp_randclass gen(gmp_randinit_mt);
    gen.seed(171UL);
    U checks=0,carries=0,wraps=0;
    auto check=[&](const mpz_class& a,const mpz_class& b,U P,U G) {
        auto loop=[](std::size_t n,unsigned,auto task) {
            for(std::size_t i=n;i-->0;) task(i);
        };
        const auto actual=window_band::project(a,b,P,G,16,loop);
        const mpz_class modulus=mpz_class(1)<<G;
        const mpz_class expected=((a*b)>>P)%modulus;
        const mpz_class delta=(expected+modulus-actual)%modulus;
        if(actual<0 || actual>=modulus || delta>1) {
            throw std::runtime_error("projection exceeds carry bound");
        }
        if(delta==1) ++carries;
        if(expected<actual) ++wraps;
        ++checks;
    };
    for(U i=0;i<1500;++i) {
        const U n=1+rnd()%5000, m=1+rnd()%5000;
        const mpz_class a=gen.get_z_bits(n), b=gen.get_z_bits(m);
        check(a,b,rnd()%(n+m+200),1+rnd()%384);
    }
    for(unsigned n:{1u,63u,64u,65u,128u,129u,512u,4096u,10001u}) {
        const mpz_class a=(mpz_class(1)<<n)-1;
        for(unsigned g:{8u,32u,64u,95u,96u,97u,128u,192u,4096u}) {
            check(a,a,n,g);
            check(a,a,n+1,g);
            check(0,a,n,g);
        }
    }
    // The product of two all-one inputs ends in an extended zero run
    // above bit zero. The omitted carry into that run must wrap modulo 2^G.
    const U large=64*65540;
    const mpz_class large_a=(mpz_class(1)<<large)-1;
    check(large_a,large_a,large-256,96);
    check(large_a,gen.get_z_bits(large+128),large+32,96);
    if(!wraps || !carries) throw std::runtime_error("carry coverage missing");
    std::cout<<"PASS "<<checks<<" synthetic bands, "<<carries
             <<" carries, "<<wraps<<" wraparounds\n";
}
