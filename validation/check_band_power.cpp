// g++ -std=c++17 -O2 validation/check_band_power.cpp -lgmpxx -lgmp -o check_band_power
// The reference deliberately forms the full power. The producer does not.
#include "../decimal_band_power.hpp"
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

using Word=unsigned long;
static Word tests=0, blocks=0;

static void check(Word n,Word width) {
    band::Power5 power(n,width);
    mpz_class reference;
    mpz_ui_pow_ui(reference.get_mpz_t(),5,n);
    const Word count=(mpz_sizeinbase(reference.get_mpz_t(),2)-1)/width+1;
    auto fail=[&](const std::string& message) {
        throw std::runtime_error("5^"+std::to_string(n)+", B="+std::to_string(width)+": "+message);
    };
    if(power.count()!=count)fail("wrong size");
    if(power.digit(count)!=0 || power.digit(std::numeric_limits<Word>::max())!=0)
        fail("nonzero outside range");
    // Ask for the most significant chunk first. No sequential access assumed.
    for(Word h=count;h-->0;) {
        mpz_class expected=reference>>(h*width);
        mpz_fdiv_r_2exp(expected.get_mpz_t(),expected.get_mpz_t(),width);
        if(power.digit(h)!=expected)fail("wrong digit "+std::to_string(h));
        ++blocks;
    }
    ++tests;
}

int main() {
    try {
        band::Power5 invalid(1,0);
        throw std::runtime_error("accepted B=0");
    } catch(const std::invalid_argument&) {}
    for(Word width=1;width<=16;++width)
        for(Word n=0;n<=4*width;++n)check(n,width);
    for(Word width:{17,20,24,31,32,47,63,64,65,80,96,128,192,256,511,1024,4096})
        for(Word d=1;d<=12;++d) {
            const Word n=width*d*430677ULL/1000000;
            check(n,width);
            check(n+1,width);
        }
    for(Word n:{1000,10001,100000,1000000})
        check(n,3*n/8);
    std::cout<<tests<<" powers and "<<blocks<<" digits passed\n";
}
