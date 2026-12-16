#pragma once
// A short band of diagonals of an unsigned integer product. The caller
// supplies a parallel loop over independent jobs. Each digit is a GMP limb.
#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace window_band {
using Word=std::uint64_t;
using Wide=unsigned __int128;
static_assert(GMP_NUMB_BITS==64,"this product band requires 64-bit GMP digits");

struct Partial {
    Wide low=0,high=0;
};

// Return a G-bit approximation of floor(x*y/2^P) mod 2^G. The
// omitted lower diagonals have positive total strictly below 2^P.
// Thus this differs from the exact floor by at most one, circularly.
template<class Loop>
mpz_class project(const mpz_class& x,const mpz_class& y,Word P,Word G,
                  unsigned threads,Loop loop) {
    if(x<0 || y<0 || !threads || !G)
        throw std::invalid_argument("invalid unsigned projection");
    const Word nx=mpz_size(x.get_mpz_t()),ny=mpz_size(y.get_mpz_t());
    const Word length=std::min(nx,ny);
    if(!length) return 0;
    const Word b=64-__builtin_clzll(length);
    const Word first=P>=64+b ? (P-64-b)/64 : 0;
    const Word end=std::min(nx+ny-1,(P+G+63)/64);
    if(first>=end) return 0;
    const Word count=end-first;
    const Word slices=std::min<Word>(threads,1+length/65536);
    const auto u=mpz_limbs_read(x.get_mpz_t());
    const auto v=mpz_limbs_read(y.get_mpz_t());
    std::vector<Partial> results(slices*count);
    auto task=[&](std::size_t id) {
        const Word k=first+id%count,part=id/count;
        const Word start=k>=ny?k+1-ny:0;
        const Word stop=std::min(nx,k+1);
        const Word lo=start+(stop-start)*part/slices;
        const Word hi=start+(stop-start)*(part+1)/slices;
        // Two 128-bit sums avoid a carry chain in the inner loop.
        // Each holds fewer than 2^64 unsigned 64-bit addends.
        Wide low=0,high=0;
        for(Word i=lo;i<hi;++i) {
            const Wide z=static_cast<Wide>(u[i])*v[k-i];
            low+=static_cast<Word>(z);
            high+=z>>64;
        }
        results[id]={low,high};
    };
    if(length<65536 || threads==1) {
        for(std::size_t i=0;i<results.size();++i)task(i);
    }else loop(results.size(),threads,task);

    mpz_class band,term;
    for(Word j=count;j-->0;) {
        Wide low=0,high=0;
        for(Word r=0;r<slices;++r) {
            low+=results[r*count+j].low;
            high+=results[r*count+j].high;
        }
        high+=low>>64;
        const Word limbs[]={static_cast<Word>(low),static_cast<Word>(high),static_cast<Word>(high>>64)};
        mpz_import(term.get_mpz_t(),3,-1,sizeof(Word),0,0,limbs);
        band<<=64;
        band+=term;
    }
    mpz_fdiv_q_2exp(band.get_mpz_t(),band.get_mpz_t(),static_cast<mp_bitcnt_t>(P-64*first));
    mpz_fdiv_r_2exp(band.get_mpz_t(),band.get_mpz_t(),static_cast<mp_bitcnt_t>(G));
    return band;
}
} // namespace window_band
