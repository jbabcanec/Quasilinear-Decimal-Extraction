// Link with decimal_delta_chain.c and the active Delta FFT adapter.
#include <gmpxx.h>
#include <flint/flint.h>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <random>
extern "C" {
void cpu_fft_init(void);
int delta_chain(mp_ptr,mp_limb_t,mp_ptr,mp_limb_t,mp_limb_t);
}

using Limb=mp_limb_t;
static std::mt19937_64 rng(5294617);
static int cases=0;
static void check(size_t fn,size_t rn,size_t w,unsigned pattern,bool valid=true) {
    const Limb mark=~Limb(0);
    std::vector<Limb> f(fn+rn+2,mark),r(rn+1,mark),expected(fn+rn);
    auto sample=[&](size_t j)->Limb {
        if(pattern==0) return rng();
        if(pattern==1) return mark;
        if(pattern==2) return j%11 ? 0 : rng();
        return 0;
    };
    for(size_t j=0;j<fn;++j) f[j]=sample(j);
    for(size_t j=0;j<rn;++j) r[j]=sample(j);
    if(pattern==3) f[fn-1]=r[rn-1]=1;
    const auto f0=f,r0=r;
    const int success=delta_chain(f.data(),fn,r.data(),rn,w);
    if(!valid) {
        if(success || f0!=f || r0!=r) throw std::runtime_error("modified on fallback");
    } else {
        if(!success) throw std::runtime_error("unexpected fallback");
        if(fn>=rn) mpn_mul(expected.data(),f0.data(),fn,r0.data(),rn);
        else mpn_mul(expected.data(),r0.data(),rn,f0.data(),fn);
        if(!std::equal(expected.begin(),expected.end(),f.begin()) ||
           f[fn+rn]!=0 || f.back()!=mark || r.back()!=mark)
            throw std::runtime_error("product mismatch or guard overwritten");
    }
    ++cases;
}
int main(){
    cpu_fft_init();
    check(1024,8191,700,0,false);
    check(1024,8192,511,0,false);
    check(1025,8192,512,0,false);
    for(int nt:{1,2,3,4}) {
        flint_set_num_threads(nt);
        for(unsigned k=0;k<4;++k){
            check(512,8192,512,k);
            check(4099,8192,750,k);
            check(17001,8192,5667,k);
            check(18247,8390,9140,k);
            check(20999,8319,22000,k);
        }
    }
    flint_set_num_threads(2);
    check(163457,85411,60000,0);
    std::cout<<cases<<" exact chain cases passed\n";
}
