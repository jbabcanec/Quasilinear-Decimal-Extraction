#pragma once
// Include in namespace halves after decimal_window_edges.hpp.
#if GMP_NUMB_BITS == 64
namespace prime_products {
using Factor=std::uint32_t;
static constexpr std::size_t width=16;

// Two unsigned 32-bit factors always fit in one limb. Unroll the common
// full leaf so the compiler can keep the running product in registers.
static inline mp_limb_t pair(const Factor* f) {
    return static_cast<mp_limb_t>(f[0])*f[1];
}
template<unsigned N>
static inline void append(mp_ptr z,const Factor* f) {
    const auto a=pair(f+2*N);
    mp_limb_t carry=0;
    for(unsigned i=0;i<N;++i) {
        const u128 t=static_cast<u128>(z[i])*a+carry;
        z[i]=static_cast<mp_limb_t>(t);
        carry=static_cast<mp_limb_t>(t>>64);
    }
    z[N]=carry;
    if constexpr(2*(N+1)<width) append<N+1>(z,f);
}

// Each range uses ceil(n/2) limbs in either buffer. Alternating buffers
// makes every multiplication nonoverlapping, with just two allocations
// for the entire tree. Only its rightmost leaf can be short.
static mp_size_t build(mp_ptr out,mp_ptr tmp,const Factor* f,std::size_t n) {
    if(n<=width) {
        const mp_size_t count=static_cast<mp_size_t>((n+1)/2);
        if(n==width) {
            out[0]=pair(f);
            append<1>(out,f);
        } else {
            out[0]=n&1 ? *f : pair(f);
            const auto* p=f+(n&1 ? 1 : 2);
            for(mp_size_t j=1;j<count;++j,p+=2)
                out[j]=mpn_mul_1(out,out,j,pair(p));
        }
        mp_size_t used=count;
        while(used && out[used-1]==0) --used;
        return used;
    }
    // Round the midpoint to a full leaf. Both child capacities sum
    // exactly to the parent capacity because the split is even.
    const auto mid=((n+width)/(2*width))*width;
    const auto off=mid/2;
    const auto left=build(tmp,out,f,mid);
    const auto right=build(tmp+off,out+off,f+mid,n-mid);
    if(!left || !right) return 0;
    mp_srcptr x=tmp,y=tmp+off;
    if(left<right) std::swap(x,y);
    const auto a=std::max(left,right),b=std::min(left,right);
#ifdef USE_FLINT
    if(b>=512)cpu_fft_product(out,x,a,y,b);
    else if(b>=256 || a<=16)
        flint_mpn_mul(out,x,a,y,b);
    else
#endif
        mpn_mul(out,x,a,y,b);
    return left+right-(out[left+right-1]==0);
}
} // namespace prime_products
#endif

static mpz_class prime_product(const std::vector<std::uint32_t>& factors) {
#if GMP_NUMB_BITS == 64
    if(factors.empty()) return 1;
    const auto cap=static_cast<mp_size_t>((factors.size()+1)/2);
    mpz_class result,scratch;
    auto out=mpz_limbs_write(result.get_mpz_t(),cap);
    auto tmp=mpz_limbs_write(scratch.get_mpz_t(),cap);
    const auto size=prime_products::build(out,tmp,factors.data(),factors.size());
    mpz_limbs_finish(scratch.get_mpz_t(),0);
    mpz_limbs_finish(result.get_mpz_t(),size);
    return result;
#else
    return denominator_product(factors);
#endif
}
