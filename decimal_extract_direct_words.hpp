#pragma once
// 32-bit Montgomery arithmetic for an odd modulus below 2^31.
struct Montgomery32 {
    std::uint32_t modulus,negative_inverse,one;
    explicit Montgomery32(std::uint32_t m):modulus(m) {
        std::uint32_t inverse=m;                 // correct to 3 bits for odd m
        for(int i=0;i<4;++i) inverse*=2-m*inverse;
        negative_inverse=0u-inverse;
        one=static_cast<std::uint32_t>((1ULL<<32)%m);
    }
    // For T < modulus*2^32: T/2^32 modulo the modulus.
    std::uint32_t reduce(u64 T) const {
        const std::uint32_t quotient=static_cast<std::uint32_t>(T)*negative_inverse;
        const u64 t=(T+static_cast<u64>(quotient)*modulus)>>32;
        return static_cast<std::uint32_t>(t>=modulus ? t-modulus : t);
    }
    std::uint32_t multiply(std::uint32_t x,std::uint32_t y) const { return reduce(static_cast<u64>(x)*y); }
    std::uint32_t twice(std::uint32_t x) const {
        const u64 t=2ULL*x;
        return static_cast<std::uint32_t>(t>=modulus ? t-modulus : t);
    }
    std::uint32_t add(std::uint32_t x,std::uint32_t y) const {
        const u64 t=static_cast<u64>(x)+y;
        return static_cast<std::uint32_t>(t>=modulus ? t-modulus : t);
    }
};
// 2^x * 5^y modulo an odd u with 3 <= u < 2^31.
static u64 two_five_residue(u64 x,u64 y,std::uint32_t u) {
    const Montgomery32 M(u);
    const std::uint32_t five=M.add(M.twice(M.twice(M.one)),M.one);
    std::uint32_t z=M.one;
    const u64 mask=x|y;
    if(mask) for(int bit=63-__builtin_clzll(mask);bit>=0;--bit) {
        z=M.multiply(z,z);
        if((x>>bit)&1) z=M.twice(z);
        if((y>>bit)&1) z=M.multiply(z,five);
    }
    return M.reduce(z);
}
// Sum of floor(residue * 2^(64 limbs) / u) with signs, in fixed-width limbs.
class WordAccumulator {
    unsigned limbs;
    std::vector<u64> positive,negative;
    static void add_limbs(std::vector<u64>& target,const u64* digit,unsigned count) {
        u128 carry=0;
        for(unsigned i=0;i<count;++i) {
            carry+=static_cast<u128>(target[i])+digit[i];
            target[i]=static_cast<u64>(carry); carry>>=64;
        }
        target[count]+=static_cast<u64>(carry);
    }
public:
    static constexpr unsigned maximum_limbs=16;
    explicit WordAccumulator(unsigned count):limbs(count),positive(count+1,0),negative(count+1,0) {}
    void add(u64 residue,std::uint32_t u,bool minus) {
        u64 digit[maximum_limbs];
        u64 remainder=residue;                    // residue < u < 2^32
        for(unsigned i=limbs;i-- >0;) {
            u64 current=remainder<<32;
            const u64 high=current/u; remainder=current%u;
            current=remainder<<32;
            const u64 low=current/u; remainder=current%u;
            digit[i]=(high<<32)|low;
        }
        add_limbs(minus ? negative : positive,digit,limbs);
    }
    // Adds value*2^shift, shift < 64*limbs.
    void add_scaled(u64 value,unsigned shift,bool minus) {
        auto& target=minus ? negative : positive;
        u128 carry=static_cast<u128>(value)<<(shift%64);
        for(unsigned i=shift/64;i<=limbs && carry;++i) {
            carry+=target[i];
            target[i]=static_cast<u64>(carry); carry>>=64;
        }
    }
    // Exact sum of two accumulators. The top limb holds the carries of fewer
    // than 2^64 terms, so it cannot overflow.
    void absorb(const WordAccumulator& other) {
        add_limbs(positive,other.positive.data(),limbs); positive[limbs]+=other.positive[limbs];
        add_limbs(negative,other.negative.data(),limbs); negative[limbs]+=other.negative[limbs];
    }
    // floor((positive-negative) / 2^(64 limbs - G))
    mpz_class total(u64 G) const {
        mpz_class a,b;
        mpz_import(a.get_mpz_t(),positive.size(),-1,sizeof(u64),0,0,positive.data());
        mpz_import(b.get_mpz_t(),negative.size(),-1,sizeof(u64),0,0,negative.data());
        a-=b;
        mpz_fdiv_q_2exp(a.get_mpz_t(),a.get_mpz_t(),bitcount(64ULL*limbs-G));
        return a;
    }
};
static bool vector_words=true;
#if defined(__AVX2__)
// Vector form of two_five_residue followed by WordAccumulator::add: 32 terms
// at a time, one term in each 64-bit element, for odd moduli 3 <= u < 2^31.
// The residues are exact, and the quotient floor(residue*2^(64 limbs)/u) is
// developed in digits of at most 21 bits whose sums over the terms are kept
// per digit position. flush() adds those sums at their weights, so the
// totals equal those of the scalar path bit for bit.
class WordBatch {
public:
    static constexpr unsigned vectors=8,lanes=4*vectors,digit_bits=21;
    static constexpr unsigned maximum_digits=(64*WordAccumulator::maximum_limbs+digit_bits-1)/digit_bits;
    explicit WordBatch(unsigned limb_count):limbs(limb_count),digits((64*limb_count+digit_bits-1)/digit_bits) {
        clear();
    }
    // Adds (2^two[i] 5^five[i] mod modulus[i]) / modulus[i] with sign minus[i].
    void add(const std::uint32_t* modulus,const std::uint32_t* two,const std::uint32_t* five,const std::uint32_t* minus) {
        const __m256i zero=_mm256_setzero_si256(),unit=_mm256_set1_epi64x(1);
        __m256i m[vectors],remainder[vectors],negative_lane[vectors];
        std::uint32_t exponent_bits=0;
        [[maybe_unused]] std::uint32_t mask=0;
        for(unsigned i=0;i<lanes;++i) {
            exponent_bits|=two[i]|five[i];
            mask|=modulus[i];
        }
        for(unsigned v=0;v<vectors;++v) m[v]=widen(modulus+4*v);
#if defined(__FMA__)
        if(!classic && mask<(1u<<25) && _MM_GET_ROUNDING_MODE()==_MM_ROUND_NEAREST) {
            small_residues(m,two,five,remainder,exponent_bits ? 63-__builtin_clzll(exponent_bits) : -1);
        } else
#endif
        {
            __m256i ninv[vectors],one[vectors],five_m[vectors],z[vectors],e2[vectors],e5[vectors];
            for(unsigned v=0;v<vectors;++v) {
                e2[v]=widen(two+4*v);
                e5[v]=widen(five+4*v);
                // -1/m modulo 2^32 by Newton's iteration, as in Montgomery32.
                const __m256i two32=_mm256_set1_epi64x(2);
                __m256i inverse=m[v];
                for(int i=0;i<4;++i)
                    inverse=_mm256_mullo_epi32(inverse,_mm256_sub_epi32(two32,_mm256_mullo_epi32(m[v],inverse)));
                ninv[v]=_mm256_sub_epi32(zero,inverse);
                // 2^32 mod m. The rounded double quotient is floor or floor+1.
                const __m256i q=_mm256_cvtepu32_epi64(_mm256_cvttpd_epi32(
                    _mm256_div_pd(_mm256_set1_pd(4294967296.0),real(m[v]))));
                __m256i r=_mm256_sub_epi64(_mm256_set1_epi64x(1LL<<32),_mm256_mul_epu32(q,m[v]));
                r=_mm256_add_epi64(r,_mm256_and_si256(_mm256_cmpgt_epi64(zero,r),m[v]));
                r=_mm256_sub_epi64(r,_mm256_andnot_si256(_mm256_cmpgt_epi64(m[v],r),m[v]));
                one[v]=r;
                const __m256i doubled=add_mod(r,r,m[v]),four=add_mod(doubled,doubled,m[v]);
                five_m[v]=add_mod(four,r,m[v]);
                z[v]=r;
            }
            if(exponent_bits) for(int bit=63-__builtin_clzll(exponent_bits);bit>=0;--bit) {
                const __m256i select=_mm256_set1_epi64x(static_cast<long long>(1ULL<<bit));
                for(unsigned v=0;v<vectors;++v) {
                    __m256i x=multiply(z[v],z[v],m[v],ninv[v]);
                    const __m256i has2=_mm256_cmpeq_epi64(_mm256_and_si256(e2[v],select),select);
                    x=_mm256_blendv_epi8(x,add_mod(x,x,m[v]),has2);
                    const __m256i has5=_mm256_cmpeq_epi64(_mm256_and_si256(e5[v],select),select);
                    z[v]=multiply(x,_mm256_blendv_epi8(one[v],five_m[v],has5),m[v],ninv[v]);
                }
            }
            for(unsigned v=0;v<vectors;++v)
                remainder[v]=multiply(z[v],unit,m[v],ninv[v]);
        }
        __m256d divisor[vectors];
        for(unsigned v=0;v<vectors;++v) {
            divisor[v]=real(m[v]);
            negative_lane[v]=_mm256_cmpgt_epi64(widen(minus+4*v),zero);
        }
        unsigned consumed=0;
        for(unsigned d=0;d<digits;++d) {
            const unsigned step=std::min(digit_bits,64*limbs-consumed);
            consumed+=step;
            const __m128i count=_mm_cvtsi32_si128(static_cast<int>(step));
            for(unsigned v=0;v<vectors;++v) {
                // current < 2^31 * 2^21, exact as a double.
                const __m256i current=_mm256_sll_epi64(remainder[v],count);
                __m256i q=_mm256_cvtepu32_epi64(_mm256_cvttpd_epi32(_mm256_div_pd(real(current),divisor[v])));
                __m256i r=_mm256_sub_epi64(current,_mm256_mul_epu32(q,m[v]));
                const __m256i low=_mm256_cmpgt_epi64(zero,r);     // quotient one too large
                r=_mm256_add_epi64(r,_mm256_and_si256(low,m[v]));
                q=_mm256_add_epi64(q,low);
                const __m256i below=_mm256_cmpgt_epi64(m[v],r);   // false only if r >= m
                r=_mm256_sub_epi64(r,_mm256_andnot_si256(below,m[v]));
                q=_mm256_add_epi64(q,_mm256_andnot_si256(below,unit));
                remainder[v]=r;
                positive[d]=_mm256_add_epi64(positive[d],_mm256_andnot_si256(negative_lane[v],q));
                negative[d]=_mm256_add_epi64(negative[d],_mm256_and_si256(negative_lane[v],q));
            }
        }
    }
    // Each digit sum is below 2^21 times the number of terms added.
    void flush(WordAccumulator& target) {
        unsigned consumed=0;
        for(unsigned d=0;d<digits;++d) {
            consumed+=std::min(digit_bits,64*limbs-consumed);
            const unsigned shift=64*limbs-consumed;
            target.add_scaled(horizontal(positive[d]),shift,false);
            target.add_scaled(horizontal(negative[d]),shift,true);
        }
        clear();
    }
private:
    unsigned limbs,digits;
#if defined(__FMA__)
    // With m < 2^25 and |z| <= m/2+1, v = z*z*factor < 2^52
    // is exact. Under binary64 round-to-nearest the two roundings
    // in v*(1/m) add less than (2^-52 + 2^-106)*v/m < 1/m
    // in absolute error (v <= 10*(2^24+1)^2). Rounding to the
    // nearest integer then leaves |v-q*m| < m/2+1. FMA computes
    // that integer exactly. The next step preserves the bound.
    // The factor is 1 or 5 with its binary exponent raised by bit x.
    static void small_residues(const __m256i* moduli,const std::uint32_t* two,
                               const std::uint32_t* five, __m256i* residue, int top) {
        const auto one=_mm256_set1_pd(1.0),f=_mm256_set1_pd(5.0);
        const auto unit=_mm256_set1_epi64x(1LL<<52);
        static_assert(vectors%4==0);
        for(unsigned i=0;i<vectors;i+=4) {
            __m256d m[4],inv[4],z[4];
            __m256i x[4],y[4];
            for(unsigned j=0;j<4;++j) {
                m[j]=real(moduli[i+j]);
                inv[j]=_mm256_div_pd(one,m[j]);
                z[j]=one;
                x[j]=widen(two+4*(i+j));
                y[j]=widen(five+4*(i+j));
            }
            for(int bit=top;bit>=0;--bit) {
                for(unsigned j=0;j<4;++j) {
                    auto dy=_mm256_sll_epi64(y[j],_mm_cvtsi32_si128(63-bit));
                    auto dx=_mm256_sll_epi64(x[j],_mm_cvtsi32_si128(52-bit));
                    auto factor=_mm256_castsi256_pd(_mm256_add_epi64(_mm256_and_si256(dx,unit),
                               _mm256_castpd_si256(_mm256_blendv_pd(one,f,_mm256_castsi256_pd(dy)))));
                    auto v=_mm256_mul_pd(_mm256_mul_pd(z[j],z[j]),factor);
                    auto q=_mm256_round_pd(_mm256_mul_pd(v,inv[j]),_MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);
                    z[j]=_mm256_fnmadd_pd(q,m[j],v);
                }
            }
            for(unsigned j=0;j<4;++j) {
                auto r=_mm256_blendv_pd(z[j],_mm256_add_pd(z[j],m[j]),z[j]);
                residue[i+j]=_mm256_cvtepu32_epi64(_mm256_cvttpd_epi32(r));
            }
        }
    }
#endif

    __m256i positive[maximum_digits],negative[maximum_digits];
    void clear() {
        for(unsigned i=0;i<maximum_digits;++i) positive[i]=negative[i]=_mm256_setzero_si256();
    }
    static __m256i widen(const std::uint32_t* p) {
        return _mm256_cvtepu32_epi64(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p)));
    }
    static u64 horizontal(__m256i x) {
        alignas(32) u64 lane[4];
        _mm256_store_si256(reinterpret_cast<__m256i*>(lane),x);
        return lane[0]+lane[1]+lane[2]+lane[3];
    }
    // Exact conversion of 0 <= x < 2^52.
    static __m256d real(__m256i x) {
        const __m256i magic=_mm256_set1_epi64x(0x4330000000000000LL);
        return _mm256_sub_pd(_mm256_castsi256_pd(_mm256_or_si256(x,magic)),_mm256_castsi256_pd(magic));
    }
    // Montgomery product of x,y < m < 2^31: T+q*m < 2^64 and the result is below 2m.
    static __m256i multiply(__m256i x,__m256i y,__m256i m,__m256i ninv) {
        const __m256i T=_mm256_mul_epu32(x,y);
        const __m256i q=_mm256_mul_epu32(T,ninv);
        const __m256i t=_mm256_srli_epi64(_mm256_add_epi64(T,_mm256_mul_epu32(q,m)),32);
        return _mm256_min_epu32(t,_mm256_sub_epi32(t,m));
    }
    static __m256i add_mod(__m256i x,__m256i y,__m256i m) {
        const __m256i s=_mm256_add_epi32(x,y);
        return _mm256_min_epu32(s,_mm256_sub_epi32(s,m));
    }
};
#endif
