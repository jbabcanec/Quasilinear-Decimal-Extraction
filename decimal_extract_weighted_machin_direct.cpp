// Certified decimal windows from Machin's identity with weighted CRT blocks.
// Direct-finish variant of decimal_extract_weighted_machin.cpp (December 2026).
//
// The exact rational S assembled from the last R terms of a series is reduced
// once: frac(Y*S/p^m) = ((Y*n) mod (d*p^(m-shift))) / (d*p^(m-shift)).
// That reduction yields both the p-adic part and the parts with denominators
// 2k+1, so those terms need neither a p-adic inverse nor word residues. Word
// residues remain only for the terms the core does not cover.
//
// The fraction is additive over disjoint index ranges. --finish-nodes=K stops
// the assembly when K subtrees remain and finishes each separately, which
// removes the largest sequential multiplications. --threads=T runs blocks,
// merges of one level, subtree finishes and word ranges on T workers.
//
// --legacy runs the original p-adic finish for comparison. The certificate
// (integer interval test on the accumulated floors) is unchanged.
//
// The assembly is the exact LCM tree of the original engine. The serial
// default path streams blocks through a binary counter of pending nodes;
// with --threads or --finish-nodes all blocks are held at once.
// Default block lengths are capped at measured targets (2^16 terms for p=5,
// 2^14 for p=239, and twice those with FLINT). The cap is a tuning choice
// outside the schedule of
// validation/weighted_machin_lcm_derivation_2026-10-24.md, and no cost or
// storage bound has been derived for this variant. --block=N, --blocks=N,
// --blocks5=N and --blocks239=N override the default.
// Successful outputs have integer interval certificates.
//
// Three changes of 1 December 2026 leave every computed value unchanged:
//  * When the compiler targets AVX2, the word residues of the 5 series are
//    computed 32 at a time (class WordBatch). Its accumulator totals equal
//    the scalar ones bit for bit; --selftest compares the two, and
//    --scalar-words selects the scalar code.
//  * GMP allocations of at most 1024 bytes come from per-thread free lists
//    (namespace limb_pool); -DNO_LIMB_POOL restores malloc.
//  * With FLINT and several threads, the second series starts once the
//    first has built its blocks; --series-in-turn restores strict succession.
// Build: g++ -O3 -march=native -std=c++17 -pthread decimal_extract_weighted_machin_direct.cpp -lgmpxx -lgmp -o extract_weighted_machin_direct.exe
// With FLINT 3 (faster multiplication and division, threaded inside large products):
//        g++ -O3 -march=native -std=c++17 -pthread -DUSE_FLINT decimal_extract_weighted_machin_direct.cpp -lflint -lgmpxx -lgmp -o extract_weighted_machin_direct_flint.exe
#include <gmpxx.h>
#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/mpn_extras.h>
#include <flint/fmpz.h>
#endif
#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#if defined(__AVX2__)
#include <immintrin.h>
#endif
#include <cstdlib>
#include <cstring>

#ifndef NO_LIMB_POOL
// Small GMP allocations (up to 1024 bytes) come from per-thread free lists
// by size class; larger ones go to malloc. GMP passes the old size to its
// free and realloc hooks, so a block returns to the list of whichever thread
// frees it. Chunks are never returned to the system. The installer is the
// first static object of this file, so no GMP memory predates it.
namespace limb_pool {
static constexpr std::size_t quantum=16,largest=1024,classes=largest/quantum+1;
struct Local { void* head[classes]; char* cursor; char* end; };
static thread_local Local local{};
static inline std::size_t class_of(std::size_t n) { return n ? (n+quantum-1)/quantum : 1; }
static void* take(std::size_t n) {
    if(n>largest) { void* p=std::malloc(n); if(!p) std::abort(); return p; }
    const std::size_t c=class_of(n);
    Local& l=local;
    if(void* p=l.head[c]) { l.head[c]=*static_cast<void**>(p); return p; }
    const std::size_t size=c*quantum;
    if(static_cast<std::size_t>(l.end-l.cursor)<size) {
        const std::size_t chunk=std::size_t(1)<<20;
        l.cursor=static_cast<char*>(std::malloc(chunk));
        if(!l.cursor) std::abort();
        l.end=l.cursor+chunk;
    }
    void* p=l.cursor; l.cursor+=size; return p;
}
static void give(void* p,std::size_t n) {
    if(n>largest) { std::free(p); return; }
    const std::size_t c=class_of(n);
    *static_cast<void**>(p)=local.head[c]; local.head[c]=p;
}
static void* resize(void* p,std::size_t before,std::size_t after) {
    if(before<=largest && after<=largest && class_of(before)==class_of(after)) return p;
    if(before>largest && after>largest) { void* q=std::realloc(p,after); if(!q) std::abort(); return q; }
    void* q=take(after);
    std::memcpy(q,p,before<after ? before : after);
    give(p,before);
    return q;
}
struct Install { Install() { mp_set_memory_functions(take,resize,give); } };
static Install install;
}
#endif

using u64 = std::uint64_t;
using i64 = std::int64_t;
using u128 = unsigned __int128;
using Clock = std::chrono::steady_clock;
static double elapsed(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now()-t).count();
}
static mpz_class integer(u64 x) {
    mpz_class z;
    mpz_import(z.get_mpz_t(),1,1,sizeof(x),0,0,&x);
    return z;
}
static mpz_class integer128(u128 x) {
    mpz_class z;
    mpz_import(z.get_mpz_t(),1,1,sizeof(x),0,0,&x);
    return z;
}
static u64 bits(u64 x) { return x ? 64-__builtin_clzll(x) : 0; }
static u64 bits(const mpz_class& x) {
    return x==0 ? 0 : mpz_sizeinbase(x.get_mpz_t(),2);
}
static mp_bitcnt_t bitcount(u64 n) {
    if(n>std::numeric_limits<mp_bitcnt_t>::max())
        throw std::overflow_error("GMP bit-count limit exceeded");
    return static_cast<mp_bitcnt_t>(n);
}
static void reduce(mpz_class& x,u64 b) {
    mpz_fdiv_r_2exp(x.get_mpz_t(),x.get_mpz_t(),bitcount(b));
}
static void cap(mpz_class& x,u64 b) {
    if(bits(x)>b) reduce(x,b);
}
static mpz_class floor_div(const mpz_class& x,const mpz_class& y) {
    mpz_class z;
#ifdef USE_FLINT
    if(mpz_size(y.get_mpz_t())>=1024 && mpz_size(x.get_mpz_t())>=mpz_size(y.get_mpz_t())+1024) {
        fmpz_t a,b,q; fmpz_init(a); fmpz_init(b); fmpz_init(q);
        fmpz_set_mpz(a,x.get_mpz_t()); fmpz_set_mpz(b,y.get_mpz_t());
        fmpz_fdiv_q(q,a,b);
        fmpz_get_mpz(z.get_mpz_t(),q);
        fmpz_clear(a); fmpz_clear(b); fmpz_clear(q);
        return z;
    }
#endif
    mpz_fdiv_q(z.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
    return z;
}
// Large products, remainders and exact quotients. With USE_FLINT they use
// FLINT multiplication and Newton division; otherwise GMP.
static mpz_class big_product(const mpz_class& a,const mpz_class& b) {
#ifdef USE_FLINT
    const mp_size_t an=mpz_size(a.get_mpz_t()),bn=mpz_size(b.get_mpz_t());
    if(an>=256 && bn>=256) {
        mpz_class result;
        mp_ptr rp=mpz_limbs_write(result.get_mpz_t(),an+bn);
        if(&a==&b) flint_mpn_sqr(rp,mpz_limbs_read(a.get_mpz_t()),an);
        else if(an>=bn) flint_mpn_mul(rp,mpz_limbs_read(a.get_mpz_t()),an,mpz_limbs_read(b.get_mpz_t()),bn);
        else flint_mpn_mul(rp,mpz_limbs_read(b.get_mpz_t()),bn,mpz_limbs_read(a.get_mpz_t()),an);
        mp_size_t used=an+bn;
        if(!rp[used-1]) --used;
        const bool negative=(mpz_sgn(a.get_mpz_t())<0)!=(mpz_sgn(b.get_mpz_t())<0);
        mpz_limbs_finish(result.get_mpz_t(),negative ? -used : used);
        return result;
    }
#endif
    return a*b;
}
static void floor_remainder(mpz_class& r,const mpz_class& x,const mpz_class& y) {
#ifdef USE_FLINT
    if(mpz_size(y.get_mpz_t())>=1024 && mpz_size(x.get_mpz_t())>=mpz_size(y.get_mpz_t())+1024) {
        fmpz_t a,b,q; fmpz_init(a); fmpz_init(b); fmpz_init(q);
        fmpz_set_mpz(a,x.get_mpz_t()); fmpz_set_mpz(b,y.get_mpz_t());
        fmpz_fdiv_r(q,a,b);
        fmpz_get_mpz(r.get_mpz_t(),q);
        fmpz_clear(a); fmpz_clear(b); fmpz_clear(q);
        return;
    }
#endif
    mpz_fdiv_r(r.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
}
static void exact_quotient(mpz_class& q,const mpz_class& x,const mpz_class& y) {
#ifdef USE_FLINT
    if(mpz_size(y.get_mpz_t())>=1024 && mpz_size(x.get_mpz_t())>=mpz_size(y.get_mpz_t())+1024) {
        fmpz_t a,b,c; fmpz_init(a); fmpz_init(b); fmpz_init(c);
        fmpz_set_mpz(a,x.get_mpz_t()); fmpz_set_mpz(b,y.get_mpz_t());
        fmpz_divexact(c,a,b);
        fmpz_get_mpz(q.get_mpz_t(),c);
        fmpz_clear(a); fmpz_clear(b); fmpz_clear(c);
        return;
    }
#endif
    mpz_divexact(q.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
}
// Every modulus in the supported position range is <= UINT32_MAX, and
// operands are <= UINT32_MAX. Their product fits exactly in uint64_t.
static u64 mulmod(u64 x,u64 y,u64 m) { return x*y%m; }
static u64 invmod(u64 x,u64 m) {
    // Inputs are <= UINT32_MAX. Extended-Euclid coefficients (including
    // the terminal coefficient) have magnitude <= m, so int64_t suffices.
    i64 t=0,nt=1;
    std::uint32_t r=m,nr=x%m;
    while(nr) {
        std::uint32_t q=r/nr;
        std::uint32_t next=r-q*nr; r=nr; nr=next;
        i64 next_t=t-static_cast<i64>(q)*nt;
        t=nt; nt=next_t;
    }
    if(r!=1) throw std::runtime_error("noninvertible local denominator");
    t%=static_cast<i64>(m); if(t<0) t+=static_cast<i64>(m);
    return static_cast<u64>(t);
}
static std::vector<u64> primes_to(u64 bound) {
    std::vector<bool> prime(bound+1,true);
    prime[0]=false;
    if(bound>=1) prime[1]=false;
    for(u64 p=2;p<=bound/p;++p)
        if(prime[p]) for(u64 j=p*p;j<=bound;j+=p) prime[j]=false;
    std::vector<u64> out;
    for(u64 p=3;p<=bound;p+=2) if(prime[p]) out.push_back(p);
    return out;
}
static u64 isqrt(u64 n) {
    u64 r=static_cast<u64>(std::sqrt(static_cast<long double>(n)));
    while(r+1<=n/(r+1)) ++r;
    while(r && r>n/r) --r;
    return r;
}
static void sort_residual_primes(std::vector<u64>& residual,u64 maximum) {
    if(residual.size()<128) { std::sort(residual.begin(),residual.end()); return; }
    std::vector<u64> scratch(residual.size());
    // Residual records enter in index order. Stable radix passes on just
    // their high 32-bit prime retain increasing indices within each group.
    for(u64 shift=32;shift<32+bits(maximum);shift+=8) {
        std::size_t offsets[256]={};
        for(auto record:residual) ++offsets[(record>>shift)&255];
        std::size_t total=0;
        for(auto& offset:offsets) { const auto count=offset; offset=total; total+=count; }
        for(auto record:residual) scratch[offsets[(record>>shift)&255]++]=record;
        residual.swap(scratch);
    }
}
struct Rational { mpz_class n,d; };
struct PQT { mpz_class p,q,t; };
struct Stats {
    u64 N=0,Jmax=0,terms=0,block_length=0,blocks=0,real_terms=0;
    u64 lcm_leaf_bits=0,real_product_bits=0,forests=0,maximum_pending_bits=0;
    double factor=0,coefficients=0,real=0,rational=0,assembly=0;
};
static Rational rational_tree(std::vector<Rational> nodes) {
    if(nodes.empty()) return {mpz_class(0),mpz_class(1)};
    while(nodes.size()>1) {
        const std::size_t count=nodes.size(); std::size_t out=0;
        for(std::size_t i=0;i+1<count;i+=2) {
            auto& l=nodes[i]; auto& r=nodes[i+1];
            Rational value{big_product(l.n,r.d)+big_product(r.n,l.d),big_product(l.d,r.d)};
            nodes[out++]=std::move(value);
        }
        if(count&1) nodes[out++]=std::move(nodes.back());
        nodes.resize(out);
    }
    return std::move(nodes.front());
}
struct WordModulus {
    u64 modulus,reciprocal;
    explicit WordModulus(u64 m):modulus(m),reciprocal(UINT64_MAX/m) {}
    u64 multiply(u64 x,u64 y) const {
        // m is odd and >=3, so reciprocal=floor(2^64/m). The high
        // product underestimates floor(x*y/m) by at most one.
        const u64 product=x*y;
        const u64 quotient=static_cast<u64>((static_cast<u128>(product)*reciprocal)>>64);
        u64 remainder=product-quotient*modulus;
        if(remainder>=modulus) remainder-=modulus;
        return remainder;
    }
    u64 power(u64 x,u64 e) const {
        u64 r=1; x%=modulus;
        while(e) { if(e&1) r=multiply(r,x); x=multiply(x,x); e>>=1; }
        return r;
    }
};

static mpz_class prime_power(u64 p,u64 exponent) {
    mpz_class out;
    mpz_ui_pow_ui(out.get_mpz_t(),static_cast<unsigned long>(p),static_cast<unsigned long>(exponent));
    return out;
}
static u64 powmod(u64 x,u64 exponent,u64 modulus) {
    u64 result=1%modulus; x%=modulus;
    while(exponent) {
        if(exponent&1) result=mulmod(result,x,modulus);
        x=mulmod(x,x,modulus); exponent>>=1;
    }
    return result;
}
static PQT machin_real_bs(u64 A,u64 a,u64 C,u64 lo,u64 hi) {
    const u128 largest=static_cast<u128>(C)*(A+static_cast<u128>(a)*(hi-1));
    if((hi-lo<=2 && largest<(static_cast<u128>(1)<<62)) ||
       (hi-lo<=3 && largest<(static_cast<u128>(1)<<41)) ||
       (hi-lo<=4 && largest<(1ULL<<31))) {
        u128 p=1,q=1,t=0;
        for(u64 r=hi;r-->lo;) {
            const u128 pr=r ? static_cast<u128>(a)*r : 1;
            const u128 qr=r ? static_cast<u128>(C)*(A+static_cast<u128>(a)*r) : 1;
            t=pr*(q+t); p*=pr; q*=qr;
        }
        return {integer128(p),integer128(q),integer128(t)};
    }
    if(hi-lo==1) {
        if(!lo) return {mpz_class(1),mpz_class(1),mpz_class(1)};
        mpz_class p=integer(a*lo),q=integer(C*(A+a*lo));
        return {p,q,p};
    }
    const u64 mid=lo+(hi-lo)/2;
    auto left=machin_real_bs(A,a,C,lo,mid),right=machin_real_bs(A,a,C,mid,hi);
    return {big_product(left.p,right.p),big_product(left.q,right.q),
            big_product(left.t,right.q)+big_product(left.p,right.t)};
}
static mpz_class machin_real_approx(u64 prime,u64 local_power,u64 A,u64 a,u64 length,u64 guard,Stats& stats) {
    const u64 C=prime*prime+1;
    const long double logp=std::log2(static_cast<long double>(prime));
    const long double logC=std::log2(static_cast<long double>(C));
    const long double target=std::log2(static_cast<long double>(local_power))+2*length*logp+12;
    const u64 target_bits=bits(local_power)+2*length*bits(prime)+12;
    const u64 geometric_bits=bits(C)-1;
    u64 count=(target_bits+geometric_bits-1)/geometric_bits;
    const u64 ratio=C*A/(a*count);
    const u64 ratio_bits=ratio ? bits(ratio)-1 : 0;
    if(ratio_bits) count=std::min(count,(target_bits+ratio_bits-1)/ratio_bits);
    const long double alpha=static_cast<long double>(A)/a;
    const long double scale=std::log2(static_cast<long double>(local_power))+2*length*logp
        -std::log2(static_cast<long double>(C)*A)+std::log2(static_cast<long double>(C)/(C-1));
    auto error_log=[&](u64 r) {
        return scale+(std::lgamma(static_cast<long double>(r)+1)+std::lgamma(alpha+1)
            -std::lgamma(alpha+r+1))/std::log(2.0L)-r*logC;
    };
    // A margin of 2^-16 costs at most one more term and lets the integer
    // test below be settled from bit lengths in almost every block.
    if(error_log(count)<-16) {
        u64 lo=1,hi=count;
        while(lo<hi) { const u64 mid=lo+(hi-lo)/2; if(error_log(mid)<-16) hi=mid; else lo=mid+1; }
        count=lo;
    }
    const mpz_class scale_integer=integer(local_power)*prime_power(prime,2*length);
    for(;;) {
        auto root=machin_real_bs(A,a,C,0,count);
        // H_R <= (P/Q)*aR/[C(A+aR)], remaining positive terms <=H_R*C/(C-1).
        // After multiplication by local_power*|B|^length/(CA), prove error<1/64.
        // x < 2^bits(x) and x >= 2^(bits(x)-1): if the bit lengths already
        // separate the two sides, the products need not be formed.
        const u64 left_bits=bits(scale_integer)+bits(root.p)+bits(a*count)+6;
        const u64 right_bits=bits(root.q)+bits(C*A)+bits(A+a*count)+bits(C-1)-4;
        bool certified=left_bits<=right_bits;
        if(!certified) {
            const mpz_class error_num=(scale_integer*root.p*integer(a*count))<<6;
            const mpz_class error_den=root.q*integer(C*A)*integer(A+a*count)*integer(C-1);
            certified=error_num<error_den;
        }
        if(certified) {
            stats.real_terms+=count; stats.real_product_bits+=bits(root.q);
            mpz_class numerator=big_product(scale_integer,root.t);
            if(!(length&1)) numerator=-numerator; // B^L S_B has sign (-1)^(L+1).
            numerator<<=bitcount(guard);
            return floor_div(numerator,integer(C*A)*root.q);
        }
        count*=2;
    }
}
// Exact denominator support, in increasing prime order. Every q is a power
// of p; zero CRT coefficients have no denominator in the block fraction.
struct DenominatorPower { std::uint32_t p,q; };
static bool lcm_invariant_checks=false;
static u64 lcm_denominator_checks=0,lcm_merge_checks=0,lcm_zero_coefficients=0;
struct WeightedMachinBlock {
    Rational value;
    u64 valuation;
    std::vector<DenominatorPower> denominator_powers;
};

static mpz_class denominator_product(const std::vector<std::uint32_t>& factors) {
    if(factors.empty()) return 1;
    std::vector<mpz_class> level;
    level.reserve((factors.size()+3)/4);
    u128 packed=1;
    unsigned count=0;
    for(const auto q:factors) {
        packed*=q;
        if(++count==4) {
            level.push_back(integer128(packed)); packed=1; count=0;
        }
    }
    if(count) level.push_back(integer128(packed));
    while(level.size()>1) {
        const auto size=level.size(); std::size_t out=0;
        for(std::size_t i=0;i+1<size;i+=2) {
            mpz_class product=big_product(level[i],level[i+1]);
            level[out++]=std::move(product);
        }
        if(size&1) level[out++]=std::move(level.back());
        level.resize(out);
    }
    return std::move(level.front());
}

static void check_denominator_support(const mpz_class& denominator,
                                      const std::vector<DenominatorPower>& factors) {
    if(!lcm_invariant_checks) return;
    u64 previous=1;
    std::vector<std::uint32_t> powers;
    for(const auto item:factors) {
        if(item.p<=previous || item.p<3 || !(item.p&1) || item.q<item.p)
            throw std::runtime_error("invalid or unordered LCM factor support");
        for(u64 divisor=3;divisor<=item.p/divisor;divisor+=2)
            if(item.p%divisor==0) throw std::runtime_error("LCM support base is not prime");
        u64 residual=item.q;
        while(residual%item.p==0) residual/=item.p;
        if(residual!=1) throw std::runtime_error("LCM support is not a prime power");
        previous=item.p; powers.push_back(item.q);
    }
    if(denominator_product(powers)!=denominator)
        throw std::runtime_error("LCM denominator differs from support product");
    ++lcm_denominator_checks;
}

static WeightedMachinBlock weighted_machin_block(u64 prime,u64 A,u64 a,u64 length,
                               const std::vector<u64>& primes,Stats& stats) {
    if(!A || !(A&1) || a<2 || (a&(a-1)) || !length)
        throw std::invalid_argument("require odd A, power-of-two a>=2 and positive length");
    const u64 maximum=A+a*(length-1);
    if(maximum>UINT32_MAX || length>500000000ULL)
        throw std::invalid_argument("block exceeds the audited word range");
    u64 local_power=1,local_valuation=0;
    while(local_power<=maximum/prime) { local_power*=prime; ++local_valuation; }
    auto start=Clock::now();
    std::vector<std::uint32_t> remainder(length);
    struct Incidence { std::uint32_t index,power; };
    std::vector<Incidence> factors;
    factors.reserve(3*length);
    struct Prime {
        std::uint32_t p,q;
        std::size_t begin,end;
    };
    std::vector<Prime> powers;
    for(u64 j=0;j<length;++j) remainder[j]=A+a*j;
    for(u64 p:primes) {
        if(p>maximum/p) break;
        u64 first=mulmod((p-A%p)%p,invmod(a,p),p);
        u64 q=1;
        const auto begin=factors.size();
        for(u64 j=first;j<length;j+=p) {
            u64 pv=1;
            while(remainder[j]%p==0) { remainder[j]/=p; pv*=p; }
            if(pv>1) {
                factors.push_back({static_cast<std::uint32_t>(j),static_cast<std::uint32_t>(pv)});
                q=std::max(q,pv);
            }
        }
        if(q>1) powers.push_back({static_cast<std::uint32_t>(p),static_cast<std::uint32_t>(q),begin,factors.size()});
    }
    // The residual factors exceed sqrt(maximum), hence are prime. Sorting
    // (prime,index) groups repeated large primes and preserves increasing
    // index within each group. Small primes above are already ordered.
    std::vector<u64> residual;
    residual.reserve(length);
    for(u64 j=0;j<length;++j) if(remainder[j]>1) {
        residual.push_back((static_cast<u64>(remainder[j])<<32)|j);
    }
    sort_residual_primes(residual,maximum);
    for(std::size_t i=0;i<residual.size();) {
        const auto p=static_cast<std::uint32_t>(residual[i]>>32);
        const auto begin=factors.size();
        do {
            factors.push_back({static_cast<std::uint32_t>(residual[i]),p});
            ++i;
        } while(i<residual.size() && residual[i]>>32==p);
        powers.push_back({p,p,begin,factors.size()});
    }
    stats.factor+=elapsed(start); start=Clock::now();
    const u64 guard=bits(maximum+length+1)+8;
    if(guard>=64) throw std::overflow_error("local guard exceeds word accumulator");
    // There are fewer than 2^32 distinct primes, and guard<=41 in the
    // audited range. The sum of the per-fraction floors fits in 128 bits.
    u128 lower_word=0;
    std::vector<Rational> parts;
    std::vector<DenominatorPower> denominator_powers;
    denominator_powers.reserve(powers.size());
    // If k*b+ceil(log2(k)) <=128 for b=bits(maximum), the product of
    // k denominators is <2^(k*b), and the numerator is less than k times
    // that product. This packs 5 leaves at typical million-digit positions,
    // while reducing to 3 at the full audited 32-bit denominator bound.
    unsigned packed_leaves=1;
    const auto denominator_bits=bits(maximum);
    while((packed_leaves+1)*denominator_bits+bits(packed_leaves)<=128) ++packed_leaves;
    parts.reserve((powers.size()+packed_leaves-1)/packed_leaves);
    u128 pending_c=0,pending_q=1;
    unsigned pending_count=0;
    std::vector<std::uint32_t> prefix;
    for(const auto& item:powers) {
        const u64 p=item.p,q=item.q;
        if(p==prime) continue;
        const u64 base=(q-(prime*prime)%q)%q;
        const WordModulus modulus(q);
        const auto count=item.end-item.begin;
        // All mu/p^v are units modulo q=p^e. Prefix products recover all
        // inverses using one extended-Euclid call per sufficiently large group.
        const bool batch=count>=4;
        u64 inverse=0;
        if(batch) {
            prefix.resize(count);
            u64 product=1;
            for(auto i=item.begin;i<item.end;++i) {
                prefix[i-item.begin]=product;
                const auto incidence=factors[i];
                product=modulus.multiply(product,(A+a*incidence.index)/incidence.power);
            }
            inverse=invmod(product,q);
        }
        u64 j=factors[item.end-1].index;
        u64 weight=modulus.multiply(local_power,modulus.power(base,length-1-j)),c=0;
        const bool cached=count>=3;
        const u64 step=cached ? modulus.power(base,p) : 0;
        for(auto i=item.end;i-- >item.begin;) {
            const u64 next=factors[i].index,pv=factors[i].power;
            if(i!=item.end-1) {
                // Consecutive denominators divisible by p are p indices apart.
                if(cached) {
                    if(j-next!=p) throw std::runtime_error("nonconsecutive prime incidence");
                    weight=modulus.multiply(weight,step);
                } else weight=modulus.multiply(local_power,modulus.power(base,length-1-next));
            }
            j=next;
            const u64 mu=A+a*j;
            const u64 inverse_den=batch ? modulus.multiply(inverse,prefix[i-item.begin]) : invmod(mu/pv,q);
            if(batch && i!=item.begin) inverse=modulus.multiply(inverse,mu/pv);
            u64 term=q==pv ? weight : modulus.multiply(q/pv,weight);
            term=modulus.multiply(term,inverse_den);
            c+=term; if(c>=q) c-=q;
        }
        stats.lcm_leaf_bits+=bits(q);
        if(!c && lcm_invariant_checks) ++lcm_zero_coefficients;
        if(c) {
            denominator_powers.push_back({item.p,item.q});
            if(c<=(UINT64_MAX>>guard)) lower_word+=(c<<guard)/q;
            else lower_word+=(static_cast<u128>(c)<<guard)/q;
            // The block-specific packing bound above keeps both products
            // and the sum exact in 128-bit arithmetic.
            pending_c=pending_c*q+static_cast<u128>(c)*pending_q;
            pending_q*=q;
            if(++pending_count==packed_leaves) {
                parts.push_back({integer128(pending_c),integer128(pending_q)});
                pending_c=0; pending_q=1; pending_count=0;
            }
        }
    }
    if(pending_count) parts.push_back({integer128(pending_c),integer128(pending_q)});
    const mpz_class lower=integer128(lower_word);
    stats.coefficients+=elapsed(start); start=Clock::now();
    mpz_class approx=machin_real_approx(prime,local_power,A,a,length,guard,stats);
    mpz_class correction=approx-lower+(mpz_class(1)<<bitcount(guard-1));
    mpz_fdiv_q_2exp(correction.get_mpz_t(),correction.get_mpz_t(),bitcount(guard));
    stats.real+=elapsed(start); start=Clock::now();
    Rational result=rational_tree(std::move(parts));
    result.n+=big_product(correction,result.d);
    check_denominator_support(result.d,denominator_powers);
    stats.rational+=elapsed(start);
    return {std::move(result),local_valuation,std::move(denominator_powers)};
}
#include <map>
#include <sstream>
static mpz_class from_u64(u64 x) { return integer(x); }
namespace machin {
static mpz_class power(u64 p,u64 e) {
    if(p>ULONG_MAX || e>ULONG_MAX) throw std::overflow_error("power range");
#ifdef USE_FLINT
    if(bits(p)*e>=64ULL*1024) {
        // Square the half power with the fast multiplication.
        const mpz_class half=power(p,e/2);
        mpz_class v=big_product(half,half);
        if(e&1) mpz_mul_ui(v.get_mpz_t(),v.get_mpz_t(),static_cast<unsigned long>(p));
        return v;
    }
#endif
    mpz_class v; mpz_ui_pow_ui(v.get_mpz_t(),static_cast<unsigned long>(p),static_cast<unsigned long>(e)); return v;
}
static mpz_class modulo(mpz_class a,const mpz_class& m) {
    mpz_fdiv_r(a.get_mpz_t(),a.get_mpz_t(),m.get_mpz_t()); return a;
}
// Remove binary zero limbs before the final large multiplication.
// This is exact for arbitrary signed Y, including Y == 0 modulo modulus.
static mpz_class scale_residue(mpz_class value,const mpz_class& Y,const mpz_class& modulus) {
    mpz_class odd=modulo(Y,modulus);
    if(odd==0) return mpz_class(0);
    const mp_bitcnt_t shift=mpz_scan1(odd.get_mpz_t(),0);
    if(shift) mpz_fdiv_q_2exp(odd.get_mpz_t(),odd.get_mpz_t(),shift);
    if(odd!=1) value*=odd;
    if(shift) mpz_mul_2exp(value.get_mpz_t(),value.get_mpz_t(),shift);
    return modulo(std::move(value),modulus);
}
static mpz_class inverse(const mpz_class& a,const mpz_class& m) {
    mpz_class b;
    if(!mpz_invert(b.get_mpz_t(),a.get_mpz_t(),m.get_mpz_t())) throw std::runtime_error("nonunit inverse");
    return b;
}
// Balanced Newton lifting with nested operand residues and reused moduli.
// Moduli and residues have geometrically decreasing sizes: O(N) live bits.
static mpz_class lift_inverse(const mpz_class& a,u64 p,u64 exponent) {
    if(p<2 || p>ULONG_MAX || !exponent || exponent>ULONG_MAX)
        throw std::invalid_argument("prime-power inverse range");
    std::vector<u64> precision;
    for(u64 j=exponent;;j=j/2+j%2) {
        precision.push_back(j);
        if(j==1) break;
    }
    std::reverse(precision.begin(),precision.end());
    std::vector<mpz_class> moduli;
    moduli.reserve(precision.size());
    moduli.push_back(from_u64(p));
    for(std::size_t i=1;i<precision.size();++i) {
        mpz_class next=moduli.back()*moduli.back();
        // j is either twice the preceding precision or one less.
        if(precision[i]&1)
            mpz_divexact_ui(next.get_mpz_t(),next.get_mpz_t(),static_cast<unsigned long>(p));
        moduli.push_back(std::move(next));
    }
    std::vector<mpz_class> residues(moduli.size());
    residues.back()=modulo(a,moduli.back());
    for(std::size_t i=residues.size()-1;i>0;--i)
        residues[i-1]=modulo(residues[i],moduli[i-1]);
    mpz_class b=inverse(residues.front(),moduli.front());
    for(std::size_t i=1;i<moduli.size();++i)
        b=modulo(mpz_class(b*(2-residues[i]*b)),moduli[i]);
    return b;
}

struct Stats {
    ::Stats weighted;
    u64 block_length=0;
    double core5=0,core239=0;
    u64 terms=0,core_terms=0,passes=0,guard=0,word_errors=0,core_errors=0;
    double pre=0,word=0,core=0,total=0;
    double merges=0,finish=0,blocks_wall=0;
    u64 word_terms=0,block_count=0,block_count5=0,block_count239=0;
    u64 threads=1,finish_nodes=1,pieces=0;
    std::function<void()> blocks_done;      // called once the blocks of a core are built
};

// b^n p^e modulo a p-coprime word, allowing a negative exponent e.
// Division by p uses the exact representative (z+t*m)/p.
static u64 joint(u64 b,u64 n,u64 p,i64 e,u64 m,const std::vector<u64>& inverse_mod_p) {
    if(m==1) return 0;
    u64 exponent=e<0 ? -e : e,mask=n|exponent,z=1%m;
    if(!mask) return z;
    const u64 inv=inverse_mod_p[m%p];
    for(int bit=63-__builtin_clzll(mask);bit>=0;--bit) {
        z=mulmod(z,z,m);
        if((n>>bit)&1) z=(b*z)%m;
        if((exponent>>bit)&1) {
            if(e>=0) z=(p*z)%m;
            else {
                u64 t=((p-z%p)*inv)%p;
                z=(z+t*m)/p;
            }
        }
    }
    return z;
}
static std::vector<u64> small_inverses(u64 p) {
    std::vector<u64> inv(p);
    for(u64 j=1;j<p;++j) inv[j]=powmod(j,p-2,p);
    return inv;
}
struct Fraction { mpz_class n,d; };
class GeometricTree {
    u64 p,A,h;
    const mpz_class& modulus;
    std::size_t modulus_bits;
    std::map<u64,mpz_class> shifts;
    std::vector<mpz_class> scales;
    void trim(mpz_class& a) const {
        if(mpz_sizeinbase(a.get_mpz_t(),2)>=modulus_bits) a=modulo(std::move(a),modulus);
    }
    const mpz_class& shift(u64 length) {
        auto found=shifts.find(length);
        if(found!=shifts.end()) return found->second;
        mpz_class value=power(p,2*length);
        if(length&1) value=-value;
        trim(value);
        return shifts.emplace(length,std::move(value)).first->second;
    }
public:
    GeometricTree(u64 prime,u64 endpoint,u64 valuation,const mpz_class& m):
        p(prime),A(endpoint),h(valuation),modulus(m),modulus_bits(mpz_sizeinbase(m.get_mpz_t(),2)) {
        scales.push_back(1);
        for(u64 j=1;j<=h;++j) scales.push_back(scales.back()*from_u64(p));
    }
    Fraction sum(u64 lo,u64 hi) {
        if(hi-lo==1) {
            u64 u=A-2*lo,v=0;
            while(u%p==0) { u/=p; ++v; }
            return {scales[h-v],from_u64(u)};
        }
        u64 mid=lo+(hi-lo)/2;
        auto left=sum(lo,mid),right=sum(mid,hi);
        Fraction out{left.n*right.d+shift(mid-lo)*left.d*right.n,left.d*right.d};
        trim(out.n); trim(out.d); return out;
    }
};
struct PrimeCore { mpz_class residue,modulus; u64 exponent,terms; };
static PrimeCore reference_prime_core(u64 p,u64 K,u64 cancelled,const mpz_class& Y,int sign) {
    u64 A=2*K+1,h=0,q=1;
    while(q<=A/p) { q*=p; ++h; }
    i64 signed_m=static_cast<i64>(A+h)-static_cast<i64>(cancelled);
    if(signed_m<=0) return {0,1,0,0};
    u64 m=signed_m,R=std::min(K+1,(m+1)/2);
    mpz_class modulus=power(p,m);
    GeometricTree tree(p,A,h,modulus); auto value=tree.sum(0,R);
    auto inv=lift_inverse(value.d,p,m);
    mpz_class W=modulo(mpz_class(value.n*inv),modulus);
    W=scale_residue(std::move(W),Y,modulus);
    if(((K&1) ? -sign : sign)<0 && W!=0) W=modulus-W;
    return {std::move(W),std::move(modulus),m,R};
}
struct WeightedNode {
    mpz_class n,d;
    u64 shift;
    std::vector<DenominatorPower> denominator_powers;
};
static PrimeCore prime_core(u64 p,u64 K,u64 cancelled,const mpz_class& Y,int sign,Stats* profile=nullptr) {
    const u64 A=2*K+1;
    u64 h=0,q=1;
    while(q<=A/p) { q*=p; ++h; }
    const i64 signed_m=static_cast<i64>(A+h)-static_cast<i64>(cancelled);
    if(signed_m<=0) return {0,1,0,0};
    const u64 m=signed_m,R=std::min(K+1,(m+1)/2);
    const u64 logarithm=std::max<u64>(1,bits(R));
    u64 root=isqrt(logarithm); if(root*root<logarithm) ++root;
    const u64 block_scale=1ULL<<root;
    const u64 length=profile && profile->block_length ? profile->block_length : (R+block_scale-1)/block_scale;
    ::Stats scratch;
    auto& weighted=profile ? profile->weighted : scratch;
    weighted.block_length=length;
    auto merge_pair=[&](WeightedNode left,WeightedNode right) {
        const u64 shift=std::min(left.shift,right.shift);
        std::vector<DenominatorPower> support;
        support.reserve(left.denominator_powers.size()+right.denominator_powers.size());
        std::vector<std::uint32_t> common;
        common.reserve(std::min(left.denominator_powers.size(),right.denominator_powers.size()));
        std::size_t li=0,ri=0;
        while(li<left.denominator_powers.size() || ri<right.denominator_powers.size()) {
            if(ri==right.denominator_powers.size() ||
               (li<left.denominator_powers.size() && left.denominator_powers[li].p<right.denominator_powers[ri].p))
                support.push_back(left.denominator_powers[li++]);
            else if(li==left.denominator_powers.size() || right.denominator_powers[ri].p<left.denominator_powers[li].p)
                support.push_back(right.denominator_powers[ri++]);
            else {
                const auto l=left.denominator_powers[li++],r=right.denominator_powers[ri++];
                common.push_back(std::min(l.q,r.q));
                support.push_back({l.p,std::max(l.q,r.q)});
            }
        }
        const mpz_class g=denominator_product(common);
        mpz_class dl,dr;
        mpz_divexact(dl.get_mpz_t(),left.d.get_mpz_t(),g.get_mpz_t());
        mpz_divexact(dr.get_mpz_t(),right.d.get_mpz_t(),g.get_mpz_t());
        mpz_class ln=left.n*dr,rn=right.n*dl;
        if(left.shift>shift) ln*=power(p,left.shift-shift);
        if(right.shift>shift) rn*=power(p,right.shift-shift);
        mpz_class n=ln+rn,d=left.d*dr;
        check_denominator_support(d,support);
        if(lcm_invariant_checks && bits(left.n)+bits(right.n)+bits(d)<8192) {
            mpq_class expected(left.n,left.d),right_fraction(right.n,right.d);
            if(left.shift>shift) expected*=power(p,left.shift-shift);
            if(right.shift>shift) right_fraction*=power(p,right.shift-shift);
            expected+=right_fraction;
            if(n*expected.get_den()!=d*expected.get_num())
                throw std::runtime_error("LCM merge changed the exact rational");
            ++lcm_merge_checks;
        }
        return WeightedNode{std::move(n),std::move(d),shift,std::move(support)};
    };
    // A binary-counter stack retains at most one exact node per block-count
    // scale. Denominators are interval LCM divisors, not repeated products.
    // No modular reduction may occur before the final core evaluation: it
    // would destroy the exact factor metadata used by subsequent LCM merges.
    std::vector<WeightedNode> pending;
    std::vector<bool> occupied;
    auto append=[&](WeightedNode node) {
        if(node.shift>=m) return;
        const auto start=Clock::now();
        std::size_t level=0;
        while(level<occupied.size() && occupied[level]) {
            node=merge_pair(std::move(pending[level]),std::move(node));
            occupied[level++]=false;
        }
        if(level==pending.size()) {
            pending.push_back(std::move(node)); occupied.push_back(true);
        } else { pending[level]=std::move(node); occupied[level]=true; }
        u64 mass=0;
        for(std::size_t i=0;i<pending.size();++i) if(occupied[i])
            mass+=bits(pending[i].n)+bits(pending[i].d)+
                8*sizeof(DenominatorPower)*pending[i].denominator_powers.capacity();
        weighted.maximum_pending_bits=std::max(weighted.maximum_pending_bits,mass);
        weighted.assembly+=elapsed(start);
    };
    const auto primes=primes_to(isqrt(A));
    // Descending r intervals yield increasing denominators and decreasing
    // p-adic shifts. Accumulated precision therefore grows only as needed.
    for(u64 hi=R;hi;) {
        const u64 low_mu=A-2*(hi-1);
        const u64 count=std::min(hi,length),lo=hi-count;
        auto block=weighted_machin_block(p,low_mu,2,count,primes,weighted);
        const u64 shift=2*lo+h-block.valuation;
        if(shift<m) {
            if(lo&1) block.value.n=-block.value.n;
            append({std::move(block.value.n),std::move(block.value.d),shift,
                    std::move(block.denominator_powers)});
            ++weighted.blocks;
        }
        hi=lo;
    }
    const auto start=Clock::now();
    WeightedNode accumulated{0,1,m,{}};
    bool have_accumulated=false;
    // Fold the small recent suffix into each successively larger older node.
    // This preserves input order while postponing full-width arithmetic.
    for(std::size_t i=0;i<pending.size();++i) if(occupied[i]) {
        if(have_accumulated) accumulated=merge_pair(std::move(pending[i]),std::move(accumulated));
        else { accumulated=std::move(pending[i]); have_accumulated=true; }
    }
    if(have_accumulated) ++weighted.forests;
    const mpz_class modulus=power(p,m);
    mpz_class W=0;
    if(have_accumulated) {
        const auto& value=accumulated;
        const mpz_class local_modulus=value.shift ? power(p,m-value.shift) : modulus;
        W=modulo(mpz_class(value.n*lift_inverse(value.d,p,m-value.shift)),local_modulus);
        if(value.shift) W*=power(p,value.shift);
        W=scale_residue(std::move(W),Y,modulus);
        if(((K&1) ? -sign : sign)<0 && W!=0) W=modulus-W;
    }
    weighted.assembly+=elapsed(start);
    return {std::move(W),modulus,m,R};
}


// ---------------------------------------------------------------------------
// Worker threads.
template<class Body>
static void parallel_for(std::size_t count,unsigned threads,Body body) {
    if(threads<=1 || count<=1) { for(std::size_t i=0;i<count;++i) body(i); return; }
    std::atomic<std::size_t> next{0};
    std::exception_ptr failure;
    std::mutex guard;
    // With FLINT, a task may use the workers its siblings leave idle.
    const std::size_t active=std::min<std::size_t>(threads,count);
    const int nested=static_cast<int>(threads/active)-1;
    auto worker=[&]() {
#ifdef USE_FLINT
        const int previous=flint_set_num_workers(nested);
#endif
        for(;;) {
            const std::size_t i=next.fetch_add(1,std::memory_order_relaxed);
            if(i>=count) break;
            try { body(i); }
            catch(...) {
                std::lock_guard<std::mutex> lock(guard);
                if(!failure) failure=std::current_exception();
            }
        }
#ifdef USE_FLINT
        flint_reset_num_workers(previous);
#else
        (void)nested;
#endif
    };
    const unsigned extra=static_cast<unsigned>(std::min<std::size_t>(threads,count))-1;
    std::vector<std::thread> pool;
    pool.reserve(extra);
    for(unsigned t=0;t<extra;++t) pool.emplace_back(worker);
    worker();
    for(auto& thread:pool) thread.join();
    if(failure) std::rethrow_exception(failure);
}

// ---------------------------------------------------------------------------
// Direct finish.
// A node assembled from terms r in [lo,hi) is the exact rational
//   (n/d) p^shift = sum_r (-1)^r p^(2r+h)/mu_r,   mu_r = 2(K-r)+1.
// Its contribution to the shifted series is frac(sigma*Y*(n/d)*p^shift/p^m),
// Y = Yodd*2^Ybits, and the contributions of disjoint ranges add modulo one.
template<class PowerOf>
static WeightedNode merge_nodes(WeightedNode left,WeightedNode right,PowerOf&& power_of) {
    const u64 shift=std::min(left.shift,right.shift);
    std::vector<DenominatorPower> support;
    support.reserve(left.denominator_powers.size()+right.denominator_powers.size());
    std::vector<std::uint32_t> common;
    common.reserve(std::min(left.denominator_powers.size(),right.denominator_powers.size()));
    std::size_t li=0,ri=0;
    while(li<left.denominator_powers.size() || ri<right.denominator_powers.size()) {
        if(ri==right.denominator_powers.size() ||
           (li<left.denominator_powers.size() && left.denominator_powers[li].p<right.denominator_powers[ri].p))
            support.push_back(left.denominator_powers[li++]);
        else if(li==left.denominator_powers.size() || right.denominator_powers[ri].p<left.denominator_powers[li].p)
            support.push_back(right.denominator_powers[ri++]);
        else {
            const auto l=left.denominator_powers[li++],r=right.denominator_powers[ri++];
            common.push_back(std::min(l.q,r.q));
            support.push_back({l.p,std::max(l.q,r.q)});
        }
    }
    const mpz_class g=denominator_product(common);
    mpz_class dl,dr;
    exact_quotient(dl,left.d,g);
    exact_quotient(dr,right.d,g);
    mpz_class ln=big_product(left.n,dr),rn=big_product(right.n,dl);
    if(left.shift>shift) ln=big_product(ln,power_of(left.shift-shift));
    if(right.shift>shift) rn=big_product(rn,power_of(right.shift-shift));
    mpz_class n=ln+rn,d=big_product(left.d,dr);
    check_denominator_support(d,support);
    return WeightedNode{std::move(n),std::move(d),shift,std::move(support)};
}
// floor(2^G frac(sigma*Y*(n/d)*p^shift/p^m)) for one exact node.
static mpz_class finish_node(WeightedNode node,u64 p,u64 m,const mpz_class& Yodd,u64 Ybits,bool negative,u64 G) {
    mpz_class numerator=std::move(node.n),denominator=std::move(node.d);
    if(Yodd!=1) numerator=big_product(numerator,Yodd);
    if(node.shift>=m) {
        if(node.shift>m) numerator=big_product(numerator,power(p,node.shift-m));
    } else denominator=big_product(denominator,power(p,m-node.shift));
    mpz_mul_2exp(numerator.get_mpz_t(),numerator.get_mpz_t(),bitcount(Ybits));
    if(negative) numerator=-numerator;
    floor_remainder(numerator,numerator,denominator);
    mpz_mul_2exp(numerator.get_mpz_t(),numerator.get_mpz_t(),bitcount(G));
    mpz_class value;
    mpz_fdiv_q(value.get_mpz_t(),numerator.get_mpz_t(),denominator.get_mpz_t());
    return value;
}
// Default block length. The measured optimum is flat; these targets keep the
// real-series and prime-fraction work per block small as the position grows.
static u64 default_block_length(u64 p,u64 R) {
    const u64 logarithm=std::max<u64>(1,bits(R));
    u64 root=isqrt(logarithm); if(root*root<logarithm) ++root;
    const u64 theory=(R+(1ULL<<root)-1)>>root;
#ifdef USE_FLINT
    // Large products are relatively cheaper with FLINT, so blocks are longer.
    const u64 target=p==5 ? 1ULL<<17 : 1ULL<<15;
#else
    const u64 target=p==5 ? 1ULL<<16 : 1ULL<<14;
#endif
    return std::max<u64>(1,std::min(theory,target));
}
struct CoreFraction { mpz_class value; u64 terms,pieces; bool present; };
static CoreFraction prime_core_direct(u64 p,u64 K,u64 cancelled,const mpz_class& Yodd,u64 Ybits,
                                      int sign,u64 G,Stats* profile=nullptr) {
    const u64 A=2*K+1;
    u64 h=0,q=1;
    while(q<=A/p) { q*=p; ++h; }
    const i64 signed_m=static_cast<i64>(A+h)-static_cast<i64>(cancelled);
    if(signed_m<=0) return {0,0,0,false};
    const u64 m=signed_m,R=std::min(K+1,(m+1)/2);
    u64 length=default_block_length(p,R);
    if(profile) {
        if(profile->block_length) length=profile->block_length;
        const u64 wanted=p==5 && profile->block_count5 ? profile->block_count5 :
                         p==239 && profile->block_count239 ? profile->block_count239 : profile->block_count;
        if(wanted) length=std::max<u64>(1,(R+wanted-1)/wanted);
    }
    ::Stats scratch;
    auto& weighted=profile ? profile->weighted : scratch;
    weighted.block_length=length;
    const unsigned threads=profile ? static_cast<unsigned>(std::max<u64>(1,profile->threads)) : 1;
    const u64 wanted_pieces=profile ? std::max<u64>(1,profile->finish_nodes) : 1;
    const bool negative=((K&1) ? -sign : sign)<0;
    const auto primes=primes_to(isqrt(A));

    if(threads<=1 && wanted_pieces<=1) {
        // Streaming path: a binary counter keeps one exact node per scale.
        std::map<u64,mpz_class> power_cache;
        auto cached_power=[&](u64 e) -> mpz_class {
            auto found=power_cache.find(e);
            if(found!=power_cache.end()) return found->second;
            mpz_class value;
            auto half=(e&1) ? power_cache.end() : power_cache.find(e/2);
            if(half!=power_cache.end()) value=big_product(half->second,half->second);
            else value=power(p,e);
            if(power_cache.size()<64) power_cache.emplace(e,value);
            return value;
        };
        std::vector<WeightedNode> pending;
        std::vector<bool> occupied;
        auto append=[&](WeightedNode node) {
            const auto start=Clock::now();
            std::size_t level=0;
            while(level<occupied.size() && occupied[level]) {
                node=merge_nodes(std::move(pending[level]),std::move(node),cached_power);
                occupied[level++]=false;
            }
            if(level==pending.size()) {
                pending.push_back(std::move(node)); occupied.push_back(true);
            } else { pending[level]=std::move(node); occupied[level]=true; }
            u64 mass=0;
            for(std::size_t i=0;i<pending.size();++i) if(occupied[i])
                mass+=bits(pending[i].n)+bits(pending[i].d)+
                    8*sizeof(DenominatorPower)*pending[i].denominator_powers.capacity();
            weighted.maximum_pending_bits=std::max(weighted.maximum_pending_bits,mass);
            const double spent=elapsed(start);
            weighted.assembly+=spent; if(profile) profile->merges+=spent;
        };
        // Every block of the last R terms is kept: a block whose p-adic shift
        // is m or more still carries the fractions with denominators mu.
        for(u64 hi=R;hi;) {
            const u64 low_mu=A-2*(hi-1);
            const u64 count=std::min(hi,length),lo=hi-count;
            auto block=weighted_machin_block(p,low_mu,2,count,primes,weighted);
            const u64 shift=2*lo+h-block.valuation;
            if(lo&1) block.value.n=-block.value.n;
            append({std::move(block.value.n),std::move(block.value.d),shift,
                    std::move(block.denominator_powers)});
            ++weighted.blocks;
            hi=lo;
        }
        auto start=Clock::now();
        WeightedNode accumulated{0,1,m,{}};
        bool have_accumulated=false;
        for(std::size_t i=0;i<pending.size();++i) if(occupied[i]) {
            if(have_accumulated) accumulated=merge_nodes(std::move(pending[i]),std::move(accumulated),cached_power);
            else { accumulated=std::move(pending[i]); have_accumulated=true; }
        }
        if(have_accumulated) ++weighted.forests;
        {
            const double spent=elapsed(start);
            weighted.assembly+=spent; if(profile) profile->merges+=spent;
        }
        start=Clock::now();
        mpz_class value=0;
        if(have_accumulated) {
            power_cache.clear();
            value=finish_node(std::move(accumulated),p,m,Yodd,Ybits,negative,G);
        }
        {
            const double spent=elapsed(start);
            weighted.assembly+=spent; if(profile) profile->finish+=spent;
        }
        if(profile) profile->pieces+=have_accumulated ? 1 : 0;
        return {std::move(value),R,static_cast<u64>(have_accumulated ? 1 : 0),have_accumulated};
    }

    // Batch path: all blocks first, then one tree level at a time, stopping
    // when at most wanted_pieces nodes remain; each is finished separately.
    struct Span { u64 lo,hi; };
    std::vector<Span> spans;
    for(u64 hi=R;hi;) {
        const u64 count=std::min(hi,length),lo=hi-count;
        spans.push_back({lo,hi}); hi=lo;
    }
    auto start=Clock::now();
    std::vector<WeightedNode> nodes(spans.size());
    std::vector<::Stats> local(spans.size());
    parallel_for(spans.size(),threads,[&](std::size_t i) {
        const u64 lo=spans[i].lo,hi=spans[i].hi;
        const u64 low_mu=A-2*(hi-1);
        auto block=weighted_machin_block(p,low_mu,2,hi-lo,primes,local[i]);
        const u64 shift=2*lo+h-block.valuation;
        if(lo&1) block.value.n=-block.value.n;
        nodes[i]=WeightedNode{std::move(block.value.n),std::move(block.value.d),shift,
                              std::move(block.denominator_powers)};
    });
    for(const auto& item:local) {
        weighted.factor+=item.factor; weighted.coefficients+=item.coefficients;
        weighted.real+=item.real; weighted.rational+=item.rational;
        weighted.real_terms+=item.real_terms; weighted.lcm_leaf_bits+=item.lcm_leaf_bits;
        weighted.real_product_bits+=item.real_product_bits;
    }
    weighted.blocks+=spans.size();
    if(profile) profile->blocks_wall+=elapsed(start);
    if(profile && profile->blocks_done) profile->blocks_done();
    start=Clock::now();
    {
        u64 mass=0;
        for(const auto& node:nodes) mass+=bits(node.n)+bits(node.d)+
            8*sizeof(DenominatorPower)*node.denominator_powers.capacity();
        weighted.maximum_pending_bits=std::max(weighted.maximum_pending_bits,mass);
    }
    std::map<u64,mpz_class> powers;
    while(nodes.size()>wanted_pieces && nodes.size()>1) {
        const std::size_t pairs=nodes.size()/2;
        // Powers of p needed at this level, each computed once.
        std::vector<u64> needed;
        for(std::size_t i=0;i<pairs;++i) {
            const u64 a=nodes[2*i].shift,b=nodes[2*i+1].shift;
            const u64 e=a>b ? a-b : b-a;
            if(e && !powers.count(e)) needed.push_back(e);
        }
        std::sort(needed.begin(),needed.end());
        needed.erase(std::unique(needed.begin(),needed.end()),needed.end());
        std::vector<mpz_class> fresh(needed.size());
        parallel_for(needed.size(),threads,[&](std::size_t i) {
            const u64 e=needed[i];
            auto half=(e&1) ? powers.end() : powers.find(e/2);
            if(half!=powers.end()) fresh[i]=big_product(half->second,half->second);
            else fresh[i]=power(p,e);
        });
        std::map<u64,mpz_class> level_powers;
        for(std::size_t i=0;i<needed.size();++i) level_powers.emplace(needed[i],std::move(fresh[i]));
        for(std::size_t i=0;i<pairs;++i) {
            const u64 a=nodes[2*i].shift,b=nodes[2*i+1].shift;
            const u64 e=a>b ? a-b : b-a;
            if(e && !level_powers.count(e)) level_powers.emplace(e,powers.at(e));
        }
        auto lookup=[&](u64 e) -> const mpz_class& { return level_powers.at(e); };
        std::vector<WeightedNode> next((nodes.size()+1)/2);
        parallel_for(pairs,threads,[&](std::size_t i) {
            next[i]=merge_nodes(std::move(nodes[2*i]),std::move(nodes[2*i+1]),lookup);
        });
        if(nodes.size()&1) next.back()=std::move(nodes.back());
        nodes.swap(next);
        powers.swap(level_powers);     // only the last level is needed for squaring
    }
    powers.clear();
    ++weighted.forests;
    {
        const double spent=elapsed(start);
        weighted.assembly+=spent; if(profile) profile->merges+=spent;
    }
    start=Clock::now();
    std::vector<mpz_class> values(nodes.size());
    parallel_for(nodes.size(),threads,[&](std::size_t i) {
        values[i]=finish_node(std::move(nodes[i]),p,m,Yodd,Ybits,negative,G);
    });
    mpz_class value=0;
    for(const auto& item:values) value+=item;
    {
        const double spent=elapsed(start);
        weighted.assembly+=spent; if(profile) profile->finish+=spent;
    }
    if(profile) profile->pieces+=values.size();
    return {std::move(value),R,static_cast<u64>(values.size()),!values.empty()};
}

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
// c * 2^n * 5^e modulo an odd u with 3 <= u < 2^31.
static u64 two_five_residue(u64 c,u64 n,u64 e,std::uint32_t u) {
    const Montgomery32 M(u);
    const std::uint32_t five=M.add(M.twice(M.twice(M.one)),M.one);
    std::uint32_t z=M.one;
    const u64 mask=n|e;
    if(mask) for(int bit=63-__builtin_clzll(mask);bit>=0;--bit) {
        z=M.multiply(z,z);
        if((n>>bit)&1) z=M.twice(z);
        if((e>>bit)&1) z=M.multiply(z,five);
    }
    return (c%u)*M.reduce(z)%u;
}
// Certified bound for base^e with a 256-bit mantissa: base^e >= mantissa*2^exponent
// when round_up is false, base^e <= mantissa*2^exponent when it is true.
struct PowerBound { mpz_class mantissa; u64 exponent; };
static PowerBound bounded_power(u64 base,u64 e,bool round_up) {
    PowerBound result{1,0};
    auto normalize=[&](PowerBound& x) {
        const u64 size=bits(x.mantissa);
        if(size>256) {
            const u64 drop=size-256;
            if(round_up) mpz_cdiv_q_2exp(x.mantissa.get_mpz_t(),x.mantissa.get_mpz_t(),bitcount(drop));
            else mpz_fdiv_q_2exp(x.mantissa.get_mpz_t(),x.mantissa.get_mpz_t(),bitcount(drop));
            x.exponent+=drop;
        }
    };
    if(!e) return result;
    for(int bit=63-__builtin_clzll(e);bit>=0;--bit) {
        result.mantissa*=result.mantissa; result.exponent*=2; normalize(result);
        if((e>>bit)&1) { result.mantissa*=from_u64(base); normalize(result); }
    }
    return result;
}
// Is lower > coefficient * upper * 2^(G+1), given the two certified bounds?
static bool certainly_exceeds(const PowerBound& lower,const PowerBound& upper,u64 coefficient,u64 G) {
    mpz_class left=lower.mantissa,right=upper.mantissa*from_u64(coefficient);
    const u64 le=lower.exponent,re=upper.exponent+G+1;
    const u64 lb=bits(left)+le,rb=bits(right)+re;
    if(lb>rb+1) return true;
    if(lb+1<rb) return false;
    if(le>=re) left<<=bitcount(le-re); else right<<=bitcount(re-le);
    return left>right;
}
// A cutoff K with p^(2K+3) > coefficient*10^n*2^(G+1), proved from the bounds
// above without forming either power. It is the least such K except when the
// two sides agree to about 250 bits, where it may be larger by one.
static u64 certified_cutoff(u64 p,u64 coefficient,u64 n,u64 G) {
    u64 K=static_cast<u64>((n*std::log2(10.0)+G+10)/(2*std::log2(double(p))));
    K=K>6 ? K-6 : 0;
    const PowerBound ten_upper=bounded_power(10,n,true);
    while(!certainly_exceeds(bounded_power(p,2*K+3,false),ten_upper,coefficient,G)) ++K;
    return K;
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
    // Adds 2^two * 5^five[i] mod modulus[i], over modulus[i], with sign minus[i].
    void add(u64 two,const std::uint32_t* modulus,const std::uint32_t* five,const std::uint32_t* minus) {
        const __m256i zero=_mm256_setzero_si256(),unit=_mm256_set1_epi64x(1);
        __m256i m[vectors],ninv[vectors],one[vectors],five_m[vectors],z[vectors],e[vectors];
        u64 exponent_bits=two;
        for(unsigned i=0;i<lanes;++i) exponent_bits|=five[i];
        for(unsigned v=0;v<vectors;++v) {
            m[v]=_mm256_cvtepu32_epi64(_mm_loadu_si128(reinterpret_cast<const __m128i*>(modulus+4*v)));
            e[v]=_mm256_cvtepu32_epi64(_mm_loadu_si128(reinterpret_cast<const __m128i*>(five+4*v)));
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
            const bool twice=(two>>bit)&1;
            const __m256i select=_mm256_set1_epi64x(static_cast<long long>(1ULL<<bit));
            for(unsigned v=0;v<vectors;++v) {
                __m256i x=multiply(z[v],z[v],m[v],ninv[v]);
                if(twice) x=add_mod(x,x,m[v]);
                const __m256i has=_mm256_cmpeq_epi64(_mm256_and_si256(e[v],select),select);
                z[v]=multiply(x,_mm256_blendv_epi8(one[v],five_m[v],has),m[v],ninv[v]);
            }
        }
        __m256i remainder[vectors],negative_lane[vectors];
        __m256d divisor[vectors];
        for(unsigned v=0;v<vectors;++v) {
            remainder[v]=multiply(z[v],unit,m[v],ninv[v]);       // out of Montgomery form
            divisor[v]=real(m[v]);
            negative_lane[v]=_mm256_cmpgt_epi64(_mm256_cvtepu32_epi64(
                _mm_loadu_si128(reinterpret_cast<const __m128i*>(minus+4*v))),zero);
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
    __m256i positive[maximum_digits],negative[maximum_digits];
    void clear() {
        for(unsigned i=0;i<maximum_digits;++i) positive[i]=negative[i]=_mm256_setzero_si256();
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

static u64 cutoff(u64 p,u64 coefficient,u64 n,u64 G,const mpz_class& ten) {
    // Floating arithmetic only proposes a candidate. Integer comparisons
    // establish the alternating-tail bound and determine the final cutoff.
    u64 K=static_cast<u64>((n*std::log2(10.0)+G+10)/(2*std::log2(double(p))));
    mpz_class threshold=(ten*from_u64(coefficient))<<(G+1);
    auto denominator=power(p,2*K+3);
    while(denominator<=threshold) { ++K; denominator*=from_u64(p*p); }
    while(K && denominator/from_u64(p*p)>threshold) { --K; denominator/=from_u64(p*p); }
    return K;
}
static void add_word(mpz_class& acc,u64 residue,u64 divisor,int sign,u64 G) {
    if(!residue) return;
    mpz_class t;
    if(residue<=ULONG_MAX && divisor<=ULONG_MAX) {
        mpz_set_ui(t.get_mpz_t(),static_cast<unsigned long>(residue));
        mpz_mul_2exp(t.get_mpz_t(),t.get_mpz_t(),G);
        mpz_fdiv_q_ui(t.get_mpz_t(),t.get_mpz_t(),static_cast<unsigned long>(divisor));
    } else {
        t=from_u64(residue)<<G;
        mpz_class d=from_u64(divisor);
        mpz_fdiv_q(t.get_mpz_t(),t.get_mpz_t(),d.get_mpz_t());
    }
    if(sign>0) acc+=t; else acc-=t;
}
static mpz_class attempt_legacy(u64 N,u64 G,Stats& stats) {
    u64 n=N-1; auto start=Clock::now();
    auto ten=power(10,n); mpz_class acc=0;
    stats.pre+=elapsed(start);
    for(u64 p:{5ULL,239ULL}) {
        start=Clock::now();
        u64 c=p==5 ? 16 : 4,s=p==5 ? n : 0;
        int sign=p==5 ? 1 : -1;
        u64 K=cutoff(p,c,n,G,ten);
        mpz_class Y=p==5 ? mpz_class(mpz_class(1)<<(n+4)) : mpz_class(4*ten);
        auto inverses=small_inverses(p); stats.pre+=elapsed(start);
        start=Clock::now();
        for(u64 k=0;k<=K;++k) {
            u64 mu=2*k+1,u=mu,v=0;
            while(u%p==0) { u/=p; ++v; }
            ++stats.terms;
            if(u==1) continue;
            i64 e=static_cast<i64>(s)-static_cast<i64>(2*k+1+v);
            u64 residue=joint(p==5 ? 2 : 10,n,p,e,u,inverses);
            residue=(c*residue)%u;
            add_word(acc,residue,u,(k&1) ? -sign : sign,G);
            ++stats.word_errors;
        }
        stats.word+=elapsed(start); start=Clock::now();
        auto core=prime_core(p,K,s,Y,sign,&stats); stats.core_terms+=core.terms;
        if(core.exponent) {
            mpz_class t=core.residue<<G;
            mpz_fdiv_q(t.get_mpz_t(),t.get_mpz_t(),core.modulus.get_mpz_t());
            acc+=t; ++stats.core_errors;
        }
        const double core_elapsed=elapsed(start);
        stats.core+=core_elapsed;
        if(p==5) stats.core5+=core_elapsed; else stats.core239+=core_elapsed;
    }
    reduce(acc,G); return acc;
}

static bool overlap_series=true;
static mpz_class attempt_direct(u64 N,u64 G,Stats& stats) {
    const u64 n=N-1; auto start=Clock::now();
    const mpz_class five=power(5,n);
    const mpz_class one=1;
    struct Family { u64 p,c,s,K; int sign; };
    std::vector<Family> families;
    for(u64 p:{239ULL,5ULL}) {
        const u64 c=p==5 ? 16 : 4,s=p==5 ? n : 0;
        families.push_back({p,c,s,certified_cutoff(p,c,n,G),p==5 ? 1 : -1});
    }
    stats.pre+=elapsed(start);
    const unsigned threads=static_cast<unsigned>(std::max<u64>(1,stats.threads));
#ifdef USE_FLINT
    flint_set_num_threads(static_cast<int>(threads));
#endif
    struct Result { mpz_class acc=0; Stats stats; };
    std::vector<Result> results(families.size());
    auto run_family=[&](std::size_t index) {
        const Family& f=families[index];
        Result& out=results[index];
        out.stats.block_length=stats.block_length; out.stats.block_count=stats.block_count;
        out.stats.block_count5=stats.block_count5; out.stats.block_count239=stats.block_count239;
        out.stats.threads=threads; out.stats.finish_nodes=stats.finish_nodes;
        auto started=Clock::now();
        // The core reports how many of the last terms it covers.
        auto core=prime_core_direct(f.p,f.K,f.s,f.p==5 ? one : five,f.p==5 ? n+4 : n+2,f.sign,G,&out.stats);
        out.stats.core_terms=core.terms; out.stats.terms=core.terms;
        if(core.present) { out.acc+=core.value; out.stats.core_errors+=core.pieces; }
        const double core_elapsed=elapsed(started);
        out.stats.core=core_elapsed;
        if(f.p==5) out.stats.core5=core_elapsed; else out.stats.core239=core_elapsed;
        // Word residues for the remaining terms k = 0..K-R only.
        started=Clock::now();
        if(core.terms<=f.K) {
            const u64 last=f.K-core.terms,count=last+1;
            const unsigned limbs=static_cast<unsigned>((G+63)/64);
            const bool fast=f.p==5 && limbs<=WordAccumulator::maximum_limbs && 2*last+1<(1ULL<<31);
            const auto inverses=small_inverses(f.p);
            const std::size_t chunks=threads>1 ? std::min<u64>(count,4ULL*threads) : 1;
            struct Chunk {
                WordAccumulator fixed; mpz_class slow=0; u64 terms=0,errors=0;
                explicit Chunk(unsigned l):fixed(l) {}
            };
            std::vector<Chunk> parts(chunks,Chunk(fast ? limbs : 1));
            const u64 step=(count+chunks-1)/chunks;
            parallel_for(chunks,threads,[&](std::size_t part) {
                Chunk& chunk=parts[part];
                const u64 lo=part*step,hi=std::min(count,lo+step);
                auto scalar_term=[&](std::uint32_t u,u64 e,bool minus) {
                    const u64 residue=two_five_residue(f.c,n,e,u);
                    if(residue) chunk.fixed.add(residue,u,minus);
                };
#if defined(__AVX2__)
                // c is a power of two here, so c*2^n*5^e = 2^(n+log2 c)*5^e.
                const bool batched=fast && vector_words && f.c && !(f.c&(f.c-1)) && n<(1ULL<<31);
                WordBatch batch(batched ? limbs : 1);
                std::uint32_t moduli[WordBatch::lanes],exponents[WordBatch::lanes],signs[WordBatch::lanes];
                unsigned filled=0;
                const u64 two=n+(f.c ? static_cast<u64>(__builtin_ctzll(f.c)) : 0);
#endif
                for(u64 k=lo;k<hi;++k) {
                    u64 u=2*k+1,v=0;
                    while(u%f.p==0) { u/=f.p; ++v; }
                    ++chunk.terms;
                    if(u==1) continue;
                    const i64 e=static_cast<i64>(f.s)-static_cast<i64>(2*k+1+v);
                    const bool minus=((k&1) ? -f.sign : f.sign)<0;
                    if(fast && e>=0) {
#if defined(__AVX2__)
                        if(batched) {
                            moduli[filled]=static_cast<std::uint32_t>(u);
                            exponents[filled]=static_cast<std::uint32_t>(e);
                            signs[filled]=minus ? 1 : 0;
                            if(++filled==WordBatch::lanes) { batch.add(two,moduli,exponents,signs); filled=0; }
                        } else
#endif
                        scalar_term(static_cast<std::uint32_t>(u),static_cast<u64>(e),minus);
                    } else {
                        u64 residue=joint(f.p==5 ? 2 : 10,n,f.p,e,u,inverses);
                        residue=(f.c*residue)%u;
                        add_word(chunk.slow,residue,u,minus ? -1 : 1,G);
                    }
                    ++chunk.errors;
                }
#if defined(__AVX2__)
                if(batched) {
                    for(unsigned i=0;i<filled;++i) scalar_term(moduli[i],exponents[i],signs[i]!=0);
                    batch.flush(chunk.fixed);
                }
#endif
            });
            WordAccumulator fixed(fast ? limbs : 1);
            for(const auto& chunk:parts) {
                fixed.absorb(chunk.fixed); out.acc+=chunk.slow;
                out.stats.terms+=chunk.terms; out.stats.word_errors+=chunk.errors;
                out.stats.word_terms+=chunk.errors;
            }
            if(fast) { out.acc+=fixed.total(G); ++out.stats.word_errors; }
        }
        out.stats.word=elapsed(started);
    };
#ifdef USE_FLINT
    // FLINT threads the large products itself, so the series do not start
    // together. With several threads the second one starts when the first
    // has built its blocks: the first one's merges and finish leave workers
    // idle, and the second one's blocks use them.
    if(threads>1 && overlap_series) {
        std::mutex gate_mutex;
        std::condition_variable gate;
        bool open=false;
        auto release=[&]() {
            { std::lock_guard<std::mutex> lock(gate_mutex); open=true; }
            gate.notify_all();
        };
        results[0].stats.blocks_done=release;
        std::exception_ptr failure;
        std::thread other([&]() {
            { std::unique_lock<std::mutex> lock(gate_mutex); gate.wait(lock,[&]() { return open; }); }
            try { run_family(1); } catch(...) { failure=std::current_exception(); }
        });
        try { run_family(0); } catch(...) { release(); other.join(); throw; }
        release();
        other.join();
        if(failure) std::rethrow_exception(failure);
    } else { run_family(0); run_family(1); }
#else
    if(threads>1) {
        std::exception_ptr failure;
        std::thread other([&]() {
            try { run_family(1); } catch(...) { failure=std::current_exception(); }
        });
        try { run_family(0); } catch(...) { other.join(); throw; }
        other.join();
        if(failure) std::rethrow_exception(failure);
    } else {
        run_family(1); run_family(0);
    }
#endif
    mpz_class acc=0;
    for(const auto& result:results) {
        acc+=result.acc;
        const auto& r=result.stats;
        stats.terms+=r.terms; stats.word_errors+=r.word_errors; stats.word_terms+=r.word_terms;
        stats.core_terms+=r.core_terms; stats.core_errors+=r.core_errors; stats.pieces+=r.pieces;
        stats.word+=r.word; stats.core+=r.core; stats.core5+=r.core5; stats.core239+=r.core239;
        stats.merges+=r.merges; stats.finish+=r.finish; stats.blocks_wall+=r.blocks_wall;
        auto& w=stats.weighted; const auto& v=r.weighted;
        w.blocks+=v.blocks; w.real_terms+=v.real_terms; w.forests+=v.forests;
        w.lcm_leaf_bits+=v.lcm_leaf_bits; w.real_product_bits+=v.real_product_bits;
        w.factor+=v.factor; w.coefficients+=v.coefficients; w.real+=v.real;
        w.rational+=v.rational; w.assembly+=v.assembly;
        w.maximum_pending_bits+=v.maximum_pending_bits;
    }
    reduce(acc,G); return acc;
}
static bool use_legacy=false;
static mpz_class attempt(u64 N,u64 G,Stats& stats) {
    return use_legacy ? attempt_legacy(N,G,stats) : attempt_direct(N,G,stats);
}
static std::string extract(u64 N,u64 initial_guard,bool euler,Stats& stats) {
    auto start=Clock::now(); u64 G=initial_guard;
    for(;;) {
        u64 prior_words=stats.word_errors,prior_cores=stats.core_errors;
        ++stats.passes; stats.guard=G;
        auto A=attempt(N,G,stats);
        mpz_class scale=power(10,12),unit=mpz_class(1)<<G,digit,remainder;
        mpz_class numerator=A*scale;
        mpz_fdiv_qr(digit.get_mpz_t(),remainder.get_mpz_t(),numerator.get_mpz_t(),unit.get_mpz_t());
        mpz_class error=from_u64(stats.word_errors-prior_words+stats.core_errors-prior_cores+1);
        mpz_class margin=scale*error;
        if(remainder>margin && unit-remainder>margin) {
            stats.total=elapsed(start); auto result=digit.get_str();
            return std::string(12-result.size(),'0')+result;
        }
        if(G>100000000) throw std::overflow_error("certificate guard range");
        G*=2;
    }
}
static void selftest() {
    u64 residue_checks=0,core_checks=0;
    for(u64 p:{3ULL,5ULL,239ULL}) {
        auto inv=small_inverses(p);
        for(u64 m=2;m<200;++m) if(m%p) for(i64 e:{-101LL,-1LL,0LL,1LL,87LL}) {
            u64 n=57,b=10;
            auto factor=e>=0 ? powmod(p,e,m) : powmod(mpz_get_ui(inverse(from_u64(p),from_u64(m)).get_mpz_t()),-e,m);
            if(joint(b,n,p,e,m,inv)!=mulmod(powmod(b,n,m),factor,m)) throw std::runtime_error("joint residue mismatch");
            ++residue_checks;
        }
        for(u64 K:{0ULL,1ULL,4ULL,7ULL,31ULL,128ULL}) for(u64 s:{0ULL,K,2*K}) for(int sign:{-1,1}) {
            mpz_class Y=1234567; auto core=prime_core(p,K,s,Y,sign); mpz_class expected=0;
            for(u64 k=0;k<=K && core.exponent;++k) {
                u64 u=2*k+1,v=0; while(u%p==0) {u/=p; ++v;}
                i64 J=static_cast<i64>(2*k+1+v)-static_cast<i64>(s);
                if(J<=0) continue;
                mpz_class term=Y*power(p,core.exponent-J)*inverse(from_u64(u),core.modulus);
                if((k&1) ? sign>0 : sign<0) expected-=term; else expected+=term;
            }
            if(core.residue!=modulo(std::move(expected),core.modulus)) throw std::runtime_error("prime core mismatch");
            ++core_checks;
        }
    }
    std::cout<<"{\"selftest\":\"PASS\",\"residue_checks\":"<<residue_checks<<",\"prime_core_checks\":"<<core_checks<<"}\n";
#if defined(__AVX2__)
    // The vector word kernel against the scalar one: equal accumulators.
    std::mt19937_64 rng(20261201);
    u64 batch_checks=0;
    for(unsigned limbs:{1u,3u,6u,16u}) for(unsigned round=0;round<400;++round) {
        std::uint32_t moduli[WordBatch::lanes],exponents[WordBatch::lanes],signs[WordBatch::lanes];
        const u64 n=round<8 ? round : rng()%(1ULL<<(1+rng()%31));
        const u64 c=1ULL<<(rng()%6);
        for(unsigned i=0;i<WordBatch::lanes;++i) {
            const unsigned width=2+static_cast<unsigned>(rng()%30);
            u64 u=(rng()%(1ULL<<width))|1;
            if(u<3) u=3;
            if(round%16==1 && i<4) u=i&1 ? 3 : 2147483647ULL;
            if(round%16==2 && i<4) u=2147483647ULL-2*i;
            moduli[i]=static_cast<std::uint32_t>(u);
            exponents[i]=round%16==3 ? 0 : static_cast<std::uint32_t>(rng()%(n+1));
            signs[i]=static_cast<std::uint32_t>(rng()&1);
        }
        WordAccumulator scalar(limbs),vector(limbs);
        for(unsigned i=0;i<WordBatch::lanes;++i) {
            const u64 residue=two_five_residue(c,n,exponents[i],moduli[i]);
            if(residue) scalar.add(residue,moduli[i],signs[i]!=0);
        }
        WordBatch batch(limbs);
        batch.add(n+static_cast<u64>(__builtin_ctzll(c)),moduli,exponents,signs);
        batch.flush(vector);
        if(scalar.total(64ULL*limbs)!=vector.total(64ULL*limbs)) throw std::runtime_error("vector word kernel mismatch");
        batch_checks+=WordBatch::lanes;
    }
    std::cout<<"{\"word_batch\":\"PASS\",\"terms\":"<<batch_checks<<"}\n";
#endif
}

} // namespace machin

static void weighted_selftest() {
    lcm_invariant_checks=true;
    machin::selftest();
    std::mt19937_64 rng(20261024);
    unsigned blocks=0,cores=0;
    for(u64 p:{3ULL,5ULL,239ULL}) {
        for(unsigned i=0;i<60;++i) {
            const u64 A=i<8 ? 1 : 2*(rng()%10000)+1;
            const u64 length=1+rng()%80;
            Stats stats;
            auto actual=weighted_machin_block(p,A,2,length,primes_to(isqrt(A+2*(length-1))),stats);
            mpq_class expected=0;
            for(u64 j=0;j<length;++j) {
                mpz_class weight=prime_power(p,2*(length-1-j));
                if((length-1-j)&1) weight=-weight;
                expected+=mpq_class(weight,integer(A+2*j));
            }
            expected*=prime_power(p,actual.valuation);
            if(actual.value.n*expected.get_den()!=actual.value.d*expected.get_num())
                throw std::runtime_error("exact weighted Machin block mismatch");
            ++blocks;
        }
        for(u64 K:{0ULL,1ULL,7ULL,31ULL,128ULL,257ULL}) for(u64 s:{0ULL,K,2*K}) for(u64 length:{1ULL,7ULL,32ULL,128ULL}) {
            machin::Stats stats; stats.block_length=length;
            auto actual=machin::prime_core(p,K,s,integer(1234567),-1,&stats);
            auto expected=machin::reference_prime_core(p,K,s,integer(1234567),-1);
            if(actual.exponent!=expected.exponent || actual.modulus!=expected.modulus || actual.residue!=expected.residue)
                throw std::runtime_error("weighted Machin core differs from original geometric core");
            ++cores;
        }
    }
    std::cout<<"{\"weighted_selftest\":\"PASS\",\"exact_blocks\":"<<blocks<<",\"reference_core_cases\":"<<cores<<"}\n";
    std::cout<<"{\"lcm_invariants\":\"PASS\",\"denominators\":"<<lcm_denominator_checks
             <<",\"exact_merges\":"<<lcm_merge_checks<<",\"zero_coefficients\":"<<lcm_zero_coefficients<<"}\n";
}

static void weighted_core_check(u64 K,u64 length) {
    lcm_invariant_checks=true;
    unsigned checks=0;
    for(u64 p:{3ULL,5ULL,239ULL}) for(u64 cancelled:{0ULL,K,2*K}) for(int sign:{-1,1}) {
        machin::Stats stats; stats.block_length=length;
        auto actual=machin::prime_core(p,K,cancelled,integer(1234567),sign,&stats);
        auto expected=machin::reference_prime_core(p,K,cancelled,integer(1234567),sign);
        if(actual.residue!=expected.residue || actual.modulus!=expected.modulus || actual.exponent!=expected.exponent)
            throw std::runtime_error("weighted-vs-geometric exact core mismatch");
        ++checks;
    }
    std::cout<<"{\"core_check\":\"PASS\",\"K\":"<<K<<",\"cases\":"<<checks<<"}\n";
}

static u64 parse_cli_number(const std::string& text,u64 minimum,u64 maximum,const char* message) {
    if(text.empty()) throw std::invalid_argument(message);
    for(char digit:text) if(digit<'0' || digit>'9') throw std::invalid_argument(message);
    const u64 value=std::stoull(text);
    if(value<minimum || value>maximum) throw std::invalid_argument(message);
    return value;
}
int main(int argc,char** argv) {
    try {
        if(argc==2 && std::string(argv[1])=="--selftest") { weighted_selftest(); return 0; }
        if((argc==3 || argc==4) && std::string(argv[1])=="--core-check") {
            const u64 K=parse_cli_number(argv[2],0,500000000,"core K outside 0..500000000");
            const u64 block=argc==4 ? parse_cli_number(argv[3],1,500000000,"block outside 1..500000000") : 0;
            weighted_core_check(K,block); return 0;
        }
        if(argc<2) throw std::invalid_argument("usage: weighted_machin_direct POSITION [--timing] [--threads=T] [--finish-nodes=K] [--legacy] [--scalar-words] [--series-in-turn] [--guard=N] [--block=N] [--blocks=N] [--blocks5=N] [--blocks239=N]");
        const u64 N=parse_cli_number(argv[1],1,500000000,"position outside 1..500000000");
        u64 guard=192,requested_block=0,requested_count=0,requested_count5=0,requested_count239=0;
        u64 threads=1,finish_nodes=1;
        bool timing=false;
        for(int j=2;j<argc;++j) {
            const std::string option=argv[j];
            if(option=="--timing") timing=true;
            else if(option=="--legacy") machin::use_legacy=true;
            else if(option=="--scalar-words") machin::vector_words=false;
            else if(option=="--series-in-turn") machin::overlap_series=false;
            else if(option.rfind("--blocks=",0)==0)
                requested_count=parse_cli_number(option.substr(9),1,10000000,"blocks outside 1..10000000");
            else if(option.rfind("--blocks5=",0)==0)
                requested_count5=parse_cli_number(option.substr(10),1,10000000,"blocks outside 1..10000000");
            else if(option.rfind("--blocks239=",0)==0)
                requested_count239=parse_cli_number(option.substr(12),1,10000000,"blocks outside 1..10000000");
            else if(option.rfind("--threads=",0)==0)
                threads=parse_cli_number(option.substr(10),1,256,"threads outside 1..256");
            else if(option.rfind("--finish-nodes=",0)==0)
                finish_nodes=parse_cli_number(option.substr(15),1,65536,"finish nodes outside 1..65536");
            else if(option.rfind("--block=",0)==0)
                requested_block=parse_cli_number(option.substr(8),1,500000000,"block outside 1..500000000");
            else if(option.rfind("--guard=",0)==0)
                guard=parse_cli_number(option.substr(8),1,100000000,"guard outside 1..100000000");
            else throw std::invalid_argument("unknown option");
        }
        machin::Stats stats; stats.block_length=requested_block; stats.block_count=requested_count;
        stats.block_count5=requested_count5; stats.block_count239=requested_count239;
        stats.threads=threads; stats.finish_nodes=finish_nodes;
        const auto result=machin::extract(N,guard,false,stats);
        std::cout<<result<<'\n';
        if(timing) {
            std::ostringstream out; out.precision(10);
            out<<"{\"engine\":\""<<(machin::use_legacy ? "weighted-machin-legacy" : "weighted-machin-direct")<<"\",\"N\":"<<N<<",\"certified\":true"
#ifdef USE_FLINT
               <<",\"multiplication\":\"flint\"";
#else
               <<",\"multiplication\":\"gmp\"";
#endif
#if defined(__AVX2__)
            out<<",\"word_kernel\":\""<<(machin::vector_words && !machin::use_legacy ? "avx2" : "scalar")<<"\"";
#else
            out<<",\"word_kernel\":\"scalar\"";
#endif
#define FIELD(name) out<<",\"" #name "\":"<<stats.name
            FIELD(terms); FIELD(core_terms); FIELD(passes); FIELD(guard); FIELD(word_errors); FIELD(core_errors);
            FIELD(pre); FIELD(word); FIELD(core); FIELD(core5); FIELD(core239); FIELD(total); FIELD(block_length);
            FIELD(threads); FIELD(finish_nodes); FIELD(pieces); FIELD(word_terms);
            FIELD(blocks_wall); FIELD(merges); FIELD(finish);
#undef FIELD
            out<<",\"factor\":"<<stats.weighted.factor<<",\"coefficients\":"<<stats.weighted.coefficients
               <<",\"real\":"<<stats.weighted.real<<",\"rational\":"<<stats.weighted.rational
               <<",\"assembly\":"<<stats.weighted.assembly<<",\"blocks\":"<<stats.weighted.blocks
               <<",\"real_terms\":"<<stats.weighted.real_terms<<",\"forests\":"<<stats.weighted.forests
               <<",\"maximum_pending_bits\":"<<stats.weighted.maximum_pending_bits<<"}";
            std::cerr<<out.str()<<'\n';
        }
        return 0;
    } catch(const std::exception& error) { std::cerr<<"error: "<<error.what()<<'\n'; return 1; }
}
