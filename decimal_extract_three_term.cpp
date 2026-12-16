// Certified decimal windows of pi from a three-term arctangent identity with
// two of its arctangents expanded at 10-smooth points (December 2026).
//
//   pi = 16 arctan(1/5) - 4 arctan(1/41) + 8 arctan(1/99)
//
// The identity follows from 41+i = (1+i)(5-2i)^2, 99+i = -(1+i)(3+2i)^2(2+5i)
// and 239+i = -(1-i)(3-2i)^4, which give arctan(1/239) = arctan(1/41) -
// 2 arctan(1/99) in Machin's formula. For X > |d|,
//   arg(X - d) = -Im sum_{m>=1} (d/X)^m / m.
// X = 40, d = -1-i and X = 100, d = 1-i give
//   -4 arctan(1/41) = Im sum_m 4 z^m / m,  z = (-1-i)/40,
//    8 arctan(1/99) = Im sum_m 8 w^m / m,  w = (1+i)/100.
// z^4 = -1/640000 and w^4 = -1/25000000 are real, so the terms with m = 4t+r,
// r = 1, 2, 3, form three real alternating series per argument; r = 0
// contributes nothing. With 16 arctan(1/5) = (16/5) sum_t (-1/25)^t/(2t+1),
// 10^n pi is the sum of seven series of one shape,
//   s 2^(n+c2) 5^(n+c5) sum_t (-1/B)^t / (A + a t),  B = 2^b2 5^b5, A odd, a = 2 or 4,
// listed in make_groups().
//
// A term whose powers of 2 and 5 stay nonnegative after the factor 5 of its
// denominator is cancelled is a word term: only its residue modulo the rest
// of the denominator matters. The remaining terms of each argument (its core)
// in the original --classic path use the weighted block construction of
// decimal_extract_weighted_machin_direct.cpp: blocks of consecutive t, prime
// power partial fractions in word arithmetic, an integer correction from an
// Euler-transformed real series, and an exact LCM merge tree. A node is
// (n/d) 2^e2 5^e5 with d prime to 10. The blocks of the three series of one
// argument over the same t range are merged first. One division per finished
// node gives floor(2^G frac(value)). The 41 core is 2-adic (e2 < 0); the 5
// and 99 cores are 5-adic (e5 < 0).
//
// The default path keeps the 5 core and fuses the three rows of 41 and
// 99 at each index. It builds the same exact interval sums directly, with
// prime-power hit counts replacing the factor lists for these two groups.
// Their denominators may include 5. See decimal_extract_fused_core.hpp.
//
// Certificate: each word term and each finished node adds a floor error below
// 2^-G, each of the seven alternating tails is below 2^-(G+3), and the window
// is printed only when the integer interval test passes; otherwise G doubles.
//
// --stream uses a shifted Euler integral for the 5 tail and depth-first
// subtrees for all groups. --edges tests cancellation one level ahead.
// --speed uses that streamed tree with paired leaves on 64-bit GMP and
// retains FLINT transform scratch between tasks in this invocation.
// --radix is an independent Gaussian-polynomial experiment. See
// validation/cold_extraction_2026-12-14.md for bounds and measured costs.
//
// Build: g++ -O3 -march=native -std=c++17 -pthread decimal_extract_three_term.cpp -lgmpxx -lgmp -o extract_three_term.exe
// FLINT: g++ -O3 -march=native -std=c++17 -pthread -DUSE_FLINT decimal_extract_three_term.cpp -lflint -lgmpxx -lgmp -o extract_three_term_flint.exe
#include <gmpxx.h>
#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/mpn_extras.h>
#include <flint/fmpz.h>
#endif
#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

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
    if(!l.cursor || static_cast<std::size_t>(l.end-l.cursor)<size) {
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
using i128 = __int128;
using Clock = std::chrono::steady_clock;
static double elapsed(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now()-t).count();
}
static bool speed_mode=false;
static mpz_class integer(u64 x) {
    mpz_class z;
    mpz_import(z.get_mpz_t(),1,1,sizeof(x),0,0,&x);
    return z;
}
static mpz_class integer128(u128 x) {
    mpz_class z;
#if GMP_NUMB_BITS == 64
    if(speed_mode) {
        mp_ptr limbs=mpz_limbs_write(z.get_mpz_t(),2);
        limbs[0]=static_cast<u64>(x);
        limbs[1]=static_cast<u64>(x>>64);
        mpz_limbs_finish(z.get_mpz_t(),2);
        return z;
    }
#endif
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
// FLINT inputs borrow GMP limbs. Clear the views before writing the
// result because remainder and exact quotient can alias the dividend.
static mpz_class floor_div(const mpz_class& x,const mpz_class& y) {
    mpz_class z;
#ifdef USE_FLINT
    if(mpz_size(y.get_mpz_t())>=1024 && mpz_size(x.get_mpz_t())>=mpz_size(y.get_mpz_t())+1024) {
        fmpz_t a,b,q; fmpz_init(q);
        fmpz_init_set_readonly(a,x.get_mpz_t()); fmpz_init_set_readonly(b,y.get_mpz_t());
        fmpz_fdiv_q(q,a,b);
        fmpz_clear_readonly(a); fmpz_clear_readonly(b);
        fmpz_get_mpz(z.get_mpz_t(),q);
        fmpz_clear(q);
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
        fmpz_t a,b,q; fmpz_init(q);
        fmpz_init_set_readonly(a,x.get_mpz_t()); fmpz_init_set_readonly(b,y.get_mpz_t());
        fmpz_fdiv_r(q,a,b);
        fmpz_clear_readonly(a); fmpz_clear_readonly(b);
        fmpz_get_mpz(r.get_mpz_t(),q);
        fmpz_clear(q);
        return;
    }
#endif
    mpz_fdiv_r(r.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
}
static void exact_quotient(mpz_class& q,const mpz_class& x,const mpz_class& y) {
    if(y==1) { q=x; return; }
#ifdef USE_FLINT
    if(mpz_size(y.get_mpz_t())>=1024 && mpz_size(x.get_mpz_t())>=mpz_size(y.get_mpz_t())+1024) {
        fmpz_t a,b,c; fmpz_init(c);
        fmpz_init_set_readonly(a,x.get_mpz_t()); fmpz_init_set_readonly(b,y.get_mpz_t());
        fmpz_divexact(c,a,b);
        fmpz_clear_readonly(a); fmpz_clear_readonly(b);
        fmpz_get_mpz(q.get_mpz_t(),c);
        fmpz_clear(c);
        return;
    }
#endif
    mpz_divexact(q.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
}
// p^e, squaring the half power with the fast multiplication when large.
static mpz_class power(u64 p,u64 e) {
    if(p>ULONG_MAX || e>ULONG_MAX) throw std::overflow_error("power range");
#ifdef USE_FLINT
    if(bits(p)*e>=64ULL*1024) {
        const mpz_class half=power(p,e/2);
        mpz_class v=big_product(half,half);
        if(e&1) mpz_mul_ui(v.get_mpz_t(),v.get_mpz_t(),static_cast<unsigned long>(p));
        return v;
    }
#endif
    mpz_class v; mpz_ui_pow_ui(v.get_mpz_t(),static_cast<unsigned long>(p),static_cast<unsigned long>(e)); return v;
}
// 5^e for e < 512 from a table that is never freed (the allocator above keeps
// per-thread state, so no GMP memory is released during static destruction).
static constexpr u64 small_limit=512;
static const mpz_class& small_five(u64 e) {
    static const std::vector<mpz_class>* table=[] {
        auto* t=new std::vector<mpz_class>(small_limit);
        (*t)[0]=1;
        for(std::size_t i=1;i<t->size();++i) (*t)[i]=(*t)[i-1]*5;
        return t;
    }();
    if(e>=small_limit) throw std::out_of_range("small power of five");
    return (*table)[e];
}
// Every modulus in the supported position range is <= UINT32_MAX, and
// operands are <= UINT32_MAX. Their product fits exactly in uint64_t.
static u64 mulmod(u64 x,u64 y,u64 m) { return x*y%m; }
static u64 invmod(u64 x,u64 m) {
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
static u64 powmod(u64 x,u64 exponent,u64 modulus) {
    u64 result=1%modulus; x%=modulus;
    while(exponent) {
        if(exponent&1) result=mulmod(result,x,modulus);
        x=mulmod(x,x,modulus); exponent>>=1;
    }
    return result;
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
struct BlockStats {
    double factor=0,coefficients=0,real=0,rational=0;
    u64 real_terms=0,real_product_bits=0;
    void add(const BlockStats& o) {
        factor+=o.factor; coefficients+=o.coefficients; real+=o.real; rational+=o.rational;
        real_terms+=o.real_terms; real_product_bits+=o.real_product_bits;
    }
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

// ---------------------------------------------------------------------------
// Real series. For C = B+1,
//   sum_{j>=0} (-1/B)^j / (A + a j) = (B/(C A)) sum_{r>=0} t_r,
//   t_r = prod_{h=1..r} a h / (C (A + a h)),
// the Euler transform; every t_r is positive and t_{r+1} < t_r / C.
static PQT real_bs(u64 A,u64 a,u64 C,u64 lo,u64 hi) {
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
    auto left=real_bs(A,a,C,lo,mid),right=real_bs(A,a,C,mid,hi);
    return {big_product(left.p,right.p),big_product(left.q,right.q),
            big_product(left.t,right.q)+big_product(left.p,right.t)};
}
// floor(2^guard (-1)^(L-1) local_power B^L S/(C A)) for the truncated sum S
// of the t_r, with the scaled remainder certified below 1/64. B^L is passed
// as five_power = 5^(b5 L) and two_shift = b2 L.
static mpz_class real_approx(u64 B,u64 local_power,u64 A,u64 a,u64 length,u64 guard,
                             const mpz_class& five_power,u64 two_shift,BlockStats& stats) {
    const u64 C=B+1;
    const long double logB=std::log2(static_cast<long double>(B));
    const long double logC=std::log2(static_cast<long double>(C));
    const u64 target_bits=bits(local_power)+length*bits(B)+12;
    const u64 geometric_bits=bits(C)-1;
    u64 count=std::max<u64>(1,(target_bits+geometric_bits-1)/geometric_bits);
    const u64 gain=C*A/(a*count);
    const u64 gain_bits=gain ? bits(gain)-1 : 0;
    if(gain_bits) count=std::max<u64>(1,std::min(count,(target_bits+gain_bits-1)/gain_bits));
    const long double alpha=static_cast<long double>(A)/a;
    const long double scale=std::log2(static_cast<long double>(local_power))+length*logB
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
    const mpz_class scale_odd=integer(local_power)*five_power;
    for(;;) {
        auto root=real_bs(A,a,C,0,count);
        // The terms from r = count on sum to at most (P/Q) a count / ((A + a count)(C-1)).
        // After scaling by local_power B^L/(C A) that must be below 1/64.
        const u64 left_bits=bits(scale_odd)+two_shift+bits(root.p)+bits(a*count)+6;
        const u64 right_bits=bits(root.q)+bits(C*A)+bits(A+a*count)+bits(C-1)-4;
        bool certified=left_bits<=right_bits;
        if(!certified) {
            mpz_class error_num=scale_odd*root.p*integer(a*count);
            mpz_mul_2exp(error_num.get_mpz_t(),error_num.get_mpz_t(),bitcount(6+two_shift));
            const mpz_class error_den=root.q*integer(C*A)*integer(A+a*count)*integer(C-1);
            certified=error_num<error_den;
        }
        if(certified) {
            stats.real_terms+=count; stats.real_product_bits+=bits(root.q);
            mpz_class numerator=big_product(scale_odd,root.t);
            if(!(length&1)) numerator=-numerator;            // (-1)^(L-1)
            mpz_mul_2exp(numerator.get_mpz_t(),numerator.get_mpz_t(),bitcount(two_shift+guard));
            return floor_div(numerator,integer(C*A)*root.q);
        }
        count*=2;
    }
}

// ---------------------------------------------------------------------------
// Exact block: local_power * sum_{j<L} (-B)^(L-1-j) / (A + a j), A odd, a a power
// of two, local_power = 5^valuation the largest power of 5 not above the
// largest denominator. The prime 5 is removed by local_power; every other
// prime power enters through its partial-fraction coefficient, computed in
// word arithmetic, and the integer part comes from real_approx.
struct DenominatorPower { std::uint32_t p,q; };
static bool lcm_invariant_checks=false;
static std::atomic<u64> lcm_denominator_checks{0};
struct Block {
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
        if(++count==4) { level.push_back(integer128(packed)); packed=1; count=0; }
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
        if(item.p<=previous || item.p<3 || !(item.p&1) || item.p==5 || item.q<item.p)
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
static Block family_block(u64 B,u64 A,u64 a,u64 length,const mpz_class& five_power,u64 two_shift,
                          const std::vector<u64>& primes,BlockStats& stats) {
    constexpr u64 prime=5;
    if(!A || !(A&1) || a<2 || (a&(a-1)) || !length || B<25)
        throw std::invalid_argument("require odd A, power-of-two a>=2, positive length and B>=25");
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
    for(u64 j=0;j<length;++j) remainder[j]=static_cast<std::uint32_t>(A+a*j);
    for(u64 p:primes) {
        if(p>maximum/p) break;
        u64 first=mulmod((p-A%p)%p,invmod(a,p),p);
        u64 q=1;
        const auto begin=factors.size();
        for(u64 j=first;j<length;j+=p) {
            u64 pv=1;
            while(remainder[j]%p==0) { remainder[j]/=static_cast<std::uint32_t>(p); pv*=p; }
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
    for(u64 j=0;j<length;++j) if(remainder[j]>1) residual.push_back((static_cast<u64>(remainder[j])<<32)|j);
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
    u128 lower_word=0;
    std::vector<Rational> parts;
    std::vector<DenominatorPower> denominator_powers;
    denominator_powers.reserve(powers.size());
    // If k*b+ceil(log2(k)) <=128 for b=bits(maximum), the product of k
    // denominators is <2^(k*b), and the numerator is less than k times
    // that product, so k leaves pack exactly into 128 bits.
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
        const u64 base=(q-B%q)%q;                    // -B modulo q
        const WordModulus modulus(q);
        const auto count=item.end-item.begin;
        // Prefix products recover all inverses with one extended-Euclid call
        // per sufficiently large group.
        const bool batch=count>=4;
        u64 inverse=0;
        if(batch) {
            prefix.resize(count);
            u64 product=1;
            for(auto i=item.begin;i<item.end;++i) {
                prefix[i-item.begin]=static_cast<std::uint32_t>(product);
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
        if(c) {
            denominator_powers.push_back({item.p,item.q});
            if(c<=(UINT64_MAX>>guard)) lower_word+=(c<<guard)/q;
            else lower_word+=(static_cast<u128>(c)<<guard)/q;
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
    // Tail of the block sum below 1/(B-1) <= 1/24, series remainder below 1/64,
    // floors below 1/256: the rounding below recovers the integer part.
    mpz_class approx=real_approx(B,local_power,A,a,length,guard,five_power,two_shift,stats);
    mpz_class correction=approx-lower+(mpz_class(1)<<bitcount(guard-1));
    mpz_fdiv_q_2exp(correction.get_mpz_t(),correction.get_mpz_t(),bitcount(guard));
    stats.real+=elapsed(start); start=Clock::now();
    Rational result=rational_tree(std::move(parts));
    result.n+=big_product(correction,result.d);
    check_denominator_support(result.d,denominator_powers);
    stats.rational+=elapsed(start);
    return {std::move(result),local_valuation,std::move(denominator_powers)};
}

// ---------------------------------------------------------------------------
// Nodes and the exact LCM merge.
struct Node {
    mpz_class n=0,d=1;          // value (n/d) 2^e2 5^e5; d odd, possibly divisible by 5 in fused groups
    i64 e2=0,e5=0;
    std::vector<DenominatorPower> support;
};
template<class Pow5>
static Node merge_nodes(Node left,Node right,Pow5&& pow5) {
    std::vector<DenominatorPower> support;
    support.reserve(left.support.size()+right.support.size());
    std::vector<std::uint32_t> common;
    common.reserve(std::min(left.support.size(),right.support.size()));
    std::size_t li=0,ri=0;
    while(li<left.support.size() || ri<right.support.size()) {
        if(ri==right.support.size() ||
           (li<left.support.size() && left.support[li].p<right.support[ri].p))
            support.push_back(left.support[li++]);
        else if(li==left.support.size() || right.support[ri].p<left.support[li].p)
            support.push_back(right.support[ri++]);
        else {
            const auto l=left.support[li++],r=right.support[ri++];
            common.push_back(std::min(l.q,r.q));
            support.push_back({l.p,std::max(l.q,r.q)});
        }
    }
    const mpz_class g=denominator_product(common);
    mpz_class dl,dr;
    exact_quotient(dl,left.d,g);
    exact_quotient(dr,right.d,g);
    const i64 e2=std::min(left.e2,right.e2),e5=std::min(left.e5,right.e5);
    auto aligned=[&](const mpz_class& n,const mpz_class& cofactor,i64 x2,i64 x5) {
        mpz_class v=big_product(n,cofactor);
        if(x5) v=big_product(v,pow5(static_cast<u64>(x5)));
        if(x2) mpz_mul_2exp(v.get_mpz_t(),v.get_mpz_t(),bitcount(static_cast<u64>(x2)));
        return v;
    };
    Node out;
    out.n=aligned(left.n,dr,left.e2-e2,left.e5-e5);
    out.n+=aligned(right.n,dl,right.e2-e2,right.e5-e5);
    out.d=big_product(left.d,dr);
    out.e2=e2; out.e5=e5;
    out.support=std::move(support);
    check_denominator_support(out.d,out.support);
    return out;
}
// floor(2^G frac(value)) for one node.
static mpz_class finish_node(Node node,u64 G) {
    mpz_class numerator=std::move(node.n),denominator=std::move(node.d);
    if(node.e5>0) numerator=big_product(numerator,power(5,static_cast<u64>(node.e5)));
    else if(node.e5<0) denominator=big_product(denominator,power(5,static_cast<u64>(-node.e5)));
    if(node.e2>0) mpz_mul_2exp(numerator.get_mpz_t(),numerator.get_mpz_t(),bitcount(static_cast<u64>(node.e2)));
    else if(node.e2<0) mpz_mul_2exp(denominator.get_mpz_t(),denominator.get_mpz_t(),bitcount(static_cast<u64>(-node.e2)));
    floor_remainder(numerator,numerator,denominator);
    mpz_mul_2exp(numerator.get_mpz_t(),numerator.get_mpz_t(),bitcount(G));
    mpz_class value;
    mpz_fdiv_q(value.get_mpz_t(),numerator.get_mpz_t(),denominator.get_mpz_t());
    return value;
}

#include "decimal_extract_workers.hpp"

// The seven series.
struct Family {
    u64 A,a;          // denominators A + a t
    int sign;
    i64 c2,c5;        // coefficient sign 2^c2 5^c5 (of 10^n)
};
struct Group {
    const char* name;
    u64 B; unsigned b2,b5;   // B = 2^b2 5^b5
    std::vector<Family> families;
};
static std::vector<Group> make_groups() {
    std::vector<Group> groups;
    // 16 arctan(1/5) = (16/5) sum (-1/25)^t/(2t+1)
    groups.push_back({"5",25,0,2,{{1,2,+1,4,-1}}});
    // -4 arctan(1/41): 4 Im(z^r) (-1/640000)^t/(4t+r), Im z = -1/40, Im z^2 = 1/800, Im z^3 = -1/32000;
    // for r = 2 the factor 1/2 of 1/(4t+2) is moved into the coefficient.
    groups.push_back({"41",640000,10,4,{{1,4,-1,-1,-1},{1,2,+1,-4,-2},{3,4,-1,-6,-3}}});
    // 8 arctan(1/99): 8 Im(w^r) (-1/25000000)^t/(4t+r), Im w = 1/100, Im w^2 = 2/10^4, Im w^3 = 2/10^6.
    groups.push_back({"99",25000000,6,8,{{1,4,+1,1,-2},{1,2,+1,-1,-4},{3,4,+1,-2,-6}}});
    return groups;
}
static i64 e2_of(const Group& g,const Family& f,u64 n,u64 t) {
    return static_cast<i64>(n)+f.c2-static_cast<i64>(g.b2)*static_cast<i64>(t);
}
static i64 e5_of(const Group& g,const Family& f,u64 n,u64 t) {
    return static_cast<i64>(n)+f.c5-static_cast<i64>(g.b5)*static_cast<i64>(t);
}
// Is 2^X 5^Y < 1? Uses 2.3219 < log2 5 < 2.3220.
static bool below_one(i64 X,i64 Y) {
    if(X<=0 && Y<=0) return X<0 || Y<0;
    if(X>=0 && Y>=0) return false;
    if(Y>0) return static_cast<i128>(23220)*Y<static_cast<i128>(-10000)*X;
    return static_cast<i128>(10000)*X<static_cast<i128>(-23219)*Y;
}
// The least t_end such that the first omitted term, at t_end+1, is below
// 2^-(G+3) in absolute value. The terms alternate and decrease, so the whole
// tail is below that bound. The denominator (>= 1) is dropped.
static u64 family_cutoff(const Group& g,const Family& f,u64 n,u64 G) {
    auto ok=[&](u64 t) { return below_one(e2_of(g,f,n,t+1)+static_cast<i64>(G)+3,e5_of(g,f,n,t+1)); };
    const long double l5=std::log2(5.0L);
    const long double estimate=(static_cast<long double>(n)+f.c2+G+3+l5*(static_cast<long double>(n)+f.c5))
                               /(g.b2+l5*g.b5)-1;
    u64 t=estimate>3 ? static_cast<u64>(estimate)-3 : 0;
    while(!ok(t)) ++t;
    while(t && ok(t-1)) --t;
    return t;
}
static unsigned floor_log5(u64 x) { unsigned e=0; while(x>=5) { x/=5; ++e; } return e; }
// The first t (at most t_end+1) at which a term may have a negative power of
// 2 or of 5 once the factor 5 of its denominator is cancelled.
static u64 word_limit(const Group& g,const Family& f,u64 n,u64 t_end) {
    auto good=[&](u64 t) {
        return e2_of(g,f,n,t)>=0 && e5_of(g,f,n,t)>=static_cast<i64>(floor_log5(f.A+f.a*t));
    };
    u64 lo=0,hi=t_end+1;                      // good is true then false on [0, t_end+1]
    if(good(hi)) return hi;
    while(lo<hi) { const u64 mid=lo+(hi-lo)/2; if(good(mid)) lo=mid+1; else hi=mid; }
    return lo;
}

// ---------------------------------------------------------------------------
// Core of one argument: the terms t in [t_lo, t_hi) of all its series.
struct GroupStats {
    u64 last_terms=0;
    BlockStats blocks;
    double core=0,blocks_wall=0,merges=0,finish=0;
    u64 nblocks=0,pieces=0,t_lo=0,t_hi=0,block_length=0,core_terms=0;
};
struct CoreValue { mpz_class value=0; u64 pieces=0; };
static CoreValue group_core(const Group& g,u64 n,u64 G,u64 t_lo,u64 t_hi,u64 length,unsigned threads,
                            u64 wanted_pieces,GroupStats& gs,const std::function<void()>& blocks_done) {
    CoreValue out;
    gs.t_lo=t_lo; gs.t_hi=t_hi; gs.block_length=length;
    if(t_lo>=t_hi) { if(blocks_done) blocks_done(); return out; }
    gs.core_terms+=(t_hi-t_lo)*g.families.size();
    struct Span { u64 lo,hi; };
    std::vector<Span> spans;
    for(u64 hi=t_hi;hi>t_lo;) {
        const u64 lo=hi-std::min(hi-t_lo,length);
        spans.push_back({lo,hi}); hi=lo;
    }
    u64 maximum=0;
    for(const auto& f:g.families) maximum=std::max(maximum,f.A+f.a*(t_hi-1));
    if(maximum>UINT32_MAX) throw std::overflow_error("denominator exceeds the word range");
    const auto primes=primes_to(isqrt(maximum));
    std::map<u64,mpz_class> five_powers;      // 5^(b5 L) for every span length L
    for(const auto& s:spans) five_powers.emplace(s.hi-s.lo,mpz_class());
    for(auto& item:five_powers) item.second=power(5,static_cast<u64>(g.b5)*item.first);
    auto start=Clock::now();
    std::vector<Node> nodes(spans.size());
    std::vector<BlockStats> local(spans.size());
    const auto small_power=[](u64 e) -> const mpz_class& { return small_five(e); };
    parallel_for(spans.size(),threads,[&](std::size_t i) {
        const u64 lo=spans[i].lo,hi=spans[i].hi,len=hi-lo;
        Node merged;
        bool have=false;
        for(const auto& f:g.families) {
            Block block=family_block(g.B,f.A+f.a*lo,f.a,len,five_powers.at(len),static_cast<u64>(g.b2)*len,primes,local[i]);
            // sum_{t in [lo,hi)} (-1)^t B^-t/D_t = (-1)^(hi-1) B^-(hi-1) value/local_power
            Node node;
            node.n=std::move(block.value.n); node.d=std::move(block.value.d);
            if((f.sign<0)!=static_cast<bool>((hi-1)&1)) node.n=-node.n;
            node.e2=e2_of(g,f,n,hi-1);
            node.e5=e5_of(g,f,n,hi-1)-static_cast<i64>(block.valuation);
            node.support=std::move(block.denominator_powers);
            if(have) merged=merge_nodes(std::move(merged),std::move(node),small_power);
            else { merged=std::move(node); have=true; }
        }
        nodes[i]=std::move(merged);
    });
    for(const auto& item:local) gs.blocks.add(item);
    gs.nblocks+=spans.size()*g.families.size();
    gs.blocks_wall+=elapsed(start);
    if(blocks_done) blocks_done();
    start=Clock::now();
    std::map<u64,mpz_class> carried;          // powers of 5 used at the previous level
    const u64 wanted=std::max<u64>(1,wanted_pieces);
    while(nodes.size()>wanted && nodes.size()>1) {
        const std::size_t pairs=nodes.size()/2;
        auto gap=[&](std::size_t i) {
            const i64 x=nodes[2*i].e5,y=nodes[2*i+1].e5;
            return static_cast<u64>(x>y ? x-y : y-x);
        };
        std::vector<u64> needed;
        for(std::size_t i=0;i<pairs;++i) {
            const u64 e=gap(i);
            if(e>=small_limit && !carried.count(e)) needed.push_back(e);
        }
        std::sort(needed.begin(),needed.end());
        needed.erase(std::unique(needed.begin(),needed.end()),needed.end());
        std::vector<mpz_class> fresh(needed.size());
        parallel_for(needed.size(),threads,[&](std::size_t i) {
            const u64 e=needed[i];
            auto half=(e&1) ? carried.end() : carried.find(e/2);
            if(half!=carried.end()) fresh[i]=big_product(half->second,half->second);
            else fresh[i]=power(5,e);
        });
        std::map<u64,mpz_class> level;
        for(std::size_t i=0;i<needed.size();++i) level.emplace(needed[i],std::move(fresh[i]));
        for(std::size_t i=0;i<pairs;++i) {
            const u64 e=gap(i);
            if(e>=small_limit && !level.count(e)) level.emplace(e,carried.at(e));
        }
        const auto lookup=[&](u64 e) -> const mpz_class& { return e<small_limit ? small_five(e) : level.at(e); };
        std::vector<Node> next((nodes.size()+1)/2);
        parallel_for(pairs,threads,[&](std::size_t i) {
            next[i]=merge_nodes(std::move(nodes[2*i]),std::move(nodes[2*i+1]),lookup);
        });
        if(nodes.size()&1) next.back()=std::move(nodes.back());
        nodes.swap(next);
        carried.swap(level);
    }
    carried.clear();
    gs.merges+=elapsed(start);
    start=Clock::now();
    std::vector<mpz_class> values(nodes.size());
    parallel_for(nodes.size(),threads,[&](std::size_t i) { values[i]=finish_node(std::move(nodes[i]),G); });
    for(const auto& v:values) out.value+=v;
    out.pieces=values.size();
    gs.pieces+=out.pieces;
    gs.finish+=elapsed(start);
    return out;
}

// ---------------------------------------------------------------------------
static bool streaming=false;
static bool overlap_series=true;
static void release_scratch(u64 span) {
#ifdef USE_FLINT
    // The memory-oriented stream discards transform scratch after large
    // tasks. In speed mode each worker can reuse it until thread exit.
    if(streaming && !speed_mode && span>=65536) flint_cleanup();
#else
    (void)span;
#endif
}
#include "decimal_extract_fused_core.hpp"
#include "decimal_extract_euler5.hpp"

static CoreValue compute_group(const Group& g,u64 n,u64 G,u64 lo,u64 hi,u64 length,
                               unsigned threads,u64 pieces,GroupStats& gs,
                               const std::function<void()>& done) {
    if(!classic && streaming && g.B==25)
        return euler5::evaluate(g,n,G,lo,hi,length,threads,pieces,gs,done);
    const auto evaluate=(!classic && g.families.size()==3) ? fused::evaluate : group_core;
    return evaluate(g,n,G,lo,hi,length,threads,pieces,gs,done);
}

// Word terms.
#include "decimal_extract_direct_words.hpp"
#include "decimal_extract_radix.hpp"
static bool use_radix=false;

// One pass at guard G.
struct Stats {
    u64 radix_m=0,radix_s=0,radix_r=0,radix_chunks=0;
    u64 passes=0,guard=0,terms=0,word_terms=0,word_errors=0,core_errors=0;
    double pre=0,word=0,core=0,total=0;
    unsigned threads=1;
    u64 finish_nodes=1;
    u64 finish_group[3]={0,0,0};      // per-series override of finish_nodes
    u64 block_length[3]={0,0,0};
    GroupStats groups[3];
};
static u64 default_block_length(std::size_t group,u64 R) {
    if(!classic && streaming) return group==0 ? 384 : 64;
    if(!classic && group!=0) return 256;
    const u64 logarithm=std::max<u64>(1,bits(R));
    u64 root=isqrt(logarithm); if(root*root<logarithm) ++root;
    const u64 theory=(R+(1ULL<<root)-1)>>root;
#ifdef USE_FLINT
    static const u64 target[3]={1ULL<<17,1ULL<<13,1ULL<<14};
#else
    static const u64 target[3]={1ULL<<16,1ULL<<13,1ULL<<13};
#endif
    return std::max<u64>(1,std::min(theory,target[group]));
}
struct Range { u64 t_lo,t_hi; std::vector<u64> t_end; };
static std::vector<Range> core_ranges(const std::vector<Group>& groups,u64 n,u64 G) {
    std::vector<Range> ranges;
    for(const auto& g:groups) {
        Range r{UINT64_MAX,0,{}};
        for(const auto& f:g.families) {
            const u64 t_end=family_cutoff(g,f,n,G);
            r.t_end.push_back(t_end);
            r.t_lo=std::min(r.t_lo,word_limit(g,f,n,t_end));
            r.t_hi=std::max(r.t_hi,t_end+1);
        }
        ranges.push_back(std::move(r));
    }
    return ranges;
}
static mpz_class attempt(u64 N,u64 G,Stats& stats) {
    const u64 n=N-1;
    auto start=Clock::now();
    const auto groups=make_groups();
    const auto ranges=core_ranges(groups,n,G);
    const unsigned threads=std::max(1u,stats.threads);
#ifdef USE_FLINT
    flint_set_num_threads(static_cast<int>(threads));
#endif
    if(!classic && threads>1) workers().grow(threads);
    stats.pre+=elapsed(start);
    if(use_radix) {
        start=Clock::now();
        auto result=radix::attempt(N,G,threads);
        stats.radix_m=result.m; stats.radix_s=result.s;
        stats.radix_r=result.r; stats.radix_chunks=result.chunks;
        stats.core_errors+=result.errors;
        stats.terms+=result.m+(result.chunks-1)*result.s+result.chunks*result.r;
        stats.core+=elapsed(start);
        return std::move(result.acc);
    }

    // Word terms t < t_lo of every series.
    start=Clock::now();
    const unsigned limbs=static_cast<unsigned>((G+63)/64);
    const bool fast=limbs<=WordAccumulator::maximum_limbs;
    struct Task { std::size_t group,family; u64 lo,hi; };
    std::vector<Task> tasks;
    // Keep only O(threads) word-task descriptors on the streamed path.
    const u64 chunk=streaming ? std::max<u64>(1ULL<<14,(n+threads*8-1)/(threads*8)) : 1ULL<<16;
    for(std::size_t gi=0;gi<groups.size();++gi)
        for(std::size_t fi=0;fi<groups[gi].families.size();++fi)
            for(u64 lo=0;lo<ranges[gi].t_lo;lo+=chunk)
                tasks.push_back({gi,fi,lo,std::min(ranges[gi].t_lo,lo+chunk)});
    struct Part {
        WordAccumulator fixed; mpz_class slow=0; u64 terms=0,errors=0;
        explicit Part(unsigned l):fixed(l) {}
    };
    std::vector<Part> parts(tasks.size(),Part(fast ? limbs : 1));
    parallel_for(tasks.size(),threads,[&](std::size_t k) {
        const Task& task=tasks[k];
        const Group& g=groups[task.group];
        const Family& f=g.families[task.family];
        Part& part=parts[k];
#if defined(__AVX2__)
        const bool batched=fast && vector_words;
        WordBatch batch(batched ? limbs : 1);
        std::uint32_t moduli[WordBatch::lanes],twos[WordBatch::lanes],fives[WordBatch::lanes],signs[WordBatch::lanes];
        unsigned filled=0;
#endif
        for(u64 t=task.lo;t<task.hi;++t) {
            u64 u=f.A+f.a*t,v=0;
            while(u%5==0) { u/=5; ++v; }
            ++part.terms;
            if(u==1) continue;
            const i64 x=e2_of(g,f,n,t),y=e5_of(g,f,n,t)-static_cast<i64>(v);
            if(x<0 || y<0) throw std::logic_error("word term with a negative exponent");
            const bool minus=(f.sign<0)!=static_cast<bool>(t&1);
            if(fast && u<(1ULL<<31)) {
#if defined(__AVX2__)
                if(batched && x<(1LL<<32) && y<(1LL<<32)) {
                    moduli[filled]=static_cast<std::uint32_t>(u);
                    twos[filled]=static_cast<std::uint32_t>(x);
                    fives[filled]=static_cast<std::uint32_t>(y);
                    signs[filled]=minus ? 1 : 0;
                    if(++filled==WordBatch::lanes) { batch.add(moduli,twos,fives,signs); filled=0; }
                } else
#endif
                {
                    const u64 residue=two_five_residue(static_cast<u64>(x),static_cast<u64>(y),static_cast<std::uint32_t>(u));
                    if(residue) part.fixed.add(residue,static_cast<std::uint32_t>(u),minus);
                }
            } else {
                // Exact floor of residue * 2^G / u.
                const u64 residue=mulmod(powmod(2,static_cast<u64>(x),u),powmod(5,static_cast<u64>(y),u),u);
                if(residue) {
                    mpz_class q=integer(residue);
                    mpz_mul_2exp(q.get_mpz_t(),q.get_mpz_t(),bitcount(G));
                    mpz_fdiv_q_ui(q.get_mpz_t(),q.get_mpz_t(),static_cast<unsigned long>(u));
                    if(minus) part.slow-=q; else part.slow+=q;
                }
            }
            ++part.errors;
        }
#if defined(__AVX2__)
        if(batched) {
            for(unsigned i=0;i<filled;++i) {
                const u64 residue=two_five_residue(twos[i],fives[i],moduli[i]);
                if(residue) part.fixed.add(residue,moduli[i],signs[i]!=0);
            }
            batch.flush(part.fixed);
        }
#endif
    });
    mpz_class acc=0;
    {
        WordAccumulator fixed(fast ? limbs : 1);
        for(const auto& part:parts) {
            fixed.absorb(part.fixed); acc+=part.slow;
            stats.terms+=part.terms; stats.word_terms+=part.terms; stats.word_errors+=part.errors;
        }
        if(fast) { acc+=fixed.total(G); ++stats.word_errors; }
    }
    stats.word+=elapsed(start);

    // Cores, largest first. With several threads the next core starts once
    // the previous one has built its blocks.
    start=Clock::now();
    const std::size_t order[3]={1,0,2};
    std::vector<CoreValue> cores(groups.size());
    auto run_group=[&](std::size_t gi,const std::function<void()>& done) {
        const Range& r=ranges[gi];
        const u64 length=stats.block_length[gi] ? stats.block_length[gi] : default_block_length(gi,r.t_hi>r.t_lo ? r.t_hi-r.t_lo : 1);
        const auto started=Clock::now();
        const u64 pieces=stats.finish_group[gi] ? stats.finish_group[gi] : stats.finish_nodes;
        const u64 before=stats.groups[gi].core_terms;
        cores[gi]=compute_group(groups[gi],n,G,r.t_lo,r.t_hi,length,threads,pieces,stats.groups[gi],done);
        stats.groups[gi].last_terms=stats.groups[gi].core_terms-before;
        stats.groups[gi].core+=elapsed(started);
    };
    if(threads>1 && overlap_series) {
        std::mutex gate_mutex;
        std::condition_variable gate;
        std::vector<char> open(groups.size(),0);
        auto release=[&](std::size_t k) {
            { std::lock_guard<std::mutex> lock(gate_mutex); open[k]=1; }
            gate.notify_all();
        };
        std::vector<std::exception_ptr> failures(groups.size());
        auto run=[&](std::size_t k) {
            try { run_group(order[k],[&release,k]() { release(k); }); }
            catch(...) { failures[k]=std::current_exception(); }
            release(k);
        };
        std::vector<std::thread> workers;
        for(std::size_t k=1;k<groups.size();++k) workers.emplace_back([&,k]() {
            { std::unique_lock<std::mutex> lock(gate_mutex); gate.wait(lock,[&]() { return open[k-1]!=0; }); }
            run(k);
        });
        run(0);
        for(auto& worker:workers) worker.join();
        for(auto& failure:failures) if(failure) std::rethrow_exception(failure);
    } else {
        for(std::size_t k=0;k<groups.size();++k) run_group(order[k],nullptr);
    }
    for(std::size_t gi=0;gi<groups.size();++gi) {
        acc+=cores[gi].value;
        stats.core_errors+=cores[gi].pieces;
        stats.terms+=stats.groups[gi].last_terms;
    }
    stats.core+=elapsed(start);
    reduce(acc,G);
    return acc;
}
// The window starting at position N, certified: |10^(N-1) pi - z - A/2^G| < E/2^G
// for an integer z, E = word floors + core floors + 1 (the seven tails), and
// the window is returned only if the interval lies inside one decimal cell.
static std::string extract(u64 N,u64 initial_guard,Stats& stats) {
    auto start=Clock::now(); u64 G=initial_guard;
    for(;;) {
        const u64 prior_words=stats.word_errors,prior_cores=stats.core_errors;
        ++stats.passes; stats.guard=G;
        auto A=attempt(N,G,stats);
        mpz_class scale; mpz_ui_pow_ui(scale.get_mpz_t(),10,12);
        mpz_class unit=mpz_class(1)<<bitcount(G),digit,remainder;
        mpz_class numerator=A*scale;
        mpz_fdiv_qr(digit.get_mpz_t(),remainder.get_mpz_t(),numerator.get_mpz_t(),unit.get_mpz_t());
        mpz_class error=integer(stats.word_errors-prior_words+stats.core_errors-prior_cores+1);
        mpz_class margin=scale*error;
        if(remainder>margin && unit-remainder>margin) {
            stats.total=elapsed(start); auto result=digit.get_str();
            return std::string(12-result.size(),'0')+result;
        }
        if(G>100000000) throw std::overflow_error("certificate guard range");
        G*=2;
    }
}

// ---------------------------------------------------------------------------
// Self-tests.
static void selftest() {
    workers().grow(4);
    lcm_invariant_checks=true;
    const auto groups=make_groups();
    // 1. The seven series sum to pi.
    {
        long double total=0;
        for(const auto& g:groups) for(const auto& f:g.families) {
            long double s=0,w=1;
            for(u64 t=0;t<40;++t) { s+=w/(f.A+f.a*t); w/=-static_cast<long double>(g.B); }
            total+=f.sign*std::ldexp(std::pow(5.0L,static_cast<long double>(f.c5)),static_cast<int>(f.c2))*s;
        }
        const long double pi=3.14159265358979323846264338327950288L;
        if(std::fabs(total-pi)>1e-17L) throw std::runtime_error("the seven series do not sum to pi");
    }
    // 2. Exact blocks against rational arithmetic.
    std::mt19937_64 rng(20261201);
    for(unsigned k:{1u,7u,32u,63u,64u,65u,137u,1023u}) {
        mpz_class p=power(5,k);
        for(int sign:{-1,1}) {
            mpz_class x=sign*(power(3,2*k)+1);
            if(fused::shifted_product(x,p,k)!=((x*p)>>k))
                throw std::runtime_error("shifted product mismatch");
        }
    }
    unsigned blocks=0;
    for(const auto& g:groups) for(u64 a:{2ULL,4ULL}) for(unsigned i=0;i<40;++i) {
        const u64 A=i<6 ? 2*i+1 : 2*(rng()%20000)+1;
        const u64 length=1+rng()%60;
        BlockStats bs;
        const mpz_class five=power(5,static_cast<u64>(g.b5)*length);
        auto actual=family_block(g.B,A,a,length,five,static_cast<u64>(g.b2)*length,
                                 primes_to(isqrt(A+a*(length-1))),bs);
        mpq_class expected=0;
        for(u64 j=0;j<length;++j) {
            mpz_class weight; mpz_ui_pow_ui(weight.get_mpz_t(),static_cast<unsigned long>(g.B),static_cast<unsigned long>(length-1-j));
            if((length-1-j)&1) weight=-weight;
            expected+=mpq_class(weight,integer(A+a*j));
        }
        expected*=power(5,actual.valuation);
        if(actual.value.n*expected.get_den()!=actual.value.d*expected.get_num())
            throw std::runtime_error("exact block mismatch");
        ++blocks;
    }
    // Test both the fused numerator and the exact LCM, including odd
    // block lengths, large indices and a non-dyadic final merge.
    unsigned fused_checks=0;
    for(bool fast:{false,true}) for(const auto& g:groups) if(g.families.size()==3) {
        speed_mode=fast;
        const fused::Plan plan(g,1024);
        for(u64 lo:{0ULL,1ULL,19ULL,125ULL,99999ULL,90000000ULL,1073741200ULL})
            for(u64 len:{2ULL,3ULL,9ULL,65ULL,256ULL,513ULL}) {
                const u64 mid=lo+len/2,hi=lo+len;
                auto merged=plan.merge(plan.block(lo,mid),plan.block(mid,hi),lo,mid,hi);
                mpz_class d=1;
                mpq_class value=0;
                for(u64 i=lo;i<hi;++i) {
                    value*=-static_cast<long>(g.B);
                    for(const auto& f:g.families) {
                        const auto denominator=static_cast<unsigned long>(f.A+f.a*i);
                        mpz_lcm_ui(d.get_mpz_t(),d.get_mpz_t(),denominator);
                        mpz_class num=power(5,f.c5-g.families.back().c5);
                        num<<=bitcount(f.c2-g.families.back().c2);
                        if(f.sign<0) num=-num;
                        mpq_class fraction(num,integer(denominator));
                        fraction.canonicalize();
                        value+=fraction;
                    }
                }
                if(merged.d!=d || merged.n*value.get_den()!=d*value.get_num())
                    throw std::runtime_error("fused LCM or numerator mismatch");
                ++fused_checks;
            }
    }
    speed_mode=false;
    // 3. Cores against rational arithmetic, several block lengths and pieces.
    unsigned cores=0;
    for(u64 n:{0ULL,1ULL,7ULL,40ULL,123ULL,400ULL}) for(u64 G:{64ULL,200ULL}) {
        const auto ranges=core_ranges(groups,n,G);
        for(std::size_t gi=0;gi<groups.size();++gi) {
            const auto& g=groups[gi];
            const Range& r=ranges[gi];
            mpq_class total=0;
            for(const auto& f:g.families) for(u64 t=r.t_lo;t<r.t_hi;++t) {
                const i64 x=e2_of(g,f,n,t),y=e5_of(g,f,n,t);
                mpz_class num=1,den=integer(f.A+f.a*t);
                if(x>=0) num<<=bitcount(static_cast<u64>(x)); else den<<=bitcount(static_cast<u64>(-x));
                if(y>=0) num*=power(5,static_cast<u64>(y)); else den*=power(5,static_cast<u64>(-y));
                if((f.sign<0)!=static_cast<bool>(t&1)) num=-num;
                total+=mpq_class(num,den);
            }
            total.canonicalize();
            mpz_class frac_num;
            mpz_fdiv_r(frac_num.get_mpz_t(),total.get_num_mpz_t(),total.get_den_mpz_t());
            frac_num<<=bitcount(G);
            mpz_class expected;
            mpz_fdiv_q(expected.get_mpz_t(),frac_num.get_mpz_t(),total.get_den_mpz_t());
            for(u64 length:{1ULL,2ULL,3ULL,7ULL,1000ULL}) for(unsigned threads:{1u,3u}) {
                GroupStats gs;
                auto value=compute_group(g,n,G,r.t_lo,r.t_hi,length,threads,1,gs,nullptr);
                if(value.value!=expected) throw std::runtime_error("core value mismatch");
                ++cores;
            }
            // Separate pieces: the sum of K floors is below the floor of the
            // sum by 0..K-1 units modulo 2^G.
            GroupStats gs;
            auto pieces=compute_group(g,n,G,r.t_lo,r.t_hi,2,1,4,gs,nullptr);
            mpz_class difference=expected-pieces.value;
            reduce(difference,G);
            if(difference>=integer(std::max<u64>(1,pieces.pieces)))
                throw std::runtime_error("pieces outside their floor error");
            ++cores;
        }
    }
    // 4. Word kernel against the scalar residue.
    u64 batch_checks=0;
#if defined(__AVX2__)
    for(unsigned limbs:{1u,3u,6u,16u}) for(unsigned round=0;round<400;++round) {
        std::uint32_t moduli[WordBatch::lanes],twos[WordBatch::lanes],fives[WordBatch::lanes],signs[WordBatch::lanes];
        for(unsigned i=0;i<WordBatch::lanes;++i) {
            const unsigned width=2+static_cast<unsigned>(rng()%(round&1 ? 30 : 24));
            u64 u=(rng()%(1ULL<<width))|1;
            if(u<3) u=3;
            if(round%16==1 && i<4) u=i&1 ? 3 : 2147483647ULL;
            if(round%16==0 && i<4) u=i&1 ? 3 : (1u<<25)-1;
            moduli[i]=static_cast<std::uint32_t>(u);
            twos[i]=round%16==3 ? 0 : static_cast<std::uint32_t>(rng()%(1ULL<<(1+rng()%31)));
            fives[i]=round%16==5 ? 0 : static_cast<std::uint32_t>(rng()%(1ULL<<(1+rng()%31)));
            if(round==0) twos[i]=fives[i]=0;
            if(round==2) twos[i]=fives[i]=UINT32_MAX;
            signs[i]=static_cast<std::uint32_t>(rng()&1);
        }
        WordAccumulator scalar(limbs),vector(limbs);
        for(unsigned i=0;i<WordBatch::lanes;++i) {
            const u64 residue=two_five_residue(twos[i],fives[i],moduli[i]);
            if(residue!=mulmod(powmod(2,twos[i],moduli[i]),powmod(5,fives[i],moduli[i]),moduli[i]))
                throw std::runtime_error("scalar residue mismatch");
            if(residue) scalar.add(residue,moduli[i],signs[i]!=0);
        }
        WordBatch batch(limbs);
        batch.add(moduli,twos,fives,signs);
        batch.flush(vector);
        if(scalar.total(64ULL*limbs)!=vector.total(64ULL*limbs)) throw std::runtime_error("vector word kernel mismatch");
        batch_checks+=WordBatch::lanes;
    }
#endif
    // 5. Cross-check against the original direct extractor with scalar words.
    std::vector<u64> positions;
    for(u64 N=1;N<=300;++N) positions.push_back(N);
    for(unsigned i=0;i<150;++i) positions.push_back(301+rng()%2700);
    unsigned windows=0;
    for(std::size_t i=0;i<positions.size();++i) {
        const u64 N=positions[i];
        Stats stats;
        stats.threads=i%3==2 ? 4 : 1;
        stats.finish_nodes=i%3==1 ? 3 : 1;
        if(i%5==4) for(u64& b:stats.block_length) b=1+rng()%9;
        const std::string window=extract(N,i%7==6 ? 8 : 192,stats);
        classic=true;
        vector_words=false;
        Stats original;
        const auto expected=extract(N,192,original);
        vector_words=true;
        classic=false;
        if(window!=expected) throw std::runtime_error("window mismatch at "+std::to_string(N));
        ++windows;
    }
    // Check non-dyadic carries, alternate cancellation, guard retries,
    // and both the padded and ordinary Gaussian projections.
    unsigned stream_checks=0,radix_checks=0;
    for(u64 N:{1ULL,2ULL,50ULL,181ULL,999ULL,1024ULL,1025ULL,1026ULL,
               1099ULL,2346ULL,4096ULL,9999ULL,10000ULL,12345ULL,100000ULL}) {
        Stats reference;
        const auto expected=extract(N,192,reference);
        for(bool fast:{false,true}) for(bool edges:{false,true}) for(unsigned i=0;i<4;++i) {
            speed_mode=fast; streaming=true; fused::edges=edges;
            Stats s;
            s.threads=i%2?4:1;
            s.finish_nodes=1+i;
            if(i) for(u64& size:s.block_length) size=1+rng()%23;
            if(extract(N,i==1?8:96,s)!=expected || (i==1 && s.passes<2))
                throw std::runtime_error("stream mismatch at "+std::to_string(N));
            ++stream_checks;
        }
        speed_mode=false; streaming=false; fused::edges=false; use_radix=true;
        Stats s;
        s.threads=radix_checks%2 ? 1:4;
        if(extract(N,N==999?8:96,s)!=expected || (N==999 && s.passes<2))
            throw std::runtime_error("radix mismatch at "+std::to_string(N));
        use_radix=false;
        ++radix_checks;
    }
    std::cout<<"{\"selftest\":\"PASS\",\"exact_blocks\":"<<blocks<<",\"fused_blocks\":"<<fused_checks<<",\"core_cases\":"<<cores
             <<",\"stream_checks\":"<<stream_checks<<",\"radix_checks\":"<<radix_checks
             <<",\"lcm_checks\":"<<lcm_denominator_checks.load()<<",\"word_batch_terms\":"<<batch_checks
             <<",\"windows\":"<<windows<<"}\n";
    lcm_invariant_checks=false;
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
        if(argc==2 && std::string(argv[1])=="--selftest") { selftest(); return 0; }
        if(argc<2) throw std::invalid_argument("usage: three_term POSITION [--speed|--stream|--radix|--classic] [--edges] [--timing] [--threads=T] [--finish-nodes=K] [--finish5=K] [--finish41=K] [--finish99=K] [--guard=N] [--block5=N] [--block41=N] [--block99=N] [--scalar-words] [--series-in-turn]");
        const u64 N=parse_cli_number(argv[1],1,500000000,"position outside 1..500000000");
        Stats stats;
        u64 guard=0;
        bool timing=false;
        for(int j=2;j<argc;++j) {
            const std::string option=argv[j];
            if(option=="--timing") timing=true;
            else if(option=="--classic") classic=true;
            else if(option=="--edges") fused::edges=true;
            else if(option=="--radix") use_radix=true;
            else if(option=="--stream") streaming=true;
            else if(option=="--speed") speed_mode=streaming=true;
            else if(option=="--scalar-words") vector_words=false;
            else if(option=="--series-in-turn") overlap_series=false;
            else if(option.rfind("--threads=",0)==0)
                stats.threads=static_cast<unsigned>(parse_cli_number(option.substr(10),1,256,"threads outside 1..256"));
            else if(option.rfind("--finish-nodes=",0)==0)
                stats.finish_nodes=parse_cli_number(option.substr(15),1,65536,"finish nodes outside 1..65536");
            else if(option.rfind("--guard=",0)==0)
                guard=parse_cli_number(option.substr(8),1,100000000,"guard outside 1..100000000");
            else if(option.rfind("--finish5=",0)==0)
                stats.finish_group[0]=parse_cli_number(option.substr(10),1,65536,"finish nodes outside 1..65536");
            else if(option.rfind("--finish41=",0)==0)
                stats.finish_group[1]=parse_cli_number(option.substr(11),1,65536,"finish nodes outside 1..65536");
            else if(option.rfind("--finish99=",0)==0)
                stats.finish_group[2]=parse_cli_number(option.substr(11),1,65536,"finish nodes outside 1..65536");
            else if(option.rfind("--block5=",0)==0)
                stats.block_length[0]=parse_cli_number(option.substr(9),1,500000000,"block outside 1..500000000");
            else if(option.rfind("--block41=",0)==0)
                stats.block_length[1]=parse_cli_number(option.substr(10),1,500000000,"block outside 1..500000000");
            else if(option.rfind("--block99=",0)==0)
                stats.block_length[2]=parse_cli_number(option.substr(10),1,500000000,"block outside 1..500000000");
            else throw std::invalid_argument("unknown option "+option);
        }
        if((classic && (streaming || fused::edges)) || (use_radix && (classic || streaming || fused::edges)))
            throw std::invalid_argument("incompatible extraction modes");
        if(streaming && stats.finish_group[0]>1)
            throw std::invalid_argument("the streamed Euler integral uses one finish");
        if(!guard) guard=classic ? 192 : 96;
        const auto result=extract(N,guard,stats);
        std::cout<<result<<'\n';
        if(timing) {
            std::ostringstream out; out.precision(10);
            out<<"{\"engine\":\""<<(use_radix ? "radix" : classic ? "three-term" : speed_mode ? "three-term-speed" : streaming ? "three-term-stream" : "three-term-fused")<<"\",\"N\":"<<N<<",\"certified\":true";
            out<<",\"edges\":"<<(fused::edges ? "true" : "false");
#ifdef USE_FLINT
            out<<",\"multiplication\":\"flint\"";
#else
            out<<",\"multiplication\":\"gmp\"";
#endif
#if defined(__AVX2__)
#if defined(__FMA__)
            const char* avx_kernel=classic ? "avx2" : "avx2-fma";
#else
            const char* avx_kernel="avx2";
#endif
            out<<",\"word_kernel\":\""<<(vector_words && !use_radix ? avx_kernel : "scalar")<<"\"";
#else
            out<<",\"word_kernel\":\"scalar\"";
#endif
#define FIELD(name) out<<",\"" #name "\":"<<stats.name
            FIELD(passes); FIELD(guard); FIELD(terms); FIELD(word_terms); FIELD(word_errors); FIELD(core_errors);
            FIELD(threads); FIELD(finish_nodes); FIELD(pre); FIELD(word); FIELD(core); FIELD(total);
            FIELD(radix_m); FIELD(radix_s); FIELD(radix_r); FIELD(radix_chunks);
#undef FIELD
            const auto groups=make_groups();
            out<<",\"cores\":[";
            for(std::size_t gi=0;!use_radix && gi<groups.size();++gi) {
                const auto& s=stats.groups[gi];
                out<<(gi ? "," : "")<<"{\"series\":\""<<groups[gi].name<<"\",\"t_lo\":"<<s.t_lo<<",\"t_hi\":"<<s.t_hi
                   <<",\"block_length\":"<<s.block_length<<",\"blocks\":"<<s.nblocks<<",\"core_terms\":"<<s.core_terms
                   <<",\"core\":"<<s.core<<",\"blocks_wall\":"<<s.blocks_wall<<",\"merges\":"<<s.merges
                   <<",\"finish\":"<<s.finish<<",\"pieces\":"<<s.pieces
                   <<",\"factor\":"<<s.blocks.factor<<",\"coefficients\":"<<s.blocks.coefficients
                   <<",\"real\":"<<s.blocks.real<<",\"rational\":"<<s.blocks.rational
                   <<",\"real_terms\":"<<s.blocks.real_terms<<"}";
            }
            out<<"]}";
            std::cerr<<out.str()<<'\n';
        }
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<"error: "<<error.what()<<'\n';
        return 1;
    }
}
