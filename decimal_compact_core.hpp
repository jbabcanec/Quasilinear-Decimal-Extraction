#pragma once
// Variant of decimal_cpu_core.hpp for lower peak memory. Above 1 MiB
// use the system allocator directly rather than rounding up by size class.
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
#include <mutex>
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
// by size class. Large limbs use the bounded pool below. GMP passes the old size to its
// free and realloc hooks, so a block returns to the list of whichever thread
// frees it. Chunks are never returned to the system. The installer is the
// first static object of this file, so no GMP memory predates it.
namespace limb_pool {
static constexpr std::size_t quantum=16,largest=1024,classes=largest/quantum+1;
struct Local { void* head[classes]; char* cursor; char* end; };
static thread_local Local local{};
static inline std::size_t class_of(std::size_t n) { return n ? (n+quantum-1)/quantum : 1; }

static constexpr size_t min_big=64*1024,limit_big=16*1024*1024;
struct Big {
    std::mutex lock;
    void *head[4*64]={};
    size_t pooled=0;
};
static Big pool;
static inline unsigned bucket(size_t n) {
    const unsigned k=63-__builtin_clzll(n-1);
    return 4*k+(((n-1)>>(k-2))&3);
}
static inline size_t cap(unsigned b) {
    return size_t(5+(b%4))<<((b/4)-2);
}
static void* big_take(size_t n) {
    auto b=bucket(n);
    {
        std::lock_guard<std::mutex> guard(pool.lock);
        if(auto p=pool.head[b]) {
            pool.head[b]=*static_cast<void**>(p);
            pool.pooled-=cap(b);
            return p;
        }
    }
    void* p=std::malloc(cap(b));
    if(!p)std::abort();
    return p;
}
static void big_free(void* p,size_t n) {
    auto b=bucket(n);
    {
        std::lock_guard<std::mutex> guard(pool.lock);
        if(pool.pooled+cap(b)<=limit_big){
            *static_cast<void**>(p)=pool.head[b];
            pool.head[b]=p;
            pool.pooled+=cap(b);
            return;
        }
    }
    std::free(p);
}
static void trim() {
    std::lock_guard<std::mutex> guard(pool.lock);
    for(void*& p:pool.head) while(p) {
        void* t=p;
        p=*static_cast<void**>(p);
        std::free(t);
    }
    pool.pooled=0;
}
static void* take(std::size_t n) {
    if(n>=min_big && n<(1u<<20))return big_take(n);
    if(n>largest) { void* p=std::malloc(n); if(!p) std::abort(); return p; }
    const std::size_t c=class_of(n);
    Local& l=local;
    if(void* p=l.head[c]) { l.head[c]=*static_cast<void**>(p); return p; }
    const std::size_t size=c*quantum;
    if(!l.cursor || static_cast<std::size_t>(l.end-l.cursor)<size) {
        const std::size_t chunk=std::size_t(1)<<16;
        l.cursor=static_cast<char*>(std::malloc(chunk));
        if(!l.cursor) std::abort();
        l.end=l.cursor+chunk;
    }
    void* p=l.cursor; l.cursor+=size; return p;
}
static void give(void* p,std::size_t n) {
    if(n>=min_big && n<(1u<<20)){big_free(p,n);return;}
    if(n>largest) { std::free(p); return; }
    const std::size_t c=class_of(n);
    *static_cast<void**>(p)=local.head[c]; local.head[c]=p;
}
static void* resize(void* p,std::size_t before,std::size_t after) {
    if(before<=largest && after<=largest && class_of(before)==class_of(after)) return p;
    if(before>=min_big && before<(1u<<20) && after>=min_big && after<(1u<<20) && bucket(before)==bucket(after))return p;
    if(before>largest && after>largest && (before<min_big || before>=(1u<<20)) && (after<min_big || after>=(1u<<20))) { void* q=std::realloc(p,after); if(!q) std::abort(); return q; }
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
extern "C" {
void cpu_fft_product(mp_ptr,mp_srcptr,u64,mp_srcptr,u64);
void cpu_fft_init(void);
void cpu_fft_release(void);
}
#include "decimal_compact_mul.hpp"
static mpz_class big_product(const mpz_class& a,const mpz_class& b) {
#ifdef USE_FLINT
    const mp_size_t an=mpz_size(a.get_mpz_t()),bn=mpz_size(b.get_mpz_t());
    if(an>=256 && bn>=256) {
        mpz_class result;
        mp_ptr rp=mpz_limbs_write(result.get_mpz_t(),an+bn);
        if(an>=512 && bn>=512) {
            compact_product(rp,mpz_limbs_read(a.get_mpz_t()),an,mpz_limbs_read(b.get_mpz_t()),bn);
        }
        else if(&a==&b) flint_mpn_sqr(rp,mpz_limbs_read(a.get_mpz_t()),an);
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
static u64 parse_cli_number(const std::string& text,u64 minimum,u64 maximum,const char* message) {
    if(text.empty()) throw std::invalid_argument(message);
    for(char digit:text) if(digit<'0' || digit>'9') throw std::invalid_argument(message);
    const u64 value=std::stoull(text);
    if(value<minimum || value>maximum) throw std::invalid_argument(message);
    return value;
}

struct PQT { mpz_class p,q,t; };
#include "decimal_extract_workers.hpp"
#include "decimal_compact_primes.hpp"
static mpz_class denominator_product(const std::vector<std::uint32_t>& f) {return prime_product(f);}
