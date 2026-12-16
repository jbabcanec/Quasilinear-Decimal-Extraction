// Direct decimal windows of pi via beta cancellation and prime projections.
// g++ -O3 -march=native -std=c++17 -pthread -DUSE_FLINT decimal_extract_beta.cpp -lflint -lgmpxx -lgmp -o extract_beta.exe
// The FLINT flag and library can both be omitted. See validation/beta_native_2026-12-14.md.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <functional>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>
#include <gmpxx.h>
#if defined(__AVX2__) && defined(__FMA__)
#include <immintrin.h>
#endif
#ifdef USE_FLINT
#include <flint/flint.h>
#endif
#include "decimal_extract_workers.hpp"
#include "decimal_extract_beta_low.hpp"
#include "decimal_extract_beta_high.hpp"
#include "decimal_extract_beta_small.hpp"
#include "validation/beta_native_oracle.hpp"
#include "validation/beta_single_oracle.hpp"

namespace beta {
using u32=std::uint32_t;
using u64=std::uint64_t;
using Z=mpz_class;
using Clock=std::chrono::steady_clock;
inline double seconds(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now()-t).count();
}
struct Stats {
    double sieve=0,small=0,low=0,high=0,finish=0,total=0,setup=0,query=0;
    u64 terms=0,large_hits=0,high_classes=0,queries=0,closed=0,steps=0;
    u32 floors=0,small_primes=0,row=0;
    bool padded=false,checked=false;
};

std::vector<u32> sieve(u32 bound) {
    std::vector<bool> composite((bound>>1)+1);
    for(u32 p=3;p<=bound/p;p+=2) if(!composite[p>>1])
        for(u32 j=p*p;j<=bound;j+=p+p) composite[j>>1]=true;
    std::vector<u32> primes{2};
    for(u32 j=3;j<=bound;j+=2) if(!composite[j>>1]) primes.push_back(j);
    return primes;
}

struct Complex { u32 x,y; };
Complex mul(Complex a,Complex b,u32 m) {
    return {u32((u64(a.x)*b.x+u64(a.y)*(m-b.y))%m),
            u32((u64(a.x)*b.y+u64(a.y)*b.x)%m)};
}
Complex gaussian_v(u32 n,u32 m) {
    const Complex unit[]={{1,0},{0,m-1},{m-1,0},{0,1}};
    const Complex last[]={{1,0},{2,0},{1,m-1}};
    Complex v=mul(unit[n/3%4],last[n%3],m), z={m-1,2};
    for(;n;n>>=1) {
        if(n&1) v=mul(v,z,m);
        z=mul(z,z,m);
    }
    return v;
}

// Both families use the same prime powers. Combine them before rounding.
u32 small_prime(u32 n,u32 p,u32 E,u32 M) {
    const u32 R=2*(n+n/2)+1,G=n+2*n/3;
    u64 x=0;
    if(p!=2) {
        const auto w=beta_small::residue(false,n,R,2,(R-1)/2,p,E);
        x=u64(2u<<(n&1))*w.first%M;
        if((n/2)&1) x=M-x;
    }
    const auto w=beta_small::residue(true,n,G,1,G-1,p,E);
    const u64 y=mul(gaussian_v(n,M),{w.first,w.second},M).y;
    const u32 r=(x+4ULL*(M-y))%M;
    return (n&1) && r ? M-r : r;
}

struct Group {u32 q,c;};
// c=floor(2v/p) is either 2q or 2q+1. As p decreases, build all
// needed high-row pairs from a single recurrence on j=floor((c-1)/2).
// In the positive Frobenius class (T_j,G_j) gives the odd pair,
// (-T_j/2, i*G_j+T_j) the even pair. Conjugation gives the other class.
inline void single_weights(const std::vector<Group>& groups,
                           std::vector<std::array<beta_high::Weights,2>>& weights) {
    Z t=1,x=0,y=0,d=1;
    u32 j=0;
    for(std::size_t i=groups.size();i--;) {
        const u32 c=groups[i].c;
        while(j<(c-1)/2) {
            const u32 f=2*(2*j+3);
            Z z=(t*(f/2))-(x+y)*f;
            y=(x-y+t)*f;
            x.swap(z);
            t*=-static_cast<int>(j+1);
            d*=f;
            ++j;
        }
        auto& w=weights[i];
        if(c&1) w[0]={t,x,y,d};
        else w[0]={-t,2*(t-y),2*x,2*d};
        w[1]=w[0];
        w[1].y=-w[1].y;
    }
}
template<bool Gaussian,bool Single=false>
void large(u32 n,const std::vector<u32>& primes,u32 start,std::vector<u32>& coefficients,
           unsigned threads,u32 leaf,Stats& stats) {
    constexpr u32 a=Gaussian ? 1 : 2;
    const u32 A=Single ? 2*n : Gaussian ? n+2*n/3 : 2*(n+n/2)+1;
    const u32 end=std::upper_bound(primes.begin()+start,primes.end(),A)-primes.begin();
    auto t=Clock::now();
    std::vector<beta_low::Request> req;
    std::vector<beta_low::Pair> low(end-start);
    std::vector<Group> groups;
    std::vector<u32> owner(end-start);
    u32 last=0;
    for(u32 i=start;i<end;++i) {
        const u32 p=primes[i],q=n/p,r=n%p;
        // The largest positive c with pc<=A and c == A (mod a).
        const u32 c=Gaussian ? A/p : ((A/p-1)|1u);
        const u32 b=(A-c*p)/a;
        if(b<r) {
            if(Single && !(b&1)) throw std::logic_error("incomplete low row has even index");
            const u32 j=Single ? b/2 : b;
            req.push_back({j,p,i-start});
            last=std::max(last,j);
        } else ++stats.closed;
        stats.large_hits+=(c-1)/a+1;
        if(groups.empty() || q!=groups.back().q || c!=groups.back().c)
            groups.push_back({q,c});
        owner[i-start]=groups.size()-1;
    }
    stats.queries+=req.size(); stats.steps+=last;
    beta_low::evaluate<Gaussian,Single>(n,req,low,threads,leaf,primes);
    stats.low+=seconds(t);
    t=Clock::now();
    using W=beta_high::Weights;
    std::vector<std::array<W,Gaussian ? 2 : 1>> weights(groups.size());
    if constexpr(Single) single_weights(groups,weights);
    else parallel_for(groups.size(),threads,[&](std::size_t j){
        const auto& g=groups[j];
        weights[j][0]=beta_high::high_transfer(g.q,g.c,a,Gaussian ? 1 : 0);
        if constexpr(Gaussian) {
            weights[j][1]=weights[j][0];
            weights[j][1].y=-weights[j][1].y;
        }
    });
    stats.high_classes+=weights.size()*(Gaussian ? 2 : 1);
    constexpr u32 batch=256;
    parallel_for((end-start+batch-1)/batch,threads,[&](std::size_t k) {
        for(u32 i=start+k*batch;i<std::min<u32>(end,start+(k+1)*batch);++i) {
            const u32 p=primes[i];
            const auto& w=weights[owner[i-start]][Gaussian ? ((p>>1)&1) : 0];
            const auto v=low[i-start];
            if constexpr(Single) {
                const auto z=beta_high::single(n,p,w,v.x,v.y);
                coefficients[i]=4ULL*(p-z.second)%p;
            } else {
                const auto z=beta_high::scaled(n,p,a,w,v.x,v.y);
                if constexpr(Gaussian) coefficients[i]=(coefficients[i]+4ULL*(p-z.second))%p;
                else coefficients[i]=z.first;
            }
        }
    });
    stats.high+=seconds(t);
}

// Each column contains at most pi(U) digits of at most 32 bits.
Z accumulate(const std::vector<u32>& moduli,const std::vector<u32>& coefficients,
             u32 guard,unsigned threads) {
    constexpr u32 batch=2048;
    const u32 chunks=(moduli.size()+batch-1)/batch;
    const u32 count=(guard+31)/32;
    std::vector<std::array<u64,32>> parts(chunks);
    parallel_for(chunks,threads,[&](std::size_t k) {
        auto& sums=parts[k];
        sums.fill(0);
        for(u32 i=k*batch;i<std::min<std::size_t>((k+1)*batch,moduli.size());++i) {
            u64 x=coefficients[i];
            const u32 m=moduli[i];
            if(x>=m) throw std::logic_error("invalid prime residue");
            for(u32 j=0;j<count;++j) {
                x<<=j ? 32 : guard-32*(count-1);
                sums[j]+=x/m;
                x%=m;
            }
        }
    });
    Z total=0;
    for(u32 j=0;j<count;++j) {
        u64 v=0;
        for(const auto& part:parts) v+=part[j];
        total<<=32;
        total+=static_cast<u32>(v);
        total+=Z(static_cast<u32>(v>>32))<<32;
    }
    return total;
}

// A single row stores one residue and one prime power per prime.
// For v divisible by eight the outside factor is 5^(v/2) 10^(n-v/2).
struct Table {
    u32 v=0;
    bool scalar=false;
    std::vector<u32> moduli,values;
};
inline u32 shifted(u32 value,u32 m,u32 base,u32 exponent) {
    if(m&1) {
        const beta_high::detail::Mod ring(m);
        return ring.mul(value,ring.power(base%m,exponent));
    }
    // The only even modulus is a power of two.
    for(;exponent;exponent>>=1) {
        if(exponent&1) value=(value*base)&(m-1);
        base=(base*base)&(m-1);
    }
    return value;
}
// One exponent across independent prime powers. The centred remainder is
// strictly below 0.51*m. Thus 10*z^2 < 2^52 for m < 2^25. The quotients
// have absolute error below 2^-20 before rounding, and the fused subtraction
// returns an exact integer. Only the last residue is made nonnegative.
void shift_table(const Table& table,u32 base,u32 exponent,std::vector<u32>& output,
                 unsigned threads) {
    const auto& moduli=table.moduli;
    const auto& values=table.values;
    parallel_for((moduli.size()+1023)/1024,threads,[&](std::size_t k) {
        std::size_t i=1024*k,stop=std::min(moduli.size(),i+1024);
#if defined(__AVX2__) && defined(__FMA__)
        if(!table.scalar && _MM_GET_ROUNDING_MODE()==_MM_ROUND_NEAREST &&
           2*table.v<(1u<<25) && base<=10 && exponent) {
            const auto one=_mm256_set1_pd(1.0);
            const auto factor=_mm256_set1_pd(base);
            constexpr int lanes=4;
            for(;i+4*lanes<=stop;i+=4*lanes) {
                __m256d z[lanes],m[lanes],inv[lanes];
                for(int j=0;j<lanes;++j) {
                    m[j]=_mm256_cvtepi32_pd(_mm_loadu_si128(
                         reinterpret_cast<const __m128i*>(moduli.data()+i+4*j)));
                    inv[j]=_mm256_div_pd(one,m[j]);
                    z[j]=one;
                }
                for(int b=31-__builtin_clz(exponent);b>=0;--b) {
                    const auto f=((exponent>>b)&1) ? factor : one;
                    for(int j=0;j<lanes;++j) {
                        auto x=_mm256_mul_pd(_mm256_mul_pd(z[j],z[j]),f);
                        auto q=_mm256_round_pd(_mm256_mul_pd(x,inv[j]),
                                               _MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);
                        z[j]=_mm256_fnmadd_pd(q,m[j],x);
                    }
                }
                for(int j=0;j<lanes;++j) {
                    auto c=_mm256_cvtepi32_pd(_mm_loadu_si128(
                           reinterpret_cast<const __m128i*>(values.data()+i+4*j)));
                    auto x=_mm256_mul_pd(c,z[j]);
                    auto q=_mm256_round_pd(_mm256_mul_pd(x,inv[j]),
                                           _MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);
                    auto r=_mm256_fnmadd_pd(q,m[j],x);
                    r=_mm256_blendv_pd(r,_mm256_add_pd(r,m[j]),r);
                    _mm_storeu_si128(reinterpret_cast<__m128i*>(output.data()+i+4*j),
                                     _mm256_cvttpd_epi32(r));
                }
            }
        }
#endif
        for(;i<stop;++i) output[i]=shifted(values[i],moduli[i],base,exponent);
    });
}
void prepare(Table& table,u32 v,unsigned threads,u32 leaf,Stats& stats) {
    const auto t0=Clock::now();
    table.v=v;
    const u32 U=2*v;
    auto& moduli=table.moduli;
    auto& values=table.values;
    moduli=sieve(U);
    values.resize(moduli.size());
    u32 first=0;
    while(first<moduli.size() && moduli[first]<=U/moduli[first]) ++first;
    stats.small_primes=first;
    stats.sieve=seconds(t0);
    large<true,true>(v,moduli,first,values,threads,leaf,stats);
    const auto t1=Clock::now();
    parallel_for(first,threads,[&](std::size_t i) {
        const u32 p=moduli[i];
        u32 M=p,E=1;
        while(M<=U/p) { M*=p; ++E; }
        const auto w=beta_small::single(v,p,E);
        values[i]=4ULL*(M-w.second)%M;
        moduli[i]=M;
    });
    stats.small=seconds(t1);
    shift_table(table,5,v/2,values,threads);
    stats.setup=seconds(t0);
}

// 2^332193 > 10^100000. For this v the bound 10^(n+1) 2^(-5v/2)
// is below one unit in the last place. Keep the uniform estimate for
// small positions requested at very high guard settings.
u32 tight_row(u32 n,u32 guard) {
    return 8*((332193ULL*(n+1)+100000ULL*guard+1999999)/2000000);
}
u32 row_for(u32 n,u32 guard) {
    return std::min<u32>(tight_row(n,guard),8*((3ULL*n+15)/16));
}
std::string extract(u32 position,u32 guard,unsigned threads,u32 leaf,bool check,Stats& stats,Table* table,u32 preferred) {
    const auto begin=Clock::now();
    if(position<257) {
        stats.padded=true;
        const auto result=beta_oracle::padded(position,guard);
        stats.total=seconds(begin);
        return result;
    }
    const u32 n=position-1,U=2*(n+n/2)+1;
    std::vector<u32> dual_moduli,coefficients;
    auto& moduli=table ? table->moduli : dual_moduli;
    if(table) {
        if(table->v/2>n || table->v<row_for(n,guard)) {
            prepare(*table,preferred,threads,leaf,stats);
        }
        stats.row=table->v; stats.terms=2*table->v;
        stats.floors=moduli.size();
        coefficients.resize(moduli.size());
        shift_table(*table,10,n-table->v/2,coefficients,threads);
    } else {
        moduli=sieve(U);
        u32 first=0;
        while(first<moduli.size() && moduli[first]<=U/moduli[first]) ++first;
        stats.small_primes=first;
        stats.terms=u64(2)*n+n/2+2*n/3+1;
        stats.floors=static_cast<u32>(moduli.size());
        coefficients.resize(moduli.size());
        stats.sieve=seconds(begin);
        auto t=Clock::now();
        parallel_for(first,threads,[&](std::size_t i) {
            const u32 p=moduli[i];
            u32 M=p,E=1;
            while(M<=U/p) { M*=p; ++E; }
            coefficients[i]=small_prime(n,p,E,M);
            moduli[i]=M;
        });
        stats.small=seconds(t);
        large<false>(n,moduli,first,coefficients,threads,leaf,stats);
        large<true>(n,moduli,first,coefficients,threads,leaf,stats);
    }
    auto t=Clock::now();
    Z total=accumulate(moduli,coefficients,guard,threads);
    const Z unit=Z(1)<<guard;
    mpz_fdiv_r_2exp(total.get_mpz_t(),total.get_mpz_t(),guard);
    if(check) {
        Z delta=total-(table ? beta_single::sum(n,table->v,guard) : beta_oracle::sum(n,guard));
        mpz_fdiv_r_2exp(delta.get_mpz_t(),delta.get_mpz_t(),guard);
        const Z terms=table ? Z(2)*table->v : Z(Z(2)*n+n/2+2*n/3+1);
        if(delta>terms && unit-delta>stats.floors)
            throw std::runtime_error("prime projection disagrees with exact direct sum");
        stats.checked=true;
    }
    Z den,err;
    if(table && table->v>=tight_row(n,guard)) {
        err=1; den=1;
    } else if(table) {
        // v >= 3n/2 implies tail < 10*(3/4)^n.
        const u32 q=std::min(n,3*guard+16);
        mpz_ui_pow_ui(err.get_mpz_t(),3,q);
        err*=10; err<<=guard;
        den=Z(1)<<(2*q);
    } else {
        // Tail <= 42*(2/5)^floor(n/3). A smaller exponent is conservative.
        const u32 q=std::min(n/3,guard+6);
        err=Z(42)<<(guard+q);
        mpz_ui_pow_ui(den.get_mpz_t(),5,q);
    }
    mpz_cdiv_q(err.get_mpz_t(),err.get_mpz_t(),den.get_mpz_t());
    err+=stats.floors;
    Z scale,digit,rem;
    mpz_ui_pow_ui(scale.get_mpz_t(),10,12);
    total*=scale;
    mpz_fdiv_qr(digit.get_mpz_t(),rem.get_mpz_t(),total.get_mpz_t(),unit.get_mpz_t());
    err*=scale;
    if(rem<=err || unit-rem<=err)
        throw std::runtime_error("interval crosses a decimal boundary, no digits certified");
    const auto result=digit.get_str();
    stats.finish=seconds(t); stats.total=seconds(begin);
    stats.query=stats.total-stats.setup;
    return std::string(12-result.size(),'0')+result;
}

u32 number(const std::string& s,u32 low,u32 high) {
    if(s.empty() || s.find_first_not_of("0123456789")!=std::string::npos)
        throw std::invalid_argument("expected an unsigned decimal argument");
    const auto x=std::stoull(s);
    if(x<low || x>high) throw std::out_of_range("argument outside supported range");
    return static_cast<u32>(x);
}
} // namespace beta

#ifndef BETA_LIBRARY
int main(int argc,char** argv) {
    using namespace beta;
    try {
        if(argc<2) throw std::invalid_argument(
            "usage: extract_beta POSITION [POSITION ...] [--dual] [--scalar] [--threads=N] [--guard=G] [--leaf=N] [--check] [--timing]");
        std::vector<u32> positions{number(argv[1],1,700000001)};
        u32 threads=std::max(1u,std::min(std::thread::hardware_concurrency(),16u)),guard=96,leaf=192;
        bool timing=false,check=false,dual=false;
        Table table;
        for(int i=2;i<argc;++i) {
            const std::string s(argv[i]);
            if(s=="--timing") timing=true;
            else if(s=="--dual") dual=true;
            else if(s=="--scalar") table.scalar=true;
            else if(!s.empty() && s[0]!='-') positions.push_back(number(s,1,700000001));
            else if(s=="--check") check=true;
            else if(s.rfind("--threads=",0)==0) threads=number(s.substr(10),1,256);
            else if(s.rfind("--guard=",0)==0) guard=number(s.substr(8),1,1024);
            else if(s.rfind("--leaf=",0)==0) leaf=number(s.substr(7),1,4096);
            else throw std::invalid_argument("unrecognized option "+s);
        }
#ifdef USE_FLINT
        flint_set_num_threads(threads);
#endif
        if(threads>1) workers().grow(threads);
        for(std::size_t k=0;k<positions.size();++k) {
            const auto position=positions[k];
            u32 preferred=0;
            if(!dual && position>=257 && (table.v/2>position-1 || table.v<row_for(position-1,guard))) {
                u32 minimum=position-1;
                for(auto j=k;j<positions.size();++j) {
                    if(positions[j]<257) continue;
                    minimum=std::min(minimum,positions[j]-1);
                    const u32 next=std::max(preferred,row_for(positions[j]-1,guard));
                    if(next/2>minimum) break;
                    preferred=next;
                }
            }
            Stats s;
            const auto digits=extract(position,guard,threads,leaf,check,s,dual ? nullptr : &table,preferred);
            std::cout<<digits<<"\n";
            if(timing) std::cerr<<"{\"engine\":\""<<(s.padded ? "beta-padded" : dual ? "beta-dual" : "beta-single")
                <<"\",\"N\":"<<position<<",\"v\":"<<s.row<<",\"setup\":"<<s.setup<<",\"query\":"<<s.query
                <<",\"threads\":"<<threads<<",\"guard\":"<<guard<<",\"leaf\":"<<leaf
                <<",\"certified\":true,\"padded\":"<<(s.padded?"true":"false")
                <<",\"oracle_check\":"<<(s.checked?"true":"false")
                <<",\"terms\":"<<s.terms<<",\"floors\":"<<s.floors<<",\"small_primes\":"<<s.small_primes
                <<",\"large_hits\":"<<s.large_hits<<",\"low_queries\":"<<s.queries
                <<",\"low_closed\":"<<s.closed<<",\"low_steps\":"<<s.steps
                <<",\"high_classes\":"<<s.high_classes<<",\"sieve\":"<<s.sieve
                <<",\"small\":"<<s.small<<",\"low\":"<<s.low<<",\"high\":"<<s.high
                <<",\"finish\":"<<s.finish<<",\"total\":"<<s.total<<"}\n";
        }
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
#endif

