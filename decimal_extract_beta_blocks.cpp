// Direct decimal windows from independent inverse-binomial blocks.
// g++ -O3 -march=native -std=c++17 decimal_extract_beta_blocks.cpp -lgmpxx -lgmp -o extract_beta_blocks.exe
// See validation/beta_inverse_2026-12-14.md. No stored digits or query table.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#elif defined(__linux__)
#include <sys/resource.h>
#endif

namespace beta_blocks {
using Z = mpz_class;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using u128 = unsigned __int128;
using i128 = __int128;
using Clock = std::chrono::steady_clock;
constexpr u32 max_position = 700000001, max_guard = 1048576;
constexpr int coefficient[] = {3,1,-1,-2,-3,-1,1,2};

static double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

static u64 peak_bytes() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS info{};
    return K32GetProcessMemoryInfo(GetCurrentProcess(),&info,sizeof(info))
        ? static_cast<u64>(info.PeakWorkingSetSize) : 0;
#elif defined(__linux__)
    rusage info{};
    return getrusage(RUSAGE_SELF,&info)==0 ? static_cast<u64>(info.ru_maxrss)*1024 : 0;
#else
    return 0;
#endif
}

static void put(Z& z,u128 x) {
    mpz_import(z.get_mpz_t(),1,1,sizeof(x),0,0,&x);
}

static u32 two_valuation(u32 i) {
    return i/2+__builtin_popcount(i);
}

struct Node {
    Z p,q,t;
    u32 peak=0;
};

struct Stats {
    u32 guard=0, terms=0, block=0, blocks=0, attempts=0;
    double sieve=0, splitting=0, reduction=0, total=0;
};

// Pack small factors into 128 bits, merging equal-sized runs like a
// binary counter. There is no array of all the large product leaves.
class Product {
    std::array<Z,32> stack;
    u32 occupied=0;
    u128 word=1;
    Z current;
    void flush() {
        put(current,word);
        word=1;
        u32 level=0;
        while (occupied & (1u<<level)) {
            current*=stack[level];
            occupied^=1u<<level;
            ++level;
        }
        stack[level].swap(current);
        occupied|=1u<<level;
    }
public:
    void add(u32 p) {
        // p<2^25 for all allowed block sizes.
        if (word>>103) flush();
        word*=p;
    }
    const Z& finish() {
        put(current,word);
        word=1;
        while (occupied) {
            const u32 level=__builtin_ctz(occupied);
            current*=stack[level];
            occupied&=occupied-1;
        }
        return current;
    }
};

class Engine {
    struct PrimePower { u32 q,p; };
    std::vector<PrimePower> powers;
    u32 sieved=0, leaf, pack=1;
    std::array<Node,32> scratch;
    Product factors;
    Z temporary;
    bool check;

    void prepare(u32 limit) {
        if (limit<=sieved) return;
        std::vector<bool> composite(limit/2+1);
        powers.clear();
        for (u32 p=3;p<=limit;p+=2) {
            if (composite[p/2]) continue;
            if (p<=limit/p)
                for (u32 j=p*p;j<=limit;j+=2*p) composite[j/2]=true;
            for (u64 q=p;q<=limit;q*=p) powers.push_back({static_cast<u32>(q),p});
        }
        // Keeping prime powers in q order lets every merge stop at 2s−1.
        std::sort(powers.begin(),powers.end(),[](auto x,auto y){return x.q<y.q;});
        sieved=limit;
    }

    // Join two triples after any common cross factor has been removed.
    static void join(Node& l,const Node& r) {
        l.t*=r.q;
        mpz_addmul(l.t.get_mpz_t(),l.p.get_mpz_t(),r.t.get_mpz_t());
        l.p*=r.p;
        l.q*=r.q;
        l.peak=std::max(l.peak,r.peak);
    }

    // The packed product uses the consecutive t_(k+1)/t_k ratios without
    // reducing them. |T|≤4Q and Q has at most 124 bits under the pack limit.
    void raw(u32 lo,u32 hi,Node& out,u32 depth) {
        if (hi-lo<=pack) {
            u128 p=1,q=1;
            i128 t=0;
            for (u32 i=lo;i<hi;++i) {
                const u32 d=4*i+6;
                t=(t+coefficient[i&7]*static_cast<i128>(p))*d;
                p*=(i+1)>>(i&1);
                q*=d;
            }
            put(out.p,p);
            put(out.q,q);
            put(out.t,t<0 ? -t : t);
            if (t<0) out.t=-out.t;
            out.peak=0;
            return;
        }
        const u32 mid=lo+(hi-lo)/2;
        raw(lo,mid,out,depth+1);
        auto& right=scratch[depth];
        raw(mid,hi,right,depth+1);
        join(out,right);
    }

    // For q=p^h odd, the indicator in v_p(D_i) rises at i=(q−1)/2 mod q.
    // The raw product counts every rise in (lo,hi]. Keep exactly the first
    // rise if the indicator was low at lo. The excess is the count below.
    void normalize(u32 lo,u32 hi,Node& out) {
        const u32 s=hi-lo;
        for (const auto [q,p]:powers) {
            if (q>=2*s) break;
            const u32 r=lo%q;
            const u32 t=q/2;
            if (r+s<t+q) continue;
            for (u32 count=(s+r-t)/q;count;--count) factors.add(p);
        }
        const auto& odd=factors.finish();
        u32 peak=two_valuation(lo);
        for (u32 j=lo+1;j<=hi;++j) peak=std::max(peak,two_valuation(j));
        const u32 shift=s-(peak-two_valuation(lo));
        out.peak=peak;
        for (Z* z:{&out.p,&out.q,&out.t}) {
            *z>>=shift;
            if (odd!=1) mpz_divexact(z->get_mpz_t(),z->get_mpz_t(),odd.get_mpz_t());
        }
    }

    void split(u32 lo,u32 hi,Node& out,u32 depth) {
        const u32 s=hi-lo;
        if (s<=leaf) {
            raw(lo,hi,out,depth);
            normalize(lo,hi,out);
            return;
        }
        const u32 mid=lo+s/2;
        split(lo,mid,out,depth+1);
        auto& right=scratch[depth];
        split(mid,hi,right,depth+1);

        // Evaluate gcd(P_left,Q_right) by the midpoint test in §4 of
        // the inverse-binomial note. The common odd powers are local.
        for (const auto [q,p]:powers) {
            if (q>=2*s) break;
            const u32 t=q/2, r=mid%q;
            if (r<t && r<mid-lo && t-r<=hi-mid) factors.add(p);
        }
        const auto& g=factors.finish();
        const u32 shift=std::min(out.peak,right.peak)-two_valuation(mid);
        if (check) {
            mpz_gcd(temporary.get_mpz_t(),out.p.get_mpz_t(),right.q.get_mpz_t());
            if (temporary!=(g<<shift)) throw std::runtime_error("midpoint factor mismatch");
        }
        out.p>>=shift;
        right.q>>=shift;
        if (g!=1) {
            mpz_divexact(out.p.get_mpz_t(),out.p.get_mpz_t(),g.get_mpz_t());
            mpz_divexact(right.q.get_mpz_t(),right.q.get_mpz_t(),g.get_mpz_t());
        }
        join(out,right);
    }

    static void verify_block(u32 lo,u32 hi,const Node& z,const Z& start) {
        // Check the normalized block by an independent scalar recurrence.
        // This never sums across blocks. Limit it to short blocks.
        if (hi-lo>512) return;
        mpq_class t(1),s(0);
        for (u32 k=lo;k<hi;++k) {
            s+=coefficient[k&7]*t;
            t*=k+1;
            t/=2*(2*k+3);
            if (k&1) t/=2;
        }
        if (s*z.q!=z.t || t*z.q!=z.p || start<=0)
            throw std::runtime_error("normalized block mismatch");
    }

    bool attempt(u32 n,u32 guard,u32 cap,std::string& result,Stats& stats) {
        // 10^1000 < 2^3322.  At this even term count the shifted tail
        // is bounded by 4*10^n / 2^(5v/2) ≤ 2^(-guard-2).
        const u32 v=static_cast<u32>(2*((3322ULL*n+1000ULL*(guard+4)+4999)/5000));
        // Partition independently even on retries. This cap never allows
        // a single root interval for the entire shifted sum.
        const u32 width=std::min(cap,(v+7)/8);
        stats.terms=v;
        stats.block=width;
        stats.blocks=(v+width-1)/width;
        stats.guard=guard;
        ++stats.attempts;
        auto started=Clock::now();
        prepare(2*width-1);
        stats.sieve+=elapsed(started);
        pack=124/(32-__builtin_clz(4*v+6));
        Node root;
        Z endpoint=1, five, total=0, numerator;
        started=Clock::now();
        mpz_ui_pow_ui(five.get_mpz_t(),5,n);
        stats.reduction+=elapsed(started);
        for (u32 lo=0;lo<v;lo+=width) {
            const u32 hi=std::min(v,lo+width);
            started=Clock::now();
            split(lo,hi,root,0);
            if (check) verify_block(lo,hi,root,endpoint);
            stats.splitting+=elapsed(started);

            started=Clock::now();
            // Carry only odd(D_lo). The peak gives v₂(M), while P=M/D_hi
            // and Q=M/D_lo. Never form the unscaled sum for [0,v).
            root.q>>=root.peak-two_valuation(lo);
            root.q*=endpoint;
            if (hi<v) {
                root.p>>=root.peak-two_valuation(hi);
                if (check && !mpz_divisible_p(root.q.get_mpz_t(),root.p.get_mpz_t()))
                    throw std::runtime_error("endpoint division mismatch");
                mpz_divexact(endpoint.get_mpz_t(),root.q.get_mpz_t(),root.p.get_mpz_t());
            }
            const u32 cancel=std::min(root.peak,n);
            root.q<<=root.peak-cancel;
            numerator=five*root.t;
            numerator<<=n-cancel;
            mpz_fdiv_r(numerator.get_mpz_t(),numerator.get_mpz_t(),root.q.get_mpz_t());
            numerator<<=guard;
            mpz_fdiv_q(numerator.get_mpz_t(),numerator.get_mpz_t(),root.q.get_mpz_t());
            total+=numerator;
            stats.reduction+=elapsed(started);
        }
        const Z unit=Z(1)<<guard;
        total%=unit;
        Z decimal;
        mpz_ui_pow_ui(decimal.get_mpz_t(),10,12);
        total*=decimal;
        const Z digit=total>>guard;
        const Z rem=total%unit;
        const Z error=decimal*(stats.blocks+1);
        if (rem<=error || unit-rem<=error) return false;
        const auto text=digit.get_str();
        result=std::string(12-text.size(),'0')+text;
        return true;
    }
public:
    Engine(u32 length,bool verify):leaf(length), check(verify) {}

    std::string extract(u32 position,u32 guard,u32 cap,Stats& stats) {
        if (!position || position>max_position || !guard || guard>max_guard ||
            !cap || cap>(1u<<24) || !leaf || leaf>4096)
            throw std::invalid_argument("invalid extraction limits");
        const auto started=Clock::now();
        std::string digits;
        while (!attempt(position-1,guard,cap,digits,stats)) {
            if (guard==max_guard) throw std::runtime_error("guard limit reached without certification");
            guard=std::min(max_guard,std::max(96u,guard*2));
        }
        stats.total=elapsed(started);
        return digits;
    }
};

static u32 number(const std::string& text,u32 limit) {
    if (text.empty() || text.find_first_not_of("0123456789")!=std::string::npos)
        throw std::invalid_argument("expected a positive decimal integer");
    const auto n=std::stoull(text);
    if (!n || n>limit) throw std::out_of_range("value outside supported range");
    return static_cast<u32>(n);
}
} // namespace beta_blocks

int main(int argc,char** argv) {
    using namespace beta_blocks;
    try {
        u32 guard=96,cap=1u<<20,leaf=128;
        bool check=false,timing=false,serve=false;
        std::vector<u32> positions;
        for (int i=1;i<argc;++i) {
            const std::string opt=argv[i];
            if (opt=="--check") check=true;
            else if (opt=="--timing") timing=true;
            else if (opt=="--serve") serve=true;
            else if (opt.rfind("--guard=",0)==0) guard=number(opt.substr(8),max_guard);
            else if (opt.rfind("--block=",0)==0) cap=number(opt.substr(8),1u<<24);
            else if (opt.rfind("--leaf=",0)==0) leaf=number(opt.substr(7),4096);
            else positions.push_back(number(opt,max_position));
        }
        if (positions.empty() && !serve)
            throw std::invalid_argument("usage: extract_beta_blocks POSITION ... [--serve] [--timing] [--check] [--block=N] [--leaf=N] [--guard=N]");
        Engine engine(leaf,check);
        auto run=[&](u32 position) {
            Stats s;
            const std::string digits=engine.extract(position,guard,cap,s);
            std::cout<<digits<<std::endl;
            if (timing) std::cerr<<"{\"engine\":\"beta-blocks\",\"N\":"<<position
                <<",\"terms\":"<<s.terms<<",\"block\":"<<s.block<<",\"blocks\":"<<s.blocks
                <<",\"leaf\":"<<leaf<<",\"guard\":"<<s.guard<<",\"attempts\":"<<s.attempts
                <<",\"sieve\":"<<s.sieve<<",\"splitting\":"<<s.splitting
                <<",\"reduction\":"<<s.reduction<<",\"total\":"<<s.total
                <<",\"peak_bytes\":"<<peak_bytes()<<",\"certified\":true}\n";
        };
        for (auto position:positions) run(position);
        if (serve) {
            std::string input;
            while (std::getline(std::cin,input)) {
                if (input=="quit") break;
                try { run(number(input,max_position)); }
                catch (const std::exception& e) { std::cout<<"ERROR "<<e.what()<<std::endl; }
            }
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}
