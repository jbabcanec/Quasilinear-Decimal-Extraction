// Standalone C++17 test. Uses one worker, no FFT or external data.
// g++ -O3 -march=native -std=c++17 validation/check_rapid_leaf.cpp -lflint -lgmpxx -lgmp
#include <future>
#include <random>
#include <ctime>
#include <flint/flint.h>
#include "../decimal_cpu_core.hpp"
namespace halves {
#include "../decimal_window_split.hpp"
#include "../decimal_window_edges.hpp"
#include "../decimal_halves_split.hpp"
#include "../decimal_tile_fast.hpp"
#include "../decimal_rapid_leaf.hpp"
}
#ifdef _WIN32
extern "C" int QueryThreadCycleTime(void*,unsigned long long*);
#endif
static double ticks() {
#ifdef _WIN32
    unsigned long long n;
    if(!QueryThreadCycleTime((void*)-2,&n))throw std::runtime_error("thread cycle count");
    return double(n);
#else
    return double(std::clock());
#endif
}
int main(int argc,char** argv) {
    try {
        using namespace halves;
        speed_mode=true;
        unsigned reps=argc>1?std::stoul(argv[1]):7;
        if(reps>41)throw std::invalid_argument("expected 0 through 41 repetitions");
        constexpr u64 limit=1024;
        const auto ps=edge_split::sieve(limit);
        const fast_tile::Plan old(limit,ps,limit);
        const rapid_leaf::Plan fresh(limit,ps,limit);
        const edge_split::TilePlan ref(limit);
        unsigned checks=0;
        auto compare=[&](u64 l,u64 w,unsigned side) {
            u64 h=l+w,lo=l-((side&1) && l),hi=h+((side&2)!=0);
            auto z=fresh.lower(l,h,lo,hi),a=old.lower(l,h,lo,hi),b=ref.tile<false>(l,h,lo,hi);
            if(z.t!=a.t || z.t!=b.t || (lo!=l && (z.q!=a.q || z.q!=b.q)) ||
               (hi!=h && (z.p!=a.p || z.p!=b.p))) {
                throw std::runtime_error("mismatch "+std::to_string(l)+" "+std::to_string(w)+" "+std::to_string(side));
            }
            ++checks;
        };
        for(u64 w:{1,2,31,32,63,64,65,127,128,129,192,255,256,257,384,511,512,513,1024}){
            for(u64 l:{0,1,512,1398101,4194304,7067456,8388096,8388608})
                compare(l,w,unsigned((l+w)%4));
        }
        std::mt19937_64 rng(0x1234);
        for(unsigned i=0;i<240;++i)compare(rng()%8388608,1+rng()%512,rng()%4);
        for(unsigned side=0;side<4;++side)
            for(u64 w:{64,128,256,512}) {
                compare(8388607-w,w,side);
                compare(8388608-w,w,side);
            }
        unsigned divisors=0;
        for(unsigned i=0;i<1024;++i) {
            const u64 l=i<64?i:rng()%(8388608-512);
            if(fresh.cross(l,0)!=old.cancellation<true>(l,l,l+64))
                throw std::runtime_error("incorrect raw divisor");
            ++divisors;
            for(unsigned j=1;j<=3;++j) {
                const u64 w=32u<<j;
                if(fresh.cross(l+w,j)!=old.cancellation<false>(l,l+w,l+2*w))
                    throw std::runtime_error("incorrect merge divisor");
                ++divisors;
            }
        }
        std::cout<<"PASS "<<checks<<" interval and "<<divisors<<" divisor checks\n";
        if(!reps)return 0;
        auto run=[&](const auto& plan,u64 l,u64 w) {
            auto a=ticks();
            u64 sink=0;
            for(u64 j=0;j<16384;j+=w) {
                auto z=plan.lower(l+j,l+j+w,l+j,l+j+w);
                sink^=mpz_get_ui(z.t.get_mpz_t());
            }
            return std::make_pair((ticks()-a)/16384,sink);
        };
        for(u64 w:{64,128,256,512}) {
            std::vector<double> t[2],speed;
            for(unsigned i=0;i<reps;++i) {
                const u64 l=310011+i*651257%6678400;
                std::pair<double,u64> z[2];
                for(int turn=0;turn<2;++turn) {
                    unsigned k=(turn+i)%2;
                    z[k]=k?run(fresh,l,w):run(old,l,w);
                    t[k].push_back(z[k].first);
                }
                if(z[0].second!=z[1].second)throw std::runtime_error("benchmark checksum");
                speed.push_back(z[0].first/z[1].first);
            }
            auto median=[](auto& v){std::sort(v.begin(),v.end());return v[v.size()/2];};
            std::cout<<w<<" ticks/term "<<median(t[0])<<" -> "<<median(t[1])
                     <<"  paired speedup "<<median(speed)<<"\n";
        }
    } catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
