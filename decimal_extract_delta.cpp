// Delta. A normalized split with a bounded schedule for the final products.
#include <future>
#include <flint/thread_pool.h>
#include <flint/thread_support.h>
#include <flint/arb.h>
#include "decimal_window_band.hpp"
#include "tmp/dl_core.hpp"

#ifdef DELTA_PROFILE
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#endif

extern "C" void compact_shrink(size_t);
namespace halves {
#ifdef DELTA_PROFILE
static const auto epoch=Clock::now();
static void trace(const char* stage) {
    PROCESS_MEMORY_COUNTERS m{};
    GetProcessMemoryInfo(GetCurrentProcess(),&m,sizeof(m));
    std::cerr<<stage<<" "<<elapsed(epoch)<<" "<<(m.WorkingSetSize>>20)<<" "<<(m.PeakWorkingSetSize>>20)<<" "<<(m.PagefileUsage>>20)<<" "<<(m.PeakPagefileUsage>>20)<<"\n";
}
#else
static void trace(const char*){}
#endif

#include "decimal_sprint_workers.hpp"
#include "decimal_window_split.hpp"
#include "decimal_window_edges.hpp"
#include "decimal_halves_split.hpp"
#include "decimal_halves_factors.hpp"
#include "decimal_cpu_factors.hpp"
#include "decimal_cpu_cycle.hpp"
#include "decimal_next_quotient.hpp"
#include "decimal_tile_fast.hpp"
#include "decimal_rapid_leaf.hpp"

#include "decimal_tile_next.hpp"
#include "decimal_next_split.hpp"
#include "decimal_compact_split.hpp"
#include "decimal_rapid_tile.hpp"
#include "decimal_stride_split.hpp"
#include "decimal_delta_tree.hpp"
#include "decimal_compact_factors.hpp"
#include "decimal_delta_finish.hpp"
#include "decimal_delta_landen.hpp"

struct Timing {
    u64 passes=0,precision=0,terms=0,guard=0,depth=0;
    bool paired=false;
    // ratio includes the deferred right pair. root overlaps the other stages.
    double tree=0,root=0,ratio=0,product=0,total=0;
};

static std::string extract(u64 N,unsigned threads,u64 first,Timing& s,int requested=-1) {
    const auto start=Clock::now();
    cpu_fft_init();
    flint_set_num_threads(static_cast<int>(threads));
    speed_mode=true;
    const u64 n=N-1;
    const u64 size=(3321929*n+999999)/1000000;
    for(u64 G=first;G<=4096;G*=2) {
        ++s.passes;
        const u64 P=128*((size+2*G+16+127)/128)-G;
        const u64 small=(P+64+46)/47;
        const u64 W=stride_tree::grid(small);
        const bool paired=small>W*128;
        // 53360^300 > 2^4711. Each additional term gains >47.11 bits
        // in the factorial ratio bound, before the linear polynomial.
        const u64 stride=W*(small>W*4096?8:1);
        const u64 count=paired?stride*((100*(P+256)+4711*stride-1)/(4711*stride)):small-1;
        s.precision=P;
        s.guard=G;
        auto chosen=delta_landen::schedule(mpz_class(static_cast<unsigned long>(P)),
                                            mpz_class(static_cast<unsigned long>(count)));
        const unsigned depth=requested<0?chosen.depth:static_cast<unsigned>(requested);
        s.depth=depth;
        s.terms=depth?delta_landen::count(P,depth):count+1;
        s.paired=paired && !depth;
        trace("begin");
        auto t=Clock::now();
        mpz_class x,y;
        const unsigned budget=threads>=8 && s.paired ? 3 : 0;
        auto root=[&]{
            const auto at=Clock::now();
            auto value=delta::radical(n,P,G);
            s.root+=elapsed(at);
            return value;
        };
        if(budget)delta::delta_reserve(128*delta::root_span(n));
        stride_tree::PoolJob pending(budget,root);
        if(depth) {
            x=delta_landen::evaluate(P,depth);
            s.tree+=elapsed(t);
            t=Clock::now();
        }else if(paired) {
            auto z=delta_tree::evaluate(count,threads-budget,W);
            trace("tree");
            y=pending.finish();
#ifndef NO_LIMB_POOL
            limb_pool::trim();
#endif
            s.tree+=elapsed(t);
            t=Clock::now();
            x=delta::quotient(std::move(z),P,threads);
            trace("quotient");
        }else{
            // Small runs use the exact rational directly.
            auto z=split_series_edges(small,threads);
            s.tree+=elapsed(t);
            t=Clock::now();
            x=inverse_sum(std::move(z),P);
        }
        s.ratio+=elapsed(t);
        if(!s.paired)y=pending.finish();
        trace("radical");

        t=Clock::now();
        auto residue=window_band::project(x,y,P,G,threads,[](size_t count,unsigned nt,auto task) {
            parallel_for(count,nt,task);
        });
        s.product+=elapsed(t);
        // Projection uses the same certified four-unit guard as Stride.
        const mpz_class unit=mpz_class(1)<<bitcount(G);
        const auto cells=power(10,12);
        mpz_class rem=residue*cells;
        mpz_class digit=rem>>bitcount(G);
        reduce(rem,G);
        if(rem<=4*cells || unit-rem<=4*cells)continue;
        const auto a=digit.get_str();
        s.total=elapsed(start);
        return std::string(12-a.size(),'0')+a;
    }
    throw std::runtime_error("unresolved decimal cell at guard limit");
}
} // namespace halves

#ifndef HALVES_TEST
int main(int argc,char** argv) {
    try {
        if(argc<2)throw std::invalid_argument("usage: extract_delta POSITION [--threads=T] [--guard=G] [--depth=J] [--timing]");
        const u64 N=parse_cli_number(argv[1],1,500000000,"position outside range");
        unsigned threads=16;
        u64 guard=96;
        int requested=-1;
        bool timing=false;
        for(int i=2;i<argc;++i) {
            const std::string arg=argv[i];
            if(arg=="--timing")timing=true;
            else if(arg.rfind("--threads=",0)==0)threads=parse_cli_number(arg.substr(10),1,64,"invalid thread count");
            else if(arg.rfind("--guard=",0)==0)guard=parse_cli_number(arg.substr(8),8,4096,"invalid guard precision");
            else if(arg.rfind("--depth=",0)==0)requested=parse_cli_number(arg.substr(8),0,31,"invalid depth");
            else throw std::invalid_argument("unknown argument "+arg);
        }
        halves::Timing s;
        std::cout<<halves::extract(N,threads,guard,s,requested)<<'\n';
        if(timing) {
            std::cerr.precision(10);
            std::cerr<<"{\"engine\":\"delta\",\"certified\":true,\"N\":"<<N
                <<",\"threads\":"<<threads<<",\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
                <<",\"depth\":"<<s.depth<<",\"paired\":"<<(s.paired?"true":"false")<<",\"K\":"<<s.terms<<",\"P\":"<<s.precision
                <<",\"tree\":"<<s.tree<<",\"root\":"<<s.root<<",\"ratio\":"<<s.ratio
                <<",\"product\":"<<s.product<<",\"total\":"<<s.total<<"}\n";
        }
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}
#endif



