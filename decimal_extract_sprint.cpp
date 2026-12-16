// Decimal pi extraction with two equal series halves. See
// validation/rapid_2026-12-14.md for the arithmetic and error bounds.
#include <future>
#include <flint/thread_pool.h>
#include <flint/thread_support.h>
#include <flint/arb.h>
#include "decimal_window_band.hpp"
#include "decimal_compact_core.hpp"

namespace halves {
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
#include "decimal_sprint_split.hpp"

struct Timing {
    u64 passes=0,precision=0,terms=0,guard=0;
    bool paired=false;
    double tree=0,root=0,ratio=0,product=0,total=0;
};

static std::string extract(u64 N,unsigned threads,u64 first,Timing& s) {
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
        const u64 W=sprint_tree::grid(small);
        const bool paired=small>W*128;
        // 53360^300 > 2^4711. Each additional term gains >47.11 bits
        // in the factorial ratio bound, before the linear polynomial.
        const u64 stride=W*(small>W*4096?8:1);
        const u64 count=paired?stride*((100*(P+256)+4711*stride-1)/(4711*stride)):small-1;
        s.precision=P;
        s.guard=G;
        s.terms=count+1;
        s.paired=paired;
        const unsigned rn=sprint_tree::knob("ROOT",std::max(1u,threads/8));
        auto root=[&]{
            const auto t=Clock::now();
            auto y=next_root_shift(n,P,G,rn);
            s.root+=elapsed(t);
            return y;
        };
        std::future<mpz_class> pending;
        if(threads>1) {
            pending=std::async(std::launch::async,[&] {
                const int prev=flint_set_num_workers(rn-1);
                auto y=root();
                flint_reset_num_workers(prev);
                flint_cleanup();
                return y;
            });
        }
        auto t=Clock::now();
        mpz_class x;
        if(paired) {
            auto z=sprint_tree::evaluate(count,threads,W);
            s.tree+=elapsed(t);
            t=Clock::now();
            x=sprint_tree::quotient(std::move(z),P,threads,sprint_tree::knob("SHARE",2));
        }else{
            // Small runs use the exact rational directly.
            auto z=split_series_edges(small,threads);
            s.tree+=elapsed(t);
            t=Clock::now();
            x=inverse_sum(std::move(z),P);
        }
        s.ratio+=elapsed(t);
        auto y=threads>1?pending.get():root();
        t=Clock::now();
        auto residue=window_band::project(x,y,P,G,threads,[](size_t count,unsigned nt,auto task) {
            parallel_for(count,nt,task);
        });
        s.product+=elapsed(t);
        // Each input is within one unit. The propagated rounding, omitted
        // series tail, floor and discarded carry cost <4 projected units.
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
        if(argc<2)throw std::invalid_argument("usage: extract_sprint POSITION [--threads=T] [--guard=G] [--timing]");
        const u64 N=parse_cli_number(argv[1],1,500000000,"position outside range");
        unsigned threads=16;
        u64 guard=96;
        bool timing=false;
        for(int i=2;i<argc;++i) {
            const std::string arg=argv[i];
            if(arg=="--timing")timing=true;
            else if(arg.rfind("--threads=",0)==0)threads=parse_cli_number(arg.substr(10),1,64,"invalid thread count");
            else if(arg.rfind("--guard=",0)==0)guard=parse_cli_number(arg.substr(8),8,4096,"invalid guard precision");
            else throw std::invalid_argument("unknown argument "+arg);
        }
        halves::Timing s;
        std::cout<<halves::extract(N,threads,guard,s)<<'\n';
        if(timing) {
            std::cerr.precision(10);
            std::cerr<<"{\"engine\":\"sprint\",\"certified\":true,\"N\":"<<N
                <<",\"threads\":"<<threads<<",\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
                <<",\"paired\":"<<(s.paired?"true":"false")<<",\"K\":"<<s.terms<<",\"P\":"<<s.precision
                <<",\"tree\":"<<s.tree<<",\"root\":"<<s.root<<",\"ratio\":"<<s.ratio
                <<",\"product\":"<<s.product<<",\"total\":"<<s.total<<"}\n";
        }
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}
#endif



