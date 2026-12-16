// Decimal pi extraction with two equal series halves. See
// validation/next_derivation_2026-12-14.md for the arithmetic and error bounds.
#include <future>
#include <flint/arb.h>
#include "decimal_window_band.hpp"
#include "decimal_compact_core.hpp"

extern "C" void compact_shrink(size_t);
namespace halves {
#include "decimal_window_split.hpp"
#include "decimal_window_edges.hpp"
#include "decimal_halves_split.hpp"
#include "decimal_halves_factors.hpp"
#include "decimal_cpu_factors.hpp"
#include "decimal_cpu_cycle.hpp"
#include "decimal_next_quotient.hpp"
#include "decimal_tile_fast.hpp"
#include "decimal_tile_next.hpp"
#include "decimal_next_split.hpp"
#include "decimal_compact_split.hpp"
#include "decimal_compact_factors.hpp"

struct Timing {
    u64 passes=0,precision=0,terms=0,guard=0;
    bool paired=false;
    double tree=0,root=0,ratio=0,product=0,total=0;
};

static std::string extract(u64 N,unsigned threads,u64 first,Timing& s,bool tight=false) {
    const auto start=Clock::now();
    // Choose a power-of-two FFT size just below full precision. The
    // single extra split scales with N, keeping the work within a constant
    // factor. This is a planning heuristic, not an allocation limit.
    const u64 depth=bits(std::max<u64>(4096,N*3322/(1000*188)))-1;
    split_limit=tight?((188ULL<<depth)/64-4):0;
    cpu_fft_init();
    flint_set_num_threads(static_cast<int>(threads));
    speed_mode=true;
    if(threads>1) workers().grow(threads);
    const u64 n=N-1;
    const u64 size=(3321929*n+999999)/1000000;
    for(u64 G=first;G<=4096;G*=2) {
        ++s.passes;
        const u64 P=128*((size+2*G+16+127)/128)-G;
        const u64 small=(P+64+46)/47;
        const u64 W=cpu_tree::tiles;
        const bool paired=small>paired_tree::tiles*128;
        const u64 count=paired?W*((P+255+47*W)/(47*W)):small-1;
        s.precision=P;
        s.guard=G;
        s.terms=count+1;
        s.paired=paired;
        auto t=Clock::now();
        mpz_class x;
        if(paired) {
            auto z=compact_tree::evaluate(count,threads,tight?10:16);
            s.tree+=elapsed(t);
#ifndef NO_LIMB_POOL
            limb_pool::trim();
#endif
            if(tight) compact_shrink(16ULL*sizeof(double)<<depth);
            t=Clock::now();
            x=compact_quotient(std::move(z),P,threads);
        }else{
            // Small runs use the exact rational directly.
            auto z=split_series_edges(small,threads);
            s.tree+=elapsed(t);
            t=Clock::now();
            x=inverse_sum(std::move(z),P);
        }
        s.ratio+=elapsed(t);
        t=Clock::now();
        auto y=compact_root_shift(n,P,G,threads);
        s.root+=elapsed(t);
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
        if(argc<2)throw std::invalid_argument("usage: extract_compact POSITION [--threads=T] [--guard=G] [--tight] [--timing]");
        const u64 N=parse_cli_number(argv[1],1,500000000,"position outside range");
        unsigned threads=16;
        u64 guard=96;
        bool timing=false,tight=false;
        for(int i=2;i<argc;++i) {
            const std::string arg=argv[i];
            if(arg=="--timing")timing=true;
            else if(arg=="--tight")tight=true;
            else if(arg.rfind("--threads=",0)==0)threads=parse_cli_number(arg.substr(10),1,64,"invalid thread count");
            else if(arg.rfind("--guard=",0)==0)guard=parse_cli_number(arg.substr(8),8,4096,"invalid guard precision");
            else throw std::invalid_argument("unknown argument "+arg);
        }
        halves::Timing s;
        std::cout<<halves::extract(N,threads,guard,s,tight)<<'\n';
        if(timing) {
            std::cerr.precision(10);
            std::cerr<<"{\"engine\":\"compact\",\"certified\":true,\"N\":"<<N
                <<",\"tight\":"<<(tight?"true":"false")
                <<",\"threads\":"<<threads<<",\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
                <<",\"paired\":"<<(s.paired?"true":"false")<<",\"K\":"<<s.terms<<",\"P\":"<<s.precision
                <<",\"tree\":"<<s.tree<<",\"root\":"<<s.root<<",\"ratio\":"<<s.ratio
                <<",\"product\":"<<s.product<<",\"total\":"<<s.total<<"}\n";
        }
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}
#endif
