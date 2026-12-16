// Fresh decimal windows via two Chudnovsky halves and exact OpenCL products.
#include <future>
#include <iomanip>
#include "decimal_gpu.hpp"
#include <flint/arb.h>
#include "decimal_window_band.hpp"
#define main three_term_reference_main
#include "decimal_extract_three_term.cpp"
#undef main

namespace halves {
#include "decimal_window_split.hpp"
#include "decimal_window_edges.hpp"

// The radical thread owns the in-order queue until it publishes the
// completed factor. Only the coordinating thread may use it afterwards.
// The worker pool and the auxiliary scale builder keep using the CPU.
struct DeviceScope {
    ntt::Gpu& gpu;
    std::atomic<bool>* ready;
    unsigned& calls;
    DeviceScope* prev;
    static inline thread_local DeviceScope* current=nullptr;
    DeviceScope(ntt::Gpu& g,std::atomic<bool>* flag,unsigned& count):
        gpu(g),ready(flag),calls(count),prev(current) { current=this; }
    DeviceScope(const DeviceScope&)=delete;
    ~DeviceScope(){current=prev;}
    static bool available() {
        return current && (!current->ready || current->ready->load(std::memory_order_acquire));
    }
};

// These callables supply the arithmetic for the unchanged halves algorithm.
static constexpr struct Product {
    mpz_class operator()(const mpz_class& a,const mpz_class& b) const {
        if(DeviceScope::available()){
            const auto n=mpz_size(a.get_mpz_t()),m=mpz_size(b.get_mpz_t());
            if(std::min(n,m)>=4096 && n+m<=(1u<<25)) {
                auto& owner=*DeviceScope::current;
                ++owner.calls;
                return owner.gpu.multiply(a,b);
            }
        }
        return ::big_product(a,b);
    }
} big_product;
static mpz_class power(u64 p,u64 e) {
    if(p!=5 || e<1000000 || !DeviceScope::available())return ::power(p,e);
    auto r=power(p,e/2);
    auto z=big_product(r,r);
    if(e&1)z*=5UL;
    return z;
}
#include "decimal_prime_products.hpp"
// Replace the vector of tiny mpz temporaries in paired_tree::factors.
static constexpr auto denominator_product=&prime_product;
#include "decimal_halves_split.hpp"
#include "decimal_halves_factors.hpp"
#include "decimal_pipeline.hpp"

struct Timing {
    u64 passes=0,precision=0,terms=0,guard=0;
    bool paired=false;
    double init=0;
    unsigned root_calls=0,tree_calls=0,ratio_calls=0;
    u64 gpu_bytes=0;
    std::string device;
    double tree=0,root=0,ratio=0,product=0,total=0;
};

static std::string extract(u64 N,unsigned threads,u64 first,Timing& s) {
    const auto start=Clock::now();
    flint_set_num_threads(static_cast<int>(threads));
    if(threads>1) workers().grow(threads);
    speed_mode=true;
    ntt::Gpu gpu;
    const u64 n=N-1;
    const u64 size=(3321929*n+999999)/1000000;
    for(u64 G=first;G<=4096;G*=2) {
        ++s.passes;
        const u64 P=128*((size+2*G+16+127)/128)-G;
        const u64 small=(P+64+46)/47;
        constexpr u64 W=paired_tree::tiles;
        const bool paired=small>W*128;
        const u64 count=paired?W*((P+255+47*W)/(47*W)):small-1;
        s.precision=P;
        s.guard=G;
        s.terms=count+1;
        s.paired=paired;
        std::atomic<bool> ready{false};
        auto root=[&]{
            const auto t=Clock::now();
            if(s.device.empty()) {
                gpu.init(ntt::source);
                s.device=gpu.name;
                s.init=elapsed(t);
            }
            DeviceScope owner(gpu,nullptr,s.root_calls);
            auto y=cubic_root_shift(n,P,G);
            s.root+=elapsed(t);
            ready.store(true,std::memory_order_release);
            return y;
        };
        std::future<mpz_class> pending;
        if(threads>1) {
            pending=std::async(std::launch::async,[&] {
                const int prev=flint_set_num_workers(0);
                auto y=root();
                flint_reset_num_workers(prev);
                flint_cleanup();
                return y;
            });
        }
        mpz_class y;
        if(threads==1)y=root();
        DeviceScope owner(gpu,&ready,s.tree_calls);
        auto t=Clock::now();
        mpz_class x;
        const bool pipelined=paired && threads>1 && count>=W*1024;
        if(pipelined) {
            x=pipeline::evaluate(count,threads,P,s.tree,s.ratio,s.ratio_calls);
        }else if(paired) {
            auto z=paired_tree::evaluate(count,threads);
            s.tree+=elapsed(t);
            t=Clock::now();
            DeviceScope ratio(gpu,&ready,s.ratio_calls);
            x=paired_quotient(std::move(z),P);
        }else{
            // Small runs use the exact rational directly.
            auto z=split_series_edges(small,threads);
            s.tree+=elapsed(t);
            t=Clock::now();
            x=inverse_sum(std::move(z),P);
        }
        if(!pipelined)s.ratio+=elapsed(t);
        if(threads>1)y=pending.get();
        s.gpu_bytes=gpu.buffer_bytes();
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
        if(argc<2)throw std::invalid_argument("usage: extract_gpu POSITION [--threads=T] [--guard=G] [--timing]");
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
            std::cerr<<"{\"engine\":\"halves-gpu\",\"certified\":true,\"N\":"<<N
                <<",\"threads\":"<<threads<<",\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
                <<",\"paired\":"<<(s.paired?"true":"false")<<",\"K\":"<<s.terms<<",\"P\":"<<s.precision
                <<",\"tree\":"<<s.tree<<",\"root\":"<<s.root<<",\"ratio\":"<<s.ratio
                <<",\"device\":"<<std::quoted(s.device)<<",\"gpu_init\":"<<s.init<<",\"gpu_bytes\":"<<s.gpu_bytes
                <<",\"gpu_root_calls\":"<<s.root_calls<<",\"gpu_tree_calls\":"<<s.tree_calls<<",\"gpu_ratio_calls\":"<<s.ratio_calls
                <<",\"product\":"<<s.product<<",\"total\":"<<s.total<<"}\n";
        }
    }catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
}
#endif
