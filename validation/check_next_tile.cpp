// Compile with the CPU extractor's flags and FFT objects. No saved data.
#define HALVES_TEST
#include <random>
#include "../decimal_extract_cpu.cpp"
namespace halves {
#include "../decimal_tile_next.hpp"
}

int main() {
    try {
        using namespace halves;
        speed_mode=true;
        flint_set_num_threads(1);
        cpu_fft_init();
        constexpr u64 largest=16385,offset=241111;
        const auto ps=cpu_tree::sieve(offset+largest,1);
        const edge_split::TilePlan reference(largest);
        const next_tile::Plan p128(largest,ps,128),p512(largest,ps),p2048(largest,ps,2048);
        unsigned checked=0;
        auto check=[&](u64 l,u64 w){
            const u64 h=l+w;
            const auto exact=reference.tile<false>(l,h,l,h);
            for(const auto* plan:{&p128,&p512,&p2048}) {
                auto z=plan->block(l,h,l,h);
                if(z.t!=exact.t)
                    throw std::runtime_error("incorrect T at l="+std::to_string(l)+
                            " width="+std::to_string(w)+" cell="+std::to_string(plan->cutoff));
                ++checked;
            }
        };
        // One-cell inputs, a ragged first cell, and virtual empty subtrees.
        for(u64 w:{127,128,129,255,256,257,384,511,512,513,514,1023,1024,1025,
                   1537,2048,2049,4095,4096,4097,4353,5522,8191,8193,16385}) {
            check(0,w);
            check(offset,w);
        }
        // Vary phase relative to both prime-power and binary breakpoints.
        std::mt19937_64 rng(10005);
        for(unsigned i=0;i<40;++i) {
            const u64 l=rng()%offset,w=129+rng()%3000;
            check(l,w);
        }
        std::cout<<"PASS "<<checked<<" tile comparisons\n";
        cpu_fft_release();
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
