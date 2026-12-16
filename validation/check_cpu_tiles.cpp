// Build with the CPU extractor's flags. No reference digits are needed.
#define HALVES_TEST
#include "../decimal_extract_cpu.cpp"

int main() {
    try {
        using namespace halves;
        speed_mode=true;
        flint_set_num_threads(1);
        cpu_fft_init();
        constexpr u64 offset=208123, largest=55219;
        const auto primes=cpu_tree::sieve(offset+largest,1);
        const edge_split::TilePlan reference(largest);
        unsigned checked=0;
        auto check=[&](bool ok,u64 l,u64 h,const char* part) {
            if(!ok) throw std::runtime_error(std::string(part)+" mismatch on ("+
                std::to_string(l)+","+std::to_string(h)+"]");
            ++checked;
        };

        // Compare complete triples with neither spine omitted. Only powers
        // up to 6*width enter these local cancellations, even at high offsets.
        const fast_tile::Plan local(512,primes);
        for(u64 width:{64,65,127,128,129,191,192,255,256,323,511,512}) {
            for(u64 l:{0,1,2,3,63,10003,8388543,8388544,35339651}) {
                const u64 h=l+width;
                const auto x=local.lower(l,h,h+1,h+1);
                const auto y=reference.tile<false>(l,h,h+1,h+1);
                check(x.p==y.p && x.q==y.q && x.t==y.t,l,h,"lower");
            }
        }
        // Check the ragged branch, changes of cutoff and the interval
        // factors above 65536 against the original exact cancellation tree.
        for(u64 width:{129,256,257,384,501,512,1023,1024,4096,4097,4353,5522,8193,55219}) {
            const fast_tile::Plan plan(width,primes,width<=1024?128:4096);
            for(u64 l:{u64(0),offset}) {
                const u64 h=l+width;
                const auto x=plan.block(l,h,l,h);
                const auto y=reference.tile<false>(l,h,l,h);
                check(x.t==y.t,l,h,"tile");
            }
        }
        std::cout<<"PASS "<<checked<<" CPU tile comparisons\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
