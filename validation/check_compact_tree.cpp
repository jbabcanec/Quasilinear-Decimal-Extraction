// Build with the same CPU FFT objects and flags as decimal_extract_compact.
#define HALVES_TEST
#include "../decimal_extract_compact.cpp"

int main() {
    try {
        using namespace halves;
        speed_mode=true;
        flint_set_num_threads(4);
        cpu_fft_init();
        workers().grow(4);

        const mpz_class x=power(2,32769)-3,y=7-power(2,36029);
        for(unsigned shift:{0,1,63,64,65,127}) {
            if(compact_tree::shifted_product(x,y,shift)!=((x*y)<<shift) ||
               compact_tree::shifted_product(y,y,shift)!=((y*y)<<shift))
                throw std::runtime_error("shifted product mismatch");
        }

        unsigned checked=0;
        for(u64 w:{128,129,255,512,1025,4097}) {
            const u64 n=compact_tree::tiles*w;
            const auto ref=cpu_tree::evaluate(n,4);
            for(unsigned lanes:{1,3,8,32}) {
                const auto z=compact_tree::evaluate(n,lanes==1?1:4,lanes);
                if(z.length!=ref.length || z.T!=ref.T || z.Q!=ref.Q ||
                   z.right!=ref.right || z.weight!=ref.weight)
                    throw std::runtime_error("tree mismatch at width "+std::to_string(w)+
                                             " lanes "+std::to_string(lanes));
                ++checked;
            }
            // Reassemble the two halves independently against the canonical
            // full series split (including the k=0 constant).
            const auto full=split_series(n+1,1);
            const mpz_class q2=ref.Q*ref.Q,f=full.q/q2;
            if(ref.length!=n/2 || f*q2!=full.q || ref.T*ref.Q*f+ref.right*ref.weight!=full.t)
                throw std::runtime_error("series mismatch at width "+std::to_string(w));
        }
        cpu_fft_release();
        std::cout<<"PASS "<<checked<<" compact trees, 6 full series, 12 shifted products\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
