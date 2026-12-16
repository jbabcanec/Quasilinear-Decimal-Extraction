// CPU-only residual and factor checks. Link the same three C objects as
// decimal_extract_cpu.cpp, including decimal_cpu_cycle.o in place of cpu_fast.o.
#define HALVES_TEST
#include "../decimal_extract_cpu.cpp"
namespace halves {
#include "../decimal_cpu_cycle.hpp"
}

static void require_cycle(bool condition,const char* message) {
    if(!condition) throw std::runtime_error(message);
}
int main() {
    try {
        flint_set_num_threads(1);
        speed_mode=true;
        halves::cpu_fft_init();
        halves::cycles::Workspace scratch;
        gmp_randclass rng(gmp_randinit_default);
        unsigned cyclic=0,shortened=0,roots=0,quotients=0;
        for(unsigned len:{2400,2821,3500,3721,4200,4650,5120,5580,6160,7380,10300,14100,53000}) {
            for(int mode=0;mode<3;++mode) {
                mpz_class a=rng.get_z_bits(64*len-1),b=rng.get_z_bits(64*(len*3/4)-1);
                if(mode==2) a=(mpz_class(1)<<(64*len))-1;
                const auto& v=mode==1?b:a;
                u64 B;
                const auto z=halves::cycles::multiply(a,v,64*len+8,B);
                if(!B) {
                    require_cycle(z==a*v,"ordinary product fallback");
                    continue;
                }
                ++cyclic;
                const mpz_class mod=(mpz_class(1)<<bitcount(B))-1;
                require_cycle(z>=0 && z<=mod && (a*v-z)%mod==0,"cyclic product");
            }
        }
        require_cycle(cyclic>0,"no cyclic products tried");
        // Make controlled residuals, both signs, at the eight-prime boundary.
        for(unsigned offset:{0,13,1001,24444,53000}) {
            const u64 b=188*4096+offset,m=4*b/5,shift=b+1;
            mpz_class x=rng.get_z_bits(bitcount(m)),t=rng.get_z_bits(bitcount(b));
            mpz_setbit(x.get_mpz_t(),bitcount(m-1));
            mpz_setbit(t.get_mpz_t(),bitcount(b-1));
            for(int sign:{-1,1}) {
                const mpz_class v=x*t;
                mpz_class odd=v>>bitcount(shift);
                if(sign>0)++odd;
                const mpz_class e=(odd<<bitcount(shift))-v;
                mpz_class r;
                require_cycle(halves::cycles::short_error(r,x,t,odd,shift,b,0),
                              "short transform not exercised");
                require_cycle(r==e,"short transform reconstruction");
                ++shortened;
            }
        }
        for(u64 n:{0,1,9,55,4095,50000,300001,760011}) for(u64 G:{8,96,4096}) {
            const u64 P=128*((((3321929*n+999999)/1000000)+2*G+16+127)/128)-G;
            const auto y=halves::cyclic_root_shift(n,P,G);
            require_cycle(y==halves::cubic_root_shift(n,P,G),"radical mismatch");
            mpz_class target;
            mpz_ui_pow_ui(target.get_mpz_t(),10,static_cast<unsigned long>(2*n));
            target*=10005UL;
            target<<=bitcount(2*G);
            require_cycle((y-1)*(y-1)<target && target<(y+1)*(y+1),"radical bound");
            ++roots;
        }
        for(u64 count:{16384,16512,20096,24192,27392,28672,33664,39424}) {
            const auto z=halves::paired_tree::evaluate(count,1);
            const u64 P=47*count-256,l=z.length;
            const auto ref=halves::paired_quotient(z,P);
            auto f=power(3,2*halves::edge_split::ternary_sum(l)-halves::edge_split::ternary_sum(2*l));
            f<<=bitcount(3*__builtin_popcountll(l));
            const mpz_class num=(426880UL*z.Q*z.Q*f)<<bitcount(P);
            const mpz_class den=z.T*z.Q*f+z.weight*z.right;
            for(bool shorten:{false,true}) {
                const auto x=halves::cyclic_paired_quotient(z,P,1,shorten);
                require_cycle(x==ref,"paired quotient mismatch");
                require_cycle(abs(x*den-num)<den,"paired quotient bound");
                ++quotients;
            }
        }
        std::cout<<cyclic<<" cyclic products, "<<shortened<<" shortened products, "
                 <<roots<<" roots, "<<quotients<<" quotients passed\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
