// CPU-only checks. Link with the FFT and cycle objects used by the extractor.
#define HALVES_TEST
#include "../decimal_extract_compact.cpp"

static void verify_compact(bool ok,const char* what) {
    if(!ok) throw std::runtime_error(what);
}

int main() {
    try {
        flint_set_num_threads(3);
        speed_mode=true;
        cpu_fft_init();
        gmp_randclass rng(gmp_randinit_default);
        unsigned slices=0,residuals=0,roots=0,quotients=0;
        for(int sign:{-1,1}) for(u64 drop=0;drop<128;++drop) {
            const u64 m=128;
            mpz_class a=rng.get_z_bits(2*m+23+drop),e=rng.get_z_bits(m);
            mpz_setbit(a.get_mpz_t(),2*m+23+drop);
            e=(e+1)*sign;
            const mpz_class original=a;
            const mpz_class v=(a>>bitcount(drop))*e;
            verify_compact(halves::compact_factors::correction_product(a,e,drop)==v,
                           "incorrect read-only slice product");
            verify_compact(a==original,"alignment changed operand");
            const u64 shift=2*m+1-drop,cut=bits(v)>m+24?bits(v)-m-24:0;
            const mpz_class expected=a+(v>>bitcount(shift))
                                      +((3*(v>>bitcount(cut))*e)>>bitcount(shift+2*m+2-cut));
            halves::compact_factors::correct(a,e,m);
            verify_compact(a==expected,"signed root corrections");
            ++slices;
        }
        for(u64 offset:{0,1,15,1001,24444,53000,65000,67000}) {
            const u64 b=188*4096+offset,m=4*b/5,d=b-m-8,shift=b+1;
            mpz_class x=rng.get_z_bits(bitcount(m)),t=rng.get_z_bits(bitcount(b));
            mpz_setbit(x.get_mpz_t(),bitcount(m-1));
            mpz_setbit(t.get_mpz_t(),bitcount(b-1));
            for(int sign:{-1,1}) {
                const mpz_class v=x*t;
                mpz_class odd=v>>bitcount(shift);
                if(sign>0)++odd;
                const mpz_class expected=((odd<<bitcount(shift))-v)>>bitcount(d);
                const auto u=halves::compact_factors::residual(x,t,odd,shift,b,d);
                verify_compact(u==expected,"compact residual");
                ++residuals;
            }
        }
        for(u64 n:{0,1,4095,50000,524287,760011,1000000}) for(u64 G:{8,96,4096}) {
            const u64 P=128*((((3321929*n+999999)/1000000)+2*G+16+127)/128)-G;
            const auto y=halves::compact_root_shift(n,P,G,3);
            verify_compact(y==halves::cubic_root_shift(n,P,G),"radical mismatch");
            mpz_class target;
            mpz_ui_pow_ui(target.get_mpz_t(),10,static_cast<unsigned long>(2*n));
            target*=10005UL;
            target<<=bitcount(2*G);
            verify_compact((y-1)*(y-1)<target && target<(y+1)*(y+1),"radical bound");
            ++roots;
        }
        for(u64 count:{16384,24192,27392,39424,49152,65536}) {
            const auto z=halves::paired_tree::evaluate(count,1);
            const u64 P=47*count-256,l=z.length;
            const auto ref=halves::paired_quotient(z,P);
            auto f=power(3,2*halves::edge_split::ternary_sum(l)-halves::edge_split::ternary_sum(2*l));
            f<<=bitcount(3*__builtin_popcountll(l));
            const mpz_class num=(426880UL*z.Q*z.Q*f)<<bitcount(P);
            const mpz_class den=z.T*z.Q*f+z.weight*z.right;
            for(unsigned nt:{1,3}) {
                const auto x=halves::compact_quotient(z,P,nt);
                verify_compact(x==ref,"paired quotient mismatch");
                verify_compact(abs(x*den-num)<den,"paired quotient bound");
                ++quotients;
            }
        }
        std::cout<<slices<<" signed slices, "<<residuals<<" residuals, "
                 <<roots<<" roots, "<<quotients<<" quotients passed\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
