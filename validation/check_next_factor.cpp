// Link with decimal_next_quotient.o and the same FFT object as the extractor.
#define HALVES_TEST
#include "../decimal_extract_cpu.cpp"
namespace halves {
#include "../decimal_next_quotient.hpp"
}

static void verify_next(bool ok,const char* what) {
    if(!ok) throw std::runtime_error(what);
}
int main() {
    try {
        flint_set_num_threads(3);
        speed_mode=true;
        cpu_fft_init();
        gmp_randclass rng(gmp_randinit_default);
        unsigned floors=0,fast=0,rejected=0,corrections=0,roots=0,quotients=0;
        const u64 k=655360;
        const mpz_class one=mpz_class(1)<<bitcount(k);
        for(int mode:{0,1,2,3}) {
            mpz_class r=one;
            if(mode&1) r+=rng.get_z_bits(k);
            if(mode&2) r=-r;
            halves::nfac::Spectrum s;
            s.prepare(r,2*(k/64+1));
            verify_next(s.plan!=nullptr,"no prepared transform");
            for(int type:{0,1,2,3}) {
                mpz_class a=one;
                if(type==0) --a;
                if(type==1) a+=rng.get_z_bits(k);
                if(type==2) a=rng.get_z_bits(k+k/2);
                if(type==3) a=rng.get_z_bits(2*k);
                for(int sign:{-1,1}) {
                    if(sign<0) a=-a;
                    for(u64 cut:{k-73,k,k+128,k+1111}) {
                        auto z=s.high(a,cut);
                        verify_next(z==((a*r)>>bitcount(cut)),"incorrect signed high product");
                        ++floors;
                    }
                }
                std::vector<mp_limb_t> raw(mpz_size(r.get_mpz_t())+mpz_size(a.get_mpz_t()));
                const bool ok=halves::nfac::nfac_high(s.plan,raw.data(),mpz_limbs_read(a.get_mpz_t()),
                                                       mpz_size(a.get_mpz_t()),k+128);
                if(ok) ++fast;
                else ++rejected;
            }
        }
        verify_next(fast && rejected,"missing fast or guard fallback path");
        // In the negative case the signed high floor may have a magnitude
        // one bit wider than the corresponding positive floor.
        for(u64 m:{96,129,1001}) for(int offset:{-1,0,1}) for(int sign:{-1,1}) {
            mpz_class a=(mpz_class(1)<<bitcount(2*m+23))+offset;
            const mpz_class e=mpz_class(sign)<<bitcount(m);
            const mpz_class v=a*e;
            const u64 cut=bits(v)-m-24;
            const mpz_class expected=a+(v>>bitcount(2*m+1))
                                      +((3*(v>>bitcount(cut))*e)>>bitcount(4*m+3-cut));
            halves::nfac::root_corrections(a,e,m);
            verify_next(a==expected,"root correction bit length");
            ++corrections;
        }
        for(u64 n:{0,1,4095,50000,524287,760011,1000000}) for(u64 G:{8,96,4096}) {
            const u64 P=128*((((3321929*n+999999)/1000000)+2*G+16+127)/128)-G;
            const auto y=halves::next_root_shift(n,P,G,3);
            verify_next(y==halves::cubic_root_shift(n,P,G),"radical mismatch");
            mpz_class target;
            mpz_ui_pow_ui(target.get_mpz_t(),10,static_cast<unsigned long>(2*n));
            target*=10005UL;
            target<<=bitcount(2*G);
            verify_next((y-1)*(y-1)<target && target<(y+1)*(y+1),"radical bound");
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
                const auto x=halves::next_quotient(z,P,nt);
                verify_next(x==ref,"paired quotient mismatch");
                verify_next(abs(x*den-num)<den,"paired quotient bound");
                ++quotients;
            }
        }
        std::cout<<floors<<" floors, "<<fast<<" cached and "<<rejected<<" rejected guards, "
                 <<corrections<<" boundary corrections, "<<roots<<" roots, "
                 <<quotients<<" quotients passed\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
