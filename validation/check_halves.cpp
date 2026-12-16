// Validate auxiliary factors without a reference decimal expansion.
#define HALVES_TEST
#include "../decimal_extract_halves.cpp"

static void require(bool ok,const char* what) {
    if(!ok) throw std::runtime_error(what);
}
int main() {
    try {
        using namespace halves;
        speed_mode=true;
        flint_set_num_threads(4);
        workers().grow(4);
        unsigned roots=0,recips=0,paired=0,blocks=0,edges=0;
        for(u64 G:{8,48,96,512,4096}) for(u64 n:{0,1,2,40,100,256,422,1019,4096,
                                                    5187,15579,50101,99731,193221}) {
            const u64 size=(3321929*n+999999)/1000000;
            const u64 P=128*((size+2*G+16+127)/128)-G;
            const auto y=cubic_root_shift(n,P,G);
            mpz_class target=power(10,2*n)*10005UL;
            target<<=bitcount(2*G);
            require((y-1)*(y-1)<target && (y+1)*(y+1)>target,"shifted radical");
            ++roots;
        }
        gmp_randclass gen(gmp_randinit_mt);
        gen.seed(239UL);
        for(u64 p:{80,16383,16384,16385,49152,49153,98317,312003,919123}) {
            for(u64 b:{p+16,p+1111,p+p/2+17}) for(int type=0;type<6;++type) {
                mpz_class t=mpz_class(1)<<bitcount(b-1);
                if(type==1) ++t;
                else if(type==2) t=2*t-1;
                else if(type>2) t+=gen.get_z_bits(bitcount(b-1));
                const auto r=reciprocal_lift(t,b,p);
                const mpz_class target=mpz_class(1)<<bitcount(b+p);
                require(abs(t*r-target)<t,"reciprocal");
                ++recips;
            }
        }
        const paired_tree::PackedPlan fast(512);
        const edge_split::TilePlan ref(512);
        for(u64 w=2;w<=64;w*=2) for(u64 l:{0ULL,1ULL,31ULL,60ULL,123ULL,42011ULL,
                      7000000ULL,8388543ULL,8388544ULL,8388605ULL,25678901ULL,35339651ULL}) {
            for(u64 j=0;j<5;++j) {
                const u64 start=l+j,end=start+w;
                const auto a=fast.block(start,end,start+1,end+1);
                const auto b=ref.tile<false>(start,end,start+1,end+1);
                require(a.p==b.p && a.q==b.q && a.t==b.t,"fixed-limb group");
                ++blocks;
            }
        }
        for(u64 width:{128,129,191,255,256,257,323,501}) {
            const u64 n=width*paired_tree::tiles;
            const auto primes=edge_split::sieve(n);
            for(u64 w=width;w<n;w*=2) for(u64 l=0;l<n;l+=2*w) {
                auto a=paired_tree::factors(primes,l,l+w,l+2*w);
                auto b=edge_split::factors(primes,l,l+w,l+2*w);
                require(a.left==b.left && a.right==b.right,"prime intervals");
                ++edges;
            }
            auto z=paired_tree::evaluate(n,width&1?1:4);
            auto exact=split_series(n+1,4);
            // Independently derive the ratio of denominators by division.
            const mpz_class q2=z.Q*z.Q;
            require(exact.q%q2==0,"denominator divisibility");
            const mpz_class f=exact.q/q2;
            require(z.T*z.Q*f+z.weight*z.right==exact.t,"two halves");
            const u64 P=n*47-256;
            auto x=paired_quotient(std::move(z),P);
            const mpz_class target=(exact.q*426880UL)<<bitcount(P);
            require(abs(x*exact.t-target)<exact.t,"scaled quotient");
            ++paired;
        }
        Timing s;
        require(extract(32,1,48,s)=="028841971693" && s.passes==2,"decimal retry");
        std::cout<<"PASS "<<roots<<" roots, "<<recips<<" reciprocals, "
                 <<blocks<<" fixed blocks, "<<edges<<" prime intervals, "
                 <<paired<<" exact splits and quotients, 1 boundary retry\n";
    } catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
