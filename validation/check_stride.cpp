// Validate auxiliary factors without a reference decimal expansion.
#define HALVES_TEST
#include "../decimal_extract_stride.cpp"

static void require(bool ok,const char* what) {
    if(!ok) throw std::runtime_error(what);
}
int main() {
    try {
        using namespace halves;
        speed_mode=true;
        flint_set_num_threads(4);
        cpu_fft_init();
        unsigned roots=0,recips=0,paired=0,blocks=0,edges=0;
        for(u64 G:{8,48,96,512,4096}) for(u64 n:{0,1,2,40,100,256,422,1019,4096,
                                                    5187,15579,50101,99731,193221}) {
            const u64 size=(3321929*n+999999)/1000000;
            const u64 P=128*((size+2*G+16+127)/128)-G;
            const auto y=next_root_shift(n,P,G,4);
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
                const auto r=cycles::reciprocal(t,b,p);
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
        for(u64 grid:{32,64,128}) for(u64 width:{128,129,191,255,256,257,323,501}) {
            const u64 n=width*grid;
            const auto primes=stride_tree::sieve(n,4);
            const rapid_tile::Plan plan(width,primes);
            require(primes==edge_split::sieve(n),"segmented primes");
            for(u64 w=width;w<n;w*=2) for(u64 l=0;l<n;l+=2*w) {
                auto a=plan.edge(l,l+w,l+2*w);
                auto b=edge_split::factors(primes,l,l+w,l+2*w);
                require(a.left==b.left && a.right==b.right,"prime intervals");
                ++edges;
            }
            auto z=stride_tree::evaluate(n,width&1?1:4,grid,true,false);
            stride_tree::finish_right(z);
            auto exact=split_series(n+1,4);
            const mpz_class q=z.odd<<bitcount(18*z.length);
            require(q==power(640320,3*z.length),"normalized denominator");
            const mpz_class q2=q*q;
            require(q2%exact.q==0,"denominator divisibility");
            const mpz_class scale=q2/exact.q;
            require(z.T*q+z.weight*z.right==exact.t*scale,"normalized halves");
            const u64 P=n*47-256;
            auto x=stride_tree::quotient(std::move(z),P,4);
            const mpz_class target=(exact.q*426880UL)<<bitcount(P);
            require(abs(x*exact.t-target)<exact.t,"scaled quotient");
            // Validate the shortened tail against independent full integers.
            auto thin=stride_tree::evaluate(n,4,grid,true,true);
            auto inspect=thin;
            stride_tree::finish_right(inspect);
            const mpz_class exact_tail=exact.t*scale-inspect.T*q;
            const mpz_class lost=abs(exact_tail-inspect.weight*inspect.right);
            require((lost<<bitcount((4711*inspect.length)/100)) < abs(exact_tail),
                    "relative error of suffix");
            auto y=stride_tree::quotient(std::move(thin),P,4);
            require(abs(y*exact.t-target)<exact.t,"shortened quotient");
            ++paired;
        }
        require(power(53360,300)>(mpz_class(1)<<4711),"term bound");
        {
            const u64 w=110179;
            const auto ps=stride_tree::sieve(8*w,4);
            rapid_tile::Plan plan(w,ps);
            for(unsigned d:{64,8192}) {
                plan.cache.build(ps,4,d);
                for(u64 h=w*2;h<=8*w;h+=2*w) {
                    auto a=plan.edge(h-2*w,h-w,h);
                    auto b=edge_split::factors(ps,h-2*w,h-w,h);
                    require(a.left==b.left && a.right==b.right,"grouped prime intervals");
                    ++edges;
                }
            }
        }
        // Independent GMP products under concurrent scratch use and
        // multiple FLINT thread counts, including squares and negative inputs.
        std::vector<mpz_class> a,b;
        for(unsigned len:{511,512,513,700,809,1100,1301,1603,2048,3109,5100,8700,12123,23100,43333,100011}) {
            a.push_back(gen.get_z_bits(64*len));
            b.push_back(-mpz_class(gen.get_z_bits(64*(len+143))));
        }
        halves::parallel_for(a.size(),4,[&](std::size_t j){
            require(big_product(a[j],b[j])==a[j]*b[j],"concurrent product");
            require(big_product(a[j],a[j])==a[j]*a[j],"concurrent square");
        });
        // The product lengths straddle partially filled transform rows.
        // Products of all ones force carries across many reconstructed words.
        for(unsigned nt:{1,3,6,8}){
            flint_set_num_threads(nt);
            cpu_fft_init();
            for(unsigned len:{520,1011,2084,5003,9917,24900,50001,77313,125171}) {
                const mpz_class x=(mpz_class(1)<<bitcount(len*64))-1;
                const mpz_class y=(mpz_class(1)<<bitcount((len*40)-15))-3;
                const mpz_class z=gen.get_z_bits(bitcount(len*64));
                require(big_product(x,y)==x*y && big_product(x,x)==x*x,"all ones");
                require(big_product(z,x)==z*x && big_product(z,z)==z*z,"wide transforms");
            }
        }
        for(unsigned nt:{1,4}){
            Timing small,large;
            require(extract(1,nt,96,small)=="141592653589","first digit");
            require(extract(1000000,nt,96,large)=="130927562832","paired window");
        }
        Timing s;
        require(extract(32,1,48,s)=="028841971693" && s.passes==2,"decimal retry");
        std::cout<<"PASS "<<roots<<" roots, "<<recips<<" reciprocals, "
                 <<blocks<<" fixed blocks, "<<edges<<" prime intervals, "
                 <<paired<<" exact splits and quotients, 1 boundary retry\n";
    } catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}

