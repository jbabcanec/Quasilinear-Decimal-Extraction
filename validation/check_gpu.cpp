// Compare signed OpenCL products with GMP at every transform size.
#include "../decimal_gpu.hpp"
using namespace std;
using Clock=chrono::steady_clock;
int main(int argc,char**argv) {try{
    ntt::Gpu g;
    auto start=Clock::now();
    g.init(ntt::source);
    if(g.multiply(0,1)!=0 || g.multiply(1,-1)!=-1)throw runtime_error("small product");
    cout<<g.name<<" start="<<chrono::duration<double>(Clock::now()-start).count()<<endl;
    gmp_randclass gen(gmp_randinit_mt); gen.seed(246813UL);
    unsigned max=argc>1?stoul(argv[1]):22;
    if(max<12 || max>26)throw runtime_error("maximum power must be 12..26");
    for(unsigned k=10;k<=max;k++) {
        unsigned bits=(1u<<k)*15+1;
        mpz_class a=gen.get_z_bits(bits), b=gen.get_z_bits(bits-32);
        if(k&1)b=-b;
        auto t=Clock::now();
        auto v=g.multiply(a,b);
        auto m=Clock::now();
        auto sq=g.multiply(a,a);
        auto d=Clock::now();
        cout<<k<<" "<<bits<<" "<<chrono::duration<double>(m-t).count()<<" sq "<<chrono::duration<double>(d-m).count()<<endl;
        if(v!=a*b || sq!=a*a) {
            mpz_class diff=a*b-v;
            cerr<<"bad product "<<k<<" eq "<<(v==a*b)<<" sq "<<(sq==a*a)<<" first differing bit "<<mpz_scan1(diff.get_mpz_t(),0)<<endl;
            return 1;
        }
        if(k<=20){
          mpz_class z=(mpz_class(1)<<bits)-1;
          mpz_class w=(mpz_class(1)<<(bits/6+17))-1;
          if(g.multiply(z,z)!=z*z || g.multiply(w,z)!=w*z)throw runtime_error("carry");
          mpz_class u=gen.get_z_bits(257);
          if(g.multiply(u,a)!=u*a)throw runtime_error("uneven");
        }
    }
    cout<<"PASS "<<g.calls<<" exact products, "<<g.buffer_bytes()<<" device buffer bytes"<<endl;
}catch(const std::exception& e){cerr<<e.what()<<endl;return 1;}}
