// Compare both ways to evaluate the Jacobi functions, away from the root too.
#define THETA_ROOT_TEST
#include "../decimal_extract_theta.cpp"
using namespace theta_root;
static void same(const Ball& x,const Ball& y,slong prec) {
    if(!arb_is_finite(x.v) || !arb_is_finite(y.v) || !arb_overlaps(x.v,y.v)
       || mag_cmp_2exp_si(arb_radref(x.v),-prec+48)>0
       || mag_cmp_2exp_si(arb_radref(y.v),-prec+48)>0)
        throw std::runtime_error("disjoint or insufficiently accurate enclosures");
}
int main() {
    try {
        flint_set_num_threads(1);
        Metrics s;
        unsigned tested=0,accepted=0;
        for(slong prec:{96,127,128,129,254,511,512,513,1024,2049,4096,8191}) {
            // Dyadic points strictly inside [1/24,1/22].
            for(ulong m:{2731UL,2749UL,2777UL,2816UL,2832UL,2901UL,2978UL}) {
                Ball q;arb_set_ui(q.v,m);arb_mul_2exp_si(q.v,q.v,-16);
                Values a,b;
                Ball seed;
                arb_set(seed.v,q.v);
                for(slong k=1;k<height(prec);++k)arb_mul(seed.v,seed.v,seed.v,prec+32);
                reverse(a,seed,prec,true,s);
                evaluate(b,q,prec,s);
                same(a.a,b.a,prec);same(a.da,b.da,prec);same(a.d2a,b.d2a,prec);
                same(a.f,b.f,prec);same(a.df,b.df,prec);
                ++tested;
            }
        }
        for(U n:{1,2,30,31,32,33,99,257,771,1009,4999,10000}) {
            for(U g:{8,42,48,96,129,4096}) {
                Metrics a,b;b.sparse=true;
                auto d=window(n,g,a),e=window(n,g,b);
                if(d!=e || !a.levels || a.terms || b.levels || !b.terms ||
                   (g<=42 && (a.passes<2 || b.passes<2)) ||
                   (n==32 && g==48 && (d!="028841971693" || a.passes!=2)))
                    throw std::runtime_error("window mismatch or missing retry");
                ++accepted;
            }
        }
        std::cout<<"PASS "<<tested<<" sets of 5 enclosures and "<<accepted<<" paired windows\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
