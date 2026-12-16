// Independent exact tests of divisor and frequency identities.
#define ORBIT_CHECK
#define ORBIT_TEST
#include "../decimal_extract_orbit.cpp"
using namespace orbit;
#define check(ok) do { if(!(ok))throw std::logic_error("orbit arithmetic mismatch: " #ok); } while(0)
static Z content(unsigned s) {
    Z f,l;
    mpz_fac_ui(f.get_mpz_t(),s);
    l=1;
    for(unsigned i=1;i<=s;++i)mpz_lcm_ui(l.get_mpz_t(),l.get_mpz_t(),i);
    f/=l;
    f>>=mpz_scan1(f.get_mpz_t(),0);
    return f;
}
// A_k as product over symmetric half-integer poles, independent of
// the w_{k+1}/w_k quotient used by the extractor.
static mpq_class pole(unsigned m,unsigned k) {
    Z num,den=1;
    mpz_fac_ui(num.get_mpz_t(),2*m-1);
    for(unsigned j=1;j<=m;++j)den*=Z(2*j-1)*(2*j-1)-4*Z(k)*k;
    mpq_class result((k%2?-2:2)*num,den);
    result.canonicalize();
    return result;
}
int main() {
    unsigned intervals=0,weights=0;
    for(unsigned f:{3,6})for(unsigned j:{4,8,12,16,24,52,96,128}) {
        const unsigned m=2*j;
        const auto ps=primes(std::max(2*m,127*f));
        Z ref;
        mpz_bin_uiui(ref.get_mpz_t(),2*m,m);
        check(binomial(m,ps)==ref);
        Plan p{m,f,true,{}},raw{m,f,false,{}};
        for(unsigned w:{1,2,3,4,5,7,11,15,16,31,48,65,91,127}) {
            p.plan(w,ps);
            for(unsigned l:{0u,j/3,j+1}) {
                const auto a=p.split(l,l+w,1),b=raw.split(l,l+w,1);
                const Z d=content(f*w);
                check(a.t*d==b.t && a.p*d==b.p && a.q*d==b.q);
                ++intervals;
            }
        }
        const auto c0=pole(m,0);
        mpq_class w=1,sum=0;
        for(unsigned i=1;i<=3*j/f;++i) {
            p.plan(i,ps);
            const unsigned k=i*f;
            const auto moving=pole(m,k);
            w=moving/c0;
            const mpq_class v=f==3?moving:mpq_class(4*moving-3*pole(m-1,k));
            const Z normal=f==3?Z(1):Z(2*m-1)*(2*m-2);
            check(v*normal==p.weight(k)*moving);
            sum+=v*normal/c0;
            auto z=p.split(0,i,1);
            check(w*z.q==z.p && sum*z.q==z.t);
            ++weights;
        }
    }
    check(power(16,5)*(Z(1)<<38)<power(3125,5));
    std::cout<<"PASS "<<intervals<<" signed content checks, "<<weights<<" exact spectral checks\n";
}
