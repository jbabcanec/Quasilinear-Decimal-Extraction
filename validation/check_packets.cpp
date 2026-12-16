// Direct enumeration of parity classes to test the growing filter.
#define PACKETS_TEST
#define PACKETS_CHECK
#include "../decimal_extract_packets.cpp"
using namespace packets;
static void check(bool b) {
    if(!b)throw std::logic_error("packet identity failed");
}
int main() {
    unsigned checks=0,intervals=0;
    for(unsigned s:{2,3,4,5,7,8,9,11,16,21,32,45,62,81}) {
        const unsigned B=2*s+5,m=B+s-1,d=2*s,count=std::min(s+5,40u);
        auto f=make_filter(B,s,0,s);
        Samples points(d,count+1);
        points.build(1,0,count+1);
        points.evaluate(1,0,count+1,f.t);
        const auto ps=primes(std::max(2*m,d*count));
        // A_k(B)/A_0(B) by the original first-order Fourier recurrence.
        std::vector<mpq_class> v(d*count+s);
        v[0]=1;
        for(int i=1;i<int(v.size());++i)
            v[i]=v[i-1]*(2*int(B)-2*i+1)/(2*int(B)+2*i-1);
        mpq_class start=mpq_class(power(4,m-B)*B*binomial(B,ps))/(m*binomial(m,ps));
        Plan plan{m,d,true,{}};
        plan.plan(count,ps);
        Z c=1,l=1;
        mpz_fac_ui(c.get_mpz_t(),d);
        for(unsigned j=1;j<=d;++j)mpz_lcm_ui(l.get_mpz_t(),l.get_mpz_t(),j);
        c/=l;
        c>>=mpz_scan1(c.get_mpz_t(),0);
        const Blocks blocks{plan,points.values,c};
        mpq_class sum=0;
        for(unsigned j=0;j<=count;++j) {
            mpq_class expected=0;
            for(int h=1-int(s);h<int(s);h+=2)expected+=v[std::abs(int(d*j)+h)];
            if(j) {
                sum+=expected;
                plan.plan(j,ps);
                auto z=blocks.split(0,j,1);
                check(sum*z.q*f.b==start*z.t);
                check(expected*z.q*f.b==start*z.p*points.values[j]);
                ++intervals;
            }else check(expected*f.b==start*points.values[j]);
            ++checks;
        }
    }
    std::cout<<"PASS "<<checks<<" exact packet identities, "<<intervals<<" interval sums\n";
}
