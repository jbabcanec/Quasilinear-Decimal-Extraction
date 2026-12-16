// Orbit with a growing Chebyshev filter. See validation/orbit_packets.md.
#define ORBIT_TEST
#include "decimal_extract_orbit.cpp"
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <cmath>

namespace packets {
using namespace orbit;

struct Poly {
    fmpz_poly_t v;
    Poly(){fmpz_poly_init(v);}
    ~Poly(){fmpz_poly_clear(v);}
    Poly(const Poly&)=delete;
    Poly(Poly&& rhs):Poly(){fmpz_poly_swap(v,rhs.v);}
};
struct Integer {
    fmpz_t v;
    Integer(){fmpz_init(v);}
    Integer(const Integer&)=delete;
    ~Integer(){fmpz_clear(v);}
    Z value() const { Z x;fmpz_get_mpz(x.get_mpz_t(),v);return x; }
};
struct Filter {
    Poly a,t;
    Z b;
};
static Filter make_filter(unsigned base,unsigned s,unsigned lo,unsigned hi) {
    if(hi-lo==1) {
        Filter z;
        const U h=2ULL*(base+lo)-1;
        const U b=lo?h*(h-1):1;
        mpz_import(z.b.get_mpz_t(),1,-1,sizeof(b),0,0,&b);
        fmpz_poly_set_coeff_ui(z.a.v,0,lo?h*h:1);
        if(lo)fmpz_poly_set_coeff_si(z.a.v,1,-4);
        Z c;
        mpz_bin_uiui(c.get_mpz_t(),s+lo,2*lo+1);
        c<<=2*lo;
        c*=z.b;
        if((s-1-lo)%2)c=-c;
        Integer x;
        fmpz_set_mpz(x.v,c.get_mpz_t());
        fmpz_poly_set_coeff_fmpz(z.t.v,0,x.v);
        return z;
    }
    unsigned mid=(lo+hi)/2;
    auto l=make_filter(base,s,lo,mid),r=make_filter(base,s,mid,hi);
    Filter z;
    Integer scale;
    fmpz_set_mpz(scale.v,l.b.get_mpz_t());
    fmpz_poly_scalar_mul_fmpz(r.t.v,r.t.v,scale.v);
    fmpz_poly_mul(z.t.v,l.t.v,r.a.v);
    fmpz_poly_add(z.t.v,z.t.v,r.t.v);
    fmpz_poly_mul(z.a.v,l.a.v,r.a.v);
    z.b=l.b*r.b;
    return z;
}
// Monic product of X-(d*j)^2, then exact polynomial remainders.
// Only requested frequencies are evaluated. Small leaves use Horner.
struct Samples {
    unsigned d;
    std::vector<Z> values;
    std::vector<Poly> products;
    Samples(unsigned step,unsigned count):d(step),values(count),products(4*count) {}
    U point(unsigned i)const{return U(i)*d*i*d;}
    void build(unsigned id,unsigned lo,unsigned hi) {
        if(hi-lo==1) {
            fmpz_poly_set_coeff_si(products[id].v,0,-static_cast<slong>(point(lo)));
            fmpz_poly_set_coeff_ui(products[id].v,1,1);
            return;
        }
        unsigned mid=(lo+hi)/2;
        build(2*id,lo,mid);
        build(2*id+1,mid,hi);
        fmpz_poly_mul(products[id].v,products[2*id].v,products[2*id+1].v);
    }
    void evaluate(unsigned id,unsigned lo,unsigned hi,const Poly& p) {
        if(hi-lo<=16) {
            Integer x,y;
            for(unsigned j=lo;j<hi;++j) {
                fmpz_set_ui(x.v,point(j));
                fmpz_poly_evaluate_fmpz(y.v,p.v,x.v);
                values[j]=y.value();
            }
            return;
        }
        Poly reduced;
        fmpz_poly_rem(reduced.v,p.v,products[id].v);
        const unsigned mid=(lo+hi)/2;
        evaluate(id*2,lo,mid,reduced);
        evaluate(id*2+1,mid,hi,reduced);
    }
};
static Z interval(long start,long step,unsigned length) {
    if(length<=12) {
        Z v=1;
        for(unsigned j=0;j<length;++j)v*=start+step*static_cast<long>(j);
        return v;
    }
    const auto h=length/2;
    return interval(start,step,h)*interval(start+step*static_cast<long>(h),step,length-h);
}
struct Blocks {
    const Plan& plan;
    const std::vector<Z>& weights;
    const Z& content;
    Triple split(unsigned lo,unsigned hi,unsigned nt) const {
        if(hi-lo==1) {
            const long d=plan.fold,k=d*lo;
            Z p=interval(2*long(plan.m)-1-2*k,-2,d);
            Z q=interval(2*long(plan.m)+1+2*k,2,d);
            for(Z* x:{&p,&q}) {
#ifdef PACKETS_CHECK
                if(!mpz_divisible_p(x->get_mpz_t(),content.get_mpz_t()))
                    throw std::logic_error("inexact leaf");
#endif
                mpz_divexact(x->get_mpz_t(),x->get_mpz_t(),content.get_mpz_t());
            }
            return {p,std::move(q),p*weights[hi]};
        }
        unsigned mid=(lo+hi)/2;
        Triple a,b;
        if(nt>1 && (hi-lo)*plan.fold>=2048) {
            auto task=std::async(std::launch::async,[&]{return split(lo,mid,nt/2);});
            b=split(mid,hi,nt-nt/2);
            a=task.get();
        }else {
            a=split(lo,mid,1);
            b=split(mid,hi,1);
        }
        a.t=a.t*b.q+a.p*b.t;
        a.p*=b.p;
        a.q*=b.q;
        const Z& factor=plan.div.at(hi-lo);
        for(Z* x:{&a.p,&a.q,&a.t}) {
#ifdef PACKETS_CHECK
            if(!mpz_divisible_p(x->get_mpz_t(),factor.get_mpz_t()))
                throw std::logic_error("inexact packet");
#endif
            mpz_divexact(x->get_mpz_t(),x->get_mpz_t(),factor.get_mpz_t());
        }
        return a;
    }
};
struct Profile:Metrics {
    double polynomial=0,values=0;
    unsigned count=0,step=0;
};
static std::string solve(U N,unsigned threads,unsigned first,Profile& stats) {
    const auto start=Clock::now();
    flint_set_num_threads(threads);
    const U n=N-1;
    for(unsigned g=first;g<=4096;g*=2) {
        ++stats.passes;
        stats.guard=g;
        auto t=Clock::now();
        const U need=(3321929*n+999999)/1000000+g+5;
        const unsigned J=static_cast<unsigned>(4*((5*need+151)/152)),B=2*J;
        unsigned s=static_cast<unsigned>(std::sqrt(1.5*J));
        while(2ULL*s*s>3*J)--s;
        while(2ULL*(s+1)*(s+1)<=3*J)++s;
        const unsigned m=B+s-1,d=2*s,half=(3*J+2*d-1)/(2*d),count=2*half;
        stats.j=J;
        stats.step=d;
        stats.count=count;
        const auto ps=primes(2*m);
        Plan plan{m,d,true,{}};
        plan.plan(half,ps);
        Z leaf=1;
        for(unsigned p:ps) {
            if(p>d)break;
            for(U q=p;q<=d;q*=p)leaf*=power(p,d/q-1);
        }
        const Z pre=binomial(m,ps)*m;
        const Z multiplier=power(5,n)<<static_cast<unsigned>(2*m+1+n);
        stats.setup+=seconds(t);
        t=Clock::now();
        auto f=make_filter(B,s,0,s);
        const Z den0=pre*f.b;
        stats.polynomial+=seconds(t);
        t=Clock::now();
        Samples samples(d,count+1);
        samples.build(1,0,count+1);
        samples.evaluate(1,0,count+1,f.t);
        stats.values+=seconds(t);
        t=Clock::now();
        const Blocks blocks{plan,samples.values,leaf};
        Triple a,b;
        const bool parallel=threads>1 && J>=512;
        if(parallel) {
            auto task=std::async(std::launch::async,[&]{return blocks.split(0,half,threads/2);});
            b=blocks.split(half,count,threads-threads/2);
            a=task.get();
        }else {
            a=blocks.split(0,half,1);
            b=blocks.split(half,count,1);
        }
        stats.transfers+=seconds(t);
        stats.qbits=bits(a.q)+bits(b.q);
        t=Clock::now();
        const Z den=den0*a.q;
        auto left=[&]()->Z {return fraction(multiplier*(samples.values[0]*a.q+2*a.t),den,g);};
        auto right=[&]()->Z {return fraction(2*multiplier*a.p*b.t,den*b.q,g);};
        Z z;
        if(parallel) {
            auto task=std::async(std::launch::async,left);
            z=right();
            z+=task.get();
        }else z=left()+right();
        mpz_fdiv_r_2exp(z.get_mpz_t(),z.get_mpz_t(),g);
        const Z scale("1000000000000"),scaled=z*scale,unit=Z(1)<<g,rem=scaled%unit;
        stats.project+=seconds(t);
        if(rem<=3*scale || unit-rem<=3*scale)continue;
        const Z result=scaled>>g;
        const auto digits=result.get_str();
        stats.total=seconds(start);
        return std::string(12-digits.size(),'0')+digits;
    }
    throw std::runtime_error("unresolved digit boundary");
}
}
#ifndef PACKETS_TEST
int main(int argc,char**argv) {
    using namespace packets;
    static_assert(sizeof(slong)>=8,"need 64-bit FLINT");
    try {
        if(argc<2)throw std::invalid_argument("usage: extract_packets POSITION [--threads=T] [--guard=G] [--timing]");
        U n=number(argv[1],1,50000000);
        unsigned threads=16,guard=96;
        bool timing=false;
        for(int i=2;i<argc;++i) {
            const std::string a=argv[i];
            if(a=="--timing")timing=true;
            else if(a.rfind("--threads=",0)==0)threads=number(a.substr(10),1,64);
            else if(a.rfind("--guard=",0)==0)guard=number(a.substr(8),8,4096);
            else throw std::invalid_argument("unknown argument: "+a);
        }
        Profile s;
        std::cout<<solve(n,threads,guard,s)<<'\n';
        if(timing)std::cerr<<std::setprecision(10)
            <<"{\"engine\":\"orbit\",\"variant\":\"packets\",\"certified\":true,\"N\":"<<n
            <<",\"threads\":"<<threads<<",\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
            <<",\"fold\":"<<s.step<<",\"count\":"<<s.count<<",\"J\":"<<s.j
            <<",\"qbits\":"<<s.qbits<<",\"polynomial\":"<<s.polynomial<<",\"values\":"<<s.values
            <<",\"setup\":"<<s.setup<<",\"transfers\":"<<s.transfers
            <<",\"project\":"<<s.project<<",\"total\":"<<s.total<<"}\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
#endif
