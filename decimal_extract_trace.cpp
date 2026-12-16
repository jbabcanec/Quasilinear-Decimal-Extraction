// Direct base-ten extraction by Gaussian power sums and prime projection.
// See validation/trace_extraction_2026-12-14.md for identities and limits.
// g++ -O3 -march=native -std=c++17 -pthread decimal_extract_trace.cpp -lflint -lgmpxx -lgmp -o extract_trace.exe
#include <gmpxx.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <complex>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace trace {
using u64=std::uint64_t;
using i64=std::int64_t;
using Clock=std::chrono::steady_clock;
using C=std::complex<i64>;
constexpr unsigned D=11, R=2*D;
constexpr C P[D+1]={{1,0},{0,0},{0,-1},{-1,-2},{2,1},{-3,-4},
                    {0,-2},{-3,3},{-1,0},{2,-2},{-4,0},{-1,-1}};
static double secs(Clock::time_point a) {
    return std::chrono::duration<double>(Clock::now()-a).count();
}
static u64 bits(u64 x) {return x?64-__builtin_clzll(x):0;}
static i64 unit(unsigned m) {
    // Imaginary part of the power sum for (X+i)^8.
    return m%2 ? ((m&2)?8:-8) : 0;
}
struct Poly {
    fmpz_poly_t v;
    Poly(){fmpz_poly_init(v);}
    ~Poly(){fmpz_poly_clear(v);}
    Poly(Poly&& x) noexcept:Poly(){fmpz_poly_swap(v,x.v);}
    Poly& operator=(Poly&& x) noexcept {fmpz_poly_swap(v,x.v);return *this;}
};
struct Z {
    fmpz_t v;
    explicit Z(u64 x=0){fmpz_init_set_ui(v,x);}
    ~Z(){fmpz_clear(v);}
    Z(Z&& x) noexcept:Z(){fmpz_swap(v,x.v);}
    Z& operator=(Z&& x) noexcept {fmpz_swap(v,x.v);return *this;}
    mpz_class gmp() const {mpz_class x;fmpz_get_mpz(x.get_mpz_t(),v);return x;}
};
struct Recurrence {
    std::array<i64,R+1> coef{};
    std::array<i64,2*R> im{};
    Poly characteristic;
    Recurrence() {
        // S_m=sum roots(P)^m. The real recurrence for Im S has
        // characteristic P*conj(P). The extra seeds serve the final dot product.
        for(unsigned a=0;a<=D;++a) for(unsigned b=0;b<=D;++b)
            coef[a+b]+=(P[a]*std::conj(P[b])).real();
        for(unsigned i=0;i<=R;++i)
            fmpz_poly_set_coeff_si(characteristic.v,R-i,coef[i]);
        C s[2*R] = {};
        for(unsigned k=1;k<2*R;++k) {
            if(k<=D) s[k]=-i64(k)*P[k];
            for(unsigned j=1;j<k && j<=D;++j) s[k]-=P[j]*s[k-j];
            im[k]=s[k].imag();
        }
    }
    Poly multiply(const Poly& a,const Poly& b) const {
        Poly p,t;
        fmpz_poly_mul(t.v,a.v,b.v);
        fmpz_poly_rem(p.v,t.v,characteristic.v);
        return p;
    }
    Poly jump(u64 k) const {
        Poly x;
        if(k<R) {fmpz_poly_set_coeff_si(x.v,k,1);return x;}
        auto h=jump(k/2);
        auto z=multiply(h,h);
        if(k&1) {
            Poly t;
            fmpz_poly_shift_left(t.v,z.v,1);
            fmpz_poly_rem(z.v,t.v,characteristic.v);
        }
        return z;
    }
    // The linear functional sends X^m to Im S_m. Evaluate it on the
    // product directly, without materializing a large final polynomial.
    Z dot(const Poly& a,const Poly& anchor) const {
        Z sum;
        for(i64 j=0;j<a.v->length;++j) {
            Z seed;
            for(i64 i=0;i<anchor.v->length;++i)
                fmpz_addmul_si(seed.v,anchor.v->coeffs+i,im[i+j]);
            fmpz_addmul(sum.v,seed.v,a.v->coeffs+j);
        }
        return sum;
    }
};
static i64 inverse(u64 a,u64 q) {
    i64 s=1,t=0;
    while(q) {
        const u64 d=a/q;
        const i64 v=s-static_cast<i64>(d)*t;
        a-=d*q;std::swap(a,q);s=t;t=v;
    }
    if(a!=1) throw std::logic_error("nonunit in prime projection");
    return s;
}
static u64 tenmod(u64 n,u64 q) {
    u64 z=1,a=10;
    while(n){if(n&1)z=z*a%q; a=a*a%q; n>>=1;}
    return z;
}
static u64 positive(i64 x,u64 q) {
    x%=static_cast<i64>(q);
    return x<0 ? x+q : x;
}
static std::vector<unsigned> primes_to(u64 limit) {
    std::vector<bool> composite(limit+1);
    std::vector<unsigned> ps;
    for(u64 p=2;p<=limit;++p) if(!composite[p]) {
        ps.push_back(static_cast<unsigned>(p));
        if(p<=limit/p) for(u64 j=p*p;j<=limit;j+=p)composite[j]=true;
    }
    return ps;
}
struct PrimePart {u64 residue,q;};
// All m=p*j<=H in one p-channel. If p^e || p*j then modulo p^e,
// U_(p*j) = Frobenius_p(U_j) and 10^(n-p*j) = 10^(n-j).
// Walk the *short* recurrence j=1..H/p, keeping only residues mod q.
static PrimePart channel(const Recurrence& rec,u64 n,u64 H,u64 p) {
    u64 q=p;
    while(q<=H/p) q*=p;
    const u64 last=H/p;
    i64 state[R]={};
    u64 acc=0;
    for(u64 j=1;j<=last;++j) {
        i64 z=0;
        if(j<R) z=rec.im[j];
        else {
            for(unsigned k=1;k<=R;++k) z-=rec.coef[k]*state[(j-k)%R];
        }
        state[j%R]=z%static_cast<i64>(q);
        u64 d=j,v=p;
        while(d%p==0){d/=p;v*=p;}
        const u64 num=positive((p%4==1 ? -4 : 4)*(state[j%R]+unit(j)),v);
        const u64 reduced=num*positive(inverse(d%v,v),v)%v;
        acc=(10*acc+(q/v)*reduced)%q;
    }
    return {acc*tenmod(n-last,q)%q,q};
}
static mpz_class words(const Recurrence& rec,u64 n,u64 H,unsigned threads,
                       const std::vector<unsigned>& primes) {
    // The cutoff leaves enough factors of 10 to cancel 2 and 5.
    std::vector<mpz_class> sum(threads);
    std::atomic<std::size_t> next{0};
    auto worker=[&](unsigned id) {
        constexpr unsigned width=128;
        unsigned __int128 acc=0;
        while(true) {
            const auto start=next.fetch_add(16);
            if(start>=primes.size() || primes[start]>H) break;
            for(std::size_t j=start;j<std::min(start+16,primes.size());++j) {
                const u64 p=primes[j];
                if(p==2||p==5||p>H) continue;
                const auto part=channel(rec,n,H,p);
                using U=unsigned __int128;
                // floor(2^128 * residue/q), with the carry intentionally
                // discarded. No precision is lost modulo one.
                const U x=U(part.residue)<<64;
                const U y=(x%part.q)<<64;
                acc+=((x/part.q)<<64)+y/part.q;
            }
        }
        static_assert(sizeof(acc)*8==width);
        mpz_import(sum[id].get_mpz_t(),1,1,sizeof(acc),0,0,&acc);
    };
    std::vector<std::thread> pool;
    for(unsigned t=1;t<threads;++t) pool.emplace_back(worker,t);
    worker(0);
    for(auto& t:pool)t.join();
    mpz_class v;
    for(auto& x:sum) v+=x;
    return v;
}

// Polynomial numerators share a scalar LCM. On [lo,hi) the value is
// sum 10^(hi-1-j) X^(j-lo)/j, reduced modulo the characteristic.
struct Row {Poly a; Z den;};
struct Plan {
    const Recurrence& rec;
    const std::vector<unsigned>& primes;
    std::vector<Poly> steps;
    std::vector<Z> tens;
    Plan(const Recurrence& r,const std::vector<unsigned>& ps,u64 len):rec(r),primes(ps) {
        for(u64 w=1;w<len;w*=2) {
            if(w==1){ steps.push_back(rec.jump(1)); tens.emplace_back(10); }
            else {
                steps.push_back(rec.multiply(steps.back(),steps.back()));
                Z p;
                fmpz_mul(p.v,tens.back().v,tens.back().v);
                tens.push_back(std::move(p));
            }
        }
    }
    // One copy of p per power p^e present in both children.
    Z common(u64 lo,u64 mid,u64 hi) const {
        std::vector<Z> factors;
        u64 pack=1;
        for(u64 p:primes) {
            if(p>=hi-lo) break;
            for(u64 q=p;q<hi-lo;q*=p) {
                const u64 m=(mid-1)/q;
                if(m==(lo-1)/q || m==(hi-1)/q) continue;
                if(pack>UINT64_MAX/p) {factors.emplace_back(pack);pack=1;}
                pack*=p;
            }
        }
        factors.emplace_back(pack);
        while(factors.size()>1) {
            const std::size_t count=factors.size();
            for(std::size_t i=0;2*i+1<count;++i)
                fmpz_mul(factors[i].v,factors[2*i].v,factors[2*i+1].v);
            if(count&1) factors[count/2]=std::move(factors.back());
            factors.resize((count+1)/2);
        }
        return std::move(factors.front());
    }
    Row merge(Row l,Row r,u64 lo,u64 mid,u64 hi) const {
        const auto g=common(lo,mid,hi);
        Z dl,dr;
        fmpz_divexact(dl.v,l.den.v,g.v);
        fmpz_divexact(dr.v,r.den.v,g.v);
        fmpz_mul(l.den.v,l.den.v,dr.v);
        const auto k=__builtin_ctzll(mid-lo);
        auto t=rec.multiply(steps[k],r.a);
        if(hi-mid==mid-lo) fmpz_mul(dr.v,dr.v,tens[k].v);
        else {
            Z p(10);
            fmpz_pow_ui(p.v,p.v,hi-mid);
            fmpz_mul(dr.v,dr.v,p.v);
        }
        fmpz_poly_scalar_mul_fmpz(l.a.v,l.a.v,dr.v);
        fmpz_poly_scalar_addmul_fmpz(l.a.v,t.v,dl.v);
        return l;
    }
    Row build(u64 lo,u64 hi,u64 w) const {
        if(hi-lo<=R) {
            Row r;
            fmpz_one(r.den.v);
            for(u64 j=lo;j<hi;++j) {Z x(j);fmpz_lcm(r.den.v,r.den.v,x.v);}
            Z p(1),v;
            for(u64 j=hi;j-->lo;) {
                fmpz_divexact_ui(v.v,r.den.v,j);
                fmpz_mul(v.v,v.v,p.v);
                fmpz_poly_set_coeff_fmpz(r.a.v,j-lo,v.v);
                fmpz_mul_ui(p.v,p.v,10);
            }
            return r;
        }
        while(w/2>=hi-lo) w/=2;
        const u64 mid=lo+w/2;
        auto a=build(lo,mid,w/2);
        auto b=build(mid,hi,w/2);
        return merge(std::move(a),std::move(b),lo,mid,hi);
    }
};

template<class F>
static void run(unsigned threads,u64 count,F f) {
    const unsigned total=std::min<u64>(threads,count);
    if(total<=1){for(u64 i=0;i<count;++i)f(i);return;}
    std::atomic<u64> cursor{0};
    auto worker=[&] {
        const int before=flint_set_num_workers(threads/total-1);
        for(;;) {
            const auto i=cursor.fetch_add(1);
            if(i>=count)break;
            f(i);
        }
        flint_reset_num_workers(before);
    };
    std::vector<std::thread> pool;
    for(unsigned j=1;j<total;++j) pool.emplace_back([&]{worker();flint_cleanup();});
    worker();
    for(auto& t:pool)t.join();
}
static Row tree(const Plan& plan,u64 lo,u64 hi,unsigned threads) {
    const u64 width=u64(1)<<bits((hi-lo-1)/(threads*2));
    std::vector<Row> rows((hi-lo+width-1)/width);
    run(threads,rows.size(),[&](u64 i){
        const u64 a=lo+i*width;
        rows[i]=plan.build(a,std::min(hi,a+width),width);
    });
    for(u64 w=width; rows.size()>1;w*=2) {
        std::vector<Row> next((rows.size()+1)/2);
        run(threads,rows.size()/2,[&](u64 i){
            const u64 a=lo+2*i*w;
            next[i]=plan.merge(std::move(rows[2*i]),std::move(rows[2*i+1]),a,a+w,std::min(hi,a+2*w));
        });
        if(rows.size()&1) next.back()=std::move(rows.back());
        rows.swap(next);
    }
    return std::move(rows.front());
}

struct Stats {
    u64 H=0,M=0,denbits=0,primes=0;
    double word=0,tree=0,finish=0,total=0;
};
static std::string extract(u64 N,unsigned threads,Stats& stats) {
    const auto start=Clock::now();
    flint_set_num_threads(threads);
    const Recurrence rec;
    constexpr u64 G=128;
    const u64 n=N-1;
    const u64 H=stats.H=n-std::min(n,bits(n));
    // |roots| < 1.62. (10/1.62)^8 > 2^21 and 10^1000 < 2^3322.
    const u64 M=stats.M=(8*(3322*n+1000*(G+10))+20999)/21000;
    const auto primes=primes_to(std::max(H,M-H));
    stats.primes=std::upper_bound(primes.begin(),primes.end(),H)-primes.begin();
    auto acc=words(rec,n,H,threads,primes);
    // A few residual terms of 32 atan(1/10). After n+G the
    // geometric bound is much smaller than one dyadic unit.
    u64 errors=stats.primes+3;
    for(u64 j=H+1;j<=std::min(M,n+G);++j) if(unit(j)) {
        mpz_class x=static_cast<long>(-4*unit(j)),y=static_cast<unsigned long>(j),ten;
        mpz_ui_pow_ui(ten.get_mpz_t(),10,static_cast<unsigned long>(n>=j?n-j:j-n));
        if(n>=j)x*=ten;else y*=ten;
        x<<=G;
        mpz_fdiv_q(x.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
        acc+=x;
        ++errors;
    }
    stats.word=secs(start);
    auto timer=Clock::now();
    const Plan plan(rec,primes,M-H);
    auto row=tree(plan,H+1,M+1,threads);
    stats.tree=secs(timer);
    timer=Clock::now();
    auto anchor=rec.jump(H+1);
    auto num=rec.dot(row.a,anchor);
    fmpz_mul_si(num.v,num.v,-4);
    Z scale(10),rem;
    fmpz_pow_ui(scale.v,scale.v,M-n);
    fmpz_mul(row.den.v,row.den.v,scale.v);
    stats.denbits=fmpz_bits(row.den.v);
    fmpz_fdiv_r(rem.v,num.v,row.den.v);
    fmpz_mul_2exp(rem.v,rem.v,G);
    fmpz_fdiv_q(rem.v,rem.v,row.den.v);
    acc+=rem.gmp();
    mpz_fdiv_r_2exp(acc.get_mpz_t(),acc.get_mpz_t(),G);
    mpz_class base,unit2=mpz_class(1)<<G;
    mpz_ui_pow_ui(base.get_mpz_t(),10,12);
    mpz_class scaled=acc*base,digit=scaled>>G,r=scaled%unit2;
    mpz_class margin=static_cast<unsigned long>(errors)*base;
    if(r<=margin || unit2-r<=margin) throw std::runtime_error("ambiguous 128-bit interval");
    stats.finish=secs(timer);
    stats.total=secs(start);
    const auto s=digit.get_str();
    return std::string(12-s.size(),'0')+s;
}
static u64 parse(const std::string& s,u64 hi) {
    if(s.empty() || s.find_first_not_of("0123456789")!=std::string::npos)
        throw std::invalid_argument("positive integer required");
    const auto x=std::stoull(s);
    if(!x||x>hi) throw std::invalid_argument("argument out of range");
    return x;
}
// Independent of the prime-channel recurrence. Expand complex Newton
// sums over the integers and project the original long indices directly.
static void selftest() {
    C v=0,w(1,1);
    for(const auto& z:P)v=v*i64(10)+z;
    for(unsigned i=0;i<8;++i)w*=C(10,-1);
    if(v!=w*i64(679))throw std::logic_error("polynomial evaluation failed");
    const Recurrence rec;
    constexpr unsigned limit=4096;
    std::vector<mpz_class> re(limit+1),im(limit+1);
    for(unsigned k=1;k<=limit;++k) {
        for(unsigned j=1;j<=D && j<=k;++j) {
            const long a=P[j].real(),b=P[j].imag();
            if(k==j){re[k]-=a*long(k);im[k]-=b*long(k);}
            else {
                re[k]-=a*re[k-j]-b*im[k-j];
                im[k]-=b*re[k-j]+a*im[k-j];
            }
        }
    }
    const auto primes=primes_to(limit);
    unsigned channels=0,terms=0;
    for(unsigned H:{25u,243u,625u,1023u,2048u,4096u}) {
        const u64 n=H+20;
        for(u64 p:primes) if(p<=H && p!=2 && p!=5) {
            const auto c=channel(rec,n,H,p);
            u64 expected=0;
            for(u64 k=p;k<=H;k+=p) {
                u64 d=k,q=1;
                while(d%p==0){d/=p;q*=p;}
                mpz_class num=im[k]+static_cast<long>(unit(k));
                num*=-4;
                const u64 t=mpz_fdiv_ui(num.get_mpz_t(),q)*tenmod(n-k,q)%q;
                // Use GMP's inverse here instead of the channel's Euclidean code.
                mpz_class inv=static_cast<unsigned long>(d),den=static_cast<unsigned long>(q);
                if(!mpz_invert(inv.get_mpz_t(),inv.get_mpz_t(),den.get_mpz_t()))
                    throw std::logic_error("unit check failed");
                expected=(expected+(t*inv.get_ui()%q)*(c.q/q))%c.q;
                ++terms;
            }
            if(expected!=c.residue)throw std::logic_error("prime channel mismatch");
            ++channels;
        }
    }
    for(unsigned lo:{1u,22u,37u,356u,3001u}) {
        const unsigned hi=lo+393;
        const Plan plan(rec,primes,hi-lo);
        auto row=tree(plan,lo,hi,1);
        auto num=rec.dot(row.a,rec.jump(lo));
        mpq_class sum=0;
        for(unsigned k=lo;k<hi;++k) {
            mpq_class term(im[k],mpz_class(k));
            term.canonicalize();
            sum=10*sum+term;
        }
        if(num.gmp()*sum.get_den()!=sum.get_num()*row.den.gmp())
            throw std::logic_error("polynomial transfer mismatch");
    }
    std::cout<<"{\"selftest\":\"PASS\",\"channels\":"<<channels
             <<",\"uncontracted_terms\":"<<terms<<",\"tree_checks\":5}\n";
}
}
int main(int argc,char** argv) {
    try {
        if(argc==2 && std::string(argv[1])=="--selftest") {
            trace::selftest();flint_cleanup_master();return 0;
        }
        if(argc<2) throw std::invalid_argument("usage: extract_trace POSITION [--threads=N] [--timing]");
        const auto N=trace::parse(argv[1],100000000);
        unsigned threads=1;
        bool timing=false;
        for(int i=2;i<argc;++i) {
            const std::string arg=argv[i];
            if(arg=="--timing") timing=true;
            else if(arg.rfind("--threads=",0)==0) threads=trace::parse(arg.substr(10),256);
            else throw std::invalid_argument("unknown option "+arg);
        }
        trace::Stats s;
        const auto digits=trace::extract(N,threads,s);
        std::cout<<digits<<"\n";
        if(timing)std::cerr<<"{\"engine\":\"trace\",\"N\":"<<N<<",\"certified\":true,\"threads\":"<<threads
            <<",\"guard\":128,\"word_end\":"<<s.H<<",\"cutoff\":"<<s.M<<",\"prime_bound_count\":"<<s.primes
            <<",\"den_bits\":"<<s.denbits<<",\"word\":"<<s.word<<",\"tree\":"<<s.tree<<",\"finish\":"<<s.finish
            <<",\"total\":"<<s.total<<"}\n";
        flint_cleanup_master();
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<"error: "<<e.what()<<"\n";
        return 1;
    }
}
