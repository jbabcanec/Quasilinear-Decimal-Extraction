// Standalone native three-term port of validation/atom_extract.py.
// Reuse the existing GMP/FLINT arithmetic, bounds, and worker pool unchanged.
// The renamed CLI is never called here. No stream or classic core is used.
#include <array>
#include <numeric>
#include <set>
#include <tuple>
#include <unordered_map>
#define main three_term_reference_main
#include "decimal_extract_three_term.cpp"
#undef main

namespace atom {
#include "decimal_atom_factorial.hpp"
#include "decimal_atom_corrections.hpp"
#include "decimal_atom_groups.hpp"

struct Job {
    Group g;
    Family f;
    u64 begin,end,A,length,blocks;
    u64 first_row=0,terminal=0,rows=0,transitions=0;
    double euler_time=0,atom_time=0,finish_time=0;
    mpz_class result;
};
struct Config {
    unsigned threads=16;
    u64 row_limit=0;
    bool timing=false,progress=false;
};
struct Pass {
    u64 N,G,U=0,length=0,errors=1;
    double sieve=0,words=0,core=0;
    std::vector<Job> jobs;
    std::vector<u64> primes;
    explicit Pass(u64 position,u64 guard):N(position),G(guard) {}
    void prepare() {
        const u64 n=N-1;
        u64 bound=0;
        for(const auto& g:make_groups()) for(const auto& f:g.families) {
            Job j{};
            j.g=g; j.f=f;
            auto stop=[&](i64 c,u64 b) {
                const i64 x=static_cast<i64>(n)+c;
                return !b ? UINT64_MAX : x<0 ? u64(0) : u64(x)/b+1;
            };
            j.begin=std::min(stop(f.c2,g.b2),stop(f.c5,g.b5));
            j.end=family_cutoff(g,f,n,G+1)+1;
            j.A=f.A+f.a*j.begin;
            bound=std::max(bound,f.A+f.a*j.end);
            jobs.push_back(std::move(j));
        }
        const u64 L=bits(N+1),H=bits(L+1),J=std::max<u64>(64,(L+H-1)/H);
        length=std::max<u64>((N+J-1)/J,isqrt(bound)+17);
        U=bound+16*length;
        if(U>UINT32_MAX) throw std::overflow_error("prime-power word range");
        for(auto& j:jobs) {
            j.length=length;
            j.blocks=(j.end-j.begin+length-1)/length;
            j.end=j.begin+j.blocks*length;
        }
        primes=primes_to(U);
    }
};

// One p-primary residue of sum w(t)/(A+a*t). The ratio w(t-p)/w(t)
// is (-B)^p as a polynomial identity, even at p=5. Keep a running
// common denominator of units, so only one modular inverse is needed.
template<class Weight>
static u64 residue(u64 A,u64 a,u64 B,u64 count,u64 p,u64 q,Weight initial) {
    const u64 end=A+a*(count-1);
    const u64 c=end/p;
    // a=2 or 4 so p is its own inverse modulo a.
    const u64 adjust=(c-A*p)&(a-1);
    if(c<=adjust || (c-adjust)*p<A) return 0;
    u64 t=((c-adjust)*p-A)/a;
    const WordModulus M(q);
    u64 w=initial(t,M);
    if(!w) return 0;
    const u64 factor=t>=p ? (q-M.power(B,p))%q : 0;
    u64 num=0,den=1;
    for(;;) {
        u64 unit=(A+a*t)/p;
        u64 scale=q/p;
        while(scale>1 && unit%p==0) {unit/=p;scale/=p;}
        const u64 u=unit<q?unit:unit%q;
        const u64 term=scale==1?w:M.multiply(w,scale);
        num=M.multiply(num,u)+M.multiply(term,den);
        if(num>=q)num-=q;
        den=M.multiply(den,u);
        if(t<p || factor==0)break;
        t-=p;w=M.multiply(w,factor);
        if(!w)break;
    }
    return den==1?num:M.multiply(num,invmod(den,q));
}
static u64 prime_power(u64 p,u64 U) {
    u64 q=p;
    while(q*p<=U)q*=p;
    return q;
}

// The per-prime word fractions may be individually floored because no
// later division is applied to this prefix. Charge each such floor.
static mpz_class prefix(Pass& s,unsigned threads) {
    struct Task {size_t job,lo,hi;};
    std::vector<Task> tasks;
    for(size_t i=0;i<s.jobs.size();++i) {
        const auto& j=s.jobs[i];
        if(!j.begin) continue;
        const auto last=std::upper_bound(s.primes.begin(),s.primes.end(),j.A-j.f.a);
        const size_t count=last-s.primes.begin();
        for(size_t a=0;a<count;) {
            size_t b=std::min(count,a+(a<64?1:a<4096?32:8192));
            tasks.push_back({i,a,b}); a=b;
        }
        s.errors+=count;
    }
    const unsigned limbs=(s.G+63)/64;
    std::vector<WordAccumulator> parts(tasks.size(),WordAccumulator(limbs));
    parallel_for(tasks.size(),threads,[&](size_t i) {
        const auto& task=tasks[i]; const auto& j=s.jobs[task.job];
        const auto& f=j.f; const auto& g=j.g;
        for(size_t k=task.lo;k<task.hi;++k) {
            const auto p=s.primes[k],q=prime_power(p,s.U);
            auto start=[&](u64 t,const WordModulus& M) {
                u64 w=M.multiply(M.power(2,e2_of(g,f,s.N-1,t)),M.power(5,e5_of(g,f,s.N-1,t)));
                return w && ((f.sign<0)!=bool(t&1))?q-w:w;
            };
            u64 v=residue(f.A,f.a,g.B,j.begin,p,q,start);
            if(v)parts[i].add(v,static_cast<std::uint32_t>(q),false);
        }
    });
    WordAccumulator sum(limbs);
    for(const auto& part:parts) sum.absorb(part);
    ++s.errors;
    return sum.total(s.G);
}

static Rational small_fraction(const Job& j,u64 A,const Pass& s) {
    std::vector<Rational> parts;
    for(u64 p:s.primes) {
        if(p>j.length)break;
        const u64 q=prime_power(p,s.U);
        auto start=[&](u64 t,const WordModulus& M) {
            const u64 e=j.length-1-t;
            const auto v=M.power(j.g.B,e);
            return (e&1)&&v?q-v:v;
        };
        auto v=residue(A,j.f.a,j.g.B,j.length,p,q,start);
        parts.push_back({integer(v),integer(q)});
    }
    return rational_tree(std::move(parts));
}

// T=x/y is correct modulo one, z/w is within 1/8 of the true
// rational. Subtract two 4-bit floors to identify the unique integer.
// Keep y unchanged for the support-based merge.
static void restore(Rational& t,mpz_class num,const mpz_class& den) {
    num<<=4;
    mpz_class lower=t.n<<4;
    mpz_class delta=floor_div(num,den)-floor_div(lower,t.d);
    delta+=8;
    delta>>=4;
    t.n+=big_product(delta,t.d);
}

struct Row {
    u64 r;
    std::vector<Rational> terms;
};
static std::vector<Rational> euler_rows(Job& j,const Pass& pass,const Config& cfg,
                                         const std::vector<u64>& starts) {
    const u64 a=j.f.a,D=j.g.B,C=D+1,K=bits(C-1);
    const auto gain=[&](u64 w) {
        return bits(C*j.A/(a*w)) ? bits(C*j.A/(a*w))-1:0;
    };
    u64 d=gain(j.length);
    if(d<=K)d=bits(C)-1;
    u64 r=(K*j.length+8+d-1)/d; j.first_row=r;
    const auto threshold=std::max({isqrt(pass.U)+1,2*(K+9),cfg.row_limit});
    std::vector<Row> rows;
    while(r>threshold) {
        d=gain(r);
        if(d<=K)break;
        const u64 next=(K*r+8+d-1)/d;
        if(next>=r)break;
        rows.push_back({r,corrections(starts,a,D,r,pass.U,pass.primes)});
        r=next;
    }
    j.rows=rows.size(); j.terminal=r;
    std::vector<Rational> values;
    for(u64 A:starts) {
        auto z=real_bs(A,a,C,0,r);
        values.push_back({std::move(z.t),std::move(z.q)});
    }
    // Values initially hold H_r. After the first restoration they hold
    // F_r=C^(r-1) H_r, so adjacent levels only need a power difference.
    u64 exponent=0;
    while(!rows.empty()) {
        auto& row=rows.back();
        const auto mult=power(C,row.r-1-exponent);
        for(size_t i=0;i<values.size();++i)
            restore(row.terms[i],big_product(values[i].n,mult),values[i].d);
        exponent=row.r-1;
        values=std::move(row.terms);
        rows.pop_back();
    }
    if(exponent) {
        const auto scale=power(C,exponent);
        for(auto& z:values) z.d=big_product(z.d,scale);
    }
    return values;
}

static void family(Job& j,const Pass& s,const Config& cfg) {
    auto t=Clock::now();
    const auto& f=j.f; const auto& g=j.g;
    std::vector<u64> starts;
    for(u64 i=0;i<j.blocks;++i)starts.push_back(j.A+f.a*i*j.length);
    auto h=euler_rows(j,s,cfg,starts);
    j.euler_time=elapsed(t);
    t=Clock::now();
    Groups groups(j.A,f.a,g.B,j.length,j.blocks,s.primes);
    auto scale=power(g.B,j.length);
    if(!(j.length&1))scale=-scale;
    std::vector<Rational> blocks;
    for(u64 i=0;i<j.blocks;++i) {
        auto z=groups.fraction(i,small_fraction(j,starts[i],s));
        auto denominator=big_product(h[i].d,integer((g.B+1)*starts[i]));
        restore(z,big_product(h[i].n,scale),denominator);
        h[i]={};
        blocks.push_back(std::move(z));
    }
    j.transitions=groups.transitions;
    auto r=groups.assemble(std::move(blocks));
    j.atom_time=elapsed(t);
    t=Clock::now();
    const u64 last=j.end-1;
    if((f.sign<0)!=bool(last&1)) r.n=-r.n;
    Node node;
    node.n=std::move(r.n);node.d=std::move(r.d);
    node.e2=e2_of(g,f,s.N-1,last); node.e5=e5_of(g,f,s.N-1,last);
    j.result=fused::finish(std::move(node),s.G);
    j.finish_time=elapsed(t);
    if(cfg.progress) std::fprintf(stderr,"%s a=%llu A=%llu done in %.3fs (Euler %.3fs)\n",
        g.name,(unsigned long long)f.a,(unsigned long long)f.A,j.euler_time+j.atom_time+j.finish_time,j.euler_time);
#ifdef USE_FLINT
    flint_cleanup();
#endif
}
static std::string calculate(u64 N,u64 guard,const Config& cfg) {
    const auto wall=Clock::now();
    speed_mode=true;
#ifdef USE_FLINT
    flint_set_num_threads(static_cast<int>(cfg.threads));
#endif
    if(cfg.threads>1) workers().grow(cfg.threads);
    for(unsigned pass=1;;++pass) {
        if(guard>64*WordAccumulator::maximum_limbs)throw std::runtime_error("unresolved decimal boundary");
        Pass s(N,guard);
        auto t=Clock::now();s.prepare();s.sieve=elapsed(t);
        t=Clock::now();auto total=prefix(s,cfg.threads);s.words=elapsed(t);
        if(cfg.progress)std::fprintf(stderr,"sieve %.3fs prefix %.3fs\n",s.sieve,s.words);
        t=Clock::now();
        parallel_for(s.jobs.size(),cfg.threads,[&](size_t i) {family(s.jobs[i],s,cfg);});
        for(const auto& j:s.jobs) {total+=j.result;++s.errors;}
        s.core=elapsed(t);
        reduce(total,guard);
        mpz_class base=mpz_class(1)<<bitcount(guard),digits,remainder;
        auto cell=power(10,12);
        mpz_class x=total*cell;
        mpz_fdiv_qr(digits.get_mpz_t(),remainder.get_mpz_t(),x.get_mpz_t(),base.get_mpz_t());
        mpz_class margin=cell*integer(s.errors);
        if(remainder<=margin || base-remainder<=margin) {
            guard=std::max<u64>(guard*2,96);continue;
        }
        const std::string raw=digits.get_str();
        if(cfg.timing) {
            const auto duration=elapsed(wall);
            std::ostringstream o;
            o.precision(10);
            o<<"{\"engine\":\"prime-atoms\",\"certified\":true,\"N\":"<<N<<",\"total\":"<<duration
             <<",\"passes\":"<<pass<<",\"guard\":"<<guard<<",\"threads\":"<<cfg.threads
             <<",\"length\":"<<s.length<<",\"primes\":"<<s.primes.size()<<",\"sieve\":"<<s.sieve
             <<",\"words\":"<<s.words<<",\"core\":"<<s.core<<",\"row_limit\":"<<cfg.row_limit<<",\"families\":[";
            for(size_t i=0;i<s.jobs.size();++i) {
                const auto& j=s.jobs[i];
                o<<(i?",":"")<<"{\"series\":\""<<j.g.name<<"\",\"start\":"<<j.f.A<<",\"stride\":"<<j.f.a
                 <<",\"blocks\":"<<j.blocks<<",\"rows\":"<<j.rows<<",\"first\":"<<j.first_row
                 <<",\"terminal\":"<<j.terminal<<",\"transitions\":"<<j.transitions
                 <<",\"euler\":"<<j.euler_time<<",\"atoms\":"<<j.atom_time<<",\"finish\":"<<j.finish_time<<"}";
            }
            std::cerr<<o.str()<<"]}\n";
        }
        return std::string(12-raw.size(),'0')+raw;
    }
}
} // namespace atom

int main(int argc,char** argv) {
    try {
        if(argc<2) throw std::invalid_argument("expected POSITION [--threads=T] [--timing] [--progress] [--guard=G] [--row-limit=R]");
        atom::Config cfg;
        u64 G=96;
        for(int i=2;i<argc;++i) {
            std::string opt=argv[i];
            if(opt=="--timing")cfg.timing=true;
            else if(opt=="--progress")cfg.progress=true;
            else if(opt.rfind("--threads=",0)==0) cfg.threads=parse_cli_number(opt.substr(10),1,64,"thread count");
            else if(opt.rfind("--guard=",0)==0) G=parse_cli_number(opt.substr(8),1,1024,"guard");
            else if(opt.rfind("--row-limit=",0)==0) cfg.row_limit=parse_cli_number(opt.substr(12),0,500000000,"row limit");
            else throw std::invalid_argument("invalid argument "+opt);
        }
        const u64 N=parse_cli_number(argv[1],1,500000000,"position");
        std::cout<<atom::calculate(N,G,cfg)<<'\n';
    }catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
}

