#pragma once
namespace sprint_tree {
using namespace paired_tree;
using cpu_tree::sieve;
using compact_tree::shifted_product;
static u64 knob(const char* name,u64 fallback){auto p=std::getenv(name); return p?std::stoull(p):fallback;}
static u64 grid(u64 terms) {return knob("TILES",terms<=65536?32:terms<=327680?64:128);}
struct Result { mpz_class T,odd,right,weight; u64 length; };

// Let H(j)=2^(3s2(j))*3^s3(j). The upper tree carries H(h)T(l,h).
// This cancels both endpoint corrections on its left multiplier. At the
// split, H(2l) / H(l)^2 is exactly the old inverse correction 1/f.
static void normalize(mpz_class& t,u64 h) {
    edge_split::adjust_three(t,edge_split::ternary_sum(h));
    t<<=bitcount(3*__builtin_popcountll(h));
}
static Result evaluate(u64 n,unsigned threads,u64 tiles=128) {
    const unsigned nt=threads>4?threads-1:threads;
    if(n%tiles || n<tiles*128 || n>UINT32_MAX/18)
        throw std::invalid_argument("unsupported paired term count");
    auto t0=Clock::now();
    auto mark=[&](const char* name,u64 n=0){if(std::getenv("SPRINT_PROFILE")){std::cerr<<name<<" "<<n<<" "<<elapsed(t0)<<"\n";t0=Clock::now();}};
    const u64 width=n/tiles;
    std::vector<Factors> edges(tiles);
    std::vector<mpz_class> scales(bits(tiles)-2);
    struct Piece {u64 l,h;mpz_class t;};
    std::vector<Piece> pieces(tiles);
    for(u64 i=0;i<tiles;++i) {
        const u64 h=n-i*width;
        pieces[i]={h-width,h,{}};
    }
    std::promise<void> have;
    const auto ready=have.get_future().share();
    auto pending=std::async(threads>1?std::launch::async:std::launch::deferred,[&] {
        const int old=flint_set_num_workers(threads>1?1:0);
        try {
            scales[0]=power(10005,3*width);
            for(u64 i=1;i<scales.size();++i) scales[i]=big_product(scales[i-1],scales[i-1]);
            have.set_value();
        } catch(...) {
            have.set_exception(std::current_exception());
            throw;
        }
        auto q=big_product(scales.back(),scales.back());

        flint_reset_num_workers(old);
        if(threads>1) flint_cleanup();
        return q;
    });
    {
        if(threads<=1)pending.wait();
        const auto primes=sieve(n,threads);
        rapid_tile::Plan plan(width,primes,knob("CELL",512));
        plan.cache.build(primes,threads,knob("GROUP",8192));mark("sieve");
        parallel_for(2*tiles-1,nt,[&](std::size_t i) {
            if(i>=tiles-1) {
                auto& p=pieces[i-tiles+1];
                p.t=plan.block(p.l,p.h,p.l,p.h).t;
                normalize(p.t,p.h);
                if(p.l==0) {
                    ready.get();
                    mpz_class a=scales[0]*static_cast<unsigned long>(base::intercept);
                    p.t+=a<<bitcount(18*width);
                }
            } else {
                const u64 id=i+1,level=bits(id);
                const u64 w=width*(tiles>>level);
                const u64 h=n-(id-(1ULL<<(level-1)))*2*w;
                edges[id]=plan.edge(h-2*w,h-w,h);
                if(id>1) {
                    ready.get();
                    auto& f=edges[id].left;
                    const auto& scale=scales[bits(tiles)-level-1];
                    f=f==1 ? scale : big_product(scale,f);
                }
            }
        });
    }
    mpz_class q=pending.get();
    scales.clear();mark("tiles",tiles);
    while(pieces.size()>2) {
        std::vector<Piece> next(pieces.size()/2);
        // Near the root, run one large product at a time with FLINT's pool.
        const unsigned jobs=pieces.size()<=knob("SERIAL",8)?1:std::min<unsigned>(threads,knob("JOBS",64));
        auto task=[&](std::size_t u) {
            const auto i=u/2;
            const auto& l=pieces[2*i+1];
            const auto& r=pieces[2*i];
            auto& f=edges[next.size()+i];
            if(!(u&1)) {
                f.left=shifted_product(l.t,f.left,18*(r.h-l.h));
            } else f.right=big_product(r.t,f.right);
        };
        parallel_for(pieces.size(),jobs,task);

        for(std::size_t i=0;i<next.size();++i) {
            auto& f=edges[next.size()+i];
            f.left+=f.right;
            mpz_class().swap(f.right);
            next[i]={pieces[2*i+1].l,pieces[2*i].h,std::move(f.left)};
        }
        mark("merge",pieces.size());pieces.swap(next);
    }

    if(edges[1].left!=1) throw std::logic_error("unexpected top multiplier");
    auto t=std::move(pieces[1].t);
    return {std::move(t),std::move(q),std::move(pieces[0].t),std::move(edges[1].right),n/2};
}
static mpz_class quotient(Result z,u64 P,unsigned threads=1,
                                unsigned share=2) {
    const u64 m=(P+1)/2+24,b=bits(z.T);
    if(!threads || b<m+16 || z.odd<=0 || z.T<=0)
        throw std::logic_error("invalid paired quotient");
    const u64 d=b-m-8,zeros=18*z.length,s=zeros+7;
    if(s>=b || s+m<b+2) throw std::logic_error("unexpected denominator scale");
    cycles::Workspace scratch;
    const unsigned helper=threads>=2 && P>=(1ULL<<21) && share>=2?std::max(1u,threads/share):0;
    std::promise<void> ready;
    auto gate=ready.get_future();
    nfac::Spectrum inv;
    auto other=std::async(helper?std::launch::async:std::launch::deferred,[&] {
        auto task=[&] {
            // Q(2l)=Q(l)^2 exactly in this representation.
            const u64 len=bits(z.right),drop=std::min(2*d,len>m+24?len-m-24:0);
            z.right>>=bitcount(drop);
            z.weight*=426880UL;
            auto v=big_product(z.right,z.weight);
            mpz_class().swap(z.weight);
            mpz_class().swap(z.right);
            v>>=bitcount(2*d-drop);
            gate.get();
            return inv.high(v,m+8);
        };
        if(!helper) return task();
        cpu_factors::Cleanup cleanup;
        cycles::Workspace local;
        cpu_factors::WorkerLimit limit(helper);
        return task();
    });
    mpz_class x,u;
    {
        cpu_factors::WorkerLimit limit(threads-helper);
        try {
            inv.prepare(cycles::reciprocal(z.T,b,m));
            ready.set_value();
        } catch(...) {
            ready.set_exception(std::current_exception());
            throw;
        }
        z.odd*=3335UL;
        x=inv.high(z.odd,b-s);
        u=cycles::quotient_error(x,z.T,std::move(z.odd),m+s,b,d,true);
        mpz_class().swap(z.T);
        u-=other.get();
    }
    // Keep the rounding bit. The final one-bit nearest shift gives the
    // same result as rounding the original signed product in one step.
    u=inv.high(u,3*m+7-P);
    root_round_shift(u,1);
    x<<=bitcount(P-m);
    x+=u;
    return x;
}

} // namespace sprint_tree



