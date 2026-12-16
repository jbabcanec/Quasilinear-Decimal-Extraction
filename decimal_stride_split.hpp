#pragma once
namespace stride_tree {
// One FLINT pool for the complete request. Each independent task borrows a
// worker with an explicit allowance for nested transforms. If there is no
// free worker, the caller evaluates it inline at the dependency boundary.
class PoolJob {
    thread_pool_handle* handle=nullptr;
    std::packaged_task<mpz_class()> task;
    std::future<mpz_class> result;
    static void run(void* arg) {static_cast<PoolJob*>(arg)->task();}
    void release() {
        if(handle) {
            thread_pool_wait(global_thread_pool,handle[0]);
            flint_give_back_threads(handle,1);
            handle=nullptr;
        }
    }
public:
    template<class F> PoolJob(unsigned budget,F&& fn)
        :task(std::forward<F>(fn)), result(task.get_future()) {
        if(budget && flint_request_threads(&handle,2)>0)
            thread_pool_wake(global_thread_pool,handle[0],budget-1,run,this);
        else handle=nullptr;
    }
    PoolJob(const PoolJob&)=delete;
    ~PoolJob(){release();}
    void start_if_inline(){if(!handle)task();}
    bool ready() const {
        return result.wait_for(std::chrono::seconds(0))==std::future_status::ready;
    }
    mpz_class get(){release();return result.get();}
    mpz_class finish(){start_if_inline();return get();}
};
using namespace paired_tree;
using cpu_tree::sieve;
using compact_tree::shifted_product;
static u64 grid(u64 terms) {return terms<=65536?32:terms<=327680?64:128;}
// Delay the high-index final merge. Its value is not needed for the reciprocal.
struct Delayed {
    mpz_class a,b,c,d;
    u64 width=0;
    bool trim=false;
};
struct Result { mpz_class T,odd,right,weight; u64 length; Delayed last; };

// This is used only for the path ending at K in the second half.
// The first term of a width-w suffix is already smaller than the
// leading term of its parent by a factor at most 2 * 2^(-47.11w).
// Retain enough bits that the unscaled error in v is below 2^-100.
static mpz_class suffix_product(const mpz_class& t, const mpz_class& factor, u64 w, bool trim) {
    const u64 keep=(4711*w+99)/100+32, len=bits(t);
    if(!trim || len<=keep) return big_product(t,factor);
    const u64 lost=len-keep;
    return shifted_product(t>>bitcount(lost),factor,lost);
}
static void finish_right(Result& z) {
    auto& last=z.last;
    if(!last.width)return;
    auto v=shifted_product(last.a,last.b,18*last.width);
    mpz_class().swap(last.a);
    mpz_class().swap(last.b);
    v+=suffix_product(last.c,last.d,last.width,last.trim);
    z.right.swap(v);
    last=Delayed{};
}

// Let H(j)=2^(3s2(j))*3^s3(j). The upper tree carries H(h)T(l,h).
// This cancels both endpoint corrections on its left multiplier. At the
// split, H(2l) / H(l)^2 is exactly the old inverse correction 1/f.
static void normalize(mpz_class& t,u64 h) {
    edge_split::adjust_three(t,edge_split::ternary_sum(h));
    t<<=bitcount(3*__builtin_popcountll(h));
}
static Result evaluate(u64 n,unsigned threads,u64 tiles=128,bool pipeline=true,bool trim=true) {
    const unsigned nt=threads>4?threads-1:threads;
    if(!threads || tiles<4 || tiles>256 || (tiles&(tiles-1)) || n%tiles || n<tiles*128 || n>UINT32_MAX/18)
        throw std::invalid_argument("unsupported paired term count");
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
    PoolJob pending(threads>1?1:0,[&] {
        try {
            scales[0]=power(10005,3*width);
            for(u64 i=1;i<scales.size();++i) scales[i]=big_product(scales[i-1],scales[i-1]);
            have.set_value();
        } catch(...) {
            have.set_exception(std::current_exception());
            throw;
        }
        return big_product(scales.back(),scales.back());
    });
    {
        pending.start_if_inline();
        const auto primes=sieve(n,threads);
        rapid_tile::Plan plan(width,primes,512);
        plan.cache.build(primes,threads,8192);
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
    scales.clear();
    while(pieces.size()>(pipeline?4u:2u)) {
        std::vector<Piece> next(pieces.size()/2);
        // At eight pieces give two independent callers half a pool each.
        // Larger levels expose enough independent products on their own.
        const unsigned jobs=pieces.size()<=8?1:threads;
        auto task=[&](std::size_t u) {
            const auto i=u/2;
            const auto& l=pieces[2*i+1];
            const auto& r=pieces[2*i];
            auto& f=edges[next.size()+i];
            if(!(u&1)) {
                f.left=shifted_product(l.t,f.left,18*(r.h-l.h));
            } else f.right=suffix_product(r.t,f.right,r.h-r.l,trim && i==0);
        };
        if(threads>=8 && pieces.size()==8) {
            parallel_for(2,threads,[&](std::size_t part){
                for(unsigned u=4*part;u<4*(part+1);++u)task(u);
            });
        } else parallel_for(pieces.size(),jobs,task);

        for(std::size_t i=0;i<next.size();++i) {
            auto& f=edges[next.size()+i];
            f.left+=f.right;
            mpz_class().swap(f.right);
            next[i]={pieces[2*i+1].l,pieces[2*i].h,std::move(f.left)};
        }
        pieces.swap(next);
    }

    if(edges[1].left!=1) throw std::logic_error("unexpected top multiplier");
    if(!pipeline) return {std::move(pieces[1].t),std::move(q),std::move(pieces[0].t),
                          std::move(edges[1].right),n/2,{}};
    // Pieces are stored in descending index order. Finish the low-index
    // pair first. The returned structure owns every deferred operand.
    const u64 w=n/4;
    auto t=shifted_product(pieces[3].t,edges[3].left,18*w);
    t+=big_product(pieces[2].t,edges[3].right);
    return {std::move(t),std::move(q),{},std::move(edges[1].right),n/2,
            {std::move(pieces[1].t),std::move(edges[2].left),std::move(pieces[0].t),
             std::move(edges[2].right),w,trim}};
}
static mpz_class quotient(Result z,u64 P,unsigned threads=1) {
    const u64 m=(P+1)/2+24,b=bits(z.T);
    if(!threads || b<m+16 || z.odd<=0 || z.T<=0)
        throw std::logic_error("invalid paired quotient");
    const u64 d=b-m-8,zeros=18*z.length,s=zeros+7;
    if(s>=b || s+m<b+2) throw std::logic_error("unexpected denominator scale");
    cycles::Workspace scratch;
    const unsigned helper=threads>=2 && P>=(1ULL<<21)?threads/2:0;
    std::promise<void> ready;
    auto gate=ready.get_future();
    nfac::Spectrum inv;
    PoolJob other(helper,[&] {
        auto task=[&] {
            finish_right(z);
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
        cycles::Workspace local;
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
        u-=other.finish();
    }
    // Keep the rounding bit. The final one-bit nearest shift gives the
    // same result as rounding the original signed product in one step.
    u=inv.high(u,3*m+7-P);
    root_round_shift(u,1);
    x<<=bitcount(P-m);
    x+=u;
    return x;
}

} // namespace stride_tree



