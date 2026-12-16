#pragma once
// Same tree as paired_tree::evaluate, with a device queue for completed
// subtrees. Number nodes as in a binary heap, from right to left.
namespace pipeline {
using namespace paired_tree;
static Primes sieve(u64 n,unsigned threads) {
    constexpr u64 segment=65536;
    const auto base_primes=primes_to(isqrt(6*n));
    std::vector<Primes> bins((3*n+segment-1)/segment);
    parallel_for(bins.size(),threads,[&](size_t i) {
        const u64 lo=1+2*segment*i,hi=std::min(6*n,lo+2*segment);
        std::vector<unsigned char> mask(segment,1);
        for(auto p:base_primes) {
            if(p*p>=hi)break;
            u64 start=std::max(p*p,((lo+p-1)/p)*p);
            if(!(start&1))start+=p;
            for(u64 j=start;j<hi;j+=p*2) mask[(j-lo)/2]=0;
        }
        auto& out=bins[i];
        out.reserve(segment/6);
        for(u64 j=i==0?3:lo;j<hi;j+=2)
            if(mask[(j-lo)/2])out.push_back(static_cast<uint32_t>(j));
    });
    Primes out;
    size_t size=0;
    for(auto& a:bins)size+=a.size();
    out.reserve(size);
    for(auto& a:bins)out.insert(out.end(),a.begin(),a.end());
    return out;
}

// Split paired_quotient into two phases without changing any rounding.
struct Quotient {
    mpz_class x,r,residual;
    u64 m,d;
    static constexpr unsigned long C=426880;
    void prepare(mpz_class T,mpz_class q,u64 P) {
        mpz_addmul_ui(T.get_mpz_t(),q.get_mpz_t(),base::intercept);
        m=(P+1)/2+24;
        const u64 b=bits(T);
        if(b<m+16)throw std::logic_error("too little paired precision");
        d=b-m-8;
        r=reciprocal_lift(T,b,m);
        q*=C;
        mpz_class a=q>>bitcount(d);
        x=big_product(a,r);
        x>>=bitcount(m+8);
        q<<=bitcount(m);
        q-=big_product(x,T);
        q>>=bitcount(d);
        residual=std::move(q);
    }
    mpz_class finish(mpz_class right,const mpz_class& weight,u64 l,u64 P) {
        // Fold the right series correction into the reciprocal update.
        const u64 shift=2*d+3*__builtin_popcountll(l);
        const u64 drop=std::min(shift,bits(right)>m+24?bits(right)-m-24:0);
        right>>=bitcount(drop);
        right=big_product(right,weight);
        right*=C;
        right>>=bitcount(shift-drop);
        auto f=power(3,2*edge_split::ternary_sum(l)-edge_split::ternary_sum(2*l));
        mpz_fdiv_q(right.get_mpz_t(),right.get_mpz_t(),f.get_mpz_t());
        auto v=big_product(right,r);
        residual-=v>>bitcount(m+8);
        auto u=big_product(residual,r);
        u+=mpz_class(1)<<bitcount(3*m+7-P);
        u>>=bitcount(3*m+8-P);
        x<<=bitcount(P-m);
        x+=u;
        return std::move(x);
    }
};

static mpz_class evaluate(u64 n,unsigned threads,u64 P,double& tree,double& ratio,unsigned& calls) {
    Quotient quotient;
    if(n%tiles || n>UINT32_MAX/18)throw std::invalid_argument("pipeline length");
    const u64 width=n/tiles;
    std::vector<Factors> edges(tiles);
    std::vector<mpz_class> nodes(2*tiles), scales(bits(tiles)-2);
    const auto start=Clock::now();
    auto scales_task=std::async(std::launch::async,[&] {
        const int old=flint_set_num_workers(1);
        scales[0]=power(10005,3*width);
        for(u64 i=1;i<scales.size();++i) scales[i]=big_product(scales[i-1],scales[i-1]);
        auto q=big_product(scales.back(),scales.back());
        edge_split::adjust_three(q,-edge_split::ternary_sum(n/2));
        q<<=bitcount(base::binary_scale(0,n/2));
        flint_reset_num_workers(old);
        flint_cleanup();
        return q;
    });
    const auto primes=sieve(n,threads);
    PackedPlan plan(width);
    std::mutex lock;
    std::condition_variable cv;
    std::vector<u64> jobs;
    jobs.reserve(tiles);
    bool done=false,scaled=false;
    std::vector<unsigned> waiting(tiles);
    // Publish each child result and the independent edge factors under
    // the same lock. A parent is ready exactly once, on arrival three.
    auto signal=[&](u64 parent) {
        if(parent<2)return;
        std::lock_guard<std::mutex> guard(lock);
        if(++waiting[parent]==3) {
            jobs.push_back(parent);
            cv.notify_one();
        }
    };
    auto build=[&](u64 i) {
        if(i<tiles-1) {
            const u64 id=i+1,level=bits(id);
            const u64 w=width*(tiles>>level);
            const u64 h=n-(id-(1ULL<<(level-1)))*2*w;
            edges[id]=factors(primes,h-2*w,h-w,h);
            signal(id);
            return;
        }
        // Build the low-index half first so its reciprocal can overlap
        // construction of the high-index half.
        i=2*tiles-2-i;
        const u64 h=n-i*width;
        nodes[tiles+i]=plan.block(h-width,h,h-width,h).t;
        signal((tiles+i)/2);
    };
    auto merge=[&](u64 id) {
        auto& f=edges[id];
        auto l=std::move(nodes[id*2+1]),r=std::move(nodes[id*2]);
        const u64 level=bits(id), j=bits(tiles)-1-level;
        const u64 w=width<<j;
        const u64 h=n-(id-(1ULL<<(level-1)))*2*w;
        auto g=f.left==1?scales[j]:big_product(scales[j],f.left);
        edge_split::adjust_three(g,edge_split::ternary_sum(h-w)-edge_split::ternary_sum(h));
        auto t=big_product(l,g);
        t<<=bitcount(base::binary_scale(h-w,h));
        t+=big_product(r,f.right);
        f=Factors{};
        nodes[id]=std::move(t);
        signal(id/2);
    };
    // Reserve the larger subtrees for the coordinator. Let CPU workers
    // take smaller nodes when the device queue has work to spare.
    constexpr size_t backlog=4;
    auto assist=[&](size_t i) {
        build(i);
        for(;;) {
            u64 id;
            {
                std::lock_guard<std::mutex> guard(lock);
                if(!scaled || jobs.size()<=backlog)return;
                auto j=std::max_element(jobs.begin(),jobs.end());
                if(*j<16)return;
                id=*j;
                jobs.erase(j);
            }
            merge(id);
        }
    };
    auto producer=std::async(std::launch::async,[&] {
        std::exception_ptr failure;
        // Reserve one logical processor for coordinating OpenCL transfers.
        // parallel_for runs serially in this thread when there is one worker.
        try { parallel_for(2*tiles-1,threads-1,assist); }
        catch(...) { failure=std::current_exception(); }
        if(threads==2)flint_cleanup();
        std::lock_guard<std::mutex> guard(lock);
        done=true;
        cv.notify_one();
        if(failure)std::rethrow_exception(failure);
    });
    auto q=scales_task.get();
    { std::lock_guard<std::mutex> guard(lock);scaled=true; }
    double prepared=0;
    for(;;) {
        u64 id;
        {
            std::unique_lock<std::mutex> guard(lock);
            cv.wait(guard,[&]{return !jobs.empty() || done;});
            if(jobs.empty())break;
            id=jobs.front();
            jobs.erase(jobs.begin());
        }
        merge(id);
        if(id==3) {
            auto& owner=*DeviceScope::current;
            DeviceScope part(owner.gpu,owner.ready,calls);
            auto t0=Clock::now();
            quotient.prepare(std::move(nodes[3]),std::move(q),P);
            prepared=elapsed(t0);
        }
    }
    producer.get();
    if(edges[1].left!=1 || !nodes[2] || !quotient.x) throw std::logic_error("incomplete split");
    tree+=elapsed(start)-prepared;
    ratio+=prepared;
    const auto t=Clock::now();
    auto& owner=*DeviceScope::current;
    DeviceScope part(owner.gpu,owner.ready,calls);
    auto result=quotient.finish(std::move(nodes[2]),edges[1].right,n/2,P);
    ratio+=elapsed(t);
    return result;
}
} // namespace pipeline
