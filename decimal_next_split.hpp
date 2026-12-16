#pragma once
namespace cpu_tree {
using namespace paired_tree;
// Align the term count to the 64 equal upper intervals. A ragged first
// cell within each interval is handled by the event sieve.
static constexpr u64 tiles=64;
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

static Halves evaluate(u64 n,unsigned threads) {
    const unsigned nt=threads>4?threads-1:threads;
    if(n%tiles || n<tiles*128 || n>UINT32_MAX/18)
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
        edge_split::adjust_three(q,-edge_split::ternary_sum(n/2));
        q<<=bitcount(base::binary_scale(0,n/2));
        flint_reset_num_workers(old);
        if(threads>1) flint_cleanup();
        return q;
    });
    {
        if(threads<=1)pending.wait();
        const auto primes=sieve(n,threads);
        const next_tile::Plan plan(width,primes);
        parallel_for(2*tiles-1,nt,[&](std::size_t i) {
            if(i>=tiles-1) {
                auto& p=pieces[i-tiles+1];
                p.t=plan.block(p.l,p.h,p.l,p.h).t;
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
                    edge_split::adjust_three(f,edge_split::ternary_sum(h-w)-edge_split::ternary_sum(h));
                }
            }
        });
    }
    mpz_class q=pending.get();
    scales.clear();
    while(pieces.size()>2) {
        std::vector<Piece> next(pieces.size()/2);
        // Near the root, run one large product at a time with FLINT's pool.
        const unsigned jobs=pieces.size()<=8?1:threads;
        parallel_for(pieces.size(),jobs,[&](std::size_t u) {
            const auto i=u/2;
            const auto& l=pieces[2*i+1];
            const auto& r=pieces[2*i];
            auto& f=edges[next.size()+i];
            if(!(u&1)) {
                f.left=big_product(l.t,f.left);
                f.left<<=static_cast<mp_bitcnt_t>(base::binary_scale(l.h,r.h));
            } else f.right=big_product(r.t,f.right);
        });

        for(std::size_t i=0;i<next.size();++i) {
            auto& f=edges[next.size()+i];
            f.left+=f.right;
            mpz_class().swap(f.right);
            next[i]={pieces[2*i+1].l,pieces[2*i].h,std::move(f.left)};
        }
        pieces.swap(next);
    }

    if(edges[1].left!=1) throw std::logic_error("unexpected top multiplier");
    auto t=std::move(pieces[1].t);
    mpz_addmul_ui(t.get_mpz_t(),q.get_mpz_t(),base::intercept);
    return {std::move(t),std::move(q),std::move(pieces[0].t),std::move(edges[1].right),n/2};
}
} // namespace cpu_tree
