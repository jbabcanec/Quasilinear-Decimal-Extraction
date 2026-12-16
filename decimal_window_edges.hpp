#pragma once
// Include after decimal_window_split.hpp in namespace hyperwin. The
// original is used for small jobs and the intra-tile helpers.

namespace edge_split {
namespace base=chud_split;
static constexpr u64 tiles=64;

// The original prime-power cancellation works inside a tile. No caller
// needs its P or Q, so omit the two outside spines of those products.
struct TilePlan : base::Plan {
    explicit TilePlan(u64 width):base::Plan(6*width) {
        // A cancellation in (l,h] uses only q <= 6(h-l), even at a
        // large absolute offset. All local right spans are powers of two.
        powers(0,bits(width-1));
    }

    template<bool raw>
    PQT tile(u64 l,u64 h,u64 lo,u64 hi) const {
        const u64 w=h-l;
        if(w==1) {
            auto v=leaf(h);
            // A ragged singleton at a nonzero offset can contain a
            // simultaneous numerator/denominator hit (q=5, k=0 mod 5).
            if constexpr(!raw) if(h%5==0) {
                mpz_divexact_ui(v.p.get_mpz_t(),v.p.get_mpz_t(),5);
                mpz_divexact_ui(v.q.get_mpz_t(),v.q.get_mpz_t(),5);
                mpz_divexact_ui(v.t.get_mpz_t(),v.t.get_mpz_t(),5);
            }
            return v;
        }
        if constexpr(!raw) {
            if(w<=base::small_width) {
                auto z=tile<true>(l,h,lo,hi);
                const auto g=cancellation<true>(l,l,h);
                if(g!=1) {
                    if(h!=hi) exact_quotient(z.p,z.p,g);
                    if(l!=lo) exact_quotient(z.q,z.q,g);
                    exact_quotient(z.t,z.t,g);
                }
                return z;
            }
        }
        const u64 m=h-(1ULL<<(bits(w-1)-1));
        auto x=tile<raw>(l,m,lo,hi),y=tile<raw>(m,h,lo,hi);
        if constexpr(!raw) {
            const auto g=cancellation<false>(l,m,h);
            if(g!=1) {
                exact_quotient(x.p,x.p,g);
                exact_quotient(y.q,y.q,g);
            }
        }
        PQT z;
        if(h!=hi) z.p=big_product(x.p,y.p);
        if(l!=lo) z.q=big_product(x.q,y.q);
        mpz_class().swap(x.q);
        mpz_class().swap(y.p);
        const auto& scale=odd[__builtin_ctzll(h-m)];
        y.q=big_product(y.q,scale);
        z.t=big_product(x.t,y.q);
        mpz_class().swap(x.t);
        mpz_class().swap(y.q);
        z.t<<=static_cast<mp_bitcnt_t>(base::binary_scale(m,h));
        z.t+=big_product(x.p,y.t);
        return z;
    }
};

// The merged numerator is left*T_l + right*T_r. Each prime-power hit
// at index k has its matching denominator at the next multiple of q
// (possibly k itself). Pairs internal to the parent have canceled.
struct Factors { mpz_class left,right; };
using Primes=std::vector<std::uint32_t>;

static Primes sieve(u64 n) {
    Primes ps;
    ps.reserve(6*n/(bits(n)/2));
    std::vector<unsigned char> mask(3*n+1,1);
    for(u64 p=3;p<=6*n;p+=2) if(mask[p/2]) {
        ps.push_back(static_cast<std::uint32_t>(p));
        if(p*p<=6*n)
            for(u64 j=p*p;j<=6*n;j+=2*p) mask[j/2]=0;
    }
    return ps;
}

static Factors factors(const Primes& ps,u64 l,u64 m,u64 h) {
    Primes a,b;
    const u64 min_width=std::min(m-l,h-m);
    auto collect=[&](u64 p,u64 q) {
        const u64 r=std::uint32_t(m)%std::uint32_t(q);
        const unsigned f=base::Plan::hits(r,q,p==3);
        if(!f) return;
        // g hits predate this parent. If the right child contains a
        // settlement, those g copies belong in the left multiplier.
        // Otherwise the f-g new hits multiply the right numerator.
        const unsigned g=r<m-l ? 0 : base::Plan::hits(r-(m-l),q,p==3);
        if(r+h-m>=q) {
            for(unsigned i=0;i<g;++i) a.push_back(static_cast<std::uint32_t>(p));
        } else {
            for(unsigned i=g;i<f;++i) b.push_back(static_cast<std::uint32_t>(p));
        }
    };
    // If both children contain a settlement, there is no edge factor.
    for(const u64 p:ps) {
        if(p*p>6*m) break;
        for(u64 q=p*p;q<=6*m;q*=p) if(q>min_width) collect(p,q);
    }
    auto it=std::upper_bound(ps.begin(),ps.end(),min_width);
    for(;it!=ps.end() && *it<=h;++it) collect(*it,*it);
    // For p>h there are no settlements. The three numerator hits in
    // (l,m] satisfy 6l < d*p <= 6m, d=1,3,5. Copy entire prime ranges.
    for(u64 d:{1ULL,3ULL,5ULL}) {
        const u64 lo=std::max(h,6*l/d),hi=6*m/d;
        if(lo<hi) b.insert(b.end(),std::upper_bound(ps.begin(),ps.end(),lo),
                           std::upper_bound(ps.begin(),ps.end(),hi));
    }
    return {denominator_product(a),denominator_product(b)};
}

static int ternary_sum(u64 x) {
    int s=0;
    for(;x;x/=3) s+=static_cast<int>(x%3);
    return s;
}

// The unpaired denominator contribution at 3 is 3^(2 v3(k!)).
// Absorb it into odd_base^k = 10005^(3k)/3^k. The correction on (m,h]
// is the small factor 3^(s3(m)-s3(h)), applied before the big product.
static void adjust_three(mpz_class& x,int e) {
    if(e>0) x*=power(3,static_cast<u64>(e));
    if(e<0) exact_quotient(x,x,power(3,static_cast<u64>(-e)));
}

static PQT evaluate(u64 n,unsigned threads) {
    const u64 width=n/tiles,extra=n%tiles;
    std::vector<Factors> edges(tiles);
    std::vector<mpz_class> scales(bits(tiles)-1);
    struct Piece {u64 l,h; mpz_class t;};
    std::vector<Piece> pieces(tiles);
    // Tile order runs backwards. Place the short excess at the far
    // left, so all right widths in a given round are identical.
    for(u64 i=0;i<tiles;++i) {
        const u64 h=n-i*width;
        pieces[i]={i+1==tiles?0:h-width,h,{}};
    }
    auto pending=std::async(std::launch::async,[&] {
        const int old=flint_set_num_workers(1);
        scales[0]=power(10005,3*width);
        for(u64 i=1;i<scales.size();++i) scales[i]=big_product(scales[i-1],scales[i-1]);
        auto q=big_product(scales.back(),scales.back());
        if(extra) q=big_product(q,power(10005,3*extra));
        adjust_three(q,-ternary_sum(n));
        q<<=static_cast<mp_bitcnt_t>(base::binary_scale(0,n));
        flint_reset_num_workers(old);
        flint_cleanup();
        return q;
    });
    {
        const auto primes=sieve(n);
        const TilePlan plan(width+extra);
        parallel_for(2*tiles-1,threads,[&](std::size_t i) {
            if(i>=tiles-1) {
                auto& p=pieces[i-tiles+1];
                p.t=plan.tile<false>(p.l,p.h,p.l,p.h).t;
            } else {
                const u64 id=i+1,level=bits(id);
                const u64 w=width*(tiles>>level);
                const u64 h=n-(id-(1ULL<<(level-1)))*2*w;
                const u64 m=h-w,l=m-w;
                edges[id]=factors(primes,l<width?0:l,m,h);
            }
        });
    }
    mpz_class q=pending.get();
    for(u64 j=0;pieces.size()>1;++j) {
        std::vector<Piece> next(pieces.size()/2);
        // At the top two rounds let FLINT use its full pool per product.
        parallel_for(pieces.size(),pieces.size()<=4?1:threads,[&](std::size_t u) {
            const auto i=u/2;
            const auto& l=pieces[2*i+1];
            const auto& r=pieces[2*i];
            auto& f=edges[next.size()+i];
            if(!(u&1)) {
                auto g=f.left==1 ? scales[j] : big_product(scales[j],f.left);
                adjust_three(g,ternary_sum(l.h)-ternary_sum(r.h));
                f.left=big_product(l.t,g);
                f.left<<=static_cast<mp_bitcnt_t>(base::binary_scale(l.h,r.h));
            } else f.right=big_product(r.t,f.right);
        });
        mpz_class().swap(scales[j]);
        for(std::size_t i=0;i<next.size();++i) {
            auto& f=edges[next.size()+i];
            f.left+=f.right;
            mpz_class().swap(f.right);
            next[i]={pieces[2*i+1].l,pieces[2*i].h,std::move(f.left)};
        }
        pieces.swap(next);
    }
    auto t=std::move(pieces.front().t);
    mpz_addmul_ui(t.get_mpz_t(),q.get_mpz_t(),base::intercept);
    return {0,std::move(q),std::move(t)};
}
} // namespace edge_split

static PQT split_series_edges(u64 K,unsigned threads) {
    if(K<=16384 || threads<4 || K-1>UINT32_MAX/18)
        return split_series(K,threads);
    return edge_split::evaluate(K-1,threads);
}
