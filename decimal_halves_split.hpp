#pragma once
// Included inside namespace halves after decimal_window_edges.hpp.
// Split a Chudnovsky sum into two exactly equal intervals. Keep the
// last right multiplier separate so the largest merge never happens.
namespace paired_tree {
namespace base=chud_split;
using edge_split::Factors;
using edge_split::Primes;
static constexpr u64 tiles=128;

// Fixed buffers for a power-of-two leaf group. k<2^23 bounds the raw
// factors by 76, 69 (odd cube) and 123 (full denominator) bits. The
// numerator of any W-term group has at most 123W+54 bits. The two-term
// subtraction uses r*(A+Bj) < 72*2^69*(A+B*2^23) < 2^128.
struct PackedPlan : edge_split::TilePlan {
    using edge_split::TilePlan::TilePlan;
#if GMP_NUMB_BITS==64
    static inline u128 num(u64 k) {
        return u128(6*k-5)*(2*k-1)*(6*k-1);
    }
    static inline u128 cube(u64 k) { return u128(k)*k*k; }

    static inline mp_size_t mul128(mp_ptr p,u128 x,u128 y) {
        const u64 a=x,b=x>>64,c=y,d=y>>64;
        const u128 lo=u128(a)*c;
        p[0]=lo;
        if(!(b|d)) {
            p[1]=lo>>64;
            return 1+(p[1]!=0);
        }
        const u128 mid=u128(a)*d+u128(b)*c+(lo>>64);
        const u128 high=u128(b)*d+(mid>>64);
        p[1]=mid;p[2]=high;p[3]=high>>64;
        return p[3]?4:(p[2]?3:2);
    }
    static inline mp_size_t mul(mp_ptr z,mp_srcptr x,mp_size_t a,mp_srcptr y,mp_size_t b) {
        if(a<b) return a+b-(mpn_mul(z,y,b,x,a)==0);
        return a+b-(mpn_mul(z,x,a,y,b)==0);
    }
    static inline mpz_class pack(mp_srcptr x,mp_size_t n,bool negative=false) {
        mpz_class z;
        mp_ptr p=mpz_limbs_write(z.get_mpz_t(),n);
        std::memcpy(p,x,n*sizeof(mp_limb_t));
        mpz_limbs_finish(z.get_mpz_t(),negative?-n:n);
        return z;
    }
    template<unsigned W> struct Fixed {
        mp_limb_t p[2*W+1],q[2*W+1],t[2*W+6];
        mp_size_t pn,qn,tn;
        PQT out(bool neg) const {
            return {pack(p,pn),pack(q,qn),pack(t,tn,neg)};
        }
    };
    template<unsigned W> void build(u64 k,Fixed<W>& z) const {
        if constexpr(W==2) {
            const u64 j=k+1,lin=base::intercept+base::slope*k;
            const u128 p=num(k),r=num(j);
            const u128 q=cube(k>>__builtin_ctzll(k)),s=cube(j>>__builtin_ctzll(j));
            const u128 whole=cube(j)*10939058860032000ULL;
            const u128 l=u128(u64(whole))*lin;
            const u128 h=u128(u64(whole>>64))*lin+(l>>64);
            const u128 sub=r*(lin+base::slope);
            const u128 low=(h<<64)|u64(l);
            const u128 delta=low-sub;
            mp_limb_t v[3]={u64(delta),u64(delta>>64),u64((h>>64)-(low<sub))};
            z.pn=mul128(z.p,p,r);
            z.qn=mul128(z.q,q,s);
            z.t[3]=mpn_mul_1(z.t,v,3,u64(p));
            z.t[4]=(p>>64)?mpn_addmul_1(z.t+1,v,3,u64(p>>64)):0;
            z.tn=5;
            while(!z.t[z.tn-1])--z.tn;
        }else{
            Fixed<W/2> l,r;
            build(k,l);build(k+W/2,r);
            z.pn=mul(z.p,l.p,l.pn,r.p,r.pn);
            z.qn=mul(z.q,l.q,l.qn,r.q,r.qn);
            mp_limb_t v[W+5],rhs[2*W+5];
            auto c=odd[__builtin_ctz(W/2)].get_mpz_t();
            const auto vn=mul(v,r.q,r.qn,mpz_limbs_read(c),mpz_size(c));
            const auto sn=mul(rhs,l.p,l.pn,r.t,r.tn);
            const u64 shift=base::binary_scale(k+W/2-1,k+W-1);
            const auto limbs=shift/64;
            std::memset(z.t,0,limbs*sizeof(mp_limb_t));
            auto ptr=z.t+limbs;
            auto tn=mul(ptr,l.t,l.tn,v,vn);
            if(shift%64) {
                auto carry=mpn_lshift(ptr,ptr,tn,shift%64);
                ptr[tn]=carry;
                tn+=carry!=0;
            }
            z.tn=tn+limbs;
            auto carry=mpn_add(z.t,z.t,z.tn,rhs,sn);
            z.t[z.tn]=carry;
            z.tn+=carry!=0;
        }
    }
    template<unsigned W> PQT chunk(u64 k) const {
        Fixed<W> z;build(k,z);return z.out(k&1);
    }
#endif

    PQT block(u64 l,u64 h,u64 lo,u64 hi) const {
        const u64 width=h-l;
        if(width<=base::small_width) {
#if GMP_NUMB_BITS==64
            if(h<(1ULL<<23) && width>=2 && (width&(width-1))==0) {
                auto z=width==64?chunk<64>(l+1):width==32?chunk<32>(l+1):
                       width==16?chunk<16>(l+1):width==8?chunk<8>(l+1):
                       width==4?chunk<4>(l+1):chunk<2>(l+1);
                const auto g=cancellation<true>(l,l,h);
                if(g!=1) {
                    if(h!=hi) exact_quotient(z.p,z.p,g);
                    if(l!=lo) exact_quotient(z.q,z.q,g);
                    exact_quotient(z.t,z.t,g);
                }
                return z;
            }
#endif
            return tile<false>(l,h,lo,hi);
        }
        const u64 m=h-(1ULL<<(bits(width-1)-1));
        auto x=block(l,m,lo,hi),y=block(m,h,lo,hi);
        const auto g=cancellation<false>(l,m,h);
        if(g!=1) {
            exact_quotient(x.p,x.p,g);
            exact_quotient(y.q,y.q,g);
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


// Prime powers of exponent >=2 are sparse. For exponent one, enumerate
// entire prime intervals at once by grouping equal floor(m/p). At a
// split (l,m,h], width>=128 ensures 3 and 5 are already internal.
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
    auto range=[&](Primes& out,u64 x,u64 y){
        if(x<y)out.insert(out.end(),std::upper_bound(ps.begin(),ps.end(),x),std::upper_bound(ps.begin(),ps.end(),y));
    };
    for(u64 i=0;i<=m/min_width;++i) {
        const u64 x=m/(i+1),y=h/(i+1);
        for(u64 d:{1ULL,3ULL,5ULL}){
            const u64 v=6*l/(6*i+d),w=6*m/(6*i+d);
            range(a,x,std::min(y,v));
            range(b,std::max(y,v),w);
        }
    }
    return {denominator_product(a),denominator_product(b)};
}


struct Halves {
    mpz_class T,Q,right,weight;
    u64 length;
};

// For n=2*l, sum through index n equals T/Q + weight*right/(Q^2*f).
// The caller consumes the two parts directly at different precisions.
static Halves evaluate(u64 n,unsigned threads) {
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
    auto pending=std::async(threads>1?std::launch::async:std::launch::deferred,[&] {
        const int old=flint_set_num_workers(threads>1?1:0);
        scales[0]=power(10005,3*width);
        for(u64 i=1;i<scales.size();++i) scales[i]=big_product(scales[i-1],scales[i-1]);
        auto q=big_product(scales.back(),scales.back());
        edge_split::adjust_three(q,-edge_split::ternary_sum(n/2));
        q<<=bitcount(base::binary_scale(0,n/2));
        flint_reset_num_workers(old);
        if(threads>1) flint_cleanup();
        return q;
    });
    {
        const auto primes=edge_split::sieve(n);
        const PackedPlan plan(width);
        parallel_for(2*tiles-1,threads,[&](std::size_t i) {
            if(i>=tiles-1) {
                auto& p=pieces[i-tiles+1];
                p.t=plan.block(p.l,p.h,p.l,p.h).t;
            } else {
                const u64 id=i+1,level=bits(id);
                const u64 w=width*(tiles>>level);
                const u64 h=n-(id-(1ULL<<(level-1)))*2*w;
                edges[id]=factors(primes,h-2*w,h-w,h);
            }
        });
    }
    mpz_class q=pending.get();
    for(u64 j=0;pieces.size()>2;++j) {
        std::vector<Piece> next(pieces.size()/2);
        // At the top two rounds let FLINT use its full pool per product.
        parallel_for(pieces.size(),pieces.size()<=4?1:threads,[&](std::size_t u) {
            const auto i=u/2;
            const auto& l=pieces[2*i+1];
            const auto& r=pieces[2*i];
            auto& f=edges[next.size()+i];
            if(!(u&1)) {
                auto g=f.left==1 ? scales[j] : big_product(scales[j],f.left);
                edge_split::adjust_three(g,edge_split::ternary_sum(l.h)-edge_split::ternary_sum(r.h));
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

    if(edges[1].left!=1) throw std::logic_error("unexpected top multiplier");
    auto t=std::move(pieces[1].t);
    mpz_addmul_ui(t.get_mpz_t(),q.get_mpz_t(),base::intercept);
    return {std::move(t),std::move(q),std::move(pieces[0].t),std::move(edges[1].right),n/2};
}
} // namespace paired_tree
