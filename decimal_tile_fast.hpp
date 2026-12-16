#pragma once
// Include inside halves after decimal_halves_split.hpp. The caller supplies
// the same immutable primes through 6*n as the top-level edge construction.
namespace fast_tile {
using paired_tree::Primes;
using paired_tree::Factors;
namespace base=chud_split;

struct Plan : paired_tree::PackedPlan {
    using Lower=paired_tree::PackedPlan;
    const Primes& ps;
    const u64 cutoff;
    std::vector<mpz_class> scales;
    using Word=std::uint32_t;
    struct Power {
        Word p,q,reciprocal,t1,t2,t3;
        explicit Power(Word prime,Word pw)
            : p(prime),q(pw),reciprocal(UINT32_MAX/pw),
              t1(prime==3?UINT32_MAX:(pw+5)/6),
              t2((pw+1)/2),t3(prime==3?UINT32_MAX:Word((5ULL*pw+5)/6)) {}
        inline Word rem(Word m) const {
            const Word x=m-Word((u64(m)*reciprocal)>>32)*q;
            return x<q?x:x-q;
        }
        inline Word pending(Word r) const {
            return (r>=t1)+(r>=t2)+(r>=t3);
        }
    };
    std::vector<Power> small;
    mpz_class constant64=1;

    explicit Plan(u64 width,const Primes& sieve,u64 limit=4096)
        : Lower(width), ps(sieve), cutoff(std::max<u64>(limit,128)), scales(bits(width)) {
        // Include every prime power, even when it shares its prime with
        // another entry. A denominator settlement occurs exactly once per q.
        const auto cap=6*std::min(width,cutoff);
        for(u64 p:ps) {
            if(p>cap)break;
            for(u64 q=p;q<=cap;q*=p) {
                small.emplace_back(Word(p),Word(q));
                if(q<=32)constant64*=power(p,(64/q-1)*(p==3?1:3));
            }
        }
        std::sort(small.begin(),small.end(),[](const Power& x,const Power& y){return x.q<y.q;});
        // A right interval has power-of-two length w. Its parent has
        // length at most 2w, also for a ragged leftmost child.
        for(u64 j=0;j<scales.size();++j) {
            const u64 w=1ULL<<j;
            if(width<=cutoff || 2*w<=cutoff || w>=width) continue;
            scales[j]=j && scales[j-1]!=0 ? big_product(scales[j-1],scales[j-1])
                                         : power(10005,3*w);
        }
    }

    static mpz_class product(const std::uint32_t* p,u64 n) {
        if(n>24) {
            const u64 m=n/2;
            return big_product(product(p,m), product(p+m,n-m));
        }
#if GMP_NUMB_BITS==64
        mp_limb_t a[13]; a[0]=1;
        mp_size_t len=1;
        while(n>=2) {
            const u64 v=u64(p[0])*p[1]; p+=2; n-=2;
            const auto c=mpn_mul_1(a,a,len,v);
            if(c) a[len++]=c;
        }
        if(n) {
            const auto c=mpn_mul_1(a,a,len,*p);
            if(c) a[len++]=c;
        }
        return Lower::pack(a,len);
#else
        mpz_class x=1;
        for(u64 i=0;i<n;++i)x*=static_cast<unsigned long>(p[i]);
        return x;
#endif
    }

    // For raw 64-term groups, all but one of the complete periods
    // contribute an index-independent factor already in constant64.
    template<bool raw>
    mpz_class cancellation(u64 l,u64 m,u64 h) const {
        const auto cap=std::min<u64>(6*(h-l),h);
        Primes out;
        out.reserve((h-l)/2+32);
        for(const auto& a:small) {
            if(a.q>cap)break;
            const auto r=a.rem(Word(m));
            if(r+(h-m)<a.q)continue;
            Word f=a.pending(r);
            if constexpr(raw) {
                const Word periods=(r+64)/a.q;
                const auto pre=a.q<=32 ? 64/a.q-1 : 0;
                f=(periods-pre)*(a.p==3?1:3)-f;
            } else if(r>=m-l)f-=a.pending(Word(r-(m-l)));
            if(!f)continue;
            Word v=a.p;
            while(--f) {
                const auto w=u64(v)*a.p;
                if(w>UINT32_MAX){out.push_back(v);v=a.p;}
                else v=Word(w);
            }
            out.push_back(v);
        }
        auto g=product(out.data(),out.size());
        if constexpr(raw)g=big_product(g,constant64);
        return g;
    }
    PQT lower(u64 l,u64 h,u64 lo,u64 hi) const {
        const u64 width=h-l;
        if(width<=64) {
#if GMP_NUMB_BITS==64
            if(width==64 && h<(1ULL<<23)) {
                auto z=Lower::chunk<64>(l+1);
                const auto g=cancellation<true>(l,l,h);
                if(h!=hi)exact_quotient(z.p,z.p,g);
                if(l!=lo)exact_quotient(z.q,z.q,g);
                exact_quotient(z.t,z.t,g);
                return z;
            }
#endif
            return Lower::block(l,h,lo,hi);
        }
        const auto j=bits(width-1)-1;
        const auto m=h-(1ULL<<j);
        auto x=lower(l,m,lo,hi),y=lower(m,h,lo,hi);
        const auto g=cancellation<false>(l,m,h);
        if(g!=1) {
            exact_quotient(x.p,x.p,g);
            exact_quotient(y.q,y.q,g);
        }
        PQT z;
        if(h!=hi)z.p=big_product(x.p,y.p);
        if(l!=lo)z.q=big_product(x.q,y.q);
        y.q=big_product(y.q,odd[j]);
        z.t=big_product(x.t,y.q);
        z.t<<=bitcount(base::binary_scale(m,h));
        z.t+=big_product(x.p,y.t);
        return z;
    }

    Factors edge(u64 l,u64 m,u64 h) const {
        Primes a,b,cube;
        const u64 w=std::min(m-l,h-m);
        a.reserve((h-m)/2); b.reserve(m-l);
        auto collect=[&](u64 p,u64 q) {
            const u64 r=std::uint32_t(m)%std::uint32_t(q);
            const unsigned f=base::Plan::hits(r,q,p==3);
            if(!f) return;
            const unsigned g=r<m-l?0:base::Plan::hits(r-(m-l),q,p==3);
            if(r+h-m>=q) {
                for(unsigned i=0;i<g;++i) a.push_back(static_cast<std::uint32_t>(p));
            } else {
                for(unsigned i=g;i<f;++i) b.push_back(static_cast<std::uint32_t>(p));
            }
        };
        for(const u64 p:ps) {
            if(p*p>6*m) break;
            for(u64 q=p*p;q<=6*m;q*=p) if(q>w) collect(p,q);
        }
        // For small p enumerating floor(m/p) ranges one by one is costly.
        // Test such primes directly, and copy contiguous ranges above cut.
        const u64 cut=std::max<u64>(w,65536);
        auto it=std::upper_bound(ps.begin(),ps.end(),w);
        for(;it!=ps.end() && *it<=cut && *it<=6*m;++it) collect(*it,*it);
        auto range=[&](Primes& out,u64 x,u64 y){
            x=std::max(x,cut);
            if(x<y) {
                const auto lo=std::upper_bound(it,ps.end(),x);
                const auto hi=std::upper_bound(lo,ps.end(),y);
                out.insert(out.end(),lo,hi);
            }
        };
        for(u64 i=0;i<=m/cut;++i) {
            const u64 x=m/(i+1),y=h/(i+1);
            // The three left ranges for d=1,3,5 are nested. Extract
            // their intersection once and cube its product at the end.
            const u64 z=std::min(y,6*l/(6*i+5));
            range(cube,x,z);
            for(u64 d:{1ULL,3ULL,5ULL}) {
                const u64 v=6*l/(6*i+d),u=6*m/(6*i+d);
                range(a,std::max(x,z),std::min(y,v));
                range(b,std::max(y,v),u);
            }
        }
        auto left=product(a.data(),a.size());
        const auto c=product(cube.data(),cube.size());
        if(c!=1) {
            const auto c2=big_product(c,c);
            left=big_product(c2,left==1?c:big_product(c,left));
        }
        return {std::move(left),product(b.data(),b.size())};
    }

    mpz_class numerator(u64 l,u64 h) const {
        const u64 width=h-l;
        if(width<=cutoff) return lower(l,h,l,h).t;
        const auto j=bits(width-1)-1;
        const u64 m=h-(1ULL<<j);
        if(m-l<128) return Lower::block(l,h,l,h).t;
        auto a=numerator(l,m),b=numerator(m,h);
        auto f=edge(l,m,h);
        auto g=f.left==1 ? scales[j] : big_product(scales[j],f.left);
        edge_split::adjust_three(g,edge_split::ternary_sum(m)-edge_split::ternary_sum(h));
        auto t=big_product(a,g);
        t<<=bitcount(base::binary_scale(m,h));
        t+=big_product(b,f.right);
        return t;
    }

    PQT block(u64 l,u64 h,u64 lo,u64 hi) const {
        if(l!=lo || h!=hi) return Lower::block(l,h,lo,hi);
        return {0,0,numerator(l,h)};
    }
};
} // namespace fast_tile
