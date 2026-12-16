#pragma once
// Include in namespace halves after decimal_tile_fast.hpp.
namespace rapid_leaf {
struct Plan : fast_tile::Plan {
    using Base=fast_tile::Plan;
    // Multiply a word index by ceil(2^64/q). The wrapped low limb
    // equals (index mod q)*2^64/q plus an error less than index+1.
    // For q<=3072 and index<2^23 this never crosses another residue.
    struct Shift {
        u64 reciprocal;
        Word powers[4];
        struct Interval { u64 start,length; };
        Interval hit[3];
    };
    std::vector<Shift> shifts[4];
    explicit Plan(u64 width,const fast_tile::Primes& sieve,u64 limit=4096)
        : Base(width,sieve,limit) {
        for(unsigned i=0;i<4;++i) {
            const unsigned w=32u<<i;
            for(const auto& a:small) {
                const auto q=a.q;
                if(q>12*w)break;
                const auto inv=UINT64_MAX/q+1;
                Shift s{inv,{},{}};
                unsigned constant=0;
                auto key=[&](unsigned t){ return t==q?u64(0):t*inv; };
                unsigned j=0;
                bool live=false;
                for(auto u:{a.t1,a.t2,a.t3}) {
                    if(u==UINT32_MAX)continue;
                    if(!i) {
                        // The 64-term leaf has settlements only if r+64>=q.
                        // Remove constant64 and count each remaining hit.
                        const auto d=q-(64%q);
                        const auto e=q<=64;
                        constant+=e;
                        if(!e && d>=u)continue;
                        // p contributes e + [r>=d] - [r>=u].
                        // For q>64 and r<d the answer is zero.
                        // A wrapped interval counts the complement.
                        constant+=d<u;
                        s.hit[j++]={key(u),key(d)-key(u)};
                        live=true;
                    } else {
                        // A settlement on the right and a new hit on
                        // the left amount to q-w <= r and u <= r < u+w.
                        const auto l=std::max(u,q>w?q-w:0u);
                        const auto h=std::min(q,u+w);
                        if(h<=l)continue;
                        s.hit[j++]={key(l),key(h)-key(l)};
                        live=true;
                    }
                }
                if(live) {
                    for(unsigned f=0;f<=3;++f) {
                        const unsigned e=i?f:(constant>f?constant-f:0);
                        // Only reachable entries matter. For raw powers
                        // q<=32 use e<=6. For 32<q<=64 at most five
                        // hits remain (the first such power is 37).
                        // Larger raw powers have p<=384 and e<=3.
                        // On a merge e>=2 implies q<=4w<=1024.
                        Word power=1;
                        for(unsigned z=0;z<e;++z)power*=a.p;
                        s.powers[f]=power;
                    }
                    shifts[i].push_back(s);
                }
            }
        }
    }
    mpz_class cross(u64 m,unsigned idx) const {
        // At most one entry per odd prime power through 3072.
        Word factors[1536];
        unsigned n=0;
        for(const auto& s:shifts[idx]) {
            const auto x=m*s.reciprocal;
            unsigned f=0;
            for(unsigned i=0;i<3;++i)f+=x-s.hit[i].start<s.hit[i].length;
            factors[n]=s.powers[f];
            n+=factors[n]!=1;
        }
        const auto g=product(factors,n);
        return idx?g:big_product(g,constant64);
    }
#if GMP_NUMB_BITS == 64
    // Exact two-term contraction for 1 <= k < j=k+1 < 2^23.
    // p,r < 2^76, lin < 2^53 and whole < 2^123. The positive
    // 3-limb difference times p always fits in four limbs.
    template<bool P,bool Q> static inline void pair(u64 k,Fixed<2>& z) {
        const u64 j=k+1,lin=chud_split::intercept+chud_split::slope*k;
        const u128 p=num(k),r=num(j);
        if constexpr(P) z.pn=mul128(z.p,p,r);
        if constexpr(Q) z.qn=mul128(z.q,cube(k>>__builtin_ctzll(k)),cube(j>>__builtin_ctzll(j)));
        const u128 whole=cube(j)*10939058860032000ULL;
        const u128 l=u128(u64(whole))*lin;
        const u128 h=u128(u64(whole>>64))*lin+(l>>64);
        const u128 sub=r*(lin+chud_split::slope);
        const u128 low=(h<<64)|u64(l);
        const u128 delta=low-sub;
        const u64 x=delta,y=delta>>64,b=(h>>64)-(low<sub);
        const u64 a=p,c=p>>64;
        const u128 ax=u128(a)*x;
        const u128 ay=u128(a)*y+(ax>>64);
        const u128 ab=u128(a)*b+(ay>>64);
        const u128 cx=u128(c)*x+u64(ay);
        const u128 cy=u128(c)*y+u64(ab)+(cx>>64);
        z.t[0]=ax;z.t[1]=cx;z.t[2]=cy;z.t[3]=(ab>>64)+(cy>>64)+c*b;
        z.tn=z.t[3]?4:(z.t[2]?3:2);
    }

    // The outside spines do not contribute the corresponding products.
    template<unsigned W,bool P,bool Q> void raw(u64 k,Fixed<W>& z) const {
        if constexpr(W==2)pair<P,Q>(k,z);
        else {
            Fixed<W/2> l,r;
            raw<W/2,true,Q>(k,l);raw<W/2,P,true>(k+W/2,r);
            if constexpr(P)z.pn=mul(z.p,l.p,l.pn,r.p,r.pn);
            if constexpr(Q)z.qn=mul(z.q,l.q,l.qn,r.q,r.qn);
            mp_limb_t v[W+5],rhs[2*W+5];
            auto c=odd[__builtin_ctz(W/2)].get_mpz_t();
            const auto vn=mul(v,r.q,r.qn,mpz_limbs_read(c),mpz_size(c));
            const auto sn=mul(rhs,l.p,l.pn,r.t,r.tn);
            const u64 shift=chud_split::binary_scale(k+W/2-1,k+W-1);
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

    template<bool P,bool Q> PQT core(u64 k) const {
        Fixed<64> z;
        raw<64,P,Q>(k,z);
        return {P?pack(z.p,z.pn):mpz_class(),Q?pack(z.q,z.qn):mpz_class(),pack(z.t,z.tn,k&1)};
    }
    PQT chunk64(u64 l,u64 lo,u64 hi) const {
        const bool p=l+64!=hi,q=l!=lo;
        return p ? (q?core<true,true>(l+1):core<true,false>(l+1))
                 : (q?core<false,true>(l+1):core<false,false>(l+1));
    }
#endif
    PQT lower(u64 l,u64 h,u64 lo,u64 hi) const {
#if GMP_NUMB_BITS == 64
        const u64 width=h-l;
        if(width<64 || h>=(1ULL<<23))return Base::lower(l,h,lo,hi);
        if(width==64) {
            auto z=chunk64(l,lo,hi);
            const auto g=cross(l,0);
            if(h!=hi)exact_quotient(z.p,z.p,g);
            if(l!=lo)exact_quotient(z.q,z.q,g);
            exact_quotient(z.t,z.t,g);
            return z;
        }
        const auto j=bits(width-1)-1;
        const auto m=h-(1ULL<<j);
        const auto g=(width<=512 && width==(2ULL<<j))
                     ? cross(m,j-5) : cancellation<false>(l,m,h);
        PQT x,y;
        if(width==128) {
            // Combine internal and cross divisors for the left P
            // and right Q. The two T values lose only internal hits.
            x=chunk64(l,lo,hi);y=chunk64(m,lo,hi);
            const auto a=cross(l,0),b=cross(m,0);
            exact_quotient(x.p,x.p,big_product(a,g));
            exact_quotient(y.q,y.q,big_product(b,g));
            if(l!=lo)exact_quotient(x.q,x.q,a);
            if(h!=hi)exact_quotient(y.p,y.p,b);
            exact_quotient(x.t,x.t,a);
            exact_quotient(y.t,y.t,b);
        } else {
            x=lower(l,m,lo,hi); y=lower(m,h,lo,hi);
            if(g!=1) {
                exact_quotient(x.p,x.p,g);
                exact_quotient(y.q,y.q,g);
            }
        }
        PQT z;
        if(h!=hi)z.p=big_product(x.p,y.p);
        if(l!=lo)z.q=big_product(x.q,y.q);
        y.q=big_product(y.q,odd[j]);
        z.t=big_product(x.t,y.q);
        z.t<<=bitcount(chud_split::binary_scale(m,h));
        z.t+=big_product(x.p,y.t);
        return z;
#else
        return Base::lower(l,h,lo,hi);
#endif
    }
};
} // namespace rapid_leaf
