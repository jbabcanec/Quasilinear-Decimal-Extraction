#pragma once
// Included after the three-term engine's Group, GroupStats and Node types.
// Fuse the three rows for 41 and 99 before doing any large arithmetic.
// For a=4t+1, b=2t+1, c=4t+3, factor out the last row's signed powers
// of 2 and 5 (including (-1)^t, but excluding the coefficient sign).
// The remaining rational is
//       41: -800/a + 20/b - 1/c,   99: 5000/a + 50/b + 1/c.
// Within [lo,hi) the rational at t is weighted by (-B)^(hi-1-t).
namespace fused {
static bool edges=false;
// floor(x*p/2^k) with bounded multiplication scratch. Write x in
// three pieces at bit offsets 0,k,2k. Only the top piece is signed.
static mpz_class shifted_product(mpz_class x,const mpz_class& p,u64 k) {
    mpz_class hi=x>>bitcount(k);
    reduce(x,k);
    auto lo=big_product(x,p);
    lo>>=bitcount(k);
    mpz_class().swap(x);
    mpz_class top=hi>>bitcount(k);
    reduce(hi,k);
    auto mid=big_product(hi,p);
    mid+=lo;
    mpz_class().swap(hi); mpz_class().swap(lo);
    auto result=big_product(top,p);
    result<<=bitcount(k);
    result+=mid;
    return result;
}
// floor(x/(d*2^s)) = floor(floor(x/2^s)/d), also for x < 0.
// Fold the guard into the exponent so we never divide by a long zero tail.
static mpz_class finish(Node z,u64 G) {
    i64 shift=z.e2+static_cast<i64>(G);
    if(z.e5>0) {
        const auto p=power(5,static_cast<u64>(z.e5));
        if(streaming && !overlap_series && shift < -16000000 && bits(z.n)>32000000) {
            release_scratch(static_cast<u64>(-shift));
            z.n=shifted_product(std::move(z.n),p,static_cast<u64>(-shift));
            shift=0;
        } else z.n=big_product(z.n,p);
    } else if(z.e5<0) z.d=big_product(z.d,power(5,static_cast<u64>(-z.e5)));
    if(shift<0) z.n>>=bitcount(static_cast<u64>(-shift));
    else z.n<<=bitcount(static_cast<u64>(shift));
    if(streaming && bits(z.n)>16000000) release_scratch(bits(z.n));
    auto v=floor_div(z.n,z.d);
    reduce(v,G);
    return v;
}
struct Plan {
    const Group& group;
    std::vector<mpz_class> five;
    std::vector<u64> primes;

    Plan(const Group& g,u64 largest):group(g),primes(primes_to(4*largest)) {
        if((g.B!=4 && (g.families.size()!=3 || (g.B!=640000 && g.B!=25000000)))
            || (g.B==4 && (g.b2!=2 || g.b5!=0)))
            throw std::logic_error("unknown fused group");
        if(g.B==4) return;
        for(u64 size=1;size<=largest;size*=2) {
            if(size==1) five.push_back(power(5,g.b5));
            else five.push_back(big_product(five.back(),five.back()));
        }
    }

    struct Raw { u128 n,d; };
    Raw magnitude(u64 t) const {
        // a,b,c are 32-bit. The product and the quadratic numerator fit
        // comfortably into 128 bits, even with the 5000 multiplier.
        const u128 a=4*t+1,b=2*t+1,c=a+2;
        // Imaginary part of the geometric row for the Gaussian lift.
        if(group.B==4) return {2*b*c+a*c+a*b,a*b*c};
        const bool minus=group.B==640000;
        return {(minus ? 800*b*c-20*a*c : 5000*b*c+50*a*c)+a*b,a*b*c};
    }

    Rational term(u64 t) const {
        const auto a=magnitude(t);
        mpz_class n=integer128(a.n);
        if(group.B==640000) n=-n;
        return {std::move(n),integer128(a.d)};
    }

#if GMP_NUMB_BITS == 64
    // Combine adjacent rows before making any GMP temporaries. Each
    // denominator is <2^96, each magnitude <2^77 and B <2^25.
    static void mul128(mp_ptr out,u128 a,u128 b) {
        const mp_limb_t x[]={static_cast<u64>(a),static_cast<u64>(a>>64)};
        const mp_limb_t y[]={static_cast<u64>(b),static_cast<u64>(b>>64)};
        mpn_mul_n(out,x,y,2);
    }
    Rational pair(u64 t) const {
        const auto a=magnitude(t),b=magnitude(t+1);
        Rational z;
        mp_ptr n=mpz_limbs_write(z.n.get_mpz_t(),4);
        mp_ptr d=mpz_limbs_write(z.d.get_mpz_t(),4);
        mp_limb_t right[4];
        mul128(n,group.B*a.n,b.d);
        mul128(right,b.n,a.d);
        mul128(d,a.d,b.d);
        // Numerator is sign(row) * (b.n*a.d - B*a.n*b.d).
        // For 41 and 99 the first reciprocal dominates the other two
        // since 1 <= (4t+1)/(2t+1) < 2, so the scaled term wins.
        if(mpn_sub_n(n,n,right,4)) throw std::logic_error("fused pair sign");
        mpz_limbs_finish(z.n.get_mpz_t(),group.B==640000 ? 4 : -4);
        mpz_limbs_finish(z.d.get_mpz_t(),4);
        return z;
    }
#endif

    // Return left.n * dr * (-B)^length. Shift after multiplying the odd
    // parts to avoid multiplying a large block of zero limbs.
    mpz_class weighted(const mpz_class& num,const mpz_class& dr,u64 length) const {
        const u64 e=length*group.b5;
        mpz_class v;
        if(!e) v=big_product(num,dr);
        else if(e<=13) {
            v=big_product(num,dr);
            v*=mpz_get_ui(small_five(e).get_mpz_t());
        } else if((length&(length-1))==0) {
            v=big_product(num,big_product(dr,five[__builtin_ctzll(length)]));
        } else v=big_product(num,big_product(dr,power(5,e)));
        v<<=bitcount(group.b2*length);
        if(length&1) v=-v;
        return v;
    }

    // First build the short block over the product of its denominators.
    Rational split(u64 lo,u64 length) const {
        if(length==1) return term(lo);
#if GMP_NUMB_BITS == 64
        if(speed_mode && length==2 && group.B!=4) return pair(lo);
#endif
        const u64 right=length/2, left=length-right;
        auto l=split(lo,left),r=split(lo+left,right);
        mpz_class n=weighted(l.n,r.d,right);
        n+=big_product(l.d,r.n);
        return {std::move(n),big_product(l.d,r.d)};
    }

    // Map 2t+1 to 4t+2. For odd q the hits now occupy precisely the
    // multiples q*m <= 4*k with m not a multiple of four.
    static u64 hits(u64 k,u64 q) {
        const u64 m=(4*k)/q;
        return m-(m>>2);
    }
    static u64 count(u64 lo,u64 hi,u64 q) {
        return hits(hi,q)-hits(lo,q);
    }

    // For each q=p^j with h hits in the block, the product contains h
    // copies of p at this level and the LCM needs just one if h>0.
    // With two LCM children, remove one copy iff both children have a hit.
    // A hit in b also divides 2b=4t+2, so any two hits lie at distinct
    // multiples of q between 4lo+1 and 4hi-1. Larger q never repeat.
    // Keep 5 in this LCM. The final reduction requires no coprimality.
    mpz_class common(u64 lo,u64 mid,u64 hi) const {
        const u64 cap=4*(hi-lo), guaranteed=2*std::min(mid-lo,hi-mid);
        std::vector<std::uint32_t> factors;
        for(u64 p:primes) {
            if(p>cap) break;
            u64 exponent=0;
            for(u64 q=p;q<=cap;q*=p) {
                if(mid==lo) {
                    const u64 h=count(lo,hi,q);
                    if(h) exponent+=h-1;
                } else if(q<=guaranteed || (count(lo,mid,q) && count(mid,hi,q))) ++exponent;
            }
            while(exponent) {
                u64 v=1;
                do { v*=p; --exponent; } while(exponent && v<=UINT32_MAX/p);
                factors.push_back(static_cast<std::uint32_t>(v));
            }
        }
        return denominator_product(factors);
    }

    static void divide(mpz_class& out,const mpz_class& x,const mpz_class& factor) {
        if(lcm_invariant_checks && !mpz_divisible_p(x.get_mpz_t(),factor.get_mpz_t()))
            throw std::logic_error("inexact fused cancellation");
        exact_quotient(out,x,factor);
    }

    Rational block(u64 lo,u64 hi) const {
        auto result=split(lo,hi-lo);
        const auto factor=common(lo,lo,hi);
        divide(result.n,result.n,factor);
        divide(result.d,result.d,factor);
        return result;
    }

    Rational merge(const Rational& l,const Rational& r,u64 lo,u64 mid,u64 hi) const {
        const auto gcd=common(lo,mid,hi);
        mpz_class dl,dr;
        divide(dl,l.d,gcd);
        divide(dr,r.d,gcd);
        mpz_class n=weighted(l.n,dr,hi-mid);
        n+=big_product(r.n,dl);
        return {std::move(n),big_product(l.d,dr)};
    }

    // Store the full numerator for a node, but only the part of the
    // denominator not shared with its future sibling. The child
    // denominators are then already the multipliers for this merge.
    Rational edge_merge(const Rational& l,const Rational& r,u64 lo,u64 mid,u64 hi,
                        u64 other_lo,u64 other_hi) const {
        const u64 cap=4*(std::max(hi,other_hi)-std::min(lo,other_lo));
        const u64 guaranteed=2*std::min({mid-lo,hi-mid,other_hi-other_lo});
        std::vector<std::uint32_t> up,down;
        for(u64 p:primes) {
            if(p>cap) break;
            int e=0;
            for(u64 q=p;q<=cap;q*=p) {
                if(q<=guaranteed) continue;
                const u64 x=hits(lo,q),y=hits(mid,q),z=hits(hi,q);
                const bool a=x!=y,b=y!=z;
                if(!a&&!b)continue;
                const bool c=other_lo==hi ? z!=hits(other_hi,q) : x!=hits(other_lo,q);
                e+=int(a&&b)-int(c);
            }
            for(int j=0;j<e;++j) up.push_back(static_cast<uint32_t>(p));
            for(int j=0;j>e;--j) down.push_back(static_cast<uint32_t>(p));
        }
        mpz_class d=big_product(l.d,r.d);
        if(!down.empty()) divide(d,d,denominator_product(down));
        if(!up.empty()) d=big_product(d,denominator_product(up));
        auto n=weighted(l.n,r.d,hi-mid);
        n+=big_product(r.n,l.d);
        return {std::move(n),std::move(d)};
    }
};

static CoreValue evaluate(const Group& g,u64 n,u64 G,u64 t_lo,u64 t_hi,u64 length,
                          unsigned threads,u64 wanted,GroupStats& gs,
                          const std::function<void()>& blocks_done) {
    CoreValue out;
    gs.t_lo=t_lo; gs.t_hi=t_hi; gs.block_length=length;
    if(t_lo>=t_hi) { if(blocks_done) blocks_done(); return out; }
    if(t_hi>UINT32_MAX/4 || !wanted || !length)
        throw std::invalid_argument("fused core outside the word range");
    gs.core_terms+=(t_hi-t_lo)*g.families.size();
    auto start=Clock::now();
    struct Piece { u64 lo,hi; Rational v; };
    std::vector<Piece> nodes;
    const u64 blocks=(t_hi-t_lo+length-1)/length;
    const u64 rounds=bits((blocks-1)/wanted);
    const u64 depth=streaming ? std::min(rounds,bits((blocks-1)/(threads*3))) : 0;
    const u64 tile=length<<depth;
    nodes.reserve((t_hi-t_lo+tile-1)/tile);
    // Walk backwards so every right child has the full power-of-two
    // span length at the default block size, including a ragged last pair.
    for(u64 hi=t_hi;hi>t_lo;) {
        const u64 lo=hi-std::min(hi-t_lo,tile);
        nodes.push_back({lo,hi,{}}); hi=lo;
    }
    // After k rounds there are ceil(blocks/2^k) nodes.
    Plan plan(g,std::min(t_hi-t_lo,length<<rounds));
    // A lone ragged left node may sit out several rounds. Its next
    // sibling then spans the whole next larger power-of-two interval.
    auto sibling=[&](u64 lo,u64 hi,u64 w) -> std::pair<u64,u64> {
        const u64 end=length<<rounds;
        while(w<end) {
            if(((t_hi-hi)/w)&1) return {hi,hi+w};
            if(lo>t_lo) return {lo-std::min(lo-t_lo,w),lo};
            w*=2;
        }
        return {lo,lo};
    };
    auto merge=[&](const Rational& l,const Rational& r,u64 lo,u64 mid,u64 hi,u64 w) {
        if(!edges) return plan.merge(l,r,lo,mid,hi);
        const auto [a,b]=sibling(lo,hi,w);
        return plan.edge_merge(l,r,lo,mid,hi,a,b);
    };
    auto visit=[&](auto&& self,u64 lo,u64 hi,u64 w)->Rational {
        if(w>length) {
            if(hi-lo<=w/2) return self(self,lo,hi,w/2);
            const auto mid=hi-w/2;
            auto l=self(self,lo,mid,w/2),r=self(self,mid,hi,w/2);
            return merge(l,r,lo,mid,hi,w);
        }
        if(!edges) return plan.block(lo,hi);
        auto v=plan.split(lo,hi-lo);
        const auto [a,b]=sibling(lo,hi,length);
        auto factor=plan.common(lo,lo,hi);
        plan.divide(v.n,v.n,factor);
        if(a<b) factor=big_product(factor,plan.common(std::min(a,lo),std::max(a,lo),std::max(b,hi)));
        plan.divide(v.d,v.d,factor);
        return v;
    };
    parallel_for(nodes.size(),threads,[&](std::size_t i) {
        auto& s=nodes[i];
        s.v=visit(visit,s.lo,s.hi,tile);
        release_scratch(tile);
    });
    gs.nblocks+=blocks;
    gs.blocks_wall+=elapsed(start);
    if(blocks_done) blocks_done();
    start=Clock::now();
    for(u64 w=tile*2;nodes.size()>wanted;w*=2) {
        const auto pairs=nodes.size()/2;
        std::vector<Piece> next((nodes.size()+1)/2);
        parallel_for(pairs,threads,[&](std::size_t i) {
            const auto& l=nodes[2*i+1];
            const auto& r=nodes[2*i];
            next[i]={l.lo,r.hi,merge(l.v,r.v,l.lo,l.hi,r.hi,w)};
            release_scratch(w);
        });
        if(nodes.size()&1) next.back()=std::move(nodes.back());
        nodes.swap(next);
    }
    std::vector<mpz_class>().swap(plan.five);
    std::vector<u64>().swap(plan.primes);
    gs.merges+=elapsed(start);
    start=Clock::now();
    std::vector<mpz_class> values(nodes.size());
    parallel_for(nodes.size(),threads,[&](std::size_t i) {
        auto& p=nodes[i];
        Node nd;
        nd.n=std::move(p.v.n); nd.d=std::move(p.v.d);
        if((p.hi-1)&1) nd.n=-nd.n;
        nd.e2=e2_of(g,g.families.back(),n,p.hi-1);
        nd.e5=e5_of(g,g.families.back(),n,p.hi-1);
        values[i]=finish(std::move(nd),G);
        release_scratch(n);
    });
    for(const auto& v:values) out.value+=v;
    out.pieces=values.size();
    gs.pieces+=out.pieces;
    gs.finish+=elapsed(start);
    return out;
}
} // namespace fused
