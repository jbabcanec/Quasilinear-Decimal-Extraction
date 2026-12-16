#pragma once
// Included after the three-term engine's Group, GroupStats and Node types.
// Fuse the three rows for 41 and 99 before doing any large arithmetic.
// For a=4t+1, b=2t+1, c=4t+3, factor out the last row's signed powers
// of 2 and 5 (including (-1)^t, but excluding the coefficient sign).
// The remaining rational is
//       41: -800/a + 20/b - 1/c,   99: 5000/a + 50/b + 1/c.
// Within [lo,hi) the rational at t is weighted by (-B)^(hi-1-t).
namespace fused {
struct Plan {
    const Group& group;
    std::vector<mpz_class> five;
    std::vector<u64> primes;

    Plan(const Group& g,u64 largest):group(g),primes(primes_to(4*largest)) {
        if(g.families.size()!=3 || (g.B!=640000 && g.B!=25000000))
            throw std::logic_error("unknown fused group");
        for(u64 size=1;size<=largest;size*=2) {
            if(size==1) five.push_back(power(5,g.b5));
            else five.push_back(big_product(five.back(),five.back()));
        }
    }

    Rational term(u64 t) const {
        // a,b,c are 32-bit. The product and the quadratic numerator fit
        // comfortably into 128 bits, even with the 5000 multiplier.
        const u128 a=4*t+1,b=2*t+1,c=a+2;
        const bool minus=group.B==640000;
        mpz_class n=integer128((minus ? 800*b*c-20*a*c : 5000*b*c+50*a*c)+a*b);
        if(minus) n=-n;
        return {std::move(n),integer128(a*b*c)};
    }

    // Return left.n * dr * (-B)^length. Shift after multiplying the odd
    // parts to avoid multiplying a large block of zero limbs.
    mpz_class weighted(const mpz_class& num,const mpz_class& dr,u64 length) const {
        const u64 e=length*group.b5;
        mpz_class v;
        if(e<=13) {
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
        const u64 right=length/2, left=length-right;
        auto l=split(lo,left),r=split(lo+left,right);
        mpz_class n=weighted(l.n,r.d,right);
        n+=big_product(l.d,r.n);
        return {std::move(n),big_product(l.d,r.d)};
    }

    // Number of multiples of an odd prime power q among 1,3,...,2*k-1.
    static u64 hits(u64 k,u64 q) { return (k+q/2)/q; }
    static u64 count(u64 lo,u64 hi,u64 q) {
        return hits(hi,q)-hits(lo,q)+hits(2*hi,q)-hits(2*lo,q);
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
    nodes.reserve((t_hi-t_lo+length-1)/length);
    // Walk backwards so every right child has the full power-of-two
    // span length at the default block size, including a ragged last pair.
    for(u64 hi=t_hi;hi>t_lo;) {
        const u64 lo=hi-std::min(hi-t_lo,length);
        nodes.push_back({lo,hi,{}}); hi=lo;
    }
    // After k rounds there are ceil(blocks/2^k) nodes.
    const u64 rounds=bits((nodes.size()-1)/wanted);
    const Plan plan(g,std::min(t_hi-t_lo,length<<rounds));
    parallel_for(nodes.size(),threads,[&](std::size_t i) {
        auto& s=nodes[i];
        s.v=plan.block(s.lo,s.hi);
    });
    gs.nblocks+=nodes.size();
    gs.blocks_wall+=elapsed(start);
    if(blocks_done) blocks_done();
    start=Clock::now();
    while(nodes.size()>wanted) {
        const auto pairs=nodes.size()/2;
        std::vector<Piece> next((nodes.size()+1)/2);
        parallel_for(pairs,threads,[&](std::size_t i) {
            const auto& l=nodes[2*i+1];
            const auto& r=nodes[2*i];
            next[i]={l.lo,r.hi,plan.merge(l.v,r.v,l.lo,l.hi,r.hi)};
        });
        if(nodes.size()&1) next.back()=std::move(nodes.back());
        nodes.swap(next);
    }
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
        values[i]=finish_node(std::move(nd),G);
    });
    for(const auto& v:values) out.value+=v;
    out.pieces=values.size();
    gs.pieces+=out.pieces;
    gs.finish+=elapsed(start);
    return out;
}
} // namespace fused
