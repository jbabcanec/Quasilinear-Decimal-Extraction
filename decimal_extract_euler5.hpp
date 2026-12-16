#pragma once
// For A=1+2lo the omitted part of the 5-series, including its powers,
// is (-1)^lo 2^(n+3) 5^(n-A+2)/(13 A) sum_{r>=0} t_r, where
// t_0=1, t_r=t_(r-1) r/[13(A+2r)]. This follows by expanding
// (25+x^2)^(-1) about x^2=1 inside the integral of 25 x^(A-1)/(25+x^2).
namespace euler5 {
// Remove factorial content every five levels below the top three.
static constexpr u64 rate=32,skip=8;
static PQT combine(const PQT& a,const PQT& b) {
    return {big_product(a.p,b.p),big_product(a.q,b.q),
            big_product(a.t,b.q)+big_product(a.p,b.t)};
}
// P/Q = t_(hi-1)/t_(lo-1), T/Q = sum_{r=lo}^{hi-1} t_r/t_(lo-1).
static PQT split(u64 A,u64 lo,u64 hi) {
    const u64 width=hi-lo;
    if(width<=4 && width*bits(13*(A+2*(hi-1)))<=128) {
        u128 p=1,q=1,t=0;
        for(u64 r=hi;r-->lo;) {
            t=r*(q+t);
            p*=r; q*=13*(A+2*r);
        }
        return {integer128(p),integer128(q),integer128(t)};
    }
    const u64 mid=(lo+hi)/2;
    return combine(split(A,lo,mid),split(A,mid,hi));
}
// For each odd prime power q, every summand has a run of r factors
// followed by a run of 13(A+2r) factors. Across both runs there are
// at least floor(width/q)-1 multiples of q. Subtract earlier removals.
static mpz_class common(u64 width,u64 previous,const std::vector<u64>& primes) {
    std::vector<std::uint32_t> fs;
    for(u64 p:primes) {
        if(p>width/2) break;
        u64 e=0;
        for(u64 q=p;q<=width/2;q*=p) {
            e+=width/q-1;
            if(q<=previous) e-=(width/previous)*(previous/q-1);
        }
        while(e) {
            u64 v=1;
            do {v*=p;--e;} while(e && v<=UINT32_MAX/p);
            fs.push_back(static_cast<std::uint32_t>(v));
        }
    }
    return denominator_product(fs);
}
static CoreValue evaluate(const Group&,u64 n,u64 G,u64 lo,u64 hi,u64 length,
                          unsigned threads,u64,GroupStats& gs,
                          const std::function<void()>& blocks_done) {
    const u64 A=1+2*lo;
    const i64 exponent=static_cast<i64>(n)-static_cast<i64>(A)+2;
    if(exponent<0) throw std::logic_error("invalid 5 tail exponent");
    const u64 target=n+3+G+3+(2322*static_cast<u64>(exponent)+999)/1000;
    // The floating estimate only chooses an initial truncation. The exact
    // P/Q test below certifies it, with a geometric fallback on a miss.
    auto excess=[&](u64 r) {
        const long double z=A*.5L+1;
        return target+8+(std::lgamma(r+1.L)+std::lgamma(z)-std::lgamma(z+r))
            /std::log(2.L)-r*std::log2(26.L);
    };
    u64 l=0,h=target/4+1;
    while(h-l>1) {const u64 m=(l+h)/2;if(excess(m)>0)l=m;else h=m;}
    const u64 width=std::min<u64>(h,length);
    gs.t_lo=lo;gs.t_hi=hi;gs.block_length=width;
    auto start=Clock::now();
    for(unsigned attempt=0;attempt<2;++attempt) {
        const u64 blocks=(h+width-1)/width;
        const u64 depth=streaming ? bits((blocks-1)/(threads*3)) : 0;
        const u64 tile=width<<depth;
        std::vector<PQT> nodes((h+tile-1)/tile);
        const auto primes=primes_to(h/2);
        auto normalize=[&](PQT& z,const mpz_class& f) {
            if(f==1) return;
            for(mpz_class* x:{&z.p,&z.q,&z.t}) {
                if(lcm_invariant_checks && !mpz_divisible_p(x->get_mpz_t(),f.get_mpz_t()))
                    throw std::logic_error("inexact Euler cancellation");
                exact_quotient(*x,*x,f);
            }
        };
        std::vector<mpz_class> factors(bits(blocks-1)+1,mpz_class(1));
        u64 previous=0;
        for(u64 k=0;k<factors.size();++k) {
            const u64 w=width<<k;
            if(!k || (w>=rate*previous && w<=h/skip)) {
                factors[k]=common(w,previous,primes);
                previous=w;
            }
        }
        auto visit=[&](auto&& self,u64 j,u64 k)->PQT {
            const u64 w=width<<k;
            PQT z;
            if(!k) z=split(A,j+1,std::min(h,j+w)+1);
            else {
                auto left=self(self,j,k-1);
                if(j+w/2>=h) return left;
                z=combine(left,self(self,j+w/2,k-1));
            }
            if(j+w<=h) normalize(z,factors[k]);
            return z;
        };
        parallel_for(nodes.size(),threads,[&](std::size_t i) {
            nodes[i]=visit(visit,i*tile,depth);
            release_scratch(tile);
        });
        gs.core_terms+=h+1;gs.nblocks+=blocks;gs.blocks_wall+=elapsed(start);
        if(!attempt && blocks_done)blocks_done();
        start=Clock::now();
        for(u64 k=depth+1;nodes.size()>1;++k) {
            const u64 w=width<<k;
            const std::size_t pairs=nodes.size()/2;
            std::vector<PQT> next((nodes.size()+1)/2);
            parallel_for(pairs,threads,[&](std::size_t i) {
                next[i]=combine(nodes[i*2],nodes[i*2+1]);
                if((i+1)*w<=h)normalize(next[i],factors[k]);
                release_scratch(w);
            });
            if(nodes.size()&1)next.back()=std::move(nodes.back());
            nodes.swap(next);
        }
        gs.merges+=elapsed(start);
        start=Clock::now();
        auto& z=nodes.front();
        // The remaining sum is below t_h/25 since t_(r+1)/t_r<1/26.
        if((z.p<<bitcount(target))>=z.q) { h=target/4+1;continue; }
        mpz_class().swap(z.p);
        mpz_class num=z.q+z.t;
        mpz_class().swap(z.t);
        if(lo&1)num=-num;
        num=big_product(num,power(5,static_cast<u64>(exponent)));
        num<<=bitcount(n+3+G);
        z.q*=static_cast<unsigned long>(A);
        z.q*=13;
        auto value=floor_div(num,z.q);
        reduce(value,G);
        gs.finish+=elapsed(start);
        ++gs.pieces;
        return {std::move(value),1};
    }
    throw std::logic_error("failed 5 tail certificate");
}
} // namespace euler5
