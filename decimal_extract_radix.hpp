#pragma once
// Native experiment for validation/radix_lift_2026-12-14.md. Compute the
// multiplier and every row afresh. Neighboring intervals share the upper
// multiplier via an affine transfer. This is separate from prime batching.
namespace radix {
struct Result {
    mpz_class acc;
    u64 errors=0, m=0, s=0, r=0, chunks=0;
};

// Im sum B^(4*hi-k)/k, 4*lo < k <= 4*hi. B=1+i, B^4=-4.
// In each four positions the numerators before the common weight are
// 2,2,1,0. Absorb the factor 2 in 4t+2 to reuse the odd LCM tree.
static Rational geometric(const fused::Plan& plan,u64 lo,u64 hi) {
    if(hi-lo<=64) return plan.block(lo,hi);
    const auto mid=(lo+hi)/2;
    auto left=geometric(plan,lo,mid),right=geometric(plan,mid,hi);
    return plan.merge(left,right,lo,mid,hi);
}

// Return only the requested bits. Computing W >> shift first at every
// internal node would repeatedly copy a linear-size integer.
static mpz_class slice(const mpz_class& W,u64 shift,u64 count) {
    static_assert(GMP_NAIL_BITS==0,"radix slices require full limbs");
    const u64 first=shift/GMP_NUMB_BITS,offset=shift%GMP_NUMB_BITS;
    const u64 size=mpz_size(W.get_mpz_t());
    if(first>=size || !count) return 0;
    const u64 limbs=std::min(size-first,(offset+count+GMP_NUMB_BITS-1)/GMP_NUMB_BITS);
    mpz_class z;
    mpz_import(z.get_mpz_t(),limbs,-1,sizeof(mp_limb_t),0,0,mpz_limbs_read(W.get_mpz_t())+first);
    z>>=bitcount(offset);
    reduce(z,count);
    return z;
}

// For i in [lo,hi) write W_i=floor(W/2^(bi)). The exact contribution
// sum W_i Im H_i equals (W_(hi-1)*t + u)/d. When joining two intervals,
// W_(mid-1) = 2^(b*(hi-mid))*W_(hi-1) + v, with v one disjoint bit range.
struct Transfer { mpz_class t,u,d; };
static Transfer transfer(const fused::Plan& plan,const mpz_class& W,u64 m,u64 s,u64 lo,u64 hi) {
    auto at=[=](u64 j){return (m+(j-1)*s)/4;};
    if(hi-lo==1) {
        auto row=geometric(plan,at(lo),at(hi));
        return {std::move(row.n),0,std::move(row.d)};
    }
    const u64 mid=(lo+hi)/2,b=s/2;
    auto l=transfer(plan,W,m,s,lo,mid),r=transfer(plan,W,m,s,mid,hi);
    const auto common=plan.common(at(lo),at(mid),at(hi));
    mpz_class dl,dr;
    plan.divide(dl,l.d,common);
    plan.divide(dr,r.d,common);
    auto t=big_product(l.t,dr);
    const auto v=slice(W,b*(mid-1),b*(hi-mid));
    auto u=big_product(v,t);
    if(l.u!=0) u+=big_product(l.u,dr);
    if(r.u!=0) u+=big_product(r.u,dl);
    t<<=bitcount(b*(hi-mid));
    t+=big_product(r.t,dl);
    return {std::move(t),std::move(u),big_product(l.d,dr)};
}

// With no padding, -4 W Im F(m) uses machine-word modular powers.
static mpz_class leading(u64 n,u64 m,u64 guard) {
    mpz_class total;
    for(u64 k=1;k<=m;++k) {
        const u64 h=m-k;
        if(!(h&3)) continue;
        // |Im B^h| is exactly 2^floor(h/2) for h not divisible by 4.
        u64 d=k,twos=n-m/2+2+h/2,fives=n;
        while(!(d&1)) { d>>=1; --twos; }
        while(d%5==0) { d/=5; --fives; }
        if(d==1) continue;
        const u64 residue=two_five_residue(twos,fives,static_cast<uint32_t>(d));
        mpz_class v=integer(residue);
        v<<=bitcount(guard);
        v/=static_cast<unsigned long>(d);
        if(h&4) total+=v; else total-=v;
    }
    reduce(total,guard);
    return total;
}

// Imaginary parts of [x^h](1-x)^r/(1-Bx), in increasing h.
static std::vector<mpz_class> strip(u64 r) {
    std::vector<mpz_class> row;
    row.reserve(r);
    mpz_class x=0,y=0,c=1;
    for(u64 h=0;h<r;++h) {
        mpz_class next=x-y+c;
        y+=x;
        x.swap(next);
        row.push_back(y);
        c*=-static_cast<long>(r-h);
        mpz_divexact_ui(c.get_mpz_t(),c.get_mpz_t(),static_cast<unsigned long>(h+1));
    }
    return row;
}

static Result attempt(u64 position,u64 guard,unsigned threads) {
    const u64 n=std::max<u64>({position-1,1024,8*(guard+12)});
    const u64 m=n-(n%8);
    const u64 s=8*((std::max<u64>(2*(guard+bits(n)+10),
                                  std::min<u64>((n+31)/32,32768))+7)/8);
    if(m<2*s || s>32768 || n>100000000)
        throw std::invalid_argument("radix experiment outside tested parameter range");
    const u64 b=s/2;
    mpz_class W=power(5,n);
    W<<=bitcount(n-m/2);
    const u64 chunks=(bits(W)+b-1)/b;
    // Directly test 4 K 2^(b-r*floor(log2(m/r))) <= 2^-G.
    // A smaller r saves space in the explicit coefficient row.
    u64 r=4;
    while(r<=s && r*(bits(m/r)-1)<b+guard+bits(chunks)+2) r+=4;
    if(r>s)
        throw std::logic_error("insufficient radix tail bound");
    const auto padding=power(10,n-(position-1));
    const auto row=strip(r);
    const Group gaussian{"1+i",4,2,0,{}};
    const u64 active=std::min<u64>(chunks,threads);
    const u64 width=(chunks-1+active-1)/active;
    const fused::Plan plan(gaussian,std::max<u64>(padding==1 ? 0 : m,width*s)/4);
    auto projected=[&](Rational f,const mpz_class& c)->mpz_class {
        if(padding!=1) f.d=big_product(f.d,padding);
        // Discard the integer part only after any padding division.
        auto x=big_product(c,f.n);
        x*=-4;
        floor_remainder(x,x,f.d);
        x<<=bitcount(guard);
        return floor_div(x,f.d);
    };
    std::vector<mpz_class> partial(active);
    // Start the leading row concurrently with the independent ranges.
    mpz_class first;
    parallel_for(active+1,threads,[&](std::size_t lane) {
        if(!lane) {
            first=padding==1 ? leading(n,m,guard) : projected(geometric(plan,0,m/4),W);
            return;
        }
        --lane;
        auto& v=partial[lane];
        const u64 lo=1+(chunks-1)*lane/active,hi=1+(chunks-1)*(lane+1)/active;
        if(hi>lo) {
            auto z=transfer(plan,W,m,s,lo,hi);
            const mpz_class upper=W>>bitcount((hi-1)*b);
            z.u+=big_product(upper,z.t);
            v=projected({std::move(z.u),std::move(z.d)},mpz_class(1));
        }
        for(u64 j=lane;j<chunks;j+=active) {
            const u64 a=m+j*s;
            const auto chunk=slice(W,j*b,b);
            if(chunk==0) continue;
            std::vector<Rational> low;
            low.reserve(r);
            for(u64 k=1;k<=r;++k)
                if(row[r-k]!=0) low.push_back({row[r-k],integer(a+k)});
            v+=projected(rational_tree(std::move(low)),chunk);
            reduce(v,guard);
        }
        release_scratch(n);
    });
    mpz_class sum=std::move(first);
    for(const auto& value:partial) sum+=value;
    reduce(sum,guard);
    return {std::move(sum),m+2*chunks,m,s,r,chunks};
}
} // namespace radix
