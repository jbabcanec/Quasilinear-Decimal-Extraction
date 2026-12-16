#pragma once
// Include in namespace halves after decimal_next_quotient.hpp.
// Keep only one product in progress. The fast path shares a reciprocal
// transform. Tight mode splits the large products and skips that cache.
namespace compact_factors {
static void release(mpz_class& x) { mpz_class().swap(x); }

// GMP right shifts retain the old allocation. Shrink before starting
// the next large product if the shifted value will still be live.
static void trim(mpz_class& x) {
    mpz_realloc2(x.get_mpz_t(),bitcount(std::max<u64>(64,bits(x))));
}

// Same signed floors as cycles::reciprocal. Free the error and second
// product as soon as their respective corrections have been consumed.
static mpz_class reciprocal(const mpz_class& t,u64 b,u64 p) {
    if(p<=131072) return cpu_factors::reciprocal(t,b,p);
    const u64 m=(p+2)/3+16,L=p+16,g=12;
    auto r=reciprocal(t,b,m);
    u64 B;
    auto e=cycles::multiply(r,t>>bitcount(b-L),L+4,B);
    if(B) {
        mpz_neg(e.get_mpz_t(),e.get_mpz_t());
        e+=mpz_class(1)<<bitcount((L+m)%B);
        cycles::center(e,B);
    } else cpu_factors::subtract_from_power(e,L+m);
    e>>=bitcount(L-2*m-g);
    trim(e);
    auto v=big_product(r,e);
    const u64 len=bits(v),cut=len>m+24?len-m-24:0;
    e>>=bitcount(m);
    trim(e);
    auto w=big_product(v>>bitcount(cut),e);
    release(e);
    w>>=bitcount(6*m+g-p-cut);
    v>>=bitcount(4*m-p);
    v+=w;
    release(w);
    root_round_shift(v,g);
    r<<=bitcount(p-m);
    r+=v;
    return r;
}

// Reduce a nonnegative integer below 2^(2B) modulo 2^B-1. Allow either
// zero or 2^B-1 to represent zero.
static void fold(mpz_class& x,u64 B) {
    mpz_class carry=x>>bitcount(B);
    reduce(x,B);
    x+=carry;
    if(bits(x)>B) {
        mpz_clrbit(x.get_mpz_t(),bitcount(B));
        ++x;
    }
}

// Same two moduli as cycles::short_error. Save only h low bits of t
// and fold the original t in place. Even if a profile is unavailable,
// the ordinary product of x and the folded t has the right residue.
static mpz_class residual(const mpz_class& x,mpz_class t,mpz_class odd,
                          u64 shift,u64 b,u64 d) {
    const u64 B=b>=188*2048 ? 188ULL<<(bits(b/188)-1) : 0;
    const u64 h=b+4-B;
    if(!B || h>B/12 || h>shift || bits(odd)>B || bits(x)>B)
        return cycles::quotient_error(x,t,std::move(odd),shift,b,d,false);
    mpz_class c;
    mpz_fdiv_r_2exp(c.get_mpz_t(),t.get_mpz_t(),bitcount(h));
    fold(t,B);
    u64 actual;
    auto v=cycles::multiply(x,t,B,actual);
    if(actual!=B) {
        if(actual) {
            release(v);
            v=big_product(x,t);
        }
        fold(v,B);
    }
    release(t);
    cycles::rotate(odd,shift,B);
    odd-=v;
    release(v);
    mpz_class a;
    mpz_fdiv_r_2exp(a.get_mpz_t(),x.get_mpz_t(),bitcount(h));
    auto j=big_product(a,c);
    mpz_fdiv_r_2exp(a.get_mpz_t(),odd.get_mpz_t(),bitcount(h));
    j+=a;
    reduce(j,h);
    if(mpz_tstbit(j.get_mpz_t(),bitcount(h-1))) j-=mpz_class(1)<<bitcount(h);
    odd-=j;
    odd+=j<<bitcount(B);
    odd>>=bitcount(d);
    return odd;
}

// Avoid making a copy of the leading 2*m+24 bits of a. Align the cut
// temporarily at a limb boundary. The borrowed operand is read-only,
// and its scope ends before a is restored or otherwise modified.
static mpz_class correction_product(mpz_class& a,const mpz_class& e,u64 drop) {
    const auto pad=(GMP_NUMB_BITS-drop%GMP_NUMB_BITS)%GMP_NUMB_BITS;
    if(pad) a<<=bitcount(pad);
    const auto offset=(pad+drop)/GMP_NUMB_BITS;
    mpz_class v;
    {
        mpz_class hi;
        mpz_roinit_n(hi.get_mpz_t(),mpz_limbs_read(a.get_mpz_t())+offset,
                     static_cast<mp_size_t>(mpz_size(a.get_mpz_t())-offset));
        v=big_product(hi,e);
    }
    if(pad) a>>=bitcount(pad);
    return v;
}

static void correct(mpz_class& a,mpz_class e,u64 m) {
    const u64 len=bits(a),drop=len>2*m+24?len-2*m-24:0;
    if(drop>=2*m+1 || !e || a<=0) throw std::logic_error("invalid cubic root scale");
    const u64 shift=2*m+1-drop;
    auto v=correction_product(a,e,drop);
    const u64 vlen=bits(v),cut=vlen>m+24?vlen-m-24:0;
    if(cut>=shift+2*m+2) throw std::logic_error("invalid cubic correction scale");
    // Floor(floor(V/2^i)/2^j) = floor(V/2^(i+j)), including V<0.
    const u64 common=std::min(shift,cut);
    v>>=bitcount(common);
    if(common==shift) a+=v;
    else a+=v>>bitcount(shift-common);
    v>>=bitcount(cut-common);
    v*=3UL;
    trim(v);
    v=big_product(v,e);
    release(e);
    v>>=bitcount(shift+2*m+2-cut);
    a+=v;
}
} // namespace compact_factors

static mpz_class compact_root_shift(u64 n,u64 P,u64 G,unsigned threads=1) {
    if(!threads) throw std::logic_error("invalid root worker count");
    const u64 m=(P+2)/3+32;
    if(m<n+G+8) return shifted_root(n,P,G);
    cycles::Workspace scratch;
    cpu_factors::WorkerLimit limit(threads);
    auto r=cycles::root_lift(m);
    compact_factors::trim(r);
    // Compute the scaling product before the square, so the residual
    // does not stay live through the two largest power-of-five products.
    auto a=big_product(power(5,n),r);
    a*=10005UL;
    auto e=cycles::root_error(r,m);
    compact_factors::release(r);
    compact_factors::trim(e);
    compact_factors::correct(a,std::move(e),m);
    root_round_shift(a,m-n-G);
    compact_factors::trim(a);
    return a;
}

static mpz_class compact_quotient(paired_tree::Halves z,u64 P,unsigned threads=1) {
    const u64 m=(P+1)/2+24,b=bits(z.T);
    if(!threads || b<m+16 || z.Q<=0 || z.T<=0)
        throw std::logic_error("invalid paired quotient");
    const u64 d=b-m-8,zeros=mpz_scan1(z.Q.get_mpz_t(),0),s=zeros+7;
    if(s>=b || s+m<b+2) return paired_quotient(std::move(z),P);
    cycles::Workspace scratch;
    cpu_factors::WorkerLimit limit(threads);
    z.Q>>=bitcount(zeros);
    z.Q*=3335UL;
    compact_factors::trim(z.Q);
    compact_factors::trim(z.T);
    auto v=cpu_factors::right_part(z,m,d);
    compact_factors::trim(v);
    nfac::Spectrum inv;
    if(split_limit) inv.r=compact_factors::reciprocal(z.T,b,m);
    else inv.prepare(compact_factors::reciprocal(z.T,b,m));
    auto x=inv.high(z.Q,b-s);
    compact_factors::trim(x);
    auto u=compact_factors::residual(x,std::move(z.T),std::move(z.Q),m+s,b,d);
    compact_factors::trim(u);
    u-=inv.high(v,m+8);
    compact_factors::release(v);
    u=inv.high(u,3*m+7-P);
    root_round_shift(u,1);
    x<<=bitcount(P-m);
    x+=u;
    return x;
}
