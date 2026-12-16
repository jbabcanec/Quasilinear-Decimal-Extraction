#pragma once
// Inside namespace halves after decimal_cpu_factors.hpp. The caller must
// call cpu_fft_init() once before starting any helper threads. The C
// wrapper uses private FFT scratch, released by cpu_fft_release().
extern "C" void cpu_fft_init(void);
extern "C" void cpu_fft_release(void);
extern "C" mp_limb_t cpu_cycle(mp_ptr,mp_srcptr,mp_limb_t,mp_srcptr,mp_limb_t,mp_limb_t);

namespace cycles {
struct Workspace {
    ~Workspace(){cpu_fft_release();}
};

// For positive arguments, return a*b mod (2^B-1) in [0,2^B-1].
// The fallback returns the ordinary exact product and sets B=0.
static mpz_class multiply(const mpz_class& a,const mpz_class& b,u64 need,u64& B) {
    const auto an=mpz_size(a.get_mpz_t()),bn=mpz_size(b.get_mpz_t());
    const auto ap=mpz_limbs_read(a.get_mpz_t()),bp=mpz_limbs_read(b.get_mpz_t());
    B=0;
    if(std::min(an,bn)>=512) {
        mpz_class z;
        auto p=mpz_limbs_write(z.get_mpz_t(),an+bn);
        B=an>=bn ? cpu_cycle(p,ap,an,bp,bn,need) : cpu_cycle(p,bp,bn,ap,an,need);
        mpz_limbs_finish(z.get_mpz_t(),B/64);
        if(B) return z;
    }
    return big_product(a,b);
}

// The two arguments to each subtraction below are reduced to [0,2^B-1]
// (with <10005 extra units allowed in the square). The exact difference
// lies in (-2^(B-2),2^(B-2)), so at most one adjustment is necessary.
static void center(mpz_class& x,u64 B) {
    if(bits(x)<B) return;
    if(x<0) {
        x+=mpz_class(1)<<bitcount(B);
        --x;
    } else {
        x-=mpz_class(1)<<bitcount(B);
        ++x;
    }
}

static mpz_class root_error(const mpz_class& r,u64 m) {
    u64 B;
    auto e=multiply(r,r,m+11,B);
    e*=10005UL;
    if(!B) {
        cpu_factors::subtract_from_power(e,2*m);
        return e;
    }
    const auto carry=mpz_getlimbn(e.get_mpz_t(),B/64);
    mpz_fdiv_r_2exp(e.get_mpz_t(),e.get_mpz_t(),bitcount(B));
    e+=static_cast<unsigned long>(carry);
    mpz_neg(e.get_mpz_t(),e.get_mpz_t());
    e+=mpz_class(1)<<bitcount((2*m)%B);
    center(e,B);
    return e;
}

static mpz_class root_lift(u64 N) {
    if(N<=131072) return root_reciprocal(N);
    const u64 m=(N+2)/3+16;
    auto r=root_lift(m);
    const auto e=root_error(r,m);
    auto v=big_product(r,e);
    const u64 len=bits(v),drop=len>m+24 ? len-m-24 : 0;
    mpz_class hi=v>>bitcount(drop);
    hi*=3UL;
    auto w=big_product(hi,e);
    w>>=bitcount(5*m+3-N-drop-8);
    v>>=bitcount(3*m+1-N-8);
    v+=w;
    root_round_shift(v,8);
    r<<=bitcount(N-m);
    r+=v;
    return r;
}

static mpz_class reciprocal(const mpz_class& t,u64 b,u64 p) {
    if(p<=131072) return cpu_factors::reciprocal(t,b,p);
    const u64 m=(p+2)/3+16,L=p+16,g=12;
    auto r=reciprocal(t,b,m);
    u64 B;
    auto e=multiply(r,t>>bitcount(b-L),L+4,B);
    if(B) {
        mpz_neg(e.get_mpz_t(),e.get_mpz_t());
        e+=mpz_class(1)<<bitcount((L+m)%B);
        center(e,B);
    } else cpu_factors::subtract_from_power(e,L+m);
    e>>=bitcount(L-2*m-g);
    auto v=big_product(r,e);
    const u64 len=bits(v),cut=len>m+24?len-m-24:0;
    e>>=bitcount(m);
    auto w=big_product(v>>bitcount(cut),e);
    w>>=bitcount(6*m+g-p-cut);
    v>>=bitcount(4*m-p);
    v+=w;
    root_round_shift(v,g);
    r<<=bitcount(p-m);
    r+=v;
    return r;
}

// Fold odd * 2^shift by a B-bit rotation. The terms have disjoint bits.
static void rotate(mpz_class& odd,u64 shift,u64 B) {
    shift%=B;
    if(bits(odd)+shift>B) {
        mpz_class high=odd>>bitcount(B-shift);
        mpz_fdiv_r_2exp(odd.get_mpz_t(),odd.get_mpz_t(),bitcount(B-shift));
        odd<<=bitcount(shift);
        odd+=high;
    } else odd<<=bitcount(shift);
}

// Optional shorter transform for b just above an eight-prime threshold.
// E = odd*2^shift - x*t satisfies |E| < 2^(b+1). Compute any v in
// [-M,M] congruent to E mod M, M=2^B-1, with B just below b. For
// h=b+4-B we have h<=B and h<=shift, hence
//      j=(E-v)/M = v+x*t mod 2^h,   |j| < 2^(h-1).
// A short ordinary product therefore recovers j with its exact sign.
static bool short_error(mpz_class& out,const mpz_class& x,const mpz_class& t,
                        mpz_class& odd,u64 shift,u64 b,u64 d) {
    if(b<188*2048) return false;
    const u64 B=188ULL<<(bits(b/188)-1),h=b+4-B;
    if(h>B/12 || h>shift || bits(odd)>B || bits(x)>B) return false;
    mpz_class v;
    {
        mpz_class f=t>>bitcount(B),lo;
        mpz_fdiv_r_2exp(lo.get_mpz_t(),t.get_mpz_t(),bitcount(B));
        f+=lo;
        if(bits(f)>B) {
            mpz_clrbit(f.get_mpz_t(),bitcount(B));
            ++f;
        }
        u64 actual;
        v=multiply(x,f,B,actual);
        if(actual!=B) return false;
    }
    rotate(odd,shift,B);
    odd-=v;
    mpz_class a,c;
    mpz_fdiv_r_2exp(a.get_mpz_t(),x.get_mpz_t(),bitcount(h));
    mpz_fdiv_r_2exp(c.get_mpz_t(),t.get_mpz_t(),bitcount(h));
    auto j=big_product(a,c);
    mpz_fdiv_r_2exp(a.get_mpz_t(),odd.get_mpz_t(),bitcount(h));
    j+=a;
    mpz_fdiv_r_2exp(j.get_mpz_t(),j.get_mpz_t(),bitcount(h));
    if(mpz_tstbit(j.get_mpz_t(),bitcount(h-1)))
        j-=mpz_class(1)<<bitcount(h);
    odd-=j;
    odd+=j<<bitcount(B);
    odd>>=bitcount(d);
    out.swap(odd);
    return true;
}

static mpz_class quotient_error(const mpz_class& x,const mpz_class& t,mpz_class odd,
                                u64 shift,u64 b,u64 d,bool shorten) {
    mpz_class v;
    if(shorten && short_error(v,x,t,odd,shift,b,d)) return v;
    u64 B;
    v=multiply(x,t,b+4,B);
    if(!B) return cpu_factors::residual(std::move(v),b,d);
    rotate(odd,shift,B);
    odd-=v;
    center(odd,B);
    odd>>=bitcount(d);
    return odd;
}
} // namespace cycles

static mpz_class cyclic_paired_quotient(paired_tree::Halves z,u64 P,unsigned threads=1,
                                         bool short_cycle=false) {
    const u64 m=(P+1)/2+24,b=bits(z.T);
    if(!threads || b<m+16 || z.Q<=0 || z.T<=0)
        throw std::logic_error("invalid paired quotient");
    const u64 d=b-m-8,zeros=mpz_scan1(z.Q.get_mpz_t(),0),s=zeros+7;
    if(s>=b || s+m<b+2) return paired_quotient(std::move(z),P);
    cycles::Workspace scratch;
    const unsigned helper=threads>=2 && P>=(1ULL<<21) ? std::max(1u,threads/3):0;
    std::promise<mpz_class> ready;
    auto inv=ready.get_future().share();
    auto other=std::async(helper?std::launch::async:std::launch::deferred,[&,inv] {
        auto task=[&] {
            auto v=cpu_factors::right_part(z,m,d);
            auto w=big_product(v,inv.get());
            w>>=bitcount(m+8);
            return w;
        };
        if(!helper) return task();
        cpu_factors::Cleanup cleanup;
        cycles::Workspace local;
        cpu_factors::WorkerLimit limit(helper);
        return task();
    });
    mpz_class x,u;
    {
        cpu_factors::WorkerLimit limit(threads-helper);
        try {
            ready.set_value(cycles::reciprocal(z.T,b,m));
        } catch(...) {
            ready.set_exception(std::current_exception());
            throw;
        }
        z.Q>>=bitcount(zeros);
        z.Q*=3335UL;
        x=big_product(z.Q,inv.get());
        x>>=bitcount(b-s);
        u=cycles::quotient_error(x,z.T,std::move(z.Q),m+s,b,d,short_cycle);
        mpz_class().swap(z.T);
        u-=other.get();
    }
    u=big_product(u,inv.get());
    root_round_shift(u,3*m+8-P);
    x<<=bitcount(P-m);
    x+=u;
    return x;
}

static mpz_class cyclic_root_shift(u64 n,u64 P,u64 G,unsigned threads=1) {
    const u64 m=(P+2)/3+32;
    if(m<n+G+8) return shifted_root(n,P,G);
    if(!threads) throw std::logic_error("invalid root worker count");
    cycles::Workspace scratch;
    const unsigned helper=threads>=2 && P>=(1ULL<<21) ? std::max(1u,threads*2/5):0;
    mpz_class a,e;
    {
        auto fives=std::async(helper?std::launch::async:std::launch::deferred,[&] {
            if(!helper) return power(5,n);
            cpu_factors::Cleanup cleanup;
            cycles::Workspace local;
            cpu_factors::WorkerLimit limit(helper);
            return power(5,n);
        });
        mpz_class r,f;
        {
            cpu_factors::WorkerLimit limit(threads-helper);
            r=cycles::root_lift(m);
            e=cycles::root_error(r,m);
            r*=10005UL;
            f=fives.get();
        }
        a=big_product(f,r);
    }
    const u64 len=bits(a),drop=len>2*m+24 ? len-2*m-24 : 0;
    if(drop>=2*m+1) throw std::logic_error("unexpected cubic root scale");
    auto v=big_product(a>>bitcount(drop),e);
    const u64 shift=2*m+1-drop;
    a+=v>>bitcount(shift);
    const u64 vlen=bits(v),cut=vlen>m+24 ? vlen-m-24 : 0;
    if(cut>=shift+2*m+2) throw std::logic_error("unexpected cubic correction scale");
    v>>=bitcount(cut);
    v*=3UL;
    v=big_product(v,e);
    a+=v>>bitcount(shift+2*m+2-cut);
    root_round_shift(a,m-n-G);
    return a;
}

