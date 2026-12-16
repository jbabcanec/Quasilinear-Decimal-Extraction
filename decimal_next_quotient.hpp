#pragma once
// Included inside namespace halves after decimal_cpu_cycle.hpp.
// The shared transform lives only through a single lift or quotient.

namespace nfac {
extern "C" void* nfac_start(mp_srcptr,u64,u64);
extern "C" void nfac_stop(void*);
extern "C" int nfac_high(void*,mp_ptr,mp_srcptr,u64,u64);
struct Spectrum {
    mpz_class r;
    void* plan=nullptr;
    Spectrum()=default;
    Spectrum(const Spectrum&)=delete;
    Spectrum& operator=(const Spectrum&)=delete;
    ~Spectrum(){nfac_stop(plan);}
    void prepare(mpz_class t,u64 capacity=0) {
        if(plan) throw std::logic_error("duplicate spectrum setup");
        r.swap(t);
        const auto n=mpz_size(r.get_mpz_t());
        plan=nfac_start(mpz_limbs_read(r.get_mpz_t()),n,capacity?capacity:n+4);
    }
    // Exact signed floor of a*r/2^cut. The C routine accepts only when
    // the guard limb proves a stable magnitude floor and nonzero tail.
    // For a negative product this means rounding the magnitude up.
    mpz_class high(const mpz_class& a,u64 cut) const {
        if(plan) {
            mpz_class z;
            const auto n=mpz_size(a.get_mpz_t()),len=n+mpz_size(r.get_mpz_t());
            auto dest=mpz_limbs_write(z.get_mpz_t(),len);
            if(nfac_high(plan,dest,mpz_limbs_read(a.get_mpz_t()),n,cut)) {
                const auto nout=static_cast<mp_size_t>(len-cut/64);
                if((a<0)!=(r<0)) {
                    dest[nout]=mpn_add_1(dest,dest,nout,1);
                    mpz_limbs_finish(z.get_mpz_t(),-nout-1);
                } else mpz_limbs_finish(z.get_mpz_t(),nout);
                return z;
            }
            mpz_limbs_finish(z.get_mpz_t(),0);
        }
        auto z=big_product(a,r);
        z>>=bitcount(cut);
        return z;
    }
};
}
static mpz_class next_quotient(paired_tree::Halves z,u64 P,unsigned threads=1,
                                unsigned share=2) {
    const u64 m=(P+1)/2+24,b=bits(z.T);
    if(!threads || b<m+16 || z.Q<=0 || z.T<=0)
        throw std::logic_error("invalid paired quotient");
    const u64 d=b-m-8,zeros=mpz_scan1(z.Q.get_mpz_t(),0),s=zeros+7;
    if(s>=b || s+m<b+2) return paired_quotient(std::move(z),P);
    cycles::Workspace scratch;
    const unsigned helper=threads>=2 && P>=(1ULL<<21) && share>=2?std::max(1u,threads/share):0;
    std::promise<void> ready;
    auto gate=ready.get_future();
    nfac::Spectrum inv;
    auto other=std::async(helper?std::launch::async:std::launch::deferred,[&] {
        auto task=[&] {
            auto v=cpu_factors::right_part(z,m,d);
            gate.get();
            return inv.high(v,m+8);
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
            inv.prepare(cycles::reciprocal(z.T,b,m));
            ready.set_value();
        } catch(...) {
            ready.set_exception(std::current_exception());
            throw;
        }
        z.Q>>=bitcount(zeros);
        z.Q*=3335UL;
        x=inv.high(z.Q,b-s);
        u=cycles::quotient_error(x,z.T,std::move(z.Q),m+s,b,d,true);
        mpz_class().swap(z.T);
        u-=other.get();
    }
    // Keep the rounding bit. The final one-bit nearest shift gives the
    // same result as rounding the original signed product in one step.
    u=inv.high(u,3*m+7-P);
    root_round_shift(u,1);
    x<<=bitcount(P-m);
    x+=u;
    return x;
}

namespace nfac {
// V=high(A)*E. The first correction consumes V>>shift, the second
// consumes (V>>cut)*3. The sum of input bit lengths minus one is a
// lower bound for bit_length(V), so base does not exceed either shift.
static void root_corrections(mpz_class& a,mpz_class e,u64 m) {
    const u64 len=bits(a),drop=len>2*m+24?len-2*m-24:0;
    if(drop>=2*m+1 || !e || a<=0) throw std::logic_error("invalid cubic root scale");
    const u64 shift=2*m+1-drop;
    Spectrum adjust;
    adjust.prepare(std::move(e),(2*m+32+63)/64);
    mpz_class v;
    u64 cut;
    {
        mpz_class hi=a>>bitcount(drop);
        const u64 bound=bits(hi)+bits(adjust.r);
        const u64 base=std::min(shift,bound>m+25?bound-m-25:0);
        v=adjust.high(hi,base);
        const u64 width=bits(v);
        u64 actual=width+base;
        // For negative V with a nonzero discarded part, |v| is the
        // ceiling instead of the floor. This changes the bit length
        // only at a power of two. For base>0, |v| >= 2^(m+23).
        if(v<0 && base && mpz_scan1(v.get_mpz_t(),0)==width-1 &&
           u64(mpz_scan1(hi.get_mpz_t(),0))+mpz_scan1(adjust.r.get_mpz_t(),0)<base)
            --actual;
        cut=actual>m+24?actual-m-24:0;
        if(cut<base || cut>=shift+2*m+2)
            throw std::logic_error("invalid cubic correction scale");
        a+=v>>bitcount(shift-base);
        v>>=bitcount(cut-base);
    }
    v*=3UL;
    a+=adjust.high(v,shift+2*m+2-cut);
}
}

static mpz_class next_root_shift(u64 n,u64 P,u64 G,unsigned threads=1) {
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
    nfac::root_corrections(a,std::move(e),m);
    root_round_shift(a,m-n-G);
    return a;
}


