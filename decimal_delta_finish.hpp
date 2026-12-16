#pragma once
namespace delta {
using compact_factors::trim;
using compact_factors::release;
static mpz_class quotient(stride_tree::Result z,u64 P,unsigned threads) {
    const u64 m=(P+1)/2+24,b=bits(z.T);
    if(!threads || b<m+16 || z.odd<=0 || z.T<=0)
        throw std::logic_error("invalid paired quotient");
    const u64 d=b-m-8,s=18*z.length+7;
    if(s>=b || s+m<b+2) throw std::logic_error("unexpected denominator scale");
    cycles::Workspace scratch;
    cpu_factors::WorkerLimit limit(threads);
    stride_tree::finish_right(z);
    trace("right");
    const u64 len=bits(z.right),drop=std::min(2*d,len>m+24?len-m-24:0);
    z.right>>=bitcount(drop);
    trim(z.right);
    z.weight*=426880UL;
    auto v=big_product(z.right,z.weight);
    release(z.weight);
    release(z.right);
    v>>=bitcount(2*d-drop);
    trim(v);
    trim(z.T);
    trace("weight");
    nfac::Spectrum inv;
    inv.prepare(compact_factors::reciprocal(z.T,b,m));
    trace("reciprocal");
    z.odd*=3335UL;
    auto x=inv.high(z.odd,b-s);
    trim(x);
    trace("first");
    auto u=compact_factors::residual(x,std::move(z.T),std::move(z.odd),m+s,b,d);
    trim(u);
    trace("residual");
    u-=inv.high(v,m+8);
    release(v);
    u=inv.high(u,3*m+7-P);
    root_round_shift(u,1);
    x<<=bitcount(P-m);
    x+=u;
    return x;
}
extern "C" void delta_reserve(size_t);
extern "C" void delta_enter(int);
extern "C" int delta_chain(mp_ptr,mp_limb_t,mp_ptr,mp_limb_t,mp_limb_t);

static u64 root_span(u64 n) {
    return 1ULL<<(bits(std::max<u64>(4096,n*3322/(1000*188)))-1);
}
struct RootLease {
    RootLease(u64 span) {
        delta_enter(1);
        split_limit=span*188/64-4;
    }
    ~RootLease() {
        split_limit=0;
        delta_enter(0);
        delta_reserve(0);
    }
};
static mpz_class scale_power(mpz_class f, mpz_class r) {
    const u64 fn=mpz_size(f.get_mpz_t()),rn=mpz_size(r.get_mpz_t());
    if(fn>=16384 && rn>=8192 && split_limit>rn+1024) {
        const auto w=std::max<u64>((fn+3)/4,split_limit-rn);
        auto fp=mpz_limbs_modify(f.get_mpz_t(),fn+rn+1);
        auto rp=mpz_limbs_modify(r.get_mpz_t(),rn);
        const bool ok=delta_chain(fp,fn,rp,rn,w);
        mpz_limbs_finish(r.get_mpz_t(),ok?0:rn);
        mpz_limbs_finish(f.get_mpz_t(),ok?fn+rn:fn);
        if(ok)return f;
    }
    return big_product(f,r);
}
extern "C" int delta_reuse(void*,mp_ptr,mp_limb_t,mp_ptr,mp_limb_t,mp_limb_t);

// The signed error is needed twice. Once its spectrum is built, the
// original limbs are available to save each overlapped product segment.
static void correct(mpz_class& a,mpz_class e,u64 m) {
    const u64 len=bits(a),drop=len>2*m+24?len-2*m-24:0;
    if(drop>=2*m+1 || e==0 || a<=0)throw std::logic_error("invalid cubic root scale");
    const u64 shift=2*m+1-drop;
    const u64 rn=mpz_size(e.get_mpz_t()),n=(len-drop+63)/64;
    if(n<16384 || rn<8192 || split_limit<rn+1024) {
        compact_factors::correct(a,std::move(e),m);
        return;
    }
    const u64 target=std::max<u64>((n+3)/4,split_limit-rn);
    const u64 count=(n+target-1)/target,width=(n+count-1)/count;
    nfac::Spectrum spec;
    spec.prepare(std::move(e),width);
    if(!spec.plan) {
        compact_factors::correct(a,std::move(spec.r),m);
        return;
    }
    const bool negative=spec.r<0;
    auto multiply=[&](mpz_class x) {
        bool sign=(x<0)!=negative;
        const u64 fn=mpz_size(x.get_mpz_t());
        auto dest=mpz_limbs_modify(x.get_mpz_t(),fn+rn+1);
        auto scratch=mpz_limbs_write(spec.r.get_mpz_t(),rn);
        int ok=delta_reuse(spec.plan,dest,fn,scratch,rn,width);
        mpz_limbs_finish(spec.r.get_mpz_t(),0);
        const auto used=static_cast<mp_size_t>(fn+rn);
        mpz_limbs_finish(x.get_mpz_t(),ok?(sign?-used:used):0);
        if(!ok) throw std::logic_error("invalid correction product shape");
        return x;
    };
    auto v=multiply(a>>bitcount(drop));
    const u64 vl=bits(v),cut=vl>m+24?vl-m-24:0;
    if(cut>=shift+2*m+2)throw std::logic_error("invalid root correction shift");
    const u64 common=std::min(shift,cut);
    v>>=bitcount(common);
    if(common==shift)a+=v;
    else a+=v>>bitcount(shift-common);
    v>>=bitcount(cut-common);
    v*=3UL;
    v=multiply(std::move(v));
    v>>=bitcount(shift+2*m+2-cut);
    a+=v;
}
static mpz_class radical(u64 n,u64 P,u64 G) {
    RootLease lease(root_span(n));
    const u64 m=(P+2)/3+32;
    if(m<n+G+8) return shifted_root(n,P,G);
    cycles::Workspace scratch;
    auto r=cycles::root_lift(m);
    trim(r);
    auto e=cycles::root_error(r,m);
    trim(e);
    trace("root lift");
    auto a=scale_power(power(5,n),std::move(r));
    a*=10005UL;
    trace("scaled");
    correct(a,std::move(e),m);
    root_round_shift(a,m-n-G);
    trim(a);
    trace("prepared");
    return a;
}
} // namespace delta
