#pragma once
// Include in namespace halves. See validation/delta_landen.md for the
// variable argument, transport of both weights, tail, and work estimate.
namespace delta_landen {
static_assert(sizeof(ulong)>=8,"64-bit FLINT limbs required");
constexpr u64 A=13591409,B=545140134,L=27ULL*53360*53360*53360;

// f(w)=4w^3+L(w-1) has derivative >= L everywhere. A residual
// certificate at the final midpoint encloses the unique real root.
static void cubic(Ball& w,slong p) {
    Ball a,b,d;
    arb_one(w.v);
    for(slong bits=48;bits<p;bits*=2) {
        const slong at=std::min(p,2*bits+12);
        arb_mul(a.v,w.v,w.v,at);
        arb_mul(b.v,a.v,w.v,at);
        arb_mul_2exp_si(b.v,b.v,3);
        arb_add_ui(b.v,b.v,L,at);
        arb_mul_ui(a.v,a.v,12,at);
        arb_add_ui(a.v,a.v,L,at);
        arb_div(b.v,b.v,a.v,at);
        arb_get_mid_arb(w.v,b.v);
    }
    arb_mul(a.v,w.v,w.v,p);
    arb_mul(a.v,a.v,w.v,p);
    arb_mul_2exp_si(a.v,a.v,2);
    arb_div_ui(a.v,a.v,L,p);
    arb_sub_ui(d.v,w.v,1,p);
    arb_add(a.v,a.v,d.v,p);
    arb_add_error(w.v,a.v);
    if(!arb_is_positive(w.v))throw std::runtime_error("unresolved cubic");
}

struct Schedule {
    unsigned depth;
    mpz_class score;
    mpz_class terms;
};
// The schedule can be inspected independently for multiprecision bit
// counts. All terms are charged to the same weighted Chudnovsky series.
static Schedule schedule(const mpz_class& precision,const mpz_class& direct) {
    if(precision<1 || direct<1) throw std::invalid_argument("invalid Landen schedule");
    const unsigned long ell=bits(mpz_class(precision+128));
    const unsigned long D=std::max<u64>(1,bits(mpz_class(direct-1)));
    Schedule best{0,0,direct+1};
    for(unsigned long i=1;i<=D;++i)best.score+=mpz_class(58+3*i)*(D+6-i);
    for(unsigned long j=1;j<=ell;++j) {
        const mpz_class h=(mpz_class(57)<<j)-11;
        const mpz_class k=(precision+128+2*ell+h-1)/h;
        const mpz_class work=47*mpz_class(D+6)*(6*j+k);
        if(work<best.score) best={static_cast<unsigned>(j),work,k};
    }
    return best;
}
static u64 count(u64 P,unsigned j) {
    const u64 ell=bits(P+128);
    if(!j || j>ell || j>55)throw std::invalid_argument("depth outside precision range");
    const u64 h=(57ULL<<j)-11;
    return (P+128+2*ell+h-1)/h;
}

// With a positive depth transport the original A+B theta functional
// through the mean steps. X is the same 426880/S at every depth.
static mpz_class evaluate(u64 P,unsigned depth) {
    const u64 K=count(P,depth);
    const slong p=static_cast<slong>(P+160+4*bits(P+128));
    Ball W,C,V,u,v,D,d,z,a,b,x,r,t,h;
    cubic(W,p);
    // x=y, r=R, v=1-t, D=t/2.
    arb_one(u.v);
    arb_sub(x.v,u.v,W.v,p);
    arb_mul_2exp_si(x.v,x.v,-2);
    arb_sub(r.v,u.v,x.v,p);
    arb_sqrt(r.v,r.v,p);
    arb_add_ui(v.v,r.v,1,p);
    arb_mul_2exp_si(v.v,v.v,-1);
    arb_sub(D.v,u.v,v.v,p);
    arb_mul_2exp_si(D.v,D.v,-1);
    arb_mul_2exp_si(t.v,x.v,3);
    arb_add_ui(t.v,t.v,1,p);
    arb_mul_ui(V.v,x.v,2*B,p);
    arb_div(V.v,V.v,t.v,p);
    arb_neg(V.v,V.v);
    arb_add_ui(V.v,V.v,A,p);
    arb_mul(t.v,t.v,r.v,p);
    arb_mul_ui(C.v,W.v,B,p);
    arb_div(C.v,C.v,t.v,p);
    for(unsigned i=0;i<depth;++i) {
        arb_add(h.v,u.v,v.v,p);
        arb_mul(t.v,u.v,v.v,p);
        arb_sqrt(v.v,t.v,p);
        arb_mul_2exp_si(t.v,v.v,1);
        arb_add(u.v,h.v,t.v,p);
        arb_mul_2exp_si(u.v,u.v,-2);
        arb_sub(d.v,u.v,v.v,p);
        arb_mul_2exp_si(t.v,d.v,i);
        arb_sub(D.v,D.v,t.v,p);
    }
    // t is now 2^(j-1) d_j. Subtracting it gives T_j.
    arb_sub(D.v,D.v,t.v,p);
    arb_div(t.v,d.v,u.v,p);
    arb_mul_2exp_si(r.v,t.v,1);
    arb_neg(r.v,r.v);
    arb_add_ui(r.v,r.v,1,p);
    arb_neg(x.v,t.v);
    arb_add_ui(x.v,x.v,1,p);
    arb_mul(x.v,x.v,t.v,p);
    arb_mul_2exp_si(x.v,x.v,2);
    arb_mul_2exp_si(h.v,x.v,2);
    arb_neg(h.v,h.v);
    arb_add_ui(h.v,h.v,1,p); // h=W_j
    arb_sqr(t.v,h.v,p);
    arb_mul(t.v,t.v,h.v,p);
    arb_mul_ui(z.v,x.v,27,p);
    arb_neg(z.v,z.v);
    arb_div(z.v,z.v,t.v,p);
    // r=c_j, W=p_j
    arb_mul(r.v,r.v,u.v,p);
    arb_mul_2exp_si(r.v,r.v,depth);
    arb_div(r.v,r.v,h.v,p);
    arb_div(W.v,W.v,h.v,p);
    arb_sqrt(W.v,W.v,p);
    arb_div(W.v,W.v,u.v,p);
    arb_mul(a.v,x.v,r.v,p);
    arb_mul_2exp_si(a.v,a.v,1);
    arb_add(a.v,a.v,D.v,p);
    arb_mul(a.v,a.v,C.v,p);
    arb_add(a.v,a.v,V.v,p);
    arb_mul(a.v,a.v,W.v,p);
    arb_mul_2exp_si(b.v,x.v,3);
    arb_add_ui(b.v,b.v,1,p);
    arb_mul(b.v,b.v,r.v,p);
    arb_mul(b.v,b.v,C.v,p);
    arb_mul(b.v,b.v,W.v,p);
    // Do not form the cubic coefficient products in a machine word.
    arb_zero(h.v);
    for(u64 k=K;k-->0;) {
        if(k!=K-1) {
            arb_mul(h.v,h.v,z.v,p);
            arb_mul_ui(h.v,h.v,6*k+1,p);
            arb_mul_ui(h.v,h.v,2*k+1,p);
            arb_mul_ui(h.v,h.v,6*k+5,p);
            arb_div_ui(h.v,h.v,72,p);
            for(unsigned u0=0;u0<3;++u0) arb_div_ui(h.v,h.v,k+1,p);
        }
        arb_add(h.v,h.v,a.v,p);
        if(k)arb_addmul_ui(h.v,b.v,k,p);
    }
    arb_add_error_2exp_si(h.v,-static_cast<slong>(P)-90);
    arb_set_ui(t.v,426880);
    arb_div(t.v,t.v,h.v,p);
    arb_mul_2exp_si(t.v,t.v,static_cast<slong>(P));
    return t.nearest();
}
} // namespace delta_landen
