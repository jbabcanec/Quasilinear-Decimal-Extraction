#pragma once
// Included in namespace halves, after decimal_halves_factors.hpp.
// The same two one-unit certificates apply. All changes to the rounding
// points are exact identities, including when the series tail is negative.
namespace cpu_factors {

// flint_set_num_workers is local to the calling thread. Limit each side
// of an overlap independently and restore the caller's previous budget.
struct WorkerLimit {
    int before;
    explicit WorkerLimit(unsigned total):before(flint_set_num_workers(total-1)) {}
    ~WorkerLimit(){flint_reset_num_workers(before);}
    WorkerLimit(const WorkerLimit&)=delete;
};
struct Cleanup {
    ~Cleanup(){flint_cleanup();}
};

// If |v-2^k| < 2^k and v>0, form 2^k-v without allocating 2^k.
static void subtract_from_power(mpz_class& v,u64 k) {
    const auto pos=bitcount(k);
    if(mpz_tstbit(v.get_mpz_t(),pos)) {
        mpz_clrbit(v.get_mpz_t(),pos);
        mpz_neg(v.get_mpz_t(),v.get_mpz_t());
    } else {
        mpz_neg(v.get_mpz_t(),v.get_mpz_t());
        mpz_fdiv_r_2exp(v.get_mpz_t(),v.get_mpz_t(),pos);
    }
}

// Keep the old cubic Newton precision schedule and signed floors.
static mpz_class reciprocal(const mpz_class& t,u64 b,u64 p) {
    if(p<=16384) return reciprocal_lift(t,b,p);
    const u64 m=(p+2)/3+16,L=p+16,g=12;
    auto r=reciprocal(t,b,m);
    auto e=big_product(r,t>>bitcount(b-L));
    subtract_from_power(e,L+m);
    e>>=bitcount(L-2*m-g);
    auto v=big_product(r,e);
    const u64 len=bits(v),cut=len>m+24?len-m-24:0;
    e>>=bitcount(m);
    auto w=big_product(v>>bitcount(cut),e);
    mpz_class().swap(e);
    w>>=bitcount(6*m+g-p-cut);
    v>>=bitcount(4*m-p);
    v+=w;
    root_round_shift(v,g);
    r<<=bitcount(p-m);
    r+=v;
    return r;
}

// Return the same v as paired_quotient, moving the scalar C onto the
// shorter factor. This work has no dependency on the reciprocal.
static mpz_class right_part(paired_tree::Halves& z,u64 m,u64 d) {
    const u64 l=z.length,shift=2*d+3*__builtin_popcountll(l);
    const u64 len=bits(z.right),drop=std::min(shift,len>m+24?len-m-24:0);
    z.right>>=bitcount(drop);
    z.weight*=426880UL;
    auto v=big_product(z.right,z.weight);
    mpz_class().swap(z.weight);
    mpz_class().swap(z.right);
    v>>=bitcount(shift-drop);
    auto f=power(3,2*edge_split::ternary_sum(l)-edge_split::ternary_sum(2*l));
    mpz_fdiv_q(v.get_mpz_t(),v.get_mpz_t(),f.get_mpz_t());
    return v;
}

// 2^m C Q has at least b+2 trailing zeroes. Since x differs from
// 2^m C Q/T by <2, the residual is strictly inside (-2^(b+1),2^(b+1)).
// Its exact value is therefore the centered residue of -x*T modulo
// 2^(b+2). In particular Q need never be shifted left or read again.
static mpz_class residual(mpz_class v,u64 b,u64 d) {
    const bool positive=mpz_tstbit(v.get_mpz_t(),bitcount(b+1));
    if(positive) {
        mpz_neg(v.get_mpz_t(),v.get_mpz_t());
        mpz_fdiv_r_2exp(v.get_mpz_t(),v.get_mpz_t(),bitcount(b+2));
    } else {
        mpz_fdiv_r_2exp(v.get_mpz_t(),v.get_mpz_t(),bitcount(b+1));
        mpz_neg(v.get_mpz_t(),v.get_mpz_t());
    }
    v>>=bitcount(d);
    return v;
}
} // namespace cpu_factors
