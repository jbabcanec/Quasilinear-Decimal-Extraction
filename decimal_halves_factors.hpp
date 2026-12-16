#pragma once
// Included inside namespace halves, after the arithmetic and split helpers.
struct Ball {
    arb_t v;
    Ball(){arb_init(v);}
    ~Ball(){arb_clear(v);}
    Ball(const Ball&)=delete;
    Ball& operator=(const Ball&)=delete;
    mpz_class nearest() const {
        // A midpoint rounded to nearest differs by at most 1 from the
        // exact target, including Arb's rigorous arithmetic enclosure.
        if(!arb_is_finite(v) || mag_cmp_2exp_si(arb_radref(v),-1)>0)
            throw std::runtime_error("auxiliary factor precision insufficient");
        fmpz_t f;
        fmpz_init(f);
        arf_get_fmpz(f,arb_midref(v),ARF_RND_NEAR);
        mpz_class result;
        fmpz_get_mpz(result.get_mpz_t(),f);
        fmpz_clear(f);
        return result;
    }
};
struct View {
    fmpz_t f;
    explicit View(const mpz_class& x){fmpz_init_set_readonly(f,x.get_mpz_t());}
    ~View(){fmpz_clear_readonly(f);}
    View(const View&)=delete;
    View& operator=(const View&)=delete;
};

static mpz_class shifted_root(u64 n,u64 P,u64 G) {
    Ball r;
    const auto fives=power(5,n);
    const View v(fives);
    arb_sqrt_ui(r.v,10005,P+16);
    arb_mul_fmpz(r.v,r.v,v.f,P+16);
    arb_mul_2exp_si(r.v,r.v,n+G);
    return r.nearest();
}

// Cubic inverse-square-root lift. Only the small seed uses Arb.
// For signed values GMP's arithmetic right shift is floor division, and
// bit (k-1) gives the increment needed for nearest, including negatives.
static void root_round_shift(mpz_class& x,u64 k) {
    const bool up=mpz_tstbit(x.get_mpz_t(),bitcount(k-1));
    x>>=bitcount(k);
    if(up)++x;
}
static mpz_class root_residual(const mpz_class& r,u64 m) {
    auto e=big_product(r,r);
    e*=10005UL;
    mpz_neg(e.get_mpz_t(),e.get_mpz_t());
    e+=mpz_class(1)<<bitcount(2*m);
    return e;
}
static mpz_class root_reciprocal(u64 N) {
    if(N<=4096) {
        Ball approx;
        arb_rsqrt_ui(approx.v,10005,N+16);
        arb_mul_2exp_si(approx.v,approx.v,N);
        return approx.nearest();
    }
    const u64 m=(N+2)/3+16;
    auto r=root_reciprocal(m);
    const auto e=root_residual(r,m);
    auto v=big_product(r,e);
    const u64 len=bits(v),drop=len>m+24 ? len-m-24 : 0;
    const mpz_class hi=v>>bitcount(drop);
    auto w=big_product(hi,e);
    w*=3;
    // Keep eight extra bits while adding the two signed corrections.
    w>>=bitcount(5*m+3-N-drop-8);
    v>>=bitcount(3*m+1-N-8);
    v+=w;
    root_round_shift(v,8);
    r<<=bitcount(N-m);
    r+=v;
    return r;
}
static mpz_class cubic_root_shift(u64 n,u64 P,u64 G) {
    const u64 m=(P+2)/3+32;
    if(m<n+G+8) return shifted_root(n,P,G);
    const auto r=root_reciprocal(m);
    const auto e=root_residual(r,m);
    auto a=big_product(power(5,n),r);
    a*=10005UL;
    // A/2^s times (1+delta/2+3 delta^2/8), delta=e/2^(2m).
    const u64 len=bits(a),drop=len>2*m+24 ? len-2*m-24 : 0;
    if(drop>=2*m+1)throw std::logic_error("unexpected cubic root scale");
    const mpz_class hi=a>>bitcount(drop);
    auto v=big_product(hi,e);
    const u64 shift=2*m+1-drop;
    a+=v>>bitcount(shift);
    const u64 vlen=bits(v),drop2=vlen>m+24 ? vlen-m-24 : 0;
    if(drop2>=shift+2*m+2)throw std::logic_error("unexpected cubic correction scale");
    v>>=bitcount(drop2);
    v=big_product(v,e);
    v*=3;
    a+=v>>bitcount(shift+2*m+2-drop2);
    root_round_shift(a,m-n-G);
    return a;
}

// Return 2^(b+p)/t within one unit. The first call must have b>=p+16.
// Use two terms of the geometric correction 1+epsilon+epsilon^2.
static mpz_class reciprocal_lift(const mpz_class& t,u64 b,u64 p) {
    if(p<=16384) {
        Ball den,inv;
        const View f(t);
        arb_set_round_fmpz(den.v,f.f,p+16);
        arb_ui_div(inv.v,1,den.v,p+16);
        arb_mul_2exp_si(inv.v,inv.v,b+p);
        return inv.nearest();
    }
    const u64 m=(p+2)/3+16,L=p+16;
    auto r=reciprocal_lift(t,b,m);
    mpz_class hi=t>>bitcount(b-L);
    auto e=big_product(r,hi);
    mpz_neg(e.get_mpz_t(),e.get_mpz_t());
    // hi is no longer needed, reuse it for the power of two.
    mpz_set_ui(hi.get_mpz_t(),0);
    mpz_setbit(hi.get_mpz_t(),bitcount(L+m));
    e+=hi;
    constexpr unsigned g=12;
    const u64 d=L-2*m-g;
    e>>=bitcount(d);
    auto v=big_product(r,e);
    const u64 cut=bits(v)>m+24?bits(v)-m-24:0;
    mpz_class a=v>>bitcount(cut);
    auto w=big_product(a,e>>bitcount(m));
    w>>=bitcount(6*m+g-p-cut);
    v>>=bitcount(4*m-p);
    v+=w;
    root_round_shift(v,g);
    r<<=bitcount(p-m);
    r+=v;
    return r;
}

static mpz_class inverse_sum(PQT z,u64 P) {
    // S_K = T/Q. Only the factor 426880/S_K is evaluated here.
    z.q*=426880UL;
    const View a(z.q),b(z.t);
    Ball v;
    arb_fmpz_div_fmpz(v.v,a.f,b.f,P+16);
    arb_mul_2exp_si(v.v,v.v,P);
    return v.nearest();
}


// T/Q is the left sum including the intercept. The full sum is
// T/Q + right*weight/(f Q^2), f=2^(3 s2(l)) 3^(2 s3(l)-s3(2l)).
// Compute 426880 Q/T - 426880 right*weight/(f T^2) with one rounding.
static mpz_class paired_quotient(paired_tree::Halves z,u64 P) {
    constexpr unsigned long C=426880;
    const u64 m=(P+1)/2+24;
    const u64 b=bits(z.T);
    if(b<m+16)throw std::logic_error("too little paired precision");
    const u64 d=b-m-8;
    const u64 l=z.length;
    const auto r=reciprocal_lift(z.T,b,m);
    z.Q*=C;
    mpz_class a=z.Q>>bitcount(d);
    auto x=big_product(a,r);
    x>>=bitcount(m+8);
    z.Q<<=bitcount(m);
    z.Q-=big_product(x,z.T);
    z.Q>>=bitcount(d);

    // Fold the right series correction into the reciprocal update.
    const u64 shift=2*d+3*__builtin_popcountll(l);
    const u64 drop=std::min(shift,bits(z.right)>m+24?bits(z.right)-m-24:0);
    z.right>>=bitcount(drop);
    z.right=big_product(z.right,z.weight);
    z.right*=C;
    z.right>>=bitcount(shift-drop);
    auto f=power(3,2*edge_split::ternary_sum(l)-edge_split::ternary_sum(2*l));
    mpz_fdiv_q(z.right.get_mpz_t(),z.right.get_mpz_t(),f.get_mpz_t());
    auto v=big_product(z.right,r);
    z.Q-=v>>bitcount(m+8);
    auto u=big_product(z.Q,r);
    u+=mpz_class(1)<<bitcount(3*m+7-P);
    u>>=bitcount(3*m+8-P);
    x<<=bitcount(P-m);
    x+=u;
    return x;
}
