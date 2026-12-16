#pragma once
// Included inside namespace atom, after the factorial-prefix routines.
// Return a sum of prime fractions congruent to (D+1)^(r-1) H_r(A)
// modulo the integers. Keep the correction for each start independent.
namespace correction_detail {
static inline u64 sub(u64 x,u64 y,u64 m) {
    return x>=y ? x-y : x+m-y;
}
static inline u64 plus(u64 x,u64 y,u64 m) {
    const u64 z=x+y;
    return z>=m ? z-m : z;
}
// Multiply a binomial coefficient represented by its p-free part and
// valuation. Keep the unit even while the coefficient is zero modulo m.
static inline void update(u64& unit,u64& valuation,u64 x,u64 y,u64 p,
                          const WordModulus& M) {
    while(x%p==0) {x/=p; ++valuation;}
    while(y%p==0) {y/=p; --valuation;}
    unit=M.multiply(M.multiply(unit,x%M.modulus),invmod(y,M.modulus));
}
static inline void add(u64& sum,u64 A,u64 ak,u64 e,u64 p,const WordModulus& M) {
    if(!ak || !e) return;
    u64 d=A+ak,pv=p;
    d/=p;
    while(d%p==0) {d/=p;pv*=p;}
    const u64 m=M.modulus;
    u64 z=M.multiply(ak%m,e);
    z=M.multiply(z,invmod(d,m));
    if(pv!=m) z=M.multiply(z,m/pv);
    sum=sub(sum,z,m);
}

// One bucket per requested low digit. Each polynomial is evaluated once
// even when several starts have that digit.
static void small_rows(const std::vector<u64>& starts,const std::vector<u64>& low,
                       u64 a,u64 D,u64 r,u64 U,u64 p,std::vector<u64>& sums) {
    u64 E=1,m=p;
    while(m*p<=U) {m*=p;++E;}
    const WordModulus M(m);
    const u64 count=starts.size(),d=D%m;
    std::vector<u64> powers(E+1),head(p,count),next(count),wanted;
    powers[0]=1;
    for(u64 i=1;i<E;++i) powers[i]=powers[i-1]*p;
    for(u64 j=0;j<count;++j) {
        const u64 b=low[j];
        if(head[b]==count)wanted.push_back(b);
        next[j]=head[b];head[b]=j;
    }
    auto emit=[&](u64 k,u64 b,u64 e) {
        for(u64 j=head[b];j<count;j=next[j])
            add(sums[j],starts[j],a*k,e,p,M);
    };
    u64 unit=1,val=0;
    if(p==5) {
        // D cannot be inverted here. Start at e_(r-1) and run backwards.
        u64 e=(r&1) ? 1 : m-1;
        for(u64 k=r-1;k;k--) {
            emit(k,k%5,e);
            if(k==1)break;
            update(unit,val,k+1,r-k,5,M);
            const u64 choose=M.multiply(unit,powers[std::min(val,E)]);
            e=sub((k&1) ? choose : sub(0,choose,m),M.multiply(d,e),m);
        }
        return;
    }

    // Work modulo (p^E,X^E). Evaluation at X=hp kills omitted powers.
    std::vector<u64> v(E),star(E),table(p*E);
    v[0]=star[0]=table[0]=1;
    auto linear=[&](std::vector<u64>& z,u64 c,u64 slope) {
        for(u64 j=E;j-->0;) {
            u64 w=M.multiply(c,z[j]);
            if(j)w=plus(w,M.multiply(slope,z[j-1]),m);
            z[j]=w;
        }
    };
    auto divide=[&](std::vector<u64>& z,u64 inv) {
        u64 prev=0;
        for(auto& t:z) {prev=M.multiply(sub(t,prev,m),inv);t=prev;}
    };
    auto eval=[&](const u64* z,u64 x) {
        u64 w=0;
        for(u64 j=E;j-->0;) w=plus(M.multiply(w,x),z[j],m);
        return w;
    };
    const u64 q=r/p,r0=r%p;
    for(u64 i=1;i<=p;++i) {
        const u64 c=M.multiply(d,(r+1-i)%m);
        if(i<p) {
            const u64 inv=invmod(i,m);
            linear(v,c,m-d);
            divide(v,inv);
            for(u64 j=0;j<E;++j)
                table[i*E+j]=plus(table[(i-1)*E+j],v[j],m);
            divide(star,inv);
        }
        if(i==r0+1) linear(star,d,0);
        else linear(star,c,m-d);
    }
    const u64 cr=M.power(D+1,r),invD=invmod(d,m),step=M.power(m-invD,p);
    std::vector<u64> inverse(p);
    for(u64 b:wanted) inverse[b]=M.multiply(invD,M.power(m-invD,b));
    u64 prefix=0;
    for(u64 h=0;h<=q;++h) {
        const u64 x=h*p,xm=x%m,w=M.multiply(unit,powers[std::min(val,E)]);
        for(u64 b:wanted) {
            if(x+b>=r)continue;
            const u64 P=plus(prefix,M.multiply(w,eval(table.data()+b*E,xm)),m);
            emit(x+b,b,M.multiply(sub(cr,P,m),inverse[b]));
            inverse[b]=M.multiply(inverse[b],step);
        }
        if(h==q) break;
        prefix=plus(prefix,M.multiply(w,eval(table.data()+(p-1)*E,xm)),m);
        unit=M.multiply(unit,eval(star.data(),xm));
        update(unit,val,q-h,h+1,p,M);
    }
}
} // namespace correction_detail

static std::vector<Rational> corrections(const std::vector<u64>& starts,u64 a,u64 D,
                                         u64 r,u64 U,const std::vector<u64>& primes) {
    using namespace correction_detail;
    if(starts.empty()) return {};
    if(!r || U>UINT32_MAX || (D!=25 && D!=640000 && D!=25000000))
        throw std::invalid_argument("unsupported Euler correction parameters");
    const u64 C=D+1;
    std::vector<std::vector<Rational>> parts(starts.size());
    auto append=[&](u64 row,u64 c,u64 m) {
        if(c)parts[row].push_back({integer(c),integer(m)});
    };
    struct Job {u64 row,b,k,m;};
    struct Hit {std::uint32_t row,base,special;};
    std::vector<Job> jobs;
    std::vector<Hit> hits;
    std::vector<FactorialRequest> requests;
    std::vector<u64> low(starts.size());
    auto request=[&](u64 k,u64 p,u64 m) {
        if(requests.size()>=UINT32_MAX)throw std::overflow_error("too many Euler requests");
        requests.push_back({k,p,m,0});
        return static_cast<std::uint32_t>(requests.size()-1);
    };
    for(u64 p:primes) {
        if(p>U)break;
        if(p==2)continue;
        const u64 inv=invmod(a,p);
        for(u64 j=0;j<starts.size();++j)
            low[j]=sub(0,starts[j]*inv%p,p);
        if(p*p<=r || p==5) {
            std::vector<u64> sums(starts.size());
            small_rows(starts,low,a,D,r,U,p,sums);
            u64 m=p;
            while(m*p<=U)m*=p;
            for(u64 j=0;j<starts.size();++j)append(j,sums[j],m);
            continue;
        }
        // Above sqrt(r), at most one hit in a row needs more than one
        // p-adic digit. Share equal prefix requests between rows.
        jobs.clear();
        const u64 pp=p*p,inv2=pp<=U ? invmod(a,pp) : 0;
        for(u64 j=0;j<starts.size();++j) {
            const u64 b=low[j];
            if(b>=r)continue;
            u64 k=r,m=p;
            if(pp<=U) {
                k=sub(0,starts[j]*inv2%pp,pp);
                if(k<r) {
                    u64 t=(starts[j]+a*k)/p;
                    while(t%p==0) {m*=p;t/=p;}
                }
            }
            jobs.push_back({j,b,k,m});
        }
        std::sort(jobs.begin(),jobs.end(),[](const Job& x,const Job& y) {
            if(x.b!=y.b)return x.b<y.b;
            if(x.k!=y.k)return x.k<y.k;
            return x.m<y.m;
        });
        std::uint32_t base=0,special=0;
        for(std::size_t i=0;i<jobs.size();++i) {
            const auto& v=jobs[i];
            if(!i || jobs[i-1].b!=v.b)base=request(v.b,p,p);
            if(v.m==p)special=base;
            else if(!i || jobs[i-1].m!=v.m || jobs[i-1].k!=v.k)
                special=request(v.k,p,v.m);
            hits.push_back({static_cast<std::uint32_t>(v.row),base,special});
        }
    }
    if(!requests.empty())factorial_prefixes(r,static_cast<std::int64_t>(D),requests);
    for(const auto& hit:hits) {
        const auto& base=requests[hit.base];
        const auto& special=requests[hit.special];
        const u64 p=base.p,b=base.k,m=special.m,q=r/p;
        const WordModulus P(p),M(m);
        const u64 cr=P.power(C,r),high=q ? P.power(C,r%p) : cr;
        const u64 step=invmod(p-D%p,p);
        u64 inverse=P.multiply(p-step,P.power(step,b)),before=0,w=1,c=0;
        for(u64 h=0,k=b;k<r;k+=p,++h) {
            u64 e;
            if(m!=p && k==special.k) {
                const u64 t=M.multiply(D%m,M.power(m-D%m,k));
                e=M.multiply(sub(M.power(C,r),special.answer,m),invmod(t,m));
            } else {
                const u64 prefix=plus(P.multiply(high,before),P.multiply(w,base.answer),p);
                e=P.multiply(sub(cr,prefix,p),inverse);
            }
            add(c,starts[hit.row],a*k,e,p,M);
            if(k+p>=r)break;
            before=plus(before,w,p);
            w=P.multiply(P.multiply(w,D%p),P.multiply(q-h,invmod(h+1,p)));
            inverse=P.multiply(inverse,step);
        }
        append(hit.row,c,m);
    }
    std::vector<Rational> result;
    result.reserve(starts.size());
    for(auto& row:parts)result.push_back(rational_tree(std::move(row)));
    return result;
}
