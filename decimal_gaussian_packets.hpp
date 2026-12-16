#pragma once
// Included inside namespace band. All indices are zero-based block indices.
// In each late block the projected parts sum to I + Y + Z. The exact Z
// values leave memory first. Their short estimates only select integer I.
static Fraction ordinary_sum(std::vector<Fraction>& x,std::size_t l,std::size_t h) {
    if(h==l) return {0,1};
    if(h==l+1) return std::move(x[l]);
    std::size_t m=l+(h-l)/2;
    auto a=ordinary_sum(x,l,m),b=ordinary_sum(x,m,h);
    return {a.num*b.den+b.num*a.den,a.den*b.den};
}

static std::vector<Index> local_primes(Index s) {
    std::vector<bool> composite(s+1);
    std::vector<Index> primes;
    // At endpoints divisible by 8 every imaginary-weight denominator
    // divisible by four has weight zero, and all other twos cancel.
    for(Index p=3;p<=s;p+=2) if(!composite[p]) {
        primes.push_back(p);
        if(p<=s/p) for(Index k=p*p;k<=s;k+=2*p) composite[k]=true;
    }
    return primes;
}

static mpz_class shared_measure(const Plan& t,const RadixPower& p,Index g,Index G,
                               Index width,const mpz_class& M,Large& error,Stats& stats) {
    const Index s=t.s;
    const Index blocks=up(7ULL*t.n+2ULL*(g+Large(G)+4),s);
    if(Large(blocks)*s>2000000000ULL) throw std::overflow_error("endpoint limit");
    const Index T=blocks*s,head=2*(t.n-width)/s;
    if(s<=fraction_detail::isqrt(T) || head<2)
        return measure(t,p,g,G,width,M,error,stats);
    const Index span=t.group*s;
    const Index prec=length(T)+4;
    std::vector<mpz_class> approx(blocks);
    const mpz_class unit=mpz_class(1)<<prec;
    mpz_class answer=0;
    error=1;
    stats.blocks+=blocks;
    auto send=[&](std::vector<Fraction>& x,Index lo,Index hi) {
        const auto packet=join(x,0,hi-lo,s,hi<=head);
        const Signed e=Signed(t.n)+2+Signed(g)+Signed(G)-Signed(hi)*Signed(s)/2;
        answer=mod(answer+project(packet,p,t.b,e,M,error),M);
        ++stats.packets;
        stats.maxden=std::max(stats.maxden,static_cast<Index>(mpz_sizeinbase(packet.den.get_mpz_t(),2)));
    };
    using Lists=std::vector<std::vector<Fraction>>;
    Lists outer;
    Index left=0,right=0;
    auto flush=[&]() {
        if(outer.empty()) return;
        std::vector<Fraction> x;
        x.reserve(right-left);
        for(Index j=left;j<right;++j) {
            auto& terms=outer[j-left];
            auto z=ordinary_sum(terms,0,terms.size());
            if(j>=head) approx[j]+=down(z.num<<prec,z.den);
            x.push_back(std::move(z));
        }
        send(x,left,right);
        outer.clear();
    };
    const Index budget=4*t.b;
    grouped(s,0,blocks,span,T,budget,[&](Index j,Fraction v) {
        if(j==blocks) {
            flush();
            ++stats.shared_bands;
            return;
        }
        if(outer.empty() || j>=right) {
            flush();
            const Index a=j<head?0:head;
            left=a+(j-a)/t.group*t.group;
            right=std::min(left+t.group,j<head?head:blocks);
            outer.resize(right-left);
        }
        if(j<left) throw std::logic_error("events out of order");
        outer[j-left].push_back(std::move(v));
    });
    flush();
    const auto small=local_primes(s);
    for(Index j=0;j<blocks;) {
        const bool early=j<head;
        const Index end=std::min(j+t.group,early?head:blocks);
        const Index n=end-j,A=j*s;
        Lists classes(n);
        grouped(s,j,end,s,span,budget,[&](Index k,Fraction v) {
            if(k!=end) classes.at(k-j).push_back(std::move(v));
        });
        std::vector<Fraction> rows;
        if(!early) {
            const Index d=length(A/s)-1,r=4*up(s/2,4*d);
            rows=euler(A,s,n,r,up(r,t.L),stats.rows);
        }
        std::vector<Fraction> x;
        x.reserve(n);
        for(Index k=j;k<end;++k) {
            fraction_detail::Tree tree;
            for(auto q:small) tree.visit(k*s,(k+1)*s,q);
            auto& terms=classes[k-j];
            terms.push_back(tree.finish());
            auto y=ordinary_sum(terms,0,terms.size());
            y.num=mod(y.num,y.den);
            if(!early) {
                const auto& e=rows[k-j];
                mpz_class D=e.den*y.den;
                mpz_class z=(e.num<<(s/2))*y.den-y.num*e.den;
                y.num+=nearest(z*unit-approx[k]*D,D*unit)*y.den;
                ++stats.restored;
            }
            x.push_back(std::move(y));
        }
        send(x,j,end);
        j=end;
    }
    return answer;
}
