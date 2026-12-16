#pragma once
// Shared split for decimal_extract_cyclotomic_split.cpp.
// Each node stores three numerator streams over a common odd denominator.
// For the exact interval invariant see validation/cyclotomic_split_2026-12-14.md.
struct Core {
    // A half-open interval [l,h). The odd denominators are m on odd
    // indices and m/2 on m=2 mod 4 up to M11.
    struct Node { Z d=1,f=0,g=0,t=0; };
    Index n, M5, M11, M3, end;
    std::vector<Index> primes;
    static constexpr Index block=128;
    Core(Index nn,Index a,Index b,Index c):n(nn),M5(a),M11(b),M3(c),end(a+1) {
        if(!(n<M11 && M11>=2 && M11<=M3 && M3<=M5 && M5<(1UL<<30)))throw std::logic_error("cutoff order");
        const Index width=M5-n;
        std::vector<bool> sieve(width+1,true);
        for(Index p=3;p<=width;p+=2)if(sieve[p]) {
            primes.push_back(p);
            if(p<=width/p)for(Index i=p*p;i<=width;i+=2*p)sieve[i]=false;
        }
    }
    static Index ceil2(Index a){return (a+1)/2;}
    static Index odd_below(Index t,Index q){return ((t-1)/q+1)/2;}
    Index count(Index l,Index h,Index q)const{
        Index c=odd_below(h,q)-odd_below(l,q);
        if(l<=M11)c+=odd_below(ceil2(std::min(h,M11+1)),q)-odd_below(ceil2(l),q);
        return c;
    }
    static Z balanced(std::vector<Z>& v){
        if(v.empty())return 1;
        for(std::size_t s=1;s<v.size();s*=2)for(std::size_t j=0;j+s<v.size();j+=2*s)v[j]*=v[j+s];
        return std::move(v[0]);
    }
    // For a raw block (j==l) strip every occurrence of each odd prime
    // power beyond its first. When merging normalized children remove one
    // copy of each power shared between both. Two hits imply q<h-l.
    Z factor(Index l,Index j,Index h)const{
        const Index common=std::min(j-l,h-j)/2;
        std::vector<Z> v;Z z=1;
        for(Index p:primes){
            if(p>=h-l)break;
            Index e=0;
            for(Word q=p;q<h-l;q*=p){
                if(j==l){
                    Index x=count(l,h,static_cast<Index>(q));
                    if(x)e+=x-1;
                }else if(q<=common || (count(l,j,static_cast<Index>(q)) &&
                                       count(j,h,static_cast<Index>(q))))++e;
            }
            while(e){z*=p;--e;}
            if(mpz_size(z.get_mpz_t())>=6){v.push_back(std::move(z));z=1;}
        }
        if(z!=1)v.push_back(std::move(z));
        return balanced(v);
    }
    static void strip(Z& z,const Z& d){
        if(d==1)return;
#ifdef CHECK_CORE
        if(!mpz_divisible_p(z.get_mpz_t(),d.get_mpz_t()))throw std::logic_error("cancellation");
#endif
        mpz_divexact(z.get_mpz_t(),z.get_mpz_t(),d.get_mpz_t());
    }
    using S=__int128;
    static Z signed_integer(S x) {
        if(!x) return 0;
        const auto a=x<0?-x:x;
        Z z;
        mpz_import(z.get_mpz_t(),1,1,sizeof(a),0,0,&a);
        if(x<0)mpz_neg(z.get_mpz_t(),z.get_mpz_t());
        return z;
    }
    // At most six denominators in eight indices; each weight is at most
    // 2*10^7. With h<=10^6, 6*2*10^7*(10^6)^5<2^127.
    // Larger indices use four slots, at most three denominators below
    // 2^30 and weights <= 2*10^3, which also fit signed 128 bits.
    Node tiny(Index l,Index h)const {
        S D=1,f=0,g=0,t=0;
        int three=1;
        for(Index m=l;m<h;++m) {
            if(m!=l){
                f*=5;
                if(m<=M11)g*=((m&1)?10:5);
                if(m<=M3)t*=10;
                if(m&1)three*=3;
            }
            if((m&1)==0 && (m>M11 || m%4==0)) continue;
            const Index d=(m&1)?m:m/2;
            f*=d;g*=d;t*=d;
            if(m&1){
                f+=m%4==1?D:-D;
                if(m<=M3&&m%3)t+=m%3==1?D*three:-D*three;
            }
            if(m<=M11)g+=D*((m&1)?2:1)*phase[m%8];
            D*=d;
        }
        return {signed_integer(D),signed_integer(f),signed_integer(g),signed_integer(t)};
    }
    // At most one final short block. Its left edge is aligned to block.
    // The same cancellation must run even if its entire length fits tiny().
    void normalize(Node& z,Index l,Index h)const {
        if(h-l==block || (h-l<block && h==end && (l-n-1)%block==0)){
            const Z k=factor(l,l,h);
            strip(z.d,k);strip(z.f,k);strip(z.g,k);strip(z.t,k);
        }
    }
    Node split(Index l,Index h)const{
        const Index w=h-l;
        if(w<=4 || (w<=8 && h<=1000000)){
            auto v=tiny(l,h);
            normalize(v,l,h);
            return v;
        }
        // Largest power of two strictly below w.
        Index step=1;
        while(step*2<w)step*=2;
        const Index j=l+step;
        auto u=split(l,j),v=split(j,h);
        Node t;
        if(w>block){
            const Z k=factor(l,j,h);
            strip(v.d,k);
            t.d=u.d*v.d;
            strip(u.d,k);
        } else t.d=u.d*v.d;
        const Z& a=u.d;
        const Z& b=v.d;
        const Z scaled=b*power(5,h-j);
        t.f=u.f*scaled+v.f*a;
        if(l<=M11) {
            const Index left=std::min(j-1,M11),right=std::min(h-1,M11);
            if(h-1<=M11)t.g=u.g*scaled;
            else t.g=u.g*b*power(5,right-left);
            t.g<<=ceil2(right)-ceil2(left);
            t.g+=v.g*a;
        }
        if(l<=M3) {
            const Index size=std::min(h-1,M3)-std::min(j-1,M3);
            if(h-1<=M3)t.t=u.t*scaled;
            else t.t=u.t*b*power(5,size);
            t.t<<=size;
            if(v.t!=0)t.t+=v.t*a*power(3,ceil2(j)-ceil2(l));
        }
        normalize(t,l,h);
        return t;
    }
    Z evaluate(Index guard)const{
        auto v=split(n+1,end);
        // Common denominator L * 2^(M3-n) * 5^(M5-n).
        Z numer=v.f<<(M3+1);
        numer+=(v.g*power(5,M5-M11))<<(M3-M11+M11/2-1);
        numer+=v.t*power(3,ceil2(n+1))*power(5,M5-M3);
        Z den=(v.d*power(5,M5-n))<<(M3-n);
        numer<<=2;
        mpz_fdiv_r(numer.get_mpz_t(),numer.get_mpz_t(),den.get_mpz_t());
        numer<<=guard;
        mpz_fdiv_q(numer.get_mpz_t(),numer.get_mpz_t(),den.get_mpz_t());
        return numer;
    }
};
