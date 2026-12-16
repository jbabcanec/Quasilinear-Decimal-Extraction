// Exact small checks for the small-prime step in dense_angles.md.
// This is a differential test, not a timed implementation of pi extraction.
// The residue tests below keep n <= 65537 and d <= n.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
using U = std::uint64_t;
using I = std::int64_t;
using Words = std::vector<U>;
using Row = std::vector<Words>;
static U power(U a, U b, U d) {
    U r=1;
    for(;b;b>>=1,a=a*a%d) if(b&1) r=r*a%d;
    return r;
}
static U mod(I a, U d) { return (a%I(d)+I(d))%I(d); }
static U inverse(U a,U d) {
    I s=1,t=0,x=a,y=d;
    while(y) {
        const I q=x/y;
        const I z=s-q*t; s=t; t=z;
        const I r=x-q*y; x=y; y=r;
    }
    if(x!=1) throw std::logic_error("nonunit");
    return mod(s,d);
}
static int chi(U x) { return (x&1)?((x&2)?-1:1):0; }

// Input indices run from 1 to n. Encode c+8, leaving room to read a
// misaligned last word. Zero padding contributes zero to the encoded sum.
static Row pack(const std::vector<int>& c) {
    Row a(5,Words(c.size()/64+2));
    for(U k=1;k<c.size();++k)
        for(unsigned b=0;b<5;++b)
            a[b][k/64]|=U(((c[k]+8)>>b)&1)<<(k%64);
    return a;
}
static Row add(const Row& a,const Row& b) {
    Row z(a.size()+1,Words(a[0].size()));
    for(U i=0;i<a[0].size();++i) {
        U carry=0;
        for(U j=0;j<a.size();++j) {
            const U x=a[j][i],y=b[j][i],u=x^y;
            z[j][i]=u^carry;
            carry=(x&y)|(u&carry);
        }
        z.back()[i]=carry;
    }
    return z;
}
static std::vector<I> fold(const Row& a,U l,U h,U step) {
    const U w=step*((64+step-1)/step),stride=(w+63)/64;
    U size=1;
    while(size*w<h-l+1)size*=2;
    std::vector<Row> rows(size, Row(5,Words(stride)));
    for(U i=0;i<size;++i) for(U j=0;j<stride;++j) {
        const U at=l+i*w+64*j;
        if(at>h || 64*j>=w) continue;
        const U valid=std::min({U(64),h-at+1,w-64*j});
        for(U b=0;b<5;++b) {
            U v=a[b][at/64]>>(at%64);
            if(at%64)v|=a[b][at/64+1]<<(64-at%64);
            rows[i][b][j]=v&(~U(0)>>(64-valid));
        }
    }
    for(U k=size;k>1;k/=2) {
        for(U i=0;i<k/2;++i) rows[i]=add(rows[2*i],rows[2*i+1]);
        rows.resize(k/2);
    }
    // Class a corresponds to k = l+a (mod step).
    std::vector<I> result(step);
    for(U j=0;j<w && j<=h-l;++j) {
        I v=0;
        for(U b=0;b<rows[0].size();++b)
            v+=I((rows[0][b][j/64]>>(j%64))&1)<<b;
        result[j%step]+=v-8*I(1+(h-l-j)/w);
    }
    return result;
}
static U slow(const std::vector<int>& c,U n,U p,U d) {
    I t=0;
    for(U k=1;k*d<=n;++k) for(U j=1;k*j*d<=n;j+=2) {
        if(j%p==0)continue;
        const U a=power(10,n-k*j*d,d)*inverse(j,d)%d;
        t+=I(4*c[k]*chi(d*j))*I(a);
    }
    return mod(t,d);
}
static U grouped(const std::vector<int>& c,const Row& a,U n,U p,U e,U d) {
    U total=0;
    auto push=[&](I coeff,U k,U j,U copies) {
        if(j%p==0 || !(j&1))return;
        const U inv=power(j,d-d/p-1,d);
        const U x=power(10,n-k*d*j,d)*inv%d;
        total=(total+mod(4*coeff*chi(d)*chi(j),d)*x%d*copies)%d;
    };
    if(p==5) {
        for(U r=0;r<e && r<n;++r) if((n-r)%d==0) {
            const U u=(n-r)/d;
            for(U a=1;a*a<=u;++a) if(u%a==0) {
                push(c[a],a,u/a,1);
                if(a*a!=u)push(c[u/a],u/a,a,1);
            }
        }
        return total;
    }
    const U t=n/d,period=4*d*(p-1);
    for(U l=1,h;l<=t;l=h+1) {
        const U J=t/l;
        h=t/J;
        auto v=fold(a,l,h,p-1);
        std::vector<I> check(p-1);
        for(U k=l;k<=h;++k)check[(k-l)%(p-1)]+=c[k];
        if(v!=check)throw std::logic_error("progression sums");
        for(U i=0;i<p-1 && l+i<=h;++i) if(v[i])
            for(U j=1;j<=std::min(J,period);j+=2)
                push(v[i],l+i,j,1+(J-j)/period);
    }
    return total;
}
#include <gmpxx.h>
#include <mpfr.h>
static mpz_class ten(unsigned k) {
    mpz_class r;
    mpz_ui_pow_ui(r.get_mpz_t(),10,k);
    return r;
}
// Deliberately slow reference selector. Only the exact ratio is needed,
// but this test constructs the entire Gaussian integer to check the split.
static std::vector<int> select_angles(unsigned h) {
    if(h<=3) {
        std::vector<int> v={0,8,-1,-2};
        v.resize(h+1); return v;
    }
    unsigned m=(h+2)/3+1;
    auto c=select_angles(m);
    mpz_class x=1,y=1;
    for(unsigned k=1;k<=m;++k) {
        auto a=ten(k);
        int s=c[k]>0?1:-1;
        for(int j=0;j<std::abs(c[k]);++j) {
            mpz_class t=x*a+s*y;
            y=y*a-s*x;
            x.swap(t);
        }
    }
    if(x<=0 || abs(y)*ten(m)*1000>551*x)throw std::logic_error("angle bound");
    mpz_class v=(abs(y)*ten(h)*2+x)/(2*x);
    if(y<0)v=-v;
    c.resize(h+1);
    for(unsigned k=h;k>m+1;--k) {
        c[k]=int(mpz_fdiv_ui(v.get_mpz_t(),10));
        if(c[k]>5)c[k]-=10;
        v=(v-c[k])/10;
    }
    if(abs(v)>8)throw std::logic_error("first digit too large");
    c[m+1]=int(v.get_si());
    return c;
}
static void check_window(unsigned n) {
    // One-based position n+1. The engine receives only n.
    const unsigned h=n+24;
    auto c=select_angles(h);
    const auto a=pack(c);
    mpq_class q=0;
    for(unsigned p=3;p<=n;p+=2) {
        bool prime=true;
        for(unsigned t=3;t*t<=p;t+=2) if(!(p%t)){prime=false;break;}
        if(!prime)continue;
        for(unsigned e=1,d=p;d<=n;++e,d*=p) {
            const auto u=grouped(c,a,n,p,e,d);
            mpq_class part(static_cast<unsigned long>(u),d);
            part.canonicalize(); q+=part;
        }
    }
    for(unsigned k=1;k<=h;++k)
        for(unsigned j=1;k*j<=h;j+=2) if(k*j>n) {
            mpq_class part(mpz_class(4*c[k]*chi(j)),ten(k*j-n)*j);
            part.canonicalize(); q+=part;
        }
    mpz_class base=ten(12),window;
    q*=base;
    mpz_fdiv_q(window.get_mpz_t(),q.get_num_mpz_t(),q.get_den_mpz_t());
    const mpq_class f=q-window;
    if(f*ten(10)<=1 || (1-f)*ten(10)<=1)throw std::logic_error("uncertain decimal cell");
    mpz_mod(window.get_mpz_t(),window.get_mpz_t(),base.get_mpz_t());

    // Independent reference only, after extracting the window. Require
    // directed lower and upper bounds to agree on the full reference floor.
    mpfr_t ref;
    mpfr_init2(ref,4*h+128);
    mpz_class expected,lo,scale=ten(n+12);
    for(auto rnd:{MPFR_RNDD,MPFR_RNDU}) {
        mpfr_const_pi(ref,rnd);
        mpfr_mul_z(ref,ref,scale.get_mpz_t(),rnd);
        mpfr_get_z(expected.get_mpz_t(),ref,MPFR_RNDD);
        if(rnd==MPFR_RNDD)lo=expected;
        else if(lo!=expected)throw std::logic_error("uncertain MPFR reference");
    }
    mpfr_clear(ref);
    if(window!=expected%base)throw std::logic_error("window mismatch");
}
int main() {
    std::mt19937 gen(163);
    U tests=0,nonunits=0;
    for(U n : {3,7,25,47,63,64,65,127,128,129,255,256,997,4096,6253,16391,65537})
    for(int type=0;type<4;++type) {
        std::vector<int> c(n+1);
        for(U k=1;k<=n;++k)c[k]=type==0?-8:type==1?8:type==2?int(k%17)-8:int(gen()%17)-8;
        auto a=pack(c);
        for(U p : {3,5,7,11,17,31,67,127,257}) {
            for(U d=p,e=1;d<=n;d*=p,++e) {
                auto x=grouped(c,a,n,p,e,d),y=slow(c,n,p,d);
                if(x!=y) {
                    std::cerr<<"Mismatch n="<<n<<" p="<<p<<" d="<<d<<" "<<x<<" "<<y<<"\n";
                    return 1;
                }
                ++tests;
                nonunits+=p==5;
            }
        }
    }
    std::cout<<"PASS "<<tests<<" prime-power sums including "<<nonunits<<" powers of five\n";
    for(unsigned n=0;n<128;++n)check_window(n);
    for(unsigned n:{161,192,255,256,257,512,777,1000})check_window(n);
    std::cout<<"PASS 136 twelve-digit windows against directed MPFR bounds\n";
}

