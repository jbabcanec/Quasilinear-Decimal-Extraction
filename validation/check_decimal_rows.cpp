// Exact spot checks for decimal_rows.md. No evaluation of pi or logs.
// g++ -std=c++17 -O2 validation/check_decimal_rows.cpp -lgmpxx -lgmp
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using Z = mpz_class;
constexpr int limit=1024;
static void check(bool condition,const char* message) {
    if(!condition) throw std::logic_error(message);
}
static int phi(int n) {
    int v=n;
    for(int p=2;p<=n/p;++p) if(n%p==0) {
        v-=v/p;
        do n/=p; while(n%p==0);
    }
    return n==1?v:v-v/n;
}
static int mobius(int n) {
    int v=1;
    for(int p=2;p<=n/p;++p) if(n%p==0) {
        v=-v;
        n/=p;
        if(n%p==0)return 0;
    }
    return n==1?v:-v;
}
static Z good_part(Z v,int t) {
    for(;;) {
        const auto g=mpz_gcd_ui(nullptr,v.get_mpz_t(),t);
        if(g==1)return v;
        v/=g;
    }
}
// When 40 divides s, sqrt(10) belongs to Q(zeta_s). Use Newton sums
// and exact Ramanujan traces to test both signs, even when the rational
// prime factors of the two norms differ.
static bool branches(int t,const Z& cyclo) {
    const int s=2*t,n=phi(s);
    std::vector<int> c(s);
    for(int j=0;j<s;++j) {
        const int q=s/std::gcd(s,j);
        c[j]=mobius(q)*(n/phi(q));
    }
    std::vector<Z> trace(n+1),poly(n+1);
    Z scale=1;
    poly[0]=1;
    for(int j=1;j<=n;++j) {
        if(j%2==0) {
            scale*=10;
            trace[j]=scale*c[j%s];
        } else {
            // sqrt(10)=(z^(s/8)+z^(-s/8))*(1+2(z^(s/5)+z^(-s/5))).
            int v=0;
            for(int a:{s/8,-s/8})for(int b:{0,s/5,-s/5})
                v+=(b?2:1)*c[(s+j-a-b)%s];
            trace[j]=v*scale;
        }
        for(int k=1;k<=j;++k) poly[j]-=trace[k]*poly[j-k];
        check(mpz_divisible_ui_p(poly[j].get_mpz_t(),j),"nonintegral coefficient");
        poly[j]/=j;
    }
    Z plus=0,minus=0;
    for(int j=0;j<=n;++j) {
        plus+=poly[j];
        if(j%2)minus-=poly[j];else minus+=poly[j];
    }
    check(plus*minus==cyclo*cyclo,"wrong product of norms");
    for(const Z* v:{&plus,&minus}) {
        check(*v>(Z(1)<<n),"small norm");
        check(good_part(*v,t)>1,"missing primitive divisor");
    }
    return plus!=minus;
}
int main() {
    std::vector<Z> values(limit+1);
    int bad=0,split=0,different=0;
    Z ten=1;
    for(int t=1;t<=limit;++t) {
        ten*=10;
        Z& v=values[t];
        v=ten-1;
        for(int i=1;i<t;++i)if(t%i==0) {
            check(v%values[i]==0,"cyclotomic division");
            v/=values[i];
        }
        Z g=good_part(v,t),other=v/g;
        check(g>1 && other<(Z(1)<<phi(t)),"bad prime bound");
        if(other>1) {
            ++bad;
            int p=t;
            while(t%p || phi(p)!=p-1)--p;
            check(other==p,"unexpected imprimitive part");
        }
        // For each proper divisor e, no surviving prime may have order e.
        for(int e=1;e<t;++e)if(t%e==0)
            check(gcd(g,values[e])==1,"incorrect multiplicative order");
        if(t%20==0) {
            ++split;
            different+=branches(t,v);
        }
    }
    std::cout<<"PASS "<<limit<<" orders, "<<bad<<" with imprimitive factors, "
             <<split<<" pairs of norms, "<<different<<" unequal pairs\n";
}
