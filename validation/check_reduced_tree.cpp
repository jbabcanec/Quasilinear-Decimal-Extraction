// g++ -std=c++17 -O2 validation/check_reduced_tree.cpp -lgmpxx -lgmp
// Independent finite checks of the identities in reduced_tree_bound.md.
// No extractor headers, precomputed residues or digit data.
#include <gmpxx.h>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Z=mpz_class;
using U=unsigned;
constexpr U A=13591409,B=545140134,K=4096,max_w=128;
const Z X=Z(640320)*640320*640320,C=X/24;
void require(bool ok,const char* what) {
    if(!ok) throw std::logic_error(what);
}
Z power(const Z& a,U n) {
    Z z;
    mpz_pow_ui(z.get_mpz_t(),a.get_mpz_t(),n);
    return z;
}
Z choose(U n,U k) {
    Z z;
    mpz_bin_uiui(z.get_mpz_t(),n,k);
    return z;
}
Z gcd(const Z& a,const Z& b) {
    Z z;
    mpz_gcd(z.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
    return z;
}
Z divide(const Z& a,const Z& b) {
    require(mpz_divisible_p(a.get_mpz_t(),b.get_mpz_t()),"nonexact division");
    return a/b;
}
int digit_sum(U k,U b) {
    int n=0;
    while(k) {n+=static_cast<int>(k%b);k/=b;}
    return n;
}
U valuation(Z x,U p) {
    require(x!=0,"valuation of zero");
    U n=0;
    while(mpz_divisible_ui_p(x.get_mpz_t(),p)) {
        mpz_divexact_ui(x.get_mpz_t(),x.get_mpz_t(),p);
        ++n;
    }
    return n;
}
Z numerator(U k) {return Z(6*k-5)*(2*k-1)*(6*k-1);}
std::vector<U> prime_list() {
    std::vector<U> primes;
    for(U p=2;p<=std::max(K,12*max_w);++p) {
        bool prime=true;
        for(U q:primes) {
            if(q*q>p) break;
            if(p%q==0) {prime=false;break;}
        }
        if(prime) primes.push_back(p);
    }
    return primes;
}
const auto primes=prime_list();

// Cancel one pending numerator hit at each corresponding denominator
// hit within the interval. Only the second numerator can hit at 3.
Z paired(U l,U h) {
    Z g=1;
    for(U p:primes) {
        if(p==2) continue;
        if(p>6*(h-l)) break;
        for(U q=p;q<=6*(h-l);q*=p) {
            const U settlements=h/q-l/q,r=l%q;
            if(!settlements) continue;
            U prior=2*r>=q;
            if(p!=3) prior+=(6*r>=q)+(6*r>=5*q);
            g*=power(p,(p==3?1:3)*settlements-prior);
        }
    }
    return g;
}
struct Block {
    Z P=1,D=1,T=0,g;
    Block(U l,U h) : g(paired(l,h)) {
        Z odd=1;
        for(U k=l+1;k<=h;++k) {
            const Z d=C*k*k*k;
            P*=numerator(k);
            D*=d;
            T=T*d+((k&1)?-1:1)*P*(A+Z(B)*k);
            U u=k;
            while(!(u&1)) u>>=1;
            odd*=Z(u)*u*u;
        }
        require(T!=0,"vanishing normalized sum");
        require(abs(T)*C>=D,"small local sum");
        (void)divide(P,g);
        (void)divide(T,g);
        const U w=h-l;
        const int b=18*int(w)+3*(digit_sum(l,2)-digit_sum(h,2));
        const int t=digit_sum(l,3)-digit_sum(h,3);
        require(b>=0 && int(w)+t>=0,"invalid exponent");
        const Z bin=power(2,U(b));
        const Z rest=divide(odd,g);
        const Z odd_base=power(10005,3)/3;
        require(divide(D,g)==bin*power(odd_base,w)*rest,"binary shift");
        const Z extra=divide(rest,power(3,U(int(w)+t)));
        Z scale=power(10005,3*w);
        if(t<0) scale=divide(scale,power(3,U(-t)));
        else scale*=power(3,U(t));
        require(divide(D,g)==bin*scale*extra,"ternary shift or carry");
    }
};

struct Checks {
    std::vector<Z> prefix,fact3,m24;
    U blocks=0,hits=0,exceptional=0,repeated=0,offsets=0;
    Checks() : prefix(1,A),fact3(1,1),m24(1,1) {
        // X^r S_r via a multinomial coefficient, independent of P and D.
        for(U r=1;r<=2*max_w;++r) {
            Z z=choose(6*r,3*r)*choose(3*r,r)*choose(2*r,r);
            z*=A+Z(B)*r;
            if(r&1) z=-z;
            prefix.push_back(X*prefix.back()+z);
            require(prefix.back()>0,"nonpositive prefix");
            fact3.push_back(fact3.back()*r*r*r);
            m24.push_back(m24.back()*24);
        }
    }
    void inspect(U l,U h,const Block& block,const Z* right_factor=nullptr) {
        ++blocks;
        if(l) ++offsets;
        const Z red=divide(block.D,gcd(block.D,block.T));
        Z P=1;
        for(U k=l+1;k<=h;++k) {
            P*=numerator(k);
            auto hit=[&](U p) {
                if(p<=6*(h-l) || X%p==0) return;
                ++hits;
                const U e=valuation(Z(k),p),r=h-k;
                if(e>1) ++repeated;
                const Z diff=m24[r]*block.T-((k&1)?-1:1)*P*fact3[r]*prefix[r];
                require(diff%p==0,"shifted-prefix congruence");
                require(valuation(block.D,p)==3*e,"raw denominator order");
                const bool exceptional_prime=prefix[r]%p==0;
                if(exceptional_prime) ++exceptional;
                require((valuation(red,p)<3*e)==exceptional_prime,"reduced order test");
                if(right_factor && p>12*(h-l))
                    require(valuation(*right_factor,p)==3*e,"missing edge factor");
            };
            U n=k;
            for(U p:primes) {
                if(p*p>n) break;
                if(n%p) continue;
                hit(p);
                do {n/=p;} while(!(n%p));
            }
            if(n>1) hit(n);
        }
    }
    void pair(U l,U w) {
        const U m=l+w,h=m+w;
        const Block left(l,m),right(m,h),both(l,h);
        const Z cross=divide(both.g,left.g*right.g);
        const Z a=divide(right.D,right.g*cross),b=divide(left.P,left.g*cross);
        require(divide(both.T,both.g)==a*divide(left.T,left.g)+b*divide(right.T,right.g),
                "paired merge");
        inspect(l,m,left);
        inspect(m,h,right,&a);
        inspect(l,h,both);
    }
};
} // namespace

int main() {
    try {
        Checks tests;
        for(U w=1;w<=max_w;w*=2) {
            for(U phase:{0u,1u,w+1})
                for(U l=phase;l+2*w<=K;l+=2*w) tests.pair(l,w);
        }
        require(tests.exceptional && tests.repeated && tests.offsets,"insufficient coverage");
        std::cout<<"PASS "<<tests.blocks<<" intervals including "<<tests.offsets
                 <<" at nonzero offsets, "<<tests.hits<<" large-prime hits including "
                 <<tests.exceptional<<" genuine reductions and "<<tests.repeated
                 <<" repeated prime factors\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
