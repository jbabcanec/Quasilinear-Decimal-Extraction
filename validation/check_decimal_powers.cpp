// Rigorous finite search for decimal BBP relations. See decimal_rows.md.
// g++ -std=c++17 -O3 validation/check_decimal_powers.cpp -lflint -lgmpxx -lgmp
#include <gmpxx.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_lll.h>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <string>
using Z=mpz_class;
constexpr unsigned long extra=100000000;
static Z power(unsigned long x,unsigned k) {
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(),x,k);
    return z;
}
// Floor individual terms at a finer scale, then truncate once.
// Each final integer has error below two units, also for pi.
static Z atan_scaled(const Z& x,unsigned q) {
    Z a=x/q,sum=0;
    for(unsigned j=0;a!=0;++j) {
        if(j&1)sum-=a/(2*j+1);
        else sum+=a/(2*j+1);
        a/=q*q;
    }
    return sum;
}
static std::vector<Z> sample(unsigned a,unsigned m,unsigned s,unsigned digits,unsigned base=10) {
    if(digits>10000 || m==0 || a==0 || s==0 || (base!=10 && base!=2))
        throw std::invalid_argument("outside rounding proof");
    const Z unit=power(10,digits),x=unit*extra;
    std::vector<Z> v{unit,(16*atan_scaled(x,5)-4*atan_scaled(x,239))/extra};
    const Z step=power(base,m);
    v.resize(2+a*s);
    unsigned k=0;
    for(Z z=x;z!=0;z/=step,++k) {
        for(unsigned b=1;b<=a;++b) {
            const unsigned long den=a*k+b;
            Z q=z;
            for(unsigned r=0;r<s;++r) {
                q/=den;
                v[2+r*a+b-1]+=q;
            }
        }
    }
    for(unsigned j=2;j<v.size();++j)v[j]/=extra;
    return v;
}
struct Matrix {
    fmpz_mat_t v;
    Matrix(int n,int m){ fmpz_mat_init(v,n,m); }
    Matrix(const Matrix&)=delete;
    ~Matrix(){ fmpz_mat_clear(v); }
    Z get(int i,int j) const {
        Z z;
        fmpz_get_mpz(z.get_mpz_t(),fmpz_mat_entry(v,i,j));
        return z;
    }
};
static bool excludes(const std::vector<Z>& v,const Z& height) {
    const int n=static_cast<int>(v.size());
    Matrix rows(n,n+1),u(n,n);
    for(int i=0;i<n;++i) {
        fmpz_one(fmpz_mat_entry(rows.v,i,i));
        fmpz_set_mpz(fmpz_mat_entry(rows.v,i,n),v[i].get_mpz_t());
    }
    fmpz_mat_one(u.v);
    fmpz_lll_t ctx;
    fmpz_lll_context_init_default(ctx);
    fmpz_lll(rows.v,u.v,ctx);
    // Do not use LLL's floating-point decisions in the proof.
    // Verify the returned lattice directly via the first n columns.
    for(int i=0;i<n;++i) {
        Z dot=0;
        for(int j=0;j<n;++j) {
            Z x=rows.get(i,j);
            fmpz_set_mpz(fmpz_mat_entry(u.v,i,j),x.get_mpz_t());
            dot+=x*v[j];
        }
        if(dot!=rows.get(i,n))throw std::logic_error("changed lattice row");
    }
    fmpz_t determinant;
    fmpz_init(determinant);
    fmpz_mat_det(determinant,u.v);
    const bool unimodular=fmpz_is_pm1(determinant);
    fmpz_clear(determinant);
    if(!unimodular)throw std::logic_error("wrong determinant");
    Matrix gram(n,n);
    fmpz_mat_gram(gram.v,rows.v);
    std::vector<std::vector<Z>> g(n,std::vector<Z>(n));
    for(int i=0;i<n;++i)for(int j=0;j<=i;++j)g[i][j]=gram.get(i,j);
    // Bareiss gives all leading principal Gram determinants in one pass.
    const Z cutoff=height*height*(n+4*n*n);
    Z prev=1;
    for(int k=0;k<n;++k) {
        const Z& pivot=g[k][k];
        if(pivot<=0)throw std::logic_error("Gram pivot");
        if(pivot<=prev*cutoff)return false;
        for(int i=k+1;i<n;++i)for(int j=k+1;j<=i;++j) {
            Z tmp=pivot*g[i][j]-g[i][k]*g[j][k];
            if(!mpz_divisible_p(tmp.get_mpz_t(),prev.get_mpz_t()))
                throw std::logic_error("Bareiss division");
            mpz_divexact(g[i][j].get_mpz_t(),tmp.get_mpz_t(),prev.get_mpz_t());
        }
        prev=pivot;
    }
    return true;
}
int main() {
    flint_set_num_threads(1);
    const Z limit=1000000000;
    if(excludes({Z(1),Z(1)},limit))throw std::logic_error("missed control");
    // A genuine binary identity must never receive an exclusion certificate.
    auto binary=sample(8,4,1,130,2);
    Z residual=4*binary[2]-2*binary[5]-binary[6]-binary[7]-binary[1];
    if(abs(residual)>18 || excludes(binary,limit))
        throw std::logic_error("missed base-16 BBP identity");
    int tests=0;
    for(unsigned a=1;a<=12;++a)for(unsigned m=1;m<=12;++m) {
        const unsigned s=4,digits=13*(2+s*a);
        if(!excludes(sample(a,m,s,digits),limit)) {
            std::cerr<<"Inconclusive for a="<<a<<", m="<<m<<"\n";
            return 1;
        }
        ++tests;
        std::cout<<"Certified a="<<a<<" m="<<m<<" S="<<s<<" height="<<limit<<"\n";
    }
    std::cout<<"PASS "<<tests<<" finite exclusions and two dependent controls\n";
}
