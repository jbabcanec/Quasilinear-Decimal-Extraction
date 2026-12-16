// Check (8) and (9) of delta_poles.md against a literal binomial transform.
// A different prime or multiple changes Y=mp. For a fixed (r,p,m), one
// sequence serves every possible pole location k. No floating point.
#include <cstdint>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <utility>

using U=std::uint64_t;
static U prime,mod;
struct R {
    U v;
    R(U x=0):v(x%mod){}
    R operator+(R b)const{return R(v+b.v);}
    R operator-(R b)const{return R(v+mod-b.v);}
    R operator-()const{return R(mod-v);}
    R operator*(R b)const{return R(v*b.v);}
    R pow(U n)const {
        R a=*this,x=1;
        while(n){if(n&1)x=x*a; a=a*a;n>>=1;}
        return x;
    }
    R inv()const {
        if(!(v%prime))throw std::logic_error("non-unit");
        return pow(mod-mod/prime-1);
    }
};
static R P(R x){return (x*6-5)*(x*2-1)*(x*6-1);}
static R cube(R x){return x*x*x;}
static U tested,nonzero;

static void check(U r,U p,U m) {
    prime=p; mod=p*p*p;
    if(mod>UINT32_MAX||p<=r||m>=p||m==0||r<=163)
        throw std::logic_error("bad test parameter");
    for(U i=2;i*i<=p;++i)if(!(p%i))throw std::logic_error("composite");
    const R A=13591409,B=545140134,J=53360ULL*53360*53360;
    const R Y=p*m,tau=(J+1).inv(),z=-J.inv(),b=B*J*tau,inv72=R(72).inv();
    std::vector<R> g(r),h(r),prefix(r);

    // Coefficients of (1+u)^r (theta+Y)^i H_Y(-u), i=0,1,2.
    R q0=1,q1=Y,q2=Y*Y,coef=1;
    g[0]=1; prefix[0]=A+B*Y;
    for(U n=1;n<r;++n) {
        const R d=Y+n-1-r,recip=(Y+n).inv();
        const R t2=-((d+R(108)*inv72)*q2+(q1*46+q0*5)*inv72)*recip;
        const R t1=(t2+q2-d*q1)*recip;
        const R t0=(t1+q1-d*q0)*recip;
        q0=t0;q1=t1;q2=t2;
        g[n]=q0+J*g[n-1];
        h[n]=(J+1)*g[n-1]+J*h[n-1];
        coef=coef*P(Y+n)*inv72*cube(recip)*z;
        prefix[n]=prefix[n-1]+coef*(A+B*(Y+n));
    }

    // Independent binomial transform of the two Euler weights. Build the
    // row explicitly, backwards in index, with no differential equation.
    std::vector<R> row(r+1),w0(r),w1(r);
    row[0]=1;
    R scale=J*tau;
    for(U j=0;j<r;++j) {
        for(U i=0;i<=j;++i) {
            R term=row[i]*scale;
            if(i&1)term=-term;
            w0[i]=w0[i]+term;
            w1[i]=w1[i]+term*j;
        }
        for(U i=j+1;i>0;--i)row[i]=row[i]+row[i-1];
        scale=scale*tau;
    }
    const R front=J*tau.pow(r);
    R residue=cube(R(m).inv());
    R zk=1;
    for(U k=1;k<=r;++k) {
        U l=m*p-k;
        const R a=A+B*l-B*tau;
        residue=residue*P(Y-k+1)*inv72;
        if(k>1) residue=residue*cube((Y-k+1).inv());
        zk=zk*z;
        R direct,euler;
        if(k<r){
            const U n=r-1-k;
            direct=residue*zk*prefix[n];
            euler=front*residue*((a+b*(r-1))*g[n]-b*h[n]);
            if(k&1)euler=-euler;
        }
        R c=1,zpower=1,ref1,ref2;
        for(U i=1;i<r;++i) {
            const U arg=l+i;
            // Cancel p^3 at the single denominator hit explicitly. Terms
            // before this point are zero after multiplying by p^3.
            const R denom=arg%p==0?arg/p:arg;
            c=c*P(arg)*inv72*cube(denom.inv());
            zpower=zpower*z;
            if(i>=k) {
                ref1=ref1+c*(A+B*arg)*zpower;
                ref2=ref2+c*(a*w0[i]+b*w1[i]);
            }
        }
        if(direct.v!=ref1.v||euler.v!=ref2.v)
            throw std::runtime_error("pole mismatch at index "+std::to_string(k));
        tested++;
        nonzero+=euler.v!=0;
    }
}
int main(){
    for(const auto& [r,p]:std::vector<std::pair<U,U>>{
        {164,167},{175,367},{251,683},{334,1013},{512,1543}}) {
        for(U m:{U(1),U(2),U(9),p/3,p/2-1})check(r,p,m);
    }
    std::cout<<"PASS "<<tested<<" paired direct and Euler residues, "
             <<nonzero<<" nonzero Euler residues\n";
}
