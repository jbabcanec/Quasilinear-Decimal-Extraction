// Standalone arithmetic experiment for delta_poles.md. Exact GMP reference.
// Reconstruct a finite local Chudnovsky sum by (11) using two shorter Euler
// rows, then recover these rows by the Euler version of the same rule.
// This exercises recovery, not the asymptotically batched product trees.
#include <gmpxx.h>
#include <map>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <algorithm>
using Z=mpz_class;
using Q=mpq_class;
using U=unsigned long;
const Z A=13591409,B=545140134,J=Z(53360)*53360*53360,X=1728*J;
static Z pw(const Z& x,U n){ Z w;mpz_pow_ui(w.get_mpz_t(),x.get_mpz_t(),n);return w; }
static Z P(const Z& x){return (6*x-5)*(2*x-1)*(6*x-1);}
static Q ratio(const Z& num,const Z& den){Q z(num,den);z.canonicalize();return z;}
static Q tau=ratio(1,J+1),b=B*J*tau;
static Q a(U l){return A+B*l-B*tau;}
static U poles=0,high_powers=0;
struct Mod {
    Z M;
    explicit Mod(const Z& m):M(m){}
    Z operator()(const Z& x) const {Z out;mpz_mod(out.get_mpz_t(),x.get_mpz_t(),M.get_mpz_t());return out;}
    Z inv(const Z& x) const {
        Z out;
        if(!mpz_invert(out.get_mpz_t(),x.get_mpz_t(),M.get_mpz_t()))throw std::logic_error("non-unit");
        return out;
    }
    Z rational(const Q& x)const{return (*this)(x.get_num()*inv(x.get_den()));}
};

// Both exact rational terminal and local modular sequences start here.
// At an integer terminal, the inhomogeneous forcing term does not vanish.
static Q terminal(U l,U r) {
    const Z L=l;
    Q q0=1,q1=L,q2=L*L,g=1,h=0;
    Z choose=1;
    for(U n=1;n<r;++n){
        choose=choose*(r+1-n)/n;
        const Z v=L+n,d=v-1-r;
        const Q x2=(pw(L,3)*choose-d*q2-(108*q2+46*q1+5*q0)/72)/v;
        const Q x1=(x2+q2-d*q1)/v, x0=(x1+q1-d*q0)/v;
        q0=x0;q1=x1;q2=x2;
        h=(J+1)*g+J*h;g=q0+J*g;
    }
    return ratio(J,pw(J+1,r))*((a(l)+b*(r-1))*g-b*h);
}

// p^e=q is the entire prime power in l+k. This version also works when
// p>r but p^2 is smaller than the initial index. Then m must be a unit.
static Z residue(U l,U r,U k,U q,bool euler) {
    if(k>=r)return 0;
    const Z Y=l+k;
    const Mod mod(pw(Z(q),3));
    const Z inv72=mod.inv(72);
    Z f=mod.inv(pw(Y/q,3));
    for(U j=0;j<k;++j){
        f=mod(f*P(Y-j)*inv72);
        if(j)f=mod(f*mod.inv(pw(Y-j,3)));
    }
    if(!euler) {
        const Z z=mod(-mod.inv(J));
        Z c=1,w=A+B*Y;
        for(U n=1;n<r-k;++n){
            c=mod(c*P(Y+n)*inv72*z*mod.inv(pw(Y+n,3)));
            w=mod(w+c*(A+B*(Y+n)));
        }
        Z zk; mpz_powm_ui(zk.get_mpz_t(),z.get_mpz_t(),k,mod.M.get_mpz_t());
        return mod(f*zk*w);
    }
    Z q0=1,q1=Y,q2=Y*Y,g=1,h=0;
    for(U n=1;n<r-k;++n){
        const Z d=Y+n-1-r,v=mod.inv(Y+n);
        const Z t2=mod(-(d*q2+(108*q2+46*q1+5*q0)*inv72)*v);
        const Z t1=mod((t2+q2-d*q1)*v),t0=mod((t1+q1-d*q0)*v);
        q0=t0;q1=t1;q2=t2;
        h=mod((J+1)*g+J*h);g=mod(q0+J*g);
    }
    if(k%2)f=-f;
    return mod(f*J*mod.inv(pw(J+1,r))*(mod.rational(a(l)+b*(r-1))*g-mod.rational(b)*h));
}

struct Local {
    U l,r;
    bool euler;
    Z M;
    Q y=0;
    Local(U l,U r,bool euler):l(l),r(r),euler(euler){
        // Exact small-prime portion of this row's lcm. Trial division is
        // sufficient for the test widths. Each hit retains its full power.
        M=euler?Z(pw(1728,r)*pw(J+1,r+1)):pw(X,r);
        std::map<U,std::pair<U,U>> factors;
        for(U k=1;k<=r;++k) {
            U t=l+k;
            for(U p=2;p<=t/p;++p)if(t%p==0){
                U q=1; do{q*=p;t/=p;}while(t%p==0);
                if(q>factors[p].first)factors[p]={q,k};
            }
            if(t>1 && t>factors[t].first)factors[t]={t,k};
        }
        for(auto& [p,hit]:factors){
            auto [q,k]=hit;
            // One denominator hit suffices even for p <= r. The largest
            // offset from k in this block is then strictly less than p.
            if(k>p || k+p<=r || mpz_divisible_ui_p(X.get_mpz_t(),p) ||
                mpz_divisible_ui_p(Z(J+1).get_mpz_t(),p)) M*=pw(Z(q),3);
            else {
                y+=ratio(residue(l,r,k,q,euler),pw(Z(q),3));
                ++poles;
                if(p!=q)++high_powers;
            }
        }
    }
    U shorter()const{
        // M_h(l) <= (3/2)_h / (l+1)^h. Bound both omitted endpoint
        // tails by C times the geometric weight. See the derivation.
        const Z bound=2*(A+B*(2*(l+r)+3));
        Z left=4*bound*M,right=1;
        for(U j=1;j<r;++j){
            left*=2*j+1;
            right*=2*(l+1)*(J+1);
            if(left<right)return j;
        }
        return r;
    }
    Q recover(const Q& approx) const {
        const Q t=(approx-y)*M+ratio(1,2);
        Z near;
        mpz_fdiv_q(near.get_mpz_t(),t.get_num_mpz_t(),t.get_den_mpz_t());
        return y+ratio(near,M);
    }
};
static Q endpoint(U l,U r) {
    Local e(l,r,true);
    const auto s=e.shorter();
    if(s>=r)throw std::runtime_error("no second contraction");
    const auto value=e.recover(terminal(l,s));
    if(value!=terminal(l,r))throw std::runtime_error("Euler recovery failed");
    std::cout<<" "<<r<<"->"<<s;
    return value;
}

static void run(U l,U w) {
    Local f(l,w,false);
    const U r=f.shorter();
    if(r>=w)throw std::runtime_error("no first contraction");
    // Endpoint multiplier by an independent factorial-product quotient.
    Z num=1,den=pw(X,w);
    for(U i=1;i<=w;++i) {
        num*=-24*P(Z(l+i));
        den*=pw(Z(l+i),3);
    }
    std::cout<<"start "<<l<<" direct "<<w<<" endpoints";
    const auto left=endpoint(l,r),right=endpoint(l+w,r);
    const Q approx=left-ratio(num,den)*right;
    const Q result=f.recover(approx);
    // Full local sum is used only as a post-computation oracle.
    Q c=1,ref=0;
    for(U i=0;i<w;++i){
        ref+=c*(A+B*(l+i));
        c*=ratio(-P(Z(l+i+1)),72*J*pw(Z(l+i+1),3));
    }
    if(result!=ref || abs((approx-ref)*f.M)*2>=1)throw std::runtime_error("direct recovery failed");
    std::cout<<" PASS\n";
}
int main(){
    try{
        for(U l:{6500000UL,7000000UL}){
            for(U w:{164UL,172UL,189UL})run(l,w);
        }
        std::cout<<"PASS "<<poles<<" large-prime hits including "<<high_powers<<" higher powers\n";
    }catch(const std::exception& e){std::cerr<<"FAIL "<<e.what()<<"\n";return 1;}
}
