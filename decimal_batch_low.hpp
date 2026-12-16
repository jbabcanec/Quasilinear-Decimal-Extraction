#pragma once
// Folded low coefficients of the Gaussian beta expansion. Each batch
// replays one direction from index zero modulo its own product of primes.
// Inputs must be distinct odd primes p > sqrt(U) with floor(U/p) odd.
#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace batched {
using U=std::uint64_t;
using Z=mpz_class;
struct Request {
    U p,j;
    U index(bool reflect) const { return reflect ? (p-3)/2-j : j; }
    bool shorter() const { return index(true)<j; } // forward at a tie
};
struct Pair { U x,y; };
struct State { Z h,x,y,d; };

// GMP's unsigned long is only 32 bits on 64-bit Windows.
static Z integer(U n) {
    Z z;
    mpz_import(z.get_mpz_t(),1,1,sizeof n,0,0,&n);
    return z;
}
static U word(const Z& n) {
    if(n<0 || mpz_sizeinbase(n.get_mpz_t(),2)>64)
        throw std::overflow_error("expected a reduced 64-bit residue");
    U v=0;
    mpz_export(&v,nullptr,1,sizeof v,0,0,n.get_mpz_t());
    return v;
}
static Z mod(const Z& n,const Z& q) {
    Z v;
    mpz_mod(v.get_mpz_t(),n.get_mpz_t(),q.get_mpz_t());
    return v;
}
static State reduce(const State& a,const Z& q) {
    return {mod(a.h,q),mod(a.x,q),mod(a.y,q),mod(a.d,q)};
}

// A transfer (h,x,y,d) over w steps sends (C,R) to
// (h*C/d, (-1+i)^w R + (x+i*y)*C/d). The reflected transfer acts
// identically on (D,V), with D_k=32^k C_k and V_k=lambda V_(k-1)+D_k.
static State append(const State& a,const State& b,U w) {
    Z x=a.x*b.d,y=a.y*b.d;
    if(w&1) {
        Z t=x-y;
        x=-(x+y);
        y.swap(t);
    }
    // (-1+i)^2 = -2i.
    for(U k=(w/2)%4;k;--k) { x.swap(y); y=-y; }
    x<<=static_cast<mp_bitcnt_t>(w/2);
    y<<=static_cast<mp_bitcnt_t>(w/2);
    x+=a.h*b.x;
    y+=a.h*b.y;
    return {a.h*b.h,std::move(x),std::move(y),a.d*b.d};
}
static State transfer(U l,U h,bool reflect) { // (l,h]
    if(h-l==1) {
        const auto k=integer(h);
        Z a=1-2*k;
        if(reflect) return {4*a,4*a,0,k};
        return {a,a,0,8*k};
    }
    const U m=l+(h-l)/2;
    return append(transfer(l,m,reflect),transfer(m,h,reflect),h-m);
}
static Z product(const std::vector<Request>& a,std::size_t l,std::size_t h) {
    if(h-l==1) return integer(a[l].p);
    const auto m=l+(h-l)/2;
    return product(a,l,m)*product(a,m,h);
}

static Pair divide(const Z& x,const Z& y,const Z& denom,const Z& p) {
    Z inv;
    if(!mpz_invert(inv.get_mpz_t(),denom.get_mpz_t(),p.get_mpz_t()))
        throw std::logic_error("nonunit row denominator");
    return {word(mod(x*inv,p)),word(mod(y*inv,p))};
}

// Let g=1+2i, L=conj(lambda)=-1-i and a=(p-3)/2-j. The reflection gives
// W_(2j+1) = L [L^a g^p - g conj(V_a)] / 2^(a+2). No division by g.
static Pair finish(const State& s,const Z& p,Request req,bool reflect) {
    if(!reflect) return divide(s.x-2*s.y,2*s.x+s.y,2*s.d,p);
    const U a=req.index(true);
    Z x=1,y=req.p%4==1?2:-2; // g^p
    if(a&1) {
        Z t=-x-y;
        x=y-x;
        y.swap(t);
    }
    // L^2=2i. A GMP exponent also works beyond 32 bits on Windows.
    for(U k=(a/2)%4;k;--k) { x.swap(y); x=-x; }
    Z scale;
    const Z two=2,exp=integer(a/2);
    mpz_powm(scale.get_mpz_t(),two.get_mpz_t(),exp.get_mpz_t(),p.get_mpz_t());
    const Z dscale=s.d*scale;
    x=x*dscale-s.x-2*s.y;
    y=y*dscale-2*s.x+s.y;
    return divide(y-x,-x-y,dscale*scale*((a&1)?8:4),p);
}

// Depth-first median recursion saves only geometrically shrinking states
// and moduli. An exact transfer is discarded before visiting children.
// With B requests and L=bitlength(U), the live data cost O(B*L) bits
// apart from allocator, recursion and arithmetic workspace. An edge can
// replay as much as its parent's index span. Summed at each depth this gives
// at most I_max steps, hence O(I_max*(1+log B)) steps per batch, before
// charging for big-integer arithmetic. Replaying across batches costs time.
template<class Emit>
static void visit(const std::vector<Request>& a,std::size_t l,std::size_t h,
                  U pos,State s,Z q,U step_bits,bool reflect,Emit& emit) {
    const U goal=a[l].index(reflect);
    const U budget=mpz_sizeinbase(q.get_mpz_t(),2);
    const U block=std::clamp<U>(budget/step_bits,1,std::numeric_limits<mp_bitcnt_t>::max());
    while(pos<goal) {
        const U end=pos+std::min(goal-pos,block);
        s=reduce(append(s,transfer(pos,end,reflect),end-pos),q);
        pos=end;
    }
    if(h-l==1) {
        emit(a[l],finish(s,q,a[l],reflect));
        return;
    }
    const auto m=l+(h-l)/2;
    Z left=product(a,l,m),right;
    mpz_divexact(right.get_mpz_t(),q.get_mpz_t(),left.get_mpz_t());
    State x=reduce(s,left),y=reduce(s,right);
    visit(a,l,m,pos,std::move(x),std::move(left),step_bits,reflect,emit);
    visit(a,m,h,pos,std::move(y),std::move(right),step_bits,reflect,emit);
}

template<class Emit>
static void batch(U u,std::vector<Request>& a,bool reflect,Emit emit) {
    if(a.empty()) return;
    for(const auto [p,j]:a) {
        if((u&1) || p<3 || !(p&1) || p<=u/p || !((u/p)&1) || (u%p)/2!=j)
            throw std::invalid_argument("invalid odd-cofactor request");
    }
    std::sort(a.begin(),a.end(),[reflect](Request l,Request r){
        const U x=l.index(reflect),y=r.index(reflect);
        return x!=y ? x<y : l.p<r.p;
    });
    for(std::size_t i=1;i<a.size();++i)
        if(a[i-1].p==a[i].p) throw std::invalid_argument("duplicate prime");
    Z q=product(a,0,a.size());
    const Z last=integer(u)+1;
    const U step_bits=mpz_sizeinbase(last.get_mpz_t(),2)+5;
    visit(a,0,a.size(),0,{1,1,0,1},std::move(q),step_bits,reflect,emit);
}
} // namespace batched
