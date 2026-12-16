// C++17 + GMP. A diskless experiment for the incomplete low row ONLY.
// g++ -O2 -std=c++17 validation/check_batched_prime.cpp -lgmpxx -lgmp
#include "../decimal_batch_low.hpp"
#include <iostream>
#include <string>

namespace test {
using namespace batched;
static U mul(U x,U y,U p) { return static_cast<unsigned __int128>(x)*y%p; }
static U add(U x,U y,U p) { return x>=p-y?x-(p-y):x+y; }
static U sub(U x,U y,U p) { return x<y?p-(y-x):x-y; }
static U inverse(U d,U p) {
    U inv=1;
    for(U k=p-2;k;k>>=1,d=mul(d,d,p)) if(k&1) inv=mul(inv,d,p);
    return inv;
}

// Independent reference: W_k=(1+i)W_(k-1)+(-1)^k binom(r,k),
// r=(U/2) mod p. Multiply through by k! and invert just once.
static Pair direct(U u,U p) {
    const U b=u%p,r=(u/2)%p;
    U x=1,y=0,h=1,d=1;
    for(U k=1;k<=b;++k) {
        h=mul(p-(r-k+1),h,p);
        const U t=add(mul(k,sub(x,y,p),p),h,p);
        y=mul(k,add(x,y,p),p);
        x=t;
        d=mul(k,d,p);
    }
    const U inv=inverse(d,p);
    return {mul(inv,x,p),mul(inv,y,p)};
}
// Independent reference near b=p-2. Start at W_r=i^r and undo the
// ordinary unfurled recurrence. This avoids a huge loop on wide primes.
static Pair backward(U u,U p) {
    const U b=u%p,r=(u/2)%p,half=p/2+1;
    U x=1,y=0,h=(r&1)?p-1:1;
    for(U k=r%4;k;--k) { std::swap(x,y); x=sub(0,x,p); }
    for(U k=r;k>b;--k) {
        const U t=sub(x,h,p);
        x=mul(add(t,y,p),half,p);
        y=mul(sub(y,t,p),half,p);
        h=mul(mul(p-k,h,p),inverse(r-k+1,p),p);
    }
    return {x,y};
}
static void agree(Request a,Pair got,Pair want) {
    if(got.x!=want.x || got.y!=want.y)
        throw std::logic_error("wrong W at p="+std::to_string(a.p)+" j="+std::to_string(a.j));
}
static bool prime(U p) {
    if(p<3 || !(p&1)) return false;
    for(U t=3;t<=p/t;t+=2) if(!(p%t)) return false;
    return true;
}
struct Checks {
    U count[2]{},wide[2]{},zero[2]{},batches[2]{};
    U both=0,edges=0,ties=0,near[2]{};
    void flush(U u,std::vector<Request>& buf,bool reflect) {
        if(buf.empty()) return;
        std::size_t done=0;
        batch(u,buf,reflect,[&](Request a,Pair got) {
            if(a.shorter()!=reflect) throw std::logic_error("wrong direction");
            agree(a,got,reflect?backward(u,a.p):direct(u,a.p));
            ++done; ++count[reflect];
            wide[reflect]+=a.p>UINT32_MAX;
            zero[reflect]+=a.index(reflect)==0;
        });
        if(done!=buf.size()) throw std::logic_error("lost a query");
        ++batches[reflect];
        if(u<=16384) {
            // Force the other direction too and compare both references.
            batch(u,buf,!reflect,[&](Request a,Pair got) {
                agree(a,got,direct(u,a.p));
                agree(a,got,backward(u,a.p));
                ++both;
            });
        }
        buf.clear();
    }
    // Exhaust small odd rows, including ties, adjacent switches and p=5.
    void boundaries() {
        for(U p:{3,5,7,11,13,17,19,23,29,31}) for(U c:{1,3}) {
            if(c>=p) continue;
            for(U j=0;j<=(p-3)/2;++j) {
                const U u=c*p+2*j+1;
                std::vector<Request> a{{p,j}};
                const bool shorter=4*j+3>p;
                if(a[0].shorter()!=shorter) throw std::logic_error("tie rule");
                ties+=4*j+3==p;
                near[shorter]+=4*j+3==p+2 || 4*j+3==p-2;
                for(bool direction:{false,true})
                    batch(u,a,direction,[&](Request q,Pair got) {
                        agree(q,got,direct(u,p));
                        agree(q,got,backward(u,p));
                    });
                ++edges;
            }
        }
    }
    // Trial division is strictly for generating small test inputs.
    void run(U u,U max_c,U max_j,std::size_t capacity) {
        std::vector<Request> buf[2];
        auto push=[&](Request a) {
            const bool reflect=a.shorter();
            buf[reflect].push_back(a);
            if(buf[reflect].size()==capacity) flush(u,buf[reflect],reflect);
        };
        for(U c=1;c<=max_c && c<=u/c;c+=2) {
            for(U p=(u/c-1)|1;p>u/(c+1) && p>u/p;p-=2) {
                const U j=(u-c*p)/2;
                if(j>max_j) break;
                if(!prime(p)) continue;
                push({p,j});
            }
            // Additional wide primes near U/(c+1), with short reflections.
            if(u>UINT32_MAX) for(U p=(u/(c+1)+1)|1;p<=u/c;p+=2) {
                if(p<=UINT32_MAX || p<=u/p) break;
                const Request a{p,(u-c*p)/2};
                if(a.index(true)>max_j || a.j<=max_j) break;
                if(prime(p)) push(a);
            }
        }
        for(bool d:{false,true}) flush(u,buf[d],d);
    }
};
} // namespace test

int main() {
    try {
        test::Checks checks;
        for(auto u:{32,256,1024,4096,16384})
            checks.run(u,u,u,u==32?1:37);
        // Narrow prime bands at both ends avoid long wide-prime runs.
        checks.run((7ULL<<32)+65536,9,512,23);
        checks.boundaries();
        if(!checks.ties || !checks.both) throw std::logic_error("missing ties or cross-checks");
        for(bool d:{false,true}) {
            if(!checks.wide[d] || !checks.zero[d] || !checks.near[d])
                throw std::logic_error("insufficient directional coverage");
            std::cout<<(d?"reflected ":"forward ")<<checks.count[d]<<" rows, "
                     <<checks.batches[d]<<" batches, "<<checks.wide[d]<<" above 2^32, "
                     <<checks.zero[d]<<" at index zero\n";
        }
        std::cout<<"PASS "<<checks.both<<" repeated in both directions, "
                 <<checks.edges<<" extra boundary cases, "<<checks.ties<<" ties, "
                 <<checks.near[0]<<" just below and "<<checks.near[1]<<" just above\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
