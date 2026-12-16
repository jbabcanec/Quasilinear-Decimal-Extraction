// Research implementation of the bounded-batch decimal window method.
// See validation/compact_research.md. No input files or persisted residues.
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include "decimal_batch_low.hpp"
#include "decimal_batch_high.hpp"
#include "decimal_batch_small.hpp"

namespace diskless {
using batched::U;
using batched::Z;
using batched::integer;
using batched::Request;
using Wide=unsigned __int128;
using Clock=std::chrono::steady_clock;

static U number(const std::string& s,U lo,U hi) {
    if(s.empty() || s.find_first_not_of("0123456789")!=std::string::npos)
        throw std::invalid_argument("expected an unsigned integer");
    const auto x=std::stoull(s);
    if(x<lo || x>hi)throw std::invalid_argument("argument out of range");
    return x;
}
static U root(U u) {
    U r=static_cast<U>(std::sqrt(static_cast<double>(u)));
    while((r+1)*(r+1)<=u)++r;
    while(r*r>u)--r;
    return r;
}
static U mul_mod(U x,U y,U q) {return static_cast<Wide>(x)*y%q;}
static U pow_mod(U x,U e,U q) {
    U r=1;
    for(x%=q;e;e>>=1) {
        if(e&1) r=mul_mod(r,x,q);
        x=mul_mod(x,x,q);
    }
    return r;
}

// Emit each prime once, keeping a base sieve and one moving segment.
template<class Emit> static void sieve(U u,U r,Emit emit) {
    std::vector<bool> crossed(r+1);
    std::vector<unsigned> primes;
    for(U p=2;p<=r;++p) if(!crossed[p]) {
        primes.push_back(static_cast<unsigned>(p));
        for(U j=p*p;j<=r;j+=p)crossed[j]=true;
        emit(p);
    }
    const U width=std::max<U>(65536,r);
    std::vector<unsigned char> flags(width);
    for(U lo=r+1;lo<=u;lo+=width) {
        const U end=std::min(u+1,lo+width);
        std::fill(flags.begin(),flags.begin()+(end-lo),0);
        for(U p:primes) {
            if(p*p>=end)break;
            for(U j=std::max(p*p,(lo+p-1)/p*p);j<end;j+=p)flags[j-lo]=1;
        }
        for(U i=lo;i<end;++i)if(!flags[i-lo])emit(i);
    }
}

struct Stats {
    U passes=0,guard=0,limit=0,u=0,primes=0,small=0,even=0;
    U batches[2]={},rows[2]={},max_bits=0,max_records=0;
    double seconds=0;
};
struct Packet {std::vector<Request> entries; U bits=0;};

static std::string attempt(U n,U g,U requested,Stats& stats) {
    // Compute the length with integer arithmetic including all ceiling terms.
    const U v=8*((332193*(n+1)+100000*g+1999999)/2000000),u=2*v;
    if(n<v/2 || u>(1ULL<<42))
        throw std::runtime_error("guard or position outside the beta expansion range");
    const U r=root(u);
    const U limit=requested?requested:std::min<U>(1ULL<<29,1024*r);
    stats.limit=limit;
    stats.u=u;
    stats.guard=g;
    Z sum=0;
    U emitted=0;
    auto add=[&](U q,U im) {
        if(im>=q)throw std::logic_error("prime residue out of range");
        U y=mul_mod(4,q-im,q);
        y=mul_mod(y,pow_mod(5,v/2,q),q);
        y=mul_mod(y,pow_mod(10,n-v/2,q),q);
        // sum grows by at most log2(u)+1 bits beyond the guard precision.
        Z z=integer(y);
        z<<=static_cast<mp_bitcnt_t>(g);
        sum+=z/integer(q);
        ++emitted;
    };
    Packet batches[2];
    auto flush=[&](bool reflect) {
        auto& packet=batches[reflect];
        auto& a=packet.entries;
        if(a.empty())return;
        ++stats.batches[reflect];
        stats.max_bits=std::max(stats.max_bits,packet.bits);
        stats.max_records=std::max<U>(stats.max_records,a.size());
        batched::batch(u,a,reflect,[&](Request key,batched::Pair w) {
            add(key.p,batched::high_im(u,key.p,w));
        });
        a.clear();
        packet.bits=0;
    };
    U generated=0;
    sieve(u,r,[&](U p) {
        ++generated;
        if(p<=r) {
            U q=p,e=1;
            while(q<=u/p){q*=p;++e;}
            add(q,batch_small::single(v,p,e).second);
            ++stats.small;
        } else if((u/p)%2==0) {
            add(p,batched::high_im(u,p,batched::even_low(u,p)));
            ++stats.even;
        } else {
            Request req{p,(u%p)/2};
            const bool side=req.shorter();
            auto& packet=batches[side];
            const U size=64-__builtin_clzll(p);
            if(size>limit)throw std::logic_error("prime exceeds batch capacity");
            if(packet.bits+size>limit)flush(side);
            packet.entries.push_back(req);
            packet.bits+=size;
            ++stats.rows[side];
        }
    });
    flush(false);
    flush(true);
    if(emitted!=generated)throw std::logic_error("incomplete prime projection");
    stats.primes+=emitted;
    const auto shift=static_cast<mp_bitcnt_t>(g);
    const Z unit=Z(1)<<shift,cells=integer(1000000000000ULL);
    const Z scaled=(sum%unit)*cells;
    const Z rem=scaled%unit,bound=integer(emitted+1)*cells;
    if(rem<=bound || unit-rem<=bound)return {};
    const Z digits=scaled>>shift;
    const auto s=digits.get_str();
    return std::string(12-s.size(),'0')+s;
}

static std::string window(U n,U g,U requested,Stats& s) {
    const auto start=Clock::now();
    for(;g<=4096;g*=2) {
        ++s.passes;
        auto answer=attempt(n-1,g,requested,s);
        if(answer.empty())continue;
        s.seconds=std::chrono::duration<double>(Clock::now()-start).count();
        return answer;
    }
    throw std::runtime_error("inconclusive decimal certificate");
}
} // namespace diskless

int main(int argc,char** argv) {
    try {
        using namespace diskless;
        if(argc<2)throw std::invalid_argument(
            "usage: extract_batch POSITION [--batch-bits=S] [--guard=G] [--timing]");
        const U n=number(argv[1],128,1500000000000ULL);
        U budget=0,guard=96;
        bool timing=false;
        for(int i=2;i<argc;++i) {
            const std::string a=argv[i];
            if(a=="--timing")timing=true;
            else if(a.rfind("--batch-bits=",0)==0)budget=number(a.substr(13),128,1ULL<<29);
            else if(a.rfind("--guard=",0)==0)guard=number(a.substr(8),8,4096);
            else throw std::invalid_argument("unrecognized argument");
        }
        Stats s;
        const auto digits=window(n,guard,budget,s);
        std::cout<<digits<<'\n';
        if(timing)std::cerr<<std::setprecision(10)
            <<"{\"engine\":\"batch\",\"certified\":true,\"N\":"<<n
            <<",\"threads\":1,\"U\":"<<s.u<<",\"guard\":"<<s.guard
            <<",\"passes\":"<<s.passes<<",\"primes\":"<<s.primes
            <<",\"small\":"<<s.small<<",\"even\":"<<s.even
            <<",\"forward\":"<<s.rows[0]<<",\"reflected\":"<<s.rows[1]
            <<",\"batch_bits\":"<<s.limit<<",\"max_bits\":"<<s.max_bits
            <<",\"max_records\":"<<s.max_records
            <<",\"forward_batches\":"<<s.batches[0]<<",\"reflected_batches\":"<<s.batches[1]
            <<",\"total\":"<<s.seconds<<"}\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
