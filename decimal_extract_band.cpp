// Decimal windows by Gaussian block residues and exact radix bands.
// Build with C++17 and GMP. No files, cached constants or prefix input.
#include "decimal_band_fraction.hpp"
#include "decimal_band_power.hpp"
#include "decimal_band_euler.hpp"
#ifdef GAUSSIAN_SHARED
#include "decimal_gaussian_events.hpp"
#endif
#include <chrono>
#include <iostream>
#include <iomanip>
#include <string>
#include <limits>

namespace band {
using Index = unsigned long;
using Large = std::uint64_t;
using Signed = std::int64_t;

inline Index length(Large n) {
    Index l=0;
    do {++l; n>>=1;} while(n);
    return l;
}
inline Index up(Large a, Index d) {
    const auto v=a/d+(a%d!=0);
    if(v>std::numeric_limits<Index>::max()) throw std::overflow_error("index limit");
    return static_cast<Index>(v);
}
inline mpz_class mod(const mpz_class& x,const mpz_class& m) {
    mpz_class y;
    mpz_mod(y.get_mpz_t(),x.get_mpz_t(),m.get_mpz_t());
    return y;
}
inline mpz_class down(const mpz_class& x,const mpz_class& d) {
    mpz_class y;
    mpz_fdiv_q(y.get_mpz_t(),x.get_mpz_t(),d.get_mpz_t());
    return y;
}
inline mpz_class nearest(const mpz_class& x,const mpz_class& d) {
    return down(2*x+d,2*d);
}

// The real approximation is only used to recover the unique integer.
inline Fraction restore(Fraction f,const Fraction& e,Index s) {
    const mpz_class z=(e.num<<(s/2))*f.den-f.num*e.den;
    f.num+=nearest(z,e.den*f.den)*f.den;
    return f;
}

// Only needed for the first few positions where A<2s.
inline Fraction short_block(Index A,Index s) {
    mpq_class v=0;
    mpz_class re=1,im=0;
    for(Index k=s;k>0;--k) {
        mpq_class u(im,A+k);
        u.canonicalize();
        v+=u;
        mpz_class a=re-im;
        im+=re;
        re=std::move(a);
    }
    return {v.get_num(),v.get_den()};
}

// Concatenate rational blocks before applying the common decimal power.
static Fraction join(std::vector<Fraction>& terms,Index a,Index b,Index s,bool early) {
    if(b==a+1) return std::move(terms[a]);
    Index j=a+(b-a)/2;
    auto x=join(terms,a,j,s,early);
    auto y=join(terms,j,b,s,early);
    mpz_class d=x.den*y.den;
    mpz_class v=((x.num*y.den)<<((b-j)*(s/2)))+y.num*x.den;
    if(early) v=mod(v,d);
    return {std::move(v),std::move(d)};
}

struct Stats {
    Index powers=0,passes=0,rows=0;
    Large packets=0,blocks=0,restored=0,shared_bands=0;
    Index base=0,guard=0,step=0,maxden=0,magnifications=0;
};

// For a power fitting in four chunks we only need its half exponent.
// The three convolution coefficients may overlap. Horner projection
// is linear, so there is no reason to canonicalize their carries.
class RadixPower {
    Power5 canonical;
    mpz_class low,high;
    Index factor;
public:
    RadixPower(Index n,Index b):canonical(n,b),factor(n&1?5:1) {
        if(canonical.count()<=4) {
            mpz_ui_pow_ui(low.get_mpz_t(),5,n/2);
            high=low>>b;
            mpz_fdiv_r_2exp(low.get_mpz_t(),low.get_mpz_t(),b);
        }
    }
    Index count() const {
        return canonical.count()>4?canonical.count():(high==0?1:3);
    }
    mpz_class digit(Index j) const {
        if(canonical.count()>4) return canonical.digit(j);
        if(j==0) return factor*low*low;
        if(j==1) return (2*factor)*low*high;
        if(j==2) return factor*high*high;
        return 0;
    }
};

// Return an integer approximation to -num/den * 5^n * 2^offset,
// modulo M. All powers advanced by the Horner loop are bounded by b.
// Each omitted remainder is charged, including for a negative numerator.
template<class Counter>
static mpz_class project(const Fraction& f,const RadixPower& p,Index b,Signed offset,
                         const mpz_class& M, Counter& error) {
    const mpz_class D=M*f.den;
    mpz_class hi=0,lo=0;
    Signed last=-1;
    for(Index t=p.count();t-->0;) {
        const Signed e=offset+Signed(t)*Signed(b);
        const mpz_class v=-f.num*p.digit(t);
        if(e<0) {
            const Large shift=static_cast<Large>(-e);
            if(shift>=mpz_sizeinbase(v.get_mpz_t(),2)) lo-=v<0;
            else lo+=v>>static_cast<Index>(shift);
            ++error;
        } else {
            hi=mod((hi<<b)+v,D);
            last=e;
        }
    }
    while(last>0) {
        const Index q=static_cast<Index>(std::min<Signed>(last,b));
        hi=mod(hi<<q,D);
        last-=q;
    }
    ++error;
    return mod(down(hi+lo,f.den),M);
}

struct Plan {
    Index n,L,H,J,b,s,group;
    explicit Plan(Index exponent) : n(exponent),L(length(n+1)),H(length(L)),
        J(std::max<Index>(16,up(Large(L)*L,16))),
        b(std::max<Index>(128,up(4ULL*n,H))),
        s(8*up(n,8*J)),group(std::max<Index>(1,up(b,s*H))) {}
};

// G bits across the unit interval, starting at binary offset g.
// On the initial pass M also includes the requested decimal cells.
static mpz_class measure(const Plan& t,const RadixPower& p,Index g,Index G,Index width,
                         const mpz_class& M, Large& error,Stats& stats) {
    const Index s=t.s;
    const Index blocks=up(7ULL*t.n+2ULL*(g+Large(G)+4),s);
    if(Large(blocks)*s>2000000000ULL) throw std::overflow_error("endpoint limit");
    const Index head=2*(t.n-width)/s;
    mpz_class answer=0;
    error=1; // omitted analytic tail, strictly less than one scaled unit
    for(Index j=0;j<blocks;) {
        const bool early=j<head;
        Index count=std::min(t.group,(early?head:blocks)-j);
        const Index A=j*s;
        if(!early && A<2*s) count=1;
        std::vector<Fraction> rows;
        if(!early && A>=2*s) {
            const Index d=length(A/s)-1;
            const Index r=4*up(s/2,4*d);
            rows=euler(A,s,count,r,up(r,t.L),stats.rows);
        }
        std::vector<Fraction> pieces;
        pieces.reserve(count);
        for(Index i=0;i<count;i++) {
            const Index a=A+i*s;
            if(!early && a<2*s) pieces.push_back(short_block(a,s));
            else {
                auto f=residue(a,s);
                if(!early) {
                    f=restore(std::move(f),rows[i],s);
                    ++stats.restored;
                }
                pieces.push_back(std::move(f));
            }
        }
        const auto packet=join(pieces,0,count,s,early);
        stats.maxden=std::max(stats.maxden,static_cast<Index>(mpz_sizeinbase(packet.den.get_mpz_t(),2)));
        j+=count;
        const Signed offset=Signed(t.n)+2+Signed(g)+Signed(G)-Signed(j)*Signed(s)/2;
        answer=mod(answer+project(packet,p,t.b,offset,M,error),M);
        ++stats.packets;
        stats.blocks+=count;
    }
    return answer;
}

template<class Measure>
static std::string extract_with(Index position,Index width,Index initial,Stats& stats,Measure pass) {
    if(!position || position>100000000 || !width || width>1000 || initial<4 || initial>65536)
        throw std::invalid_argument("require 1<=N<=100000000, 1<=width<=1000, 4<=guard<=65536");
    const Plan t(position-1+width);
    const RadixPower p(t.n,t.b);
    stats.base=t.b; stats.powers=p.count(); stats.step=t.s;
    mpz_class cells,boundary,answer;
    mpz_ui_pow_ui(cells.get_mpz_t(),10,width);
    Index g=0,G=initial;
    while(true) {
        ++stats.passes; stats.guard=G;
        const mpz_class C=mpz_class(1)<<G;
        const mpz_class M=g?C:C*cells;
        Large units=0;
        const mpz_class x=pass(t,p,g,G,width,M,units,stats);
        const mpz_class error=(mpz_class(static_cast<Index>(units>>32))<<32)+static_cast<Index>(units&0xffffffffULL);
        const mpz_class r=mod(x,C);
        const Index margin=length(units)+3;
        if(G<=margin) { G=std::max<Index>(t.b,margin+16); continue; }
        if(r>error && C-r>error) {
            if(!g) answer=x>>G;
            else {
                if(abs(2*r-C)<=2*error) throw std::logic_error("magnified boundary invariant");
                answer=mod(boundary-(2*r>C?1:0),cells);
            }
            break;
        }
        if(!g) boundary=mod((x>>G)+(C-r<=error?1:0),cells);
        const Large next=Large(g)+G-margin;
        if(next>900000000) throw std::overflow_error("guard offset limit");
        g=static_cast<Index>(next);
        ++stats.magnifications;
        G=std::max<Index>(t.b,96);
    }
    const auto text=answer.get_str();
    return std::string(width-text.size(),'0')+text;
}

#ifdef GAUSSIAN_SHARED
#include "decimal_gaussian_packets.hpp"
#endif
static std::string extract(Index position,Index width,Index initial,Stats& stats) {
#ifdef GAUSSIAN_SHARED
    return extract_with(position,width,initial,stats,shared_measure);
#else
    return extract_with(position,width,initial,stats,measure);
#endif
}
} // namespace band

#ifndef BAND_TEST
static unsigned long read_index(const std::string& s) {
    if(s.empty() || s.find_first_not_of("0123456789")!=std::string::npos)
        throw std::invalid_argument("expected an unsigned decimal integer");
    return std::stoul(s);
}
int main(int argc,char **argv) {
    try {
        if(argc<2 || argc>4) throw std::invalid_argument("usage: extract_band N [width [guard]]");
        const auto n=read_index(argv[1]),width=argc>=3?read_index(argv[2]):12UL;
        const auto guard=argc>=4?read_index(argv[3]):96UL;
        using Clock=std::chrono::steady_clock;
        const auto start=Clock::now();
        band::Stats stats;
        const auto result=band::extract(n,width,guard,stats);
        const double ms=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
        std::cout<<result<<"\n";
        std::cerr<<std::fixed<<std::setprecision(4)<<"compute_ms="<<ms
          <<" passes="<<stats.passes<<" magnifications="<<stats.magnifications<<" last_guard="<<stats.guard
          <<" block_width="<<stats.step<<" power_bits="<<stats.base
          <<" power_chunks="<<stats.powers<<" packets="<<stats.packets
          <<" shared_bands="<<stats.shared_bands
          <<" blocks="<<stats.blocks<<" restored="<<stats.restored
          <<" cleared_rows="<<stats.rows<<" max_packet_den_bits="<<stats.maxden<<"\n";
        return 0;
    }catch(const std::exception& ex) {std::cerr<<ex.what()<<"\n";return 2;}
}
#endif
