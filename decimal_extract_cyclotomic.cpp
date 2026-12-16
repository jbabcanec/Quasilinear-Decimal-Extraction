// A direct decimal window proof of concept using one index and three weights.
// Build with g++ -std=c++17 -O3 -march=native -Wall -Wextra
// decimal_extract_cyclotomic.cpp -lgmpxx -lgmp -o extract_cyclotomic.exe
//
// (5+i)^2 (11+i) (97+30i) = 20618 (1+i). The three positive
// angles sum to less than one radian, so the branch is pi/4.
//
// For P(X)=X^2+3iX-3 the roots have modulus sqrt(3) and arguments
// -pi/3 and -2pi/3. Expanding log(P(10)/100) by its two roots gives
// atan(30/97) = sum_{k>=0} (27/10^6)^k
//                  * (3/(10(6k+1)) - 27/(10^5(6k+5))).
// Expand the two remaining angles at 10 using 10+2i and 11+i.
// Then pi/4 = sum_{m>=1} s_m/(m 10^m), with
// s_m = 2 Im((2i)^m) - Im((-1-i)^m)
//       + [m odd] chi_{-3}(m) 3^((m+1)/2).
// All weights vanish at multiples of four. No earlier pi digits are used.
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using Word = std::uint64_t;
using Index = unsigned long;
using Z = mpz_class;
constexpr Index limit = 100000;
constexpr int phase[] = {0,1,-1,1,0,-1,1,-1};

Z power(Index base, Index exponent) {
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(),base,exponent);
    return z;
}

// The three weights have bounds c (sqrt(b))^m for (b,c) equal to
// (4,2), (2,1), (3,2). Even after dropping 1/m their geometric tails
// have ratio <= 1/5. Including the outside 4, enforce
//   5 c 10^n (sqrt(b)/10)^(M+1) < 2^(-G-2)
// by squaring. The three omitted tails together cost < 1 guard unit.
Index cutoff(Index n, Index G, Index b, Index c) {
    const Z bound = Z(25*c*c) << (2*G+4);
    auto enough = [&](Index M) {
        return bound*power(b,M+1) < power(100,M+1-n);
    };
    Index lo=n, hi=2*n+G+100;
    if(!enough(hi)) throw std::logic_error("tail bound failed");
    while(hi-lo>1) {
        const Index mid=lo+(hi-lo)/2;
        if(enough(mid)) hi=mid;
        else lo=mid;
    }
    return hi;
}

Word powmod(Word x, Index k, Word m) {
    Word a=1;
    while(k) {
        if(k&1) a=a*x%m;
        k>>=1;
        if(k) x=x*x%m;
    }
    return a;
}

// m<=n, so the only denominator is m. In this prototype m<=100000,
// and all modular products fit in a 64-bit word.
Index word_residue(Index n, Index m) {
    const Word y=powmod(2,m/2,m);
    Word s=phase[m%8]>0 ? y : m-y;
    if(m&1) {
        const Word x=4*y*y%m; // 2^(m+1) for odd m
        s+=m%4==1 ? x : m-x;
        if(m%3) {
            const Word z=powmod(3,(m+1)/2,m);
            s+=m%3==1 ? z : m-z;
        }
    }
    return static_cast<Index>((4*s%m)*powmod(10,n-m,m)%m);
}

struct Stats {
    Index passes=0, guard=0, word=0, core=0, m5=0, m11=0, m3=0;
};

std::string extract(Index position, Stats& stats) {
    const Index n=position-1;
    const Z scale=power(10,12);
    for(Index G=96; G<=1000000; G*=2) {
        ++stats.passes;
        stats.guard=G;
        stats.word=stats.core=0;
        stats.m5=cutoff(n,G,4,2);
        stats.m11=cutoff(n,G,2,1);
        stats.m3=cutoff(n,G,3,2);
        const Index end=std::max({stats.m5,stats.m11,stats.m3});
        const Z unit=Z(1)<<G;
        Z acc=0, piece;
        for(Index m=2;m<=n;++m) {
            if(m%4==0) continue;
            const Index value=word_residue(n,m);
            piece=unit*value;
            mpz_fdiv_q_ui(piece.get_mpz_t(),piece.get_mpz_t(),m);
            acc+=piece;
            ++stats.word;
        }
        // For m>n step the three powers, merge the signed weights, and
        // take one floor after reduction modulo the common denominator.
        Z x=Z(1)<<(n+1), y=Z(1)<<(n/2), z=power(3,(n+1)/2);
        Z decimal=1, denominator, s;
        for(Index m=n+1;m<=end;++m) {
            decimal*=10;
            x<<=1;
            if(m&1) z*=3;
            else y<<=1;
            if(m%4==0) continue;
            s=0;
            if((m&1) && m<=stats.m5) {
                if(m%4==1) s+=x;
                else s-=x;
            }
            if(m<=stats.m11) {
                if(phase[m%8]>0) s+=y;
                else s-=y;
            }
            if((m&1) && m<=stats.m3) {
                if(m%3==1) s+=z;
                else if(m%3==2) s-=z;
            }
            if(s==0) continue;
            denominator=decimal*m;
            s<<=2;
            mpz_fdiv_r(piece.get_mpz_t(),s.get_mpz_t(),denominator.get_mpz_t());
            piece<<=G;
            mpz_fdiv_q(piece.get_mpz_t(),piece.get_mpz_t(),denominator.get_mpz_t());
            acc+=piece;
            ++stats.core;
        }
        mpz_fdiv_r_2exp(acc.get_mpz_t(),acc.get_mpz_t(),G);
        const Z scaled=acc*scale;
        const Z digit=scaled>>G;
        const Z rem=scaled-(digit<<G);
        const Z margin=scale*(stats.word+stats.core+1);
        if(rem>margin && unit-rem>margin) {
            const std::string text=digit.get_str();
            return std::string(12-text.size(),'0')+text;
        }
    }
    throw std::runtime_error("ambiguous decimal cell at guard limit");
}
} // namespace

int main(int argc,char** argv) {
    try {
        if(argc<2 || argc>3 || (argc==3 && std::string(argv[2])!="--timing"))
            throw std::invalid_argument("usage: extract_cyclotomic POSITION [--timing]");
        Index n=0;
        for(char c:std::string(argv[1])) {
            if(c<'0' || c>'9') throw std::invalid_argument("expected a decimal position");
            n=10*n+static_cast<Index>(c-'0');
            if(n>limit) break;
        }
        if(n<1 || n>limit) throw std::invalid_argument("position outside 1..100000");
        Stats s;
        const auto t=std::chrono::steady_clock::now();
        const auto digits=extract(n,s);
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
        std::cout<<digits<<'\n';
        if(argc==3) {
            std::cerr<<"{\"engine\":\"cyclotomic\",\"N\":"<<n<<",\"certified\":true"
                     <<",\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
                     <<",\"word_terms\":"<<s.word<<",\"core_terms\":"<<s.core
                     <<",\"cutoffs\":["<<s.m5<<','<<s.m11<<','<<s.m3<<']'
                     <<",\"total\":"<<seconds<<"}\n";
        }
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
