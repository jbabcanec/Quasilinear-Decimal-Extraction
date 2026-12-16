// Certified direct decimal windows with a shared denominator split.
// g++ -std=c++17 -O3 -march=native -Wall -Wextra decimal_extract_cyclotomic_split.cpp -lgmpxx -lgmp -o extract_cyclotomic_split.exe
//
// (5+i)^2 (11+i) (97+30i) = 20618 (1+i) and the angle sum is in (0,1).
// The roots of X^2+3iX-3 have modulus sqrt(3), arguments -pi/3, -2pi/3.
// Expanding the logarithms of 10+2i, 11+i and 10^2+3i*10-3 gives
// pi/4 = sum s_m/(m 10^m), where
// s_m = 2 Im((2i)^m) - Im((-1-i)^m) + [m odd] chi_{-3}(m) 3^((m+1)/2).
// See validation/cyclotomic_split_2026-12-14.md for the split and bounds.
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Word=std::uint64_t;
using Wide=unsigned __int128;
using Index=unsigned long;
using Z=mpz_class;
using Clock=std::chrono::steady_clock;
constexpr Index limit=500000000, guard_limit=1000000;
constexpr int phase[]={0,1,-1,1,0,-1,1,-1};

Z power(Index base,Index exponent) {
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(),base,exponent);
    return z;
}

#include "decimal_cyclotomic_core.hpp"

// For squared root modulus b take b_log >= 100000 log2 b. The exact
// inequalities 10^100000>2^332192 and 3^100000<2^158497 give
// (M+1-n) log2 10 - (M+1) log2(sqrt(b)) > G+6.
Index cutoff(Index n,Index G,Word b_log) {
    return n+static_cast<Index>((b_log*n+200000ULL*(G+6))/(664384-b_log));
}

struct Mod {
    Word m,reciprocal;
    explicit Mod(Word value):m(value),reciprocal(UINT64_MAX/value) {}
    Word reduce(Word x)const {
        // The estimated quotient differs by at most one, also for even m.
        const Word q=static_cast<Word>((static_cast<Wide>(x)*reciprocal)>>64);
        const Word r=x-q*m;
        return r>=m ? r-m : r;
    }
    Word pow(Word x,Index k)const {
        Word y=1;
        while(k) {
            if(k&1)y=reduce(x*y);
            k>>=1;
            if(k)x=reduce(x*x);
        }
        return y;
    }
};

Index word_residue(Index n,Index m) {
    const Mod p(m);
    const Word y=p.pow(2,m/2);
    Word s=phase[m%8]>0 ? y : m-y;
    if(m&1) {
        const Word x=p.reduce(4*y*y); // 2^(m+1), m<2^29
        s+=m%4==1 ? x : m-x;
        if(m%3) {
            const Word z=p.pow(3,(m+1)/2);
            s+=m%3==1 ? z : m-z;
        }
    }
    return static_cast<Index>(p.reduce(p.reduce(4*s)*p.pow(10,n-m)));
}

struct Stats {
    Index passes=0,guard=0,word_terms=0,core_terms=0,m5=0,m11=0,m3=0;
    double word=0,core=0;
};

Z words(Index n,Index G,Stats& stats) {
    Z acc=0,piece;
    Wide narrow=0;
    stats.word_terms=0;
    for(Index m=2;m<=n;++m) {
        if(m%4==0)continue;
        const Index v=word_residue(n,m);
        ++stats.word_terms;
        // v and the number of terms are below 2^29. Both the shifted
        // numerator and the sum of 96-bit floors therefore fit.
        if(G<=96)narrow+=(static_cast<Wide>(v)<<G)/m;
        else {
            mpz_set_ui(piece.get_mpz_t(),v);
            piece<<=G;
            mpz_fdiv_q_ui(piece.get_mpz_t(),piece.get_mpz_t(),m);
            acc+=piece;
        }
    }
    if(G<=96)mpz_import(acc.get_mpz_t(),1,1,sizeof(narrow),0,0,&narrow);
    return acc;
}

std::string extract(Index position,Index initial,Stats& stats) {
    const Index n=position-1;
    const Z scale=power(10,12);
    for(Index G=initial;G<=guard_limit;G*=2) {
        ++stats.passes;
        stats.guard=G;
        stats.m5=cutoff(n,G,200000);
        stats.m11=cutoff(n,G,100000);
        stats.m3=cutoff(n,G,158497);
        auto t=Clock::now();
        Z acc=words(n,G,stats);
        stats.word+=std::chrono::duration<double>(Clock::now()-t).count();
        t=Clock::now();
        const Core tree(n,stats.m5,stats.m11,stats.m3);
        stats.core_terms=tree.count(n+1,tree.end,1);
        acc+=tree.evaluate(G);
        stats.core+=std::chrono::duration<double>(Clock::now()-t).count();
        mpz_fdiv_r_2exp(acc.get_mpz_t(),acc.get_mpz_t(),G);
        const Z scaled=acc*scale;
        const Z digit=scaled>>G;
        const Z rem=scaled-(digit<<G);
        // One floor for each early word, one for the entire split, and
        // less than one guard unit for the three omitted tails together.
        const Z margin=scale*(stats.word_terms+2);
        if(rem>margin && (Z(1)<<G)-rem>margin) {
            const auto text=digit.get_str();
            return std::string(12-text.size(),'0')+text;
        }
    }
    throw std::runtime_error("ambiguous decimal cell at guard limit");
}

Index number(const std::string& text,Index low,Index high,const char* error) {
    Word value=0;
    if(text.empty())throw std::invalid_argument(error);
    for(char c:text) {
        if(c<'0' || c>'9')throw std::invalid_argument(error);
        value=10*value+static_cast<Word>(c-'0');
        if(value>high)throw std::invalid_argument(error);
    }
    if(value<low)throw std::invalid_argument(error);
    return static_cast<Index>(value);
}
} // namespace

int main(int argc,char** argv) {
    try {
        if(argc<2 || argc>4)
            throw std::invalid_argument("usage: extract_cyclotomic_split POSITION [--guard=G] [--timing]");
        const Index position=number(argv[1],1,limit,"position outside 1..500000000");
        Index guard=96;
        bool timing=false,custom=false;
        for(int j=2;j<argc;++j) {
            const std::string arg=argv[j];
            if(arg=="--timing" && !timing)timing=true;
            else if(arg.rfind("--guard=",0)==0 && !custom) {
                guard=number(arg.substr(8),8,guard_limit,"guard outside 8..1000000");
                custom=true;
            } else throw std::invalid_argument("unknown or repeated option");
        }
        Stats s;
        const auto start=Clock::now();
        const auto result=extract(position,guard,s);
        const double seconds=std::chrono::duration<double>(Clock::now()-start).count();
        std::cout<<result<<'\n';
        if(timing) {
            std::cerr<<"{\"engine\":\"cyclotomic-split\",\"N\":"<<position<<",\"certified\":true"
                     <<",\"guard\":"<<s.guard<<",\"passes\":"<<s.passes
                     <<",\"word_terms\":"<<s.word_terms<<",\"core_terms\":"<<s.core_terms
                     <<",\"cutoffs\":["<<s.m5<<','<<s.m11<<','<<s.m3<<']'
                     <<",\"word\":"<<s.word<<",\"core\":"<<s.core
                     <<",\"total\":"<<seconds<<"}\n";
        }
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
