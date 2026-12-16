// Exact regression for decimal_window_split.hpp. No pi digits or decimal
// conversion are needed. Compile from the project root with -I. -DUSE_FLINT.
#include <future>
#define main three_term_reference_main
#include "decimal_extract_three_term.cpp"
#undef main

namespace hyperwin {
#include "decimal_window_split.hpp"
#include "decimal_window_edges.hpp"
}

namespace {
using Word=unsigned long;

// A direct multinomial Horner sum with denominator 640320^(3k).
// Keep the factorial ratio in its original six-factor form, independent
// of the production three-factor recurrence and the splitting tree.
struct Reference {
    mpz_class multinomial=1, numerator=13591409, radix;
    Word k=0;

    Reference() { mpz_ui_pow_ui(radix.get_mpz_t(),640320,3); }

    void advance(Word n) {
        for(;k<n;) {
            ++k;
            mpz_class top=1,bottom=1;
            for(Word j=0;j<6;++j) top*=6*k-j;
            for(Word j=0;j<3;++j) {
                bottom*=3*k-j;
                bottom*=k;
            }
            multinomial*=top;
            mpz_divexact(multinomial.get_mpz_t(),multinomial.get_mpz_t(),bottom.get_mpz_t());
            mpz_class coefficient=545140134;
            coefficient*=k;
            coefficient+=13591409;
            numerator*=radix;
            if(k&1) numerator-=multinomial*coefficient;
            else numerator+=multinomial*coefficient;
        }
    }
};

Word factorial_valuation(Word k,Word p) {
    Word v=0;
    while(k) { k/=p; v+=k; }
    return v;
}

// Including k=0 means the requested term count K is n+1.
std::vector<Word> endpoints() {
    std::vector<Word> ns;
    for(Word n=0;n<=193;++n) ns.push_back(n);
    auto adjacent=[&](Word n) {
        ns.push_back(n-1); ns.push_back(n); ns.push_back(n+1);
    };
    for(Word p:{2UL,3UL,5UL,7UL,11UL,13UL,17UL,19UL,23UL,29UL})
        for(Word q=p;q<=19683;q*=p) adjacent(q);
    for(Word n:{320UL,448UL,768UL,1536UL,3072UL,6144UL,12288UL,16384UL})
        adjacent(n);
    // Odd widths produce a single leftmost term in a tile. Include
    // cases where this term has the coincident cancellation at 5.
    for(Word n:{257UL,259UL,265UL,289UL,301UL}) adjacent(64*n);
    std::sort(ns.begin(),ns.end());
    ns.erase(std::unique(ns.begin(),ns.end()),ns.end());
    return ns;
}
}

int main() {
    try {
        speed_mode=true;
        flint_set_num_threads(4);
        workers().grow(4);
        bool rejected=false;
        try { (void)hyperwin::split_series(0,1); }
        catch(const std::invalid_argument&) { rejected=true; }
        if(!rejected) throw std::runtime_error("K=0 was accepted");

        Reference ref;
        const auto ns=endpoints();
        unsigned checks=0,overlap=0,edges=0;
        for(const Word n:ns) {
            ref.advance(n);
            mpz_class denominator,scale;
            mpz_ui_pow_ui(denominator.get_mpz_t(),640320,3*n);
            // Check the exact pair as well as the rational value. Relative
            // to 640320^(3n) the production denominator has 24^n removed,
            // then gains back the 2-part of (n!)^3 and 3-part of (n!)^2.
            mpz_ui_pow_ui(scale.get_mpz_t(),3,n-2*factorial_valuation(n,3));
            scale<<=3*(n-factorial_valuation(n,2));
            for(unsigned threads:{1u,4u}) {
                auto got=hyperwin::split_series(n+1,threads);
                if(got.q<=0 || got.q*scale!=denominator || got.t*scale!=ref.numerator) {
                    std::cerr<<"Exact split mismatch at K="<<n+1
                             <<", threads="<<threads<<"\n";
                    return 1;
                }
                ++checks;
                if(threads==4 && n>=16384) ++overlap;
            }
            const auto edge=hyperwin::split_series_edges(n+1,4);
            if(edge.q*scale!=denominator || edge.t*scale!=ref.numerator) {
                std::cerr<<"Edge mismatch at K="<<n+1<<"\n";
                return 1;
            }
            ++checks;
            if(n>=16384) ++edges;
        }
        std::cout<<"PASS "<<checks<<" exact T/Q checks over "<<ns.size()
                 <<" term counts, threads=1,4, max K="<<ns.back()+1
                 <<", overlap cases="<<overlap<<", edge cases="<<edges<<", K=0 rejected\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
