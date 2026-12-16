// Fast arithmetic audit. All sieve bounds are local to a single cell.
#define HALVES_TEST
#include "../tmp/billion_main.cpp"

namespace {
using namespace halves;
static constexpr u64 limit = 1ULL<<27;

static void check(bool ok, const char* what, u64 l, u64 w, unsigned mask) {
    if (!ok) throw std::runtime_error(std::string(what)+" l="+std::to_string(l)
                +" width="+std::to_string(w)+" mask="+std::to_string(mask));
}

// Direct GMP evaluation of the unreduced group, one term at a time.
// No paired contraction, machine-word product, or cross-cancellation.
static PQT raw64(u64 l) {
    const mpz_class C = mpz_class(640320UL)*640320UL*640320UL/24;
    PQT z{1,1,0};
    for (u64 k=l+1; k<=l+64; ++k) {
        const mpz_class j = static_cast<unsigned long>(k);
        const mpz_class odd = j >> mpz_scan1(j.get_mpz_t(),0);
        z.p *= (6*j-5)*(2*j-1)*(6*j-1);
        z.q *= odd*odd*odd;
        z.t *= C*j*j*j;
        const mpz_class term = (13591409UL+545140134UL*j)*z.p;
        if (k & 1) z.t -= term;
        else z.t += term;
    }
    return z;
}

static void compare(const PQT& a, const PQT& b, u64 l, u64 w, unsigned mask) {
    // The rightmost P and leftmost Q may be omitted on outside spines.
    check(a.t==b.t,"T",l,w,mask);
    check((l&1) ? a.t>0 : a.t<0,"sign",l,w,mask);
    if (mask&1) check(a.p==b.p,"P",l,w,mask);
    if (mask&2) check(a.q==b.q,"odd Q",l,w,mask);
}
}

int main() {
    try {
        using namespace halves;
        speed_mode=true;
        flint_set_num_threads(1);
        cpu_fft_init();
        const auto primes = edge_split::sieve(512); // through 3072, not 6*l
        const rapid_leaf::Plan wide(512,primes,512);
        const edge_split::TilePlan ref(512);

        std::vector<u64> starts{0,1,2,5,31,63,64,65,511,4095,7000000,8380001};
        for (unsigned e=23; e<=27; ++e) {
            const u64 p=1ULL<<e;
            for (u64 gap : {513,512,257,129,66,65,64,63,32,2,1})
                starts.push_back(p-gap);
            starts.push_back(p);
            starts.push_back(p+1);
        }
        // Last leaf and ragged cell positions at the proposed upper limit.
        const u64 n=999999999, size=(3321929*n+999999)/1000000;
        for (u64 G : {8,96,4096}) {
            const u64 P=128*((size+2*G+16+127)/128)-G;
            const u64 K=1024*((100*(P+256)+4711*1024-1)/(4711*1024));
            for (u64 gap : {64,65,512,513}) starts.push_back(K-gap);
            starts.push_back(K-K/128);
        }

        unsigned normalized=0, raw=0;
        u64 peak=0;
        for (const auto l : starts) {
            if (l+64<limit) {
                const auto expected=raw64(l);
                peak=std::max(peak,bits(expected.t));
                for (unsigned mask=0; mask<4; ++mask) {
                    if (!l && (mask&2)) continue;
                    const u64 lo=l-((mask>>1)&1), hi=l+64+(mask&1);
                    compare(wide.chunk64(l,lo,hi),expected,l,64,mask);
                    ++raw;
                }
            }
            for (u64 w : {1,2,3,31,61,63,64,65,67,97,127,128,129,191,251,255,256,
                          257,293,383,509,511,512}) {
                const auto h=l+w;
                for (unsigned mask=0; mask<4; ++mask) {
                    if (!l && (mask&2)) continue;
                    const u64 lo=l-((mask>>1)&1), hi=h+(mask&1);
                    const auto expected=ref.tile<false>(l,h,lo,hi);
                    compare(wide.lower(l,h,lo,hi),expected,l,w,mask);
                    ++normalized;
                }
            }
        }
        if (peak<=134*64) throw std::runtime_error("did not exceed the old T buffer");
        std::cout<<"PASS "<<normalized<<" normalized intervals, "<<raw
                 <<" raw 64-term groups, max "<<peak<<" raw numerator bits\n";
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
