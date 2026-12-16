// Chudnovsky by binary splitting on GMP: a same-library reference for timing.
// Prints the 12 decimal digits of pi starting at position N after the point.
// Plain P/Q/T recursion, one integer square root, one division. No prime
// factor sharing, so tuned Chudnovsky codes are faster than this one.
// With par_depth > 0 the top par_depth levels of the recursion run their two
// halves and their four products on separate threads, and the square root
// runs alongside the splitting. GMP itself stays single-threaded.
#include <gmpxx.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <future>
#include <string>
#include <cstring>
#include <cstddef>

// The same small-block allocator as the extractor, so that both sides of the
// comparison pay the same price for small GMP numbers.
#ifndef NO_LIMB_POOL
// Small GMP allocations (up to 1024 bytes) come from per-thread free lists
// by size class; larger ones go to malloc. GMP passes the old size to its
// free and realloc hooks, so a block returns to the list of whichever thread
// frees it. Chunks are never returned to the system. The installer is the
// first static object of this file, so no GMP memory predates it.
namespace limb_pool {
static constexpr std::size_t quantum=16,largest=1024,classes=largest/quantum+1;
struct Local { void* head[classes]; char* cursor; char* end; };
static thread_local Local local{};
static inline std::size_t class_of(std::size_t n) { return n ? (n+quantum-1)/quantum : 1; }
static void* take(std::size_t n) {
    if(n>largest) { void* p=std::malloc(n); if(!p) std::abort(); return p; }
    const std::size_t c=class_of(n);
    Local& l=local;
    if(void* p=l.head[c]) { l.head[c]=*static_cast<void**>(p); return p; }
    const std::size_t size=c*quantum;
    if(static_cast<std::size_t>(l.end-l.cursor)<size) {
        const std::size_t chunk=std::size_t(1)<<20;
        l.cursor=static_cast<char*>(std::malloc(chunk));
        if(!l.cursor) std::abort();
        l.end=l.cursor+chunk;
    }
    void* p=l.cursor; l.cursor+=size; return p;
}
static void give(void* p,std::size_t n) {
    if(n>largest) { std::free(p); return; }
    const std::size_t c=class_of(n);
    *static_cast<void**>(p)=local.head[c]; local.head[c]=p;
}
static void* resize(void* p,std::size_t before,std::size_t after) {
    if(before<=largest && after<=largest && class_of(before)==class_of(after)) return p;
    if(before>largest && after>largest) { void* q=std::realloc(p,after); if(!q) std::abort(); return q; }
    void* q=take(after);
    std::memcpy(q,p,before<after ? before : after);
    give(p,before);
    return q;
}
struct Install { Install() { mp_set_memory_functions(take,resize,give); } };
static Install install;
}
#endif

struct PQT { mpz_class P, Q, T; };

static const unsigned long long C3_24 = 10939058860032000ULL; // 640320^3 / 24

static void bs(unsigned long a, unsigned long b, PQT& r, int par_depth) {
    if (b - a == 1) {
        if (a == 0) { r.P = 1; r.Q = 1; }
        else {
            r.P = (unsigned long)(6 * a - 5);
            r.P *= (unsigned long)(2 * a - 1);
            r.P *= (unsigned long)(6 * a - 1);
            mpz_class c; mpz_import(c.get_mpz_t(), 1, 1, sizeof(C3_24), 0, 0, &C3_24);
            r.Q = (unsigned long)a; r.Q *= (unsigned long)a; r.Q *= (unsigned long)a; r.Q *= c;
        }
        mpz_class lin = 545140134UL; lin *= (unsigned long)a; lin += 13591409UL;
        r.T = r.P * lin;
        if (a & 1) r.T = -r.T;
        return;
    }
    unsigned long m = a + (b - a) / 2;
    PQT x, y;
    if (par_depth > 0) {
        auto fut = std::async(std::launch::async, [&] { bs(a, m, x, par_depth - 1); });
        bs(m, b, y, par_depth - 1);
        fut.get();
    } else {
        bs(a, m, x, 0);
        bs(m, b, y, 0);
    }
    if (par_depth > 0) {
        mpz_class t1, t2;
        auto fp = std::async(std::launch::async, [&] { r.P = x.P * y.P; });
        auto fq = std::async(std::launch::async, [&] { r.Q = x.Q * y.Q; });
        auto ft = std::async(std::launch::async, [&] { t1 = y.Q * x.T; });
        t2 = x.P * y.T;
        fp.get(); fq.get(); ft.get();
        r.T = t1 + t2;
    } else {
        r.P = x.P * y.P;
        r.Q = x.Q * y.Q;
        r.T = y.Q * x.T + x.P * y.T;
    }
}

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: chudnovsky_gmp_reference N [par_depth]\n"); return 2; }
    unsigned long N = std::strtoul(argv[1], nullptr, 10);
    int par_depth = argc > 2 ? std::atoi(argv[2]) : 0;
    unsigned long D = N + 20;                       // working decimal digits
    unsigned long terms = (unsigned long)(D / 14.181647462725477) + 2;
    auto t0 = std::chrono::steady_clock::now();
    mpz_class s;
    auto root = [&] {
        mpz_class ten; mpz_ui_pow_ui(ten.get_mpz_t(), 10, D);
        s = ten * ten * 10005; mpz_sqrt(s.get_mpz_t(), s.get_mpz_t());
    };
    std::future<void> root_job;
    if (par_depth > 0) root_job = std::async(std::launch::async, root);
    PQT r; bs(0, terms, r, par_depth);
    auto t1 = std::chrono::steady_clock::now();
    if (par_depth > 0) root_job.get(); else root();
    auto t2 = std::chrono::steady_clock::now();
    mpz_class num = r.Q * 426880; num *= s;
    mpz_class pi; mpz_fdiv_q(pi.get_mpz_t(), num.get_mpz_t(), r.T.get_mpz_t());
    auto t3 = std::chrono::steady_clock::now();
    // pi = floor(pi * 10^D); digits N..N+11 after the point
    mpz_class cut; mpz_ui_pow_ui(cut.get_mpz_t(), 10, D - (N + 11));
    mpz_class w = pi / cut; mpz_class mod; mpz_ui_pow_ui(mod.get_mpz_t(), 10, 12);
    w %= mod;
    auto sec = [](auto a, auto b) { return std::chrono::duration<double>(b - a).count(); };
    std::string ws = w.get_str(); while (ws.size() < 12) ws = "0" + ws;
    std::printf("%s\n", ws.c_str());
    std::printf("{\"engine\":\"chudnovsky-gmp\",\"N\":%lu,\"par_depth\":%d,\"terms\":%lu,\"split\":%.4f,\"sqrt\":%.4f,\"divide\":%.4f,\"total\":%.4f}\n",
                N, par_depth, terms, sec(t0, t1), sec(t1, t2), sec(t2, t3), sec(t0, t3));
    return 0;
}
