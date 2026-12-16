#include "../decimal_band_row.hpp"
#include <cstdlib>
#include <iostream>
#include <random>

void check(unsigned long A, unsigned long s) {
    mpq_class direct = 0;
    mpz_class re = 1, im = 0;
    for (unsigned long j = s; j; --j) {
        mpq_class t(im, A + j);
        t.canonicalize();
        direct += t;
        mpz_class next = re - im;
        im += re;
        re = std::move(next);
    }
    mpz_class num;
    mpz_mod(num.get_mpz_t(), direct.get_num_mpz_t(), direct.get_den_mpz_t());
    const auto f = band::residue(A, s);
    if (num != f.num || direct.get_den() != f.den) {
        std::cerr << "failed " << A << " " << s << ": " << num << "/" << direct.get_den()
                  << " vs " << f.num << "/" << f.den << "\n";
        std::exit(1);
    }
}
// Independent forward division by 1+i-x, using exact Gaussian integers.
std::vector<mpz_class> forward_row(unsigned long r) {
    std::vector<mpz_class> ans(r);
    mpz_class re = 0, im = 0, bin = 1;
    for (unsigned long h = 1; h < r; ++h) {
        bin *= r + 1 - h;
        bin /= h;
        if (h & 1) re += bin;
        else re -= bin;
        const mpz_class next = (re + im) / 2;
        im = (im - re) / 2;
        re = next;
        ans[h] = im;
    }
    return ans;
}

std::size_t check_row(unsigned long r, bool sparse, std::mt19937& rng) {
    const auto expected = forward_row(r);
    std::vector<band::Request> jobs;
    for (unsigned long h = 0; h < r; ++h) {
        if (sparse && h != 0 && h != r/2 && h != r-2) continue;
        for (auto p : {5UL, 101UL, 257UL, 1009UL, 65537UL, 1000000007UL, 4294967291UL}) {
            if (p <= r) continue;
            jobs.push_back({h,p});
            if (h % 5 == 0) jobs.push_back({h,p});
        }
    }
    std::shuffle(jobs.begin(), jobs.end(), rng);
    const auto before = jobs;
    band::coefficients(r, jobs);
    for (std::size_t i = 0; i < jobs.size(); ++i) {
        const auto& q = jobs[i];
        if (q.h != before[i].h || q.p != before[i].p ||
            q.value != mpz_fdiv_ui(expected[q.h].get_mpz_t(), q.p)) {
            std::cerr << "failed row " << r << " h=" << q.h << " p=" << q.p << "\n";
            std::exit(1);
        }
    }
    return jobs.size();
}

int main() {
    for (unsigned long a = 0; a <= 100; ++a)
        for (unsigned long s = 0; s <= 96; ++s) check(a, s);
    std::mt19937 rng(123);
    for (int j = 0; j < 100; ++j)
        check((rng() % 4000) * 8, (rng() % 128) * 8);
    check(300000, 8192);
    check(131064, 256);
    check(0, 8192);
    try {
        (void)band::residue(ULONG_MAX-7, 8);
        return 1;
    } catch (const std::overflow_error&) {}
    std::cout << "9900 exact residue checks and overflow rejection passed\n";
    std::size_t count = 0;
    for (unsigned long r = 4; r <= 128; r += 4)
        count += check_row(r, false, rng);
    for (unsigned long r : {256UL, 504UL, 1024UL, 4096UL})
        count += check_row(r, r > 1024, rng);
    std::vector<band::Request> jobs{{4, 7}};
    try {
        band::coefficients(4, jobs);
        return 1;
    } catch (const std::invalid_argument&) {}
    std::cout << count << " row checks and invalid-index rejection passed\n";
}
