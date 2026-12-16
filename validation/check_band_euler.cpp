#include "../decimal_band_euler.hpp"
#include <iostream>
#include <stdexcept>

using Word = unsigned long;

// Integrate individual powers of (1-x) by exact rational arithmetic.
static mpq_class reference(Word a, Word r) {
    mpq_class value = 0, beta(1, a + 1);
    for (Word k = 0; k < r; ++k) {
        if (k % 4 == 0) value -= beta;
        if (k % 4 == 2) value += beta;
        beta *= k + 1;
        beta /= a + k + 2;
    }
    return value;
}

int main() {
    Word tested = 0, shared = 0;
    auto check = [&](Word A, Word s, Word count, Word r, Word cutoff) {
        const Word before = shared;
        const auto rows = band::euler(A, s, count, r, cutoff, shared);
        if (rows.size() != count) throw std::runtime_error("Euler batch size");
        for (Word j = 0; j < count; ++j) {
            const auto v = reference(A + s * j, r);
            const auto& f = rows[j];
            if (f.den <= 0 || f.num * v.get_den() != f.den * v.get_num())
                throw std::runtime_error("Euler rational mismatch");
            ++tested;
        }
        return shared - before;
    };
    for (Word r = 4; r <= 256; r += 4) {
        check(2 * r, r, 2, r, 0);
        check(14 * r + 3, r + 4, 4, r, 0);
        check(31 * r - 1, r, 1, r, 0);
    }
    if (check(15000, 1100, 5, 1024, 0) < 2) return 1;
    if (check(15000, 1100, 5, 1024, 1024)) return 1;
    if (check(50000, 200, 2, 128, 0)) return 1;
    if (check(50000, 200, 0, 128, 0)) return 1;
    try {
        (void)band::euler(ULONG_MAX - 8, 8, 2, 4, 0, shared);
        return 1;
    } catch (const std::overflow_error&) {}
    std::cout << tested << " exact Euler fractions, " << shared << " shared modular rows passed\n";
}
