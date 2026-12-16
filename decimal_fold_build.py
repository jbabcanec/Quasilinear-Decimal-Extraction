"""Keep the billion-position comparison reproducible while testing a shorter cycle."""
from pathlib import Path

root = Path(__file__).resolve().parent
tmp = root / "tmp"


def replace_one(text, pattern, replacement):
    if text.count(pattern) != 1:
        raise ValueError(pattern)
    return text.replace(pattern, replacement)


# Residue correction via E = v + j*(2^B-1). The extra bit range needed
# in j is h=b+4-B. Its reconstruction only needs h <= B and h <= shift.
# B/8 is a cost cutoff. 112 bits per coefficient fits a five-prime FFT.
factors = (root / "decimal_compact_factors.hpp").read_text(encoding="utf-8")
factors = replace_one(factors,
    'const u64 B=b>=188*2048 ? 188ULL<<(bits(b/188)-1) : 0;', '''
    u64 B=b>=188*2048 ? 188ULL<<(bits(b/188)-1) : 0;
    if(b>=112*2048) {
        const u64 candidate=112ULL<<(bits(b/112)-1);
        B=std::max(B,candidate);
    }''')
factors = replace_one(factors,"h>B/12", "h>B/8")
(tmp / "fold_factors.hpp").write_bytes(factors.encode())

# The root uses a segmented multiplication when the power exceeds the
# radix-188 span. If two balanced blocks fit a radix-136 transform,
# reserving six primes rather than eight saves a quarter of the floor.
# This is an arena placement hint. All requests still go through the
# shared live-interval list, and no transform size is forced.
main = (tmp / "billion_main.cpp").read_text(encoding="utf-8")
main = replace_one(main,'"decimal_compact_factors.hpp"', '"tmp/fold_factors.hpp"')
main = replace_one(main,'if(budget)delta::delta_reserve(128*delta::root_span(n));',
    '''const u64 span=delta::root_span(n), mroot=(P+2)/3+32;
        if(budget) {
            const u64 powerbits=(2321929*n+999999)/1000000;
            const bool six=powerbits+mroot>188*span &&
                (std::max(powerbits,2*mroot+24)+1)/2+mroot+1024<136*span;
            delta::delta_reserve((six?96:128)*span);
        }''')
main = replace_one(main,'            limb_pool::trim();','''            limb_pool::trim();
            compact_shrink(128*span);''')
finish = (root / "decimal_delta_finish.hpp").read_text(encoding="utf-8")
finish = replace_one(finish,'nfac::Spectrum inv;', 'folded::PositiveSpectrum inv;')
(tmp / "fold_finish.hpp").write_bytes(finish.encode())
main = replace_one(main, '#include "decimal_delta_finish.hpp"',
                   '#include "decimal_fold_spectrum.hpp"\n#include "tmp/fold_finish.hpp"')
(tmp / "fold_main.cpp").write_bytes(main.encode())
