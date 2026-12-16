"""Create isolated FLINT adapter sources for Rapid's pre-scaled products.

Run build_rapid.ps1 or build_compact.ps1 first to obtain the cm_ inputs.
Use the same C flags and libraries as build_rapid.ps1, substituting
tmp/sw_fft.c and tmp/sw_quotient.c for the original C translation units.
The generated FLINT portions retain their original LGPL-3.0-or-later license.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TMP = ROOT / "tmp"


def replace(text, before, after, count=1):
    if text.count(before) != count:
        raise RuntimeError(f"unexpected FLINT adapter at {before!r}")
    return text.replace(before, after, 1)


def generate():
    mpn = (TMP / "cm_mpn.c").read_text(encoding="utf-8")
    mpn = replace(mpn, "typedef struct {\n    to_ffts_func to_ffts;",
                  '#include "decimal_swift_radix.h"\n\n'
                  'typedef struct {\n    swift_kernel scaled;\n'
                  '    const swift_scale *scale;\n    to_ffts_func to_ffts;')
    mpn = replace(mpn, "    if (!X->squaring)\n    {\n        X->to_ffts(",
                  """    if (X->scaled) {
        X->scaled(X->ffts, X->bbuf, X->stride, X->b, X->bn, X->btrunc,
                  X->two_pow_tab, X->b_start_easy, X->b_stop_easy,
                  X->b_start_hard, X->b_stop_hard, X->scale);
    }
    else if (!X->squaring)
    {
        X->to_ffts(""")
    # Zero is reserved for the pre-scaled case. A co-prime is always
    # invertible. The separate cyclic and high-product adapters continue
    # using the ordinary conversion, indicated by their zeroed new fields.
    mpn = replace(mpn,
                  """        NMOD_RED2(m, X->cop >> (FLINT_BITS - X->depth), X->cop << X->depth, Q->mod);
        m = nmod_inv(m, Q->mod);
        next_convolve(""",
                  """        m = 0;
        if (X->cop) {
            NMOD_RED2(m, X->cop >> (FLINT_BITS - X->depth), X->cop << X->depth, Q->mod);
            m = nmod_inv(m, Q->mod);
        }
        next_convolve(""")
    mpn = replace(mpn, '#include "decimal_compact_scratch.h"',
                  """#define cpu_fft_init swift_base_init
#include "decimal_compact_scratch.h"
#undef cpu_fft_init
void cpu_fft_init(void) {
    swift_base_init();
    if (shared == custom) swift_init(shared);
}""")
    mpn = replace(mpn, "        wm = (mod_worker_struct*) worker_struct_buffer;",
                  """        swift_kernel scaled = !squaring && swift_ready && bn <= an &&
            depth < SD_FFT_CTX_W2TAB_SIZE ? swift_select(P.np, bits) : NULL;
        wm = (mod_worker_struct*) worker_struct_buffer;""")
    mpn = replace(mpn, "            X->to_ffts = P.to_ffts;",
                  """            X->scaled = scaled;
            X->scale = scaled ? &swift_table[P.np-4][depth] : NULL;
            X->to_ffts = P.to_ffts;""")
    mpn = replace(mpn, """            fft_worker_struct* X = wf + l;
            X->fctx = R->ffts + l;
            X->cop = *crt_data_co_prime_red""",
                  """            fft_worker_struct* X = wf + l;
            X->fctx = R->ffts + l;
            X->cop = scaled ? 0 : *crt_data_co_prime_red""")
    fft = (TMP / "cm_fft.c").read_text(encoding="utf-8")
    fft = replace(fft, "    for(ulong i=0;i<n;i+=8) {",
                  """    // A forward output is in (-2p,2p). Center u first so
    // u*v lies strictly within 2p^2 and the inverse gets |r|<p.
    if (!scale) {
        for (ulong i=0;i<n;i+=8) {
            const vec8d u=vec8d_reduce_to_pm1n(vec8d_load_aligned(a+i),p,inv);
            const vec8d v=vec8d_load_aligned(b+i);
            vec8d_store_aligned(a+i,vec8d_mulmod(u,v,p,inv));
        }
        return;
    }
    for(ulong i=0;i<n;i+=8) {""")
    cycle = replace((TMP / "cm_cycle.c").read_text(encoding="utf-8"),
                    '"tmp/cm_mpn.c"', '"tmp/sw_mpn.c"')
    quotient = replace((ROOT / "decimal_compact_quotient.c").read_text(encoding="utf-8"),
                       '"tmp/cm_cycle.c"', '"tmp/sw_cycle.c"')
    for stem, contents in (("mpn", mpn), ("fft", fft), ("cycle", cycle), ("quotient", quotient)):
        (TMP / f"sw_{stem}.c").write_bytes(contents.encode("utf-8"))


if __name__ == "__main__":
    generate()
