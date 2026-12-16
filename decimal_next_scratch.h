#define cpu_fft_init default_fft_init
#include "decimal_cpu_scratch.h"
#undef cpu_fft_init

// Initialize the exact same prime set but bind our fast conversion
// functions to the profiles. Otherwise keep the system converter.
static mpn_ctx_t custom;
void cpu_fft_init(void) {
    if (shared) return;
    mpn_ctx_struct* original=get_default_mpn_ctx();
    for (ulong i=0;i<MPN_CTX_NCRTS;i++) {
        ulong p=original->ffts[i].mod.n;
        if ((p >> 50) || ((p-1)&(((ulong)1<<41)-1))) {
            shared=original;
            return;
        }
    }
    mpn_ctx_init(custom,original->ffts[0].mod.n);
    for (ulong i=0;i<MPN_CTX_NCRTS;i++) {
        if (original->ffts[i].mod.n!=custom->ffts[i].mod.n) {
            shared=original;
            return;
        }
    }
    shared=custom;
}
