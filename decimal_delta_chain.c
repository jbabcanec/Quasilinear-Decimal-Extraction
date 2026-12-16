/* Build after decimal_delta_build.py. Its nfac_run handles a zero cut by
   starting CRT reconstruction at coefficient zero. */
#include "tmp/dl_quotient.c"

/* Exact unsigned product in f. The arrays must be disjoint; f has capacity
   fn+rn+1, r has rn limbs. A zero return leaves both arrays untouched.
   On success f[0..fn+rn) contains the product, and r is scratch. */
int delta_reuse(void *handle, mp_ptr f, ulong fn, mp_ptr r, ulong rn, ulong width) {
    if (!f || !r || f == r || rn < 8192 || fn < 512 || width < 512) return 0;

    /* Balance the blocks so the final block also meets the converter's
       minimum length, even for a width almost dividing fn. */
    const ulong count = 1 + (fn-1)/width, base = fn/count, extra = fn%count;
    if (base < 512) return 0;
    nfac_plan *plan = handle ? (nfac_plan*)handle : nfac_start(r, rn, base + (extra != 0));
    if (!plan || rn != plan->rn || base + (extra != 0) > plan->capacity) return 0;
    double *data = reserve_workspace(sizeof(double)*plan->stride*plan->prof->np);

    /* The chunks already consumed represent the product of the high part
       with the original multiplier. At each step only their bottom rn
       limbs overlap the next product. The cached transform replaces r, so
       those limbs can be protected there. nfac_run finishes *all* input
       conversions before any CRT write to the aliased destination. */
    ulong end = fn;
    for (ulong i = 0; i < count; ++i) {
        const ulong len = base + (i < extra), pos = end-len;
        if (i) memcpy(r, f+end, rn*sizeof(*r));
        nfac_run(plan, data, f+pos, len, len+rn, 0, f+pos);
        if (i && mpn_add_n(f+end, f+end, r, rn)) {
            /* The high product at this step has at most fn-pos+rn limbs. */
            if (mpn_add_1(f+end+rn, f+end+rn, fn-end, 1)) abort();
        }
        end = pos;
    }
    f[fn+rn] = 0;
    cpu_fft_release();
    if (!handle) nfac_stop(plan);
    return 1;
}

int delta_chain(mp_ptr f, ulong fn, mp_ptr r, ulong rn, ulong width) {
    return delta_reuse(NULL,f,fn,r,rn,width);
}
