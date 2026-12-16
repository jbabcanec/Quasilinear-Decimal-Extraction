/* Cached-operand companion to Rapid's ordinary FLINT 3.6.0 convolution.
   FLINT portions copyright Daniel Schultz (2022), LGPL-3.0-or-later.
   Compile this in place of tmp/cm_fft.c, alongside decimal_sprint_quotient.c. */
#include "tmp/sw_fft.c"

/* In prepare mode (r == NULL) multiply the spectrum by the normalization
   scalar. In product mode each point uses this pre-scaled read-only r.
   The same FLINT bounds as in points() apply, with the factors exchanged. */
static inline void sprint_points(const sd_fft_ctx_t q, double *restrict a,
                                 const double *restrict r, ulong scale, ulong n) {
    const vec8d p=vec8d_set_d(q->p), pinv=vec8d_set_d(q->pinv);
    if(!r) {
        const vec8d s=vec8d_set_d(vec1d_reduce_0n_to_pmhn((slong)scale,q->p));
        for(ulong i=0;i<n;i+=8) {
            const vec8d x=vec8d_load_aligned(a+i);
            vec8d_store_aligned(a+i,vec8d_mulmod(x,s,p,pinv));
        }
    } else {
        for(ulong i=0;i<n;i+=8) {
            const vec8d x=vec8d_load_aligned(a+i),y=vec8d_load_aligned(r+i);
            vec8d_store_aligned(a+i,vec8d_mulmod(y,x,p,pinv));
        }
    }
}

void sprint_spectrum(sd_fft_ctx_t q, double *a, const double *r, ulong scale,
                     ulong depth, ulong in, ulong trunc) {
    /* A consumer always has the same depth as the producer, but needs
       only a prefix of the bit-reversed points. All lengths are rounded
       to BLK_SZ. Small and very short transforms use FLINT's own split. */
    const ulong k=depth-LG_BLK_SZ;
    const ulong k2=n_min(6,(k+2)/2),k1=k-k2,l2=n_pow2(k2);
    const ulong z=trunc/BLK_SZ,ai=in/BLK_SZ;
#ifndef SPRINT_SEPARATE_ROWS
    if(depth<=14 || z<l2)
#endif
    {
        sd_fft_trunc(q,a,depth,in,trunc);
        sprint_points(q,a,r,scale,trunc);
        if(r)sd_ifft_trunc(q,a,depth,trunc);
        return;
    }
    sd_fft_ctx_fit_depth(q,depth);
    columns(q,a,ai,z,k1,k2);
    const ulong n1=z>>k2,n2=z&(l2-1);
    for(ulong j=0;j<n1+(n2!=0);++j) {
        const ulong index=BLK_SZ*l2*j,out=j<n1?l2:n2;
        sd_fft_trunc_internal(q,a+index,k2,j,n_min(ai,l2),out);
        sprint_points(q,a+index,r?r+index:NULL,scale,out*BLK_SZ);
        if(r && j<n1)sd_ifft_no_trunc_internal(q,a+index,k2,j);
    }
    if(!r)return;
    /* The partial inverse row needs the right-hand column inverses
       first. This is the same schedule as next_convolve. */
    for(ulong i=n2;i<l2;++i)
        sd_ifft_trunc_block(q,a+BLK_SZ*i,l2,k1,0,n1,n1,n2!=0);
    if(n2) {
        sd_ifft_trunc_internal(q,a+BLK_SZ*l2*n1,k2,n1,l2,n2,0);
        for(ulong i=0;i<n2;++i)
            sd_ifft_trunc_block(q,a+BLK_SZ*i,l2,k1,0,n1+1,n1+1,0);
    }
}

