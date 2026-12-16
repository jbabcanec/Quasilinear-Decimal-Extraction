/* Fused forward/point/inverse rows for FLINT 3.6.0.
 * Includes FLINT by Daniel Schultz, licensed under LGPL-3.0-or-later. */
#include "tmp/cpu_sd_fft.c"
#undef VECNOP
#include "tmp/cpu_sd_ifft.c"
#undef N
#undef M

static inline void points(const sd_fft_ctx_t Q,double* a,double* b,
                          ulong scale,ulong n,int sq) {
    const vec8d s=vec8d_set_d(vec1d_reduce_0n_to_pmhn((slong)scale,Q->p));
    const vec8d p=vec8d_set_d(Q->p), inv=vec8d_set_d(Q->pinv);
    for(ulong i=0;i<n;i+=8) {
        vec8d u=vec8d_load_aligned(a+i),v=sq?u:vec8d_load_aligned(b+i);
        if (sq) {
            u=vec8d_mulmod(u,u,p,inv);
            u=vec8d_mulmod(u,s,p,inv);
        } else {
            u=vec8d_mulmod(u,s,p,inv);
            u=vec8d_mulmod(u,v,p,inv);
        }
        vec8d_store_aligned(a+i,u);
    }
}
static inline void columns(const sd_fft_ctx_t Q,double* x,ulong in,ulong out,ulong k1,ulong k2) {
    const ulong l2=n_pow2(k2), z1=in>>k2, z2=in&(l2-1);
    const ulong n1p=n_cdiv(out,l2),z2p=n_min(l2,in);
    for(ulong i=0;i<z2p;++i)
        sd_fft_trunc_block(Q,x+BLK_SZ*i,l2,k1,0,z1+(i<z2),n1p);
}
static void row(const sd_fft_ctx_t Q,double *a,double *b,
                ulong k2,ulong j,ulong ai,ulong bi,ulong out,ulong scale,int sq) {
    if(!sq)sd_fft_trunc_internal(Q,b,k2,j,bi,out);
    sd_fft_trunc_internal(Q,a,k2,j,ai,out);
    points(Q,a,b,scale,out*BLK_SZ,sq);
}
void next_convolve(sd_fft_ctx_t Q,double* a,double* b,ulong scale,
                   ulong L,ulong at,ulong bt,ulong zt,int sq) {
    // All lengths below are full 256-coefficient blocks. A small
    // transform already fits in cache. Skip the unused points at its end.
    if (L<=14) {
        if(!sq)sd_fft_trunc(Q,b,L,bt,zt);
        sd_fft_trunc(Q,a,L,at,zt);
        points(Q,a,b,scale,zt,sq);
        sd_ifft_trunc(Q,a,L,zt);
        return;
    }
    sd_fft_ctx_fit_depth(Q,L);
    const ulong k=L-LG_BLK_SZ;
    const ulong k2=n_min(6,(k+2)/2),k1=k-k2,l2=n_pow2(k2);
    const ulong z=zt/BLK_SZ,ai=at/BLK_SZ,bi=bt/BLK_SZ;
    const ulong n1=z>>k2,n2=z&(l2-1);
    if(!sq)columns(Q,b,bi,z,k1,k2);
    columns(Q,a,ai,z,k1,k2);
    // Finish both forward row transforms while their data are resident.
    // Undo full rows immediately. The partial row first needs the inverse
    // of the rightmost columns, as in FLINT's truncated inverse FFT.
    for(ulong j=0;j<n1+(n2!=0);++j) {
        const ulong index=BLK_SZ*l2*j;
        row(Q,a+index,sq?a+index:b+index,k2,j,n_min(ai,l2),n_min(bi,l2),
            j<n1?l2:n2,scale,sq);
        if(j<n1)sd_ifft_no_trunc_internal(Q,a+index,k2,j);
    }
    for(ulong i=n2;i<l2;++i)
        sd_ifft_trunc_block(Q,a+BLK_SZ*i,l2,k1,0,n1,n1,n2!=0);
    if(n2) {
        sd_ifft_trunc_internal(Q,a+BLK_SZ*l2*n1,k2,n1,l2,n2,0);
        for(ulong i=0;i<n2;++i)
            sd_ifft_trunc_block(Q,a+BLK_SZ*i,l2,k1,0,n1+1,n1+1,0);
    }
}
