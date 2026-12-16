/* Row-local FLINT 3.6.0 roots for the Sprint/Stride convolution adapters.
   FLINT portions copyright Daniel Schultz, LGPL-3.0-or-later. */
#define next_convolve delta_stock_convolve
#define sprint_spectrum delta_stock_spectrum
#include "decimal_sprint_fft.c"
#undef next_convolve
#undef sprint_spectrum
#include "nmod.h"
#include <string.h>

#ifndef DELTA_TABLE_DEPTH
#define DELTA_TABLE_DEPTH 16
#endif
#ifndef DELTA_ROW_BITS
#define DELTA_ROW_BITS 13
#endif
#if DELTA_TABLE_DEPTH < 15 || DELTA_ROW_BITS < 12 || DELTA_ROW_BITS > 14
#error "unsupported row-local FFT dimensions"
#endif

/* Write forward and mirrored rows from the lower bit-reversed table.
   Every product is recentered in [-p/2,p/2], exactly as in FLINT's
   sd_fft_ctx_fit_depth_with_lock(). */
static inline void delta_fill(double *restrict f, double *restrict r,
                              const double *restrict base, ulong n,
                              double a, double b, double p, double inv) {
    const vec8d va=vec8d_set_d(a), vb=vec8d_set_d(b);
    const vec8d vp=vec8d_set_d(p), vi=vec8d_set_d(inv);
    for(ulong i=0;i<n;i+=8) {
        const vec8d x=vec8d_load_aligned(base+i);
        vec8d_store_aligned(f+i,vec8d_reduce_pm1n_to_pmhn(vec8d_mulmod(x,va,vp,vi),vp));
        vec8d_store_aligned(r+i,vec8d_reduce_pm1n_to_pmhn(vec8d_mulmod(x,vb,vp,vi),vp));
    }
}

/* Descendants of a nonzero prefix j in a row are indexed by j*2^d+k.
   Reversing bits factors the table entry into W(j*2^d)*W(k). The inverse
   kernels also use the mirrored prefix whose reversed bits are 2^h-rev(j),
   h=bitlength(j). Renumber the prefix as 2: its two descendant ranges
   start at offsets 0 and 2^d of table d+2. Tables 0 and 1 stay unchanged.
   In particular the imaginary unit used by the radix-4 kernels is intact. */
static inline void delta_row_roots(const sd_fft_ctx_t q, sd_fft_ctx_t row,
                                   ulong j, ulong h) {
    const ulong order=n_trailing_zeros(q->mod.n-1);
    const ulong rev=n_revbin(j,h);
    const ulong shift=order-h-DELTA_ROW_BITS;
    const ulong root=q->primitive_2power_root;
    const ulong aw=nmod_pow_ui(root,rev<<shift,q->mod);
    const ulong bw=nmod_pow_ui(root,(n_pow2(h)-rev)<<shift,q->mod);
    double a=vec1d_reduce_0n_to_pmhn(aw,q->p);
    double b=vec1d_reduce_0n_to_pmhn(bw,q->p);
    for(ulong d=DELTA_ROW_BITS;d-->0;) {
        const ulong n=n_pow2(d);
        double *f=row->w2tab[d+2], *r=f+n;
        if(h+d<DELTA_TABLE_DEPTH) {
            const double *source=q->w2tab[h+d];
            memcpy(f,source+(j-n_pow2(h-1))*n,n*sizeof(double));
            memcpy(r,source+(n_pow2(h)-1-j)*n,n*sizeof(double));
        } else {
            /* Low table ranges are contiguous through the initial depth.
               The larger ranges are separately allocated by FLINT. */
            const ulong init=n_pow2(SD_FFT_CTX_W2TAB_INIT-1);
            delta_fill(f,r,q->w2tab[0],n_min(n,init),a,b,q->p,q->pinv);
            for(ulong k=SD_FFT_CTX_W2TAB_INIT;k<=d;k++) {
                const ulong off=n_pow2(k-1);
                delta_fill(f+off,r+off,q->w2tab[k],off,a,b,q->p,q->pinv);
            }
            a=vec1d_reduce_pm1n_to_pmhn(vec1d_mulmod(a,a,q->p,q->pinv),q->p);
            b=vec1d_reduce_pm1n_to_pmhn(vec1d_mulmod(b,b,q->p,q->pinv),q->p);
        }
    }
}

/* The local context is read only by the internal row routines. They
   never grow it or access its mutex. Its final partial row survives
   while the rightmost inverse columns use the original context. */
static void delta_transform(sd_fft_ctx_t q,double *a,double *b,
                            const double *spectrum,ulong scale,ulong depth,
                            ulong at,ulong bt,ulong zt,int square,int cached) {
    const ulong k2=DELTA_ROW_BITS-LG_BLK_SZ,k1=depth-DELTA_ROW_BITS;
    const ulong l2=n_pow2(k2),z=zt/BLK_SZ,ai=at/BLK_SZ,bi=bt/BLK_SZ;
    const ulong n1=z>>k2,n2=z&(l2-1);
    _Alignas(64) double buf[2U<<DELTA_ROW_BITS];
    sd_fft_ctx_t local;
    sd_fft_ctx_fit_depth(q,DELTA_TABLE_DEPTH);
    local->p=q->p;
    local->pinv=q->pinv;
    local->mod=q->mod;
    local->primitive_2power_root=q->primitive_2power_root;
    local->w2tab[0]=q->w2tab[0];
    local->w2tab[1]=q->w2tab[1];
    local->w2tab_depth=DELTA_ROW_BITS+2;
    for(ulong d=0;d<DELTA_ROW_BITS;d++)
        local->w2tab[d+2]=buf+n_pow2(d+1);
    if(!cached && !square) columns(q,b,bi,z,k1,k2);
    columns(q,a,ai,z,k1,k2);
    sd_fft_ctx_struct *ctx=q;
    ulong prefix=0;
    for(ulong j=0;j<n1+(n2!=0);++j) {
        const ulong h=n_nbits(j);
#ifdef DELTA_PAIR_ROWS
        ulong partner=0;
#endif
        ctx=q;
        prefix=j;
        if(h+DELTA_ROW_BITS>DELTA_TABLE_DEPTH) {
#ifdef DELTA_PAIR_ROWS
            /* The reflected prefix exchanges forward and inverse roots.
               Prefix 3 selects the other half of each local table. Full
               rows are independent after the column transforms. Leave
               a partial row last so its context survives the next pass. */
            if(j<n1) {
                const ulong mirror=3*n_pow2(h-1)-1-j;
                if(mirror<j) continue;
                if(mirror<n1) partner=mirror;
            }
#endif
            delta_row_roots(q,local,j,h);
            ctx=local;
            prefix=2;
        }
        const ulong index=BLK_SZ*l2*j,out=j<n1?l2:n2;
        if(cached) {
            sd_fft_trunc_internal(ctx,a+index,k2,prefix,n_min(ai,l2),out);
            sprint_points(ctx,a+index,spectrum?spectrum+index:NULL,scale,out*BLK_SZ);
        } else {
            row(ctx,a+index,square?a+index:b+index,k2,prefix,n_min(ai,l2),n_min(bi,l2),
                out,scale,square);
        }
        if((!cached || spectrum) && j<n1)
            sd_ifft_no_trunc_internal(ctx,a+index,k2,prefix);
#ifdef DELTA_PAIR_ROWS
        if(partner) {
            const ulong index2=BLK_SZ*l2*partner;
            if(cached) {
                sd_fft_trunc_internal(ctx,a+index2,k2,3,n_min(ai,l2),l2);
                sprint_points(ctx,a+index2,spectrum?spectrum+index2:NULL,scale,l2*BLK_SZ);
            } else {
                row(ctx,a+index2,square?a+index2:b+index2,k2,3,n_min(ai,l2),
                    n_min(bi,l2),l2,scale,square);
            }
            if(!cached || spectrum) sd_ifft_no_trunc_internal(ctx,a+index2,k2,3);
        }
#endif
    }
    if(cached && !spectrum) return;
    for(ulong i=n2;i<l2;++i)
        sd_ifft_trunc_block(q,a+BLK_SZ*i,l2,k1,0,n1,n1,n2!=0);
    if(n2) {
        sd_ifft_trunc_internal(ctx,a+BLK_SZ*l2*n1,k2,prefix,l2,n2,0);
        for(ulong i=0;i<n2;++i)
            sd_ifft_trunc_block(q,a+BLK_SZ*i,l2,k1,0,n1+1,n1+1,0);
    }
}

static inline int delta_supported(const sd_fft_ctx_t q,ulong depth,ulong trunc) {
    return depth>DELTA_TABLE_DEPTH && depth<=DELTA_TABLE_DEPTH+DELTA_ROW_BITS-3 &&
           depth<=n_trailing_zeros(q->mod.n-1) && trunc>=n_pow2(DELTA_ROW_BITS);
}

void next_convolve(sd_fft_ctx_t q,double *a,double *b,ulong scale,
                   ulong depth,ulong at,ulong bt,ulong zt,int square) {
    if(!delta_supported(q,depth,zt))
        delta_stock_convolve(q,a,b,scale,depth,at,bt,zt,square);
    else delta_transform(q,a,b,NULL,scale,depth,at,bt,zt,square,0);
}

void sprint_spectrum(sd_fft_ctx_t q,double *a,const double *r,ulong scale,
                     ulong depth,ulong in,ulong trunc) {
    if(!delta_supported(q,depth,trunc))
        delta_stock_spectrum(q,a,r,scale,depth,in,trunc);
    else delta_transform(q,a,NULL,r,scale,depth,in,0,trunc,0,1);
}
