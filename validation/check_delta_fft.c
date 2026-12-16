/* Direct comparisons with the original FLINT 3.6.0 Sprint adapter. */
#include "../decimal_delta_fft.c"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static ulong rng(void) {
    static ulong x=UWORD(0x8e174fa9369153bc);
    x^=x<<13; x^=x>>7; x^=x<<17; return x;
}

static ulong compare_rows(sd_fft_ctx_t q,sd_fft_ctx_t reduced,ulong depth) {
    _Alignas(64) double buf[2U<<DELTA_ROW_BITS];
    sd_fft_ctx_t local;
    for(ulong d=0;d<DELTA_ROW_BITS;d++) local->w2tab[d+2]=buf+n_pow2(d+1);
    sd_fft_ctx_fit_depth(q,depth);
    sd_fft_ctx_fit_depth(reduced,DELTA_TABLE_DEPTH);
    ulong total=0;
    for(ulong j=n_pow2(DELTA_TABLE_DEPTH-DELTA_ROW_BITS);
        j<n_pow2(depth-DELTA_ROW_BITS);++j) {
        const ulong h=n_nbits(j);
        delta_row_roots(reduced,local,j,h);
        for(ulong d=0;d<DELTA_ROW_BITS;d++) {
            const ulong n=n_pow2(d);
            const double *f=local->w2tab[d+2],*r=f+n;
            const double *a=q->w2tab[h+d]+(j-n_pow2(h-1))*n;
            const double *b=q->w2tab[h+d]+(n_pow2(h)-1-j)*n;
            if(memcmp(f,a,n*sizeof(double)) || memcmp(r,b,n*sizeof(double))) {
                fprintf(stderr,"Twiddle mismatch j=%llu d=%llu\n",j,d);
                exit(1);
            }
            total+=2*n;
        }
    }
    return total;
}

static void equal(double *a,double *b,ulong n,ulong p,const char *label) {
    for(ulong i=0;i<n;i++) {
        if(!isfinite(a[i]) || !isfinite(b[i]) || fabs(a[i])>=0x1p60 || fabs(b[i])>=0x1p60 ||
           trunc(a[i])!=a[i] || trunc(b[i])!=b[i]) {
            fprintf(stderr,"%s invalid value at %llu\n",label,i);
            exit(1);
        }
        const slong diff=(slong)a[i]-(slong)b[i];
        if(diff%(slong)p) {
            fprintf(stderr,"%s mismatch at %llu: %f versus %f\n",label,i,a[i],b[i]);
            exit(1);
        }
    }
}

static double *buffer(ulong n) {
    return flint_aligned_alloc(64,n*sizeof(double));
}

static void transforms(sd_fft_ctx_t q,sd_fft_ctx_t reduced,ulong depth,ulong out,
                       int square,int cached) {
    const ulong size=n_pow2(depth), p=q->mod.n;
    const ulong at=square ? out/2/BLK_SZ*BLK_SZ : out/3/BLK_SZ*BLK_SZ;
    const ulong bt=square ? at : out-at;
    double *a=buffer(size),*b=buffer(size),*c=buffer(size),*d=buffer(size);
    for(ulong i=0;i<at;i++) a[i]=c[i]=vec1d_reduce_0n_to_pmhn(rng()%p,q->p);
    for(ulong i=0;i<bt;i++) b[i]=d[i]=vec1d_reduce_0n_to_pmhn(rng()%p,q->p);
    const ulong scale=1+rng()%(p-1);
    if(cached) {
        delta_stock_spectrum(q,b,NULL,scale,depth,bt,out);
        sprint_spectrum(reduced,d,NULL,scale,depth,bt,out);
        equal(b,d,out,p,"cached forward");
        delta_stock_spectrum(q,a,b,0,depth,at,out);
        sprint_spectrum(reduced,c,d,0,depth,at,out);
    } else {
        const ulong multiplier=square==2 ? 0 : scale;
        delta_stock_convolve(q,a,b,multiplier,depth,at,bt,out,square==1);
        next_convolve(reduced,c,d,multiplier,depth,at,bt,out,square==1);
    }
    equal(a,c,out,p,cached?"cached inverse":"ordinary");
    flint_aligned_free(a);
    flint_aligned_free(b);
    flint_aligned_free(c);
    flint_aligned_free(d);
}

int main(void) {
    flint_set_num_threads(1);
    mpn_ctx_struct *ctx=get_default_mpn_ctx();
    ulong checked=0,cases=0;
    for(ulong i=0;i<8;i++) {
        sd_fft_ctx_t q,reduced;
        sd_fft_ctx_init_prime(q,ctx->ffts[i].mod.n);
        sd_fft_ctx_init_prime(reduced,ctx->ffts[i].mod.n);
        checked+=compare_rows(q,reduced,21);
        const ulong depth=17+i%2;
        transforms(q,reduced,depth,n_pow2(depth),1,0);
        transforms(q,reduced,depth,n_pow2(depth)-(1+2*i)*BLK_SZ,0,0);
        transforms(q,reduced,depth,n_pow2(depth)-(3+4*i)*BLK_SZ,0,1);
        transforms(q,reduced,depth,n_pow2(depth)-(5+6*i)*BLK_SZ,2,0);
        cases+=4;
        if(reduced->w2tab_depth!=DELTA_TABLE_DEPTH) {
            fputs("unexpected growth of the capped context\n",stderr);
            return 1;
        }
        sd_fft_ctx_clear(reduced);
        sd_fft_ctx_clear(q);
    }
    printf("PASS %llu row roots through depth 21, %llu transform cases\n",checked,cases);
    return 0;
}
