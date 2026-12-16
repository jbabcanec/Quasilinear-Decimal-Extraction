/* Exercise the exact CRT correction at every multiple and compare all
   digit unpackers, including profiles a typical extract does not select. */
#include "../decimal_compact_quotient.c"
#include <stdio.h>
#define PROBE(NP,N) do { \
    const ulong np=(NP); \
    crt_data_struct* Rcrts=shared->crts; \
    NEXT_TABLE(NP,N) \
    for(ulong h=0;h<=np;h++) { \
        for(int j=-1;j<=1;j++){ \
            if((h==0 && j<0) || (h==np && j>=0))continue; \
            ulong r[N],t[N]={0},answer[N]={0}; \
            memcpy(r,table[h],sizeof(r)); \
            if(j>0){ mpn_add_1(r,r,N,1);answer[0]=1; } \
            if(j<0){ mpn_sub_1(r,r,N,1);mpn_sub_1(answer,limit,N,1); } \
            CAT(next_reduce,N)(r,t,table,inv,lz); \
            if(mpn_cmp(answer,r,N))return 1; \
            checked++; \
        } \
    } \
} while(0)
int main(void){
    cpu_fft_init();
    unsigned checked=0;
    PROBE(4,4); PROBE(5,4); PROBE(6,5); PROBE(7,6); PROBE(8,7);
    mpn_ctx_struct* ref=get_default_mpn_ctx();
    if(shared==ref)return 2;
    ulong a[1024],seed=4187;
    double *x=flint_aligned_alloc(4096,8*256*sizeof(double));
    double *y=flint_aligned_alloc(4096,8*256*sizeof(double));
    unsigned comparisons=0;
    for(ulong i=0;i<shared->profiles_size;i++) {
        const profile_entry_struct *p=shared->profiles+i,*q=ref->profiles+i;
        if(p->np!=q->np || p->bits!=q->bits || p->to_ffts==q->to_ffts)return 3;
        for(int m=0;m<7;m++){
            for(unsigned j=0;j<1024;j++) {
                seed^=seed<<13; seed^=seed>>7; seed^=seed<<17;
                a[j]=m==0?0:m==1?UWORD_MAX:seed;
            }
            const ulong v=n_cdiv(p->np,4)-1;
            p->to_ffts(shared->ffts,x,256,a,1024,256,shared->vec_two_pow_tab[v],0,256,256,256);
            q->to_ffts(ref->ffts,y,256,a,1024,256,ref->vec_two_pow_tab[v],0,256,256,256);
            for(ulong k=0;k<p->np*256;k++){
                const double mod=ref->ffts[k/256].p;
                if(fabs(x[k])>=mod || fmod(x[k]-y[k],mod)!=0.0)return 4;
                comparisons++;
            }
        }
    }
    flint_aligned_free(x);flint_aligned_free(y);
    printf("PASS %u CRT boundaries and %u input residues\n",checked,comparisons);
    return 0;
}
