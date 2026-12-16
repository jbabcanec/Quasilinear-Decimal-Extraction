/*
   Cyclic adapter for the generated FLINT-derived tmp/cpu_fast.c. Build this
   in place of cpu_fast.o. Uses the same per-prime FFT and CRT workers.
   FLINT portions copyright Daniel Schultz (2022), Fredrik Johansson
   (2024), distributed under LGPL version 3 or later.
*/
#include "tmp/cpu_fast.c"

static void cycle_jobs(thread_pool_handle *h, ulong count,
                       void (*fn)(void *), void *ptr, size_t bytes) {
    for (ulong i=count-1;i>0;i--)
        thread_pool_wake(global_thread_pool,h[i-1],0,fn,(char*)ptr+bytes*i);
    fn(ptr);
    for (ulong i=count-1;i>0;i--)
        thread_pool_wait(global_thread_pool,h[i-1]);
}

/* z has an+bn limbs. Return B when z[0..B/64) is a residue of ab mod
   2^B-1, or zero for ordinary-product fallback. The radix-2^bits input
   lengths are at most N=2^depth. Each cyclic diagonal then has at most
   ceil(64*bn/bits) summands, the same CRT bound as a linear product. */
ulong cpu_cycle(ulong *z,const ulong *a,ulong an,const ulong *b,ulong bn,ulong need) {
    mpn_ctx_struct *R=shared;
    if (!R || an<bn || bn<512 || need>=(an+bn)*64) return 0;
    need=n_max(need,64*an);
    const int square=(a==b && an==bn);
    profile_entry_struct *prof=NULL;
    ulong best=UWORD_MAX,depth=0;
    for (ulong i=0;i<R->profiles_size;i++) {
        profile_entry_struct *f=R->profiles+i;
        if (bn>f->bn_bound || !f->to_ffts) continue;
        ulong d=n_max(LG_BLK_SZ+3,n_clog2(n_cdiv(need,f->bits)));
        ulong N=n_pow2(d),limbs=(N*f->bits)/64;
        if (limbs+8>an+bn || limbs*10>9*(an+bn)) continue;
        if (f->np*N<best) {
            best=f->np*N;
            depth=d;
            prof=f;
        }
    }
    if (!prof) return 0;
    const ulong np=prof->np,bits=prof->bits,N=n_pow2(depth),limbs=N*bits/64;
    const ulong alen=n_cdiv(64*an,bits), blen=n_cdiv(64*bn,bits);
    const ulong at=n_round_up(alen,BLK_SZ),bt=n_round_up(blen,BLK_SZ);
    const ulong rounding=bits%8==0?4:8;
    const ulong ae=n_min(at,(64*an-33)/bits)&-rounding;
    const ulong be=n_min(bt,(64*bn-33)/bits)&-rounding;
    double *abuf=reserve_workspace((square?1:2)*np*N*sizeof(double));
    double *bbuf=square?abuf:abuf+np*N;
    thread_pool_handle *handles;
    const ulong nh=flint_request_threads(&handles,np),nt=nh+1;
    mod_worker_struct mw[MPN_CTX_NCRTS];
    for (ulong i=0;i<nt;i++) {
        mw[i]=(mod_worker_struct){
            .to_ffts=prof->to_ffts,.ffts=R->ffts,.stride=N,
            .two_pow_tab=R->vec_two_pow_tab[n_cdiv(np,VEC_SZ)-1],
            .abuf=abuf,.a=a,.an=an,.atrunc=at,
            .a_start_easy=n_round_up(i*ae/nt,rounding),
            .a_stop_easy=n_round_up((i+1)*ae/nt,rounding),
            .a_start_hard=i==nh?ae:at,.a_stop_hard=i==nh?alen:at,
            .bbuf=bbuf,.b=b,.bn=bn,.btrunc=bt,
            .b_start_easy=n_round_up(i*be/nt,rounding),
            .b_stop_easy=n_round_up((i+1)*be/nt,rounding),
            .b_start_hard=i==nh?be:bt,.b_stop_hard=i==nh?blen:bt,
            .squaring=square
        };
    }
    cycle_jobs(handles,nt,mod_worker_func,mw,sizeof(*mw));
    fft_worker_struct fw[MPN_CTX_NCRTS];
    for (ulong j=0;j<np;j++) {
        fw[j]=(fft_worker_struct){
            .fctx=R->ffts+j,.cop=*crt_data_co_prime_red(R->crts+np-1,j),
            .depth=depth,.ztrunc=N,.abuf=abuf+j*N,.atrunc=at,
            .bbuf=bbuf+j*N,.btrunc=bt,.next=j+nt<np?fw+j+nt:NULL,.squaring=square
        };
    }
    cycle_jobs(handles,nt,fft_worker_func,fw,sizeof(*fw));
    static from_ffts_func tab[]={_mpn_from_ffts_4,_mpn_from_ffts_5,
        _mpn_from_ffts_6,_mpn_from_ffts_7,_mpn_from_ffts_8};
    crt_worker_struct cw[MPN_CTX_NCRTS];
    for (ulong i=0;i<nt;i++) {
        cw[i]=(crt_worker_struct){
            .from_ffts=tab[np-4],.z=z,.zn=limbs+8,.zlen=N,
            .fctxs=R->ffts,.abuf=abuf,.stride=N,.crts=R->crts,.bits=bits,
            .start_easy=n_round_up(i*N/nt,BLK_SZ),
            .stop_easy=n_round_up((i+1)*N/nt,BLK_SZ),
            .overhang=i==nh?NULL:cw[i].overhang_buffer
        };
    }
    cycle_jobs(handles,nt,crt_worker_func,cw,sizeof(*cw));
    unsigned char carry=0;
    for (ulong i=1;i<nt;i++) {
        const ulong start=cw[i].start_easy*bits/64;
        const ulong stop=i==nh?limbs+8:cw[i].stop_easy*bits/64;
        carry=flint_mpn_add_inplace_c(z+start,stop-start,cw[i-1].overhang_buffer,
                                       R->crts[np-1].coeff_len,carry);
    }
    flint_give_back_threads(handles,nh);
    /* Evaluating the wrapped convolution as an integer can spill fewer
       than eight limbs above bit B. Feed that carry back into the bottom. */
    if (mpn_add(z,z,limbs,z+limbs,8)) mpn_add_1(z,z,limbs,1);
    cpu_fft_release();
    return 64*limbs;
}
