/* FLINT-based helper. Compile this once, including the generated cycle wrapper.
   FLINT portions (c) Daniel Schultz 2022 and Fredrik Johansson 2024.
   LGPL version 3 or later. */
#include "tmp/next_cycle.c"

typedef struct {
    cpu_buffer *storage;
    profile_entry_struct *prof;
    ulong rn,capacity,depth,stride,trunc;
} nfac_plan;

/* Make one reusable spectrum of r. Each subsequent product may use
   a shorter prefix of these bit-reversed evaluations. */
typedef struct nfac_job {
    sd_fft_ctx_struct *q;
    double *a;
    const double *r;
    ulong in,depth,trunc,cop;
    struct nfac_job *next;
} nfac_job;
static void nfac_fft(void *p) {
    for (nfac_job *j=p;j;j=j->next) {
        sd_fft_ctx_struct *q=j->q;
        sd_fft_trunc(q,j->a,j->depth,j->in,j->trunc);
        if(!j->r) continue;
        ulong scale;
        NMOD_RED2(scale,j->cop>>(64-j->depth),j->cop<<j->depth,q->mod);
        scale=nmod_inv(scale,q->mod);
        const vec8d s=vec8d_set_d(vec1d_reduce_0n_to_pmhn((slong)scale,q->p));
        const vec8d n=vec8d_set_d(q->p),inv=vec8d_set_d(q->pinv);
        for(ulong i=0;i<j->trunc;i+=16) {
            vec8d x=vec8d_mulmod(vec8d_load(j->a+i),s,n,inv);
            vec8d y=vec8d_mulmod(vec8d_load(j->a+i+8),s,n,inv);
            x=vec8d_mulmod(x,vec8d_load(j->r+i),n,inv);
            y=vec8d_mulmod(y,vec8d_load(j->r+i+8),n,inv);
            vec8d_store(j->a+i,x);
            vec8d_store(j->a+i+8,y);
        }
        sd_ifft_trunc(q,j->a,j->depth,j->trunc);
    }
}

static void nfac_run(nfac_plan *plan,double *data,const ulong *a,ulong an,
                     ulong zn,ulong cut,ulong *z) {
    mpn_ctx_struct *R=shared;
    const ulong np=plan->prof->np,w=plan->prof->bits,N=plan->stride;
    const ulong alen=n_cdiv(64*an,w),at=n_round_up(alen,BLK_SZ);
    const ulong rounding=w%8==0?4:8;
    const ulong ae=n_min(at,(64*an-33)/w)&-rounding;
    const ulong zl=z?alen+n_cdiv(64*plan->rn,w)-1:0;
    const ulong trunc=z?n_round_up(zl,BLK_SZ):plan->trunc;
    thread_pool_handle *h;
    const ulong nt=1+flint_request_threads(&h,np);
    mod_worker_struct mw[MPN_CTX_NCRTS];
    for(ulong i=0;i<nt;i++)
        mw[i]=(mod_worker_struct){
            .to_ffts=plan->prof->to_ffts,.ffts=R->ffts,.stride=N,
            .two_pow_tab=R->vec_two_pow_tab[n_cdiv(np,VEC_SZ)-1],
            .abuf=data,.a=a,.an=an,.atrunc=at,.squaring=1,
            .a_start_easy=n_round_up(i*ae/nt,rounding),
            .a_stop_easy=n_round_up((i+1)*ae/nt,rounding),
            .a_start_hard=i+1==nt?ae:at,.a_stop_hard=i+1==nt?alen:at
        };
    cycle_jobs(h,nt,mod_worker_func,mw,sizeof(*mw));
    nfac_job jobs[MPN_CTX_NCRTS];
    for(ulong j=0;j<np;j++)
        jobs[j]=(nfac_job){
            .q=R->ffts+j,.a=data+j*N,
            .r=z?(double*)plan->storage->slab+j*N:NULL,
            .in=at,.depth=plan->depth,.trunc=trunc,
            .cop=*crt_data_co_prime_red(R->crts+np-1,j),
            .next=j+nt<np?jobs+j+nt:NULL
        };
    cycle_jobs(h,nt,nfac_fft,jobs,sizeof(*jobs));
    if(z) {
        /* Each convolution coefficient is < alen*2^(2*w). Summing the
           geometric weights of indices < start bounds their contribution
           by alen*2^(start*w+w+1). Since alen < 2^63 this is strictly
           below limb cut/64-1. A carry into that limb cannot propagate
           if its retained value is not all ones. */
        const ulong c=R->crts[np-1].coeff_len;
        const ulong start=(((cut/64-1)*64-w-64)/w)&-BLK_SZ;
        const ulong end=((zn-c-1)*64/w)&-BLK_SZ;
        static from_ffts_func tab[]={_mpn_from_ffts_4,_mpn_from_ffts_5,
            _mpn_from_ffts_6,_mpn_from_ffts_7,_mpn_from_ffts_8};
        crt_worker_struct cw[MPN_CTX_NCRTS];
        for(ulong i=0;i<nt;i++)
            cw[i]=(crt_worker_struct){
                .from_ffts=tab[np-4],.z=z,.zn=zn,.zlen=zl,.fctxs=R->ffts,
                .abuf=data,.stride=N,.crts=R->crts,.bits=w,
                .start_easy=start+n_round_up(i*(end-start)/nt,BLK_SZ),
                .stop_easy=start+n_round_up((i+1)*(end-start)/nt,BLK_SZ),
                .overhang=i+1==nt?NULL:cw[i].overhang_buffer
            };
        cycle_jobs(h,nt,crt_worker_func,cw,sizeof(*cw));
        unsigned char carry=0;
        for(ulong i=1;i<nt;i++) {
            const ulong off=cw[i].start_easy*w/64;
            const ulong stop=i+1==nt?zn:cw[i].stop_easy*w/64;
            carry=flint_mpn_add_inplace_c(z+off,stop-off,cw[i-1].overhang_buffer,c,carry);
        }
    }
    flint_give_back_threads(h,nt-1);
}

void *nfac_start(const ulong *r,ulong rn,ulong capacity) {
    if(!shared || rn<8192) return NULL;
    profile_entry_struct *prof=NULL;
    /* A three-worker root can use six moduli without a third wave. */
    const ulong wanted=capacity>rn+8 && flint_get_num_threads()==3?6:8;
    for(ulong i=0;i<shared->profiles_size;i++) {
        profile_entry_struct *f=shared->profiles+i;
        if(f->np==wanted && rn<=f->bn_bound && f->to_ffts) prof=f;
    }
    if(!prof) return NULL;
    nfac_plan *p=flint_malloc(sizeof(*p));
    p->prof=prof; p->rn=rn; p->capacity=capacity;
    p->trunc=n_round_up(n_cdiv(64*rn,prof->bits)+n_cdiv(64*capacity,prof->bits)-1,BLK_SZ);
    p->depth=n_clog2(p->trunc); p->stride=n_pow2(p->depth);
    double *data=reserve_workspace(sizeof(double)*p->stride*prof->np);
    p->storage=mine;
    mine=NULL;
    nfac_run(p,data,r,rn,0,0,NULL);
    return p;
}
void nfac_stop(void *plan) {
    if(!plan) return;
    nfac_plan *p=plan;
    cpu_buffer *prior=mine;
    mine=p->storage;
    cpu_fft_release();
    mine=prior;
    flint_free(p);
}
/* Return the truncated positive product. Its discarded tail is known
   nonzero if the guard limb in the reconstructed band is interior. */
int nfac_high(void *plan,ulong *z,const ulong *a,ulong an,ulong cut) {
    nfac_plan *p=plan;
    if(!p || an<512 || an>p->capacity || cut<512) return 0;
    const ulong zn=p->rn+an;
    /* Leave at least one full CRT block per thread. */
    if(cut/64+8192>zn) return 0;
    double *data=reserve_workspace(sizeof(double)*p->stride*p->prof->np);
    nfac_run(p,data,a,an,zn,cut,z);
    cpu_fft_release();
    const ulong g=cut/64-1;
    if(z[g]==0 || z[g]==UWORD_MAX) return 0;
    const ulong shift=cut%64,off=cut/64;
    if(shift) mpn_rshift(z,z+off,zn-off,shift);
    else memmove(z,z+off,(zn-off)*sizeof(ulong));
    return 1;
}


