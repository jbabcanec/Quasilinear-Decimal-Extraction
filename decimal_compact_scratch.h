// Process-wide FFT scratch arena. Reserve addresses only. Commit pages up
// to the high water mark on demand and recycle freed intervals first-fit.
#include <windows.h>
typedef struct cpu_buffer {
    size_t offset,bytes;
    struct cpu_buffer *next;
} cpu_buffer;
static SRWLOCK cpu_slab_lock=SRWLOCK_INIT;
static cpu_buffer *live=NULL;
static _Thread_local cpu_buffer slot;
static char *arena;
static size_t filled=0;
static const size_t span=(size_t)8<<30;
static double* compact_claim(cpu_buffer* token,size_t len) {
    size_t req=(len+65535)&~(size_t)65535;
    if(token->bytes || !req || req>span)abort();
    AcquireSRWLockExclusive(&cpu_slab_lock);
    size_t pos=0;
    cpu_buffer **at=&live;
    while(*at && (*at)->offset<pos+req) {
        pos=(*at)->offset+(*at)->bytes;
        at=&(*at)->next;
    }
    if(pos+req>span)abort();
    if(pos+req>filled){
        if(!VirtualAlloc(arena+filled,pos+req-filled,MEM_COMMIT,PAGE_READWRITE))abort();
        filled=pos+req;
    }
    token->offset=pos;
    token->bytes=req;
    token->next=*at;
    *at=token;
    ReleaseSRWLockExclusive(&cpu_slab_lock);
    return (double*)(arena+pos);
}
static void compact_release(cpu_buffer* token) {
    if(!token->bytes)return;
    AcquireSRWLockExclusive(&cpu_slab_lock);
    cpu_buffer **p=&live;
    while(*p!=token)p=&(*p)->next;
    *p=token->next;
    token->bytes=0;
    ReleaseSRWLockExclusive(&cpu_slab_lock);
}
static double* reserve_workspace(size_t len) {return compact_claim(&slot,len);}
void cpu_fft_release(void) {compact_release(&slot);}
extern void gotoblas_quit(void);
// Called only after joining the tree workers. A fragmented high water
// mark is unnecessary during the serial sequence of large products.
void compact_shrink(size_t keep) {
    keep=(keep+65535)&~(size_t)65535;
    AcquireSRWLockExclusive(&cpu_slab_lock);
    if(live)abort();
    if(filled>keep && VirtualFree(arena+keep,filled-keep,MEM_DECOMMIT))filled=keep;
    ReleaseSRWLockExclusive(&cpu_slab_lock);
}
static mpn_ctx_struct *shared=NULL;
static mpn_ctx_t custom;
void cpu_fft_init(void) {
    if (shared) return;
    // Windows FLINT imports OpenBLAS. This standalone integer program
    // never calls BLAS. Retire its startup pool once before any workers,
    // using the full DLL finalizer with its initialized-state guard.
    gotoblas_quit();
    arena=VirtualAlloc(NULL,span,MEM_RESERVE,PAGE_READWRITE);
    if(!arena)abort();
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
