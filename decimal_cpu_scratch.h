
// The big multiplications use a pool of re-usable aligned buffers. Pages
// are committed on first use, during the measured calculation. No inputs or
// transform values are saved for subsequent processes.
#include <windows.h>
typedef struct cpu_buffer {
    char *slab;
    size_t filled;
    struct cpu_buffer *next;
} cpu_buffer;
static SRWLOCK cpu_slab_lock = SRWLOCK_INIT;
static cpu_buffer *idle = NULL;
static _Thread_local cpu_buffer *mine = NULL;
static double* reserve_workspace(size_t len) {
    size_t req=(len+65535)&~(size_t)65535;
    if(req > ((size_t)8<<30)) abort();
    if(!mine) {
        AcquireSRWLockExclusive(&cpu_slab_lock);
        cpu_buffer **pick=&idle;
        for(cpu_buffer **i=&idle;*i;i=&(*i)->next) {
            size_t a=(*i)->filled,b=(*pick)->filled;
            if((a>=req && (b<req || a<b)) || (a<req && b<req && a>b))pick=i;
        }
        mine=*pick;
        if(mine)*pick=mine->next;
        ReleaseSRWLockExclusive(&cpu_slab_lock);
        if(!mine) {
            mine=(cpu_buffer*)calloc(1,sizeof(cpu_buffer));
            if(!mine)abort();
            mine->slab=(char*)VirtualAlloc(NULL,(size_t)8<<30,MEM_RESERVE,PAGE_READWRITE);
        }
    }
    if (req > mine->filled) {
        if(!mine->slab || !VirtualAlloc(mine->slab+mine->filled, req-mine->filled,
                MEM_COMMIT,PAGE_READWRITE)) abort();
        mine->filled=req;
    }
    return (double*)mine->slab;
}
void cpu_fft_release(void) {
    if(!mine)return;
    AcquireSRWLockExclusive(&cpu_slab_lock);
    mine->next=idle;
    idle=mine;
    ReleaseSRWLockExclusive(&cpu_slab_lock);
    mine=NULL;
}
static mpn_ctx_struct* shared = NULL;
void cpu_fft_init(void) { shared=get_default_mpn_ctx(); }
