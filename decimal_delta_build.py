"""Isolated FLINT adapter with a padding charge in the large-transform planner."""
from decimal_swift_build import TMP, ROOT, replace

core=(ROOT/'decimal_compact_core.hpp').read_text(encoding='utf-8')
mul=(ROOT/'decimal_compact_mul.hpp').read_text(encoding='utf-8')
(TMP/'dl_core.hpp').write_bytes(replace(core,'"decimal_compact_mul.hpp"','"tmp/dl_mul.hpp"').encode())
(TMP/'dl_mul.hpp').write_bytes(replace(mul,'static u64 split_limit=0;',
                                        'static thread_local u64 split_limit=0;').encode())
# Give concurrent root transforms a contiguous region before other callers.
# It is a hint only. All leases still pass through the one sorted live list.
scratch=(ROOT/'decimal_compact_scratch.h').read_text(encoding='utf-8')
scratch=replace(scratch,'static size_t filled=0;', '''static size_t filled=0, delta_floor=0;
static _Thread_local int delta_root;
void delta_reserve(size_t floor) {
    AcquireSRWLockExclusive(&cpu_slab_lock);
    delta_floor=floor;
    ReleaseSRWLockExclusive(&cpu_slab_lock);
}
void delta_enter(int flag) { delta_root=flag; }''')
scratch=replace(scratch,'size_t pos=0;', 'size_t pos=delta_root?0:delta_floor;')
scratch=replace(scratch,'pos=(*at)->offset+(*at)->bytes;',
                'if(pos<(*at)->offset+(*at)->bytes) pos=(*at)->offset+(*at)->bytes;')
(TMP/'dl_scratch.h').write_bytes(scratch.encode())
source = (TMP/'sw_mpn.c').read_text(encoding='utf-8')
source = replace(source,'"decimal_compact_scratch.h"','"tmp/dl_scratch.h"')
# The CRT safety checks and the set of eligible radices remain unchanged.
# Penalize unused space at the top end. A short transform can then use
# more moduli while consuming fewer bytes overall.
source = replace(source,'    if (np % P->nthreads != 0)', '    if (np % P->nthreads != 0 && an+bn < 131072)')
source = replace(source,'    score *= ztrunc;', '''    score *= ztrunc;
    if (an+bn >= 131072) {
        double loads = (double)(n_cdiv(np, P->nthreads)*P->nthreads)/np;
        score *= loads * (1.0+0.85*(1.0/ratio-1.0));
    }''')
(TMP/'dl_mpn.c').write_bytes(source.encode())
cyc=replace((TMP/'sw_cycle.c').read_text(encoding='utf-8'),'"tmp/sw_mpn.c"','"tmp/dl_mpn.c"')
(TMP/'dl_cycle.c').write_bytes(cyc.encode())
quo=replace((ROOT/'decimal_sprint_quotient.c').read_text(encoding='utf-8'),'"tmp/sw_cycle.c"','"tmp/dl_cycle.c"')
quo=replace(quo,'const ulong start=(((cut/64-1)*64-w-64)/w)&-BLK_SZ;',
            'const ulong start=cut ? ((((cut/64-1)*64-w-64)/w)&-BLK_SZ) : 0;')
# At equal transform length the seven-prime grid removes one stored row
# and one forward/inverse pair. Keep the eight-prime fallback.
quo=replace(quo,'    if(!prof) return NULL;', '''    if(!prof) return NULL;
    if(wanted==8 && capacity==rn+4 && rn>=65536) {
        const ulong depth=n_clog2(n_round_up(n_cdiv(64*rn,prof->bits)+
            n_cdiv(64*capacity,prof->bits)-1,BLK_SZ));
        for(ulong i=0;i<shared->profiles_size;i++) {
            profile_entry_struct *f=shared->profiles+i;
            if(f->np==7 && rn<=f->bn_bound && f->to_ffts &&
               n_cdiv(64*rn,f->bits)+n_cdiv(64*capacity,f->bits)-1<=n_pow2(depth)) prof=f;
        }
    }''')
(TMP/'dl_quotient.c').write_bytes(quo.encode())
