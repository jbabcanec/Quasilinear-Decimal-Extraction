"""Select the lowest-memory legal transform shape for a reusable spectrum.

Generate separately so the previous Delta benchmark stays reproducible.
Run after decimal_delta_build.py. Preserve all its unsigned CRT bounds.
"""
from decimal_swift_build import TMP, ROOT, replace

base = (TMP / "dl_quotient.c").read_text(encoding="utf-8")
start = base.index("    /* A three-worker root")
end = base.index("    nfac_plan *p=flint_malloc", start)
planner = """    ulong best=UWORD_MAX;
    for(ulong i=0;i<shared->profiles_size;i++){
        profile_entry_struct *f=shared->profiles+i;
        if(!f->to_ffts || rn>f->bn_bound)continue;
        const ulong n=n_cdiv(64*rn,f->bits)+n_cdiv(64*capacity,f->bits)-1;
        const ulong slots=n_pow2(n_clog2(n_round_up(n,BLK_SZ)))*f->np;
        // Equal footprints favor the wider radix and shorter transforms.
        if(slots<=best){prof=f;best=slots;}
    }
    if(!prof) return NULL;
"""
(TMP / "grid_quotient.c").write_bytes((base[:start] + planner + base[end:]).encode())
chain = (ROOT / "decimal_delta_chain.c").read_text(encoding="utf-8")
(TMP / "grid_chain.c").write_bytes(replace(chain, '"tmp/dl_quotient.c"', '"tmp/grid_quotient.c"').encode())
