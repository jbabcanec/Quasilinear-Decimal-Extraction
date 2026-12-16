/* Each supplied CRT modulus L has 196..400 bits and at least four
 * spare bits in its allocated coefficient. Estimate floor(s/L) from
 * the leading 32 bits of L. Use upper rounding on s and 1/L, so
 * there is at most one correction, detected by the high sign bit. */
#define NEXT_REDUCE(N, M1) \
static inline void CAT(next_reduce,N)(ulong *r,ulong *t,const ulong table[][N],ulong inv,ulong lz) { \
    CAT(multi_add,M1)(r+1,t+1); \
    ulong head=lz<=32 ? r[N-1]>>(32-lz) : ((r[N-1]<<(lz-32)) | (r[N-2]>>(96-lz))); \
    ulong q=(ulong)(((unsigned __int128)(head+1)*inv)>>64); \
    CAT(multi_sub,N)(r,table[q]); \
    if(FLINT_UNLIKELY(r[N-1]>>63))CAT(multi_add,N)(r,table[1]); \
}
NEXT_REDUCE(4,3)
NEXT_REDUCE(5,4)
NEXT_REDUCE(6,5)
NEXT_REDUCE(7,6)
#undef NEXT_REDUCE

#define NEXT_TABLE(NP,N) \
    ulong table[NP+1][N]={{0}}; \
    const ulong *limit=crt_data_prod_primes(Rcrts+np-1); \
    ulong lz=__builtin_clzll(limit[N-1]); \
    const ulong approx=lz<=32 ? limit[N-1]>>(32-lz) : ((limit[N-1]<<(lz-32))|(limit[N-2]>>(96-lz))); \
    const ulong inv=UWORD_MAX/approx+1; \
    memcpy(table[1],limit,N*sizeof(ulong)); \
    for(ulong v=2;v<=NP;v++){ \
        memcpy(table[v],table[v-1],N*sizeof(ulong)); \
        CAT(multi_add,N)(table[v],limit); \
    }
