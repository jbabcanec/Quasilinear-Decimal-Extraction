/* For p=K*2^41+1, B=2^41, B^2*(-K)=B (mod p).
 * Store one radix digit as c0 + B^2*(c2-K*c1) + B^4*(c4-K*c3).
 * The caller leaves at least 33 spare bits on the easy path, and the
 * last 64-bit fetch here reads at most 23 bits beyond the digit. */
// The first operand conversion of each process checks all eight
// primes before selecting this kernel. K*c fits exactly in 50 bits.
static inline double extract41(const unsigned char* ptr,ulong start,ulong bit,ulong total) {
    if(bit>=total)return 0.0;
    const ulong pos=n_min(bit,total-41);
    ulong x;
    memcpy(&x,ptr+((start+pos)>>3),8);
    x=(x>>((start+pos)&7))&((((ulong)1)<<41)-1);
    return (double)(slong)(x>>(bit-pos));
}
#define CODE(ir) \
{ \
    const ulong at=(i+(ir))*bits; \
    const unsigned char* d0=(const unsigned char*)a; \
    const vec4d c0=vec4d_set_d(extract41(d0,at,0,bits)); \
    const vec4d c1=vec4d_set_d(extract41(d0,at,41,bits)); \
    const vec4d c2=vec4d_set_d(extract41(d0,at,82,bits)); \
    const vec4d c3=vec4d_set_d(extract41(d0,at,123,bits)); \
    const vec4d c4=vec4d_set_d(extract41(d0,at,164,bits)); \
    for (ulong l=0;l<nvs;l++) { \
        const vec4d K=vec4d_mul(vec4d_sub(P[l],vec4d_set_d(1.0)),vec4d_set_d(0x1p-41)); \
        const vec4d low=vec4d_fnmadd(K,c1,c2); \
        X[l]=vec4d_add(c0,vec4d_mulmod(low,two_pow[82*nvs+l],P[l],PINV[l])); \
        if(bits>123){ \
            const vec4d high=vec4d_fnmadd(K,c3,c4); \
            X[l]=vec4d_add(X[l],vec4d_mulmod(high,two_pow[164*nvs+l],P[l],PINV[l])); \
        } \
        X[l]=vec4d_reduce_to_pm1n(X[l],P[l],PINV[l]); \
    } \
    for (ulong l=0;l<np;l++) \
        (d+l*dstride)[i+ir]=vec4d_get_index(X[l/VEC_SZ],l%VEC_SZ); \
}
