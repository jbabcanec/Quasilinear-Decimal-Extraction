R"clsrc(
// Ordinary (non-Montgomery) convolution residues in three lanes of N.
// For B=ceil(digits/256), S=ceil(B/256), scratch needs B+S uints.
// Use the same arguments and a local size of 256 for all kernels.
// Enqueue in order with global sizes 256*B, round_up(S,256),
// round_up(B,256). Skip crt_super if B<=256, crt_finish if B==1.
//
// For an+bn=digits<=N<=2^26 the raw coefficients are <2^89,
// below the product of the three primes. No cyclic aliasing is allowed.

// w=floor(2^32*a/p). The quotient estimate is at most one low, so
// uint wrap gives the exact unreduced remainder in [0,2p).
inline uint crt_constmul(uint x,uint a,uint w,uint p) {
    const uint y=x*a-mul_hi(x,w)*p;
    return y>=p ? y-p : y;
}

inline uint3 crt_limbs(__global const uint *r,uint i,uint N) {
    const uint r0=r[i],r1=r[N+i],r2=r[2u*N+i];
    // p0=30*2^26+1, p1=27*2^26+1, p2=7*2^26+1.
    // x=r0+p0*t1+p0*p1*t2. In its own field each digit satisfies
    // t1=9*(r0-r1), t2=(49/460)*(r2-r0)+(7/20)*t1.
    const uint t1=crt_constmul(r0+1811939329u-r1,9u,21u,1811939329u);
    const uint a=crt_constmul(r2+2348810245u-r0,60252089u,550876241u,469762049u);
    const uint b=crt_constmul(t1,399297742u,3650722204u,469762049u);
    const uint t2=a+b>=469762049u ? a+b-469762049u : a+b;
    // p0*p1=0x32a00000e4000001. Both intermediates fit in ulong.
    const ulong lo=(ulong)2013265921u*t1+(ulong)0xe4000001u*t2+r0;
    const ulong hi=(ulong)0x32a00000u*t2+(lo>>32);
    return (uint3)((uint)lo,(uint)hi,(uint)(hi>>32));
}

// A column sums the low limb here, the middle limb one place back
// and the high limb two places back. Incoming carries are 0, 1 or 2.
// Encode a monotone carry map as f(0) | f(1)<<2 | f(2)<<4.
// The identity is 36. A constant map ends a backward dependency.
inline uint crt_constant(uint f) { return (f&3u)==(f>>4); }
inline uint crt_compose(uint f,uint g) {
    const uint a=(f>>(2u*(g&3u)))&3u;
    const uint b=(f>>(2u*((g>>2)&3u)))&3u;
    const uint c=(f>>(2u*(g>>4)))&3u;
    return a|(b<<2)|(c<<4);
}

__kernel __attribute__((reqd_work_group_size(256,1,1)))
void crt_blocks(__global const uint *r,__global uint *output,
                __global uint *scratch,uint N,uint digits) {
    const uint id=get_local_id(0),block=get_group_id(0),i=256u*block+id;
    __local uint2 upper[258];
    __local uint maps[256];
    const uint3 x=i<digits ? crt_limbs(r,i,N) : (uint3)(0u);
    upper[id+2u]=x.yz;
    if(id<2u)
        upper[id]=block ? crt_limbs(r,i-2u,N).yz : (uint2)(0u);
    barrier(CLK_LOCAL_MEM_FENCE);

    const uint v=x.x+upper[id+1u].x;
    const uint lo=v+upper[id].y;
    const uint hi=(uint)(v<x.x)+(uint)(lo<v);
    // Adding 1 overflows only at 0xffffffff, adding 2 also at 0xfffffffe.
    const uint f=21u*hi+((uint)(lo==0xffffffffu)<<2)
                           +((uint)(lo>=0xfffffffeu)<<4);
    maps[id]=f;
    barrier(CLK_LOCAL_MEM_FENCE);

    // Normalize each block with initial carry zero. Keep its complete
    // input/output map to repair that assumption after the kernel fence.
    uint g=36u,j=id;
    while(j && !crt_constant(g)) g=crt_compose(g,maps[--j]);
    if(i<digits) output[i]=lo+(g&3u);
    if(id==255u) scratch[block]=crt_compose(f,g);
}

__kernel __attribute__((reqd_work_group_size(256,1,1)))
void crt_super(__global const uint *r,__global uint *output,
               __global uint *scratch,uint N,uint digits) {
    const uint s=get_global_id(0),B=(digits+255u)>>8;
    const uint first=s<<8;
    if(first>=B) return;
    uint j=min(first+256u,B),g=36u;
    while(j>first && !crt_constant(g)) g=crt_compose(g,scratch[--j]);
    scratch[B+s]=g;
}

__kernel __attribute__((reqd_work_group_size(256,1,1)))
void crt_finish(__global const uint *r,__global uint *output,
                __global uint *scratch,uint N,uint digits) {
    const uint b=get_global_id(0),B=(digits+255u)>>8;
    if(!b || b>=B) return;
    // Usually the previous block alone determines the carry. Even a
    // carry chain spanning the whole product costs at most 255 local
    // and 1023 superblock maps per active thread for N<=2^26.
    uint s=b>>8,j=b,g=36u;
    const uint first=s<<8;
    while(j>first && !crt_constant(g)) g=crt_compose(g,scratch[--j]);
    while(s && !crt_constant(g)) g=crt_compose(g,scratch[B+(--s)]);
    uint c=g&3u;
    const uint end=min((b+1u)<<8,digits);
    for(uint i=b<<8;c && i<end;++i) {
        const uint x=output[i],y=x+c;
        output[i]=y;
        c=(uint)(y<x);
    }
}

)clsrc"
