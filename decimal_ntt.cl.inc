R"clsrc(
// Exact, in-place radix-2 DIF and DIT. A group loads 1024 words from
// one prime and performs k stages between global memory passes. Each
// thread processes four values. Twiddles have Montgomery scaling.
inline uint mm(uint a,uint b,uint p,uint ni) {
    const uint u=a*b;
    const uint v=mul_hi(a,b)+mul_hi(u*ni,p)+(uint)(u!=0);
    return v>=p ? v-p : v;
}
inline uint mdadd(uint a,uint b,uint p) {
    uint c=a+b;
    return c>=p?c-p:c;
}
inline uint mdsub(uint a,uint b,uint p) {
    return a>=b?a-b:a+p-b;
}
inline uint addr(uint start,uint i,uint d,uint s) {
    return start + ((i>>d)<<s) + (i & ((1u<<d)-1));
}
// mode 0 = read a limb array, 1 = forward, 2 = inverse,
//      3 = inverse and multiply, 4 = inverse and square.
__kernel __attribute__((reqd_work_group_size(256,1,1)))
void stage(__global uint *out,__global const uint *other,
           __global const uint *tw, uint L,uint k,uint s,uint mode,uint offset,uint length,
           uint4 params0,uint4 params1,uint4 params2) {
    __local uint z[2048];
    const uint id=get_local_id(0);
    const uint g=get_group_id(0),n=1u<<L;
    const uint ch=g>>(L-10),block=g&((n>>10)-1);
    const uint4 pars=ch==0?params0:(ch==1?params1:params2);
    const uint p=pars.x,ni=pars.y;
    const uint d=10-k;
    const uint start=((block>>(s-d))<<(k+s))+((block&((1u<<(s-d))-1))<<d);
    const uint base=ch*n;
    tw+=ch*16384;
    #pragma unroll
    for(uint j=0;j<4;j++) {
        uint q=id+256*j;
        uint i=addr(start,q,d,s);
        uint v;
        if(mode==0) {
            v=i<length?mm(other[i+offset],pars.z,p,ni):0;
        } else {
            v=out[base+i];
            if(mode>=3) {
                uint b=mode==4?v:other[base+i];
                v=mm(mm(v,b,p,ni),pars.w,p,ni);
            }
        }
        z[q]=v;
    }
    uint src=0;
    for(uint j=0;j<k;j++) {
        barrier(CLK_LOCAL_MEM_FENCE);
        uint r=mode<2?k-1-j:j;
        uint half_span=1u<<(r+d);
        #pragma unroll
        for(uint u=0;u<2;u++) {
            const uint t=id+256*u;
            const uint i=t+(t& ~(half_span-1)), h=i+half_span;
            const uint a=z[src+i],b=z[src+h];
            uint x=(addr(start,i,d,s)<<(25-(s+r))) & 0x1ffffffu;
            if(mode>=2)x=(-x)&0x3ffffffu;
            uint w=mm(tw[x&8191],tw[8192+(x>>13)],p,ni);
            if(mode<2) {
                z[1024-src+i]=mdadd(a,b,p);
                z[1024-src+h]=mm(mdsub(a,b,p),w,p,ni);
            } else {
                const uint wb=mm(w,b,p,ni);
                z[1024-src+i]=mdadd(a,wb,p);
                z[1024-src+h]=mdsub(a,wb,p);
            }
        }
        src^=1024;
    }
    barrier(CLK_LOCAL_MEM_FENCE);
    #pragma unroll
    for(uint j=0;j<4;j++) {
        const uint q=id+256*j;
        const uint i=addr(start,q,d,s);
        out[base+i]=z[src+q];
    }
}
)clsrc"
