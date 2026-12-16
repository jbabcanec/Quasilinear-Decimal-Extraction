#pragma once
// Minimal OpenCL 1.2 calls for the native Windows x64 OpenCL loader.
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <chrono>
#include <algorithm>
#include <array>
namespace ntt {
static const char source[]=
#include "decimal_ntt.cl.inc"
#include "decimal_crt.cl.inc"
;
using U=std::uint32_t;
using W=std::uint64_t;
using H=void*;
static_assert(sizeof(size_t)==8 && GMP_NUMB_BITS==64,"x64 and 64-bit GMP required");
extern "C" {
int clGetPlatformIDs(U,H*,U*);
int clGetDeviceIDs(H,W,U,H*,U*);
int clGetDeviceInfo(H,U,size_t,void*,size_t*);
H clCreateContext(const intptr_t*,U,const H*,void*,void*,int*);
H clCreateCommandQueue(H,H,W,int*);
H clCreateProgramWithSource(H,U,const char**,const size_t*,int*);
int clBuildProgram(H,U,const H*,const char*,void*,void*);
int clGetProgramBuildInfo(H,H,U,size_t,void*,size_t*);
H clCreateKernel(H,const char*,int*);
int clSetKernelArg(H,U,size_t,const void*);
int clEnqueueNDRangeKernel(H,H,U,const size_t*,const size_t*,const size_t*,U,const H*,H*);
H clCreateBuffer(H,W,size_t,void*,int*);
int clEnqueueWriteBuffer(H,H,U,size_t,size_t,const void*,U,const H*,H*);
int clEnqueueReadBuffer(H,H,U,size_t,size_t,void*,U,const H*,H*);
int clFinish(H);
int clReleaseMemObject(H);
int clReleaseKernel(H);
int clReleaseProgram(H);
int clReleaseCommandQueue(H);
int clReleaseContext(H);
}
static void ck(int ret,const char* name) {
    if(ret)throw std::runtime_error(std::string("OpenCL ")+name+" "+std::to_string(ret));
}
template<int(*Release)(H)> struct Handle {
    H p=nullptr;
    Handle()=default;
    Handle(const Handle&)=delete;
    Handle& operator=(const Handle&)=delete;
    operator H() const {return p;}
    void reset(H h=nullptr) {if(p)Release(p);p=h;}
    ~Handle(){reset();}
};
using Kernel=Handle<clReleaseKernel>;
using Buffer=Handle<clReleaseMemObject>;
static U powmod(U a,U exp,U p){
    W b=1,v=a;
    while(exp) {
        if(exp&1)b=b*v%p;
        v=v*v%p;
        exp>>=1;
    }
    return static_cast<U>(b);
}
struct Params { U p,neg,r2,scale; };
// The caller must give one thread exclusive ownership of this in-order queue.
class Gpu {
    Handle<clReleaseContext> ctx;
    Handle<clReleaseCommandQueue> queue;
    Handle<clReleaseProgram> program;
    H device=nullptr;
    Buffer tw,a,b,raw,carry;
    Kernel fft,c1,c2,c3;
    Params params[3]{};
    U capacity=0;
    void allocate(Buffer& v,size_t bytes) {
        int err;
        v.reset(clCreateBuffer(ctx,1,bytes,nullptr,&err));ck(err,"buffer");
    }
    void kernel(Kernel& v,const char* name) {
        int err;
        v.reset(clCreateKernel(program,name,&err));ck(err,name);
    }
    template<class T> void arg(H k,U i,const T& t) {
        ck(clSetKernelArg(k,i,sizeof(T),&t),"set arg");
    }
    void run(H k,size_t length,size_t width){
        ck(clEnqueueNDRangeKernel(queue,k,1,nullptr,&length,&width,0,nullptr,nullptr),"launch");
    }
    void send(H h,size_t off,size_t n,const void* data) {
        ck(clEnqueueWriteBuffer(queue,h,1,off,n,data,0,nullptr,nullptr),"write");
    }
    void receive(H h,size_t n,void* data) {
        ck(clEnqueueReadBuffer(queue,h,1,0,n,data,0,nullptr,nullptr),"read");
    }
    void transform(H out,H other,U L,U k,U s,U mode,U offset,U digits) {
        arg(fft,0,out);arg(fft,1,other);arg(fft,2,tw.p);arg(fft,3,L);
        arg(fft,4,k);arg(fft,5,s);arg(fft,6,mode);arg(fft,7,offset);arg(fft,8,digits);
        for(U i=0;i<3;++i)arg(fft,9+i,params[i]);
        run(fft,3ull<<(L-2),256);
    }
public:
    std::string name;
    unsigned calls=0;
    W buffer_bytes() const {
        return 196608ull+(capacity?4ull*(7ull*capacity+capacity/256+capacity/65536+2):0);
    }
    void init(const char* code) {
        H platforms[16]; U count=0;
        ck(clGetPlatformIDs(16,platforms,&count),"platforms");
        for(U i=0;i<std::min(16u,count);++i)
            if(!clGetDeviceIDs(platforms[i],4,1,&device,nullptr))break;
        if(!device)throw std::runtime_error("No OpenCL GPU");
        char label[512]{};
        ck(clGetDeviceInfo(device,0x102b,sizeof(label),label,nullptr),"device");
        name=label;
        int err;
        ctx.reset(clCreateContext(nullptr,1,&device,nullptr,nullptr,&err));ck(err,"context");
        queue.reset(clCreateCommandQueue(ctx,device,0,&err));ck(err,"queue");
        program.reset(clCreateProgramWithSource(ctx,1,&code,nullptr,&err));ck(err,"program");
        err=clBuildProgram(program,1,&device,"-cl-std=CL1.2",nullptr,nullptr);
        if(err) {
            char log[8192]{};
            clGetProgramBuildInfo(program,device,0x1183,sizeof(log),log,nullptr);
            throw std::runtime_error(std::string("OpenCL compile failed ")+log);
        }
        kernel(fft,"stage");
        kernel(c1,"crt_blocks");kernel(c2,"crt_super");kernel(c3,"crt_finish");
        const U primes[3]={2013265921u,1811939329u,469762049u};
        const U roots[3]={31,13,3};
        std::vector<U> tables(3*16384);
        for(unsigned i=0;i<3;++i) {
            U p=primes[i],inv=1;
            for(int j=0;j<5;++j)inv*=2-p*inv;
            const W R=(1ULL<<32)%p;
            params[i]={p,U(0-inv),U(R*R%p),0};
            const U w=powmod(roots[i],(p-1)>>26,p);
            if(powmod(w,1u<<25,p)!=p-1)throw std::logic_error("wrong NTT order");
            for(U j=0;j<2;++j){
                const U step=j?powmod(w,8192,p):w;
                W v=R;
                for(U l=0;l<8192;++l){
                    tables[i*16384+j*8192+l]=U(v);v=v*step%p;
                }
            }
        }
        allocate(tw,4*tables.size());
        send(tw,0,4*tables.size(),tables.data());
    }
    mpz_class multiply(const mpz_class& x,const mpz_class& y) {
        if(!x || !y)return 0;
        if(mpz_size(x.get_mpz_t())+mpz_size(y.get_mpz_t())>(1u<<25))
            throw std::runtime_error("oversized transform");
        const U nx=2*mpz_size(x.get_mpz_t()),ny=2*mpz_size(y.get_mpz_t());
        const U count=nx+ny;
        const U L=std::max(12u,32u-__builtin_clz(count-1));
        if(L>26)throw std::runtime_error("oversized transform");
        const U N=1u<<L;
        if(N>capacity){
            capacity=0;
            a.reset();b.reset();raw.reset();carry.reset();
            allocate(raw,4ull*N);allocate(a,12ull*N);allocate(b,12ull*N);
            allocate(carry,4ull*(N/256+N/65536+2));
            capacity=N;
        }
        ++calls;
        const bool sq=&x==&y;
        for(auto& pr:params)pr.scale=powmod(N,pr.p-2,pr.p);
        send(raw,0,4ull*nx,mpz_limbs_read(x.get_mpz_t()));
        if(!sq)send(raw,4ull*nx,4ull*ny,mpz_limbs_read(y.get_mpz_t()));
        // High, optional middle, and low groups of DIF stages.
        U high=(L<=18?L-10:(L-10)/2);
        U mid=L-10-high;
        auto fwd=[&](H o,U start,U len) {
            transform(o,raw,L,high,L-high,0,start,len);
            if(mid)transform(o,raw,L,mid,10,1,0,0);
            transform(o,raw,L,10,0,1,0,0);
        };
        fwd(a,0,nx);
        if(!sq)fwd(b,nx,ny);
        transform(a,b,L,10,0,sq?4:3,0,0);
        if(mid)transform(a,b,L,mid,10,2,0,0);
        transform(a,b,L,high,L-high,2,0,0);
        const U B=(count+255)/256,S=(B+255)/256;
        for(H k : {c1.p,c2.p,c3.p}){
            arg(k,0,a.p);arg(k,1,raw.p);arg(k,2,carry.p);arg(k,3,N);arg(k,4,count);
        }
        run(c1,256ull*B,256);
        if(B>256)run(c2,256ull*((S+255)/256),256);
        if(B>1)run(c3,256ull*S,256);
        mpz_class z;
        U limbs=count/2;
        auto rp=mpz_limbs_write(z.get_mpz_t(),limbs);
        receive(raw,4ull*count,rp);
        while(limbs && !rp[limbs-1])--limbs;
        const bool neg=(x<0)!=(y<0);
        mpz_limbs_finish(z.get_mpz_t(),neg?-mp_size_t(limbs):mp_size_t(limbs));
        return z;
    }
};
} // namespace ntt
