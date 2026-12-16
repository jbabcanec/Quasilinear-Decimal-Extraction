// Restartable 12-digit decimal extraction. Read a single file in small
// blocks, checking each block before use. No GMP or FLINT dependency.
// g++ -O3 -march=native -std=c++17 -pthread -static decimal_extract_hot.cpp -o extract_hot.exe
#include "decimal_extract_hot_format.hpp"
#include <array>
#include <exception>
#include <iostream>
#include <mutex>
#include <thread>
#include <vector>
#include <memory>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace hot {
using u128=unsigned __int128;
constexpr u32 limb=24,base=1u<<limb;
constexpr u64 scale=1000000000000ULL;
using Columns=std::array<u64,4>;

inline u32 shift(u32 value,u32 m,u32 e) {
    u64 b=10;
    while(e) {
        if(e&1) value=value*b%m;
        b=b*b%m;
        e>>=1;
    }
    return value;
}
inline void scalar(Columns& cols,u32 x,u32 m,u32 e) {
    u64 r=shift(x,m,e);
    for(u64& col:cols) {
        r<<=limb;
        col+=r/m;
        r%=m;
    }
}
#if defined(__AVX2__) && defined(__FMA__)
// For m<2^25, centred residues stay below 0.51m in magnitude. The
// products including the factor 10 are exact in binary64. The rounded
// quotient before centring can err by less than 2^-20, so an FMA
// subtraction recovers an exact integer, again inside the bound.
inline __m256d centre(__m256d value,__m256d inv,__m256d m) {
    auto q=_mm256_round_pd(_mm256_mul_pd(value,inv),_MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC);
    return _mm256_fnmadd_pd(q,m,value);
}
inline __m256d load4(const u32* a) {
    return _mm256_cvtepi32_pd(_mm_loadu_si128(reinterpret_cast<const __m128i*>(a)));
}
inline u32 vector_part(Columns& cols,const Block& block,u32 exponent) {
    const auto one=_mm256_set1_pd(1),ten=_mm256_set1_pd(10);
    const auto unit=_mm256_set1_pd(base);
    constexpr u32 lanes=4;
    __m256d sums[4]={};
    const int top=exponent ? 31-__builtin_clz(exponent) : -1;
    u32 i=0;
    for(;i+4*lanes<=block.used;i+=4*lanes) {
        __m256d m[lanes],inv[lanes],z[lanes];
        for(u32 j=0;j<lanes;++j) {
            m[j]=load4(block.m.data()+i+4*j);
            inv[j]=_mm256_div_pd(one,m[j]);
            z[j]=one;
        }
        for(int k=top;k>=0;--k) {
            const auto factor=(exponent>>k)&1 ? ten : one;
            for(u32 j=0;j<lanes;++j)
                z[j]=centre(_mm256_mul_pd(_mm256_mul_pd(z[j],z[j]),factor),inv[j],m[j]);
        }
        for(u32 j=0;j<lanes;++j) {
            auto v=_mm256_mul_pd(load4(block.r.data()+i+4*j),z[j]);
            auto r=centre(v,inv[j],m[j]);
            const auto negative=_mm256_cmp_pd(r,_mm256_setzero_pd(),_CMP_LT_OQ);
            r=_mm256_add_pd(r,_mm256_and_pd(negative,m[j]));
            // Each quotient is below 2^24. Each nonintegral quotient is
            // at least 1/m > 2^-25 from an integer, larger than rounding
            // error in the binary64 division. Floor recovers each limb.
            for(int h=0;h<4;++h) {
                auto a=_mm256_mul_pd(r,unit);
                auto q=_mm256_floor_pd(_mm256_div_pd(a,m[j]));
                sums[h]=_mm256_add_pd(sums[h],q);
                r=_mm256_fnmadd_pd(q,m[j],a);
            }
        }
    }
    for(int h=0;h<4;++h) {
        double tmp[4];
        _mm256_storeu_pd(tmp,sums[h]);
        cols[h]+=static_cast<u64>(tmp[0]+tmp[1]+tmp[2]+tmp[3]);
    }
    return i;
}
#endif

inline void process(Columns& cols,const Block& block,u32 exponent,u32 bound,bool use_simd) {
    for(u32 i=0;i<block.used;++i)
        if(block.m[i]<2 || block.m[i]>bound || block.r[i]>=block.m[i])
            throw std::runtime_error("invalid prime residue");
    u32 i=0;
#if defined(__AVX2__) && defined(__FMA__)
    if(use_simd && bound<(1u<<25) && _MM_GET_ROUNDING_MODE()==_MM_ROUND_NEAREST)
        i=vector_part(cols,block,exponent);
#else
    (void)use_simd;
#endif
    for(;i<block.used;++i) scalar(cols,block.r[i],block.m[i],exponent);
}

// Return the exact cell for the sum of 96-bit floors. The decimal
// multiplication may require 136 bits, so split off the bottom 64 first.
inline std::string certify(const Columns& cols,u32 count) {
    constexpr u128 unit=u128(1)<<guard;
    u128 z=0;
    for(u64 col:cols) z=(z<<limb)+col;
    z&=unit-1;
    const u128 bot=u128(u64(z))*scale;
    const u128 top=(z>>64)*scale+(bot>>64);
    const u128 rem=(u128(u32(top))<<64)|u64(bot);
    const u128 error=(u128(count)+1)*scale;
    if(rem<=error || unit-rem<=error)
        throw std::runtime_error("ambiguous interval, no digits certified");
    const auto text=std::to_string(u64(top>>32));
    return std::string(12-text.size(),'0')+text;
}

#ifdef _WIN32
// Each worker owns one event and one buffer. All workers read from the
// same locked file, using absolute offsets. No mapped views or read-all.
struct WinHandle {
    HANDLE h;
    explicit WinHandle(HANDLE handle):h(handle) {
        if(!h || h==INVALID_HANDLE_VALUE) throw std::runtime_error("cannot open residue file or I/O event");
    }
    WinHandle(const WinHandle&)=delete;
    ~WinHandle() { CloseHandle(h); }
};
struct Input {
    WinHandle file;
    explicit Input(const char* path):file(CreateFileA(path,GENERIC_READ,FILE_SHARE_READ,
        nullptr,OPEN_EXISTING,FILE_ATTRIBUTE_NORMAL|FILE_FLAG_OVERLAPPED,nullptr)) {}
    using Event=WinHandle;
    static Event event() { return Event(CreateEventW(nullptr,TRUE,FALSE,nullptr)); }
    void read(void* data,DWORD len,u64 offset,Event& ev) const {
        OVERLAPPED op{};
        op.Offset=DWORD(offset); op.OffsetHigh=DWORD(offset>>32); op.hEvent=ev.h;
        DWORD got=0;
        if(!ReadFile(file.h,data,len,&got,&op)) {
            if(GetLastError()!=ERROR_IO_PENDING || !GetOverlappedResult(file.h,&op,&got,TRUE))
                throw std::runtime_error("residue read failure");
        }
        if(got!=len) throw std::runtime_error("short residue file");
    }
    u64 size() const {
        LARGE_INTEGER n;
        if(!GetFileSizeEx(file.h,&n)) throw std::runtime_error("file size failure");
        return n.QuadPart;
    }
};
#else
struct Input {
    std::unique_ptr<std::FILE,decltype(&std::fclose)> file{nullptr,&std::fclose};
    std::mutex lock;
    explicit Input(const char* path):file(std::fopen(path,"rb"),&std::fclose) {
        if(!file) throw std::runtime_error("cannot open residue file");
    }
    struct Event {};
    static Event event() { return {}; }
    void read(void* data,std::size_t len,u64 offset,Event&) {
        std::lock_guard<std::mutex> guard(lock);
        if(offset>static_cast<u64>(std::numeric_limits<long>::max()) ||
           std::fseek(file.get(),static_cast<long>(offset),SEEK_SET) ||
           std::fread(data,1,len,file.get())!=len) throw std::runtime_error("residue read failure");
    }
    u64 size() const {
        if(std::fseek(file.get(),0,SEEK_END)) throw std::runtime_error("file size failure");
        return std::ftell(file.get());
    }
};
#endif

struct Reader {
    Input file;
    Header h;
    std::mutex lock;
    u32 blocks=0;
    std::exception_ptr failure;
    explicit Reader(const char* path):file(path) {
        auto ev=Input::event();
        file.read(&h,sizeof(h),0,ev);
        if(!valid(h)) throw std::runtime_error("bad residue file header");
        blocks=(h.count+capacity-1)/capacity;
        if(file.size()!=sizeof(h)+blocks*sizeof(Block))
            throw std::runtime_error("residue file length mismatch");
    }
    std::string extract(u32 position,unsigned threads,bool simd) {
        if(position<first(h.v) || position>last(h.v))
            throw std::out_of_range("table covers positions "+std::to_string(first(h.v))+
                                    " through "+std::to_string(last(h.v)));
        const u32 exponent=position-1-h.v/2;
        threads=std::min<unsigned>(threads,blocks);
        std::vector<Columns> totals(threads);
        auto run=[&](unsigned id) {
            try {
                Block b;
                Columns sum{};
                auto ev=Input::event();
                for(u32 i=id;i<blocks;i+=threads) {
                    file.read(&b,sizeof(b),sizeof(h)+i*sizeof(b),ev);
                    if(b.index!=i || b.used!=std::min(capacity,h.count-i*capacity) || b.crc!=crc(b))
                        throw std::runtime_error("residue checksum or index failure");
                    process(sum,b,exponent,2*h.v,simd);
                }
                totals[id]=sum;
            } catch(...) {
                std::lock_guard<std::mutex> guard(lock);
                if(!failure) failure=std::current_exception();
            }
        };
        std::vector<std::thread> pool;
        pool.reserve(threads-1);
        try {
            for(unsigned t=1;t<threads;++t) pool.emplace_back(run,t);
        } catch(...) {
            for(auto& t:pool) t.join();
            throw;
        }
        run(0);
        for(auto& t:pool) t.join();
        if(failure) std::rethrow_exception(failure);
        Columns total{};
        for(const auto& row:totals) for(unsigned i=0;i<4;++i) total[i]+=row[i];
        return certify(total,h.count);
    }
};
} // namespace hot
int main(int argc,char** argv) {
    using namespace hot;
    try {
        if(argc<3) throw std::invalid_argument("usage: extract_hot FILE POSITION [POSITION ...] [--serve] [--timing] [--scalar] [--threads=T]");
        unsigned threads=std::max(1u,std::min(16u,std::thread::hardware_concurrency()));
        bool timing=false,simd=true,serve=false;
        std::vector<u32> positions;
        for(int i=2;i<argc;++i) {
            const std::string s=argv[i];
            if(s=="--timing") timing=true;
            else if(s=="--serve") serve=true;
            else if(s=="--scalar") simd=false;
            else if(s.rfind("--threads=",0)==0) threads=number(s.substr(10),1,64);
            else positions.push_back(number(s,257,max_position));
        }
        auto query=[&](u32 N) {
            const auto t=Time::now();
            Reader reader(argv[1]);
            auto digits=reader.extract(N,threads,simd);
            const double ms=seconds(t)*1000;
            std::cout<<digits<<std::endl;
            if(timing) std::cerr<<"{\"N\":"<<N<<",\"certified\":true,\"records\":"<<reader.h.count
                <<",\"v\":"<<reader.h.v<<",\"read_and_compute_ms\":"<<ms<<"}\n";
        };
        if(positions.empty() && !serve) throw std::invalid_argument("expected a position");
        for(u32 n:positions) query(n);
        if(serve) {
            Reader r(argv[1]);
            std::cerr<<"Enter positions "<<first(r.h.v)<<" through "<<last(r.h.v)<<", or q to quit.\n";
            std::string s;
            while(std::cin>>s && s!="q" && s!="quit") {
                try { query(number(s,257,max_position)); }
                catch(const std::exception& ex) { std::cerr<<ex.what()<<"\n"; }
            }
        }
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}

