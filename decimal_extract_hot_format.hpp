#pragma once
// Local, little-endian prime-residue files. CRC32C detects accidental
// corruption and stale layouts. Only use tables from a trusted builder.
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <chrono>
#include <string>
#include <stdexcept>
#include <algorithm>
#include <limits>
#if defined(__SSE4_2__)
#include <immintrin.h>
#endif

namespace hot {
using u32=std::uint32_t;
using u64=std::uint64_t;
using Time=std::chrono::steady_clock;
constexpr u32 capacity=8192,guard=96,max_position=700000001;
inline double seconds(Time::time_point start) {
    return std::chrono::duration<double>(Time::now()-start).count();
}
inline u32 number(const std::string& str,u32 a,u32 b) {
    if(str.empty() || str.find_first_not_of("0123456789")!=std::string::npos)
        throw std::invalid_argument("expected a positive decimal integer");
    const u64 n=std::stoull(str);
    if(n<a || n>b) throw std::out_of_range("argument out of range");
    return static_cast<u32>(n);
}
// With n=N-1, 10^N * 2^(-5v/2) < 2^-96, and 8 divides v.
inline u32 degree(u32 N) {
    return 8*((332193ULL*N+100000ULL*guard+1999999)/2000000);
}
inline u32 first(u32 v) { return std::max<u32>(257,1+v/2); }
inline u32 last(u32 v) {
    return std::min<u64>(max_position,(2000000ULL*(v/8)-100000ULL*guard)/332193);
}
struct Header {
    char magic[8]={'P','I','R','E','S','0','1','\0'};
    u32 v=0,count=0,words=capacity,precision=guard,reserved=0,crc=0;
};
struct Block {
    u32 index=0,used=0;
    std::array<u32,capacity> m{},r{};
    u32 crc=0;
};
static_assert(sizeof(Header)==32 && sizeof(Block)==12+8*capacity);
inline u32 checksum(const void* ptr,std::size_t len) {
    const auto* bytes=static_cast<const unsigned char*>(ptr);
    u32 c=~0u;
#if defined(__SSE4_2__) && defined(__x86_64__)
    while(len>=8) {
        u64 x;
        std::memcpy(&x,bytes,8);
        c=static_cast<u32>(_mm_crc32_u64(c,x));
        bytes+=8; len-=8;
    }
#endif
    while(len--) {
        c^=*bytes++;
        for(int bit=0;bit<8;++bit) c=(c>>1)^((0u-(c&1))&0x82f63b78u);
    }
    return ~c;
}
template<class T> inline u32 crc(const T& x) {
    return checksum(&x,sizeof(x)-sizeof(u32));
}
inline bool valid(const Header& h) {
    const Header spec;
    return std::memcmp(h.magic,spec.magic,8)==0 && h.crc==crc(h)
        && h.precision==guard && h.words==capacity && h.reserved==0
        && h.v>=degree(257) && h.v<=degree(max_position) && !(h.v%8)
        && h.count>0 && h.count<=2*h.v && first(h.v)<=last(h.v);
}
} // namespace hot

