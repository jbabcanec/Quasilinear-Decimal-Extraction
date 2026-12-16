#pragma once

// Shared high-digit weights for the beta projection.  See
// validation/beta_lucas.py for the rational recurrence and low-digit split.
#include <gmpxx.h>
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <utility>

namespace beta_high {

struct Weights {
    mpz_class l, x, y, d;
};

namespace detail {
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using i128 = __int128;
using u128 = unsigned __int128;

inline mpz_class from_wide(i128 x) {
    const u128 mag = x < 0 ? -x : x;
    mpz_class z;
    if (mag <= UINT32_MAX) z = static_cast<u32>(mag);
    else mpz_import(z.get_mpz_t(), 1, 1, sizeof(mag), 0, 0, &mag);
    if (x < 0) z = -z;
    return z;
}

struct Gaussian { mpz_class x, y; };

// A segment of length s maps (x,J) to
//   (u*x/d, v*x/d + F^s*J).
// It adds (l*x/d, (r*x+t*J)/d) to the two output sums.
struct Segment {
    mpz_class u, l, d;
    Gaussian v, r, t;
};

template<bool Complex>
inline Gaussian times(const Gaussian& z, const mpz_class& x) {
    if constexpr (Complex) return {z.x*x, z.y*x};
    else return {z.x*x, 0};
}

template<bool Complex>
inline void add_product(Gaussian& z, const Gaussian& v, const mpz_class& x) {
    mpz_addmul(z.x.get_mpz_t(), v.x.get_mpz_t(), x.get_mpz_t());
    if constexpr (Complex) mpz_addmul(z.y.get_mpz_t(), v.y.get_mpz_t(), x.get_mpz_t());
}

// F=-4, 2+2i, or 1+i. Conjugate at the end for negative imaginary parts.
template<bool Complex, bool Single>
inline void shift(Gaussian& z, u32 n) {
    if constexpr (Complex) {
        // (2+2i)^2=8i.
        if (n & 1) {
            mpz_class x = z.x - z.y;
            z.y += z.x;
            z.x.swap(x);
        }
        if (n & 2) {
            z.x.swap(z.y);
            z.x = -z.x;
        }
        if (n & 4) {
            z.x = -z.x;
            z.y = -z.y;
        }
        const auto bits = static_cast<mp_bitcnt_t>(n/2 + (Single ? 0ULL : n));
        z.x <<= bits;
        z.y <<= bits;
    } else {
        z.x <<= static_cast<mp_bitcnt_t>(2ULL*n);
        if (n & 1) z.x = -z.x;
    }
}

template<bool Complex, bool Single>
inline Segment leaf(u32 q, u32 c, u32 a, u32 lo, u32 hi) {
    i128 u=1, d=1, l=0, vx=0, vy=0, wx=1, wy=0;
    i128 rx=0, ry=0, tx=0, ty=0;
    for (u32 h=lo; h<hi; ++h) {
        const i128 denominator = c-a*h, step=static_cast<i128>(h)+1;
        const i128 factor = denominator*step;
        l = l*factor + step*u;
        rx = rx*factor + step*vx;
        tx = tx*factor + step*wx;
        if constexpr (Complex) {
            ry = ry*factor + step*vy;
            ty = ty*factor + step*wy;
            constexpr int magnitude = Single ? 1 : 2;
            const i128 next_vx = u + magnitude*(vx-vy), next_wx = magnitude*(wx-wy);
            vy = magnitude*(vx+vy)*factor;
            wy = magnitude*(wx+wy)*factor;
            vx = next_vx*factor;
            wx = next_wx*factor;
        } else {
            vx = (u-4*vx)*factor;
            wx = -4*wx*factor;
        }
        u *= (static_cast<i128>(h)-q)*denominator;
        d *= factor;
    }
    return {from_wide(u), from_wide(l), from_wide(d),
            {from_wide(vx), from_wide(vy)}, {from_wide(rx), from_wide(ry)},
            {from_wide(tx), from_wide(ty)}};
}

template<bool Complex, bool Single=false>
inline Segment split(u32 q, u32 c, u32 a, u32 lo, u32 hi, u32 pack) {
    if (hi-lo <= pack) return leaf<Complex,Single>(q,c,a,lo,hi);
    const u32 mid = lo+(hi-lo)/2;
    const auto left = split<Complex,Single>(q,c,a,lo,mid,pack);
    const auto right = split<Complex,Single>(q,c,a,mid,hi,pack);
    Segment z;
    z.d = left.d*right.d;
    z.u = left.u*right.u;
    z.l = left.l*right.d + right.l*left.u;

    z.v = times<Complex>(left.v,right.d);
    shift<Complex,Single>(z.v,hi-mid);
    add_product<Complex>(z.v,right.v,left.u);

    z.t = times<Complex>(right.t,left.d);
    shift<Complex,Single>(z.t,mid-lo);
    add_product<Complex>(z.t,left.t,right.d);

    z.r = times<Complex>(left.r,right.d);
    add_product<Complex>(z.r,right.r,left.u);
    add_product<Complex>(z.r,right.t,left.v.x);
    if constexpr (Complex) {
        mpz_submul(z.r.x.get_mpz_t(),right.t.y.get_mpz_t(),left.v.y.get_mpz_t());
        mpz_addmul(z.r.y.get_mpz_t(),right.t.x.get_mpz_t(),left.v.y.get_mpz_t());
    }
    return z;
}

struct Pair { u32 x, y; };

struct Mod {
    const u32 p;
    const u64 reciprocal;
    explicit Mod(u32 prime): p(prime), reciprocal(UINT64_MAX/prime) {}
    u32 add(u32 x,u32 y) const {
        const u64 s = static_cast<u64>(x)+y;
        return static_cast<u32>(s>=p ? s-p : s);
    }
    u32 neg(u32 x) const { return x ? p-x : 0; }
    u32 sub(u32 x,u32 y) const { return x>=y ? x-y : p-(y-x); }
    u32 mul(u32 x,u32 y) const {
        const u64 v = static_cast<u64>(x)*y;
        // For odd p the reciprocal is floor(2^64 / p).
        const u64 q = static_cast<u64>((static_cast<u128>(v)*reciprocal)>>64);
        const u64 r = v-q*p;
        return static_cast<u32>(r>=p ? r-p : r);
    }
    Pair product(Pair x,Pair y) const {
        return {sub(mul(x.x,y.x),mul(x.y,y.y)), add(mul(x.x,y.y),mul(x.y,y.x))};
    }
    Pair times(Pair z,u32 n) const { return {mul(z.x,n),mul(z.y,n)}; }
    Pair plus(Pair x,Pair y) const { return {add(x.x,y.x),add(x.y,y.y)}; }
    Pair rotate(Pair z,u32 turns) const {
        if (turns & 1) z = {neg(z.y),z.x};
        if (turns & 2) z = {neg(z.x),neg(z.y)};
        return z;
    }
    u32 power(u32 x,u64 e) const {
        u32 r=1;
        while (e) {
            if (e&1) r=mul(r,x);
            e>>=1;
            if (e) x=mul(x,x);
        }
        return r;
    }
    Pair base_power(u32 a,u64 e) const {
        if (a==2) {
            const u32 mag = power(2,2*e);
            return {(e&1) ? neg(mag) : mag, 0};
        }
        const u32 mag = power(2,3*(e/2)+(e&1));
        return rotate({mag,(e&1) ? mag : 0},static_cast<u32>(e/2));
    }
    // (1+2i)^e.  Two products per squaring and only additions at set bits.
    Pair one_two(u32 e) const {
        Pair z{1,0};
        if (!e) return z;
        for (u32 bit=1u<<(31-__builtin_clz(e)); bit; bit>>=1) {
            z = {mul(add(z.x,z.y),sub(z.x,z.y)),mul(add(z.x,z.x),z.y)};
            if (e&bit) z = {sub(z.x,add(z.y,z.y)),add(z.y,add(z.x,z.x))};
        }
        return z;
    }
    u32 reduce(const mpz_class& z) const {
        return static_cast<u32>(mpz_fdiv_ui(z.get_mpz_t(),p));
    }
};
} // namespace detail

// sign=0 for F=-4, +1 for 2+2i, -1 for 2-2i. Return the same
// unreduced common denominator as validation/beta_lucas.py.
inline Weights high_transfer(std::uint32_t q, std::uint32_t c, std::uint32_t a, int sign) {
    using namespace detail;
    if (!c || (a!=1 && a!=2) || sign < -1 || sign > 1)
        throw std::invalid_argument("invalid high-row parameters");
    const u32 count=(c-1)/a+1;
    if (count==1) return {1,0,0,c};
    // Every leaf component grows by at most 5*max(c,q)^2 per step.
    const u32 pack=124/(2*(32-__builtin_clz(std::max(c,q)))+3);
    auto s = sign ? split<true>(q,c,a,0,count,pack) : split<false>(q,c,a,0,count,pack);
    if (sign<0) s.r.y=-s.r.y;
    return {std::move(s.l),std::move(s.r.x),std::move(s.r.y),std::move(s.d)};
}

// Return (-1)^n V (l W_b + (x+iy) Z)/d modulo p, before the real
// or -4 times imaginary projection. The caller supplies W_b iff b<r.
inline std::pair<std::uint32_t,std::uint32_t> scaled(
        std::uint32_t n, std::uint32_t p, std::uint32_t a,
        const Weights& w, std::uint32_t low_re, std::uint32_t low_im) {
    using namespace detail;
    if (p<3 || !(p&1) || (a!=1 && a!=2))
        throw std::invalid_argument("invalid high-row modulus or family");
    const Mod m(p);
    const u64 A = a==2 ? 2*(static_cast<u64>(n)+n/2)+1 : n+2ULL*n/3;
    const u32 b = static_cast<u32>((a==2 ? (A+p)/2 : A)%p);
    const u32 r=n%p;
    const u32 den=m.reduce(w.d);
    if (!den) throw std::domain_error("high-row denominator divisible by prime");
    const u32 inverse=den==1 ? 1 : m.power(den,p-2);
    const u32 l=m.reduce(w.l);
    const Pair R{m.reduce(w.x),m.reduce(w.y)};
    Pair low{low_re,low_im}, z{0,0};
    if (b>=r || R.x || R.y) {
        const Pair tail = a==2 ? Pair{m.power(m.neg(5%p),r),0} : m.one_two(r);
        if (b>=r) {
            low=m.product(m.base_power(a,b-r),tail);
            const Pair F = a==2 ? Pair{m.neg(4%p),0} : Pair{2,p%4==1 ? 2u : p-2};
            z=m.product(F,low);
        } else {
            z=m.product(m.base_power(a,static_cast<u64>(b)+p-r),tail);
        }
    }
    Pair out=m.plus(m.times(low,l),m.product(R,z));
    if (a==2) {
        const u32 mag=m.mul(inverse,2u<<(n&1));
        out=m.times(out,((n+n/2)&1) ? m.neg(mag) : mag);
    } else {
        // (-1)^n (-1+2i)^n = (1-2i)^n.
        auto scale=m.one_two(n);
        scale.y=m.neg(scale.y);
        scale=m.rotate(scale,0u-n/3);
        if (n%3==1) scale=m.plus(scale,scale);
        if (n%3==2) scale={m.add(scale.x,scale.y),m.sub(scale.y,scale.x)};
        out=m.product(out,m.times(scale,inverse));
    }
    return {out.x,out.y};
}

// Single-family analogue with B=1+i, F=B^p=1±i, and A=2v.
inline Weights single_transfer(std::uint32_t q, std::uint32_t c, int sign) {
    using namespace detail;
    if (!c || (sign!=1 && sign!=-1))
        throw std::invalid_argument("invalid single-family high-row parameters");
    if (c==1) return {1,0,0,1};
    const u32 pack=124/(2*(32-__builtin_clz(std::max(c,q)))+3);
    auto s=split<true,true>(q,c,1,0,c,pack);
    if (sign<0) s.r.y=-s.r.y;
    return {std::move(s.l),std::move(s.r.x),std::move(s.r.y),std::move(s.d)};
}

// No external scale or sign. Supply the low coefficient only when b<r.
inline std::pair<std::uint32_t,std::uint32_t> single(
        std::uint32_t v, std::uint32_t p, const Weights& w,
        std::uint32_t low_re, std::uint32_t low_im) {
    using namespace detail;
    if (p<3 || !(p&1)) throw std::invalid_argument("invalid single-family modulus");
    const Mod m(p);
    const u32 r=v%p;
    const u32 b=m.add(r,r);
    const u32 den=m.reduce(w.d);
    if (!den) throw std::domain_error("high-row denominator divisible by prime");
    const u32 inverse=den==1 ? 1 : m.power(den,p-2);
    const u32 l=m.reduce(w.l);
    const Pair R{m.reduce(w.x),m.reduce(w.y)};
    // b=2r or 2r-p, hence b+p-r equals p+r or r. In both
    // cases the common product B^r (B-1)^r is (-1+i)^r.
    const auto lambda_power = [&]() {
        const u32 mag=m.power(2,r/2);
        return m.rotate({mag,(r&1) ? mag : 0},r+r/2);
    };
    Pair out;
    if (b>=r) {
        const Pair F{1,p%4==1 ? 1u : p-1};
        out=m.product(lambda_power(),m.plus({l,0},m.product(R,F)));
    } else {
        out=m.times({low_re,low_im},l);
        if (R.x || R.y) out=m.plus(out,m.product(R,lambda_power()));
    }
    out=m.times(out,inverse);
    return {out.x,out.y};
}

} // namespace beta_high
