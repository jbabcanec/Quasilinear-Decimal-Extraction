"""Build a wide version of the Delta leaf and CLI. Preserve the 100M inputs."""
from pathlib import Path

root = Path(__file__).resolve().parent
tmp = root / "tmp"


def edit(s, a, b):
    if s.count(a) != 1:
        raise RuntimeError(f"expected one instance of {a!r}")
    return s.replace(a, b)


leaf = (root / "decimal_rapid_leaf.hpp").read_text(encoding="utf-8")
begin = leaf.index("    // Exact two-term contraction")
end = leaf.index("    // The outside spines", begin)
leaf = leaf[:begin] + """    // For i<2^27, P_i<2^88, odd(i)^3<2^81 and C*i^3<2^135.
    // The linear weight is <2^57. A W-term cleared sum is bounded
    // by W*2^(135*W+57); reserve extra limbs for unnormalized products,
    // shifts and the carry slot. No change to the series normalization.
    template<unsigned W> struct Fixed {
        mp_limb_t p[2*W+1],q[2*W+1],t[2*W+W/8+7];
        mp_size_t pn,qn,tn;
    };
    template<bool P,bool Q> static inline void pair(u64 k,Fixed<2>& z) {
        const u64 j=k+1,lin=chud_split::intercept+chud_split::slope*k;
        const u128 p=num(k),r=num(j);
        if constexpr(P) z.pn=mul128(z.p,p,r);
        if constexpr(Q) z.qn=mul128(z.q,cube(k>>__builtin_ctzll(k)),cube(j>>__builtin_ctzll(j)));
        // Form j^3*(C*lin) - P_j*(lin+B) as a three-limb difference.
        // Multiplying j^3 by C first could overflow a 128-bit temporary.
        const u128 u=cube(j),v=u128(10939058860032000ULL)*lin;
        const u128 lo=u128(u64(u))*u64(v);
        const u128 mid=(lo>>64)+(u>>64)*u64(v)+u64(u)*(v>>64);
        const u128 hi=(mid>>64)+(u>>64)*(v>>64);
        const u128 sub0=u128(u64(r))*(lin+chud_split::slope);
        const u128 sub1=(r>>64)*(lin+chud_split::slope)+(sub0>>64);
        const u128 minuend=(mid<<64)|u64(lo),sub=(sub1<<64)|u64(sub0);
        const u128 diff=minuend-sub;
        const u64 x=diff,y=diff>>64,b=hi-(sub1>>64)-(minuend<sub);
        const u64 a=p,c=p>>64;
        const u128 ax=u128(a)*x,ay=u128(a)*y+(ax>>64),ab=u128(a)*b+(ay>>64);
        const u128 cx=u128(c)*x+u64(ay),cy=u128(c)*y+u64(ab)+(cx>>64);
        const u128 top=u128(c)*b+(ab>>64)+(cy>>64);
        z.t[0]=ax;z.t[1]=cx;z.t[2]=cy;z.t[3]=top;z.t[4]=top>>64;
        z.tn=z.t[4]?5:(z.t[3]?4:(z.t[2]?3:2));
    }

""" + leaf[end:]
leaf = edit(leaf, "index<2^23", "index<2^27")
leaf = edit(leaf, "rhs[2*W+5]", "rhs[2*W+W/8+7]")
leaf = edit(leaf, "h>=(1ULL<<23)", "h>=(1ULL<<27)")
(tmp / "billion_leaf.hpp").write_bytes(leaf.encode())
main = (root / "decimal_extract_delta.cpp").read_text(encoding="utf-8")
main = edit(main, '"decimal_rapid_leaf.hpp"', '"tmp/billion_leaf.hpp"')
main = edit(main, 'argv[1],1,500000000,', 'argv[1],1,1000000000,')
main = edit(main, 'usage: extract_delta ', 'usage: extract_billion ')
(tmp / "billion_main.cpp").write_bytes(main.encode())
