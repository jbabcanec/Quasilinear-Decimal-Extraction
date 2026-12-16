#pragma once
// Include inside namespace halves, after decimal_next_split.hpp.
namespace compact_tree {
using paired_tree::Factors;
using paired_tree::Halves;
static constexpr u64 tiles=cpu_tree::tiles;
static_assert(tiles==64,"the compact schedule uses 64 tiles");

// Write into the final limb range so the binary shift cannot trigger a
// full-size realloc. Leave headroom for the following addition.
static mpz_class shifted_product(const mpz_class& a,const mpz_class& b,u64 shift) {
#if defined(USE_FLINT) && GMP_NUMB_BITS==64
    const mp_size_t an=mpz_size(a.get_mpz_t()),bn=mpz_size(b.get_mpz_t());
    if(an>=512 && bn>=512) {
        const mp_size_t offset=shift/64,n=an+bn;
        const unsigned rem=shift%64;
        mpz_class z;
        mp_ptr out=mpz_limbs_write(z.get_mpz_t(),offset+n+3);
        mp_ptr p=out+offset;
        const auto x=mpz_limbs_read(a.get_mpz_t()),y=mpz_limbs_read(b.get_mpz_t());
        if(an>=bn) cpu_fft_product(p,x,an,y,bn);
        else cpu_fft_product(p,y,bn,x,an);
        std::memset(out,0,offset*sizeof(mp_limb_t));
        p[n]=rem?mpn_lshift(p,p,n,rem):0;
        mp_size_t used=offset+n+1;
        while(!out[used-1]) --used;
        const bool neg=(mpz_sgn(a.get_mpz_t())<0)!=(mpz_sgn(b.get_mpz_t())<0);
        mpz_limbs_finish(z.get_mpz_t(),neg?-used:used);
        return z;
    }
#endif
    auto z=big_product(a,b);
    z<<=bitcount(shift);
    return z;
}

static mpz_class merge(mpz_class a,mpz_class b,Factors f,const mpz_class& scale,u64 m,u64 h) {
    const int e=edge_split::ternary_sum(m)-edge_split::ternary_sum(h);
    const u64 shift=chud_split::binary_scale(m,h);
    mpz_class t;
    if(f.left==1 && !e) {
        t=shifted_product(a,scale,shift);
    } else {
        auto g=f.left==1 ? scale : big_product(scale,f.left);
        mpz_class().swap(f.left);
        edge_split::adjust_three(g,e);
        t=shifted_product(a,g,shift);
    }
    mpz_class().swap(a);
    if(f.right==1) t+=b;
    else t+=big_product(b,f.right);
    return t;
}

// Each wave consumes adjacent pairs in reverse interval order. A worker
// owns both slots until their merged numerator replaces the right child.
// The count of simultaneous parents halves as their widths double.
static Halves evaluate(u64 n,unsigned threads,unsigned lanes=8) {
    if(n%tiles || n<tiles*128 || n>UINT32_MAX/18 || !threads || !lanes)
        throw std::invalid_argument("unsupported compact tree parameters");
    const u64 width=n/tiles;
    std::vector<mpz_class> values(tiles);
    std::vector<Factors> edges(tiles/4);
    mpz_class scale;
    auto wave=[&](u64 stride,const next_tile::Plan* plan) {
        const u64 w=width*stride,parents=tiles/(2*stride);
        const u64 jobs=std::min<u64>({threads,parents,1+(lanes-1)/stride});
        std::atomic<u64> cursor{0};
        mpz_class square;
        parallel_for(jobs,threads,[&](std::size_t) {
            for(;;) {
                const auto i=cursor.fetch_add(1,std::memory_order_relaxed);
                if(i>=parents) {
                    if(i==parents && parents>2) square=big_product(scale,scale);
                    break;
                }
                const u64 h=n-2*i*w,r=2*i*stride;
                auto f=plan?plan->edge(h-2*w,h-w,h):std::move(edges[parents+i]);
                values[r]=merge(std::move(values[r+stride]),std::move(values[r]),
                                std::move(f),scale,h-w,h);
            }
        });
        if(parents>2) scale.swap(square);
    };
    {
        const auto primes=cpu_tree::sieve(n,threads);
        const next_tile::Plan plan(width,primes);
        // Only the large, unscaled edges are retained across waves. Give
        // their generation access to all available workers in the tile phase.
        parallel_for(tiles+edges.size(),threads>4?threads-1:threads,[&](std::size_t i) {
            if(!i) {
                scale=power(10005,3*width);
            } else if(i<edges.size()) {
                const u64 level=bits(i),w=width*(tiles>>level);
                const u64 h=n-2*w*(i-(1ULL<<(level-1)));
                edges[i]=plan.edge(h-2*w,h-w,h);
            } else {
                const u64 j=i-edges.size(),h=n-j*width;
                values[j]=plan.block(h-width,h,h-width,h).t;
            }
        });
        wave(1,&plan);
        wave(2,&plan);
    }
    for(u64 stride=4;stride<=tiles/4;stride*=2) wave(stride,nullptr);
    if(edges[1].left!=1) throw std::logic_error("unexpected top multiplier");
    // Q is first needed here. Its binary shift commutes with division by 3^s.
    auto q=shifted_product(scale,scale,chud_split::binary_scale(0,n/2));
    mpz_class().swap(scale);
    edge_split::adjust_three(q,-edge_split::ternary_sum(n/2));
    auto t=std::move(values[tiles/2]);
    mpz_addmul_ui(t.get_mpz_t(),q.get_mpz_t(),chud_split::intercept);
    return {std::move(t),std::move(q),std::move(values[0]),std::move(edges[1].right),n/2};
}
} // namespace compact_tree
