#pragma once
// Include inside namespace halves, after decimal_stride_split.hpp.
namespace delta_tree {
using paired_tree::Factors;
using compact_tree::shifted_product;

// Each active worker owns both child slots and releases operands as soon
// as the corresponding product is done. The only shared large input is
// the odd normalization factor for the current width.
static mpz_class left_scale(const mpz_class& scale, mpz_class multiplier) {
    if (multiplier == 1) return scale;
    return big_product(scale, multiplier);
}
static mpz_class merge(mpz_class a, mpz_class b, Factors f,
                       const mpz_class& scale, u64 w, bool trim) {
    mpz_class t;
    if (f.left == 1) t = shifted_product(a, scale, 18*w);
    else {
        auto g = big_product(scale, f.left);
        mpz_class().swap(f.left);
        t = shifted_product(a, g, 18*w);
    }
    mpz_class().swap(a);
    t += stride_tree::suffix_product(b, f.right, w, trim);
    return t;
}

// A first-fit FFT arena retains its high-water mark. Reduce the number
// of independent products as the operands grow. The FLINT worker pool
// gives each caller its share of the remaining transform threads.
static stride_tree::Result evaluate(u64 n, unsigned threads, u64 tiles) {
    if (!threads || tiles < 4 || tiles > 256 || (tiles & (tiles-1)) ||
        n%tiles || n < tiles*128 || n > UINT32_MAX/18)
        throw std::invalid_argument("unsupported slender tree parameters");
    const u64 width = n/tiles;
    std::vector<mpz_class> values(tiles);
    // Upper edges are small before multiplying by powers of 10005.
    // Lower edges are produced on demand, one per active parent.
    std::vector<Factors> edges(std::max<u64>(4,tiles/4));
    mpz_class scale = power(10005, 3*width);
    auto wave = [&](u64 stride, const rapid_tile::Plan* plan) {
        const u64 w = width*stride, parents = tiles/(2*stride);
        const u64 jobs = std::min<u64>({threads, parents, std::max<u64>(2, parents/4)});
        std::atomic<u64> cursor{0};
        mpz_class square;
        parallel_for(jobs, threads, [&](std::size_t) {
            for (;;) {
                const u64 i = cursor.fetch_add(1, std::memory_order_relaxed);
                if (i >= parents) {
                    if (i == parents) square = big_product(scale,scale);
                    return;
                }
                const u64 r = 2*i*stride, h = n-2*i*w;
                auto f = plan ? plan->edge(h-2*w,h-w,h) : std::move(edges[parents+i]);
                values[r] = merge(std::move(values[r+stride]),std::move(values[r]),
                                  std::move(f),scale,w,i==0);
            }
        });
        scale.swap(square);trace("wave");
    };

    u64 stride = 1;
    {
        const auto primes = cpu_tree::sieve(n,threads);
        rapid_tile::Plan plan(width,primes,512);
        plan.cache.build(primes,threads,1024);
        parallel_for(tiles+edges.size()-1,threads,[&](std::size_t i) {
            const u64 id = i+1;
            if (id < edges.size()) {
                const u64 level = bits(id), w = width*(tiles>>level);
                const u64 h = n-2*w*(id-(1ULL<<(level-1)));
                edges[id] = plan.edge(h-2*w,h-w,h);
            } else {
                const u64 j = id-edges.size(), h = n-j*width;
                auto& v = values[j];
                v = plan.block(h-width,h,h-width,h).t;
                stride_tree::normalize(v,h);
                if (j != tiles-1) return;
                const mpz_class a = scale*static_cast<unsigned long>(paired_tree::base::intercept);
                v += a << bitcount(18*width);
            }
        });
        trace("tiles");while (tiles/(2*stride) >= edges.size()) {
            wave(stride,&plan);
            stride *= 2;
        }
    }
    for (; stride < tiles/4; stride *= 2) wave(stride,nullptr);
    if (edges[1].left != 1) throw std::logic_error("unexpected slender top multiplier");

    // Four pieces remain. Preserve the same delayed right pair as Stride.
    const u64 unit = tiles/4, w = n/4;
    auto t = merge(std::move(values[3*unit]),std::move(values[2*unit]),
                   std::move(edges[3]),scale,w,false);
    auto q = big_product(scale,scale);
    auto factor = left_scale(scale,std::move(edges[2].left));
    return {std::move(t),std::move(q),{},std::move(edges[1].right),n/2,
            {std::move(values[unit]),std::move(factor),std::move(values[0]),
             std::move(edges[2].right),w,true}};
}
} // namespace delta_tree
