#pragma once
// Include in namespace halves after decimal_tile_fast.hpp. The supplied
// prime list must contain all odd primes through six times the last index.
namespace rapid_tile {
using fast_tile::Primes;
using Word=fast_tile::Plan::Word;

struct Plan : rapid_leaf::Plan {
    using Base=rapid_leaf::Plan;
    unsigned shift;
    u64 maximum;

    // Binary splitting remains cheaper on short tiles. The optional cell
    // size is the length below which the original cancellation is used.
    Plan(u64 width,const Primes& prime_list,u64 cell_size=512)
        : Base(width,prime_list,width<=4096 ? 4096 : cell_size),
          shift(static_cast<unsigned>(bits(cutoff)-1)),maximum(width) {
        if(cell_size<128 || (cell_size&(cell_size-1)))
            throw std::invalid_argument("expected a power-of-two tile cell >= 128");
    }

    // Reuse the interior of overlapping prime intervals during one call.
    // Only the two partial ends and the small prime powers stay ungrouped.
    struct CachedProducts {
        u64 size=0;
        std::vector<mpz_class> items;
        void build(const Primes& ps,unsigned threads,u64 d) {
            if(!d)throw std::invalid_argument("empty prime group");
            size=d;
            items.resize(ps.size()/size);
            parallel_for(items.size(),threads,[&](std::size_t j){
                auto start=ps.begin()+size*j;
                items[j]=prime_product(Primes(start,start+size));
            });
        }
        struct Parts:Primes{std::vector<unsigned> bulk;};
        void append(Parts& out,const Primes& ps,u64 l,u64 r) const {
            if(items.empty()){
                out.insert(out.end(),ps.begin()+l,ps.begin()+r);
                return;
            }
            const u64 first=std::min(r,(l+size-1)/size*size);
            out.insert(out.end(),ps.begin()+l,ps.begin()+first);
            u64 i=first;
            for(;i+size<=r;i+=size)out.bulk.push_back(i/size);
            out.insert(out.end(),ps.begin()+i,ps.begin()+r);
        }
        mpz_class prod(const Parts& list,u64 i,u64 j) const {
            if(j==i+1)return items[list.bulk[i]];
            const u64 m=(i+j)/2;
            if(j==i+2)return big_product(items[list.bulk[i]],items[list.bulk[i+1]]);
            return big_product(prod(list,i,m),prod(list,m,j));
        }
        mpz_class result(const Parts& list) const {
            if(list.bulk.empty())return prime_product(list);
            auto v=prod(list,0,list.bulk.size());
            if(!list.empty())v=big_product(v,prime_product(list));
            return v;
        }
    } cache;
    fast_tile::Factors edge(u64 l,u64 m,u64 h) const {
        CachedProducts::Parts a,b,cube;
        const u64 w=std::min(m-l,h-m);

        auto collect=[&](u64 p,u64 q) {
            const u64 r=std::uint32_t(m)%std::uint32_t(q);
            const unsigned f=chud_split::Plan::hits(r,q,p==3);
            if(!f) return;
            const unsigned g=r<m-l?0:chud_split::Plan::hits(r-(m-l),q,p==3);
            if(r+h-m>=q) {
                for(unsigned i=0;i<g;++i) a.push_back(static_cast<std::uint32_t>(p));
            } else {
                for(unsigned i=g;i<f;++i) b.push_back(static_cast<std::uint32_t>(p));
            }
        };
        for(const u64 p:ps) {
            if(p*p>6*m) break;
            for(u64 q=p*p;q<=6*m;q*=p) if(q>w) collect(p,q);
        }
        // For small p enumerating floor(m/p) ranges one by one is costly.
        // Test such primes directly, and copy contiguous ranges above cut.
        const u64 cut=std::max<u64>(w,65536);
        auto it=std::upper_bound(ps.begin(),ps.end(),w);
        for(;it!=ps.end() && *it<=cut && *it<=6*m;++it) collect(*it,*it);
        auto range=[&](CachedProducts::Parts& out,u64 x,u64 y){
            x=std::max(x,cut);
            if(x<y) {
                const auto lo=std::upper_bound(it,ps.end(),x);
                const auto hi=std::upper_bound(lo,ps.end(),y);
                cache.append(out,ps,lo-ps.begin(),hi-ps.begin());
            }
        };
        for(u64 i=0;i<=m/cut;++i) {
            const u64 x=m/(i+1),y=h/(i+1);
            // The three left ranges for d=1,3,5 are nested. Extract
            // their intersection once and cube its product at the end.
            const u64 z=std::min(y,6*l/(6*i+5));
            range(cube,x,z);
            for(u64 d:{1ULL,3ULL,5ULL}) {
                const u64 v=6*l/(6*i+d),u=6*m/(6*i+d);
                range(a,std::max(x,z),std::min(y,v));
                range(b,std::max(y,v),u);
            }
        }
        auto left=cache.result(a);
        const auto c=cache.result(cube);
        if(c!=1) {
            const auto c2=big_product(c,c);
            left=big_product(c2,left==1?c:big_product(c,left));
        }
        return {std::move(left),cache.result(b)};
    }

    struct Run {
        const Plan& plan;
        const Word l,h,M;
        // A pair consists of a numerator at i and its denominator at j.
        // In the formula for a term indexed by k, the numerator occurs
        // for i<=k and the denominator for k<j. After cancelling the
        // common p, a single p remains exactly for i<=k<j. Cell endpoint
        // contributions are already in their locally computed T values.
        struct Row {
            Primes gap;   // complete subtrees strictly between endpoint cells
            Primes cube;  // all three numerator hits predate this tile
            Primes tail;  // denominator lies beyond this tile
        };
        std::vector<Row> rows;

        // Right-align cells in a complete binary tree. The leftmost real
        // cell may be short, and all wholly empty subtrees are ignored.
        Run(const Plan& p,Word first,Word last)
            : plan(p),l(first),h(last),M(1u<<(bits(h-l-1)-p.shift)),rows(2*M) {}
        Word cell(Word i) const {return M-1-((h-i)>>plan.shift);}

        // Cover the half-open interval [a,b) by maximal dyadic subtrees.
        // Each stored prime multiplies exactly one child at a later merge.
        void cover(Word a,Word b,Word p) {
            for(a+=M,b+=M;a<b;a>>=1,b>>=1) {
                if(a&1) rows[a++].gap.push_back(p);
                if(b&1) rows[--b].gap.push_back(p);
            }
        }
        void tail(Word i,Word p) {
            const auto a=cell(i);
            if(a+1<M)rows[M+a].tail.push_back(p);
        }
        void cube(Word j,Word p) {
            const auto b=cell(j);
            if(b)rows[M+b].cube.push_back(p);
        }
        void events(Word p,Word q) {
            // q=p^e. Only one of the three progressions has a 3-hit.
            // If q fits a complete cell, its gap cannot contain such
            // a cell. Only the first period may span a ragged left cell.
            const Word first=l-l%q;
            const Word limit=q<=plan.cutoff ? first+1 : h;
            const Word u=(q+5)/6,v=(q+1)/2,w=Word((5ULL*q+5)/6);
            for(Word start=first;start<limit;start+=q) {
                const Word j=start+q;
                if(p!=3 && start+w<=l) {
                    if(j<=h)cube(j,p);
                    continue;
                }
                auto hit=[&](Word i) {
                    if(i>h)return;
                    if(j>h) {
                        if(i>l)tail(i,p);
                    } else {
                        cover(i<=l?0:cell(i)+1,cell(j),p);
                    }
                };
                if(p!=3)hit(start+u);
                hit(start+v);
                if(p!=3)hit(start+w);
            }
        }
        void prepare() {
            const auto& ps=plan.ps;
            const Word first_width=((h-l-1)&(plan.cutoff-1))+1;
            const Word cap=6*(h-l);
            const auto top=std::upper_bound(ps.begin(),ps.end(),cap);
            for(u64 p:ps) {
                if(p*p>6*h)break;
                for(u64 q=p*p;q<=6*h;q*=p)
                    if(q>first_width)events(Word(p),Word(q));
            }
            for(auto it=std::upper_bound(ps.begin(),top,first_width);it!=top;++it)
                events(*it,*it);

            // For p>6*(h-l), there cannot be both endpoints in the tile.
            // Numerator indices are ceil(d*p/6) for odd d. The multiple
            // of three gives 2k-1 since these primes are greater than 3.
            auto range=[&](Word lo,Word hi,Word d,bool numerator) {
                lo=std::max(lo,cap);
                if(lo>=hi)return;
                auto it=std::upper_bound(top,ps.end(),lo);
                for(;it!=ps.end() && *it<=hi;++it) {
                    const Word t=d*(*it); // <= 6*h
                    if(numerator)tail((t+5)/6,*it);
                    else cube(t,*it);
                }
            };
            for(Word d=1;d<=6*h/cap;d+=2)range(6*l/d,6*h/d,d,true);
            for(Word d=1;d<=h/cap;++d)range(l/d,h/d,d,false);
        }

        struct Value {mpz_class p,c,t;};
        static mpz_class mul(const mpz_class& x,const mpz_class& y) {
            if(x==1)return y;
            if(y==1)return x;
            return big_product(x,y);
        }
        Value visit(Word i,Word a,Word b) const {
            if(i>=M)return {prime_product(rows[i].tail),prime_product(rows[i].cube),
                            plan.lower(a,b,a,b).t};
            const Word w=Word(1)<<(plan.shift+bits(M)-bits(i)-1);
            if(b-l<=w)return visit(i*2+1,a,b);
            const Word mid=b-w;
            auto left=visit(i*2,a,mid),right=visit(i*2+1,mid,b);
            auto u=prime_product(rows[i*2].gap),v=prime_product(rows[i*2+1].gap);
            // Carry only globally unpaired endpoint products upward.
            // The denominator product is stored as a cube root.
            if(right.c!=1) {
                const auto c2=big_product(right.c,right.c);
                u=big_product(c2,mul(u,right.c));
            }
            v=mul(v,left.p);
            const auto& s=plan.scales[__builtin_ctz(w)];
            auto g=mul(s,u);
            edge_split::adjust_three(g,edge_split::ternary_sum(mid)-edge_split::ternary_sum(b));
            auto t=big_product(left.t,g);
            t<<=bitcount(chud_split::binary_scale(mid,b));
            t+=big_product(right.t,v);
            Value val{b<h?mul(left.p,right.p):mpz_class(1),
                    a>l?mul(left.c,right.c):mpz_class(1),std::move(t)};
            return val;
        }
        mpz_class eval() {
            prepare();
            return visit(1,l,h).t;
        }
    };
    PQT block(u64 l,u64 h,u64 lo,u64 hi) const {
        if(h<=l || h-l>maximum || h>UINT32_MAX/18)
            throw std::invalid_argument("tile outside supported range");
        if(l!=lo || h!=hi || h-l<=cutoff)return Base::block(l,h,lo,hi);
        return {0,0,Run(*this,Word(l),Word(h)).eval()};
    }
};
} // namespace rapid_tile
