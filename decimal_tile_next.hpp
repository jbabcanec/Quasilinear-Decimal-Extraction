#pragma once
// Include in namespace halves after decimal_tile_fast.hpp. The supplied
// prime list must contain all odd primes through six times the last index.
namespace next_tile {
using fast_tile::Primes;
using Word=fast_tile::Plan::Word;

struct Plan : fast_tile::Plan {
    using Base=fast_tile::Plan;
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
            return {b<h?mul(left.p,right.p):mpz_class(1),
                    a>l?mul(left.c,right.c):mpz_class(1),std::move(t)};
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
} // namespace next_tile
