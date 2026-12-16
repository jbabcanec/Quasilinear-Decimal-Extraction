// Prepare a reusable prime residue file. No digits of pi are supplied or stored.
// g++ -O3 -march=native -std=c++17 -pthread -static decimal_extract_hot_build.cpp -lgmpxx -lgmp -o extract_hot_build.exe
#include "decimal_extract_hot_format.hpp"
#include <gmpxx.h>
#include <atomic>
#include <condition_variable>
#include <exception>
#include <filesystem>
#include <functional>
#include <iostream>
#include <mutex>
#include <thread>
#include <vector>
#include "decimal_extract_workers.hpp"
#include "decimal_extract_beta_low.hpp"
#include "decimal_extract_beta_high.hpp"
#include "decimal_extract_beta_small.hpp"

namespace hot {
using Z=mpz_class;
using beta_low::State;
using beta_low::Node;
struct Output {
    Header h;
    Block b;
    std::FILE* file;
    explicit Output(std::FILE* dest,u32 v):file(dest) {
        h.v=v;
        if(std::fwrite(&h,sizeof(h),1,file)!=1) throw std::runtime_error("header write failed");
    }
    void flush() {
        if(!b.used) return;
        b.crc=crc(b);
        if(std::fwrite(&b,sizeof(b),1,file)!=1) throw std::runtime_error("residue write failed");
        ++b.index;
        b.used=0;
    }
    void add(u32 m,u32 im) {
        const beta_small::detail::Mod ring(m);
        u32 base=5%m,r=4ULL*(m-im)%m;
        for(u32 k=h.v/2;k;k>>=1) {
            if(k&1) r=ring.mul(r,base);
            base=ring.mul(base,base);
        }
        b.m[b.used]=m; b.r[b.used]=r;
        ++h.count;
        if(++b.used==capacity) flush();
    }
    void finish() {
        std::fill(b.m.begin()+b.used,b.m.end(),0u);
        std::fill(b.r.begin()+b.used,b.r.end(),0u);
        flush();
        h.crc=crc(h);
        if(!valid(h) || std::fseek(file,0,SEEK_SET)!=0 ||
           std::fwrite(&h,sizeof(h),1,file)!=1 || std::fflush(file)!=0)
            throw std::runtime_error("could not finalize table");
    }
};

struct Primes {
    std::vector<bool> composite;
    u32 root=1,count=1;
    std::vector<u32> normalizers;
    Primes(u32 u,u32 w):composite((u>>1)+1) {
        while(root+1<=u/(root+1)) ++root;
        for(u32 p=3;p<=u;p+=2) if(!composite[p>>1]) {
            ++count;
            if(p<=2*w) normalizers.push_back(p);
            if(p<=root) for(u32 j=p*p;j<=u;j+=2*p) composite[j>>1]=true;
        }
    }
};
struct High {
    u32 j=0;
    Z t=1,x=0,y=0,d=1;
    beta_high::Weights weights[2];
    void set(u32 c) {
        while(j<(c-1)/2) {
            const u32 f=2*(2*j+3);
            Z z=t*(f/2)-(x+y)*f;
            y=(x-y+t)*f;
            x.swap(z);
            t*=-static_cast<int>(j+1); d*=f;
            ++j;
        }
        if(c&1) weights[0]={t,x,y,d};
        else weights[0]={-t,2*(t-y),2*x,2*d};
        weights[1]=weights[0]; weights[1].y=-weights[1].y;
    }
    u32 value(u32 v,u32 p,u32 low) const {
        return beta_high::single(v,p,weights[(p>>1)&1],0,low).second;
    }
};

// F_j=16^j f_j, H_j=(-1)^j binom(2j,j). All three carried integers
// describe the central-binomial row alone, independent of the target shift.
struct Carry {
    Z h=1,x=1,y=0;
    explicit Carry(u32 maximum) {
        // Avoid growing the two long, signed coordinates at every tile.
        for(auto* z:{&x,&y}) mpz_realloc2(z->get_mpz_t(),9ULL*maximum/2+128);
    }
    static Z mod_stream(const Z& a,const Z& m) {
        const auto n=mpz_size(a.get_mpz_t());
        const auto chunk=std::max<std::size_t>(16384,mpz_size(m.get_mpz_t())*2);
        if(n<=chunk) return a%m;
        const auto* p=mpz_limbs_read(a.get_mpz_t());
        Z x;
        for(std::size_t end=n;end;) {
            const auto take=std::min(end,chunk);
            const auto used=mpz_size(x.get_mpz_t());
            auto* q=mpz_limbs_modify(x.get_mpz_t(),used+take);
            std::memmove(q+take,q,used*sizeof(mp_limb_t));
            std::memcpy(q,p+end-take,take*sizeof(mp_limb_t));
            std::size_t len=used+take;
            while(len && !q[len-1]) --len;
            mpz_limbs_finish(x.get_mpz_t(),len);
            x%=m;
            end-=take;
        }
        if(sgn(a)<0) x=-x;
        return x;
    }
    State incoming(const Z& m,u32 start) const {
        State s;
        s.h=mod_stream(h,m); s.x=mod_stream(x,m); s.y=mod_stream(y,m);
        Z base=16;
        mpz_powm_ui(s.d.get_mpz_t(),base.get_mpz_t(),start,m.get_mpz_t());
        return s;
    }
    void advance(State& t,u32 w,u32 start,u32 prev,const std::vector<u32>& primes) {
        // For q=p^a, a run of factors (2k-1) meets (q+1)/2 mod q
        // before each multiple of q except possibly the first. This
        // removes all odd factors except those already present in h.
        std::vector<Z> factors;
        Z z=1;
        for(u32 p:primes) {
            u32 exp=0;
            for(u64 q=p;q<=2*w;q*=p) {
                const u32 r=start%q;
                u32 count=(r+w)/q;
                if(count && r>q/2) --count;
                if(q<=prev) count-=(w/prev)*(prev/q-1);
                if(count>32) throw std::logic_error("invalid cancellation");
                exp+=count;
            }
            for(u32 j=0;j<exp;++j) z*=p;
            if(mpz_size(z.get_mpz_t())>=8) { factors.push_back(std::move(z)); z=1; }
        }
        factors.push_back(std::move(z));
        for(std::size_t stride=1;stride<factors.size();stride*=2)
            for(std::size_t j=0;j+stride<factors.size();j+=stride*2)
                factors[j]*=factors[j+stride];
        beta_low::strip(t,factors[0]);
        const auto twos=mpz_scan1(t.d.get_mpz_t(),0);
        const Z odd=t.d>>twos;
        if(4ULL*w>=twos) h<<=static_cast<mp_bitcnt_t>(4ULL*w-twos);
        else h>>=static_cast<mp_bitcnt_t>(twos-4ULL*w);
        mpz_divexact(h.get_mpz_t(),h.get_mpz_t(),odd.get_mpz_t());
        // w divisible by 8 implies (16*(-1+i))^w = 2^(9w/2).
        x<<=9*w/2; x+=h*t.x;
        y<<=9*w/2; y+=h*t.y;
        h*=t.h;
    }
};

struct Tile {
    static constexpr u32 leaf=128;
    const u32 width;
    const unsigned threads;
    const std::vector<u32>& primes;
    u32 final_normalization=0;
    std::vector<Z> factors;
    std::vector<u32> slot;
    std::vector<Node> tree;
    double build_s=0,project_s=0,carry_s=0;
    Tile(u32 w,unsigned threads,const Primes& sieve):width(w),threads(threads),primes(sieve.normalizers),
          slot(w),tree(2*w/leaf) {
        u32 prev=0;
        for(u32 len=leaf;len<=w;len*=2) {
            if(!prev || len>=8*prev) {
                factors.push_back(beta_low::normalization(len,prev,primes));
                prev=len;
            } else factors.emplace_back(1);
        }
        final_normalization=prev;
    }
    // The request at offset i is evaluated before step start+i+1.
    // This includes index zero only once, in the first tile.
    void evaluate(u32 start,Carry& carry,bool more) {
        auto now=Time::now();
        const u32 size=width/leaf;
        parallel_for(size,threads,[&](std::size_t j) {
            auto& node=tree[size+j];
            node.t={1,0,0,1}; node.primes=1;
            for(u32 i=leaf*j;i<leaf*(j+1);++i) {
                if(slot[i]) node.primes*=slot[i];
                beta_low::step<true,true>(node.t,0,start+i+1);
            }
            beta_low::strip(node.t,factors[0]);
        });
        for(u32 level=size/2,depth=1;level;level/=2,++depth) {
            const u32 len=width/level;
            parallel_for(level,threads,[&](std::size_t j) {
                auto i=level+j;
                auto& l=tree[2*i]; auto& r=tree[2*i+1];
                auto& z=tree[i];
                z.primes=l.primes*r.primes;
                z.t=beta_low::extend<true,true>(l.t,r.t,len/2);
                if(factors[depth]!=1) beta_low::strip(z.t,factors[depth]);
                r.t=State{};
            });
        }
        build_s+=seconds(now); now=Time::now();
        auto& root=tree[1];
        State s;
        if(root.primes!=1) s=carry.incoming(root.primes,start);
        State transfer=std::move(root.t);
        root.t=std::move(s);
        for(u32 level=1;level<size;level*=2) {
            const u32 len=width/level;
            parallel_for(level,threads,[&](std::size_t j) {
                auto i=level+j;
                auto& l=tree[2*i]; auto& r=tree[2*i+1];
                auto& z=tree[i].t;
                if(r.primes!=1) {
                    auto v=beta_low::extend<true,true>(z,l.t,len/2);
                    r.t=beta_low::reduced<true>(v,r.primes);
                }
                if(l.primes!=1) l.t=beta_low::reduced<true>(z,l.primes);
                else l.t=State{};
                z=State{};
            });
        }
        parallel_for(size,threads,[&](std::size_t j) {
            auto& z=tree[size+j].t;
            if(tree[size+j].primes==1) return;
            u32 current=leaf*j;
            for(u32 i=current;i<leaf*(j+1);++i) {
                const u32 p=slot[i];
                if(!p) continue;
                while(current<i) beta_low::step<true,true>(z,0,start+(++current));
                const u64 inv=beta_low::inverse(mpz_fdiv_ui(z.d.get_mpz_t(),p),p);
                const u64 a=mpz_fdiv_ui(z.x.get_mpz_t(),p),b=mpz_fdiv_ui(z.y.get_mpz_t(),p);
                const u64 im=((2*a+b)%p)*inv%p;
                slot[i]=(im+((im&1)?p:0))/2;
            }
            z=State{};
        });
        project_s+=seconds(now); now=Time::now();
        if(more) carry.advance(transfer,width,start,final_normalization,primes);
        carry_s+=seconds(now);
    }
};

// Sweep odd cofactors twice, once to place low queries, once to emit their
// results. Distinct primes above sqrt(U) cannot share the same slot.
template<class Start,class Visit>
void scan(const Primes& sieve,u32 U,u32 lo,u32 hi,bool odd,Start begin,Visit visit) {
    const u32 top=U/std::max(2*lo+1,sieve.root+1);
    for(u32 c=odd?1:2;c<=top;c+=2) {
        const u32 lower=std::max({U/(c+1),(U-2*hi)/c,sieve.root});
        const u32 upper=(U-(odd ? 1u : 0u)-2*lo)/c;
        if(lower>=upper) continue;
        begin(c);
        for(u32 p=(lower+1)|1u;p<=upper;p+=2)
            if(!sieve.composite[p>>1]) visit(p,(U-c*p)/2-lo);
    }
}
void generate(Output& out,u32 tile,unsigned threads,bool verbose) {
    const u32 v=out.h.v,U=2*v;
    const auto start=Time::now();
    Primes primes(U,tile);
    for(u32 p=2;p<=primes.root;++p) {
        if(p!=2 && (!(p&1) || primes.composite[p>>1])) continue;
        u32 E=1,m=p;
        while(m<=U/p) {m*=p;++E;}
        out.add(m,beta_small::single(v,p,E).second);
    }
    High even;
    scan(primes,U,0,v,false,[&](u32 c){even.set(c);},
         [&](u32 p,u32){out.add(p,even.value(v,p,0));});
    if(verbose) std::cerr<<"Small powers and even rows "<<seconds(start)<<" s\n";
    Tile work(tile,threads,primes);
    Carry carry(v/2);
    for(u32 lo=0;lo<v/2;lo+=tile) {
        const u32 hi=std::min(lo+tile,v/2);
        std::fill(work.slot.begin(),work.slot.end(),0u);
        scan(primes,U,lo,hi,true,[](u32){},[&](u32 p,u32 i) {
            if(i>=hi-lo || work.slot[i]) throw std::logic_error("invalid low slot");
            work.slot[i]=p;
        });
        work.evaluate(lo,carry,hi<v/2);
        High odd;
        scan(primes,U,lo,hi,true,[&](u32 c){odd.set(c);},
             [&](u32 p,u32 i){out.add(p,odd.value(v,p,work.slot[i]));});
        if(verbose && (!(lo/tile%8) || hi==v/2))
            std::cerr<<"Completed "<<hi<<"/"<<v/2<<" in "<<seconds(start)<<" s\n";
    }
    if(out.h.count!=primes.count) throw std::runtime_error("prime coverage mismatch");
    std::cerr<<"{\"top\":"<<last(v)<<",\"first\":"<<first(v)<<",\"v\":"<<v
             <<",\"tile\":"<<tile<<",\"threads\":"<<threads<<",\"records\":"<<out.h.count
             <<",\"tree_s\":"<<work.build_s<<",\"project_s\":"<<work.project_s
             <<",\"carry_s\":"<<work.carry_s<<",\"build_s\":"<<seconds(start)<<"}\n";
}
} // namespace hot

int main(int argc,char** argv) {
    using namespace hot;
    std::FILE* f=nullptr;
    std::string partial;
    try {
        if(argc<3 || argc>6) throw std::invalid_argument(
            "usage: extract_hot_build TOP FILE [--tile=B] [--threads=T] [--verbose]");
        const auto v=degree(number(argv[1],257,max_position));
        const std::string path=argv[2];
        unsigned threads=2,tile=32768;
        bool verbose=false;
        for(int i=3;i<argc;++i) {
            const std::string arg=argv[i];
            if(arg.rfind("--threads=",0)==0) threads=number(arg.substr(10),1,64);
            else if(arg.rfind("--tile=",0)==0) tile=number(arg.substr(7),128,1048576);
            else if(arg=="--verbose") verbose=true;
            else throw std::invalid_argument("unknown option");
        }
        if(tile&(tile-1)) throw std::invalid_argument("tile must be a power of two");
        while(tile>128 && tile/2>=v/2) tile/=2;
        if(std::filesystem::exists(path)) throw std::runtime_error("output already exists");
        partial=path+".building";
        f=std::fopen(partial.c_str(),"wbx");
        if(!f) throw std::runtime_error("cannot create new temporary file");
        if(threads>1) workers().grow(threads);
        Output out(f,v);
        generate(out,tile,threads,verbose);
        out.finish();
        const int status=std::fclose(f); f=nullptr;
        if(status) throw std::runtime_error("file close failed");
        std::filesystem::rename(partial,path);
        return 0;
    } catch(const std::exception& e) {
        if(f) { std::fclose(f); std::remove(partial.c_str()); }
        std::cerr<<e.what()<<"\n";
        return 1;
    }
}

