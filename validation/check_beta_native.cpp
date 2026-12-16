// Native tests. No prefix or external pi reference is needed.
// Build with the same flags as decimal_extract_beta.cpp.
#define BETA_LIBRARY
#include "../decimal_extract_beta.cpp"
#include <random>

using namespace beta;
void require(bool x,const char* msg) {
    if(!x) throw std::runtime_error(msg);
}
u32 direct_power(u32 b,u32 e,u32 m) {
    u64 z=1;
    while(e) {
        if(e&1) z=z*b%m;
        b=u64(b)*b%m;
        e>>=1;
    }
    return z;
}
// Recompute every W_s as a Gaussian integer, factor its denominator,
// and attach the unrounded contribution to each prime independently.
u64 exact_projection(u32 v,u32 leaf,unsigned threads) {
    Stats stats;
    Table table;
    prepare(table,v,threads,leaf,stats);
    const auto primes=sieve(2*v);
    std::vector<u32> expected(primes.size(),0);
    std::vector<u32> id(2*v+1);
    for(u32 i=0;i<primes.size();++i) id[primes[i]]=i;
    Z choose=1,x=0,y=0;
    for(u32 s=0;s<2*v;++s) {
        Z t=x-y+choose;
        y+=x; x.swap(t);
        u32 k=2*v-s;
        auto attach=[&](u32 p,u32 q){
            const u32 i=id[p], M=table.moduli[i],u=(2*v-s)/q;
            require(M%q==0,"bad prime power");
            Z inverse;
            const Z den=u,mod=M;
            require(mpz_invert(inverse.get_mpz_t(),den.get_mpz_t(),mod.get_mpz_t()),"cofactor");
            const Z z=-4*y*inverse*(M/q);
            expected[i]=(expected[i]+mpz_fdiv_ui(z.get_mpz_t(),M))%M;
        };
        for(u32 p=2;p<=k/p;++p) if(k%p==0) {
            u32 q=1;
            do { k/=p; q*=p; } while(k%p==0);
            attach(p,q);
        }
        if(k>1) attach(k,k);
        if(s<v) choose=-choose*(v-s)/(s+1);
        else choose=0;
    }
    for(u32 i=0;i<primes.size();++i) {
        const u32 M=table.moduli[i];
        const u32 want=u64(expected[i])*direct_power(5,v/2,M)%M;
        require(table.values[i]==want,"prime projection");
    }
    return primes.size();
}
int main() {
    try {
#ifdef USE_FLINT
        flint_set_num_threads(4);
#endif
        workers().grow(4);
        std::mt19937 random(12378);
        u64 shifts=0,projections=0,windows=0,high=0;
        // Test the vector path near the floating-point bound and the
        // scalar fallback for larger moduli, including an even power.
        for(u32 v:{16777208u,16777216u,700000000u}) {
            Table tab;
            tab.v=v;
            for(unsigned i=0;i<4097;++i) {
                const u32 m=i==0 ? 2u : i==1 ? 65536u :
                            (i&1) ? (2*v-1-2*(random()%1024)) :
                            (random()%(v-10)+5)*2+1;
                tab.moduli.push_back(m);
                tab.values.push_back(random()%m);
            }
            std::vector<u32> out(tab.values.size());
            for(u32 base:{5u,10u}) for(u32 e:{0u,1u,8u,1337u,9999999u,700000000u}) {
                shift_table(tab,base,e,out,4);
                for(u32 j=0;j<out.size();++j) {
                    const u32 m=tab.moduli[j];
                    require(out[j]==u64(tab.values[j])*direct_power(base,e,m)%m,"power shift");
                    ++shifts;
                }
            }
        }
        // Compare the constant-step recurrence with binary splitting.
        std::vector<Group> groups;
        for(u32 c=520;c>0;--c) groups.push_back({c/2,c});
        std::vector<std::array<beta_high::Weights,2>> fast(groups.size());
        single_weights(groups,fast);
        for(u32 i=0;i<groups.size();++i) for(u32 k=0;k<2;++k) {
            const auto g=groups[i];
            const auto w=beta_high::single_transfer(g.q,g.c,k ? -1 : 1);
            const auto& z=fast[i][k];
            require(z.l*w.d==w.l*z.d && z.x*w.d==w.x*z.d && z.y*w.d==w.y*z.d,"high weights");
            ++high;
        }
        for(u32 leaf:{1u,7u,16u,31u,64u,192u,255u,4096u}) {
            for(u32 v:{384u,392u,520u,1024u,1752u,4096u})
                projections+=exact_projection(v,leaf,leaf%2 ? 1 : 4);
        }
        Table table;
        for(u32 N:{1u,2u,5u,250u,256u,257u,258u,350u,513u,1000u,1001u,4097u,3101u,3000u,10000u}) {
            Stats a,b;
            const u32 guard=(N&1) ? 96 : 130;
            const auto one=extract(N,guard,4,64,true,a,&table,row_for(N-1,guard));
            const auto two=extract(N,guard,1,17,true,b,nullptr,0);
            require(one==two,"window mismatch");
            if(N==1) require(one=="141592653589","first window");
            if(N==10000) require(one=="856672279661","window at 10000");
            ++windows;
        }
        Stats rejected;
        bool failed=false;
        try { extract(1000,8,1,32,false,rejected,&table,row_for(999,8)); }
        catch(const std::runtime_error& ex) {
            failed=std::string(ex.what()).find("interval crosses")!=std::string::npos;
        }
        require(failed,"ambiguous window was accepted");
        std::cout<<"PASS shifts="<<shifts<<" prime_projections="<<projections
                 <<" high_pairs="<<high<<" dual_windows="<<windows<<" low_guard_rejected=1\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<"\n"; return 1;
    }
}

