#pragma once
// Included inside namespace atom after decimal_extract_three_term.cpp.
// See validation/prime_atoms_2026-12-14.md. An atom is a disjoint set
// of primes with the same ordered list of (block, cofactor) visits.
struct Groups {
    u64 transitions=0;

private:
    struct State {
        mpz_class value,mod;
        mpz_class ratio[2];
        u64 gap;                       // possible positive gaps are gap, gap+1
    };
    struct Visit { u64 id,step,c; bool last; };
    using Support=std::vector<u64>;
    struct Node { Rational f; Support ids; };
    u64 A,a,B,length,next=0;
    std::vector<State> states;
    std::vector<std::vector<Visit>> events;
    std::map<u64,mpz_class> scales;

    // Collapse a few adjacent word fractions before allocating GMP storage.
    // Even at UINT32_MAX three terms fit, and below 2^31 four fit.
    Rational initial(const u64* ps,u64 count,u64 c) const {
        if(count<=3 || (count==4 && ps[3]<(1ULL<<31))) {
            u128 n=0,d=1;
            for(u64 i=0;i<count;++i) {
                const u64 p=ps[i],k=(p*c-A)/a;
                const WordModulus mod(p);
                const u64 w=mod.power((p-B%p)%p,length-1-k%length);
                n=n*p+d*w;
                d*=p;
            }
            return {integer128(n),integer128(d)};
        }
        const u64 h=count/2;
        auto l=initial(ps,h,c),r=initial(ps+h,count-h,c);
        return {big_product(l.n,r.d)+big_product(r.n,l.d),big_product(l.d,r.d)};
    }

    void add(const std::vector<u64>& ps,u64 terms) {
        const u64 p=ps.front();
        // Find the first pc >= A with pc == A (mod a). The cuts make
        // this c and the whole visit schedule valid throughout the atom.
        const u64 low=1+(A-1)/p, residue=(A%a)*invmod(p,a)%a;
        const u64 first=low+(residue+a-low%a)%a;
        const u64 k=(p*first-A)/a;
        if(k>=terms) return;
        Rational f=initial(ps.data(),ps.size(),first);
        mpz_class value;
        floor_remainder(value,f.n,f.d);
        const u64 id=states.size();
        states.push_back({std::move(value),std::move(f.d),{},p/length});
        u64 prev=k/length;
        for(u64 t=k,c=first;t<terms;t+=p,c+=a) {
            const u64 j=t/length;
            events[j].push_back({id,j-prev,c,t+p>=terms});
            prev=j;
        }
    }

    // Two modular powers at most per atom. Large moduli use the same
    // fast square and remainder helpers as the rest of the extractor.
    mpz_class ratio(u64 e,const mpz_class& mod) const {
        if(mpz_size(mod.get_mpz_t())<1024) {
            mpz_class z,base=-integer(B);
            mpz_powm_ui(z.get_mpz_t(),base.get_mpz_t(),
                        static_cast<unsigned long>(e),mod.get_mpz_t());
            return z;
        }
        if(bits(B)*e<bits(mod)) {
            auto v=power(B,e);
            if(e&1) v=mod-v;
            return v;
        }
        const auto half=ratio(e/2,mod);
        auto v=big_product(half,half);
        if(e&1) {
            mpz_mul_ui(v.get_mpz_t(),v.get_mpz_t(),static_cast<unsigned long>(B));
            mpz_neg(v.get_mpz_t(),v.get_mpz_t());
        }
        mpz_class z;
        floor_remainder(z,v,mod);
        return z;
    }

    Rational emit(const Visit& v) {
        auto& s=states[v.id];
        if(v.step) {
            const u64 slot=v.step-s.gap;
            if(slot>1) throw std::logic_error("inconsistent prime atom stride");
            auto& r=s.ratio[slot];
            if(r==0) r=ratio(v.step*length-1,s.mod);
            // The new exponent differs from this one by p-1 for each
            // prime of the atom. The ratio is a unit since p>5.
            const auto product=big_product(s.value,r);
            floor_remainder(s.value,product,s.mod);
            ++transitions;
        }
        mpz_class out;
        if(v.last) {
            out.swap(s.value);
            mpz_class().swap(s.ratio[0]);
            mpz_class().swap(s.ratio[1]);
        } else out=s.value;
        if(v.c>1) {
            // Adjust by a small multiple of P and divide exactly by c.
            // Leave the unscaled value untouched for the next visit.
            const auto c=static_cast<unsigned long>(v.c);
            const u64 y=mpz_fdiv_ui(out.get_mpz_t(),c);
            const u64 inv=invmod(mpz_fdiv_ui(s.mod.get_mpz_t(),c),c);
            const auto t=static_cast<unsigned long>((c-y)*inv%c);
            if(t) mpz_addmul_ui(out.get_mpz_t(),s.mod.get_mpz_t(),t);
            mpz_divexact_ui(out.get_mpz_t(),out.get_mpz_t(),c);
        }
        return {std::move(out),s.mod};
    }

    mpz_class product(const u64* ids,u64 count) const {
        if(!count) return 1;
        if(count==1) return states[*ids].mod;
        const u64 h=count/2;
        return big_product(product(ids,h),product(ids+h,count-h));
    }

    Node assemble_range(std::vector<Rational>& f,u64 lo,u64 hi) {
        if(hi-lo==1) {
            Support ids;
            ids.reserve(events[lo].size());
            for(const auto& v:events[lo]) ids.push_back(v.id);
            return {std::move(f[lo]),std::move(ids)};
        }
        const u64 mid=lo+(hi-lo)/2;
        auto l=assemble_range(f,lo,mid),r=assemble_range(f,mid,hi);
        // All denominators contain the same small Q. Expand only by
        // the other child's exclusive atoms, with no gcd or division.
        Support left,right,both;
        both.reserve(l.ids.size()+r.ids.size());
        u64 i=0,j=0;
        while(i<l.ids.size() || j<r.ids.size()) {
            if(j==r.ids.size() || (i<l.ids.size() && l.ids[i]<r.ids[j])) {
                left.push_back(l.ids[i]);
                both.push_back(l.ids[i++]);
            } else if(i==l.ids.size() || r.ids[j]<l.ids[i]) {
                right.push_back(r.ids[j]);
                both.push_back(r.ids[j++]);
            } else {
                both.push_back(l.ids[i++]);
                ++j;
            }
        }
        const auto dl=product(left.data(),left.size());
        const auto dr=product(right.data(),right.size());
        const u64 e=length*(hi-mid),twos=__builtin_ctzll(B);
        auto& odd=scales[e];
        if(odd==0) odd=power(B>>twos,e);
        auto factor=right.empty() ? odd : big_product(odd,dr);
        mpz_class x=big_product(l.f.n,factor);
        if(twos) x<<=bitcount(twos*e);
        if(e&1) mpz_neg(x.get_mpz_t(),x.get_mpz_t());
        if(left.empty()) x+=r.f.n;
        else x+=big_product(r.f.n,dl);
        mpz_class den;
        if(right.empty()) den=std::move(l.f.d);
        else if(left.empty()) den=std::move(r.f.d);
        else den=big_product(l.f.d,dr);
        return {{std::move(x),std::move(den)},std::move(both)};
    }

public:
    Groups(u64 start,u64 stride,u64 base,u64 len,u64 blocks,
           const std::vector<u64>& primes)
        : A(start),a(stride),B(base),length(len),events(blocks) {
        if(!blocks) return;
        const u64 terms=length*blocks,last=A+a*(terms-1);
        if(length<=5 || last>UINT32_MAX || last/length>=length)
            throw std::invalid_argument("prime atoms need 5 < length and last < length^2");
        if(last<=length) return;
        std::vector<u64> cuts{last+1};
        for(u64 x=2*length;x<=last;x+=length) cuts.push_back(x);
        for(u64 j=0;j<=blocks;++j) {
            const u64 edge=A+a*j*length;
            for(u64 c=1;c<=last/length;++c) {
                const u64 x=(edge+c-1)/c;
                if(x>length && x<=last) cuts.push_back(x);
            }
        }
        std::sort(cuts.begin(),cuts.end());
        cuts.erase(std::unique(cuts.begin(),cuts.end()),cuts.end());
        // Primes arrive in order. Only buffer one interval at a time.
        auto it=std::upper_bound(primes.begin(),primes.end(),length);
        std::vector<std::vector<u64>> buckets(a);
        for(u64 edge:cuts) {
            while(it!=primes.end() && *it<edge) {
                buckets[*it%a].push_back(*it);
                ++it;
            }
            for(auto& bucket:buckets) if(!bucket.empty()) {
                add(bucket,terms);
                bucket.clear();
            }
        }
    }

    Rational fraction(u64 i,Rational small) {
        if(i!=next || i>=events.size()) throw std::logic_error("prime atom block order");
        ++next;
        if(events[i].empty()) return small;
        std::vector<Rational> nodes;
        nodes.reserve(events[i].size());
        for(const auto& v:events[i]) nodes.push_back(emit(v));
        auto large=rational_tree(std::move(nodes));
        return {big_product(small.n,large.d)+big_product(large.n,small.d),
                big_product(small.d,large.d)};
    }

    Rational assemble(std::vector<Rational> corrected) {
        if(corrected.size()!=events.size() || next!=events.size())
            throw std::logic_error("incomplete prime atom assembly");
        if(corrected.empty()) return {0,1};
        return assemble_range(corrected,0,corrected.size()).f;
    }
};
