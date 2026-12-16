#pragma once
// A single split above a scale proportional to the requested precision.
// Thread groups share a read-only cutoff, set before any worker is launched.
static u64 split_limit=0;
static void compact_product(mp_ptr z,mp_srcptr a,u64 na,mp_srcptr b,u64 nb) {
    if(na<nb) { std::swap(na,nb); std::swap(a,b); }
    auto direct=[](mp_ptr out,mp_srcptr x,u64 n,mp_srcptr y,u64 m) {
        if(n<m) {std::swap(x,y); std::swap(n,m);}
        if(m<512)mpn_mul(out,x,n,y,m);
        else cpu_fft_product(out,x,n,y,m);
    };
    if(!split_limit || na+nb<=split_limit || nb<512) {
        direct(z,a,na,b,nb);
        return;
    }
    const u64 k=(na+1)/2;
    if(nb<=k || (na>split_limit && nb<split_limit*2/3)) {
        // An unbalanced multiply. Keep only one overlapping chunk.
        const u64 target=std::max<u64>((na+3)/4,split_limit>nb?split_limit-nb:0);
        const u64 count=(na+target-1)/target,width=(na+count-1)/count;
        direct(z,a,width,b,nb);
        mpz_class tmp;
        mp_ptr t=mpz_limbs_write(tmp.get_mpz_t(),width+nb);
        for(u64 pos=width;pos<na;pos+=width) {
            const u64 len=std::min(width,na-pos);
            direct(t,a+pos,len,b,nb);
            const auto carry=mpn_add_n(z+pos,z+pos,t,nb);
            if(mpn_add_1(z+pos+nb,t+nb,len,carry)) std::abort();
        }
        mpz_limbs_finish(tmp.get_mpz_t(),0);
        return;
    }
    // Balanced multiply. Store the low and high products directly in z.
    // The middle term is nonnegative and fits the remaining n-k limbs.
    const u64 n=na+nb;
    direct(z,a,k,b,k);
    direct(z+2*k,a+k,na-k,b+k,nb-k);
    mpz_class tmp;
    mp_ptr t=mpz_limbs_write(tmp.get_mpz_t(),2*k+2);
    {
        mpz_class sa,sb;
        mp_ptr u=mpz_limbs_write(sa.get_mpz_t(),k+1);
        u[k]=mpn_add(u,a,k,a+k,na-k);
        mp_ptr v=u;
        if(a!=b || na!=nb) {
            v=mpz_limbs_write(sb.get_mpz_t(),k+1);
            v[k]=mpn_add(v,b,k,b+k,nb-k);
        }
        direct(t,u,k+1,v,k+1);
        mpz_limbs_finish(sa.get_mpz_t(),0);
        if(v!=u) mpz_limbs_finish(sb.get_mpz_t(),0);
    }
    if(mpn_sub(t,t,2*k+2,z,2*k) || mpn_sub(t,t,2*k+2,z+2*k,n-2*k))std::abort();
    u64 m=2*k+2;
    while(m && t[m-1]==0)--m;
    if(m && (m>n-k || mpn_add(z+k,z+k,n-k,t,m)))std::abort();
    mpz_limbs_finish(tmp.get_mpz_t(),0);
}
