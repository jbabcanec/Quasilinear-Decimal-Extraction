#pragma once
// Inside namespace halves. r is positive. Its transform represents the whole
// multiplier and can regenerate it by a product with a zero-padded 1 if the
// high-product guard is inconclusive. No stored digits or external scratch.
namespace folded {
extern "C" int delta_reuse(void*,mp_ptr,mp_limb_t,mp_ptr,mp_limb_t,mp_limb_t);
struct PositiveSpectrum {
    nfac::Spectrum full;
    u64 rn=0;
    void prepare(mpz_class r) {
        if(r<=0)throw std::logic_error("nonpositive reciprocal");
        rn=mpz_size(r.get_mpz_t());
        full.prepare(std::move(r));
        if(full.plan && rn>=8192)mpz_class().swap(full.r);
    }
    void recover(){
        if(full.r!=0)return;
        if(!full.plan || rn<8192)throw std::logic_error("missing reciprocal");
        // The converter accepts 512 limbs. With only one chunk, no
        // overlap copy occurs and the scratch area is never read.
        mpz_class scratch;
        auto tmp=mpz_limbs_write(scratch.get_mpz_t(),rn);
        auto dest=mpz_limbs_write(full.r.get_mpz_t(),rn+513);
        std::fill(dest,dest+512,0);
        dest[0]=1;
        const int ok=delta_reuse(full.plan,dest,512,tmp,rn,512);
        mpz_limbs_finish(scratch.get_mpz_t(),0);
        mpz_limbs_finish(full.r.get_mpz_t(),ok?rn+512:0);
        if(!ok || mpz_size(full.r.get_mpz_t())!=rn)
            throw std::logic_error("failed to recover reciprocal");
    }
    mpz_class high(const mpz_class& a,u64 cut){
        if(full.r!=0)return full.high(a,cut);
        if(a==0)return 0;
        const auto n=mpz_size(a.get_mpz_t()),len=n+rn;
        mpz_class z;
        auto dest=mpz_limbs_write(z.get_mpz_t(),len);
        if(nfac::nfac_high(full.plan,dest,mpz_limbs_read(a.get_mpz_t()),n,cut)){
            const auto used=static_cast<mp_size_t>(len-cut/64);
            if(a<0){
                dest[used]=mpn_add_1(dest,dest,used,1);
                mpz_limbs_finish(z.get_mpz_t(),-used-1);
            } else mpz_limbs_finish(z.get_mpz_t(),used);
            return z;
        }
        mpz_limbs_finish(z.get_mpz_t(),0);
        mpz_class().swap(z);
        recover();
        auto p=big_product(a,full.r);
        p>>=bitcount(cut);
        return p;
    }
};
}
