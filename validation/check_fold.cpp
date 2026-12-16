// Compare evicted reciprocal transforms and short residuals with plain GMP.
#define HALVES_TEST
#include "../tmp/fold_main.cpp"
int main(){
  using namespace halves;
  speed_mode=true;
  cpu_fft_init();
  flint_set_num_threads(4);
  gmp_randclass gen(gmp_randinit_mt);
  gen.seed(7117UL);
  auto pos=[&](u64 b)->mpz_class {
    mpz_class z=gen.get_z_bits(bitcount(b));
    mpz_setbit(z.get_mpz_t(),bitcount(b-1));
    return z;
  };
  unsigned products=0,residues=0;
  for(u64 limbs:{8192,16385,33333,68121}) {
    const auto r=pos(limbs*64-5);
    for(unsigned test=0;test<4;++test){
      folded::PositiveSpectrum spec;
      spec.prepare(r);
      if(!spec.full.plan || spec.full.r!=0)throw std::logic_error("expected eviction");
      const auto shift=bitcount(64*limbs-103);
      mpz_class a=pos(64*limbs-63);
      if(test==1)a=-a;
      if(test==2)a=271;
      if(test==3)a<<=4096;
      const mpz_class exact=(a*r)>>shift;
      if(spec.high(a,shift)!=exact)throw std::logic_error("high product");
      spec.recover();
      if(spec.full.r!=r)throw std::logic_error("recovered limbs");
      ++products;
    }
  }
  for(u64 grid:{112,188})for(u64 e:{13,15,16})for(u64 fraction:{8,9,11,17,56}){
    const u64 B=grid<<e,b=B+B/fraction-4,m=81*b/100,d=b-m-8;
    const u64 shift=112*b/100;
    const auto t=pos(b),odd=pos(69*b/100);
    const mpz_class scaled=odd<<bitcount(shift);
    for(int round:{0,1}){
      const mpz_class x=scaled/t+round;
      const mpz_class expected=(scaled-x*t)>>bitcount(d);
      auto got=compact_factors::residual(x,t,odd,shift,b,d);
      if(got!=expected)throw std::logic_error("cyclic residual");
      ++residues;
    }
  }
  std::cout<<"PASS "<<products<<" evicted reciprocal and fallback checks, "
           <<residues<<" cyclic residuals\n";
}
