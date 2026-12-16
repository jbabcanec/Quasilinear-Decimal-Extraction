// Single-request boundary check for the optimized y. Build as documented in the README.
#define HALVES_TEST
#include "decimal_extract_rapid.cpp"

int main() {
    using namespace halves;
    speed_mode=true;
    flint_set_num_threads(1);
    cpu_fft_init();
    const u64 N=178, n=N-1, G=108, P=788;
    const auto y=next_root_shift(n,P,G,1);
    const auto z=split_series_edges((P+110)/47,1);
    const auto x=inverse_sum(z,P);
    const mpz_class Y=(power(10,2*n)*10005UL)<<bitcount(2*G);
    mpz_class u=4*Y, nearest;
    mpz_sqrt(nearest.get_mpz_t(),u.get_mpz_t());
    nearest=(nearest+1)>>1;
    const mpz_class z1=100000UL*y+50008UL, z2=100000UL*y+50009UL;
    const mpz_class target=Y*100000UL*100000UL;
    if (nearest!=y+1 || !(z1*z1<target && target<z2*z2)) {
        std::cerr<<"Difference outside expected range\n";
        return 1;
    }
    std::cout<<"N="<<N<<" P="<<P<<" G="<<G<<" accelerated_root_diff=-1\n";
    std::cout<<"0.50008 < sqrt(Y) - y < 0.50009\n";
    std::cout<<"x="<<x<<"\ny="<<y<<"\n";
    Timing stats;
    auto digits=extract(N,1,G,stats);
    std::cout<<"ordinary_12_digit_result="<<digits<<"\n";
    return 0;
}
