// Exercise local arithmetic even at large absolute indices, using only
// short artificial intervals. Every requested exact division is checked.
#define CHECK_CORE
#define main cyclotomic_program_entry
#include "../decimal_extract_cyclotomic_split.cpp"
#undef main

static void check_core(Index n,Index width) {
    const Index a=n+width,b=n+(width+2)/3,c=n+(2*width+2)/3;
    const Core tree(n,a,b,c);
    const auto node=tree.split(n+1,a+1);
    Z d=1,f=0,g=0,t=0;
    for(Index m=n+1;m<=a;++m) {
        if((m&1) || (m<=b && m%4==2))
            mpz_lcm_ui(d.get_mpz_t(),d.get_mpz_t(),(m&1)?m:m/2);
    }
    if(d!=node.d)throw std::logic_error("denominator differs from direct LCM");
    for(Index m=n+1;m<=a;++m) {
        if(m&1) {
            const Z u=(d/m)*power(5,a-m);
            if(m%4==1)f+=u;
            else f-=u;
            if(m<=c && m%3!=0) {
                const Z v=(d/m)*power(10,c-m)*power(3,(m+1)/2-(n+2)/2);
                if(m%3==1)t+=v;
                else t-=v;
            }
        }
        if(m<=b && m%4!=0) {
            const Z v=((2*d)/m)*power(5,b-m)*power(2,(b+1)/2-(m+1)/2);
            g+=v*phase[m%8];
        }
    }
    if(node.f!=f || node.g!=g || node.t!=t)
        throw std::logic_error("local numerator differs from the defining sum");
}

int main() {
    unsigned checked=0;
    for(Index n:{1UL,7UL,999850UL,999999UL,1000001UL,499999999UL,720000000UL}) {
        for(Index w:{1UL,2UL,3UL,4UL,5UL,7UL,8UL,9UL,15UL,16UL,17UL,
                     125UL,126UL,127UL,128UL,129UL,130UL,132UL,135UL,
                     136UL,137UL,255UL,256UL,257UL,511UL,512UL,513UL,1027UL}) {
            check_core(n,w);
            ++checked;
        }
    }
    std::cout<<"PASS "<<checked<<" exact local cyclotomic numerator and LCM cases\n";
}
