/* C head for X = 10^b, d = i^u (1+i)^s: frac(-c * sum_{m<=n/b} Im(d^m) 10^(n-bm) / m), 64-bit fixed point.
 * Two word modexps per term; this is the naive head (no prime sieving).  ./headc n b c u s */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
typedef unsigned __int128 u128;
static double now(void){ struct timespec t; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static uint64_t pw(uint64_t b, uint64_t e, uint64_t m){ uint64_t r=1%m; b%=m; while(e){ if(e&1) r=(u128)r*b%m; b=(u128)b*b%m; e>>=1;} return r; }
int main(int argc,char**argv){
    long n=atol(argv[1]), b=atol(argv[2]), c=atol(argv[3]), u=atol(argv[4]), s=atol(argv[5]);
    long M=n/b; double t0=now(); uint64_t acc=0; /* sum of fractions mod 1 in units of 2^-64 */
    for (long m=1;m<=M;m++){
        long k=s*m, h=k/2, q=(u*m+h)&3; int sg;
        if (k%2==0) sg = (q==1)?1:(q==3)?-1:0; else sg = (q<2)?1:-1;
        if (!sg) continue;
        uint64_t mm=(uint64_t)m;
        uint64_t r = (u128)pw(2,h+n-b*m,mm)*pw(5,n-b*m,mm)%mm;        /* |Im d^m| 10^(n-bm) mod m */
        long cc = -c*sg; uint64_t cm = cc>=0 ? (uint64_t)cc%mm : (mm-((uint64_t)(-cc)%mm))%mm;
        r = (u128)r*cm%mm;
        acc += (uint64_t)(((u128)r<<64)/mm);                            /* wraps mod 1 */
    }
    printf("head n=%ld b=%ld terms=%ld cpu=%.4f frac64=%llu\n", n,b,M,now()-t0,(unsigned long long)acc);
}
