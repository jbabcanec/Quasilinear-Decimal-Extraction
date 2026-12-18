/*
 * sunit_sieve.c -- find Gaussian integers z = 10^b - d with small |d| whose primitive part
 * z' = z/g (g = content) has a y-smooth norm. These are the only z that can enter an exact
 * identity  sum_j c_j arg(z_j) = k pi/4  (every split prime must cancel).
 *
 * For each b <= B, every content g and every primitive z' = x + i y (y >= 1) with
 * |10^b - g z'| <= D_b, sieve x^2 + y^2 by split prime powers q = p^k <= QMAX
 * (roots x = +-s_q y mod q, s_q^2 = -1 mod q), then verify survivors by trial division.
 *
 * Output lines:  b g x y |d| alpha  p1:e1 p2:e2 ...   (e > 0: pi_p = a+bi divides z', a>b>0;
 *                                                     e < 0: the conjugate divides z'; p=2 listed as 2:e)
 * usage: sunit_sieve B Y AMAX DCAP
 *   D_b = min(10^(AMAX*b), DCAP), smoothness bound Y.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
typedef unsigned __int128 u128;
static uint64_t powmod(uint64_t b, uint64_t e, uint64_t m){u128 r=1,x=b%m; while(e){ if(e&1) r=r*x%m; x=x*x%m; e>>=1;} return (uint64_t)r;}
static int64_t gcd64(int64_t a,int64_t b){ if(a<0)a=-a; if(b<0)b=-b; while(b){int64_t t=a%b;a=b;b=t;} return a;}
typedef struct { uint32_t q, p; uint32_t s; float lg; } pp;   /* prime power q=p^k, root s, log2 p */
int main(int argc,char**argv){
  int B=atoi(argv[1]); long Y=atol(argv[2]); double AMAX=atof(argv[3]); long DCAP=atol(argv[4]);
  long QMAX = 1000000; if(Y>QMAX) QMAX=Y;
  /* primes */
  char *comp=calloc(QMAX+1,1); for(long i=2;i*i<=QMAX;i++) if(!comp[i]) for(long j=i*i;j<=QMAX;j+=i) comp[j]=1;
  int np=0, cap=1<<20; pp *P=malloc(sizeof(pp)*cap);
  uint32_t *sp=malloc(sizeof(uint32_t)*QMAX), *ga=malloc(sizeof(uint32_t)*QMAX), *gb=malloc(sizeof(uint32_t)*QMAX); int nsp=0;
  for(long p=5;p<=Y;p++){ if(comp[p]||p%4!=1) continue;
    /* sqrt(-1) mod p */
    uint64_t s=0; for(uint64_t a=2;;a++){ uint64_t t=powmod(a,(p-1)/4,p); if((u128)t*t%p==(uint64_t)p-1){s=t;break;} }
    /* Gaussian prime a+bi via Cornacchia-style: gcd(p, s+i) */
    uint64_t a=p,b=s; while((u128)b*b>(uint64_t)p){uint64_t t=a%b;a=b;b=t;}
    uint64_t c=(uint64_t)llround(sqrt((double)(p-b*b)));
    uint64_t A=b>c?b:c, Bb=b>c?c:b; sp[nsp]=p; ga[nsp]=A; gb[nsp]=Bb; nsp++;
    /* prime powers with Hensel-lifted roots */
    uint64_t q=p, r=s;
    while(q<=(uint64_t)QMAX){ P[np].q=q; P[np].p=p; P[np].s=r; P[np].lg=log2((double)p); np++;
      uint64_t q2=q*p; if(q2>(uint64_t)QMAX) break;
      /* lift: r' = r - (r^2+1)/(2r) mod q2 */
      u128 rr=r; u128 f=(rr*rr+1)%q2; uint64_t inv2r = powmod((2*r)%q2, q2 - q2/p - 1, q2); /* phi(q2)-1 */
      r = (uint64_t)((rr + q2 - (u128)f*inv2r%q2)%q2); q=q2; }
  }
  fprintf(stderr,"split primes <= %ld: %d, prime powers <= %ld: %d\n",Y,nsp,QMAX,np);
  long total=0, found=0;
  float *acc=NULL; long acccap=0;
  for(int b=1;b<=B;b++){
    int64_t P10=1; for(int i=0;i<b;i++) P10*=10;
    double Db=pow(10.0,AMAX*b); long D=(long)fmin(Db,(double)DCAP); if(D<1) D=1;
    for(long g=1;g<=D;g++) for(long y=1;y*g<=D;y++){
      double R=sqrt((double)D*D-(double)g*g*y*y);
      int64_t xlo=(int64_t)ceil((P10-R)/g), xhi=(int64_t)floor((P10+R)/g); if(xhi<xlo) continue;
      long L=xhi-xlo+1; if(L>acccap){acccap=L*2; acc=realloc(acc,sizeof(float)*acccap);} memset(acc,0,sizeof(float)*L);
      total+=L;
      for(int k=0;k<np;k++){ uint64_t q=P[k].q; if(y%P[k].p==0) continue;
        uint64_t r1=(uint64_t)((u128)P[k].s*(y%q)%q), r2=(q-r1)%q;
        int64_t base = xlo - ((xlo%(int64_t)q)+(int64_t)q)%(int64_t)q; /* largest multiple of q <= xlo */
        for(int t=0;t<2;t++){ uint64_t r=t?r2:r1; int64_t x0=base+(int64_t)r; if(x0<xlo) x0+=q; for(int64_t x=x0;x<=xhi;x+=q) acc[x-xlo]+=P[k].lg; }
      }
      for(long i=0;i<L;i++){ int64_t x=xlo+i; if(gcd64(x,y)!=1) continue;
        u128 N=(u128)x*x+(u128)y*y; double lN=log2((double)N);
        if(acc[i] < lN - 1.5) continue;  /* allow one factor 2 */
        /* verify by trial division */
        u128 M=N; int e2=0; while(M%2==0){M/=2;e2++;}
        char buf[4096]; int pos=0; int ok=1;
        int64_t dr=P10-g*x, di=-g*y; double ad=sqrt((double)dr*dr+(double)di*di);
        double alpha = ad>0? log10(ad)/b : 0;
        pos+=snprintf(buf+pos,sizeof buf-pos,"%d %ld %lld %ld %.3f %.5f",b,g,(long long)x,y,ad,alpha);
        if(e2) pos+=snprintf(buf+pos,sizeof buf-pos," 2:%d",e2);
        for(int j=0;j<nsp && M>1;j++){ uint64_t p=sp[j]; if(M%p) continue; int e=0; while(M%p==0){M/=p;e++;}
          /* which Gaussian prime divides z'=x+iy: (x+iy)(A-Bi) real part xA+yB = 0 mod p */
          int64_t A=ga[j],Bq=gb[j]; u128 re=((u128)((x%(int64_t)p+p)%p)*A + (u128)(y%p)*Bq)%p;
          int sg = re==0 ? 1 : -1;
          pos+=snprintf(buf+pos,sizeof buf-pos," %llu:%d",(unsigned long long)p,sg*e); }
        if(M!=1) ok=0;
        if(ok){ puts(buf); found++; }
      }
    }
    fprintf(stderr,"b=%d D=%ld cumulative candidates %ld smooth %ld\n",b,D,total,found);
  }
  return 0;
}
