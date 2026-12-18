/* bs_tail_vs_chud.c -- cost of a coreless real tail versus Chudnovsky, same GMP
 * binary-splitting framework, one thread.
 *
 *   chud D           : Chudnovsky P,Q,T for D digits (+ final sqrt/division timed apart)
 *   tail d X M D     : S = sum_{t>=0} (d/X)^t / (M+t) to D digits (relative), plain P,Q,B,T
 *   tailp d X M D    : same, with P=d^len, Q=X^len taken from a power cache (lengths
 *                      take <= 2 values per level of a balanced tree)
 *
 * The tail of series j of a coreless identity at position n is d^M * S with
 * M = n/b, X = 10^b and D = alpha*n + w digits, alpha = log10|d|/b.
 */
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

/* ---------------- Chudnovsky ---------------- */
static mpz_t C3_24;
static void chud(long a, long b, mpz_t P, mpz_t Q, mpz_t T){
  if(b-a==1){
    if(a==0){ mpz_set_ui(P,1); mpz_set_ui(Q,1); }
    else {
      mpz_set_si(P,6*a-5); mpz_mul_si(P,P,2*a-1); mpz_mul_si(P,P,6*a-1); mpz_neg(P,P);
      mpz_set_si(Q,a); mpz_mul_si(Q,Q,a); mpz_mul_si(Q,Q,a); mpz_mul(Q,Q,C3_24);
    }
    mpz_set_ui(T,545140134); mpz_mul_si(T,T,a); mpz_add_ui(T,T,13591409); mpz_mul(T,T,P);
    return;
  }
  long m=(a+b)/2; mpz_t P2,Q2,T2; mpz_inits(P2,Q2,T2,NULL);
  chud(a,m,P,Q,T); chud(m,b,P2,Q2,T2);
  mpz_mul(T,T,Q2); mpz_mul(T2,T2,P); mpz_add(T,T,T2);
  mpz_mul(P,P,P2); mpz_mul(Q,Q,Q2);
  mpz_clears(P2,Q2,T2,NULL);
}

/* ---------------- tail: sum (d/X)^t/(M+t) ---------------- */
static mpz_t Dz, Xz; static long Mg;
static void tail(long a, long b, mpz_t P, mpz_t Q, mpz_t Bq, mpz_t T){
  if(b-a==1){
    if(a==0){ mpz_set_ui(P,1); mpz_set_ui(Q,1);} else { mpz_set(P,Dz); mpz_set(Q,Xz); }
    mpz_set_si(Bq, Mg+a); mpz_set(T,P); return;
  }
  long m=(a+b)/2; mpz_t P2,Q2,B2,T2,tmp; mpz_inits(P2,Q2,B2,T2,tmp,NULL);
  tail(a,m,P,Q,Bq,T); tail(m,b,P2,Q2,B2,T2);
  /* T = T1*B2*Q2 + T2*B1*P1 */
  mpz_mul(tmp,B2,Q2); mpz_mul(T,T,tmp);
  mpz_mul(tmp,Bq,P); mpz_mul(T2,T2,tmp); mpz_add(T,T,T2);
  mpz_mul(P,P,P2); mpz_mul(Q,Q,Q2); mpz_mul(Bq,Bq,B2);
  mpz_clears(P2,Q2,B2,T2,tmp,NULL);
}

/* power-cached variant: P=d^(len) (len counted excluding t=0), Q=X^(len) */
#define CACHE 4096
static long ck[CACHE]; static mpz_t cd[CACHE], cx[CACHE]; static int ncache=0;
static void pw(long len, mpz_t outd, mpz_t outx){
  for(int i=0;i<ncache;i++) if(ck[i]==len){ mpz_set(outd,cd[i]); mpz_set(outx,cx[i]); return; }
  mpz_pow_ui(outd,Dz,len); mpz_pow_ui(outx,Xz,len);
  if(ncache<CACHE){ ck[ncache]=len; mpz_init_set(cd[ncache],outd); mpz_init_set(cx[ncache],outx); ncache++; }
}
/* returns B and T for [a,b); P,Q implicit = powers of (b-a) (minus 1 if a==0) */
static void tailp(long a, long b, mpz_t Bq, mpz_t T){
  if(b-a==1){ mpz_set_si(Bq,Mg+a); if(a==0) mpz_set_ui(T,1); else mpz_set(T,Dz); return; }
  long m=(a+b)/2; mpz_t B2,T2,pd,px; mpz_inits(B2,T2,pd,px,NULL);
  tailp(a,m,Bq,T); tailp(m,b,B2,T2);
  long l1 = (m-a) - (a==0?1:0), l2 = b-m;
  pw(l2,pd,px);  mpz_mul(px,px,B2); mpz_mul(T,T,px);          /* T1*B2*X^l2 */
  pw(l1,pd,px);  mpz_mul(pd,pd,Bq); mpz_mul(T2,T2,pd);        /* T2*B1*d^l1 */
  mpz_add(T,T,T2); mpz_mul(Bq,Bq,B2);
  mpz_clears(B2,T2,pd,px,NULL);
}

int main(int argc, char**argv){
  if(argc<2){ fprintf(stderr,"usage\n"); return 1; }
  if(!strcmp(argv[1],"chud")){
    long D=atol(argv[2]); long K=(long)(D/14.181647462725477)+2;
    mpz_init_set_str(C3_24,"10939058860032000",10);
    mpz_t P,Q,T; mpz_inits(P,Q,T,NULL);
    double t0=now(); chud(0,K,P,Q,T); double t1=now();
    /* finish: pi = 426880 sqrt(10005) Q / T at D digits (as integers scaled by 10^D... use 2^prec) */
    long prec=(long)(D*3.3219280948873622)+64;
    mpz_t s,num; mpz_inits(s,num,NULL);
    mpz_set_ui(s,10005); mpz_mul_2exp(s,s,2*prec); mpz_sqrt(s,s);
    mpz_mul(num,Q,s); mpz_mul_ui(num,num,426880); mpz_tdiv_q(num,num,T);
    double t2=now();
    printf("chud D=%ld K=%ld bs=%.3f finish=%.3f topbits P=%zu Q=%zu T=%zu\n",D,K,t1-t0,t2-t1,
       mpz_sizeinbase(P,2),mpz_sizeinbase(Q,2),mpz_sizeinbase(T,2));
    return 0;
  }
  int cached = !strcmp(argv[1],"tailp");
  long d=atol(argv[2]); long X=atol(argv[3]); Mg=atol(argv[4]); long D=atol(argv[5]);
  double gain = log10((double)X/(double)d);
  long K=(long)(D/gain)+2;
  mpz_init_set_si(Dz,d); mpz_init_set_si(Xz,X);
  double t0=now(), t1;
  mpz_t P,Q,Bq,T; mpz_inits(P,Q,Bq,T,NULL);
  if(cached){ tailp(0,K,Bq,T); t1=now(); }
  else { tail(0,K,P,Q,Bq,T); t1=now(); }
  printf("%s d=%ld X=%ld M=%ld D=%ld K=%ld bs=%.3f topbits B=%zu T=%zu\n",argv[1],d,X,Mg,D,K,t1-t0,
     mpz_sizeinbase(Bq,2),mpz_sizeinbase(T,2));
  return 0;
}
