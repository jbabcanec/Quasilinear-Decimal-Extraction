/*
 * coreless.c -- head + real-tail ("coreless") extraction of 10^n * arg(X - d)
 * for X = 2^a 5^c, Gaussian d, and its use for decimal digits of pi.
 *
 *   arg(X - d) = -Im sum_{m>=1} d^m / (m X^m)
 *
 *   head  m <= m0 = floor(n / max(a,c)):  -Im(d^m) 2^(n-am) 5^(n-cm) / m,
 *         fractional part from residues mod m (64-bit words, 128-bit accumulator)
 *   tail  m >  m0:  -Im[ G * S ],  G = d^m0 2^(n-a m0) 5^(n-c m0) (exact),
 *         S = sum_{j>=1} z^j/(m0+j),  z = d/X   (real number, ~log2|G| bits)
 *
 * Two tail evaluators (both binary splitting over FLINT fmpz, finish in arb):
 *   DIRECT     S = T/(B X^J),  T,B from the series itself
 *   FACTORIAL  S = d/(a'(X-d)) * sum_k k!/(a'+1)_k w^k,  a' = m0+1, w = d/(d-X)
 *              (Pfaff transform of 2F1(1,a';a'+1;z); converges log2(a'/k) bits
 *               per term faster than DIRECT)
 *
 * Modes:
 *   coreless tail   a c dr di n method        time one tail (method 0 direct, 1 factorial)
 *   coreless arg    a c dr di n               head+tail vs. direct arb arg, check
 *   coreless pi     N w method                pi digits N..N+w-1 from the 3-term identity
 *                                             pi = 16 atan(1/5) - 4 atan(1/41) + 8 atan(1/99)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/arb.h>
#include <flint/acb.h>

typedef unsigned __int128 u128;
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}

/* ---------------- Gaussian integers over fmpz ---------------- */
typedef struct { fmpz_t re, im; } gz_struct;
typedef gz_struct gz_t[1];
static void gz_init(gz_t x){fmpz_init(x->re);fmpz_init(x->im);}
static void gz_clear(gz_t x){fmpz_clear(x->re);fmpz_clear(x->im);}
static void gz_set_si(gz_t x, slong r, slong i){fmpz_set_si(x->re,r);fmpz_set_si(x->im,i);}
static void gz_set(gz_t x, const gz_t y){fmpz_set(x->re,y->re);fmpz_set(x->im,y->im);}
/* r = x*y, 3 multiplications; r may alias x or y */
static void gz_mul(gz_t r, const gz_t x, const gz_t y){
  fmpz_t t1,t2,t3,u; fmpz_init(t1);fmpz_init(t2);fmpz_init(t3);fmpz_init(u);
  fmpz_mul(t1,x->re,y->re); fmpz_mul(t2,x->im,y->im);
  fmpz_add(t3,x->re,x->im); fmpz_add(u,y->re,y->im); fmpz_mul(t3,t3,u);
  fmpz_sub(r->re,t1,t2); fmpz_sub(t3,t3,t1); fmpz_sub(r->im,t3,t2);
  fmpz_clear(t1);fmpz_clear(t2);fmpz_clear(t3);fmpz_clear(u);}
static void gz_mul_fmpz(gz_t r, const gz_t x, const fmpz_t y){fmpz_mul(r->re,x->re,y);fmpz_mul(r->im,x->im,y);}
static void gz_pow(gz_t r, const gz_t x, ulong e){
  gz_t b; gz_init(b); gz_set(b,x); gz_set_si(r,1,0);
  while(e){ if(e&1) gz_mul(r,r,b); e>>=1; if(e) gz_mul(b,b,b);} gz_clear(b);}
static void gz_add(gz_t r,const gz_t x,const gz_t y){fmpz_add(r->re,x->re,y->re);fmpz_add(r->im,x->im,y->im);}

/* ---------------- power caches ---------------- */
#define CMAX 512
typedef struct { slong len[CMAX]; gz_struct v[CMAX]; int n; gz_t base; } gcache;
static void gcache_init(gcache *c, slong br, slong bi){c->n=0; gz_init(c->base); gz_set_si(c->base,br,bi);}
static gz_struct *gcache_get(gcache *c, slong len){
  for(int i=0;i<c->n;i++) if(c->len[i]==len) return &c->v[i];
  if(c->n>=CMAX){fprintf(stderr,"cache full\n");exit(1);}
  gz_struct *p=&c->v[c->n]; fmpz_init(p->re); fmpz_init(p->im);
  gz_pow((gz_struct*)p,c->base,len); c->len[c->n++]=len; return p;}
static void gcache_clear(gcache *c){for(int i=0;i<c->n;i++){fmpz_clear(c->v[i].re);fmpz_clear(c->v[i].im);} gz_clear(c->base);}
typedef struct { slong len[CMAX]; fmpz v[CMAX]; int n; ulong base; } fcache;
static void fcache_init(fcache *c, ulong b){c->n=0;c->base=b;}
static fmpz *fcache_get(fcache *c, slong len){
  for(int i=0;i<c->n;i++) if(c->len[i]==len) return &c->v[i];
  fmpz *p=&c->v[c->n]; fmpz_init(p); fmpz_set_ui(p,c->base); fmpz_pow_ui(p,p,len); c->len[c->n++]=len; return p;}
static void fcache_clear(fcache *c){for(int i=0;i<c->n;i++) fmpz_clear(&c->v[i]);}

/* ---------------- tail problem description ---------------- */
typedef struct {
  ulong a, c;        /* X = 2^a 5^c */
  slong dr, di;      /* d */
  ulong m0;
  gcache dpow, epow; /* powers of d and of e = d - X */
  fcache f5;         /* powers of 5^c */
  slong er, ei;      /* e = d - X (fits slong for small X) */
} tailctx;

/* DIRECT: S(l,r) = sum_{j=l}^{r-1} prod_{i=l}^{j}(d/X) / (m0+j) = T/(B X^(r-l)) */
static void bs_direct(tailctx *C, slong l, slong r, gz_t T, fmpz_t B){
  if(r-l==1){ gz_set_si(T,C->dr,C->di); fmpz_set_ui(B,C->m0+l); return; }
  if(r-l<=8){ /* small leaf block, sequential */
    gz_t Tr; fmpz_t Br,V; gz_init(Tr); fmpz_init(Br); fmpz_init(V);
    gz_set_si(T,C->dr,C->di); fmpz_set_ui(B,C->m0+l);
    for(slong j=l+1;j<r;j++){
      /* append one term on the right: T = T*X*(m0+j) + d^(j-l+1)*B */
      fmpz_set_ui(V,C->m0+j); fmpz_mul(V,V,fcache_get(&C->f5,1));
      gz_mul_fmpz(T,T,V); fmpz_mul_2exp(T->re,T->re,C->a); fmpz_mul_2exp(T->im,T->im,C->a);
      gz_struct *dp=gcache_get(&C->dpow,j-l+1); gz_mul_fmpz(Tr,dp,B); gz_add(T,T,Tr);
      fmpz_mul_ui(B,B,C->m0+j);
    }
    gz_clear(Tr); fmpz_clear(Br); fmpz_clear(V); return;
  }
  slong m=(l+r)/2; gz_t TR; fmpz_t BR,V; gz_init(TR); fmpz_init(BR); fmpz_init(V);
  bs_direct(C,l,m,T,B); bs_direct(C,m,r,TR,BR);
  /* T = T_L * X^(r-m) * B_R + d^(m-l) * B_L * T_R */
  fmpz_mul(V,fcache_get(&C->f5,r-m),BR);
  gz_mul_fmpz(T,T,V); fmpz_mul_2exp(T->re,T->re,C->a*(r-m)); fmpz_mul_2exp(T->im,T->im,C->a*(r-m));
  gz_t U; gz_init(U); gz_mul_fmpz(U,gcache_get(&C->dpow,m-l),B); gz_mul(U,U,TR); gz_add(T,T,U); gz_clear(U);
  fmpz_mul(B,B,BR);
  gz_clear(TR); fmpz_clear(BR); fmpz_clear(V);
}

/* FACTORIAL: F(l,r) = sum_{k=l}^{r-1} prod_{i=l}^{k-1} p(i)/q(i),
   p(i)=(i+1) d, q(i)=(A+1+i) e, A=m0+1;  F = T/(Qr e^(r-l)), P = Pr d^(r-l) */
static void bs_fact(tailctx *C, slong l, slong r, gz_t T, fmpz_t Pr, fmpz_t Qr){
  ulong A=C->m0+1;
  if(r-l==1){ fmpz_set_ui(Pr,l+1); fmpz_set_ui(Qr,A+1+l);
    fmpz_set_si(T->re,C->er); fmpz_set_si(T->im,C->ei); gz_mul_fmpz(T,T,Qr); return; }
  slong m=(l+r)/2; gz_t TR,U; fmpz_t PR,QR; gz_init(TR); gz_init(U); fmpz_init(PR); fmpz_init(QR);
  bs_fact(C,l,m,T,Pr,Qr); bs_fact(C,m,r,TR,PR,QR);
  /* T = T_L * QR * e^(r-m) + Pr_L * d^(m-l) * T_R */
  gz_mul_fmpz(U,gcache_get(&C->epow,r-m),QR); gz_mul(T,T,U);
  gz_mul_fmpz(U,gcache_get(&C->dpow,m-l),Pr); gz_mul(U,U,TR); gz_add(T,T,U);
  fmpz_mul(Pr,Pr,PR); fmpz_mul(Qr,Qr,QR);
  gz_clear(TR); gz_clear(U); fmpz_clear(PR); fmpz_clear(QR);
}

/* G = d^m0 2^(n-a m0) 5^(n-c m0) */
static void make_G(gz_t G, slong dr, slong di, ulong a, ulong c, ulong n, ulong m0){
  gz_t d; gz_init(d); gz_set_si(d,dr,di); gz_pow(G,d,m0);
  fmpz_t f; fmpz_init(f); fmpz_set_ui(f,5); fmpz_pow_ui(f,f,n-c*m0); gz_mul_fmpz(G,G,f);
  fmpz_mul_2exp(G->re,G->re,n-a*m0); fmpz_mul_2exp(G->im,G->im,n-a*m0);
  fmpz_clear(f); gz_clear(d);
}

/* tail = -Im[G S] as an arb with absolute error <= 2^-g (rigorous: arb radii + truncation bound) */
static double g_tbs, g_tfin, g_tG; static slong g_terms, g_topbits;
static void tail_eval(arb_t out, ulong a, ulong c, slong dr, slong di, ulong n, int method, slong g){
  ulong mx = a>c?a:c; ulong m0 = n/mx;
  double t0=now();
  gz_t G; gz_init(G); make_G(G,dr,di,a,c,n,m0);
  double t1=now(); g_tG=t1-t0;
  double X = pow(2.0,a)*pow(5.0,c), absd = sqrt((double)dr*dr+(double)di*di);
  double lgG = fmax(fmpz_bits(G->re),fmpz_bits(G->im)) + 1.0;
  slong prec = (slong)lgG + g + 64;
  tailctx C; C.a=a; C.c=c; C.dr=dr; C.di=di; C.m0=m0;
  gcache_init(&C.dpow,dr,di); fcache_init(&C.f5,1); fmpz_t five; fmpz_init(five);
  { ulong p5=1; for(ulong i=0;i<c;i++) p5*=5; C.f5.base=p5; }
  /* e = d - X as slong if X small enough */
  long double Xl=(long double)X; C.er = dr - (slong)Xl; C.ei = di; gcache_init(&C.epow,C.er,C.ei);
  acb_t S, num, den; acb_init(S); acb_init(num); acb_init(den);
  double lz = log2(absd/X); /* log2|z| < 0 */
  double trunc_log2; /* log2 of truncation bound on |G S - G S_J| */
  if(method==0){
    /* remainder: sum_{j>J} |z|^j/(m0+j) <= |z|^(J+1)/((m0+J+1)(1-|z|)) */
    slong J = 1; while(1){ trunc_log2 = lgG + (J+1)*lz - log2((double)m0+J+1) - log2(1-absd/X);
      if(trunc_log2 < -g-4) break; J++; }
    g_terms=J;
    gz_t T; fmpz_t B; gz_init(T); fmpz_init(B);
    bs_direct(&C,1,J+1,T,B);
    g_topbits = fmpz_bits(T->re)>fmpz_bits(T->im)?fmpz_bits(T->re):fmpz_bits(T->im);
    double t2=now(); g_tbs=t2-t1;
    /* S = T / (B 5^(cJ) 2^(aJ)) */
    fmpz_t D; fmpz_init(D); fmpz_set_ui(D,5); fmpz_pow_ui(D,D,c*J); fmpz_mul(D,D,B);
    arb_set_round_fmpz(acb_realref(num),T->re,prec); arb_set_round_fmpz(acb_imagref(num),T->im,prec);
    acb_set_round_fmpz(den,D,prec);
    acb_div(S,num,den,prec); acb_mul_2exp_si(S,S,-(slong)(a*J));
    fmpz_clear(D); gz_clear(T); fmpz_clear(B);
  } else {
    /* F = sum_k t_k, t_k = prod_{i<k} (i+1)|w|/(A+1+i), |w| = |d|/|X-d|; t_{k+1}/t_k < |w| */
    double A=(double)m0+1, aw = absd/hypot(X-dr,(double)di);
    double lpref = lgG + log2(absd) - log2(A) - log2(hypot(X-dr,(double)di));
    slong K=1; while(1){ double lt = K*log2(aw) + (lgamma(K+1.0)+lgamma(A+1.0)-lgamma(A+K+1.0))/log(2.0);
      trunc_log2 = lpref + lt - log2(1-aw); if(trunc_log2 < -g-4) break; K++; }
    g_terms=K;
    gz_t T; fmpz_t Pr,Qr; gz_init(T); fmpz_init(Pr); fmpz_init(Qr);
    bs_fact(&C,0,K,T,Pr,Qr);
    g_topbits = fmpz_bits(T->re)>fmpz_bits(T->im)?fmpz_bits(T->re):fmpz_bits(T->im);
    double t2=now(); g_tbs=t2-t1;
    /* S = d/(A (X-d)) * T/(Qr e^K) = -d * T / (A Qr e^(K+1)) */
    arb_set_round_fmpz(acb_realref(num),T->re,prec); arb_set_round_fmpz(acb_imagref(num),T->im,prec);
    acb_t ee; acb_init(ee); acb_set_si_si(ee,C.er,C.ei); acb_pow_ui(den,ee,K+1,prec);
    arb_t q; arb_init(q); arb_set_round_fmpz(q,Qr,prec); arb_mul_ui(q,q,(ulong)A,prec); acb_mul_arb(den,den,q,prec);
    acb_div(S,num,den,prec); acb_set_si_si(ee,-dr,-di); acb_mul(S,S,ee,prec);
    acb_clear(ee); arb_clear(q);
    gz_clear(T); fmpz_clear(Pr); fmpz_clear(Qr);
  }
  double t3=now();
  /* -Im(G S) */
  acb_t Ga; acb_init(Ga); acb_set_fmpz_fmpz(Ga,G->re,G->im); acb_mul(S,S,Ga,prec);
  arb_neg(out,acb_imagref(S));
  arb_add_error_2exp_si(out,(slong)ceil(trunc_log2)+1);
  g_tfin = now()-t3;
  acb_clear(Ga); acb_clear(S); acb_clear(num); acb_clear(den);
  gcache_clear(&C.dpow); gcache_clear(&C.epow); fcache_clear(&C.f5); fmpz_clear(five); gz_clear(G);
}

/* ---------------- head: words ---------------- */
static inline uint64_t mulmod(uint64_t x, uint64_t y, uint64_t m){ return (x*y)%m; } /* m < 2^32 */
static uint64_t powmod(uint64_t b, uint64_t e, uint64_t m){ uint64_t r=1%m; b%=m; while(e){ if(e&1) r=mulmod(r,b,m); b=mulmod(b,b,m); e>>=1;} return r; }
/* Im( d^m mod m ) for Gaussian d, as residue in [0,m) */
static uint64_t gim_pow(int64_t dr, int64_t di, uint64_t e, uint64_t m){
  uint64_t br=(uint64_t)(((dr%(int64_t)m)+(int64_t)m)%(int64_t)m), bi=(uint64_t)(((di%(int64_t)m)+(int64_t)m)%(int64_t)m);
  uint64_t rr=1%m, ri=0;
  while(e){ if(e&1){ uint64_t t1=mulmod(rr,br,m), t2=mulmod(ri,bi,m), t3=mulmod(rr,bi,m), t4=mulmod(ri,br,m);
      rr=(t1+m-t2)%m; ri=(t3+t4)%m; }
    e>>=1; if(e){ uint64_t t1=mulmod(br,br,m), t2=mulmod(bi,bi,m), t3=mulmod(br,bi,m);
      br=(t1+m-t2)%m; bi=(2*(u128)t3)%m; } }
  return ri;
}
/* fixed point frac( coef * sum_{m<=m0} -Im(d^m) 2^(n-am) 5^(n-cm) / m ) as u128 (units 2^-128); error < m0 ulp */
static u128 head_eval(long coef, ulong a, ulong c, slong dr, slong di, ulong n, ulong *m0out){
  ulong mx=a>c?a:c, m0=n/mx; u128 acc=0;
  for(ulong m=1;m<=m0;m++){
    if(m==1){ continue; } /* everything is an integer mod 1 */
    uint64_t im = gim_pow(dr,di,m,m); if(!im) continue;
    uint64_t t = mulmod(im, powmod(2,n-a*m,m), m); t = mulmod(t, powmod(5,n-c*m,m), m);
    int64_t cc = (int64_t)(coef % (long)m); if(cc<0) cc+=m; t = mulmod(t,(uint64_t)cc,m);
    uint64_t r = t ? m - t : 0; /* minus sign: -coef*Im(..)/m */
    if(!r) continue;
    u128 x = ((u128)r)<<64; uint64_t hi = (uint64_t)(x/m), rem=(uint64_t)(x%m); uint64_t lo=(uint64_t)((((u128)rem)<<64)/m);
    acc += (((u128)hi)<<64) | lo;
  }
  *m0out=m0; return acc;
}
static void u128_to_arb(arb_t x, u128 v){
  arb_t t; arb_init(t); arb_set_ui(x,(ulong)(v>>64)); arb_mul_2exp_si(x,x,64); arb_set_ui(t,(ulong)v); arb_add(x,x,t,256); arb_mul_2exp_si(x,x,-128); arb_clear(t);}
static void arb_frac(arb_t x, slong prec){ fmpz_t f; fmpz_init(f); arf_get_fmpz(f,arb_midref(x),ARF_RND_FLOOR); arb_sub_fmpz(x,x,f,prec); fmpz_clear(f);}

/* frac(10^n * coef * arg(X-d)) via head + tail, as arb with rigorous error */
static double g_thead, g_ttail;
static void coreless_frac(arb_t out, long coef, ulong a, ulong c, slong dr, slong di, ulong n, int method, slong g){
  ulong m0; double t0=now();
  u128 h = head_eval(coef,a,c,dr,di,n,&m0);
  double t1=now(); g_thead=t1-t0;
  arb_t H,T; arb_init(H); arb_init(T);
  u128_to_arb(H,h); arb_add_error_2exp_si(H,(slong)ceil(log2((double)m0+2))-128);
  tail_eval(T,a,c,dr,di,n,method,g);
  g_ttail=now()-t1;
  { slong ex = arf_abs_bound_lt_2exp_si(arb_midref(T)); if(ex<0) ex=0; arb_mul_si(T,T,coef,ex+g+128); }
  arb_frac(T,512); arb_add(out,H,T,512); arb_frac(out,512);
  arb_clear(H); arb_clear(T);
}

static char *load_ref(const char *path){ FILE*f=fopen(path,"rb"); if(!f) return NULL; fseek(f,0,SEEK_END); long L=ftell(f); fseek(f,0,SEEK_SET);
  char*s=malloc(L+1); if(fread(s,1,L,f)!=(size_t)L){fclose(f);return NULL;} s[L]=0; fclose(f); return s;}

int main(int argc, char**argv){
  flint_set_num_threads(1);
  if(argc<2){fprintf(stderr,"usage: see header\n");return 1;}
  if(!strcmp(argv[1],"tail")){
    ulong a=atol(argv[2]),c=atol(argv[3]); slong dr=atol(argv[4]),di=atol(argv[5]); ulong n=atol(argv[6]); int meth=atoi(argv[7]);
    arb_t T; arb_init(T); double t0=now(); tail_eval(T,a,c,dr,di,n,meth,128); double t1=now();
    double X=pow(2,a)*pow(5,c); double alpha = log10(hypot(dr,di))/log10(X);
    printf("tail a=%lu c=%lu d=%ld%+ldi n=%lu method=%s alpha(nominal)=%.4f terms=%ld topbits=%ld (%.2f bits/digit-of-n) "
           "G=%.3fs bs=%.3fs finish=%.3fs total=%.3fs  acc=%ld bits\n",
      a,c,(long)dr,(long)di,n,meth?"factorial":"direct",alpha,(long)g_terms,(long)g_topbits,(double)g_topbits/n,g_tG,g_tbs,g_tfin,t1-t0,(long)arb_rel_accuracy_bits(T));
    arb_clear(T); flint_cleanup(); return 0;
  }
  if(!strcmp(argv[1],"agree")){ /* the two tail methods agree */
    ulong a=atol(argv[2]),c=atol(argv[3]); slong dr=atol(argv[4]),di=atol(argv[5]); ulong n=atol(argv[6]);
    arb_t T0,T1,D; arb_init(T0); arb_init(T1); arb_init(D);
    tail_eval(T0,a,c,dr,di,n,0,128); tail_eval(T1,a,c,dr,di,n,1,128);
    arb_sub(D,T0,T1,4096); printf("direct-factorial difference: "); arb_printd(D,10); printf("  overlap=%d\n",arb_overlaps(T0,T1));
    printf("frac(direct)="); arb_frac(T0,512); arb_printd(T0,30); printf("\n");
    return 0;
  }
  if(!strcmp(argv[1],"arg")){
    ulong a=atol(argv[2]),c=atol(argv[3]); slong dr=atol(argv[4]),di=atol(argv[5]); ulong n=atol(argv[6]); int meth=argc>7?atoi(argv[7]):1;
    arb_t F,R,x,y; arb_init(F); arb_init(R); arb_init(x); arb_init(y);
    double t0=now(); coreless_frac(F,1,a,c,dr,di,n,meth,128); double t1=now();
    /* reference: arb atan2 at full precision */
    slong prec=(slong)(n*3.33)+256; fmpz_t X; fmpz_init(X); fmpz_set_ui(X,5); fmpz_pow_ui(X,X,c); fmpz_mul_2exp(X,X,a);
    fmpz_sub_si(X,X,dr); arb_set_fmpz(x,X); arb_set_si(y,-di); arb_atan2(R,y,x,prec);
    fmpz_set_ui(X,10); fmpz_pow_ui(X,X,n); arb_mul_fmpz(R,R,X,prec); arb_frac(R,512); double t2=now();
    printf("arg(X-d) X=2^%lu5^%lu d=%ld%+ldi n=%lu\n  coreless: ",a,c,(long)dr,(long)di,n); arb_printd(F,30);
    printf("\n  arb ref : "); arb_printd(R,30); printf("\n  overlap=%d  coreless %.3fs (head %.3fs tail %.3fs)  ref %.3fs\n",arb_overlaps(F,R),t1-t0,g_thead,g_ttail,t2-t1);
    return 0;
  }
  if(!strcmp(argv[1],"pi")){
    ulong N=atol(argv[2]); int w=atoi(argv[3]); int meth=atoi(argv[4]); ulong n=N-1;
    /* pi = 16 arg(10+2i) - 4 arg(41+i) + 8 arg(99+i);  arg(X-d): (a,c,d) */
    long coef[8]={16,-4,8}; ulong A[8]={1,3,2},Cc[8]={1,1,2}; slong DR[8]={0,-1,1},DI[8]={-2,-1,-1}; int ns=3;
    /* optional identity: pi = sum coef_j arg(2^a 5^c - d_j), given as groups "coef a c dr di" after method */
    if(argc>5){ ns=(argc-5)/5; for(int j=0;j<ns;j++){ coef[j]=atol(argv[5+5*j]); A[j]=atol(argv[6+5*j]); Cc[j]=atol(argv[7+5*j]); DR[j]=atol(argv[8+5*j]); DI[j]=atol(argv[9+5*j]); } }
    arb_t tot,F; arb_init(tot); arb_init(F); double th=0,tt=0; double t0=now();
    for(int j=0;j<ns;j++){ coreless_frac(F,coef[j],A[j],Cc[j],DR[j],DI[j],n,meth,(slong)(w*3.33)+96);
      th+=g_thead; tt+=g_ttail; arb_add(tot,tot,F,512);
      fprintf(stderr,"  series %d: head %.3fs tail %.3fs (terms %ld, topbits %ld = %.2f n)\n",j,g_thead,g_ttail,(long)g_terms,(long)g_topbits,(double)g_topbits/(n?n:1)); }
    arb_frac(tot,512); double t1=now();
    /* digits = floor(10^w frac) with certification */
    arb_t lo,hi; arb_init(lo); arb_init(hi); fmpz_t P,fl,fh; fmpz_init(P); fmpz_init(fl); fmpz_init(fh);
    fmpz_set_ui(P,10); fmpz_pow_ui(P,P,w); arb_mul_fmpz(tot,tot,P,512);
    arf_t l,h; arf_init(l); arf_init(h); arb_get_lbound_arf(l,tot,512); arb_get_ubound_arf(h,tot,512);
    arf_get_fmpz(fl,l,ARF_RND_FLOOR); arf_get_fmpz(fh,h,ARF_RND_FLOOR);
    int cert = fmpz_equal(fl,fh); if(fmpz_sgn(fl)<0) fmpz_add(fl,fl,P);
    char *ds = fmpz_get_str(NULL,10,fl); char buf[64]; snprintf(buf,sizeof buf,"%*s",w,ds);
    for(int i=0;buf[i];i++) if(buf[i]==' ') buf[i]='0';
    char *ref = load_ref("/tmp/claude-0/s/048151319241/scratchpad/pi_2M.txt"); int ok=-1;
    if(ref && N+w+1<=2000001){ ok = strncmp(buf,ref+N+1,w)==0; }
    printf("N=%lu w=%d digits=%s certified=%d match_ref=%d  total %.3fs (heads %.3fs, tails %.3fs)\n",N,w,buf,cert,ok,t1-t0,th,tt);
    return 0;
  }
  return 1;
}
