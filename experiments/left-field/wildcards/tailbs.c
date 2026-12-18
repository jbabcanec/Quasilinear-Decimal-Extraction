/* Same-code GMP binary splitting: Chudnovsky pi vs the Gaussian 'alpha-game' tail.
 *   ./tailbs chud n            : floor(10^(n+40) * pi) via Chudnovsky; prints seconds
 *   ./tailbs tail n c a e dr di : frac(-c Im sum_{m>M} d^m 2^(n-am) 5^(n-em)/m) * 2^96; prints seconds
 * Single-threaded, plain recursion, single-term leaves in both, so per-term overhead is equal. */
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static double now(void){ struct timespec t; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t); return t.tv_sec+1e-9*t.tv_nsec; }

/* ---------------- Chudnovsky ---------------- */
static void chud(mpz_t P, mpz_t Q, mpz_t T, long a, long b){
    if (b - a == 1){
        if (a == 0){ mpz_set_ui(P,1); mpz_set_ui(Q,1); }
        else {
            mpz_set_si(P, 6*a-5); mpz_mul_si(P,P,2*a-1); mpz_mul_si(P,P,6*a-1);
            mpz_set_si(Q, a); mpz_mul_si(Q,Q,a); mpz_mul_si(Q,Q,a); mpz_mul_ui(Q,Q,10939058860032000UL);
        }
        mpz_set_ui(T, 545140134UL); mpz_mul_si(T,T,a); mpz_add_ui(T,T,13591409UL); mpz_mul(T,T,P);
        if (a & 1) mpz_neg(T,T);
        return;
    }
    long m = (a+b)/2; mpz_t P2,Q2,T2; mpz_inits(P2,Q2,T2,NULL);
    chud(P,Q,T,a,m); chud(P2,Q2,T2,m,b);
    mpz_mul(T,T,Q2); mpz_mul(T2,T2,P); mpz_add(T,T,T2);
    mpz_mul(P,P,P2); mpz_mul(Q,Q,Q2);
    mpz_clears(P2,Q2,T2,NULL);
}

/* ---------------- Gaussian tail ---------------- */
typedef struct { mpz_t r, i; } gz;
static void gz_init(gz *x){ mpz_init(x->r); mpz_init(x->i); }
static void gz_clear(gz *x){ mpz_clear(x->r); mpz_clear(x->i); }
static void gz_mul(gz *z, gz *x, gz *y){ /* z = x*y, z may alias */
    mpz_t a,b; mpz_inits(a,b,NULL);
    mpz_mul(a,x->r,y->r); mpz_submul(a,x->i,y->i);
    mpz_mul(b,x->r,y->i); mpz_addmul(b,x->i,y->r);
    mpz_swap(z->r,a); mpz_swap(z->i,b); mpz_clears(a,b,NULL);
}
static long G_dr, G_di, G_X, G_M1;
/* S(l,r) = sum_{k=l}^{r-1} (d/X)^(k-l)/(M1+k) = T/(B Q);  P=d^len, Q=X^len */
static void gtail(gz *P, mpz_t Q, mpz_t B, gz *T, long l, long r){
    if (r - l == 1){
        mpz_set_si(P->r,G_dr); mpz_set_si(P->i,G_di);
        mpz_set_si(Q,G_X); mpz_set_si(B,G_M1+l);
        mpz_set_si(T->r,G_X); mpz_set_ui(T->i,0);
        return;
    }
    long m=(l+r)/2; gz P2,T2; mpz_t Q2,B2,k; gz_init(&P2); gz_init(&T2); mpz_inits(Q2,B2,k,NULL);
    gtail(P,Q,B,T,l,m); gtail(&P2,Q2,B2,&T2,m,r);
    /* T = B2 Q2 T1 + B1 P1 T2 */
    mpz_mul(k,B2,Q2); mpz_mul(T->r,T->r,k); mpz_mul(T->i,T->i,k);
    gz_mul(&T2,P,&T2); mpz_mul(T2.r,T2.r,B); mpz_mul(T2.i,T2.i,B);
    mpz_add(T->r,T->r,T2.r); mpz_add(T->i,T->i,T2.i);
    gz_mul(P,P,&P2); mpz_mul(Q,Q,Q2); mpz_mul(B,B,B2);
    gz_clear(&P2); gz_clear(&T2); mpz_clears(Q2,B2,k,NULL);
}


/* ---------------- tail2: d = unit*(1+i)^s (norm a power of 2), X = 2^a 5^e ----------------
 * P = d^len is never stored: multiplying by it is a shift, a quarter-turn and at most one (1+i).
 * Q = X^len is never stored: multiplying by it is a shift and a cached power of 5.            */
static long D_s, D_unit;          /* d = i^D_unit * (1+i)^D_s */
static long A_X, E_X;
static mpz_t *POW5; static long POW5_n;
static long CK[256]; static mpz_t CV[256]; static int CN = 0;
static void mul_pow5(mpz_t x, long k){ /* x *= 5^k; per-level exponents repeat, so cache by k */
    if (k == 0) return;
    for (int j=0;j<CN;j++) if (CK[j]==k){ mpz_mul(x,x,CV[j]); return; }
    if (CN < 256){ CK[CN]=k; mpz_init(CV[CN]); mpz_ui_pow_ui(CV[CN],5,k); mpz_mul(x,x,CV[CN]); CN++; return; }
    mpz_t t; mpz_init(t); mpz_ui_pow_ui(t,5,k); mpz_mul(x,x,t); mpz_clear(t);
}
static void rot(gz *x, long q){ /* x *= i^q */
    q &= 3;
    for (long j=0;j<q;j++){ mpz_swap(x->r,x->i); mpz_neg(x->r,x->r); } /* (a+bi)i = -b + ai */
}
static void mul_dpow(gz *x, long len){ /* x *= d^len */
    long s = D_s*len;                 /* (1+i)^s = (2i)^(s/2) (1+i)^(s%2) */
    if (s & 1){ mpz_t t; mpz_init(t); mpz_sub(t,x->r,x->i); mpz_add(x->i,x->r,x->i); mpz_swap(x->r,t); mpz_clear(t); }
    mpz_mul_2exp(x->r,x->r,s/2); mpz_mul_2exp(x->i,x->i,s/2);
    rot(x, s/2 + D_unit*len);
}
static void gtail2(mpz_t B, gz *T, long l, long r){
    /* S(l,r) = T / (B * X^(r-l)) */
    if (r - l == 1){ mpz_set_si(B,G_M1+l); mpz_set_si(T->r,G_X); mpz_set_ui(T->i,0); return; }
    long m=(l+r)/2, len1=m-l, len2=r-m; gz T2; mpz_t B2; gz_init(&T2); mpz_init(B2);
    gtail2(B,T,l,m); gtail2(B2,&T2,m,r);
    /* T = B2 X^len2 T1 + B1 d^len1 T2 */
    mpz_mul(T->r,T->r,B2); mpz_mul(T->i,T->i,B2);
    mpz_mul_2exp(T->r,T->r,A_X*len2); mpz_mul_2exp(T->i,T->i,A_X*len2);
    mul_pow5(T->r,E_X*len2); mul_pow5(T->i,E_X*len2);
    mul_dpow(&T2,len1); mpz_mul(T2.r,T2.r,B); mpz_mul(T2.i,T2.i,B);
    mpz_add(T->r,T->r,T2.r); mpz_add(T->i,T->i,T2.i);
    mpz_mul(B,B,B2);
    gz_clear(&T2); mpz_clear(B2);
}

int main(int argc, char **argv){
    if (argc < 3){ fprintf(stderr,"usage\n"); return 1; }
    long n = atol(argv[2]);
    if (!strcmp(argv[1],"chud")){
        long digits = n + 40, terms = (long)(digits/14.181647462725477)+2;
        mpz_t P,Q,T,one,s; mpz_inits(P,Q,T,one,s,NULL);
        double t0=now(); chud(P,Q,T,0,terms); double t1=now();
        mpz_ui_pow_ui(one,10,digits); mpz_mul(s,one,one); mpz_mul_ui(s,s,10005); mpz_sqrt(s,s);
        mpz_mul(Q,Q,s); mpz_mul_ui(Q,Q,426880); mpz_tdiv_q(Q,Q,T); double t2=now();
        mpz_t w; mpz_init(w); mpz_ui_pow_ui(one,10,40); mpz_tdiv_q(w,Q,one); mpz_ui_pow_ui(one,10,12); mpz_mod(w,w,one);
        gmp_printf("chud n=%ld terms=%ld bsplit=%.4f final=%.4f total=%.4f last12_of_floor(10^n pi)=%Zd\n", n, terms, t1-t0, t2-t1, t2-t0, w);
        return 0;
    }
    int fast = !strcmp(argv[1],"tail2");
    /* tail */
    long c=atol(argv[3]), a=atol(argv[4]), e=atol(argv[5]); G_dr=atol(argv[6]); G_di=atol(argv[7]);
    G_X = 1; for(long i=0;i<a;i++) G_X*=2; for(long i=0;i<e;i++) G_X*=5;
    long M = a ? n/a : -1; if (e && (M<0 || n/e < M)) M = n/e;
    long M1 = M+1, u = n - a*M1, v = n - e*M1;
    double absd = hypot((double)G_dr,(double)G_di);
    double log2mag = M1*log2(absd) + u + v*log2(5.0) - log2((double)M1) + log2(fabs((double)c));
    long R = (long)ceil((log2mag + 96 + 9)/log2(G_X/absd)); if (R<1) R=1;
    G_M1 = M1;
    gz P,T,dp,base; mpz_t Q,B,num,den,t; gz_init(&P); gz_init(&T); gz_init(&dp); gz_init(&base); mpz_inits(Q,B,num,den,t,NULL);
    double t0, t1;
    if (fast){
        /* identify d = i^u (1+i)^s */
        long nr=G_dr, ni=G_di, s=0; while ((nr+ni)%2==0 && !(nr==0&&ni==0) && !( (labs(nr)+labs(ni))==1 )){ long r2=(nr+ni)/2, i2=(ni-nr)/2; nr=r2; ni=i2; s++; }
        /* now (dr+di i) = (1+i)^s (nr + ni i), nr+ni i must be a unit */
        if (labs(nr)+labs(ni)!=1){ fprintf(stderr,"tail2 needs d = unit*(1+i)^s\n"); return 2; }
        D_s=s; D_unit = (nr==1)?0:(ni==1)?1:(nr==-1)?2:3;
        A_X=a; E_X=e; POW5_n=64; POW5=malloc(sizeof(mpz_t)*POW5_n); for(long j=0;j<POW5_n;j++) mpz_init(POW5[j]);
        /* cache only small exponents directly; larger ones via a per-call power (few distinct per level) */
        t0=now(); gtail2(B,&T,0,R); t1=now();
        mpz_ui_pow_ui(Q,2,a*R); { mpz_t t5; mpz_init(t5); mpz_ui_pow_ui(t5,5,e*R); mpz_mul(Q,Q,t5); mpz_clear(t5);} 
    } else { t0=now(); gtail(&P,Q,B,&T,0,R); t1=now(); }
    mpz_set_ui(dp.r,1); mpz_set_ui(dp.i,0); mpz_set_si(base.r,G_dr); mpz_set_si(base.i,G_di);
    for (long k=M1;k;k>>=1){ if(k&1) gz_mul(&dp,&dp,&base); gz_mul(&base,&base,&base); }
    gz_mul(&dp,&dp,&T);
    mpz_mul_si(num,dp.i,-c); mpz_mul(den,B,Q);
    if (u>=0) mpz_mul_2exp(num,num,u); else mpz_mul_2exp(den,den,-u);
    if (v>=0){ mpz_ui_pow_ui(t,5,v); mpz_mul(num,num,t);} else { mpz_ui_pow_ui(t,5,-v); mpz_mul(den,den,t);}
    mpz_mul_2exp(num,num,96); mpz_fdiv_q(num,num,den); mpz_fdiv_r_2exp(num,num,96);
    double t2=now();
    gmp_printf("tail n=%ld X=%ld d=(%ld,%ld) M=%ld R=%ld digits=%.0f bsplit=%.4f final=%.4f total=%.4f frac96=%Zd\n",
               n,G_X,G_dr,G_di,M,R,log2mag*log10(2.0),t1-t0,t2-t1,t2-t0,num);
    return 0;
}
