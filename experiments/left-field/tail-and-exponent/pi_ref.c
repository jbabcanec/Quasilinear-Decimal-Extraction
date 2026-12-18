// Time FLINT's arb_const_pi at the precision of n decimal digits, one thread.
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <flint/flint.h>
#include <flint/arb.h>
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
int main(int argc,char**argv){
  long n=atol(argv[1]); flint_set_num_threads(1);
  slong prec=(slong)(n*3.3219280948873623)+64;
  arb_t p; arb_init(p);
  double t0=now(); arb_const_pi(p,prec); double t1=now();
  printf("arb_const_pi n=%ld digits prec=%ld bits: %.3f s\n",n,(long)prec,t1-t0);
  arb_clear(p); flint_cleanup(); return 0;}
