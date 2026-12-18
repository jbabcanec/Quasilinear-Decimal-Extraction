#!/usr/bin/env python3
"""Size of the tail binary-splitting operands with and without full gcd reduction (5-series plain and
Pfaff forms, one 41 sub-series), n = 1e5 and 1e6.  Output recorded in REPORT.md."""
import gmpy2, math, sys, time
from gmpy2 import mpz
sys.setrecursionlimit(100000)
def bs_plain(p, q, A, r, l, rr):
    if rr - l == 1: return mpz(A + r*l), mpz(1)
    m = (l + rr)//2
    B1, N1 = bs_plain(p, q, A, r, l, m); B2, N2 = bs_plain(p, q, A, r, m, rr)
    return B1*B2, N1*B2*mpz(q)**(rr-m) + mpz(p)**(m-l)*B1*N2
def bs_pqt(r, pw, qw, A, l, rr):
    if rr - l == 1:
        P = mpz((l+1)*r*pw); Q = mpz(qw)*(A + r*(l+1)); return P, Q, P
    m = (l+rr)//2
    P1,Q1,T1 = bs_pqt(r,pw,qw,A,l,m); P2,Q2,T2 = bs_pqt(r,pw,qw,A,m,rr)
    return P1*P2, Q1*Q2, T1*Q2 + P1*T2
for n in (10**5, 10**6):
    # 5-series tail: A = n+1 (rho=2 case ~), r=2, z=-1/25, V = n*log2(10)*0.301/log2(25) ...
    P = n * 1.0
    V = int(P / math.log2(25)) + 30
    A = n + 1
    t=time.time(); Bm, N = bs_plain(-1, 25, A, 2, 0, V)
    D = Bm * mpz(25)**(V-1); g = gmpy2.gcd(N, D)
    print(f"n={n} 5-series plain: V={V} top(N+Bm)={(N.bit_length()+Bm.bit_length())/n:.2f}n  reduced num+den={(N.bit_length()+D.bit_length()-2*g.bit_length())/n:.2f}n  (den reduced {(D.bit_length()-g.bit_length())/n:.2f}n)  {time.time()-t:.1f}s", flush=True)
    # pfaff
    lo = 1
    def l2t(K, beta=A/2, l2w=-math.log2(26)): return (math.lgamma(K+1)-math.lgamma(beta+1+K)+math.lgamma(beta+1))/math.log(2)+K*l2w
    K = 1
    while l2t(K) > -P: K += max(1, K//8)
    t=time.time(); Pp, Q, T = bs_pqt(2, 1, 26, A, 0, K)
    g = gmpy2.gcd(T, Q)
    print(f"n={n} 5-series pfaff: K={K} top(P+Q+T)={(Pp.bit_length()+Q.bit_length()+T.bit_length())/n:.2f}n  reduced T/Q num+den={(T.bit_length()+Q.bit_length()-2*g.bit_length())/n:.2f}n  {time.time()-t:.1f}s", flush=True)
    # 41 sub-series: A = 0.4n, r = 4, z = -1/640000, P = 1.393 n
    P = 1.393*n; V = int(P/math.log2(640000)) + 10; A = int(0.4*n)+1
    t=time.time(); Bm, N = bs_plain(-1, 640000, A, 4, 0, V)
    D = Bm * mpz(640000)**(V-1); g = gmpy2.gcd(N, D)
    print(f"n={n} 41 sub-series plain: V={V} top(N+Bm)={(N.bit_length()+Bm.bit_length())/n:.2f}n  reduced num+den={(N.bit_length()+D.bit_length()-2*g.bit_length())/n:.2f}n  {time.time()-t:.1f}s", flush=True)
