"""Does the real tail inherit prime grouping?  CRT-split every tail term
   t_m = A_m / (m 10^k),  A_m = -Im(d^m), k = b m - n > 0,
into a word part (residue mod m' = m without 2,5) and a 10-adic part (mod 2^(k+e) 5^(k+f)):
   frac(t_m) = frac(A_m u_m / m') + frac(A_m v_m / 2^(k+e) 5^(k+f)).
The word parts are head-like (one modexp, groupable by prime). The 10-adic parts all share
the prime pair (2,5); combined they are ONE residue modulo 10^K, K ~ b*J = alpha n/(1-alpha),
i.e. an exact 10-adic computation of Theta(n) digits with J = Theta(n/b) terms -- the same
size and the same leaf structure (one inverse of m per term) as the real tail.
Checks the identity exactly with rationals and reports K."""
import sys
from fractions import Fraction
def run(n,b,dr,di):
    m0=n//b
    # terms until |t_m| < 10^-40
    import math
    ad=math.hypot(dr,di); J=1
    while (m0+J)*math.log10(ad)+n-b*(m0+J) > -40: J+=1
    z=complex(dr,di)
    # exact Gaussian powers
    pr,pi=1,0
    for _ in range(m0): pr,pi=pr*dr-pi*di,pr*di+pi*dr
    exact=Fraction(0); W=Fraction(0); K2=K5=0; parts=[]
    for m in range(m0+1,m0+J+1):
        pr,pi=pr*dr-pi*di,pr*di+pi*dr
        A=-pi; k=b*m-n
        exact+=Fraction(A,m*10**k)
        mm=m; e=f=0
        while mm%2==0: mm//=2; e+=1
        while mm%5==0: mm//=5; f+=1
        M2=2**(k+e)*5**(k+f)
        u=pow(M2,-1,mm) if mm>1 else 0; v=pow(mm,-1,M2)
        W+=Fraction((A*u)%mm,mm) if mm>1 else 0
        parts.append(((A*v)%M2, k+e, k+f))
        K2=max(K2,k+e); K5=max(K5,k+f)
    # 10-adic part as ONE residue mod 2^K2 5^K5
    Mod=2**K2*5**K5
    R=sum(a*(2**(K2-e2))*(5**(K5-f5)) for a,e2,f5 in parts)%Mod
    V=Fraction(R,Mod)
    lhs=(exact.numerator % exact.denominator)/1 if False else exact - (exact.numerator//exact.denominator)
    rhs=(W+V)-((W+V).numerator//(W+V).denominator)
    alpha=math.log10(ad)/b
    print("n=%d b=%d d=%d%+di  m0=%d J=%d  frac(tail) == frac(word+10adic): %s   10-adic modulus 2^%d 5^%d = %.0f digits (alpha n/(1-alpha) = %.0f)"
          %(n,b,dr,di,m0,J,lhs==rhs,K2,K5,K5*0.69897+K2*0.30103,alpha*n/(1-alpha)))
for args in [(400,2,1,-1),(1000,2,1,-1),(1000,4,3,2),(3000,4,3,2)]: run(*args)
