"""Exact checks for the algebraic decimal ladder. Run at the repo root."""
from fractions import Fraction
import json, math
from pathlib import Path

def mul(a,b):
    x,y=a; u,v=b
    return x*u-y*v, x*v+y*u

def power(a,n):
    out=(1,0)
    while n:
        if n&1: out=mul(out,a)
        n//=2
        if n:a=mul(a,a)
    return out

def step(z,k,c):
    return mul(z,power((10**k,1 if c<0 else -1),abs(c)))

def greedy(K):
    z=(1,1);cs=[]
    for k in range(1,K+1):
        def angle(c):
            x,y=step(z,k,c)
            assert x>0
            return Fraction(abs(y),x)
        c=8 if k==1 else min(range(-6,7),key=angle)
        z=step(z,k,c);cs.append(c)
    return z,cs

def digits(a,d):
    v=[]
    for _ in range(d):
        t=(a+5)%10-5
        v.append(t);a=(a-t)//10
    assert a==0
    return v[::-1]

def polynomial(x,y,d,r):
    f=[(1,0)]+list(zip(digits(r*x-10**d,d),digits(r*y,d)))
    a=b=0
    for u,v in f:a=10*a+u;b=10*b+v
    assert (a,b)==(r*x,r*y)
    return f

def square_roots(f):
    """Graeffe iteration, sending every root z to z^2."""
    d=len(f)-1
    g=[]
    for k in range(d+1):
        a=b=0
        for j in range(max(0,2*k-d),k+1):
            x,y=mul(f[j],f[2*k-j])
            c=(-1 if j&1 else 1)*(1 if j==k else 2)
            a+=c*x;b+=c*y
        g.append((a,b))
    assert g[0]==(1,0)
    return g

def check_bound(f,p,q=1000):
    for e in range(13):
        n=2**e
        T=p**n//q**n
        lower=1
        for u,v in f[1:]:
            lower=T*lower-abs(u)-abs(v)
        if lower>0:return e
        f=square_roots(f)
    raise ArithmeticError('unproved radius')

def check_window(f,cs,p,position,G=96):
    n=position-1;unit=1<<G;d=len(f)-1
    degree=d+sum(k*abs(c) for k,c in enumerate(cs,1))
    def enough(h):
        return 8*degree*unit*10**n*p**(h+1)<10000**(h+1)
    lo=0;hi=2*n+G+20
    assert 1000<p<2000 and enough(hi)
    while hi-lo>1:
        mid=(hi+lo)//2
        if enough(mid): hi=mid
        else: lo=mid
    mmax=hi
    sums=[(0,0)]
    J=next(j for j in range(1,d+1) if f[j]!=(0,0))
    denom=1
    B=0
    for m in range(1,mmax+1):
        a=b=0
        for j in range(1,min(m-1,d)+1):
            u,v=mul(f[j],sums[m-j])
            a-=u;b-=v
        if m<=d:
            a-=m*f[m][0];b-=m*f[m][1]
        sums.append((a,b))
        if m%J==0:denom=math.lcm(denom,m//J)
        assert not ((a*denom)%m or (b*denom)%m)
        for k,c in enumerate(cs,1):
            if c and m%k==0:
                b+=k*c*(0,-1,0,1)[m//k%4]
        D=m*10**max(0,m-n)
        residue=(-4*b*pow(10,max(0,n-m),D))%D
        B+=unit*residue//D
    t,u=divmod(B%unit*10**12,unit)
    assert min(u,unit-u)>(mmax+1)*10**12
    return str(t).zfill(12)

# K, d, r, strict upper bound in thousandths.
CANDIDATES=[
    (1,11,679,1620),
    (1,12,6797,1600),
    (2,14,6797,1574),
    (3,22,679481,1449),
    (4,24,67948106,1436),
    (5,49,67948106,1339),
    (6,57,6794810652,1305),
    (7,85,6794810652,1256),
    (10,156,67948106528155,1212),
]
def main():
    ref=Path(__file__).resolve().parents[1]/'validation'/'atom_extract_2026-12-14.json'
    cases=json.loads(ref.read_text())['cases']
    for K,d,r,p in CANDIDATES:
        (x,y),cs=greedy(K)
        f=polynomial(x,y,d,r)
        e=check_bound(f,p)
        count=0
        for a in cases:
            if a['position']<=504:
                assert check_window(f,cs,p,a['position'])==a['digits']
                count+=1
        print(K,cs,d,r,p,'Graeffe rounds',e,'windows',count,flush=True)
if __name__=='__main__':main()

