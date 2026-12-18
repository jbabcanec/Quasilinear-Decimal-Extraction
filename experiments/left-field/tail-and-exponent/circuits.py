"""Minimum-theta circuits among smooth z = 10^b - d (output of sunit_sieve).

A set {z_j} gives an identity sum_j c_j arg(z_j) = k pi/4 iff the vectors
phi(z_j) (signed split-prime exponents of the primitive parts) are linearly
dependent; the coefficients c_j are the kernel vector. The coreless cost of the
identity is theta = sum_j alpha_j (real-tail digits / n), alpha_j = log10|d_j|/b_j.
DFS over sets in which every prime occurs at least twice, pruned by theta.
usage: circuits.py FILE ALPHA_CUT THETA_MAX SMAX
"""
import sys, collections, math, itertools
from fractions import Fraction
from sympy import Matrix
fn=sys.argv[1]; cut=float(sys.argv[2]); TH=float(sys.argv[3]); SMAX=int(sys.argv[4])
rows=[]
for line in open(fn):
    t=line.split(); b,g,x,y=int(t[0]),int(t[1]),int(t[2]),int(t[3]); al=float(t[5])
    ph={}
    for f in t[6:]:
        p,e=f.split(':'); p=int(p); e=int(e)
        if p!=2: ph[p]=e
    if al<=cut and ph: rows.append((al,b,g,x,y,ph))
C=rows
while True:
    cnt=collections.Counter(p for r in C for p in r[5])
    C2=[r for r in C if all(cnt[p]>=2 for p in r[5])]
    if len(C2)==len(C): break
    C=C2
C.sort(key=lambda r:r[0])
amin=C[0][0] if C else 0
byp=collections.defaultdict(list)
for i,r in enumerate(C):
    for p in r[5]: byp[p].append(i)
print("pool: %d candidates (alpha<=%.3f), %d primes"%(len(C),cut,len(byp)),flush=True)
seen=set(); results=[]
best=[TH]
def check(S):
    primes=sorted(set(p for i in S for p in C[i][5]))
    M=Matrix([[C[i][5].get(p,0) for i in S] for p in primes])
    ns=M.nullspace()
    if len(ns)!=1: return None
    v=ns[0]; den=1
    for a in v: den=den*Fraction(a).denominator//math.gcd(den,Fraction(a).denominator)
    c=[int(a*den) for a in v]
    g=0
    for a in c: g=math.gcd(g,a)
    c=[a//g for a in c]
    if any(a==0 for a in c): return None
    ang=sum(cj*math.atan2(C[i][4],C[i][3]) for cj,i in zip(c,S))
    k=ang/(math.pi/4)
    return c,k
def dfs(S,theta,start=0):
    key=frozenset(S)
    if key in seen: return
    seen.add(key)
    cnt=collections.Counter(p for i in S for p in C[i][5])
    open_=[p for p in cnt if cnt[p]==1]
    if not open_:
        r=check(sorted(S))
        if r:
            c,k=r
            if abs(k-round(k))<1e-6 and round(k)!=0:
                results.append((theta,sorted(S),c,round(k)))
                if theta<best[0]: best[0]=theta
                print("theta=%.4f s=%d k=%d  "%(theta,len(S),round(k))+"  ".join("%+d*arg(%d*(%d+%di)) [b=%d a=%.3f]"%(cj,C[i][2],C[i][3],C[i][4],C[i][1],C[i][0]) for cj,i in zip(c,sorted(S))),flush=True)
        return
    if len(S)>=SMAX: return
    if theta+C[start][0]>TH: return
    # branch on the open prime with the fewest candidates
    p=min(open_,key=lambda q:len(byp[q]))
    need=max(1,math.ceil(len(open_)/max(1,max(len(C[i][5]) for i in byp[p]))))
    for j in byp[p]:
        if j in S or j<=start: continue
        if theta+C[j][0]>=best[0]*1.0+1e-12 and theta+C[j][0]>=TH: continue
        if theta+C[j][0]>TH: continue
        dfs(S|{j},theta+C[j][0],start)
for i in range(len(C)):
    if C[i][0]>=TH: break
    if 2*C[i][0]>TH: break
    dfs(frozenset([i]),C[i][0],i)
results.sort()
print("best theta found:", results[0][0] if results else None, " circuits:",len(results))
