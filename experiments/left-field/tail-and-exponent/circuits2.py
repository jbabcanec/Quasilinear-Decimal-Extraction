"""Exhaustive search for identities sum_j c_j arg(z_j) = k pi/4 with s <= 4 terms,
z_j = 10^b_j - d_j smooth (from sunit_sieve), minimizing theta = sum alpha_j.
Canonical form: z1 has the smallest alpha. z2 covers the rarest prime of z1;
z3 (s=4 only) covers an open prime; the last member is found by exact-support lookup
(its support must lie inside the union and contain every prime still seen once).
usage: circuits2.py FILE THETA_MAX"""
import sys, collections, math, itertools
from fractions import Fraction
from sympy import Matrix
fn=sys.argv[1]; TH=float(sys.argv[2])
C=[]
for line in open(fn):
    t=line.split(); al=float(t[5])
    if al>TH: continue
    ph={}
    for f in t[6:]:
        p,e=f.split(':'); p=int(p); e=int(e)
        if p!=2: ph[p]=e
    if ph: C.append((al,int(t[0]),int(t[1]),int(t[2]),int(t[3]),ph))
while True:
    cnt=collections.Counter(p for r in C for p in r[5])
    C2=[r for r in C if all(cnt[p]>=2 for p in r[5])]
    if len(C2)==len(C): break
    C=C2
C.sort(key=lambda r:r[0])
print("pool %d candidates alpha<=%.3f"%(len(C),TH),flush=True)
byp=collections.defaultdict(list); bysupp=collections.defaultdict(list)
for i,r in enumerate(C):
    for p in r[5]: byp[p].append(i)
    bysupp[frozenset(r[5])].append(i)
res=[]; seen=set()
def report(S):
    S=tuple(sorted(S))
    if S in seen: return
    seen.add(S)
    primes=sorted(set(p for i in S for p in C[i][5]))
    M=Matrix([[C[i][5].get(p,0) for i in S] for p in primes]); ns=M.nullspace()
    if len(ns)!=1: return
    v=ns[0]; den=1
    for a in v: den=den*Fraction(a).denominator//math.gcd(den,Fraction(a).denominator)
    c=[int(a*den) for a in v]; g=0
    for a in c: g=math.gcd(g,a)
    c=[a//g for a in c]
    if any(a==0 for a in c): return
    k=sum(cj*math.atan2(C[i][4],C[i][3]) for cj,i in zip(c,S))/(math.pi/4)
    if abs(k-round(k))>1e-6 or round(k)==0: return
    th=sum(C[i][0] for i in S)
    res.append((th,S,c,round(k)))
    print("theta=%.4f s=%d k=%d  "%(th,len(S),round(k))+"  ".join("%+d*arg(%d*(%d+%di))[b=%d,a=%.3f]"%(cj,C[i][2],C[i][3],C[i][4],C[i][1],C[i][0]) for cj,i in zip(c,S)),flush=True)
def lastmember(S,theta,minidx):
    cnt=collections.Counter(p for i in S for p in C[i][5])
    U=list(cnt); O=frozenset(p for p in cnt if cnt[p]==1); rest=[p for p in U if p not in O]
    for r in range(len(rest)+1):
        for extra in itertools.combinations(rest,r):
            for j in bysupp.get(O|frozenset(extra),()):
                if j>minidx and j not in S and theta+C[j][0]<=TH: report(S+[j])
for i1 in range(len(C)):
    a1=C[i1][0]
    if 2*a1>TH: break
    p1=min(C[i1][5],key=lambda p:len(byp[p]))
    for i2 in byp[p1]:
        if i2<=i1 or a1+C[i2][0]>TH: continue
        S=[i1,i2]
        # s=2: z2 alone closes it?  (support equal)
        if set(C[i1][5])==set(C[i2][5]): report(S)
        # s=3
        if a1+C[i2][0]+a1<=TH: lastmember(S,a1+C[i2][0],i1)
        # s=4
        if a1+C[i2][0]+2*a1<=TH:
            cnt=collections.Counter(p for i in S for p in C[i][5]); O=[p for p in cnt if cnt[p]==1]
            if not O: continue
            q=min(O,key=lambda p:len(byp[p]))
            for i3 in byp[q]:
                if i3<=i1 or i3 in S or a1+C[i2][0]+C[i3][0]+a1>TH: continue
                lastmember(S+[i3],a1+C[i2][0]+C[i3][0],i1)
res.sort()
print("done; best:",res[0][0] if res else None,"count",len(res))
