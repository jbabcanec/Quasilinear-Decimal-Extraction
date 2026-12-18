"""s=2 identities: c1 arg z1 + c2 arg z2 = k pi/4 iff phi(z1), phi(z2) are proportional."""
import sys, math, collections
from math import gcd
fn=sys.argv[1]; TH=float(sys.argv[2])
groups=collections.defaultdict(list)
for line in open(fn):
    t=line.split(); al=float(t[5])
    if al>TH: continue
    ph={}
    for f in t[6:]:
        p,e=f.split(':'); p=int(p); e=int(e)
        if p!=2: ph[p]=e
    if not ph: continue
    ps=sorted(ph); g=0
    for p in ps: g=gcd(g,abs(ph[p]))
    v=tuple(ph[p]//g for p in ps)
    if v[0]<0: v=tuple(-x for x in v); g=-g
    groups[(tuple(ps),v)].append((al,int(t[0]),int(t[1]),int(t[2]),int(t[3]),g))
best=[]
for key,L in groups.items():
    if len(L)<2: continue
    L.sort()
    for i in range(len(L)):
        for j in range(i+1,len(L)):
            a,b=L[i],L[j]
            if a[0]+b[0]>TH: break
            # g_a*v and g_b*v: relation g_b*phi(a) - g_a*phi(b) = 0
            c1,c2=b[5],-a[5]; h=gcd(c1,c2); c1//=h; c2//=h
            k=(c1*math.atan2(a[4],a[3])+c2*math.atan2(b[4],b[3]))/(math.pi/4)
            if abs(k-round(k))<1e-6 and round(k)!=0:
                best.append((a[0]+b[0],c1,a,c2,b,round(k)))
best.sort()
for r in best[:15]: print("theta=%.4f k=%d  %+d*arg(%d*(%d+%di))[b=%d,a=%.3f]  %+d*arg(%d*(%d+%di))[b=%d,a=%.3f]"%(r[0],r[5],r[1],r[2][2],r[2][3],r[2][4],r[2][1],r[2][0],r[3],r[4][2],r[4][3],r[4][4],r[4][1],r[4][0]))
print("pairs with theta<=%.2f: %d"%(TH,len(best)))
