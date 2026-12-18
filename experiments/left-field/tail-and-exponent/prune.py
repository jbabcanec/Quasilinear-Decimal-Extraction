import sys, collections
fn=sys.argv[1]; cuts=[float(x) for x in sys.argv[2:]]
rows=[]
for line in open(fn):
    t=line.split(); b,g,x,y=int(t[0]),int(t[1]),int(t[2]),int(t[3]); ad=float(t[4]); al=float(t[5])
    ph={}
    for f in t[6:]:
        p,e=f.split(':'); p=int(p); e=int(e)
        if p!=2: ph[p]=e
    rows.append((al,b,g,x,y,ph))
for cut in cuts:
    C=[r for r in rows if r[0]<=cut and r[5]]
    while True:
        cnt=collections.Counter(p for r in C for p in r[5])
        C2=[r for r in C if all(cnt[p]>=2 for p in r[5])]
        if len(C2)==len(C): break
        C=C2
    primes=set(p for r in C for p in r[5])
    print("alpha<=%.3f: %d candidates after pruning, %d primes"%(cut,len(C),len(primes)))
