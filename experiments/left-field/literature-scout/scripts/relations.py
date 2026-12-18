# From a census file, build signed-exponent signatures over split primes, prune to the
# 2-core (every prime used by >= 2 candidates), dedupe equal arguments, then use PARI
# (matkerint + weighted LLL) to look for low-cost relations that isolate pi.
import sys, math, subprocess
from sympy import isprime
fn = sys.argv[1]; B = int(sys.argv[2]); amax = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
rows = []
for line in open(fn):
    if not line.startswith('alpha'): continue
    f = line.split()
    alpha = float(f[0].split('=')[1]); b = int(f[1].split('=')[1]) if f[1] != 'b=' else int(f[2])
    # robust parse
    import re
    m = re.match(r'alpha=([\d.]+) b=\s*(\d+) d=\s*(-?\d+)\s*([+-]\s*\d+)i', line)
    alpha, b, a, c = float(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4).replace(' ', ''))
    if alpha > amax: continue
    rows.append((alpha, b, a, c))
ps = [p for p in range(5, B + 1, 4) if isprime(p)]
rep = {}
for p in ps:
    for u in range(1, int(p ** 0.5) + 1):
        v2 = p - u * u; v = int(round(v2 ** 0.5))
        if v * v == v2 and u > v: rep[p] = (u, v); break
def sig(x, y):
    g = math.gcd(x, abs(y)); x //= g; y //= g
    N = x * x + y * y; s = {}
    while N % 2 == 0: N //= 2
    for p in ps:
        if N % p: continue
        e = 0
        while N % p == 0: N //= p; e += 1
        u, v = rep[p]
        sgn = 1 if ((x * u + y * v) % p == 0 and (y * u - x * v) % p == 0) else -1
        s[p] = sgn * e
    assert N == 1
    return s
cands = {}
for alpha, b, a, c in rows:
    x, y = 10 ** b - a, -c
    th = math.atan2(y, x)
    key = round(th, 15)
    s = sig(x, y)
    if key in cands and cands[key][0] <= alpha: continue
    cands[key] = (alpha, b, a, c, s, th)
C = list(cands.values())
# 2-core pruning
while True:
    cnt = {}
    for r in C:
        for p in r[4]: cnt[p] = cnt.get(p, 0) + 1
    keep = [r for r in C if all(cnt[p] >= 2 for p in r[4])]
    if len(keep) == len(C): break
    C = keep
P = sorted({p for r in C for p in r[4]})
print("candidates after 2-core:", len(C), " primes:", len(P))
if not C: sys.exit()
# write gp script
with open('rel.gp', 'w') as fh:
    fh.write('default(parisize, 400000000);\n')
    fh.write('M = %s;\n' % ('[' + ';'.join(','.join(str(r[4].get(p, 0)) for p in P) for r in C) + ']'))
    fh.write('al = %s;\n' % ('[' + ','.join('%.6f' % r[0] for r in C) + ']'))
    fh.write('K = matkerint(M~);\n')
    fh.write('print("kernel dim ", #K);\n')
    fh.write('W = matdiagonal(vector(#al, j, round(1000*(al[j]+0.02))));\n')
    fh.write('L = W*K; U = qflll(L); R = K*U;\n')
    fh.write('for(k=1,#R, v=R[,k]; s=0.; for(j=1,#v, if(v[j], s+=al[j])); n=sum(j=1,#v, v[j]!=0); print("REL ", s, " ", n, " ", v~));\n')
with open('cands.txt', 'w') as fh:
    for i, r in enumerate(C):
        fh.write("%d alpha=%.4f b=%d d=%d%+di theta=%.6e sig=%s\n" % (i + 1, r[0], r[1], r[2], r[3], r[5], r[4]))
