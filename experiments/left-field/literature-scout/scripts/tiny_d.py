# Exhaustive 2-core test: can ANY pi-identity be built only from arguments z = 10^b - d,
# 1 <= b <= BMAX, d Gaussian with |d| <= DMAX, Im d != 0?  No factoring needed:
# a candidate survives only if every prime of its (primitive-part) norm divides another
# surviving candidate's norm.
import sys, math, gmpy2
from gmpy2 import mpz
BMAX = int(sys.argv[1]); DMAX = float(sys.argv[2])
small = [p for p in range(3, 100000) if gmpy2.is_prime(p)]
cands = []
R = int(DMAX)
for b in range(1, BMAX + 1):
    X = 10 ** b
    for a in range(-R, R + 1):
        for c in range(1, R + 1):
            if a * a + c * c > DMAX * DMAX: continue
            if math.hypot(a, c) >= X: continue
            x, y = X - a, c
            g = math.gcd(x, y); x //= g; y //= g
            N = mpz(x) ** 2 + mpz(y) ** 2
            while N % 2 == 0: N //= 2
            sp = set()
            for p in small:
                if p * p > N: break
                if N % p == 0:
                    sp.add(p)
                    while N % p == 0: N //= p
            if N > 1 and N < 10 ** 10 and gmpy2.is_prime(N): sp.add(int(N)); N = mpz(1)
            cands.append(dict(b=b, d=(a, c), sp=sp, R=N, alpha=math.log10(math.hypot(a, c)) / b))
print("initial candidates:", len(cands))
alive = list(range(len(cands)))
while True:
    cnt = {}
    for j in alive:
        for p in cands[j]['sp']: cnt[p] = cnt.get(p, 0) + 1
    new = []
    for j in alive:
        cj = cands[j]
        if any(cnt[p] < 2 for p in cj['sp']):
            # small prime p might still be shared with a big cofactor of another candidate
            ok = True
            for p in cj['sp']:
                if cnt[p] >= 2: continue
                if not any(k != j and cands[k]['R'] % p == 0 for k in alive): ok = False; break
            if not ok: continue
        r = mpz(cj['R'])
        if r > 1:
            for k in alive:
                if k == j: continue
                other = cands[k]['R'] * math.prod(cands[k]['sp']) if cands[k]['sp'] else cands[k]['R']
                g = gmpy2.gcd(r, other)
                while g > 1:
                    r //= g; g = gmpy2.gcd(r, g)
                if r == 1: break
            if r > 1: continue
        new.append(j)
    if len(new) == len(alive): break
    alive = new
print("survivors of 2-core:", len(alive))
for j in alive:
    c = cands[j]; print("  b=%d d=%d%+di alpha=%.4f smallprimes=%s cof=%s" % (c['b'], c['d'][0], c['d'][1], c['alpha'], sorted(c['sp']), c['R']))
