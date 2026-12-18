# Stormer-type census: Gaussian integers z = 10^b - d (d = a + c i, c != 0) whose
# primitive part has B-smooth norm. Only primes p = 1 mod 4 matter for arguments.
import math, sys, gmpy2
from gmpy2 import mpz
B = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
bmax = int(sys.argv[2]) if len(sys.argv) > 2 else 14
Dcap = int(sys.argv[3]) if len(sys.argv) > 3 else 120
primes = [p for p in range(5, B + 1, 4) if gmpy2.is_prime(p)]
Q = mpz(2)
for p in primes: Q *= p
def smooth(N):
    N = mpz(N)
    while N > 1:
        g = gmpy2.gcd(Q % N, N)
        if g == 1: return False
        while N % g == 0: N //= g
    return True
out = []
for b in range(1, bmax + 1):
    X = 10 ** b
    D = min(int(10 ** (b / 2)), Dcap)   # alpha <= 1/2
    for a in range(-D, D + 1):
        for c in range(1, D + 1):        # c>0 suffices: conj gives negated arg
            if a * a + c * c > D * D: continue
            x, y = X - a, -c
            g = math.gcd(x, abs(y))
            N = (x // g) ** 2 + (y // g) ** 2
            if smooth(N):
                alpha = math.log10(math.hypot(a, c)) / b
                out.append((alpha, b, a, c, g, int(N)))
out.sort()
print("B =", B, " bmax =", bmax, " Dcap =", Dcap, " hits =", len(out))
for r in out:
    print("alpha=%.4f b=%2d d=%4d%+4di g=%d N=%d" % r)
