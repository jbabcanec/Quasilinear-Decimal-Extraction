"""Direct certified decimal extraction using the beta identity and prime projections.

Large primes share an accumulating remainder tree for the binomial prefixes.
Small prime powers use the section algorithm in beta_small. No pi prefix is
needed. This is a research implementation, not the timed C++ engine.
"""
import argparse
from collections import Counter
from fractions import Fraction
import json
from math import isqrt
import sys
from time import perf_counter

try:
    from gmpy2 import mpz
except ImportError:
    mpz = int

from atom_extract import primes_to
import beta_reference as ref
from beta_small import residue


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def times(a, b):
    return a[0]*b, a[1]*b


def mod(a, p):
    return int(a[0] % p), int(a[1] % p)


def power(a, n, p):
    if n < 0:
        raise ValueError("negative exponent")
    if a[1] == 0:
        return pow(a[0], n, p), 0
    z = (1, 0)
    while n:
        if n & 1:
            z = mod(mul(z, a), p)
        a = mod(mul(a, a), p)
        n >>= 1
    return z


def low_prefixes(n, B, requests):
    """Yield (p, W_b mod p) for (b,p) requests with b<p and b<n mod p.

    Product tree on short intervals. For each interval (l,r] the transfer
    maps (C_l,W_l) to (C_r,W_r) with C_j=(-1)^j binom(n,j).
    We keep a common denominator and invert only after reaching a prime.
    """
    if not requests:
        return
    queries = sorted(requests)
    end = queries[-1][0]
    # To apply a left interval to a right request at b, all the factors in
    # its denominator are <= b < p. No loss of p-adic precision occurs.
    def build(lo, hi, start):
        if hi-lo <= 24:
            x = d = 1
            y = (0, 0)
            for j in range(lo+1, hi+1):
                x *= j-1-n
                d *= j
                t = times(mul(B, y), j)
                y = (x+t[0], t[1])
            z = times(ref.gpow(B, hi-lo), d)
            P = mpz(1)
            i = start
            while i < len(queries) and queries[i][0] <= hi:
                P *= queries[i][1]
                i += 1
            return (mpz(x), (mpz(y[0]),mpz(y[1])), (mpz(z[0]),mpz(z[1])),
                    mpz(d), P, start, i, lo), i
        mid = (lo+hi)//2
        l, i = build(lo, mid, start)
        r, i = build(mid, hi, i)
        return (l[0]*r[0], add(times(r[1], l[0]), mul(r[2], l[1])),
                mul(r[2],l[2]), l[3]*r[3], l[4]*r[4], l, r, None), i

    def visit(t, x, y, d):
        P, l, r, lo = t[4:]
        if P == 1:
            return
        x, y, d = x % P, (y[0] % P, y[1] % P), d % P
        if lo is not None:
            j = lo
            for i in range(l, r):
                b, p = queries[i]
                while j < b:
                    j += 1
                    x *= j-1-n
                    d *= j
                    u = times(mul(B,y), j)
                    y = (u[0]+x, u[1])
                yield p, mod(times(mod(y,p), pow(int(d % p), -1, p)), p)
            return
        yield from visit(l, x, y, d)
        if r[4] != 1:
            yield from visit(r, l[0]*x, add(times(l[1],x), mul(l[2],y)), l[3]*d)

    tree, i = build(0, end, 0)
    if i != len(queries):
        raise ArithmeticError("lost low rows")
    yield from visit(tree, mpz(1), (mpz(1),mpz(0)), mpz(1))


def high_transfer(q, c, a, F):
    """Two exact shared rational weights (L/D,R/D) for a Frobenius class.

    x_0=1, J_0=0, x_h=(-1)^h binom(q,h), J_{h+1}=x_h+F J_h.
    Sum (x_h,J_h)/(c-a*h). Each binary-split segment maps incoming x,J
    to ((u*x, v*x+w*J), (l*x, r*x+t*J)) / D, with the second pair its
    two partial sums. Exact factors in D are all below p.
    """
    def build(i, j):
        if i+1 == j:
            d, step = c-a*i, i+1
            D = d*step
            return ((i-q)*d, (D,0), times(F,D), step, (0,0), (step,0), D)
        h = (i+j)//2
        u,v,w,l,r,t,d = build(i,h)
        U,V,W,L,R,T,D = build(h,j)
        return (U*u, add(times(V,u),mul(W,v)), mul(W,w),
                D*l+L*u, add(times(r,D),add(times(R,u),mul(T,v))),
                add(times(t,D),mul(T,w)), D*d)
    _,_,_,l,r,_,d = build(0, (c-1)//a+1)
    return mpz(l), (mpz(r[0]),mpz(r[1])), mpz(d)


def large_rows(n, A, a, B, primes, cut, stats):
    """Return one combined Gaussian residue for each p>cut with p<=A."""
    requests = []
    for p in primes:
        if p <= cut:
            continue
        if p > A:
            break
        b = A % p if a == 1 else (A + (A & 1)*p)//2 % p
        if b < n % p:
            requests.append((b,p))
    stats["low_queries"] += len(requests)
    stats["low_steps"] += max((b for b,_ in requests), default=0)
    t0 = perf_counter()
    values = dict(low_prefixes(n,B,requests))
    stats["low_seconds"] += perf_counter()-t0
    weights = {}
    for p in primes:
        if p <= cut:
            continue
        if p > A:
            break
        q,r = divmod(n,p)
        b = A % p if a == 1 else (A + (A & 1)*p)//2 % p
        c = (A-a*b)//p
        F = B if p % 4 == 1 else (B[0], -B[1])
        key = q,c,F
        if key not in weights:
            weights[key] = high_transfer(q,c,a,F)
            stats["high_rows"] += 1
            stats["high_steps"] += (c-1)//a+1
        l,R,d = weights[key]
        i = pow(int(d % p), -1, p)
        u, v = int(l % p)*i % p, mod(times(mod(R,p), i),p)
        if b >= r:
            stats["low_closed"] += 1
            w = mod(mul(power(B,b-r,p),power((B[0]-1,B[1]),r,p)),p)
            z = mul(F,w)
        else:
            w = values[p]
            z = mul(power(B,b+p-r,p),power((B[0]-1,B[1]),r,p)) if v != (0,0) else (0,0)
        stats["large_hits"] += (c-1)//a+1
        yield p, mod(add(times(w,u),mul(z,v)),p)


def scale_mod(n, a, m):
    if a == 2:
        return 2*(-1)**(n//2)*2**(n%2), 0
    q,r = divmod(n,3)
    unit = ((1,0),(0,-1),(-1,0),(0,1))[q%4]
    return mod(mul(power((-1,2),n,m),mul(unit,((1,0),(2,0),(1,-1))[r])),m)


def project(n, guard, stats):
    U = 2*(n+n//2)+1
    cut = isqrt(U)
    primes = [2]+primes_to(U)
    total = 0
    for a,m,B in ((2,n//2,(-4,0)),(1,2*n//3,(2,2))):
        A = a*(m+n)+int(a == 2)
        limit = (A-1)//a
        stats["original_terms"] += limit+1
        def put(w, modulus):
            nonlocal total
            x,y = mul(scale_mod(n,a,modulus),w)
            num = (-1)**n * (x if a == 2 else -4*y)
            total += ((num % modulus) << guard)//modulus
            stats["floors"] += 1
        t0 = perf_counter()
        for p in primes:
            if p > cut:
                break
            if a % p == 0:
                continue
            E, M = 1,p
            while M*p <= U:
                M *= p
                E += 1
            put(residue(B,n,A,a,limit,p,E),M)
            stats["small_rows"] += 1
        stats["small_seconds"] += perf_counter()-t0
        for p,w in large_rows(n,A,a,B,primes,cut,stats):
            put(w,p)
    return total


def extract(position, guard=96):
    if position < 1 or guard < 1:
        raise ValueError("invalid position or guard")
    n = position-1
    if n < ref.MIN_SHIFT:
        # Padding introduces large powers of 2 and 5 in every denominator.
        # Keep the small exact reference as an explicit base case.
        return ref.extract(position,guard)
    stats = Counter(position=position, guard=guard)
    total = project(n, guard, stats)
    # Peak bounds in blocks of three (Gaussian) and two (real).
    # 42*(2/5)^floor(n/3) dominates the sum. Stop once rounded to one ulp.
    tail = 42 * Fraction(2,5)**min(n//3,guard+6)
    digits = ref.certify(total, stats["floors"], tail, guard)
    stats.update(certified=True, tail_units=(tail*(1 << guard)).__ceil__())
    return digits, dict(stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("position", type=int)
    parser.add_argument("--guard", type=int, default=96)
    args = parser.parse_args()
    digits, info = extract(args.position,args.guard)
    print(digits)
    print(json.dumps(info),file=sys.stderr)

