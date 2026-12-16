"""Small-prime contributions from a beta binomial row via base-p digits.

See beta_small_2026-12-14.md. Run this module to check the modular answers
against direct weighted binomial sums. No digits of pi are used here.
"""
from collections import Counter
from math import comb, gcd
from random import Random


ZERO, ONE = (0, 0), (1, 0)


def plus(x, y, m):
    return (x[0]+y[0]) % m, (x[1]+y[1]) % m


def scale(x, factor, m):
    return (x[0]*factor) % m, (x[1]*factor) % m


def times(x, y, m):
    a, b = x
    c, d = y
    return (a*c-b*d) % m, (a*d+b*c) % m


def power(z, k, m):
    result = ONE
    while k:
        if k & 1:
            result = times(result, z, m)
        z = times(z, z, m)
        k //= 2
    return result


def strip(k, p):
    e = 0
    while k % p == 0:
        k //= p
        e += 1
    return k, e


def unit_inverses(units, m):
    """Simultaneous inverses modulo m using one general inverse."""
    prefixes = [1]
    for x in units:
        prefixes.append(prefixes[-1]*x % m)
    reciprocal = pow(prefixes.pop(), -1, m)
    for j in range(len(units)-1, -1, -1):
        prefixes[j] = prefixes[j]*reciprocal % m
        reciprocal = reciprocal*units[j] % m
    return prefixes


def row(n, p, m):
    """Successive coefficients of (1-x)^n mod m=p^v, never invert p."""
    unit, valuation = 1, 0
    yield 1
    factors = [strip(i, p) for i in range(1, n+1)]
    inverses = unit_inverses([f for f, _ in factors], m)
    for i in range(1, n+1):
        top, a = factors[n-i]
        b = factors[i-1][1]
        unit = (-unit*top*inverses[i-1]) % m
        valuation += a-b
        yield unit*pow(p, valuation, m) % m


def kernel(n, B, p, v, m):
    """Build H and the next common n,B by expanding the truncated difference."""
    q, r = divmod(n, p)
    h = min(q, v-1)
    F = [0]*(p*h+r+1)
    for k in range(h+1):
        factor = sum((-1)**(j-k)*comb(q, j)*comb(j, k) for j in range(k, h+1))
        for i, value in enumerate(row(p*k+r, p, m)):
            for t in range(h-k+1):
                f = factor * (-1)**t * comb(h-k, t)
                F[i+p*t] = (F[i+p*t] + value*f) % m
    H = []
    Bp = power(B, p, m)
    x = ZERO
    for i in range(len(F)+p-1):
        x = times(x, B, m)
        if i < len(F):
            x = plus(x, (F[i], 0), m)
        if i >= p:
            x = plus(x, scale(Bp, -F[i-p], m), m)
        H.append(x)
    return H, q-h, Bp


def step(P, H, d, p, m):
    """Lambda_d(P H). The coefficient of x^i uses H[pi+d−j]."""
    out = [ZERO]*len(P)
    for j, x in enumerate(P):
        if x == ZERO:
            continue
        for k in range((d-j) % p, len(H), p):
            i = (j+k)//p
            out[i] = plus(out[i], times(x, H[k], m), m)
    return out


def axpy(dest, src, scalar, m):
    for k, x in enumerate(src):
        dest[k] = plus(dest[k], scale(x, scalar, m), m)


def aggregate(n, B, A, a, stop, p, v):
    """sum W_s / ((A-a*s)/p^v) mod p^v, 0<=s<=stop and v_p(A-a*s)=v."""
    m = p**v
    b = A*pow(a, -1, m) % m
    c = (A-a*b)//m
    assert A > a*stop
    P = [ONE]+[ZERO]*(2*v)
    borrow = 0
    for _ in range(v):
        H, n, B = kernel(n, B, p, v, m)
        b, d = divmod(b, p)
        stop, limit = divmod(stop, p)
        borrow = int(d+borrow > limit)
        P = step(P, H, d, p, m)

    def blank():
        return [[[ZERO]*(2*v+1) for _ in range(v)] for _ in range(2)]

    states = blank()
    H, n, B = kernel(n, B, p, v, m)
    stop, limit = divmod(stop, p)
    digits = [w for w in range(p) if (c-a*w) % p]
    inverses = unit_inverses([c-a*w for w in digits], m)
    for w, inv in zip(digits, inverses):
        out = states[int(w+borrow > limit)]
        factor = inv
        part = step(P, H, w, p, m)
        for i in range(v):
            axpy(out[i], part, factor, m)
            factor = factor*a*p*inv % m

    while stop:
        stop, limit = divmod(stop, p)
        H, n, B = kernel(n, B, p, v, m)
        result = blank()
        for borrow, coeffs in enumerate(states):
            for d in range(p):
                out = result[int(d+borrow > limit)]
                for i, poly in enumerate(coeffs):
                    part = step(poly, H, d, p, m)
                    for j in range(i+1):
                        f = comb(i, j)*d**(i-j)*p**j % m
                        axpy(out[j], part, f, m)
        states = result
    return states[0][0][0]


def residue(B, n, A, a, limit, p, E):
    """Return the Gaussian prime-fraction numerator modulo p**E.

    For W_s = [x^s](1-x)^n/(1-B*x), 0 <= s <= limit, a hit has
    A-a*s = p^v u with v>0 and p not dividing u. Its contribution
    is W_s p^(E-v) / u modulo p^E. Requires p prime, p not dividing a,
    and E at least floor(log_p A).
    """
    if n < 0 or a <= 0 or limit < 0 or A-a*limit < 1 or p < 2 or gcd(a, p) != 1:
        raise ValueError("expected a nonempty positive progression and a unit step")
    if E < 1 or p**(E+1) <= A:
        raise ValueError("insufficient prime-power precision")
    m = p**E
    result = ZERO
    for v in range(1, E+1):
        q = p**v
        if q > A:
            break
        b = A*pow(a, -1, q) % q
        # Skip empty valuation layers and a sole higher-order hit.
        if b > limit or (b+q > limit and (A-a*b) % (p*q) == 0):
            continue
        part = aggregate(n, B, A, a, limit, p, v)
        result = plus(result, scale(part, m//q, m), m)
    return result


def direct(n, B, A, a, stop, p, v):
    m = p**v
    z = answer = ZERO
    for s in range(stop+1):
        z = plus(times(z, B, m), ((-1)**s*comb(n, s), 0), m)
        u, e = strip(A-a*s, p)
        if e == v:
            answer = plus(answer, scale(z, pow(u, -1, m), m), m)
    return answer


def check():
    rng = Random(20261214)
    counts = Counter()
    for n in (0, 1, 12, 81, 103, 256, 733):
        for B, a, stop, offset in [
            ((-4, 0), 2, n+n//2, 1), ((2, 2), 1, max(0, n+2*n//3-1), 1),
            ((1, -3), 4, rng.randrange(3, 700), rng.randrange(1, 300)),
            ((0, 0), 1, rng.randrange(3, 300), rng.randrange(1, 70)),
        ]:
            A = offset+a*stop
            for p in (2, 3, 5, 7, 11, 17, 31):
                if gcd(p, a) > 1:
                    continue
                v, expected = 1, ZERO
                while p**v <= A:
                    got = aggregate(n, B, A, a, stop, p, v)
                    ref = direct(n, B, A, a, stop, p, v)
                    assert got == ref, (n, B, A, a, stop, p, v, got, ref)
                    counts["checks"] += 1
                    counts["nonzero"] += got != ZERO
                    counts["v>1"] += v > 1
                    counts["p=2"] += p == 2
                    counts["max_v"] = max(counts["max_v"], v)
                    expected = plus(scale(expected, p, p**v), ref, p**v)
                    v += 1
                for E in range(max(1, v-1), v+1):
                    got = residue(B, n, A, a, stop, p, E)
                    assert got == scale(expected, p**(E-v+1), p**E)
                    counts["residues"] += 1
    print("PASS", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable the checks")
    check()
