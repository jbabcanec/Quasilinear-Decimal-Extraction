"""Arithmetic in O_K for K = Q(sqrt(-D)), class number one.

Elements are pairs (x, y) meaning x + y*w with
    w = sqrt(-D)            for D in {1, 2}        (w^2 = -D)
    w = (1 + sqrt(-D)) / 2  for D = 3 mod 4        (w^2 = w - (1+D)/4)
so w^2 = t*w - n0 with (t, n0) = (0, D) or (1, (1+D)/4).

Im(x + y w) = y * s where s = sqrt(D) or sqrt(D)/2.  This irrational factor
is the obstruction discussed in REPORT.md: for D != 1 every argument series
is sqrt(D) times a rational series.
"""
import math
from functools import lru_cache

import mpmath
from sympy import primerange, sqrt_mod

FIELDS = [1, 2, 3, 7, 11, 19, 43, 67, 163]


class Field:
    def __init__(self, D):
        self.D = D
        if D in (1, 2):
            self.t, self.n0 = 0, D
        else:
            assert D % 4 == 3
            self.t, self.n0 = 1, (1 + D) // 4
        self.disc = self.t * self.t - 4 * self.n0          # = -D or -4D
        self.w = len([u for u in self.units()])
        # angle quantum: units and the ramified generator(s)
        #   Q(i): (1+i) has angle pi/4;  Q(sqrt-3): units pi/3, sqrt(-3) pi/2 -> pi/6;
        #   others: units pi, sqrt(-D) pi/2 -> pi/2
        self.quantum_den = {1: 4, 3: 6}.get(D, 2)          # quantum = pi/quantum_den
        self._gens = {}

    # ------------------------------------------------------------ arithmetic
    def mul(self, a, b):
        x1, y1 = a
        x2, y2 = b
        return (x1 * x2 - self.n0 * y1 * y2, x1 * y2 + x2 * y1 + self.t * y1 * y2)

    def conj(self, a):
        x, y = a
        return (x + self.t * y, -y)

    def norm(self, a):
        x, y = a
        return x * x + self.t * x * y + self.n0 * y * y

    def pow(self, a, e):
        r = (1, 0)
        b = a
        while e:
            if e & 1:
                r = self.mul(r, b)
            e >>= 1
            if e:
                b = self.mul(b, b)
        return r

    def mulmod(self, a, b, m):
        x1, y1 = a
        x2, y2 = b
        return ((x1 * x2 - self.n0 * y1 * y2) % m, (x1 * y2 + x2 * y1 + self.t * y1 * y2) % m)

    def powmod(self, a, e, m):
        r = (1 % m, 0)
        b = (a[0] % m, a[1] % m)
        while e:
            if e & 1:
                r = self.mulmod(r, b, m)
            e >>= 1
            if e:
                b = self.mulmod(b, b, m)
        return r

    def divexact(self, a, b):
        """a / b, assuming b | a in O_K."""
        num = self.mul(a, self.conj(b))
        n = self.norm(b)
        assert num[0] % n == 0 and num[1] % n == 0, (a, b)
        return (num[0] // n, num[1] // n)

    def divides(self, b, a):
        num = self.mul(a, self.conj(b))
        n = self.norm(b)
        return num[0] % n == 0 and num[1] % n == 0

    def units(self):
        if self.D == 1:
            return [(1, 0), (0, 1), (-1, 0), (0, -1)]
        if self.D == 3:
            # w = (1+sqrt-3)/2 is a primitive 6th root of unity
            out, u = [], (1, 0)
            for _ in range(6):
                out.append(u)
                u = self.mul(u, (0, 1))
            return out
        return [(1, 0), (-1, 0)]

    def imag_scale(self):
        """Im(x + y w) = y * imag_scale()."""
        return mpmath.sqrt(-self.disc) / 2

    def to_complex(self, a):
        x, y = a
        wr = mpmath.mpf(self.t) / 2
        wi = self.imag_scale()
        return mpmath.mpc(x + y * wr, y * wi)

    def arg(self, a):
        return mpmath.arg(self.to_complex(a))

    # ------------------------------------------------------------ primes
    def kind(self, p):
        """'split', 'ramified' or 'inert'."""
        dd = self.disc % p if p != 2 else None
        if p == 2:
            # roots of x^2 - t x + n0 mod 2
            roots = [s for s in range(2) if (s * s - self.t * s + self.n0) % 2 == 0]
        else:
            roots = [s for s in self.roots_mod(p)]
        if len(roots) == 2:
            return "split"
        if len(roots) == 1:
            return "ramified"
        return "inert"

    def roots_mod(self, p):
        """roots s of s^2 - t s + n0 = 0 mod p (sorted, distinct)."""
        if p == 2:
            return sorted(s for s in range(2) if (s * s - self.t * s + self.n0) % 2 == 0)
        # s = (t +- sqrt(disc)) / 2
        r = sqrt_mod(self.disc % p, p, all_roots=True)
        if not r:
            return []
        inv2 = pow(2, -1, p)
        return sorted({((self.t + q) * inv2) % p for q in r})

    def roots_mod_pe(self, p, e, s):
        """Hensel lift of a simple root s mod p to mod p^e."""
        q = p
        f = lambda u: u * u - self.t * u + self.n0
        fp = lambda u: 2 * u - self.t
        for _ in range(1, e):
            q *= p
            s = (s - f(s) * pow(fp(s), -1, q)) % q
        assert f(s) % q == 0
        return s

    def generator(self, p, s):
        """A generator pi = u + v w of the prime ideal (p, w - s), N(pi) = p
        (or N(pi) = p^2 ... never: class number one and degree-1 ideal)."""
        key = (p, s)
        if key in self._gens:
            return self._gens[key]
        # u + v s = 0 mod p and u^2 + t u v + n0 v^2 = p
        vmax = int(math.isqrt(4 * p // (4 * self.n0 - self.t * self.t))) + 2
        for v in range(0, vmax + 1):
            for sgn in (1, -1):
                vv = sgn * v
                # u^2 + t vv u + (n0 vv^2 - p) = 0
                disc = (self.t * vv) ** 2 - 4 * (self.n0 * vv * vv - p)
                if disc < 0:
                    continue
                r = math.isqrt(disc)
                if r * r != disc:
                    continue
                for u2 in ((-self.t * vv + r), (-self.t * vv - r)):
                    if u2 % 2:
                        continue
                    u = u2 // 2
                    if (u + vv * s) % p == 0:
                        self._gens[key] = (u, vv)
                        return (u, vv)
        raise ValueError((self.D, p, s))

    def valuation(self, z, pi):
        v = 0
        while self.divides(pi, z):
            z = self.divexact(z, pi)
            v += 1
        return v, z


@lru_cache(maxsize=None)
def get_field(D):
    return Field(D)


def prime_table(F, P):
    """List of (p, kind, roots) for p <= P."""
    out = []
    for p in primerange(2, P + 1):
        roots = F.roots_mod(p)
        if len(roots) == 2:
            out.append((p, "split", roots))
        elif len(roots) == 1:
            out.append((p, "ramified", roots))
        else:
            out.append((p, "inert", []))
    return out
