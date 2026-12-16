"""Independent integer check of the paired quotient and one 12-digit window."""
import json
from math import isqrt
from pathlib import Path
from struct import iter_unpack

A, B, C, D = 13591409, 545140134, 426880, 10005
J = 640320**3 // 24


def split(lo, hi):
    """Raw (p, q, T) on (lo, hi], without the constant or any cancellation."""
    if hi == lo + 1:
        i = hi
        p = (6*i - 5) * (2*i - 1) * (6*i - 1)
        return p, J * i**3, (-1)**i * (A + B*i) * p
    mid = (lo + hi) // 2
    p, q, t = split(lo, mid)
    r, s, u = split(mid, hi)
    return p*r, q*s, t*s + p*u


def exact(a, b):
    q, r = divmod(a, b)
    if r:
        raise ArithmeticError("nonintegral cancellation")
    return q


def Q(j):
    i, s3 = j, 0
    while i:
        i, digit = divmod(i, 3)
        s3 += digit
    return exact(D**(3*j), 3**s3) << (18*j - 3*bin(j).count("1"))


def limbs(x):
    raw = x.to_bytes(8*((x.bit_length() + 63)//64), "little")
    return [word for word, in iter_unpack("<Q", raw)]


def main():
    N, G = 232000, 96
    archive = Path(__file__).parent / "cases.json"
    expected = next(d for i, g, d in json.loads(archive.read_text(encoding="utf-8"))
                    if (i, g) == (N, G))
    n = N - 1
    h = (3321929*n + 999999) // 1000000
    P = 128*((h + 2*G + 16 + 127)//128) - G
    if (P + 64 + 46)//47 <= 16384:
        raise ValueError("expected a paired case")
    K = 128*((100*(P + 256) + 4711*128 - 1)//(4711*128))
    ell = K // 2
    pL, qL, tL = split(0, ell)
    _, qR, tR = split(ell, K)
    q, full_q = Q(ell), Q(K)
    f = exact(full_q, q*q)
    # S_ell = A + tL/qL and delta = pL*tR/(qL*qR).
    T = A*q + exact(tL, exact(qL, q))
    H = exact(pL*tR, exact(qL*qR, full_q))

    b, m, U = T.bit_length(), (P + 1)//2 + 24, C*q
    d = b - m - 8
    r = ((1 << (b + m)) + T//2) // T
    x0 = (U*r) >> b
    u = ((U << m) - x0*T) >> d
    v = (C*H) // (f << (2*d))
    w_prime = (v*r) >> (m + 8)
    shift = 3*m + 8 - P
    x = (x0 << (P - m)) + (((u - w_prime)*r + (1 << (shift - 1))) >> shift)
    # Only the independent error check merges the halves.
    full_t = T*q*f + H
    if abs(x*full_t - ((C*full_q) << P)) > full_t:
        raise ArithmeticError("quotient error exceeds one")
    y = (isqrt((D * 10**(2*n)) << (2*G + 2)) + 1) // 2

    X, Y = limbs(x), limbs(y)
    a = max(0, (P - 64 - min(len(X), len(Y)).bit_length())//64)
    e = min(len(X) + len(Y) - 1, (P + G + 63)//64)
    band = 0
    for k in range(e - 1, a - 1, -1):
        indices = range(max(0, k + 1 - len(Y)), min(k + 1, len(X)))
        band = (band << 64) + sum(X[i]*Y[k-i] for i in indices)
    z = (band >> (P - 64*a)) % (1 << G)
    digits, rem = divmod(z * 10**12, 1 << G)
    if min(rem, (1 << G) - rem) <= 4 * 10**12 or f"{digits:012d}" != expected:
        raise ArithmeticError("uncertified or incorrect window")
    print(f"PASS N={N} G={G} P={P} K={K} b={b} m={m} d={d}")
    print(f"diagonals=[{a},{e}) z={z} rem={rem} digits={digits:012d}")


if __name__ == "__main__":
    main()
