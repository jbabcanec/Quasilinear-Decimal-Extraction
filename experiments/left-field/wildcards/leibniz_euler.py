#!/usr/bin/env python3
"""Leibniz-Euler extraction: the Borwein 'wrong digits' phenomenon run backwards.

For K even,  pi = 4 S_K + 2 * sum_{j>=0} E_{2j} / (2K)^(2j+1)        (asymptotic, Watson's lemma)
with S_K = sum_{k<K} (-1)^k/(2k+1) and Euler numbers E_0=1, E_2=-1, E_4=5, ...
Choose 2K = 10^c.  Then for x = 10^n pi (n = N-1):
  * head   : frac(10^n 4 S_K) = sum_k (-1)^k (4*10^n mod (2k+1))/(2k+1)  -- one modexp per term (BBP-like)
  * free   : terms with c(2j+1) <= n are integers -> vanish mod 1 (no work)
  * boundary: terms with c(2j+1) > n need 2E_{2j} mod 10^(c(2j+1)-n), i.e. the LOW digits of Euler numbers
  * small  : once |2E_{2j}| < 10^(c(2j+1)-n) only leading digits matter.
No pi, no prefix: Euler numbers come from the integer Seidel/boustrophedon recurrence.
The obstruction: the boundary needs Euler numbers with ~ n/(gamma-1) digits when K = n^gamma.
"""
import sys, time, math
import numpy as np
import gmpy2
from gmpy2 import mpz

REF = "/tmp/claude-0/s/048151319241/scratchpad/pi_2M.txt"


def head_fraction(n, K):
    """Return (F96, err) with frac(4*10^n*S_K) ~= F96/2^96 mod 1, |error| <= K*2^-96 (exact otherwise)."""
    m = (2 * np.arange(K, dtype=np.uint64) + 1)  # moduli 2k+1 < 2^32
    # vectorised modexp 10^n mod m
    r = np.ones(K, dtype=np.uint64) % m
    base = np.full(K, 10, dtype=np.uint64) % m
    e = n
    while e:
        if e & 1:
            r = (r * base) % m
        base = (base * base) % m
        e >>= 1
    r = (r * np.uint64(4)) % m
    sign = np.where(np.arange(K) % 2 == 0, 1, -1).astype(np.int64)
    S = []
    rem = r
    for _ in range(3):  # three 32-bit digits of r/m
        num = rem << np.uint64(32)
        q = num // m
        rem = num - q * m
        S.append(int(np.sum(q.astype(np.int64) * sign)))
    F = (S[0] << 64) + (S[1] << 32) + S[2]
    return F % (1 << 96), K  # error <= K ulps of 2^-96 (truncation of each of K terms)


def euler_numbers_upto_fast(J):
    """Secant numbers via the standard boustrophedon on a single list (O(J^2) adds)."""
    nmax = 2 * J
    a = [mpz(0)] * (nmax + 2)
    a[0] = mpz(1)
    # Entringer-style: zigzag numbers A(i)
    zig = [mpz(1)]
    cur = [mpz(1)]
    for i in range(1, nmax + 1):
        nxt = [mpz(0)] * (i + 1)
        for k in range(i):
            nxt[k + 1] = nxt[k] + cur[i - 1 - k]
        cur = nxt
        zig.append(cur[-1])
    # zig[i] = number of alternating permutations; secant numbers are zig[2j]
    return [zig[2 * j] for j in range(J + 1)]


def extract(N, w=12, c=None, verbose=True):
    n = N - 1
    if c is None:
        c = max(2, int(math.ceil(math.log10(max(10, 2 * n)))))  # 2K = 10^c >= 2n
    K = 5 * 10 ** (c - 1)
    t0 = time.perf_counter()
    F96, herr = head_fraction(n, K)
    t1 = time.perf_counter()
    # find needed range of j: boundary starts at j0 with c(2j+1) > n
    j0 = 0
    while c * (2 * j0 + 1) <= n:
        j0 += 1
    # log10 |E_2j| ~ log10(2) + (2j+1) log10(2/pi) + lgamma(2j+1)/ln10 + log10(2)  (|E_2j| ~ 4^(j+1)(2j)!/pi^(2j+1))
    def log10E(j):
        return (2 * j + 2) * math.log10(2) + math.lgamma(2 * j + 1) / math.log(10) - (2 * j + 1) * math.log10(math.pi)
    G = w + 30  # target digits of absolute precision for the correction
    # rigorous Watson-lemma tail bound (Cauchy estimate for sech on |z|=1.55, max|sech|<=48.2):
    #   2*10^n*[ 48.2/(1-(1/1.55)^2) * (2M)!/(1.55^(2M) (2K)^(2M+1)) + e^-K/K ]
    def log10bound(M):
        return (math.log10(2) + n + math.log10(48.2 / (1 - (1 / 1.55) ** 2)) + math.lgamma(2 * M + 1) / math.log(10)
                - 2 * M * math.log10(1.55) - (2 * M + 1) * c)
    J = j0
    while log10bound(J) > -G:
        J += 1
    t2 = time.perf_counter()
    sec = euler_numbers_upto_fast(J)  # |E_2j| for j<=J  (J-th not used in sum: sum j<J)
    t3 = time.perf_counter()
    # correction mod 1, fixed point with 2^P scaling
    P = 96
    corr = 0
    data_digits = 0   # sum of e_j over BOUNDARY terms (|2E|>=10^e): low digits genuinely required
    maxdig = 0        # largest Euler number (in digits) that is needed to its last digit
    nsmall = 0        # terms with |2E| < 10^e: only leading digits needed (could use low-precision formula)
    for j in range(j0, J):
        E = sec[j] if j % 2 == 0 else -sec[j]
        e = c * (2 * j + 1) - n  # term = 2E / 10^e
        mod = 10 ** e
        Er = (2 * E) % mod  # needs only the low e digits
        D = len(str(2 * sec[j]))
        if D > e:
            data_digits += e
            maxdig = max(maxdig, D)
        else:
            nsmall += 1
        corr += (Er << P) // mod
    corr %= (1 << P)
    t4 = time.perf_counter()
    F = (F96 + corr) % (1 << 96)
    err_ulps = herr + (J - j0) + 2  # head truncations + correction truncations + bound slack
    # certify window
    scaled = F * 10 ** w
    W = scaled >> 96
    lo = (scaled - err_ulps * 10 ** w) >> 96
    hi = (scaled + err_ulps * 10 ** w) >> 96
    certified = (lo == W == hi)
    if verbose:
        print(f"N={N} c={c} K={K} head={t1-t0:.3f}s  j-range=[{j0},{J}) Euler(2J={2*J}) build={t3-t2:.3f}s"
              f" corr={t4-t3:.3f}s  boundary low-digit data={data_digits} digits, largest Euler needed exactly={maxdig} digits,"
              f" small terms={nsmall}"
              f" bound10={log10bound(J):.1f}")
    return int(W), certified, dict(K=K, c=c, j0=j0, J=J, data=data_digits, maxdig=maxdig, nsmall=nsmall,
                                    t_head=t1 - t0, t_euler=t3 - t2, t_corr=t4 - t3, t_total=t4 - t0)


if __name__ == "__main__":
    s = open(REF).read()
    args = sys.argv[1:]
    cases = []
    for a in args:
        if ':' in a:
            N, c = a.split(':'); cases.append((int(N), int(c)))
        else:
            cases.append((int(a), None))
    if not cases:
        cases = [(1000, None), (2000, None), (5000, None), (10000, None)]
    for N, c in cases:
        W, cert, info = extract(N, c=c)
        ref = s[N + 1:N + 13]
        print(f"  window={W:012d} ref={ref} match={str(W).zfill(12) == ref} certified={cert} total={info['t_total']:.3f}s")
