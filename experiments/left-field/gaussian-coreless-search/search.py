"""Build the candidate pool from sieve output and search for few-term identities

    (k/4) pi = sum_j c_j arg(z_j),   z_j = 10^{b_j} - d_j,

minimising either  sum_j alpha_j  (metric "alpha")  or the tail cost model
    sum_j alpha_j/(1-alpha_j) * (1 + log10(n)/b_j)        (metric "cost", n = 1e6).

The search is exhaustive, inside the pool, for minimal relations with at most
JMAX members and metric total <= CAP: a minimal relation is connected through
shared primes and every prime of it occurs in >= 2 members; starting from its
cheapest member and repeatedly adding a member that contains a prime occurring
once so far reaches it (the closure search of validation/gaussian_expansion_search.py,
with a cost bound and members restricted to indices above the start).

usage: python3 search.py METRIC CAP JMAX ALPHA_MAX files...
"""
import math
import sys
import time
import pickle
import os

import flint

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gcs import exponent_vector, quarter_turns, tail_cost, verify_exact, verify_numeric


def parse_line(line):
    head, fac = line.split(':')
    b, x, y, g = map(int, head.split())
    toks = fac.split()
    normfac = {}
    i = 0
    while i < len(toks):
        t = toks[i]
        if t == 'L':
            normfac[int(toks[i + 1])] = 1
            i += 2
            continue
        p, e = t.split('^')
        normfac[int(p)] = int(e)
        i += 1
    return b, x, y, g, normfac


def load_pool(files, alpha_max, metric):
    """One representative per direction class (exponent vector up to sign),
    the one with the smallest metric."""
    best = {}
    nlines = 0
    for f in files:
        with open(f) as fh:
            for line in fh:
                nlines += 1
                b, x, y, g, normfac = parse_line(line)
                X = 10 ** b
                dr, di = X - x, -y
                ad = math.hypot(dr, di)
                alpha = math.log10(ad) / b
                if alpha > alpha_max:
                    continue
                m = alpha if metric == 'alpha' else tail_cost(alpha, b)
                xp, yp = x // g, y // g
                N = xp * xp + yp * yp
                prod = 1
                for p, e in normfac.items():
                    prod *= p ** e
                assert prod == N, (line, N, prod)
                vec = exponent_vector(xp, yp, normfac)
                if not vec:
                    continue
                items = sorted(vec.items())
                s = 1 if items[0][1] > 0 else -1
                key = tuple((p, s * e) for p, e in items)
                old = best.get(key)
                if old is None or m < old['m']:
                    best[key] = dict(m=m, alpha=alpha, b=b, x=x, y=y, g=g, vec=vec,
                                     d=(dr, di))
    pool = list(best.values())
    for r in pool:
        r['k'] = quarter_turns(r['x'], r['y'], r['vec'])
    return pool, nlines


def prune(pool):
    alive = pool
    while True:
        cnt = {}
        for r in alive:
            for p in r['vec']:
                cnt[p] = cnt.get(p, 0) + 1
        kept = [r for r in alive if all(cnt[p] >= 2 for p in r['vec'])]
        if len(kept) == len(alive):
            return kept
        alive = kept


def left_kernel(rows, primes):
    """rows: list of dict vectors. Returns list of integer kernel vectors c with
    sum_j c_j rows_j = 0 (basis)."""
    A = flint.fmpz_mat([[r.get(p, 0) for r in rows] for p in primes])  # primes x members
    X, nullity = A.nullspace()
    out = []
    for col in range(nullity):
        c = [int(X[i, col]) for i in range(len(rows))]
        g = 0
        for v in c:
            g = math.gcd(g, v)
        if g:
            c = [v // g for v in c]
        out.append(c)
    return out


def search(pool, cap, jmax, time_limit=500):
    pool = sorted(pool, key=lambda r: r['m'])
    n = len(pool)
    by_prime = {}
    for i, r in enumerate(pool):
        for p in r['vec']:
            by_prime.setdefault(p, []).append(i)
    results = []
    visited = set()
    t0 = time.time()
    states = [0]
    timed_out = [False]

    def dfs(start, subset, cost, counts):
        states[0] += 1
        if states[0] % 100000 == 0 and time.time() - t0 > time_limit:
            timed_out[0] = True
        if timed_out[0]:
            return
        key = frozenset(subset)
        if key in visited:
            return
        visited.add(key)
        open_primes = [p for p, c in counts.items() if c == 1]
        if not open_primes:
            if len(subset) >= 2:
                rows = [pool[i]['vec'] for i in subset]
                ker = left_kernel(rows, sorted(counts))
                if ker:
                    for c in ker:
                        if all(c):
                            k = sum(cj * pool[i]['k'] for cj, i in zip(c, subset))
                            if k:
                                results.append((cost, tuple(subset), tuple(c), k))
                    return
            if len(subset) >= jmax:
                return
            neigh = sorted({j for p in counts for j in by_prime[p] if j > start} - set(subset))
            for j in neigh:
                if cost + pool[j]['m'] <= cap:
                    nc = dict(counts)
                    for p in pool[j]['vec']:
                        nc[p] = nc.get(p, 0) + 1
                    dfs(start, subset + [j], cost + pool[j]['m'], nc)
            return
        if len(subset) >= jmax:
            return
        # lower bound: every open prime needs a member
        lb = 0.0
        choice = None
        for p in open_primes:
            cands = [j for j in by_prime[p] if j > start and j not in subset]
            if not cands:
                return
            mm = pool[cands[0]]['m']
            lb = max(lb, mm)
            if choice is None or len(cands) < len(choice[1]):
                choice = (p, cands)
        if cost + lb > cap:
            return
        for j in choice[1]:
            if cost + pool[j]['m'] > cap:
                break
            nc = dict(counts)
            for p in pool[j]['vec']:
                nc[p] = nc.get(p, 0) + 1
            dfs(start, subset + [j], cost + pool[j]['m'], nc)

    for s in range(n):
        if pool[s]['m'] * 2 > cap:   # a relation has >= 2 members, start is the cheapest
            break
        counts = {p: 1 for p in pool[s]['vec']}
        dfs(s, [s], pool[s]['m'], counts)
        if timed_out[0]:
            break
    results.sort()
    return pool, results, states[0], timed_out[0]


def describe(pool, rel):
    cost, subset, c, k = rel
    if k < 0:
        c = tuple(-v for v in c)
        k = -k
    terms = []
    for cj, i in zip(c, subset):
        r = pool[i]
        terms.append((cj, r))
    return cost, terms, k


def main():
    metric = sys.argv[1]
    cap = float(sys.argv[2])
    jmax = int(sys.argv[3])
    alpha_max = float(sys.argv[4])
    files = sys.argv[5:]
    t0 = time.time()
    pool, nlines = load_pool(files, alpha_max, metric)
    print(f"# lines {nlines}, direction classes with alpha <= {alpha_max}: {len(pool)}  ({time.time()-t0:.1f}s)")
    alive = prune(pool)
    print(f"# after shared-prime pruning: {len(alive)}")
    pool, results, states, to = search(alive, cap, jmax)
    print(f"# metric {metric}, cap {cap}, jmax {jmax}: {len(results)} relations, {states} states, timed_out={to} ({time.time()-t0:.1f}s)")
    seen = set()
    shown = 0
    best_by_j = {}
    for rel in results:
        cost, terms, k = describe(pool, rel)
        J = len(terms)
        sa = sum(r['alpha'] for _, r in terms)
        sc = sum(tail_cost(r['alpha'], r['b']) for _, r in terms)
        txt = " ".join(f"{cj:+d}*arg({r['x']}+{r['y']}i)" for cj, r in terms)
        if txt in seen:
            continue
        seen.add(txt)
        ok = verify_exact([(cj, (r['x'], r['y'])) for cj, r in terms], k)
        for jj in range(J, 7):
            if jj not in best_by_j or cost < best_by_j[jj][0]:
                best_by_j[jj] = (cost, txt, k)
        if shown < 40:
            info = " ".join(f"[b={r['b']} d={r['d'][0]}{r['d'][1]:+d}i a={r['alpha']:.3f}]" for _, r in terms)
            print(f"{cost:7.4f} J={J} sum_alpha={sa:.4f} tailcost={sc:.3f} exact={ok} | {txt} = {k}*pi/4 | {info}")
            shown += 1
    print("# best by max terms:")
    for jj in sorted(best_by_j):
        print(f"#  J<={jj}: {best_by_j[jj][0]:.4f}  {best_by_j[jj][1]} = {best_by_j[jj][2]}*pi/4")
    out = os.environ.get('PICKLE')
    if out:
        with open(out, 'wb') as fh:
            pickle.dump(dict(pool=pool, results=results), fh)


if __name__ == '__main__':
    main()
