"""Cost-bounded closure search for few-term identities, on a pickled pool.

    (k/4) pi = sum_j c_j arg(z_j),   z_j = 10^{b_j} - d_j.

METRIC: 'alpha'  -> member weight alpha_j = log10|d_j|/b_j
        'cost'   -> member weight alpha_j/(1-alpha_j) * (1 + LOG10N/b_j)
        'kappa'  -> member weight alpha_j/(b_j (1-alpha_j)); 4.73 * sum ~ tail work
                    as a fraction of one Chudnovsky computation
Exhaustive, inside the pool, for minimal relations with at most JMAX members,
union of supports of at most UMAX split primes (UMAX = JMAX-1 covers every
relation whose prime columns are not degenerate) and total weight <= CAP.

usage: python3 search2.py POOL.pkl METRIC CAP JMAX [UMAX] [LOG10N]
"""
import math
import os
import pickle
import sys
import time

import flint

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gcs import tail_cost, kappa_cost, verify_exact


def left_kernel(rows, primes):
    A = flint.fmpz_mat([[r.get(p, 0) for r in rows] for p in primes])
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


def run(pool, metric, cap, jmax, umax, log10n=6.0, time_limit=550, verbose=True):
    recs = []
    for key, v in pool.items():
        if metric == 'alpha':
            r = v['a']; w = r['alpha']
        elif metric == 'h':
            r = v['h']; w = r['w']
        elif metric == 'kappa':
            r = v['k']; w = kappa_cost(r['alpha'], r['b'])
        else:
            r = v['c']; w = tail_cost(r['alpha'], r['b'], log10n)
        if w <= cap / 2 + 1e-12 or w <= cap:   # weight filter (refined below)
            rr = dict(r)
            rr['w'] = w
            recs.append(rr)
    # a member of a relation with >= 2 members has weight <= cap - (cheapest other)
    recs.sort(key=lambda r: r['w'])
    wmin = recs[0]['w'] if recs else 0
    recs = [r for r in recs if r['w'] <= cap - wmin + 1e-12 and len(r['vec']) <= umax]
    # shared-prime pruning
    while True:
        cnt = {}
        for r in recs:
            for p in r['vec']:
                cnt[p] = cnt.get(p, 0) + 1
        kept = [r for r in recs if all(cnt[p] >= 2 for p in r['vec'])]
        if len(kept) == len(recs):
            break
        recs = kept
    n = len(recs)
    if verbose:
        print(f"# metric={metric} cap={cap} jmax={jmax} umax={umax}: {n} members after pruning")
    by_prime = {}
    for i, r in enumerate(recs):
        for p in r['vec']:
            by_prime.setdefault(p, []).append(i)
    results = []
    visited = set()
    t0 = time.time()
    st = dict(states=0, timeout=False)

    def dfs(start, subset, cost, counts):
        st['states'] += 1
        if st['states'] % 50000 == 0 and time.time() - t0 > time_limit:
            st['timeout'] = True
        if st['timeout']:
            return
        key = frozenset(subset)
        if key in visited:
            return
        visited.add(key)
        open_primes = [p for p, c in counts.items() if c == 1]
        if not open_primes:
            if len(subset) >= 2:
                rows = [recs[i]['vec'] for i in subset]
                ker = left_kernel(rows, sorted(counts))
                if ker:
                    for c in ker:
                        if all(c):
                            k = sum(cj * recs[i]['k'] for cj, i in zip(c, subset))
                            if k:
                                results.append((cost, tuple(subset), tuple(c), k))
                    return
            if len(subset) >= jmax:
                return
            neigh = sorted({j for p in counts for j in by_prime[p] if j > start} - set(subset))
            for j in neigh:
                if cost + recs[j]['w'] > cap:
                    continue
                newp = [p for p in recs[j]['vec'] if p not in counts]
                if len(counts) + len(newp) > umax:
                    continue
                nc = dict(counts)
                for p in recs[j]['vec']:
                    nc[p] = nc.get(p, 0) + 1
                dfs(start, subset + [j], cost + recs[j]['w'], nc)
            return
        if len(subset) >= jmax:
            return
        lb = 0.0
        choice = None
        sset = set(subset)
        for p in open_primes:
            cands = [j for j in by_prime[p] if j > start and j not in sset]
            if not cands:
                return
            lb = max(lb, recs[cands[0]]['w'])
            if choice is None or len(cands) < len(choice[1]):
                choice = (p, cands)
        if cost + lb > cap:
            return
        # members still needed: at least ceil(#open / max support) -- keep simple
        for j in choice[1]:
            if cost + recs[j]['w'] > cap:
                break
            newp = [p for p in recs[j]['vec'] if p not in counts]
            if len(counts) + len(newp) > umax:
                continue
            nc = dict(counts)
            for p in recs[j]['vec']:
                nc[p] = nc.get(p, 0) + 1
            dfs(start, subset + [j], cost + recs[j]['w'], nc)

    for s in range(n):
        if recs[s]['w'] * 2 > cap:
            break
        visited.clear()          # subsets from different starts are disjoint (min element differs)
        dfs(s, [s], recs[s]['w'], {p: 1 for p in recs[s]['vec']})
        if st['timeout']:
            break
    results.sort()
    out = []
    seen = set()
    for cost, subset, c, k in results:
        if k < 0:
            c = tuple(-v for v in c)
            k = -k
        terms = [(cj, recs[i]) for cj, i in zip(c, subset)]
        txt = " ".join(f"{cj:+d}*arg({r['x']}+{r['y']}i)" for cj, r in terms)
        if txt in seen:
            continue
        seen.add(txt)
        out.append((cost, terms, k, txt))
    if verbose:
        print(f"# {len(out)} relations, {st['states']} states, timeout={st['timeout']}, {time.time()-t0:.1f}s")
    return out, st


def show(out, limit=30, log10n=6.0):
    for cost, terms, k, txt in out[:limit]:
        ok = verify_exact([(cj, (r['x'], r['y'])) for cj, r in terms], k)
        sa = sum(r['alpha'] for _, r in terms)
        sc = sum(tail_cost(r['alpha'], r['b'], log10n) for _, r in terms)
        sk = sum(kappa_cost(r['alpha'], r['b']) for _, r in terms)
        info = " ".join(f"[b={r['b']} d={r['d'][0]}{r['d'][1]:+d}i a={r['alpha']:.3f}]" for _, r in terms)
        print(f"{cost:7.4f} J={len(terms)} sum_alpha={sa:.4f} tailcost={sc:.3f} kappa={sk:.4f} (x4.73={4.73*sk:.2f} Chud) exact={ok} | {txt} = {k}*pi/4 | {info}")


def main():
    pool = pickle.load(open(sys.argv[1], 'rb'))
    metric = sys.argv[2]
    cap = float(sys.argv[3])
    jmax = int(sys.argv[4])
    umax = int(sys.argv[5]) if len(sys.argv) > 5 else jmax - 1
    log10n = float(sys.argv[6]) if len(sys.argv) > 6 else 6.0
    out, st = run(pool, metric, cap, jmax, umax, log10n, time_limit=float(os.environ.get("TLIMIT", "550")))
    show(out, 40, log10n)
    best = {}
    for cost, terms, k, txt in out:
        J = len(terms)
        for jj in range(J, jmax + 1):
            if jj not in best or cost < best[jj][0]:
                best[jj] = (cost, txt, k)
    print("# best by max number of terms:")
    for jj in sorted(best):
        print(f"#  J<={jj}: {best[jj][0]:.4f}  {best[jj][1]} = {best[jj][2]}*pi/4")


if __name__ == '__main__':
    main()
