"""Is there ANY relation isolating pi among the cheapest direction classes?

A relation sum_j c_j e_j = 0 with sum_j c_j k_j != 0 exists among a set of classes iff
rank([E; k]) > rank(E), E = (primes x members) exponent matrix, k = quarter-turn row.
Ranks are computed modulo a 62-bit prime (equal to the rational rank with overwhelming
probability).  Members are pruned iteratively of primes that occur once.

usage: python3 rank_test.py POOL.pkl REP FIELD thresholds...
  REP = h|a, FIELD = w|alpha
"""
import pickle
import sys

import flint

P = (1 << 61) - 1


def prune(recs):
    while True:
        cnt = {}
        for r in recs:
            for p in r['vec']:
                cnt[p] = cnt.get(p, 0) + 1
        kept = [r for r in recs if all(cnt[p] >= 2 for p in r['vec'])]
        if len(kept) == len(recs):
            return kept
        recs = kept


def main():
    pool = pickle.load(open(sys.argv[1], 'rb'))
    rep, field = sys.argv[2], sys.argv[3]
    allr = [v[rep] for v in pool.values()]
    for t in map(float, sys.argv[4:]):
        recs = prune([r for r in allr if r[field] <= t])
        if not recs:
            print(f"{field} <= {t}: 0 members after pruning -> no relation")
            continue
        primes = sorted({p for r in recs for p in r['vec']})
        idx = {p: i for i, p in enumerate(primes)}
        m, n = len(primes), len(recs)
        E = flint.nmod_mat(m + 1, n, P)
        for j, r in enumerate(recs):
            for p, e in r['vec'].items():
                E[idx[p], j] = e % P
            E[m, j] = r['k'] % P
        rk_full = E.rank()
        E0 = flint.nmod_mat(m, n, P)
        for j, r in enumerate(recs):
            for p, e in r['vec'].items():
                E0[idx[p], j] = e % P
        rk = E0.rank()
        print(f"{field} <= {t}: {n} members, {m} primes, rank {rk}, kernel dim {n - rk}, "
              f"pi-isolating relation exists: {rk_full > rk}")


if __name__ == '__main__':
    main()
