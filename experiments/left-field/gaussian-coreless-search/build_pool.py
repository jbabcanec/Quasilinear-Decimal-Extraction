"""Read sieve output files and write a pickled pool of direction classes.

For each direction class (exponent vector over split primes up to sign) keep the
representation z = 10^b - d with the smallest alpha and the one with the smallest
tail cost alpha/(1-alpha)*(1+6/b) ('c') and the one with the smallest
alpha/(b(1-alpha)) ('k').  Also prints the size of the pool by alpha.

usage: python3 build_pool.py OUT.pkl files...
"""
import math
import os
import pickle
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gcs import exponent_vector, quarter_turns, tail_cost, kappa_cost
from search import parse_line


def main():
    out = sys.argv[1]
    files = sys.argv[2:]
    best_a, best_c, best_k = {}, {}, {}
    nlines = 0
    hist = {}
    for f in files:
        with open(f) as fh:
            for line in fh:
                nlines += 1
                b, x, y, g, normfac = parse_line(line)
                X = 10 ** b
                dr, di = X - x, -y
                alpha = math.log10(math.hypot(dr, di)) / b
                xp, yp = x // g, y // g
                vec = exponent_vector(xp, yp, normfac)
                if not vec:
                    continue
                items = sorted(vec.items())
                s = 1 if items[0][1] > 0 else -1
                key = tuple((p, s * e) for p, e in items)
                rec = (alpha, b, x, y, g, dr, di, vec)
                tc = tail_cost(alpha, b)
                o = best_a.get(key)
                if o is None or alpha < o[0]:
                    best_a[key] = rec
                o = best_c.get(key)
                if o is None or tc < tail_cost(o[0], o[1]):
                    best_c[key] = rec
                kc = kappa_cost(alpha, b)
                o = best_k.get(key)
                if o is None or kc < kappa_cost(o[0], o[1]):
                    best_k[key] = rec

    def mk(rec):
        alpha, b, x, y, g, dr, di, vec = rec
        return dict(alpha=alpha, b=b, x=x, y=y, g=g, d=(dr, di), vec=vec,
                    k=quarter_turns(x, y, vec))

    pool = {key: dict(a=mk(best_a[key]), c=mk(best_c[key]), k=mk(best_k[key])) for key in best_a}
    with open(out, 'wb') as fh:
        pickle.dump(pool, fh)
    print(f"lines {nlines}, classes {len(pool)}")
    edges = [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7, 0.9]
    for e in edges:
        cnt = sum(1 for v in pool.values() if v['a']['alpha'] <= e)
        print(f"  classes with min alpha <= {e}: {cnt}")


if __name__ == '__main__':
    main()
