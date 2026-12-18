"""Pool of direction classes weighted by the shared harness cost model (hcost.py) at N = 1e7.

For each class keep the representation (X = 10^b, d) with the smallest
w = tail/pi + head/pi.  Lines with alpha > ALPHA_MAX are skipped (their tail alone costs
more than ~0.5 of a pi computation).

usage: python3 build_hpool.py OUT.pkl ALPHA_MAX files...   (env WMAX: drop representations with w > WMAX)
"""
import math
import os
import pickle
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gcs import exponent_vector, quarter_turns
from search import parse_line
from hcost import series_weight


def main():
    out = sys.argv[1]
    amax = float(sys.argv[2])
    wmax = float(os.environ.get('WMAX', '1e9'))
    best = {}
    nl = 0
    for f in sys.argv[3:]:
        with open(f) as fh:
            for line in fh:
                nl += 1
                b, x, y, g, normfac = parse_line(line)
                X = 10 ** b
                dr, di = X - x, -y
                alpha = math.log10(math.hypot(dr, di)) / b
                if alpha > amax:
                    continue
                xp, yp = x // g, y // g
                vec = exponent_vector(xp, yp, normfac)
                if not vec:
                    continue
                items = sorted(vec.items())
                s = 1 if items[0][1] > 0 else -1
                key = tuple((p, s * e) for p, e in items)
                w, info = series_weight(X, (dr, di))
                if w > wmax:
                    continue
                o = best.get(key)
                if o is None or w < o['w']:
                    best[key] = dict(w=w, alpha=alpha, b=b, x=x, y=y, g=g, d=(dr, di), vec=vec, info=info)
    for r in best.values():
        r['k'] = quarter_turns(r['x'], r['y'], r['vec'])
    pool = {key: dict(h=r) for key, r in best.items()}
    with open(out, 'wb') as fh:
        pickle.dump(pool, fh)
    ws = sorted(r['w'] for r in best.values())
    print(f"lines {nl}, classes {len(ws)}")
    for t in (0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0):
        print(f"  classes with w <= {t}: {sum(1 for v in ws if v <= t)}")


if __name__ == '__main__':
    main()
