"""Pool statistics: smooth candidates (all split primes <= 2000) per b, linear vs quadratic (Q(i)),
and per field (linear), in alpha bins.  Explains why the quadratic pool does not help."""
import json, math, sys
from collections import defaultdict

def stats(files, pmax=2000):
    tab = defaultdict(lambda: [0, 0, 0])   # (b) -> counts alpha<=0.2, <=0.3, <=0.5   (max root alpha)
    tot = 0
    for fn in files:
        for line in open(fn):
            r = json.loads(line)
            if not r["vec"] or max(int(p) for p in r["vec"]) > pmax:
                continue
            a = max(r["alphas"])
            tot += 1
            for i, cut in enumerate((0.2, 0.3, 0.5)):
                if a <= cut:
                    tab[r["b"]][i] += 1
    return tab, tot

for label, files in [("Q(i) linear", ["data/lin_D1.jsonl"]),
                     ("Q(i) quadratic", ["data/quad_D1_r4.jsonl", "data/quad_D1_r10.jsonl"])] + \
        [(f"D={D} linear", [f"data/lin_D{D}.jsonl"]) for D in (2, 3, 7, 11, 19, 43, 67, 163)]:
    tab, tot = stats(files)
    row = "  ".join(f"b{b}:{tab[b][0]}/{tab[b][1]}/{tab[b][2]}" for b in sorted(tab))
    print(f"{label:16s} total {tot:6d} | counts with max-root alpha <= 0.2/0.3/0.5: {row}")
