"""Few-term relations  sum_j c_j arg(z_j) = (sum_j c_j r_j) * pi/qd  among coreless candidates.

Exhaustive (within the candidate pool, the size cap and the weight cap) for relations in
which every split prime occurs in at least two members: the DFS below follows exactly
the closure condition used by validation/gaussian_expansion_search.py, with a canonical
start (the cheapest member) so that every support is visited from one root only.

Weights (n = 1e6, L = log2 n):
    tail(alpha, b) = alpha * (1 + L/(3.32 b)) / (1 - alpha)      (brief's model, per root)
    weight 'tail' : sum over roots of tail(alpha, b)
    weight 'alpha': sum over roots of alpha
    head          : sum_j deg_j / b_j    (number of head terms per digit of n, for info)

usage: python3 relsearch.py WEIGHT CAP MAXSIZE SINGLECAP out.json files...
"""
import json
import math
import sys
from collections import defaultdict

import flint

L2N = math.log2(1e6)


def tail(alpha, b):
    return alpha * (1 + L2N / (3.32 * b)) / (1 - alpha)


def kappa_cost(alpha, b):
    """floors-and-loopholes model: alpha*kappa with kappa ~ 4.73/(b(1-alpha)), in Chudnovsky units."""
    return 4.73 * alpha / (b * (1 - alpha))


PMAX = 10 ** 18


def load(files, single_cap, weight):
    cands = []
    for fn in files:
        for line in open(fn):
            r = json.loads(line)
            if not r["vec"]:
                continue        # z / zbar is a root of unity: arg is a rational multiple of pi already
            r["vec"] = {int(p): v for p, v in r["vec"].items()}
            if max(r["vec"]) > PMAX:
                continue
            if max(r["alphas"]) >= 0.95:
                continue
            r["tail"] = sum(tail(a, r["b"]) for a in r["alphas"])
            r["asum"] = sum(r["alphas"])
            r["R"] = sum(kappa_cost(a, r["b"]) for a in r["alphas"])
            if weight == "harness":
                import predict
                n = 10 ** 7 - 1
                rel_t, head_s = predict.member_cost(r["field"], r, n)
                r["H"] = rel_t + head_s / predict.costmodel.pi_time(n)
            else:
                r["H"] = 0.0
            r["w"] = {"tail": r["tail"], "alpha": r["asum"], "kappa": r["R"], "harness": r["H"]}[weight]
            if r["w"] > single_cap:
                continue
            cands.append(r)
    # de-duplicate identical z
    seen = {}
    for r in cands:
        g = math.gcd(r["z"][0], r["z"][1])
        key = (r["field"], r["z"][0] // g, r["z"][1] // g)
        if key not in seen or r["w"] < seen[key]["w"]:
            seen[key] = r
    cands = list(seen.values())
    # shared-prime filter
    while True:
        cnt = defaultdict(int)
        for r in cands:
            for p in r["vec"]:
                cnt[p] += 1
        kept = [r for r in cands if all(cnt[p] >= 2 for p in r["vec"])]
        if len(kept) == len(cands):
            break
        cands = kept
    cands.sort(key=lambda r: r["w"])
    return cands


def search(cands, cap, max_size, qd, max_relations=200000):
    n = len(cands)
    by_prime = defaultdict(list)
    for i, r in enumerate(cands):
        for p in r["vec"]:
            by_prime[p].append(i)
    w = [r["w"] for r in cands]
    found = {}
    visited = set()

    def kernel(subset):
        primes = sorted({p for i in subset for p in cands[i]["vec"]})
        M = flint.fmpz_mat([[cands[i]["vec"].get(p, 0) for i in subset] for p in primes])
        X, nul = M.nullspace()
        out = []
        for col in range(nul):
            v = [int(X[row, col]) for row in range(len(subset))]
            g = 0
            for x in v:
                g = math.gcd(g, x)
            if g:
                v = [x // g for x in v]
            out.append(v)
        return out

    def record(subset, cost):
        for v in kernel(subset):
            if any(x == 0 for x in v):
                continue
            turns = sum(c * cands[i]["r"] for c, i in zip(v, subset))
            if turns == 0:
                continue
            key = tuple(sorted(subset))
            if key not in found:
                found[key] = (cost, list(subset), v, turns)

    def close(subset, cost, start):
        state = frozenset(subset)
        if state in visited:
            return
        visited.add(state)
        if len(found) >= max_relations:
            return
        count = defaultdict(int)
        for i in subset:
            for p in cands[i]["vec"]:
                count[p] += 1
        open_p = [p for p, c in count.items() if c == 1]
        if not open_p:
            record(subset, cost)
            if len(subset) >= max_size:
                return
            nb = sorted({j for p in count for j in by_prime[p] if j > start} - set(subset))
            for j in nb:
                if cost + w[j] <= cap:
                    close(subset + [j], cost + w[j], start)
            return
        if len(subset) >= max_size:
            return
        # open primes must each be covered; a cheap lower bound: the cheapest coverer of the
        # most expensive-to-cover open prime
        best_p, best_len = None, None
        lb = 0.0
        for p in open_p:
            lst = [j for j in by_prime[p] if j > start and j not in subset]
            if not lst:
                return
            m = min(w[j] for j in lst)
            lb = max(lb, m)
            if best_len is None or len(lst) < best_len:
                best_p, best_len = p, len(lst)
        if cost + lb > cap:
            return
        for j in by_prime[best_p]:
            if j <= start or j in subset:
                continue
            if cost + w[j] > cap:
                continue
            close(subset + [j], cost + w[j], start)

    for s in range(n):
        if w[s] > cap:
            break
        close([s], w[s], s)
    rels = sorted(found.values(), key=lambda x: x[0])
    return rels


def search_cpp(cands, cap, max_size):
    import subprocess, os
    pid = {}
    lines = [f"{len(cands)} {cap} {max_size}"]
    for r in cands:
        items = []
        for p, e in r["vec"].items():
            if p not in pid:
                pid[p] = len(pid)
            items.append(f"{pid[p]} {e}")
        lines.append(f"{r['w']:.9f} {r['r']} {len(items)} " + " ".join(items))
    exe = os.path.join(os.path.dirname(os.path.abspath(__file__)), "reldfs")
    pr = subprocess.run([exe], input="\n".join(lines) + "\n", capture_output=True, text=True, check=True)
    print("   reldfs:", pr.stderr.strip(), flush=True)
    found = {}
    for line in pr.stdout.splitlines():
        subset = [int(x) for x in line.split()[1:]]
        primes = sorted({p for i in subset for p in cands[i]["vec"]})
        M = flint.fmpz_mat([[cands[i]["vec"].get(p, 0) for i in subset] for p in primes])
        X, nul = M.nullspace()
        for col in range(nul):
            v = [int(X[row, col]) for row in range(len(subset))]
            g = 0
            for x in v:
                g = math.gcd(g, x)
            v = [x // g for x in v]
            if any(x == 0 for x in v):
                continue
            turns = sum(c * cands[i]["r"] for c, i in zip(v, subset))
            if turns == 0:
                continue
            key = tuple(sorted(subset))
            cost = sum(cands[i]["w"] for i in subset)
            if key not in found:
                found[key] = (cost, subset, v, turns)
    return sorted(found.values(), key=lambda x: x[0])


def describe(r):
    if r["kind"] == "lin":
        return f"{r['b']}:lin d={tuple(r['d'])}"
    return f"{r['b']}:quad a={tuple(r['a'])} c={tuple(r['c'])}"


def main():
    global PMAX
    weight, cap, max_size, single_cap, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    files = sys.argv[6:]
    if files[0].startswith("pmax="):
        PMAX = int(float(files[0][5:]))
        files = files[1:]
    cands = load(files, single_cap, weight)
    fields = {r["field"] for r in cands}
    assert len(fields) <= 1, fields
    D = fields.pop() if fields else None
    qd = {1: 4, 3: 6}.get(D, 2)
    print(f"D={D}: {len(cands)} candidates after filters (weight={weight}, single<={single_cap})", flush=True)
    rels = search_cpp(cands, cap, max_size)
    res = []
    for cost, subset, coeff, turns in rels:
        members = [cands[i] for i in subset]
        res.append(dict(D=D, weight=cost, size=len(subset),
                        tail=sum(m["tail"] for m in members),
                        R=sum(m["R"] for m in members),
                        Hpred=sum(m["H"] for m in members),
                        asum=sum(m["asum"] for m in members),
                        head=sum(len(m["alphas"]) / m["b"] for m in members),
                        coeff=coeff, turns=turns, qd=qd,
                        members=[{k: m[k] for k in ("kind", "b", "z", "alphas", "r", "vec", "fac") + (("d",) if m["kind"] == "lin" else ("a", "c"))}
                                 for m in members]))
    json.dump(res, open(out, "w"), default=str)
    print(f"{len(res)} relations with weight <= {cap}, size <= {max_size}")
    for k in (2, 3, 4, 5, 6):
        sub = [x for x in res if x["size"] <= k]
        if sub:
            bt = min(sub, key=lambda x: x["R"])
            ba = min(sub, key=lambda x: x["asum"])
            print(f"  <= {k} terms: min R {bt['R']:.3f} (sum alpha {bt['asum']:.3f}),  min sum alpha {ba['asum']:.3f} (R {ba['R']:.3f})")
    for x in res[:12]:
        terms = " ".join(f"{c:+d}*arg[{describe(m)}]" for c, m in zip(x["coeff"], x["members"]))
        print(f"  w={x['weight']:.3f} Hpred={x['Hpred']:.3f} R={x['R']:.3f} sa={x['asum']:.3f} head={x['head']:.2f}: {terms} = {x['turns']}*pi/{qd}")


if __name__ == "__main__":
    main()
