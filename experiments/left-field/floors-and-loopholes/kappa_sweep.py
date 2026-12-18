#!/usr/bin/env python3
"""kappa_sweep.py -- per-digit cost of a coreless real tail relative to Chudnovsky.

kappa(b, alpha, n) = T_tail(alpha*n digits, M = n/b, X = 10^b) / (alpha * T_chud(n digits))
so that an identity with tails (alpha_j, b_j) costs about sum_j alpha_j*kappa_j of a
Chudnovsky binary splitting at the same position (head and finish not included).
"""
import math, subprocess, sys
BIN = "/tmp/claude-0/s/048151319241/scratchpad/bs_tail"

REPS = 3

def run(args):
    """minimum over REPS runs (the CPU is shared; minima are the least contaminated)."""
    best = None
    for _ in range(REPS):
        out = subprocess.run(["nice", "-n", "10", BIN] + [str(a) for a in args], capture_output=True, text=True).stdout
        kv = dict(tok.split("=") for tok in out.split() if "=" in tok)
        if best is None or float(kv["bs"]) < float(best["bs"]):
            best = kv
    return best

def main():
    ns = [int(float(a)) for a in sys.argv[1:]] or [10**6, 4 * 10**6]
    cases = [(1, 2), (1, 3), (2, 2), (2, 3), (2, 5), (3, 2), (3, 3), (3, 5), (6, 2), (6, 10), (6, 30), (9, 2), (9, 100)]
    for n in ns:
        ch = run(["chud", n])
        tc = float(ch["bs"])
        print("n=%d  Chudnovsky BS %.3f s (finish %.3f s), top T %s bits" % (n, tc, float(ch["finish"]), ch["T"]))
        print("  %-3s %-5s %-7s %-9s %-9s %-9s %-8s %-8s" % ("b", "d", "alpha", "D", "tail s", "tail/chud", "kappa", "kappa*(1-a)*b"))
        for b, d in cases:
            alpha = math.log10(d) / b
            D = int(alpha * n) + 32
            kv = run(["tailp", d, 10 ** b, n // b, D])
            tt = float(kv["bs"])
            kap = tt / (alpha * tc)
            print("  %-3d %-5d %-7.3f %-9d %-9.3f %-9.3f %-8.2f %-8.2f" % (b, d, alpha, D, tt, tt / tc, kap, kap * (1 - alpha) * b))
        # arctan(1/5)-type tail at X=5 (alpha = log10 2): S = sum 5^-t/(n+t), D = 0.301 n
        D = int(math.log10(2) * n) + 32
        kv = run(["tailp", 1, 5, n, D])
        tt = float(kv["bs"])
        print("  X=5 (arctan 1/5 real tail): alpha=0.301 tail %.3f s, tail/chud %.3f, kappa %.2f" % (tt, tt / tc, tt / (0.30103 * tc)))
        sys.stdout.flush()

if __name__ == "__main__":
    main()
