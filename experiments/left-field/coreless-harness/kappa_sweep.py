#!/usr/bin/env python3
"""Cost of one real tail per tail digit, for single series arg(X - d) (not identities: the
window printed is meaningless, the timings are real).  For each (X, d) and n the C harness
reports the tail precision (|G_H| bits), number of terms, top binary-splitting size and the
binary-splitting / finish times.  Output: kappa_sweep.json and a table.

    kappa  = top_bits / G_bits              (machine-independent size factor of the tail)
    us/dig = tail seconds per tail digit    (tail digits = G_bits / log2 10 = alpha n)
    rel    = us/dig divided by FLINT pi's seconds per digit at the same n
"""
import json, math, subprocess, sys

CASES = [  # (X, dr, di, label)
    (5, 0, -1, "arctan(1/5) at 5"),
    (40, -1, -1, "arctan(1/41) at 40"),
    (100, 1, -1, "arctan(1/99) at 100"),
    (250, 11, -1, "arctan(1/239) at 250 (complex)"),
    (1000, 1, 1, "X=10^3, d=1+i"),
    (10000, 1, 1, "X=10^4, d=1+i"),
    (1000000, 1, 1, "X=10^6, d=1+i"),
    (1000, 2, 1, "X=10^3, d=2+i (complex)"),
    (1000000, 7, 3, "X=10^6, d=7+3i (complex)"),
    (1000000, 300, 200, "X=10^6, d=300+200i (complex)"),
]


def run(args):
    out = subprocess.run(["nice", "-n", "10", *args], capture_output=True, text=True, check=True).stdout
    return json.loads(out.strip().split("\n")[-1])


def main():
    sizes = [int(x) for x in (sys.argv[1] if len(sys.argv) > 1 else "1000000,10000000").split(",")]
    rows = []
    for N in sizes:
        pi = run(["./flint_pi_window", str(N), "12"])
        pi_per_digit = pi["cpu"] / N
        for X, dr, di, label in CASES:
            if N >= 10_000_000 and "complex" in label and X < 1000:
                continue
            r = run(["./coreless", str(N), "12", f"1/1:{X}:{dr}:{di}", "--json"])
            s = r["series"][0]
            digits = s["G_bits"] / math.log2(10)
            tail = s["bs"] + s["fin"]
            row = dict(N=N, X=X, d=[dr, di], label=label, form=s["form"], nsub=s["nsub"], H=s["H"],
                       alpha=digits / (N - 1), G_bits=s["G_bits"], terms=s["terms"], top_bits=s["top_bits"],
                       kappa=s["top_bits"] / s["G_bits"], head=r["head"], bs=s["bs"], fin=s["fin"],
                       us_per_tail_digit=1e6 * tail / digits, flint_us_per_digit=1e6 * pi_per_digit,
                       rel=(tail / digits) / pi_per_digit, flint_pi_cpu=pi["cpu"])
            rows.append(row)
            print(f"N={N:9d} {label:32s} form={s['form']:5s}x{s['nsub']} alpha={row['alpha']:.4f} "
                  f"kappa={row['kappa']:6.2f} tail={tail:7.3f}s head={r['head']:6.3f}s "
                  f"us/tail-digit={row['us_per_tail_digit']:7.3f} rel-to-pi={row['rel']:5.2f}", flush=True)
    with open("kappa_sweep.json", "w") as f:
        json.dump(rows, f, indent=1)


if __name__ == "__main__":
    main()
