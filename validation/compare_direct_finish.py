"""Benchmark and validate the direct-finish Machin extractor.

Compares, on one machine and one GMP build:
  * decimal_extract_weighted_machin_direct.cpp (direct finish),
  * the same binary with --legacy (the original p-adic finish),
  * validation/baselines/chudnovsky_gmp_reference.cpp (all digits by
    Chudnovsky binary splitting, plain P/Q/T recursion on GMP),
  * optionally the extractor built with -DUSE_FLINT and
    validation/baselines/pi_flint_reference.cpp (all digits by FLINT's own
    arb_const_pi). The FLINT reference reports the time of arb_const_pi
    alone; cutting the window out of the binary value is not counted.

Every timed run must print the same 12-digit window. Small positions are
also checked against digits computed here from Machin's formula with Python
integers, which shares no code with either program.

Usage:
  python validation/compare_direct_finish.py --direct extract_weighted_machin_direct.exe \
      --chudnovsky chudnovsky_gmp_reference.exe --out validation/direct_finish_YYYY-MM-DD.json
"""
import argparse
import datetime
import json
import os
import platform
import random
import statistics
import subprocess
import sys

sys.set_int_max_str_digits(0)


def run(cmd):
    result = subprocess.run(cmd, capture_output=True, text=True)
    lines = (result.stdout + result.stderr).strip().splitlines()
    if result.returncode != 0 or not lines:
        raise RuntimeError(f"failed: {cmd}: {lines[-1:] if lines else ''}")
    record = [line for line in lines if line.startswith("{")]
    return lines[0].strip(), (json.loads(record[-1]) if record else {})


def machin_digits(count):
    def arctan_inverse(x, unity):
        total = term = unity // x
        square, n, sign = x * x, 1, -1
        while term:
            term //= square
            n += 2
            total += sign * (term // n)
            sign = -sign
        return total
    unity = 10 ** (count + 40)
    return str(4 * (4 * arctan_inverse(5, unity) - arctan_inverse(239, unity)))[1:count + 13]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--direct", required=True)
    parser.add_argument("--chudnovsky", required=True)
    parser.add_argument("--direct-flint", default="")
    parser.add_argument("--pi-flint", default="")
    parser.add_argument("--out", required=True)
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--positions", default="1000000,10000000")
    parser.add_argument("--large", default="", help="positions timed once per configuration")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--skip-validation", action="store_true")
    args = parser.parse_args()
    direct, chud, threads = args.direct, args.chudnovsky, args.threads
    depth = max(1, (threads - 1).bit_length())

    report = {
        "date": datetime.date.today().isoformat(),
        "machine": {"platform": platform.platform(), "logical_cpus": os.cpu_count()},
        "protocol": "interleaved runs; wall time reported by each program; minimum and median over repeats",
        "note": ("The GMP Chudnovsky reference is a plain binary splitting written for this test; "
                 "it has no prime-factor sharing. In the GMP runs threads act at the task level "
                 "and multiplications stay single-threaded. The FLINT reference is the library's "
                 "own arb_const_pi and its time excludes cutting out the window. None of these "
                 "is y-cruncher."),
        "validation": {},
        "timings": [],
    }

    if not args.skip_validation:
        limit = 30000
        digits = machin_digits(limit)
        random.seed(20261201)
        positions = list(range(1, 301)) + sorted(random.sample(range(301, limit), 200))
        modes = [[], ["--finish-nodes=4"], [f"--threads={min(threads, 8)}", "--finish-nodes=8"]]
        binaries = [direct] + ([args.direct_flint] if args.direct_flint else [])
        mismatches, checked, self_ok = [], 0, True
        for binary in binaries:
            for index, position in enumerate(positions):
                mode = modes[index % len(modes)]
                got, _ = run([binary, str(position)] + mode)
                checked += 1
                if got != digits[position - 1:position + 11]:
                    mismatches.append({"binary": binary, "position": position, "mode": mode, "got": got})
            self_tests = subprocess.run([binary, "--selftest"], capture_output=True, text=True)
            self_ok = self_ok and self_tests.returncode == 0 and self_tests.stdout.count("PASS") >= 3
        report["validation"] = {
            "binaries": binaries,
            "independent_digit_checks": checked,
            "mismatches": mismatches,
            "selftest_pass": self_ok,
        }
        print("validation:", checked, "positions,", len(mismatches), "mismatches; selftest",
              report["validation"]["selftest_pass"], flush=True)
        if mismatches:
            json.dump(report, open(args.out, "w"), indent=1)
            sys.exit(1)

    def configurations(position, with_legacy):
        n = str(position)
        table = [
            ("chudnovsky, 1 thread", [chud, n, "0"]),
            ("direct, 1 thread", [direct, n, "--timing"]),
            (f"chudnovsky, {threads} tasks", [chud, n, str(depth)]),
            (f"direct, {threads} threads, 8 pieces", [direct, n, "--timing", f"--threads={threads}", "--finish-nodes=8"]),
            (f"direct, {threads} threads, 16 pieces", [direct, n, "--timing", f"--threads={threads}", "--finish-nodes=16"]),
        ]
        if with_legacy:
            table.insert(2, ("original engine path (--legacy), 1 thread", [direct, n, "--timing", "--legacy"]))
        if args.direct_flint and args.pi_flint:
            flint = args.direct_flint
            table += [
                ("flint pi (arb_const_pi), 1 thread", [args.pi_flint, n, "1"]),
                ("direct on flint, 1 thread", [flint, n, "--timing"]),
                (f"flint pi (arb_const_pi), {threads} threads", [args.pi_flint, n, str(threads)]),
                (f"direct on flint, {threads} threads, 1 piece", [flint, n, "--timing", f"--threads={threads}"]),
                (f"direct on flint, {threads} threads, 8 pieces", [flint, n, "--timing", f"--threads={threads}", "--finish-nodes=8"]),
            ]
        return table

    def bench(position, repeats, with_legacy):
        table = configurations(position, with_legacy)
        times = {name: [] for name, _ in table}
        windows = set()
        for _ in range(repeats):
            for name, cmd in table:
                window, record = run(cmd)
                windows.add(window)
                times[name].append(record["total"])
        if len(windows) != 1:
            raise RuntimeError(f"programs disagree at {position}: {windows}")
        for name, values in times.items():
            entry = {"position": position, "configuration": name, "window": windows.copy().pop(),
                     "runs": values, "min": min(values), "median": statistics.median(values)}
            report["timings"].append(entry)
            print(f"{position:>11} {name:46s} min {entry['min']:8.3f}  median {entry['median']:8.3f}", flush=True)

    for position in [int(x) for x in args.positions.split(",") if x]:
        bench(position, args.repeats, True)
    for position in [int(x) for x in args.large.split(",") if x]:
        bench(position, 1, False)

    with open(args.out, "w") as handle:
        json.dump(report, handle, indent=1)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
