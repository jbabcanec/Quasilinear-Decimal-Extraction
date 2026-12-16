"""Validate and time the BBP engines (the paper's algorithm) against Chudnovsky and FLINT pi.

Programs, all built on this machine:
  * decimal_extract_weighted_optimized.cpp: the paper's prototype, weighted
    blocks on the BBP formula (one thread, GMP),
  * decimal_extract_weighted_bbp_direct.cpp: the same formula and blocks with
    exact merges, the direct finish, threads, the vector word kernel, and a
    FLINT build,
  * validation/baselines/chudnovsky_gmp_reference.cpp (all digits by a plain
    Chudnovsky binary splitting on GMP),
  * validation/baselines/pi_flint_reference.cpp (FLINT's own arb_const_pi;
    its reported time excludes cutting out the window).

Each direct binary is first checked at 500 positions below 30,000 against
digits computed here from Machin's formula with Python integers, cycling
through one thread, four finished pieces, and eight threads with eight
pieces; its --selftest must pass. Every timed run at a position must print
the same 12-digit window.

Usage (from the repository root, with the MSYS2 ucrt64 bin directory first on PATH):
  python -B validation/compare_bbp_direct.py --out validation/bbp_direct_YYYY-MM-DD.json
"""
import argparse
import datetime
import hashlib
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
    window = [line for line in lines if not line.startswith("{")]
    return window[0].strip(), (json.loads(record[-1]) if record else {})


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


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--paper", default="./extract_weighted_optimized_20261202.exe")
    parser.add_argument("--direct", default="./extract_weighted_bbp_direct.exe")
    parser.add_argument("--direct-flint", default="./extract_weighted_bbp_direct_flint.exe")
    parser.add_argument("--chudnovsky", default="./chudnovsky_gmp_reference.exe")
    parser.add_argument("--pi-flint", default="./pi_flint_reference.exe")
    parser.add_argument("--out", required=True)
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--positions", default="1000000,10000000")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--note", default="")
    args = parser.parse_args()
    threads = args.threads
    depth = max(1, (threads - 1).bit_length())
    binaries = [args.paper, args.direct, args.direct_flint, args.chudnovsky, args.pi_flint]

    report = {
        "date": datetime.date.today().isoformat(),
        "machine": {"platform": platform.platform(), "logical_cpus": os.cpu_count()},
        "protocol": "interleaved runs; wall time reported by each program; minimum and median over repeats",
        "note": args.note,
        "sources": {path: sha256(path) for path in [
            "decimal_extract_weighted_optimized.cpp",
            "decimal_extract_weighted_words.hpp",
            "decimal_extract_weighted_bbp_direct.cpp",
            "validation/baselines/chudnovsky_gmp_reference.cpp",
            "validation/baselines/pi_flint_reference.cpp",
            "validation/compare_bbp_direct.py"]},
        "binaries": {path: sha256(path) for path in binaries},
        "validation": {},
        "timings": [],
    }

    limit = 30000
    digits = machin_digits(limit)
    random.seed(20261202)
    positions = list(range(1, 301)) + sorted(random.sample(range(301, limit), 200))
    modes = [[], ["--finish-nodes=4"], [f"--threads={min(threads, 8)}", "--finish-nodes=8"]]
    mismatches, checked, self_ok = [], 0, True
    for binary in [args.direct, args.direct_flint]:
        for index, position in enumerate(positions):
            mode = modes[index % len(modes)]
            got, _ = run([binary, str(position)] + mode)
            checked += 1
            if got != digits[position - 1:position + 11]:
                mismatches.append({"binary": binary, "position": position, "mode": mode, "got": got})
        self_tests = subprocess.run([binary, "--selftest"], capture_output=True, text=True)
        self_ok = self_ok and self_tests.returncode == 0 and "PASS" in self_tests.stdout
    report["validation"] = {
        "binaries": [args.direct, args.direct_flint],
        "independent_digit_checks": checked,
        "mismatches": mismatches,
        "selftest_pass": self_ok,
    }
    print("validation:", checked, "positions,", len(mismatches), "mismatches; selftest", self_ok, flush=True)
    if mismatches or not self_ok:
        json.dump(report, open(args.out, "w"), indent=1)
        sys.exit(1)

    def configurations(position):
        n = str(position)
        many = [f"--threads={threads}", f"--finish-nodes={threads}"]
        return [
            ("gmp chudnovsky, 1 thread", [args.chudnovsky, n, "0"]),
            ("paper's BBP prototype (gmp), 1 thread", [args.paper, n, "--timing"]),
            ("BBP direct (gmp), 1 thread", [args.direct, n, "--timing"]),
            (f"gmp chudnovsky, {threads} tasks", [args.chudnovsky, n, str(depth)]),
            (f"BBP direct (gmp), {threads} threads", [args.direct, n, "--timing"] + many),
            ("flint pi, 1 thread", [args.pi_flint, n, "1"]),
            ("BBP direct (flint), 1 thread", [args.direct_flint, n, "--timing"]),
            (f"flint pi, {threads} threads", [args.pi_flint, n, str(threads)]),
            (f"BBP direct (flint), {threads} threads", [args.direct_flint, n, "--timing"] + many),
        ]

    def save():
        with open(args.out, "w") as handle:
            json.dump(report, handle, indent=1)

    def bench(position, repeats):
        table = configurations(position)
        times = {name: [] for name, _ in table}
        records = {name: [] for name, _ in table}
        failures = {}
        windows = set()
        for _ in range(repeats):
            for name, cmd in table:
                if name in failures:
                    continue
                try:
                    window, record = run(cmd)
                except RuntimeError as error:
                    failures[name] = str(error)
                    continue
                windows.add(window)
                times[name].append(record["total"])
                records[name].append(record)
        if len(windows) != 1:
            raise RuntimeError(f"programs disagree at {position}: {windows}")
        for name, values in times.items():
            if name in failures:
                report["timings"].append({"position": position, "configuration": name,
                                          "error": failures[name], "runs": values})
                print(f"{position:>11} {name:40s} FAILED: {failures[name][-90:]}", flush=True)
                continue
            entry = {"position": position, "configuration": name, "window": next(iter(windows)),
                     "runs": values, "min": min(values), "median": statistics.median(values)}
            if name.startswith(("paper", "BBP")):
                entry["records"] = records[name]
            report["timings"].append(entry)
            print(f"{position:>11} {name:40s} min {entry['min']:8.3f}  median {entry['median']:8.3f}", flush=True)
        save()

    for position in [int(x) for x in args.positions.split(",") if x]:
        bench(position, args.repeats)

    save()
    print("wrote", args.out)


if __name__ == "__main__":
    main()
