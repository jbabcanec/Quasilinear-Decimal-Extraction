"""Validate and time the three-term extractor against Machin and Chudnovsky.

Programs, all built on this machine:
  * decimal_extract_three_term.cpp, GMP and FLINT builds,
  * decimal_extract_weighted_machin_direct.cpp (Machin's formula), GMP and FLINT builds,
  * validation/baselines/chudnovsky_gmp_reference.cpp (all digits by a plain
    Chudnovsky binary splitting on GMP),
  * validation/baselines/pi_flint_reference.cpp (FLINT's own arb_const_pi;
    its reported time excludes cutting out the window).

Each three-term binary is first checked at 500 positions below 30,000
against digits computed here from Machin's formula with Python integers,
cycling through one thread, four finished pieces, and eight threads with
eight pieces; its --selftest must pass. Every timed run at a position must
print the same 12-digit window.

Usage (from the repository root):
  python -B validation/compare_three_term.py --out validation/three_term_YYYY-MM-DD.json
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


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--three", default="./extract_three_term.exe")
    parser.add_argument("--three-flint", default="./extract_three_term_flint.exe")
    parser.add_argument("--machin", default="./extract_weighted_machin_direct.exe")
    parser.add_argument("--machin-flint", default="./extract_weighted_machin_direct_flint.exe")
    parser.add_argument("--chudnovsky", default="./chudnovsky_gmp_reference.exe")
    parser.add_argument("--pi-flint", default="./pi_flint_reference.exe")
    parser.add_argument("--out", required=True)
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--positions", default="1000000,10000000")
    parser.add_argument("--large", default="100000000", help="positions timed once per configuration")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--note", default="")
    parser.add_argument("--skip-validation", action="store_true")
    args = parser.parse_args()
    threads = args.threads
    depth = max(1, (threads - 1).bit_length())

    report = {
        "date": datetime.date.today().isoformat(),
        "machine": {"platform": platform.platform(), "logical_cpus": os.cpu_count()},
        "protocol": "interleaved runs; wall time reported by each program; minimum and median over repeats",
        "note": args.note,
        "sources": {path: sha256(path) for path in [
            "decimal_extract_three_term.cpp",
            "decimal_extract_weighted_machin_direct.cpp",
            "validation/baselines/chudnovsky_gmp_reference.cpp",
            "validation/baselines/pi_flint_reference.cpp",
            "validation/compare_three_term.py"]},
        "validation": {},
        "timings": [],
    }

    if not args.skip_validation:
        limit = 30000
        digits = machin_digits(limit)
        random.seed(20261202)
        positions = list(range(1, 301)) + sorted(random.sample(range(301, limit), 200))
        modes = [[], ["--finish-nodes=4"], [f"--threads={min(threads, 8)}", "--finish-nodes=8"]]
        mismatches, checked, self_ok = [], 0, True
        for binary in [args.three, args.three_flint]:
            for index, position in enumerate(positions):
                mode = modes[index % len(modes)]
                got, _ = run([binary, str(position)] + mode)
                checked += 1
                if got != digits[position - 1:position + 11]:
                    mismatches.append({"binary": binary, "position": position, "mode": mode, "got": got})
            self_tests = subprocess.run([binary, "--selftest"], capture_output=True, text=True)
            self_ok = self_ok and self_tests.returncode == 0 and "PASS" in self_tests.stdout
        report["validation"] = {
            "binaries": [args.three, args.three_flint],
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
        many = [f"--threads={threads}", "--finish-nodes=8"]
        return [
            ("gmp chudnovsky, 1 thread", [args.chudnovsky, n, "0"]),
            ("gmp machin extractor, 1 thread", [args.machin, n, "--timing"]),
            ("gmp three-term extractor, 1 thread", [args.three, n, "--timing"]),
            (f"gmp chudnovsky, {threads} tasks", [args.chudnovsky, n, str(depth)]),
            (f"gmp machin extractor, {threads} threads", [args.machin, n, "--timing"] + many),
            (f"gmp three-term extractor, {threads} threads", [args.three, n, "--timing"] + many),
            ("flint pi, 1 thread", [args.pi_flint, n, "1"]),
            ("flint machin extractor, 1 thread", [args.machin_flint, n, "--timing"]),
            ("flint three-term extractor, 1 thread", [args.three_flint, n, "--timing"]),
            (f"flint pi, {threads} threads", [args.pi_flint, n, str(threads)]),
            (f"flint machin extractor, {threads} threads", [args.machin_flint, n, "--timing"] + many),
            (f"flint three-term extractor, {threads} threads", [args.three_flint, n, "--timing"] + many),
        ]

    def save():
        with open(args.out, "w") as handle:
            json.dump(report, handle, indent=1)

    def bench(position, repeats):
        # A run that fails (for example when memory runs out) is recorded
        # with its message and that configuration is not repeated.
        table = configurations(position)
        times = {name: [] for name, _ in table}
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
        if len(windows) != 1:
            raise RuntimeError(f"programs disagree at {position}: {windows}")
        for name, values in times.items():
            if name in failures:
                entry = {"position": position, "configuration": name, "error": failures[name], "runs": values}
                report["timings"].append(entry)
                print(f"{position:>11} {name:44s} FAILED: {failures[name][-90:]}", flush=True)
                continue
            entry = {"position": position, "configuration": name, "window": next(iter(windows)),
                     "runs": values, "min": min(values), "median": statistics.median(values)}
            report["timings"].append(entry)
            print(f"{position:>11} {name:44s} min {entry['min']:8.3f}  median {entry['median']:8.3f}", flush=True)
        save()

    for position in [int(x) for x in args.positions.split(",") if x]:
        bench(position, args.repeats)
    for position in [int(x) for x in args.large.split(",") if x]:
        bench(position, 1)

    save()
    print("wrote", args.out)


if __name__ == "__main__":
    main()
