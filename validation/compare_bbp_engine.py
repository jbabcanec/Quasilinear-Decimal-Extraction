"""Time the paper's BBP weighted-block engine against Chudnovsky and FLINT pi.

Programs, all built on this machine:
  * decimal_extract_weighted_optimized.cpp: the paper's algorithm, weighted
    blocks on the BBP formula (one thread, GMP; it has no threaded or FLINT
    build),
  * validation/baselines/chudnovsky_gmp_reference.cpp (all digits by a plain
    Chudnovsky binary splitting on GMP),
  * validation/baselines/pi_flint_reference.cpp (FLINT's own arb_const_pi;
    its reported time excludes cutting out the window).

Runs are interleaved. Every timed run at a position must print the same
12-digit window; the references compute all digits independently, so a
matching window checks the BBP engine's output.

Usage (from the repository root):
  python -B validation/compare_bbp_engine.py --out validation/bbp_engine_race_YYYY-MM-DD.json
"""
import argparse
import datetime
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys


def run(cmd):
    result = subprocess.run(cmd, capture_output=True, text=True)
    lines = (result.stdout + result.stderr).strip().splitlines()
    if result.returncode != 0 or not lines:
        raise RuntimeError(f"failed: {cmd}: {lines[-1:] if lines else ''}")
    record = [line for line in lines if line.startswith("{")]
    return lines[0].strip(), (json.loads(record[-1]) if record else {})


def sha256(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bbp", default="./extract_weighted_optimized_20261202.exe")
    parser.add_argument("--chudnovsky", default="./chudnovsky_gmp_reference.exe")
    parser.add_argument("--pi-flint", default="./pi_flint_reference.exe")
    parser.add_argument("--out", required=True)
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--positions", default="1000000,10000000")
    parser.add_argument("--large", default="100000000", help="positions timed once per configuration")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--note", default="")
    args = parser.parse_args()
    threads = args.threads
    depth = max(1, (threads - 1).bit_length())

    report = {
        "date": datetime.date.today().isoformat(),
        "machine": {"platform": platform.platform(), "logical_cpus": os.cpu_count()},
        "protocol": "interleaved runs; wall time reported by each program; minimum and median over repeats",
        "note": args.note,
        "sources": {path: sha256(path) for path in [
            "decimal_extract_weighted_optimized.cpp",
            "decimal_extract_weighted_words.hpp",
            "validation/baselines/chudnovsky_gmp_reference.cpp",
            "validation/baselines/pi_flint_reference.cpp",
            "validation/compare_bbp_engine.py"]},
        "binaries": {path: sha256(path) for path in [args.bbp, args.chudnovsky, args.pi_flint]},
        "timings": [],
    }
    self_test = subprocess.run([args.bbp, "--selftest"], capture_output=True, text=True)
    report["bbp_selftest"] = self_test.stdout.strip()
    if self_test.returncode != 0 or "PASS" not in self_test.stdout:
        raise SystemExit("BBP engine selftest failed")

    def configurations(position):
        n = str(position)
        return [
            ("gmp chudnovsky, 1 thread", [args.chudnovsky, n, "0"]),
            ("paper's BBP engine (gmp), 1 thread", [args.bbp, n, "--timing"]),
            (f"gmp chudnovsky, {threads} tasks", [args.chudnovsky, n, str(depth)]),
            ("flint pi, 1 thread", [args.pi_flint, n, "1"]),
            (f"flint pi, {threads} threads", [args.pi_flint, n, str(threads)]),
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
            if name.startswith("paper"):
                entry["records"] = records[name]
            report["timings"].append(entry)
            print(f"{position:>11} {name:40s} min {entry['min']:8.3f}  median {entry['median']:8.3f}", flush=True)
        save()

    for position in [int(x) for x in args.positions.split(",") if x]:
        bench(position, args.repeats)
    for position in [int(x) for x in args.large.split(",") if x]:
        bench(position, 1)

    save()
    print("wrote", args.out)


if __name__ == "__main__":
    main()
