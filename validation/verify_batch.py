"""Validate the single-worker batch report and recompute its medians."""
import argparse
import hashlib
import json
from collections import Counter
from math import isclose
from pathlib import Path
from statistics import median


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", nargs="?", type=Path,
                        default=Path(__file__).with_name("batch_2026-12-14.json"))
    parser.add_argument("--hashes", action="store_true")
    args = parser.parse_args()
    doc = json.loads(args.report.read_text(encoding="utf-8"))
    require(doc["tasks"] == 1 and doc["omp_num_threads"] == "1"
            and doc["rest_seconds_before_each"] == 1 and doc["runs"], "worker settings")
    if args.hashes:
        root = Path(__file__).resolve().parents[1]
        for key, name in doc["files"].items():
            digest = hashlib.sha256((root / name).read_bytes()).hexdigest()
            require(digest.upper() == doc["sha256"][key], name)
        print(f'{len(doc["files"])} local SHA-256 checks passed')
    for point in doc["runs"]:
        n = point["N"]
        trials = point["trials"]
        digits = point["digits"]
        orders = Counter(tuple(t["order"]) for t in trials)
        require(orders == {("batch", "decimal"): 2, ("decimal", "batch"): 2}, "trial order")
        require(len(digits) == 12 and digits.isascii() and digits.isdecimal(), "bad window")
        for i, t in enumerate(trials, 1):
            require(i == t["round"], "round label")
            for key in ("batch", "decimal"):
                sample = t[key]
                require(sample["digits"] == digits and sample["priority"] == "Normal" and
                        sample["affinity"] == doc["affinity"] and sample["omp_num_threads"] == "1"
                        and sample["policy_samples"] > 0, "program settings or answer")
                require(0 < sample["compute_ms"] < sample["process_ms"] and
                        min(sample["peak_MiB"], sample["commit_MiB"]) > 0, "process counters")
            stats = t["batch"]["stats"]
            require(stats["engine"] == "batch" and stats["certified"] and stats["threads"] == 1
                    and stats["N"] == n and stats["max_bits"] <= stats["batch_bits"]
                    and t["batch"]["args"] == [str(n), "--timing"]
                    and isclose(stats["total"] * 1000, t["batch"]["compute_ms"]), "batch")
            require(stats["primes"] == sum(stats[k] for k in ("small", "even", "forward", "reflected")),
                    "prime partition")
            y = t["decimal"]
            require(y["decimal_places"] == n+11 and y["framework"] == "none"
                    and y["task_decomposition"] == 1 and y["mode"] == "ram"
                    and not (y["hex_enabled"] or y["digit_files"] or y["output_verify"]), "Kagari")
        for key in ("batch", "decimal"):
            summary = point["summary"][key]
            for label, value in summary.items():
                if label == "samples":
                    require(value == len(trials), "sample count")
                    continue
                op, counter = label.split("_", 1)
                func = {"min": min, "median": median, "max": max}[op]
                require(isclose(value, func(t[key][counter] for t in trials)), (n, key, label))
            print(n, digits, key, *(round(summary["median_"+m], 3)
                  for m in ("compute_ms", "process_ms", "peak_MiB", "commit_MiB")))


if __name__ == "__main__":
    main()
