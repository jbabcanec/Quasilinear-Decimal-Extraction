"""Recompute paired results from the raw measurements and check local hashes."""
import argparse
import hashlib
import json
from math import isclose
from pathlib import Path
from statistics import median


def require(ok, what):
    if not ok:
        raise ValueError(what)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, nargs="?", default=Path(__file__).with_name("cpu_2026-12-14.json"))
    parser.add_argument("--hashes", action="store_true", help="check every file on the benchmark machine")
    args = parser.parse_args()
    doc = json.loads(args.report.read_text(encoding="utf-8"))
    if args.hashes:
        root = Path(__file__).resolve().parents[1]
        for key, file in doc["files"].items():
            src = root / file
            require(hashlib.sha256(src.read_bytes()).hexdigest().upper() == doc["sha256"][key], str(src))
        print(f'{len(doc["files"])} local SHA-256 checks passed')
    require(doc["tasks"] == doc["logical_processors"] == 16, "task count")
    require(doc["affinity"] == doc["system_mask"] == "0xFFFF", "CPU selection")
    require(doc["priority"] == "Normal" and doc["rest_seconds_before_each"] == 5, "conditions")
    require(doc["pairs"] == 6 and doc["runs"], "batch size")
    for point in doc["runs"]:
        n, trials = point["N"], point["trials"]
        require(len(trials) == 6, "incomplete batch")
        expected = [doc["first"], "decimal" if doc["first"] == "cpu" else "cpu"]
        for i, trial in enumerate(trials):
            require(trial["pair"] == i+1 and trial["order"] == expected, "trial order")
            expected.reverse()
            a, b = trial["cpu"], trial["decimal"]
            require(a["digits"] == b["digits"] == point["digits"] and len(a["digits"]) == 12, "digits")
            for run in (a, b):
                require(run["affinity"] == doc["affinity"] and run["priority"] == "Normal" and run["policy_samples"] > 0, "resources")
                require(0 < run["compute_ms"] < run["process_ms"] and run["peak_MiB"] > 0, "counters")
            s = a["stats"]
            require(s["engine"] == "cpu" and s["certified"] and s["threads"] == 16 and s["N"] == n, "candidate")
            require(isclose(a["compute_ms"], 1000*s["total"]), "internal timing")
            require(f"-dec:{n+11}" in b["args"] and b["framework"] == "pushpool" and b["task_decomposition"] == 16, "Kagari settings")
            require(b["logical_cpus"] == '["0-15"]' and b["pi_ms"] <= b["compute_ms"], "Kagari CPUs and conversion")
            require(isclose(trial["compute_difference_ms"], a["compute_ms"]-b["compute_ms"]), "difference")
        print(f'{n:,} -> {point["digits"]}')
        for metric in ("compute_ms", "process_ms", "cpu_ms", "peak_MiB", "commit_MiB"):
            a, b = [[t[k][metric] for t in trials] for k in ("cpu", "decimal")]
            for k, values in (("cpu", a), ("decimal", b)):
                for fn in (min, median, max):
                    reported = point["summary"][k][fn.__name__ + "_" + metric]
                    require(isclose(reported, fn(values)), f"{k} {metric} summary")
            print(f"{metric}: {median(a):.3f} vs {median(b):.3f}, "
                  f"reduction {100*(1-median(a)/median(b)):.2f}%, "
                  f"lower in {sum(x<y for x,y in zip(a,b))}/{len(a)} pairs")
        print("paired time saved (ms)", [round(-t["compute_difference_ms"], 2) for t in trials])


if __name__ == "__main__":
    main()
