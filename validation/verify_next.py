"""Recompute paired results from the raw measurements and check local hashes."""
import argparse
import hashlib
import json
from math import isclose
from pathlib import Path
from statistics import median
from itertools import permutations


def require(ok, what):
    if not ok:
        raise ValueError(what)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, nargs="?", default=Path(__file__).with_name("next_2026-12-14.json"))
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
    require(doc["rounds"] == 6 and doc["runs"] and doc["baseline_hashes_verified"] >= 25, "batch")
    names = ("next", "cpu", "decimal")
    for point in doc["runs"]:
        n, trials = point["N"], point["trials"]
        require(len(trials) == 6 and {tuple(t["order"]) for t in trials} == set(permutations(names)), "unbalanced trial order")
        for i, trial in enumerate(trials):
            require(trial["round"] == i+1, "round label")
            for k in names:
                run = trial[k]
                require(run["digits"] == point["digits"] and len(run["digits"]) == 12, "digits")
                require(run["affinity"] == doc["affinity"] and run["priority"] == "Normal" and run["policy_samples"] > 0, "resources")
                require(0 < run["compute_ms"] < run["process_ms"] and run["peak_MiB"] > 0, "counters")
                if k == "decimal":
                    require(f"-dec:{n+11}" in run["args"] and run["framework"] == "pushpool" and run["task_decomposition"] == 16, "Kagari settings")
                    require(run["logical_cpus"] == '["0-15"]' and run["pi_ms"] <= run["compute_ms"], "Kagari CPUs and conversion")
                else:
                    s = run["stats"]
                    require(s["engine"] == k and s["certified"] and s["threads"] == 16 and s["N"] == n, "candidate")
                    require(isclose(run["compute_ms"], 1000*s["total"]), "internal timing")
            for first, second in (("next","cpu"),("next","decimal"),("cpu","decimal")):
                require(isclose(trial[first+"_minus_"+second+"_ms"], trial[first]["compute_ms"] - trial[second]["compute_ms"]), "time difference")
        print(f'{n:,} -> {point["digits"]}, new / previous / Kagari')
        for metric in ("compute_ms", "process_ms", "cpu_ms", "peak_MiB", "commit_MiB"):
            series = [[t[k][metric] for t in trials] for k in names]
            for k, values in zip(names, series):
                for fn in (min, median, max):
                    reported = point["summary"][k][fn.__name__ + "_" + metric]
                    require(isclose(reported, fn(values)), f"{k} {metric} summary")
            print(metric, " / ".join(f"{median(a):.3f}" for a in series))
            if metric.endswith("_ms"):
                for name, other in zip(names[1:],series[1:]):
                    a=series[0]
                    wins=sum(x<y for x,y in zip(a,other))
                    print(f"  vs {name}  {100*(1-median(a)/median(other)):.2f}% less, {wins}/6 wins, "
                          f"fastest opposing minus slowest new {min(other)-max(a):.3f} ms")
        print("compute trials (ms)")
        for t in trials:
            print(t["round"], " ".join(f"{t[k]['compute_ms']:.2f}" for k in names))


if __name__ == "__main__":
    main()
