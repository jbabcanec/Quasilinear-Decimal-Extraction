"""Check an orbit or packets report and summarize paired comparisons with rapid and Kagari."""
import argparse
import hashlib
import json
import re
from datetime import datetime
from itertools import combinations, permutations
from math import isclose, isfinite
from pathlib import Path, PureWindowsPath
from statistics import median


NAMES = ("orbit", "rapid", "decimal")
METRICS = ("compute_ms", "process_ms", "cpu_ms", "peak_MiB", "commit_MiB")


def require(ok, what):
    if not ok:
        raise ValueError(what)


def check_manifest(doc, local):
    files, hashes = doc["files"], doc["sha256"]
    require(files.keys() == hashes.keys() and {*NAMES, "harness"} <= files.keys(), "file manifest")
    require(all(re.fullmatch(r"[a-fA-F0-9]{64}", v) for v in hashes.values()), "SHA-256 syntax")
    require(len({hashes[key].upper() for key in NAMES}) == 3, "expected three distinct binaries")
    if not local:
        return
    root = Path(__file__).resolve().parents[1]
    for key, file in files.items():
        src = root / file
        require(hashlib.sha256(src.read_bytes()).hexdigest().upper() == hashes[key].upper(), str(src))
    print(f"{len(files)} local SHA-256 checks passed")


def check_run(run, name, n, digits, packets):
    require(run["binary_key"] == name, "binary selection")
    require(run["digits"] == digits, "different digits")
    require(run["affinity"] == "0xFFFF" and run["priority"] == "Normal"
            and run["policy_samples"] > 0 and run["omp_num_threads"] == "1", "resources")
    require(all(isfinite(run[m]) for m in METRICS) and 0 <= run["compute_ms"] < run["process_ms"]
            and min(run["peak_MiB"], run["commit_MiB"]) > 0, "counters")
    require(min(run["user_ms"], run["kernel_ms"]) >= 0
            and isclose(run["cpu_ms"], run["user_ms"] + run["kernel_ms"]), "CPU time")
    if name == "decimal":
        expected = ["pause:-2", "priority:0", "PII:-1", "status:none", "custom", "pi",
                    f"-dec:{n+11}", "-hex:0", "-od:0", "-compress:0", "-verify:0",
                    "-mode:ram", "-TD:16"]
        require(run["args"] == expected and run["worker"] == "19-ZN2 ~ Kagari"
                and run["framework"] == "pushpool" and run["task_decomposition"] == 16
                and run["logical_cpus"] == '["0-15"]', "Kagari settings")
        require(run["algorithm"] == "Chudnovsky" and run["mode"] == "ram"
                and run["decimal_places"] == n + 11 and 0 <= run["pi_ms"] <= run["compute_ms"]
                and all(run[k] is False for k in ("hex_enabled", "digit_files", "output_verify")),
                "Kagari computation and output")
        require(isclose(run["compute_ms"], 1000 * float(run["displayed_seconds"])),
                "Kagari printed total")
    else:
        expected = [str(n), "--threads=16", "--timing"]
        s = run["stats"]
        require(run["args"] == expected and s["engine"] == name
                and s["certified"] is True and s["threads"] == 16 and s["N"] == n, "extractor mode")
        if name == "orbit":
            require((s.get("variant") == "packets") if packets else ("variant" not in s),
                    "candidate variant inconsistent with executable")
        require(0 < s["total"] and isclose(run["compute_ms"], 1000 * s["total"]), "internal timing")


def summarize(point, packets):
    n, trials, digits = point["N"], point["trials"], point["digits"]
    require(len(digits) == 12 and digits.isascii() and digits.isdigit(), "decimal window")
    require(len(trials) == 6 and {tuple(t["order"]) for t in trials} == set(permutations(NAMES)),
            "unbalanced trial order")
    starts = []
    for i, trial in enumerate(trials, 1):
        require(trial["round"] == i, "round label")
        for name in trial["order"]:
            check_run(trial[name], name, n, digits, packets)
            starts.append(datetime.fromisoformat(trial[name]["started_utc"].replace("Z", "+00:00")))
        for a, b in combinations(NAMES, 2):
            delta = trial[a]["compute_ms"] - trial[b]["compute_ms"]
            require(isclose(trial[f"{a}_minus_{b}_ms"], delta, abs_tol=1e-9), "time difference")
    require(all(a < b for a, b in zip(starts, starts[1:])), "order disagrees with process start times")
    first = "packets" if packets else "orbit"
    print(f"{n:,} -> {digits}, {first} / rapid / Kagari")
    for name in NAMES:
        summary = point["summary"][name]
        require(summary["samples"] == 6, "sample count")
        metrics = METRICS + ("user_ms", "kernel_ms")
        if name == "decimal":
            metrics += ("pi_ms", "inside_wall_ms")
        for metric in metrics:
            values = [t[name][metric] for t in trials]
            for fn in (min, median, max):
                key = fn.__name__ + "_" + metric
                require(isclose(summary[key], fn(values)), f"{name} {key}")
    for metric in METRICS:
        series = {k: [t[k][metric] for t in trials] for k in NAMES}
        print(metric, " / ".join(f"{median(series[k]):.3f}" for k in NAMES))
        for a, b in combinations(NAMES, 2):
            x, y = series[a], series[b]
            wins = sum(u < v for u, v in zip(x, y))
            ties = sum(u == v for u, v in zip(x, y))
            change = f"{100*(median(x)/median(y)-1):+.2f}%" if median(y) else "undefined"
            print(f"  {first if a == 'orbit' else a} vs {b}  {wins}/6 wins, {ties} ties, median change {change}")
    print("compute trials (ms)")
    for trial in trials:
        print(trial["round"], " ".join(f"{trial[k]['compute_ms']:.2f}" for k in NAMES))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, nargs="?",
                        default=Path(__file__).with_name("orbit_2026-12-14.json"))
    parser.add_argument("--hashes", action="store_true", help="check files on the benchmark machine")
    args = parser.parse_args()
    doc = json.loads(args.report.read_text(encoding="utf-8"))
    check_manifest(doc, args.hashes)
    require(doc["tasks"] == doc["logical_processors"] == 16, "task count")
    require(doc["affinity"] == doc["system_mask"] == "0xFFFF", "CPU selection")
    require(doc["priority"] == "Normal" and doc["rest_seconds_before_each"] == 0.5
            and doc["omp_num_threads"] == "1", "conditions")
    require(doc["rounds"] == 6 and doc["runs"], "batch")
    binary = PureWindowsPath(doc["files"]["orbit"]).name.lower()
    require(binary in ("extract_orbit.exe", "extract_packets.exe"), "unknown candidate executable")
    print("Kagari totals use displayed precision. Windows CPU times are quantized.")
    for point in doc["runs"]:
        summarize(point, binary == "extract_packets.exe")


if __name__ == "__main__":
    main()
