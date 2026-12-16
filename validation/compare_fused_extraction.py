"""Check and time the two direct decimal-window engines. No prefix computation.

Run from the project root after building the four binaries listed below.
Use --large-repeats 0 to omit the memory-intensive 100 million comparison.
"""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import re
import statistics
import subprocess

BINS = {
    "three": "extract_fused_flint.exe", "bbp": "extract_bbp_fused_flint.exe",
    "three_gmp": "extract_fused.exe", "bbp_gmp": "extract_bbp_fused.exe",
}
SOURCES = [
    "decimal_extract_three_term.cpp", "decimal_extract_weighted_bbp_direct.cpp",
    "decimal_extract_fused_core.hpp", "decimal_extract_workers.hpp",
    "decimal_extract_direct_words.hpp", "validation/compare_fused_extraction.py",
]
# Archived windows in validation/three_term_2026-12-01.json. Only comparisons
# use these. Neither engine receives the expected output.
KNOWN = {1: "141592653589", 10**6: "130927562832",
         10**7: "725915133612", 10**8: "221505880957"}


def hashes():
    return {p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
            for p in [*SOURCES, *BINS.values()]}


def extract(engine, n, args):
    cmd = [str(Path(BINS[engine]).resolve()), str(n), "--timing", *args]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(f"{cmd} failed ({p.returncode}) {p.stderr[-512:]}")
    window = p.stdout.strip()
    record = json.loads(p.stderr)
    if (not re.fullmatch(r"[0-9]{12}", window) or record["N"] != n
            or not record["certified"] or record["total"] <= 0
            or ("--classic" in args) == record["engine"].endswith("-fused")
            or (n in KNOWN and KNOWN[n] != window)):
        raise ValueError((cmd, window, record))
    return window, record


def validate():
    tests = {}
    for engine, binary in BINS.items():
        out = subprocess.check_output([str(Path(binary).resolve()), "--selftest"], text=True)
        tests[engine] = json.loads(out)
        if tests[engine]["selftest"] != "PASS":
            raise ValueError(tests)
    rng = random.Random(20261214)
    positions = [1, 2, 5, 11, 17, 99, 128, 255, 256, 257, 625, 1024, 2049,
                 4095, 8192, 30001, 65537, 99991] + rng.sample(range(300, 25000), 22)
    cases = []
    for i,n in enumerate(positions):
        mode = i % 5
        common = [[], ["--guard=8"], ["--threads=4", "--finish-nodes=3"],
                  ["--scalar-words", "--guard=129"], ["--guard=1088"]][mode]
        windows = set()
        passes = []
        for engine in BINS:
            extra = []
            if mode == 2:
                extra = (["--block=83"] if engine.startswith("bbp") else
                         ["--block5=173", "--block41=113", "--block99=55"])
            w,rec = extract(engine, n, common+extra)
            if mode == 1 and rec["passes"] < 2:
                raise ValueError("failed to exercise guard retry")
            windows.add(w)
            passes.append(rec["passes"])
        if len(windows) != 1:
            raise ValueError((n, windows))
        cases.append({"position": n, "mode": mode, "window": windows.pop(), "passes": passes})
    return {"selftests": tests, "cross_formula": cases}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--large-repeats", type=int, default=3)
    parser.add_argument("--serial-repeats", type=int, default=3)
    parser.add_argument("--cpu", default=platform.processor())
    opt = parser.parse_args()
    if opt.repeats < 1 or min(opt.large_repeats,opt.serial_repeats) < 0 or opt.threads < 1:
        parser.error("invalid repeat count or thread count")
    report = {
        "date": datetime.date.today().isoformat(),
        "system": {"platform": platform.platform(), "cpu": opt.cpu, "logical_cpus": os.cpu_count()},
        "protocol": ("Direct extraction only, FLINT, fresh sequential processes, "
                     "alternating pair order, median of reported wall seconds. "
                     "Identical 96-bit starting guards and finish limits within a pair. "
                     "The timings exclude process startup. Selftests and cross-checks are untimed."),
        "hashes": hashes(), "checks": validate(), "pairs": [],
    }

    def save():
        opt.out.write_text(json.dumps(report, indent=1)+"\n", encoding="utf-8")

    def compare(engine,n,threads,repeats):
        if not repeats:
            return
        args = [f"--threads={threads}", f"--finish-nodes={min(8,threads)}", "--guard=96"]
        runs = {"classic": [], "fused": []}
        for i in range(repeats):
            order = list(runs)
            if i % 2:
                order.reverse()
            for name in order:
                w,r = extract(engine,n,args+(["--classic"] if name=="classic" else []))
                runs[name].append({"window": w, **r})
        median = {name: statistics.median(r["total"] for r in samples)
                  for name,samples in runs.items()}
        ratio = median["classic"]/median["fused"]
        report["pairs"].append({"engine": engine, "position": n, "options": args,
                                "runs": runs, "medians": median, "speedup": ratio})
        print(engine,n,threads,median,round(ratio,3),"x",flush=True)
        save()

    print("Native selftests and 40 four-way checks passed.", flush=True)
    save()
    for engine in ("three","bbp"):
        compare(engine,10**6,1,opt.serial_repeats)
        for n in (10**6,10**7):
            compare(engine,n,opt.threads,opt.repeats)
    compare("three",10**8,opt.threads,opt.large_repeats)
    if hashes()!=report["hashes"]:
        raise ValueError("Sources or binaries changed during comparison")
    report["hashes_unchanged"] = True
    save()


if __name__ == "__main__":
    main()
