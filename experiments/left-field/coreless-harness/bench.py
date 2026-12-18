#!/usr/bin/env python3
"""Interleaved single-thread timing: coreless harness vs FLINT pi (+ window) vs the repo's
exact-core three-term engine.  CPU time (user+sys) of each child process is taken from
wait4(), so all programs are measured the same way; internal phase timings are kept too.

    python3 bench.py --sizes 100000,1000000,10000000 --reps 7,5,3 --out bench_results.json

The repo engine is built from the (unmodified) repository source into the scratchpad:
    g++ -std=c++17 -march=native -O3 -pthread -DUSE_FLINT decimal_extract_three_term.cpp \
        -lflint -lgmpxx -lgmp -o $SCRATCH/repo3/extract_three_term
"""
import argparse, json, os, statistics, subprocess, sys, time

SCRATCH = "/tmp/claude-0/s/048151319241/scratchpad"
REPO_ENGINE = os.path.join(SCRATCH, "repo3", "extract_three_term")
THREE = ["16/1:5:0:-1", "-4/1:40:-1:-1", "8/1:100:1:-1"]


def run_rusage(cmd):
    t0 = time.time()
    p = subprocess.Popen(["nice", "-n", "10", *cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out = p.stdout.read().decode()
    out += "\n" + p.stderr.read().decode()
    _, status, ru = os.wait4(p.pid, 0)
    p.returncode = status
    return out, ru.ru_utime + ru.ru_stime, time.time() - t0, ru.ru_maxrss


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", default="100000,1000000,10000000")
    ap.add_argument("--reps", default="7,5,3")
    ap.add_argument("--programs", default="flint,coreless,coreless_plain,repo")
    ap.add_argument("--out", default="bench_results.json")
    args = ap.parse_args()
    sizes = [int(x) for x in args.sizes.split(",")]
    reps = [int(x) for x in args.reps.split(",")]
    progs = args.programs.split(",")
    cmds = {
        "flint": lambda N: ["./flint_pi_window", str(N), "12"],
        "coreless": lambda N: ["./coreless", str(N), "12", *THREE, "--json"],
        "coreless_plain": lambda N: ["./coreless", str(N), "12", *THREE, "--json", "--form", "plain"],
        "repo": lambda N: [REPO_ENGINE, str(N), "--threads=1", "--timing"],
    }
    results = []
    for N, R in zip(sizes, reps):
        for rep in range(R):
            for prog in progs:
                out, cpu, wall, rss = run_rusage(cmds[prog](N))
                lines = [l.strip() for l in out.strip().split("\n") if l.strip()]
                js = [l for l in lines if l.startswith("{")]
                rec = dict(N=N, rep=rep, prog=prog, cpu=cpu, wall=wall, maxrss_kb=rss)
                d = json.loads(js[-1])
                if prog == "repo":
                    rec["window"] = [l for l in lines if l.isdigit()][0]
                    rec["internal"] = {k: d[k] for k in ("word", "core", "total")}
                else:
                    rec["window"] = d["window"]; rec["internal"] = d
                results.append(rec)
                print(f"N={N} rep={rep} {prog:15s} cpu={cpu:8.3f}s wall={wall:8.3f}s window={rec['window']}", flush=True)
    with open(args.out, "w") as f:
        json.dump(results, f, indent=1)
    # summary: medians
    print("\nmedian CPU seconds (user+sys of the process)")
    print("N".rjust(10), *[p.rjust(15) for p in progs])
    for N in sizes:
        row = [statistics.median([r["cpu"] for r in results if r["N"] == N and r["prog"] == p]) for p in progs]
        print(str(N).rjust(10), *[f"{v:15.3f}" for v in row])
    wins = {(r["N"], r["window"]) for r in results}
    print("distinct windows per N:", {N: sorted({w for (n, w) in wins if n == N}) for N in sizes})


if __name__ == "__main__":
    main()
