"""Compare pinned public decimal extractors on one logical processor.

The manifest records exact build/run argv and sources; no shell is used.
References and compilation are outside timed extraction. Reports are exclusive.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import ctypes
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def invoke(command, env, timeout, cwd=ROOT, stdin=None):
    start = time.perf_counter()
    try:
        p = subprocess.run(command, cwd=cwd, env=env, input=stdin, capture_output=True,
                           encoding="utf-8", errors="replace", timeout=timeout)
        return dict(command=command, cwd=str(cwd), stdin=stdin, stdout=p.stdout,
                    stderr=p.stderr, returncode=p.returncode, timed_out=False,
                    wall_seconds=time.perf_counter() - start)
    except subprocess.TimeoutExpired as e:
        def decode(x):
            return x.decode("utf-8", "replace") if isinstance(x, bytes) else x or ""
        return dict(command=command, cwd=str(cwd), stdin=stdin, stdout=decode(e.stdout),
                    stderr=decode(e.stderr), returncode=None, timed_out=True,
                    wall_seconds=time.perf_counter() - start)


def pin_cpu(requested):
    if os.name == "nt":
        k = ctypes.WinDLL("kernel32", use_last_error=True)
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.GetProcessAffinityMask.argtypes = [ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_size_t), ctypes.POINTER(ctypes.c_size_t)]
        k.SetProcessAffinityMask.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
        handle = k.GetCurrentProcess()
        before, system = ctypes.c_size_t(), ctypes.c_size_t()
        if not k.GetProcessAffinityMask(handle, ctypes.byref(before), ctypes.byref(system)):
            raise ctypes.WinError(ctypes.get_last_error())
        allowed = [i for i in range(8 * ctypes.sizeof(ctypes.c_size_t)) if before.value & (1 << i)]
        cpu = requested if requested is not None else (2 if 2 in allowed else allowed[0])
        if cpu not in allowed or not k.SetProcessAffinityMask(handle, 1 << cpu):
            raise RuntimeError(f"Cannot select logical processor {cpu}; allowed={allowed}")
        actual, unused = ctypes.c_size_t(), ctypes.c_size_t()
        if not k.GetProcessAffinityMask(handle, ctypes.byref(actual), ctypes.byref(unused)) or actual.value != 1 << cpu:
            raise RuntimeError("Single-processor affinity verification failed")
        return dict(logical_processor=cpu, previous_mask=before.value, mask=actual.value,
                    method="Windows parent process affinity, inherited by fresh child processes",
                    parallel_execution_capacity=1)
    allowed = sorted(os.sched_getaffinity(0))
    cpu = requested if requested is not None else allowed[0]
    os.sched_setaffinity(0, {cpu})
    if os.sched_getaffinity(0) != {cpu}:
        raise RuntimeError("Single-processor affinity verification failed")
    return dict(logical_processor=cpu, previous_processors=allowed, parallel_execution_capacity=1)


def main(args):
    output = args.output.resolve()
    output.relative_to(ROOT)
    if output.exists():
        raise FileExistsError(output)
    if args.repeats < 1 or args.timeout <= 0 or len(set(args.positions)) != len(args.positions):
        raise ValueError("Invalid repetitions/timeout or duplicate positions")
    if any(not 51 <= n <= 1000000 for n in args.positions + args.check_positions):
        raise ValueError("Supported positions: 51..1000000")
    manifest_path = args.manifest.resolve()
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    engines = manifest["engines"]
    if args.engines:
        engines = {name: engines[name] for name in args.engines}
    if "weighted" not in engines:
        raise ValueError("Include the current weighted control")
    (ROOT / "tmp").mkdir(exist_ok=True)
    build_dir = Path(tempfile.mkdtemp(prefix="remaining_extractors_", dir=ROOT / "tmp"))
    bindings = dict(root=str(ROOT), build_dir=str(build_dir))

    def expand(value, **extra):
        return value.format(**bindings, **extra)

    def path(value):
        p = Path(expand(value))
        return (ROOT / p).resolve() if not p.is_absolute() else p.resolve()

    base_env = os.environ.copy()
    base_env["PATH"] = manifest["compiler_directory"] + os.pathsep + base_env.get("PATH", "")
    base_env.update(GOMAXPROCS="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    base_env.update({k: expand(v) for k, v in manifest.get("environment", {}).items()})
    tracked = {Path(__file__).resolve(), manifest_path}
    for engine in list(engines.values()) + [manifest["reference"]]:
        tracked.update(path(p) for p in engine["sources"])
        tracked.update(path(p) for p in engine.get("runtime_files", []))
    hashes = {str(p): sha(p) for p in sorted(tracked)}
    report = dict(status="preparing", verified=False, started_utc=now(), manifest=manifest,
                  selected_engines=list(engines), positions=args.positions, check_positions=args.check_positions,
                  repeats=args.repeats, timeout_seconds=args.timeout, command=sys.argv,
                  build_directory=str(build_dir), python=sys.version, os=platform.platform(),
                  processor=platform.processor(), logical_processors=os.cpu_count(),
                  source_sha256_before=hashes, builds=[], checks=[], runs=[], references={}, summary=[],
                  method="Sequential fresh child processes on one inherited logical-CPU affinity; rotating engine order. Wall time includes process/runtime startup and output. Kernel fields are separately labeled. Prechecks warm file caches but each runtime process is fresh. Every completed output checked against MPFR outside the extractor. Timeouts are censored observations, never fabricated medians.",
                  environment={k: base_env[k] for k in ("GOMAXPROCS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")})
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2)

    def save():
        temporary = build_dir / "checkpoint.tmp"
        temporary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        os.replace(temporary, output)

    def progress(phase, **info):
        report.update(status="running", phase=phase, current=info, updated_utc=now())
        save()
        print(json.dumps(dict(phase=phase, **info)), flush=True)

    def environment(engine):
        env = base_env.copy()
        env.update({k: expand(v) for k, v in engine.get("environment", {}).items()})
        return env

    def reference(n):
        if str(n) in report["references"]:
            return report["references"][str(n)]["interval"]["digits"]
        progress("reference", N=n)
        spec = manifest["reference"]
        r = invoke([expand(x, N=n) for x in spec["run"]], environment(spec), args.timeout)
        report["references"][str(n)] = r
        save()
        if r["returncode"] != 0 or r["timed_out"]:
            raise RuntimeError("MPFR reference failed")
        interval = json.loads(r["stdout"])
        if interval.get("N") != n or interval.get("method") != "MPFR directed-rounding enclosure" or not re.fullmatch(r"[0-9]{12}", interval.get("digits", "")):
            raise ValueError("Invalid directed MPFR reference")
        r["interval"] = interval
        save()
        return interval["digits"]

    def run_one(name, n, expected, phase, repeat):
        spec = engines[name]
        progress(phase, engine=name, N=n, repeat=repeat)
        stdin = expand(spec["stdin"], N=n, shift=n-1) if "stdin" in spec else None
        r = dict(engine=name, N=n, repeat=repeat, verified=False,
                 **invoke([expand(x, N=n, shift=n-1) for x in spec["run"]], environment(spec),
                          args.timeout, cwd=path(spec.get("cwd", "{root}")), stdin=stdin))
        report["checks" if phase == "check" else "runs"].append(r)
        if r["timed_out"]:
            r["outcome"] = "timeout"
        elif r["returncode"] != 0:
            r["outcome"] = "execution_error"
        else:
            try:
                stats = json.loads(r["stderr"]) if r["stderr"].strip() else {}
                digits = r["stdout"].strip()
                width = stats[spec["width_field"]] if "width_field" in spec else spec["width"]
                if not isinstance(width, int) or not 1 <= width <= 12 or not re.fullmatch(rf"[0-9]{{{width}}}", digits):
                    raise ValueError("Unexpected output digits or width")
                if name == "weighted" and stats.get("certified") is not True:
                    raise ValueError("Weighted output is not certified")
                r.update(digits=digits, computed_width=width, stats=stats, expected_digits=expected[:width])
                key = spec.get("kernel_field")
                if key is not None:
                    seconds = stats[key]
                    if not isinstance(seconds, (float, int)) or not 0 <= seconds <= r["wall_seconds"]:
                        raise ValueError("Invalid kernel time")
                    r["kernel_seconds"] = seconds
                r["verified"] = digits == expected[:width]
                r["outcome"] = "verified" if r["verified"] else "incorrect_output"
            except (KeyError, ValueError, TypeError) as e:
                r.update(outcome="parse_error", parse_error=str(e))
        save()
        print(json.dumps({k: r[k] for k in ("engine", "N", "repeat", "outcome", "wall_seconds")}), flush=True)
        return r

    try:
        for name, spec in list(engines.items()) + [("mpfr", manifest["reference"])]:
            for directory in spec.get("directories", []):
                target = path(directory)
                target.relative_to(ROOT)
                target.mkdir(parents=True, exist_ok=True)
            for command in spec.get("build", []):
                progress("build", engine=name)
                r = invoke([expand(x) for x in command], environment(spec), max(180, args.timeout), cwd=path(spec.get("build_cwd", "{root}")))
                report["builds"].append(dict(engine=name, **r))
                save()
                if r["returncode"] != 0 or r["timed_out"]:
                    raise RuntimeError(f"Build failed for {name}: {r['stderr'][-2000:]}")
            for artifact in spec.get("artifacts", []):
                p = path(artifact)
                if p.is_dir():
                    tracked.update(x for x in p.rglob("*") if x.is_file())
                else:
                    tracked.add(p)
        if any(sha(Path(p)) != h for p, h in hashes.items()):
            raise RuntimeError("Source or runtime changed during build")
        report["file_sha256_before"] = {str(p): sha(p) for p in sorted(tracked)}
        report["affinity"] = pin_cpu(args.cpu)
        save()
        for n in args.check_positions:
            expected = reference(n)
            for name in engines:
                run_one(name, n, expected, "check", None)
        names = list(engines)
        for index, n in enumerate(args.positions):
            expected = reference(n)
            stopped = set()
            for repeat in range(args.repeats):
                offset = (index + repeat) % len(names)
                for name in names[offset:] + names[:offset]:
                    if name in stopped:
                        continue
                    r = run_one(name, n, expected, "benchmark", repeat)
                    if r["outcome"] in ("timeout", "execution_error", "parse_error", "incorrect_output"):
                        stopped.add(name)
            for name in names:
                rows = [r for r in report["runs"] if r["engine"] == name and r["N"] == n]
                valid = [r for r in rows if r["verified"]]
                summary = dict(engine=name, N=n, attempts=len(rows), verified_samples=len(valid),
                               outcomes=[r["outcome"] for r in rows],
                               computed_widths=sorted({r["computed_width"] for r in valid}))
                if len(valid) == args.repeats:
                    for key in ("wall_seconds", "kernel_seconds"):
                        if all(key in r for r in valid):
                            times = [r[key] for r in valid]
                            summary[key] = dict(median=statistics.median(times), min=min(times), max=max(times))
                report["summary"].append(summary)
            save()
        report["file_sha256_after"] = {str(p): sha(p) for p in sorted(tracked)}
        if report["file_sha256_before"] != report["file_sha256_after"]:
            raise RuntimeError("Tracked source/runtime/artifact changed during comparison")
        control = [r for r in report["checks"] + report["runs"] if r["engine"] == "weighted"]
        if not control or not all(r["verified"] for r in control):
            raise RuntimeError("Current weighted control did not verify on every attempted case")
        report.update(status="complete", verified=all(r["verified"] for r in report["checks"] + report["runs"]),
                      control_verified=True, completed_utc=now())
        save()
        print(json.dumps(dict(status="COMPLETE", output=str(output), summary=report["summary"])), flush=True)
    except BaseException as e:
        report.update(status="failed", error=f"{type(e).__name__}: {e}", completed_utc=now())
        save()
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--positions", type=int, nargs="+", default=[1000, 10000, 100000])
    parser.add_argument("--check-positions", type=int, nargs="*", default=[54, 71, 1001, 9999])
    parser.add_argument("--engines", nargs="+")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--timeout", type=float, default=180)
    parser.add_argument("--cpu", type=int)
    main(parser.parse_args())
