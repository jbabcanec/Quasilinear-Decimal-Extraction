"""Fresh-build single-threaded weighted Machin versus original Gourdon pidec.

Example: python -B validation/compare_weighted_pidec.py --output validation/pidec_new.json
Original source and the exact portability/output-diagnostic transformation are
preserved in validation/baselines. Requires GNU C++, GMP, MPFR and Python stdlib.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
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
BASE = ROOT / "validation/baselines"
ENGINES = ("weighted", "gourdon_pidec_original")
ORIGINAL_SHA = "d689bcd24d433afb268b58e91743017b606912223d0862d5a4fe7c26eabbdeb6"
DEFAULT_CHECKS = [51, 52, 100, 101, 1000, 1001, 1234, 9999]


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dependencies(path, found):
    path = path.resolve()
    if path in found:
        return
    found.add(path)
    for name in re.findall(r'^\s*#\s*include\s*"([^"]+)"', path.read_text(encoding="utf-8"), re.M):
        dependencies(path.parent / name, found)


def invoke(command, env, timeout, stdin=None):
    started = time.perf_counter()
    try:
        result = subprocess.run(command, cwd=ROOT, env=env, input=stdin,
                                capture_output=True, text=True, encoding="utf-8",
                                errors="replace", timeout=timeout)
        return dict(command=command, stdin=stdin, stdout=result.stdout, stderr=result.stderr,
                    returncode=result.returncode, timed_out=False,
                    wall_seconds=time.perf_counter() - started)
    except subprocess.TimeoutExpired as error:
        def decode(value):
            return value.decode("utf-8", "replace") if isinstance(value, bytes) else value or ""
        return dict(command=command, stdin=stdin, stdout=decode(error.stdout), stderr=decode(error.stderr),
                    returncode=None, timed_out=True, wall_seconds=time.perf_counter() - started)


def require_success(result):
    if result["timed_out"] or result["returncode"] != 0:
        raise RuntimeError(f"Command failed or timed out: {result['command']}; {result['stderr'][-2000:]}")


def read_provenance():
    provenance_path = BASE / "gourdon_pidec_original.provenance.json"
    provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
    original = BASE / "gourdon_pidec_original.cpp"
    portable = BASE / "gourdon_pidec_portable.cpp"
    if sha(original) != ORIGINAL_SHA or provenance["original_sha256"] != ORIGINAL_SHA:
        raise ValueError("Original pidec bytes differ from the retrieved source")
    reconstructed = original.read_bytes()
    if len(provenance["transformations"]) != 3:
        raise ValueError("Expected exactly three documented portability/output changes")
    for change in provenance["transformations"]:
        before, after = change["from"].encode("ascii"), change["to"].encode("ascii")
        if reconstructed.count(before) != 1:
            raise ValueError("Portability transformation does not have exactly one match")
        reconstructed = reconstructed.replace(before, after)
    if reconstructed != portable.read_bytes() or sha(portable) != provenance["portable_sha256"]:
        raise ValueError("Portable source does not match the exact documented transformation")
    return provenance, provenance_path, original, portable


def parse_digits(record):
    if record["engine"] == "weighted":
        digits = record["stdout"].strip()
        if not re.fullmatch(r"[0-9]{12}", digits):
            raise ValueError("Unexpected weighted output")
        record["engine_stats"] = json.loads(record["stderr"])
        if record["engine_stats"].get("certified") is not True:
            raise ValueError("Weighted result was not certified")
        return digits, 12
    match = re.fullmatch(r"PIDEC_WIDTH_SCALE=(10{1,9})\s*", record["stderr"])
    if not match:
        raise ValueError("Missing or invalid original pidec output-width diagnostic")
    width = len(match[1]) - 1
    values = re.findall(r"^Digits of pi after n-th decimal digit : ([0-9]+)\s*$", record["stdout"], re.M)
    if len(values) != 1 or len(values[0]) > width:
        raise ValueError("Unexpected original pidec digit output")
    return values[0].zfill(width), width


def benchmark(args):
    output = args.output.expanduser().resolve()
    output.relative_to(ROOT)
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite report: {output}")
    if args.repeats < 1 or args.timeout <= 0:
        raise ValueError("Use repeats>=1 and timeout>0")
    all_positions = args.check_positions + ([] if args.check_only else args.positions)
    if not all_positions or any(not 51 <= n <= 1000000 for n in all_positions):
        raise ValueError("Every position must be in 51..1000000 (conservative comparison range)")
    if len(set(args.positions)) != len(args.positions) or len(set(args.check_positions)) != len(args.check_positions):
        raise ValueError("Duplicate benchmark or check positions are not allowed")
    compiler_dir = args.compiler_dir.expanduser().resolve()
    env = os.environ.copy()
    env["PATH"] = str(compiler_dir) + os.pathsep + env.get("PATH", "")
    gxx = str(compiler_dir / ("g++.exe" if os.name == "nt" else "g++"))
    provenance, provenance_path, original, portable = read_provenance()
    sources = {"weighted": ROOT / "decimal_extract_weighted_machin.cpp",
               "gourdon_pidec_original": portable,
               "mpfr": ROOT / "validation/mpfr_window_interval.cpp"}
    tracked = {Path(__file__).resolve(), provenance_path, original}
    for source in sources.values():
        dependencies(source, tracked)
    source_hashes = {str(path): sha(path) for path in sorted(tracked)}
    output.parent.mkdir(parents=True, exist_ok=True)
    report = dict(status="preparing", verified=False, started_utc=now(), current_engine=None,
                  command=sys.argv, positions=[] if args.check_only else args.positions,
                  check_positions=args.check_positions, repeats=args.repeats,
                  check_only=args.check_only, timeout_seconds=args.timeout,
                  weighted_width=12, pidec_width="original adaptive 1..9",
                  provenance=provenance, source_sha256_before=source_hashes,
                  method="Fresh builds; sequential fresh processes; alternating engine order; process wall time includes startup, input and output. Correctness checks precede samples and constitute warm-up workloads. MPFR directed-rounding references run outside timed samples.",
                  scope="Original Gourdon pidec with exactly two portability edits and one output-width diagnostic; all original numerical arithmetic and adaptive width unchanged. Weighted uses serial engine, guard=192. Every returned digit is independently checked.",
                  python=sys.version, os=platform.platform(),
                  hardware=dict(processor=platform.processor(), machine=platform.machine(), logical_processors=os.cpu_count()),
                  compiler_directory=str(compiler_dir), builds=[], checks=[], runs=[], references={}, summary=[])
    with output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
    (ROOT / "tmp").mkdir(exist_ok=True)
    build_dir = Path(tempfile.mkdtemp(prefix="weighted_pidec_", dir=ROOT / "tmp"))

    def save():
        temporary = build_dir / "report_checkpoint.tmp"
        temporary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        os.replace(temporary, output)

    def progress(phase, engine=None, **extra):
        report.update(status="running", phase=phase, current_engine=engine, current=extra, updated_utc=now())
        save()
        print(json.dumps(dict(phase=phase, engine=engine, **extra)), flush=True)

    def reference(position):
        if str(position) in report["references"]:
            return report["references"][str(position)]["interval"]["digits"]
        progress("reference_outside_samples", "mpfr", N=position)
        result = invoke([str(executables["mpfr"]), str(position)], env, args.timeout)
        report["references"][str(position)] = result
        save()
        require_success(result)
        interval = json.loads(result["stdout"])
        if (interval.get("N") != position or interval.get("method") != "MPFR directed-rounding enclosure"
                or not re.fullmatch(r"[0-9]{12}", interval.get("digits", ""))):
            raise ValueError("Unexpected MPFR directed enclosure")
        result["interval"] = interval
        save()
        return interval["digits"]

    def run_one(name, position, expected, phase, repeat=None):
        progress(phase, name, N=position, repeat=repeat)
        command = [str(executables[name])]
        stdin = None
        if name == "weighted":
            command += [str(position), "--timing", "--guard=192"]
        else:
            stdin = str(position - 1) + "\n"
        row = dict(engine=name, N=position, repeat=repeat, verified=False,
                   **invoke(command, env, args.timeout, stdin))
        report["checks" if phase == "correctness_check" else "runs"].append(row)
        save()
        require_success(row)
        digits, width = parse_digits(row)
        row.update(digits=digits, computed_width=width, expected_digits=expected[:width])
        save()
        if digits != expected[:width]:
            raise ValueError(f"MPFR verification failed for {name} at {position}: {digits} != {expected[:width]}")
        row["verified"] = True
        save()
        print(json.dumps(dict(phase=phase, engine=name, N=position, repeat=repeat,
                              wall_seconds=row["wall_seconds"], digits=digits, verified=True)), flush=True)

    try:
        report["build_directory"] = str(build_dir)
        report["compiler"] = invoke([gxx, "--version"], env, args.timeout)
        require_success(report["compiler"])
        executables = {name: build_dir / (name + (".exe" if os.name == "nt" else "")) for name in sources}
        common = ["-O3", "-march=native", "-fwrapv", "-ffp-contract=off", "-std=c++17"]
        for name, source in sources.items():
            libraries = {"weighted": ["-lgmpxx", "-lgmp"], "gourdon_pidec_original": [],
                         "mpfr": ["-lmpfr", "-lgmpxx", "-lgmp"]}[name]
            progress("build", name)
            result = invoke([gxx, *common, str(source), *libraries, "-o", str(executables[name])], env, args.timeout)
            report["builds"].append(dict(engine=name, **result))
            save()
            require_success(result)
        if any(sha(Path(path)) != value for path, value in source_hashes.items()):
            raise RuntimeError("A source changed during compilation")
        tracked.update(executables.values())
        report["file_sha256_before"] = {str(path): sha(path) for path in sorted(tracked)}
        for position in args.check_positions:
            expected = reference(position)
            for name in ENGINES:
                run_one(name, position, expected, "correctness_check")
        report["correctness_checks_passed"] = True
        save()
        if not args.check_only:
            for index, position in enumerate(args.positions):
                expected = reference(position)
                for repeat in range(args.repeats):
                    offset = (index + repeat) % len(ENGINES)
                    for name in ENGINES[offset:] + ENGINES[:offset]:
                        run_one(name, position, expected, "benchmark", repeat)
                for name in ENGINES:
                    samples = [row for row in report["runs"] if row["engine"] == name and row["N"] == position]
                    times = [row["wall_seconds"] for row in samples]
                    report["summary"].append(dict(engine=name, N=position, repeats=len(samples), verified=True,
                        computed_widths=sorted(set(row["computed_width"] for row in samples)),
                        wall_median=statistics.median(times), wall_min=min(times), wall_max=max(times)))
                save()
        report["file_sha256_after"] = {str(path): sha(path) for path in sorted(tracked)}
        if report["file_sha256_before"] != report["file_sha256_after"]:
            raise RuntimeError("A tracked source or executable changed during the comparison")
        report.update(status="complete", verified=True, current_engine=None, completed_utc=now())
        save()
        print(json.dumps(dict(status="PASS", output=str(output), summary=report["summary"])), flush=True)
    except BaseException as error:
        report.update(status="failed", error=f"{type(error).__name__}: {error}", completed_utc=now())
        report["file_sha256_after"] = {str(path): sha(path) for path in sorted(tracked) if path.is_file()}
        save()
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--positions", type=int, nargs="+", default=[10000, 100000])
    parser.add_argument("--check-positions", type=int, nargs="*", default=DEFAULT_CHECKS,
                        help="Correctness cases before timing; supply no values to skip them")
    parser.add_argument("--check-only", action="store_true", help="Build and run correctness cases without timed benchmarks")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True, help="New report path within workspace; never overwritten")
    parser.add_argument("--timeout", type=float, default=600)
    parser.add_argument("--compiler-dir", type=Path, default=Path("C:/msys64/ucrt64/bin"))
    benchmark(parser.parse_args())
