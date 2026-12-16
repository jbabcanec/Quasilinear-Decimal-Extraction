"""Fresh-build, serial weighted/Bellard/Gourdon-reimplementation comparison.

Example: python -B validation/compare_weighted_external.py --output validation/external_new.json
Requires GCC/G++, GMP and MPFR; Python uses only its standard library.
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
ENGINES = ("weighted", "bellard", "gourdon_reimplementation")
BELLARD_SHA = "da875ae63345f824d65c5f8cc195d768bd76dde3ff516dc29433c5893349d708"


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


def invoke(command, env, timeout):
    started = time.perf_counter()
    try:
        result = subprocess.run(command, cwd=ROOT, env=env, capture_output=True,
                                text=True, encoding="utf-8", errors="replace", timeout=timeout)
        return dict(command=command, stdout=result.stdout, stderr=result.stderr,
                    returncode=result.returncode, timed_out=False, wall_seconds=time.perf_counter()-started)
    except subprocess.TimeoutExpired as error:
        decode = lambda value: value.decode("utf-8", "replace") if isinstance(value, bytes) else value or ""
        return dict(command=command, stdout=decode(error.stdout), stderr=decode(error.stderr),
                    returncode=None, timed_out=True, wall_seconds=time.perf_counter()-started)


def require_success(result):
    if result["timed_out"] or result["returncode"]:
        raise RuntimeError(f"Command failed or timed out: {result['command']}; {result['stderr'][-2000:]}")


def hardware(env):
    result = dict(processor=platform.processor(), machine=platform.machine(), logical_processors=os.cpu_count())
    if os.name == "nt":
        script = ("$cpu=Get-CimInstance Win32_Processor; $system=Get-CimInstance Win32_ComputerSystem; "
                  "@{cpu=@($cpu|Select-Object Name,NumberOfCores,NumberOfLogicalProcessors,MaxClockSpeed); "
                  "physical_memory_bytes=$system.TotalPhysicalMemory}|ConvertTo-Json -Depth 4 -Compress")
        detail = invoke(["powershell", "-NoProfile", "-Command", script], env, 20)
        if detail["returncode"] == 0:
            result["windows_cim"] = json.loads(detail["stdout"])
    return result


def benchmark(args):
    output = args.output.expanduser().resolve()
    output.relative_to(ROOT)  # All generated artifacts remain in this workspace.
    if output.exists():
        raise FileExistsError(f"Refusing to overwrite report: {output}")
    if args.repeats < 1 or args.timeout <= 0 or any(not 11 <= n <= 1000000 for n in args.positions):
        raise ValueError("Use repeats>=1, timeout>0 and positions in the audited range11..1000000")
    compiler_dir = args.compiler_dir.expanduser().resolve()
    env = os.environ.copy()
    env["PATH"] = str(compiler_dir) + os.pathsep + env.get("PATH", "")
    gcc, gxx = [str(compiler_dir / (name + (".exe" if os.name == "nt" else ""))) for name in ("gcc", "g++")]
    sources = {"weighted": ROOT / "decimal_extract_weighted_machin.cpp", "bellard": BASE / "bellard_pi1.c",
               "gourdon_reimplementation": BASE / "gourdon_window.cpp", "mpfr": ROOT / "validation/mpfr_window_interval.cpp"}
    provenance = json.loads((BASE / "provenance.json").read_text(encoding="utf-8"))
    if sha(sources["bellard"]) != BELLARD_SHA or provenance["bellard"]["sha256"] != BELLARD_SHA:
        raise RuntimeError("Bellard source does not match the unchanged original pi1.c hash")
    if sha(sources["gourdon_reimplementation"]) != provenance["gourdon"]["adapter_sha256"]:
        raise RuntimeError("Gourdon adapter differs from its documented provenance hash")
    tracked = {Path(__file__).resolve(), BASE / "provenance.json", BASE / "README.md"}
    for source in sources.values():
        dependencies(source, tracked)
    source_hashes = {str(path): sha(path) for path in sorted(tracked)}
    output.parent.mkdir(parents=True, exist_ok=True)
    report = dict(status="preparing", verified=False, started_utc=now(), current_engine=None,
                  command=sys.argv, positions=args.positions, repeats=args.repeats, timeout_seconds=args.timeout,
                  comparison_width=9, weighted_width=12, provenance=provenance, source_sha256_before=source_hashes,
                  method="Fresh builds; sequential fresh processes; rotating order; no warm-ups. All comparisons use process wall time, including startup/output. MPFR runs outside timed samples.",
                  scope="Gourdon entry is the documented author reimplementation, not original pidec; cached sieve does not enforce its paper's small-space bound. Bellard and Gourdon produce9digits; certified weighted produces12, all12 verified.",
                  python=sys.version, os=platform.platform(), builds=[], runs=[], references={}, summary=[])
    with output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
    (ROOT / "tmp").mkdir(exist_ok=True)
    build_dir = Path(tempfile.mkdtemp(prefix="weighted_external_", dir=ROOT / "tmp"))

    def save():
        temporary = build_dir / "report_checkpoint.tmp"
        temporary.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        os.replace(temporary, output)

    def progress(phase, engine=None, **extra):
        report.update(status="running", phase=phase, current_engine=engine, current=extra, updated_utc=now())
        save()
        print(json.dumps(dict(phase=phase, engine=engine, **extra)), flush=True)

    try:
        report.update(build_directory=str(build_dir), hardware=hardware(env), compiler_directory=str(compiler_dir))
        report["compiler"] = {}
        for name, executable in (("gcc", gcc), ("g++", gxx)):
            version = invoke([executable, "--version"], env, args.timeout)
            require_success(version)
            report["compiler"][name] = version
        executables = {name: build_dir / (name + ".exe") for name in sources}
        common = ["-O3", "-march=native"]
        for name, source in sources.items():
            flags = ["-std=c17", "-DHAS_LONG_LONG"] if name == "bellard" else ["-std=c++17"]
            libraries = {"weighted": ["-lgmpxx", "-lgmp"], "bellard": ["-lm"],
                         "gourdon_reimplementation": [], "mpfr": ["-lmpfr", "-lgmpxx", "-lgmp"]}[name]
            command = [gcc if name == "bellard" else gxx, *common, *flags, str(source), *libraries, "-o", str(executables[name])]
            progress("build", name)
            result = invoke(command, env, args.timeout)
            report["builds"].append(dict(engine=name, **result)); save(); require_success(result)
        if any(sha(Path(path)) != value for path, value in source_hashes.items()):
            raise RuntimeError("A source changed during compilation")
        tracked.update(executables.values())
        report["file_sha256_before"] = {str(path): sha(path) for path in sorted(tracked)}
        for index, position in enumerate(args.positions):
            for repeat in range(args.repeats):
                offset = (index + repeat) % len(ENGINES)
                for name in ENGINES[offset:] + ENGINES[:offset]:
                    progress("benchmark", name, N=position, repeat=repeat)
                    command = [str(executables[name]), str(position)]
                    if name == "weighted": command += ["--timing", "--guard=192"]
                    record = dict(engine=name, N=position, repeat=repeat, **invoke(command, env, args.timeout))
                    report["runs"].append(record); save(); require_success(record)
                    digits = record["stdout"].strip()
                    if name == "bellard":
                        match = re.fullmatch(r"Decimal digits of pi at position (\d+): (\d{9})", digits)
                        if not match or int(match[1]) != position: raise ValueError("Unexpected Bellard output")
                        digits = match[2]
                    width = 12 if name == "weighted" else 9
                    if not re.fullmatch(rf"[0-9]{{{width}}}", digits): raise ValueError(f"Unexpected {name} digits")
                    record.update(digits=digits, computed_width=width)
                    if name == "weighted":
                        record["engine_stats"] = json.loads(record["stderr"])
                        if not record["engine_stats"].get("certified"): raise ValueError("Weighted result was not certified")
                    save()
                    print(json.dumps(dict(engine=name, N=position, repeat=repeat, wall_seconds=record["wall_seconds"], digits=digits)), flush=True)
            progress("reference_outside_samples", "mpfr", N=position)
            reference = invoke([str(executables["mpfr"]), str(position)], env, args.timeout)
            report["references"][str(position)] = reference; save(); require_success(reference)
            interval = json.loads(reference["stdout"])
            if interval.get("N") != position or interval.get("method") != "MPFR directed-rounding enclosure" or not re.fullmatch(r"[0-9]{12}", interval.get("digits", "")):
                raise ValueError("Unexpected MPFR enclosure output")
            reference["interval"] = interval
            for name in ENGINES:
                samples = [row for row in report["runs"] if row["engine"] == name and row["N"] == position]
                if any(row["digits"] != interval["digits"][:row["computed_width"]] for row in samples):
                    raise ValueError(f"MPFR verification failed for{name} at{position}")
                times = [row["wall_seconds"] for row in samples]
                report["summary"].append(dict(engine=name, N=position, repeats=len(samples), verified=True,
                    computed_width=samples[0]["computed_width"], wall_median=statistics.median(times), wall_min=min(times), wall_max=max(times)))
            save()
        report["file_sha256_after"] = {str(path): sha(path) for path in sorted(tracked)}
        if report["file_sha256_before"] != report["file_sha256_after"]:
            raise RuntimeError("A tracked source or executable changed during the comparison")
        report.update(status="complete", verified=True, current_engine=None, completed_utc=now()); save()
        print(json.dumps(dict(status="PASS", output=str(output), summary=report["summary"])), flush=True)
    except BaseException as error:
        report.update(status="failed", error=f"{type(error).__name__}: {error}", completed_utc=now())
        report["file_sha256_after"] = {str(path): sha(path) for path in sorted(tracked) if path.is_file()}
        save()
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--positions", type=int, nargs="+", default=[10000, 100000])
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True, help="New report path within the workspace; never overwritten")
    parser.add_argument("--timeout", type=float, default=600)
    parser.add_argument("--compiler-dir", type=Path, default=Path("C:/msys64/ucrt64/bin"))
    benchmark(parser.parse_args())
