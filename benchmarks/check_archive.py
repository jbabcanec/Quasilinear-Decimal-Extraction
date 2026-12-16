"""Audit the published December archives with the Python standard library only.

Reads files relative to this checkout. No executable, network access, benchmark
or reference computation of pi is used. External inputs retain their hashes
in the manifests but are not distributed or checked here.
"""
from hashlib import sha256
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "validation"
# (one-based position, answer), expected rounds and engine names
GRID = {10_000_000: "725915133612", 31_622_777: "944657636130", 100_000_000: "221505880957"}
BILLION = {10**9: "964388311964"}
DELTA = {"delta", "decimal", "reduced"}


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def local(folder, relative):
    path = (folder / relative.replace("\\", "/")).resolve()
    check(path.is_relative_to(folder), f"unexpected path in report: {relative}")
    return path


def checksum(path, recorded):
    check(sha256(path.read_bytes()).hexdigest() == recorded.lower(), f"SHA-256 mismatch: {path}")


def check_process(folder, engine, sample, digits, n):
    check(sample["status"] == "ok" and sample["exit_code"] == 0, folder)
    check(sample["digits"] == digits and sample["peak_MiB"] > 0, folder)
    paths = sample["raw_sha256"]
    check({"stdout.txt", "stderr.txt"} <= set(paths), folder)
    for rel, digest in paths.items():
        checksum(local(folder, rel), digest)
    out = (folder / "stdout.txt").read_text(encoding="utf-8-sig").strip()
    if engine in ("decimal", "reduced"):
        check(sample["decimal_places"] == n + 11, folder)
        tail = out.split("Last Decimal Digits:", 1)[1].split("Pi", 1)[1].lstrip()
        rows = []
        for row in tail.splitlines():
            if not re.fullmatch(r"[0-9 ]+(?:\s*:\s*[0-9,]+)?\s*", row):
                break
            rows.append(row.split(":")[0].replace(" ", ""))
        check("".join(rows)[-12:] == digits, folder)
        ms = 1000 * float(re.search(r"Total Computation Time:\s+([0-9.]+)", out)[1])
    else:
        check(out == digits, folder)
        err = (folder / "stderr.txt").read_text(encoding="utf-8-sig")
        if engine == "delta":
            stats = json.loads(err)
            check(stats["certified"] and stats["depth"] == 0 and stats["N"] == n, folder)
            ms = 1000 * stats["total"]
        else:
            stats = {k: float(v) for k, v in re.findall(r"([a-z_]+)=([0-9.]+)", err)}
            check((stats["shared_bands"] > 0) == (engine == "shared"), folder)
            ms = stats["compute_ms"]
        check(stats == sample["stats"], folder)
    check(ms > 0 and abs(ms - sample["compute_ms"]) < 1e-6, folder)
    return len(paths)


def audit(name, answers, rounds, engines):
    stem = name + "_2026-12-16"
    record = json.loads((DATA / (stem + ".json")).read_bytes())
    fold = name == "billion_fold"
    check(record["status"] == ("running" if fold else "complete"), stem)
    check(record["rounds"] == rounds and not record.get("changed_inputs"), stem)
    check({b["N"]: b["digits"] for b in record["runs"]} == answers, stem)
    check(len(record["runs"]) == len(answers), stem)
    inputs = processes = files = wins = 0
    for key, value in record["files"].items():
        path = value.replace("\\", "/")
        if path.startswith(("tmp/", "C:/")) or path.lower().endswith((".exe", ".dll")):
            continue
        checksum(local(ROOT, path), record["sha256"][key])
        inputs += 1
    for group in record["runs"]:
        n = group["N"]
        check(len(group["trials"]) == rounds, stem)
        for i, trial in enumerate(group["trials"], 1):
            check(i == trial["round"] and set(trial["order"]) == engines, stem)
            included = engines
            if fold and i == 2:
                check(trial["status"] == "running" and "delta" not in trial
                      and trial["decimal"] == {"status": "running"}, stem)
                included = {"reduced"}  # Only this process completed in round two.
            else:
                check(trial["status"] == "matched", stem)
            for key in sorted(included):
                sample = trial[key]
                folder = local(DATA, sample["raw_dir"])
                check(folder == DATA / (stem + "_raw") / f"n{n}-r{i}-{key}", folder)
                files += check_process(folder, key, sample, answers[n], n)
                processes += 1
            if name == "delta_grid":
                for key in ("decimal", "reduced"):
                    if all(trial["delta"][metric] < trial[key][metric]
                           for metric in ("compute_ms", "peak_MiB")):
                        wins += 1
    if name == "delta_grid":
        check(wins == 24, f"joint time and working-set wins: {wins}")
    print(f"{name}: {processes} completed processes, {files} logs, {inputs} source hashes")
    return processes


if __name__ == "__main__":
    total = audit("delta_grid", GRID, 4, DELTA)
    total += audit("billion", BILLION, 2, DELTA)
    total += audit("billion_fold", BILLION, 2, DELTA)
    total += audit("gaussian_final", {10**6: "130927562832"}, 2, {"band", "shared", "decimal"})
    check(total == 52, "incomplete archives")
    print("Verified 52 archived process results. Fold round two remains incomplete.")
