"""Verify the billion-digit Delta and Kagari comparison without rerunning it."""
import argparse
import hashlib
import json
import re
from datetime import datetime
from pathlib import Path

KAGARI = "6C245A9C26D269C5BA3F66D92E91B3ABEA41743727996C29FE5BEE07E290FE01"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def extract(pattern, text):
    match = re.search(pattern, text, re.MULTILINE)
    require(match, f"missing {pattern}")
    return match.group(1).strip()


def check_y(z, stdout, validation, n):
    reduced = z["binary_key"] == "reduced"
    algorithm = "Chudnovsky (1988)" + (" (reduced memory)" if reduced else "")
    require(z["args"] == [
        "pause:-2", "priority:0", "PII:-1", "status:none", "custom", "pi",
        f"-algorithm:{2 if reduced else 0}", f"-dec:{n+11}", "-hex:0", "-od:0", "-compress:0", "-verify:0",
        "-mode:ram", "-TD:16"], "Kagari command")
    for text in (stdout, validation):
        require(int(extract(r"^Decimal Digits:\s+([0-9,]+)$", text).replace(",", "")) == n+11,
                "decimal places")
        require(extract(r"^Algorithm:\s+(.+)$", text) == z["algorithm"] == algorithm, "algorithm")
        require(extract(r"^Total Computation Time:\s+([0-9.]+) seconds", text)
                == z["displayed_seconds"], "Kagari total")
    for pattern in (
            r'^Binary:\s+19-ZN2 ~ Kagari$', rf'DecimalDigits\s*:\s*{n+11}$',
            r'EnableHexDigits\s*:\s*false', r'OutputVerify\s*:\s*false',
            r'Output\s*:\s*\{[^}]*?Framework\s*:\s*"none"', r'^\s*Mode\s*:\s*"ram"',
            r'TaskDecomposition\s*:\s*16$', r'Parallelism\s*:\s*\{[^}]*?Framework\s*:\s*"pushpool"',
            r'LogicalCores\s*:\s*\[\s*"0-15"\s*\]'):
        require(re.search(pattern, validation, re.MULTILINE), f"Kagari setting {pattern}")
    require("Exception Encountered" not in stdout and not re.search(
        r"(?im)^Spot Check:.*(failed|mismatch|incorrect)", stdout), "Kagari error")
    rows = extract(r"^Last Decimal Digits:[ \t]+Pi[ \t]*\n([0-9, :\t\n]+)", stdout)
    last = re.search(r"(?m)^([0-9 \t]+):[ \t]*([0-9,]+)[ \t]*(?:\n([0-9 \t]+))?\Z", rows)
    require(last, "final row label")
    row, label, rest = last.groups("")
    row, rest = "".join(row.split()), "".join(rest.split())
    require(len(row) == 50 and len(rest) == (n+11) % 50
            and int(label.replace(",", "")) == n+11-len(rest), "final decimal row position")
    require((row + rest)[-12:] == z["digits"], "Kagari stdout digits")
    for key, label in (("compute_ms", "Total Computation Time"), ("pi_ms", "Pi"),
                       ("inside_wall_ms", "Start-to-End Wall Time"),
                       ("base_ms", r"Base Converting:\s*\nTime")):
        seconds = float(extract(rf"^{label}:\s+([0-9.]+) seconds", stdout))
        require(abs(seconds * 1000 - z[key]) < 1e-6, f"Kagari {key}")


def check_sample(z, name, n, folder):
    require(z["status"] == "ok" and z["exit_code"] == 0 and z["binary_key"] == name, "process")
    require(z["affinity"] == z["system_mask"] == "0xFFFF" and z["priority"] == "Normal"
            and z["policy_samples"] > 0 and z["omp_num_threads"] == "1", "CPU access")
    require(min(z["process_ms"], z["peak_MiB"], z["commit_MiB"]) > 0
            and abs(z["cpu_ms"] - z["user_ms"] - z["kernel_ms"]) < 1e-6, "process counters")
    hashes = {f.relative_to(folder).as_posix(): sha(f) for f in folder.rglob("*") if f.is_file()}
    require(hashes == {k.replace("\\", "/"): v for k, v in z["raw_sha256"].items()},
            f"changed raw files in {folder}")
    stdout = (folder / "stdout.txt").read_text(encoding="utf-8", errors="replace")
    files = list((folder / "work").iterdir())
    if name == "delta":
        require(not files and z["args"] == [str(n), "--threads=16", "--timing"], "Delta command")
        stats = json.loads((folder / "stderr.txt").read_text(encoding="utf-8"))
        require(stats == z["stats"] and stats["engine"] == name and stats["N"] == n
                and stats["certified"] is True and stats["threads"] == 16
                and stats["depth"] == 0 and stats["passes"] >= 1, "Delta statistics")
        require(stdout.strip() == z["digits"], "Delta stdout digits")
        require(stats["total"] > 0 and abs(1000 * stats["total"] - z["compute_ms"]) < 1e-6,
                "Delta timer")
    else:
        require(len(files) == 1 and re.fullmatch(r"Pi - \d{8}-\d{6}.*\.txt", files[0].name),
                "Kagari validation file")
        check_y(z, stdout, files[0].read_text(encoding="utf-8", errors="replace"), n)


def check_memory(z):
    before, after = z["memory_before"], z["memory_after"]
    for reading in (before, after):
        require(0 <= reading["load_pct"] <= 100
                and 0 <= reading["available_physical_MiB"] <= reading["total_physical_MiB"]
                and 0 <= reading["free_commit_MiB"] <= reading["commit_limit_MiB"]
                and reading["available_commit_MiB"] >= 0, "memory snapshot")
    begin, launch, end = [datetime.fromisoformat(s.replace("Z", "+00:00")).timestamp()
                          for s in (before["utc"], z["started_utc"], after["utc"])]
    # Windows process creation times and UTC readings need not have the
    # same precision. Allow a short clock tick around the launch boundary.
    require(begin - .05 <= launch < end and begin < end, "memory timestamps")
    require(before["free_commit_MiB"] >= 6144 and z["memory_samples"] >= 2
            and z["page_faults"] >= 0
            and abs(z["cpu_seconds"] * 1000 - z["cpu_ms"]) < 1e-6, "launch and CPU counters")
    for key in ("available_physical_MiB", "free_commit_MiB"):
        require(0 <= z["min_" + key] <= min(before[key], after[key]), "sampled minimum")
    require(z["peak_above_initial_available"] == (z["peak_MiB"] > before["available_physical_MiB"])
            and z["low_physical_sample"] == (z["min_available_physical_MiB"] < 1024)
            and z["low_commit_sample"] == (z["min_free_commit_MiB"] < 1024), "pressure flags")


def verify(path):
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    root = Path(__file__).resolve().parents[1]
    require(data["schema"] == "billion-y-v1" and data["min_start_commit_MiB"] == 6144
            and data["status"] == "complete"
            and data["changed_inputs"] == [], "incomplete run")
    require(data["tasks"] == data["logical_processors"] == 16
            and data["affinity"] == data["system_mask"] == "0xFFFF"
            and data["priority"] == "Normal" and data["omp_num_threads"] == "1", "host settings")
    require({"decimal", "delta", "verifier", "harness", "decimal_extract_delta.cpp",
             "build_delta.ps1", "decimal_delta_build.py", "decimal_delta_fft.c",
             "decimal_delta_chain.c", "decimal_delta_tree.hpp", "decimal_delta_finish.hpp",
             "decimal_delta_landen.hpp", "decimal_rapid_leaf.hpp", "decimal_grid_build.py",
             "decimal_billion_build.py", "build_grid.ps1", "build_billion.ps1",
             "tmp/grid_chain.c", "tmp/grid_quotient.c", "tmp/billion_main.cpp",
             "tmp/billion_leaf.hpp"} <= {k.replace("\\", "/") for k in data["files"]}
            and data["files"].keys() == data["sha256"].keys()
            and data["sha256"]["decimal"] == KAGARI, "input manifest")
    for name, rel in data["files"].items():
        source = root / rel.replace("\\", "/")
        require(sha(source) == data["sha256"][name], f"changed input {rel}")
    rounds = data["rounds"]
    groups = data["runs"]
    require(rounds in (2, 4) and len(groups) == 1
            and all(len(g["trials"]) == rounds for g in groups), "round count or positions")
    expected = []
    previous = ""
    for i in range(rounds):
        order = (["delta", "decimal", "reduced"] if i%4 < 2 else ["decimal", "delta", "reduced"])
        if i % 2:
            order.reverse()
        for group in groups:
            n = group["N"]
            trial = group["trials"][i]
            expected.append({"N": n, "round": i+1, "order": order})
            require(n == 1000000000 and re.fullmatch(r"[0-9]{12}", group["digits"])
                    and trial["status"] == "matched" and trial["round"] == i+1
                    and trial["order"] == order, "trial")
            for name in order:
                z = trial[name]
                require(z["digits"] == group["digits"] and z["started_utc"] > previous,
                        "window or start order")
                previous = z["started_utc"]
                rel = f"{path.stem}_raw/n{n}-r{i+1}-{name}"
                require(z["raw_dir"].replace("\\", "/") == rel, "raw directory")
                check_sample(z, name, n, path.parent / rel)
                check_memory(z)
                print(f"{n} round {i+1} {name} {z['digits']} compute {z['compute_ms']:.3f} ms "
                      f"process {z['process_ms']:.3f} ms peak {z['peak_MiB']:.3f} MiB "
                      f"commit {z['commit_MiB']:.3f} MiB CPU {z['cpu_seconds']:.3f} s "
                      f"min available {z['min_available_physical_MiB']:.1f} MiB "
                      f"min free commit {z['min_free_commit_MiB']:.1f} MiB")
    require(expected == data["schedule"], "launch schedule")
    print("PASS", len(data["files"]), "input hashes", len(expected), "matched trials")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, nargs="?",
                        default=Path(__file__).with_name("billion_2026-12-16.json"))
    verify(parser.parse_args().report)
