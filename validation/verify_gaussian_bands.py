"""Check archived measurements offline. No benchmark or download is performed."""
from pathlib import Path
import argparse
import hashlib
import json
import re

root = Path(__file__).resolve().parents[1]
here = root / "validation"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--binaries", action="store_true", help="also require the three original local executables")
args = parser.parse_args()
report = json.loads((here / "gaussian_final_2026-12-16.json").read_text(encoding="utf8"))

def require(ok, message):
    if not ok:
        raise ValueError(message)

def check(folder, name, expected):
    path = (folder / name.replace("\\", "/")).resolve()
    require(path.is_relative_to(folder), "unexpected archive path")
    require(hashlib.sha256(path.read_bytes()).hexdigest().upper() == expected, f"checksum mismatch at {path}")

require(report["status"] == "complete" and not report["changed_inputs"], "changed inputs")
require(report["tasks"] == 1 and report["rounds"] == 2, "protocol mismatch")
for key, file in report["files"].items():
    if args.binaries or not file.lower().endswith(".exe"):
        check(root, file, report["sha256"][key])
point, = report["runs"]
require(point["N"] == 1000000, "position mismatch")
first, second = point["trials"]
require(first["order"] == second["order"][::-1], "unbalanced order")
for trial in point["trials"]:
    require(trial["status"] == "matched", "trial mismatch")
    for who in ("decimal", "band", "shared"):
        data = trial[who]
        require(data["exit_code"] == 0 and data["status"] == "ok", "failed process")
        require(data["affinity"] == report["affinity"] and data["priority"] == "Normal", "CPU policy")
        require(data["compute_ms"] > 0 and data["peak_MiB"] > 0, "missing measurement")
        folder = (here / data["raw_dir"].replace("\\", "/")).resolve()
        require(folder.is_relative_to(here), "raw path outside archive")
        for name, sha in data["raw_sha256"].items():
            check(folder, name, sha)
        stdout = (folder / "stdout.txt").read_text(encoding="utf8").strip()
        if who == "decimal":
            require(data["framework"] == "none" and data["task_decomposition"] == 1, "parallel worker")
            require(data["decimal_places"] == 1000011 and not data["hex_enabled"], "worker settings")
            match = re.search(r"Last Decimal Digits:\s+Pi\s+([0-9 ]+)\s*:\s*1,000,000\s*\n([0-9 ]+)",stdout)
            require(match, "missing decimal rows")
            digits = (match[1]+match[2]).replace(" ", "")[-12:]
            ms = 1000*float(re.search(r"Total Computation Time:\s+([0-9.]+)", stdout)[1])
        else:
            digits = stdout
            stderr = (folder / "stderr.txt").read_text(encoding="utf8")
            stats = {k:float(v) for k,v in re.findall(r"([a-z_]+)=([0-9.]+)", stderr)}
            require(stats == data["stats"] and (stats["shared_bands"] > 0) == (who == "shared"), "statistics mismatch")
            ms = stats["compute_ms"]
        require(digits == data["digits"] == point["digits"] == "130927562832", "digits mismatch")
        require(ms == data["compute_ms"], "timer mismatch")
        print(f'Round {trial["round"]} {who:7} {ms:10.4f} ms {data["peak_MiB"]:8.3f} MiB')
print("Verified six records, source and log hashes, order, time fields and decimal windows.")
