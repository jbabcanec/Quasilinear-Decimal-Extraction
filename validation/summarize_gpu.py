"""Check digit agreement, order balance, file hashes and speed margins."""
import argparse
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from statistics import median


def check(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, nargs="?",
                        default=Path("validation/gpu_2026-12-14.json"))
    parser.add_argument("--verify-files", action="store_true")
    args = parser.parse_args()
    report = json.loads(args.report.read_text(encoding="utf-8"))
    if args.verify_files:
        for name, filename in report["files"].items():
            if name in ("comparison", "harness"):
                filename = Path("validation") / Path(filename).name
            check(sha256(Path(filename).read_bytes()).hexdigest().upper()
                  == report["sha256"][name], f"SHA-256 mismatch for {name}")
        print(f'Verified {len(report["files"])} file hashes')
    modes = ("gpu", "decimal", "halves")
    for point in report["runs"]:
        runs = point["trials"]
        if len(runs) == 6:
            check(set(tuple(r["order"]) for r in runs) == set(permutations(modes)),
                  "unbalanced run order")
        for r in runs:
            check(all(r[m]["digits"] == point["digits"] for m in modes),
                  "digit mismatch")
            check(all(r[m]["stats"]["certified"] and r[m]["stats"]["N"] == point["N"]
                      for m in ("gpu", "halves")), "uncertified result or wrong position")
            check(f'-dec:{point["N"]+11}' in r["decimal"]["args"], "decimal position")
        print(f'\nN={point["N"]}, digits {point["digits"]}, {len(runs)} rounds')
        for m in modes:
            fields = ["compute_ms", "process_ms", "peak_MiB", "commit_MiB"]
            if m == "decimal":
                fields += ["pi_ms"]
            for field in fields:
                vals = [r[m][field] for r in runs]
                check(abs(median(vals)-point["summary"][m]["median_"+field]) < 1e-4,
                      f"bad {field} summary")
                print(f"{m} {field} min/median/max "
                      f"{min(vals):.3f} {median(vals):.3f} {max(vals):.3f}")
        for field in ("compute_ms", "process_ms", "pi_ms"):
            g = [r["gpu"]["compute_ms" if field == "pi_ms" else field] for r in runs]
            y = [r["decimal"][field] for r in runs]
            print(f'{field} paired wins {sum(a < b for a,b in zip(g,y))}/{len(g)}'
                  f', speed ratio {median(y)/median(g):.3f}'
                  f', slowest GPU to fastest y gap {min(y)-max(g):.3f} ms')
        print("Maximum explicit device buffers in MiB",
              max(r["gpu"]["stats"]["gpu_bytes"] for r in runs)/2**20)


if __name__ == "__main__":
    main()
