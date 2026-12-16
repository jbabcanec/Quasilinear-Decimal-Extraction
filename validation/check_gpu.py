"""Check device initialization, dispatch, rounding retries and decimal windows."""
import argparse
from pathlib import Path
from check_atoms import window


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default="extract_gpu.exe")
    parser.add_argument("--reference", default="extract_bbp_fused_flint.exe")
    args = parser.parse_args()
    binary = Path(args.binary).resolve(strict=True)
    ref = Path(args.reference).resolve(strict=True)
    cases = [(32, 48, 2), (231800, 96, 4), (1234567, 42, 1),
             (1850001, 96, 3), (1859003, 96, 4), (2000123, 42, 8),
             (3141592, 129, 16), (5000001, 96, 4)]
    retries = active = merged = 0
    for n, g, t in cases:
        expected, _ = window(ref, n, "--threads=4", "--finish-nodes=4")
        digits, s = window(binary, n, f"--threads={t}", f"--guard={g}")
        if (expected != digits or s["engine"] != "halves-gpu" or not s["device"]
                or s["threads"] != t or s["gpu_init"] <= 0 or s["gpu_bytes"] < 196608
                or s["guard"] != g * 2**(s["passes"] - 1)
                or (g <= 48 and s["passes"] < 2)
                or (n > 1000000 and not s["gpu_root_calls"])):
            raise AssertionError((n, digits, expected, s))
        retries += s["passes"] > 1
        active += s["gpu_root_calls"] > 0
        merged += s["gpu_tree_calls"] > 0
    print(f"PASS {len(cases)} fresh windows, {retries} retries, "
          f"{active} GPU roots, {merged} GPU-assisted trees")


if __name__ == "__main__":
    main()
