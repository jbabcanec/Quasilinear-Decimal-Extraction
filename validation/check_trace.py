"""Independent non-round decimal windows for the power-sum experiment."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile


def run(binary, n, *flags):
    exe = Path(binary).resolve(strict=True)
    with tempfile.TemporaryDirectory() as cwd:
        p = subprocess.run([exe, str(n), *flags, "--timing"], cwd=cwd,
                           capture_output=True, text=True, check=True)
    digits = p.stdout.strip()
    stat = json.loads(p.stderr)
    if len(digits) != 12 or not digits.isdecimal() or not stat["certified"] or stat["N"] != n:
        raise RuntimeError(f"bad output at position {n}")
    return digits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", default="extract_trace.exe")
    parser.add_argument("--reference", default="extract_bbp_fused_flint.exe")
    args = parser.parse_args()
    positions = [1, 2, 3, 7, 16, 31, 64, 80, 101, 233, 243, 265, 503, 1023,
                 1024, 1025, 4095, 4097, 65537, 123457, 298763, 1000123]
    for i,n in enumerate(positions):
        ref = run(args.reference, n, "--threads=4", "--finish-nodes=4")
        workers = [1, 3, 8, 16][i % 4]
        result = run(args.trace, n, f"--threads={workers}")
        if result != ref:
            raise ValueError((n, result, ref))
    print(f"PASS {len(positions)} independent weighted-BBP comparisons")


if __name__ == "__main__":
    main()
