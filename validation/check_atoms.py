"""Check native prime-group arithmetic against the existing independent windows.

Only this validation program reads reference digits. Each extractor runs in
a separate empty temporary directory and receives only N and options.
"""
import argparse
import json
import os
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


def window(binary, n, *flags):
    command = [binary, str(n), *flags, "--timing"]
    with TemporaryDirectory() as d:
        result = run(command, cwd=d, check=True, capture_output=True, text=True,
                     env={**os.environ, "OMP_NUM_THREADS": "1"})
    digits, stats = result.stdout.strip(), json.loads(result.stderr)
    if len(digits) != 12 or not digits.isdecimal() or stats["N"] != n or not stats["certified"]:
        raise ArithmeticError((command, digits, stats))
    return digits, stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default="extract_atoms.exe")
    parser.add_argument("--reference", default="extract_bbp_fused_flint.exe")
    args = parser.parse_args()
    binary = Path(args.binary).resolve(strict=True)
    reference = Path(args.reference).resolve(strict=True)
    source = Path(__file__).with_name("atom_extract_2026-12-14.json")
    cases = json.loads(source.read_text(encoding="utf-8"))["cases"]
    retries = 0
    for i, case in enumerate(cases):
        n = case["position"]
        g = case["start_guard"]
        digits, stats = window(binary, n, f"--threads={1 if i%2 else 4}", f"--guard={g}")
        if digits != case["digits"] or stats["engine"] != "prime-atoms":
            raise ArithmeticError((case, digits, stats))
        if g == 8:
            if stats["passes"] < 2:
                raise ArithmeticError(("missing retry", n))
            retries += 1
        if stats["passes"] == case["three"]["passes"] == 1:
            for key, field in [("rows","batch_rows"), ("blocks","blocks"), ("transitions","transitions")]:
                actual = sum(row[key] for row in stats["families"])
                # The original defaultdict omitted counters that never incremented.
                expected = case["three"].get(field, 0)
                if actual != expected:
                    raise ArithmeticError((n, key, actual, expected))
    extra = (12345, 65537, 123457, 275013)
    for n in extra:
        digits, _ = window(reference, n, "--threads=4", "--finish-nodes=4")
        for r in (0, 2048, 100000):
            actual, _ = window(binary, n, "--threads=4", f"--row-limit={r}")
            if actual != digits:
                raise ArithmeticError((n, r, actual, digits))
    print(f"PASS {len(cases)} reference windows, {retries} retries, "
          f"{len(extra)} independent weighted BBP windows at three cutoffs")


if __name__ == "__main__":
    main()
