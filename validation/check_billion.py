"""Check the billion-position build and forced Landen depths against archived and independent BBP windows."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile
from check_atoms import window


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default="extract_billion.exe")
    parser.add_argument("--reference", default="extract_bbp_fused_flint.exe")
    args = parser.parse_args()
    program = Path(args.binary).resolve(strict=True)
    ref = Path(args.reference).resolve(strict=True)
    report = Path(__file__).with_name("atom_extract_2026-12-14.json")
    archived = json.loads(report.read_text(encoding="utf-8"))["cases"]
    cases = [(c["position"], c["start_guard"], c["digits"], None) for c in archived]
    # Two sides of the top-split threshold, padding changes, and carry cases.
    extra = (31, 32, 33, 12345, 57675, 57890, 58001, 58110, 59000, 925000, 929000, 229001, 231500, 231700, 231750, 231800,
             232000, 246813, 300001, 413701, 1000123)
    for n in extra:
        expected, _ = window(ref, n, "--threads=4", "--finish-nodes=4")
        guards = (48,) if n < 40 else (42, 64, 95, 96, 129, 4096)
        cases.extend((n, g, expected, None) for g in guards)
        if n in (31, 32, 33, 12345):
            # Positive depths span long Horner rows and single-term tails.
            for depth in (0, 1, 2, 4, 8):
                cases.extend((n, g, expected, depth) for g in (8, 48, 96))
        if n == 58001:
            # A forced positive depth displaces the usual paired series.
            cases.extend((n, 96, expected, d) for d in (0, 8, 16))
    check(program, "delta", cases)


def check(program, engine, cases):
    paired = retried = positive = 0
    for i, (n, g, expected, depth) in enumerate(cases):
        threads = (1, 4, 3, 8, 2)[i % 5]
        flags = [] if depth is None else [f"--depth={depth}"]
        digits, s = window(program, n, f"--guard={g}", f"--threads={threads}", *flags)
        # The practical range selects depth zero unless explicitly overridden.
        selected = depth or 0
        p = s["P"]
        count = (p + 110) // 47
        grid = 32 if count<=65536 else 64 if count<=327680 else 128
        use_split = count > grid*128
        if use_split:
            stride = grid*(8 if count>grid*4096 else 1)
            count = 1 + stride * ((100 * (p + 256) + 4711 * stride - 1) // (4711 * stride))
        if selected:
            use_split = False
            h = (57 << selected) - 11
            count = (p + 128 + 2 * (p + 128).bit_length() + h - 1) // h
            positive += 1
        if (digits != expected or s["threads"] != threads or s["engine"] != engine
                or s["guard"] != g * 2**(s["passes"] - 1) or (p+s["guard"]) % 128
                or s["depth"] != selected or s["K"] != count or s["paired"] != use_split
                or (g <= 42 and s["passes"] == 1)
                or (g == 48 and n in (31, 32, 33) and s["passes"] != 1 + (n == 32))):
            raise AssertionError((n, g, expected, digits, s))
        paired += use_split
        retried += s["passes"] > 1
    bad = [(), ("0",), ("1000000001",), ("1", "--guard=7"), ("1", "--threads=65"),
           ("1", "--guard=4097"), ("1", "--unknown"), ("1.2",),
           ("1", "--depth=32"), ("1", "--depth=-1"), ("1", "--depth=bogus"),
           ("1", "--depth=31")]
    with tempfile.TemporaryDirectory() as directory:
        for flags in bad:
            r = subprocess.run([program, *flags], cwd=directory, capture_output=True)
            if r.returncode != 1 or r.stdout or not r.stderr:
                raise AssertionError((flags, r))
    print(f"PASS {engine} {len(cases)} windows, {paired} paired, {retried} retried, "
          f"{positive} positive depths, {len(bad)} invalid inputs rejected")


if __name__ == "__main__":
    main()
