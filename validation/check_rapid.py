"""Check the CPU extractor against archived and independent BBP windows."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile
from check_atoms import window


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default="extract_rapid.exe")
    parser.add_argument("--modular", default="extract_modular.exe")
    parser.add_argument("--reference", default="extract_bbp_fused_flint.exe")
    args = parser.parse_args()
    program = Path(args.binary).resolve(strict=True)
    ref = Path(args.reference).resolve(strict=True)
    report = Path(__file__).with_name("atom_extract_2026-12-14.json")
    archived = json.loads(report.read_text(encoding="utf-8"))["cases"]
    cases = [(c["position"], c["start_guard"], c["digits"]) for c in archived]
    # Two sides of the top-split threshold, padding changes, and carry cases.
    extra = (31, 32, 33, 12345, 229001, 231500, 231700, 231750, 231800,
             232000, 246813, 300001, 413701, 1000123)
    for n in extra:
        expected, _ = window(ref, n, "--threads=4", "--finish-nodes=4")
        guards = (48,) if n < 40 else (42, 64, 95, 96, 129, 4096)
        cases.extend((n, g, expected) for g in guards)
    check(program, "rapid", cases)
    check(Path(args.modular).resolve(strict=True), "modular", cases)


def check(program, engine, cases):
    paired = retried = 0
    for i, (n, g, expected) in enumerate(cases):
        threads = (1, 4, 3, 8, 2)[i % 5]
        digits, s = window(program, n, f"--guard={g}", f"--threads={threads}")
        p = s["P"]
        count = (p + 110) // 47
        use_split = engine == "rapid" and count > 16384
        if use_split:
            count = 1 + 128 * ((100 * (p + 256) + 4711 * 128 - 1) // (4711 * 128))
        if (digits != expected or s["threads"] != threads or s["engine"] != engine
                or s["guard"] != g * 2**(s["passes"] - 1) or (p+s["guard"]) % 128
                or (engine == "rapid" and (s["K"] != count or s["paired"] != use_split))
                or (g <= 42 and s["passes"] == 1)
                or (n in (31, 32, 33) and s["passes"] != 1 + (n == 32))):
            raise AssertionError((n, g, expected, digits, s))
        paired += use_split
        retried += s["passes"] > 1
    bad = [(), ("0",), ("500000001",), ("1", "--guard=7"), ("1", "--threads=65"),
           ("1", "--guard=4097"), ("1", "--unknown"), ("1.2",)]
    with tempfile.TemporaryDirectory() as directory:
        for flags in bad:
            r = subprocess.run([program, *flags], cwd=directory, capture_output=True)
            if r.returncode != 1 or r.stdout or not r.stderr:
                raise AssertionError((flags, r))
    print(f"PASS {engine} {len(cases)} windows, {paired} paired, {retried} retried, "
          f"{len(bad)} invalid inputs rejected")


if __name__ == "__main__":
    main()
