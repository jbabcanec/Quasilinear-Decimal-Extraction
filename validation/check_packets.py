"""Compare the Chebyshev filter with archived and independent BBP windows."""
import json
import math
import subprocess
from pathlib import Path
from check_atoms import window


def main():
    root = Path(__file__).resolve().parents[1]
    program = root / "extract_packets.exe"
    other = root / "extract_bbp_fused_flint.exe"
    known = json.loads(Path(__file__).with_name("atom_extract_2026-12-14.json").read_text(encoding="utf-8"))["cases"]
    cases = [(c["position"], c["start_guard"], c["digits"]) for c in known]
    for n in (1, 2, 31, 32, 33, 132, 1121, 1153, 2320, 2330, 2341, 3001, 9999, 12345, 54321, 100000):
        want, _ = window(other, n, "--threads=4", "--finish-nodes=4")
        for g in ((8, 48, 96, 4096) if n <= 3001 else (96,)):
            cases.append((n, g, want))
    count = retries = 0
    for i, (n, guard, want) in enumerate(cases):
        nt = (1, 16, 3, 4, 2)[i % 5]
        got, stats = window(program, n, f"--threads={nt}", f"--guard={guard}")
        final = guard * 2**(stats["passes"]-1)
        need = ((n-1)*3321929+999999)//1000000 + final+5
        j = 4*((5*need+151)//152)
        d = 2*math.isqrt(3*j//2)
        freq = 2*((3*j+2*d-1)//(2*d))
        if (want != got or stats["variant"] != "packets" or stats["guard"] != final
                or stats["fold"] != d or stats["count"] != freq or stats["threads"] != nt
                or stats["J"] != j or (guard <= 42 and stats["passes"] == 1)):
            raise ValueError((n, want, got, stats))
        count += 1
        retries += stats["passes"] > 1
    bad = [(), ("0",), ("50000001",), ("1", "--guard=7"), ("1", "--threads=65"),
           ("1", "--guard=4097"), ("1", "--fold=0"), ("1.2",)]
    for flags in bad:
        r = subprocess.run([program, *flags], capture_output=True)
        if r.returncode != 1 or r.stdout or not r.stderr:
            raise AssertionError((flags, r))
    print(f"PASS {count} windows, {retries} retries, {len(bad)} invalid inputs rejected")


if __name__ == "__main__":
    main()
