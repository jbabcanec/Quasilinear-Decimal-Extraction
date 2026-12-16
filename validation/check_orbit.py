"""Compare both harmonic strides with archived and independent BBP windows."""
import json
import subprocess
from pathlib import Path
from check_atoms import window


def main():
    root = Path(__file__).resolve().parents[1]
    program = root / "extract_orbit.exe"
    other = root / "extract_bbp_fused_flint.exe"
    known = json.loads(Path(__file__).with_name("atom_extract_2026-12-14.json").read_text(encoding="utf-8"))["cases"]
    cases = [(c["position"], c["start_guard"], c["digits"]) for c in known]
    for n in (1, 2, 31, 32, 33, 132, 1121, 1153, 2320, 2330, 2341, 3001, 9999, 12345, 54321, 100000):
        want, _ = window(other, n, "--threads=4", "--finish-nodes=4")
        for g in ((8, 48, 96, 4096) if n <= 3001 else (96,)):
            cases.append((n, g, want))
    count = retries = 0
    for i, (n, guard, want) in enumerate(cases):
        for f in (3, 6):
            for trim in (True, False):
                nt = (1, 16, 3, 4, 2)[i % 5]
                opts = [f"--fold={f}", f"--threads={nt}", f"--guard={guard}"]
                if not trim:
                    opts.append("--plain")
                got, s = window(program, n, *opts)
                final = guard * 2**(s["passes"] - 1)
                need = ((n-1)*3321929 + 999999)//1000000 + final + (12 if f == 6 else 5)
                if (want != got or s["engine"] != "orbit" or s["guard"] != final
                        or s["fold"] != f or s["trim"] != trim or s["threads"] != nt
                        or s["J"] != 4*((5*need+151)//152) or (guard <= 42 and s["passes"] == 1)):
                    raise ValueError((n, want, got, s))
                count += 1
                retries += s["passes"] > 1
    bad = [(), ("0",), ("500000001",), ("1", "--guard=7"), ("1", "--threads=65"),
           ("1", "--guard=4097"), ("1", "--fold=0"), ("1.2",)]
    for flags in bad:
        r = subprocess.run([program, *flags], capture_output=True)
        if r.returncode != 1 or r.stdout or not r.stderr:
            raise AssertionError((flags, r))
    print(f"PASS {count} windows, {retries} retries, {len(bad)} invalid inputs rejected")


if __name__ == "__main__":
    main()
