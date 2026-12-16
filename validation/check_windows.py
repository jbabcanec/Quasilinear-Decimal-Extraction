"""Verify all C++ low-product engines with fresh, empty working directories."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from check_atoms import window


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default="extract_window.exe")
    parser.add_argument("--means", default="extract_means.exe")
    parser.add_argument("--reference", default="extract_bbp_fused_flint.exe")
    args = parser.parse_args()
    binary = Path(args.binary).resolve(strict=True)
    means = Path(args.means).resolve(strict=True)
    reference = Path(args.reference).resolve(strict=True)
    archive = Path(__file__).with_name("atom_extract_2026-12-14.json")
    cases = json.loads(archive.read_text(encoding="utf-8"))["cases"]
    # The window starting at 32 ends just before 99. With 48 bits there
    # is enough room for most cells, but this particular one needs a retry.
    extra = (31, 32, 33, 65537, 123457, 220001, 246813, 300001, 1000123)
    for n in extra:
        digits, _ = window(reference, n, "--threads=4", "--finish-nodes=4")
        cases.append({"position": n, "digits": digits, "start_guard": 48 if n <= 33 else 96})
    retries = boundary = 0
    engines = ((binary, "low-product", ()), (binary, "low-product-agm", ("--agm",)),
               (binary, "low-product-edges", ("--edges",)), (means, "squared-means", ()),
               (binary, "low-product-edges", ("--edges", "--band")),
               (binary, "low-product-agm", ("--agm", "--band")))
    for i, item in enumerate(cases):
        n, g = item["position"], item["start_guard"]
        for program, name, flags in engines:
            threads = (1, 3, 8)[i % 3]
            if name == "low-product-edges" and n > 230000:
                threads = 8
            digits, s = window(program, n, *flags, f"--threads={threads}", f"--guard={g}")
            if (digits != item["digits"] or s["engine"] != name or s["threads"] != threads
                    or s.get("band", False) != ("--band" in flags)
                    or (s["P"] + s["guard"]) % 128 or s["P"] < s["guard"] + 16
                    or s["guard"] != g * 2**(s["passes"] - 1)):
                raise AssertionError((item, digits, s))
            if g == 8:
                if s["passes"] < 4:
                    raise AssertionError(("expected guard retries", n, s))
                retries += 1
            elif g == 48 and s["passes"] != (2 if n == 32 else 1):
                raise AssertionError(("unexpected boundary decision", n, s))
            if g == 48 and n == 32:
                boundary += 1
            if name == "squared-means":
                k = s["steps"]
                if 2**(k+3) - 3 < s["P"] + k + 16:
                    raise AssertionError(s)
            elif name == "low-product-agm":
                if s["K"] or not s["steps"] or 2**(s["steps"] + 1) < s["P"] + 8:
                    raise AssertionError(s)
            elif s["K"] != (s["P"] + 110) // 47 or s["steps"]:
                raise AssertionError(s)
    bad = [("0",), ("500000001",), ("1", "--guard=7"), ("1", "--threads=65"),
           ("1", "--unknown"), ("1.2",)]
    rejected = 0
    with tempfile.TemporaryDirectory() as directory:
        for program in (binary, means):
            for flags in bad + [("1", "--agm", "--edges")]:
                result = subprocess.run([program, *flags], cwd=directory, capture_output=True)
                if result.returncode != 1 or result.stdout or not result.stderr:
                    raise AssertionError((flags, result))
                rejected += 1
    print(f"PASS {len(engines)} engines x {len(cases)} windows including {len(extra)} "
          f"fresh weighted BBP references, {retries} forced retries, "
          f"{boundary} boundary retries, {rejected} rejected inputs")


if __name__ == "__main__":
    main()
