"""Cross-check the diagonal path at uneven limb boundaries and high guards."""
from pathlib import Path
import argparse

from check_atoms import window


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary", default="extract_window.exe")
    p.add_argument("--reference", default="extract_bbp_fused_flint.exe")
    args = p.parse_args()
    program = Path(args.binary).resolve(strict=True)
    reference = Path(args.reference).resolve(strict=True)
    positions = (1, 32, 50, 984, 12347, 231980, 413701)
    guards = (42, 43, 44, 49, 63, 64, 65, 95, 96, 97, 127, 129, 193, 4096)
    passes = retried = 0
    for n in positions:
        expected, _ = window(reference, n, "--threads=4", "--finish-nodes=4")
        for g in guards:
            digits, s = window(program, n, "--edges", "--band", "--threads=4", f"--guard={g}")
            if (digits != expected or s["band"] is not True or s["engine"] != "low-product-edges"
                    or s["guard"] != g * 2**(s["passes"] - 1)):
                raise AssertionError((n, g, expected, digits, s))
            if g == 42 and s["passes"] < 2:
                raise AssertionError(("unresolved boundary", n, s))
            retried += int(s["passes"] > 1)
            passes += 1
    print(f"PASS {passes} independent band checks over {len(guards)} guard sizes, "
          f"{retried} retries")


if __name__ == "__main__":
    main()
