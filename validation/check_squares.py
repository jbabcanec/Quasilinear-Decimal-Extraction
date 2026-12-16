"""Independent check of the integer-square proof of concept."""
from pathlib import Path
from check_atoms import window

program = Path("extract_squares.exe").resolve(strict=True)
ref = Path("extract_bbp_fused_flint.exe").resolve(strict=True)
cases = [1, 2, 3, 9, 31, 32, 33, 101, 321, 555, 1234, 2222, 4567, 8101, 10000]
retries = 0
for i, n in enumerate(cases):
    g = 48 if n == 32 else (42, 96, 129, 8, 4096)[i % 5]
    digits, a = window(program, n, f"--guard={g}")
    expected, _ = window(ref, n, "--threads=1", "--finish-nodes=1")
    if (digits != expected or a["engine"] != "integer-squares"
            or a["guard"] != g * 2**(a["passes"]-1)
            or a["calls"] != 4*a["evaluations"]
            or (g <= 48 and a["passes"] < 2)):
        raise AssertionError((n, digits, expected, a))
    retries += a["passes"] > 1
print(f"PASS {len(cases)} independent windows, {retries} retries")
