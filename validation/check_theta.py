"""Check Jacobi extractions against independently shifted BBP sums."""
from pathlib import Path
from check_atoms import window

theta = Path("extract_theta.exe").resolve(strict=True)
bbp = Path("extract_bbp_fused_flint.exe").resolve(strict=True)
cases = [1, 2, 17, 31, 32, 33, 127, 128, 129, 1033, 4111, 8191, 10000,
         12289, 16383, 20001, 27182, 31415, 65537, 99991, 100000, 123457]
retries = checked = 0
for i, n in enumerate(cases):
    expect, _ = window(bbp, n, "--threads=1", "--finish-nodes=1")
    g = 48 if n == 32 else (42, 96, 129, 95, 8, 64)[i % 6]
    for sparse in ([False, True] if n <= 31415 else [False]):
        opts = ["--sparse"] if sparse else []
        digits, stats = window(theta, n, f"--guard={g}", *opts)
        if (digits != expect or stats["engine"] != "theta-root"
                or stats["sparse"] != sparse or stats["threads"] != 1
                or bool(stats["terms"]) != sparse or bool(stats["levels"]) == sparse
                or stats["guard"] != g * 2**(stats["passes"]-1)
                or (g <= 42 and stats["passes"] == 1)
                or (n == 32 and stats["passes"] != 2)):
            raise AssertionError((n, expect, digits, stats))
        retries += stats["passes"] > 1
        checked += 1
print(f"PASS {checked} fresh extractions across {len(cases)} positions with {retries} retries")
