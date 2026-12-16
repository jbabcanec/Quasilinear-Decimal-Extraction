"""Check the bounded-batch extractor against independent BBP decimal windows."""
from pathlib import Path
from check_atoms import window
import os
import subprocess
import tempfile


def main():
    root = Path(__file__).resolve().parents[1]
    batch = (root / "extract_batch.exe").resolve(strict=True)
    bbp = (root / "extract_bbp_fused_flint.exe").resolve(strict=True)
    runs = retries = 0
    for n in (128, 129, 200, 333, 512, 997, 1000, 1024, 1991, 2000,
              3071, 5000, 9999, 12345, 24601, 24700, 29111, 65535, 100000):
        expected, _ = window(bbp, n, "--threads=4", "--finish-nodes=4")
        configs = [(96, None), (40, 128 if n <= 1000 else 4096 if n < 20000 else 32768)]
        if n in (128, 1000, 65535):
            configs.append((127, 16384))
        for guard, limit in configs:
            flags = [f"--guard={guard}"]
            if limit:
                flags.append(f"--batch-bits={limit}")
            digits, stats = window(batch, n, *flags)
            if (digits != expected or stats["engine"] != "batch" or stats["threads"] != 1
                    or not (stats["max_bits"] <= stats["batch_bits"])
                    or (limit and stats["batch_bits"] != limit)
                    or stats["guard"] != guard * (2 ** (stats["passes"] - 1))
                    or stats["primes"] != sum(stats[k] for k in ("small", "even", "forward", "reflected"))
                    or (guard == 40 and stats["passes"] == 1)):
                raise AssertionError((n, guard, limit, digits, expected, stats))
            runs += 1
            retries += stats["passes"] > 1
    bad = [(), ("0",), ("127",), ("1500000000001",), ("500", "--batch-bits=127"),
           ("500", "--batch-bits=536870913"), ("500", "--guard=7"), ("500", "--x"),
           ("128", "--guard=4096"), ("1e8",)]
    with tempfile.TemporaryDirectory() as folder:
        for flags in bad:
            p = subprocess.run([batch, *flags], cwd=folder, capture_output=True,
                               env={**os.environ, "OMP_NUM_THREADS": "1"})
            if p.returncode != 1 or p.stdout or not p.stderr:
                raise AssertionError((flags, p))
        if os.listdir(folder):
            raise AssertionError("unexpected output files")
    print(f"PASS {runs} batch windows, {retries} retries and {len(bad)} rejected requests")


if __name__ == "__main__":
    main()
