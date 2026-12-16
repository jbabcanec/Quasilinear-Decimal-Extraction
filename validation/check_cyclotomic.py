"""Check direct 12-digit windows against the archived independent report."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parents[1]
    binary = root / ("extract_cyclotomic.exe" if os.name == "nt" else "extract_cyclotomic")
    if len(sys.argv) == 2:
        binary = Path(sys.argv[1]).resolve()
    elif len(sys.argv) > 2:
        raise SystemExit("usage: python validation/check_cyclotomic.py [BINARY]")
    report = root / "validation" / "atom_extract_2026-12-14.json"
    cases = [c for c in json.loads(report.read_text(encoding="utf-8"))["cases"]
             if c["position"] <= 4096]
    if len(cases) != 22:
        raise RuntimeError("expected 22 archived checks through position 4096")
    env = os.environ.copy()
    if os.name == "nt":
        env["PATH"] = r"C:\msys64\ucrt64\bin" + os.pathsep + env.get("PATH", "")
    for case in cases:
        n = case["position"]
        proc = subprocess.run([str(binary), str(n), "--timing"], check=True,
                              capture_output=True, text=True, env=env)
        digits = proc.stdout.strip()
        if not re.fullmatch(r"[0-9]{12}", digits) or digits != case["digits"]:
            raise RuntimeError(f"position {n} returned {digits!r}, expected {case['digits']!r}")
        data = json.loads(proc.stderr)
        if data["N"] != n or data["certified"] is not True:
            raise RuntimeError(f"missing certificate for position {n}")
    print(f"PASS {len(cases)} certified cyclotomic windows through position 4096")


if __name__ == "__main__":
    main()
