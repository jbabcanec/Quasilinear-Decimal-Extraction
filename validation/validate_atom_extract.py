"""Cross-check the prime-group prototype against both direct C++ extractors."""
import argparse
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
import time

from atom_extract import extract


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    binaries=["extract_bbp_fused_flint.exe","extract_fused_flint.exe"]
    sources=["validation/"+name+".py" for name in
             ("atom_extract","check_prime_atoms","euler_rows","validate_atom_extract")]
    hashes={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in sources+binaries}
    report={"sha256":hashes,"python":sys.version,
            "protocol":"Direct 12-digit windows only. Python elapsed times include all passes. "
                       "Separate C++ extractions check the results outside the Python timers.",
            "checks":{}, "cases":[]}
    for path in sources[1:3]:
        report["checks"][path]=subprocess.check_output(
            [sys.executable,"-B",path],text=True).strip()
    positions=[1,2,6,17,50,99,124,125,126,257,1025,4096,10000,100000]
    positions+=random.Random(20261214).sample(range(128,3000),10)
    for index,n in enumerate(sorted(positions)):
        guard=8 if index%5==0 else 96
        windows=set()
        case={"position":n,"start_guard":guard}
        for exe in binaries:
            p=subprocess.run([str(Path(exe).resolve()),str(n),"--threads=4",
                              "--finish-nodes=4","--timing"],text=True,
                             capture_output=True,check=True)
            if not json.loads(p.stderr)["certified"]:
                raise ArithmeticError((exe,n))
            windows.add(p.stdout.strip())
        for formula in ("bbp","three"):
            start=time.perf_counter()
            digits,counters=extract(n,formula,guard)
            case[formula]={"seconds":time.perf_counter()-start,**counters}
            if guard==8 and counters["passes"]<2:
                raise ArithmeticError("retry not exercised")
            windows.add(digits)
        if len(windows)!=1 or len(digits)!=12 or not digits.isdigit():
            raise ArithmeticError((n,windows))
        case["digits"]=digits
        report["cases"].append(case)
        print(n,digits,flush=True)
    for formula in ("bbp","three"):
        row=report["cases"][-1][formula]
        if min(row["transitions"],row["batch_rows"],row["factorial_queries"])<=0:
            raise ArithmeticError("did not exercise all mechanisms")
    args.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
