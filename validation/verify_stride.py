"""Replay the paired-record and file-integrity checks without launching a benchmark."""
import argparse
import hashlib
import json
from pathlib import Path

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()

def require(ok, message):
    if not ok:
        raise ValueError(message)

def verify(path):
    data=json.loads(path.read_text(encoding="utf-8-sig"))
    root=Path(__file__).resolve().parents[1]
    require(data["status"]=="complete" and not data.get("changed_inputs"), "incomplete run")
    for name, rel in data["files"].items():
        require(sha(root/rel)==data["sha256"][name], f"changed input {rel}")
    for group in data["runs"]:
        N=group["N"]
        require(len(group["trials"])==data["rounds"],"round count")
        orders=[]
        for t in group["trials"]:
            order=tuple(t["order"])
            orders.append(order)
            require(t["status"]=="matched" and set(order)=={"stride","rapid","decimal"} and len(order)==3,"trial")
            for name in order:
                z=t[name]
                require(z["digits"]==group["digits"] and z["status"]=="ok" and z["exit_code"]==0,"answer")
                require(z["affinity"]==data["affinity"] and z["priority"]=="Normal","CPU access")
                directory=path.parent/z["raw_dir"]
                for rel,digest in z["raw_sha256"].items():
                    require(sha(directory/rel)==digest,f"changed raw file {rel}")
                if name!="decimal":
                    stats=json.loads((directory/"stderr.txt").read_text())
                    require(stats==z["stats"] and stats["N"]==N and stats["certified"] and stats["threads"]==data["tasks"],"extractor")
                    require((directory/"stdout.txt").read_text().strip()==group["digits"],"extractor stdout")
                    require(abs(1000*stats["total"]-z["compute_ms"])<1e-6,"timer")
                else:
                    require(str(N+11) in " ".join(z["args"]),"prefix length")
            ms=[t[key]["compute_ms"] for key in ("stride","rapid","decimal")]
            print(N,t["round"],group["digits"],"ms",ms,"savings vs Rapid and Kagari",
                  *[f"{100*(1-ms[0]/v):.2f}%" for v in ms[1:]])
        for o in orders:
            require(orders.count(o)==orders.count(o[::-1]),"unbalanced launch orders")
    print("PASS",len(data["files"]),"input hashes",sum(len(g["trials"]) for g in data["runs"]),"matched trials")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report",type=Path,nargs="?",default=Path(__file__).with_name("stride_2026-12-15.json"))
    verify(parser.parse_args().report)
