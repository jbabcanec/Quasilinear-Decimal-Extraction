"""Recreate the numerical rows from the five archived records, without running any engine."""
import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
KAGARI = "6C245A9C26D269C5BA3F66D92E91B3ABEA41743727996C29FE5BEE07E290FE01"
WINDOWS = {10**8: "221505880957", 10**9: "964388311964"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def record(path):
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    require(data["processor"] == "AMD Ryzen 7 5700" and data["tasks"] == 16
            and data["sha256"]["decimal"] == KAGARI, f"unexpected configuration in {path}")
    return data


def observations(data, name):
    rapid = name.startswith("Rapid")
    key = "candidate" if name == "Rapid A" else ("rapid" if rapid else "delta")
    for block in data["runs"]:
        if key == "candidate" and block["candidate_engine"] != "rapid":
            continue
        n = block["N"]
        for t in block["trials"]:
            if name == "Fold" and t["round"] == 2:
                require("delta" not in t and "digits" not in t["decimal"]
                        and t["reduced"]["digits"] == WINDOWS[n], "unexpected partial round")
                continue
            x = t[key]
            stats = x["stats"]
            require(stats["certified"] and stats["threads"] == 16 and stats["N"] == n
                    and stats["guard"] == 96 and stats["passes"] == 1, "certificate")
            if not rapid:
                require(t["status"] == "matched" and stats["depth"] == 0, "Delta round")
            require(block["digits"] == x["digits"] == WINDOWS.get(n, block["digits"]),
                    "window mismatch")
            controls = [t["decimal"]] if rapid else [t["decimal"], t["reduced"]]
            for y, mode in zip(controls, [0, 2]):
                require(x["digits"] == y["digits"] and y["decimal_places"] == n + 11
                        and (y["algorithm"] == "Chudnovsky" if rapid else f"-algorithm:{mode}" in y["args"])
                        and "-TD:16" in y["args"]
                        and "-mode:ram" in y["args"], "prefix control")
            if n in WINDOWS:
                expected_p = 332193056 if n == 10**8 else 3321929120
                terms = 7051521 if rapid else (7052289 if n == 10**8 else 70514689)
                require((stats["P"], stats["K"]) == (expected_p, terms), "precision or terms")
            yield n, t["round"], x, controls


def rows(groups):
    for name, batch in groups.items():
        for n, rnd, x, controls in batch:
            if n not in WINDOWS:
                continue
            fields = [r"\(10^8\)" if n == 10**8 else r"\(10^9\)", name, str(rnd)]
            for result in [x, *controls]:
                fields.extend([f"{result['compute_ms']/1000:.3f}", f"{result['peak_MiB']:.1f}"])
            if len(controls) == 1:
                fields.extend(["--", "--"])
            yield " & ".join(fields) + r"\\"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rapid", type=Path, default=ROOT / "benchmarks" / "rapid")
    parser.add_argument("--print-rows", action="store_true", help="print the LaTeX rows only")
    args = parser.parse_args()
    files = {"Rapid A": args.rapid / "original.json", "Rapid B": args.rapid / "replication.json"}
    for name, stem in [("Grid", "delta_grid"), ("Wide", "billion"), ("Fold", "billion_fold")]:
        files[name] = ROOT / "validation" / (stem + "_2026-12-16.json")
    documents = {k: record(v) for k, v in files.items()}
    require(documents["Rapid A"]["sha256"]["rapid"] == documents["Rapid B"]["sha256"]["rapid"],
            "Rapid executable changed between series")
    require(documents["Fold"]["status"] == "running", "reassess status of Fold archive")
    require(all(documents[k]["status"] == "complete" for k in ("Grid", "Wide")), "incomplete run")
    groups = {k: list(observations(v, k)) for k, v in documents.items()}
    require([len(g) for g in groups.values()] == [6, 42, 12, 2, 1], "sample counts")
    rapid = groups["Rapid A"] + groups["Rapid B"]
    require(sum(x["compute_ms"] < y["compute_ms"] for _, _, x, (y,) in rapid) == 35,
            "Rapid timing count")
    require(all(x["compute_ms"] < y["pi_ms"] and x["peak_MiB"] > y["peak_MiB"]
                for n, _, x, (y,) in rapid if n == 10**8), "Rapid at 100 million")
    require(all(x["compute_ms"] < y["compute_ms"] and x["peak_MiB"] < y["peak_MiB"]
                for _, _, x, controls in groups["Grid"] for y in controls), "Grid comparisons")
    result = list(rows(groups))
    require(len(result) == 19, "table row count")
    if args.print_rows:
        print("\n".join(result))
        return
    tex = (HERE / "sometimes_extraction.tex").read_text(encoding="utf-8")
    table = tex.split(r"\begin{tabular*}")[1].split(r"\end{tabular*}")[0]
    require([line for line in table.splitlines() if line.startswith(r"\(10^")] == result,
            "table differs from the records, use --print-rows for the expected rows")
    print("Checked 19 table rows, 48 Rapid pairs and 15 complete Delta rounds.")
    print("The interrupted second Fold round is excluded. This checks the records only.")


if __name__ == "__main__":
    main()
