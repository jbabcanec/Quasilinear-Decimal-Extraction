"""Fetch only requested historical comparison sources and check the archived SHA-256.

No source is built or executed. Existing files must match and are never overwritten.
Run from any directory with --gourdon or --java (or both).
"""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent


def verify(data, digest):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Content differs from recorded hash {digest}")
    return data


def store(path, data):
    if path.exists():
        if data != path.read_bytes():
            raise ValueError(f"Refusing to overwrite {path}")
    else:
        with path.open("xb") as f:
            f.write(data)
    print(f"Verified {path.name}")


def retrieve(path, url, digest):
    if path.exists():
        data = path.read_bytes()
    else:
        with urlopen(url, timeout=30) as response:
            data = response.read(1_000_000)
    verify(data, digest)
    store(path, data)
    return data


def gourdon():
    record = json.loads((HERE / "gourdon_pidec_original.provenance.json").read_bytes())
    data = retrieve(HERE / record["original_file"], record["retrieval"]["requested_url"],
                    record["original_sha256"])
    for change in record["transformations"]:
        old, new = change["from"].encode("ascii"), change["to"].encode("ascii")
        if data.count(old) != 1:
            raise ValueError("Unexpected portability edit")
        data = data.replace(old, new, 1)
    store(HERE / record["portable_file"], verify(data, record["portable_sha256"]))


def java():
    base = HERE / "java_bellard"
    record = json.loads((base / "provenance.json").read_bytes())
    for key in ("source", "upstream_readme"):
        item = record[key]
        retrieve(base / item["file"], item["url"], item["sha256"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--gourdon", action="store_true")
    cli.add_argument("--java", action="store_true")
    args = cli.parse_args()
    if not (args.gourdon or args.java):
        cli.error("specify --gourdon or --java")
    if args.gourdon:
        gourdon()
    if args.java:
        java()
