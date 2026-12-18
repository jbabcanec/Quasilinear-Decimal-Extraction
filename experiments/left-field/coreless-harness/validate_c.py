#!/usr/bin/env python3
"""Validation sweep of the C harness (./coreless) against the 2M-digit reference file.
Every identity in identities/, tail modes grouped(auto form)/plain/pfaff/complex/hyp, fixed + random positions up to 2e6,
plus forced retries (--limbs 1: 22 working bits, the carry check must fail and retry)."""
import random, subprocess, sys, json
sys.path.insert(0, ".")
import harness
REF = open(harness.REF_PATH).read()
random.seed(181220261)
bad = total = 0
def run(N, sargs, extra=()):
    out = subprocess.run(["./coreless", str(N), "12", *sargs, "--json", *extra], capture_output=True, text=True, check=True)
    return json.loads(out.stdout)
for name in ["three_term", "machin", "euler", "hutton"]:
    _, lhs, series = harness.load_identity(f"identities/{name}.json")
    sargs = [f"{S.C.numerator}/{S.C.denominator}:{S.X}:{S.d[0]}:{S.d[1]}" for S in series]
    for mode in ["grouped", "plain", "pfaff", "complex", "hyp"]:
        pos = list(range(1, 41)) + random.sample(range(41, 10001), 30) + random.sample(range(10001, 200001), 8)
        if mode == "grouped":
            big = [1000000, 1999988] + random.sample(range(200001, 1999980), 4)
            pos += big if all(S.r for S in series) else big[:2]
        cnt = 0
        for N in pos:
            extra = ["--form", mode] if mode in ("plain", "pfaff") else ["--mode", mode]
            r = run(N, sargs, extra)
            total += 1; cnt += 1
            if r["window"] != REF[N + 1:N + 13]:
                bad += 1
                print("MISMATCH", name, mode, N, r["window"], REF[N + 1:N + 13], flush=True)
        print(f"{name:11s} {mode:8s} {cnt:3d} positions up to {max(pos)}: all checked", flush=True)
    tries = []
    for N in random.sample(range(1, 300001), 8):
        r = run(N, sargs, ["--limbs", "1"])
        total += 1; tries.append(r["tries"])
        if r["window"] != REF[N + 1:N + 13]:
            bad += 1; print("MISMATCH retry", name, N, flush=True)
    print(f"{name:11s} forced-retry (start at 22 bits) tries {tries}", flush=True)
print(f"TOTAL {total} windows, {bad} mismatches")
sys.exit(1 if bad else 0)
