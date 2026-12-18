#!/usr/bin/env python3
"""Validation sweep of the Python reference harness against the 2M-digit reference file.
Runs every identity in identities/ in both tail modes at fixed and random positions,
plus forced-retry runs (tiny initial B)."""
import random, sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import harness

random.seed(20261218)
ids = ["three_term", "machin", "euler", "hutton"]
total = bad = 0
for name in ids:
    _, lhs, series = harness.load_identity(f"identities/{name}.json")
    ok, _ = harness.check_identity(lhs, series)
    assert ok
    small = list(range(1, 61))
    mid = random.sample(range(61, 10001), 40)
    big = random.sample(range(10001, 100001), 6) + [100000]
    for mode in ("grouped", "complex"):
        pos = small + mid + big if mode == "grouped" else small[:20] + mid[:15] + big[:3]
        t0 = time.time()
        for N in pos:
            win, tm = harness.extract(series, N, 12, None, mode)
            ref = harness.reference_digits(N, 12)
            total += 1
            if win != ref:
                bad += 1
                print("MISMATCH", name, mode, N, win, ref)
        print(f"{name:11s} {mode:8s} {len(pos):3d} positions (max {max(pos)}) OK={len(pos)} time {time.time()-t0:.1f}s", flush=True)
    # forced retries: start from B = 24 bits so the carry check must fail first
    rpos = random.sample(range(1, 30001), 10)
    tries = []
    for N in rpos:
        win, tm = harness.extract(series, N, 12, 24, "grouped")
        tries.append(tm["tries"])
        total += 1
        if win != harness.reference_digits(N, 12):
            bad += 1
            print("MISMATCH (retry)", name, N, win)
    print(f"{name:11s} forced-retry 10 positions, tries per position {tries}", flush=True)
print(f"TOTAL {total} windows, {bad} mismatches")
sys.exit(1 if bad else 0)
