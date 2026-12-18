"""Splitting of small primes, smallest non-real d, angle quantum and the
imaginary-part scale for each class-number-one imaginary quadratic field."""
import math
from fieldlib import FIELDS, get_field, prime_table
import mpmath

print(f"{'D':>4} {'2':>9} {'3':>9} {'5':>9} {'7':>9} | split primes < 60{'':20} | min|d| (Im d != 0)  alpha at b=1  | Im scale  | quantum")
for D in FIELDS:
    F = get_field(D)
    tab = {p: k for p, k, _ in prime_table(F, 60)}
    split = [p for p, k in tab.items() if k == "split"]
    # smallest |d| with y != 0
    best = None
    for y in range(1, 4):
        for x in range(-10, 11):
            n = F.norm((x, y))
            if best is None or n < best[0]:
                best = (n, x, y)
    md = math.sqrt(best[0])
    print(f"{D:>4} {tab[2]:>9} {tab[3]:>9} {tab[5]:>9} {tab[7]:>9} | {str(split):38s} | {md:6.3f} ({best[1]}+{best[2]}w)   {math.log10(md):.3f}"
          f"        | {mpmath.nstr(F.imag_scale(), 6):8s} | pi/{F.quantum_den}")
