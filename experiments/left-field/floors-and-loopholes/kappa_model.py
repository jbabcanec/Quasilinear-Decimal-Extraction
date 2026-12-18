#!/usr/bin/env python3
"""kappa_model.py -- redundancy model for the tail/Chudnovsky cost ratio, calibrated on
kappa_sweep_output.txt and extrapolated to n = 1e8 and n -> infinity.

rho_tail = (log2(n/b) + b log2 10) / (b log2 10 (1-alpha))   top bits (B + Q) per output bit
rho_chud = (3 log2(n/14.18) + 49) / 47.11                     top bits (T) per output bit
kappa_model = rho_tail / rho_chud ;  kappa_inf = 4.73 / (b (1-alpha))  (both third logs ~ log2 n)
"""
import math, re
L10 = math.log2(10)
def rho_t(n, b, a): return (math.log2(n / b) + b * L10) / (b * L10 * (1 - a))
def rho_c(n): return (3 * math.log2(n / 14.18) + 49) / 47.11
meas = {}
cur = None
for line in open("kappa_sweep_output.txt"):
    m = re.match(r"n=(\d+)", line)
    if m: cur = int(m.group(1)); continue
    f = line.split()
    if cur and len(f) == 8 and f[0].isdigit():
        b, d, a = int(f[0]), int(f[1]), float(f[2]); meas[(cur, b, d)] = (a, float(f[6]))
print("%-3s %-4s %-6s %-9s %-9s %-9s %-9s %-9s %-9s %-9s" % ("b", "d", "alpha", "k@1e6", "k@4e6", "mdl@4e6", "corr", "k@1e8*", "ak@1e8*", "k_inf"))
for (n, b, d), (a, k) in sorted(meas.items()):
    if n != 4000000: continue
    k1 = meas.get((1000000, b, d), (a, float('nan')))[1]
    mdl = rho_t(n, b, a) / rho_c(n)
    corr = (k + k1) / 2 / ((mdl + rho_t(1e6, b, a) / rho_c(1e6)) / 2)
    k8 = corr * rho_t(1e8, b, a) / rho_c(1e8)
    print("%-3d %-4d %-6.3f %-9.2f %-9.2f %-9.2f %-9.2f %-9.2f %-9.3f %-9.2f" % (b, d, a, k1, k, mdl, corr, k8, a * k8, 4.73 / (b * (1 - a))))
print("* k@1e8 = (measured/model correction, mean of 1e6 and 4e6) x model at 1e8")
