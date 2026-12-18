#!/usr/bin/env python3
"""Cost model for coreless extraction with a given identity (no big arithmetic is done).

For each series j of the identity (same JSON as harness.py) at position N:
  H_j      head length (terms with 10^n d^m / X^m a Gaussian integer)
  P_j      tail precision in bits = log2 |G_H| = n log2 10 + H log2(|d|/X)   (alpha_j = P_j/(n log2 10))
  kappa_j  size factor of the tail binary splitting = (top operand bits) / P_j, for the
           cheapest available form:
             plain  (d^r real; r-1 real sub-series sum z^v/(A + r v), z = (d/X)^r = p/q):
                    per sub-series V = P/log2(q/|p|) terms, top ~ V (2 log2(A + rV/2) + log2 q)
             pfaff  (same, Pfaff transform 2F1(1,1;A/r+1;w), w = z/(z-1), only z < 0):
                    K terms from the exact bound, top ~ log2 K! + K log2(r pw) + 2 K log2(qw (A + rK))
             cplx   (generic d): T = P/log2(X/|d|), top ~ T (3 log2(H + T/2) + 2 log2 X)
  tail_j / pi_time  ~=  c_form(kappa_j) * kappa_j * alpha_j   (c ~ 0.15 real, 0.22 complex; fitted, +-25%)
  head     ~=  h_form * (nonzero head terms) * log2 n  nanoseconds

FLINT 3.0.1 arb_const_pi has kappa ~ 1/c ~ 6.7 in the same units: an identity can only beat
computing pi if  head/pi + sum_j c kappa_j alpha_j < 1.

    python3 costmodel.py --identity identities/three_term.json --N 10000000
"""
import argparse, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import harness

# fitted on this machine (FLINT 3.0.1, single thread), N = 1e6 .. 1e7  (kappa_sweep.json, bench_results.json)
def c_form(form, kappa):
    """per-bit cost relative to FLINT pi; grows slowly with the operand-size factor kappa (fit, +-25%)"""
    if form == "cplx":
        return 0.22 * (kappa / 6.0) ** 0.25
    return 0.15 * math.sqrt(max(kappa, 1e-9) / 8.0)
H_NS = {"unit": 2.1, "gauss": 4.7}                     # ns per nonzero head term per exponent bit
PI_CPU = {1e5: 0.021, 1e6: 0.39, 1e7: 6.2}             # FLINT 3.0.1 arb_const_pi + window, CPU seconds


def pi_time(n):
    xs = sorted(PI_CPU)
    lx = math.log10(n)
    pts = [(math.log10(x), math.log10(PI_CPU[x])) for x in xs]
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if lx <= x1 or (x1, y1) == pts[-1]:
            return 10 ** (y0 + (y1 - y0) * (lx - x0) / (x1 - x0))


def series_cost(S, n, B=140):
    H = S.head_bound(n)
    P = n * math.log2(10) + H * (0.5 * math.log2(S.d2) - math.log2(S.X))
    P = max(P, 1.0)
    forms = {}
    if S.r:
        r = S.r
        dr = harness.gpow(S.d, r)[0]
        g = math.gcd(int(dr), S.X ** r)
        p, q = int(dr) // g, S.X ** r // g
        gz = math.log2(q / abs(p))
        rp = r - 1 if r > 1 else 0          # sub-series with Im(G d^rho) != 0
        if rp == 0:
            return dict(H=H, P=0, alpha=0, kappa=0, form="none", top=0, terms=0)
        A = H + 1
        V = (P + B) / gz
        top_plain = rp * V * (2 * math.log2(A + r * V / 2) + math.log2(q))
        forms["plain"] = (top_plain, rp * V)
        if p < 0:
            pw, qw = -p, q - p
            beta = A / r
            l2w = math.log2(pw / qw)
            def l2t(K):
                return (math.lgamma(K + 1) - math.lgamma(beta + 1 + K) + math.lgamma(beta + 1)) / math.log(2) + K * l2w
            lo, hi = 1, 2
            while l2t(hi) > -(P + B): hi *= 2
            while lo < hi:
                mid = (lo + hi) // 2
                if l2t(mid) > -(P + B): lo = mid + 1
                else: hi = mid
            K = lo
            top_pf = rp * (math.lgamma(K + 1) / math.log(2) + K * math.log2(r * pw) + 2 * K * math.log2(qw * (A + r * K / 2)))
            forms["pfaff"] = (top_pf, rp * K)
    else:
        gy = math.log2(S.X / math.sqrt(S.d2))
        T = (P + B) / gy
        forms["cplx"] = (T * (3 * math.log2(H + T / 2) + 2 * math.log2(S.X)), T)
    form = min(forms, key=lambda f: forms[f][0])
    top, terms = forms[form]
    return dict(H=H, P=P, alpha=P / (n * math.log2(10)), kappa=top / P, form=form, top=top, terms=terms)


def head_terms(S, n):
    H = S.head_bound(n)
    if S.unit is None:
        return H, "gauss"
    if S.r == 2:
        return H / 2, "unit"
    if S.r == 4:
        return 3 * H / 4, "unit"
    return H, "unit"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--identity", required=True)
    ap.add_argument("--N", type=int, default=10_000_000)
    args = ap.parse_args()
    name, lhs, series = harness.load_identity(args.identity)
    n = args.N - 1
    tpi = pi_time(n)
    print(f"{name}\nN = {args.N}: FLINT 3.0.1 pi + window ~ {tpi:.3f} s (this machine, 1 thread)")
    tot_rel = 0.0
    th = 0.0
    for S in series:
        c = series_cost(S, n)
        ht, kind = head_terms(S, n)
        h = H_NS[kind] * 1e-9 * ht * math.log2(max(n, 2))
        rel = c_form(c["form"], c["kappa"]) * c["kappa"] * c["alpha"] if c["form"] != "none" else 0.0
        tot_rel += rel
        th += h
        print(f"  arg({S.z[0]}{S.z[1]:+d}i) at X={S.X} d={S.d}: H={c['H']} alpha={c['alpha']:.4f} P={c['P']:.3g} bits "
              f"form={c['form']} kappa={c['kappa']:.2f} terms={c['terms']:.3g} -> tail ~ {rel:.3f} x pi ({rel * tpi:.3f} s); "
              f"head ~ {h:.3f} s")
    total = th + tot_rel * tpi
    print(f"  predicted total ~ {total:.3f} s = {total / tpi:.2f} x FLINT pi   (sum alpha*kappa = "
          f"{sum(series_cost(S, n)['alpha'] * series_cost(S, n)['kappa'] for S in series):.2f}; break-even needs < ~{1 / 0.15:.1f})")


if __name__ == "__main__":
    main()
