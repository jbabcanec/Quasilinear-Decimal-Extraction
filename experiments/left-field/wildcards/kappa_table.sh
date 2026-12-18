#!/bin/sh
# Per-digit cost of alpha-game tails relative to same-code Chudnovsky, CPU time, min of 3 runs.
cd "$(dirname "$0")"
n=${1:-999999}
run() { best=""; for r in 1 2 3; do t=$(nice -n 10 ./tailbs "$@" | sed -n 's/.*total=\([0-9.]*\).*/\1/p'); best=$(python3 -c "print(min(float(x) for x in '$best $t'.split()))"); done; echo "$best"; }
tc=$(run chud $n); echo "chud n=$n cpu_min=$tc"
for spec in "1 1 1 1 -1" "1 2 2 1 -1" "1 3 3 1 -1" "1 4 4 1 -1" "1 6 6 1 -1" "1 8 8 1 -1" \
            "1 2 2 7 4" "1 3 3 7 4" "1 4 4 7 4" "1 6 6 7 4" "1 8 8 7 4" \
            "16 1 1 0 -2" "-4 3 1 -1 -1" "8 2 2 1 -1"; do
  set -- $spec
  t=$(run tail $n "$@")
  python3 -c "
import math
c,a,e,dr,di=$1,$2,$3,$4,$5; n=$n; X=2**a*5**e; M=min([n//a] if a else [10**9]+[n//e] if e else []); M=min(n//a if a else 10**18, n//e if e else 10**18)
M1=M+1; u=n-a*M1; v=n-e*M1
dig=(M1*math.log2(math.hypot(dr,di))+u+v*math.log2(5))*math.log10(2); al=dig/n
print(f'X={X:>10} d=({dr:>2},{di:>2}) alpha={al:.3f} digits/term={math.log10(X/math.hypot(dr,di)):.2f} tail_cpu={$t:.3f}s tail/chud={$t/$tc:.3f} kappa={$t/(al*$tc):.2f}')"
done
