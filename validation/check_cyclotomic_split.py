"""Replay archived direct windows and check the split at block boundaries."""
import json
import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]


def direct(position, guard=128):
    """Small independent per-term calculation using the complex power recurrence."""
    n = position - 1
    unit = 1 << guard
    end = 2*n + guard + 32
    # Since 4*sum(c) <= 20 and every ratio <= 1/5, this is a strict
    # bound on all three tails beyond the same end.
    assert 25 * 10**n * unit < 5**(end + 1)
    total = 0
    x = y = z = (1, 0)
    # x=(2i)^m, y=(-1-i)^m. For z use the power sum recurrence for
    # the two roots of X^2+3iX-3, independent of the mod-3 table.
    previous = (2, 0)
    for m in range(1, end + 1):
        x = -2*x[1], 2*x[0]
        y = y[1]-y[0], -y[0]-y[1]
        if m == 1:
            z = (0, -3)
        else:
            previous, z = z, (3*(z[1]+previous[0]), 3*(previous[1]-z[0]))
        value = 4*(2*x[1] - y[1] - z[1])
        den = m * 10**max(0, m-n)
        residue = value * pow(10, max(0, n-m), den) % den
        total += unit*residue//den
    window, rem = divmod((total % unit)*10**12, unit)
    assert min(rem, unit-rem) > (end+1)*10**12
    return str(window).zfill(12)


def main():
    if len(sys.argv) > 2:
        raise SystemExit("usage: python validation/check_cyclotomic_split.py [BINARY]")
    binary = ROOT / ("extract_cyclotomic_split.exe" if os.name == "nt"
                     else "extract_cyclotomic_split")
    if len(sys.argv) == 2:
        binary = Path(sys.argv[1]).resolve()
    env = os.environ.copy()
    if os.name == "nt":
        env["PATH"] = r"C:\msys64\ucrt64\bin" + os.pathsep + env.get("PATH", "")

    def run(*args):
        return subprocess.run([str(binary), *map(str, args)], capture_output=True,
                              text=True, env=env)

    def check(pos, expected, *options):
        proc = run(pos, "--timing", *options)
        proc.check_returncode()
        assert proc.stdout == expected+"\n", (pos, proc.stdout, expected)
        data = json.loads(proc.stderr)
        assert data["N"] == pos and data["certified"] is True
        n, guard = pos-1, data["guard"]
        m5, m11, m3 = data["cutoffs"]
        assert n < m11 <= m3 <= m5
        for m,b,c in [(m5,4,2), (m11,2,1), (m3,3,2)]:
            assert 25*c*c*2**(2*guard+4)*b**(m+1) < 100**(m+1-n)
        assert data["word_terms"] == n-n//4-int(n>0)
        assert data["core_terms"] == (m5+1)//2-(n+1)//2 + (m11+2)//4-(n+2)//4
        return data

    assert 10**100000 > 2**332192 and 3**100000 < 2**158497
    file = ROOT / "validation" / "atom_extract_2026-12-14.json"
    cases = json.loads(file.read_text(encoding="utf-8"))["cases"]
    for row in cases:
        check(row["position"], row["digits"])
    # Pick starts near both complete and short leaves, and near changes
    # in the top split shape. The target widths follow the integer cutoff.
    targets = {127, 128, 129, 130, 132, 135, 136, 137, 255, 256, 257, 511, 512, 513}
    found = 0
    for n in range(1200):
        width = 200000*(n+102)//464384
        if width in targets:
            check(n+1, direct(n+1))
            targets.remove(width)
            found += 1
    assert not targets
    assert check(1, direct(1), "--guard=8")["passes"] > 1
    assert check(251, direct(251), "--guard=192")["guard"] == 192
    plain = run(50)
    assert plain.returncode == 0 and plain.stdout == "058209749445\n" and not plain.stderr
    invalid = [(), ("0",), ("-1",), ("500000001",), ("1x",), ("1", "--guard=7"),
               ("1", "--guard=1000001"), ("8", "--timing", "--timing"), ("1", "--bad")]
    for args in invalid:
        proc = run(*args)
        assert proc.returncode != 0 and not proc.stdout, args
    print(f"PASS {len(cases)} archived windows, {found} block boundaries, "
          f"2 guard checks, plain output and {len(invalid)} invalid inputs")


if __name__ == "__main__":
    main()
