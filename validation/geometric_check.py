"""Check the geometric batches against direct prime-power residues.

Run with Python 3.11 or newer. Uses small exact integer examples and no
precomputed digits, external libraries or timing assumptions.
"""

from collections import Counter
from math import comb, isqrt
from random import Random


def moments(base, length, precision, modulus):
    """Compute all weighted power sums by binary concatenation."""
    vector = [0] * precision
    size = 0
    for bit in bin(length)[2:]:
        factor = pow(base, size, modulus)
        vector = [
            (vector[i] + factor * sum(
                comb(i, j) * pow(size, i - j, modulus) * vector[j]
                for j in range(i + 1)
            )) % modulus for i in range(precision)
        ]
        size *= 2
        if bit == "1":
            factor = pow(base, size, modulus)
            vector = [(item + factor * pow(size, i, modulus)) % modulus
                      for i, item in enumerate(vector)]
            size += 1
    return vector


def low_classes(p, v, modulus, c, count, ratio, step, checks):
    """Equation (3), without the starting weight."""
    base = pow(ratio, modulus, modulus)
    assert pow(base, p, modulus) == base
    if base in (0, 1):
        checks[f"Y={base}"] += 1
    table = {t: moments(base, t, v, modulus)
             for t in {count // p, (count + p - 1) // p}}
    result = 0
    weight = 1
    for b in range(min(p, count)):
        denominator = c - step * b
        if denominator % p:
            t = (count - 1 - b) // p + 1
            if t > 1 and v > 1:
                checks["multi_term_lift"] += 1
            inverse = pow(denominator, -1, modulus)
            value = 0
            for moment in reversed(table[t]):
                value = (value * step * p * inverse + moment) % modulus
            result = (result + weight * value * inverse) % modulus
        else:
            checks["skipped"] += 1
        weight = weight * base % modulus
    return result


def strips(p, c, count, ratio, step, checks):
    """Equation (4). Direct short transfer products test the leaf values."""
    def prefix(index, start):
        x, y = 0, 1
        for j in range(index + 1):
            denominator = start + step * j
            assert denominator < p
            x, y = ((ratio * denominator * x + y) % p, denominator * y % p)
        return x * pow(y, -1, p) % p

    nonempty = 0
    result = 0
    for t in range((c - step * (count - 1)) // p, c // p + 1):
        lo = max(0, (c - (t + 1) * p) // step + 1)
        hi = min(count - 1, (c - t * p - 1) // step)
        if hi < lo:
            continue
        b = c - step * lo - t * p
        start = (b - 1) % step + 1
        if start == step:
            checks["zero_class"] += 1
        right = (b - start) // step
        left = right - hi + lo
        tail = pow(ratio, right - left + 1, p) * prefix(left - 1, start)
        result = (result + pow(ratio, lo, p) * (prefix(right, start) - tail)) % p
        nonempty += 1
    assert nonempty <= step + 1
    if nonempty > 1:
        checks["multi_strip"] += 1
    return result


def check_interval(length, start, step, ratio, last, checks):
    upper = start + step * (length - 1)
    assert length**3 > upper**2
    for p in range(3, length + 1, 2):
        if any(p % k == 0 for k in range(3, isqrt(p) + 1, 2)):
            continue
        modulus = 1
        v = 0
        while modulus * p <= upper:
            modulus *= p
            v += 1
            first = (-start * pow(step, -1, modulus)) % modulus
            if first >= length:
                continue
            k = first + (length - 1 - first) // modulus * modulus
            c = (start + step * k) // modulus
            count = k // modulus + 1
            if p * p <= length:
                value = low_classes(p, v, modulus, c, count, ratio, step, checks)
                checks["low"] += 1
            elif v == 1:
                value = strips(p, c, count, ratio, step, checks)
                checks["middle"] += 1
            else:
                assert v == 2 and count == 1 and c % p
                value = pow(c, -1, modulus)
                checks["p_squared"] += 1
            value = last * pow(ratio, length - 1 - k, modulus) * value % modulus

            reference = 0
            for j in range(first, length, modulus):
                unit = (start + step * j) // modulus
                if unit % p:
                    weight = last * pow(ratio, length - 1 - j, modulus)
                    reference += weight * pow(unit, -1, modulus)
            assert reference % modulus == value, (length, start, step, ratio, p, v)
            checks["checks"] += 1
            checks["max_v"] = max(checks["max_v"], v)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the checks")
    rng = Random(20261214)
    cases = [(1200, 1, 2, -25), (1300, 17, 8, 16), (10000, 1, 2, -25),
             (940, 771, 4, 4), (1000, 1, 2, -640000)]
    cases.extend((rng.randrange(160, 651), rng.randrange(1, 301, 2),
                  rng.choice([2, 4, 8]),
                  rng.choice([16, 4, 7, 9, 11, 1, -1, -25, -640000, -25000000]))
                 for _ in range(43))
    checks = Counter()
    for case in cases:
        check_interval(*case, rng.choice([1, -1, -50, 125, 1024]), checks)
    assert all(checks[key] for key in (
        "Y=0", "Y=1", "multi_term_lift", "p_squared", "multi_strip", "zero_class"
    ))
    print(dict(sorted(checks.items())))


if __name__ == "__main__":
    main()
