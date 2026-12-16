"""Independent exact checks for the Rapid article. Run with Python 3.10+."""

from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt


A, B, R = 13_591_409, 545_140_134, 640_320
WINDOW = 10**12


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def diagonals(x, y, base):
    """Return the raw product coefficients from least to most significant."""
    def digits(number):
        result = []
        while number:
            number, digit = divmod(number, base)
            result.append(digit)
        return result

    left, right = digits(x), digits(y)
    coefficients = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            coefficients[i + j] += a * b
    return coefficients


def check_carry():
    c = diagonals(999, 999, 10)
    check(c == [81, 162, 243, 162, 81], "999 squared convolution")
    band = sum(c[k] * 10**k for k in (1, 2, 3))
    check(band == 187_920, "retained diagonals")
    check(band + c[0] + c[4] * 10**4 == 999**2, "omitted diagonals")
    for shift, modulus, expected in [(100, 100, 79), (1000, 10, 7)]:
        check(band // shift % modulus == expected, "band residue")
        check((band + c[0]) // shift % modulus == expected + 1, "low carry")
        check(999**2 // shift % modulus == expected + 1, "high term cancels")
    print("999 squared: band 187920, two-digit window 79 -> 80 after carry")


@lru_cache(maxsize=None)
def multinomial(k):
    return factorial(6*k) // (factorial(3*k) * factorial(k)**3)


def series(terms):
    """Exact weighted sum with indices 0 through terms - 1."""
    return sum(Fraction((A + B*k) * multinomial(k), (-R**3)**k)
               for k in range(terms))


def check_window(g):
    n = 32 - 1
    bits = (3_321_929*n + 999_999) // 1_000_000
    p = 128 * ((bits + 2*g + 16 + 127) // 128) - g
    terms = (p + 110) // 47
    s = series(terms)
    x = round((426_880 << p) / s)
    radicand = (10_005 * 10**(2*n)) << (2*g)
    y = isqrt(radicand)
    if radicand - y*y > y:  # Compare with the square of y + 1/2.
        y += 1

    # Consecutive alternating sums enclose S. Compare the true scaled value
    # 426880 sqrt(radicand) / S to the rounded product without floating point.
    lower, upper = sorted((s, series(terms + 1)))
    product = Fraction(x*y, 1 << p)
    error = Fraction(9, 200)
    target_squared = 426_880**2 * radicand
    check(0 < lower and product > error, "positive bounds")
    check(((product - error) * upper)**2 < target_squared
          < ((product + error) * lower)**2, "product error below 0.045")

    base = 1 << 64
    c = diagonals(x, y, base)
    count = (min(x, y).bit_length() + 63) // 64
    start = max(0, (p - 64 - count.bit_length()) // 64)
    stop = min(len(c), (p + g + 63) // 64)
    band = sum(c[k] * base**k for k in range(start, stop))
    unit = 1 << g
    z = (band >> p) % unit
    check(0 <= Fraction(sum(c[k] * base**k for k in range(start)), 1 << p) < 1,
          "low diagonals below one unit")
    check(((x*y >> p) - z) % unit in (0, 1), "band carry")

    d, r = divmod(WINDOW * z, unit)
    digits = f"{d:012d}"
    original = min(r, unit - r) > 4*WINDOW
    # The open error interval is (-9/200, 409/200). An open endpoint may
    # touch a boundary since the true value lies strictly inside.
    sharper = 200*r >= 9*WINDOW and 200*(unit - r) >= 409*WINDOW
    expected = {
        48: (208, 6, 8_118_293_310_856, 2_049_580_171_264),
        96: (288, 8, 2_285_096_420_603_548_803_930_954_543,
             495_092_175_700_149_735_853_789_184),
    }
    check((p, terms, z, unit - r) == expected[g], f"sample G={g}")
    check(digits == "028841971693", "decimal window including leading zero")
    check(sharper and original == (g == 96), "certificate outcomes")
    print(f"N=32 G={g} P={p} terms={terms} z={z} digits={digits} "
          f"upper slack={unit-r}/10^12 original={'accept' if original else 'retry'} "
          "sharper=accept")


def direct_sums(modulus, count):
    """Compute f and S directly, with exact factorial division before reduction."""
    f, sums = [], []
    total = 0
    for k in range(count):
        value = multinomial(k) * pow(-R**3, -k, modulus) % modulus
        total = (total + (A + B*k) * value) % modulus
        f.append(value)
        sums.append(total)
    return f, sums


def block_sum(p, u, r, modulus, f, sums):
    return (sums[p-1] * sum(f[:u]) + f[u] * sums[r]) % modulus


def check_congruence():
    primes = [p for p in range(2, 98)
              if R % p and all(p % d for d in range(2, isqrt(p) + 1))]
    comparisons = zeros = 0
    for p in primes:
        f, sums = direct_sums(p, 4*p)
        zeros += sums[p-1] == 0
        for u in range(4):
            for r in range(p):
                check(sums[u*p + r] == block_sum(p, u, r, p, f, sums),
                      f"weighted sum p={p} u={u} r={r}")
                comparisons += 1
    check((len(primes), comparisons) == (20, 3992), "prime coverage")
    check(zeros == len(primes), "finite vanishing observation")
    print(f"Weighted congruence: {comparisons} cases over {len(primes)} primes")
    print(f"Observed S_(p-1) = 0 modulo p for {zeros}/{len(primes)} tested primes only")

    # Re-evaluate both sides at modulus 49 without reducing any sum modulo 7.
    f, sums = direct_sums(49, 8)
    lhs, rhs = sums[7], block_sum(7, 1, 0, 49, f, sums)
    check((lhs, rhs) == (43, 8) and lhs % 7 == rhs % 7, "prime-square counterexample")
    print(f"p=7 u=1 r=0 modulo 49: direct {lhs}, block formula {rhs}")


if __name__ == "__main__":
    check_carry()
    check_window(48)
    check_window(96)
    check_congruence()
