"""Exact check of the three-term identity for decimal windows.

    pi = 16 arctan(1/5) - 4 arctan(1/41) + 8 arctan(1/99)

    arctan(1/5)  = sum_k (-1)^k / ((2k+1) 5^(2k+1))                 (expansion at 5)
    arctan(1/41) = -sum_m Im((1+i)^m) (-1)^m / (m 40^m)  [41 = 40+1]  (expansion at 40)
    arctan(1/99) =  sum_m Im((1+i)^m) / (m 100^m)        [99 = 100-1] (expansion at 100)

For each series, terms whose power of ten is still an integer are "word terms"
(one residue modulo m each). The rest is the "core": an exact rational whose
reduced denominator is measured here, next to the 239 core of Machin's formula.
The window computed from the pieces is compared with digits from Machin's
formula evaluated with plain Python integers.
"""
import sys
from fractions import Fraction
from math import gcd

sys.set_int_max_str_digits(0)


def machin_digits(count):
    def arctan_inverse(x, unity):
        total = term = unity // x
        square, n, sign = x * x, 1, -1
        while term:
            term //= square
            n += 2
            total += sign * (term // n)
            sign = -sign
        return total
    unity = 10 ** (count + 40)
    return str(4 * (4 * arctan_inverse(5, unity) - arctan_inverse(239, unity)))[1:count + 13]


def imag_power(m):
    """Im((1+i)^m) as an exact integer."""
    re, im = 1, 0
    for _ in range(m):
        re, im = re - im, re + im
    return im


def series_terms(kind, n, guard_bits):
    """Yields (m, value) with value = 10^n * coefficient * term, an exact Fraction."""
    scale = 10 ** n
    bound = Fraction(1, 2 ** guard_bits)
    if kind == 5:
        k = 0
        while True:
            m = 2 * k + 1
            value = Fraction(16 * scale * (-1) ** k, m * 5 ** m)
            if abs(value) < bound and m > n:
                return
            yield m, value
            k += 1
    base = 40 if kind == 41 else 100
    coefficient = -4 if kind == 41 else 8
    m = 1
    re, im = 1, 1          # (1+i)^m
    while True:
        # arg(base - delta), delta = 1 - i for 99, delta = -1 - i for 41
        numerator = im if kind == 99 else -im * (-1) ** m
        value = Fraction(coefficient * scale * numerator, m * base ** m)
        # |Im((1+i)^m)| <= 2^ceil(m/2): stop once that bound is below the guard;
        # the remaining terms then sum to less than twice the bound.
        if Fraction(abs(coefficient) * scale * 2 ** ((m + 1) // 2), m * base ** m) < bound:
            return
        yield m, value
        re, im = re - im, re + im
        m += 1


def split(kind, n, guard_bits):
    word = Fraction(0)
    core = Fraction(0)
    word_count = core_count = 0
    for m, value in series_terms(kind, n, guard_bits):
        if value == 0:
            continue
        # a word term: the denominator divides m (only the residue modulo m matters)
        if value.denominator != 0 and m % value.denominator == 0:
            word += value - (value.numerator // value.denominator)
            word_count += 1
        else:
            core += value
            core_count += 1
    return word % 1, core, word_count, core_count


def prime_power_part(d, p):
    e = 0
    while d % p == 0:
        d //= p
        e += 1
    return e, d


def main():
    guard = 80
    for n_plus in (400, 1500, 4000):
        n = n_plus - 1
        total = Fraction(0)
        report = []
        for kind in (5, 41, 99):
            word, core, wc, cc = split(kind, n, guard)
            total += word + core
            d = core.denominator
            two, rest = prime_power_part(d, 2)
            five, rest = prime_power_part(rest, 5)
            report.append((kind, wc, cc, d.bit_length(), two, round(five * 2.3219, 0), rest.bit_length()))
        window = int((total % 1) * 10 ** 12)
        expected = machin_digits(n_plus + 5)[n_plus - 1:n_plus + 11]
        # Machin's 239 core for comparison: all terms, exact reduced denominator
        core239 = Fraction(0)
        k = 0
        while 239 ** (2 * k + 1) < 10 ** n * 2 ** guard:
            core239 += Fraction(-4 * 10 ** n * (-1) ** k, (2 * k + 1) * 239 ** (2 * k + 1))
            k += 1
        d239 = core239.denominator
        print(f"position {n_plus}: window {window:012d} expected {expected} {'OK' if f'{window:012d}' == expected else 'MISMATCH'}")
        bits = n_plus * 3.3219
        for kind, wc, cc, total_bits, two, five_bits, rest_bits in report:
            print(f"   arg({kind}+i): word terms {wc:5d}  core terms {cc:5d}  core denominator {total_bits:6d} bits "
                  f"= 2-part {two}, 5-part {int(five_bits)}, other {rest_bits}   ({total_bits / n_plus:.2f} N)")
        print(f"   Machin 239 core: terms {k:5d}  denominator {d239.bit_length():6d} bits ({d239.bit_length() / n_plus:.2f} N)")
        new_total = sum(r[3] for r in report)
        print(f"   total core denominators: three-term {new_total / n_plus:.2f} N bits; "
              f"Machin (5 and 239) {(report[0][3] + d239.bit_length()) / n_plus:.2f} N bits")


if __name__ == "__main__":
    main()
