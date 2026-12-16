"""Exact Euler row batches for the weighted extraction experiment.

This is a small-input check of sections 3–5 in
complexity_three_term_2026-12-14.md. It uses Python fractions, explicit
prime lists and in-memory request tables. The proposed bit and storage
bounds do not apply to this implementation. No digits of pi are required.
"""
from fractions import Fraction
from math import isqrt, prod


def _strip(x, p):
    v = 0
    while x % p == 0:
        v += 1
        x //= p
    return v, x


def _update(unit, valuation, numerator, denominator, p, modulus):
    """Multiply a p-adic valuation/unit pair without inverting a nonunit."""
    vn, n = _strip(numerator, p)
    vd, d = _strip(denominator, p)
    return unit * n * pow(d, -1, modulus) % modulus, valuation + vn - vd


def _small_rows(p, E, D, r, wanted):
    """Yield the requested binomial prefixes P_(hp+b) modulo p**E."""
    m = p**E
    q, r0 = divmod(r, p)

    def linear(v, a, b):
        return [(a*x + (b*v[j-1] if j else 0)) % m for j, x in enumerate(v)]

    def divide(v, i):
        inv, out = pow(i, -1, m), []
        for x in v:
            out.append((x - (out[-1] if out else 0)) * inv % m)
        return out

    def evaluate(v, x):
        y = 0
        for c in reversed(v):
            y = (x*y + c) % m
        return y

    # In (Z/mZ)[X]/X**E. At X=hp all omitted powers vanish.
    v = total = star = [1] + [0]*(E-1)
    tables = {0: total}
    for i in range(1, p+1):
        if i < p:
            v = divide(linear(v, D*(r+1-i), -D), i)
            total = [(x+y) % m for x, y in zip(total, v)]
            if i in wanted:
                tables[i] = total
            star = divide(star, i)
        if i == r0+1:
            star = linear(star, D, 0)
        else:
            star = linear(star, D*(r+1-i), -D)

    prefix, unit, valuation = 0, 1, 0
    for h in range(q+1):
        x = h*p
        w = unit * pow(p, valuation, m) % m
        yield x, {b: (prefix + w*evaluate(tables[b], x)) % m
                  for b in wanted if x+b < r}
        if h < q:
            prefix = (prefix + w*evaluate(total, x)) % m
            unit, valuation = _update(unit * evaluate(star, x), valuation,
                                      q-h, h+1, p, m)


def _backwards_five(r, D, m):
    """D is divisible by 5, so generate e_k backwards without dividing by D."""
    e, unit, valuation = (-1)**(r+1), 1, 0
    for k in range(r-1, 0, -1):
        yield k, e
        unit, valuation = _update(unit, valuation, k+1, r-k, 5, m)
        choose = unit * pow(5, valuation, m) % m
        e = ((choose if k & 1 else -choose) - D*e) % m


def _factorial_prefixes(r, D, requests, stats):
    """Request P_k modulo m=p**f, adding floor(k/p) digits of p-adic precision.

    Transfer (x,y,z) denotes the matrix with rows (x,0,0), (y,z,0)
    and (0,0,z). Each piece carries the exact incoming prefix vector.
    """
    by_index = {}
    for k, p, m in requests:
        loss = p**(k//p)  # k < r < p**2
        by_index.setdefault(k, []).append((p, m, loss))
        stats["large_prime_queries"] += 1
        stats["factorial_queries"] += int(loss > 1)
    answers = {}

    def build(lo, hi):
        if hi == lo+1:
            x = D*(r+1-lo)
            transfer = (x, x, lo) if lo else (1, 0, 1)
            modulus = prod(m*loss for _, m, loss in by_index.get(lo, ()))
            return transfer, modulus, lo, None
        mid = (lo+hi)//2
        left, right = build(lo, mid), build(mid, hi)
        (a, b, c), (x, y, z) = left[0], right[0]
        return (x*a, y*a+z*b, z*c), left[1]*right[1], left, right

    def apply(t, v):
        a, b, c = t
        x, y, z = v
        return a*x, b*x+c*y, c*z

    def visit(node, incoming):
        t, modulus, left, right = node
        if modulus == 1:
            return
        v = tuple(x % modulus for x in incoming)
        if right is not None:
            visit(left, v)
            visit(right, apply(left[0], v))
            return
        _, y, z = apply(t, v)
        k = left
        for p, m, loss in by_index[k]:
            u, d = (y % (m*loss))//loss, (z % (m*loss))//loss
            answers[k, p, m] = u * pow(d, -1, m) % m

    # Fixed-size pieces simplify this algebra check. No streaming memory claim.
    prefix = (1, 1, 1)
    for lo in range(0, r, 64):
        tree = build(lo, min(r, lo+64))
        visit(tree, prefix)
        prefix = apply(tree[0], prefix)
        stats["factorial_pieces"] += 1
    return answers


def _corrections(starts, a, D, r, U, primes, stats):
    """One prime-fraction correction T per start, with F_r - T integral."""
    result = [Fraction(0) for _ in starts]
    requests, large = set(), []
    C = D+1

    def coefficient(P, k, m):
        return (pow(C, r, m) - P) * pow(D*pow(-D, k, m), -1, m) % m

    def add(c, A, k, e, p, m):
        v, u = _strip(A+a*k, p)
        return (c - a*k*e*(m//p**v)*pow(u, -1, m)) % m

    for p in primes:
        if p > U:
            break
        inv = pow(a, -1, p)
        low = [(-A*inv) % p for A in starts]
        if p*p <= r or (p == 5 and D % 5 == 0):
            E, m = 1, p
            while m*p <= U:
                E, m = E+1, m*p
            sums = [0]*len(starts)
            if p == 5 and D % 5 == 0:
                stats["five_rows"] += 1
                for k, e in _backwards_five(r, D, m):
                    for j, b in enumerate(low):
                        if k % p == b:
                            sums[j] = add(sums[j], starts[j], k, e, p, m)
            else:
                stats["small_prime_rows"] += 1
                # For k=hp+b the multiplier 1/(D*(-D)**k) changes
                # by a fixed factor per high digit, shared by all starts.
                wanted = set(low)
                cr, step = pow(C, r, m), pow(-D, -p, m)
                inverse = {b: pow(D*pow(-D, b, m), -1, m) for b in wanted}
                for x, row in _small_rows(p, E, D, r, wanted):
                    terms = {b: (cr-P)*inverse[b] % m for b, P in row.items()}
                    for j, b in enumerate(low):
                        if b in terms:
                            sums[j] = add(sums[j], starts[j], x+b, terms[b], p, m)
                    for b in wanted:
                        inverse[b] = inverse[b]*step % m
            for j, c in enumerate(sums):
                result[j] += Fraction(c, m)
            continue

        for j, b in enumerate(low):
            if b >= r:
                continue
            requests.add((b, p, p))
            special, m = None, p
            if p*p <= U:
                k = -starts[j]*pow(a, -1, p*p) % (p*p)
                if k < r:
                    special = k
                    m = p**_strip(starts[j]+a*k, p)[0]
                    requests.add((k, p, m))
            large.append((j, b, p, special, m))

    prefixes = _factorial_prefixes(r, D, requests, stats)
    for j, b, p, special, m in large:
        q, r0 = divmod(r, p)
        base, high = prefixes[b, p, p], pow(C, r0, p)
        cr, inverse = pow(C, r, p), pow(D*pow(-D, b, p), -1, p)
        # Fermat reduces (-D)**(-p) to (-D)**(-1) modulo p. Only
        # the single possible higher-power occurrence needs a new inverse.
        step = pow(-D, -1, p) if q else 1
        c, before, w = 0, 0, 1
        for h, k in enumerate(range(b, r, p)):
            if k == special:
                e = coefficient(prefixes[k, p, m], k, m)
            else:
                e = (cr - high*before - w*base)*inverse % p
            c = add(c, starts[j], k, e, p, m)
            if k+p < r:
                before = (before+w) % p
                w = w*D*(q-h)*pow(h+1, -1, p) % p
                inverse = inverse*step % p
        result[j] += Fraction(c, m)
    return result


def _terminal(A, a, C, r):
    term = total = Fraction(1)
    for k in range(1, r):
        term *= Fraction(a*k, C*(A+a*k))
        total += term
    return total


def euler_batch(starts, a, D, r, U, primes, stats):
    """Return exact H_r(A) for each positive odd A in starts.

    Supply an increasing list of all odd primes through U, which must
    bound A+a*(r-1) for every A. Counters accumulate across invocations.
    """
    starts = tuple(starts)
    for field in ("batch_rows", "terminal_rows", "small_prime_rows", "five_rows",
                  "large_prime_queries", "factorial_queries", "factorial_pieces"):
        stats.setdefault(field, 0)
    if not starts:
        return []
    if D not in (-16, 25, 640000, 25000000) or a < 2 or a & (a-1):
        raise ValueError("expected a supported D and power-of-two step a >= 2")
    if r < 1 or any(A <= 0 or A % 2 == 0 or A+a*(r-1) > U for A in starts):
        raise ValueError("expected positive row length and odd starts within U")
    C = D+1
    K = (abs(C)-1).bit_length()
    levels = []
    while r > max(isqrt(U)+1, 2*(K+9)):
        d = (abs(C)*min(starts)//(a*r)).bit_length()-1
        if d <= K:
            break
        s = (K*r + 8 + d-1)//d
        if s >= r:
            break
        stats["batch_rows"] += 1
        levels.append((r, _corrections(starts, a, D, r, U, primes, stats)))
        r = s
    stats["terminal_rows"] += 1
    values = [_terminal(A, a, C, r) for A in starts]
    for r, corrections in reversed(levels):
        scale = C**(r-1)
        # |scale * (H_r - H_s)| < 1/128 and F_r - T is an integer.
        values = [(round(scale*h - t) + t) / scale for h, t in zip(values, corrections)]
    return values


def _check():
    """Compare batches with a backward recurrence for the defining sum."""
    import random

    def direct(A, a, D, r):
        total = Fraction(1)
        for k in range(r-1, 0, -1):
            total = 1 + total*Fraction(a*k, (D+1)*(A+a*k))
        return total

    primes = [p for p in range(3, 8001, 2)
              if all(p % d for d in range(3, isqrt(p)+1, 2))]
    rng, stats, checks = random.Random(88), {}, 0
    for D in (-16, 25, 640000, 25000000):
        for a in (2, 4, 8):
            for r in (1, 13, 71, 102, 137, 169, 200):
                starts = [1143, 2201, 1045, 2201, rng.randrange(2001, 5001, 2)]
                found = euler_batch(starts, a, D, r, 8000, primes, stats)
                if found != [direct(A, a, D, r) for A in starts]:
                    raise AssertionError((D, a, r, starts))
                checks += len(starts)
        # 1143 + 2*20 = 7*13**2, with 13 > sqrt(137) and 20 >= 13.
        starts = [1143, 2201, 1045, 2201]
        extra = {}
        found = euler_batch(starts, 2, D, 137, 3001, primes, extra)
        if found != [direct(A, 2, D, 137) for A in starts]:
            raise AssertionError((D, "prime power"))
        if (not extra["factorial_queries"] or not extra["small_prime_rows"]
                or bool(extra["five_rows"]) != (D % 5 == 0)):
            raise AssertionError((D, "branch coverage", extra))
        checks += len(starts)
        for field, value in extra.items():
            stats[field] += value
    print(f"PASS {checks} exact Euler sums", stats)


if __name__ == "__main__":
    _check()
