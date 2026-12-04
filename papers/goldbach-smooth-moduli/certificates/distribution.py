"""Exact finite endpoint and sign attacks for distribution.tex; standard Python."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, lcm, log, prod


def check(ok, failure):
    if not ok:
        raise ArithmeticError(failure)


def prime_table(limit):
    spf = list(range(limit + 1))
    for p in range(2, isqrt(limit) + 1):
        if spf[p] == p:
            for j in range(p * p, limit + 1, p):
                if spf[j] == j:
                    spf[j] = p
    return spf, [j for j in range(2, limit + 1) if spf[j] == j]


def factor(n, spf):
    result = Counter()
    while n > 1:
        p = spf[n]
        result[p] += 1
        n //= p
    return result


def divisors(factorization):
    vals = [1]
    for p, exponent in factorization.items():
        vals = [v * p**i for v in vals for i in range(exponent + 1)]
    return vals


def literal_d(n):
    return isqrt(n // isqrt(isqrt(n)))


def active_band(n, smooth_limit, spf):
    d = isqrt(n) + 1
    result = {}
    while d**40 <= n**21:
        f = factor(d, spf)
        if gcd(n, d) == 1 and all(p < smooth_limit and e == 1 for p, e in f.items()):
            result[d] = ((-1)**len(f), prod(p - 1 for p in f), sorted(f))
        d += 1
    return result


def endpoint(n, d, k):
    return max(0, min(n - 2, n - k * d - 1))


def sign_log_form(form):
    """Compare two positive integers after clearing rational log coefficients."""
    denominator = lcm(*(c.denominator for c in form.values()))
    left = right = 1
    for p, c in form.items():
        k = int(c * denominator)
        if k > 0:
            left *= p**k
        elif k < 0:
            right *= p**(-k)
    return (left > right) - (left < right)


def literal_rows():
    _, primes = prime_table(180)
    queries = 0
    for n in range(4, 152, 2):
        pn = [p for p in primes if p <= n - 2]
        for d in range(1, n + 2):
            feasible = [p for p in pn if (n - p) % d == 0 and n % p]
            hits = [p for p in pn if (n - p) % d == 0]
            if gcd(d, n) != 1:
                check(not feasible, (n, d, "nonunit row"))
            else:
                removed = [p for p in pn if n % p == 0 and (n // p - 1) % d == 0]
                check(sorted(set(hits) - set(removed)) == feasible, (n, d, "p|n exclusion"))
                unit_primes = [p for p in pn if d % p]
                local_primes = [p for p in pn if gcd(p, d) == 1]
                check(unit_primes == local_primes, (n, d, "mean denominator"))
                residues = Counter(p % d for p in unit_primes)
                check(sum(residues.values()) == len(unit_primes), (n, d, "reduced-class mass"))
                if d <= 44:
                    units = [a for a in range(d) if gcd(a,d) == 1]
                    for p in pn:
                        centered = sum(int((n-p) % d == 0) - int((a-p) % d == 0)
                                       for a in units)
                        local = len(units) * int(p in feasible) - int(p in unit_primes)
                        correction = len(units) * int(p in removed)
                        check(centered == local + correction, (n,d,p,"local center or sign"))
            upper = (n - 1) // d + 2
            choices = sorted({0, 1, 2, min(5, upper), upper // 2, upper - 1, upper})
            for i, k0 in enumerate(choices):
                for k1 in choices[i:]:
                    low, high = endpoint(n, d, k1), endpoint(n, d, k0)
                    by_cofactor = [p for p in feasible if k0 < (n-p)//d <= k1]
                    by_endpoints = [p for p in feasible if low < p <= high]
                    check(by_cofactor == by_endpoints, (n, d, k0, k1, "endpoint"))
                    queries += 1
    print(f"Checked {queries} cofactor windows, including nonunits, p=2 and clipped endpoints.")


def scaled_logs(pair_form, n):
    return sum(c * log(p) * log(q) for (p, q), c in pair_form.items()) / n


def beyond_root(n, spf, primes):
    # Fixed Y is an arithmetic experiment. It is not the theorem's n^delta.
    y = 29
    band = active_band(n, y, spf)
    raw_by_divisor = Counter()
    raw_by_complement = Counter()
    excluded = 0
    max_k = 0
    for d, (mu, phi, pf) in band.items():
        for p in range(n % d, n - 1, d):
            if p < 2 or spf[p] != p:
                continue
            if n % p == 0:
                excluded += 1
                continue
            max_k = max(max_k, (n-p)//d)
            for ell in pf:
                raw_by_divisor[tuple(sorted((ell, p)))] += mu
    d0 = literal_d(n)
    for p in primes[:bisect_right(primes, n - 2)]:
        if n % p == 0:
            continue
        for k in divisors(factor(n - p, spf)):
            if gcd(k, n) != 1 or not p + k*d0 < n or k > (n-1)//(d0+1):
                continue
            d = (n-p)//k
            if d not in band:
                continue
            for ell in band[d][2]:
                raw_by_complement[tuple(sorted((p, ell)))] += band[d][0]
    check(raw_by_complement == raw_by_divisor, (n, "original k,p sum differs"))
    check(max_k * max_k < n, (n, "cofactor did not cross the square root"))
    mask = Counter()
    previous_sign = 0
    crossings = []
    for d, (mu, phi, pf) in band.items():
        delta = {ell: Fraction(-mu, phi) for ell in pf}
        for ell, c in delta.items():
            mask[ell] += c
        sign = sign_log_form(mask)
        if previous_sign and sign != previous_sign:
            # With sign reversal, |new partial sum| never exceeds |last jump|.
            compare = Counter({ell: -sign*c for ell, c in mask.items()})
            for ell, c in delta.items():
                compare[ell] += abs(c)
            check(sign_log_form(compare) >= 0, (n, d, "first-crossing error"))
            crossings.append(d)
        previous_sign = sign
    model = -sum(c * log(p) for p, c in mask.items())
    return (n, len(band), excluded, max_k, crossings, scaled_logs(raw_by_divisor,n), model)


def crt_and_powers():
    spf, primes = prime_table(1024)
    for n in (32, 64, 126, 256, 330, 1024):
        selected = [2, 3, 5, 7, 11, 13]
        full = prod(selected)
        patched = sum((n % p or 1) * (full//p) * pow(full//p, -1, p) for p in selected) % full
        check(gcd(patched, full) == 1, "CRT class is not globally a unit")
        for d in divisors({p: 1 for p in selected}):
            if gcd(n,d) == 1:
                check((patched-n) % d == 0, (n,d,"CRT consistency"))
        # The exceptional p^j=n contributes in every unit class at t=n,
        # and in no such class at the literal terminal point n-2.
        powers = []
        for p in primes:
            v = p*p
            while v <= n:
                powers.append((v,p))
                v *= p
        moduli = [d for d in range(1, isqrt(n)+2) if gcd(d,n) == 1]
        for t in (n-2,n):
            direct = Counter(p for d in moduli for v,p in powers
                             if v <= t and (n-v) % d == 0)
            rearranged = Counter()
            for v,p in powers:
                if v > t:
                    continue
                if v == n:
                    rearranged[p] += len(moduli)
                else:
                    rearranged[p] += sum(d in moduli for d in divisors(factor(n-v,spf)))
            check(direct == rearranged, (n,t,"prime-power treatment"))
    print("CRT patch for n with several small factors and the n=p^j endpoint passed.")


if __name__ == "__main__":
    literal_rows()
    crt_and_powers()
    targets = (50002, 50010, 55592, 58354, 65536, 99998, 116658, 120120, 262144)
    spf, primes = prime_table(max(targets))
    for n in targets:
        n, size, removed, max_k, crossings, raw, model = beyond_root(n, spf, primes)
        print(f"n={n} Y=29 count={size} p|n-hits={removed} max-k={max_k} "
              f"zero-crossings={crossings} raw/n={raw:.8f} length-model/n={model:.8f}")
