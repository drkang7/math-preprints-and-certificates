"""Reproduce the arithmetic and finite Fourier checks for the signed quadratic mean.

Only the Python standard library is needed.  Exact checks use integers or
fractions.  The final direct evaluations of the test trigonometric polynomial
are floating point and are reported separately.
"""

from cmath import exp as complex_exp
from fractions import Fraction
from functools import cache
from math import ceil, exp, gcd, isqrt, log, pi, sqrt
from random import Random


FAMILIES = ((2, 0, 0), (1, 1, 0), (6, -8, 30), (5, -7, 4), (30, 0, 0))


def polynomial(family, value):
    a, b, c = family
    return (a * value + b) * value + c


def trim(coeff):
    while len(coeff) > 1 and coeff[-1] == 0:
        coeff.pop()
    return coeff


def monic_division(dividend, divisor):
    remainder = trim(dividend[:])
    quotient = [0] * max(1, len(remainder) - len(divisor) + 1)
    while len(remainder) >= len(divisor):
        shift = len(remainder) - len(divisor)
        factor = remainder[-1]
        quotient[shift] = factor
        for index, coeff in enumerate(divisor):
            remainder[index + shift] -= factor * coeff
        trim(remainder)
    return trim(quotient), remainder


@cache
def cyclotomic(modulus):
    value = [-1] + [0] * (modulus - 1) + [1]
    for divisor in range(1, modulus):
        if modulus % divisor == 0:
            value, remainder = monic_division(value, cyclotomic(divisor))
            assert remainder == [0]
    return value


def exact_gauss():
    verified = 0
    degenerate = 0
    for q in range(1, 36):
        mod_poly = cyclotomic(q)
        for family in FAMILIES:
            a, b, _ = family
            values = [polynomial(family, t) for t in range(q)]
            for numerator in range(q):
                if gcd(numerator, q) != 1:
                    continue
                for k in sorted({0, 1 % q, q // 3, q // 2, q - 1}):
                    # Left side is the literal expansion of |sum e(.)|^2.
                    distribution = {}
                    for t, val in enumerate(values):
                        exponent = (-numerator * val - k * t) % q
                        distribution[exponent] = distribution.get(exponent, 0) + 1
                    difference = [0] * q
                    for x, count_x in distribution.items():
                        for y, count_y in distribution.items():
                            difference[(x - y) % q] += count_x * count_y
                    active = 0
                    for h in range(q):
                        if (2 * a * numerator * h) % q == 0:
                            phase = (-numerator * (a * h * h + b * h) - k * h) % q
                            difference[phase] -= q
                            active += 1
                    assert active == gcd(2 * a, q)
                    assert monic_division(difference, mod_poly)[1] == [0]
                    verified += 1
                    degenerate += int(gcd(2 * a, q) > 1)
    return verified, degenerate


def last_convergent(value, maximum):
    u, v = value.numerator, value.denominator
    p0, q0, p1, q1 = 0, 1, 1, 0
    while v:
        digit, rem = divmod(u, v)
        p2, q2 = digit * p1 + p0, digit * q1 + q0
        if q2 > maximum:
            break
        p0, q0, p1, q1 = p1, q1, p2, q2
        u, v = v, rem
    return Fraction(p1, q1)


def modular_distance(value):
    residue = value % 1
    return min(residue, 1 - residue)


def dirichlet_coverage():
    rng = Random(20261201)
    minor = major = 0
    for mscale in (64, 91, 128, 189, 256, 317):
        x = mscale ** 2
        pmax = mscale // 12
        limit = (x + pmax - 1) // pmax
        assert 2 * pmax ** 2 < x
        samples = {Fraction(rng.randrange(12 * limit + 1), 12 * limit + 1)
                   for _ in range(500)}
        for q in range(1, pmax + 1):
            for numerator in range(q):
                if gcd(numerator, q) == 1:
                    samples.update(((Fraction(numerator, q) + Fraction(j * pmax, 2 * q * x)) % 1
                                    for j in (-3, -2, -1, 0, 1, 2, 3)))
        for alpha in samples:
            is_major = any(modular_distance(q * alpha) <= Fraction(pmax, x)
                           for q in range(1, pmax + 1))
            approximation = last_convergent(alpha, limit)
            q = approximation.denominator
            assert q <= limit
            assert abs(alpha - approximation) * q <= Fraction(1, limit)
            if is_major:
                major += 1
            else:
                assert pmax < q
                minor += 1
    return major, minor


def kernel_checks():
    separation_checks = numerical_checks = 0
    largest_ratio = 0.0
    for family in FAMILIES:
        a, _, _ = family
        for mscale in (128, 257, 512, 1041):
            x = mscale ** 2
            points = [(m, polynomial(family, m)) for m in range(1, 3 * mscale + 1)
                      if x < polynomial(family, m) <= 2 * x]
            increments = [polynomial(family, m + 1) - n for m, n in points]
            assert min(increments) > 0
            # The proof uses a fixed constant depending on f, valid beyond X0(f).
            step_bound = 6 * (1 + isqrt(a))
            pmax = max(1, mscale // (8 * step_bound))
            den_limit = (x + pmax - 1) // pmax
            assert max(increments) * pmax <= Fraction(x, 8)
            for q in sorted({1, 2, pmax, pmax + 1, 2 * pmax + 1, den_limit // 2, den_limit}):
                for k in sorted({0, 1 % q, q // 2, q - 1}):
                    for sign in (-1, 1):
                        beta = Fraction(sign * pmax, q * x)
                        for inc in (min(increments), max(increments)):
                            delta = Fraction(k, q) - beta * inc
                            if k:
                                assert modular_distance(delta) >= Fraction(min(k, q - k), 2 * q)
                            else:
                                assert modular_distance(delta) == abs(beta * inc)
                            separation_checks += 1
                for residue in sorted({0 if q == 1 else 1, q - 1, q // 2 + 1}):
                    if gcd(residue, q) != 1:
                        continue
                    for z in (0, -1, 1, -3, 3):
                        beta = Fraction(z * pmax, 3 * q * x)
                        alpha = Fraction(residue, q) + beta
                        h = 1 + x * abs(beta)
                        normal = mscale / (sqrt(q) * float(h)) + sqrt(q) * log(2 * q)
                        for part in (points, points[:max(1, len(points) // 3)]):
                            val = sum(exp(n / x) * complex_exp(-2j * pi * float((n * alpha) % 1))
                                      for _, n in part)
                            ratio = abs(val) / normal
                            assert ratio < 100 * sqrt(a)
                            largest_ratio = max(largest_ratio, ratio)
                            numerical_checks += 1
    return separation_checks, numerical_checks, largest_ratio


if __name__ == '__main__':
    gauss, bad_gcd = exact_gauss()
    major, minor = dirichlet_coverage()
    increments, samples, worst = kernel_checks()
    print(f'Exact quadratic Gauss identities: {gauss:,}; noncoprime 2A,q cases: {bad_gcd:,}.')
    print(f'Exact arc-membership and Dirichlet tests: {major:,} major, {minor:,} minor.')
    print(f'Exact phase-increment endpoint separation tests: {increments:,}.')
    print(f'Floating weighted-kernel tests: {samples:,}; maximal observed normalized magnitude {worst:.7f}.')
