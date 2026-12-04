"""Exact finite checks for the prime-divisor and sampling identities.

Run with Python 3. All comparisons use integers or fractions. These
checks exercise identities in the analytic proof on specified finite
sets. They do not approximate the infinite product or prove a limit.
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, prod


PRIMES = (2, 3, 5, 7, 11)
PATTERNS = (
    (0, 1),
    (-2, 4),
    (0, 1, 2),
    (0, 2, 6),
    (1, 7, 13),
    (0, 12, 24, 36),
    (-3, -2, 0, 3),
    (0, 1, 2, 3, 4),
    (0, 1, 5, 6, 10, 11),
)


def raw_local(prime, residue_count, size):
    """Unrooted local singular-series factor."""
    return F(prime - residue_count, prime) * F(prime, prime - 1) ** size


def local_states(prime, pattern):
    maximum = F(prime, prime - 1) ** (len(pattern) - 1)
    alternative = raw_local(prime, len({a % prime for a in pattern}), len(pattern))
    return maximum, alternative


def assert_equal(left, right, context):
    if left != right:
        raise AssertionError(f"{context}: {left} != {right}")


def check_euler_averages():
    prime_products = 0
    residue_comparisons = 0
    exceptional = {"zero": 0, "equal": 0, "above_one": 0}
    for pattern in PATTERNS:
        size = len(pattern)
        g = gcd(*(b - pattern[0] for b in pattern[1:]))
        for p in PRIMES:
            maximum, alternative = local_states(p, pattern)
            assert_equal(maximum == alternative, g % p == 0, ("radical", pattern, p))
            if alternative == 0:
                exceptional["zero"] += 1
            if alternative == maximum:
                exceptional["equal"] += 1
            if 1 < alternative < maximum:
                exceptional["above_one"] += 1
            if not 0 <= alternative <= maximum:
                raise AssertionError(("local bound", pattern, p))
        for last in range(1, len(PRIMES) + 1):
            ps = PRIMES[:last]
            modulus = prod(ps)
            states = {p: local_states(p, pattern) for p in ps}
            local_by_residue = {
                p: [raw_local(p, len({r * a % p for a in pattern}), size) for r in range(p)]
                for p in ps
            }
            moments = [F(0), F(0), F(0)]
            for n in range(modulus):
                direct = prod(local_by_residue[p][n % p] for p in ps)
                binary = prod(states[p][0 if n % p == 0 else 1] for p in ps)
                assert_equal(direct, binary, ("dilation", pattern, ps, n))
                residue_comparisons += 1
                for j in range(1, len(moments) + 1):
                    moments[j - 1] += direct**j
            for j, total in enumerate(moments, start=1):
                moment = prod(
                    (states[p][0] ** j + (p - 1) * states[p][1] ** j) / p
                    for p in ps
                )
                assert_equal(total / modulus, moment, ("Euler moment", pattern, ps, j))
                base_moment = prod(
                    (F(p, p - 1) ** ((size - 1) * j) + p - 1) / p for p in ps
                )
                comparison = F(1)
                for p in ps:
                    maximum, alternative = states[p]
                    scaled_max = maximum**j
                    absence = (p - 1) / (scaled_max + p - 1)
                    comparison *= 1 - absence * (1 - alternative**j)
                assert_equal(moment / base_moment, comparison, ("tilt", pattern, ps, j))
                prime_products += 1
    if not all(exceptional.values()):
        raise AssertionError(("missing finite-prime regimes", exceptional))
    return residue_comparisons, prime_products, exceptional


def check_defect_series():
    """Derive the logarithmic coefficients a second way from the raw series."""
    count = 0
    for k in range(2, 75):
        raw = [F(1)]
        for j in range(1, 5):
            raw.append(F(comb(k + j - 1, j) - k * comb(k + j - 2, j - 1)))
        log_coefficients = [F(0)]
        for j in range(1, 5):
            convolution = sum(h * log_coefficients[h] * raw[j - h] for h in range(1, j))
            log_coefficients.append(raw[j] - F(convolution, j))
        for j in range(1, 5):
            minus_log_root = -log_coefficients[j] / (k - 1)
            target = F(k**j - k, j * (k - 1))
            assert_equal(minus_log_root, target, ("logarithmic defect", k, j))
            count += 1
        assert_equal(-log_coefficients[2] / (k - 1), F(k, 2), ("kappa", k))
    return count


def count_progression(left, length, modulus, residue):
    return (left + length - residue) // modulus - (left - residue) // modulus


def check_finite_interval():
    large_primes = (7, 11, 13, 17)
    modulus = 30
    divisor_classes = 0
    conditional_moments = 0
    for left, length in ((0, 213), (191, 379), (1001, 1100), (12041, 577)):
        for pattern in ((0, 1), (0, 2, 6), (0, 1, 2, 3, 4)):
            increments = {}
            for p in large_primes:
                maximum, alternative = local_states(p, pattern)
                increments[p] = (maximum / alternative) ** 2 - 1
            for r in range(modulus):
                targets = [n for n in range(left + 1, left + length + 1) if n % modulus == r]
                population = len(targets)
                assert_equal(population, count_progression(left, length, modulus, r), "class")
                squarefree_expectation = F(0)
                for size in range(1, len(large_primes) + 1):
                    for primes in combinations(large_primes, size):
                        d = prod(primes)
                        combined = (r * pow(d, -1, modulus) % modulus) * d
                        actual = sum(n % d == 0 for n in targets)
                        counted = count_progression(left, length, modulus * d, combined)
                        assert_equal(actual, counted, ("CRT", left, length, r, d))
                        frequency = F(counted, population)
                        if abs(frequency - F(1, d)) > F(2 * modulus, length - modulus):
                            raise AssertionError(("rounding error", left, length, r, d))
                        squarefree_expectation += prod(increments[p] for p in primes) * frequency
                        divisor_classes += 1
                direct = sum(
                    prod(1 + increments[p] for p in large_primes if n % p == 0) - 1
                    for n in targets
                ) / F(population)
                assert_equal(direct, squarefree_expectation, ("residue moment", left, r, pattern))
                conditional_moments += 1
    return divisor_classes, conditional_moments


def check_joint_conditioning():
    modulus = prod(PRIMES)
    thresholds = (F(1), F(3, 2), F(2), F(5, 2), F(3), F(4))
    choices = (PATTERNS[0], PATTERNS[2], PATTERNS[-2])
    conditions = 1 << len(choices)
    counts = [[0] * conditions for _ in thresholds]
    product_counts = [[0] * conditions for _ in thresholds]
    precomputed = {
        (p, a): [raw_local(p, len({r * v % p for v in a}), len(a)) for r in range(p)]
        for p in PRIMES for a in choices
    }

    def increment(table, totient_ratio, raw_shapes, multiplicity):
        for row, threshold in enumerate(thresholds):
            if totient_ratio <= threshold:
                continue
            mask = sum(1 << i for i, a in enumerate(choices)
                       if raw_shapes[i] > threshold ** (len(a) - 1))
            table[row][mask] += multiplicity

    for n in range(1, modulus + 1):
        values = [prod(precomputed[p, a][n % p] for p in PRIMES) for a in choices]
        # Truncate E to the same finite primes as the singular series.
        supported = prod(p for p in PRIMES if n % p == 0)
        if supported == n or n == 1:
            unit_count = sum(gcd(n, m) == 1 for m in range(1, n + 1))
            assert_equal(F(n, unit_count), prod(F(p, p - 1) for p in PRIMES if n % p == 0),
                         ("finite Euler totient", n))
        totient_ratio = prod(F(p, p - 1) for p in PRIMES if n % p == 0)
        increment(counts, totient_ratio, values, 1)
    for mask in range(1 << len(PRIMES)):
        included = [p for i, p in enumerate(PRIMES) if mask & (1 << i)]
        excluded = [p for p in PRIMES if p not in included]
        weight = prod(p - 1 for p in excluded)
        values = [prod(local_states(p, a)[int(p in excluded)] for p in PRIMES)
                  for a in choices]
        increment(product_counts, prod(F(p, p - 1) for p in included), values, weight)
    assert_equal(counts, product_counts, "joint cylinders conditional on a large totient ratio")
    return len(thresholds) * conditions


def main():
    residues, moments, exceptional = check_euler_averages()
    coefficients = check_defect_series()
    divisors, conditional = check_finite_interval()
    joint = check_joint_conditioning()
    print(f"PASS: {residues} direct dilations in complete primorial periods.")
    print(f"PASS: {moments} exact raw Euler moments and their tilted moment quotients.")
    print(f"PASS: finite local regimes exercised: {exceptional}.")
    print(f"PASS: {coefficients} logarithmic defect coefficients for 2 <= k <= 74.")
    print(f"PASS: {divisors} exact squarefree-divisor counts in single small residue classes.")
    print(f"PASS: {conditional} conditional product moments on finite intervals.")
    print(f"PASS: {joint} joint strict threshold cells, including boundary ties.")


if __name__ == "__main__":
    main()
