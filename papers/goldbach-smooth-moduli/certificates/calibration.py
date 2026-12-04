"""Arithmetic-only tests for prime-threshold crossing and exact divisor signs."""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm, prod


def factor_table(limit):
    divisors = [[] for _ in range(limit + 1)]
    for p in range(2, limit + 1):
        if not divisors[p]:
            for j in range(p, limit + 1, p):
                divisors[j].append(p)
    return divisors


def signed_log_form(terms):
    if not terms:
        return 0
    common = lcm(*(w.denominator for _, w in terms))
    positive = 1
    negative = 1
    for base, weight in terms:
        exponent = int(weight * common)
        if exponent > 0:
            positive *= base**exponent
        elif exponent < 0:
            negative *= base**(-exponent)
    return (positive > negative) - (positive < negative)


def check():
    pf = factor_table(80)
    trials = windows = nonzero = zeroes = 0
    for n in range(12, 305, 2):
        for start, end in ((3, 16), (8, 29), (12, 42)):
            weights = {}
            for d in range(start + 1, end + 1):
                primes = pf[d]
                if prod(primes) != d or gcd(d, n) != 1:
                    continue
                phi = prod(p - 1 for p in primes)
                weights[d] = Fraction(-(-1)**len(primes), phi)
            grouped = {}
            for d, w in weights.items():
                grouped.setdefault(pf[d][-1], []).append((d,w))
            path = []
            for p in sorted(grouped):
                prefix = [(d,w) for d,w in weights.items() if pf[d][-1] <= p]
                earlier = [(d,w) for d,w in weights.items() if pf[d][-1] < p]
                assert set(prefix) - set(earlier) == set(grouped[p])
                for d, w in grouped[p]:
                    radical = d//p
                    assert all(v < p for v in pf[radical])
                    assert abs(w) == Fraction(1,(p-1)*prod(v-1 for v in pf[radical]))
                by_prime = {}
                for d,w in prefix:
                    for v in pf[d]:
                        by_prime[v] = by_prime.get(v, Fraction(0)) + w
                val = signed_log_form(prefix)
                assert val == signed_log_form(list(by_prime.items()))
                path.append(val)
                trials += 1
            for i in range(len(path)):
                for j in range(i + 1, len(path)):
                    if path[i]*path[j] >= 0:
                        continue
                    h = next(k for k in range(i+1,j+1) if path[i]*path[k] <= 0)
                    assert h > i and path[i]*path[h-1] > 0
                    windows += 1
                    nonzero += path[h] != 0
    assert signed_log_form([(2,Fraction(2,7)),(4,Fraction(-1,7))]) == 0
    for seq in product(range(-2,3),repeat=5):
        if seq[0] > 0 and seq[-1] <= 0:
            j = next(i for i,x in enumerate(seq) if x <= 0)
            assert j >= 1 and abs(seq[j]) <= abs(seq[j]-seq[j-1])
            zeroes += seq[j]==0
    assert windows and nonzero and zeroes
    for m in range(2,1001):
        n = (1<<m) + ((m*m)%97)
        ell = (n-1).bit_length()
        big_j = (ell-1).bit_length()
        q = isqrt(n) >> (big_j*big_j)
        assert (q << (big_j*big_j))**2 <= n < ((q+1) << (big_j*big_j))**2
    print(f"PASS {trials} exact smoothness thresholds; {windows} actual sign-crossing brackets; "
          f"{zeroes} first hits equal to zero; 999 integer square-root cutoffs.")


if __name__ == "__main__":
    check()
