"""Attack the finite Fourier, Ramanujan and restriction identities in the fourth-moment transfer."""
from fractions import Fraction as F
from math import gcd, isqrt
from collections import Counter


def mobius(n):
    primes = 0
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            n //= p
            primes += 1
            if n % p == 0:
                return 0
    return (-1) ** (primes + (n > 1))


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def check():
    # The entire finite Fourier series is queried at a conductor multiple
    # and at numbers sharing a proper divisor. Both enter the infinite tail.
    comparisons = 0
    for q in range(1, 70):
        ds = divisors(q)
        for n in range(1, 111):
            def ram(k):
                return sum(d * mobius(k // d) for d in divisors(gcd(k, n)))
            assert sum(ram(k) for k in ds) == q * (n % q == 0)
            assert abs(ram(q)) <= gcd(n, q)
            comparisons += 1
    # A cyclic analogue of the damped prime-pair coefficient is exact when
    # the represented sum is below the period and the support has no wrap.
    period = 157
    step = F(3, 4)
    support = {p: p.bit_length() for p in range(2, 75)
               if all(p % d for d in range(2, isqrt(p) + 1))}
    direct = Counter()
    damped = Counter()
    for p, v in support.items():
        for q, w in support.items():
            direct[p + q] += v*w
            damped[(p + q) % period] += step**p*v * step**q*w
    assert all(damped[n] == direct[n] * step**n for n in range(period))
    # The estimate on the signed error of the squared sums must allow
    # either sign and complex cross terms.
    for x in (0, 1, -2, 3):
        for y in (0, 1, -3, 4):
            for u in (-2, 0, 3):
                for v in (0, 2, 5):
                    # 2E M + E² = E(2M+E), evaluated as exact |.|².
                    E2, M2 = x*x + y*y, u*u + v*v
                    lhs = E2*((2*u+x)**2 + (2*v+y)**2)
                    assert lhs <= 2*E2**2 + 8*E2*M2
    # The additive-energy identities are tested on diagonal, full and
    # sparse sets and on a noninjective polynomial.
    energies = 0
    for mask in range(1, 256):
        A = [i+1 for i in range(8) if mask & (1 << i)]
        for a, b in ((1, 0), (-2, 13), (2, -18)):
            values = [a*n*n+b*n for n in A]
            differences = Counter(x-y for x in values for y in values)
            sums = Counter(x+y for x in values for y in values)
            assert sum(v*v for v in differences.values()) == sum(v*v for v in sums.values())
            assert differences[0] <= 2*len(A)
            for t, count in differences.items():
                if t:
                    assert count <= 2*len(divisors(abs(t)))
            energies += 1
    sigma = F(2, 5)
    known = {2:F(2,5), 3:F(11,20), 4:F(13,20)}
    for k in range(2, 121):
        q,b = (4,0) if k == 2 else ((8,1) if k <= 4 else (k*(k+1),k*(k-1)//2))
        exponent = (2*sigma*k+2*b)/q
        assert exponent == known.get(k, 1-F(6,5*(k+1)))
        assert exponent < (F(k)+2*b)/q
    assert 1 + 3*F(1,3) < F(12,5)
    assert 3 - 2*F(1,3) < F(12,5)
    assert min(F(1,2)-F(3,16), F(3,5)-F(3,8)) == F(9,40)
    print(f"Fourth-moment transfer: {comparisons} Ramanujan checks, {period} damped bins,")
    print(f"{energies} signed-polynomial energies and 119 degree exponents passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    check()
