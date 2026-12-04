"""Independent attacks on the resultant, the profile criterion and its sharpness."""

from collections import Counter
from itertools import product
from math import comb, factorial, isqrt
from polynomial_profiles import A21, B28  # These two certificate vectors are the only shared data.


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def newton_sums(desc, count):
    degree = len(desc) - 1
    sums = [degree]
    for n in range(1, count + 1):
        if n <= degree:
            value = -n * desc[n]
            value -= sum(desc[j] * sums[n - j] for j in range(1, n))
        else:
            value = -sum(desc[j] * sums[n - j] for j in range(1, degree + 1))
        sums.append(value)
    return sums


def audit_resolvent():
    f = [1, 0, -7, -14, -7, 0, -7, 2]
    g = [1, 0, 0, 0, -14, -14, 7, 22]
    p, q = newton_sums(f, 49), newton_sums(g, 49)
    totals = [sum(comb(n, j) * p[j] * q[n - j] for j in range(n + 1))
              for n in range(50)]
    coeff = [1]
    for n in range(1, 50):
        v, rem = divmod(-sum(coeff[i] * totals[n - i] for i in range(n)), n)
        require(rem == 0, "non-integral Newton coefficient")
        coeff.append(v)
    predicted = [
        sum(A21[i] * B28[n - i] for i in range(22) if 0 <= n - i <= 28)
        for n in range(50)
    ]
    require(coeff[::-1] == predicted, "pair-sum model disagrees with factor certificate")
    print("Resolvent coefficient-by-coefficient via 49 Newton sums: passed.")


def act(cols, v):
    ans = 0
    for j in range(3):
        if v & (1 << j):
            ans ^= cols[j]
    return ans


def dot(x, y):
    return (x & y).bit_count() % 2


def dual_fix(cols, z):
    return all(dot(z, col) == ((z >> j) & 1) for j, col in enumerate(cols))


def audit_gassmann_actions():
    pts = range(1, 8)
    group = [c for c in product(pts, repeat=3) if all(act(c, v) for v in pts)]
    require(len(group) == 168, "binary invertible 3 by 3 group")
    types = Counter()
    for c in group:
        fp = sum(act(c, v) == v for v in pts)
        fh = sum(dual_fix(c, z) for z in pts)
        require(fp == fh, "different point and line characters")
        types[fp] += 1
    require(types == {0: 48, 1: 98, 3: 21, 7: 1}, "unexpected character distribution")
    stabilizer = [c for c in group if act(c, 1) == 1]
    require(len(stabilizer) == 24, "point stabilizer order")
    require(all(any(not dual_fix(c, z) for c in stabilizer) for z in pts),
            "point action unexpectedly admits a point-to-line equivariant map")
    print("168 binary matrices: point/line characters identical; stabilizers nonconjugate.")


def audit_interpolation():
    for r in range(1, 10):
        first_good = 2 * r + 7
        tested = []
        for p in range(first_good, first_good + 130):
            if any(p % q == 0 for q in range(2, isqrt(p) + 1)):
                continue
            base = set(range(1, 2 * r + 1))
            squares = [{x for x in range(p) if (x * x - 2 * ell * ell) % p == 0}
                       for ell in range(1, r + 1)]
            rows = []
            for j in range(r + 1):
                roots = base.intersection(range(1, 2 * (r - j) + 1))
                for cell in squares[:j]:
                    roots |= cell
                rows.append(len(roots) - 1)
            split = pow(2, (p - 1) // 2, p) == 1
            expect = [2 * r - 1 if split else 2 * r - 2 * j - 1 for j in range(r + 1)]
            if rows != expect:
                # A rational root coalesced with a quadratic root. Its
                # resultant vanishes modulo p, so this prime belongs to S.
                require(split, "root collision at an inert prime")
                continue
            if not split:
                tested.append(rows)
        require(len(tested) >= r, "too few distinct good inert primes")
        coefficients = [(-1) ** j * comb(r, j) for j in range(r + 1)]
        row = [1] * (r + 1)
        for order in range(r + 1):
            moment = sum(x * c for x, c in zip(row, coefficients))
            require(moment == (0 if order < r else 2 ** r * factorial(r)),
                    f"degree-{2*r} cancellation with a product of {order} primes")
            if order < r:
                row = [x * y for x, y in zip(row, tested[order])]
    print("Real polynomial families of degrees 2 through 18: all sharp moments replayed.")


if __name__ == "__main__":
    audit_resolvent()
    audit_gassmann_actions()
    audit_interpolation()
