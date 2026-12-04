"""Replay the finite certificates in polynomial-profiles.tex with standard Python."""

from fractions import Fraction
from math import comb, isqrt, prod


# Coefficients are in ascending degree throughout.
F = [2, -7, 0, -7, -14, -7, 0, 1]
G = [22, 7, -14, -14, 0, 0, 0, 1]
A21 = [
    -111224, -168490, 334460, 854924, 500780, -225225, -327712,
    39115, 68026, 14021, 28826, 45668, -10010, -23030, -8062,
    2142, 2002, 329, -98, -35, 0, 1,
]
B28 = [
    -446974328, -1347859968, -1149046920, -557009768, -19847058,
    294331548, 188764954, 177204604, 220928295, 123642428,
    13552112, -26306532, -17928057, -2438240, 74114, 540400,
    1116479, 244244, -116130, -27468, -7693, -3236, 1680, 644,
    63, 0, -14, 0, 1,
]


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def trim(poly):
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def mul(left, right):
    if not left or not right:
        return []
    ans = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            ans[i + j] += x * y
    return trim(ans)


def value(poly, x):
    result = 0
    for coeff in reversed(poly):
        result = result * x + coeff
    return result


def derivative(poly):
    return [i * poly[i] for i in range(1, len(poly))]


def resultant(left, right):
    """Sylvester determinant, evaluated by pivoted fraction-free elimination."""
    d, e = len(left) - 1, len(right) - 1
    rows = []
    for poly, shifts in ((left, e), (right, d)):
        for j in range(shifts):
            rows.append([0] * j + poly[::-1] + [0] * (shifts - 1 - j))
    sign, last = 1, 1
    for i in range(d + e - 1):
        if rows[i][i] == 0:
            pivot = next((j for j in range(i + 1, d + e) if rows[j][i]), None)
            if pivot is None:
                return 0
            rows[pivot], rows[i] = rows[i], rows[pivot]
            sign = -sign
        for j in range(i + 1, d + e):
            for k in range(i + 1, d + e):
                num = rows[i][i] * rows[j][k] - rows[j][i] * rows[i][k]
                rows[j][k], remainder = divmod(num, last)
                check(remainder == 0, "nonintegral Bareiss division")
            rows[j][i] = 0
        last = rows[i][i]
    return sign * rows[-1][-1]


def shift_reverse(poly, z):
    """The integer polynomial in x equal to poly(z-x)."""
    return [
        (-1) ** j * sum(poly[h] * comb(h, j) * z ** (h - j)
                        for h in range(j, len(poly)))
        for j in range(len(poly))
    ]


def reduce_mod(poly, modulus_poly, p):
    poly = trim([x % p for x in poly])
    divisor = trim([x % p for x in modulus_poly])
    check(bool(divisor), "division by zero polynomial")
    inverse = pow(divisor[-1], -1, p)
    while len(poly) >= len(divisor):
        shift = len(poly) - len(divisor)
        scale = poly[-1] * inverse % p
        for i, coeff in enumerate(divisor):
            poly[shift + i] = (poly[shift + i] - scale * coeff) % p
        trim(poly)
    return poly


def gcd_mod(left, right, p):
    left, right = trim([x % p for x in left]), trim([x % p for x in right])
    while right:
        left, right = right, reduce_mod(left, right, p)
    if not left:
        return []
    inv = pow(left[-1], -1, p)
    return [x * inv % p for x in left]


def frobenius_difference(poly, p, n):
    """Return X^(p^n)-X in F_p[X]/(poly) by binary powers."""
    power = p ** n
    result, base = [1], [0, 1]
    while power:
        if power & 1:
            result = reduce_mod(mul(result, base), poly, p)
        base = reduce_mod(mul(base, base), poly, p)
        power >>= 1
    result += [0] * max(0, 2 - len(result))
    result[1] -= 1
    return trim([x % p for x in result])


def root_list(poly, prime):
    return [x for x in range(prime) if value(poly, x) % prime == 0]


def primes(limit):
    return [
        p for p in range(2, limit + 1)
        if all(p % d for d in range(2, isqrt(p) + 1))
    ]


def verify_septics():
    check(resultant(F, derivative(F)) == -(2 ** 20 * 7 ** 8), "disc f")
    check(resultant(G, derivative(G)) == -(2 ** 8 * 7 ** 8 * 643 ** 2), "disc g")
    check(643 in primes(643), "643 must be prime")
    roots = {p: (root_list(F, p), root_list(G, p)) for p in (2, 7, 643)}
    check(roots == {2: ([0, 1], [0, 1]), 7: ([5], [6]),
                    643: ([282, 468, 577], [96, 490])}, "bad prime roots")
    for poly in (F, G):
        check(frobenius_difference(poly, 3, 7) == [], "irreducible: degree divides 7")
        check(gcd_mod(poly, frobenius_difference(poly, 3, 1), 3) == [1],
              "irreducible: no degree 1 factor")

    certificate = mul(A21, B28)
    check(len(certificate) == 50 and certificate[-1] == 1, "resolvent degree")
    for z in range(50):
        det = resultant(F, shift_reverse(G, z))
        check(det == value(certificate, z), f"resolvent identity at {z}")
    check(gcd_mod(certificate, derivative(certificate), 3) == [1],
          "overlap between pair sums")
    for poly, p, n in ((A21, 13, 3), (B28, 11, 4)):
        check(frobenius_difference(poly, p, n) == [], "factor degree divisibility")
        check(gcd_mod(poly, frobenius_difference(poly, p, 1), p) == [1],
              "forbidden linear factor")
    check(len(gcd_mod(B28, frobenius_difference(B28, 11, 2), 11)) - 1 == 4,
          "two quadratic factors of the degree-28 certificate")
    tested = primes(1200)
    for p in tested:
        counts = [len(root_list(poly, p)) for poly in (F, G)]
        check((counts[0] != counts[1]) == (p == 643), f"prime check at {p}")
        after = [p if 643 % p == 0 else count for count in counts]
        check(after[0] == after[1], "equal counts after multiplication")
    print("Septics: 50 integer Sylvester determinants; squarefree modulo 3.")
    print("Septics: both irreducible modulo 3; A21 degrees 3 mod 13;",
          "B28 degrees 2 or 4 mod 11.")
    print("Enduring prime-count mismatch before common scaling: p=643;",
          "roots =", roots[643], "(other bad primes 2,7 checked).")
    print("First", len(tested), "prime counts replayed through", tested[-1])


def rank(rows):
    matrix = [[Fraction(c) for c in row] for row in rows]
    pivot = 0
    for col in range(len(matrix[0])):
        r = next((i for i in range(pivot, len(matrix)) if matrix[i][col]), None)
        if r is None:
            continue
        matrix[pivot], matrix[r] = matrix[r], matrix[pivot]
        for i in range(pivot + 1, len(matrix)):
            q = matrix[i][col] / matrix[pivot][col]
            matrix[i] = [v - q * w for v, w in zip(matrix[i], matrix[pivot])]
        pivot += 1
    return pivot


def verify_quartics():
    elems = [([-1, 1], [-2, 1], [-3, 1], [-4, 1]),
             ([-1, 1], [-2, 1], [-2, 0, 1]),
             ([-2, 0, 1], [-8, 0, 1])]
    polynomials = []
    for factors in elems:
        poly = [6]
        for factor in factors:
            poly = mul(poly, factor)
        polynomials.append(poly)
    for p in (2, 3):
        check([len(root_list(h, p)) for h in polynomials] == [p] * 3,
              "common bad-prime rows")
    unit = [1, 1, 1]
    rows = {}
    for p in primes(200):
        if p <= 3:
            continue
        v = [len(root_list(h, p)) - 1 for h in polynomials]
        expected = [3, 3, 3] if pow(2, (p - 1) // 2, p) == 1 else [3, 1, -1]
        check(v == expected, f"quartic profile at {p}")
        rows[p] = v
    one = [unit, *rows.values()]
    two = [x * y for x, y in zip(rows[5], rows[11])]
    check(rank(one) == 2 and rank([*one, two]) == 3, "rank change")
    check(sum(x * y for x, y in zip((1, -2, 1), two)) == 8, "separating moment")
    print("Three quartics: single-prime rank 2; adding coefficient at 5*11 gives rank 3.")


def verify_repeated_roots():
    # These have degree 7 and the same distinct roots over Q. Their exponent
    # patterns differ, and their ordinary discriminants are both zero.
    polys = []
    for a, b in ((1, 3), (3, 2)):
        poly = [2]
        for factor, exponent in (([-1, 1], a), ([-2, 0, 1], b)):
            for _ in range(exponent):
                poly = mul(poly, factor)
        polys.append(poly)
    check(all(len(h) == 8 and resultant(h, derivative(h)) == 0 for h in polys),
          "repeated-root example")
    for p in primes(150):
        check(root_list(polys[0], p) == root_list(polys[1], p),
              "root multiplicity entered the local formula")
    # The Gram includes independent row scalings, negative coordinates,
    # zero entries, and a content prime at which a polynomial vanishes.
    for profiles in (((0, 1), (2, 2), (1, 3)), ((-1, 2), (1, -1), (0, 0))):
        cols = list(profiles)
        r = len(cols[0])
        rows = [[prod(v[j] for j in range(r) if mask & (1 << j)) for v in cols]
                for mask in range(1 << r)]
        gram = [[prod(1 + a * b for a, b in zip(x, y)) for y in cols]
                for x in cols]
        check(gram == [[sum(row[i] * row[j] for row in rows) for j in range(len(cols))]
                       for i in range(len(cols))], "Gram expansion")
        check(rank(gram) == rank(rows), "Gram rank")
    print("Repeated roots, zero discriminants, negative and zero Gram coordinates: passed.")


if __name__ == "__main__":
    verify_septics()
    verify_quartics()
    verify_repeated_roots()
