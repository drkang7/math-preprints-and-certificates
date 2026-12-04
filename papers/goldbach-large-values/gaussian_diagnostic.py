"""Finite tilted-prime covariance sums, computed without random sampling.

Output is floating-point diagnostic evidence, not a certificate for an
infinite limit. Parameter y fixes s=y log(y); include p <= 30 y.
"""

from math import exp, isqrt, log, log1p, pi, sqrt


def primes(limit):
    keep = bytearray(b"\1") * (limit + 1)
    keep[:2] = b"\0\0"
    for p in range(2, isqrt(limit) + 1):
        if keep[p]:
            count = (limit - p * p) // p + 1
            keep[p * p :: p] = b"\0" * count
    return (p for p, flag in enumerate(keep) if flag)


def defect(p, k):
    if k == 2:
        return -log1p(-1 / (p - 1) ** 2)
    return (k * log1p(-1 / p) - log1p(-k / p)) / (k - 1)


def covariance_sums(y):
    ell = log(y)
    s = y * ell
    scale = sqrt(y) * ell
    result = [[0.0] * 6 for _ in range(6)]
    profile_points = [(-1.0, 1 / (1 + exp(1))), (0.0, 0.5), (1.0, 1 / (1 + exp(-1)))]
    for p in primes(30 * y):
        t = -s * log1p(-1 / p)
        tilt = t - log(p - 1)
        e = exp(-abs(tilt))
        variance = e / (1 + e) ** 2
        if variance == 0.0:
            continue
        jumps = [t / sqrt(y)]
        for k in (2, 5):
            d = defect(p, k) if p > 7 else 0.0
            jumps.append(scale * (t / y - s * d / (k / 2)))
        v = (p / y - 1) * ell
        for location, mean in profile_points:
            jumps.append(ell / sqrt(y) * int(v <= location) - mean * jumps[0])
        for i in range(len(jumps)):
            for j in range(i + 1):
                result[i][j] += jumps[i] * jumps[j] * variance
    return result


def main():
    print("Floating-point sums over p <= 30 y; no Monte Carlo or analytic tail correction.")
    print("y       Var(U/sqrt(y))   Cov(U/sqrt(y),W2)    Var(W2)    Cov(W2,W5)     Var(W5)")
    rows = [(y, covariance_sums(y)) for y in (300, 3000, 30000, 300000)]
    for y, m in rows:
        print(f"{y:6d}    {m[0][0]:13.7f}       {m[1][0]:13.7f}"
              f"    {m[1][1]:9.6f}  {m[2][1]:10.6f}   {m[2][2]:9.6f}")
    sigma = pi**2 / 3
    print(f"Limits: {1.0:.6f}, {0.0:.6f}, {sigma:.6f}, {sigma:.6f}, {sigma:.6f}.")
    print("y       Var(C(0))        Cov(C(0),W2)      Cov(C(-1),C(1))")
    for y, m in rows:
        print(f"{y:6d}   {m[4][4]:12.8f}     {m[4][1]:12.8f}        {m[5][3]:12.8f}")
    print("Limits: %.8f, %.8f, %.8f." % (0.25, -log(2), (1 / (1 + exp(1)))**2))


if __name__ == "__main__":
    main()
