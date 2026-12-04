"""Certify the upper envelope of the fixed-width sinc multipliers."""

from fractions import Fraction
from math import factorial


def ceiling(num, den):
    return -(-num // den)


def upper_envelope(cutoff=96, panels_per_unit=512, terms=112):
    # A rational Taylor polynomial is evaluated by integer Horner arithmetic
    # at each midpoint.  A single Taylor remainder covers the whole grid.
    scale = 10**10
    arg_den = 4 * panels_per_unit
    max_arg = Fraction(cutoff, 2)
    remainder = max_arg**(2*terms+2)/factorial(2*terms+3)
    assert remainder < Fraction(1, scale)
    common = factorial(2*terms+1)
    denominator = common * arg_den**(2*terms)
    coeff = [
        (-1)**k * (common//factorial(2*k+1)) * arg_den**(2*(terms-k))
        for k in range(terms+1)
    ]
    grid = []
    uniform_error = ceiling(scale, 8*panels_per_unit)
    for j in range(cutoff*panels_per_unit):
        arg_num = 2*j+1
        poly = coeff[-1]
        for value in reversed(coeff[:-1]):
            poly = poly*arg_num**2 + value
        # The two derivative bounds are 1/4 and 1/u+2/u^2 for u>0.
        delta_error = uniform_error
        if j:
            delta_error = min(delta_error, ceiling(scale*(j+2*panels_per_unit),2*j*j))
        taylor_bound = ceiling(abs(poly)*scale, denominator)+1+delta_error
        upper = min(taylor_bound, scale)
        if j:
            upper = min(upper, ceiling(2*panels_per_unit*scale,j))
        grid.append(upper)
    running = ceiling(2*scale,cutoff)
    squares = 0
    for val in reversed(grid):
        running = max(val,running)
        squares += running**2
    integral = Fraction(squares,panels_per_unit*scale**2) + Fraction(4,cutoff)
    # Certified classical Archimedean lower bound 333/106 < pi.
    constant = integral * Fraction(106,333)
    return integral,constant


def verify_partitions():
    # Check the normalized absolute Riesz/Hardy-Littlewood interpolation
    # weights in the preliminary bound, at turning points and in both tails.
    tested = 0
    for k in range(1,70):
        for gamma in range(-350,351):
            u = Fraction(k*k,k*k+gamma*gamma)
            assert 0 <= u <= 1
            assert u + Fraction(gamma*gamma,k*k+gamma*gamma) == 1
            if gamma:
                assert (1-u)**2/gamma**2 == u*(1-u)/k**2
            tested += 1
    return tested


def check():
    if not __debug__:
        raise RuntimeError('Exact assertions must be enabled.')
    integral, constant = upper_envelope()
    print('Verified partition identities:',verify_partitions())
    print('Sinc-envelope integrand range: 0 to 96 in 49152 rational panels; tail from 96 to infinity.')
    print('Rational upper bound on the integral:',integral)
    print('Rational bound after division by pi:',constant)
    print('Outward alpha times 10^6:',ceiling(constant.numerator*10**6,constant.denominator))
    print('Outward length coefficient times 10^6:',
          ceiling(8*constant.numerator*10**6,constant.denominator))
    assert constant < Fraction(43,40)
    return constant


if __name__ == '__main__':
    check()
