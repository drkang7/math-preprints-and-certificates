"""Integer certification of the truncated singular series at every even input in an interval.

The reference backend uses only Python's standard library.  Supply --native EXE
to use the optional independent C++ backend for the segmented divisor transform.
"""

from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from math import gcd, isqrt
from pathlib import Path
import subprocess
import sys


SCALE = 10**11


def fourth_root(n):
    return isqrt(isqrt(n))


def cutoff(n):
    return isqrt(n // fourth_root(n))


@cache
def log_interval(z, terms=21):
    """Enclose log((1+z)/(1-z)); all endpoint arithmetic is rational."""
    power = z
    partial = Fraction(0)
    square = z * z
    for j in range(terms):
        partial += 2 * power / (2*j + 1)
        power *= square
    return partial, partial + 2 * power / ((2*terms + 1) * (1-square))


def weight(d, phi):
    if d == 1:
        return 0
    k = d.bit_length() - 1
    b = 1 << k
    z = Fraction(d-b, d+b)
    terms = 21
    while True:
        a, c = log_interval(z, terms)
        l, h = log_interval(Fraction(1, 3), terms)
        low = SCALE * (a + k*l) / phi
        high = SCALE * (c + k*h) / phi
        if int(low) == int(high):
            return int(low)
        terms *= 2


def arithmetic(limit):
    mu = [1] * (limit+1)
    phi = list(range(limit+1))
    for p in range(2, limit+1):
        if phi[p] != p:
            continue
        for d in range(p, limit+1, p):
            phi[d] -= phi[d] // p
            mu[d] = -mu[d]
        for d in range(p*p, limit+1, p*p):
            mu[d] = 0
    signed = [0] * (limit+1)
    for d in range(3, limit+1, 2):
        if mu[d]:
            signed[d] = -mu[d] * weight(d, phi[d])
    return mu, signed


def slabs(first, last):
    n = first
    while n <= last:
        t = fourth_root(n)
        d = cutoff(n)
        stop = min(last, (t+1)**4-1, t*(d+1)**2-1)
        stop -= stop % 2
        assert n <= stop and cutoff(stop) == d
        yield n, stop, d
        n = stop + 2


def scan_python(first, last, d, mu, signed):
    initial = sum(signed[1:d+1])
    lo = first // 2
    hi = last // 2
    vals = [initial] * (hi-lo+1)
    for r in range(3, d+1, 2):
        if mu[r] == 0:
            continue
        coeff = mu[r] * sum(signed[r:d+1:2*r])
        if coeff:
            for i in range((-lo) % r, len(vals), r):
                vals[i] += coeff
    assert max(map(abs, vals)) < (1 << 62)
    idx = min(range(len(vals)), key=vals.__getitem__)
    return vals[idx], 2*(lo+idx)


def run(first, last, native=None):
    assert first % 2 == last % 2 == 0 and 2 <= first <= last
    bands = list(slabs(first, last))
    mu, signed = arithmetic(max(b[2] for b in bands))
    dmax = len(mu)-1
    if native:
        # Since each divisor contributes at most one signed weight per divisor
        # of r, this bounds every intermediate absolute integer in the C++ run.
        assert dmax * sum(map(abs, signed)) < (1 << 62)
        inp = [f'{dmax} {len(bands)}', ' '.join(map(str,mu)), ' '.join(map(str,signed))]
        inp.extend(' '.join(map(str,b)) for b in bands)
        p = subprocess.run([str(Path(native).resolve())], input='\n'.join(inp)+'\n',
                           capture_output=True, text=True, check=True)
        rows = [tuple(map(int, row.split())) for row in p.stdout.splitlines()]
    else:
        rows = [scan_python(*b, mu, signed) for b in bands]
    assert len(rows) == len(bands)
    best = None
    for (a,b,d), (val,n) in zip(bands,rows):
        assert a <= n <= b and n % 2 == 0 and cutoff(n) == d
        assert val == sum(signed[r] for r in range(1,d+1) if gcd(r,n)==1)
        lower = val-d
        if best is None or lower < best[0]:
            best = lower,n,d,val
    print(f'input {first}..{last}, even count {(last-first)//2+1}, slabs {len(bands)}')
    print(f'uniform lower bound {best[0]}/{SCALE}, limiting slab witness {best[1]}, D={best[2]}')
    print(f'witness interval [({best[3]}-{best[2]})/{SCALE}, ({best[3]}+{best[2]})/{SCALE}]')
    assert best[0] > SCALE
    return best


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--first', type=int, default=50002)
    parser.add_argument('--last', type=int, default=100000000)
    parser.add_argument('--native')
    args = parser.parse_args()
    run(args.first,args.last,args.native)
