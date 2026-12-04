"""Run the exact integer witness and rational consistency checks in the paper.

Python 3.10 or later. Only the standard library is used. Run without -O.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import factorial, lcm, prod

from verify_bounds import all_jets, finite_groups, isolate_scalar_branches


def barycentric_blocks(k, R):
    a = [R**i for i in range(k)]
    x = [u*u for u in a]
    derivatives = [prod(xx-y for y in x if y != xx) for xx in x]
    factor = (-1)**(k-1) * lcm(*(abs(v) * u**3 for v, u in zip(derivatives, a)))
    weights = [u if factor*dv > 0 else -u for u, dv in zip(a, derivatives)]
    counts = [abs(factor // (dv*u**3)) for dv, u in zip(derivatives, a)]
    return weights, counts, factor


def inverse(matrix):
    k = len(matrix)
    aug = [[Q(z) for z in row] + [Q(i == j) for j in range(k)]
           for i, row in enumerate(matrix)]
    for i in range(k):
        pivot = next(j for j in range(i, k) if aug[j][i])
        aug[i], aug[pivot] = aug[pivot], aug[i]
        v = aug[i][i]
        aug[i] = [t / v for t in aug[i]]
        for j in range(k):
            if j != i:
                coef = aug[j][i]
                aug[j] = [v - coef*w for v, w in zip(aug[j], aug[i])]
    return [row[k:] for row in aug]


def multiply(a, b):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(len(a))]


def sqrt_series(a):
    r = [Q(2,5)]  # p=1/5
    assert r[0]**2 == a[0]
    for j in range(1, len(a)):
        r.append((a[j]-sum(r[i]*r[j-i] for i in range(1,j)))/(2*r[0]))
    return r


def test(k, R):
    b, m, C = barycentric_blocks(k, R)
    moment = lambda t: sum(v * a**t for a,v in zip(b,m))
    assert moment(1) > 0 and moment(2*k+1) == C
    assert all(moment(x) == 0 for x in range(3, 2*k+1, 2))
    w = [[a**(2*j) for j in range(1,k+1)] for a in b]
    winv = inverse(w)
    vinv = inverse([[a**(2*j+1) for j in range(k)] for a in b])
    q = [[i / mass for i, mass in zip(row, m)] for row in winv]
    for j, row in enumerate(q):
        # Solve a full independent interpolation system; all forbidden high terms vanish.
        coef = [sum(v*value for v,value in zip(r,row)) for r in vinv]
        assert all(v == 0 for v in coef[k-j:])
    count = 2*k+1
    checks = 0
    first_unprotected = False
    for trial in range(1,4):
        X = [Q(((-1)**j)*(j+trial),trial+1) for j in range(k)]
        gradient = [Q(((-1)**(trial*j))*(2*j+trial),j+2) for j in range(k)]
        summed = [Q(0)]*count
        busted = [Q(0)]*count
        for i, (a, mass) in enumerate(zip(b,m)):
            z, h = [Q(0)]*count, [Q(0)]*count
            for j in range(k):
                z[2*j+2] = X[j]*a**(2*j+2)
                h[2*(k-j)-1] = gradient[j]*q[j][i]
            square = multiply(z,z)
            radicand = [Q(3,5)*t-s for t,s in zip(z,square)]
            radicand[0] += Q(4,25)
            f = sqrt_series(radicand)
            h2 = multiply(h,h)
            power = [Q(1)]+[Q(0)]*(count-1)
            cosine_h = power.copy()
            for t in range(2,2*k+1,2):
                power = multiply(power,h2)
                cosine_h = [v+u/factorial(t) for v,u in zip(cosine_h,power)]
            jet = multiply(f,cosine_h)
            for s, val in enumerate(jet):
                summed[s] += 2*mass*a*val
                busted[s] += 2*(mass+(i == 0))*a*val
        assert summed[0] == Q(4,5)*moment(1)
        assert all(v == 0 for v in summed[1:2*k])
        if k > 1:
            assert busted[2] != 0
        first_unprotected |= summed[2*k] != 0
        checks += 2*k
    assert first_unprotected
    return {"k":k, "R":R, "jet_assertions":checks,
            "block_sizes":m, "weights":b, "kth_even_jet_survives":True}


def stencil():
    """Compare ordinary cube flips with the ratio of neighbor class sizes, no square roots."""
    checks = 0
    for dims in [(2,3),(1,3,2)]:
        cuts = [sum(dims[:j]) for j in range(len(dims)+1)]
        weights = [(-1)**j*(j+1) for j in range(len(dims))]
        def occupancy(x):
            return tuple(((x >> lo) % (1 << (hi-lo))).bit_count()
                         for lo,hi in zip(cuts,cuts[1:]))
        def value(r):
            return prod((x+1)**(j+1) for j,x in enumerate(r))
        for x in range(1 << sum(dims)):
            r = occupancy(x)
            direct = sum(weights[j]*value(occupancy(x^(1<<s)))
                         for j in range(len(dims)) for s in range(cuts[j],cuts[j+1]))
            predicted = 0
            for j,d in enumerate(dims):
                for step, neighbors in ((1,d-r[j]),(-1,r[j])):
                    if neighbors:
                        changed = list(r)
                        changed[j] += step
                        predicted += weights[j]*neighbors*value(changed)
            assert direct == predicted
            checks += 1
    return checks


def integer_example():
    marks = [34*j + j*j % 17 for j in range(17)]
    support = {sign*(546+b) for b in marks for sign in (-1,1)}
    assert len(support) == 34 and max(map(abs,support)) == 1091
    g = {i:1 for i in support}
    a = g.copy()
    g[0], a[0] = 11, -4
    conv = defaultdict(int)
    for x, coeff_a in a.items():
        for y, coeff_g in g.items():
            conv[x+y] += coeff_a*coeff_g
    energy = sum(v*v for v in conv.values())
    g_sq = sum(v*v for v in g.values())
    assert min(g.values()) >= 0 and len(a) == 35
    assert sum(a.values()) == 30 and g_sq == 155 and energy == 3976
    bound = Q(g_sq * sum(a.values())**2,len(a))
    assert bound == Q(27900,7) and energy < bound
    print(f"Integer support [-1091,1091], {len(a)} coefficients; "
          f"input norm squared {g_sq}, output norm squared {energy}, proposed bound {bound}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Re-run without -O so that every certificate assertion is checked.")
    integer_example()
    tests = [test(k,R) for k,R in product(range(1,9),(2,3))]
    print(f"{len(tests)} exact families; {sum(t['jet_assertions'] for t in tests)} jet tests;"
          f" {stencil()} Boolean word stencils passed.")
    jets = all_jets()
    groups = finite_groups()
    scalar = isolate_scalar_branches()
    print(f"Checked {jets['complete_local_nonconstant_monomials']} further Taylor monomials, "
          f"{groups['examples']} finite-group examples and "
          f"{groups['flat_regime_comparisons']} instances in the equality range.")
    print(f"Checked {scalar['exact_radical_identity_samples']} exact scalar samples.")
