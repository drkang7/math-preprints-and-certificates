"""Exact checks for the exponent envelope, critical cases, and dyadic selection.

Python standard library only. These finite identities supplement the proof.
"""

from collections import defaultdict
from fractions import Fraction as F
from random import Random


def envelope(k,sigma):
    pairs=[(4,0),*((r*(r+1),r*(r-1)//2) for r in range(2,k+1))]
    if k>=3:
        pairs.append((8,1))
    return min((2*sigma*k+2*b)/h for h,b in pairs)


def compute_exponents():
    pairs=cutoffs=moments=0
    for k in range(2,91):
        t=F(1,k)
        theta=max(F(1,2**(k-1)),F(1,k*(k-1)))
        scalar=2*t*theta
        explicit={2:F(1,2),3:F(5,8),4:F(3,4)}.get(k,F(k,k+1))
        for sigma in (F(1,2),F(2,5)):
            b=envelope(k,sigma)
            delta=b*t
            margin=t-delta
            assert margin>0
            if sigma==F(1,2):
                assert b==explicit
                assert k<4 or scalar<=margin
                assert k!=4 or scalar==margin==F(1,16)
            pairs+=1
            candidates={scalar*F(u,16) for u in range(1,16)}
            candidates.update((margin,margin*F(10001,10000),scalar*F(99999,100000)))
            if k==2:
                candidates.add(F(3,8))
            for a in candidates:
                if a>=scalar:
                    continue
                cutoffs+=1
                deterministic=2+t-a
                residual=2+delta
                # Independent exponents from the square of each summand of
                # the progression norm and the discarded prime-power term.
                assert max(1+2*a,1+t+a,1+t)<residual
                upper2=max(deterministic,residual)
                u=1+t-a/2
                count=2*u-upper2
                assert count==t-max(0,a-margin)
                assert count>0
                if k==2 and a==F(3,8):
                    assert count==({F(1,2):F(3,8),F(2,5):F(17,40)}[sigma])
                endpoint=2*margin/a
                ps={F(1),F(5,4),F(3,2),F(2),F(9,4),F(3),F(15,2),endpoint,
                    endpoint+F(1,100000),max(F(1),endpoint-F(1,100000))}
                for p in ps:
                    if p<1:
                        continue
                    target=t+p*(1-a/2)
                    lower=p*u-(p-1)*t
                    assert lower==target
                    if p<=2:
                        candidate=(1-p/2)*t+p*upper2/2
                        assert (candidate==target)==(a<=margin)
                    else:
                        candidate=max(target,p+delta)
                        assert (candidate==target)==(p<=endpoint)
                    moments+=1
    return pairs,cutoffs,moments


def finite_moments():
    rng=Random(261201)
    cases=0
    levels=(F(1),F(4,3),F(3,2),F(2),F(7,3),F(5,2),F(10,3),F(4))
    for x in range(17,204):
        # The signed entries are sixth powers, so every tested fractional
        # moment is an integer. Physical coordinates are consecutive here;
        # the partition works identically on any sparse list of coordinates.
        vals=[(n,rng.choice((-1,1)),rng.randrange(1,8)) for n in range(x+1,2*x+1)]
        for xi in (-1,1):
            signed=sum(xi*s*z**6 for _,s,z in vals)
            if signed<=0:
                continue
            target=F(signed,2*len(vals))
            heavy=[(n,z) for n,s,z in vals if xi*s*z**6>target]
            assert 2*sum(z**6 for _,z in heavy)>=signed
            groups=defaultdict(list)
            for n,z in heavy:
                # Use the actual convention (2^j,2^(j+1)], including its right end.
                groups[(n-1).bit_length()-1].append(z)
            assert len(groups)<=2
            block=max(groups,key=lambda j:sum(z**6 for z in groups[j]))
            kept=groups[block]
            block_mass=sum(z**6 for z in kept)
            assert 4*block_mass>=signed
            assert block_mass**2<=len(kept)*sum(z**12 for z in kept)
            full=[z for n,s,z in vals if (n-1).bit_length()-1==block and xi*s>0]
            for p in levels:
                v,w=p.numerator,p.denominator
                mp=sum(z**(6*v//w) for z in full)
                m2=sum(z**12 for z in full)
                assert len(full)**(v-w)*mp**w>=block_mass**v
                if p<=2:
                    assert mp**(2*w)<=len(full)**(2*w-v)*m2**v
                else:
                    assert mp**w<=max(full)**(6*(v-2*w))*m2**w
                cases+=1
    return cases


def cancellation_example():
    def cumulative(n):
        j=n.bit_length()-1
        return (-1)**j*min(n-(1<<j),(2<<j)-n)*(1<<j)
    increments=[cumulative(3*(1<<(j+1)))-cumulative(3*(1<<j)) for j in range(2,15)]
    assert min(increments)<0<max(increments)
    assert all(cumulative(2<<j)-cumulative(1<<j)==0 for j in range(1,20))


if __name__=='__main__':
    k,a,p=compute_exponents()
    print(f'PASS {k} degree/input envelopes, {a} cutoff tests, {p} exact real-moment exponent comparisons.')
    print(f'PASS {finite_moments()} exact fractional moment, Cauchy and fixed-grid selection cases.')
    cancellation_example()
    print('PASS fixed-grid signed-sum obstruction and successful transfer of positive mass.')
