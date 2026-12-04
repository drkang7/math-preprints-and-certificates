"""Reproduce finite checks of the estimates and algebraic examples in this paper."""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from pathlib import Path
import runpy
import sys


def powers():
    tested=0
    for k in range(2,129):
        theta=max(F(1,2**(k-1)),F(1,k*(k-1)))
        limit=2*theta/k
        assert limit<=F(1,k)
        for fraction, shift in product((F(1,5),F(7,8),F(999,1000)),(F(1,100),F(3,2))):
            a=limit*fraction
            eta=a*(F(1,2)+shift)
            b=min(theta/k,a,eta)
            assert b>a/2
            assert F(1,2)+1/F(k)+a/2 <= 1+1/F(k)-theta/k
            assert F(1,2)+1/F(2*k)+a <= F(1,2)+1/F(k)+a/2
            assert 1+1/F(k)-b < 1+1/F(k)-a/2
            if k>2:
                assert F(1,2)+F(2-theta,k)<=1+F(1-theta,k)
                assert F(3,k)<=1+F(1-theta,k)
            tested+=1
    assert F(1)+F(1,2)-F(3,16)==F(21,16)
    print(f"{tested} exact degree, smoothing and error comparisons.")


def roots():
    tests=0
    primes=(2,3,5,7,11,13)
    funcs=(lambda n:n*(n+1),lambda n:2*n**3+6*n+2,
           lambda n:30*(n-3)**4,lambda n:2*n**7-6*n**3+10)
    for f in funcs:
        for mask in range(1<<len(primes)):
            ds=[p for i,p in enumerate(primes) if mask>>i&1]
            d=prod(ds)
            if d>4000:
                continue
            rr=[sum(f(j)%p==0 for j in range(p)) for p in ds]
            assert sum(f(j)%d==0 for j in range(d))==prod(rr)
            density=prod((1-F(r,p) for p,r in zip(ds,rr)),start=F(1))
            assert F(sum(gcd(f(j),d)==1 for j in range(d)),d)==density
            for u in (0,1,d-1):
                count=prod(sum((f(j)-u)%p==0 for j in range(p)) for p in ds)
                assert count==sum((f(j)-u)%d==0 for j in range(d))
                for t in (3,11,33):
                    for alt in (0,5):
                        actual=sum((f(j)-u)%d==0 for j in range(alt+1,alt+t+1))
                        assert abs(actual-F(t*count,d))<=count
            tests+=1
    print(f"{tests} squarefree polynomial root tables, including constant reductions.")


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    powers()
    roots()
    base=Path(__file__).resolve().parent/"certificates"
    sys.path.insert(0,str(base))
    for f in ("quadratic_arcs.py","quadratic_base.py","polynomial_profiles.py","polynomial_audit.py","signed_moments.py"):
        runpy.run_path(str(base/f),run_name="__main__")
    print("PASS. All integer and rational comparisons succeeded.")


if __name__=="__main__":
    main()
