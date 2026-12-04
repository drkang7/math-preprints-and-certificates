"""Independent finite tests of the singular-factor moment argument."""
from fractions import Fraction as F
from math import gcd,isqrt,prod

def run():
    bound=52*31
    primes=[p for p in range(2,bound+1) if all(p%j for j in range(2,isqrt(p)+1))]
    cases=hits=0
    worst=F()
    for q in range(3,53):
        for b in range(q):
            if q%2==b%2==0 or q%2:
                pass
            else:
                continue
            for width in (11,16,29):
                Y=q*width+(b//2)
                inputs=[n for n in range(2,Y+1,2) if n%q==b]
                ps=[p for p in (3,5,7,11) if q%p]
                h={p:F((p-1)**2,(p-2)**2)-1 for p in ps}
                factors={1:F(1)}
                for p in ps:
                    for d,w in list(factors.items()):
                        factors[d*p]=w*h[p]
                left=sum(prod((1+h[p] for p in ps if n%p==0),start=F(1)) for n in inputs)
                right=F()
                upper=F()
                for d,v in factors.items():
                    counts=sum(n%d==0 for n in inputs)
                    if counts>1+F(Y,q*d):
                        raise ArithmeticError(('endpoint loss',q,b,Y,d))
                    right+=v*counts
                    upper+=v*(1+F(Y,q*d))
                if left!=right or right>upper:
                    raise ArithmeticError(('positive expansion/CRT',q,b,Y))
                r=prod((F(p*(p-2+(b%p==0)),(p-1)**2) for p in primes if q%p==0),start=F(1))
                c2=prod((1-F(1,(p-1)**2) for p in primes if p>2),start=F(1))
                # The odd-prime singular factors for each n can be squared
                # before or after removing primes forced by the class.
                fixed=F(2,1 if q%2 else 2)*prod((1-F(1,(p-1)**2) for p in primes if p>2 and q%p),start=F(1))
                for n in inputs:
                    s=2*c2*prod((F(p-1,p-2) for p in primes if p>2 and n%p==0),start=F(1))
                    part=prod((F(p-1,p-2) for p in primes if p>2 and n%p==0 and q%p),start=F(1))
                    if s/r!=fixed*part:
                        raise ArithmeticError(('forced local factors',q,b,n))
                    hits+=1
                worst=max(worst,left/(1+F(Y,q)))
                cases+=1
    print(f'{cases} admissible arithmetic windows and {hits} individual exact singular-factor '
          f'identities; largest truncated second-moment average {worst}. PASS.')

if __name__=='__main__':
    run()
