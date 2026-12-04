"""Check the literal k sum, the d sum, and the averaged progression counts."""
from collections import Counter
from math import gcd,isqrt,prod
from fractions import Fraction as F

def factor(n):
    f={};p=2
    while p*p<=n:
        while n%p==0:
            f[p]=f.get(p,0)+1;n//=p
        p+=1
    if n>1:f[n]=1
    return f

def cubeceil(x):
    a,b=0,1
    while b**3<x:b*=2
    while a+1<b:
        c=(a+b)//2
        if c**3<x:a=c
        else:b=c
    return b

def check():
    N=800
    factors=[{}]+[factor(i) for i in range(1,N+1)]
    primes=[p for p in range(2,N+1) if factors[p]=={p:1}]
    mu=[0]+[(-1)**len(k) if all(e==1 for e in k.values()) else 0 for k in factors[1:]]
    divs=[[] for _ in range(N+1)]
    for d in range(1,N+1):
        for v in range(d,N+1,d):divs[v].append(d)
    checked=0;cutoff_changes=0
    for n in range(4,N+1,2):
        D=isqrt(n//isqrt(isqrt(n)))
        if n>4 and D<isqrt((n-2)//isqrt(isqrt(n-2))):cutoff_changes+=1
        # Coefficient at (p,q) is the coefficient of the formal monomial log p log q.
        direct=Counter();split=Counter();index=Counter()
        for p in primes:
            if p>n-2:break
            if gcd(p,n)!=1:continue
            m=n-p
            if len(factors[m])==1:
                q=next(iter(factors[m]));split[tuple(sorted((p,q)))]-=1
            for d in divs[m]:
                for q,e in factors[d].items():
                    if d>D:direct[tuple(sorted((p,q)))]+=mu[d]*e
                    else:split[tuple(sorted((p,q)))]-=mu[d]*e
        for k in range(1,(n-1)//(D+1)+1):
            if gcd(k,n)!=1:continue
            for p in primes:
                if p>n-2:break
                if gcd(p,n)==1 and (n-p)%k==0 and p+k*D<n:
                    d=(n-p)//k
                    for q,e in factors[d].items():index[tuple(sorted((p,q)))]+=mu[d]*e
        keys=direct.keys()|split.keys()|index.keys()
        assert all(direct[k]==split[k]==index[k] for k in keys)
        checked+=1
    configs=0
    for X in (35,79,150,293,500,799):
        for d in range(1,N+1,2):
            if d**8>X**3:break
            L=cubeceil(d**8)
            for p in primes:
                if p>=X:break
                if p==2:continue
                low=max(p+1,L)
                actual=sum(1 for n in range(low,X+1) if n%2==0 and (n-p)%d==0)
                r=(p+d)%(2*d)
                via=(X-r)//(2*d)-(low-1-r)//(2*d)
                assert actual==via
                # The integral uses max(p,d^(8/3)); replacing its endpoint by
                # low costs <=1 and rounding the progression contributes <1.
                assert abs(F(actual)-F(X-low,2*d))<=2
                configs+=1
    tent_cases=0
    for d in range(1,19):
        for denominator in (1,2,3,5):
            for numerator in range(0,16*d+1):
                y=F(numerator,denominator)
                midpoint=y/(2*d)
                m=int(midpoint+F(1,2))
                residue=abs(midpoint-m)
                direct=sum((max(F(0),y-k*d) for k in range(1,int(y/d)+1,2)),F(0))
                assert direct==m*y-d*m*m==y*y/(4*d)-d*residue**2
                tent_cases+=1
    for numerator in range(-80,81):
        x=F(numerator,14)
        for dx in (F(1,35),F(1,3),F(3,2)):
            def near_square(y):
                return (y-((y+F(1,2))//1))**2
            assert abs(near_square(x+dx)-near_square(x))<=dx
    print('midpoint identities with rational endpoints',tent_cases)
    # Bounds on the factors at the certified zero.
    assert F(1,2)/(F(283,20)*15*F(12,7)*F(4,5))>F(1,600)
    assert F(29,4800)>F(1,170)
    print('exact signed log-vector identities for',checked,'even inputs; downward cutoff jumps',cutoff_changes)
    print('independent progression boundary counts',configs)
if __name__=='__main__':check()

