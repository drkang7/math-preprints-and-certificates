"""Exhaust reflection directions and independently recover odd-character energy."""
from itertools import product
from math import gcd, isqrt


def must(ok, detail):
    if not ok:
        raise RuntimeError(detail)


def divisors(n):
    d = []
    for i in range(1,isqrt(n)+1):
        if n%i == 0:
            d.append(i)
            if i*i != n:
                d.append(n//i)
    return sorted(d)


def coefficients(n, cutoff, primes, mob, ds):
    out=[]
    for p in primes:
        if p>n-2 or n%p==0:
            continue
        row={}
        for d in ds[n-p]:
            if d<=cutoff or mob[d]==0:
                continue
            for l in ds[d]:
                if l in primes:
                    row[l]=row.get(l,0)+mob[d]
        out.extend((p,l,v) for l,v in row.items() if v)
    return out


def form(C, a, b):
    return sum(k*a[p]*b[r] for p,r,k in C)


def main():
    N=318
    ds={n:divisors(n) for n in range(1,N+1)}
    primes={p for p,d in ds.items() if len(d)==2}
    mob={1:1}
    for n in range(2,N+1):
        mob[n]=-sum(mob[d] for d in ds[n] if d<n)
    w={p:2*(p%17+1) for p in primes}
    tests=0
    for n in range(18,N+1,2):
        cut=isqrt(n//isqrt(isqrt(n)))
        C=coefficients(n,cut,primes,mob,ds)
        ordinary=form(C,w,w)
        pairs=[(p,n-p) for p in sorted(primes) if isqrt(n)<p<n-p and n-p in primes][:3]
        for signs in product((-1,0,1),repeat=len(pairs)):
            v=w.copy()
            for (p,r),s in zip(pairs,signs):
                v[p]+=s*(w[p]//2)
                v[r]-=s*(w[r]//2)
            delta=form(C,v,v)-ordinary
            expected=sum(s*s*w[p]*w[r]//2 for (p,r),s in zip(pairs,signs))
            must(form(C,w,v)==form(C,v,w)==ordinary,('linear',n,signs))
            must(delta==expected<=sum((v[p]-w[p])**2 for p in primes),('quadratic',n,signs))
            tests+=1
    print(tests,'exact bilinear/quadratic cases via a divisor-sum Mobius matrix')

    # For n=2p the units form a cyclic group of order p-1. Aggregate the odd
    # characters at each power of a symbolic primitive root of unity. The
    # aggregate is (+h/2,-h/2,0) at exponent (0,h/2,otherwise).
    cases=0
    for p in sorted(primes):
        if p<3 or 2*p>N:
            continue
        n,h=2*p,p-1
        gen=next(g for g in range(2,p) if len({pow(g,j,p) for j in range(h)})==h)
        idx={pow(gen,j,p):j for j in range(h)}
        ordinary=sum(w[a]*w[n-a] for a in primes if a<n-1 and n-a in primes and gcd(a,n)==1)
        z=[0]*h
        for a in primes:
            if a<n-1 and gcd(a,n)==1:
                z[idx[a%p]]=w[a]
        odd_sum=0
        for i,wi in enumerate(z):
            for j,wj in enumerate(z):
                t=(i-j)%h
                odd_sum+=wi*wj*((h//2) if t==0 else (-h//2 if t==h//2 else 0))
        must(h*ordinary==h*sum(a*a for a in z)-2*odd_sum,('character sector',n))
        cases+=1
    print(cases,'exact cyclic-Dirichlet odd-sector identities on ordinary prime supports')
    print('PASS')


if __name__=='__main__':
    main()
