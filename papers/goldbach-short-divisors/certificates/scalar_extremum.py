"""Identify the exact global extremizer of the scalar PNT recentering cost.

This file verifies its finite part, enclosing every transcendental comparison.
"""
from fractions import Fraction as F
from math import gcd,isqrt,prod
from pathlib import Path
import sys
from log_grid import atlas

def refine(i,K,B,g):
    e=i.bit_length()-1
    z=1<<e
    j=(K*(i-z))//z
    a=K*i-z*(K+j)
    b=z*(K+j)
    # t=a/b, log(1+t) lies between t-t^2/2 and t.
    lower=(B*a*(2*b-a))//(2*b*b)
    upper=(B*a+b-1)//b
    return e*g[K]+g[j]+lower, e*(g[K]+2)+g[j]+2+upper

def sieve(limit):
    v=bytearray(b'\1')*(limit+1);v[:2]=b'\0\0'
    for p in range(2,isqrt(limit)+1):
        if v[p]:
            v[p*p::p]=bytes((limit-p*p)//p+1)
    return v

def verify():
    top=3594640
    K,B,g=atlas()
    pr=sieve(top)
    # L = product_{p odd}(1+1/(p(p-1))). For p>100 the excesses sum to <=1/100.
    L=prod(1+F(1,p*(p-1)) for p in range(3,101) if pr[p])*F(100,99)
    assert L<F(33,25)
    assert F(1,5)*F(33,25)*(F(19,50)/14+F(1,2)*F(19,50)**2)<F(27,1000)
    M=1024
    weights=[(0,0)]*(M+1)
    acc=[0]*(M+1)
    for d in range(3,M+1,2):
        ps=[p for p in range(3,d+1,2) if pr[p] and d%p==0]
        if all(d%(p*p) for p in ps):
            phi=prod(p-1 for p in ps)
            l,h=refine(d,K,B,g)
            weights[d]=(l//phi,(h+phi-1)//phi)
    for d in range(1,M+1):acc[d]=acc[d-1]+weights[d][1]
    tl,th=refine(2,K,B,g)
    hits=[]
    for n in range(4,top+1,2):
        if pr[n-1]:
            l,h=refine(n-1,K,B,g);tl+=l;th+=h
        if n<=50000:continue
        D=isqrt(n//isqrt(isqrt(n)))
        assert D<=M
        center=B*n
        upper_gap=max(abs(center-tl),abs(center-th))
        if upper_gap*acc[D]*100<=3*n*B*B:continue
        upper,lower=0,0
        for d in range(3,D+1,2):
            if gcd(d,n)==1:
                lower+=weights[d][0];upper+=weights[d][1]
        lower_gap=max(tl-center,center-th,0)
        lo,hi=F(lower_gap*lower,n*B*B),F(upper_gap*upper,n*B*B)
        if hi>F(3,100):hits.append((n,lo,hi))
    hits.sort(key=lambda h:-h[2])
    assert hits
    x=hits[0]
    other=max([F(3,100)]+[h[2] for h in hits[1:]])
    assert x[1]>other
    k=10**12
    print('inputs', (top-50000)//2, 'exact near-max candidates',len(hits))
    print('unique maximizer',x[0], 'lower', x[1].numerator*k//x[1].denominator,'/',k,
          'upper',-(-x[2].numerator*k//x[2].denominator),'/', k)
    print('all other ratios at most',-(-other.numerator*k//other.denominator),'/',k)
    return x

if __name__=='__main__':verify()

