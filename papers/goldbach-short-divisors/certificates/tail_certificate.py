"""Exact Euler-product inequalities in the analytic proof. Python standard library.

Every algebraic comparison below uses integers or fractions. A lower square root
is produced by isqrt. The companion text proves the analytic input and tail sums.
"""
from fractions import Fraction as F
from math import isqrt, prod
from argparse import ArgumentParser

UNIT=10**12
LIMIT=90000

def primes_through(limit):
    a=bytearray(b'\1')*(limit+1)
    a[:2]=b'\0\0'
    for p in range(2,isqrt(limit)+1):
        if a[p]:
            a[p*p::p]=bytes((limit-p*p)//p+1)
    return [p for p,v in enumerate(a) if v]

def upq(n,d):
    return (n+d-1)//d

def floor_scaled(q):
    return q.numerator*UNIT//q.denominator

def ceil_scaled(q):
    return upq(q.numerator*UNIT,q.denominator)

def upper_product(u,q):
    return upq(u*q.numerator,q.denominator)

def lower_product(u,q):
    return (u*q.numerator)//q.denominator

def roots(p):
    x=isqrt(p*UNIT**2)
    return F(x,UNIT),F(x+1,UNIT)

def inside(x):
    return x/(x-1)

def outside(p,x):
    return 1+1/((p-1)*(x-1))

def bounds():
    ps=primes_through(LIMIT)
    s=2*UNIT
    h=ceil_scaled(inside(roots(2)[0]))
    v=UNIT
    for p in ps[1:]:
        x=(p-1)**2
        s=lower_product(s,F(x-1,x))
        h=upper_product(h,outside(p,roots(p)[0]))
        v=upper_product(v,F(x+1,x-1))
    # Drop primality in the tails. Their product/sum formulae are proved in the text.
    s=lower_product(s,F(LIMIT-1,LIMIT))
    a=F(2,1)/((1-F(1,LIMIT))*(1-F(1,300))*300)
    h=upper_product(h,1/(1-a))
    a=F(1,LIMIT-1)+F(1,LIMIT)
    v=upper_product(v,1/(1-a))
    assert F(s,UNIT)>F(33,25)
    assert F(h,UNIT)<F(19,2)
    assert F(v,UNIT)<F(11,5)
    c=F(19,2)/F(33,25)*F(1001,1000)
    for p in ps[1:]:
        if p>=64:break
        c*=1+1/roots(p)[0]
    assert c<260
    return ps,F(s,UNIT),F(h,UNIT),F(v,UNIT)

def margins(lo,hi,ps,s0,h0,threshold,depth):
    initial=ps[1:1+depth]
    following=ps[1+depth:]
    cases=[(2,s0,h0)]
    for p in initial:
        low,high=roots(p)
        factor=inside(low)/outside(p,high)
        cases+= [(support*p,sing*F(p-1,p-2),weight*factor)
                 for support,sing,weight in cases]
    r00=lo
    min_q=None
    while lo<=hi:
        upper=min(2*lo-1,hi)
        limit=(upper+1)**8
        c=F(31,2)+F(1415,1000)*upper.bit_length()*F(694,1000)
        root_lo=isqrt(lo)
        row=None
        for support,sing,weight in cases:
            if support**3>=limit:continue
            for p in following:
                new=support*p
                if new**3>=limit:break
                support=new
                weight*=inside(roots(p)[0])
            # This is a lower bound on M_D(n). The Euler coefficient isolation supplies sing.
            lower=sing-c*weight/root_lo
            if row is None or lower<row:row=lower
        assert row is not None
        score=floor_scaled(row)
        if min_q is None or score<min_q:min_q=score
        print(f'{lo} {upper} {score}/{UNIT}')
        if row<=threshold:
            raise ValueError(f'row at {lo} did not prove {threshold}')
        lo=upper+1
    print(f'uniform floor from {r00} through {hi}: {min_q}/{UNIT}')
    return min_q

def infinite_checks():
    # 10^(49/9)>250000 and 10^(35/9)>7000.
    assert 10**49>250000**9 and 10**35>7000**9
    assert 260*(F(31,2)+F(1415,1000)*33)/250000 < F(7,100)
    assert F(11,5)*(F(43,1000)/28+2*F(10032,10**6)) < F(1,20)
    assert 260*(F(43,1000)+F(10032,10**6)*66)/28/7000 < F(1,1000)
    assert F(7,100)+F(1,20)+F(1,1000)<F(1,8)

if __name__=='__main__':
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--start',type=int,default=60000000)
    ap.add_argument('--depth',type=int,default=10)
    ap.add_argument('--threshold',type=F,default=F(1))
    opts=ap.parse_args()
    ps,s,h,v=bounds()
    print("S0 lower, H0 upper, V upper:",s,h,v)
    infinite_checks()
    margins(opts.start,10**14,ps,s,h,opts.threshold,opts.depth)
