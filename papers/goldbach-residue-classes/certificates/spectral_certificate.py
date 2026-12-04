"""An integer certificate for the 3/2 Goldbach--Linnik spectral bound.

The test weight is t^(-1/5)(1-t)^12(1+3t)^2 on 0<t<1, lambda=13/40.
No quadrature or transcendental function from a numerical library is used.
"""
from fractions import Fraction as F
from math import factorial,isqrt,prod
from argparse import ArgumentParser


def times_linear(a,c):
    r=[0]*(len(a)+1)
    for j,v in enumerate(a):
        r[j]+=c*v
        r[j+1]+=v
    return r


def cubic(indices):
    p=[1]
    for k in indices:
        p=times_linear(p,3+10*k)
    return p


def weighted(polys,coeffs):
    return [sum(c*poly[i] for c,poly in zip(coeffs,polys)) for i in range(len(polys[0]))]


def modulus_squared(a):
    b,c,d,e=a
    return [b*b,c*c-2*b*d,d*d-2*c*e,e*e]


def beta(z):
    return F(factorial(12),1)/prod(z+k for k in range(13))


def pi_lower():
    def partial(a,n):
        return sum(F((-1)**j,(2*j+1)*a**(2*j+1)) for j in range(n))
    return 16*partial(5,12)-4*partial(239,5)


def run(m=800,top=32):
    # u=10*ordinate. The base is 12!*10^13 divided by 16 linear factors;
    # the omitted factors give a numerator of degree three.
    cb=[cubic(z) for z in ((13,14,15),(0,14,15),(0,1,15),(0,1,2))]
    a=weighted(cb[:3],(1,6,9))
    b=weighted(cb[1:],(1,6,9))
    second=weighted([a,b],(13,-80))
    ns=weighted([modulus_squared(a),modulus_squared(second)],(6400,49))
    if not all(v>0 for v in ns):
        raise ArithmeticError('upper numerator would need signed interval arithmetic')
    v0=beta(F(4,5))+6*beta(F(9,5))+9*beta(F(14,5))
    v1=beta(F(9,5))+6*beta(F(14,5))+9*beta(F(19,5))
    lam=F(13,40)
    main=lam*v0*v0-2*v0*v1
    if main<=0:
        raise ArithmeticError('nonpositive main term')
    unit=1<<64
    scale=(factorial(12)*10**13*unit*m**13)**2
    cm=[((3+10*k)*m)**2 for k in range(16)]
    n=[ns[j]*m**(6-2*j) for j in range(4)]
    total=0
    for i in range(10*m*top):
        L=i*i
        R=(i+1)**2
        num=((n[3]*R+n[2])*R+n[1])*R+n[0]
        den=44800
        for c in cm:
            den*=c+L
        total+=isqrt(scale*num//den)+1
    area=F(total,10*m*unit)
    # Both |K_0| and |K_1| are <=16*12!*y^-13 on y>0.
    # 1/sqrt(7)+sqrt(7)*(1+13/80)<5.
    tail=F(80*factorial(12),12*top**12)
    pi=pi_lower()
    if not F(314159,100000)<pi<F(22,7):
        raise ArithmeticError('Machin lower bound')
    unrounded=lam*((area+tail)/pi)**2/main
    denominator=10**8
    bound=F(-(-unrounded.numerator*denominator//unrounded.denominator),denominator)
    if not bound<F(3,2):
        raise ArithmeticError(('failed to certify three halves',bound))
    print('lambda=13/40, d=7, weight=t^(-1/5)*(1-t)^12*(1+3*t)^2')
    print('mean moments',v0,v1,'bilinear mean',main)
    print('numerator polynomial in (10y)^2',ns)
    print('panels',10*m*top,'endpoint',top,'interval positive tail bound',tail)
    print('certified constant <=',bound,'< 3/2; all comparisons use integers.')
    return bound


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--mesh',type=int,default=800)
    p.add_argument('--endpoint',type=int,default=32)
    args=p.parse_args()
    if args.mesh<1 or args.endpoint<1:
        raise SystemExit('positive parameters required')
    run(args.mesh,args.endpoint)
