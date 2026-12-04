"""Exact finite attacks on the complex ellipsoid and reflected witness."""
from fractions import Fraction as F
from itertools import combinations,permutations
from math import ceil
from random import Random


def add(a,b):
    return a[0]+b[0],a[1]+b[1]


def mul(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def conj(a):
    return a[0],-a[1]


def det(a):
    n=len(a)
    result=(0,0)
    for p in permutations(range(n)):
        z=(1,0)
        for i in range(n):
            z=mul(z,a[i][p[i]])
        if sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))%2:
            z=(-z[0],-z[1])
        result=add(result,z)
    return result


def run():
    rng=Random(20261201)
    minors=0
    phases=[(1,0),(0,1),(-1,0),(0,-1)]
    for d in (2,3,4):
        for rep in range(30):
            k=d+3
            vec=[[(rng.randrange(-4,5),rng.randrange(-4,5)) for _ in range(d)] for _ in range(k)]
            phase=[rng.choice(phases) for _ in range(k)]
            z=[(0,0) for _ in range(d)]
            g=[[(0,0) for j in range(d)] for i in range(d)]
            for a,u in zip(vec,phase):
                for i in range(d):
                    z[i]=add(z[i],mul(u,a[i]))
                    for j in range(d):
                        g[i][j]=add(g[i][j],mul((k,0),mul(a[i],conj(a[j]))))
            for i in range(d):
                for j in range(d):
                    v=mul(z[i],conj(z[j]))
                    g[i][j]=add(g[i][j],(-v[0],-v[1]))
            for size in range(1,d+1):
                for sel in combinations(range(d),size):
                    re,im=det([[g[i][j] for j in sel] for i in sel])
                    if im or re<0:
                        raise ArithmeticError('Gram Cauchy failed')
                    minors+=1
    # z=(1,i) satisfies every real-direction bound with G=I but violates
    # z*z^* <=I over C^2. This is the necessity of the shifted test.
    for i in range(-7,8):
        for j in range(-7,8):
            h=add(mul((i,0),(1,0)),mul((j,0),(0,1)))
            if mul(h,conj(h))!=(i*i+j*j,0):
                raise ArithmeticError('real-direction identity')
    wrong=[[(0,0),(0,1)],[(0,-1),(0,0)]]
    if det(wrong)!=(-1,0):
        raise ArithmeticError('complex counterexample failed')
    pixels=0
    for den in range(1,21):
        for n in range(-25,26):
            t=F(n,den)
            y=1/(1+t*t)
            z=t*y
            for d,v in [(F(3,5),F(-2,7)),(F(7,8),F(1,4)),(F(3,2),F(11,8))]:
                A=d*d+v*v-1
                B=-2*v
                if (1+t*t)/(d*d+(t-v)**2)!=1/(1+A*y+B*z):
                    raise ArithmeticError('shifted Poisson coordinate')
                pixels+=1
    margins=0
    for j in range(16,1200):
        for e in (F(1,j),F(100,100*j+31)):
            k=ceil(1/e)
            delta=F(1,k)
            lam=1+delta
            alpha=e*delta/100
            lower=(1-3*e)-(1+e)*lam/(1+16*e)
            if not (lower>3*e and alpha/lam>=e*e/220 and lam*lam<2):
                raise ArithmeticError(('explicit margin',e))
            if not (1-2*delta-e/2-4*alpha*k>=1-3*e and 32*alpha<=e*delta):
                raise ArithmeticError(('Gram loss',e))
            margins+=1
    pairs=0
    for k in range(2,151):
        de=F(1,k)
        v=[rng.randrange(-100,101) for j in range(k)]
        mv=[0]*k
        for i in range(k):
            j=k-1-i
            mv[j]=k*v[i]
            if (i+1)*de+(j+1)*de!=1+de or k-1-j!=i:
                raise ArithmeticError('reflected support')
            pairs+=1
        if sum((de*x)**2 for x in mv)!=sum(x*x for x in v) or sum(de*k*de for _ in v)!=1:
            raise ArithmeticError('unit mass and squared operator')
    print(f'{minors} complex Hermitian positive principal minors; real-only counterexample has determinant -1.')
    print(f'{pixels} shifted Poisson identities; {margins} rational margins and {pairs} reversed support bins. PASS.')


if __name__=='__main__':
    run()
