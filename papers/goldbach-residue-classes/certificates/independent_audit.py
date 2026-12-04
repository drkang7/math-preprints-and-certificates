"""Independent finite attacks on the least-Goldbach spectral comparison."""
from fractions import Fraction as F
from math import factorial,gcd,isqrt,prod


def need(ok,tag):
    if not ok:
        raise ArithmeticError(tag)


def mul(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def square(a):
    return a[0]*a[0]+a[1]*a[1]


def beta(j,t):
    v=(1,0)
    for k in range(13):
        v=mul(v,(F(3,10)+j+k,t))
    s=F(factorial(12),square(v))
    return s*v[0],-s*v[1]


def actual_k(j,t):
    vals=[beta(j+i,t) for i in range(3)]
    return tuple(sum(w*v[k] for w,v in zip((1,6,9),vals)) for k in range(2))


def algebra():
    # Independently recover each numerator at 12 rational ordinates by direct
    # complex beta products. Degree <=3 is also apparent from their common
    # denominator, which contributes exactly three missing linear factors.
    n=(131776478394560064,447934617140288,347285439232,57948416)
    for t in [F(k,17) for k in range(12)]:
        A=actual_k(0,t)
        B=actual_k(1,t)
        U=tuple(F(13,80)*r-s for r,s in zip(A,B))
        value=square(A)/7+7*square(U)
        u=10*t
        N=sum(c*u**(2*k) for k,c in enumerate(n))
        den=44800*prod((3+10*j)**2+u**2 for j in range(16))
        need(value==(factorial(12)*10**13)**2*N/den,('beta polynomial',t))
    # The positive half-integrand is decreasing. Check D'N - N'D exactly in
    # X=(10*t)^2 for the denominator D=prod(X+(3+10k)^2).
    den=[1]
    for k in range(16):
        f=(3+10*k)**2
        den=[(den[j]*f if j<len(den) else 0)+(den[j-1] if j else 0)
             for j in range(len(den)+1)]
    cp=[0]*(len(den)+2)
    for i,a in enumerate(den):
        for j,b in enumerate(n):
            if i+j:
                cp[i+j-1]+=(i-j)*a*b
    need(all(c>0 for c in cp),'monotone rational integrand')
    # Uniform cells, an alternate mesh and endpoint, round with a different
    # root grid; use direct left endpoints proved valid by the derivative.
    m=500
    h=29
    Q=1<<75
    mul0=(factorial(12)*10**13*Q*m**13)**2
    ns=[v*m**(6-2*k) for k,v in enumerate(n)]
    constants=[(m*(3+10*k))**2 for k in range(16)]
    area=0
    for i in range(10*m*h):
        u=i*i
        z=((ns[3]*u+ns[2])*u+ns[1])*u+ns[0]
        den=44800*prod(c+u for c in constants)
        area+=isqrt(z*mul0//den)+1
    # Independent lower bound for pi: Machin identity with only five and six
    # pairs gives more than enough precision; use the coarser 3.14159.
    atan5=sum(F((-1)**j,(2*j+1)*5**(2*j+1)) for j in range(10))
    atan239=sum(F((-1)**j,(2*j+1)*239**(2*j+1)) for j in range(3))
    pi=F(314159,100000)
    need(16*atan5-4*atan239>pi,'pi bound')
    I=(F(area,10*m*Q)+F(80*factorial(12),12*h**12))/pi
    # Recover the means by expansion of (1-t)^12(1+3t)^2 instead of beta.
    from math import comb
    co=[0]*15
    for k in range(13):
        for l,z in enumerate((1,6,9)):
            co[k+l]+=(-1)**k*comb(12,k)*z
    V=[sum(v/(F(4,5)+k+j) for k,v in enumerate(co)) for j in range(2)]
    l=F(13,40)
    result=l*I**2/(l*V[0]**2-2*V[0]*V[1])
    need(result<F(3,2),'3/2 missed')
    return F(-(-result.numerator*10**8//result.denominator),10**8)


def discrete():
    count=0
    primes=[p for p in range(3,130,2) if all(p%d for d in range(2,isqrt(p)+1))]
    for q in range(3,45):
        units={i for i in range(q) if gcd(i,q)==1}
        ps=[p for p in range(2,q+1) if q%p==0 and all(p%k for k in range(2,isqrt(p)+1))]
        for b in range(q):
            if not q%2 and b%2:
                continue
            U={r for r in units if (b-r)%q in units}
            density=prod(F(p*(p-2+(b%p==0)),(p-1)**2) for p in ps)
            need(F(q*len(U),len(units)**2)==density,('density',q,b))
            alt=prod(F(p-2,p-1) for p in ps if b%p)
            need(alt==F(len(U),len(units)),('inclusion',q,b))
            for x in (13,43,127):
                W={r:[0,0] for r in units}
                weights={p:(x-p)*(p%11+1) for p in primes if p<x and p%q in units}
                for p,w in weights.items():
                    W[p%q][0]+=w*x
                    W[p%q][1]+=w*p
                # lambda=13/40, common denominator 40*x^2. This calculation
                # also tests all orientations of the ordered pair and odd prime parity.
                glob=sum(13*W[r][0]*W[(b-r)%q][0]-40*W[r][1]*W[(b-r)%q][0]
                         -40*W[r][0]*W[(b-r)%q][1] for r in U)
                direct=sum(w*v*x*(13*x-40*(p+t)) for p,w in weights.items()
                           for t,v in weights.items() if (p+t-b)%q==0)
                need(glob==direct,('quadratic convolution',q,b,x))
                if glob>0:
                    need(any((p+t-b)%q==0 and 40*(p+t)<13*x
                             for p in weights for t in weights),('threshold implication',q,b,x))
                count+=1
    l=F(9,8)
    g00,g01,g11=F(1),F(1,4),F(5,27)
    det=g00*g11-g01*g01
    n2=(l*g00-2*g01)**2+4*det
    need(n2==l*l-l+F(20,27) and l*l*n2/(l-F(1,2))**2<F(17,10)**2,'old eigenvalue')
    for i in range(9):
        for j in range(9):
            c=i+j+1
            g=F(1,c)-F(i+j,c*c)+F(2*i*j,c**3)
            need(g==F(2*i*j+i+j+1,c**3),('old Gram',i,j))
    return count


if __name__=='__main__':
    print('Discrete subgroup/main term, reflected bilinear identity and positivity:',discrete(),'cases.')
    print('Independent direct-complex, derivative-monotonicity and alternate Riemann enclosure:',algebra(),'< 3/2. PASS.')
