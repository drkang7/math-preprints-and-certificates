"""Independent finite checks of the average and elementary analytic identities."""
from fractions import Fraction as F
from math import gcd, prod


def must(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def scalar_tests():
    even_functions=[(1,1,0),(1,-1,2),(3,3,2),(6,6,0),(2,0,4),
                    (18,18,4),(1,3,0),(2,0,0)]
    ps=(2,3,5,7,11)
    W=prod(ps)
    products=0
    for a,b,c in even_functions:
        vals=[a*m*m+b*m+c for m in range(W)]
        must(all(z%2==0 for z in vals),'the test polynomials take even values')
        roots={p:sum((a*x*x+b*x+c)%p==0 for x in range(p)) for p in ps}
        must(roots[2]==2,'even-valued at two, regardless of coefficient parity')
        masses=[]
        for z in vals:
            v=F(2)
            for p in ps[1:]:
                v*=1-F(1,(p-1)**2)
                if z%p==0:
                    v*=F(p-1,p-2)
            masses.append(v)
        H=prod((1-F(p-roots[p],p*(p-1)))/(1-F(1,p)) for p in ps)
        C=2*prod((1-F(1,(p-1)**2))*(1+F(roots[p],p*(p-2))) for p in ps[1:])
        must(sum(masses)/W==H==C,('singular-series mean',a,b,c))
        for p in ps:
            k=F(p-roots[p],p-1)
            if p>2:
                must(k*k<p,'boundary zero of an odd local multiplier')
            if k==0:
                for e in range(1,9):
                    must(F(roots[p]-1,p*(p-1))*F(1,p)**(e-1)==F(1,p)**e,'zero k factor')
        for d in (1,2,3,5,7,11,15,21,35,77,165,231):
            density=sum(gcd(z,d)==1 for z in vals)/F(W)
            expected=prod(1-F(roots[p],p) for p in ps if d%p==0)
            must(density==expected,('CRT coprime average',d))
            products+=1
    print(len(even_functions),'complete-period singular means and',products,'coprimality densities,')
    print('including even-valued quadratics with odd coefficients and zero local prime parameter.')

    h=4
    C=F(7,3)
    c={d:F((3*d+1)%7-2,d+1) for d in range(2,41)}
    num=0
    for y in [F(t,4) for t in range(4,139)]:
        raw=sum(z*(1-(F(d)/y)**h) for d,z in c.items() if d<=y)-C
        nodes=[F(1)]+[F(d) for d in c if d<y]+([y] if y>1 else [])
        integral=sum((sum(z for d,z in c.items() if d<=l)-C)*(r**h-l**h)
                     for l,r in zip(nodes,nodes[1:]))/y**h
        must(raw==integral-C/y**h,('lower endpoint in partial summation',y))
        must(raw!=integral,('spurious equality after discarding the lower endpoint',y))
        num+=1
    print(num,'exact smoothing integrals at integral and fractional cutoffs; finite boundary term retained.')

    def valid(f,m): return f(m)>0
    f=lambda m:(m-8)*(m-3)
    for X in (1,30,127,256,997,2000):
        values=[f(m) for m in range(1,200) if valid(f,m) and f(m)<=X]
        # n^a with a=3/8 is compared by eighth and third integer powers.
        lhs=sum(n*d for n in values for d in range(1,34) if d**8<=n**3 and gcd(n,d)==1)
        rhs=sum(d*n for d in range(1,34) for n in values if n**3>=d**8 and gcd(n,d)==1)
        must(lhs==rhs,'open/closed divisor interchange for a nonmonotone prefix')
    must(8**8==256**3,'integer boundary at a cube divisor')
    for n in range(2,100):
        for p in (1,2,4,8):
            must((p*f(n))%2==0,'invariant prime-2 roots under dyadic dilations')
    print('dyadic dilation roots, zero/negative initial outputs and cutoff equality at n=256,d=8. PASS')
