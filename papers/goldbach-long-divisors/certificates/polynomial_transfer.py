"""Exact independent checks of the polynomial restriction and Droll transfer algebra."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, prod


def need(condition, label):
    if not condition:
        raise ArithmeticError(label)


def table(k, sigma):
    pairs=[(4,0)]
    if k>=3:
        pairs.append((8,1))
    pairs += [(r*(r+1),r*(r-1)//2) for r in range(2,k+1)]
    return min((2*sigma*k+2*b)/h for h,b in pairs)


def exponent_tests():
    expected=[[F(2,5),F(11,20),F(13,20),F(3,4),F(62,75),F(89,105)],
              [F(1,3),F(1,2),F(7,12),F(2,3),F(3,4),F(37,45)]]
    for sigma,row in zip((F(2,5),F(1,3)),expected):
        computed=[table(k,sigma) for k in range(2,8)]
        need(computed==row,('table entries',sigma,computed,row))
        print('sigma',sigma,'table',*(str(v) for v in computed))
    checks=0
    for k in range(2,101):
        for sigma in (F(1,3),F(3,8),F(2,5),F(5,11),F(1,2)):
            best_r=max(2,min(k,ceil(2*sigma*k)))
            def value(r):
                return (2*sigma*k+r*(r-1))/(r*(r+1))
            need(value(best_r)==min(value(r) for r in range(2,k+1)),('Wooley rank',k,sigma))
            thin=2+table(k,sigma)/k
            need(F(13,8)+F(1,k)<=thin,('truncation bias',k,sigma))
            model_errors=[2+2*F(3,8)-F(3,4),1+F(1,k)+F(3,8),F(1,k)+2*F(3,4)]
            need(max(model_errors)<=2<=thin,('moving cutoff',k))
            checks+=1
    gaps=0
    for a in [F(1,3)+F(1,d) for d in (12,24,49,100,1000,10001)]:
        s0=F(3,40)*(a-F(1,3))
        xi=s0/10000
        delta=(F(1,2)-a)/2+s0
        r=a/2-s0
        for j in range(1,51):
            w=xi/(4*(j+1))
            need(min(xi/(j+1),s0-4*xi,2*s0-2*xi,2*s0-4*xi,10*xi)>w,'discarded powers')
            need(r-2*delta==170000*xi>46*xi+w,'rank margin')
            gaps+=1
    c=F(3,1600000)
    for t in (F(2),F(3),F(10),F(100),F(1000000)):
        gamma=F(1,3)+F(1,15)/(1+c*(t-2))
        need(gamma==F(2,5)-(t-2)*c*(gamma-F(1,3)),'high moment balance')
    # A hypothetical error of size X^(7/10) at every even n passes every
    # published Droll threshold. Its second moment has exponent exactly 12/5.
    need(F(7,10)<1-F(1,6400000) and 1+2*F(7,10)==F(12,5),'false-7/3 attack')
    print(checks,'rank/bias/short-freeze tests and',gaps,'signed shell margin tests. False 7/3 transfer rejected.')


def divisors(n):
    return tuple(i for i in range(1,n+1) if n%i==0)


def poly(coeff,m):
    z=0
    for a in reversed(coeff):
        z=z*m+a
    return 2*z


def combinatorial_tests():
    residues=diffs=slices=0
    off_diagonal=0
    shapes=((0,0,1),(1,-9,6),(7,3,0,-2,1),(2,-5,0,0,3),(10,0,-6,0,0,1))
    for c in shapes:
        k=len(c)-1
        con=0
        for x in c[1:]:
            con=gcd(con,2*x)
        vals=[poly(c,m) for m in range(1,10)]
        delta=Counter(x-y for x in vals for y in vals)
        for d,r in delta.items():
            if d:
                # Exact signed divisor count using candidate integer shifts.
                upper=2*(k-1)*sum(abs(d)%i==0 for i in range(1,10))
                need(r<=upper,('difference multiplicity',c,d,r,upper))
            else:
                need(r<=k*len(vals),('zero difference',c,r))
            diffs+=1
        for q in range(1,225):
            factors=[i for i in divisors(q) if i>=2 and len(divisors(i))==2]
            if prod(factors)!=q:
                continue
            counts=Counter(poly(c,m)%q for m in range(q))
            limit=prod(p if con%p==0 else k for p in factors)
            need(max(counts.values())<=limit,('squarefree roots',c,q,limit))
            for left,length in ((0,0),(7,1),(4,11),(3,25),(7,51)):
                local=Counter(poly(c,m)%q for m in range(left,left+length))
                need(not local or max(local.values())<=limit*(1+length//q),('local roots',q,length))
                residues+=1
        # q=6 in the Wronskian projection, two free coordinate sums checked
        # against exact translated Parseval coefficients of the positive moment.
        for subset in ((1,3,4),(1,2,5,6),(1,5,7)):
            raw=Counter()
            for u in product(subset,repeat=3):
                raw[sum(u),sum(poly(c,m) for m in u)]+=1
            J=sum(z*z for z in raw.values())
            proj=Counter()
            for (j,z),v in raw.items():
                proj[z]+=v
            moment=sum(v*v for v in proj.values())
            fibers=Counter()
            for (j,z),v in raw.items():
                for (kidx,other),vv in raw.items():
                    if z==other:
                        fibers[j-kidx]+=v*vv
            need(sum(fibers.values())==moment and max(fibers.values())==J,'offset projection')
            slices+=len(fibers)
            off_diagonal+=sum(1 for shift,mass in fibers.items() if shift and mass)
            # Arbitrary signed coefficients vs. positive weights in each level.
            sign={m:(-1)**m for m in subset}
            corr=Counter()
            for u in product(subset,repeat=3):
                corr[sum(poly(c,m) for m in u)]+=prod(sign[m] for m in u)
            need(sum(v*v for v in corr.values())<=moment,'complex majorant sign adversary')
    need(off_diagonal>=2,'projection never exercised a nonzero missing-coordinate offset')
    print(residues,'squarefree polynomial progression cases,',diffs,'difference multiplicities,',
          slices,'translated moment coefficients, including',off_diagonal,'at nonzero offsets.')


def ramanujan_tests():
    N=80
    factors={r:[p for p in divisors(r) if p>1 and len(divisors(p))==2] for r in range(1,N+1)}
    mu={r:((-1)**len(ps) if prod(ps)==r else 0) for r,ps in factors.items()}
    for q in range(1,N+1):
        if mu[q]==0:
            continue
        for n in range(1,101):
            by_div=sum(d*mu[q//d] for d in divisors(gcd(q,n)))
            by_prod=prod(p-1 if p and n%p==0 else -1 for p in factors[q])
            need(by_div==by_prod and abs(by_div)<=gcd(q,n),('Ramanujan tail',q,n))
    print('factorwise Ramanujan identities through q=80 and n=100.')


if __name__=='__main__':
    exponent_tests()
    combinatorial_tests()
    ramanujan_tests()
    print('PASS')
