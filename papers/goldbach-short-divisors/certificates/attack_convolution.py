"""Attack the analytic convolution identity as an equality of formal log-prime vectors."""
from fractions import Fraction as F
from math import gcd,isqrt,prod

def fac(n):
    out={};p=2
    while p*p<=n:
        while n%p==0:
            out[p]=out.get(p,0)+1;n//=p
        p+=1
    if n>1:out[n]=1
    return out

def attack():
    limit=108;fs=[{}]+[fac(i) for i in range(1,limit+1)]
    pset=[i for i in range(2,limit+1) if fs[i]=={i:1}]
    mob=[0]+[(-1)**len(k) if all(e==1 for e in k.values()) else 0 for k in fs[1:]]
    tot=[0]+[prod((p-1)*p**(e-1) for p,e in f.items()) for f in fs[1:]]
    checked=0
    for n in [*range(2,244,2),30030,223092870]:
        gv=[F(0)]+[prod(F(1,p**j) if n%p==0 else -F(1,p**j*(p-1)) for p,j in f.items()) for f in fs[1:]]
        # Independent computation of every convolution coefficient; then compare both
        # logarithmic expansions without giving logarithms any floating-point values.
        coef=[F(0)]*(limit+1)
        for r in range(1,limit+1):
            for j in range(1,limit//r+1):
                coef[r*j]+=gv[r]*F(mob[j],j)
        for i in range(1,limit+1):
            assert coef[i]==(F(mob[i],tot[i]) if gcd(i,n)==1 else 0)
        for x in (1,2,3,15,37,57,63,96,108):
            lhs={p:F(0) for p in pset}
            rhs=lhs.copy()
            for i in range(1,x+1):
                if gcd(i,n)==1:
                    for p,e in fs[i].items():
                        lhs[p]-=F(mob[i]*e,tot[i])
            for r in range(1,x+1):
                for j in range(1,x//r+1):
                    v=gv[r]*F(mob[j],j)
                    for p,e in fs[r].items():rhs[p]-=e*v
                    for p,e in fs[j].items():rhs[p]-=e*v
            assert lhs==rhs
            checked+=1
    # Check the local Euler ratios by bounding partial series and a rational geometric tail.
    for p in (2,3,5,11,37,97):
        for state in (0,1):
            if p==2 and not state:continue
            terms=[F(1)]+[F(1 if state else -1,p**k*(1 if state else p-1)) for k in range(1,23)]
            rest=terms[-1]/(p-1)
            expected=F(p,p-1) if state else 1-F(1,(p-1)**2)
            assert sum(terms)+rest==expected
    print('exact convolution and prime-log vector identities:',checked,'pairs')
if __name__=='__main__':attack()

