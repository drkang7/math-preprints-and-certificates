"""Arithmetic and linear-algebra attacks on the joint quadratic rank formula.

Local counts are enumerated in finite fields. Euler coefficients are separately
recovered by inverting the residue-density divisor sum. All comparisons are exact.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, prod


def need(test, detail):
    if not test:
        raise ArithmeticError(detail)


def factors(n):
    n=abs(n)
    out={}
    d=2
    while d*d<=n:
        while n%d==0:
            out[d]=out.get(d,0)+1
            n//=d
        d+=1
    if n>1:
        out[n]=1
    return out


def divisors(n):
    out=[1]
    for p,e in factors(n).items():
        out=[d*p**j for d in out for j in range(e+1)]
    return sorted(out)


def mu(n):
    v=factors(n)
    return 0 if any(e>1 for e in v.values()) else (-1)**len(v)


def phi(n):
    return prod(p**(e-1)*(p-1) for p,e in factors(n).items())


def poly(q,x):
    a,b,c=q
    return (a*x+b)*x+c


def disc(q):
    a,b,c=q
    return b*b-4*a*c


def square_class(d):
    return 0 if d==0 else (1 if d>0 else -1)*prod(p for p,e in factors(d).items() if e%2)


def roots(q,p):
    return sum(poly(q,x)%p==0 for x in range(p))


def local(q,p):
    return F(roots(q,p)-1,p*(p-1))


def coeff(q,n):
    return prod((local(q,p)/p**(e-1) for p,e in factors(n).items()),start=F(1))


def rank(rows):
    if not rows:
        return 0
    A=[[F(x) for x in row] for row in rows]
    m,n=len(A),len(A[0])
    pivot=0
    for j in range(n):
        root=next((t for t in range(pivot,m) if A[t][j]),None)
        if root is None:
            continue
        A[pivot],A[root]=A[root],A[pivot]
        scale=A[pivot][j]
        A[pivot]=[x/scale for x in A[pivot]]
        for i in range(pivot+1,m):
            z=A[i][j]
            if z:
                A[i]=[x-z*y for x,y in zip(A[i],A[pivot])]
        pivot+=1
        if pivot==m:
            break
    return pivot


def bad_set(qs):
    ps={2}
    for q in qs:
        a,b,c=q
        data=[a,gcd(gcd(a,b),c)]
        if disc(q):
            data.append(disc(q))
        for x in data:
            ps.update(factors(x))
    return sorted(ps)


def verify_original_coeff(qs):
    checks=0
    for q in qs:
        old={}
        for d in range(1,301):
            # Unweighted natural residue density on the original polynomial.
            units=sum(gcd(poly(q,x),d)==1 for x in range(d))
            old[d]=F(mu(d)*units,phi(d)*d)
        for n in range(1,301):
            inv=sum(old[d]/(n//d) for d in divisors(n))
            need(inv==coeff(q,n),('divisor inversion',q,n,inv,coeff(q,n)))
            checks+=1
    print(checks,'original coprimality-density coefficients invert to Euler coefficients')


def verify_group_ranks(qs):
    S=bad_set(qs)
    ds=divisors(prod(S))
    groups=defaultdict(list)
    for i,q in enumerate(qs):
        groups[square_class(disc(q))].append(i)
    ranks={}
    for D,B in groups.items():
        row=[[coeff(qs[i],d) for i in B] for d in ds]
        U=[[prod(roots(qs[i],p)-1 for p in factors(d)) for i in B] for d in ds]
        gram=[[prod(1+(roots(qs[i],p)-1)*(roots(qs[j],p)-1) for p in S) for j in B] for i in B]
        need(gram==[[sum(line[a]*line[b] for line in U) for b in range(len(B))]
                    for a in range(len(B))],('integer compressed Gram',D))
        ranks[D]=rank(gram)
        need(ranks[D]==rank(row)==rank(U),('field rank',D))
    flat=rank([[coeff(q,n) for q in qs] for n in range(1,211)])
    need(flat==sum(ranks.values()),('uncategorized coefficient rank',flat,ranks))
    # Independent Legendre symbol by enumerating NONZERO quadratic residues.
    for p in range(3,300):
        if list(factors(p))!=[p] or p in S:
            continue
        sq={x*x%p for x in range(1,p)}
        for q in qs:
            d=disc(q)
            predicted=1 if not d else 1+(1 if d%p in sq else -1)
            need(roots(q,p)==predicted,('unramified split',p,q,predicted))
    print('bad primes',S,'block ranks',sorted(ranks.items()),'direct uncategorized rank',flat)
    return ranks


def verify_edgelist():
    # Entries are for Q=2P in descending coefficient order.
    pos=[(2,2,0),(2,6,0),(18,18,4),(6,6,0)]
    neg=[(2,0,2),(6,0,6)]
    degen=[(2,0,0),(18,12,2),(6,0,0)]
    cross=[(2,0,-4),(2,0,4)]
    qs=pos+neg+degen+cross
    need([roots(q,3) for q in pos]==[2,1,0,3],'four-way bad local counts')
    need(all(roots(q,2)==2 for q in qs),'even-valued polynomials at 2')
    verify_original_coeff(qs)
    r=verify_group_ranks(qs)
    need(r=={1:2,-1:2,0:2,2:1,-2:1},('wrong rank for signed or zero discriminants',r))
    # Full kernel at every prime power and at mixed squarefree/composite indices.
    for n in range(1,501):
        u=[coeff(q,n) for q in pos]
        need(u[0]-2*u[1]+u[2]==u[3]-2*u[0]+u[1]==0,('exact null relations',n))
    # Would the three most tempting incorrect groupings have detected this?
    need(square_class(disc(pos[0]))==1 and square_class(disc(neg[0]))==-1 and
         roots(pos[0],7)!=roots(neg[0],7),'sign of the discriminant matters')
    need(roots(degen[0],5)==1 and roots(pos[0],5)==2,'zero is not a square character')
    need(roots(pos[3],3)==3 and roots(pos[0],3)==2,'content is visible at its primes')
    need(roots(pos[2],3)==0 and disc(pos[2])%3==0,'a nonunit leading coefficient can suppress the root')
    print('REJECT: merging positive and negative classes, replacing zero by principal, dropping content,')
    print('        and using the unit-leading-coefficient root formula at all bad primes.')

    # More than one bad prime in a common field. Independent choices of content
    # at 3 and 5 give a true four-dimensional product, unlike four rows at one prime.
    tensor=[(2*j,2*j,0) for j in (1,3,5,15)]
    need(verify_group_ranks(tensor)=={1:4},'failed two-prime tensor rank')
    # Proportional variables/shifts yield repeated columns even at ramified primes.
    shifts=[(2,0,2),(2,4,4),(2,8,10)]
    need(verify_group_ranks(shifts)=={-1:1},'translation changed an Euler multiplier')
    print('500 complete Dirichlet-coefficient tests for both null relations.')


def geometry_tests():
    for j in range(101):
        sigma=2+F(j,100)
        r2=(sigma+F(1,2))**2+F(1,4)
        R2=(sigma+F(3,4))**2
        need(r2<R2 and sigma-(sigma+F(3,4))==-F(3,4),'uniform Jensen disk')
    # With multiplicity a single zero in the numerator need not remove a multiple pole.
    for m,e in product(range(1,9),range(9)):
        remaining=max(0,m-e)
        derivative_order=remaining+1 if remaining else 0
        need((derivative_order>=2)==(e<m),'zero multiplicity/derivative')
    need(F(3,2)-F(3,8)*F(1,2)==F(21,16)>F(5,4),'abscissa transfer')
    print('101 Jensen geometries, 72 pole-order cases and the exponent conversion.')


if __name__=='__main__':
    from quadratic_base import scalar_tests

    verify_edgelist()
    geometry_tests()
    scalar_tests()
    print('PASS')
