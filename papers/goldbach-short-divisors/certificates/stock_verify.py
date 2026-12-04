"""Pure Python verifier for the finite truncated singular-series lower certificate.

Reads the leaf certificate and the integer logarithm grid. No third-party
modules, compiler, binaries, or transcendental functions are used.
"""

from argparse import ArgumentParser
from array import array
from heapq import heappush, heapreplace
from itertools import combinations
from math import comb, gcd, isqrt, prod
from pathlib import Path
from time import monotonic


SMALL=(3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101)


def require(test,reason):
    if not test:
        raise ArithmeticError(reason)


def read_grid(path):
    k,b,*g=map(int,Path(path).read_text(encoding='ascii').split())
    require(k==4096 and b==2**34 and len(g)==k+1 and g[0]==0,'invalid grid header')
    scale=2**101
    lo=hi=0
    for i in range(k):
        m=k+i
        num=60*m**5-30*m**4+20*m**3-15*m*m+12*m-10
        den=60*m**6
        lo+=scale*num//den
        hi+=-(-(scale*(7*m*num+60))//(7*m*den))
        require(g[i+1]*scale<=b*lo<=b*hi<=(g[i+1]+2)*scale,('log interval',i))
    return k,b,g


def read_rows(path,lo,hi,num,den,b):
    rows=[tuple(map(int,line.split())) for line in Path(path).read_text(encoding='ascii').splitlines()]
    require(bool(rows),'empty table')
    largest=max(j for a,z,j,s,w in rows)
    require(largest<len(SMALL),'missing small prime')
    for a,z,j,s,w in rows:
        require(lo<=a<=z<=hi and 0<=j<=largest and den*w>num*b,'invalid row')
        require(s==2*prod(p for p in SMALL[:j] if s%p==0),'invalid small support')
    for n in range(largest+1):
        for choice in combinations(SMALL[:largest],n):
            q=prod(choice)
            cover=sorted((a,z) for a,z,j,s,w in rows if 2*gcd(q,prod(SMALL[:j]))==s)
            nxt=lo
            for a,z in cover:
                require(a==nxt,('gap or overlap',q,a,nxt))
                nxt=z+1
            require(nxt==hi+1,('incomplete coverage',q,nxt))
    return rows


def odd_weights(top,K,grid):
    count=(top+1)//2
    # Assign an actual prime divisor to each odd composite. Later primes can
    # overwrite earlier prime divisors; either works in the totient recursion.
    factor=array('H',[0])*count
    require(isqrt(top)<65536,'factor word too small')
    for p in range(3,isqrt(top)+1,2):
        if factor[p//2]==0:
            start=p*p//2
            size=(count-1-start)//p+1
            factor[start::p]=array('H',[p])*size
    omega=bytearray(count)
    coeff=array('q',[0])*count
    for i in range(1,count):
        d=2*i+1
        p=factor[i]
        if not p:
            coeff[i]=d-1
            omega[i]=1
        else:
            m=d//p
            u=m//2
            if m%p==0:
                coeff[i]=p*coeff[u]
            else:
                coeff[i]=(p-1)*coeff[u]
                if omega[u]:
                    omega[i]=omega[u]+1
    del factor
    power=2
    exp=1
    for i in range(1,count):
        d=2*i+1
        if d>2*power:
            power*=2
            exp+=1
        degree=omega[i]
        if not degree:
            coeff[i]=0
            continue
        t=(d-power)*K//power
        phi=coeff[i]
        if degree%2:
            coeff[i]=(exp*grid[K]+grid[t])//phi
        else:
            upper=exp*(grid[K]+2)+grid[t+1]+2
            coeff[i]=-((upper+phi-1)//phi)
    return coeff,omega


def ceiling_cube_root(x):
    a,b=0,1
    while b**3<x:
        b*=2
    while a+1<b:
        m=(a+b)//2
        if m**3>=x:
            b=m
        else:
            a=m
    return b


def verify_row(row,weights,omega):
    a,b,j,s,expected=row
    budget=((b+1)*ceiling_cube_root(b+1))**2//s
    k=0
    product=1
    for p in SMALL[j:]:
        if p>b or product*p>budget:
            break
        product*=p
        k+=1
    else:
        raise ArithmeticError('insufficient primes to bound support')
    n0,n1=(a+1)//2,(b+1)//2
    if s==2:
        w=memoryview(weights)
    else:
        masked=weights[:n1]
        for p in SMALL[:j]:
            if s%p==0:
                begin=p//2
                masked[begin::p]=array('q',[0])*((n1-1-begin)//p+1)
        w=memoryview(masked)

    running=sum(w[:n0]);initial=running
    for term in w[n0:n1]:
        running+=term
        if running<initial:
            initial=running
    heaps=[[] for _ in range(k+1)]
    caps=[comb(k,h) for h in range(k+1)]
    modulus=prod(SMALL[:j])
    for i in range(1,(min(b,budget)+1)//2):
        h=omega[i]
        if not h or h>k:
            continue
        r=2*i+1
        if modulus>1 and gcd(r,modulus)!=1:
            continue
        sign=-1 if h%2 else 1
        val=sign*sum(w[i:n0:r]);minimum=val
        first=i if i>=n0 else i+((n0-i+r-1)//r)*r
        for z in w[first:n1:r]:
            val+=sign*z
            if val<minimum:
                minimum=val
        if minimum<0:
            heap=heaps[h];cost=-minimum
            if len(heap)<caps[h]:
                heappush(heap,cost)
            elif cost>heap[0]:
                heapreplace(heap,cost)
    actual=initial-sum(sum(h) for h in heaps)
    require(actual==expected,('leaf value mismatch',row,actual))


def verify(leaves,grid,low=1006,high=120000000,num=138,den=125,progress=True):
    start=monotonic()
    K,B,logs=read_grid(grid)
    rows=read_rows(leaves,low,high,num,den,B)
    if progress:
        print(f'Certified {K+1} log intervals and full coverage by {len(rows)} leaf rows.',flush=True)
    coeff,omega=odd_weights(high,K,logs)
    if progress:
        print(f'Odd arithmetic sieve built in {monotonic()-start:.1f}s.',flush=True)
    printed=0
    for i,row in enumerate(rows,1):
        verify_row(row,coeff,omega)
        if progress and row[1]>max(1000000,printed*3//2):
            printed=row[1]
            print(f'Checked row {i}/{len(rows)}, cutoff endpoint {printed}.',flush=True)
    result=min(x[-1] for x in rows)
    print(f'PASS {len(rows)} rows from {low} to {high}. Uniform lower bound {result}/{B} > {num}/{den}. Elapsed {monotonic()-start:.1f}s.',flush=True)
    return result,B


if __name__=='__main__':
    default=Path(__file__).resolve().parents[1]/'audits'
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--leaves',default=default/'strict_120m.cert');ap.add_argument('--grid',default=default/'log_grid_4096.txt')
    ap.add_argument('--low',type=int,default=1006);ap.add_argument('--high',type=int,default=120000000)
    ap.add_argument('--num',type=int,default=138);ap.add_argument('--den',type=int,default=125)
    v=ap.parse_args();verify(v.leaves,v.grid,v.low,v.high,v.num,v.den)
