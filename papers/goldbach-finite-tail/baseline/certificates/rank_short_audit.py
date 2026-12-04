"""Independent rank audit by the short-divisor complement and prime powers."""

from argparse import ArgumentParser
from collections import defaultdict
from math import isqrt
from pathlib import Path


Q=1<<110
S=10**15


def up(a,b):return -(-a//b)


def log_table(B):
    a=[0]*(B+1);b=[0]*(B+1)
    # log 2 from sum 1/(k 2^k), independent of atanh and radix reduction.
    for k in range(1,130):
        d=k*(1<<k);a[2]+=Q//d;b[2]+=up(Q,d)
    b[2]+=1
    for n in range(3,B+1):
        m=n-1;lo=hi=0;den=1;k=0
        while True:
            k+=1;den*=m;div=k*den
            if k&1:lo+=Q//div;hi+=up(Q,div)
            else:
                lo-=up(Q,div);hi-=Q//div
                if (k+1)*den*m>=Q:
                    hi+=1;break
        a[n]=a[n-1]+lo;b[n]=b[n-1]+hi
    return a,b


def verify(census,order):
    targets=[int(s.split()[1]) for s in Path(census).read_text(encoding='utf-8-sig').splitlines() if s.startswith('contender ')]
    expected={int(z[1]):(int(z[3]),int(z[4])) for s in Path(order).read_text(encoding='ascii').splitlines()[1:] if (z:=s.split())}
    if set(targets)!=set(expected):raise ArithmeticError('candidate set differs')
    N=max(targets);ll,hh=log_table(N);ok=bytearray(b'\1')*(N+1);ok[:2]=b'\0\0'
    for p in range(2,isqrt(N)+1):
        if ok[p]:ok[p*p::p]=bytes((N-p*p)//p+1)
    ps=[p for p in range(3,N+1,2) if ok[p]];base=[0]*(N+1)
    for p in ps:
        v=p
        while v<=N:base[v]=p;v*=p
    groups=defaultdict(list)
    for n in targets:groups[isqrt(n//isqrt(isqrt(n)))].append(n)
    for dmax,ns in groups.items():
        lim=max(ns);shortl=[0]*(lim//2+1);shorth=shortl.copy()
        for d in range(3,dmax+1,2):
            v=d;mu=1
            for p in range(3,isqrt(d)+1,2):
                if v%p==0:
                    mu=-mu;v//=p
                    if v%p==0:mu=0;break
            if not mu:continue
            if v>1:mu=-mu
            l,h=(ll[d],hh[d]) if mu==-1 else (-hh[d],-ll[d])
            for i in range(d//2,len(shortl),d):shortl[i]+=l;shorth[i]+=h
        for n in ns:
            L=H=0
            for p in ps:
                if p>n-2:break
                if n%p==0:continue
                m=n-p;i=m//2;q=base[m]
                lo=shortl[i]-hh[q];hi=shorth[i]-ll[q]
                L+=lo*(ll[p] if lo>=0 else hh[p]);H+=hi*(hh[p] if hi>=0 else ll[p])
            pair=L*S//(n*Q*Q),up(H*S,n*Q*Q)
            if pair!=expected[n]:raise ArithmeticError((n,pair,expected[n]))
    print(f'All {len(targets)} rank intervals reproduced digit-for-digit with adjacent logarithms, the complementary small-divisor sum, and literal prime powers.')


if __name__=='__main__':
    p=ArgumentParser(description=__doc__);p.add_argument('census');p.add_argument('order');a=p.parse_args();verify(a.census,a.order)
