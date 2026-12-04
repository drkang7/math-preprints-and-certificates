"""Enclose and order the literal long-divisor tails at every surviving input."""

from argparse import ArgumentParser
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from math import gcd,isqrt
from pathlib import Path


BASE=Path(__file__).resolve().parent
U=1<<80
DEC=10**15


def up(a,b):return -(-a//b)


def atanh_log(a,b):
    l=U*a//b;h=up(U*a,b)
    l2=l*l//U;h2=up(h*h,U)
    lp=l;hp=h;lo=hi=0
    for k in range(30):
        lo+=2*lp//(2*k+1);hi+=up(2*hp,2*k+1)
        lp=lp*l2//U;hp=up(hp*h2,U)
    return lo,hi+up(9*U,4*3**61)


TWO=atanh_log(1,3)


def log_prime(p):
    e=p.bit_length()-1;b=1<<e;l,h=atanh_log(p-b,p+b)
    return l+e*TWO[0],h+e*TWO[1]


def table(N):
    smallest=[0]*(N+1)
    for p in range(3,isqrt(N)+1,2):
        if not smallest[p]:
            for m in range(p*p,N+1,2*p):
                if not smallest[m]:smallest[m]=p
    loglo=[0]*(N+1);loghi=loglo.copy();mu=bytearray(N+1);mu[1]=1
    primes=[]
    for n in range(3,N+1,2):
        p=smallest[n]
        if not p:
            primes.append(n);mu[n]=2;loglo[n],loghi[n]=log_prime(n)
        else:
            q=n//p;loglo[n]=loglo[p]+loglo[q];loghi[n]=loghi[p]+loghi[q]
            if q%p and mu[q]:mu[n]=3-mu[q]
    return primes,mu,loglo,loghi


def run(path,output,require_complete=False):
    lines=Path(path).read_text(encoding='utf-8-sig').splitlines()
    rows=[int(x.split()[1]) for x in lines if x.startswith('contender ')]
    if require_complete:
        expected='checked 67083864 even n in [50002,134217728]'
        if not any(x.startswith(expected) for x in lines):raise ArithmeticError('incomplete lower-range census')
    if not rows or len(rows)!=len(set(rows)):raise ArithmeticError('candidate set invalid')
    by=defaultdict(list)
    for n in rows:by[isqrt(n//isqrt(isqrt(n)))].append(n)
    prime,mu,ll,hh=table(max(rows));out=[]
    for D,ns in sorted(by.items()):
        mx=max(ns);lower=[0]*(mx//2+1);upper=lower.copy()
        for d in range(D+1+(D%2==1),mx+1,2):
            if not mu[d]:continue
            lo,hi=(ll[d],hh[d]) if mu[d]==1 else (-hh[d],-ll[d])
            for i in range(d//2,len(lower),d):lower[i]+=lo;upper[i]+=hi
        for n in ns:
            lo=hi=0
            for p in prime:
                if p>n-2:break
                if n%p==0:continue
                i=(n-p)//2;a,b=lower[i],upper[i]
                lo+=a*(ll[p] if a>=0 else hh[p]);hi+=b*(hh[p] if b>=0 else ll[p])
            den=n*U*U;out.append((n,D,lo*DEC//den,up(hi*DEC,den)))
    out.sort(key=lambda z:-z[2]);cut=2*DEC//5
    if any(l<=cut<=u for n,D,l,u in out):raise ArithmeticError('ambiguous 2/5 membership')
    high=[z for z in out if z[2]>cut]
    if any(a[2]<=b[3] for a,b in zip(high,high[1:])):raise ArithmeticError('unresolved high order')
    text='rank n cutoff scaled_lower scaled_upper\n'
    text+='\n'.join(f'{i} {n} {D} {lo} {hi}' for i,(n,D,lo,hi) in enumerate(out,1))+'\n'
    Path(output).write_text(text,encoding='ascii')
    print('literal contender count',len(out),'strictly above 2/5',len(high),'scale',DEC)
    print('top ten',high[:10]);print('last above threshold',high[-1]);print('smallest separation of high ranks',min(a[2]-b[3] for a,b in zip(high,high[1:])))
    return high


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__);ap.add_argument('census');ap.add_argument('output');ap.add_argument('--complete',action='store_true')
    args=ap.parse_args();run(args.census,args.output,args.complete)
