"""Reproduce the H3 upper bound on 2^27 < n <= 10^9.

Default: compile three transparent C++17 programs, verify both AP majorants,
and replay every target by residue-class convolution, sequentially.  --quick
uses only Python and directly reproduces the three reported extreme slacks.
"""

from argparse import ArgumentParser
from bisect import bisect_right
from functools import cache
from fractions import Fraction as F
from math import gcd,isqrt
from pathlib import Path
from shutil import which
from tempfile import TemporaryDirectory
import os
import re
import subprocess


BASE=Path(__file__).resolve().parent
LO=134217730
HI=1000000000
MOD=3489660929
FQ=2**32
EXPECTED={
    2:(144297045,138200624,3899301061320622112,17807014811003781120),
    4:(144297046,138175168,3821681721957808384,17803734830379171840),
    0:(144297045,138384504,4101901525062371952,17830707568595435520),
}


def require(ok,message):
    if not ok:raise ArithmeticError(message)


def ceildiv(a,b):return -(-a//b)


def read_grid():
    K,B,*g=map(int,(BASE/'log_grid_4096.txt').read_text(encoding='ascii').split())
    require((K,B,len(g),g[0])==(4096,2**34,4097,0),'grid header')
    scale=2**101;lo=hi=0
    for i in range(K):
        m=K+i
        v=60*m**5-30*m**4+20*m**3-15*m*m+12*m-10;d=60*m**6
        lo+=scale*v//d;hi+=ceildiv(scale*(7*m*v+60),7*m*d)
        require(g[i]<g[i+1] and g[i+1]*scale<=B*lo<=B*hi<=(g[i+1]+2)*scale,('log cell',i))
    return g


def bounds(v,g):
    e=v.bit_length()-1;t=1<<e;j=4096*(v-t)//t
    return e*g[-1]+g[j],e*(g[-1]+2)+g[j+1]+2


@cache
def primes(n):
    x=bytearray(b'\1')*(n+1);x[:2]=b'\0\0'
    for p in range(2,isqrt(n)+1):
        if x[p]:x[p*p::p]=bytes((n-p*p)//p+1)
    return [p for p in range(2,n+1) if x[p]]


def coarse(n,g):return bounds(n,g)[0]//2**34


def f_upper(n,g):
    dmax=isqrt(n//isqrt(isqrt(n)));ans=0
    for d in range(3,dmax+1,2):
        if gcd(n,d)>1:continue
        tot=d;mu=1;v=d
        for p in primes(isqrt(d)):
            if v%p==0:
                v//=p;tot=tot//p*(p-1);mu=-mu
                if v%p==0:mu=0;break
        if not mu:continue
        if v>1:tot=tot//v*(v-1);mu=-mu
        lo,hi=bounds(d,g)
        ans+=ceildiv(hi,4*tot) if mu<0 else -(lo//(4*tot))
    return ans


def lower_pairs(n,g):
    # Direct segmented simultaneous primality in p=6j+r and n-p. This
    # independently bypasses every transform, twiddle, block carry and CRT.
    r0=n%6;residues={0:(1,5),2:(1,),4:(5,)}[r0]
    top=(n-1)//2;ps=primes(isqrt(n));inv={p:pow(6,-1,p) for p in ps if p>=5}
    threshold={3,top+1}
    for w in range(1,1+coarse(n,g)):
        a,b=1,n
        while a+1<b:
            mid=(a+b)//2
            if coarse(mid,g)>=w:b=mid
            else:a=mid
        for cut in [b,n-b+1]:
            if 3<cut<top+1:threshold.add(cut)
    edges=sorted(threshold)
    pairs=0
    for r in residues:
        first=ceildiv(3-r,6);last=(top-r)//6
        for a in range(first,last+1,1<<19):
            b=min(last+1,a+(1<<19));z=bytearray(b'\1')*(b-a)
            for p,i6 in inv.items():
                i=(-r*i6-a)%p
                if 6*(a+i)+r==p:i+=p
                if i<len(z):z[i::p]=bytes((len(z)-1-i)//p+1)
                j=((n-r)*i6-a)%p
                if j<len(z):z[j::p]=bytes((len(z)-1-j)//p+1)
            for left,right in zip(edges,edges[1:]):
                lo=max(a,ceildiv(left-r,6));hi=min(b,ceildiv(right-r,6))
                if lo<hi:
                    p=6*lo+r
                    pairs+=z.count(1,lo-a,hi-a)*coarse(p,g)*coarse(n-p,g)
    if r0==0:return 2*(pairs%MOD)
    p=n//2
    diagonal=coarse(p,g)**2 if p%6==residues[0] and all(p%q for q in primes(isqrt(p))) else 0
    return (2*pairs+diagonal)%MOD-diagonal


def quick():
    g=read_grid()
    require(all(MOD%d for d in primes(isqrt(MOD))),'transform modulus is composite')
    require(pow(3,(MOD-1)//2,MOD)==MOD-1,'no full 2-power order')
    worst=F(1)
    for residue,(count,n,num,den) in EXPECTED.items():
        require(count==(HI-residue)//6-(LO-1-residue)//6,'residue count')
        gold=lower_pairs(n,g);f=f_upper(n,g)
        require(30*FQ*gold-(30*f-13*FQ)*n==num and 30*FQ*n==den,('extreme slack mismatch',n,gold,f))
        worst=min(worst,F(num,den))
    require(sum(x[0] for x in EXPECTED.values())==(HI-LO)//2+1,'exhaustion')
    require(F(1,2)-worst==F(19844475364186631,69545839181168640)<F(143,500),'final ratio')
    print('Python independently recovered the three extreme slacks by segmented primality and literal coprime sums.',flush=True)


def compiler(given):
    for c in (given,os.environ.get('CXX'),which('g++'),which('clang++'),
              r'C:\Program Files (x86)\Embarcadero\Dev-Cpp\TDM-GCC-64\bin\g++.exe'):
        if c and (Path(c).is_file() or which(c)):return c
    raise RuntimeError('The complete replay needs a C++17 compiler with __int128 support. Use --compiler PATH.')


def run_logged(args,env):
    p=subprocess.Popen(list(map(str,args)),cwd=BASE,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                       text=True,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    text=[]
    for line in p.stdout:
        print(line.rstrip(),flush=True);text.append(line)
    require(p.wait()==0,('process failed',args[0]))
    return ''.join(text)


def complete(cxx):
    scratch=BASE/'scratch-verifier';scratch.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=scratch) as temporary:
        loc=Path(temporary).resolve()
        require(loc.is_relative_to(scratch.resolve()),'temporary path escaped the dedicated directory')
        env=os.environ.copy()
        for key in ['TEMP','TMP','TMPDIR','XDG_CACHE_HOME','XDG_CONFIG_HOME','XDG_DATA_HOME','PIP_CACHE_DIR','MPLCONFIGDIR','PYTHONPYCACHEPREFIX']:
            env[key]=str(loc)
        env['PYTHONDONTWRITEBYTECODE']='1'
        if os.name=='nt':env.update(APPDATA=str(loc),LOCALAPPDATA=str(loc))
        programs={}
        for name in ['ap_envelope','ap_replay','class_tail']:
            dest=loc/(name+('.exe' if os.name=='nt' else ''))
            run_logged([cxx,'-std=c++17','-O3',BASE/(name+'.cpp'),'-o',dest],env);programs[name]=dest
        grid=BASE/'log_grid_4096.txt'
        ans=run_logged([programs['ap_envelope'],LO,HI,4096,grid,105],env)
        require('273661984/4294967296' in ans and '854553142/4294967296' in ans,'primary AP mismatch')
        ans=run_logged([programs['ap_replay'],LO,HI,grid],env)
        require('271295395/4294967296' in ans,'independent AP mismatch')
        for r in (1,5,0):
            residue=2*r%6;ct,n,num,den=EXPECTED[residue]
            ans=run_logged([programs['class_tail'],LO,HI,r,23,grid,loc],env)
            require(f'count {ct}, unresolved 0, minimum slack {num}/{den} at {n}' in ans,'class mismatch')
    print('PASS. Every even integer in 2^27 < n <= 10^9 satisfies T_D(n)/n < 143/500.',flush=True)


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__);ap.add_argument('--quick',action='store_true');ap.add_argument('--compiler')
    options=ap.parse_args();quick()
    if not options.quick:complete(compiler(options.compiler))
