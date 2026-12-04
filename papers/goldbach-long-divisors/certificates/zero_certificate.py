"""Outward dyadic arithmetic for a single simple critical zero of zeta."""

from fractions import Fraction as F
from functools import cache
from math import factorial,isqrt,prod


U=1<<100


class I:
    def __init__(self,lo,hi):self.lo,self.hi=lo,hi
    def __add__(self,x):
        x=iv(x);return I(self.lo+x.lo,self.hi+x.hi)
    __radd__=__add__
    def __neg__(self):return I(-self.hi,-self.lo)
    def __sub__(self,x):return self+(-iv(x))
    def __rsub__(self,x):return iv(x)+(-self)
    def __mul__(self,x):
        x=iv(x);vals=[a*b for a in (self.lo,self.hi) for b in (x.lo,x.hi)]
        return I(min(vals)//U,-(-max(vals)//U))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=iv(x);assert x.lo*x.hi>0
        pairs=[(a*U,b) for a in (self.lo,self.hi) for b in (x.lo,x.hi)]
        return I(min(a//b for a,b in pairs),max(-(-a//b) for a,b in pairs))
    def __rtruediv__(self,x):return iv(x)/self
    def square(self):
        best=0 if self.lo<=0<=self.hi else min(self.lo*self.lo,self.hi*self.hi)
        return I(best//U,-(-max(self.lo*self.lo,self.hi*self.hi)//U))
    def inflate(self,err):
        d=iv(err).hi;return I(self.lo-d,self.hi+d)


def iv(x):
    if isinstance(x,I):return x
    x=F(x);return I(U*x.numerator//x.denominator,-(-U*x.numerator//x.denominator))


def root(n):
    a=isqrt(n*U*U);return I(a,a+1)


class C:
    def __init__(self,re=0,im=0):self.re,self.im=iv(re),iv(im)
    def __add__(self,z):
        z=co(z);return C(self.re+z.re,self.im+z.im)
    __radd__=__add__
    def __neg__(self):return C(-self.re,-self.im)
    def __sub__(self,z):return self+(-co(z))
    def __rsub__(self,z):return co(z)+(-self)
    def __mul__(self,z):
        z=co(z);return C(self.re*z.re-self.im*z.im,self.re*z.im+self.im*z.re)
    __rmul__=__mul__
    def __truediv__(self,z):
        z=co(z);w=self*C(z.re,-z.im);d=z.mod2();return C(w.re/d,w.im/d)
    def __rtruediv__(self,z):return co(z)/self
    def mod2(self):return self.re.square()+self.im.square()
    def inflate(self,v):return C(self.re.inflate(v),self.im.inflate(v))


def co(z):return z if isinstance(z,C) else C(z)


def atan_recip(q):
    partial=sum((F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(28)),F())
    return iv(partial).inflate(F(1,57*q**57))


PI=16*atan_recip(5)-4*atan_recip(239)


def atanh_log(a,b):
    z=iv(F(a,b));x=z;z2=z*z;value=iv(0)
    for k in range(37):
        value+=2*x/(2*k+1);x*=z2
    return value.inflate(F(9,4*3**75))


L2=atanh_log(1,3)


@cache
def log_i(n):
    k=n.bit_length()-1;v=1<<k
    return k*L2+atanh_log(n-v,n+v)


def trig(angle):
    turn=PI*2
    k=(angle.lo+angle.hi+(turn.lo+turn.hi)//2)//(turn.lo+turn.hi)
    x=angle-k*turn
    assert max(abs(x.lo),abs(x.hi))<4*U
    sq=-x.square();cos=cs=iv(1);sin=ss=x
    for k in range(1,27):
        cs=cs*sq/((2*k-1)*(2*k));cos+=cs
        ss=ss*sq/((2*k)*(2*k+1));sin+=ss
    return cos.inflate(F(4**53,factorial(53))),sin.inflate(F(4**54,factorial(54)))


T=F(141347251417,10**10)
RAD=F(1,10**6)
M2=300


def zeta(t):
    n=64;z=C(F(1,2),t);total=C()
    for d in range(1,n+1):
        c,s=trig(t*log_i(d));x=C(c,-s)/root(d)
        if d<n:total+=x
    correction=n/(z-1)+F(1,2)
    rising=C(1)
    bs=(F(1,6),F(-1,30),F(1,42),F(-1,30),F(5,66),F(-691,2730))
    for j in range(1,12):
        rising*=z+(j-1)
        if j%2:
            k=(j+1)//2
            correction+=rising*bs[k-1]/(factorial(2*k)*n**j)
    # Euler--Maclaurin: |B_12({x})|/12! <= 2 zeta(12)/(2 pi)^12 < 4/6^12.
    remainder=F(4*27**12*8*2,6**12*64**12*23)
    return (total+x*correction).inflate(remainder)


def zero_check():
    h=F(1,10**6)
    z=zeta(T);left=zeta(T-h);right=zeta(T+h)
    derivative=((right-left)/C(0,2*h)).inflate(M2*h/2)
    assert z.mod2().hi<U/F(10**16)
    assert derivative.mod2().lo>U*F(3,4)**2
    assert derivative.mod2().hi<U*F(799,1000)**2
    assert F(1,10**8)+M2*RAD**2/2<F(3,4)*RAD
    assert F(799,1000)+M2*RAD<F(4,5)
    assert F(1,4)+(T+RAD)**2<F(283,20)**2
    print('Rouche: |zeta(center)| < 10^-8, 3/4 < |zeta\'(center)| < 799/1000, radius 10^-6.')
    print('Unique simple critical-line zero in the disk; |rho-1| < 283/20 and |zeta\'(rho)| < 4/5.')

