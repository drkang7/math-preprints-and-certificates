"""Rational interval certificates for the Buchstab response of smooth moduli.

The approximating polynomials are checked by substituting their integer
coefficients back into the integral delay equation. No third-party software,
floating point, or precomputed table of Buchstab values is needed.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache
from math import gcd


def ceiling(a,b):
    return -((-a)//b)


def nearest(a,b):
    return (2*a+b)//(2*b)


class Buchstab:
    def __init__(self,maximum=22,subdivisions=32,degree=64,bits=300):
        self.sub=subdivisions
        self.degree=degree
        self.grid=1<<bits
        self.coe={}
        self.err={}
        for j in range(self.sub,maximum*self.sub+1):
            self._append(j)

    def _append(self,j):
        n=self.degree
        if j<2*self.sub:
            values=[nearest(self.sub*self.grid,j)]
            for _ in range(n):
                values.append(nearest(-values[-1],j))
            # (j+z)p(z)=sub on the initial strip.
            rem=abs(j*values[0]-self.sub*self.grid)+abs(values[-1])
            rem+=sum(abs(j*values[i]+values[i-1]) for i in range(1,n+1))
            error=ceiling(rem,j)
        else:
            delayed=self.coe[j-self.sub]
            values=[sum(self.coe[j-1])]
            for i in range(1,n+1):
                values.append(nearest(delayed[i-1]-i*values[-1],i*j))
            # (j+z)p(z)=j*p_previous(1)+int_0^z p_delayed(t)dt.
            # Each outward-rounded coefficient bounds a residual on 0<=z<=1.
            rem=abs(j*values[0]-j*sum(self.coe[j-1]))
            for i in range(1,n+1):
                rem+=ceiling(abs(i*(j*values[i]+values[i-1])-delayed[i-1]),i)
            rem+=ceiling(abs((n+1)*values[n]-delayed[n]),n+1)
            error=self.err[j-1]+ceiling(self.err[j-self.sub]+rem,j)
        self.coe[j]=values
        self.err[j]=error

    def _position(self,x):
        y=self.sub*x
        j=y.numerator//y.denominator
        return j,y-j

    def value(self,x):
        x=F(x)
        if x<1:
            return F(0),F(0)
        j,z=self._position(x)
        acc=F(0)
        for v in reversed(self.coe[j]):
            acc=acc*z+v
        return (acc-self.err[j])/self.grid,(acc+self.err[j])/self.grid

    def integral(self,left,right):
        if right<left:
            lo,hi=self.integral(right,left)
            return -hi,-lo
        left=max(F(left),F(1)); right=F(right)
        if right<=left:
            return F(0),F(0)
        val=error=F(0)
        while left<right:
            j,z=self._position(left)
            endpoint=min(F(j+1,self.sub),right)
            w=endpoint*self.sub-j
            prev_next=z
            end_next=w
            for i,coef in enumerate(self.coe[j],1):
                val+=F(coef,i)*(end_next-prev_next)/self.sub
                end_next*=w
                prev_next*=z
            error+=(endpoint-left)*self.err[j]
            left=endpoint
        return (val-error)/self.grid,(val+error)/self.grid

    def response(self,u,v):
        lo1,hi1=self.integral(u,v)
        lo2,hi2=self.integral(u-1,v-1)
        return lo1-hi2,hi1-lo2

    def derivative(self,x):
        lo,hi=self.value(x)
        l,h=self.value(x-1)
        return lo-h,hi-l

    def curvature(self,j):
        # Enclose u(u-1) H''(u) on the whole j-th interval. Since
        # H'=omega(u)-omega(u-1), this is u H'(u-1) -(u-1) H'(u).
        h=self.sub
        q=[a-b for a,b in zip(self.coe[j],self.coe[j-h])]
        r=[a-b for a,b in zip(self.coe[j-h],self.coe[j-2*h])]
        p=[0]*(self.degree+2)
        for l in range(self.degree+1):
            p[l]+=j*r[l]-(j-h)*q[l]
            p[l+1]+=r[l]-q[l]
        err=(j+1)*(self.err[j-h]+self.err[j-2*h])+(j-h+1)*(self.err[j]+self.err[j-h])
        lower=p[0]+sum(min(0,a) for a in p[1:])-err
        upper=p[0]+sum(max(0,a) for a in p[1:])+err
        return F(lower,self.grid*h),F(upper,self.grid*h)


def show(interval,places=42):
    scale=10**places
    lo,hi=interval
    bounds=[lo.numerator*scale//lo.denominator,ceiling(hi.numerator*scale,hi.denominator)]
    def written(n):
        return f'{"-" if n<0 else ""}{abs(n)//scale}.{abs(n)%scale:0{places}d}'
    return '['+written(bounds[0])+', '+written(bounds[1])+']'


def sgn(interval):
    if interval[0]>0:
        return 1
    if interval[1]<0:
        return -1
    return 0


def find_crossings(engine,lo,hi):
    grid=engine.sub
    result=[]
    for j in range(lo*grid,hi*grid):
        x=F(j,grid)
        a=sgn(engine.derivative(x))
        b=sgn(engine.derivative(x+F(1,grid)))
        if a*b<0:
            result.append((x,x+F(1,grid),a,b))
    return result


def smoke(engine):
    # Exact check of every initial cell at both endpoints and its midpoint.
    for j in range(engine.sub,2*engine.sub):
        for z in (F(0),F(1,2),F(1)):
            x=(j+z)/engine.sub
            lo,hi=engine.value(x)
            assert lo<=1/x<=hi
    # Consistency with the exact integral identity (u omega(u))'=omega(u-1).
    for i in range(1,61):
        a=2+F(i,4)
        b=a+F(1,6)
        la,ha=engine.value(a); lb,hb=engine.value(b)
        lo,hi=engine.integral(a-1,b-1)
        assert b*lb-a*ha<=hi and b*hb-a*la>=lo


@cache
def factor(n):
    out=[]
    p=2
    while p*p<=n:
        if n%p==0:
            count=0
            while n%p==0:
                count+=1; n//=p
            out.append((p,count))
        p+=1
    if n>1:
        out.append((n,1))
    return out


def check_arithmetic():
    # Check the restricted convolution at every integer, including nonsquarefree inputs.
    checks=0
    for n in range(2,35,2):
        for y in (3,7,13):
            for d in range(1,101):
                fac=factor(d)
                if any(p>y for p,e in fac):
                    continue
                expected=0
                if gcd(n,d)==1 and all(e==1 for _,e in fac):
                    phi=sum(gcd(z,d)==1 for z in range(1,d+1))
                    expected=F((-1)**len(fac),phi)
                value=F(0)
                for r in range(1,d+1):
                    if d%r:
                        continue
                    base=factor(d//r)
                    if any(ex>1 for _,ex in base):
                        continue
                    term=F((-1)**len(base),d//r)
                    for p,ex in factor(r):
                        term*=F(1,p**ex) if n%p==0 else F(-1,p**ex*(p-1))
                    value+=term
                assert value==expected,(n,y,d)
                checks+=1
    return checks


WINS=(
    (F(517,32),F(259,16),26,'3.04306022414514','3.04306022414515'),
    (F(519,32),F(65,4),26,'-2.90056445886156','-2.90056445886155'),
    (F(259,16),F(1037,64),27,'1.91698703688137','1.91698703688138'),
    (F(259,16),F(519,32),27,'-3.53099502067475','-3.53099502067474'),
)


def check_windows(engine):
    delta=F(31,1000)
    varpi=F(23,10000)
    assert 600*varpi+180*delta==F(174,25)<7
    for u,v,scale,lb,ub in WINS:
        assert F(1,2)<delta*u<delta*v<F(1,2)+2*varpi<F(21,40)
        lower,upper=engine.response(u,v)
        assert F(lb)<=lower*10**scale<=upper*10**scale<=F(ub)
        print(f'U={u}, V={v}, b={u*delta}, c={v*delta}, 10^{scale} times R in',
              show((lower*10**scale,upper*10**scale),14))
    assert sgn(engine.derivative(F(259,16)))>0
    assert sgn(engine.derivative(F(519,32)))<0
    if engine.sub%32==0:
        start=517*engine.sub//32
        stop=520*engine.sub//32
        for j in range(start,stop):
            assert engine.curvature(j)[1]<0
        print('PASS strict concavity throughout [517/32,65/4] and a unique interior maximum.')


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--scan',action='store_true')
    args=p.parse_args()
    e=Buchstab()
    smoke(e)
    print('PASS initial-cell values and 60 integrated delay equations.')
    print('PASS exact restricted convolution identities:',check_arithmetic())
    assert F(max(e.err.values()),e.grid)<F(8,10**87)
    check_windows(e)
    print('Repeated with a separate grid and precision:')
    check_windows(Buchstab(maximum=18,subdivisions=16,degree=78,bits=265))
    if args.scan:
        for a,b,sa,sb in find_crossings(e,14,20):
            print('derivative crossing',a,b,sa,sb)
