"""Exact certificate for the second uniform extremum. Standard library only."""
from fractions import Fraction as F
from math import isqrt,prod
import json
import effective_bound as verify_global


def primes(n):
    ok=[True]*(n+1)
    ok[:2]=[False,False]
    for p in range(2,isqrt(n)+1):
        if ok[p]:
            for k in range(p*p,n+1,p):ok[k]=False
    return [p for p in range(2,n+1)if ok[p]]


def finite():
    ps=primes(520); odd=ps[1:]
    outcomes=sorted({p+t for i,p in enumerate(odd) for t in odd[i+1:] if p+t<=520})
    assert all(n in outcomes for n in range(8,521,2))
    count=0;maxv=F(0);best=None
    for q in range(5,256):
        k=q.bit_length()-1
        lower=F(2*k,3)+F(2*(q-2**k),q+2**k)
        prime_div=[p for p in ps if q%p==0]
        for b in range(q):
            if q%2==0 and b%2:continue
            n=next(n for n in outcomes if (n-b)%q==0)
            r=prod((F(p*(p-2+int(b%p==0)),(p-1)**2)for p in prime_div),start=F(1))
            f=F(n,q)*r/lower**2
            assert f<F(7,3)
            if f>maxv:maxv,best=f,(q,b,n)
            count+=1
    assert count == 24505 and maxv == F(675,338) and best == (6,0,12)
    assert [next(n for n in outcomes if n%4==b) for b in (0,2)]==[8,10]
    return count,str(maxv),best


def numeric():
    d=F(3,4); cutoff=F(7,6); mean=F(16,25)
    assert F(7,3)**4<2**5
    assert F(4,5)+4<5
    assert F(9,8)-1==F(1,8)
    assert -F(1,2)+F(1,8)*2<=-F(1,4)
    assert -F(1,2)-F(1,8)+F(7,40)<-F(2,5)
    assert sum((F(128),32*F(7,10),4*F(7,10)**2))<153
    assert F(1,4)*(70+70)+153<200
    assert (F(1,2)+(F(17,4)-F(2,5))/36)/d+F(1,1000)<F(5,6)
    def v(y):return ((F(1,2)-F(2,5)*y)**2+(F(17,4)*y)**2)/d**2
    assert max(v(F(0)),v(F(1,36)))<F(337,500)**2
    assert F(337,500)+F(1,1000)==F(27,40)
    assert (10**16)**9>10**(14*10)
    assert (10**16)**9>10**(7*20)
    assert (10**16)**2>2500000**5
    assert 170*F(37,2500000)+F(100,10**14)<F(1,200)
    assert F(16,15)**2<cutoff and F(10,7)**2>2
    assert F(5,6)*F(27,10000)*F(10,7)/(mean*F(16,15))<F(1,200)
    e=F(99,200); t=F(199,200)
    raw=1-2*t+t*t/(1-e)
    assert raw>F(24,25)
    assert F(24,25)*cutoff*mean**2>F(27,40)**2
    pp=primes(43)
    assert prod(pp)>10**16
    assert prod(F(p,p-1)for p in pp if p<43)<8
    assert prod(p for p in pp if p<=19)>10**6
    assert prod(F(p,p-1)for p in pp if p<19)<6
    assert prod(p for p in pp if p<=13)>10**4
    assert prod(F(p,p-1)for p in pp if p<13)<5
    assert 43*(10**16+2)<4*10**18
    assert 5*13*F(258,256)/F(16,3)**2<F(7,3)
    assert 6*19*F(10002,10000)/9**2<F(7,3)
    assert 8*43*F(1000002,1000000)/F(27,2)**2<F(7,3)
    assert F(7,3)*F(7,5)**2<5
    return str(raw)

if __name__=='__main__':
    if not __debug__: raise SystemExit('Run without -O to enable the certificate checks')
    global_finite=verify_global.finite_check()
    global_variance=verify_global.constants()
    count,ratio,best=finite()
    print(json.dumps({'status':'passed','first_certificate':[global_finite,global_variance],'bounds_computed_with':'exact rational arithmetic','classes_q5_to255':count,
      'largest_rational_finite_upper':ratio,'finite_witness':best,'large_q_variance_lower':numeric(),
      'q4_minima':[8,10],'all_q_ge5_constant':'7/3','sharp_constant_q_ge4':'5/log(4)^2'},indent=2))
