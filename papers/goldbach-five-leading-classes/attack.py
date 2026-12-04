"""Adversarial computations independent of verify.py and its sieve/ratio formula."""
from cmath import exp
from fractions import Fraction
from math import gcd, isqrt, log
from pathlib import Path
import json
import sys


def prime(n):
    return n >= 2 and all(n % p for p in range(2,isqrt(n)+1))


def higher_moduli(qmax=2048):
    stop = 2*qmax+8
    prime_table = {n for n in range(3,stop+1,2) if prime(n)}
    smallest = {n: next((p for p in range(3,n//2+1,2) if p in prime_table and n-p in prime_table and p != n-p),None)
                for n in range(8,stop+1,2)}
    assert all(smallest.values())
    top=[]; seen=0
    for q in range(3,qmax+1):
        units=[a for a in range(q) if gcd(a,q)==1]
        # The local count is done by scanning the unit group. Translating from
        # a representative of a gcd class is multiplication by a unit modulo q.
        counts={}
        for b in range(q):
            if q%2==0 and b%2: continue
            g=gcd(b,q)
            if g not in counts:
                counts[g]=sum(gcd(g-a,q)==1 for a in units)
            n=8+(b-8)%q
            if n%2==1: n+=q
            assert n in smallest
            numerator=Fraction(n*counts[g],len(units)**2)
            top.append((float(numerator)/log(q)**2,q,b,n))
            seen+=1
        top=sorted(top,reverse=True)[:10]
    assert [(q,b) for _,q,b,_ in top[:5]]==[(3,0),(4,2),(4,0),(3,1),(6,0)]
    return {'qmax':qmax,'admissible_classes':seen,'ranking':top}


def spectral():
    F=Fraction
    d=F(17,32); h=d+1; z=F(7,3)
    A=2*d*d/(2*d+1)**2; B=A*(2*d+1)-(2*d-1)
    for t in [F(a,b) for a in range(-40,41) for b in range(1,18)]:
        re=(d*h+t*t)/(h*h+t*t); im=t/(h*h+t*t)
        left=((re**2-im**2-F(1,2))**2+(2*re*im)**2)/(d*d+t*t)
        right=(F(1,4)-A)/(d*d+t*t)+A/(h*h+t*t)+B/(h*h+t*t)**2
        assert left==right
    # Phases include nonconjugate configurations, as required for complex characters.
    max_tightness=0
    for pack in range(1,38):
        ts=[(i*i-3*pack)/(i+2) for i in range(pack%8+2)]
        for phase in (.001,.02,.2,1.5,7.3):
            first=sum(exp(1j*phase*t)/(float(d)+1j*t)**2 for t in ts)
            second=sum(exp(1j*phase*t)/(float(h)+1j*t)**2 for t in ts)
            direct=abs(first)**2/float(z)+float(z)*abs(second-first/2)**2
            Hd=sum(1/(float(d)**2+t*t)for t in ts)
            Hh=sum(1/(float(h)**2+t*t)for t in ts)
            Jh=sum(1/(float(h)**2+t*t)**2 for t in ts)
            bound=Hd*((1/float(z)+float(z)*(0.25-float(A)))*Hd+float(z*A)*Hh+float(z*B)*Jh)
            assert direct <= bound*(1+1e-14)
            max_tightness=max(max_tightness,direct/bound)
    return {'rational_ordinates':81*17,'arbitrary_phase_vectors':37*5,'largest_ratio':max_tightness}


def poisson():
    from mpmath import mp
    mp.dps=24
    d=mp.mpf(17)/32; h=d+1
    zeros=[mp.im(mp.zetazero(k)) for k in range(1,73)]
    def log_der(s): return mp.diff(mp.zeta,s)/mp.zeta(s)
    def S(b):
        sig=b+mp.mpf('.5')
        return -mp.log(mp.pi)/2+mp.digamma(sig/2)/2+log_der(sig)+1/sig+1/(sig-1)
    exact_H=S(h)/h
    exact_J=(exact_H-mp.diff(S,h))/(2*h**2)
    trunc_J=2*sum(1/(h*h+t*t)**2 for t in zeros)
    trunc_H=2*sum(1/(h*h+t*t) for t in zeros)
    incorrect_J=(exact_H+mp.diff(S,h))/(2*h**2)
    assert 0 < exact_H-trunc_H < mp.mpf('.01')
    assert 0 < exact_J-trunc_J < mp.mpf('1e-6') and abs(incorrect_J-trunc_J)>1000*(exact_J-trunc_J)
    return {'positive_zeta_zeros':len(zeros),'H_error':float(exact_H-trunc_H),
            'J_error':float(exact_J-trunc_J),'J_wrong_derivative_sign':float(abs(incorrect_J-trunc_J))}


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    print(json.dumps({'spectral':spectral(),'poisson':poisson(),'finite':higher_moduli()},indent=2))
