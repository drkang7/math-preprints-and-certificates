"""Exact certificate for the five leading classes in the GRH bound."""
from fractions import Fraction as F
from math import isqrt, prod
from pathlib import Path
import json


def primes_up_to(n):
    table = bytearray([1]) * (n + 1)
    table[:2] = bytes(2)
    for p in range(2, isqrt(n) + 1):
        if table[p]:
            positions = range(p*p, n+1, p)
            table[p*p:n+1:p] = bytes(len(positions))
    return [n for n, bit in enumerate(table) if bit]


def log_interval(value, terms=30):
    t = F(value-1, value+1)
    lower = 2 * sum(t**(2*j+1)/(2*j+1) for j in range(terms))
    upper = lower + 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
    return lower, upper


def finite():
    primes = primes_up_to(2056)
    odd = primes[1:]
    represented = {p+r for i,p in enumerate(odd) for r in odd[i+1:] if p+r <= 2056}
    assert represented == set(range(8,2057,2))
    maximum, witness, count = F(0), None, 0
    small = {}
    for q in range(3, 1024):
        factors = [p for p in primes if p <= q and q%p == 0]
        k = q.bit_length()-1
        log_lower = F(2*k,3) + F(2*(q-2**k),q+2**k)
        minima = {}
        for n in sorted(represented):
            minima.setdefault(n%q, n)
        for b,n in minima.items():
            assert (q%2 == 1 or b%2 == 0) and n%q == b
            ratio = prod((F(p*(p-2+int(b%p == 0)),(p-1)**2) for p in factors), start=F(1))
            numerator = F(n,q) * ratio
            if q <= 6:
                small[q,b] = numerator
            if q >= 7:
                value = numerator / log_lower**2
                assert value < F(37,20)
                count += 1
                if value > maximum:
                    maximum = value
                    witness = (q,b,n)
        assert len(minima) == (q if q%2 else q//2)
    assert count == 392945 and maximum == F(289,324) and witness == (9,6,24)
    order = [(3,0),(4,2),(4,0),(3,1),(6,0)]
    bounds = {key: (small[key]/log_interval(key[0])[1]**2,
                    small[key]/log_interval(key[0])[0]**2) for key in small}
    assert [small[pair] for pair in order] == [6,5,4,F(5,2),6]
    for higher, lower in zip(order, order[1:]):
        assert bounds[higher][0] > bounds[lower][1]
    assert all(hi < F(37,20) for key,(lo,hi) in bounds.items() if key not in order)
    assert bounds[order[-1]][0] > F(37,20)
    return {'small_q_ge_7_checked_classes':count,'worst_rational_upper':str(maximum),
            'worst_surrogate_witness':witness,'global_order':order}


def arithmetic():
    c = F(1,32); d = F(1,2)+c; e = d+1
    u = F(7,3); cutoff = F(37,20); q0 = 2**56
    v = 1/(1+c)**2; w = 1/(2+c)**2; mass = v*v-2*v*w
    log2,log10 = log_interval(2),log_interval(10)
    assert 38 < 56*log2[0] < 56*log2[1] < 39
    assert log_interval(38,120)[1] < F(37,10)
    assert 2*log2[1]+2*F(37,10) < F(38,4)
    assert 2*(1+38) < cutoff * 38**2
    assert 2*(1+39) < 2**28
    assert F(2,1)/F(8,3)**2+2 < F(23,10)
    assert F(8,3)**2 > F(20,3) # e>8/3, so 2/e^2<0.3
    assert F(23,10) < F(31,20)**2
    assert F(33*(39+1)+1026,2**28) < F(1,1000)
    assert F(31,20)+F(1,1000)<F(8,5)
    assert 2*33*(F(39,2)+33)/2**28+F(33**2,2**28) < F(1,1000)
    assert F(8,5)**2+F(1,1000)<3
    assert (F(38,2)-F(1,2))**2+3 < F(38,2)**2
    assert F(1,2) + F(3,4)*log2[1] < F(5,4)*F(17,20)
    assert F(17,20)-F(1,4) <= F(3,5)
    assert F(3,2)/e+F(23,10)+F(5,4)<(F(38,2)+F(3,5))/e+F(23,10)
    A = 2*d*d/(2*d+1)**2
    B = A*(2*d+1)-(2*d-1)
    assert 0 < A < F(1,4) and B > 0
    alpha = 1/u + u*(F(1,4)-A)
    beta = u*(A+B/(2*e*e))
    gamma = u*B*F(23,10)/(2*e*e)
    zero_bound = alpha/(2*d)**2 + beta*(F(1,2)+F(3,5*38))/(2*d*e)+gamma/(38*2*d)
    assert zero_bound < F(7,8)**2
    assert (v-w)*(F(1,2)+F(33,38))/d + v*(F(1,2)+F(3,5*38))/e + F(2,50000) < F(11,5)
    assert 12**2*(1/u+u/4) < 13**2 and 12*max(v-w,w)<9
    assert 2**(56) > (8*56)**6
    assert 13**2*15*300**2 < 2**28
    assert (26*39+F(82900,38)+138)/2**28 < F(1,50000)
    assert (F(11,10)+F(8,5))/50000 < F(1,10000)
    assert 1/u+u/4 < F(11,10)**2 and u < F(8,5)**2
    linear = 4*(F(11,5)*F(27,2**14)+F(90*(38+1),38*2**28))
    assert linear < F(3,200)
    assert F(900,q0) < F(1,10000)
    total_error = (F(7,8)+F(1,300)+F(1,10000))**2+F(3,200)+F(1,10000)
    assert total_error < cutoff*mass
    gap = cutoff*mass-total_error
    assert gap > F(1,180)
    assert F(3,5)**8 * 2**7 > 1
    assert F(8,5)*(F(7,8)+F(1,300)+F(1,10000))+F(7,5) < 3
    assert cutoff < F(7,5)**2
    unbalanced = 2*3*F(24,5)*(F(1,2**14)/(2*d)+F(1,50000)+F(1,2**27))
    assert gap-unbalanced > F(1,300)
    assert cutoff*38**2 / (2*(1+38)) > 34
    assert F(34,35*135000) > F(1,140000)
    # The beta-prime partial fractions are checked as polynomial identities.
    for s in (F(0),F(1),F(2),F(3)):
        R2 = F(1,4)-((2*d-1)*s+d*d*(2*d+1))/(e*e+s)**2
        expected = (F(1,4)-A)/(d*d+s)+A/(e*e+s)+B/(e*e+s)**2
        assert R2/(d*d+s) == expected
    ps=primes_up_to(47)
    for start,end,pmax,rmax,lnmin in [(1024,10**4,13,5,F(20,3)),(10**4,10**6,19,6,9),
        (10**6,10**12,37,8,F(27,2)),(10**12,q0,47,8,27)]:
        assert prod(p for p in ps if p<=pmax) > end
        assert prod(F(p,p-1) for p in ps if p<pmax) < rmax
        assert rmax*pmax*F(start+2,start)/lnmin**2 < cutoff
        assert (10*log2[0] if start==1024 else (len(str(start))-1)*log10[0]) > lnmin
    assert 47*(q0+2) < 4*10**18
    return {'spectral_upper':str(zero_bound),'kernel_main_mass':str(mass),'combined_cost':str(total_error),
            'positive_rational_margin':str(cutoff*mass-total_error),'large_modulus_threshold':q0}


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O to enable the exact certificate')
    print(json.dumps({'status':'passed',**finite(),**arithmetic()},indent=2))
