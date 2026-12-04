"""Exact arithmetic checks for the uniform least Goldbach bound. Python 3, standard library."""
from fractions import Fraction as Q
from math import gcd, isqrt, prod
import json


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def primes_upto(n):
    return [i for i in range(2, n + 1) if is_prime(i)]


def log_bounds(n, terms=30):
    u = Q(n-1, n+1)
    lower = 2*sum(u**(2*k+1)/(2*k+1) for k in range(terms))
    upper = lower + 2*u**(2*terms+1)/((2*terms+1)*(1-u*u))
    return lower,upper


def singular_ratio(q,b):
    return prod((Q(p*(p-2+int(b%p == 0)),(p-1)**2)
                 for p in primes_upto(q) if q%p == 0), start=Q(1))


def finite_check():
    primes=primes_upto(132)[1:]
    represented=sorted({p+pp for p in primes for pp in primes if p<pp and p+pp<=132})
    assert all(n in represented for n in range(8,133,2))
    ncases=0
    maximum_rational=Q(0)
    worst_pair=None
    for q in range(4,64):
        k=q.bit_length()-1
        for b in range(q):
            if q%2==0 and b%2:continue
            n=next(n for n in represented if (n-b)%q==0)
            value=Q(n,q)*singular_ratio(q,b)/Q(2*k,3)**2
            assert value<Q(9,2)
            ncases+=1
            if value>maximum_rational:maximum_rational,worst_pair=value,(q,b,n)
    assert [next(n for n in represented if n%3==b) for b in range(3)]==[12,10,8]
    assert [next(n for n in represented if n%4==b) for b in (0,2)]==[8,10]
    assert next(n for n in represented if n%2==0)==8
    return ncases,str(maximum_rational),worst_pair


def constants():
    # Atanh series with explicit geometric remainder; no binary floats.
    log2=log_bounds(2); log3=log_bounds(3); log7=log_bounds(7); log10=log_bounds(10)
    assert Q(2,3)<log2[0]<log2[1]<Q(7,10)
    assert 1<log3[0]<log3[1]<Q(11,10)
    assert log7[1]<Q(39,20)
    assert 32<14*log10[0]<14*log10[1]<33 and 4*log10[0]>9
    assert sum(Q(1,k) for k in range(1,7))-log7[1]>Q(1,2)
    assert 2-Q(1,2)-2*log2[0]<Q(1,4)
    assert (log10[1]*12)/log2[0]<100
    # q/phi(q) and 2^omega(q)*q/phi(q).
    p7=primes_upto(7); p19=primes_upto(19)
    assert prod(Q(p,p-1)for p in p7)==Q(35,8)<5
    assert log_bounds(11)[0]>2
    assert (Q(23,11))**4<23
    assert all((Q(2*p,p-1))**4>p for p in p19)
    assert prod((Q(2*p,p-1))**4/p for p in p19)<27**4
    assert prod(primes_upto(13))>10**4
    assert prod(Q(p,p-1)for p in primes_upto(11))<5
    assert prod(primes_upto(41))>10**14
    assert prod(Q(p,p-1)for p in primes_upto(37))<8
    assert Q(65*33,32*16)<Q(9,2)
    assert Q(328*10002,10000*81)<Q(9,2)
    assert 41*(10**14+2)<4*10**18
    # Explicit formulas and the conductor threshold.
    assert (Q(5,3))**10<2**9
    numerator=Q(7,10)*Q(3,10)+Q(3,5)*(Q(7,9)+Q(100,81))
    assert numerator/Q(5,4)<Q(6,5)
    assert Q(71,100)**2>Q(1,2)
    assert Q(71,100)*(Q(1,2)+Q(33,40*32))+Q(1,10000)<Q(3,8)
    assert (10**14)**9>=(10**12)**10
    assert (10**14)**9 >= (1800000)**20
    assert 5*33*10000 < 1800000
    assert (10**14)**2>375000**5
    assert 33*Q(225,375000)+Q(100,10**12)<Q(1,50)
    assert 3000**4<10**14
    assert Q(10,7)**2>2
    assert Q(27,3000)*Q(3,8)/((Q(4,15)*Q(3,2)))*Q(10,7)<Q(1,80)
    lower=1-2*Q(79,80)+Q(79,80)**2/(1-Q(12,25))
    assert lower>Q(9,10)
    assert Q(9,10)*Q(9,4)*Q(4,15)**2>Q(3,8)**2
    assert Q(9,2)*log3[1]**2<6
    return str(lower)


if __name__=='__main__':
    count,ratio,worst=finite_check()
    print(json.dumps({'result':'passed','finite_admissible_classes_q4_to_63':count,
        'finite_rational_overestimate':ratio,'attaining_finite_overestimate':worst,
        'variance_ratio_lower_bound':constants(),'q3_minima_by_residue':[12,10,8],
        'all_q4_and_up_upper_coefficient':'9/2','sharp_coefficient_q_at_least_3':'6/log(3)^2'},indent=2))
