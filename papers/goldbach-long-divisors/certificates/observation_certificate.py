"""Certify a finite positive-weight perturbation matching the H3 input marginals.

Only the Python standard library is required. Fixed-point logarithm endpoints
come from an atanh series and rational integer division. The modified weights
are defined as real expressions in exact prime logarithms.
"""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import argparse
import json


SCALE = 10**9
TERMS = 12


def log_unit(num, den):
    """Enclose SCALE*log((den+num)/(den-num)) for 0<=num/den<=1/3."""
    assert 0 <= 3*num <= den
    if num == 0:
        return 0, 0
    x, y = num, den
    low = 0
    for j in range(TERMS):
        low += (2*SCALE*x)//((2*j+1)*y)
        x *= num * num
        y *= den * den
    # For t<=1/3, twice the tail is at most
    # 2*(1/3)^(2J+1)/((2J+1)*(1-1/9)), already below one fixed unit.
    assert 18*SCALE < 8*(2*TERMS+1)*3**(2*TERMS+1)
    return low, low + TERMS + 1


LOG_TWO = log_unit(1,3)


def log_int(n):
    k = n.bit_length()-1
    d = 1 << k
    low, high = log_unit(n-d,n+d)
    return (k*LOG_TWO[0]+low, k*LOG_TWO[1]+high)


def sieve(n):
    primes, spf = [], [0]*(n+1)
    for k in range(2,n+1):
        if not spf[k]:
            spf[k]=k
            primes.append(k)
        for p in primes:
            if p > spf[k] or p*k>n:
                break
            spf[p*k]=p
    return primes, spf


def mue(d, spf):
    sign=1
    while d>1:
        p=spf[d]
        d//=p
        if d%p==0:
            return 0
        sign=-sign
    return sign


def ceil_fraction(x):
    return -(-x.numerator//x.denominator)


def decimals(a, b, places=8):
    """Outward-rounded display of two true rational endpoints."""
    low = a.numerator*10**places//a.denominator
    high = ceil_fraction(b*10**places)
    def fmt(x):
        return ("-" if x<0 else "")+f"{abs(x)//10**places}.{abs(x)%10**places:0{places}d}"
    return fmt(low),fmt(high)


def certify(n=58354, eta=Fraction(1,5)):
    if not __debug__:
        raise RuntimeError("run without -O to enable exact certificate assertions")
    if n<4 or n%2 or not 0<eta<=1:
        raise ValueError("even n>=4 and eta in (0,1] required")
    cut=isqrt(n//isqrt(isqrt(n)))
    primes, spf=sieve(n)
    logs={p:log_int(p) for p in primes}
    valid=[p for p in primes if p<=n-2 and n%p]
    allowed=bytearray(n+1)
    for p in valid:
        allowed[p]=1
    s_lo=s_hi=0
    for d in range(2,cut+1):
        mu=mue(d,spf)
        if not mu:
            continue
        lo=hi=0
        for p in range(n%d,n-1,d):
            if allowed[p]:
                lo+=logs[p][0]
                hi+=logs[p][1]
        dl,dh=log_int(d)
        if mu<0:
            s_lo+=dl*lo
            s_hi+=dh*hi
        else:
            s_lo-=dh*hi
            s_hi-=dl*lo

    r_lo=r_hi=rh_lo=rh_hi=0
    h_lo=h_hi=m_lo=m_hi=0
    count_h=count_m=0
    median_entries=[]
    for p in valid:
        q=n-p
        base=spf[q]
        power=q
        while power%base==0:
            power//=base
        pl,ph=logs[p]
        if power==1:
            cl,ch=logs[base]
            r_lo+=pl*cl
            r_hi+=ph*ch
            if base>cut:
                m_lo+=pl
                m_hi+=ph
                rh_lo+=pl*cl
                rh_hi+=ph*ch
                count_m+=1
                median_entries.append((base,p))
        elif base>cut:
            # n-p has exactly two distinct large factors.
            assert (cut+1)**3>n and spf[q//base]==q//base and q//base!=base
            h_lo+=pl
            h_hi+=ph
            count_h+=1
            median_entries.append((1,p))
    if not (0<h_lo<h_hi<m_lo<m_hi):
        raise ValueError("the chosen perturbation requires the certified semiprime mass to be smaller")

    # A weighted median will be a return value C=log(medbase); expose an
    # interval certificate of each strict side being below half of total.
    median_entries.sort()
    total_lo=m_lo+h_lo
    cumulative_lo=cumulative_hi=0
    medbase=None
    for cost,p in median_entries:
        cumulative_lo+=logs[p][0]
        cumulative_hi+=logs[p][1]
        if 2*cumulative_lo>=m_hi+h_hi:
            medbase=cost
            break
    if medbase is None:
        raise AssertionError("weighted median search")
    below_hi=sum(logs[p][1] for l,p in median_entries if l<medbase)
    above_hi=sum(logs[p][1] for l,p in median_entries if l>medbase)
    assert max(2*below_hi,2*above_hi)<=total_lo
    # Directly attack the claimed invisibility for every free prime and
    # every one of the finitely many target moduli, not just prime moduli.
    for _,p in median_entries:
        assert all((n-p)%d for d in range(2,cut+1))
    ml,mh=log_int(medbase)
    v_lo=v_hi=0
    for cost,p in median_entries:
        if cost==medbase:
            continue
        cl,ch=log_int(cost) if cost>1 else (0,0)
        weight_lo,weight_hi=logs[p]
        dist_lo,dist_hi=(ml-ch,mh-cl) if cost<medbase else (cl-mh,ch-ml)
        assert 0<=dist_lo<=dist_hi
        v_lo+=weight_lo*dist_lo
        v_hi+=weight_hi*dist_hi
    t_lo=s_lo-r_hi
    t_hi=s_hi-r_lo
    target=n*SCALE**2
    radius_lo=Fraction(target-2*t_hi,2*v_hi)
    radius_hi=Fraction(target-2*t_lo,2*v_lo)
    ratio_lo=Fraction(h_lo,m_hi);ratio_hi=Fraction(h_hi,m_lo)
    witness_lo=(Fraction(t_lo)+eta*ratio_lo*rh_lo)/target
    witness_hi=(Fraction(t_hi)+eta*ratio_hi*rh_hi)/target
    if n==58354:
        assert cut==62 and len(valid)==5903 and count_m==714 and count_h==258 and medbase==16223
        assert Fraction("0.44538010")<=Fraction(t_lo,target)<=Fraction(t_hi,target)<=Fraction("0.44538034")
        assert Fraction("0.51629723")<=Fraction(v_lo,target)<=Fraction(v_hi,target)<=Fraction("0.51629731")
        assert Fraction("0.10579111")<=radius_lo<=radius_hi<=Fraction("0.10579157")
        assert Fraction("0.34839597")<=ratio_lo<=ratio_hi<=Fraction("0.34839600")
        if eta==Fraction(1,5):
            assert Fraction("0.52857588")<=witness_lo<=witness_hi<=Fraction("0.52857613")
            assert 2*t_hi<target and 2*witness_lo>1
    result={
        "n":n,"D":cut,"prime_slots":len(valid),
        "free_large_base_prime_power_slots":count_m,"free_distinct_semiprime_slots":count_h,
        "H_over_M":decimals(ratio_lo,ratio_hi),"original_tail_over_n":decimals(Fraction(t_lo,target),Fraction(t_hi,target)),
        "weighted_median_log_argument":medbase,"conditional_variation_over_n":decimals(Fraction(v_lo,target),Fraction(v_hi,target)),
        "affine_crossing_ratio":decimals(radius_lo,radius_hi),
        "infimum_with_relative_cap_at_most_one":decimals(radius_lo,radius_hi) if 0<radius_lo and radius_hi<1 else None,
        "nontrivial_moduli_checked_per_free_slot":cut-1,
        "explicit_eta":str(eta),"perturbed_tail_over_n":decimals(witness_lo,witness_hi),
        "strict_opposite_decisions":bool(2*t_hi<target and witness_lo>Fraction(1,2)),
        "scale":SCALE,"atanh_terms":TERMS,
    }
    return result


def check():
    result=certify()
    print("Target-progressions median and finite perturbation passed at",result["n"])
    print("Genuine tail / n:",result["original_tail_over_n"],"perturbed:",result["perturbed_tail_over_n"])


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("n",nargs="?",type=int,default=58354)
    parser.add_argument("--eta",type=Fraction,default=Fraction(1,5))
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    report=json.dumps(certify(args.n,args.eta),indent=2)
    if args.out:
        args.out.write_text(report+"\n",encoding="utf-8")
    print(report)


if __name__=="__main__":
    main()
