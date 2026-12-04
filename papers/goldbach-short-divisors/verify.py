"""Recheck the arithmetic certificates in Prime factors and one-sided fluctuations."""
from fractions import Fraction
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
CERT=HERE/'certificates'
sys.path.insert(0,str(CERT))
from attack_convolution import attack
from small_extrema import scan
from stock_verify import verify as verify_support
from tail_certificate import bounds, infinite_checks, margins
from scalar_extremum import verify as verify_scalar
from residue_certificate import zero_check, product_check
from positive_kernel import verify as verify_positive_kernel

def main():
    if not __debug__:
        raise SystemExit("Run Python without -O so every certificate assertion is checked.")
    attack()
    ps,s,h,_=bounds()
    infinite_checks()
    least=margins(120_000_000,10**14,ps,s,h,Fraction(138,125),10)
    assert least==1_114_858_853_571
    low=scan()
    assert low==[(185074,96,110304671513,110304671705)]
    assert low[0][3]*125<138*10**11
    mid=verify_support(CERT/'strict_120m.cert',CERT/'log_grid_4096.txt')
    assert mid==(18968736080,17179869184)
    n,lower,upper=verify_scalar()
    assert n==69988 and lower>Fraction(3,100) and upper<Fraction(30019,10**6)
    zero_check()
    product_check()
    verify_positive_kernel()
    print("PASS. Every finite assertion used in the manuscript has been replayed.")
    print("The analytic parts are proved in the accompanying paper.")

if __name__=='__main__':
    main()

