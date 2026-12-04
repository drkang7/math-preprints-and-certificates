"""Create lower/upper fixed-point logarithms on a dyadic grid, using integers only."""

from argparse import ArgumentParser
from math import lcm
from pathlib import Path


def atlas(bits=12, scale_bits=34, terms=14):
    K=1<<bits
    B=1<<scale_bits
    h=lcm(*(2*j+1 for j in range(terms)))
    power=2*terms-1
    values=[]
    for i in range(K+1):
        # log(1+i/K) = 2*atanh(i/(2K+i)).
        a=i
        b=2*K+i
        v=sum((h//(2*j+1))*pow(a,2*j+1)*pow(b,power-2*j-1) for j in range(terms))
        values.append((2*B*v)//(h*pow(b,power)))
    # More conservative Taylor remainder used by Mathlib's log_div_le_sum_range_add.
    assert 2*B*9 < 8*3**(2*terms+1)
    assert values[0]==0 and all(x<y for x,y in zip(values,values[1:]))
    return K,B,values


if __name__=='__main__':
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('output');ap.add_argument('--bits',type=int,default=12)
    args=ap.parse_args()
    K,B,v=atlas(args.bits)
    Path(args.output).write_text(f'{K} {B}\n'+' '.join(map(str,v))+'\n',encoding='ascii')
