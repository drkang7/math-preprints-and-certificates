"""Exhaust all exceptions to M>1.104 in the small-n range, in exact arithmetic."""
from math import gcd
from pathlib import Path
import sys

HERE=Path(__file__).resolve()
from finite_certificate import SCALE, arithmetic, cutoff, slabs

def scan(last=120_000_000):
    assert last**3>=1006**8
    bands=list(slabs(50002,last))
    mu,weight=arithmetic(max(d for _,_,d in bands))
    threshold=1104*SCALE//1000
    exceptions=[]
    minimum_other=None
    for a,b,d in bands:
        lo,hi=a//2,b//2
        scores=[sum(weight[:d+1])]*(hi-lo+1)
        for r in range(3,d+1,2):
            if not mu[r]:
                continue
            coeff=mu[r]*sum(weight[r:d+1:2*r])
            if coeff:
                for i in range((-lo)%r,len(scores),r):
                    scores[i]+=coeff
        for i,score in enumerate(scores):
            lb=score-d
            if lb<=threshold:
                n=2*(lo+i)
                direct=sum(weight[r] for r in range(1,d+1) if gcd(n,r)==1)
                assert direct==score and cutoff(n)==d
                exceptions.append((n,d,lb,score+d))
            elif minimum_other is None or lb<minimum_other:
                minimum_other=lb
    print('bands',len(bands),'evens',(last-50000)//2,'scale',SCALE)
    print('all exceptions to the certificate M>1.104:',exceptions)
    print('all other n have M at least',minimum_other,'/',SCALE)
    return exceptions

if __name__=='__main__':
    print(scan())

