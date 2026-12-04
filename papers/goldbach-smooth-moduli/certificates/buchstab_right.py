"""Certified right-endpoint integration of t*Buchstab(t); rational arithmetic only."""
from fractions import Fraction as F
from pathlib import Path
import json


def layers(degree,up_to):
    # On k<=u<=k+1 put s=k+1-u. The zero-index coefficient is P_k(0).
    coeff=[F(1)]+[F(0)]*degree
    error=F(0)
    out={1:(coeff,error)}
    for k in range(2,up_to+1):
        # Divide the existing polynomial by k-s, O(degree) via its geom recurrence.
        b=[coeff[0]/k]
        for j in range(1,degree+1):b.append((coeff[j]+b[-1])/k)
        outcoef=[F(0)]+[-b[j]/(j+1)for j in range(degree)]
        outcoef[0]=coeff[0]-sum(outcoef[1:])
        # Past degree N every b coefficient is the preceding one divided by k.
        # The recurrence also propagates endpoint and integral errors in sup norm.
        error=(1+F(1,k-1))*error+F(k,(k-1)*(degree+1))*abs(b[degree])
        coeff=outcoef
        out[k]=(coeff,error)
    return out


def eval_poly(a,s):
    result=F(0)
    for c in reversed(a):result=result*s+c
    return result


def H(u,table):
    k=u.__floor__();s=k+1-u
    A,E=table[k];B,Ferr=table[k+1]
    return eval_poly(B,s)-eval_poly(A,s),E+Ferr


def box(v,e,scale):return ((scale*(v-e)).__floor__(),(scale*(v+e)).__ceil__())

def main():
    if not __debug__:raise SystemExit('Run without -O')
    U,V1,V2=F(259,16),F(1037,64),F(519,32)
    scale=10**55; intervals={}; signs=[]
    for degree in (180,220):
        table=layers(degree,17)
        hu,eu=H(U,table);hs=[H(v,table)for v in (V1,V2)]
        cur=[]
        for h,e in hs:cur.append(box(h-hu,e+eu,scale))
        cur.append(box(hs[1][0]-hs[0][0],hs[1][1]+hs[0][1],scale))
        assert all(lo*hi>0 for lo,hi in cur) and cur[0][0]*cur[1][0]<0
        intervals[degree]={'H(V1)-H(U)':cur[0],'H(V2)-H(U)':cur[1],'H(V2)-H(V1)':cur[2],
                           'max_H_error_upper_over_1e75':(10**75*max([eu]+[e for h,e in hs])).__ceil__()}
        signs.append([lo>0 for lo,hi in cur]);
    assert signs[0]==signs[1]
    delta=F(31,1000);varpi=F(23,10000); spare=F(311,10000)
    assert F(1,2)<delta*U<delta*V1<delta*V2<F(1,2)+2*varpi and 600*varpi+180*spare<7
    assert 16*F(305,10000) < delta*U and delta*V2-16*F(3,100) < F(3,100)
    print(json.dumps({'scale':str(scale),'u':[str(v) for v in (U,V1,V2)],'exponents':[str(delta*v) for v in (U,V1,V2)],
                      'certified_intervals':intervals,'routine':'right endpoint Volterra polynomial with geometric division tail'},indent=2))

if __name__=='__main__':main()
