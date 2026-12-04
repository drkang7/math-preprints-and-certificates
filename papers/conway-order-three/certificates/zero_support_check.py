"""Check saturated projections in the five-axis single-edge configuration."""
from itertools import combinations
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def surviving(tables):
    keep=[]
    for ix,item in enumerate(tables):
        coords=item["coords"]
        masks=item["words"]
        good=True
        for i in range(len(coords)):
            v=coords[i]
            # The basis convention is p=(v0)c/4+sum_j(vj)e_j/2.
            if v[0]**2+3*sum(z*z for z in v[1:])!=40:
                continue
            b=[]
            for j,w in enumerate(coords):
                gram12=v[0]*w[0]+3*sum(x*y for x,y in zip(v[1:],w[1:]))
                entry12=4+36*(i==j)-gram12
                if entry12 not in (0,12,24):
                    good=False
                    break
                b.append(entry12//12)
            if not good:
                break
            if b[i]!=0 or b.count(1)!=10-masks[i].bit_count() or b.count(2)!=2:
                good=False
                break
            for j in range(6):
                expected=6-3*((masks[i]>>j)&1)
                if j<2:
                    expected-=(masks[i]>>(1-j))&1
                if sum(x for x,w in zip(b,masks) if (w>>j)&1)!=expected:
                    good=False
                    break
        if good:
            keep.append(ix)
    return keep


if __name__=="__main__":
    tables=json.loads((HERE/"d5-core-1-tables.json").read_bytes())
    kept=surviving(tables)
    assert len(tables)==2476 and len(kept)==2110
    assert kept==json.loads((HERE/"d5-core-1-screen.json").read_bytes())
    print("2476 integer projections, 366 saturated-row obstructions, 2110 remaining inputs")
