"""Enumerate defects near an involution-fixed root and their integral invariant row patterns."""
from itertools import combinations,permutations,product,combinations_with_replacement
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import argparse,json
from pathlib import Path
EDGES=tuple(combinations(range(7),2))


def members(mask):
    while mask:
        z=mask&-mask;mask-=z;yield z.bit_length()-1


def orbit_reps(m):
    seen=set();reps=[]
    images=[tuple(EDGES.index(tuple(sorted((g[a],g[b])))) for a,b in EDGES) for g in permutations(range(7))]
    for ids in combinations(range(21),m):
        mask=sum(1<<i for i in ids)
        if mask in seen:continue
        deg=[sum(k in EDGES[i] for i in ids) for k in range(7)]
        if 1 in deg:continue
        # Every signed defect corresponds to an unsigned-incidence kernel vector.
        kernel=ker(tuple(EDGES[i] for i in ids))
        if len(kernel)<2 or any(all(row[j]==0 for row in kernel) for j in range(m)):continue
        seen.update(sum(1<<g[i] for i in ids) for g in images)
        reps.append(mask)
    return reps


@lru_cache(None)
def ker(h):
    n=len(h);a=[[Fraction(int(i in p)) for p in h] for i in range(7)]
    piv=[];r=0
    for j in range(n):
        k=next((k for k in range(r,7) if a[k][j]),None)
        if k is None:continue
        a[k],a[r]=a[r],a[k];a[r]=[v/a[r][j] for v in a[r]]
        for k in range(7):
            if k!=r and a[k][j]:
                c=a[k][j];a[k]=[v-c*z for v,z in zip(a[k],a[r])]
        piv.append(j);r+=1
    F=[j for j in range(n) if j not in piv];vs=[]
    for j in F:
        x=[Fraction(int(k==j)) for k in range(n)]
        for i,k in enumerate(piv):x[k]=-a[i][j]
        vs.append(tuple(x))
    return tuple(vs)


def options(mask):
    h=tuple(EDGES[i] for i in members(mask)); basis=ker(h);n=len(h)
    vectors=[]
    for v in product(range(-2,4),repeat=len(basis)):
        a=tuple(sum(b*c for b,c in zip(col,v)) for col in zip(*basis))
        if all(z.denominator==1 and -2<=z<=3 for z in a):vectors.append(tuple(map(int,a)))
    types={}
    for p in EDGES:
        def fits(x):
            for j,e in enumerate(h):
                if e==p:
                    if x[j] not in (-1,-2):return False
                elif set(e)&set(p):
                    if x[j]<0 or (p not in h and x[j]):return False
                elif x[j]<-1:return False
            return True
        possible=[v for v in vectors if fits(v)]
        if p in h:
            j=h.index(p)
            types[p]=[(x,y) for x,y in combinations_with_replacement(possible,2) if x[j]==y[j]]
        else:
            types[p]=[(x,tuple(-t for t in x)) for x in possible if x<=tuple(-t for t in x) and all(abs(v)<=1 for v in x)]
    return h,types


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("m",type=int,default=7,nargs="?");a=ap.parse_args()
    reps=orbit_reps(a.m)
    for r in reps:
        h,o=options(r);print(r,len(ker(h)),len(set(i for p in h for i in p)),[len(o[p]) for p in h])
    print("eligible",len(reps))

