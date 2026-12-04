"""All possible fixed local line actions of an involution, before any graph search."""
from itertools import product,combinations
from collections import defaultdict
import json


def action_cases(valency=14,order=99,r=3,s=-4,fr=54,fs=44):
    axes=valency//2
    splits=defaultdict(list)
    for a in range(axes+1):
        for u in range((axes-a)//2+1):
            f=1+2*a*a+2*u
            if f<order:splits[f].append((a,u,axes-a-2*u))
    possible=[]
    for f,types in splits.items():
        def comps(n,k):
            if k==1:
                yield (n,);return
            for a in range(n+1):
                for t in comps(n-a,k-1):yield (a,)+t
        for sizes in comps(f,len(types)):
            e=sum(m*a for m,(a,u,t) in zip(sizes,types))
            if e%3:continue
            varied=sum(m*t for m,(a,u,t) in zip(sizes,types))
            pairs=(order-f)//2
            b=axes*f-e-varied
            if b%2:continue
            b//=2
            if min(b,pairs-varied-b)<0:continue
            tr=2*varied-valency-s*(f-1)
            if tr%(r-s):continue
            tr//=r-s;ts=f-1-tr
            if abs(tr)>fr or (fr-tr)%2 or abs(ts)>fs or (fs-ts)%2:continue
            possible.append((f,[(m,*t) for m,t in zip(sizes,types) if m],varied,b,pairs-varied-b,tr,ts))
    return possible


if __name__=="__main__":print(json.dumps(action_cases(),indent=1))

