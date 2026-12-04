"""Canonical row multisets of the rank-two K(2,3) defect.
The order of the four points of each block is left free."""
from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter,defaultdict
from functools import lru_cache
import json

Z=(0,0,0)
ROOTS=[tuple(int(z==i)-int(z==j) for z in range(3)) for i in range(3) for j in range(3) if i!=j]
MID=tuple(w for w in combinations_with_replacement(sorted([Z]+ROOTS),4) if all(sum(r[i] for r in w)==0 for i in range(3)))
TOP=(0,1); BOT=(2,3,4); SIDE=(5,6)
BAD=tuple((a,i) for a in TOP for i in BOT)
GSTAR=tuple((i,u) for i in BOT for u in SIDE)
CENTRE=(5,6)


def neg(x):return tuple(-v for v in x)
def perm(v,p):return tuple(v[p[i]] for i in range(3))
def triple(i,j):return tuple(int(k==j)-int(k==i) for k in range(3))
def norm2(rows):return tuple(sum(a[i]**2 for a in rows) for i in range(3))


def groups():
    for delta in combinations_with_replacement((4,6),3):
        for t in product(*[([0,1] if delta[i%3]==4 else [2]) for i in range(6)]):
            # Identify the row-count patterns under top swap and bottom relabeling.
            ordered=[p for p in permutations(range(3)) if perm(delta,p)==delta]
            def act(p,s):
                return tuple(t[3*((b+s)%2)+p[i]] for b in range(2) for i in range(3))
            if any(act(p,s)<t for p in ordered for s in (0,1)):continue
            symmetry=[(p,s) for p in ordered for s in (0,1) if act(p,s)==t]
            rows={}
            for j,(a,i0) in enumerate(BAD):
                i=i0-2;jj,kk=[x for x in range(3) if x!=i]
                v,w=triple(i,jj),triple(i,kk)
                av=(delta[i]+delta[jj]-delta[kk])//2
                bv=delta[i]-av
                h=t[3*a+i]
                assert min(4-delta[i]+h,av-h,bv-h,h)>=0
                array=[Z]*(4-delta[i]+h)+[v]*(av-h)+[w]*(bv-h)+[tuple(x+y for x,y in zip(v,w))]*h
                rows[a,i0]=tuple(sorted(neg(q) if a else q for q in array))
            rem=tuple(7*delta[i]-sum(norm2(x)[i] for x in rows.values()) for i in range(3))
            yield delta,t,symmetry,rows,rem


@lru_cache(None)
def central_by_norm():
    d=defaultdict(list)
    for z in MID:d[norm2(z)].append(z)
    return d


def cases():
    for delta,t,sym,bad,rem in groups():
        for copies in product(range(3),repeat=6):
            marg=tuple(rem[i]-2*sum(v for k,v in enumerate(copies) if k//2!=i) for i in range(3))
            for mid in central_by_norm().get(marg,()):
                rep=(copies,mid);mult=set()
                for p,s in sym:
                    for h in (0,1):
                        q=tuple(copies[2*p[i]+(v+h)%2] for i in range(3) for v in range(2))
                        b=tuple(sorted(neg(perm(r,p)) if s else perm(r,p) for r in mid))
                        mult.add((q,b))
                if rep!=min(mult):continue
                rows=bad.copy()
                for k,(i,u) in enumerate(GSTAR):
                    jj,kk=[v for v in range(3) if v!=i-2]
                    v=triple(jj,kk);h=copies[k]
                    rows[i,u]=tuple(sorted([Z]*(4-2*h)+[v]*h+[neg(v)]*h))
                rows[CENTRE]=mid
                yield delta,t,copies,mid,rows,len(mult)


