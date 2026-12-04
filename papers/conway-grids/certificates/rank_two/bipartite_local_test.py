"""Test each possible row multiset at all seven nonconstant good blocks.
Every good point must satisfy the (-4)-eigenvector equation on both coordinates."""
from itertools import combinations,permutations,product
from functools import lru_cache
from pathlib import Path
from collections import Counter
import json
from bipartite_profiles import BAD,GSTAR,CENTRE,cases


def encode(rows):
    # The third column is minus the sum of the first two. Use a balanced
    # radix large enough even when both sides, each at most 4+14*2, differ.
    return sum(sum(r[j]*(128**(2*i+j)) for j in range(2)) for i,r in enumerate(rows))


def base_degrees(e,a,q):
    base=2 if e==q else int(not set(e)&set(q))
    if q in BAD:
        base+=a[q[1]-2]*(1 if not q[0] else -1)
    return base


@lru_cache(None)
def allocation(v,counts):
    assert sum(counts)==4 and min(counts)>=0
    out=set()
    for z in set(permutations(v)):
        rows=[];p=0
        for t in counts:
            rows.append(tuple(sum(w[k] for w in z[p:p+t]) for k in range(3)))
            p+=t
        out.add(encode(rows))
    return tuple(out)


def sumsets(seq):
    a={0}
    for b in seq:a={u+v for u in a for v in b}
    return a


def feasible_local(row_classes,e):
    v=row_classes[e]
    parts=[]
    for q,w in row_classes.items():
        if set(q)&set(e):continue
        sizes=tuple(base_degrees(e,a,q) for a in v)
        parts.append(allocation(w,sizes))
    parts.sort(key=len,reverse=True)
    left=sumsets(parts[::2]);right=sumsets(parts[1::2])
    if len(left)>len(right):left,right=right,left
    matches=[]
    for op in ((1,0,3,2),(2,3,0,1),(3,2,1,0)):
        target=encode([tuple(-4*a[j]-sum(w[j] for l,w in enumerate(v) if l not in (i,op[i]))
                         for j in range(3)) for i,a in enumerate(v)])
        if any(target-x in right for x in left):matches.append(op)
    return matches


