"""The folded orbit matrix has one integer for each ordered pair of signed-orbit fibres.
Test the eigenvector equation a block at a time in 2x2 transportation domains."""
from functools import lru_cache
from collections import Counter
from itertools import product,combinations
from pathlib import Path
import argparse,json
from symmetric_defects import EDGES,members,ker
from invariant_gram import evaluate


def profiles(mask,assignment):
    h=tuple(EDGES[i] for i in members(mask));n=len(h);basis=ker(h)
    coords=[next(i for i in range(n) if tuple(v[i] for v in basis)==tuple(int(k==j) for j in range(len(basis)))) for k in range(len(basis))]
    vec={e:tuple(tuple(a[i] for i in coords) for a in rows) for e,rows in assignment.items()}
    def degree(e,x,f):
        if e==f:return 2+(assignment[e][x][h.index(e)] if e in h else 0)
        return int(not set(e)&set(f))+(assignment[e][x][h.index(f)] if f in h else 0)
    arcs={}
    for e,f in combinations(EDGES,2):
        a,b=[degree(e,i,f) for i in range(2)];c,d=[degree(f,i,e) for i in range(2)]
        if a+b != c+d:return None,None,None,None
        vals=[]
        for z in range(max(0,a-d,c-b),min(2,a,c)+1):
            val=(z,a-z,c-z,b-c+z)
            if all(0<=v<=2 for v in val):vals.append(val)
        if not vals:return None,None,None,None
        arcs[e,f]=vals;arcs[f,e]=[(x,z,y,w) for x,y,z,w in vals]
    internal={e:degree(e,0,e) for e in EDGES}
    return h,vec,arcs,internal


def encoded(row):
    return sum(v*128**i for i,v in enumerate(row))


def local(mask,A):
    h,vec,arcs,inside=profiles(mask,A)
    if not h:return None
    for e in EDGES:
        v=vec[e];d=inside[e]
        target=tuple(-4*a-d*b for a,b in zip(v[0],v[1]))
        total={0}
        for f in EDGES:
            if e==f:continue
            can=set()
            for x,y,z,w in arcs[e,f]:can.add(encoded(tuple(x*a+y*b for a,b in zip(*vec[f]))))
            total={a+b for a in total for b in can}
        if encoded(target) not in total:return e
    return True


def run(m):
    base=json.loads((Path(__file__).with_name(f'fixed-root-{m}-gram.json')).read_text(encoding="utf-8"))
    counts=Counter();kept=[]
    for r in base:
        if not r["gram_assignments"]:continue
        mask=r["mask"];report,data=evaluate(mask,True)
        for j,a in enumerate(data):
            counts[mask]+=1
            if local(mask,a) is True:kept.append([mask,j])
    Path(__file__).with_name(f"fixed-root-{m}-local.json").write_text(json.dumps(kept),encoding="utf-8")
    print("shapes",len(base),"assignments",sum(counts.values()),"survivors",len(kept),Counter(x[0] for x in kept))


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("m",type=int);x=ap.parse_args();run(x.m)

