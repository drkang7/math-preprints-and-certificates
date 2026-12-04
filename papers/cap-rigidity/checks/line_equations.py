"""Direct ternary rank checks for the hypergraph and odd-support formulas."""
import itertools
import json
import random
from pathlib import Path

def finite_rank(points):
    index={x:i for i,x in enumerate(points)};full=(1<<len(points))-1;pivots={}
    for i,x in enumerate(points):
        for j in range(i+1,len(points)):
            y=points[j];k=index.get(tuple((-a-b)%3 for a,b in zip(x,y)),-1)
            if k<=j:continue
            a,b=(1<<i)|(1<<j)|(1<<k),0
            while a|b:
                leading=(a|b)&-(a|b)
                if leading not in pivots:
                    pivots[leading]=(a,b) if a&leading else (b,a)
                    break
                u,v=pivots[leading]
                if a&leading:u,v=v,u
                az=full^(a|b);bz=full^(u|v)
                a,b=(a&bz)|(az&u)|(b&v),(b&bz)|(az&v)|(a&u)
    return len(pivots)

def components(d,edges):
    groups=[{i} for i in range(d)]
    for edge in edges:
        hit=[s for s in groups if s.intersection(edge)]
        groups=[s for s in groups if s not in hit]+[set.union(*hit)]
    return len(groups)

def main():
    cases=0;rng=random.Random(5382)
    for d in range(1,7):
        allz=list(itertools.product(range(3),repeat=d))
        triples=list(itertools.combinations(range(d),3))
        if d<=4:
            models=[{e for j,e in enumerate(triples) if (m>>j)&1} for m in range(1<<len(triples))]
        else:
            models=[set(),set(triples)]+[{e for e in triples if rng.random()<.35} for _ in range(5)]
        for edges in models:
            coords=[z for z in allz if sum(bool(a) for a in z)==1 or tuple(j for j,a in enumerate(z) if a) in edges]
            assert finite_rank(coords)==d+8*len(edges)-components(d,edges)
            cases+=1
        if d>=3:
            coords=[z for z in allz if sum(bool(a) for a in z)%2]
            assert finite_rank(coords)==(3**d-(-1)**d)//2-d-1
    root=Path(__file__).resolve().parents[1]
    cert=json.loads((root/"data/address-chain.json").read_text())
    z=[x for x in itertools.product(range(3),repeat=4) if sum(map(bool,x)) in (1,3)]
    ready=set(cert["basis"])
    assert len(ready)==5
    from .fibers import rank
    assert rank([[1,*z[i]] for i in ready])==5
    for a,b,k in cert["steps"]:
        assert a!=b and a in ready and b in ready and k not in ready
        assert all((u+v+w)%3==0 for u,v,w in zip(z[a],z[b],z[k]))
        ready.add(k)
    assert ready==set(range(40))
    print(f"Line-incidence ranks checked on {cases} support hypergraphs and all odd-support sets in dimensions 3 to 6.")

