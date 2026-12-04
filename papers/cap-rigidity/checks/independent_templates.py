"""Independent exact checks for the nine-cap theorem with eight free unit fibers."""
import csv
import itertools
import json
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/'data/cap1104.csv'
V=list(itertools.product(range(3),repeat=5));index={x:i for i,x in enumerate(V)}
third=[[index[tuple((-a-b)%3 for a,b in zip(x,y))]for y in V]for x in V]

def read():
    with SOURCE.open(newline='',encoding='utf-8')as f:
        records=csv.reader(f);next(records);S=[tuple(map(int,r))for r in records]
    z=list(itertools.product(range(3),repeat=4));Z={u for u in z if sum(bool(a)for a in u)in(1,3)}
    assert {p[1:5]for p in S}==Z
    raw={u:frozenset(index[(p[0],)+p[5:]]for p in S if p[1:5]==u)for u in Z}
    small=[f for u,f in raw.items()if sum(bool(a)for a in u)==1];assert len(small)==8 and len(set(small))==1;C=small[0]
    regular=[]
    for j in range(4):
        f={t for u,t in raw.items()if sum(bool(a)for a in u)==3 and u[j]==0};assert len(f)==1;regular.append(f.pop())
    assert list(map(len,regular))==[25,25,24,24]
    return C,regular

def verify_center_description(C):
    kind=lambda a:sum(bool(x)for x in a)
    form={index[v]for v in V if ((v[0]==0 and (kind(v[1:3]),kind(v[3:]))in ((0,1),(1,0)))or
             (v[0]==1 and (kind(v[1:3]),kind(v[3:]))==(2,1))or (v[0]==2 and (kind(v[1:3]),kind(v[3:]))==(1,2)))}
    assert C==form
    T=(((40,13,14),(13,6,5),(14,5,4)),((0,0,4),(0,8,7),(4,7,8)))
    for d in V:
        v=sum(index[tuple((a+b)%3 for a,b in zip(V[p],d))] in C for p in C)
        assert v==T[int(d[0]!=0)][kind(d[1:3])][kind(d[3:])]

def direction_matrices(C,regular):
    mono=[(perm,sg)for perm in itertools.permutations(range(2))for sg in itertools.product((1,2),repeat=2)]
    apply=lambda f,x:tuple(a*x[j]%3 for j,a in zip(*f))
    all_images=set();actions=set()
    for swap,g,h in itertools.product(range(2),mono,mono):
        transform=tuple(index[(x[0]*(2 if swap else 1)%3,)+apply(g,x[3:]if swap else x[1:3])+apply(h,x[1:3]if swap else x[3:])]for x in V)
        assert len(set(transform))==243 and {transform[p]for p in C}==C
        actions.add(transform)
        for R in regular:all_images.add(frozenset(transform[x]for x in R))
    assert len(actions)==128 and all_images==set(regular)

def has_cover(edges,budget):
    if budget<0:return False
    if not edges:return True
    if not budget:return False
    # A greedy packing only certifies impossibility when it exceeds the budget.
    used=0;n=0
    for a,b in edges:
        pair=(1<<a)|(1<<b)
        if not used&pair:
            used|=pair;n+=1
            if n>budget:return False
    u,v=edges[0]
    return any(has_cover([e for e in edges if x not in e],budget-1)for x in (u,v))

def check_hole(C,R):
    whole=set(range(243));H=whole-{third[x][y]for x in R for y in R};assert C<=H
    extra=sorted(H-C);sec={x:[(u,v)for u,v in itertools.combinations(C,2)if third[u][v]==x]for x in extra}
    attempts=0;alternative=0
    for n in range(1,len(extra)+1):
        for J in itertools.combinations(extra,n):
            new=set(J);thirds={third[x][y]for x,y in itertools.combinations(J,2)}
            if not new.isdisjoint(thirds):continue
            compulsory=C&thirds;edges=[q for j in J for q in sec[j] if not compulsory.intersection(q)]
            attempts+=1
            assert not has_cover(edges,n-len(compulsory)),(R,J,'another cap of size at least 40')
    return len(H),attempts,alternative

def main():
    C,R=read();verify_center_description(C);direction_matrices(C,R)
    assert len(R[0]&R[1])==9
    assert all(third[x][y]not in C for x,y in itertools.combinations(C,2))
    curve=Counter();count=0;tests=0;ties=0
    for f in R:
        h,k,t=check_hole(C,f);assert h==(40 if len(f)==25 else 48)
        curve[(len(f),h)]+=1;tests+=k;ties+=t;count+=1
        if len(f)==25:
            for x in f:
                h,k,t=check_hole(C,f-{x});curve[(24,h)]+=1;tests+=k;ties+=t;count+=1
    assert count==54 and tests==26060 and not ties and curve=={(25,40):2,(24,48):34,(24,49):2,(24,50):16}
    print('template cases',count,'hole geometries',dict(curve),'candidate nonempty sets',tests,'alternative maxima',ties,flush=True)
    return {'template_cases':count,'candidate_new_sets':tests,'alternative_maxima':ties,'hole_geometries':{str(k):v for k,v in curve.items()}}

if __name__=='__main__':
    main()
