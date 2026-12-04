"""Rebuild the finite four- and five-dimensional embedding counts."""
from itertools import combinations,product
import json


def check():
    zero=(0,)*5
    basis=[tuple(int(i==j) for i in range(5)) for j in range(5)]
    c=basis[0]
    generators=[]
    for _ in range(11):
        generators.append(c)
        a,b,d,e,f=c
        c=(f,(a+f)%3,(b+2*f)%3,(d+f)%3,e)
    def span(index):
        r={zero}
        for i in index:
            old=r
            v=generators[i]
            r={tuple((a+t*b)%3 for a,b in zip(x,v)) for x in old for t in range(3)}
        return frozenset(r)
    totals={}
    four_flats=set()
    for d in range(3,6):
        full=dependent=0
        for ind in combinations(range(11),d):
            v=span(ind)
            if len(v)==3**d:
                full+=1
                if d==4:four_flats.add(v)
                if d in (3,4):
                    assert sum(x in v for x in generators)==(3 if d==3 else 5)
            else:
                dependent+=1
        totals[d]=(full,dependent)
    assert totals=={3:(165,0),4:(330,0),5:(396,66)} and len(four_flats)==66
    return {"independent_and_dependent_direction_sets":totals,"four_direction_flats":len(four_flats),
            "vertex_images":[1485,198,1],"permitted_deletions_d4_d5":[11,35],
            "possible_induced_four_cube_host_degrees":[k for k in range(32,995,2) if
              any(t*t==4*k-7 and 63%t==0 for t in (21,63))]}


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    print(json.dumps(check()))

