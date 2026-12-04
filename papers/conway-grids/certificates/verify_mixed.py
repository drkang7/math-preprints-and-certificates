"""Independently check that three transported lines cannot have both directions."""
from itertools import combinations, product
from pathlib import Path
import json


def check():
    rows=[tuple(3*r+c for c in range(3)) for r in range(3)]
    group=[(0,1,2),(0,2,1)]
    triples=list(combinations(range(3),2))
    cells=list(product(range(3),repeat=2))
    # Each triple labels the cells of one known 9-point grid in the vertex set of 27.
    good=[set(range(9)),set(range(9,18))]
    good += [{9*h+a for h in range(3) for a in row} for row in rows[:2]]
    good += [{9*h+3*r for h in range(3) for r in range(3)}]
    data=json.loads(Path(__file__).with_name("mixed.json").read_text(encoding="utf-8"))
    cert={tuple(w["parameters"]):w for w in data}
    if len(cert)!=len(data):
        raise ValueError("duplicate witness")
    counts=[0,0,0,0]
    for p1,p2,q in product(range(2),repeat=3):
        old=(group[0],group[p1],group[p2])
        for f1,f2,k1,k2 in product(range(3),repeat=4):
            left=(0,f1,f2);right=(0,k1,k2)
            for mask in range(8):
                counts[0]+=1
                N=[set() for _ in range(27)]
                for u,v in combinations(range(27),2):
                    h,a=divmod(u,9);j,b=divmod(v,9)
                    r,c=cells[a];s,t=cells[b]
                    if h!=j:
                        adj=(a==b)
                    elif h==0:
                        adj=(r==s or c==t)
                    elif h==1:
                        adj=(r==s or old[r][c]==old[s][t])
                    elif r==s:
                        adj=(r<2 or bool(mask>>triples.index((c,t))&1))
                    elif r==0 and s==1:
                        adj=(group[q][c]==t)
                    else:
                        adj=((left if r==0 else right)[t]==c)
                    if adj:
                        N[u].add(v);N[v].add(u)
                if any(len(N[i]&G)!=1 for G in good for i in range(27) if i not in G):
                    continue
                counts[1]+=1
                def demand(u,v):
                    return 2-int(v in N[u])-len(N[u]&N[v])
                if any(demand(u,v)<0 for u,v in combinations(range(27),2)):
                    continue
                counts[2]+=1
                z=cert.pop((p1,p2,q,f1,f2,k1,k2,mask))
                u,S=z["root"],z["labels"]
                if u in S or len(set(S))!=len(S):
                    raise ValueError("bad label set")
                b=sum(demand(u,v) for v in S)-sum(demand(v,w)>0 for v,w in combinations(S,2))
                if b!=9 or 14-len(N[u])!=8:
                    raise ValueError("certificate does not violate the inequality")
                counts[3]+=1
    if cert or counts!=[5184,1024,32,32]:
        raise ValueError("incomplete enumeration")
    return {"parameters":counts[0],"after_grid_domination":counts[1],
            "after_common_neighbor_counts":counts[2],"witnessed_contradictions":counts[3]}


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
