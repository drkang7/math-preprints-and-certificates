"""Root-signed margins for row profiles surviving all individual good-block equations."""
from itertools import permutations
from pathlib import Path
from bipartite_cnf import Formula,HERE
from bipartite_profiles import BAD,cases
import json


def margin(rows,possible):
    f=Formula();sign={}
    for e,r in rows.items():
        choices=set()
        for lab in permutations(range(4)):
            if e in BAD:
                k=e[1]-2
                deg=[2+(1 if e[0]==0 else -1)*t[k] for t in r]
                if 2 in deg:
                    a,b=[j for j in range(4) if deg[j]==1]
                    if lab[a]^lab[b]!=3:continue
            else:
                if [lab.index(v^3) for v in lab] not in possible[str(e)]:continue
            choices.add(tuple(int(not(lab[i]&(2>>j))) for i in range(4) for j in range(2)))
        v=f.table(choices)
        for i in range(4):
            for j,h in enumerate(e):sign[e,i,h]=v[2*i+j]
    for h in range(7):
        for k in range(2):
            f.bound([(sign[e,i,h],a[k]) for e,rs in rows.items() if h in e for i,a in enumerate(rs)],0,0)
    return f


