"""Exact Gram test with invariant opposite corners; no numerical solver."""
from symmetric_defects import EDGES,ker,orbit_reps,options
from itertools import combinations_with_replacement,product
from collections import Counter,defaultdict
from pathlib import Path
import argparse,json


def evaluate(mask,want=False):
    H,D=options(mask);n=len(H);bas=ker(H)
    # A set of ambient coordinates determines each row in the incidence kernel.
    inds=[next(k for k in range(n) if tuple(row[k] for row in bas)==tuple(int(a==b) for b in range(len(bas)))) for a in range(len(bas))]
    ij=list(combinations_with_replacement(inds,2))
    dot=lambda x:tuple(x[i]*x[j] for i,j in ij)
    good=[p for p in EDGES if p not in H and len(D[p])>1]
    partial={tuple(0 for _ in ij):[()]} if want else {tuple(0 for _ in ij):1}
    for p in good:
        nxt=defaultdict(list if want else int)
        for a,b in D[p]:
            d=dot(a)
            for v,t in partial.items():
                key=tuple(x+4*y for x,y in zip(v,d))
                if want:nxt[key].extend(s+((a,b),) for s in t)
                else:nxt[key]+=t
        partial=nxt
    count=0;resid=0;structures=[]
    sums={p:[(a,b,tuple(v+w for v,w in zip(a,b))) for a,b in D[p]] for p in H}
    order=sorted(range(n),key=lambda i:len(sums[H[i]]))
    assigned={}
    def joint(pos):
        if pos==n:
            yield tuple(assigned[i][:2] for i in range(n)),tuple(assigned[i][2] for i in range(n));return
        i=order[pos]
        for entry in sums[H[i]]:
            if any(entry[2][k]!=previous[2][i] for k,previous in assigned.items()):continue
            assigned[i]=entry
            yield from joint(pos+1)
            del assigned[i]
    for bad,mean in joint(0):
        resid+=1
        target=tuple(-14*mean[i][j]-sum(2*(a[i]*a[j]+b[i]*b[j]) for a,b in bad) for i,j in ij)
        if target not in partial:continue
        count+=len(partial[target]) if want else partial[target]
        if want:
            for g in partial[target]:
                rr=dict(zip(H,bad));rr.update(zip(good,g))
                for p in EDGES:
                    if p not in rr:rr[p]=D[p][0]
                structures.append(rr)
    return {"mask":mask,"coordinates":inds,"bad_symmetric_cases":resid,"good_gram_states":len(partial),
            "gram_assignments":count},structures


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("m",type=int,default=7,nargs="?");opt=ap.parse_args()
    result=[evaluate(r)[0] for r in orbit_reps(opt.m)]
    Path(__file__).with_name(f"fixed-root-{opt.m}-gram.json").write_text(json.dumps(result),encoding="utf-8")
    print(result)

