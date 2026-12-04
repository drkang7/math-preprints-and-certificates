"""Parametrize the mean matrix by a symmetric bilinear form on the defect coordinate space."""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from pathlib import Path
import argparse,json,time
from symmetric_defects import EDGES,options,ker,orbit_reps,members


def run(mask,inspect=False,maxout=0):
    h,op=options(mask);n=len(h);B=ker(h);r=len(B)
    free=[next(i for i in range(n) if tuple(b[i] for b in B)==tuple(int(k==j) for j in range(r))) for k in range(r)]
    ix=list(combinations_with_replacement(range(r),2));di=[ix.index((i,i)) for i in range(r)]
    # Separate bad blocks by their complete means (twice the block average).
    bins=[]
    for p in h:
        v=defaultdict(list)
        for a,b in op[p]:v[tuple(x+y for x,y in zip(a,b))].append((a,b))
        bins.append(v)
    assigned={};ngood=0;nmean=0;live=[];good_total=Counter()
    def tensors(cs):
        d=tuple(cs[0][i]-cs[1][i] for i in free)
        return tuple(d[i]*d[j] for i,j in ix)
    def one():
        nonlocal ngood,nmean
        means=[tuple(sum(B[k][i]*assigned[k][j] for k in range(r)) for j in range(n)) for i in range(n)]
        if any(row not in m for row,m in zip(means,bins)):return
        assert all(row[free[j]]==assigned[j][i] for i,row in enumerate(means) for j in range(r))
        nmean+=1
        target=tuple(int(-14*assigned[i][free[j]]-sum(m[free[i]]*m[free[j]] for m in means)) for i,j in ix)
        if min(target[t] for t in di)<0:return
        choices={}
        for k,p in enumerate(h):choices[p]=bins[k][means[k]]
        choices.update((p,op[p]) for p in EDGES if p not in h)
        domains=sorted(choices,key=lambda p:len(choices[p]))
        entries=[[(tensors(x),x) for x in choices[p]] for p in domains]
        @lru_cache(None)
        def ways(k,t):
            if any(t[v]<0 for v in di):return 0
            if any(t[pos]*t[pos]>t[di[i]]*t[di[j]] for pos,(i,j) in enumerate(ix) if i!=j):return 0
            if k==len(domains):return int(not any(t))
            return sum(ways(k+1,tuple(v-a for v,a in zip(t,dt))) for dt,x in entries[k])
        num=ways(0,target)
        ngood+=num;good_total[num]+=1
        if inspect and num>0:
            from fold_local import local
            A={}
            def search(k,t):
                if maxout and len(live)>=maxout:return
                if k==len(domains):
                    if local(mask,A) is True:
                        live.append({str(p):v for p,v in A.items()})
                    return
                for dt,z in entries[k]:
                    nt=tuple(v-a for v,a in zip(t,dt))
                    if ways(k+1,nt):
                        A[domains[k]]=z;search(k+1,nt)
            search(0,target)
    def rec(k):
        if k==r:one();return
        for row in bins[free[k]]:
            if any(row[free[j]]!=a[free[k]] for j,a in assigned.items()):continue
            assigned[k]=row;rec(k+1);del assigned[k]
    rec(0)
    return {"mask":mask,"rank":r,"means":nmean,"gram":ngood,"local":len(live) if inspect else None,
            "local_solutions":live}


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("m",type=int);ap.add_argument("--mask",type=int,nargs="*")
    ap.add_argument("--local",action="store_true");ap.add_argument("--limit-solutions",type=int,default=0)
    o=ap.parse_args();base=Path(__file__).resolve().parent;seed=base/f"shapes-{o.m}.txt"
    masks=o.mask or ([int(s.split()[0]) for s in seed.read_text(encoding="utf-8-sig").splitlines() if s[:1].isdigit()] if seed.exists() else orbit_reps(o.m))
    for g in masks:
        st=time.monotonic();res=run(g,o.local,o.limit_solutions);res["time"]=round(time.monotonic()-st,3)
        (base/f"mean-{g}{'-local' if o.local else ''}.json").write_text(json.dumps(res,separators=(",",":")),encoding="utf-8")
        print({k:v for k,v in res.items() if k!="local_solutions"},flush=True)

