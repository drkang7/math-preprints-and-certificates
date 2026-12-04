"""Factor the final folded tests by exact permutations of the seven axis labels."""
from itertools import permutations
from array import array
from pathlib import Path
import sys,json,time
from symmetric_defects import EDGES,options
import fold_local
from symmetric_means import run

def main(mask):
    start=time.monotonic();h,domains=options(mask)
    edge_index={p:i for i,p in enumerate(EDGES)}
    patterns=sorted({r for v in domains.values() for rr in v for r in rr})
    rid={r:i for i,r in enumerate(patterns)}
    permutations_data=[]
    for perm in permutations(range(7)):
        image=tuple(tuple(sorted((perm[a],perm[b]))) for a,b in EDGES)
        if {image[edge_index[p]] for p in h}!=set(h):continue
        imageh=tuple(h.index(image[edge_index[p]]) for p in h)
        inverse=tuple(imageh.index(j) for j in range(len(h)))
        rmap=[rid[tuple(r[i]for i in inverse)] for r in patterns]
        back=[image.index(p)for p in EDGES]
        permutations_data.append((back,rmap))
    cache=set(); other=fold_local.local; tests=0
    def wrapped(mask0,a):
        nonlocal tests
        ids=[sorted((rid[u],rid[v])) for u,v in (a[p] for p in EDGES)]
        key=array('H',(z for row in ids for z in row)).tobytes()
        if key in cache:return False
        res=other(mask0,a)
        tests+=1
        if res is True:return True
        if len(cache)>450000:cache.clear()
        for back,rmap in permutations_data:
            pair=array('H')
            for i in back:
                c,d=rmap[ids[i][0]],rmap[ids[i][1]]
                pair.extend((min(c,d),max(c,d)))
            cache.add(pair.tobytes())
        return False
    fold_local.local=wrapped
    res=run(mask,True,1);res.update(symmetry_order=len(permutations_data),distinct_local_tests=tests,elapsed=round(time.monotonic()-start,3))
    p=Path(__file__).with_name(f"symmetry-{mask}.json")
    p.write_text(json.dumps(res,separators=(',',':')),encoding='utf8')
    print({k:v for k,v in res.items()if k!="local_solutions"},flush=True)
if __name__=='__main__':main(int(sys.argv[1]))

