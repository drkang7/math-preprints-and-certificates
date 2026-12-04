"""CNF certificate generator and integer-only checker for good axis-pair patterns."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
import sys,json,gzip
from walsh_formula import Formula
from walsh_shapes import shapes
from symmetric_defects import EDGES
from walsh_rup import verify
here=Path(__file__).resolve().parent
def form(mask):
    f=Formula();good=[i for i in range(21)if mask>>i&1];t={}
    ds=lambda i,j: not set(EDGES[i])&set(EDGES[j])
    for i,j in combinations(good,2):
        if ds(i,j):
            a=f.new();t[i,j,0]=t[j,i,0]=a;t[i,j,1]=t[j,i,1]=-a
    for h in range(21):
        if h in good:continue
        for e in good:
            if ds(h,e):t[h,e,0]=f.new();t[h,e,1]=f.new()
    seen=set()
    for i in good:
        if i in seen:continue
        seen.add(i);todo=[i]
        while todo:
            u=todo.pop()
            for v in good:
                if v not in seen and ds(u,v):
                    f.add(-t[u,v,0]);todo.append(v);seen.add(v)
    def balanced(ts):
        f.bound([(z,1)for z in ts],len(ts)//2,len(ts)//2)
    for i in good:
        balanced([t[h,i,k] for h in range(21) if h not in good and ds(h,i) for k in (0,1)])
    for i,j in combinations(good,2):
        vals=[-f.equal(t[h,i,k],t[h,j,k]) for h in range(21)if ds(h,i) and ds(h,j) for k in (0,1)]
        if ds(i,j):
            for v in vals:f.add(f.equal(v,t[i,j,0]))
        else:balanced(vals)
    return f

@lru_cache(None)
def images():
    return [tuple(1<<EDGES.index(tuple(sorted((p[a],p[b])))) for a,b in EDGES) for p in permutations(range(7))]
@lru_cache(None)
def orbit(m):
    ids=[i for i in range(21) if m>>i&1]
    return {sum(p[i]for i in ids)for p in images()}
def grow(masks):
    return {s|(1<<i) for s in masks for i in range(21) if not s>>i&1}

def main(find=False,upto=9):
    if find:
        sys.path.insert(0,str(here.parents[3]/'.build'/'conway-solver-libs'))
        from pysat.solvers import Solver
    forbidden=set(); totals=[]; steps=0
    for k in range(3,upto+1):
        forbidden=grow(forbidden)
        fresh=survive=0
        for m in shapes(k):
            if m in forbidden:continue
            p=here/'walsh-proofs'/f'{k}-{m}.drup.gz'
            if find and not p.exists():
                f=form(m)
                with Solver(name='g4',bootstrap_with=f.clauses,with_proof=True)as so:
                    so.conf_budget(4000);ans=so.solve_limited()
                    if ans is False:
                        lines=so.get_proof()
                        if not lines or lines[-1]!='0':lines.append('0')
                        with gzip.open(p,'wt',encoding='ascii')as out:out.write('\n'.join(lines)+'\n')
            if p.exists():
                steps+=verify(form(m),p);forbidden.update(orbit(m));fresh+=1
            else:survive+=1
        totals.append([k,fresh,survive,len(forbidden)])
        print(totals[-1],steps,flush=True)
        if not survive:break
    if find:(here/'walsh-drup-result.json').write_text(json.dumps({'rows':totals,'rup':steps}),encoding='utf8')
    return totals,steps
if __name__=='__main__':main('--find' in sys.argv)

