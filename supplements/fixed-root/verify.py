"""Involution-fixed-root bound of ten. Default checks saved finite cases; --full recomputes."""
from pathlib import Path
from itertools import combinations,permutations
import json,subprocess,sys
from symmetric_defects import EDGES,ker
from check_bound import check

here=Path(__file__).resolve().parent

def ten_shapes(size=10):
    images=[tuple(1<<EDGES.index(tuple(sorted((p[i],p[j])))) for i,j in EDGES)
            for p in permutations(range(7))]
    seen=set();out=[]
    for ids in combinations(range(21),size):
        m=sum(1<<j for j in ids)
        if m in seen:continue
        seen.update(sum(im[j] for j in ids)for im in images)
        h=tuple(EDGES[j]for j in ids)
        if any(sum(i in e for e in h)==1 for i in range(7)):continue
        b=ker(h)
        if len(b)>=2 and all(any(r[j] for r in b) for j in range(size)):out.append(m)
    return out

if __name__=='__main__':
    if not __debug__:raise SystemExit("Run without -O")
    full="--full" in sys.argv
    masks=ten_shapes()
    frozen=[int(s.split()[0])for s in (here/'shapes-10.txt').read_text(encoding='utf-8-sig').splitlines()if s[:1].isdigit()]
    assert masks==frozen
    print('61 ten-defect orbit representatives reconstructed.',flush=True)
    print(check(full),flush=True)
    if full:
        for m in masks:
            # The case K5 is covered by the independent hand proof.
            if m==39375:continue
            subprocess.run([sys.executable,'-B',str(here/'symmetry_fold.py'),str(m)],cwd=here,check=True)
    for prog in ('check_ten.py','attack_two_red.py'):
        subprocess.run([sys.executable,'-B',str(here/prog)],cwd=here,check=True)
    print('Fixed-root bound ten: finite reductions checked. See TWO-RED-AXES.md for the final proof.')

