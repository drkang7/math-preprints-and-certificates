"""Verify complete coverage outside the complete-five-axes case."""
from itertools import combinations
from pathlib import Path
import json
here=Path(__file__).resolve().parent
mask5=sum(1<<i for i,(a,b) in enumerate(combinations(range(7),2)) if a<5 and b<5)
assert mask5==39375
masks=[int(l.split()[0])for l in (here/'shapes-10.txt').read_text(encoding='utf-8-sig').splitlines()if l[:1].isdigit()]
certified={}
for m in masks:
    if m==mask5: continue
    for fn in (f'symmetry-{m}.json',f'mean-{m}-local.json',f'mean-{m}.json'):
        f=here/fn
        if not f.exists():continue
        result=json.loads(f.read_text())
        if result['gram']==0 or result['local']==0:
            certified[m]=result['gram'];break
assert len(set(masks))==61 and set(certified)==set(masks)-{mask5}
assert sum(certified.values())==219137
print('All 60 non-K5 shapes eliminated; 219137 surviving intermediate Gram assignments.')

