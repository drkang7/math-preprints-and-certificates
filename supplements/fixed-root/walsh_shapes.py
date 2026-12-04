"""Classify signed necessary conditions by unlabelled graphs of good axis pairs."""
from itertools import combinations,permutations
from pathlib import Path
import json
from symmetric_defects import EDGES

def shapes(size):
    ix={e:i for i,e in enumerate(EDGES)}
    images=[tuple(1<<ix[tuple(sorted((p[i],p[j])))]for i,j in EDGES)for p in permutations(range(7))]
    seen=set();out=[]
    for ids in combinations(range(21),size):
        v=sum(1<<j for j in ids)
        if v in seen:continue
        seen.update(sum(im[j]for j in ids)for im in images)
        out.append(v)
    return out

if __name__=='__main__':
    from walsh_endpoint import search
    from collections import Counter
    for size in range(7,11):
        vals={m:search(((1<<21)-1)^m)for m in shapes(size)}
        Path(__file__).with_name(f'walsh-good-{size}.json').write_text(json.dumps(vals),encoding='utf8')
        print(size,len(vals),Counter(vals.values()),flush=True)

