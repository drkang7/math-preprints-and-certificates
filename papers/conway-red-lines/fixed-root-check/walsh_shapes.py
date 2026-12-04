"""Represent sets of root-axis pairs modulo all permutations of seven axes."""
from itertools import combinations,permutations

EDGES=tuple(combinations(range(7),2))

def shapes(size):
    ix={e:i for i,e in enumerate(EDGES)}
    images=[tuple(1<<ix[tuple(sorted((p[i],p[j])))] for i,j in EDGES)
            for p in permutations(range(7))]
    seen=set()
    representatives=[]
    for indices in combinations(range(21),size):
        mask=sum(1<<j for j in indices)
        if mask in seen:
            continue
        seen.update(sum(p[j] for j in indices) for p in images)
        representatives.append(mask)
    return representatives

