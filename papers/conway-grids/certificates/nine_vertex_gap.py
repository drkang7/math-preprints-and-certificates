"""Enumerate possible 9-point, 17-edge induced graphs after the norm-14 lemma."""
from collections import Counter
from itertools import combinations
import json


def induced_candidates():
    # 0,1 are the two degree-three vertices. Their neighbor triples in the
    # induced graph are disjoint. 8 is the remaining degree-four vertex.
    a, b = (2,3,4), (5,6,7)
    edges = [(0,i) for i in a] + [(1,i) for i in b]
    # Instead of scanning all 11-subsets, grow neutral adjacency lists in order.
    target = [3]*6+[4]
    rows = [0]*9
    for x,y in edges:
        rows[x] |= 1<<y
        rows[y] |= 1<<x
    counters = Counter()
    examples = []

    def grow(i, remaining):
        if i == 9:
            counters['degree_patterns'] += 1
            for p,q in combinations(range(9),2):
                count = (rows[p]&rows[q]).bit_count()
                bound = 1 if rows[p]>>q & 1 else 2
                if count > bound:
                    return
            counters['common_neighbor_feasible'] += 1
            examples.append(list(rows))
            return
        available = [j for j in range(i+1,9) if remaining[j-2]]
        for nb in combinations(available,remaining[i-2]):
            residual = remaining.copy()
            residual[i-2] = 0
            for j in nb:
                residual[j-2] -= 1
                rows[i] |= 1<<j
                rows[j] |= 1<<i
            if all(residual[j-2] <= 8-i-1 for j in range(i+1,9)):
                grow(i+1,residual)
            for j in nb:
                rows[i] ^= 1<<j
                rows[j] ^= 1<<i
    grow(2,target)
    return dict(counters),examples


if __name__ == '__main__':
    counts, examples = induced_candidates()
    print(json.dumps({'counts':counts,'first_graph':examples[:1]},indent=2))
