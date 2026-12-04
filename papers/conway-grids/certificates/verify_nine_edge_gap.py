"""Independent exhaustive checks for the terminal shapes of two short proofs."""

import json
from collections import Counter
from itertools import combinations, product


def seven_zero_vertices():
    # Two negative points, their two disjoint neighbour triples, and one
    # remaining zero point. Relabel both triples to fix the four neighbours of 8.
    first = (2, 3, 4)
    second = (5, 6, 7)
    fixed = [(0, x) for x in first] + [(1, x) for x in second]
    fixed += [(8, x) for x in (2, 3, 5, 6)]
    left_edges = [()] + [(edge,) for edge in combinations(first, 2)]
    right_edges = [()] + [(edge,) for edge in combinations(second, 2)]
    connector = list(product(first, second))
    count = Counter()
    for l, r, mask in product(left_edges, right_edges, range(1 << len(connector))):
        count["tested"] += 1
        edges = fixed + list(l) + list(r)
        edges.extend(e for i, e in enumerate(connector) if mask & (1 << i))
        rows = [0] * 9
        for a,b in edges:
            rows[a] |= 1 << b
            rows[b] |= 1 << a
        if [row.bit_count() for row in rows] != [3,3,4,4,4,4,4,4,4]:
            continue
        count["degree_correct"] += 1
        if all((rows[a] & rows[b]).bit_count() <= 2-((rows[a] >> b) & 1)
               for a,b in combinations(range(9),2)):
            count["codegree_survivors"] += 1
    assert count["tested"] == 8192
    assert count["degree_correct"] > 0 and count["codegree_survivors"] == 0
    return dict(count, codegree_survivors=count["codegree_survivors"])


def remaining_square_signs():
    points = list(product((0,1), repeat=2))
    candidates = []
    for values in product((-1,1), repeat=4):
        signs = dict(zip(points, values))
        if all(signs[a^1,b] + signs[a,b^1] == 0 for a,b in points):
            candidates.append(signs)
    assert len(candidates) == 4
    pairs = [(0,1),(0,2),(1,2)]
    survivors=0
    for choices in product(candidates, repeat=3):
        signed_sums = [0] * 3
        for (u,v), f in zip(pairs, choices):
            for (x,y), sign in f.items():
                if x == 0:
                    signed_sums[u] += sign
                if y == 0:
                    signed_sums[v] += sign
        if signed_sums == [0,0,0]:
            survivors += 1
    assert survivors == 0
    return {"per_square":len(candidates),"three_square_assignments":len(candidates)**3,
            "root_equation_survivors":survivors}


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    print(json.dumps({"nine_point_terminal_shapes":seven_zero_vertices(),
                      "rank_one_four_cycle":remaining_square_signs()},sort_keys=True))
