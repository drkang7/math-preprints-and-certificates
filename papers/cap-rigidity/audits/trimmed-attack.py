"""Independent, unreduced four-deletion audit using little-endian coordinates and bitsets."""
from collections import Counter
from functools import reduce
from itertools import combinations
from operator import or_
from pathlib import Path
import csv
import json

POINTS = [tuple(i//(3**j) % 3 for j in range(5)) for i in range(243)]


def encode(x):
    return sum(a*(3**j) for j, a in enumerate(x))


THIRD = [[encode(tuple((-u-v) % 3 for u, v in zip(x, y))) for y in POINTS] for x in POINTS]
FULL = (1 << 243)-1
TARGET = [(15, 15, 15), (9, 18, 18), (18, 9, 18), (18, 18, 9)]
PLANES = [[sum(1 << i for i, x in enumerate(POINTS) if sum(a*b for a, b in zip(x, n)) % 3 == k)
           for k in range(3)] for n in POINTS if next((a for a in n if a), None) == 1]


def match_bound(section):
    pts = [i for i in range(243) if section >> i & 1]
    edges = [(a, b, THIRD[a][b]) for a, b in combinations(pts, 2)
             if THIRD[a][b] > b and section >> THIRD[a][b] & 1]
    covered = set()
    while edges:
        deg = Counter(x for e in edges for x in e)
        chosen = min(edges, key=lambda e: (sum(deg[x] for x in e), e))
        assert covered.isdisjoint(chosen)
        covered.update(chosen)
        edges = [e for e in edges if covered.isdisjoint(e)]
    return len(pts)-len(covered)//3


def excludes(bounds):
    return all(any(a > b for a, b in zip(case, bounds)) for case in TARGET)


def reject(hole):
    intersections = [tuple(plane & hole for plane in row) for row in PLANES]
    for sections in intersections:
        if excludes(tuple(s.bit_count() for s in sections)):
            return "raw_sizes"
    for sections in intersections:
        if excludes(tuple(match_bound(s) for s in sections)):
            return "line_packing"
    raise AssertionError("A four-deletion domain passed the independent section test")


def main():
    paper = Path(__file__).resolve().parents[1]
    with (paper/'data'/'cap1104.csv').open(newline='', encoding='utf-8') as stream:
        rows = csv.reader(stream)
        next(rows)
        source = [tuple(map(int, row)) for row in rows]
    output = []
    for j in range(4):
        address = tuple(int(i != j) for i in range(4))
        template = {encode((p[0],)+p[5:]) for p in source if p[1:5] == address}
        fixed_rows = {a: sum(1 << THIRD[a][b] for b in template) for a in template}
        for order in (2, 4):
            counts = Counter()
            for removed in combinations(sorted(template), order):
                s = template - set(removed)
                if order == 4:
                    forbidden = reduce(or_, (fixed_rows[a] for a in s), 0)
                else:
                    forbidden = reduce(or_, (sum(1 << THIRD[a][b] for b in s) for a in s), 0)
                counts[reject(FULL ^ forbidden)] += 1
            output.append({'template': j, 'order': order, **counts})
    assert sum(v.get('raw_sizes', 0)+v.get('line_packing', 0) for v in output) == 47704
    (paper/'audits'/'trimmed-attack.json').write_text(json.dumps(output, indent=2)+'\n', encoding='utf-8')
    print(output)


if __name__ == '__main__':
    main()

