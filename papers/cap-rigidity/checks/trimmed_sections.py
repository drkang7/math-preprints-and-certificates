"""Exclude a 45-cap in the two exceptional four-deletion types by hyperplane sections."""
from collections import Counter
from itertools import combinations, permutations, product

from .independent_templates import V, index, read, third


def signed_plane_maps():
    plane_maps = list(product(permutations(range(2)), product((1, 2), repeat=2)))
    for swap, (p, a), (q, b) in product(range(2), plane_maps, plane_maps):
        def transform(x):
            u, v = x[1:3], x[3:]
            if swap:
                u, v = v, u
            return ((x[0] * (2 if swap else 1) % 3,) +
                    tuple(u[j]*sign % 3 for j, sign in zip(p, a)) +
                    tuple(v[j]*sign % 3 for j, sign in zip(q, b)))
        f = tuple(index[transform(x)] for x in V)
        assert len(set(f)) == len(V)
        yield f


def sections_incompatible(hole, normals, profiles):
    lines = [(i, j, third[i][j]) for i, j in combinations(sorted(hole), 2)
             if third[i][j] > j and third[i][j] in hole]
    for plane in normals:
        bounds = []
        for k in range(3):
            size = sum(plane[x] == k for x in hole)
            available = [line for line in lines if plane[line[0]] == plane[line[1]] == k]
            used = set()
            while available:
                counts = Counter(x for line in available for x in line)
                picked = min(available, key=lambda line: (sum(counts[x] for x in line), line))
                used.update(picked)
                available = [line for line in available if used.isdisjoint(line)]
            bounds.append(size-len(used)//3)
        if all(any(a > b for a, b in zip(option, bounds)) for option in profiles):
            return True
    return False


def main():
    _, templates = read()
    universe = set(range(243))
    normals = [n for n in V if next((x for x in n if x), 0) == 1]
    planes = [tuple(sum(a*b for a, b in zip(n, x)) % 3 for x in V) for n in normals]
    profiles = [(15, 15, 15), (9, 18, 18), (18, 9, 18), (18, 18, 9)]
    assert len(planes) == 121
    maps = list(signed_plane_maps())
    report = []
    for i in (0, 2):
        template = templates[i]
        assert any({f[x] for x in template} == templates[i+1] for f in maps)
        group = [f for f in maps if {f[x] for x in template} == template]
        assert len(group) == 64
        for d in (2, 4):
            todo = set(combinations(sorted(template), d))
            remaining = len(todo)
            checked = 0
            while todo:
                removed = min(todo)
                orbit = {tuple(sorted(f[z] for z in removed)) for f in group}
                assert orbit <= todo
                todo -= orbit
                left = template-set(removed)
                right = left if d == 2 else template
                hole = universe - {third[a][b] for a in left for b in right}
                assert sections_incompatible(hole, planes, profiles)
                checked += 1
            report.append((len(template), d, remaining, checked))
    assert report == [(25, 2, 300, 15), (25, 4, 12650, 304),
                      (24, 2, 276, 15), (24, 4, 10626, 262)]
    print("Four deletions and 45-cap sections:", report, flush=True)


if __name__ == "__main__":
    main()

