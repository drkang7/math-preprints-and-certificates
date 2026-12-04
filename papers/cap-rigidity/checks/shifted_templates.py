"""Exact sumsets and affine translations for the four five-dimensional templates."""
from itertools import combinations, combinations_with_replacement, product

from .independent_templates import V, index, read, third


def sumset(left, right, addition):
    return {addition[x][y] for x in left for y in right}


def main():
    center, shapes = read()
    universe = set(range(len(V)))
    negation = [index[tuple(-a % 3 for a in x)] for x in V]
    addition = [[negation[value] for value in row] for row in third]

    pair_sums = {(i, j): sumset(shapes[i], shapes[j], addition)
                 for i, j in combinations_with_replacement(range(4), 2)}
    complete = 0
    punctured = 0
    for i, j, k in combinations_with_replacement(range(4), 3):
        triple = sumset(pair_sums[i, j], shapes[k], addition)
        if len({i, j, k}) == 3:
            assert universe - triple == {index[(0, 0, 0, 0, 0)]}
            punctured += 1
        else:
            assert triple == universe
            complete += 1

    deletions = 0
    for large in shapes[:2]:
        for removed in large:
            triple = sumset(pair_sums[0, 1], large - {removed}, addition)
            assert triple == universe
            deletions += 1
    maximum = [max(sum(addition[p][b] in center for p in shape) for b in universe)
               for shape in shapes]
    assert (complete, punctured, deletions, maximum) == (16, 4, 50, [8, 8, 8, 8])

    addresses = [a for a in product(range(3), repeat=4) if sum(bool(t) for t in a) in (1, 3)]
    lines = [line for line in combinations(addresses, 3)
             if all(sum(column) % 3 == 0 for column in zip(*line))]
    counts = {}
    for line in lines:
        units = [a for a in line if sum(bool(t) for t in a) == 1]
        regular = [a for a in line if a not in units]
        missing = [a.index(0) for a in regular]
        if units:
            assert len(units) == 1 and len(missing) == 2 and missing[0] == missing[1]
            assert units[0][missing[0]] == 0
            type_key = (units[0], missing[0])
        else:
            assert len(set(missing)) == 3
            type_key = tuple(sorted(missing))
        counts[type_key] = counts.get(type_key, 0) + 1
    assert len(lines) == 112
    for y in addresses:
        if sum(bool(t) for t in y) == 1:
            for j, coordinate in enumerate(y):
                if coordinate == 0:
                    assert counts[(y, j)] == 2
    for support_triple in combinations(range(4), 3):
        assert counts[support_triple] == 16

    print("Independently translated regular addresses:", len(lines), "lines,",
          complete, "full sums,", punctured, "sums missing only zero,",
          deletions, "full one-deletion sums, maximal translate intersections", maximum,
          flush=True)


if __name__ == "__main__":
    main()

