"""Independent labeling of all 32 signed three-coordinate addresses."""
from collections import Counter
from itertools import combinations, product
from .independent_templates import V, read, third


def independent_sets(vertices, neighbors, minimum):
    largest = []

    def visit(chosen, candidates):
        if chosen.bit_count() >= minimum:
            largest.append(chosen)
        while chosen.bit_count() + candidates.bit_count() >= minimum and candidates:
            vertex = candidates & -candidates
            candidates ^= vertex
            index = vertex.bit_length() - 1
            visit(chosen | vertex, candidates & ~neighbors[index])

    visit(0, (1 << len(vertices)) - 1)
    return largest


def graph_checks():
    addresses = [a for a in product(range(3), repeat=4) if sum(bool(c) for c in a) == 3]
    indices = {a: i for i, a in enumerate(addresses)}
    neighbors = [0] * len(addresses)
    equalities = []
    for i, j in combinations(range(len(addresses)), 2):
        point = tuple((-x-y) % 3 for x, y in zip(addresses[i], addresses[j]))
        if point in indices:
            neighbors[i] |= 1 << j
            neighbors[j] |= 1 << i
        elif sum(bool(x) for x in point) == 1:
            equalities.append((i, j))
    assert len(equalities) == 48 and all(mask.bit_count() == 12 for mask in neighbors)
    conference = [(0, 1, 1, 1), (-1, 0, 1, -1), (-1, -1, 0, 1), (-1, 1, -1, 0)]
    partition = []
    for sign in product((1, -1), repeat=4):
        if sign.count(-1) % 2:
            continue
        clique = [indices[tuple(s*x % 3 for s, x in zip(sign, row))] for row in conference]
        assert all(neighbors[i] >> j & 1 for i, j in combinations(clique, 2))
        partition.extend(clique)
    assert sorted(partition) == list(range(32))
    large = independent_sets(addresses, neighbors, minimum=8)
    assert Counter(mask.bit_count() for mask in large) == {8: 24}
    forced = {mask for mask in large if all((mask >> i & 1) == (mask >> j & 1) for i, j in equalities)}
    expected = {sum(1 << i for i, point in enumerate(addresses) if point[j] == 0) for j in range(4)}
    assert forced == expected
    return len(large), len(forced)


def mixed_hole_checks():
    # Multipliers are in units of 1/96. A line type is the sorted multiset
    # of degrees of its three vertices in the hypergraph of all hole lines.
    recipes = {
        48: {(4, 4, 4): 24},
        59: {(2, 2, 21): 28, (2, 7, 7): 68, (6, 11, 11): 32,
             (7, 7, 21): 10, (7, 11, 11): 6, (11, 11, 13): 8},
        49: {(4, 7, 7): 24, (7, 7, 9): 11, (7, 7, 20): 4, (9, 9, 20): 8}
    }
    center, shapes = read()
    all_points = set(range(len(V)))
    statistics = []
    for i, j in combinations(range(4), 2):
        hole = all_points - {third[x][y] for x in shapes[i] for y in shapes[j]}
        lines = [(u, v, third[u][v]) for u, v in combinations(sorted(hole), 2)
                 if third[u][v] in hole and third[u][v] > v]
        degree = Counter(point for line in lines for point in line)
        weight = Counter()
        for line in lines:
            signature = tuple(sorted(degree[point] for point in line))
            multiplier = recipes[len(hole)].get(signature, 0)
            for point in line:
                weight[point] += multiplier
        assert all(weight[point] == 96 for point in hole)
        statistics.append((len(hole), len(lines), 2*len(hole)//3))
    assert statistics == [(48, 64, 32), (59, 165, 39), (59, 165, 39),
                          (59, 165, 39), (59, 165, 39), (49, 116, 32)]
    return statistics


def main():
    print("Independent labels:", graph_checks(), "large and forced color classes;",
          "mixed hole (points, lines, cap bound)", mixed_hole_checks(), flush=True)
    center, shapes = read()
    assert center | {third[u][v] for u, v in combinations(center, 2)} == set(range(len(V)))
    outcomes = Counter()
    for template in shapes[2:]:
        for deleted in sorted(template):
            shape = template - {deleted}
            hole = set(range(len(V))) - {third[x][y] for x in shape for y in shape}
            lines = [(i, j, third[i][j]) for i, j in combinations(sorted(hole), 2)
                     if third[i][j] > j and third[i][j] in hole]
            for offset in range(len(V)):
                available = lines.copy()
                used = set()
                while available:
                    degrees = Counter(x for line in available for x in line)
                    def key(line):
                        return (sum(degrees[x] for x in line),
                                tuple(sorted((x-offset) % len(V) for x in line)))
                    best = min(available, key=key)
                    assert used.isdisjoint(best)
                    used.update(best)
                    available = [line for line in available if used.isdisjoint(line)]
                if len(hole)-len(used)//3 <= 42:
                    break
            assert len(hole)-len(used)//3 <= 42
            outcomes[len(hole), len(used) // 3] += 1
    assert outcomes == {(57, 16): 16, (59, 17): 32}
    print("Independently trimmed templates: disjoint line counts", dict(outcomes), flush=True)


if __name__ == "__main__":
    main()

