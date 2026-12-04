"""Verify the two local inequalities and the endpoint of the 114-grid proof."""

from itertools import combinations, combinations_with_replacement, product
import json


DEGREES = (0, 1, 2, 3, 4, 6)


def binom2(n):
    return n * (n - 1) // 2


def admissible(degrees):
    return (all(d in DEGREES for d in degrees) and
            sum(degrees) % 2 == 0 and sum(degrees) <= 30 and degrees.count(6) <= 2)


def passes_degree_bounds(degrees):
    descending = sorted(degrees, reverse=True)
    for k in range(1, 8):
        total = sum(descending[:k])
        capacity = k * (k - 1) + sum(min(x, k) for x in descending[k:])
        if total > capacity:
            return False
    return True


def differences(degrees, covers):
    e = sum(degrees) // 2
    red = degrees.count(6)
    disjoint = binom2(e) - sum(binom2(d) for d in degrees)
    weight = 4 * (disjoint - 5*e + 35)
    weight += sum(max(0, 2-d) * (12-2*d) for d in degrees)
    first = weight - 16*(2-red)
    second = 316 + 9*weight - 460*red + 604*int(red==2) - 412*covers[0] - 96*covers[1]
    return first, second


def local_checks():
    ordinary = 0
    partitions = 0
    admissible_partitions = 0
    margins = []
    for degrees in combinations_with_replacement(DEGREES, 7):
        if admissible(degrees) and passes_degree_bounds(degrees):
            margins.append(differences(degrees, (0, 0, 0)))
            ordinary += 1
    for both, first, second, neither in product(range(6), repeat=4):
        if both + first + second + neither != 5:
            continue
        partitions += 1
        edges = {(0, 1)}
        for j in range(5):
            if j < both + first:
                edges.add((0, j+2))
            if j < both or both+first <= j < both+first+second:
                edges.add((1, j+2))
        degrees = tuple(sum(v in edge for edge in edges) for v in range(7))
        if not admissible(degrees):
            continue
        covers = [0, 0, 0]
        for i, j in edges:
            by_degrees = degrees[i] + degrees[j] == len(edges) + 1
            by_intersection = all(i in edge or j in edge for edge in edges)
            assert by_degrees == by_intersection
            if by_intersection:
                covers[int(degrees[i]==6)+int(degrees[j]==6)] += 1
        admissible_partitions += 1
        margins.append(differences(degrees, covers))
    first_min = min(a for a, _ in margins)
    second_min = min(b for _, b in margins)
    assert partitions == 56 and first_min >= 0 and second_min >= 0
    return {'degree_sequences': ordinary, 'cover_partitions': partitions,
            'admitted_cover_partitions': admissible_partitions,
            'least_margins': [first_min, second_min]}


def grid_cells():
    points = tuple(product(range(3), repeat=2))
    rows = [{p for p in points if p[0]==i} for i in range(3)]
    cols = [{p for p in points if p[1]==i} for i in range(3)]
    independent = [set(t) for t in combinations(points, 3)
                   if len({i for i,j in t})==3 and len({j for i,j in t})==3]
    assert len(independent)==6
    assert all(s & line for s in independent for line in rows+cols)
    types = {}
    for a in range(4):
        for b in range(a, 4):
            counts = [0, 0, 0]
            uncovered = []
            for i, j in points:
                red_axes = int(i<a) + int(j<b)
                if a > int(i<a) and b > int(j<b):
                    counts[red_axes] += 1
                else:
                    uncovered.append((i,j))
            if a+b<=3:
                assert 412*counts[0]+96*counts[1] >= 604*a*b
                types[f'{a}+{b}'] = counts
            elif (a,b)==(1,3):
                assert set(uncovered)==rows[0]
            else:
                assert not uncovered
    return types


def endpoint():
    for m in range(7):
        possible = [R for R in range(67) if 4*R>=264-21*m]
        assert min(possible)>=35
        assert all(1380*R>316*99+2268*m for R in possible)
    assert 4158-18*114==2106
    return {'excluded_from_121': list(range(115,122)), 'percolating_pairs_at_least': 2106}


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O to execute the assertions.')
    print(json.dumps({'local': local_checks(), 'light_grids': grid_cells(), 'endpoint': endpoint()},
                     sort_keys=True))
