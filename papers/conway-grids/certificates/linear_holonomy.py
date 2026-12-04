"""Project a 4-lift of KG(7,2) to the permutations of the three pairings.

An unoriented macro edge is traversed from its smaller to its larger index
when its stored affine map x |-> s*x+b is used. All affine arithmetic is
over F_3. A triangle is an increasing triple of disjoint ground pairs.
"""

from collections import Counter, deque
from itertools import combinations, product
import json
from pathlib import Path


GROUND_PAIRS = list(combinations(range(7), 2))
POINT_INDEX = {p: i for i, p in enumerate(GROUND_PAIRS)}
EDGES = [(i, j) for i, j in combinations(range(21), 2)
         if set(GROUND_PAIRS[i]).isdisjoint(GROUND_PAIRS[j])]
EDGE_INDEX = {e: k for k, e in enumerate(EDGES)}
TRIANGLES = [t for t in combinations(range(21), 3)
             if all(p in EDGE_INDEX for p in combinations(t, 2))]
TRIANGLE_INDEX = {t: k for k, t in enumerate(TRIANGLES)}
INCIDENT = [[k for k, t in enumerate(TRIANGLES) if i in t and j in t]
            for i, j in EDGES]
TRIANGLE_EDGES = [[EDGE_INDEX[p] for p in combinations(t, 2)] for t in TRIANGLES]


def xor_sum(values):
    result = 0
    for value in values:
        result ^= value
    return result


def pivot_binary(rows):
    pivots = {}
    for value in rows:
        while value and (p := value.bit_length() - 1) in pivots:
            value ^= pivots[p]
        if value:
            pivots[value.bit_length() - 1] = value
    return pivots


def null_binary(rows, n):
    pivots = pivot_binary(rows)
    vectors = []
    for j in range(n):
        if j in pivots:
            continue
        vector = 1 << j
        for p, row in sorted(pivots.items()):
            if (vector & row).bit_count() % 2:
                vector |= 1 << p
        vectors.append(vector)
    return vectors


def span_binary(basis):
    word = 0
    yield word
    for i in range(1, 1 << len(basis)):
        word ^= basis[(i & -i).bit_length() - 1]
        yield word


def triangles_with_odd_sign():
    """Triangle signs are simultaneously binary cycles and coboundaries."""
    boundary = [sum(1 << k for k in inc) for inc in INCIDENT]
    cycles = null_binary(boundary, len(TRIANGLES))
    gram = [sum(((x & y).bit_count() % 2) << i for i, y in enumerate(cycles))
            for x in cycles]
    radical = null_binary(gram, len(cycles))
    bicycle = [xor_sum(x for i, x in enumerate(cycles) if (z >> i) & 1)
               for z in radical]
    return cycles, list(span_binary(bicycle))


def group_orbits(words):
    """Generate S7 by adjacent ground transpositions, with no orbit assumption."""
    triangle_maps = []
    for i in range(6):
        perm = list(range(7))
        perm[i], perm[i + 1] = perm[i + 1], perm[i]
        vertex_map = [POINT_INDEX[tuple(sorted((perm[a], perm[b])))] for a, b in GROUND_PAIRS]
        triangle_maps.append([TRIANGLE_INDEX[tuple(sorted(vertex_map[a] for a in t))]
                              for t in TRIANGLES])
    remaining = set(words)
    representatives = []
    while remaining:
        seed = min(remaining)
        orbit, todo = {seed}, [seed]
        for word in todo:
            for mapping in triangle_maps:
                image = sum(1 << k for j, k in enumerate(mapping) if (word >> j) & 1)
                if image not in orbit:
                    orbit.add(image)
                    todo.append(image)
        assert orbit <= remaining
        remaining.difference_update(orbit)
        representatives.append((seed, len(orbit)))
    return representatives


def spanning_tree():
    found = {0}
    queue = deque([0])
    edges = []
    while queue:
        i = queue.popleft()
        for j in range(21):
            pair = tuple(sorted((i, j)))
            if j in found or pair not in EDGE_INDEX:
                continue
            edges.append(EDGE_INDEX[pair])
            found.add(j)
            queue.append(j)
    assert len(edges) == 20
    return edges


TREE = spanning_tree()


def edge_signs(word):
    # RHS is kept in bit zero, so the high-pivot convention eliminates variables first.
    rows = [sum(1 << (j + 1) for j in edges) | ((word >> t) & 1)
            for t, edges in enumerate(TRIANGLE_EDGES)]
    rows.extend(1 << (j + 1) for j in TREE)
    pivots = pivot_binary(rows)
    assert 0 not in pivots and len(pivots) == len(EDGES)
    vector = 1
    for i, row in sorted(pivots.items()):
        if (vector & row).bit_count() % 2:
            vector |= 1 << i
    return [1 if (vector >> (j + 1)) & 1 == 0 else -1 for j in range(len(EDGES))]


def ternary_kernel(rows, n):
    pivots = {}
    for row in rows:
        coefficients = [v % 3 for v in row]
        for p in reversed(range(n)):
            lead = coefficients[p]
            if not lead:
                continue
            if p not in pivots:
                pivots[p] = [(lead * v) % 3 for v in coefficients]
                break
            coefficients = [(a - lead*b) % 3 for a, b in zip(coefficients, pivots[p])]
    basis = []
    for j in range(n):
        if j in pivots:
            continue
        v = [0] * n
        v[j] = 1
        for p, row in sorted(pivots.items()):
            v[p] = -sum(a*b for a, b in zip(row, v)) % 3
        assert all(sum(a*b for a, b in zip(row, v)) % 3 == 0 for row in rows)
        basis.append(v)
    return basis


def intercept_form(t, base, signs):
    b, c = [v for v in t if v != base]
    direction = ((base, b), (b, c), (c, base))
    result = [0] * len(EDGES)
    later_sign = 1
    for i, j in reversed(direction):
        idx = EDGE_INDEX[tuple(sorted((i, j)))]
        result[idx] = later_sign * (1 if i < j else -signs[idx])
        later_sign *= signs[idx]
    return result


def intercept_basis(word, signs):
    rows = []
    for t, tri in enumerate(TRIANGLES):
        if not ((word >> t) & 1):
            rows.append(intercept_form(tri, tri[0], signs))
    for idx, face_ids in enumerate(INCIDENT):
        odd = [t for t in face_ids if (word >> t) & 1]
        assert len(odd) in (0, 2)
        if odd:
            i, _ = EDGES[idx]
            a, b = (intercept_form(TRIANGLES[t], i, signs) for t in odd)
            rows.append([v-w for v, w in zip(a, b)])
    # Residual gauge after normalizing tree translations is a global translation.
    fixed = list(TREE)
    if -1 in signs:
        fixed.append(signs.index(-1))
    for j in fixed:
        row = [0] * len(EDGES)
        row[j] = 1
        rows.append(row)
    return ternary_kernel(rows, len(EDGES))


def all_transports(signs, params):
    moves = {}
    for (i, j), s, b in zip(EDGES, signs, params):
        moves[i, j] = tuple((s*x + b) % 3 for x in range(3))
        moves[j, i] = tuple((s*(x-b)) % 3 for x in range(3))
    return moves


def idempotent_mod_two(moves):
    # Nontrivial-pairing representation. The unsigned 3-lift must be a binary projection.
    neighbors = [0] * 63
    for (i, j), perm in moves.items():
        for k, dest in enumerate(perm):
            neighbors[3*i + k] |= 1 << (3*j + dest)
    for i, row in enumerate(neighbors):
        if xor_sum(neighbors[t] for t in range(63) if (row >> t) & 1) != neighbors[i]:
            return False
    return True


def classify():
    cycles, words = triangles_with_odd_sign()
    result = {'faces': [len(GROUND_PAIRS),len(EDGES),len(TRIANGLES)],
              'cycle_dimension': len(cycles), 'bicycle_weights': dict(Counter(x.bit_count() for x in words)),
              'orbits': []}
    for word, size in group_orbits(words):
        signs = edge_signs(word)
        basis = intercept_basis(word, signs)
        record = {'weight': word.bit_count(), 'representative': hex(word), 'orbit_size': size,
                  'free_ternary_parameters': len(basis)}
        accepted = []
        for coeffs in product(range(3), repeat=len(basis)):
            offsets = [sum(c*v[j] for c,v in zip(coeffs,basis)) % 3 for j in range(len(EDGES))]
            if idempotent_mod_two(all_transports(signs, offsets)):
                accepted.append(list(coeffs))
        record['passing_binary_projection'] = accepted
        result['orbits'].append(record)
    return result


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    answer = classify()
    print(json.dumps(answer, indent=2))
