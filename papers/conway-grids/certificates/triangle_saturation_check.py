"""Independent obstruction test for seven grid-complete lines at a point.

This program works directly with edge signs after fixing a spanning tree.
It checks every binary sign solution and never quotients by a ground-set
permutation. Only the Python standard library is used.
"""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations, product
import json


def s4_face_options():
    perms = list(permutations(range(4)))
    ident = perms[0]
    linear = {}
    for p in perms:
        lin = tuple(p[i] ^ p[0] for i in range(4))
        assert all(lin[x ^ y] == lin[x] ^ lin[y] for x in range(4) for y in range(4))
        linear[p] = lin
    targets = {
        tuple(tuple(sorted((i, i ^ d, i ^ e))) for i in range(4))
        for d, e in combinations_with_replacement((1, 2, 3), 2)
    }
    total = 0
    outcomes = Counter()
    for ps in combinations_with_replacement(perms, 3):
        rows = tuple(tuple(sorted(p[i] for p in ps)) for i in range(4))
        if rows not in targets:
            continue
        total += 1
        moves = [linear[p] for p in ps if linear[p] != ident]
        if moves:
            assert len(moves) == 2 and moves[0] == moves[1]
            assert all(moves[0][moves[0][i]] == i for i in range(4))
        outcomes[len(moves)] += 1
    assert total > 0 and len(targets) == 6
    return dict(outcomes)


V = [x for x in range(1 << 7) if x.bit_count() == 2]
E = [(x, y) for x, y in combinations(V, 2) if not x & y]
neighbors = {x: {y for y in V if not (x & y)} for x in V}
# A descending-order depth-first tree changes the normalization from the paper's code.
seen = {V[-1]}
tree = set()
stack = [V[-1]]
while stack:
    a = stack.pop()
    for b in sorted(neighbors[a], reverse=True):
        if b not in seen:
            seen.add(b)
            tree.add(tuple(sorted((a, b))))
            stack.append(b)
assert len(tree) == 20
not_tree = [e for e in E if e not in tree]
non_index = {e: i for i, e in enumerate(not_tree)}
triangles = [tri for tri in combinations(V, 3) if not (
    (tri[0] & tri[1]) | (tri[0] & tri[2]) | (tri[1] & tri[2])
)]
tri_on = {e: [t for t in triangles if e[0] in t and e[1] in t] for e in E}
sign_form = {
    tri: sum(1 << non_index[e] for e in combinations(tri, 2) if e in non_index)
    for tri in triangles
}


def binary_nullspace(rows, n):
    pivots = {}
    for row in rows:
        while row:
            bit = row & -row
            if bit not in pivots:
                pivots[bit] = row
                break
            row ^= pivots[bit]
    basis = []
    for j in range(n):
        bit = 1 << j
        if bit in pivots:
            continue
        vector = bit
        for pivot in sorted(pivots, reverse=True):
            if (pivots[pivot] & vector).bit_count() % 2:
                vector |= pivot
        assert all((row & vector).bit_count() % 2 == 0 for row in rows)
        basis.append(vector)
    return basis


def ternary_add(x, y):
    a, b = x
    c, d = y
    return ((a & ~(c | d)) | (c & ~(a | b)) | (b & d),
            (b & ~(c | d)) | (d & ~(a | b)) | (a & c))


def ternary_nullspace(rows, n):
    pivots = {}
    for original in rows:
        row = original
        while row[0] | row[1]:
            union = row[0] | row[1]
            bit = union & -union
            if row[1] & bit:
                row = row[::-1]
            if bit not in pivots:
                pivots[bit] = row
                break
            row = ternary_add(row, pivots[bit][::-1])
    basis = []
    for j in range(n):
        bit = 1 << j
        if bit in pivots:
            continue
        vector = (bit, 0)
        for pivot in sorted(pivots, reverse=True):
            a, b = pivots[pivot]
            c, d = vector
            inner = ((a & c).bit_count() + (b & d).bit_count()
                     - (a & d).bit_count() - (b & c).bit_count()) % 3
            if inner == 1:
                vector = (c, d | pivot)
            if inner == 2:
                vector = (c | pivot, d)
        for a, b in rows:
            c, d = vector
            assert ((a & c).bit_count()+(b & d).bit_count()
                    -(a & d).bit_count()-(b & c).bit_count()) % 3 == 0
        basis.append(vector)
    return basis


def ternary_basis(negative):
    fixed = min(negative) if negative else None
    variables = {e: i for i, e in enumerate(e for e in not_tree if e != fixed)}

    def loop_intercept(walk):
        v = (0, 0)
        for x, y in zip(walk, (*walk[1:], walk[0])):
            e = tuple(sorted((x, y)))
            negative_edge = e in negative
            if negative_edge:
                v = v[::-1]
            if e in variables:
                bit = 1 << variables[e]
                add = (bit, 0) if x < y or negative_edge else (0, bit)
                v = ternary_add(v, add)
        return v

    def odd(t):
        return sum(e in negative for e in combinations(t, 2)) % 2 == 1

    rows = [loop_intercept(t) for t in triangles if not odd(t)]
    for (x, y), faces in tri_on.items():
        odd_faces = [t for t in faces if odd(t)]
        assert len(odd_faces) in (0, 2)
        if odd_faces:
            thirds = [next(z for z in face if z not in (x, y)) for face in odd_faces]
            first, second = [loop_intercept((x, y, z)) for z in thirds]
            rows.append(ternary_add(first, second[::-1]))
    result = ternary_nullspace(rows, len(variables))
    return [{edge: int(bool(ones & (1 << i))) + 2 * int(bool(twos & (1 << i)))
             for edge, i in variables.items()} for ones, twos in result]


def odd_cover_has_star_collision(negative):
    # With zero intercept every map is x -> +/- x, so the zero labeling
    # survives on every line. Two lines with no other local choices obstruct
    # the requirement that their coordinate axes at their common block differ.
    forced_zero_lines = 0
    for axis in range(7):
        star = [x for x in V if x & (1 << axis)]
        equations = []
        for x in V:
            if x & (1 << axis):
                continue
            form = [(i, -1 if tuple(sorted((s, x))) in negative else 1)
                    for i, s in enumerate(star) if x in neighbors[s]]
            assert len(form) == 4
            equations.append(form)
        has_nonzero = False
        for row in product(range(3), repeat=6):
            if not any(row):
                continue
            for form in equations:
                mask = 0
                for i, sign in form:
                    mask ^= 1 << ((sign * row[i]) % 3)
                if mask:
                    break
            else:
                has_nonzero = True
                break
        if not has_nonzero:
            forced_zero_lines += 1
            if forced_zero_lines == 2:
                return True
    return False


def flat_paths(basis):
    def offset(x, y, multiple):
        value = basis.get(tuple(sorted((x, y))), 0)
        return multiple * (value if x < y else -value)

    totals = []
    for multiple in (1, 2):
        counts = Counter()
        for x, y in combinations(V, 2):
            if not x & y:
                continue
            path_types = Counter(
                (offset(x, z, multiple) + offset(z, y, multiple)) % 3
                for z in neighbors[x] & neighbors[y]
            )
            counts[tuple(sorted(path_types.values()))] += 1
        assert counts == {(2, 2, 2): 105}
        totals.append(counts[(2,2,2)])
    return totals


def main():
    binary_rows = []
    for faces in tri_on.values():
        first, second, third = faces
        binary_rows.append(sign_form[first] ^ sign_form[second] ^ sign_form[third])
    basis = binary_nullspace(binary_rows, len(not_tree))
    assert len(basis) == 8
    histogram = Counter()
    killed = 0
    sign_vectors = [0]
    for vector in basis:
        sign_vectors.extend(x ^ vector for x in sign_vectors.copy())
    assert len(set(sign_vectors)) == 256
    for signs in sign_vectors:
        negative = {edge for edge, index in non_index.items() if signs & (1 << index)}
        face_weight = sum((v & signs).bit_count() % 2 for v in sign_form.values())
        offsets = ternary_basis(negative)
        histogram[(face_weight, len(offsets))] += 1
        if signs:
            assert not offsets
            assert odd_cover_has_star_collision(negative)
            killed += 1
        else:
            assert len(offsets) == 1
            flat_pairs = flat_paths(offsets[0])
    return {
        "S4_unordered_face_factorizations_by_nonidentity_projections": s4_face_options(),
        "tree_gauge_binary_dimension": len(basis),
        "all_sign_choices_by_odd_faces_and_ternary_nullity": {
            str(k): v for k, v in sorted(histogram.items())
        },
        "nonzero_sign_choices_rejected_by_two_forced_axes": killed,
        "intersecting_pairs_with_two_paths_of_each_C3_type": flat_pairs,
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    print(json.dumps(main(), sort_keys=True))
