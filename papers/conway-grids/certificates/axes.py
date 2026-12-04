"""Label the six outer incidences of each of seven lines through the root."""

from collections import Counter
from itertools import product
import json

import linear_holonomy as h


def cover_list():
    cycles, words = h.triangles_with_odd_sign()
    for word, orbit_size in h.group_orbits(words):
        signs = h.edge_signs(word)
        basis = h.intercept_basis(word, signs)
        for coeffs in product(range(3), repeat=len(basis)):
            offsets = [sum(c*v[j] for c,v in zip(coeffs,basis)) % 3 for j in range(len(h.EDGES))]
            moves = h.all_transports(signs, offsets)
            # This is diagnostic. Every candidate is retained for the proof.
            assert h.idempotent_mod_two(moves)
            yield word, coeffs, moves


def star_choices(root_line, moves):
    ground = [p for p in range(7) if p != root_line]
    stars = [h.POINT_INDEX[tuple(sorted((p, root_line)))] for p in ground]
    constraints = []
    for e, support in enumerate(h.GROUND_PAIRS):
        if root_line in support:
            continue
        constraints.append([(j, moves[s, e]) for j, s in enumerate(stars) if (s, e) in moves])
    assignments = []
    for labels in product(range(3), repeat=6):
        for equation in constraints:
            if h.xor_sum(1 << perm[labels[j]] for j, perm in equation):
                break
        else:
            assignments.append(dict(zip(stars, labels)))
    return assignments


def consistent_labels(moves):
    choices = [star_choices(k, moves) for k in range(7)]
    order = sorted(range(7), key=lambda k:len(choices[k]))
    selected = {}
    def visit(index):
        if index == len(order):
            yield selected.copy()
            return
        k = order[index]
        for row in choices[k]:
            if any(row[h.POINT_INDEX[tuple(sorted((k,l)))]] ==
                   other[h.POINT_INDEX[tuple(sorted((k,l)))]]
                   for l, other in selected.items()):
                continue
            selected[k] = row
            yield from visit(index + 1)
            del selected[k]
    return choices, visit(0)


if __name__ == '__main__':
    results = []
    for word, coeffs, moves in cover_list():
        choices, consistent = consistent_labels(moves)
        counts = Counter()
        for labels in consistent:
            parity = [3-labels[a][i]-labels[b][i] for i,(a,b) in enumerate(h.GROUND_PAIRS)]
            straight = sum(moves[i,j][parity[i]] == parity[j] for i,j in h.EDGES)
            counts[straight] += 1
        results.append({'word':hex(word),'coefficients':coeffs,
                        'local_counts':[len(p) for p in choices],
                        'assignments_by_straight_edges':dict(counts)})
    print(json.dumps(results,indent=2))
