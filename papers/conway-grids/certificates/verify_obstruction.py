"""Small, deterministic certificate for the local-grid obstruction, Python 3.10+."""

from collections import Counter
from itertools import combinations, permutations, product
import json

import linear_holonomy as h
from axes import cover_list, star_choices


PERM4 = list(permutations(range(4)))
ID = tuple(range(4))
DIAGONALS = [tuple(x ^ d for x in range(4)) for d in (1, 2, 3)]


def on_directions(p):
    # Every permutation of four points is affine over the two-dimensional binary space.
    u = tuple((p[d] ^ p[0]) - 1 for d in (1, 2, 3))
    assert all(p[x ^ d] ^ p[x] == u[d-1] + 1 for x in range(4) for d in (1, 2, 3))
    return u


def audit_faces():
    """Exhaust the local four-point permutation matrices, not their projection."""
    projections = {p:on_directions(p) for p in PERM4}
    count = 0
    for a, b in product(DIAGONALS, repeat=2):
        budget = [Counter((x,a[x],b[x])) for x in range(4)]
        for p in PERM4:
            for q in PERM4:
                left = [budget[x]-Counter((p[x],q[x])) for x in range(4)]
                if any(sum(row.values()) != 1 for row in left):
                    continue
                r = tuple(next(iter(row)) for row in left)
                if r not in projections:
                    continue
                image = [projections[t] for t in (p,q,r)]
                nontrivial = [t for t in image if t != (0,1,2)]
                assert (not nontrivial or
                        (len(nontrivial) == 2 and nontrivial[0] == nontrivial[1]
                         and all(nontrivial[0][nontrivial[0][i]] == i for i in range(3))))
                count += 1
    return count


def pair_obstruction(moves):
    e, f = h.POINT_INDEX[(0,1)], h.POINT_INDEX[(0,2)]
    paths = [tuple(moves[g,f][moves[e,g][x]] for x in range(3))
             for g in range(21) if (e,g) in moves and (g,f) in moves]
    groups = Counter(paths)
    assert sorted(groups.values()) == [2,2,2]
    assert all(len({p[i] for p in groups}) == 3 for i in range(3))
    # Independent cross-check on the original four points. Lifts of each induced
    # permutation differ by translations. Each required matrix has entries 1 or 2,
    # with the lower entries determined by equality of the two shared sign bits.
    maps = [[p for p in PERM4 if on_directions(p) == route] for route in paths]
    assert all(len(row) == 4 for row in maps)
    def bit(axis, x):
        return (axis & x).bit_count() % 2
    allowed = {tuple(2-int(bit(a,x)^bit(b,y) == phase) for x in range(4) for y in range(4))
               for a,b in product((1,2,3), repeat=2) for phase in (0,1)}
    count = 0
    for lift in product(*maps):
        entries = [0]*16
        for perm in lift:
            for x,y in enumerate(perm):
                entries[4*x+y] += 1
        assert tuple(entries) not in allowed
        count += 1
    return {'path_multiplicities':sorted(groups.values()),'systems_tested':count,
            'target_matrices':len(allowed)}


def verify():
    local = audit_faces()
    cycles, words = h.triangles_with_odd_sign()
    reps = h.group_orbits(words)
    assert (len(cycles),len(words)) == (20,256)
    assert sorted((w.bit_count(),n) for w,n in reps) == [(0,1),(48,105),(56,30),(56,120)]
    results = []
    for word, coeffs, moves in cover_list():
        record = {'syndrome':hex(word), 'parameters':list(coeffs)}
        if not word and any(coeffs):
            record['intersection_obstruction'] = pair_obstruction(moves)
        else:
            choices = [star_choices(k,moves) for k in range(7)]
            if word:
                forced = [k for k, options in enumerate(choices) if len(options) == 1
                          and set(options[0].values()) == {0}]
                assert len(forced) >= 2
                record['ground_lines_forced_to_identical_axis'] = forced
            else:
                assert all(len(options)==3 and all(len(set(v.values()))==1 for v in options)
                           for options in choices)
                record['contradiction'] = 'seven pairwise distinct constant axes, three available'
            record['local_choice_counts'] = [len(options) for options in choices]
        results.append(record)
    assert len(results) == 6
    return {'four_point_face_identities':local,'binary_cycles':len(cycles),
            'bicycles':len(words),'syndrome_orbits':len(reps),'cover_tests':results,
            'conclusion':'no root at which every pair of lines spans a 3 by 3 grid'}


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O.')
    print(json.dumps(verify(),indent=2))
