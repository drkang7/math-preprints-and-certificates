"""Finite sign and principal-minor tests for two families of five prisms."""
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd


def nonnegative(matrix):
    # For a positive pivot, the scaled Schur complement has the same sign test.
    while matrix:
        if any(row[i] < 0 for i, row in enumerate(matrix)):
            return False
        i = next((i for i, r in enumerate(matrix) if r[i]), None)
        if i is None:
            return not any(x for row in matrix for x in row)
        ids = [j for j in range(len(matrix)) if j != i]
        new = [[matrix[i][i]*matrix[j][k]-matrix[j][i]*matrix[i][k]
                for k in ids] for j in ids]
        factor = gcd(*(x for row in new for x in row)) if new else 1
        matrix = [[x//factor for x in row] for row in new] if factor > 1 else new
    return True


def support_representatives(m):
    subsets = [mask for mask in range(32) if mask.bit_count() >= 2]
    maps = []
    for p in permutations(range(5)):
        maps.append({s: sum(1 << p[j] for j in range(5) if s >> j & 1) for s in subsets})
    seen = set()
    for rows in combinations_with_replacement(subsets, 5):
        if sum(s.bit_count() for s in rows) != m or rows in seen:
            continue
        if any(sum(s >> j & 1 for s in rows) < 2 for j in range(5)):
            continue
        for image in maps:
            seen.add(tuple(sorted(image[s] for s in rows)))
        yield rows


def signed_solutions(rows):
    def append(chosen):
        i = len(chosen)
        if i == 5:
            yield tuple(chosen)
            return
        magnitudes = [1 if rows[i] >> j & 1 else 3 for j in range(5)]
        for tail in product((1,-1), repeat=4) if i else [(1,)*4]:
            row = tuple(x*y for x, y in zip((1,)+tail, magnitudes))
            a = chosen + [row]
            gram = [[36*int(k == l)-sum(x*y for x, y in zip(r, t))
                     for l, t in enumerate(a)] for k, r in enumerate(a)]
            if nonnegative(gram):
                yield from append(a)
    yield from append([])


def compatible_tight_rows(s):
    tight = [i for i, row in enumerate(s) if sum(abs(x) == 1 for x in row) == 2]
    signs = {}
    for i, j in combinations(tight, 2):
        vals = {0}
        for a, b in zip(s[i], s[j]):
            t = a*b
            terms = (7*t,-t) if abs(t) == 1 else (5*t//3,)
            vals = {x+y for x in vals for y in terms}
        signs[i,j] = set((-1,1)) & {-x for x in vals}
    return any(all(e[i]*e[j] in vals for (i,j), vals in signs.items())
               for e in product((-1,1), repeat=5))


def verify():
    result = []
    for m in (10,11):
        n_shapes = n_signs = survivors = 0
        for rows in support_representatives(m):
            n_shapes += 1
            for s in signed_solutions(rows):
                n_signs += 1
                survivors += int(compatible_tight_rows(s) and compatible_tight_rows(tuple(zip(*s))))
        result.append((m,n_shapes,n_signs,survivors))
    assert result == [(10,2,2,0),(11,7,10,0)]
    return result


if __name__ == "__main__":
    print(verify())

