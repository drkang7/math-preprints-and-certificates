"""All three external squares for a tetrahedral defect graph. Standard library."""
from collections import Counter, defaultdict
from itertools import product
import json


def neg(value):
    return tuple(-x for x in value)


def add(left, right):
    return tuple(x + y for x, y in zip(left, right))


def certificate():
    values = [(a, b, -a - b) for a, b in product(range(-1, 3), repeat=2)
              if -1 <= -a - b <= 2]
    squares = []
    by_first = defaultdict(list)
    by_both = defaultdict(list)
    for a, b, c in product(values, repeat=3):
        d = neg(add(add(a, b), c))
        if d not in values:
            continue
        square = (add(a, b), add(a, c),
                  tuple(sum(row[j] ** 2 for row in (a, b, c, d)) for j in range(3)))
        squares.append(square)
        by_first[square[0]].append(square)
        by_both[square[:2]].append(square)
    count = 0
    norms_at_total_36 = Counter()
    for ab in squares:
        for ac in by_first[neg(ab[0])]:
            for bc in by_both[neg(ab[1]), neg(ac[1])]:
                count += 1
                norms = add(add(ab[2], ac[2]), bc[2])
                if sum(norms) == 36:
                    norms_at_total_36[tuple(sorted(norms))] += 1
    assert norms_at_total_36[12, 12, 12] == 0
    return {"row_types": len(values), "ordered_square_patterns": len(squares),
            "three_square_arrays_satisfying_all_margins": count,
            "norm_triples_at_total_36": {str(k): n for k, n in sorted(norms_at_total_36.items())},
            "arrays_with_required_column_norms": norms_at_total_36[12, 12, 12]}


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
