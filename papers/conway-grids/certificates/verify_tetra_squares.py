"""Independent Walsh-coordinate check for the three outside squares of K4."""

from itertools import product
import json


def scalar_vectors():
    vectors = set()
    for axis in product(range(-2, 3), repeat=3):
        remaining = 12 - 2 * sum(a*a for a in axis)
        if remaining < 0:
            continue
        for check in product(range(-3, 4), repeat=3):
            if sum(q*q for q in check) != remaining:
                continue
            entries = []
            for i, j, k in ((0,1,0), (1,2,1), (2,0,2)):
                for s,t in product((1,-1), repeat=2):
                    numerator = axis[i]*s - axis[j]*t + check[k]*s*t
                    if numerator % 2 or not -2 <= numerator <= 4:
                        break
                    entries.append(numerator // 2)
                else:
                    continue
                break
            if len(entries)==12:
                assert sum(x*x for x in entries)==12
                assert all(sum(entries[i:i+4])==0 for i in (0,4,8))
                assert tuple(entries) not in vectors
                vectors.add(tuple(entries))
    return vectors


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    vectors=scalar_vectors()
    hits=0
    for u,v in product(vectors,repeat=2):
        if tuple(-a-b for a,b in zip(u,v)) in vectors:
            hits+=1
    assert hits==0
    print(json.dumps({"one_column_integer_Walsh_vectors":len(vectors),
                      "ordered_two_column_tests":len(vectors)**2,
                      "three_column_zero_sum_solutions":hits},sort_keys=True))
