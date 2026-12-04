"""The finite secant calculation in Proposition 5.1."""
from collections import Counter
from itertools import combinations, product


def main():
    supports = {(1,2,3),(1,2,4),(1,3,5),(1,4,6),(1,5,6),
                (2,3,6),(2,4,5),(2,5,6),(3,4,5),(3,4,6)}
    H = {v for v in product(range(3), repeat=6)
         if tuple(j for j,x in enumerate(v,1) if x) in supports
         or (all(v) and v.count(2) % 2 == 0)}
    assert len(H) == 112
    secants = Counter(tuple((-a-b) % 3 for a,b in zip(x,y)) for x,y in combinations(H,2))
    assert H.isdisjoint(secants) and len(secants) == 617
    assert Counter(secants.values()) == {10:616,56:1}
    print("Hill secants verified on all 617 exterior points.")
