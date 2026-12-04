"""Check the equivariant corner matchings and all sign patterns in the endpoint contradiction."""
from itertools import permutations,product,combinations
v=list(product((-1,1),repeat=2))
bar=[v.index((-a,-b))for a,b in v]
chi=[a*b for a,b in v]
matches=[p for p in permutations(range(4)) if all(p[bar[i]]==bar[p[i]]for i in range(4))]
assert len(matches)==8
assert all(len({chi[i]*chi[p[i]] for i in range(4)})==1 for p in matches)
pairs=list(combinations(range(5),2))
for i,j in pairs:
    available=[(a,b)for a,b in pairs if i not in (a,b) and j not in (a,b)]
    assert len(available)==3 and 4*len(available)==12
    assert [set(range(5))-{a,b,i,j} for a,b in available].count(set())==0
for f in product((-1,1),repeat=6):
    parity=sum(f[k]*f[k+3]for k in range(3))
    assert 4*parity != -4*parity
print("8 equivariant matchings, 10 axis pairs, all 64 relative sign assignments excluded.")

