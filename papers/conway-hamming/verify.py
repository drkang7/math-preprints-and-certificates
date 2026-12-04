"""Check all deletion certificates and the 243-vertex example. Python standard library."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import json


def require(condition, message):
    if not condition:
        raise ValueError(message)


WORDS = list(product(range(3), repeat=3))
INDEX = {word: i for i, word in enumerate(WORDS)}


def distance(i, j):
    return sum(a != b for a, b in zip(WORDS[i], WORDS[j]))


def graph(vertices, edges):
    neighbors = {u: set() for u in vertices}
    for u, v in edges:
        require(u in neighbors and v in neighbors and u != v, "invalid edge")
        neighbors[u].add(v)
        neighbors[v].add(u)
    return neighbors


def demand(g, u, v):
    return 2 - int(v in g[u]) - len(g[u] & g[v])


def admissible(g):
    return all(demand(g, p, q) >= 0 for p, q in combinations(g, 2))


def images(holes):
    result = set()
    symbols = list(permutations(range(3)))
    for coordinate_order in symbols:
        for relabel in product(symbols, repeat=3):
            result.add(tuple(sorted(INDEX[tuple(relabel[j][WORDS[i][coordinate_order[j]]]
                                         for j in range(3))] for i in holes)))
    return result


def check_witness(g, root, chosen):
    chosen = tuple(chosen)
    require(root in g and root not in chosen and len(chosen) == len(set(chosen)), "invalid witness")
    require(all(y in g and demand(g, root, y) > 0 for y in chosen), "ineligible label")
    incidences = sum(demand(g, root, y) for y in chosen)
    possible_pairs = sum(demand(g, y, z) > 0 for y, z in combinations(chosen, 2))
    require(incidences - possible_pairs > 14 - len(g[root]), "inequality failed")


def check_deletions():
    records = json.loads(Path(__file__).with_name("deletions.json").read_text(encoding="utf-8"))
    all_holes = set()
    tested = 0
    table = []
    for rec in records:
        holes = tuple(rec["omit"])
        orbit = images(holes)
        require(len(holes) == len(set(holes)) == 3 and len(orbit) == rec["orbit"], "bad orbit")
        require(all_holes.isdisjoint(orbit), "overlapping orbits")
        all_holes.update(orbit)
        vertices = sorted(set(range(27)) - set(holes))
        pairs = list(combinations(vertices, 2))
        base = {p for p in pairs if distance(*p) == 1}
        # Adding more edges can only increase A^2 + A entrywise.
        possible = [p for p in pairs if p not in base and admissible(graph(vertices, base | {p}))]
        by_edges = {tuple(sorted(map(tuple, z["insert"]))): z for z in rec["certificates"]}
        require(len(by_edges) == len(rec["certificates"]), "duplicate graph certificate")
        checked = 0
        for size in range(len(possible) + 1):
            if 18 * (len(base) + size) > len(vertices) ** 2 + 27 * len(vertices):
                continue
            for extra in combinations(possible, size):
                g = graph(vertices, base | set(extra))
                if not admissible(g):
                    continue
                require(extra in by_edges, "missing induced supergraph")
                z = by_edges.pop(extra)
                check_witness(g, z["root"], z["set"])
                checked += 1
        require(not by_edges, "uncounted certificate")
        table.append([list(holes), len(orbit), len(possible), checked])
        tested += checked
    require(all_holes == set(combinations(range(27), 3)), "missing deleted triples")
    return {"deleted_triples": len(all_holes), "orbits": len(records),
            "remaining_induced_supergraphs": tested, "table": table}


def check_host():
    # Coefficients are in ascending degree, with X^5 = 1 + X + 2 X^2 + X^3.
    vectors = tuple(product(range(3), repeat=5))
    one = (1, 0, 0, 0, 0)
    c = one
    columns = []
    for _ in range(11):
        columns.append(c)
        a, b, d, e, top = c
        c = (top, (a+top)%3, (b+2*top)%3, (d+top)%3, e)
    require(c == one, "column cycle")
    add = lambda x, y: tuple((a+b)%3 for a, b in zip(x,y))
    neg = lambda x: tuple((-a)%3 for a in x)
    increments = set(columns) | {neg(x) for x in columns}
    require(len(increments) == 22, "valency")
    zero = (0,)*5
    syndromes = [zero, *increments]
    for u,v in combinations(columns,2):
        syndromes.extend(add(x,y) for x in (u,neg(u)) for y in (v,neg(v)))
    require(len(set(syndromes)) == len(syndromes) == 243, "Golay syndrome collision")
    neighbors = {x: {add(x,d) for d in increments} for x in vectors}
    counts = Counter((y in neighbors[x],len(neighbors[x] & neighbors[y]))
                     for x,y in combinations(vectors,2))
    require(counts == {(True,1):2673,(False,2):26730}, "bad common-neighbor counts")
    for a,b in combinations(range(27),2):
        x,y = WORDS[a]+(0,0), WORDS[b]+(0,0)
        require((y in neighbors[x]) == (distance(a,b)==1), "Hamming embedding")
    return {"vertices":len(vectors),"degree":len(increments),"adjacent_pairs":counts[True,1],
            "nonadjacent_pairs":counts[False,2],"induced_cube_pairs":351}


if __name__ == "__main__":
    from verify_larger import check
    print(json.dumps({"punctured_cube":check_deletions(),"minimum_host":check_host(),"larger":check()},indent=2))
