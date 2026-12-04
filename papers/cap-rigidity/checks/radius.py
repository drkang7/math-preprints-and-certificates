"""Check the deletion certificate against the published coordinates, with Python's standard library."""
import csv
import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from array import array
from pathlib import Path

from .geometry import COORD, DATA, THIRD, code, tableop

HERE = Path(__file__).resolve().parents[1] / "data"
RADIUS = 31


def read_gzip(name):
    with gzip.open(HERE / name, "rt", encoding="utf-8") as stream:
        return json.load(stream)


def coordinate_maps(old):
    maps = []
    for bits in (2, 4, 8, 16, 96, 160, 288):
        signs = tuple(2 if (bits >> i) & 1 else 1 for i in range(9))
        maps.append((tuple(range(9)), signs))
    for z, v, t, s in json.loads((HERE / "diagonal-stabilizer-transfer.json").read_text()):
        maps.append(((0, *z, *v), (t, 1, 1, 1, 1, s, 1, 1, 1)))
    transforms = []
    for perm, signs in maps:
        assert sorted(perm) == list(range(9)) and all(s in (1, 2) for s in signs)
        transform = array("H", (code(tuple(signs[i] * x[j] % 3 for i, j in enumerate(perm))) for x in COORD))
        assert len(set(transform)) == len(COORD) and {transform[j] for j in old} == set(old)
        transforms.append(transform)
    return transforms


def orbit(x, actions):
    found = {x}
    queue = [x]
    while queue:
        p = queue.pop()
        for action in actions:
            q = action[p]
            if q not in found:
                found.add(q)
                queue.append(q)
    return found


def deletion_cost(a, b):
    """Size of a minimum vertex cover of the union of two old-secant matchings."""
    neighbors = defaultdict(set)
    for u, v in itertools.chain(a, b):
        neighbors[u].add(v)
        neighbors[v].add(u)
    unknown = set(neighbors)
    total = 0
    while unknown:
        start = unknown.pop()
        stack = [start]
        vertices = 0
        is_cycle = True
        while stack:
            u = stack.pop()
            vertices += 1
            degree = len(neighbors[u])
            assert 1 <= degree <= 2
            is_cycle &= degree == 2
            for v in neighbors[u]:
                if v in unknown:
                    unknown.remove(v)
                    stack.append(v)
        assert not is_cycle or vertices % 2 == 0
        total += vertices // 2
    return total


def verify_edges(rows, pool, old):
    assert len(rows) == len(pool) and {x for x, a, b in rows} == pool
    used = set()
    for x, a, b in rows:
        assert 0 <= a < len(old) and 0 <= b < len(old) and a != b
        assert a not in used and b not in used
        assert tableop(old[a], old[b], THIRD) == x
        used.update((a, b))


def main():
    source = json.loads((DATA.parent / "sources.json").read_text(encoding="utf-8"))
    assert hashlib.sha256(DATA.read_bytes()).hexdigest() == source[DATA.name]["sha256"]
    with DATA.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        next(reader)
        pts = [code(tuple(map(int, row))) for row in reader]
    old = set(pts)
    assert len(pts) == len(old) == 1104
    secants = defaultdict(list)
    for i, j in itertools.combinations(range(len(pts)), 2):
        x = tableop(pts[i], pts[j], THIRD)
        assert x not in old
        secants[x].append((i, j))
    assert len(secants) + len(old) == len(COORD)
    low = {p for p, edges in secants.items() if len(edges) <= 16}
    verify_edges(read_gzip("radius-matching-16.json.gz"), low, pts)
    cert = read_gzip("radius-conditional.json.gz")
    assert cert["r"] == RADIUS
    eligible = {x: e for x, e in secants.items() if len(e) <= RADIUS}
    masks = {p: sum(1 << v for edge in edges for v in edge) for p, edges in eligible.items()}
    assert all(mask.bit_count() == 2 * len(eligible[x]) for x, mask in masks.items())
    actions = coordinate_maps(old)
    covered = set()
    max_pool = 0
    rediscovered = 0
    nrows = 0
    for x, orbit_count, rows in cert["rows"]:
        orbit_x = orbit(x, actions)
        assert len(orbit_x) == orbit_count and covered.isdisjoint(orbit_x)
        assert 16 < len(eligible[x]) and all(len(eligible[p]) == len(eligible[x]) for p in orbit_x)
        covered.update(orbit_x)
        pool = set()
        for y, ey in eligible.items():
            if len(ey) > len(eligible[x]):
                continue
            # A shared deleted endpoint can save at most one deletion.
            if len(ey) + len(eligible[x]) - (masks[y] & masks[x]).bit_count() > RADIUS:
                continue
            if deletion_cost(ey, eligible[x]) <= RADIUS:
                pool.add(y)
        assert x in pool
        verify_edges(rows, pool, pts)
        rediscovered += len(pool)
        max_pool = max(max_pool, len(pool))
        nrows += 1
    assert covered == set(eligible) - low
    assert (len(eligible), nrows, max_pool, rediscovered) == (9708, 48, 494, 6615)
    result = {"verified": True, "radius": RADIUS, "known_cap_size": len(old),
              "exterior_points": len(secants), "eligible_at_most_16": len(low),
              "eligible_at_most_31": len(eligible), "orbit_representatives": nrows,
              "largest_reconstructed_conditional_pool": max_pool, "conditional_rows_checked": rediscovered,
              "source_sha256": hashlib.sha256(DATA.read_bytes()).hexdigest()}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
