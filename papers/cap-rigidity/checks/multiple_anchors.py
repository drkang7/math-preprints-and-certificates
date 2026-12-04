"""Verify the radius-35 conditional matching tree with integer geometry.

Absent candidates must fail an independently computed geometric obstruction.
The certificate supplies disjoint secants at the leaves, never a list of
candidates the checker is permitted to discard without a proof.
"""
import csv
import gzip
import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

from .geometry import COORD, DATA, THIRD, code, tableop
from .radius import coordinate_maps, deletion_cost, orbit, verify_edges


RADIUS = 35
DATA_DIR = Path(__file__).resolve().parents[1] / "data"


def pair_matchings(left, right):
    """Find disjoint old edges on the paths and even cycles of two secant colors."""
    graph = defaultdict(set)
    for u, v in itertools.chain(left, right):
        graph[u].add(v)
        graph[v].add(u)
    unseen = set(graph)
    components = []
    while unseen:
        start = min(unseen)
        seen = {start}
        stack = [start]
        unseen.remove(start)
        while stack:
            for v in graph[stack.pop()]:
                if v in unseen:
                    unseen.remove(v)
                    seen.add(v)
                    stack.append(v)
        endpoints = sorted(v for v in seen if len(graph[v]) == 1)
        path = [endpoints[0] if endpoints else min(seen)]
        visited = set(path)
        while unused := graph[path[-1]] - visited:
            vertex = min(unused)
            visited.add(vertex)
            path.append(vertex)
        assert visited == seen
        components.append((path, not endpoints))

    samples = set()
    for split, rotation in itertools.product(range(7), range(2)):
        covered = 0
        n_edges = 0
        for path, cycle in components:
            vertices = path
            if cycle and rotation:
                vertices = path[1:] + path[:1]
            if not cycle and len(path) % 2:
                # An unmatched even-indexed vertex separates two even paths.
                omit = 2 * ((split * (len(path) // 2)) // 6)
                vertices = path[:omit] + path[omit + 1:]
            for u, v in zip(vertices[::2], vertices[1::2]):
                assert v in graph[u]
                endpoints = (1 << u) | (1 << v)
                assert not covered & endpoints
                covered |= endpoints
                n_edges += 1
        samples.add((covered, n_edges))
    return tuple(samples)


def read_coordinates():
    digest = hashlib.sha256(DATA.read_bytes()).hexdigest()
    assert digest == '5a5077411a9123d4e013c3f808bc159649e2acaeac153d271eba54c7617bd791'
    with DATA.open(newline='', encoding='utf-8') as stream:
        rows = csv.reader(stream)
        next(rows)
        old = [code(tuple(map(int, row))) for row in rows]
    assert len(set(old)) == len(old) == 1104
    return old


def eligible_secants(old, radius):
    old_set = set(old)
    outside = defaultdict(list)
    for i, j in itertools.combinations(range(len(old)), 2):
        p = tableop(old[i], old[j], THIRD)
        assert p not in old_set
        outside[p].append((i, j))
    assert len(outside) + len(old) == len(COORD)
    return {p: edges for p, edges in outside.items() if len(edges) <= radius}


def read_gzip(name):
    with gzip.open(DATA_DIR / name, 'rt', encoding='utf-8') as stream:
        return json.load(stream)


def main():
    radius = RADIUS
    old = read_coordinates()
    secants = eligible_secants(old, radius)
    eligible = set(secants)
    degrees = {p: len(edges) for p, edges in secants.items()}
    low = {p for p in eligible if degrees[p] <= 16}
    verify_edges(read_gzip('radius-matching-16.json.gz'), low, old)
    cert = read_gzip('radius-multiple.json.gz')
    assert cert['r'] == radius and cert['three_anchors'] and not cert['anchor_singletons']

    edge_masks = {p: tuple((1 << i) | (1 << j) for i, j in edges) for p, edges in secants.items()}
    endpoints = {p: sum(bits) for p, bits in edge_masks.items()}
    assert all(mask.bit_count() == 2 * degrees[p] for p, mask in endpoints.items())
    maps = coordinate_maps(set(old))
    domains = []
    for rows in cert.pop('matchings'):
        points = frozenset(p for p, i, j in rows)
        assert points <= eligible
        verify_edges(rows, points, old)
        domains.append(points)

    seen_orbits = set()
    tested = set()
    cover_cache = {}
    matching_cache = {}
    count = Counter()

    def pair_possible(x, y):
        total = degrees[x] + degrees[y]
        if total <= radius:
            return True
        if total - (endpoints[x] & endpoints[y]).bit_count() > radius:
            return False
        key = (min(x, y), max(x, y))
        if key not in cover_cache:
            cover_cache[key] = deletion_cost(secants[x], secants[y]) <= radius
        return cover_cache[key]

    def exclusions_witnessed(p, anchors):
        for x, y in itertools.combinations(anchors, 2):
            if tableop(x, y, THIRD) == p:
                count['collinear'] += 1
                return True
        for x, y in itertools.combinations(anchors, 2):
            key = (min(x, y), max(x, y))
            if key not in matching_cache:
                matching_cache[key] = pair_matchings(secants[x], secants[y])
            for occupied, size in matching_cache[key]:
                still_needed = radius + 1 - size
                for edge in edge_masks[p]:
                    if not occupied & edge:
                        still_needed -= 1
                        if still_needed <= 0:
                            count['disjoint'] += 1
                            return True
        return False

    def check_leaf(index, possible, anchors):
        assert 0 <= index < len(domains)
        tested.add(index)
        domain = domains[index]
        assert set(anchors) <= domain
        for p in possible - domain:
            assert exclusions_witnessed(p, anchors), (anchors, p)

    for record in cert['rows']:
        x = record['x']
        orbit_x = orbit(x, maps)
        assert len(orbit_x) == record['orbit'] and seen_orbits.isdisjoint(orbit_x)
        assert degrees[x] > 16 and all(degrees[q] == degrees[x] for q in orbit_x)
        seen_orbits.update(orbit_x)
        primary = {q for q in eligible if degrees[q] <= degrees[x] and pair_possible(x, q)}
        if 'matching' in record:
            index = record['matching']
            assert 0 <= index < len(domains) and primary <= domains[index]
            tested.add(index)
            count['one'] += 1
            continue

        second = dict(record['second'])
        assert len(second) == len(record['second']) and set(second) == primary - {x}
        count['two_roots'] += 1
        for y, child in second.items():
            possible = {q for q in primary if degrees[q] <= degrees[y] and pair_possible(y, q)} | {x, y}
            count['two_cases'] += 1
            if isinstance(child, int):
                check_leaf(child, possible, (x, y))
                continue
            third = dict(child['third'])
            assert len(third) == len(child['third']) and set(third) <= possible - {x, y}
            third_pool = set(third) | {x, y}
            for q in possible - third_pool:
                assert exclusions_witnessed(q, (x, y)), (x, y, q)
            for z, index in third.items():
                assert tableop(x, y, THIRD) != z
                remaining = {q for q in third_pool if degrees[q] <= degrees[z] and pair_possible(z, q)}
                check_leaf(index, remaining | {x, y, z}, (x, y, z))
                count['three_cases'] += 1

    assert seen_orbits == eligible - low and tested == set(range(len(domains)))
    summary = {
        'radius': radius, 'eligible': len(eligible), 'orbits': len(cert['rows']),
        'matchings': len(domains), 'matched_edges': sum(map(len, domains)),
        'largest_pool': max(map(len, domains)), **dict(count)
    }
    print('Multiple-anchor deletions:', summary, flush=True)
    return summary
