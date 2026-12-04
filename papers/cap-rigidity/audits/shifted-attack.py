"""Rebuild the translation tests in a separate ternary encoding and attack single-site errors."""
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import csv
import json


def digit_table(dimension):
    return [tuple((i // (3**j)) % 3 for j in range(dimension))
            for i in range(3**dimension)]


def encode(x):
    return sum(v * 3**j for j, v in enumerate(x))


def add(x, y):
    return tuple((a + b) % 3 for a, b in zip(x, y))


def third(x, y):
    return tuple((-a - b) % 3 for a, b in zip(x, y))


def bit_members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def main():
    paper = Path(__file__).resolve().parents[1]
    with (paper / 'data/cap1104.csv').open(newline='', encoding='utf-8') as stream:
        rows = csv.reader(stream)
        next(rows)
        source = [tuple(map(int, row)) for row in rows]
    cells = {}
    for p in source:
        cells.setdefault(p[1:5], set()).add((p[0],) + p[5:])
    assert sum(map(len, cells.values())) == 1104
    points = digit_table(5)
    table = [[encode(add(x, y)) for y in points] for x in points]
    universe = (1 << 243) - 1
    templates = []
    for j in range(4):
        a = tuple(int(i != j) for i in range(4))
        templates.append(sum(1 << encode(v) for v in cells[a]))
    center = sum(1 << encode(v) for v in cells[(1, 0, 0, 0)])

    def plus(a, b):
        result = 0
        for x in bit_members(a):
            row = table[x]
            for y in bit_members(b):
                result |= 1 << row[y]
        return result

    counts = Counter()
    for i, j, k in product(range(4), repeat=3):
        summation = plus(plus(templates[i], templates[j]), templates[k])
        assert (universe ^ summation) == int(len({i, j, k}) == 3)
        counts["translated_triple_sums"] += 1
    first_two = plus(templates[0], templates[1])
    for shape in templates[:2]:
        for p in bit_members(shape):
            assert plus(first_two, shape ^ (1 << p)) == universe
            counts['one_deletion_sums'] += 1
    for shape in templates:
        assert max((shape & plus(center, 1 << k)).bit_count() for k in range(243)) == 8
        counts['translated_intersection_tests'] += 243

    def shift(z):
        # This map has both a nonzero linear part and a nonzero constant.
        return tuple((j + 1 + z[j % 4] + 2*z[(j+1) % 4]) % 3 for j in range(5))

    moved = [(z + add(v, shift(z))) for z in cells for v in cells[z]]
    assert len(moved) == len(set(moved)) == 1104
    assert len({shift(z) for z in cells}) > 8
    old = set(moved)
    for x, y in combinations(moved, 2):
        assert third(x, y) not in old
        counts['sheared_pairs'] += 1

    # Each single-address alteration is independently required to introduce a line.
    perturb = (1, 0, 0, 0, 0)
    all_lines = [(a, b, c) for a, b, c in combinations(sorted(cells), 3) if third(a, b) == c]
    assert len(all_lines) == 112
    witnesses = {}
    for target in cells:
        found = None
        changed = {add(x, perturb) for x in cells[target]}
        for line in all_lines:
            if target not in line:
                continue
            a, b = (t for t in line if t != target)
            for x, y in product(cells[a], cells[b]):
                z = third(x, y)
                if z in changed:
                    assert z not in cells[target]
                    found = [a+x, b+y, target+z]
                    break
            if found:
                break
        assert found and third(found[0], found[1]) == found[2], target
        witnesses[str(target)] = found
    counts['one_address_perturbations_rejected'] = len(witnesses)
    output = {'counts': dict(counts), 'witnesses': witnesses}
    (paper/'audits'/'shifted-attack.json').write_text(json.dumps(output, separators=(',', ':'))+'\n',
                                                      encoding='utf-8')
    print(dict(counts))


if __name__ == '__main__':
    main()

