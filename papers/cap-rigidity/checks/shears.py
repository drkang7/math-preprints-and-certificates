"""Check every rectangular shear using prefix pruning and arbitrary-precision integer point sets."""
import itertools
import json

from .fibers import K, ki, plus


def category(z):
    return 0 if sum(v != 0 for v in z) == 1 else 1 + z.index(0)


def profile_orbits(carriers, groups, assignments, fixed):
    group_id = {s: i for i, s in enumerate(groups)}
    fixed_profile = []
    for j in range(5):
        z = next(v for v in carriers if category(v) == j)
        fixed_profile.append(group_id[frozenset(ki[p[4:]] for p in fixed if p[:4] == z)])
    for z in carriers:
        assert frozenset(ki[p[4:]] for p in fixed if p[:4] == z) == groups[fixed_profile[category(z)]]
    profiles = set()
    for scheme in assignments:
        p = tuple(next(c for z, c in zip(carriers, scheme) if category(z) == j) for j in range(5))
        assert all(c == p[category(z)] for z, c in zip(carriers, scheme))
        profiles.add(p)
    assert len(profiles) == 144
    actions = set()
    for perm in itertools.permutations(range(4)):
        for sign in itertools.product((1, 2), repeat=4):
            f = tuple(ki[tuple(s*x[j] % 3 for s, j in zip(sign, perm))] for x in K)
            action = tuple(group_id[frozenset(f[x] for x in g)] for g in groups)
            image = [action[c] for c in fixed_profile]
            if image[0] != fixed_profile[0] or set(image[1:]) != set(fixed_profile[1:]):
                continue
            pos = tuple(image.index(c) for c in fixed_profile)
            assert pos[0] == 0 and set(pos) == set(range(5))
            actions.add((pos, action))
    assert len(actions) == 8
    remaining = profiles.copy()
    reps = []
    while remaining:
        p = min(remaining)
        orbit = {tuple(action[p[j]] for j in pos) for pos, action in actions}
        assert p in orbit and orbit <= remaining
        remaining -= orbit
        reps.append((p, len(orbit)))
    assert len(reps) == 34 and sum(n for p, n in reps) == 144
    return reps


def main(context):
    carriers, groups, assignments, masks, fixed = context
    reps = profile_orbits(carriers, groups, assignments, fixed)
    add = [[ki[plus(a,b)] for b in K] for a in K]
    neg = [ki[tuple(-v % 3 for v in a)] for a in K]
    canonical = [i for i, g in enumerate(K) if not any(g) or next(v for v in g if v) == 1]
    assert len(canonical) == 41
    full = (1 << 6561) - 1
    group_masks = []
    for stride in (1, 3, 9, 27):
        zero = sum(1 << x for x in range(6561) if (x // stride) % 3 == 0)
        group_masks.append((stride, zero, full ^ zero))
    translated = {}
    def shifts(address, color):
        key = (address, color)
        if key not in translated:
            values = [masks[key]]
            # The forbidden points translate by minus the shift on the opposite layer.
            for stride, zero, positive in group_masks:
                def down(m):
                    return ((m & positive) >> stride) | ((m & zero) << (2*stride))
                once = list(map(down, values))
                values = values + once + list(map(down, once))
            assert len(values) == 81
            translated[key] = values
        return translated[key]
    by_level = [[] for _ in range(4)]
    for i, z in enumerate(carriers):
        by_level[max(j for j, d in enumerate(z) if d)].append((i,z))
    passed = [0]*4
    tested = [0]*4
    outcomes = []
    for rep, orbit_size in reps:
        scheme = [rep[category(z)] for z in carriers]
        layers = [shifts(i, c) for i,c in enumerate(scheme)]
        def visit(cols, possibilities):
            level = len(cols)
            updates = []
            for i, z in by_level[level]:
                q = 0
                for u, c in zip(z, cols):
                    if u:
                        q = add[q][c if u == 1 else neg[c]]
                updates.append((layers[i],add[q],z[level] == 1))
            for c in canonical:
                tested[level] += 1
                m = possibilities
                for table, base, positive in updates:
                    m &= table[base[c if positive else neg[c]]]
                    if not m:
                        break
                size = m.bit_count()
                if size < 80:
                    continue
                passed[level] += 1
                if level < 3:
                    visit(cols + (c,), m)
                else:
                    outcomes.append((rep, cols + (c,), size))
        visit((),full)
    assert len(outcomes) == 2
    assert all(not any(cols) and n == 92 for p,cols,n in outcomes)
    print(json.dumps({"shear_orbit_classes":len(reps),"label_profiles":144,"raw_linear_shears_per_profile":3**16,
                      "normalized_matrices_per_representative":41**4,"prefix_tests":tested,
                      "prefixes_retaining_80_positions":passed,"final_survivors":outcomes},indent=2))
