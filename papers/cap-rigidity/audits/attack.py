"""Check representative certificate corruption, plus independent direct tests of the component formula."""
import csv
import gzip
import itertools
import json
import random
import sys
import tempfile
from copy import deepcopy
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
from checks import funsearch, geometry, multiple_anchors, radius


def rejects(fn):
    try:fn()
    except AssertionError:return True
    raise RuntimeError("a damaged certificate was accepted")


def main():
    with geometry.DATA.open(newline="",encoding="utf-8") as stream:
        reader=csv.reader(stream);next(reader)
        points=[geometry.code(tuple(map(int,row))) for row in reader]
    with gzip.open(BASE/"data/radius-matching-16.json.gz","rt") as stream:rows=json.load(stream)
    pool={x for x,a,b in rows}
    errors=0
    for edit in (0,1,2):
        r=deepcopy(rows)
        if edit==0:r[0][1]=r[0][2]
        elif edit==1:r[1][1]=r[0][1]
        else:r.pop()
        errors+=rejects(lambda:radius.verify_edges(r,pool,points))
    eligible=geometry.eligible_hyperplanes(points)
    for filename in ("flat0-plane-lp.json","flat4-plane-lp.json"):
        original=json.loads((BASE/"data"/filename).read_text())
        h=original["selected_hyperplane"]
        w=tuple(h["normal"]); b=h["level"]
        old={p for p in points if geometry.dot(geometry.COORD[p],w)==b}
        extras=eligible[w,b]
        for action in (0,1,2):
            data=deepcopy(original)
            if action==0:data["dual_rows"][0][2]=-1
            elif action==1:data["upper_numerator"]+=1
            else:data["dual_denominator"]*=2
            errors+=rejects(lambda:geometry.orbit_lp(old,extras,data))
    # Independent minimum-cover and perfect-matching oracles on small labeled unions.
    rng=random.Random(1821);checked=0;tested_masks=0
    V=list(range(9))
    for _ in range(120):
        x=rng.sample(V,len(V)); y=rng.sample(V,len(V))
        a=list(zip(x[::2],x[1::2]))[:rng.randrange(1,5)]
        b=list(zip(y[::2],y[1::2]))[:rng.randrange(1,5)]
        edges=set(tuple(sorted(e)) for e in a+b)
        exact=min(len(u) for k in range(10) for u in itertools.combinations(V,k) if all(p in u or q in u for p,q in edges))
        assert radius.deletion_cost(a,b)==exact
        def can_pair(remaining):
            if not remaining:return True
            x=min(remaining)
            return any(can_pair(remaining-{x,y}) for y in remaining-{x} if tuple(sorted((x,y))) in edges)
        for mask,k in multiple_anchors.pair_matchings(a,b):
            vertices={x for x in V if mask>>x&1}
            assert len(vertices)==2*k and k==exact and can_pair(vertices)
            tested_masks+=1
        checked+=1
    # Remove a required second-stage case. All unmodified lists must still be
    # geometrically valid, so rejection specifically tests branch coverage.
    read=multiple_anchors.read_gzip
    def missing_case(name):
        data=read(name)
        if name=='radius-multiple.json.gz':
            row=next(r for r in data['rows'] if 'second' in r)
            assert len(row['second'])>1
            row['second'].pop()
        return data
    multiple_anchors.read_gzip=missing_case
    try:errors+=rejects(multiple_anchors.main)
    finally:multiple_anchors.read_gzip=read
    # Check the projective color-pair rule against all four actual signed sums.
    direct=0
    for i,j in itertools.product(range(40),repeat=2):
        vec0,vec1=funsearch.P[i],funsearch.P[j]
        actual=set()
        for a,b in itertools.product((1,2),repeat=2):
            z=tuple((-a*u-b*v)%3 for u,v in zip(vec0,vec1))
            if any(z):actual.add(funsearch.projective(z))
        assert actual==set(funsearch.elements(funsearch.ban(1<<i,j)))
        direct+=1
    identity=tuple(range(40));swapped=list(identity);swapped[0],swapped[1]=swapped[1],swapped[0]
    assert funsearch.is_projectivity(identity) and not funsearch.is_projectivity(tuple(swapped))
    # Omit one geometrically allowed extension of a projective basis.
    rows=(BASE/'data/projective-transfers.txt').read_text().splitlines()
    pos=next(i for i,r in enumerate(rows) if r.startswith('T '));rows.pop(pos)
    with tempfile.TemporaryDirectory() as folder:
        bad=Path(folder)/'incomplete.txt';bad.write_text('\n'.join(rows)+'\n')
        errors+=rejects(lambda:funsearch.validate_classes(bad))
    print(json.dumps({"rejected_corrupted_certificates":errors,"small_independently_bruteforced_cover_problems":checked,
                      "sampled_matching_masks_verified_by_independent_perfect_pairing":tested_masks,
                      "projective_pairs_cross_checked_by_signed_vectors":direct,"nonlinear_projective_permutation_rejected":True,
                      "expected_source_sha256":"5a5077411a9123d4e013c3f808bc159649e2acaeac153d271eba54c7617bd791"},indent=2))


if __name__=="__main__":
    main()
