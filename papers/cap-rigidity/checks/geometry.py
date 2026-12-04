"""Independent standard-library checker for hyperplane-local optimality of Holden's 1104-cap.
No SAT, linear programming, floating point, or producer routines are used.
"""
import csv
import gzip
import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parents[1]/"data"
DATA=HERE/"cap1104.csv"
DIM=9
P3=[3**j for j in range(9)]
COORD=[tuple(x//s%3 for s in P3) for x in range(3**9)]
SUB=[[sum((a//s-b//s)%3*s for s in (1,3,9)) for b in range(27)] for a in range(27)]
THIRD=[[0]*27 for _ in range(27)]
for a in range(27):
    for b in range(27):THIRD[a][b]=sum((-(a//s)-(b//s))%3*s for s in (1,3,9))


def code(t):
    return sum(a*s for a,s in zip(t,P3))


def tableop(a,b,table):
    return table[a%27][b%27]+27*table[(a//27)%27][(b//27)%27]+729*table[a//729][b//729]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))%3


def echelon(vectors):
    rows=[]
    for vector in vectors:
        v=list(vector)
        for j,pivot in rows:
            if v[j]:
                v=[(x-v[j]*y)%3 for x,y in zip(v,pivot)]
        j=next((j for j,n in enumerate(v) if n),None)
        if j is not None:
            factor=v[j];rows.append((j,tuple(factor*x%3 for x in v)))
            rows.sort(key=lambda x:x[0])
            if len(rows)==DIM:break
    return rows


def eligible_hyperplanes(points):
    secants=defaultdict(list); member=set(points)
    for (i,x),(j,y) in itertools.combinations(enumerate(points),2):
        t=tableop(x,y,THIRD)
        assert t not in member
        # x-t and y-t differ by a sign, so either endpoint gives the line's direction.
        secants[t].append(tableop(x,t,SUB))
    assert len(secants)==3**9-len(points)
    eligible=defaultdict(set); ranks=Counter()
    for x,dirs in secants.items():
        rows=echelon(COORD[v] for v in dirs)
        ranks[len(rows)]+=1
        if len(rows)==9:continue
        piv={i for i,v in rows};free=[i for i in range(9) if i not in piv]
        for inputs in itertools.product(range(3),repeat=len(free)):
            if not any(inputs):continue
            w=[0]*9
            for i,a in zip(free,inputs):w[i]=a
            for i,r in reversed(rows):w[i]=-dot(w,r)%3
            if next(v for v in w if v)==2:continue
            eligible[tuple(w),dot(COORD[x],w)].add(x)
    assert ranks=={4:40,5:32,6:304,7:1916,8:3358,9:12929}
    return eligible


def orbit_lp(old,extras,cert):
    normal=tuple(cert["selected_hyperplane"]["normal"]);level=cert["selected_hyperplane"]["level"]
    domain=sorted(COORD[x] for x in set(old)|extras)
    assert len(domain)==cert["available"] and len(old)==cert["old_count"]
    pointmap={p:i for i,p in enumerate(domain)}
    maskset={0}
    for generator in (2,4,8,16,96,160,288):
        if not any(v and ((generator>>i)&1) for i,v in enumerate(normal)):
            maskset|={q^generator for q in maskset}
    assert len(maskset)==cert["symmetry_order"]
    orbits=[]; orbitid={}
    for i,p in enumerate(domain):
        if i in orbitid:continue
        orb={pointmap[tuple((-a if (s>>j)&1 else a)%3 for j,a in enumerate(p))] for s in maskset}
        assert set(orbitid).isdisjoint(orb)
        for j in orb:orbitid[j]=len(orbits)
        orbits.append(orb)
    D=cert["dual_denominator"];assert type(D) is int and D>0
    cover=[0]*len(orbits);total=0
    for indices,bound,mult in cert["dual_rows"]:
        assert mult>=0 and type(mult) is int and bound in (1,2,4)
        assert len(indices)==len(set(indices)) and all(0<=j<len(domain) for j in indices)
        origin=domain[indices[0]]
        rank=len(echelon(tuple((b-a)%3 for a,b in zip(origin,domain[j])) for j in indices[1:]))
        assert rank<={1:0,2:1,4:2}[bound]
        for j in indices:cover[orbitid[j]]+=mult
        total+=bound*mult
    for k,amount in enumerate(cert["singleton_deficit_by_orbit"]):
        assert amount>=0 and type(amount) is int;cover[k]+=amount;total+=amount
    assert all(weight>=len(o)*D for weight,o in zip(cover,orbits))
    assert total==cert["upper_numerator"] and total//D==len(old)
    return total,D


def maps(old):
    source=json.loads((HERE/"diagonal-stabilizer-transfer.json").read_text())
    available=[]
    for zp,vp,st,sv in source:
        perm=(0,)+tuple(zp)+tuple(vp)
        assert sorted(perm)==list(range(9)) and st in (1,2) and sv in (1,2)
        def f(x,perm=perm,st=st,sv=sv):
            p=COORD[x]
            vec=[p[j] for j in perm];vec[0]=vec[0]*st%3;vec[5]=vec[5]*sv%3
            return code(vec)
        assert {f(x) for x in old}==old
        available.append((perm,f))
    return available


def main():
    raw=DATA.read_bytes()
    sources=json.loads((DATA.parent/"sources.json").read_text())
    digest="5a5077411a9123d4e013c3f808bc159649e2acaeac153d271eba54c7617bd791"
    assert hashlib.sha256(raw).hexdigest()==sources["cap1104.csv"]["sha256"]==digest
    with DATA.open(newline="",encoding="utf-8") as f:
        reader=csv.reader(f);next(reader);points=[code(tuple(map(int,v))) for v in reader]
    assert len(set(points))==len(points)==1104
    old=set(points);eligible=eligible_hyperplanes(points)
    assert len(eligible)==6295
    checked=set()
    with gzip.open(HERE/"hyperplane-matchings.json.gz","rt",encoding="utf-8") as f: records=json.load(f)
    for normal,lev,rows in records:
        h=(tuple(normal),lev)
        assert h not in checked and h in eligible and len(rows)==len(eligible[h])
        assert {x for x,i,j in rows}==eligible[h]
        endpoints=[j for x,a,b in rows for j in (a,b)]
        assert len(set(endpoints))==2*len(rows) and all(0<=i<len(points) for i in endpoints)
        for x,i,j in rows:
            assert tableop(points[i],points[j],THIRD)==x and dot(COORD[points[i]],normal)==lev
        checked.add(h)
    assert len(checked)==6287
    reps={};dual=[]
    for filename in ("flat0-plane-lp.json","flat4-plane-lp.json"):
        cert=json.loads((HERE/filename).read_text(encoding="utf-8"))
        n=tuple(cert["selected_hyperplane"]["normal"]);h=n,cert["selected_hyperplane"]["level"]
        current={p for p in old if dot(COORD[p],n)==h[1]};extra=eligible[h]
        num,D=orbit_lp(current,extra,cert);dual.append([num,D]);reps[h]=(current|extra)
    group=maps(old)
    remaining=set(eligible)-checked
    assert len(remaining)==8
    for h in sorted(remaining):
        n,b=h;target_i=next(i for i,v in enumerate(n) if v)
        current={p for p in old if dot(COORD[p],n)==b};domain=current|eligible[h]
        good=False
        for (r,level),repdom in reps.items():
            source_i=next(i for i,v in enumerate(r) if v)
            for perm,f in group:
                if perm[target_i]!=source_i:continue
                def image(x):
                    y=f(x)
                    if b==level:return y
                    q=list(COORD[y]);q[target_i]=-q[target_i]%3;return code(q)
                if {image(x) for x in repdom}==domain:
                    assert {image(x) for x in old}==old;good=True;break
            if good:break
        assert good, h
    total=3*(3**9-1)//2
    print(json.dumps({"cap_size":len(old),"total_affine_hyperplanes":total,
                      "empty_candidate_hyperplanes":total-len(eligible),"matching_verified":len(checked),
                      "local_LP_transfers_verified":len(remaining),"rational_upper_bounds":dual,
                      "largest_cap_equal_to_source_off_any_one_hyperplane":1104},indent=2))


if __name__=="__main__":main()
