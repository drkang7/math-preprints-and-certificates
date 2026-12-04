"""Pure-integer check of the complete translated-fiber reduction, the 144 profiles, and their centered middles."""
import csv
import functools
import itertools
import json
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parents[1]/"data"
SOURCE=HERE/"cap1104.csv"
K=list(itertools.product(range(3),repeat=4));ki={p:i for i,p in enumerate(K)}
def plus(x,y):return tuple((a+b)%3 for a,b in zip(x,y))
def third(x,y):return tuple((-a-b)%3 for a,b in zip(x,y))
def bits(i):
    while i:
        v=i&-i
        yield v.bit_length()-1
        i^=v
def rank(rows):
    echelon=[]
    for v in rows:
        v=list(v)
        for pivot,r in echelon:
            a=v[pivot];v=[(x-a*y)%3 for x,y in zip(v,r)]
        j=next((j for j,a in enumerate(v) if a),None)
        if j is not None:
            echelon.append((j,tuple(v[j]*a%3 for a in v)))
            echelon.sort()
    return len(echelon)


def main():
    with SOURCE.open(newline="",encoding="utf-8") as stream:
        rows=csv.reader(stream);next(rows);pts=[tuple(map(int,r)) for r in rows]
    lay={i:{p[1:] for p in pts if p[0]==i} for i in (0,1,2)}
    carriers=sorted({p[:4] for p in lay[1]})
    assert len(carriers)==40 and all(sum(a!=0 for a in p) in (1,3) for p in carriers)
    triples=[(i,j,k) for i,j,k in itertools.combinations(range(40),3) if plus(plus(carriers[i],carriers[j]),carriers[k])==(0,)*4]
    assert len(triples)==112
    inc=[[int(j in line) for j in range(40)] for line in triples]
    aff=[[1]*40]+[[p[j] for p in carriers] for j in range(4)]
    assert rank(inc)==35 and rank(aff)==5
    assert all(sum(a*b for a,b in zip(u,v))%3==0 for u in inc for v in aff)
    base={frozenset(p[4:] for p in lay[t] if p[:4]==z) for t in (1,2) for z in carriers}
    ref={frozenset(tuple((s*x[j])%3 for s,j in zip(sgn,perm)) for x in f)
         for f in base for perm in itertools.permutations(range(4)) for sgn in itertools.product((1,2),repeat=4)}
    groups=sorted((frozenset(ki[x] for x in g) for g in ref), key=lambda s:(-len(s),tuple(sorted(s))))
    assert Counter(map(len,groups))=={16:6,12:24}
    add=[[ki[plus(x,y)] for y in K] for x in K]
    relation=[[0]*30 for _ in range(30)];positive=0
    for i,j in itertools.combinations_with_replacement(range(30),2):
        g={add[a][b] for a in groups[i] for b in groups[j]}
        for k in range(j,30):
            combined={add[a][b] for a in g for b in groups[k]}
            assert combined==set(range(81)) or combined==set(range(1,81))
            if 0 not in combined:
                positive+=1
                for a,b,c in set(itertools.permutations((i,j,k))):
                    relation[a][b]|=1<<c
    assert positive==72
    ref_profiles={tuple(map(int,row.split())) for row in (HERE/"oriented-all-assignments.txt").read_text().splitlines()}
    assert len(ref_profiles)==144
    positions=[[] for _ in carriers]
    for i,e in enumerate(triples):
        for v in e:positions[v].append(i)
    @functools.lru_cache(None)
    def support(first,second):
        value=0
        for a in bits(first):
            for b in bits(second):value|=relation[a][b]
        return value
    def shrink(d,queue):
        todo=set(queue)
        while todo:
            n=todo.pop();e=triples[n]
            for i,j,k in (e,(e[1],e[2],e[0]),(e[2],e[0],e[1])):
                x,y=sorted((d[j],d[k]));new=d[i]&support(x,y)
                if not new:return False
                if new!=d[i]:
                    d[i]=new;todo.update(positions[i])
        return True
    found=set()
    def visit(d,pending):
        if not shrink(d,pending):return
        left=[i for i,x in enumerate(d) if x.bit_count()>1]
        if not left:
            solution=tuple(v.bit_length()-1 for v in d)
            assert solution in ref_profiles
            found.add(solution);return
        j=min(left,key=lambda i:(d[i].bit_count(),-len(positions[i]),-i))
        for c in bits(d[j]):
            new=d.copy();new[j]=1<<c;visit(new,positions[j])
    visit([(1<<30)-1]*40,range(112))
    assert found==ref_profiles
    # Check the two centered middle certificates by recomputing actual (not just bound) holes.
    need={}
    exact_caps=set()
    stored=json.loads((HERE/"middle-results.json").read_text())
    lex=list(itertools.product(range(3),repeat=8))
    unit=(1<<6561)-1
    eligible={}
    A=[(ki[p[:4]],ki[p[4:]]) for p in lay[1]]
    finish=[[ki[third(x,y)] for y in K] for x in K]
    for j,z in enumerate(carriers):
        for c,g in enumerate(groups):
            excluded={81*finish[az][ki[z]]+finish[av][v] for az,av in A for v in g}
            eligible[j,c]=unit ^ sum(1<<index for index in excluded)
    for colors in found:
        n=sum(len(groups[c]) for c in colors)
        assert n==512
        m=unit
        for j,c in enumerate(colors):m&=eligible[j,c]
        if m.bit_count()<80:continue
        P=[lex[i] for i in bits(m)]
        assert len(P)==92
        points=set(P)
        middle_lines=[(u,v,w) for u,v in itertools.combinations(P,2) if (w:=third(u,v)) in points and v<w]
        incidence=Counter(w for edge in middle_lines for w in edge)
        assert len(middle_lines)==72 and Counter(incidence[u] for u in P)=={1:48,3:32,4:8,10:4}
        forced={u for u in P if incidence[u]>=4}
        assert len(forced)==12 and all(len(forced.intersection(edge))==1 for edge in middle_lines)
        moving={z+K[x] for z,c in zip(carriers,colors) for x in groups[c]}
        exact_caps.add(frozenset({(1,)+v for v in lay[1]}|{(2,)+v for v in moving}|{(0,)+v for v in points-forced}))
        valid=False
        for result in stored:
            pack=result["disjoint_lines"]
            if len(pack)==12 and len({k for line in pack for k in line})==36 and all(third(P[a],P[b])==P[c] for a,b,c in pack):
                valid=True
        assert valid
        need[colors]=len(P)
    assert len(need)==2
    cols=((0,0,2,2),(0,0,1,2),(1,2,0,0),(1,1,0,0))
    linear=lambda v:tuple(sum(a*c[j]for a,c in zip(v,cols))%3 for j in range(4))
    assert len({linear(v)for v in K})==81
    image=frozenset((x[0],)+tuple(reversed(x[1:5]))+linear(x[5:])for x in pts)
    assert exact_caps=={frozenset(pts),image} and len(exact_caps)==2
    print(json.dumps({"verified":True,"addresses":40,"ternary_constraints":112,"incidence_rank":35,
        "independent_affine_functions":5,"local_orientations":30,"good_unordered_local_triples":72,
        "admissible_full_colorings":len(found),"can_leave_80_centered_middle_points":len(need),
        "largest_centered_middle_for_survivors":80,"number_of_optimal_middle_caps_per_surviving_pair":1,
        "affine_classes_at_equality":1},indent=2))
    return carriers,groups,found,eligible,lay[1]


if __name__=="__main__":
    main()
