"""Independent standard-library verifier of the split-unit eight-dimensional equality case."""
import csv
import itertools
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path

HERE=Path(__file__).resolve().parents[1]/"data"

V=list(itertools.product(range(3),repeat=4))
def normal(v):
    q=next(x for x in v if x)
    return tuple(x*q%3 for x in v)
P=sorted({normal(v)for v in V[1:]});index={v:i for i,v in enumerate(P)};FULL=(1<<40)-1
def elements(mask):
    while mask:
        low=mask&-mask;yield low.bit_length()-1;mask^=low
def projective(v):return index[normal(v)]
def mask_of(xs):return sum(1<<x for x in set(xs))
OTHER=[[0]*40 for _ in P]
for u,v in itertools.combinations(range(40),2):
    d=mask_of(projective(tuple((a+s*b)%3 for a,b in zip(P[u],P[v])))for s in (1,2));assert d.bit_count()==2
    OTHER[u][v]=OTHER[v][u]=d

@lru_cache(maxsize=None)
def is_projectivity(perm):
    axes=[projective(tuple(int(i==j)for j in range(4)))for i in range(4)]
    target=[P[perm[q]]for q in axes]
    if sorted(perm)!=list(range(40)):return False
    for choices in itertools.product((1,2),repeat=3):
        signs=(1,*choices)
        def image(x):
            y=tuple(sum(x[i]*signs[i]*target[i][j]for i in range(4))%3 for j in range(4))
            return projective(y)if any(y)else -1
        if all(image(x)==perm[j]for j,x in enumerate(P)):return True
    return False

def ban(p,x):
    """Projective points barred from a third fiber by a fiber p and one point x."""
    r=p&(1<<x)
    for i in elements(p):r|=OTHER[x][i]
    return r

def self_holes(s):
    r=FULL^s
    for x,y in itertools.combinations(elements(s),2):r&=~OTHER[x][y]
    return r

def validate_classes(path):
    representatives=set();transfers={}
    for row in path.read_text().splitlines():
        kind,*vals=row.split();vals=list(map(int,vals))
        if kind=='C':
            s,=vals;assert s not in representatives;representatives.add(s);continue
        s,p,target,*perm=vals
        assert kind=='T' and (s,p)not in transfers and is_projectivity(tuple(perm))
        assert mask_of(perm[x]for x in elements(s|(1<<p)))==target
        transfers[s,p]=target
    for s in representatives:
        for x,y in itertools.combinations(elements(s),2):assert not (s&OTHER[x][y])
        expected=set(elements(self_holes(s)))
        assert {p for a,p in transfers if a==s}==expected
        assert all(transfers[s,p]in representatives for p in expected)
    basis=[s for s in representatives if s.bit_count()==4];assert len(basis)==1
    cols=[P[i]for i in elements(basis[0])]
    assert len({tuple(sum(a*b[j]for a,b in zip(v,cols))%3 for j in range(4))for v in V})==81
    return sorted(s for s in representatives if s.bit_count()>=6)

def cap_sets(ambient,minimum,maximum):
    """Enumerate projective caps in a prescribed small domain, without group reduction."""
    def walk(s,next_points,holes,n):
        if n>=minimum:yield s,holes,n
        if n==maximum:return
        while next_points and n+next_points.bit_count()>=minimum:
            lo=next_points&-next_points;x=lo.bit_length()-1;next_points^=lo
            keep=~(lo|ban(s,x));yield from walk(s|lo,next_points&keep,holes&keep,n+1)
    yield from walk(0,ambient,FULL,0)

def possible_unit(h):return 2*min(10,h.bit_count())

def verify_quartets(representatives):
    found=set();stats=Counter()
    for a in representatives:
        na=a.bit_count();ha=self_holes(a);sa=possible_unit(ha);banned_a=[ban(a,x)for x in range(40)]
        def do_second(b,hb,hab,nb):
            stats['second_pass']+=1
            ub=sa+possible_unit(hb)+2*possible_unit(ha&hb)
            min_other=max(0,(256-ub+7)//8-na-nb)
            for c,hc,nc in cap_sets(hab,(min_other+1)//2,nb):
                stats['third']+=1;hdomain=hab
                for x in elements(c):hdomain&=~(banned_a[x]|ban(b,x))
                upper=possible_unit(hb&hc)+possible_unit(ha&hc)+possible_unit(ha&hb)+possible_unit(ha&hb&hc)
                need=max(0,(256-upper+7)//8-na-nb-nc)
                if min(hdomain.bit_count(),nc)<need:continue
                for d,hd,nd in cap_sets(hdomain,need,nc):
                    stats['fourth']+=1
                    holes=(hb&hc&hd,ha&hc&hd,ha&hb&hd,ha&hb&hc)
                    bound=16*(na+nb+nc+nd)+2*sum(map(possible_unit,holes))
                    if bound>=512:found.add((tuple(sorted((a,b,c,d))),tuple(sorted(holes)),bound))
        def complete_b(b,next_points,hb,hab,n,want):
            if n+next_points.bit_count()<want:return
            upper=sa+possible_unit(hb)+2*possible_unit(ha&hb)
            if 8*(na+want+2*min(want,hab.bit_count()))+upper<256:return
            if n==want:do_second(b,hb,hab,n);return
            while next_points and n+next_points.bit_count()>=want:
                lo=next_points&-next_points;x=lo.bit_length()-1;next_points^=lo
                keep=~(lo|ban(b,x));complete_b(b|lo,next_points&keep,hb&keep,hab&~banned_a[x],n+1,want)
        for wanted in range(4,na+1):
            if 8*(na+3*wanted)+80>=256:complete_b(0,FULL,FULL,FULL,0,wanted)
        print('completed first projective cap',na,a,dict(stats),flush=True)
    return found,stats

def verify_zero_fiber(representatives):
    """One regular fiber consists of the origin. Ordinary regular fibers must be pairwise disjoint."""
    found=set();stats=Counter()
    for a in representatives:
        na=a.bit_count()
        if 24*na+80+4<256:continue
        ha=self_holes(a);sa=possible_unit(ha);banned=[ban(a,x)for x in range(40)]
        def visit(b,next_points,hb,hab,n,want):
            stats['zero_partial_second_calls']+=1
            if n+next_points.bit_count()<want:return
            ub=sa+possible_unit(hb)+2*possible_unit(ha&hb)
            if 4+8*(na+want+min(want,hab.bit_count()))+ub<256:return
            if n==want:
                stats['zero_second']+=1;need=max(0,(252-ub+7)//8-na-n)
                for c,hc,nc in cap_sets(hab&~(a|b),need,n):
                    stats['zero_third']+=1
                    m=sum(map(possible_unit,(hb&hc,ha&hc,ha&hb,ha&hb&hc)))
                    if 4+8*(na+n+nc)+m>=256:found.add((a,b,c))
                return
            while next_points and n+next_points.bit_count()>=want:
                lo=next_points&-next_points;x=lo.bit_length()-1;next_points^=lo
                keep=~(lo|ban(b,x));visit(b|lo,next_points&keep,hb&keep,hab&~(banned[x]|lo),n+1,want)
        for k in range(1,na+1):
            if 4+8*(na+2*k)+80>=256:visit(0,FULL&~a,FULL,FULL&~a,0,k)
    return found,stats

def source_equality():
    csvfile=HERE/'cap1104.csv'
    with csvfile.open(newline='',encoding='utf-8')as f:
        rr=csv.reader(f);next(rr);layer={tuple(map(int,r[1:]))for r in rr if r[0]=='1'}
    assert len(layer)==512
    regular=[]
    for j in range(4):
        support={z for z in V if sum(bool(d)for d in z)==3 and z[j]==0}
        fibers={frozenset(x[4:]for x in layer if x[:4]==z)for z in support};assert len(fibers)==1
        fiber=fibers.pop();assert len(fiber)==12 and all(any(v)and tuple(-x%3 for x in v)in fiber for v in fiber)
        regular.append(mask_of(projective(v)for v in fiber))
    assert len({x[:4]for x in layer})==40 and all(sum(bool(d)for d in x[:4])in (1,3)for x in layer)
    for j in range(4):
        permitted=FULL
        for h,r in enumerate(regular):
            if h!=j:permitted&=self_holes(r)
        assert permitted.bit_count()==8
        for sign in (1,2):
            z=tuple(sign if i==j else 0 for i in range(4))
            full={v for v in V if any(v) and permitted>>projective(v)&1}
            assert full=={x[4:] for x in layer if x[:4]==z}
    # Check directly in eight dimensions, independently of the source's verifier.
    assert all(tuple((-x-y)%3 for x,y in zip(u,v))not in layer for u,v in itertools.combinations(layer,2))

def main():
    reps=validate_classes(HERE/'projective-transfers.txt');found,stats=verify_quartets(reps)
    zero,zero_stats=verify_zero_fiber(reps);assert not zero;stats.update(zero_stats)
    assert len(found)==1
    regular,holes,bound=found.pop();assert bound==512 and len(set(holes))==1 and holes[0].bit_count()==8
    assert all(u.bit_count()==6 for u in regular);source_equality()
    result={'conditioned_maximum':bound,'unique_projective_quartet':regular,'unit_holes':holes,
            'largest_fiber_classes':len(reps),'statistics':dict(stats),'verified':True}
    print('FunSearch equality:',result,flush=True);return result

if __name__=='__main__':main()
