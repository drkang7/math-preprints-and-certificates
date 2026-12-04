"""Classify the first exceptional supports of six pairwise nonadjacent invariant triangles."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations,combinations_with_replacement,permutations
from pathlib import Path
import json
from functools import lru_cache

HERE=Path(__file__).resolve().parent
S=[1<<i for i in range(6)];EDGES=[a|b for a,b in combinations(S,2)];med=[i for i in range(64) if i.bit_count() in (2,3)];hi=[0]+[63^s for s in S]
PERMS=[[sum(1<<p[i] for i in range(6) if z>>i&1) for z in range(64)] for p in permutations(range(6))]


def residue(block):
    return tuple(sum((z.bit_count()-1) for z in block if z&a)%3 for a in S)+(sum(z.bit_count()*(z.bit_count()-1)//2 for z in block)%6,)


@lru_cache(None)
def buckets(n):
    from collections import defaultdict
    d=defaultdict(list)
    for v in combinations_with_replacement(med,n):d[residue(v)].append(v)
    return d


def modular_choices(high,num):
    a=num//2;b=num-a;left,right=buckets(a),buckets(b);fixed=residue(high);mod=(3,3,3,3,3,3,6)
    for key,part in left.items():
        wanted=tuple((-u-w)%m for u,w,m in zip(key,fixed,mod)); others=right.get(wanted,())
        for older in part:
            for later in others:
                if not older or not later or older[-1]<=later[0]:yield older+later


def finish(exc):
    C=sum(z.bit_count()*(z.bit_count()-1)//2 for z in exc)
    if C%6:return None
    weights=[sum(z.bit_count()-1 for z in exc if z&a) for a in S]
    if any(t%3 for t in weights):return None
    w=[x//3 for x in weights];word=list(exc)
    for i,a in enumerate(S):
        count=2-sum(bool(z&a) for z in exc)+w[i]
        if count<0:return None
        word.extend([a]*count)
    for (i,j),e in zip(combinations(range(6),2),EDGES):
        count=1-C//6+w[i]+w[j]-sum(z&e==e for z in exc)
        if count<0:return None
        word.extend([63^e]*count)
    if len(word)!=27:return None
    if any(sum(z&s!=0 for z in word)!=12 for s in S) or any(sum(z&e==e for z in word)!=6 for e in EDGES):raise ArithmeticError('margins')
    return tuple(sorted(word))


def generate(bound):
    raw=0;reps=[];seen=set();k=3*bound
    for n6 in range(bound//2+1):
        num=bound-2*n6; rem=2*num+5*n6
        for high in combinations_with_replacement(hi,num):
            fixed=tuple(high)+(63,)*n6
            # Normalize the high masks first, then independently restore all images of complete profiles.
            if min(tuple(sorted(p[v] for v in fixed)) for p in PERMS)!=tuple(sorted(fixed)):continue
            stab=[p for p in PERMS if sorted(p[v] for v in fixed)==sorted(fixed)]
            class_size=720//len(stab)
            for small in modular_choices(fixed,rem):
                exc=tuple(sorted(fixed+small))
                if exc in seen:continue
                word=finish(exc)
                if word is None:continue
                orbit={tuple(sorted(p[v] for v in exc)) for p in stab};seen.update(orbit)
                raw+=len(orbit)*class_size;reps.append(word)
    return raw,sorted(reps)


if __name__=='__main__':
    arg=ArgumentParser();arg.add_argument('blocks',type=int,choices=(0,1,2,3,4));q=arg.parse_args();raw,tab=generate(q.blocks)
    print('exceptional support',3*q.blocks,'labeled profiles',raw,'orbits',len(tab))
    (HERE/f'empty-exc-{3*q.blocks}.json').write_text(json.dumps(tab,separators=(',',':'))+'\n',encoding='utf8')
