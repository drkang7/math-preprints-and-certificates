"""Enumerate binary four-coordinate response tables after the signed-axis shell is identified."""
from argparse import ArgumentParser
from itertools import combinations,permutations,product
from pathlib import Path
from collections import Counter
import json
from d_shell_tables import representation,shell,prod

HERE=Path(__file__).parent


def partitions(items):
    if not items:
        yield ();return
    head=items[0]
    for rest in partitions(items[1:]):
        yield tuple(sorted(((head,),)+rest))
        for i,g in enumerate(rest):
            if len(g)<3:
                yield tuple(sorted(rest[:i]+(tuple(sorted((head,)+g)),)+rest[i+1:]))


def extend(rows,counts,targets):
    # Count the number assigned + in the new column, by their existing sign word.
    inds=[i for i,c in enumerate(counts) if c]
    def axes(w):return (0,)+tuple(j+1 for j,s in enumerate(w) if s==1)
    coords=[axes(rows[i]) for i in inds]; n=len(targets)
    suffix=[[0]*n for _ in range(len(inds)+1)]
    for p in range(len(inds)-1,-1,-1):
        suffix[p]=suffix[p+1][:]
        for j in coords[p]:suffix[p][j]+=counts[inds[p]]
    take=[0]*len(rows)
    def recurse(p,remaining):
        if any(v<0 or v>bound for v,bound in zip(remaining,suffix[p])):return
        if p==len(inds):
            yield tuple(z for c,x in zip(counts,take) for z in (c-x,x));return
        active=coords[p]; i=inds[p]
        low=max([0]+[remaining[j]-suffix[p+1][j] for j in active]); hi=min([counts[i]]+[remaining[j] for j in active]);
        for v in range(low,hi+1):
            take[i]=v;r=remaining[:]
            for j in active:r[j]-=v
            yield from recurse(p+1,r)
    yield from recurse(0,targets)


def spin_profiles(base,m):
    tables=[(10,10)]
    for j in range(1,m):
        words=list(product((-1,1),repeat=j)); need=[10]+[5-sum(b[i+1]*b[j+1]//4 for b in base) for i in range(j)]
        tables=[out for table in tables for out in extend(words,table,need)]
    return tables


def geometry(m,code):
    seed=representation(m,code); full=shell(m); free=[full.index(s) for s in full[1:] if s not in seed]
    words=list(product((-1,1),repeat=m)); autom=[]
    for perm in permutations(range(m)):
        for signs in product((-1,1),repeat=m):
            def move(v):return (v[0],)+tuple(signs[i]*v[1+perm[i]] for i in range(m))
            if {move(v) for v in seed}!=set(seed):continue
            cells=[full.index(move(v)) for v in full]; spin=[words.index(move((1,)+w)[1:]) for w in words]
            autom.append((cells,spin))
    def transform(part,move):return tuple(sorted(tuple(sorted(move[k] for k in g)) for g in part))
    done=set();rep=[]
    for part in partitions(free):
        if part in done:continue
        done.update(transform(part,move) for move,_ in autom)
        base=[(-2,)+tuple(sum(full[k][i] for k in g) for i in range(1,m+1)) for g in part]
        base+=([full[0]] if full[0] not in seed else [])
        base += [(-2,)+(0,)*m]*(12-len(part)-sum(x[0]==-2 for x in seed))
        # Only grouped free (multi-endpoint) vectors can produce off-diagonal b_i b_j.
        raw=spin_profiles(base,m);stab=[spin for move,spin in autom if transform(part,move)==part]
        known=set(); chosen=[]
        for t in raw:
            if t in known:continue
            chosen.append(t)
            for move in stab:known.add(tuple(t[z] for z in move))
        print('graph',code,'base grouping sizes',list(map(len,part)),'raw spin tables',len(raw),'orbit reps',len(chosen),flush=True)
        for tab in chosen:
            vectors=list(base)+[(1,)+w for w,c in zip(words,tab) for _ in range(c)]
            labeled=[]
            for v in vectors:
                y=[(4-prod(v,w))//12 for w in seed]
                if any(4-prod(v,w)!=12*q or q not in (0,1) for q,w in zip(y,seed)): raise ArithmeticError('fixed incidence')
                labeled.append((sum(q<<i for i,q in enumerate(y)),v))
            if len(labeled)!=27:raise ArithmeticError('length of outside block')
            labeled.sort();rep.append({'code':code,'words':[z for z,w in labeled],'coords':[w for z,w in labeled]})
    return rep


def main():
    p=ArgumentParser();p.add_argument('--code',type=int,nargs='+',default=[36,63]);a=p.parse_args()
    for c in a.code:
        m=4 if c in (36,63) else 5 if c in (1,31) else 3
        tab=geometry(m,c)
        (HERE/f'd{m}-core-{c}-tables.json').write_text(json.dumps(tab,separators=(',',':'))+'\n',encoding='utf8')
        print('graph',c,'all representatives',len(tab))


if __name__=='__main__':main()
