"""Deterministic CNF of signed block incidences with fixed K(2,3) row types.
All domain construction here uses only the Python standard library."""
from collections import Counter
from itertools import combinations,permutations,product
from functools import lru_cache
from pathlib import Path
import argparse,json
from bipartite_profiles import cases,BAD,GSTAR,CENTRE
from bipartite_local_test import base_degrees

HERE=Path(__file__).resolve().parent
PAIRS=list(combinations(range(4),2))


class Formula:
    def __init__(self):
        self.n=1;self.clauses=[[1]];self.ands={};self.iffs={}
    def new(self):
        self.n+=1
        return self.n
    def add(self,*lits):
        if 1 in lits or any(-v in lits for v in lits):return
        self.clauses.append(list(dict.fromkeys(x for x in lits if x!=-1)))
    def conjunction(self,a,b):
        if a==1:return b
        if b==1:return a
        if a==-1 or b==-1 or a==-b:return -1
        if a==b:return a
        k=tuple(sorted((a,b)))
        if k not in self.ands:
            z=self.ands[k]=self.new()
            self.add(-z,a);self.add(-z,b);self.add(-a,-b,z)
        return self.ands[k]
    def equal(self,a,b):
        if a==b:return 1
        if a==-b:return -1
        if a==1:return b
        if b==1:return a
        if a==-1:return -b
        if b==-1:return -a
        k=tuple(sorted((a,b)))
        if k not in self.iffs:
            z=self.iffs[k]=self.new()
            self.add(-a,-b,z);self.add(a,b,z);self.add(a,-b,-z);self.add(-a,b,-z)
        return self.iffs[k]
    def table(self,rows):
        if not rows:
            self.add();return []
        rows=sorted(set(rows))
        result=[]
        for col in zip(*rows):
            if min(col)==max(col):result.append(1 if min(col) else -1)
            else:result.append(self.new())
        if len(rows)>1:
            sel=[self.new() for row in rows]
            self.add(*sel)
            for row,z in zip(rows,sel):
                for val,lit in zip(row,result):self.add(-z,lit if val else -lit)
        return result
    def bound(self,terms,lo,hi):
        weights=Counter()
        for v,w in terms:
            if w:weights[v]+=w
        fixed=weights.pop(1,0);weights.pop(-1,None)
        lo-=fixed;hi-=fixed
        ws=[]
        for v,w in sorted(weights.items()):
            if w<0:lo-=w;hi-=w;ws.append((-v,-w))
            elif w:ws.append((v,w))
        suffix=[0]*(len(ws)+1)
        for i in reversed(range(len(ws))):suffix[i]=suffix[i+1]+ws[i][1]
        @lru_cache(None)
        def gate(i,l,h):
            if h<0 or l>suffix[i]:return -1
            if l<=0 and h>=suffix[i]:return 1
            v,w=ws[i]
            # Truncation merges equivalent leftovers once a bound is vacuous.
            if l<0 or h>suffix[i]:return gate(i,max(0,l),min(suffix[i],h))
            zero=gate(i+1,l,h);one=gate(i+1,l-w,h-w)
            if zero==one:return zero
            if (zero,one)==(-1,1):return v
            if (zero,one)==(1,-1):return -v
            z=self.new()
            self.add(-z,v,zero);self.add(-z,-v,one)
            self.add(z,v,-zero);self.add(z,-v,-one)
            return z
        self.add(gate(0,lo,hi))


@lru_cache(None)
def rectangles(left,right):
    if sum(left)!=sum(right) or min(left+right)<0:return ()
    out=[]
    for lines in product(*(combinations(range(4),n) for n in left)):
        if tuple(sum(j in l for l in lines) for j in range(4))==right:
            out.append(tuple(int(j in l) for l in lines for j in range(4)))
    return tuple(out)


def build(rows,possible,use_caps):
    cnf=Formula();ed={};sig={}
    sites=[(e,i) for e in rows for i in range(4)]
    anchor={f:next(e for e in rows if f in e and len(set(rows[e]))>1) for f in range(7)}
    for e,r in rows.items():
        ds=[base_degrees(e,t,e) for t in r]
        opts=[]
        for lab in permutations(range(4)):
            if any(r[i]==r[i+1] and lab[i]>lab[i+1] for i in range(3)):continue
            z=[sum((3+v[j])*8**j for j in range(2)) for v in r]
            if any(anchor[h]==e and 2*sum(z[i] for i in range(4) if not(lab[i]&(2>>k)))>sum(z) for k,h in enumerate(e)):continue
            if e not in BAD:
                op=[lab.index(v^3) for v in lab]
                if op not in possible[str(e)]:continue
            for raw in range(64):
                a=tuple(raw>>j&1 for j in range(6))
                if any(sum(v for ij,v in zip(PAIRS,a) if i in ij)!=ds[i] for i in range(4)):continue
                if e not in BAD and any(v!=int(lab[i]^lab[j]!=3) for (i,j),v in zip(PAIRS,a)):continue
                if any(len({(lab[j]>>(1-k))&1 for j in range(4) if i!=j and a[PAIRS.index(tuple(sorted((i,j))))]})<ds[i]
                       for i in range(4) for k in range(2)):continue
                opts.append(tuple(int(not(lab[i]&(2>>k))) for i in range(4) for k in range(2))+a)
        outputs=cnf.table(opts)
        if not outputs:return cnf
        for i in range(4):
            for k,h in enumerate(e):sig[e,i,h]=outputs[2*i+k]
        for k,(i,j) in enumerate(PAIRS):ed[frozenset(((e,i),(e,j)))]=outputs[8+k]
    for e,f in combinations(rows,2):
        a=tuple(base_degrees(e,t,f) for t in rows[e]);b=tuple(base_degrees(f,t,e) for t in rows[f])
        v=cnf.table(rectangles(a,b))
        if not v:return cnf
        for i,j in product(range(4),repeat=2):ed[frozenset(((e,i),(f,j)))]=v[4*i+j]
    def edge(x,y):return -1 if x==y else ed[frozenset((x,y))]
    for h in range(7):
        for k in range(2):cnf.bound([(sig[e,i,h],rows[e][i][k]) for e,i in sites if h in e],0,0)
    for x in sites:
        e,i=x
        for k in range(2):
            goal=-4*rows[e][i][k]
            cnf.bound([(edge(x,y),rows[y[0]][y[1]][k]) for y in sites],goal,goal)
        if e in BAD:
            for h in e:
                cnf.bound([(cnf.conjunction(edge(x,(f,j)),sig[f,j,h]),1) for f,j in sites if h in f],1,1)
    if use_caps:
        for x,y in combinations(sites,2):
            shared=[cnf.equal(sig[x[0],x[1],h],sig[y[0],y[1],h]) for h in set(x[0])&set(y[0])]
            shared.extend(cnf.conjunction(edge(x,z),edge(y,z)) for z in sites)
            cnf.bound([(i,1) for i in shared+[edge(x,y)]],0,2)
    return cnf


