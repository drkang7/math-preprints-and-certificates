"""The two A2 weight systems and their dimension-four projected row multiplicities."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations,product
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
CELLS=list(product(range(3),repeat=2)); EDGES=list(combinations(range(6),2))
A=[[6*int(j==i)-2 if j<3 else 0 for j in range(6)] for i in range(3)]
B=[[6*int(j==i+3)-2 if j>=3 else 0 for j in range(6)] for i in range(3)]
W={c:tuple(x+y for x,y in zip(A[c[0]],B[c[1]])) for c in CELLS}
dot=lambda x,y:sum(a*b for a,b in zip(x,y))


def embedding(code):
    g=[[0]*6 for _ in range(6)]
    for k,(i,j) in enumerate(EDGES): g[i][j]=g[j][i]=(code>>k)&1
    c=[]
    def visit():
        i=len(c)
        if i==6: return tuple(c)
        for p in CELLS:
            if p in c or any((a!=p[0] and b!=p[1])!=bool(g[i][j]) for j,(a,b) in enumerate(c)): continue
            c.append(p); r=visit()
            if r is not None: return r
            c.pop()
        return None
    return visit()


def closure(seed):
    orbit={W[q] for q in seed}
    while True:
        old=list(orbit)
        for a,b in combinations(old,2):
            if dot(a,b)==-24: orbit.add(tuple(-u-v for u,v in zip(a,b)))
            if dot(a,b)==12:
                root=tuple(u-v for u,v in zip(a,b))
                for v in old:
                    q=dot(v,root)
                    if q%36: raise ArithmeticError('reflection')
                    orbit.add(tuple(x-q//36*y for x,y in zip(v,root)))
        if len(orbit)==len(old): return orbit==set(W.values())


def verify_projections():
    # Six times Euclidean coordinates. Projection differences are integral in each factor.
    triples=[v for v in product(range(-10,11,2),repeat=3) if sum(v)==0 and all((z-v[0])%6==0 for z in v)]
    possibles={x+y for x,y in product(triples,repeat=2) if dot(x+y,x+y)<=120
               and all(dot(w,x+y) in (-24,12,48) for w in W.values())}
    predicted=set(W.values())|{tuple(-x for x in z) for z in A+B}|{tuple(2*x for x in z) for z in A+B}
    if possibles!=predicted: raise ArithmeticError('short projection classification')


def tables(code):
    seed=embedding(code)
    if seed is None or not closure(seed): return []
    fixed=[W[c] for c in seed]; result=[]
    for hub in [-1]+[i for i in range(6) if all(c[i//3]!=i%3 for c in seed)]:
        proj=[]
        for c in CELLS:
            if c not in seed and (hub<0 or c[hub//3]!=hub%3): proj.append(W[c])
        if hub>=0: proj.append(tuple(2*x for x in (A+B)[hub]))
        for i,u in enumerate(A+B):
            mult=4 if hub<0 else (3 if hub==i else (4 if hub//3==i//3 else 5))
            proj.extend([tuple(-x for x in u)]*mult)
        if len(proj)!=27:raise ArithmeticError('multiplicity')
        labeled=[]
        for v in proj:
            row=[(12-dot(v,f))//36 for f in fixed]
            if any(dot(v,f)!=12-36*q or q not in (0,1) for q,f in zip(row,fixed)):
                raise ArithmeticError('adjacency to fixed triangles')
            labeled.append((sum(q<<j for j,q in enumerate(row)),v))
        labeled.sort(); result.append({'case':10*code+hub+1,'fixed':seed,'hub':hub,'words':[w for w,_ in labeled], 'coords':[v for _,v in labeled]})
    return result


def main():
    parser=ArgumentParser(); parser.add_argument('--native',action='store_true'); parser.add_argument('--gram',action='store_true'); parser.add_argument('--code',type=int,nargs='*'); args=parser.parse_args()
    verify_projections(); data=[]
    for row in json.loads((HERE/'triangle_core_moments.json').read_text()):
        if row['outcome']=='sat' and (not args.code or row['code'] in args.code):data.extend(tables(row['code']))
    if args.native:
        for row in data:
            print(6,27,row['case'],*row['words'])
            if args.gram:
                for i,v in enumerate(row['coords']):
                    print(*((20 if i==j else 2)-dot(v,w)//6 for j,w in enumerate(row['coords'])))
    else:
        print('X codes',sorted({r['case']//10 for r in data}));print('Number of projection profiles',len(data));
        (HERE/'a2pair_core_tables.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')


if __name__=='__main__':main()
