"""Explicit six-edge realizations and all A5 projection multisets, using integral checks only."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
EDGES=list(combinations(range(6),2))


def labeled_edges(code):
    x=[[0]*6 for _ in range(6)]
    for b,(i,j) in enumerate(EDGES):
        x[i][j]=x[j][i]=(code>>b)&1
    chosen=[]
    def visit():
        i=len(chosen)
        if i==6:
            return tuple(chosen)
        for e in EDGES:
            if e in chosen or any((not set(e)&set(f))!=bool(x[i][j]) for j,f in enumerate(chosen)):
                continue
            chosen.append(e); result=visit()
            if result is not None: return result
            chosen.pop()
        return None
    return visit()


def exact_shell(fixed):
    # In model R^6 use six times every coordinate. Pair differences of one common symbol are roots.
    initial=[tuple(6*int(a in e)-2 for a in range(6)) for e in fixed]
    weights=set(initial)
    while True:
        current=list(weights)
        for a,b in combinations(current,2):
            prod=sum(u*v for u,v in zip(a,b))
            if prod==-24: weights.add(tuple(-u-v for u,v in zip(a,b)))
            if prod==12:
                r=tuple(u-v for u,v in zip(a,b))
                for v in current:
                    q=sum(u*z for u,z in zip(v,r))
                    if q%36: raise ArithmeticError('root denominator')
                    weights.add(tuple(u-(q//36)*z for u,z in zip(v,r)))
        if len(weights)==len(current): break
    shell={tuple(6*int(a in e)-2 for a in range(6)) for e in EDGES}
    if not weights<=shell: raise ArithmeticError('weight outside shell')
    return weights==shell


def tables(code):
    fixed=labeled_edges(code)
    if fixed is None or not exact_shell(fixed): return []
    projections=[]
    for hub in [-1]+[i for i in range(6) if not any(i in e for e in fixed)]:
        labeled=[]
        pairs=[e for e in EDGES if e not in fixed and hub not in e]
        for e in pairs:
            labeled.append((sum(int(not set(e)&set(f))<<i for i,f in enumerate(fixed)),
                            [6*int(j in e)-2 for j in range(6)]))
        if hub>=0: labeled.append((63,[12*int(hub==j)-2 for j in range(6)]))
        for j in range(6):
            mask=sum(int(j in f)<<i for i,f in enumerate(fixed))
            labeled.extend([(mask,[1-6*int(k==j) for k in range(6)])]*(3 if hub<0 else 2 if j==hub else 4))
        labeled.sort(); words=[w for w,_ in labeled]; coords=[q for _,q in labeled]
        if len(words)!=27: raise ArithmeticError('outside count')
        projections.append({'case':code*10+hub+1,'fixed':fixed,'hub':hub,'words':words,'coords':coords})
    return projections


def main():
    parser=ArgumentParser(); parser.add_argument('--native',action='store_true'); parser.add_argument('--gram',action='store_true'); parser.add_argument('--code',type=int,nargs='*'); args=parser.parse_args()
    data=[]
    for r in json.loads((HERE/'triangle_core_moments.json').read_text()):
        if r['outcome']=='sat' and (not args.code or r['code'] in args.code): data.extend(tables(r['code']))
    if args.native:
        for row in data:
            print(6,27,row['case'],*row['words'])
            if args.gram:
                for i,x in enumerate(row['coords']):
                    g=[]
                    for j,y in enumerate(row['coords']):
                        p=sum(a*b for a,b in zip(x,y))
                        if p%6: raise ArithmeticError('projected denominator')
                        g.append((20 if i==j else 2)-p//6)
                    print(*g)
    else:
        print('X codes',sorted({r['case']//10 for r in data})); print('Number of projection profiles',len(data));
        (HERE/'a5_core_tables.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')


if __name__=='__main__': main()
