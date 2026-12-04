"""Verify the signed-axis shells; enumerate their complete three-axis projection profiles."""
from argparse import ArgumentParser
from itertools import combinations,product
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
PAIRS=list(combinations(range(6),2))
def prod(x,y): return x[0]*y[0]+3*sum(a*b for a,b in zip(x[1:],y[1:]))


def shell(m):
    return [(4,)+(0,)*m]+[(-2,)+tuple(2*s*(j==i) for j in range(m)) for i in range(m) for s in (-1,1)]


def representation(m,code):
    total=shell(m); x=[[0]*6 for _ in range(6)]
    for b,(i,j) in enumerate(PAIRS):x[i][j]=x[j][i]=(code>>b)&1
    chosen=[]
    def rec():
        k=len(chosen)
        if k==6:return tuple(chosen)
        for v in total:
            if v in chosen or any(prod(v,w)!=4-12*x[k][j] for j,w in enumerate(chosen)):continue
            chosen.append(v);ans=rec()
            if ans is not None:return ans
            chosen.pop()
        return None
    seed=rec()
    if seed is None:return None
    obtained=set(seed)
    while True:
        old=list(obtained)
        for a,b in combinations(old,2):
            if prod(a,b)==-8:obtained.add(tuple(-u-v for u,v in zip(a,b)))
            if prod(a,b)==4:
                r=tuple(u-v for u,v in zip(a,b))
                for c in old:
                    q=prod(c,r)
                    if q%12:raise ArithmeticError('root pairing')
                    obtained.add(tuple(v-q//12*z for v,z in zip(c,r)))
        if len(obtained)==len(old): break
    return seed if obtained==set(total) else None


def d3_tables(code):
    seed=representation(3,code)
    if not seed:return []
    total=shell(3); missing=list(set(total)-set(seed))
    if len(missing)!=1:raise ArithmeticError('one missing signed-axis orbit')
    out=[]
    for u in range(6):
        coords=missing+[(-2,0,0,0)]*6
        for v in product((-1,1),repeat=3):
            coords.extend([(1,)+v]*(u if v.count(-1)%2==0 else 5-u))
        if len(coords)!=27:raise ArithmeticError('33-cell profile')
        rows=[]
        for v in coords:
            scores=[(4-prod(v,w))//12 for w in seed]
            if any(4-prod(v,w)!=12*s or s not in (0,1) for w,s in zip(seed,scores)):
                raise ArithmeticError('fixed-triangle adjacency')
            rows.append((sum(s<<j for j,s in enumerate(scores)),v))
        rows.sort();out.append({'case':code*10+u,'words':[w for w,_ in rows],'coords':[v for _,v in rows]})
    return out


def main():
    p=ArgumentParser();p.add_argument('--native',action='store_true');p.add_argument('--gram',action='store_true');p.add_argument('--code',nargs='*',type=int);a=p.parse_args()
    # These are the seven cases outside the two exceptional shells; the zero graph is also checked.
    assignment={3:(656,671),4:(36,63),5:(1,31)};data=[]
    for m,cs in assignment.items():
        for c in cs:
            if a.code and c not in a.code:continue
            if representation(m,c) is None:raise ArithmeticError((m,c))
            if m==3:data+=d3_tables(c)
    if a.native:
        for r in data:
            print(6,27,r['case'],*r['words'])
            if a.gram:
                for i,v in enumerate(r['coords']):
                    print(*((40 if i==j else 4)-prod(v,w) for j,w in enumerate(r['coords'])))
    else:
        print('verified axis-shell graph codes',assignment);print('three-axis profiles',len(data))
        (HERE/'d3_core_tables.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')


if __name__=='__main__':main()
