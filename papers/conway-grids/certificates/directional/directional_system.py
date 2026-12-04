"""Independently regenerate the directional-incidence matrix with integers."""

from collections import Counter
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
from red_grid_cone import cost,graphical
import disjoint_red_lines as line


@lru_cache(None)
def degree_edge_profiles():
    records=set()
    for ascending in combinations_with_replacement((0,1,2,3,4,6),7):
        if ascending.count(6)>1 or sum(ascending)%2 or sum(ascending)>30 or not graphical(ascending):
            continue
        d=tuple(reversed(ascending))
        def visit(i,rest,signature):
            if i==7:
                records.add((ascending,tuple(sorted(signature.items()))))
                return
            eligible=[j for j in range(i+1,7) if rest[j]>0]
            for ns in combinations(eligible,rest[i]):
                tail=list(rest)
                tail[i]=0
                marks=signature.copy()
                for j in ns:
                    tail[j]-=1
                    marks[(d[j],d[i])]+=1
                if all(tail[j]<=5-i for j in range(i+1,7)):
                    visit(i+1,tail,marks)
        visit(0,d,Counter())
    return sorted(records)


class IntegerSystem:
    def __init__(self):
        self.rows=[]
        self.variables=0

    def variable(self):
        j=self.variables
        self.variables+=1
        return j

    def row(self,kind,rhs,terms=()):
        j=len(self.rows)
        self.rows.append((kind,rhs,{}))
        for col,c in terms:
            self.add(j,col,c)
        return j

    def add(self,row,col,c):
        if not c:
            return
        co=self.rows[row][2]
        co[col]=co.get(col,0)+c
        if not co[col]:
            del co[col]


def build(g,R,root_bound=False):
    line.COMMON_LIMIT=9
    line.COMMON_DENOMINATOR=4
    m=121-g
    allowance=252*m-16*(198-3*R)
    graphs=[(d,c) for d,c in degree_edge_profiles() if cost(d)-16*(2-d.count(6))<=allowance]
    model=IntegerSystem()
    baseline=[model.row('eq',n) for n in line.target(g,R)]
    keys=sorted({k for _,c in graphs for k,_ in c})
    occ={k:model.row('eq',0) for k in keys}
    moments={k:model.row('eq',0) for k in keys}
    bounds={k:(min(sum(d)//2 for d,c in graphs if dict(c).get(k)),
               max(sum(d)//2 for d,c in graphs if dict(c).get(k))) for k in keys}
    crossing=model.row('le',252*m)
    def addcol(v,coefficients):
        for row,n in zip(baseline,coefficients):
            model.add(row,v,n)
    for d,c in graphs:
        v=model.variable()
        e=sum(d)//2
        addcol(v,line.point_column(d))
        model.add(crossing,v,cost(d))
        for k,n in c:
            model.add(occ[k],v,-n)
            model.add(moments[k],v,-e*n)
    for (kind,key),col in line.catalogue(g).items():
        if kind in ('line','slack'):
            addcol(model.variable(),col)
    seq=list(combinations_with_replacement((1,2,3,4,6),3))
    root_grid=[]
    for i,rt in enumerate(seq):
        rr=Counter(rt)
        for ct in seq[:i+1]:
            cc=Counter(ct)
            if 6 in rt and 6 in ct:
                continue
            if any(tuple(sorted((r,s))) not in occ for r,s in product(rr,cc)):
                continue
            y=model.variable()
            a=rr[6]+cc[6]
            addcol(y,line.grid_column(a))
            if a in (2,3):
                root_grid.append((y,4 if a==2 else 9))
            cell={}
            for r,s in product(rr,cc):
                h,v,e=(model.variable() for _ in range(3))
                cell[r,s]=h,v,e
                k=tuple(sorted((r,s)))
                n=rr[r]*cc[s]
                a=r+s-1
                model.add(occ[k],y,n)
                model.add(moments[k],e,n)
                lo,hi=bounds[k]
                model.row('le',0,((e,-1),(y,lo)))
                model.row('le',0,((e,1),(y,-hi)))
                model.row('le',0,((h,1),(e,-1),(y,a)))
                model.row('le',0,((v,1),(e,-1),(y,a)))
                model.row('le',0,((h,-1),(v,-1),(e,1),(y,-a)))
                for col,coef in ((h,2*n),(v,2*n),(e,-2*n),(y,2*n*a)):
                    model.add(crossing,col,coef)
            for r,s in product(rr,cc):
                n=rr[r]*cc[s]
                vs=[(cell[r,k][1],c-int(k==s)) for k,c in cc.items()]
                hs=[(cell[k,s][0],c-int(k==r)) for k,c in rr.items()]
                model.row('le',0,vs+[(y,-(12-2*s))])
                model.row('le',0,hs+[(y,-(12-2*r))])
                for axis,terms in ((s,vs),(r,hs)):
                    if axis<=2:
                        model.add(crossing,y,n*(12-2*axis))
                        for z,w in terms:
                            model.add(crossing,z,-n*w)
    if root_bound:
        model.row('le',6*R,root_grid)
    return model
