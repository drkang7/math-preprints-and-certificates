"""Point, line, and grid marginals for pairwise disjoint red triangles."""

from itertools import product
from functools import lru_cache
from pathlib import Path
import sys
import json
from red_grid_cone import cost,point_graphs,dot


HERE=Path(__file__).resolve().parent
COMMON_LIMIT=3
COMMON_DENOMINATOR=1
TANGENTS=tuple(f'tangent{k}' for k in range(12))
COLS=('points','deficit','energy','weight','red','grids','red_grid',
      'd0','d1','d2','d3','d4','rd0','rd1','rd2','rd3','rd4',
      'cross1','cross2','cross3','parallel1','parallel2','blank',
      'covered1','covered2','hole_edges','strong_pairs')+TANGENTS


def vector(**kwargs):
    return tuple(kwargs.get(t,0) for t in COLS)


def point_column(d):
    e=sum(d)//2
    s=11-e
    r=d.count(6)
    counts={f'd{i}':-d.count(i) for i in range(5)}
    counts.update({f'rd{i}':-r*d.count(i) for i in range(5)})
    return vector(points=1,deficit=s,energy=s*s,weight=cost(d),red=r,**counts)


def line_column(r,k,g1,g2,g3,h1,h2,blank):
    counts={f'd{r}':3,f'rd{r}':k}
    hole_edges=(3-k)*(2-k)//2
    counts.update({u:2*COMMON_LIMIT*hole_edges for u in TANGENTS})
    return vector(**counts,cross1=g1,cross2=g2,cross3=g3,parallel1=h1,parallel2=h2,
                  blank=blank,covered1=(k-1)*g1-k*h1,covered2=(k-2)*g2-k*h2,
                  hole_edges=hole_edges)


def grid_column(a):
    strong=a*(a-1)//2
    counts={u:(4*k*COMMON_DENOMINATOR-4*COMMON_LIMIT)*strong-6*COMMON_DENOMINATOR*int(a==3)
            for k,u in enumerate(TANGENTS)}
    if a:
        counts[f'cross{a}']=-3
    else:
        counts['blank']=-6
    if a in (1,2):
        counts[f'parallel{a}']=-(3-a)
    return vector(grids=1,red_grid=a,strong_pairs=strong,**counts)


@lru_cache(None)
def catalogue(g):
    rows={}
    for d,_ in point_graphs(121-g):
        if d.count(6)<=1:
            rows[('point',d)]=point_column(d)
    for r in range(5):
        for g1,g2,g3,h1,h2 in product(range(r+1),repeat=5):
            k=g1+2*g2+3*g3
            blank=r-g1-g2-g3-h1-h2
            if k>3 or blank<0:
                continue
            tag=('line',(r,k,g1,g2,g3,h1,h2,blank))
            rows[tag]=line_column(r,k,g1,g2,g3,h1,h2,blank)
    for a in range(4):
        rows[('grid',a)]=grid_column(a)
    for t in ('energy','weight','hole_edges','strong_pairs')+TANGENTS:
        rows[('slack',t)]=vector(**{t:1})
    return rows


def target(g,R):
    m=121-g
    holes=99-3*R
    edge_cap=min(holes*(holes-1)//2, (27*holes+holes*holes)//18,7*holes)
    strong=min((R*R+3*R)//6, max(p for p in range(6*R+1)
                if 2*p<=5*R or (2*p-5*R)**2<=R*((4*R-123)*R+56*holes)))
    tan={u:R*(COMMON_DENOMINATOR*k*(k+1)+COMMON_LIMIT*(R-37))+14*COMMON_LIMIT*holes
         for k,u in enumerate(TANGENTS)}
    return vector(points=99,deficit=9*m,energy=99*m,weight=252*m,red=3*R,grids=g,red_grid=6*R,
                  hole_edges=edge_cap,strong_pairs=strong,**tan)


