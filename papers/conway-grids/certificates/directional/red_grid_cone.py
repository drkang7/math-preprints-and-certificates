"""Integer incidence columns for the global Conway red-grid obstruction."""

from itertools import combinations, combinations_with_replacement, product
from functools import lru_cache


HEAVY = ((1, 3), (2, 2), (2, 3), (3, 3))
LIGHT = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2))
NAMES = ('points', 'deficit', 'square', 'cost', 'red', 'light', 'appear',
         'rr', 'cover0', 'cover1', 'cover2', 'transport', 'base0', 'base1')
LE = (2, 3, 8, 9, 10, 11, 12, 13)


def pairs(n):
    return n*(n-1)//2


def graphical(degrees):
    d=sorted(degrees,reverse=True)
    return all(sum(d[:k]) <= k*(k-1)+sum(min(x,k) for x in d[k:]) for k in range(1,8))


def cost(degrees):
    e=sum(degrees)//2
    return 4*(pairs(e)-sum(pairs(t) for t in degrees)-5*e+35) + sum(max(0,2-t)*(12-2*t) for t in degrees)


def point_graphs(m):
    def low_energy(k,s):
        q,r=divmod(s,k)
        return (k-r)*q*q+r*(q+1)**2
    def permitted(d):
        e=sum(d)//2
        s=11-e
        return (sum(d)%2==0 and not 5 in d and d.count(6)<=2 and e<=15
            and s*s+low_energy(14,3*s+m)+low_energy(84,8*m-4*s)<=99*m)
    result=set()
    for d in combinations_with_replacement((0,1,2,3,4,6),7):
        if permitted(d) and graphical(d):
            result.add((d,(0,0,0)))
    for a,b,c,z in product(range(6), repeat=4):
        if a+b+c+z!=5:
            continue
        edges=[(0,1)]
        for v in range(2,2+a+b):
            edges.append((0,v))
        for v in list(range(2,2+a))+list(range(2+a+b,2+a+b+c)):
            edges.append((1,v))
        degrees=[sum(v in e for e in edges) for v in range(7)]
        if not permitted(degrees):
            continue
        covers=[0,0,0]
        for v,w in edges:
            if degrees[v]+degrees[w]-1==len(edges):
                covers[int(degrees[v]==6)+int(degrees[w]==6)]+=1
        result.add((tuple(sorted(degrees)),tuple(covers)))
    return sorted(result)


@lru_cache(None)
def cells(kind):
    a,b=kind
    inside=[0,0,0]
    required=[0,0,0]
    for i,j in product(range(3),repeat=2):
        row,col=(i<a),(j<b)
        r=int(row)+int(col)
        inside[r]+=1
        if a>row and b>col:
            required[r]+=1
    return inside,required


@lru_cache(None)
def columns(g):
    m=121-g
    result=set()
    for d,c in point_graphs(m):
        s=11-sum(d)//2
        r=d.count(6)
        result.add((1,s,s*s,cost(d),r,0,0,int(r==2),-c[0],-c[1],-c[2],0,-int(r==0),-int(r==1)))
    for a,b in LIGHT:
        demand=cells((a,b))[1]
        result.add((0,0,0,0,0,1,a+b,-a*b,*demand,pairs(a+b),0,0))
    for j in LE:
        result.add(tuple(int(i==j) for i in range(len(NAMES))))
    return sorted(result)


@lru_cache(None)
def edge_columns(g,h):
    result=set()
    old=columns(g)
    for col in old:
        extra=0
        if col[5]==1:
            extra=6*col[11]+2*(13-h)*col[7]
        result.add((*col,extra))
    result.add((0,)*len(NAMES)+(1,))
    return sorted(result)


def base_compatibility(f,tau):
    if sum(f)<=1:
        return True
    if f[3]:
        return False
    if f[2] and tau<=4:
        return False
    if f[1] and tau<=3:
        return False
    return True


def candidates(g,tau,compatibility=False):
    m=121-g
    assert all(cost(d)>=16*(2-d.count(6)) for d,_ in point_graphs(m))
    for n13,n22,n23,n33 in product(range(12),repeat=4):
        f=(n13,n22,n23,n33)
        h=sum(f)
        if h>11 or (compatibility and not base_compatibility(f,tau)):
            continue
        B=sum((a+b)*n for (a,b),n in zip(HEAVY,f))
        hrr=sum((a*b)*n for (a,b),n in zip(HEAVY,f))
        inside=[sum(n*cells(t)[0][i] for t,n in zip(HEAVY,f)) for i in range(3)]
        required=[sum(n*cells(t)[1][i] for t,n in zip(HEAVY,f)) for i in range(3)]
        for R in range(max(B,66-(21*m//4)),67):
            U=R-B
            low=g-h
            occ=6*R-B
            if occ>3*low or 3*U>2*(99-9*h):
                continue
            tr=tau*pairs(h)+h*U+pairs(U)
            if tau==3:
                tr-=n22*(h-n22)+pairs(n22)
            if 2*occ-3*low>tr:
                continue
            rhs=(99,9*m,99*m,252*m,3*R,low,occ,hrr,-required[0],-required[1],-required[2],tr,-inside[0],-inside[1])
            yield (f,R),rhs


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def edge_targets(g,tau,compatibility=False):
    for (f,R),vec in candidates(g,tau,compatibility):
        h=sum(f)
        B=sum((a+b)*n for (a,b),n in zip(HEAVY,f))
        U=R-B
        base_cap=tau*pairs(h)
        if tau==3:
            base_cap-=f[1]*(h-f[1])+pairs(f[1])
        extra=6*(base_cap+h*U)+3*(12-h)*U
        yield (f,R),(*vec,extra)
