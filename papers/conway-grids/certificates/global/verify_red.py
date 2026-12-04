"""Verify integer contradictions for the number of triangles contained in six grids."""
import json
from pathlib import Path
from verify import build


def extended(lo, split=None, threshold=5):
    sys, points, grids, shares=build(keep_histograms=True)
    red, shift=sys.columns-2,sys.columns-1
    g=(16*lo+2)//3
    for i,b in ((1,9*(121-g)),(3,g),(6,252*(121-g)),(7,252*(121-g)),(19,99*g)):
        sense,_,entries=sys.rows[i]
        sys.rows[i]=sense,b,entries
    sys.row('<=',107-g,[(shift,1)])
    sys.row('<=',-lo,[(red,-1)])
    for ds,profile,x in points:
        if sum(ds)//2>14:sys.row('<=',0,[(x,1)])
    ties=sys.row('<=',0,[(red,-2)])
    nred={}
    for aa,bb,y,cells in grids:
        a,b=aa.count(6),bb.count(6);nred[y]=a+b
        sys.add(ties,y,3*(int(a==2)+int(b==2))+6*(int(a==3)+int(b==3)))
        if a*b:sys.row('<=',0,[(y,1)])
    sys.row('<=',20,[(red,1)])

    nonsingle=sys.row('<=',0,[(red,-1)])
    five=sys.row('<=',0)
    for aa,bb,y,cells in grids:
        for ds in (aa,bb):
            a=ds.count(6)
            if a in (2,3):
                sys.add(nonsingle,y,a);sys.add(five,y,5*a)
            if a==1 and max(v for v in ds if v!=6)<=3:
                sys.add(five,y,-1)
    for d in (1,2,3,4):
        row=sys.row('<=',0)
        for ds,profile,x in points:sys.add(row,x,-ds.count(d))
        for aa,bb,y,cells in grids:
            sys.add(row,y,3*sum(z.count(d) for z in (aa,bb) if 6 in z))

    flags=[(z,nred[y]*size*int(u>0)) for z,y,r,s,e,u,size in shares]
    flags += [(y,-4*int(j==2)-12*int(j==3)) for y,j in nred.items()]
    sys.row('<=',lo*lo,[(col,-a) for col,a in flags]+[(red,2*lo+17)])
    sys.row('<=',-lo*20,flags+[(red,-(lo+20+17))])

    if split is not None:
        capacities={}
        for ds,profile,x in points:
            e,u=sum(ds)//2,ds.count(6)
            for d in (1,2,3,4):
                key=e,u,d
                if key not in capacities:capacities[key]=sys.row('<=',0)
                sys.add(capacities[key],x,-ds.count(d))
        red_axis={y:(6 in aa,6 in bb) for aa,bb,y,cells in grids}
        for z,y,r,s,e,u,size in shares:
            a,b=red_axis[y]
            if a==b:continue
            d=r if a else s
            if d!=6:sys.add(capacities[e,u,d],z,size)
        three=[(y,1) for aa,bb,y,cells in grids if 3 in (aa.count(6),bb.count(6))]
        if split=='low':
            sys.row('<=',threshold-1,three)
        else:
            assert split=='high'
            sys.row('<=',-threshold,[(y,-1) for y,_ in three])
            for ds,profile,x in points:
                if sum(v in (1,2,3) for v in ds)<threshold-int(6 in ds):
                    sys.row('<=',0,[(x,1)])
    return sys


def check(lo, split, path):
    sys=extended(lo,split)
    data=json.loads(Path(__file__).with_name(path).read_text(encoding='ascii'))
    assert (len(sys.rows),sys.columns)==(data['rows'],data['columns']) and data['bound']==3000
    coeff=[0]*sys.columns;rhs=0;seen=set()
    for i,w in data['terms']:
        assert type(i) is int and 0<=i<len(sys.rows) and i not in seen and type(w) is int and w!=0
        seen.add(i);sense,b,entries=sys.rows[i]
        assert sense=='=' or w>0
        rhs+=b*w
        for j,a in entries.items():coeff[j]+=w*a
    fix=sum(-v for v in coeff if v<0)
    assert fix==data['correction'] and rhs+3000*fix==data['upper']<0
    return {'rows':len(sys.rows),'columns':sys.columns,'terms':len(seen),'raw':rhs,
            'correction':fix,'final':rhs+3000*fix}

def verify():
    return {'red_upper_bound':14, 'low':check(15,'low','tier-witness-15-5-low.json'),
            'high':check(15,'high','tier-witness-15-5-high.json')}


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    print(json.dumps(verify()))

