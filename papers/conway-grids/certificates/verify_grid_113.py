"""Independent integer replay of the 114-grid endpoint. No optimization library is used."""
from itertools import combinations_with_replacement,product
from pathlib import Path
import json


NAMES=("points","deficit","energy","weight","red","grids","incidences",
       *("d"+str(i) for i in range(5)),*("rd"+str(i) for i in range(5)),
       "b1","b2","b3","h1","h2","blank","balance1","balance2","hole_edges","unused",
       *("t"+str(i) for i in range(12)))


def pair(x):
    return x*(x-1)//2


def energy(count,total):
    a,b=divmod(total,count)
    return (count-b)*a*a+b*(a+1)**2


def column(**kw):
    return tuple(kw.get(k,0) for k in NAMES)


def domain():
    result=set()
    for inc in combinations_with_replacement((0,1,2,3,4,6),7):
        if sum(inc)%2 or inc.count(6)>1:continue
        deg=inc[::-1]
        if any(sum(deg[:i])>i*(i-1)+sum(min(v,i) for v in deg[i:]) for i in range(1,8)):continue
        e=sum(inc)//2;d=11-e
        if e>15 or d*d+energy(14,3*d+7)+energy(84,56-4*d)>693:continue
        w=4*(pair(e)-sum(pair(x) for x in inc)-5*e+35)+sum(max(0,2-x)*(12-2*x) for x in inc)
        flags={}
        for i in range(5):
            flags["d"+str(i)]=-inc.count(i)
            flags["rd"+str(i)]=-inc.count(6)*inc.count(i)
        result.add(column(points=1,deficit=d,energy=d*d,weight=w,red=inc.count(6),**flags))
    for r in range(5):
        for a,b,c,u,v in product(range(r+1),repeat=5):
            k=a+2*b+3*c;z=r-a-b-c-u-v
            if k>3 or z<0:continue
            h=pair(3-k)
            flags={"t"+str(j):18*h for j in range(12)}
            flags["d"+str(r)]=3;flags["rd"+str(r)]=k
            result.add(column(b1=a,b2=b,b3=c,h1=u,h2=v,blank=z,balance1=(k-1)*a-k*u,
                              balance2=(k-2)*b-k*v,hole_edges=h,**flags))
    for a in range(4):
        p=pair(a)
        flags={"t"+str(j):(16*j-36)*p-24*int(a==3) for j in range(12)}
        if a:flags["b"+str(a)]=-3
        if a in (1,2):flags["h"+str(a)]=a-3
        result.add(column(grids=1,incidences=a,blank=-6*int(a==0),**flags))
    for k in ("energy","weight","hole_edges",*("t"+str(j) for j in range(12))):
        result.add(column(**{k:1}))
    return result


def verify():
    m=7;ds=domain()
    cert=json.loads(Path(__file__).with_name("average-codegree-114.json").read_text(encoding="utf-8"))
    report={}
    for r in range(30,34):
        h=99-3*r
        tangent={"t"+str(j):r*(4*j*(j+1)+9*(r-37))+126*h for j in range(12)}
        b=column(points=99,deficit=9*m,energy=99*m,weight=252*m,red=3*r,grids=114,
                 incidences=6*r,hole_edges=min(pair(h),7*h,(27*h+h*h)//18),**tangent)
        y=cert[str(r)]
        assert len(y)==len(b) and all(type(t) is int for t in y) and y[NAMES.index("unused")]==0
        dot=lambda x:sum(a*b for a,b in zip(x,y))
        assert min(map(dot,ds))>=0 and dot(b)<0
        report[r]=dot(b)
    assert tuple(report.values())==(-223596,-244512,-400896,-7956)
    return {"distinct_necessary_columns_without_unused_slack":len(ds),"separating_products":report}


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    print(json.dumps(verify()))

