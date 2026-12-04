"""Verify the signed and unsigned 2-orbit equations on both existing host graphs."""
from itertools import product,combinations
import json
from fixed_actions import action_cases


def check_graph(directions):
    n=len(directions);d=len(directions[0]);field=list(product(range(3),repeat=d))
    add=lambda x,y:tuple((a+b)%3 for a,b in zip(x,y))
    neg=lambda x:tuple(-a%3 for a in x)
    D=set(directions)|set(map(neg,directions))
    near=lambda x,y:add(x,neg(y)) in D
    T=directions
    pairs=[]
    for i,j in combinations(range(n),2):
        for signed in (directions[j],neg(directions[j])):pairs.append(add(directions[i],signed))
    assert len(set(pairs+list(map(neg,pairs))+T+list(map(neg,T))))==len(field)-1
    b=len(pairs)
    U=[[int(near(t,x))+int(near(t,neg(x))) for x in pairs] for t in T]
    N=[[int(near(t,x))-int(near(t,neg(x))) for x in pairs] for t in T]
    C=[[int(near(y,x))+int(near(y,neg(x))) for x in pairs] for y in pairs]
    M=[[int(near(y,x))-int(near(y,neg(x))) for x in pairs] for y in pairs]
    mat=lambda A,B:[[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
    tr=lambda A:list(zip(*A))
    k=2*n
    for i,j in product(range(b),repeat=2):
        assert sum(M[i][p]*M[p][j] for p in range(b))+M[i][j]+sum(N[p][i]*N[p][j] for p in range(n))==(k-2)*int(i==j)
        assert sum(C[i][p]*C[p][j] for p in range(b))+C[i][j]+sum(U[p][i]*U[p][j] for p in range(n))==(k-2)*int(i==j)+4
    assert all(sum(C[i][j]==2 for j in range(b))==1 for i in range(b))
    assert all(not v for row in mat(N,M) for v in row)
    uc=mat(U,C)
    assert all(uc[i][j]==4-2*U[i][j] for i,j in product(range(n),range(b)))
    return {"points":len(field),"directions":n,"nonfixed_outer_orbits":b,
            "verified_mate_pairs":b//2,"square_equations":2*b*b}


if __name__=="__main__":
    c=(1,0,0,0,0);cols=[]
    for _ in range(11):
        cols.append(c);a,b,d,e,t=c;c=(t,(a+t)%3,(b+2*t)%3,(d+t)%3,e)
    out={"conway_fixed_action_cases":action_cases(),"rook":check_graph([(1,0),(0,1)]),"golay":check_graph(cols)}
    assert len(out["conway_fixed_action_cases"])==1
    print(json.dumps(out,indent=2))

