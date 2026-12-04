"""Exact check of a finite signed perturbation of the continuous reflection.

All matrix, polynomial, and support comparisons take place in the rationals.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def need(condition,message):
    if not condition:
        raise ArithmeticError(message)


def partition(inner,outer,width,bend=F(0),outer_power=1):
    base=[F(j,inner) for j in range(inner+1)]
    return [s+bend*s*(1-s)*(2*s-1) for s in base] + [
        1+width*F(j,outer)**outer_power for j in range(1,outer+1)]


def sign_rows(grid,inner,subdivision):
    size=len(grid)-1
    @lru_cache(None)
    def weights(t):
        return tuple(min(F(1),max(F(0),(grid[i+1]-t)/(grid[i+1]-grid[i]))) for i in range(size))
    def single(t,u):
        return ((F(1),weights(t),weights(u)),)
    # All forbidden grid knots. Whole rectangles follow by bilinear interpolation.
    for i,t in enumerate(grid):
        for u in grid[i:]:
            if t+u>=1:
                yield single(t,u)
    # Each cut rectangle has an upper boundary linear in t and an oblique
    # boundary of degree at most two, covered by its Bernstein coefficients.
    for i in range(inner):
        j=inner-1-i
        if j<i:
            continue
        for h in range(subdivision):
            t=grid[i]+(grid[i+1]-grid[i])*F(h,subdivision)
            s=grid[i]+(grid[i+1]-grid[i])*F(h+1,subdivision)
            u,v=1-t,1-s
            yield single(t,u)
            yield single(s,v)
            yield ((F(1,2),weights(t),weights(v)),(F(1,2),weights(s),weights(u)))


def form(mat,coefficients):
    return sum(weight*sum(ti*mat[i][j]*uj for i,ti in enumerate(a) if ti
                          for j,uj in enumerate(b) if uj) for weight,a,b in coefficients)


def check_positive(matrix):
    # Clear all denominators. Fraction-free symmetric elimination reads each
    # leading principal determinant in order (Sylvester's criterion).
    common=lcm(*(entry.denominator for line in matrix for entry in line))
    a=[[int(z*common) for z in line] for line in matrix]
    old=1
    for i in range(len(a)):
        pivot=a[i][i]
        if pivot<=0:
            return False
        for u in range(i+1,len(a)):
            for v in range(u,len(a)):
                num=pivot*a[u][v]-a[u][i]*a[i][v]
                value,rem=divmod(num,old)
                need(not rem,"nonexact determinant division")
                a[u][v]=a[v][u]=value
        old=pivot
    return True


def verify(path=HERE/"reflected-matrix.json"):
    record=json.loads(Path(path).read_text(encoding="utf-8"))
    inner,outer,subdiv=record["inner"],record["outer"],record["subdivision"]
    width=F(record["width"])
    cap=F(record["constant"])
    need(inner>0 and outer>=1 and width>0 and subdiv>=1 and 0<cap<1,"domain")
    grid=partition(inner,outer,width,F(record.get("bend","0")),record.get("outer_power",1))
    need(all(a<b for a,b in zip(grid,grid[1:])) and all(grid[i]+grid[inner-i]==1 for i in range(inner+1)),"symmetric positive grid")
    n=len(grid)-1
    denom=record["scale"]
    need(isinstance(denom,int) and denom>0,"entry scale")
    need(len(record["integers"])==n and all(len(row)==n and all(isinstance(k,int) for k in row)
                                            for row in record["integers"]),"matrix shape")
    M=[[F(z,denom) for z in row] for row in record["integers"]]
    need(all(M[i][j]==M[j][i] for i in range(n) for j in range(n)),"symmetry")
    seen=0
    for row in sign_rows(grid,inner,subdiv):
        need(form(M,row)<=0,"positive forbidden Bernstein coefficient")
        seen+=1
    delta=[grid[j+1]-grid[j] for j in range(n)]
    mids=[(grid[j+1]+grid[j])/2 for j in range(n)]
    mass=1+sum(M[i][j]*mids[i]*mids[j] for i in range(n) for j in range(n))
    spectral_bound=cap*mass
    need(mass>0 and spectral_bound>1,"the uninvolved reflection complement")
    # The unnormalised basis on each interval is (1,t-mid). Its Gram matrix
    # H is diagonal. The integrated derivative vector of its ramp is
    # H B = (-mid,-delta^2/12). Reflection changes sign on the linear basis.
    h=[z for v in delta for z in (v,v**3/12)]
    b=[z for i in range(n) for z in (-mids[i],-delta[i]**2/12)]
    dim=2*n
    a=[[b[i]*M[i//2][j//2]*b[j] for j in range(dim)] for i in range(dim)]
    for i in range(inner):
        for parity in (0,1):
            ix=2*i+parity
            jx=2*(inner-1-i)+parity
            a[ix][jx]+=h[ix]*(1 if parity==0 else -1)
    need(all(a[i][j]==a[j][i] for i in range(dim) for j in range(dim)),"reflected block")
    for sign in (-1,1):
        pencil=[[sign*a[i][j]+(spectral_bound*h[i] if i==j else 0)
                 for j in range(dim)] for i in range(dim)]
        need(check_positive(pencil),f"spectral endpoint {sign}")
    print(f"Reflection with {inner} interior and {outer} exterior intervals; {seen} exact sign checks.")
    print(f"Both rational symmetric pencils of order {dim} are positive definite.")
    print(f"Weighted main coefficient {mass}; uniform upper constant strictly below {cap}.")
    return cap


if __name__=="__main__":
    verify()

