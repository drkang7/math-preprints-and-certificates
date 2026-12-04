"""Independent exact check of a reflected-ramp Linnik certificate.

The JSON file is the only input shared with the first verifier. This version
optimizes the quadratic on each clipped cell edge at its rational stationary
point. It uses an uncentered affine basis on each bin. Decimal Cholesky only
proposes a change of basis; exact integer diagonal dominance proves positivity.
"""
from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import lcm
from pathlib import Path
import json


def must(ok,detail):
    if not ok:
        raise ArithmeticError(detail)


def read(path):
    payload=Path(path).read_bytes()
    r=json.loads(payload)
    inside,outside=r['inner'],r['outer']
    must(type(inside) is int and inside>=1 and type(outside) is int and outside>=1,'bin counts')
    power=r.get('outer_power',1)
    must(type(power) is int and power>=1,'outer power')
    bend=F(r.get('bend',0))
    wide=F(r['width'])
    must(wide>0,'outer width')
    # Equivalent divided cubic form (avoids floating-point input).
    grid=[]
    for j in range(inside+1):
        u=F(j,inside)
        grid.append((1-bend)*u+3*bend*u*u-2*bend*u*u*u)
    for j in range(1,outside+1):
        grid.append(1+wide*F(j,outside)**power)
    must(grid[0]==0 and grid[inside]==1 and
         all(grid[i]<grid[i+1] for i in range(inside+outside)),'ordered interior/exterior partition')
    must(all(grid[j]+grid[inside-j]==1 for j in range(inside+1)),'reflection of interior')
    matrix=r['integers']
    s=len(grid)-1
    must(len(matrix)==s and all(len(v)==s and all(type(z) is int for z in v) for v in matrix),'entry array')
    must(all(matrix[i][j]==matrix[j][i] for i in range(s) for j in range(i)),'entry symmetry')
    scale=r['scale']
    must(type(scale) is int and scale>0,'entry denominator')
    cap=F(r['constant'])
    must(0<cap<1,'range of the claimed normalized bound')
    return grid,inside,matrix,scale,cap,sha256(payload).hexdigest()


def exterior(grid,M):
    s=len(M)
    # At knot i the vector of ramps has zeros before i and ones from i onward.
    # Suffix sums are therefore the exact integer corner values in matrix units.
    corners=[[0]*(s+1) for _ in range(s+1)]
    for i in range(s-1,-1,-1):
        for j in range(s-1,-1,-1):
            corners[i][j]=M[i][j]+corners[i+1][j]+corners[i][j+1]-corners[i+1][j+1]
    checked=edges=vertices=0
    for i in range(s+1):
        for j in range(s+1):
            if grid[i]+grid[j]>=1:
                must(corners[i][j]<=0,('positive forbidden knot',i,j))
                checked+=1
    for i in range(s):
        a,b=grid[i:i+2]
        for j in range(s):
            c,d=grid[j:j+2]
            left,right=max(a,1-d),min(b,1-c)
            if right<=left:
                continue
            z00,z10,z01,z11=corners[i][j],corners[i+1][j],corners[i][j+1],corners[i+1][j+1]
            def on_line(t):
                x=(t-a)/(b-a)
                y=(1-t-c)/(d-c)
                return (1-x)*((1-y)*z00+y*z01)+x*((1-y)*z10+y*z11)
            f0,f1=on_line(left),on_line(right)
            mid=on_line((left+right)/2)
            A=2*(f0+f1-2*mid)
            B=f1-f0-A
            must(max(f0,f1)<=0,('positive endpoint on boundary',i,j))
            if A<0:
                root=-B/(2*A)
                if 0<root<1:
                    must(f0+B*root+A*root*root<=0,('positive interior tangency',i,j))
                    vertices+=1
            edges+=1
    return checked,edges,vertices


def forms(grid,m,M,scale,cap):
    n=len(M)
    dx=[b-a for a,b in zip(grid,grid[1:])]
    v=[a+h/2 for a,h in zip(grid,dx)]
    mass=1+sum(v[i]*M[i][j]*v[j] for i in range(n) for j in range(n))/scale
    beta=cap*mass
    must(mass>0 and beta>1,'normalization or infinite complement')
    # On block i take the functions 1 and (t-a_i)/Delta_i.
    gb=((F(1),F(1,2)),(F(1,2),F(1,3)))
    rb=((F(1),F(1,2)),(F(1,2),F(1,6)))
    col=[(-(a+h/2),-(a/2+h/3)) for a,h in zip(grid,dx)]
    out=[]
    for sign in (1,-1):
        A=[]
        for u in range(2*n):
            i,ui=divmod(u,2)
            row=[]
            for t in range(2*n):
                j,uj=divmod(t,2)
                hterm=beta*dx[i]*gb[ui][uj] if i==j else F(0)
                rterm=dx[i]*rb[ui][uj] if i<m and j==m-i-1 else F(0)
                pterm=col[i][ui]*col[j][uj]*M[i][j]/scale
                row.append(hterm+sign*(rterm+pterm))
            A.append(row)
        must(all(A[i][j]==A[j][i] for i in range(2*n) for j in range(i)),'pencil symmetry')
        out.append(A)
    return mass,beta,out


def propose(A,bits,digits):
    # No mathematical conclusion is drawn from these rounded operations.
    # Even an erroneous suggested matrix is checked by congruence below.
    n=len(A)
    with localcontext() as ctx:
        ctx.prec=digits
        dec=lambda v: Decimal(v.numerator)/Decimal(v.denominator)
        L=[[Decimal(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                x=dec(A[i][j])-sum((L[i][k]*L[j][k] for k in range(j)),Decimal(0))
                if i==j:
                    if x<=0:
                        return None
                    L[i][i]=x.sqrt()
                else:
                    L[i][j]=x/L[j][j]
        inv=[[Decimal(0)]*n for _ in range(n)]
        for i in range(n):
            inv[i][i]=1/L[i][i]
            for j in range(i):
                inv[i][j]=-sum((L[i][k]*inv[k][j] for k in range(j,i)),Decimal(0))/L[i][i]
        q=Decimal(1<<bits)
        return [[int((q*v).to_integral_value()) for v in row] for row in inv]


def exact_congruence(A,W):
    n=len(A)
    if W is None or any(W[i][i]==0 or any(W[i][j] for j in range(i+1,n)) for i in range(n)):
        return False
    scale=lcm(*(a.denominator for row in A for a in row))
    integer=[[a.numerator*(scale//a.denominator) for a in row] for row in A]
    WA=[[sum(W[i][u]*integer[u][j] for u in range(i+1)) for j in range(n)] for i in range(n)]
    off=[0]*n
    diag=[0]*n
    for i in range(n):
        for j in range(i+1):
            a=sum(W[j][u]*WA[i][u] for u in range(j+1))
            if i==j:
                diag[i]=a
            else:
                off[i]+=abs(a)
                off[j]+=abs(a)
    # Integer check stronger than positive strict diagonal dominance.
    return all(diag[i]>2*off[i] for i in range(n))


def positiveness(A):
    for bits,digits in ((60,45),(130,90),(260,180),(520,350)):
        W=propose(A,bits,digits)
        if exact_congruence(A,W):
            return bits
    raise ArithmeticError('no certified positive congruence for this pencil')


def verify(path):
    grid,m,M,s,cap,sig=read(path)
    knots,edges,vertices=exterior(grid,M)
    mass,beta,A=forms(grid,m,M,s,cap)
    bits=[positiveness(a) for a in A]
    print(f'SHA256 {sig}; {m} inner and {len(M)-m} outer intervals.')
    print(f'Clipped bilinear cells: {knots} admissible knots, {edges} diagonal segments, '
          f'{vertices} concave interior maxima.')
    print(f'Two order-{2*len(M)} affine-basis pencils pass exact integer diagonal dominance '
          f'after independent invertible dyadic congruences (bits {bits}).')
    print(f'Weighted mass {mass}, cap {cap}, spectral threshold {beta}. PASS.')
    return cap


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('certificate',nargs='?',default=Path(__file__).with_name('reflected-matrix.json'))
    args=p.parse_args()
    verify(args.certificate)
