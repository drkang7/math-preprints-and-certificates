"""Audit word sizes, fourth-power resets, and reduction modulo the NTT prime."""
from math import factorial,isqrt
from fractions import Fraction as F


def need(condition, context):
    if not condition:
        raise ArithmeticError(context)


def audit():
    N=10**9
    min_t=isqrt(isqrt(2**27+2))
    max_d=isqrt(N//min_t)+3
    phi=list(range(max_d+1))
    mu=[1]*(max_d+1)
    for p in range(2,max_d+1):
        if phi[p]==p:
            for d in range(p,max_d+1,p):
                phi[d]-=phi[d]//p
                mu[d]*=-1
            for d in range(p*p,max_d+1,p*p):
                mu[d]=0
    maxima={}
    for Q in (1024,2048):
        # For odd d every odd residue occupies a single class modulo 2d.
        # log(10**9)<21 and log(3059)<9 are elementary rational inequalities.
        need(max_d < 3100 and sum(F(1,1) * 21**j / factorial(j) for j in range(35))>N, 'large exp')
        need(sum(F(9**j,factorial(j)) for j in range(16))>max_d, 'small exp')
        total=0
        for d in range(3,max_d+1,2):
            if mu[d]<0:
                total+=((N//(2*d)+1)*(21*Q+2))*(9*Q+2)
            if mu[d]>0:
                total+=((N*Q+phi[d]-1)//phi[d])*(9*Q+2)
        total+=max_d*(9*Q+2)*(21*Q+2)
        need(total<2**63,('AP int64',Q,total))
        need(total*2**32+N*Q*Q<2**127,'AP int128')
        maxima[Q]=total
    P=3489660929
    need((P-1)**2<2**64,'large one-modulus transform product')
    mod1=2013265921
    mod2=2281701377
    need((mod2-1)**2<2**64 and mod1*mod2<2**63,'small two-modulus products')
    w=20*1024
    L=2**27
    need((L//2+1)*w*w<mod1*mod2,'CRT coefficient uniqueness')
    need(w*w*(L*(2+isqrt(1119))+1119)<2**62,'signed low certificate')
    # Straight-sum absolute envelope for F+ and all inclusion terms.
    weight=sum((9*(1<<32)+phi[d]-1)//phi[d]+2 for d in range(3,max_d+1,2) if mu[d])
    need(weight*max_d<2**63,'inclusion partial sum')
    need(30*(1<<32)*P*2+30*weight*N+13*(1<<32)*N<2**127//N,'slack comparison')
    # n<=10^9 has at most eight distinct odd prime divisors.
    need(2*3*5*7*11*13*17*19*23*29>N,'odd factor count')
    need(2*(1<<32)*(2**8)*max_d<2**63,'rounded singular product')
    cuts=lambda n:isqrt(n//isqrt(isqrt(n)))
    boundaries=[]
    for t in range(15,179):
        n=t**4
        if 50000<n<=N:
            need(isqrt(isqrt(n-1))==t-1 and isqrt(isqrt(n))==t,'fourth-root boundary')
            even=n+(n%2)
            if cuts(even)<cuts(even-2):
                boundaries.append((even,cuts(even-2),cuts(even)))
    need(boundaries[0]==(50626,60,58) and (65536,66,64) in boundaries,'reset must occur')
    # Small moduli deliberately wrap in this attack against an exact-residue shortcut.
    wrapped=0
    for M in (7,11,17):
        for A in range(4*M):
            for diag in range(min(15,A)+1):
                need((A%M)-diag<=A-diag,'diagonal direction')
                need(2*(A%M)<=2*A,'mixed direction')
                wrapped+=((A%M)-diag<A-diag)
    return maxima,max_d,boundaries,wrapped


if __name__=='__main__':
    maxima,D,edges,wrapped=audit()
    print(f'AP signed 64-bit envelopes {maxima}; universal cutoff envelope {D}.')
    print(f'{len(edges)} fourth-power downward jumps. First {edges[0]}.')
    print(f'{wrapped} strict modular losses checked with and without diagonal removal. PASS.')
