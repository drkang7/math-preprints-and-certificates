"""Exact attacks and literal summation for reflected prime generators. Standard library."""
from functools import lru_cache
from math import isqrt
from random import Random


B = 1 << 40
DEN = 64
AMPL = 63


def check(test, detail):
    if not test:
        raise ArithmeticError(detail)


@lru_cache(None)
def twice_atanh(a, b):
    if not a:
        return (0, 0)
    check(0 < 3*a <= b, "argument outside certified series interval")
    pa, pb = a, b
    low = 0
    for j in range(21):
        low += (2*B*pa) // ((2*j+1)*pb)
        pa *= a*a
        pb *= b*b
    check(2*B*pa*b*b < 43*pb*(b*b-a*a), "series tail must be less than one unit")
    return low, low+22


@lru_cache(None)
def log_interval(a):
    e = a.bit_length()-1
    c, d = twice_atanh(1,3)
    l, h = twice_atanh(a-(1 << e), a+(1 << e))
    return e*c+l, e*d+h


def mul(a, b):
    values = [x*y for x in a for y in b]
    return min(values), max(values)


def neg(a):
    return -a[1], -a[0]


def add(a, b):
    return (a[0]+b[0],a[1]+b[1])


def sieve(N):
    spf = list(range(N+1))
    for prime in range(2,isqrt(N)+1):
        if spf[prime] == prime:
            for v in range(prime*prime,N+1,prime):
                if spf[v] == v:
                    spf[v] = prime
    return spf, [p for p in range(2,N+1) if spf[p]==p]


def prime_factors(v, spf):
    out = []
    while v>1:
        p = spf[v]
        out.append(p)
        while v%p==0:
            v //= p
    return out


def sector(p, signs, rigid=False):
    lo, hi = log_interval(p)
    c = DEN + AMPL*signs.get(p,0)
    return (c*lo,c*lo if rigid else c*hi)


def literal(n, dmax, primes, spf, first, divisor, rigid=False):
    short = (0,0)
    long = (0,0)
    proper = (0,0)
    for p in primes:
        if p>n-2:
            break
        if n%p==0:
            continue
        f = sector(p,first,rigid)
        bases = prime_factors(n-p,spf)
        divisors = [(1,1,(0,0))]
        for a in bases:
            g = sector(a,divisor,rigid)
            divisors += [(d*a,-sign,add(cost,g)) for d,sign,cost in divisors]
        inside, outside = (0,0), (0,0)
        for d, sign, cost in divisors:
            if d<=dmax:
                inside = add(inside,neg(cost) if sign==1 else cost)
            else:
                outside = add(outside,cost if sign==1 else neg(cost))
        short, long = add(short,mul(f,inside)), add(long,mul(f,outside))
        if len(bases)==1 and bases[0]!=n-p:
            proper = add(proper,mul(f,sector(bases[0],divisor,rigid)))
    return short, long, proper


def scaled_text(a, n, digits=9):
    scale=n*(B*DEN)**2
    unit=10**digits
    l=a[0]*unit//scale
    h=-((-a[1]*unit)//scale)
    def fmt(i):
        return ('-' if i<0 else '')+f'{abs(i)//unit}.{abs(i)%unit:0{digits}d}'
    return '['+fmt(l)+','+fmt(h)+']'


def orient(n, ps, spf, seed):
    rand=Random(seed)
    signs={}
    pairs=[]
    for p in ps:
        if p>=n-p:
            break
        if p*p<=n or spf[n-p]!=n-p or n%p==0:
            continue
        sign=rand.choice((-1,1))
        signs[p]=sign
        signs[n-p]=-sign
        pairs.append((p,n-p))
    return signs,pairs


def direct_characters(n, signs):
    # Truly real/complex characters, with exact Gaussian-integer coefficients.
    # Values in the list are exponents of i; -1 denotes a nonunit.
    chars=[[0],[ -1,0,2],[-1,0,-1,2],[-1,0,1,3,2],[-1,0,-1,2,-1,2,-1,0]]
    polys=list(range(4))
    unit=((1,0),(0,1),(-1,0),(0,-1))
    max_sq=0
    for c in chars:
        for a in polys:
            real=imag=0
            for p,h in sorted(signs.items()):
                code=c[p%len(c)]
                if code<0:
                    continue
                ur,ui=unit[(code+a*p)%4]
                t=h*log_interval(p)[0]
                real+=ur*t
                imag+=ui*t
                max_sq=max(max_sq,real*real+imag*imag)
    # This is a diagnostic for this deterministic orientation, separate from the
    # existence proof for all polynomially many frequencies.
    print('finite signed-character/additive prefix tests', len(chars)*len(polys),
          'maximum unscaled absolute sum <', isqrt(max_sq)//B+1)
    ap=0
    for q in range(1,81):
        sums=[0]*q
        for p,h in sorted(signs.items()):
            a=p%q
            sums[a]+=h*log_interval(p)[0]
            ap=max(ap,abs(sums[a]))
    print('80 exact modulus-prefix scans, largest unscaled discrepancy <',ap//B+1)


def actual(n, primes, spf, previous=None):
    previous=previous or {}
    dmax=isqrt(n//isqrt(isqrt(n)))
    signs,pairs=orient(n,primes,spf,17+n)
    check(all(n%p==0 for p in previous),'past primes must divide the target in this fixture')
    signs.update(previous)
    baseline=literal(n,dmax,primes,spf,{},{},True)
    joint=literal(n,dmax,primes,spf,signs,signs,True)
    first=literal(n,dmax,primes,spf,signs,{},True)
    second=literal(n,dmax,primes,spf,{},signs,True)
    balanced=2*sum(log_interval(p)[0]*log_interval(q)[0] for p,q in pairs)
    check(first==second==baseline,'one-sided perturbations must cancel exactly')
    check(joint[0]==baseline[0] and joint[2]==baseline[2],'short or proper powers changed')
    check(joint[1][0]-baseline[1][0]==AMPL**2*balanced,'literal quadratic response was false')
    # Every altered stage prime disappears from every nontrivial target progression.
    check(all((p in previous and n%p==0) or all((n-p)%d for d in range(2,dmax+1))
              for p in signs),'an altered prime entered a short progression')
    basereal=literal(n,dmax,primes,spf,{},{})
    vicereal=literal(n,dmax,primes,spf,signs,signs)
    check(2*basereal[1][1] < n*(DEN*B)**2,'actual H3 should pass this fixture')
    check(2*vicereal[1][0] > n*(DEN*B)**2,'deformed model failed to cross half')
    print('n',n,'D',dmax,'unordered central pairs',len(pairs),'frozen earlier primes',len(previous))
    print('literal original T/n',scaled_text(basereal[1],n),
          'literal deformed T/n',scaled_text(vicereal[1],n),
          'normalized unchanged short term',scaled_text(basereal[0],n))
    direct_characters(n,signs)


def attack(primes,spf):
    # If only one side sees the change, the artificial H3 violation disappears.
    # If the signs agree, the first variation no longer vanishes.
    n=150
    dmax=isqrt(n//isqrt(isqrt(n)))
    base=literal(n,dmax,primes,spf,{},{},True)
    bad={37:1,113:1}
    check(literal(n,dmax,primes,spf,bad,{},True)[1]!=base[1],
          'agreed signs should destroy cancellation')
    print('REJECT same-sign orientation at 37+113=150')

    # A changed small generator can affect a proper power even when it also
    # occurs in a genuine Goldbach pair. Find a witness without assuming one.
    for n in range(20,200,2):
        for p in primes:
            if p*p>=n:
                break
            r=n-p*p
            if p==2 or n%p==0 or r<2 or spf[n-p]!=n-p or spf[r]!=r or n%r==0:
                continue
            dmax=isqrt(n//isqrt(isqrt(n)))
            s={p:1,n-p:-1}
            v=literal(n,dmax,primes,spf,s,s,True)
            b=literal(n,dmax,primes,spf,{},{},True)
            if v[2]!=b[2]:
                print('REJECT unguarded square base:',n,p,r)
                return
    raise ArithmeticError('no proper-power attack found')


if __name__=='__main__':
    from attacks import main as check_small_models

    spf,primes=sieve(60060)
    # This exact radius is the one used in the analytic statement.
    check(DEN>AMPL>0,'all original primes must keep positive weights')
    for n,past in ((58354,None),(60060,None),(56576,{13:1,17:-1})):
        actual(n,primes,spf,past)
    attack(primes,spf)
    check_small_models()
    print('PASS directed logarithm enclosures, literal Mobius sums, quadratic identity, frozen history and mutations')
