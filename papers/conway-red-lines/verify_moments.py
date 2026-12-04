"""Verify face signs and the coupled neighbor-count certificates with integers."""
from itertools import combinations, product
from pathlib import Path
import json
from verify_mixing import support_representatives, signed_solutions, compatible_tight_rows

SIGNS = tuple(product((-1,1), repeat=5))
PAIRS = tuple(combinations(range(5),2))
BASE = Path(__file__).resolve().parent


def rectangles(s):
    for i,j in PAIRS:
        for a,b in PAIRS:
            if s[i][a]*s[i][b]*s[j][a]*s[j][b] == -81:
                return False
    return True


def verify_cut(s, witness):
    coef, bound = witness
    assert len(coef) == 25
    for a in SIGNS:
        # Maximization over the five independent signs of the second vector.
        assert sum(abs(sum(coef[5*i+j]*a[i] for i in range(5))) for j in range(5)) <= bound
    return -sum(coef[5*i+j]*s[i][j] for i in range(5) for j in range(5)) > 5*bound


def gram_coeff(name, group, a, b):
    tag, i, *rest = name
    if tag == 'N':
        return int(group == i)
    j, = rest
    if tag == 'cross':
        return a[i]*b[j] if group==0 else 0
    if tag == 'row':
        return a[j] if group==i else 0
    assert tag in ('gramX','gramY')
    if group == 0:
        vals = a if tag == 'gramX' else b
        return vals[i]*vals[j]
    return 2*a[i]*a[j] if ((group <= 5) == (tag == 'gramX')) else 0


def gram_rhs(name,s):
    op,i,*rest=name
    if op=='N': return 30 if i==0 else 3
    j,=rest
    if op=='cross':return -6*s[i][j]
    if op=='row':return s[j][i-1] if i<=5 else s[i-6][j]
    return 0


def verify_gram(s,witness):
    terms,expected=witness
    for group in range(11):
        for a in SIGNS:
            if not group and a[0] < 0: continue
            for b in SIGNS if not group else [()]:
                assert sum(w*gram_coeff(label,group,a,b) for label,w in terms)>=0
    rhs=sum(w*gram_rhs(label,s) for label,w in terms)
    return rhs == expected and rhs<0


def verify():
    items=json.loads((BASE/'mixing-fourteen.json').read_text(encoding='utf8'))
    cert={tuple(tuple(r) for r in s):(kind,data) for s,kind,data in items}
    assert len(cert)==len(items)
    totals=[]
    for m in range(10,15):
        supports=signs=rect=tight=0
        kinds=[0,0]
        for rows in support_representatives(m):
            supports+=1
            for s in signed_solutions(rows):
                signs+=1
                if not rectangles(s):continue
                rect+=1
                if not compatible_tight_rows(s) or not compatible_tight_rows(tuple(zip(*s))):continue
                tight+=1
                assert m==14
                kind,proof=cert.pop(s)
                assert kind in (0,1)
                assert (verify_cut if kind==0 else verify_gram)(s,proof)
                kinds[kind]+=1
        totals.append((m,supports,signs,rect,tight,*kinds))
    assert not cert and totals[-1]==(14,165,21098,847,299,288,11)
    assert all(row[4]==0 for row in totals[:-1])
    return totals


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    print(verify())

