"""Independent, stock-Python check of the six-triangle filters and the input receipts."""
from itertools import combinations,permutations,product
from pathlib import Path
import hashlib,json,subprocess,sys

HERE=Path(__file__).resolve().parent
E=list(combinations(range(6),2)); masks=list(product((0,1),repeat=6))


def check(test,why):
    if not test:raise ArithmeticError(why)


def positive(g):
    while g:
        n=len(g);a=g[0][0]
        if a<0:return False
        if not a:
            if any(g[0][1:]):return False
            g=[row[1:] for row in g[1:]]
        else:
            g=[[a*g[i][j]-g[i][0]*g[0][j] for j in range(1,n)] for i in range(1,n)]
    return True


def graph(c):
    x=[[0]*6 for _ in range(6)]
    for b,(i,j) in enumerate(E):x[i][j]=x[j][i]=(c>>b)&1
    return x


def state(x):
    if any(x[i][j] and sum(a*b for a,b in zip(x[i],x[j]))>1 for i,j in E):return False
    k=[[3*(i==j)+1-3*x[i][j] for j in range(6)] for i in range(6)]
    return positive(k)


def inspect_frequencies():
    rows=json.loads((HERE/'triangle_core.json').read_text());bycode={r['code']:r for r in rows}; covered=set()
    for c in bycode:
        es=[e for j,e in enumerate(E) if c>>j&1]
        orbit={sum(1<<E.index(tuple(sorted((p[i],p[j])))) for i,j in es) for p in permutations(range(6))}
        check(not covered&orbit,'duplicate graph class');covered|=orbit
    for c in range(1<<15):check((c in covered)==state(graph(c)),('labeled graph coverage',c))
    dual=json.loads((HERE/'triangle_core_dual.json').read_text()); results={r['code']:r for r in json.loads((HERE/'triangle_core_moments.json').read_text())}
    for code,r in bycode.items():
        x=graph(code);k=[[3*(i==j)+1-3*x[i][j] for j in range(6)] for i in range(6)];weights=r['weights'];new=set()
        for a in weights:
            v=tuple(sum(x*y for x,y in zip(row,a)) for row in k)
            check(sum(a)%3==1 and sum(x*y for x,y in zip(a,v))==4 and 4 not in v and v not in new,('weight',code));new.add(v)
        permitted=[];features=[]
        for y in masks:
            b=[1-3*j for j in y]
            if not positive([g+[d] for g,d in zip(k,b)]+[b+[10]]):continue
            z=[(1-sum(a))//3+sum(u*v for u,v in zip(a,y)) for a in weights]
            if any(w not in (-1,0,1) for w in z):continue
            permitted.append(list(y));features.append([1,*y,*(y[i]*y[j] for i,j in E),*(int(w==-1) for w in z)])
        target=[27,*[12-sum(t) for t in x],*[6-5*x[i][j]-sum(a*b for a,b in zip(x[i],x[j])) for i,j in E],*[1]*len(weights)]
        check(permitted==r['words'] and features==r['features'] and target==r['targets'],('direct moments',code))
        if str(code) in dual:
            v=dual[str(code)];check(sum(a*b for a,b in zip(v,target))<0 and all(sum(a*b for a,b in zip(v,row))>=0 for row in features),('dual',code))
        else:
            freq=results[code]['witness'];check(len(freq)==len(features) and min(freq)>=0 and all(sum(f*z[j] for f,z in zip(freq,features))==t for j,t in enumerate(target)),('frequency witness',code))
    print('labeled coverage',len(covered),'basic orbits',len(bycode),'exact exclusions',len(dual),'integer frequency witnesses',len(bycode)-len(dual))


def verify_jobs(family,rawfile):
    source='d_shell_tables.py' if family=='d3' else family+'_core_tables.py'
    inp=subprocess.check_output([sys.executable,'-B',str(HERE/source),'--gram','--native']);ls=inp.splitlines();at=0;data={}
    while at<len(ls):
        _,n,case,*_=map(int,ls[at].split());data[case]=b'\r\n'.join(ls[at:at+n+1])+b'\r\n';at+=n+1
    records=[json.loads(v) for v in (HERE/rawfile).read_text().splitlines()]
    if family=='d3':
        records=[r for r in records if r['verdict']=='excluded']+[json.loads(v) for v in (HERE/'d3-last.jsonl').read_text().splitlines()]
        data={c:b for c,b in data.items() if c%10<=2}
    check(set(data)=={v['case'] for v in records},('case coverage',family))
    for obj in records:
        stream=data[obj['case']]
        check(obj['sha256_input'] in (hashlib.sha256(stream).hexdigest(),hashlib.sha256(stream.replace(b'\r\n',b'\n')).hexdigest()),('digest',obj['case']))
        check(obj['verdict']=='excluded' and obj['output'][-1].startswith('FINAL tested 1 hits 0')
              and all('unfinished' not in line and 'COMPLETE' not in line and 'time limit' not in line for line in obj['output']),('receipt',obj['case']))
    print(family,'natural-end zero-solution receipts for',len(records),'profiles in',len({v['case']//10 for v in records}),'graphs')


if __name__=='__main__':
    inspect_frequencies();verify_jobs('a5','a5-full-quotients.jsonl');verify_jobs('a2pair','a2pair-full-quotients.jsonl');verify_jobs('d3','d3-full-quotients.jsonl')
