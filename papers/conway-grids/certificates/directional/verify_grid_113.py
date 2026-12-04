"""Exact integer replay for excluding g=114 after the geometric transport bounds."""

import argparse
import json
import disjoint_red_lines as model


def evaluate(g,make=False):
    model.COMMON_LIMIT=9
    model.COMMON_DENOMINATOR=4
    cols=sorted(set(model.catalogue(g).values()))
    path=model.HERE/f'average-codegree-{g}.json'
    if make:
        from find_separators import separate,make_engine
        engine=make_engine(cols)
        certs={r:separate(engine,cols,model.target(g,r)) for r in range(27,34)}
        path.write_text(json.dumps(certs,separators=(',',':'))+'\n',encoding='utf-8')
    data=json.loads(path.read_text(encoding='utf-8'))
    lower=max(27,66-(21*(121-g)//4))
    result={}
    for r in range(lower,34):
        v=data[str(r)]
        if v is None:
            result[r]='unseparated'
            continue
        assert len(v)==len(model.COLS) and all(type(k)==int for k in v)
        assert min(model.dot(v,c) for c in cols)>=0
        value=model.dot(v,model.target(g,r))
        assert value<0
        result[r]=value
    if g==114:
        assert 'unseparated' not in result.values()
    return {'grids':g,'columns':len(cols),'targets':result}


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    parser=argparse.ArgumentParser()
    parser.add_argument('--discover',action='store_true')
    parser.add_argument('--grids',type=int,default=114)
    opts=parser.parse_args()
    print(json.dumps(evaluate(opts.grids,opts.discover),sort_keys=True))
