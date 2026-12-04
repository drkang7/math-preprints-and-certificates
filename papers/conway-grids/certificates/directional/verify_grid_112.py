"""Replay the directional-crossing and line-profile exclusions using integers only."""

import json
from pathlib import Path
from directional_system import build
from verify_grid_113 import evaluate


HERE=Path(__file__).resolve().parent


def replay(g,r,root_bound=False):
    prefix='root-' if root_bound else ''
    data=json.loads((HERE/f'{prefix}direction-dual-{g}-{r}.json').read_text(encoding='utf-8'))
    model=build(g,r,root_bound=root_bound)
    assert (data['rows'],data['columns'])==(len(model.rows),model.variables)
    assert data['g']==g and data['R']==r
    col=[0]*model.variables
    target=0
    used=set()
    for i,multiplier in data['terms']:
        assert 0<=i<len(model.rows) and i not in used and type(multiplier) is int
        used.add(i)
        mode,rhs,terms=model.rows[i]
        assert mode=='eq' or multiplier>=0
        target+=multiplier*rhs
        for j,a in terms.items():
            col[j]+=multiplier*a
    correction=sum(max(0,-a) for a in col)
    bound=data.get('upper_bound',0)
    assert bound in (0,1_000_000) and (bound or correction==0)
    assert correction==data.get('correction_sum',0)
    score=target+bound*correction
    assert score==data['target']<0
    return {'target':score,'rows':len(model.rows),'variables':model.variables,'support':len(used)}


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    cheap=evaluate(113)
    tested={int(r):val for r,val in cheap['targets'].items() if val!='unseparated'}
    hard={r:replay(113,r) for r in range(24,30)}
    assert set(tested)|set(hard)==set(range(24,34))
    print(json.dumps({'grids':113,'line_separators':tested,'directional_separators':hard,
                      'upper_bound':112,'percolating_pairs_lower_bound':4158-18*112},sort_keys=True))
