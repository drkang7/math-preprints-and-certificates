"""Calibrate the necessary signs at seven good pairs; these are not graphs."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import json,sys
from walsh_cnf import form,shapes,orbit
here=Path(__file__).resolve().parent
def live():
    obs=set()
    for p in (here/'walsh-proofs').glob('*.drup.gz'):
        k,m=map(int,p.name.split('.')[0].split('-'))
        obs.update(orbit(m))
    return [m for m in shapes(7) if not any((t&m)==t for t in obs)]
def check(rows):
    for m,a in rows:
        f=form(m);values=set(a)
        assert len(a)==f.n and {abs(v)for v in a}==set(range(1,f.n+1))
        assert all(any(v in values for v in clause)for clause in f.clauses)
def main():
    path=here/'walsh-seven-witnesses.json'
    if '--find' in sys.argv:
        sys.path.insert(0,str(here.parents[3]/'.build'/'conway-solver-libs'))
        from pysat.solvers import Solver
        out=[];failed=[];unknown=[]
        for m in live():
            f=form(m)
            with Solver(name='g4',bootstrap_with=f.clauses) as s:
                s.conf_budget(75000);a=s.solve_limited()
                if a:out.append([m,s.get_model()])
                elif a is False:failed.append(m)
                else:unknown.append(m)
        check(out)
        path.write_text(json.dumps({'models':out,'excluded_by_solver_only':failed,'undecided':unknown}),encoding='utf8')
    data=json.loads(path.read_text());check(data['models'])
    print('seven-pair shapes',len(live()),'certified necessary-sign witnesses',len(data['models']),
          'solver-only exclusions',len(data['excluded_by_solver_only']),'incomplete',len(data['undecided']))
if __name__=='__main__':main()

