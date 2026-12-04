"""Exhaust the bipartite six-defect alternative, including reverse-unit proofs."""
from collections import Counter
from pathlib import Path
import json
from bipartite_profiles import cases,CENTRE,GSTAR
from bipartite_local_test import feasible_local
from bipartite_cnf import build
from rank_margin_cnf import margin
from rank_rup import verify as check_rup

FULL={229,296,302,303,311,503,541,583,605,607}
CAP={229,303,311,607}


def verify():
    root=Path(__file__).resolve().parent
    sources=Counter();survive=Counter();proofs=Counter();paths=0
    for index,(delta,t,copies,mid,rows,multiplicity) in enumerate(cases()):
        sources[delta]+=1
        possible={}
        for e in (CENTRE,*GSTAR):
            options=feasible_local(rows,e)
            if not options:break
            possible[str(e)]=[list(a) for a in options]
        else:
            survive[delta]+=1;paths+=1
            if index in FULL:
                cnf=build(rows,possible,index in CAP)
                path=root/f"rank-branch-{index}.drup.gz"
                label="joint_edges"
            else:
                cnf=margin(rows,possible)
                path=root/f"rank-margin-{index}.drup.gz"
                label="signed_margins"
            proofs[label]+=check_rup(cnf,path)
    assert sum(sources.values())==608 and sum(survive.values())==paths==60
    return {"row_multisets":{str(k):v for k,v in sources.items()},
            "surviving_individual_good_blocks":{str(k):v for k,v in survive.items()},
            "signed_margin_unsat":50,"joint_edge_unsat":10,"among_joint_edge_checks_using_pair_caps":4,
            "proved_clauses":dict(proofs),"possible_rank_two_roots":0}


if __name__=="__main__":
    if not __debug__:raise SystemExit("Use Python without -O")
    print(json.dumps(verify(),indent=2))

