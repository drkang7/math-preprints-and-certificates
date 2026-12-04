"""Replay the 107-grid theorem and the rooted grid proofs using the standard library."""
from pathlib import Path
import subprocess
import sys
import json

ROOT=Path(__file__).resolve().parent/"certificates"
JOBS=("global/verify.py","global/verify_red.py","verify_obstruction.py","triangle_saturation_check.py",
      "verify_nine_edge_gap.py","tetrahedral_defect.py","verify_tetra_squares.py",
      "rank_two/verify_bipartite_rank.py","verify_mixed.py")


def verify():
    results={}
    for name in JOBS:
        child=ROOT/name
        result=subprocess.run([sys.executable,"-B",str(child)],cwd=child.parent,
                              capture_output=True,text=True,encoding="utf-8")
        if result.returncode:
            raise RuntimeError(f"{name}\n{result.stderr}")
        results[name]=json.loads(result.stdout)
    global_result=results["global/verify.py"]
    assert global_result["grid_upper_bound"]==107
    assert global_result["percolating_nonedges_lower_bound"]==2232
    assert global_result["corrected_rhs"]==-972948477
    assert results["global/verify_red.py"]["red_upper_bound"] == 14
    return results


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    print(json.dumps(verify(),indent=2))

