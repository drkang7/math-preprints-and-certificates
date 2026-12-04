"""Audit the recorded exhaustive folded tests for fourteen, thirteen and twelve grids."""
from pathlib import Path
import json
import subprocess
import sys

here=Path(__file__).resolve().parent

def read(name):
    return json.loads((here/name).read_text(encoding="utf-8-sig"))


def check(full=False):
    from symmetric_defects import orbit_reps
    rows=[]
    for m in (7,8):
        if full:
            for script in ("invariant_gram.py","fold_local.py"):
                subprocess.run([sys.executable,"-B",str(here/script),str(m)],cwd=here,check=True)
        grams=read(f"fixed-root-{m}-gram.json")
        assert sorted(x["mask"] for x in grams)==sorted(orbit_reps(m))
        assert read(f"fixed-root-{m}-local.json")==[]
        rows.append((m,len(grams),sum(x["gram_assignments"] for x in grams),0))
    masks=[int(line.split()[0]) for line in (here/"shapes-9.txt").read_text(encoding="utf-8-sig").splitlines() if line[:1].isdigit()]
    assert sorted(masks)==sorted(orbit_reps(9))
    total=0
    for mask in masks:
        if full:
            subprocess.run([sys.executable,"-B",str(here/"symmetric_means.py"),"9","--mask",str(mask),"--local"],cwd=here,check=True)
        suffix="-local" if (here/f"mean-{mask}-local.json").exists() else ""
        data=read(f"mean-{mask}{suffix}.json")
        assert data["mask"]==mask and (data["gram"]==0 or data["local"]==0)
        total+=data["gram"]
    rows.append((9,len(masks),total,0))
    assert rows==[(7,2,1,0),(8,12,957,0),(9,26,23324,0)]
    return rows


if __name__=="__main__":
    print(check("--full" in sys.argv))

