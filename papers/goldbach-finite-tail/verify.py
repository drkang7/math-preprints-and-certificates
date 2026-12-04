"""Verify the complete continuous search for the largest Goldbach divisor tails."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
import json
import shutil
import subprocess
import sys

BASE=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text(encoding="utf-8-sig"))
def child(path,extra=()):
    subprocess.run([sys.executable,"-B",str(path),*extra],check=True,cwd=path.parent,
                   creationflags=getattr(subprocess,"CREATE_NO_WINDOW",0))
def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--quick",action="store_true")
    args=parser.parse_args()
    child(BASE/"baseline/verify.py",["--quick"] if args.quick else [])
    summary=read(BASE/"sweep-summary.json")
    end=1_000_000_000
    for row in summary["stages"]:
        hi=row["upper"]
        source=BASE/"receipts"/str(hi)
        work=BASE/("interval-"+str(hi))
        if args.quick:
            shutil.copyfile(source/"state.json",work/"state.json")
        else:
            child(work/"sweep.py")
            if (work/"lift_pass.py").exists(): child(work/"lift_pass.py",[str(hi)])
        state=read(work/"state.json")
        reference=read(source/"state.json")
        assert state["status"]=="complete" and state["lo"]==end+2 and state["hi"]==hi
        assert state["results"]==reference["results"] and state["count"]==(hi-end)//2
        child(work/"recheck.py")
        checked=read(work/"independent.json")
        assert checked==read(source/"independent.json")
        a,b=state["results"]["ap_primary"]
        eta=min(Fraction(int(a),int(b)),Fraction(int(state["results"]["ap_secondary"]),2**32))
        assert Fraction(row["eta"])==eta<Fraction(1,15)
        assert Fraction(checked["bound"])-(Fraction(1,15)-eta)==Fraction(row["bound"])<Fraction(2,5)
        end=hi
    assert end==summary["upper"] and summary["total_even"]==(end-50000)//2
    print("PASS",summary["total_even"],"certified even targets through",end,flush=True)
if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O.")
    main()
