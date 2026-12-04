"""Independently reconstruct the worst point in each residue class after the sweep."""
from fractions import Fraction
from pathlib import Path
import json
import sys

base=Path(__file__).resolve().parent
ref=base/"reference"
if not ref.is_dir():
    ref=base.parent/"baseline/certificates"
sys.path.insert(0,str(ref))
from verify import read_grid,f_upper,FQ
from lift_direct import lower_pairs


def main():
    state=json.loads((base/"state.json").read_text(encoding="utf-8-sig"))
    if state["status"]!="complete":
        raise SystemExit("The three completed residue-class scans are required.")
    grid=read_grid()
    checked={}
    for residue in (2,4,0):
        val=state["results"]["class_"+str(residue)]
        n=val["argmin"]
        pairs=lower_pairs(n,grid)
        f=f_upper(n,grid)
        num=30*FQ*pairs-(30*f-13*FQ)*n
        den=30*FQ*n
        if (num,den)!=(val["num"],val["den"]):
            raise ArithmeticError(f"Literal extremal slack mismatch at {n}.")
        checked[str(n)]={"residue":residue,"pairs_lower":pairs,"conductor_upper":f,"num":num,"den":den}
    upper=Fraction(1,2)-min(Fraction(q["num"],q["den"]) for q in checked.values())
    assert upper==Fraction(state["upper_numerator"],state["upper_denominator"])
    (base/"independent.json").write_text(json.dumps({"bound":str(upper),"extrema":checked},indent=2)+"\n",encoding="utf-8")
    print("PASS independent segmented pair sieve, direct divisor weights and every extreme slack:",upper)

if __name__=="__main__":
    main()
