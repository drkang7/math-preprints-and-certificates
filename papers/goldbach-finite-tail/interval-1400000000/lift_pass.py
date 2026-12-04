"""Run the parity and CRT repair using the two authenticated progression bounds."""
from pathlib import Path
import importlib.util
import json
import shutil
import sys

home=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("native_driver",home/"sweep.py")
drv=importlib.util.module_from_spec(spec)
spec.loader.exec_module(drv)
sys.path.insert(0,str(drv.SOURCE))
from verify import read_grid,f_upper
sys.path.insert(0,str(home))
from lift_direct import lower_pairs
from fractions import Fraction

def main():
    upper=int(sys.argv[1]);lo=upper-200_000_000+2
    base=home
    state=json.loads((base/"state.json").read_text(encoding="utf-8-sig"))
    assert (state["lo"],state["hi"])==(lo,upper)
    a,b=state["results"]["ap_primary"]
    assert Fraction(int(a),int(b))<Fraction(1,15) and Fraction(int(state["results"]["ap_secondary"]),2**32)<Fraction(1,15)
    drv.BASE=base
    state.update(status="running",method="diagonal-parity and mixed-class CRT",reason=None)
    state["results"]={k:v for k,v in state["results"].items() if k.startswith("ap_")}
    scratch=base/"scratch"
    scratch.mkdir(exist_ok=True)
    manifest=scratch/"mixed-first.bin"
    comp=shutil.which("g++") or r"C:\Program Files (x86)\Embarcadero\Dev-Cpp\TDM-GCC-64\bin\g++.exe"
    grid=drv.SOURCE/"log_grid_4096.txt"
    count=0
    margins=[]
    checked={}
    try:
        import re
        for field in (1,2):
            drv.run("lift-compile-"+str(field),[comp,"-O3","-std=c++17",f"-DGOLD_FIELD={field}","-I",drv.SOURCE,
                         home/"class_lift.cpp","-o",base/f"lift{field}.exe"],state)
        for r,field in ((1,1),(5,1),(0,1),(0,2)):
            rr=2*r%6
            log=drv.run(f"lift-{rr}-{field}",[base/f"lift{field}.exe",lo,upper,r,23,grid,scratch,manifest],state)
            expected=(upper-rr)//6-(lo-1-rr)//6
            if r==0 and field==1:
                assert f"stored mixed residues {expected}" in log and manifest.stat().st_size==4*expected
                continue
            m=re.search(r"count (\d+), unresolved (\d+), minimum slack (-?\d+)/(\d+) at (\d+)",log)
            c,bad,num,den,n=map(int,m.groups())
            assert c==expected and not bad and lo<=n<=upper and n%6==rr
            margin=Fraction(num,den)
            assert margin>Fraction(1,10)
            gg=read_grid();pairs=lower_pairs(n,gg);f=f_upper(n,gg);fq=2**32
            assert num==30*fq*pairs-(30*f-13*fq)*n and den==30*fq*n
            checked[str(n)]=dict(residue=rr,pairs_lower=pairs,conductor_upper=f,num=num,den=den)
            state["results"]["class_"+str(rr)]=dict(count=c,num=num,den=den,argmin=n)
            count+=c;margins.append(margin)
        bound=Fraction(1,2)-min(margins)
        assert count==(upper-lo)//2+1 and bound<Fraction(2,5)
        state.update(status="complete",count=count,upper_numerator=bound.numerator,upper_denominator=bound.denominator,upper_display=float(bound))
        (base/"independent.json").write_text(json.dumps(dict(bound=str(bound),extrema=checked),indent=2)+"\n",encoding="utf-8")
    except InterruptedError as exc: state.update(status="stopped",reason=str(exc))
    except Exception as exc:
        state.update(status="requires_review",reason=repr(exc));raise
    finally:
        state["child"]=None;drv.write(state)
        if manifest.exists():manifest.unlink()
        for p in scratch.glob("class*.ntt"):
            if p.resolve().parent==scratch.resolve():p.unlink()
    print(state["status"],state.get("count"),state.get("upper_display"))

if __name__=="__main__":main()
