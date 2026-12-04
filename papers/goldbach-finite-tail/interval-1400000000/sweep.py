"""Recheck the arithmetic certificate on the adjacent interval (10^9,1.2*10^9]."""
from fractions import Fraction
from pathlib import Path
import datetime as dt
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time

BASE = Path(__file__).resolve().parent
SOURCE = BASE.parent/"baseline/certificates"
STOP = BASE.parent/"STOP"
LO,HI = 1200000002,1400000000
FQ = 1<<32
HIDDEN = getattr(subprocess,"CREATE_NO_WINDOW",0)
PRIORITY = getattr(subprocess,"BELOW_NORMAL_PRIORITY_CLASS",0)

def write(state):
    tmp=BASE/"state.tmp"
    tmp.write_text(json.dumps(state,indent=2)+"\n",encoding="utf-8")
    tmp.replace(BASE/"state.json")

def run(name,args,st):
    if STOP.exists():
        raise InterruptedError("authorized stop before "+name)
    with (BASE/(name+".log")).open("w",encoding="utf-8") as out:
        p=subprocess.Popen(list(map(str,args)),cwd=BASE,stdout=out,stderr=subprocess.STDOUT,
                           stdin=subprocess.DEVNULL,creationflags=HIDDEN|PRIORITY)
        st.update(stage=name,child=p.pid)
        write(st)
        while p.poll() is None:
            if STOP.exists():
                p.terminate()
                p.wait()
                raise InterruptedError("authorized block-stop during "+name)
            time.sleep(2)
        if p.returncode:
            raise RuntimeError(f"{name} exit {p.returncode}, inspect log")
    return (BASE/(name+".log")).read_text(encoding="utf-8")

def main(progression_only=False):
    if not __debug__:
        raise SystemExit("Run without -O.")
    st={"status":"running","lo":LO,"hi":HI,"started":dt.datetime.now(dt.timezone.utc).isoformat(),"pid":os.getpid(),"results":{}}
    scratch=BASE/"scratch"
    scratch.mkdir(exist_ok=True)
    try:
        comp=shutil.which("g++") or r"C:\Program Files (x86)\Embarcadero\Dev-Cpp\TDM-GCC-64\bin\g++.exe"
        sys.path.insert(0,str(SOURCE))
        import verify as old
        old.read_grid()
        exe={}
        for name in ("ap_envelope","ap_replay","class_tail"):
            text=(SOURCE/(name+".cpp")).read_text(encoding="utf-8")
            assert text.count(">1000000000")==1
            src=BASE/(name+".cpp")
            src.write_text(text.replace(">1000000000",f">{HI}"),encoding="utf-8")
            exe[name]=BASE/(name+".exe")
            run("compile-"+name,[comp,"-std=c++17","-O3","-I",SOURCE,src,"-o",exe[name]],st)
        grid=SOURCE/"log_grid_4096.txt"
        ap=run("primary-ap",[exe["ap_envelope"],LO,HI,4096,grid,105],st)
        m=re.search(r"certified upper AP and conductor correction (\d+)/(\d+)",ap)
        assert m and Fraction(int(m[1]),int(m[2]))<Fraction(1,15)
        st["results"]["ap_primary"]=m.groups()
        write(st)
        ap=run("second-ap",[exe["ap_replay"],LO,HI,grid],st)
        choices=re.findall(r"(\d+)/4294967296",ap)
        assert choices and Fraction(int(choices[-1]),FQ)<Fraction(1,15),ap[-700:]
        st["results"]["ap_secondary"]=choices[-1]
        write(st)
        if progression_only:
            st["status"]="ap_complete"
            return
        st["status"]="ap_complete"
        return
        total=0
        all_margins=[]
        for k in (1,5,0):
            rr=2*k%6
            log=run("class-"+str(rr),[exe["class_tail"],LO,HI,k,23,grid,scratch],st)
            m=re.search(r"count (\d+), unresolved (\d+), minimum slack (-?\d+)/(\d+) at (\d+)",log)
            assert m,log[-500:]
            count,unresolved,num,den,target=map(int,m.groups())
            expect=(HI-rr)//6-(LO-1-rr)//6
            assert count==expect and unresolved==0 and LO<=target<=HI and target%6==rr
            margin=Fraction(num,den)
            assert margin>0
            st["results"]["class_"+str(rr)]={"count":count,"num":num,"den":den,"argmin":target}
            total+=count
            all_margins.append(margin)
            write(st)
        bound=Fraction(1,2)-min(all_margins)
        assert total==(HI-LO)//2+1 and bound<Fraction(2,5)
        st.update(status="complete",count=total,upper_numerator=bound.numerator,upper_denominator=bound.denominator,
                  upper_display=float(bound))
    except InterruptedError as exc:
        st.update(status="stopped",reason=str(exc))
    except Exception as exc:
        st.update(status="requires_review",reason=repr(exc))
        raise
    finally:
        st["asof"]=dt.datetime.now(dt.timezone.utc).isoformat()
        st["child"]=None
        write(st)
        for tmp in scratch.glob("class*.ntt"):
            if tmp.resolve().parent==scratch.resolve():
                tmp.unlink()
    print(st["status"],st.get("count"),st.get("upper_display"))

if __name__=="__main__":
    main()
