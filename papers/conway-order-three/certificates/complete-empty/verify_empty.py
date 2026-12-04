"""Verify the final five strata. Standard Python for the stored integer receipts."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from itertools import permutations,product,groupby
from pathlib import Path
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
FLAGS=getattr(subprocess,"CREATE_NO_WINDOW",0)
TOTAL={15:(36222,24399450),18:(66729,45558742),21:(38673,25998666),
       24:(5162,3223407),27:(86,21520)}
TWIN=HERE.parents[1]/"audits"/"independent-trees.tsv.gz"
WEIGHTS=[w.bit_count() for w in range(64)]
BITS=[tuple(i for i in range(6) if w & (1<<i)) for w in range(64)]
PAIRS=[(1<<i)|(1<<j) for i in range(6) for j in range(i)]
PERMS={tuple(p):tuple(sum(1<<p[i] for i in BITS[w]) for w in range(64))
       for p in permutations(range(6))}


def require(test,why):
    if not test: raise ValueError(why)


@lru_cache(maxsize=1024)
def groups_for(signatures):
    if signatures!=tuple(sorted(signatures)):
        return ()
    return tuple(tuple(permutations([j for _,j in g]))
                 for _,g in groupby(((v,i) for i,v in enumerate(signatures)),key=lambda x:x[0]))


def orbit(words):
    counts=bytearray(64)
    signatures=[0]*6
    for w in words:
        counts[w]+=1
        if w:
            unit=1<<(5*(WEIGHTS[w]-1))
            for j in BITS[w]: signatures[j]+=unit
    groups=groups_for(tuple(signatures))
    require(groups,"columns are not in canonical signature order")
    aut=0
    for selection in product(*groups):
        perm=tuple(v for piece in selection for v in piece)
        image=PERMS[perm]
        x=bytes(counts[j] for j in image)
        require(counts<=x,"noncanonical incidence table")
        aut+=x==counts
    require(aut and 720%aut==0,"invalid stabilizer")
    return bytes(counts),720//aut


def verify_catalogue(source=None):
    streams={}; index=Counter(); labeled=Counter();prev={}; cuts=Counter()
    with gzip.open(HERE/"exhausted.tsv.gz","rb") as inp,gzip.open(TWIN,"rb") as cold:
        for ln,edge in zip(inp,cold,strict=True):
            parts=ln.rstrip().split(b"\t")
            require(len(parts)==6,"receipt columns")
            s,i,cut,n=map(int,parts[:4]); words=tuple(map(int,parts[4].split()))
            require(s in TOTAL and i==index[s] and cut in (0,2,3,4) and n>0,"receipt key")
            require(len(words)==27 and words==tuple(sorted(words)) and all(0<=w<64 for w in words),"word row")
            require(sum(WEIGHTS[w] not in(1,4) for w in words)==s,"stratum")
            sig=[0]*6
            for j,w in enumerate(words):
                for col in BITS[w]:sig[col]|=1<<j
            require(all(c.bit_count()==12 for c in sig) and all((c&d).bit_count()==6 for j,c in enumerate(sig) for d in sig[:j]),"margins")
            canon,label=orbit(words)
            require(s not in prev or prev[s]<canon,"duplicate or misordered orbit")
            prev[s]=canon; labeled[s]+=label;index[s]+=1;cuts[s,cut]+=1
            raw=parts[1]+b" "+parts[2]+b" "+parts[4]+b"\n"
            require(hashlib.sha256(raw).hexdigest().encode()==parts[5],"input digest")
            cs,ci,cc,cn,ch=edge.strip().split(b"\t")
            reversed_input=parts[1]+b" "+parts[2]+b" "+b" ".join(reversed(parts[4].split()))+b"\n"
            require([cs,ci,cc]==parts[:3] and int(cn)>0 and hashlib.sha256(reversed_input).hexdigest().encode()==ch,"independent tree receipt")
            if source is not None:
                if s not in streams:streams[s]=open(source/(f"words-{s}.txt"),"rb")
                require(parts[4]==streams[s].readline().strip(),"recomputed word census differs")
    for k,v in streams.items():
        require(not v.readline(),"long native census")
        v.close()
    require({k:(index[k],labeled[k]) for k in index}==TOTAL,"coverage totals")
    print("Stored unrestricted strata passed:",dict(sorted(index.items())),flush=True)
    print("Replay depths by stratum and minimum row weight:",dict(sorted(cuts.items())),flush=True)


def compile_cpp(src,out,compiler,flags):
    cc=compiler or os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++")
    if not cc and os.name=="nt":
        tdm=Path(os.environ.get("ProgramFiles(x86)",""))/"Embarcadero/Dev-Cpp/TDM-GCC-64/bin/g++.exe"
        if tdm.is_file():cc=str(tdm)
    if not cc:cc=shutil.which("clang++") or shutil.which("cl")
    require(cc,"Pass a C++17 compiler using --compiler.")
    env=os.environ.copy()
    matches=shutil.which(cc) or cc
    env["PATH"]=str(Path(matches).resolve().parent)+os.pathsep+env.get("PATH","")
    if Path(cc).stem.lower() in ("cl","clang-cl"):
        cmd=[cc,"/std:c++17","/O2","/EHsc","/utf-8",*["/D"+x for x in flags],str(src),"/Fe:"+str(out)]
    else:
        cmd=[cc,"-std=c++17","-O3",*["-D"+x for x in flags],str(src),"-o",str(out)]
    subprocess.run(cmd,cwd=out.parent,env=env,check=True,creationflags=FLAGS)


def run_replay(temp,independent,compiler,jobs):
    exe=temp/("rows.exe" if os.name=="nt" else "rows")
    flags=["QUOTIENT_HALF_ROWS"]
    if independent:flags+=["QUOTIENT_COUNTED_ROWS","QUOTIENT_REVERSE_COORDINATES"]
    compile_cpp(HERE/"full_empty_replay.cpp",exe,compiler,flags)
    tasks=[]
    with gzip.open(HERE/"exhausted.tsv.gz","rb") as inp,gzip.open(TWIN,"rb") as cold:
        chunk=[];previous=None
        for raw,other in zip(inp,cold,strict=True):
            s,i,cut,n,words,_=raw.strip().split(b"\t")
            if independent:n=other.strip().split(b"\t")[3]
            if chunk and (len(chunk)==96 or s!=previous):tasks.append(chunk);chunk=[]
            chunk.append((i,cut,n,words));previous=s
        if chunk:tasks.append(chunk)
    def check(chunk):
        data=b"".join(i+b" "+cut+b" "+words+b"\n" for i,cut,n,words in chunk)
        proc=subprocess.run([str(exe)],input=data,capture_output=True,creationflags=FLAGS,check=True)
        output=proc.stdout.splitlines()
        require(len(output)==len(chunk),"short native replay")
        for ln,(i,cut,n,_) in zip(output,chunk):
            oi,oc,on=ln.split()
            require((oi,oc)==(i,cut) and int(on)>0,"wrong native replay")
            # Alternative column ordering changes the number of search nodes.
            require(on==n,"recorded recursion tree changed")
        return len(chunk)
    total=0
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for q in pool.map(check,tasks):total+=q
    require(total==146872,"short total native replay")
    print("Fresh time-unlimited searches:",total,"independent rows:",independent,flush=True)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--census",action="store_true")
    ap.add_argument("--native",action="store_true")
    ap.add_argument("--independent",action="store_true")
    ap.add_argument("--jobs",type=int,default=1)
    ap.add_argument("--compiler")
    a=ap.parse_args();require(a.jobs>=1,"worker count")
    if not a.census and not a.native:
        verify_catalogue();return
    with tempfile.TemporaryDirectory(dir=HERE,prefix="cold-") as t:
        temp=Path(t); exe=temp/("census.exe" if os.name=="nt" else "census")
        compile_cpp(HERE.parent/"empty_all_words.cpp",exe,a.compiler,[])
        r=subprocess.run([str(exe),"6",str(temp/"words")],capture_output=True,check=True,creationflags=FLAGS)
        require(b"columns 6 classes 154087 labelings 103729799" in r.stdout,"six-column census")
        verify_catalogue(temp)
        if a.native:run_replay(temp,a.independent,a.compiler,a.jobs)

if __name__=="__main__":main()

