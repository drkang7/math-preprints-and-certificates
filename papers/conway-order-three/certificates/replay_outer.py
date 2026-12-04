"""Run finite quotient profiles serially and retain exact per-profile receipts."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
from time import monotonic

HERE=Path(__file__).resolve().parent
SOURCES={'a5':('a5_core_tables.py',6),'a2pair':('a2pair_core_tables.py',6),'d3':('d_shell_tables.py',12), 'empty':('empty_core.py',9),
         'd4-matching':('axis_input.py',12),'d4-star':('axis_input.py',12),'d5-matching':('axis_input.py',12),'d5-star':('axis_input.py',12)}
SOURCES['empty-six']=('empty_exc_input.py',9)
AXIS={'d4-matching':36,'d4-star':63,'d5-matching':1,'d5-star':31}


def main():
    p=ArgumentParser();p.add_argument('family',choices=SOURCES);p.add_argument('--exe',type=Path,default=HERE/'a5_gram_v2.exe');p.add_argument('--seconds',type=int,default=0)
    p.add_argument('--cases',type=int,nargs='*');p.add_argument('--first',type=int,default=0);p.add_argument('--last',type=int);p.add_argument('--triple-roots',action='store_true');p.add_argument('--receipt',type=Path,required=True);args=p.parse_args()
    exe=args.exe.resolve();source,scale=SOURCES[args.family];flags=0x08000000 if os.name=='nt' else 0
    start=monotonic(); inputs=[sys.executable,'-B',str(HERE/source),'--gram'];
    if args.family!='empty':inputs.append('--native')
    if args.family in AXIS:inputs+=['--code',str(AXIS[args.family])]
    raw=subprocess.check_output(inputs,creationflags=flags);lines=raw.splitlines(keepends=True); at=0; idx=-1
    counts={};serials=[]
    with args.receipt.open('w',encoding='utf8') as receipt:
        while at<len(lines):
            _,n,case,*_=map(int,lines[at].split());stream=b''.join(lines[at:at+n+1]);at+=n+1
            idx+=1
            if idx<args.first or args.last is not None and idx>=args.last:continue
            if args.cases and case not in args.cases:continue
            command=[str(exe),'--core','--gram','--scale',str(scale)]
            if args.triple_roots:command+=['--triple-roots']
            if args.seconds>0:command+=['--seconds',str(args.seconds)]
            result=subprocess.run(command,input=stream,capture_output=True,check=True,creationflags=flags)
            out=result.stdout.decode('ascii'); last=out.splitlines()[-1]
            verdict='partial' if 'unfinished' in last else ('quotient' if 'hits 1' in last else 'excluded')
            if not last.startswith('FINAL tested 1 hits '):raise ArithmeticError(last)
            record={'family':args.family,'case':case,'sha256_input':hashlib.sha256(stream).hexdigest(),'verdict':verdict,'output':out.splitlines()}
            receipt.write(json.dumps(record,separators=(',',':'))+'\n');receipt.flush();serials.append(case);counts[verdict]=counts.get(verdict,0)+1
            print(case,verdict,last,flush=True)
    print('FINAL completed',len(serials),counts,'wall seconds',round(monotonic()-start,2))


if __name__=='__main__':main()
