"""Projection Gram input for the 14 six-exception profiles."""
import argparse,json
from pathlib import Path

p=argparse.ArgumentParser();p.add_argument('--native',action='store_true');p.add_argument('--gram',action='store_true');p.add_argument('--exception-count',type=int,choices=(6,9,12),default=6);a=p.parse_args()
if a.exception_count==12:
    rows=[list(map(int,line.split())) for line in Path(__file__).with_name('empty-twelve-native.txt').read_text().splitlines()]
else:
    rows=json.loads(Path(__file__).with_name(f'empty-exc-{a.exception_count}.json').read_text())
for case,words in enumerate(rows):
    print(6,27,400000000+{6:0,9:1000,12:2000}[a.exception_count]+case,*words)
    if a.gram:
        for i,x in enumerate(words):
            out=[]
            for j,y in enumerate(words):
                u,v=x.bit_count(),y.bit_count(); q=6-3*(u+v)+9*(x&y).bit_count()-(2-u)*(2-v)
                out.append((30 if i==j else 3)-q)
            print(*out)
