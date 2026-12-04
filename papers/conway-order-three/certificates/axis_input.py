"""Write the screened signed-axis families to the common exact quotient solver."""
import argparse,json
from pathlib import Path
from d_shell_tables import prod

HERE=Path(__file__).parent

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--code',type=int,required=True);p.add_argument('--gram',action='store_true');p.add_argument('--native',action='store_true');a=p.parse_args()
    m=5 if a.code in (1,31) else 4
    base=f'd{m}-core-{a.code}';data=json.loads((HERE/(base+'-tables.json')).read_text());allowed=json.loads((HERE/(base+'-screen.json')).read_text())
    for i in allowed:
        r=data[i];print(6,27,400000000+10000*a.code+i,*r['words'])
        if a.gram:
            for j,x in enumerate(r['coords']):print(*((40 if j==z else 4)-prod(x,y) for z,y in enumerate(r['coords'])))
