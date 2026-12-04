"""Check the typeset rank table and reproduce the H3 proof from local sources."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys

BASE=Path(__file__).resolve().parent
CERT=BASE/'certificates'


def table(path):
    inp=[list(map(int,s.split())) for s in path.read_text(encoding='ascii').splitlines()[1:]]
    rows=[x for x in inp if x[3]>4*10**14]
    if len(rows)!=105 or any(U!=L+1 or i!=j for j,(i,n,d,L,U) in enumerate(rows,1)):
        raise ArithmeticError('table shape')
    text=r"""
\begin{table}[p]\centering
\caption{Complete descending order of \(T(n)/n>2/5\) for even
\(50000<n\le10^9\). An entry \(k\) denotes the closed interval
\([k,k+1]\,10^{-15}\). Read each group of columns downward.}
\label{tab:rank}
\scriptsize
\setlength{\tabcolsep}{2.3pt}
\begin{tabular}{rrr@{\hspace{1.15em}}rrr@{\hspace{1.15em}}rrr}
\toprule
Rank&\(n\)&\(k\)&Rank&\(n\)&\(k\)&Rank&\(n\)&\(k\)\\
\midrule
""".lstrip()
    for j in range(35):
        cells=[]
        for x in (rows[j],rows[j+35],rows[j+70]):
            cells.extend(str(x[i]) for i in (0,1,3))
        text+='&'.join(cells)+r'\\'+'\n'
    return text+'\\bottomrule\n\\end{tabular}\n\\end{table}\n'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick',action='store_true')
    parser.add_argument('--compiler')
    args=parser.parse_args()
    for line in (CERT/'SHA256SUMS').read_text(encoding='ascii').splitlines():
        hash_,name=line.split()
        if sha256((CERT/name).read_bytes()).hexdigest()!=hash_:
            raise ArithmeticError(f'source hash differs: {name}')
    if table(CERT/'order_1b.txt')!=(BASE/'order-table.tex').read_text(encoding='ascii'):
        raise ArithmeticError('typeset table differs from the numerical intervals')
    sys.path.insert(0,str(CERT))
    from rank_structural_audit import audit
    from verify_rank import run
    caps,D,jumps,wrapped=audit()
    print(f'Checked signed integer envelopes through D={D}, {len(jumps)} cutoff resets and {wrapped} modular losses.')
    run(args.quick,args.compiler)
    print('Typeset table and finite arithmetic certificate agree.')


if __name__=='__main__':
    main()
