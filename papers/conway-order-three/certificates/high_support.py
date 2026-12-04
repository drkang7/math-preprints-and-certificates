"""Verify binary tables and integer quotient-search receipts at the upper endpoints."""
import hashlib
import json
from pathlib import Path

from empty_exception_tables import PERMS

HERE = Path(__file__).resolve().parent
# support: (number of equivalence classes, number with the six columns named)
UPPER_ENDPOINTS = {27: (86, 21520)}
PAIR = [[3-(6-3*(a.bit_count()+b.bit_count())+9*(a&b).bit_count()
             -(2-a.bit_count())*(2-b.bit_count())) for b in range(64)] for a in range(64)]


def instance(words, index):
    # The native executable recovers the empty six-point graph from this
    # header. The external case key also includes the support and corpus index.
    native_id = 400000000 + index%10000
    lines = [f"6 27 {native_id} " + " ".join(map(str,words))]
    for i,a in enumerate(words):
        lines.append(" ".join(str(PAIR[a][b]+27*int(i==j)) for j,b in enumerate(words)))
    return ("\n".join(lines)+"\n").encode("ascii")


def verify_upper():
    # Entries in summary are integers except the non-evidentiary wall time.
    jobs = []
    for degree,(count,raw_count) in UPPER_ENDPOINTS.items():
        tables = (HERE/f"empty-complete-{degree}.txt").read_text(encoding="ascii").splitlines()
        receipts = [json.loads(s) for s in
                    (HERE/f"empty-upper-{degree}.jsonl").read_text(encoding="ascii").splitlines()]
        if len(tables)!=count or len(receipts)!=count: raise ValueError("upper-endpoint coverage")
        representatives=set()
        named=0
        for ix,(line,record) in enumerate(zip(tables,receipts)):
            words=tuple(map(int,line.split()))
            if (len(words)!=27 or tuple(sorted(words))!=words
                    or sum(w.bit_count() not in (1,4) for w in words)!=degree):
                raise ValueError("wrong word table")
            columns=[sum(((x>>i)&1)<<j for j,x in enumerate(words)) for i in range(6)]
            if any(c.bit_count()!=12 for c in columns) or any((c&d).bit_count()!=6
                    for i,c in enumerate(columns) for d in columns[:i]):
                raise ValueError("wrong incidence")
            # Canonicalize using the exceptional words, which determine the
            # remaining singleton and four-set multiplicities in the paper.
            exceptional=[w for w in words if w.bit_count() not in (1,4)]
            orbit={bytes(sorted(p[w] for w in exceptional)) for p in PERMS}
            can=min(orbit)
            if can in representatives: raise ValueError("duplicate word-table orbit")
            representatives.add(can)
            named+=len(orbit)
            raw=instance(words,ix)
            tokens=record["summary"].split()
            if not (record["index"]==ix and record["exceptional"]==degree and
                    record["state"]=="excluded" and record["sha256"]==hashlib.sha256(raw).hexdigest()
                    and len(tokens)==9 and tokens[:6]==["FINAL","tested","1","hits","0","nodes"]
                    and int(tokens[6])>=1 and tokens[7]=="seconds"):
                raise ValueError("nonexhaustive or mismatched receipt")
            jobs.append((f"upper-{degree}",700000000+degree*100000+ix,9,raw))
        if named!=raw_count: raise ValueError("wrong labeled coverage")
        print(f"upper support {degree}: {count} completed profiles, {named} labeled tables")
    return jobs

