"""Reverse unit propagation without a SAT solver.
Deletion records can be ignored because every retained clause has already
been proved from the original clauses. A RAT-only addition is rejected."""
from collections import defaultdict
from itertools import chain
from pathlib import Path
import gzip


class RUP:
    def __init__(self,num_variables):
        self.assign=[0]*(num_variables+1)
        self.watch=defaultdict(list)
        self.trail=[]
        self.contradiction=False

    def value(self,v):
        a=self.assign[abs(v)]
        return a if v>0 else -a

    def put(self,v):
        a=self.assign[abs(v)]
        s=1 if v>0 else -1
        if a:return a==s
        self.assign[abs(v)]=s;self.trail.append(v)
        return True

    def propagate(self,start):
        while start<len(self.trail):
            literal=-self.trail[start];start+=1
            active=self.watch[literal]
            i=0
            while i<len(active):
                c=active[i]
                if c[0]==literal:c[0],c[1]=c[1],c[0]
                assert c[1]==literal
                other=c[0]
                if self.value(other)>0:
                    i+=1;continue
                for j in range(2,len(c)):
                    if self.value(c[j])>=0:
                        new=c[j];c[1],c[j]=new,literal
                        self.watch[new].append(c)
                        active[i]=active[-1];active.pop()
                        break
                else:
                    if not self.put(other):return False
                    i+=1
        return True

    def add(self,clause):
        if self.contradiction:return
        c=[]
        for v in clause:
            val=self.value(v)
            if val>0:return
            if val==0:c.append(v)
        c=list(dict.fromkeys(c))
        if len(c)==0:
            self.contradiction=True
        elif len(c)==1:
            start=len(self.trail)
            self.contradiction=not (self.put(c[0]) and self.propagate(start))
        else:
            self.watch[c[0]].append(c);self.watch[c[1]].append(c)

    def redundant(self,clause):
        if self.contradiction:return True
        mark=len(self.trail)
        valid=not (all(self.put(-v) for v in clause) and self.propagate(mark))
        while len(self.trail)>mark:self.assign[abs(self.trail.pop())]=0
        return valid


def verify(cnf,path):
    r=RUP(cnf.n)
    for c in cnf.clauses:r.add(c)
    steps=0;finished=False
    with gzip.open(path,"rt",encoding="ascii") as fp:
        for lineno,line in enumerate(fp,1):
            if line.startswith("d "):continue
            q=list(map(int,line.split()))
            if not q or q[-1]!=0 or any(not 0<abs(v)<=cnf.n for v in q[:-1]):raise ValueError((path,lineno,"bad clause"))
            q=q[:-1]
            if not r.redundant(q):raise ValueError((path,lineno,"failed RUP",q))
            r.add(q);steps+=1
            if not q:finished=True
    if not finished or not r.contradiction:raise ValueError((path,"no empty clause"))
    return steps


if __name__=="__main__":
    import argparse,time
    from bipartite_cnf import instance,HERE
    ap=argparse.ArgumentParser();ap.add_argument("index",type=int);opt=ap.parse_args()
    cnf=instance(opt.index);ts=time.monotonic()
    print(opt.index,verify(cnf,HERE/f"rank-branch-{opt.index}.drup.gz"),round(time.monotonic()-ts,2))

