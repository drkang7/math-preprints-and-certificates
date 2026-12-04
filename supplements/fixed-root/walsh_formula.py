from collections import Counter
from functools import lru_cache

class Formula:
    def __init__(self):
        self.n=1;self.clauses=[[1]];self.ands={};self.iffs={}
    def new(self):
        self.n+=1
        return self.n
    def add(self,*lits):
        if 1 in lits or any(-v in lits for v in lits):return
        self.clauses.append(list(dict.fromkeys(x for x in lits if x!=-1)))
    def conjunction(self,a,b):
        if a==1:return b
        if b==1:return a
        if a==-1 or b==-1 or a==-b:return -1
        if a==b:return a
        k=tuple(sorted((a,b)))
        if k not in self.ands:
            z=self.ands[k]=self.new()
            self.add(-z,a);self.add(-z,b);self.add(-a,-b,z)
        return self.ands[k]
    def equal(self,a,b):
        if a==b:return 1
        if a==-b:return -1
        if a==1:return b
        if b==1:return a
        if a==-1:return -b
        if b==-1:return -a
        k=tuple(sorted((a,b)))
        if k not in self.iffs:
            z=self.iffs[k]=self.new()
            self.add(-a,-b,z);self.add(a,b,z);self.add(a,-b,-z);self.add(-a,b,-z)
        return self.iffs[k]
    def table(self,rows):
        if not rows:
            self.add();return []
        rows=sorted(set(rows))
        result=[]
        for col in zip(*rows):
            if min(col)==max(col):result.append(1 if min(col) else -1)
            else:result.append(self.new())
        if len(rows)>1:
            sel=[self.new() for row in rows]
            self.add(*sel)
            for row,z in zip(rows,sel):
                for val,lit in zip(row,result):self.add(-z,lit if val else -lit)
        return result
    def bound(self,terms,lo,hi):
        weights=Counter()
        for v,w in terms:
            if w:weights[v]+=w
        fixed=weights.pop(1,0);weights.pop(-1,None)
        lo-=fixed;hi-=fixed
        ws=[]
        for v,w in sorted(weights.items()):
            if w<0:lo-=w;hi-=w;ws.append((-v,-w))
            elif w:ws.append((v,w))
        suffix=[0]*(len(ws)+1)
        for i in reversed(range(len(ws))):suffix[i]=suffix[i+1]+ws[i][1]
        @lru_cache(None)
        def gate(i,l,h):
            if h<0 or l>suffix[i]:return -1
            if l<=0 and h>=suffix[i]:return 1
            v,w=ws[i]
            # Truncation merges equivalent leftovers once a bound is vacuous.
            if l<0 or h>suffix[i]:return gate(i,max(0,l),min(suffix[i],h))
            zero=gate(i+1,l,h);one=gate(i+1,l-w,h-w)
            if zero==one:return zero
            if (zero,one)==(-1,1):return v
            if (zero,one)==(1,-1):return -v
            z=self.new()
            self.add(-z,v,zero);self.add(-z,-v,one)
            self.add(z,v,-zero);self.add(z,-v,-one)
            return z
        self.add(gate(0,lo,hi))


