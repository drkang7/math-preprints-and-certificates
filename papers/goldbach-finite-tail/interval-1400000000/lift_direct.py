from verify import MOD, primes, coarse, ceildiv, isqrt

def lower_pairs(n,g):
    # Direct segmented simultaneous primality in p=6j+r and n-p. This
    # independently bypasses every transform, twiddle, block carry and CRT.
    r0=n%6;residues={0:(1,5),2:(1,),4:(5,)}[r0]
    top=(n-1)//2;ps=primes(isqrt(n));inv={p:pow(6,-1,p) for p in ps if p>=5}
    threshold={3,top+1}
    for w in range(1,1+coarse(n,g)):
        a,b=1,n
        while a+1<b:
            mid=(a+b)//2
            if coarse(mid,g)>=w:b=mid
            else:a=mid
        for cut in [b,n-b+1]:
            if 3<cut<top+1:threshold.add(cut)
    edges=sorted(threshold)
    pairs=0
    for r in residues:
        first=ceildiv(3-r,6);last=(top-r)//6
        for a in range(first,last+1,1<<19):
            b=min(last+1,a+(1<<19));z=bytearray(b'\1')*(b-a)
            for p,i6 in inv.items():
                i=(-r*i6-a)%p
                if 6*(a+i)+r==p:i+=p
                if i<len(z):z[i::p]=bytes((len(z)-1-i)//p+1)
                j=((n-r)*i6-a)%p
                if j<len(z):z[j::p]=bytes((len(z)-1-j)//p+1)
            for left,right in zip(edges,edges[1:]):
                lo=max(a,ceildiv(left-r,6));hi=min(b,ceildiv(right-r,6))
                if lo<hi:
                    p=6*lo+r
                    pairs+=z.count(1,lo-a,hi-a)*coarse(p,g)*coarse(n-p,g)
    if r0==0:return 2*pairs
    p=n//2
    diagonal=coarse(p,g)**2 if p%6==residues[0] and all(p%q for q in primes(isqrt(p))) else 0
    residue=(2*pairs+diagonal)%MOD
    return residue+(MOD if (residue-diagonal)%2 else 0)-diagonal
