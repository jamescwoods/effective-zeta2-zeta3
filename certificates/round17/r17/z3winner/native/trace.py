"""High pole signature, polynomial trace and clock alignment using only integer arithmetic."""
from itertools import pairwise
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path

FAM=((0,13,1),(2,15,1),(4,17,1),(-21,-2,-1),(-23,-3,-1))
SLOPES=sorted({v for a,b,g in FAM for v in (a,b)})
def farey(D):
    return sorted({Q(a,b) for b in range(1,D+1) for a in range(b+1)})
def events(x):
    a,b=x.numerator,x.denominator
    grid=sorted({c*a%b for c in SLOPES}|{0,b})
    # Enumerate all open and closed y strata by a numerator over 2b.
    return [v for l,r in pairwise(grid) for v in (2*l,l+r)],2*b

def intervals(x,y,d,m):
    # all endpoints recorded as (integer slope in period, integer intercept)
    a,b = x.numerator,x.denominator
    assert d==2*b
    out=[]
    for lo,hi,z in FAM:
        l=((2*lo*a-y)//d+1) if z>0 else -((y-2*lo*a)//d)
        h=(2*hi*a-y)//d
        out.append(((lo if m else 0,l),(hi if m else 0,h),z))
    return out

def signature(intervals,shift):
    out=Counter()
    for (k,u),(l,v),w in intervals:
        out[k,u+shift]+=w
        out[l,v+shift+1]-=w
    return {k:v for k,v in out.items() if v}
def quotient(h,g):
    q=Counter(h)
    q.subtract(g)
    return {k:v for k,v in q.items() if v}
def linear(q):
    if len(q)!=2:return False
    for (k,u),a in q.items():
        if a==1 and q.get((k,u+1))==-1:return True
    return False
def candidates(x,pts,d,m):
    # theta is cut exactly at a root/denominator endpoint, or immediately before it.
    # Return all cuts feasible for every n,p representing the stated x-stratum,
    # using sorted periodic cuts. Endpoint shifted by -1 is feasible iff the
    # unshifted residue belongs to (2n,15n] mod p, or has room at 15n+1.
    a,b=x.numerator,x.denominator
    for c in (v for v in pts if v%2==0 and v//2 in {j*a%b for j in SLOPES}):
        for side in (False,True):
            ok=m or any((4*a if not side else 4*a+1)<=c+j*d<=30*a for j in range(17))
            if ok: yield c,side
def trace(x,tail,sites):
    pts,d=events(x)
    ints={y:intervals(x,y,d,tail) for y in pts}
    weights={y:sum((v-u+1)*w for (_,u),(_,v),w in a) for y,a in ints.items()}
    low=min(weights.values())
    assert low<0
    if low!=-1:return 0,None
    items=[(y,w,signature(ints[y],0),signature(ints[y],1)) for y,w in weights.items() if w<=0]
    best=(0,None)
    for cut,side in candidates(x,pts,d,tail):
        ss=[(w,b if (y>cut or side and y==cut) else a) for y,w,a,b in items]
        U=next(s for w,s in ss if w==-1)
        if any(s!=U for w,s in ss if w==-1):continue
        linear_ok=all(linear(quotient(s,U)) for w,s in ss if w==0)
        # uses mod p² in the core trace. Harmonic readout is aligned.
        score=1+int(linear_ok)
        if score>best[0]:best=score,(cut,side)
    return best
